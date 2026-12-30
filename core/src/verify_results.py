"""Verify replayable witnesses and coverage of split root searches."""

from collections import Counter
from csv import DictReader
from itertools import combinations
import json
from pathlib import Path
import sys

from matching import cycles_of, matching


def identity(n):
    return tuple(range(1, n + 1))


def instances(path):
    result = {}
    for line in path.read_text().splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        name, group, *raw = line.split()
        p = tuple(map(int, raw))
        assert sorted(map(abs, p)) == list(identity(len(p))), name
        assert name not in result, name
        result[name] = (group, p)
    return result


def apply(p, move):
    cuts = tuple(map(int, move[1:].split(":")))
    assert cuts == tuple(sorted(set(cuts))) and 0 <= cuts[0] <= cuts[-1] <= len(p)
    if move[0] == "T":
        i, j, k = cuts
        return p[:i] + p[j:k] + p[i:j] + p[k:]
    assert move[0] == "R"
    i, j = cuts
    return p[:i] + tuple(-x for x in reversed(p[i:j])) + p[j:]


def replay(p, moves):
    for move in moves:
        p = apply(p, move)
    return p


def parse(scenario):
    return scenario.split(";") if scenario else []


def breakpoints(p):
    augmented = (0, *p, len(p) + 1)
    return [i for i, (a, b) in enumerate(zip(augmented, augmented[1:])) if b - a != 1]


def reduce(p):
    strip = [p[i] for i in breakpoints(p)[:-1]]
    rank = {value: i for i, value in enumerate(sorted(map(abs, strip)), 1)}
    return tuple(rank[x] if x > 0 else -rank[-x] for x in strip)


def inverse(p):
    q = [0] * len(p)
    for i, x in enumerate(p, 1):
        q[abs(x) - 1] = i if x > 0 else -i
    return tuple(q)


def mirror(p):
    end = len(p) + 1
    return tuple(end - x if x > 0 else -end - x for x in reversed(p))


def canonical(p):
    q = inverse(p)
    return min(p, q, mirror(p), mirror(q))


def moves_at(cuts):
    return [f"R{i}:{j}" for i, j in combinations(cuts, 2)] + [
        f"T{i}:{j}:{k}" for i, j, k in combinations(cuts, 3)
    ]


def read_rows(path):
    files = sorted(path.glob("shard_*.csv")) if path.is_dir() else [path]
    assert files, path
    return [row for file in files for row in DictReader(file.read_text().splitlines())]


def check_root_search(rows, p, depth):
    root_moves = moves_at(breakpoints(p))
    classes = {}
    for move in root_moves:
        classes.setdefault(canonical(reduce(apply(p, move))), []).append(move)
    groups = list(classes.values())
    assert sorted(int(row["index"]) for row in rows) == list(range(len(groups)))
    witnesses = []
    for row in rows:
        group = groups[int(row["index"])]
        assert row["move"] == group[0] and int(row["class_size"]) == len(group)
        assert int(row["representatives"]) == len(groups) and int(row["depth"]) == depth
        if row["status"] == "found":
            moves = parse(row["scenario"])
            assert moves[0] == row["move"] and len(moves) <= depth
            assert replay(p, moves) == identity(len(p)), row
            witnesses.append(moves)
        else:
            assert row["status"] in {"excluded", "budget"} and not row["scenario"]
    counts = Counter(row["status"] for row in rows)
    return {
        "depth": depth,
        "first_moves": len(root_moves),
        "representatives": len(groups),
        "excluded": counts["excluded"],
        "budget": counts["budget"],
        "found": counts["found"],
        "transitions": sum(int(row["transitions"]) for row in rows),
    }, witnesses


def check_candidate_pass(rows, case_data):
    assert len(rows) == len(case_data)
    states = {}
    for row in rows:
        name = row["id"]
        assert name not in states
        label, p = case_data[name]
        assert row["signature"] == label and row["n"] == "13" and row["limit"] == "9"
        moves = parse(row["scenario"])
        assert int(row["scenario_length"]) == len(moves)
        assert replay(p, moves) == identity(13), row
        result = row["status"]
        assert result in {"found", "excluded", "budget"}
        assert (len(moves) <= 9) == (result == "found")
        states[name] = result
    return states


def count_adjacencies(p):
    return len(p) + 1 - len(breakpoints(p))


def check_adjacency_panel(rows, recompute_one_step=False):
    counts = {}
    seen = set()
    for row in rows:
        p = tuple(map(int, row["permutation"].split()))
        n = int(row["n"])
        assert len(p) == n and sorted(map(abs, p)) == list(identity(n))
        assert not count_adjacencies(p) and p not in seen
        seen.add(p)
        panel = row["panel"]
        counts.setdefault((n, panel), Counter())[row["status"]] += 1
        if row["status"] == "found":
            moves = parse(row["scenario"])
            assert len(moves) == int(row["moves"]) <= 4
            before = count_adjacencies(p)
            q = p
            for move in moves:
                q = apply(q, move)
                after = count_adjacencies(q)
                if row["search"] == "positive":
                    assert after > before
                before = after
            assert int(row["final_adjacencies"]) == count_adjacencies(q) >= 5
        if panel == "no_two_in_one":
            assert int(row["max_gain_one"]) <= 1
            if recompute_one_step:
                actual = max(count_adjacencies(apply(p, m)) for m in moves_at(range(n + 1)))
                assert actual == int(row["max_gain_one"])
    return {f"{n}/{panel}": dict(values) for (n, panel), values in sorted(counts.items())}


def beta(m):
    return tuple(i if i % 3 == 0 else -i for i in range(1, 3 * m))


def shifted(moves, offset):
    return [move[0] + ":".join(str(offset + int(i)) for i in move[1:].split(":")) for move in moves]


def main(root):
    data, results = root / "data", root / "results"
    controls = instances(data / "controls.tsv")
    families = instances(data / "families_pilot.tsv")
    family_results = {}
    scenarios = {}
    for directory, label, bound in [
        ("C5_d10", "C5", 10), ("beta5_d9", "beta5", 9),
        ("beta6_d10", "beta6", 10), ("beta6_d10_no_patterns", "beta6", 10),
        ("beta6_d11", "beta6", 11),
    ]:
        p = (families | controls)[label][1]
        rows = read_rows(results / directory)
        assert {row["id"] for row in rows} == {label}
        family_results[directory], witnesses = check_root_search(rows, p, bound)
        if witnesses:
            scenarios[label] = witnesses[0]
    for label, depth in {"beta4": 7, "C4": 8, "pi4": 6, "A3": 8, "Q3": 8}.items():
        p = controls[label][1]
        family_results[label + "_control"], _ = check_root_search(
            read_rows(results / "controls_by_depth" / f"{label}.csv"), p, depth)
    for directory in ("beta5_d9", "beta6_d10", "beta6_d10_no_patterns"):
        record = family_results[directory]
        assert record["representatives"] == record["excluded"] and not record["found"]

    c5 = families["C5"][1]
    assert c5 == beta(5) + (-15,)
    assert len(scenarios["C5"]) == 10 and replay(c5, scenarios["C5"]) == identity(15)
    for m in range(5, 31):
        offset = 3 * (m - 5)
        prefix = [f"R{i-1}:{i}" for i in range(1, offset + 1) if i % 3 != 0]
        witness = prefix + shifted(scenarios["C5"], offset)
        assert len(witness) == 2 * m
        assert replay(beta(m) + (-3 * m,), witness) == identity(3 * m)
    for m in (5, 6):
        p = beta(m)
        witness = [f"R{i-1}:{i}" for i, x in enumerate(p, 1) if x < 0]
        assert replay(p, witness) == identity(len(p))

    sample = instances(data / "n13_candidates.tsv")
    for signature, p in sample.values():
        observed = "-".join(map(str, sorted(len(c) // 2 for c in cycles_of(matching(p))[0])))
        assert observed == signature and count_adjacencies(p) == 0
    assert len({canonical(p) for _, p in sample.values()}) == len(sample)
    sample_results = check_candidate_pass(read_rows(results / "n13_screen"), sample)
    structured = instances(data / "n13_structured.tsv")
    assert len({canonical(p) for _, p in structured.values()}) == len(structured)
    structured_results = check_candidate_pass(read_rows(results / "n13_structured"), structured)
    pending = {name for name, value in structured_results.items() if value == "budget"}
    second = {}
    for group in ("n13_deeper", "n13_deeper_remaining"):
        current = check_candidate_pass(read_rows(results / group), instances(data / f"{group}.tsv"))
        assert not (second.keys() & current.keys())
        second.update(current)
    assert set(second) == pending
    structured_results.update(second)
    output = {
        "fixed_depth": family_results,
        "c5_witness": scenarios["C5"],
        "n13_signature_panel": dict(Counter(sample_results.values())),
        "n13_structured_panel": dict(Counter(structured_results.values())),
        "n13_structured_deeper": dict(Counter(second.values())),
        "n13_overlap": len({canonical(p) for _, p in sample.values()}
                           & {canonical(p) for _, p in structured.values()}),
        "adjacencies": check_adjacency_panel(
            read_rows(results / "adjacency_sample.csv"), recompute_one_step=True),
        "adjacencies_n13": check_adjacency_panel(read_rows(results / "adjacency_n13.csv")),
    }
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1])
