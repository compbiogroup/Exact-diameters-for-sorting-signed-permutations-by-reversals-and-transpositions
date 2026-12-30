"""Audit the coverage ledgers, catalogue orbits, and literal decisions."""

from collections import Counter
from contextlib import ExitStack
from csv import DictReader
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

from audit import all_images, structural_signature, verify_search
from audit13 import Replay, audit_local_patterns, counts_for, read_csv
from campaign_common import DATA, D10, SHARDS
from matching import cycles_of, matching, permutation
from run17 import PILOT_LAYOUTS, TARGETS, pilot_indices
from verify_results import apply, breakpoints, identity, instances


COVERAGE = {
    12: ("2-11", "2-2-9", "2-3-8", "2-4-7", "2-5-6", "2-2-3-6", "2-2-4-5", "2-2-2-7"),
    13: ("3-3-7",),
    14: ("3-4-6",),
    15: ("3-5-5", "4-4-5"),
    16: ("13", "3-10", "4-9", "5-8", "6-7"),
    17: tuple(TARGETS),
}
REFERENCE_CLASSES = {"2-3-3-5": 40, "2-3-8": 6, "3-3-3-4": 29, "3-3-7": 1026,
          "3-4-6": 109, "3-5-5": 196, "3-10": 9, "5-8": 5}


def family(label):
    return tuple(map(int, label.split("-")))


def partitions(n, minimum=2, parts=4):
    if n == 0:
        yield ()
    elif parts:
        for first in range(minimum, n + 1):
            for rest in partitions(n - first, first, parts - 1):
                yield (first, *rest)


def check_catalogue(build):
    coverage = {sig: rnd for rnd, groups in COVERAGE.items() for sig in groups}
    assert len(coverage) == sum(map(len, COVERAGE.values()))
    assert {family(label) for label in coverage} == set(partitions(13))
    seen = set()
    local = Counter()
    blocked_triangles = reference_patterns(3)
    by_signature = {sig: {"round": coverage[sig], "classes": 0, "words": 0,
                          "reference_classes": REFERENCE_CLASSES.get(sig, 0)}
                    for sig in sorted(coverage, key=lambda sig: (len(family(sig)), family(sig)))}
    pieces = [*sorted((DATA / "prior12").glob("*.tsv")),
              *(build / f"catalogo12_{sig}.tsv" for sig in TARGETS)]
    assigned = {(sig, word) for path in pieces for sig, word in instances(path).values()}
    claimed = instances(build / "catalogo12_completo.tsv")
    assert assigned == set(claimed.values()) and len(assigned) == len(claimed)
    for sig, word in claimed.values():
        assert structural_signature(word) == family(sig) and len(word) == 12
        images = all_images(word)
        assert seen.isdisjoint(images)
        assert all(structural_signature(p) == family(sig) for p in images)
        if sig in {"2-3-3-5", "3-3-3-4"}:
            for p in images:
                gray = matching(p)
                cycles, _ = cycles_of(gray)
                if sig == "2-3-3-5":
                    u = next(c[0] for c in cycles if len(c) == 4)
                    local["2_cycle_reversal"] += (u ^ gray[u]) % 2 == 0
                else:
                    local["3_cycle_local"] += any(tuple(c.index(gray[x]) for x in c) not in blocked_triangles
                                                   for c in cycles if len(c) == 6)
        seen.update(images)
        by_signature[sig]["classes"] += 1
        by_signature[sig]["words"] += len(images)
    return {"classes": len(claimed), "words": len(seen), "local_properties": dict(local),
            "by_signature": by_signature,
            "matches_reference": all(v["classes"] == v["reference_classes"] for v in by_signature.values()),
            "matches_reference_word_total": len(seen) == 69_199}


def pairings(free):
    if not free:
        yield ()
        return
    a, *rest = free
    for b in rest:
        if b == a ^ 1:
            continue
        for tail in pairings([x for x in rest if x != b]):
            yield ((a, b), *tail)


def reference_patterns(size):
    words = {identity(size - 1)}
    moves = [kind + ":".join(map(str, cuts)) for kind, n in (("R", 2), ("T", 3))
             for cuts in combinations(range(size), n)]
    for _ in range(2):
        words |= {apply(p, move) for p in words for move in moves}
    cheap = {matching(p) for p in words}
    retained = set()
    for pairs in pairings(list(range(2 * size))):
        gray = [0] * (2 * size)
        for a, b in pairs:
            gray[a], gray[b] = b, a
        if len(cycles_of(gray)[0]) != 1 or tuple(gray) in cheap:
            continue
        if size > 3 and any(sum(gray[2 * a] == 2 * b + 1
                                for a, b in ((i, j), (j, k), (k, i))) >= 2
                            for i, j, k in combinations(range(size), 3)):
            continue
        retained.add(tuple(gray))
    return retained


def audit_patterns(build):
    ref = {k: reference_patterns(k) for k in (3, 4, 5)}
    assert [len(ref[k]) for k in (3, 4, 5)] == [4, 27, 222]
    for k in (4, 5):
        raw = (build / "patterns" / f"patterns{k}.bin").read_bytes()
        got = {tuple(raw[i:i + 2*k]) for i in range(0, len(raw), 2*k)}
        assert got == ref[k] and len(raw) == len(got) * 2 * k
    return ref


def support_mask(support):
    return sum(1 << a for a in support)


def audit_layouts12(path):
    cuts = set(range(13))
    transforms = [(shift, sign) for shift in range(13) for sign in (-1, 1)]
    images = {support_mask(support): [support_mask((shift + sign * x) % 13 for x in support)
              for shift, sign in transforms] for n in (3, 4) for support in combinations(cuts, n)}
    reps = Counter()
    for anchor in combinations(cuts, 4):
        rem = sorted(cuts - set(anchor))
        for rest_b in combinations(rem[1:], 2):
            b = (rem[0], *rest_b)
            tail = sorted(set(rem) - set(b))
            for rest_c in combinations(tail[1:], 2):
                c = (tail[0], *rest_c)
                lists = [images[support_mask(block)] for block in (anchor, b, c, set(tail) - set(c))]
                reps[min((a, *sorted((b, c, d))) for a, b, c, d in zip(*lists, strict=True))] += 1
    rows = list(read_csv([path]))
    got = {tuple(int(r[k]) for k in "abcd"): int(r["orbit"]) for r in rows}
    assert len(rows) == len(got) == 7820 and sum(reps.values()) == 200200
    assert got == reps and [int(r["layout"]) for r in rows] == list(range(len(rows)))
    return rows


def audit_layouts15(build):
    expected = 788865
    indices = set(pilot_indices(expected))
    representative = []
    raw = 0
    count = 0
    for i, row in enumerate(read_csv([build / "layouts15.csv"])):
        assert int(row["layout"]) == i
        assert 32 % int(row["orbit"]) == 0
        raw += int(row["orbit"])
        if i in indices:
            representative.append(row)
        count += 1
    assert count == expected and raw == 25225200
    assert len(representative) == PILOT_LAYOUTS
    assert representative == list(read_csv([build / "pilot_layouts.csv"]))
    return representative


def literal_check(layout, lengths, patterns):
    cuts = sum(lengths)
    pieces = []
    for key, k in zip("abcd", lengths, strict=True):
        mask = int(layout[key])
        ends = [end for end in range(2 * cuts) if mask & (1 << (end // 2))]
        assert len(ends) == 2 * k
        pieces.append([tuple(zip(ends, (ends[j] for j in g), strict=True)) for g in patterns[k]])
    found = 0
    for entries in product(*pieces):
        gray = [None] * (2 * cuts)
        for part in entries:
            for u, v in part:
                gray[u] = v
        try:
            word = permutation(gray)
        except ValueError:
            continue
        if found == 0:
            assert matching(word) == tuple(gray) and len(breakpoints(word)) == cuts
        found += 1
    return found


def batches(base, name):
    paths = sorted((base / name).glob("part*.csv"))
    assert len(paths) == SHARDS, name
    return paths


def audit_dense(build, name, layouts, lengths, patterns, controls):
    ledger = {int(r["layout"]): r for r in read_csv(batches(build, name))}
    assert len(ledger) == len(layouts) and set(ledger) == {int(r["layout"]) for r in layouts}
    tested = len(patterns[lengths[0]]) * len(patterns[lengths[1]]) * len(patterns[lengths[2]]) * len(patterns[lengths[3]])
    for r in ledger.values():
        assert int(r["tested"]) == tested
        assert int(r["connected"]) == sum(int(r[k]) for k in ("unresolved", "one", "two_cycle", "generic"))
        assert 0 <= int(r["literal_checks"]) <= 1 and int(r["connected"]) <= tested
        assert int(r["distinct_unresolved"]) <= int(r["unresolved"])
    for i in controls:
        layout = layouts[i]
        assert literal_check(layout, lengths, patterns) == int(ledger[int(layout["layout"])]["connected"])
    values = counts_for(ledger.values(), ("tested", "connected", "unresolved", "one",
                                         "two_cycle", "generic", "distinct_unresolved", "literal_checks"))
    return {**values, "supports": len(layouts), "python_layout_checks": len(controls)}


def audit_reverse(build):
    expected = {
        "reversal": {"3-3-5": (8, 78, 1)},
        "2-3-3-5": {"2-3-5": (28, 286, 6), "3-3-4": (150, 286, 12)},
        "2-3-4-4": {"2-4-4": (6, 286, 6), "3-3-4": (150, 286, 18)},
        "3-3-3-4": {"3-3-4": (150, 286, 3)},
    }
    sums = {}
    for route, cores in expected.items():
        rows = list(read_csv(batches(build, f"reverse_{route}")))
        assert {(r["core"], int(r["shard"])) for r in rows} == set(product(cores, range(SHARDS)))
        for r in rows:
            _, expansions, operations = cores[r["core"]]
            assert int(r["expanded"]) == int(r["seeds"]) * expansions
            assert int(r["generated"]) == int(r["expanded"]) * operations
            assert int(r["generated"]) == sum(int(r[k]) for k in ("unresolved", "one", "two", "generic"))
            assert int(r["distinct_unresolved"]) <= int(r["unresolved"])
        for core, (seeds, _, _) in cores.items():
            assert sum(int(r["seeds"]) for r in rows if r["core"] == core) == seeds
        sums[route] = counts_for(rows, ("seeds", "expanded", "generated", "unresolved",
                                       "one", "two", "generic", "distinct_unresolved"))
    return sums


def audit_decisions(build, tables):
    proof = {}
    groups = [(f"complete12_{sig}", 8, sig) for sig in TARGETS] + [("pilot15", 10, None)]
    with TemporaryDirectory() as tmp, ExitStack() as stack:
        replay = Replay(stack, tables, D10)
        for phase, horizon, sig in groups:
            source = build / f"{phase}_pending.tsv"
            positive_tail = build / f"{phase}_positive_remaining.tsv"
            exact_tail = build / f"{phase}_exact_remaining.tsv"
            rebuilt = Path(tmp) / "tail.tsv"
            pos = replay.verify(source, batches(build, f"{phase}_positive"), horizon, rebuilt)
            assert rebuilt.read_bytes() == positive_tail.read_bytes()
            assert set(pos) <= {"found", "deferred"}
            exact = replay.verify(positive_tail, batches(build, f"{phase}_exact"), horizon, rebuilt)
            assert rebuilt.read_bytes() == exact_tail.read_bytes()
            assert set(exact) <= {"found", "excluded"}
            proof[phase] = {"positive": pos, "exact": exact}
            if sig is None:
                assert not exact.get("excluded")
                continue
            cat = build / f"catalogo12_{sig}.tsv"
            assert set(instances(cat).values()) == set(instances(exact_tail).values())
            counts, reserved = verify_search(cat, batches(build, f"reference12_{sig}"), 8)
            assert all(status == "excluded" for _, _, _, status in reserved)
            assert counts.get((sig, "excluded"), 0) == sum(counts.values()) == exact.get("excluded", 0)
            proof[phase]["reference_excluded"] = sum(counts.values())
    return proof


def verify(build, tables):
    patterns = audit_patterns(build)
    layouts12 = audit_layouts12(build / "layouts12.csv")
    layouts15 = audit_layouts15(build)
    return {
        "catalogue": check_catalogue(build),
        "reverse": audit_reverse(build),
        "dense12": audit_dense(build, "dense_3-3-3-4", layouts12, (4, 3, 3, 3), patterns,
                              (0, 1, len(layouts12)//2, len(layouts12)-1)),
        "pilot15": audit_dense(build, "pilot15", layouts15, (3, 4, 4, 5), patterns, (29,)),
        "decisions": audit_decisions(build, tables),
        "local_audit": audit_local_patterns(),
    }
