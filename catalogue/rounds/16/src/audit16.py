"""Verify coverage and replay the recorded certificates of Round 16."""

from collections import Counter
from contextlib import ExitStack
from functools import lru_cache
from itertools import combinations
from math import comb, factorial, gcd, prod
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from audit import all_images, cross_prefixes, structural_signature, two_adj_moves, verify_search
from audit13 import Replay, audit_local_patterns, counts_for, read_csv, sha256
from domains6 import dihedral_gray
from matching import cycles_of, matching
from verify_results import apply, breakpoints, instances, inverse, moves_at, reduce, replay


def read_orbits(path, sig):
    representatives, words, sizes = [], set(), Counter()
    for _, word in instances(path).values():
        assert structural_signature(word) == sig
        images = all_images(word)
        assert words.isdisjoint(images) and inverse(word) in images
        representatives.append(word)
        words.update(images)
        sizes[len(images)] += 1
    return representatives, words, sizes



def expanded_word(word, shared):
    strips = [[]]
    for value in range(len(word) + len(shared) + 2):
        strips[-1].append(value)
        if value not in shared:
            strips.append([])
    result = strips[0][1:]
    for value in word:
        strip = strips[abs(value)]
        result.extend(strip if value > 0 else (-x for x in reversed(strip)))
    result.extend(strips[-2][:-1])
    result = tuple(result)
    assert len(result) == len(word) + len(shared) and reduce(result) == word
    return result



def inverse_pattern(word, cuts, order):
    result = list(word[:cuts[0]])
    for block in order:
        lo, hi = cuts[abs(block) - 1:abs(block) + 1]
        segment = word[lo:hi]
        result.extend(segment if block > 0 else (-v for v in reversed(segment)))
    result.extend(word[cuts[-1]:])
    return tuple(result)


PAIR_PATTERNS = {3:4, 4:27, 5:222, 6:1926, 7:17137, 8:267504, 9:3245555, 10:48680953}
OUTCOMES = ("unresolved", "one", "two", "generic")
EMPTY = {(2,11), (2,4,7), (2,5,6), (4,4,5)}


def sig(family):
    return tuple(map(int, family.split("-")))


def label(signature):
    return "-".join(map(str, signature))


def csv_rows(folder, pattern="part*.csv"):
    return list(read_csv(sorted(folder.glob(pattern))))


def audit_dense(build, short, number):
    name = label((short, 13 - short))
    exact = sorted({
        min(sum(1 << ((s * x + t) % 13) for x in support) for s in (-1, 1) for t in range(13))
        for support in combinations(range(13), short)
    })
    assert len(exact) == number
    layouts = list(read_csv([build / f"layouts_{name}.csv"]))
    assert [(int(r["layout"]), int(r["first_mask"])) for r in layouts] == list(enumerate(exact))
    records = csv_rows(build / f"dense_{name}", "layout*.csv")
    controls = {0, number // 3, 2 * number // 3, number - 1}
    for i, (record, layout) in enumerate(zip(records, layouts, strict=True)):
        assert all(record[k] == layout[k] for k in layout)
        assert bool(int(record["literal_tests"])) == (i in controls)
        first = PAIR_PATTERNS[short] - int(record["sealed"])
        assert 0 <= int(record["path_types"]) <= first
        assert int(record["connected"]) <= first * PAIR_PATTERNS[13 - short]
        assert int(record["connected"]) == sum(int(record[k]) for k in OUTCOMES)
        assert int(record["distinct_unresolved"]) <= int(record["unresolved"])
        assert int(record["one"]) == int(record["two"]) == 0
    return counts_for(records, ("connected", "sealed", "literal_tests", "distinct_unresolved", *OUTCOMES)) | {
        "layouts": number}


def unsigned_counts():
    counts = {}
    full = (1 << 13) - 1
    for second in range(1, 13):
        @lru_cache(None)
        def count(used, a, b):
            distance = (b - a) % 13
            if used == full:
                return distance + (-b % 13) > 13 and (-b % 13) + second > 13
            total, free = 0, full ^ used
            while free:
                bit = free & -free
                free ^= bit
                c = bit.bit_length() - 1
                if distance + (c - b) % 13 > 13:
                    total += count(used | bit, b, c)
            return total
        counts[second] = count(1 | (1 << second), 0, second)
        count.cache_clear()
    return counts


def undirected_orders12():
    # Burnside on directed cycles under cut dihedral action and inversion
    # of the traversal. A commuter is a power and an inverter is a reflection.
    n, total = 12, 0
    for sign in (-1,1):
        for shift in range(n):
            unseen, lengths = set(range(n)), []
            while unseen:
                j, length = min(unseen), 0
                while j in unseen:
                    unseen.remove(j)
                    length += 1
                    j = (sign * j + shift) % n
                lengths.append(length)
            kind = tuple(sorted(lengths))
            class_size = factorial(n) // prod(k**m * factorial(m) for k,m in Counter(kind).items())
            if len(set(kind)) == 1:
                phi = sum(gcd(i, kind[0]) == 1 for i in range(kind[0]))
                total += factorial(n - 1) * phi // class_size
            if kind in {(2,) * 6, (1,1) + (2,) * 5}:
                total += factorial(n - 1) * 6 // class_size
    count, rem = divmod(total, 4*n)
    assert rem == 0
    return count


def shortened(target):
    answer = {}
    parts = list(target[1:])
    for i, length in enumerate(parts):
        core = tuple(sorted([*parts[:i], length - 1, *parts[i + 1:]]))
        if core not in EMPTY:
            answer.setdefault(core, set()).add(length - 1)
    return answer


def audit_size15(build, family, available):
    target = sig(family)
    dependencies = shortened(target)
    rows = csv_rows(build / f"size15_{family}")
    assert {(int(r["shard"]), sig(r["source"])) for r in rows} == {
        (i, signature) for i in range(8) for signature in dependencies}
    assert len(rows) == len(dependencies) * 8
    samples = set()
    result = {}
    choices = list(combinations(range(16),3))
    orders = ((3,2,1), (-2,-3,1), (3,-1,-2))
    for source, lengths in dependencies.items():
        selectors = [r for r in rows if sig(r["source"]) == source]
        fourth = sum(k for k in source if k in lengths)
        for r in selectors:
            assert int(r["expanded"]) == 560 * int(r["seeds"])
            assert int(r["generated"]) == 3 * fourth * int(r["expanded"])
            assert int(r["generated"]) == sum(int(r[k]) for k in OUTCOMES)
        totals = counts_for(selectors, ("seeds","expanded","generated",*OUTCOMES))
        reps = available[source][0]
        assert totals["seeds"] == len({min(dihedral_gray(matching(x))) for p in reps for x in (p, inverse(p))})
        result[label(source)] = totals
        count = min(len(reps),12)
        for j in range(count):
            p = reps[j * len(reps) // count]
            for i in (0,47,105,255,400,559):
                q = expanded_word(p,choices[i])
                cuts = breakpoints(q)
                shared = set(range(16)) - set(cuts)
                cycles, cycle_of = cycles_of(matching(q))
                options = [c for c in cuts if len(cycles[cycle_of[2*c]]) // 2 in lengths]
                assert len(options) == fourth
                for c in options:
                    for order in orders:
                        prev = inverse_pattern(q, sorted(shared | {c}), order)
                        assert structural_signature(prev) == target
                        samples.add(prev)
    _, pending, sizes = read_orbits(build / f"size15_{family}_pending.tsv", target)

    def tail(q):
        b = len(breakpoints(q))
        if b <= 12:
            return True
        if b != 13:
            return False
        p = reduce(q)
        c = structural_signature(p)
        return len(c) >= 5 or c.count(2) >= 2 or c in EMPTY or (c in available and p not in available[c][1])

    def proof(p):
        g = matching(p)
        if any(len(breakpoints(apply(p,m))) <= 14 for m in two_adj_moves(g)):
            return "one"
        if any(tail(replay(p,moves)) for moves in cross_prefixes(p,g)):
            return "two_cycle"
        for m in moves_at(range(16)):
            q = apply(p,m)
            if len(breakpoints(q)) == 15 and any(tail(apply(q,r)) for r in two_adj_moves(matching(q))):
                return "two_general"
        assert p in pending, ("missing unresolved case",p)
        return "needs_search"

    return {"sources": result, "distinct": sum(sizes.values()),
            "literal": dict(Counter(proof(p) for p in samples), cases=len(samples))}


def audit_lifts(build, branch):
    from run16 import prefixes11, row
    original = csv_rows(build / branch)
    if branch == "single11_from9":
        assert {int(r["shard"]) for r in original} == set(range(8))
        for r in original:
            assert int(r["generated"]) == 660 * int(r["seeds"])
            assert int(r["generated"]) == sum(int(r[k]) for k in ("one","two","unresolved"))
        domain = counts_for(original, ("seeds","generated","one","two","unresolved","distinct_unresolved"))
        assert domain["seeds"] == 858
    else:
        assert {tuple(int(r[k]) for k in ("second","third","fourth")) for r in original} == set(prefixes11())
        for r in original:
            assert int(r["connected"]) == int(r["two"]) + int(r["unresolved"])
            assert int(r["patterns"]) >= int(r["connected"])
            assert int(r["distinct_unresolved"]) <= int(r["unresolved"])
        domain = counts_for(original, ("orders","patterns","connected","two","unresolved","distinct_unresolved"))
        assert domain["orders"] == undirected_orders12()
    merged = row(build / f"{branch}_pending.csv")
    assert merged["before_merge"] == domain["distinct_unresolved"]
    rows = csv_rows(build / f"{branch}_lift12")
    assert len(rows) == 8
    for r in rows:
        assert int(r["classes"]) <= int(r["seeds"]) <= 2 * int(r["classes"])
        assert int(r["generated"]) == 156 * int(r["seeds"])
        assert int(r["generated"]) == sum(int(r[k]) for k in OUTCOMES)
    lifts = counts_for(rows, ("classes","seeds","generated","distinct_unresolved",*OUTCOMES))
    assert lifts["classes"] == merged["distinct"]
    n = merged["distinct"]
    indices = {0, n // 3, 2 * n // 3, n - 1}
    seeds = []
    rows_read = 0
    with (build / f"{branch}_pending.tsv").open() as source:
        for i, line in enumerate(source):
            rows_read += 1
            if i in indices:
                seeds.append(tuple(map(int, line.split()[2:])))
    assert rows_read == n
    for seed in seeds:
        assert structural_signature(seed) == (12,)
        can_gain_two = any(len(breakpoints(apply(seed, move))) <= 10 for move in moves_at(range(12)))
        assert can_gain_two == (branch == "single11_from9")
        for a in range(13):
            q = expanded_word(seed, (a,))
            cuts = breakpoints(q)
            i, = set(range(13)) - set(cuts)
            for j in cuts:
                p12 = apply(q, f"R{min(i,j)}:{max(i,j)}")
                assert structural_signature(p12) == (13,) and any(x < 0 for x in p12)
    return {"domain": domain, "merged": merged, "lifts": lifts}


def verify(build, tables):
    from run16 import DATA, D10, DENSE, TARGETS, PRIOR, row

    result = {"dense": {}, "decisions": {}, "catalogues12": {}, "size15": {}, "single": {}}
    result["local_patterns"] = audit_local_patterns()
    result["patterns"] = {}
    for k in range(4,11):
        r = row(build / f"patterns/patterns{k}.csv")
        assert r["length"] == k and r["retained"] == PAIR_PATTERNS[k]
        assert r["without_two"] == r["local_cheap"] + r["retained"]
        result["patterns"][str(k)] = r
    local = csv_rows(build / "local")
    assert {int(r["shard"]) for r in local} == set(range(8))
    for r in local:
        assert int(r["generated"]) == 858 * int(r["seeds"])
        assert int(r["generated"]) == sum(int(r[k]) for k in OUTCOMES)
    result["local"] = counts_for(local, ("seeds","generated","distinct_unresolved",*OUTCOMES))
    assert result["local"]["seeds"] == 858
    via = list(read_csv([build / "via_two.csv"]))
    result["via_two"] = {r["signature"]: {k:int(v) for k,v in r.items() if k != "signature"} for r in via}
    assert set(result["via_two"]) == {"3-10","5-8"} and all(int(r["seeds"]) == 22 for r in via)
    unsigned = csv_rows(build / "unsigned")
    assert {int(r["second"]):int(r["patterns"]) for r in unsigned} == unsigned_counts()
    result["unsigned"] = counts_for(unsigned, ("patterns","connected","distinct_unresolved",*OUTCOMES))
    global_prior = {sig(f): read_orbits(DATA / f"diametrais_12_{f}.tsv",sig(f)) for f in PRIOR}
    known = {}
    with TemporaryDirectory() as folder, ExitStack() as stack:
        temp = Path(folder) / "remaining.tsv"
        replay_records = Replay(stack, tables, D10)
        def step(source, name, limit):
            counts = replay_records.verify(source, sorted((build / name).glob("part*.csv")), limit, temp)
            assert not counts.get("budget"), name
            tail = build / f"{name}_remaining.tsv"
            assert sha256(temp) == sha256(tail)
            result["decisions"][name] = counts
            return tail
        def chain(phase):
            source = build / f"{phase}_pending.tsv"
            tail = step(source, f"{phase}_positive", 8)
            return step(tail, f"{phase}_exact", 8)
        def catalogue(family, sources):
            path = build / f"catalogo12_{family}.tsv"
            domain = sig(family)
            reps, words, sizes = read_orbits(path, domain)
            assert words == set().union(*(read_orbits(p, domain)[1] for p in sources))
            ref, _ = verify_search(path, sorted((build / f"reference12_{family}").glob("*.csv")), 8)
            assert ref == ({(family,"excluded"): len(reps)} if reps else {})
            known[domain] = (reps,words,sizes)
            result["catalogues12"][family] = dict(classes=len(reps), words=len(words), orbit_sizes=sizes,
                                                  reference=sum(ref.values()))
        up = step(build / "unsigned_pending.tsv", "unsigned_exact", 8)
        assert not up.stat().st_size
        local, via310, via58 = (chain(phase) for phase in ("local","two_3-10","two_5-8"))
        for short, n in DENSE:
            family = label((short,13-short))
            data = audit_dense(build,short,n)
            merged = row(build / f"dense_{family}_pending.csv")
            assert merged["before_merge"] == data["distinct_unresolved"]
            data["merged"] = merged["distinct"]
            tail = chain(f"dense_{family}")
            assert sum(result["decisions"][f"dense_{family}_positive"].values()) == merged["distinct"]
            result["dense"][family] = data
            extra = {"3-10": [local,via310], "5-8": [via58]}.get(family,[])
            catalogue(family,[tail,*extra])
        branches = ["single11_from9"]
        if (build / "single11_dense_lift12_exact_remaining.tsv").exists():
            branches.append("single11_dense")
        single_sources = [up]
        for branch in branches:
            data = audit_lifts(build,branch)
            assert data["lifts"]["distinct_unresolved"] == row(build / f"{branch}_lift12_pending.csv")["before_merge"]
            single_sources.append(chain(f"{branch}_lift12"))
            result["single"][branch] = data
        targets = dict(TARGETS)
        if (build / "catalogo12_13.tsv").exists():
            assert len(branches) == 2
            catalogue("13",single_sources)
            targets["2-14"] = ("13",)
        for family, needed in targets.items():
            audit = audit_size15(build, family, global_prior | {sig(x):known[sig(x)] for x in needed})
            source = build / f"size15_{family}_pending.tsv"
            tail = step(source, f"positive15_{family}", 10)
            step(tail, f"exact15_{family}", 10)
            assert sum(result["decisions"][f"positive15_{family}"].values()) == audit["distinct"]
            result["size15"][family] = audit
    return json.loads(json.dumps(result))

