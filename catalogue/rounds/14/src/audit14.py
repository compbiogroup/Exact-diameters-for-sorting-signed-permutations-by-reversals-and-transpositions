"""Independent checks of the support census, catalogues and literal operations."""

from collections import Counter
from itertools import combinations

from audit import all_images, cross_prefixes, structural_signature, two_adj_moves
from audit13 import counts_for, read_csv
from matching import cycles_of, matching
from verify_results import apply, breakpoints, identity, instances, moves_at, reduce, replay


def audit_generation(build):
    local = list(read_csv(sorted((build / "local").glob("part*.csv"))))
    assert sorted(int(r["shard"]) for r in local) == list(range(6))
    outcomes = ("unresolved", "one", "two", "generic")
    for row in local:
        assert int(row["expanded"]) == 286 * int(row["seeds"])
        assert int(row["generated"]) == 3 * int(row["expanded"])
        assert int(row["generated"]) == sum(int(row[k]) for k in outcomes)
    local_counts = counts_for(local, ("seeds", "expanded", "generated", *outcomes, "distinct_unresolved"))
    assert local_counts["seeds"] == 212

    def masks(k):
        for support in combinations(range(13), k):
            images = tuple(sum(1 << ((delta + sign * x) % 13) for x in support)
                           for delta in range(13) for sign in (1, -1))
            yield images[0], images

    triples, quadruples = tuple(masks(3)), tuple(masks(4))
    representatives = {min(zip(a, b)) for x, a in triples for y, b in quadruples if not x & y}
    layouts = list(read_csv([build / "layouts.csv"]))
    assert len(layouts) == len(representatives) == 2340
    assert [(int(r["first_mask"]), int(r["second_mask"])) for r in layouts] == sorted(representatives)
    assert [int(r["layout"]) for r in layouts] == list(range(len(layouts)))
    blocked = list(read_csv(sorted((build / "blocked").glob("part*.csv"))))
    for row, layout in zip(blocked, layouts, strict=True):
        assert all(row[k] == layout[k] for k in layout)
        assert int(row["after_local_filter"]) == sum(int(row[k]) for k in outcomes)
        assert int(row["after_local_filter"]) <= int(row["connected"])
        assert 0 <= int(row["connected"]) <= (192 - int(row["sealed"])) * 3840
    fields = ("sealed", "connected", "after_local_filter", *outcomes, "distinct_unresolved")
    blocked_counts = counts_for(blocked, fields)
    blocked_counts.update(layouts=len(layouts), active=sum(int(r["connected"]) > 0 for r in blocked))
    control = list(read_csv(sorted((build / "control").glob("layout*.csv"))))
    assert len({row["layout"] for row in control}) == len(control) == 10
    for row in control:
        assert row == blocked[int(row["layout"])]
    return {"local": local_counts, "blocked": blocked_counts, "literal_layouts": len(control)}


def audit_size15(build):
    rows = list(read_csv(sorted((build / "size15").glob("part*.csv"))))
    assert sorted(int(r["shard"]) for r in rows) == list(range(8))
    outcomes = ("unresolved", "one", "two", "generic")
    for row in rows:
        assert int(row["expanded"]) == 560 * int(row["seeds"])
        assert int(row["generated"]) == 18 * int(row["expanded"])
        assert int(row["valid_signature"]) == sum(int(row[k]) for k in outcomes)
        assert int(row["valid_signature"]) == int(row["generated"])
    return counts_for(rows, ("seeds", "expanded", "generated", "valid_signature",
                             *outcomes, "distinct_unresolved"))


def audit_macro_bfs():
    result = {}
    for n, limit in ((2, 2), (3, 2), (5, 3)):
        moves = moves_at(range(n + 1))
        seen = layer = {identity(n)}
        counts = []
        for _ in range(limit):
            layer = {apply(p, m) for p in layer for m in moves} - seen
            seen |= layer
            counts.append(sum(structural_signature(p) == (n + 1,) for p in layer))
        result[str(n + 1)] = counts
    assert result["3"] == [1, 3] and sum(result["4"]) == 16 and sum(result["6"]) == 672
    return result


def read_orbits(catalog, signature):
    known, sizes = set(), Counter()
    for _, word in instances(catalog).values():
        assert structural_signature(word) == signature
        images = all_images(word)
        assert known.isdisjoint(images)
        known.update(images)
        sizes[len(images)] += 1
    return known, dict(sorted(sizes.items()))


def audit_catalog(catalog, local_words):
    known, sizes = read_orbits(catalog, (3, 4, 6))
    local, _ = read_orbits(local_words, (3, 4, 6))
    feasible = {matching(p) for p in ((2, 1), (-1, -2), (-2, 1), (2, -1))}
    closable = 0
    for p in known:
        gray = matching(p)
        cuts = next(c for c in cycles_of(gray)[0] if len(c) == 6)
        closable += tuple(cuts.index(gray[x]) for x in cuts) in feasible
    return {
        "classes": sum(sizes.values()),
        "words": len(known),
        "orbit_sizes": sizes,
        "classes_from_local_branch": len(instances(local_words)),
        "all_in_local_branch": local == known,
        "words_with_local_triangle": closable,
    }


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
    out = list(word[:cuts[0]])
    for block in order:
        lo, hi = cuts[abs(block) - 1:abs(block) + 1]
        segment = word[lo:hi]
        out.extend(segment if block > 0 else (-v for v in reversed(segment)))
    out.extend(word[cuts[-1]:])
    return tuple(out)


def audit_sample15(catalog337, catalog346, exact_input):
    roots337, _ = read_orbits(catalog337, (3, 3, 7))
    roots346, _ = read_orbits(catalog346, (3, 4, 6))
    exact_words, sizes = read_orbits(exact_input, (2, 3, 4, 7))
    known = roots337 | roots346
    known_signatures = {(3, 3, 7), (3, 4, 6)}
    orders = ((3, 2, 1), (-2, -3, 1), (3, -1, -2))
    options = list(combinations(range(16), 3))
    sample = set()
    reverse_count = 0
    for catalog, affected in ((catalog337, 3), (catalog346, 6)):
        seeds = list(instances(catalog).values())
        for j in range(18):
            _, p = seeds[j * len(seeds) // 18]
            for i in (0, 47, 105, 255, 400, 559):
                q = expanded_word(p, options[i])
                cycles, cycle_of = cycles_of(matching(q))
                cuts = breakpoints(q)
                adj = set(range(16)) - set(cuts)
                assert len(adj) == 3
                selected = [cut for cut in cuts if len(cycles[cycle_of[2 * cut]]) == 2 * affected]
                assert len(selected) == 6
                for other in selected:
                    for order in orders:
                        w = inverse_pattern(q, sorted(adj | {other}), order)
                        assert structural_signature(w) == (2, 3, 4, 7)
                        sample.add(w)
                        reverse_count += 1

    def tail(q):
        b = len(breakpoints(q))
        if b <= 12:
            return True
        if b != 13:
            return False
        core = reduce(q)
        sig = structural_signature(core)
        return len(sig) >= 5 or sig == (2, 4, 7) or (sig in known_signatures and core not in known)

    moves = moves_at(range(16))

    def short_result(p):
        g = matching(p)
        if any(len(breakpoints(apply(p, m))) <= 14 for m in two_adj_moves(g)):
            return "one"
        if any(tail(replay(p, path)) for path in cross_prefixes(p, g)):
            return "two_cycle"
        for move in moves:
            q = apply(p, move)
            if len(breakpoints(q)) == 15 and any(tail(apply(q, m)) for m in two_adj_moves(matching(q))):
                return "two_general"
        assert p in exact_words, ("uncertified independent sample", p)
        return "exact_input"

    counts = Counter(short_result(p) for p in sorted(sample))
    assert sum(counts.values()) == len(sample)
    for _, p in instances(exact_input).values():
        assert short_result(p) == "exact_input"
    return dict(counts, total=len(sample), reverse_count=reverse_count, exact_classes=sum(sizes.values()))
