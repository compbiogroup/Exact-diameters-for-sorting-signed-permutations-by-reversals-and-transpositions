"""Independently audit support coverage, symmetry classes and literal moves."""

from collections import Counter
from itertools import combinations

from audit import all_images, cross_prefixes, structural_signature, two_adj_moves
from audit13 import counts_for, read_csv
from domains6 import dihedral_gray
from matching import cycles_of, matching
from verify_results import apply, breakpoints, identity, instances, inverse, moves_at, reduce, replay

TARGETS = ("2-3-5-6", "2-4-4-6", "2-4-5-5")
DENSE = (("3-5-5", 1434), ("4-4-5", 1815))
OUTCOMES = ("unresolved", "one", "two", "generic")
EMPTY = {(2, 11), (2, 4, 7), (2, 5, 6)}
INPUT_CATALOGUES = ((2, 3, 8), (3, 3, 7), (3, 4, 6))
NEW_CATALOGUES = ((3, 5, 5), (4, 4, 5))


def sigkey(signature):
    return "-".join(map(str, signature))


def signature(label):
    return tuple(map(int, label.split("-")))


def affected_lengths(target):
    result = {}
    parts = list(target[1:])
    for j, a in enumerate(parts):
        core = tuple(sorted([*parts[:j], a - 1, *parts[j + 1:]]))
        if core not in EMPTY:
            result.setdefault(core, set()).add(a - 1)
    return result


def catalogue_paths(data, build):
    return {s: data / f"diametrais_12_{sigkey(s)}.tsv" for s in INPUT_CATALOGUES} | {
        s: build / f"catalogo12_{sigkey(s)}.tsv" for s in NEW_CATALOGUES
    }


def audit_local(build):
    rows = list(read_csv(sorted((build / "local").glob("part*.csv"))))
    assert sorted(int(r["shard"]) for r in rows) == list(range(8))
    for row in rows:
        assert int(row["expanded"]) == 286 * int(row["seeds"])
        assert int(row["generated"]) == 3 * int(row["expanded"])
        assert int(row["generated"]) == sum(int(row[k]) for k in OUTCOMES)
    counts = counts_for(rows, ("seeds", "expanded", "generated", *OUTCOMES, "distinct_unresolved"))
    assert counts["seeds"] == 127
    return counts


def dihedral_supports(sig):
    def images(mask):
        positions = [i for i in range(13) if (mask >> i) & 1]
        return [sum(1 << ((d + s * i) % 13) for i in positions)
                for d in range(13) for s in (1, -1)]

    masks = {k: {sum(1 << i for i in cuts) for cuts in combinations(range(13), k)} for k in sig}
    images_of = {mask: images(mask) for group in masks.values() for mask in group}
    choices = set()
    for a in masks[sig[0]]:
        for b in masks[sig[1]]:
            if a & b:
                continue
            c = ((1 << 13) - 1) ^ (a | b)
            if sig[0] == sig[1]:
                transformed = [(*sorted((x, y)), z) for x, y, z in
                               zip(images_of[a], images_of[b], images_of[c], strict=True)]
            else:
                transformed = [(x, *sorted((y, z))) for x, y, z in
                               zip(images_of[a], images_of[b], images_of[c], strict=True)]
            choices.add(min(transformed))
    return sorted(choices)


def audit_dense(build, label, n):
    layouts = list(read_csv([build / f"layouts_{label}.csv"]))
    assert len(layouts) == n
    assert [int(r["layout"]) for r in layouts] == list(range(n))
    masks = ("first_mask", "second_mask", "third_mask")
    assert [tuple(int(r[field]) for field in masks) for r in layouts] == dihedral_supports(signature(label))
    rows = list(read_csv(sorted((build / f"dense_{label}").glob("part*.csv"))))
    per_first_pair = 4 * 377 if label == "3-5-5" else 32 * 32
    for row, layout in zip(rows, layouts, strict=True):
        assert all(row[k] == layout[k] for k in layout)
        assert int(row["connected"]) == sum(int(row[k]) for k in OUTCOMES)
        assert 0 <= int(row["connected"]) <= (per_first_pair - int(row["sealed"])) * 377
        assert int(row["distinct_unresolved"]) <= int(row["unresolved"])
    control = list(read_csv(sorted((build / f"control_{label}").glob("layout*.csv"))))
    assert sorted(int(r["layout"]) for r in control) == [0, n // 3, 2 * n // 3, n - 1]
    assert all(row == rows[int(row["layout"])] for row in control)
    totals = counts_for(rows, ("sealed", "connected", *OUTCOMES, "distinct_unresolved"))
    totals.update(layouts=n, placements_with_words=sum(int(r["connected"]) > 0 for r in rows),
                  literal_layouts=len(control))
    expected = {"3-5-5": 170_158_736, "4-4-5": 139_092_932}
    assert totals["connected"] == expected[label]
    return totals


def audit_macro_bfs():
    result = {}
    for n in (2, 3, 4):
        moves = moves_at(range(n + 1))
        seen = layer = {identity(n)}
        sizes = []
        for _ in range(2):
            layer = {apply(p, m) for p in layer for m in moves} - seen
            seen |= layer
            sizes.append(sum(structural_signature(p) == (n + 1,) for p in layer))
        result[str(n + 1)] = sizes
    assert result == {"3": [1, 3], "4": [0, 16], "5": [0, 7]}
    return result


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


def audit_catalog(path, sig, local=None):
    roots, words, sizes = read_orbits(path, sig)
    result = dict(classes=len(roots), words=len(words), orbit_sizes=dict(sorted(sizes.items())))
    if local is not None:
        seeds, local_words, _ = read_orbits(local, sig)
        assert local_words <= words
        feasible = {matching(p) for p in ((2, 1), (-1, -2), (-2, 1), (2, -1))}
        closable = set()
        for p in words:
            g = matching(p)
            c = next(x for x in cycles_of(g)[0] if len(x) == 6)
            if tuple(c.index(g[x]) for x in c) in feasible:
                closable.add(p)
        assert closable == local_words
        result.update(local_classes=len(seeds), local_words=len(closable))
    return result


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


def audit_seed_counts(build, label, paths):
    target = signature(label)
    affected = affected_lengths(target)
    rows = list(read_csv(sorted((build / f"size15_{label}").glob("part*.csv"))))
    assert {(int(r["shard"]), signature(r["source"])) for r in rows} == {
        (i, core) for i in range(8) for core in affected}
    assert len(rows) == 8 * len(affected)
    totals = {}
    for core, lengths in affected.items():
        chosen = [r for r in rows if signature(r["source"]) == core]
        fourth = sum(k for k in core if k in lengths)
        for row in chosen:
            assert int(row["expanded"]) == 560 * int(row["seeds"])
            assert int(row["generated"]) == fourth * 3 * int(row["expanded"])
            assert int(row["generated"]) == sum(int(row[k]) for k in OUTCOMES)
        dihedral = set()
        for _, p in instances(paths[core]).values():
            for word in (p, inverse(p)):
                dihedral.add(min(dihedral_gray(matching(word))))
        summary = counts_for(chosen, ("seeds", "expanded", "generated", *OUTCOMES))
        assert summary["seeds"] == len(dihedral)
        totals[sigkey(core)] = summary
    return totals


def audit_samples15(build, paths):
    roots = {s: read_orbits(path, s) for s, path in paths.items()}
    orders = ((3, 2, 1), (-2, -3, 1), (3, -1, -2))
    choices = list(combinations(range(16), 3))
    moves = moves_at(range(16))

    def tail(p):
        b = len(breakpoints(p))
        if b <= 12:
            return True
        if b != 13:
            return False
        q = reduce(p)
        sig = structural_signature(q)
        return (len(sig) >= 5 or sig.count(2) >= 2 or sig in EMPTY
                or (sig in roots and q not in roots[sig][1]))

    def short(p):
        g = matching(p)
        if any(len(breakpoints(apply(p, m))) <= 14 for m in two_adj_moves(g)):
            return "one"
        if any(tail(replay(p, prefix)) for prefix in cross_prefixes(p, g)):
            return "two_cycle"
        for m in moves:
            q = apply(p, m)
            if len(breakpoints(q)) == 15 and any(tail(apply(q, op)) for op in two_adj_moves(matching(q))):
                return "two_general"
        return "requires_search"

    results = {}
    for label in TARGETS:
        target = signature(label)
        _, pending, sizes = read_orbits(build / f"size15_{label}_pending.tsv", target)
        sample = set()
        generated = 0
        for core, affected in affected_lengths(target).items():
            reps = roots[core][0]
            count = min(len(reps), 12)
            for j in range(count):
                p = reps[j * len(reps) // count]
                for i in (0, 47, 105, 255, 400, 559):
                    q = expanded_word(p, choices[i])
                    cuts = breakpoints(q)
                    adj = set(range(16)) - set(cuts)
                    cycles, cycle_of = cycles_of(matching(q))
                    selected = [cut for cut in cuts if len(cycles[cycle_of[2 * cut]]) // 2 in affected]
                    assert len(selected) == sum(k for k in core if k in affected)
                    for cut in selected:
                        for order in orders:
                            p15 = inverse_pattern(q, sorted(adj | {cut}), order)
                            assert structural_signature(p15) == target
                            sample.add(p15)
                            generated += 1
        counts = Counter()
        for p in sorted(sample):
            result = short(p)
            if result == "requires_search":
                assert p in pending, ("unrepresented class in the literal audit", p)
            counts[result] += 1
        results[label] = dict(counts, sampled=len(sample), generated=generated,
                              pending_classes=sum(sizes.values()))
    return results
