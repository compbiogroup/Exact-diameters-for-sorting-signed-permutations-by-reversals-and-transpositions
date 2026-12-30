"""Independently check recovered orbits and replay a panel of reverse extensions."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from audit import all_images, cross_prefixes, structural_signature, two_adj_moves
from matching import cycles_of, matching
from verify_results import apply, breakpoints, instances, inverse, reduce, replay


def read_orbits(catalog, signature):
    known = set()
    sizes = Counter()
    for _, word in instances(catalog).values():
        assert structural_signature(word) == signature
        images = all_images(word)
        assert known.isdisjoint(images) and all(inverse(p) in images for p in images)
        known.update(images)
        sizes[len(images)] += 1
    return known, sizes


def local_triangle(gray, feasible):
    for cycle in cycles_of(gray)[0]:
        if len(cycle) != 6:
            continue
        labels = {v: i for i, v in enumerate(cycle)}
        if tuple(labels[gray[v]] for v in cycle) in feasible:
            return True
    return False


def audit_catalog(catalog, local_words):
    known, sizes = read_orbits(catalog, (3, 3, 7))
    classes = instances(catalog)
    local = {min(all_images(p)) for _, p in instances(local_words).values()}
    hits = sum(min(all_images(p)) in local for _, p in classes.values())
    feasible = {matching(p) for p in ((2, 1), (-1, -2), (-2, 1), (2, -1))}
    return {
        "classes": len(classes),
        "palavras": len(known),
        "tamanho_das_orbitas": dict(sorted(sizes.items())),
        "classes_alcancadas_pelo_fecho_local": hits,
        "classes_exigindo_segunda_geracao": len(classes) - hits,
        "palavras_com_fecho_local": sum(local_triangle(matching(p), feasible) for p in known),
    }


def expanded_word(word, shared):
    strips = [[]]
    for value in range(len(word) + len(shared) + 2):
        strips[-1].append(value)
        if value not in shared:
            strips.append([])
    q = list(strips[0][1:])
    for value in word:
        strip = strips[abs(value)]
        q.extend(strip if value > 0 else (-v for v in reversed(strip)))
    q.extend(strips[-2][:-1])
    q = tuple(q)
    assert len(q) == len(word) + len(shared) and reduce(q) == word
    return q


def inverse_pattern(word, cuts, order):
    out = list(word[:cuts[0]])
    for block in order:
        lo, hi = cuts[abs(block) - 1: abs(block) + 1]
        segment = word[lo:hi]
        out.extend(segment if block > 0 else (-v for v in reversed(segment)))
    out.extend(word[cuts[-1]:])
    return tuple(out)


def audit_sample15(catalog337, catalog238):
    roots337, _ = read_orbits(catalog337, (3, 3, 7))
    roots238, _ = read_orbits(catalog238, (2, 3, 8))
    known = roots337 | roots238
    signatures = {(3, 3, 7), (2, 3, 8)}
    orders = ((3, 2, 1), (-2, -3, 1), (3, -1, -2))
    rows = list(instances(catalog337).values())
    seeds = [rows[j * len(rows) // 24] for j in range(24)] + list(instances(catalog238).values())
    options = list(combinations(range(16), 3))
    cases = set()
    for signature, p in seeds:
        for i in (0, 47, 105, 255, 400, 559):
            q = expanded_word(p, options[i])
            gray = matching(q)
            cycles, cycle_of = cycles_of(gray)
            cuts = breakpoints(q)
            adj = set(range(16)) - set(cuts)
            assert len(adj) == 3
            affected = 7 if signature == "3-3-7" else 2
            for other in cuts:
                if len(cycles[cycle_of[2 * other]]) != 2 * affected:
                    continue
                for order in orders:
                    w = inverse_pattern(q, sorted(adj | {other}), order)
                    assert structural_signature(w) == (2, 3, 3, 8)
                    cases.add(w)

    def tail(q):
        b = len(breakpoints(q))
        if b <= 12:
            return True
        if b != 13:
            return False
        core = reduce(q)
        sig = structural_signature(core)
        return len(sig) >= 5 or sig in signatures and core not in known

    result = Counter()
    moves = list(combinations(range(16), 2)) + list(combinations(range(16), 3))
    encoded = [("R" if len(m) == 2 else "T") + ":".join(map(str, m)) for m in moves]
    for p in sorted(cases):
        g = matching(p)
        if any(len(breakpoints(apply(p, move))) <= 14 for move in two_adj_moves(g)):
            result["one"] += 1
        elif any(tail(replay(p, path)) for path in cross_prefixes(p, g)):
            result["two_cycle"] += 1
        else:
            for move in encoded:
                q = apply(p, move)
                if len(breakpoints(q)) != 15:
                    continue
                if any(tail(apply(q, second)) for second in two_adj_moves(matching(q))):
                    result["two_general"] += 1
                    break
            else:
                raise AssertionError(("uncertified independent sample", p))
    assert sum(result.values()) == len(cases)
    result["total"] = len(cases)
    return dict(result)


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("mode", choices=("catalog", "sample15"))
    ap.add_argument("catalog", type=Path)
    ap.add_argument("comparison", type=Path)
    args = ap.parse_args()
    function = audit_catalog if args.mode == "catalog" else audit_sample15
    print(json.dumps(function(args.catalog, args.comparison), indent=2, sort_keys=True))
