"""Audit the short certificates through literal operations on signed words."""

import argparse
from collections import Counter
from csv import DictReader
from itertools import combinations
from pathlib import Path

from domains6 import dihedral_gray
from matching import cycles_of, matching, permutation
from verify_results import apply, breakpoints, identity, instances, inverse, parse, reduce, replay


def signed_index(word):
    values = list(identity(len(word)))
    rank = 0
    signs = 0
    for i, x in enumerate(word):
        j = values.index(abs(x))
        rank = rank * len(values) + j
        values.pop(j)
        if x < 0:
            signs |= 1 << i
    return (rank << len(word)) | signs


def write_size_nine(encoded, tables, out):
    edges = list(combinations(range(20), 2))
    raw = encoded.read_bytes()
    distances = (tables / "dist_9.bin").read_bytes()
    assert len(raw) == 10 * 51_189 and distances.count(b"\x07") == 51_189
    seen = set()
    with out.open("w") as stream:
        for i in range(0, len(raw), 10):
            gray = [None] * 20
            for edge in raw[i:i + 10]:
                a, b = edges[edge]
                assert gray[a] is gray[b] is None
                gray[a], gray[b] = b, a
            p = permutation(gray)
            assert matching(p) == tuple(gray) and len(breakpoints(p)) == 10
            assert p not in seen and distances[signed_index(p)] == 7
            seen.add(p)
            print(f"d9_{i // 10}", "diametral", *p, file=stream)


def all_images(word):
    return {permutation(image) for q in (word, inverse(word))
            for image in dihedral_gray(matching(q))}


def check_block_orders():
    orders = {(1, 4, 3, 2), (1, -3, -4, 2), (1, 4, -2, -3)}
    base = (1, 2, 3, 4)

    def anchor(word, marker, direction):
        j = next(i for i, x in enumerate(word) if abs(x) == marker)
        sign = 1 if word[j] > 0 else -1
        return tuple(sign * word[(j + direction * sign * i) % 4] for i in range(4))

    for order in orders:
        for marker in base:
            for direction in (-1, 1):
                rank = {x: i for i, x in enumerate(anchor(base, marker, direction), 1)}
                changed = tuple(rank[abs(x)] * (1 if x > 0 else -1)
                                for x in anchor(order, marker, direction))
                assert changed in orders
    return len(orders) * len(base) * 2


def two_adj_moves(gray):
    cuts = len(gray) // 2
    forward = [gray[2 * i] // 2 if gray[2 * i] % 2 else None for i in range(cuts)]
    for a, b in enumerate(forward):
        if b is None:
            b = gray[2 * a] // 2
            if a < b and gray[2 * a + 1] == 2 * b + 1:
                yield f"R{a}:{b}"
        else:
            c = forward[b]
            if c is not None and ((a < b < c) or (b < c < a) or (c < a < b)):
                yield "T" + ":".join(map(str, sorted((a, b, c))))


def cross_prefixes(p, gray):
    cuts = len(gray) // 2
    for a in range(cuts):
        b = gray[2 * a] // 2
        if a >= b or gray[2 * a] != 2 * b + 1 or gray[2 * a + 1] != 2 * b:
            continue
        for c in range(a + 1, b):
            for u in (2 * c, 2 * c + 1):
                v = gray[u]
                d = v // 2
                if a <= d <= b:
                    continue
                i, j, k, l = sorted((a, b, c, d))
                if (u ^ v) & 1:
                    yield (f"T{i}:{j}:{k}", f"T{i}:{k}:{l}")
                elif d < a:
                    yield (f"R{i}:{k}", f"R{i + k - j}:{l}")
                else:
                    yield (f"R{j}:{l}", f"R{i}:{j + l - k}")


def structural_signature(word):
    return tuple(sorted(len(cycle) // 2 for cycle in cycles_of(matching(word))[0]))


def verify_size_fifteen(candidates, corepath):
    roots = set()
    for _, p in instances(corepath).values():
        images = all_images(p)
        assert all(inverse(q) in images for q in images)
        assert all(all_images(q) == images for q in images)
        assert roots.isdisjoint(images)
        roots.update(images)
    assert len(roots) == 182
    covered_core_signatures = {(2, 11), (2, 2, 9), (2, 3, 8), (2, 4, 7), (2, 5, 6)}
    counts = Counter()
    for group, p in instances(candidates).values():
        gray = matching(p)
        assert structural_signature(p) == tuple(map(int, group.split("-")))
        if any(len(breakpoints(apply(p, m))) <= 14 for m in two_adj_moves(gray)):
            counts[group, "one"] += 1
            continue
        for moves in cross_prefixes(p, gray):
            q = replay(p, moves)
            assert len(breakpoints(q)) <= 13
            if len(breakpoints(q)) <= 12:
                break
            core = reduce(q)
            assert len(core) == 12 and structural_signature(core) in covered_core_signatures
            if core not in roots:
                break
        else:
            raise AssertionError(("Uncertified n=15 permutation", group, p))
        counts[group, "two"] += 1
    return {f"{sig}/{kind}": value for (sig, kind), value in sorted(counts.items())}


def verify_search(candidates, logs, horizon):
    entries = instances(candidates)
    remaining = set(entries)
    counts = Counter()
    reserved = []
    for path in logs:
        with path.open() as stream:
            for row in DictReader(stream):
                ident = row["id"]
                remaining.remove(ident)
                group, p = entries[ident]
                status = row["status"]
                assert int(row["limit"]) == horizon and status in ("found", "excluded", "budget")
                operations = parse(row["scenario"])
                assert replay(p, operations) == identity(len(p))
                assert (len(operations) <= horizon) == (status == "found")
                counts[group, status] += 1
                if status != "found":
                    reserved.append((ident, group, p, status))
    assert not remaining
    return counts, reserved


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidates", type=Path)
    parser.add_argument("roots", type=Path)
    args = parser.parse_args()
    print("Block symmetries:", check_block_orders())
    print(verify_size_fifteen(args.candidates, args.roots))
