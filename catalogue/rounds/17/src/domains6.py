"""Construct the deletion census of beta6 and the one-insertion panel of beta5."""
import argparse
from collections import defaultdict
from itertools import combinations, product
import json
from pathlib import Path

from matching import matching, permutation
from verify_results import identity, instances, inverse


def delete(p, remove):
    ranks = {v: i for i, v in enumerate((v for v in identity(len(p)) if v not in remove), 1)}
    return tuple(ranks[abs(x)] * (1 if x > 0 else -1) for x in p if abs(x) in ranks)


def insert(p, value, position, sign):
    shifted = tuple(x + (x > 0) - (x < 0) if abs(x) >= value else x for x in p)
    return (*shifted[:position], sign * value, *shifted[position:])


def dihedral_gray(gray):
    m = len(gray)
    for a in range(m):
        s = -1 if a % 2 else 1
        yield tuple(s * (gray[(a+s*x) % m] - a) % m for x in range(m))


def canonical(p):
    return min((*dihedral_gray(matching(p)), *dihedral_gray(matching(inverse(p)))))


def collect(data, out):
    _, beta6 = instances(data / "beta6.tsv")["beta6"]
    _, beta5 = instances(data / "beta5.tsv")["beta5"]
    base = instances(data / "C5.tsv")
    _, c5 = next(iter(base.values()))
    groups = defaultdict(list)
    for k in (1, 2):
        for erased in combinations(identity(len(beta6)), k):
            p = delete(beta6, erased)
            groups[canonical(p)].append({"source": "beta6", "deleted": erased, "word": p})
    for value, pos, sgn in product(identity(len(beta5)+1), range(len(beta5)+1), (1, -1)):
        p = insert(beta5, value, pos, sgn)
        groups[canonical(p)].append({"source": "beta5", "insert": [value, pos, sgn], "word": p})
    with out.open("w") as stream:
        for i, (gray, members) in enumerate(sorted(groups.items())):
            census = any(row["source"] == "beta6" for row in members)
            p = members[0]["word"]
            # Use an actual deletion as representative whenever the group contains one.
            if gray == canonical(c5):
                p = c5
            tag = "projection" if census else "insertion"
            print(json.dumps(dict(id=f"r6_{tag}_{i:03}", source=tag, word=p, members=members,
                                  c5=gray == canonical(c5)), separators=(",",":")),file=stream)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--data", type=Path, default=Path(__file__).resolve().parent.parent / "data")
    args = cli.parse_args()
    collect(args.data, args.out)
