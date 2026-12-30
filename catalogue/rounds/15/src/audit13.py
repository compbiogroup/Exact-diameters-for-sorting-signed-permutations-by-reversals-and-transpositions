"""Verify the coverage ledger and replay the certificates of Round 13."""

import argparse
from collections import Counter
from contextlib import ExitStack
from csv import DictReader
import hashlib
from itertools import combinations
import json
import mmap
from pathlib import Path

from audit import check_block_orders, signed_index, structural_signature
from verify_results import apply, instances, parse, reduce, replay

DIAMETERS = (0, 1, 2, 3, 4, 4, 5, 6, 6, 7, 8, 8, 9, 9, 10, 11)


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def audit_layouts(path):
    masks = [(sum(1 << j for j in triple), triple) for triple in combinations(range(13), 3)]
    representatives = set()
    for a, A in masks:
        for b, B in masks:
            if a >= b or a & b:
                continue
            orbit = [tuple(sorted((sum(1 << ((j + s * x) % 13) for x in A),
                                   sum(1 << ((j + s * x) % 13) for x in B))))
                     for j in range(13) for s in (-1, 1)]
            representatives.add(min(orbit))
    rows = list(DictReader(path.open()))
    assert [(int(r["first_mask"]), int(r["second_mask"])) for r in rows] == sorted(representatives)
    assert [int(r["layout"]) for r in rows] == list(range(700))
    return rows


def read_csv(paths):
    for path in paths:
        with path.open() as stream:
            yield from DictReader(stream)


def counts_for(rows, columns):
    return {key: sum(int(r[key]) for r in rows) for key in columns}


def audit_generation(build):
    local = list(read_csv(sorted((build / "local").glob("part*.csv"))))
    assert {int(r["shard"]) for r in local} == set(range(8))
    for r in local:
        assert int(r["expanded"]) == 286 * int(r["seeds"])
        assert int(r["generated"]) == 3 * int(r["expanded"])
        assert int(r["generated"]) == sum(int(r[k]) for k in ("unresolved", "one", "two", "generic"))
    local_counts = counts_for(local, ("seeds", "expanded", "generated", "unresolved", "one",
                                     "two", "generic", "distinct_unresolved"))
    assert local_counts["seeds"] == 1178
    layouts = audit_layouts(build / "layouts.csv")
    blocked = sorted(read_csv(sorted((build / "blocked").glob("part*.csv"))),
                     key=lambda r: int(r["layout"]))
    assert len(blocked) == len(layouts)
    for row, layout in zip(blocked, layouts, strict=True):
        assert all(row[k] == layout[k] for k in layout)
        assert int(row["connected"]) == sum(int(row[k]) for k in ("unresolved", "one", "two", "generic"))
        assert 0 <= int(row["connected"]) <= (16 - int(row["sealed"])) * 46080
    blocked_counts = counts_for(blocked, ("sealed", "connected", "unresolved", "one",
                                         "two", "generic", "distinct_unresolved"))
    blocked_counts.update(layouts=len(layouts), active=sum(int(r["connected"]) > 0 for r in blocked))
    if (build / "pilot/active.csv").exists():
        for row in read_csv([build / "pilot/active.csv"]):
            assert row == blocked[int(row["layout"])]
    return {"local": local_counts, "blocked": blocked_counts}


def audit_local_patterns():
    identity = (1, 2)
    generators = ("R0:1", "R0:2", "R1:2", "T0:1:2")
    depth_one = {apply(identity, m) for m in generators}
    depth_two = {apply(p, m) for p in depth_one for m in generators} - depth_one - {identity}
    actual = [{p for p in words if structural_signature(p) == (3,)} for words in (depth_one, depth_two)]
    assert actual == [{(2, 1)}, {(-1, -2), (-2, 1), (2, -1)}]
    orders = {(1, -2, -3), (1, -3, 2), (1, 3, -2)}
    base = (1, 2, 3)

    def oriented(word, anchor, direction):
        begin = next(i for i, x in enumerate(word) if abs(x) == anchor)
        sign = 1 if word[begin] > 0 else -1
        return tuple(sign * word[(begin + i * direction * sign) % 3] for i in range(3))

    for order in orders:
        for chosen in base:
            for direction in (-1, 1):
                rank = {x: i for i, x in enumerate(oriented(base, chosen, direction), 1)}
                normalized = tuple(rank[abs(x)] * (1 if x > 0 else -1)
                                   for x in oriented(order, chosen, direction))
                assert normalized in orders
    return {"one_move": len(actual[0]), "two_moves": len(actual[1]),
            "three_arc_symmetries": 18, "four_arc_symmetries": check_block_orders()}


class Replay:
    def __init__(self, stack, tables, catalog):
        self.catalog = {p for _, p in instances(catalog).values()}
        self.bfs = {}
        for n in range(1, 10):
            stream = stack.enter_context((tables / f"dist_{n}.bin").open("rb"))
            self.bfs[n] = stack.enter_context(mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ))

    def check(self, word, entry, limit):
        assert int(entry["limit"]) == limit
        if entry["status"] != "found":
            assert entry["status"] in ("deferred", "excluded", "budget")
            assert entry["bound"] == "-1" and not entry["prefix"] and not entry["method"]
            return
        prefix = parse(entry["prefix"])
        bound = int(entry["bound"])
        q = replay(word, prefix)
        core = reduce(q)
        method = entry["method"]
        if method == "bfs":
            d = self.bfs[len(core)][signed_index(core)] if core else 0
        elif method == "wdm":
            d = len(core) + 1 - len(structural_signature(core))
        elif method == "diameter":
            d = DIAMETERS[len(core)]
        else:
            assert method == "catalog10" and len(core) == 10 and core not in self.catalog
            d = 7
        assert d == bound and len(prefix) + bound <= limit

    def verify(self, source, decisions, limit, output=None):
        totals = Counter()
        remaining = set()
        with ExitStack() as stack:
            readers = [DictReader(stack.enter_context(path.open())) for path in decisions]
            count = 0
            for i, line in enumerate(stack.enter_context(source.open())):
                row = next(readers[i % len(readers)])
                name, _, *entries = line.split()
                assert name == row["id"]
                self.check(tuple(map(int, entries)), row, limit)
                totals[row["status"]] += 1
                count += 1
                if row["status"] != "found":
                    remaining.add(name)
            assert all(next(reader, None) is None for reader in readers)
        assert count == sum(totals.values())
        if output is not None:
            with source.open() as f, output.open("w") as out:
                for line in f:
                    if line.split(maxsplit=1)[0] in remaining:
                        out.write(line)
        return dict(totals)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("generation", "decisions", "patterns"))
    parser.add_argument("build", type=Path)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--catalog10", type=Path)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--logs", type=Path)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.mode == "patterns":
        result = audit_local_patterns()
    elif args.mode == "generation":
        result = audit_generation(args.build)
    else:
        with ExitStack() as stack:
            audit = Replay(stack, args.tables, args.catalog10)
            result = audit.verify(args.source, sorted(args.logs.glob("part*.csv")), args.limit, args.out)
    print(json.dumps(result, sort_keys=True, indent=2))
