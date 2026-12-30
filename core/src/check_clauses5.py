"""Verify the short-pattern clauses using literal signed operations."""
import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from sat_n13 import extremities
from verify_results import apply, identity, moves_at


def new_edges(p):
    labels = extremities(p)
    return sorted((min(a,b), max(a,b)) for a,b in zip(labels[::2], labels[1::2]) if a // 2 != b // 2)


def audit(path):
    ids = {edge: i for i, edge in enumerate(combinations(range(28), 2))}
    with path.open() as f:
        by_size = {2: set(), 3: set(), 5: set()}
        for line in f:
            values = tuple(map(int, line.split()))
            assert len(values) in by_size and values not in by_size[len(values)]
            by_size[len(values)].add(values)
    operations = moves_at(range(14))
    one = [apply(identity(13), a) for a in operations]
    pairs = {tuple(ids[e] for e in es) for w in one for es in combinations(new_edges(w), 2)}
    assert pairs == by_size[2]
    two = set()
    for p in one:
        for move in operations:
            two.update(tuple(ids[e] for e in es) for es in combinations(new_edges(apply(p, move)), 3))
    assert by_size[3] <= two
    assert all(any(c in pairs for c in combinations(es,2)) for es in two - by_size[3])
    visited = {identity(4)}
    frontier = visited
    moves = moves_at(range(5))
    for _ in range(3):
        frontier = {apply(w, m) for w in frontier for m in moves}
        visited |= frontier
    patterns = {tuple(e) for p in visited if len(e := new_edges(p)) == 5}
    def lift(edges, cuts):
        return tuple(sorted(ids[2 * cuts[a // 2] + a % 2, 2 * cuts[b // 2] + b % 2] for a,b in edges))
    supported = {lift(es, cuts) for es in patterns for cuts in combinations(range(14),5)}
    assert by_size[5] <= supported
    return {"stored": {k: len(v) for k,v in by_size.items()}, "unreduced_triples": len(two),
            "supported_five_edge_patterns": len(supported)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("clauses", type=Path)
    print(json.dumps(audit(parser.parse_args().clauses), sort_keys=True))
