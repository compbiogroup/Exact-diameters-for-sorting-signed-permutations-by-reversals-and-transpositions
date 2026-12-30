"""Replay the size-12 lower certificates independently of the discovery runs."""
import argparse
from pathlib import Path
from collections import Counter
import json
import os
from reproduce import Campaign, CATALOGUE, ROOT, require, rows, call, words

def audit(logs):
    seeds = words(CATALOGUE)
    require(len(seeds) == 1420, "unexpected representative count")
    groups = Counter()
    moves = Counter()
    seen = set()
    expected = {}
    for log in logs:
        for row in rows(log):
            key = row["id"]
            require(key in seeds and row["status"] == "excluded", str(row))
            require((row["n"], row["depth"], row["family_prunes"]) == ("12","8","0"), str(row))
            index = int(row["index"])
            count = int(row["representatives"])
            require(expected.setdefault(key, count) == count, "inconsistent grouping")
            require(0 <= index < count and (key,index) not in seen, "bad group index")
            seen.add((key,index))
            groups[key] += 1
            moves[key] += int(row["class_size"])
    require(groups == expected and set(groups) == set(seeds), "missing groups")
    require(set(moves.values()) == {364}, "missing first moves")
    return dict(representatives=len(seeds), first_moves=sum(moves.values()),
                groups_excluded=sum(groups.values()), horizon=8, unresolved=0)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT/"build")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cxx", default=os.environ.get("CXX","g++"))
    args = parser.parse_args()
    require(1 <= args.jobs <= 1420, "bad worker count")
    c = Campaign(args)
    c.build_tables()
    program = c.compile("check12", "diameter_search.cpp", ("-DRT_DIAMETER_NO_COVER",))
    lines = CATALOGUE.read_text().splitlines(keepends=True)
    def shard(i):
        part = c.build / f"layer12_{i}.tsv"
        part.write_text("".join(lines[i::args.jobs]))
        log = part.with_suffix(".csv")
        with log.open("w") as stream:
            call(program, "focus", c.tables, part, 8, 0, 1, 500000000,
                 "no-patterns", output=stream)
        return log
    result = audit(c.parallel(shard, range(args.jobs)))
    print(json.dumps(result, indent=2))
if __name__ == "__main__":
    main()
