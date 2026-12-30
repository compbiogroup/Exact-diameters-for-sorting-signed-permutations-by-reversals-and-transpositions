"""Certify that no size-fifteen permutation at distance eleven has a 2-cycle (Proposition 10)."""
import argparse
from math import comb
import os
from pathlib import Path

from reproduce import Campaign, CATALOGUE, DATA, ROOT, call, require


def audit(path):
    result = dict(line.split(",") for line in path.read_text().splitlines())
    signatures = {name: int(value) for name, value in result.items() if name.startswith("signature")}
    value = {name: int(count) for name, count in result.items() if name not in signatures}
    require((value["size_10_layer"], value["size_12_layer"]) == (198, 69199), "wrong diameter layers")
    require(value["generated"] == value["seeds"] * comb(16, 3) * 13 * 3 == sum(signatures.values()),
            "the generation is incomplete")
    require(value["not_reduced_or_no_2_cycle"] == 0, "unexpected result of the inverse rule")
    certified = sum(value[f"prefix_{length}"] for length in range(1, 5))
    require(certified == value["remaining_classes"] and value["open"] == 0, "a class has no certificate")
    require(len(signatures) == 15, "unexpected signatures")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    args = parser.parse_args()
    require(args.jobs > 0, "--jobs must be positive")
    campaign = Campaign(args)
    campaign.build_tables()
    program = campaign.compile("size15", ROOT / "size15/size15.cpp", ("-fopenmp",))
    path = campaign.build / "size15.csv"
    env = os.environ | {"OMP_NUM_THREADS": str(args.jobs)}
    with path.open("w") as output:
        call(program, campaign.tables, DATA / "diametral10.tsv", CATALOGUE, output=output, env=env)
    value = audit(path)
    require(path.read_text() == (ROOT / "verification/size15_v4.csv").read_text(),
            "the output differs from the recorded one")
    print(f"Size fifteen: {value['generated']:,} generated occurrences with a 2-cycle, all at distance at most ten.")


if __name__ == "__main__":
    main()
