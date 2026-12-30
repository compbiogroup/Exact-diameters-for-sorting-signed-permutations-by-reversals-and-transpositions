"""Recount the inverse move pairs, reduced results and classes of Case A (Section 4.3)."""
import argparse
import os
from pathlib import Path

from reproduce import Campaign, DATA, ROOT, call, require


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    args = parser.parse_args()
    require(args.jobs > 0, "--jobs must be positive")
    campaign = Campaign(args)
    program = campaign.compile("case_a_classes", ROOT / "size13/case_a_classes.cpp", ("-fopenmp",))
    path = campaign.build / "case_a_counts.csv"
    env = os.environ | {"OMP_NUM_THREADS": str(args.jobs)}
    with path.open("w") as output:
        call(program, DATA / "diametral10.tsv", output=output, env=env)
    require(path.read_text() == (ROOT / "verification/case_a_counts_v5.csv").read_text(),
            "the output differs from the recorded one")
    value = {name: int(count) for name, count in
             (line.split(",") for line in path.read_text().splitlines())}
    print(f"Case A: {value['inverse_move_pairs']:,} pairs of inverse moves, "
          f"{value['reduced_results']:,} reduced results, "
          f"{value['classes_under_inversion_and_reflection']:,} classes.")


if __name__ == "__main__":
    main()
