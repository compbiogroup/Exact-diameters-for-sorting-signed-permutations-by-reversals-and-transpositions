"""Test on sizes one through five that orbit representatives suffice for rules Q1, Q3, Q4 and Q5."""
import argparse
import os
from pathlib import Path

from reproduce import Campaign, ROOT, call, require, rows

ORBITS = {1: (1, 1), 2: (4, 2), 3: (25, 7), 4: (208, 32), 5: (2121, 213)}


def audit(path):
    records = rows(path)
    require(len(records) == 50, "unexpected number of records")
    for row in records:
        n = int(row["size"])
        require((int(row["permutations"]), int(row["orbits"])) == ORBITS[n], f"wrong orbit count at size {n}")
        differing = int(row["differing_orbits"])
        # The order X3 X2 X1 of Q3 is an orbit by itself. Omitting any other order must be detected.
        silent = row["omitted_order"] == "none" or (row["rule"], row["omitted_order"]) == ("Q3", "1")
        if silent:
            require(differing == 0, f"representatives do not suffice: {row}")
        elif n >= 3:
            require(differing > 0, f"the negative control did not fail: {row}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--jobs", type=int, default=1, help="accepted for uniformity; the test is sequential")
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    campaign = Campaign(parser.parse_args())
    program = campaign.compile("inverse_rules", ROOT / "size15/inverse_rules.cpp")
    path = campaign.build / "inverse_rules.csv"
    with path.open("w") as output:
        call(program, 5, output=output)
    audit(path)
    require(path.read_text() == (ROOT / "verification/inverse_rules_v4.csv").read_text(),
            "the output differs from the recorded one")
    print("Rules Q1, Q3, Q4 and Q5: the same orbits from every member of each dihedral orbit, sizes 1 to 5.")


if __name__ == "__main__":
    main()
