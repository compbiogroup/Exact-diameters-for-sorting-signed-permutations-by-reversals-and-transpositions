"""Check the Case B pattern files, partition keys and archived leaf totals."""
from reproduce import *
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--build",type=Path,default=ROOT/"build")
parser.add_argument("--cxx",default=os.environ.get("CXX","g++"))
parser.set_defaults(jobs=1)
c=Campaign(parser.parse_args())
generator=c.compile("short_certificates","short_certificates.cpp",("-DRT_DIAMETER_NO_COVER",))
clauses=DATA/"critical_clauses.txt"
require(capture(generator,"clauses",13,2,3,5,5)==clauses.read_text(),"pattern file differs")
call(sys.executable,SOURCE/"check_clauses5.py",clauses)
records=json.loads((EXPECTED/"matching_jobs.json").read_text())
validate_partitions(records)
totals=Counter()
for r in records:
    cap=250000000 if r["second"] or not r["rotate"] else 300000000
    require(r["nodes"]<cap and r["models"]<20000000,"budget reached")
    require(r["full"]==0 and r["certified"]==r["models"]==sum(r["profiles"].values()),"count mismatch")
    totals[r["signature"]]+=r["models"]
require(sum(totals.values())==338264899,"incorrect total")
print(json.dumps(dict(jobs=len(records),leaves=sum(totals.values()),by_signature=totals),indent=2))
