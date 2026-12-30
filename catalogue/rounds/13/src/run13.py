"""Run all three stages and reproduce their coverage counts."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from csv import DictReader
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from audit import verify_search, write_size_nine
from audit13 import Replay, audit_generation, audit_local_patterns, counts_for, read_csv, sha256
from audit_structure13 import audit_catalog, audit_sample15

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"


def compile_program(cxx, source, target, *flags):
    subprocess.run([cxx, "-O3", "-std=c++20", *flags,
                    "-I", SRC / "precedentes", "-I", SRC / "precedentes/dam",
                    source, "-o", target], check=True)
    return target


def invoke(command, dest, err=None):
    with dest.open("w") as output:
        if err is None:
            subprocess.run(command, stdout=output, check=True)
        else:
            with err.open("w") as errors:
                result = subprocess.run(command, stdout=output, stderr=errors)
            if result.returncode:
                sys.stderr.write(err.read_text())
                result.check_returncode()


def ensure_tables(args):
    records = [line.split() for line in (DATA / "bfs_sha256.txt").read_text().splitlines()]
    tables = args.tables.resolve() if args.tables else args.build / "tables"
    if args.tables is None:
        tables.mkdir(exist_ok=True)
        missing = [(i, tables / name) for i, (sha, name) in enumerate(records, 1)
                   if not (tables / name).exists() or sha256(tables / name) != sha]
        if missing:
            bfs = compile_program(args.cxx, SRC / "precedentes/dam/projected_bfs.cpp",
                                  args.build / "projected_bfs", "-fopenmp")
            for i, path in missing:
                subprocess.run([bfs, str(i), path], check=True)
    for sha, name in records:
        assert sha256(tables / name) == sha, name
    return tables


def parallel(n, workers, task):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(task, range(n)))


def generate(args, engine, tables, d9):
    d10 = DATA / "diametral10.tsv"
    build = args.build
    for name in ("local", "blocked", "pilot"):
        (build / name).mkdir(exist_ok=True)
    invoke([engine, "layouts"], build / "layouts.csv")

    def local(shard):
        stem = build / "local" / f"part{shard}"
        invoke([engine, "local", tables, d10, d9, str(shard), "8", stem.with_suffix(".tsv")],
               stem.with_suffix(".csv"), stem.with_suffix(".err"))

    def blocked(shard):
        stem = build / "blocked" / f"part{shard}"
        invoke([engine, "blocked", tables, d10, str(shard), "7", "0", "700",
                stem.with_suffix(".tsv"), "0"], stem.with_suffix(".csv"), stem.with_suffix(".err"))

    parallel(8, args.jobs, local)
    parallel(7, args.jobs, blocked)
    invoke([engine, "blocked", tables, d10, "0", "1", "310", "316", build / "pilot/active.tsv", "1"],
           build / "pilot/active.csv")
    pending = build / "pending12.tsv"
    directories = (build / "local", build / "blocked")
    invoke([engine, "merge12", pending, *(p for d in directories for p in sorted(d.glob("part*.tsv")))],
           build / "pending12.csv")
    return pending


def decide(args, replay, solver, tables, label, source, n, limit, steps, budget, mode):
    dest = args.build / label
    dest.mkdir(exist_ok=True)
    shards = 8
    logs = [dest / f"part{i}.csv" for i in range(shards)]

    def task(shard):
        path = logs[shard]
        invoke([solver, tables, DATA / "diametral10.tsv", source, str(n), str(limit), str(steps),
                str(budget), str(shard), str(shards), mode], path, path.with_suffix(".err"))

    parallel(shards, args.jobs, task)
    pending = args.build / f"{label}_remaining.tsv"
    totals = replay.verify(source, logs, limit, pending)
    print(label, totals, file=sys.stderr, flush=True)
    return totals, pending


def generate15(args, engine, catalog):
    dest = args.build / "size15"
    dest.mkdir(exist_ok=True)
    seeds238 = DATA / "diametrais_12_2-3-8.tsv"

    def task(shard):
        stem = dest / f"part{shard}"
        invoke([engine, "size15", catalog, seeds238, str(shard), "8", stem.with_suffix(".tsv")],
               stem.with_suffix(".csv"), stem.with_suffix(".err"))

    parallel(8, args.jobs, task)
    pending = args.build / "pending15.tsv"
    invoke([engine, "merge15", pending, *sorted(dest.glob("part*.tsv"))], args.build / "pending15.csv")
    return pending


def audit_size15(build):
    rows = list(read_csv(sorted((build / "size15").glob("part*.csv"))))
    assert {int(r["shard"]) for r in rows} == set(range(8))
    for r in rows:
        assert int(r["expanded"]) == 560 * int(r["seeds"])
        assert int(r["valid_signature"]) == sum(int(r[key]) for key in ("unresolved", "one", "two", "generic"))
        assert int(r["valid_signature"]) <= int(r["generated"])
    return counts_for(rows, ("seeds", "expanded", "generated", "valid_signature", "unresolved",
                              "one", "two", "generic", "distinct_unresolved"))


def verify_recorded(tables):
    data = ROOT / "results"
    result = audit_generation(data)
    result["patterns"] = audit_local_patterns()
    result["distinct_before_decisions"] = next(read_csv([data / "pending12.csv"]))
    with TemporaryDirectory() as work, ExitStack() as stack:
        tmp = Path(work)
        replay = Replay(stack, tables, DATA / "diametral10.tsv")
        postpositive = tmp / "after_positive.tsv"
        result["positive12"] = replay.verify(data / "pending12.tsv",
                                              sorted((data / "short3").glob("part*.csv")), 8, postpositive)
        assert sha256(postpositive) == sha256(data / "tail12.tsv")
        catalog = tmp / "catalog.tsv"
        result["exact12"] = replay.verify(postpositive, sorted((data / "exact_tail").glob("part*.csv")),
                                          8, catalog)
        assert not result["exact12"].get("budget")
        assert sha256(catalog) == sha256(data / "catalogo12_3-3-7.tsv")
        result["size15"] = audit_size15(data)
        result["distinct_final15"] = next(read_csv([data / "pending15.csv"]))
        result["tested15"] = replay.verify(data / "pending15.tsv",
                                          sorted((data / "exact15").glob("part*.csv")), 10)
        assert not result["tested15"].get("budget")
    assert result == json.loads((data / "summary.json").read_text())
    catalog = data / "catalogo12_3-3-7.tsv"
    assert json.loads(json.dumps(audit_catalog(catalog, data / "local_unique.tsv"))) == json.loads(
        (data / "audit_catalog12.json").read_text())
    assert audit_sample15(catalog, DATA / "diametrais_12_2-3-8.tsv") == json.loads(
        (data / "audit_sample15.json").read_text())
    reference = data / "reference12"
    checks, _ = verify_search(reference / "sample.tsv", sorted(reference.glob("part*.csv")), 8)
    assert checks == {("3-3-7", "excluded"): 96}
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables", type=Path)
    ap.add_argument("--build", type=Path, default=ROOT / "build")
    ap.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    ap.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 4), choices=range(1, 9))
    ap.add_argument("--verify-records", action="store_true", help="replay the records supplied with the archive")
    args = ap.parse_args()
    args.build = args.build.resolve()
    args.build.mkdir(parents=True, exist_ok=True)
    tables = ensure_tables(args)
    if args.verify_records:
        print(json.dumps(verify_recorded(tables), sort_keys=True, indent=2))
        return
    engine = compile_program(args.cxx, SRC / "round13.cpp", args.build / "round13")
    solver = compile_program(args.cxx, SRC / "decisions.cpp", args.build / "decisions")
    d9 = args.build / "diametrais9.tsv"
    write_size_nine(DATA / "diametral9_gray.u8", tables, d9)
    remaining = generate(args, engine, tables, d9)
    result = audit_generation(args.build)
    result["patterns"] = audit_local_patterns()
    result["distinct_before_decisions"] = next(read_csv([args.build / "pending12.csv"]))
    with ExitStack() as stack:
        replay = Replay(stack, tables, DATA / "diametral10.tsv")
        result["positive12"], remaining = decide(args, replay, solver, tables, "short3",
                                                 remaining, 12, 8, 4, 3600, "positive")
        result["exact12"], catalog = decide(args, replay, solver, tables, "exact_tail", remaining,
                                           12, 8, 8, 95000000, "exact")
        assert not result["exact12"].get("budget"), "undecided cores of size 12"
        remaining = generate15(args, engine, catalog)
        result["size15"] = audit_size15(args.build)
        result["distinct_final15"] = next(read_csv([args.build / "pending15.csv"]))
        result["tested15"], _ = decide(args, replay, solver, tables, "exact15", remaining,
                                       15, 10, 10, 160000000, "exact")
        assert not result["tested15"].get("budget"), "undecided permutations of size 15"
    expected = ROOT / "results" / "summary.json"
    if expected.exists():
        assert result == json.loads(expected.read_text()), "different campaign totals"
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
