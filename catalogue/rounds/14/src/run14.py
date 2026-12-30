"""Reproduce the three stages of Round 14 or replay the recorded certificates."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from audit import verify_search, write_size_nine
from audit13 import Replay, audit_local_patterns, read_csv, sha256
from audit14 import audit_catalog, audit_generation, audit_macro_bfs, audit_sample15, audit_size15

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"
CONTROL_LAYOUTS = ((0, 2), (577, 579), (947, 949), (1517, 1519), (2338, 2340))


def compile_program(cxx, source, target, *flags):
    subprocess.run([cxx, "-O3", "-std=c++20", *flags,
                    "-I", SRC / "precedentes", "-I", SRC / "precedentes/dam",
                    source, "-o", target], check=True)
    return target


def invoke(command, dest):
    with dest.open("w") as output:
        subprocess.run(command, stdout=output, check=True)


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


def parallel(items, workers, task):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(task, items))


def merge(engine, dest, mode, inputs):
    invoke([engine, mode, dest, *inputs], dest.with_suffix(".csv"))


def generate12(args, engine, tables, d9):
    d10 = DATA / "diametral10.tsv"
    build = args.build
    for name in ("local", "blocked", "control"):
        (build / name).mkdir(exist_ok=True)
    invoke([engine, "layouts"], build / "layouts.csv")

    def local(shard):
        stem = build / "local" / f"part{shard}"
        invoke([engine, "local", tables, d10, d9, str(shard), "6", stem.with_suffix(".tsv")],
               stem.with_suffix(".csv"))

    def blocked(shard):
        stem = build / "blocked" / f"part{shard:03d}"
        invoke([engine, "blocked", tables, d10, str(78 * shard), str(78 * (shard + 1)),
                stem.with_suffix(".tsv"), "0"], stem.with_suffix(".csv"))

    def control(bounds):
        start, end = bounds
        stem = build / "control" / f"layout{start:04d}"
        invoke([engine, "blocked", tables, d10, str(start), str(end), stem.with_suffix(".tsv"), "1"],
               stem.with_suffix(".csv"))

    parallel(range(6), args.jobs, local)
    parallel(range(30), args.jobs, blocked)
    for label in ("local", "blocked"):
        merge(engine, build / f"{label}_pending.tsv", "merge12", sorted((build / label).glob("part*.tsv")))
    parallel(CONTROL_LAYOUTS, args.jobs, control)


def decide(args, solver, tables, label, source, n, limit, steps, budget, mode, shards):
    dest = args.build / label
    dest.mkdir(exist_ok=True)
    logs = [dest / f"part{i}.csv" for i in range(shards)]

    def task(shard):
        invoke([solver, tables, DATA / "diametral10.tsv", source, str(n), str(limit), str(steps),
                str(budget), str(shard), str(shards), mode], logs[shard])

    parallel(range(shards), args.jobs, task)
    with ExitStack() as stack:
        replay = Replay(stack, tables, DATA / "diametral10.tsv")
        totals = replay.verify(source, logs, limit, args.build / f"{label}_remaining.tsv")
    assert not totals.get("budget"), f"unresolved cases in {label}"
    print(label, totals, file=sys.stderr, flush=True)


def generate15(args, engine, catalog):
    dest = args.build / "size15"
    dest.mkdir(exist_ok=True)

    def task(shard):
        stem = dest / f"part{shard}"
        invoke([engine, "size15", DATA / "diametrais_12_3-3-7.tsv", catalog, str(shard), "8",
                stem.with_suffix(".tsv")], stem.with_suffix(".csv"))

    parallel(range(8), args.jobs, task)
    merge(engine, args.build / "pending15.tsv", "merge15", sorted(dest.glob("part*.tsv")))


def reference12(args, tables, catalog):
    solver = compile_program(args.cxx, SRC / "precedentes/decide6.cpp", args.build / "decide6")
    dest = args.build / "reference12"
    dest.mkdir(exist_ok=True)

    def task(shard):
        invoke([solver, tables, catalog, "8", "100000000", str(shard), "8"], dest / f"part{shard}.csv")

    parallel(range(8), args.jobs, task)


def verify_recorded(tables, build):
    result = audit_generation(build)
    result["patterns"] = audit_local_patterns()
    result["macro_bfs"] = audit_macro_bfs()
    merge_counts = {}
    with TemporaryDirectory() as work, ExitStack() as stack:
        tmp = Path(work)
        replay = Replay(stack, tables, DATA / "diametral10.tsv")
        for branch in ("local", "blocked"):
            merge_counts[branch] = next(read_csv([build / f"{branch}_pending.csv"]))
            assert int(merge_counts[branch]["before_merge"]) == result[branch]["distinct_unresolved"]
            source = build / f"{branch}_pending.tsv"
            for step in ("positive", "exact"):
                label = f"{branch}_{step}"
                records = sorted((build / label).glob("part*.csv"))
                pending = tmp / f"{label}.tsv"
                totals = replay.verify(source, records, 8, pending)
                assert sha256(pending) == sha256(build / f"{label}_remaining.tsv")
                assert not totals.get("budget"), label
                result[label] = totals
                source = pending
            assert int(merge_counts[branch]["distinct"]) == sum(result[f"{branch}_positive"].values())
            assert result[f"{branch}_positive"].get("deferred", 0) == sum(result[f"{branch}_exact"].values())
        result["exact15"] = replay.verify(build / "pending15.tsv",
                                          sorted((build / "exact15").glob("part*.csv")), 10,
                                          tmp / "remaining15.tsv")
        assert not result["exact15"].get("budget")
        assert sha256(tmp / "remaining15.tsv") == sha256(build / "exact15_remaining.tsv")
    result["merge12"] = merge_counts
    catalog = build / "catalogo12_3-4-6.tsv"
    result["catalog"] = audit_catalog(catalog, build / "local_exact_remaining.tsv")
    result["merge_catalog"] = next(read_csv([build / "catalogo12_3-4-6.csv"]))
    assert int(result["merge_catalog"]["before_merge"]) == sum(
        result[label].get("excluded", 0) for label in ("local_exact", "blocked_exact"))
    assert result["catalog"]["classes"] == int(result["merge_catalog"]["distinct"])
    result["size15"] = audit_size15(build)
    result["merge15"] = next(read_csv([build / "pending15.csv"]))
    assert int(result["merge15"]["before_merge"]) == result["size15"]["distinct_unresolved"]
    assert int(result["merge15"]["distinct"]) == sum(result["exact15"].values())
    result["literal15"] = audit_sample15(DATA / "diametrais_12_3-3-7.tsv", catalog, build / "pending15.tsv")
    counts, _ = verify_search(catalog, sorted((build / "reference12").glob("part*.csv")), 8)
    assert counts == {("3-4-6", "excluded"): result["catalog"]["classes"]}
    result["reference12"] = {status: n for (_, status), n in counts.items()}
    return json.loads(json.dumps(result))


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
    stored = ROOT / "results"
    build = stored if args.verify_records else args.build
    if not args.verify_records:
        engine = compile_program(args.cxx, SRC / "round14.cpp", build / "round14")
        solver = compile_program(args.cxx, SRC / "decisions.cpp", build / "decisions")
        d9 = build / "diametrais9.tsv"
        write_size_nine(DATA / "diametral9_gray.u8", tables, d9)
        generate12(args, engine, tables, d9)
        for label, shards in (("local", 6), ("blocked", 8)):
            decide(args, solver, tables, f"{label}_positive", build / f"{label}_pending.tsv",
                   12, 8, 4, 3600, "positive", shards)
            decide(args, solver, tables, f"{label}_exact", build / f"{label}_positive_remaining.tsv",
                   12, 8, 8, 95_000_000, "exact", shards)
        catalog = build / "catalogo12_3-4-6.tsv"
        merge(engine, catalog, "merge12", [build / f"{branch}_exact_remaining.tsv" for branch in ("local", "blocked")])
        generate15(args, engine, catalog)
        decide(args, solver, tables, "exact15", build / "pending15.tsv", 15, 10, 10, 160_000_000, "exact", 8)
        reference12(args, tables, catalog)
    result = verify_recorded(tables, build)
    expected = stored / "summary.json"
    if expected.exists():
        assert result == json.loads(expected.read_text()), "different campaign totals"
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
