"""Regenerate and verify the two-cycle cut enumerations."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
from itertools import permutations
import json
import os
from pathlib import Path
import subprocess

from audit import all_images, check_block_orders, structural_signature, verify_search, verify_size_fifteen, write_size_nine
from verify_results import instances


ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"


def invoke(args, stdout=None, stderr=None):
    with (open(stdout, "w") if stdout else open(os.devnull, "w")) as out:
        with (open(stderr, "w") if stderr else open(os.devnull, "w")) as err:
            result = subprocess.run(args, stdout=out, stderr=err)
    if result.returncode:
        if stderr:
            print(Path(stderr).read_text())
        result.check_returncode()


def compile_program(cxx, name, source, build, extra=()):
    dest = build / name
    subprocess.run([cxx, "-O3", "-std=c++20", *extra, "-I", str(SRC / "precedentes"),
                    "-I", str(SRC / "precedentes/dam"), str(source), "-o", str(dest)], check=True)
    return dest


def table_manifest():
    return [row.split() for row in (DATA / "bfs_sha256.txt").read_text().splitlines()]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def exact_tables(tables, build, cxx):
    if tables is None:
        tables = build / "tables"
        tables.mkdir(exist_ok=True)
        bfs = compile_program(cxx, "projected_bfs", SRC / "precedentes/dam/projected_bfs.cpp",
                              build, ("-fopenmp",))
        for n, (expected, name) in enumerate(table_manifest(), 1):
            path = tables / name
            if not path.exists() or digest(path) != expected:
                subprocess.run([bfs, str(n), path], check=True)
    for expected, name in table_manifest():
        assert digest(tables / name) == expected, name
    return tables


def write_diametral_table(tables, n, distance, out):
    values = (tables / f"dist_{n}.bin").read_bytes()
    with out.open("w") as f:
        for r, p in enumerate(permutations(range(1, n + 1))):
            for sign in range(1 << n):
                key = (r << n) | sign
                if values[key] == distance:
                    word = [(-x if sign & (1 << i) else x) for i, x in enumerate(p)]
                    print(f"b{key}", "diametral", *word, file=f)


def calibrate(generator, tables, build):
    files = {n: build / f"diametrais_{n}.tsv" for n in (3, 4, 6)}
    for n, d in ((3, 3), (4, 4), (6, 5)):
        write_diametral_table(tables, n, d, files[n])
    p6 = build / "candidates6.tsv"
    invoke([generator, "6", files[4], files[3], "all", p6], stderr=build / "cut6.log")
    known = {min(all_images(p)) for _, p in instances(files[6]).values() if 2 in structural_signature(p)}
    generated = {min(all_images(p)) for _, p in instances(p6).values()}
    assert len(known) == 3 and known <= generated
    return len(known)


def candidate_file(path, name, generation, log):
    documented = {tag: sha for sha, tag in
                  (line.split() for line in (DATA / "candidate_sha256.txt").read_text().splitlines())}
    if not path.is_file() or digest(path) != documented[name]:
        invoke(generation, stderr=log)
        assert digest(path) == documented[name], name


def record_map(paths):
    counts = {}
    for path in paths:
        for line in path.read_text().splitlines():
            group, *values = line.split(",")
            total = counts.setdefault(group, [0] * len(values))
            for i, value in enumerate(values):
                total[i] += int(value)
    return counts


def part12(scope, shards, threads, build, generator, search, tables, d10, d9):
    candidate = build / f"{scope}.tsv"
    candidate_file(candidate, scope, [generator, "12", d10, d9, scope, candidate],
                   build / f"{scope}_generation.log")
    work = build / scope
    work.mkdir(exist_ok=True)

    def part(shard):
        data = work / f"part{shard}.tsv"
        filter_log = work / f"filter{shard}.log"
        ida_log = work / f"ida{shard}.csv"
        invoke([generator, "filter12", candidate, tables, d10, "all", str(shard), str(shards), "1"],
               stdout=data, stderr=filter_log)
        invoke([search, tables, data, "8", "4500000", "0", "1"], stdout=ida_log)
        counts, deferred = verify_search(data, [ida_log], 8)
        return filter_log, counts, deferred

    counts = Counter()
    deferred = []
    filters = []
    with ThreadPoolExecutor(max_workers=threads) as pool:
        for log, report, rows in pool.map(part, range(shards)):
            filters.append(log)
            counts.update(report)
            deferred.extend(rows)

    roots = build / f"{scope}_unresolved_after_first_pass.tsv"
    with roots.open("w") as f:
        for ident, group, p, _ in deferred:
            print(ident, group, *p, file=f)
    retry_logs = [work / f"retry{i}.csv" for i in range(len(deferred))]

    def retry(job):
        shard, path = job
        invoke([search, tables, roots, "8", "120000000", str(shard), str(len(deferred))], stdout=path)

    with ThreadPoolExecutor(max_workers=threads) as pool:
        list(pool.map(retry, enumerate(retry_logs)))
    retry_counts, remaining = verify_search(roots, retry_logs, 8)
    assert all(status == "excluded" for _, _, _, status in remaining)
    final = build / f"{scope}_distance9.tsv"
    with final.open("w") as f:
        for ident, group, p, _ in remaining:
            print(ident, group, *p, file=f)
    return final, {"short": record_map(filters),
                   "decisions": {"/".join(k): v for k, v in sorted(counts.items())},
                   "retries": {"/".join(k): v for k, v in sorted(retry_counts.items())},
                   "distance9": len(remaining)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="path to existing dist_1.bin through dist_9.bin")
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 4), choices=range(1, 9))
    args = parser.parse_args()
    build = args.build.resolve()
    build.mkdir(parents=True, exist_ok=True)
    tables = exact_tables(args.tables.resolve() if args.tables else None, build, args.cxx)
    generator = compile_program(args.cxx, "two_cycle_cut", SRC / "two_cycle_cut.cpp", build)
    search = compile_program(args.cxx, "decide6", SRC / "precedentes/decide6.cpp", build)
    report = {"calibration": calibrate(generator, tables, build), "block_symmetries": check_block_orders()}
    d9 = build / "diametral9.tsv"
    write_size_nine(DATA / "diametral9_gray.u8", tables, d9)
    d10 = DATA / "diametral10.tsv"
    core12, report["core12"] = part12("core12", 8, args.jobs, build, generator, search, tables, d10, d9)
    _, report["extra12"] = part12("extra12", 1, args.jobs, build, generator, search, tables, d10, d9)
    assert report["core12"]["distance9"] == 6 and report["extra12"]["distance9"] == 0

    n15 = build / "cases15.tsv"
    candidate_file(n15, "cases15", [generator, "15", "-", core12, "two15", n15], build / "cut15.log")
    invoke([generator, "filter15", n15, core12, "1"],
           stdout=build / "reserve15.tsv", stderr=build / "filter15.log")
    assert (build / "reserve15.tsv").stat().st_size == 0
    report["n15"] = record_map([build / "filter15.log"])
    report["literal_n15"] = verify_size_fifteen(n15, core12)
    for label in ("signature15", "signature15_hard"):
        panel = ROOT / "results" / label
        outcomes, deferred = verify_search(panel / "candidates.tsv", sorted(panel.glob("p?.csv")), 9)
        assert not deferred
        report[f"panel_{label}"] = {"/".join(k): v for k, v in sorted(outcomes.items())}
    expected = json.loads((ROOT / "results" / "summary.json").read_text())
    assert report == expected
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
