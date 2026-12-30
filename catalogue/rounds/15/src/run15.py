"""Reproduce Round 15 or verify the recorded coverage and certificates."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from audit import all_images, structural_signature, verify_search, write_size_nine
from audit13 import Replay, audit_local_patterns, read_csv, sha256
from audit15 import (DENSE, TARGETS, audit_catalog, audit_dense, audit_local, audit_macro_bfs,
                     audit_samples15, audit_seed_counts, catalogue_paths, signature)
from verify_results import instances

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"
D10 = DATA / "diametral10.tsv"
PILOT15 = DATA / "piloto_15_2-4-4-6.tsv"
MAX445 = DATA / "testemunha_12_4-4-5.tsv"
BRANCHES12 = (("local", "3-5-5"), *((f"dense_{label}", label) for label, _ in DENSE))
SHARDS = 8


def compile_program(cxx, source, target, *flags):
    subprocess.run([cxx, "-O3", "-std=c++20", *flags,
                    "-I", SRC / "precedentes", "-I", SRC / "precedentes/dam",
                    source, "-o", target], check=True)
    return target


def invoke(command, dest):
    with dest.open("w") as output:
        subprocess.run(command, stdout=output, check=True)


def ensure_tables(args):
    recorded = [line.split() for line in (DATA / "bfs_sha256.txt").read_text().splitlines()]
    tables = args.tables.resolve() if args.tables else args.build / "tables"
    if args.tables is None:
        tables.mkdir(exist_ok=True)
        missing = [(i, tables / filename) for i, (sha, filename) in enumerate(recorded, 1)
                   if not (tables / filename).exists() or sha256(tables / filename) != sha]
        if missing:
            bfs = compile_program(args.cxx, SRC / "precedentes/dam/projected_bfs.cpp",
                                  args.build / "projected_bfs", "-fopenmp")
            for i, path in missing:
                subprocess.run([bfs, str(i), path], check=True)
    for expected, filename in recorded:
        assert sha256(tables / filename) == expected, filename
    return tables


def parallel(items, workers, task):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(task, items))


def merge(engine, signature_label, dest, inputs):
    invoke([engine, "merge", signature_label, dest, *inputs], dest.with_suffix(".csv"))


def generate12(args, engine, tables):
    b = args.build
    d9 = b / "diametrais9.tsv"
    write_size_nine(DATA / "diametral9_gray.u8", tables, d9)
    dest = b / "local"
    dest.mkdir(exist_ok=True)

    def local(i):
        stem = dest / f"part{i}"
        invoke([engine, "local", tables, D10, d9, str(i), str(SHARDS), stem.with_suffix(".tsv")],
               stem.with_suffix(".csv"))

    batches = []
    for label, n in DENSE:
        group, control = b / f"dense_{label}", b / f"control_{label}"
        group.mkdir(exist_ok=True)
        control.mkdir(exist_ok=True)
        invoke([engine, "layouts", label], b / f"layouts_{label}.csv")
        for part, lo in enumerate(range(0, n, 59)):
            batches.append((label, group / f"part{part:03d}", lo, min(n, lo + 59), "0"))
        for lo in (0, n // 3, 2 * n // 3, n - 1):
            batches.append((label, control / f"layout{lo:04d}", lo, lo + 1, "1"))

    def dense(batch):
        label, stem, lo, hi, check = batch
        invoke([engine, "dense", tables, D10, label, str(lo), str(hi), stem.with_suffix(".tsv"), check],
               stem.with_suffix(".csv"))

    parallel(range(SHARDS), args.jobs, local)
    parallel(batches, args.jobs, dense)
    for branch, label in BRANCHES12:
        merge(engine, label, b / f"{branch}_pending.tsv", sorted((b / branch).glob("part*.tsv")))


def decisions(args, solver, tables, label, source, n, limit, steps, budget, mode):
    folder = args.build / label
    folder.mkdir(exist_ok=True)
    logs = [folder / f"part{i}.csv" for i in range(SHARDS)]

    def task(i):
        invoke([solver, tables, D10, source, str(n), str(limit), str(steps),
                str(budget), str(i), str(SHARDS), mode], logs[i])

    parallel(range(SHARDS), args.jobs, task)
    dest = args.build / f"{label}_remaining.tsv"
    with ExitStack() as stack:
        stats = Replay(stack, tables, D10).verify(source, logs, limit, dest)
    assert not stats.get("budget"), label
    print(label, stats, file=sys.stderr, flush=True)
    return dest


def build_catalogues(args, engine, solver, tables):
    b = args.build
    for branch, _ in BRANCHES12:
        source = b / f"{branch}_pending.tsv"
        after = decisions(args, solver, tables, f"{branch}_positive", source, 12, 8, 4, 3600, "positive")
        decisions(args, solver, tables, f"{branch}_exact", after, 12, 8, 8, 95_000_000, "exact")
    for label, _ in DENSE:
        branches = [branch for branch, sig in BRANCHES12 if sig == label]
        merge(engine, label, b / f"catalogo12_{label}.tsv",
              [b / f"{branch}_exact_remaining.tsv" for branch in branches])


def verified_pilot(replay):
    logs = sorted((DATA / PILOT15.stem).glob("part*.csv"))
    result = replay.verify(PILOT15, logs, 10)
    assert result == {"found": 2939}
    covered = set()
    for group, word in instances(PILOT15).values():
        assert group == "2-4-4-6"
        images = all_images(word)
        assert covered.isdisjoint(images)
        covered.update(images)
    return result, covered


def remove_pilot(source, covered, dest):
    reused = 0
    search = 0
    with source.open() as words, dest.open("w") as out:
        for line in words:
            word = tuple(map(int, line.split()[2:]))
            if word in covered:
                reused += 1
            else:
                search += 1
                out.write(line)
    return dict(reused=reused, search=search)


def generate15(args, engine, solver, tables):
    b = args.build
    inputs = list(catalogue_paths(DATA, b).values())
    tasks = []
    for label in TARGETS:
        folder = b / f"size15_{label}"
        folder.mkdir(exist_ok=True)
        tasks.extend((label, i, folder / f"part{i}") for i in range(SHARDS))

    def generate(task):
        label, i, stem = task
        invoke([engine, "size15", label, *inputs, str(i), str(SHARDS), stem.with_suffix(".tsv")],
               stem.with_suffix(".csv"))

    parallel(tasks, args.jobs, generate)
    with ExitStack() as stack:
        _, covered = verified_pilot(Replay(stack, tables, D10))
    for label in TARGETS:
        folder = b / f"size15_{label}"
        pending = b / f"{folder.name}_pending.tsv"
        merge(engine, label, pending, sorted(folder.glob("part*.tsv")))
        source = b / f"{folder.name}_search.tsv"
        counts = remove_pilot(pending, covered, source)
        source.with_suffix(".csv").write_text(f"reused,search\n{counts['reused']},{counts['search']}\n")
        tail = decisions(args, solver, tables, f"positive15_{label}", source, 15, 10, 5, 12000, "positive")
        decisions(args, solver, tables, f"exact15_{label}", tail, 15, 10, 10, 160_000_000, "exact")


def reference12(args, tables):
    solver = compile_program(args.cxx, SRC / "precedentes/decide6.cpp", args.build / "decide6")
    for label, _ in DENSE:
        catalog = args.build / f"catalogo12_{label}.tsv"
        folder = args.build / f"reference12_{label}"
        folder.mkdir(exist_ok=True)

        def task(i):
            invoke([solver, tables, catalog, "8", "100000000", str(i), str(SHARDS)], folder / f"part{i}.csv")

        parallel(range(SHARDS), args.jobs, task)
    for limit in (7, 8):
        invoke([solver, tables, MAX445, str(limit), "150000000", "0", "1"],
               args.build / f"max445_at{limit}.csv")


def read_count_row(path):
    return {k: int(v) for k, v in next(read_csv([path])).items()}


def check_step(replay, build, source, label, limit, temp):
    result = replay.verify(source, sorted((build / label).glob("part*.csv")), limit, temp)
    assert not result.get("budget"), label
    outcome = build / f"{label}_remaining.tsv"
    assert sha256(temp) == sha256(outcome)
    return result, outcome


def verify_records(build, tables):
    result = {"patterns": audit_local_patterns(), "macro_bfs": audit_macro_bfs(),
              "local": audit_local(build),
              "dense": {label: audit_dense(build, label, n) for label, n in DENSE}}
    result["decisions12"] = decisions12 = {}
    result["size15"] = size15 = {}
    paths = catalogue_paths(DATA, build)
    with TemporaryDirectory() as work, ExitStack() as stack:
        temp = Path(work) / "remaining.tsv"
        replay = Replay(stack, tables, D10)
        pilot, covered = verified_pilot(replay)
        result["pilot15"] = pilot
        for branch, label in BRANCHES12:
            source = build / f"{branch}_pending.tsv"
            merge_counts = read_count_row(source.with_suffix(".csv"))
            ledger = result["local"] if branch == "local" else result["dense"][label]
            assert merge_counts["before_merge"] == ledger["distinct_unresolved"]
            positive, tail = check_step(replay, build, source, f"{branch}_positive", 8, temp)
            exact, _ = check_step(replay, build, tail, f"{branch}_exact", 8, temp)
            assert sum(positive.values()) == merge_counts["distinct"]
            assert sum(exact.values()) == positive.get("deferred", 0)
            decisions12[branch] = dict(merge=merge_counts, positive=positive, exact=exact)
        for label in TARGETS:
            name = f"size15_{label}"
            generated = audit_seed_counts(build, label, paths)
            source = build / f"{name}_pending.tsv"
            pending = read_count_row(source.with_suffix(".csv"))
            assert pending["distinct"] <= pending["before_merge"] <= sum(r["unresolved"] for r in generated.values())
            search = build / f"{name}_search.tsv"
            reuse = remove_pilot(source, covered, temp)
            assert reuse == read_count_row(search.with_suffix(".csv"))
            assert sum(reuse.values()) == pending["distinct"] and sha256(temp) == sha256(search)
            positive, tail = check_step(replay, build, search, f"positive15_{label}", 10, temp)
            exact, _ = check_step(replay, build, tail, f"exact15_{label}", 10, temp)
            assert sum(positive.values()) == reuse["search"]
            assert sum(exact.values()) == positive.get("deferred", 0)
            size15[label] = dict(generated=generated, merge=pending, pilot=reuse, positive=positive, exact=exact)
    result["catalogues12"] = catalogues = {}
    for label, _ in DENSE:
        local = build / "local_exact_remaining.tsv" if label == "3-5-5" else None
        data = paths[signature(label)]
        audited = audit_catalog(data, signature(label), local)
        actual = read_count_row(data.with_suffix(".csv"))
        expected = sum(decisions12[b]["exact"].get("excluded", 0) for b, s in BRANCHES12 if s == label)
        assert actual["before_merge"] == expected and actual["distinct"] == audited["classes"]
        counts, _ = verify_search(data, sorted((build / f"reference12_{label}").glob("part*.csv")), 8)
        assert counts == ({(label, "excluded"): audited["classes"]} if audited["classes"] else {})
        catalogues[label] = dict(audited, reference_excluded=sum(counts.values()))
    _, p = next(iter(instances(MAX445).values()))
    assert structural_signature(p) == (4, 4, 5)
    for limit, wanted in ((7, "excluded"), (8, "found")):
        counts, _ = verify_search(MAX445, [build / f"max445_at{limit}.csv"], limit)
        assert counts == {("4-4-5", wanted): 1}
    result["max445_witness"] = {"word": p, "distance": 8}
    result["literal15"] = audit_samples15(build, paths)
    return json.loads(json.dumps(result))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 4), choices=range(1, 9))
    parser.add_argument("--verify-records", action="store_true")
    args = parser.parse_args()
    args.build = args.build.resolve()
    args.build.mkdir(parents=True, exist_ok=True)
    tables = ensure_tables(args)
    stored = ROOT / "results"
    build = stored if args.verify_records else args.build
    if not args.verify_records:
        engine = compile_program(args.cxx, SRC / "round15.cpp", build / "round15")
        solver = compile_program(args.cxx, SRC / "decisions.cpp", build / "decisions")
        generate12(args, engine, tables)
        build_catalogues(args, engine, solver, tables)
        generate15(args, engine, solver, tables)
        reference12(args, tables)
    result = verify_records(build, tables)
    expected = stored / "summary.json"
    if expected.exists():
        assert result == json.loads(expected.read_text()), "different campaign totals"
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
