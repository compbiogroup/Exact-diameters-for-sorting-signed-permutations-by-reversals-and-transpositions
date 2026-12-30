"""Run and verify the Round 16 diameter campaign."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from audit import verify_search, write_size_nine
from audit13 import Replay, read_csv, sha256

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"
D10 = DATA / "diametral10.tsv"
DENSE = ((6, 76), (3, 14), (4, 35), (5, 57))
PRIOR = ("2-3-8", "3-3-7", "3-4-6", "3-5-5")
TARGETS = {
    "2-7-7": ("6-7",),
    "2-3-11": ("3-10",),
    "2-4-10": ("3-10", "4-9"),
    "2-5-9": ("4-9", "5-8"),
    "2-6-8": ("5-8", "6-7"),
}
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
    records = [line.split() for line in (DATA / "bfs_sha256.txt").read_text().splitlines()]
    tables = args.tables.resolve() if args.tables else args.build / "tables"
    if args.tables is None:
        tables.mkdir(exist_ok=True)
        missing = [(i, tables / name) for i, (expected, name) in enumerate(records, 1)
                   if not (tables / name).exists() or sha256(tables / name) != expected]
        if missing:
            bfs = compile_program(args.cxx, SRC / "precedentes/dam/projected_bfs.cpp",
                                  args.build / "projected_bfs", "-fopenmp")
            for i, table in missing:
                subprocess.run([bfs, str(i), table], check=True)
    for expected, name in records:
        assert sha256(tables / name) == expected, name
    return tables


def parallel(items, workers, task):
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(task, items))


def row(path):
    return {k: int(v) for k, v in next(read_csv([path])).items()}


def merge(build, family, dest, inputs):
    invoke([build / "dense16", "merge", family, dest, *inputs], dest.with_suffix(".csv"))


def decision(args, tables, label, source, n, limit, steps, budget, mode, shards=SHARDS):
    build = args.build
    dest = build / label
    dest.mkdir(exist_ok=True)
    logs = [dest / f"part{i:02}.csv" for i in range(shards)]
    with TemporaryDirectory(dir=build) as folder:
        inputs = [Path(folder) / f"part{i:02}.tsv" for i in range(shards)]
        with ExitStack() as stack:
            streams = [stack.enter_context(path.open("w")) for path in inputs]
            for i, line in enumerate(stack.enter_context(source.open())):
                streams[i % shards].write(line)

        def task(i):
            invoke([build / "decisions", tables, D10, inputs[i], str(n), str(limit), str(steps),
                    str(budget), "0", "1", mode], logs[i])

        parallel(range(shards), args.jobs, task)
    remaining = build / f"{label}_remaining.tsv"
    with ExitStack() as stack:
        result = Replay(stack, tables, D10).verify(source, logs, limit, remaining)
    print(label, result, flush=True)
    assert not result.get("budget"), f"unresolved cases in {label}"
    return remaining


def decide12(args, tables, phase):
    source = args.build / f"{phase}_pending.tsv"
    tail = decision(args, tables, f"{phase}_positive", source, 12, 8, 4, 3600, "positive")
    return decision(args, tables, f"{phase}_exact", tail, 12, 8, 8, 95_000_000, "exact")


def pilots(args, tables, d9):
    b = args.build
    local = b / "local"
    local.mkdir(exist_ok=True)

    def generate(i):
        stem = local / f"part{i:02}"
        invoke([b / "dense16", "local", tables, D10, d9, str(i), str(SHARDS), stem.with_suffix(".tsv")],
               stem.with_suffix(".csv"))

    parallel(range(SHARDS), args.jobs, generate)
    merge(b, "3-10", b / "local_pending.tsv", sorted(local.glob("part*.tsv")))
    invoke([b / "routes16", "two", tables, D10, b], b / "via_two.csv")
    for route in ("local", "two_3-10", "two_5-8"):
        decide12(args, tables, route)


def unsigned(args, tables):
    b = args.build
    group = b / "unsigned"
    group.mkdir(exist_ok=True)

    def task(i):
        p = group / f"part{i:02}"
        invoke([b / "routes16", "unsigned", tables, D10, str(i), p.with_suffix(".tsv")], p.with_suffix(".csv"))

    parallel(range(1, 13), args.jobs, task)
    pending = b / "unsigned_pending.tsv"
    merge(b, "13", pending, sorted(group.glob("part*.tsv")))
    return decision(args, tables, "unsigned_exact", pending, 12, 8, 8, 95_000_000, "exact", 1)


def generate_patterns(args, tables):
    b = args.build
    patterns = b / "patterns"
    patterns.mkdir(exist_ok=True)

    def task(k):
        p = patterns / f"patterns{k}"
        invoke([b / "dense16", "templates", tables, str(k), p.with_suffix(".bin")], p.with_suffix(".csv"))

    parallel(range(4, 11), args.jobs, task)


def enumerate_dense(args, tables, short, n):
    b = args.build
    family = f"{short}-{13 - short}"
    dest = b / f"dense_{family}"
    dest.mkdir(exist_ok=True)
    invoke([b / "dense16", "layouts", str(short)], b / f"layouts_{family}.csv")
    controls = {0, n // 3, 2 * n // 3, n - 1}

    def task(i):
        p = dest / f"layout{i:03}"
        invoke([b / "dense16", "dense", tables, D10, str(short), b / "patterns", str(i),
                p.with_suffix(".tsv"), str(int(i in controls))], p.with_suffix(".csv"))

    parallel(range(n), args.jobs, task)


def finish_dense(args, tables, family):
    b = args.build
    phase = f"dense_{family}"
    merge(b, family, b / f"{phase}_pending.tsv", sorted((b / phase).glob("layout*.tsv")))
    tail = decide12(args, tables, phase)
    additional = {"3-10": ("local", "two_3-10"), "5-8": ("two_5-8",)}
    catalogue = b / f"catalogo12_{family}.tsv"
    inputs = [tail, *(b / f"{label}_exact_remaining.tsv" for label in additional.get(family, ()))]
    merge(b, family, catalogue, inputs)
    print(family, row(catalogue.with_suffix(".csv")), flush=True)


def catalogue_args(build, families):
    result = []
    for sig in PRIOR:
        result.extend([sig, DATA / f"diametrais_12_{sig}.tsv"])
    for sig in families:
        result.extend([sig, build / f"catalogo12_{sig}.tsv"])
    return result


def finish15(args, tables, family, needed):
    b = args.build
    phase = f"size15_{family}"
    dest = b / phase
    dest.mkdir(exist_ok=True)
    cat_args = catalogue_args(b, needed)

    def generate(i):
        p = dest / f"part{i:02}"
        invoke([b / "routes16", "size15", family, str(i), str(SHARDS), p.with_suffix(".tsv"), *cat_args],
               p.with_suffix(".csv"))

    parallel(range(SHARDS), args.jobs, generate)
    source = b / f"{phase}_pending.tsv"
    merge(b, family, source, sorted(dest.glob("part*.tsv")))
    tail = decision(args, tables, f"positive15_{family}", source, 15, 10, 5, 12000, "positive")
    return decision(args, tables, f"exact15_{family}", tail, 15, 10, 10, 500_000_000, "exact")


def reference12(args, tables, sig):
    b = args.build
    source = b / f"catalogo12_{sig}.tsv"
    dest = b / f"reference12_{sig}"
    dest.mkdir(exist_ok=True)

    def task(i):
        invoke([b / "decide6", tables, source, "8", "150000000", str(i), str(SHARDS)],
               dest / f"part{i:02}.csv")

    parallel(range(SHARDS), args.jobs, task)
    return verify_search(source, sorted(dest.glob("*.csv")), 8)[0]


def prefixes11():
    return [(a,c,d) for a in range(1,7) for c in range(1,12) if c != a
            for d in (tuple(x for x in range(1,12) if x not in (a,c)) if a == 1 else (0,))]


def generate11(args, tables, branch):
    b = args.build
    dest = b / branch
    dest.mkdir(exist_ok=True)
    if branch == "single11_from9":
        def from9(i):
            p = dest / f"part{i:02}"
            invoke([b / "single11", "from9", tables, b / "d9.tsv", str(i), str(SHARDS), p.with_suffix(".tsv")],
                   p.with_suffix(".csv"))
        parallel(range(SHARDS), args.jobs, from9)
    else:
        assert branch == "single11_dense"
        def part(prefix):
            a,c,d = prefix
            p = dest / f"part{a:02}{c:02}{d:02}"
            invoke([b / "single11", "dense", tables, str(a), str(c), str(d), p.with_suffix(".tsv")],
                   p.with_suffix(".csv"))
        parallel(prefixes11(), args.jobs, part)


def lift11(args, tables, branch):
    b = args.build
    src = b / f"{branch}_pending.tsv"
    merge(b, "12", src, sorted((b / branch).glob("part*.tsv")))
    folder = b / f"{branch}_lift12"
    folder.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=b) as temp, ExitStack() as stack:
        inputs = [Path(temp) / f"part{i:02}.tsv" for i in range(SHARDS)]
        outputs = [stack.enter_context(f.open("w")) for f in inputs]
        for i, line in enumerate(stack.enter_context(src.open())):
            outputs[i % SHARDS].write(line)
        for f in outputs:
            f.close()

        def part(i):
            p = folder / f"part{i:02}"
            invoke([b / "single11", "extend", tables, D10, inputs[i], p.with_suffix(".tsv")],
                   p.with_suffix(".csv"))
        parallel(range(SHARDS), args.jobs, part)
    print(branch, "size-eleven remaining", row(src.with_suffix(".csv")), flush=True)
    base = b / f"{branch}_lift12_pending.tsv"
    merge(b, "13", base, sorted(folder.glob("part*.tsv")))
    return decide12(args, tables, f"{branch}_lift12")


def finish_single(args, tables, branches):
    b = args.build
    tails = [b / "unsigned_exact_remaining.tsv",
             *(b / f"{branch}_lift12_exact_remaining.tsv" for branch in branches)]
    merge(b, "13", b / "catalogo12_13.tsv", tails)
    print("13", row(b / "catalogo12_13.csv"), flush=True)
    reference12(args, tables, "13")
    return finish15(args, tables, "2-14", ("13",))


def main():
    from audit16 import verify

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--jobs", type=int, default=min(os.cpu_count() or 1, 4), choices=range(1, SHARDS + 1))
    parser.add_argument("--verify-records", action="store_true")
    parser.add_argument("--complete-single", action="store_true",
                        help="enumerate the entire two-branch reduction for (2,14)")
    args = parser.parse_args()
    args.build = args.build.resolve()
    args.build.mkdir(parents=True, exist_ok=True)
    tables = ensure_tables(args)
    recorded = ROOT / "results"
    if not args.verify_records:
        for name, source in (("dense16", SRC / "dense16.cpp"), ("routes16", SRC / "routes16.cpp"),
                             ("single11", SRC / "single11.cpp"),
                             ("decisions", SRC / "decisions.cpp"), ("decide6", SRC / "precedentes/decide6.cpp")):
            compile_program(args.cxx, source, args.build / name)
        d9 = args.build / "d9.tsv"
        write_size_nine(DATA / "diametral9_gray.u8", tables, d9)
        pilots(args, tables, d9)
        unsigned(args, tables)
        generate_patterns(args, tables)
        for short, n in DENSE:
            family = f"{short}-{13 - short}"
            enumerate_dense(args, tables, short, n)
            finish_dense(args, tables, family)
            reference12(args, tables, family)
        for family, needed in TARGETS.items():
            finish15(args, tables, family, needed)
        branches = ("single11_from9", "single11_dense") if args.complete_single else ("single11_from9",)
        for branch in branches:
            generate11(args, tables, branch)
            lift11(args, tables, branch)
        if args.complete_single:
            finish_single(args, tables, branches)
    summary = verify(recorded if args.verify_records else args.build, tables)
    expected = recorded / "summary.json"
    if expected.exists():
        assert summary == json.loads(expected.read_text()), "recorded results differ"
    print(json.dumps(summary, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
