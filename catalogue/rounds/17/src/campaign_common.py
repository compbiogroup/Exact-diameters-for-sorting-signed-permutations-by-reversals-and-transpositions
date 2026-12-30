"""Build, table, and decision helpers reused from Round 16."""

from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from audit import verify_search
from audit13 import Replay, sha256

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
DATA = ROOT / "data"
D10 = DATA / "diametral10.tsv"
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
