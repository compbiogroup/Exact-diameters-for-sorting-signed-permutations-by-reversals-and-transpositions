"""Reproduce the catalogue of size 12 and the size-15 pilot."""

import argparse
import json
import os
from pathlib import Path

from audit import write_size_nine
from campaign_common import (DATA, D10, ROOT, SHARDS, SRC, compile_program, decision, decide12,
                             ensure_tables, invoke, merge, parallel, reference12)


TARGETS = {
    "2-3-3-5": ("reverse_reversal", "reverse_2-3-3-5"),
    "2-3-4-4": ("reverse_2-3-4-4",),
    "3-3-3-4": ("reverse_3-3-3-4", "dense_3-3-3-4"),
}
PILOT_LAYOUTS = 64


def prepare(args, tables):
    build = args.build
    programs = {
        "reverse17": SRC / "reverse17.cpp",
        "enumerate17": SRC / "enumerate17.cpp",
        "dense16": SRC / "dense16.cpp",
        "decisions": SRC / "decisions.cpp",
        "decide6": SRC / "precedentes" / "decide6.cpp",
    }
    parallel(programs.items(), min(args.jobs, 5),
             lambda pair: compile_program(args.cxx, pair[1], build / pair[0]))
    write_size_nine(DATA / "diametral9_gray.u8", tables, build / "d9.tsv")
    patterns = build / "patterns"
    patterns.mkdir(exist_ok=True)
    for k in (4, 5):
        path = patterns / f"patterns{k}"
        invoke([build / "dense16", "templates", tables, str(k), path.with_suffix(".bin")],
               path.with_suffix(".csv"))
    for n in (12, 15):
        invoke([build / "enumerate17", f"layouts{n}"], build / f"layouts{n}.csv")


def reverse(args, tables):
    build = args.build
    routes = ("reversal", *TARGETS)
    for route in routes:
        (build / f"reverse_{route}").mkdir(exist_ok=True)

    def task(item):
        route, i = item
        p = build / f"reverse_{route}" / f"part{i:02}"
        invoke([build / "reverse17", tables, D10, build / "d9.tsv", route, str(i), str(SHARDS),
                p.with_suffix(".tsv")], p.with_suffix(".csv"))

    parallel(((route, i) for route in routes for i in range(SHARDS)), args.jobs, task)


def pilot_indices(total):
    return [(2 * i + 1) * total // (2 * PILOT_LAYOUTS) for i in range(PILOT_LAYOUTS)]


def dense(args, tables, size):
    build = args.build
    header, *supports = (build / f"layouts{size}.csv").read_text().splitlines(keepends=True)
    if size == 15:
        supports = [supports[i] for i in pilot_indices(len(supports))]
        (build / "pilot_layouts.csv").write_text(header + "".join(supports))
    group = build / ("pilot15" if size == 15 else "dense_3-3-3-4")
    group.mkdir(exist_ok=True)

    def task(i):
        p = group / f"part{i:02}"
        layouts = p.with_suffix(".layouts")
        layouts.write_text(header + "".join(supports[i::SHARDS]))
        source = build / "catalogo12_completo.tsv" if size == 15 else D10
        invoke([build / "enumerate17", "pilot15" if size == 15 else "complete12", tables, source,
                build / "patterns/patterns4.bin", build / "patterns/patterns5.bin",
                layouts, p.with_suffix(".tsv")], p.with_suffix(".csv"))

    parallel(range(SHARDS), args.jobs, task)


def finish12(args, tables):
    build = args.build
    new = []
    for sig, groups in TARGETS.items():
        pending = [p for group in groups for p in sorted((build / group).glob("part*.tsv"))]
        phase = f"complete12_{sig}"
        merge(build, sig, build / f"{phase}_pending.tsv", pending)
        tail = decide12(args, tables, phase)
        out = build / f"catalogo12_{sig}.tsv"
        merge(build, sig, out, [tail])
        reference12(args, tables, sig)
        new.append(out)

    catalogues = [*sorted((DATA / "prior12").glob("*.tsv")), *new]
    with (build / "catalogo12_completo.tsv").open("w") as output:
        lines = (line for path in catalogues for line in path.read_text().splitlines())
        for i, line in enumerate(lines):
            print(f"d12_{i}", line.split(maxsplit=1)[1], file=output)


def finish15(args, tables):
    build = args.build
    pending = build / "pilot15_pending.tsv"
    merge(build, "3-4-4-5", pending, sorted((build / "pilot15").glob("part*.tsv")))
    tail = decision(args, tables, "pilot15_positive", pending, 15, 10, 5, 12000, "positive")
    return decision(args, tables, "pilot15_exact", tail, 15, 10, 10, 25_000_000, "exact")


def main():
    from audit17 import verify

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--jobs", type=int, default=4, choices=range(1, SHARDS + 1))
    parser.add_argument("--verify-records", action="store_true")
    args = parser.parse_args()
    args.build = args.build.resolve()
    args.build.mkdir(parents=True, exist_ok=True)
    tables = ensure_tables(args)
    if args.verify_records:
        recorded = ROOT / "results"
        summary = verify(recorded, tables)
        assert summary == json.loads((recorded / "summary.json").read_text())
    else:
        prepare(args, tables)
        reverse(args, tables)
        dense(args, tables, 12)
        finish12(args, tables)
        dense(args, tables, 15)
        finish15(args, tables)
        summary = verify(args.build, tables)
        (args.build / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
