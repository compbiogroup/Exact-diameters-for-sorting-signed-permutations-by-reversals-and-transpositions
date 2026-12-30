#!/usr/bin/env python3
"""Recompute the finite checks in the reversal-transposition diameter paper."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha256
from itertools import combinations
import json
from math import factorial
import os
from pathlib import Path
import struct
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "core/src"
DATA = ROOT / "core/data"
EXPECTED = ROOT / "core/expected"
CATALOGUE = ROOT / "catalogue/catalogo12_completo.tsv"


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def call(*arguments, output=None, errors=None, env=None):
    command = [str(argument) for argument in arguments]
    return subprocess.run(command, stdout=output, stderr=errors,
                          env=env, text=True, check=True)


def capture(*arguments):
    return subprocess.check_output(list(map(str, arguments)), text=True)


def table_hash(path):
    with path.open("rb") as handle:
        digest = sha256()
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
        return digest.hexdigest()


def read_hashes(path):
    return {name: digest for digest, name in (line.split() for line in path.read_text().splitlines())}


def rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def words(path):
    return {row[0]: tuple(map(int, row[2:])) for row in
            (line.split() for line in path.read_text().splitlines())}


def inverse(word):
    result = [0] * len(word)
    for i, x in enumerate(word, 1):
        result[abs(x)-1] = i if x > 0 else -i
    return tuple(result)


def reflect(word):
    return tuple((1 if x > 0 else -1) * (len(word) + 1 - abs(x))
                 for x in word[::-1])


def move_cuts(size):
    for i, j in combinations(range(size+1), 2):
        yield (i, j)
    yield from combinations(range(size+1), 3)


def mutate(word, cuts):
    i, j, *tail = cuts
    if tail:
        k = tail[0]
        return word[:i] + word[j:k] + word[i:j] + word[k:]
    return word[:i] + tuple(-x for x in word[i:j][::-1]) + word[j:]


def shared_cuts(word):
    extended = (0, *word, len(word)+1)
    return [i for i, (p, q) in enumerate(zip(extended, extended[1:])) if q == p+1]


def expand_one(word, label):
    size = len(word)
    result = [1] if label == 0 else []
    for x in word:
        value = abs(x)
        if value == label:
            result.extend((x, x+1) if x > 0 else (x-1, x))
        else:
            result.append(x + (1 if x > 0 else -1) * (value > label))
    if label == size+1:
        result.append(size+1)
    return tuple(result)


def validate_d11_candidates(seeds):
    steps = list(move_cuts(11))
    incident = {i: [step for step in steps if i in step] for i in range(12)}
    candidates = set()
    for seed in seeds:
        for label in range(12):
            expanded = expand_one(seed, label)
            cuts = shared_cuts(expanded)
            require(len(cuts) == 1, "D(11): expansion did not create exactly one adjacency")
            for step in incident[cuts[0]]:
                candidate = mutate(expanded, step)
                if not shared_cuts(candidate):
                    candidates.add(candidate)
    require(len(candidates) == 128532, "D(11): unexpected number of distinct candidates")


def beta(m):
    return tuple(x if x % 3 == 0 else -x for x in range(1, 3 * m))


def table_distance(tables, word):
    size = len(word)
    available = list(range(1, size + 1))
    rank = 0
    signs = 0
    for i, marker in enumerate(word):
        j = available.index(abs(marker))
        rank += j * factorial(size - 1 - i)
        available.pop(j)
        signs |= int(marker < 0) << i
    with (tables / f"dist_{size}.bin").open("rb") as handle:
        handle.seek((rank << size) + signs)
        return handle.read(1)[0]


class Campaign:
    def __init__(self, args):
        self.build = args.build.resolve()
        self.bin = self.build / "bin"
        self.tables = self.build / "tables"
        self.jobs = args.jobs
        self.cxx = args.cxx
        self.bin.mkdir(parents=True, exist_ok=True)
        self.tables.mkdir(exist_ok=True)

    def compile(self, name, source, extra=()):
        output = self.bin / name
        call(self.cxx, "-O3", "-std=c++20", "-I", SOURCE / "dam",
             *extra, SOURCE / source, "-o", output)
        return output

    def build_tables(self):
        hashes = read_hashes(DATA / "bfs_sha256.txt")
        pending = [n for n in range(1, 10)
                   if not (file := self.tables / f"dist_{n}.bin").exists()
                   or table_hash(file) != hashes[file.name]]
        if pending:
            bfs = self.compile("projected_bfs", "dam/projected_bfs.cpp", ("-fopenmp",))
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = str(self.jobs)
            for n in pending:
                path = self.tables / f"dist_{n}.bin"
                call(bfs, n, path, env=env)
                require(table_hash(path) == hashes[path.name], f"wrong exact table at n={n}")
        print("Exact tables through size nine verified.", flush=True)

    def parallel(self, function, arguments):
        with ThreadPoolExecutor(max_workers=self.jobs) as pool:
            return list(pool.map(function, arguments))

    def baseline(self):
        self.build_tables()
        witnesses = self.compile("diameter_no_cover", "diameter_search.cpp", ("-DRT_DIAMETER_NO_COVER",))
        frontier = self.compile("verify_frontier", "verify_frontier.cpp")
        seeds = set(words(DATA / "diametral10.tsv").values())
        representative_words = words(DATA / "diametral10_reps.tsv")
        closure = {q for p in representative_words.values()
                   for q in (p, inverse(p), reflect(p), reflect(inverse(p)))}
        require(len(representative_words) == 63 and len(seeds) == 198 and closure == seeds,
                "size-ten seeds fail closure or count")
        for m in range(1, 4):
            require(table_distance(self.tables, beta(m)) == 2 * m,
                    f"wrong exact table entry for beta_{m}")
        for m in (4, 5):
            require(words(DATA / f"beta{m}.tsv") == {f"beta{m}": beta(m)},
                    f"wrong input for beta_{m}")
        for name, file, depth, groups, moves in [
            ("d10", "diametral10_reps.tsv", 7, None, 220),
            ("C4", "control_C4.tsv", 8, 340, 364),
            ("beta4", "beta4.tsv", 7, 138, 286),
            ("beta5", "beta5.tsv", 9, 274, 560),
        ]:
            log = self.build / f"{name}_exclusion.csv"
            with log.open("w") as handle:
                call(witnesses, "focus", self.tables, DATA / file, depth, 0, 1,
                     500000000, "no-patterns", output=handle)
            grouped = Counter()
            for row in rows(log):
                require(row["status"] == "excluded", f"unresolved exclusion in {name}")
                grouped[row["id"]] += int(row["class_size"])
            require(set(grouped) == set(words(DATA / file)), f"incomplete witness list in {name}")
            require(all(count == moves for count in grouped.values()), f"incomplete first moves in {name}")
            if groups is not None:
                require(len(rows(log)) == groups, f"unexpected number of first-move groups in {name}")
            print(f"{name}: all horizon-{depth} searches exhausted without the component-cover bound.", flush=True)

        def check_size_ten(shard):
            output = capture(frontier, self.tables / "dist_9.bin", DATA / "diametral10.tsv",
                             10, shard, self.jobs, DATA / "size10_scenarios.tsv").strip()
            (self.build / f"d10_frontier_{shard}.csv").write_text(output + "\n")
            fields = tuple(map(int, output.split(",")))
            require(len(fields) == 7 and fields[:2] == (10, shard), "wrong size-ten shard")
            return fields[2:]

        checks = self.parallel(check_size_ten, range(self.jobs))
        totals = tuple(map(sum, zip(*checks)))
        require(totals == (51189, 30969345, 29874647, 0, 539),
                "D(10): unexpected size-ten frontier totals")
        print("D(10): all 29,874,647 reduced occurrences covered, with 539 uses of 33 explicit scenarios.",
              flush=True)

        result = capture(frontier, self.tables / "dist_9.bin", DATA / "diametral10.tsv", 11, 0, 1).strip()
        (self.build / "d11_frontier.csv").write_text(result + "\n")
        require(result == "11,0,198,156816,149760,0", "D(11) predecessor check disagrees")
        validate_d11_candidates(seeds)
        print("D(11): 128,532 distinct reduced candidates, all certified within eight moves.", flush=True)

    def reverse(self):
        self.build_tables()
        require(sys.byteorder == "little", "the reference key hashes use little-endian encoding")
        program = self.compile("reverse13", "reverse13.cpp", ("-DRT_DIAMETER_NO_COVER",))
        seed = DATA / "diametral10.tsv"
        out = self.build / "reverse"
        out.mkdir(exist_ok=True)
        recorded = json.loads((EXPECTED / "reverse_summary.json").read_text())

        def generate(i):
            with (out / f"gen_{i}.csv").open("w") as handle:
                call(program, "generate", seed, i, 12, out / f"shard_{i}.bin", output=handle)
            return rows(out / f"gen_{i}.csv")[0]

        gener = self.parallel(generate, range(12))
        for key, expected in recorded["generations"].items():
            require(sum(int(row[key]) for row in gener) == expected, f"reverse count disagrees for {key}")

        merged = out / "reverse_all.bin"
        call(sys.executable, SOURCE / "merge_keys.py", merged,
             *[out / f"shard_{i}.bin" for i in range(12)])
        hash_reference = read_hashes(EXPECTED / "keys_sha256.txt")
        require(table_hash(merged) == hash_reference[merged.name], "unexpected reverse class set")

        def phase(keyfile, name, shards, stage, cap):
            def job(i):
                path = out / f"{name}_{i}.csv"
                with path.open("w") as out_handle, (out / f"{name}_{i}.counts").open("w") as err_handle:
                    call(program, "filter", seed, self.tables, keyfile, i, shards, stage, cap,
                         output=out_handle, errors=err_handle)
                return rows(path)
            return [row for part in self.parallel(job, range(shards)) for row in part]

        deferred = phase(merged, "first", 8, 0, 4000000)
        first_pass_counts = []
        for i in range(8):
            counts = tuple(map(int, (out / f"first_{i}.counts").read_text().strip().split(",")))
            require(len(counts) == 9 and counts[0] == i, "invalid first-pass tally")
            first_pass_counts.append(counts[1:])
        columns = ("input_classes", "adjacency_certificate", "heuristic", "stronger_contraction",
                   "exact_found", "deferred", "distance10", "one_move_certificate")
        observed = dict(zip(columns, map(sum, zip(*first_pass_counts))))
        observed["two_move_certificate"] = observed["adjacency_certificate"] - observed["one_move_certificate"]
        require(observed == recorded["first_filter"], "reverse first-pass certificate counts disagree")
        require(all(row["status"] == "budget" for row in deferred), "unexpected first-pass status")
        keys = sorted({int(row["key"]) for row in deferred})
        require(len(keys) == len(deferred) == 7314, "unexpected residual class count")
        tail = out / "deep.bin"
        tail.write_bytes(struct.pack(f"<{len(keys)}Q", *keys))
        require(table_hash(tail) == hash_reference[tail.name], "unexpected residual class set")
        final = phase(tail, "deep", 6, 1, 8000000)
        require(len(final) == 7314 and all(row["status"] == "found" for row in final),
                "an upper certificate is missing")
        print("Case A: all 5,357,596 reverse classes certified.", flush=True)

    def matchings(self):
        self.build_tables()
        program = self.compile("control5", "control5.cpp", ("-DRT_DIAMETER_NO_COVER",))
        clauses = DATA / "critical_clauses.txt"
        generator = self.compile("short_certificates", "short_certificates.cpp")
        regenerated = capture(generator, "clauses", 13, 2, 3, 5, 5)
        require(regenerated == clauses.read_text(), "regenerated pattern file differs")
        call(sys.executable, SOURCE / "check_clauses5.py", clauses)
        recorded = json.loads((EXPECTED / "matching_jobs.json").read_text())
        validate_partitions(recorded)
        out = self.build / "matchings"
        out.mkdir(exist_ok=True)

        def job(row):
            sig, i, j = (row[key] for key in ("signature", "anchor", "second"))
            args = [program, self.tables, DATA / "diametral10.tsv", clauses,
                    sig, i, 250000000 if j or not row["rotate"] else 300000000, 20000000]
            if row["rotate"]:
                args.append("rotate")
            if j:
                args.append(j)
            result = json.loads(capture(*args))
            require(result["status"] == "complete", f"incomplete matching job {sig}/{i}/{j}")
            for key in ("nodes", "models", "certified", "full", "digest", "profiles"):
                require(result[key] == row[key], f"matching record differs in {sig}/{i}/{j}/{key}")
            (out / f"{sig}_{i}_{j}.json").write_text(json.dumps(result, indent=2) + "\n")
            return result["certified"]

        checked = sum(self.parallel(job, recorded))
        require(checked == 338264899, "unexpected final certified-leaf count")
        print(f"Case B: {checked:,} complete leaves certified in 421 final jobs.", flush=True)

    def cut(self):
        call(sys.executable, ROOT / "catalogue/verify_orbits.py")
        program = self.compile("catalogue_cut", "catalogue_cut.cpp", ("-DRT_DIAMETER_NO_COVER",))
        input_file = self.build / "cut_candidates.bin"
        gen = capture(program, "generate", CATALOGUE, input_file)
        require(gen.splitlines()[-1] == "3618160,3479922,2045771", "catalogue predecessor counts disagree")

        def part(i):
            report = capture(program, "certify", CATALOGUE, input_file, i, self.jobs)
            path = self.build / f"cut_{i}.csv"
            path.write_text(report)
            output, = rows(path)
            return int(output["by_cycle"]), int(output["by_one"])

        counts = self.parallel(part, range(self.jobs))
        require(tuple(map(sum, zip(*counts))) == (3058,2042713), "catalogue certificates disagree")
        print("Second proof: all 2,045,771 classes certified by a cycle bound or one move.", flush=True)


def signatures(total, minimum=3, max_parts=4):
    if total == 0:
        yield ()
    elif max_parts:
        for first in range(minimum, total+1):
            for rest in signatures(total-first, first, max_parts-1):
                yield (first, *rest)


def validate_partitions(records):
    split = {"3-4-7", "3-11", "4-10", "14"}
    target = set()
    for parts in signatures(14):
        tag = "-".join(map(str, parts))
        for first in range(2,27):
            seconds = range(3,28) if tag in split and first == 2 else (0,)
            target.update((tag, first, second) for second in seconds)
    seen = {(row["signature"], row["anchor"], row["second"]) for row in records}
    require(len(records) == len(seen) == 421 and seen == target, "partition manifest is incomplete")
    require(all(row["rotate"] == (row["signature"] != "3-3-4-4") for row in records),
            "wrong symmetry setting")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=("baseline", "reverse", "matchings", "cut", "all"))
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--cxx", default=os.environ.get("CXX", "g++"))
    parser.add_argument("--build", type=Path, default=ROOT / "build")
    args = parser.parse_args()
    require(args.jobs > 0, "--jobs must be positive")
    campaign = Campaign(args)
    runs = ("baseline", "reverse", "matchings", "cut") if args.check=="all" else (args.check,)
    for item in runs:
        getattr(campaign, item)()


if __name__ == "__main__":
    main()
