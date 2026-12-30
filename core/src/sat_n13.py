"""Search the entire critical class for an order without short adjacency gains."""
import argparse
from itertools import combinations
import json
import subprocess
from time import monotonic

from sat_rt import solver_api
from verify_results import apply, count_adjacencies, matching, cycles_of


N = 13
PAIRS = list(combinations(range(2 * (N + 1)), 2))
ID = {edge: i for i, edge in enumerate(PAIRS)}
DECLARATIONS = "\n".join(f"(declare-const g{i} Bool)" for i in range(len(PAIRS)))


def join_assumptions(pairs):
    return "(assert (or " + " ".join(f"(not g{i})" for i in pairs) + "))\n"


def start_formula(clause_path):
    e = 2 * N + 2
    lines = [DECLARATIONS]

    def declare(name, kind, expression=None):
        lines.append(f"(declare-const {name} {kind})")
        if expression:
            lines.append(f"(assert (= {name} {expression}))")
        return name

    def assert_(formula):
        lines.append(f"(assert {formula})")

    def number(i):
        return f"(_ bv{i} 4)"

    ranks = [declare(f"p{i}", "(_ BitVec 4)") for i in range(1, N + 1)]
    assert_(f"(distinct {' '.join(ranks)})")
    ordered_ends = [(number(0), "false")]
    for i, rank in enumerate(ranks, 1):
        sign = declare(f"n{i}", "Bool")
        assert_(f"(and (bvule {number(1)} {rank}) (bvule {rank} {number(N)}))")
        smaller = f"(bvsub {rank} {number(1)})"
        ordered_ends.extend([
            (declare(f"end{2*i-1}", "(_ BitVec 4)", f"(ite {sign} {rank} {smaller})"), f"(not {sign})"),
            (declare(f"end{2*i}", "(_ BitVec 4)", f"(ite {sign} {smaller} {rank})"), sign),
        ])
    ordered_ends.append((number(N), "true"))
    assert len(ordered_ends) == e
    for i, (a, b) in enumerate(PAIRS):
        pa, sa = ordered_ends[a]
        pb, sb = ordered_ends[b]
        assert_(f"(= g{i} (and (= {pa} {pb}) (xor {sa} {sb})))")
        if a // 2 == b // 2:
            assert_(f"(not g{i})")

    # Ranks certify that each alternating cycle contains one of at most
    # three chosen black cuts. Collapse each black edge to its cut vertex.
    level = [declare(f"lev{i}", "(_ BitVec 4)") for i in range(N + 1)]
    root = [declare(f"root{i}", "Bool", f"(= {lev} {number(0)})") for i, lev in enumerate(level)]
    assert_(f"((_ at-most 3) {' '.join(root)})")
    for a, lev in enumerate(level):
        adjacent = []
        for b, lev_b in enumerate(level):
            if b == a:
                continue
            gray = [f"g{ID[tuple(sorted((2*a+p, 2*b+q)))]}" for p in range(2) for q in range(2)]
            adjacent.append(f"(and (bvult {lev_b} {lev}) (or {' '.join(gray)}))")
        assert_(f"(or {root[a]} {' '.join(adjacent)})")

    with open(clause_path, encoding="ascii") as f:
        lines += [join_assumptions(map(int, row.split())).strip() for row in f]
    return "\n".join(lines)


def extremities(p):
    ends = [0]
    for value in p:
        left = 2 * abs(value) - 1
        ends += [left + (value < 0), left + (value > 0)]
    return ends + [2 * len(p) + 1]


def generalized_clauses(source, path, goal):
    gray = matching(source)
    p = tuple(range(1, len(source) + 1))
    opened = set()
    for move in path:
        ends = extremities(p)
        for cut in map(int, move[1:].split(":")):
            for v in ends[2 * cut:2 * cut + 2]:
                opened.add(v // 2)
        p = apply(p, move)
    ends = extremities(p)
    actual_pairs = [(a, b) for a, b in zip(ends[::2], ends[1::2]) if gray[a] == b]
    base_cuts = sorted(opened)
    mapping = {value: i for i, value in enumerate(base_cuts)}
    output = set()
    for selected in combinations(actual_pairs, goal):
        pattern = [(mapping[a//2], a%2, mapping[b//2], b%2) for a, b in selected]
        for layout in combinations(range(len(source) + 1), len(base_cuts)):
            edge_ids = (ID[tuple(sorted((2 * layout[a] + s, 2 * layout[b] + t)))]
                        for a, s, b, t in pattern)
            output.add(tuple(sorted(edge_ids)))
    return output


def solve(executable, clause_path, seconds, max_cases, library=None):
    import re

    lib = solver_api(library)
    cfg = lib.mk_config()
    lib.set_param_value(cfg, b"timeout", str(seconds * 1000).encode())
    ctx = lib.mk_context(cfg)
    lib.del_config(cfg)
    solver = lib.mk_solver_for_logic(ctx, lib.mk_string_symbol(ctx, b"QF_FD"))
    lib.solver_inc_ref(ctx, solver)
    begin = monotonic()
    used = set()
    query = subprocess.Popen([executable, "solve"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                             stderr=None, text=True, encoding="ascii")
    try:
        problem = start_formula(clause_path)
        lib.solver_from_string(ctx, solver, problem.encode())
        assert not lib.get_error_code(ctx)
        print(json.dumps({"type": "start", "solver": lib.get_full_version().decode(),
                          "formula_bytes": len(problem), "timeout_per_query_s": seconds}), flush=True)
        for trial in range(max_cases):
            if monotonic() - begin > seconds:
                print(json.dumps({"type": "finish", "status": "wall_budget", "cases": trial,
                                  "seconds": round(monotonic() - begin, 3)}), flush=True)
                break
            status = lib.solver_check(ctx, solver)
            if status != 1:
                reason = lib.solver_get_reason_unknown(ctx, solver).decode() if status == 0 else ""
                print(json.dumps({"type": "finish", "status": "unknown" if status == 0 else "unsat",
                                  "reason": reason, "cases": trial,
                                  "seconds": round(monotonic() - begin, 3)}), flush=True)
                break
            decoded = lib.model_to_string(ctx, lib.solver_get_model(ctx, solver)).decode()
            fields = dict(re.findall(r"(\w+) -> (#b[01]+|#x[0-9a-f]+|true|false)", decoded))
            source = []
            for i in range(1, N + 1):
                rank = fields[f"p{i}"]
                v = int(rank[2:], 2 if rank.startswith("#b") else 16)
                source.append(-v if fields[f"n{i}"] == "true" else v)
            source = tuple(source)
            assert sorted(map(abs, source)) == list(range(1, N + 1))
            assert len(cycles_of(matching(source))[0]) <= 3 and not count_adjacencies(source)
            query.stdin.write(" ".join(map(str, source)) + "\n")
            query.stdin.flush()
            line = query.stdout.readline()
            if not line:
                raise RuntimeError("adjacency checker stopped before giving a result")
            result, k, signature, raw = line.rstrip("\n").split(",")
            scenario = raw.split(";") if raw else []
            record = {"type": "case", "trial": trial + 1, "status": result, "permutation": source,
                      "depth": int(k), "signature": signature, "scenario": scenario}
            if result != "found":
                print(json.dumps(record), flush=True)
                print(json.dumps({"type": "finish", "status": "case_unresolved",
                                  "seconds": round(monotonic() - begin, 3)}), flush=True)
                break
            q = source
            for move in scenario:
                q = apply(q, move)
            goal = int(k) + 1
            assert len(scenario) <= int(k) and count_adjacencies(q) >= goal
            clauses = generalized_clauses(source, scenario, goal) - used
            active = {ID[a, b] for a, b in enumerate(matching(source)) if a < b}
            assert any(set(clause) <= active for clause in clauses), record
            used.update(clauses)
            lib.solver_from_string(ctx, solver,
                "".join(join_assumptions(ids) for ids in sorted(clauses)).encode())
            assert not lib.get_error_code(ctx)
            record.update(clauses_added=len(clauses), seconds=round(monotonic() - begin, 3))
            print(json.dumps(record), flush=True)
        else:
            print(json.dumps({"type": "finish", "status": "case_budget", "cases": max_cases,
                              "seconds": round(monotonic() - begin, 3)}), flush=True)
    finally:
        query.stdin.close()
        query.stdout.close()
        query.wait()
        lib.solver_dec_ref(ctx, solver)
        lib.del_context(ctx)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    parser.add_argument("clauses")
    parser.add_argument("--seconds", type=int, default=180)
    parser.add_argument("--cases", type=int, default=256)
    parser.add_argument("--library")
    args = parser.parse_args()
    solve(args.executable, args.clauses, args.seconds, args.cases, args.library)
