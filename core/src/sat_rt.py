"""Independent bounded solver via the Z3 C API, loaded from the system library."""
import argparse
import ctypes as C
import ctypes.util
import itertools
import json
import re
import time


def solver_api(path):
    lib = C.CDLL(path or ctypes.util.find_library("z3") or "libz3.so.4")
    pointer, string, integer = C.c_void_p, C.c_char_p, C.c_int
    signatures = {
        "mk_config": (pointer,),
        "set_param_value": (None, pointer, string, string),
        "mk_context": (pointer, pointer),
        "del_config": (None, pointer),
        "del_context": (None, pointer),
        "mk_string_symbol": (pointer, pointer, string),
        "mk_solver_for_logic": (pointer, pointer, pointer),
        "solver_inc_ref": (None, pointer, pointer),
        "solver_dec_ref": (None, pointer, pointer),
        "solver_from_string": (None, pointer, pointer, string),
        "solver_check": (integer, pointer, pointer),
        "solver_get_reason_unknown": (string, pointer, pointer),
        "solver_get_model": (pointer, pointer, pointer),
        "model_to_string": (string, pointer, pointer),
        "get_error_code": (integer, pointer),
        "get_full_version": (string,),
    }
    for name, (result, *args) in signatures.items():
        routine = getattr(lib, "Z3_" + name)
        routine.restype = result
        routine.argtypes = args
        setattr(lib, name, routine)
    return lib


def formula(start, horizon, known_projection_bound, fixed):
    n = len(start)
    width = (2 * n + 2).bit_length()
    declarations, constraints = [], []

    def var(name, sort="Bool"):
        declarations.append(f"(declare-const {name} {sort})")
        return name

    def add(*parts):
        constraints.extend(f"(assert {part})" for part in parts)

    def bv(i):
        return f"(_ bv{i} {width})"

    def all_of(parts):
        parts = list(parts)
        return "(and " + " ".join(parts) + ")" if parts else "true"

    def any_of(parts):
        parts = list(parts)
        return "(or " + " ".join(parts) + ")" if parts else "false"

    def at_least(parts, minimum):
        # The pseudo-Boolean cardinality constraint has single-unit weights.
        return f"((_ at-least {minimum}) " + " ".join(parts) + ")"

    sort = f"(_ BitVec {width})"
    xs = [[bv(0)] + [var(f"x_{t}_{v}", sort) for v in range(1, n + 1)]
          + [bv(n + 1)] for t in range(horizon + 1)]
    signs = [["false"] + [var(f"neg_{t}_{v}") for v in range(1, n + 1)]
             + ["false"] for t in range(horizon + 1)]
    for i, marker in enumerate(start, 1):
        v = abs(marker)
        add(f"(= {xs[0][v]} {bv(i)})",
            f"(= {signs[0][v]} {'true' if marker < 0 else 'false'})")
    for v in range(1, n + 1):
        add(f"(= {xs[-1][v]} {bv(v)})", f"(not {signs[-1][v]})")

    adjacency = []
    for t in range(horizon + 1):
        adj = []
        for v in range(n + 1):
            a = var(f"adj_{t}_{v}")
            adj.append(a)
            x, y = xs[t][v:v + 2]
            s, r = signs[t][v:v + 2]
            add(f"(= {a} (and (= {s} {r}) "
                f"(= (ite {s} {x} {y}) (bvadd (ite {s} {y} {x}) {bv(1)}))))")
            if t:
                add(f"(=> {adjacency[-1][v]} {a})")
        adjacency.append(adj)
        threshold = n + 1 - 3 * (horizon - t)
        if 0 < threshold < n + 1:
            add(at_least(adj, threshold))

    groups = []
    if known_projection_bound:
        # Delete one negative pair and one of its adjacent positive separators.
        # The remaining order standardizes to beta_(m-1).
        for first in range(1, n, 3):
            for sep in (first - 1, first + 2):
                if 0 < sep <= n:
                    groups.append({first, first + 1, sep})
    retained = [[v for v in range(1, n + 1) if v not in group] for group in groups]
    nontrivial_moves = [[] for _ in groups]
    for t in range(horizon):
        a, b, c = (var(f"{key}_{t}", sort) for key in "abc")
        rev, idle = var(f"rev_{t}"), var(f"idle_{t}")
        add(f"(bvult {a} {b})", f"(bvule {c} {bv(n)})",
            f"(=> {rev} (= {b} {c}))", f"(=> (not {rev}) (bvult {b} {c}))")
        if t:
            add(f"(=> idle_{t - 1} idle_{t})")
        if fixed:
            if t >= len(fixed):
                add(idle)
            else:
                move = fixed[t]
                i, j, *last = map(int, move[1:].split(":"))
                k = last[0] if last else j
                add(f"(not {idle})", rev if move[0] == "R" else f"(not {rev})",
                    f"(= {a} {bv(i)})", f"(= {b} {bv(j)})", f"(= {c} {bv(k)})")
        left, right = {}, {}
        for v in range(1, n + 1):
            x, y = xs[t][v], xs[t + 1][v]
            s, r = signs[t][v], signs[t + 1][v]
            left[v], right[v] = var(f"left_{t}_{v}"), var(f"right_{t}_{v}")
            add(f"(= {left[v]} (and (bvult {a} {x}) (bvule {x} {b})))",
                f"(= {right[v]} (and (bvult {b} {x}) (bvule {x} {c})))")
            reverse_index = f"(bvsub (bvadd (bvadd {a} {b}) {bv(1)}) {x})"
            move_right = f"(bvadd {x} (bvsub {c} {b}))"
            move_left = f"(bvsub {x} (bvsub {b} {a}))"
            trans_index = f"(ite {left[v]} {move_right} (ite {right[v]} {move_left} {x}))"
            new_index = f"(ite {rev} (ite {left[v]} {reverse_index} {x}) {trans_index})"
            add(f"(= {y} (ite {idle} {x} {new_index}))",
                f"(= {r} (xor {s} (and (not {idle}) {rev} {left[v]})))",
                f"(bvule {bv(1)} {y})", f"(bvule {y} {bv(n)})")
        for i, keep in enumerate(retained):
            active = var(f"active_{t}_{i}")
            nontrivial_moves[i].append(active)
            add(f"(= {active} {all_of([f'(not {idle})', any_of(left[v] for v in keep), any_of(itertools.chain([rev], (right[v] for v in keep)))])})")
    for choices in nontrivial_moves:
        add(at_least(choices, known_projection_bound))
    return "\n".join(declarations + constraints)


def apply(p, move):
    a, b, *last = map(int, move[1:].split(":"))
    if move[0] == "R":
        return p[:a] + tuple(-x for x in reversed(p[a:b])) + p[b:]
    c = last[0]
    return p[:a] + p[b:c] + p[a:b] + p[c:]


def solve(lib, start, horizon, milliseconds, projected=0, fixed=()):
    cfg = lib.mk_config()
    for key, value in {"timeout": milliseconds, "model": "true"}.items():
        lib.set_param_value(cfg, key.encode(), str(value).encode())
    context = lib.mk_context(cfg)
    lib.del_config(cfg)
    solver = lib.mk_solver_for_logic(context, lib.mk_string_symbol(context, b"QF_FD"))
    lib.solver_inc_ref(context, solver)
    problem = formula(start, horizon, projected, fixed)
    try:
        lib.solver_from_string(context, solver, problem.encode())
        if lib.get_error_code(context):
            raise RuntimeError("Z3 failed to load the bounded model")
        begin = time.monotonic()
        result = lib.solver_check(context, solver)
        row = {"n": len(start), "horizon": horizon, "projection_bound": projected,
               "timeout_ms": milliseconds, "formula_bytes": len(problem),
               "solver": lib.get_full_version().decode(), "seconds": round(time.monotonic() - begin, 3)}
        if result == 1:
            model = lib.model_to_string(context, lib.solver_get_model(context, solver)).decode()
            assignments = dict(re.findall(r"(\w+) -> (#b[01]+|#x[0-9a-f]+|true|false)", model))
            scenario = []
            for t in range(horizon):
                if assignments[f"idle_{t}"] == "true":
                    continue
                a, b, c = (int(assignments[f"{key}_{t}"][2:],
                               2 if assignments[f"{key}_{t}"].startswith("#b") else 16)
                           for key in "abc")
                scenario.append(f"R{a}:{b}" if assignments[f"rev_{t}"] == "true" else f"T{a}:{b}:{c}")
            target = start
            for move in scenario:
                target = apply(target, move)
            assert target == tuple(range(1, len(start) + 1))
            row.update(status="sat", scenario=scenario)
        elif result == -1:
            row.update(status="unsat")
        else:
            row.update(status="unknown", reason=lib.solver_get_reason_unknown(context, solver).decode())
        return row
    finally:
        lib.solver_dec_ref(context, solver)
        lib.del_context(context)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library")
    parser.add_argument("--milliseconds", type=int, default=60_000)
    parser.add_argument("--projected", type=int, default=0)
    parser.add_argument("--fixed", default="")
    parser.add_argument("--dim", type=int)
    parser.add_argument("horizon", type=int)
    parser.add_argument("permutation", type=int, nargs="*")
    args = parser.parse_args()
    if args.dim:
        assert not args.permutation
        start = tuple(i if i % 3 == 0 else -i for i in range(1, 3 * args.dim))
    else:
        start = tuple(args.permutation)
    assert start and sorted(map(abs, start)) == list(range(1, len(start) + 1))
    assert args.horizon > 0 and 0 <= args.projected <= args.horizon
    fixed = args.fixed.split(";") if args.fixed else []
    assert len(fixed) <= args.horizon
    result = solve(solver_api(args.library), start, args.horizon, args.milliseconds,
                   args.projected, fixed)
    print(json.dumps(result, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
