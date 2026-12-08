#!/usr/bin/env python3
"""
build_ideal.py — Zero-assumption active-set analyzer and symbolic ideal builder
for the Generalized Prince Rupert Problem on the Stiefel manifold V_m(R^n).

Reads candidate JSON from stdin (or --in FILE), checks Theorem A (linear
independence of strictly inactive rows) and active-set Jacobian nullity
(RIGID_VERTEX vs NON_VERTEX_KKT vs DEGENERATE), eliminates linear active L1
row bounds without assuming any matrix symmetries, and outputs a SymPy-ready
JSON ideal to stdout plus optional msolve (.ms) and Mathematica (.m) files.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
import sympy as sp


def load_candidate(data, candidate_idx=0):
    """Extract matrix U (n x m) from either a multi-candidate or single-candidate JSON dict."""
    if "candidates" in data:
        cands = data["candidates"]
        if not isinstance(cands, list) or len(cands) == 0:
            raise ValueError("Input JSON has an empty 'candidates' list.")
        if candidate_idx < 0 or candidate_idx >= len(cands):
            raise ValueError(
                f"candidate-id {candidate_idx} out of range (0..{len(cands) - 1})."
            )
        cand = cands[candidate_idx]
        U = np.asarray(cand["U"], dtype=float)
    elif "U" in data:
        cand = data
        U = np.asarray(data["U"], dtype=float)
    else:
        raise ValueError("Input JSON must contain either 'candidates' or 'U'.")

    if U.ndim != 2:
        raise ValueError(f"Matrix U must be 2D, got shape {U.shape}.")
    n, m = U.shape
    if m < 1 or n < m:
        raise ValueError(f"Invalid dimensions: expected n >= m >= 1, got m={m}, n={n}.")
    if "m" in data and int(data["m"]) != m:
        raise ValueError(f"Dimension mismatch: JSON m={data['m']} vs U.shape={U.shape}.")
    if "n" in data and int(data["n"]) != n:
        raise ValueError(f"Dimension mismatch: JSON n={data['n']} vs U.shape={U.shape}.")
    return U, cand


def check_theorem_a(U, inactive_rows, tol_rank):
    """
    Theorem A: At any local optimizer on V_m(R^n), strictly inactive rows
    must be linearly independent (in particular, no zero row can exist).
    """
    n, m = U.shape
    row_norms = np.sum(np.abs(U), axis=1)
    zero_rows = [int(i) for i in range(n) if row_norms[i] < tol_rank]
    if zero_rows:
        return {
            "passed": False,
            "zero_rows": zero_rows,
            "num_inactive": len(inactive_rows),
            "inactive_rank": 0,
            "inactive_min_sv": 0.0,
            "reason": f"Zero row(s) detected at indices {zero_rows} (violates Theorem A).",
        }

    if len(inactive_rows) == 0:
        return {
            "passed": True,
            "zero_rows": [],
            "num_inactive": 0,
            "inactive_rank": 0,
            "inactive_min_sv": None,
            "reason": "All rows active.",
        }

    U_J = U[inactive_rows, :]
    sv = np.linalg.svd(U_J, compute_uv=False)
    rank_J = int(np.sum(sv > tol_rank))
    min_sv = float(sv[-1]) if len(sv) > 0 else 0.0
    passed = (len(inactive_rows) <= m) and (rank_J == len(inactive_rows))
    reason = (
        "Inactive rows are linearly independent."
        if passed
        else (
            f"{len(inactive_rows)} strictly inactive rows have rank {rank_J} "
            f"(min sv={min_sv:.3e}); ker(U_J^T) != 0 violates Theorem A."
        )
    )
    return {
        "passed": passed,
        "zero_rows": [],
        "num_inactive": len(inactive_rows),
        "inactive_rank": rank_J,
        "inactive_min_sv": min_sv,
        "reason": reason,
    }


def build_primal_symbolic(U, active_rows, inactive_rows, sign_matrix):
    """
    Construct zero-assumption primal symbolic matrix U_sym and Stiefel ideal
    after exact linear elimination of all active-row L1 bounds.

    Convention:
      - Each nonzero entry u_{ij} is represented as sigma_{ij} * x_{i,j} where
        x_{i,j} > 0 is the entry magnitude.
      - Pure active row (1 nonzero at col j): x_{i,j} = M directly.
      - Mixed active row (k >= 2 nonzeros): eliminate the largest-magnitude
        nonzero entry j* via x_{i,j*} = M - sum_{j != j*} x_{i,j}.
      - Inactive row: all nonzero entries remain independent positive variables.
    """
    n, m = U.shape
    M_sym = sp.Symbol("M")

    free_syms = []
    initial_vals = {}
    linear_subs = {}
    U_sym = sp.zeros(n, m)

    active_set = set(active_rows)

    for i in range(n):
        nz_cols = [j for j in range(m) if sign_matrix[i, j] != 0]
        if len(nz_cols) == 0:
            continue

        if i in active_set:
            if len(nz_cols) == 1:
                j0 = nz_cols[0]
                s0 = int(sign_matrix[i, j0])
                U_sym[i, j0] = s0 * M_sym
                linear_subs[f"x_{i}_{j0}"] = "M"
            else:
                j_elim = max(nz_cols, key=lambda j: abs(U[i, j]))
                kept_syms = []
                for j in nz_cols:
                    if j == j_elim:
                        continue
                    sym = sp.Symbol(f"x_{i}_{j}")
                    free_syms.append(sym)
                    initial_vals[sym.name] = float(abs(U[i, j]))
                    U_sym[i, j] = int(sign_matrix[i, j]) * sym
                    kept_syms.append(sym)
                elim_expr = M_sym - sum(kept_syms)
                linear_subs[f"x_{i}_{j_elim}"] = str(elim_expr)
                U_sym[i, j_elim] = int(sign_matrix[i, j_elim]) * elim_expr
        else:
            for j in nz_cols:
                sym = sp.Symbol(f"x_{i}_{j}")
                free_syms.append(sym)
                initial_vals[sym.name] = float(abs(U[i, j]))
                U_sym[i, j] = int(sign_matrix[i, j]) * sym

    # Target variable M is placed LAST (standard for lex Groebner & msolve)
    primal_vars = free_syms + [M_sym]
    M_float = float(np.max(np.sum(np.abs(U), axis=1)))
    initial_vals["M"] = M_float

    G = U_sym.T * U_sym - sp.eye(m)
    primal_polys = []
    stiefel_dropped = []
    for p in range(m):
        for q in range(p, m):
            expr = sp.expand(G[p, q])
            if expr == 0:
                stiefel_dropped.append([p, q])
            else:
                primal_polys.append(expr)

    return U_sym, primal_vars, primal_polys, initial_vals, linear_subs, stiefel_dropped


def analyze_jacobian(polys, variables, initial_vals, tol_rank):
    """Evaluate exact symbolic Jacobian numerically at initial_vals and compute SVD/nullity."""
    if len(polys) == 0:
        return {
            "num_vars": len(variables),
            "num_eqs": 0,
            "rank": 0,
            "nullity": len(variables),
            "min_sv": 0.0,
            "max_sv": 0.0,
            "singular_values": [],
            "max_poly_residual": 0.0,
        }

    f_func = sp.lambdify(variables, polys, "numpy")
    J_sym = sp.Matrix(polys).jacobian(variables)
    J_func = sp.lambdify(variables, J_sym, "numpy")

    x0 = [float(initial_vals[v.name]) for v in variables]
    f_val = np.asarray(f_func(*x0), dtype=float).ravel()
    J_val = np.asarray(J_func(*x0), dtype=float)
    sv = np.linalg.svd(J_val, compute_uv=False)

    max_sv = float(sv[0]) if len(sv) > 0 else 0.0
    eff_tol = max(tol_rank, tol_rank * max_sv)
    rank = int(np.sum(sv > eff_tol))
    nullity = len(variables) - rank
    min_sv = float(sv[-1]) if len(sv) > 0 else 0.0

    return {
        "num_vars": len(variables),
        "num_eqs": len(polys),
        "rank": rank,
        "nullity": nullity,
        "min_sv": min_sv,
        "max_sv": max_sv,
        "singular_values": [float(s) for s in sv],
        "max_poly_residual": float(np.max(np.abs(f_val))) if len(f_val) else 0.0,
    }


def classify_regime(jac_info, tol_degen):
    """
    Classify active-set system using Jacobian nullity:
      - RIGID_VERTEX: nullity == 0 (locally isolated 0-dimensional primal point).
      - NON_VERTEX_KKT: nullity > 0 (continuous tangent degrees of freedom remain).
      - DEGENERATE: borderline singular value near tolerance on a square/overdet system.
    """
    n_vars = jac_info["num_vars"]
    n_eqs = jac_info["num_eqs"]
    nullity = jac_info["nullity"]
    min_sv = jac_info["min_sv"]

    if nullity == 0:
        if min_sv < tol_degen:
            return "DEGENERATE"
        return "RIGID_VERTEX"

    if n_eqs >= n_vars and jac_info["singular_values"]:
        svs = jac_info["singular_values"]
        if len(svs) >= n_vars and svs[n_vars - 1] > tol_degen * 1e-3:
            return "DEGENERATE"

    return "NON_VERTEX_KKT"


def estimate_lambda_init(U, inactive_rows, sign_matrix):
    """Solve Theorem 1 LP for Lambda = M * Gamma to populate initial guesses for L_p_q."""
    n, m = U.shape
    triu_pairs = [(p, q) for p in range(m) for q in range(p, m)]
    n_lam = len(triu_pairs)
    n_vars = n_lam + n

    def ul_row_vec(i, j):
        v = np.zeros(n_vars)
        for k, (p, q) in enumerate(triu_pairs):
            if p == q:
                if p == j:
                    v[k] += U[i, p]
            else:
                if q == j:
                    v[k] += U[i, p]
                if p == j:
                    v[k] += U[i, q]
        return v

    A_eq, b_eq, A_ub, b_ub = [], [], [], []
    inactive_set = set(inactive_rows)
    for i in range(n):
        if i in inactive_set:
            v = np.zeros(n_vars)
            v[n_lam + i] = 1.0
            A_eq.append(v)
            b_eq.append(0.0)
        for j in range(m):
            v = ul_row_vec(i, j)
            if sign_matrix[i, j] != 0:
                v[n_lam + i] = -float(sign_matrix[i, j])
                A_eq.append(v)
                b_eq.append(0.0)
            else:
                v1 = v.copy()
                v1[n_lam + i] = -1.0
                v2 = -v.copy()
                v2[n_lam + i] = -1.0
                A_ub.append(v1)
                b_ub.append(0.0)
                A_ub.append(v2)
                b_ub.append(0.0)

    v_sum = np.zeros(n_vars)
    v_sum[n_lam:] = 1.0
    A_eq.append(v_sum)
    b_eq.append(1.0)

    res = linprog(
        np.zeros(n_vars),
        A_ub=A_ub if A_ub else None,
        b_ub=b_ub if b_ub else None,
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=[(None, None)] * n_lam + [(0.0, None)] * n,
        method="highs",
    )
    if not res.success:
        return None

    est = {}
    for k, (p, q) in enumerate(triu_pairs):
        if not (p == m - 1 and q == m - 1):
            est[f"L_{p}_{q}"] = float(res.x[k])
    return est


def append_kkt_equations(
    U, U_sym, primal_vars, primal_polys, active_rows, inactive_rows, sign_matrix, linear_subs, init_vals
):
    """
    Construct the coupled primal-dual Theorem 1 polynomial ideal (without assuming
    any symmetries) when continuous tangent directions remain (NON_VERTEX_KKT).

    Exact elimination of all row multipliers mu_i and L_{m-1, m-1}:
      - Lambda in S^m is the symmetric Stiefel multiplier (Lambda = M * Gamma).
      - Eliminating mu_i via the first nonzero entry j0 of each active row i:
            mu_i = sigma_{i, j0} * (U * Lambda)_{i, j0}.
      - Intra-row stationarity (for every other nonzero j != j0 in active row i):
            sigma_{i, j} * (U * Lambda)_{i, j} - sigma_{i, j0} * (U * Lambda)_{i, j0} = 0.
      - Kernel Lock (for every inactive row i in J and every col j):
            (U * Lambda)_{i, j} = 0.
      - Trace identity tr(Lambda) = M eliminates L_{m-1, m-1} linearly:
            L_{m-1, m-1} = M - sum_{k=0}^{m-2} L_{k, k}.
      - Normalization sum_{i in I} mu_i - 1 = 0 is retained explicitly as a
        quadratic equation to exclude the trivial Lambda = 0 component.
    """
    n, m = U_sym.shape
    M_sym = primal_vars[-1]
    assert M_sym.name == "M"

    lam_syms = []
    Lam = sp.zeros(m, m)
    diag_kept = []

    for p in range(m):
        for q in range(p, m):
            if p == m - 1 and q == m - 1:
                continue
            sym = sp.Symbol(f"L_{p}_{q}")
            lam_syms.append(sym)
            Lam[p, q] = sym
            Lam[q, p] = sym
            if p == q:
                diag_kept.append(sym)

    L_last_expr = M_sym - sum(diag_kept)
    Lam[m - 1, m - 1] = L_last_expr
    kkt_linear_subs = dict(linear_subs)
    kkt_linear_subs[f"L_{m - 1}_{m - 1}"] = str(L_last_expr)

    UL = U_sym * Lam
    kkt_polys = list(primal_polys)
    mu_exprs = []

    for i in active_rows:
        nz_cols = [j for j in range(m) if sign_matrix[i, j] != 0]
        j0 = nz_cols[0]
        s0 = int(sign_matrix[i, j0])
        mu_i = sp.expand(s0 * UL[i, j0])
        mu_exprs.append(mu_i)
        kkt_linear_subs[f"mu_{i}"] = str(mu_i)
        for j in nz_cols[1:]:
            sj = int(sign_matrix[i, j])
            eq = sp.expand(sj * UL[i, j] - mu_i)
            if eq != 0:
                kkt_polys.append(eq)

    for i in inactive_rows:
        for j in range(m):
            eq = sp.expand(UL[i, j])
            if eq != 0:
                kkt_polys.append(eq)

    norm_eq = sp.expand(sum(mu_exprs) - 1)
    if norm_eq != 0:
        kkt_polys.append(norm_eq)

    # Keep M LAST as the elimination variable
    all_vars = primal_vars[:-1] + lam_syms + [M_sym]

    kkt_init_vals = dict(init_vals)
    lam_est = estimate_lambda_init(U, inactive_rows, sign_matrix)
    if lam_est is not None:
        kkt_init_vals.update(lam_est)
    else:
        for sym in lam_syms:
            kkt_init_vals[sym.name] = 0.0

    return all_vars, kkt_polys, kkt_linear_subs, kkt_init_vals, (lam_est is not None)


def clear_denominators_and_primitive(polys, variables):
    """Ensure every polynomial is expanded with primitive integer coefficients over Z."""
    cleaned = []
    seen = set()
    for expr in polys:
        p_int = sp.Poly(sp.expand(sp.cancel(expr)), *variables, domain=sp.QQ)
        if p_int.is_zero:
            continue
        _, p_z = p_int.clear_denoms(convert=True)
        _, p_prim = p_z.primitive()
        if p_prim.LC() < 0:
            p_prim = -p_prim
        e_clean = sp.expand(p_prim.as_expr())
        key = str(e_clean)
        if key not in seen:
            seen.add(key)
            cleaned.append(e_clean)
    return cleaned


def to_msolve_text(variables, polys):
    """Format ideal in standard msolve input syntax (characteristic 0, M last)."""
    var_line = ", ".join(v.name for v in variables)
    poly_lines = [str(p).replace("**", "^") for p in polys]
    body = ",\n".join(poly_lines)
    return f"{var_line}\n0\n{body}\n"


def _mma_var_name(name):
    """Collision-free Wolfram Language symbol name (no underscores)."""
    parts = name.split("_")
    if len(parts) == 3 and parts[0] in ("x", "L"):
        return f"{parts[0]}{parts[1]}c{parts[2]}"
    return name.replace("_", "")


def to_mathematica_text(variables, polys, m, n, regime):
    """Format ideal as a self-contained Wolfram Language (.m) snippet."""
    rename_map = {v: sp.Symbol(_mma_var_name(v.name)) for v in variables}
    var_list = "{" + ", ".join(rename_map[v].name for v in variables) + "}"
    elim_vars = "{" + ", ".join(rename_map[v].name for v in variables[:-1]) + "}"
    poly_strs = [str(p.subs(rename_map)).replace("**", "^") for p in polys]
    poly_list = "{\n  " + ",\n  ".join(poly_strs) + "\n}"
    return (
        f"(* Generalized Prince Rupert ideal: m={m}, n={n}, regime={regime} *)\n"
        f"(* Zero-assumption build: no matrix symmetries imposed *)\n"
        f"vars = {var_list};\n"
        f"elimVars = {elim_vars};\n"
        f"polys = {poly_list};\n"
        f"gb = GroebnerBasis[polys, {{M}}, elimVars, MonomialOrder -> EliminationOrder];\n"
        f"Print[Factor[gb]];\n"
    )


def main():
    parser = argparse.ArgumentParser(
        description="Build zero-assumption polynomial ideal from a candidate Stiefel matrix U."
    )
    parser.add_argument(
        "--in", dest="infile", default="-",
        help="Input candidate JSON file (default: stdin '-').",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output ideal JSON file (default: stdout '-').",
    )
    parser.add_argument(
        "--candidate-id", type=int, default=0,
        help="Index into 'candidates' list if input contains multiple candidates (default: 0).",
    )
    parser.add_argument(
        "--tol-zero", type=float, default=1e-8,
        help="Threshold |u_ij| < tol_zero to classify an entry as exact zero (default: 1e-8).",
    )
    parser.add_argument(
        "--tol-active", type=float, default=1e-8,
        help="Threshold M - ||u_i||_1 <= tol_active to classify a row as active (default: 1e-8).",
    )
    parser.add_argument(
        "--tol-rank", type=float, default=1e-9,
        help="Singular-value threshold for Theorem A and Jacobian rank (default: 1e-9).",
    )
    parser.add_argument(
        "--tol-degen", type=float, default=1e-7,
        help="Minimum singular value below which a vertex Jacobian is flagged DEGENERATE (default: 1e-7).",
    )
    parser.add_argument(
        "--force-kkt", action="store_true",
        help="Force building the coupled primal-dual Theorem 1 ideal even for a RIGID_VERTEX.",
    )
    parser.add_argument(
        "--allow-theorem-a-fail", action="store_true",
        help="Do not exit nonzero when Theorem A fails (still tags status=REJECTED_NONOPTIMAL).",
    )
    parser.add_argument(
        "--msolve", dest="msolve_path", default=None,
        help="Optional path to export msolve (.ms) input file.",
    )
    parser.add_argument(
        "--mathematica", dest="mma_path", default=None,
        help="Optional path to export Mathematica (.m) input file.",
    )
    args = parser.parse_args()

    if args.infile == "-":
        raw = sys.stdin.read()
    else:
        raw = Path(args.infile).read_text(encoding="utf-8")
    data = json.loads(raw)

    U, cand = load_candidate(data, args.candidate_id)
    n, m = U.shape

    ortho_res = float(np.max(np.abs(U.T @ U - np.eye(m))))
    U_str_raw = cand.get("U_str") if isinstance(cand, dict) else None
    U_mp = None
    M_mp = None

    if U_str_raw is not None and len(U_str_raw) == n and len(U_str_raw[0]) == m:
        import mpmath as _mp
        with _mp.workdps(150):
            U_mp = [[_mp.mpf(str(v)) for v in row] for row in U_str_raw]
            row_sums_mp = [sum(abs(v) for v in row) for row in U_mp]
            M_mp = max(row_sums_mp)
            M_float = float(M_mp)
            lam_float = float(_mp.mpf(1) / (M_mp * M_mp))
            tol_act_mp = _mp.mpf(repr(float(args.tol_active)))
            tol_zero_mp = _mp.mpf(repr(float(args.tol_zero)))
            active_rows = [int(i) for i in range(n) if M_mp - row_sums_mp[i] <= tol_act_mp]
            inactive_rows = [int(i) for i in range(n) if M_mp - row_sums_mp[i] > tol_act_mp]
            sign_matrix = np.zeros((n, m), dtype=int)
            zero_entries = []
            for i in range(n):
                for j in range(m):
                    if abs(U_mp[i][j]) < tol_zero_mp:
                        sign_matrix[i, j] = 0
                        zero_entries.append([i, j])
                    else:
                        sign_matrix[i, j] = 1 if U_mp[i][j] > 0 else -1
    else:
        row_sums = np.sum(np.abs(U), axis=1)
        M_float = float(np.max(row_sums))
        lam_float = 1.0 / (M_float ** 2)

        active_rows = [int(i) for i in range(n) if M_float - row_sums[i] <= args.tol_active]
        inactive_rows = [int(i) for i in range(n) if M_float - row_sums[i] > args.tol_active]

        sign_matrix = np.zeros((n, m), dtype=int)
        zero_entries = []
        for i in range(n):
            for j in range(m):
                if abs(U[i, j]) < args.tol_zero:
                    sign_matrix[i, j] = 0
                    zero_entries.append([i, j])
                else:
                    sign_matrix[i, j] = 1 if U[i, j] > 0 else -1

    # Step 1: Theorem A check
    thm_a = check_theorem_a(U, inactive_rows, args.tol_rank)
    if not thm_a["passed"]:
        print(f"[build_ideal] REJECTED by Theorem A: {thm_a['reason']}", file=sys.stderr, flush=True)
        out = {
            "m": m,
            "n": n,
            "status": "REJECTED_NONOPTIMAL",
            "assumptions": {"symmetry_reduced": False, "imposed_equalities": []},
            "M_float": M_float,
            "lambda_float": lam_float,
            "ortho_residual": ortho_res,
            "active_rows": active_rows,
            "inactive_rows": inactive_rows,
            "zero_entries": zero_entries,
            "sign_matrix": sign_matrix.tolist(),
            "theorem_A": thm_a,
            "regime": None,
        }
        out_str = json.dumps(out, indent=2) + "\n"
        if args.outfile == "-":
            sys.stdout.write(out_str)
        else:
            Path(args.outfile).write_text(out_str, encoding="utf-8")
        sys.exit(0 if args.allow_theorem_a_fail else 2)

    # Step 2: Zero-assumption primal active-set system & Jacobian nullity
    U_sym, primal_vars, primal_polys, init_vals, linear_subs, dropped = build_primal_symbolic(
        U, active_rows, inactive_rows, sign_matrix
    )
    if U_mp is not None:
        import mpmath as _mp
        with _mp.workdps(150):
            for vname in list(init_vals.keys()):
                if vname == "M":
                    init_vals["M"] = _mp.nstr(M_mp, 130)
                elif vname.startswith("x_"):
                    parts = vname.split("_")
                    if len(parts) == 3:
                        ii, jj = int(parts[1]), int(parts[2])
                        init_vals[vname] = _mp.nstr(abs(U_mp[ii][jj]), 130)
    jac_info = analyze_jacobian(primal_polys, primal_vars, init_vals, args.tol_rank)
    regime = classify_regime(jac_info, args.tol_degen)

    print(
        f"[build_ideal] (m={m}, n={n}) M={M_float:.10f} lam={lam_float:.10f} | "
        f"active={len(active_rows)}/{n}, zeros={len(zero_entries)}, "
        f"primal vars={jac_info['num_vars']}, eqs={jac_info['num_eqs']}, "
        f"rank={jac_info['rank']}, nullity={jac_info['nullity']}, "
        f"min_sv={jac_info['min_sv']:.3e} -> {regime}",
        file=sys.stderr,
        flush=True,
    )

    # Step 3: Select primal-only (RIGID_VERTEX) vs coupled primal-dual (NON_VERTEX_KKT)
    use_kkt = (regime == "NON_VERTEX_KKT") or args.force_kkt
    kkt_jac_info = None
    if use_kkt:
        init_vals_f = {k: float(v) for k, v in init_vals.items()}
        ideal_vars, ideal_polys, final_subs, final_init_vals, lp_ok = append_kkt_equations(
            U, U_sym, primal_vars, primal_polys, active_rows, inactive_rows,
            sign_matrix, linear_subs, init_vals_f
        )
        ideal_type = "PRIMAL_DUAL_KKT"
        if lp_ok:
            kkt_jac_info = analyze_jacobian(ideal_polys, ideal_vars, final_init_vals, args.tol_rank)
            print(
                f"[build_ideal] Built coupled Theorem 1 primal-dual ideal: "
                f"{len(ideal_vars)} vars, {len(ideal_polys)} eqs, "
                f"kkt_rank={kkt_jac_info['rank']}, kkt_nullity={kkt_jac_info['nullity']}, "
                f"kkt_res={kkt_jac_info['max_poly_residual']:.3e}.",
                file=sys.stderr,
                flush=True,
            )
        else:
            print(
                f"[build_ideal] Built coupled Theorem 1 primal-dual ideal ({len(ideal_vars)} vars, "
                f"{len(ideal_polys)} eqs); WARNING: Theorem 1 LP did not find a feasible Lambda.",
                file=sys.stderr,
                flush=True,
            )
    else:
        ideal_vars = primal_vars
        ideal_polys = primal_polys
        final_subs = linear_subs
        final_init_vals = init_vals
        ideal_type = "PRIMAL_VERTEX"

    ideal_polys = clear_denominators_and_primitive(ideal_polys, ideal_vars)

    exported = {}
    if args.msolve_path:
        ms_text = to_msolve_text(ideal_vars, ideal_polys)
        Path(args.msolve_path).write_text(ms_text, encoding="utf-8")
        exported["msolve"] = args.msolve_path
        print(f"[build_ideal] Exported msolve ideal -> {args.msolve_path}", file=sys.stderr, flush=True)

    if args.mma_path:
        mma_text = to_mathematica_text(ideal_vars, ideal_polys, m, n, regime)
        Path(args.mma_path).write_text(mma_text, encoding="utf-8")
        exported["mathematica"] = args.mma_path
        print(f"[build_ideal] Exported Mathematica ideal -> {args.mma_path}", file=sys.stderr, flush=True)

    out = {
        "m": m,
        "n": n,
        "status": "NUMERICAL_ONLY",
        "assumptions": {
            "symmetry_reduced": False,
            "imposed_equalities": [],
        },
        "tolerances": {
            "tol_zero": args.tol_zero,
            "tol_active": args.tol_active,
            "tol_rank": args.tol_rank,
            "tol_degen": args.tol_degen,
        },
        "M_float": M_float,
        "lambda_float": lam_float,
        "ortho_residual": ortho_res,
        "active_rows": active_rows,
        "inactive_rows": inactive_rows,
        "zero_entries": zero_entries,
        "sign_matrix": sign_matrix.tolist(),
        "theorem_A": thm_a,
        "geometry": {
            "dim_stiefel": n * m - m * (m + 1) // 2,
            "num_active_rows": len(active_rows),
            "num_zeros": len(zero_entries),
            "stiefel_identically_zero_pairs": dropped,
            "primal_jacobian": jac_info,
            "kkt_jacobian": kkt_jac_info,
            "regime": regime,
        },
        "ideal": {
            "type": ideal_type,
            "variables": [v.name for v in ideal_vars],
            "target_variable": "M",
            "linear_substitutions": final_subs,
            "matrix_symbolic": [[str(U_sym[i, j]) for j in range(m)] for i in range(n)],
            "polynomials": [str(p) for p in ideal_polys],
            "initial_values": final_init_vals,
        },
        "exported_files": exported,
    }

    out_str = json.dumps(out, indent=2) + "\n"
    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()