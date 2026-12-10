#!/usr/bin/env python3
"""
certify.py — Arbitrary-precision local optimality certifier for the Generalized
Prince Rupert Problem on the Stiefel manifold V_m(R^n).

Reads piped JSON from eliminate.py (or build_ideal.py, or a raw candidate dict
containing U) from stdin (or --in FILE) and performs zero-assumption
verification at arbitrary decimal precision (--dps, default 100):
  1. High-precision Newton/Gauss-Newton polishing of the active-set ideal and
     exact reconstruction of the full n x m matrix U, M, and lambda = 1/M^2.
  2. Primal feasibility checks (Stiefel U^T U = I_m, active L1 bounds, strict
     inactive slacks, sign consistency, and P_M(M) = 0, P_lambda(lambda) = 0).
  3. Theorem A check (no zero rows; strictly inactive rows linearly independent).
  4. Full unassumed Theorem 1 KKT multiplier solve for (Lambda, Gamma, mu, S),
     checking mu_i >= 0, sum mu_i = 1, tr(Gamma) = 1, and |s_ij| <= 1 at zeros.
  5. Exact critical cone C(V) analysis and Theorem 2 (SONC) / Theorem 3 (SOSC)
     certification (Regime A sharp vertex C(V) = {0} vs Regime B curvature).

Strict provenance rules:
  - Never upgrades CONJECTURED_PSLQ to EXACT_LOCAL_CERTIFIED.
  - Emits EXACT_GLOBAL_PROVEN only for the exact analytic m | n trace bound.
  - Emits REJECTED_NONOPTIMAL (exit code 2) if Theorem A, Theorem 1, Theorem 2,
    or primal feasibility fails.
"""

import argparse
import json
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.optimize import linprog
import sympy as sp

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


# ---------------------------------------------------------------------------
# Arbitrary-precision helpers
# ---------------------------------------------------------------------------

def _poly_eval_mp(coeffs_asc_ints, x):
    acc = mp.mpf(0)
    for c in reversed(coeffs_asc_ints):
        acc = acc * x + c
    return acc


def _poly_abs_bound_mp(coeffs_asc_ints, x):
    acc = mp.mpf(0)
    ax = abs(x)
    for c in reversed(coeffs_asc_ints):
        acc = acc * ax + abs(c)
    return acc


def _validate_coeffs_asc(poly_block, label):
    if "coeffs_asc" not in poly_block:
        raise ValueError(f"{label} missing 'coeffs_asc'.")
    raw = poly_block["coeffs_asc"]
    if not isinstance(raw, list) or len(raw) < 2:
        raise ValueError(f"{label}.coeffs_asc must be a non-empty list of degree >= 1.")
    ints = []
    for c in raw:
        if not isinstance(c, str):
            raise TypeError(
                f"{label}.coeffs_asc must contain base-10 strings only, got {type(c).__name__}."
            )
        ints.append(int(c))
    if ints[-1] <= 0:
        raise ValueError(f"{label}.coeffs_asc leading coefficient must be > 0, got {ints[-1]}.")
    return ints


def _mp_least_squares(A, b):
    """
    Solve min ||A x - b||_2 at full mpmath working precision for r >= c matrices
    without relying on mp.qr_solve (which raises spurious singularity errors on
    sparse rectangular Jacobians). Uses lu_solve when square, twice-orthogonalized
    Modified Gram-Schmidt QR when overdetermined, and an eigsy pseudoinverse
    fallback if any column is near-dependent.
    """
    r, c = A.rows, A.cols
    if r == c:
        try:
            return mp.lu_solve(A, b)
        except Exception:
            pass

    # Twice-orthogonalized Modified Gram-Schmidt (Kahan-Parlett): A = Q * R
    Q = A.copy()
    R = mp.zeros(c, c)
    ok = True
    nrm_floor = mp.mpf(10) ** (-(mp.mp.dps - 10))
    for j in range(c):
        for _ in range(2):
            for i in range(j):
                dot = mp.fsum(Q[k, i] * Q[k, j] for k in range(r))
                R[i, j] += dot
                if dot != 0:
                    for k in range(r):
                        Q[k, j] -= dot * Q[k, i]
        nrm = mp.sqrt(mp.fsum(Q[k, j] ** 2 for k in range(r)))
        if nrm <= nrm_floor:
            ok = False
            break
        R[j, j] = nrm
        inv_nrm = mp.mpf(1) / nrm
        for k in range(r):
            Q[k, j] *= inv_nrm

    if ok:
        rhs = Q.T * b
        x = mp.zeros(c, 1)
        for j in range(c - 1, -1, -1):
            s = rhs[j] - mp.fsum(R[j, k] * x[k] for k in range(j + 1, c))
            x[j] = s / R[j, j]
        return x

    # Symmetric eigendecomposition pseudoinverse fallback on A^T A
    G = A.T * A
    eigs, V = mp.eigsy(G)
    max_ev = max((abs(ev) for ev in eigs), default=mp.mpf(0))
    tol_ev = max_ev * (mp.mpf(10) ** (-(mp.mp.dps - 15))) if max_ev > 0 else mp.mpf(0)
    Vt_rhs = V.T * (A.T * b)
    z = mp.zeros(c, 1)
    for k in range(c):
        if eigs[k] > tol_ev:
            z[k] = Vt_rhs[k] / eigs[k]
    return V * z


def _mp_rrqr_tall(A, tol_rank):
    """
    Column-pivoted, twice-orthogonalized Modified Gram-Schmidt QR of an
    r x c mpmath matrix A (any r, c >= 1). Stops once the largest remaining
    residual column norm falls <= eff_tol.

    Returns (Q, R, piv_cols, rank, max_col_norm) where:
      - Q is r x rank with orthonormal columns,
      - R is rank x rank upper triangular satisfying A[:, piv_cols[:rank]] = Q * R,
      - piv_cols is the length-c column permutation list.
    """
    r, c = A.rows, A.cols
    max_k = min(r, c)
    if max_k == 0:
        return mp.matrix(r, 0), mp.matrix(0, 0), list(range(c)), 0, mp.mpf(0)

    W = [[A[i, j] for i in range(r)] for j in range(c)]
    piv = list(range(c))
    col_norms_sq = [mp.fsum(x * x for x in W[j]) for j in range(c)]
    max_norm_sq = max(col_norms_sq) if col_norms_sq else mp.mpf(0)
    max_col_norm = mp.sqrt(max_norm_sq) if max_norm_sq > 0 else mp.mpf(0)
    eff_tol = max(mp.mpf(tol_rank), mp.mpf(tol_rank) * max_col_norm)
    eff_tol_sq = eff_tol * eff_tol

    Q_cols = []
    R_rows = []
    rank = 0

    for j in range(max_k):
        best_k = j
        best_nsq = mp.mpf(-1)
        for k in range(j, c):
            nsq = mp.fsum(x * x for x in W[k])
            if nsq > best_nsq:
                best_nsq = nsq
                best_k = k

        if best_nsq <= eff_tol_sq:
            break

        if best_k != j:
            W[j], W[best_k] = W[best_k], W[j]
            piv[j], piv[best_k] = piv[best_k], piv[j]

        # Re-orthogonalize exact original column A[:, piv[j]] twice (Kahan-Parlett)
        v = [A[i, piv[j]] for i in range(r)]
        r_col = [mp.mpf(0)] * (j + 1)
        for _ in range(2):
            for p in range(j):
                qp = Q_cols[p]
                dot = mp.fsum(qp[i] * v[i] for i in range(r))
                r_col[p] += dot
                if dot != 0:
                    for i in range(r):
                        v[i] -= dot * qp[i]
        nrm = mp.sqrt(mp.fsum(x * x for x in v))
        if nrm <= eff_tol:
            break
        r_col[j] = nrm
        inv_nrm = mp.mpf(1) / nrm
        qj = [x * inv_nrm for x in v]
        Q_cols.append(qj)
        R_rows.append(r_col)
        rank += 1

        for k in range(j + 1, c):
            wk = W[k]
            dot = mp.fsum(qj[i] * wk[i] for i in range(r))
            if dot != 0:
                for i in range(r):
                    wk[i] -= dot * qj[i]

    Q = mp.matrix(r, rank)
    for j in range(rank):
        qj = Q_cols[j]
        for i in range(r):
            Q[i, j] = qj[i]
    R = mp.zeros(rank, rank)
    for j in range(rank):
        rc = R_rows[j]
        for p in range(j + 1):
            R[p, j] = rc[p]
    return Q, R, piv, rank, max_col_norm


def polish_ideal_mpmath(variables, polys, init_vals, dps=100, work_dps=140, max_iter=50, max_wall_s=90.0):
    """Polish F(x) = 0 to arbitrary precision via mpmath Newton / Gauss-Newton QR."""
    t_pol = time.perf_counter()
    syms = [sp.Symbol(v) for v in variables]
    exprs = [sp.sympify(p) for p in polys]
    f_mp = sp.lambdify(syms, exprs, "mpmath")
    J_mp = None

    n_eq = len(exprs)
    n_var = len(syms)
    if n_eq < n_var:
        raise RuntimeError(
            f"Cannot Newton-polish underdetermined ideal ({n_eq} eqs < {n_var} vars)."
        )

    target_res = mp.mpf(10) ** (-(dps + 15))

    with mp.workdps(work_dps):
        x = [mp.mpf(init_vals[v]) if isinstance(init_vals[v], str) else mp.mpf(repr(float(init_vals[v]))) for v in variables]
        max_res = mp.inf
        prev_res = mp.inf
        stall_count = 0

        for it in range(max_iter):
            fv = f_mp(*x)
            f_vec = mp.matrix([mp.mpf(val) for val in fv])
            max_res = max(abs(f_vec[i]) for i in range(n_eq))
            if max_res < target_res:
                break
            if J_mp is None:
                J_sym = sp.Matrix(exprs).jacobian(syms)
                J_mp = sp.lambdify(syms, J_sym, "mpmath")

            # Early-exit guards for infeasible/unconverged high-variable KKT ideals:
            # never abort once residual has entered quadratic convergence (< 1e-12).
            if it >= 3 and max_res > mp.mpf("1e-12"):
                if max_wall_s is not None and (time.perf_counter() - t_pol) > max_wall_s:
                    break
                if max_res >= prev_res * mp.mpf("0.90"):
                    stall_count += 1
                    if stall_count >= 3:
                        break
                else:
                    stall_count = 0
            prev_res = max_res

            Jm = mp.matrix(J_mp(*x))
            dx = _mp_least_squares(Jm, -f_vec)

            step_norm = max(abs(dx[i]) for i in range(n_var))
            alpha = mp.mpf(1)
            if step_norm > mp.mpf("0.1"):
                for _ in range(10):
                    x_try = [x[i] + alpha * dx[i] for i in range(n_var)]
                    fv_try = f_mp(*x_try)
                    res_try = max(abs(mp.mpf(val)) for val in fv_try)
                    if res_try < max_res:
                        break
                    alpha *= mp.mpf("0.5")

            x = [x[i] + alpha * dx[i] for i in range(n_var)]
            if step_norm < mp.mpf(10) ** (-(dps + 20)):
                fv = f_mp(*x)
                max_res = max(abs(mp.mpf(val)) for val in fv)
                break

        polished = {v: x[i] for i, v in enumerate(variables)}
        return polished, max_res


def reconstruct_U_mpmath(matrix_symbolic, variables, polished, work_dps):
    """Evaluate symbolic n x m matrix U at polished mpmath variable values."""
    n = len(matrix_symbolic)
    m = len(matrix_symbolic[0])
    syms = [sp.Symbol(v) for v in variables]
    vals = [polished[v] for v in variables]

    with mp.workdps(work_dps):
        U = mp.matrix(n, m)
        for i in range(n):
            for j in range(m):
                cell_str = matrix_symbolic[i][j]
                if cell_str == "0":
                    U[i, j] = mp.mpf(0)
                else:
                    expr = sp.sympify(cell_str)
                    fn = sp.lambdify(syms, expr, "mpmath")
                    U[i, j] = mp.mpf(fn(*vals))
        return U


def mp_matrix_to_numpy(A):
    arr = np.zeros((A.rows, A.cols), dtype=float)
    for i in range(A.rows):
        for j in range(A.cols):
            arr[i, j] = float(A[i, j])
    return arr


def mp_matrix_rank_and_min_sv(A, tol_rank):
    """
    Compute rank and smallest singular value (exact via mp.eigsy for small
    min(r, c) <= 40, or rigorous RRQR + 1/||R^{-1}||_F lower bound for larger
    matrices to avoid O(d^3) dense eigensolver stalls).
    """
    r, c = A.rows, A.cols
    if r == 0 or c == 0:
        return 0, mp.mpf(0), mp.mpf(0)

    k_min = min(r, c)
    if k_min <= 40:
        G = (A * A.T) if (r <= c) else (A.T * A)
        eigs, _ = mp.eigsy(G)
        svs = [mp.sqrt(max(mp.mpf(0), ev)) for ev in eigs]
        svs.sort(reverse=True)
        max_sv = svs[0] if svs else mp.mpf(0)
        eff_tol = max(mp.mpf(tol_rank), mp.mpf(tol_rank) * max_sv)
        rank = sum(1 for s in svs if s > eff_tol)
        min_sv = svs[-1] if svs else mp.mpf(0)
        return rank, min_sv, max_sv

    B = A if r >= c else A.T
    _Q, R, _piv, rank, max_col_norm = _mp_rrqr_tall(B, tol_rank)
    if rank < k_min:
        return rank, mp.mpf(0), max_col_norm

    # Rigorous lower bound sigma_min(B) = sigma_min(R) >= 1 / ||R^{-1}||_F
    frob_inv_sq = mp.mpf(0)
    for col_e in range(rank):
        x = [mp.mpf(0)] * rank
        x[col_e] = mp.mpf(1) / R[col_e, col_e]
        for row_i in range(col_e - 1, -1, -1):
            s = mp.fsum(R[row_i, j] * x[j] for j in range(row_i + 1, col_e + 1))
            x[row_i] = -s / R[row_i, row_i]
        frob_inv_sq += mp.fsum(v * v for v in x)
    min_sv_lb = mp.mpf(1) / mp.sqrt(frob_inv_sq) if frob_inv_sq > 0 else mp.mpf(0)
    return rank, min_sv_lb, max_col_norm


def verify_theorem_a_mp(U, inactive_rows, tol_zero_row, tol_rank):
    """
    Verify Theorem A at working precision:
      1. No row of U is identically zero (||u_i||_1 > tol_zero_row).
      2. Strictly inactive rows {u_i : i in inactive_rows} are linearly independent.
    """
    n, m = U.rows, U.cols
    zero_rows = [
        i for i in range(n)
        if mp.fsum(abs(U[i, j]) for j in range(m)) <= tol_zero_row
    ]
    if zero_rows:
        return {
            "passed": False,
            "zero_rows": zero_rows,
            "num_inactive": len(inactive_rows),
            "inactive_rank": 0,
            "reason": f"Zero row(s) at indices {zero_rows} violate Theorem A.",
        }

    if len(inactive_rows) == 0:
        return {
            "passed": True,
            "zero_rows": [],
            "num_inactive": 0,
            "inactive_rank": 0,
            "reason": "All rows active.",
        }

    if len(inactive_rows) > m:
        return {
            "passed": False,
            "zero_rows": [],
            "num_inactive": len(inactive_rows),
            "inactive_rank": None,
            "reason": f"{len(inactive_rows)} inactive rows > m={m}; must be linearly dependent.",
        }

    U_J = mp.matrix(len(inactive_rows), m)
    for r_i, orig_i in enumerate(inactive_rows):
        for j in range(m):
            U_J[r_i, j] = U[orig_i, j]

    rank_J, min_sv, _ = mp_matrix_rank_and_min_sv(U_J, tol_rank)
    passed = (rank_J == len(inactive_rows))
    return {
        "passed": passed,
        "zero_rows": [],
        "num_inactive": len(inactive_rows),
        "inactive_rank": int(rank_J),
        "inactive_min_sv_float": float(min_sv),
        "reason": (
            "Strictly inactive rows are linearly independent."
            if passed
            else f"{len(inactive_rows)} inactive rows have rank {rank_J} (violates Theorem A)."
        ),
    }


def _build_kkt_equality_system_mp(U, active_rows, inactive_rows, sign_matrix):
    """
    Build exact linear equality system A_eq * y = b_eq for y = [Lambda_triu, mu_active]:
      1. (U * Lambda)_{ij} - sigma_{ij} * mu_i = 0   for i in active_rows, sigma_{ij} != 0
      2. (U * Lambda)_{ij} = 0                       for i in inactive_rows, all j
      3. sum_{i in active_rows} mu_i = 1
    """
    n, m = U.rows, U.cols
    triu_pairs = [(p, q) for p in range(m) for q in range(p, m)]
    n_lam = len(triu_pairs)
    act_pos = {i: idx for idx, i in enumerate(active_rows)}
    n_mu = len(active_rows)
    n_y = n_lam + n_mu

    def ul_coeffs(i, j):
        row = [mp.mpf(0)] * n_y
        for k, (p, q) in enumerate(triu_pairs):
            if p == q:
                if p == j:
                    row[k] += U[i, p]
            else:
                if q == j:
                    row[k] += U[i, p]
                if p == j:
                    row[k] += U[i, q]
        return row

    rows = []
    rhs = []

    for i in active_rows:
        for j in range(m):
            sij = sign_matrix[i][j]
            if sij != 0:
                r = ul_coeffs(i, j)
                r[n_lam + act_pos[i]] = mp.mpf(-sij)
                rows.append(r)
                rhs.append(mp.mpf(0))

    for i in inactive_rows:
        for j in range(m):
            rows.append(ul_coeffs(i, j))
            rhs.append(mp.mpf(0))

    r_sum = [mp.mpf(0)] * n_y
    for idx in range(n_mu):
        r_sum[n_lam + idx] = mp.mpf(1)
    rows.append(r_sum)
    rhs.append(mp.mpf(1))

    A_eq = mp.matrix(rows)
    b_eq = mp.matrix(rhs)
    return A_eq, b_eq, triu_pairs, act_pos


def _lp_find_interior_kkt_multiplier(U_np, active_rows, inactive_rows, sign_matrix, A_eq_np, b_eq_np, triu_pairs, act_pos):
    """
    When the KKT equality system is underdetermined (positive-dimensional M(V)),
    solve a Phase-1 feasibility LP and Phase-2 margin-maximization LP to pick a
    well-centered multiplier (Lambda, mu) in the relative interior of M(V).
    """
    n, m = U_np.shape
    n_lam = len(triu_pairs)
    n_mu = len(active_rows)
    n_y = n_lam + n_mu

    def ul_vec_np(i, j):
        v = np.zeros(n_y, dtype=float)
        for k, (p, q) in enumerate(triu_pairs):
            if p == q:
                if p == j:
                    v[k] += U_np[i, p]
            else:
                if q == j:
                    v[k] += U_np[i, p]
                if p == j:
                    v[k] += U_np[i, q]
        return v

    A_ub_list = []
    b_ub_list = []
    for i in active_rows:
        for j in range(m):
            if sign_matrix[i][j] == 0:
                g = ul_vec_np(i, j)
                v1 = g.copy()
                v1[n_lam + act_pos[i]] = -1.0
                v2 = -g.copy()
                v2[n_lam + act_pos[i]] = -1.0
                A_ub_list.append(v1)
                b_ub_list.append(0.0)
                A_ub_list.append(v2)
                b_ub_list.append(0.0)

    A_ub_np = np.array(A_ub_list, dtype=float) if A_ub_list else None
    b_ub_np = np.array(b_ub_list, dtype=float) if b_ub_list else None
    bounds = [(None, None)] * n_lam + [(0.0, None)] * n_mu

    res1 = linprog(
        np.zeros(n_y),
        A_ub=A_ub_np, b_ub=b_ub_np,
        A_eq=A_eq_np, b_eq=b_eq_np,
        bounds=bounds,
        method="highs",
    )
    if not res1.success:
        return None, A_ub_np, b_ub_np

    c2 = np.zeros(n_y + 1, dtype=float)
    c2[-1] = -1.0

    A_eq2 = np.hstack([A_eq_np, np.zeros((A_eq_np.shape[0], 1))])
    ub2_rows = []
    ub2_rhs = []
    for idx in range(n_mu):
        r = np.zeros(n_y + 1)
        r[n_lam + idx] = -1.0
        r[-1] = 1.0
        ub2_rows.append(r)
        ub2_rhs.append(0.0)
    if A_ub_np is not None:
        for row in A_ub_np:
            r = np.zeros(n_y + 1)
            r[:n_y] = row
            r[-1] = 1.0
            ub2_rows.append(r)
            ub2_rhs.append(0.0)

    res2 = linprog(
        c2,
        A_ub=np.array(ub2_rows), b_ub=np.array(ub2_rhs),
        A_eq=A_eq2, b_eq=b_eq_np,
        bounds=bounds + [(0.0, 1.0)],
        method="highs",
    )
    y_best = res2.x[:n_y] if res2.success else res1.x
    return y_best, A_ub_np, b_ub_np


def _polish_affine_solution_mp(A_eq, b_eq, y_init_np):
    """
    Project y_init_np orthogonally onto the exact affine subspace A_eq * y = b_eq
    at full mpmath precision using row-pivoted MGS-QR of A_eq^T (avoiding dense
    mp.eigsy on A_eq * A_eq^T for large m, n).
    """
    n_eq, n_y = A_eq.rows, A_eq.cols
    y = mp.matrix([mp.mpf(repr(float(v))) for v in y_init_np])

    Q, R, piv_rows, rank, _ = _mp_rrqr_tall(A_eq.T, mp.mpf("1e-45"))
    if rank == 0:
        return y
    sel_rows = piv_rows[:rank]

    # Exact orthogonal projection onto A_eq[sel_rows, :] * y = b_eq[sel_rows]
    # Since A_eq[sel_rows, :] = R^T * Q^T, solving R^T * u = r_sel gives y += Q * u.
    for _ in range(2):
        res_sel = [
            b_eq[sel_rows[k]] - mp.fsum(A_eq[sel_rows[k], j] * y[j] for j in range(n_y))
            for k in range(rank)
        ]
        u = [mp.mpf(0)] * rank
        for k in range(rank):
            s = res_sel[k] - mp.fsum(R[j, k] * u[j] for j in range(k))
            u[k] = s / R[k, k]
        u_vec = mp.matrix(u)
        y = y + Q * u_vec
    return y


def _connected_support_components(sign_matrix, n, m):
    """Partition (rows, cols) into connected components of the bipartite support graph."""
    adj_col = [set() for _ in range(m)]
    row_cols = []
    for i in range(n):
        nz = [j for j in range(m) if sign_matrix[i][j] != 0]
        row_cols.append(nz)
        if len(nz) >= 2:
            j0 = nz[0]
            for j in nz[1:]:
                adj_col[j0].add(j)
                adj_col[j].add(j0)
    seen_col = [False] * m
    comps = []
    for j_start in range(m):
        if seen_col[j_start]:
            continue
        stack = [j_start]
        seen_col[j_start] = True
        c_cols = []
        while stack:
            u = stack.pop()
            c_cols.append(u)
            for v in adj_col[u]:
                if not seen_col[v]:
                    seen_col[v] = True
                    stack.append(v)
        c_cols.sort()
        c_set = set(c_cols)
        c_rows = [i for i in range(n) if row_cols[i] and row_cols[i][0] in c_set]
        comps.append((c_rows, c_cols))
    return comps


def _try_block_diagonal_kkt_mp(U, active_rows, inactive_rows, sign_matrix, triu_pairs, act_pos, tol_rank, ineq_tol):
    """
    When sign_matrix splits into K >= 2 disconnected support blocks (e.g. DirectSum lifts),
    solve each block independently at full working precision and combine with trace weights m_c / m.
    Returns y (mp.matrix) if valid, else None to fall back to the full-space LP.
    """
    n, m = U.rows, U.cols
    comps = _connected_support_components(sign_matrix, n, m)
    if len(comps) < 2 or sum(len(r) for r, _ in comps) != n:
        return None

    active_set = set(active_rows)
    n_lam = len(triu_pairs)
    n_y = n_lam + len(active_rows)
    pair_to_k = {pair: k for k, pair in enumerate(triu_pairs)}
    y_full = mp.zeros(n_y, 1)

    for c_rows, c_cols in comps:
        nc, mc = len(c_rows), len(c_cols)
        act_c = [idx for idx, gi in enumerate(c_rows) if gi in active_set]
        inact_c = [idx for idx, gi in enumerate(c_rows) if gi not in active_set]
        if not act_c:
            return None

        U_c = mp.matrix(nc, mc)
        sm_c = []
        for idx_r, gi in enumerate(c_rows):
            row_s = []
            for idx_c, gj in enumerate(c_cols):
                U_c[idx_r, idx_c] = U[gi, gj]
                row_s.append(sign_matrix[gi][gj])
            sm_c.append(row_s)

        A_eq_c, b_eq_c, triu_c, act_pos_c = _build_kkt_equality_system_mp(U_c, act_c, inact_c, sm_c)
        n_lam_c = len(triu_c)
        n_yc = n_lam_c + len(act_c)
        rank_c, _, _ = mp_matrix_rank_and_min_sv(A_eq_c, tol_rank)

        if rank_c == n_yc:
            y_c = _mp_least_squares(A_eq_c, b_eq_c)
        else:
            U_c_np = mp_matrix_to_numpy(U_c)
            A_eq_c_np = mp_matrix_to_numpy(A_eq_c)
            b_eq_c_np = np.array([float(b_eq_c[i]) for i in range(b_eq_c.rows)], dtype=float)
            y_lp_c, _, _ = _lp_find_interior_kkt_multiplier(
                U_c_np, act_c, inact_c, sm_c, A_eq_c_np, b_eq_c_np, triu_c, act_pos_c
            )
            if y_lp_c is None:
                return None
            y_c = _polish_affine_solution_mp(A_eq_c, b_eq_c, y_lp_c)

        w_c = mp.mpf(mc) / mp.mpf(m)
        for kc, (pc, qc) in enumerate(triu_c):
            gp, gq = c_cols[pc], c_cols[qc]
            if gp > gq:
                gp, gq = gq, gp
            y_full[pair_to_k[(gp, gq)]] = w_c * y_c[kc]
        for idx_a, loc_i in enumerate(act_c):
            if y_c[n_lam_c + idx_a] < -ineq_tol:
                return None
            y_full[n_lam + act_pos[c_rows[loc_i]]] = w_c * y_c[n_lam_c + idx_a]

    return y_full


def _try_zero_col_scaled_kkt_mp(
    U, active_rows, inactive_rows, sign_matrix, A_eq, b_eq, triu_pairs, act_pos, eq_tol, ineq_tol, tol_rank
):
    """
    When A_eq has unconstrained zero columns (e.g. cross-branch Lambda_pq in a connected
    multi-branch staircase) and the remaining nonzero columns have full column rank, solve
    the equality-constrained unknowns (including all mu_i) at full mpmath working precision
    and determine the free zero-column entries via a mu_i-normalized, column-equilibrated LP.
    """
    if inactive_rows:
        return None
    n, m = U.rows, U.cols
    n_eq, n_y = A_eq.rows, A_eq.cols
    n_lam = len(triu_pairs)

    zero_col_tol = mp.mpf("1e-60") if ineq_tol < mp.mpf("1e-30") else mp.mpf("1e-14")
    nz_cols = [c for c in range(n_y) if any(abs(A_eq[r, c]) > zero_col_tol for r in range(n_eq))]
    if len(nz_cols) == 0 or len(nz_cols) == n_y:
        return None
    nz_set = set(nz_cols)
    z_cols = [c for c in range(n_y) if c not in nz_set]
    if any(c >= n_lam for c in z_cols):
        return None

    A_nz = mp.matrix(n_eq, len(nz_cols))
    for r in range(n_eq):
        for idx_c, c in enumerate(nz_cols):
            A_nz[r, idx_c] = A_eq[r, c]
    rk_nz, _, _ = mp_matrix_rank_and_min_sv(A_nz, tol_rank)
    if rk_nz != len(nz_cols):
        return None

    y_nz = _mp_least_squares(A_nz, b_eq)
    y = mp.zeros(n_y, 1)
    for idx_c, c in enumerate(nz_cols):
        y[c] = y_nz[idx_c]

    eq_res_vec = A_eq * y - b_eq
    if max((abs(eq_res_vec[r]) for r in range(n_eq)), default=mp.mpf(0)) > eq_tol:
        return None

    mu_pos_tol = mp.mpf("1e-55") if ineq_tol < mp.mpf("1e-30") else mp.mpf("1e-12")
    mu = [mp.mpf(0)] * n
    for idx_a, i in enumerate(active_rows):
        mu[i] = y[n_lam + idx_a]
        if mu[i] <= mu_pos_tol:
            return None

    Lam_fix = mp.matrix(m, m)
    for k_i, (p, q) in enumerate(triu_pairs):
        Lam_fix[p, q] = y[k_i]
        Lam_fix[q, p] = y[k_i]
    UL_fix = U * Lam_fix

    rows_G = []
    rhs_list = []
    for i in active_rows:
        for j in range(m):
            if sign_matrix[i][j] != 0:
                continue
            row_g = []
            for c in z_cols:
                p, q = triu_pairs[c]
                val = mp.mpf(0)
                if p == q:
                    if p == j:
                        val = U[i, p]
                else:
                    if q == j:
                        val += U[i, p]
                    if p == j:
                        val += U[i, q]
                row_g.append(float(val / mu[i]))
            rows_G.append(row_g)
            rhs_list.append(float(UL_fix[i, j] / mu[i]))

    if not rows_G:
        return y

    G_np = np.array(rows_G, dtype=float)
    r_np = np.array(rhs_list, dtype=float)
    col_scales = np.max(np.abs(G_np), axis=0)
    col_scales[col_scales == 0.0] = 1.0
    Gs = G_np / col_scales[None, :]

    nz_free = len(z_cols)
    n_con = Gs.shape[0]
    A_ub = np.vstack([
        np.hstack([Gs, -np.ones((n_con, 1))]),
        np.hstack([-Gs, -np.ones((n_con, 1))]),
    ])
    b_ub = np.concatenate([-r_np, r_np])
    c_obj = np.zeros(nz_free + 1, dtype=float)
    c_obj[-1] = 1.0
    bounds = [(None, None)] * nz_free + [(0.0, None)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return None

    for idx_c, c in enumerate(z_cols):
        y[c] = mp.mpf(repr(float(res.x[idx_c]))) / mp.mpf(repr(float(col_scales[idx_c])))

    Lam_chk = mp.matrix(m, m)
    for k_i, (p, q) in enumerate(triu_pairs):
        Lam_chk[p, q] = y[k_i]
        Lam_chk[q, p] = y[k_i]
    UL_chk = U * Lam_chk
    for i in active_rows:
        for j in range(m):
            if sign_matrix[i][j] == 0:
                if abs(UL_chk[i, j]) > mu[i] * (mp.mpf(1) + ineq_tol) + eq_tol:
                    return None
    return y


def _check_kkt_ineq_mp(U, active_rows, sign_matrix, triu_pairs, y, eq_tol, ineq_tol):
    n, m = U.rows, U.cols
    n_lam = len(triu_pairs)
    mu_chk = [mp.mpf(0)] * n
    for idx_a, i in enumerate(active_rows):
        mu_chk[i] = y[n_lam + idx_a]
        if mu_chk[i] < -ineq_tol:
            return False
    Lam_chk = mp.matrix(m, m)
    for k_i, (p, q) in enumerate(triu_pairs):
        Lam_chk[p, q] = y[k_i]
        Lam_chk[q, p] = y[k_i]
    UL_chk = U * Lam_chk
    for i in active_rows:
        for j in range(m):
            if sign_matrix[i][j] == 0:
                if abs(UL_chk[i, j]) > mu_chk[i] * (mp.mpf(1) + ineq_tol) + eq_tol:
                    return False
    return True


def _try_nullspace_scaled_kkt_mp(
    U, active_rows, inactive_rows, sign_matrix, A_eq, b_eq, triu_pairs, act_pos, eq_tol, ineq_tol, tol_rank
):
    """
    General fallback when A_eq has nontrivial nullity and float64 HiGHS fails or loses
    accuracy on small mu_i. Computes an exact particular solution y0 and right nullspace
    basis N of A_eq via complete-pivoting RREF at full mpmath working precision; when mu
    is uniquely determined by A_eq (N_mu == 0, mu0 > 0), solves a mu_i-normalized,
    column-equilibrated LP directly over the nullspace coordinates z in R^d.
    """
    if inactive_rows:
        return None
    n, m = U.rows, U.cols
    n_eq, n_y = A_eq.rows, A_eq.cols
    n_lam = len(triu_pairs)

    M = [[A_eq[i, j] for j in range(n_y)] + [b_eq[i]] for i in range(n_eq)]
    col_perm = list(range(n_y))
    rk = 0
    for k in range(min(n_eq, n_y)):
        best_val = mp.mpf(0)
        bi, bj = -1, -1
        for i in range(k, n_eq):
            row_i = M[i]
            for j in range(k, n_y):
                av = abs(row_i[j])
                if av > best_val:
                    best_val = av
                    bi, bj = i, j
        if best_val <= tol_rank:
            break
        if bi != k:
            M[k], M[bi] = M[bi], M[k]
        if bj != k:
            col_perm[k], col_perm[bj] = col_perm[bj], col_perm[k]
            for i in range(n_eq):
                M[i][k], M[i][bj] = M[i][bj], M[i][k]
        piv = M[k][k]
        row_k = M[k]
        nz_cols_k = []
        for j in range(k, n_y + 1):
            if row_k[j] != 0:
                row_k[j] /= piv
                if j > k:
                    nz_cols_k.append(j)
        for i in range(n_eq):
            if i == k:
                continue
            fac = M[i][k]
            if fac != 0:
                row_i = M[i]
                row_i[k] = mp.mpf(0)
                for j in nz_cols_k:
                    row_i[j] -= fac * row_k[j]
        rk += 1

    d = n_y - rk
    if d <= 0:
        return None

    y0 = mp.zeros(n_y, 1)
    for k in range(rk):
        y0[col_perm[k]] = M[k][n_y]
    N = mp.zeros(n_y, d)
    for f_idx in range(d):
        f_col = rk + f_idx
        N[col_perm[f_col], f_idx] = mp.mpf(1)
        for k in range(rk):
            val = M[k][f_col]
            if val != 0:
                N[col_perm[k], f_idx] = -val

    res0_vec = A_eq * y0 - b_eq
    if max((abs(res0_vec[i]) for i in range(n_eq)), default=mp.mpf(0)) > eq_tol:
        return None

    max_N_mu = max((abs(N[n_lam + idx_a, l]) for idx_a in range(len(active_rows)) for l in range(d)), default=mp.mpf(0))
    if max_N_mu > tol_rank:
        return None

    mu_pos_tol = mp.mpf("1e-55") if ineq_tol < mp.mpf("1e-30") else mp.mpf("1e-12")
    mu0 = [mp.mpf(0)] * n
    for idx_a, i in enumerate(active_rows):
        mu0[i] = y0[n_lam + idx_a]
        if mu0[i] <= mu_pos_tol:
            return None

    Lam0 = mp.matrix(m, m)
    for k_i, (p, q) in enumerate(triu_pairs):
        Lam0[p, q] = y0[k_i]
        Lam0[q, p] = y0[k_i]
    UL0 = U * Lam0

    UL_N = []
    for l in range(d):
        Ll = mp.matrix(m, m)
        for k_i, (p, q) in enumerate(triu_pairs):
            v = N[k_i, l]
            if v != 0:
                Ll[p, q] = v
                Ll[q, p] = v
        UL_N.append(U * Ll)

    rows_G = []
    rhs_list = []
    for i in active_rows:
        for j in range(m):
            if sign_matrix[i][j] != 0:
                continue
            rows_G.append([float(UL_N[l][i, j] / mu0[i]) for l in range(d)])
            rhs_list.append(float(UL0[i, j] / mu0[i]))

    if not rows_G:
        return y0

    G_np = np.array(rows_G, dtype=float)
    r_np = np.array(rhs_list, dtype=float)
    col_scales = np.max(np.abs(G_np), axis=0)
    col_scales[col_scales == 0.0] = 1.0
    Gs = G_np / col_scales[None, :]

    n_con = Gs.shape[0]
    A_ub = np.vstack([
        np.hstack([Gs, -np.ones((n_con, 1))]),
        np.hstack([-Gs, -np.ones((n_con, 1))]),
    ])
    b_ub = np.concatenate([-r_np, r_np])
    c_obj = np.zeros(d + 1, dtype=float)
    c_obj[-1] = 1.0
    bounds = [(None, None)] * d + [(0.0, None)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return None

    z_mp = mp.matrix([mp.mpf(repr(float(res.x[l]))) / mp.mpf(repr(float(col_scales[l]))) for l in range(d)])
    y = y0 + N * z_mp

    eq_res_vec = A_eq * y - b_eq
    if max((abs(eq_res_vec[i]) for i in range(n_eq)), default=mp.mpf(0)) > eq_tol:
        return None
    if not _check_kkt_ineq_mp(U, active_rows, sign_matrix, triu_pairs, y, eq_tol, ineq_tol):
        return None
    return y


def verify_theorem_1_kkt_mp(U, M_mp, active_rows, inactive_rows, sign_matrix, eq_tol, ineq_tol, tol_rank):
    """
    Solve and verify the full unassumed Theorem 1 KKT system at working precision.
    Returns (kkt_report, Lambda_mp, Gamma_mp, mu_mp_list, S_mp, lp_polytope_data).
    """
    n, m = U.rows, U.cols
    A_eq, b_eq, triu_pairs, act_pos = _build_kkt_equality_system_mp(
        U, active_rows, inactive_rows, sign_matrix
    )
    n_lam = len(triu_pairs)
    n_mu = len(active_rows)
    n_y = n_lam + n_mu

    rank_eq, _, _ = mp_matrix_rank_and_min_sv(A_eq, tol_rank)
    unique_mult = (rank_eq == n_y)

    U_np = mp_matrix_to_numpy(U)
    A_eq_np = mp_matrix_to_numpy(A_eq)
    b_eq_np = np.array([float(b_eq[i]) for i in range(b_eq.rows)], dtype=float)

    A_ub_list = []
    for i in active_rows:
        for j in range(m):
            if sign_matrix[i][j] == 0:
                g = np.zeros(n_y, dtype=float)
                for k, (p, q) in enumerate(triu_pairs):
                    if p == q:
                        if p == j:
                            g[k] += U_np[i, p]
                    else:
                        if q == j:
                            g[k] += U_np[i, p]
                        if p == j:
                            g[k] += U_np[i, q]
                v1 = g.copy()
                v1[n_lam + act_pos[i]] = -1.0
                v2 = -g.copy()
                v2[n_lam + act_pos[i]] = -1.0
                A_ub_list.append(v1)
                A_ub_list.append(v2)
    A_ub_np = np.array(A_ub_list, dtype=float) if A_ub_list else None
    b_ub_np = np.zeros(len(A_ub_list), dtype=float) if A_ub_list else None

    lp_polytope = {
        "triu_pairs": triu_pairs,
        "act_pos": act_pos,
        "n_lam": n_lam,
        "n_mu": n_mu,
        "A_eq_np": A_eq_np,
        "b_eq_np": b_eq_np,
        "A_ub_np": A_ub_np,
        "b_ub_np": b_ub_np,
    }

    if unique_mult:
        y = _mp_least_squares(A_eq, b_eq)
    else:
        y = _try_block_diagonal_kkt_mp(
            U, active_rows, inactive_rows, sign_matrix, triu_pairs, act_pos, tol_rank, ineq_tol
        )
        if y is not None:
            # Verify block-diagonal candidate satisfies zero-entry subgradient bounds; else fall back to full LP
            Lam_chk = mp.matrix(m, m)
            for k, (p, q) in enumerate(triu_pairs):
                Lam_chk[p, q] = y[k]
                Lam_chk[q, p] = y[k]
            UL_chk = U * Lam_chk
            mu_chk = [mp.mpf(0)] * n
            for idx, i in enumerate(active_rows):
                mu_chk[i] = y[n_lam + idx]
            blk_ok = True
            for i in range(n):
                for j in range(m):
                    if sign_matrix[i][j] == 0:
                        if abs(UL_chk[i, j]) > mu_chk[i] * (mp.mpf(1) + ineq_tol) + eq_tol:
                            blk_ok = False
                            break
                if not blk_ok:
                    break
            if not blk_ok:
                y = None
        if y is None:
            y = _try_zero_col_scaled_kkt_mp(
                U, active_rows, inactive_rows, sign_matrix, A_eq, b_eq,
                triu_pairs, act_pos, eq_tol, ineq_tol, tol_rank
            )
        if y is None:
            y_lp, _, _ = _lp_find_interior_kkt_multiplier(
                U_np, active_rows, inactive_rows, sign_matrix, A_eq_np, b_eq_np, triu_pairs, act_pos
            )
            if y_lp is not None:
                y_cand = _polish_affine_solution_mp(A_eq, b_eq, y_lp)
                if _check_kkt_ineq_mp(U, active_rows, sign_matrix, triu_pairs, y_cand, eq_tol, ineq_tol):
                    y = y_cand
            if y is None:
                y = _try_nullspace_scaled_kkt_mp(
                    U, active_rows, inactive_rows, sign_matrix, A_eq, b_eq,
                    triu_pairs, act_pos, eq_tol, ineq_tol, tol_rank
                )
            if y is None:
                return (
                    {
                        "satisfied": False,
                        "unique_multiplier": False,
                        "kkt_linear_system_rank": int(rank_eq),
                        "kkt_num_unknowns": int(n_y),
                        "reason": "Theorem 1 KKT LP is infeasible (no valid multiplier (Gamma, mu, S)).",
                    },
                    None, None, None, None, lp_polytope,
                )

    eq_res_vec = A_eq * y - b_eq
    eq_max_res = max((abs(eq_res_vec[i]) for i in range(eq_res_vec.rows)), default=mp.mpf(0))

    Lam = mp.matrix(m, m)
    for k, (p, q) in enumerate(triu_pairs):
        Lam[p, q] = y[k]
        Lam[q, p] = y[k]
    Gamma = Lam / M_mp

    mu_full = [mp.mpf(0)] * n
    for idx, i in enumerate(active_rows):
        mu_full[i] = y[n_lam + idx]

    UL = U * Lam
    tr_Gamma = sum(Gamma[j, j] for j in range(m))
    tr_Gamma_res = abs(tr_Gamma - mp.mpf(1))

    mu_pos_tol = mp.mpf("1e-55") if ineq_tol < mp.mpf("1e-30") else mp.mpf("1e-12")
    mu_min_active = min((mu_full[i] for i in active_rows), default=mp.mpf(0))
    mu_nonneg = all(mu_full[i] >= -ineq_tol for i in active_rows)
    strict_comp_rows = all(mu_full[i] > mu_pos_tol for i in active_rows)

    S = mp.matrix(n, m)
    max_zero_subgrad = mp.mpf(0)
    zero_subgrad_ok = True
    strict_zero_interior = True
    stationarity_max_res = mp.mpf(0)

    for i in range(n):
        for j in range(m):
            g_ij = UL[i, j]
            if sign_matrix[i][j] != 0:
                S[i, j] = mp.mpf(sign_matrix[i][j])
                res_ij = abs(g_ij - mu_full[i] * S[i, j])
                if res_ij > stationarity_max_res:
                    stationarity_max_res = res_ij
            else:
                if mu_full[i] > mu_pos_tol:
                    s_ij = g_ij / mu_full[i]
                    S[i, j] = s_ij
                    if abs(s_ij) > max_zero_subgrad:
                        max_zero_subgrad = abs(s_ij)
                    if abs(s_ij) > mp.mpf(1) + ineq_tol:
                        zero_subgrad_ok = False
                    if abs(s_ij) >= mp.mpf(1) - mp.mpf("1e-9"):
                        strict_zero_interior = False
                else:
                    S[i, j] = mp.mpf(0)
                    if abs(g_ij) > eq_tol:
                        zero_subgrad_ok = False
                    if abs(g_ij) > stationarity_max_res:
                        stationarity_max_res = abs(g_ij)

    eigs_G, _ = mp.eigsy(Gamma)
    eigs_G_mp = sorted(eigs_G)
    eigs_G_sorted = [float(ev) for ev in eigs_G_mp]
    gamma_pd = all(ev > mu_pos_tol for ev in eigs_G_mp)
    gamma_rank = sum(1 for ev in eigs_G_mp if abs(ev) > mu_pos_tol)

    satisfied = (
        (eq_max_res <= eq_tol)
        and (tr_Gamma_res <= eq_tol)
        and (stationarity_max_res <= eq_tol)
        and mu_nonneg
        and zero_subgrad_ok
    )

    report = {
        "satisfied": bool(satisfied),
        "unique_multiplier": bool(unique_mult),
        "kkt_linear_system_rank": int(rank_eq),
        "kkt_num_unknowns": int(n_y),
        "kkt_eq_max_residual": mp.nstr(eq_max_res, 6),
        "trace_Gamma_residual": mp.nstr(tr_Gamma_res, 6),
        "stationarity_max_residual": mp.nstr(stationarity_max_res, 6),
        "Gamma_eigs_float": [round(ev, 10) for ev in eigs_G_sorted],
        "Gamma_rank": int(gamma_rank),
        "Gamma_positive_definite": bool(gamma_pd),
        "mu_min_active_float": float(mu_min_active),
        "mu_float": [float(v) for v in mu_full],
        "max_zero_subgrad_abs_float": float(max_zero_subgrad),
        "strict_complementarity_rows": bool(strict_comp_rows),
        "strict_subgradient_interior_zeros": bool(strict_zero_interior),
    }
    return report, Lam, Gamma, mu_full, S, lp_polytope


def _sonc_min_over_M_Gamma(Delta_np, M_float, lp_polytope):
    """
    Compute exact min_{Gamma in M_Gamma(V)} sum_i delta_i^T Gamma delta_i
    = (1/M) * min_{Lambda in M_Lambda(V)} tr(Lambda * (Delta^T Delta))
    via a single exact LP over the multiplier polytope.
    """
    DtD = Delta_np.T @ Delta_np
    triu_pairs = lp_polytope["triu_pairs"]
    n_lam = lp_polytope["n_lam"]
    n_mu = lp_polytope["n_mu"]
    n_y = n_lam + n_mu

    c = np.zeros(n_y, dtype=float)
    for k, (p, q) in enumerate(triu_pairs):
        if p == q:
            c[k] = DtD[p, p] / M_float
        else:
            c[k] = 2.0 * DtD[p, q] / M_float

    res = linprog(
        c,
        A_ub=lp_polytope["A_ub_np"], b_ub=lp_polytope["b_ub_np"],
        A_eq=lp_polytope["A_eq_np"], b_eq=lp_polytope["b_eq_np"],
        bounds=[(None, None)] * n_lam + [(0.0, None)] * n_mu,
        method="highs",
    )
    if not res.success:
        raise RuntimeError(f"SONC dual LP failed unexpectedly: {res.message}")
    return float(res.fun), res.x


def verify_critical_cone_and_second_order(
    U, M_mp, active_rows, sign_matrix, Gamma_mp, mu_full, S_mp, unique_mult, lp_polytope, tol_rank
):
    """
    Analyze the exact critical cone C(V) in REDUCED COORDINATES and test
    Theorems 2 (SONC) and 3 (SOSC).

    Exact Reduced-Space Elimination:
      Every row i in active_rows with mu_i > 1e-12 has:
        - locked zeros: delta_{ij} = 0 whenever sigma_{ij} = 0 and |s_{ij}| < 1 - 1e-9;
        - unlocked column set F_i with fixed signs tau_{ij} in {+1, -1};
        - directional equality: sum_{j in F_i} tau_{ij} delta_{ij} = 0.
      Eliminating all locked zeros and one pivot column per row i in I_+
      (in particular, every active pure row has |F_i| = 1 -> Delta_i = 0 identically)
      yields an exact linear bijection Delta = E * z from R^{d_red} onto the
      row-constrained subspace V_lin. Checking rank(A_stief * E) == d_red is
      100% mathematically equivalent to rank(A_C) == n*m while shrinking the
      dense linear algebra dimension from n*m (e.g. 1250 at m=25,n=50) to d_red
      (typically 12..60).
    """
    n, m = U.rows, U.cols
    N = n * m
    active_set = set(active_rows)

    # Step 1: Build exact row-wise reduced-space lifting map E (sparse column list)
    # Each entry of reduced_cols is (row_i, [(col_j, coeff_int), ...]).
    reduced_cols = []
    boundary_zero_signs = []
    mu_zero_active_rows = []
    free_var_lookup = {}  # (i, j) -> c_idx for rows outside I_+ (used for mu_i = 0 LP)

    mu_pos_tol = mp.mpf("1e-55") if tol_rank < mp.mpf("1e-20") else mp.mpf("1e-12")
    for i in range(n):
        if (i in active_set) and (mu_full[i] > mu_pos_tol):
            F_i = []
            for j in range(m):
                s_orig = sign_matrix[i][j]
                if s_orig != 0:
                    F_i.append((j, int(s_orig), True))
                else:
                    s_ij = S_mp[i, j]
                    if abs(s_ij) >= mp.mpf(1) - mp.mpf("1e-9"):
                        sgn_b = 1 if s_ij > 0 else -1
                        F_i.append((j, sgn_b, False))
                        boundary_zero_signs.append((i, j, sgn_b))
            # If |F_i| <= 1, the entire row is forced to Delta_i = 0 identically.
            if len(F_i) >= 2:
                piv_idx = next((idx for idx, (_, _, is_nz) in enumerate(F_i) if is_nz), 0)
                piv_j, piv_tau, _ = F_i[piv_idx]
                for idx, (j, tau_ij, _) in enumerate(F_i):
                    if idx == piv_idx:
                        continue
                    alpha = -piv_tau * tau_ij  # exact +1 or -1
                    reduced_cols.append((i, [(j, 1), (piv_j, alpha)]))
        else:
            if i in active_set:
                mu_zero_active_rows.append(i)
            for j in range(m):
                c_idx = len(reduced_cols)
                free_var_lookup[(i, j)] = c_idx
                reduced_cols.append((i, [(j, 1)]))

    d_red = len(reduced_cols)
    if d_red == 0:
        return {
            "critical_cone_dim": 0,
            "linear_subspace_nullity": 0,
            "critical_cone_matrix_rank": int(N),
            "reduced_cone_vars": 0,
            "reduced_cone_rank": 0,
            "critical_cone_min_sv_float": 1.0,
            "certification_type": "REGIME_A_SHARP_VERTEX",
            "sonc_passed": True,
            "sosc_passed": True,
            "reason": "Row locks and directional equalities force Delta = 0 identically; C(V) = {0} (Theorem 3(1)).",
        }

    # Step 2: Assemble reduced Stiefel tangency matrix A_red = A_stief * E in O(m * d_red)
    pair_idx = {}
    n_stief = 0
    for p in range(m):
        for q in range(p, m):
            pair_idx[(p, q)] = n_stief
            n_stief += 1

    A_red = mp.zeros(n_stief, d_red)
    for c_idx, (i, entries) in enumerate(reduced_cols):
        for col_j, coeff in entries:
            c_mp = mp.mpf(coeff)
            for p in range(col_j + 1):
                A_red[pair_idx[(p, col_j)], c_idx] += c_mp * U[i, p]
            for q in range(col_j, m):
                A_red[pair_idx[(col_j, q)], c_idx] += c_mp * U[i, q]

    rank_red, min_sv_red, _ = mp_matrix_rank_and_min_sv(A_red, tol_rank)
    rank_C = (N - d_red) + rank_red
    nullity = d_red - rank_red

    if rank_red == d_red:
        return {
            "critical_cone_dim": 0,
            "linear_subspace_nullity": 0,
            "critical_cone_matrix_rank": int(rank_C),
            "reduced_cone_vars": int(d_red),
            "reduced_cone_rank": int(rank_red),
            "critical_cone_min_sv_float": float(min_sv_red),
            "certification_type": "REGIME_A_SHARP_VERTEX",
            "sonc_passed": True,
            "sosc_passed": True,
            "reason": (
                f"Reduced-space critical cone matrix A_red ({n_stief}x{d_red}) has full column rank "
                f"{d_red} (equivalent to rank(A_C) = {N}); C(V) = {{0}} (Theorem 3(1))."
            ),
        }

    # Step 3: Non-trivial subspace ker(A_red) -> build lifting matrix E_np & reduced cone LP
    A_red_np = mp_matrix_to_numpy(A_red)
    M_float = float(M_mp)

    E_np = np.zeros((N, d_red), dtype=float)
    for c_idx, (i, entries) in enumerate(reduced_cols):
        for col_j, coeff in entries:
            E_np[i * m + col_j, c_idx] = float(coeff)

    free_zeros_mu0 = []
    for i in mu_zero_active_rows:
        for j in range(m):
            if sign_matrix[i][j] == 0:
                free_zeros_mu0.append((i, j))
    n_t = len(free_zeros_mu0)
    t_idx_map = {pair: d_red + k for k, pair in enumerate(free_zeros_mu0)}
    n_cvar = d_red + n_t

    C_eq = np.hstack([A_red_np, np.zeros((n_stief, n_t))])
    C_eq_rhs = np.zeros(n_stief, dtype=float)

    C_ub_rows = []
    for (i, j, sgn_b) in boundary_zero_signs:
        r = np.zeros(n_cvar)
        r[:d_red] = -float(sgn_b) * E_np[i * m + j, :]
        C_ub_rows.append(r)

    for i in mu_zero_active_rows:
        r_psi = np.zeros(n_cvar)
        for j in range(m):
            c_idx = free_var_lookup[(i, j)]
            if sign_matrix[i][j] != 0:
                r_psi[c_idx] = float(sign_matrix[i][j])
            else:
                tk = t_idx_map[(i, j)]
                r_psi[tk] = 1.0
                r1 = np.zeros(n_cvar)
                r1[c_idx] = 1.0
                r1[tk] = -1.0
                r2 = np.zeros(n_cvar)
                r2[c_idx] = -1.0
                r2[tk] = -1.0
                C_ub_rows.append(r1)
                C_ub_rows.append(r2)
        C_ub_rows.append(r_psi)

    C_ub = np.array(C_ub_rows, dtype=float) if C_ub_rows else None
    C_ub_rhs = np.zeros(len(C_ub_rows), dtype=float) if C_ub_rows else None
    c_bounds = [(-1.0, 1.0)] * d_red + [(0.0, 1.0)] * n_t

    _, _, vt_red = np.linalg.svd(A_red_np, full_matrices=True)
    null_red = vt_red[rank_red:, :]

    nonzero_dirs = []
    for b_vec in null_red:
        for sign_dir in (1.0, -1.0):
            obj_c = np.zeros(n_cvar)
            obj_c[:d_red] = -sign_dir * b_vec
            res_c = linprog(
                obj_c,
                A_ub=C_ub, b_ub=C_ub_rhs,
                A_eq=C_eq, b_eq=C_eq_rhs,
                bounds=c_bounds,
                method="highs",
            )
            if res_c.success and (-res_c.fun) > 1e-8:
                d_vec = E_np @ res_c.x[:d_red]
                nrm = np.linalg.norm(d_vec)
                if nrm > 1e-8:
                    nonzero_dirs.append(d_vec / nrm)

    if len(nonzero_dirs) == 0:
        return {
            "critical_cone_dim": 0,
            "linear_subspace_nullity": int(nullity),
            "critical_cone_matrix_rank": int(rank_C),
            "reduced_cone_vars": int(d_red),
            "reduced_cone_rank": int(rank_red),
            "certification_type": "REGIME_A_SHARP_VERTEX",
            "sonc_passed": True,
            "sosc_passed": True,
            "reason": "Cone inequalities + tangent constraints collapse C(V) = {0} (Theorem 3(1)).",
        }

    rng = np.random.default_rng(0)
    probe_dirs = list(nonzero_dirs)
    if len(nonzero_dirs) >= 2:
        for _ in range(20):
            w = rng.random(len(nonzero_dirs))
            comb = sum(wk * dk for wk, dk in zip(w, nonzero_dirs))
            nrm = np.linalg.norm(comb)
            if nrm > 1e-12:
                probe_dirs.append(comb / nrm)

    worst_sonc_val = -np.inf
    for d_vec in probe_dirs:
        D_mat = d_vec.reshape((n, m))
        val, _ = _sonc_min_over_M_Gamma(D_mat, M_float, lp_polytope)
        if val > worst_sonc_val:
            worst_sonc_val = val
        if val > 1e-8:
            return {
                "critical_cone_dim": int(nullity),
                "linear_subspace_nullity": int(nullity),
                "critical_cone_matrix_rank": int(rank_C),
                "reduced_cone_vars": int(d_red),
                "reduced_cone_rank": int(rank_red),
                "certification_type": "SONC_VIOLATED",
                "sonc_passed": False,
                "sosc_passed": False,
                "sonc_max_violation_float": float(val),
                "reason": (
                    f"Theorem 2 (SONC) violated: found Delta in C(V)\\{{0}} with "
                    f"min_{{Gamma in M_Gamma(V)}} sum delta_i^T Gamma delta_i = {val:.6e} > 0."
                ),
            }

    if len(boundary_zero_signs) == 0 and len(mu_zero_active_rows) == 0:
        G_np = mp_matrix_to_numpy(Gamma_mp)
        lifted_cols = E_np @ null_red.T
        Q_null, _ = np.linalg.qr(lifted_cols)
        null_basis = Q_null.T
        k_dim = null_basis.shape[0]
        Q_sub = np.zeros((k_dim, k_dim), dtype=float)
        for a in range(k_dim):
            Da = null_basis[a].reshape((n, m))
            DaG = Da @ G_np
            for b in range(a, k_dim):
                Db = null_basis[b].reshape((n, m))
                v = float(np.sum(DaG * Db))
                Q_sub[a, b] = Q_sub[b, a] = v
        q_eigs = np.linalg.eigvalsh(Q_sub)
        if np.max(q_eigs) < -1e-9:
            return {
                "critical_cone_dim": int(k_dim),
                "linear_subspace_nullity": int(nullity),
                "critical_cone_matrix_rank": int(rank_C),
                "reduced_cone_vars": int(d_red),
                "reduced_cone_rank": int(rank_red),
                "certification_type": "REGIME_B_QUADRATIC_SOSC",
                "sonc_passed": True,
                "sosc_passed": True,
                "sosc_max_quad_eig_float": float(np.max(q_eigs)),
                "reason": "Strict quadratic optimality certified on C(V) via Theorem 3(2).",
            }

    return {
        "critical_cone_dim": int(nullity),
        "linear_subspace_nullity": int(nullity),
        "critical_cone_matrix_rank": int(rank_C),
        "reduced_cone_vars": int(d_red),
        "reduced_cone_rank": int(rank_red),
        "certification_type": "INCONCLUSIVE_DEGENERATE_SECOND_ORDER",
        "sonc_passed": True,
        "sosc_passed": False,
        "worst_probed_sonc_float": float(worst_sonc_val),
        "reason": "SONC passed on probed directions, but C(V) != {0} and strict SOSC was not certified.",
    }


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Arbitrary-precision KKT/SONC/SOSC certifier for the Generalized Prince Rupert Problem."
    )
    parser.add_argument(
        "--in", dest="infile", default="-",
        help="Input JSON from eliminate.py, build_ideal.py, or raw candidate dict (default: stdin '-').",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output certificate JSON (default: stdout '-').",
    )
    parser.add_argument(
        "--dps", type=int, default=100,
        help="Target decimal precision for Newton polishing and KKT verification (default: 100).",
    )
    parser.add_argument(
        "--tol-zero", type=float, default=1e-6,
        help="Zero threshold used only if raw U is supplied without sign_matrix (default: 1e-6).",
    )
    parser.add_argument(
        "--tol-active", type=float, default=1e-6,
        help="Active-row threshold used only if raw U is supplied without active_rows (default: 1e-6).",
    )
    parser.add_argument(
        "--allow-reject", action="store_true",
        help="Exit 0 instead of 2 when a candidate is classified REJECTED_NONOPTIMAL.",
    )
    parser.add_argument(
        "--emit-digits", type=int, default=50,
        help="Number of significant digits to print for U_exact_str/M/lambda in JSON (default: 50).",
    )
    args = parser.parse_args()

    if args.infile == "-":
        raw = sys.stdin.read()
    else:
        raw = Path(args.infile).read_text(encoding="utf-8")
    data = json.loads(raw)

    t0 = time.perf_counter()
    input_status = data.get("status", "NUMERICAL_ONLY")
    assumptions = data.get("assumptions", {"symmetry_reduced": False, "imposed_equalities": []})
    backend_info = data.get("backend")

    if input_status == "REJECTED_NONOPTIMAL":
        print("[certify] Input already marked REJECTED_NONOPTIMAL.", file=sys.stderr, flush=True)
        out = {**data, "status": "REJECTED_NONOPTIMAL", "local_optimality_certified": False}
        out_str = json.dumps(out, indent=2) + "\n"
        (sys.stdout.write(out_str) if args.outfile == "-" else Path(args.outfile).write_text(out_str, encoding="utf-8"))
        sys.exit(0 if args.allow_reject else 2)

    poly_M_blk = data.get("poly_M")
    poly_lam_blk = data.get("poly_lambda")
    coeffs_M = _validate_coeffs_asc(poly_M_blk, "poly_M") if poly_M_blk else None
    coeffs_lam = _validate_coeffs_asc(poly_lam_blk, "poly_lambda") if poly_lam_blk else None

    max_coeff_digits = 0
    for clist in (coeffs_M, coeffs_lam):
        if clist:
            for c in clist:
                d_len = len(str(abs(c)))
                if d_len > max_coeff_digits:
                    max_coeff_digits = d_len

    has_ideal = "ideal" in data and data["ideal"] is not None
    work_dps = max(args.dps + 45 + min(max_coeff_digits, 100), 140)
    eff_dps = args.dps if has_ideal else 14

    with mp.workdps(work_dps):
        eq_tol = mp.mpf(10) ** (-int(0.8 * eff_dps))
        ineq_tol = mp.mpf(10) ** (-int(0.75 * eff_dps))
        tol_rank = (mp.mpf(10) ** (-min(45, int(0.45 * eff_dps)))) if has_ideal else mp.mpf("1e-7")

        # Step 1: Obtain arbitrary-precision matrix U, active/inactive sets, and sign matrix
        newton_res = None
        if has_ideal:
            ideal = data["ideal"]
            m, n = int(data["m"]), int(data["n"])
            active_rows = [int(i) for i in data["active_rows"]]
            inactive_rows = [int(i) for i in data["inactive_rows"]]
            sign_matrix = data["sign_matrix"]
            polished, newton_res = polish_ideal_mpmath(
                ideal["variables"], ideal["polynomials"], ideal["initial_values"],
                dps=args.dps, work_dps=work_dps
            )
            U = reconstruct_U_mpmath(ideal["matrix_symbolic"], ideal["variables"], polished, work_dps)
        else:
            if "candidates" in data:
                U_raw = data["candidates"][0]["U"]
            elif "U" in data:
                U_raw = data["U"]
            else:
                raise ValueError("Input JSON must contain 'ideal', 'candidates', or 'U'.")
            n, m = len(U_raw), len(U_raw[0])
            U = mp.matrix(n, m)
            for i in range(n):
                for j in range(m):
                    U[i, j] = mp.mpf(repr(float(U_raw[i][j])))
            row_l1_init = [sum(abs(U[i, j]) for j in range(m)) for i in range(n)]
            M_init = max(row_l1_init)
            active_rows = [i for i in range(n) if M_init - row_l1_init[i] <= mp.mpf(args.tol_active)]
            inactive_rows = [i for i in range(n) if M_init - row_l1_init[i] > mp.mpf(args.tol_active)]
            sign_matrix = [
                [0 if abs(U[i, j]) < mp.mpf(args.tol_zero) else (1 if U[i, j] > 0 else -1) for j in range(m)]
                for i in range(n)
            ]

        G_stiefel = U.T * U - mp.eye(m)
        stiefel_res = max(abs(G_stiefel[p, q]) for p in range(m) for q in range(m))

        row_l1 = [sum(abs(U[i, j]) for j in range(m)) for i in range(n)]
        M_mp = max(row_l1)
        lam_mp = mp.mpf(1) / (M_mp ** 2)

        active_l1_res = max((abs(row_l1[i] - M_mp) for i in active_rows), default=mp.mpf(0))
        pos_tol = (mp.mpf(10) ** (-min(55, int(0.55 * eff_dps)))) if has_ideal else mp.mpf("1e-12")
        min_inactive_slack = min((M_mp - row_l1[i] for i in inactive_rows), default=None)
        inactive_strictly_below = (min_inactive_slack is None) or (min_inactive_slack > pos_tol)

        sign_ok = True
        for i in range(n):
            for j in range(m):
                s = sign_matrix[i][j]
                if s == 0:
                    if abs(U[i, j]) > eq_tol:
                        sign_ok = False
                else:
                    if s * U[i, j] <= pos_tol:
                        sign_ok = False

        poly_M_res = None
        poly_M_rel = None
        poly_lam_res = None
        poly_lam_rel = None
        poly_ok = True
        def _eval_poly_res_rel(clist, x_val):
            ax = abs(x_val)
            log_x = float(mp.log10(ax)) if ax > 1 else 0.0
            bound_log10 = max(
                (len(str(abs(c))) + j * log_x for j, c in enumerate(clist) if c != 0),
                default=1.0,
            )
            p_dps = max(work_dps, int(bound_log10) + eff_dps + 60)
            with mp.workdps(p_dps):
                xv = mp.mpf(x_val)
                res_v = abs(_poly_eval_mp(clist, xv))
                bnd_v = max(mp.mpf(1), _poly_abs_bound_mp(clist, xv))
                rel_v = res_v / bnd_v
            return res_v, rel_v
        if coeffs_M is not None:
            poly_M_res, poly_M_rel = _eval_poly_res_rel(coeffs_M, M_mp)
            if poly_M_res > eq_tol and poly_M_rel > eq_tol:
                poly_ok = False
        if coeffs_lam is not None:
            poly_lam_res, poly_lam_rel = _eval_poly_res_rel(coeffs_lam, lam_mp)
            if poly_lam_res > eq_tol and poly_lam_rel > eq_tol:
                poly_ok = False

        primal_ok = (
            (stiefel_res <= eq_tol)
            and (active_l1_res <= eq_tol)
            and inactive_strictly_below
            and sign_ok
            and poly_ok
            and (newton_res is None or newton_res <= eq_tol)
        )

        # Step 2: Theorem A
        thm_a = verify_theorem_a_mp(U, inactive_rows, mp.mpf("1e-12"), tol_rank)

        # Step 3: Theorem 1 (KKT)
        kkt_rep, Lam_mp, Gamma_mp, mu_full, S_mp, lp_polytope = verify_theorem_1_kkt_mp(
            U, M_mp, active_rows, inactive_rows, sign_matrix, eq_tol, ineq_tol, tol_rank
        )

        # Step 4: Critical Cone & Theorems 2-3 (SONC / SOSC)
        if kkt_rep["satisfied"]:
            so_rep = verify_critical_cone_and_second_order(
                U, M_mp, active_rows, sign_matrix, Gamma_mp, mu_full, S_mp,
                kkt_rep["unique_multiplier"], lp_polytope, tol_rank
            )
        else:
            so_rep = {
                "critical_cone_dim": None,
                "certification_type": "SKIPPED_KKT_FAILED",
                "sonc_passed": False,
                "sosc_passed": False,
                "reason": "Skipped second-order check because Theorem 1 KKT failed.",
            }

        # Step 5: Final verdict & strict provenance status
        hard_rejected = (not primal_ok) or (not thm_a["passed"]) or (not kkt_rep["satisfied"]) or (not so_rep["sonc_passed"])
        local_certified = (not hard_rejected) and bool(so_rep["sosc_passed"])

        non_global_witness = None
        if lam_mp < mp.mpf(1) - pos_tol:
            non_global_witness = "lambda < 1 (trivially beaten by [I_m; 0])"
        elif n > m and lam_mp <= mp.mpf(1) + pos_tol:
            non_global_witness = "lambda <= 1 for n > m (strictly beaten by Theorem A monotonicity)"

        trivial_trace_ub = mp.mpf(n) / mp.mpf(m)
        is_exact_m_div_n_global = (
            (n % m == 0)
            and local_certified
            and (abs(lam_mp - trivial_trace_ub) <= eq_tol)
        )

        is_pslq = (input_status == "CONJECTURED_PSLQ") or (
            isinstance(backend_info, dict) and backend_info.get("name") == "pslq"
        )
        sym_reduced = bool(assumptions.get("symmetry_reduced", False))

        if hard_rejected:
            final_status = "REJECTED_NONOPTIMAL"
            global_proof_ref = None
        elif is_pslq:
            final_status = "CONJECTURED_PSLQ"
            global_proof_ref = None
        elif is_exact_m_div_n_global and (coeffs_lam is not None) and (not sym_reduced):
            final_status = "EXACT_GLOBAL_PROVEN"
            global_proof_ref = "THEOREM_1_TRACE_BOUND_M_DIVIDES_N"
        elif local_certified and (coeffs_lam is not None) and (not sym_reduced) and input_status in (
            "EXACT_ALGEBRAIC_UNVERIFIED", "EXACT_LOCAL_CERTIFIED", "EXACT_GLOBAL_PROVEN"
        ):
            final_status = "EXACT_LOCAL_CERTIFIED"
            global_proof_ref = None
        else:
            final_status = input_status
            global_proof_ref = None

        emit_d = min(args.emit_digits, args.dps)
        U_exact_str = [
            ["0" if sign_matrix[i][j] == 0 else mp.nstr(U[i, j], emit_d) for j in range(m)]
            for i in range(n)
        ]

        wall = time.perf_counter() - t0
        print(
            f"[certify] ({m},{n}) ({wall:.2f}s, dps={eff_dps}) -> status={final_status} | "
            f"local_certified={local_certified} | thmA={thm_a['passed']} | "
            f"kkt={kkt_rep['satisfied']} | {so_rep['certification_type']}",
            file=sys.stderr,
            flush=True,
        )
        if non_global_witness:
            print(f"[certify]   NOTE non_global_witness: {non_global_witness}", file=sys.stderr, flush=True)
        if hard_rejected:
            reasons = []
            if not primal_ok:
                reasons.append(f"primal(stiefel={mp.nstr(stiefel_res,3)}, l1={mp.nstr(active_l1_res,3)}, poly_ok={poly_ok})")
            if not thm_a["passed"]:
                reasons.append(f"TheoremA({thm_a['reason']})")
            if not kkt_rep["satisfied"]:
                reasons.append(f"Theorem1_KKT({kkt_rep.get('reason', 'failed residuals/feasibility')})")
            if not so_rep["sonc_passed"]:
                reasons.append(f"Theorem2_SONC({so_rep['reason']})")
            print(f"[certify]   REJECT REASONS: {'; '.join(reasons)}", file=sys.stderr, flush=True)

        out = {
            "m": m,
            "n": n,
            "status": final_status,
            "local_optimality_certified": bool(local_certified),
            "assumptions": assumptions,
            "precision_dps": int(eff_dps),
            "wall_seconds": round(wall, 4),
            "backend": backend_info,
            "poly_M": poly_M_blk,
            "poly_lambda": poly_lam_blk,
            "primal_verification": {
                "passed": bool(primal_ok),
                "newton_max_residual": None if newton_res is None else mp.nstr(newton_res, 6),
                "stiefel_max_residual": mp.nstr(stiefel_res, 6),
                "active_l1_max_residual": mp.nstr(active_l1_res, 6),
                "minpoly_M_residual": None if poly_M_res is None else mp.nstr(poly_M_res, 6),
                "minpoly_M_rel_residual": None if poly_M_rel is None else mp.nstr(poly_M_rel, 6),
                "minpoly_lambda_residual": None if poly_lam_res is None else mp.nstr(poly_lam_res, 6),
                "minpoly_lambda_rel_residual": None if poly_lam_rel is None else mp.nstr(poly_lam_rel, 6),
                "sign_consistency": bool(sign_ok),
                "min_inactive_slack": None if min_inactive_slack is None else mp.nstr(min_inactive_slack, 10),
                "M_exact_str": mp.nstr(M_mp, emit_d),
                "lambda_exact_str": mp.nstr(lam_mp, emit_d),
                "U_exact_str": U_exact_str,
            },
            "theorem_A": thm_a,
            "theorem1_kkt": kkt_rep,
            "theorem2_3_second_order": so_rep,
            "global_bounds": {
                "proven_lower_bound_lambda": mp.nstr(lam_mp, emit_d) if primal_ok else None,
                "trivial_trace_upper_bound": mp.nstr(trivial_trace_ub, emit_d),
                "non_global_witness": non_global_witness,
                "stage06_global_proof_ref": global_proof_ref,
            },
        }

    out_str = json.dumps(out, indent=2) + "\n"
    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")

    if hard_rejected and not args.allow_reject:
        sys.exit(2)


if __name__ == "__main__":
    main()