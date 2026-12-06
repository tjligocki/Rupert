#!/usr/bin/env python3
"""
find_opt.py — Multi-start Stiefel manifold optimizer for the Generalized
Prince Rupert Problem:

    M*(m, n) = min_{U in V_m(R^n)} max_{1 <= i <= n} ||u_i||_1,
    f(m, n)  = 1 / M*(m, n),   lambda*(m, n) = f(m, n)^2 = 1 / M*(m, n)^2.

Default engine (`--method auto` / `riemannian`) uses a two-phase O(n m^2)
algorithm designed to scale smoothly from small dimensions up to (25, 50)
without dense O((mn)^3) SLSQP bottlenecks or smooth-approximation floor drift:

  Phase 1 — Riemannian Smooth-Max L-BFGS on V_m(R^n):
    Minimizes the doubly-smoothed minimax objective
        F_{eps, beta}(U) = (1/beta) log( (1/n) sum_i exp(beta * r_i(U)) ),
        r_i(U) = sum_j (sqrt(U_{ij}^2 + eps^2) - eps),
    directly on the Stiefel manifold using Euclidean-metric tangent projection,
    second-order polar retraction (via m x m symmetric eigendecomposition),
    projected vector transport with cautious curvature filtering, and a
    scale-invariant (beta, eps) homotopy continuation schedule.

  Phase 2 — Exact Nonsmooth Trust-Region Tangent-SLP Active-Set Polish:
    Solves the exact first-order minimax LP over the tangent space T_U V_m(R^n)
        min_{Delta in T_U, ||Delta||_inf <= r_k} max_i ||(U + Delta)_i||_1
    using sparse CSC matrices in SciPy's HiGHS LP solver (splitting ONLY
    near-zero entries |U_{ij}| <= 1.5*r_k so fixed-sign entries require zero
    auxiliary variables), followed by exact polar retraction onto V_m(R^n) and
    monotone trust-region acceptance. On Regime A sharp vertices (C(U*) = {0}),
    this snaps from ~1e-4 to machine precision (~1e-15) quadratically in ~4-8
    sparse LP solves with zero smoothing bias—eliminating tiny-Delta stalling
    at m >= 12.

Also retains `--method slsqp` (split-variable epigraph SLSQP with analytical
Jacobians) for exact A/B benchmarking and `--method hybrid` (Riemannian +
optional SLSQP verification when SLP exits with nonzero first-order gap).

Strict schema compatibility:
  - Outputs JSON to stdout (or --out FILE) matching `survey_local.py`,
    `build_ideal.py`, `inspect_rupert.py`, and `audit_table.py`.
  - Automatically pins single-threaded BLAS/OpenMP/Accelerate defaults before
    importing NumPy/SciPy to prevent thread oversubscription under --workers.
"""

import os

# Pin BLAS/OpenMP/Accelerate thread counts before importing NumPy/SciPy so
# ProcessPoolExecutor workers never oversubscribe CPU cores.
for _blas_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "BLIS_NUM_THREADS",
    "GOTO_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_blas_var, "1")

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
from pathlib import Path
import sys
import time

import numpy as np
from scipy.optimize import linprog, minimize
from scipy.sparse import csc_matrix


# ---------------------------------------------------------------------------
# Stiefel manifold geometry primitives: V_m(R^n) = {U : U^T U = I_m}
# ---------------------------------------------------------------------------

def haar_stiefel_sample(n, m, rng):
    """
    Draw a Haar-uniform random orthonormal matrix U in V_m(R^n) via QR
    factorization of an i.i.d. N(0, 1) matrix with positive R-diagonal sign
    correction (Mezzadri 2007).
    """
    A = rng.standard_normal((n, m))
    Q, R = np.linalg.qr(A, mode="reduced")
    d = np.diag(R)
    signs = np.where(d >= 0.0, 1.0, -1.0)
    Q = Q * signs[np.newaxis, :]
    return Q


def tangent_project(U, Z):
    """
    Euclidean-metric orthogonal projection onto T_U V_m(R^n):
        P_U(Z) = Z - U * sym(U^T Z).
    Cost: O(n m^2).
    """
    UtZ = U.T @ Z
    sym = 0.5 * (UtZ + UtZ.T)
    return Z - U @ sym


def polar_retract(U, Z=None):
    """
    Second-order polar retraction R_U(Z) = (U + Z)((U + Z)^T (U + Z))^{-1/2}
    onto V_m(R^n), computed via an m x m symmetric eigendecomposition (with
    automatic thin-SVD fallback if W is near-singular).
    If Z is None, projects U itself onto V_m(R^n).
    """
    W = U if Z is None else (U + Z)
    G = W.T @ W
    G = 0.5 * (G + G.T)
    evals, evecs = np.linalg.eigh(G)
    max_ev = float(evals[-1]) if evals.size > 0 else 0.0
    if max_ev <= 0.0 or float(evals[0]) <= 1e-12 * max(1.0, max_ev):
        u_s, _, vt_s = np.linalg.svd(W, full_matrices=False)
        return u_s @ vt_s
    inv_sqrt = (evecs * (1.0 / np.sqrt(evals))) @ evecs.T
    return W @ inv_sqrt


def exact_rupert_M(U):
    """Compute the exact nonsmooth Rupert objective M(U) = max_i ||u_i||_1."""
    return float(np.max(np.sum(np.abs(U), axis=1)))


def stiefel_ortho_residual(U):
    """Compute max_{p,q} |(U^T U - I_m)_{pq}|."""
    m = U.shape[1]
    return float(np.max(np.abs(U.T @ U - np.eye(m))))


# ---------------------------------------------------------------------------
# Phase 1: Doubly-Smoothed Minimax Objective & Riemannian L-BFGS Continuation
# ---------------------------------------------------------------------------

def smooth_max_val_and_grad(U, beta, eps):
    """
    Evaluate the doubly-smoothed minimax objective and its Euclidean gradient:
        r_i(U) = sum_j (sqrt(U_{ij}^2 + eps^2) - eps),
        F(U)   = r_max + (1/beta) * log( (1/n) * sum_i exp(beta * (r_i - r_max)) ),
        G_{ij} = w_i * U_{ij} / sqrt(U_{ij}^2 + eps^2),
    where w_i are the softmax row weights (sum_i w_i = 1).
    Cost: O(n m).
    """
    n = U.shape[0]
    sq = np.sqrt(U * U + eps * eps)
    r = np.sum(sq - eps, axis=1)
    r_max = float(np.max(r))

    shifted = beta * (r - r_max)
    # Clip extreme negative exponents cleanly (zero underflow warnings)
    exp_s = np.exp(np.maximum(shifted, -700.0))
    sum_exp = float(np.sum(exp_s))
    val = r_max + (math.log(sum_exp) - math.log(n)) / beta

    w = exp_s / sum_exp
    grad = (w[:, np.newaxis] * U) / sq
    return val, grad


def riemannian_lbfgs_stage(
    U_init,
    beta,
    eps,
    max_iter=150,
    gtol=1e-7,
    mem=12,
    c1=1e-4,
):
    """
    Run Riemannian L-BFGS with Euclidean metric, polar retraction, projected
    vector transport, cautious curvature filtering, and safeguarded Armijo
    backtracking for a fixed (beta, eps) homotopy stage.
    """
    U = U_init
    f_val, G = smooth_max_val_and_grad(U, beta, eps)
    g = tangent_project(U, G)
    g_norm = float(np.linalg.norm(g))

    S_list = []
    Y_list = []
    rho_list = []

    it_done = 0
    for it in range(max_iter):
        it_done = it
        if g_norm <= gtol:
            break

        # Two-loop L-BFGS recursion in T_U V_m(R^n)
        k_mem = len(S_list)
        q = g.copy()
        alphas = [0.0] * k_mem
        for idx in range(k_mem - 1, -1, -1):
            a = rho_list[idx] * float(np.sum(S_list[idx] * q))
            alphas[idx] = a
            q = q - a * Y_list[idx]

        if k_mem > 0:
            yy = float(np.sum(Y_list[-1] * Y_list[-1]))
            sy = 1.0 / rho_list[-1]
            gamma = (sy / yy) if yy > 1e-30 else 1.0
            gamma = max(1e-8, min(1e3, gamma))
            r_dir = gamma * q
        else:
            r_dir = q

        for idx in range(k_mem):
            b = rho_list[idx] * float(np.sum(Y_list[idx] * r_dir))
            r_dir = r_dir + (alphas[idx] - b) * S_list[idx]

        d = tangent_project(U, -r_dir)
        d_norm = float(np.linalg.norm(d))
        gTd = float(np.sum(g * d))

        # Safeguard descent direction
        if (not math.isfinite(gTd)) or (d_norm <= 1e-30) or (gTd >= -1e-12 * g_norm * d_norm):
            S_list.clear()
            Y_list.clear()
            rho_list.clear()
            d = -g
            d_norm = g_norm
            gTd = -(g_norm * g_norm)
            k_mem = 0

        # Choose well-scaled initial trial step alpha
        if k_mem == 0:
            alpha = min(1.0, 0.5 / max(d_norm, 1e-12))
        else:
            alpha = min(1.0, 2.0 / max(d_norm, 1e-12))

        # Safeguarded quadratic Armijo backtracking along polar retraction
        accepted = False
        U_next = U
        f_next = f_val
        G_next = G
        for _ls in range(24):
            U_try = polar_retract(U, alpha * d)
            f_try, G_try = smooth_max_val_and_grad(U_try, beta, eps)
            if math.isfinite(f_try) and (f_try <= f_val + c1 * alpha * gTd):
                U_next = U_try
                f_next = f_try
                G_next = G_try
                accepted = True
                break
            denom = 2.0 * (f_try - f_val - alpha * gTd)
            if math.isfinite(denom) and denom > 1e-24:
                alpha_q = -(gTd * alpha * alpha) / denom
                alpha = max(0.1 * alpha, min(0.5 * alpha, alpha_q))
            else:
                alpha *= 0.5
            if alpha * d_norm < 1e-15:
                break

        if not accepted:
            if k_mem > 0:
                # Reset L-BFGS curvature memory and retry with steepest descent
                S_list.clear()
                Y_list.clear()
                rho_list.clear()
                continue
            break

        g_next = tangent_project(U_next, G_next)
        step_vec = tangent_project(U_next, alpha * d)
        y_vec = g_next - tangent_project(U_next, g)

        # Transport existing memory to T_{U_next} and drop any pair losing positivity
        if S_list:
            new_S, new_Y, new_rho = [], [], []
            for s_old, y_old in zip(S_list, Y_list):
                st = tangent_project(U_next, s_old)
                yt = tangent_project(U_next, y_old)
                sy_t = float(np.sum(st * yt))
                sn_t = float(np.linalg.norm(st))
                yn_t = float(np.linalg.norm(yt))
                if sy_t > 1e-10 * sn_t * yn_t:
                    new_S.append(st)
                    new_Y.append(yt)
                    new_rho.append(1.0 / sy_t)
            S_list, Y_list, rho_list = new_S, new_Y, new_rho

        # Cautious BFGS update
        sy_new = float(np.sum(step_vec * y_vec))
        sn_new = float(np.linalg.norm(step_vec))
        yn_new = float(np.linalg.norm(y_vec))
        if sy_new > 1e-10 * sn_new * yn_new:
            S_list.append(step_vec)
            Y_list.append(y_vec)
            rho_list.append(1.0 / sy_new)
            if len(S_list) > mem:
                S_list.pop(0)
                Y_list.pop(0)
                rho_list.pop(0)

        rel_drop = abs(f_val - f_next) / max(1.0, abs(f_val))
        U, f_val, G, g = U_next, f_next, G_next, g_next
        g_norm = float(np.linalg.norm(g))
        if rel_drop < 1e-13 and sn_new < 1e-12:
            break

    return U, f_val, g_norm, it_done


def run_riemannian_continuation(U0, mem=12):
    """
    Scale-invariant 7-stage (beta, eps) homotopy continuation via Riemannian
    L-BFGS on V_m(R^n). Scales beta and eps by sqrt(q) so dimensionless
    sharpness is uniform across all q = floor(n / m), reaching eps ~ 2e-7
    so tiny-Delta regimes (m >= 12) enter Phase 2 inside the vertex basin.
    """
    n, m = U0.shape
    q = max(1, n // m)
    sq_q = math.sqrt(float(q))

    # (beta_rel, eps_rel, max_iter, gtol)
    schedule = (
        (20.0,      1.0e-2,  80, 1e-4),
        (100.0,     2.0e-3, 100, 5e-5),
        (500.0,     4.0e-4, 120, 2e-5),
        (2500.0,    8.0e-5, 140, 1e-5),
        (15000.0,   1.5e-5, 150, 5e-6),
        (100000.0,  2.0e-6, 150, 2e-6),
        (500000.0,  2.0e-7, 150, 1e-6),
    )

    U = U0
    total_iters = 0
    for beta_rel, eps_rel, max_it, gtol in schedule:
        beta = beta_rel * sq_q
        eps = eps_rel / sq_q
        U, _fval, _gn, it_used = riemannian_lbfgs_stage(
            U, beta=beta, eps=eps, max_iter=max_it, gtol=gtol, mem=mem
        )
        total_iters += it_used

    return U, total_iters


# ---------------------------------------------------------------------------
# Phase 2: Exact Nonsmooth Trust-Region Tangent-SLP Active-Set Polish
# ---------------------------------------------------------------------------

def solve_tangent_slp_step(U, M0, r_tr, rhs_curv=None):
    """
    Solve the exact first-order minimax LP on the tangent space T_U V_m(R^n)
    using a DIMENSIONLESS r_tr-SCALED, ZERO-EXTRA-ROW split-variable LP:

      Let Delta_hat = Delta / r_tr in [-1, 1]^{n x m} and tau_hat = (t - M0) / r_tr.
      - Fixed-sign entries F = {(i, j) : |U_{ij}| > r_tr}:
            d_hat_e = Delta_{ij} / r_tr in [-1, 1].
      - Near-zero entries Z = {(i, j) : |U_{ij}| <= r_tr}:
            u_hat_e = U_{ij} / r_tr in [-1, 1],
            p_hat_e in [0, 1 + u_hat_e], q_hat_e in [0, 1 - u_hat_e],
            p_hat_e - q_hat_e = u_hat_e + Delta_hat_{ij}.

    When `rhs_curv` (an m x m symmetric matrix, e.g. -Delta1^T Delta1) is
    supplied, solves the exact Second-Order Correction (SOC) LP enforcing
        U^T Delta + Delta^T U = rhs_curv,
    canceling the O(r_tr^2) Stiefel retraction error to O(r_tr^3) and
    eliminating the Maratos effect on curved tiny-Delta valleys.

    Returns (ok, Delta_mat, t_opt) where ok=True iff HiGHS succeeded.
    """
    n, m = U.shape
    abs_U = np.abs(U)
    near_zero = abs_U <= r_tr
    fixed_mask = ~near_zero

    fx_i, fx_j = np.nonzero(fixed_mask)
    nz_i, nz_j = np.nonzero(near_zero)
    n_f = int(fx_i.size)
    n_z = int(nz_i.size)

    # Variable layout: [d_hat_0..d_hat_{n_f-1}, p_hat_0..p_hat_{n_z-1}, q_hat_0..q_hat_{n_z-1}, tau_hat]
    n_var = n_f + 2 * n_z + 1
    p_off = n_f
    q_off = n_f + n_z
    t_col = n_f + 2 * n_z

    col_of_f = np.full((n, m), -1, dtype=np.int32)
    if n_f > 0:
        col_of_f[fx_i, fx_j] = np.arange(n_f, dtype=np.int32)
    col_of_z = np.full((n, m), -1, dtype=np.int32)
    if n_z > 0:
        col_of_z[nz_i, nz_j] = np.arange(n_z, dtype=np.int32)

    # Prune exact/sub-1e-15 entries consistently on both LHS and RHS of tangency
    nz_u_tol = 1e-15
    U_pruned = np.where(abs_U > nz_u_tol, U, 0.0)
    U_z_hat = np.where(near_zero, U / r_tr, 0.0)
    G_shift = U_pruned.T @ U_z_hat
    G_rhs = G_shift + G_shift.T
    if rhs_curv is not None:
        G_rhs = G_rhs + (rhs_curv / r_tr)

    n_eq = m * (m + 1) // 2
    eq_rows = []
    eq_cols = []
    eq_vals = []
    b_eq = np.empty(n_eq, dtype=np.float64)

    def _append_u_dot_col(eq_r, u_vec, target_col):
        """Add sum_i u_vec[i] * Delta_tilde_hat[i, target_col] for nonzero u_vec."""
        idx_u = np.nonzero(u_vec)[0]
        if idx_u.size == 0:
            return
        vals_u = u_vec[idx_u]

        f_ids = col_of_f[idx_u, target_col]
        m_f = f_ids >= 0
        if np.any(m_f):
            cnt_f = int(np.sum(m_f))
            eq_rows.append(np.full(cnt_f, eq_r, dtype=np.int32))
            eq_cols.append(f_ids[m_f])
            eq_vals.append(vals_u[m_f])

        z_ids = col_of_z[idx_u, target_col]
        m_z = z_ids >= 0
        if np.any(m_z):
            z_sel = z_ids[m_z]
            v_sel = vals_u[m_z]
            cnt_z = int(z_sel.size)
            eq_rows.append(np.full(2 * cnt_z, eq_r, dtype=np.int32))
            eq_cols.append(np.concatenate([p_off + z_sel, q_off + z_sel]))
            eq_vals.append(np.concatenate([v_sel, -v_sel]))

    eq_r = 0
    for p in range(m):
        _append_u_dot_col(eq_r, U_pruned[:, p], p)
        b_eq[eq_r] = 0.5 * G_rhs[p, p]
        eq_r += 1
        for q_c in range(p + 1, m):
            _append_u_dot_col(eq_r, U_pruned[:, p], q_c)
            _append_u_dot_col(eq_r, U_pruned[:, q_c], p)
            b_eq[eq_r] = G_rhs[p, q_c]
            eq_r += 1

    if eq_vals:
        A_eq = csc_matrix(
            (np.concatenate(eq_vals), (np.concatenate(eq_rows), np.concatenate(eq_cols))),
            shape=(n_eq, n_var),
        )
    else:
        A_eq = csc_matrix((n_eq, n_var), dtype=np.float64)

    # --- Build scaled row l1 inequalities (keeping only potentially active rows) ---
    row_l1 = np.sum(abs_U, axis=1)
    slack_scaled = np.maximum(0.0, (M0 - row_l1) / r_tr)
    z_l1_hat = np.sum(np.abs(U_z_hat), axis=1)
    active_cand = slack_scaled <= (2.0 * float(m) + 1.0)
    act_rows = np.nonzero(active_cand)[0]
    n_ub = int(act_rows.size)

    row_to_ub = np.full(n, -1, dtype=np.int32)
    row_to_ub[act_rows] = np.arange(n_ub, dtype=np.int32)

    ub_rows = []
    ub_cols = []
    ub_vals = []

    if n_f > 0:
        ub_f = row_to_ub[fx_i]
        keep_f = ub_f >= 0
        if np.any(keep_f):
            fx_signs = np.where(U[fx_i[keep_f], fx_j[keep_f]] >= 0.0, 1.0, -1.0)
            ub_rows.append(ub_f[keep_f])
            ub_cols.append(np.nonzero(keep_f)[0].astype(np.int32))
            ub_vals.append(fx_signs)

    if n_z > 0:
        ub_z = row_to_ub[nz_i]
        keep_z = ub_z >= 0
        if np.any(keep_z):
            z_sel = np.nonzero(keep_z)[0].astype(np.int32)
            r_sel = ub_z[keep_z]
            ones_z = np.ones(z_sel.size, dtype=np.float64)
            ub_rows.extend([r_sel, r_sel])
            ub_cols.extend([p_off + z_sel, q_off + z_sel])
            ub_vals.extend([ones_z, ones_z])

    ub_idx = np.arange(n_ub, dtype=np.int32)
    ub_rows.append(ub_idx)
    ub_cols.append(np.full(n_ub, t_col, dtype=np.int32))
    ub_vals.append(np.full(n_ub, -1.0, dtype=np.float64))

    A_ub = csc_matrix(
        (np.concatenate(ub_vals), (np.concatenate(ub_rows), np.concatenate(ub_cols))),
        shape=(n_ub, n_var),
    )
    b_ub = slack_scaled[act_rows] + z_l1_hat[act_rows]

    c = np.zeros(n_var, dtype=np.float64)
    c[t_col] = 1.0

    lb = np.empty(n_var, dtype=np.float64)
    ub = np.empty(n_var, dtype=np.float64)
    if n_f > 0:
        lb[:n_f] = -1.0
        ub[:n_f] = 1.0
    if n_z > 0:
        u_hat_nz = U[nz_i, nz_j] / r_tr
        lb[p_off:q_off] = 0.0
        ub[p_off:q_off] = np.maximum(0.0, 1.0 + u_hat_nz)
        lb[q_off:t_col] = 0.0
        ub[q_off:t_col] = np.maximum(0.0, 1.0 - u_hat_nz)
    lb[t_col] = -float(m + 1)
    ub[t_col] = float(m + 1) if (rhs_curv is not None) else 1e-6
    bounds = np.column_stack([lb, ub])

    res = linprog(
        c,
        A_ub=A_ub,
        b_ub=b_ub,
        A_eq=A_eq,
        b_eq=b_eq,
        bounds=bounds,
        method="highs",
        options={
            "presolve": True,
            "time_limit": 5.0,
        },
    )
    if (not res.success) or (res.x is None):
        return False, None, M0

    x = res.x
    Delta = np.zeros((n, m), dtype=np.float64)
    if n_f > 0:
        Delta[fx_i, fx_j] = r_tr * x[:n_f]
    if n_z > 0:
        Delta[nz_i, nz_j] = r_tr * (x[p_off:q_off] - x[q_off:t_col]) - U[nz_i, nz_j]
    tau_opt = float(x[t_col])
    t_opt = M0 + r_tr * tau_opt
    return True, Delta, t_opt


def polish_trust_region_slp(U_init, max_iter=80, pred_tol=1e-14, init_r_tr=None, max_wall_s=30.0):
    """
    Phase 2: Exact nonsmooth Trust-Region Tangent-SLP polish on V_m(R^n) with
    quadratic Newton-SLP Stiefel feasibility restoration.

    When direct polar retraction fails due to the Maratos effect on curved
    tiny-Delta valleys, applies up to 3 Newton-on-Stiefel restoration LPs at
    the current point W:
        W^T d + d^T W = -(W^T W - I_m),  ||d||_inf <= r_rest = O(||d_norm||_inf),
    minimizing max_i ||(W + d)_i||_1. Stiefel feasibility contracts quadratically
    (1e-4 -> 1e-8 -> 1e-16) while rebalancing active rows, enabling large curved
    strides directly into sharp vertices.
    """
    t0 = time.perf_counter()
    U = polar_retract(U_init)
    m = U.shape[1]
    eye_m = np.eye(m, dtype=np.float64)
    M_cur = exact_rupert_M(U)
    r_tr = min(0.02, 0.1 * M_cur) if init_r_tr is None else float(init_r_tr)
    last_gap = M_cur
    iters = 0

    for it in range(max_iter):
        if max_wall_s is not None and (time.perf_counter() - t0) > max_wall_s:
            break
        iters = it + 1
        if r_tr < 1e-14:
            break

        ok, Delta, t_opt = solve_tangent_slp_step(U, M_cur, r_tr)
        if not ok:
            r_tr *= 0.25
            continue

        pred = max(0.0, M_cur - t_opt)
        step_inf = float(np.max(np.abs(Delta)))
        slope_gap = pred / r_tr
        last_gap = pred if (step_inf < 0.5 * r_tr) else slope_gap

        # Numerical Theorem 1 KKT certificate: stop only when step is interior with
        # tiny drop, OR unit-ball directional slope is at machine zero.
        if step_inf <= 1e-15:
            break
        if pred <= pred_tol * max(1.0, M_cur) and (step_inf < 0.5 * r_tr or slope_gap <= 1e-12):
            break

        # 1. Direct trial retraction along first-order tangent step
        U_try = polar_retract(U, Delta)
        M_try = exact_rupert_M(U_try)
        ared = M_cur - M_try
        rho = (ared / pred) if pred > 0.0 else -1.0

        if ared > 0.0 and rho >= 0.05:
            U = U_try
            M_cur = M_try
            if rho > 0.75 and step_inf >= 0.75 * r_tr:
                r_tr = min(0.25, 2.0 * r_tr)
            elif rho < 0.25:
                r_tr = max(1e-14, 0.5 * r_tr)
            elif step_inf < 0.25 * r_tr:
                r_tr = max(1e-14, min(r_tr, max(2.5 * step_inf, 0.25 * r_tr)))
            continue

        # 2. Quadratic Newton-SLP Stiefel feasibility restoration on W = U + Delta:
        #    solves W^T d + d^T W = -(W^T W - I_m) with ||d||_inf <= O(||d_norm||)
        #    so Stiefel error contracts quadratically (r^2 -> r^4 -> r^8) while
        #    keeping all active row l1-norms balanced.
        best_M = M_try if (ared > 0.0) else M_cur
        best_U = U_try if (ared > 0.0) else None
        W = U + Delta
        restored_W = None

        for _rk in range(3):
            G_W = W.T @ W
            R_W = G_W - eye_m
            err_R = float(np.max(np.abs(R_W)))
            if err_R <= 1e-14 or err_R > 0.25:
                break

            try:
                # Exact minimum-norm normal correction: W^T d_norm + d_norm^T W = -R_W
                d_norm = -0.5 * (W @ np.linalg.solve(G_W, R_W))
            except np.linalg.LinAlgError:
                break
            d_norm_inf = float(np.max(np.abs(d_norm)))
            if d_norm_inf <= 1e-15 or d_norm_inf > 0.35 * r_tr:
                break

            r_rest = min(0.45 * r_tr, max(12.0 * d_norm_inf, 1e-12))
            M_W = exact_rupert_M(W)
            ok_r, d_r, _t_r = solve_tangent_slp_step(W, M_W, r_rest, rhs_curv=-R_W)
            if (not ok_r) or (d_r is None):
                break

            W_next = W + d_r
            err_next = float(np.max(np.abs(W_next.T @ W_next - eye_m)))

            U_cand = polar_retract(W_next)
            M_cand = exact_rupert_M(U_cand)
            if M_cand < best_M - 1e-15 * max(1.0, M_cur):
                best_M = M_cand
                best_U = U_cand
            if err_next < 0.75 * err_R:
                W = W_next
                restored_W = W_next
                if (M_cur - best_M) >= 0.25 * pred:
                    break
            else:
                break

        if best_U is not None and (M_cur - best_M) > 0.0:
            ared_r = M_cur - best_M
            rho_r = (ared_r / pred) if pred > 0.0 else 0.0
            U = best_U
            M_cur = best_M
            if rho_r > 0.5 and step_inf >= 0.75 * r_tr:
                r_tr = min(0.25, 1.5 * r_tr)
            elif rho_r < 0.1:
                r_tr = max(1e-14, 0.5 * r_tr)
            continue

        # 3. Fallback: curved/linear backtracking + trust-region shrink
        d_quad = (restored_W - (U + Delta)) if (restored_W is not None) else None
        best_alpha = 0.0
        for alpha in (0.5, 0.25, 0.125, 0.0625):
            step_a = (alpha * Delta + (alpha * alpha) * d_quad) if (d_quad is not None) else (alpha * Delta)
            U_bt = polar_retract(U, step_a)
            M_bt = exact_rupert_M(U_bt)
            if M_bt < best_M - 1e-15 * max(1.0, M_cur):
                best_M = M_bt
                best_U = U_bt
                best_alpha = alpha
            elif best_U is not None and M_bt > best_M:
                break
        if best_U is not None:
            U = best_U
            M_cur = best_M
            r_tr = max(1e-14, min(r_tr, max(2.0 * best_alpha * step_inf, 0.125 * r_tr)))
        else:
            r_tr = min(0.25 * r_tr, 0.5 * step_inf) if step_inf > 0.0 else (0.25 * r_tr)

    return U, M_cur, last_gap, iters


# ---------------------------------------------------------------------------
# Legacy Split-Variable Epigraph SLSQP (for --method slsqp / hybrid)
# ---------------------------------------------------------------------------

def solve_epigraph_slsqp(U0, maxiter=500, ftol=1e-12):
    """
    Split-variable epigraph SLSQP on V_m(R^n):
      x = [P.ravel(), N.ravel(), M] with P >= 0, N >= 0, U = P - N,
      min M  s.t.  M - sum_j (P_{ij} + N_{ij}) >= 0,  U^T U = I_m.
    Retained for direct A/B benchmarking against the Riemannian solver.
    """
    n, m = U0.shape
    nm = n * m
    n_var = 2 * nm + 1
    n_eq = m * (m + 1) // 2

    P0 = np.maximum(U0, 0.0)
    N0 = np.maximum(-U0, 0.0)
    M0 = exact_rupert_M(U0)
    x0 = np.empty(n_var, dtype=np.float64)
    x0[:nm] = P0.ravel()
    x0[nm : 2 * nm] = N0.ravel()
    x0[-1] = M0

    def obj(x):
        return float(x[-1])

    grad_obj = np.zeros(n_var, dtype=np.float64)
    grad_obj[-1] = 1.0

    # Linear inequality Jacobian: M - sum_j (P_{ij} + N_{ij}) >= 0
    J_ineq = np.zeros((n, n_var), dtype=np.float64)
    for i in range(n):
        J_ineq[i, i * m : (i + 1) * m] = -1.0
        J_ineq[i, nm + i * m : nm + (i + 1) * m] = -1.0
        J_ineq[i, -1] = 1.0

    def ineq_fun(x):
        P = x[:nm].reshape((n, m))
        N = x[nm : 2 * nm].reshape((n, m))
        return x[-1] - np.sum(P + N, axis=1)

    def ineq_jac(_x):
        return J_ineq

    triu_p, triu_q = np.triu_indices(m)
    eye_triu = (triu_p == triu_q).astype(np.float64)

    def eq_fun(x):
        U = (x[:nm] - x[nm : 2 * nm]).reshape((n, m))
        G = U.T @ U
        return G[triu_p, triu_q] - eye_triu

    def eq_jac(x):
        U = (x[:nm] - x[nm : 2 * nm]).reshape((n, m))
        J = np.zeros((n_eq, n_var), dtype=np.float64)
        r_idx = 0
        for p in range(m):
            # Diagonal (p, p)
            cols_p = np.arange(n) * m + p
            v = 2.0 * U[:, p]
            J[r_idx, cols_p] = v
            J[r_idx, nm + cols_p] = -v
            r_idx += 1
            for q_c in range(p + 1, m):
                cols_q = np.arange(n) * m + q_c
                J[r_idx, cols_q] = U[:, p]
                J[r_idx, cols_p] = U[:, q_c]
                J[r_idx, nm + cols_q] = -U[:, p]
                J[r_idx, nm + cols_p] = -U[:, q_c]
                r_idx += 1
        return J

    bounds = [(0.0, None)] * n_var
    res = minimize(
        obj,
        x0,
        jac=lambda _x: grad_obj,
        method="SLSQP",
        bounds=bounds,
        constraints=(
            {"type": "ineq", "fun": ineq_fun, "jac": ineq_jac},
            {"type": "eq", "fun": eq_fun, "jac": eq_jac},
        ),
        options={"maxiter": maxiter, "ftol": ftol, "disp": False},
    )

    U_raw = (res.x[:nm] - res.x[nm : 2 * nm]).reshape((n, m))
    U = polar_retract(U_raw)
    M_val = exact_rupert_M(U)
    return U, M_val, bool(res.success)


# ---------------------------------------------------------------------------
# Single-restart worker (top-level picklable for ProcessPoolExecutor)
# ---------------------------------------------------------------------------

def _run_one_restart(task):
    """
    Execute one optimization restart (either Haar-random or seeded U0).
    Returns a compact result dict.
    """
    restart_id, m, n, seed_int, method, lbfgs_mem, slp_max_iter, seed_U = task
    t0 = time.perf_counter()

    if seed_U is not None:
        U0 = polar_retract(np.array(seed_U, dtype=np.float64))
    else:
        rng = np.random.default_rng(seed_int)
        U0 = haar_stiefel_sample(n, m, rng)

    t_p1 = 0.0
    t_p2 = 0.0
    slp_iters = 0
    slp_gap = 0.0
    p1_iters = 0
    ok_flag = True

    if method == "slsqp":
        t_s = time.perf_counter()
        U, M_val, ok_flag = solve_epigraph_slsqp(U0)
        t_p2 = time.perf_counter() - t_s
    else:
        # Phase 1: Riemannian smooth-max L-BFGS continuation
        t_a = time.perf_counter()
        U_p1, p1_iters = run_riemannian_continuation(U0, mem=lbfgs_mem)
        t_p1 = time.perf_counter() - t_a

        # Phase 2: Exact nonsmooth Trust-Region Tangent-SLP active-set polish
        t_b = time.perf_counter()
        U, M_val, slp_gap, slp_iters = polish_trust_region_slp(U_p1, max_iter=slp_max_iter)
        t_p2 = time.perf_counter() - t_b

        # Optional hybrid safeguard if SLP stopped with a large KKT gap on small (m, n)
        if method == "hybrid" and slp_gap > 1e-10 * max(1.0, M_val) and (n * m <= 200):
            U_sq, M_sq, ok_sq = solve_epigraph_slsqp(U, maxiter=250, ftol=1e-13)
            if ok_sq and M_sq < M_val:
                U, M_val = U_sq, M_sq

    ortho_res = stiefel_ortho_residual(U)
    lam_val = 1.0 / (M_val * M_val) if M_val > 0.0 else 0.0
    converged = bool(
        ok_flag
        and math.isfinite(M_val)
        and M_val > 0.0
        and ortho_res < 1e-8
    )

    # Row l2-norm fingerprint invariant under B_n x B_m signed permutations
    row_l2_sig = np.sort(np.linalg.norm(U, axis=1))

    return {
        "restart_id": restart_id,
        "seeded_init": seed_U is not None,
        "converged": converged,
        "M_float": float(M_val),
        "lambda_float": float(lam_val),
        "ortho_residual": float(ortho_res),
        "slp_kkt_gap": float(slp_gap),
        "p1_iters": int(p1_iters),
        "slp_iters": int(slp_iters),
        "t_p1": float(t_p1),
        "t_p2": float(t_p2),
        "wall_s": float(time.perf_counter() - t0),
        "row_l2_sig": row_l2_sig,
        "U": U,
    }


# ---------------------------------------------------------------------------
# B_n x B_m-invariant clustering & optional seed loader
# ---------------------------------------------------------------------------

def cluster_results(results, lam_tol=1e-7, sig_tol=5e-4):
    """
    Cluster converged restarts into distinct local-optimum basins using
    (lambda_float, sorted row l2-norm fingerprint), both strictly invariant
    under hyperoctahedral B_n x B_m signed permutations.
    """
    valid = [r for r in results if r["converged"]]
    # Process in ascending M (descending lambda) so cluster centers start sharp
    valid.sort(key=lambda r: r["M_float"])

    clusters = []
    for r in valid:
        lam_r = r["lambda_float"]
        sig_r = r["row_l2_sig"]
        matched = None
        for cl in clusters:
            lam_c = cl["lambda_float"]
            if abs(lam_r - lam_c) <= lam_tol * max(1.0, abs(lam_c)):
                if float(np.max(np.abs(sig_r - cl["row_l2_sig"]))) <= sig_tol:
                    matched = cl
                    break
        if matched is None:
            clusters.append({
                "hit_count": 0 if r["seeded_init"] else 1,
                "seeded_init": r["seeded_init"],
                "best_restart": r["restart_id"],
                "M_float": r["M_float"],
                "lambda_float": r["lambda_float"],
                "ortho_residual": r["ortho_residual"],
                "slp_kkt_gap": r["slp_kkt_gap"],
                "row_l2_sig": sig_r,
                "U": r["U"],
            })
        else:
            if not r["seeded_init"]:
                matched["hit_count"] += 1
            if r["M_float"] < matched["M_float"]:
                matched["M_float"] = r["M_float"]
                matched["lambda_float"] = r["lambda_float"]
                matched["ortho_residual"] = r["ortho_residual"]
                matched["slp_kkt_gap"] = r["slp_kkt_gap"]
                matched["best_restart"] = r["restart_id"]
                matched["row_l2_sig"] = sig_r
                matched["U"] = r["U"]

    clusters.sort(key=lambda c: (c["M_float"], -c["hit_count"]))
    out = []
    for idx, cl in enumerate(clusters):
        rec = {
            "candidate_id": idx,
            "hit_count": int(cl["hit_count"]),
            "best_restart": int(cl["best_restart"]),
            "M_float": float(cl["M_float"]),
            "lambda_float": float(cl["lambda_float"]),
            "ortho_residual": float(cl["ortho_residual"]),
            "U": [[float(v) for v in row] for row in cl["U"]],
        }
        if cl["seeded_init"]:
            rec["seeded_init"] = True
        out.append(rec)
    return out


def _load_init_matrices(path, m, n):
    """Load one or more seed U matrices (n x m) from a JSON file."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    mats = []
    if isinstance(data, dict):
        if "U" in data and isinstance(data["U"], list):
            mats.append(data["U"])
        elif "candidates" in data and isinstance(data["candidates"], list):
            for c in data["candidates"]:
                if isinstance(c, dict) and isinstance(c.get("U"), list):
                    mats.append(c["U"])
        elif isinstance((data.get("primal_verification") or {}).get("U_exact_str"), list):
            u_str = data["primal_verification"]["U_exact_str"]
            mats.append([[float(v) for v in row] for row in u_str])
    elif isinstance(data, list) and data:
        if isinstance(data[0], list) and data[0] and isinstance(data[0][0], (int, float)):
            mats.append(data)
        else:
            mats.extend(data)

    valid = []
    for mat in mats:
        arr = np.asarray(mat, dtype=np.float64)
        if arr.shape == (n, m):
            valid.append(arr)
    if not valid:
        raise ValueError(f"No valid ({n} x {m}) matrices found in --init-json '{path}'.")
    return valid


# ---------------------------------------------------------------------------
# Main CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Multi-start Riemannian smooth-max L-BFGS + exact sparse tangent-SLP "
            "optimizer on the Stiefel manifold V_m(R^n)."
        )
    )
    parser.add_argument("m", type=int, help="Inner hypercube dimension m (>= 1).")
    parser.add_argument("n", type=int, help="Outer hypercube dimension n (>= m).")
    parser.add_argument(
        "--restarts", type=int, default=50,
        help="Number of random Haar Stiefel restarts (default: 50).",
    )
    parser.add_argument(
        "--workers", type=int, default=1,
        help="Number of parallel worker processes (default: 1).",
    )
    parser.add_argument(
        "--seed", type=int, default=42,
        help="Base RNG seed for deterministic per-restart seeding (default: 42).",
    )
    parser.add_argument(
        "--method", choices=["auto", "riemannian", "slsqp", "hybrid"], default="auto",
        help="Optimization engine: auto/riemannian (default), slsqp (legacy), or hybrid.",
    )
    parser.add_argument(
        "--lbfgs-mem", type=int, default=12,
        help="Riemannian L-BFGS curvature memory size (default: 12).",
    )
    parser.add_argument(
        "--slp-max-iter", type=int, default=80,
        help="Maximum Phase-2 exact tangent-SLP polish iterations per restart (default: 80).",
    )
    parser.add_argument(
        "--final-polish-top", type=int, default=3,
        help="Number of top distinct clusters receiving a deep 200-iter SLP polish before output (default: 3).",
    )
    parser.add_argument(
        "--cluster-tol", type=float, default=1e-7,
        help="Relative lambda clustering tolerance (default: 1e-7).",
    )
    parser.add_argument(
        "--top", type=int, default=50,
        help="Maximum distinct candidates emitted in JSON (0 = all; default: 50).",
    )
    parser.add_argument(
        "--init-json", default=None,
        help="Optional JSON file containing deterministic seed U matrix(es) to polish alongside restarts.",
    )
    parser.add_argument(
        "--out", default="-",
        help="Output JSON path (default: '-' for stdout).",
    )
    parser.add_argument(
        "--quiet", action="store_true",
        help="Suppress stderr diagnostic summary.",
    )
    args = parser.parse_args()

    m, n = args.m, args.n
    if m < 1 or n < m:
        print(f"[find_opt] ERROR: require 1 <= m <= n, got m={m}, n={n}.", file=sys.stderr)
        sys.exit(1)

    eff_method = "riemannian" if args.method == "auto" else args.method

    # Build deterministic per-restart RNG seeds independent of --workers
    ss = np.random.SeedSequence(args.seed)
    child_seeds = [int(cs.generate_state(1, dtype=np.uint64)[0]) for cs in ss.spawn(args.restarts)]

    tasks = []
    for r_id in range(args.restarts):
        tasks.append((
            r_id, m, n, child_seeds[r_id], eff_method, args.lbfgs_mem, args.slp_max_iter, None
        ))

    # Optional deterministic seed matrices appended cleanly with negative restart IDs
    if args.init_json:
        seed_mats = _load_init_matrices(args.init_json, m, n)
        for s_idx, smat in enumerate(seed_mats):
            tasks.append((
                -(s_idx + 1), m, n, 0, eff_method, args.lbfgs_mem, args.slp_max_iter, smat
            ))

    t0 = time.perf_counter()
    last_prog = t0
    workers = max(1, min(args.workers, len(tasks)))
    results = []
    if workers == 1:
        for idx, t in enumerate(tasks, start=1):
            results.append(_run_one_restart(t))
            now = time.perf_counter()
            if (not args.quiet) and (now - last_prog >= 5.0) and idx < len(tasks):
                best_l = max((r["lambda_float"] for r in results if r["converged"]), default=0.0)
                print(
                    f"[find_opt]   ({m},{n}) progress {idx}/{len(tasks)} | "
                    f"best_lam={best_l:.12f} | elapsed={now - t0:.1f}s",
                    file=sys.stderr,
                    flush=True,
                )
                last_prog = now
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            futs = [ex.submit(_run_one_restart, t) for t in tasks]
            done = 0
            for fut in as_completed(futs):
                results.append(fut.result())
                done += 1
                now = time.perf_counter()
                if (not args.quiet) and (now - last_prog >= 5.0) and done < len(tasks):
                    best_l = max((r["lambda_float"] for r in results if r["converged"]), default=0.0)
                    print(
                        f"[find_opt]   ({m},{n}) progress {done}/{len(tasks)} | "
                        f"best_lam={best_l:.12f} | elapsed={now - t0:.1f}s",
                        file=sys.stderr,
                        flush=True,
                    )
                    last_prog = now
    wall_s = time.perf_counter() - t0

    converged_list = [r for r in results if r["converged"]]
    clusters = cluster_results(results, lam_tol=args.cluster_tol)

    # Deep final SLP polish on top winning clusters so curved tiny-Delta valleys
    # (e.g. m >= 12) always snap to machine-precision sharp vertices before output.
    if eff_method != "slsqp" and args.final_polish_top > 0 and clusters:
        n_fp = min(args.final_polish_top, len(clusters))
        for idx in range(n_fp):
            cl = clusters[idx]
            U_c = np.asarray(cl["U"], dtype=np.float64)
            U_p, M_p, gap_p, it_p = polish_trust_region_slp(
                U_c, max_iter=250, pred_tol=1e-15, init_r_tr=1e-2, max_wall_s=20.0
            )
            if M_p <= cl["M_float"] + 1e-15:
                cl["U"] = [[float(v) for v in row] for row in U_p]
                cl["M_float"] = float(M_p)
                cl["lambda_float"] = float(1.0 / (M_p * M_p))
                cl["ortho_residual"] = float(stiefel_ortho_residual(U_p))
                cl["slp_kkt_gap"] = float(gap_p)
                cl["final_polish_iters"] = int(it_p)
        clusters.sort(key=lambda c: (c["M_float"], -c["hit_count"]))
        for idx, cl in enumerate(clusters):
            cl["candidate_id"] = idx
        wall_s = time.perf_counter() - t0

    distinct_total = len(clusters)
    emitted = clusters if (args.top <= 0) else clusters[: args.top]

    mean_p1 = (
        sum(r["t_p1"] for r in results) / len(results) if results else 0.0
    )
    mean_p2 = (
        sum(r["t_p2"] for r in results) / len(results) if results else 0.0
    )
    mean_slp_it = (
        sum(r["slp_iters"] for r in results) / len(results) if results else 0.0
    )
    max_ortho = max((r["ortho_residual"] for r in converged_list), default=0.0)

    payload = {
        "m": m,
        "n": n,
        "search_meta": {
            "restarts": int(args.restarts),
            "converged": int(len(converged_list)),
            "distinct_total": int(distinct_total),
            "wall_seconds": round(wall_s, 4),
            "seed": int(args.seed),
            "method": eff_method,
            "phase1_mean_s": round(mean_p1, 4),
            "phase2_mean_s": round(mean_p2, 4),
            "slp_mean_iters": round(mean_slp_it, 2),
            "max_ortho_residual": float(f"{max_ortho:.3e}"),
        },
        "candidates": emitted,
    }

    if not args.quiet:
        if emitted:
            c0 = emitted[0]
            q, r_rem = divmod(n, m)
            kkt_s = f" kkt_gap={c0['slp_kkt_gap']:.1e}" if "slp_kkt_gap" in c0 else ""
            print(
                f"[find_opt] ({m},{n}) [q={q},r={r_rem}] method={eff_method} | "
                f"R={args.restarts} conv={len(converged_list)} distinct={distinct_total} | "
                f"best_lam={c0['lambda_float']:.12f} (Delta={c0['lambda_float'] - q:.10f}) | "
                f"hits={c0['hit_count']}/{args.restarts} | ortho={c0['ortho_residual']:.1e}{kkt_s} | "
                f"p1={mean_p1:.3f}s p2={mean_p2:.3f}s (slp_it={mean_slp_it:.1f}) | wall={wall_s:.2f}s",
                file=sys.stderr,
                flush=True,
            )
        else:
            print(
                f"[find_opt] ({m},{n}) method={eff_method} | NO CONVERGED RESTARTS (R={args.restarts}, wall={wall_s:.2f}s)",
                file=sys.stderr,
                flush=True,
            )

    out_str = json.dumps(payload, indent=2) + "\n"
    if args.out == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.out).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()