#!/usr/bin/env python3
"""
find_opt.py — Multi-start smooth epigraph SLSQP optimizer on the Stiefel manifold
V_m(R^n) for the Generalized Prince Rupert Problem.

Minimizes M = max_i ||u_i||_1 subject to U^T U = I_m using exact analytical
Jacobians, strict compact-SVD projection onto V_m(R^n), deterministic per-restart
seeding (identical output regardless of --workers), and clustering of distinct
local minima.

Emits clean JSON on stdout (ready to pipe directly into build_ideal.py) and
progress summaries on stderr.
"""

import os

# Avoid BLAS thread oversubscription across multiprocessing workers for small matrices
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def build_ineq_jacobian(n, m):
    """
    Precompute the exact constant Jacobian of the linear inequality constraints:
      1) U_abs - U >= 0                (N rows)
      2) U_abs + U >= 0                (N rows)
      3) M - sum_j U_abs[i, j] >= 0    (n rows)
    where x = [U.ravel(), U_abs.ravel(), M], N = n * m.
    """
    N = n * m
    n_vars = 2 * N + 1
    J = np.zeros((2 * N + n, n_vars), dtype=float)
    idx = np.arange(N)

    # Block 1: U_abs - U >= 0
    J[idx, idx] = -1.0
    J[idx, N + idx] = 1.0

    # Block 2: U_abs + U >= 0
    J[N + idx, idx] = 1.0
    J[N + idx, N + idx] = 1.0

    # Block 3: M - sum_j U_abs[i, j] >= 0
    for i in range(n):
        row = 2 * N + i
        J[row, N + i * m : N + (i + 1) * m] = -1.0
        J[row, 2 * N] = 1.0

    return J


def _make_problem_callables(n, m):
    """Construct objective, Stiefel equality, and linear inequality callables with exact Jacobians."""
    N = n * m
    n_vars = 2 * N + 1
    triu_p, triu_q = np.triu_indices(m)
    n_eq = len(triu_p)

    grad_obj = np.zeros(n_vars, dtype=float)
    grad_obj[2 * N] = 1.0

    J_ineq = build_ineq_jacobian(n, m)

    def obj(x):
        return x[2 * N]

    def jac_obj(x):
        return grad_obj

    def eq_fun(x):
        U = x[:N].reshape((n, m))
        G = U.T @ U - np.eye(m)
        return G[triu_p, triu_q]

    def eq_jac(x):
        U = x[:N].reshape((n, m))
        J = np.zeros((n_eq, n_vars), dtype=float)
        row_offsets = np.arange(n) * m
        for k in range(n_eq):
            p = triu_p[k]
            q = triu_q[k]
            if p == q:
                J[k, row_offsets + p] = 2.0 * U[:, p]
            else:
                J[k, row_offsets + p] = U[:, q]
                J[k, row_offsets + q] = U[:, p]
        return J

    def ineq_fun(x):
        U_flat = x[:N]
        U_abs_flat = x[N : 2 * N]
        M = x[2 * N]
        U_abs = U_abs_flat.reshape((n, m))
        c1 = U_abs_flat - U_flat
        c2 = U_abs_flat + U_flat
        c3 = M - np.sum(U_abs, axis=1)
        return np.concatenate((c1, c2, c3))

    def ineq_jac(x):
        return J_ineq

    cons = [
        {"type": "eq", "fun": eq_fun, "jac": eq_jac},
        {"type": "ineq", "fun": ineq_fun, "jac": ineq_jac},
    ]
    return obj, jac_obj, cons


def _project_stiefel(U):
    """Exact nearest-matrix projection onto V_m(R^n) via compact SVD."""
    u_svd, _, vt_svd = np.linalg.svd(U, full_matrices=False)
    return u_svd @ vt_svd


def _run_worker_batch(task):
    """
    Top-level picklable worker function (safe under macOS/Linux 'spawn').
    Runs a deterministic subset of restart indices and returns raw solutions.
    """
    n, m, restart_indices, base_seed, ftol, maxiter, max_ortho_accept = task
    N = n * m
    obj, jac_obj, cons = _make_problem_callables(n, m)
    results = []

    for r_idx in restart_indices:
        # Deterministic SeedSequence keyed by (base_seed, r_idx): worker-count invariant
        ss = np.random.SeedSequence([base_seed, r_idx])
        rng = np.random.default_rng(ss)

        U0, _ = np.linalg.qr(rng.standard_normal((n, m)))
        U_abs0 = np.abs(U0) + 1e-3
        M0 = float(np.max(np.sum(U_abs0, axis=1))) + 1e-3
        x0 = np.concatenate((U0.ravel(), U_abs0.ravel(), [M0]))

        res = minimize(
            obj,
            x0,
            method="SLSQP",
            jac=jac_obj,
            constraints=cons,
            options={"ftol": ftol, "maxiter": maxiter, "disp": False},
        )

        U_raw = res.x[:N].reshape((n, m))
        raw_ortho = float(np.max(np.abs(U_raw.T @ U_raw - np.eye(m))))
        # Accept converged runs or near-feasible runs that reached tight Stiefel accuracy
        if not res.success and raw_ortho > max_ortho_accept:
            results.append((r_idx, False, None, None, None))
            continue

        U_proj = _project_stiefel(U_raw)
        ortho_res = float(np.max(np.abs(U_proj.T @ U_proj - np.eye(m))))
        M_true = float(np.max(np.sum(np.abs(U_proj), axis=1)))
        results.append((r_idx, True, M_true, ortho_res, U_proj))

    return results


def orient_and_sort_matrix(U, tol_zero=1e-6):
    """
    Apply a clean B_n x B_m signed row/column permutation to U (exact symmetry,
    preserving U^T U = I_m and all row L1 norms):
      1. Sort columns by (number of pure rows desc, sum of |U| desc).
      2. Flip each row's sign so its first entry with |u_ij| >= tol_zero is positive.
      3. Sort rows by (number of nonzeros asc, row L1 norm desc, lexicographic |U| desc).
    """
    n, m = U.shape
    U_c = U.copy()

    nz_mask = np.abs(U_c) >= tol_zero
    row_nnz = np.sum(nz_mask, axis=1)

    # 1. Column ordering
    pure_counts = [
        int(np.sum((row_nnz == 1) & nz_mask[:, j])) for j in range(m)
    ]
    col_l1 = [float(np.sum(np.abs(U_c[:, j]))) for j in range(m)]
    col_order = sorted(
        range(m),
        key=lambda j: (-pure_counts[j], -round(col_l1[j], 5), j),
    )
    U_c = U_c[:, col_order]

    # 2. Row sign orientation (first significant nonzero entry positive)
    for i in range(n):
        for j in range(m):
            if abs(U_c[i, j]) >= tol_zero:
                if U_c[i, j] < 0:
                    U_c[i, :] = -U_c[i, :]
                break

    # 3. Row ordering
    def row_key(i):
        r = U_c[i]
        nnz = int(np.sum(np.abs(r) >= tol_zero))
        l1 = float(np.sum(np.abs(r)))
        pattern = tuple(0 if abs(v) < tol_zero else 1 for v in r)
        mags = tuple(-round(abs(v), 5) for v in r)
        return (nnz, -round(l1, 5), pattern, mags)

    row_order = sorted(range(n), key=row_key)
    U_c = U_c[row_order, :]
    return U_c


def _cluster_signature(U, M):
    """B_n x B_m-invariant numerical fingerprint for clustering distinct local minima."""
    row_sums = np.sort(np.sum(np.abs(U), axis=1))
    mags = np.sort(np.abs(U).ravel())
    return M, row_sums, mags


def _same_cluster(sig_a, sig_b, tol_cluster):
    M_a, rs_a, mags_a = sig_a
    M_b, rs_b, mags_b = sig_b
    if abs(M_a - M_b) > tol_cluster:
        return False
    entry_tol = max(10.0 * np.sqrt(tol_cluster), 1e-3)
    if np.max(np.abs(rs_a - rs_b)) > entry_tol:
        return False
    if np.max(np.abs(mags_a - mags_b)) > entry_tol:
        return False
    return True


def cluster_solutions(raw_results, tol_cluster, tol_zero):
    """
    Group converged restarts into distinct local minima, keeping the lowest-M
    representative in each cluster. Deterministic given sorted restart indices.
    """
    valid = [r for r in raw_results if r[1]]
    valid.sort(key=lambda r: (r[2], r[0]))

    clusters = []
    for r_idx, _, M_val, ortho_res, U_mat in valid:
        sig = _cluster_signature(U_mat, M_val)
        matched = False
        for cl in clusters:
            if _same_cluster(sig, cl["sig"], tol_cluster):
                cl["hit_count"] += 1
                if M_val < cl["M"]:
                    cl["M"] = M_val
                    cl["ortho_res"] = ortho_res
                    cl["U"] = U_mat
                    cl["best_restart"] = r_idx
                    cl["sig"] = sig
                matched = True
                break
        if not matched:
            clusters.append(
                {
                    "M": M_val,
                    "ortho_res": ortho_res,
                    "U": U_mat,
                    "hit_count": 1,
                    "best_restart": r_idx,
                    "sig": sig,
                }
            )

    clusters.sort(key=lambda c: (c["M"], -c["hit_count"], c["best_restart"]))

    formatted = []
    for cid, cl in enumerate(clusters):
        U_clean = orient_and_sort_matrix(cl["U"], tol_zero=tol_zero)
        row_l1 = [float(x) for x in np.sum(np.abs(U_clean), axis=1)]
        M_val = float(np.max(row_l1))
        formatted.append(
            {
                "candidate_id": cid,
                "hit_count": int(cl["hit_count"]),
                "best_restart": int(cl["best_restart"]),
                "M_float": M_val,
                "lambda_float": float(1.0 / (M_val ** 2)),
                "ortho_residual": float(
                    np.max(np.abs(U_clean.T @ U_clean - np.eye(U_clean.shape[1])))
                ),
                "row_l1_norms": row_l1,
                "U": U_clean.tolist(),
            }
        )
    return formatted


def main():
    parser = argparse.ArgumentParser(
        description="Multi-start epigraph SLSQP search on V_m(R^n) for the Generalized Prince Rupert Problem."
    )
    parser.add_argument("m", type=int, help="Inner cube dimension m (>= 1).")
    parser.add_argument("n", type=int, help="Outer hypercube dimension n (>= m).")
    parser.add_argument(
        "--restarts", type=int, default=60,
        help="Number of random Stiefel restarts (default: 60).",
    )
    parser.add_argument(
        "--workers", type=int, default=1,
        help="Number of parallel worker processes (default: 1).",
    )
    parser.add_argument(
        "--seed", type=int, default=42,
        help="Master RNG seed for deterministic per-restart seeding (default: 42).",
    )
    parser.add_argument(
        "--ftol", type=float, default=1e-13,
        help="SLSQP function tolerance (default: 1e-13).",
    )
    parser.add_argument(
        "--maxiter", type=int, default=600,
        help="Maximum SLSQP iterations per restart (default: 600).",
    )
    parser.add_argument(
        "--tol-cluster", type=float, default=1e-5,
        help="Tolerance on M for clustering identical local minima (default: 1e-5).",
    )
    parser.add_argument(
        "--tol-zero", type=float, default=1e-6,
        help="Zero threshold used only for row/column display orientation (default: 1e-6).",
    )
    parser.add_argument(
        "--top", type=int, default=10,
        help="Maximum number of distinct clustered candidates to emit (0 = all, default: 10).",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output JSON file path (default: stdout '-').",
    )
    args = parser.parse_args()

    m, n = args.m, args.n
    if m < 1 or n < m:
        print(
            f"[find_opt] ERROR: require n >= m >= 1, got m={m}, n={n}.",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)
    if args.restarts < 1:
        print("[find_opt] ERROR: --restarts must be >= 1.", file=sys.stderr, flush=True)
        sys.exit(1)
    workers = max(1, min(args.workers, args.restarts))

    t0 = time.perf_counter()
    print(
        f"[find_opt] Searching (m={m}, n={n}): restarts={args.restarts}, "
        f"workers={workers}, seed={args.seed}, ftol={args.ftol:.1e}",
        file=sys.stderr,
        flush=True,
    )

    all_indices = list(range(args.restarts))
    chunks = [all_indices[i::workers] for i in range(workers)]
    tasks = [
        (n, m, chunk, args.seed, args.ftol, args.maxiter, 1e-7)
        for chunk in chunks
        if chunk
    ]

    raw_results = []
    if workers == 1:
        raw_results.extend(_run_worker_batch(tasks[0]))
    else:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            for batch_res in ex.map(_run_worker_batch, tasks):
                raw_results.extend(batch_res)

    wall = time.perf_counter() - t0
    n_converged = sum(1 for r in raw_results if r[1])
    candidates = cluster_solutions(raw_results, args.tol_cluster, args.tol_zero)
    total_distinct = len(candidates)
    if args.top > 0:
        candidates = candidates[: args.top]

    print(
        f"[find_opt] Done in {wall:.2f}s | converged={n_converged}/{args.restarts} | "
        f"distinct={total_distinct}",
        file=sys.stderr,
        flush=True,
    )
    for c in candidates[:5]:
        print(
            f"[find_opt]   id={c['candidate_id']} | M={c['M_float']:.12f} | "
            f"lam={c['lambda_float']:.12f} | hits={c['hit_count']} | "
            f"ortho={c['ortho_residual']:.2e}",
            file=sys.stderr,
            flush=True,
        )

    out = {
        "m": m,
        "n": n,
        "status": "NUMERICAL_ONLY",
        "assumptions": {
            "symmetry_reduced": False,
            "imposed_equalities": [],
        },
        "search_meta": {
            "method": "SLSQP_epigraph_analytic_jac",
            "restarts": args.restarts,
            "converged": n_converged,
            "distinct_total": total_distinct,
            "workers": workers,
            "seed": args.seed,
            "ftol": args.ftol,
            "maxiter": args.maxiter,
            "wall_seconds": round(wall, 4),
        },
        "candidates": candidates,
    }

    out_str = json.dumps(out, indent=2) + "\n"
    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()