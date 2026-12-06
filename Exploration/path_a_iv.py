#!/usr/bin/env python3
"""
path_a_iv.py — Audited Path A v5.1 outward-rounded 5D Gamma-space interval
exclusion engine for m = 3, |J| = 0 strata of the Generalized Prince Rupert
Problem.

Zero external prototype dependencies (NumPy + Python stdlib only).

Implements:
  - Infinity-safe outward-rounded vectorized IEEE-754 interval arithmetic
    (1 ULP nextafter outward on every floating-point operation).
  - Proven Theorem 1 compactness bound ||Gamma||_F <= 3 and opposite-sign
    2-nonzero PSD pair tightening.
  - Exact monotone Branch {+, -, 0} simplex enclosures for y_j = a_j / q_tau.
  - Linear KKT hull contraction with explicit consistency checks on 3-nz rows.
  - Exact simplex l2-norm^2, Trace Identity, Frobenius Identity, and all 10
    dependency-free directional Stiefel identities (6 edge + 4 cube diagonals).
  - Batch-vectorized multiplicity-sound leaf corner refuter for wide Branch-0
    2-nonzero rows.
"""

from collections import Counter
import itertools
import time

import numpy as np


# ---------------------------------------------------------------------------
# Infinity-safe outward-rounded vectorized IEEE-754 interval arithmetic
# ---------------------------------------------------------------------------

ONE_THIRD_LO = float(np.nextafter(1.0 / 3.0, -np.inf))
ONE_THIRD_HI = float(np.nextafter(1.0 / 3.0, np.inf))
CUBE_DIAGS = ((1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1))
EDGE_PAIRS = ((0, 1, 1), (0, 1, -1), (0, 2, 1), (0, 2, -1), (1, 2, 1), (1, 2, -1))


def _dn(x):
    return np.where(np.isfinite(x), np.nextafter(x, -np.inf), x)


def _up(x):
    return np.where(np.isfinite(x), np.nextafter(x, np.inf), x)


def iv_add(a, b):
    return (_dn(a[0] + b[0]), _up(a[1] + b[1]))


def iv_sub(a, b):
    return (_dn(a[0] - b[1]), _up(a[1] - b[0]))


def iv_scale(c, a):
    if c == 0.0:
        z = np.zeros_like(a[0])
        return (z, z)
    if c > 0.0:
        return (_dn(c * a[0]), _up(c * a[1]))
    return (_dn(c * a[1]), _up(c * a[0]))


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
    hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    return (_dn(lo), _up(hi))


def iv_sqr(a):
    l0 = a[0] * a[0]
    h0 = a[1] * a[1]
    hi = np.maximum(l0, h0)
    lo = np.where((a[0] <= 0.0) & (a[1] >= 0.0), 0.0, np.minimum(l0, h0))
    return (_dn(lo), _up(hi))


def iv_div_masked(a, b):
    zero_in = (b[0] <= 0.0) & (b[1] >= 0.0)
    b0 = np.where(zero_in, 1.0, b[0])
    b1 = np.where(zero_in, 1.0, b[1])
    q1 = a[0] / b0
    q2 = a[0] / b1
    q3 = a[1] / b0
    q4 = a[1] / b1
    lo = np.minimum(np.minimum(q1, q2), np.minimum(q3, q4))
    hi = np.maximum(np.maximum(q1, q2), np.maximum(q3, q4))
    lo = np.where(zero_in, -np.inf, _dn(lo))
    hi = np.where(zero_in, np.inf, _up(hi))
    return (lo, hi)


def iv_intersect(a, b):
    return (np.maximum(a[0], b[0]), np.minimum(a[1], b[1]))


def iv_contains_zero(a):
    return (a[0] <= 0.0) & (a[1] >= 0.0)


def iv_sqr_2y_minus_1(y_iv):
    d_lo = _dn(2.0 * y_iv[0] - 1.0)
    d_hi = _up(2.0 * y_iv[1] - 1.0)
    sq = iv_sqr((d_lo, d_hi))
    return (sq[0], np.minimum(1.0, sq[1]))


# ---------------------------------------------------------------------------
# Simplex & Branch {+, -, 0} primitives
# ---------------------------------------------------------------------------

def monotone_simplex_bounds(l_list, u_list):
    k = len(l_list)
    out = []
    for j in range(k):
        others = [i for i in range(k) if i != j]
        if len(others) == 1:
            L_oth, U_oth = l_list[others[0]], u_list[others[0]]
        else:
            o0, o1 = others[0], others[1]
            L_oth = np.maximum(0.0, _dn(l_list[o0] + l_list[o1]))
            U_oth = _up(u_list[o0] + u_list[o1])

        lj, uj = l_list[j], u_list[j]
        pos_l = lj > 0.0
        den_hi = np.where(pos_l, _up(lj + U_oth), 1.0)
        y_lo = np.where(pos_l, np.maximum(0.0, _dn(lj / den_hi)), 0.0)

        den_lo = _dn(uj + L_oth)
        safe_hi = (L_oth > 0.0) & (den_lo > 0.0)
        den_lo_s = np.where(safe_hi, den_lo, 1.0)
        y_hi = np.where(safe_hi, np.minimum(1.0, _up(uj / den_lo_s)), 1.0)
        out.append((y_lo, y_hi))
    return out


def solve_row_simplex_branches(a_list, det_iv):
    k = len(a_list)
    N = a_list[0][0].shape[0]

    ok_pos = det_iv[1] >= 0.0
    ok_neg = det_iv[0] <= 0.0
    ok_zero = (det_iv[0] <= 0.0) & (det_iv[1] >= 0.0)
    for a in a_list:
        ok_pos &= (a[1] > 0.0)
        ok_neg &= (a[0] < 0.0)
        ok_zero &= (a[0] <= 0.0) & (a[1] >= 0.0)

    row_ok = ok_pos | ok_neg | ok_zero

    lp = [np.maximum(0.0, a[0]) for a in a_list]
    up = [np.maximum(0.0, a[1]) for a in a_list]
    yp = monotone_simplex_bounds(lp, up)

    ln = [np.maximum(0.0, -a[1]) for a in a_list]
    un = [np.maximum(0.0, -a[0]) for a in a_list]
    yn = monotone_simplex_bounds(ln, un)

    mags = []
    for j in range(k):
        lo = np.full(N, np.inf, dtype=np.float64)
        hi = np.full(N, -np.inf, dtype=np.float64)

        lo = np.where(ok_pos, np.minimum(lo, yp[j][0]), lo)
        hi = np.where(ok_pos, np.maximum(hi, yp[j][1]), hi)
        lo = np.where(ok_neg, np.minimum(lo, yn[j][0]), lo)
        hi = np.where(ok_neg, np.maximum(hi, yn[j][1]), hi)
        lo = np.where(ok_zero, 0.0, lo)
        hi = np.where(ok_zero, 1.0, hi)

        lo = np.where(row_ok, lo, 0.0)
        hi = np.where(row_ok, hi, 1.0)
        mags.append((lo, hi))

    return mags, row_ok, ok_zero


def simplex2_norm2_and_prod(up_iv):
    l, u = up_iv
    l_iv = (l, l)
    u_iv = (u, u)
    one = (np.ones_like(l), np.ones_like(l))

    fl = iv_add(iv_sqr(l_iv), iv_sqr(iv_sub(one, l_iv)))
    fu = iv_add(iv_sqr(u_iv), iv_sqr(iv_sub(one, u_iv)))
    has_half = (l <= 0.5) & (u >= 0.5)

    n2_lo = np.where(has_half, 0.5, np.maximum(0.5, np.minimum(fl[0], fu[0])))
    n2_hi = np.minimum(1.0, np.maximum(fl[1], fu[1]))

    gl = iv_mul(l_iv, iv_sub(one, l_iv))
    gu = iv_mul(u_iv, iv_sub(one, u_iv))
    pr_lo = np.maximum(0.0, np.minimum(gl[0], gu[0]))
    pr_hi = np.where(has_half, 0.25, np.minimum(0.25, np.maximum(gl[1], gu[1])))
    return (n2_lo, n2_hi), (pr_lo, pr_hi)


def simplex3_norm2_bounds(mags):
    N = mags[0][0].shape[0]
    one = (np.ones(N), np.ones(N))
    l_sq = iv_add(
        iv_sqr((mags[0][0], mags[0][0])),
        iv_add(iv_sqr((mags[1][0], mags[1][0])), iv_sqr((mags[2][0], mags[2][0]))),
    )
    n2_lo = np.maximum(ONE_THIRD_LO, l_sq[0])

    n2_hi = np.full(N, -1.0, dtype=np.float64)
    has_v = np.zeros(N, dtype=bool)
    for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
        for ei in (mags[i][0], mags[i][1]):
            ei_iv = (ei, ei)
            ei_sq = iv_sqr(ei_iv)
            for ej in (mags[j][0], mags[j][1]):
                ej_iv = (ej, ej)
                yk = iv_intersect(iv_sub(one, iv_add(ei_iv, ej_iv)), mags[k])
                feas = yk[0] <= yk[1]
                val_hi = iv_add(ei_sq, iv_add(iv_sqr(ej_iv), iv_sqr(yk)))[1]
                has_v |= feas
                n2_hi = np.where(feas, np.maximum(n2_hi, val_hi), n2_hi)

    n2_hi = np.where(has_v, np.minimum(1.0, n2_hi), 1.0)
    return (n2_lo, n2_hi), has_v


def contract_3nz_linear_kkt(mags, tau, G_map):
    mags = list(mags)
    N = mags[0][0].shape[0]
    ok = np.ones(N, dtype=bool)
    t = [float(tau[0]), float(tau[1]), float(tau[2])]

    for p, q in ((0, 1), (0, 2), (1, 2)):
        c = []
        for j in range(3):
            diff = iv_sub(iv_scale(t[p], G_map[(p, j)]), iv_scale(t[q], G_map[(q, j)]))
            c.append(iv_scale(t[j], diff))
        for a, b, d in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
            ca_cb = iv_sub(c[a], c[b])
            cd_cb = iv_sub(c[d], c[b])
            lhs = iv_add(c[b], iv_add(iv_mul(ca_cb, mags[a]), iv_mul(cd_cb, mags[d])))
            ok &= iv_contains_zero(lhs)
            rhs = iv_sub((-c[b][1], -c[b][0]), iv_mul(cd_cb, mags[d]))
            mags[a] = iv_intersect(mags[a], iv_div_masked(rhs, ca_cb))
            ok &= (mags[a][0] <= mags[a][1])

    one = (np.ones(N), np.ones(N))
    for r_i in range(3):
        others = iv_add(mags[(r_i + 1) % 3], mags[(r_i + 2) % 3])
        mags[r_i] = iv_intersect(mags[r_i], iv_sub(one, others))
        ok &= (mags[r_i][0] <= mags[r_i][1]) & (mags[r_i][1] > 0.0)
    return mags, ok


# ---------------------------------------------------------------------------
# Compact initial box, batch evaluator, and multiplicity-sound leaf refuter
# ---------------------------------------------------------------------------

def initial_gamma_box(counts):
    lo = np.array([-2.08, -2.09, -2.09, -2.08, -2.09], dtype=np.float64)
    hi = np.array([2.75, 2.09, 2.09, 2.75, 2.09], dtype=np.float64)

    diag_nonneg = [False, False, False]
    psd_pairs = []
    for tau in counts:
        nz = [j for j in range(3) if tau[j] != 0]
        if len(nz) == 1:
            diag_nonneg[nz[0]] = True
    for p, q in ((0, 1), (0, 2), (1, 2)):
        t1 = [0, 0, 0]; t1[p] = 1; t1[q] = 1
        t2 = [0, 0, 0]; t2[p] = 1; t2[q] = -1
        if tuple(t1) in counts and tuple(t2) in counts:
            psd_pairs.append((p, q))
            diag_nonneg[p] = True
            diag_nonneg[q] = True

    if diag_nonneg[0]:
        lo[0] = 0.0
    if diag_nonneg[1]:
        lo[3] = 0.0
    if all(diag_nonneg):
        hi[0] = 1.0
        hi[3] = 1.0
        off_idx = {(0, 1): 1, (0, 2): 2, (1, 2): 4}
        for pair in psd_pairs:
            k = off_idx[pair]
            lo[k] = -0.5
            hi[k] = 0.5

    return lo, hi, diag_nonneg, psd_pairs


def static_lam_and_col_lb(pure, two_nz_like, three_nz, lam_cut):
    """
    Exact, multiplicity-sound static lower bounds derived before inspecting Gamma:
      - lam_lb >= max(lam_cut, max_e Q_edge_const / 2, max_c Q_cube_const / 3)
      - col_y_lo[k] = sqrt_dn(lam_lb - (N_k - 1)) when lam_lb > N_k - 1,
        where N_k is the total row count (with multiplicity) touching column k.
        Valid for every individual copy of every row touching column k.
    """
    qe = [0] * 6
    qc = [0] * 4
    col_nnz = [0, 0, 0]

    for tau, mult in pure:
        j0 = next(j for j in range(3) if tau[j] != 0)
        col_nnz[j0] += mult
        for ei, (ep, eq, _es) in enumerate(EDGE_PAIRS):
            if j0 == ep or j0 == eq:
                qe[ei] += mult
        for ci in range(4):
            qc[ci] += mult

    for item in two_nz_like:
        tau, mult = item[0], item[1]
        p, q = [j for j in range(3) if tau[j] != 0]
        col_nnz[p] += mult
        col_nnz[q] += mult
        s_pq = int(tau[p] * tau[q])
        for ei, (ep, eq, es) in enumerate(EDGE_PAIRS):
            if ep == p and eq == q and es == s_pq:
                qe[ei] += mult
        for ci, sig in enumerate(CUBE_DIAGS):
            if sig[p] * sig[q] == s_pq:
                qc[ci] += mult

    for tau, mult in three_nz:
        col_nnz[0] += mult
        col_nnz[1] += mult
        col_nnz[2] += mult
        for ci, sig in enumerate(CUBE_DIAGS):
            pr = (sig[0] * tau[0], sig[1] * tau[1], sig[2] * tau[2])
            if pr[0] == pr[1] == pr[2]:
                qc[ci] += mult

    lam_lb = float(lam_cut)
    for v in qe:
        lam_lb = max(lam_lb, 0.5 * float(v))
    for v in qc:
        lam_lb = max(lam_lb, float(np.nextafter(float(v) * ONE_THIRD_LO, -np.inf)))

    col_y_lo = [0.0, 0.0, 0.0]
    col_S = [float(col_nnz[0]), float(col_nnz[1]), float(col_nnz[2])]
    for k in range(3):
        rem = float(np.nextafter(lam_lb - float(max(0, col_nnz[k] - 1)), -np.inf))
        if rem > 0.0:
            col_y_lo[k] = min(1.0, float(np.nextafter(np.sqrt(rem), -np.inf)))
        deficit = float(np.nextafter(float(col_nnz[k]) - lam_lb, np.inf))
        if deficit <= 0.0:
            col_S[k] = 0.0
        else:
            num_hi = float(np.nextafter(1.0 - col_y_lo[k], np.inf))
            den_lo = float(np.nextafter(1.0 + col_y_lo[k], -np.inf))
            ratio_hi = float(np.nextafter(num_hi / den_lo, np.inf))
            col_S[k] = float(np.nextafter(ratio_hi * deficit, np.inf))
    return lam_lb, col_y_lo, col_S


def eval_batch_v51(
    B_lo, B_hi, pure, two_nz_items, three_nz, diag_nonneg, psd_pairs, lam_cut,
    only_degenerate=False,
):
    N = B_lo.shape[0]
    lam_lb, col_y_lo, col_S = static_lam_and_col_lb(pure, two_nz_items, three_nz, lam_cut)
    g00 = (B_lo[:, 0], B_hi[:, 0])
    g01 = (B_lo[:, 1], B_hi[:, 1])
    g02 = (B_lo[:, 2], B_hi[:, 2])
    g11 = (B_lo[:, 3], B_hi[:, 3])
    g12 = (B_lo[:, 4], B_hi[:, 4])
    one = (np.ones(N), np.ones(N))
    zero_iv = (np.zeros(N), np.zeros(N))
    g22 = iv_sub(iv_sub(one, g00), g11)

    alive = np.ones(N, dtype=bool)
    if diag_nonneg[2]:
        alive &= (g22[1] >= 0.0)

    frob2 = iv_add(
        iv_add(iv_sqr(g00), iv_add(iv_sqr(g11), iv_sqr(g22))),
        iv_scale(2.0, iv_add(iv_sqr(g01), iv_add(iv_sqr(g02), iv_sqr(g12)))),
    )
    alive &= (frob2[0] <= 9.0)

    c00 = iv_sub(iv_mul(g11, g22), iv_sqr(g12))
    c11 = iv_sub(iv_mul(g00, g22), iv_sqr(g02))
    c22 = iv_sub(iv_mul(g00, g11), iv_sqr(g01))
    c01 = iv_sub(iv_mul(g02, g12), iv_mul(g01, g22))
    c02 = iv_sub(iv_mul(g01, g12), iv_mul(g02, g11))
    c12 = iv_sub(iv_mul(g01, g02), iv_mul(g00, g12))
    detG = iv_add(iv_mul(g00, c00), iv_add(iv_mul(g01, c01), iv_mul(g02, c02)))

    G_map = {
        (0, 0): g00, (0, 1): g01, (1, 0): g01, (0, 2): g02, (2, 0): g02,
        (1, 1): g11, (1, 2): g12, (2, 1): g12, (2, 2): g22,
    }
    cof_diag = [c00, c11, c22]

    if only_degenerate:
        is_deg = iv_contains_zero(detG)
        for tau, _mult, _forced in two_nz_items:
            k = next(j for j in range(3) if tau[j] == 0)
            is_deg |= iv_contains_zero(cof_diag[k])
        alive &= is_deg

    for p, q in psd_pairs:
        k = 3 - p - q
        alive &= (cof_diag[k][1] >= 0.0)

    H00 = H11 = H22 = H01 = H02 = H12 = zero_iv
    trace_H = zero_iv
    sum_lam_mu = zero_iv
    sum_Gu_sq = zero_iv
    Q_edge = [zero_iv] * 6
    Q_cube = [zero_iv] * 4
    any_bzero = np.zeros(N, dtype=bool)
    min_u_hi = np.ones(N, dtype=np.float64)

    for tau, mult in pure:
        j0 = next(j for j in range(3) if tau[j] != 0)
        m_f = float(mult)
        m_iv = (np.full(N, m_f), np.full(N, m_f))
        if j0 == 0:
            H00 = iv_add(H00, m_iv)
        elif j0 == 1:
            H11 = iv_add(H11, m_iv)
        else:
            H22 = iv_add(H22, m_iv)
        trace_H = iv_add(trace_H, m_iv)

        for ei, (ep, eq, _es) in enumerate(EDGE_PAIRS):
            if j0 == ep or j0 == eq:
                Q_edge[ei] = iv_add(Q_edge[ei], m_iv)
        for ci in range(4):
            Q_cube[ci] = iv_add(Q_cube[ci], m_iv)

        lmu = iv_intersect(G_map[(j0, j0)], (np.zeros(N), np.full(N, np.inf)))
        alive &= (lmu[0] <= lmu[1])
        gu_sq = iv_sqr(lmu)
        for k in range(3):
            if k != j0:
                gk = G_map[(k, j0)]
                alive &= (iv_sub(lmu, gk)[1] >= 0.0) & (iv_add(lmu, gk)[1] >= 0.0)
                gu_sq = iv_add(gu_sq, iv_sqr(gk))
        sum_lam_mu = iv_add(sum_lam_mu, iv_scale(m_f, lmu))
        sum_Gu_sq = iv_add(sum_Gu_sq, iv_scale(m_f, gu_sq))

    for tau, mult, forced_up in two_nz_items:
        p, q = [j for j in range(3) if tau[j] != 0]
        k = 3 - p - q
        tp, tq = float(tau[p]), float(tau[q])
        s_pq = int(tau[p] * tau[q])
        det2 = cof_diag[k]

        ap = iv_sub(G_map[(q, q)], iv_scale(float(s_pq), G_map[(p, q)]))
        aq = iv_sub(G_map[(p, p)], iv_scale(float(s_pq), G_map[(p, q)]))

        mags, row_ok, is_bz = solve_row_simplex_branches([ap, aq], det2)
        alive &= row_ok
        any_bzero |= is_bz

        up_iv, uq_iv = mags[0], mags[1]
        if col_y_lo[p] > 0.0:
            up_iv = (np.maximum(up_iv[0], col_y_lo[p]), up_iv[1])
        if col_y_lo[q] > 0.0:
            uq_iv = (np.maximum(uq_iv[0], col_y_lo[q]), uq_iv[1])
        if forced_up is not None:
            up_iv = iv_intersect(up_iv, forced_up)
        up_iv = iv_intersect(up_iv, iv_sub(one, uq_iv))
        uq_iv = iv_intersect(uq_iv, iv_sub(one, up_iv))
        alive &= (up_iv[0] <= up_iv[1]) & (uq_iv[0] <= uq_iv[1])
        alive &= (up_iv[1] > 0.0) & (uq_iv[1] > 0.0)
        min_u_hi = np.minimum(min_u_hi, np.minimum(up_iv[1], uq_iv[1]))

        row_n2, row_pr = simplex2_norm2_and_prod(up_iv)
        sq_diff = iv_sqr_2y_minus_1(up_iv)
        up_sq = iv_sqr(up_iv)
        uq_sq = iv_sqr(uq_iv)

        gp = iv_add(iv_scale(float(s_pq), G_map[(p, q)]), iv_mul(aq, up_iv))
        gq = iv_sub(G_map[(q, q)], iv_mul(ap, up_iv))
        lmu = iv_intersect(iv_intersect(gp, gq), (np.zeros(N), np.full(N, np.inf)))
        alive &= (lmu[0] <= lmu[1])

        gk_base = iv_scale(tq, G_map[(k, q)])
        gk_slope = iv_sub(iv_scale(tp, G_map[(k, p)]), gk_base)
        gk = iv_add(gk_base, iv_mul(gk_slope, up_iv))
        alive &= (iv_sub(lmu, gk)[1] >= 0.0) & (iv_add(lmu, gk)[1] >= 0.0)

        m_f = float(mult)
        m_iv = (np.full(N, m_f), np.full(N, m_f))
        trace_H = iv_add(trace_H, iv_scale(m_f, row_n2))
        sum_lam_mu = iv_add(sum_lam_mu, iv_scale(m_f, lmu))
        gu_sq = iv_add(iv_scale(2.0, iv_sqr(lmu)), iv_sqr(gk))
        sum_Gu_sq = iv_add(sum_Gu_sq, iv_scale(m_f, gu_sq))

        for ei, (ep, eq, es) in enumerate(EDGE_PAIRS):
            if ep == p and eq == q:
                if es == s_pq:
                    Q_edge[ei] = iv_add(Q_edge[ei], m_iv)
                else:
                    Q_edge[ei] = iv_add(Q_edge[ei], iv_scale(m_f, sq_diff))
            elif p == ep or p == eq:
                Q_edge[ei] = iv_add(Q_edge[ei], iv_scale(m_f, up_sq))
            elif q == ep or q == eq:
                Q_edge[ei] = iv_add(Q_edge[ei], iv_scale(m_f, uq_sq))

        for ci, sig in enumerate(CUBE_DIAGS):
            if sig[p] * sig[q] == s_pq:
                Q_cube[ci] = iv_add(Q_cube[ci], m_iv)
            else:
                Q_cube[ci] = iv_add(Q_cube[ci], iv_scale(m_f, sq_diff))

        up2 = iv_scale(m_f, up_sq)
        uq2 = iv_scale(m_f, uq_sq)
        upq = iv_scale(m_f * float(s_pq), row_pr)
        if p == 0:
            H00 = iv_add(H00, up2)
        elif p == 1:
            H11 = iv_add(H11, up2)
        else:
            H22 = iv_add(H22, up2)
        if q == 0:
            H00 = iv_add(H00, uq2)
        elif q == 1:
            H11 = iv_add(H11, uq2)
        else:
            H22 = iv_add(H22, uq2)
        if (p, q) == (0, 1):
            H01 = iv_add(H01, upq)
        elif (p, q) == (0, 2):
            H02 = iv_add(H02, upq)
        else:
            H12 = iv_add(H12, upq)

    adj_rows = [(c00, c01, c02), (c01, c11, c12), (c02, c12, c22)]
    H00_3 = H11_3 = H22_3 = H01_3 = H02_3 = H12_3 = zero_iv
    for tau, mult in three_nz:
        t0s, t1s, t2s = float(tau[0]), float(tau[1]), float(tau[2])
        a_list = []
        for r_i in range(3):
            v_i = iv_add(
                iv_scale(t0s, adj_rows[r_i][0]),
                iv_add(iv_scale(t1s, adj_rows[r_i][1]), iv_scale(t2s, adj_rows[r_i][2])),
            )
            a_list.append(iv_scale(float(tau[r_i]), v_i))

        mags, row_ok, is_bz = solve_row_simplex_branches(a_list, detG)
        alive &= row_ok
        any_bzero |= is_bz
        for r_i in range(3):
            if col_y_lo[r_i] > 0.0:
                mags[r_i] = (np.maximum(mags[r_i][0], col_y_lo[r_i]), mags[r_i][1])
                alive &= (mags[r_i][0] <= mags[r_i][1])
        for r_i in range(3):
            others = iv_add(mags[(r_i + 1) % 3], mags[(r_i + 2) % 3])
            mags[r_i] = iv_intersect(mags[r_i], iv_sub(one, others))
            alive &= (mags[r_i][0] <= mags[r_i][1])

        mags, lin_ok = contract_3nz_linear_kkt(mags, tau, G_map)
        alive &= lin_ok

        for r_i in range(3):
            min_u_hi = np.minimum(min_u_hi, mags[r_i][1])

        row_n2, has_v = simplex3_norm2_bounds(mags)
        alive &= has_v

        t_list = (t0s, t1s, t2s)
        g_vals = []
        for r_i in range(3):
            tr = t_list[r_i]
            base = iv_scale(tr * t2s, G_map[(r_i, 2)])
            s0 = iv_sub(iv_scale(tr * t0s, G_map[(r_i, 0)]), base)
            s1 = iv_sub(iv_scale(tr * t1s, G_map[(r_i, 1)]), base)
            g_vals.append(iv_add(base, iv_add(iv_mul(s0, mags[0]), iv_mul(s1, mags[1]))))
        lmu = iv_intersect(
            iv_intersect(g_vals[0], g_vals[1]),
            iv_intersect(g_vals[2], (np.zeros(N), np.full(N, np.inf))),
        )
        alive &= (lmu[0] <= lmu[1])

        m_f = float(mult)
        m_iv = (np.full(N, m_f), np.full(N, m_f))
        trace_H = iv_add(trace_H, iv_scale(m_f, row_n2))
        sum_lam_mu = iv_add(sum_lam_mu, iv_scale(m_f, lmu))
        sum_Gu_sq = iv_add(sum_Gu_sq, iv_scale(3.0 * m_f, iv_sqr(lmu)))

        one_minus_sq = [iv_sqr(iv_sub(one, mags[k])) for k in range(3)]
        one_minus_lo_sq_hi = [
            np.minimum(1.0, iv_sqr(iv_sub(one, (mags[k][0], mags[k][0])))[1]) for k in range(3)
        ]
        two_y_m1_sq = [iv_sqr_2y_minus_1(mags[k]) for k in range(3)]

        for ei, (ep, eq, es) in enumerate(EDGE_PAIRS):
            ek = 3 - ep - eq
            if tau[ep] * tau[eq] == es:
                Q_edge[ei] = iv_add(Q_edge[ei], iv_scale(m_f, one_minus_sq[ek]))
            else:
                diff_sq = iv_intersect(
                    iv_sqr(iv_sub(mags[ep], mags[eq])),
                    (np.zeros(N), one_minus_lo_sq_hi[ek]),
                )
                Q_edge[ei] = iv_add(Q_edge[ei], iv_scale(m_f, diff_sq))

        for ci, sig in enumerate(CUBE_DIAGS):
            pr = (sig[0] * tau[0], sig[1] * tau[1], sig[2] * tau[2])
            if pr[0] == pr[1] == pr[2]:
                Q_cube[ci] = iv_add(Q_cube[ci], m_iv)
            else:
                if pr[0] != pr[1] and pr[0] != pr[2]:
                    k_min = 0
                elif pr[1] != pr[0] and pr[1] != pr[2]:
                    k_min = 1
                else:
                    k_min = 2
                Q_cube[ci] = iv_add(Q_cube[ci], iv_scale(m_f, two_y_m1_sq[k_min]))

        am01_hi = iv_scale(0.25, (np.zeros(N), one_minus_lo_sq_hi[2]))[1]
        am02_hi = iv_scale(0.25, (np.zeros(N), one_minus_lo_sq_hi[1]))[1]
        am12_hi = iv_scale(0.25, (np.zeros(N), one_minus_lo_sq_hi[0]))[1]
        p01 = iv_intersect(iv_mul(mags[0], mags[1]), (np.zeros(N), am01_hi))
        p02 = iv_intersect(iv_mul(mags[0], mags[2]), (np.zeros(N), am02_hi))
        p12 = iv_intersect(iv_mul(mags[1], mags[2]), (np.zeros(N), am12_hi))

        H00_3 = iv_add(H00_3, iv_scale(m_f, iv_sqr(mags[0])))
        H11_3 = iv_add(H11_3, iv_scale(m_f, iv_sqr(mags[1])))
        H22_3 = iv_add(H22_3, iv_scale(m_f, iv_sqr(mags[2])))
        H01_3 = iv_add(H01_3, iv_scale(m_f * t0s * t1s, p01))
        H02_3 = iv_add(H02_3, iv_scale(m_f * t0s * t2s, p02))
        H12_3 = iv_add(H12_3, iv_scale(m_f * t1s * t2s, p12))

    if len(three_nz) > 0:
        cap0 = min(col_S[1], col_S[2])
        cap1 = min(col_S[0], col_S[2])
        cap2 = min(col_S[0], col_S[1])
        H00_3 = (H00_3[0], np.minimum(H00_3[1], cap0))
        H11_3 = (H11_3[0], np.minimum(H11_3[1], cap1))
        H22_3 = (H22_3[0], np.minimum(H22_3[1], cap2))
        q01 = float(np.nextafter(0.25 * col_S[2], np.inf))
        q02 = float(np.nextafter(0.25 * col_S[1], np.inf))
        q12 = float(np.nextafter(0.25 * col_S[0], np.inf))
        H01_3 = (np.maximum(H01_3[0], -q01), np.minimum(H01_3[1], q01))
        H02_3 = (np.maximum(H02_3[0], -q02), np.minimum(H02_3[1], q02))
        H12_3 = (np.maximum(H12_3[0], -q12), np.minimum(H12_3[1], q12))
        alive &= (
            (H00_3[0] <= H00_3[1]) & (H11_3[0] <= H11_3[1]) & (H22_3[0] <= H22_3[1])
            & (H01_3[0] <= H01_3[1]) & (H02_3[0] <= H02_3[1]) & (H12_3[0] <= H12_3[1])
        )
        H00 = iv_add(H00, H00_3)
        H11 = iv_add(H11, H11_3)
        H22 = iv_add(H22, H22_3)
        H01 = iv_add(H01, H01_3)
        H02 = iv_add(H02, H02_3)
        H12 = iv_add(H12, H12_3)

    lam_tr = (_dn(trace_H[0] * ONE_THIRD_LO), _up(trace_H[1] * ONE_THIRD_HI))

    alive &= iv_contains_zero(H01) & iv_contains_zero(H02) & iv_contains_zero(H12)
    lam_iv = iv_intersect(iv_intersect(H00, H11), H22)
    lam_iv = iv_intersect(lam_iv, lam_tr)
    lam_iv = iv_intersect(lam_iv, sum_lam_mu)
    for ei in range(6):
        lam_iv = iv_intersect(lam_iv, iv_scale(0.5, Q_edge[ei]))
    for ci in range(4):
        lam_c = (_dn(Q_cube[ci][0] * ONE_THIRD_LO), _up(Q_cube[ci][1] * ONE_THIRD_HI))
        lam_iv = iv_intersect(lam_iv, lam_c)

    lam_iv = iv_intersect(lam_iv, (np.full(N, lam_cut), np.full(N, np.inf)))
    alive &= (lam_iv[0] <= lam_iv[1])

    lhs_frob = iv_mul(lam_iv, frob2)
    alive &= iv_contains_zero(iv_sub(sum_Gu_sq, lhs_frob))

    return alive, any_bzero, min_u_hi, lam_iv


def refute_leaves_batch_sound(
    L_lo, L_hi, pure, two_nz, three_nz, diag_nonneg, psd_pairs, lam_cut,
    only_degenerate=False, max_combos=4096,
):
    L = L_lo.shape[0]
    refuted = np.zeros(L, dtype=bool)
    if L == 0 or len(two_nz) == 0:
        return refuted
    _lam_lb, col_y_lo, col_S = static_lam_and_col_lb(pure, two_nz, three_nz, lam_cut)

    g00 = (L_lo[:, 0], L_hi[:, 0])
    g01 = (L_lo[:, 1], L_hi[:, 1])
    g02 = (L_lo[:, 2], L_hi[:, 2])
    g11 = (L_lo[:, 3], L_hi[:, 3])
    g12 = (L_lo[:, 4], L_hi[:, 4])
    one = (np.ones(L), np.ones(L))
    g22 = iv_sub(iv_sub(one, g00), g11)

    c00 = iv_sub(iv_mul(g11, g22), iv_sqr(g12))
    c11 = iv_sub(iv_mul(g00, g22), iv_sqr(g02))
    c22 = iv_sub(iv_mul(g00, g11), iv_sqr(g01))
    c01 = iv_sub(iv_mul(g02, g12), iv_mul(g01, g22))
    c02 = iv_sub(iv_mul(g01, g12), iv_mul(g02, g11))
    c12 = iv_sub(iv_mul(g01, g02), iv_mul(g00, g12))
    detG = iv_add(iv_mul(g00, c00), iv_add(iv_mul(g01, c01), iv_mul(g02, c02)))
    G_map = {
        (0, 0): g00, (0, 1): g01, (1, 0): g01, (0, 2): g02, (2, 0): g02,
        (1, 1): g11, (1, 2): g12, (2, 1): g12, (2, 2): g22,
    }
    cof_diag = [c00, c11, c22]

    off_terms = {(0, 1): [], (0, 2): [], (1, 2): []}
    two_nz_meta = []

    for r_idx, (tau, mult) in enumerate(two_nz):
        p, q = [j for j in range(3) if tau[j] != 0]
        k = 3 - p - q
        s_pq = int(tau[p] * tau[q])
        ap = iv_sub(G_map[(q, q)], iv_scale(float(s_pq), G_map[(p, q)]))
        aq = iv_sub(G_map[(p, p)], iv_scale(float(s_pq), G_map[(p, q)]))
        mags, row_ok, _ = solve_row_simplex_branches([ap, aq], cof_diag[k])
        refuted |= ~row_ok
        up_c = (np.maximum(mags[0][0], col_y_lo[p]), mags[0][1]) if col_y_lo[p] > 0.0 else mags[0]
        uq_c = (np.maximum(mags[1][0], col_y_lo[q]), mags[1][1]) if col_y_lo[q] > 0.0 else mags[1]
        up_iv = iv_intersect(up_c, iv_sub(one, uq_c))
        refuted |= (up_iv[0] > up_iv[1])
        _, row_pr = simplex2_norm2_and_prod(up_iv)
        upq = iv_scale(float(mult * s_pq), row_pr)
        off_terms[(p, q)].append((("2nz", r_idx), upq))
        two_nz_meta.append((r_idx, tau, int(mult), p, q, s_pq, up_iv))

    adj_rows = [(c00, c01, c02), (c01, c11, c12), (c02, c12, c22)]
    s3_01 = (np.zeros(L), np.zeros(L))
    s3_02 = (np.zeros(L), np.zeros(L))
    s3_12 = (np.zeros(L), np.zeros(L))
    for t_idx, (tau, mult) in enumerate(three_nz):
        t0s, t1s, t2s = float(tau[0]), float(tau[1]), float(tau[2])
        a_list = []
        for r_i in range(3):
            v_i = iv_add(
                iv_scale(t0s, adj_rows[r_i][0]),
                iv_add(iv_scale(t1s, adj_rows[r_i][1]), iv_scale(t2s, adj_rows[r_i][2])),
            )
            a_list.append(iv_scale(float(tau[r_i]), v_i))
        mags, row_ok, _ = solve_row_simplex_branches(a_list, detG)
        refuted |= ~row_ok
        for r_i in range(3):
            if col_y_lo[r_i] > 0.0:
                mags[r_i] = (np.maximum(mags[r_i][0], col_y_lo[r_i]), mags[r_i][1])
                refuted |= (mags[r_i][0] > mags[r_i][1])
        for r_i in range(3):
            others = iv_add(mags[(r_i + 1) % 3], mags[(r_i + 2) % 3])
            mags[r_i] = iv_intersect(mags[r_i], iv_sub(one, others))
            refuted |= (mags[r_i][0] > mags[r_i][1])
        mags, lin_ok = contract_3nz_linear_kkt(mags, tau, G_map)
        refuted |= ~lin_ok
        one_minus_lo_sq_hi = [
            np.minimum(1.0, iv_sqr(iv_sub(one, (mags[k][0], mags[k][0])))[1]) for k in range(3)
        ]
        m_f = float(mult)
        p01 = iv_intersect(iv_mul(mags[0], mags[1]), (np.zeros(L), iv_scale(0.25, (np.zeros(L), one_minus_lo_sq_hi[2]))[1]))
        p02 = iv_intersect(iv_mul(mags[0], mags[2]), (np.zeros(L), iv_scale(0.25, (np.zeros(L), one_minus_lo_sq_hi[1]))[1]))
        p12 = iv_intersect(iv_mul(mags[1], mags[2]), (np.zeros(L), iv_scale(0.25, (np.zeros(L), one_minus_lo_sq_hi[0]))[1]))
        s3_01 = iv_add(s3_01, iv_scale(m_f * t0s * t1s, p01))
        s3_02 = iv_add(s3_02, iv_scale(m_f * t0s * t2s, p02))
        s3_12 = iv_add(s3_12, iv_scale(m_f * t1s * t2s, p12))

    if len(three_nz) > 0:
        q01 = float(np.nextafter(0.25 * col_S[2], np.inf))
        q02 = float(np.nextafter(0.25 * col_S[1], np.inf))
        q12 = float(np.nextafter(0.25 * col_S[0], np.inf))
        s3_01 = (np.maximum(s3_01[0], -q01), np.minimum(s3_01[1], q01))
        s3_02 = (np.maximum(s3_02[0], -q02), np.minimum(s3_02[1], q02))
        s3_12 = (np.maximum(s3_12[0], -q12), np.minimum(s3_12[1], q12))
        refuted |= (s3_01[0] > s3_01[1]) | (s3_02[0] > s3_02[1]) | (s3_12[0] > s3_12[1])
        off_terms[(0, 1)].append((("3nz_all", 0), s3_01))
        off_terms[(0, 2)].append((("3nz_all", 0), s3_02))
        off_terms[(1, 2)].append((("3nz_all", 0), s3_12))

    K2 = len(two_nz_meta)
    can_split = np.zeros((L, K2), dtype=bool)
    deltas = np.zeros((L, K2), dtype=np.float64)
    omds = np.ones((L, K2), dtype=np.float64)

    for r_idx, tau, mult, p, q, s_pq, up_iv in two_nz_meta:
        wide = (up_iv[1] - up_iv[0]) > 0.05
        rem_iv = (np.zeros(L), np.zeros(L))
        for tag, term in off_terms[(p, q)]:
            if tag != ("2nz", r_idx):
                rem_iv = iv_add(rem_iv, term)
        p_sum_hi = -rem_iv[0] if s_pq > 0 else rem_iv[1]
        refuted |= (wide & (p_sum_hi < 0.0))

        ok_sp = wide & (p_sum_hi >= 0.0) & (p_sum_hi < 0.24)
        p_c = np.where(ok_sp, p_sum_hi, 0.0)
        four_p = _up(4.0 * p_c)
        disc_lo = _dn(1.0 - four_p)
        ok_sp &= (disc_lo > 0.0)
        sq_lo = _dn(np.sqrt(np.where(ok_sp, disc_lo, 1.0)))
        delta = np.minimum(1.0, _up(0.5 * _up(1.0 - sq_lo)))
        omd = np.maximum(0.0, _dn(1.0 - delta))
        can_split[:, r_idx] = ok_sp
        deltas[:, r_idx] = delta
        omds[:, r_idx] = omd

    groups = {}
    for i in np.nonzero(~refuted)[0]:
        mask = tuple(bool(x) for x in can_split[i])
        if not any(mask):
            continue
        groups.setdefault(mask, []).append(i)

    for mask, idx_list in groups.items():
        opt_ranges = []
        total_combos = 1
        for r_idx, flag in enumerate(mask):
            mult = two_nz_meta[r_idx][2]
            if flag:
                opt_ranges.append(list(range(mult + 1)))
                total_combos *= (mult + 1)
            else:
                opt_ranges.append([None])
        if total_combos > max_combos:
            continue

        g_idx = np.array(idx_list, dtype=np.int64)
        still_alive = np.zeros(len(g_idx), dtype=bool)

        for combo in itertools.product(*opt_ranges):
            rem_pos = np.nonzero(~still_alive)[0]
            if len(rem_pos) == 0:
                break
            sub_idx = g_idx[rem_pos]
            G_len = len(sub_idx)
            flat_2nz = []
            for r_idx, m0 in enumerate(combo):
                tau = two_nz_meta[r_idx][1]
                mult = two_nz_meta[r_idx][2]
                if m0 is None:
                    flat_2nz.append((tau, mult, None))
                else:
                    m1 = mult - m0
                    if m0 > 0:
                        b0 = (np.zeros(G_len), deltas[sub_idx, r_idx])
                        flat_2nz.append((tau, m0, b0))
                    if m1 > 0:
                        b1 = (omds[sub_idx, r_idx], np.ones(G_len))
                        flat_2nz.append((tau, m1, b1))

            al, _, _, _ = eval_batch_v51(
                L_lo[sub_idx], L_hi[sub_idx], pure, flat_2nz, three_nz,
                diag_nonneg, psd_pairs, lam_cut, only_degenerate=only_degenerate,
            )
            still_alive[rem_pos] |= al

        refuted[g_idx[~still_alive]] = True

    return refuted


def exclude_stratum_v51(
    sign_matrix, lam_cut, only_degenerate=False, min_w=1e-4,
    max_leaves=5000, chunk_size=32768, timeout=30.0,
):
    t0 = time.perf_counter()
    counts = Counter(tuple(int(v) for v in row) for row in sign_matrix)
    pure, two_nz, three_nz = [], [], []
    for tau, mult in sorted(counts.items()):
        nnz = sum(1 for v in tau if v != 0)
        if nnz == 1:
            pure.append((tau, mult))
        elif nnz == 2:
            two_nz.append((tau, mult))
        else:
            three_nz.append((tau, mult))

    two_nz_items = [(tau, mult, None) for tau, mult in two_nz]
    lo0, hi0, diag_nonneg, psd_pairs = initial_gamma_box(counts)
    stack = [(lo0.reshape(1, 5), hi0.reshape(1, 5))]

    total_evals = 0
    max_stack_boxes = 1
    leaves = []
    leaf_refuted = 0

    if len(two_nz) > 0:
        if refute_leaves_batch_sound(
            lo0.reshape(1, 5), hi0.reshape(1, 5), pure, two_nz, three_nz,
            diag_nonneg, psd_pairs, lam_cut, only_degenerate=only_degenerate,
        )[0]:
            return {
                "status": "PROVEN_EXCLUDED",
                "evals": 1,
                "max_q": 1,
                "leaves": 0,
                "refuted": 1,
                "wall": time.perf_counter() - t0,
            }

    while stack:
        if timeout is not None and (time.perf_counter() - t0) > timeout:
            return {
                "status": "TIMEOUT",
                "evals": total_evals,
                "max_q": max_stack_boxes,
                "leaves": len(leaves),
                "refuted": leaf_refuted,
                "wall": time.perf_counter() - t0,
            }

        B_lo, B_hi = stack.pop()
        total_evals += B_lo.shape[0]

        alive, any_bzero, _min_u, _lam = eval_batch_v51(
            B_lo, B_hi, pure, two_nz_items, three_nz, diag_nonneg, psd_pairs, lam_cut,
            only_degenerate=only_degenerate,
        )
        idx = np.nonzero(alive)[0]
        if len(idx) == 0:
            continue

        S_lo, S_hi, S_bz = B_lo[idx], B_hi[idx], any_bzero[idx]
        max_widths = np.max(S_hi - S_lo, axis=1)
        is_leaf = max_widths <= min_w

        if np.any(is_leaf):
            l_idx = np.nonzero(is_leaf)[0]
            ref_mask = np.zeros(len(l_idx), dtype=bool)
            if len(two_nz) > 0:
                bz_local = np.nonzero(S_bz[l_idx])[0]
                if len(bz_local) > 0:
                    bz_global = l_idx[bz_local]
                    ref_bz = refute_leaves_batch_sound(
                        S_lo[bz_global], S_hi[bz_global], pure, two_nz, three_nz,
                        diag_nonneg, psd_pairs, lam_cut, only_degenerate=only_degenerate,
                    )
                    ref_mask[bz_local] = ref_bz
                    leaf_refuted += int(np.sum(ref_bz))

            for pos in np.nonzero(~ref_mask)[0]:
                k_i = l_idx[pos]
                leaves.append(0.5 * (S_lo[k_i] + S_hi[k_i]))
                if len(leaves) >= max_leaves:
                    return {
                        "status": "LEAF_LIMIT",
                        "evals": total_evals,
                        "max_q": max_stack_boxes,
                        "leaves": len(leaves),
                        "refuted": leaf_refuted,
                        "wall": time.perf_counter() - t0,
                    }

        cont = np.nonzero(~is_leaf)[0]
        if len(cont) == 0:
            continue

        C_lo, C_hi = S_lo[cont], S_hi[cont]
        ar = np.arange(len(cont))
        sd = np.argmax(C_hi - C_lo, axis=1)
        mids = 0.5 * (C_lo[ar, sd] + C_hi[ar, sd])

        L_lo, L_hi = C_lo.copy(), C_hi.copy()
        R_lo, R_hi = C_lo.copy(), C_hi.copy()
        L_hi[ar, sd] = mids
        R_lo[ar, sd] = mids
        N_lo = np.vstack([L_lo, R_lo])
        N_hi = np.vstack([L_hi, R_hi])
        for start in range(0, N_lo.shape[0], chunk_size):
            stack.append((N_lo[start : start + chunk_size], N_hi[start : start + chunk_size]))

        cur_q = sum(x[0].shape[0] for x in stack)
        if cur_q > max_stack_boxes:
            max_stack_boxes = cur_q

    return {
        "status": "PROVEN_EXCLUDED" if len(leaves) == 0 else "LEAVES_FOUND",
        "evals": total_evals,
        "max_q": max_stack_boxes,
        "leaves": len(leaves),
        "refuted": leaf_refuted,
        "wall": time.perf_counter() - t0,
    }