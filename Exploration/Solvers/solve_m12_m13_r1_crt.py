#!/usr/bin/env python3
"""Checkpointed 36-core 60-bit FLINT R-ring Padé-CRT solver for (13,40), (12,25), (12,37), (13,27)."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent, _Path(__file__).resolve().parent):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import json
import math
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

import solve_wchain_matrix_crt as wcm
import sweep_exact_m9_to_m13 as sw

sys.set_int_max_str_digits(0)
mp.mp.dps = 600
LOCAL = Path("Local")


# ==============================================================================
# Core Ring R = F_p[w] / (P_K3(w)) Primitives
# ==============================================================================
def r_inv(a, mod_p, p):
    g, s, _ = a.xgcd(mod_p)
    if g.degree() > 0 or g == 0:
        return None
    return (s * pow(int(g[0]), -1, p)) % mod_p


def m1_quad_R(u, v, a_val, mod_p, p):
    S = u + v
    D = u - v
    A = (S * S) % mod_p
    a = a_val % p
    H = (S * a - D * D) % mod_p
    B = ((S * H) * 2 - (u * v) * ((16 * a) % p)) % mod_p
    C = (H * H) % mod_p
    return A, B, C


def m1_monic_R(u, v, a_val, mod_p, p):
    A, B, C = m1_quad_R(u, v, a_val, mod_p, p)
    inv_A = r_inv(A, mod_p, p)
    if inv_A is None:
        return None
    return (B * inv_A) % mod_p, (C * inv_A) % mod_p


def step2_deg4_monic_R(b1, c1, c2_val, mod_p, p, one_poly):
    def mul2(u, v):
        u0, u1 = u
        v0, v1 = v
        u1v1 = (u1 * v1) % mod_p
        return (u0 * v0 - c1 * u1v1) % mod_p, (u0 * v1 + u1 * v0 - b1 * u1v1) % mod_p

    S = (c2_val, one_poly)
    D = (-c2_val, one_poly)
    a0, a1 = mul2(S, S)
    N = (a0 * (a0 - b1 * a1) + c1 * a1 * a1) % mod_p
    inv_N = r_inv(N, mod_p, p)
    if inv_N is None:
        return None
    inv_A = (((a0 - b1 * a1) * inv_N) % mod_p, ((-a1) * inv_N) % mod_p)

    D2 = mul2(D, D)
    H = (S[0] - D2[0], S[1] - D2[1])
    SH = mul2(S, H)
    B = ((SH[0] * 2) % mod_p, (SH[1] * 2 - c2_val * 16) % mod_p)
    C = mul2(H, H)
    b2 = mul2(B, inv_A)
    c2 = mul2(C, inv_A)

    u0, u1 = c2[0], b2[0]
    v0, v1 = c2[1], b2[1]
    p0 = (u0 * u0 - b1 * u0 * v0 + c1 * v0 * v0) % mod_p
    p1 = (2 * u0 * u1 - b1 * (u0 * v1 + u1 * v0) + 2 * c1 * v0 * v1) % mod_p
    p2 = (2 * u0 + u1 * u1 - b1 * (u1 * v1 + v0) + c1 * v1 * v1) % mod_p
    p3 = (2 * u1 - b1 * v1) % mod_p
    return (p0, p1, p2, p3)


def qb_deg4_R(A, B, C, mod_p):
    x0, x1, x2 = (A * 4 - C) % mod_p, (A * (-4)) % mod_p, A
    y0, y1 = (A * (-4) - B) % mod_p, (A * (-2)) % mod_p
    z0, z1, z2 = (B * 4 + C * 4) % mod_p, (B * (-4) + C * 2) % mod_p, B
    q0 = (x0 * x0 - y0 * z0) % mod_p
    q1 = (2 * x0 * x1 - y0 * z1 - y1 * z0) % mod_p
    q2 = (2 * x0 * x2 + x1 * x1 - y0 * z2 - y1 * z1) % mod_p
    q3 = (2 * x1 * x2 - y1 * z2) % mod_p
    q4 = (x2 * x2) % mod_p
    return (q0, q1, q2, q3, q4)


def det4_companion_R(PA, r0, mod_p):
    p0, p1, p2, p3 = PA
    rows = [r0]
    for _ in range(3):
        prev = rows[-1]
        hi = prev[3]
        rows.append([
            (-hi * p0) % mod_p,
            (prev[0] - hi * p1) % mod_p,
            (prev[1] - hi * p2) % mod_p,
            (prev[2] - hi * p3) % mod_p,
        ])
    a, b, c, d = rows
    m01 = (a[0] * b[1] - a[1] * b[0]) % mod_p
    m02 = (a[0] * b[2] - a[2] * b[0]) % mod_p
    m03 = (a[0] * b[3] - a[3] * b[0]) % mod_p
    m12 = (a[1] * b[2] - a[2] * b[1]) % mod_p
    m13 = (a[1] * b[3] - a[3] * b[1]) % mod_p
    m23 = (a[2] * b[3] - a[3] * b[2]) % mod_p

    n01 = (c[0] * d[1] - c[1] * d[0]) % mod_p
    n02 = (c[0] * d[2] - c[2] * d[0]) % mod_p
    n03 = (c[0] * d[3] - c[3] * d[0]) % mod_p
    n12 = (c[1] * d[2] - c[2] * d[1]) % mod_p
    n13 = (c[1] * d[3] - c[3] * d[1]) % mod_p
    n23 = (c[2] * d[3] - c[3] * d[2]) % mod_p

    return (m01 * n23 - m02 * n13 + m03 * n12 + m12 * n03 - m13 * n02 + m23 * n01) % mod_p


def res_deg4_monic_R(PA, QB, mod_p):
    p0, p1, p2, p3 = PA
    q0, q1, q2, q3, q4 = QB
    r0 = [(q0 - q4 * p0) % mod_p, (q1 - q4 * p1) % mod_p, (q2 - q4 * p2) % mod_p, (q3 - q4 * p3) % mod_p]
    return det4_companion_R(PA, r0, mod_p)


def res_deg4_monic_scalarH_R(PA, H_poly, mod_p, p, zero_poly):
    """Exact Res_x(PA(x), H_poly(x)) in R for scalar H_poly in F_p[x]."""
    p0, p1, p2, p3 = PA
    dH = H_poly.degree()
    r = [flint.nmod_poly([int(H_poly[dH])], p), zero_poly, zero_poly, zero_poly]
    for k in range(dH - 1, -1, -1):
        hi = r[3]
        ck = int(H_poly[k])
        r0 = ((-hi * p0) + flint.nmod_poly([ck], p)) % mod_p if ck else (-hi * p0) % mod_p
        r = [r0, (r[0] - hi * p1) % mod_p, (r[1] - hi * p2) % mod_p, (r[2] - hi * p3) % mod_p]
    return det4_companion_R(PA, r, mod_p)


def res_quad_monic(P_x, b_y, c_y, p):
    d = P_x.degree()
    u = flint.nmod_poly([0], p)
    v = flint.nmod_poly([int(P_x[d])], p)
    for k in range(d - 1, -1, -1):
        u, v = v - u * b_y, flint.nmod_poly([int(P_x[k])], p) - u * c_y
    return v * v - b_y * u * v + c_y * u * u


def quad_roots_scalar(x0, wB, p, exp_s):
    s = (x0 + wB) % p
    if s == 0:
        return None
    diff = (x0 - wB) % p
    if diff == 0:
        return None
    rad = (x0 * wB * (s - 1)) % p
    r = pow(rad, exp_s, p)
    if (r * r) % p != rad or r == 0:
        return None
    inv_s2 = pow((s * s) % p, -1, p)
    base = (4 * x0 * wB + diff * diff * (s - 1)) % p
    delta = (4 * diff * r) % p
    r1 = ((base + delta) * inv_s2) % p
    r2 = ((base - delta) * inv_s2) % p
    if r1 == r2:
        return None
    return (r1, r2)


def fast_y2_roots_q3(Dm, p, exp_s):
    s1 = (3 + 2 * Dm) % p
    if s1 == 0:
        return None
    d1 = (2 * Dm * (1 + Dm) * (3 + Dm)) % p
    r1 = pow(d1, exp_s, p)
    if (r1 * r1) % p != d1 or r1 == 0:
        return None
    inv_s1sq = pow((s1 * s1) % p, -1, p)
    base1 = (4 * Dm * (3 + Dm) + 18 * (1 + Dm)) % p
    del1 = (12 * r1) % p
    y1s = [((base1 + del1) * inv_s1sq) % p, ((base1 - del1) * inv_s1sq) % p]
    roots = []
    for y1 in y1s:
        rr = quad_roots_scalar(y1, Dm, p, exp_s)
        if rr is None:
            return None
        roots.extend(rr)
    if len(set(roots)) != 4:
        return None
    return roots


# ==============================================================================
# Per-Point Evaluators (p == 3 mod 4, up to 60-bit)
# ==============================================================================
def build_evaluator(target_key, fk3_int, p):
    exp_s = (p + 1) // 4
    k3_D = [flint.nmod_poly([c % p for c in arr], p) for arr in fk3_int]
    one_p = flint.nmod_poly([1], p)
    zero_p = flint.nmod_poly([0], p)
    w_p = flint.nmod_poly([0, 1], p)
    b_cl = flint.nmod_poly([(-4) % p, (-2) % p], p)
    c_cl = flint.nmod_poly([4 % p, (-4) % p, 1], p)

    def get_pk3(Dm):
        cs = [int(poly(Dm)) for poly in k3_D]
        if cs[-1] == 0:
            return None
        inv_lc = pow(cs[-1], -1, p)
        return flint.nmod_poly([(c * inv_lc) % p for c in cs], p)

    if target_key == "13_40":
        def eval_pt(Dm):
            roots = fast_y2_roots_q3(Dm, p, exp_s)
            if roots is None:
                return None
            Pk3 = get_pk3(Dm)
            if Pk3 is None:
                return None
            st1 = m1_monic_R(flint.nmod_poly([(3 + Dm) % p], p), w_p, 1, Pk3, p)
            if st1 is None:
                return None
            PA = step2_deg4_monic_R(st1[0], st1[1], w_p, Pk3, p, one_p)
            if PA is None:
                return None
            acc = one_p
            for rv in roots:
                A, B, C = m1_quad_R(flint.nmod_poly([rv], p), w_p, 1, Pk3, p)
                acc = (acc * res_deg4_monic_R(PA, qb_deg4_R(A, B, C, Pk3), Pk3)) % Pk3
            return int(Pk3.resultant(acc)) % p
        return eval_pt

    if target_key == "12_37":
        def eval_pt(Dm):
            disc = (2 * (1 + Dm)) % p
            if disc == 0:
                return None
            s = pow(disc, exp_s, p)
            if (s * s) % p != disc:
                return None
            P_y1 = wcm.push_merge_w_monic(flint.nmod_poly([(-(3 + Dm)) % p, 1], p), Dm, p)
            if P_y1 is None or P_y1.degree() != 2:
                return None
            P_y2 = wcm.push_merge_w_monic(P_y1, Dm, p)
            if P_y2 is None or P_y2.degree() != 4:
                return None
            Pk3 = get_pk3(Dm)
            if Pk3 is None:
                return None
            st1 = m1_monic_R(flint.nmod_poly([(3 + Dm) % p], p), w_p, 1, Pk3, p)
            if st1 is None:
                return None
            PA = step2_deg4_monic_R(st1[0], st1[1], w_p, Pk3, p, one_p)
            if PA is None:
                return None
            acc = one_p
            for t_val in ((s - 1) % p, (p - s - 1) % p):
                if t_val == 0:
                    return None
                wK2 = (2 * Dm * pow((t_val * t_val) % p, -1, p)) % p
                P_Bi = wcm.push_merge_w_monic(P_y2, wK2, p)
                if P_Bi is None or P_Bi.degree() != 8:
                    return None
                H_Bi = res_quad_monic(P_Bi, b_cl, c_cl, p)
                if H_Bi.degree() != 16:
                    return None
                acc = (acc * res_deg4_monic_scalarH_R(PA, H_Bi, Pk3, p, zero_p)) % Pk3
            return int(Pk3.resultant(acc)) % p
        return eval_pt

    if target_key == "12_25":
        def eval_pt(Dm):
            rD = pow(Dm, exp_s, p)
            if (rD * rD) % p != Dm or rD == 0:
                return None
            disc = (2 * (1 + Dm)) % p
            s = pow(disc, exp_s, p)
            if (s * s) % p != disc or s == 0:
                return None
            wP0 = (2 + Dm) % p
            y1_roots = quad_roots_scalar(Dm, wP0, p, exp_s)
            if y1_roots is None:
                return None
            Pk3 = get_pk3(Dm)
            if Pk3 is None:
                return None
            wP0_R = flint.nmod_poly([wP0], p)
            PAs = []
            for y1 in y1_roots:
                st1 = m1_monic_R(flint.nmod_poly([y1], p), w_p, 1, Pk3, p)
                if st1 is None:
                    return None
                pa = step2_deg4_monic_R(st1[0], st1[1], wP0_R, Pk3, p, one_p)
                if pa is None:
                    return None
                PAs.append(pa)
            acc = one_p
            for s_cur in (s, (p - s) % p):
                t_val = (s_cur - 1) % p
                if t_val == 0:
                    return None
                inv_t = pow(t_val, -1, p)
                for rD_cur in (rD, (p - rD) % p):
                    u = (1 - rD_cur * inv_t) % p
                    a_val = (2 * u * u) % p
                    A, B, C = m1_quad_R(w_p, wP0_R, a_val, Pk3, p)
                    QB = qb_deg4_R(A, B, C, Pk3)
                    for pa in PAs:
                        acc = (acc * res_deg4_monic_R(pa, QB, Pk3)) % Pk3
            return int(Pk3.resultant(acc)) % p
        return eval_pt

    if target_key == "13_27":
        def eval_pt(Dm):
            rD = pow(Dm, exp_s, p)
            if (rD * rD) % p != Dm or rD == 0:
                return None
            disc = (2 * (1 + Dm)) % p
            s = pow(disc, exp_s, p)
            if (s * s) % p != disc or s == 0:
                return None
            wP0 = (2 + Dm) % p
            s_branches = []
            for s_cur in (s, (p - s) % p):
                t_val = (s_cur - 1) % p
                if t_val == 0:
                    return None
                inv_t = pow(t_val, -1, p)
                wK2 = (2 * Dm * inv_t * inv_t) % p
                xb0s = quad_roots_scalar(wP0, wK2, p, exp_s)
                if xb0s is None:
                    return None
                s_branches.append((inv_t, xb0s))
            Pk3 = get_pk3(Dm)
            if Pk3 is None:
                return None
            wP0_R = flint.nmod_poly([wP0], p)
            acc = one_p
            for inv_t, xb0s in s_branches:
                QBs = []
                for xb0 in xb0s:
                    A, B, C = m1_quad_R(flint.nmod_poly([xb0], p), w_p, 1, Pk3, p)
                    QBs.append(qb_deg4_R(A, B, C, Pk3))
                for rD_cur in (rD, (p - rD) % p):
                    u = (1 - rD_cur * inv_t) % p
                    a_val = (2 * u * u) % p
                    st1 = m1_monic_R(w_p, wP0_R, a_val, Pk3, p)
                    if st1 is None:
                        return None
                    pa = step2_deg4_monic_R(st1[0], st1[1], wP0_R, Pk3, p, one_p)
                    if pa is None:
                        return None
                    for qb in QBs:
                        acc = (acc * res_deg4_monic_R(pa, qb, Pk3)) % Pk3
            return int(Pk3.resultant(acc)) % p
        return eval_pt

    raise ValueError(f"Unknown target_key: {target_key}")


# ==============================================================================
# Worker Helpers
# ==============================================================================
_WT_KEY = None
_WT_FK3 = None
_WT_DEGN = None
_WT_NPTS = None
_WT_P = None


def _init_prime_worker(target_key, fk3_int, deg_n, n_pts):
    global _WT_KEY, _WT_FK3, _WT_DEGN, _WT_NPTS
    _WT_KEY, _WT_FK3, _WT_DEGN, _WT_NPTS = target_key, fk3_int, deg_n, n_pts


def _eval_one_prime(p):
    eval_pt = build_evaluator(_WT_KEY, _WT_FK3, p)
    xs, ys = [], []
    fresh = []
    d_cur = 11
    while len(xs) < _WT_NPTS:
        rv = eval_pt(d_cur)
        if rv is not None:
            xs.append(d_cur)
            ys.append(rv)
        d_cur += 1
    while len(fresh) < 3:
        rv = eval_pt(d_cur)
        if rv is not None:
            fresh.append((d_cur, rv))
        d_cur += 1
    F_int, M_int = wcm.fast_interpolate_nmod(xs, ys, p)
    res = wcm.pade_rat_recon_nmod(F_int, M_int, _WT_DEGN + 64, p)
    if res is None:
        return (p, None)
    Np, Ep = res
    if Np.degree() != _WT_DEGN:
        return (p, None)
    if not all((int(Np(dx)) - rv * int(Ep(dx))) % p == 0 for dx, rv in fresh):
        return (p, None)
    return (p, [int(Np[j]) for j in range(_WT_DEGN)])


def _init_chunk_worker(target_key, fk3_int, p):
    global _WT_KEY, _WT_FK3, _WT_P
    _WT_KEY, _WT_FK3, _WT_P = target_key, fk3_int, p


def _eval_chunk(d_list):
    eval_pt = build_evaluator(_WT_KEY, _WT_FK3, _WT_P)
    out = []
    for Dm in d_list:
        rv = eval_pt(Dm)
        if rv is not None:
            out.append((Dm, rv))
    return out


# ==============================================================================
# Probe-Only Suite (Bit-for-bit check + 60-bit check + (13,27) sizing + (13,28) fixed)
# ==============================================================================
def run_probe_suite(workers=36):
    fk3_int = wcm.load_fk3_int_lists()
    p0 = 1073741783
    p60 = int(sp.prevprime(1 << 60))
    while p60 % 4 != 3:
        p60 = int(sp.prevprime(p60))

    print("=== 1. Bit-for-bit verification of R-ring vs 32x32/64x64 matrix for (12,37) & (13,27) ===", flush=True)
    # Verify (12,37) against matrix charpoly resultant
    k3_p0 = [[c % p0 for c in arr] for arr in fk3_int]
    k3_D_p0 = [flint.nmod_poly(arr, p0) for arr in k3_p0]
    exp_s0 = (p0 + 1) // 4
    b_cl0 = flint.nmod_poly([(-4) % p0, (-2) % p0], p0)
    c_cl0 = flint.nmod_poly([4 % p0, (-4) % p0, 1], p0)

    ev37 = build_evaluator("12_37", fk3_int, p0)
    m37 = 0
    for Dm in range(11, 200):
        disc = (2 * (1 + Dm)) % p0
        s = pow(disc, exp_s0, p0)
        if (s * s) % p0 != disc or s == 0:
            continue
        cs = [int(poly(Dm)) for poly in k3_D_p0]
        inv_lc = pow(cs[-1], -1, p0)
        C_w = wcm.companion_from_monic([(c * inv_lc) % p0 for c in cs], p0)
        resA1 = wcm.merge_quad_mats(wcm.scalar_mat((3 + Dm) % p0, 8, p0), C_w, p0)
        M_xA1 = wcm.block2_companion(resA1[0], resA1[1], p0)
        resA2 = wcm.merge_quad_mats(M_xA1, wcm.block2_diag(C_w, p0), p0)
        P_A = wcm.block2_companion(resA2[0], resA2[1], p0).charpoly()
        P_y1 = wcm.push_merge_w_monic(flint.nmod_poly([(-(3 + Dm)) % p0, 1], p0), Dm, p0)
        P_y2 = wcm.push_merge_w_monic(P_y1, Dm, p0)
        ref = 1
        for t_val in ((s - 1) % p0, (p0 - s - 1) % p0):
            wK2 = (2 * Dm * pow((t_val * t_val) % p0, -1, p0)) % p0
            P_Bi = wcm.push_merge_w_monic(P_y2, wK2, p0)
            H_Bi = res_quad_monic(P_Bi, b_cl0, c_cl0, p0)
            ref = (ref * int(P_A.resultant(H_Bi))) % p0
        got = ev37(Dm)
        assert got == ref, f"(12,37) mismatch at Dm={Dm}: {got} vs {ref}"
        m37 += 1
    print(f"  (12,37) R-ring vs 32x32 matrix: EXACT MATCH on {m37}/{m37} points!", flush=True)

    # Verify (13,27) against 64x64 polyB matrix
    ev27 = build_evaluator("13_27", fk3_int, p0)
    I2, I8 = wcm.eye_nmod(2, p0), wcm.eye_nmod(8, p0)

    def schur_poly(A_B, B_B, C_B, M_t):
        N = A_B.nrows()
        t2 = wcm.scalar_mat(2, N, p0)
        pm = -(M_t + t2) * 2
        qm = (M_t - t2) * (M_t - t2)
        X = A_B * qm - C_B
        Y = A_B * pm - B_B
        Z = B_B * qm - C_B * pm
        return int((X * X - Y * Z).det())

    def lift64(M16):
        ent = [0] * (64 * 64)
        for rb in range(2):
            for cb in range(2):
                for xa in range(4):
                    r0, c0 = (rb * 4 + xa) * 8, (cb * 4 + xa) * 8
                    for i in range(8):
                        for j in range(8):
                            v = int(M16[rb * 8 + i, cb * 8 + j])
                            if v:
                                ent[(r0 + i) * 64 + (c0 + j)] = v
        return flint.nmod_mat(64, 64, ent, p0)

    m27 = 0
    for Dm in range(11, 500):
        got = ev27(Dm)
        if got is None:
            continue
        rD = pow(Dm, exp_s0, p0)
        s = pow((2 * (1 + Dm)) % p0, exp_s0, p0)
        cs = [int(poly(Dm)) for poly in k3_D_p0]
        C_w = wcm.companion_from_monic([(c * pow(cs[-1], -1, p0)) % p0 for c in cs], p0)
        wP0 = (2 + Dm) % p0
        M_wP0_8, M_wP0_16 = wcm.scalar_mat(wP0, 8, p0), wcm.scalar_mat(wP0, 16, p0)
        M_w16 = wcm.kron_nmod(I2, C_w, p0)
        ref = 1
        for s_cur in (s, (p0 - s) % p0):
            inv_t = pow((s_cur - 1) % p0, -1, p0)
            wK2 = (2 * Dm * inv_t * inv_t) % p0
            C_xB0 = wcm.merge_scalar_step1(wP0, wK2, p0)
            Mx = wcm.kron_nmod(C_xB0, I8, p0)
            S = Mx + M_w16
            D_m = Mx - M_w16
            H_m = S - D_m * D_m
            A16, B16, C16 = S * S, (S * H_m) * 2 - (Mx * M_w16) * 16, H_m * H_m
            A64, B64, C64 = lift64(A16), lift64(B16), lift64(C16)
            for rD_cur in (rD, (p0 - rD) % p0):
                u = (1 - rD_cur * inv_t) % p0
                a_val = (2 * u * u) % p0
                S1 = C_w + M_wP0_8
                D1 = C_w - M_wP0_8
                H1 = S1 * a_val - D1 * D1
                A1_inv = (S1 * S1).inv()
                B1 = A1_inv * ((S1 * H1) * 2 - (C_w * M_wP0_8) * ((16 * a_val) % p0))
                C1 = A1_inv * (H1 * H1)
                M_xA1 = wcm.block2_companion(B1, C1, p0)
                rA2 = wcm.merge_quad_mats(M_xA1, M_wP0_16, p0)
                M_xA64 = wcm.kron_nmod(I2, wcm.block2_companion(rA2[0], rA2[1], p0), p0)
                ref = (ref * schur_poly(A64, B64, C64, M_xA64)) % p0
        assert got == ref, f"(13,27) mismatch at Dm={Dm}: {got} vs {ref}"
        m27 += 1
        if m27 >= 20:
            break
    print(f"  (13,27) R-ring vs 64x64 matrix: EXACT MATCH on {m27}/{m27} points!", flush=True)

    print(f"\n=== 2. 60-bit prime ({p60}) 36-core speed & Padé verification ===", flush=True)
    for tkey, n_scan, n_need_hint in [
        ("13_40", 220_000, 26300),
        ("12_37", 92_000, 44200),
        ("12_25", 360_000, 42950),
        ("13_27", 1_500_000, None),
    ]:
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=workers, initializer=_init_chunk_worker, initargs=(tkey, fk3_int, p60)) as ex:
            pts = sorted(pt for ch in ex.map(_eval_chunk, [list(range(11 + i, 11 + n_scan, workers)) for i in range(workers)]) for pt in ch)
        t_samp = time.time() - t0
        n_fit = min(n_need_hint, len(pts) - 6) if n_need_hint else (len(pts) - 6)
        xs = [pt[0] for pt in pts[:n_fit]]
        ys = [pt[1] for pt in pts[:n_fit]]
        fresh = pts[n_fit:n_fit + 6]
        t1 = time.time()
        F_int, M_int = wcm.fast_interpolate_nmod(xs, ys, p60)
        hit = None
        for frac in (0.52, 0.50, 0.48, 0.55, 0.45, 0.60, 0.40, 0.65, 0.35):
            pr = wcm.pade_rat_recon_nmod(F_int, M_int, int(n_fit * frac), p60)
            if pr and all((int(pr[0](dx)) - rv * int(pr[1](dx))) % p60 == 0 for dx, rv in fresh):
                hit = (pr[0].degree(), pr[1].degree())
                break
        t_ip = time.time() - t1
        print(f"  [{tkey} 60-bit] sampled {len(pts)} in {t_samp:.2f}s (36c) | interp+pade={t_ip:.2f}s (1c) | HIT={hit}", flush=True)

    print("\n=== 3. Fixed (13, 28) x-polynomial subset-sum check (Au^(d+1) exact) ===", flush=True)
    def res_quad_general(Py, Au, Bu, Cu, p):
        d = Py.degree()
        U = flint.nmod_poly([0], p)
        V = flint.nmod_poly([int(Py[d])], p)
        Ap = flint.nmod_poly([1], p)
        for k in range(d - 1, -1, -1):
            Ap = Ap * Au
            U, V = Au * V - Bu * U, Ap * int(Py[k]) - Cu * U
        raw = Au * V * V - Bu * U * V + Cu * U * U
        q, rem = divmod(raw, Au ** (d + 1))
        assert rem == 0
        return q

    def pull_back_m1(Py, c_val, p):
        c = c_val % p
        Au = flint.nmod_poly([(c * c) % p, (2 * c) % p, 1], p)
        Hu = flint.nmod_poly([(c - c * c) % p, (1 + 2 * c) % p, (-1) % p], p)
        Bu = flint.nmod_poly([(2 * c) % p, 2], p) * Hu - flint.nmod_poly([0, (16 * c) % p], p)
        Cu = Hu * Hu
        return res_quad_general(Py, Au, Bu, Cu, p)

    inter1, inter2 = (1 << 513) - 1, (1 << 1025) - 1
    for Dm in (12, 18, 28, 36, 52, 77):
        P0 = flint.nmod_poly([(-Dm) % p0, 1], p0)
        PwA = wcm.push_merge_w_monic(wcm.push_merge_w_monic(P0, (1 + Dm) % p0, p0), (1 + Dm) % p0, p0)
        Pw3 = res_quad_monic(PwA, b_cl0, c_cl0, p0)
        Px1 = pull_back_m1(pull_back_m1(pull_back_m1(Pw3, (2 + Dm) % p0, p0), (1 + Dm) % p0, p0), (1 + Dm) % p0, p0)
        _, f1 = Px1.factor()
        bs1 = 1
        for f, e in f1:
            for _ in range(e):
                bs1 |= (bs1 << f.degree())
        inter1 &= bs1

        cs = [int(poly(Dm)) for poly in k3_D_p0]
        Pk3 = flint.nmod_poly([(c * pow(cs[-1], -1, p0)) % p0 for c in cs], p0)
        Pu3 = res_quad_monic(Pk3, b_cl0, c_cl0, p0)
        Px2 = pull_back_m1(pull_back_m1(pull_back_m1(Pu3, (2 + Dm) % p0, p0), (1 + Dm) % p0, p0), (1 + Dm) % p0, p0)
        _, f2 = Px2.factor()
        bs2 = 1
        for f, e in f2:
            for _ in range(e):
                bs2 |= (bs2 << f.degree())
        inter2 &= bs2
        if Dm in (12, 18):
            print(f"  Dm={Dm}: deg(Px1)={Px1.degree()} top={sorted([f.degree() for f,_ in f1], reverse=True)[:6]} | "
                  f"deg(Px2)={Px2.degree()} top={sorted([f.degree() for f,_ in f2], reverse=True)[:6]}", flush=True)
    s1 = [k for k in range(513) if (inter1 >> k) & 1]
    s2 = [k for k in range(1025) if (inter2 >> k) & 1]
    print(f"  6-pt Px1(deg 512) subset-sum count={len(s1)}: {s1[:10]} ... {s1[-4:]}", flush=True)
    print(f"  6-pt Px2(deg 1024) subset-sum count={len(s2)}: {s2[:10]} ... {s2[-4:]}", flush=True)


# ==============================================================================
# Full 36-Core 60-Bit Checkpointed CRT Driver
# ==============================================================================
SPECS = {
    "13_40": {"m": 13, "n": 40, "q": 3, "deg_n": 13312, "deg_e": 12288, "max_primes": 1800, "desc": "R-ring K3^3 (q=3)"},
    "12_25": {"m": 12, "n": 25, "q": 2, "deg_n": 22144, "deg_e": 20608, "max_primes": 2800, "desc": "R-ring K3^2+M_alpha(K2) (q=2)"},
    "12_37": {"m": 12, "n": 37, "q": 3, "deg_n": 22528, "deg_e": 21504, "max_primes": 2800, "desc": "R-ring K3^2+K2 (q=3)"},
    "13_27": {"m": 13, "n": 27, "q": 2, "deg_n": 26096, "deg_e": 24048, "max_primes": 3400, "desc": "R-ring K3^2+M_alpha(K2)+K2 (q=2)"},
}


def solve_target(tkey, workers=36, force=False, refresh_plot=True):
    spec = SPECS[tkey]
    m, n, q_const = spec["m"], spec["n"], spec["q"]
    tag = f"{m:03d}_{n:03d}"
    cert_p = LOCAL / f"rupert_{tag}/cert_{tag}.json"
    if cert_p.exists() and not force:
        if json.loads(cert_p.read_text(encoding="utf-8")).get("poly_lambda"):
            print(f"[SKIP] ({m},{n}) already certified.", flush=True)
            return

    fk3_int = wcm.load_fk3_int_lists()
    meta_p = LOCAL / f"crt_rring_{tag}.meta.json"
    ckpt_p = LOCAL / f"crt_rring_{tag}.jsonl"
    cand_p = LOCAL / f"crt_rring_{tag}.cand.json"

    if meta_p.exists() and not force:
        md = json.loads(meta_p.read_text(encoding="utf-8"))
        deg_n, deg_e, n_pts = int(md["deg_n"]), int(md["deg_e"]), int(md["n_pts"])
    else:
        assert spec["deg_n"] is not None, f"Set deg_n/deg_e for {tkey} from --probe-only first."
        deg_n, deg_e = spec["deg_n"], spec["deg_e"]
        n_pts = deg_n + deg_e + 256
        meta_p.write_text(json.dumps({"deg_n": deg_n, "deg_e": deg_e, "n_pts": n_pts}), encoding="utf-8")

    cd = json.loads(cert_p.read_text(encoding="utf-8"))
    lam_hint = mp.mpf(cd["primal_verification"]["lambda_exact_str"])
    D_hint = lam_hint - q_const

    print(f"\n======================================================================", flush=True)
    print(f"=== Solving ({m}, {n}) [{spec['desc']} | deg_n={deg_n}, deg_e={deg_e}, n_pts={n_pts}, {workers}w] ===", flush=True)
    t0 = time.time()

    cand_asc = None
    n_primes = 0
    if cand_p.exists() and not force:
        cobj = json.loads(cand_p.read_text(encoding="utf-8"))
        cand_asc = cobj["cand_asc"]
        n_primes = int(cobj["n_primes"])
        print(f"  Loaded reconstructed N(D) from {cand_p} ({n_primes} primes)", flush=True)
    else:
        seen_p, M_crt, U_crt = set(), 1, None
        p_cur = int(sp.prevprime(1 << 60))

        def add_prime(p, u_p, ckpt_fh=None):
            nonlocal M_crt, U_crt, n_primes
            seen_p.add(p)
            if ckpt_fh is not None:
                ckpt_fh.write(json.dumps({"p": p, "u": u_p}) + "\n")
            if U_crt is None:
                U_crt, M_crt, n_primes = list(u_p), p, 1
            else:
                inv_M = pow(M_crt % p, -1, p)
                for j in range(deg_n):
                    U_crt[j] += M_crt * (((u_p[j] - (U_crt[j] % p)) * inv_M) % p)
                M_crt *= p
                n_primes += 1

        if ckpt_p.exists() and not force:
            with ckpt_p.open("r", encoding="utf-8") as fh:
                for ln in fh:
                    if not ln.strip():
                        continue
                    rec = json.loads(ln)
                    p, u_p = int(rec["p"]), rec["u"]
                    if p not in seen_p and len(u_p) == deg_n:
                        add_prime(p, u_p, ckpt_fh=None)
                        p_cur = min(p_cur, int(sp.prevprime(p)))
            print(f"  Resumed {n_primes} primes ({M_crt.bit_length()} bits)", flush=True)

        def next_p():
            nonlocal p_cur
            while p_cur in seen_p or (p_cur % 4 != 3):
                p_cur = int(sp.prevprime(p_cur))
            pr = p_cur
            p_cur = int(sp.prevprime(p_cur))
            return pr

        probe_idxs = sorted({0, 1, deg_n // 5, (2 * deg_n) // 5, (3 * deg_n) // 5, (4 * deg_n) // 5, deg_n - 1})
        prev_probes = None
        min_check = max(144, int(deg_n * 0.045))

        with ProcessPoolExecutor(
            max_workers=workers,
            initializer=_init_prime_worker,
            initargs=(tkey, fk3_int, deg_n, n_pts),
        ) as pex, ckpt_p.open("a", encoding="utf-8") as ckpt_fh:
            pending = {pex.submit(_eval_one_prime, next_p()) for _ in range(workers)}
            last_chk = n_primes
            tb = time.time()
            while n_primes < spec["max_primes"] and pending:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                for fut in done:
                    p_out, u_out = fut.result()
                    pending.add(pex.submit(_eval_one_prime, next_p()))
                    if u_out is not None:
                        add_prime(p_out, u_out, ckpt_fh=ckpt_fh)
                if n_primes - last_chk < workers:
                    continue
                ckpt_fh.flush()
                print(
                    f"  [CRT ({m:2d},{n:2d})] +{n_primes - last_chk:2d} in {time.time()-tb:5.2f}s | "
                    f"total={n_primes:4d} ({M_crt.bit_length():6d} bits) | elapsed={time.time()-t0:6.1f}s",
                    flush=True,
                )
                last_chk = n_primes
                tb = time.time()
                if n_primes < min_check:
                    continue
                probes = [sw.rat_recon(U_crt[idx], M_crt) for idx in probe_idxs]
                if any(x is None for x in probes):
                    prev_probes = None
                    continue
                if prev_probes is None or probes != prev_probes:
                    prev_probes = probes
                    print("    -> probe coeffs reconstructed; waiting 1 batch to confirm stability...", flush=True)
                    continue
                print(f"    -> probes stabilized! Running {deg_n}-coeff rational reconstruction...", flush=True)
                tr = time.time()
                rats = wcm.parallel_rat_recon(U_crt, M_crt, n_procs=workers)
                if rats is None:
                    print("    -> full rational recon not yet ready (continuing)", flush=True)
                    prev_probes = None
                    continue
                lcm_d = 1
                for _, dj in rats:
                    lcm_d = math.lcm(lcm_d, dj)
                cand = [nj * (lcm_d // dj) for nj, dj in rats] + [lcm_d]
                _, cand = sw.normalize_fmpz_poly(flint.fmpz_poly(cand))
                print(f"    -> recon done in {time.time()-tr:.2f}s; verifying on 2 fresh 60-bit primes...", flush=True)
                fresh_ps = []
                while len(fresh_ps) < 2:
                    pr_chk = next_p()
                    if cand[-1] % pr_chk != 0:
                        fresh_ps.append(pr_chk)
                f_res = list(pex.map(_eval_one_prime, fresh_ps))
                ok_fresh = all(
                    u_chk is not None
                    and all((cand[j] * pow(cand[-1] % p_chk, -1, p_chk)) % p_chk == u_chk[j] for j in range(deg_n))
                    for p_chk, u_chk in f_res
                )
                if ok_fresh:
                    cand_asc = cand
                    cand_p.write_text(json.dumps({"n_primes": n_primes, "cand_asc": cand_asc}), encoding="utf-8")
                    print(f"  [CONVERGED ({m},{n})] Exact N(D) deg={deg_n} verified on 2 fresh primes ({n_primes} primes, {time.time()-t0:.1f}s)!", flush=True)
                    for fut in pending:
                        fut.cancel()
                    break
                print("    -> fresh-prime check failed; resuming CRT...", flush=True)
                prev_probes = None

    assert cand_asc is not None, f"({m},{n}) did not converge within {spec['max_primes']} primes"

    tf = time.time()
    w_fp = flint.fmpz_poly(cand_asc)
    _, facs = w_fp.factor()
    print(f"  FLINT factored N(D) over Z in {time.time()-tf:.2f}s -> {sorted([(f.degree(), e) for f, e in facs], reverse=True)}", flush=True)
    h_cand = max(len(str(abs(c))) for c in cand_asc if c != 0)
    with mp.workdps(max(700, h_cand + 300)):
        picked = sw.flint_pick_irred_factor(w_fp, D_hint)
    assert picked is not None, f"Failed to match irreducible factor to D_hint on ({m},{n})"
    cd_asc = picked[2]
    hd = max(len(str(abs(c))) for c in cd_asc if c != 0)
    _, c_lam = sw.flint_shift_poly(cd_asc, -q_const)
    h_lam = max(len(str(abs(c))) for c in c_lam if c != 0)

    with mp.workdps(max(700, hd + 300)):
        D_ex = sw.newton_root_mp(cd_asc, D_hint, target_dps=120)
        assert D_ex is not None and abs(D_ex - D_hint) < mp.mpf("1e-45")
        lam_ex = D_ex + q_const
        M_ex = mp.mpf(1) / mp.sqrt(lam_ex)

    with mp.workdps(max(700, h_lam + 250)):
        cM_asc = sw.flint_poly_M_from_lambda(c_lam, M_ex)

    cert_new = sw.certify_and_persist(
        m, n, c_lam, cM_asc, M_ex, lam_ex,
        {"name": f"rring_pade_60bit_crt_{workers}p", "resultant_deg": deg_n, "crt_primes": n_primes},
        f"Solved via {spec['desc']} + 60-bit FLINT R-ring Padé-CRT ({n_primes} primes); verified unreduced in certify.py.",
    )
    pv = cert_new["primal_verification"]
    print(
        f"  [CERTIFIED ({m:2d},{n:2d}) in {time.time()-t0:.1f}s] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1}, "
        f"h_D={hd}d | stiefel={pv['stiefel_max_residual']} rel_k={pv['minpoly_lambda_rel_residual']}",
        flush=True,
    )

    if (m, n) == (12, 25) and (LOCAL / "rupert_024_050/cert_024_050.json").exists():
        c50 = sw.certify_and_persist(
            24, 50, c_lam, cM_asc, M_ex, lam_ex,
            {"name": "composite_direct_sum_lift", "source": "(12,25)", "gcd": 2},
            "Composite direct-sum lift from (12,25) (gcd=2); verified unreduced in certify.py.",
        )
        pv50 = c50["primal_verification"]
        print(
            f"  [CERTIFIED (24,50) LIFT] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1} | "
            f"stiefel={pv50['stiefel_max_residual']} rel_k={pv50['minpoly_lambda_rel_residual']}",
            flush=True,
        )

    if refresh_plot and Path("plot_poly_degree_map.py").exists():
        subprocess.run([sys.executable, "plot_poly_degree_map.py", "--m-max", "13"], check=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--probe-only", action="store_true")
    ap.add_argument("--targets", nargs="+", default=["13_40", "12_25", "12_37"])
    ap.add_argument("--workers", type=int, default=36)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    if args.probe_only:
        run_probe_suite(workers=args.workers)
        return
    for tkey in args.targets:
        solve_target(tkey, workers=args.workers, force=args.force)


if __name__ == "__main__":
    main()
