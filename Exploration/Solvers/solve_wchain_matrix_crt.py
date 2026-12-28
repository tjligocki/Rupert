#!/usr/bin/env python3
"""Unified checkpointed pure-FLINT w-chain & 32x32 commuting-matrix CRT solver.
Supports: 10_21 (K3^2+L2), 8_49 (L2+S1^5), 12_49 (L2+K3^3)."""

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

import sweep_exact_m9_to_m13 as sw

sys.set_int_max_str_digits(0)
mp.mp.dps = 600
LOCAL = Path("Local")


# ==============================================================================
# Core FLINT Polynomial & Matrix Primitives
# ==============================================================================
def push_merge_w_monic(P_A, w_B, p):
    d = P_A.degree()
    wB = w_B % p
    A = flint.nmod_poly([wB * wB % p, (2 * wB) % p, 1], p)
    H = flint.nmod_poly([(wB - wB * wB) % p, (1 + 2 * wB) % p, (-1) % p], p)
    B = flint.nmod_poly([(2 * wB) % p, 2], p) * H - flint.nmod_poly([0, (16 * wB) % p], p)
    C = H * H
    g, s, _ = A.xgcd(P_A)
    if g.degree() > 0:
        return None
    inv_A = (s * pow(int(g[0]), -1, p)) % P_A
    b_pol, c_pol = (B * inv_A) % P_A, (C * inv_A) % P_A
    n2 = 2 * d
    entries = [0] * (n2 * n2)
    for i in range(d):
        entries[i * n2 + (d + i)] = 1
    x_poly = flint.nmod_poly([0, 1], p)
    cur_b, cur_c = b_pol, c_pol
    for j in range(d):
        for i in range(d):
            vb, vc = int(cur_b[i]), int(cur_c[i])
            if vc:
                entries[(d + i) * n2 + j] = (p - vc) % p
            if vb:
                entries[(d + i) * n2 + (d + j)] = (p - vb) % p
        if j + 1 < d:
            cur_b = (cur_b * x_poly) % P_A
            cur_c = (cur_c * x_poly) % P_A
    return flint.nmod_mat(n2, n2, entries, p).charpoly()


def fast_interpolate_nmod(xs, ys, p):
    n = len(xs)
    tree = [[flint.nmod_poly([(p - x) % p, 1], p) for x in xs]]
    while len(tree[-1]) > 1:
        prev = tree[-1]
        tree.append([prev[i] * prev[i + 1] if i + 1 < len(prev) else prev[i] for i in range(0, len(prev), 2)])
    M_poly = tree[-1][0]
    rems = [M_poly.derivative()]
    for level in reversed(tree[:-1]):
        nxt = []
        for idx, poly in enumerate(rems):
            c0 = 2 * idx
            nxt.append(poly % level[c0])
            if c0 + 1 < len(level):
                nxt.append(poly % level[c0 + 1])
        rems = nxt
    cur = [flint.nmod_poly([(ys[i] * pow(int(rems[i][0]), -1, p)) % p], p) for i in range(n)]
    for lvl_idx in range(len(tree) - 1):
        level = tree[lvl_idx]
        cur = [cur[i] * level[i + 1] + cur[i + 1] * level[i] if i + 1 < len(cur) else cur[i] for i in range(0, len(cur), 2)]
    return cur[0], M_poly


def pade_rat_recon_nmod(F, M_poly, deg_num_max, p):
    r0, r1 = M_poly, F
    t0, t1 = flint.nmod_poly([0], p), flint.nmod_poly([1], p)
    while r1.degree() > deg_num_max:
        q = r0 // r1
        r0, r1 = r1, r0 % r1
        t0, t1 = t1, t0 - q * t1
    if r1 == 0 or t1 == 0:
        return None
    g = r1.gcd(t1)
    if g.degree() > 0:
        r1 = r1 // g
        t1 = t1 // g
    inv_lc = pow(int(r1[r1.degree()]), -1, p)
    return r1 * inv_lc, t1 * inv_lc


def eye_nmod(n, p):
    ent = [0] * (n * n)
    for i in range(n):
        ent[i * n + i] = 1
    return flint.nmod_mat(n, n, ent, p)


def scalar_mat(val, n, p):
    v = val % p
    ent = [0] * (n * n)
    for i in range(n):
        ent[i * n + i] = v
    return flint.nmod_mat(n, n, ent, p)


def companion_from_monic(coeffs_asc, p):
    d = len(coeffs_asc) - 1
    ent = [0] * (d * d)
    for i in range(d - 1):
        ent[(i + 1) * d + i] = 1
    for i in range(d):
        ent[i * d + (d - 1)] = (-coeffs_asc[i]) % p
    return flint.nmod_mat(d, d, ent, p)


def kron_nmod(A, B, p):
    m, n = A.nrows(), B.nrows()
    mn = m * n
    a_lst = [[int(A[i, j]) for j in range(m)] for i in range(m)]
    b_lst = [[int(B[k, l]) for l in range(n)] for k in range(n)]
    ent = [0] * (mn * mn)
    for i in range(m):
        for j in range(m):
            aij = a_lst[i][j]
            if not aij:
                continue
            for k in range(n):
                row_off = (i * n + k) * mn + j * n
                bk = b_lst[k]
                for l in range(n):
                    if bk[l]:
                        ent[row_off + l] = (aij * bk[l]) % p
    return flint.nmod_mat(mn, mn, ent, p)


def block2_companion(B_tilde, C_tilde, p):
    N = B_tilde.nrows()
    n2 = 2 * N
    ent = [0] * (n2 * n2)
    for i in range(N):
        ent[(N + i) * n2 + i] = 1
        for j in range(N):
            vc = int(C_tilde[i, j])
            vb = int(B_tilde[i, j])
            if vc:
                ent[i * n2 + (N + j)] = (p - vc) % p
            if vb:
                ent[(N + i) * n2 + (N + j)] = (p - vb) % p
    return flint.nmod_mat(n2, n2, ent, p)


def block2_diag(M, p):
    N = M.nrows()
    n2 = 2 * N
    ent = [0] * (n2 * n2)
    for i in range(N):
        for j in range(N):
            v = int(M[i, j])
            if v:
                ent[i * n2 + j] = v
                ent[(N + i) * n2 + (N + j)] = v
    return flint.nmod_mat(n2, n2, ent, p)


def merge_quad_mats(M_x, M_w, p):
    S = M_x + M_w
    D_mat = M_x - M_w
    A_mat = S * S
    try:
        A_inv = A_mat.inv()
    except ZeroDivisionError:
        return None
    H_mat = S - D_mat * D_mat
    B_mat = (S * H_mat) * 2 - (M_x * M_w) * 16
    C_mat = H_mat * H_mat
    return A_inv * B_mat, A_inv * C_mat


def schur_close_det(B_tilde, C_tilde, M_target, p):
    N = B_tilde.nrows()
    two_I = scalar_mat(2, N, p)
    U = -B_tilde - (M_target + two_I) * 2
    T_m2 = M_target - two_I
    V = -C_tilde + T_m2 * T_m2
    return int((V * V - U * V * B_tilde + U * U * C_tilde).det())


def merge_scalar_step1(x0, wB, p):
    s = (x0 + wB) % p
    a = (s * s) % p
    if a == 0:
        return None
    inv_a = pow(a, -1, p)
    d = (x0 - wB) % p
    h = (s - d * d) % p
    b = (2 * s * h - 16 * x0 * wB) % p
    c = (h * h) % p
    return companion_from_monic([(c * inv_a) % p, (b * inv_a) % p, 1], p)


def lift_B0w_to_32(M16, p):
    ent = [0] * (32 * 32)
    for rb in range(2):
        for cb in range(2):
            for xa in range(2):
                r0 = (rb * 2 + xa) * 8
                c0 = (cb * 2 + xa) * 8
                for i in range(8):
                    for j in range(8):
                        v = int(M16[rb * 8 + i, cb * 8 + j])
                        if v:
                            ent[(r0 + i) * 32 + (c0 + j)] = v
    return flint.nmod_mat(32, 32, ent, p)


# ==============================================================================
# Per-Point Evaluators (for p == 3 mod 4)
# ==============================================================================
def build_point_evaluator(target_key, fk3_coeffs_int, p):
    exp_sqrt = (p + 1) // 4
    if target_key == "8_49":
        def eval_pt(D_m):
            disc = (2 * (1 + D_m)) % p
            if disc == 0:
                return None
            s = pow(disc, exp_sqrt, p)
            if (s * s) % p != disc:
                return None
            P = flint.nmod_poly([(-(6 + D_m)) % p, 1], p)
            for _ in range(5):
                P = push_merge_w_monic(P, D_m, p)
                if P is None:
                    return None
            prod_v = 1
            for t_val in ((s - 1) % p, (p - s - 1) % p):
                if t_val == 0:
                    return None
                wL = (2 * D_m * pow((t_val * t_val) % p, -1, p)) % p
                Q_cl = flint.nmod_poly([((wL - 2) * (wL - 2)) % p, (-2 * (wL + 2)) % p, 1], p)
                prod_v = (prod_v * int(P.resultant(Q_cl))) % p
            return prod_v
        return eval_pt

    fk3_D_polys = [flint.nmod_poly([c % p for c in arr], p) for arr in fk3_coeffs_int]
    I_2 = eye_nmod(2, p)
    I_8 = eye_nmod(8, p)

    def companion_fk3(D_m):
        cs = [int(poly(D_m)) for poly in fk3_D_polys]
        if cs[-1] == 0:
            return None
        inv_lc = pow(cs[-1], -1, p)
        return companion_from_monic([(c * inv_lc) % p for c in cs], p)

    if target_key == "10_21":
        def eval_pt(D_m):
            disc = (2 * (1 + D_m)) % p
            if disc == 0:
                return None
            s = pow(disc, exp_sqrt, p)
            if (s * s) % p != disc:
                return None
            C_w = companion_fk3(D_m)
            if C_w is None:
                return None
            M_d0_8 = scalar_mat((2 + D_m) % p, 8, p)
            resA = merge_quad_mats(M_d0_8, C_w, p)
            if resA is None:
                return None
            M_xA_16 = block2_companion(resA[0], resA[1], p)
            M_xA_32 = kron_nmod(I_2, M_xA_16, p)
            M_w16 = kron_nmod(I_2, C_w, p)
            prod_v = 1
            for t_val in ((s - 1) % p, (p - s - 1) % p):
                if t_val == 0:
                    return None
                wL = (2 * D_m * pow((t_val * t_val) % p, -1, p)) % p
                C_xB0 = merge_scalar_step1((2 + D_m) % p, wL, p)
                if C_xB0 is None:
                    return None
                M_xB0_16 = kron_nmod(C_xB0, I_8, p)
                resB = merge_quad_mats(M_xB0_16, M_w16, p)
                if resB is None:
                    return None
                B32 = lift_B0w_to_32(resB[0], p)
                C32 = lift_B0w_to_32(resB[1], p)
                prod_v = (prod_v * schur_close_det(B32, C32, M_xA_32, p)) % p
            return prod_v
        return eval_pt

    if target_key == "12_49":
        def eval_pt(D_m):
            disc = (2 * (1 + D_m)) % p
            if disc == 0:
                return None
            s = pow(disc, exp_sqrt, p)
            if (s * s) % p != disc:
                return None
            C_w = companion_fk3(D_m)
            if C_w is None:
                return None
            M_w16 = kron_nmod(I_2, C_w, p)
            M_w32 = block2_diag(M_w16, p)
            prod_v = 1
            for t_val in ((s - 1) % p, (p - s - 1) % p):
                if t_val == 0:
                    return None
                wL = (2 * D_m * pow((t_val * t_val) % p, -1, p)) % p
                C_x1 = merge_scalar_step1((4 + D_m) % p, wL, p)
                if C_x1 is None:
                    return None
                res2 = merge_quad_mats(kron_nmod(C_x1, I_8, p), M_w16, p)
                if res2 is None:
                    return None
                M_x2 = block2_companion(res2[0], res2[1], p)
                res3 = merge_quad_mats(M_x2, M_w32, p)
                if res3 is None:
                    return None
                prod_v = (prod_v * schur_close_det(res3[0], res3[1], M_w32, p)) % p
            return prod_v
        return eval_pt

    raise ValueError(f"Unsupported target: {target_key}")


# ==============================================================================
# Multiprocessing Worker Functions
# ==============================================================================
_W_TARGET = None
_W_FK3 = None
_W_DEGN = None
_W_NPTS = None


def _init_worker(target_key, fk3_coeffs_int, deg_n, n_pts):
    global _W_TARGET, _W_FK3, _W_DEGN, _W_NPTS
    _W_TARGET = target_key
    _W_FK3 = fk3_coeffs_int
    _W_DEGN = deg_n
    _W_NPTS = n_pts


def _eval_one_prime(p):
    eval_pt = build_point_evaluator(_W_TARGET, _W_FK3, p)
    xs, ys = [], []
    d_cur = 11
    while len(xs) < _W_NPTS:
        rv = eval_pt(d_cur)
        if rv is not None:
            xs.append(d_cur)
            ys.append(rv)
        d_cur += 1
    F_int, M_int = fast_interpolate_nmod(xs, ys, p)
    res = pade_rat_recon_nmod(F_int, M_int, _W_DEGN + 40, p)
    if res is None:
        return (p, None)
    N_p, _ = res
    if N_p.degree() != _W_DEGN:
        return (p, None)
    return (p, [int(N_p[j]) for j in range(_W_DEGN)])


def _rat_recon_chunk(args):
    sys.set_int_max_str_digits(0)
    chunk, M_crt = args
    out = []
    for x in chunk:
        rr = sw.rat_recon(x, M_crt)
        if rr is None:
            return None
        out.append(rr)
    return out


def parallel_rat_recon(U_crt, M_crt, n_procs=8):
    chunk_sz = max(1, (len(U_crt) + n_procs - 1) // n_procs)
    chunks = [(U_crt[i : i + chunk_sz], M_crt) for i in range(0, len(U_crt), chunk_sz)]
    with ProcessPoolExecutor(max_workers=n_procs) as pex:
        parts = list(pex.map(_rat_recon_chunk, chunks))
    if any(pt is None for pt in parts):
        return None
    return [rr for pt in parts for rr in pt]


def load_fk3_int_lists():
    w_s, D_s = sp.symbols("w D")
    F_K3_expr = sp.sympify(
        json.load((LOCAL / "universal_F_K3.json").open(encoding="utf-8"))["F_K3_w_D"],
        locals={"w": w_s, "D": D_s},
    )
    F_K3_poly_w = sp.Poly(F_K3_expr, w_s)
    deg_wk = F_K3_poly_w.degree()
    out = []
    for j in range(deg_wk + 1):
        cj = sp.Poly(F_K3_poly_w.nth(j), D_s)
        out.append([int(cj.nth(i)) for i in range(cj.degree() + 1)])
    return out


def auto_size_first_prime(target_key, fk3_coeffs_int, init_pts, p0):
    t0 = time.time()
    eval_pt = build_point_evaluator(target_key, fk3_coeffs_int, p0)
    xs, ys = [], []
    d_cur = 11
    while len(xs) < init_pts:
        rv = eval_pt(d_cur)
        if rv is not None:
            xs.append(d_cur)
            ys.append(rv)
        d_cur += 1
    fresh = []
    while len(fresh) < 5:
        rv = eval_pt(d_cur)
        if rv is not None:
            fresh.append((d_cur, rv))
        d_cur += 1
    F_int, M_int = fast_interpolate_nmod(xs, ys, p0)
    for frac in (0.52, 0.50, 0.48, 0.55, 0.45, 0.60, 0.40):
        res = pade_rat_recon_nmod(F_int, M_int, int(init_pts * frac), p0)
        if res is None:
            continue
        Np, Ep = res
        if all((int(Np(dx)) - rv * int(Ep(dx))) % p0 == 0 for dx, rv in fresh):
            dt = time.time() - t0
            deg_n, deg_e = Np.degree(), Ep.degree()
            tight_pts = deg_n + deg_e + 160
            return deg_n, deg_e, tight_pts, dt, [int(Np[j]) for j in range(deg_n)]
    raise RuntimeError(f"Auto-sizing Padé failed on {target_key} with init_pts={init_pts}")


# ==============================================================================
# Per-Target Driver
# ==============================================================================
TARGET_SPECS = {
    "10_21": {"m": 10, "n": 21, "q": 2, "init_pts": 8400, "max_primes": 750, "desc": "32x32 matrix w-chain K3^2+L2"},
    "8_49":  {"m": 8,  "n": 49, "q": 6, "init_pts": 9800, "max_primes": 850, "desc": "pure-FLINT w-chain L2+S1^5"},
    "12_49": {"m": 12, "n": 49, "q": 4, "init_pts": 14400, "max_primes": 1200, "desc": "32x32 matrix w-chain L2+K3^3"},
}


def solve_target(target_key, n_workers=8, force=False, refresh_plot=True):
    spec = TARGET_SPECS[target_key]
    m, n, q_const = spec["m"], spec["n"], spec["q"]
    tag = f"{m:03d}_{n:03d}"
    cert_p = LOCAL / f"rupert_{tag}/cert_{tag}.json"
    if cert_p.exists() and not force:
        cd_chk = json.load(cert_p.open(encoding="utf-8"))
        if cd_chk.get("poly_lambda"):
            print(f"\n[SKIP] ({m},{n}) already certified (deg_k={cd_chk['poly_lambda']['degree']}).", flush=True)
            return

    print(f"\n======================================================================", flush=True)
    print(f"=== Solving ({m}, {n}) [{spec['desc']}, {n_workers} workers] ===", flush=True)
    t0 = time.time()

    cd = json.load(cert_p.open(encoding="utf-8"))
    lam_hint = mp.mpf(cd["primal_verification"]["lambda_exact_str"])
    D_hint = lam_hint - q_const
    fk3_int = None if target_key == "8_49" else load_fk3_int_lists()

    ckpt_p = LOCAL / f"crt_wchain_{tag}.jsonl"
    meta_p = LOCAL / f"crt_wchain_{tag}.meta.json"
    seen_p, M_crt, U_crt, n_primes = set(), 1, None, 0
    p_cur = 1073741783  # == 3 mod 4

    def add_prime(p, u_p, deg_n_val, ckpt_fh=None):
        nonlocal M_crt, U_crt, n_primes
        seen_p.add(p)
        if ckpt_fh is not None:
            ckpt_fh.write(json.dumps({"p": p, "u": u_p}) + "\n")
        if U_crt is None:
            U_crt, M_crt, n_primes = list(u_p), p, 1
        else:
            inv_M = pow(M_crt % p, -1, p)
            for j in range(deg_n_val):
                U_crt[j] += M_crt * (((u_p[j] - U_crt[j]) * inv_M) % p)
            M_crt *= p
            n_primes += 1

    if ckpt_p.exists() and meta_p.exists():
        meta_d = json.load(meta_p.open(encoding="utf-8"))
        deg_n, deg_e, n_pts = int(meta_d["deg_n"]), int(meta_d["deg_e"]), int(meta_d["n_pts"])
        with ckpt_p.open("r", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.strip():
                    continue
                rec = json.loads(ln)
                p, u_p = int(rec["p"]), rec["u"]
                if p not in seen_p and len(u_p) == deg_n:
                    add_prime(p, u_p, deg_n, ckpt_fh=None)
                    p_cur = min(p_cur, int(sp.prevprime(p)))
        print(f"  Resumed {n_primes} primes ({M_crt.bit_length()} bits) | deg_n={deg_n}, deg_e={deg_e}, n_pts={n_pts}", flush=True)
    else:
        print(f"  Auto-sizing prime 1 (p={p_cur}, init_pts={spec['init_pts']})...", flush=True)
        deg_n, deg_e, n_pts, dt1, u_p0 = auto_size_first_prime(target_key, fk3_int, spec["init_pts"], p_cur)
        meta_p.write_text(json.dumps({"deg_n": deg_n, "deg_e": deg_e, "n_pts": n_pts}), encoding="utf-8")
        with ckpt_p.open("a", encoding="utf-8") as ckpt_fh:
            add_prime(p_cur, u_p0, deg_n, ckpt_fh=ckpt_fh)
        p_cur = int(sp.prevprime(p_cur))
        print(
            f"  Prime 1 verified (5 fresh pts) in {dt1:.2f}s -> deg(N)={deg_n}, deg(E)={deg_e}, "
            f"tight n_pts={n_pts} (~{dt1 * (n_pts / spec['init_pts']) / n_workers:.2f}s/prime est)",
            flush=True,
        )

    def next_p():
        nonlocal p_cur
        while p_cur in seen_p or (p_cur % 4 != 3):
            p_cur = int(sp.prevprime(p_cur))
        pr = p_cur
        p_cur = int(sp.prevprime(p_cur))
        return pr

    probe_idxs = sorted({0, 1, deg_n // 5, (2 * deg_n) // 5, (3 * deg_n) // 5, (4 * deg_n) // 5, deg_n - 1})
    prev_probes = None
    cand_asc = None
    report_step = 16
    min_check_primes = 128

    with ProcessPoolExecutor(max_workers=n_workers, initializer=_init_worker, initargs=(target_key, fk3_int, deg_n, n_pts)) as pex, \
         ckpt_p.open("a", encoding="utf-8") as ckpt_fh:
        pending = {pex.submit(_eval_one_prime, next_p()) for _ in range(n_workers)}
        last_chk = n_primes
        tb = time.time()
        while n_primes < spec["max_primes"] and pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for fut in done:
                p_out, u_out = fut.result()
                pending.add(pex.submit(_eval_one_prime, next_p()))
                if u_out is not None:
                    add_prime(p_out, u_out, deg_n, ckpt_fh=ckpt_fh)

            if n_primes - last_chk < report_step:
                continue
            ckpt_fh.flush()
            print(
                f"  [CRT ({m:2d},{n:2d})] +{n_primes - last_chk:2d} in {time.time() - tb:5.2f}s | "
                f"total={n_primes:3d} ({M_crt.bit_length():5d} bits) | elapsed={time.time() - t0:6.1f}s",
                flush=True,
            )
            last_chk = n_primes
            tb = time.time()

            if n_primes < min_check_primes:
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
            rats = parallel_rat_recon(U_crt, M_crt, n_procs=n_workers)
            if rats is None:
                print("    -> full rational recon not yet ready (continuing)", flush=True)
                prev_probes = None
                continue

            lcm_d = 1
            for _, dj in rats:
                lcm_d = math.lcm(lcm_d, dj)
            cand = [nj * (lcm_d // dj) for nj, dj in rats] + [lcm_d]
            _, cand = sw.normalize_fmpz_poly(flint.fmpz_poly(cand))
            print(f"    -> recon done in {time.time() - tr:.2f}s; verifying on 2 fresh primes...", flush=True)

            fresh_ps = []
            while len(fresh_ps) < 2:
                pr_chk = next_p()
                if cand[-1] % pr_chk != 0:
                    fresh_ps.append(pr_chk)
            f_res = list(pex.map(_eval_one_prime, fresh_ps))
            ok_fresh = True
            for p_chk, u_chk in f_res:
                if u_chk is None:
                    ok_fresh = False
                    break
                inv_lc = pow(cand[-1] % p_chk, -1, p_chk)
                if any((cand[j] * inv_lc) % p_chk != u_chk[j] for j in range(deg_n)):
                    ok_fresh = False
                    break

            if ok_fresh:
                cand_asc = cand
                print(
                    f"  [CONVERGED ({m},{n})] Exact N(D) deg={deg_n} verified on 2 fresh primes "
                    f"({n_primes} primes, {time.time() - t0:.1f}s)!",
                    flush=True,
                )
                for fut in pending:
                    fut.cancel()
                break

            print("    -> fresh-prime verification failed; resuming CRT...", flush=True)
            prev_probes = None

    assert cand_asc is not None, f"({m},{n}) did not converge within {spec['max_primes']} primes"

    tf = time.time()
    w_fp = flint.fmpz_poly(cand_asc)
    _, facs = w_fp.factor()
    f_degs = sorted(f.degree() for f, _ in facs if f.degree() > 0)
    print(f"  FLINT factored N(D) over Z in {time.time() - tf:.2f}s -> factor degs={f_degs}", flush=True)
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

    meta = {
        "name": f"matrix_wchain_pade_crt_{n_workers}p",
        "resultant_deg": deg_n,
        "crt_primes": n_primes,
    }
    cert_new = sw.certify_and_persist(
        m, n, c_lam, cM_asc, M_ex, lam_ex, meta,
        f"Solved via {spec['desc']} + Padé CRT ({n_primes} primes) + FLINT; verified unreduced in certify.py.",
    )
    pv = cert_new["primal_verification"]
    print(
        f"  [CERTIFIED ({m:2d},{n:2d}) in {time.time() - t0:.1f}s] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1}, "
        f"h_D={hd}d | stiefel={pv['stiefel_max_residual']} rel_k={pv['minpoly_lambda_rel_residual']}",
        flush=True,
    )

    if (m, n) == (10, 21) and (LOCAL / "rupert_020_042/cert_020_042.json").exists():
        c42 = sw.certify_and_persist(
            20, 42, c_lam, cM_asc, M_ex, lam_ex,
            {"name": "composite_direct_sum_lift", "source": "(10,21)", "gcd": 2},
            "Composite direct-sum lift from (10,21) (gcd=2); verified unreduced in certify.py.",
        )
        pv42 = c42["primal_verification"]
        print(
            f"  [CERTIFIED (20,42) LIFT] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1} | "
            f"stiefel={pv42['stiefel_max_residual']} rel_k={pv42['minpoly_lambda_rel_residual']}",
            flush=True,
        )

    if refresh_plot and Path("plot_poly_degree_map.py").exists():
        subprocess.run([sys.executable, "plot_poly_degree_map.py", "--m-max", "13"], check=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--targets", nargs="+", default=["10_21", "8_49"],
                    help="Subset of: 10_21 8_49 12_49")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    for t_key in args.targets:
        solve_target(t_key, n_workers=args.workers, force=args.force)


if __name__ == "__main__":
    main()
