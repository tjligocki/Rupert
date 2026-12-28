#!/usr/bin/env python3
"""Checkpointed 36-core 60-bit FLINT CRT solver for (11, 34) [q=3, r=1, deg_res=14,848]."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent.parent, _Path(__file__).resolve().parent.parent,):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import json
import math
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
DEG_RES = 14848
N_PTS = DEG_RES + 1
N_FRESH = 3

_W_FK3 = None


def _init_worker(fk3_int):
    global _W_FK3
    _W_FK3 = fk3_int


def res_quad_elim(P_x, a, b_y, c_y, p):
    d = P_x.degree()
    inv_a = pow(a, -1, p)
    B = b_y * inv_a
    C = c_y * inv_a
    u = flint.nmod_poly([0], p)
    v = flint.nmod_poly([int(P_x[d])], p)
    for k in range(d - 1, -1, -1):
        u, v = v - u * B, flint.nmod_poly([int(P_x[k])], p) - u * C
    return ((v * v) * a - b_y * u * v + c_y * u * u) * pow(a, d - 1, p)


def push_merge_with_ell(P_A, ell_A, w_B, p):
    rA = pow(int(P_A((-w_B) % p)), 2, p)
    if rA == 0:
        return None, 0
    P_out = wcm.push_merge_w_monic(P_A, w_B, p)
    if P_out is None:
        return None, 0
    return P_out, (pow(ell_A, 4, p) * rA) % p


def eval_11_34_pt(D_m, p, exp_s, s2_p, fk3_D_polys):
    rD = pow(D_m, exp_s, p)
    if (rD * rD) % p != D_m:
        return None
    r1 = pow((1 + D_m) % p, exp_s, p)
    if (r1 * r1) % p != (1 + D_m) % p:
        return None
    r3 = pow((3 + D_m) % p, exp_s, p)
    if (r3 * r3) % p != (3 + D_m) % p:
        return None

    cs = [int(poly(D_m)) for poly in fk3_D_polys]
    if cs[-1] == 0:
        return None
    fy_coeffs = [0] * 17
    for j in range(9):
        fy_coeffs[2 * j] = cs[j]
    P_Y = flint.nmod_poly(fy_coeffs, p)

    P0 = flint.nmod_poly([(-(3 + D_m)) % p, 1], p)
    P1, ell1 = push_merge_with_ell(P0, 1, D_m, p)
    if P1 is None:
        return None
    P2, ell2 = push_merge_with_ell(P1, ell1, D_m, p)
    if P2 is None:
        return None

    s_val = (s2_p * r1) % p
    s2D = (s2_p * rD) % p
    L = r3
    L2 = (3 + D_m) % p

    prod_v = 1
    for s_cur in (s_val, (p - s_val) % p):
        t = (s_cur - 1) % p
        if t == 0:
            return None
        sZ = (s2D * pow(t, -1, p)) % p
        wL = (sZ * sZ) % p
        P_Xw, ell_X = push_merge_with_ell(P2, ell2, wL, p)
        if P_Xw is None:
            return None
        px_coeffs = [0] * 17
        for j in range(9):
            px_coeffs[2 * j] = int(P_Xw[j])
        P_X = flint.nmod_poly(px_coeffs, p)
        ell_pow = pow(ell_X, 32, p)

        a_c = (wL + L2) % p
        if a_c == 0:
            return None
        diff2 = (wL - L2) % p
        rhs = (diff2 * diff2) % p
        for eps in (1, -1):
            k4 = (4 * eps * sZ * L) % p
            b_y = flint.nmod_poly([((-2 * a_c + k4) * s2_p) % p, (-k4) % p], p)
            c_y = flint.nmod_poly([(4 * a_c - 2 * k4 - rhs) % p, ((-2 * a_c + k4) * s2_p) % p, a_c], p)
            H_y = res_quad_elim(P_X, a_c, b_y, c_y, p)
            if H_y.degree() != 32:
                return None
            prod_v = (prod_v * ell_pow * int(P_Y.resultant(H_y))) % p

    return (prod_v * pow((1 + 2 * D_m) % p, 2560, p)) % p


def _eval_one_prime(p):
    exp_s = (p + 1) // 4
    s2_p = pow(2, exp_s, p)
    fk3_D_polys = [flint.nmod_poly([c % p for c in arr], p) for arr in _W_FK3]

    xs, ys = [], []
    fresh = []
    d_cur = 11
    while len(fresh) < N_FRESH:
        v = eval_11_34_pt(d_cur, p, exp_s, s2_p, fk3_D_polys)
        if v is not None:
            if len(xs) < N_PTS:
                xs.append(d_cur)
                ys.append(v)
            else:
                fresh.append((d_cur, v))
        d_cur += 1

    P_rec, _ = wcm.fast_interpolate_nmod(xs, ys, p)
    if P_rec.degree() != DEG_RES:
        return (p, None)
    if not all(int(P_rec(dx)) == rv for dx, rv in fresh):
        return (p, None)

    inv_lc = pow(int(P_rec[DEG_RES]), -1, p)
    return (p, [(int(P_rec[j]) * inv_lc) % p for j in range(DEG_RES)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=36)
    ap.add_argument("--max-primes", type=int, default=2400)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    m, n, q_const = 11, 34, 3
    cert_p = LOCAL / "rupert_011_034/cert_011_034.json"
    cd = json.loads(cert_p.read_text(encoding="utf-8"))
    if cd.get("poly_lambda") and not args.force:
        print(f"[SKIP] (11, 34) already certified (deg={cd['poly_lambda']['degree']}).")
        return

    lam_hint = mp.mpf(cd["primal_verification"]["lambda_exact_str"])
    D_hint = lam_hint - q_const
    fk3_int = wcm.load_fk3_int_lists()

    ckpt_p = LOCAL / "crt_11_34.jsonl"
    seen_p, M_crt, U_crt, n_primes = set(), 1, None, 0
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
            for j in range(DEG_RES):
                U_crt[j] += M_crt * (((u_p[j] - U_crt[j]) * inv_M) % p)
            M_crt *= p
            n_primes += 1

    t0 = time.time()
    if ckpt_p.exists():
        with ckpt_p.open("r", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.strip():
                    continue
                rec = json.loads(ln)
                p, u_p = int(rec["p"]), rec["u"]
                if p not in seen_p and len(u_p) == DEG_RES:
                    add_prime(p, u_p, ckpt_fh=None)
                    p_cur = min(p_cur, int(sp.prevprime(p)))
        print(f"Resumed {n_primes} 60-bit primes ({M_crt.bit_length()} bits) in {time.time()-t0:.1f}s", flush=True)

    def next_p():
        nonlocal p_cur
        while p_cur in seen_p or (p_cur % 8 != 7):
            p_cur = int(sp.prevprime(p_cur))
        pr = p_cur
        p_cur = int(sp.prevprime(p_cur))
        return pr

    print(f"=== Solving (11, 34) [deg_res={DEG_RES}, 60-bit CRT, {args.workers} workers] ===", flush=True)
    probe_idxs = sorted({0, 1, 128, 129, DEG_RES // 5, (2 * DEG_RES) // 5, (3 * DEG_RES) // 5, (4 * DEG_RES) // 5, DEG_RES - 1})
    prev_probes = None
    cand_asc = None
    report_step = args.workers
    min_check_primes = 180

    with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker, initargs=(fk3_int,)) as pex, \
         ckpt_p.open("a", encoding="utf-8") as ckpt_fh:
        pending = {pex.submit(_eval_one_prime, next_p()) for _ in range(args.workers)}
        last_chk = n_primes
        tb = time.time()
        while n_primes < args.max_primes and pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for fut in done:
                p_out, u_out = fut.result()
                pending.add(pex.submit(_eval_one_prime, next_p()))
                if u_out is not None:
                    add_prime(p_out, u_out, ckpt_fh=ckpt_fh)

            if n_primes - last_chk < report_step:
                continue
            ckpt_fh.flush()
            rate = (n_primes - last_chk) / max(1e-6, time.time() - tb)
            print(
                f"  [CRT (11,34)] +{n_primes - last_chk:2d} in {time.time()-tb:5.2f}s ({rate:.2f} p/s) | "
                f"total={n_primes:4d} ({M_crt.bit_length():6d} bits) | elapsed={time.time()-t0:6.1f}s",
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

            print(f"    -> probes stabilized! Running {DEG_RES}-coeff rational reconstruction...", flush=True)
            tr = time.time()
            rats = wcm.parallel_rat_recon(U_crt, M_crt, n_procs=args.workers)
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
            ok_fresh = True
            for p_chk, u_chk in f_res:
                if u_chk is None:
                    ok_fresh = False
                    break
                inv_lc = pow(cand[-1] % p_chk, -1, p_chk)
                if any((cand[j] * inv_lc) % p_chk != u_chk[j] for j in range(DEG_RES)):
                    ok_fresh = False
                    break

            if ok_fresh:
                cand_asc = cand
                print(
                    f"  [CONVERGED (11,34)] Exact N(D) deg={DEG_RES} verified on 2 fresh 60-bit primes "
                    f"({n_primes} primes, {time.time()-t0:.1f}s)!",
                    flush=True,
                )
                for fut in pending:
                    fut.cancel()
                break

            print("    -> fresh-prime verification failed; resuming CRT...", flush=True)
            prev_probes = None

    assert cand_asc is not None, f"(11,34) did not converge within {args.max_primes} primes"

    # Strip exact trivial linear powers (D, 1+D, 3+D) before FLINT Z-factorization
    w_fp = flint.fmpz_poly(cand_asc)
    for lin_c, lbl in (([0, 1], "D"), ([1, 1], "D+1"), ([3, 1], "D+3")):
        lin_p = flint.fmpz_poly(lin_c)
        cnt = 0
        while True:
            q_div, r_div = divmod(w_fp, lin_p)
            if r_div == 0:
                w_fp = q_div
                cnt += 1
            else:
                break
        if cnt:
            print(f"  Stripped ({lbl})^{cnt} -> remaining deg={w_fp.degree()}", flush=True)

    tf = time.time()
    _, facs = w_fp.factor()
    f_degs = sorted([(f.degree(), e) for f, e in facs if f.degree() > 0], reverse=True)
    print(f"  FLINT factored over Z in {time.time()-tf:.2f}s -> factor (deg, mult)={f_degs}", flush=True)

    picked = sw.flint_pick_irred_factor(w_fp, D_hint)
    assert picked is not None, "Failed to match irreducible factor to D_hint on (11, 34)"
    cd_asc = picked[2]
    hd = max(len(str(abs(c))) for c in cd_asc if c != 0)
    _, c_lam = sw.flint_shift_poly(cd_asc, -q_const)
    h_lam = max(len(str(abs(c))) for c in c_lam if c != 0)
    print(f"  Matched physical factor: deg={len(cd_asc)-1}, h_D={hd}d, h_lam={h_lam}d, lc={cd_asc[-1]}, c0={cd_asc[0]}", flush=True)

    with mp.workdps(max(700, hd + 300)):
        D_ex = sw.newton_root_mp(cd_asc, D_hint, target_dps=120)
        assert D_ex is not None and abs(D_ex - D_hint) < mp.mpf("1e-45")
        lam_ex = D_ex + q_const
        M_ex = mp.mpf(1) / mp.sqrt(lam_ex)

    with mp.workdps(max(700, h_lam + 250)):
        cM_asc = sw.flint_poly_M_from_lambda(c_lam, M_ex)

    meta = {
        "name": f"coupler_k3_wchain_60bit_crt_{args.workers}p",
        "resultant_deg": DEG_RES,
        "crt_primes": n_primes,
    }
    cert_new = sw.certify_and_persist(
        m, n, c_lam, cM_asc, M_ex, lam_ex, meta,
        f"Solved via exact K3 + 3-step w-chain + L2-hub coupler + 60-bit FLINT CRT ({n_primes} primes); verified unreduced in certify.py.",
    )
    pv = cert_new["primal_verification"]
    print(
        f"  [CERTIFIED (11,34) in {time.time()-t0:.1f}s] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1}, "
        f"h_D={hd}d | stiefel={pv['stiefel_max_residual']} rel_k={pv['minpoly_lambda_rel_residual']}",
        flush=True,
    )


if __name__ == "__main__":
    main()
