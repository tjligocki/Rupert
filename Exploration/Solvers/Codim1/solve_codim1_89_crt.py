#!/usr/bin/env python3
"""Solve & certify (8, 9) [Codim1Staircase(8), deg(N)=4064] via checkpointed pure-FLINT CRT
over primes p == 7 mod 8, safely lift matching composite multiples (16,18)/(24,27),
refresh the m<=13 degree map, and auto-size 1 prime of (12, 37)."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent.parent, _Path(__file__).resolve().parent.parent,):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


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

import solve_wchain_matrix_crt as wc
import sweep_exact_m9_to_m13 as sw

sys.set_int_max_str_digits(0)
mp.mp.dps = 600
LOCAL = Path("Local")
DEG_N = 4064
N_PTS = 8320


def push_staircase_monic(P_x, M_val, p):
    d = P_x.degree()
    M = M_val % p
    M2 = (M * M) % p
    one_m_M2 = (1 - M2) % p

    A = flint.nmod_poly([1, 0, 2, 0, 1], p)
    B = flint.nmod_poly([0, (-4 * M) % p, 0, (-4 * M) % p], p)
    C = (
        flint.nmod_poly([0, 0, (4 * M2) % p], p)
        - flint.nmod_poly([1, 0, (-2) % p, 0, 1], p) * flint.nmod_poly([one_m_M2, 0, 1], p)
    )

    g, s, _ = A.xgcd(P_x)
    if g.degree() > 0:
        return None
    inv_A = (s * pow(int(g[0]), -1, p)) % P_x
    b_pol = (B * inv_A) % P_x
    c_pol = (C * inv_A) % P_x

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
            cur_b = (cur_b * x_poly) % P_x
            cur_c = (cur_c * x_poly) % P_x
    return flint.nmod_mat(n2, n2, entries, p).charpoly()


def _eval_89_one_prime(p):
    assert p % 8 == 7
    exp_sqrt = (p + 1) // 4
    s2 = pow(2, exp_sqrt, p)
    assert (s2 * s2) % p == 2

    xs, ys = [], []
    d_cur = 11
    while len(xs) < N_PTS:
        D_m = d_cur % p
        d_cur += 1
        one_p_D = (1 + D_m) % p
        if D_m == 0 or one_p_D == 0:
            continue
        r1 = pow(one_p_D, exp_sqrt, p)
        if (r1 * r1) % p != one_p_D:
            continue
        rD = pow(D_m, exp_sqrt, p)
        if (rD * rD) % p != D_m:
            continue
        M = pow(r1, -1, p)
        M2 = (M * M) % p
        denom = (2 - M2) % p
        if denom == 0:
            continue
        inv_denom = pow(denom, -1, p)
        c1 = (M * rD) % p

        prod_v = 1
        ok = True
        for s2_cur in (s2, p - s2):
            r_cur = (s2_cur * M) % p
            c2 = (M * (2 + r_cur) % p * inv_denom % p * c1) % p
            P = flint.nmod_poly([(-c2) % p, 1], p)
            for _ in range(5):
                P = push_staircase_monic(P, M, p)
                if P is None:
                    ok = False
                    break
            if not ok:
                break
            v_pos = int(P((r_cur - 1) % p))
            v_neg = int(P((1 - r_cur) % p))
            prod_v = (prod_v * v_pos % p * v_neg) % p
        if ok:
            xs.append(D_m)
            ys.append(prod_v)

    F_int, M_int = wc.fast_interpolate_nmod(xs, ys, p)
    res = wc.pade_rat_recon_nmod(F_int, M_int, DEG_N + 40, p)
    if res is None:
        return (p, None)
    Np, _ = res
    if Np.degree() != DEG_N:
        return (p, None)
    return (p, [int(Np[j]) for j in range(DEG_N)])


def solve_8_9(n_workers=8, max_primes=720):
    cert_p = LOCAL / "rupert_008_009/cert_008_009.json"
    cd = json.load(cert_p.open(encoding="utf-8"))
    if cd.get("poly_lambda"):
        print(f"[SKIP] (8, 9) already certified (deg_k={cd['poly_lambda']['degree']}).", flush=True)
        return

    print("======================================================================", flush=True)
    print(f"=== Solving (8, 9) [Codim1Staircase(8), deg(N)={DEG_N}, {n_workers} workers] ===", flush=True)
    t0 = time.time()
    lam_hint = mp.mpf(cd["primal_verification"]["lambda_exact_str"])
    D_hint = lam_hint - 1

    ckpt_p = LOCAL / "crt_codim1_008_009.jsonl"
    seen_p, M_crt, U_crt, n_primes = set(), 1, None, 0
    p_cur = 1073741783  # == 7 mod 8

    def add_prime(p, u_p, ckpt_fh=None):
        nonlocal M_crt, U_crt, n_primes
        seen_p.add(p)
        if ckpt_fh is not None:
            ckpt_fh.write(json.dumps({"p": p, "u": u_p}) + "\n")
        if U_crt is None:
            U_crt, M_crt, n_primes = list(u_p), p, 1
        else:
            inv_M = pow(M_crt % p, -1, p)
            for j in range(DEG_N):
                U_crt[j] += M_crt * (((u_p[j] - U_crt[j]) * inv_M) % p)
            M_crt *= p
            n_primes += 1

    if ckpt_p.exists():
        with ckpt_p.open("r", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.strip():
                    continue
                rec = json.loads(ln)
                p, u_p = int(rec["p"]), rec["u"]
                if p not in seen_p and len(u_p) == DEG_N:
                    add_prime(p, u_p, ckpt_fh=None)
                    p_cur = min(p_cur, int(sp.prevprime(p)))
        print(f"  Resumed {n_primes} primes ({M_crt.bit_length()} bits) from {ckpt_p}", flush=True)

    def next_p():
        nonlocal p_cur
        while p_cur in seen_p or (p_cur % 8 != 7):
            p_cur = int(sp.prevprime(p_cur))
        pr = p_cur
        p_cur = int(sp.prevprime(p_cur))
        return pr

    probe_idxs = sorted({0, 1, DEG_N // 5, (2 * DEG_N) // 5, (3 * DEG_N) // 5, (4 * DEG_N) // 5, DEG_N - 1})
    prev_probes = None
    cand_asc = None

    with ProcessPoolExecutor(max_workers=n_workers) as pex, ckpt_p.open("a", encoding="utf-8") as ckpt_fh:
        pending = {pex.submit(_eval_89_one_prime, next_p()) for _ in range(n_workers)}
        last_chk = n_primes
        tb = time.time()
        while n_primes < max_primes and pending:
            done, pending = wait(pending, return_when=FIRST_COMPLETED)
            for fut in done:
                p_out, u_out = fut.result()
                pending.add(pex.submit(_eval_89_one_prime, next_p()))
                if u_out is not None:
                    add_prime(p_out, u_out, ckpt_fh=ckpt_fh)

            if n_primes - last_chk < 16:
                continue
            ckpt_fh.flush()
            print(
                f"  [CRT ( 8, 9)] +{n_primes - last_chk:2d} in {time.time() - tb:5.2f}s | "
                f"total={n_primes:3d} ({M_crt.bit_length():5d} bits) | elapsed={time.time() - t0:6.1f}s",
                flush=True,
            )
            last_chk = n_primes
            tb = time.time()

            if n_primes < 300:
                continue
            probes = [sw.rat_recon(U_crt[idx], M_crt) for idx in probe_idxs]
            if any(x is None for x in probes):
                prev_probes = None
                continue
            if prev_probes is None or probes != prev_probes:
                prev_probes = probes
                print("    -> probe coeffs reconstructed; waiting 1 batch to confirm stability...", flush=True)
                continue

            print(f"    -> probes stabilized! Running {DEG_N}-coeff rational reconstruction...", flush=True)
            tr = time.time()
            rats = wc.parallel_rat_recon(U_crt, M_crt, n_procs=n_workers)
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
            f_res = list(pex.map(_eval_89_one_prime, fresh_ps))
            ok_fresh = True
            for p_chk, u_chk in f_res:
                if u_chk is None:
                    ok_fresh = False
                    break
                inv_lc = pow(cand[-1] % p_chk, -1, p_chk)
                if any((cand[j] * inv_lc) % p_chk != u_chk[j] for j in range(DEG_N)):
                    ok_fresh = False
                    break

            if ok_fresh:
                cand_asc = cand
                print(
                    f"  [CONVERGED (8, 9)] Exact N(D) deg={DEG_N} verified on 2 fresh primes "
                    f"({n_primes} primes, {time.time() - t0:.1f}s)!",
                    flush=True,
                )
                for fut in pending:
                    fut.cancel()
                break

            print("    -> fresh-prime verification failed; resuming CRT...", flush=True)
            prev_probes = None

    assert cand_asc is not None, f"(8, 9) did not converge within {max_primes} primes"

    tf = time.time()
    w_fp = flint.fmpz_poly(cand_asc)
    _, facs = w_fp.factor()
    f_degs = sorted(f.degree() for f, _ in facs if f.degree() > 0)
    print(f"  FLINT factored N(D) over Z in {time.time() - tf:.2f}s -> factor degs={f_degs}", flush=True)
    picked = sw.flint_pick_irred_factor(w_fp, D_hint)
    assert picked is not None, "Failed to match irreducible factor to D_hint on (8, 9)"
    cd_asc = picked[2]
    hd = max(len(str(abs(c))) for c in cd_asc if c != 0)
    _, c_lam = sw.flint_shift_poly(cd_asc, -1)
    h_lam = max(len(str(abs(c))) for c in c_lam if c != 0)

    with mp.workdps(max(800, hd + 350)):
        D_ex = sw.newton_root_mp(cd_asc, D_hint, target_dps=120)
        assert D_ex is not None and abs(D_ex - D_hint) < mp.mpf("1e-45")
        lam_ex = D_ex + 1
        M_ex = mp.mpf(1) / mp.sqrt(lam_ex)

    with mp.workdps(max(800, h_lam + 300)):
        cM_asc = sw.flint_poly_M_from_lambda(c_lam, M_ex)

    cert_new = sw.certify_and_persist(
        8, 9, c_lam, cM_asc, M_ex, lam_ex,
        {"name": f"codim1_staircase_pade_crt_{n_workers}p", "resultant_deg": DEG_N, "crt_primes": n_primes},
        f"Solved via pure-FLINT Codim1Staircase(8) resultant + Padé CRT ({n_primes} primes) + FLINT; verified unreduced in certify.py.",
    )
    pv = cert_new["primal_verification"]
    print(
        f"  [CERTIFIED ( 8, 9) in {time.time() - t0:.1f}s] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1}, "
        f"h_D={hd}d | stiefel={pv['stiefel_max_residual']} rel_k={pv['minpoly_lambda_rel_residual']}",
        flush=True,
    )

    # Check safe composite direct-sum lifts (16, 18) and (24, 27)
    for k_mult in (2, 3):
        km, kn = 8 * k_mult, 9 * k_mult
        cp_k = LOCAL / f"rupert_{km:03d}_{kn:03d}/cert_{km:03d}_{kn:03d}.json"
        if not cp_k.exists():
            continue
        cdk = json.load(cp_k.open(encoding="utf-8"))
        if cdk.get("poly_lambda"):
            continue
        lam_k = mp.mpf(cdk["primal_verification"]["lambda_exact_str"])
        if abs(lam_k - lam_ex) < mp.mpf("1e-40"):
            ck = sw.certify_and_persist(
                km, kn, c_lam, cM_asc, M_ex, lam_ex,
                {"name": "composite_direct_sum_lift", "source": "(8,9)", "gcd": k_mult},
                f"Composite direct-sum lift from (8,9) (gcd={k_mult}); verified unreduced in certify.py.",
            )
            pvk = ck["primal_verification"]
            print(
                f"  [CERTIFIED ({km:2d},{kn:2d}) LIFT] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1} | "
                f"stiefel={pvk['stiefel_max_residual']} rel_k={pvk['minpoly_lambda_rel_residual']}",
                flush=True,
            )

    if Path("plot_poly_degree_map.py").exists():
        subprocess.run([sys.executable, "plot_poly_degree_map.py", "--m-max", "13"], check=False)


def size_12_37():
    print("\n======================================================================", flush=True)
    print("=== Sizing 1 Prime of Decoupled (12, 37) [S1^2+L2 vs K3^2] (24,000 pts) ===", flush=True)
    p = 1073741783
    exp_sqrt = (p + 1) // 4
    fk3_int = wc.load_fk3_int_lists()
    fk3_D_polys = [flint.nmod_poly([c % p for c in arr], p) for arr in fk3_int]
    I_2 = wc.eye_nmod(2, p)

    def push_close_w_monic(P_A):
        d = P_A.degree()
        b_pol = flint.nmod_poly([(-4) % p, (-2) % p], p) % P_A
        c_pol = flint.nmod_poly([4 % p, (-4) % p, 1], p) % P_A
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

    def eval_1237(D_m):
        disc = (2 * (1 + D_m)) % p
        s = pow(disc, exp_sqrt, p)
        if (s * s) % p != disc:
            return None
        cs = [int(poly(D_m)) for poly in fk3_D_polys]
        if cs[-1] == 0:
            return None
        inv_lc = pow(cs[-1], -1, p)
        C_w = wc.companion_from_monic([(c * inv_lc) % p for c in cs], p)
        res1 = wc.merge_quad_mats(wc.scalar_mat((3 + D_m) % p, 8, p), C_w, p)
        if res1 is None:
            return None
        M_B1 = wc.block2_companion(res1[0], res1[1], p)
        M_w16 = wc.kron_nmod(I_2, C_w, p)
        res2 = wc.merge_quad_mats(M_B1, M_w16, p)
        if res2 is None:
            return None
        ch_B = wc.block2_companion(res2[0], res2[1], p).charpoly()
        P2 = flint.nmod_poly([(-(3 + D_m)) % p, 1], p)
        for _ in range(2):
            P2 = wc.push_merge_w_monic(P2, D_m, p)
            if P2 is None:
                return None
        prod_v = 1
        for t_val in ((s - 1) % p, (p - s - 1) % p):
            if t_val == 0:
                return None
            wL = (2 * D_m * pow((t_val * t_val) % p, -1, p)) % p
            P3 = wc.push_merge_w_monic(P2, wL, p)
            if P3 is None:
                return None
            Q_B = push_close_w_monic(P3)
            prod_v = (prod_v * int(Q_B.resultant(ch_B))) % p
        return prod_v

    t0 = time.time()
    n_pts = 24000
    xs, ys = [], []
    d_cur = 11
    while len(xs) < n_pts:
        rv = eval_1237(d_cur)
        if rv is not None:
            xs.append(d_cur)
            ys.append(rv)
        d_cur += 1
    t_ev = time.time() - t0
    fresh = []
    while len(fresh) < 5:
        rv = eval_1237(d_cur)
        if rv is not None:
            fresh.append((d_cur, rv))
        d_cur += 1
    F_int, M_int = wc.fast_interpolate_nmod(xs, ys, p)
    t_int = time.time() - t0
    found = None
    for frac in (0.50, 0.45, 0.55, 0.40, 0.60, 0.35, 0.65):
        res = wc.pade_rat_recon_nmod(F_int, M_int, int(n_pts * frac), p)
        if res is None:
            continue
        Np, Ep = res
        if all((int(Np(dx)) - rv * int(Ep(dx))) % p == 0 for dx, rv in fresh):
            found = (Np, Ep)
            break
    if found is not None:
        Np, Ep = found
        _, facs = Np.factor()
        fdegs = sorted(f.degree() for f, _ in facs)
        print(
            f"  (12,37) RECOVERED in {time.time() - t0:.2f}s (eval={t_ev:.2f}s, interp={t_int - t_ev:.2f}s)! "
            f"deg(N)={Np.degree()}, deg(E)={Ep.degree()}, fresh_5pt=True, N_factors={fdegs[:12]}",
            flush=True,
        )
    else:
        print(
            f"  (12,37) evaluated {n_pts} pts in {t_ev:.2f}s, interp={t_int - t_ev:.2f}s — "
            f"deg(N)+deg(E) > {n_pts}.",
            flush=True,
        )


if __name__ == "__main__":
    solve_8_9()
    size_12_37()
