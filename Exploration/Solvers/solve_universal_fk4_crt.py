#!/usr/bin/env python3
"""Checkpointed 36-core 30-bit msolve + FLINT CRT lifter for Local/universal_F_K4.json over Z."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent, _Path(__file__).resolve().parent):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import ast
import json
import math
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

import q2_r1_trees as q2t
import solve_wchain_matrix_crt as wcm
import sweep_exact_m9_to_m13 as sw

sys.set_int_max_str_digits(0)
mp.mp.dps = 120

LOCAL = Path("Local")
MSOLVE = shutil.which("msolve")
P0_REF = 1073741783
N_FIT = 460
N_FRESH = 6
DEG_LCM_EXP = 180


def _eval_k4_pt(args):
    Dm, p = args
    exp_s = (p + 1) // 4
    S1 = pow(Dm, exp_s, p)
    S2 = pow((1 + Dm) % p, exp_s, p)
    invS2 = pow(S2, -1, p)
    r = (S1 * invS2) % p
    r2 = (r * r) % p
    m2ri = (-2 * r * invS2) % p
    i2m1 = (invS2 * invS2 - 1) % p
    S1sq = Dm % p
    S2sq = (1 + Dm) % p
    m2S1 = (-2 * S1) % p
    m2S2 = (-2 * S2) % p
    mS1 = (-S1) % p
    mS2 = (-S2) % p
    mInvS2 = (-invS2) % p
    c3 = (-Dm) % p
    c4 = (-1 - Dm) % p
    pm1 = p - 1

    polys = [
        f"a0^2 + a1^2 + a4^2 + a4^2*tau^2 + {pm1}",
        f"{r2}*a0^2 + {m2ri}*a0 + a2^2 + a3^2 + u2^2 + {i2m1}",
        f"{S1sq}*a1^2 + {m2S1}*a1 + {S2sq}*a2^2 + {m2S2}*a2 + C4^2 + C4^2*tau^2 + {c3}",
        f"{S2sq}*a3^2 + {m2S2}*a3 + U4^2 + U4^2*tau^2 + {c4}",
        f"a4*tau*u2 + {mInvS2}*a0 + {r}*a0^2",
        f"a4*C4 + a4*C4*tau^2 + {S1}*a1^2 + {pm1}*a1",
        f"u2*C4*tau + {S2}*a2^2 + {pm1}*a2",
        f"u2*U4 + {S2}*a3^2 + {pm1}*a3",
        f"tau*U4 + {S1}*a4 + C4 + {pm1}",
        f"sK + {mS1}*a4*tau + {mS2}*u2 + {pm1}*C4*tau + {pm1}*U4",
    ]
    ms_txt = "a0, a1, a2, a3, a4, C4, u2, U4, tau, sK\n" + f"{p}\n" + ",\n".join(polys) + "\n"

    with tempfile.TemporaryDirectory() as td:
        in_p, out_p = Path(td) / "k4.ms", Path(td) / "k4.out"
        in_p.write_text(ms_txt, encoding="utf-8")
        proc = subprocess.run(
            [MSOLVE, "-t", "1", "-P", "2", "-f", str(in_p), "-o", str(out_p)],
            capture_output=True, text=True, timeout=60,
        )
        if proc.returncode != 0 or not out_p.exists():
            return (Dm, None)
        data = ast.literal_eval(out_p.read_text(encoding="utf-8").strip().rstrip(":"))

    rur = data[1][5][1]
    coeffs = rur[0][1]
    if len(coeffs) != 129 or any(coeffs[i] != 0 for i in range(1, 129, 2)):
        return (Dm, None)
    w_coeffs = [coeffs[2 * i] % p for i in range(65)]
    if w_coeffs[64] == 0:
        return (Dm, None)
    inv_lc = pow(w_coeffs[64], -1, p)
    return (Dm, [(c * inv_lc) % p for c in w_coeffs[:64]])


def _clear_from_p0_json():
    obj = json.loads((LOCAL / "universal_F_K4_mod_p0.json").read_text(encoding="utf-8"))
    p0 = int(obj["p"])
    cm = obj["coeffs_rat_mod_p"]
    num_p = [flint.nmod_poly(cm[str(j)]["num"], p0) for j in range(64)]
    den_p = [flint.nmod_poly(cm[str(j)]["den"], p0) for j in range(64)]
    lcm_d = flint.nmod_poly([1], p0)
    for j in range(64):
        lcm_d = (lcm_d * den_p[j]) // lcm_d.gcd(den_p[j])
    lcm_d = lcm_d * pow(int(lcm_d[lcm_d.degree()]), -1, p0)
    cleared = [num_p[j] * (lcm_d // den_p[j]) for j in range(64)] + [lcm_d]
    g = cleared[0]
    for poly in cleared[1:]:
        g = g.gcd(poly)
    assert g.degree() == 0 and lcm_d.degree() == DEG_LCM_EXP
    degs = [poly.degree() for poly in cleared]
    flat = [int(poly[k]) for poly in cleared for k in range(poly.degree() + 1)]
    return p0, degs, flat, cleared


def eval_fk4_prime(p, degs_ref, ex, n_fit=N_FIT, n_fresh=N_FRESH):
    exp_s = (p + 1) // 4
    ds = []
    d_cur = 11
    target_ds = n_fit + n_fresh + 12
    while len(ds) < target_ds:
        r1 = pow(d_cur, exp_s, p)
        r2 = pow((1 + d_cur) % p, exp_s, p)
        if (r1 * r1) % p == d_cur and (r2 * r2) % p == (1 + d_cur) % p:
            ds.append(d_cur)
        d_cur += 1

    pts = [r for r in ex.map(_eval_k4_pt, [(d, p) for d in ds]) if r[1] is not None]
    if len(pts) < n_fit + n_fresh:
        return None
    xs = [r[0] for r in pts[:n_fit]]
    fresh = pts[n_fit:n_fit + n_fresh]

    # Recover lcm_den from sample coeffs via Padé
    lcm_d = flint.nmod_poly([1], p)
    for j in (0, 1, 2, 32, 62, 63):
        ys = [r[1][j] for r in pts[:n_fit]]
        F_int, M_int = wcm.fast_interpolate_nmod(xs, ys, p)
        hit = None
        for frac in (0.58, 0.55, 0.52, 0.50, 0.62, 0.48):
            pr = wcm.pade_rat_recon_nmod(F_int, M_int, int(n_fit * frac), p)
            if pr and all((int(pr[0](dx)) - rv[j] * int(pr[1](dx))) % p == 0 for dx, rv in fresh):
                hit = pr
                break
        if hit is None:
            return None
        lcm_d = (lcm_d * hit[1]) // lcm_d.gcd(hit[1])

    lcm_d = lcm_d * pow(int(lcm_d[lcm_d.degree()]), -1, p)
    e_vals = [int(lcm_d(x)) for x in xs]
    e_fresh = [int(lcm_d(dx)) for dx, _ in fresh]

    cleared = []
    for j in range(64):
        ys_cl = [(pts[i][1][j] * e_vals[i]) % p for i in range(n_fit)]
        Pj, _ = wcm.fast_interpolate_nmod(xs, ys_cl, p)
        if all(int(Pj(fresh[k][0])) == (fresh[k][1][j] * e_fresh[k]) % p for k in range(n_fresh)):
            cleared.append(Pj)
            continue
        # Rare extra denominator factor not seen in sample coeffs
        ys = [r[1][j] for r in pts[:n_fit]]
        F_int, M_int = wcm.fast_interpolate_nmod(xs, ys, p)
        hit = None
        for frac in (0.58, 0.55, 0.52, 0.50, 0.62, 0.48):
            pr = wcm.pade_rat_recon_nmod(F_int, M_int, int(n_fit * frac), p)
            if pr and all((int(pr[0](dx)) - rv[j] * int(pr[1](dx))) % p == 0 for dx, rv in fresh):
                hit = pr
                break
        if hit is None:
            return None
        extra = hit[1] // lcm_d.gcd(hit[1])
        if extra.degree() > 0:
            extra = extra * pow(int(extra[extra.degree()]), -1, p)
            lcm_d = lcm_d * extra
            e_vals = [int(lcm_d(x)) for x in xs]
            e_fresh = [int(lcm_d(dx)) for dx, _ in fresh]
            cleared = [c * extra for c in cleared]
        cleared.append(hit[0] * (lcm_d // hit[1]))

    cleared.append(lcm_d)
    g = cleared[0]
    for poly in cleared[1:]:
        g = g.gcd(poly)
    if g.degree() > 0:
        cleared = [poly // g for poly in cleared]
    lc_top = int(cleared[64][DEG_LCM_EXP]) if cleared[64].degree() == DEG_LCM_EXP else 0
    if lc_top == 0:
        return None
    inv_top = pow(lc_top, -1, p)
    cleared = [poly * inv_top for poly in cleared]
    if any(cleared[j].degree() > degs_ref[j] for j in range(65)):
        return None
    return [int(cleared[j][k]) for j in range(65) for k in range(degs_ref[j] + 1)]


def verify_p0_fast():
    p0, degs, _, cleared = _clear_from_p0_json()
    exp_s = (p0 + 1) // 4
    ds = []
    d_cur = 50000
    while len(ds) < 5:
        r1 = pow(d_cur, exp_s, p0)
        r2 = pow((1 + d_cur) % p0, exp_s, p0)
        if (r1 * r1) % p0 == d_cur and (r2 * r2) % p0 == (1 + d_cur) % p0:
            ds.append(d_cur)
        d_cur += 1
    t0 = time.time()
    for Dm in ds:
        _, got = _eval_k4_pt((Dm, p0))
        assert got is not None, f"msolve failed at Dm={Dm}"
        inv_c64 = pow(int(cleared[64](Dm)), -1, p0)
        ref = [(int(cleared[j](Dm)) * inv_c64) % p0 for j in range(64)]
        assert got == ref, f"Mismatch at Dm={Dm}!"
    dt = time.time() - t0
    print(f"[OK] Zero-SymPy msolve K4 evaluator matched universal_F_K4_mod_p0.json on 5/5 unseen points in {dt:.2f}s ({dt/5:.2f}s/pt, {sum(d+1 for d in degs)} total coeffs).")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-p0", action="store_true")
    ap.add_argument("--workers", type=int, default=36)
    ap.add_argument("--max-primes", type=int, default=200)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    if args.verify_p0:
        verify_p0_fast()
        return

    out_p = LOCAL / "universal_F_K4.json"
    if out_p.exists() and not args.force:
        print(f"[SKIP] {out_p} already exists (use --force to rebuild).")
        return

    p0, degs_ref, flat_p0, _ = _clear_from_p0_json()
    n_tot = len(flat_p0)
    ckpt_p = LOCAL / "crt_fk4.jsonl"
    seen_p, M_crt, U_crt, n_primes = set(), 1, None, 0
    p_cur = p0

    def add_prime(p, u_p, ckpt_fh=None):
        nonlocal M_crt, U_crt, n_primes
        seen_p.add(p)
        if ckpt_fh is not None:
            ckpt_fh.write(json.dumps({"p": p, "u": u_p}) + "\n")
            ckpt_fh.flush()
        if U_crt is None:
            U_crt, M_crt, n_primes = list(u_p), p, 1
        else:
            inv_M = pow(M_crt % p, -1, p)
            for j in range(n_tot):
                U_crt[j] += M_crt * (((u_p[j] - (U_crt[j] % p)) * inv_M) % p)
            M_crt *= p
            n_primes += 1

    if ckpt_p.exists() and not args.force:
        with ckpt_p.open("r", encoding="utf-8") as fh:
            for ln in fh:
                if not ln.strip():
                    continue
                rec = json.loads(ln)
                p, u_p = int(rec["p"]), rec["u"]
                if p not in seen_p and len(u_p) == n_tot:
                    add_prime(p, u_p, ckpt_fh=None)
                    p_cur = min(p_cur, int(sp.prevprime(p)))
        print(f"Resumed {n_primes} primes ({M_crt.bit_length()} bits) for F_K4(w, D)", flush=True)
    else:
        with ckpt_p.open("w", encoding="utf-8") as ckpt_fh:
            add_prime(p0, flat_p0, ckpt_fh=ckpt_fh)
        p_cur = int(sp.prevprime(p0))
        print(f"Seeded prime 1 from universal_F_K4_mod_p0.json (p={p0}, {n_tot} coeffs)", flush=True)

    def next_p():
        nonlocal p_cur
        while p_cur in seen_p or (p_cur % 4 != 3):
            p_cur = int(sp.prevprime(p_cur))
        pr = p_cur
        p_cur = int(sp.prevprime(p_cur))
        return pr

    probe_idxs = sorted({0, 1, 124, n_tot // 4, n_tot // 2, (3 * n_tot) // 4, n_tot - 2})
    prev_probes = None
    cand_int = None
    t0 = time.time()

    with ProcessPoolExecutor(max_workers=args.workers) as ex, ckpt_p.open("a", encoding="utf-8") as ckpt_fh:
        while n_primes < args.max_primes:
            p = next_p()
            tp = time.time()
            u_p = eval_fk4_prime(p, degs_ref, ex)
            if u_p is None:
                print(f"  [SKIP prime {p}] Padé/degree check failed ({time.time()-tp:.2f}s)", flush=True)
                continue
            add_prime(p, u_p, ckpt_fh=ckpt_fh)
            print(
                f"  [F_K4 CRT] prime #{n_primes:3d} (p={p}) in {time.time()-tp:5.2f}s | "
                f"bits={M_crt.bit_length():5d} | elapsed={time.time()-t0:6.1f}s",
                flush=True,
            )
            if n_primes < 12 or (n_primes % 4 != 0):
                continue
            probes = [sw.rat_recon(U_crt[idx], M_crt) for idx in probe_idxs]
            if any(x is None for x in probes):
                prev_probes = None
                continue
            if prev_probes is None or probes != prev_probes:
                prev_probes = probes
                print("    -> probe coeffs reconstructed; waiting 4 primes to confirm stability...", flush=True)
                continue

            print(f"    -> probes stabilized! Reconstructing all {n_tot} coefficients...", flush=True)
            rats = wcm.parallel_rat_recon(U_crt, M_crt, n_procs=args.workers)
            if rats is None:
                print("    -> full rational recon not yet ready (continuing)", flush=True)
                prev_probes = None
                continue
            lcm_d = 1
            for _, dj in rats:
                lcm_d = math.lcm(lcm_d, dj)
            cand = [nj * (lcm_d // dj) for nj, dj in rats]
            g_all = 0
            for v in cand:
                g_all = math.gcd(g_all, abs(v))
            if g_all > 1:
                cand = [v // g_all for v in cand]
            if cand[-1] < 0:
                cand = [-v for v in cand]

            # Verify on 2 fresh unseen 30-bit primes via msolve
            ok_fresh = True
            for _ in range(2):
                p_chk = next_p()
                while cand[-1] % p_chk == 0:
                    p_chk = next_p()
                u_chk = eval_fk4_prime(p_chk, degs_ref, ex)
                if u_chk is None:
                    ok_fresh = False
                    break
                inv_top = pow(cand[-1] % p_chk, -1, p_chk)
                if any((cand[j] * inv_top) % p_chk != u_chk[j] for j in range(n_tot)):
                    ok_fresh = False
                    break
            if ok_fresh:
                cand_int = cand
                print(f"  [CONVERGED F_K4] Exact integer F_K4(w, D) verified on 2 fresh primes ({n_primes} primes, {time.time()-t0:.1f}s)!", flush=True)
                break
            print("    -> fresh-prime verification failed; resuming CRT...", flush=True)
            prev_probes = None

    assert cand_int is not None, f"F_K4 did not converge within {args.max_primes} primes"

    # Unpack into 65 coefficient lists C_j(D) (ascending in D)
    coeffs_w_D = []
    pos = 0
    for d in degs_ref:
        coeffs_w_D.append(cand_int[pos:pos + d + 1])
        pos += d + 1

    # Verify against cert_011_023.json to 120 dps
    c23 = json.loads((LOCAL / "rupert_011_023/cert_011_023.json").read_text(encoding="utf-8"))
    pv23 = c23["primal_verification"]
    M23 = mp.mpf(pv23["M_exact_str"])
    D23 = mp.mpf(pv23["lambda_exact_str"]) - 2
    s1, s2 = mp.sqrt(D23) * M23, mp.sqrt(1 + D23) * M23
    wK4 = (q2t._mp_k4(s1, s2, M23)[0] / M23) ** 2

    val = mp.mpf(0)
    abs_sum = mp.mpf(0)
    wp = mp.mpf(1)
    for arr in coeffs_w_D:
        c = mp.mpf(0)
        for coef in reversed(arr):
            c = c * D23 + coef
        val += c * wp
        abs_sum += abs(c * wp)
        wp *= wK4
    rel_res = abs(val) / abs_sum
    max_h = max(len(str(abs(c))) for row in coeffs_w_D for c in row if c != 0)
    nnz = sum(1 for row in coeffs_w_D for c in row if c != 0)
    print(f"  [VERIFIED (11,23)] |F_K4(w_K4, D_23)|_rel = {mp.nstr(rel_res, 6)} | max_height={max_h}d | nnz={nnz}", flush=True)
    assert rel_res < mp.mpf("1e-45"), f"Residual too large: {rel_res}"

    out_obj = {
        "deg_w": 64,
        "degs_D_by_w": degs_ref,
        "max_deg_D": max(degs_ref),
        "min_deg_D": min(degs_ref),
        "max_coeff_digits": max_h,
        "nnz_terms": nnz,
        "crt_primes_30bit": n_primes,
        "verified_11_23_rel_residual": mp.nstr(rel_res, 8),
        "coeffs_w_D_asc": coeffs_w_D,
    }
    out_p.write_text(json.dumps(out_obj), encoding="utf-8")
    print(f"  [SAVED] {out_p} ({out_p.stat().st_size / (1024*1024):.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
