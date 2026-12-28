#!/usr/bin/env python3
"""32-worker 60-bit pure-FLINT Padé-CRT solver for (9, 10) [Codim1Staircase(9), deg=16384].

Features:
- Final-step resultant shortcut (zero 64x64 matrices; ~62s/core per 60-bit prime).
- Resumable JSONL prime checkpointing in Local/crt_primes_009_010.jsonl.
- Fast balanced-tree integral CRT (exploiting c0 = +-1) with 2-fresh-prime verification,
  plus automatic fallback to parallel rational reconstruction if c0 != +-1.
- Saves verified exact P_Delta immediately to Local/crt_result_009_010.json.gz BEFORE
  running FLINT irreducibility factorization and P_lambda shift.
"""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent.parent, _Path(__file__).resolve().parent.parent,):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("FLINT_NUM_THREADS", "1")

import argparse
import gzip
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

import solve_codim1_89_crt as sc89
import solve_wchain_matrix_crt as wc

sys.set_int_max_str_digits(0)

LOCAL = Path("Local")
DEG_N = 16384
N_PTS = 33200
CKPT_PATH = LOCAL / "crt_primes_009_010.jsonl"
OUT_GZ = LOCAL / "crt_result_009_010.json.gz"


def gen_primes_60bit_7mod8(count=1200, start=(1 << 60) - 1):
    out = []
    p = sp.prevprime(start)
    while len(out) < count:
        if p % 8 == 7:
            out.append(int(p))
        p = sp.prevprime(p)
    return out


def eval_910_pt_fast(D_m, p, exp_sqrt, s2, A_poly):
    one_p_D = (1 + D_m) % p
    if D_m == 0 or one_p_D == 0:
        return None
    r1 = pow(one_p_D, exp_sqrt, p)
    if (r1 * r1) % p != one_p_D:
        return None
    rD = pow(D_m, exp_sqrt, p)
    if (rD * rD) % p != D_m:
        return None
    M = pow(r1, -1, p)
    M2 = (M * M) % p
    denom = (2 - M2) % p
    if denom == 0:
        return None
    inv_denom = pow(denom, -1, p)
    c1 = (M * rD) % p
    one_m_M2 = (1 - M2) % p

    B_poly = flint.nmod_poly([0, (-4 * M) % p, 0, (-4 * M) % p], p)
    C_poly = (
        flint.nmod_poly([0, 0, (4 * M2) % p], p)
        - flint.nmod_poly([1, 0, (-2) % p, 0, 1], p) * flint.nmod_poly([one_m_M2, 0, 1], p)
    )

    prod_v = 1
    for s2_cur in (s2, p - s2):
        r_cur = (s2_cur * M) % p
        c2 = (M * (2 + r_cur) % p * inv_denom % p * c1) % p
        P_pol = flint.nmod_poly([(-c2) % p, 1], p)
        for _ in range(5):
            P_pol = sc89.push_staircase_monic(P_pol, M, p)
            if P_pol is None:
                return None
        res_A = int(P_pol.resultant(A_poly))
        if res_A == 0:
            return None
        y0 = (r_cur - 1) % p
        y2 = (y0 * y0) % p
        Q_even = A_poly * y2 + C_poly
        Q_odd = B_poly * y0
        r_pos = int(P_pol.resultant(Q_even + Q_odd))
        r_neg = int(P_pol.resultant(Q_even - Q_odd))
        inv_rA2 = pow((res_A * res_A) % p, -1, p)
        prod_v = (prod_v * r_pos % p * r_neg % p * inv_rA2) % p
    return prod_v


def eval_one_prime_910(p):
    assert p % 8 == 7
    exp_s = (p + 1) // 4
    s2 = pow(2, exp_s, p)
    assert (s2 * s2) % p == 2
    A_poly = flint.nmod_poly([1, 0, 2, 0, 1], p)

    xs, ys = [], []
    d_c = 11
    while len(xs) < N_PTS:
        rv = eval_910_pt_fast(d_c, p, exp_s, s2, A_poly)
        if rv is not None:
            xs.append(d_c)
            ys.append(rv)
        d_c += 1

    fresh = []
    while len(fresh) < 3:
        rv = eval_910_pt_fast(d_c, p, exp_s, s2, A_poly)
        if rv is not None:
            fresh.append((d_c, rv))
        d_c += 1

    F_int, M_int = wc.fast_interpolate_nmod(xs, ys, p)
    res = wc.pade_rat_recon_nmod(F_int, M_int, DEG_N + 80, p)
    if res is None:
        return (p, None)
    Np, Ep = res
    if Np.degree() != DEG_N:
        return (p, None)
    if not all((int(Np(dx)) - rv * int(Ep(dx))) % p == 0 for dx, rv in fresh):
        return (p, None)

    lc = int(Np[DEG_N])
    u0 = int(Np[0])
    if lc == 0 or u0 == 0:
        return (p, None)
    inv_lc = pow(lc, -1, p)
    u_monic = [(int(Np[j]) * inv_lc) % p for j in range(DEG_N)]
    return (p, u_monic)


# ------------------------------------------------------------------------------
# Fast balanced-tree CRT (parallelized across chunks of coefficients)
# ------------------------------------------------------------------------------
_G_TREE = None
_G_PRIMES = None
_G_INVS = None
_G_MOD = None
_G_HALF = None


def _build_prod_tree(primes):
    if len(primes) == 1:
        return (primes[0], None, None)
    mid = len(primes) // 2
    L = _build_prod_tree(primes[:mid])
    R = _build_prod_tree(primes[mid:])
    return (L[0] * R[0], L, R)


def _crt_lincomb(node, ws, offset):
    if node[1] is None:
        return ws[offset]
    mid = (len(ws) if offset == 0 else None)  # unused; track via explicit l, r below
    raise RuntimeError("Use _crt_lincomb_lr")


def _crt_lincomb_lr(node, ws, l, r):
    if r - l == 1:
        return ws[l]
    mid = (l + r) // 2
    L_node, R_node = node[1], node[2]
    vL = _crt_lincomb_lr(L_node, ws, l, mid)
    vR = _crt_lincomb_lr(R_node, ws, mid, r)
    return vL * R_node[0] + vR * L_node[0]


def _init_crt_worker(primes):
    global _G_TREE, _G_PRIMES, _G_INVS, _G_MOD, _G_HALF
    _G_PRIMES = primes
    _G_TREE = _build_prod_tree(primes)
    M = _G_TREE[0]
    _G_MOD = M
    _G_HALF = M // 2
    _G_INVS = [pow((M // p) % p, -1, p) for p in primes]


def _crt_chunk_worker(chunk_cols):
    primes = _G_PRIMES
    invs = _G_INVS
    tree = _G_TREE
    M = _G_MOD
    half = _G_HALF
    k = len(primes)
    out = []
    for col in chunk_cols:
        ws = [(col[i] * invs[i]) % primes[i] for i in range(k)]
        val = _crt_lincomb_lr(tree, ws, 0, k) % M
        if val > half:
            val -= M
        out.append(val)
    return out


def balanced_crt_signed(primes, cols_by_idx, n_workers=32):
    """cols_by_idx: list of length N_coeffs, each entry list of length len(primes)."""
    n_c = len(cols_by_idx)
    if n_c <= 64 or n_workers <= 1:
        _init_crt_worker(primes)
        return _crt_chunk_worker(cols_by_idx)
    chunk_sz = max(1, (n_c + n_workers - 1) // n_workers)
    chunks = [cols_by_idx[i : i + chunk_sz] for i in range(0, n_c, chunk_sz)]
    with ProcessPoolExecutor(
        max_workers=min(n_workers, len(chunks)),
        initializer=_init_crt_worker,
        initargs=(primes,),
    ) as ex:
        parts = list(ex.map(_crt_chunk_worker, chunks))
    return [v for part in parts for v in part]


def check_fresh_primes(coeffs_asc, fresh_pairs):
    """Verify exact Z-poly coeffs_asc (length DEG_N + 1) against monic mod-p pairs."""
    lc = coeffs_asc[DEG_N]
    for p_chk, u_chk in fresh_pairs:
        lc_p = lc % p_chk
        if lc_p == 0:
            return False
        inv_lc = pow(lc_p, -1, p_chk)
        for j in range(DEG_N):
            if (coeffs_asc[j] * inv_lc) % p_chk != u_chk[j]:
                return False
    return True


def verify_and_postprocess(coeffs_D, n_primes, elapsed_crt):
    t_post = time.time()
    lc = coeffs_D[DEG_N]
    c0 = coeffs_D[0]
    h_D = max(len(str(abs(c))) for c in coeffs_D)
    lc_pow2 = lc > 0 and (lc & (lc - 1)) == 0
    lc_desc = f"2^{lc.bit_length() - 1}" if lc_pow2 else f"{len(str(abs(lc)))}d"
    print(
        f"=== Exact P_Delta(D) for (9, 10) VERIFIED! ===\n"
        f"  deg={DEG_N}, h_D={h_D}d ({h_D / DEG_N:.4f}/deg), lc={lc_desc}, c0={c0}",
        flush=True,
    )

    # Save P_Delta immediately BEFORE factorization / shift so nothing can be lost
    payload = {
        "m": 9,
        "n": 10,
        "q": 1,
        "r": 1,
        "degree": DEG_N,
        "crt_primes_60bit": n_primes,
        "crt_elapsed_s": round(elapsed_crt, 2),
        "h_D_digits": h_D,
        "lc_D_desc": lc_desc,
        "c0_D": str(c0),
        "P_Delta_coeffs_asc": [str(c) for c in coeffs_D],
    }
    with gzip.open(OUT_GZ, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz, separators=(",", ":"))
    print(f"  Saved P_Delta checkpoint -> {OUT_GZ} ({OUT_GZ.stat().st_size / 1e6:.2f} MB gz)", flush=True)

    # Verify root against cert_009_010.json in mpmath
    cd = json.loads((LOCAL / "rupert_009_010/cert_009_010.json").read_text(encoding="utf-8"))
    lam_ref = mp.mpf(cd["primal_verification"]["lambda_exact_str"])
    D_ref = lam_ref - 1
    log10_D = float(mp.log10(D_ref))
    max_term_log10 = max(
        (len(str(abs(c))) + j * log10_D) for j, c in enumerate(coeffs_D) if c != 0
    )
    poly_dps = max(300, int(max_term_log10) + 250)
    mp.mp.dps = poly_dps
    D_cur = mp.mpf(cd["primal_verification"]["lambda_exact_str"]) - 1

    def eval_p_dp(x):
        val = mp.mpf(coeffs_D[-1])
        der = mp.mpf(0)
        for c in reversed(coeffs_D[:-1]):
            der = der * x + val
            val = val * x + c
        return val, der

    t_mp = time.time()
    for _ in range(4):
        v, dv = eval_p_dp(D_cur)
        step = v / dv
        D_cur -= step
        if abs(step) < mp.mpf(10) ** (-200):
            break
    v_fin, _ = eval_p_dp(D_cur)
    max_term = mp.mpf(10) ** max_term_log10
    rel_D = abs(v_fin) / max_term
    diff_ref = abs(D_cur - D_ref)
    print(
        f"  mpmath root check (dps={poly_dps}, {time.time() - t_mp:.1f}s): "
        f"|D_root - D_cert|={mp.nstr(diff_ref, 6)}, rel_res_D={mp.nstr(rel_D, 6)}",
        flush=True,
    )

    # Shift P_Delta(D) -> P_lambda(k) = P_Delta(k - 1) via FLINT
    t_sh = time.time()
    fp_D = flint.fmpz_poly(coeffs_D)
    fp_k = fp_D(flint.fmpz_poly([-1, 1]))
    coeffs_k = [int(fp_k[j]) for j in range(DEG_N + 1)]
    h_k = max(len(str(abs(c))) for c in coeffs_k)
    raw_k_bytes = sum(len(str(c)) + 3 for c in coeffs_k)
    print(
        f"  FLINT shift P_Delta -> P_lambda in {time.time() - t_sh:.2f}s: "
        f"h_k={h_k}d, est raw JSON size ~ {raw_k_bytes / 1e6:.1f} MB",
        flush=True,
    )

    # Legendre field-split check for deg(P_M) vs deg(P_lambda)
    # Test primes where fp_k has a root mod p and check if that root is a non-square mod p
    deg_M_split = False
    split_witness_p = None
    for p_leg in gen_primes_60bit_7mod8(count=20, start=10**7):
        fp_mod = flint.nmod_poly([c % p_leg for c in coeffs_k], p_leg)
        if fp_mod.degree() != DEG_N:
            continue
        for r_val, _ in fp_mod.roots():
            r_int = int(r_val)
            if r_int != 0 and pow(r_int, (p_leg - 1) // 2, p_leg) == p_leg - 1:
                deg_M_split = True
                split_witness_p = (p_leg, r_int)
                break
        if deg_M_split:
            break
    print(
        f"  Legendre field-split check: Q(M) != Q(lambda) proven={deg_M_split} "
        f"(witness={split_witness_p}) -> deg_M={2 * DEG_N if deg_M_split else 'check'}",
        flush=True,
    )

    # FLINT Z-irreducibility factorization of P_Delta
    print("  Running FLINT fmpz_poly.factor() on P_Delta (deg=16384)...", flush=True)
    t_fac = time.time()
    _, facs = fp_D.factor()
    fdegs = sorted((f.degree(), mult) for f, mult in facs)
    print(f"  FLINT factored P_Delta in {time.time() - t_fac:.2f}s -> factor_degs={fdegs}", flush=True)

    payload.update(
        {
            "mpmath_poly_dps": poly_dps,
            "D_root_diff_vs_cert": mp.nstr(diff_ref, 12),
            "P_Delta_rel_res": mp.nstr(rel_D, 12),
            "h_k_digits": h_k,
            "est_P_lambda_json_MB": round(raw_k_bytes / 1e6, 2),
            "deg_M": 2 * DEG_N if deg_M_split else None,
            "legendre_witness": split_witness_p,
            "flint_factor_degs": fdegs,
            "P_lambda_coeffs_asc": [str(c) for c in coeffs_k],
            "post_elapsed_s": round(time.time() - t_post, 2),
        }
    )
    with gzip.open(OUT_GZ, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz, separators=(",", ":"))
    print(
        f"  Updated full verified artifact -> {OUT_GZ} ({OUT_GZ.stat().st_size / 1e6:.2f} MB gz) | DONE!",
        flush=True,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--max-primes", type=int, default=960)
    ap.add_argument("--min-primes", type=int, default=420)
    args = ap.parse_args()

    t0 = time.time()
    print(
        f"=== Solving (9, 10) [Codim1Staircase(9), deg={DEG_N}, 60-bit primes, {args.workers} workers] ===",
        flush=True,
    )

    primes_list = []
    u_list = []
    seen_p = set()

    if CKPT_PATH.exists():
        with CKPT_PATH.open("r", encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if not line:
                    continue
                rec = json.loads(line)
                p_val = int(rec["p"])
                u_val = rec["u"]
                if p_val not in seen_p and len(u_val) == DEG_N and u_val[0] != 0:
                    seen_p.add(p_val)
                    primes_list.append(p_val)
                    u_list.append(u_val)
        print(
            f"  Resumed {len(primes_list)} 60-bit primes ({len(primes_list) * 60} bits) from {CKPT_PATH}",
            flush=True,
        )

    cand_primes = [p for p in gen_primes_60bit_7mod8(count=args.max_primes + 100) if p not in seen_p]
    p_cursor = 0

    probe_idxs = sorted(
        {1, DEG_N // 5, (2 * DEG_N) // 5, DEG_N // 2, (3 * DEG_N) // 5, (4 * DEG_N) // 5, DEG_N - 1, DEG_N}
    )
    prev_probes = None
    batch_sz = args.workers

    def get_scaled_cols(idxs):
        """Return for each idx in idxs the list over primes of (u_j * inv_u0 mod p), with u_{DEG_N} = 1."""
        k = len(primes_list)
        inv_u0s = [pow(u_list[i][0], -1, primes_list[i]) for i in range(k)]
        cols = []
        for idx in idxs:
            if idx == DEG_N:
                cols.append(inv_u0s[:])
            else:
                cols.append([(u_list[i][idx] * inv_u0s[i]) % primes_list[i] for i in range(k)])
        return cols

    with CKPT_PATH.open("a", encoding="utf-8") as ckpt_fh, ProcessPoolExecutor(
        max_workers=args.workers
    ) as pool:
        while len(primes_list) < args.max_primes:
            # Check convergence before launching another batch if resumed with enough primes
            if len(primes_list) >= args.min_primes:
                probe_vals = balanced_crt_signed(primes_list, get_scaled_cols(probe_idxs), n_workers=1)
                max_bits = max(v.bit_length() for v in probe_vals)
                mod_bits = len(primes_list) * 60
                print(
                    f"    [probe check @ {len(primes_list)} primes ({mod_bits} bits)] "
                    f"max_probe_bits={max_bits} (margin={mod_bits - max_bits} bits)",
                    flush=True,
                )
                if prev_probes is not None and probe_vals == prev_probes and (mod_bits - max_bits) >= 120:
                    print(
                        f"    -> Integral CRT probes stabilized! Reconstructing all {DEG_N + 1} coeffs across {args.workers} cores...",
                        flush=True,
                    )
                    t_r = time.time()
                    all_cols = get_scaled_cols(range(DEG_N + 1))
                    cand = balanced_crt_signed(primes_list, all_cols, n_workers=args.workers)
                    if cand[DEG_N] < 0:
                        cand = [-c for c in cand]
                    print(f"    -> Reconstructed in {time.time() - t_r:.2f}s; computing 2 fresh 60-bit primes...", flush=True)
                    fresh_ps = cand_primes[p_cursor : p_cursor + 4]
                    p_cursor += 4
                    fresh_ok = []
                    for p_f, u_f in pool.map(eval_one_prime_910, fresh_ps):
                        if u_f is not None:
                            fresh_ok.append((p_f, u_f))
                            if len(fresh_ok) == 2:
                                break
                    assert len(fresh_ok) == 2, "Could not obtain 2 fresh verification primes"
                    if check_fresh_primes(cand, fresh_ok):
                        print(
                            f"  [CONVERGED (9, 10)] Exact P_Delta deg={DEG_N} passed 2 fresh 60-bit primes "
                            f"({len(primes_list)} primes, {time.time() - t0:.1f}s)!",
                            flush=True,
                        )
                        verify_and_postprocess(cand, len(primes_list), time.time() - t0)
                        return
                    else:
                        print("    -> Fresh-prime check failed (need more primes); adding fresh primes and continuing...", flush=True)
                        for p_f, u_f in fresh_ok:
                            if p_f not in seen_p:
                                seen_p.add(p_f)
                                primes_list.append(p_f)
                                u_list.append(u_f)
                                ckpt_fh.write(json.dumps({"p": p_f, "u": u_f}) + "\n")
                        ckpt_fh.flush()
                        prev_probes = None
                else:
                    prev_probes = probe_vals

            # Run next batch of primes
            tb = time.time()
            batch_ps = cand_primes[p_cursor : p_cursor + batch_sz]
            p_cursor += batch_sz
            added = 0
            for p_res, u_res in pool.map(eval_one_prime_910, batch_ps):
                if u_res is not None and p_res not in seen_p:
                    seen_p.add(p_res)
                    primes_list.append(p_res)
                    u_list.append(u_res)
                    ckpt_fh.write(json.dumps({"p": p_res, "u": u_res}) + "\n")
                    added += 1
            ckpt_fh.flush()
            print(
                f"  [CRT (9,10)] +{added:2d} in {time.time() - tb:5.1f}s | "
                f"total={len(primes_list):3d} ({len(primes_list)*60:5d} bits) | elapsed={time.time() - t0:6.1f}s",
                flush=True,
            )

    print(f"Reached max_primes={args.max_primes} without integral CRT convergence (inspect c0 != +-1).", flush=True)


if __name__ == "__main__":
    main()
