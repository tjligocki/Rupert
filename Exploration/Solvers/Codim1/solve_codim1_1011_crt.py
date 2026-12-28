#!/usr/bin/env python3
"""Exact 60-bit CRT solver for (10, 11) [Codim1Staircase(10), deg=65408].

Uses the exact F_red = F/(1+x^2) 2-step MITM evaluator with ell_L^32 +
(1+D)^32768 * (1+2D)^32768 analytic denominator clearing (pure 65,414-pt
interpolation, zero Padé), resumable binary prime checkpoints, parallel
subproduct-tree FLINT CRT, 2-prime fresh verification, 200-digit Arb IVT
root verification, FLINT Taylor shift P_Delta -> P_lambda, and fast
Frobenius-GCD Legendre field-split proof for deg P_M = 130,816.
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

import argparse
import gzip
import hashlib
import json
import math
import multiprocessing as mp
import resource
import struct
import sys
import time
from pathlib import Path
import poly_io

import flint
import sympy as sp

import solve_wchain_matrix_crt as wc

sys.set_int_max_str_digits(0)

M_DIM = 10
N_DIM = 11
DEG = 65408
N_COEFFS = DEG + 1
N_PTS = 65414
LC_EXP2 = 43904
MULT_EXP = 32768

REC_MAGIC = 0x5255504552541011
REC_HEADER_FMT = "<QQQ"
REC_HEADER_BYTES = struct.calcsize(REC_HEADER_FMT)
REC_COEFFS_FMT = f"<{N_COEFFS}Q"
REC_BYTES = REC_HEADER_BYTES + 8 * N_COEFFS

# 200-digit independent fixed-point reference f(10, 11) from N-1inN_020_0000200.txt
F_10_11_REF_200 = (
    "1.0000000015834860584560920306600569900876326552021937399964207767333649794240294246835186217932090931"
    "2477767952742449198901886761695532998827508275427653460413748004653722186740573086393710948270960230"
)

PROBE_INDICES = sorted(
    {0, 1, 2, 3, 16, 256, 1024, DEG - 2, DEG - 1, DEG}
    | {int(round(i * DEG / 24.0)) for i in range(1, 24)}
)


# ---------------------------------------------------------------------------
# Exact F_red + MITM + ell_L^32 evaluator mod 60-bit prime p == 7 (mod 8)
# ---------------------------------------------------------------------------

def _push_staircase_red(P, A_red, B_red, C_red, modp):
    d = P.degree()
    q0, r0 = divmod(P, A_red)
    r0_0 = int(r0[0]) if r0.degree() >= 0 else 0
    r0_1 = int(r0[1]) if r0.degree() >= 1 else 0
    rA = (r0_0 * r0_0 + r0_1 * r0_1) % modp
    if rA == 0:
        return None, 0
    inv_rA = pow(rA, -1, modp)

    if d == 1:
        c2 = (modp - int(P[0])) % modp
        b_val = (int(B_red(c2)) * inv_rA) % modp
        c_val = (int(C_red(c2)) * inv_rA) % modp
        return flint.nmod_poly([c_val, b_val, 1], modp), rA

    r0_neg = flint.nmod_poly([r0_0, (modp - r0_1) % modp], modp)
    inv_A = (flint.nmod_poly([(r0_1 * r0_1) % modp], modp) - q0 * r0_neg) * inv_rA

    b_poly = (-B_red * inv_A) % P
    c_poly = (-C_red * inv_A) % P

    p_coeffs = [int(P[i]) for i in range(d)]
    vb = [int(b_poly[i]) if i <= b_poly.degree() else 0 for i in range(d)]
    vc = [int(c_poly[i]) if i <= c_poly.degree() else 0 for i in range(d)]

    n2 = 2 * d
    mat = [0] * (n2 * n2)
    for row in range(d):
        mat[row * n2 + (d + row)] = 1

    for col in range(d):
        for row in range(d):
            mat[(d + row) * n2 + col] = vc[row]
            mat[(d + row) * n2 + (d + col)] = vb[row]
        if col + 1 < d:
            tc = vc[d - 1]
            tb = vb[d - 1]
            vc = [(-tc * p_coeffs[0]) % modp] + [(vc[i - 1] - tc * p_coeffs[i]) % modp for i in range(1, d)]
            vb = [(-tb * p_coeffs[0]) % modp] + [(vb[i - 1] - tb * p_coeffs[i]) % modp for i in range(1, d)]

    K = flint.nmod_mat(n2, n2, mat, modp)
    return K.charpoly(), rA


def _back_res_quad(G, A, B, C, modp):
    g = G.degree()
    u = flint.nmod_poly([int(G[g])], modp)
    v = flint.nmod_poly([int(G[g - 1])], modp)
    A_pow = flint.nmod_poly([1], modp)
    for k in range(g - 2, -1, -1):
        A_pow = A_pow * A
        ck = int(G[k])
        u, v = A * v - B * u, A_pow * ck - C * u
    num = A * v * v - B * u * v + C * u * u
    q_pol, r_pol = divmod(num, A_pow)
    assert r_pol == 0
    return q_pol


def _neg_x_poly(poly, modp):
    return flint.nmod_poly(
        [(modp - int(poly[j])) % modp if (j & 1) else int(poly[j]) for j in range(poly.degree() + 1)],
        modp,
    )


def _eval_1011_modp(D_m, modp, exp_s, s2, A_red):
    one_p_D = (1 + D_m) % modp
    if D_m == 0 or one_p_D == 0:
        return None
    r1 = pow(one_p_D, exp_s, modp)
    if (r1 * r1) % modp != one_p_D:
        return None
    rD = pow(D_m, exp_s, modp)
    if (rD * rD) % modp != D_m:
        return None
    M = pow(r1, -1, modp)
    M2 = (M * M) % modp
    denom = (2 - M2) % modp
    if denom == 0:
        return None
    inv_denom = pow(denom, -1, modp)
    c1 = (M * rD) % modp

    B_red = flint.nmod_poly([0, (-4 * M) % modp], modp)
    C_red = flint.nmod_poly([(M2 - 1) % modp, 0, (2 + M2) % modp, 0, modp - 1], modp)

    prod_v = 1
    for s2_cur in (s2, modp - s2):
        r_cur = (s2_cur * M) % modp
        c2 = (M * (2 + r_cur) % modp * inv_denom % modp * c1) % modp
        y0 = (r_cur - 1) % modp
        y2 = (y0 * y0) % modp
        Q_plus = A_red * y2 + B_red * y0 + C_red

        P = flint.nmod_poly([(modp - c2) % modp, 1], modp)
        ell = 1
        for _ in range(5):
            P, rA_j = _push_staircase_red(P, A_red, B_red, C_red, modp)
            if P is None:
                return None
            ell2 = (ell * ell) % modp
            ell = (ell2 * ell2 % modp * rA_j) % modp

        R_Q_plus = _back_res_quad(Q_plus, A_red, B_red, C_red, modp)
        R_Q_minus = _neg_x_poly(R_Q_plus, modp)
        r_p = int(P.resultant(R_Q_plus))
        r_m = int(P.resultant(R_Q_minus))
        ell32 = pow(ell, 32, modp)
        prod_v = (prod_v * ell32 % modp * r_p % modp * r_m) % modp

    mult = (pow(one_p_D, MULT_EXP, modp) * pow((1 + 2 * D_m) % modp, MULT_EXP, modp)) % modp
    return (prod_v * mult) % modp


def solve_one_prime(modp: int):
    """Worker: compute normalized P_Delta(D) mod modp (with c0 = 1) as packed bytes."""
    t0 = time.time()
    exp_s = (modp + 1) // 4
    s2 = pow(2, exp_s, modp)
    assert (s2 * s2) % modp == 2
    A_red = flint.nmod_poly([1, 0, 1], modp)

    xs, ys = [], []
    d_c = 11
    while len(xs) < N_PTS:
        v = _eval_1011_modp(d_c, modp, exp_s, s2, A_red)
        if v is not None:
            xs.append(d_c)
            ys.append(v)
        d_c += 1

    fresh = []
    while len(fresh) < 5:
        v = _eval_1011_modp(d_c, modp, exp_s, s2, A_red)
        if v is not None:
            fresh.append((d_c, v))
        d_c += 1

    P_rec, _ = wc.fast_interpolate_nmod(xs, ys, modp)
    dt = time.time() - t0

    if P_rec.degree() != DEG:
        return (modp, None, f"deg={P_rec.degree()} != {DEG}", dt)
    if not all(int(P_rec(dx)) == rv for dx, rv in fresh):
        return (modp, None, "fresh_5pt_failed", dt)
    c0 = int(P_rec[0])
    if c0 == 0:
        return (modp, None, "c0==0", dt)
    inv_c0 = pow(c0, -1, modp)
    P_norm = P_rec * inv_c0

    lc_exp_val = pow(2, LC_EXP2, modp)
    if int(P_norm[DEG]) != lc_exp_val:
        return (modp, None, f"lc_mismatch ({int(P_norm[DEG])} != {lc_exp_val})", dt)
    if P_norm.gcd(P_norm.derivative()).degree() != 0:
        return (modp, None, "not_sqfree", dt)

    coeffs = [int(P_norm[j]) for j in range(N_COEFFS)]
    coeff_bytes = struct.pack(REC_COEFFS_FMT, *coeffs)
    chk = struct.unpack("<Q", hashlib.sha256(coeff_bytes).digest()[:8])[0]
    rec = struct.pack(REC_HEADER_FMT, REC_MAGIC, modp, chk) + coeff_bytes
    return (modp, rec, "ok", dt)


# ---------------------------------------------------------------------------
# Binary checkpoint I/O
# ---------------------------------------------------------------------------

def load_checkpoint_primes(bin_path: Path):
    """Scan binary checkpoint, truncate any partial tail record, return list of valid primes."""
    if not bin_path.exists():
        return []
    size = bin_path.stat().st_size
    n_full = size // REC_BYTES
    rem = size % REC_BYTES
    if rem != 0:
        print(f"  [Checkpoint] Truncating {rem} trailing incomplete bytes from {bin_path}", flush=True)
        with bin_path.open("r+b") as fh:
            fh.truncate(n_full * REC_BYTES)

    primes = []
    seen = set()
    with bin_path.open("rb") as fh:
        for idx in range(n_full):
            rec = fh.read(REC_BYTES)
            magic, p_val, chk = struct.unpack_from(REC_HEADER_FMT, rec, 0)
            if magic != REC_MAGIC:
                raise ValueError(f"Corrupt magic at record {idx} in {bin_path}")
            got_chk = struct.unpack("<Q", hashlib.sha256(rec[REC_HEADER_BYTES:]).digest()[:8])[0]
            if got_chk != chk:
                raise ValueError(f"Checksum mismatch at record {idx} (p={p_val}) in {bin_path}")
            if p_val in seen:
                raise ValueError(f"Duplicate prime p={p_val} at record {idx} in {bin_path}")
            seen.add(p_val)
            primes.append(p_val)
    return primes


def read_probe_columns(bin_path: Path, n_records: int, indices):
    """Read specific coefficient columns across the first n_records primes."""
    cols = {j: [] for j in indices}
    with bin_path.open("rb") as fh:
        for r in range(n_records):
            base = r * REC_BYTES + REC_HEADER_BYTES
            for j in indices:
                fh.seek(base + 8 * j)
                cols[j].append(struct.unpack("<Q", fh.read(8))[0])
    return cols


# ---------------------------------------------------------------------------
# Subproduct-tree CRT in FLINT fmpz
# ---------------------------------------------------------------------------

def build_crt_tree(primes):
    n = len(primes)
    if n == 1:
        return (flint.fmpz(primes[0]),)
    mid = n // 2
    left = build_crt_tree(primes[:mid])
    right = build_crt_tree(primes[mid:])
    P_L = left[0]
    P_R = right[0]
    P_tot = P_L * P_R
    inv_L = flint.fmpz(pow(int(P_L % P_R), -1, int(P_R)))
    return (P_tot, P_L, P_R, inv_L, left, right, mid)


def crt_eval_tree(node, residues, offset=0):
    if len(node) == 1:
        return flint.fmpz(residues[offset])
    _, P_L, P_R, inv_L, left, right, mid = node
    x_L = crt_eval_tree(left, residues, offset)
    x_R = crt_eval_tree(right, residues, offset + mid)
    t = ((x_R - x_L) * inv_L) % P_R
    if t < 0:
        t += P_R
    return x_L + P_L * t


def crt_centered(tree, residues):
    P_tot = tree[0]
    val = crt_eval_tree(tree, residues, 0)
    half = P_tot // 2
    if val > half:
        val -= P_tot
    return val


def rat_recon_check(val_mod: int, mod_M: int):
    """Quick rational reconstruction diagnostic if integral CRT doesn't stabilize."""
    bound = math.isqrt(mod_M // 2)
    r0, r1 = mod_M, val_mod % mod_M
    t0, t1 = 0, 1
    while r1 >= bound and r1 != 0:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if r1 == 0 or t1 == 0:
        return None
    if t1 < 0:
        r1, t1 = -r1, -t1
    if t1 < bound and math.gcd(abs(r1), t1) == 1:
        return (r1, t1)
    return None


_CRT_WORKER_TREE = None
_CRT_WORKER_BIN = None
_CRT_WORKER_NREC = 0


def _init_crt_worker(primes, bin_path_str, n_records):
    global _CRT_WORKER_TREE, _CRT_WORKER_BIN, _CRT_WORKER_NREC
    _CRT_WORKER_TREE = build_crt_tree(primes)
    _CRT_WORKER_BIN = bin_path_str
    _CRT_WORKER_NREC = n_records


def _reconstruct_chunk_worker(task):
    """Reconstruct coefficients j0..j1-1 via FLINT CRT and convert to decimal strings in GMP."""
    j0, j1 = task
    cnt = j1 - j0
    fmt = f"<{cnt}Q"
    nbytes = 8 * cnt
    cols = [[0] * _CRT_WORKER_NREC for _ in range(cnt)]

    with open(_CRT_WORKER_BIN, "rb") as fh:
        for r in range(_CRT_WORKER_NREC):
            fh.seek(r * REC_BYTES + REC_HEADER_BYTES + 8 * j0)
            row = struct.unpack(fmt, fh.read(nbytes))
            for k in range(cnt):
                cols[k][r] = row[k]

    tree = _CRT_WORKER_TREE
    P_tot = tree[0]
    half = P_tot // 2
    out_str = []
    max_bits = 0
    for k in range(cnt):
        val = crt_eval_tree(tree, cols[k], 0)
        if val > half:
            val -= P_tot
        bl = abs(int(val)).bit_length()
        if bl > max_bits:
            max_bits = bl
        out_str.append(str(val))
    return (j0, out_str, max_bits)


# ---------------------------------------------------------------------------
# Streaming gzip JSON writer + Frobenius Legendre check
# ---------------------------------------------------------------------------

def write_poly_json_gz(path: Path, degree: int, var: str, coeffs_str, compresslevel: int = 6):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".gz.tmp")
    h_raw = hashlib.sha256()
    with gzip.open(tmp, "wb", compresslevel=compresslevel) as gz:
        def emit(b: bytes):
            h_raw.update(b)
            gz.write(b)

        emit(f'{{"degree":{degree},"var":"{var}","coeffs_asc":['.encode("ascii"))
        for i, s in enumerate(coeffs_str):
            if i:
                emit(b",")
            emit(b'"')
            emit(s.encode("ascii"))
            emit(b'"')
        emit(b"]}")
    tmp.replace(path)

    h_gz = hashlib.sha256()
    n_bytes = 0
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(4 * 1024 * 1024)
            if not chunk:
                break
            h_gz.update(chunk)
            n_bytes += len(chunk)
    return n_bytes, h_gz.hexdigest(), h_raw.hexdigest()


def poly_powmod(base, exp: int, mod_poly):
    modp = int(mod_poly.modulus())
    res = flint.nmod_poly([1], modp)
    cur = base % mod_poly
    e = exp
    while e > 0:
        if e & 1:
            res = (res * cur) % mod_poly
        cur = (cur * cur) % mod_poly
        e >>= 1
    return res


def fast_legendre_field_split(fp_k, primes_per_rem=6):
    """Fast Frobenius-GCD root extraction for p == 3, 5, 7 (mod 8) to prove deg P_M = 2*deg."""
    deg = fp_k.degree()
    stats = {}
    witnesses = []
    for rem in (3, 5, 7):
        p = int(sp.nextprime(100000))
        tested, sq_cnt, nonsq_cnt = 0, 0, 0
        while tested < primes_per_rem:
            if p % 8 == rem:
                lc_mod = int(fp_k[deg] % p)
                if lc_mod < 0:
                    lc_mod += p
                if lc_mod != 0:
                    tested += 1
                    coeffs_p = []
                    for j in range(deg + 1):
                        v = int(fp_k[j] % p)
                        if v < 0:
                            v += p
                        coeffs_p.append(v)
                    fp_p = flint.nmod_poly(coeffs_p, p)
                    x_poly = flint.nmod_poly([0, 1], p)
                    xp = poly_powmod(x_poly, p, fp_p)
                    g = fp_p.gcd(xp - x_poly)
                    if g.degree() > 0:
                        dfp_p = fp_p.derivative()
                        for rv, _ in g.roots():
                            ri = int(rv)
                            if ri == 0:
                                continue
                            leg = pow(ri, (p - 1) // 2, p)
                            if leg == 1:
                                sq_cnt += 1
                            else:
                                nonsq_cnt += 1
                                der = int(dfp_p(ri))
                                if der != 0 and len(witnesses) < 6:
                                    witnesses.append({
                                        "p": p,
                                        "p_mod_8": rem,
                                        "root": ri,
                                        "P_mod_p": int(fp_p(ri)),
                                        "dP_mod_p": der,
                                        "simple": True,
                                        "lc_nonzero": True,
                                        "legendre": -1,
                                    })
            p = int(sp.nextprime(p))
        stats[f"p_mod8_{rem}"] = {"primes": tested, "sq": sq_cnt, "nonsq": nonsq_cnt}
        print(
            f"  [Legendre p=={rem} mod 8] {tested} primes | sq={sq_cnt}, nonsq={nonsq_cnt}",
            flush=True,
        )
    return stats, witnesses


def next_primes_7mod8(start_above: int, count: int, skip_set=None):
    skip_set = skip_set or set()
    out = []
    p = int(sp.prevprime(start_above))
    while len(out) < count:
        if p % 8 == 7 and p not in skip_set:
            out.append(p)
        p = int(sp.prevprime(p))
    return out


# ---------------------------------------------------------------------------
# Fast self-test (validates binary I/O, FLINT CRT, GMP str, Frobenius GCD)
# ---------------------------------------------------------------------------

def run_self_test():
    print("=== Running fast self-test on spencer ===", flush=True)
    t0 = time.time()
    test_primes = next_primes_7mod8((1 << 60) - 1, 1800)
    tree = build_crt_tree(test_primes)
    t_tree = time.time() - t0
    print(f"  1. Subproduct tree for 1800 60-bit primes ({int(tree[0]).bit_length()} bits): {t_tree:.3f}s", flush=True)

    # Test signed 103,000-bit CRT reconstruction + GMP str timing
    rng_val = -((1 << 103000) + 123456789012345678901234567890123456789)
    res_list = [rng_val % p for p in test_primes]
    t1 = time.time()
    got = crt_centered(tree, res_list)
    s_got = str(got)
    t_crt = time.time() - t1
    assert s_got == str(rng_val)
    print(f"  2. 103k-bit FLINT CRT + GMP str ({len(s_got)} digits): {t_crt*1000:.2f} ms (EXACT)", flush=True)

    # Test Frobenius GCD on certified (8, 9) polynomial
    c8_path = Path("Local/rupert_008_009/cert_008_009.json")
    if c8_path.exists():
        c8 = json.loads(c8_path.read_text(encoding="utf-8"))
        fp8 = flint.fmpz_poly([flint.fmpz(s) for s in poly_io.load_poly_coeffs(8, 9, kind="lambda")])
        t2 = time.time()
        stats8, wit8 = fast_legendre_field_split(fp8, primes_per_rem=3)
        print(f"  3. Frobenius GCD on (8,9) deg=4064 in {time.time()-t2:.2f}s -> witnesses={len(wit8)}", flush=True)
        assert len(wit8) >= 1
    print("=== Self-test PASSED! ===", flush=True)


# ---------------------------------------------------------------------------
# Main CRT pipeline
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description="Exact 60-bit CRT solver for (10, 11) [deg=65408]")
    ap.add_argument("--workers", type=int, default=32, help="Worker processes (default 32; keep <= 36)")
    ap.add_argument("--bin-ckpt", type=Path, default=Path("Local/crt_primes_010_011.bin"))
    ap.add_argument("--out-dir", type=Path, default=Path("Local/rupert_010_011"))
    ap.add_argument("--min-probe-primes", type=int, default=1280, help="Start CRT probe checks at this many primes")
    ap.add_argument("--max-primes", type=int, default=2400, help="Safety cap on number of 60-bit primes")
    ap.add_argument("--margin-bits", type=int, default=600, help="Required bit margin for integral CRT stabilization")
    ap.add_argument("--gz-level", type=int, default=6, help="Gzip compression level for output JSONs (default 6)")
    ap.add_argument("--skip-shift", action="store_true", help="Stop after saving verified P_Delta (skip P_lambda shift)")
    ap.add_argument("--self-test", action="store_true", help="Run fast 5s verification of CRT/FLINT/Frobenius stack")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    t_global = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.bin_ckpt.parent.mkdir(parents=True, exist_ok=True)

    done_primes = load_checkpoint_primes(args.bin_ckpt)
    done_set = set(done_primes)
    print(
        f"=== Solving (10, 11) [Codim1Staircase(10), deg={DEG}, 60-bit pure interp ({N_PTS} pts), "
        f"{args.workers} workers] ===",
        flush=True,
    )
    print(f"  Resumed {len(done_primes)} verified primes from {args.bin_ckpt}", flush=True)

    # Pre-generate descending 60-bit primes == 7 (mod 8)
    all_candidates = next_primes_7mod8((1 << 60) - 1, args.max_primes + 16)
    pending_iter = (p for p in all_candidates if p not in done_set)

    ctx = mp.get_context("spawn")
    prev_probe_vals = None
    converged = False
    batch_sz = args.workers

    def check_probes(cur_primes):
        nonlocal prev_probe_vals
        n_p = len(cur_primes)
        tot_bits = sum(p.bit_length() for p in cur_primes)
        cols = read_probe_columns(args.bin_ckpt, n_p, PROBE_INDICES)
        tree = build_crt_tree(cur_primes)
        vals = {}
        max_b = 0
        for j in PROBE_INDICES:
            v = crt_centered(tree, cols[j])
            bl = abs(int(v)).bit_length()
            if bl > max_b:
                max_b = bl
            vals[j] = v
        margin = tot_bits - max_b
        stable = (prev_probe_vals is not None and vals == prev_probe_vals and margin >= args.margin_bits)
        print(
            f"    [probe check @ {n_p} primes ({tot_bits} bits)] "
            f"max_probe_bits={max_b} (margin={margin} bits) | stable={stable}",
            flush=True,
        )
        if not stable and margin < 120 and n_p >= 2000:
            rr = rat_recon_check(int(vals[1] % tree[0]), int(tree[0]))
            print(f"    [diagnostic rat_recon on c_1] -> den={rr[1] if rr else None}", flush=True)
        prev_probe_vals = vals
        return stable

    # Check if already resumed with enough primes
    if len(done_primes) >= args.min_probe_primes:
        if check_probes(done_primes):
            # Confirm stability against an earlier prefix (minus last batch_sz primes)
            prev_n = len(done_primes) - batch_sz
            if prev_n >= args.min_probe_primes:
                cols_prev = read_probe_columns(args.bin_ckpt, prev_n, PROBE_INDICES)
                tree_prev = build_crt_tree(done_primes[:prev_n])
                vals_prev = {j: crt_centered(tree_prev, cols_prev[j]) for j in PROBE_INDICES}
                if vals_prev == prev_probe_vals:
                    converged = True
                    print("  Resumed checkpoint already stabilized! Proceeding to reconstruction.", flush=True)

    if not converged:
        with ctx.Pool(processes=args.workers) as pool, args.bin_ckpt.open("ab") as ckpt_fh:
            while len(done_primes) < args.max_primes and not converged:
                batch_primes = []
                while len(batch_primes) < batch_sz:
                    try:
                        batch_primes.append(next(pending_iter))
                    except StopIteration:
                        break
                if not batch_primes:
                    break

                tb = time.time()
                ok_cnt = 0
                for modp, rec, status, dt_p in pool.imap_unordered(solve_one_prime, batch_primes):
                    if rec is None:
                        print(f"    [SKIP prime p={modp}] reason={status} ({dt_p:.1f}s)", flush=True)
                        continue
                    ckpt_fh.write(rec)
                    ckpt_fh.flush()
                    done_primes.append(modp)
                    done_set.add(modp)
                    ok_cnt += 1

                dt_b = time.time() - tb
                elapsed = time.time() - t_global
                tot_bits = sum(p.bit_length() for p in done_primes)
                eta_rem = max(0, 1760 - len(done_primes))
                rate = ok_cnt / max(dt_b, 1e-6)
                eta_min = (eta_rem / rate) / 60.0 if rate > 0 else 0.0
                print(
                    f"  [CRT (10,11)] +{ok_cnt:2d} in {dt_b:5.1f}s | total={len(done_primes):4d} "
                    f"({tot_bits:6d} bits) | elapsed={elapsed/60.0:5.1f}m | est_rem~{eta_min:4.1f}m",
                    flush=True,
                )

                if len(done_primes) >= args.min_probe_primes:
                    if check_probes(done_primes):
                        converged = True

    if not converged:
        raise RuntimeError(f"Did not converge within --max-primes={args.max_primes} primes!")

    crt_elapsed = time.time() - t_global
    n_used = len(done_primes)
    print(
        f"\n=== Integral CRT probes stabilized at {n_used} primes ({crt_elapsed/60.0:.2f} min)! "
        f"Reconstructing all {N_COEFFS} coeffs across {args.workers} workers ===",
        flush=True,
    )

    t_rec = time.time()
    chunk_sz = max(512, (N_COEFFS + args.workers * 2 - 1) // (args.workers * 2))
    tasks = [(j0, min(N_COEFFS, j0 + chunk_sz)) for j0 in range(0, N_COEFFS, chunk_sz)]
    coeffs_D_str = [None] * N_COEFFS
    max_bits_all = 0

    with ctx.Pool(
        processes=args.workers,
        initializer=_init_crt_worker,
        initargs=(done_primes, str(args.bin_ckpt), n_used),
    ) as pool:
        for j0, out_str, mb in pool.imap_unordered(_reconstruct_chunk_worker, tasks):
            coeffs_D_str[j0 : j0 + len(out_str)] = out_str
            if mb > max_bits_all:
                max_bits_all = mb

    rec_elapsed = time.time() - t_rec
    assert coeffs_D_str[0] == "1", f"Expected c0=1, got {coeffs_D_str[0][:40]}"
    assert coeffs_D_str[DEG] == str(flint.fmpz(1) << LC_EXP2), "Leading coefficient != 2^43904!"
    h_D_digits = max(len(s.lstrip("-")) for s in coeffs_D_str)
    print(
        f"  Reconstructed {N_COEFFS} coeffs in {rec_elapsed:.2f}s | "
        f"c0=1, lc=2^{LC_EXP2}, max_bits={max_bits_all}, h_D={h_D_digits}d ({h_D_digits/DEG:.4f}/deg)",
        flush=True,
    )

    # Fresh 2-prime independent verification
    print("\n=== Verifying reconstructed P_Delta on 2 fresh 60-bit primes ===", flush=True)
    t_fr = time.time()
    fresh_primes = next_primes_7mod8(min(done_primes), 2, skip_set=done_set)
    with ctx.Pool(processes=2) as pool:
        fresh_results = pool.map(solve_one_prime, fresh_primes)

    fp_D = flint.fmpz_poly([flint.fmpz(s) for s in coeffs_D_str])
    for modp, rec, status, dt_p in fresh_results:
        assert rec is not None, f"Fresh prime p={modp} failed: {status}"
        fresh_coeffs = struct.unpack_from(REC_COEFFS_FMT, rec, REC_HEADER_BYTES)
        for j in range(N_COEFFS):
            v = int(fp_D[j] % modp)
            if v < 0:
                v += modp
            if v != fresh_coeffs[j]:
                raise AssertionError(f"Fresh prime p={modp} MISMATCH at coeff j={j}!")
        print(f"  [FRESH PRIME PASS] p={modp} matched all {N_COEFFS} coeffs ({dt_p:.1f}s)", flush=True)
    fresh_elapsed = time.time() - t_fr

    # Immediately save verified P_Delta checkpoint
    p_delta_gz = args.out_dir / "poly_delta_010_011.json.gz"
    t_sv = time.time()
    pd_bytes, pd_sha_gz, pd_sha_raw = write_poly_json_gz(
        p_delta_gz, DEG, "D", coeffs_D_str, compresslevel=args.gz_level
    )
    print(
        f"  Saved verified P_Delta -> {p_delta_gz} ({pd_bytes/1e6:.2f} MB gz, {time.time()-t_sv:.1f}s)",
        flush=True,
    )

    # Arb verification against 200-digit fixed-point f(10, 11)
    print("\n=== Arb Verification Against Independent 200-Digit f(10, 11) ===", flush=True)
    t_arb = time.time()
    flint.ctx.dps = 280
    f_ref = flint.arb(F_10_11_REF_200)
    D_ref = (f_ref - 1) * (f_ref + 1)
    ap_D = flint.arb_poly(fp_D)
    val_D = ap_D(D_ref)
    eps = flint.arb("1e-188")
    v_lo = ap_D(D_ref - eps)
    v_hi = ap_D(D_ref + eps)
    ivt_ok = bool((v_lo < 0 and v_hi > 0) or (v_lo > 0 and v_hi < 0))

    # Polish root to 260 dps via 3 Newton steps
    ap_dD = ap_D.derivative()
    D_cur = D_ref
    for _ in range(3):
        D_cur = D_cur - ap_D(D_cur) / ap_dD(D_cur)
    f_root = (flint.arb(1) + D_cur).sqrt()
    diff_f = abs(f_root - f_ref)
    diff_D = abs(D_cur - D_ref)
    arb_elapsed = time.time() - t_arb
    print(f"  P_Delta(D_ref)    = {val_D.str(12)}", flush=True)
    print(f"  IVT bracket +/-1e-188: {ivt_ok} (v_lo={v_lo.str(8)}, v_hi={v_hi.str(8)})", flush=True)
    print(f"  |f_root - f_ref|  = {diff_f.str(8)} | |D_root - D_ref| = {diff_D.str(8)} ({arb_elapsed:.2f}s)", flush=True)
    assert ivt_ok, "IVT bracket failed against 200-digit reference!"

    meta = {
        "m": M_DIM,
        "n": N_DIM,
        "degree": DEG,
        "crt_primes_60bit": n_used,
        "crt_elapsed_s": round(crt_elapsed, 2),
        "reconstruct_elapsed_s": round(rec_elapsed, 2),
        "fresh_verify_primes": fresh_primes,
        "fresh_verify_elapsed_s": round(fresh_elapsed, 2),
        "h_D_digits": h_D_digits,
        "max_D_bits": max_bits_all,
        "lc_D_desc": f"2^{LC_EXP2}",
        "c0_D": "1",
        "poly_delta_gz_file": str(p_delta_gz),
        "poly_delta_gz_bytes": pd_bytes,
        "poly_delta_gz_sha256": pd_sha_gz,
        "poly_delta_raw_sha256": pd_sha_raw,
        "arb_200d_P_Delta_val": val_D.str(12),
        "arb_200d_ivt_1e188": ivt_ok,
        "arb_200d_diff_f": diff_f.str(10),
        "arb_200d_diff_D": diff_D.str(10),
    }

    if not args.skip_shift:
        print("\n=== Shifting P_Delta(D) -> P_lambda(k) = P_Delta(k - 1) via FLINT ===", flush=True)
        t_sh = time.time()
        fp_k = fp_D(flint.fmpz_poly([-1, 1]))
        shift_elapsed = time.time() - t_sh

        # Sanity check: P_lambda(1) == P_Delta(0) == 1 and lc unchanged
        sum_k = flint.fmpz(0)
        for j in range(N_COEFFS):
            sum_k += fp_k[j]
        assert int(sum_k) == 1, f"Shift check failed: P_lambda(1) = {sum_k} != 1"
        assert fp_k[DEG] == fp_D[DEG], "Shift check failed: leading coefficient changed!"

        t_str = time.time()
        coeffs_k_str = [str(fp_k[j]) for j in range(N_COEFFS)]
        h_k_digits = max(len(s.lstrip("-")) for s in coeffs_k_str)
        print(
            f"  FLINT shift done in {shift_elapsed:.2f}s (GMP str {time.time()-t_str:.2f}s) | "
            f"h_k={h_k_digits}d ({h_k_digits/DEG:.4f}/deg)",
            flush=True,
        )

        p_lam_gz = args.out_dir / "poly_lambda_010_011.json.gz"
        t_sv2 = time.time()
        pk_bytes, pk_sha_gz, pk_sha_raw = write_poly_json_gz(
            p_lam_gz, DEG, "k", coeffs_k_str, compresslevel=args.gz_level
        )
        print(
            f"  Saved verified P_lambda -> {p_lam_gz} ({pk_bytes/1e6:.2f} MB gz, {time.time()-t_sv2:.1f}s)",
            flush=True,
        )

        print("\n=== Fast Frobenius-GCD Legendre Field-Split Check (p == 3, 5, 7 mod 8) ===", flush=True)
        t_leg = time.time()
        leg_stats, leg_witnesses = fast_legendre_field_split(fp_k, primes_per_rem=6)
        deg_M = 2 * DEG if leg_witnesses else None
        print(
            f"  Field-split check done in {time.time()-t_leg:.2f}s -> "
            f"deg_M={deg_M} ({len(leg_witnesses)} simple Hensel witnesses)",
            flush=True,
        )

        meta.update({
            "shift_elapsed_s": round(shift_elapsed, 2),
            "h_k_digits": h_k_digits,
            "poly_lambda_gz_file": str(p_lam_gz),
            "poly_lambda_gz_bytes": pk_bytes,
            "poly_lambda_gz_sha256": pk_sha_gz,
            "poly_lambda_raw_sha256": pk_sha_raw,
            "deg_M": deg_M,
            "legendre_stats": leg_stats,
            "legendre_witnesses": leg_witnesses,
        })

    meta["total_wall_s"] = round(time.time() - t_global, 2)
    meta["peak_rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1)
    meta_p = args.out_dir / "meta_010_011.json"
    meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"\n=== ALL DONE! Saved metadata -> {meta_p} | total wall={meta['total_wall_s']/60.0:.2f} min ===", flush=True)


if __name__ == "__main__":
    main()
