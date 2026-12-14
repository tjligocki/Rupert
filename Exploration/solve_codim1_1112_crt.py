#!/usr/bin/env python3
"""Exact 60-bit C-FLINT CRT solver for (11, 12) [Codim1Staircase(11), deg=262144].

Uses the bit-exact 5+3 MITM C-FLINT worker (res_monic_quartic + sparse back_res_quad,
~38.7 s/prime), append-only SHA-256-checked binary prime checkpoints, native C-FLINT
fmpz_multi_CRT_ui balanced-tree reconstruction with inline 2-fresh-prime verification,
low-RAM ordered gzip streaming, Arb IVT root verification, optional FLINT Taylor shift
P_Delta -> P_lambda, and fast Frobenius-GCD Legendre field-split check.
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import ctypes
import gzip
import hashlib
import json
import math
import multiprocessing as mp
import resource
import shutil
import struct
import sys
import tempfile
import time
from pathlib import Path

import flint
import sympy as sp

sys.set_int_max_str_digits(0)

M_DIM = 11
N_DIM = 12
DEG = 262144
N_COEFFS = DEG + 1
N_PTS = 262150
LC_EXP2 = 174592
MULT_EXP = 131072

REC_MAGIC = 0x5255504552541112
REC_HEADER_FMT = "<QQQ"
REC_HEADER_BYTES = struct.calcsize(REC_HEADER_FMT)
REC_COEFFS_FMT = f"<{N_COEFFS}Q"
REC_BYTES = REC_HEADER_BYTES + 8 * N_COEFFS

LIB_PATH = Path(__file__).resolve().parent / "libcodim1_1112.so"

PROBE_INDICES = sorted(
    {0, 1, 2, 3, 16, 256, 1024, DEG - 2, DEG - 1, DEG}
    | {int(round(i * DEG / 26.0)) for i in range(1, 26)}
)


# ---------------------------------------------------------------------------
# C-FLINT shared library bindings
# ---------------------------------------------------------------------------

_LIB = None


def get_lib():
    global _LIB
    if _LIB is None:
        lib = ctypes.CDLL(str(LIB_PATH))
        lib.solve_prime_1112_v2.argtypes = [
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_double),
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.solve_prime_1112_v2.restype = ctypes.c_int

        lib.crt_ctx_create.argtypes = [ctypes.POINTER(ctypes.c_uint64), ctypes.c_int64]
        lib.crt_ctx_create.restype = ctypes.c_void_p

        lib.crt_ctx_destroy.argtypes = [ctypes.c_void_p]
        lib.crt_ctx_destroy.restype = None

        lib.crt_reconstruct_one_str.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.POINTER(ctypes.c_int64),
        ]
        lib.crt_reconstruct_one_str.restype = ctypes.c_void_p

        lib.crt_free_str.argtypes = [ctypes.c_void_p]
        lib.crt_free_str.restype = None

        lib.crt_reconstruct_chunk_bin.argtypes = [
            ctypes.c_void_p,
            ctypes.c_char_p,
            ctypes.c_int64,
            ctypes.c_int64,
            ctypes.c_int64,
            ctypes.c_int64,
            ctypes.c_int64,
            ctypes.c_int64,
            ctypes.c_int64,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.c_int,
            ctypes.POINTER(ctypes.c_uint64),
            ctypes.c_char_p,
            ctypes.POINTER(ctypes.c_int64),
            ctypes.POINTER(ctypes.c_int64),
            ctypes.POINTER(ctypes.c_int64),
            ctypes.POINTER(ctypes.c_int),
        ]
        lib.crt_reconstruct_chunk_bin.restype = ctypes.c_int
        _LIB = lib
    return _LIB


RC_LABELS = {
    0: "ok",
    -1: "bad_prime",
    -2: "alloc_fail",
    -3: "deg_mismatch",
    -4: "fresh_5pt_failed",
    -5: "c0==0",
    -6: "lc_mismatch",
    -7: "not_sqfree",
}


def solve_one_prime(modp: int):
    lib = get_lib()
    t0 = time.time()
    buf = (ctypes.c_uint64 * N_COEFFS)()
    eval_s = ctypes.c_double()
    interp_s = ctypes.c_double()
    rc = lib.solve_prime_1112_v2(
        ctypes.c_uint64(modp),
        buf,
        ctypes.byref(eval_s),
        ctypes.byref(interp_s),
    )
    dt = time.time() - t0
    if rc != 0:
        return (modp, None, RC_LABELS.get(rc, f"rc={rc}"), dt)

    coeff_bytes = bytes(buf)
    chk = struct.unpack("<Q", hashlib.sha256(coeff_bytes).digest()[:8])[0]
    rec = struct.pack(REC_HEADER_FMT, REC_MAGIC, modp, chk) + coeff_bytes
    return (modp, rec, f"ok(eval={eval_s.value:.1f}s,ip={interp_s.value:.1f}s)", dt)


# ---------------------------------------------------------------------------
# Binary checkpoint I/O + optional JSON prime import
# ---------------------------------------------------------------------------

def load_checkpoint_primes(bin_path: Path):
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


def import_json_primes(bin_path: Path, json_dir: Path, done_primes: list, done_set: set):
    if not json_dir or not json_dir.exists():
        return 0
    added = 0
    with bin_path.open("ab") as fh:
        for pf in sorted(json_dir.glob("p_*.json")):
            rec_json = json.loads(pf.read_text(encoding="utf-8"))
            s = rec_json.get("summary", {})
            p = int(s.get("prime", 0))
            coeffs = rec_json.get("coeffs_asc_mod_p", [])
            if (
                not s.get("ok")
                or p in done_set
                or p % 8 != 7
                or p >= (1 << 60)
                or len(coeffs) != N_COEFFS
                or coeffs[0] != 1
                or coeffs[DEG] != pow(2, LC_EXP2, p)
            ):
                continue
            coeff_bytes = struct.pack(REC_COEFFS_FMT, *coeffs)
            chk = struct.unpack("<Q", hashlib.sha256(coeff_bytes).digest()[:8])[0]
            fh.write(struct.pack(REC_HEADER_FMT, REC_MAGIC, p, chk) + coeff_bytes)
            fh.flush()
            done_primes.append(p)
            done_set.add(p)
            added += 1
    return added


def read_probe_columns(bin_path: Path, n_records: int, indices):
    cols = {j: [0] * n_records for j in indices}
    with bin_path.open("rb") as fh:
        for r in range(n_records):
            base = r * REC_BYTES + REC_HEADER_BYTES
            for j in indices:
                fh.seek(base + 8 * j)
                cols[j][r] = struct.unpack("<Q", fh.read(8))[0]
    return cols


def product_bit_length(primes):
    if not primes:
        return 0
    vals = [flint.fmpz(p) for p in primes]
    while len(vals) > 1:
        nxt = []
        for i in range(0, len(vals), 2):
            if i + 1 < len(vals):
                nxt.append(vals[i] * vals[i + 1])
            else:
                nxt.append(vals[i])
        vals = nxt
    return int(vals[0]).bit_length()


def eval_probes_c(primes, cols_dict):
    lib = get_lib()
    n_p = len(primes)
    p_arr = (ctypes.c_uint64 * n_p)(*primes)
    ctx = lib.crt_ctx_create(p_arr, n_p)
    assert ctx, "crt_ctx_create failed"
    vals = {}
    max_b = 0
    try:
        res_arr = (ctypes.c_uint64 * n_p)()
        bits_c = ctypes.c_int64()
        for j, col in cols_dict.items():
            for r in range(n_p):
                res_arr[r] = col[r]
            ptr = lib.crt_reconstruct_one_str(ctx, res_arr, ctypes.byref(bits_c))
            assert ptr, f"crt_reconstruct_one_str failed at j={j}"
            try:
                s = ctypes.string_at(ptr).decode("ascii")
            finally:
                lib.crt_free_str(ptr)
            vals[j] = s
            if bits_c.value > max_b:
                max_b = bits_c.value
    finally:
        lib.crt_ctx_destroy(ctx)
    return vals, max_b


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
# Parallel C-FLINT chunk CRT reconstruction + inline fresh-prime verification
# ---------------------------------------------------------------------------

_CRT_W_CTX = None
_CRT_W_BIN = None
_CRT_W_NREC = 0
_CRT_W_FRESH_P = None
_CRT_W_FRESH_COEFFS = None


def _init_crt_chunk_worker(primes, bin_path_str, n_records, fresh_primes, fresh_coeffs_list):
    global _CRT_W_CTX, _CRT_W_BIN, _CRT_W_NREC, _CRT_W_FRESH_P, _CRT_W_FRESH_COEFFS
    lib = get_lib()
    p_arr = (ctypes.c_uint64 * len(primes))(*primes)
    _CRT_W_CTX = lib.crt_ctx_create(p_arr, len(primes))
    assert _CRT_W_CTX, "worker crt_ctx_create failed"
    _CRT_W_BIN = bin_path_str.encode("utf-8")
    _CRT_W_NREC = n_records
    _CRT_W_FRESH_P = list(fresh_primes)
    _CRT_W_FRESH_COEFFS = fresh_coeffs_list


def _crt_chunk_worker(task):
    j0, j1, out_path_str = task
    lib = get_lib()
    cnt = j1 - j0
    n_f = len(_CRT_W_FRESH_P)
    fp_arr = (ctypes.c_uint64 * n_f)(*_CRT_W_FRESH_P) if n_f else None
    fs_arr = (ctypes.c_uint64 * (n_f * cnt))() if n_f else None
    for f in range(n_f):
        src = _CRT_W_FRESH_COEFFS[f]
        base = f * cnt
        for k in range(cnt):
            fs_arr[base + k] = src[j0 + k]

    max_b = ctypes.c_int64()
    max_d = ctypes.c_int64()
    mis_j = ctypes.c_int64()
    mis_f = ctypes.c_int()
    rc = lib.crt_reconstruct_chunk_bin(
        _CRT_W_CTX,
        _CRT_W_BIN,
        _CRT_W_NREC,
        REC_BYTES,
        REC_HEADER_BYTES,
        j0,
        j1,
        N_COEFFS,
        LC_EXP2,
        fp_arr,
        n_f,
        fs_arr,
        out_path_str.encode("utf-8"),
        ctypes.byref(max_b),
        ctypes.byref(max_d),
        ctypes.byref(mis_j),
        ctypes.byref(mis_f),
    )
    return (j0, j1, out_path_str, rc, max_b.value, max_d.value, mis_j.value, mis_f.value)


def assemble_poly_json_gz(out_gz: Path, degree: int, var: str, chunk_files: list, compresslevel: int = 6):
    out_gz.parent.mkdir(parents=True, exist_ok=True)
    tmp = out_gz.with_suffix(".gz.tmp")
    h_raw = hashlib.sha256()

    with gzip.open(tmp, "wb", compresslevel=compresslevel) as gz:
        def emit(b: bytes):
            h_raw.update(b)
            gz.write(b)

        emit(f'{{"degree":{degree},"var":"{var}","coeffs_asc":['.encode("ascii"))
        for cf in chunk_files:
            with Path(cf).open("rb") as fh:
                while True:
                    block = fh.read(4 * 1024 * 1024)
                    if not block:
                        break
                    emit(block)
        emit(b"]}")
    tmp.replace(out_gz)

    h_gz = hashlib.sha256()
    n_bytes = 0
    with out_gz.open("rb") as fh:
        while True:
            block = fh.read(4 * 1024 * 1024)
            if not block:
                break
            h_gz.update(block)
            n_bytes += len(block)
    return n_bytes, h_gz.hexdigest(), h_raw.hexdigest()


def write_poly_json_gz_from_fmpz_poly(path: Path, fp_poly, var: str, compresslevel: int = 6):
    deg = fp_poly.degree()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".gz.tmp")
    h_raw = hashlib.sha256()
    max_digits = 0
    with gzip.open(tmp, "wb", compresslevel=compresslevel) as gz:
        def emit(b: bytes):
            h_raw.update(b)
            gz.write(b)

        emit(f'{{"degree":{deg},"var":"{var}","coeffs_asc":['.encode("ascii"))
        for j in range(deg + 1):
            s = str(fp_poly[j])
            dlen = len(s) - 1 if s.startswith("-") else len(s)
            if dlen > max_digits:
                max_digits = dlen
            if j:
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
            block = fh.read(4 * 1024 * 1024)
            if not block:
                break
            h_gz.update(block)
            n_bytes += len(block)
    return n_bytes, h_gz.hexdigest(), h_raw.hexdigest(), max_digits


# ---------------------------------------------------------------------------
# Post-verification: Arb IVT root check + FLINT Taylor shift + Frobenius GCD
# ---------------------------------------------------------------------------

def load_ref_lambda_str(out_dir: Path, override_lambda: str = None):
    if override_lambda:
        return override_lambda, "cli"
    cert_p = out_dir / "cert_011_012.json"
    if cert_p.exists():
        c = json.loads(cert_p.read_text(encoding="utf-8"))
        pv = c.get("primal_verification", {})
        for key in ("lambda_str", "lambda", "lam_str", "lam"):
            if key in pv and pv[key] is not None:
                return str(pv[key]), f"cert.primal_verification.{key}"
        for key in ("M_str", "M"):
            if key in pv and pv[key] is not None:
                return f"M:{pv[key]}", f"cert.primal_verification.{key}"
    return "1.0000000003518857935551351043960054662184376128182", "summary_fallback"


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


def load_fmpz_poly_from_gz(gz_path: Path):
    with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
        data = json.load(fh)
    return flint.fmpz_poly([flint.fmpz(s) for s in data["coeffs_asc"]])


# ---------------------------------------------------------------------------
# Fast self-test (validates 7,000-prime C-FLINT CRT, chunk binary I/O, ref root)
# ---------------------------------------------------------------------------

def run_self_test(out_dir: Path):
    print("=== Running fast self-test for (11, 12) C-FLINT stack ===", flush=True)
    lib = get_lib()

    t0 = time.time()
    test_primes = next_primes_7mod8((1 << 60) - 1, 7000)
    tot_bits = product_bit_length(test_primes)
    p_arr = (ctypes.c_uint64 * len(test_primes))(*test_primes)
    ctx = lib.crt_ctx_create(p_arr, len(test_primes))
    assert ctx
    t_tree = time.time() - t0
    print(f"  1. C-FLINT fmpz_comb_t for 7000 60-bit primes ({tot_bits} bits): {t_tree:.3f}s", flush=True)

    # Test signed + and - 415,000-bit integers
    pos_val = (1 << 415000) + 98765432109876543210987654321
    neg_val = -((1 << 415000) + 12345678901234567890123456789)
    bits_c = ctypes.c_int64()
    for label, v in (("pos", pos_val), ("neg", neg_val)):
        res = (ctypes.c_uint64 * len(test_primes))(*[v % p for p in test_primes])
        t1 = time.time()
        ptr = lib.crt_reconstruct_one_str(ctx, res, ctypes.byref(bits_c))
        s = ctypes.string_at(ptr).decode("ascii")
        lib.crt_free_str(ptr)
        dt_ms = (time.time() - t1) * 1000.0
        assert s == str(v), f"CRT mismatch on {label}!"
        print(
            f"  2. 415k-bit C-FLINT CRT ({label}, {len(s)} chars, {bits_c.value} bits): {dt_ms:.2f} ms (EXACT)",
            flush=True,
        )
    lib.crt_ctx_destroy(ctx)

    # Test crt_reconstruct_chunk_bin on tiny 10-coeff synthetic binary file
    with tempfile.TemporaryDirectory(prefix="test_1112_crt_") as td:
        td_p = Path(td)
        small_primes = test_primes[:120]
        fresh_p = test_primes[120:122]
        n_c = 10
        lc_e = 5000
        true_coeffs = [1] + [(-1) ** j * ((1 << (400 * j)) + 17 * j) for j in range(1, n_c - 1)] + [1 << lc_e]
        syn_bin = td_p / "syn.bin"
        hdr_b = REC_HEADER_BYTES
        rec_b = hdr_b + 8 * n_c
        with syn_bin.open("wb") as fh:
            for p in small_primes:
                cb = struct.pack(f"<{n_c}Q", *[c % p for c in true_coeffs])
                fh.write(struct.pack(REC_HEADER_FMT, REC_MAGIC, p, 0) + cb)

        p_arr2 = (ctypes.c_uint64 * len(small_primes))(*small_primes)
        ctx2 = lib.crt_ctx_create(p_arr2, len(small_primes))
        fp_arr = (ctypes.c_uint64 * 2)(*fresh_p)
        fs_arr = (ctypes.c_uint64 * (2 * n_c))(*([c % fresh_p[0] for c in true_coeffs] + [c % fresh_p[1] for c in true_coeffs]))
        chunk_out = td_p / "chunk0.part"
        mb, md, mj, mf = ctypes.c_int64(), ctypes.c_int64(), ctypes.c_int64(), ctypes.c_int()
        rc = lib.crt_reconstruct_chunk_bin(
            ctx2, str(syn_bin).encode(), len(small_primes), rec_b, hdr_b,
            0, n_c, n_c, lc_e, fp_arr, 2, fs_arr, str(chunk_out).encode(),
            ctypes.byref(mb), ctypes.byref(md), ctypes.byref(mj), ctypes.byref(mf),
        )
        lib.crt_ctx_destroy(ctx2)
        assert rc == 0, f"chunk test failed rc={rc}"
        out_gz = td_p / "syn.json.gz"
        assemble_poly_json_gz(out_gz, n_c - 1, "D", [chunk_out], compresslevel=1)
        loaded = json.loads(gzip.open(out_gz, "rt").read())
        assert [int(x) for x in loaded["coeffs_asc"]] == true_coeffs
        print(f"  3. Binary chunk CRT + 2-fresh-prime check + gz stream: PASS (max_bits={mb.value})", flush=True)

    ref_s, ref_src = load_ref_lambda_str(out_dir)
    print(f"  4. Reference root ({ref_src}): {ref_s[:80]}... (len={len(ref_s)})", flush=True)
    print("=== Self-test PASSED! ===", flush=True)


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser(description="Exact 60-bit C-FLINT CRT solver for (11, 12) [deg=262144]")
    ap.add_argument("--workers", type=int, default=15, help="Worker processes (default 15 on 16-core spencer)")
    ap.add_argument("--bin-ckpt", type=Path, default=Path("Local/crt_primes_011_012.bin"))
    ap.add_argument("--out-dir", type=Path, default=Path("Local/rupert_011_012"))
    ap.add_argument("--import-json-dir", type=Path, default=None, help="Optional dir of p_*.json primes to import")
    ap.add_argument("--min-probe-primes", type=int, default=6600, help="Start CRT probe checks at this many primes")
    ap.add_argument("--max-primes", type=int, default=8000, help="Safety cap on number of 60-bit primes")
    ap.add_argument("--margin-bits", type=int, default=600, help="Required bit margin for integral CRT stabilization")
    ap.add_argument("--chunk-size", type=int, default=2048, help="Coefficients per parallel CRT chunk (default 2048)")
    ap.add_argument("--gz-level", type=int, default=6, help="Gzip compression level (default 6)")
    ap.add_argument("--ref-lambda", type=str, default=None, help="Optional high-precision reference lambda(11,12)")
    ap.add_argument("--reconstruct-only", action="store_true", help="Skip prime collection; reconstruct from bin-ckpt")
    ap.add_argument("--post-only", action="store_true", help="Skip CRT; run Arb + shift + Legendre on saved P_Delta")
    ap.add_argument("--skip-shift", action="store_true", help="Stop after saving & Arb-verifying P_Delta")
    ap.add_argument("--self-test", action="store_true", help="Run fast self-test of 7,000-prime C-FLINT CRT stack")
    args = ap.parse_args()

    if args.self_test:
        run_self_test(args.out_dir)
        return

    t_global = time.time()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    args.bin_ckpt.parent.mkdir(parents=True, exist_ok=True)
    p_delta_gz = args.out_dir / "poly_delta_011_012.json.gz"

    meta = {
        "m": M_DIM,
        "n": N_DIM,
        "degree": DEG,
        "lc_D_desc": f"2^{LC_EXP2}",
        "c0_D": "1",
    }

    if not args.post_only:
        done_primes = load_checkpoint_primes(args.bin_ckpt)
        done_set = set(done_primes)
        imported = import_json_primes(args.bin_ckpt, args.import_json_dir, done_primes, done_set)
        print(
            f"=== Solving (11, 12) [Codim1Staircase(11), deg={DEG}, 60-bit C-FLINT 5+3 MITM, "
            f"{args.workers} workers] ===",
            flush=True,
        )
        print(
            f"  Resumed {len(done_primes)} verified primes from {args.bin_ckpt} "
            f"(imported {imported} from JSON)",
            flush=True,
        )

        ctx = mp.get_context("spawn")
        prev_probe_vals = None
        converged = False
        batch_sz = args.workers

        def check_probes(cur_primes):
            nonlocal prev_probe_vals
            n_p = len(cur_primes)
            tot_bits = product_bit_length(cur_primes)
            cols = read_probe_columns(args.bin_ckpt, n_p, PROBE_INDICES)
            vals, max_b = eval_probes_c(cur_primes, cols)
            margin = tot_bits - max_b
            stable = (prev_probe_vals is not None and vals == prev_probe_vals and margin >= args.margin_bits)
            print(
                f"    [probe check @ {n_p} primes ({tot_bits} bits)] "
                f"max_probe_bits={max_b} (margin={margin} bits) | stable={stable}",
                flush=True,
            )
            prev_probe_vals = vals
            return stable

        if len(done_primes) >= args.min_probe_primes:
            check_probes(done_primes)
            prev_n = len(done_primes) - batch_sz
            if prev_n >= args.min_probe_primes:
                cols_prev = read_probe_columns(args.bin_ckpt, prev_n, PROBE_INDICES)
                vals_prev, _ = eval_probes_c(done_primes[:prev_n], cols_prev)
                tot_bits = product_bit_length(done_primes)
                max_b = max(int(v).bit_length() for v in prev_probe_vals.values())
                if vals_prev == prev_probe_vals and (tot_bits - max_b) >= args.margin_bits:
                    converged = True
                    print("  Resumed checkpoint already stabilized! Proceeding to reconstruction.", flush=True)

        if not converged and not args.reconstruct_only:
            all_candidates = next_primes_7mod8((1 << 60) - 1, args.max_primes + 32)
            pending_iter = (p for p in all_candidates if p not in done_set)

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
                    eta_rem = max(0, 6960 - len(done_primes))
                    rate = ok_cnt / max(dt_b, 1e-6)
                    eta_hr = (eta_rem / rate) / 3600.0 if rate > 0 else 0.0
                    print(
                        f"  [CRT (11,12)] +{ok_cnt:2d} in {dt_b:5.1f}s | total={len(done_primes):4d} "
                        f"({tot_bits:6d} bits) | elapsed={elapsed/60.0:5.1f}m | est_rem~{eta_hr:4.2f}h",
                        flush=True,
                    )

                    if len(done_primes) >= args.min_probe_primes:
                        if check_probes(done_primes):
                            converged = True

        if not converged and not args.reconstruct_only:
            raise RuntimeError(f"Did not converge within --max-primes={args.max_primes} primes!")

        crt_elapsed = time.time() - t_global
        n_used = len(done_primes)

        # Compute 2 fresh 60-bit primes BEFORE chunked reconstruction so C verifies every coeff inline
        print(
            f"\n=== Computing 2 fresh 60-bit primes for full {N_COEFFS}-coeff inline verification ===",
            flush=True,
        )
        t_fr = time.time()
        fresh_primes = next_primes_7mod8(min(done_primes), 2, skip_set=done_set)
        with ctx.Pool(processes=2) as pool:
            fresh_results = pool.map(solve_one_prime, fresh_primes)
        fresh_coeffs_list = []
        for modp, rec, status, dt_p in fresh_results:
            assert rec is not None, f"Fresh prime p={modp} failed: {status}"
            fresh_coeffs_list.append(struct.unpack_from(REC_COEFFS_FMT, rec, REC_HEADER_BYTES))
            print(f"  [FRESH PRIME READY] p={modp} ({dt_p:.1f}s, {status})", flush=True)
        fresh_elapsed = time.time() - t_fr

        print(
            f"\n=== Reconstructing & verifying all {N_COEFFS} coeffs via C-FLINT fmpz_multi_CRT_ui "
            f"({n_used} primes, {args.workers} workers) ===",
            flush=True,
        )
        t_rec = time.time()
        tmp_chunk_dir = args.out_dir / "_crt_chunks_tmp"
        if tmp_chunk_dir.exists():
            shutil.rmtree(tmp_chunk_dir)
        tmp_chunk_dir.mkdir(parents=True, exist_ok=True)

        tasks = []
        chunk_files = []
        for j0 in range(0, N_COEFFS, args.chunk_size):
            j1 = min(N_COEFFS, j0 + args.chunk_size)
            cf = str(tmp_chunk_dir / f"chunk_{j0:06d}.part")
            tasks.append((j0, j1, cf))
            chunk_files.append(cf)

        max_bits_all = 0
        h_D_digits = 0
        done_chunks = 0
        with ctx.Pool(
            processes=args.workers,
            initializer=_init_crt_chunk_worker,
            initargs=(done_primes, str(args.bin_ckpt), n_used, fresh_primes, fresh_coeffs_list),
        ) as pool:
            for j0, j1, cf, rc, mb, md, mj, mf in pool.imap_unordered(_crt_chunk_worker, tasks):
                if rc != 0:
                    raise RuntimeError(
                        f"CRT chunk [{j0}:{j1}) failed: rc={rc}, mismatch_j={mj}, mismatch_f={mf}"
                    )
                if mb > max_bits_all:
                    max_bits_all = mb
                if md > h_D_digits:
                    h_D_digits = md
                done_chunks += 1
                if done_chunks % 16 == 0 or done_chunks == len(tasks):
                    print(
                        f"    [CRT chunks] {done_chunks}/{len(tasks)} done | "
                        f"max_bits={max_bits_all} | h_D={h_D_digits}d | elapsed={time.time()-t_rec:.1f}s",
                        flush=True,
                    )

        rec_elapsed = time.time() - t_rec
        print(
            f"  PASS: All {N_COEFFS} coeffs reconstructed & verified against 2 fresh primes in {rec_elapsed:.1f}s | "
            f"c0=1, lc=2^{LC_EXP2}, max_bits={max_bits_all}, h_D={h_D_digits}d ({h_D_digits/DEG:.4f}/deg)",
            flush=True,
        )

        t_sv = time.time()
        pd_bytes, pd_sha_gz, pd_sha_raw = assemble_poly_json_gz(
            p_delta_gz, DEG, "D", chunk_files, compresslevel=args.gz_level
        )
        shutil.rmtree(tmp_chunk_dir)
        print(
            f"  Saved verified P_Delta -> {p_delta_gz} ({pd_bytes/1e6:.2f} MB gz, {time.time()-t_sv:.1f}s)",
            flush=True,
        )

        meta.update({
            "crt_primes_60bit": n_used,
            "crt_elapsed_s": round(crt_elapsed, 2),
            "reconstruct_elapsed_s": round(rec_elapsed, 2),
            "fresh_verify_primes": fresh_primes,
            "fresh_verify_elapsed_s": round(fresh_elapsed, 2),
            "h_D_digits": h_D_digits,
            "max_D_bits": max_bits_all,
            "poly_delta_gz_file": str(p_delta_gz),
            "poly_delta_gz_bytes": pd_bytes,
            "poly_delta_gz_sha256": pd_sha_gz,
            "poly_delta_raw_sha256": pd_sha_raw,
        })
        (args.out_dir / "meta_011_012.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    # -----------------------------------------------------------------------
    # Post-verification: Arb IVT root check + optional Taylor shift + Legendre
    # -----------------------------------------------------------------------
    print(f"\n=== Loading {p_delta_gz} into FLINT fmpz_poly for Arb verification ===", flush=True)
    t_ld = time.time()
    fp_D = load_fmpz_poly_from_gz(p_delta_gz)
    print(f"  Loaded deg={fp_D.degree()} fmpz_poly in {time.time()-t_ld:.1f}s", flush=True)

    ref_raw, ref_src = load_ref_lambda_str(args.out_dir, args.ref_lambda)
    print(f"=== Arb Verification Against Reference ({ref_src}) ===", flush=True)
    t_arb = time.time()
    flint.ctx.dps = 300
    if ref_raw.startswith("M:"):
        M_ref = flint.arb(ref_raw[2:])
        f_ref = flint.arb(1) / M_ref
        lam_ref = f_ref * f_ref
    else:
        lam_ref = flint.arb(ref_raw)
        f_ref = lam_ref.sqrt()
    D_ref = lam_ref - 1

    ap_D = flint.arb_poly(fp_D)
    val_D = ap_D(D_ref)
    eps = flint.arb("1e-80") if len(ref_raw) >= 90 else flint.arb("1e-40")
    v_lo = ap_D(D_ref - eps)
    v_hi = ap_D(D_ref + eps)
    ivt_ok = bool((v_lo < 0 and v_hi > 0) or (v_lo > 0 and v_hi < 0))

    ap_dD = ap_D.derivative()
    D_cur = D_ref
    for _ in range(4):
        D_cur = D_cur - ap_D(D_cur) / ap_dD(D_cur)
    f_root = (flint.arb(1) + D_cur).sqrt()
    diff_f = abs(f_root - f_ref)
    diff_D = abs(D_cur - D_ref)
    arb_elapsed = time.time() - t_arb
    print(f"  P_Delta(D_ref)    = {val_D.str(12)}", flush=True)
    print(f"  IVT bracket +/-{eps.str(3)}: {ivt_ok} (v_lo={v_lo.str(8)}, v_hi={v_hi.str(8)})", flush=True)
    print(f"  |f_root - f_ref|  = {diff_f.str(8)} | |D_root - D_ref| = {diff_D.str(8)} ({arb_elapsed:.2f}s)", flush=True)
    assert ivt_ok, "IVT bracket failed against reference root!"

    meta.update({
        "arb_ref_source": ref_src,
        "arb_P_Delta_val": val_D.str(12),
        "arb_ivt_ok": ivt_ok,
        "arb_diff_f": diff_f.str(10),
        "arb_diff_D": diff_D.str(10),
        "arb_polished_f_200d": f_root.str(200),
        "arb_polished_D_200d": D_cur.str(200),
    })

    if not args.skip_shift:
        print("\n=== Shifting P_Delta(D) -> P_lambda(k) = P_Delta(k - 1) via FLINT ===", flush=True)
        t_sh = time.time()
        fp_k = fp_D(flint.fmpz_poly([-1, 1]))
        shift_elapsed = time.time() - t_sh

        sum_k = flint.fmpz(0)
        for j in range(N_COEFFS):
            sum_k += fp_k[j]
        assert int(sum_k) == 1, f"Shift check failed: P_lambda(1) = {sum_k} != 1"
        assert fp_k[DEG] == fp_D[DEG], "Shift check failed: leading coefficient changed!"

        p_lam_gz = args.out_dir / "poly_lambda_011_012.json.gz"
        t_sv2 = time.time()
        pk_bytes, pk_sha_gz, pk_sha_raw, h_k_digits = write_poly_json_gz_from_fmpz_poly(
            p_lam_gz, fp_k, "k", compresslevel=args.gz_level
        )
        print(
            f"  FLINT shift done in {shift_elapsed:.2f}s | h_k={h_k_digits}d ({h_k_digits/DEG:.4f}/deg) | "
            f"Saved -> {p_lam_gz} ({pk_bytes/1e6:.2f} MB gz, {time.time()-t_sv2:.1f}s)",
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
    meta_p = args.out_dir / "meta_011_012.json"
    meta_p.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    print(f"\n=== ALL DONE! Saved metadata -> {meta_p} | total wall={meta['total_wall_s']/60.0:.2f} min ===", flush=True)


if __name__ == "__main__":
    main()
