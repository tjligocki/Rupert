#!/usr/bin/env python3
"""Parallel C-FLINT distinct-degree subset-sum Z-irreducibility prover for (11, 12) [deg=262144].

Reads pre-reduced mod-p polynomials from /tmp/pdelta_1112_mod30.bin (verified against
Local/crt_primes_011_012.bin), computes exact irreducible factor degree multisets via
FLINT square-free + distinct-degree factorization (skipping equal-degree splitting),
and proves both Z-irreducibility and Q(sqrt(2)) not subset Q(lambda).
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
import ctypes
import json
import multiprocessing as mp
import resource
import struct
import sys
import time
from pathlib import Path

import flint
import poly_io

sys.set_int_max_str_digits(0)

M_DIM = 11
N_DIM = 12
DEG = 262144
N_COEFFS = DEG + 1
LC_EXP2 = 174592
LIB_PATH = Path(__file__).resolve().parent / "libddf_1112.so"

# Prioritize Wave 1 (15 cores): 10 inert (mod8 in {3,5}) + 5 sqfree split (mod8 in {1,7})
PREFERRED_ORDER = [
    11, 59, 29, 37, 61, 107, 109, 67, 43, 53,
    23, 17, 47, 71, 73,
    103, 101, 113, 89, 97, 83, 127, 79, 31, 19, 13, 41, 7, 5, 3,
]

_LIB = None


def get_lib():
    global _LIB
    if _LIB is None:
        lib = ctypes.CDLL(str(LIB_PATH))
        lib.ddf_degree_multiset.argtypes = [
            ctypes.c_uint64,
            ctypes.POINTER(ctypes.c_uint32),
            ctypes.c_int64,
            ctypes.POINTER(ctypes.c_int32),
            ctypes.POINTER(ctypes.c_int64),
            ctypes.POINTER(ctypes.c_int),
            ctypes.POINTER(ctypes.c_double),
        ]
        lib.ddf_degree_multiset.restype = ctypes.c_int
        _LIB = lib
    return _LIB


def run_ddf_c(p: int, coeffs_bytes: bytes, deg: int):
    lib = get_lib()
    n_c = deg + 1
    assert len(coeffs_bytes) == 4 * n_c
    in_buf = (ctypes.c_uint32 * n_c).from_buffer_copy(coeffs_bytes)
    out_degs = (ctypes.c_int32 * deg)()
    out_n = ctypes.c_int64()
    out_sqf = ctypes.c_int()
    dt = ctypes.c_double()
    rc = lib.ddf_degree_multiset(
        ctypes.c_uint64(p),
        in_buf,
        ctypes.c_int64(deg),
        out_degs,
        ctypes.byref(out_n),
        ctypes.byref(out_sqf),
        ctypes.byref(dt),
    )
    if rc != 0:
        return (p, False, None, dt.value, f"ddf_rc={rc}")
    degs = sorted(int(out_degs[i]) for i in range(out_n.value))
    if sum(degs) != deg:
        return (p, bool(out_sqf.value), None, dt.value, f"sum_deg={sum(degs)} != {deg}")
    return (p, bool(out_sqf.value), degs, dt.value, "ok")


def worker_ddf(task):
    p, bin_path_str, idx, n_primes, deg = task
    n_c = deg + 1
    off = 8 + 4 * n_primes + idx * 4 * n_c
    with open(bin_path_str, "rb") as fh:
        fh.seek(off)
        raw = fh.read(4 * n_c)
    return run_ddf_c(p, raw, deg)


def subset_sum_mask(degs):
    mask = 1
    for d in degs:
        mask |= mask << d
    return mask


def mask_to_nontrivial_degs(mask, deg):
    out = []
    m = mask & ~1 & ~(1 << deg)
    while m:
        lsb = m & -m
        out.append(lsb.bit_length() - 1)
        m ^= lsb
    return out


def find_minimal_witnesses(records, deg):
    target = 1 | (1 << deg)
    scored = []
    for rec in records:
        m = subset_sum_mask(rec["degs"])
        scored.append((m.bit_count(), rec, m))
    scored.sort(key=lambda x: (x[0], x[1]["p"]))

    chosen = []
    cur = (1 << (deg + 1)) - 1
    remaining = list(scored)
    while cur != target and remaining:
        best_idx = min(range(len(remaining)), key=lambda i: (cur & remaining[i][2]).bit_count())
        _, rec, m = remaining.pop(best_idx)
        new_cur = cur & m
        if new_cur == cur:
            break
        cur = new_cur
        chosen.append(rec)

    if cur == target:
        pruned = list(chosen)
        for rec in list(chosen):
            test = [r for r in pruned if r["p"] != rec["p"]]
            inter = (1 << (deg + 1)) - 1
            for r in test:
                inter &= subset_sum_mask(r["degs"])
            if inter == target:
                pruned = test
        chosen = pruned
    return chosen, (cur == target)


def run_self_test():
    print("=== Running C-FLINT DDF self-test ===", flush=True)
    # 1. Synthetic ramified polynomial mod 17
    p = 17
    f1 = flint.nmod_poly([1, 1], p)             # deg 1
    f2 = flint.nmod_poly([3, 1, 1], p)          # check via factor()
    f3 = flint.nmod_poly([2, 0, 1, 1], p)
    f4 = flint.nmod_poly([5, 2, 0, 1, 0, 1], p)
    poly = (f1 ** 3) * (f2 ** 2) * f3 * f4 * 7
    deg = poly.degree()
    _, facs = poly.factor()
    want_degs = sorted(f.degree() for f, e in facs for _ in range(e))
    raw = struct.pack(f"<{deg + 1}I", *[int(poly[j]) for j in range(deg + 1)])
    _, sqf, got_degs, dt, status = run_ddf_c(p, raw, deg)
    assert status == "ok" and got_degs == want_degs and not sqf, f"synth mismatch: {got_degs} vs {want_degs}"
    print(f"  1. Synthetic ramified deg={deg} mod {p}: EXACT match ({len(got_degs)} factors, sqf={sqf})", flush=True)

    # 2. Certified (8, 9) [deg=4064] across square-free and ramified primes
    cs = [flint.fmpz(s) for s in poly_io.load_poly_coeffs(8, 9, kind="lambda")]
    d8 = len(cs) - 1
    for p8 in (3, 7, 11, 23):
        cp = [int(z % p8) % p8 for z in cs]
        fp = flint.nmod_poly(cp, p8)
        t0 = time.time()
        _, facs = fp.factor()
        t_fac = time.time() - t0
        want = sorted(f.degree() for f, e in facs for _ in range(e))
        raw8 = struct.pack(f"<{d8 + 1}I", *cp)
        _, sqf8, got, t_ddf, st = run_ddf_c(p8, raw8, d8)
        assert st == "ok" and got == want, f"(8,9) mismatch mod {p8}: {got} vs {want}"
        print(
            f"  2. (8,9) mod {p8:2d} (sqf={str(sqf8):5s}): EXACT ({len(got):2d} factors, max={max(got):4d}) | "
            f"factor={t_fac:.3f}s vs DDF={t_ddf:.3f}s ({t_fac/max(t_ddf,1e-6):.2f}x)",
            flush=True,
        )
    print("=== Self-test PASSED! ===", flush=True)


def main():
    ap = argparse.ArgumentParser(description="Parallel C-FLINT DDF Z-irreducibility prover for (11, 12)")
    ap.add_argument("--workers", type=int, default=15)
    ap.add_argument("--mod-bin", type=Path, default=Path("/tmp/pdelta_1112_mod30.bin"))
    ap.add_argument("--poly-gz", type=Path, default=Path("Local/rupert_011_012/poly_delta_011_012.json.gz"))
    ap.add_argument("--meta-json", type=Path, default=Path("Local/rupert_011_012/meta_011_012.json"))
    ap.add_argument("--out-proof", type=Path, default=Path("Local/rupert_011_012/irred_proof_011_012.json"))
    ap.add_argument("--progress-jsonl", type=Path, default=Path("Local/rupert_011_012/irred_1112_progress.jsonl"))
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    if args.self_test:
        run_self_test()
        return

    t_global = time.time()
    with args.mod_bin.open("rb") as fh:
        n_primes, n_coeffs = struct.unpack("<II", fh.read(8))
        bin_primes = list(struct.unpack(f"<{n_primes}I", fh.read(4 * n_primes)))
    assert n_coeffs == N_COEFFS, f"Expected {N_COEFFS} coeffs, got {n_coeffs}"
    p_to_idx = {p: i for i, p in enumerate(bin_primes)}

    ordered_primes = [p for p in PREFERRED_ORDER if p in p_to_idx]
    for p in bin_primes:
        if p not in ordered_primes:
            ordered_primes.append(p)

    # Resume any already-completed primes
    completed = []
    done_p = set()
    possible_bits = (1 << (DEG + 1)) - 1
    target_bits = 1 | (1 << DEG)
    sqrt2_not_sub = []

    if args.progress_jsonl.exists():
        for line in args.progress_jsonl.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            rec = json.loads(line)
            if rec["p"] in done_p:
                continue
            done_p.add(rec["p"])
            completed.append(rec)
            possible_bits &= subset_sum_mask(rec["degs"])
            if rec["p_mod_8"] in (1, 7) and rec["max_deg"] > DEG // 2:
                sqrt2_not_sub.append(rec)

    print(
        f"=== Proving Z-Irreducibility of (11, 12) [deg={DEG}] via C-FLINT DDF ({args.workers} workers) ===",
        flush=True,
    )
    print(f"  Loaded {n_primes} pre-reduced primes from {args.mod_bin} (resumed {len(completed)})", flush=True)
    print(f"  Wave 1 order (first 15): {ordered_primes[:15]}", flush=True)

    proven = (possible_bits == target_bits)
    todo_tasks = [
        (p, str(args.mod_bin), p_to_idx[p], n_primes, DEG)
        for p in ordered_primes
        if p not in done_p
    ]

    if not (proven and sqrt2_not_sub):
        ctx = mp.get_context("spawn")
        t_fac = time.time()
        pool = ctx.Pool(processes=args.workers)
        try:
            with args.progress_jsonl.open("a", encoding="utf-8") as pfh:
                for p, sqfree, degs, dt_p, status in pool.imap_unordered(worker_ddf, todo_tasks):
                    if degs is None:
                        print(f"  [SKIP p={p:4d}] {status} ({dt_p:.1f}s)", flush=True)
                        continue
                    possible_bits &= subset_sum_mask(degs)
                    rem_cnt = possible_bits.bit_count() - 2
                    rec = {
                        "p": p,
                        "p_mod_8": p % 8,
                        "sqfree": sqfree,
                        "n_factors": len(degs),
                        "max_deg": max(degs),
                        "degs": degs,
                        "elapsed_s": round(dt_p, 2),
                    }
                    completed.append(rec)
                    pfh.write(json.dumps(rec) + "\n")
                    pfh.flush()
                    if rec["p_mod_8"] in (1, 7) and rec["max_deg"] > DEG // 2:
                        sqrt2_not_sub.append(rec)

                    top5 = sorted(degs, reverse=True)[:5]
                    s2_tag = " [PROVES sqrt(2) not in Q(lam)!]" if (rec["p_mod_8"] in (1, 7) and rec["max_deg"] > DEG // 2) else ""
                    print(
                        f"  [#{len(completed):2d} p={p:4d} (mod8={p%8}) sqf={str(sqfree):5s}] "
                        f"n_fac={len(degs):2d}, top5={top5} ({dt_p:6.1f}s) -> rem_cand={rem_cnt}{s2_tag}",
                        flush=True,
                    )
                    if possible_bits == target_bits:
                        proven = True
                    if proven and sqrt2_not_sub:
                        print(
                            f"\n  *** Z-IRREDUCIBILITY + Q(sqrt(2)) not subset Q(lambda) PROVEN after "
                            f"{len(completed)} primes ({time.time() - t_fac:.1f}s)! Terminating remaining workers. ***",
                            flush=True,
                        )
                        pool.terminate()
                        break
        finally:
            pool.terminate()
            pool.join()

    surviving = mask_to_nontrivial_degs(possible_bits, DEG)
    witnesses, wit_ok = find_minimal_witnesses(completed, DEG) if proven else ([], False)

    proof_doc = {
        "m": M_DIM,
        "n": N_DIM,
        "degree": DEG,
        "poly_source": str(args.poly_gz),
        "c0_D": "1",
        "lc_D": f"2^{LC_EXP2}",
        "z_irreducible_proven": bool(proven and wit_ok),
        "sqrt2_not_subfield_proven": bool(len(sqrt2_not_sub) > 0),
        "sqrt2_not_subfield_witnesses": [
            {"p": r["p"], "p_mod_8": r["p_mod_8"], "sqfree": r["sqfree"], "max_deg": r["max_deg"]}
            for r in sqrt2_not_sub
        ],
        "method": "modular_subset_sum_intersection",
        "factor_engine": "flint_nmod_poly_factor_distinct_deg",
        "primes_completed": len(completed),
        "surviving_nontrivial_degrees": surviving[:100],
        "surviving_count": len(surviving),
        "minimal_witness_primes": [w["p"] for w in witnesses],
        "minimal_witnesses": witnesses,
        "all_completed_primes": completed,
        "total_wall_s": round(time.time() - t_global, 2),
        "peak_rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0, 1),
    }

    args.out_proof.parent.mkdir(parents=True, exist_ok=True)
    args.out_proof.write_text(json.dumps(proof_doc, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved proof record -> {args.out_proof}", flush=True)

    if proven and wit_ok:
        print(f"  Minimal witness primes ({len(witnesses)}): {[w['p'] for w in witnesses]}", flush=True)
        for w in witnesses:
            print(f"    p={w['p']:4d} (mod8={w['p_mod_8']}, sqf={w['sqfree']}): degs={w['degs']}", flush=True)
        if args.meta_json.exists():
            meta = json.loads(args.meta_json.read_text(encoding="utf-8"))
            meta["z_irreducible_proven"] = True
            meta["irred_proof_file"] = str(args.out_proof)
            meta["irred_witness_primes"] = [w["p"] for w in witnesses]
            meta["sqrt2_not_subfield_proven"] = bool(len(sqrt2_not_sub) > 0)
            args.meta_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
            print(f"  Updated {args.meta_json} with irreducibility proof status.", flush=True)


if __name__ == "__main__":
    main()
