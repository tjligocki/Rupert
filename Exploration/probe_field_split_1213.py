#!/usr/bin/env python3
"""Parallel mod-p characterization & Legendre field-split sweep for (12, 13)."""

import argparse
import ctypes
import json
import multiprocessing as mp
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

DEG_EXP = 1_048_064
MAX_ROOTS_LOG = 32


class ProbeResult(ctypes.Structure):
    _fields_ = [
        ("deg", ctypes.c_int64),
        ("c0_raw", ctypes.c_uint64),
        ("lc_norm", ctypes.c_uint64),
        ("lc_expected", ctypes.c_uint64),
        ("fresh_pass", ctypes.c_int),
        ("sqfree", ctypes.c_int),
        ("n_fp_roots", ctypes.c_int),
        ("n_sq_roots", ctypes.c_int),
        ("n_nonsq_roots", ctypes.c_int),
        ("n_logged_roots", ctypes.c_int),
        ("root_D", ctypes.c_uint64 * MAX_ROOTS_LOG),
        ("root_k", ctypes.c_uint64 * MAX_ROOTS_LOG),
        ("root_P", ctypes.c_uint64 * MAX_ROOTS_LOG),
        ("root_dP", ctypes.c_uint64 * MAX_ROOTS_LOG),
        ("root_leg", ctypes.c_int * MAX_ROOTS_LOG),
        ("scan_s", ctypes.c_double),
        ("eval_s", ctypes.c_double),
        ("interp_s", ctypes.c_double),
        ("check_s", ctypes.c_double),
        ("frob_s", ctypes.c_double),
    ]


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == a:
            return True
        if n % a == 0:
            return False
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def next_primes_mod8(start: int, rem: int, count: int):
    out = []
    p = start + ((rem - (start % 8)) % 8)
    while len(out) < count:
        if is_prime(p):
            out.append(p)
        p += 8
    return out


def run_one_prime(task):
    p, n_pts, n_threads, cache_dir_str = task
    lib = ctypes.CDLL(str(Path(__file__).resolve().parent / "libcodim1_1213.so"))
    lib.probe_prime_1213_omp.argtypes = [
        ctypes.c_uint64,
        ctypes.c_int64,
        ctypes.c_int,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint32),
        ctypes.POINTER(ProbeResult),
    ]
    lib.probe_prime_1213_omp.restype = ctypes.c_int

    res = ProbeResult()
    buf = (ctypes.c_uint32 * (DEG_EXP + 1))() if cache_dir_str else None
    t0 = time.time()
    rc = lib.probe_prime_1213_omp(
        p,
        n_pts,
        n_threads,
        1,
        buf if buf is not None else ctypes.POINTER(ctypes.c_uint32)(),
        ctypes.byref(res),
    )
    wall = time.time() - t0

    saved_bin = None
    if cache_dir_str and rc == 0 and res.deg == DEG_EXP and res.fresh_pass == 1:
        cache_dir = Path(cache_dir_str)
        cache_dir.mkdir(parents=True, exist_ok=True)
        bin_p = cache_dir / f"pdelta_1213_p{p}.bin"
        bin_p.write_bytes(bytes(buf))
        saved_bin = str(bin_p)

    roots = []
    for i in range(res.n_logged_roots):
        roots.append({
            "D_mod_p": int(res.root_D[i]),
            "k_mod_p": int(res.root_k[i]),
            "P_mod_p": int(res.root_P[i]),
            "dP_mod_p": int(res.root_dP[i]),
            "simple": bool(res.root_P[i] == 0 and res.root_dP[i] != 0),
            "legendre_k": int(res.root_leg[i]),
        })

    return {
        "p": p,
        "p_mod_8": p % 8,
        "rc": rc,
        "deg": int(res.deg),
        "deg_match": bool(res.deg == DEG_EXP),
        "fresh_5pt": bool(res.fresh_pass),
        "sqfree": bool(res.sqfree),
        "c0_nonzero": bool(res.c0_raw != 0),
        "lc_norm": int(res.lc_norm),
        "lc_expected": int(res.lc_expected),
        "lc_match": bool(res.lc_norm == res.lc_expected),
        "n_fp_roots": int(res.n_fp_roots),
        "n_sq_roots": int(res.n_sq_roots),
        "n_nonsq_roots": int(res.n_nonsq_roots),
        "roots": roots,
        "timing_s": {
            "wall": round(wall, 2),
            "scan": round(res.scan_s, 2),
            "eval": round(res.eval_s, 2),
            "interp": round(res.interp_s, 2),
            "check": round(res.check_s, 2),
            "frob": round(res.frob_s, 2),
        },
        "saved_bin": saved_bin,
    }


def main():
    ap = argparse.ArgumentParser(description="Mod-p characterization & field-split sweep for (12, 13).")
    ap.add_argument("--start", type=int, default=5_000_000)
    ap.add_argument("--primes-per-rem", type=int, default=6)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--threads", type=int, default=6)
    ap.add_argument("--cache-dir", type=str, default="/tmp/pdelta_1213_sweep")
    ap.add_argument("--out-json", type=str, default="Local/rupert_012_013/field_split_1213.json")
    args = ap.parse_args()

    primes = []
    for rem in (3, 5, 7):
        primes.extend(next_primes_mod8(args.start, rem, args.primes_per_rem))

    tasks = [(p, DEG_EXP + 6, args.threads, args.cache_dir) for p in primes]
    print(
        f"=== (12, 13) Field-Split & Law Verification Sweep: {len(tasks)} primes "
        f"({args.primes_per_rem} each for p == 3, 5, 7 mod 8), "
        f"{args.workers} workers x {args.threads} OMP threads ===",
        flush=True,
    )

    t0 = time.time()
    results = []
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as ex:
        futs = {ex.submit(run_one_prime, t): t[0] for t in tasks}
        for fut in as_completed(futs):
            r = fut.result()
            results.append(r)
            ok_str = "PASS" if (r["rc"] == 0 and r["deg_match"] and r["fresh_5pt"] and r["lc_match"] and r["sqfree"]) else "FAIL"
            ts = r["timing_s"]
            print(
                f"  [{ok_str}] p={r['p']:>9d} (mod8={r['p_mod_8']}) | "
                f"deg={r['deg']:,} lc_ok={r['lc_match']} sqf={r['sqfree']} | "
                f"roots={r['n_fp_roots']} (sq={r['n_sq_roots']}, nonsq={r['n_nonsq_roots']}) | "
                f"wall={ts['wall']:.1f}s (eval={ts['eval']:.1f}s, frob={ts['frob']:.1f}s)",
                flush=True,
            )

    results.sort(key=lambda r: (r["p_mod_8"], r["p"]))
    total_wall = time.time() - t0

    stats = {}
    hensel_witnesses = []
    all_passed = True
    for rem in (3, 5, 7):
        sub = [r for r in results if r["p_mod_8"] == rem]
        sq = sum(r["n_sq_roots"] for r in sub)
        nsq = sum(r["n_nonsq_roots"] for r in sub)
        ok_cnt = sum(1 for r in sub if r["rc"] == 0 and r["deg_match"] and r["fresh_5pt"] and r["lc_match"] and r["sqfree"])
        if ok_cnt != len(sub):
            all_passed = False
        stats[f"p_mod8_{rem}"] = {"primes": len(sub), "passed": ok_cnt, "sq": sq, "nonsq": nsq}
        for r in sub:
            if rem in (3, 5):
                for rt in r["roots"]:
                    if rt["simple"] and rt["legendre_k"] == -1:
                        hensel_witnesses.append({
                            "p": r["p"],
                            "p_mod_8": rem,
                            "D_mod_p": rt["D_mod_p"],
                            "k_mod_p": rt["k_mod_p"],
                            "P_mod_p": rt["P_mod_p"],
                            "dP_mod_p": rt["dP_mod_p"],
                            "simple": True,
                            "lc_nonzero": True,
                            "legendre_k": -1,
                        })

    summary = {
        "m": 12,
        "n": 13,
        "expected_deg_lambda": DEG_EXP,
        "expected_deg_M": 2 * DEG_EXP,
        "expected_lc_D_desc": "2^699904",
        "all_primes_passed": all_passed,
        "total_primes": len(results),
        "total_wall_s": round(total_wall, 2),
        "legendre_stats": stats,
        "hensel_nonsq_witness_count": len(hensel_witnesses),
        "hensel_nonsq_witnesses": hensel_witnesses,
        "per_prime": results,
    }

    out_p = Path(args.out_json)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print("\n=== Summary ===", flush=True)
    print(f"Total wall: {total_wall:.1f}s | all_primes_passed={all_passed}", flush=True)
    for k, v in stats.items():
        print(f"  {k}: {v}", flush=True)
    print(f"Simple Hensel non-square witnesses (p == 3, 5 mod 8): {len(hensel_witnesses)}", flush=True)
    print(f"Wrote {out_p}", flush=True)


if __name__ == "__main__":
    main()
