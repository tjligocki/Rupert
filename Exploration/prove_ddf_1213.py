#!/usr/bin/env python3
"""Parallel C-FLINT DDF irreducibility & subfield-non-containment driver for (12, 13)."""

import argparse
import ctypes
import json
import multiprocessing as mp
import os
import resource
import sys
import time
from pathlib import Path

DEG = 1_048_064
HALF_DEG = DEG // 2  # 524,032
TARGET_MASK = 1 | (1 << DEG)

# 12 cached primes from /tmp/pdelta_1213_sweep/:
# First 8 run concurrently: 4 split (7 mod 8) + 2 (3 mod 8) + 2 (5 mod 8)
DEFAULT_PRIMES = [
    5000087, 5000111, 5000167, 5000263,  # p == 7 mod 8 (split; witness Q(sqrt(2)) not in Q(lam))
    5000011, 5000299,                    # p == 3 mod 8 (inert)
    5000077, 5000197,                    # p == 5 mod 8 (inert)
    5000311, 5000399,                    # backup split
    5000339, 5000213,                    # backup inert
]


def load_ddf_lib() -> ctypes.CDLL:
    lib_path = Path(__file__).resolve().parent / "libddf_1112.so"
    lib = ctypes.CDLL(str(lib_path))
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
    return lib


def subset_sum_mask(degs) -> int:
    bs = 1
    for d in degs:
        bs |= (bs << int(d))
    return bs


def ddf_worker(p: int, bin_path_str: str, out_q):
    try:
        lib = load_ddf_lib()
        raw = Path(bin_path_str).read_bytes()
        expected_bytes = (DEG + 1) * 4
        if len(raw) != expected_bytes:
            out_q.put({"p": p, "rc": -10, "error": f"bad_size:{len(raw)}!={expected_bytes}"})
            return

        coeffs = (ctypes.c_uint32 * (DEG + 1)).from_buffer_copy(raw)
        out_degs = (ctypes.c_int32 * DEG)()
        n_degs = ctypes.c_int64(0)
        sqfree = ctypes.c_int(0)
        elapsed = ctypes.c_double(0.0)

        rc = lib.ddf_degree_multiset(
            ctypes.c_uint64(p),
            coeffs,
            ctypes.c_int64(DEG),
            out_degs,
            ctypes.byref(n_degs),
            ctypes.byref(sqfree),
            ctypes.byref(elapsed),
        )
        rss_mb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
        if rc != 0:
            out_q.put({"p": p, "rc": int(rc), "elapsed_s": round(elapsed.value, 2), "rss_mb": round(rss_mb, 1)})
            return

        degs = sorted((int(out_degs[i]) for i in range(n_degs.value)), reverse=True)
        out_q.put({
            "p": p,
            "p_mod_8": p % 8,
            "rc": 0,
            "sqfree": bool(sqfree.value),
            "n_factors": len(degs),
            "max_deg": degs[0] if degs else 0,
            "sum_deg": sum(degs),
            "degs": degs,
            "elapsed_s": round(elapsed.value, 2),
            "rss_mb": round(rss_mb, 1),
            "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        })
    except Exception as exc:
        out_q.put({"p": p, "rc": -99, "error": repr(exc)})


def self_test(cache_dir: Path, primes):
    lib = load_ddf_lib()
    # Test on f(x) = (x^2 + 1)(x^3 + x + 1) mod 7 -> irreducible factors deg 2 and deg 3
    p = 7
    # (x^2 + 1)(x^3 + x + 1) = x^5 + 2x^3 + x^2 + x + 1
    coeffs = (ctypes.c_uint32 * 6)(1, 1, 1, 2, 0, 1)
    out_degs = (ctypes.c_int32 * 5)()
    n_degs = ctypes.c_int64(0)
    sqfree = ctypes.c_int(0)
    elapsed = ctypes.c_double(0.0)
    rc = lib.ddf_degree_multiset(p, coeffs, 5, out_degs, ctypes.byref(n_degs), ctypes.byref(sqfree), ctypes.byref(elapsed))
    degs = sorted(int(out_degs[i]) for i in range(n_degs.value))
    assert rc == 0 and sqfree.value == 1 and degs == [2, 3], f"DDF self-test failed: rc={rc}, degs={degs}"

    # Verify subset-sum bitset at DEG scale
    m1 = subset_sum_mask([600_000, 448_064])
    m2 = subset_sum_mask([700_000, 348_064])
    assert (m1 & m2) == TARGET_MASK

    # Verify all requested .bin inputs exist and have exact byte size
    exp_bytes = (DEG + 1) * 4
    missing = []
    for pr in primes:
        bp = cache_dir / f"pdelta_1213_p{pr}.bin"
        if not bp.exists() or bp.stat().st_size != exp_bytes:
            missing.append(str(bp))
    if missing:
        raise FileNotFoundError(f"Missing or wrong-size .bin inputs: {missing}")
    print(f"SELF-TEST OK: libddf_1112.so verified, {len(primes)} cached .bin files verified ({exp_bytes:,} bytes each).")


def load_progress(progress_path: Path):
    done = {}
    if progress_path.exists():
        for line in progress_path.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            if rec.get("rc") == 0 and rec.get("sum_deg") == DEG:
                done[int(rec["p"])] = rec
    return done


def analyze_proof(completed: dict):
    inter = (1 << (DEG + 1)) - 1
    irred_witness_primes = []
    sqrt2_witnesses = []

    for p, rec in sorted(completed.items(), key=lambda kv: kv[1].get("elapsed_s", 0.0)):
        if not rec.get("sqfree"):
            continue
        bs = subset_sum_mask(rec["degs"])
        new_inter = inter & bs
        if new_inter != inter:
            inter = new_inter
            irred_witness_primes.append(p)
        if rec["p_mod_8"] in (1, 7) and rec["max_deg"] > HALF_DEG:
            sqrt2_witnesses.append({
                "p": p,
                "p_mod_8": rec["p_mod_8"],
                "max_deg": rec["max_deg"],
                "n_factors": rec["n_factors"],
            })

    remaining_sums = inter.bit_count()
    irred_ok = (inter == TARGET_MASK)
    sqrt2_ok = (len(sqrt2_witnesses) > 0)
    return irred_ok, sqrt2_ok, remaining_sums, irred_witness_primes, sqrt2_witnesses


def write_proof_json(out_path: Path, completed: dict, irred_ok: bool, sqrt2_ok: bool,
                     remaining_sums: int, irred_witness_primes, sqrt2_witnesses, total_wall_s: float):
    fs_path = Path("Local/rupert_012_013/field_split_1213.json")
    hensel_count = None
    if fs_path.exists():
        fs = json.loads(fs_path.read_text(encoding="utf-8"))
        hensel_count = fs.get("hensel_nonsq_witness_count")

    payload = {
        "m": 12,
        "n": 13,
        "deg_lambda": DEG,
        "deg_M": 2 * DEG,
        "lc_D_desc": "2^699904",
        "method": "modular_DDF_subset_sum_without_full_CRT",
        "note_unconditional_bridge": (
            "Modular DDF proves Q-irreducibility of the cleared resultant R_12(D) unconditionally "
            "once paired with the algebraic degree bound deg(R_12) <= 1,048,064."
        ),
        "mod_p_irreducibility_closed": irred_ok,
        "remaining_subset_sums": remaining_sums,
        "irred_witness_primes": irred_witness_primes,
        "sqrt2_not_subfield_witnessed": sqrt2_ok,
        "sqrt2_witnesses": sqrt2_witnesses,
        "hensel_nonsq_witness_count": hensel_count,
        "primes_completed": len(completed),
        "total_wall_s": round(total_wall_s, 2),
        "per_prime": [completed[p] for p in sorted(completed)],
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="Parallel DDF runner for (12, 13) [deg=1,048,064].")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--cache-dir", type=Path, default=Path("/tmp/pdelta_1213_sweep"))
    ap.add_argument("--progress", type=Path, default=Path("Local/rupert_012_013/ddf_1213_progress.jsonl"))
    ap.add_argument("--out-json", type=Path, default=Path("Local/rupert_012_013/ddf_1213_proof.json"))
    ap.add_argument("--primes", type=int, nargs="*", default=DEFAULT_PRIMES)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()

    self_test(args.cache_dir, args.primes)
    if args.self_test:
        return

    args.progress.parent.mkdir(parents=True, exist_ok=True)
    completed = load_progress(args.progress)
    t0 = time.time()

    print(
        f"=== (12, 13) Parallel DDF Campaign (deg={DEG:,}, workers={args.workers}, "
        f"queue={len(args.primes)}, already_done={len(completed)}) ===",
        flush=True,
    )

    irred_ok, sqrt2_ok, rem_sums, irred_w, sq2_w = analyze_proof(completed)
    if irred_ok and sqrt2_ok:
        print(f"Already proved from checkpoint! irred={irred_w}, sqrt2={sq2_w}", flush=True)
        write_proof_json(args.out_json, completed, irred_ok, sqrt2_ok, rem_sums, irred_w, sq2_w, 0.0)
        return

    pending = [p for p in args.primes if p not in completed]
    ctx = mp.get_context("spawn")
    out_q = ctx.Queue()
    active = {}  # p -> Process

    def launch_more():
        while pending and len(active) < args.workers:
            p = pending.pop(0)
            bp = str(args.cache_dir / f"pdelta_1213_p{p}.bin")
            proc = ctx.Process(target=ddf_worker, args=(p, bp, out_q))
            proc.start()
            active[p] = proc
            print(f"  [LAUNCH] p={p} (mod8={p%8}, pid={proc.pid}) | active={len(active)}, pending={len(pending)}", flush=True)

    launch_more()

    try:
        while active:
            rec = out_q.get()
            p = int(rec["p"])
            proc = active.pop(p, None)
            if proc is not None:
                proc.join(timeout=5)

            if rec.get("rc") != 0:
                print(f"  [ERROR]  p={p} rc={rec.get('rc')} err={rec.get('error', '')} elapsed={rec.get('elapsed_s')}s", flush=True)
                launch_more()
                continue

            with args.progress.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(rec) + "\n")
                fh.flush()
                os.fsync(fh.fileno())

            completed[p] = rec
            irred_ok, sqrt2_ok, rem_sums, irred_w, sq2_w = analyze_proof(completed)
            top5 = rec["degs"][:5]
            print(
                f"  [DONE]   p={p} (mod8={rec['p_mod_8']}) | sqf={rec['sqfree']} "
                f"n_fac={rec['n_factors']} max_deg={rec['max_deg']:,} top5={top5} | "
                f"elapsed={rec['elapsed_s']:.1f}s ({rec['elapsed_s']/3600:.2f}h) rss={rec['rss_mb']:.1f} MB | "
                f"rem_subset_sums={rem_sums:,} irred={irred_ok} sqrt2_not_sub={sqrt2_ok}",
                flush=True,
            )

            write_proof_json(args.out_json, completed, irred_ok, sqrt2_ok, rem_sums, irred_w, sq2_w, time.time() - t0)

            if irred_ok and sqrt2_ok:
                print(
                    f"\n=== PROOF TARGETS MET! irred_witnesses={irred_w} | "
                    f"sqrt2_witnesses={[w['p'] for w in sq2_w]} ===",
                    flush=True,
                )
                print(f"Terminating {len(active)} remaining worker(s)...", flush=True)
                for rp, rproc in list(active.items()):
                    if rproc.is_alive():
                        rproc.terminate()
                        rproc.join(timeout=5)
                active.clear()
                break

            launch_more()
    finally:
        for rproc in active.values():
            if rproc.is_alive():
                rproc.terminate()
                rproc.join(timeout=5)

    print(f"Finished in {(time.time() - t0)/3600:.2f}h. Proof snapshot -> {args.out_json}", flush=True)


if __name__ == "__main__":
    main()
