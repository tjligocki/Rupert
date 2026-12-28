#!/usr/bin/env python3
"""Parallel modular subset-sum Z-irreducibility prover for (10, 11) [deg=65408].

Because c0(P_Delta) = 1 (primitive) and lc(P_Delta) = 2^43904, every odd prime p >= 3
preserves full degree 65,408. Any factor A(D) in Z[D] of degree k must satisfy
k in SubsetSums(FactorDegs(P_Delta mod p)) for every odd prime p. Once the
intersection of achievable degree sets collapses to {0, 65408}, Z-irreducibility
(and Q-irreducibility by Gauss's Lemma) is unconditionally proven.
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
import array
import gc
import gzip
import json
import multiprocessing as mp
import resource
import sys
import time
from pathlib import Path
import poly_io

import flint
import sympy as sp

sys.set_int_max_str_digits(0)

DEG = 65408
N_COEFFS = DEG + 1
LC_EXP2 = 43904


def subset_sum_mask(degs):
    """Exact bitmask of all achievable subset sums of multiset degs."""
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


def select_candidate_primes(n_primes: int, start_prime: int = 3):
    """Build candidate odd primes prioritizing p == 3, 5 (mod 8) to break the sqrt(2) split,
    interleaved with p == 1, 7 (mod 8) for full Frobenius coverage."""
    inert, split = [], []
    p = int(sp.nextprime(start_prime - 1))
    if p == 2:
        p = 3
    need_inert = (3 * n_primes) // 4 + 4
    need_split = n_primes // 4 + 4
    while len(inert) < need_inert or len(split) < need_split:
        if p % 8 in (3, 5):
            if len(inert) < need_inert:
                inert.append(p)
        else:
            if len(split) < need_split:
                split.append(p)
        p = int(sp.nextprime(p))

    out = []
    ii = si = 0
    while len(out) < n_primes:
        for _ in range(3):
            if len(out) < n_primes and ii < len(inert):
                out.append(inert[ii])
                ii += 1
        if len(out) < n_primes and si < len(split):
            out.append(split[si])
            si += 1
    return out


def reduce_chunk_worker(task):
    """Convert chunk of decimal strings to fmpz and reduce mod batched prime products."""
    j0, str_chunk, prime_groups = task
    n_c = len(str_chunk)
    # prime_groups: list of (prod_M, [p0, p1, ...])
    out = {p: array.array("I", [0]) * n_c for _, grp in prime_groups for p in grp}
    for idx, s in enumerate(str_chunk):
        z = flint.fmpz(s)
        for prod_M, grp in prime_groups:
            r = int(z % prod_M)
            if r < 0:
                r += prod_M
            for p in grp:
                out[p][idx] = r % p
    return j0, {p: arr.tobytes() for p, arr in out.items()}


def factor_prime_worker(task):
    """Factor P_Delta mod p via FLINT nmod_poly.factor() and return factor degree multiset."""
    p, coeff_bytes, deg = task
    t0 = time.time()
    arr = array.array("I")
    arr.frombytes(coeff_bytes)
    fp = flint.nmod_poly(arr.tolist(), p)
    if fp.degree() != deg:
        return (p, False, None, time.time() - t0, f"deg={fp.degree()} != {deg}")
    sqfree = fp.gcd(fp.derivative()).degree() == 0
    _, facs = fp.factor()
    degs = sorted(d for f, e in facs for d in ([f.degree()] * e))
    if sum(degs) != deg:
        return (p, sqfree, None, time.time() - t0, f"sum(degs)={sum(degs)} != {deg}")
    return (p, sqfree, degs, time.time() - t0, "ok")


def find_minimal_witnesses(records, deg):
    """Greedily pick a minimal subset of primes whose subset-sum intersection is {0, deg}."""
    target = 1 | (1 << deg)
    # Prefer primes with fewest achievable subset sums (smallest popcount)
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

    # Prune any redundant earlier witness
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


def run_calibration_89():
    """Fast ~1-2s sanity calibration on certified (8, 9) [deg=4064]."""
    c8_path = Path("Local/rupert_008_009/cert_008_009.json")
    if not c8_path.exists():
        print("  [Calib (8,9)] Skipped (cert_008_009.json not found)", flush=True)
        return
    t0 = time.time()
    c8 = json.loads(c8_path.read_text(encoding="utf-8"))
    cs = [flint.fmpz(s) for s in poly_io.load_poly_coeffs(8, 9, kind="lambda")]
    d8 = len(cs) - 1
    primes = select_candidate_primes(12)
    cur = (1 << (d8 + 1)) - 1
    target = 1 | (1 << d8)
    used = []
    for p in primes:
        cp = [int(z % p) % p for z in cs]
        fp = flint.nmod_poly(cp, p)
        assert fp.degree() == d8
        tp = time.time()
        _, facs = fp.factor()
        degs = sorted(d for f, e in facs for d in ([f.degree()] * e))
        cur &= subset_sum_mask(degs)
        rem = cur.bit_count() - 2
        used.append((p, p % 8, len(degs), max(degs), rem, time.time() - tp))
        if cur == target:
            break
    print(f"=== Calibration on (8, 9) [deg={d8}] completed in {time.time() - t0:.2f}s ===", flush=True)
    for p, pm8, nf, mxd, rem, dt in used:
        print(f"  p={p:3d} (mod8={pm8}) | n_fac={nf:2d}, max_deg={mxd:4d}, rem_cand={rem:4d} ({dt:.2f}s)", flush=True)
    assert cur == target, f"(8,9) calibration did not collapse in 12 primes (rem={cur.bit_count()-2})"
    print(f"  -> (8, 9) Z-irreducibility proven in {len(used)} primes!", flush=True)


def main():
    ap = argparse.ArgumentParser(description="Parallel modular subset-sum Z-irreducibility prover for (10, 11)")
    ap.add_argument("--workers", type=int, default=32, help="Worker processes (default 32; keep <= 36)")
    ap.add_argument("--num-primes", type=int, default=64, help="Number of small odd primes to prepare (default 64)")
    ap.add_argument("--start-prime", type=int, default=3, help="Starting odd prime (default 3)")
    ap.add_argument("--poly-gz", type=Path, default=Path("Local/rupert_010_011/poly_delta_010_011.json.gz"))
    ap.add_argument("--meta-json", type=Path, default=Path("Local/rupert_010_011/meta_010_011.json"))
    ap.add_argument("--out-proof", type=Path, default=Path("Local/rupert_010_011/irred_proof_010_011.json"))
    ap.add_argument("--skip-calib", action="store_true", help="Skip (8, 9) calibration")
    args = ap.parse_args()

    t_global = time.time()
    if not args.skip_calib:
        run_calibration_89()

    print(
        f"\n=== Proving Z-Irreducibility of (10, 11) [deg={DEG}] across {args.workers} workers ===",
        flush=True,
    )
    primes = select_candidate_primes(args.num_primes, args.start_prime)
    print(
        f"  Selected {len(primes)} odd primes in [{min(primes)}, {max(primes)}] "
        f"(inert mod8 in {{3,5}}: {sum(p % 8 in (3, 5) for p in primes)}, "
        f"split mod8 in {{1,7}}: {sum(p % 8 in (1, 7) for p in primes)})",
        flush=True,
    )

    # Batch primes into products < 2^48 for fast fmpz reduction
    prime_groups = []
    cur_grp, cur_prod = [], 1
    for p in primes:
        if cur_grp and cur_prod * p >= (1 << 48):
            prime_groups.append((cur_prod, cur_grp))
            cur_grp, cur_prod = [p], p
        else:
            cur_grp.append(p)
            cur_prod *= p
    if cur_grp:
        prime_groups.append((cur_prod, cur_grp))

    t0 = time.time()
    data = json.loads(gzip.open(args.poly_gz, "rt", encoding="utf-8").read())
    coeffs_str = data["coeffs_asc"]
    del data
    assert len(coeffs_str) == N_COEFFS, f"Expected {N_COEFFS} coeffs, got {len(coeffs_str)}"
    assert coeffs_str[0] == "1", "Expected primitive c0 = 1"
    assert coeffs_str[DEG] == str(flint.fmpz(1) << LC_EXP2), "Expected lc = 2^43904"
    print(f"  Loaded {args.poly_gz} ({N_COEFFS} coeffs, c0=1, lc=2^{LC_EXP2}) in {time.time() - t0:.2f}s", flush=True)

    # Parallel reduction modulo all candidate primes
    t_red = time.time()
    ctx = mp.get_context("spawn")
    chunk_sz = (N_COEFFS + args.workers - 1) // args.workers
    red_tasks = [
        (j0, coeffs_str[j0 : min(N_COEFFS, j0 + chunk_sz)], prime_groups)
        for j0 in range(0, N_COEFFS, chunk_sz)
    ]
    reduced_parts = {p: {} for p in primes}
    with ctx.Pool(processes=args.workers) as pool:
        for j0, part_map in pool.imap_unordered(reduce_chunk_worker, red_tasks):
            for p, b in part_map.items():
                reduced_parts[p][j0] = b

    del coeffs_str, red_tasks
    gc.collect()

    coeff_bytes_by_p = {}
    for p in primes:
        coeff_bytes_by_p[p] = b"".join(reduced_parts[p][j0] for j0 in sorted(reduced_parts[p]))
        assert len(coeff_bytes_by_p[p]) == 4 * N_COEFFS
    del reduced_parts
    print(f"  Reduced all {N_COEFFS} coeffs mod {len(primes)} primes in {time.time() - t_red:.2f}s", flush=True)

    # Parallel FLINT nmod_poly.factor() with live subset-sum intersection and early exit
    print("\n=== Factoring P_Delta mod p in parallel (early exit on {0, 65408}) ===", flush=True)
    t_fac = time.time()
    factor_tasks = [(p, coeff_bytes_by_p[p], DEG) for p in primes]
    del coeff_bytes_by_p

    possible_bits = (1 << (DEG + 1)) - 1
    target_bits = 1 | (1 << DEG)
    completed = []
    proven = False

    with ctx.Pool(processes=args.workers) as pool:
        for p, sqfree, degs, dt_p, status in pool.imap_unordered(factor_prime_worker, factor_tasks):
            if degs is None:
                print(f"  [SKIP p={p:4d}] {status} ({dt_p:.1f}s)", flush=True)
                continue
            mask = subset_sum_mask(degs)
            possible_bits &= mask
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
            top5 = sorted(degs, reverse=True)[:5]
            print(
                f"  [#{len(completed):2d} p={p:4d} (mod8={p%8}) sqf={str(sqfree):5s}] "
                f"n_fac={len(degs):2d}, top5={top5} ({dt_p:5.1f}s) -> rem_cand={rem_cnt}",
                flush=True,
            )
            if possible_bits == target_bits:
                proven = True
                print(
                    f"\n  *** Z-IRREDUCIBILITY PROVEN after {len(completed)} primes "
                    f"({time.time() - t_fac:.1f}s)! Terminating remaining workers. ***",
                    flush=True,
                )
                break

    surviving = mask_to_nontrivial_degs(possible_bits, DEG)
    witnesses, wit_ok = find_minimal_witnesses(completed, DEG) if proven else ([], False)

    proof_doc = {
        "m": 10,
        "n": 11,
        "degree": DEG,
        "poly_source": str(args.poly_gz),
        "c0_D": "1",
        "lc_D": f"2^{LC_EXP2}",
        "z_irreducible_proven": bool(proven and wit_ok),
        "method": "modular_subset_sum_intersection",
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
            meta["irred_proof_method"] = "modular_subset_sum_intersection"
            meta["irred_proof_file"] = str(args.out_proof)
            meta["irred_witness_primes"] = [w["p"] for w in witnesses]
            meta["irred_wall_s"] = proof_doc["total_wall_s"]
            if meta.get("legendre_witnesses"):
                meta["deg_M_proven"] = True
            args.meta_json.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
            print(f"  Updated {args.meta_json} (z_irreducible_proven=True, deg_M_proven={meta.get('deg_M_proven')})", flush=True)
    else:
        print(
            f"  Did NOT collapse to {{0, {DEG}}} in {len(completed)} primes; "
            f"{len(surviving)} candidate degrees remain (first 25: {surviving[:25]}).",
            flush=True,
        )


if __name__ == "__main__":
    main()
