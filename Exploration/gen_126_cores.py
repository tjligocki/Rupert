#!/usr/bin/env python3
"""
gen_126_cores.py — Step 1 of the 126-core closure certificate E_126 for m = 3.

1. Independently enumerates all canonical irreducible-core strata (p_2 = 0,
   multiplicity <= 1 on all 10 mixed sign types, |M_2| >= q + 1, exact
   sign-orthogonality and column-support >= q + 1) across q in {5, 6, 7},
   r in {1, 2} modulo the 8-element symmetry group B_2 fixing column 2.
2. Verifies exact stratum counts (59, 35, 16, 10, 4, 2) summing to 126
   (independently checking Milestone 3, Tables 1-2) and computes SHA-256
   digests plus exact-verified outward-rounded cutoffs lam_cut < q + c_r.
3. Runs Pass 1 (path_a_iv.exclude_stratum_v51, only_degenerate=False) in
   parallel across all 126 strata and writes `cert_m3_126_pass1.json`.
"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import hashlib
import itertools
import json
from pathlib import Path
import sys
import time

import mpmath as mp
import numpy as np


# All 10 mixed sign types for m = 3 (normalized so first nonzero entry is +1)
T2_COL2 = [(1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]
T3_COL2 = [(1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)]
M2_POOL = T2_COL2 + T3_COL2
T01_POOL = [(1, 1, 0), (1, -1, 0)]
PURE_0 = (1, 0, 0)
PURE_1 = (0, 1, 0)

EXPECTED_COUNTS = {
    (5, 1): 59,  # (3, 16)
    (5, 2): 35,  # (3, 17)
    (6, 1): 16,  # (3, 19)
    (6, 2): 10,  # (3, 20)
    (7, 1): 4,   # (3, 22)
    (7, 2): 2,   # (3, 23)
}


def normalize_row(row):
    """Normalize a nonzero sign row modulo overall sign (first nonzero > 0)."""
    for v in row:
        if v != 0:
            return tuple(row) if v > 0 else tuple(-x for x in row)
    raise ValueError("Zero row encountered.")


def canonicalize_b2(rows):
    """
    Canonical representative of a sign matrix modulo the 8-element group B_2
    fixing column 2 (column swap 0 <-> 1 and sign flips on cols 0, 1, modulo
    overall row signs; note col-2 negation equals simultaneous col-0,1 flip).
    """
    best = None
    for swap in (False, True):
        for s0 in (1, -1):
            for s1 in (1, -1):
                transformed = []
                for r0, r1, r2 in rows:
                    a, b = (r1, r0) if swap else (r0, r1)
                    transformed.append(normalize_row((s0 * a, s1 * b, r2)))
                transformed.sort()
                cand = tuple(transformed)
                if best is None or cand < best:
                    best = cand
    return best


def passes_combinatorial_filters(rows, q):
    """Check column-support >= q + 1 and exact sign-orthogonality on all pairs."""
    for col in range(3):
        if sum(1 for r in rows if r[col] != 0) < q + 1:
            return False
    for p, s in ((0, 1), (0, 2), (1, 2)):
        prods = [r[p] * r[s] for r in rows if r[p] != 0 and r[s] != 0]
        if prods:
            if not (any(v > 0 for v in prods) and any(v < 0 for v in prods)):
                return False
    return True


def exact_verified_lam_cut(q, r):
    """
    Return an IEEE-754 float64 strictly below q + c_r, verified with exact
    Fraction arithmetic against the quadratic minimal polynomial P_lambda(k).
    """
    with mp.workdps(50):
        if r == 1:
            lam_mp = mp.mpf(q + 15) - 4 * mp.sqrt(14)
        elif r == 2:
            lam_mp = mp.mpf(q + 10) - 4 * mp.sqrt(6)
        else:
            raise ValueError(f"Unexpected residue r={r}")
        lam_f = float(np.nextafter(float(lam_mp), -np.inf))

    # Exact algebraic check: for k < b, k < b - sqrt(N) <=> P_lambda(k) > 0
    k_fr = Fraction(lam_f)
    if r == 1:
        b, c = q + 15, q * q + 30 * q + 1
    else:
        b, c = q + 10, q * q + 20 * q + 4
    while not (k_fr < b and (k_fr * k_fr - 2 * b * k_fr + c) > 0):
        lam_f = float(np.nextafter(lam_f, -np.inf))
        k_fr = Fraction(lam_f)
    return lam_f


def generate_126_manifest():
    """Enumerate all canonical residual irreducible cores for q in {5, 6, 7}."""
    records = []
    cid = 0

    for q in (5, 6, 7):
        for r in (1, 2):
            n = 3 * q + r
            lam_cut = exact_verified_lam_cut(q, r)
            seen = set()

            for m2_size in range(q + 1, 9):
                for m2_sub in itertools.combinations(M2_POOL, m2_size):
                    for k01 in (0, 1, 2):
                        rem = n - m2_size - k01
                        if rem < 0 or rem > 2 * q:
                            continue
                        for s01 in itertools.combinations(T01_POOL, k01):
                            for p0 in range(max(0, rem - q), min(q, rem) + 1):
                                p1 = rem - p0
                                rows = (
                                    [PURE_0] * p0
                                    + [PURE_1] * p1
                                    + list(s01)
                                    + list(m2_sub)
                                )
                                if not passes_combinatorial_filters(rows, q):
                                    continue
                                canon = canonicalize_b2(rows)
                                if canon in seen:
                                    continue
                                seen.add(canon)

            canon_sorted = sorted(seen)
            exp = EXPECTED_COUNTS[(q, r)]
            assert len(canon_sorted) == exp, (
                f"Count mismatch at (3, {n}): got {len(canon_sorted)}, expected {exp}"
            )

            for canon in canon_sorted:
                sig = [list(row) for row in canon]
                h = hashlib.sha256(
                    json.dumps(sig, separators=(",", ":")).encode("utf-8")
                ).hexdigest()
                m2_cnt = sum(1 for row in canon if row[2] != 0)
                n3_cnt = sum(1 for row in canon if all(x != 0 for x in row))
                n2_cnt = sum(1 for row in canon if sum(x != 0 for x in row) == 2)
                p0_cnt = sum(1 for row in canon if row == PURE_0)
                p1_cnt = sum(1 for row in canon if row == PURE_1)
                records.append(
                    {
                        "core_id": cid,
                        "m": 3,
                        "n": n,
                        "q": q,
                        "r": r,
                        "lam_cut_float64": lam_cut,
                        "counts": {
                            "p0": p0_cnt,
                            "p1": p1_cnt,
                            "p2": 0,
                            "M2": m2_cnt,
                            "n_2nz": n2_cnt,
                            "n_3nz": n3_cnt,
                        },
                        "sha256": h,
                        "sign_matrix": sig,
                    }
                )
                cid += 1

    assert len(records) == 126, f"Expected 126 total cores, got {len(records)}"
    return records


def _worker_pass1(payload):
    """Run audited Path A v5.1 interval exclusion on one irreducible core."""
    rec, timeout = payload
    from path_a_iv import exclude_stratum_v51

    res = exclude_stratum_v51(
        rec["sign_matrix"],
        rec["lam_cut_float64"],
        only_degenerate=False,
        timeout=timeout,
    )
    return rec["core_id"], {
        "status": res["status"],
        "evals": int(res.get("evals", 0)),
        "leaves": int(res.get("leaves", 0)),
        "refuted": int(res.get("refuted", 0)),
        "wall_s": round(float(res.get("wall", 0.0)), 4),
    }


def main():
    parser = argparse.ArgumentParser(
        description="Generate the 126-core m=3 manifest and run Pass 1 (Path A v5.1)."
    )
    parser.add_argument(
        "--workers", type=int, default=8,
        help="Parallel worker processes for Pass 1 (default: 8).",
    )
    parser.add_argument(
        "--timeout", type=float, default=30.0,
        help="Per-core timeout in seconds for Path A v5.1 (default: 30.0).",
    )
    parser.add_argument(
        "--out", default="cert_m3_126_pass1.json",
        help="Output JSON file (default: cert_m3_126_pass1.json).",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    records = generate_126_manifest()
    by_case = Counter((rec["q"], rec["r"]) for rec in records)
    print(
        f"[gen_126_cores] Verified exact manifest: {len(records)} cores | "
        + ", ".join(f"(3,{3*q+r})={by_case[(q,r)]}" for q, r in sorted(EXPECTED_COUNTS)),
        flush=True,
    )

    results_by_id = {}
    t_p1 = time.perf_counter()
    workers = max(1, min(args.workers, len(records)))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_worker_pass1, (rec, args.timeout)) for rec in records]
        done = 0
        for fut in as_completed(futs):
            cid, pres = fut.result()
            results_by_id[cid] = pres
            done += 1
            if pres["status"] != "PROVEN_EXCLUDED" or done % 25 == 0 or done == 126:
                rec = records[cid]
                print(
                    f"[gen_126_cores] [{done:3d}/126] core={cid:3d} (3,{rec['n']:2d}) "
                    f"M2={rec['counts']['M2']} -> {pres['status']} "
                    f"(evals={pres['evals']}, leaves={pres['leaves']}, wall={pres['wall_s']:.2f}s)",
                    flush=True,
                )

    for rec in records:
        rec["pass1_path_a"] = results_by_id[rec["core_id"]]

    excl = sum(1 for rec in records if rec["pass1_path_a"]["status"] == "PROVEN_EXCLUDED")
    surv = [rec for rec in records if rec["pass1_path_a"]["status"] != "PROVEN_EXCLUDED"]
    wall_p1 = time.perf_counter() - t_p1

    print("\n--- Pass 1 (Path A v5.1) Summary by (3, n) ---")
    for (q, r) in sorted(EXPECTED_COUNTS):
        n = 3 * q + r
        sub = [rec for rec in records if rec["n"] == n]
        sub_ex = sum(1 for rec in sub if rec["pass1_path_a"]["status"] == "PROVEN_EXCLUDED")
        print(f"  (3, {n:2d}) | total={len(sub):2d} | excluded={sub_ex:2d} | survivors={len(sub) - sub_ex:2d}")
    print(f"TOTAL: excluded={excl}/126 | survivors={len(surv)} | wall={wall_p1:.2f}s\n", flush=True)

    payload = {
        "certificate_name": "m3_126_cores_pass1",
        "total_cores": len(records),
        "pass1_excluded": excl,
        "pass1_survivors": len(surv),
        "survivor_core_ids": [rec["core_id"] for rec in surv],
        "expected_counts": {f"3_{3*q+r}": v for (q, r), v in sorted(EXPECTED_COUNTS.items())},
        "wall_seconds": round(time.perf_counter() - t0, 4),
        "cores": records,
    }
    Path(args.out).write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"[gen_126_cores] Wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()