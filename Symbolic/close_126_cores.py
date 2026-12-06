#!/usr/bin/env python3
"""
close_126_cores.py — Step 2 (Final Closure) of the 126-core certificate E_126
for the all-n (n >= 3) crystallization theorem at m = 3.

Reads `cert_m3_126_pass1.json` (122/126 cores already closed by Path A v5.1),
verifies every manifest digest and exact rational cutoff lam_cut < q + c_r,
and closes the 4 remaining r = 1 survivors (cores 26, 38, 102, 122) via
outward-rounded IEEE-754 interval branch-and-bound in normalized inverse-dual
space B = Gamma^{-1} (normalized by b_22 = 1):

  1. Presence of all 4 three-nonzero sign types with det(Gamma) != 0 forces
     strict diagonal dominance of B:
       b_00 > |b_01| + |b_02|,  b_11 > |b_01| + |b_12|,  1 > |b_02| + |b_12|.
  2. Combining |M_2| = q + 1, H_22 = lambda >= q + delta_lo, and D_tau < 2(b_00 + b_11 + 1)
     forces the exact compact bound:
       b_00 + b_11 < (1 - delta_lo) / (1 + delta_lo) < 0.936.
  3. On this compact 5D polytope, every 3-nonzero denominator is strictly
     positive and every 2-nonzero row admits both its exact cofactor formula
     and the factor-canceled upper bound 2*b_kk / (1 - b_00 - b_11), removing
     the Gamma-space det(Gamma) = 0 singularity completely.

Writes the complete audited certificate `cert_m3_126_cores.json`.
"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
import time

import numpy as np


T3_SIGNS = ((1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1))
EXPECTED_COUNTS = {
    (5, 1): 59,
    (5, 2): 35,
    (6, 1): 16,
    (6, 2): 10,
    (7, 1): 4,
    (7, 2): 2,
}


# ---------------------------------------------------------------------------
# Strictly outward-rounded IEEE-754 vectorized interval primitives
# ---------------------------------------------------------------------------

def iv_add(a, b):
    return (
        np.nextafter(a[0] + b[0], -np.inf),
        np.nextafter(a[1] + b[1], np.inf),
    )


def iv_sub(a, b):
    return (
        np.nextafter(a[0] - b[1], -np.inf),
        np.nextafter(a[1] - b[0], np.inf),
    )


def iv_add_const(a, c):
    return (
        np.nextafter(a[0] + c, -np.inf),
        np.nextafter(a[1] + c, np.inf),
    )


def iv_sub_from_one(a):
    return (
        np.nextafter(1.0 - a[1], -np.inf),
        np.nextafter(1.0 - a[0], np.inf),
    )


def iv_scale(c, a):
    if c == 0.0:
        z = np.zeros_like(a[0])
        return (z, z)
    if c == 1.0:
        return a
    if c == -1.0:
        return (-a[1], -a[0])
    if c > 0.0:
        return (
            np.nextafter(c * a[0], -np.inf),
            np.nextafter(c * a[1], np.inf),
        )
    return (
        np.nextafter(c * a[1], -np.inf),
        np.nextafter(c * a[0], np.inf),
    )


def iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    lo = np.minimum(np.minimum(p1, p2), np.minimum(p3, p4))
    hi = np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))
    return (np.nextafter(lo, -np.inf), np.nextafter(hi, np.inf))


def iv_sqr(a):
    lo_sq = np.where((a[0] <= 0.0) & (a[1] >= 0.0), 0.0, np.minimum(a[0] * a[0], a[1] * a[1]))
    hi_sq = np.maximum(a[0] * a[0], a[1] * a[1])
    return (
        np.where(lo_sq > 0.0, np.nextafter(lo_sq, -np.inf), 0.0),
        np.nextafter(hi_sq, np.inf),
    )


def iv_abs(a):
    lo = np.maximum(0.0, np.maximum(a[0], -a[1]))
    hi = np.maximum(np.abs(a[0]), np.abs(a[1]))
    return (lo, hi)


def iv_intersect(a, b):
    return (np.maximum(a[0], b[0]), np.minimum(a[1], b[1]))


def iv_ratio_pos_parts(num, den_other):
    """
    Outward-rounded enclosure of num / (num + den_other) in [0, 1] when both
    num >= 0 and den_other >= 0 are guaranteed on all feasible points.
    Avoids numerator/denominator wrapping via 1 / (1 + den_other / num) where num_lo > 0.
    """
    n_lo = np.maximum(0.0, num[0])
    n_hi = np.maximum(0.0, num[1])
    d_lo = np.maximum(0.0, den_other[0])
    d_hi = np.maximum(0.0, den_other[1])

    # Direct ratio using total = num + den_other (safe when tot_lo > 0)
    tot = iv_add((n_lo, n_hi), (d_lo, d_hi))
    tot_pos = tot[0] > 0.0
    safe_tlo = np.where(tot_pos, tot[0], 1.0)
    safe_thi = np.where(tot_pos, tot[1], 1.0)
    r_lo = np.where(tot_pos, np.nextafter(n_lo / safe_thi, -np.inf), 0.0)
    r_hi = np.where(tot_pos, np.nextafter(n_hi / safe_tlo, np.inf), 1.0)

    # Monotone form: num / (num + den_other) is increasing in num and decreasing in den_other
    # Lower bound: n_lo / (n_lo + d_hi)  (valid whenever n_lo + d_hi > 0)
    s_lo_den = np.nextafter(n_lo + d_hi, np.inf)
    m_lo_ok = (n_lo > 0.0) & (s_lo_den > 0.0)
    m_lo = np.where(m_lo_ok, np.nextafter(n_lo / np.where(m_lo_ok, s_lo_den, 1.0), -np.inf), 0.0)

    # Upper bound: n_hi / (n_hi + d_lo)  (valid whenever n_hi + d_lo > 0)
    s_hi_den = np.nextafter(n_hi + d_lo, -np.inf)
    m_hi_ok = s_hi_den > 0.0
    m_hi = np.where(m_hi_ok, np.nextafter(n_hi / np.where(m_hi_ok, s_hi_den, 1.0), np.inf), 1.0)

    lo = np.clip(np.maximum(r_lo, m_lo), 0.0, 1.0)
    hi = np.clip(np.minimum(r_hi, m_hi), 0.0, 1.0)
    return (lo, hi)


# ---------------------------------------------------------------------------
# Vectorized B-space evaluator & branch-and-bound excluder
# ---------------------------------------------------------------------------

def verify_bspace_preconditions(rec):
    """
    Verify exact preconditions for B-space exclusion on a core record:
      - p0 == q, p1 == q, p2 == 0, |M_2| == q + 1, k_01 == 0
      - All 4 three-nonzero sign types present with multiplicity 1
      - Every 2-nonzero row touches column 2 with multiplicity 1
    Returns (q, two_nz_02_signs, two_nz_12_signs).
    """
    q = int(rec["q"])
    r = int(rec["r"])
    n = int(rec["n"])
    sig = [tuple(int(v) for v in row) for row in rec["sign_matrix"]]
    if len(sig) != n or n != 3 * q + r or r != 1:
        raise ValueError(f"core {rec['core_id']}: unexpected dimensions (3, {n}), q={q}, r={r}")

    cnt = Counter(sig)
    if cnt[(1, 0, 0)] != q or cnt[(0, 1, 0)] != q or cnt[(0, 0, 1)] != 0:
        raise ValueError(f"core {rec['core_id']}: pure counts mismatch {cnt}")
    if cnt[(1, 1, 0)] != 0 or cnt[(1, -1, 0)] != 0:
        raise ValueError(f"core {rec['core_id']}: unexpected 2-nz row on {{0, 1}}")
    for tau in T3_SIGNS:
        if cnt[tau] != 1:
            raise ValueError(f"core {rec['core_id']}: missing or duplicate 3-nz type {tau}")

    two_02 = []
    two_12 = []
    for s in (1, -1):
        if cnt[(1, 0, s)] == 1:
            two_02.append(s)
        elif cnt[(1, 0, s)] != 0:
            raise ValueError(f"core {rec['core_id']}: multiplicity > 1 on (1, 0, {s})")
        if cnt[(0, 1, s)] == 1:
            two_12.append(s)
        elif cnt[(0, 1, s)] != 0:
            raise ValueError(f"core {rec['core_id']}: multiplicity > 1 on (0, 1, {s})")

    m2_total = 4 + len(two_02) + len(two_12)
    if m2_total != q + 1 or (2 * q + m2_total) != n:
        raise ValueError(f"core {rec['core_id']}: |M_2|={m2_total} != q+1={q+1}")

    return q, tuple(two_02), tuple(two_12)


def eval_bspace_batch(B_lo, B_hi, q, two_02, two_12, lam_cut, b_sum_cap):
    """
    Evaluate a batch of 5D boxes in B-space:
      coords = [b00, b11, b01, b02, b12], with b22 = 1.
    Returns boolean mask `alive` (True iff box cannot be refuted).
    """
    L = B_lo.shape[0]
    b00 = (B_lo[:, 0], B_hi[:, 0])
    b11 = (B_lo[:, 1], B_hi[:, 1])
    b01 = (B_lo[:, 2], B_hi[:, 2])
    b02 = (B_lo[:, 3], B_hi[:, 3])
    b12 = (B_lo[:, 4], B_hi[:, 4])

    a01 = iv_abs(b01)
    a02 = iv_abs(b02)
    a12 = iv_abs(b12)
    bsum = iv_add(b00, b11)

    # 1. Exact strict diagonal dominance & global b00 + b11 < b_sum_cap
    alive = (
        (b00[1] > 0.0)
        & (b11[1] > 0.0)
        & (bsum[0] < b_sum_cap)
        & (iv_add(a01, a02)[0] < b00[1])
        & (iv_add(a01, a12)[0] < b11[1])
        & (iv_add(a02, a12)[0] < 1.0)
    )
    if not np.any(alive):
        return alive

    # Factor-canceled universal upper bounds for 2-nz entries:
    # a_s < 2*b00 / (1 - b00 - b11),  b_s < 2*b11 / (1 - b00 - b11) whenever b00_hi + b11_hi < 1
    rem_lo = np.nextafter(1.0 - bsum[1], -np.inf)
    has_rem = rem_lo > 0.0
    safe_rem = np.where(has_rem, rem_lo, 1.0)
    fc_a_hi = np.where(
        has_rem,
        np.minimum(1.0, np.nextafter(np.nextafter(2.0 * b00[1], np.inf) / safe_rem, np.inf)),
        1.0,
    )
    fc_b_hi = np.where(
        has_rem,
        np.minimum(1.0, np.nextafter(np.nextafter(2.0 * b11[1], np.inf) / safe_rem, np.inf)),
        1.0,
    )

    z = np.zeros(L)
    H00 = (np.full(L, float(q)), np.full(L, float(q)))
    H11 = (np.full(L, float(q)), np.full(L, float(q)))
    H22 = (z.copy(), z.copy())
    H01 = (z.copy(), z.copy())
    H02 = (z.copy(), z.copy())
    H12 = (z.copy(), z.copy())

    # 2. All 4 three-nonzero rows: tau = (1, s1, s2)
    for (_s0, s1, s2) in T3_SIGNS:
        s12 = s1 * s2
        A = iv_add(iv_add(b00, iv_scale(float(s1), b01)), iv_scale(float(s2), b02))
        B = iv_add(iv_add(b11, iv_scale(float(s1), b01)), iv_scale(float(s12), b12))
        C = iv_add_const(iv_add(iv_scale(float(s2), b02), iv_scale(float(s12), b12)), 1.0)

        # Strict interior positivity requires A > 0, B > 0, C > 0
        alive &= (A[1] > 0.0) & (B[1] > 0.0) & (C[1] > 0.0)

        A_pos = (np.maximum(0.0, A[0]), np.maximum(0.0, A[1]))
        B_pos = (np.maximum(0.0, B[0]), np.maximum(0.0, B[1]))
        C_pos = (np.maximum(0.0, C[0]), np.maximum(0.0, C[1]))

        a_iv = iv_ratio_pos_parts(A_pos, iv_add(B_pos, C_pos))
        b_iv = iv_ratio_pos_parts(B_pos, iv_add(A_pos, C_pos))
        c_iv = iv_ratio_pos_parts(C_pos, iv_add(A_pos, B_pos))

        # Exact simplex identity a + b + c = 1 tightening
        c_iv = iv_intersect(c_iv, iv_sub_from_one(iv_add(a_iv, b_iv)))
        a_iv = iv_intersect(a_iv, iv_sub_from_one(iv_add(b_iv, c_iv)))
        b_iv = iv_intersect(b_iv, iv_sub_from_one(iv_add(a_iv, c_iv)))
        alive &= (a_iv[0] <= a_iv[1]) & (b_iv[0] <= b_iv[1]) & (c_iv[0] <= c_iv[1])

        H00 = iv_add(H00, iv_sqr(a_iv))
        H11 = iv_add(H11, iv_sqr(b_iv))
        H22 = iv_add(H22, iv_sqr(c_iv))
        H01 = iv_add(H01, iv_scale(float(s1), iv_mul(a_iv, b_iv)))
        H02 = iv_add(H02, iv_scale(float(s2), iv_mul(a_iv, c_iv)))
        H12 = iv_add(H12, iv_scale(float(s12), iv_mul(b_iv, c_iv)))

    if not np.any(alive):
        return alive

    # Precompute shared cofactors of B
    P0 = iv_sub(iv_mul(b00, b11), iv_sqr(b01))  # C_22 = b00*b11 - b01^2 > 0
    alive &= P0[1] > 0.0

    # 3. Present 2-nonzero rows on {0, 2}: (1, 0, s)
    if two_02:
        P1 = iv_sub(b11, iv_sqr(b12))                                    # C_00 = b11 - b12^2
        Q0 = iv_sub(iv_mul(b02, b11), iv_mul(b01, b12))                  # -C_02 = b02*b11 - b01*b12
        for s in two_02:
            sQ = iv_scale(float(s), Q0)
            N0 = iv_add(P0, sQ)
            N2 = iv_add(P1, sQ)
            alive &= (N0[1] > 0.0) & (N2[1] > 0.0)

            a_iv = iv_ratio_pos_parts(N0, N2)
            a_iv = (a_iv[0], np.minimum(a_iv[1], fc_a_hi))
            c_iv = iv_intersect(iv_ratio_pos_parts(N2, N0), iv_sub_from_one(a_iv))
            a_iv = iv_intersect(a_iv, iv_sub_from_one(c_iv))
            alive &= (a_iv[0] <= a_iv[1]) & (c_iv[0] <= c_iv[1])

            H00 = iv_add(H00, iv_sqr(a_iv))
            H22 = iv_add(H22, iv_sqr(c_iv))
            H02 = iv_add(H02, iv_scale(float(s), iv_mul(a_iv, c_iv)))

    # 4. Present 2-nonzero rows on {1, 2}: (0, 1, s)
    if two_12:
        P2 = iv_sub(b00, iv_sqr(b02))                                    # C_11 = b00 - b02^2
        Q1 = iv_sub(iv_mul(b12, b00), iv_mul(b01, b02))                  # -C_12 = b12*b00 - b01*b02
        for s in two_12:
            sQ = iv_scale(float(s), Q1)
            M1 = iv_add(P0, sQ)
            M2 = iv_add(P2, sQ)
            alive &= (M1[1] > 0.0) & (M2[1] > 0.0)

            b_iv = iv_ratio_pos_parts(M1, M2)
            b_iv = (b_iv[0], np.minimum(b_iv[1], fc_b_hi))
            c_iv = iv_intersect(iv_ratio_pos_parts(M2, M1), iv_sub_from_one(b_iv))
            b_iv = iv_intersect(b_iv, iv_sub_from_one(c_iv))
            alive &= (b_iv[0] <= b_iv[1]) & (c_iv[0] <= c_iv[1])

            H11 = iv_add(H11, iv_sqr(b_iv))
            H22 = iv_add(H22, iv_sqr(c_iv))
            H12 = iv_add(H12, iv_scale(float(s), iv_mul(b_iv, c_iv)))

    # 5. Exact Gram constraints: H01 = H02 = H12 = 0 and H00 = H11 = H22 >= lam_cut
    lam_lo = np.maximum(np.maximum(H00[0], H11[0]), np.maximum(H22[0], lam_cut))
    lam_hi = np.minimum(np.minimum(H00[1], H11[1]), H22[1])
    alive &= (
        (lam_lo <= lam_hi)
        & (H01[0] <= 0.0) & (H01[1] >= 0.0)
        & (H02[0] <= 0.0) & (H02[1] >= 0.0)
        & (H12[0] <= 0.0) & (H12[1] >= 0.0)
    )
    return alive


def exclude_core_bspace_iv(rec, min_w=1e-5, timeout=60.0, batch_cap=8192):
    """
    Outward-rounded IEEE-754 branch-and-bound exclusion in normalized B-space
    for a surviving all-4-3nz irreducible core.
    """
    t0 = time.perf_counter()
    q, two_02, two_12 = verify_bspace_preconditions(rec)
    lam_cut = float(rec["lam_cut_float64"])

    # Exact outward-rounded global upper bound on b00 + b11:
    # delta_lo = nextafter(lam_cut - q, -inf) <= lambda - q
    # b00 + b11 < (1 - delta_lo) / (1 + delta_lo)
    delta_lo = float(np.nextafter(lam_cut - float(q), -np.inf))
    assert delta_lo > 0.0, f"Non-positive delta_lo={delta_lo}"
    num_hi = float(np.nextafter(1.0 - delta_lo, np.inf))
    den_lo = float(np.nextafter(1.0 + delta_lo, -np.inf))
    b_sum_cap = float(np.nextafter(num_hi / den_lo, np.inf))
    assert b_sum_cap < 1.0, f"Unexpected b_sum_cap={b_sum_cap}"
    half_cap = float(np.nextafter(0.5 * b_sum_cap, np.inf))

    # Root 5D box [b00, b11, b01, b02, b12]
    lo0 = np.array([[0.0, 0.0, -half_cap, -b_sum_cap, -b_sum_cap]], dtype=np.float64)
    hi0 = np.array([[b_sum_cap, b_sum_cap, half_cap, b_sum_cap, b_sum_cap]], dtype=np.float64)

    stack = [(lo0, hi0)]
    evals = 0
    leaves = 0
    max_depth_w = b_sum_cap

    while stack:
        if (time.perf_counter() - t0) > timeout:
            return {
                "status": "TIMEOUT",
                "evals": evals,
                "leaves": leaves,
                "b_sum_cap": b_sum_cap,
                "min_width_reached": max_depth_w,
                "wall_s": round(time.perf_counter() - t0, 4),
            }

        B_lo, B_hi = stack.pop()
        evals += len(B_lo)
        alive = eval_bspace_batch(B_lo, B_hi, q, two_02, two_12, lam_cut, b_sum_cap)
        idx = np.nonzero(alive)[0]
        if len(idx) == 0:
            continue

        S_lo, S_hi = B_lo[idx], B_hi[idx]
        widths = np.max(S_hi - S_lo, axis=1)
        wmin = float(np.min(widths))
        if wmin < max_depth_w:
            max_depth_w = wmin

        is_leaf = widths <= min_w
        if np.any(is_leaf):
            leaves += int(np.sum(is_leaf))
            if leaves >= 5000:
                return {
                    "status": "LEAF_LIMIT",
                    "evals": evals,
                    "leaves": leaves,
                    "b_sum_cap": b_sum_cap,
                    "min_width_reached": max_depth_w,
                    "wall_s": round(time.perf_counter() - t0, 4),
                }

        cont = np.nonzero(~is_leaf)[0]
        if len(cont) == 0:
            continue
        C_lo, C_hi = S_lo[cont], S_hi[cont]

        # Split each alive box along its widest coordinate
        ar = np.arange(len(cont))
        sd = np.argmax(C_hi - C_lo, axis=1)
        mids = 0.5 * (C_lo[ar, sd] + C_hi[ar, sd])
        L_lo, L_hi = C_lo.copy(), C_hi.copy()
        R_lo, R_hi = C_lo.copy(), C_hi.copy()
        L_hi[ar, sd] = mids
        R_lo[ar, sd] = mids

        N_lo = np.vstack([L_lo, R_lo])
        N_hi = np.vstack([L_hi, R_hi])
        for start in range(0, len(N_lo), batch_cap):
            stack.append((N_lo[start : start + batch_cap], N_hi[start : start + batch_cap]))

    status = "PROVEN_EXCLUDED" if leaves == 0 else "LEAVES_FOUND"
    return {
        "status": status,
        "evals": evals,
        "leaves": leaves,
        "b_sum_cap": b_sum_cap,
        "min_width_reached": max_depth_w,
        "wall_s": round(time.perf_counter() - t0, 4),
    }


# ---------------------------------------------------------------------------
# Independent manifest & cutoff audit
# ---------------------------------------------------------------------------

def audit_manifest_and_cutoffs(data):
    """Independently verify manifest counts, SHA-256 hashes, and exact lam_cut < q + c_r."""
    cores = data["cores"]
    if len(cores) != 126:
        raise ValueError(f"Expected 126 cores, found {len(cores)}")

    counts = Counter()
    seen_hashes = set()
    for rec in cores:
        q, r, n = int(rec["q"]), int(rec["r"]), int(rec["n"])
        if n != 3 * q + r or r not in (1, 2):
            raise ValueError(f"Invalid (q, r, n) on core {rec['core_id']}")
        counts[(q, r)] += 1

        # Recompute SHA-256 of sign_matrix
        h = hashlib.sha256(
            json.dumps(rec["sign_matrix"], separators=(",", ":")).encode("utf-8")
        ).hexdigest()
        if h != rec["sha256"]:
            raise ValueError(f"SHA-256 mismatch on core {rec['core_id']}")
        if h in seen_hashes:
            raise ValueError(f"Duplicate sign_matrix hash on core {rec['core_id']}")
        seen_hashes.add(h)

        # Exact Fraction verification that lam_cut < q + c_r
        k_fr = Fraction(float(rec["lam_cut_float64"]))
        if r == 1:
            b, c = q + 15, q * q + 30 * q + 1
        else:
            b, c = q + 10, q * q + 20 * q + 4
        if not (k_fr < b and (k_fr * k_fr - 2 * b * k_fr + c) > 0):
            raise ValueError(
                f"Cutoff lam_cut={rec['lam_cut_float64']} is NOT strictly below q+c_r on core {rec['core_id']}"
            )

    for key, exp in EXPECTED_COUNTS.items():
        if counts[key] != exp:
            raise ValueError(f"Count mismatch for (q, r)={key}: got {counts[key]}, expected {exp}")


def main():
    parser = argparse.ArgumentParser(
        description="Close the remaining 4 Pass-1 survivors in normalized B-space and build cert_m3_126_cores.json."
    )
    parser.add_argument(
        "--in", dest="infile", default="cert_m3_126_pass1.json",
        help="Input Pass-1 certificate JSON (default: cert_m3_126_pass1.json).",
    )
    parser.add_argument(
        "--out", dest="outfile", default="cert_m3_126_cores.json",
        help="Output final audited 126-core certificate JSON (default: cert_m3_126_cores.json).",
    )
    parser.add_argument(
        "--min-w", type=float, default=1e-5,
        help="Leaf width floor in B-space (default: 1e-5).",
    )
    parser.add_argument(
        "--timeout", type=float, default=120.0,
        help="Per-core timeout in seconds for Pass 2 (default: 120.0).",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    data = json.loads(Path(args.infile).read_text(encoding="utf-8"))
    audit_manifest_and_cutoffs(data)
    print(f"[close_126_cores] Audited Pass-1 manifest: 126/126 hashes & exact cutoffs OK.", flush=True)

    cores = data["cores"]
    pass1_ok = 0
    pass2_ok = 0
    unresolved = []

    for rec in cores:
        if rec["pass1_path_a"]["status"] == "PROVEN_EXCLUDED":
            rec["final_verdict"] = "PROVEN_EXCLUDED"
            rec["final_method"] = "pass1_path_a_v51_gamma_space"
            pass1_ok += 1
        else:
            cid = rec["core_id"]
            print(
                f"[close_126_cores] Running Pass 2 (B-space outward-rounded IV) on "
                f"core={cid} (3,{rec['n']})...",
                flush=True,
            )
            p2 = exclude_core_bspace_iv(rec, min_w=args.min_w, timeout=args.timeout)
            rec["pass2_bspace_iv"] = p2
            print(
                f"[close_126_cores]   core={cid:3d} (3,{rec['n']:2d}) -> {p2['status']} "
                f"(evals={p2['evals']}, leaves={p2['leaves']}, b_sum_cap={p2['b_sum_cap']:.6f}, "
                f"wall={p2['wall_s']:.2f}s)",
                flush=True,
            )
            if p2["status"] == "PROVEN_EXCLUDED":
                rec["final_verdict"] = "PROVEN_EXCLUDED"
                rec["final_method"] = "pass2_bspace_iv_normalized"
                pass2_ok += 1
            else:
                rec["final_verdict"] = f"UNRESOLVED_{p2['status']}"
                rec["final_method"] = "pass2_bspace_iv_normalized"
                unresolved.append(cid)

    total_ok = pass1_ok + pass2_ok
    final_status = "EXACT_126_CORES_PROVEN" if (total_ok == 126 and not unresolved) else "INCOMPLETE"
    wall_p2 = round(time.perf_counter() - t0, 4)

    print("\n--- Final 126-Core Closure Summary ---")
    for (q, r) in sorted(EXPECTED_COUNTS):
        n = 3 * q + r
        sub = [rec for rec in cores if rec["n"] == n]
        sub_p1 = sum(1 for rec in sub if rec["final_method"] == "pass1_path_a_v51_gamma_space")
        sub_p2 = sum(1 for rec in sub if rec["final_method"] == "pass2_bspace_iv_normalized" and rec["final_verdict"] == "PROVEN_EXCLUDED")
        sub_ok = sum(1 for rec in sub if rec["final_verdict"] == "PROVEN_EXCLUDED")
        print(f"  (3, {n:2d}) | total={len(sub):2d} | pass1={sub_p1:2d} | pass2_B={sub_p2:2d} | proven={sub_ok:2d}/{len(sub):2d}")
    print(
        f"STATUS: {final_status} | proven={total_ok}/126 (pass1={pass1_ok}, pass2_B={pass2_ok}, "
        f"unresolved={len(unresolved)}) | pass2_wall={wall_p2:.2f}s\n",
        flush=True,
    )

    out = {
        "certificate_name": "E_126_m3_all_n_closure",
        "status": final_status,
        "total_cores": 126,
        "proven_excluded": total_ok,
        "pass1_gamma_space_excluded": pass1_ok,
        "pass2_bspace_excluded": pass2_ok,
        "unresolved_core_ids": unresolved,
        "pass1_wall_seconds": data.get("wall_seconds"),
        "pass2_wall_seconds": wall_p2,
        "expected_counts": data.get("expected_counts"),
        "cores": cores,
    }
    Path(args.outfile).write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"[close_126_cores] Wrote {args.outfile}", flush=True)
    if final_status != "EXACT_126_CORES_PROVEN":
        sys.exit(2)


if __name__ == "__main__":
    main()