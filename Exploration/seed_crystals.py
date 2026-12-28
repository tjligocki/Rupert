#!/usr/bin/env python3
"""
seed_crystals.py — Universal deterministic crystal seeder & full unreduced
100-dps certifier for the Generalized Prince Rupert Problem (any m <= n).

Constructs exact 60-dps Stiefel matrices U in V_m(R^n) across nine universal
analytic families plus block-diagonal direct-sum lifts from existing Local/
and Global/ workspaces:

  1. Pure(m | n)                 : r = 0, q >= 1 (exact lambda = q)
  2. HubStar(m, r = m - 1)       : m >= 2, q >= 1 (universal K_{1, m-1} quadratic)
  3. InvHubStar(m, r = 1)        : m >= 2, q >= 2m - 3 (delayed K_{1, m-1} quadratic)
  4. Spider(2k + 1, r = k)       : k >= 1, q >= 3 (universal k-Leg Spider S(2,...,2))
  5. InvSpider(2k + 1, r = k + 1): k >= 1, q >= 2k - 1 (inverted k-Leg Spider)
  6. DoubleHub(2k + 1, r = 2)    : k >= 2, q >= 2k - 1 (symmetric Double-Hub)
  7. InvDoubleHub(2k + 1, r=2k-1): k >= 2, q >= 3 (inverted Double-Hub)
  8. Odd2m2(m, r = m - 2)        : odd m >= 5, q >= 1 (exact rational at m = s^2+s+1)
  9. BalancedStaircase(m, r = 1) : m >= 3, m - 1 <= q <= 2m - 4 (equipartition law)
 10. DirectSum(m0, n0)^d         : gcd(m, n) = d > 1, lifting any certified workspace
                                   or analytic seed at (m0, n0) = (m/d, n/d)

Every constructed seed is independently verified for U^T U = I_m and ||u_i||_1 = M
at 60 decimal digits before being piped through the FULL UNREDUCED pipeline:

    build_ideal.py -> certify.py --dps 100   (symmetry_reduced = false)

Strict epistemic safeguards:
  - Prepends the seeded construction as candidate_id = 0 in find_MMM_NNN.json
    with hit_count = 0 and seeded_analytic = True, preserving any existing
    blind-search clusters untouched as cand#1, cand#2, ...
  - Never overwrites an existing strictly higher workspace unless --force.
  - Backs up any replaced workspace files into backup_pre_seed/ before writing.
  - Compares every certified result against ResultsCombinedOrig.txt (if present)
    and reports reduced-cone dimensions and wall times.

Usage (in tcsh or bash):
  chmod +x seed_crystals.py
  python3 -m py_compile seed_crystals.py

  # 1. Certify & install all 7 new coprime records at m = 9, 11 (dry-run optional):
  ./seed_crystals.py --preset new-records --workers 4

  # 2. Benchmark reduced-space certify.py at m = 13..25, n <= 50 (dry-run by default):
  ./seed_crystals.py --preset stress-test --workers 4 --dry-run

  # 3. Certify specific M_N pairs or sweep a whole (m, n) range:
  ./seed_crystals.py 9_31 13_24 15_39 25_49 --workers 4 --dry-run
  ./seed_crystals.py --m-range 8 25 --n-max 50 --only-beats-hist --workers 6
"""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from decimal import Decimal, InvalidOperation, getcontext
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import threading
import time

import mpmath as mp

getcontext().prec = 120

# mpmath.mp.dps is process-global, not thread-local; serialize fast (<50ms)
# construction calls across worker threads while subprocesses run in parallel.
_MP_BUILDER_LOCK = threading.Lock()


# ---------------------------------------------------------------------------
# Curated target presets
# ---------------------------------------------------------------------------

PRESETS = {
    "new-records": [
        # All 7 brand-new coprime records uncovered by audit_m1_to_m25_n50.txt
        (9, 31),   # Spider(9, r=4)       exact quadratic Delta = 140 - 24*sqrt(34)
        (9, 40),   # Spider(9, r=4)       exact quadratic
        (9, 49),   # Spider(9, r=4)       exact quadratic (also fixes [I3] dip)
        (9, 34),   # InvDoubleHub(9, r=7) 16-bridge quartic
        (9, 43),   # InvDoubleHub(9, r=7) 16-bridge quartic
        (11, 38),  # Spider(11, r=5)      20-bridge quartic
        (11, 42),  # InvDoubleHub(11,r=9) 20-bridge quartic
    ],
    "stress-test": [
        # Spanning m = 13..25 across exact rationals, direct sums, and 48-bridge HubStars
        (13, 24),  # Odd2m2(13, r=11)     exact rational lambda = 162/121
        (15, 39),  # DirectSum(5, 13)^3   largest [I4] historical shortfall (+6.13e-3)
        (18, 35),  # HubStar(18, r=17)    exact rational lambda = 49/32
        (21, 40),  # Odd2m2(21, r=19)     exact rational lambda = 242/169
        (25, 49),  # HubStar(25, r=24)    48-bridge HubStar (1225 matrix entries)
        (25, 50),  # Pure(25 | 50)        baseline (1250 matrix entries)
    ],
}


# ---------------------------------------------------------------------------
# Shared mpmath verification & root-finding helpers
# ---------------------------------------------------------------------------

def _verify_stiefel_and_l1_mp(U_mp, M_mp, m):
    """Verify U^T U = I_m and ||u_i||_1 = M at current mpmath working precision."""
    n = len(U_mp)
    max_ortho = mp.mpf(0)
    for p in range(m):
        for q_col in range(p, m):
            dot = mp.fsum(U_mp[i][p] * U_mp[i][q_col] for i in range(n))
            target = mp.mpf(1) if p == q_col else mp.mpf(0)
            err = abs(dot - target)
            if err > max_ortho:
                max_ortho = err

    max_l1 = mp.mpf(0)
    for i in range(n):
        l1 = mp.fsum(abs(U_mp[i][j]) for j in range(m))
        err = abs(l1 - M_mp)
        if err > max_l1:
            max_l1 = err
    return max_ortho, max_l1


def _finalize_from_uhat_mp(u_hat, m, n, lam, seed_label, extra_meta=None):
    """
    Scale normalized rows u_hat (||u_hat_i||_1 = 1, u_hat^T u_hat = lam * I_m)
    by M = 1/sqrt(lam), independently verify Stiefel & L1 residuals at full
    mpmath precision, and return a standardized seed dict.
    """
    if len(u_hat) != n:
        raise RuntimeError(f"{seed_label}: expected {n} rows, constructed {len(u_hat)}.")
    M = mp.mpf(1) / mp.sqrt(lam)
    U_mp = [[val * M for val in row] for row in u_hat]
    ortho_res, l1_res = _verify_stiefel_and_l1_mp(U_mp, M, m)
    tol_check = mp.mpf(10) ** (-(mp.mp.dps - 15))
    if ortho_res > tol_check or l1_res > tol_check:
        raise RuntimeError(
            f"{seed_label} at ({m},{n}) failed 60-dps feasibility check: "
            f"ortho={mp.nstr(ortho_res, 6)}, l1={mp.nstr(l1_res, 6)}"
        )

    U_float = [[float(val) for val in row] for row in U_mp]
    q = n // m
    meta = {
        "seed_label": seed_label,
        "lam_mp_str": mp.nstr(lam, 50),
        "M_mp_str": mp.nstr(M, 50),
        "delta_mp_str": mp.nstr(lam - mp.mpf(q), 50),
        "lam_float": float(lam),
        "M_float": float(M),
        "ortho_res_mp": mp.nstr(ortho_res, 6),
        "l1_res_mp": mp.nstr(l1_res, 6),
    }
    if extra_meta:
        meta.update(extra_meta)
    return {"U_float": U_float, "U_mp": U_mp, "lam_mp": lam, "M_mp": M, "meta": meta}


def _solve_monotone_root_mp(fn, dfn, lo, hi):
    """
    Safeguarded Newton-bisection for a unique root of smooth fn(x) = 0 on
    [lo, hi] with fn(lo) < 0 < fn(hi) at current mpmath precision.
    """
    tol = mp.mpf(10) ** (-(mp.mp.dps - 8))
    x = mp.mpf("0.5") * (lo + hi)
    for _ in range(120):
        fx = fn(x)
        if abs(fx) <= tol or (hi - lo) <= tol:
            break
        if fx < 0:
            lo = x
        else:
            hi = x
        dfx = dfn(x)
        if dfx != 0:
            cand = x - fx / dfx
            if lo < cand < hi:
                x = cand
                continue
        x = mp.mpf("0.5") * (lo + hi)
    return x


# ---------------------------------------------------------------------------
# Universal analytic crystal constructors (all verified at 60 dps)
# ---------------------------------------------------------------------------

def build_pure(m, n, work_dps=60):
    """Family 1: Pure axis-aligned matrix for m | n (r = 0, lambda = q)."""
    q, r = divmod(n, m)
    if r != 0 or q < 1:
        return None
    with mp.workdps(work_dps):
        u_hat = []
        for col in range(m):
            for _ in range(q):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)
        return _finalize_from_uhat_mp(u_hat, m, n, mp.mpf(q), f"Pure({m}|{n})")


def build_hub_star(m, n, work_dps=60):
    """
    Family 2: Universal Immediate Hub-Star K_{1, m-1} (m >= 2, r = m - 1, q >= 1).
    Pure counts (q, q-1, ..., q-1) + 2(m-1) bridges (a, +- (1-a) e_j).
    """
    q, r = divmod(n, m)
    if m < 2 or r != m - 1 or q < 1:
        return None
    with mp.workdps(work_dps):
        if m == 2:
            a = mp.mpf(1) / 4
        else:
            a = (mp.sqrt(2 * m) - 2) / (2 * (m - 2))
        b = mp.mpf(1) - a
        delta = 2 * (m - 1) * a * a
        lam = mp.mpf(q) + delta

        u_hat = []
        pure_counts = [q] + [q - 1] * (m - 1)
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        for j in range(1, m):
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = a
                row[j] = sgn * b
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"HubStar({m},r={r})")


def build_inv_hub_star(m, n, work_dps=60):
    """
    Family 3: Universal Delayed Inverted Hub-Star K_{1, m-1} (m >= 2, r = 1, q >= 2m - 3).
    Pure counts (q, ..., q, q - (2m - 3)) + 2(m - 1) bridges (a e_j, +-(1 - a)).
    """
    q, r = divmod(n, m)
    if m < 2 or r != 1 or q < 2 * m - 3:
        return None
    with mp.workdps(work_dps):
        if m == 2:
            a = mp.mpf(1) / 4
        else:
            a = (2 * (m - 1) - mp.sqrt(4 * m * m - 10 * m + 8)) / (2 * (m - 2))
        b = mp.mpf(1) - a
        delta = 2 * a * a
        lam = mp.mpf(q) + delta

        u_hat = []
        pure_counts = [q] * (m - 1) + [q - (2 * m - 3)]
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        hub = m - 1
        for j in range(m - 1):
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[j] = a
                row[hub] = sgn * b
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"InvHubStar({m},r=1)")


def build_spider(m, n, work_dps=60):
    """
    Family 4: Universal k-Leg Spider S(2,...,2) (m = 2k + 1, r = k, q >= 3).
    Center col 0 (p = q), knees 1..k (p = q - 3), leaves k+1..2k (p = q).
    """
    if m < 3 or (m % 2 != 1):
        return None
    k = (m - 1) // 2
    q, r = divmod(n, m)
    if r != k or q < 3:
        return None
    with mp.workdps(work_dps):
        sk = mp.sqrt(k)
        a = mp.mpf(1) + sk - mp.sqrt(mp.mpf(k) + mp.mpf("0.5") + 2 * sk)
        c = a * sk
        one_m_a = mp.mpf(1) - a
        one_m_c = mp.mpf(1) - c
        delta = 2 * k * a * a
        lam = mp.mpf(q) + delta

        u_hat = []
        pure_counts = [q] + [q - 3] * k + [q] * k
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        for j in range(1, k + 1):
            leaf = k + j
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = a
                row[j] = sgn * one_m_a
                u_hat.append(row)
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[j] = sgn * one_m_c
                row[leaf] = c
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"Spider({m},r={r})")


def build_inv_spider(m, n, work_dps=60):
    """
    Family 5: Universal Inverted k-Leg Spider (m = 2k + 1, r = k + 1, q >= 2k - 1).
    Center col 0 (p = q - (2k - 1)), knees 1..k (p = q), leaves k+1..2k (p = q - 1).
    """
    if m < 3 or (m % 2 != 1):
        return None
    k = (m - 1) // 2
    q, r = divmod(n, m)
    if r != k + 1 or q < 2 * k - 1:
        return None
    with mp.workdps(work_dps):
        two_k = mp.mpf(2 * k)
        c_off = mp.mpf(2 * k - 1)
        c_lin = mp.mpf(7 * k - 1)

        def fn(d):
            return (
                2 * mp.sqrt(two_k * (c_off + d))
                + two_k * mp.sqrt(2 * (1 + d))
                - c_lin
                - d
            )

        def dfn(d):
            return (
                two_k / mp.sqrt(two_k * (c_off + d))
                + two_k / mp.sqrt(2 * (1 + d))
                - 1
            )

        delta = _solve_monotone_root_mp(fn, dfn, mp.mpf(0), mp.mpf(1))
        one_m_a = mp.sqrt((c_off + delta) / two_k)
        one_m_c = mp.sqrt((1 + delta) / 2)
        a = mp.mpf(1) - one_m_a
        c = mp.mpf(1) - one_m_c
        lam = mp.mpf(q) + delta

        u_hat = []
        pure_counts = [q - (2 * k - 1)] + [q] * k + [q - 1] * k
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        for j in range(1, k + 1):
            leaf = k + j
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = sgn * one_m_a
                row[j] = a
                u_hat.append(row)
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[j] = c
                row[leaf] = sgn * one_m_c
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"InvSpider({m},r={r})")


def build_double_hub(m, n, work_dps=60):
    """
    Family 6: Universal Symmetric Double-Hub (m = 2k + 1, k >= 2, r = 2, q >= 2k - 1).
    Center col 0 (p = q), hubs 1, 2 (p = q - (2k - 1)), 2(k-1) leaves (p = q).
    """
    if m < 5 or (m % 2 != 1):
        return None
    k = (m - 1) // 2
    q, r = divmod(n, m)
    if r != 2 or q < 2 * k - 1:
        return None
    with mp.workdps(work_dps):
        B = 2 * ((k - 1) * mp.sqrt(2) + 1)
        C = mp.mpf(2 * k - 3) / 2
        sD = (B - mp.sqrt(B * B - 4 * C)) / (2 * C)
        delta = sD * sD
        a = sD / mp.sqrt(2)
        c = sD / 2
        one_m_a = mp.mpf(1) - a
        one_m_c = mp.mpf(1) - c
        lam = mp.mpf(q) + delta

        u_hat = []
        pure_counts = [q, q - (2 * k - 1), q - (2 * k - 1)] + [q] * (2 * (k - 1))
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        # Center col 0 <-> hubs 1 and 2
        for hub in (1, 2):
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = c
                row[hub] = sgn * one_m_c
                u_hat.append(row)

        # (k - 1) leaves on hub 1, (k - 1) leaves on hub 2
        for idx in range(k - 1):
            leaf1 = 3 + idx
            leaf2 = 3 + (k - 1) + idx
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[leaf1] = a
                row[1] = sgn * one_m_a
                u_hat.append(row)
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[leaf2] = a
                row[2] = sgn * one_m_a
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"DoubleHub({m},r=2)")


def build_inv_double_hub(m, n, work_dps=60):
    """
    Family 7: Universal Inverted Double-Hub (m = 2k + 1, k >= 2, r = 2k - 1 = m - 2, q >= 3).
    Center col 0 (p = q - 3), hubs 1, 2 (p = q), 2(k-1) leaves (p = q - 1).
    """
    if m < 5 or (m % 2 != 1):
        return None
    k = (m - 1) // 2
    q, r = divmod(n, m)
    if r != m - 2 or q < 3:
        return None
    with mp.workdps(work_dps):
        c_k1 = mp.mpf(4 * (k - 1))
        c_0 = mp.mpf(6 * k + 1)
        c_d = mp.mpf(2 * k - 3)

        def fn(d):
            return c_k1 * mp.sqrt(2 * (1 + d)) + 4 * mp.sqrt(3 + d) - c_0 - c_d * d

        def dfn(d):
            return c_k1 / mp.sqrt(2 * (1 + d)) + 2 / mp.sqrt(3 + d) - c_d

        delta = _solve_monotone_root_mp(fn, dfn, mp.mpf(0), mp.mpf(1))
        one_m_c = mp.sqrt(3 + delta) / 2
        one_m_a = mp.sqrt((1 + delta) / 2)
        a = mp.mpf(1) - one_m_a
        c = mp.mpf(1) - one_m_c
        lam = mp.mpf(q) + delta

        u_hat = []
        pure_counts = [q - 3, q, q] + [q - 1] * (2 * (k - 1))
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        # Center col 0 <-> hubs 1, 2
        for hub in (1, 2):
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = sgn * one_m_c
                row[hub] = c
                u_hat.append(row)

        # (k - 1) leaves on hub 1, (k - 1) leaves on hub 2
        for idx in range(k - 1):
            leaf1 = 3 + idx
            leaf2 = 3 + (k - 1) + idx
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[1] = a
                row[leaf1] = sgn * one_m_a
                u_hat.append(row)
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[2] = a
                row[leaf2] = sgn * one_m_a
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"InvDoubleHub({m},r={r})")


def build_odd_2m_minus_2(m, n, work_dps=60):
    """
    Family 8: Universal Odd-(m, 2m - 2) quadratic/rational family
    (odd m >= 5, r = m - 2, q >= 1). Turns exact rational whenever m = s^2 + s + 1.
    """
    if m < 5 or (m % 2 != 1):
        return None
    q, r = divmod(n, m)
    if r != m - 2 or q < 1:
        return None
    with mp.workdps(work_dps):
        s_rad = mp.sqrt(4 * m - 3)
        a = mp.mpf(2) / (s_rad + 4)
        one_m_a = mp.mpf(1) - a
        delta = 2 * one_m_a * one_m_a - 1
        lam = mp.mpf(q) + delta

        u_hat = []
        # Pure counts: cols 0, 1 have q; cols 2..m-1 have q - 1
        pure_counts = [q, q] + [q - 1] * (m - 2)
        for col, cnt in enumerate(pure_counts):
            for _ in range(cnt):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        k0 = (m - 3) // 2
        k1 = (m - 5) // 2
        # k0 leaf pairs on col 0: cols 2 .. 2 + k0 - 1
        for j in range(2, 2 + k0):
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = a
                row[j] = sgn * one_m_a
                u_hat.append(row)
        # k1 leaf pairs on col 1: cols 2 + k0 .. m - 3
        for j in range(2 + k0, 2 + k0 + k1):
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                row[1] = a
                row[j] = sgn * one_m_a
                u_hat.append(row)

        # 4 three-nonzero rows on (0, 1, m - 2) and (0, 1, m - 1):
        # paired +- on last col cancels (0, m-2), (1, m-2), (0, m-1), (1, m-1),
        # and opposite col-1 signs between the two pairs cancel (0, 1).
        a4 = a / 4
        a34 = 3 * a / 4
        for col_last, sgn1 in ((m - 2, 1), (m - 1, -1)):
            for sgn_last in (1, -1):
                row = [mp.mpf(0)] * m
                row[0] = a4
                row[1] = sgn1 * a34
                row[col_last] = sgn_last * one_m_a
                u_hat.append(row)

        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"Odd2m2({m},r={r})")


def _solve_staircase_step_u(delta, V):
    """Solve g(u) = u*(1 - u)*V - y*(1 - y) = 0, y = sqrt(delta - u^2*V)."""
    u_max = mp.sqrt(delta / V)
    lo = mp.mpf(0)
    hi = u_max
    u = mp.mpf("0.5") * u_max
    tol = mp.mpf(10) ** (-(mp.mp.dps - 8))

    for _ in range(120):
        rem = delta - (u * u) * V
        if rem <= 0:
            u = mp.mpf("0.5") * (lo + hi)
            rem = delta - (u * u) * V
        y = mp.sqrt(rem)
        g = u * (1 - u) * V - y * (1 - y)
        if abs(g) <= tol:
            break
        if g < 0:
            lo = u
        else:
            hi = u
        if (hi - lo) <= tol * max(mp.mpf(1), u_max):
            u = mp.mpf("0.5") * (lo + hi)
            break
        dg = V * (1 - 2 * u + u * (1 - 2 * y) / y)
        if dg > 0:
            u_new = u - g / dg
            u = u_new if (lo < u_new < hi) else (mp.mpf("0.5") * (lo + hi))
        else:
            u = mp.mpf("0.5") * (lo + hi)

    y = mp.sqrt(max(mp.mpf(0), delta - (u * u) * V))
    x = mp.mpf(1) - y
    rho = u / (mp.mpf(1) - u)
    T_next = x * x + (mp.mpf(1) - u) ** 2 * V
    return u, y, x, rho, T_next


def _eval_staircase_block(s, delta):
    """Evaluate one size-s spoke-staircase block at given Delta > 0."""
    x_list = [None] * s
    y_list = [None] * s
    u_list = [None] * s
    rho_list = [None] * s

    y_last = mp.sqrt(delta / 2)
    x_last = mp.mpf(1) - y_last
    T_cur = 2 * x_last * x_last
    x_list[s - 1] = x_last
    y_list[s - 1] = y_last
    u_list[s - 1] = mp.mpf(0)
    rho_list[s - 1] = mp.mpf(0)

    for r in range(s - 2, -1, -1):
        u_r, y_r, x_r, rho_r, T_cur = _solve_staircase_step_u(delta, T_cur)
        u_list[r] = u_r
        y_list[r] = y_r
        x_list[r] = x_r
        rho_list[r] = rho_r

    return T_cur, {"x": x_list, "y": y_list, "u": u_list, "rho": rho_list}


def build_balanced_staircase(m, n, work_dps=60):
    """
    Family 9: Universal Balanced Staircase-Partition Law for r = 1
    (m >= 3, m - 1 <= q <= 2m - 4).
    Partitions the m - 1 spokes evenly into k = q - m + 2 disjoint staircase blocks.
    """
    q, r = divmod(n, m)
    if m < 3 or r != 1 or not (m - 1 <= q <= 2 * m - 4):
        return None
    k = q - m + 2
    base_s, rem_s = divmod(m - 1, k)
    partition = tuple([base_s + 1] * rem_s + [base_s] * (k - rem_s))
    hub = m - 1

    with mp.workdps(work_dps):
        def phi(delta_val):
            tot = mp.mpf(0)
            for s in partition:
                t0, _ = _eval_staircase_block(s, delta_val)
                tot += t0
            return tot - (mp.mpf(q) + delta_val)

        lo = mp.mpf("1e-12")
        f_lo = phi(lo)
        if f_lo <= 0:
            return None

        def _M_cost(s):
            return mp.sqrt(2) + mp.fsum(
                2 * mp.sqrt(mp.mpf(j) / mp.mpf(j + 1)) for j in range(2, s + 1)
            )
        m_sum = mp.fsum(_M_cost(s) for s in partition)
        d_est = mp.mpf(1) / (4 * m_sum * m_sum)

        hi = min(mp.mpf("0.20"), 2 * d_est)
        f_hi = phi(hi)
        while f_hi > 0 and hi < mp.mpf("0.25"):
            lo, f_lo = hi, f_hi
            hi = min(mp.mpf("0.25"), 2 * hi)
            f_hi = phi(hi)
        if f_hi > 0:
            return None

        tol = mp.mpf(10) ** (-(work_dps - 10))
        d_sol = mp.mpf("0.5") * (lo + hi)
        for it in range(160):
            if (it % 3 != 2) and (f_lo != f_hi):
                cand = (lo * f_hi - hi * f_lo) / (f_hi - f_lo)
                margin = mp.mpf("0.05") * (hi - lo)
                d_sol = cand if ((lo + margin) < cand < (hi - margin)) else (mp.mpf("0.5") * (lo + hi))
            else:
                d_sol = mp.mpf("0.5") * (lo + hi)
            f_mid = phi(d_sol)
            if abs(f_mid) <= tol or (hi - lo) <= tol:
                break
            if f_mid > 0:
                lo, f_lo = d_sol, f_mid
            else:
                hi, f_hi = d_sol, f_mid

        delta = d_sol
        lam = mp.mpf(q) + delta

        u_hat = []
        for col in range(m - 1):
            for _ in range(q):
                row = [mp.mpf(0)] * m
                row[col] = mp.mpf(1)
                u_hat.append(row)

        col_cursor = 0
        for s in partition:
            _t0, bp = _eval_staircase_block(s, delta)
            cols = list(range(col_cursor, col_cursor + s))
            col_cursor += s

            S = [mp.mpf(1)] * s
            alpha = [mp.mpf(0)] * s
            for j in range(s - 1):
                alpha[j] = S[j] * bp["rho"][j]
                S[j + 1] = S[j] + alpha[j]

            for j in range(s - 1):
                h_j = bp["x"][j] / S[j]
                row = [mp.mpf(0)] * m
                for prev in range(j):
                    row[cols[prev]] = -alpha[prev] * h_j
                row[cols[j]] = bp["y"][j]
                row[hub] = h_j
                u_hat.append(row)

            h_last = bp["x"][s - 1] / S[s - 1]
            for sgn in (1, -1):
                row = [mp.mpf(0)] * m
                for prev in range(s - 1):
                    row[cols[prev]] = -alpha[prev] * h_last
                row[cols[s - 1]] = sgn * bp["y"][s - 1]
                row[hub] = h_last
                u_hat.append(row)

        part_s = "(" + ",".join(str(x) for x in partition) + ")"
        return _finalize_from_uhat_mp(u_hat, m, n, lam, f"BalancedStaircase({m},r=1,part={part_s})")


# ---------------------------------------------------------------------------
# Workspace direct-sum loader & best-seed selector
# ---------------------------------------------------------------------------

def _load_workspace_U_mp(m0, n0, local_dir, global_dir, work_dps=60):
    """
    Load the highest-precision Stiefel matrix U_mp and lambda_mp for (m0, n0)
    from Local/rupert_{m0:03d}_{n0:03d}/ (preferring 50-digit cert_*.json,
    falling back to find_*.json). Returns (U_mp, lam_mp, M_mp, src_tag) or None.
    """
    tag = f"{m0:03d}_{n0:03d}"
    for root, label in ((local_dir, "Local"), (global_dir, "Global")):
        if root is None:
            continue
        rdir = root / f"rupert_{tag}"
        if not rdir.is_dir():
            continue
        cert_p = rdir / f"cert_{tag}.json"
        if cert_p.is_file():
            try:
                data = json.loads(cert_p.read_text(encoding="utf-8"))
                pv = data.get("primal_verification") or {}
                u_raw = pv.get("U_exact_str")
                lam_s = pv.get("lambda_exact_str")
                M_s = pv.get("M_exact_str")
                if u_raw and lam_s and M_s and pv.get("passed", True):
                    with mp.workdps(work_dps):
                        U_mp = [[mp.mpf(v) for v in row] for row in u_raw]
                        lam_mp = mp.mpf(lam_s)
                        M_mp = mp.mpf(M_s)
                        return U_mp, lam_mp, M_mp, f"{label}({m0},{n0})"
            except Exception:
                pass
        find_p = rdir / f"find_{tag}.json"
        if find_p.is_file():
            try:
                data = json.loads(find_p.read_text(encoding="utf-8"))
                cands = data.get("candidates") or []
                if cands and cands[0].get("U"):
                    with mp.workdps(work_dps):
                        U_mp = [[mp.mpf(repr(float(v))) for v in row] for row in cands[0]["U"]]
                        lam_mp = mp.mpf(repr(float(cands[0]["lambda_float"])))
                        M_mp = mp.mpf(repr(float(cands[0]["M_float"])))
                        return U_mp, lam_mp, M_mp, f"{label}Find({m0},{n0})"
            except Exception:
                pass
    return None


def _build_direct_sum_seed(m, n, d, sub_U_mp, sub_lam_mp, sub_M_mp, sub_label, work_dps=60):
    """Construct block-diagonal U = sub_U^(+d) in V_m(R^n)."""
    m0 = m // d
    n0 = n // d
    with mp.workdps(work_dps):
        U_mp = []
        for blk in range(d):
            left_zeros = [mp.mpf(0)] * (blk * m0)
            right_zeros = [mp.mpf(0)] * ((d - 1 - blk) * m0)
            for row in sub_U_mp:
                U_mp.append(left_zeros + list(row) + right_zeros)
        ortho_res, l1_res = _verify_stiefel_and_l1_mp(U_mp, sub_M_mp, m)
        if ortho_res > mp.mpf("1e-10") or l1_res > mp.mpf("1e-10"):
            return None
        U_float = [[float(val) for val in row] for row in U_mp]
        q = n // m
        meta = {
            "seed_label": f"DirectSum({sub_label})^{d}",
            "lam_mp_str": mp.nstr(sub_lam_mp, 50),
            "M_mp_str": mp.nstr(sub_M_mp, 50),
            "delta_mp_str": mp.nstr(sub_lam_mp - mp.mpf(q), 50),
            "lam_float": float(sub_lam_mp),
            "M_float": float(sub_M_mp),
            "ortho_res_mp": mp.nstr(ortho_res, 6),
            "l1_res_mp": mp.nstr(l1_res, 6),
        }
        U_str = [[mp.nstr(val, 60) for val in row] for row in U_mp]
        return {"U_float": U_float, "U_mp": U_mp, "U_str": U_str, "lam_mp": sub_lam_mp, "M_mp": sub_M_mp, "meta": meta}


def build_codim1_staircase(m, n, work_dps=60):
    """
    Universal Codimension-1 Gram-Schmidt Staircase for (m, m + 1), m >= 3.
    Parametrized cancellation-free by s = sqrt(1 - M^2) via the exact recurrence
      c_1 = s,  t_k = (M*c_k + sqrt(c_k^2 + s^2)) / (1 + c_k^2),
      c_{k+1} = M*c_k + (1 - c_k^2)*t_k,   closed by c_{m-1}(s) = sqrt(2)*M - 1.
    """
    if m < 3 or n != m + 1:
        return None
    eff_dps = max(int(work_dps), 150)
    with mp.workdps(eff_dps):
        def boundary_g(s):
            s2 = s * s
            M = mp.sqrt(mp.mpf(1) - s2)
            c = s
            for _ in range(1, m - 1):
                t = (M * c + mp.sqrt(c * c + s2)) / (mp.mpf(1) + c * c)
                c = M * c + (mp.mpf(1) - c * c) * t
            return c - (mp.sqrt(2) * M - mp.mpf(1))

        lo = mp.mpf("1e-4") * (mp.mpf(3) ** (-m))
        hi = mp.mpf("0.707")
        while boundary_g(lo) > 0:
            lo *= mp.mpf("0.1")
        for _ in range(520):
            mid = (lo + hi) * mp.mpf("0.5")
            if boundary_g(mid) < 0:
                lo = mid
            else:
                hi = mid
        s = (lo + hi) * mp.mpf("0.5")
        s2 = s * s
        M_mp = mp.sqrt(mp.mpf(1) - s2)
        lam_mp = mp.mpf(1) / (M_mp * M_mp)

        # Reconstruct tail sums S_k and unit orthogonal-complement vector w
        S_tail = [mp.mpf(0)] * (m + 1)
        w = [mp.mpf(0)] * (m + 1)
        S_tail[0] = mp.mpf(1)
        S_tail[1] = M_mp * M_mp
        w[0] = s
        c = s
        for k in range(1, m - 1):
            t = (M_mp * c + mp.sqrt(c * c + s2)) / (mp.mpf(1) + c * c)
            w[k] = t * mp.sqrt(S_tail[k])
            S_tail[k + 1] = S_tail[k] * (mp.mpf(1) - t * t)
            c = M_mp * c + (mp.mpf(1) - c * c) * t
        w[m - 1] = mp.sqrt(S_tail[m - 1] * mp.mpf("0.5"))
        w[m] = w[m - 1]
        S_tail[m] = w[m] * w[m]

        # Build exact lower-triangular orthonormal basis U_mp of w^perp
        U_mp = [[mp.mpf(0) for _ in range(m)] for _ in range(n)]
        for k in range(m - 1):
            denom = mp.sqrt(S_tail[k] * S_tail[k + 1])
            U_mp[k][k] = -mp.sqrt(S_tail[k + 1] / S_tail[k])
            for i in range(k + 1, n):
                U_mp[i][k] = (w[k] * w[i]) / denom
        inv_s2 = mp.mpf(1) / mp.sqrt(2)
        U_mp[m - 1][m - 1] = inv_s2
        U_mp[m][m - 1] = -inv_s2

        ortho_res, l1_res = _verify_stiefel_and_l1_mp(U_mp, M_mp, m)
        if ortho_res > mp.mpf("1e-25") or l1_res > mp.mpf("1e-25"):
            return None

        U_float = [[float(val) for val in row] for row in U_mp]
        U_str = [[mp.nstr(val, 130) for val in row] for row in U_mp]
        meta = {
            "seed_label": f"Codim1Staircase({m},r=1)",
            "lam_mp_str": mp.nstr(lam_mp, 50),
            "M_mp_str": mp.nstr(M_mp, 50),
            "delta_mp_str": mp.nstr(lam_mp - mp.mpf(1), 50),
            "lam_float": float(lam_mp),
            "M_float": float(M_mp),
            "ortho_res_mp": mp.nstr(ortho_res, 6),
            "l1_res_mp": mp.nstr(l1_res, 6),
        }
        return {"U_float": U_float, "U_mp": U_mp, "U_str": U_str, "lam_mp": lam_mp, "M_mp": M_mp, "meta": meta}


def build_multibranch_staircase(m, n, work_dps=60):
    """
    Universal r-Branch Gram-Schmidt Staircase for (m, m + r) with m = r*k + 1,
    r >= 2, k >= 2. Splits apex column mass s^2 = 1 - M^2 evenly across r identical
    (k+1) x k staircase branches via the exact recurrence:
      c_0 = s / sqrt(r),  t_j = (M*c_j + sqrt(c_j^2 + s^2)) / (1 + c_j^2),
      c_{j+1} = M*c_j + (1 - c_j^2)*t_j,   closed by c_{k-1}(s) = sqrt(2)*M - 1.
    """
    r = n - m
    if r < 2 or m < 5 or (m - 1) % r != 0:
        return None
    k = (m - 1) // r
    if k < 2:
        return None

    eff_dps = max(int(work_dps), 150)
    with mp.workdps(eff_dps):
        sqrt_r = mp.sqrt(r)

        def boundary_g(s):
            s2 = s * s
            M = mp.sqrt(mp.mpf(1) - s2)
            c = s / sqrt_r
            for _ in range(k - 1):
                t = (M * c + mp.sqrt(c * c + s2)) / (mp.mpf(1) + c * c)
                c = M * c + (mp.mpf(1) - c * c) * t
            return c - (mp.sqrt(2) * M - mp.mpf(1))

        lo = mp.mpf("1e-4") * (mp.mpf(3) ** (-(k + 1)))
        hi = mp.mpf("0.707")
        while boundary_g(lo) > 0:
            lo *= mp.mpf("0.1")
        for _ in range(520):
            mid = (lo + hi) * mp.mpf("0.5")
            if boundary_g(mid) < 0:
                lo = mid
            else:
                hi = mid
        s = (lo + hi) * mp.mpf("0.5")
        s2 = s * s
        M_mp = mp.sqrt(mp.mpf(1) - s2)
        lam_mp = mp.mpf(1) / (M_mp * M_mp)

        S_tail = [mp.mpf(0)] * (k + 1)
        w = [mp.mpf(0)] * (k + 1)
        S_tail[0] = mp.mpf(1)
        c = s / sqrt_r
        for j in range(k - 1):
            t = (M_mp * c + mp.sqrt(c * c + s2)) / (mp.mpf(1) + c * c)
            w[j] = t * mp.sqrt(S_tail[j])
            S_tail[j + 1] = S_tail[j] * (mp.mpf(1) - t * t)
            c = M_mp * c + (mp.mpf(1) - c * c) * t
        w[k - 1] = mp.sqrt(S_tail[k - 1] * mp.mpf("0.5"))
        w[k] = w[k - 1]
        S_tail[k] = w[k] * w[k]

        U_mp = [[mp.mpf(0) for _ in range(m)] for _ in range(n)]
        U_mp[0][0] = M_mp
        scale0 = s / sqrt_r
        inv_s2 = mp.mpf(1) / mp.sqrt(2)
        for b in range(r):
            rb = 1 + b * (k + 1)
            cb = 1 + b * k
            for i in range(k + 1):
                U_mp[rb + i][0] = scale0 * w[i]
            for j in range(k - 1):
                denom = mp.sqrt(S_tail[j] * S_tail[j + 1])
                U_mp[rb + j][cb + j] = -mp.sqrt(S_tail[j + 1] / S_tail[j])
                for i in range(j + 1, k + 1):
                    U_mp[rb + i][cb + j] = (w[j] * w[i]) / denom
            U_mp[rb + k - 1][cb + k - 1] = inv_s2
            U_mp[rb + k][cb + k - 1] = -inv_s2

        ortho_res, l1_res = _verify_stiefel_and_l1_mp(U_mp, M_mp, m)
        if ortho_res > mp.mpf("1e-25") or l1_res > mp.mpf("1e-25"):
            return None

        U_float = [[float(val) for val in row] for row in U_mp]
        U_str = [[mp.nstr(val, 130) for val in row] for row in U_mp]
        meta = {
            "seed_label": f"MultiBranchStaircase({m},r={r},k={k})",
            "lam_mp_str": mp.nstr(lam_mp, 50),
            "M_mp_str": mp.nstr(M_mp, 50),
            "delta_mp_str": mp.nstr(lam_mp - mp.mpf(1), 50),
            "lam_float": float(lam_mp),
            "M_float": float(M_mp),
            "ortho_res_mp": mp.nstr(ortho_res, 6),
            "l1_res_mp": mp.nstr(l1_res, 6),
        }
        return {"U_float": U_float, "U_mp": U_mp, "U_str": U_str, "lam_mp": lam_mp, "M_mp": M_mp, "meta": meta}


from q2_r1_trees import build_binary_deficit_tree
from qr1_trees import build_qr1_deficit_tree


import star_hub_families as _star_hub_families


def build_penult_star_of_hubs(m, n, work_dps=60):
    res = _star_hub_families.construct_penult_star_of_hubs_uhat(m, n, work_dps=work_dps)
    if res is None:
        return None
    u_hat, lam, label, extra = res
    with mp.workdps(max(work_dps, 80)):
        return _finalize_from_uhat_mp(u_hat, m, n, lam, label, extra_meta=extra)


def build_penult_quad_w4(m, n, work_dps=60):
    res = _star_hub_families.construct_penult_quad_w4_uhat(m, n, work_dps=work_dps)
    if res is None:
        return None
    u_hat, lam, label, extra = res
    with mp.workdps(max(work_dps, 80)):
        return _finalize_from_uhat_mp(u_hat, m, n, lam, label, extra_meta=extra)


def build_star_of_hubs(m, n, work_dps=60):
    res = _star_hub_families.construct_star_of_hubs_uhat(m, n, work_dps=work_dps)
    if res is None:
        return None
    u_hat, lam, label, extra = res
    with mp.workdps(max(work_dps, 80)):
        return _finalize_from_uhat_mp(u_hat, m, n, lam, label, extra_meta=extra)


ANALYTIC_BUILDERS = (
    build_pure,
    build_hub_star,
    build_inv_hub_star,
    build_spider,
    build_inv_spider,
    build_double_hub,
    build_inv_double_hub,
    build_odd_2m_minus_2,
    build_balanced_staircase,
    build_codim1_staircase,
    build_multibranch_staircase,
    build_binary_deficit_tree,
    build_qr1_deficit_tree,
    build_penult_star_of_hubs,
    build_penult_quad_w4,
    build_star_of_hubs,
)


def construct_best_seed(m, n, local_dir=None, global_dir=None, allow_direct_sum=True, work_dps=60):
    """
    Evaluate all applicable universal analytic families (and, when gcd(m, n) > 1,
    direct-sum lifts from smaller workspaces and analytic seeds) and return the
    seed dict achieving the strictly highest lambda, or None if no seed applies.
    """
    candidates = []

    # 1. Direct analytic constructors at (m, n)
    for builder in ANALYTIC_BUILDERS:
        res = builder(m, n, work_dps=work_dps)
        if res is not None:
            candidates.append(res)

    # 2. Composite direct-sum lifts for every divisor d > 1 of gcd(m, n) (when r > 0)
    if allow_direct_sum and (n % m != 0):
        g = math.gcd(m, n)
        for d in range(2, g + 1):
            if g % d != 0:
                continue
            m0, n0 = m // d, n // d
            if m0 < 2:
                continue
            # 2a. Lift from existing Local/ or Global/ workspace if available
            ws = _load_workspace_U_mp(m0, n0, local_dir, global_dir, work_dps=work_dps)
            if ws is not None:
                sub_U, sub_lam, sub_M, sub_lbl = ws
                ds = _build_direct_sum_seed(m, n, d, sub_U, sub_lam, sub_M, sub_lbl, work_dps=work_dps)
                if ds is not None:
                    candidates.append(ds)
            # 2b. Lift from any analytic family at (m0, n0)
            for builder in ANALYTIC_BUILDERS:
                sub = builder(m0, n0, work_dps=work_dps)
                if sub is not None:
                    ds = _build_direct_sum_seed(
                        m, n, d, sub["U_mp"], sub["lam_mp"], sub["M_mp"], sub["meta"]["seed_label"], work_dps=work_dps
                    )
                    if ds is not None:
                        candidates.append(ds)

    if not candidates:
        return None
    candidates.sort(key=lambda c: c["lam_mp"], reverse=True)
    return candidates[0]


# ---------------------------------------------------------------------------
# Historical table loader, workspace helpers, and unreduced pipeline runner
# ---------------------------------------------------------------------------

def load_historical_lambdas(results_path):
    """Parse ResultsCombinedOrig.txt (`m n l`) into dict[(m, n)] -> lam_float."""
    out = {}
    p = Path(results_path)
    if not p.is_file():
        return out
    for raw in p.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) < 3:
            continue
        try:
            m, n = int(parts[0]), int(parts[1])
            l_dec = Decimal(parts[2])
            if m >= 1 and n >= m and l_dec > 0:
                out[(m, n)] = float(l_dec * l_dec)
        except (ValueError, InvalidOperation):
            continue
    return out


def _build_pinned_env():
    env = os.environ.copy()
    for k in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "GOTO_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        env[k] = "1"
    return env


def _row_nnz_from_sign(sign_matrix):
    cnt = Counter(sum(1 for v in row if int(v) != 0) for row in sign_matrix)
    return " ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))


def _load_existing_local_lambda(run_dir, tag):
    cert_p = run_dir / f"cert_{tag}.json"
    if cert_p.is_file():
        try:
            d = json.loads(cert_p.read_text(encoding="utf-8"))
            s = (d.get("primal_verification") or {}).get("lambda_exact_str")
            if s is not None:
                return float(s), d.get("status", "UNKNOWN")
        except Exception:
            pass
    find_p = run_dir / f"find_{tag}.json"
    if find_p.is_file():
        try:
            d = json.loads(find_p.read_text(encoding="utf-8"))
            if d.get("candidates"):
                return float(d["candidates"][0]["lambda_float"]), "FIND_ONLY"
        except Exception:
            pass
    return None, "NONE"


def _make_merged_find_payload(m, n, U_float, seed_meta, existing_find_path, U_str=None):
    """Prepend seeded candidate with hit_count=0, seeded_analytic=True."""
    lam_f = seed_meta["lam_float"]
    new_cand = {
        "candidate_id": 0,
        "hit_count": 0,
        "seeded_analytic": True,
        "seed_label": seed_meta["seed_label"],
        "M_float": seed_meta["M_float"],
        "lambda_float": lam_f,
        "ortho_residual": float(seed_meta["ortho_res_mp"]),
        "U": U_float,
    }
    if U_str is not None:
        new_cand["U_str"] = U_str
    if existing_find_path.is_file():
        base = json.loads(existing_find_path.read_text(encoding="utf-8"))
        old_cands = [
            c for c in (base.get("candidates") or [])
            if not (c.get("seeded_analytic") and abs(float(c.get("lambda_float", 0.0)) - lam_f) < 1e-9)
        ]
        merged = [new_cand] + old_cands
        for idx, c in enumerate(merged):
            c["candidate_id"] = idx
        base["candidates"] = merged
        sm = base.setdefault("search_meta", {})
        sm["distinct_total"] = len(merged)
        sm["seeded_analytic_prepended"] = seed_meta["seed_label"]
        return base

    return {
        "m": m,
        "n": n,
        "search_meta": {
            "restarts": 0,
            "converged": 0,
            "distinct_total": 1,
            "wall_seconds": 0.0,
            "seed": None,
            "seeded_analytic_prepended": seed_meta["seed_label"],
        },
        "candidates": [new_cand],
    }


def _format_summary_card(m, n, run_dir, find_data, ideal_data, cert_data, seed_meta, timings):
    q, r = divmod(n, m)
    pv = cert_data.get("primal_verification") or {}
    kkt = cert_data.get("theorem1_kkt") or {}
    so = cert_data.get("theorem2_3_second_order") or {}
    thm_a = cert_data.get("theorem_A") or {}
    idl = ideal_data.get("ideal") or {}
    sign_mat = ideal_data.get("sign_matrix") or []
    lam_str = pv.get("lambda_exact_str", "-")
    M_str = pv.get("M_exact_str", "-")
    delta_f = float(lam_str) - q if lam_str != "-" else 0.0
    restarts = (find_data.get("search_meta") or {}).get("restarts", 0)

    lines = [
        "========================================================================",
        f"Local Discovery & Certification Card: (m={m}, n={n}) [q={q}, r={r}]",
        "========================================================================",
        f"Run directory : {run_dir}",
        f"Status        : {cert_data.get('status')} (local_certified={cert_data.get('local_optimality_certified')})",
        f"Basin hits    : 0/{restarts} (seeded: {seed_meta['seed_label']}) | Flags: SEEDED_ANALYTIC",
        f"Inactive |J|  : {thm_a.get('num_inactive')}",
        f"Row nnz       : {_row_nnz_from_sign(sign_mat)}",
        f"Ideal / Cert  : {idl.get('type')} / {so.get('certification_type')}",
        f"Reduced cone  : vars={so.get('reduced_cone_vars')}, rank={so.get('reduced_cone_rank')}",
        f"KKT / Gamma   : satisfied={kkt.get('satisfied')}, rank={kkt.get('Gamma_rank')}, PD={kkt.get('Gamma_positive_definite')}",
        f"Stage timing  : {timings}",
        "",
        f"lambda = f(m,n)^2 = {lam_str}",
        f"delta  = lam - q  = {delta_f:.15f}",
        f"M      = 1/f(m,n) = {M_str}",
        f"Residuals         : stiefel={pv.get('stiefel_max_residual')}, poly_k={pv.get('minpoly_lambda_residual')}",
        "",
        "Notes:",
        f"  - Constructed via seed_crystals.py ({seed_meta['seed_label']}); "
        f"certified with FULL UNREDUCED build_ideal.py + certify.py (symmetry_reduced=False).",
        "",
    ]
    return "\n".join(lines)


def certify_one_pair(m, n, script_dir, local_dir, global_dir, hist_map, args, env):
    """Construct best deterministic seed for (m, n) and run unreduced build_ideal -> certify."""
    q, r = divmod(n, m)
    tag = f"{m:03d}_{n:03d}"
    run_dir = local_dir / f"rupert_{tag}"
    t_all = time.perf_counter()

    # 1. Thread-safe 60-dps seed construction
    t0 = time.perf_counter()
    with _MP_BUILDER_LOCK:
        seed = construct_best_seed(
            m, n,
            local_dir=local_dir,
            global_dir=global_dir,
            allow_direct_sum=not args.no_direct_sum,
            work_dps=60,
        )
    t_seed = round(time.perf_counter() - t0, 3)
    if seed is None:
        return {"m": m, "n": n, "q": q, "r": r, "skipped": True, "reason": "no_applicable_seed"}

    seed_meta = seed["meta"]
    local_lam, _local_st = _load_existing_local_lambda(run_dir, tag)
    hist_lam = hist_map.get((m, n))

    if args.only_beats_hist and (hist_lam is not None) and (seed_meta["lam_float"] <= hist_lam + 1e-8):
        return {"m": m, "n": n, "q": q, "r": r, "skipped": True, "reason": "does_not_beat_hist"}
    if args.only_missing and (local_lam is not None):
        return {"m": m, "n": n, "q": q, "r": r, "skipped": True, "reason": "already_in_local"}

    with _MP_BUILDER_LOCK:
        with mp.workdps(70):
            U_str_seed = seed.get("U_str") or [[mp.nstr(v, 60) for v in row] for row in seed["U_mp"]]
            min_nz = min(
                (abs(v) for row in seed["U_mp"] for v in row if abs(v) > mp.mpf("1e-50")),
                default=mp.mpf(1),
            )
            extra_ideal_args = []
            if min_nz < mp.mpf("1e-6"):
                tol_z = min(mp.mpf("1e-8"), min_nz * mp.mpf("1e-3"))
                tol_z_s = mp.nstr(tol_z, 4)
                tol_r_s = "1e-14" if min_nz < mp.mpf("1e-8") else "1e-11"
                tol_d_s = "1e-14" if min_nz < mp.mpf("1e-8") else "1e-10"
                extra_ideal_args = [
                    "--tol-zero", tol_z_s,
                    "--tol-active", tol_z_s,
                    "--tol-rank", tol_r_s,
                    "--tol-degen", tol_d_s,
                ]

    find_payload = _make_merged_find_payload(
        m, n, seed["U_float"], seed_meta, run_dir / f"find_{tag}.json", U_str=U_str_seed
    )
    find_raw = json.dumps(find_payload, indent=2) + "\n"

    # 2. Full unreduced build_ideal.py
    t0 = time.perf_counter()
    p_ideal = subprocess.run(
        [sys.executable, str(script_dir / "build_ideal.py")] + extra_ideal_args,
        input=find_raw,
        text=True,
        capture_output=True,
        timeout=args.ideal_timeout,
        env=env,
    )
    t_ideal = round(time.perf_counter() - t0, 3)
    if p_ideal.returncode != 0 or not p_ideal.stdout.strip():
        raise RuntimeError(
            f"({m},{n}) build_ideal.py failed (rc={p_ideal.returncode}): {p_ideal.stderr.strip()}"
        )
    ideal_raw = p_ideal.stdout
    ideal_data = json.loads(ideal_raw)
    if ideal_data.get("status") == "REJECTED_NONOPTIMAL":
        raise RuntimeError(f"({m},{n}) build_ideal.py rejected seed as REJECTED_NONOPTIMAL.")

    # 3. Full unreduced certify.py --dps <dps>
    t0 = time.perf_counter()
    p_cert = subprocess.run(
        [sys.executable, str(script_dir / "certify.py"), "--dps", str(args.dps)],
        input=ideal_raw,
        text=True,
        capture_output=True,
        timeout=args.cert_timeout,
        env=env,
    )
    t_cert = round(time.perf_counter() - t0, 3)
    if p_cert.returncode != 0 or not p_cert.stdout.strip():
        raise RuntimeError(
            f"({m},{n}) certify.py failed (rc={p_cert.returncode}): {p_cert.stderr.strip()}"
        )
    cert_raw = p_cert.stdout
    cert_data = json.loads(cert_raw)

    # 4. Verify strict unreduced certification gates
    pv = cert_data.get("primal_verification") or {}
    so = cert_data.get("theorem2_3_second_order") or {}
    kkt = cert_data.get("theorem1_kkt") or {}
    thm_a = cert_data.get("theorem_A") or {}
    assump = cert_data.get("assumptions") or {}

    cert_lam_str = pv.get("lambda_exact_str")
    cert_lam_f = float(cert_lam_str)
    cert_type = so.get("certification_type")
    local_ok = bool(cert_data.get("local_optimality_certified", False))
    sym_red = bool(assump.get("symmetry_reduced", True))
    stiefel_res = float(pv.get("stiefel_max_residual", "1.0"))
    row_nnz = _row_nnz_from_sign(ideal_data.get("sign_matrix") or [])

    if (not local_ok) or (not pv.get("passed")) or (not kkt.get("satisfied")) or sym_red:
        raise RuntimeError(
            f"({m},{n}) certification gate failed: local_ok={local_ok}, "
            f"primal={pv.get('passed')}, kkt={kkt.get('satisfied')}, sym_red={sym_red}"
        )
    if stiefel_res > 1e-80:
        raise RuntimeError(f"({m},{n}) Stiefel residual too large: {stiefel_res:.3e}")

    timings = {"seed": t_seed, "ideal": t_ideal, "cert": t_cert}
    summary_text = _format_summary_card(
        m, n, run_dir, find_payload, ideal_data, cert_data, seed_meta, timings
    )

    improved_local = (local_lam is None) or (cert_lam_f > local_lam + 1e-10)
    dlam_hist = (cert_lam_f - hist_lam) if hist_lam is not None else None

    # 5. Install into Local/rupert_MMM_NNN/ (with backup if replacing)
    installed = False
    if not args.dry_run:
        if improved_local or args.force:
            if run_dir.is_dir():
                bdir = run_dir / "backup_pre_seed"
                if not bdir.exists():
                    bdir.mkdir(parents=True, exist_ok=True)
                    for fn in (
                        f"find_{tag}.json", f"ideal_{tag}.json", f"elim_{tag}.json",
                        f"cert_{tag}.json", f"summary_{tag}.txt",
                    ):
                        src = run_dir / fn
                        if src.is_file():
                            shutil.copy2(src, bdir / fn)
                stale_elim = run_dir / f"elim_{tag}.json"
                if stale_elim.is_file():
                    stale_elim.unlink()
            else:
                run_dir.mkdir(parents=True, exist_ok=True)

            (run_dir / f"find_{tag}.json").write_text(find_raw, encoding="utf-8")
            (run_dir / f"ideal_{tag}.json").write_text(ideal_raw, encoding="utf-8")
            (run_dir / f"cert_{tag}.json").write_text(cert_raw, encoding="utf-8")
            (run_dir / f"summary_{tag}.txt").write_text(summary_text, encoding="utf-8")
            installed = True

    return {
        "m": m,
        "n": n,
        "q": q,
        "r": r,
        "skipped": False,
        "seed_label": seed_meta["seed_label"],
        "hist_lam": hist_lam,
        "local_lam": local_lam,
        "new_lam": cert_lam_f,
        "new_lam_str": cert_lam_str,
        "dlam_hist": dlam_hist,
        "installed": installed,
        "cert_type": cert_type,
        "num_inactive": thm_a.get("num_inactive"),
        "row_nnz": row_nnz,
        "stiefel_res": pv.get("stiefel_max_residual"),
        "red_vars": so.get("reduced_cone_vars"),
        "red_rank": so.get("reduced_cone_rank"),
        "ideal_vars": len((ideal_data.get("ideal") or {}).get("variables") or []),
        "t_ideal": t_ideal,
        "t_cert": t_cert,
        "wall_s": round(time.perf_counter() - t_all, 2),
    }


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def _parse_pair_token(tok):
    sep = "_" if "_" in tok else ("," if "," in tok else None)
    if sep is None:
        raise ValueError(f"Expected pair formatted as M_N or M,N; got '{tok}'.")
    a, b = tok.split(sep, 1)
    m, n = int(a), int(b)
    if m < 1 or n < m:
        raise ValueError(f"Invalid pair ({m}, {n}): require 1 <= m <= n.")
    return (m, n)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Universal deterministic crystal constructor and full unreduced 100-dps "
            "certifier across all 9 analytic families + composite direct sums."
        )
    )
    parser.add_argument(
        "pairs",
        nargs="*",
        help="Explicit M_N pairs (e.g., 9_31 11_38 13_24 25_49).",
    )
    parser.add_argument(
        "--preset",
        choices=sorted(PRESETS.keys()),
        default=None,
        help="Named target preset: 'new-records' (7 m=9,11 records) or 'stress-test' (m=13..25).",
    )
    parser.add_argument(
        "--m-range",
        type=int,
        nargs=2,
        metavar=("M_MIN", "M_MAX"),
        default=None,
        help="Sweep all (m, n) with M_MIN <= m <= M_MAX and m < n <= --n-max.",
    )
    parser.add_argument(
        "--n-max",
        type=int,
        default=50,
        help="Upper bound n <= N_MAX when using --m-range (default: 50).",
    )
    parser.add_argument(
        "--local-dir", default="Local",
        help="Local workspace directory (default: Local).",
    )
    parser.add_argument(
        "--global-dir", default="Global",
        help="Global workspace directory for direct-sum lifts (default: Global).",
    )
    parser.add_argument(
        "--results", default="Archive/ResultsCombinedOrig.txt",
        help="Historical ResultsCombinedOrig.txt for live comparison (default: ResultsCombinedOrig.txt).",
    )
    parser.add_argument(
        "--workers", type=int, default=4,
        help="Concurrent certifications to run in parallel (default: 4).",
    )
    parser.add_argument(
        "--dps", type=int, default=100,
        help="Decimal precision digits for certify.py (default: 100).",
    )
    parser.add_argument(
        "--ideal-timeout", type=float, default=180.0,
        help="Timeout in seconds for build_ideal.py (default: 180).",
    )
    parser.add_argument(
        "--cert-timeout", type=float, default=600.0,
        help="Timeout in seconds for certify.py (default: 600).",
    )
    parser.add_argument(
        "--no-direct-sum", action="store_true",
        help="Disable composite direct-sum lifts (use direct analytic families only).",
    )
    parser.add_argument(
        "--only-beats-hist", action="store_true",
        help="Skip pairs whose best seed does not strictly beat ResultsCombinedOrig.txt by > 1e-8.",
    )
    parser.add_argument(
        "--only-missing", action="store_true",
        help="Skip pairs that already exist in Local/.",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Construct and certify all targets without writing to Local/.",
    )
    parser.add_argument(
        "--force", action="store_true",
        help="Install into Local/ even if new lambda does not beat existing Local/ lambda.",
    )
    args = parser.parse_args()

    script_dir = Path(__file__).resolve().parent
    for req in ("build_ideal.py", "certify.py"):
        if not (script_dir / req).is_file():
            print(f"[ERROR] Required script '{req}' not found in {script_dir}", file=sys.stderr)
            sys.exit(1)

    target_pairs = []
    if args.preset:
        target_pairs.extend(PRESETS[args.preset])
    if args.m_range:
        m_lo, m_hi = args.m_range
        for m in range(m_lo, m_hi + 1):
            for n in range(m + 1, args.n_max + 1):
                target_pairs.append((m, n))
    for tok in args.pairs:
        target_pairs.append(_parse_pair_token(tok))

    if not target_pairs:
        target_pairs = list(PRESETS["new-records"])

    # Deduplicate while preserving order
    target_pairs = list(dict.fromkeys(target_pairs))

    local_dir = Path(args.local_dir)
    global_dir = Path(args.global_dir)
    hist_map = load_historical_lambdas(args.results)
    env = _build_pinned_env()

    mode_s = "DRY-RUN (no writes to Local/)" if args.dry_run else f"INSTALL -> {local_dir}/"
    print("=" * 112)
    print("Universal Analytic Crystal Seeder & Full Unreduced 100-dps Certification")
    print("=" * 112)
    print(f"Mode     : {mode_s}")
    print(f"Targets  : {len(target_pairs)} pair(s) | workers={args.workers} | dps={args.dps}")
    print("-" * 112, flush=True)

    t_all = time.perf_counter()
    results = []
    skipped = []
    errors = []
    max_w = max(1, min(args.workers, len(target_pairs)))

    with ThreadPoolExecutor(max_workers=max_w) as ex:
        futs = {
            ex.submit(
                certify_one_pair, m, n, script_dir, local_dir, global_dir, hist_map, args, env
            ): (m, n)
            for (m, n) in target_pairs
        }
        for fut in as_completed(futs):
            pair = futs[fut]
            try:
                res = fut.result()
                if res.get("skipped"):
                    skipped.append(res)
                else:
                    results.append(res)
                    dh = f"{res['dlam_hist']:+.3e}" if res["dlam_hist"] is not None else "new_pair"
                    act = "INSTALLED" if res["installed"] else ("DRY-RUN" if args.dry_run else "KEPT_OLD")
                    print(
                        f"[done] ({res['m']:2d},{res['n']:2d}) {act:<9s} | {res['seed_label']:<26s} | "
                        f"lam={res['new_lam']:14.10f} (vs_hist={dh:>10s}) | "
                        f"cone={res['red_vars']}/{res['red_rank']} | "
                        f"ideal={res['t_ideal']:.1f}s cert={res['t_cert']:.1f}s",
                        flush=True,
                    )
            except Exception as exc:
                errors.append((pair, str(exc)))
                print(f"[FAIL] {pair}: {exc}", file=sys.stderr, flush=True)

    results.sort(key=lambda r: (r["m"], r["n"]))
    wall_tot = time.perf_counter() - t_all

    print("\n" + "=" * 112)
    print(
        f"Summary: certified={len(results)} | skipped={len(skipped)} | "
        f"failed={len(errors)} | wall={wall_tot:.2f}s"
    )
    print("=" * 112)
    if results:
        print(
            f"  {'(m,n)':>7s} {'(q,r)':>7s} {'seed_label':<26s} {'hist_lam':>14s} {'cert_lam':>14s} "
            f"{'dlam_hist':>11s} {'cone':>7s} {'cert_s':>6s} {'stiefel':>10s}  action"
        )
        print("  " + "-" * 108)
        for res in results:
            mn = f"({res['m']},{res['n']})"
            qr = f"({res['q']},{res['r']})"
            hs = f"{res['hist_lam']:14.10f}" if res["hist_lam"] is not None else f"{'-':>14s}"
            dh = f"{res['dlam_hist']:+11.3e}" if res["dlam_hist"] is not None else f"{'new':>11s}"
            cone_s = f"{res['red_vars']}/{res['red_rank']}"
            act = "INSTALLED" if res["installed"] else ("DRY-RUN" if args.dry_run else "KEPT_OLD")
            print(
                f"  {mn:>7s} {qr:>7s} {res['seed_label']:<26s} {hs} {res['new_lam']:14.10f} "
                f"{dh} {cone_s:>7s} {res['t_cert']:6.1f} {str(res['stiefel_res']):>10s}  {act}"
            )
        print("")

    if errors:
        sys.exit(1)


if __name__ == "__main__":
    main()