#!/usr/bin/env python3
"""
audit_table.py — High-precision mathematical invariant auditor & cross-source
forensic comparator for Generalized Prince Rupert tables.

Ingests up to three sources (any subset may be present):
  1. Historical text table (`ResultsCombined.txt`: columns `m  n  l`),
  2. Certified global proof workspaces (`Global/rupert_MMM_NNN/`),
  3. Local discovery & certification workspaces (`Local/rupert_MMM_NNN/`).

All arithmetic uses Python's standard-library `decimal.Decimal` at 220 digits
of precision (zero third-party dependencies, exact on 200-digit table entries).

Checks performed:
  - Cross-source comparison (`ResultsCombined.txt` vs `Local/` & `Global/`)
    flagging every discrepancy exceeding `--sig-tol` in |Delta l| (default 1e-8).
  - Forensic cluster lookup inside `Local/rupert_MMM_NNN/find_MMM_NNN.json`
    to distinguish distinct suboptimal local-optimum basins from double-precision
    nonsmooth l1-kink stalling.
  - Exact mathematical invariant audit (independently on `ResultsCombined.txt`,
    on `Local/`, and on the merged best-of-all-sources table):
      [I1] Strict n-monotonicity: l(m, n) > l(m, n_prev) for n > n_prev >= m.
      [I2] Integer floor & Trace bound:
           * r = 0 (m | n): lambda == q exactly;
           * r > 0: q < lambda < n / m strictly.
      [I3] Forward & Reverse Pure-Row Peeling (Lemma 1):
           * Forward: lambda(m, n) >= lambda(m, n - m) + 1;
           * Reverse: if (m, n + t*m) has an all-active matrix with min_k p_k >= t,
             then lambda(m, n) >= lambda(m, n + t*m) - t.
      [I4] Direct-Sum / Rational Scale-Invariance Floor:
           * For every divisor c > 1 of gcd(m, n): l(m, n) >= l(m/c, n/c);
           * Also flags any case strictly beating its direct sum (would falsify
             the Rational Scale-Invariance Conjecture).
      [I5] Exact Analytic Witness Lower Bounds (all m >= 2):
           * Immediate K_{1, m-1} Hub-Star (r = m - 1, q >= 1);
           * Delayed Inverted K_{1, m-1} Hub-Star (r = 1, q >= 2m - 3);
           * Universal k-Leg Spider S(2,...,2) (m = 2k + 1, r = k, q >= 3);
           * Universal Inverted k-Leg Spider (m = 2k + 1, r = k + 1, q >= 2k - 1);
           * Universal Double-Hub (m = 2k + 1, r = 2, q >= 2k - 1);
           * Universal Inverted Double-Hub (m = 2k + 1, r = 2k - 1, q >= 3);
           * Universal Odd-(m, 2m - 2) quadratic/rational family (odd m >= 5, r = m - 2, q >= 1);
           * Plus all direct sums over divisors d | gcd(m, n).
"""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation, getcontext
import json
import math
from pathlib import Path
import sys

# 220 decimal digits preserves all 200-digit entries in ResultsCombined.txt exactly
getcontext().prec = 220


# ---------------------------------------------------------------------------
# High-precision Decimal math & exact analytic witness lower bounds
# ---------------------------------------------------------------------------

def _dec(val):
    """Convert int/float/str/Fraction-str/Decimal safely to high-precision Decimal."""
    if isinstance(val, Decimal):
        return val
    if isinstance(val, int):
        return Decimal(val)
    if isinstance(val, float):
        return Decimal(repr(val))
    s = str(val).strip()
    if "/" in s:
        num, den = s.split("/", 1)
        return Decimal(num.strip()) / Decimal(den.strip())
    return Decimal(s)


def _newton_poly_root_dec(coeffs_asc, x0_str, iters=18):
    """Polish a simple real root of sum_j c_j x^j = 0 to full Decimal precision."""
    x = Decimal(x0_str)
    d = len(coeffs_asc) - 1
    for _ in range(iters):
        fx = Decimal(0)
        dfx = Decimal(0)
        for j in range(d, -1, -1):
            fx = fx * x + coeffs_asc[j]
            if j > 0:
                dfx = dfx * x + j * coeffs_asc[j]
        if dfx == 0:
            break
        step = fx / dfx
        x -= step
        if abs(step) < Decimal("1e-210"):
            break
    return x


def _solve_monotone_root_dec(fn, dfn, lo, hi, tol=Decimal("1e-210")):
    """
    Safeguarded Newton-bisection for a unique root of smooth fn(x) = 0 on
    [lo, hi] with fn(lo) < 0 < fn(hi) at full 220-digit Decimal precision.
    """
    x = (lo + hi) / Decimal(2)
    for _ in range(80):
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
        x = (lo + hi) / Decimal(2)
    return x


_SQRT2 = Decimal(2).sqrt()
_INV_SPIDER_CACHE = {}
_INV_DHUB_CACHE = {}


def _spider_delta_dec(k):
    """
    Exact surplus Delta(k) for the Universal k-Leg Spider S(2,...,2) at
    m = 2k + 1, r = k, q >= 3 (k >= 1):
      a(k) = 1 + sqrt(k) - sqrt(k + 1/2 + 2*sqrt(k)),  Delta = 2*k*a(k)^2.
    """
    sk = Decimal(k).sqrt()
    a = Decimal(1) + sk - (Decimal(k) + Decimal("0.5") + Decimal(2) * sk).sqrt()
    return Decimal(2 * k) * a * a


def _double_hub_delta_dec(k):
    """
    Exact surplus Delta(k) for the Universal Symmetric Double-Hub at
    m = 2k + 1, r = 2, q >= 2k - 1 (k >= 2):
      (k - 3/2)*Delta - 2*((k - 1)*sqrt(2) + 1)*sqrt(Delta) + 1 = 0.
    """
    B = Decimal(2) * (Decimal(k - 1) * _SQRT2 + Decimal(1))
    C = Decimal(2 * k - 3) / Decimal(2)
    sD = (B - (B * B - Decimal(4) * C).sqrt()) / (Decimal(2) * C)
    return sD * sD


def _inv_spider_delta_dec(k):
    """
    Exact surplus Delta(k) for the Universal Inverted k-Leg Spider at
    m = 2k + 1, r = k + 1, q >= 2k - 1 (k >= 1):
      2*sqrt(2k*(2k - 1 + D)) + 2k*sqrt(2*(1 + D)) - (7k - 1) - D = 0.
    Strictly concave with F(0) < 0 < F(1); cached by k.
    """
    if k in _INV_SPIDER_CACHE:
        return _INV_SPIDER_CACHE[k]
    kd = Decimal(k)
    two_k = Decimal(2 * k)
    c_off = Decimal(2 * k - 1)
    c_lin = Decimal(7 * k - 1)

    def fn(d):
        return (
            Decimal(2) * (two_k * (c_off + d)).sqrt()
            + two_k * (Decimal(2) * (Decimal(1) + d)).sqrt()
            - c_lin
            - d
        )

    def dfn(d):
        return (
            two_k / (two_k * (c_off + d)).sqrt()
            + two_k / (Decimal(2) * (Decimal(1) + d)).sqrt()
            - Decimal(1)
        )

    root = _solve_monotone_root_dec(fn, dfn, Decimal(0), Decimal(1))
    _INV_SPIDER_CACHE[k] = root
    return root


def _inv_double_hub_delta_dec(k):
    """
    Exact surplus Delta(k) for the Universal Inverted Double-Hub at
    m = 2k + 1, r = 2k - 1 = m - 2, q >= 3 (k >= 2):
      4*(k - 1)*sqrt(2*(1 + D)) + 4*sqrt(3 + D) - (6k + 1) - (2k - 3)*D = 0.
    Strictly concave with G(0) < 0 < G(1); cached by k.
    """
    if k in _INV_DHUB_CACHE:
        return _INV_DHUB_CACHE[k]
    c_k1 = Decimal(4 * (k - 1))
    c_0 = Decimal(6 * k + 1)
    c_d = Decimal(2 * k - 3)

    def fn(d):
        return (
            c_k1 * (Decimal(2) * (Decimal(1) + d)).sqrt()
            + Decimal(4) * (Decimal(3) + d).sqrt()
            - c_0
            - c_d * d
        )

    def dfn(d):
        return (
            c_k1 / (Decimal(2) * (Decimal(1) + d)).sqrt()
            + Decimal(2) / (Decimal(3) + d).sqrt()
            - c_d
        )

    root = _solve_monotone_root_dec(fn, dfn, Decimal(0), Decimal(1))
    _INV_DHUB_CACHE[k] = root
    return root


def _odd_2m_minus_2_delta_dec(m0):
    """
    Exact surplus Delta = lambda(m0, 2*m0 - 2) - 1 for odd m0 >= 5
    (r0 = m0 - 2, valid for all q0 >= 1 by Lemma 1 peeling; exact rational
    whenever m0 = s^2 + s + 1):
      lambda = 2 * ((sqrt(4*m0 - 3) + 2) / (sqrt(4*m0 - 3) + 4))^2.
    """
    s = Decimal(4 * m0 - 3).sqrt()
    ratio = (s + Decimal(2)) / (s + Decimal(4))
    return Decimal(2) * ratio * ratio - Decimal(1)


def analytic_witness_lower_bound(m, n):
    """
    Return (lambda_lb_Decimal, label_str) for proven explicit all-active
    analytic feasible witnesses at (m, n), or (None, None) if none applies
    beyond the trivial integer floor q.
    """
    if n < m or m < 1:
        return None, None
    q, r = divmod(n, m)
    if r == 0:
        return Decimal(q), "Pure(m|n)"

    # Reduce by gcd(m, r) to also capture direct-sum copies of lower-m analytic witnesses
    best_lam = None
    best_lbl = None

    def _consider(lam_val, lbl):
        nonlocal best_lam, best_lbl
        if best_lam is None or lam_val > best_lam:
            best_lam = lam_val
            best_lbl = lbl

    # Check every divisor d of gcd(m, n) (including d = 1 -> direct (m, n))
    g = math.gcd(m, n)
    divisors = [d for d in range(1, g + 1) if g % d == 0]
    for d in divisors:
        m0 = m // d
        n0 = n // d
        if m0 < 2:
            continue
        q0, r0 = divmod(n0, m0)
        suffix = f"^{d}" if d > 1 else ""

        # 1. Universal immediate Hub-Star K_{1, m0-1}: r0 == m0 - 1, q0 >= 1
        if r0 == m0 - 1 and q0 >= 1:
            if m0 == 2:
                delta = Decimal(1) / Decimal(8)
            else:
                num = Decimal(m0 - 1) * (Decimal(m0 + 2) - Decimal(2) * Decimal(2 * m0).sqrt())
                den = Decimal((m0 - 2) ** 2)
                delta = num / den
            _consider(Decimal(q0) + delta, f"HubStar({m0},r={r0}){suffix}")

        # 2. Universal delayed Inverted Hub-Star K_{1, m0-1}: r0 == 1, q0 >= 2*m0 - 3
        if r0 == 1 and q0 >= 2 * m0 - 3:
            if m0 == 2:
                delta = Decimal(1) / Decimal(8)
            else:
                num = (
                    Decimal(4 * m0 * m0 - 9 * m0 + 6)
                    - Decimal(2 * (m0 - 1)) * Decimal(4 * m0 * m0 - 10 * m0 + 8).sqrt()
                )
                den = Decimal((m0 - 2) ** 2)
                delta = num / den
            _consider(Decimal(q0) + delta, f"InvHubStar({m0},r=1){suffix}")

        # 3-7. Universal odd-dimension (m0 = 2k + 1 >= 5) bridge-tree & rational families
        if (m0 >= 5) and (m0 % 2 == 1):
            k = (m0 - 1) // 2

            # Universal k-Leg Spider S(2,...,2): r0 == k, q0 >= 3
            if r0 == k and q0 >= 3:
                _consider(Decimal(q0) + _spider_delta_dec(k), f"Spider({m0},r={r0}){suffix}")

            # Universal Inverted k-Leg Spider: r0 == k + 1, q0 >= 2k - 1
            if r0 == k + 1 and q0 >= 2 * k - 1:
                _consider(Decimal(q0) + _inv_spider_delta_dec(k), f"InvSpider({m0},r={r0}){suffix}")

            # Universal Symmetric Double-Hub: r0 == 2, q0 >= 2k - 1
            if r0 == 2 and q0 >= 2 * k - 1:
                _consider(Decimal(q0) + _double_hub_delta_dec(k), f"DoubleHub({m0},r=2){suffix}")

            # Universal Inverted Double-Hub: r0 == m0 - 2 == 2k - 1, q0 >= 3
            if r0 == m0 - 2 and q0 >= 3:
                _consider(Decimal(q0) + _inv_double_hub_delta_dec(k), f"InvDoubleHub({m0},r={r0}){suffix}")

            # Universal Odd-(m0, 2*m0 - 2) quadratic/rational family: r0 == m0 - 2, q0 >= 1
            if r0 == m0 - 2 and q0 >= 1:
                _consider(Decimal(q0) + _odd_2m_minus_2_delta_dec(m0), f"Odd2m2({m0},r={r0}){suffix}")


        # 8-10. PenultStarOfHubs(t, s), PenultQuadW4(k), and StarOfHubs(t, s)
        import star_hub_families as _sf
        if q0 >= 2 and r0 > 0:
            t_p = m0 - r0 - 1
            if t_p >= 1 and m0 >= 2 * t_p + 1 and (m0 - (2 * t_p + 1)) % (t_p + 1) == 0:
                s_p = (m0 - (2 * t_p + 1)) // (t_p + 1)
                if q0 == 2:
                    _consider(
                        Decimal(q0) + _sf.penult_star_of_hubs_delta_dec(t_p, s_p),
                        f'PenultStarOfHubs({m0},t={t_p},s={s_p}){suffix}',
                    )
                else:
                    d_sh = _sf.star_of_hubs_delta_dec(t_p, s_p)
                    if d_sh is not None:
                        _consider(
                            Decimal(q0) + d_sh,
                            f'StarOfHubs({m0},t={t_p},s={s_p}){suffix}',
                        )
        if q0 >= 2 and r0 == m0 - 4 and m0 >= 9 and (m0 - 5) % 4 == 0:
            k_q = (m0 - 5) // 4
            _consider(
                Decimal(q0) + _sf.penult_quad_w4_delta_dec(k_q),
                f'PenultQuadW4({m0},k={k_q}){suffix}',
            )

    return best_lam, best_lbl


# ---------------------------------------------------------------------------
# Sign-matrix geometry helpers
# ---------------------------------------------------------------------------

def analyze_sign_matrix(sign_matrix, inactive_rows=None):
    """
    Extract row_nnz summary, active pure-row counts p_k per column, and min_p_k
    from a sign matrix. Only strictly active rows count as peelable pure rows.
    """
    if not sign_matrix or not isinstance(sign_matrix, list) or not sign_matrix[0]:
        return None
    n = len(sign_matrix)
    m = len(sign_matrix[0])
    inact = set(int(i) for i in (inactive_rows or []))
    nnz_cnt = Counter()
    pure_counts = [0] * m
    for i, row in enumerate(sign_matrix):
        nz_cols = [j for j, v in enumerate(row) if int(v) != 0]
        nnz_cnt[len(nz_cols)] += 1
        if len(nz_cols) == 1 and i not in inact:
            pure_counts[nz_cols[0]] += 1
    row_nnz = " ".join(f"{k}:{v}" for k, v in sorted(nnz_cnt.items()))
    return {
        "row_nnz": row_nnz,
        "pure_counts": pure_counts,
        "min_pure": min(pure_counts) if pure_counts else 0,
        "num_inactive": len(inact),
    }


# ---------------------------------------------------------------------------
# Data loaders: ResultsCombined.txt, Global/, and Local/
# ---------------------------------------------------------------------------

def load_results_combined(path):
    """
    Parse ResultsCombined.txt (`m  n  l_decimal_str`).
    Returns dict[(m, n)] -> record dict.
    """
    records = {}
    p = Path(path)
    if not p.is_file():
        return records

    for lineno, raw_line in enumerate(p.read_text(encoding="utf-8").splitlines(), start=1):
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 3:
            continue
        try:
            m = int(parts[0])
            n = int(parts[1])
            l_str = parts[2]
            l_dec = Decimal(l_str)
        except (ValueError, InvalidOperation):
            continue
        if m < 1 or n < m or l_dec <= 0:
            continue

        lam_dec = l_dec * l_dec
        # Count fractional digits to distinguish 200-digit exact vs 18-digit double precision
        frac_digits = len(l_str.split(".", 1)[1]) if "." in l_str else 0
        records[(m, n)] = {
            "m": m,
            "n": n,
            "source": "ResultsCombined",
            "status": "HISTORICAL_200D" if frac_digits >= 40 else "HISTORICAL_DP",
            "l_dec": l_dec,
            "lam_dec": lam_dec,
            "l_str": l_str,
            "frac_digits": frac_digits,
            "lineno": lineno,
        }
    return records


def _extract_lambda_from_json(data):
    """
    Extract the highest-precision (lam_dec, status, deg_k, sign_matrix, inactive_rows)
    from any Rupert JSON artifact (global_*, cert_*, elim_*, ideal_*, find_*).
    Uses a prioritized BFS over nested dicts so it handles both Layer 1 and Layer 2
    (select_global.py / prove_m3_path_a.py) schemas and exact Fraction strings.
    """
    if not isinstance(data, dict):
        return None

    status = data.get("status", "UNKNOWN")
    if status == "REJECTED_NONOPTIMAL":
        return None

    # Prioritized keys to inspect first, and keys to skip (suboptimal/diagnostic lists)
    priority_keys = (
        "global_optimum",
        "best_certificate",
        "winning_certificate",
        "certified_winner",
        "winner",
        "best_candidate",
        "optimal_certificate",
        "certificate",
        "stage_a",
        "stage_a_exact_vertices",
        "primal_verification",
        "root_isolation",
        "witness",
        "global_optima",
        "certified_optima",
        "optima",
        "optimal_solutions",
    )
    skip_substrings = (
        "reject",
        "subopt",
        "strata",
        "stage_b",
        "stage_c",
        "all_cand",
        "candidates",
        "blocker",
        "error",
        "fail",
        "diagnostic",
    )

    sub_blocks = []
    seen_ids = set()
    queue = [data]
    while queue:
        cur = queue.pop(0)
        if not isinstance(cur, dict) or id(cur) in seen_ids:
            continue
        seen_ids.add(id(cur))
        sub_blocks.append(cur)

        # Enqueue prioritized nested dicts / first list items first
        for pk in priority_keys:
            val = cur.get(pk)
            if isinstance(val, dict):
                queue.append(val)
            elif isinstance(val, list) and val and isinstance(val[0], dict):
                queue.append(val[0])

        # Enqueue remaining non-excluded nested dicts
        for k, val in cur.items():
            if k in priority_keys:
                continue
            kl = str(k).lower()
            if any(bad in kl for bad in skip_substrings):
                continue
            if isinstance(val, dict):
                queue.append(val)

    lam_dec = None
    deg_k = None
    sign_matrix = None
    inactive_rows = None
    cert_type = None

    def _try_dec(v):
        if v is None or isinstance(v, (bool, list, dict)):
            return None
        try:
            d = _dec(v)
            return d if d > 0 else None
        except Exception:
            return None

    for blk in sub_blocks:
        if deg_k is None and isinstance(blk.get("poly_lambda"), dict):
            deg_k = blk["poly_lambda"].get("degree")
        if sign_matrix is None and isinstance(blk.get("sign_matrix"), list):
            sign_matrix = blk["sign_matrix"]
        if inactive_rows is None and isinstance(blk.get("inactive_rows"), list):
            inactive_rows = blk["inactive_rows"]
        if cert_type is None and isinstance(blk.get("theorem2_3_second_order"), dict):
            cert_type = blk["theorem2_3_second_order"].get("certification_type")

        if lam_dec is None:
            pv = blk.get("primal_verification")
            if isinstance(pv, dict) and pv.get("passed") is not False:
                lam_dec = _try_dec(pv.get("lambda_exact_str"))
                if lam_dec is None:
                    M_d = _try_dec(pv.get("M_exact_str"))
                    if M_d is not None:
                        lam_dec = Decimal(1) / (M_d * M_d)
        if lam_dec is None:
            for k in (
                "lambda_exact_str",
                "lambda_decimal_str",
                "lambda_star_str",
                "lambda_str",
                "lambda_star",
                "lambda_float",
                "best_lambda",
                "optimal_lambda",
            ):
                lam_dec = _try_dec(blk.get(k))
                if lam_dec is not None:
                    break
        if lam_dec is None:
            for k in ("M_exact_str", "M_decimal_str", "M_star_str", "M_float", "best_M"):
                M_d = _try_dec(blk.get(k))
                if M_d is not None:
                    lam_dec = Decimal(1) / (M_d * M_d)
                    break
        if lam_dec is None:
            for iv_k in ("lambda_interval", "best_lambda_interval"):
                iv = blk.get(iv_k)
                if isinstance(iv, list) and len(iv) == 2:
                    lo_d, hi_d = _try_dec(iv[0]), _try_dec(iv[1])
                    if lo_d is not None and hi_d is not None:
                        lam_dec = (lo_d + hi_d) / Decimal(2)
                        break
        if lam_dec is None:
            lo_d = _try_dec(blk.get("lambda_lo"))
            hi_d = _try_dec(blk.get("lambda_hi"))
            if lo_d is not None and hi_d is not None:
                lam_dec = (lo_d + hi_d) / Decimal(2)

    if lam_dec is None and isinstance(data.get("candidates"), list) and data["candidates"]:
        lam_dec = _try_dec(data["candidates"][0].get("lambda_float"))

    if lam_dec is None or lam_dec <= 0:
        return None

    return {
        "lam_dec": lam_dec,
        "l_dec": lam_dec.sqrt(),
        "status": status,
        "deg_k": deg_k,
        "sign_matrix": sign_matrix,
        "inactive_rows": inactive_rows,
        "cert_type": cert_type,
    }


def _load_json_quiet(path):
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def load_workspace_dir(base_dir, source_label):
    """
    Scan `<base_dir>/rupert_MMM_NNN/` workspaces and load the highest-precision
    record for every (m, n), along with sign_matrix geometry and find_opt clusters.
    """
    records = {}
    root = Path(base_dir)
    if not root.is_dir():
        return records

    for rdir in sorted(root.glob("rupert_*_*")):
        if not rdir.is_dir():
            continue
        parts = rdir.name.split("_")
        if len(parts) != 3:
            continue
        try:
            m = int(parts[1])
            n = int(parts[2])
        except ValueError:
            continue
        tag = f"{m:03d}_{n:03d}"

        global_d = _load_json_quiet(rdir / f"global_{tag}.json")
        cert_d = _load_json_quiet(rdir / f"cert_{tag}.json")
        elim_d = _load_json_quiet(rdir / f"elim_{tag}.json")
        ideal_d = _load_json_quiet(rdir / f"ideal_{tag}.json")
        find_d = _load_json_quiet(rdir / f"find_{tag}.json")

        # Priority order: global -> cert -> elim -> ideal -> find
        chosen = None
        chosen_file = None
        for fname, payload in (
            (f"global_{tag}.json", global_d),
            (f"cert_{tag}.json", cert_d),
            (f"elim_{tag}.json", elim_d),
            (f"ideal_{tag}.json", ideal_d),
            (f"find_{tag}.json", find_d),
        ):
            if payload is None:
                continue
            ext = _extract_lambda_from_json(payload)
            if ext is not None:
                chosen = ext
                chosen_file = fname
                break

        if chosen is None:
            continue

        # Prefer sign_matrix/inactive_rows from ideal_d or elim_d if missing in cert/global
        sign_matrix = chosen["sign_matrix"]
        inactive_rows = chosen["inactive_rows"]
        for payload in (ideal_d, elim_d, global_d, cert_d):
            if isinstance(payload, dict):
                if sign_matrix is None and isinstance(payload.get("sign_matrix"), list):
                    sign_matrix = payload["sign_matrix"]
                if inactive_rows is None and isinstance(payload.get("inactive_rows"), list):
                    inactive_rows = payload["inactive_rows"]

        geom = analyze_sign_matrix(sign_matrix, inactive_rows)

        # Extract find_opt clusters & hit counts if present
        clusters = []
        restarts = None
        hits_str = "-"
        if isinstance(find_d, dict) and isinstance(find_d.get("candidates"), list):
            restarts = (find_d.get("search_meta") or {}).get("restarts")
            for c in find_d["candidates"]:
                if c.get("lambda_float") is not None:
                    clusters.append({
                        "candidate_id": int(c.get("candidate_id", len(clusters))),
                        "hit_count": int(c.get("hit_count", 0)),
                        "lambda_float": float(c["lambda_float"]),
                        "M_float": float(c.get("M_float", 0.0)),
                        "ortho_residual": float(c.get("ortho_residual", 0.0)),
                    })
            if clusters and restarts:
                hits_str = f"{clusters[0]['hit_count']}/{restarts}"

        records[(m, n)] = {
            "m": m,
            "n": n,
            "source": source_label,
            "file": str(rdir / chosen_file),
            "status": chosen["status"],
            "lam_dec": chosen["lam_dec"],
            "l_dec": chosen["l_dec"],
            "deg_k": chosen["deg_k"],
            "cert_type": chosen["cert_type"],
            "geom": geom,
            "restarts": restarts,
            "hits": hits_str,
            "clusters": clusters,
        }

    return records


# ---------------------------------------------------------------------------
# Forensic cluster diagnosis (basin trap vs. double-precision stalling)
# ---------------------------------------------------------------------------

def diagnose_discrepancy(old_rec, new_rec, global_rec=None):
    """
    Classify a significant difference between old (ResultsCombined.txt) and new
    (Local/ or Global/) using find_opt.py cluster spectra and analytic bounds.
    """
    m, n = old_rec["m"], old_rec["n"]
    q, r = divmod(n, m)
    old_lam = float(old_rec["lam_dec"])
    new_lam = float(new_rec["lam_dec"])
    dlam = new_lam - old_lam
    dl = float(new_rec["l_dec"] - old_rec["l_dec"])
    clusters = new_rec.get("clusters") or []
    restarts = new_rec.get("restarts")

    # Check analytic witness & Global/ confirmation
    w_lam, w_lbl = analytic_witness_lower_bound(m, n)
    w_lam_f = float(w_lam) if w_lam is not None else None

    if dlam < 0:
        # Old > New: new local run missed a higher basin
        detail_parts = []
        if global_rec is not None and abs(float(global_rec["lam_dec"]) - old_lam) < 1e-8:
            detail_parts.append(f"Old matches EXACT_GLOBAL_PROVEN ({global_rec['status']})")
        elif w_lam_f is not None and abs(w_lam_f - old_lam) < 1e-7:
            detail_parts.append(f"Old matches analytic {w_lbl}")
        if new_rec.get("geom"):
            detail_parts.append(f"Local trapped in nnz=({new_rec['geom']['row_nnz']}) hits={new_rec['hits']}")
        return {
            "winner": "OLD",
            "category": "LOCAL_BASIN_TRAP",
            "detail": "; ".join(detail_parts) or "Old value strictly higher than Local/ discovery.",
            "matched_cluster": None,
        }

    # New > Old: check whether old_lam matches a distinct suboptimal cluster in find_opt.py
    subopt_clusters = [
        c for c in clusters
        if abs(c["lambda_float"] - new_lam) > max(1e-8, 0.05 * abs(dlam))
    ]
    nearest_sub = None
    if subopt_clusters:
        nearest_sub = min(subopt_clusters, key=lambda c: abs(c["lambda_float"] - old_lam))

    if nearest_sub is not None:
        gap_to_sub = abs(old_lam - nearest_sub["lambda_float"])
        # Match if old_lam sits very close to a distinct suboptimal cluster
        if gap_to_sub <= max(2e-7, 0.20 * abs(dlam)):
            hit_tag = f"{nearest_sub['hit_count']}/{restarts}" if restarts else str(nearest_sub["hit_count"])
            return {
                "winner": "NEW",
                "category": "DISTINCT_SUBOPT_BASIN",
                "detail": (
                    f"Old matches suboptimal cluster cand#{nearest_sub['candidate_id']} "
                    f"(lam={nearest_sub['lambda_float']:.10f}, hits={hit_tag}, "
                    f"|old-cand|={gap_to_sub:.2e}); New hits={new_rec['hits']}"
                    + (f" nnz=({new_rec['geom']['row_nnz']})" if new_rec.get("geom") else "")
                ),
                "matched_cluster": nearest_sub,
            }

    # No matching suboptimal cluster -> likely double-precision l1-kink stalling
    # (or an unseen suboptimal basin if |dlam| is large)
    sub_hint = ""
    if nearest_sub is not None:
        gap_to_sub = abs(old_lam - nearest_sub["lambda_float"])
        sub_hint = (
            f" (nearest subopt cand#{nearest_sub['candidate_id']} at "
            f"lam={nearest_sub['lambda_float']:.10f}, gap={gap_to_sub:.2e})"
        )
    elif clusters:
        sub_hint = f" (only {len(clusters)} cluster(s) in find_opt, none near old)"

    if abs(dlam) <= 5e-6 and old_rec.get("frac_digits", 0) < 40:
        cat = "OLD_DP_KINK_STALL"
        msg = (
            f"No suboptimal cluster matches old lam={old_lam:.10f}; gap dlam=+{dlam:.3e} "
            f"below {new_rec['status']} sharp vertex{sub_hint}"
        )
    else:
        cat = "NEW_HIGHER_BASIN"
        msg = (
            f"New strictly beats old by dlam=+{dlam:.3e} (dl=+{dl:.3e}); "
            f"old basin not among top find_opt clusters{sub_hint}"
        )

    return {
        "winner": "NEW",
        "category": cat,
        "detail": msg,
        "matched_cluster": None,
    }


# ---------------------------------------------------------------------------
def audit_table_invariants(table, table_name, tol_l=Decimal("1e-8"), m_filter=None, n_max=None):
    """
    Run all exact mathematical invariant checks on `table` (dict[(m, n)] -> rec).
    Returns a dict of violation lists keyed by invariant code.
    """
    violations = {
        "I1_MONOTONICITY": [],
        "I2_FLOOR_OR_TRACE": [],
        "I3_FORWARD_PEELING": [],
        "I3_REVERSE_PEELING": [],
        "I4_DIRECT_SUM_BELOW": [],
        "I4_DIRECT_SUM_ABOVE": [],
        "I5_ANALYTIC_WITNESS": [],
    }

    keys_all = sorted(table.keys())
    keys = [
        k for k in keys_all
        if (m_filter is None or k[0] in m_filter) and (n_max is None or k[1] <= n_max)
    ]
    by_m = defaultdict(list)
    for m, n in keys:
        by_m[m].append(n)

    # [I1] Strict n-monotonicity within each fixed m
    for m, ns in sorted(by_m.items()):
        ns_sorted = sorted(ns)
        for idx in range(1, len(ns_sorted)):
            n_prev = ns_sorted[idx - 1]
            n_cur = ns_sorted[idx]
            l_prev = table[(m, n_prev)]["l_dec"]
            l_cur = table[(m, n_cur)]["l_dec"]
            if l_cur <= l_prev:
                violations["I1_MONOTONICITY"].append({
                    "m": m,
                    "n": n_cur,
                    "n_prev": n_prev,
                    "l_cur": float(l_cur),
                    "l_prev": float(l_prev),
                    "diff_l": float(l_cur - l_prev),
                    "source": table[(m, n_cur)].get("source"),
                })

    # [I2] Integer floor (q < lambda < n/m for r > 0; lambda == q for r == 0)
    for m, n in keys:
        rec = table[(m, n)]
        q, r = divmod(n, m)
        l_cur = rec["l_dec"]
        lam_cur = rec["lam_dec"]
        q_dec = Decimal(q)
        sqrt_q = q_dec.sqrt()
        trace_ub = Decimal(n) / Decimal(m)
        sqrt_ub = trace_ub.sqrt()

        if r == 0:
            diff_l = l_cur - sqrt_q
            if abs(diff_l) > tol_l:
                violations["I2_FLOOR_OR_TRACE"].append({
                    "m": m,
                    "n": n,
                    "kind": "DIVISIBLE_NOT_EXACT_SQRT_Q",
                    "l_cur": float(l_cur),
                    "expected_l": float(sqrt_q),
                    "diff_l": float(diff_l),
                    "source": rec.get("source"),
                })
        else:
            if l_cur <= sqrt_q:
                violations["I2_FLOOR_OR_TRACE"].append({
                    "m": m,
                    "n": n,
                    "kind": "BELOW_OR_ON_INTEGER_FLOOR",
                    "l_cur": float(l_cur),
                    "floor_l": float(sqrt_q),
                    "diff_l": float(l_cur - sqrt_q),
                    "source": rec.get("source"),
                })
            elif l_cur > sqrt_ub + tol_l:
                violations["I2_FLOOR_OR_TRACE"].append({
                    "m": m,
                    "n": n,
                    "kind": "EXCEEDS_TRACE_UPPER_BOUND",
                    "l_cur": float(l_cur),
                    "ub_l": float(sqrt_ub),
                    "diff_l": float(l_cur - sqrt_ub),
                    "source": rec.get("source"),
                })

    # [I3] Forward pure-row peeling: lambda(m, n) >= lambda(m, n - m) + 1
    for m, n in keys:
        n_prev = n - m
        if (m, n_prev) not in table:
            continue
        rec_cur = table[(m, n)]
        rec_prev = table[(m, n_prev)]
        peel_lam = rec_prev["lam_dec"] + Decimal(1)
        peel_l = peel_lam.sqrt()
        diff_l = rec_cur["l_dec"] - peel_l
        if diff_l < -tol_l:
            violations["I3_FORWARD_PEELING"].append({
                "m": m,
                "n": n,
                "from_n": n_prev,
                "l_cur": float(rec_cur["l_dec"]),
                "peel_l": float(peel_l),
                "diff_l": float(diff_l),
                "diff_lam": float(rec_cur["lam_dec"] - peel_lam),
                "source": rec_cur.get("source"),
            })

    # [I3-Rev] Reverse pure-row peeling (requires known all-active sign_matrix with min_pure >= 1)
    # Deduplicate by (m, n_back), keeping the tightest / closest witness and counting confirmations.
    rev_best = {}
    for m, n in keys_all:
        rec = table[(m, n)]
        geom = rec.get("geom")
        if not geom or geom.get("num_inactive", 1) != 0:
            continue
        min_p = int(geom.get("min_pure", 0))
        if min_p < 1:
            continue
        for step_t in range(1, min_p + 1):
            n_back = n - step_t * m
            if n_back < m:
                break
            if m_filter is not None and m not in m_filter:
                continue
            if n_max is not None and n_back > n_max:
                continue
            if (m, n_back) not in table:
                continue
            rec_back = table[(m, n_back)]
            rev_lam = rec["lam_dec"] - Decimal(step_t)
            if rev_lam <= 0:
                continue
            rev_l = rev_lam.sqrt()
            diff_l = rec_back["l_dec"] - rev_l
            if diff_l < -tol_l:
                entry = {
                    "m": m,
                    "n": n_back,
                    "from_n": n,
                    "peel_steps": step_t,
                    "min_pure_at_from": min_p,
                    "l_cur": float(rec_back["l_dec"]),
                    "rev_l": float(rev_l),
                    "diff_l": float(diff_l),
                    "diff_lam": float(rec_back["lam_dec"] - rev_lam),
                    "source": rec_back.get("source"),
                    "witness_count": 1,
                }
                bkey = (m, n_back)
                if bkey not in rev_best:
                    rev_best[bkey] = entry
                else:
                    prev = rev_best[bkey]
                    cnt = prev["witness_count"] + 1
                    # Keep the strongest violation (most negative diff_l), breaking ties by closest step_t
                    if (entry["diff_l"] < prev["diff_l"] - 1e-12) or (
                        abs(entry["diff_l"] - prev["diff_l"]) <= 1e-12
                        and entry["peel_steps"] < prev["peel_steps"]
                    ):
                        entry["witness_count"] = cnt
                        rev_best[bkey] = entry
                    else:
                        prev["witness_count"] = cnt
    violations["I3_REVERSE_PEELING"] = [rev_best[k] for k in sorted(rev_best)]

    # [I4] Direct-sum floor: for every divisor c > 1 of gcd(m, n), l(m, n) >= l(m/c, n/c)
    for m, n in keys:
        g = math.gcd(m, n)
        if g <= 1:
            continue
        rec_cur = table[(m, n)]
        # Check against all proper reduced copies (m/c, n/c) present in full table
        for c in range(2, g + 1):
            if g % c != 0:
                continue
            m0, n0 = m // c, n // c
            if (m0, n0) not in table:
                continue
            rec_sub = table[(m0, n0)]
            diff_l = rec_cur["l_dec"] - rec_sub["l_dec"]
            if diff_l < -tol_l:
                violations["I4_DIRECT_SUM_BELOW"].append({
                    "m": m,
                    "n": n,
                    "sub_m": m0,
                    "sub_n": n0,
                    "factor": c,
                    "l_cur": float(rec_cur["l_dec"]),
                    "sub_l": float(rec_sub["l_dec"]),
                    "diff_l": float(diff_l),
                    "diff_lam": float(rec_cur["lam_dec"] - rec_sub["lam_dec"]),
                    "source": rec_cur.get("source"),
                })
            elif diff_l > tol_l:
                # Could happen if (m0, n0) itself was trapped in a decoy, OR if scale-invariance broke
                violations["I4_DIRECT_SUM_ABOVE"].append({
                    "m": m,
                    "n": n,
                    "sub_m": m0,
                    "sub_n": n0,
                    "factor": c,
                    "l_cur": float(rec_cur["l_dec"]),
                    "sub_l": float(rec_sub["l_dec"]),
                    "diff_l": float(diff_l),
                    "diff_lam": float(rec_cur["lam_dec"] - rec_sub["lam_dec"]),
                    "source": rec_cur.get("source"),
                })

    # [I5] Exact analytic witness lower bounds (Hub-Stars & m=5 Path-P5)
    for m, n in keys:
        rec = table[(m, n)]
        w_lam, w_lbl = analytic_witness_lower_bound(m, n)
        if w_lam is None:
            continue
        w_l = w_lam.sqrt()
        diff_l = rec["l_dec"] - w_l
        if diff_l < -tol_l:
            violations["I5_ANALYTIC_WITNESS"].append({
                "m": m,
                "n": n,
                "witness": w_lbl,
                "l_cur": float(rec["l_dec"]),
                "witness_l": float(w_l),
                "diff_l": float(diff_l),
                "diff_lam": float(rec["lam_dec"] - w_lam),
                "source": rec.get("source"),
            })

    return {
        "table_name": table_name,
        "entries_audited": len(keys),
        "counts": {k: len(v) for k, v in violations.items()},
        "violations": violations,
    }


# ---------------------------------------------------------------------------
# Report formatting
# ---------------------------------------------------------------------------

def _fmt_invariants_section(audit_res, max_per_kind=25):
    lines = []
    name = audit_res["table_name"]
    cnts = audit_res["counts"]
    total_bad = (
        cnts["I1_MONOTONICITY"]
        + cnts["I2_FLOOR_OR_TRACE"]
        + cnts["I3_FORWARD_PEELING"]
        + cnts["I3_REVERSE_PEELING"]
        + cnts["I4_DIRECT_SUM_BELOW"]
        + cnts["I5_ANALYTIC_WITNESS"]
    )
    lines.append("=" * 112)
    lines.append(
        f"INVARIANT AUDIT: {name} ({audit_res['entries_audited']} entries) | "
        f"total violations = {total_bad}"
    )
    lines.append("=" * 112)
    lines.append(
        f"  [I1] n-monotonicity       : {cnts['I1_MONOTONICITY']}\n"
        f"  [I2] floor / trace bound  : {cnts['I2_FLOOR_OR_TRACE']}\n"
        f"  [I3] forward peeling      : {cnts['I3_FORWARD_PEELING']}\n"
        f"  [I3] reverse peeling      : {cnts['I3_REVERSE_PEELING']}\n"
        f"  [I4] direct-sum floor (<) : {cnts['I4_DIRECT_SUM_BELOW']}  "
        f"(info: composite > reduced sub-block: {cnts['I4_DIRECT_SUM_ABOVE']})\n"
        f"  [I5] analytic witness (<) : {cnts['I5_ANALYTIC_WITNESS']}"
    )

    v = audit_res["violations"]

    def _emit_list(title, items, formatter):
        if not items:
            return
        lines.append(f"\n  --- {title} ({len(items)}) ---")
        for it in items[:max_per_kind]:
            lines.append("    " + formatter(it))
        if len(items) > max_per_kind:
            lines.append(f"    ... ({len(items) - max_per_kind} more omitted; use --max-violations to expand)")

    _emit_list(
        "[I1] n-Monotonicity Violations",
        v["I1_MONOTONICITY"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) l={x['l_cur']:.12f} <= "
            f"({x['m']:2d},{x['n_prev']:3d}) l={x['l_prev']:.12f}  "
            f"(dl={x['diff_l']:+.3e}) [{x['source']}]"
        ),
    )
    _emit_list(
        "[I2] Integer Floor / Trace Bound Violations",
        v["I2_FLOOR_OR_TRACE"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) {x['kind']} l={x['l_cur']:.12f}  "
            f"(dl={x['diff_l']:+.3e}) [{x['source']}]"
        ),
    )
    _emit_list(
        "[I3] Forward Pure-Row Peeling Violations (lambda(m,n) < lambda(m,n-m) + 1)",
        v["I3_FORWARD_PEELING"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) l={x['l_cur']:.12f} < "
            f"peel({x['m']},{x['from_n']})+1 l={x['peel_l']:.12f}  "
            f"(dl={x['diff_l']:+.3e}, dlam={x['diff_lam']:+.3e}) [{x['source']}]"
        ),
    )
    _emit_list(
        "[I3] Reverse Pure-Row Peeling Violations (min p_k >= t at n+t*m)",
        v["I3_REVERSE_PEELING"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) l={x['l_cur']:.12f} < "
            f"rev_peel({x['m']},{x['from_n']})-{x['peel_steps']} l={x['rev_l']:.12f}  "
            f"(dl={x['diff_l']:+.3e}, dlam={x['diff_lam']:+.3e}, min_p={x['min_pure_at_from']}, "
            f"witnesses={x.get('witness_count', 1)}) [{x['source']}]"
        ),
    )
    _emit_list(
        "[I4] Direct-Sum Floor Violations (l(m,n) < l(m/c, n/c))",
        v["I4_DIRECT_SUM_BELOW"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) l={x['l_cur']:.12f} < "
            f"({x['sub_m']},{x['sub_n']})^(x{x['factor']}) l={x['sub_l']:.12f}  "
            f"(dl={x['diff_l']:+.3e}, dlam={x['diff_lam']:+.3e}) [{x['source']}]"
        ),
    )
    _emit_list(
        "[I4-INFO] Composite > Reduced Sub-Block (sub-block decoy OR scale-invariance candidate)",
        v["I4_DIRECT_SUM_ABOVE"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) l={x['l_cur']:.12f} > "
            f"({x['sub_m']},{x['sub_n']})^(x{x['factor']}) l={x['sub_l']:.12f}  "
            f"(dl={x['diff_l']:+.3e}, dlam={x['diff_lam']:+.3e}) [{x['source']}]"
        ),
    )
    _emit_list(
        "[I5] Below Exact Analytic Witness Lower Bound",
        v["I5_ANALYTIC_WITNESS"],
        lambda x: (
            f"({x['m']:2d},{x['n']:3d}) l={x['l_cur']:.12f} < "
            f"{x['witness']} l={x['witness_l']:.12f}  "
            f"(dl={x['diff_l']:+.3e}, dlam={x['diff_lam']:+.3e}) [{x['source']}]"
        ),
    )
    lines.append("")
    return "\n".join(lines)


def format_cross_comparison(comparisons, sig_tol):
    lines = [
        "=" * 112,
        f"CROSS-SOURCE COMPARISON: ResultsCombined.txt vs Local/ & Global/ (threshold |dl| > {sig_tol:.1e})",
        "=" * 112,
    ]
    n_tot = len(comparisons)
    sig = [c for c in comparisons if abs(c["dl"]) > float(sig_tol)]
    sub = [c for c in comparisons if abs(c["dl"]) <= float(sig_tol)]
    sub_max = max((abs(c["dl"]) for c in sub), default=0.0)

    lines.append(
        f"  Overlapping (m, n) pairs : {n_tot}\n"
        f"  Within |dl| <= {sig_tol:.1e}   : {len(sub)} (max sub-threshold |dl| = {sub_max:.3e})\n"
        f"  Significant (|dl| > tol) : {len(sig)}"
    )

    if sig:
        lines.append("")
        lines.append(
            f"  {'(m,n)':>7s} {'(q,r)':>6s} {'winner':<6s} {'category':<22s} "
            f"{'old_lam':>15s} {'new_lam':>15s} {'dl=new-old':>12s} {'dlam':>12s}"
        )
        lines.append("  " + "-" * 106)
        for c in sig:
            mn = f"({c['m']},{c['n']})"
            qr = f"({c['q']},{c['r']})"
            diag = c["diagnosis"]
            lines.append(
                f"  {mn:>7s} {qr:>6s} {diag['winner']:<6s} {diag['category']:<22s} "
                f"{c['old_lam']:15.10f} {c['new_lam']:15.10f} {c['dl']:+12.3e} {c['dlam']:+12.3e}"
            )
            lines.append(f"      -> {diag['detail']}")

    # Show top 5 largest sub-threshold diffs as a sanity check on the noise floor
    if sub:
        top_sub = sorted(sub, key=lambda x: -abs(x["dl"]))[:5]
        lines.append("\n  --- Top 5 Sub-Threshold Differences (Double-Precision Noise Floor Check) ---")
        for c in top_sub:
            if abs(c["dl"]) == 0.0:
                continue
            lines.append(
                f"    ({c['m']:2d},{c['n']:3d}) [q={c['q']:2d},r={c['r']}]  "
                f"dl={c['dl']:+.3e}  dlam={c['dlam']:+.3e}  "
                f"(old={c['old_status']}, new={c['new_status']})"
            )

    lines.append("")
    return "\n".join(lines)


def format_family_delta_view(merged_table, m_list):
    """Print Delta = lambda - q trajectories grouped by (m, r) for requested m values."""
    lines = [
        "=" * 112,
        f"MERGED BEST-OF-ALL-SOURCES DELTA TRAJECTORIES: Delta(m, q, r) = lambda - q (m in {m_list})",
        "=" * 112,
    ]
    for m in m_list:
        by_r = defaultdict(list)
        for (mm, n), rec in sorted(merged_table.items()):
            if mm == m:
                q, r = divmod(n, m)
                by_r[r].append((q, n, rec))
        if not by_r:
            continue
        lines.append(f"\n  === m = {m} ===")
        for r in sorted(by_r):
            if r == 0:
                qs = [q for q, _, _ in by_r[0]]
                lines.append(f"    r = 0 (m|n): q in [{min(qs)}..{max(qs)}] ({len(qs)} entries) -> Delta = 0 exactly")
                continue
            entries = []
            for q, n, rec in by_r[r]:
                delta = float(rec["lam_dec"] - Decimal(q))
                src_tag = {"Global": "G", "Local": "L", "ResultsCombined": "H"}.get(rec["source"], "?")
                nnz = f"({rec['geom']['row_nnz']})" if rec.get("geom") else ""
                entries.append(f"q={q}[n={n}]:{delta:.9f}[{src_tag}]{nnz}")
            lines.append(f"    r = {r} (gcd={math.gcd(m, r)}):")
            # Wrap 3 per line for clean readability
            for i in range(0, len(entries), 3):
                lines.append("      " + "  |  ".join(entries[i : i + 3]))
    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# Main CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Audit ResultsCombined.txt, Local/, and Global/ against the four exact "
            "Generalized Prince Rupert invariants + forensic find_opt cluster checks."
        )
    )
    parser.add_argument(
        "--results", default="ResultsCombined.txt",
        help="Path to historical ResultsCombined.txt file (default: ResultsCombined.txt).",
    )
    parser.add_argument(
        "--local-dir", default="Local",
        help="Directory containing Local/rupert_MMM_NNN/ workspaces (default: Local).",
    )
    parser.add_argument(
        "--global-dir", default="Global",
        help="Directory containing Global/rupert_MMM_NNN/ workspaces (default: Global).",
    )
    parser.add_argument(
        "--sig-tol", type=float, default=1e-8,
        help="Significance threshold in |Delta l| for cross-source comparison (default: 1e-8).",
    )
    parser.add_argument(
        "--inv-tol", type=float, default=1e-8,
        help="Tolerance in |Delta l| for invariant violation reporting (default: 1e-8).",
    )
    parser.add_argument(
        "--m", dest="m_filter", type=int, nargs="+", default=None,
        help="Optional list of m values to restrict invariant & comparison reporting.",
    )
    parser.add_argument(
        "--m-range", type=int, nargs=2, metavar=("M_MIN", "M_MAX"), default=None,
        help="Optional inclusive range [M_MIN, M_MAX] of m values to audit.",
    )
    parser.add_argument(
        "--n-max", type=int, default=None,
        help="Optional upper bound n <= N_MAX for invariant & comparison reporting.",
    )
    parser.add_argument(
        "--max-violations", type=int, default=25,
        help="Max violations printed per invariant category (default: 25).",
    )
    parser.add_argument(
        "--show-families", type=int, nargs="+", default=None,
        help="Optional list of m values for which to print Delta(m, q, r) family trajectories.",
    )
    parser.add_argument(
        "--out-txt", default=None,
        help="Optional path to save the full text audit report.",
    )
    parser.add_argument(
        "--out-json", default=None,
        help="Optional path to save the structured JSON audit report.",
    )
    args = parser.parse_args()

    sig_tol_dec = _dec(args.sig_tol)
    inv_tol_dec = _dec(args.inv_tol)
    m_filter = None
    if args.m_filter or args.m_range:
        m_filter = set(args.m_filter or [])
        if args.m_range:
            m_filter.update(range(args.m_range[0], args.m_range[1] + 1))

    hist_tbl = load_results_combined(args.results)
    global_tbl = load_workspace_dir(args.global_dir, "Global")
    local_tbl = load_workspace_dir(args.local_dir, "Local")

    # Build combined "new" table (Global takes precedence over Local where both exist)
    new_tbl = dict(local_tbl)
    for k, rec in global_tbl.items():
        if k not in new_tbl or rec["lam_dec"] >= new_tbl[k]["lam_dec"] - Decimal("1e-12"):
            # Preserve Local find_opt clusters & geom if Global didn't carry them
            merged_rec = dict(rec)
            if k in local_tbl:
                if not merged_rec.get("clusters"):
                    merged_rec["clusters"] = local_tbl[k].get("clusters", [])
                    merged_rec["restarts"] = local_tbl[k].get("restarts")
                    merged_rec["hits"] = local_tbl[k].get("hits", "-")
                if not merged_rec.get("geom"):
                    merged_rec["geom"] = local_tbl[k].get("geom")
            new_tbl[k] = merged_rec

    # Build merged best-of-all-sources table (strictly keeping highest verified l)
    all_keys = sorted(set(hist_tbl.keys()) | set(local_tbl.keys()) | set(global_tbl.keys()))
    merged_tbl = {}
    for k in all_keys:
        cands = []
        if k in global_tbl:
            cands.append((0, global_tbl[k]))
        if k in local_tbl:
            cands.append((1, local_tbl[k]))
        if k in hist_tbl:
            cands.append((2, hist_tbl[k]))
        # Choose highest l_dec (ties broken by Global > Local > ResultsCombined)
        best_rec = None
        for prio, r_obj in cands:
            if best_rec is None:
                best_rec = (prio, r_obj)
            else:
                if r_obj["l_dec"] > best_rec[1]["l_dec"] + Decimal("1e-12"):
                    best_rec = (prio, r_obj)
                elif abs(r_obj["l_dec"] - best_rec[1]["l_dec"]) <= Decimal("1e-12") and prio < best_rec[0]:
                    best_rec = (prio, r_obj)
        chosen = dict(best_rec[1])
        # Carry geometry from Local/Global if available and matching value
        for src_tbl in (global_tbl, local_tbl):
            if k in src_tbl and src_tbl[k].get("geom") and abs(src_tbl[k]["l_dec"] - chosen["l_dec"]) <= Decimal("1e-9"):
                chosen["geom"] = src_tbl[k]["geom"]
                break
        merged_tbl[k] = chosen

    # Cross-source comparison: ResultsCombined vs Local/ (and noting Global/)
    comparisons = []
    if hist_tbl and new_tbl:
        overlap = sorted(set(hist_tbl.keys()) & set(new_tbl.keys()))
        if m_filter is not None:
            overlap = [k for k in overlap if k[0] in m_filter]
        if args.n_max is not None:
            overlap = [k for k in overlap if k[1] <= args.n_max]
        for k in overlap:
            m, n = k
            q, r = divmod(n, m)
            old_r = hist_tbl[k]
            # Compare against Local directly when present (so we catch Local traps like (3,10) & (4,29)),
            # falling back to Global if Local doesn't have it.
            cmp_new = local_tbl[k] if k in local_tbl else new_tbl[k]
            glob_r = global_tbl.get(k)
            dl = float(cmp_new["l_dec"] - old_r["l_dec"])
            dlam = float(cmp_new["lam_dec"] - old_r["lam_dec"])
            diag = (
                diagnose_discrepancy(old_r, cmp_new, global_rec=glob_r)
                if abs(dl) > args.sig_tol
                else None
            )
            comparisons.append({
                "m": m,
                "n": n,
                "q": q,
                "r": r,
                "old_l": float(old_r["l_dec"]),
                "old_lam": float(old_r["lam_dec"]),
                "old_status": old_r["status"],
                "new_l": float(cmp_new["l_dec"]),
                "new_lam": float(cmp_new["lam_dec"]),
                "new_status": cmp_new["status"],
                "new_source": cmp_new["source"],
                "dl": dl,
                "dlam": dlam,
                "diagnosis": diag,
            })

    # Run invariant audits
    audits = []
    if local_tbl:
        audits.append(
            audit_table_invariants(local_tbl, f"Local ({args.local_dir})", inv_tol_dec, m_filter, args.n_max)
        )
    if global_tbl:
        audits.append(
            audit_table_invariants(global_tbl, f"Global ({args.global_dir})", inv_tol_dec, m_filter, args.n_max)
        )
    if hist_tbl:
        audits.append(
            audit_table_invariants(hist_tbl, f"ResultsCombined ({args.results})", inv_tol_dec, m_filter, args.n_max)
        )
    if merged_tbl:
        audits.append(
            audit_table_invariants(merged_tbl, "Merged Best-of-All-Sources", inv_tol_dec, m_filter, args.n_max)
        )

    # Assemble text report
    report_parts = [
        "=" * 112,
        "GENERALIZED PRINCE RUPERT TABLE & INVARIANT AUDIT REPORT",
        "=" * 112,
        f"  Loaded ResultsCombined : {len(hist_tbl):4d} entries ({args.results})\n"
        f"  Loaded Global/         : {len(global_tbl):4d} entries ({args.global_dir})\n"
        f"  Loaded Local/          : {len(local_tbl):4d} entries ({args.local_dir})\n"
        f"  Merged unique (m, n)   : {len(merged_tbl):4d} entries\n"
        f"  Tolerances             : sig_tol={args.sig_tol:.1e}, inv_tol={args.inv_tol:.1e}"
        + (f" | m_filter={min(m_filter)}..{max(m_filter)} ({len(m_filter)})" if m_filter else "")
        + (f" | n_max={args.n_max}" if args.n_max is not None else ""),
        "",
    ]

    if comparisons:
        report_parts.append(format_cross_comparison(comparisons, sig_tol_dec))

    for aud in audits:
        report_parts.append(_fmt_invariants_section(aud, max_per_kind=args.max_violations))

    if args.show_families:
        report_parts.append(format_family_delta_view(merged_tbl, args.show_families))

    report_text = "\n".join(report_parts)
    sys.stdout.write(report_text)

    if args.out_txt:
        Path(args.out_txt).write_text(report_text, encoding="utf-8")
        print(f"[audit_table] Wrote text report -> {args.out_txt}", file=sys.stderr)

    if args.out_json:
        json_payload = {
            "counts_loaded": {
                "results_combined": len(hist_tbl),
                "global": len(global_tbl),
                "local": len(local_tbl),
                "merged": len(merged_tbl),
            },
            "sig_tol": args.sig_tol,
            "inv_tol": args.inv_tol,
            "m_filter": sorted(m_filter) if m_filter else None,
            "significant_comparisons": [c for c in comparisons if abs(c["dl"]) > args.sig_tol],
            "audits": audits,
        }
        Path(args.out_json).write_text(json.dumps(json_payload, indent=2) + "\n", encoding="utf-8")
        print(f"[audit_table] Wrote JSON report -> {args.out_json}", file=sys.stderr)


if __name__ == "__main__":
    main()