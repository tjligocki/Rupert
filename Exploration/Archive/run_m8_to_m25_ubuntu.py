#!/usr/bin/env python3
"""
run_m8_to_m25_ubuntu.py — Dynamic 36-core Ubuntu AMD campaign scheduler for
systematic Layer 1 exploration and 100-dps unreduced certification across
8 <= m <= 25, m < n <= 50 on `spencer`.

Built specifically around the upgraded Phase C stack:
  - `find_opt.py`      : Riemannian smooth-max L-BFGS + exact dimensionless
                         Tangent-SLP with quadratic Newton-SLP Stiefel restoration
  - `build_ideal.py`   : Zero-assumption active-set extraction
  - `certify.py`       : Reduced-space critical-cone 100-dps local certifier
  - `seed_crystals.py` : Automatic post-wave DirectSum lifting of newly
                         certified coprime base pairs into composite multiples
  - `audit_table.py`   : Automatic post-wave 5-invariant audit ([I1]-[I5])

Key design principles:
  1. Dynamic, self-aware target selection (zero stale hardcoded lists):
     - Scans `Local/`, `Global/`, and `ResultsCombinedOrig.txt` at startup.
     - Skips already-certified workspaces (preserving all 578 clean entries,
       including seeded analytic records like Spider(9, r=4)) UNLESS an
       existing workspace sits strictly below `ResultsCombinedOrig.txt` (e.g.,
       automatically detects and repairs `(9, 25)`).
     - Focuses numerical search on coprime pairs (gcd(m, n) == 1) by default
       (since Rational Scale-Invariance holds 830/830) and automatically lifts
       newly certified coprime bases into composite pairs via `seed_crystals.py`.
  2. Clean waves for incremental runs on `spencer`:
     - `--wave repairs` : Targeted ~35-45 coprime cases that clear ALL
                          remaining historical violations ([I1]-[I4]) and
                          repair `(9, 25)` (~20-45 min on 36 cores).
     - `--wave m8-12`   : Complete remaining coprime frontier for m = 8..12
                          (unlocks all composite lifts for m = 16..25).
     - `--wave m13-18`  : Complete remaining coprime frontier for m = 13..18.
     - `--wave m19-25`  : Complete remaining coprime frontier for m = 19..25.
     - `--wave all`     : Complete remaining coprime frontier for m = 8..25.
  3. High 36-core utilization with zero race conditions:
     - Groups targets by disjoint `(m, r)` residue streams, running each stream
       in strictly ascending `n` order (preserving live Lemma 1 forward peeling).
     - Runs multiple streams concurrently under a strict `--cores` budget
       (default 36), LPT-scheduled with end-of-queue core boosting so single-core
       `certify.py` stages never leave the host idle.
     - Pins all 7 BLAS/OpenMP/AMD BLIS thread variables to 1 per worker.
  4. Epistemic safety & anti-regression guards:
     - Tracks exact Lemma 1 peeling floor `local(m, n - m) + 1` and historical
       floor; escalates adaptive restart batches whenever below floor, low hits,
       or recent improvement.
     - Never overwrites an existing strictly higher certified `Local/` workspace.
     - Backs up any upgraded workspace into `backup_pre_m8_25/` before writing.
     - Keeps blind hit counts 100% honest; if blind search still falls below the
       known peeling floor `(m, n - m) + 1`, falls back to polishing & certifying
       the peeled matrix `U(m, n - m) (+) I_m` tagged `seeded_peel=True, hit_count=0`.

Usage (in tcsh or bash on spencer):
  chmod +x run_m8_to_m25_ubuntu.py
  python3 -m py_compile run_m8_to_m25_ubuntu.py

  # 1. Dry-run preview of Wave 1 (clears all 59 remaining historical violations):
  ./run_m8_to_m25_ubuntu.py --wave repairs --dry-run

  # 2. Launch Wave 1 in background on 36 cores:
  nohup ./run_m8_to_m25_ubuntu.py --wave repairs --cores 36 >& run_m8_25_repairs.log &
  tail -f run_m8_25_repairs.log

  # 3. Follow up with full m=8..12, m=13..18, and m=19..25 waves:
  nohup ./run_m8_to_m25_ubuntu.py --wave m8-12  --cores 36 >& run_m8_12.log &
  nohup ./run_m8_to_m25_ubuntu.py --wave m13-18 --cores 36 >& run_m13_18.log &
  nohup ./run_m8_to_m25_ubuntu.py --wave m19-25 --cores 36 >& run_m19_25.log &
"""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from datetime import datetime
from decimal import Decimal, InvalidOperation, getcontext
import json
import math
import os
from pathlib import Path
import shutil
import signal
import socket
import subprocess
import sys
import tempfile
import threading
import time

getcontext().prec = 120


# ---------------------------------------------------------------------------
# Environment, timestamps, and host CPU diagnostics
# ---------------------------------------------------------------------------

def now_stamp():
    """Return local timestamp string with timezone."""
    return datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %Z")


def build_pinned_env():
    """Pin all BLAS/OpenMP/BLIS libraries to 1 thread per worker process."""
    env = os.environ.copy()
    for var in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "BLIS_NUM_THREADS",
        "GOTO_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
    ):
        env[var] = "1"
    env["OMP_PROC_BIND"] = "false"
    env["PYTHONUNBUFFERED"] = "1"
    return env


def collect_cpu_summary():
    """Collect concise lscpu lines when available (never raises)."""
    lscpu_bin = shutil.which("lscpu")
    if not lscpu_bin:
        return []
    keep_prefixes = (
        "Model name:",
        "CPU(s):",
        "Thread(s) per core:",
        "Core(s) per socket:",
        "Socket(s):",
        "NUMA node(s):",
    )
    try:
        proc = subprocess.run([lscpu_bin], text=True, capture_output=True, timeout=5, check=False)
        if proc.returncode != 0:
            return []
        return [ln for ln in proc.stdout.splitlines() if ln.strip().startswith(keep_prefixes)]
    except Exception:
        return []


# ---------------------------------------------------------------------------
# Data loading: Local/, Global/, and ResultsCombinedOrig.txt
# ---------------------------------------------------------------------------

def _to_dec(val):
    if val is None or isinstance(val, (bool, list, dict)):
        return None
    try:
        if isinstance(val, Decimal):
            return val
        if isinstance(val, float):
            return Decimal(repr(val))
        s = str(val).strip()
        if "/" in s:
            num, den = s.split("/", 1)
            return Decimal(num.strip()) / Decimal(den.strip())
        d = Decimal(s)
        return d if d > 0 else None
    except (InvalidOperation, ValueError):
        return None


def load_historical_table(path):
    """Parse ResultsCombinedOrig.txt (`m n l`) into dict[(m, n)] -> {l_dec, lam_dec}."""
    out = {}
    p = Path(path)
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
        except (ValueError, InvalidOperation):
            continue
        if m >= 1 and n >= m and l_dec > 0:
            out[(m, n)] = {
                "l_dec": l_dec,
                "lam_dec": l_dec * l_dec,
                "lam_float": float(l_dec * l_dec),
            }
    return out


def _load_json_quiet(path):
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def scan_local_certified(local_dir):
    """
    Scan Local/rupert_MMM_NNN/ for certified entries (local_optimality_certified=True).
    Returns dict[(m, n)] -> {lam_dec, lam_float, status, seeded, cert_path, find_path}.
    """
    out = {}
    root = Path(local_dir)
    if not root.is_dir():
        return out
    for rdir in sorted(root.glob("rupert_*_*")):
        if not rdir.is_dir():
            continue
        parts = rdir.name.split("_")
        if len(parts) != 3:
            continue
        try:
            m, n = int(parts[1]), int(parts[2])
        except ValueError:
            continue
        tag = f"{m:03d}_{n:03d}"
        cert_p = rdir / f"cert_{tag}.json"
        cert_d = _load_json_quiet(cert_p)
        if not isinstance(cert_d, dict):
            continue
        if not cert_d.get("local_optimality_certified", False):
            continue
        if cert_d.get("status") == "REJECTED_NONOPTIMAL":
            continue
        pv = cert_d.get("primal_verification") or {}
        if pv.get("passed") is False:
            continue
        lam_dec = _to_dec(pv.get("lambda_exact_str"))
        if lam_dec is None:
            m_dec = _to_dec(pv.get("M_exact_str"))
            if m_dec is not None:
                lam_dec = Decimal(1) / (m_dec * m_dec)
        if lam_dec is None:
            continue

        find_p = rdir / f"find_{tag}.json"
        find_d = _load_json_quiet(find_p)
        seeded = False
        if isinstance(find_d, dict) and find_d.get("candidates"):
            seeded = bool(find_d["candidates"][0].get("seeded_analytic", False))

        out[(m, n)] = {
            "lam_dec": lam_dec,
            "l_dec": lam_dec.sqrt(),
            "lam_float": float(lam_dec),
            "status": cert_d.get("status", "UNKNOWN"),
            "seeded": seeded,
            "cert_path": cert_p,
            "find_path": find_p,
        }
    return out


# ---------------------------------------------------------------------------
# Dynamic wave & target discovery
# ---------------------------------------------------------------------------

def discover_repair_targets(local_map, hist_map, m_min, m_max, n_max, include_composite=False):
    """
    Dynamically identify the exact minimal set of coprime targets in
    [m_min..m_max] x (m < n <= n_max) needed to eliminate every remaining
    historical violation ([I1]-[I4]) and repair any Local/ entry sitting below
    ResultsCombinedOrig.txt (such as (9, 25)).

    Returns dict[(m, n)] -> list of reason tags.
    """
    tol_l = Decimal("1e-8")
    # Build merged view over all 1 <= m <= 25, m < n <= n_max
    merged = {}
    all_keys = set(local_map.keys()) | set(hist_map.keys())
    for k in all_keys:
        m, n = k
        if m < 1 or n <= m or n > n_max:
            continue
        loc = local_map.get(k)
        his = hist_map.get(k)
        if loc is not None and (his is None or loc["l_dec"] >= his["l_dec"] - Decimal("1e-12")):
            merged[k] = {"l_dec": loc["l_dec"], "lam_dec": loc["lam_dec"], "in_local": True}
        elif his is not None:
            merged[k] = {"l_dec": his["l_dec"], "lam_dec": his["lam_dec"], "in_local": False}

    reasons = defaultdict(list)

    def _add_target(m, n, tag):
        g = math.gcd(m, n)
        if (not include_composite) and g > 1:
            m0, n0 = m // g, n // g
            if m_min <= m0 <= m_max and n0 <= n_max and (m0, n0) not in local_map:
                if tag not in reasons[(m0, n0)]:
                    reasons[(m0, n0)].append(f"{tag}->base_of({m},{n})")
            return
        if m_min <= m <= m_max and m < n <= n_max:
            if tag not in reasons[(m, n)]:
                reasons[(m, n)].append(tag)

    # 1. Local entry strictly below historical table (e.g., (9, 25))
    for (m, n), loc in sorted(local_map.items()):
        if not (m_min <= m <= m_max and n <= n_max):
            continue
        his = hist_map.get((m, n))
        if his is not None and his["l_dec"] > loc["l_dec"] + tol_l:
            _add_target(m, n, "BELOW_HIST")

    # 2. [I1] n-monotonicity violations in merged table
    by_m = defaultdict(list)
    for (m, n) in merged:
        if m <= max(25, m_max):
            by_m[m].append(n)
    for m, ns in sorted(by_m.items()):
        ns.sort()
        for idx in range(1, len(ns)):
            n_prev, n_cur = ns[idx - 1], ns[idx]
            if merged[(m, n_cur)]["l_dec"] <= merged[(m, n_prev)]["l_dec"]:
                if not merged[(m, n_cur)]["in_local"]:
                    _add_target(m, n_cur, "I1_MONO")

    # 3. [I2] Integer floor violations (l <= sqrt(q) for r > 0)
    for (m, n), rec in sorted(merged.items()):
        if rec["in_local"]:
            continue
        q, r = divmod(n, m)
        if r > 0 and rec["l_dec"] <= Decimal(q).sqrt():
            _add_target(m, n, "I2_FLOOR")

    # 4. [I3] Forward peeling violations (lam(m, n) < lam(m, n - m) + 1)
    for (m, n), rec in sorted(merged.items()):
        if rec["in_local"]:
            continue
        if (m, n - m) in merged:
            peel_l = (merged[(m, n - m)]["lam_dec"] + Decimal(1)).sqrt()
            if rec["l_dec"] < peel_l - tol_l:
                _add_target(m, n, "I3_PEEL")

    # 4b. [I3-Rev] Reverse pure-row peeling violations (min_pure >= t at n + t*m)
    for (m, n), loc in sorted(local_map.items()):
        if m > max(25, m_max) or n > n_max:
            continue
        cert_p = loc.get("cert_path")
        if cert_p is None:
            continue
        ideal_p = Path(cert_p).parent / f"ideal_{m:03d}_{n:03d}.json"
        ideal_d = _load_json_quiet(ideal_p)
        if not isinstance(ideal_d, dict):
            continue
        inact = ideal_d.get("inactive_rows") or []
        sm = ideal_d.get("sign_matrix")
        if len(inact) != 0 or not sm or not isinstance(sm, list) or not sm[0]:
            continue
        pure_counts = [0] * m
        for row in sm:
            nz_cols = [j for j, v in enumerate(row) if int(v) != 0]
            if len(nz_cols) == 1:
                pure_counts[nz_cols[0]] += 1
        min_p = min(pure_counts) if pure_counts else 0
        if min_p < 1:
            continue
        for step_t in range(1, min_p + 1):
            n_back = n - step_t * m
            if n_back <= m or (m, n_back) not in merged:
                continue
            rev_lam = loc["lam_dec"] - Decimal(step_t)
            if rev_lam <= Decimal(0):
                continue
            rev_l = rev_lam.sqrt()
            if merged[(m, n_back)]["l_dec"] < rev_l - tol_l:
                _add_target(m, n_back, "I3_REV_PEEL")

    # 5. [I4] Direct-sum floor violations -> target missing coprime base (m/g, n/g)
    for (m, n), rec in sorted(merged.items()):
        if rec["in_local"]:
            continue
        g = math.gcd(m, n)
        if g <= 1 or (n % m == 0):
            continue
        for c in range(2, g + 1):
            if g % c != 0:
                continue
            m0, n0 = m // c, n // c
            if (m0, n0) in merged and rec["l_dec"] < merged[(m0, n0)]["l_dec"] - tol_l:
                g0 = math.gcd(m0, n0)
                bm, bn = m0 // g0, n0 // g0
                if m_min <= bm <= m_max and (bm, bn) not in local_map:
                    _add_target(bm, bn, f"I4_BASE({m},{n})")
                break

    return dict(reasons)


def discover_wave_targets(wave, m_min, m_max, n_max, local_map, hist_map, include_composite=False):
    """
    Build dict[(m, n)] -> list of reason tags for the requested wave:
      - 'repairs': minimal coprime set clearing all historical violations & Local<Hist
      - 'm8-12'  : all missing coprime pairs (plus Local<Hist) in m=8..12
      - 'm13-18' : all missing coprime pairs (plus Local<Hist) in m=13..18
      - 'm19-25' : all missing coprime pairs (plus Local<Hist) in m=19..25
      - 'all'    : all missing coprime pairs (plus Local<Hist) in m_min..m_max
    """
    if wave == "repairs":
        return discover_repair_targets(
            local_map, hist_map, m_min, m_max, n_max, include_composite=include_composite
        )

    wave_bounds = {
        "m8-12": (max(m_min, 8), min(m_max, 12)),
        "m13-18": (max(m_min, 13), min(m_max, 18)),
        "m19-25": (max(m_min, 19), min(m_max, 25)),
        "all": (m_min, m_max),
    }
    lo_m, hi_m = wave_bounds[wave]
    repair_map = discover_repair_targets(
        local_map, hist_map, lo_m, hi_m, n_max, include_composite=include_composite
    )

    targets = defaultdict(list)
    for k, rlist in repair_map.items():
        targets[k].extend(rlist)

    for m in range(lo_m, hi_m + 1):
        for n in range(m + 1, n_max + 1):
            if n % m == 0:
                continue
            if (not include_composite) and math.gcd(m, n) > 1:
                continue
            if (m, n) not in local_map:
                if "MISSING" not in targets[(m, n)]:
                    targets[(m, n)].append("MISSING")
    return dict(targets)


# ---------------------------------------------------------------------------
# Dimension-aware adaptive restart budgets & stream grouping
# ---------------------------------------------------------------------------

def default_budget_for_pair(m, n, r_scale=1.0, r_min_override=None, r_max_override=None):
    """
    Compute (r_min, r_max, target_hits, rugged_hit_frac) tailored to the
    Riemannian + Newton-SLP optimizer across m = 8..25, n <= 50.
    """
    q, r = divmod(n, m)
    is_r1 = (r == 1)

    if m <= 11:
        r_min = 64
        r_max = 1024 if is_r1 else 512
        t_hits = 3
        rug = 0.05
    elif m <= 16:
        r_min = 48
        r_max = 512 if is_r1 else 256
        t_hits = 2
        rug = 0.04
    elif m <= 21:
        r_min = 32
        r_max = 256 if is_r1 else 160
        t_hits = 2
        rug = 0.04
    else:
        r_min = 24
        r_max = 192 if is_r1 else 128
        t_hits = 2
        rug = 0.04

    # Extra budget for higher q >= 3 where multi-hub/spider decoys can appear
    if q >= 3 and not is_r1:
        r_max = int(round(r_max * 1.5))

    r_min = max(8, int(round(r_min * r_scale)))
    r_max = max(r_min, int(round(r_max * r_scale)))
    if r_min_override is not None:
        r_min = max(4, int(r_min_override))
    if r_max_override is not None:
        r_max = max(r_min, int(r_max_override))
    return r_min, r_max, t_hits, rug


def estimate_pair_work(m, n, r_max):
    """Rough relative core-second weight for LPT stream ordering."""
    return float((m * m) * n * max(16, r_max))


@dataclass
class ResidueStream:
    """One disjoint (m, r) residue stream executed sequentially in ascending n."""
    name: str
    m: int
    r: int
    cases: list                 # sorted list of (n, reasons_list)
    est_work: float = 0.0
    req_cores: int = 4
    r_min_max: tuple = field(default=(32, 256))


def group_into_streams(targets_map, total_cores, max_stream_cores, args):
    """
    Group target pairs into disjoint (m, r) residue streams sorted Longest-
    Processing-Time (LPT) first, allocating nominal worker shares so 4-6 streams
    overlap cleanly across the 36-core budget.
    """
    by_mr = defaultdict(list)
    for (m, n), rlist in sorted(targets_map.items()):
        by_mr[(m, n % m)].append((n, rlist))

    streams = []
    for (m, r), case_list in by_mr.items():
        case_list.sort(key=lambda item: item[0])
        tot_w = 0.0
        min_rmins, max_rmaxs = [], []
        for n, _rl in case_list:
            rmin, rmax, _, _ = default_budget_for_pair(
                m, n, r_scale=args.r_scale, r_min_override=args.r_min, r_max_override=args.r_max
            )
            tot_w += estimate_pair_work(m, n, rmax)
            min_rmins.append(rmin)
            max_rmaxs.append(rmax)
        streams.append(ResidueStream(
            name=f"m{m:02d}_r{r:02d}",
            m=m,
            r=r,
            cases=case_list,
            est_work=tot_w,
            r_min_max=(min(min_rmins), max(max_rmaxs)),
        ))

    streams.sort(key=lambda s: (-s.est_work, s.m, s.r))

    # Nominal worker allocation per stream: larger m or heavy streams get more workers,
    # capped so multiple streams overlap cleanly (eliminating single-core certify idle gaps).
    n_s = len(streams)
    default_cap = max(2, min(max_stream_cores, total_cores))
    for s in streams:
        if n_s == 1:
            alloc = total_cores
        elif s.m >= 18 or s.r == 1 or len(s.cases) >= 3:
            alloc = min(default_cap, max(4, total_cores // 4))
        elif s.m >= 12 or len(s.cases) >= 2:
            alloc = min(default_cap, max(4, total_cores // 5))
        else:
            alloc = min(default_cap, max(3, total_cores // 6))
        s.req_cores = max(1, min(total_cores, alloc))

    return streams


def filter_streams(streams, selectors):
    """Optional filter by stream name ('m09_r07'/'m9_r7'), dimension ('m12'), or pair ('12_25')."""
    if not selectors:
        return streams
    sel_set = set(selectors)
    out = []
    for s in streams:
        short_name = f"m{s.m}_r{s.r}"
        dim_short = f"m{s.m}"
        dim_pad = f"m{s.m:02d}"
        if (s.name in sel_set) or (short_name in sel_set) or (dim_short in sel_set) or (dim_pad in sel_set):
            out.append(s)
            continue
        matched_cases = [
            (n, rl) for (n, rl) in s.cases
            if (f"{s.m}_{n}" in sel_set) or (f"{s.m:03d}_{n:03d}" in sel_set)
        ]
        if matched_cases:
            s_copy = ResidueStream(
                name=s.name, m=s.m, r=s.r, cases=matched_cases,
                est_work=s.est_work, req_cores=s.req_cores, r_min_max=s.r_min_max,
            )
            out.append(s_copy)
    return out


# ---------------------------------------------------------------------------
# Single-case adaptive discovery + unreduced 100-dps certification engine
# ---------------------------------------------------------------------------

def _row_nnz_from_sign(sign_matrix):
    cnt = Counter(sum(1 for v in row if int(v) != 0) for row in sign_matrix)
    return " ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))


def _merge_find_batches(base_data, new_data, lam_tol=1e-10):
    """Merge two find_opt.py JSON outputs, preserving best M_float and exact hit counts."""
    if base_data is None:
        merged = json.loads(json.dumps(new_data))
        sm = merged.setdefault("search_meta", {})
        sm.setdefault("adaptive_batches", [{
            "restarts": int(sm.get("restarts", 0)),
            "seed": sm.get("seed"),
            "wall_seconds": sm.get("wall_seconds", 0.0),
            "best_lambda": merged["candidates"][0]["lambda_float"] if merged.get("candidates") else None,
        }])
        return merged

    merged = json.loads(json.dumps(base_data))
    sm_b = merged.setdefault("search_meta", {})
    sm_n = new_data.get("search_meta") or {}
    offset = int(sm_b.get("restarts", 0))
    add_r = int(sm_n.get("restarts", 0))
    prev_wall = float(sm_b.get("wall_seconds", 0.0))

    batches = list(sm_b.get("adaptive_batches") or [{
        "restarts": offset,
        "seed": sm_b.get("seed"),
        "wall_seconds": prev_wall,
        "best_lambda": merged["candidates"][0]["lambda_float"] if merged.get("candidates") else None,
    }])

    def _row_l2_sig(c_obj):
        U_mat = c_obj.get("U")
        if not U_mat:
            return None
        return sorted(math.sqrt(sum(float(v) * float(v) for v in row)) for row in U_mat)

    clusters = list(merged.get("candidates") or [])
    for cand in new_data.get("candidates") or []:
        lam_c = float(cand["lambda_float"])
        M_c = float(cand["M_float"])
        sig_c = None
        match_idx = None
        for idx, ex in enumerate(clusters):
            lam_e = float(ex["lambda_float"])
            if abs(lam_c - lam_e) <= lam_tol * max(1.0, abs(lam_e)):
                if sig_c is None:
                    sig_c = _row_l2_sig(cand)
                sig_e = _row_l2_sig(ex)
                if sig_c is not None and sig_e is not None and len(sig_c) == len(sig_e):
                    if max(abs(a - b) for a, b in zip(sig_c, sig_e)) > 1e-5:
                        continue
                match_idx = idx
                break
        if match_idx is not None:
            ex = clusters[match_idx]
            new_hits = int(ex.get("hit_count", 0)) + int(cand.get("hit_count", 0))
            if M_c < float(ex["M_float"]):
                rep = dict(cand)
                rep["hit_count"] = new_hits
                if rep.get("best_restart") is not None and int(rep["best_restart"]) >= 0:
                    rep["best_restart"] = int(rep["best_restart"]) + offset
                clusters[match_idx] = rep
            else:
                ex["hit_count"] = new_hits
        else:
            rep = dict(cand)
            if rep.get("best_restart") is not None and int(rep["best_restart"]) >= 0:
                rep["best_restart"] = int(rep["best_restart"]) + offset
            clusters.append(rep)

    clusters.sort(key=lambda c: (float(c["M_float"]), -int(c.get("hit_count", 0))))
    for idx, c in enumerate(clusters):
        c["candidate_id"] = idx

    merged["candidates"] = clusters
    sm_b["restarts"] = offset + add_r
    sm_b["converged"] = int(sm_b.get("converged", 0)) + int(sm_n.get("converged", 0))
    sm_b["distinct_total"] = len(clusters)
    sm_b["wall_seconds"] = round(prev_wall + float(sm_n.get("wall_seconds", 0.0)), 4)
    batches.append({
        "restarts": add_r,
        "seed": sm_n.get("seed"),
        "wall_seconds": sm_n.get("wall_seconds", 0.0),
        "best_lambda": new_data["candidates"][0]["lambda_float"] if new_data.get("candidates") else None,
    })
    sm_b["adaptive_batches"] = batches
    return merged


def _build_peeled_seed_U(m, n_prev, local_dir):
    """
    Construct exact peeled Stiefel matrix U_peeled = [U_prev; I_m] normalized
    so columns stay orthonormal (U_peeled_raw has U^T U = (1 + 1/M_prev^2) I_m
    when scaled as u_hat; polar_retract inside find_opt.py renormalizes cleanly,
    or we directly rescale in float64 to exact M_peel = 1/sqrt(lam_prev + 1)).
    Returns list-of-lists U_peel or None if (m, n_prev) is unavailable.
    """
    tag = f"{m:03d}_{n_prev:03d}"
    rdir = Path(local_dir) / f"rupert_{tag}"
    cert_d = _load_json_quiet(rdir / f"cert_{tag}.json")
    if not isinstance(cert_d, dict) or not cert_d.get("local_optimality_certified", False):
        return None
    pv = cert_d.get("primal_verification") or {}
    u_raw = pv.get("U_exact_str")
    lam_s = pv.get("lambda_exact_str")
    M_s = pv.get("M_exact_str")
    if not (u_raw and lam_s and M_s):
        return None
    try:
        M_prev = float(M_s)
        lam_prev = float(lam_s)
        M_new = 1.0 / math.sqrt(lam_prev + 1.0)
        scale = M_new / M_prev
        U_new = [[float(v) * scale for v in row] for row in u_raw]
        for j in range(m):
            row = [0.0] * m
            row[j] = M_new
            U_new.append(row)
        return U_new
    except Exception:
        return None


def _run_subproc(cmd, env, stdin_text=None, timeout=None, active_procs=None, proc_lock=None):
    """Run a child subprocess in its own process group so Ctrl-C/SIGTERM cleans it up."""
    t0 = time.perf_counter()
    proc = subprocess.Popen(
        cmd,
        stdin=subprocess.PIPE if stdin_text is not None else None,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
        start_new_session=True,
    )
    if active_procs is not None and proc_lock is not None:
        with proc_lock:
            active_procs.add(proc)
    try:
        out_s, err_s = proc.communicate(input=stdin_text, timeout=timeout)
        return proc.returncode, out_s, err_s, time.perf_counter() - t0, False
    except subprocess.TimeoutExpired:
        try:
            os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
        except Exception:
            proc.terminate()
        try:
            out_s, err_s = proc.communicate(timeout=5)
        except Exception:
            try:
                os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
            except Exception:
                proc.kill()
            out_s, err_s = "", ""
        return -1, out_s, err_s, time.perf_counter() - t0, True
    finally:
        if active_procs is not None and proc_lock is not None:
            with proc_lock:
                active_procs.discard(proc)


def _certify_candidate_index(
    find_raw, cand_idx, script_dir, args, env, active_procs, proc_lock
):
    """Pipe candidate #cand_idx from find_raw through build_ideal.py -> certify.py."""
    tol_profiles = [
        [],
        ["--tol-zero", "1e-10", "--tol-active", "1e-10", "--tol-rank", "1e-11", "--tol-degen", "1e-9"],
        ["--tol-zero", "1e-12", "--tol-active", "1e-12", "--tol-rank", "1e-13", "--tol-degen", "1e-11"],
    ]
    total_wi = 0.0
    total_wc = 0.0
    last_ret = (False, None, None, None, None, 0.0, 0.0, f"certify(cand={cand_idx}) failed")

    for extra_tol in tol_profiles:
        ideal_cmd = [
            sys.executable,
            str(script_dir / "build_ideal.py"),
            "--candidate", str(cand_idx),
        ] + extra_tol
        rc_i, out_i, err_i, w_i, to_i = _run_subproc(
            ideal_cmd, env, stdin_text=find_raw, timeout=args.ideal_timeout,
            active_procs=active_procs, proc_lock=proc_lock,
        )
        total_wi += w_i
        if to_i or rc_i != 0 or not out_i.strip():
            tail_i = [ln.strip() for ln in (err_i or "").splitlines() if ln.strip()]
            note_i = f" ({tail_i[-1][:120]})" if tail_i else ""
            last_ret = (
                False, None, None, None, None, total_wi, total_wc,
                f"build_ideal(cand={cand_idx}) rc={rc_i} to={to_i}{note_i}",
            )
            break

        ideal_data = json.loads(out_i)
        if ideal_data.get("status") == "REJECTED_NONOPTIMAL":
            last_ret = (
                False, out_i, ideal_data, None, None, total_wi, total_wc,
                f"build_ideal rejected cand={cand_idx}",
            )
            continue

        cert_cmd = [
            sys.executable,
            str(script_dir / "certify.py"),
            "--dps", str(args.dps),
        ]
        rc_c, out_c, err_c, w_c, to_c = _run_subproc(
            cert_cmd, env, stdin_text=out_i, timeout=args.cert_timeout,
            active_procs=active_procs, proc_lock=proc_lock,
        )
        total_wc += w_c
        if to_c or rc_c not in (0, 2) or not out_c.strip():
            tail_c = [ln.strip() for ln in (err_c or "").splitlines() if ln.strip()]
            note_c = f" ({tail_c[-1][:120]})" if tail_c else ""
            last_ret = (
                False, out_i, ideal_data, None, None, total_wi, total_wc,
                f"certify(cand={cand_idx}) rc={rc_c} to={to_c}{note_c}",
            )
            break

        cert_data = json.loads(out_c)
        pv = cert_data.get("primal_verification") or {}
        kkt = cert_data.get("theorem1_kkt") or {}
        local_ok = bool(cert_data.get("local_optimality_certified", False))
        stiefel_s = pv.get("stiefel_max_residual", "1.0")
        try:
            stiefel_val = float(stiefel_s)
            stiefel_ok = stiefel_val <= 1e-80
        except Exception:
            stiefel_val = 1.0
            stiefel_ok = False

        if local_ok and pv.get("passed") and kkt.get("satisfied") and stiefel_ok:
            return True, out_i, ideal_data, out_c, cert_data, total_wi, total_wc, "OK"

        last_ret = (
            False, out_i, ideal_data, out_c, cert_data, total_wi, total_wc,
            f"certify(cand={cand_idx}) status={cert_data.get('status')} stiefel={stiefel_s}",
        )
        if not (1e-12 < stiefel_val < 1e-5):
            break

    return last_ret


def _format_summary_card(m, n, run_dir, find_data, ideal_data, cert_data, timings, floor_info, notes):
    q, r = divmod(n, m)
    pv = cert_data.get("primal_verification") or {}
    kkt = cert_data.get("theorem1_kkt") or {}
    so = cert_data.get("theorem2_3_second_order") or {}
    thm_a = cert_data.get("theorem_A") or {}
    idl = ideal_data.get("ideal") or {}
    sign_mat = ideal_data.get("sign_matrix") or []

    lam_str = pv.get("lambda_exact_str", "-")
    M_str = pv.get("M_exact_str", "-")
    delta_f = (float(lam_str) - q) if lam_str != "-" else 0.0
    sm = find_data.get("search_meta") or {}
    restarts = sm.get("restarts", 0)
    c0 = (find_data.get("candidates") or [{}])[0]
    hits = c0.get("hit_count", 0)
    seed_tag = f" (seeded: {c0['seed_label']})" if c0.get("seeded_analytic") else ""

    lines = [
        "========================================================================",
        f"Local Discovery & Certification Card: (m={m}, n={n}) [q={q}, r={r}]",
        "========================================================================",
        f"Run directory : {run_dir}",
        f"Status        : {cert_data.get('status')} (local_certified={cert_data.get('local_optimality_certified')})",
        f"Basin hits    : {hits}/{restarts}{seed_tag}",
        f"Floor check   : {floor_info}",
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
    ]
    if notes:
        lines.append("Notes:")
        for nt in notes:
            lines.append(f"  - {nt}")
        lines.append("")
    return "\n".join(lines)


def solve_one_pair(
    m, n, reasons, workers, script_dir, local_dir, local_map, hist_map,
    state_lock, args, env, log_fp, active_procs, proc_lock
):
    """
    Execute adaptive Riemannian discovery + unreduced 100-dps certification
    for a single (m, n) pair and safely install into Local/rupert_MMM_NNN/.
    """
    t_case = time.perf_counter()
    q, r = divmod(n, m)
    tag = f"{m:03d}_{n:03d}"
    run_dir = Path(local_dir) / f"rupert_{tag}"

    r_min, r_max, target_hits, rugged_frac = default_budget_for_pair(
        m, n, r_scale=args.r_scale, r_min_override=args.r_min, r_max_override=args.r_max
    )

    # Compute live floors under lock: integer floor q, Lemma 1 peeling floor, and historical floor
    with state_lock:
        prev_loc = local_map.get((m, n - m))
        cur_loc = local_map.get((m, n))
    hist_rec = hist_map.get((m, n))
    hist_lam = hist_rec["lam_float"] if hist_rec is not None else None
    peel_lam = (prev_loc["lam_float"] + 1.0) if prev_loc is not None else None
    cur_lam = cur_loc["lam_float"] if cur_loc is not None else None

    target_floor = float(q)
    floor_src = f"q={q}"
    if peel_lam is not None and peel_lam > target_floor + 1e-12:
        target_floor = peel_lam
        floor_src = f"peel({m},{n - m})+1={peel_lam:.10f}"
    if hist_lam is not None and hist_lam > target_floor + 1e-12:
        target_floor = hist_lam
        floor_src = f"hist({m},{n})={hist_lam:.10f}"

    notes = [f"Triggers: {', '.join(reasons)} | target_floor={floor_src}"]
    find_data = None
    t_find_tot = 0.0
    batch_idx = 0
    best_lam = 0.0
    total_r = 0

    # --- Stage 1: Adaptive Riemannian find_opt.py batching ---
    while total_r < r_max:
        next_batch = r_min if total_r == 0 else min(max(r_min, total_r), r_max - total_r)
        batch_seed = args.seed + m * 1009 + n * 17 + batch_idx * 100003
        prev_best = best_lam if total_r > 0 else None

        find_cmd = [
            sys.executable,
            str(script_dir / "find_opt.py"),
            str(m), str(n),
            "--restarts", str(next_batch),
            "--workers", str(max(1, workers)),
            "--seed", str(batch_seed),
            "--method", "riemannian",
            "--slp-max-iter", str(args.slp_max_iter),
            "--final-polish-top", "4",
        ]
        rc_f, out_f, err_f, w_f, to_f = _run_subproc(
            find_cmd, env, timeout=args.find_timeout,
            active_procs=active_procs, proc_lock=proc_lock,
        )
        t_find_tot += w_f
        if err_f:
            log_fp.write(err_f)
            log_fp.flush()

        if to_f or rc_f != 0 or not out_f.strip():
            notes.append(f"find_opt batch {batch_idx} (+{next_batch}) failed (rc={rc_f}, to={to_f}).")
            if find_data is None:
                return {
                    "m": m, "n": n, "ok": False, "installed": False,
                    "reason": f"FIND_ERROR(rc={rc_f},to={to_f})",
                    "wall_s": round(time.perf_counter() - t_case, 2),
                }
            break

        batch_data = json.loads(out_f)
        find_data = _merge_find_batches(find_data, batch_data)
        batch_idx += 1
        cands = find_data.get("candidates") or []
        total_r = int((find_data.get("search_meta") or {}).get("restarts", 0))
        if not cands:
            continue

        c0 = cands[0]
        best_lam = float(c0["lambda_float"])
        top_hits = int(c0.get("hit_count", 0))
        hit_frac = top_hits / float(max(1, total_r))
        distinct_above_q = sum(1 for c in cands if float(c["lambda_float"]) > float(q) + 1e-10)
        improved = (prev_best is not None) and (best_lam > prev_best + 1e-8)

        esc_reasons = []
        if best_lam < target_floor - 1e-7 or (r > 0 and best_lam <= float(q) + 1e-12):
            esc_reasons.append("below_floor")
        if improved:
            esc_reasons.append("improved")
        if top_hits < target_hits:
            esc_reasons.append(f"hits({top_hits}<{target_hits})")
        if distinct_above_q >= 2 and hit_frac < rugged_frac:
            esc_reasons.append(f"rugged({distinct_above_q}cl,{hit_frac:.1%})")

        if not esc_reasons or total_r >= r_max:
            notes.append(
                f"Adaptive stop at R={total_r}/{r_max} (hits={top_hits}/{total_r}, "
                f"best_lam={best_lam:.12f}, rem={esc_reasons or ['converged']})"
            )
            break

    # --- Optional Lemma 1 peeling fallback if blind search fell below local(m, n-m) + 1 ---
    if peel_lam is not None and best_lam < peel_lam - 1e-7:
        U_peel = _build_peeled_seed_U(m, n - m, local_dir)
        if U_peel is not None:
            notes.append(
                f"Blind search ({best_lam:.10f}) fell below Lemma 1 peel({m},{n-m})+1 "
                f"({peel_lam:.10f}); injecting peeled seed (hit_count=0)."
            )
            M_peel = 1.0 / math.sqrt(peel_lam)
            peel_cand = {
                "candidate_id": 0,
                "hit_count": 0,
                "seeded_analytic": True,
                "seed_label": f"Peel({m},{n - m})+1",
                "M_float": M_peel,
                "lambda_float": peel_lam,
                "ortho_residual": 1e-15,
                "U": U_peel,
            }
            old_cands = list((find_data or {}).get("candidates") or [])
            merged_cands = [peel_cand] + old_cands
            for idx, c in enumerate(merged_cands):
                c["candidate_id"] = idx
            if find_data is None:
                find_data = {"m": m, "n": n, "search_meta": {"restarts": 0}, "candidates": merged_cands}
            else:
                find_data["candidates"] = merged_cands
                find_data.setdefault("search_meta", {})["seeded_peel_fallback"] = f"({m},{n - m})+1"
            best_lam = peel_lam

    if not find_data or not find_data.get("candidates"):
        return {
            "m": m, "n": n, "ok": False, "installed": False,
            "reason": "NO_CANDIDATES",
            "wall_s": round(time.perf_counter() - t_case, 2),
        }

    # --- Stage 2 & 3: build_ideal.py -> certify.py --dps 100 (try top 3 if needed) ---
    find_raw = json.dumps(find_data, indent=2) + "\n"
    cands = find_data["candidates"]
    max_try = min(6, len(cands))

    cert_ok = False
    chosen_idx = 0
    ideal_raw = ideal_data = cert_raw = cert_data = None
    t_ideal_tot = 0.0
    t_cert_tot = 0.0
    last_err = ""

    for c_idx in range(max_try):
        ok_c, out_i, id_d, out_c, ct_d, w_i, w_c, msg_c = _certify_candidate_index(
            find_raw, c_idx, script_dir, args, env, active_procs, proc_lock
        )
        t_ideal_tot += w_i
        t_cert_tot += w_c
        if ok_c:
            cert_ok = True
            chosen_idx = c_idx
            ideal_raw, ideal_data, cert_raw, cert_data = out_i, id_d, out_c, ct_d
            break
        last_err = msg_c
        log_fp.write(f"[warn] ({m},{n}) cand#{c_idx} did not certify: {msg_c}\n")
        log_fp.flush()

    if not cert_ok:
        return {
            "m": m, "n": n, "ok": False, "installed": False,
            "reason": f"CERT_FAILED({last_err})",
            "best_lam": best_lam,
            "wall_s": round(time.perf_counter() - t_case, 2),
        }

    # If cand#1 or cand#2 certified instead of cand#0, promote it to candidate_id=0
    if chosen_idx != 0:
        promoted = cands.pop(chosen_idx)
        cands.insert(0, promoted)
        for idx, c in enumerate(cands):
            c["candidate_id"] = idx
        find_raw = json.dumps(find_data, indent=2) + "\n"
        notes.append(f"Promoted cand#{chosen_idx} after cand#0 failed certification.")

    pv = cert_data.get("primal_verification") or {}
    so = cert_data.get("theorem2_3_second_order") or {}
    cert_lam_str = pv["lambda_exact_str"]
    cert_lam_f = float(cert_lam_str)
    cert_lam_dec = Decimal(cert_lam_str)
    row_nnz = _row_nnz_from_sign(ideal_data.get("sign_matrix") or [])

    timings = {
        "find": round(t_find_tot, 2),
        "ideal": round(t_ideal_tot, 2),
        "cert": round(t_cert_tot, 2),
    }

    # Anti-regression check against any existing Local/ certificate
    installed = False
    if cur_lam is not None and cert_lam_f <= cur_lam + 1e-10:
        notes.append(
            f"Kept existing Local/ ({cur_lam:.10f}); new certified ({cert_lam_f:.10f}) did not improve."
        )
    else:
        if run_dir.is_dir():
            bdir = run_dir / "backup_pre_m8_25"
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

        summary_txt = _format_summary_card(
            m, n, run_dir, find_data, ideal_data, cert_data, timings, floor_src, notes
        )
        (run_dir / f"find_{tag}.json").write_text(find_raw, encoding="utf-8")
        (run_dir / f"ideal_{tag}.json").write_text(ideal_raw, encoding="utf-8")
        (run_dir / f"cert_{tag}.json").write_text(cert_raw, encoding="utf-8")
        (run_dir / f"summary_{tag}.txt").write_text(summary_txt, encoding="utf-8")
        installed = True

        # Update live shared local_map so subsequent (m, n+m) steps see exact peeling floor
        with state_lock:
            local_map[(m, n)] = {
                "lam_dec": cert_lam_dec,
                "l_dec": cert_lam_dec.sqrt(),
                "lam_float": cert_lam_f,
                "status": cert_data.get("status", "NUMERICAL_ONLY"),
                "seeded": bool(cands[0].get("seeded_analytic", False)),
                "cert_path": run_dir / f"cert_{tag}.json",
                "find_path": run_dir / f"find_{tag}.json",
            }

    dlam_hist = (cert_lam_f - hist_lam) if hist_lam is not None else None
    hits_str = f"{cands[0].get('hit_count', 0)}/{total_r}"
    return {
        "m": m,
        "n": n,
        "ok": True,
        "installed": installed,
        "lam": cert_lam_f,
        "delta": cert_lam_f - q,
        "dlam_hist": dlam_hist,
        "hits": hits_str,
        "cert_type": so.get("certification_type", "-"),
        "cone": f"{so.get('reduced_cone_vars')}/{so.get('reduced_cone_rank')}",
        "row_nnz": row_nnz,
        "t_find": timings["find"],
        "t_cert": timings["cert"],
        "wall_s": round(time.perf_counter() - t_case, 2),
    }


# ---------------------------------------------------------------------------
# Concurrent residue-stream worker thread & core-budget scheduler
# ---------------------------------------------------------------------------

def choose_next_stream(pending, free_cores, total_cores, max_stream_cores):
    """Pick highest-priority pending stream fitting in free_cores, with end-of-queue boost."""
    if not pending or free_cores <= 0:
        return None, 0

    chosen_idx = None
    for idx, s in enumerate(pending):
        if s.req_cores <= free_cores:
            chosen_idx = idx
            break
    if chosen_idx is None:
        return None, 0

    spec = pending[chosen_idx]
    alloc = spec.req_cores
    tot_req = sum(p.req_cores for p in pending)
    if tot_req <= free_cores:
        boosted = int(round(free_cores * (spec.req_cores / float(max(1, tot_req)))))
        other_req = tot_req - spec.req_cores
        max_allow = max(spec.req_cores, free_cores - other_req)
        cap = min(total_cores, max(max_stream_cores, total_cores // max(1, len(pending))))
        alloc = max(spec.req_cores, min(boosted, max_allow, cap))
    return chosen_idx, alloc


def run_stream_thread(
    spec, workers, script_dir, local_dir, local_map, hist_map,
    state_lock, print_lock, args, env, active_procs, proc_lock, results_out
):
    """Execute all (m, n) pairs in one disjoint (m, r) stream sequentially."""
    log_path = Path(local_dir) / f"survey_m8_25_{spec.name}.log"
    t_stream = time.perf_counter()
    case_results = []

    with open(log_path, "w", encoding="utf-8", buffering=1) as log_fp:
        log_fp.write(
            f"=== Stream {spec.name} | workers={workers} | cases={len(spec.cases)} | "
            f"started={now_stamp()} ===\n"
        )
        for idx, (n, rlist) in enumerate(spec.cases, start=1):
            res = solve_one_pair(
                spec.m, n, rlist, workers, script_dir, local_dir, local_map, hist_map,
                state_lock, args, env, log_fp, active_procs, proc_lock,
            )
            case_results.append(res)

            if res["ok"]:
                dh = f"{res['dlam_hist']:+.2e}" if res["dlam_hist"] is not None else "new_pair"
                act = "INSTALL" if res["installed"] else "KEPT_OLD"
                msg = (
                    f"[{spec.name}|{workers:2d}c] ({idx}/{len(spec.cases)}) ({spec.m:2d},{n:2d}) {act:<8s} | "
                    f"lam={res['lam']:13.9f} (vs_hist={dh:>9s}) | hits={res['hits']:>8s} | "
                    f"cone={res['cone']:<6s} | f={res['t_find']:.1f}s c={res['t_cert']:.1f}s | "
                    f"nnz=({res['row_nnz']})\n"
                )
            else:
                msg = (
                    f"[{spec.name}|{workers:2d}c] ({idx}/{len(spec.cases)}) ({spec.m:2d},{n:2d}) FAIL     | "
                    f"{res.get('reason')} | wall={res['wall_s']:.1f}s\n"
                )
            log_fp.write(msg)
            log_fp.flush()
            with print_lock:
                sys.stdout.write(msg)
                sys.stdout.flush()

    results_out.append({
        "stream": spec,
        "workers": workers,
        "cases": case_results,
        "wall_s": round(time.perf_counter() - t_stream, 2),
        "log_path": log_path,
    })


# ---------------------------------------------------------------------------
# Main CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Dynamic 36-core Ubuntu AMD campaign scheduler for the Generalized "
            "Prince Rupert m = 8..25, n <= 50 frontier (Riemannian L-BFGS + "
            "reduced-space 100-dps certify + automatic direct-sum lifting)."
        )
    )
    parser.add_argument(
        "selectors",
        nargs="*",
        help="Optional stream/dimension/pair filters (e.g., m8 m9 m12_r1 12_25).",
    )
    parser.add_argument(
        "--wave",
        choices=["repairs", "m8-12", "m13-18", "m19-25", "all"],
        default="repairs",
        help=(
            "Target wave: 'repairs' (minimal ~35-45 coprime cases clearing ALL "
            "remaining historical violations & (9,25); default), 'm8-12', "
            "'m13-18', 'm19-25', or 'all'."
        ),
    )
    parser.add_argument(
        "--m-range",
        type=int,
        nargs=2,
        metavar=("M_MIN", "M_MAX"),
        default=[8, 25],
        help="Inclusive m bounds (default: 8 25).",
    )
    parser.add_argument(
        "--n-max", type=int, default=50,
        help="Maximum n inclusive (default: 50).",
    )
    parser.add_argument(
        "--cores", type=int, default=36,
        help="Total concurrent worker-core budget across active streams (default: 36).",
    )
    parser.add_argument(
        "--max-stream-cores", type=int, default=12,
        help="Maximum nominal cores per individual stream so streams overlap cleanly (default: 12).",
    )
    parser.add_argument(
        "--r-scale", type=float, default=1.0,
        help="Multiplier for default dimension-scaled (R_min, R_max) budgets (default: 1.0).",
    )
    parser.add_argument(
        "--r-min", type=int, default=None,
        help="Explicit override for starting restarts R_min per case.",
    )
    parser.add_argument(
        "--r-max", type=int, default=None,
        help="Explicit override for maximum cumulative restarts R_max per case.",
    )
    parser.add_argument(
        "--slp-max-iter", type=int, default=80,
        help="Phase-2 exact tangent-SLP iterations per restart passed to find_opt.py (default: 80).",
    )
    parser.add_argument(
        "--local-dir", default="Local",
        help="Local workspace directory (default: Local).",
    )
    parser.add_argument(
        "--global-dir", default="Global",
        help="Global workspace directory (default: Global).",
    )
    parser.add_argument(
        "--results", default="Archive/ResultsCombinedOrig.txt",
        help="Historical table for floor checks and post-run audit (default: ResultsCombinedOrig.txt).",
    )
    parser.add_argument(
        "--dps", type=int, default=100,
        help="Decimal precision digits for certify.py (default: 100).",
    )
    parser.add_argument(
        "--seed", type=int, default=42,
        help="Base RNG seed for deterministic per-batch seeding (default: 42).",
    )
    parser.add_argument(
        "--find-timeout", type=float, default=3600.0,
        help="Timeout in seconds per find_opt.py batch (default: 3600).",
    )
    parser.add_argument(
        "--ideal-timeout", type=float, default=180.0,
        help="Timeout in seconds per build_ideal.py call (default: 180).",
    )
    parser.add_argument(
        "--cert-timeout", type=float, default=300.0,
        help="Timeout in seconds per certify.py call (default: 300).",
    )
    parser.add_argument(
        "--nice", type=int, default=5,
        help="Process niceness increment applied to runner and children (default: 5).",
    )
    parser.add_argument(
        "--include-composite", action="store_true",
        help="Also run numerical discovery on composite pairs (default: coprime only + auto DirectSum lift).",
    )
    parser.add_argument(
        "--no-lift", action="store_true",
        help="Skip automatic post-wave `seed_crystals.py` DirectSum lifting.",
    )
    parser.add_argument(
        "--no-audit", action="store_true",
        help="Skip automatic post-wave `audit_table.py` audit report.",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Inspect discovered targets, stream plan, and core shares, then exit.",
    )
    args = parser.parse_args()

    script_dir = Path(__file__).resolve().parent
    if not (script_dir / "certify.py").is_file() and (script_dir.parent / "certify.py").is_file():
        script_dir = script_dir.parent
    for req in ("find_opt.py", "build_ideal.py", "certify.py"):
        if not (script_dir / req).is_file():
            print(f"[ERROR] Required script '{req}' not found in {script_dir}", file=sys.stderr)
            sys.exit(1)

    m_min, m_max = int(args.m_range[0]), int(args.m_range[1])
    local_dir = Path(args.local_dir)
    local_dir.mkdir(parents=True, exist_ok=True)

    local_map = scan_local_certified(local_dir)
    hist_map = load_historical_table(args.results)
    targets_map = discover_wave_targets(
        args.wave, m_min, m_max, args.n_max, local_map, hist_map,
        include_composite=args.include_composite,
    )

    streams = group_into_streams(targets_map, args.cores, args.max_stream_cores, args)
    streams = filter_streams(streams, args.selectors)

    total_cases = sum(len(s.cases) for s in streams)
    hostname = socket.gethostname()

    print("=" * 108)
    print(f"Generalized Prince Rupert Phase C Campaign Scheduler (m = {m_min}..{m_max}, n <= {args.n_max})")
    print("=" * 108)
    print(f"Host        : {hostname} | Workdir: {Path.cwd()}")
    print(f"Python      : {sys.executable} ({sys.version.split()[0]})")
    print(f"Started     : {now_stamp()} | PID={os.getpid()} | nice=+{args.nice}")
    print(
        f"Wave / Plan : wave={args.wave} | streams={len(streams)} | cases={total_cases} | "
        f"Local certified={len(local_map)} | composite_mode={'search' if args.include_composite else 'auto-lift'}"
    )
    print(
        f"Budget      : cores={args.cores} (max_per_stream={args.max_stream_cores}) | "
        f"r_scale={args.r_scale} | dps={args.dps} | cert_to={args.cert_timeout:.0f}s"
    )
    cpu_lines = collect_cpu_summary()
    if cpu_lines:
        print("-" * 108)
        for ln in cpu_lines:
            print("  " + ln)
    print("-" * 108)

    if not streams:
        print("[OK] No pending target pairs match this wave/selection!")
        return

    print(
        f"  {'stream':<8s} {'(m,r)':>7s} {'nom_c':>5s} {'R_min..max':>11s} {'cnt':>3s}  targets (n [reasons])"
    )
    print("  " + "-" * 104)
    for s in streams:
        rm_s = f"{s.r_min_max[0]}..{s.r_min_max[1]}"
        t_parts = [f"{n}[{','.join(rl[:2])}]" for n, rl in s.cases]
        t_disp = ", ".join(t_parts)
        if len(t_disp) > 64:
            t_disp = t_disp[:61] + "..."
        print(f"  {s.name:<8s} ({s.m:2d},{s.r:2d}) {s.req_cores:5d} {rm_s:>11s} {len(s.cases):3d}  {t_disp}")
    print("=" * 108, flush=True)

    if args.dry_run:
        print(f"[dry-run] Verified {total_cases} target pair(s) across {len(streams)} stream(s). Exiting.")
        return

    if args.nice > 0 and hasattr(os, "nice"):
        try:
            os.nice(args.nice)
        except OSError as exc:
            print(f"[WARN] Could not apply os.nice({args.nice}): {exc}", file=sys.stderr)

    env = build_pinned_env()
    state_lock = threading.Lock()
    print_lock = threading.Lock()
    proc_lock = threading.Lock()
    active_procs = set()

    def _shutdown_all(signum=None, _frame=None):
        with print_lock:
            print(
                f"\n[{now_stamp()}] Signal {signum} received; terminating {len(active_procs)} active child process(es)...",
                file=sys.stderr,
                flush=True,
            )
        with proc_lock:
            procs_snap = list(active_procs)
        for p in procs_snap:
            try:
                os.killpg(os.getpgid(p.pid), signal.SIGTERM)
            except Exception:
                try:
                    p.terminate()
                except Exception:
                    pass
        sys.exit(130)

    signal.signal(signal.SIGTERM, _shutdown_all)

    pending = list(streams)
    running = []      # list of (thread, spec, alloc_cores, result_bucket)
    finished = []
    used_cores = 0
    t_all = time.perf_counter()

    try:
        while pending or running:
            while pending:
                free_cores = args.cores - used_cores
                idx, alloc = choose_next_stream(pending, free_cores, args.cores, args.max_stream_cores)
                if idx is None:
                    break
                spec = pending.pop(idx)
                bucket = []
                th = threading.Thread(
                    target=run_stream_thread,
                    args=(
                        spec, alloc, script_dir, local_dir, local_map, hist_map,
                        state_lock, print_lock, args, env, active_procs, proc_lock, bucket,
                    ),
                    daemon=True,
                )
                th.start()
                running.append((th, spec, alloc, bucket))
                used_cores += alloc
                with print_lock:
                    act_s = ", ".join(f"{sp.name}({al}c)" for _, sp, al, _ in running)
                    print(
                        f"[{now_stamp()}] LAUNCH {spec.name} ({alloc}c, {len(spec.cases)} case(s)) | "
                        f"active={used_cores}/{args.cores}c [{act_s}] | queued={len(pending)}",
                        flush=True,
                    )

            if not running:
                break

            time.sleep(0.5)
            still = []
            for th, spec, alloc, bucket in running:
                if not th.is_alive():
                    th.join(timeout=2.0)
                    used_cores -= alloc
                    if bucket:
                        finished.append(bucket[0])
                        n_ok = sum(1 for c in bucket[0]["cases"] if c["ok"])
                        n_tot = len(bucket[0]["cases"])
                        w_s = bucket[0]["wall_s"]
                    else:
                        n_ok, n_tot, w_s = 0, len(spec.cases), 0.0
                    with print_lock:
                        print(
                            f"[{now_stamp()}] DONE   {spec.name} ({n_ok}/{n_tot} ok) in {w_s:.1f}s "
                            f"| freed {alloc}c | done_streams={len(finished)}/{len(streams)} | queued={len(pending)}",
                            flush=True,
                        )
                else:
                    still.append((th, spec, alloc, bucket))
            running = still
    except KeyboardInterrupt:
        _shutdown_all(signum="SIGINT")

    total_wall = time.perf_counter() - t_all
    all_case_res = [c for f in finished for c in f["cases"]]
    n_ok = sum(1 for c in all_case_res if c["ok"])
    n_inst = sum(1 for c in all_case_res if c.get("installed"))
    n_fail = sum(1 for c in all_case_res if not c["ok"])

    print("\n" + "=" * 108)
    print(
        f"Wave '{args.wave}' finished at {now_stamp()} | wall={total_wall:.1f}s | "
        f"certified={n_ok}/{len(all_case_res)} | installed={n_inst} | failed={n_fail}"
    )
    print("=" * 108, flush=True)

    # --- Post-Wave Step 1: Automatic DirectSum lifting via seed_crystals.py ---
    seed_script = script_dir / "seed_crystals.py"
    if (not args.no_lift) and seed_script.is_file():
        lift_workers = max(1, min(args.cores, 12))
        print(
            f"\n[{now_stamp()}] Running post-wave DirectSum lift via seed_crystals.py "
            f"(m=8..25, n<={args.n_max}, workers={lift_workers})...",
            flush=True,
        )
        subprocess.run(
            [
                sys.executable,
                str(seed_script),
                "--m-range", "8", "25",
                "--n-max", str(args.n_max),
                "--local-dir", str(local_dir),
                "--global-dir", str(args.global_dir),
                "--results", str(args.results),
                "--only-missing",
                "--workers", str(lift_workers),
                "--dps", str(args.dps),
            ],
            env=env,
            check=False,
        )

        # Also refresh any existing Local/ composite whose coprime base improved
        stale_pairs = []
        loc_after = {}
        for rdir in sorted(local_dir.glob("rupert_*_*")):
            parts = rdir.name.split("_")
            if len(parts) != 3 or not (parts[1].isdigit() and parts[2].isdigit()):
                continue
            cm, cn = int(parts[1]), int(parts[2])
            if cm > 25 or cn > args.n_max:
                continue
            cd = _load_json_quiet(rdir / f"cert_{cm:03d}_{cn:03d}.json")
            if not isinstance(cd, dict) or not cd.get("local_optimality_certified", False):
                continue
            pv = cd.get("primal_verification") or {}
            lam_d = _to_dec(pv.get("lambda_exact_str"))
            if lam_d is not None and lam_d > 0:
                loc_after[(cm, cn)] = lam_d.sqrt()
        for (cm, cn), l_cur in sorted(loc_after.items()):
            cg = math.gcd(cm, cn)
            if cg > 1 and (cn % cm != 0):
                base_l = loc_after.get((cm // cg, cn // cg))
                if base_l is not None and l_cur < base_l - Decimal("1e-8"):
                    stale_pairs.append(f"{cm},{cn}")
        if stale_pairs:
            print(
                f"\n[{now_stamp()}] Refreshing {len(stale_pairs)} stale Local/ composite(s) "
                f"via seed_crystals.py --force: {' '.join(stale_pairs)}",
                flush=True,
            )
            subprocess.run(
                [
                    sys.executable,
                    str(seed_script),
                    *stale_pairs,
                    "--local-dir", str(local_dir),
                    "--global-dir", str(args.global_dir),
                    "--results", str(args.results),
                    "--force",
                    "--workers", str(min(lift_workers, len(stale_pairs))),
                    "--dps", str(args.dps),
                ],
                env=env,
                check=False,
            )

    # --- Post-Wave Step 2: Automatic full 1..25 invariant audit ---
    audit_script = script_dir / "audit_table.py"
    hist_path = Path(args.results)
    if (not args.no_audit) and audit_script.is_file() and hist_path.is_file():
        audit_out = local_dir / f"audit_m1_to_m25_n{args.n_max}_{args.wave}.txt"
        print(f"\n[{now_stamp()}] Running audit_table.py (m=1..25, n<={args.n_max}) -> {audit_out}...", flush=True)
        p_aud = subprocess.run(
            [
                sys.executable,
                str(audit_script),
                "--results", str(hist_path),
                "--local-dir", str(local_dir),
                "--global-dir", str(args.global_dir),
                "--m-range", "1", "25",
                "--n-max", str(args.n_max),
                "--max-violations", "80",
                "--out-txt", str(audit_out),
            ],
            env=env,
            text=True,
            capture_output=True,
            check=False,
        )
        for ln in p_aud.stdout.splitlines():
            if any(k in ln for k in ("INVARIANT AUDIT:", "[I1]", "[I2]", "[I3]", "[I4]", "[I5]", "Significant (|dl|")):
                print("  " + ln)
        print(f"  Full report written -> {audit_out}", flush=True)

    if n_fail > 0:
        sys.exit(1)


if __name__ == "__main__":
    main()