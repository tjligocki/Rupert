#!/usr/bin/env python3
"""
survey_local.py — Parameterized Layer 1 empirical discovery & exact local
certification sweep for the Generalized Prince Rupert Problem (any m <= n).

Runs the dimension-agnostic Layer 1 pipeline across a range of n for a fixed m:

    find_opt.py -> build_ideal.py -> eliminate.py -> certify.py

and stores all outputs strictly separated from global proofs under:

    <base-dir>/rupert_MMM_NNN/          (default base-dir: Local)
        find_MMM_NNN.json
        ideal_MMM_NNN.json
        elim_MMM_NNN.json               (when elimination succeeds)
        cert_MMM_NNN.json               (when certification runs)
        summary_MMM_NNN.txt

plus a sweep-level crystallization table and JSON roll-up in <base-dir>/:

    <base-dir>/survey_mMMM_NSTART_NEND.txt
    <base-dir>/survey_mMMM_NSTART_NEND.json

Strict epistemic provenance:
  - Never emits EXACT_GLOBAL_PROVEN from Layer 1 alone (all certified outputs
    remain EXACT_LOCAL_CERTIFIED or CONJECTURED_PSLQ).
  - Never silently falls back to PSLQ when exact elimination times out or fails;
    PSLQ fallback runs ONLY when --pslq-on-timeout is explicitly passed and is
    strictly tagged CONJECTURED_PSLQ.
  - Even if exact elimination times out, certify.py is still invoked on the
    build_ideal.py output so polished lambda, |J|, KKT, and sharpness diagnostics
    are recorded cleanly.
"""

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import sys
import time

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


# ---------------------------------------------------------------------------
# Adaptive restart budget, batch merging, and Lemma 1 peeling-floor helpers
# ---------------------------------------------------------------------------

def default_adaptive_floor(m, r):
    """
    Lightweight (m, r)-aware starting restart budget R_min(m, r) for --adaptive:
      - m = 1: 10
      - r = 0: 20 (exact optimum lambda* = q is trivial)
      - r != 0, m >= 2: 25 * 2^(m - 2), capped at 400
    """
    if m == 1:
        return 10
    if r == 0:
        return 20
    return min(400, 25 * (2 ** max(0, m - 2)))


def lookup_peeling_floor(m, n, base_dir, known_lambdas):
    """
    Compute the exact mathematical lower bound on lambda*(m, n) from:
      - Integer floor q = n // m (strictly exceeded when r > 0), and
      - Lemma 1 (Exact Pure-Row Peeling): lambda*(m, n) >= lambda*(m, n - m) + 1
        using either the current sweep's in-memory records or existing artifacts
        under base_dir/rupert_MMM_{N-M}/.
    Returns (floor_float, source_str).
    """
    q, _r = divmod(n, m)
    floor_val = float(q)
    source = f"q={q}"

    n_prev = n - m
    if n_prev < m:
        return floor_val, source

    lam_prev = known_lambdas.get(n_prev)
    if lam_prev is None:
        prev_tag = f"{m:03d}_{n_prev:03d}"
        prev_dir = base_dir / f"rupert_{prev_tag}"
        candidates_disk = (
            (
                f"cert_{prev_tag}.json",
                lambda d: (
                    (d.get("primal_verification") or {}).get("lambda_exact_str")
                    if d.get("status") != "REJECTED_NONOPTIMAL"
                    and (d.get("primal_verification") or {}).get("passed", True)
                    else None
                ),
            ),
            (
                f"elim_{prev_tag}.json",
                lambda d: (
                    (d.get("root_isolation") or {}).get("lambda_decimal_str")
                    if d.get("status") != "REJECTED_NONOPTIMAL"
                    else None
                ),
            ),
            (
                f"find_{prev_tag}.json",
                lambda d: (
                    d["candidates"][0]["lambda_float"]
                    if d.get("candidates")
                    and float(d["candidates"][0].get("ortho_residual", 0.0)) < 1e-8
                    else None
                ),
            ),
        )
        for fname, extractor in candidates_disk:
            fp = prev_dir / fname
            if fp.is_file():
                try:
                    val = extractor(json.loads(fp.read_text(encoding="utf-8")))
                    if val is not None:
                        lam_prev = float(val)
                        break
                except Exception:
                    continue

    if lam_prev is not None:
        peeled = lam_prev + 1.0
        if peeled > floor_val + 1e-12:
            floor_val = peeled
            source = f"({m},{n_prev})+1"

    return floor_val, source


def merge_find_results(base_data, new_data, lam_tol=1e-7):
    """
    Merge two find_opt.py JSON outputs from independent restart batches into a
    single schema-compatible find_opt.py dict, summing hit_counts on matching
    lambda clusters and preserving the tightest M_float representative.
    """
    if base_data is None:
        merged = json.loads(json.dumps(new_data))
        sm = merged.setdefault("search_meta", {})
        sm.setdefault(
            "adaptive_batches",
            [
                {
                    "restarts": int(sm.get("restarts", 0)),
                    "seed": sm.get("seed"),
                    "wall_seconds": sm.get("wall_seconds", 0.0),
                    "best_lambda": (
                        merged["candidates"][0]["lambda_float"]
                        if merged.get("candidates")
                        else None
                    ),
                }
            ],
        )
        return merged

    merged = json.loads(json.dumps(base_data))
    sm_b = merged.setdefault("search_meta", {})
    sm_n = new_data.get("search_meta") or {}
    offset = int(sm_b.get("restarts", 0))
    add_r = int(sm_n.get("restarts", 0))
    prev_wall = float(sm_b.get("wall_seconds", 0.0))
    prev_best = (
        merged["candidates"][0]["lambda_float"] if merged.get("candidates") else None
    )

    batches = list(
        sm_b.get("adaptive_batches")
        or [
            {
                "restarts": offset,
                "seed": sm_b.get("seed"),
                "wall_seconds": prev_wall,
                "best_lambda": prev_best,
            }
        ]
    )

    clusters = list(merged.get("candidates") or [])
    for cand in new_data.get("candidates") or []:
        lam_c = float(cand["lambda_float"])
        M_c = float(cand["M_float"])
        match_idx = None
        for idx, existing in enumerate(clusters):
            lam_e = float(existing["lambda_float"])
            if abs(lam_c - lam_e) <= lam_tol * max(1.0, abs(lam_e)):
                match_idx = idx
                break
        if match_idx is not None:
            existing = clusters[match_idx]
            new_hits = int(existing.get("hit_count", 0)) + int(cand.get("hit_count", 0))
            if M_c < float(existing["M_float"]):
                rep = dict(cand)
                rep["hit_count"] = new_hits
                if rep.get("best_restart") is not None:
                    rep["best_restart"] = int(rep["best_restart"]) + offset
                clusters[match_idx] = rep
            else:
                existing["hit_count"] = new_hits
        else:
            rep = dict(cand)
            if rep.get("best_restart") is not None:
                rep["best_restart"] = int(rep["best_restart"]) + offset
            clusters.append(rep)

    clusters.sort(key=lambda c: (float(c["M_float"]), -int(c.get("hit_count", 0))))
    for i, c in enumerate(clusters):
        c["candidate_id"] = i

    merged["candidates"] = clusters
    sm_b["restarts"] = offset + add_r
    sm_b["converged"] = int(sm_b.get("converged", 0)) + int(sm_n.get("converged", 0))
    sm_b["distinct_total"] = len(clusters)
    sm_b["wall_seconds"] = round(prev_wall + float(sm_n.get("wall_seconds", 0.0)), 4)
    batches.append(
        {
            "restarts": add_r,
            "seed": sm_n.get("seed"),
            "wall_seconds": sm_n.get("wall_seconds", 0.0),
            "best_lambda": (
                new_data["candidates"][0]["lambda_float"]
                if new_data.get("candidates")
                else None
            ),
        }
    )
    sm_b["adaptive_batches"] = batches
    return merged


def evaluate_adaptive_state(
    find_data, q, r, peeling_floor, target_hits, rugged_hit_frac, improved_in_last_batch=False
):
    """
    Evaluate stopping / escalation triggers on merged find_opt.py results.
    Returns (escalation_reasons, stats_dict).
    """
    cands = (find_data or {}).get("candidates") or []
    sm = (find_data or {}).get("search_meta") or {}
    total_r = int(sm.get("restarts", 0))
    if not cands or total_r <= 0:
        return ["no_candidates"], {
            "total_restarts": total_r,
            "top_hits": 0,
            "hit_frac": 0.0,
            "best_lambda": None,
            "distinct_above_q": 0,
            "peeling_violated": True,
        }

    c0 = cands[0]
    best_lam = float(c0["lambda_float"])
    top_hits = int(c0.get("hit_count", 0))
    hit_frac = top_hits / float(total_r)
    distinct_above_q = sum(1 for c in cands if float(c["lambda_float"]) > float(q) + 1e-6)

    peel_tol = 1e-7
    peeling_violated = False
    if peeling_floor is not None and best_lam < peeling_floor - peel_tol:
        peeling_violated = True
    elif r > 0 and best_lam <= float(q) + peel_tol:
        peeling_violated = True

    reasons = []
    if peeling_violated:
        reasons.append("peeling_floor")
    if improved_in_last_batch:
        reasons.append("recent_improvement")
    if top_hits < target_hits:
        reasons.append(f"low_hits({top_hits}<{target_hits})")
    if r != 0 and distinct_above_q >= 2 and hit_frac < rugged_hit_frac:
        reasons.append(f"rugged({distinct_above_q}cl,{hit_frac:.1%})")

    stats = {
        "total_restarts": total_r,
        "top_hits": top_hits,
        "hit_frac": hit_frac,
        "best_lambda": best_lam,
        "distinct_above_q": distinct_above_q,
        "peeling_violated": peeling_violated,
    }
    return reasons, stats


# ---------------------------------------------------------------------------
# Formatting & compact diagnostic helpers
# ---------------------------------------------------------------------------

def row_nnz_compact(sign_matrix):
    """Compact sorted row-support histogram, e.g. '1:6 2:4'."""
    if not sign_matrix:
        return "-"
    cnt = Counter(sum(1 for v in row if int(v) != 0) for row in sign_matrix)
    return " ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))


def short_status_label(status):
    """Map verbose pipeline status strings to compact table labels."""
    mapping = {
        "EXACT_LOCAL_CERTIFIED": "LOCAL_CERT",
        "EXACT_GLOBAL_PROVEN": "LOCAL_CERT*",
        "CONJECTURED_PSLQ": "PSLQ_CONJ",
        "EXACT_ALGEBRAIC_UNVERIFIED": "ALG_UNVER",
        "NUMERICAL_ONLY": "NUM_ONLY",
        "REJECTED_NONOPTIMAL": "REJECTED",
        "FIND_ERROR": "FIND_ERR",
        "IDEAL_ERROR": "IDEAL_ERR",
        "CERT_ERROR": "CERT_ERR",
    }
    return mapping.get(status, str(status)[:11])


def short_cert_label(cert_type):
    """Compact second-order certification tag."""
    if not cert_type:
        return "-"
    mapping = {
        "REGIME_A_SHARP_VERTEX": "SHARP_VTX",
        "REGIME_B_QUADRATIC_SOSC": "SOSC_QUAD",
        "REGIME_B_STRICT_SOSC": "SOSC_STR",
        "REGIME_B_SOSC_PASSED": "SOSC_OK",
        "SONC_VIOLATED": "SONC_FAIL",
        "SONC_FAILED": "SONC_FAIL",
        "INCONCLUSIVE_DEGENERATE_SECOND_ORDER": "INCONCL",
        "INCONCLUSIVE": "INCONCL",
    }
    return mapping.get(cert_type, str(cert_type)[:10])


def tail_error(stderr_text, max_chars=180):
    """Extract the most informative trailing line from a failed subprocess stderr."""
    if not stderr_text:
        return ""
    lines = [ln.strip() for ln in stderr_text.strip().splitlines() if ln.strip()]
    msg = lines[-1] if lines else ""
    return msg if len(msg) <= max_chars else (msg[: max_chars - 3] + "...")


def run_stage(cmd, stdin_text=None, timeout=None):
    """
    Execute a pipeline stage subprocess and return
    (returncode, stdout, stderr, wall_seconds, timed_out).
    """
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            input=stdin_text,
            text=True,
            capture_output=True,
            timeout=timeout,
        )
        return proc.returncode, proc.stdout, proc.stderr, time.perf_counter() - t0, False
    except subprocess.TimeoutExpired as exc:
        out_s = exc.stdout if isinstance(exc.stdout, str) else ""
        err_s = exc.stderr if isinstance(exc.stderr, str) else ""
        return -1, out_s, err_s, time.perf_counter() - t0, True


# ---------------------------------------------------------------------------
# Single-case Layer 1 driver
# ---------------------------------------------------------------------------

def build_record_from_artifacts(m, n, find_data, ideal_data, elim_data, cert_data, meta):
    """Assemble a uniform summary record for one (m, n) case from stage JSONs."""
    q, r = divmod(n, m)

    # Extract find_opt basin stats
    hit_str = "-"
    lam_num = None
    M_num = None
    if find_data and find_data.get("candidates"):
        c0 = find_data["candidates"][0]
        restarts = (find_data.get("search_meta") or {}).get("restarts")
        hits = c0.get("hit_count")
        if hits is not None and restarts:
            hit_str = f"{hits}/{restarts}"
        lam_num = c0.get("lambda_float")
        M_num = c0.get("M_float")

    # Extract active-set geometry (prefer ideal_data, since certify.py omits sign_matrix)
    sign_matrix = (
        (ideal_data or {}).get("sign_matrix")
        or (elim_data or {}).get("sign_matrix")
        or (cert_data or {}).get("sign_matrix")
    )
    inact_rows = (ideal_data or {}).get("inactive_rows")
    if inact_rows is None:
        inact_rows = (elim_data or {}).get("inactive_rows")
    if inact_rows is None:
        inact_rows = (cert_data or {}).get("inactive_rows")
    num_inactive = len(inact_rows) if isinstance(inact_rows, list) else None
    ideal_type = ((ideal_data or {}).get("ideal") or {}).get("type")

    # Extract certified / polished metrics
    status = "NUMERICAL_ONLY"
    local_certified = False
    cert_type = None
    kkt_ok = None
    gamma_rank = None
    gamma_pd = None
    lam_str = None
    M_str = None
    stiefel_res = None
    poly_k_res = None
    poly_lam = None
    poly_M = None

    if cert_data:
        status = cert_data.get("status", "NUMERICAL_ONLY")
        local_certified = bool(cert_data.get("local_optimality_certified", False))
        pv = cert_data.get("primal_verification") or {}
        lam_str = pv.get("lambda_exact_str")
        M_str = pv.get("M_exact_str")
        stiefel_res = pv.get("stiefel_max_residual")
        poly_k_res = pv.get("minpoly_lambda_residual")
        if lam_str is not None:
            try:
                lam_num = float(lam_str)
            except Exception:
                pass
        if M_str is not None:
            try:
                M_num = float(M_str)
            except Exception:
                pass
        thm_a = cert_data.get("theorem_A") or {}
        if thm_a.get("num_inactive") is not None:
            num_inactive = int(thm_a["num_inactive"])
        kkt = cert_data.get("theorem1_kkt") or {}
        kkt_ok = kkt.get("satisfied")
        gamma_rank = kkt.get("Gamma_rank")
        gamma_pd = kkt.get("Gamma_positive_definite")
        so = cert_data.get("theorem2_3_second_order") or {}
        cert_type = so.get("certification_type")
        poly_lam = cert_data.get("poly_lambda")
        poly_M = cert_data.get("poly_M")
    elif elim_data:
        status = elim_data.get("status", "EXACT_ALGEBRAIC_UNVERIFIED")
        poly_lam = elim_data.get("poly_lambda")
        poly_M = elim_data.get("poly_M")
        ri = elim_data.get("root_isolation") or {}
        lam_str = ri.get("lambda_decimal_str")
        M_str = ri.get("M_decimal_str")
    elif ideal_data:
        status = ideal_data.get("status", "NUMERICAL_ONLY")

    if meta.get("fatal_stage"):
        status = meta["fatal_stage"]

    delta = (float(lam_num) - float(q)) if lam_num is not None else None
    deg_k = poly_lam.get("degree") if isinstance(poly_lam, dict) else None
    deg_M = poly_M.get("degree") if isinstance(poly_M, dict) else None

    # Compute audit flags (peeling-floor violation, low hits, rugged saturation)
    flags = list(meta.get("flags") or [])
    peeling_floor = meta.get("peeling_floor")
    if lam_num is not None and peeling_floor is not None:
        if float(lam_num) < float(peeling_floor) - 1e-7 or (r > 0 and float(lam_num) <= float(q) + 1e-7):
            if "PEEL_WARN" not in flags:
                flags.append("PEEL_WARN")
    meta["flags"] = flags

    return {
        "m": m,
        "n": n,
        "q": q,
        "r": r,
        "tag": f"{m:03d}_{n:03d}",
        "status": status,
        "local_optimality_certified": local_certified,
        "lambda_float": lam_num,
        "delta_float": delta,
        "M_float": M_num,
        "lambda_exact_str": lam_str,
        "M_exact_str": M_str,
        "hits": hit_str,
        "flags": flags,
        "num_inactive": num_inactive,
        "row_nnz": row_nnz_compact(sign_matrix),
        "ideal_type": ideal_type,
        "cert_type": cert_type,
        "kkt_satisfied": kkt_ok,
        "Gamma_rank": gamma_rank,
        "Gamma_positive_definite": gamma_pd,
        "stiefel_max_residual": stiefel_res,
        "minpoly_lambda_residual": poly_k_res,
        "deg_P_lambda": deg_k,
        "deg_P_M": deg_M,
        "poly_lambda": poly_lam,
        "poly_M": poly_M,
        "stage_meta": meta,
    }


def format_case_summary(rec, run_dir):
    """Build a crisp single-case text card saved as summary_MMM_NNN.txt."""
    peel_f = rec["stage_meta"].get("peeling_floor")
    peel_src = rec["stage_meta"].get("peeling_source")
    peel_str = f"{peel_f:.12f} (from {peel_src})" if peel_f is not None else "-"
    flags_str = ", ".join(rec.get("flags") or []) or "none"
    lines = [
        "========================================================================",
        f"Local Discovery & Certification Card: (m={rec['m']}, n={rec['n']}) "
        f"[q={rec['q']}, r={rec['r']}]",
        "========================================================================",
        f"Run directory : {run_dir}",
        f"Status        : {rec['status']} (local_certified={rec['local_optimality_certified']})",
        f"Basin hits    : {rec['hits']} | Flags: {flags_str}",
        f"Peeling floor : {peel_str}",
        f"Inactive |J|  : {rec['num_inactive']}",
        f"Row nnz       : {rec['row_nnz']}",
        f"Ideal / Cert  : {rec['ideal_type']} / {rec['cert_type']}",
        f"KKT / Gamma   : satisfied={rec['kkt_satisfied']}, rank={rec['Gamma_rank']}, PD={rec['Gamma_positive_definite']}",
        f"Stage timing  : {rec['stage_meta'].get('timings_s')}",
        "",
    ]
    if rec["lambda_exact_str"] or rec["lambda_float"] is not None:
        lam_disp = rec["lambda_exact_str"] or f"{rec['lambda_float']:.15f}"
        M_disp = rec["M_exact_str"] or (f"{rec['M_float']:.15f}" if rec["M_float"] is not None else "?")
        delta_disp = f"{rec['delta_float']:.15f}" if rec["delta_float"] is not None else "?"
        lines.extend([
            f"lambda = f(m,n)^2 = {lam_disp}",
            f"delta  = lam - q  = {delta_disp}",
            f"M      = 1/f(m,n) = {M_disp}",
            f"Residuals         : stiefel={rec['stiefel_max_residual']}, poly_k={rec['minpoly_lambda_residual']}",
            "",
        ])

    pL = rec.get("poly_lambda")
    pM = rec.get("poly_M")
    if isinstance(pL, dict):
        lines.extend([
            f"P_lambda(k) [deg {pL.get('degree')}, irred={pL.get('irreducible')}]:",
            f"  SymPy      : {pL.get('expr_sympy')}",
            f"  Mathematica: {pL.get('expr_mathematica')}",
            "",
        ])
    if isinstance(pM, dict):
        lines.extend([
            f"P_M(M)      [deg {pM.get('degree')}, irred={pM.get('irreducible')}]:",
            f"  SymPy      : {pM.get('expr_sympy')}",
            f"  Mathematica: {pM.get('expr_mathematica')}",
            "",
        ])

    notes = rec["stage_meta"].get("notes") or []
    if notes:
        lines.append("Notes:")
        for note in notes:
            lines.append(f"  - {note}")
        lines.append("")

    return "\n".join(lines)


def survey_one_case(m, n, base_dir, script_dir, args, known_lambdas=None):
    """Run find_opt -> build_ideal -> eliminate -> certify for a single (m, n)."""
    q, r = divmod(n, m)
    tag = f"{m:03d}_{n:03d}"
    run_dir = base_dir / f"rupert_{tag}"
    run_dir.mkdir(parents=True, exist_ok=True)

    find_path = run_dir / f"find_{tag}.json"
    ideal_path = run_dir / f"ideal_{tag}.json"
    elim_path = run_dir / f"elim_{tag}.json"
    cert_path = run_dir / f"cert_{tag}.json"
    summary_path = run_dir / f"summary_{tag}.txt"

    peeling_floor, peeling_source = lookup_peeling_floor(
        m, n, base_dir, known_lambdas or {}
    )

    # Adaptive restart bounds for this (m, n)
    if args.adaptive:
        r_min = args.restarts_min if args.restarts_min is not None else default_adaptive_floor(m, r)
        if args.restarts_max is not None:
            r_max = max(r_min, args.restarts_max)
        else:
            r_max = max(r_min, (2 * r_min) if (r == 0 or m == 1) else (8 * r_min))
    else:
        r_min = args.restarts
        r_max = args.restarts

    timings = {}
    notes = []
    flags = []
    meta = {
        "resumed_full": False,
        "adaptive": bool(args.adaptive),
        "restarts_min": r_min,
        "restarts_max": r_max,
        "peeling_floor": peeling_floor,
        "peeling_source": peeling_source,
        "flags": flags,
        "elim_backend_used": None,
        "elim_timed_out": False,
        "fatal_stage": None,
        "timings_s": timings,
        "notes": notes,
    }

    good_statuses = {"EXACT_LOCAL_CERTIFIED", "EXACT_GLOBAL_PROVEN"}
    if args.pslq_on_timeout:
        good_statuses.add("CONJECTURED_PSLQ")

    cert_prev = None
    find_prev = None
    ideal_prev = None
    elim_prev = None
    if args.resume:
        for p, slot in ((cert_path, "cert"), (find_path, "find"), (ideal_path, "ideal"), (elim_path, "elim")):
            if p.is_file():
                try:
                    loaded = json.loads(p.read_text(encoding="utf-8"))
                    if slot == "cert":
                        cert_prev = loaded
                    elif slot == "find":
                        find_prev = loaded
                    elif slot == "ideal":
                        ideal_prev = loaded
                    elif slot == "elim":
                        elim_prev = loaded
                except Exception:
                    pass

    cert_prev_good = (
        isinstance(cert_prev, dict)
        and cert_prev.get("status") in good_statuses
        and cert_prev.get("poly_lambda") is not None
    )

    # Full resume check
    if args.resume and cert_prev_good:
        can_full_resume = True
        if args.adaptive:
            if find_prev is None:
                can_full_resume = False
            else:
                reasons_prev, stats_prev = evaluate_adaptive_state(
                    find_prev, q, r, peeling_floor, args.target_hits, args.rugged_hit_frac
                )
                if reasons_prev and stats_prev["total_restarts"] < r_max:
                    can_full_resume = False
                elif reasons_prev and stats_prev["total_restarts"] >= r_max:
                    if stats_prev["top_hits"] < args.target_hits:
                        flags.append("LOW_HITS")
                    if stats_prev["peeling_violated"]:
                        flags.append("PEEL_WARN")
                    if r != 0 and stats_prev["distinct_above_q"] >= 2 and stats_prev["hit_frac"] < args.rugged_hit_frac:
                        flags.append("RUGGED")
        if can_full_resume:
            meta["resumed_full"] = True
            meta["elim_backend_used"] = (cert_prev.get("backend") or {}).get("name")
            meta["wall_total_s"] = 0.0
            rec = build_record_from_artifacts(m, n, find_prev, ideal_prev, elim_prev, cert_prev, meta)
            summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
            return rec

    t_case = time.perf_counter()

    # ------------------------------------------------------------------
    # Stage 1: find_opt.py (fixed single call OR adaptive incremental batching)
    # ------------------------------------------------------------------
    find_raw = None
    find_data = None

    if not args.adaptive:
        if args.resume and find_prev is not None:
            find_data = find_prev
            find_raw = json.dumps(find_data, indent=2) + "\n"
            timings["find"] = 0.0
            notes.append("Reused existing find_opt.py output.")
        else:
            find_cmd = [
                sys.executable,
                str(script_dir / "find_opt.py"),
                str(m),
                str(n),
                "--restarts", str(args.restarts),
                "--workers", str(max(1, args.workers)),
                "--seed", str(args.seed),
            ]
            rc, out_s, err_s, w_s, timed_out = run_stage(find_cmd, timeout=args.find_timeout)
            timings["find"] = round(w_s, 3)
            if timed_out or rc != 0 or not out_s.strip():
                meta["fatal_stage"] = "FIND_ERROR"
                notes.append(
                    f"find_opt.py failed (rc={rc}, timeout={timed_out}): {tail_error(err_s)}"
                )
                meta["wall_total_s"] = round(time.perf_counter() - t_case, 3)
                rec = build_record_from_artifacts(m, n, None, None, None, None, meta)
                summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
                return rec
            find_raw = out_s
            find_data = json.loads(find_raw)
            find_path.write_text(find_raw, encoding="utf-8")
    else:
        # Adaptive incremental batching with exact peeling-floor & ruggedness escalation
        t_find_all = 0.0
        batch_idx = 0
        if args.resume and find_prev is not None:
            find_data = find_prev
            sm_prev = find_data.get("search_meta") or {}
            batch_idx = len(sm_prev.get("adaptive_batches") or [1])
            notes.append(
                f"Resumed adaptive search from existing {sm_prev.get('restarts', 0)} restarts."
            )

        adaptive_trace = []
        while True:
            cur_total = int(((find_data or {}).get("search_meta") or {}).get("restarts", 0))
            if cur_total == 0:
                next_batch = r_min
            else:
                if cur_total >= r_max:
                    break
                next_batch = min(max(r_min, cur_total), r_max - cur_total)

            batch_seed = args.seed + batch_idx * 100003
            prev_best_lam = (
                float(find_data["candidates"][0]["lambda_float"])
                if (find_data and find_data.get("candidates"))
                else None
            )

            find_cmd = [
                sys.executable,
                str(script_dir / "find_opt.py"),
                str(m),
                str(n),
                "--restarts", str(next_batch),
                "--workers", str(max(1, args.workers)),
                "--seed", str(batch_seed),
            ]
            rc, out_s, err_s, w_s, timed_out = run_stage(find_cmd, timeout=args.find_timeout)
            t_find_all += w_s

            if timed_out or rc != 0 or not out_s.strip():
                if find_data is None:
                    timings["find"] = round(t_find_all, 3)
                    meta["fatal_stage"] = "FIND_ERROR"
                    notes.append(
                        f"find_opt.py failed on initial adaptive batch (rc={rc}, timeout={timed_out}): "
                        f"{tail_error(err_s)}"
                    )
                    meta["wall_total_s"] = round(time.perf_counter() - t_case, 3)
                    rec = build_record_from_artifacts(m, n, None, None, None, None, meta)
                    summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
                    return rec
                notes.append(
                    f"Adaptive batch {batch_idx} (+{next_batch} restarts) failed/timed out "
                    f"(rc={rc}, timeout={timed_out}); keeping {cur_total} restarts."
                )
                break

            batch_data = json.loads(out_s)
            find_data = merge_find_results(find_data, batch_data)
            batch_idx += 1

            new_best_lam = (
                float(find_data["candidates"][0]["lambda_float"])
                if find_data.get("candidates")
                else None
            )
            improved = (
                prev_best_lam is not None
                and new_best_lam is not None
                and new_best_lam > prev_best_lam + 1e-7
            )
            reasons, stats = evaluate_adaptive_state(
                find_data, q, r, peeling_floor, args.target_hits, args.rugged_hit_frac,
                improved_in_last_batch=improved,
            )
            adaptive_trace.append(
                f"R={stats['total_restarts']}(hits={stats['top_hits']},lam={stats['best_lambda']:.9f})"
                + (f"->[{','.join(reasons)}]" if reasons else "->STOP")
            )

            if not reasons or stats["total_restarts"] >= r_max:
                if reasons and stats["total_restarts"] >= r_max:
                    if stats["top_hits"] < args.target_hits:
                        flags.append("LOW_HITS")
                    if stats["peeling_violated"]:
                        flags.append("PEEL_WARN")
                    if r != 0 and stats["distinct_above_q"] >= 2 and stats["hit_frac"] < args.rugged_hit_frac:
                        flags.append("RUGGED")
                break

            print(
                f"[survey_local]     adaptive ({m},{n}): R={stats['total_restarts']}/{r_max}, "
                f"hits={stats['top_hits']}/{stats['total_restarts']}, lam={stats['best_lambda']:.10f} "
                f"-> escalating ({', '.join(reasons)})",
                file=sys.stderr,
                flush=True,
            )

        timings["find"] = round(t_find_all, 3)
        meta["adaptive_trace"] = adaptive_trace
        if len(adaptive_trace) > 1:
            notes.append("Adaptive batches: " + " ; ".join(adaptive_trace))

        find_raw = json.dumps(find_data, indent=2) + "\n"
        find_path.write_text(find_raw, encoding="utf-8")

        # If we already had a good certificate at the same best lambda (within 1e-8),
        # keep it instead of re-running build_ideal -> eliminate -> certify.
        if args.resume and cert_prev_good and find_data.get("candidates"):
            best_new_lam = float(find_data["candidates"][0]["lambda_float"])
            pv_prev = cert_prev.get("primal_verification") or {}
            prev_cert_lam = None
            if pv_prev.get("lambda_exact_str") is not None:
                try:
                    prev_cert_lam = float(pv_prev["lambda_exact_str"])
                except Exception:
                    prev_cert_lam = None
            if prev_cert_lam is not None and best_new_lam <= prev_cert_lam + 1e-8:
                meta["elim_backend_used"] = (cert_prev.get("backend") or {}).get("name")
                meta["wall_total_s"] = round(time.perf_counter() - t_case, 3)
                notes.append("Adaptive escalation found no higher optimum; reused existing certificate.")
                rec = build_record_from_artifacts(m, n, find_data, ideal_prev, elim_prev, cert_prev, meta)
                summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
                return rec

    # ------------------------------------------------------------------
    # Stage 2: build_ideal.py
    # ------------------------------------------------------------------
    ideal_cmd = [sys.executable, str(script_dir / "build_ideal.py")]
    rc, out_s, err_s, w_s, timed_out = run_stage(ideal_cmd, stdin_text=find_raw, timeout=60.0)
    timings["ideal"] = round(w_s, 3)
    if timed_out or rc not in (0, 2) or not out_s.strip():
        meta["fatal_stage"] = "IDEAL_ERROR"
        notes.append(f"build_ideal.py failed (rc={rc}, timeout={timed_out}): {tail_error(err_s)}")
        meta["wall_total_s"] = round(time.perf_counter() - t_case, 3)
        rec = build_record_from_artifacts(m, n, find_data, None, None, None, meta)
        summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
        return rec

    ideal_raw = out_s
    ideal_data = json.loads(ideal_raw)
    ideal_path.write_text(ideal_raw, encoding="utf-8")

    if ideal_data.get("status") == "REJECTED_NONOPTIMAL":
        notes.append("Candidate marked REJECTED_NONOPTIMAL by build_ideal.py.")
        meta["wall_total_s"] = round(time.perf_counter() - t_case, 3)
        rec = build_record_from_artifacts(m, n, find_data, ideal_data, None, None, meta)
        summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
        return rec

    # ------------------------------------------------------------------
    # Stage 3: eliminate.py (with strict provenance & optional PSLQ fallback)
    # ------------------------------------------------------------------
    elim_raw = None
    elim_data = None
    if not args.skip_elim:
        elim_cmd = [
            sys.executable,
            str(script_dir / "eliminate.py"),
            "--backend", args.elim_backend,
            "--threads", str(max(1, args.threads)),
            "--msolve-bin", args.msolve_bin,
            "--wolfram-bin", args.wolfram_bin,
        ]
        if args.elim_backend == "pslq":
            elim_cmd += ["--dps", str(args.pslq_dps), "--max-deg", str(args.pslq_max_deg)]

        rc, out_s, err_s, w_s, timed_out = run_stage(
            elim_cmd, stdin_text=ideal_raw, timeout=args.elim_timeout
        )
        timings["elim"] = round(w_s, 3)

        if (not timed_out) and rc == 0 and out_s.strip():
            elim_raw = out_s
            elim_data = json.loads(elim_raw)
            elim_path.write_text(elim_raw, encoding="utf-8")
            meta["elim_backend_used"] = args.elim_backend
        else:
            meta["elim_timed_out"] = timed_out
            if timed_out:
                notes.append(f"eliminate.py ({args.elim_backend}) timed out after {args.elim_timeout}s.")
            else:
                notes.append(
                    f"eliminate.py ({args.elim_backend}) failed (rc={rc}): {tail_error(err_s)}"
                )

            if args.pslq_on_timeout and args.elim_backend != "pslq":
                pslq_cmd = [
                    sys.executable,
                    str(script_dir / "eliminate.py"),
                    "--backend", "pslq",
                    "--dps", str(args.pslq_dps),
                    "--max-deg", str(args.pslq_max_deg),
                ]
                rc_p, out_p, err_p, w_p, to_p = run_stage(
                    pslq_cmd, stdin_text=ideal_raw, timeout=args.elim_timeout
                )
                timings["elim_pslq"] = round(w_p, 3)
                if (not to_p) and rc_p == 0 and out_p.strip():
                    elim_raw = out_p
                    elim_data = json.loads(elim_raw)
                    elim_path.write_text(elim_raw, encoding="utf-8")
                    meta["elim_backend_used"] = "pslq"
                    notes.append("Recovered CONJECTURED_PSLQ polynomial via explicit --pslq-on-timeout.")
                else:
                    notes.append(
                        f"PSLQ fallback also failed (rc={rc_p}, timeout={to_p}): {tail_error(err_p)}"
                    )

    # ------------------------------------------------------------------
    # Stage 4: certify.py (runs on elim_raw if available, else ideal_raw)
    # ------------------------------------------------------------------
    cert_input = elim_raw if elim_raw is not None else ideal_raw
    cert_cmd = [
        sys.executable,
        str(script_dir / "certify.py"),
        "--dps", str(args.dps),
    ]
    rc, out_s, err_s, w_s, timed_out = run_stage(
        cert_cmd, stdin_text=cert_input, timeout=args.cert_timeout
    )
    timings["cert"] = round(w_s, 3)

    cert_data = None
    if (not timed_out) and rc in (0, 2) and out_s.strip():
        try:
            cert_data = json.loads(out_s)
            cert_path.write_text(out_s, encoding="utf-8")
        except json.JSONDecodeError as exc:
            meta["fatal_stage"] = "CERT_ERROR"
            notes.append(f"certify.py returned invalid JSON: {exc}")
    else:
        meta["fatal_stage"] = "CERT_ERROR"
        notes.append(f"certify.py failed (rc={rc}, timeout={timed_out}): {tail_error(err_s)}")

    meta["wall_total_s"] = round(time.perf_counter() - t_case, 3)
    rec = build_record_from_artifacts(m, n, find_data, ideal_data, elim_data, cert_data, meta)
    summary_path.write_text(format_case_summary(rec, run_dir), encoding="utf-8")
    return rec


# ---------------------------------------------------------------------------
# Sweep table formatting
# ---------------------------------------------------------------------------

def format_sweep_table(m, records, base_dir, wall_total):
    """Format a compact crystallization survey table plus exact minimal polynomials."""
    n_lo = records[0]["n"] if records else 0
    n_hi = records[-1]["n"] if records else 0
    lines = [
        "=" * 124,
        f"Generalized Prince Rupert Local Survey: m={m}, n={n_lo}..{n_hi} "
        f"({len(records)} cases) | dir={base_dir} | wall={wall_total:.2f}s",
        "NOTE: Layer 1 local discovery & certification only (NOT global proofs).",
        "=" * 124,
        (
            f"{'(m,n)':>7s} {'(q,r)':>6s} {'status':<11s} {'lambda':>16s} {'lam - q':>14s} "
            f"{'|J|':>3s} {'deg':>4s} {'cert':<10s} {'hits':>9s} {'wall':>7s}  row_nnz / flags"
        ),
        "-" * 124,
    ]

    for rec in records:
        mn_s = f"({rec['m']},{rec['n']})"
        qr_s = f"({rec['q']},{rec['r']})"
        st_s = short_status_label(rec["status"])
        lam_s = f"{rec['lambda_float']:16.12f}" if rec["lambda_float"] is not None else f"{'-':>16s}"
        del_s = f"{rec['delta_float']:14.10f}" if rec["delta_float"] is not None else f"{'-':>14s}"
        j_s = f"{rec['num_inactive']:3d}" if rec["num_inactive"] is not None else f"{'?':>3s}"
        deg_s = f"{rec['deg_P_lambda']:4d}" if rec["deg_P_lambda"] is not None else f"{'-':>4s}"
        ct_s = short_cert_label(rec["cert_type"])
        hits_s = f"{rec['hits']:>9s}"
        w_tot = rec["stage_meta"].get("wall_total_s", 0.0)
        w_s = "resumed" if rec["stage_meta"].get("resumed_full") else f"{w_tot:6.1f}s"
        f_list = rec.get("flags") or []
        f_suffix = f"  [{','.join(f_list)}]" if f_list else ""
        lines.append(
            f"{mn_s:>7s} {qr_s:>6s} {st_s:<11s} {lam_s} {del_s} "
            f"{j_s} {deg_s} {ct_s:<10s} {hits_s} {w_s:>7s}  {rec['row_nnz']}{f_suffix}"
        )

    lines.extend(["", "--- Minimal Polynomials P_lambda(k) & Diagnostics ---"])
    for rec in records:
        pL = rec.get("poly_lambda")
        pM = rec.get("poly_M")
        hdr = f"  ({rec['m']},{rec['n']:2d}) [q={rec['q']:2d},r={rec['r']}] [{rec['status']}]"
        if isinstance(pL, dict):
            dm = pM.get("degree") if isinstance(pM, dict) else "?"
            lines.append(f"{hdr} deg(Pk)={pL.get('degree')}, deg(PM)={dm}: {pL.get('expr_sympy')}")
        else:
            note_s = "; ".join(rec["stage_meta"].get("notes") or ["no polynomial"])
            lines.append(f"{hdr} (no minpoly) {note_s}")

    lines.append("")
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Parameterized Layer 1 discovery & local certification sweep "
            "(find_opt -> build_ideal -> eliminate -> certify) for any m <= n."
        )
    )
    parser.add_argument("m", type=int, help="Inner cube dimension m (1 <= m <= 999).")
    parser.add_argument("n_start", type=int, help="Starting outer dimension n_start (n_start >= m).")
    parser.add_argument(
        "n_end", nargs="?", type=int, default=None,
        help="Ending outer dimension n_end inclusive (default: same as n_start).",
    )
    parser.add_argument(
        "--step", type=int, default=1,
        help="Increment between consecutive n values (default: 1; e.g., --step 4 for one residue class).",
    )
    parser.add_argument(
        "--skip-r0", action="store_true",
        help="Skip trivial divisible cases where m | n.",
    )
    parser.add_argument(
        "--base-dir", default="Local",
        help="Output parent directory for rupert_MMM_NNN/ folders and survey tables (default: Local).",
    )
    parser.add_argument(
        "--script-dir", default=None,
        help="Directory containing find_opt.py, build_ideal.py, eliminate.py, certify.py "
             "(default: directory containing survey_local.py).",
    )
    parser.add_argument(
        "--restarts", type=int, default=100,
        help="Fixed SLSQP random restarts passed to find_opt.py when --adaptive is off (default: 100).",
    )
    parser.add_argument(
        "--adaptive", action="store_true",
        help="Enable adaptive restart batching with automatic Lemma 1 peeling-floor and ruggedness escalation.",
    )
    parser.add_argument(
        "--restarts-min", type=int, default=None,
        help="Override starting restart floor R_min in --adaptive mode (default: 10 for m=1, 20 for r=0, 25*2^(m-2) for r!=0).",
    )
    parser.add_argument(
        "--restarts-max", type=int, default=None,
        help="Maximum cumulative restarts R_max per case in --adaptive mode (default: 2*R_min for r=0, 8*R_min for r!=0).",
    )
    parser.add_argument(
        "--target-hits", type=int, default=5,
        help="Target hit count on the best basin before stopping in --adaptive mode (default: 5).",
    )
    parser.add_argument(
        "--rugged-hit-frac", type=float, default=0.15,
        help="Escalate in --adaptive mode when >=2 clusters exceed q and top hit fraction is below this threshold (default: 0.15).",
    )
    parser.add_argument(
        "--workers", type=int, default=8,
        help="Worker processes passed to find_opt.py (default: 8).",
    )
    parser.add_argument(
        "--seed", type=int, default=42,
        help="RNG seed passed to find_opt.py (default: 42).",
    )
    parser.add_argument(
        "--elim-backend", choices=["msolve", "sympy", "wolfram", "pslq"], default="msolve",
        help="Elimination backend passed to eliminate.py (default: msolve).",
    )
    parser.add_argument(
        "--threads", type=int, default=8,
        help="Thread count passed to eliminate.py --backend msolve (default: 8).",
    )
    parser.add_argument(
        "--msolve-bin", default="msolve",
        help="Path or name of msolve executable (default: msolve).",
    )
    parser.add_argument(
        "--wolfram-bin", default="wolframscript",
        help="Path or name of wolframscript executable (default: wolframscript).",
    )
    parser.add_argument(
        "--dps", type=int, default=100,
        help="Decimal precision digits passed to certify.py (default: 100).",
    )
    parser.add_argument(
        "--find-timeout", type=float, default=300.0,
        help="Per-case timeout in seconds for find_opt.py (default: 300).",
    )
    parser.add_argument(
        "--elim-timeout", type=float, default=120.0,
        help="Per-case timeout in seconds for eliminate.py (default: 120).",
    )
    parser.add_argument(
        "--cert-timeout", type=float, default=120.0,
        help="Per-case timeout in seconds for certify.py (default: 120).",
    )
    parser.add_argument(
        "--skip-elim", action="store_true",
        help="Skip eliminate.py completely (fast numerical/KKT-only reconnaissance).",
    )
    parser.add_argument(
        "--pslq-on-timeout", action="store_true",
        help="Explicit opt-in: if exact eliminate.py times out/fails, attempt --backend pslq "
             "(strictly tagged CONJECTURED_PSLQ).",
    )
    parser.add_argument(
        "--pslq-dps", type=int, default=140,
        help="Precision digits for PSLQ when used (default: 140).",
    )
    parser.add_argument(
        "--pslq-max-deg", type=int, default=16,
        help="Max polynomial degree for PSLQ when used (default: 16).",
    )
    parser.add_argument(
        "--resume", action="store_true",
        help="Reuse already-certified cases (and existing find_opt outputs) under --base-dir.",
    )
    args = parser.parse_args()

    m = args.m
    n_start = args.n_start
    n_end = args.n_end if args.n_end is not None else n_start

    if m < 1 or n_start < m or n_end < n_start or n_end > 999 or args.step < 1:
        print(
            f"[survey_local] ERROR: invalid range m={m}, n={n_start}..{n_end}, step={args.step}.",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)

    script_dir = Path(args.script_dir).resolve() if args.script_dir else Path(__file__).resolve().parent
    for req in ("find_opt.py", "build_ideal.py", "eliminate.py", "certify.py"):
        if not (script_dir / req).is_file():
            print(
                f"[survey_local] ERROR: required script '{req}' not found in '{script_dir}'.",
                file=sys.stderr,
                flush=True,
            )
            sys.exit(1)

    n_values = [
        n for n in range(n_start, n_end + 1, args.step)
        if not (args.skip_r0 and (n % m == 0))
    ]
    if not n_values:
        print("[survey_local] ERROR: no n values selected after filtering.", file=sys.stderr)
        sys.exit(1)

    base_dir = Path(args.base_dir)
    base_dir.mkdir(parents=True, exist_ok=True)

    if args.adaptive:
        r_desc = (
            f"adaptive(min={args.restarts_min or 'auto'}, max={args.restarts_max or 'auto'}, "
            f"target_hits={args.target_hits}, rugged<{args.rugged_hit_frac:.0%})"
        )
    else:
        r_desc = f"fixed({args.restarts})"

    print(
        f"[survey_local] Starting m={m}, n={n_values[0]}..{n_values[-1]} ({len(n_values)} cases) -> '{base_dir}' | "
        f"restarts={r_desc} (workers={args.workers}) | elim={args.elim_backend} "
        f"(threads={args.threads}, timeout={args.elim_timeout}s) | dps={args.dps}",
        file=sys.stderr,
        flush=True,
    )

    t_all = time.perf_counter()
    records = []
    known_lambdas = {}

    for idx, n in enumerate(n_values, start=1):
        q, r = divmod(n, m)
        print(
            f"[survey_local] [{idx:2d}/{len(n_values)}] Running ({m}, {n}) [q={q}, r={r}]...",
            file=sys.stderr,
            flush=True,
        )
        rec = survey_one_case(m, n, base_dir, script_dir, args, known_lambdas=known_lambdas)
        records.append(rec)
        if rec["lambda_float"] is not None and rec["status"] != "REJECTED_NONOPTIMAL":
            known_lambdas[n] = float(rec["lambda_float"])

        lam_s = f"{rec['lambda_float']:.12f}" if rec["lambda_float"] is not None else "-"
        del_s = f"{rec['delta_float']:.10f}" if rec["delta_float"] is not None else "-"
        deg_s = rec["deg_P_lambda"] if rec["deg_P_lambda"] is not None else "-"
        w_s = "resumed" if rec["stage_meta"].get("resumed_full") else f"{rec['stage_meta'].get('wall_total_s', 0.0):.1f}s"
        f_list = rec.get("flags") or []
        f_s = f" | FLAGS=[{','.join(f_list)}]" if f_list else ""
        print(
            f"[survey_local]   -> ({m},{n}) {rec['status']} | lam={lam_s} (lam-q={del_s}) | "
            f"|J|={rec['num_inactive']} | deg={deg_s} | hits={rec['hits']} | nnz=({rec['row_nnz']}) | {w_s}{f_s}",
            file=sys.stderr,
            flush=True,
        )

    wall_total = time.perf_counter() - t_all
    table_text = format_sweep_table(m, records, base_dir, wall_total)

    stem = f"survey_m{m:03d}_{n_values[0]:03d}_{n_values[-1]:03d}"
    txt_path = base_dir / f"{stem}.txt"
    json_path = base_dir / f"{stem}.json"

    txt_path.write_text(table_text, encoding="utf-8")
    roll_up = {
        "m": m,
        "n_values": n_values,
        "epistemic_scope": "LOCAL_DISCOVERY_AND_CERTIFICATION_ONLY",
        "base_dir": str(base_dir),
        "wall_seconds": round(wall_total, 4),
        "options": {
            "restarts": args.restarts,
            "adaptive": args.adaptive,
            "restarts_min": args.restarts_min,
            "restarts_max": args.restarts_max,
            "target_hits": args.target_hits,
            "rugged_hit_frac": args.rugged_hit_frac,
            "workers": args.workers,
            "seed": args.seed,
            "elim_backend": args.elim_backend,
            "threads": args.threads,
            "dps": args.dps,
            "elim_timeout": args.elim_timeout,
            "pslq_on_timeout": args.pslq_on_timeout,
        },
        "cases": records,
    }
    json_path.write_text(json.dumps(roll_up, indent=2) + "\n", encoding="utf-8")

    sys.stdout.write(table_text)
    print(
        f"[survey_local] Wrote {txt_path} and {json_path}",
        file=sys.stderr,
        flush=True,
    )


if __name__ == "__main__":
    main()