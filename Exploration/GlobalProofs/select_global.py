#!/usr/bin/env python3
"""
select_global.py — Exhaustive stratum aggregator and global optimality prover
for the zero-empirical-data Generalized Prince Rupert pipeline:

    enum_strata.py -> solve_stratum.py -> select_global.py (calls eliminate.py + certify.py)

Reads:
  - Optional master stratum manifest (`--strata strata_m_n.json` or `.jsonl`
    produced by `enum_strata.py`) required to prove 100% stratum coverage.
  - Per-stratum outputs from `solve_stratum.py` (passed as positional file
    paths and/or `--solved-dir DIR`).

Performs:
  1. Verifies 100% stratum coverage against `--strata` (detecting missing,
     duplicate, or dimension-mismatched strata) and audits `assumptions` to
     ensure no unverified restrictions (e.g., `symmetry_reduced`,
     `all_active_assumed` for m >= 3, narrowed `max_inactive` or `min_col_nnz`)
     leak into a global proof.
  2. Audits every stratum's `stratum_status` (`EMPTY`, `NO_INTERIOR_REAL_ROOTS`,
     `SOLVED_WITH_CANDIDATES`, `UNRESOLVED_POS_DIM`).
  3. Collects all surviving real-root candidates across all strata, sorts them
     ascending by exact rational lower bound `M_box_lo`, and invokes
     `eliminate.py` + `certify.py` on them:
       - Default mode: once a candidate is certified locally optimal with exact
         box `[M_best_lo, M_best_hi]`, any remaining candidate with exact
         rational `M_box_lo > M_best_hi` is provably strictly suboptimal
         (`PRUNED_SUBOPTIMAL_EXACT`) and skipped without running elimination.
       - `--certify-all`: eliminates and certifies every surviving candidate
         across all strata to build a complete catalog of local minima.
  4. Compares certified candidates via exact `Fraction` boxes and high-precision
     `mpmath` values, identifies exact algebraic ties (identical irreducible
     `poly_lambda` and overlapping isolating intervals), and deduplicates
     symmetry-equivalent optimal matrices.
  5. Upgrades status to `EXACT_GLOBAL_PROVEN` ONLY when every epistemic and
     coverage gate passes with zero blockers; otherwise preserves
     `EXACT_LOCAL_CERTIFIED` (or `CONJECTURED_PSLQ` for `--elim-backend pslq`)
     and lists every blocking condition explicitly.
"""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys
import time

import mpmath as mp

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


# ---------------------------------------------------------------------------
# Loading manifests and solved stratum outputs
# ---------------------------------------------------------------------------

def _parse_frac(s):
    if isinstance(s, Fraction):
        return s
    return Fraction(str(s).strip())


def load_strata_manifest(path):
    """
    Load an enum_strata.py manifest (either JSON object or JSONL).
    Returns (m, n, assumptions, strata_by_id, strata_by_hash).
    """
    text = Path(path).read_text(encoding="utf-8").strip()
    if not text:
        raise ValueError(f"Strata manifest '{path}' is empty.")

    if text.startswith("{"):
        try:
            obj = json.loads(text)
            if "strata" in obj:
                m, n = int(obj["m"]), int(obj["n"])
                assumptions = obj.get("assumptions", {})
                strata = obj["strata"]
                by_id = {int(s["stratum_id"]): s for s in strata}
                by_hash = {s["canonical_hash"]: s for s in strata if s.get("canonical_hash")}
                return m, n, assumptions, by_id, by_hash
        except json.JSONDecodeError:
            pass

    # JSONL fallback
    strata = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        strata.append(json.loads(line))
    if not strata:
        raise ValueError(f"No stratum records found in '{path}'.")
    m, n = int(strata[0]["m"]), int(strata[0]["n"])
    assumptions = strata[0].get("assumptions", {})
    by_id = {int(s["stratum_id"]): s for s in strata}
    by_hash = {s["canonical_hash"]: s for s in strata if s.get("canonical_hash")}
    return m, n, assumptions, by_id, by_hash


def collect_solved_files(positional_files, solved_dir, pattern):
    paths = [Path(p) for p in positional_files]
    if solved_dir:
        d = Path(solved_dir)
        if not d.is_dir():
            raise FileNotFoundError(f"--solved-dir '{solved_dir}' is not a directory.")
        paths.extend(sorted(d.glob(pattern)))
    seen = set()
    unique = []
    for p in paths:
        rp = p.resolve()
        if rp not in seen:
            seen.add(rp)
            unique.append(p)
    return unique


def load_solved_records(paths):
    """
    Load solved stratum records from JSON or JSONL files produced by solve_stratum.py.
    """
    records = []
    for p in paths:
        text = p.read_text(encoding="utf-8").strip()
        if not text:
            continue
        try:
            obj = json.loads(text)
            if isinstance(obj, list):
                for item in obj:
                    item["_source_file"] = str(p)
                    records.append(item)
            else:
                obj["_source_file"] = str(p)
                records.append(obj)
        except json.JSONDecodeError:
            for line in text.splitlines():
                line = line.strip()
                if not line:
                    continue
                item = json.loads(line)
                item["_source_file"] = str(p)
                records.append(item)
    return records


# ---------------------------------------------------------------------------
# Subprocess runners for eliminate.py and certify.py (with optional caching)
# ---------------------------------------------------------------------------

def run_eliminate_and_certify(sol_record, args, script_dir, cache_dir=None):
    """
    Run eliminate.py followed by certify.py on a single surviving solution record
    from solve_stratum.py. Returns (elim_json, cert_json, errors_list).
    """
    sid = sol_record.get("stratum_id")
    sol_id = sol_record.get("solution_id")
    tag = f"s{sid}_sol{sol_id}"

    elim_cache = cache_dir / f"elim_{tag}_{args.elim_backend}.json" if cache_dir else None
    cert_cache = cache_dir / f"cert_{tag}_{args.elim_backend}_dps{args.dps}.json" if cache_dir else None

    elim_json = None
    cert_json = None
    errors = []

    if cert_cache and cert_cache.is_file() and elim_cache and elim_cache.is_file():
        try:
            elim_json = json.loads(elim_cache.read_text(encoding="utf-8"))
            cert_json = json.loads(cert_cache.read_text(encoding="utf-8"))
            return elim_json, cert_json, errors
        except Exception:
            pass

    elim_script = (script_dir / "eliminate.py") if (script_dir / "eliminate.py").is_file() else (script_dir.parent / "eliminate.py")
    cert_script = (script_dir / "certify.py") if (script_dir / "certify.py").is_file() else (script_dir.parent / "certify.py")
    if not elim_script.is_file():
        raise FileNotFoundError(f"Could not find eliminate.py at '{elim_script}'.")
    if not cert_script.is_file():
        raise FileNotFoundError(f"Could not find certify.py at '{cert_script}'.")

    sol_payload = json.dumps(sol_record)

    # Step A: eliminate.py
    if elim_cache and elim_cache.is_file():
        elim_raw = elim_cache.read_text(encoding="utf-8")
        elim_json = json.loads(elim_raw)
    else:
        elim_cmd = [
            sys.executable,
            str(elim_script),
            "--backend", args.elim_backend,
            "--threads", str(max(1, args.threads)),
            "--msolve-bin", args.msolve_bin,
            "--wolfram-bin", args.wolfram_bin,
        ]
        if args.elim_backend == "pslq":
            elim_cmd += ["--dps", str(max(args.dps, 120)), "--max-deg", str(args.pslq_max_deg)]

        p_elim = subprocess.run(elim_cmd, input=sol_payload, text=True, capture_output=True)
        if p_elim.returncode != 0:
            errors.append(
                f"eliminate.py failed (rc={p_elim.returncode}) on {tag}: {p_elim.stderr.strip()}"
            )
            # Still attempt certify.py directly on sol_record to see if it is provably rejected
            cert_cmd = [
                sys.executable, str(cert_script), "--dps", str(args.dps)
            ]
            p_cert_fb = subprocess.run(cert_cmd, input=sol_payload, text=True, capture_output=True)
            if p_cert_fb.returncode in (0, 2) and p_cert_fb.stdout.strip():
                try:
                    cert_json = json.loads(p_cert_fb.stdout)
                except Exception:
                    pass
            return None, cert_json, errors

        elim_raw = p_elim.stdout
        elim_json = json.loads(elim_raw)
        if elim_cache:
            elim_cache.write_text(elim_raw, encoding="utf-8")

    # Step B: certify.py
    cert_cmd = [
        sys.executable,
        str(cert_script),
        "--dps", str(args.dps),
    ]
    p_cert = subprocess.run(cert_cmd, input=json.dumps(elim_json), text=True, capture_output=True)
    cert_raw = p_cert.stdout.strip()
    if p_cert.returncode not in (0, 2) or not cert_raw:
        errors.append(
            f"certify.py failed (rc={p_cert.returncode}) on {tag}: {p_cert.stderr.strip()}"
        )
        return elim_json, None, errors

    try:
        cert_json = json.loads(cert_raw)
    except json.JSONDecodeError as exc:
        errors.append(
            f"certify.py produced invalid JSON (rc={p_cert.returncode}) on {tag}: {exc}; stderr={p_cert.stderr.strip()}"
        )
        return elim_json, None, errors
    if cert_cache:
        cert_cache.write_text(cert_raw, encoding="utf-8")

    return elim_json, cert_json, errors


# ---------------------------------------------------------------------------
# Exact algebraic comparison & matrix fingerprint helpers
# ---------------------------------------------------------------------------

def _cand_M_box(sol_record):
    box = sol_record.get("M_box_exact")
    if box and len(box) == 2:
        lo, hi = _parse_frac(box[0]), _parse_frac(box[1])
        return (lo, hi) if lo <= hi else (hi, lo)
    mf = Fraction(repr(float(sol_record["M_float"]))).limit_denominator(10**12)
    eps = Fraction(1, 10**9)
    return (mf - eps, mf + eps)


def _matrix_magnitude_fingerprint(U_exact_str, digits=12):
    """B_n x B_m-invariant fingerprint of a certified matrix U using sorted |u_ij|."""
    mags = []
    for row in U_exact_str:
        for val_s in row:
            v = abs(mp.mpf(val_s))
            mags.append(mp.nstr(v, digits))
    mags.sort()
    return tuple(mags)


def _same_algebraic_root(cert_a, box_a, cert_b, box_b, dps=100):
    """
    Determine whether two certified solutions represent the exact same algebraic
    value M* (and lambda*).
    """
    poly_a = (cert_a.get("poly_lambda") or {}).get("coeffs_asc")
    poly_b = (cert_b.get("poly_lambda") or {}).get("coeffs_asc")
    if poly_a is None or poly_b is None or poly_a != poly_b:
        return False
    if not (box_a[1] < box_b[0] or box_b[1] < box_a[0]):
        return True
    with mp.workdps(dps + 20):
        ma = mp.mpf(cert_a["primal_verification"]["M_exact_str"])
        mb = mp.mpf(cert_b["primal_verification"]["M_exact_str"])
        return abs(ma - mb) < mp.mpf(10) ** (-min(40, dps // 2))


def _compare_certified_M(cert_a, box_a, cert_b, box_b, dps=100):
    """
    Compare M_a vs M_b for two certified solutions.
    Returns -1 if M_a < M_b, +1 if M_a > M_b, 0 if exact algebraic tie.
    """
    if _same_algebraic_root(cert_a, box_a, cert_b, box_b, dps=dps):
        return 0
    if box_a[1] < box_b[0]:
        return -1
    if box_b[1] < box_a[0]:
        return 1
    with mp.workdps(dps + 20):
        ma = mp.mpf(cert_a["primal_verification"]["M_exact_str"])
        mb = mp.mpf(cert_b["primal_verification"]["M_exact_str"])
        tol = mp.mpf(10) ** (-min(40, dps // 2))
        if ma < mb - tol:
            return -1
        if mb < ma - tol:
            return 1
        return 0


# ---------------------------------------------------------------------------
# Main global aggregation & certification driver
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Aggregate solve_stratum.py results, certify surviving solutions via "
            "eliminate.py + certify.py, and establish EXACT_GLOBAL_PROVEN when "
            "100% of canonical strata are resolved."
        )
    )
    parser.add_argument(
        "solved_files", nargs="*",
        help="Solved stratum JSON/JSONL files from solve_stratum.py.",
    )
    parser.add_argument(
        "--solved-dir", default=None,
        help="Directory containing solved stratum JSON files.",
    )
    parser.add_argument(
        "--pattern", default="solved_*.json",
        help="Glob pattern used with --solved-dir (default: 'solved_*.json').",
    )
    parser.add_argument(
        "--strata", default=None,
        help="Master stratum manifest JSON/JSONL from enum_strata.py (required for EXACT_GLOBAL_PROVEN).",
    )
    parser.add_argument(
        "--elim-backend", choices=["msolve", "sympy", "wolfram", "pslq"], default="msolve",
        help="Backend passed to eliminate.py (default: msolve). Note: pslq can never yield EXACT_GLOBAL_PROVEN.",
    )
    parser.add_argument(
        "--threads", type=int, default=1,
        help="Thread count passed to eliminate.py --backend msolve (default: 1).",
    )
    parser.add_argument(
        "--msolve-bin", default="msolve",
        help="Path or name of msolve executable passed to eliminate.py (default: msolve).",
    )
    parser.add_argument(
        "--wolfram-bin", default="wolframscript",
        help="Path or name of wolframscript executable passed to eliminate.py (default: wolframscript).",
    )
    parser.add_argument(
        "--dps", type=int, default=100,
        help="Decimal precision passed to certify.py (default: 100).",
    )
    parser.add_argument(
        "--pslq-max-deg", type=int, default=16,
        help="Max degree passed to eliminate.py when --elim-backend pslq (default: 16).",
    )
    parser.add_argument(
        "--certify-all", action="store_true",
        help="Eliminate and certify EVERY surviving candidate across all strata (disable exact suboptimal pruning).",
    )
    parser.add_argument(
        "--cache-dir", default=None,
        help="Optional directory to cache per-solution eliminate.py and certify.py JSON outputs.",
    )
    parser.add_argument(
        "--script-dir", default=None,
        help="Directory containing eliminate.py and certify.py (default: same directory as select_global.py).",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output global proof report JSON file (default: stdout '-').",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    script_dir = Path(args.script_dir) if args.script_dir else Path(__file__).resolve().parent
    cache_dir = Path(args.cache_dir) if args.cache_dir else None
    if cache_dir:
        cache_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load optional master manifest
    manifest_m = manifest_n = None
    manifest_assumptions = {}
    manifest_by_id = {}
    manifest_by_hash = {}
    if args.strata:
        manifest_m, manifest_n, manifest_assumptions, manifest_by_id, manifest_by_hash = (
            load_strata_manifest(args.strata)
        )

    # 2. Load solved stratum files
    solved_paths = collect_solved_files(args.solved_files, args.solved_dir, args.pattern)
    if not solved_paths:
        print(
            "[select_global] ERROR: No solved stratum files provided (use positional paths or --solved-dir).",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)

    solved_records = load_solved_records(solved_paths)
    if not solved_records:
        print("[select_global] ERROR: Solved stratum files contained no records.", file=sys.stderr, flush=True)
        sys.exit(1)

    m = manifest_m if manifest_m is not None else int(solved_records[0]["m"])
    n = manifest_n if manifest_n is not None else int(solved_records[0]["n"])
    q, r = divmod(n, m)

    blockers = []
    if not args.strata:
        blockers.append("No --strata manifest supplied; 100% canonical stratum coverage cannot be verified.")

    if args.elim_backend == "pslq":
        blockers.append("Elimination backend is 'pslq' (CONJECTURED_PSLQ cannot be upgraded to EXACT_GLOBAL_PROVEN).")

    if args.strata:
        if manifest_assumptions.get("symmetry_reduced", False):
            blockers.append("Manifest has assumptions.symmetry_reduced == true.")
        if manifest_assumptions.get("all_active_assumed", False):
            blockers.append("Manifest restricted to --all-active for m >= 3 (unproven assumption).")
        proven_max_inact = 0 if m <= 3 else (m - 1)
        max_inact_used = manifest_assumptions.get("max_inactive_used", proven_max_inact)
        if max_inact_used < proven_max_inact:
            blockers.append(
                f"Manifest used max_inactive_used={max_inact_used} < proven bound {proven_max_inact}."
            )
        proven_min_col = q + (1 if r > 0 else 0)
        min_col_used = manifest_assumptions.get("min_col_nnz_used", proven_min_col)
        if min_col_used > proven_min_col:
            blockers.append(
                f"Manifest used min_col_nnz_used={min_col_used} > proven bound {proven_min_col}."
            )

    # 3. Audit stratum coverage and resolution status
    seen_ids = {}
    duplicate_ids = []
    status_counts = Counter()
    unresolved_strata = []
    trace_excluded_sids = []
    all_candidates = []

    for rec in solved_records:
        rm, rn = int(rec["m"]), int(rec["n"])
        if rm != m or rn != n:
            raise ValueError(
                f"Dimension mismatch in '{rec.get('_source_file')}': got ({rm},{rn}), expected ({m},{n})."
            )
        sid = int(rec["stratum_id"])
        chash = rec.get("canonical_hash")
        if sid in seen_ids:
            duplicate_ids.append(sid)
            continue
        seen_ids[sid] = rec

        if args.strata:
            if sid not in manifest_by_id:
                blockers.append(f"Solved stratum_id={sid} does not exist in --strata manifest.")
            else:
                exp_hash = manifest_by_id[sid].get("canonical_hash")
                if exp_hash and chash and exp_hash != chash:
                    blockers.append(
                        f"canonical_hash mismatch on stratum_id={sid}: solved={chash[:12]} vs manifest={exp_hash[:12]}."
                    )

        rec_assump = rec.get("assumptions", {})
        if rec_assump.get("symmetry_reduced", False):
            blockers.append(f"Stratum {sid} has symmetry_reduced == true.")

        st = rec.get("stratum_status", "UNKNOWN")
        status_counts[st] += 1
        if st == "EXCLUDED_TRACE_IDENTITY":
            trace_excluded_sids.append(sid)
            if r != 0:
                blockers.append(
                    f"Stratum {sid} marked EXCLUDED_TRACE_IDENTITY, but m={m} does not divide n={n}."
                )
            elif args.strata and sid in manifest_by_id:
                ms = manifest_by_id[sid]
                has_mixed_or_inactive = (len(ms.get("inactive_rows", [])) > 0) or any(
                    sum(1 for v in row if v != 0) >= 2 for row in ms["sign_matrix"]
                )
                if not has_mixed_or_inactive:
                    blockers.append(
                        f"Stratum {sid} marked EXCLUDED_TRACE_IDENTITY but is pure and all-active in manifest."
                    )
        elif st not in ("EMPTY", "NO_INTERIOR_REAL_ROOTS", "SOLVED_WITH_CANDIDATES"):
            unresolved_strata.append({"stratum_id": sid, "stratum_status": st, "source": rec.get("_source_file")})

        for sol in rec.get("solutions", []):
            box = _cand_M_box(sol)
            all_candidates.append((box[0], box[1], sid, int(sol.get("solution_id", 0)), sol))

    missing_strata = []
    if args.strata:
        missing_strata = sorted(sid for sid in manifest_by_id if sid not in seen_ids)
        if missing_strata:
            blockers.append(
                f"{len(missing_strata)}/{len(manifest_by_id)} strata from manifest are missing "
                f"(first 10: {missing_strata[:10]})."
            )

    if unresolved_strata:
        blockers.append(
            f"{len(unresolved_strata)} stratum(a) unresolved (e.g., UNRESOLVED_POS_DIM): "
            f"{[u['stratum_id'] for u in unresolved_strata[:10]]}."
        )

    all_candidates.sort(key=lambda item: (item[0], item[1], item[2], item[3]))

    print(
        f"[select_global] ({m},{n}) Loaded {len(seen_ids)} unique strata "
        f"(manifest={len(manifest_by_id) if args.strata else 'none'}, missing={len(missing_strata)}, "
        f"unresolved={len(unresolved_strata)}) | surviving candidates={len(all_candidates)}",
        file=sys.stderr,
        flush=True,
    )

    # 4. Eliminate & certify candidates (with exact rational suboptimal pruning unless --certify-all)
    best_cert = None
    best_box = None
    certified_entries = []
    rejected_entries = []
    pruned_entries = []
    inconclusive_entries = []
    pipeline_errors = []

    for M_lo, M_hi, sid, sol_id, sol in all_candidates:
        if (not args.certify_all) and (best_box is not None) and (M_lo > best_box[1]):
            pruned_entries.append(
                {
                    "stratum_id": sid,
                    "solution_id": sol_id,
                    "box_verdict": sol.get("box_verdict"),
                    "M_float": sol.get("M_float"),
                    "M_box_exact": sol.get("M_box_exact"),
                    "disposition": "PRUNED_SUBOPTIMAL_EXACT",
                }
            )
            continue

        print(
            f"[select_global] Certifying sid={sid} sol={sol_id} "
            f"[{sol.get('box_verdict')}] M~{sol.get('M_float'):.12f}...",
            file=sys.stderr,
            flush=True,
        )
        elim_json, cert_json, errs = run_eliminate_and_certify(sol, args, script_dir, cache_dir=cache_dir)
        if errs:
            pipeline_errors.extend(errs)

        if cert_json is None:
            inconclusive_entries.append(
                {
                    "stratum_id": sid,
                    "solution_id": sol_id,
                    "box_verdict": sol.get("box_verdict"),
                    "M_float": sol.get("M_float"),
                    "M_box_exact": sol.get("M_box_exact"),
                    "disposition": "CERTIFICATION_ERROR",
                    "errors": errs,
                }
            )
            continue

        c_status = cert_json.get("status")
        loc_ok = bool(cert_json.get("local_optimality_certified", False))

        if c_status == "REJECTED_NONOPTIMAL":
            rejected_entries.append(
                {
                    "stratum_id": sid,
                    "solution_id": sol_id,
                    "box_verdict": sol.get("box_verdict"),
                    "M_float": sol.get("M_float"),
                    "M_box_exact": sol.get("M_box_exact"),
                    "disposition": "REJECTED_NONOPTIMAL",
                    "cert_type": (cert_json.get("theorem2_3_second_order") or {}).get("certification_type"),
                    "thm_A_passed": (cert_json.get("theorem_A") or {}).get("passed"),
                    "kkt_satisfied": (cert_json.get("theorem1_kkt") or {}).get("satisfied"),
                }
            )
            continue

        if elim_json is None:
            inconclusive_entries.append(
                {
                    "stratum_id": sid,
                    "solution_id": sol_id,
                    "box_verdict": sol.get("box_verdict"),
                    "M_float": sol.get("M_float"),
                    "M_box_exact": sol.get("M_box_exact"),
                    "disposition": "ELIMINATION_ERROR",
                    "cert_status": c_status,
                    "local_optimality_certified": loc_ok,
                    "errors": errs,
                }
            )
            continue

        if loc_ok and (cert_json.get("primal_verification") or {}).get("passed", False):
            entry = {
                "stratum_id": sid,
                "solution_id": sol_id,
                "canonical_hash": sol.get("canonical_hash"),
                "box_verdict": sol.get("box_verdict"),
                "M_box_exact": sol.get("M_box_exact"),
                "box_frac": (M_lo, M_hi),
                "certificate": cert_json,
            }
            certified_entries.append(entry)

            if best_cert is None:
                best_cert = cert_json
                best_box = (M_lo, M_hi)
            else:
                cmp_val = _compare_certified_M(cert_json, (M_lo, M_hi), best_cert, best_box, dps=args.dps)
                if cmp_val < 0:
                    best_cert = cert_json
                    best_box = (M_lo, M_hi)
                elif cmp_val == 0 and M_hi < best_box[1]:
                    best_box = (max(best_box[0], M_lo), min(best_box[1], M_hi))
        else:
            inconclusive_entries.append(
                {
                    "stratum_id": sid,
                    "solution_id": sol_id,
                    "box_verdict": sol.get("box_verdict"),
                    "M_float": sol.get("M_float"),
                    "M_box_exact": sol.get("M_box_exact"),
                    "disposition": "INCONCLUSIVE",
                    "cert_status": c_status,
                    "cert_type": (cert_json.get("theorem2_3_second_order") or {}).get("certification_type"),
                    "errors": errs,
                }
            )

    blocking_inconclusive = []
    for inc in inconclusive_entries:
        inc_lo, _ = _cand_M_box(inc)
        if best_box is None or inc_lo <= best_box[1]:
            blocking_inconclusive.append(inc)

    if blocking_inconclusive:
        blockers.append(
            f"{len(blocking_inconclusive)} candidate(s) with M_lo <= M_best_hi failed or were inconclusive "
            f"during elimination/certification: {[(x['stratum_id'], x['solution_id']) for x in blocking_inconclusive[:10]]}."
        )

    if best_cert is None:
        blockers.append("No locally optimal solution was certified across all loaded strata.")
    elif trace_excluded_sids:
        pL_coeffs = (best_cert.get("poly_lambda") or {}).get("coeffs_asc")
        if pL_coeffs != [str(-q), "1"]:
            blockers.append(
                f"EXCLUDED_TRACE_IDENTITY used on {len(trace_excluded_sids)} strata, but certified optimum "
                f"does not attain lambda = q = {q} (got coeffs_asc={pL_coeffs})."
            )

    # 5. Rank all certified local minima and isolate global optima (including exact ties)
    global_optima = []
    suboptimal_certified = []
    distinct_optimal_fingerprints = set()

    if best_cert is not None:
        for entry in certified_entries:
            cmp_val = _compare_certified_M(
                entry["certificate"], entry["box_frac"], best_cert, best_box, dps=args.dps
            )
            cert = entry["certificate"]
            u_fp = _matrix_magnitude_fingerprint(cert["primal_verification"]["U_exact_str"])
            summary_rec = {
                "stratum_id": entry["stratum_id"],
                "solution_id": entry["solution_id"],
                "canonical_hash": entry["canonical_hash"],
                "M_box_exact": entry["M_box_exact"],
                "M_exact_str": cert["primal_verification"]["M_exact_str"],
                "lambda_exact_str": cert["primal_verification"]["lambda_exact_str"],
                "poly_M": cert.get("poly_M"),
                "poly_lambda": cert.get("poly_lambda"),
                "certification_type": cert["theorem2_3_second_order"]["certification_type"],
                "stiefel_max_residual": cert["primal_verification"]["stiefel_max_residual"],
                "minpoly_lambda_residual": cert["primal_verification"]["minpoly_lambda_residual"],
                "U_exact_str": cert["primal_verification"]["U_exact_str"],
                "distinct_matrix_representative": (u_fp not in distinct_optimal_fingerprints) if cmp_val == 0 else None,
            }
            if cmp_val == 0:
                distinct_optimal_fingerprints.add(u_fp)
                global_optima.append(summary_rec)
            else:
                suboptimal_certified.append(summary_rec)

        suboptimal_certified.sort(key=lambda r: mp.mpf(r["M_exact_str"]))

    # 6. Final epistemic status verdict
    if best_cert is None:
        final_status = "INCOMPLETE_NO_OPTIMUM"
    elif args.elim_backend == "pslq" or best_cert.get("status") == "CONJECTURED_PSLQ":
        final_status = "CONJECTURED_PSLQ"
    elif (
        len(blockers) == 0
        and best_cert.get("status") in ("EXACT_LOCAL_CERTIFIED", "EXACT_GLOBAL_PROVEN")
        and best_cert.get("poly_lambda") is not None
        and best_cert.get("poly_M") is not None
    ):
        final_status = "EXACT_GLOBAL_PROVEN"
    elif best_cert.get("status") in ("EXACT_LOCAL_CERTIFIED", "EXACT_GLOBAL_PROVEN"):
        final_status = "EXACT_LOCAL_CERTIFIED"
    else:
        final_status = best_cert.get("status", "INCOMPLETE_NO_OPTIMUM")

    wall = time.perf_counter() - t0

    print(
        f"[select_global] ({m},{n}) DONE in {wall:.2f}s | status={final_status} | "
        f"strata={len(seen_ids)}/{len(manifest_by_id) if args.strata else '?'} | "
        f"certified={len(certified_entries)}, pruned={len(pruned_entries)}, "
        f"rejected={len(rejected_entries)}, inconclusive={len(inconclusive_entries)}",
        file=sys.stderr,
        flush=True,
    )
    if best_cert is not None:
        pL = best_cert.get("poly_lambda") or {}
        pM = best_cert.get("poly_M") or {}
        print(
            f"[select_global]   GLOBAL OPTIMUM: "
            f"lambda = {best_cert['primal_verification']['lambda_exact_str'][:35]} | "
            f"M = {best_cert['primal_verification']['M_exact_str'][:35]}\n"
            f"[select_global]   P_lambda(k) [deg {pL.get('degree')}]: {pL.get('expr_sympy')}\n"
            f"[select_global]   P_M(M)      [deg {pM.get('degree')}]: {pM.get('expr_sympy')}\n"
            f"[select_global]   Optimal solutions: {len(global_optima)} "
            f"({len(distinct_optimal_fingerprints)} distinct matrix orbit(s) by |U|)",
            file=sys.stderr,
            flush=True,
        )
    if blockers:
        print(f"[select_global]   BLOCKERS ({len(blockers)}):", file=sys.stderr, flush=True)
        for b in blockers:
            print(f"[select_global]     - {b}", file=sys.stderr, flush=True)
    if pipeline_errors:
        print(f"[select_global]   PIPELINE ERRORS ({len(pipeline_errors)}):", file=sys.stderr, flush=True)
        for e in pipeline_errors[:5]:
            print(f"[select_global]     - {e}", file=sys.stderr, flush=True)

    out = {
        "m": m,
        "n": n,
        "q": q,
        "r": r,
        "status": final_status,
        "global_proof_complete": bool(final_status == "EXACT_GLOBAL_PROVEN"),
        "global_proof_blockers": blockers,
        "assumptions": manifest_assumptions if args.strata else {
            "symmetry_reduced": False,
            "imposed_equalities": [],
            "manifest_verified": False,
        },
        "coverage": {
            "manifest_file": args.strata,
            "manifest_total_strata": len(manifest_by_id) if args.strata else None,
            "loaded_unique_strata": len(seen_ids),
            "duplicate_stratum_ids": duplicate_ids,
            "missing_stratum_ids": missing_strata,
            "stratum_status_counts": dict(sorted(status_counts.items())),
            "unresolved_strata": unresolved_strata,
        },
        "candidate_summary": {
            "total_surviving_from_strata": len(all_candidates),
            "certified_local_optima": len(certified_entries),
            "pruned_suboptimal_exact": len(pruned_entries),
            "rejected_nonoptimal": len(rejected_entries),
            "inconclusive_or_error": len(inconclusive_entries),
            "elim_backend": args.elim_backend,
            "certify_dps": args.dps,
            "wall_seconds": round(wall, 4),
        },
        "global_optimum": None if best_cert is None else {
            "poly_M": best_cert.get("poly_M"),
            "poly_lambda": best_cert.get("poly_lambda"),
            "M_exact_str": best_cert["primal_verification"]["M_exact_str"],
            "lambda_exact_str": best_cert["primal_verification"]["lambda_exact_str"],
            "M_box_exact": [
                f"{best_box[0].numerator}" if best_box[0].denominator == 1 else f"{best_box[0].numerator}/{best_box[0].denominator}",
                f"{best_box[1].numerator}" if best_box[1].denominator == 1 else f"{best_box[1].numerator}/{best_box[1].denominator}",
            ],
            "num_optimal_solutions": len(global_optima),
            "num_distinct_magnitude_orbits": len(distinct_optimal_fingerprints),
            "solutions": global_optima,
        },
        "suboptimal_certified_local_minima": suboptimal_certified,
        "pruned_suboptimal": pruned_entries,
        "rejected_candidates": rejected_entries,
        "inconclusive_candidates": inconclusive_entries,
        "pipeline_errors": pipeline_errors,
    }

    out_str = json.dumps(out, indent=2) + "\n"
    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()