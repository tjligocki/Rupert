#!/usr/bin/env python3
"""
run_global.py — End-to-end zero-empirical-data driver for the Generalized
Prince Rupert Problem:

    enum_strata.py -> solve_stratum.py (parallel) -> select_global.py (eliminate.py + certify.py)

Given dimensions (m, n), creates a structured workspace whose directories and
files all embed the zero-padded three-digit identifier "{m:03d}_{n:03d}":

    <base-dir>/rupert_MMM_NNN/
        strata_MMM_NNN.json
        solved_MMM_NNN/
            solved_MMM_NNN_s00000.json
            solved_MMM_NNN_s00001.json
            ...
        cache_MMM_NNN/
            elim_*.json
            cert_*.json
        global_MMM_NNN.json
        summary_MMM_NNN.txt

Runs all stages automatically, prints a concise human-readable summary of the
proven minimal polynomials P_lambda(k), P_M(M), exact roots, and optimal
matrix/matrices, and writes the full JSON proof report to global_MMM_NNN.json.
"""

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys
import time
from types import SimpleNamespace


def _worker_solve_stratum_inproc(payload):
    """
    Top-level picklable worker that invokes solve_stratum.solve_stratum_obj
    in-process (amortizing SymPy/mpmath import across all strata in a worker).
    """
    sid, stratum, out_path_str, opts_dict = payload
    out_path = Path(out_path_str)
    if opts_dict["resume"] and out_path.is_file():
        try:
            existing = json.loads(out_path.read_text(encoding="utf-8"))
            if existing.get("stratum_id") == sid and "stratum_status" in existing:
                return {
                    "stratum_id": sid,
                    "ok": True,
                    "resumed": True,
                    "stratum_status": existing["stratum_status"],
                    "surviving": len(existing.get("solutions", [])),
                    "wall_seconds": 0.0,
                    "error": None,
                }
        except Exception:
            pass

    from solve_stratum import solve_stratum_obj

    ns = SimpleNamespace(
        stratum_id=sid,
        backend=opts_dict["backend"],
        msolve_bin=opts_dict["msolve_bin"],
        threads=max(1, opts_dict["threads"]),
        precision=opts_dict["precision"],
        refine_bits=opts_dict["refine_bits"],
        no_saturate_M=opts_dict["no_saturate_M"],
        force_kkt=opts_dict["force_kkt"],
        try_primal_first=False,
        no_global_cutoff=opts_dict["no_global_cutoff"],
        M_max=opts_dict["M_max"],
        export_msolve=None,
    )
    timeout = opts_dict["stratum_timeout"]

    t0 = time.perf_counter()
    try:
        out, surviving = solve_stratum_obj(stratum, ns, quiet=True, timeout=timeout)
        out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
        return {
            "stratum_id": sid,
            "ok": True,
            "resumed": False,
            "stratum_status": out.get("stratum_status", "UNKNOWN"),
            "surviving": len(surviving),
            "wall_seconds": time.perf_counter() - t0,
            "error": None,
        }
    except subprocess.TimeoutExpired:
        wall = time.perf_counter() - t0
        timeout_rec = {
            "m": int(stratum["m"]),
            "n": int(stratum["n"]),
            "stratum_id": sid,
            "canonical_hash": stratum.get("canonical_hash"),
            "stratum_status": "UNRESOLVED_TIMEOUT",
            "solver_meta": {
                "backend": opts_dict["backend"],
                "wall_seconds": round(wall, 4),
                "timeout_seconds": timeout,
            },
            "solutions": [],
        }
        out_path.write_text(json.dumps(timeout_rec, indent=2) + "\n", encoding="utf-8")
        return {
            "stratum_id": sid,
            "ok": False,
            "resumed": False,
            "stratum_status": "UNRESOLVED_TIMEOUT",
            "surviving": 0,
            "wall_seconds": wall,
            "error": f"Timed out after {timeout}s",
        }
    except Exception as exc:
        wall = time.perf_counter() - t0
        err_msg = f"{type(exc).__name__}: {exc}"
        err_rec = {
            "m": int(stratum["m"]),
            "n": int(stratum["n"]),
            "stratum_id": sid,
            "canonical_hash": stratum.get("canonical_hash"),
            "stratum_status": "UNRESOLVED_ERROR",
            "solver_meta": {
                "backend": opts_dict["backend"],
                "wall_seconds": round(wall, 4),
                "error": err_msg,
            },
            "solutions": [],
        }
        out_path.write_text(json.dumps(err_rec, indent=2) + "\n", encoding="utf-8")
        return {
            "stratum_id": sid,
            "ok": False,
            "resumed": False,
            "stratum_status": "UNRESOLVED_ERROR",
            "surviving": 0,
            "wall_seconds": wall,
            "error": err_msg,
        }


def _run_one_stratum(
    sid,
    total_strata,
    tag,
    strata_path,
    out_path,
    script_dir,
    args,
):
    """Run solve_stratum.py for a single stratum ID and return a status dict."""
    if args.resume and out_path.is_file():
        try:
            existing = json.loads(out_path.read_text(encoding="utf-8"))
            if existing.get("stratum_id") == sid and "stratum_status" in existing:
                return {
                    "stratum_id": sid,
                    "ok": True,
                    "resumed": True,
                    "stratum_status": existing["stratum_status"],
                    "surviving": len(existing.get("solutions", [])),
                    "wall_seconds": 0.0,
                    "error": None,
                }
        except Exception:
            pass

    cmd = [
        sys.executable,
        str(script_dir / "solve_stratum.py"),
        "--in", str(strata_path),
        "--stratum-id", str(sid),
        "--backend", args.backend,
        "--msolve-bin", args.msolve_bin,
        "--threads", str(max(1, args.threads)),
        "--precision", str(args.precision),
        "--refine-bits", str(args.refine_bits),
        "--out", str(out_path),
    ]
    if args.no_saturate_M:
        cmd.append("--no-saturate-M")
    if args.force_kkt:
        cmd.append("--force-kkt")
    if args.local_minima or args.no_global_cutoff:
        cmd.append("--no-global-cutoff")
    if args.M_max is not None:
        cmd.extend(["--M-max", str(args.M_max)])

    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            cmd,
            text=True,
            capture_output=True,
            timeout=args.stratum_timeout,
        )
    except subprocess.TimeoutExpired:
        wall = time.perf_counter() - t0
        timeout_rec = {
            "m": args.m,
            "n": args.n,
            "stratum_id": sid,
            "stratum_status": "UNRESOLVED_TIMEOUT",
            "solver_meta": {
                "backend": args.backend,
                "wall_seconds": round(wall, 4),
                "timeout_seconds": args.stratum_timeout,
            },
            "solutions": [],
        }
        out_path.write_text(json.dumps(timeout_rec, indent=2) + "\n", encoding="utf-8")
        return {
            "stratum_id": sid,
            "ok": False,
            "resumed": False,
            "stratum_status": "UNRESOLVED_TIMEOUT",
            "surviving": 0,
            "wall_seconds": wall,
            "error": f"Timed out after {args.stratum_timeout}s",
        }

    wall = time.perf_counter() - t0
    if proc.returncode != 0:
        err_msg = (proc.stderr or proc.stdout or "").strip()
        err_rec = {
            "m": args.m,
            "n": args.n,
            "stratum_id": sid,
            "stratum_status": "UNRESOLVED_ERROR",
            "solver_meta": {
                "backend": args.backend,
                "wall_seconds": round(wall, 4),
                "returncode": proc.returncode,
                "error": err_msg,
            },
            "solutions": [],
        }
        out_path.write_text(json.dumps(err_rec, indent=2) + "\n", encoding="utf-8")
        return {
            "stratum_id": sid,
            "ok": False,
            "resumed": False,
            "stratum_status": "UNRESOLVED_ERROR",
            "surviving": 0,
            "wall_seconds": wall,
            "error": err_msg,
        }

    data = json.loads(out_path.read_text(encoding="utf-8"))
    return {
        "stratum_id": sid,
        "ok": True,
        "resumed": False,
        "stratum_status": data.get("stratum_status", "UNKNOWN"),
        "surviving": len(data.get("solutions", [])),
        "wall_seconds": wall,
        "error": None,
    }


def format_summary_text(report, tag, run_dir, wall_total):
    """Build a crisp, human-readable summary of the global result."""
    m = report["m"]
    n = report["n"]
    status = report["status"]
    cov = report.get("coverage", {})
    csum = report.get("candidate_summary", {})
    opt = report.get("global_optimum")
    blockers = report.get("global_proof_blockers", [])

    lines = [
        "========================================================================",
        f"Generalized Prince Rupert Global Run: (m={m}, n={n}) [{tag}]",
        "========================================================================",
        f"Run directory : {run_dir}",
        f"Engine        : {report.get('engine', 'symbolic')}",
        f"Status        : {status}",
        f"Total wall    : {wall_total:.2f}s",
        f"Strata loaded : {cov.get('loaded_unique_strata')} / {cov.get('manifest_total_strata')}",
        f"Stratum states: {cov.get('stratum_status_counts')}",
        f"Candidates    : total={csum.get('total_surviving_from_strata')}, "
        f"certified={csum.get('certified_local_optima')}, "
        f"pruned={csum.get('pruned_suboptimal_exact')}, "
        f"rejected={csum.get('rejected_nonoptimal')}, "
        f"inconclusive={csum.get('inconclusive_or_error')}",
        "",
    ]

    if opt is not None:
        pL = opt.get("poly_lambda") or {}
        pM = opt.get("poly_M") or {}
        lines.extend([
            "--- Global Optimum ---",
            f"lambda = f(m,n)^2 = {opt.get('lambda_exact_str')}",
            f"M      = 1/f(m,n) = {opt.get('M_exact_str')}",
            f"M exact box       = {opt.get('M_box_exact')}",
            "",
            f"P_lambda(k) [deg {pL.get('degree')}, irred={pL.get('irreducible')}]:",
            f"  SymPy      : {pL.get('expr_sympy')}",
            f"  Mathematica: {pL.get('expr_mathematica')}",
            f"  coeffs_asc : {pL.get('coeffs_asc')}",
            "",
            f"P_M(M)      [deg {pM.get('degree')}, irred={pM.get('irreducible')}]:",
            f"  SymPy      : {pM.get('expr_sympy')}",
            f"  Mathematica: {pM.get('expr_mathematica')}",
            f"  coeffs_asc : {pM.get('coeffs_asc')}",
            "",
            f"Optimal solutions: {opt.get('num_optimal_solutions')} "
            f"({opt.get('num_distinct_magnitude_orbits')} distinct magnitude orbit(s))",
        ])

        for idx, sol in enumerate(opt.get("solutions", [])):
            lines.append(
                f"\n  [Optimal Solution {idx}] stratum_id={sol.get('stratum_id')}, "
                f"solution_id={sol.get('solution_id')}, "
                f"cert={sol.get('certification_type')}, "
                f"stiefel_res={sol.get('stiefel_max_residual')}, "
                f"poly_k_res={sol.get('minpoly_lambda_residual')}"
            )
            for row in sol.get("U_exact_str", []):
                row_disp = ", ".join(v if len(v) <= 22 else v[:22] for v in row)
                lines.append(f"    [ {row_disp} ]")
    else:
        lines.append("--- Global Optimum: NONE CERTIFIED ---")

    subopt = report.get("suboptimal_certified_local_minima", [])
    if subopt:
        lines.append(f"\n--- Suboptimal Certified Local Minima ({len(subopt)}) ---")
        for s in subopt:
            pL = s.get("poly_lambda") or {}
            lines.append(
                f"  sid={s.get('stratum_id')} sol={s.get('solution_id')} | "
                f"lambda={str(s.get('lambda_exact_str'))[:24]} | "
                f"P_lambda(k)={pL.get('expr_sympy')}"
            )

    if blockers:
        lines.append(f"\n--- Global Proof Blockers ({len(blockers)}) ---")
        for b in blockers:
            lines.append(f"  - {b}")

    lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Run the complete zero-empirical-data Generalized Prince Rupert pipeline "
            "(enum_strata -> solve_stratum -> select_global/eliminate/certify) for (m, n)."
        )
    )
    parser.add_argument("m", type=int, help="Inner cube dimension m (1 <= m <= 999).")
    parser.add_argument("n", type=int, help="Outer hypercube dimension n (m <= n <= 999).")
    parser.add_argument(
        "--base-dir", default=".",
        help="Parent directory in which rupert_MMM_NNN/ will be created (default: current directory).",
    )
    parser.add_argument(
        "--script-dir", default=None,
        help="Directory containing enum_strata.py, solve_stratum.py, eliminate.py, certify.py, select_global.py "
             "(default: directory containing run_global.py).",
    )
    parser.add_argument(
        "--backend", choices=["msolve", "sympy"], default="msolve",
        help="Backend for solve_stratum.py real-root isolation (default: msolve).",
    )
    parser.add_argument(
        "--elim-backend", choices=["msolve", "sympy", "wolfram", "pslq"], default=None,
        help="Backend for eliminate.py inside select_global.py (default: matches --backend).",
    )
    parser.add_argument(
        "--workers", type=int, default=1,
        help="Number of strata to solve concurrently (default: 1).",
    )
    parser.add_argument(
        "--threads", type=int, default=1,
        help="Threads per solve_stratum.py msolve invocation (default: 1).",
    )
    parser.add_argument(
        "--elim-threads", type=int, default=None,
        help="Threads for eliminate.py msolve calls inside select_global.py (default: max(threads, workers)).",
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
        "--precision", type=int, default=128,
        help="Binary precision bits for solve_stratum.py isolating boxes (default: 128).",
    )
    parser.add_argument(
        "--refine-bits", type=int, default=256,
        help="Refinement precision bits for ambiguous boxes in solve_stratum.py (default: 256).",
    )
    parser.add_argument(
        "--dps", type=int, default=100,
        help="Decimal precision digits for certify.py (default: 100).",
    )
    parser.add_argument(
        "--stratum-timeout", type=float, default=None,
        help="Optional per-stratum timeout in seconds for solve_stratum.py (default: none).",
    )
    parser.add_argument(
        "--resume", action="store_true",
        help="Reuse existing strata_MMM_NNN.json and already-solved stratum JSON files.",
    )
    parser.add_argument(
        "--all-active", action="store_true",
        help="Pass --all-active to enum_strata.py (proven for m <= 2; explicit assumption for m >= 3).",
    )
    parser.add_argument(
        "--local-minima", action="store_true",
        help="Pass --local-minima to enum_strata.py and --no-global-cutoff to solve_stratum.py.",
    )
    parser.add_argument(
        "--no-global-cutoff", action="store_true",
        help="Pass --no-global-cutoff to solve_stratum.py.",
    )
    parser.add_argument(
        "--no-saturate-M", action="store_true",
        help="Pass --no-saturate-M to solve_stratum.py.",
    )
    parser.add_argument(
        "--force-kkt", action="store_true",
        help="Pass --force-kkt to solve_stratum.py.",
    )
    parser.add_argument(
        "--M-max", type=float, default=None,
        help="Optional exact upper bound cutoff on M passed to solve_stratum.py.",
    )
    parser.add_argument(
        "--certify-all", action="store_true",
        help="Pass --certify-all to select_global.py (catalog every local minimum instead of exact suboptimal pruning).",
    )
    parser.add_argument(
        "--engine", choices=["auto", "symbolic", "path_a"], default="auto",
        help="Global proof engine: auto selects path_a for m=3, n mod 3 in {0,1} (global proof) and symbolic otherwise (default: auto).",
    )
    args = parser.parse_args()

    m, n = args.m, args.n
    if m < 1 or n < m or n > 999:
        print(
            f"[run_global] ERROR: require 1 <= m <= n <= 999, got m={m}, n={n}.",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)

    elim_backend = args.elim_backend if args.elim_backend is not None else args.backend
    elim_threads = args.elim_threads if args.elim_threads is not None else max(args.threads, args.workers)
    script_dir = Path(args.script_dir).resolve() if args.script_dir else Path(__file__).resolve().parent

    path_a_eligible = (
        m == 3
        and args.backend == "msolve"
        and not args.local_minima
        and not args.no_global_cutoff
        and not args.force_kkt
        and not args.certify_all
        and args.M_max is None
    )
    engine = ("path_a" if path_a_eligible else "symbolic") if args.engine == "auto" else args.engine
    if engine == "path_a" and m != 3:
        print(
            f"[run_global] ERROR: --engine path_a requires m=3, got ({m}, {n}).",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)
    if engine == "path_a" and (args.local_minima or args.certify_all):
        print(
            "[run_global] ERROR: --engine path_a proves global optimality only; use --engine symbolic with --local-minima/--certify-all.",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)

    if engine == "path_a":
        required_scripts = ["enum_strata.py", "path_a_iv.py", "prove_m3_path_a.py"]
    else:
        required_scripts = ["enum_strata.py", "solve_stratum.py", "eliminate.py", "certify.py", "select_global.py"]
    for name in required_scripts:
        if not (script_dir / name).is_file():
            print(
                f"[run_global] ERROR: required script '{name}' not found in '{script_dir}'.",
                file=sys.stderr,
                flush=True,
            )
            sys.exit(1)

    # Zero-padded 3-digit "m_n" identifier used across every directory and file name
    tag = f"{m:03d}_{n:03d}"
    run_dir = Path(args.base_dir) / f"rupert_{tag}"
    solved_dir = run_dir / f"solved_{tag}"
    cache_dir = run_dir / f"cache_{tag}"
    strata_path = run_dir / f"strata_{tag}.json"
    global_path = run_dir / f"global_{tag}.json"
    summary_path = run_dir / f"summary_{tag}.txt"

    run_dir.mkdir(parents=True, exist_ok=True)
    if engine == "symbolic":
        solved_dir.mkdir(parents=True, exist_ok=True)
        cache_dir.mkdir(parents=True, exist_ok=True)

    t_start = time.perf_counter()
    print(
        f"[run_global] Starting ({m}, {n}) [{tag}] in '{run_dir}' | engine={engine} | "
        f"solve_backend={args.backend} (workers={args.workers}, threads={args.threads}) | "
        f"elim_backend={elim_backend} (threads={elim_threads}) | dps={args.dps}",
        file=sys.stderr,
        flush=True,
    )

    # ------------------------------------------------------------------
    # Stage 1: enum_strata.py
    # ------------------------------------------------------------------
    if args.resume and strata_path.is_file():
        print(f"[run_global] [1/3] Reusing existing manifest: {strata_path}", file=sys.stderr, flush=True)
    else:
        print(f"[run_global] [1/3] Enumerating canonical strata -> {strata_path}", file=sys.stderr, flush=True)
        enum_cmd = [
            sys.executable,
            str(script_dir / "enum_strata.py"),
            str(m),
            str(n),
            "--out", str(strata_path),
        ]
        if args.all_active:
            enum_cmd.append("--all-active")
        if args.local_minima:
            enum_cmd.append("--local-minima")

        p_enum = subprocess.run(enum_cmd, text=True)
        if p_enum.returncode != 0:
            print(f"[run_global] ERROR: enum_strata.py failed (rc={p_enum.returncode}).", file=sys.stderr, flush=True)
            sys.exit(p_enum.returncode)

    manifest = json.loads(strata_path.read_text(encoding="utf-8"))
    strata_list = manifest.get("strata", [])
    n_strata = len(strata_list)
    if n_strata == 0:
        print("[run_global] ERROR: enum_strata.py produced 0 strata.", file=sys.stderr, flush=True)
        sys.exit(1)

    if engine == "path_a":
        reused = False
        if args.resume and global_path.is_file():
            try:
                prev = json.loads(global_path.read_text(encoding="utf-8"))
                if prev.get("status") == "EXACT_GLOBAL_PROVEN" and prev.get("engine") == "path_a_v51":
                    reused = True
                    print(f"[run_global] [2/2] Reusing verified Path A proof: {global_path}", file=sys.stderr, flush=True)
            except Exception:
                pass
        if not reused:
            print(
                f"[run_global] [2/2] Running prove_m3_path_a.py ({n_strata} |J|=0 strata, workers={args.workers}, threads={elim_threads})...",
                file=sys.stderr,
                flush=True,
            )
            pa_cmd = [
                sys.executable,
                str(script_dir / "prove_m3_path_a.py"),
                "--strata", str(strata_path),
                "--out", str(global_path),
                "--workers", str(max(1, args.workers)),
                "--threads", str(max(1, elim_threads)),
                "--msolve-bin", args.msolve_bin,
                "--dps", str(max(140, args.dps)),
            ]
            if args.stratum_timeout is not None:
                pa_cmd.extend(["--stratum-timeout", str(args.stratum_timeout)])
            p_pa = subprocess.run(pa_cmd, text=True)
            if p_pa.returncode != 0:
                print(f"[run_global] ERROR: prove_m3_path_a.py failed (rc={p_pa.returncode}).", file=sys.stderr, flush=True)
                sys.exit(p_pa.returncode)

        wall_total = time.perf_counter() - t_start
        report = json.loads(global_path.read_text(encoding="utf-8"))
        summary_text = format_summary_text(report, tag, run_dir, wall_total)
        summary_path.write_text(summary_text, encoding="utf-8")
        sys.stdout.write(summary_text)
        print(
            f"[run_global] Wrote JSON report -> {global_path} and summary -> {summary_path}",
            file=sys.stderr,
            flush=True,
        )
        return

    # ------------------------------------------------------------------
    # Stage 2: solve_stratum.py across all strata
    # ------------------------------------------------------------------
    q, r = divmod(n, m)
    can_trace_exclude = (
        (r == 0)
        and (not args.local_minima)
        and (not args.no_global_cutoff)
        and (not args.certify_all)
        and (args.M_max is None)
    )
    manifest_assumptions = manifest.get("assumptions", {"symmetry_reduced": False, "imposed_equalities": []})

    trace_strata = []
    solve_strata = []
    for s in strata_list:
        has_mixed_or_inactive = (len(s.get("inactive_rows", [])) > 0) or any(
            sum(1 for v in row if v != 0) >= 2 for row in s["sign_matrix"]
        )
        if can_trace_exclude and has_mixed_or_inactive:
            trace_strata.append(s)
        else:
            solve_strata.append(s)

    print(
        f"[run_global] [2/3] Solving {n_strata} canonical strata into '{solved_dir}' "
        f"(workers={args.workers}, trace_excluded={len(trace_strata)}, to_solve={len(solve_strata)})...",
        file=sys.stderr,
        flush=True,
    )

    done_count = 0
    cand_strata = 0
    unresolved_count = 0
    resumed_count = 0

    if trace_strata:
        t_tr = time.perf_counter()
        for s in trace_strata:
            sid = int(s["stratum_id"])
            out_p = solved_dir / f"solved_{tag}_s{sid:05d}.json"
            if args.resume and out_p.is_file():
                resumed_count += 1
                done_count += 1
                continue
            rec = {
                "m": m,
                "n": n,
                "stratum_id": sid,
                "canonical_hash": s.get("canonical_hash"),
                "stratum_status": "EXCLUDED_TRACE_IDENTITY",
                "assumptions": manifest_assumptions,
                "solver_meta": {
                    "backend": args.backend,
                    "precision_bits": args.precision,
                    "wall_seconds": 0.0,
                    "final_ideal_type": "TRACE_IDENTITY_EXCLUDED",
                    "algebraic_dim": -1,
                    "escalation_trace": [
                        f"EXACT_TRACE_IDENTITY_EXCLUDED(m={m}|n={n},q={q},has_mixed_or_inactive=True)"
                    ],
                    "raw_real_boxes": 0,
                    "surviving_solutions": 0,
                    "rejected_boxes": 0,
                    "ambiguous_boxes": 0,
                },
                "solutions": [],
            }
            out_p.write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
            done_count += 1
        print(
            f"[run_global]   Exact Trace Identity ({m} | {n}): closed {len(trace_strata)}/{n_strata} "
            f"mixed/inactive strata in {time.perf_counter() - t_tr:.3f}s",
            file=sys.stderr,
            flush=True,
        )

    verbose_per_stratum = len(solve_strata) <= 50
    t_stage2 = time.perf_counter()
    last_log_t = t_stage2
    solved_batch = 0

    def _log_progress(res):
        nonlocal done_count, cand_strata, unresolved_count, resumed_count, last_log_t, solved_batch
        done_count += 1
        solved_batch += 1
        if res["resumed"]:
            resumed_count += 1
        if res["surviving"] > 0:
            cand_strata += 1
        is_unres = res["stratum_status"] not in (
            "EMPTY", "NO_INTERIOR_REAL_ROOTS", "SOLVED_WITH_CANDIDATES", "EXCLUDED_TRACE_IDENTITY"
        )
        if is_unres:
            unresolved_count += 1

        now = time.perf_counter()
        if verbose_per_stratum or is_unres or (res["surviving"] > 0 and solved_batch <= 100):
            rtag = " (resumed)" if res["resumed"] else f" ({res['wall_seconds']:.2f}s)"
            print(
                f"[run_global]   [{done_count:4d}/{n_strata}] sid={res['stratum_id']:5d} -> "
                f"{res['stratum_status']} | surviving={res['surviving']}{rtag}",
                file=sys.stderr,
                flush=True,
            )
        elif (solved_batch % 200 == 0) or (now - last_log_t >= 15.0) or (done_count == n_strata):
            last_log_t = now
            elapsed = now - t_stage2
            eta = (elapsed / solved_batch) * (len(solve_strata) - solved_batch) if solved_batch > 0 else 0.0
            print(
                f"[run_global]   [{done_count:4d}/{n_strata}] solved={solved_batch}/{len(solve_strata)} | "
                f"with_cand={cand_strata} unresolved={unresolved_count} | elapsed={elapsed:.1f}s eta={eta:.1f}s",
                file=sys.stderr,
                flush=True,
            )
        if res["error"]:
            print(f"[run_global]     ERROR: {res['error']}", file=sys.stderr, flush=True)

    use_inproc = (script_dir == Path(__file__).resolve().parent)
    if solve_strata:
        workers = max(1, min(args.workers, len(solve_strata)))
        if use_inproc:
            opts_dict = {
                "resume": args.resume,
                "backend": args.backend,
                "msolve_bin": args.msolve_bin,
                "threads": args.threads,
                "precision": args.precision,
                "refine_bits": args.refine_bits,
                "no_saturate_M": args.no_saturate_M,
                "force_kkt": args.force_kkt,
                "no_global_cutoff": bool(args.local_minima or args.no_global_cutoff),
                "M_max": args.M_max,
                "stratum_timeout": args.stratum_timeout,
            }
            payloads = []
            for s in solve_strata:
                sid = int(s["stratum_id"])
                s_copy = dict(s)
                s_copy.setdefault("assumptions", manifest_assumptions)
                payloads.append((sid, s_copy, str(solved_dir / f"solved_{tag}_s{sid:05d}.json"), opts_dict))

            if workers == 1:
                for pl in payloads:
                    _log_progress(_worker_solve_stratum_inproc(pl))
            else:
                with ProcessPoolExecutor(max_workers=workers) as ex:
                    futs = {ex.submit(_worker_solve_stratum_inproc, pl): pl[0] for pl in payloads}
                    for fut in as_completed(futs):
                        _log_progress(fut.result())
        else:
            stratum_ids = [int(s["stratum_id"]) for s in solve_strata]
            if workers == 1:
                for sid in stratum_ids:
                    out_p = solved_dir / f"solved_{tag}_s{sid:05d}.json"
                    res = _run_one_stratum(sid, n_strata, tag, strata_path, out_p, script_dir, args)
                    _log_progress(res)
            else:
                with ThreadPoolExecutor(max_workers=workers) as ex:
                    futs = {
                        ex.submit(
                            _run_one_stratum,
                            sid,
                            n_strata,
                            tag,
                            strata_path,
                            solved_dir / f"solved_{tag}_s{sid:05d}.json",
                            script_dir,
                            args,
                        ): sid
                        for sid in stratum_ids
                    }
                    for fut in as_completed(futs):
                        _log_progress(fut.result())

    print(
        f"[run_global] [2/3] Strata sweep finished: {n_strata} total "
        f"(resumed={resumed_count}, with_candidates={cand_strata}, unresolved={unresolved_count}).",
        file=sys.stderr,
        flush=True,
    )

    # ------------------------------------------------------------------
    # Stage 3: select_global.py (runs eliminate.py + certify.py)
    # ------------------------------------------------------------------
    print(
        f"[run_global] [3/3] Aggregating, eliminating, and certifying -> {global_path}",
        file=sys.stderr,
        flush=True,
    )
    sel_cmd = [
        sys.executable,
        str(script_dir / "select_global.py"),
        "--strata", str(strata_path),
        "--solved-dir", str(solved_dir),
        "--pattern", f"solved_{tag}_s*.json",
        "--elim-backend", elim_backend,
        "--threads", str(max(1, elim_threads)),
        "--msolve-bin", args.msolve_bin,
        "--wolfram-bin", args.wolfram_bin,
        "--dps", str(args.dps),
        "--cache-dir", str(cache_dir),
        "--script-dir", str(script_dir),
        "--out", str(global_path),
    ]
    if args.certify_all:
        sel_cmd.append("--certify-all")

    p_sel = subprocess.run(sel_cmd, text=True)
    if p_sel.returncode != 0:
        print(f"[run_global] ERROR: select_global.py failed (rc={p_sel.returncode}).", file=sys.stderr, flush=True)
        sys.exit(p_sel.returncode)

    wall_total = time.perf_counter() - t_start
    report = json.loads(global_path.read_text(encoding="utf-8"))
    summary_text = format_summary_text(report, tag, run_dir, wall_total)
    summary_path.write_text(summary_text, encoding="utf-8")

    # Print clean summary to stdout
    sys.stdout.write(summary_text)
    print(
        f"[run_global] Wrote JSON report -> {global_path} and summary -> {summary_path}",
        file=sys.stderr,
        flush=True,
    )


if __name__ == "__main__":
    main()