#!/usr/bin/env python3
"""
finish_stage_c.py — Re-run only unresolved degenerate Path A checks in an
existing rupert_MMM_NNN/ directory without repeating Stage B, then audit and
regenerate summary_MMM_NNN.txt.
"""

import argparse
import json
from pathlib import Path
import sys
import time

from path_a_iv import exclude_stratum_v51
from prove_m3_path_a import audit_global_report
from run_global import format_summary_text


def main():
    parser = argparse.ArgumentParser(description="Finish unresolved Stage C degenerate checks in place.")
    parser.add_argument("run_dir", help="Path to rupert_MMM_NNN directory (e.g. test_runs/rupert_003_013).")
    parser.add_argument("--timeout", type=float, default=60.0, help="Per-stratum degenerate Path A timeout (default: 60s).")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    global_files = sorted(run_dir.glob("global_*.json"))
    assert len(global_files) == 1, f"Expected 1 global_*.json in {run_dir}, found {global_files}"
    global_path = global_files[0]

    report = json.loads(global_path.read_text(encoding="utf-8"))
    m, n = int(report["m"]), int(report["n"])
    tag = f"{m:03d}_{n:03d}"
    strata_path = run_dir / f"strata_{tag}.json"
    summary_path = run_dir / f"summary_{tag}.txt"

    strata = json.loads(strata_path.read_text(encoding="utf-8"))["strata"]
    by_id = {int(s["stratum_id"]): s for s in strata}
    lam_cut = float(report["stage_b_path_a"]["lam_cut_float64"])

    t_extra = time.perf_counter()
    new_blockers = []

    for surv in report["stage_c_survivors"]:
        sid = int(surv["sid"])
        gm = surv["generic_msolve"]
        gen_ok = (
            gm["status"] == "OK"
            and gm["dim"] in (-1, 0)
            and all(bx["verdict"] != "SURVIVING_CANDIDATE" for bx in gm["box_verdicts"])
        )
        if surv["degenerate_path_a"]["status"] != "PROVEN_EXCLUDED":
            sig = by_id[sid]["sign_matrix"]
            dres = exclude_stratum_v51(sig, lam_cut, only_degenerate=True, timeout=args.timeout)
            print(
                f"[finish_stage_c] sid={sid}: degenerate(PathA)={dres['status']} "
                f"evals={dres['evals']} refuted={dres['refuted']} wall={dres['wall']:.2f}s",
                flush=True,
            )
            surv["degenerate_path_a"] = {
                "status": dres["status"],
                "evals": dres["evals"],
                "refuted_leaves": dres["refuted"],
                "wall_s": round(dres["wall"], 4),
            }
        deg_ok = (surv["degenerate_path_a"]["status"] == "PROVEN_EXCLUDED")
        if not (gen_ok and deg_ok):
            new_blockers.append(f"Stage C survivor sid={sid} unresolved (gen_ok={gen_ok}, deg_ok={deg_ok}).")

    extra_wall = time.perf_counter() - t_extra
    report["global_proof_blockers"] = new_blockers
    report["status"] = "EXACT_GLOBAL_PROVEN" if not new_blockers else "INCOMPLETE_UNRESOLVED"

    counts = report["coverage"]["stratum_status_counts"]
    counts["STAGE_C_EXCLUDED"] = len(report["stage_c_survivors"]) - len(new_blockers)
    if new_blockers:
        counts["STAGE_C_UNRESOLVED"] = len(new_blockers)
    else:
        counts.pop("STAGE_C_UNRESOLVED", None)

    report["candidate_summary"]["inconclusive_or_error"] = len(new_blockers)
    total_wall = round(float(report["timing"]["total_wall_s"]) + extra_wall, 4)
    report["timing"]["total_wall_s"] = total_wall

    global_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    if report["status"] == "EXACT_GLOBAL_PROVEN":
        audit_global_report(global_path, strata_path)
        summary_text = format_summary_text(report, tag, run_dir, total_wall)
        summary_path.write_text(summary_text, encoding="utf-8")
        sys.stdout.write(summary_text)
        print(f"[finish_stage_c] ({m}, {n}) CERTIFIED & AUDITED: PASS -> {global_path}", file=sys.stderr)
    else:
        print(f"[finish_stage_c] ({m}, {n}) STILL INCOMPLETE: {new_blockers}", file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()