#!/usr/bin/env python3
"""
inspect_rupert.py — Fast, read-only structural inspector for Generalized Prince
Rupert `rupert_MMM_NNN/` workspace directories (safe to run while surveys run).

For each specified workspace directory (e.g., Local/rupert_007_*), extracts:
  1. High-precision lambda, Delta = lambda - q, M, status, and certification tag
     (plus an automatic small-denominator rational check on Delta & lambda);
  2. Active pure-row counts p_k and column deficits d_k = q - p_k;
  3. Normalized mixed-row decomposition (u_hat = u / M, ||u_hat||_1 = 1),
     grouping symmetric bridge/hyperedge rows by support and coordinate magnitudes;
  4. Top-K find_opt.py local-optimum clusters with hit counts and row_nnz
     histograms (and optional detailed mixed-row breakdown for runner-up decoys).

Uses only the Python standard library and runs in < 0.5 seconds.
"""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation, getcontext
from fractions import Fraction
import json
from pathlib import Path
import sys

getcontext().prec = 120


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _load_json(path):
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _to_dec(val):
    if val is None:
        return None
    if isinstance(val, Decimal):
        return val
    try:
        if isinstance(val, float):
            return Decimal(repr(val))
        return Decimal(str(val).strip())
    except (InvalidOperation, ValueError):
        return None


def _rational_hint(val_dec, max_den=10000, tol_str="1e-12"):
    """Return a Fraction string if val_dec matches a small rational within tol."""
    if val_dec is None:
        return None
    try:
        fr = Fraction(val_dec).limit_denominator(max_den)
        err = abs(val_dec - Decimal(fr.numerator) / Decimal(fr.denominator))
        if err <= Decimal(tol_str):
            return f"{fr.numerator}/{fr.denominator} (err={float(err):.2e})"
    except Exception:
        pass
    return None


def _row_nnz_from_U(U_rows, tol=1e-5):
    """Compute compact row_nnz histogram directly from a numeric matrix U."""
    cnt = Counter()
    for row in U_rows:
        nz = sum(1 for v in row if abs(float(v)) > tol)
        cnt[nz] += 1
    return " ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))


def _analyze_matrix_structure(U_dec, M_dec, m, n, zero_tol=Decimal("1e-7")):
    """
    Decompose U_dec (n x m Decimal matrix) normalized as u_hat = U_dec / M_dec
    into active pure-row counts, column deficits, and grouped mixed-row orbits.
    """
    q, _r = divmod(n, m)
    pure_counts = [0] * m
    inactive_count = 0
    nnz_hist = Counter()

    # Group mixed rows by (support_tuple, rounded_mags_tuple)
    mixed_groups = defaultdict(lambda: {"count": 0, "signs": Counter(), "mags_hi": None})

    for row in U_dec:
        u_hat = [v / M_dec for v in row]
        l1 = sum(abs(v) for v in u_hat)
        is_inactive = (Decimal(1) - l1) > Decimal("1e-5")
        if is_inactive:
            inactive_count += 1

        supp = tuple(j for j, v in enumerate(u_hat) if abs(v) > zero_tol)
        nnz_hist[len(supp)] += 1

        if len(supp) == 1 and not is_inactive:
            pure_counts[supp[0]] += 1
            continue

        if not supp:
            continue

        # Canonicalize row sign so first nonzero coordinate is positive
        flip = Decimal(-1) if u_hat[supp[0]] < 0 else Decimal(1)
        canon_vals = [flip * u_hat[j] for j in supp]
        mags_key = tuple(round(abs(float(v)), 7) for v in canon_vals)
        sign_str = "".join("+" if v > 0 else "-" for v in canon_vals)

        g = mixed_groups[(supp, mags_key)]
        g["count"] += 1
        g["signs"][sign_str] += 1
        if g["mags_hi"] is None:
            g["mags_hi"] = [abs(v) for v in canon_vals]

    # Sort mixed groups by (nnz, support, descending count)
    ordered_mixed = []
    for (supp, mags_key), info in sorted(
        mixed_groups.items(),
        key=lambda kv: (len(kv[0][0]), kv[0][0], -kv[1]["count"]),
    ):
        ordered_mixed.append({
            "nnz": len(supp),
            "supp": supp,
            "count": info["count"],
            "mags_hi": info["mags_hi"],
            "signs": dict(sorted(info["signs"].items())),
        })

    deficits = [q - p for p in pure_counts]
    row_nnz = " ".join(f"{k}:{v}" for k, v in sorted(nnz_hist.items()))
    return {
        "row_nnz": row_nnz,
        "pure_counts": pure_counts,
        "deficits": deficits,
        "inactive_count": inactive_count,
        "mixed_groups": ordered_mixed,
    }


def _format_mixed_lines(struct, indent="    ", show_rational_mags=True):
    lines = []
    for mg in struct["mixed_groups"]:
        supp_s = ",".join(str(j) for j in mg["supp"])
        mag_parts = []
        for v in mg["mags_hi"]:
            s_v = f"{float(v):.10f}"
            if show_rational_mags:
                rh = _rational_hint(v, max_den=500, tol_str="1e-9")
                if rh is not None:
                    s_v = f"{s_v} (={rh.split()[0]})"
            mag_parts.append(s_v)
        sign_s = ", ".join(
            f"{sgn}x{cnt}" if cnt > 1 else sgn for sgn, cnt in mg["signs"].items()
        )
        lines.append(
            f"{indent}{mg['count']:2d}x [{mg['nnz']}-nz] cols=({supp_s}) "
            f"mags=[{', '.join(mag_parts)}] signs={{{sign_s}}}"
        )
    return lines


# ---------------------------------------------------------------------------
# Directory inspector
# ---------------------------------------------------------------------------

def inspect_one_dir(rdir, top_clusters=5, show_runner_up=False):
    rdir = Path(rdir)
    parts = rdir.name.split("_")
    if len(parts) != 3 or parts[0] != "rupert":
        return f"[skip] {rdir}: expected directory named rupert_MMM_NNN\n"
    m = int(parts[1])
    n = int(parts[2])
    q, r = divmod(n, m)
    tag = f"{m:03d}_{n:03d}"

    find_d = _load_json(rdir / f"find_{tag}.json")
    ideal_d = _load_json(rdir / f"ideal_{tag}.json")
    elim_d = _load_json(rdir / f"elim_{tag}.json")
    cert_d = _load_json(rdir / f"cert_{tag}.json")

    # Determine best precision U, M, lambda, and metadata
    status = "MISSING"
    cert_type = "-"
    stiefel_res = "-"
    gamma_eigs = None
    poly_lam = None
    U_dec = None
    M_dec = None
    lam_dec = None
    prec_source = "none"

    if cert_d:
        status = cert_d.get("status", "UNKNOWN")
        so = cert_d.get("theorem2_3_second_order") or {}
        cert_type = so.get("certification_type", "-")
        kkt = cert_d.get("theorem1_kkt") or {}
        gamma_eigs = kkt.get("Gamma_eigs_float")
        poly_lam = cert_d.get("poly_lambda")
        pv = cert_d.get("primal_verification") or {}
        stiefel_res = pv.get("stiefel_max_residual", "-")
        lam_dec = _to_dec(pv.get("lambda_exact_str"))
        M_dec = _to_dec(pv.get("M_exact_str"))
        U_raw = pv.get("U_exact_str")
        if U_raw and M_dec:
            U_dec = [[_to_dec(v) for v in row] for row in U_raw]
            prec_source = f"cert_{tag}.json"

    if U_dec is None and find_d and find_d.get("candidates"):
        c0 = find_d["candidates"][0]
        if status == "MISSING":
            status = "FIND_ONLY" if ideal_d is None else ideal_d.get("status", "IDEAL_ONLY")
        M_dec = _to_dec(c0.get("M_float"))
        lam_dec = _to_dec(c0.get("lambda_float"))
        U_raw = c0.get("U")
        if U_raw and M_dec:
            U_dec = [[_to_dec(v) for v in row] for row in U_raw]
            prec_source = f"find_{tag}.json"

    if lam_dec is None and elim_d:
        ri = elim_d.get("root_isolation") or {}
        lam_dec = _to_dec(ri.get("lambda_decimal_str"))
        M_dec = _to_dec(ri.get("M_decimal_str"))

    restarts = None
    hits_str = "-"
    cands = []
    if find_d and find_d.get("candidates"):
        cands = find_d["candidates"]
        restarts = (find_d.get("search_meta") or {}).get("restarts")
        if restarts:
            hits_str = f"{cands[0].get('hit_count', '?')}/{restarts}"

    ideal_desc = "-"
    if ideal_d and isinstance(ideal_d.get("ideal"), dict):
        idl = ideal_d["ideal"]
        ideal_desc = (
            f"{idl.get('type', '?')} "
            f"(vars={len(idl.get('variables') or [])}, eqs={len(idl.get('polynomials') or [])})"
        )

    lines = [
        "=" * 100,
        f"({m}, {n}) [q={q}, r={r}] | status={status} | cert={cert_type} | hits={hits_str} | src={prec_source}",
        "=" * 100,
    ]

    if lam_dec is not None:
        delta_dec = lam_dec - Decimal(q)
        lam_s = f"{lam_dec:.50f}".rstrip("0").rstrip(".")
        del_s = f"{delta_dec:.50f}".rstrip("0").rstrip(".")
        lines.append(f"  lambda       : {lam_s}")
        lines.append(f"  Delta = l-q  : {del_s}")
        rh_lam = _rational_hint(lam_dec, max_den=10000, tol_str="1e-12")
        rh_del = _rational_hint(delta_dec, max_den=10000, tol_str="1e-12")
        if rh_lam is not None:
            lines.append(f"  RATIONAL HIT : lambda == {rh_lam}  |  Delta == {rh_del}")
    if M_dec is not None:
        m_s = f"{M_dec:.50f}".rstrip("0").rstrip(".")
        lines.append(f"  M = 1/sqrt(l): {m_s}")

    lines.append(f"  ideal        : {ideal_desc} | stiefel_res={stiefel_res}")
    if gamma_eigs is not None:
        lines.append(f"  Gamma eigs   : {[round(x, 6) for x in gamma_eigs]}")
    if isinstance(poly_lam, dict):
        lines.append(f"  P_lambda(k)  : [deg {poly_lam.get('degree')}] {poly_lam.get('expr_sympy')}")

    if U_dec is not None and M_dec is not None:
        struct = _analyze_matrix_structure(U_dec, M_dec, m, n)
        lines.append(
            f"  row_nnz      : {struct['row_nnz']} (inactive={struct['inactive_count']})"
        )
        lines.append(
            f"  pure p_k     : {struct['pure_counts']}  |  deficits d_k=q-p_k : {struct['deficits']}"
        )
        if struct["mixed_groups"]:
            lines.append("  Mixed-row decomposition (u_hat = u / M):")
            lines.extend(_format_mixed_lines(struct, indent="    "))

    # Top-K find_opt clusters
    if cands and top_clusters > 0:
        lines.append(f"  Top {min(top_clusters, len(cands))} find_opt clusters (of {len(cands)} total, R={restarts}):")
        for c in cands[:top_clusters]:
            cid = c.get("candidate_id", "?")
            hc = c.get("hit_count", 0)
            lf = float(c.get("lambda_float", 0.0))
            df = lf - q
            ores = float(c.get("ortho_residual", 0.0))
            nnz_c = _row_nnz_from_U(c["U"]) if c.get("U") else "-"
            lines.append(
                f"    cand#{cid:<2d} | hits={hc:4d}/{restarts or '?'} | "
                f"lam={lf:16.12f} (Delta={df:14.10f}) | ortho={ores:.1e} | nnz=({nnz_c})"
            )

        # Optional detailed breakdown of runner-up decoy cand#1
        if show_runner_up and len(cands) >= 2 and cands[1].get("U"):
            c1 = cands[1]
            M1 = _to_dec(c1["M_float"])
            U1 = [[_to_dec(v) for v in row] for row in c1["U"]]
            s1 = _analyze_matrix_structure(U1, M1, m, n)
            lines.append(
                f"  Runner-up cand#1 (lam={float(c1['lambda_float']):.12f}, "
                f"Delta={float(c1['lambda_float']) - q:.10f}, "
                f"p_k={s1['pure_counts']}, d_k={s1['deficits']}):"
            )
            lines.extend(_format_mixed_lines(s1, indent="    "))

    lines.append("")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description="Inspect Generalized Prince Rupert rupert_MMM_NNN directories."
    )
    parser.add_argument(
        "dirs",
        nargs="+",
        help="One or more rupert_MMM_NNN directories (or a parent dir containing rupert_*_*).",
    )
    parser.add_argument(
        "--top-clusters", type=int, default=5,
        help="Number of top find_opt clusters to display per case (default: 5).",
    )
    parser.add_argument(
        "--show-runner-up", action="store_true",
        help="Also print the full mixed-row decomposition of cand#1 (runner-up decoy).",
    )
    parser.add_argument(
        "--out", default=None,
        help="Optional output text file path (also prints to stdout).",
    )
    args = parser.parse_args()

    # Expand any parent directories passed directly
    targets = []
    for raw in args.dirs:
        p = Path(raw)
        if p.is_dir() and p.name.startswith("rupert_"):
            targets.append(p)
        elif p.is_dir():
            targets.extend(sorted(d for d in p.glob("rupert_*_*") if d.is_dir()))
        else:
            print(f"[warn] Path not found: {raw}", file=sys.stderr)

    if not targets:
        print("[error] No rupert_MMM_NNN directories found.", file=sys.stderr)
        sys.exit(1)

    # Sort by (m, n)
    def _sort_key(d):
        pts = d.name.split("_")
        try:
            return (int(pts[1]), int(pts[2]))
        except Exception:
            return (999, 999)

    targets = sorted(set(targets), key=_sort_key)
    out_chunks = [
        inspect_one_dir(d, top_clusters=args.top_clusters, show_runner_up=args.show_runner_up)
        for d in targets
    ]
    full_text = "\n".join(out_chunks)
    sys.stdout.write(full_text)
    if args.out:
        Path(args.out).write_text(full_text, encoding="utf-8")
        print(f"[inspect_rupert] Wrote {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()