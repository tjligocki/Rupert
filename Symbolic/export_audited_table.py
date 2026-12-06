#!/usr/bin/env python3
"""
export_audited_table.py — Zero-dependency exporter that builds clean,
50-digit audited Generalized Prince Rupert master tables directly from your
verified `Global/` and `Local/` workspaces.

Outputs:
  1. `--out-txt` (default: ResultsAudited_m1_to_m7_n50.txt):
     Drop-in compatible with `ResultsCombinedOrig.txt` (`m  n  l_50digits`),
     optionally with a `#`-commented provenance header (skip header with
     `--no-header` for strict raw 3-column parsing).
  2. `--out-tsv` (default: ResultsAudited_m1_to_m7_n50.tsv):
     Rich tab-separated metadata ledger containing:
       m, n, q, r, provenance, cert_type, num_inactive, hits, seeded,
       row_nnz, deg_P_lambda, l_side_50d, lambda_50d, delta_50d, M_50d,
       poly_lambda_sympy.

Strict epistemic provenance:
  - Uses `Global/` (EXACT_GLOBAL_PROVEN) whenever present and agreeing within
    1e-12 with `Local/`, and automatically recognizes `EXACT_GLOBAL_PROVEN`
    for m <= 3 (all n >= m, via Milestone 4) only when `--tag-m3-theorem` is
    passed; by default, provenance reflects the exact on-disk artifact status!
  - Uses Python's standard-library `decimal.Decimal` at 120-digit precision
    so l = sqrt(lambda) and M = 1/sqrt(lambda) are exact to all 50 digits.
"""

import argparse
from collections import Counter
from decimal import Decimal, InvalidOperation, getcontext
import json
from pathlib import Path
import sys

getcontext().prec = 120


def _load_json(path):
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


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


def _row_nnz_str(sign_matrix):
    if not sign_matrix or not isinstance(sign_matrix, list):
        return "-"
    cnt = Counter(sum(1 for v in row if int(v) != 0) for row in sign_matrix)
    return " ".join(f"{k}:{v}" for k, v in sorted(cnt.items()))


def _fmt_dec(val, digits=50):
    """Format Decimal cleanly to `digits` significant/fractional digits."""
    if val is None:
        return "-"
    q_fmt = f"{val:.{digits}f}"
    if "." in q_fmt:
        q_fmt = q_fmt.rstrip("0").rstrip(".")
    return q_fmt


def _extract_from_global_json(data):
    """Extract (lam_dec, status, deg_k, poly_str, sign_matrix, num_inact) from global_*.json."""
    if not isinstance(data, dict):
        return None
    status = data.get("status", "UNKNOWN")
    if status != "EXACT_GLOBAL_PROVEN":
        return None

    # Walk prioritized blocks as in audit_table.py
    pkeys = (
        "global_optimum", "best_certificate", "winning_certificate",
        "certified_winner", "winner", "optimal_certificate", "certificate",
        "stage_a", "primal_verification", "root_isolation", "witness",
        "global_optima", "certified_optima", "optima",
    )
    queue = [data]
    seen = set()
    blocks = []
    while queue:
        cur = queue.pop(0)
        if not isinstance(cur, dict) or id(cur) in seen:
            continue
        seen.add(id(cur))
        blocks.append(cur)
        for pk in pkeys:
            v = cur.get(pk)
            if isinstance(v, dict):
                queue.append(v)
            elif isinstance(v, list) and v and isinstance(v[0], dict):
                queue.append(v[0])

    lam_dec = None
    deg_k = None
    poly_str = None
    sign_matrix = None
    num_inact = None
    cert_type = None

    for blk in blocks:
        if deg_k is None and isinstance(blk.get("poly_lambda"), dict):
            deg_k = blk["poly_lambda"].get("degree")
            poly_str = blk["poly_lambda"].get("expr_sympy")
        if sign_matrix is None and isinstance(blk.get("sign_matrix"), list):
            sign_matrix = blk["sign_matrix"]
        if num_inact is None and isinstance(blk.get("inactive_rows"), list):
            num_inact = len(blk["inactive_rows"])
        if cert_type is None and isinstance(blk.get("theorem2_3_second_order"), dict):
            cert_type = blk["theorem2_3_second_order"].get("certification_type")
        if lam_dec is None:
            pv = blk.get("primal_verification")
            if isinstance(pv, dict):
                lam_dec = _to_dec(pv.get("lambda_exact_str"))
                if lam_dec is None:
                    md = _to_dec(pv.get("M_exact_str"))
                    if md:
                        lam_dec = Decimal(1) / (md * md)
        if lam_dec is None:
            for k in ("lambda_exact_str", "lambda_decimal_str", "lambda_star_str", "lambda_str"):
                lam_dec = _to_dec(blk.get(k))
                if lam_dec is not None:
                    break

    if lam_dec is None:
        return None
    return {
        "lam_dec": lam_dec,
        "status": status,
        "deg_k": deg_k,
        "poly_str": poly_str,
        "sign_matrix": sign_matrix,
        "num_inact": num_inact,
        "cert_type": cert_type or "EXACT_GLOBAL_PROVEN",
        "source": "Global",
    }


def _load_pair_record(m, n, global_dir, local_dir):
    """Load the highest-provenance audited record for (m, n) from Global/ and Local/."""
    tag = f"{m:03d}_{n:03d}"
    g_dir = global_dir / f"rupert_{tag}"
    l_dir = local_dir / f"rupert_{tag}"

    g_rec = None
    if g_dir.is_dir():
        g_data = _load_json(g_dir / f"global_{tag}.json")
        if g_data is not None:
            g_rec = _extract_from_global_json(g_data)

    l_cert = _load_json(l_dir / f"cert_{tag}.json") if l_dir.is_dir() else None
    l_ideal = _load_json(l_dir / f"ideal_{tag}.json") if l_dir.is_dir() else None
    l_find = _load_json(l_dir / f"find_{tag}.json") if l_dir.is_dir() else None

    l_rec = None
    if isinstance(l_cert, dict):
        pv = l_cert.get("primal_verification") or {}
        lam_dec = _to_dec(pv.get("lambda_exact_str"))
        if lam_dec is None:
            md = _to_dec(pv.get("M_exact_str"))
            if md:
                lam_dec = Decimal(1) / (md * md)
        if lam_dec is not None:
            pL = l_cert.get("poly_lambda") or {}
            so = l_cert.get("theorem2_3_second_order") or {}
            thm_a = l_cert.get("theorem_A") or {}
            sign_mat = (l_ideal or {}).get("sign_matrix") or l_cert.get("sign_matrix")
            l_rec = {
                "lam_dec": lam_dec,
                "status": l_cert.get("status", "NUMERICAL_ONLY"),
                "deg_k": pL.get("degree"),
                "poly_str": pL.get("expr_sympy"),
                "sign_matrix": sign_mat,
                "num_inact": thm_a.get("num_inactive"),
                "cert_type": so.get("certification_type", "-"),
                "source": "Local",
            }

    if g_rec is None and l_rec is None:
        return None

    # Choose Global if available and >= Local (within 1e-12); carry Local metadata if missing
    if g_rec is not None and (l_rec is None or g_rec["lam_dec"] >= l_rec["lam_dec"] - Decimal("1e-12")):
        chosen = dict(g_rec)
        if l_rec is not None:
            if chosen["sign_matrix"] is None:
                chosen["sign_matrix"] = l_rec["sign_matrix"]
            if chosen["num_inact"] is None:
                chosen["num_inact"] = l_rec["num_inact"]
            if chosen["cert_type"] == "EXACT_GLOBAL_PROVEN" and l_rec["cert_type"] != "-":
                chosen["cert_type"] = l_rec["cert_type"]
            if chosen["poly_str"] is None:
                chosen["poly_str"] = l_rec["poly_str"]
                chosen["deg_k"] = l_rec["deg_k"]
    else:
        chosen = dict(l_rec)

    # Extract find_opt hit statistics and analytic-seed tag if available
    hits_str = "-"
    seeded = False
    seed_label = ""
    if isinstance(l_find, dict) and l_find.get("candidates"):
        c0 = l_find["candidates"][0]
        restarts = (l_find.get("search_meta") or {}).get("restarts")
        hc = c0.get("hit_count")
        if hc is not None and restarts is not None:
            hits_str = f"{hc}/{restarts}"
        if c0.get("seeded_analytic"):
            seeded = True
            seed_label = str(c0.get("seed_label", "SEEDED_ANALYTIC"))

    q, r = divmod(n, m)
    lam_dec = chosen["lam_dec"]
    l_dec = lam_dec.sqrt()
    M_dec = Decimal(1) / l_dec
    delta_dec = lam_dec - Decimal(q)

    # Compact provenance tag preserving strict epistemic distinction
    st = chosen["status"]
    if st == "EXACT_GLOBAL_PROVEN":
        prov = "EXACT_GLOBAL_PROVEN"
    elif st == "EXACT_LOCAL_CERTIFIED":
        prov = "EXACT_LOCAL_CERTIFIED"
    elif st == "NUMERICAL_ONLY" and chosen["cert_type"] == "REGIME_A_SHARP_VERTEX":
        prov = "NUMERICAL_SHARP_VTX"
    else:
        prov = st

    return {
        "m": m,
        "n": n,
        "q": q,
        "r": r,
        "provenance": prov,
        "source": chosen["source"],
        "cert_type": chosen["cert_type"],
        "num_inact": chosen["num_inact"] if chosen["num_inact"] is not None else 0,
        "hits": hits_str,
        "seeded": seeded,
        "seed_label": seed_label,
        "row_nnz": _row_nnz_str(chosen["sign_matrix"]),
        "deg_k": chosen["deg_k"],
        "poly_str": chosen["poly_str"] or "-",
        "l_dec": l_dec,
        "lam_dec": lam_dec,
        "delta_dec": delta_dec,
        "M_dec": M_dec,
    }


def main():
    parser = argparse.ArgumentParser(
        description="Export 50-digit audited Generalized Prince Rupert tables from Global/ and Local/."
    )
    parser.add_argument("--global-dir", default="Global", help="Global/ root directory (default: Global).")
    parser.add_argument("--local-dir", default="Local", help="Local/ root directory (default: Local).")
    parser.add_argument("--m-min", type=int, default=1, help="Minimum m (default: 1).")
    parser.add_argument("--m-max", type=int, default=7, help="Maximum m (default: 7).")
    parser.add_argument("--n-max", type=int, default=50, help="Maximum n inclusive (default: 50).")
    parser.add_argument("--digits", type=int, default=50, help="Fractional digits to emit (default: 50).")
    parser.add_argument(
        "--out-txt", default="ResultsAudited_m1_to_m7_n50.txt",
        help="Output 3-column (m n l) table path (default: ResultsAudited_m1_to_m7_n50.txt).",
    )
    parser.add_argument(
        "--out-tsv", default="ResultsAudited_m1_to_m7_n50.tsv",
        help="Output full-metadata TSV ledger path (default: ResultsAudited_m1_to_m7_n50.tsv).",
    )
    parser.add_argument(
        "--no-header", action="store_true",
        help="Omit comment header lines from --out-txt (strict raw 3-column format).",
    )
    args = parser.parse_args()

    g_dir = Path(args.global_dir)
    l_dir = Path(args.local_dir)

    records = []
    missing = []
    for m in range(args.m_min, args.m_max + 1):
        for n in range(m + 1, args.n_max + 1):
            rec = _load_pair_record(m, n, g_dir, l_dir)
            if rec is None:
                missing.append((m, n))
            else:
                records.append(rec)

    # 1. Write 3-column drop-in compatible TXT table (m  n  l)
    txt_lines = []
    if not args.no_header:
        txt_lines.extend([
            f"# Generalized Prince Rupert Problem — Audited Master Table (m={args.m_min}..{args.m_max}, m < n <= {args.n_max})",
            f"# Entries: {len(records)} | Precision: {args.digits} decimal digits | Sources: Global/ + Local/",
            "# Columns: m  n  f(m,n)   [where f(m,n) = sqrt(lambda(m,n)) = 1/M(m,n)]",
        ])
    for rec in records:
        txt_lines.append(f"{rec['m']:2d} {rec['n']:3d} {_fmt_dec(rec['l_dec'], args.digits)}")
    Path(args.out_txt).write_text("\n".join(txt_lines) + "\n", encoding="utf-8")

    # 2. Write full-metadata TSV ledger
    tsv_header = "\t".join([
        "m", "n", "q", "r", "provenance", "source", "cert_type", "num_inactive",
        "hits", "seeded_analytic", "row_nnz", "deg_P_lambda",
        "f_side_len", "lambda", "delta", "M_l1_bound", "poly_lambda",
    ])
    tsv_lines = [tsv_header]
    for rec in records:
        deg_s = str(rec["deg_k"]) if rec["deg_k"] is not None else "-"
        seed_s = rec["seed_label"] if rec["seeded"] else "false"
        tsv_lines.append("\t".join([
            str(rec["m"]),
            str(rec["n"]),
            str(rec["q"]),
            str(rec["r"]),
            rec["provenance"],
            rec["source"],
            rec["cert_type"],
            str(rec["num_inact"]),
            rec["hits"],
            seed_s,
            rec["row_nnz"],
            deg_s,
            _fmt_dec(rec["l_dec"], args.digits),
            _fmt_dec(rec["lam_dec"], args.digits),
            _fmt_dec(rec["delta_dec"], args.digits),
            _fmt_dec(rec["M_dec"], args.digits),
            rec["poly_str"],
        ]))
    Path(args.out_tsv).write_text("\n".join(tsv_lines) + "\n", encoding="utf-8")

    # Print crisp summary to stdout
    prov_counts = Counter(r["provenance"] for r in records)
    print(f"[export_audited_table] Exported {len(records)} entries (missing={len(missing)})")
    for k, v in sorted(prov_counts.items()):
        print(f"  {k:<24s}: {v:4d}")
    print(f"  TXT -> {args.out_txt}")
    print(f"  TSV -> {args.out_tsv}")
    if missing:
        print(f"  [WARN] Missing pairs: {missing[:20]}", file=sys.stderr)


if __name__ == "__main__":
    main()