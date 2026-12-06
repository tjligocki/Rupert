#!/usr/bin/env python3
"""
verify_certs.py — Standalone, zero-internal-import auditor for Generalized
Prince Rupert global optimality certificates (global_MMM_NNN.json).

Independently verifies:
  1. Schema invariants, zero-assumption flags, and manifest SHA-256 integrity.
  2. Exact SymPy primitivity, positive leading coefficient, and Q-irreducibility
     of P_lambda(k) and P_M(M), plus exact algebraic consistency P_M | M^(2d) P_lam(1/M^2).
  3. Exact Fraction root bracketing and non-vanishing derivative on [lam_lo, lam_hi].
  4. Independent 140-dps mpmath recomputation of Stiefel, row-l1, minpoly, and
     Theorem 1 KKT residuals directly from serialized witness strings.
  5. Complete stratum coverage and strict exact Fraction separation across
     Stages A, B, and C (or symbolic select_global reports).
"""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import sys

import mpmath as mp
import sympy as sp


# ---------------------------------------------------------------------------
# Exact Fraction interval arithmetic
# ---------------------------------------------------------------------------

def frac_iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def frac_iv_mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def frac_eval_poly_point(coeffs_asc, x):
    acc = Fraction(0)
    for c in reversed(coeffs_asc):
        acc = acc * x + Fraction(c)
    return acc


def frac_eval_poly_iv(coeffs_asc, x_iv):
    acc = (Fraction(0), Fraction(0))
    for c in reversed(coeffs_asc):
        cf = Fraction(c)
        acc = frac_iv_add(frac_iv_mul(acc, x_iv), (cf, cf))
    return acc


# ---------------------------------------------------------------------------
# Polynomial & manifest helpers
# ---------------------------------------------------------------------------

def check_irreducible_poly(coeffs_asc, var_name, expected_deg=None):
    assert isinstance(coeffs_asc, list) and len(coeffs_asc) >= 2, f"Malformed coeffs_asc for {var_name}"
    for c in coeffs_asc:
        assert isinstance(c, str) and re.fullmatch(r"-?[0-9]+", c), f"Non-integer-string coeff {c!r} in {var_name}"
    c_int = [int(c) for c in coeffs_asc]
    assert c_int[-1] > 0, f"Leading coefficient of {var_name} must be positive: {c_int[-1]}"
    if expected_deg is not None:
        assert len(c_int) == expected_deg + 1, f"Degree mismatch in {var_name}: {len(c_int)-1} vs {expected_deg}"

    sym = sp.Symbol(var_name)
    poly = sp.Poly.from_list(list(reversed(c_int)), sym, domain="ZZ")
    content, _prim = poly.primitive()
    assert content == 1, f"Polynomial {var_name} is not primitive (content={content})"
    assert poly.is_irreducible, f"Polynomial {var_name} is reducible over Q: {poly.as_expr()}"
    return c_int, poly


def check_poly_M_divides_transformed(c_k_int, poly_M):
    M_sym = sp.Symbol("M")
    d = len(c_k_int) - 1
    Q = sp.Poly(sum(sp.Integer(c) * M_sym ** (2 * (d - i)) for i, c in enumerate(c_k_int)), M_sym, domain="ZZ")
    _q, rem = sp.div(Q, poly_M, domain="QQ")
    assert rem.is_zero, f"P_M(M) does not divide M^(2d) P_lambda(1/M^2)! remainder={rem}"


def resolve_manifest_path(cert_path, recorded_path, m, n):
    candidates = []
    if recorded_path:
        rp = Path(recorded_path)
        candidates.append(rp)
        if not rp.is_absolute():
            candidates.append(cert_path.parent / rp.name)
    candidates.append(cert_path.parent / f"strata_{m:03d}_{n:03d}.json")
    for cand in candidates:
        if cand.is_file():
            return cand
    return None


# ---------------------------------------------------------------------------
# Engine-specific auditors
# ---------------------------------------------------------------------------

def verify_path_a_cert(cert_path, data):
    m, n = int(data["m"]), int(data["n"])
    assert data.get("schema_version") == "1.0", "Unexpected schema_version"
    assert data.get("status") == "EXACT_GLOBAL_PROVEN", f"Status is {data.get('status')}, not EXACT_GLOBAL_PROVEN"
    assert data.get("assumptions") == {"symmetry_reduced": False, "imposed_equalities": []}, (
        f"Non-zero assumptions: {data.get('assumptions')}"
    )
    assert data.get("global_proof_blockers") == [], f"Non-empty blockers: {data.get('global_proof_blockers')}"

    # 1. Manifest integrity
    man_info = data["manifest"]
    man_path = resolve_manifest_path(cert_path, man_info.get("path"), m, n)
    assert man_path is not None, f"Could not locate manifest {man_info.get('path')} for {cert_path}"
    man_bytes = man_path.read_bytes()
    actual_sha = hashlib.sha256(man_bytes).hexdigest()
    assert actual_sha == man_info["sha256"], f"Manifest SHA-256 mismatch: {actual_sha} != {man_info['sha256']}"
    manifest = json.loads(man_bytes.decode("utf-8"))
    strata = manifest["strata"]
    assert int(manifest["m"]) == m and int(manifest["n"]) == n
    assert len(strata) == int(man_info["total_strata"]), "Manifest strata count mismatch"
    assert all(len(s["inactive_rows"]) == 0 for s in strata), "Manifest contains inactive rows!"
    by_id = {int(s["stratum_id"]): s for s in strata}

    # 2. Exact minimal polynomials P_lambda(k) and P_M(M)
    mp_win = data["winning_minimal_polynomial"]
    opt = data["global_optimum"]
    c_k_int, poly_k = check_irreducible_poly(mp_win["coeffs_asc"], "k", expected_deg=int(mp_win["degree"]))
    assert opt["poly_lambda"]["coeffs_asc"] == mp_win["coeffs_asc"], "poly_lambda mismatch between sections"

    c_M_int, poly_M = check_irreducible_poly(
        opt["poly_M"]["coeffs_asc"], "M", expected_deg=int(opt["poly_M"]["degree"])
    )
    check_poly_M_divides_transformed(c_k_int, poly_M)

    # Exact Fraction root isolation + derivative non-vanishing recomputation
    win_lo = Fraction(mp_win["isolating_interval_fraction"][0])
    win_hi = Fraction(mp_win["isolating_interval_fraction"][1])
    assert win_lo <= win_hi, "Invalid isolating interval"
    v_lo = frac_eval_poly_point(c_k_int, win_lo)
    v_hi = frac_eval_poly_point(c_k_int, win_hi)
    assert v_lo * v_hi <= 0, "Minimal polynomial does not change sign / vanish on isolating interval"

    d_coeffs = [i * c_k_int[i] for i in range(1, len(c_k_int))]
    df_iv = frac_eval_poly_iv(d_coeffs, (win_lo, win_hi))
    assert (df_iv[0] > 0) or (df_iv[1] < 0), f"P_lambda'(k) interval contains 0: {df_iv}"
    assert mp_win["derivative_nonzero_on_interval"] is True

    # 3. Independent 140-dps witness recomputation (U*, Gamma*, mu*, Theorem 1 KKT)
    w = data["witness_100digits"]
    assert w["regime"] == "RIGID_VERTEX"
    for rk, rv in w["residuals"].items():
        assert isinstance(rv, str) and abs(mp.mpf(rv)) < mp.mpf("1e-100"), f"Recorded residual {rk}={rv}"

    win_sid = int(data["winning_stratum_id"])
    assert win_sid in by_id, f"Winning stratum_id {win_sid} missing from manifest"
    win_sig = by_id[win_sid]["sign_matrix"]

    with mp.workdps(140):
        lam_p = mp.mpf(w["lambda_str"])
        M_p = mp.mpf(w["M_str"])
        U_p = mp.matrix([[mp.mpf(x) for x in row] for row in w["U_str"]])
        G_p = mp.matrix([[mp.mpf(x) for x in row] for row in w["Gamma_str"]])
        mu_p = [mp.mpf(x) for x in w["mu_str"]]

        assert U_p.rows == n and U_p.cols == m
        assert G_p.rows == m and G_p.cols == m
        assert len(mu_p) == n

        # Verify lambda* inside isolating interval (allowing 10^-95 serialization tolerance)
        lo_mp = mp.mpf(win_lo.numerator) / mp.mpf(win_lo.denominator)
        hi_mp = mp.mpf(win_hi.numerator) / mp.mpf(win_hi.denominator)
        assert lo_mp - mp.mpf("1e-95") <= lam_p <= hi_mp + mp.mpf("1e-95"), "Witness lambda outside isolating box"

        stiefel_err = max(abs((U_p.T * U_p)[r, c] - (1 if r == c else 0)) for r in range(m) for c in range(m))
        row_l1_err = max(abs(sum(abs(U_p[i, j]) for j in range(m)) - M_p) for i in range(n))
        lam_M_err = abs(lam_p * M_p ** 2 - 1)

        pk_val = mp.mpf(0)
        for c in reversed(c_k_int):
            pk_val = pk_val * lam_p + mp.mpf(c)
        pM_val = mp.mpf(0)
        for c in reversed(c_M_int):
            pM_val = pM_val * M_p + mp.mpf(c)

        sym_err = max(abs(G_p[r, c] - G_p[c, r]) for r in range(m) for c in range(m))
        tr_err = abs(sum(G_p[r, r] for r in range(m)) - 1)
        frob_norm = mp.sqrt(sum(G_p[r, c] ** 2 for r in range(m) for c in range(m)))
        mu_sum_err = abs(sum(mu_p) - 1)

        kkt_stat_err = mp.mpf(0)
        kkt_dual_viol = mp.mpf(0)
        sign_zero_err = mp.mpf(0)
        for i, row_tau in enumerate(win_sig):
            u_col = mp.matrix([U_p[i, j] for j in range(m)])
            mgu = M_p * (G_p * u_col)
            if mu_p[i] < -mp.mpf("1e-95"):
                kkt_dual_viol = max(kkt_dual_viol, -mu_p[i])
            for j in range(m):
                tj = int(row_tau[j])
                if tj == 0:
                    sign_zero_err = max(sign_zero_err, abs(U_p[i, j]))
                    viol = abs(mgu[j]) - mu_p[i]
                    if viol > 0:
                        kkt_dual_viol = max(kkt_dual_viol, viol)
                else:
                    assert tj * U_p[i, j] > 0, f"Witness sign mismatch at ({i},{j})"
                    kkt_stat_err = max(kkt_stat_err, abs(tj * mgu[j] - mu_p[i]))

        tol = mp.mpf("1e-95")
        recomp = {
            "stiefel": stiefel_err,
            "row_l1": row_l1_err,
            "lam_M": lam_M_err,
            "poly_k": abs(pk_val),
            "poly_M": abs(pM_val),
            "gamma_sym": sym_err,
            "gamma_tr": tr_err,
            "mu_sum": mu_sum_err,
            "kkt_stat": kkt_stat_err,
            "kkt_dual": kkt_dual_viol,
            "zero_pat": sign_zero_err,
        }
        for name, val in recomp.items():
            assert val < tol, f"Recomputed {name} residual too large: {mp.nstr(val, 6)}"
        assert frob_norm <= mp.mpf(m) + tol, f"||Gamma||_F = {frob_norm} exceeds {m}"
        max_recomp = max(recomp.values())

    # 4. Stage A, B, C exact coverage & strict Fraction separation
    st_a = data["stage_a_vertices"]
    st_b = data["stage_b_path_a"]
    st_c = data["stage_c_survivors"]
    assert st_a["strict_separation_verified"] is True

    # Verify exact float64 <-> hex <-> Fraction lam_cut linkage
    lam_cut_f = float(st_b["lam_cut_float64"])
    assert float.fromhex(st_b["lam_cut_hex"]) == lam_cut_f, "lam_cut_hex mismatch"
    lam_cut_frac = Fraction(st_b["lam_cut_fraction"])
    assert Fraction.from_float(lam_cut_f) == lam_cut_frac, "lam_cut_fraction != float64 exact value"
    assert lam_cut_frac <= win_lo, "Stage B lam_cut exceeds exact winning lower bound!"

    for v in st_a["non_winning_interior_solutions"]:
        assert Fraction(v["lam_hi"]) < win_lo, f"Stage A overlap on sid={v['sid']}"

    # Verify exact Trace Identity closure when 3 | n
    if st_b.get("exact_trace_closure", False):
        assert n % 3 == 0 and win_lo == Fraction(n // 3, 1) == win_hi
        for s_obj in strata:
            if int(s_obj["stratum_id"]) != win_sid:
                assert any(sum(1 for x in r if x != 0) >= 2 for r in s_obj["sign_matrix"]), (
                    f"Pure non-winning stratum sid={s_obj['stratum_id']}!"
                )

    # Stage A rigid vs routed count + Stage B + Stage C exact partition check
    routed_sids = {int(r["sid"]) for r in st_a["records"] if r["status"] == "ROUTED_TO_STAGE_B_POS_DIM"}
    rigid_sids = {int(r["sid"]) for r in st_a["records"] if r["status"] != "ROUTED_TO_STAGE_B_POS_DIM"}
    assert win_sid in rigid_sids, "Winning stratum not in Stage A rigid vertices"
    assert len(rigid_sids) + int(st_b["total_non_vertex_strata"]) == len(strata), "Stratum partition mismatch (A+B)"
    assert int(st_b["proven_excluded"]) + len(st_b["survivors_sent_to_stage_c"]) == int(st_b["total_non_vertex_strata"])

    c_sids = [int(x["sid"]) for x in st_c]
    assert sorted(c_sids) == sorted(int(x) for x in st_b["survivors_sent_to_stage_c"]), "Stage B->C survivor list mismatch"

    for surv in st_c:
        assert surv["degenerate_path_a"]["status"] == "PROVEN_EXCLUDED", f"Stage C deg failed on sid={surv['sid']}"
        gm = surv["generic_msolve"]
        assert gm["status"] == "OK" and gm["dim"] in (-1, 0), f"Stage C generic failed on sid={surv['sid']}"
        for bx in gm["box_verdicts"]:
            assert bx["verdict"] in ("EXCLUDED_NON_INTERIOR", "EXCLUDED_SUBOPTIMAL", "EXCLUDED_DUAL_INFEASIBLE"), (
                f"Unexcluded Stage C box on sid={surv['sid']}: {bx}"
            )
            if bx["verdict"] == "EXCLUDED_SUBOPTIMAL" and "lam_hi" in bx:
                assert Fraction(bx["lam_hi"]) < win_lo, f"Stage C box >= winner on sid={surv['sid']}"

    return {
        "m": m,
        "n": n,
        "engine": data.get("engine", "path_a_v51"),
        "strata": len(strata),
        "win_sid": win_sid,
        "deg_k": int(mp_win["degree"]),
        "poly_k": opt["poly_lambda"]["expr_sympy"],
        "max_recomp": mp.nstr(max_recomp, 4),
        "stage_c": len(st_c),
        "routed": len(routed_sids),
    }


def verify_symbolic_cert(cert_path, data):
    m, n = int(data["m"]), int(data["n"])
    assert data.get("status") == "EXACT_GLOBAL_PROVEN", f"Status is {data.get('status')}"
    assert data.get("global_proof_blockers", []) == [], f"Blockers: {data.get('global_proof_blockers')}"

    cov = data["coverage"]
    assert cov["loaded_unique_strata"] == cov["manifest_total_strata"], "Incomplete stratum coverage"
    assert data["candidate_summary"]["inconclusive_or_error"] == 0, "Inconclusive candidates present"

    opt = data["global_optimum"]
    c_k_int, _pk = check_irreducible_poly(opt["poly_lambda"]["coeffs_asc"], "k", expected_deg=int(opt["poly_lambda"]["degree"]))
    c_M_int, poly_M = check_irreducible_poly(opt["poly_M"]["coeffs_asc"], "M", expected_deg=int(opt["poly_M"]["degree"]))
    check_poly_M_divides_transformed(c_k_int, poly_M)

    with mp.workdps(100):
        lam_p = mp.mpf(opt["lambda_exact_str"])
        M_p = mp.mpf(opt["M_exact_str"])
        # Serialized symbolic strings carry ~50 digits (or exact terminating decimals)
        tol = mp.mpf("1e-40")
        pk_val = sum(mp.mpf(c) * (lam_p ** i) for i, c in enumerate(c_k_int))
        pM_val = sum(mp.mpf(c) * (M_p ** i) for i, c in enumerate(c_M_int))
        assert abs(pk_val) < tol, f"P_lambda(lam) = {pk_val}"
        assert abs(pM_val) < tol, f"P_M(M) = {pM_val}"
        assert abs(lam_p * M_p ** 2 - 1) < tol

        max_res = max(abs(pk_val), abs(pM_val))
        for sol in opt["solutions"]:
            U_p = mp.matrix([[mp.mpf(x) for x in row] for row in sol["U_exact_str"]])
            st_err = max(abs((U_p.T * U_p)[r, c] - (1 if r == c else 0)) for r in range(m) for c in range(m))
            l1_err = max(abs(sum(abs(U_p[i, j]) for j in range(m)) - M_p) for i in range(n))
            assert st_err < tol and l1_err < tol, f"Witness residual too large: stiefel={st_err}, l1={l1_err}"
            max_res = max(max_res, st_err, l1_err)

    return {
        "m": m,
        "n": n,
        "engine": data.get("engine", "symbolic"),
        "strata": int(cov["manifest_total_strata"]),
        "win_sid": int(opt["solutions"][0]["stratum_id"]),
        "deg_k": int(opt["poly_lambda"]["degree"]),
        "poly_k": opt["poly_lambda"]["expr_sympy"],
        "max_recomp": mp.nstr(max_res, 4),
        "stage_c": 0,
        "routed": 0,
    }


def main():
    parser = argparse.ArgumentParser(description="Independent verifier for global_MMM_NNN.json proof certificates.")
    parser.add_argument("certs", nargs="+", help="One or more global_MMM_NNN.json paths (or directories to scan).")
    args = parser.parse_args()

    files = []
    for arg in args.certs:
        p = Path(arg)
        if p.is_dir():
            files.extend(sorted(p.rglob("global_*.json")))
        else:
            files.append(p)

    if not files:
        print("No global_*.json certificates found.", file=sys.stderr)
        sys.exit(1)

    failures = 0
    print(f"Auditing {len(files)} certificate(s)...\n")
    print(f"{'(m,n)':>7s} | {'Engine':10s} | {'Strata':>6s} | {'Win':>3s} | {'C':>2s} | {'Max Recomp Res':>14s} | {'P_lambda(k)'}")
    print("-" * 92)

    for fp in files:
        try:
            data = json.loads(fp.read_text(encoding="utf-8"))
            if data.get("engine") == "path_a_v51":
                info = verify_path_a_cert(fp, data)
            else:
                info = verify_symbolic_cert(fp, data)
            tag = f"({info['m']},{info['n']})"
            print(
                f"{tag:>7s} | {info['engine']:10s} | {info['strata']:6d} | {info['win_sid']:3d} | "
                f"{info['stage_c']:2d} | {info['max_recomp']:>14s} | {info['poly_k']}  [PASS]"
            )
        except Exception as exc:
            failures += 1
            print(f"FAIL: {fp} -> {type(exc).__name__}: {exc}", file=sys.stderr)

    print("-" * 92)
    if failures:
        print(f"AUDIT FAILED: {failures}/{len(files)} certificate(s) failed verification.", file=sys.stderr)
        sys.exit(1)
    print(f"ALL {len(files)} CERTIFICATE(S) INDEPENDENTLY VERIFIED: PASS")


if __name__ == "__main__":
    main()