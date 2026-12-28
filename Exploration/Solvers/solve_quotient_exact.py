#!/usr/bin/env python3
"""Reusable Z/2Z-quotient (y=x/M, D=Delta) + D*(D+q) isotropic-cone saturation solver for open pairs."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent, _Path(__file__).resolve().parent):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import json
import math
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp
import sweep_exact_m9_to_m13 as sw

sys.set_int_max_str_digits(0)
mp.mp.dps = 320
LOCAL = Path("Local")


def build_delta_quotient_ideal(m, n, cd, id_d):
    q = n // m
    ov, oe, rv, rp, rmp, M_mp, lam_mp = sw.sym_reduce_from_local(m, n, cd, id_d)
    x_vars = [v for v in rv if v != "M"]
    sym_orig = {v: sp.Symbol(v) for v in rv}
    M_s = sym_orig["M"]
    y_vars = [f"y{i}" for i in range(len(x_vars))]
    y_syms = [sp.Symbol(v) for v in y_vars]
    D_s = sp.Symbol("D")
    x_to_y = {sym_orig[xv]: ys for xv, ys in zip(x_vars, y_syms)}
    val_y = {yv: rmp[xv] / M_mp for yv, xv in zip(y_vars, x_vars)}
    val_y["D"] = lam_mp - q

    all_orig_syms = [sym_orig[v] for v in rv]
    q_polys = []
    for p_str in rp:
        expr = sp.expand(sp.sympify(p_str, locals=sym_orig))
        poly = sp.Poly(expr, *all_orig_syms, domain="ZZ")
        degs = {sum(mon) for mon, _ in poly.terms()}
        if degs == {1}:
            new_e = sp.expand(expr.subs(x_to_y).subs(M_s, 1))
        elif degs.issubset({0, 2}):
            new_e = sp.Integer(0)
            for mon, coeff in poly.terms():
                tot = sum(mon)
                term = sp.Integer(coeff)
                for idx, exp in enumerate(mon[:-1]):
                    if exp:
                        term *= y_syms[idx] ** exp
                if tot == 0:
                    term *= (D_s + q)
                new_e += term
            new_e = sp.expand(new_e)
        else:
            raise ValueError(f"Non-homogeneous equation degs={degs} on ({m},{n})")
        if new_e != 0:
            q_polys.append(new_e)

    # Eliminate any y_i appearing linearly with constant coefficient (keep D intact)
    active_y = list(y_syms)
    while True:
        best = None
        for expr in q_polys:
            if D_s in expr.free_symbols:
                continue
            for ys in active_y:
                if ys not in expr.free_symbols:
                    continue
                if sp.degree(expr, ys) == 1:
                    coeff_y = sp.expand(expr.coeff(ys, 1))
                    if coeff_y.is_Number and coeff_y != 0:
                        rem = sp.expand(expr - coeff_y * ys)
                        score = (abs(int(coeff_y)), len(sp.Add.make_args(rem)))
                        if best is None or score < best[0]:
                            best = (score, ys, sp.Rational(-1, int(coeff_y)) * rem)
        if best is None:
            break
        _, ys_drop, repl = best
        active_y.remove(ys_drop)
        new_polys = []
        for expr in q_polys:
            sub_e = sp.cancel(expr.subs(ys_drop, repl))
            num_e, _ = sp.fraction(sub_e)
            num_e = sp.expand(num_e)
            if num_e != 0:
                new_polys.append(num_e)
        q_polys = new_polys

    # Sort y variables by ascending occurrence count (helps grevlex elimination)
    occ = Counter()
    for expr in q_polys:
        for s in expr.free_symbols:
            occ[s] += 1
    active_y.sort(key=lambda s: (occ[s], str(s)))

    final_syms = active_y + [D_s]
    final_vars = [str(s) for s in final_syms]
    seen, out_polys = set(), []
    for expr in q_polys:
        p_zz = sp.Poly(expr, *final_syms, domain="ZZ").primitive()[1]
        if p_zz.LC() < 0:
            p_zz = -p_zz
        k = tuple(p_zz.terms())
        if k not in seen:
            seen.add(k)
            out_polys.append(str(p_zz.as_expr()))

    sub_mp = {s: sp.Float(mp.nstr(val_y[str(s)], 60), 60) for s in final_syms}
    max_r = max(abs(mp.mpf(str(sp.sympify(ps, locals={str(s): s for s in final_syms}).evalf(60, subs=sub_mp)))) for ps in out_polys)
    assert max_r < mp.mpf("1e-35"), f"Quotient residual too large on ({m},{n}): {max_r}"
    return len(rv), final_vars, out_polys, {v: val_y[v] for v in final_vars}, M_mp, lam_mp


def extract_P_Delta_from_rur(txt, val_map, D_hint):
    parsed = sw.parse_msolve_rur_text(txt)
    assert parsed[0] == 0
    char, nvars, tot_deg, var_names, lin_form, param_block = parsed[1][:6]
    rur_list = param_block[1]
    rurs = [rur_list] if isinstance(rur_list[0][0], int) else rur_list
    idx_D = var_names.index("D")

    is_trivial_lf = (
        len(lin_form) == 0
        or (len(lin_form) == len(var_names) and all(c == 0 for c in lin_form[:-1]) and lin_form[-1] != 0)
    )
    if is_trivial_lf and idx_D == len(var_names) - 1:
        c_scale = lin_form[-1] if len(lin_form) > 0 else 1
        for lw, _lwp, _param in rurs:
            w_asc = lw[1]
            if c_scale != 1:
                w_asc = [c * (c_scale ** j) for j, c in enumerate(w_asc)]
            picked = sw.flint_pick_irred_factor(flint.fmpz_poly(w_asc), D_hint)
            if picked is not None:
                return picked[2], {"recovery_method": "quot_generic_D", "tot_deg": int(tot_deg)}
        raise RuntimeError("Generic D-RUR failed")

    last_var = var_names[-1]
    t_cands = []
    if last_var not in val_map:
        t0 = sum(mp.mpf(lin_form[j]) * val_map[var_names[j]] for j in range(len(var_names) - 1))
        t_cands.extend([t0, -t0])
        if lin_form[-1] not in (0, 1, -1):
            t_cands.extend([t0 / mp.mpf(lin_form[-1]), -t0 / mp.mpf(lin_form[-1])])
    elif is_trivial_lf:
        c_sc = lin_form[-1] if len(lin_form) > 0 else 1
        t0 = val_map[last_var] * mp.mpf(c_sc)
        t_cands.extend([t0, -t0])
    else:
        t0 = sum(mp.mpf(lin_form[j]) * val_map[var_names[j]] for j in range(len(var_names)))
        t_cands.extend([t0, -t0])

    matched = None
    for lw, lwp, param in rurs:
        w_fp = flint.fmpz_poly(lw[1])
        _, facs = w_fp.factor()
        q_asc = lwp[1]
        vD_asc, c_D = param[idx_D][0][1], param[idx_D][1]
        for f_poly, _ in facs:
            if f_poly.degree() == 0:
                continue
            _, f_asc = sw.normalize_fmpz_poly(f_poly)
            for tc in t_cands:
                t_root = sw.newton_root_mp(f_asc, tc, target_dps=220)
                if t_root is None:
                    continue
                with mp.workdps(max(280, sw.needed_dps(q_asc), sw.needed_dps(vD_asc))):
                    q_val = sw.eval_poly_mp(q_asc, t_root)
                    if abs(q_val) < mp.mpf("1e-50"):
                        continue
                    for sgn in (+1, -1):
                        D_cand = sgn * sw.eval_poly_mp(vD_asc, t_root) / (mp.mpf(c_D) * q_val)
                        if abs(D_cand - D_hint) < mp.mpf("1e-25"):
                            matched = (f_poly, f_asc, q_asc, vD_asc, c_D, sgn, D_cand)
                            break
                if matched:
                    break
            if matched:
                break
        if matched:
            break

    assert matched is not None, f"Could not match D-RUR factor (tot_deg={tot_deg})"
    f_poly, f_asc, q_asc, vD_asc, c_D, sgn, D_ex = matched
    cfg_D = {"mode": "M", "f_asc": f_asc, "q_asc": q_asc, "v_M_asc": vD_asc, "c_M": c_D, "sgn": sgn}
    cd_asc, n_pr = sw.crt_minpoly_adaptive(cfg_D, D_ex, max_primes=500)
    return cd_asc, {"recovery_method": "quot_crt_D", "tot_deg": int(tot_deg), "crt_primes": n_pr, "matched_factor_degree": int(f_poly.degree())}


def solve_one_quotient(m, n, timeout=90):
    q, r = divmod(n, m)
    tag = f"{m:03d}_{n:03d}"
    wdir = LOCAL / f"rupert_{tag}"
    cd = json.load((wdir / f"cert_{tag}.json").open(encoding="utf-8"))
    id_d = json.load((wdir / f"ideal_{tag}.json").open(encoding="utf-8"))
    orig_rv, qv, qp, qmp, M_mp, lam_mp = build_delta_quotient_ideal(m, n, cd, id_d)
    D_hint = lam_mp - q
    y_only = [v for v in qv if v != "D"]

    # Saturation ladder: raw -> D*(D+q)!=0 (kills floor + isotropic cone!) -> + smallest y_i!=0
    attempts = [
        ("quot_raw", qv, qp, qmp),
        ("quot_sat_D_lam", ["sDL"] + qv, qp + [f"D*(D + {q})*sDL - 1"], {**qmp, "sDL": mp.mpf(1) / (D_hint * (D_hint + q))}),
    ]
    # Also add single-variable y_i != 0 saturation for the 2 smallest-magnitude variables (common zero-branch)
    small_ys = sorted(y_only, key=lambda v: abs(qmp[v]))[:2]
    if small_ys:
        prod_expr = " * ".join(small_ys)
        prod_val = mp.mpf(1)
        for v in small_ys:
            prod_val *= qmp[v]
        attempts.append((
            "quot_sat_DL_y",
            ["sY", "sDL"] + qv,
            qp + [f"D*(D + {q})*sDL - 1", f"{prod_expr}*sY - 1"],
            {**qmp, "sDL": mp.mpf(1) / (D_hint * (D_hint + q)), "sY": mp.mpf(1) / prod_val},
        ))

    t0 = time.time()
    last_reason = "no_attempt"
    for lbl, v_use, p_use, mp_use in attempts:
        try:
            rc, dt_ms, txt = sw.run_raw_msolve(v_use, p_use, timeout=timeout)
        except subprocess.TimeoutExpired:
            last_reason = f"TIMEOUT >{timeout}s ({lbl})"
            break
        if rc == 0 and txt.lstrip().startswith("[0,"):
            cd_asc, meta = extract_P_Delta_from_rur(txt, mp_use, D_hint)
            meta["sat"] = lbl
            meta["msolve_sec"] = round(dt_ms, 3)
            meta["name"] = "msolve_z2_quot_flint"
            _, c_lam = sw.flint_shift_poly(cd_asc, -q)
            lam_ex = sw.newton_root_mp(c_lam, lam_mp, target_dps=100)
            M_ex = mp.mpf(1) / mp.sqrt(lam_ex)
            cM_asc = sw.flint_poly_M_from_lambda(c_lam, M_ex)
            hd = max(len(str(abs(c))) for c in cd_asc if c != 0)
            return True, (
                m, n, c_lam, cM_asc, M_ex, lam_ex, meta,
                f"Solved via Z/2Z-quotient ({lbl}, {len(qv)}v) + msolve + FLINT; verified unreduced in certify.py.",
            ), f"{orig_rv}v->{len(qv)}v [{lbl}] deg_k={len(c_lam)-1}, deg_M={len(cM_asc)-1}, h_D={hd}d ({time.time() - t0:.2f}s)"
        elif rc == 0 and txt.lstrip().startswith("[1,"):
            last_reason = f"pos-dim ({lbl}: {txt[:28].replace(chr(10),' ')})"
            continue
        else:
            last_reason = f"rc={rc} ({lbl}: {txt[:28].replace(chr(10),' ')})"
            break
    return False, None, f"{orig_rv}v->{len(qv)}v : {last_reason}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m-max", type=int, default=13)
    ap.add_argument("--timeout", type=int, default=90)
    ap.add_argument("--include-r1", action="store_true")
    args = ap.parse_args()

    # Collect open non-r=1 pairs (or all open pairs <= 17v)
    targets = []
    for m in range(8, args.m_max + 1):
        for n in range(m + 1, 51):
            if not args.include_r1 and (n % m == 1):
                continue
            tag = f"{m:03d}_{n:03d}"
            cd = json.load((LOCAL / f"rupert_{tag}" / f"cert_{tag}.json").open(encoding="utf-8"))
            if cd.get("poly_lambda"):
                continue
            id_d = json.load((LOCAL / f"rupert_{tag}" / f"ideal_{tag}.json").open(encoding="utf-8"))
            orig_rv, qv, _, _, _, _ = build_delta_quotient_ideal(m, n, cd, id_d)
            targets.append((len(qv), m, n))

    targets.sort()
    print(f"=== Wave 2 Quotient + Isotropic-Cone Saturation Push ({len(targets)} open non-r=1 targets, timeout={args.timeout}s) ===", flush=True)
    to_certify = []
    for n_qv, m, n in targets:
        q, r = divmod(n, m)
        ok, rec, msg = solve_one_quotient(m, n, timeout=args.timeout if n_qv <= 15 else min(args.timeout, 75))
        tag_s = "SOLVED" if ok else "OPEN  "
        print(f"  [{tag_s}] ({m:2d},{n:2d}) [q={q},r={r:2d}] {msg}", flush=True)
        if ok:
            to_certify.append(rec)

    if to_certify:
        t_c = time.time()
        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = {ex.submit(sw.certify_and_persist, *job): (job[0], job[1]) for job in to_certify}
            for fut in as_completed(futs):
                fut.result()
        print(f"\nCertified & persisted {len(to_certify)} newly solved pairs in {time.time() - t_c:.2f}s.", flush=True)

    # Updated coverage summary for m=1..13
    print("\n=== Updated Exact Coverage (1 <= m <= 13, m < n <= 50) ===", flush=True)
    tot_all, tot_ok = 0, 0
    for m in range(1, args.m_max + 1):
        n_m = 50 - m
        ok_m, max_d, open_m = 0, 0, []
        for n in range(m + 1, 51):
            cd = json.load((LOCAL / f"rupert_{m:03d}_{n:03d}" / f"cert_{m:03d}_{n:03d}.json").open(encoding="utf-8"))
            if cd.get("poly_lambda"):
                ok_m += 1
                max_d = max(max_d, int(cd["poly_lambda"]["degree"]))
            else:
                open_m.append((n, n % m))
        tot_all += n_m
        tot_ok += ok_m
        print(f"  m={m:2d}: {ok_m:2d}/{n_m:2d} ({100.0*ok_m/n_m:5.1f}%) | max_deg={max_d:4d} | open({len(open_m):2d})={open_m}", flush=True)
    print(f"  TOTAL m=1..{args.m_max}: {tot_ok}/{tot_all} ({100.0*tot_ok/tot_all:.1f}%)", flush=True)


if __name__ == "__main__":
    main()
