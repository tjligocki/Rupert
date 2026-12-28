#!/usr/bin/env python3
"""Parallel Tier-1 + Tier-2 (Z/2Z-quotient + rank-2 + msolve + FLINT) exact sweep over any m range."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent, _Path(__file__).resolve().parent):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import json
import math
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import mpmath as mp
import numpy as np
import sympy as sp

import solve_quotient_exact as sq
import sweep_exact_m9_to_m13 as sw

sys.set_int_max_str_digits(0)
mp.mp.dps = 320
LOCAL = Path("Local")
MSOLVE_BIN = shutil.which("msolve") or "/opt/homebrew/bin/msolve"
_CRT_POOL_LOCK = threading.Lock()


def run_raw_msolve_t(vars_list, polys_list, timeout=30, threads=4):
    with tempfile.TemporaryDirectory(prefix="rupert_rng_") as td:
        in_p = Path(td) / "ideal.ms"
        out_p = Path(td) / "ideal.rur"
        in_p.write_text(
            ", ".join(vars_list) + "\n0\n" + ",\n".join(p.replace("**", "^") for p in polys_list) + "\n",
            encoding="utf-8",
        )
        t0 = time.time()
        proc = subprocess.run(
            [MSOLVE_BIN, "-P", "2", "-t", str(threads), "-f", str(in_p), "-o", str(out_p)],
            capture_output=True, text=True, timeout=timeout,
        )
        dt = time.time() - t0
        txt = out_p.read_text(encoding="utf-8") if out_p.exists() else ""
        return proc.returncode, dt, txt


def quad_hessian_rank(expr, syms):
    poly = sp.Poly(expr, *syms, domain="ZZ")
    if poly.total_degree() <= 1:
        return 1
    if poly.total_degree() > 2:
        return 99
    k = len(syms)
    H = np.zeros((k + 1, k + 1), dtype=np.float64)
    for mon, coeff in poly.terms():
        c = float(coeff)
        nz = [(i, e) for i, e in enumerate(mon) if e > 0]
        if len(nz) == 0:
            H[k, k] += c
        elif len(nz) == 1:
            i, e = nz[0]
            if e == 2:
                H[i, i] += c
            else:
                H[i, k] += 0.5 * c
                H[k, i] += 0.5 * c
        elif len(nz) == 2:
            i, j = nz[0][0], nz[1][0]
            H[i, j] += 0.5 * c
            H[j, i] += 0.5 * c
    return int(np.linalg.matrix_rank(H, tol=1e-9))


def fast_rank2_quotient(m, n, cd, id_d, max_rank2_vars=18):
    """Build Z/2Z-quotient ideal and apply fast O(k^2) rank-<=2 norm-difference linear elimination."""
    orig_rv, qv, qp, qmp, M_mp, lam_mp = sq.build_delta_quotient_ideal(m, n, cd, id_d)
    if len(qv) > max_rank2_vars:
        return orig_rv, qv, qp, qmp, M_mp, lam_mp

    syms = {v: sp.Symbol(v) for v in qv}
    D_s = syms["D"]
    active_y = [syms[v] for v in qv if v != "D"]
    sub_mp = {syms[v]: sp.Float(mp.nstr(qmp[v], 60), 60) for v in qv}
    polys = [sp.expand(sp.sympify(ps, locals=syms)) for ps in qp]

    for _rnd in range(4):
        cur_syms = active_y + [D_s]
        d_lin = []
        for e in polys:
            if D_s in e.free_symbols and sp.degree(e, D_s) == 1:
                cD = sp.expand(e.coeff(D_s, 1))
                if cD.is_Number and cD != 0:
                    d_lin.append((int(cD), e))
        added = False
        for i in range(len(d_lin)):
            c1, e1 = d_lin[i]
            for j in range(i + 1, len(d_lin)):
                c2, e2 = d_lin[j]
                diff_e = sp.expand(c2 * e1 - c1 * e2)
                if diff_e != 0 and sp.total_degree(diff_e) <= 2 and quad_hessian_rank(diff_e, cur_syms) <= 2:
                    _, facs = sp.factor_list(diff_e)
                    if len(facs) > 1 or (len(facs) == 1 and facs[0][1] > 1):
                        scored = sorted(((abs(mp.mpf(str(f.evalf(60, subs=sub_mp)))), f) for f, _ in facs), key=lambda x: x[0])
                        if scored[0][0] < mp.mpf("1e-30"):
                            fe = sp.expand(scored[0][1])
                            if sp.total_degree(fe) <= 1 and fe not in polys:
                                polys.append(fe)
                                added = True

        elim_any = False
        while True:
            best = None
            for e in polys:
                if D_s in e.free_symbols:
                    continue
                for ys in active_y:
                    if ys not in e.free_symbols:
                        continue
                    if sp.degree(e, ys) == 1:
                        cy = sp.expand(e.coeff(ys, 1))
                        if cy.is_Number and cy != 0:
                            rem = sp.expand(e - cy * ys)
                            if sp.total_degree(rem) <= 2:
                                score = (sp.total_degree(rem), abs(int(cy)), len(sp.Add.make_args(rem)))
                                if best is None or score < best[0]:
                                    best = (score, ys, sp.Rational(-1, int(cy)) * rem)
            if best is None:
                break
            _, ys_drop, repl = best
            active_y.remove(ys_drop)
            sub_mp.pop(ys_drop, None)
            np2 = []
            for e in polys:
                se = sp.cancel(e.subs(ys_drop, repl))
                num_e, _ = sp.fraction(se)
                num_e = sp.expand(num_e)
                if num_e != 0:
                    np2.append(num_e)
            polys = np2
            elim_any = True
        if not added and not elim_any:
            break

    occ = Counter(s for e in polys for s in e.free_symbols)
    active_y.sort(key=lambda s: (occ[s], str(s)))
    final_syms = active_y + [D_s]
    final_vars = [str(s) for s in final_syms]
    seen, out_polys = set(), []
    for e in polys:
        _, p_zz = sp.Poly(e, *final_syms, domain="QQ").clear_denoms()
        p_zz = p_zz.primitive()[1]
        if p_zz.LC() < 0:
            p_zz = -p_zz
        k = tuple(p_zz.terms())
        if k not in seen:
            seen.add(k)
            out_polys.append(str(p_zz.as_expr()))
    return orig_rv, final_vars, out_polys, {v: qmp[v] for v in final_vars}, M_mp, lam_mp


def solve_quotient_worker(item, timeout, msolve_threads):
    n_qv, m, n, q, r, orig_rv, qv, qp, qmp, M_mp, lam_mp = item
    D_hint = lam_mp - q
    t0 = time.time()
    attempts = [
        ("quot_raw", qv, qp, qmp),
        ("quot_sat_DL", ["sDL"] + qv, qp + [f"D*(D + {q})*sDL - 1"], {**qmp, "sDL": mp.mpf(1) / (D_hint * (D_hint + q))}),
    ]
    last_reason = "none"
    for lbl, vu, pu, mpu in attempts:
        try:
            rc, dt_ms, txt = run_raw_msolve_t(vu, pu, timeout=timeout, threads=msolve_threads)
        except subprocess.TimeoutExpired:
            last_reason = f"TIMEOUT >{timeout}s ({lbl})"
            break
        if rc == 0 and txt.lstrip().startswith("[0,"):
            try:
                with _CRT_POOL_LOCK:
                    cd_asc, meta = sq.extract_P_Delta_from_rur(txt, mpu, D_hint)
            except Exception as exc:
                last_reason = f"EXTRACT_ERR ({lbl}): {exc}"
                break
            meta["sat"] = lbl
            meta["msolve_sec"] = round(dt_ms, 3)
            meta["name"] = "msolve_z2_quot_range_flint"
            _, c_lam = sw.flint_shift_poly(cd_asc, -q)
            lam_ex = sw.newton_root_mp(c_lam, lam_mp, target_dps=100)
            if lam_ex is None:
                last_reason = f"NEWTON_FAIL ({lbl})"
                break
            M_ex = mp.mpf(1) / mp.sqrt(lam_ex)
            cM_asc = sw.flint_poly_M_from_lambda(c_lam, M_ex)
            hd = max(len(str(abs(c))) for c in cd_asc if c != 0)
            return True, (m, n, q, r, cd_asc, c_lam, cM_asc, M_ex, lam_ex, meta, orig_rv, n_qv, hd, time.time() - t0)
        elif rc == 0 and txt.lstrip().startswith("[1,"):
            last_reason = f"pos-dim ({lbl})"
            continue
        else:
            last_reason = f"rc={rc} ({lbl})"
            break
    return False, (m, n, q, r, orig_rv, n_qv, last_reason)


def main():
    ap = argparse.ArgumentParser(description="Parallel Tier-1 + Tier-2 exact sweep over m_min..m_max.")
    ap.add_argument("--m-min", type=int, default=14)
    ap.add_argument("--m-max", type=int, default=25)
    ap.add_argument("--n-max", type=int, default=50)
    ap.add_argument("--max-vars", type=int, default=13)
    ap.add_argument("--timeout", type=int, default=30)
    ap.add_argument("--pair-workers", type=int, default=9)
    ap.add_argument("--msolve-threads", type=int, default=4)
    ap.add_argument("--cert-workers", type=int, default=18)
    args = ap.parse_args()

    t_start = time.time()
    print(
        f"=== 1. Scanning m={args.m_min}..{args.m_max} (n <= {args.n_max}) | "
        f"max_vars={args.max_vars}, timeout={args.timeout}s, pair_workers={args.pair_workers}x{args.msolve_threads}t ===",
        flush=True,
    )

    tier1_jobs = []
    coprime_raw = []
    already_solved = 0

    for m in range(args.m_min, args.m_max + 1):
        for n in range(m + 1, args.n_max + 1):
            q, r = divmod(n, m)
            tag = f"{m:03d}_{n:03d}"
            wdir = LOCAL / f"rupert_{tag}"
            cd = json.load((wdir / f"cert_{tag}.json").open(encoding="utf-8"))
            if cd.get("poly_lambda"):
                already_solved += 1
                continue
            pv = cd["primal_verification"]
            M_mp = mp.mpf(pv["M_exact_str"])
            lam_mp = mp.mpf(pv["lambda_exact_str"])

            t1 = sw.try_tier1_analytic(m, n, q, r, M_mp, lam_mp)
            if t1 is not None:
                lbl, c_lam, cM_asc, M_ex, lam_ex, b_info = t1
                tier1_jobs.append((m, n, c_lam, cM_asc, M_ex, lam_ex, b_info, f"Tier-1 {lbl}; verified unreduced in certify.py."))
            else:
                coprime_raw.append((m, n, q, r, M_mp, lam_mp))

    print(f"Found {already_solved} already solved, {len(tier1_jobs)} Tier-1 instant closures, {len(coprime_raw)} remaining pairs.", flush=True)

    if tier1_jobs:
        t1_t0 = time.time()
        with ThreadPoolExecutor(max_workers=args.cert_workers) as ex:
            futs = [ex.submit(sw.certify_and_persist, *job) for job in tier1_jobs]
            for fut in as_completed(futs):
                fut.result()
        print(f"Certified & persisted {len(tier1_jobs)} Tier-1 pairs in {time.time() - t1_t0:.2f}s.", flush=True)

    # Symmetry + Z/2Z-quotient + rank-2 reduction on remaining pairs (parallelized across prep threads)
    t_prep = time.time()
    reduced_items = []
    for m, n, q, r, M_mp, lam_mp in coprime_raw:
        tag = f"{m:03d}_{n:03d}"
        wdir = LOCAL / f"rupert_{tag}"
        cd = json.load((wdir / f"cert_{tag}.json").open(encoding="utf-8"))
        id_d = json.load((wdir / f"ideal_{tag}.json").open(encoding="utf-8"))
        orig_rv, qv, qp, qmp, M_mp, lam_mp = fast_rank2_quotient(m, n, cd, id_d, max_rank2_vars=args.max_vars + 4)
        reduced_items.append((len(qv), m, n, q, r, orig_rv, qv, qp, qmp, M_mp, lam_mp))

    rv_hist = Counter(it[0] for it in reduced_items)
    print(f"\nPrepared {len(reduced_items)} quotient ideals in {time.time() - t_prep:.1f}s | var hist: {dict(sorted(rv_hist.items()))}", flush=True)

    # Deduplicate shift-invariant siblings within each (m, r)
    reduced_items.sort(key=lambda x: (x[0], x[1], x[2]))
    unique_reps = []
    sibling_groups = defaultdict(list)  # rep (m, n) -> list of sibling items with same Delta
    seen_mr_deltas = defaultdict(list)  # (m, r) -> list of (delta_mp, rep_mn)

    for it in reduced_items:
        n_qv, m, n, q, r, _, _, _, _, _, lam_mp = it
        delta_mp = lam_mp - q
        matched_rep = None
        for d_prev, rep_mn in seen_mr_deltas[(m, r)]:
            if abs(delta_mp - d_prev) < mp.mpf("1e-45"):
                matched_rep = rep_mn
                break
        if matched_rep is not None:
            sibling_groups[matched_rep].append(it)
        else:
            seen_mr_deltas[(m, r)].append((delta_mp, (m, n)))
            unique_reps.append(it)

    to_run = [it for it in unique_reps if it[0] <= args.max_vars]
    skipped = [it for it in unique_reps if it[0] > args.max_vars]
    print(
        f"\n=== 2. Tier-2 Parallel Z/2Z-Quotient Sweep: {len(to_run)} unique targets (<= {args.max_vars}v), "
        f"{sum(len(sibling_groups[(it[1], it[2])]) for it in to_run)} shift-siblings, {len(skipped)} skipped (>{args.max_vars}v) ===",
        flush=True,
    )

    cert_jobs = []
    open_list = [(it[1], it[2], it[3], it[4], it[5], it[0], f"skipped (>{args.max_vars}v)") for it in skipped]

    with ThreadPoolExecutor(max_workers=args.pair_workers) as ex:
        futs = {ex.submit(solve_quotient_worker, it, args.timeout, args.msolve_threads): it for it in to_run}
        for fut in as_completed(futs):
            ok, payload = fut.result()
            if ok:
                m, n, q, r, cd_asc, c_lam, cM_asc, M_ex, lam_ex, meta, orig_rv, n_qv, hd, dt_tot = payload
                print(
                    f"  [SOLVED] ({m:2d},{n:2d}) [q={q},r={r:2d}] {orig_rv:2d}v->{n_qv:2d}v [{meta['sat']:<11s}] -> "
                    f"deg_k={len(c_lam)-1:4d}, deg_M={len(cM_asc)-1:4d}, h_D={hd:3d}d ({dt_tot:.2f}s)",
                    flush=True,
                )
                cert_jobs.append((
                    m, n, c_lam, cM_asc, M_ex, lam_ex, meta,
                    f"Solved via Z/2Z-quotient ({meta['sat']}, {orig_rv}v->{n_qv}v) + msolve + FLINT; verified unreduced in certify.py.",
                ))
                # Lift to any shift-invariant siblings!
                for sib in sibling_groups[(m, n)]:
                    _, ms, ns, qs, rs, _, _, _, _, _, lam_s = sib
                    _, c_lam_s = sw.flint_shift_poly(cd_asc, -qs)
                    lam_ex_s = sw.newton_root_mp(c_lam_s, lam_s, target_dps=100)
                    M_ex_s = mp.mpf(1) / mp.sqrt(lam_ex_s)
                    cM_s = sw.flint_poly_M_from_lambda(c_lam_s, M_ex_s)
                    print(f"  [LIFT  ] ({ms:2d},{ns:2d}) [q={qs},r={rs:2d}] <- shift from ({m},{n}) deg_k={len(c_lam_s)-1}", flush=True)
                    cert_jobs.append((
                        ms, ns, c_lam_s, cM_s, M_ex_s, lam_ex_s,
                        {"name": "shift_invariant_lift", "source": f"({m},{n})"},
                        f"Shift-invariant lift from ({m},{n}); verified unreduced in certify.py.",
                    ))
            else:
                m, n, q, r, orig_rv, n_qv, reason = payload
                print(f"  [OPEN  ] ({m:2d},{n:2d}) [q={q},r={r:2d}] {orig_rv:2d}v->{n_qv:2d}v : {reason}", flush=True)
                open_list.append(payload)

    if cert_jobs:
        t_c = time.time()
        with ThreadPoolExecutor(max_workers=args.cert_workers) as ex:
            futs = [ex.submit(sw.certify_and_persist, *job) for job in cert_jobs]
            for fut in as_completed(futs):
                fut.result()
        print(f"\nCertified & persisted {len(cert_jobs)} Tier-2 pairs in {time.time() - t_c:.2f}s.", flush=True)

    # Coverage summary across m_min..m_max and overall 1..m_max
    print(f"\n=== 3. Coverage Summary (m = {args.m_min}..{args.m_max}, n <= {args.n_max}) ===", flush=True)
    tot_all, tot_ok = 0, 0
    for m in range(args.m_min, args.m_max + 1):
        n_m = args.n_max - m
        ok_m, g_m, max_d, open_m = 0, 0, 0, []
        for n in range(m + 1, args.n_max + 1):
            cd = json.load((LOCAL / f"rupert_{m:03d}_{n:03d}" / f"cert_{m:03d}_{n:03d}.json").open(encoding="utf-8"))
            if cd.get("poly_lambda"):
                ok_m += 1
                max_d = max(max_d, int(cd["poly_lambda"]["degree"]))
                if cd["status"] == "EXACT_GLOBAL_PROVEN":
                    g_m += 1
            else:
                open_m.append((n, n % m))
        tot_all += n_m
        tot_ok += ok_m
        print(f"  m={m:2d}: {ok_m:2d}/{n_m:2d} ({100.0*ok_m/n_m:5.1f}%) | global={g_m:2d}, max_deg={max_d:4d} | open({len(open_m):2d})", flush=True)
    print(f"  RANGE m={args.m_min}..{args.m_max}: {tot_ok}/{tot_all} ({100.0*tot_ok/tot_all:.1f}%) in {time.time() - t_start:.1f}s", flush=True)

    # Overall 1..25 tally
    g_all, g_ok = 0, 0
    for m in range(1, args.m_max + 1):
        for n in range(m + 1, args.n_max + 1):
            g_all += 1
            cd = json.load((LOCAL / f"rupert_{m:03d}_{n:03d}" / f"cert_{m:03d}_{n:03d}.json").open(encoding="utf-8"))
            if cd.get("poly_lambda"):
                g_ok += 1
    print(f"  OVERALL m=1..{args.m_max}: {g_ok}/{g_all} ({100.0*g_ok/g_all:.1f}%)", flush=True)


if __name__ == "__main__":
    main()
