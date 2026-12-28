#!/usr/bin/env python3
"""Tier-1 (analytic/direct-sum) + Tier-2 (msolve + FLINT) exact minimal polynomial sweep for m=9..13."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent, _Path(__file__).resolve().parent):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import json
import math
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp
import eliminate as el

sys.set_int_max_str_digits(0)
mp.mp.dps = 320
LOCAL = Path("Local")
MSOLVE_BIN = shutil.which("msolve") or "/opt/homebrew/bin/msolve"
_TOK_RE = re.compile(r"\[|\]|,|'[^']*'|\"[^\"]*\"|-?\d+")


def parse_msolve_rur_text(text):
    lines = [ln for ln in text.splitlines() if not ln.lstrip().startswith("#")]
    s = " ".join(lines).strip()
    if s.endswith(":"):
        s = s[:-1].strip()
    stack = []
    root = None
    for tok in _TOK_RE.findall(s):
        if tok == ",":
            continue
        if tok == "[":
            lst = []
            if stack:
                stack[-1].append(lst)
            else:
                root = lst
            stack.append(lst)
        elif tok == "]":
            stack.pop()
        elif tok[0] in ("'", '"'):
            stack[-1].append(tok[1:-1])
        else:
            stack[-1].append(int(tok))
    return root


def needed_dps(coeffs_asc, base=240):
    max_d = max((len(str(abs(c))) for c in coeffs_asc if c != 0), default=1)
    return max(base, max_d + 130)


def eval_poly_mp(coeffs_asc, x_mp):
    acc = mp.mpf(0)
    for c in reversed(coeffs_asc):
        acc = acc * x_mp + c
    return acc


def eval_poly_deriv_mp(coeffs_asc, x_mp):
    acc = mp.mpf(0)
    for k in range(len(coeffs_asc) - 1, 0, -1):
        acc = acc * x_mp + k * coeffs_asc[k]
    return acc


def newton_root_mp(coeffs_asc, x0, target_dps=200):
    deg = max(1, len(coeffs_asc) - 1)
    ax0 = abs(mp.mpf(x0))
    scale_margin = int(math.ceil(deg * abs(float(mp.log10(ax0))))) if ax0 > 0 else 0
    work_dps = max(target_dps + 120 + scale_margin, needed_dps(coeffs_asc, base=260) + scale_margin)
    tol = mp.power(10, -target_dps)
    floor_tol = mp.power(10, -min(target_dps, 70))
    with mp.workdps(work_dps):
        x = mp.mpf(x0)
        prev_step = mp.inf
        for _ in range(70):
            fx = eval_poly_mp(coeffs_asc, x)
            dfx = eval_poly_deriv_mp(coeffs_asc, x)
            if dfx == 0:
                return None
            step = fx / dfx
            x -= step
            astep = abs(step)
            if astep < tol or (astep < floor_tol and astep >= prev_step * mp.mpf("0.5")):
                scale = max(abs(c) * (abs(x) ** k) for k, c in enumerate(coeffs_asc)) or mp.mpf(1)
                if abs(eval_poly_mp(coeffs_asc, x)) / scale < mp.power(10, -min(target_dps // 2, 60)):
                    return x
                if astep < tol:
                    return None
            prev_step = astep
    return None


def normalize_fmpz_poly(fp):
    coeffs = [int(c) for c in fp.coeffs()]
    g = 0
    for c in coeffs:
        g = math.gcd(g, abs(c))
    if g > 1:
        coeffs = [c // g for c in coeffs]
    if coeffs and coeffs[-1] < 0:
        coeffs = [-c for c in coeffs]
    return flint.fmpz_poly(coeffs), coeffs


def flint_pick_irred_factor(fp, val_mp, tol=mp.mpf("1e-35")):
    _, facs = fp.factor()
    best = None
    for f_poly, _ in facs:
        if f_poly.degree() == 0:
            continue
        f_norm, coeffs_asc = normalize_fmpz_poly(f_poly)
        with mp.workdps(needed_dps(coeffs_asc)):
            v = mp.mpf(val_mp)
            res = abs(eval_poly_mp(coeffs_asc, v))
            scale = max(abs(c) * (abs(v) ** k) for k, c in enumerate(coeffs_asc)) or mp.mpf(1)
            rel = res / scale
        if best is None or rel < best[0]:
            best = (rel, f_norm, coeffs_asc)
    if best is None or best[0] >= tol:
        return None
    return best


def flint_shift_poly(coeffs_asc, shift):
    dq = flint.fmpz_poly([shift, 1])
    acc = flint.fmpz_poly([])
    for c in reversed(coeffs_asc):
        acc = acc * dq + flint.fmpz_poly([c])
    return normalize_fmpz_poly(acc)


def flint_poly_lambda_from_M(cM_asc, lam_mp):
    d = len(cM_asc) - 1
    even_terms = [(j // 2, c) for j, c in enumerate(cM_asc) if j % 2 == 0 and c != 0]
    odd_terms = [((j - 1) // 2, c) for j, c in enumerate(cM_asc) if j % 2 == 1 and c != 0]
    if not odd_terms:
        deg_k = d // 2
        ck = [0] * (deg_k + 1)
        for e, c in even_terms:
            ck[deg_k - e] = c
        fp_k = flint.fmpz_poly(ck)
    else:
        cE = [0] * (d + 1)
        for e, c in even_terms:
            cE[d - e] = c
        cO = [0] * d
        for e, c in odd_terms:
            cO[d - 1 - e] = c
        pE = flint.fmpz_poly(cE)
        pO = flint.fmpz_poly(cO)
        fp_k = pE * pE - flint.fmpz_poly([0, 1]) * (pO * pO)
    picked = flint_pick_irred_factor(fp_k, lam_mp)
    assert picked is not None, "Failed to pick P_lambda factor from P_M"
    return picked


def check_sqrt_in_field_legendre(c_lam, n_primes=15):
    p = 1000000007
    checked = 0
    while checked < n_primes:
        p = int(sp.prevprime(p))
        if c_lam[-1] % p == 0 or c_lam[0] % p == 0:
            continue
        fp = flint.nmod_poly([c % p for c in c_lam], p)
        if fp.gcd(fp.derivative()).degree() != 0:
            continue
        _, facs = fp.factor()
        for h, _ in facs:
            e = h.degree()
            norm_k = (((-1) ** e) * int(h[0]) * pow(int(h[e]), -1, p)) % p
            if pow(norm_k, (p - 1) // 2, p) != 1:
                return False
        checked += 1
    return True


def flint_poly_M_from_lambda(c_lam, M_mp):
    d_l = len(c_lam) - 1
    cQ = [0] * (2 * d_l + 1)
    for j, cj in enumerate(c_lam):
        cQ[2 * (d_l - j)] = cj
    if not check_sqrt_in_field_legendre(c_lam, n_primes=15):
        _, cM = normalize_fmpz_poly(flint.fmpz_poly(cQ))
        return cM
    picked = flint_pick_irred_factor(flint.fmpz_poly(cQ), M_mp)
    assert picked is not None, "Failed to factor split P_M from P_lambda"
    return picked[2]


def format_poly_block_from_asc(coeffs_asc, var_name, verify_irred=False):
    fp, c_norm = normalize_fmpz_poly(flint.fmpz_poly(coeffs_asc))
    if verify_irred:
        _, facs = fp.factor()
        assert len(facs) == 1 and facs[0][1] == 1, f"Polynomial in {var_name} reducible!"
    terms_py = []
    for k in range(len(c_norm) - 1, -1, -1):
        c = c_norm[k]
        if c == 0:
            continue
        sgn = "-" if c < 0 else "+"
        ac = abs(c)
        if k == 0:
            body = str(ac)
        elif k == 1:
            body = var_name if ac == 1 else f"{ac}*{var_name}"
        else:
            body = f"{var_name}**{k}" if ac == 1 else f"{ac}*{var_name}**{k}"
        if not terms_py:
            terms_py.append(f"-{body}" if c < 0 else body)
        else:
            terms_py.append(f" {sgn} {body}")
    expr_s = "".join(terms_py)
    return {
        "variable": var_name,
        "degree": len(c_norm) - 1,
        "irreducible": True,
        "coeffs_asc": [str(c) for c in c_norm],
        "expr_sympy": expr_s,
        "expr_mathematica": expr_s.replace("**", "^"),
    }


def nmod_invmod(a_poly, f_poly, p):
    r0, r1 = a_poly % f_poly, f_poly
    s0, s1 = flint.nmod_poly([1], p), flint.nmod_poly([], p)
    while r1.degree() >= 0:
        q, r2 = divmod(r0, r1)
        r0, r1 = r1, r2
        s0, s1 = s1, s0 - q * s1
    if r0.degree() != 0:
        return None
    inv_c = pow(int(r0[0]), -1, p)
    return (s0 * flint.nmod_poly([inv_c], p)) % f_poly


def eval_poly_bsgs_mod_p(coeffs_asc, f_p, R_p, p):
    k = len(coeffs_asc) - 1
    if k < 0:
        return flint.nmod_poly([], p)
    B = max(1, math.isqrt(k) + 1)
    pows = [flint.nmod_poly([1], p)]
    for _ in range(B):
        pows.append((pows[-1] * R_p) % f_p)
    R_B = pows[B]
    acc = flint.nmod_poly([], p)
    for blk in range((k // B), -1, -1):
        lo = blk * B
        hi = min(k + 1, lo + B)
        chunk = flint.nmod_poly([], p)
        for i in range(lo, hi):
            ci = coeffs_asc[i] % p
            if ci:
                chunk = chunk + pows[i - lo] * flint.nmod_poly([ci], p)
        acc = (acc * R_B + chunk) % f_p
    return acc


def build_R_mod_p(cfg, p):
    f_asc = cfg["f_asc"]
    if f_asc[-1] % p == 0 or cfg["c_M"] % p == 0:
        return None, None
    f_p = flint.nmod_poly([c % p for c in f_asc], p)
    q_p = flint.nmod_poly([c % p for c in cfg["q_asc"]], p) % f_p
    v_p = flint.nmod_poly([(cfg["sgn"] * c) % p for c in cfg["v_M_asc"]], p) % f_p
    if cfg["mode"] == "M":
        q_inv = nmod_invmod(q_p, f_p, p)
        if q_inv is None:
            return None, None
        inv_c = pow(cfg["c_M"] % p, -1, p)
        return f_p, (v_p * q_inv * flint.nmod_poly([inv_c], p)) % f_p
    # mode == "inv_sq" -> 1/M^2
    v_inv = nmod_invmod(v_p, f_p, p)
    if v_inv is None:
        return None, None
    inv_M = (q_p * v_inv * flint.nmod_poly([cfg["c_M"] % p], p)) % f_p
    return f_p, (inv_M * inv_M) % f_p


def krylov_minpoly_mod_p(f_p, R_p, p):
    d = f_p.degree()
    pows = [flint.nmod_poly([1], p)]
    for _ in range(d):
        pows.append((pows[-1] * R_p) % f_p)
    entries = []
    for row in range(d):
        for col in range(d + 1):
            entries.append(int(pows[col][row]))
    M_mat = flint.nmod_mat(d, d + 1, entries, p)
    R_mat, rank = M_mat.rref()
    pivot_cols = set()
    for r_i in range(rank):
        for c_j in range(d + 1):
            if int(R_mat[r_i, c_j]) != 0:
                pivot_cols.add(c_j)
                break
    k = next(c_j for c_j in range(d + 1) if c_j not in pivot_cols)
    return [(-int(R_mat[j, k])) % p for j in range(k)] + [1]


def wiedemann_minpoly_mod_p(f_p, R_p, p, k_hint=None):
    d = f_p.degree()
    L = min(d, k_hint + 2) if (k_hint is not None and k_hint < d) else d
    rng = random.Random(p ^ 0x5A3C9E1B)
    for attempt in range(4):
        if attempt == 2 and L < d:
            L = d
        idxs = rng.sample(range(d), min(d, 14))
        func = [(idx, rng.randrange(1, p)) for idx in idxs]
        cur = flint.nmod_poly([1], p)
        seq_len = 2 * L
        s = [0] * seq_len
        for j in range(seq_len):
            acc = 0
            for idx, w in func:
                acc += w * int(cur[idx])
            s[j] = acc % p
            cur = (cur * R_p) % f_p
        r0 = flint.nmod_poly([0] * seq_len + [1], p)
        r1 = flint.nmod_poly(s, p)
        t0 = flint.nmod_poly([], p)
        t1 = flint.nmod_poly([1], p)
        while r1.degree() >= L:
            qp, r2 = divmod(r0, r1)
            r0, r1 = r1, r2
            t0, t1 = t1, t0 - qp * t1
        c0 = int(t1[0])
        if c0 == 0:
            continue
        C = t1 * flint.nmod_poly([pow(c0, -1, p)], p)
        k = max(C.degree(), r1.degree() + 1)
        if k <= 0 or k > d:
            continue
        u_p = [int(C[k - j]) for j in range(k + 1)]
        if eval_poly_bsgs_mod_p(u_p, f_p, R_p, p).degree() == -1:
            return u_p
    return None


_W_CFG = None
_W_KHINT = None


def _init_w(cfg, k_hint):
    global _W_CFG, _W_KHINT
    _W_CFG = cfg
    _W_KHINT = k_hint


def _work_w(p):
    f_p, R_p = build_R_mod_p(_W_CFG, p)
    if f_p is None:
        return (p, None)
    return (p, wiedemann_minpoly_mod_p(f_p, R_p, p, k_hint=_W_KHINT))


def rat_recon(a, m):
    a %= m
    if a == 0:
        return (0, 1)
    r0, r1 = m, a
    t0, t1 = 0, 1
    B = math.isqrt(m // 2)
    while r1 > B:
        if r1 == 0:
            return None
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if r1 == 0:
        return None
    if t1 < 0:
        r1, t1 = -r1, -t1
    if t1 > B or math.gcd(abs(r1), t1) != 1:
        return None
    return (r1, t1)


def crt_minpoly_adaptive(cfg, target_exact, max_primes=300):
    deg_f = len(cfg["f_asc"]) - 1
    p_cur = (1 << 60) - 93

    def solve_one_prime(p, k_hint=None):
        f_p, R_p = build_R_mod_p(cfg, p)
        if f_p is None:
            return None
        if deg_f <= 80:
            return krylov_minpoly_mod_p(f_p, R_p, p)
        return wiedemann_minpoly_mod_p(f_p, R_p, p, k_hint=k_hint)

    u0 = None
    while u0 is None:
        p_cur = int(sp.prevprime(p_cur))
        u0 = solve_one_prime(p_cur)
    deg_k = len(u0) - 1
    M_crt = p_cur
    U_crt = list(u0[:-1])
    n_primes = 1

    use_pool = deg_f > 250
    pool = ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 8), initializer=_init_w, initargs=(cfg, deg_k)) if use_pool else None
    try:
        probe_idxs = sorted({0, deg_k // 3, deg_k // 2, (2 * deg_k) // 3, max(0, deg_k - 1)})
        prev_probes = None
        while n_primes < max_primes:
            if use_pool:
                batch = []
                for _ in range(16):
                    p_cur = int(sp.prevprime(p_cur))
                    batch.append(p_cur)
                res_list = list(pool.map(_work_w, batch))
            else:
                p_cur = int(sp.prevprime(p_cur))
                res_list = [(p_cur, solve_one_prime(p_cur, k_hint=deg_k))]

            for p, u_p in res_list:
                if u_p is None:
                    continue
                dk = len(u_p) - 1
                if dk > deg_k:
                    deg_k = dk
                    M_crt = p
                    U_crt = list(u_p[:-1])
                    n_primes = 1
                    prev_probes = None
                    continue
                if dk < deg_k:
                    continue
                inv_M = pow(M_crt % p, -1, p)
                for j in range(deg_k):
                    diff = (u_p[j] - U_crt[j]) % p
                    U_crt[j] += M_crt * ((diff * inv_M) % p)
                M_crt *= p
                n_primes += 1

            should_check = use_pool or (n_primes >= 2 and (n_primes <= 12 or n_primes % 4 == 0))
            if not should_check:
                continue

            probes = [rat_recon(U_crt[idx], M_crt) for idx in probe_idxs]
            if any(x is None for x in probes):
                prev_probes = None
                continue
            if use_pool and (prev_probes is None or probes != prev_probes):
                prev_probes = probes
                continue

            rats = []
            ok_all = True
            for j in range(deg_k):
                rr = rat_recon(U_crt[j], M_crt)
                if rr is None:
                    ok_all = False
                    break
                rats.append(rr)
            if not ok_all:
                prev_probes = None
                continue

            lcm_d = 1
            for _, dj in rats:
                lcm_d = math.lcm(lcm_d, dj)
            cand_asc = [nj * (lcm_d // dj) for nj, dj in rats] + [lcm_d]
            _, cand_asc = normalize_fmpz_poly(flint.fmpz_poly(cand_asc))

            if target_exact is not None and len(cand_asc) <= 600:
                with mp.workdps(needed_dps(cand_asc)):
                    tv = mp.mpf(target_exact)
                    res = abs(eval_poly_mp(cand_asc, tv))
                    scale = max(abs(c) * (abs(tv) ** j) for j, c in enumerate(cand_asc)) or mp.mpf(1)
                    if res / scale > mp.mpf("1e-70"):
                        prev_probes = None
                        continue

            p_chk = p_cur
            fresh_ok = 0
            while fresh_ok < 5:
                p_chk = int(sp.prevprime(p_chk))
                fp_c, Rp_c = build_R_mod_p(cfg, p_chk)
                if fp_c is None:
                    continue
                if eval_poly_bsgs_mod_p(cand_asc, fp_c, Rp_c, p_chk).degree() >= 0:
                    fresh_ok = -1
                    break
                fresh_ok += 1
            if fresh_ok == 5:
                return cand_asc, n_primes
            prev_probes = None
    finally:
        if pool is not None:
            pool.shutdown(wait=True)
    raise RuntimeError(f"CRT Krylov/Wiedemann did not converge within {max_primes} primes")


def run_raw_msolve(vars_list, polys_list, timeout=12):
    with tempfile.TemporaryDirectory(prefix="rupert_m913_") as td:
        in_p = Path(td) / "ideal.ms"
        out_p = Path(td) / "ideal.rur"
        in_p.write_text(
            ", ".join(vars_list) + "\n0\n" + ",\n".join(p.replace("**", "^") for p in polys_list) + "\n",
            encoding="utf-8",
        )
        t0 = time.time()
        proc = subprocess.run(
            [MSOLVE_BIN, "-P", "2", "-t", "8", "-f", str(in_p), "-o", str(out_p)],
            capture_output=True, text=True, timeout=timeout,
        )
        dt = time.time() - t0
        txt = out_p.read_text(encoding="utf-8") if out_p.exists() else ""
        return proc.returncode, dt, txt


def sym_reduce_from_local(m, n, cd, id_d):
    pv = cd["primal_verification"]
    U_str, M_mp, lam_mp = pv["U_exact_str"], mp.mpf(pv["M_exact_str"]), mp.mpf(pv["lambda_exact_str"])
    orig_vars = list(id_d["ideal"]["variables"])
    orig_iv = id_d["ideal"]["initial_values"]
    var_mp = {}
    for v in orig_vars:
        if v == "M":
            val = M_mp
        else:
            _, si, sj = v.split("_")
            val = abs(mp.mpf(U_str[int(si)][int(sj)]))
            if float(orig_iv[v]) < 0:
                val = -val
        var_mp[v] = val
    clusters, subs_info = [], {}
    for v in orig_vars:
        if v == "M":
            continue
        val = var_mp[v]
        for rep, rval in clusters:
            if abs(val - rval) < mp.mpf("1e-40"):
                subs_info[v] = (rep, 1)
                break
            if abs(val + rval) < mp.mpf("1e-40"):
                subs_info[v] = (rep, -1)
                break
        else:
            clusters.append((v, val))
            subs_info[v] = (v, 1)
    rep_vars = [r for r, _ in clusters] + ["M"]
    sym_map = {v: sp.Symbol(v) for v in orig_vars}
    rep_syms = [sym_map[v] for v in rep_vars]
    subs_sym = {sym_map[v]: sgn * sym_map[rep] for v, (rep, sgn) in subs_info.items() if v != rep}
    seen, red_polys = set(), []
    for p_str in id_d["ideal"]["polynomials"]:
        e = sp.expand(sp.sympify(p_str, locals=sym_map).subs(subs_sym))
        if e == 0:
            continue
        p_zz = sp.Poly(e, *rep_syms, domain="ZZ").primitive()[1]
        if p_zz.LC() < 0:
            p_zz = -p_zz
        k = tuple(p_zz.terms())
        if k not in seen:
            seen.add(k)
            red_polys.append(str(p_zz.as_expr()))
    return len(orig_vars), len(id_d["ideal"]["polynomials"]), rep_vars, red_polys, {v: var_mp[v] for v in rep_vars}, M_mp, lam_mp


def augment_val_map_for_sat(base_vars, base_mp, aug_vars, aug_polys):
    mp_sat = dict(base_mp)
    sym_all = {v: sp.Symbol(v) for v in aug_vars}
    sub_mp = {sym_all[v]: sp.Float(mp.nstr(base_mp[v], 60), 60) for v in base_vars}
    for v in aug_vars:
        if v in mp_sat:
            continue
        sv = sym_all[v]
        for p_str in aug_polys:
            e = sp.sympify(p_str, locals=sym_all)
            if sv in e.free_symbols:
                sols = sp.solve(e, sv)
                assert len(sols) == 1
                val = mp.mpf(str(sols[0].evalf(60, subs=sub_mp)))
                mp_sat[v] = val
                sub_mp[sv] = sp.Float(mp.nstr(val, 60), 60)
                break
        assert v in mp_sat
    return mp_sat


def extract_from_rur(txt, val_map, M_hint):
    parsed = parse_msolve_rur_text(txt)
    assert parsed[0] == 0
    char, nvars, tot_deg, var_names, lin_form, param_block = parsed[1][:6]
    rur_list = param_block[1]
    rurs = [rur_list] if isinstance(rur_list[0][0], int) else rur_list
    idx_M = var_names.index("M")

    is_trivial_lf = (
        len(lin_form) == 0
        or (len(lin_form) == len(var_names) and all(c == 0 for c in lin_form[:-1]) and lin_form[-1] != 0)
    )
    if is_trivial_lf and idx_M == len(var_names) - 1:
        c_scale = lin_form[-1] if len(lin_form) > 0 else 1
        for lw, _lwp, _param in rurs:
            w_asc = lw[1]
            if c_scale != 1:
                w_asc = [c * (c_scale ** j) for j, c in enumerate(w_asc)]
            picked = flint_pick_irred_factor(flint.fmpz_poly(w_asc), M_hint)
            assert picked is not None
            cM_asc = picked[2]
            M_ex = newton_root_mp(cM_asc, M_hint)
            lam_ex = mp.mpf(1) / (M_ex * M_ex)
            _, _, c_lam = flint_poly_lambda_from_M(cM_asc, lam_ex)
            return c_lam, cM_asc, M_ex, lam_ex, {"recovery_method": "generic_rur_direct", "tot_deg": int(tot_deg)}
        raise RuntimeError("Generic RUR failed")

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
        vM_asc, c_M = param[idx_M][0][1], param[idx_M][1]
        for f_poly, _ in facs:
            if f_poly.degree() == 0:
                continue
            _, f_asc = normalize_fmpz_poly(f_poly)
            for tc in t_cands:
                t_root = newton_root_mp(f_asc, tc, target_dps=220)
                if t_root is None:
                    continue
                with mp.workdps(max(280, needed_dps(q_asc), needed_dps(vM_asc))):
                    q_val = eval_poly_mp(q_asc, t_root)
                    if abs(q_val) < mp.mpf("1e-50"):
                        continue
                    for sgn in (+1, -1):
                        M_cand = sgn * eval_poly_mp(vM_asc, t_root) / (mp.mpf(c_M) * q_val)
                        if abs(M_cand - M_hint) < mp.mpf("1e-25"):
                            matched = (f_poly, f_asc, q_asc, vM_asc, c_M, sgn, M_cand)
                            break
                if matched:
                    break
            if matched:
                break
        if matched:
            break

    assert matched is not None, f"Could not match RUR factor (tot_deg={tot_deg})"
    f_poly, f_asc, q_asc, vM_asc, c_M, sgn, M_ex = matched
    lam_ex = mp.mpf(1) / (M_ex * M_ex)
    cfg_lam = {"mode": "inv_sq", "f_asc": f_asc, "q_asc": q_asc, "v_M_asc": vM_asc, "c_M": c_M, "sgn": sgn}
    c_lam, n_pr = crt_minpoly_adaptive(cfg_lam, lam_ex)
    d_l = len(c_lam) - 1
    if not check_sqrt_in_field_legendre(c_lam, n_primes=15):
        cQ = [0] * (2 * d_l + 1)
        for j, cj in enumerate(c_lam):
            cQ[2 * (d_l - j)] = cj
        _, cM_asc = normalize_fmpz_poly(flint.fmpz_poly(cQ))
    elif d_l <= 200:
        cM_asc = flint_poly_M_from_lambda(c_lam, M_ex)
    else:
        cfg_M = {"mode": "M", "f_asc": f_asc, "q_asc": q_asc, "v_M_asc": vM_asc, "c_M": c_M, "sgn": sgn}
        cM_asc, _ = crt_minpoly_adaptive(cfg_M, M_ex)
    return (
        c_lam, cM_asc, M_ex, lam_ex,
        {"recovery_method": "flint_crt_adaptive", "tot_deg": int(tot_deg), "crt_primes": n_pr, "matched_factor_degree": int(f_poly.degree())},
    )


def update_summary_txt(sum_path, cert_data):
    txt = sum_path.read_text(encoding="utf-8")
    pv = cert_data["primal_verification"]
    pl = cert_data["poly_lambda"]
    pm = cert_data["poly_M"]
    st = cert_data["status"]
    txt = re.sub(
        r"^Status\s*:.*$",
        f"Status        : {st} (local_certified=True)",
        txt, count=1, flags=re.MULTILINE,
    )
    pk_str = pv.get("minpoly_lambda_rel_residual") or pv.get("minpoly_lambda_residual")
    res_line = f"Residuals         : stiefel={pv['stiefel_max_residual']}, poly_k_rel={pk_str}"
    if re.search(r"^Residuals\s*:", txt, flags=re.MULTILINE):
        txt = re.sub(r"^Residuals\s*:.*$", res_line, txt, count=1, flags=re.MULTILINE)
    else:
        txt = re.sub(r"^(M\s*=.*)$", r"\1\n" + res_line, txt, count=1, flags=re.MULTILINE)
    txt = re.sub(r"\nP_lambda\(k\)[\s\S]*?(?=\nNotes:|\Z)", "\n", txt)

    def _prev(s):
        return s if len(s) <= 18000 else f"{s[:220]} ... [truncated; {len(s)} chars total] ... {s[-120:]}"

    poly_block = (
        f"\nP_lambda(k) [deg {pl['degree']}, irred=True]:\n"
        f"  SymPy      : {_prev(pl['expr_sympy'])}\n"
        f"  Mathematica: {_prev(pl['expr_mathematica'])}\n\n"
        f"P_M(M)      [deg {pm['degree']}, irred=True]:\n"
        f"  SymPy      : {_prev(pm['expr_sympy'])}\n"
        f"  Mathematica: {_prev(pm['expr_mathematica'])}\n"
    )
    if "\nNotes:" in txt:
        txt = txt.replace("\nNotes:", poly_block + "\nNotes:", 1)
    else:
        txt = txt.rstrip() + "\n" + poly_block
    sum_path.write_text(txt, encoding="utf-8")


def certify_and_persist(m, n, c_lam, cM_asc, M_ex, lam_ex, backend_info, deriv_note):
    tag = f"{m:03d}_{n:03d}"
    wdir = LOCAL / f"rupert_{tag}"
    ideal_data = json.load((wdir / f"ideal_{tag}.json").open(encoding="utf-8"))
    cert_old = json.load((wdir / f"cert_{tag}.json").open(encoding="utf-8"))
    lam_old = mp.mpf(cert_old["primal_verification"]["lambda_exact_str"])
    assert abs(lam_ex - lam_old) < mp.mpf("1e-45"), f"Root mismatch on ({m},{n}): {abs(lam_ex - lam_old)}"

    with mp.workdps(120):
        eps = mp.mpf("1e-25")
        root_iso = {
            "M_interval": [mp.nstr(M_ex - eps, 28), mp.nstr(M_ex + eps, 28)],
            "lambda_interval": [mp.nstr(lam_ex - eps, 28), mp.nstr(lam_ex + eps, 28)],
            "M_decimal_str": mp.nstr(M_ex, 35),
            "lambda_decimal_str": mp.nstr(lam_ex, 35),
        }

    elim_data = {
        "m": m,
        "n": n,
        "status": "EXACT_ALGEBRAIC_UNVERIFIED",
        "assumptions": {
            "symmetry_reduced": False,
            "imposed_equalities": [],
            "derivation_note": deriv_note,
        },
        "backend": backend_info,
        "poly_M": format_poly_block_from_asc(cM_asc, "M", verify_irred=False),
        "poly_lambda": format_poly_block_from_asc(c_lam, "k", verify_irred=False),
        "root_isolation": root_iso,
    }
    for k_copy in ("active_rows", "inactive_rows", "zero_entries", "sign_matrix", "geometry", "ideal"):
        if k_copy in ideal_data:
            elim_data[k_copy] = ideal_data[k_copy]

    elim_bytes = (json.dumps(elim_data, indent=2) + "\n").encode("utf-8")
    proc = subprocess.run([sys.executable, str(_Path(__file__).resolve().parent.parent / "certify.py"), "--dps", "100"], input=elim_bytes, capture_output=True)
    if proc.returncode != 0:
        raise RuntimeError(f"certify.py failed on ({m},{n}):\n{proc.stderr.decode('utf-8', errors='replace')}")

    cert_new = json.loads(proc.stdout.decode("utf-8"))
    pv = cert_new["primal_verification"]
    assert cert_new["local_optimality_certified"] is True
    assert cert_new["status"] in ("EXACT_GLOBAL_PROVEN", "EXACT_LOCAL_CERTIFIED")
    assert cert_new["theorem2_3_second_order"]["certification_type"] == "REGIME_A_SHARP_VERTEX"
    assert mp.mpf(pv["minpoly_lambda_rel_residual"]) < mp.mpf("1e-80")
    assert mp.mpf(pv["minpoly_M_rel_residual"]) < mp.mpf("1e-80")

    (wdir / f"elim_{tag}.json").write_bytes(elim_bytes)
    (wdir / f"cert_{tag}.json").write_text(json.dumps(cert_new, indent=2) + "\n", encoding="utf-8")
    sum_p = wdir / f"summary_{tag}.txt"
    if sum_p.exists():
        update_summary_txt(sum_p, cert_new)
    return cert_new


def try_tier1_analytic(m, n, q, r, M_mp, lam_mp):
    delta_mp = lam_mp - q
    g = math.gcd(m, n)

    if r == 0:
        c_lam = [-q, 1]
        cM_asc = flint_poly_M_from_lambda(c_lam, M_mp)
        lam_ex = mp.mpf(q)
        return ("Pure", c_lam, cM_asc, mp.mpf(1) / mp.sqrt(lam_ex), lam_ex, {"name": "analytic_trace_bound"})

    if g > 1:
        m0, n0 = m // g, n // g
        cd0_p = LOCAL / f"rupert_{m0:03d}_{n0:03d}" / f"cert_{m0:03d}_{n0:03d}.json"
        cd0 = json.load(cd0_p.open(encoding="utf-8"))
        if cd0.get("poly_lambda"):
            lam0 = mp.mpf(cd0["primal_verification"]["lambda_exact_str"])
            if abs(lam_mp - lam0) < mp.mpf("1e-45"):
                c_lam = [int(c) for c in cd0["poly_lambda"]["coeffs_asc"]]
                cM_asc = [int(c) for c in cd0["poly_M"]["coeffs_asc"]]
                M_ex = newton_root_mp(cM_asc, M_mp, target_dps=90)
                return (f"DirectSum({m0},{n0})^{g}", c_lam, cM_asc, M_ex, mp.mpf(1) / (M_ex * M_ex), {"name": "direct_sum_lift", "source": f"({m0},{n0})^{g}"})

    # HubStar(m, r = m - 1)
    if r == m - 1:
        fp_d = flint.fmpz_poly([(m - 1) ** 2, -2 * (m - 1) * (m + 2), (m - 2) ** 2])
        picked = flint_pick_irred_factor(fp_d, delta_mp)
        if picked is not None:
            _, c_lam = flint_shift_poly(picked[2], -q)
            lam_ex = newton_root_mp(c_lam, lam_mp)
            if lam_ex is not None and abs(lam_ex - lam_mp) < mp.mpf("1e-45"):
                M_ex = mp.mpf(1) / mp.sqrt(lam_ex)
                return (f"HubStar({m})", c_lam, flint_poly_M_from_lambda(c_lam, M_ex), M_ex, lam_ex, {"name": "analytic_hubstar"})

    # Odd2m2(m, r = m - 2, q = 1)
    if m % 2 == 1 and q == 1 and r == m - 2:
        fp_l = flint.fmpz_poly([4 * (4 * m - 7) ** 2, -4 * (16 * m * m - 72 * m + 109), (4 * m - 19) ** 2])
        picked = flint_pick_irred_factor(fp_l, lam_mp)
        if picked is not None:
            c_lam = picked[2]
            lam_ex = newton_root_mp(c_lam, lam_mp)
            if lam_ex is not None and abs(lam_ex - lam_mp) < mp.mpf("1e-45"):
                M_ex = mp.mpf(1) / mp.sqrt(lam_ex)
                return (f"Odd2m2({m})", c_lam, flint_poly_M_from_lambda(c_lam, M_ex), M_ex, lam_ex, {"name": "analytic_odd2m2"})

    # Spider(2k + 1, r = k, q >= 3)
    if m % 2 == 1 and r == (m - 1) // 2 and q >= 3:
        k = (m - 1) // 2
        base = flint.fmpz_poly([k * k, -2 * k * (4 * k + 3), 1])
        fp_d = base * base - flint.fmpz_poly([0, 0, 256 * (k ** 3)])
        picked = flint_pick_irred_factor(fp_d, delta_mp)
        if picked is not None:
            _, c_lam = flint_shift_poly(picked[2], -q)
            lam_ex = newton_root_mp(c_lam, lam_mp)
            if lam_ex is not None and abs(lam_ex - lam_mp) < mp.mpf("1e-45"):
                M_ex = mp.mpf(1) / mp.sqrt(lam_ex)
                return (f"Spider({m},k={k})", c_lam, flint_poly_M_from_lambda(c_lam, M_ex), M_ex, lam_ex, {"name": "analytic_spider"})

    return None


def main():
    t_start = time.time()

    # Refresh summary_008_041.txt if needed
    p841_c = LOCAL / "rupert_008_041" / "cert_008_041.json"
    p841_s = LOCAL / "rupert_008_041" / "summary_008_041.txt"
    if p841_c.exists() and p841_s.exists():
        cd841 = json.load(p841_c.open(encoding="utf-8"))
        if cd841.get("poly_lambda") and "EXACT_LOCAL_CERTIFIED" not in p841_s.read_text(encoding="utf-8"):
            update_summary_txt(p841_s, cd841)

    print("=== 1. Scanning m = 9..13 (195 pairs): Tier-1 Analytic/DirectSum + Symmetry Reductions ===", flush=True)
    tier1_jobs = []
    coprime_queue = []
    already_solved = 0

    for m in range(9, 14):
        for n in range(m + 1, 51):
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

            t1 = try_tier1_analytic(m, n, q, r, M_mp, lam_mp)
            if t1 is not None:
                lbl, c_lam, cM_asc, M_ex, lam_ex, b_info = t1
                tier1_jobs.append((m, n, c_lam, cM_asc, M_ex, lam_ex, b_info, f"Tier-1 {lbl}; verified unreduced in certify.py.", lbl))
            else:
                id_d = json.load((wdir / f"ideal_{tag}.json").open(encoding="utf-8"))
                ov, oe, rv, rp, rmp, M_mp, lam_mp = sym_reduce_from_local(m, n, cd, id_d)
                coprime_queue.append((len(rv), m, n, q, r, ov, oe, rv, rp, rmp, M_mp, lam_mp))

    print(f"Found {already_solved} already solved, {len(tier1_jobs)} Tier-1 instant closures, {len(coprime_queue)} remaining coprime pairs.", flush=True)

    # Certify all Tier-1 jobs in parallel
    t1_t0 = time.time()
    tier1_ok = 0
    if tier1_jobs:
        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = {ex.submit(certify_and_persist, *job[:8]): job for job in tier1_jobs}
            for fut in as_completed(futs):
                job = futs[fut]
                cd_new = fut.result()
                tier1_ok += 1
        print(f"Certified & persisted {tier1_ok}/{len(tier1_jobs)} Tier-1 pairs in {time.time() - t1_t0:.2f}s.", flush=True)

    # Print reduced-variable histogram of the remaining coprime queue
    rv_hist = Counter(item[0] for item in coprime_queue)
    print(f"\nRemaining coprime reduced-var distribution: {dict(sorted(rv_hist.items()))}", flush=True)

    # Tier 2: Solve coprime pairs sorted by reduced variable count (with shift-invariance reuse!)
    print("\n=== 2. Tier-2 msolve + FLINT Sweep (red_vars <= 15, sorted by size, shift-reuse enabled) ===", flush=True)
    coprime_queue.sort(key=lambda item: (item[0], item[1], item[2]))
    solved_deltas_by_mr = defaultdict(list)  # (m, r) -> list of (delta_mp, cd_asc)
    tier2_to_certify = []
    open_list = []

    for n_rv, m, n, q, r, ov, oe, rv, rp, rmp, M_mp, lam_mp in coprime_queue:
        delta_mp = lam_mp - q

        # Check shift-invariance reuse against already solved same-(m, r) pairs
        reused = None
        for d_prev, cd_prev in solved_deltas_by_mr[(m, r)]:
            if abs(delta_mp - d_prev) < mp.mpf("1e-45"):
                reused = cd_prev
                break
        if reused is not None:
            _, c_lam = flint_shift_poly(reused, -q)
            lam_ex = newton_root_mp(c_lam, lam_mp)
            M_ex = mp.mpf(1) / mp.sqrt(lam_ex)
            cM_asc = flint_poly_M_from_lambda(c_lam, M_ex)
            print(f"  [SHIFT-REUSE] ({m:2d},{n:2d}) [q={q},r={r:2d}] {n_rv:2d}v -> deg_k={len(c_lam)-1:3d}, deg_M={len(cM_asc)-1:3d}", flush=True)
            tier2_to_certify.append((m, n, c_lam, cM_asc, M_ex, lam_ex, {"name": "shift_invariant_lift"}, f"Shift-invariant lift on ({m}, r={r}); verified unreduced in certify.py."))
            continue

        if n_rv > 15:
            open_list.append((m, n, q, r, n_rv, len(rp), "skipped (>15v)"))
            continue

        to_s = 15 if n_rv <= 11 else 10
        t_p0 = time.time()
        solved_rec = None
        fail_reason = None
        try:
            rc, dt_ms, txt = run_raw_msolve(rv, rp, timeout=to_s)
            lbl_used, v_used, p_used, mp_used = "raw", rv, rp, rmp
            if rc == 0 and txt.lstrip().startswith("[1,"):
                init_f = {k: float(v) for k, v in rmp.items()}
                ladder = el._build_saturation_ladder(rv, rp, float(M_mp), init_f, m=m, n=n)
                sat_item = next((it for it in ladder if it[0] == f"sat_M_and_pure_{q}"), ladder[1])
                lbl_used, v_used, p_used, _ = sat_item
                mp_used = augment_val_map_for_sat(rv, rmp, v_used, p_used)
                rc, dt_ms, txt = run_raw_msolve(v_used, p_used, timeout=to_s)

            if rc == 0 and txt.lstrip().startswith("[0,"):
                c_lam, cM_asc, M_ex, lam_ex, meta = extract_from_rur(txt, mp_used, M_mp)
                meta["sat"] = lbl_used
                meta["msolve_sec"] = round(dt_ms, 3)
                meta["name"] = "msolve_sym_flint"
                _, cd_asc = flint_shift_poly(c_lam, q)
                hd = max(len(str(abs(c))) for c in cd_asc if c != 0)
                solved_deltas_by_mr[(m, r)].append((lam_ex - q, cd_asc))
                solved_rec = (m, n, c_lam, cM_asc, M_ex, lam_ex, meta, f"Solved via msolve ({lbl_used}) + FLINT from {n_rv}v reduced ideal; verified unreduced in certify.py.")
                print(
                    f"  [SOLVED     ] ({m:2d},{n:2d}) [q={q},r={r:2d}] {n_rv:2d}v/{len(rp):2d}e [{lbl_used:<16s}] -> "
                    f"deg_k={len(c_lam)-1:3d}, deg_M={len(cM_asc)-1:3d}, h_D={hd:3d}d ({time.time() - t_p0:.2f}s)",
                    flush=True,
                )
            else:
                fail_reason = f"rc={rc} head={txt[:28].replace(chr(10),' ')}"
        except subprocess.TimeoutExpired:
            fail_reason = f"TIMEOUT >{to_s}s"
        except Exception as exc:
            fail_reason = f"ERR: {exc}"

        if solved_rec is not None:
            tier2_to_certify.append(solved_rec)
        else:
            open_list.append((m, n, q, r, n_rv, len(rp), fail_reason))
            print(f"  [OPEN       ] ({m:2d},{n:2d}) [q={q},r={r:2d}] {n_rv:2d}v/{len(rp):2d}e : {fail_reason}", flush=True)

    # Certify all Tier-2 jobs in parallel
    if tier2_to_certify:
        t2_t0 = time.time()
        with ThreadPoolExecutor(max_workers=6) as ex:
            futs = {ex.submit(certify_and_persist, *job): (job[0], job[1]) for job in tier2_to_certify}
            for fut in as_completed(futs):
                fut.result()
        print(f"\nCertified & persisted {len(tier2_to_certify)} Tier-2 coprime pairs in {time.time() - t2_t0:.2f}s.", flush=True)

    # Summary by m (m=1..13)
    print("\n=== 3. Exact Minimal Polynomial Coverage Summary (1 <= m <= 13, m < n <= 50) ===", flush=True)
    tot_all, tot_ok = 0, 0
    for m in range(1, 14):
        n_m = 50 - m
        ok_m = 0
        g_m = 0
        open_m = []
        max_d = 0
        for n in range(m + 1, 51):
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
        pct = 100.0 * ok_m / n_m
        print(f"  m={m:2d}: {ok_m:2d}/{n_m:2d} ({pct:5.1f}%) | global={g_m:2d}, max_deg={max_d:4d} | open({len(open_m):2d})={open_m}", flush=True)
    print(f"  TOTAL m=1..13: {tot_ok}/{tot_all} ({100.0 * tot_ok / tot_all:.1f}%) in {time.time() - t_start:.1f}s", flush=True)

    if open_list:
        print("\n=== 4. Remaining Open Pairs in m = 9..13 (sorted by red_vars) ===", flush=True)
        for m, n, q, r, n_rv, n_rp, reason in sorted(open_list, key=lambda x: (x[4], x[0], x[1])):
            print(f"  ({m:2d},{n:2d}) [q={q}, r={r:2d}] {n_rv:2d}v/{n_rp:2d}e : {reason}", flush=True)


if __name__ == "__main__":
    main()
