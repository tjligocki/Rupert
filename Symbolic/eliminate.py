#!/usr/bin/env python3
"""
eliminate.py — Exact symbolic elimination (and optional high-precision PSLQ
discovery) for the Generalized Prince Rupert Problem.

Reads build_ideal.py (or solve_stratum.py) JSON from stdin (or --in FILE),
eliminates all variables except M using one of four backends:
  - sympy   : exact grevlex Groebner basis + FGLM (or lex fallback) over Q
  - msolve  : exact rational parametrization via `msolve -P 2` over Q
              (uses exact univariate factorization + number-field Krylov
              minimal-polynomial recovery whenever msolve introduces a
              separating linear form, plus an exact zero-assumption
              Rabinowitsch saturation ladder when spurious boundary components
              make the raw ideal positive-dimensional)
  - wolfram : exact GroebnerBasis elimination via `wolframscript` over Q
  - pslq    : arbitrary-precision mpmath Newton polishing + PSLQ (CONJECTURED_PSLQ)

Factors the resulting univariate polynomial over Q, selects the unique
irreducible factor matching M_float, derives the primitive irreducible minimal
polynomials P_M(M) and P_lambda(k) (where k = 1/M^2), isolates roots to high
precision, and emits JSON on stdout with exact base-10 string coefficients.

Strict provenance rules:
  - Never silently falls back to pslq if an exact backend fails or is missing.
  - Exact backends emit status = "EXACT_ALGEBRAIC_UNVERIFIED" (to be certified
    locally by certify.py).
  - PSLQ emits status = "CONJECTURED_PSLQ" regardless of numerical precision.
"""

import argparse
from collections import Counter
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

import mpmath as mp
import sympy as sp
from sympy.polys.fglmtools import matrix_fglm
from sympy.polys.orderings import grevlex, lex
from sympy.polys.rings import ring

# Allow arbitrarily large integer coefficients in string serialization (Python 3.11+)
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


class _PositiveDimIdealError(RuntimeError):
    """Raised when msolve reports dim_flag > 0 (positive-dimensional ideal)."""


# ---------------------------------------------------------------------------
# Polynomial normalization, root selection, and P_M <-> P_lambda conversion
# ---------------------------------------------------------------------------

def _primitive_positive_poly(expr, sym):
    """Return primitive integer Poly in sym over Z with positive leading coefficient."""
    p_qq = sp.Poly(sp.expand(sp.cancel(expr)), sym, domain=sp.QQ)
    if p_qq.is_zero:
        raise ValueError(f"Zero polynomial encountered for {sym}.")
    _, p_zz = p_qq.clear_denoms(convert=True)
    _, p_prim = p_zz.primitive()
    if p_prim.LC() < 0:
        p_prim = -p_prim
    return p_prim


def _coeffs_asc_strings(poly_zz):
    """Return exact base-10 integer coefficient strings in ascending power order."""
    desc = poly_zz.all_coeffs()
    return [str(int(c)) for c in reversed(desc)]


def _poly_eval_mp(coeffs_asc_ints, x):
    """Horner evaluation of ascending-order integer polynomial at mpmath value x."""
    acc = mp.mpf(0)
    for c in reversed(coeffs_asc_ints):
        acc = acc * x + c
    return acc


def _poly_deriv_eval_mp(coeffs_asc_ints, x):
    """Horner evaluation of derivative of ascending-order integer polynomial at x."""
    acc = mp.mpf(0)
    d = len(coeffs_asc_ints) - 1
    for k in range(d, 0, -1):
        acc = acc * x + k * coeffs_asc_ints[k]
    return acc


def _mp_least_squares(A, b):
    """
    Solve min ||A x - b||_2 at full mpmath precision without relying on
    mp.qr_solve (which fails on sparse rectangular Jacobians).
    """
    r, c = A.rows, A.cols
    if r == c:
        try:
            return mp.lu_solve(A, b)
        except Exception:
            pass

    Q = A.copy()
    R = mp.zeros(c, c)
    ok = True
    nrm_floor = mp.mpf(10) ** (-(mp.mp.dps - 10))
    for j in range(c):
        for _ in range(2):
            for i in range(j):
                dot = mp.fsum(Q[k, i] * Q[k, j] for k in range(r))
                R[i, j] += dot
                if dot != 0:
                    for k in range(r):
                        Q[k, j] -= dot * Q[k, i]
        nrm = mp.sqrt(mp.fsum(Q[k, j] ** 2 for k in range(r)))
        if nrm <= nrm_floor:
            ok = False
            break
        R[j, j] = nrm
        inv_nrm = mp.mpf(1) / nrm
        for k in range(r):
            Q[k, j] *= inv_nrm

    if ok:
        rhs = Q.T * b
        x = mp.zeros(c, 1)
        for j in range(c - 1, -1, -1):
            s = rhs[j] - mp.fsum(R[j, k] * x[k] for k in range(j + 1, c))
            x[j] = s / R[j, j]
        return x

    G = A.T * A
    eigs, V = mp.eigsy(G)
    max_ev = max((abs(ev) for ev in eigs), default=mp.mpf(0))
    tol_ev = max_ev * (mp.mpf(10) ** (-(mp.mp.dps - 15))) if max_ev > 0 else mp.mpf(0)
    Vt_rhs = V.T * (A.T * b)
    z = mp.zeros(c, 1)
    for k in range(c):
        if eigs[k] > tol_ev:
            z[k] = Vt_rhs[k] / eigs[k]
    return V * z


def _newton_root_1d(coeffs_asc_ints, x0_float, dps=60):
    """
    Polish a real root of a univariate integer polynomial near x0_float via
    Newton's method. Automatically scales working precision to accommodate
    large integer coefficients and checks a scale-invariant residual.
    """
    max_c = max((abs(int(c)) for c in coeffs_asc_ints), default=1)
    coeff_digits = len(str(max_c)) if max_c > 0 else 1
    work_dps = max(dps + 30, coeff_digits + dps + 20)

    with mp.workdps(work_dps):
        x = mp.mpf(repr(float(x0_float)))
        last_step = mp.inf
        for _ in range(100):
            fx = _poly_eval_mp(coeffs_asc_ints, x)
            dfx = _poly_deriv_eval_mp(coeffs_asc_ints, x)
            if dfx == 0:
                return None, None
            step = fx / dfx
            last_step = abs(step)
            x = x - step
            if last_step < mp.mpf(10) ** (-(dps + 8)):
                break
        fx = _poly_eval_mp(coeffs_asc_ints, x)
        dfx = _poly_deriv_eval_mp(coeffs_asc_ints, x)
        res = abs(fx)
        scale = max(mp.mpf(1), abs(dfx))
        tol = mp.mpf(10) ** (-(dps - 5))
        if last_step > tol or res > scale * tol:
            return None, None
        return x, res


def _select_matching_factor(poly_expr, sym, target_float, root_tol=1e-4, isolate_dps=50):
    """
    Factor poly_expr over Q into irreducible factors in Z[sym], and select the
    unique irreducible factor having a real root closest to target_float within root_tol.
    """
    p_zz = _primitive_positive_poly(poly_expr, sym)
    _, factors = p_zz.factor_list()

    matches = []
    for fac_p, _mult in factors:
        if fac_p.degree() < 1:
            continue
        _, fac_poly = fac_p.primitive()
        if fac_poly.LC() < 0:
            fac_poly = -fac_poly
        coeffs_asc = [int(c) for c in reversed(fac_poly.all_coeffs())]

        best_dist = None
        best_root = None

        r_newton, _ = _newton_root_1d(coeffs_asc, target_float, dps=isolate_dps)
        if r_newton is not None:
            dist = abs(float(r_newton) - target_float)
            if dist <= root_tol:
                best_dist = dist
                best_root = r_newton

        if best_root is None:
            for rr in sp.real_roots(fac_poly.as_expr(), sym):
                r_val = float(rr.evalf(25))
                dist = abs(r_val - target_float)
                if dist <= root_tol and (best_dist is None or dist < best_dist):
                    r_hi, _ = _newton_root_1d(coeffs_asc, r_val, dps=isolate_dps)
                    if r_hi is not None:
                        best_dist = dist
                        best_root = r_hi

        if best_root is not None:
            matches.append((best_dist, fac_poly, best_root))

    if not matches:
        raise ValueError(
            f"No irreducible factor of degree-{p_zz.degree()} polynomial has a real root "
            f"within tol={root_tol:.1e} of target {target_float:.12f}."
        )

    matches.sort(key=lambda t: t[0])
    if len(matches) > 1 and matches[1][0] < 10.0 * max(matches[0][0], 1e-12):
        raise ValueError(
            f"Ambiguous root match near {target_float:.12f}: "
            f"best distances {matches[0][0]:.3e} and {matches[1][0]:.3e}."
        )

    return matches[0][1], matches[0][2]


def _derive_poly_lambda_from_poly_M(poly_M_zz, M_sym, M_exact, isolate_dps=50):
    """
    Given primitive irreducible P_M(M) over Z, compute primitive irreducible
    P_lambda(k) over Z where k = 1 / M^2.
    """
    k_sym = sp.Symbol("k")
    expr_M = poly_M_zz.as_expr()
    d = poly_M_zz.degree()

    if sp.expand(expr_M.subs(M_sym, -M_sym) - expr_M) == 0:
        even_expr = expr_M
        deg_k = d // 2
    else:
        even_expr = sp.expand(expr_M * expr_M.subs(M_sym, -M_sym))
        deg_k = d

    even_poly = sp.Poly(even_expr, M_sym, domain=sp.ZZ)
    k_expr = sp.Integer(0)
    for (power,), coeff in even_poly.terms():
        if power % 2 != 0:
            raise RuntimeError("Internal error: odd power remained in even symmetrization.")
        j = power // 2
        k_expr += int(coeff) * (k_sym ** (deg_k - j))

    lam_target = float(mp.mpf(1) / (M_exact ** 2))
    poly_lam_zz, lam_exact = _select_matching_factor(
        k_expr, k_sym, lam_target, root_tol=1e-4, isolate_dps=isolate_dps
    )
    return poly_lam_zz, lam_exact


def _derive_poly_M_from_poly_lambda(poly_lam_zz, k_sym, M_exact, isolate_dps=50):
    """
    Given primitive irreducible P_lambda(k) over Z (k = 1/M^2), compute primitive
    irreducible P_M(M) over Z by factoring M^(2d) * P_lambda(1/M^2).
    """
    M_sym = sp.Symbol("M")
    d = poly_lam_zz.degree()
    M_expr = sp.Integer(0)
    for (j,), coeff in poly_lam_zz.terms():
        M_expr += int(coeff) * (M_sym ** (2 * (d - j)))

    poly_M_zz, M_root = _select_matching_factor(
        M_expr, M_sym, float(M_exact), root_tol=1e-4, isolate_dps=isolate_dps
    )
    return poly_M_zz, M_root


def _format_poly_block(poly_zz, var_name):
    """Format a primitive irreducible integer polynomial into the JSON schema block."""
    expr = poly_zz.as_expr()
    sym = poly_zz.gen
    target_sym = sp.Symbol(var_name)
    expr_named = expr.subs(sym, target_sym)
    expr_sympy = str(expr_named)
    expr_mma = expr_sympy.replace("**", "^")
    return {
        "variable": var_name,
        "degree": int(poly_zz.degree()),
        "irreducible": bool(poly_zz.is_irreducible),
        "coeffs_asc": _coeffs_asc_strings(poly_zz),
        "expr_sympy": expr_sympy,
        "expr_mathematica": expr_mma,
    }


def _decimal_interval(mp_val, digits=25):
    """Construct a tight [lo, hi] decimal isolating interval string around mp_val."""
    with mp.workdps(digits + 25):
        scale = mp.mpf(10) ** (-digits)
        lo = mp_val - scale
        hi = mp_val + scale
        return [mp.nstr(lo, digits + 2), mp.nstr(hi, digits + 2)]


# ---------------------------------------------------------------------------
# Backend 1: SymPy (exact grevlex + FGLM, with direct lex fallback)
# ---------------------------------------------------------------------------

def solve_sympy(variables, polys, M_float):
    syms = [sp.Symbol(v) for v in variables]
    M_sym = syms[-1]
    exprs = [sp.sympify(p) for p in polys]

    print(
        f"[eliminate:sympy] Computing grevlex Groebner basis ({len(syms)} vars, {len(exprs)} eqs)...",
        file=sys.stderr,
        flush=True,
    )
    gb_gr = sp.groebner(exprs, *syms, order="grevlex")
    if list(gb_gr) == [1]:
        raise RuntimeError("Ideal is unit ideal <1> (inconsistent polynomial system).")

    univ_polys = []
    if gb_gr.is_zero_dimensional:
        print(
            "[eliminate:sympy] Ideal is 0-dimensional; running exact FGLM -> lex...",
            file=sys.stderr,
            flush=True,
        )
        R, *_ = ring(syms, sp.QQ, order=grevlex)
        G_ring = [R.from_expr(g) for g in gb_gr]
        G_lex = matrix_fglm(G_ring, R, lex)
        for g in G_lex:
            e = g.as_expr()
            if e != 0 and e.free_symbols <= {M_sym}:
                univ_polys.append(e)
    else:
        print(
            "[eliminate:sympy] Ideal is positive-dimensional; computing direct lex Groebner basis...",
            file=sys.stderr,
            flush=True,
        )
        gb_lex = sp.groebner(exprs, *syms, order="lex")
        for g in gb_lex:
            if g != 0 and g.free_symbols <= {M_sym}:
                univ_polys.append(g)

    if not univ_polys:
        raise RuntimeError(
            "Elimination ideal in M is {0}: M is not algebraically constrained by this ideal."
        )

    p_acc = _primitive_positive_poly(univ_polys[0], M_sym)
    for u in univ_polys[1:]:
        p_acc = sp.gcd(p_acc, _primitive_positive_poly(u, M_sym))

    meta = {"name": "sympy", "version": sp.__version__, "zero_dimensional": bool(gb_gr.is_zero_dimensional)}
    return p_acc.as_expr(), M_sym, meta


# ---------------------------------------------------------------------------
# Backend 2: msolve (exact rational parametrization via `msolve -P 2`)
# ---------------------------------------------------------------------------

_MSOLVE_TOK_RE = re.compile(
    r"\s*(?:(#[^\n]*)|(\[|\]|,|:)|'([^']*)'|(-?\d+/\d+|-?\d+))"
)


def parse_msolve_output(text):
    """
    Safe recursive-descent parser for msolve -P 2 output over Q.
    Handles comments (#...), trailing Maple colon ':', nested lists,
    single-quoted variable strings, arbitrary-precision integers, and fractions.
    """
    text = text.strip()
    tokens = []
    pos = 0
    n = len(text)
    while pos < n:
        m = _MSOLVE_TOK_RE.match(text, pos)
        if not m:
            snippet = text[pos : pos + 40].replace("\n", "\\n")
            raise ValueError(f"Unexpected token in msolve output near pos {pos}: {snippet!r}")
        pos = m.end()
        comment, punct, qstr, num = m.groups()
        if comment is not None:
            continue
        if punct == ":":
            continue
        if punct is not None:
            tokens.append(("P", punct))
        elif qstr is not None:
            tokens.append(("S", qstr))
        elif num is not None:
            if "/" in num:
                tokens.append(("F", Fraction(num)))
            else:
                tokens.append(("I", int(num)))

    idx = 0

    def parse_val():
        nonlocal idx
        if idx >= len(tokens):
            raise ValueError("Unexpected end of msolve output.")
        kind, val = tokens[idx]
        if kind == "P" and val == "[":
            idx += 1
            items = []
            if idx < len(tokens) and tokens[idx] == ("P", "]"):
                idx += 1
                return items
            while True:
                items.append(parse_val())
                if idx >= len(tokens):
                    raise ValueError("Unterminated '[' in msolve output.")
                if tokens[idx] == ("P", ","):
                    idx += 1
                    continue
                if tokens[idx] == ("P", "]"):
                    idx += 1
                    return items
                raise ValueError(f"Expected ',' or ']' in msolve list, got {tokens[idx]}.")
        elif kind in ("I", "F", "S"):
            idx += 1
            return val
        else:
            raise ValueError(f"Unexpected token {tokens[idx]} in msolve output.")

    return parse_val()


def _poly_from_msolve_pair_zz(pair, sym):
    """
    Convert msolve [deg, [c_0, c_1, ..., c_d]] directly into (Poly_ZZ, coeffs_asc_ints)
    without intermediate symbolic expression expansion.
    """
    deg, coeffs = pair
    if len(coeffs) != deg + 1:
        raise ValueError(f"msolve polynomial length {len(coeffs)} != deg+1 ({deg + 1}).")
    asc_ints = [int(c) for c in coeffs]
    poly_zz = sp.Poly.from_list(list(reversed(asc_ints)), sym, domain=sp.ZZ)
    return poly_zz, asc_ints


def _univariate_from_msolve_pair(pair, sym):
    """Convert msolve [deg, [c_0, c_1, ..., c_d]] into a SymPy expression in sym."""
    poly_zz, _ = _poly_from_msolve_pair_zz(pair, sym)
    return poly_zz.as_expr()


def _t_hints_from_lin_form(lin_form, var_names, init_vals):
    """
    Generate candidate numerical values for msolve's separating coordinate t
    using lin_form and init_vals (covering standard msolve linear-form layouts).
    """
    if not init_vals or not lin_form:
        return []
    orig_vars = [v for v in var_names if v in init_vals]
    n_orig = len(orig_vars)
    if n_orig == 0:
        return []

    hints = []
    lf_ints = [int(c) for c in lin_form]

    if len(lf_ints) == n_orig:
        s = sum(lf_ints[i] * float(init_vals[orig_vars[i]]) for i in range(n_orig))
        hints.extend([s, -s])
    elif len(lf_ints) == n_orig + 1:
        s1 = sum(lf_ints[i] * float(init_vals[orig_vars[i]]) for i in range(n_orig))
        if lf_ints[-1] != 0:
            hints.extend([s1 / lf_ints[-1], -s1 / lf_ints[-1]])
        hints.extend([s1, -s1])
        s2 = sum(lf_ints[i + 1] * float(init_vals[orig_vars[i]]) for i in range(n_orig))
        if lf_ints[0] != 0:
            hints.extend([s2 / lf_ints[0], -s2 / lf_ints[0]])

    uniq = []
    for h in hints:
        if math.isfinite(h) and all(abs(h - u) > 1e-10 for u in uniq):
            uniq.append(h)
    return uniq


def _eval_rur_coord_mp(t_mp, v_asc, q_asc, c_denom, sign_val):
    """Evaluate x(t) = -sign_val * v(t) / (c_denom * q(t)) at mpmath value t_mp."""
    q_val = _poly_eval_mp(q_asc, t_mp)
    if q_val == 0:
        return None
    v_val = _poly_eval_mp(v_asc, t_mp)
    return (-sign_val * v_val) / (mp.mpf(int(c_denom)) * q_val)


def _rur_max_init_err(t_mp, param_asc, var_names, q_asc, sign_val, init_vals):
    """Compute max |x_i(t) - init_vals[x_i]| across all coordinates present in init_vals."""
    if not init_vals:
        return None
    max_err = 0.0
    checked = 0
    for i, (v_asc, c_den) in enumerate(param_asc):
        if i >= len(var_names):
            break
        vname = var_names[i]
        if vname not in init_vals:
            continue
        x_val = _eval_rur_coord_mp(t_mp, v_asc, q_asc, c_den, sign_val)
        if x_val is None:
            return float("inf")
        err = abs(float(x_val) - float(init_vals[vname]))
        if err > max_err:
            max_err = err
        checked += 1
    return max_err if checked > 0 else None


def _all_real_roots_factor_mp(fac_zz, fac_asc, t_sym, polish_dps=50):
    """
    Isolate all real roots of an irreducible integer factor fac_zz, using
    coefficient-scaled mpmath.polyroots with exact SymPy Sturm fallback.
    """
    d = fac_zz.degree()
    if d == 0:
        return []
    if d == 1:
        r0 = -mp.mpf(fac_asc[0]) / mp.mpf(fac_asc[1])
        return [r0]

    max_c = max(abs(c) for c in fac_asc)
    coeff_digits = len(str(max_c)) if max_c > 0 else 1
    work_dps = max(80, coeff_digits + 50)

    raw_reals = []
    with mp.workdps(work_dps):
        scale = mp.mpf(max_c)
        desc_scaled = [mp.mpf(c) / scale for c in reversed(fac_asc)]
        try:
            roots = mp.polyroots(desc_scaled, maxsteps=300, extraprec=60)
            for r in roots:
                if abs(r.imag) <= mp.mpf("1e-10"):
                    raw_reals.append(float(r.real))
        except Exception:
            for rr in sp.real_roots(fac_zz.as_expr(), t_sym):
                raw_reals.append(float(rr.evalf(25)))

    polished = []
    for r0 in raw_reals:
        r_hi, _ = _newton_root_1d(fac_asc, r0, dps=polish_dps)
        if r_hi is not None:
            if all(abs(float(r_hi) - float(prev)) > 1e-10 for prev in polished):
                polished.append(r_hi)
    return polished


def _minpoly_in_number_field(fac_zz, q_zz, v_M_zz, c_M, sign_val, t_sym, M_sym):
    """
    Compute the EXACT primitive, Q-irreducible minimal polynomial P_M(M) over Z
    of the algebraic number
        M = -sign_val * v_M(t) / (c_M * q(t))   in K = Q[t] / (fac_zz(t)),
    via exact modular inversion + incremental Krylov linear-dependence reduction
    in Q^d (where d = deg(fac_zz)). Terminates at the exact minimal degree k | d
    and avoids all bivariate resultant coefficient swell.
    """
    d = fac_zz.degree()
    if d < 1:
        raise ValueError("Irreducible factor must have degree >= 1.")

    f_qq = fac_zz.set_domain(sp.QQ)
    q_qq = q_zz.set_domain(sp.QQ).rem(f_qq)
    v_qq = v_M_zz.set_domain(sp.QQ).rem(f_qq)

    if q_qq.is_zero:
        raise ValueError("RUR denominator q(t) vanishes identically modulo irreducible factor f(t).")

    s_qq, _t_qq, g_qq = q_qq.gcdex(f_qq)
    if g_qq.degree() != 0:
        raise ValueError("RUR denominator q(t) is not coprime to irreducible factor f(t).")
    inv_q = s_qq.exquo(g_qq)

    denom_const = sp.Poly(-int(sign_val) * int(c_M), t_sym, domain=sp.QQ)
    R_qq = (v_qq * inv_q).rem(f_qq).exquo(denom_const)

    chk = (
        sp.Poly(int(c_M), t_sym, domain=sp.QQ) * q_qq * R_qq
        + sp.Poly(int(sign_val), t_sym, domain=sp.QQ) * v_qq
    ).rem(f_qq)
    if not chk.is_zero:
        raise RuntimeError("Internal verification failed: R(t) does not satisfy RUR congruence mod f(t).")

    qq_zero = sp.QQ(0)
    qq_one = sp.QQ(1)

    def _to_vec(poly_qq):
        vec = [qq_zero] * d
        if poly_qq.is_zero:
            return vec
        desc = poly_qq.all_coeffs()
        deg = len(desc) - 1
        for idx_c, coeff in enumerate(desc):
            vec[deg - idx_c] = coeff
        return vec

    pivots = []
    cur_poly = sp.Poly(1, t_sym, domain=sp.QQ)

    for k in range(d + 1):
        vec = _to_vec(cur_poly)
        comb = [qq_zero] * k + [qq_one]

        for pcol, prow, pcomb in pivots:
            factor = vec[pcol]
            if factor != qq_zero:
                for j in range(d):
                    pj = prow[j]
                    if pj != qq_zero:
                        vec[j] -= factor * pj
                for j in range(len(pcomb)):
                    cj = pcomb[j]
                    if cj != qq_zero:
                        comb[j] -= factor * cj

        pcol = None
        for j in range(d):
            if vec[j] != qq_zero:
                pcol = j
                break

        if pcol is None:
            dens = [int(c.denominator) for c in comb]
            common_den = math.lcm(*dens)
            int_asc = [int(c.numerator) * (common_den // int(c.denominator)) for c in comb]
            common_g = math.gcd(*[abs(x) for x in int_asc if x != 0])
            int_asc = [x // common_g for x in int_asc]
            if int_asc[-1] < 0:
                int_asc = [-x for x in int_asc]
            return sp.Poly.from_list(list(reversed(int_asc)), M_sym, domain=sp.ZZ)

        inv_piv = qq_one / vec[pcol]
        vec = [x * inv_piv for x in vec]
        comb = [x * inv_piv for x in comb]
        pivots.append((pcol, vec, comb))
        cur_poly = (cur_poly * R_qq).rem(f_qq)

    raise RuntimeError("Krylov minimal polynomial loop exceeded field degree d.")


def extract_poly_M_from_msolve_rur(parsed, target_var, M_float, init_vals=None):
    """
    Extract exact univariate eliminating polynomial in target_var ('M') from
    parsed `msolve -P 2` output.

    Handles both:
      1) Generic position where form == [] and vars[-1] == target_var:
         lw is directly the exact eliminating polynomial in M.
      2) Separating linear form or reordered last variable:
         factors w(t) over Z[t], locates the irreducible factor(s) matching
         (M_float, init_vals), and recovers the exact minimal polynomial P_M(M)
         in Q[t]/(f(t)) via exact modular inversion + Krylov reduction.
    """
    if not isinstance(parsed, list) or len(parsed) < 2:
        raise ValueError("Malformed top-level msolve output.")

    dim_flag = parsed[0]
    if dim_flag == -1:
        raise RuntimeError("msolve reported empty solution set (inconsistent ideal).")
    if dim_flag != 0:
        raise _PositiveDimIdealError(
            f"msolve reported positive-dimensional ideal (dim_flag={dim_flag}); "
            "cannot compute 0-dimensional rational parametrization."
        )

    payload = parsed[1]
    if len(payload) < 6:
        raise ValueError(f"Unexpected msolve parametrization payload length: {len(payload)}.")

    char, nvars, _deg, var_names, lin_form, param_block = payload[:6]
    if char != 0:
        raise RuntimeError(f"Expected characteristic 0 from msolve, got {char}.")

    num_params = param_block[0]
    if num_params < 1:
        raise RuntimeError("msolve returned 0 parametrizations.")

    rur_list = param_block[1]
    if isinstance(rur_list[0], list) and len(rur_list[0]) == 2 and isinstance(rur_list[0][0], int):
        rurs = [rur_list]
    else:
        rurs = rur_list

    M_sym = sp.Symbol(target_var)
    t_sym = sp.Symbol("_msolve_t")

    # Case 1: direct generic position on target_var (empty or trivial [0,...,0,c] lin_form)
    is_trivial_lin_form = (
        len(lin_form) == 0
        or (
            len(lin_form) == len(var_names)
            and all(c == 0 for c in lin_form[:-1])
            and lin_form[-1] != 0
        )
    )
    if is_trivial_lin_form and var_names[-1] == target_var:
        c_scale = lin_form[-1] if len(lin_form) > 0 else 1
        prod_expr = sp.Integer(1)
        for lw, _lwp, _param in rurs:
            poly_expr = _univariate_from_msolve_pair(lw, M_sym)
            if c_scale != 1:
                poly_expr = poly_expr.subs(M_sym, c_scale * M_sym)
            prod_expr *= poly_expr
        return sp.expand(prod_expr), M_sym, {"used_separating_form": False}

    # Case 2: separating linear form or variable reorder -> factored number-field Krylov
    if target_var not in var_names:
        raise ValueError(f"Target variable '{target_var}' not found in msolve vars {var_names}.")
    idx_M = var_names.index(target_var)
    if idx_M == len(var_names) - 1:
        raise ValueError("msolve used a linear form without appending a separating variable.")

    parsed_rurs = []
    total_w_deg = 0
    total_factors = 0
    for lw, lwp, param in rurs:
        w_zz, _ = _poly_from_msolve_pair_zz(lw, t_sym)
        q_zz, q_asc = _poly_from_msolve_pair_zz(lwp, t_sym)
        v_M_pair, c_M = param[idx_M]
        v_M_zz, v_M_asc = _poly_from_msolve_pair_zz(v_M_pair, t_sym)
        param_asc = []
        for vp, cd in param:
            _, v_asc = _poly_from_msolve_pair_zz(vp, t_sym)
            param_asc.append((v_asc, int(cd)))

        _, raw_factors = w_zz.factor_list()
        irred_factors = []
        for fp, _mult in raw_factors:
            if fp.degree() < 1:
                continue
            _, fp_prim = fp.primitive()
            if fp_prim.LC() < 0:
                fp_prim = -fp_prim
            f_asc = [int(c) for c in reversed(fp_prim.all_coeffs())]
            irred_factors.append((fp_prim, f_asc))
        irred_factors.sort(key=lambda item: item[0].degree())

        total_w_deg += w_zz.degree()
        total_factors += len(irred_factors)
        parsed_rurs.append({
            "w_deg": w_zz.degree(),
            "q_zz": q_zz,
            "q_asc": q_asc,
            "v_M_zz": v_M_zz,
            "v_M_asc": v_M_asc,
            "c_M": int(c_M),
            "param_asc": param_asc,
            "factors": irred_factors,
        })

    fac_degs = [fp.degree() for pr in parsed_rurs for fp, _ in pr["factors"]]
    print(
        f"[eliminate:msolve] Non-generic position (separating form len={len(lin_form)}, "
        f"deg(w)={total_w_deg}, {total_factors} irred factor(s) degs={fac_degs}); "
        f"recovering exact P(M) in Q[t]/(f(t))...",
        file=sys.stderr,
        flush=True,
    )

    t_hints = _t_hints_from_lin_form(lin_form, var_names, init_vals)

    for sign_val in (+1, -1):
        matched_items = []

        if t_hints:
            for pr in parsed_rurs:
                q_asc = pr["q_asc"]
                v_M_asc = pr["v_M_asc"]
                c_M = pr["c_M"]
                param_asc = pr["param_asc"]
                max_q_digits = max(len(str(abs(c))) for c in q_asc if c != 0)
                max_v_digits = max((len(str(abs(c))) for c in v_M_asc if c != 0), default=1)
                eval_dps = max(80, max(max_q_digits, max_v_digits) + 50)

                for fac_zz, f_asc in pr["factors"]:
                    best_score = None
                    for th in t_hints:
                        t_root, _ = _newton_root_1d(f_asc, th, dps=55)
                        if t_root is None:
                            continue
                        with mp.workdps(eval_dps):
                            m_val = _eval_rur_coord_mp(t_root, v_M_asc, q_asc, c_M, sign_val)
                            if m_val is None:
                                continue
                            m_err = abs(float(m_val) - M_float)
                            if m_err > 1e-3:
                                continue
                            full_err = _rur_max_init_err(
                                t_root, param_asc, var_names, q_asc, sign_val, init_vals
                            )
                            score = full_err if full_err is not None else m_err
                            if score <= 1e-2 and (best_score is None or score < best_score):
                                best_score = score
                    if best_score is not None:
                        matched_items.append((best_score, pr, fac_zz))

        if not matched_items:
            for pr in parsed_rurs:
                q_asc = pr["q_asc"]
                v_M_asc = pr["v_M_asc"]
                c_M = pr["c_M"]
                param_asc = pr["param_asc"]
                max_q_digits = max(len(str(abs(c))) for c in q_asc if c != 0)
                max_v_digits = max((len(str(abs(c))) for c in v_M_asc if c != 0), default=1)
                eval_dps = max(80, max(max_q_digits, max_v_digits) + 50)

                for fac_zz, f_asc in pr["factors"]:
                    roots_t = _all_real_roots_factor_mp(fac_zz, f_asc, t_sym, polish_dps=50)
                    best_score = None
                    for t_root in roots_t:
                        with mp.workdps(eval_dps):
                            m_val = _eval_rur_coord_mp(t_root, v_M_asc, q_asc, c_M, sign_val)
                            if m_val is None:
                                continue
                            m_err = abs(float(m_val) - M_float)
                            if m_err > 1e-3:
                                continue
                            full_err = _rur_max_init_err(
                                t_root, param_asc, var_names, q_asc, sign_val, init_vals
                            )
                            score = full_err if full_err is not None else m_err
                            if score <= 1e-2 and (best_score is None or score < best_score):
                                best_score = score
                    if best_score is not None:
                        matched_items.append((best_score, pr, fac_zz))

        if not matched_items:
            continue

        matched_items.sort(key=lambda item: item[0])
        best_sc = matched_items[0][0]
        selected = [
            item for item in matched_items
            if item[0] <= max(1e-4, 100.0 * best_sc)
        ]

        cand_poly_zz = sp.Poly(1, M_sym, domain=sp.ZZ)
        matched_degs = []
        for score, pr, fac_zz in selected:
            print(
                f"[eliminate:msolve] Matched factor deg(f)={fac_zz.degree()} "
                f"(coord err={score:.2e}); computing exact Krylov minpoly...",
                file=sys.stderr,
                flush=True,
            )
            minp_zz = _minpoly_in_number_field(
                fac_zz, pr["q_zz"], pr["v_M_zz"], pr["c_M"], sign_val, t_sym, M_sym
            )
            cand_poly_zz = cand_poly_zz * minp_zz
            matched_degs.append(int(fac_zz.degree()))

        cand_expr = cand_poly_zz.as_expr()
        try:
            _select_matching_factor(cand_expr, M_sym, M_float, root_tol=1e-4, isolate_dps=40)
            return cand_expr, M_sym, {
                "used_separating_form": True,
                "rur_sign_convention": "negative" if sign_val == 1 else "positive",
                "recovery_method": "exact_number_field_krylov",
                "rur_total_degree": int(total_w_deg),
                "matched_factor_degrees": matched_degs,
            }
        except ValueError:
            continue

    raise RuntimeError(
        "Failed to match M_float against exact irreducible factors of msolve rational parametrization."
    )


def _run_msolve_once(exe, variables, polys, threads=1, keep_ms_path=None):
    """Run `msolve -P 2` once and return the parsed RUR structure."""
    ms_content = ", ".join(variables) + "\n0\n" + ",\n".join(p.replace("**", "^") for p in polys) + "\n"
    with tempfile.TemporaryDirectory(prefix="rupert_msolve_") as tmpdir:
        in_path = Path(keep_ms_path) if keep_ms_path else Path(tmpdir) / "ideal.ms"
        out_path = Path(tmpdir) / "ideal.rur"
        in_path.write_text(ms_content, encoding="utf-8")

        cmd = [exe, "-P", "2", "-t", str(max(1, threads)), "-f", str(in_path), "-o", str(out_path)]
        print(f"[eliminate:msolve] Running: {' '.join(cmd)}", file=sys.stderr, flush=True)
        proc = subprocess.run(cmd, text=True, capture_output=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"msolve failed with exit code {proc.returncode}.\n"
                f"stderr: {proc.stderr.strip()}\nstdout: {proc.stdout.strip()}"
            )
        rur_text = out_path.read_text(encoding="utf-8")
    return parse_msolve_output(rur_text)


def _build_saturation_ladder(variables, polys, M_float, init_vals, sign_matrix=None, m=None, n=None):
    """
    Build exact zero-assumption Rabinowitsch saturation attempts to strip
    spurious positive-dimensional boundary components (e.g., M = 0, column
    decoupling p_k * M^2 = 1, or coordinate collapse in 2-term binomial
    orthogonality equations) while preserving the exact ideal at every interior
    solution. Each entry is (label, aug_vars, aug_polys, aug_init_vals).
    """
    M_var = variables[-1]
    base_init = dict(init_vals) if init_vals else {}
    existing = set(variables)
    attempts = [("none", list(variables), list(polys), dict(base_init))]

    def _fresh_var(prefix):
        name = prefix
        k = 0
        while name in existing:
            k += 1
            name = f"{prefix}_{k}"
        existing.add(name)
        return name

    # Tier 1: M != 0 saturation
    m_sat_vars = []
    m_sat_polys = []
    m_sat_init = {}
    if abs(M_float) > 1e-6 and "t_M" not in existing:
        tv = _fresh_var("t_M")
        m_sat_vars.append(tv)
        m_sat_polys.append(f"{M_var}*{tv} - 1")
        m_sat_init[tv] = 1.0 / M_float
        attempts.append((
            "sat_M_nonzero",
            variables[:-1] + m_sat_vars + [M_var],
            list(polys) + m_sat_polys,
            {**base_init, **m_sat_init},
        ))

    # Tier 2: Pure-column decoupling saturation p_k * M^2 - 1 != 0
    pure_counts = set()
    if sign_matrix and m:
        for col in range(int(m)):
            pc = sum(
                1 for row in sign_matrix
                if int(row[col]) != 0 and sum(1 for v in row if int(v) != 0) == 1
            )
            if pc > 0:
                pure_counts.add(pc)
    elif m and n and int(n) >= int(m):
        q_val = int(n) // int(m)
        if q_val > 0:
            pure_counts.add(q_val)

    p_sat_vars = list(m_sat_vars)
    p_sat_polys = list(m_sat_polys)
    p_sat_init = dict(m_sat_init)
    added_pure = []
    for pc in sorted(pure_counts, reverse=True):
        val = pc * (M_float ** 2) - 1.0
        if abs(val) > 1e-5:
            tv = _fresh_var(f"t_p{pc}")
            p_sat_vars.append(tv)
            if pc == 1:
                p_sat_polys.append(f"{M_var}**2*{tv} - {tv} - 1")
            else:
                p_sat_polys.append(f"{pc}*{M_var}**2*{tv} - {tv} - 1")
            p_sat_init[tv] = 1.0 / val
            added_pure.append(pc)

    if added_pure:
        attempts.append((
            f"sat_M_and_pure_{'_'.join(str(c) for c in added_pure)}",
            variables[:-1] + p_sat_vars + [M_var],
            list(polys) + p_sat_polys,
            {**base_init, **p_sat_init},
        ))

    # Tier 3: Binomial-equation coordinate-collapse saturation
    syms = [sp.Symbol(v) for v in variables]
    M_sym = syms[-1]
    binom_freq = Counter()
    for p_str in polys:
        try:
            poly_obj = sp.Poly(sp.sympify(p_str), *syms)
            if len(poly_obj.terms()) == 2:
                for s in poly_obj.free_symbols:
                    if s != M_sym and abs(float(base_init.get(s.name, 0.0))) > 1e-6:
                        binom_freq[s.name] += 1
        except Exception:
            continue

    if binom_freq:
        ordered_bvars = [v for v, _ in sorted(binom_freq.items(), key=lambda kv: (-kv[1], kv[0]))]
        top_freq = binom_freq[ordered_bvars[0]]

        # Tier 3a: just the highest-frequency shared binomial variables (minimal extra vars)
        top_vars = [v for v in ordered_bvars if binom_freq[v] == top_freq]
        if len(top_vars) < len(ordered_bvars) and top_freq >= 2:
            b1_vars = list(p_sat_vars)
            b1_polys = list(p_sat_polys)
            b1_init = dict(p_sat_init)
            for idx in range(0, len(top_vars), 2):
                chunk = top_vars[idx : idx + 2]
                tv = _fresh_var(f"t_b{idx // 2}")
                prod_str = "*".join(chunk)
                prod_val = 1.0
                for vname in chunk:
                    prod_val *= float(base_init[vname])
                b1_vars.append(tv)
                b1_polys.append(f"{prod_str}*{tv} - 1")
                b1_init[tv] = 1.0 / prod_val
            attempts.append((
                f"sat_binom_top({','.join(top_vars)})",
                variables[:-1] + b1_vars + [M_var],
                list(polys) + b1_polys,
                {**base_init, **b1_init},
            ))

        # Tier 3b: all nonzero variables appearing in 2-term binomial equations (paired)
        b2_vars = list(p_sat_vars)
        b2_polys = list(p_sat_polys)
        b2_init = dict(p_sat_init)
        for idx in range(0, len(ordered_bvars), 2):
            chunk = ordered_bvars[idx : idx + 2]
            tv = _fresh_var(f"t_ba{idx // 2}")
            prod_str = "*".join(chunk)
            prod_val = 1.0
            for vname in chunk:
                prod_val *= float(base_init[vname])
            b2_vars.append(tv)
            b2_polys.append(f"{prod_str}*{tv} - 1")
            b2_init[tv] = 1.0 / prod_val
        attempts.append((
            f"sat_binom_all({len(ordered_bvars)}vars)",
            variables[:-1] + b2_vars + [M_var],
            list(polys) + b2_polys,
            {**base_init, **b2_init},
        ))

    return attempts


def solve_msolve(
    variables,
    polys,
    M_float,
    init_vals,
    msolve_bin="msolve",
    threads=1,
    keep_ms_path=None,
    sign_matrix=None,
    m=None,
    n=None,
):
    exe = shutil.which(msolve_bin)
    if exe is None:
        raise FileNotFoundError(
            f"Requested exact backend 'msolve', but '{msolve_bin}' was not found on PATH. "
            "(Refusing to fall back to pslq.)"
        )

    ver = "unknown"
    try:
        vp = subprocess.run([exe, "-V"], text=True, capture_output=True, timeout=5)
        ver_txt = (vp.stdout + " " + vp.stderr).strip()
        if ver_txt:
            ver = ver_txt.splitlines()[0].strip()
    except Exception:
        pass

    attempts = _build_saturation_ladder(
        variables, polys, M_float, init_vals, sign_matrix=sign_matrix, m=m, n=n
    )
    last_pos_dim_err = None

    for idx, (label, aug_vars, aug_polys, aug_init) in enumerate(attempts):
        if idx > 0:
            print(
                f"[eliminate:msolve] Raw ideal was positive-dimensional; retrying with exact "
                f"Rabinowitsch saturation '{label}' ({len(aug_vars)} vars, {len(aug_polys)} eqs)...",
                file=sys.stderr,
                flush=True,
            )
        parsed = _run_msolve_once(
            exe, aug_vars, aug_polys, threads=threads, keep_ms_path=keep_ms_path
        )
        try:
            poly_M_expr, M_sym, rur_meta = extract_poly_M_from_msolve_rur(
                parsed, aug_vars[-1], M_float, init_vals=aug_init
            )
            meta = {
                "name": "msolve",
                "version": ver,
                "threads": max(1, threads),
                "saturation_used": label,
                **rur_meta,
            }
            return poly_M_expr, M_sym, meta
        except _PositiveDimIdealError as exc:
            last_pos_dim_err = exc
            continue

    raise last_pos_dim_err


# ---------------------------------------------------------------------------
# Backend 3: Wolfram / Mathematica (`wolframscript`)
# ---------------------------------------------------------------------------

def _mma_var_name(name):
    parts = name.split("_")
    if len(parts) == 3 and parts[0] in ("x", "L"):
        return f"{parts[0]}{parts[1]}c{parts[2]}"
    return name.replace("_", "")


def parse_wolfram_coeff_output(stdout_text, M_sym):
    """Parse exact ascending integer coefficient lists emitted between sentinel markers."""
    m = re.search(r"===BEGIN_COEFFS===(.*?)===END_COEFFS===", stdout_text, re.DOTALL)
    if not m:
        raise ValueError(f"Could not find sentinel markers in wolframscript output:\n{stdout_text[:500]}")
    body = m.group(1).strip()
    data = json.loads(body)
    if not isinstance(data, list) or len(data) == 0:
        raise RuntimeError("Wolfram GroebnerBasis returned no univariate polynomial in M.")

    polys = []
    for coeff_list in data:
        expr = sp.Integer(0)
        for k, c_str in enumerate(coeff_list):
            c_int = int(c_str)
            if c_int != 0:
                expr += c_int * (M_sym ** k)
        if expr != 0:
            polys.append(expr)

    if not polys:
        raise RuntimeError("All returned Wolfram univariate polynomials were identically zero.")

    p_acc = _primitive_positive_poly(polys[0], M_sym)
    for u in polys[1:]:
        p_acc = sp.gcd(p_acc, _primitive_positive_poly(u, M_sym))
    return p_acc.as_expr()


def solve_wolfram(variables, polys, M_float, wolfram_bin="wolframscript"):
    exe = shutil.which(wolfram_bin)
    if exe is None:
        raise FileNotFoundError(
            f"Requested exact backend 'wolfram', but '{wolfram_bin}' was not found on PATH. "
            "(Refusing to fall back to pslq.)"
        )

    syms = [sp.Symbol(v) for v in variables]
    M_sym = syms[-1]
    rename_map = {s: sp.Symbol(_mma_var_name(s.name)) for s in syms}
    target_mma = rename_map[M_sym].name
    elim_mma = "{" + ", ".join(rename_map[s].name for s in syms[:-1]) + "}"

    poly_strs = []
    for p in polys:
        e = sp.sympify(p).subs(rename_map)
        poly_strs.append(str(e).replace("**", "^"))

    wl_script = (
        f"polys = {{{', '.join(poly_strs)}}};\n"
        f"elimVars = {elim_mma};\n"
        f"gb = GroebnerBasis[polys, {{{target_mma}}}, elimVars, MonomialOrder -> EliminationOrder];\n"
        f"univ = Select[gb, (# =!= 0 && Complement[Variables[#], {{{target_mma}}}] === {{}}) &];\n"
        f"coeffStrs = Map[Function[p, Map[ToString, CoefficientList[Numerator[Together[p]], {target_mma}]]], univ];\n"
        f'Print["===BEGIN_COEFFS==="];\n'
        f'Print[ExportString[coeffStrs, "RawJSON"]];\n'
        f'Print["===END_COEFFS==="];\n'
    )

    with tempfile.TemporaryDirectory(prefix="rupert_wl_") as tmpdir:
        wl_path = Path(tmpdir) / "elim.wl"
        wl_path.write_text(wl_script, encoding="utf-8")
        cmd = [exe, "-file", str(wl_path)]
        print(f"[eliminate:wolfram] Running: {' '.join(cmd)}", file=sys.stderr, flush=True)
        proc = subprocess.run(cmd, text=True, capture_output=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"wolframscript failed with exit code {proc.returncode}.\n"
                f"stderr: {proc.stderr.strip()}\nstdout: {proc.stdout.strip()}"
            )

    poly_M_expr = parse_wolfram_coeff_output(proc.stdout, M_sym)
    meta = {"name": "wolfram", "version": "wolframscript"}
    return poly_M_expr, M_sym, meta


# ---------------------------------------------------------------------------
# Backend 4: Arbitrary-Precision Newton + PSLQ (CONJECTURED_PSLQ ONLY)
# ---------------------------------------------------------------------------

def polish_system_mpmath(variables, polys, init_vals, dps=120, max_iter=40):
    """
    Polish the polynomial system F(x) = 0 from init_vals using arbitrary-precision
    Newton (square) or Gauss-Newton MGS-QR (overdetermined) in mpmath.
    """
    work_dps = dps + 35
    syms = [sp.Symbol(v) for v in variables]
    exprs = [sp.sympify(p) for p in polys]
    J_sym = sp.Matrix(exprs).jacobian(syms)

    f_mp = sp.lambdify(syms, exprs, "mpmath")
    J_mp = sp.lambdify(syms, J_sym, "mpmath")

    n_eq = len(exprs)
    n_var = len(syms)
    if n_eq < n_var:
        raise RuntimeError(
            f"Cannot Newton-polish underdetermined system ({n_eq} eqs < {n_var} vars)."
        )

    target_res = mp.mpf(10) ** (-int(0.9 * dps))

    with mp.workdps(work_dps):
        x = [mp.mpf(repr(float(init_vals[v]))) for v in variables]
        max_res = mp.inf

        for it in range(max_iter):
            fv = f_mp(*x)
            f_vec = mp.matrix([mp.mpf(val) for val in fv])
            max_res = max(abs(f_vec[i]) for i in range(n_eq))
            if max_res < target_res:
                break

            Jm = mp.matrix(J_mp(*x))
            dx = _mp_least_squares(Jm, -f_vec)

            step_norm = max(abs(dx[i]) for i in range(n_var))
            alpha = mp.mpf(1)
            if step_norm > mp.mpf("0.1"):
                for _ in range(8):
                    x_try = [x[i] + alpha * dx[i] for i in range(n_var)]
                    fv_try = f_mp(*x_try)
                    res_try = max(abs(mp.mpf(val)) for val in fv_try)
                    if res_try < max_res:
                        break
                    alpha *= mp.mpf("0.5")

            x = [x[i] + alpha * dx[i] for i in range(n_var)]
            if step_norm < mp.mpf(10) ** (-(dps + 15)):
                fv = f_mp(*x)
                max_res = max(abs(mp.mpf(val)) for val in fv)
                break

        if max_res > mp.mpf(10) ** (-int(0.85 * dps)):
            raise RuntimeError(
                f"Newton polishing did not reach required precision at dps={dps}: "
                f"final residual = {mp.nstr(max_res, 6)}."
            )

        polished = {v: x[i] for i, v in enumerate(variables)}
        return polished, max_res


def solve_pslq(variables, polys, init_vals, dps=120, max_deg=16, maxcoeff=10**18):
    print(
        f"[eliminate:pslq] Polishing system ({len(variables)} vars, {len(polys)} eqs) to {dps} digits...",
        file=sys.stderr,
        flush=True,
    )
    polished, newton_res = polish_system_mpmath(variables, polys, init_vals, dps=dps)
    M_val = polished[variables[-1]]

    work_dps = dps + 35
    with mp.workdps(work_dps):
        lam_val = mp.mpf(1) / (M_val ** 2)
        pslq_tol = mp.mpf(10) ** (-int(0.70 * dps))
        verify_tol = mp.mpf(10) ** (-int(0.80 * dps))

        k_sym = sp.Symbol("k")
        found_poly_lam = None
        found_res = None

        margin_digits = max(20, int(0.25 * dps))
        print(
            f"[eliminate:pslq] Newton converged (res={mp.nstr(newton_res, 4)}); "
            f"scanning PSLQ degrees 1..{max_deg} (Minkowski margin={margin_digits} digits)...",
            file=sys.stderr,
            flush=True,
        )
        for deg in range(1, max_deg + 1):
            max_exp = int((dps - margin_digits) // (deg + 1))
            if max_exp < 1:
                continue
            deg_maxcoeff = min(maxcoeff, 10 ** max_exp)
            vec = [lam_val ** j for j in range(deg + 1)]
            rel = mp.pslq(vec, tol=pslq_tol, maxcoeff=deg_maxcoeff, maxsteps=50000)
            if rel is None:
                continue
            while len(rel) > 1 and rel[-1] == 0:
                rel.pop()
            if len(rel) <= 1:
                continue
            actual_deg = len(rel) - 1
            raw_res = abs(_poly_eval_mp(rel, lam_val))
            coeff_norm = max(abs(c) for c in rel)
            pigeonhole_bound = mp.mpf(max(2, coeff_norm)) ** (-(actual_deg + 1))
            if raw_res <= verify_tol and raw_res <= pigeonhole_bound * (mp.mpf(10) ** (-margin_digits)):
                expr_k = sum(int(c) * (k_sym ** j) for j, c in enumerate(rel))
                poly_lam_zz, _ = _select_matching_factor(
                    expr_k, k_sym, float(lam_val), root_tol=1e-4, isolate_dps=min(dps, 60)
                )
                found_poly_lam = poly_lam_zz
                found_res = raw_res
                break

        if found_poly_lam is None:
            raise RuntimeError(
                f"PSLQ found no credible integer relation for lambda up to degree {max_deg} "
                f"at dps={dps} (try increasing --dps or --max-deg)."
            )

        poly_M_zz, M_exact = _derive_poly_M_from_poly_lambda(
            found_poly_lam, k_sym, M_val, isolate_dps=min(dps, 60)
        )
        lam_exact = mp.mpf(1) / (M_exact ** 2)

        meta = {
            "name": "pslq",
            "version": mp.__version__,
            "dps": dps,
            "max_deg": max_deg,
            "newton_residual": mp.nstr(newton_res, 6),
            "pslq_residual": mp.nstr(found_res, 6),
        }
        return poly_M_zz, found_poly_lam, M_exact, lam_exact, meta


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Eliminate build_ideal.py JSON ideal to exact minimal polynomials P_M and P_lambda."
    )
    parser.add_argument(
        "--in", dest="infile", default="-",
        help="Input ideal JSON from build_ideal.py (default: stdin '-').",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output minimal polynomial JSON (default: stdout '-').",
    )
    parser.add_argument(
        "--backend", choices=["sympy", "msolve", "wolfram", "pslq"], default="sympy",
        help="Elimination backend (default: sympy). Never silently falls back to pslq.",
    )
    parser.add_argument(
        "--threads", type=int, default=1,
        help="Thread count for msolve backend (default: 1).",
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
        "--keep-ms", default=None,
        help="Optional path to keep the .ms file fed into msolve.",
    )
    parser.add_argument(
        "--dps", type=int, default=120,
        help="Decimal precision for --backend pslq Newton polishing (default: 120).",
    )
    parser.add_argument(
        "--max-deg", type=int, default=16,
        help="Maximum degree to search in --backend pslq (default: 16).",
    )
    parser.add_argument(
        "--root-tol", type=float, default=1e-4,
        help="Tolerance for matching real factor root to M_float (default: 1e-4).",
    )
    parser.add_argument(
        "--isolate-dps", type=int, default=50,
        help="Decimal digits for high-precision root isolation strings (default: 50).",
    )
    args = parser.parse_args()

    if args.infile == "-":
        raw = sys.stdin.read()
    else:
        raw = Path(args.infile).read_text(encoding="utf-8")
    data = json.loads(raw)

    if data.get("status") == "REJECTED_NONOPTIMAL":
        print(
            "[eliminate] ERROR: Input was marked REJECTED_NONOPTIMAL by build_ideal.py; refusing to eliminate.",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(2)

    if "ideal" not in data:
        print("[eliminate] ERROR: Input JSON missing 'ideal' block.", file=sys.stderr, flush=True)
        sys.exit(1)

    ideal = data["ideal"]
    variables = ideal["variables"]
    polys = ideal["polynomials"]
    init_vals = ideal["initial_values"]
    M_float = float(data["M_float"])
    m, n = int(data["m"]), int(data["n"])

    t0 = time.perf_counter()

    if args.backend == "pslq":
        poly_M_zz, poly_lam_zz, M_exact, lam_exact, backend_meta = solve_pslq(
            variables, polys, init_vals, dps=args.dps, max_deg=args.max_deg
        )
        status = "CONJECTURED_PSLQ"
    else:
        if len(variables) == 1:
            M_sym = sp.Symbol(variables[0])
            p_acc = _primitive_positive_poly(sp.sympify(polys[0]), M_sym)
            for u_str in polys[1:]:
                p_acc = sp.gcd(p_acc, _primitive_positive_poly(sp.sympify(u_str), M_sym))
            poly_M_raw = p_acc.as_expr()
            backend_meta = {
                "name": args.backend,
                "version": "univariate_exact_gcd",
                "univariate_shortcut": True,
            }
            print(
                f"[eliminate] Ideal is already univariate in {M_sym}; "
                f"computed exact GCD over Q[{M_sym}] directly.",
                file=sys.stderr,
                flush=True,
            )
        elif args.backend == "sympy":
            poly_M_raw, M_sym, backend_meta = solve_sympy(variables, polys, M_float)
        elif args.backend == "msolve":
            poly_M_raw, M_sym, backend_meta = solve_msolve(
                variables, polys, M_float, init_vals,
                msolve_bin=args.msolve_bin, threads=args.threads, keep_ms_path=args.keep_ms,
                sign_matrix=data.get("sign_matrix"), m=m, n=n,
            )
        elif args.backend == "wolfram":
            poly_M_raw, M_sym, backend_meta = solve_wolfram(
                variables, polys, M_float, wolfram_bin=args.wolfram_bin
            )
        else:
            raise ValueError(f"Unsupported backend: {args.backend}")

        poly_M_zz, M_exact = _select_matching_factor(
            poly_M_raw, M_sym, M_float, root_tol=args.root_tol, isolate_dps=args.isolate_dps
        )
        poly_lam_zz, lam_exact = _derive_poly_lambda_from_poly_M(
            poly_M_zz, M_sym, M_exact, isolate_dps=args.isolate_dps
        )
        status = "EXACT_ALGEBRAIC_UNVERIFIED"

    wall = time.perf_counter() - t0
    backend_meta["wall_seconds"] = round(wall, 4)

    pM_blk = _format_poly_block(poly_M_zz, "M")
    pL_blk = _format_poly_block(poly_lam_zz, "k")

    with mp.workdps(args.isolate_dps + 20):
        M_dec = mp.nstr(M_exact, min(args.isolate_dps, 35))
        lam_dec = mp.nstr(lam_exact, min(args.isolate_dps, 35))
        M_iv = _decimal_interval(M_exact, digits=25)
        lam_iv = _decimal_interval(lam_exact, digits=25)

    print(
        f"[eliminate] ({m},{n}) backend={args.backend} ({wall:.2f}s) | status={status}\n"
        f"[eliminate]   deg(P_M)={pM_blk['degree']} | P_M(M) = {pM_blk['expr_sympy']}\n"
        f"[eliminate]   deg(P_k)={pL_blk['degree']} | P_lambda(k) = {pL_blk['expr_sympy']}\n"
        f"[eliminate]   M = {M_dec} | lambda = {lam_dec}",
        file=sys.stderr,
        flush=True,
    )

    out = {
        "m": m,
        "n": n,
        "status": status,
        "assumptions": data.get("assumptions", {"symmetry_reduced": False, "imposed_equalities": []}),
        "backend": backend_meta,
        "poly_M": pM_blk,
        "poly_lambda": pL_blk,
        "root_isolation": {
            "M_interval": M_iv,
            "lambda_interval": lam_iv,
            "M_decimal_str": M_dec,
            "lambda_decimal_str": lam_dec,
        },
        "active_rows": data.get("active_rows"),
        "inactive_rows": data.get("inactive_rows"),
        "zero_entries": data.get("zero_entries"),
        "sign_matrix": data.get("sign_matrix"),
        "geometry": data.get("geometry"),
        "ideal": ideal,
    }

    out_str = json.dumps(out, indent=2) + "\n"
    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()