#!/usr/bin/env python3
"""
prove_m3_path_a.py — Self-contained hardened global optimality prover for
m = 3, n mod 3 in {0, 1} using:
  - Stage A: Exact Fraction primal rigid-vertex solve (msolve) + strict
             separation + zero-prior msolve block-elimination minimal
             polynomials P_lambda(k) and P_M(M) + arbitrary-precision mpmath
             witness polishing.
  - Stage B: Audited Path A v5.1 (path_a_iv.py) across all non-vertex strata.
  - Stage C: Zero-tolerance exact Fraction generic bspace_r+detB (msolve) +
             degenerate-locus Path A on any non-vertex survivors.
  - Built-in independent readback audit on the emitted global_MMM_NNN.json.

Imports only `path_a_iv` from the local workspace.
"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import signal
import subprocess
import sys
import tempfile
import time

import mpmath as mp
import numpy as np
import sympy as sp

from path_a_iv import exclude_stratum_v51


# ---------------------------------------------------------------------------
# Exact Fraction interval arithmetic (zero rounding error)
# ---------------------------------------------------------------------------

def frac_iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def frac_iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def frac_iv_scale(c, a):
    cf = Fraction(c)
    if cf >= 0:
        return (cf * a[0], cf * a[1])
    return (cf * a[1], cf * a[0])


def frac_iv_mul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def frac_iv_sqr(a):
    lo0, hi0 = a[0] * a[0], a[1] * a[1]
    hi = max(lo0, hi0)
    lo = Fraction(0) if (a[0] <= 0 <= a[1]) else min(lo0, hi0)
    return (lo, hi)


def frac_iv_div(a, b):
    assert b[0] > 0 or b[1] < 0, "Exact Fraction division by interval containing zero"
    q = (a[0] / b[0], a[0] / b[1], a[1] / b[0], a[1] / b[1])
    return (min(q), max(q))


def frac_iv_abs(a):
    if a[0] >= 0:
        return a
    if a[1] <= 0:
        return (-a[1], -a[0])
    return (Fraction(0), max(-a[0], a[1]))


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


def frac_str(f):
    return f"{f.numerator}/{f.denominator}"


# ---------------------------------------------------------------------------
# Standalone SymPy & msolve helpers (zero prototype imports)
# ---------------------------------------------------------------------------

def decompose_active_types(sign_matrix):
    counts = Counter(tuple(int(v) for v in row) for row in sign_matrix)
    pure, two_nz, three_nz = [], [], []
    for tau, mult in sorted(counts.items()):
        nnz = sum(1 for v in tau if v != 0)
        if nnz == 1:
            pure.append((tau, mult))
        elif nnz == 2:
            two_nz.append((tau, mult))
        else:
            three_nz.append((tau, mult))
    return pure, two_nz, three_nz


def clear_primitive(polys, variables):
    out = []
    seen = set()
    for expr in polys:
        e = sp.expand(expr)
        if e == 0:
            continue
        p = sp.Poly(e, *variables, domain="QQ")
        if p.is_zero:
            continue
        _c, prim = p.clear_denoms(convert=True)
        prim = prim.primitive()[1]
        if prim.LC() < 0:
            prim = -prim
        s_expr = prim.as_expr()
        key = str(s_expr)
        if key not in seen:
            seen.add(key)
            out.append(s_expr)
    return out


def _parse_msolve_scalar(tok):
    tok = tok.strip()
    if "/" in tok:
        num_s, den_s = tok.split("/", 1)
        num = int(num_s.strip())
        den_s = den_s.strip()
        if "^" in den_s:
            b_s, e_s = den_s.split("^", 1)
            den = int(b_s.strip()) ** int(e_s.strip())
        else:
            den = int(den_s)
        return Fraction(num, den)
    if "^" in tok:
        b_s, e_s = tok.split("^", 1)
        return Fraction(int(b_s.strip()) ** int(e_s.strip()), 1)
    return Fraction(int(tok), 1)


def _parse_msolve_tree(text):
    lines = [ln for ln in text.splitlines() if not ln.lstrip().startswith("#")]
    s = " ".join(lines).strip()
    if s.endswith(":"):
        s = s[:-1].strip()
    if not s:
        return None
    tokens = re.findall(r"\[|\]|,|[^\[\],]+", s)
    stack = []
    root = None
    for tok in tokens:
        t = tok.strip()
        if not t or t == ",":
            continue
        if t == "[":
            lst = []
            if stack:
                stack[-1].append(lst)
            else:
                root = lst
            stack.append(lst)
        elif t == "]":
            stack.pop()
        else:
            stack[-1].append(_parse_msolve_scalar(t))
    return root


def _extract_boxes_recursive(node, nvars, out):
    if not isinstance(node, list) or not node:
        return
    if (
        len(node) == nvars
        and all(
            isinstance(iv, list)
            and len(iv) == 2
            and isinstance(iv[0], Fraction)
            and isinstance(iv[1], Fraction)
            for iv in node
        )
    ):
        out.append([(iv[0], iv[1]) for iv in node])
        return
    for child in node:
        if isinstance(child, list):
            _extract_boxes_recursive(child, nvars, out)


def run_msolve_boxes(variables, polys, msolve_bin="msolve", threads=4, precision=256, timeout=60.0):
    exe = shutil.which(msolve_bin)
    if exe is None:
        raise FileNotFoundError(f"msolve binary '{msolve_bin}' not found in PATH.")

    ms_text = (
        ", ".join(v.name for v in variables)
        + "\n0\n"
        + ",\n".join(str(p).replace("**", "^") for p in polys)
        + "\n"
    )
    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory(prefix="rupert_ms_") as td:
        in_p = Path(td) / "ideal.ms"
        out_p = Path(td) / "ideal.out"
        in_p.write_text(ms_text, encoding="utf-8")
        cmd = [
            exe,
            "-t", str(max(1, threads)),
            "-p", str(precision),
            "-f", str(in_p),
            "-o", str(out_p),
        ]
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True
        )
        try:
            _out, err = proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.communicate()
            return {"status": "TIMEOUT", "dim": None, "boxes": [], "wall_s": time.perf_counter() - t0}

        wall = time.perf_counter() - t0
        if proc.returncode != 0 or not out_p.exists():
            return {"status": f"ERROR({proc.returncode})", "dim": None, "boxes": [], "wall_s": wall, "err": err}

        tree = _parse_msolve_tree(out_p.read_text(encoding="utf-8"))
        if not tree or not isinstance(tree[0], Fraction):
            return {"status": "PARSE_ERROR", "dim": None, "boxes": [], "wall_s": wall}

        code = int(tree[0])
        if code == -1:
            return {"status": "OK", "dim": -1, "boxes": [], "wall_s": wall}
        if code == 1:
            dim = 1
            if len(tree) > 1 and isinstance(tree[1], list) and tree[1] and isinstance(tree[1][0], Fraction):
                dim = int(tree[1][0])
            return {"status": "OK", "dim": dim, "boxes": [], "wall_s": wall}
        if code == 0:
            boxes = []
            if len(tree) > 1 and isinstance(tree[1], list) and len(tree[1]) >= 2:
                _extract_boxes_recursive(tree[1][1], len(variables), boxes)
            return {"status": "OK", "dim": 0, "boxes": boxes, "wall_s": wall}
        return {"status": f"UNKNOWN_CODE({code})", "dim": None, "boxes": [], "wall_s": wall}


def build_bspace_r_sat(sign_matrix, sat_detB=True):
    """
    Exact B-space (B proportional to Gamma^{-1}) generic KKT ideal for |J|=0
    strata containing at least one 3-nonzero row.
    """
    pure, two_nz, three_nz = decompose_active_types(sign_matrix)
    assert len(three_nz) >= 1, "build_bspace_r_sat requires at least one 3-nonzero row."

    b00, b01, b02, b11, b12 = sp.symbols("b00 b01 b02 b11 b12")
    tau0, _ = three_nz[0]
    b22 = 1 - (
        b00 + b11
        + 2 * tau0[0] * tau0[1] * b01
        + 2 * tau0[0] * tau0[2] * b02
        + 2 * tau0[1] * tau0[2] * b12
    )
    B = sp.Matrix([[b00, b01, b02], [b01, b11, b12], [b02, b12, b22]])

    aux_syms = []
    polys = []
    H = sp.zeros(3, 3)

    for tau, mult in pure:
        j0 = next(j for j in range(3) if tau[j] != 0)
        H[j0, j0] += mult

    for idx, (tau, mult) in enumerate(two_nz):
        p, q = [j for j in range(3) if tau[j] != 0]
        k = 3 - p - q
        s_pq = int(tau[p] * tau[q])
        y = sp.Symbol(f"y2_{idx}")
        aux_syms.append(y)

        vp = (B[p, p] * B[k, k] - B[p, k] ** 2) + s_pq * (B[p, q] * B[k, k] - B[p, k] * B[q, k])
        vq = (B[q, q] * B[k, k] - B[q, k] ** 2) + s_pq * (B[p, q] * B[k, k] - B[p, k] * B[q, k])
        polys.append(sp.expand((vp + vq) * y - vp))

        u = sp.zeros(3, 1)
        u[p, 0] = tau[p] * y
        u[q, 0] = tau[q] * (1 - y)
        H += mult * (u * u.T)

    for a_idx, (tau, mult) in enumerate(three_nz):
        tv = sp.Matrix(tau)
        va = B * tv
        if a_idx == 0:
            H += mult * (va * va.T)
        else:
            ra = sp.Symbol(f"r3_{a_idx}")
            aux_syms.append(ra)
            qa = (tv.T * va)[0, 0]
            polys.append(sp.expand(ra * qa - 1))
            H += mult * (ra ** 2) * (va * va.T)

    polys.extend([
        H[0, 1], H[0, 2], H[1, 2],
        H[0, 0] - H[1, 1], H[0, 0] - H[2, 2],
    ])
    if sat_detB:
        t_B = sp.Symbol("t_B")
        aux_syms.append(t_B)
        polys.append(sp.expand(B.det() * t_B - 1))

    variables = aux_syms + [b00, b01, b02, b11, b12]
    polys = clear_primitive(polys, variables)
    return variables, polys, (pure, two_nz, three_nz)


# ---------------------------------------------------------------------------
# Stage A: Exact rigid-vertex solver, minimal polynomials, & 140-dps witness
# ---------------------------------------------------------------------------

def build_primal_vertex_system(sign_matrix):
    y_syms = []
    row_exprs = []
    H = sp.zeros(3, 3)

    for i, row in enumerate(sign_matrix):
        tau = tuple(int(v) for v in row)
        nz = [j for j in range(3) if tau[j] != 0]
        u = sp.zeros(3, 1)
        if len(nz) == 1:
            u[nz[0], 0] = sp.Integer(tau[nz[0]])
            row_exprs.append((tau, nz, []))
        elif len(nz) == 2:
            y = sp.Symbol(f"y_{i}")
            y_syms.append(y)
            u[nz[0], 0] = tau[nz[0]] * y
            u[nz[1], 0] = tau[nz[1]] * (1 - y)
            row_exprs.append((tau, nz, [y]))
        else:
            y0 = sp.Symbol(f"y_{i}_0")
            y1 = sp.Symbol(f"y_{i}_1")
            y_syms.extend([y0, y1])
            u[0, 0] = tau[0] * y0
            u[1, 0] = tau[1] * y1
            u[2, 0] = tau[2] * (1 - y0 - y1)
            row_exprs.append((tau, nz, [y0, y1]))
        H += u * u.T

    raw_eqs = [H[0, 1], H[0, 2], H[1, 2], H[0, 0] - H[1, 1], H[0, 0] - H[2, 2]]
    polys = clear_primitive(raw_eqs, y_syms) if y_syms else []
    return y_syms, polys, row_exprs, H


def solve_primal_vertex_exact(
    sign_matrix, msolve_bin="msolve", threads=4, timeout=30.0, saturate_interior=False
):
    y_syms, polys, row_exprs, H = build_primal_vertex_system(sign_matrix)

    # Pure-row vertex (0 continuous variables, e.g. n = 3q)
    if not y_syms:
        d0, d1, d2 = int(H[0, 0]), int(H[1, 1]), int(H[2, 2])
        if d0 == d1 == d2 and H[0, 1] == 0 and H[0, 2] == 0 and H[1, 2] == 0:
            q = Fraction(d0, 1)
            return "OK", 0, [{"lam_lo": q, "lam_hi": q, "box": [], "var_names": []}], [], 0, 256
        return "OK", -1, [], [], 0, 256

    solve_vars = list(y_syms)
    solve_polys = list(polys)
    if saturate_interior:
        prod_expr = sp.Integer(1)
        for _tau, nz, vs in row_exprs:
            if len(nz) == 2:
                prod_expr *= vs[0] * (1 - vs[0])
            elif len(nz) == 3:
                prod_expr *= vs[0] * vs[1] * (1 - vs[0] - vs[1])
        t_sat = sp.Symbol("t_sat")
        solve_vars = [t_sat] + solve_vars
        solve_polys = clear_primitive(solve_polys + [sp.expand(t_sat * prod_expr - 1)], solve_vars)

    var_idx = {v.name: idx for idx, v in enumerate(solve_vars)}
    prec = 256
    res = run_msolve_boxes(solve_vars, solve_polys, msolve_bin, threads, prec, timeout)
    if res["status"] != "OK" or res["dim"] not in (-1, 0):
        return res["status"], res["dim"], [], [], 0, prec

    strict_interior = []
    boundary_straddling = []
    excluded_non_int = 0

    for box in res["boxes"]:
        state = "STRICT_INTERIOR"
        H_diag = [(Fraction(0), Fraction(0)) for _ in range(3)]
        for _tau, nz, vs in row_exprs:
            if len(nz) == 1:
                H_diag[nz[0]] = frac_iv_add(H_diag[nz[0]], (Fraction(1), Fraction(1)))
            elif len(nz) == 2:
                iv0 = box[var_idx[vs[0].name]]
                iv1 = frac_iv_sub((Fraction(1), Fraction(1)), iv0)
                if iv0[1] <= 0 or iv1[1] <= 0:
                    state = "NON_INTERIOR"
                    break
                if iv0[0] <= 0 or iv1[0] <= 0:
                    state = "BOUNDARY_STRADDLING"
                H_diag[nz[0]] = frac_iv_add(H_diag[nz[0]], frac_iv_sqr(iv0))
                H_diag[nz[1]] = frac_iv_add(H_diag[nz[1]], frac_iv_sqr(iv1))
            else:
                iv0 = box[var_idx[vs[0].name]]
                iv1 = box[var_idx[vs[1].name]]
                iv2 = frac_iv_sub((Fraction(1), Fraction(1)), frac_iv_add(iv0, iv1))
                if iv0[1] <= 0 or iv1[1] <= 0 or iv2[1] <= 0:
                    state = "NON_INTERIOR"
                    break
                if iv0[0] <= 0 or iv1[0] <= 0 or iv2[0] <= 0:
                    state = "BOUNDARY_STRADDLING"
                for k_i, ivk in enumerate((iv0, iv1, iv2)):
                    H_diag[k_i] = frac_iv_add(H_diag[k_i], frac_iv_sqr(ivk))

        if state == "NON_INTERIOR":
            excluded_non_int += 1
            continue

        lam_lo = max(H_diag[0][0], H_diag[1][0], H_diag[2][0])
        lam_hi = min(H_diag[0][1], H_diag[1][1], H_diag[2][1])
        assert lam_lo <= lam_hi, "Stiefel diagonal interval inconsistency"
        entry = {
            "lam_lo": lam_lo,
            "lam_hi": lam_hi,
            "box": [box[var_idx[v.name]] for v in y_syms],
            "var_names": [v.name for v in y_syms],
        }
        if state == "STRICT_INTERIOR":
            strict_interior.append(entry)
        else:
            boundary_straddling.append(entry)

    return res["status"], res["dim"], strict_interior, boundary_straddling, excluded_non_int, prec


def _format_poly_dict(coeffs_asc_int, var_name):
    sym = sp.Symbol(var_name)
    expr = sp.Poly.from_list(list(reversed(coeffs_asc_int)), sym).as_expr()
    return {
        "degree": len(coeffs_asc_int) - 1,
        "irreducible": True,
        "coeffs_asc": [str(c) for c in coeffs_asc_int],
        "expr_sympy": str(expr),
        "expr_mathematica": str(expr).replace("**", "^"),
    }


def extract_minpoly_exact(sign_matrix, lam_lo, lam_hi, msolve_bin="msolve", threads=4, timeout=30.0):
    y_syms, polys, _row_exprs, H = build_primal_vertex_system(sign_matrix)
    if not y_syms:
        q = int(H[0, 0])
        coeffs_asc = [-q, 1]
        return {
            **_format_poly_dict(coeffs_asc, "k"),
            "coeffs_asc_int": coeffs_asc,
            "deriv_nonzero": True,
        }

    lam_sym = sp.Symbol("lam")
    elim_vars = list(y_syms) + [lam_sym]
    elim_polys = clear_primitive(list(polys) + [sp.expand(lam_sym - H[0, 0])], elim_vars)

    exe = shutil.which(msolve_bin)
    if exe is None:
        raise FileNotFoundError(f"msolve binary '{msolve_bin}' not found.")

    ms_text = (
        ", ".join(v.name for v in elim_vars)
        + "\n0\n"
        + ",\n".join(str(p).replace("**", "^") for p in elim_polys)
        + "\n"
    )
    uni_polys = []
    with tempfile.TemporaryDirectory(prefix="rupert_elim_") as td:
        in_p = Path(td) / "elim.ms"
        out_p = Path(td) / "elim.gb"
        in_p.write_text(ms_text, encoding="utf-8")
        cmd = [
            exe, "-e", str(len(y_syms)), "-g", "2",
            "-t", str(max(1, threads)), "-f", str(in_p), "-o", str(out_p),
        ]
        proc = subprocess.Popen(
            cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, start_new_session=True
        )
        try:
            proc.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            proc.communicate()
            raise RuntimeError("msolve elimination timed out during minpoly extraction.")

        if proc.returncode == 0 and out_p.exists():
            raw = out_p.read_text(encoding="utf-8")
            clean_lines = [ln.strip() for ln in raw.splitlines() if ln.strip() and not ln.strip().startswith("#")]
            body = " ".join(clean_lines).strip()
            if body.endswith(":"):
                body = body[:-1].strip()
            if body.startswith("[") and body.endswith("]"):
                body = body[1:-1].strip()
            for chunk in body.split(","):
                s = chunk.strip()
                if not s:
                    continue
                if set(re.findall(r"[A-Za-z_][A-Za-z0-9_]*", s)) == {"lam"}:
                    expr = sp.sympify(s.replace("^", "**"), locals={"lam": lam_sym})
                    uni_polys.append(sp.Poly(expr, lam_sym, domain="ZZ"))

    if not uni_polys:
        gb = sp.groebner(elim_polys, *elim_vars, order="lex")
        for g in gb.polys:
            if set(g.free_symbols) == {lam_sym}:
                uni_polys.append(sp.Poly(g.as_expr(), lam_sym, domain="ZZ"))

    assert uni_polys, "Failed to extract univariate elimination polynomial in lam."
    elim_poly = min(uni_polys, key=lambda p: p.degree())

    _content, factors = sp.factor_list(elim_poly.as_expr(), lam_sym)
    matches = []
    for fac_expr, _mult in factors:
        fp = sp.Poly(fac_expr, lam_sym, domain="ZZ")
        if fp.degree() < 1:
            continue
        coeffs_desc = [int(c) for c in fp.all_coeffs()]
        if coeffs_desc[0] < 0:
            coeffs_desc = [-c for c in coeffs_desc]
        coeffs_asc = list(reversed(coeffs_desc))
        if frac_eval_poly_point(coeffs_asc, lam_lo) * frac_eval_poly_point(coeffs_asc, lam_hi) <= 0:
            d_coeffs_asc = [i * coeffs_asc[i] for i in range(1, len(coeffs_asc))]
            df_iv = frac_eval_poly_iv(d_coeffs_asc, (lam_lo, lam_hi))
            deriv_nonzero = (df_iv[0] > 0) or (df_iv[1] < 0)
            matches.append({
                **_format_poly_dict(coeffs_asc, "k"),
                "coeffs_asc_int": coeffs_asc,
                "deriv_nonzero": deriv_nonzero,
            })

    assert len(matches) == 1, f"Expected 1 bracketing irreducible factor, got {len(matches)}"
    assert matches[0]["deriv_nonzero"], "Minimal polynomial derivative interval contains 0!"
    return matches[0]


def derive_poly_M_exact(coeffs_asc_k, M_mp):
    M_sym = sp.Symbol("M")
    d = len(coeffs_asc_k) - 1
    Q = sum(sp.Integer(c) * M_sym ** (2 * (d - i)) for i, c in enumerate(coeffs_asc_k))
    _content, factors = sp.factor_list(Q, M_sym)
    best_coeffs = None
    best_err = None
    for fac, _mult in factors:
        fp = sp.Poly(fac, M_sym, domain="ZZ")
        if fp.degree() < 1:
            continue
        cdesc = [int(c) for c in fp.all_coeffs()]
        if cdesc[0] < 0:
            cdesc = [-c for c in cdesc]
        casc = list(reversed(cdesc))
        val = mp.mpf(0)
        for c in reversed(casc):
            val = val * M_mp + mp.mpf(c)
        err = abs(val)
        if best_err is None or err < best_err:
            best_err = err
            best_coeffs = casc
    assert best_coeffs is not None and best_err < mp.mpf("1e-100"), f"poly_M residual too large: {best_err}"
    return _format_poly_dict(best_coeffs, "M")


def polish_vertex_witness_mpmath(sign_matrix, box, var_names, minpoly_coeffs_asc_int, dps=140):
    y_syms, _polys, row_exprs, H_sym = build_primal_vertex_system(sign_matrix)
    n = len(sign_matrix)
    d = len(y_syms)

    with mp.workdps(dps):
        if d > 0:
            raw_eqs = [
                sp.expand(e)
                for e in (H_sym[0, 1], H_sym[0, 2], H_sym[1, 2], H_sym[0, 0] - H_sym[1, 1], H_sym[0, 0] - H_sym[2, 2])
            ]
            active_eqs = [e for e in raw_eqs if e != 0]
            J_sym = sp.Matrix(active_eqs).jacobian(y_syms)
            f_funcs = [sp.lambdify(y_syms, e, "mpmath") for e in active_eqs]
            j_funcs = [[sp.lambdify(y_syms, J_sym[r, c], "mpmath") for c in range(d)] for r in range(len(active_eqs))]

            y = [
                (mp.mpf(box[i][0].numerator) / mp.mpf(box[i][0].denominator)
                 + mp.mpf(box[i][1].numerator) / mp.mpf(box[i][1].denominator)) / 2
                for i in range(d)
            ]
            for _ in range(14):
                fv = mp.matrix([fn(*y) for fn in f_funcs])
                if max(abs(fv[r]) for r in range(len(active_eqs))) < mp.mpf("1e-125"):
                    break
                Jm = mp.matrix([[j_funcs[r][c](*y) for c in range(d)] for r in range(len(active_eqs))])
                step = mp.lu_solve(Jm, fv) if len(active_eqs) == d else mp.lu_solve(Jm.T * Jm, Jm.T * fv)
                y = [y[c] - step[c] for c in range(d)]
            y_map = {var_names[i]: y[i] for i in range(d)}
        else:
            y_map = {}

        U_hat = mp.zeros(n, 3)
        for i, (tau, nz, vs) in enumerate(row_exprs):
            if len(nz) == 1:
                U_hat[i, nz[0]] = mp.mpf(tau[nz[0]])
            elif len(nz) == 2:
                yv = y_map[vs[0].name]
                U_hat[i, nz[0]] = mp.mpf(tau[nz[0]]) * yv
                U_hat[i, nz[1]] = mp.mpf(tau[nz[1]]) * (1 - yv)
            else:
                y0, y1 = y_map[vs[0].name], y_map[vs[1].name]
                U_hat[i, 0] = mp.mpf(tau[0]) * y0
                U_hat[i, 1] = mp.mpf(tau[1]) * y1
                U_hat[i, 2] = mp.mpf(tau[2]) * (1 - y0 - y1)

        lam_star = (U_hat.T * U_hat)[0, 0]
        M_star = 1 / mp.sqrt(lam_star)
        U_star = M_star * U_hat
        poly_M = derive_poly_M_exact(minpoly_coeffs_asc_int, M_star)

        stiefel_err = max(
            abs((U_star.T * U_star)[r, c] - (1 if r == c else 0)) for r in range(3) for c in range(3)
        )
        row_l1_err = max(abs(sum(abs(U_star[i, c]) for c in range(3)) - M_star) for i in range(n))
        minpoly_val = mp.mpf(0)
        for c in reversed(minpoly_coeffs_asc_int):
            minpoly_val = minpoly_val * lam_star + mp.mpf(c)

        if d == 0:
            G_mp = mp.matrix([[mp.mpf(1) / 3, 0, 0], [0, mp.mpf(1) / 3, 0], [0, 0, mp.mpf(1) / 3]])
        else:
            rows_A, rhs_b = [], []
            for i, (tau, nz, _vs) in enumerate(row_exprs):
                if len(nz) < 2:
                    continue
                u0, u1, u2 = U_hat[i, 0], U_hat[i, 1], U_hat[i, 2]
                gu_rows = [
                    [u0, u1, u2, mp.mpf(0), mp.mpf(0), mp.mpf(0)],
                    [mp.mpf(0), u0, mp.mpf(0), u1, u2, mp.mpf(0)],
                    [mp.mpf(0), mp.mpf(0), u0, mp.mpf(0), u1, u2],
                ]
                p0 = nz[0]
                for q in nz[1:]:
                    rows_A.append([mp.mpf(tau[p0]) * gu_rows[p0][k] - mp.mpf(tau[q]) * gu_rows[q][k] for k in range(6)])
                    rhs_b.append(mp.mpf(0))
            rows_A.append([mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(1)])
            rhs_b.append(mp.mpf(1))
            A_mp, b_mp = mp.matrix(rows_A), mp.matrix(rhs_b)
            if len(rows_A) == 6:
                g_vec = mp.lu_solve(A_mp, b_mp)
            elif len(rows_A) < 6:
                g_vec = A_mp.T * mp.lu_solve(A_mp * A_mp.T, b_mp)
            else:
                g_vec = mp.lu_solve(A_mp.T * A_mp, A_mp.T * b_mp)
            G_mp = mp.matrix([
                [g_vec[0], g_vec[1], g_vec[2]],
                [g_vec[1], g_vec[3], g_vec[4]],
                [g_vec[2], g_vec[4], g_vec[5]],
            ])

        kkt_stat_err = mp.mpf(0)
        kkt_dual_viol = mp.mpf(0)
        mu_list = []
        for i, (tau, nz, _vs) in enumerate(row_exprs):
            gu = G_mp * mp.matrix([U_hat[i, 0], U_hat[i, 1], U_hat[i, 2]])
            vals_nz = [mp.mpf(tau[j]) * gu[j] for j in nz]
            lmu = sum(vals_nz) / len(vals_nz)
            for v in vals_nz:
                kkt_stat_err = max(kkt_stat_err, abs(v - lmu))
            mu_list.append(lmu / lam_star)
            if lmu < 0:
                kkt_dual_viol = max(kkt_dual_viol, -lmu)
            for k in range(3):
                if tau[k] == 0:
                    viol = abs(gu[k]) - lmu
                    if viol > 0:
                        kkt_dual_viol = max(kkt_dual_viol, viol)

        mu_sum_err = abs(sum(mu_list) - 1)
        assert stiefel_err < mp.mpf("1e-100"), f"Stiefel residual too large: {stiefel_err}"
        assert row_l1_err < mp.mpf("1e-100"), f"Row l1 residual too large: {row_l1_err}"
        assert abs(minpoly_val) < mp.mpf("1e-100"), f"Minpoly residual too large: {abs(minpoly_val)}"
        assert kkt_stat_err < mp.mpf("1e-100"), f"KKT stationarity residual too large: {kkt_stat_err}"
        assert kkt_dual_viol < mp.mpf("1e-100"), f"KKT dual violation: {kkt_dual_viol}"
        assert mu_sum_err < mp.mpf("1e-100"), f"mu sum error: {mu_sum_err}"

        fmt100 = lambda x: mp.nstr(x, min(dps - 15, 105))
        fmt_res = lambda x: mp.nstr(x, 12)
        return {
            "regime": "RIGID_VERTEX",
            "precision_dps": dps,
            "lambda_str": fmt100(lam_star),
            "M_str": fmt100(M_star),
            "U_str": [[fmt100(U_star[i, j]) for j in range(3)] for i in range(n)],
            "Gamma_str": [[fmt100(G_mp[r, c]) for c in range(3)] for r in range(3)],
            "mu_str": [fmt100(m_i) for m_i in mu_list],
            "residuals": {
                "stiefel_inf": fmt_res(stiefel_err),
                "row_l1_inf": fmt_res(row_l1_err),
                "minpoly_abs": fmt_res(abs(minpoly_val)),
                "kkt_stationarity_inf": fmt_res(kkt_stat_err),
                "kkt_dual_violation": fmt_res(kkt_dual_viol),
                "mu_sum_err": fmt_res(mu_sum_err),
            },
        }, poly_M


# ---------------------------------------------------------------------------
# Stage C: Zero-tolerance exact Fraction verification for bspace_r+detB boxes
# ---------------------------------------------------------------------------

def verify_bspace_box_fraction(box, var_names, type_info, lam_star_lo):
    pure, two_nz, three_nz = type_info
    vmap = {name: box[i] for i, name in enumerate(var_names)}

    b00, b01, b02 = vmap["b00"], vmap["b01"], vmap["b02"]
    b11, b12 = vmap["b11"], vmap["b12"]
    tau0, _ = three_nz[0]
    b22 = frac_iv_sub(
        (Fraction(1), Fraction(1)),
        frac_iv_add(
            frac_iv_add(b00, b11),
            frac_iv_add(
                frac_iv_scale(2 * tau0[0] * tau0[1], b01),
                frac_iv_add(
                    frac_iv_scale(2 * tau0[0] * tau0[2], b02),
                    frac_iv_scale(2 * tau0[1] * tau0[2], b12),
                ),
            ),
        ),
    )
    B = [[b00, b01, b02], [b01, b11, b12], [b02, b12, b22]]

    H_diag = [(Fraction(0), Fraction(0)) for _ in range(3)]
    u_types_iv = []

    for tau, mult in pure:
        j0 = next(j for j in range(3) if tau[j] != 0)
        mf = Fraction(mult)
        H_diag[j0] = frac_iv_add(H_diag[j0], (mf, mf))
        u_iv = [(Fraction(0), Fraction(0)) for _ in range(3)]
        u_iv[j0] = (Fraction(tau[j0]), Fraction(tau[j0]))
        u_types_iv.append((tau, mult, u_iv))

    for idx, (tau, mult) in enumerate(two_nz):
        p, q = [j for j in range(3) if tau[j] != 0]
        y_p = vmap[f"y2_{idx}"]
        y_q = frac_iv_sub((Fraction(1), Fraction(1)), y_p)
        if y_p[1] <= 0 or y_q[1] <= 0:
            return {"verdict": "EXCLUDED_NON_INTERIOR", "reason": f"2nz_{idx} non-positive"}
        mf = Fraction(mult)
        H_diag[p] = frac_iv_add(H_diag[p], frac_iv_scale(mf, frac_iv_sqr(y_p)))
        H_diag[q] = frac_iv_add(H_diag[q], frac_iv_scale(mf, frac_iv_sqr(y_q)))
        u_iv = [(Fraction(0), Fraction(0)) for _ in range(3)]
        u_iv[p] = frac_iv_scale(tau[p], y_p)
        u_iv[q] = frac_iv_scale(tau[q], y_q)
        u_types_iv.append((tau, mult, u_iv))

    for a_idx, (tau, mult) in enumerate(three_nz):
        v_iv = []
        for r in range(3):
            acc = (Fraction(0), Fraction(0))
            for c in range(3):
                acc = frac_iv_add(acc, frac_iv_scale(tau[c], B[r][c]))
            v_iv.append(acc)
        if a_idx == 0:
            u_iv = v_iv
        else:
            q_iv = (Fraction(0), Fraction(0))
            for r in range(3):
                q_iv = frac_iv_add(q_iv, frac_iv_scale(tau[r], v_iv[r]))
            if q_iv[0] <= 0 <= q_iv[1]:
                return {"verdict": "SURVIVING_CANDIDATE", "reason": f"0 in q_{a_idx}"}
            u_iv = [frac_iv_div(v_iv[r], q_iv) for r in range(3)]

        mags = [frac_iv_scale(tau[r], u_iv[r]) for r in range(3)]
        if any(m[1] <= 0 for m in mags):
            return {"verdict": "EXCLUDED_NON_INTERIOR", "reason": f"3nz_{a_idx} non-positive"}

        mf = Fraction(mult)
        for r in range(3):
            H_diag[r] = frac_iv_add(H_diag[r], frac_iv_scale(mf, frac_iv_sqr(mags[r])))
        u_types_iv.append((tau, mult, u_iv))

    lam_lo = max(H_diag[0][0], H_diag[1][0], H_diag[2][0])
    lam_hi = min(H_diag[0][1], H_diag[1][1], H_diag[2][1])
    if lam_lo > lam_hi:
        return {"verdict": "EXCLUDED_SUBOPTIMAL", "reason": "Empty Stiefel diagonal intersection"}
    if lam_hi < lam_star_lo:
        return {
            "verdict": "EXCLUDED_SUBOPTIMAL",
            "lam_lo": frac_str(lam_lo),
            "lam_hi": frac_str(lam_hi),
            "lam_float": float(lam_hi),
        }

    adj00 = frac_iv_sub(frac_iv_mul(b11, b22), frac_iv_sqr(b12))
    adj11 = frac_iv_sub(frac_iv_mul(b00, b22), frac_iv_sqr(b02))
    adj22 = frac_iv_sub(frac_iv_mul(b00, b11), frac_iv_sqr(b01))
    adj01 = frac_iv_sub(frac_iv_mul(b02, b12), frac_iv_mul(b01, b22))
    adj02 = frac_iv_sub(frac_iv_mul(b01, b12), frac_iv_mul(b02, b11))
    adj12 = frac_iv_sub(frac_iv_mul(b01, b02), frac_iv_mul(b00, b12))
    adjB = [[adj00, adj01, adj02], [adj01, adj11, adj12], [adj02, adj12, adj22]]
    tr_adj = frac_iv_add(adj00, frac_iv_add(adj11, adj22))

    if tr_adj[0] > 0 or tr_adj[1] < 0:
        sgn = 1 if tr_adj[0] > 0 else -1
        for tau, _mult, u_iv in u_types_iv:
            g = []
            for r in range(3):
                acc = (Fraction(0), Fraction(0))
                for c in range(3):
                    acc = frac_iv_add(acc, frac_iv_mul(adjB[r][c], u_iv[c]))
                g.append(frac_iv_scale(sgn, acc))
            nz = [j for j in range(3) if tau[j] != 0]
            lmu_iv = (Fraction(-10**18), Fraction(10**18))
            for j in nz:
                vj = frac_iv_scale(tau[j], g[j])
                lmu_iv = (max(lmu_iv[0], vj[0]), min(lmu_iv[1], vj[1]))
            if lmu_iv[1] < 0:
                return {"verdict": "EXCLUDED_DUAL_INFEASIBLE", "reason": "negative multiplier mu_i"}
            for k in range(3):
                if tau[k] == 0 and frac_iv_abs(g[k])[0] > lmu_iv[1]:
                    return {"verdict": "EXCLUDED_DUAL_INFEASIBLE", "reason": f"zero-col {k} subgrad > 1"}

    return {
        "verdict": "SURVIVING_CANDIDATE",
        "lam_lo": frac_str(lam_lo),
        "lam_hi": frac_str(lam_hi),
        "lam_float": float(lam_hi),
    }



def build_2nz_generic_ideal(sign_matrix):
    """
    Exact generic collapsed ideal for |J|=0 strata with len(three_nz) == 0
    (pure + 2-nonzero rows only):
      - K2 <= 5: collapsed primal Stiefel ideal in K2 variables.
      - K2 == 6: 5 Stiefel equations + exact KKT diagonal cycle polynomial
                 B01*B12*A02 + A01*A12*B02 = 0 (obtained by eliminating g01, g02, g12).
    """
    pure, two_nz, three_nz = decompose_active_types(sign_matrix)
    assert len(three_nz) == 0

    y_syms = []
    H = sp.zeros(3, 3)
    pair_syms = {}

    for tau, mult in pure:
        j0 = next(j for j in range(3) if tau[j] != 0)
        H[j0, j0] += mult

    for idx, (tau, mult) in enumerate(two_nz):
        p, q = [j for j in range(3) if tau[j] != 0]
        s_pq = int(tau[p] * tau[q])
        y = sp.Symbol(f"y2_{idx}")
        y_syms.append(y)
        pair_syms[(p, q, s_pq)] = y
        u = sp.zeros(3, 1)
        u[p, 0] = tau[p] * y
        u[q, 0] = tau[q] * (1 - y)
        H += mult * (u * u.T)

    polys = [H[0, 1], H[0, 2], H[1, 2], H[0, 0] - H[1, 1], H[0, 0] - H[2, 2]]
    if len(two_nz) == 6:
        def _ab(yp, ym):
            A = yp + ym - 4 * yp * ym
            B = -2 + 3 * (yp + ym) - 4 * yp * ym
            return A, B
        A01, B01 = _ab(pair_syms[(0, 1, 1)], pair_syms[(0, 1, -1)])
        A02, B02 = _ab(pair_syms[(0, 2, 1)], pair_syms[(0, 2, -1)])
        A12, B12 = _ab(pair_syms[(1, 2, 1)], pair_syms[(1, 2, -1)])
        polys.append(sp.expand(B01 * B12 * A02 + A01 * A12 * B02))

    polys = clear_primitive(polys, y_syms)
    return y_syms, polys, (pure, two_nz, three_nz)


def verify_2nz_box_fraction(box, var_names, type_info, lam_star_lo):
    pure, two_nz, _three_nz = type_info
    vmap = {name: box[i] for i, name in enumerate(var_names)}
    H_diag = [(Fraction(0), Fraction(0)) for _ in range(3)]

    for tau, mult in pure:
        j0 = next(j for j in range(3) if tau[j] != 0)
        mf = Fraction(mult)
        H_diag[j0] = frac_iv_add(H_diag[j0], (mf, mf))

    for idx, (tau, mult) in enumerate(two_nz):
        p, q = [j for j in range(3) if tau[j] != 0]
        y_p = vmap[f"y2_{idx}"]
        y_q = frac_iv_sub((Fraction(1), Fraction(1)), y_p)
        if y_p[1] <= 0 or y_q[1] <= 0:
            return {"verdict": "EXCLUDED_NON_INTERIOR", "reason": f"2nz_{idx} non-positive"}
        mf = Fraction(mult)
        H_diag[p] = frac_iv_add(H_diag[p], frac_iv_scale(mf, frac_iv_sqr(y_p)))
        H_diag[q] = frac_iv_add(H_diag[q], frac_iv_scale(mf, frac_iv_sqr(y_q)))

    lam_lo = max(H_diag[0][0], H_diag[1][0], H_diag[2][0])
    lam_hi = min(H_diag[0][1], H_diag[1][1], H_diag[2][1])
    if lam_lo > lam_hi:
        return {"verdict": "EXCLUDED_SUBOPTIMAL", "reason": "Empty Stiefel diagonal intersection"}
    if lam_hi < lam_star_lo:
        return {
            "verdict": "EXCLUDED_SUBOPTIMAL",
            "lam_lo": frac_str(lam_lo),
            "lam_hi": frac_str(lam_hi),
            "lam_float": float(lam_hi),
        }
    return {
        "verdict": "SURVIVING_CANDIDATE",
        "lam_lo": frac_str(lam_lo),
        "lam_hi": frac_str(lam_hi),
        "lam_float": float(lam_hi),
    }


def _path_a_worker(task):
    sid, dof, sig, lam_cut, timeout = task
    res = exclude_stratum_v51(sig, lam_cut, only_degenerate=False, timeout=timeout)
    return {"sid": sid, "dof": dof, **res}


# ---------------------------------------------------------------------------
# Independent Certificate Readback Auditor
# ---------------------------------------------------------------------------

def audit_global_report(report_path, manifest_path):
    data = json.loads(Path(report_path).read_text(encoding="utf-8"))
    assert data["schema_version"] == "1.0"
    assert data["status"] == "EXACT_GLOBAL_PROVEN"
    assert data["assumptions"] == {"symmetry_reduced": False, "imposed_equalities": []}

    expected_sha = hashlib.sha256(Path(manifest_path).read_bytes()).hexdigest()
    assert data["manifest"]["sha256"] == expected_sha, "Manifest SHA-256 mismatch!"

    mp_info = data["winning_minimal_polynomial"]
    coeffs_asc = mp_info["coeffs_asc"]
    assert isinstance(coeffs_asc, list) and len(coeffs_asc) == mp_info["degree"] + 1
    for c in coeffs_asc:
        assert isinstance(c, str) and re.fullmatch(r"-?[0-9]+", c), f"Invalid coeff: {c!r}"
    assert int(coeffs_asc[-1]) > 0
    assert mp_info["derivative_nonzero_on_interval"] is True

    win_lo = Fraction(mp_info["isolating_interval_fraction"][0])
    win_hi = Fraction(mp_info["isolating_interval_fraction"][1])
    assert win_lo <= win_hi
    c_int = [int(c) for c in coeffs_asc]
    assert frac_eval_poly_point(c_int, win_lo) * frac_eval_poly_point(c_int, win_hi) <= 0
    assert Fraction(data["stage_b_path_a"]["lam_cut_fraction"]) <= win_lo
    if data["stage_b_path_a"].get("exact_trace_closure"):
        assert data["n"] % 3 == 0 and win_lo == Fraction(data["n"] // 3, 1) == win_hi
        raw_m = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
        win_sid = data["winning_stratum_id"]
        for st_obj in raw_m["strata"]:
            if int(st_obj["stratum_id"]) != win_sid:
                assert any(sum(1 for v in r if v != 0) >= 2 for r in st_obj["sign_matrix"]), "Pure non-winner!"

    for v in data["stage_a_vertices"]["non_winning_interior_solutions"]:
        assert Fraction(v["lam_hi"]) < win_lo, f"Vertex overlap: {v}"

    for surv in data["stage_c_survivors"]:
        assert surv["degenerate_path_a"]["status"] == "PROVEN_EXCLUDED"
        assert surv["generic_msolve"]["status"] == "OK" and surv["generic_msolve"]["dim"] in (-1, 0)
        for bx in surv["generic_msolve"]["box_verdicts"]:
            assert bx["verdict"] in ("EXCLUDED_NON_INTERIOR", "EXCLUDED_SUBOPTIMAL", "EXCLUDED_DUAL_INFEASIBLE")
            if bx["verdict"] == "EXCLUDED_SUBOPTIMAL" and "lam_hi" in bx:
                assert Fraction(bx["lam_hi"]) < win_lo

    w = data["witness_100digits"]
    assert w["regime"] == "RIGID_VERTEX"
    for k, val_s in w["residuals"].items():
        assert isinstance(val_s, str) and abs(mp.mpf(val_s)) < mp.mpf("1e-100"), f"Residual {k}={val_s}"
    return True


# ---------------------------------------------------------------------------
# End-to-End Prover Driver (run_global.py-compatible report schema)
# ---------------------------------------------------------------------------

def prove_manifest(
    strata_path, out_path, workers=6, threads=4, msolve_bin="msolve", dps=140, timeout=30.0
):
    t_all = time.perf_counter()
    manifest_bytes = Path(strata_path).read_bytes()
    manifest_sha = hashlib.sha256(manifest_bytes).hexdigest()
    manifest = json.loads(manifest_bytes.decode("utf-8"))
    m, n = int(manifest["m"]), int(manifest["n"])
    strata = manifest["strata"]

    if m != 3:
        raise ValueError(f"prove_m3_path_a.py requires m=3, got ({m}, {n}).")
    if any(len(s["inactive_rows"]) != 0 for s in strata):
        raise ValueError("Manifest contains inactive-row strata; re-run enum_strata.py with Theorem B active.")

    by_id = {int(s["stratum_id"]): s for s in strata}
    vertices = [s for s in strata if int(s["stats"]["combinatorial_dof"]) <= 0]
    non_vertices = [s for s in strata if int(s["stats"]["combinatorial_dof"]) > 0]

    print(
        f"[prove_m3_path_a] Starting ({m}, {n}) | total |J|=0 strata={len(strata)} "
        f"(vertices={len(vertices)}, non_vertices={len(non_vertices)}) | workers={workers}, threads={threads}",
        file=sys.stderr, flush=True,
    )

    # --- Stage A: Rigid vertices (route algebraically pos-dim dof<=0 strata to Stage B) ---
    all_vertex_sols = []
    all_straddling = []
    vertex_records = []
    rigid_vertices = []
    for s in vertices:
        sid = int(s["stratum_id"])
        st, dim, sols, strad, n_nonint, prec = solve_primal_vertex_exact(
            s["sign_matrix"], msolve_bin=msolve_bin, threads=threads, timeout=max(30.0, timeout or 30.0)
        )
        if st == "OK" and dim is not None and dim > 0:
            print(
                f"[prove_m3_path_a] Stage A sid={sid} has primal dim={dim} > 0 -> routing to Stage B (Path A)",
                file=sys.stderr, flush=True,
            )
            non_vertices.append(s)
            vertex_records.append({
                "sid": sid, "status": "ROUTED_TO_STAGE_B_POS_DIM", "dim": dim, "precision_bits": prec,
                "interior_count": 0, "straddling_count": 0, "excluded_non_interior": 0,
            })
            continue
        assert st == "OK" and dim in (-1, 0), f"Vertex sid={sid} unresolved: {st}/{dim}"
        rigid_vertices.append(s)
        for sol in sols:
            all_vertex_sols.append({"sid": sid, **sol})
        for sb in strad:
            all_straddling.append({"sid": sid, **sb})
        vertex_records.append({
            "sid": sid, "status": st, "dim": dim, "precision_bits": prec,
            "interior_count": len(sols), "straddling_count": len(strad),
            "excluded_non_interior": n_nonint,
        })

    assert all_vertex_sols, "No feasible rigid vertex found!"
    best_winner = max(all_vertex_sols, key=lambda x: x["lam_lo"])

    non_winning_sols = []
    for sol in all_vertex_sols:
        if sol is best_winner:
            continue
        assert sol["lam_hi"] < best_winner["lam_lo"], f"Vertex sid={sol['sid']} overlaps winner!"
        non_winning_sols.append({
            "sid": sol["sid"], "kind": "STRICT_INTERIOR",
            "lam_lo": frac_str(sol["lam_lo"]), "lam_hi": frac_str(sol["lam_hi"]),
        })

    sat_needed = set()
    for sb in all_straddling:
        if sb["lam_hi"] < best_winner["lam_lo"]:
            non_winning_sols.append({
                "sid": sb["sid"], "kind": "BOUNDARY_STRADDLING_SUBOPTIMAL",
                "lam_lo": frac_str(sb["lam_lo"]), "lam_hi": frac_str(sb["lam_hi"]),
            })
        else:
            sat_needed.add(sb["sid"])

    for sid_s in sorted(sat_needed):
        st_s, dim_s, sols_s, strad_s, _ni, _pr = solve_primal_vertex_exact(
            by_id[sid_s]["sign_matrix"], msolve_bin=msolve_bin, threads=threads,
            timeout=max(30.0, timeout or 30.0), saturate_interior=True,
        )
        assert st_s == "OK" and dim_s in (-1, 0) and not strad_s, f"Saturated vertex sid={sid_s} unresolved!"
        for sol in sols_s:
            if sid_s == best_winner["sid"] and sol["lam_lo"] <= best_winner["lam_hi"] and best_winner["lam_lo"] <= sol["lam_hi"]:
                continue
            assert sol["lam_hi"] < best_winner["lam_lo"], f"Saturated vertex sid={sid_s} >= winner!"
            non_winning_sols.append({
                "sid": sid_s, "kind": "SATURATED_INTERIOR",
                "lam_lo": frac_str(sol["lam_lo"]), "lam_hi": frac_str(sol["lam_hi"]),
            })

    win_sig = by_id[best_winner["sid"]]["sign_matrix"]
    minpoly = extract_minpoly_exact(win_sig, best_winner["lam_lo"], best_winner["lam_hi"], msolve_bin=msolve_bin, threads=threads)
    witness_100, poly_M = polish_vertex_witness_mpmath(
        win_sig, best_winner["box"], best_winner["var_names"], minpoly["coeffs_asc_int"], dps=max(120, dps)
    )
    print(
        f"[prove_m3_path_a] Stage A OK: winner sid={best_winner['sid']} | "
        f"deg(k)={minpoly['degree']} P_lambda(k)={minpoly['expr_sympy']} | "
        f"deg(M)={poly_M['degree']} P_M(M)={poly_M['expr_sympy']}",
        file=sys.stderr, flush=True,
    )

    lam_cut = float(np.nextafter(float(best_winner["lam_lo"]), -np.inf))
    lam_cut_frac = Fraction.from_float(lam_cut)
    assert lam_cut_frac <= best_winner["lam_lo"]

    # --- Stage B: Exact Trace Closure (3 | n) OR Audited Path A v5.1 ---
    t_b = time.perf_counter()
    exact_trace_r0 = False
    if n % 3 == 0 and best_winner["lam_lo"] == Fraction(n // 3, 1):
        # Every mixed row satisfies ||u_hat_i||_2^2 < ||u_hat_i||_1^2 = 1 on its strict interior,
        # so 3*lambda = sum ||u_hat_i||_2^2 < n = 3q => lambda < q = lambda* unconditionally.
        for s in non_vertices:
            has_mixed = any(sum(1 for v in row if v != 0) >= 2 for row in s["sign_matrix"])
            assert has_mixed, f"Unexpected pure-only non-vertex stratum sid={s['stratum_id']}!"
        exact_trace_r0 = True
        b_results = [
            {"sid": int(s["stratum_id"]), "dof": int(s["stats"]["combinatorial_dof"]),
             "status": "PROVEN_EXCLUDED", "evals": 0, "max_q": 0, "leaves": 0, "refuted": 0, "wall": 0.0}
            for s in non_vertices
        ]
        b_wall = time.perf_counter() - t_b
        b_counts = Counter(r["status"] for r in b_results)
        survivors = []
        total_evals_b = 0
        total_refuted_b = 0
        max_q_b = 0
        print(
            f"[prove_m3_path_a] Stage B exact Trace Identity closure (3 | {n}): "
            f"all {len(non_vertices)} mixed strata satisfy lambda < {n // 3} unconditionally ({b_wall:.4f}s)",
            file=sys.stderr, flush=True,
        )
    else:
        tasks = [
            (int(s["stratum_id"]), int(s["stats"]["combinatorial_dof"]), s["sign_matrix"], lam_cut, timeout)
            for s in non_vertices
        ]
        if len(tasks) >= 200:
            random.Random(0).shuffle(tasks)

        b_results = []
        n_tasks = len(tasks)
        log_step = 500 if n_tasks >= 2000 else (100 if n_tasks >= 200 else 0)
        done_b = 0
        excl_b = 0
        surv_b = 0
        evals_b = 0
        last_log = t_b

        def _record_b(res):
            nonlocal done_b, excl_b, surv_b, evals_b, last_log
            b_results.append(res)
            done_b += 1
            evals_b += res["evals"]
            if res["status"] == "PROVEN_EXCLUDED":
                excl_b += 1
            else:
                surv_b += 1
                if surv_b <= 25:
                    print(
                        f"[prove_m3_path_a]   Stage B survivor sid={res['sid']} (dof={res['dof']}) -> "
                        f"{res['status']} evals={res['evals']} wall={res['wall']:.2f}s",
                        file=sys.stderr, flush=True,
                    )
            now = time.perf_counter()
            if done_b < n_tasks and (
                (log_step > 0 and done_b % log_step == 0) or (now - last_log) >= 30.0
            ):
                elapsed = now - t_b
                rate = done_b / elapsed if elapsed > 0 else 0.0
                eta = (n_tasks - done_b) / rate if rate > 0 else 0.0
                print(
                    f"[prove_m3_path_a]   Stage B [{done_b:5d}/{n_tasks}] ({100.0 * done_b / n_tasks:5.1f}%) | "
                    f"excl={excl_b} surv={surv_b} | evals={evals_b} | elapsed={elapsed:.1f}s | eta={eta:.1f}s",
                    file=sys.stderr, flush=True,
                )
                last_log = now

        if tasks:
            if workers <= 1:
                for t in tasks:
                    _record_b(_path_a_worker(t))
            else:
                with ProcessPoolExecutor(max_workers=min(workers, len(tasks))) as pool:
                    for f in as_completed([pool.submit(_path_a_worker, t) for t in tasks]):
                        _record_b(f.result())

        b_wall = time.perf_counter() - t_b
        b_counts = Counter(r["status"] for r in b_results)
        survivors = sorted([r for r in b_results if r["status"] != "PROVEN_EXCLUDED"], key=lambda r: r["sid"])
        total_evals_b = sum(r["evals"] for r in b_results)
        total_refuted_b = sum(r["refuted"] for r in b_results)
        max_q_b = max((r["max_q"] for r in b_results), default=0)
        print(
            f"[prove_m3_path_a] Stage B done in {b_wall:.2f}s | excluded={b_counts['PROVEN_EXCLUDED']}/{len(non_vertices)} | "
            f"survivors={len(survivors)} | evals={total_evals_b}",
            file=sys.stderr, flush=True,
        )

    # --- Stage C: Exact Fraction Generic msolve + Degenerate Path A ---
    stage_c_records = []
    blockers = []
    stage_c_subopt = 0
    stage_c_nonint = 0
    stage_c_dual_inf = 0

    for r in survivors:
        sid = r["sid"]
        sig = by_id[sid]["sign_matrix"]
        _p0, _t20, _t30 = decompose_active_types(sig)
        if len(_t30) >= 1:
            mvars, mpolys, tinfo = build_bspace_r_sat(sig, sat_detB=True)
            box_checker = verify_bspace_box_fraction
        else:
            mvars, mpolys, tinfo = build_2nz_generic_ideal(sig)
            box_checker = verify_2nz_box_fraction
        vnames = [v.name for v in mvars]

        gen_ok = False
        box_verdicts = []
        used_prec = 256
        mres = None
        for prec in (256, 512):
            used_prec = prec
            mres = run_msolve_boxes(mvars, mpolys, msolve_bin, threads, prec, max(60.0, timeout or 60.0))
            if mres["status"] != "OK" or mres["dim"] not in (-1, 0):
                break
            box_verdicts = [box_checker(bx, vnames, tinfo, best_winner["lam_lo"]) for bx in mres["boxes"]]
            if all(v["verdict"] != "SURVIVING_CANDIDATE" for v in box_verdicts):
                gen_ok = True
                break

        dres = exclude_stratum_v51(sig, lam_cut, only_degenerate=True, timeout=max(30.0, timeout or 30.0))
        deg_ok = (dres["status"] == "PROVEN_EXCLUDED")

        for v in box_verdicts:
            if v["verdict"] == "EXCLUDED_SUBOPTIMAL":
                stage_c_subopt += 1
            elif v["verdict"] == "EXCLUDED_NON_INTERIOR":
                stage_c_nonint += 1
            elif v["verdict"] == "EXCLUDED_DUAL_INFEASIBLE":
                stage_c_dual_inf += 1

        print(
            f"[prove_m3_path_a] Stage C sid={sid}: generic={mres['status']}/dim={mres['dim']} ({used_prec}b, {mres['wall_s']:.2f}s) "
            f"| degenerate(PathA)={dres['status']} ({dres['wall']:.2f}s)",
            file=sys.stderr, flush=True,
        )
        if not (gen_ok and deg_ok):
            blockers.append(f"Stage C survivor sid={sid} unresolved (gen_ok={gen_ok}, deg_ok={deg_ok}).")

        stage_c_records.append({
            "sid": sid,
            "generic_msolve": {
                "vars": len(mvars), "precision_bits": used_prec,
                "status": mres["status"], "dim": mres["dim"],
                "wall_s": round(mres["wall_s"], 4), "box_verdicts": box_verdicts,
            },
            "degenerate_path_a": {
                "status": dres["status"], "evals": dres["evals"],
                "refuted_leaves": dres["refuted"], "wall_s": round(dres["wall"], 4),
            },
        })

    status = "EXACT_GLOBAL_PROVEN" if not blockers else "INCOMPLETE_UNRESOLVED"
    total_wall = time.perf_counter() - t_all

    # Compute exact M_box_exact strings via high-precision conservative rounding from [lam_lo, lam_hi]
    with mp.workdps(140):
        lam_lo_mp = mp.mpf(best_winner["lam_lo"].numerator) / mp.mpf(best_winner["lam_lo"].denominator)
        lam_hi_mp = mp.mpf(best_winner["lam_hi"].numerator) / mp.mpf(best_winner["lam_hi"].denominator)
        m_lo_str = mp.nstr(1 / mp.sqrt(lam_hi_mp), 50)
        m_hi_str = mp.nstr(1 / mp.sqrt(lam_lo_mp), 50)

    stratum_status_counts = {
        "STAGE_A_WINNING_VERTEX": 1,
        "STAGE_A_EXCLUDED_VERTEX": len(rigid_vertices) - 1,
        "STAGE_B_PATH_A_EXCLUDED": b_counts["PROVEN_EXCLUDED"],
        "STAGE_C_EXCLUDED": len(survivors) - len(blockers),
    }
    if blockers:
        stratum_status_counts["STAGE_C_UNRESOLVED"] = len(blockers)

    report = {
        "schema_version": "1.0",
        "m": m,
        "n": n,
        "status": status,
        "engine": "path_a_v51",
        "assumptions": {"symmetry_reduced": False, "imposed_equalities": []},
        "manifest": {
            "path": str(strata_path),
            "sha256": manifest_sha,
            "total_strata": len(strata),
            "inactive_policy": "Universal Theorem B (|J|=0 unconditionally proven for all m=3, n >= 3)",
        },
        # Standard run_global.py summary fields
        "coverage": {
            "manifest_total_strata": len(strata),
            "loaded_unique_strata": len(strata),
            "stratum_status_counts": stratum_status_counts,
        },
        "candidate_summary": {
            "total_surviving_from_strata": 1 + len(non_winning_sols) + stage_c_subopt,
            "certified_local_optima": 1,
            "pruned_suboptimal_exact": len(non_winning_sols) + stage_c_subopt,
            "rejected_nonoptimal": stage_c_nonint + stage_c_dual_inf,
            "inconclusive_or_error": len(blockers),
        },
        "global_optimum": {
            "lambda_exact_str": witness_100["lambda_str"],
            "M_exact_str": witness_100["M_str"],
            "M_box_exact": [m_lo_str, m_hi_str],
            "lambda_box_exact": [frac_str(best_winner["lam_lo"]), frac_str(best_winner["lam_hi"])],
            "poly_lambda": {k: v for k, v in minpoly.items() if k not in ("coeffs_asc_int", "deriv_nonzero")},
            "poly_M": poly_M,
            "num_optimal_solutions": 1,
            "num_distinct_magnitude_orbits": 1,
            "solutions": [
                {
                    "stratum_id": best_winner["sid"],
                    "solution_id": 0,
                    "certification_type": "REGIME_A_RIGID_VERTEX_EXACT_KKT",
                    "stiefel_max_residual": witness_100["residuals"]["stiefel_inf"],
                    "minpoly_lambda_residual": witness_100["residuals"]["minpoly_abs"],
                    "U_exact_str": witness_100["U_str"],
                }
            ],
        },
        "suboptimal_certified_local_minima": [],
        "global_proof_blockers": blockers,
        # Hardened Path A audit certificate fields
        "winning_stratum_id": best_winner["sid"],
        "winning_minimal_polynomial": {
            "variable": "lambda",
            "definition": "lambda = 1 / M^2",
            "degree": minpoly["degree"],
            "coeffs_asc": minpoly["coeffs_asc"],
            "extraction_method": "msolve_block_elimination_exact_factor_bracket",
            "isolating_interval_fraction": [frac_str(best_winner["lam_lo"]), frac_str(best_winner["lam_hi"])],
            "derivative_nonzero_on_interval": minpoly["deriv_nonzero"],
        },
        "witness_100digits": witness_100,
        "stage_a_vertices": {
            "count": len(vertices),
            "records": vertex_records,
            "non_winning_interior_solutions": non_winning_sols,
            "strict_separation_verified": True,
        },
        "stage_b_path_a": {
            "engine": "Exact Trace Identity (3 | n)" if exact_trace_r0 else "Audited Path A v5.1 (outward IEEE-754 + multiplicity-sound batch leaf refuter)",
            "exact_trace_closure": exact_trace_r0,
            "compactness_bound": "||Gamma||_F <= 3 (exact Theorem 1 bound for m=3)",
            "lam_cut_float64": lam_cut,
            "lam_cut_hex": lam_cut.hex(),
            "lam_cut_fraction": frac_str(lam_cut_frac),
            "total_non_vertex_strata": len(non_vertices),
            "proven_excluded": b_counts["PROVEN_EXCLUDED"],
            "survivors_sent_to_stage_c": [r["sid"] for r in survivors],
            "total_boxes_evaluated": total_evals_b,
            "total_corner_refuted_leaves": total_refuted_b,
            "max_queue_boxes": max_q_b,
            "wall_s": round(b_wall, 4),
        },
        "stage_c_survivors": stage_c_records,
        "timing": {"total_wall_s": round(total_wall, 4), "workers": workers, "threads": threads},
    }

    out_p = Path(out_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    out_p.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    if status == "EXACT_GLOBAL_PROVEN":
        audit_global_report(out_p, strata_path)
        print(
            f"[prove_m3_path_a] DONE ({m}, {n}) in {total_wall:.2f}s | status=EXACT_GLOBAL_PROVEN | audit=PASS -> {out_p}",
            file=sys.stderr, flush=True,
        )
    else:
        print(
            f"[prove_m3_path_a] INCOMPLETE ({m}, {n}) in {total_wall:.2f}s | blockers={blockers}",
            file=sys.stderr, flush=True,
        )
    return report


def main():
    parser = argparse.ArgumentParser(description="Hardened Path A v5.1 global optimality prover for m=3, r in {0, 1}.")
    parser.add_argument("--strata", required=True, help="Path to strata_003_NNN.json from enum_strata.py.")
    parser.add_argument("--out", required=True, help="Output path for global_003_NNN.json.")
    parser.add_argument("--workers", type=int, default=6, help="Worker processes for Stage B (default: 6).")
    parser.add_argument("--threads", type=int, default=4, help="msolve threads for Stages A & C (default: 4).")
    parser.add_argument("--msolve-bin", default="msolve", help="msolve executable (default: msolve).")
    parser.add_argument("--dps", type=int, default=140, help="Decimal precision for witness polishing (default: 140).")
    parser.add_argument("--stratum-timeout", type=float, default=30.0, help="Per-stratum timeout in seconds (default: 30).")
    args = parser.parse_args()

    report = prove_manifest(
        args.strata,
        args.out,
        workers=max(1, args.workers),
        threads=max(1, args.threads),
        msolve_bin=args.msolve_bin,
        dps=args.dps,
        timeout=args.stratum_timeout,
    )
    if report["status"] != "EXACT_GLOBAL_PROVEN":
        sys.exit(2)


if __name__ == "__main__":
    main()