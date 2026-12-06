#!/usr/bin/env python3
"""
solve_stratum.py — Zero-empirical-data exact real-root solver for a single
canonical active-set stratum (I, sigma) produced by enum_strata.py.

Reads a stratum JSON from stdin (or --in FILE) — accepting either a single
stratum object (e.g., from `enum_strata.py --format jsonl`) or a full
`enum_strata.py` JSON file together with `--stratum-id K` — and performs:

  1. Builds the zero-assumption primal active-set ideal (`PRIMAL_VERTEX`) via
     deterministic canonical linear L1 elimination (no empirical matrix U).
  2. Queries exact algebraic dimension and isolates ALL real solutions over Q
     via `msolve` (default, exact dyadic isolating boxes) or `sympy` (pure-Python
     fallback for small ideals).
  3. Automatic algebraic dimension escalation:
       - dim == -1 : stratum is provably empty over C -> EMPTY.
       - dim == 0  : isolate all real solutions.
       - dim > 0   : automatically apply M != 0 saturation (disable via `--no-saturate-M`), then
                     escalate to the coupled Theorem 1 primal-dual KKT ideal
                     (`PRIMAL_DUAL_KKT`, with all mu_i and L_{m-1,m-1}
                     analytically eliminated) and re-solve.
  4. Filters every isolated real box using exact rational interval arithmetic
     (`fractions.Fraction`) against the strict stratum inequalities:
       - M > 0 and every free variable x_{i,j} > 0,
       - every linearly substituted active entry M - sum x_{i,j} > 0,
       - every inactive row satisfies ||u_i||_1 < M,
       - (optional global cutoff) M^2 < 1/q when r > 0 (or M <= M_max),
       - (in KKT mode) mu_i >= 0 and |(U*Lambda)_{ij}| <= mu_i at zeros.
  5. Emits structured JSON on stdout (or JSONL of ready-to-pipe solutions via
     `--emit-solutions-jsonl` / `--emit-solution IDX`) compatible directly with
     `eliminate.py` and `certify.py`.
"""

import argparse
from fractions import Fraction
import json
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

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


# ---------------------------------------------------------------------------
# Input loading
# ---------------------------------------------------------------------------

def load_stratum(data, stratum_id=0):
    """Load a single stratum dict from either enum_strata.py JSON or a single stratum object."""
    if "strata" in data:
        strata = data["strata"]
        if not isinstance(strata, list) or len(strata) == 0:
            raise ValueError("Input JSON has an empty 'strata' list.")
        # Match by explicit stratum_id field first, else index
        for rec in strata:
            if rec.get("stratum_id") == stratum_id:
                rec_copy = dict(rec)
                rec_copy.setdefault("assumptions", data.get("assumptions", {}))
                return rec_copy
        if 0 <= stratum_id < len(strata):
            rec_copy = dict(strata[stratum_id])
            rec_copy.setdefault("assumptions", data.get("assumptions", {}))
            return rec_copy
        raise ValueError(f"stratum-id {stratum_id} not found (available: 0..{len(strata) - 1}).")

    if "sign_matrix" in data and "active_rows" in data:
        return dict(data)

    raise ValueError("Input JSON must contain either 'strata' or ('sign_matrix', 'active_rows').")


# ---------------------------------------------------------------------------
# Zero-assumption symbolic ideal construction (purely combinatorial, no U)
# ---------------------------------------------------------------------------

def clear_denominators_and_primitive(polys, variables):
    """Return deduplicated expanded primitive integer-coefficient polynomials over Z."""
    cleaned = []
    seen = set()
    for expr in polys:
        p_qq = sp.Poly(sp.expand(sp.cancel(expr)), *variables, domain=sp.QQ)
        if p_qq.is_zero:
            continue
        _, p_zz = p_qq.clear_denoms(convert=True)
        _, p_prim = p_zz.primitive()
        if p_prim.LC() < 0:
            p_prim = -p_prim
        e_clean = sp.expand(p_prim.as_expr())
        key = str(e_clean)
        if key not in seen:
            seen.add(key)
            cleaned.append(e_clean)
    return cleaned


def build_primal_ideal_from_stratum(m, n, active_rows, inactive_rows, sign_matrix):
    """
    Build the exact zero-assumption primal Stiefel ideal after deterministic
    canonical linear elimination of all active-row L1 bounds:
      - Pure active row (1 nonzero at j0): x_{i,j0} = M.
      - Mixed active row (k >= 2 nonzeros): eliminate the LAST nonzero column
        j* via x_{i,j*} = M - sum_{j != j*} x_{i,j}.
      - Inactive row: keep all nonzero entries as independent positive variables.
    Target variable M is placed LAST.
    """
    M_sym = sp.Symbol("M")
    active_set = set(active_rows)

    free_syms = []
    linear_subs = {}
    elim_specs = []   # list of (row_idx, j_elim, [kept_var_names])
    inact_specs = []  # list of (row_idx, [var_names])
    U_sym = sp.zeros(n, m)

    for i in range(n):
        nz_cols = [j for j in range(m) if sign_matrix[i][j] != 0]
        if not nz_cols:
            raise ValueError(f"Row {i} is a zero row (violates Theorem A).")

        if i in active_set:
            if len(nz_cols) == 1:
                j0 = nz_cols[0]
                U_sym[i, j0] = int(sign_matrix[i][j0]) * M_sym
                linear_subs[f"x_{i}_{j0}"] = "M"
            else:
                j_elim = nz_cols[-1]
                kept_syms = []
                for j in nz_cols[:-1]:
                    sym = sp.Symbol(f"x_{i}_{j}")
                    free_syms.append(sym)
                    U_sym[i, j] = int(sign_matrix[i][j]) * sym
                    kept_syms.append(sym)
                elim_expr = M_sym - sum(kept_syms)
                linear_subs[f"x_{i}_{j_elim}"] = str(elim_expr)
                U_sym[i, j_elim] = int(sign_matrix[i][j_elim]) * elim_expr
                elim_specs.append((i, j_elim, [s.name for s in kept_syms]))
        else:
            row_vars = []
            for j in nz_cols:
                sym = sp.Symbol(f"x_{i}_{j}")
                free_syms.append(sym)
                U_sym[i, j] = int(sign_matrix[i][j]) * sym
                row_vars.append(sym.name)
            inact_specs.append((i, row_vars))

    primal_vars = free_syms + [M_sym]

    G = U_sym.T * U_sym - sp.eye(m)
    primal_polys = []
    dropped = []
    for p in range(m):
        for q in range(p, m):
            expr = sp.expand(G[p, q])
            if expr == 0:
                dropped.append([p, q])
            else:
                primal_polys.append(expr)

    primal_polys = clear_denominators_and_primitive(primal_polys, primal_vars)
    return U_sym, primal_vars, primal_polys, linear_subs, elim_specs, inact_specs, dropped


def build_kkt_ideal_from_primal(U_sym, primal_vars, primal_polys, active_rows, inactive_rows, sign_matrix, linear_subs):
    """
    Escalate to the coupled Theorem 1 primal-dual ideal (zero symmetry assumptions):
      - Symmetric Lambda in S^m with L_{m-1,m-1} = M - sum_{k=0}^{m-2} L_{k,k}
      - All row multipliers eliminated via mu_i = sigma_{i,j0} * (U*Lambda)_{i,j0}
      - Intra-row stationarity: sigma_{i,j}*(U*Lambda)_{i,j} - mu_i = 0
      - Kernel Lock: (U*Lambda)_{i,j} = 0 on inactive rows
      - Normalization: sum_{i in I} mu_i - 1 = 0
    """
    n, m = U_sym.shape
    M_sym = primal_vars[-1]
    assert M_sym.name == "M"

    lam_syms = []
    Lam = sp.zeros(m, m)
    diag_kept = []

    for p in range(m):
        for q in range(p, m):
            if p == m - 1 and q == m - 1:
                continue
            sym = sp.Symbol(f"L_{p}_{q}")
            lam_syms.append(sym)
            Lam[p, q] = sym
            Lam[q, p] = sym
            if p == q:
                diag_kept.append(sym)

    L_last_expr = M_sym - sum(diag_kept)
    Lam[m - 1, m - 1] = L_last_expr
    kkt_subs = dict(linear_subs)
    kkt_subs[f"L_{m - 1}_{m - 1}"] = str(L_last_expr)

    UL = U_sym * Lam
    kkt_polys = list(primal_polys)
    mu_exprs = {}

    for i in active_rows:
        nz_cols = [j for j in range(m) if sign_matrix[i][j] != 0]
        j0 = nz_cols[0]
        s0 = int(sign_matrix[i][j0])
        mu_i = sp.expand(s0 * UL[i, j0])
        mu_exprs[i] = mu_i
        kkt_subs[f"mu_{i}"] = str(mu_i)
        for j in nz_cols[1:]:
            sj = int(sign_matrix[i][j])
            eq = sp.expand(sj * UL[i, j] - mu_i)
            if eq != 0:
                kkt_polys.append(eq)

    for i in inactive_rows:
        for j in range(m):
            eq = sp.expand(UL[i, j])
            if eq != 0:
                kkt_polys.append(eq)

    norm_eq = sp.expand(sum(mu_exprs.values()) - 1)
    if norm_eq != 0:
        kkt_polys.append(norm_eq)

    all_vars = primal_vars[:-1] + lam_syms + [M_sym]
    kkt_polys = clear_denominators_and_primitive(kkt_polys, all_vars)
    return all_vars, kkt_polys, kkt_subs, Lam, UL, mu_exprs


def add_M_saturation(variables, polys):
    """Add Rabinowitsch variable t_M with M * t_M - 1 = 0 (forces M != 0)."""
    M_sym = variables[-1]
    t_sym = sp.Symbol("t_M")
    sat_vars = variables[:-1] + [t_sym, M_sym]
    sat_polys = clear_denominators_and_primitive(list(polys) + [M_sym * t_sym - 1], sat_vars)
    return sat_vars, sat_polys


def build_m2_odd_kkt_collapsed_ideal(n, active_rows, inactive_rows, sign_matrix):
    """
    Exact zero-assumption Theorem 1 KKT collapse for m = 2, odd n = 2q + 1
    under the global cutoff M^2 < 1/q (all-active strata with k_+ >= 1, k_- >= 1):

      - On Case B (M^2 - 4*L_{0,1}^2 = 0, M > 0), rank(Gamma) = 1 forces
        lambda <= (n - min(k_+, k_-))/2 <= (n - 1)/2 = q (i.e., M^2 >= 1/q),
        strictly suboptimal globally.
      - Saturating M*(M^2 - 4*L_{0,1}^2)*t_deg - 1 = 0 restricts without loss
        to Case A, where Theorem 1 intra-row stationarity
          (M - 2*L_{0,1})*x_i = M*(M - L_{0,0} - L_{0,1})   (i in R_+)
          (M + 2*L_{0,1})*x_j = M*(M - L_{0,0} + L_{0,1})   (j in R_-)
        algebraically forces x_i = x_p (all i in R_+) and x_j = x_m (all j in R_-).

    For every odd n = 2q + 1, the resulting 6-variable ideal in
    [x_p, x_m, L_0_0, L_0_1, t_deg, M] is guaranteed strictly 0-dimensional
    over C (at most 4 complex roots), independent of n.
    """
    if len(inactive_rows) != 0 or (n % 2 != 1):
        return None

    pure0, pure1, r_plus, r_minus = [], [], [], []
    for i in range(n):
        s0, s1 = int(sign_matrix[i][0]), int(sign_matrix[i][1])
        if s0 != 0 and s1 == 0:
            pure0.append(i)
        elif s0 == 0 and s1 != 0:
            pure1.append(i)
        elif s0 * s1 > 0:
            r_plus.append(i)
        elif s0 * s1 < 0:
            r_minus.append(i)
        else:
            return None

    p0, p1 = len(pure0), len(pure1)
    kp, km = len(r_plus), len(r_minus)
    if kp < 1 or km < 1:
        return None

    x_p = sp.Symbol("x_p")
    x_m = sp.Symbol("x_m")
    L00 = sp.Symbol("L_0_0")
    L01 = sp.Symbol("L_0_1")
    t_deg = sp.Symbol("t_deg")
    M_sym = sp.Symbol("M")

    U_sym = sp.zeros(n, 2)
    linear_subs = {"L_1_1": str(M_sym - L00)}
    primal_var_map = {}
    elim_specs = []

    mu_p = sp.expand(x_p * L00 + (M_sym - x_p) * L01)
    mu_m = sp.expand(x_m * L00 - (M_sym - x_m) * L01)
    mu_pure0 = sp.expand(M_sym * L00)
    mu_pure1 = sp.expand(M_sym * (M_sym - L00))

    for i in pure0:
        s0 = int(sign_matrix[i][0])
        U_sym[i, 0] = s0 * M_sym
        linear_subs[f"x_{i}_0"] = "M"
        linear_subs[f"mu_{i}"] = str(mu_pure0)

    for i in pure1:
        s1 = int(sign_matrix[i][1])
        U_sym[i, 1] = s1 * M_sym
        linear_subs[f"x_{i}_1"] = "M"
        linear_subs[f"mu_{i}"] = str(mu_pure1)

    for i in r_plus:
        s0, s1 = int(sign_matrix[i][0]), int(sign_matrix[i][1])
        U_sym[i, 0] = s0 * x_p
        U_sym[i, 1] = s1 * (M_sym - x_p)
        primal_var_map[(i, 0)] = "x_p"
        elim_specs.append((i, 1, ["x_p"]))
        linear_subs[f"x_{i}_0"] = "x_p"
        linear_subs[f"x_{i}_1"] = str(M_sym - x_p)
        linear_subs[f"mu_{i}"] = str(mu_p)

    for i in r_minus:
        s0, s1 = int(sign_matrix[i][0]), int(sign_matrix[i][1])
        U_sym[i, 0] = s0 * x_m
        U_sym[i, 1] = s1 * (M_sym - x_m)
        primal_var_map[(i, 0)] = "x_m"
        elim_specs.append((i, 1, ["x_m"]))
        linear_subs[f"x_{i}_0"] = "x_m"
        linear_subs[f"x_{i}_1"] = str(M_sym - x_m)
        linear_subs[f"mu_{i}"] = str(mu_m)

    G00 = p0 * M_sym ** 2 + kp * x_p ** 2 + km * x_m ** 2 - 1
    G01 = kp * x_p * (M_sym - x_p) - km * x_m * (M_sym - x_m)
    G11 = p1 * M_sym ** 2 + kp * (M_sym - x_p) ** 2 + km * (M_sym - x_m) ** 2 - 1
    stat_p = (M_sym - 2 * L01) * x_p - M_sym * (M_sym - L00 - L01)
    stat_m = (M_sym + 2 * L01) * x_m - M_sym * (M_sym - L00 + L01)
    norm_eq = p0 * mu_pure0 + p1 * mu_pure1 + kp * mu_p + km * mu_m - 1
    sat_eq = M_sym * (M_sym ** 2 - 4 * L01 ** 2) * t_deg - 1

    variables = [x_p, x_m, L00, L01, t_deg, M_sym]
    polys = clear_denominators_and_primitive(
        [G00, G01, G11, stat_p, stat_m, norm_eq, sat_eq],
        variables,
    )
    return U_sym, variables, polys, linear_subs, elim_specs, primal_var_map


# ---------------------------------------------------------------------------
# Exact msolve real-root isolation parser & runner
# ---------------------------------------------------------------------------

_MSOLVE_SOL_TOK_RE = re.compile(
    r"\s*(?:"
    r"(#[^\n]*)"                           # comment
    r"|(\[|\]|,|:)"                        # punctuation
    r"|'([^']*)'"                          # quoted string
    r"|(-?\d+)\s*/\s*2\^(\d+)"             # dyadic rational a / 2^k
    r"|(-?\d+)\s*/\s*(\d+)"                # general rational a / b
    r"|(-?\d+)"                            # integer
    r")"
)


def parse_msolve_real_solutions(text):
    """
    Safe recursive-descent parser for default `msolve` real-solution output:
      - [-1]:                                  -> dim = -1 (empty over C)
      - [1, nvars, dim, ...]:                  -> dim > 0  (positive-dimensional)
      - [0, [L, [box_1, box_2, ...], ...]]:    -> dim = 0, exact list of boxes,
        where each box is [(Fraction(lo), Fraction(hi)), ...] in input var order.
    Handles comments, trailing ':', integers, fractions a/b, and dyadic rationals a / 2^k.
    """
    text = text.strip()
    tokens = []
    pos = 0
    n = len(text)
    while pos < n:
        m = _MSOLVE_SOL_TOK_RE.match(text, pos)
        if not m:
            snippet = text[pos : pos + 50].replace("\n", "\\n")
            raise ValueError(f"Unexpected token in msolve output at pos {pos}: {snippet!r}")
        pos = m.end()
        comment, punct, qstr, dy_num, dy_exp, fr_num, fr_den, int_s = m.groups()
        if comment is not None or punct == ":":
            continue
        if punct is not None:
            tokens.append(("P", punct))
        elif qstr is not None:
            tokens.append(("S", qstr))
        elif dy_num is not None:
            tokens.append(("Q", Fraction(int(dy_num), 1 << int(dy_exp))))
        elif fr_num is not None:
            tokens.append(("Q", Fraction(int(fr_num), int(fr_den))))
        elif int_s is not None:
            tokens.append(("Q", Fraction(int(int_s), 1)))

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
                raise ValueError(f"Expected ',' or ']' in msolve output, got {tokens[idx]}.")
        elif kind in ("Q", "S"):
            idx += 1
            return val
        else:
            raise ValueError(f"Unexpected token {tokens[idx]} in msolve output.")

    parsed = parse_val()
    if not isinstance(parsed, list) or len(parsed) < 1:
        raise ValueError("Malformed top-level msolve output.")

    flag = int(parsed[0])
    if flag == -1:
        return -1, []
    if flag > 0:
        # msolve positive-dim format: [1, nvars, dim, ...] or [1, dim, ...]
        dim_est = int(parsed[2]) if len(parsed) >= 3 and isinstance(parsed[2], Fraction) else flag
        return max(1, dim_est), []
    if flag != 0:
        raise ValueError(f"Unexpected msolve top-level flag: {flag}")

    # Zero-dimensional: [0, [num_lists, list_1, ..., list_L]]
    if len(parsed) < 2 or not isinstance(parsed[1], list) or len(parsed[1]) < 1:
        return 0, []

    sol_block = parsed[1]
    num_lists = int(sol_block[0])
    if num_lists == 0:
        return 0, []

    boxes = []
    # sol_block[1:] contains `num_lists` lists of solutions (usually num_lists == 1)
    for sol_list in sol_block[1 : 1 + num_lists]:
        if not isinstance(sol_list, list):
            continue
        for sol in sol_list:
            # Each sol is [[lo_0, hi_0], [lo_1, hi_1], ...]
            box = []
            for iv in sol:
                if not isinstance(iv, list) or len(iv) != 2:
                    raise ValueError(f"Expected [lo, hi] interval in msolve box, got {iv!r}")
                lo, hi = iv[0], iv[1]
                if lo > hi:
                    lo, hi = hi, lo
                box.append((lo, hi))
            boxes.append(box)

    return 0, boxes


def solve_ideal_msolve(
    variables,
    polys,
    msolve_bin="msolve",
    threads=1,
    precision_bits=128,
    export_path=None,
    timeout=None,
):
    exe = shutil.which(msolve_bin)
    if exe is None:
        raise FileNotFoundError(
            f"Backend 'msolve' requested, but '{msolve_bin}' was not found on PATH."
        )

    ms_text = (
        ", ".join(v.name for v in variables)
        + "\n0\n"
        + ",\n".join(str(p).replace("**", "^") for p in polys)
        + "\n"
    )

    with tempfile.TemporaryDirectory(prefix="rupert_stratum_") as tmpdir:
        in_path = Path(export_path) if export_path else Path(tmpdir) / "stratum.ms"
        out_path = Path(tmpdir) / "stratum.sol"
        in_path.write_text(ms_text, encoding="utf-8")

        cmd = [
            exe,
            "-t", str(max(1, threads)),
            "-p", str(max(32, precision_bits)),
            "-f", str(in_path),
            "-o", str(out_path),
        ]
        proc = subprocess.run(cmd, text=True, capture_output=True, timeout=timeout)
        if proc.returncode != 0:
            raise RuntimeError(
                f"msolve exited with code {proc.returncode}.\n"
                f"stderr: {proc.stderr.strip()}\nstdout: {proc.stdout.strip()}"
            )
        sol_text = out_path.read_text(encoding="utf-8")

    return parse_msolve_real_solutions(sol_text)


# ---------------------------------------------------------------------------
# Pure-Python SymPy fallback real-root isolator (for small 0-dim ideals)
# ---------------------------------------------------------------------------

def _real_roots_poly_mp(coeffs_asc_mp, dps=40):
    """Find all distinct real roots of a univariate polynomial with mpmath coefficients."""
    # Trim leading near-zero terms
    tol_lead = mp.mpf(10) ** (-int(0.6 * dps))
    c = list(coeffs_asc_mp)
    while len(c) > 1 and abs(c[-1]) <= tol_lead:
        c.pop()
    if len(c) <= 1:
        return []
    desc = list(reversed(c))
    try:
        roots = mp.polyroots(desc, maxsteps=200, extraprec=30)
    except Exception:
        return []
    imag_tol = mp.mpf(10) ** (-int(0.45 * dps))
    real_r = [r.real for r in roots if abs(r.imag) <= imag_tol]
    # Deduplicate roots within 1e-12
    real_r.sort()
    dedup = []
    for r in real_r:
        if not dedup or abs(r - dedup[-1]) > mp.mpf("1e-12"):
            dedup.append(r)
    return dedup


def solve_ideal_sympy(variables, polys, precision_bits=96):
    """
    Exact dimension check (grevlex Groebner basis) + FGLM -> lex + recursive
    real-solution isolation for small zero-dimensional ideals.
    """
    gb_gr = sp.groebner(polys, *variables, order="grevlex")
    if list(gb_gr) == [1]:
        return -1, []
    if not gb_gr.is_zero_dimensional:
        return 1, []

    R, *_ = ring(variables, sp.QQ, order=grevlex)
    G_ring = [R.from_expr(g) for g in gb_gr]
    G_lex = [g.as_expr() for g in matrix_fglm(G_ring, R, lex)]

    # Group lex basis polynomials by their highest variable (smallest index in variables)
    n_vars = len(variables)
    var_to_idx = {v: i for i, v in enumerate(variables)}
    by_top = [[] for _ in range(n_vars)]
    for g in G_lex:
        if g == 0:
            continue
        top_idx = min(var_to_idx[s] for s in g.free_symbols)
        by_top[top_idx].append(g)

    dps = max(45, int(precision_bits * 0.35) + 15)
    check_tol = mp.mpf(10) ** (-int(0.4 * dps))
    half_width = Fraction(1, 1 << precision_bits)

    f_all = sp.lambdify(variables, polys, "mpmath")

    solutions_mp = []
    with mp.workdps(dps):
        def recurse(k, assigned):
            # Assign variables from last (n_vars - 1, i.e., M) down to 0
            if k < 0:
                vals = [assigned[i] for i in range(n_vars)]
                res_vals = f_all(*vals)
                if max(abs(mp.mpf(v)) for v in res_vals) <= check_tol:
                    solutions_mp.append(vals)
                return

            vk = variables[k]
            sub_map = {variables[j]: assigned[j] for j in range(k + 1, n_vars)}

            # Evaluate all lex polynomials whose top variable is vk
            cand_polys = []
            for g in by_top[k]:
                p_k = sp.Poly(g, vk)
                deg_k = p_k.degree()
                coeffs_desc = [mp.mpf(sp.N(c.subs(sub_map), dps)) for c in p_k.all_coeffs()]
                coeffs_asc = list(reversed(coeffs_desc))
                if any(abs(c) > check_tol for c in coeffs_asc):
                    cand_polys.append((deg_k, coeffs_asc))

            if not cand_polys:
                return

            # Pick lowest-degree non-vanishing polynomial at level k
            cand_polys.sort(key=lambda t: t[0])
            roots_k = _real_roots_poly_mp(cand_polys[0][1], dps=dps)

            for r in roots_k:
                # Verify all other level-k polynomials vanish at r
                ok = True
                for _, c_asc in cand_polys[1:]:
                    val = mp.mpf(0)
                    for c in reversed(c_asc):
                        val = val * r + c
                    if abs(val) > check_tol * max(mp.mpf(1), max(abs(c) for c in c_asc)):
                        ok = False
                        break
                if ok:
                    assigned[k] = r
                    recurse(k - 1, assigned)
                    del assigned[k]

        recurse(n_vars - 1, {})

    # Refine each real solution via mpmath Newton/QR and enclose in tight exact rational boxes
    J_sym = sp.Matrix(polys).jacobian(variables)
    J_mp = sp.lambdify(variables, J_sym, "mpmath")
    n_eq = len(polys)
    boxes = []
    with mp.workdps(dps + 25):
        for sol in solutions_mp:
            x = list(sol)
            for _ in range(15):
                fv = mp.matrix([mp.mpf(v) for v in f_all(*x)])
                if max(abs(fv[i]) for i in range(n_eq)) < mp.mpf(10) ** (-dps):
                    break
                try:
                    Jm = mp.matrix(J_mp(*x))
                    if n_eq == n_vars:
                        dx = mp.lu_solve(Jm, -fv)
                    else:
                        dx, _ = mp.qr_solve(Jm, -fv)
                    x = [x[i] + dx[i] for i in range(n_vars)]
                except Exception:
                    break
            # Convert each coordinate to exact dyadic box around refined root
            box = []
            scale = 1 << precision_bits
            for val in x:
                if abs(val) < mp.mpf(10) ** (-(dps - 5)):
                    box.append((Fraction(0), Fraction(0)))
                else:
                    nearest_int = int(mp.nint(val))
                    if abs(val - nearest_int) < mp.mpf(10) ** (-(dps - 5)):
                        box.append((Fraction(nearest_int), Fraction(nearest_int)))
                    else:
                        n_int = int(mp.nint(val * scale))
                        box.append((Fraction(n_int - 2, scale), Fraction(n_int + 2, scale)))
            boxes.append(box)

    # Deduplicate overlapping boxes
    dedup_boxes = []
    for b in boxes:
        overlap = False
        for ob in dedup_boxes:
            if all(not (b[i][1] < ob[i][0] or ob[i][1] < b[i][0]) for i in range(n_vars)):
                overlap = True
                break
        if not overlap:
            dedup_boxes.append(b)

    return 0, dedup_boxes


# ---------------------------------------------------------------------------
# Exact rational interval filtering against strict stratum inequalities
# ---------------------------------------------------------------------------

def _iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def _iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def _iv_mul(a, b):
    prods = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(prods), max(prods))


def _iv_scale(c_int, a):
    if c_int >= 0:
        return (c_int * a[0], c_int * a[1])
    return (c_int * a[1], c_int * a[0])


def filter_box_exact(
    box,
    var_names,
    elim_specs,
    inact_specs,
    m,
    n,
    active_rows,
    inactive_rows,
    sign_matrix,
    is_kkt,
    global_M_sq_ub=None,
    primal_var_map=None,
):
    """
    Evaluate all strict stratum inequalities using exact Fraction interval arithmetic.
    Returns (verdict, details) where verdict is:
      - 'IN'        : provably satisfies every strict stratum inequality
      - 'OUT'       : provably violates at least one inequality (boundary or wrong orthant)
      - 'AMBIGUOUS' : no inequality provably violated, but at least one straddles 0
    """
    iv_map = {name: box[k] for k, name in enumerate(var_names)}
    ambiguous_reasons = []

    def require_strictly_pos(iv, label):
        if iv[1] <= 0:
            return "OUT"
        if iv[0] <= 0:
            ambiguous_reasons.append(f"{label} straddles 0")
            return "AMBIGUOUS"
        return "IN"

    # 1. M > 0
    M_iv = iv_map["M"]
    st = require_strictly_pos(M_iv, "M")
    if st == "OUT":
        return "OUT", {"reason": "M <= 0"}

    # 2. Optional proven global upper bound M^2 < global_M_sq_ub (e.g., 1/q when r > 0)
    if global_M_sq_ub is not None:
        M_sq_lo = M_iv[0] * M_iv[0] if M_iv[0] > 0 else Fraction(0)
        M_sq_hi = M_iv[1] * M_iv[1] if M_iv[1] > 0 else Fraction(0)
        if M_sq_lo >= global_M_sq_ub:
            return "OUT", {"reason": f"M^2 >= {global_M_sq_ub} (fails global bound)"}
        if M_sq_hi >= global_M_sq_ub:
            ambiguous_reasons.append(f"M^2 straddles global cutoff {global_M_sq_ub}")

    # 3. Every free primal entry x_{i,j} > 0
    for name in var_names:
        if name.startswith("x_"):
            st = require_strictly_pos(iv_map[name], name)
            if st == "OUT":
                return "OUT", {"reason": f"{name} <= 0"}

    # 4. Every linearly eliminated active entry x_{i, j*} = M - sum(kept) > 0
    elim_ivs = {}
    for i, j_elim, kept_names in elim_specs:
        acc = M_iv
        for kn in kept_names:
            acc = _iv_sub(acc, iv_map[kn])
        elim_ivs[(i, j_elim)] = acc
        st = require_strictly_pos(acc, f"x_{i}_{j_elim}")
        if st == "OUT":
            return "OUT", {"reason": f"eliminated x_{i}_{j_elim} <= 0"}

    # 5. Every strictly inactive row satisfies sum_j x_{i,j} < M  <=>  M - sum x_{i,j} > 0
    for i, row_var_names in inact_specs:
        slack = M_iv
        for vn in row_var_names:
            slack = _iv_sub(slack, iv_map[vn])
        st = require_strictly_pos(slack, f"inactive_slack_row_{i}")
        if st == "OUT":
            return "OUT", {"reason": f"inactive row {i} violates ||u_i||_1 < M"}

    # 6. If coupled KKT system: check dual feasibility mu_i >= 0 and |(U*Lambda)_ij| <= mu_i at zeros
    if is_kkt:
        # Reconstruct interval U and interval Lambda
        U_iv = [[(Fraction(0), Fraction(0)) for _ in range(m)] for _ in range(n)]
        active_set = set(active_rows)
        for i in range(n):
            nz_cols = [j for j in range(m) if sign_matrix[i][j] != 0]
            if i in active_set and len(nz_cols) == 1:
                j0 = nz_cols[0]
                U_iv[i][j0] = _iv_scale(int(sign_matrix[i][j0]), M_iv)
            else:
                for j in nz_cols:
                    s = int(sign_matrix[i][j])
                    vname = primal_var_map.get((i, j), f"x_{i}_{j}") if primal_var_map else f"x_{i}_{j}"
                    mag_iv = elim_ivs[(i, j)] if (i, j) in elim_ivs else iv_map[vname]
                    U_iv[i][j] = _iv_scale(s, mag_iv)

        Lam_iv = [[(Fraction(0), Fraction(0)) for _ in range(m)] for _ in range(m)]
        diag_sum = (Fraction(0), Fraction(0))
        for p in range(m):
            for q in range(p, m):
                if p == m - 1 and q == m - 1:
                    continue
                v_iv = iv_map[f"L_{p}_{q}"]
                Lam_iv[p][q] = v_iv
                Lam_iv[q][p] = v_iv
                if p == q:
                    diag_sum = _iv_add(diag_sum, v_iv)
        Lam_iv[m - 1][m - 1] = _iv_sub(M_iv, diag_sum)

        # Compute (U * Lambda)_{ij} intervals
        UL_iv = [[(Fraction(0), Fraction(0)) for _ in range(m)] for _ in range(n)]
        for i in range(n):
            for j in range(m):
                acc = (Fraction(0), Fraction(0))
                for k in range(m):
                    if sign_matrix[i][k] != 0:
                        acc = _iv_add(acc, _iv_mul(U_iv[i][k], Lam_iv[k][j]))
                UL_iv[i][j] = acc

        for i in active_rows:
            nz_cols = [j for j in range(m) if sign_matrix[i][j] != 0]
            j0 = nz_cols[0]
            mu_iv = _iv_scale(int(sign_matrix[i][j0]), UL_iv[i][j0])
            # Require mu_i >= 0 (provably violated if hi < 0)
            if mu_iv[1] < 0:
                return "OUT", {"reason": f"dual mu_{i} < 0"}
            # At every zero entry (i, j): require -mu_i <= UL_{ij} <= mu_i
            for j in range(m):
                if sign_matrix[i][j] == 0:
                    g_iv = UL_iv[i][j]
                    # Check mu_i - g_ij >= 0 and mu_i + g_ij >= 0
                    diff_pos = _iv_sub(mu_iv, g_iv)
                    diff_neg = _iv_add(mu_iv, g_iv)
                    if diff_pos[1] < 0 or diff_neg[1] < 0:
                        return "OUT", {"reason": f"zero subgradient |s_{i}_{j}| > 1"}

    if ambiguous_reasons:
        return "AMBIGUOUS", {"reasons": ambiguous_reasons}
    return "IN", {}


def _frac_str(fr):
    return f"{fr.numerator}" if fr.denominator == 1 else f"{fr.numerator}/{fr.denominator}"


def _box_midpoint_float(iv):
    mid = (iv[0] + iv[1]) / 2
    return float(mid)


def _format_solution_record(
    sol_id,
    verdict,
    box,
    stratum,
    ideal_type,
    ideal_vars,
    ideal_polys,
    linear_subs,
    U_sym,
    dropped_pairs,
    escalation_trace,
    backend_name,
    precision_bits,
):
    """
    Build a self-contained JSON record for one surviving real solution that can
    be piped DIRECTLY into eliminate.py and/or certify.py.
    """
    m, n = int(stratum["m"]), int(stratum["n"])
    var_names = [v.name for v in ideal_vars]
    # Strip auxiliary Rabinowitsch variable t_M and M*t_M - 1 from emitted ideal
    # so downstream eliminate.py / certify.py receive the clean minimal system.
    keep_idx = [k for k, name in enumerate(var_names) if name != "t_M"]
    clean_vars = [var_names[k] for k in keep_idx]
    clean_polys = [
        str(p) for p in ideal_polys
        if sp.Symbol("t_M") not in p.free_symbols
    ]
    clean_type = ideal_type.replace("_SAT_M", "")

    init_vals = {var_names[k]: _box_midpoint_float(box[k]) for k in keep_idx}
    box_exact = {var_names[k]: [_frac_str(box[k][0]), _frac_str(box[k][1])] for k in keep_idx}

    M_iv = box[-1]
    M_float = _box_midpoint_float(M_iv)
    lam_float = 1.0 / (M_float ** 2)

    assumptions = dict(stratum.get("assumptions", {}))
    assumptions.setdefault("symmetry_reduced", False)
    assumptions.setdefault("imposed_equalities", [])

    return {
        "solution_id": sol_id,
        "stratum_id": stratum.get("stratum_id"),
        "canonical_hash": stratum.get("canonical_hash"),
        "m": m,
        "n": n,
        "status": "NUMERICAL_ONLY",
        "box_verdict": verdict,
        "assumptions": assumptions,
        "M_float": M_float,
        "lambda_float": lam_float,
        "M_box_exact": [_frac_str(M_iv[0]), _frac_str(M_iv[1])],
        "box_exact": box_exact,
        "active_rows": stratum["active_rows"],
        "inactive_rows": stratum["inactive_rows"],
        "zero_entries": stratum.get("zero_entries"),
        "sign_matrix": stratum["sign_matrix"],
        "geometry": {
            "dim_stiefel": n * m - m * (m + 1) // 2,
            "num_active_rows": len(stratum["active_rows"]),
            "num_zeros": sum(1 for row in stratum["sign_matrix"] for v in row if v == 0),
            "stiefel_identically_zero_pairs": dropped_pairs,
            "escalation_trace": escalation_trace,
            "solver_backend": backend_name,
            "isolation_bits": precision_bits,
        },
        "ideal": {
            "type": clean_type,
            "variables": clean_vars,
            "target_variable": "M",
            "linear_substitutions": linear_subs,
            "matrix_symbolic": [[str(U_sym[i, j]) for j in range(m)] for i in range(n)],
            "polynomials": clean_polys,
            "initial_values": init_vals,
        },
    }


# ---------------------------------------------------------------------------
# Main escalation & filtering driver
# ---------------------------------------------------------------------------

def run_backend(backend, variables, polys, args, export_path=None, timeout=None):
    if backend == "msolve":
        return solve_ideal_msolve(
            variables,
            polys,
            msolve_bin=args.msolve_bin,
            threads=args.threads,
            precision_bits=args.precision,
            export_path=export_path,
            timeout=timeout,
        )
    elif backend == "sympy":
        return solve_ideal_sympy(variables, polys, precision_bits=args.precision)
    else:
        raise ValueError(f"Unsupported backend: {backend}")


def solve_stratum_obj(stratum, args, quiet=False, timeout=None):
    """
    Solve a single stratum dict and return (report_dict, surviving_solutions).
    Reusable both from CLI main() and from in-process parallel workers.
    """
    t0 = time.perf_counter()
    m, n = int(stratum["m"]), int(stratum["n"])
    q, r = divmod(n, m)
    active_rows = list(stratum["active_rows"])
    inactive_rows = list(stratum["inactive_rows"])
    sign_matrix = stratum["sign_matrix"]
    sid = stratum.get("stratum_id", getattr(args, "stratum_id", 0))

    # Exact Trace Identity early exclusion when m | n (r == 0) under global cutoff:
    # m * lambda = sum ||u_hat_i||_2^2 <= sum ||u_hat_i||_1^2 <= n = m * q,
    # with STRICT inequality lambda < q on every stratum having a mixed or inactive row.
    if r == 0 and (not args.no_global_cutoff) and (args.M_max is None):
        has_mixed_or_inactive = (len(inactive_rows) > 0) or any(
            sum(1 for v in row if v != 0) >= 2 for row in sign_matrix
        )
        if has_mixed_or_inactive:
            wall = time.perf_counter() - t0
            out = {
                "m": m,
                "n": n,
                "stratum_id": sid,
                "canonical_hash": stratum.get("canonical_hash"),
                "stratum_status": "EXCLUDED_TRACE_IDENTITY",
                "assumptions": stratum.get(
                    "assumptions", {"symmetry_reduced": False, "imposed_equalities": []}
                ),
                "solver_meta": {
                    "backend": args.backend,
                    "precision_bits": args.precision,
                    "wall_seconds": round(wall, 4),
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
            if not quiet:
                print(
                    f"[solve_stratum] ({m},{n}) sid={sid} | EXCLUDED_TRACE_IDENTITY ({wall:.4f}s)",
                    file=sys.stderr,
                    flush=True,
                )
            return out, []

    # Exact global M^2 upper bound (M^2 < 1/q if r > 0; M^2 <= 1/q if r == 0)
    global_M_sq_ub = None
    if not args.no_global_cutoff and r > 0 and q >= 1:
        global_M_sq_ub = Fraction(1, q)
    if args.M_max is not None:
        m_max_sq = Fraction(args.M_max).limit_denominator(10**9) ** 2
        if global_M_sq_ub is None or m_max_sq < global_M_sq_ub:
            global_M_sq_ub = m_max_sq

    # Step 1: Build zero-assumption primal ideal
    U_sym, primal_vars, primal_polys, primal_subs, elim_specs, inact_specs, dropped = (
        build_primal_ideal_from_stratum(m, n, active_rows, inactive_rows, sign_matrix)
    )

    escalation_trace = []
    final_vars = primal_vars
    final_polys = primal_polys
    final_subs = primal_subs
    final_type = "PRIMAL_VERTEX"
    final_U_sym = U_sym
    final_elim_specs = elim_specs
    final_primal_var_map = None
    is_kkt = False
    dim = None
    raw_boxes = []

    comb_dof = len(primal_vars) - len(primal_polys)
    skip_primal = args.force_kkt or ((comb_dof > 0) and (not args.try_primal_first))

    if skip_primal and not args.force_kkt:
        escalation_trace.append(
            f"PRIMAL_VERTEX_SKIPPED(vars={len(primal_vars)},eqs={len(primal_polys)},comb_dof={comb_dof})"
        )
    elif not args.force_kkt:
        if not quiet:
            print(
                f"[solve_stratum] ({m},{n}) sid={sid} | Trying PRIMAL_VERTEX "
                f"({len(primal_vars)} vars, {len(primal_polys)} eqs) via {args.backend}...",
                file=sys.stderr,
                flush=True,
            )
        dim, raw_boxes = run_backend(
            args.backend,
            primal_vars,
            primal_polys,
            args,
            export_path=args.export_msolve,
            timeout=timeout,
        )
        escalation_trace.append(f"PRIMAL_VERTEX(vars={len(primal_vars)},eqs={len(primal_polys)},dim={dim})")

        if dim > 0 and not args.no_saturate_M:
            sat_vars, sat_polys = add_M_saturation(primal_vars, primal_polys)
            if not quiet:
                print(
                    f"[solve_stratum] ({m},{n}) sid={sid} | Primal dim={dim}; trying M!=0 saturation "
                    f"({len(sat_vars)} vars, {len(sat_polys)} eqs)...",
                    file=sys.stderr,
                    flush=True,
                )
            dim_sat, boxes_sat = run_backend(
                args.backend,
                sat_vars,
                sat_polys,
                args,
                export_path=args.export_msolve,
                timeout=timeout,
            )
            escalation_trace.append(f"PRIMAL_VERTEX_SAT_M(dim={dim_sat})")
            if dim_sat <= 0:
                dim = dim_sat
                raw_boxes = boxes_sat
                final_vars = sat_vars
                final_polys = sat_polys
                final_type = "PRIMAL_VERTEX_SAT_M"

    if skip_primal or (dim is not None and dim > 0):
        # Exact Case A KKT collapse for m = 2, odd n = 2q + 1 under global cutoff
        m2_coll = None
        if m == 2 and r == 1 and (not args.no_global_cutoff) and len(inactive_rows) == 0:
            m2_coll = build_m2_odd_kkt_collapsed_ideal(n, active_rows, inactive_rows, sign_matrix)

        if m2_coll is not None:
            coll_U, coll_vars, coll_polys, coll_subs, coll_elim_specs, coll_var_map = m2_coll
            if not quiet:
                print(
                    f"[solve_stratum] ({m},{n}) sid={sid} | Escalating to PRIMAL_DUAL_KKT_M2_COLLAPSED "
                    f"({len(coll_vars)} vars, {len(coll_polys)} eqs) via {args.backend}...",
                    file=sys.stderr,
                    flush=True,
                )
            dim, raw_boxes = run_backend(
                args.backend,
                coll_vars,
                coll_polys,
                args,
                export_path=args.export_msolve,
                timeout=timeout,
            )
            escalation_trace.append(
                f"PRIMAL_DUAL_KKT_M2_COLLAPSED(vars={len(coll_vars)},eqs={len(coll_polys)},dim={dim})"
            )
            final_vars = coll_vars
            final_polys = coll_polys
            final_subs = coll_subs
            final_type = "PRIMAL_DUAL_KKT_M2_COLLAPSED"
            final_U_sym = coll_U
            final_elim_specs = coll_elim_specs
            final_primal_var_map = coll_var_map
            is_kkt = True
        else:
            kkt_vars, kkt_polys, kkt_subs, _, _, _ = build_kkt_ideal_from_primal(
                U_sym, primal_vars, primal_polys, active_rows, inactive_rows, sign_matrix, primal_subs
            )
            if not quiet:
                print(
                    f"[solve_stratum] ({m},{n}) sid={sid} | Escalating to PRIMAL_DUAL_KKT "
                    f"({len(kkt_vars)} vars, {len(kkt_polys)} eqs) via {args.backend}...",
                    file=sys.stderr,
                    flush=True,
                )
            dim, raw_boxes = run_backend(
                args.backend,
                kkt_vars,
                kkt_polys,
                args,
                export_path=args.export_msolve,
                timeout=timeout,
            )
            escalation_trace.append(f"PRIMAL_DUAL_KKT(vars={len(kkt_vars)},eqs={len(kkt_polys)},dim={dim})")
            final_vars = kkt_vars
            final_polys = kkt_polys
            final_subs = kkt_subs
            final_type = "PRIMAL_DUAL_KKT"
            is_kkt = True

            if dim > 0 and not args.no_saturate_M:
                sat_vars, sat_polys = add_M_saturation(kkt_vars, kkt_polys)
                dim_sat, boxes_sat = run_backend(
                    args.backend,
                    sat_vars,
                    sat_polys,
                    args,
                    export_path=args.export_msolve,
                    timeout=timeout,
                )
                escalation_trace.append(f"PRIMAL_DUAL_KKT_SAT_M(dim={dim_sat})")
                if dim_sat <= 0:
                    dim = dim_sat
                    raw_boxes = boxes_sat
                    final_vars = sat_vars
                    final_polys = sat_polys
                    final_type = "PRIMAL_DUAL_KKT_SAT_M"

    # Step 2: Filter isolated real boxes with exact Fraction interval arithmetic
    used_bits = args.precision
    surviving = []
    rejected_count = 0
    ambiguous_count = 0
    var_names = [v.name for v in final_vars]

    if dim == 0 and raw_boxes:
        def evaluate_all(boxes_list):
            in_list, amb_list = [], []
            rej = 0
            for b in boxes_list:
                v, det = filter_box_exact(
                    b, var_names, final_elim_specs, inact_specs, m, n,
                    active_rows, inactive_rows, sign_matrix, is_kkt,
                    global_M_sq_ub=global_M_sq_ub,
                    primal_var_map=final_primal_var_map,
                )
                if v == "IN":
                    in_list.append(("IN", b, det))
                elif v == "AMBIGUOUS":
                    amb_list.append(("AMBIGUOUS", b, det))
                else:
                    rej += 1
            return in_list, amb_list, rej

        in_boxes, amb_boxes, rejected_count = evaluate_all(raw_boxes)

        # If any box straddled a boundary at initial precision, refine once at --refine-bits
        if amb_boxes and args.refine_bits > args.precision:
            if not quiet:
                print(
                    f"[solve_stratum] ({m},{n}) sid={sid} | {len(amb_boxes)} ambiguous box(es) at "
                    f"{args.precision}b; refining at {args.refine_bits}b...",
                    file=sys.stderr,
                    flush=True,
                )
            old_p = args.precision
            args.precision = args.refine_bits
            dim_r, boxes_r = run_backend(args.backend, final_vars, final_polys, args, timeout=timeout)
            args.precision = old_p
            if dim_r == 0:
                used_bits = args.refine_bits
                raw_boxes = boxes_r
                in_boxes, amb_boxes, rejected_count = evaluate_all(raw_boxes)

        ambiguous_count = len(amb_boxes)
        kept = in_boxes + amb_boxes
        # Sort surviving solutions by M ascending
        kept.sort(key=lambda item: _box_midpoint_float(item[1][-1]))

        for idx, (verdict, b, _det) in enumerate(kept):
            surviving.append(
                _format_solution_record(
                    idx, verdict, b, stratum, final_type, final_vars, final_polys,
                    final_subs, final_U_sym, dropped, escalation_trace, args.backend, used_bits
                )
            )

    if dim == -1:
        stratum_status = "EMPTY"
    elif dim > 0:
        stratum_status = "UNRESOLVED_POS_DIM"
    elif len(surviving) == 0:
        stratum_status = "NO_INTERIOR_REAL_ROOTS"
    else:
        stratum_status = "SOLVED_WITH_CANDIDATES"

    wall = time.perf_counter() - t0
    if not quiet:
        print(
            f"[solve_stratum] ({m},{n}) sid={sid} | {stratum_status} ({wall:.2f}s) | "
            f"trace={' -> '.join(escalation_trace)} | "
            f"raw_real={len(raw_boxes)}, surviving={len(surviving)} "
            f"(rejected={rejected_count}, ambiguous={ambiguous_count})",
            file=sys.stderr,
            flush=True,
        )
        for sol in surviving[:5]:
            print(
                f"[solve_stratum]   sol={sol['solution_id']} [{sol['box_verdict']}] "
                f"M={sol['M_float']:.12f} lam={sol['lambda_float']:.12f}",
                file=sys.stderr,
                flush=True,
            )

    out = {
        "m": m,
        "n": n,
        "stratum_id": sid,
        "canonical_hash": stratum.get("canonical_hash"),
        "stratum_status": stratum_status,
        "assumptions": stratum.get("assumptions", {"symmetry_reduced": False, "imposed_equalities": []}),
        "solver_meta": {
            "backend": args.backend,
            "precision_bits": used_bits,
            "wall_seconds": round(wall, 4),
            "final_ideal_type": final_type,
            "algebraic_dim": int(dim),
            "escalation_trace": escalation_trace,
            "raw_real_boxes": len(raw_boxes),
            "surviving_solutions": len(surviving),
            "rejected_boxes": rejected_count,
            "ambiguous_boxes": ambiguous_count,
        },
        "solutions": surviving,
    }
    return out, surviving


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Exact zero-empirical-data real-root solver for a single stratum "
            "from enum_strata.py (msolve default, sympy fallback)."
        )
    )
    parser.add_argument(
        "--in", dest="infile", default="-",
        help="Input stratum JSON file (default: stdin '-').",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output JSON file (default: stdout '-').",
    )
    parser.add_argument(
        "--stratum-id", type=int, default=0,
        help="Stratum ID to select when input is a full enum_strata.py JSON file (default: 0).",
    )
    parser.add_argument(
        "--backend", choices=["msolve", "sympy"], default="msolve",
        help="Exact real-root isolation backend (default: msolve).",
    )
    parser.add_argument(
        "--msolve-bin", default="msolve",
        help="Path or name of msolve executable (default: msolve).",
    )
    parser.add_argument(
        "--threads", type=int, default=1,
        help="Thread count for msolve (default: 1).",
    )
    parser.add_argument(
        "--precision", type=int, default=128,
        help="Binary precision bits for real-root isolating boxes (default: 128).",
    )
    parser.add_argument(
        "--refine-bits", type=int, default=256,
        help="Higher precision bits used once to resolve any AMBIGUOUS boundary box (default: 256).",
    )
    parser.add_argument(
        "--no-saturate-M", action="store_true",
        help="Disable automatic Rabinowitsch M*t_M - 1 = 0 saturation when an ideal has dim > 0.",
    )
    parser.add_argument(
        "--force-kkt", action="store_true",
        help="Skip primal-only solving and go directly to the coupled Theorem 1 PRIMAL_DUAL_KKT ideal.",
    )
    parser.add_argument(
        "--try-primal-first", action="store_true",
        help="Run PRIMAL_VERTEX even when primal_vars > primal_polys (comb_dof > 0).",
    )
    parser.add_argument(
        "--no-global-cutoff", action="store_true",
        help="Disable exact M^2 < 1/q cutoff (keep all local-minimum interior boxes even if lambda <= q).",
    )
    parser.add_argument(
        "--M-max", type=float, default=None,
        help="Optional exact upper bound cutoff on M (e.g., from an already-certified solution).",
    )
    parser.add_argument(
        "--export-msolve", default=None,
        help="Optional path to save the final .ms input file fed to msolve.",
    )
    parser.add_argument(
        "--emit-solution", type=int, default=None,
        help="Emit ONLY surviving solution index K (ready to pipe straight into eliminate.py | certify.py).",
    )
    parser.add_argument(
        "--emit-solutions-jsonl", action="store_true",
        help="Emit surviving solutions as one JSON object per line (JSONL).",
    )
    args = parser.parse_args()

    if args.infile == "-":
        raw = sys.stdin.read()
    else:
        raw = Path(args.infile).read_text(encoding="utf-8")
    data = json.loads(raw)

    stratum = load_stratum(data, args.stratum_id)
    out, surviving = solve_stratum_obj(stratum, args, quiet=False)

    # Output formatting
    if args.emit_solution is not None:
        if args.emit_solution < 0 or args.emit_solution >= len(surviving):
            print(
                f"[solve_stratum] ERROR: --emit-solution {args.emit_solution} out of range "
                f"(surviving={len(surviving)}).",
                file=sys.stderr,
                flush=True,
            )
            sys.exit(3)
        out_str = json.dumps(surviving[args.emit_solution], indent=2) + "\n"
    elif args.emit_solutions_jsonl:
        out_str = ("\n".join(json.dumps(s) for s in surviving) + "\n") if surviving else ""
    else:
        out_str = json.dumps(out, indent=2) + "\n"

    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()
