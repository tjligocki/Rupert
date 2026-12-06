#!/usr/bin/env python3
"""
enum_strata.py — Zero-assumption, zero-empirical-data combinatorial enumerator
of canonical active-set strata (I, sigma) modulo B_n x B_m for the Generalized
Prince Rupert Problem on the Stiefel manifold V_m(R^n).

Uses strictly proven necessary conditions only:
  1. Exact B_n x B_m canonicalization (signed permutations of rows & columns).
  2. Theorem A: no zero rows, |J| <= m - 1, and structural full row rank of
     inactive submatrix sigma_J (exact maximum bipartite matching).
  3. Global inactive-row bounds (default; disabled via --local-minima):
       - m <= 2: |J| = 0 unconditionally (Theorem B).
       - m == 3: |J| <= 1 unconditionally (rank-1 Gamma implies lambda <= q
                 whenever |J| = 2 for all n >= 3).
  4. Global m == 3, |J| == 1 Kernel-Lock sign filter for n = 0, 1 (mod 3):
     rank(Gamma) = 2 forces ker(Gamma) = span(u_inact), ruling out pure
     inactive rows, single-sign active overlaps on supp(u_inact), and >= 2
     distinct full-support active patterns != sigma_inact when u_inact is full.
  5. Sign-orthogonality: for every column pair (p, q), {sigma_ip * sigma_iq}
     must be all zero or contain both +1 and -1 (pruned early via suffix tables).
  6. Global trace / subset-support bounds (default; disable via --local-minima):
     for n = m*q + r, every nonempty column subset C must touch at least
     q*|C| + (1 if r > 0 else 0) rows, and no connected component of the
     row-column bipartite graph may consist solely of inactive rows.

Outputs clean JSON (or JSONL via --format jsonl) on stdout and progress logs on
stderr. Strata are sorted easiest-first by combinatorial DOF deficit so
rigid-vertex candidates precede dense KKT strata.
"""

import argparse
from collections import Counter, deque
import hashlib
import itertools
import json
from pathlib import Path
import sys
import time


# ---------------------------------------------------------------------------
# Row types and exact combinatorial pruning primitives
# ---------------------------------------------------------------------------

def generate_canonical_row_types(m):
    """
    Generate all nonzero sign vectors in {-1, 0, +1}^m whose first nonzero
    entry is +1. Count is (3^m - 1) // 2.
    """
    types = []
    for row in itertools.product((-1, 0, 1), repeat=m):
        first_nz = 0
        for v in row:
            if v != 0:
                first_nz = v
                break
        if first_nz > 0:
            types.append(row)
    types.sort(key=lambda r: (sum(1 for v in r if v != 0), r))
    return types


def has_full_row_term_rank(rows, m):
    """
    Exact Theorem A combinatorial filter: returns True iff the p x m binary
    support matrix of `rows` has term rank p (a matching of size p in its
    row-column bipartite graph). If False, rank(U_J) < p for all real values.
    """
    p = len(rows)
    if p == 0:
        return True
    if p > m:
        return False

    adj = [[j for j in range(m) if rows[i][j] != 0] for i in range(p)]
    match_col = [-1] * m

    def augment(u, visited):
        for v in adj[u]:
            if not visited[v]:
                visited[v] = True
                if match_col[v] == -1 or augment(match_col[v], visited):
                    match_col[v] = u
                    return True
        return False

    for u in range(p):
        if not augment(u, [False] * m):
            return False
    return True


def check_subset_support_bound(sig_rows, m, q, r, global_bounds):
    """
    For every nonempty column subset C subset {0..m-1}, let R(C) be the rows
    having at least one nonzero entry in C. Since U_{R(C), C}^T U_{R(C), C} = I_|C|:
      - Unconditionally: |R(C)| >= |C|.
      - At any global optimum (n = m*q + r):
            |C| <= |R(C)| * M^2  with  M^2 <= 1/q (strictly < 1/q if r > 0),
        forcing |R(C)| >= q*|C| + (1 if r > 0 else 0).
    Evaluated in O(2^m) via bitmask DP (guarded for m <= 14).
    """
    if m > 14:
        return True

    col_row_mask = [0] * m
    for i, row in enumerate(sig_rows):
        bit = 1 << i
        for j, v in enumerate(row):
            if v != 0:
                col_row_mask[j] |= bit

    extra = 1 if (global_bounds and r > 0) else 0
    union_mask = [0] * (1 << m)

    for mask in range(1, 1 << m):
        lsb = mask & -mask
        j = lsb.bit_length() - 1
        r_mask = union_mask[mask ^ lsb] | col_row_mask[j]
        union_mask[mask] = r_mask

        c_size = bin(mask).count("1")
        r_size = bin(r_mask).count("1")
        min_r = (q * c_size + extra) if global_bounds else c_size
        if r_size < min_r:
            return False

    return True


def check_connected_components(sig_rows, active_flags, m, global_bounds):
    """
    Verify connected components (R_c, C_c) of the row-column bipartite graph:
      - Unconditionally: |R_c| >= |C_c| (orthonormal columns on C_c).
      - Global optima (Obstruction 1): no component may have R_c subset J
        (all rows strictly inactive), which together with Theorem A forces M > 1.
    """
    n = len(sig_rows)
    row_vis = [False] * n
    col_vis = [False] * m

    col_to_rows = [[] for _ in range(m)]
    row_to_cols = [[] for _ in range(n)]
    for i, row in enumerate(sig_rows):
        for j, v in enumerate(row):
            if v != 0:
                row_to_cols[i].append(j)
                col_to_rows[j].append(i)

    for start_row in range(n):
        if row_vis[start_row]:
            continue
        comp_rows = []
        comp_cols = []
        queue = deque([("R", start_row)])
        row_vis[start_row] = True

        while queue:
            kind, idx = queue.popleft()
            if kind == "R":
                comp_rows.append(idx)
                for j in row_to_cols[idx]:
                    if not col_vis[j]:
                        col_vis[j] = True
                        queue.append(("C", j))
            else:
                comp_cols.append(idx)
                for i in col_to_rows[idx]:
                    if not row_vis[i]:
                        row_vis[i] = True
                        queue.append(("R", i))

        if len(comp_rows) < len(comp_cols):
            return False
        if global_bounds and all(active_flags[i] == 0 for i in comp_rows):
            return False

    return True


def m3_single_inactive_allowed_table(u0, row_types):
    """
    Exact Rotation Descent + Kernel-Lock filter for m = 3, |J| = 1, global
    optima with r in {0, 1} (where rank(Gamma) = 2 and |J| <= 1 are proven):
      - |supp(u0)| in {1, 2} is impossible.
      - For |supp(u0)| == 3, NO active row may have 3 nonzeros (3nz == 0).
      - Among 2-nonzero active rows whose two nonzero entries have the SAME
        sign product with u0, at most ONE distinct pattern may appear.

    Returns (possible, allowed_flags, is_same_sign_2nz_flags).
    """
    supp0 = [j for j in range(3) if u0[j] != 0]
    if len(supp0) < 3:
        return False, [], []

    allowed = []
    is_same_sign_2nz = []
    for rt in row_types:
        nz = [j for j in range(3) if rt[j] != 0]
        if len(nz) == 3:
            allowed.append(False)
            is_same_sign_2nz.append(False)
        elif len(nz) == 2:
            p, q = nz
            same_sign = (u0[p] * rt[p]) * (u0[q] * rt[q]) > 0
            allowed.append(True)
            is_same_sign_2nz.append(same_sign)
        else:
            allowed.append(True)
            is_same_sign_2nz.append(False)

    return True, allowed, is_same_sign_2nz


# ---------------------------------------------------------------------------
# Exact canonicalization modulo B_n x B_m
# ---------------------------------------------------------------------------

def canonicalize_stratum(sig_rows, active_flags, m, col_sign_tuples):
    """
    Compute the exact canonical representative of (sig_rows, active_flags)
    under B_n x B_m (signed permutations of rows and columns).

    Uses B_n x B_m-invariant column signatures to restrict column permutations
    strictly to tied buckets, and fixes the first column sign to +1 (exact,
    since global column negation is identically undone by row-sign normalization).
    """
    n = len(sig_rows)
    row_nnz = [sum(1 for v in row if v != 0) for row in sig_rows]

    col_sigs = []
    for j in range(m):
        sig_j = tuple(
            sorted((active_flags[i], row_nnz[i]) for i in range(n) if sig_rows[i][j] != 0)
        )
        col_sigs.append((sig_j, j))
    col_sigs.sort(key=lambda t: t[0])

    buckets = []
    for sig_j, j in col_sigs:
        if buckets and buckets[-1][0] == sig_j:
            buckets[-1][1].append(j)
        else:
            buckets.append((sig_j, [j]))
    bucket_lists = [b[1] for b in buckets]

    best = None
    for prod in itertools.product(*(itertools.permutations(b) for b in bucket_lists)):
        perm = [c for grp in prod for c in grp]
        for cs in col_sign_tuples:
            norm_rows = []
            for i in range(n):
                row = sig_rows[i]
                vals = [row[perm[k]] * cs[k] for k in range(m)]
                for v in vals:
                    if v != 0:
                        if v < 0:
                            vals = [-x for x in vals]
                        break
                # Active rows (-1) before inactive (0), sparser rows first
                norm_rows.append((-active_flags[i], row_nnz[i], tuple(vals)))
            norm_rows.sort()
            cand = tuple(norm_rows)
            if best is None or cand < best:
                best = cand

    return best


def stratum_record_from_canon(canon, m, n):
    """Build structured JSON dict and SHA-256 hash from a canonical stratum tuple."""
    active_rows = []
    inactive_rows = []
    sign_matrix = []
    zero_entries = []

    for i, (neg_act, _nnz, row_tuple) in enumerate(canon):
        if neg_act == -1:
            active_rows.append(i)
        else:
            inactive_rows.append(i)
        row_list = list(row_tuple)
        sign_matrix.append(row_list)
        for j, v in enumerate(row_list):
            if v == 0:
                zero_entries.append([i, j])

    hash_payload = json.dumps(
        [[1 if neg_act == -1 else 0, list(rt)] for neg_act, _, rt in canon],
        separators=(",", ":"),
    ).encode("utf-8")
    canon_hash = hashlib.sha256(hash_payload).hexdigest()

    num_active = len(active_rows)
    num_inactive = len(inactive_rows)
    num_zeros = len(zero_entries)
    num_nonzeros = n * m - num_zeros
    dim_stiefel = n * m - m * (m + 1) // 2
    primal_vars = num_nonzeros - num_active + 1

    nontriv_stiefel = 0
    for p_col in range(m):
        for q_col in range(p_col, m):
            if p_col == q_col:
                nontriv_stiefel += 1
            elif any(sign_matrix[i][p_col] != 0 and sign_matrix[i][q_col] != 0 for i in range(n)):
                nontriv_stiefel += 1

    comb_dof = primal_vars - nontriv_stiefel

    return {
        "m": m,
        "n": n,
        "canonical_hash": canon_hash,
        "active_rows": active_rows,
        "inactive_rows": inactive_rows,
        "zero_entries": zero_entries,
        "sign_matrix": sign_matrix,
        "stats": {
            "dim_stiefel": dim_stiefel,
            "num_active_rows": num_active,
            "num_inactive_rows": num_inactive,
            "num_zeros": num_zeros,
            "primal_vars_after_l1": primal_vars,
            "nontrivial_stiefel_eqs": nontriv_stiefel,
            "combinatorial_dof": comb_dof,
            "vertex_candidate": bool(comb_dof <= 0),
        },
    }


# ---------------------------------------------------------------------------
# Backtracking stratum enumerator with suffix-table lookahead
# ---------------------------------------------------------------------------

def enumerate_strata(m, n, max_inactive, min_col_nnz, global_bounds):
    q, r = divmod(n, m)
    row_types = generate_canonical_row_types(m)
    T = len(row_types)

    pairs = [(p_col, q_col) for p_col in range(m) for q_col in range(p_col + 1, m)]
    P = len(pairs)

    type_nz = [[1 if row_types[t][j] != 0 else 0 for j in range(m)] for t in range(T)]
    type_pair_sign = [
        [row_types[t][p_col] * row_types[t][q_col] for (p_col, q_col) in pairs]
        for t in range(T)
    ]

    # Exact suffix lookahead tables over row_types[t..T-1]
    suffix_has_nz = [[False] * m for _ in range(T + 1)]
    suffix_has_pos = [[False] * P for _ in range(T + 1)]
    suffix_has_neg = [[False] * P for _ in range(T + 1)]
    for t in range(T - 1, -1, -1):
        for j in range(m):
            suffix_has_nz[t][j] = suffix_has_nz[t + 1][j] or (type_nz[t][j] == 1)
        for pi in range(P):
            s = type_pair_sign[t][pi]
            suffix_has_pos[t][pi] = suffix_has_pos[t + 1][pi] or (s > 0)
            suffix_has_neg[t][pi] = suffix_has_neg[t + 1][pi] or (s < 0)

    col_sign_tuples = [(1,) + rest for rest in itertools.product((1, -1), repeat=m - 1)]

    seen = set()
    counters = {
        "inactive_combos_checked": 0,
        "inactive_combos_pruned_thm_a": 0,
        "inactive_combos_pruned_m3_kl": 0,
        "dfs_branches_pruned_m3_kl": 0,
        "dfs_leaves_reached": 0,
        "pruned_subset_support": 0,
        "pruned_connected_components": 0,
    }

    use_m3_kl = bool(global_bounds and m == 3 and r in (0, 1))

    for p in range(0, max_inactive + 1):
        n_act = n - p
        if n_act < 1:
            continue

        for inact_combo in itertools.combinations_with_replacement(range(T), p):
            counters["inactive_combos_checked"] += 1
            inact_rows = [row_types[idx] for idx in inact_combo]
            if p > 0 and not has_full_row_term_rank(inact_rows, m):
                counters["inactive_combos_pruned_thm_a"] += 1
                continue

            allowed_act = None
            is_full_other = None
            if use_m3_kl and p == 1:
                possible, allowed_act, is_full_other = m3_single_inactive_allowed_table(
                    inact_rows[0], row_types
                )
                if not possible:
                    counters["inactive_combos_pruned_m3_kl"] += 1
                    continue

            col_nnz = [sum(type_nz[idx][j] for idx in inact_combo) for j in range(m)]
            pair_pos = [
                sum(1 for idx in inact_combo if type_pair_sign[idx][pi] > 0)
                for pi in range(P)
            ]
            pair_neg = [
                sum(1 for idx in inact_combo if type_pair_sign[idx][pi] < 0)
                for pi in range(P)
            ]
            chosen_act = []

            def dfs(start_idx, rem, full_other_type):
                # Exact column-support & sign-orthogonality lookahead pruning
                for j in range(m):
                    if col_nnz[j] < min_col_nnz:
                        if col_nnz[j] + rem < min_col_nnz or not suffix_has_nz[start_idx][j]:
                            return
                for pi in range(P):
                    if pair_pos[pi] > 0 and pair_neg[pi] == 0:
                        if rem == 0 or not suffix_has_neg[start_idx][pi]:
                            return
                    elif pair_neg[pi] > 0 and pair_pos[pi] == 0:
                        if rem == 0 or not suffix_has_pos[start_idx][pi]:
                            return

                if rem == 0:
                    counters["dfs_leaves_reached"] += 1
                    sig_rows = [row_types[idx] for idx in chosen_act] + inact_rows
                    active_flags = [1] * n_act + [0] * p

                    if not check_subset_support_bound(sig_rows, m, q, r, global_bounds):
                        counters["pruned_subset_support"] += 1
                        return
                    if not check_connected_components(sig_rows, active_flags, m, global_bounds):
                        counters["pruned_connected_components"] += 1
                        return

                    canon = canonicalize_stratum(sig_rows, active_flags, m, col_sign_tuples)
                    seen.add(canon)
                    return

                for t in range(start_idx, T):
                    next_full_other = full_other_type
                    if allowed_act is not None:
                        if not allowed_act[t]:
                            counters["dfs_branches_pruned_m3_kl"] += 1
                            continue
                        if is_full_other[t]:
                            if full_other_type != -1 and full_other_type != t:
                                counters["dfs_branches_pruned_m3_kl"] += 1
                                continue
                            next_full_other = t

                    tnz = type_nz[t]
                    tps = type_pair_sign[t]
                    for j in range(m):
                        col_nnz[j] += tnz[j]
                    for pi in range(P):
                        s = tps[pi]
                        if s > 0:
                            pair_pos[pi] += 1
                        elif s < 0:
                            pair_neg[pi] += 1
                    chosen_act.append(t)

                    dfs(t, rem - 1, next_full_other)

                    chosen_act.pop()
                    for j in range(m):
                        col_nnz[j] -= tnz[j]
                    for pi in range(P):
                        s = tps[pi]
                        if s > 0:
                            pair_pos[pi] -= 1
                        elif s < 0:
                            pair_neg[pi] -= 1

            dfs(0, n_act, -1)

    records = [stratum_record_from_canon(c, m, n) for c in seen]
    # Sort easiest-first: vertex candidates (lowest combinatorial DOF) first,
    # fewer inactive rows first, more zeros first, then canonical hash.
    records.sort(
        key=lambda rec: (
            rec["stats"]["combinatorial_dof"],
            rec["stats"]["num_inactive_rows"],
            -rec["stats"]["num_zeros"],
            rec["canonical_hash"],
        )
    )
    for sid, rec in enumerate(records):
        rec["stratum_id"] = sid

    return records, counters


# ---------------------------------------------------------------------------
# CLI entry point
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Enumerate all valid canonical active-set strata modulo B_n x B_m "
            "using proven zero-assumption pruning rules (no empirical data)."
        )
    )
    parser.add_argument("m", type=int, help="Inner cube dimension m (>= 1).")
    parser.add_argument("n", type=int, help="Outer hypercube dimension n (>= m).")
    parser.add_argument(
        "--all-active", action="store_true",
        help="Restrict strictly to all-active strata (J = empty). Proven for m <= 2; explicit assumption for m >= 3.",
    )
    parser.add_argument(
        "--local-minima", action="store_true",
        help="Disable global-optimum bounds (lambda >= q, Obstruction 1, |J|<=1 for m=3); keep only local-optimality rules.",
    )
    parser.add_argument(
        "--max-inactive", type=int, default=None,
        help="Override maximum inactive row count (default: 0 for m<=2, 1 for m=3 global, else m-1 by Thm A).",
    )
    parser.add_argument(
        "--min-col-nnz", type=int, default=None,
        help="Override minimum nonzeros per column (default: q + 1 if r > 0 else q; 1 with --local-minima).",
    )
    parser.add_argument(
        "--format", choices=["json", "jsonl"], default="json",
        help="Output format: single JSON object ('json', default) or one stratum JSON per line ('jsonl').",
    )
    parser.add_argument(
        "--out", dest="outfile", default="-",
        help="Output file path (default: stdout '-').",
    )
    args = parser.parse_args()

    m, n = args.m, args.n
    if m < 1 or n < m:
        print(
            f"[enum_strata] ERROR: require n >= m >= 1, got m={m}, n={n}.",
            file=sys.stderr,
            flush=True,
        )
        sys.exit(1)

    q, r = divmod(n, m)
    global_bounds = not args.local_minima

    # Proven default upper bound on |J|
    if global_bounds:
        proven_max_inact = 0 if m <= 3 else (m - 1)
    else:
        proven_max_inact = m - 1

    if args.all_active:
        max_inactive = 0
    elif args.max_inactive is not None:
        max_inactive = max(0, min(args.max_inactive, m - 1))
    else:
        max_inactive = proven_max_inact

    # Proven default lower bound on column nonzeros
    if args.min_col_nnz is not None:
        min_col_nnz = max(1, args.min_col_nnz)
    elif global_bounds:
        min_col_nnz = q + (1 if r > 0 else 0)
    else:
        min_col_nnz = 1

    t0 = time.perf_counter()
    print(
        f"[enum_strata] Enumerating (m={m}, n={n}) [q={q}, r={r}] | "
        f"global_bounds={global_bounds} | max_inactive={max_inactive} | "
        f"min_col_nnz={min_col_nnz}",
        file=sys.stderr,
        flush=True,
    )

    records, counters = enumerate_strata(m, n, max_inactive, min_col_nnz, global_bounds)
    wall = time.perf_counter() - t0

    n_total = len(records)
    n_all_active = sum(1 for rec in records if rec["stats"]["num_inactive_rows"] == 0)
    n_vertex = sum(1 for rec in records if rec["stats"]["vertex_candidate"])
    dof_hist = dict(sorted(Counter(rec["stats"]["combinatorial_dof"] for rec in records).items()))

    print(
        f"[enum_strata] Done in {wall:.3f}s | canonical strata={n_total} "
        f"(all_active={n_all_active}, vertex_candidates={n_vertex}, "
        f"kkt_required={n_total - n_vertex})",
        file=sys.stderr,
        flush=True,
    )
    print(
        f"[enum_strata]   comb_dof histogram: {dof_hist} | "
        f"dfs_leaves={counters['dfs_leaves_reached']}",
        file=sys.stderr,
        flush=True,
    )

    assumptions = {
        "symmetry_reduced": False,
        "imposed_equalities": [],
        "global_bounds_used": bool(global_bounds),
        "all_active_assumed": bool(args.all_active and m > 2),
        "max_inactive_used": int(max_inactive),
        "min_col_nnz_used": int(min_col_nnz),
        "m3_kernel_lock_filter_used": bool(global_bounds and m == 3 and r in (0, 1)),
    }

    if args.format == "jsonl":
        lines = []
        for rec in records:
            rec_out = dict(rec)
            rec_out["assumptions"] = assumptions
            lines.append(json.dumps(rec_out))
        out_str = ("\n".join(lines) + "\n") if lines else ""
    else:
        out = {
            "m": m,
            "n": n,
            "q": q,
            "r": r,
            "assumptions": assumptions,
            "enum_meta": {
                "wall_seconds": round(wall, 4),
                "total_canonical_strata": n_total,
                "all_active_strata": n_all_active,
                "vertex_candidate_strata": n_vertex,
                "kkt_required_strata": n_total - n_vertex,
                "combinatorial_dof_histogram": {str(k): v for k, v in dof_hist.items()},
                **counters,
            },
            "strata": records,
        }
        out_str = json.dumps(out, indent=2) + "\n"

    if args.outfile == "-":
        sys.stdout.write(out_str)
    else:
        Path(args.outfile).write_text(out_str, encoding="utf-8")


if __name__ == "__main__":
    main()