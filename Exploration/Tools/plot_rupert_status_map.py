#!/usr/bin/env python3
"""Generate square-cell Rupert status heatmaps (PDF by default; other formats optional).
Defaults to m (vertical) vs. n (horizontal) with 1 <= m <= 50, m <= n <= 120;
pass --n-vs-m for n vs. m (portrait).
Portable across laptops and servers; read-only on repo data."""

import argparse
import json
import re
from collections import Counter
from pathlib import Path
from typing import Optional

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

CODE_NA = 0
CODE_GLOBAL = 1
CODE_GLOBAL_UNPROVEN = 2
CODE_LOCAL_EXACT = 3
CODE_LOCAL_EXACT_UNPROVEN = 4
CODE_LOCAL_NUM = 5
CODE_LOCAL_NUM_UNPROVEN = 6
CODE_UNCERT = 7
CODE_UNCERT_UNPROVEN = 8
CODE_UNKNOWN = 9

RASTER_FORMATS = {"png", "jpg", "jpeg", "tif", "tiff", "webp"}


def resolve_repo(repo_arg: Optional[Path]) -> Path:
    if repo_arg is not None:
        return repo_arg.expanduser().resolve()
    for cand in (Path.cwd(), Path.home() / "Rupert" / "Exploration"):
        if (cand / "Local").is_dir():
            return cand.resolve()
    raise SystemExit(
        "ERROR: Could not find 'Local/' in the current directory or ~/Rupert/Exploration.\n"
        "Pass your repo path explicitly: python3 plot_rupert_status_map.py --repo /path/to/Rupert/Exploration"
    )


def parse_formats(raw_formats: list[str]) -> list[str]:
    out = []
    seen = set()
    for item in raw_formats:
        for part in item.split(","):
            ext = part.strip().lstrip(".").lower()
            if ext and ext not in seen:
                seen.add(ext)
                out.append(ext)
    if not out:
        raise SystemExit("ERROR: At least one output format must be specified.")
    return out


def main():
    default_base = Path(__file__).stem if "__file__" in globals() else "rupert_status_map"

    ap = argparse.ArgumentParser(description="Square-cell Rupert status heatmap (PDF by default).")
    ap.add_argument("--repo", type=Path, default=None, help="Path to Rupert/Exploration (auto-detected if omitted)")
    ap.add_argument("--out-dir", type=Path, default=Path("."), help="Output directory (default: current dir)")
    ap.add_argument(
        "--out-name",
        type=str,
        default=default_base,
        help=f"Output base filename without extension (default: {default_base})",
    )
    ap.add_argument(
        "--formats",
        nargs="+",
        default=["pdf"],
        help="Output format(s), space- or comma-separated (default: pdf; e.g. --formats pdf png svg)",
    )
    ap.add_argument("--dpi", type=int, default=220, help="DPI for raster formats such as png/jpg (default: 220)")
    ap.add_argument("--m-max", type=int, default=50, help="Maximum m (default: 50)")
    ap.add_argument("--n-max", type=int, default=120, help="Maximum n (default: 120)")
    ap.add_argument(
        "--n-vs-m",
        action="store_true",
        help="Plot n (y-axis) vs. m (x-axis) in portrait instead of the default m (y-axis) vs. n (x-axis)",
    )
    args = ap.parse_args()

    formats = parse_formats(args.formats)
    repo = resolve_repo(args.repo)
    local_dir = repo / "Local"
    global_dir = repo / "Global"
    out_dir = args.out_dir.expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    m_max = args.m_max
    n_max = args.n_max

    # 1. Discover any (m, n) proofs present under Global/
    global_pairs = set()
    if global_dir.is_dir():
        pat = re.compile(r"(?:^|[^\d])(\d{3})_(\d{3})(?:[^\d]|$)")
        for p in global_dir.rglob("*"):
            m_hit = pat.search(p.name)
            if m_hit:
                global_pairs.add((int(m_hit.group(1)), int(m_hit.group(2))))

    grid = np.full((m_max, n_max), CODE_NA, dtype=int)  # grid[m-1, n-1]
    raw_status_counts = Counter()

    for m in range(1, m_max + 1):
        for n in range(m, n_max + 1):
            tag = f"{m:03d}_{n:03d}"
            cert_p = local_dir / f"rupert_{tag}" / f"cert_{tag}.json"
            if not cert_p.is_file():
                code = CODE_UNKNOWN
                raw_status_counts["MISSING"] += 1
            else:
                c = json.loads(cert_p.read_text(encoding="utf-8"))
                st = str(c.get("status", "UNKNOWN"))
                raw_status_counts[st] += 1
                pl = c.get("poly_lambda")
                has_exact_poly = isinstance(pl, dict) and bool(pl.get("degree"))
                loc_ok = bool(c.get("local_optimality_certified", False))
                in_global = (m, n) in global_pairs

                if st == "EXACT_GLOBAL_PROVEN" or in_global:
                    code = CODE_GLOBAL
                elif has_exact_poly and (loc_ok or st == "EXACT_LOCAL_CERTIFIED"):
                    code = CODE_LOCAL_EXACT
                elif loc_ok or st == "NUMERICAL_ONLY":
                    code = CODE_LOCAL_NUM
                else:
                    code = CODE_UNCERT

            grid[m - 1, n - 1] = code

    # 2. Mark all (1, n), (2, n), and (3, n) as globally proven (exact)
    promoted_m123 = 0
    for m_known in (1, 2, 3):
        if m_known <= m_max:
            for n in range(m_known, n_max + 1):
                if grid[m_known - 1, n - 1] != CODE_GLOBAL:
                    grid[m_known - 1, n - 1] = CODE_GLOBAL
                    promoted_m123 += 1

    # 3. Extend proven infinite families:
    #    (a) (1, k) -> all divisible multiples (m, m * k)
    #    (b) (2, 2q + 1) -> all half-integer multiples (2d, (2q + 1)d) [Theorem 3.2]
    extended_1n = 0
    for k in range(1, n_max + 1):
        if grid[0, k - 1] == CODE_GLOBAL:
            for m in range(2, m_max + 1):
                n_mult = m * k
                if n_mult > n_max:
                    break
                if grid[m - 1, n_mult - 1] != CODE_GLOBAL:
                    grid[m - 1, n_mult - 1] = CODE_GLOBAL
                    extended_1n += 1

    extended_half_int = 0
    for m in range(4, m_max + 1, 2):
        d = m // 2
        for n in range(m + d, n_max + 1, m):
            if grid[m - 1, n - 1] != CODE_GLOBAL:
                grid[m - 1, n - 1] = CODE_GLOBAL
                extended_half_int += 1

    # 4. Extend known (m, n) with m > 1 to unknown (d*m, d*n) as lightened "unproven" categories
    #    (if multiple known divisors map to the same unknown cell, keep the strongest status)
    base_grid = grid.copy()
    unproven_map = {
        CODE_GLOBAL: CODE_GLOBAL_UNPROVEN,
        CODE_LOCAL_EXACT: CODE_LOCAL_EXACT_UNPROVEN,
        CODE_LOCAL_NUM: CODE_LOCAL_NUM_UNPROVEN,
        CODE_UNCERT: CODE_UNCERT_UNPROVEN,
    }
    for m in range(2, m_max + 1):
        for n in range(m, n_max + 1):
            src = int(base_grid[m - 1, n - 1])
            if src not in unproven_map:
                continue
            ext_code = unproven_map[src]
            d = 2
            while d * m <= m_max and d * n <= n_max:
                tm, tn = d * m, d * n
                if base_grid[tm - 1, tn - 1] == CODE_UNKNOWN and ext_code < grid[tm - 1, tn - 1]:
                    grid[tm - 1, tn - 1] = ext_code
                d += 1

    # 5. Compute final category counts over valid (m, n) pairs (n >= m)
    cat_counts = Counter()
    for m in range(1, m_max + 1):
        for n in range(m, n_max + 1):
            cat_counts[int(grid[m - 1, n - 1])] += 1

    all_cats = (
        CODE_GLOBAL,
        CODE_GLOBAL_UNPROVEN,
        CODE_LOCAL_EXACT,
        CODE_LOCAL_EXACT_UNPROVEN,
        CODE_LOCAL_NUM,
        CODE_LOCAL_NUM_UNPROVEN,
        CODE_UNCERT,
        CODE_UNCERT_UNPROVEN,
        CODE_UNKNOWN,
    )
    total_valid = sum(cat_counts[k] for k in all_cats)
    unproven_total = sum(
        cat_counts[k]
        for k in (
            CODE_GLOBAL_UNPROVEN,
            CODE_LOCAL_EXACT_UNPROVEN,
            CODE_LOCAL_NUM_UNPROVEN,
            CODE_UNCERT_UNPROVEN,
        )
    )

    labels = {
        CODE_GLOBAL: "Globally proven (exact)",
        CODE_GLOBAL_UNPROVEN: "Globally proven (exact) — unproven",
        CODE_LOCAL_EXACT: "Locally certified (exact minpoly)",
        CODE_LOCAL_EXACT_UNPROVEN: "Locally certified (exact minpoly) — unproven",
        CODE_LOCAL_NUM: "Locally certified (numerical only)",
        CODE_LOCAL_NUM_UNPROVEN: "Locally certified (numerical only) — unproven",
        CODE_UNCERT: "Numerical / uncertified",
        CODE_UNCERT_UNPROVEN: "Numerical / uncertified — unproven",
        CODE_UNKNOWN: "Unknown / missing",
    }
    colors = [
        "#f7f7f7",  # 0: N/A (n < m)
        "#1b7837",  # 1: Globally proven (exact) — forest green
        "#5ea873",  # 2: Globally proven (exact) — unproven (lighter forest green)
        "#86efac",  # 3: Locally certified (exact minpoly) — light green
        "#c2f7d6",  # 4: Locally certified (exact minpoly) — unproven (pale mint green)
        "#e69f00",  # 5: Locally certified (numerical only) — amber
        "#f2cf80",  # 6: Locally certified (numerical only) — unproven (light amber)
        "#762a83",  # 7: Numerical / uncertified — purple
        "#c294cb",  # 8: Numerical / uncertified — unproven (light lavender)
        "#e06666",  # 9: Unknown / missing — lighter red
    ]

    print(f"=== Status Summary for 1 <= m <= {m_max}, m <= n <= {n_max} (total={total_valid}) ===")
    print(f"  Repo directory                     : {repo}")
    print(f"  Global/ directory entries detected : {len(global_pairs)}")
    print(f"  Promoted (1, n), (2, n), (3, n)    : {promoted_m123}")
    print(f"  Proven multiples from (1, k)       : {extended_1n}")
    print(f"  Proven half-int (2d, (2q+1)d)      : {extended_half_int}")
    print(f"  Unproven multiples from m > 1      : {unproven_total}")
    print(f"  Raw cert_*.json status breakdown   : {dict(raw_status_counts)}")
    for k in all_cats:
        cnt = cat_counts[k]
        if cnt > 0 or k in (CODE_GLOBAL, CODE_LOCAL_EXACT, CODE_LOCAL_NUM, CODE_UNKNOWN):
            print(f"  [{k}] {labels[k]:46s}: {cnt:4d} ({100.0 * cnt / total_valid:6.2f}%)")

    cmap = ListedColormap(colors)
    norm = BoundaryNorm(np.arange(-0.5, len(colors) + 0.5, 1.0), cmap.N)

    legend_handles = [
        Patch(
            facecolor=colors[k],
            edgecolor="#444444",
            linewidth=0.6,
            label=f"{labels[k]} ({cat_counts[k]:,})",
        )
        for k in all_cats
        if cat_counts[k] > 0 or k in (CODE_GLOBAL, CODE_LOCAL_EXACT, CODE_LOCAL_NUM, CODE_UNKNOWN)
    ]
    legend_handles.append(
        Patch(facecolor=colors[CODE_NA], edgecolor="#cccccc", linewidth=0.6, label="N/A (n < m)")
    )

    exact_total = cat_counts[CODE_GLOBAL] + cat_counts[CODE_LOCAL_EXACT]
    subtitle = (
        f"Exact: {exact_total:,}/{total_valid:,} ({100.0 * exact_total / total_valid:.2f}%)  |  "
        f"Global: {cat_counts[CODE_GLOBAL]:,}  |  Local Exact: {cat_counts[CODE_LOCAL_EXACT]:,}  |  "
        f"Local Num-Only: {cat_counts[CODE_LOCAL_NUM]:,}"
    )
    if unproven_total > 0:
        subtitle += f"  |  Unproven Mult: {unproven_total:,}"

    cell_in = 0.14
    if args.n_vs_m:
        # Optional portrait: n (y-axis) vs. m (x-axis)
        fig_w = max(8.2, m_max * cell_in + 1.6)
        fig_h = max(12.0, n_max * cell_in + 1.8)
        fig, ax = plt.subplots(figsize=(fig_w, fig_h), constrained_layout=True)
        ax.imshow(
            grid.T,
            cmap=cmap,
            norm=norm,
            origin="lower",
            aspect="equal",
            interpolation="nearest",
            extent=[0.5, m_max + 0.5, 0.5, n_max + 0.5],
        )
        ax.set_xlabel("m (inner cube dimension)", fontsize=12, fontweight="bold")
        ax.set_ylabel("n (outer cube dimension)", fontsize=12, fontweight="bold")
        ax.set_xticks([1] + list(range(5, m_max + 1, 5)))
        ax.set_yticks([1] + list(range(5, n_max + 1, 5)))
        ax.set_xticks(np.arange(0.5, m_max + 1, 1), minor=True)
        ax.set_yticks(np.arange(0.5, n_max + 1, 1), minor=True)
        ax.legend(handles=legend_handles, loc="lower right", frameon=True, framealpha=0.95, fontsize=8.8)
        fig.suptitle(
            f"Generalized Prince Rupert Status Map: n vs. m (1 ≤ m ≤ {m_max}, m ≤ n ≤ {n_max})",
            fontsize=11.5,
            fontweight="bold",
        )
        ax.set_title(subtitle, fontsize=9.2, fontweight="normal", pad=8)
    else:
        # Default landscape: m (y-axis) vs. n (x-axis)
        fig_w = max(12.0, n_max * cell_in + 1.4)
        fig_h = max(6.4, m_max * cell_in + 1.6)
        fig, ax = plt.subplots(figsize=(fig_w, fig_h), constrained_layout=True)
        ax.imshow(
            grid,
            cmap=cmap,
            norm=norm,
            origin="lower",
            aspect="equal",
            interpolation="nearest",
            extent=[0.5, n_max + 0.5, 0.5, m_max + 0.5],
        )
        ax.set_xlabel("n (outer cube dimension)", fontsize=12, fontweight="bold")
        ax.set_ylabel("m (inner cube dimension)", fontsize=12, fontweight="bold")
        ax.set_xticks([1] + list(range(5, n_max + 1, 5)))
        ax.set_yticks([1] + list(range(5, m_max + 1, 5)))
        ax.set_xticks(np.arange(0.5, n_max + 1, 1), minor=True)
        ax.set_yticks(np.arange(0.5, m_max + 1, 1), minor=True)
        ax.legend(handles=legend_handles, loc="upper left", frameon=True, framealpha=0.95, fontsize=9.0)
        fig.suptitle(
            f"Generalized Prince Rupert Status Map: m vs. n (1 ≤ m ≤ {m_max}, m ≤ n ≤ {n_max})",
            fontsize=13.0,
            fontweight="bold",
        )
        ax.set_title(subtitle, fontsize=10.5, fontweight="normal", pad=8)

    diag_end = min(m_max, n_max) + 0.5
    ax.plot([0.5, diag_end], [0.5, diag_end], color="#333333", lw=0.8, ls="--", alpha=0.6)
    ax.grid(which="minor", color="#ffffff", linestyle="-", linewidth=0.35, alpha=0.85)
    ax.tick_params(which="minor", length=0)
    ax.tick_params(which="major", labelsize=8.5)

    saved = []
    for ext in formats:
        out_p = out_dir / f"{args.out_name}.{ext}"
        save_kw = {"dpi": args.dpi} if ext in RASTER_FORMATS else {}
        fig.savefig(out_p, **save_kw)
        saved.append(str(out_p))
    plt.close(fig)
    print("  Saved: " + ", ".join(saved))


if __name__ == "__main__":
    main()
