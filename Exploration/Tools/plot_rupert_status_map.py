#!/usr/bin/env python3
"""Plot Generalized Prince Rupert (m, n) status heat-map (PNG + vector PDF).

Portable across macOS and Linux. Auto-detects Exploration/ relative to this
script, the current directory, or ~/Rupert/Exploration (override via --repo).
Defaults to landscape m vs. n (n on x-axis) with square cells up to m = 50.
"""

import argparse
import json
import re
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

LABELS = {
    1: "Globally proven (exact)",
    2: "Locally certified (exact minpoly)",
    3: "Locally certified (numerical only)",
    4: "Numerical / uncertified",
    5: "Unknown / missing",
}
COLORS = [
    "#f7f7f7",  # 0: n < m (N/A)
    "#1b7837",  # 1: Globally proven (exact) — forest green
    "#86efac",  # 2: Locally certified (exact minpoly) — light green
    "#e69f00",  # 3: Locally certified (numerical only) — amber
    "#762a83",  # 4: Numerical / uncertified — purple
    "#7f1d1d",  # 5: Unknown / missing — dark red
]


def resolve_repo(repo_arg: str | None) -> Path:
    candidates = []
    if repo_arg:
        candidates.append(Path(repo_arg).expanduser())
    here = Path(__file__).resolve().parent
    candidates.extend([here.parent, Path.cwd(), Path.home() / "Rupert" / "Exploration"])
    for c in candidates:
        if (c / "Local").is_dir() and (c / "data_manifest.json").is_file():
            return c.resolve()
    raise FileNotFoundError("Could not locate Exploration/ (pass --repo /path/to/Rupert/Exploration).")


def main():
    ap = argparse.ArgumentParser(description="Plot Generalized Prince Rupert (m, n) status map.")
    ap.add_argument("--repo", default=None, help="Path to Exploration/ directory (auto-detected by default).")
    ap.add_argument("--out-dir", default=".", help="Output directory for .png and .pdf (default: current directory).")
    ap.add_argument("--m-max", type=int, default=50, help="Maximum m to plot (default: 50).")
    ap.add_argument("--n-max", type=int, default=100, help="Maximum n to plot (default: 100).")
    ap.add_argument("--n-vs-m", action="store_true", help="Plot portrait n vs. m instead of landscape m vs. n.")
    args = ap.parse_args()

    repo = resolve_repo(args.repo)
    out_dir = Path(args.out_dir).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    m_max, n_max = args.m_max, args.n_max
    local_dir, global_dir = repo / "Local", repo / "Global"

    global_pairs = set()
    if global_dir.is_dir():
        pat = re.compile(r"(?:^|[^\d])(\d{3})_(\d{3})(?:[^\d]|$)")
        for p in global_dir.rglob("*"):
            mh = pat.search(p.name)
            if mh:
                global_pairs.add((int(mh.group(1)), int(mh.group(2))))

    grid = np.zeros((n_max, m_max), dtype=int)
    raw_status_counts = Counter()
    cat_counts = Counter()

    for m in range(1, m_max + 1):
        for n in range(m, n_max + 1):
            tag = f"{m:03d}_{n:03d}"
            cert_p = local_dir / f"rupert_{tag}" / f"cert_{tag}.json"
            if not cert_p.is_file():
                code = 5
                raw_status_counts["MISSING"] += 1
            else:
                c = json.loads(cert_p.read_text(encoding="utf-8"))
                st = str(c.get("status", "UNKNOWN"))
                raw_status_counts[st] += 1
                pl = c.get("poly_lambda")
                has_exact = isinstance(pl, dict) and bool(pl.get("degree"))
                loc_ok = bool(c.get("local_optimality_certified", False))
                if st == "EXACT_GLOBAL_PROVEN" or (m, n) in global_pairs:
                    code = 1
                elif has_exact and (loc_ok or st == "EXACT_LOCAL_CERTIFIED"):
                    code = 2
                elif loc_ok or st == "NUMERICAL_ONLY":
                    code = 3
                else:
                    code = 4
            grid[n - 1, m - 1] = code
            cat_counts[code] += 1

    total_valid = sum(cat_counts[k] for k in (1, 2, 3, 4, 5))
    print(f"=== Status Summary for 1 <= m <= {m_max}, m <= n <= {n_max} (total={total_valid}) ===")
    print(f"  Repo: {repo} | Global/ entries: {len(global_pairs)}")
    print(f"  Raw cert_*.json statuses: {dict(raw_status_counts)}")
    for k in (1, 2, 3, 4, 5):
        cnt = cat_counts[k]
        print(f"  [{k}] {LABELS[k]:36s}: {cnt:4d} ({100.0 * cnt / total_valid:6.2f}%)")

    cmap = ListedColormap(COLORS)
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5], cmap.N)
    legend_handles = [
        Patch(facecolor=COLORS[k], edgecolor="#444444", linewidth=0.6, label=f"{LABELS[k]} ({cat_counts[k]:,})")
        for k in (1, 2, 3, 4, 5)
        if cat_counts[k] > 0 or k in (1, 2, 3, 5)
    ]
    legend_handles.append(Patch(facecolor=COLORS[0], edgecolor="#cccccc", linewidth=0.6, label="N/A (n < m)"))

    if args.n_vs_m:
        fig, ax = plt.subplots(figsize=(8.6, 15.6), constrained_layout=True)
        ax.imshow(grid, cmap=cmap, norm=norm, origin="lower", aspect="equal", interpolation="nearest",
                  extent=[0.5, m_max + 0.5, 0.5, n_max + 0.5])
        ax.set_xlabel("m (inner cube dimension)", fontsize=12, fontweight="bold")
        ax.set_ylabel("n (outer cube dimension)", fontsize=12, fontweight="bold")
        ax.set_xticks([1] + list(range(5, m_max + 1, 5)))
        ax.set_yticks([1] + list(range(5, n_max + 1, 5)))
        ax.set_xticks(np.arange(0.5, m_max + 1, 1), minor=True)
        ax.set_yticks(np.arange(0.5, n_max + 1, 1), minor=True)
        ax.legend(handles=legend_handles, loc="lower right", frameon=True, framealpha=0.95, fontsize=9.5)
        stem = f"rupert_status_map_n_vs_m_m{m_max}"
        title_axes = "n vs. m"
    else:
        fig, ax = plt.subplots(figsize=(16.2, 8.8), constrained_layout=True)
        ax.imshow(grid.T, cmap=cmap, norm=norm, origin="lower", aspect="equal", interpolation="nearest",
                  extent=[0.5, n_max + 0.5, 0.5, m_max + 0.5])
        ax.set_xlabel("n (outer cube dimension)", fontsize=12, fontweight="bold")
        ax.set_ylabel("m (inner cube dimension)", fontsize=12, fontweight="bold")
        ax.set_xticks([1] + list(range(5, n_max + 1, 5)))
        ax.set_yticks([1] + list(range(5, m_max + 1, 5)))
        ax.set_xticks(np.arange(0.5, n_max + 1, 1), minor=True)
        ax.set_yticks(np.arange(0.5, m_max + 1, 1), minor=True)
        ax.legend(handles=legend_handles, loc="upper left", frameon=True, framealpha=0.95, fontsize=9.5)
        stem = f"rupert_status_map_m_vs_n_m{m_max}"
        title_axes = "m vs. n"

    ax.plot([0.5, m_max + 0.5], [0.5, m_max + 0.5], color="#333333", lw=0.8, ls="--", alpha=0.6)
    ax.set_title(
        f"Generalized Prince Rupert Status Map: {title_axes} (1 ≤ m ≤ {m_max}, m ≤ n ≤ {n_max})\n"
        f"Exact: {cat_counts[1] + cat_counts[2]:,}/{total_valid:,} ({100.0*(cat_counts[1]+cat_counts[2])/total_valid:.2f}%)  |  "
        f"Global: {cat_counts[1]:,}  |  Local Exact: {cat_counts[2]:,}  |  Local Num-Only: {cat_counts[3]:,}",
        fontsize=11.5,
        pad=10,
    )
    ax.grid(which="minor", color="#ffffff", linestyle="-", linewidth=0.35, alpha=0.85)
    ax.tick_params(which="minor", length=0)
    ax.tick_params(which="major", labelsize=8.5)

    png_p, pdf_p = out_dir / f"{stem}.png", out_dir / f"{stem}.pdf"
    fig.savefig(png_p, dpi=220)
    fig.savefig(pdf_p)
    plt.close(fig)
    print(f"  Saved: {png_p} and {pdf_p}")


if __name__ == "__main__":
    main()
