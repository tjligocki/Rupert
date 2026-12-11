#!/usr/bin/env python3
"""Plot lambda(m, n) grouped by (m, r) family with n on the x-axis and lambda on the y-axis."""

import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


# Distinct sequential hue families for the combined plot (one hue family per m)
_M_CMAPS = [
    plt.cm.Greys,
    plt.cm.Reds,
    plt.cm.Blues,
    plt.cm.Greens,
    plt.cm.Oranges,
    plt.cm.Purples,
    plt.cm.YlGnBu,
    plt.cm.RdPu,
    plt.cm.YlOrBr,
    plt.cm.BuGn,
]

_LINESTYLES = ["-", "--", "-.", ":", (0, (5, 1.5)), (0, (3, 1, 1, 1)), (0, (1, 1))]
_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "*"]


def load_data(csv_path: Path, m_list: list[int], n_max: int, include_diag: bool):
    """Return nested dict data[m][r] = list of (n, lambda_val) sorted by n."""
    m_set = set(m_list)
    data = defaultdict(lambda: defaultdict(list))

    if include_diag:
        for m in m_list:
            if m <= n_max:
                data[m][0].append((m, 1.0))

    with csv_path.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh):
            m = int(row["m"])
            n = int(row["n"])
            if m not in m_set or n > n_max:
                continue
            r = int(row["r"]) if "r" in row and row["r"] != "" else (n % m)
            lam = float(row["lambda_exact"])
            data[m][r].append((n, lam))

    for m in data:
        for r in data[m]:
            data[m][r].sort(key=lambda t: t[0])
    return data


def color_for_mr(m_idx: int, r: int, m: int):
    """Shade within m's hue family so m-sets stay visually grouped while r-curves remain distinct."""
    cmap = _M_CMAPS[m_idx % len(_M_CMAPS)]
    if m == 1:
        return cmap(0.85)
    # Darkest for r=0, progressing through well-saturated midtones
    t = 0.90 - 0.50 * (r / max(1, m - 1))
    return cmap(t)


def place_labels_no_overlap(y_targets: list[float], y_lo: float, y_hi: float, min_frac: float = 0.055):
    """Greedy vertical repel for right-margin labels (expects list sorted ascending)."""
    if len(y_targets) <= 1:
        return list(y_targets)
    span = max(1e-9, y_hi - y_lo)
    min_gap = min_frac * span
    ys = list(y_targets)
    # Forward pass (push up)
    for i in range(1, len(ys)):
        if ys[i] - ys[i - 1] < min_gap:
            ys[i] = ys[i - 1] + min_gap
    # If pushed past top bound, shift back down and sweep backward
    if ys[-1] > y_hi:
        shift = ys[-1] - y_hi
        ys = [y - shift for y in ys]
        for i in range(len(ys) - 2, -1, -1):
            if ys[i + 1] - ys[i] < min_gap:
                ys[i] = ys[i + 1] - min_gap
    return ys


def plot_combined(data, m_list: list[int], n_max: int, out_prefix: Path):
    fig, (ax_full, ax_zoom) = plt.subplots(
        1, 2, figsize=(16.5, 7.6), gridspec_kw={"width_ratios": [1.0, 1.0]}
    )

    for ax, is_zoom in ((ax_full, False), (ax_zoom, True)):
        zoom_labels = []
        for m_idx, m in enumerate(m_list):
            if m not in data:
                continue
            r_vals = sorted(data[m].keys())
            end_ys = []
            y_at_10 = []
            for r in r_vals:
                pts = data[m][r]
                xs = [pt[0] for pt in pts]
                ys = [pt[1] for pt in pts]
                col = color_for_mr(m_idx, r, m)
                ls = _LINESTYLES[r % len(_LINESTYLES)]
                mk = _MARKERS[r % len(_MARKERS)]
                lw = 1.8 if r == 0 else 1.25
                ms = (4.0 if r > 0 else 3.4) if is_zoom else (2.6 if r > 0 else 2.2)
                ax.plot(
                    xs, ys,
                    color=col, linestyle=ls, linewidth=lw,
                    marker=mk, markersize=ms,
                    alpha=0.92, zorder=3,
                )
                end_ys.append(ys[-1])
                if xs[0] <= 10.0 <= xs[-1]:
                    y_at_10.append(float(np.interp(10.0, xs, ys)))

            col_head = color_for_mr(m_idx, 0, m)
            if not is_zoom and end_ys:
                y_mid = float(np.median(end_ys))
                ax.annotate(
                    f"m={m}",
                    xy=(n_max, y_mid),
                    xytext=(n_max + 1.1, y_mid),
                    fontsize=8.5,
                    fontweight="bold",
                    color=col_head,
                    va="center",
                    ha="left",
                )
            elif is_zoom and y_at_10:
                zoom_labels.append((float(np.median(y_at_10)), m, col_head))

        ax.set_xlabel(r"Ambient dimension $n$", fontsize=11)
        ax.set_ylabel(r"Squared Rupert constant $\lambda^*(m, n)$", fontsize=11)
        if is_zoom:
            ax.set_xlim(0.0, 10.0)
            ax.set_ylim(0.0, 10.0)
            ax.set_xticks(range(0, 11, 1))
            ax.set_yticks(range(0, 11, 1))
            ax.set_title(r"Combined Families by $(m, r)$ — Linear Zoom ($0 \leq n, \lambda^* \leq 10$)", fontsize=12)
            zoom_labels.sort(key=lambda t: t[0])
            placed_ys = place_labels_no_overlap(
                [t[0] for t in zoom_labels], 0.25, 9.95, min_frac=0.042
            )
            for (y_raw, m, col_head), y_lbl in zip(zoom_labels, placed_ys):
                ax.annotate(
                    f"m={m}",
                    xy=(10.0, y_lbl),
                    xytext=(5, 0),
                    textcoords="offset points",
                    fontsize=8.5,
                    fontweight="bold",
                    color=col_head,
                    va="center",
                    ha="left",
                    annotation_clip=False,
                )
        else:
            ax.set_xlim(0.5, n_max + 5.0)
            ax.set_title(r"Combined Families by $(m, r)$ — Full Linear Scale", fontsize=12)
        ax.grid(True, alpha=0.25)

    # Grouped column-major legend: each column has bold header "m = k" followed by "r = 0..k-1"
    handles, labels = [], []
    use_padded_cols = len(m_list) <= 8
    max_col_h = max((len(data[m]) + 1 for m in m_list if m in data), default=2)
    blank = Line2D([], [], linestyle="none", marker="", alpha=0.0)

    for m_idx, m in enumerate(m_list):
        if m not in data:
            continue
        col_head = color_for_mr(m_idx, 0, m)
        handles.append(Line2D([0], [0], color=col_head, lw=2.8))
        labels.append(f"m = {m}")
        r_vals = sorted(data[m].keys())
        for r in r_vals:
            col = color_for_mr(m_idx, r, m)
            ls = _LINESTYLES[r % len(_LINESTYLES)]
            mk = _MARKERS[r % len(_MARKERS)]
            handles.append(Line2D([0], [0], color=col, linestyle=ls, lw=1.4, marker=mk, markersize=4.0))
            labels.append(f"  r = {r}")
        if use_padded_cols:
            for _ in range(max_col_h - (len(r_vals) + 1)):
                handles.append(blank)
                labels.append("")

    ncol = len(m_list) if use_padded_cols else min(8, len(m_list))
    leg = fig.legend(
        handles, labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.02),
        ncol=ncol,
        fontsize=8.3,
        frameon=True,
        framealpha=0.96,
        columnspacing=1.1,
        handlelength=2.2,
    )
    for txt in leg.get_texts():
        if txt.get_text().startswith("m = "):
            txt.set_fontweight("bold")

    m_desc = f"{m_list[0]}..{m_list[-1]}" if m_list == list(range(m_list[0], m_list[-1] + 1)) else ",".join(map(str, m_list))
    fig.suptitle(
        rf"Generalized Prince Rupert Constant $\lambda(m, n)$ by Family $(m, r)$ ($m \in \{{{m_desc}\}},\; n \leq {n_max}$)",
        fontsize=13.5, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=[0.0, 0.04, 0.985, 0.96])

    pdf_p = out_prefix.with_suffix(".pdf")
    png_p = out_prefix.with_suffix(".png")
    fig.savefig(pdf_p, dpi=200, bbox_inches="tight")
    fig.savefig(png_p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {pdf_p} and {png_p}")


def plot_panels(data, m_list: list[int], n_max: int, out_prefix: Path):
    n_panels = len(m_list)
    ncols = min(3, n_panels) if n_panels <= 6 else min(4, math.ceil(math.sqrt(n_panels)))
    nrows = math.ceil(n_panels / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.2 * ncols, 4.1 * nrows), squeeze=False)
    flat_axes = [ax for row in axes for ax in row]

    for idx, m in enumerate(m_list):
        ax = flat_axes[idx]
        if m not in data:
            ax.set_visible(False)
            continue

        # Trace upper bound lambda <= n / m
        n_ref = np.linspace(m, n_max, 200)
        ax.plot(n_ref, n_ref / m, color="#bbbbbb", linestyle=":", lw=1.0, label="n/m bound", zorder=1)

        r_vals = sorted(data[m].keys())
        cmap_r = plt.cm.tab10 if len(r_vals) <= 10 else plt.cm.turbo
        endpoints = []
        y_all = []

        for j, r in enumerate(r_vals):
            pts = data[m][r]
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            y_all.extend(ys)
            col = cmap_r(j / 10.0) if len(r_vals) <= 10 else cmap_r(j / max(1, len(r_vals) - 1))
            ls = "-" if r == 0 else _LINESTYLES[r % len(_LINESTYLES)]
            mk = _MARKERS[r % len(_MARKERS)]
            ax.plot(
                xs, ys,
                color=col, linestyle=ls, linewidth=1.6 if r == 0 else 1.25,
                marker=mk, markersize=3.2, label=f"r = {r}", zorder=3,
            )
            endpoints.append((ys[-1], xs[-1], r, col))

        y_min, y_max = min(y_all), max(y_all)
        pad = 0.08 * max(1.0, y_max - y_min)
        ax.set_ylim(max(0.5, y_min - pad), y_max + pad)
        ax.set_xlim(max(0.5, m - 1.5), n_max + 7.5)

        # Collision-free right-edge labels for each r curve
        endpoints.sort(key=lambda t: t[0])
        placed_ys = place_labels_no_overlap(
            [ep[0] for ep in endpoints],
            ax.get_ylim()[0] + 0.03 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            ax.get_ylim()[1] - 0.03 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            min_frac=0.065 if len(r_vals) <= 8 else 0.045,
        )
        for (y_end, x_end, r, col), y_lbl in zip(endpoints, placed_ys):
            ax.plot([x_end + 0.4, n_max + 1.8], [y_end, y_lbl], color=col, lw=0.65, alpha=0.65, zorder=2)
            ax.text(n_max + 2.1, y_lbl, f"r={r}", color=col, fontsize=7.6, fontweight="bold", va="center", ha="left")

        ax.set_title(f"m = {m}  ({len(r_vals)} remainder families)", fontsize=10.5, fontweight="bold")
        ax.set_xlabel(r"$n$", fontsize=9.5)
        ax.set_ylabel(r"$\lambda^*(m, n)$", fontsize=9.5)
        ax.grid(True, alpha=0.25)
        ax.legend(loc="upper left", fontsize=7.2, ncol=2 if len(r_vals) > 5 else 1, framealpha=0.9)

    for idx in range(n_panels, len(flat_axes)):
        flat_axes[idx].set_visible(False)

    m_desc = f"{m_list[0]}..{m_list[-1]}" if m_list == list(range(m_list[0], m_list[-1] + 1)) else ",".join(map(str, m_list))
    fig.suptitle(
        rf"$\lambda^*(m, n)$ by Residue Family $r = n \,\mathrm{{mod}}\,m$ — Grouped by $m \in \{{{m_desc}\}}$ ($n \leq {n_max}$)",
        fontsize=13.5, fontweight="bold", y=0.995,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.97])

    pdf_p = out_prefix.with_suffix(".pdf")
    png_p = out_prefix.with_suffix(".png")
    fig.savefig(pdf_p, dpi=200, bbox_inches="tight")
    fig.savefig(png_p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {pdf_p} and {png_p}")


def main():
    ap = argparse.ArgumentParser(description="Plot lambda(m, n) by (m, r) family.")
    ap.add_argument("--csv", type=Path, default=Path("Local/rupert_m1_to_m25_n50_archival.csv"))
    ap.add_argument("--m-list", type=int, nargs="+", default=list(range(1, 8)), help="Values of m to plot (default: 1..7)")
    ap.add_argument("--n-max", type=int, default=50, help="Maximum n (default: 50)")
    ap.add_argument("--no-diag", action="store_true", help="Omit diagonal (m, m) -> lambda = 1 points")
    ap.add_argument("--out-dir", type=Path, default=Path("Docs"))
    args = ap.parse_args()

    m_list = sorted(set(args.m_list))
    data = load_data(args.csv, m_list, args.n_max, include_diag=not args.no_diag)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    plot_combined(data, m_list, args.n_max, args.out_dir / "rupert_lambda_by_mr_combined")
    plot_panels(data, m_list, args.n_max, args.out_dir / "rupert_lambda_by_mr_panels")


if __name__ == "__main__":
    main()
