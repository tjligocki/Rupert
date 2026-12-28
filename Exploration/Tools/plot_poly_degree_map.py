#!/usr/bin/env python3
"""Generate Docs/rupert_poly_degree_map.{pdf,png} with full-spectrum log degree color scaling."""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent,):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import gzip
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
import poly_io

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, LogNorm
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedFormatter, FixedLocator
import numpy as np

sys.set_int_max_str_digits(0)


def get_cmap_by_name(name: str):
    if name == "nipy_spectral_trim":
        return ListedColormap(plt.cm.nipy_spectral(np.linspace(0.08, 0.92, 256)), name="nipy_spectral_trim")
    if name == "gnuplot2_trim":
        return ListedColormap(plt.cm.gnuplot2(np.linspace(0.10, 0.94, 256)), name="gnuplot2_trim")
    return plt.get_cmap(name).copy()


def contrast_text_color(rgba) -> str:
    lum = 0.2126 * rgba[0] + 0.7152 * rgba[1] + 0.0722 * rgba[2]
    return "black" if lum > 0.44 else "white"


def shift_poly_asc(coeffs, q):
    import flint
    if q == 0:
        out = [int(c) for c in coeffs]
    else:
        pow_cache = {}
        def _xq_pow(k):
            p = pow_cache.get(k)
            if p is None:
                p = flint.fmpz_poly([q, 1]) ** k
                pow_cache[k] = p
            return p
        def _rec(arr):
            n = len(arr)
            if n == 0:
                return flint.fmpz_poly([])
            if n == 1:
                return flint.fmpz_poly([arr[0]])
            mid = n // 2
            return _rec(arr[:mid]) + _rec(arr[mid:]) * _xq_pow(mid)
        res = _rec(coeffs)
        out = [int(res[i]) for i in range(len(coeffs))]
    if out and out[-1] < 0:
        out = [-c for c in out]
    return tuple(out)


def detect_max_m(local_dir: Path, n_max: int) -> int:
    max_m = 7
    for m in range(8, 26):
        found = False
        for n in range(m + 1, n_max + 1):
            p = local_dir / f"rupert_{m:03d}_{n:03d}" / f"cert_{m:03d}_{n:03d}.json"
            if not p.exists():
                continue
            cd = json.load(p.open(encoding="utf-8"))
            if cd.get("poly_lambda"):
                found = True
                break
        if found:
            max_m = m
    return max_m


def load_degree_data(local_dir: Path, m_max: int, n_max: int):
    poly_map = {}
    deg_hist = Counter()
    unique_deltas = defaultdict(list)
    open_pairs = []
    total_pairs = 0

    for m in range(1, m_max + 1):
        for n in range(m + 1, n_max + 1):
            total_pairs += 1
            q, rem = divmod(n, m)
            tag = f"{m:03d}_{n:03d}"
            cd = json.load((local_dir / f"rupert_{tag}" / f"cert_{tag}.json").open(encoding="utf-8"))
            poly = cd.get("poly_lambda")
            c = poly.get("coeffs_asc") if isinstance(poly, dict) else (poly if isinstance(poly, list) else None)
            c_file = poly.get("coeffs_asc_file") if isinstance(poly, dict) else None
            if not c and not c_file:
                open_pairs.append((m, n))
                continue
            if c:
                coeffs = [int(x) for x in c]
                d = len(coeffs) - 1
                p_delta = shift_poly_asc(coeffs, q)
                max_dig = max(0.5, math.log10(max(abs(x) for x in p_delta)))
            elif poly.get("delta_max_coeff_digits") is not None and poly.get("coeffs_asc_sha256_raw"):
                d = int(poly["degree"])
                p_delta = ("GZ_EXT", poly["coeffs_asc_sha256_raw"], q)
                max_dig = float(poly["delta_max_coeff_digits"])
            else:
                ext_data = json.loads(gzip.open(poly_io.resolve_blob_path(c_file), "rt", encoding="utf-8").read())
                coeffs = [int(x) for x in ext_data["coeffs_asc"]]
                d = len(coeffs) - 1
                p_delta = shift_poly_asc(coeffs, q)
                max_dig = max(0.5, math.log10(max(abs(x) for x in p_delta)))
            deg_hist[d] += 1
            rec = {"m": m, "n": n, "q": q, "r": rem, "deg": d, "p_delta": p_delta, "max_dig": max_dig}
            poly_map[(m, n)] = rec
            unique_deltas[p_delta].append(rec)

    return poly_map, deg_hist, unique_deltas, open_pairs, total_pairs


def draw_panel_a(ax, poly_map, open_pairs, m_min: int, m_max: int, n_max: int, max_deg: int, cmap_name: str, compact=False):
    row_specs = [(m, r) for m in range(m_min, m_max + 1) for r in list(range(1, m)) + [0]]
    row_to_y = {mr: idx for idx, mr in enumerate(row_specs)}
    n_rows = len(row_specs)

    norm_deg = LogNorm(vmin=1.0, vmax=float(max(2, max_deg)))
    cmap_deg = get_cmap_by_name(cmap_name)
    cmap_deg.set_bad((0.0, 0.0, 0.0, 0.0))

    grid_deg = np.full((n_rows, n_max), np.nan)
    for (m, n), rec in poly_map.items():
        if m_min <= m <= m_max:
            y = row_to_y[(m, n % m)]
            grid_deg[y, n - 1] = float(rec["deg"])

    for m in range(m_min, m_max + 1):
        ys = [row_to_y[(m, r)] for r in range(m)]
        if m % 2 == 0:
            ax.axhspan(min(ys) - 0.5, max(ys) + 0.5, color="#f3f4f8", zorder=0)
        if m < m_max:
            ax.axhline(max(ys) + 0.5, color="#333333", lw=0.9 if compact else 1.0, zorder=3)

    for m, n in open_pairs:
        if m_min <= m <= m_max:
            y = row_to_y[(m, n % m)]
            ax.add_patch(
                Rectangle((n - 0.5, y - 0.5), 1.0, 1.0, facecolor="#e4e7ee", edgecolor="#cfd4df", lw=0.35, zorder=2)
            )

    im = ax.imshow(
        np.ma.masked_invalid(grid_deg),
        origin="lower", aspect="auto",
        cmap=cmap_deg, norm=norm_deg,
        extent=[0.5, n_max + 0.5, -0.5, n_rows - 0.5],
        interpolation="nearest", zorder=2,
    )

    for m in range(m_min, m_max + 1):
        for n in range(m + 1, n_max + 1):
            y = row_to_y[(m, n % m)]
            if (m, n) in poly_map:
                d = poly_map[(m, n)]["deg"]
                txt_col = contrast_text_color(cmap_deg(norm_deg(d)))
                if compact:
                    fs = 2.4 if d >= 10000 else (3.0 if d >= 1000 else (3.4 if d >= 100 else 3.9))
                else:
                    fs = (
                        (3.1 if d >= 10000 else (3.8 if d >= 1000 else (4.4 if d >= 100 else 5.0)))
                        if n_rows > 45
                        else (3.7 if d >= 10000 else (4.4 if d >= 1000 else (5.1 if d >= 100 else 5.8)))
                    )
                ax.text(n, y, str(d), ha="center", va="center", fontsize=fs, color=txt_col, fontweight="bold", zorder=4)
            else:
                ax.text(n, y, "?", ha="center", va="center", fontsize=3.7 if compact else (4.6 if n_rows > 45 else 5.8), color="#555555", fontweight="bold", zorder=4)

    ax.set_xlim(max(1.5, m_min + 0.5), n_max + 0.5)
    ax.set_ylim(-0.5, n_rows - 0.5)
    ax.set_yticks(range(n_rows))
    ax.set_yticklabels([f"m={m}, r={r}" for m, r in row_specs], fontsize=3.9 if compact else (5.2 if n_rows > 45 else 7.0))
    ax.set_xticks(range(max(2, m_min + (m_min % 2)), n_max + 1, 2 if not compact else 4))
    ax.tick_params(axis="x", labelsize=7.0 if compact else 8.0)
    return im


def build_degree_map(local_dir: Path, out_dir: Path, m_max: int, n_max: int, cmap_name: str):
    poly_map, deg_hist, unique_deltas, open_pairs, total_pairs = load_degree_data(local_dir, m_max, n_max)
    max_deg = max(deg_hist.keys()) if deg_hist else 2
    n_rows = sum(range(1, m_max + 1))

    fig_h = max(8.8, min(17.6, 0.185 * n_rows + 1.5))
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(18.6, fig_h), gridspec_kw={"width_ratios": [1.95, 1.0]})

    im = draw_panel_a(ax1, poly_map, open_pairs, 1, m_max, n_max, max_deg, cmap_name, compact=False)

    tot_known = len(poly_map)
    status_tail = "100% Complete" if not open_pairs else f"{len(open_pairs)} open"
    ax1.set_title(
        rf"Exact Minimal Polynomial Degree Map by $(m, r)$ ($1 \leq m \leq {m_max}$, {tot_known} / {total_pairs} — {status_tail})"
    )
    ax1.set_xlabel("Ambient dimension $n$")
    ax1.set_ylabel("Subcube dimension & remainder $(m, r)$")

    cbar_deg = fig.colorbar(im, ax=ax1, orientation="horizontal", pad=0.055, fraction=0.032, aspect=48)
    pow2_ticks = [2**k for k in range(0, 16) if 2**k <= max_deg]
    if max_deg not in pow2_ticks and max_deg > pow2_ticks[-1] * 1.15:
        pow2_ticks.append(max_deg)
    cbar_deg.ax.xaxis.set_major_locator(FixedLocator(pow2_ticks))
    cbar_deg.ax.xaxis.set_major_formatter(FixedFormatter([str(t) for t in pow2_ticks]))
    cbar_deg.ax.xaxis.set_minor_locator(FixedLocator([]))
    cbar_deg.ax.tick_params(labelsize=8.0)
    cbar_deg.set_label(rf"Algebraic degree $\deg P_\lambda$ (log scale, colormap: {cmap_name})", fontsize=9.5)

    if open_pairs:
        ax1.legend(
            handles=[Patch(facecolor="#e4e7ee", edgecolor="#9aa2b2", lw=0.6, label=f"open / pending ({len(open_pairs)})")],
            loc="lower right", fontsize=8.0, frameon=True, framealpha=0.95,
        )

    sorted_groups = sorted(
        unique_deltas.items(),
        key=lambda kv: (kv[1][0]["deg"], min((r["m"], r["n"]) for r in kv[1])),
    )
    xs, ys, cs, labels = [], [], [], []
    for p_delta, recs in sorted_groups:
        prim = sorted(recs, key=lambda r: (r["m"], r["n"]))[0]
        d = prim["deg"]
        if d == 1 and p_delta == (0, 1):
            continue
        max_dig = prim["max_dig"]
        xs.append(d)
        ys.append(max_dig)
        cs.append(prim["m"])
        labels.append((d, max_dig, f"({prim['m']},{prim['n']})", prim["m"]))

    sc = ax2.scatter(xs, ys, c=cs, cmap="turbo", vmin=2, vmax=max(7, m_max), s=48, edgecolors="black", lw=0.5, alpha=0.92, zorder=3)
    max_x = max(xs) if xs else 2048
    max_y = max(ys) if ys else 1200
    d_ref = np.logspace(0, math.log10(max_x * 1.4), 100)
    ax2.plot(d_ref, 0.55 * d_ref, "--", color="#666666", lw=0.9, alpha=0.65, label=r"$h \approx 0.55\,\deg P_\Delta$", zorder=1)

    custom_offsets = {
        "(7,43)": (-48, -6),
        "(13,44)": (5, -4),
        "(7,36)": (-48, 3),
        "(8,41)": (-48, -10),
        "(11,45)": (5, -2),
        "(7,8)": (-44, -10),
        "(11,25)": (5, -6),
        "(6,31)": (-46, 3),
        "(12,41)": (-48, 3),
        "(6,13)": (5, -9),
        "(11,24)": (-48, 4),
        "(13,34)": (5, -4),
        "(11,50)": (5, -4),
        "(6,25)": (5, -2),
        "(6,7)": (-40, -10),
        "(7,15)": (5, -6),
        "(13,47)": (-48, 4),
        "(8,19)": (-44, -9),
        "(9,10)": (-44, -10),
    }
    for d, yv, lbl, pm in labels:
        if d >= 256 or lbl in custom_offsets:
            dx, dy = custom_offsets.get(lbl, (5, 3))
            ax2.annotate(lbl, (d, yv), xytext=(dx, dy), textcoords="offset points", fontsize=7.2)

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_title(rf"Unique Algebraic Surpluses $P_\Delta$ ({len(unique_deltas)} unique): Degree vs. Height")
    ax2.set_xlabel(r"Algebraic degree $\deg P_\Delta$ (log scale)")
    ax2.set_ylabel(r"Height $\log_{10} \|P_\Delta\|_\infty$ (digits, log scale)")
    ax2.set_xlim(0.75, max(3600, max_x * 1.8))
    ax2.set_ylim(0.4, max(2200, max_y * 1.9))
    ax2.grid(True, which="both", alpha=0.22)
    ax2.legend(loc="upper left", fontsize=8.0, frameon=True, framealpha=0.9)
    cbar = fig.colorbar(sc, ax=ax2, pad=0.02)
    cbar.set_label(r"Primary dimension $m$")

    fig.tight_layout()
    pdf_p = out_dir / "rupert_poly_degree_map.pdf"
    png_p = out_dir / "rupert_poly_degree_map.png"
    fig.savefig(pdf_p, dpi=200, bbox_inches="tight")
    fig.savefig(png_p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {pdf_p} and {png_p} (m=1..{m_max}: {tot_known}/{total_pairs} proven, {len(unique_deltas)} unique P_Delta, cmap={cmap_name})", flush=True)


def build_cmap_comparison(local_dir: Path, out_dir: Path, m_max: int, n_max: int):
    poly_map, deg_hist, _, open_pairs, _ = load_degree_data(local_dir, m_max, n_max)
    max_deg = max(deg_hist.keys()) if deg_hist else 2
    candidates = [
        ("turbo", "turbo (full-spectrum perceptual rainbow)"),
        ("nipy_spectral_trim", "nipy_spectral_trim (violet -> blue -> cyan -> green -> yellow -> red -> magenta)"),
        ("Spectral_r", "Spectral_r (blue -> cyan -> pale yellow -> orange -> crimson)"),
        ("gnuplot2_trim", "gnuplot2_trim (indigo -> violet -> magenta -> orange -> bright yellow)"),
    ]
    pow2_ticks = [2**k for k in range(0, 16) if 2**k <= max_deg]
    fig, axes = plt.subplots(2, 2, figsize=(18.5, 16.5))
    for ax, (cname, title) in zip(axes.ravel(), candidates):
        im = draw_panel_a(ax, poly_map, open_pairs, 4, m_max, n_max, max_deg, cname, compact=True)
        ax.set_title(title, fontsize=10.5, fontweight="bold")
        ax.set_xlabel("Ambient dimension $n$", fontsize=8.5)
        cbar = fig.colorbar(im, ax=ax, orientation="horizontal", pad=0.055, fraction=0.036, aspect=42)
        cbar.ax.xaxis.set_major_locator(FixedLocator(pow2_ticks))
        cbar.ax.xaxis.set_major_formatter(FixedFormatter([str(t) for t in pow2_ticks]))
        cbar.ax.xaxis.set_minor_locator(FixedLocator([]))
        cbar.ax.tick_params(labelsize=7.2)

    fig.suptitle(rf"Log-Degree Colormap Comparison ($4 \leq m \leq {m_max},\; n \leq {n_max}$)", fontsize=14, fontweight="bold", y=0.995)
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.985])
    out_p = out_dir / "rupert_cmap_comparison.pdf"
    fig.savefig(out_p, dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_p}", flush=True)


def main():
    ap = argparse.ArgumentParser(description="Build Docs/rupert_poly_degree_map.{pdf,png}.")
    ap.add_argument("--local-dir", type=Path, default=Path("Local"))
    ap.add_argument("--out-dir", type=Path, default=Path("Docs"))
    ap.add_argument("--m-max", type=int, default=None)
    ap.add_argument("--n-max", type=int, default=50)
    ap.add_argument("--cmap", type=str, default="turbo")
    ap.add_argument("--compare-cmaps", action="store_true", help="Also emit Docs/rupert_cmap_comparison.pdf")
    args = ap.parse_args()
    m_max = args.m_max if args.m_max is not None else detect_max_m(args.local_dir, args.n_max)
    build_degree_map(args.local_dir, args.out_dir, m_max, args.n_max, args.cmap)
    if args.compare_cmaps:
        build_cmap_comparison(args.local_dir, args.out_dir, m_max, args.n_max)


if __name__ == "__main__":
    main()
