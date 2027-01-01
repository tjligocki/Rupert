#!/usr/bin/env python3
"""Generate a publication-ready 5-panel Experimental Summary figure and console audit
for the Generalized Prince Rupert Problem directly from Exploration/Local/ and Global/.

Strictly read-only on Local/, Global/, and data_manifest.json.
Portable across macOS (Apple Silicon) and Linux hosts (spencer, ravioli, etc.).

Panels produced (with exact square (m, n) cells and external non-overlapping legends):
  (A) Certification & Status Map across (m, n)
  (B) Structural Regime & Row-Weight Phase Map across (m, n)
  (C) Minimal Polynomial Degree Map across (m, n)
      - Distinct qualitative colors allocated ONLY to low degrees (< cutoff) that exist
      - Logarithmic decade blocks (10-99, 100-999, 1k-9.9k, ...) each given a distinct
        color family shaded smoothly on a log scale within the decade (or flat via --flat-decades)
  (D) Excess Topography log10(Delta) & Cross-Dimensional Scaling Tracks
  (E) Algebraic Complexity: Minimal Polynomial Degree vs. Coefficient Height
"""

import argparse
import gzip
import json
import math
import re
import sys
from collections import Counter, defaultdict
from decimal import Decimal, getcontext
from pathlib import Path

sys.set_int_max_str_digits(0)
getcontext().prec = 55

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgb
from matplotlib.legend_handler import HandlerBase
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np

plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42
plt.rcParams["axes.unicode_minus"] = False


# ---------------------------------------------------------------------------
# Color utilities & custom gradient legend swatch for logarithmic degree blocks
# ---------------------------------------------------------------------------

def blend_rgb(hex_a: str, hex_b: str, t: float) -> tuple[float, float, float]:
    """Linearly interpolate between two hex colors for t in [0, 1]."""
    t_clamped = max(0.0, min(1.0, float(t)))
    ca = to_rgb(hex_a)
    cb = to_rgb(hex_b)
    return tuple(ca[i] + (cb[i] - ca[i]) * t_clamped for i in range(3))


class GradientPatch:
    """Proxy artist representing a horizontal color-shade ramp in a legend."""
    def __init__(self, hex_light: str, hex_dark: str, edgecolor: str = "#333333", lw: float = 0.55):
        self.hex_light = hex_light
        self.hex_dark = hex_dark
        self.edgecolor = edgecolor
        self.lw = lw


class GradientPatchHandler(HandlerBase):
    """Draw a smooth horizontal gradient rectangle inside a legend handle box."""
    def __init__(self, n_steps: int = 16):
        super().__init__()
        self.n_steps = n_steps

    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        artists = []
        step_w = width / self.n_steps
        for i in range(self.n_steps):
            t = i / max(1, self.n_steps - 1)
            col = blend_rgb(orig_handle.hex_light, orig_handle.hex_dark, t)
            r = Rectangle(
                (xdescent + i * step_w, ydescent),
                step_w + 0.15,
                height,
                facecolor=col,
                edgecolor="none",
                transform=trans,
            )
            artists.append(r)
        border = Rectangle(
            (xdescent, ydescent),
            width,
            height,
            facecolor="none",
            edgecolor=orig_handle.edgecolor,
            linewidth=orig_handle.lw,
            transform=trans,
        )
        artists.append(border)
        return artists


# Distinct qualitative colors reserved for low degrees (< cutoff) actually present
LOW_DEG_PALETTE = [
    "#86efac",  # slot 0 (e.g. deg 1): fresh mint green
    "#38bdf8",  # slot 1 (e.g. deg 2): bright sky cyan
    "#2563eb",  # slot 2 (e.g. deg 4): cobalt blue
    "#a3e635",  # slot 3 (e.g. deg 6): crisp chartreuse-lime
    "#facc15",  # slot 4 (e.g. deg 8): golden yellow
    "#14b8a6",  # slot 5 (if another low deg exists): teal
    "#60a5fa",  # slot 6: periwinkle blue
    "#16a34a",  # slot 7: emerald
    "#fde047",  # slot 8: lemon
]

# Distinct hue families (light -> dark) for logarithmic decade blocks [10^k, 10^(k+1))
# Indexed by decade exponent k >= 1 (k=1 -> 10..99, k=2 -> 100..999, etc.)
DECADE_RAMPS = {
    1: ("#fed7aa", "#ea580c", "10 – 99"),           # Orange
    2: ("#fca5a5", "#b91c1c", "100 – 999"),         # Crimson Red
    3: ("#f5a3e0", "#a21caf", "1k – 9.9k"),         # Magenta / Fuchsia
    4: ("#c4b5fd", "#5b21b6", "10k – 99.9k"),       # Violet / Purple
    5: ("#93c5fd", "#1e3a8a", "100k – 999.9k"),     # Deep Navy (or Indigo)
    6: ("#71717a", "#09090b", "1M – 9.9M"),         # Charcoal / Obsidian
    7: ("#d6b38c", "#451a03", "10M+"),              # Deep Umber fallback
}
# Make k=5 deep indigo-slate so it stays unmistakable next to cobalt deg 4 & violet 10k-99k
DECADE_RAMPS[5] = ("#818cf8", "#1e1b4b", "100k – 999.9k")


def format_decade_label(k: int) -> str:
    if k in DECADE_RAMPS:
        return DECADE_RAMPS[k][2]
    lo = 10 ** k
    hi = 10 ** (k + 1) - 1
    return f"{lo:,} – {hi:,}"


def decade_ramp_colors(k: int) -> tuple[str, str]:
    if k in DECADE_RAMPS:
        return DECADE_RAMPS[k][0], DECADE_RAMPS[k][1]
    return ("#71717a", "#09090b")


# ---------------------------------------------------------------------------
# Exact analytic crystal formulas (Decimal, 55-digit precision; no mpmath)
# ---------------------------------------------------------------------------

def delta_hubstar(m: int) -> Decimal:
    dm = Decimal(m)
    return (dm - 1) / (dm + 2 + 2 * (Decimal(2) * dm).sqrt())


def delta_invhubstar(m: int) -> Decimal:
    dm = Decimal(m)
    disc = (4 * dm * dm - 10 * dm + 8).sqrt()
    a = (2 * dm - 1) / (disc + 2)
    return Decimal(2) * (Decimal(1) - a) ** 2


def delta_odd2m2(m: int) -> Decimal:
    s = Decimal(4 * m - 3).sqrt()
    ratio = (s + 2) / (s + 4)
    return Decimal(2) * ratio * ratio - 1


# ---------------------------------------------------------------------------
# Repo discovery & defensive metadata extraction
# ---------------------------------------------------------------------------

def resolve_repo(repo_arg: Path | None) -> Path:
    if repo_arg is not None:
        p = repo_arg.expanduser().resolve()
        if (p / "Local").is_dir():
            return p
        if (p / "Exploration" / "Local").is_dir():
            return (p / "Exploration").resolve()
        raise SystemExit(f"ERROR: No 'Local/' directory found under {p}")
    for cand in (
        Path.cwd(),
        Path.cwd() / "Exploration",
        Path.home() / "Rupert" / "Exploration",
    ):
        if (cand / "Local").is_dir():
            return cand.resolve()
    raise SystemExit(
        "ERROR: Could not auto-detect Rupert/Exploration (missing 'Local/').\n"
        "Pass --repo /path/to/Rupert/Exploration explicitly."
    )


def discover_global_pairs(global_dir: Path) -> set[tuple[int, int]]:
    pairs: set[tuple[int, int]] = set()
    if not global_dir.is_dir():
        return pairs
    pat = re.compile(r"(?:^|[^\d])(\d{3})_(\d{3})(?:[^\d]|$)")
    for p in global_dir.rglob("*"):
        hit = pat.search(p.name)
        if hit:
            pairs.add((int(hit.group(1)), int(hit.group(2))))
    return pairs


def load_manifest_index(repo: Path) -> dict[tuple[int, int], dict]:
    """Index data_manifest.json blobs by (m, n) for fast height/metadata fallback."""
    mp = repo / "data_manifest.json"
    idx: dict[tuple[int, int], dict] = {}
    if not mp.is_file():
        return idx
    try:
        data = json.loads(mp.read_text(encoding="utf-8"))
    except Exception:
        return idx

    blobs = data.get("blobs", data if isinstance(data, list) else [])
    if isinstance(blobs, dict):
        items = list(blobs.values())
    elif isinstance(blobs, list):
        items = blobs
    else:
        items = []

    pat = re.compile(r"(\d{3})_(\d{3})")
    for b in items:
        if not isinstance(b, dict):
            continue
        m = b.get("m")
        n = b.get("n")
        if m is None or n is None:
            for k in ("filename", "path", "relpath", "name", "id", "blob_id"):
                val = b.get(k)
                if isinstance(val, str):
                    mh = pat.search(val)
                    if mh:
                        m, n = int(mh.group(1)), int(mh.group(2))
                        break
        if m is not None and n is not None:
            key = (int(m), int(n))
            fname = str(b.get("filename") or b.get("path") or b.get("name") or "")
            if key not in idx or "poly_M" not in fname:
                idx[key] = b
    return idx


def extract_lambda_decimal(cert: dict) -> Decimal | None:
    pv = cert.get("primal_verification")
    if isinstance(pv, dict):
        for k in ("lambda_exact_str", "lambda_str", "lambda_exact"):
            if k in pv and pv[k] is not None:
                try:
                    return Decimal(str(pv[k]))
                except Exception:
                    pass
    for k in ("lambda_exact_str", "lambda_exact", "lambda"):
        if k in cert and cert[k] is not None:
            try:
                return Decimal(str(cert[k]))
            except Exception:
                pass
    return None


def extract_max_nnz(cert: dict, ideal_path: Path) -> int | None:
    if ideal_path.is_file():
        try:
            ideal = json.loads(ideal_path.read_text(encoding="utf-8"))
            S = ideal.get("sign_matrix")
            if isinstance(S, list) and S:
                return max(sum(1 for v in row if v != 0) for row in S)
        except Exception:
            pass
    pv = cert.get("primal_verification")
    if isinstance(pv, dict) and isinstance(pv.get("U_exact_str"), list):
        zcut = Decimal("1e-45")
        mx = 0
        for row in pv["U_exact_str"]:
            cnt = 0
            for x in row:
                if x != "0" and abs(Decimal(str(x))) > zcut:
                    cnt += 1
            if cnt > mx:
                mx = cnt
        return mx if mx > 0 else None
    return None


def max_digits_from_coeffs(coeffs) -> int | None:
    if not isinstance(coeffs, list) or not coeffs:
        return None
    mx = 0
    for c in coeffs:
        s = str(c).strip()
        if s.startswith(("+", "-")):
            s = s[1:]
        s = s.lstrip("0")
        if len(s) > mx:
            mx = len(s)
    return mx if mx > 0 else 1


def extract_poly_height(
    cert: dict,
    manifest_rec: dict | None,
    data_dir: Path | None,
    scan_blobs: bool,
    m: int,
    n: int,
) -> int | None:
    pl = cert.get("poly_lambda")
    if not isinstance(pl, dict):
        return None

    for k in (
        "max_coeff_digits", "height_digits", "h_lambda", "h_D",
        "coeff_max_digits", "max_digits", "digits_max",
    ):
        v = pl.get(k)
        if isinstance(v, (int, float)) and v > 0:
            return int(v)

    if isinstance(pl.get("coeffs_asc"), list) and pl["coeffs_asc"]:
        return max_digits_from_coeffs(pl["coeffs_asc"])
    if isinstance(pl.get("coeffs_desc"), list) and pl["coeffs_desc"]:
        return max_digits_from_coeffs(pl["coeffs_desc"])

    if isinstance(manifest_rec, dict):
        for k in ("max_coeff_digits", "height_digits", "h_lambda", "h_D"):
            v = manifest_rec.get(k)
            if isinstance(v, (int, float)) and v > 0:
                return int(v)

    if scan_blobs and data_dir is not None and data_dir.is_dir():
        tag = f"{m:03d}_{n:03d}"
        for name in (f"poly_lambda_{tag}.json.gz", f"poly_Delta_{tag}.json.gz"):
            bp = data_dir / name
            if bp.is_file():
                try:
                    with gzip.open(bp, "rt", encoding="utf-8") as fh:
                        bdat = json.load(fh)
                    for k in ("h_D", "h_lambda", "max_coeff_digits"):
                        if isinstance(bdat.get(k), (int, float)) and bdat[k] > 0:
                            return int(bdat[k])
                    if isinstance(bdat.get("coeffs_asc"), list):
                        return max_digits_from_coeffs(bdat["coeffs_asc"])
                except Exception:
                    pass
    return None


# ---------------------------------------------------------------------------
# Dataset Loader & Classifier
# ---------------------------------------------------------------------------

def load_dataset(
    repo: Path,
    m_max: int,
    n_max: int,
    data_dir: Path | None,
    scan_blobs: bool,
):
    local_dir = repo / "Local"
    global_dir = repo / "Global"
    global_pairs = discover_global_pairs(global_dir)
    manifest_idx = load_manifest_index(repo)

    records: dict[tuple[int, int], dict] = {}
    for m in range(1, m_max + 1):
        for n in range(m, n_max + 1):
            tag = f"{m:03d}_{n:03d}"
            d_dir = local_dir / f"rupert_{tag}"
            cert_p = d_dir / f"cert_{tag}.json"
            ideal_p = d_dir / f"ideal_{tag}.json"
            q, r = divmod(n, m)

            if not cert_p.is_file():
                records[(m, n)] = {
                    "m": m, "n": n, "q": q, "r": r,
                    "present": False, "status_code": 5, "raw_status": "MISSING",
                    "in_global": (m, n) in global_pairs,
                    "lam": None, "delta": None, "max_nnz": None,
                    "deg_lam": None, "deg_M": None, "height": None,
                    "split_state": None, "regime": "Missing",
                }
                continue

            cert = json.loads(cert_p.read_text(encoding="utf-8"))
            st = str(cert.get("status", "UNKNOWN"))
            pl = cert.get("poly_lambda")
            pm = cert.get("poly_M")
            deg_lam = int(pl["degree"]) if isinstance(pl, dict) and pl.get("degree") else None
            deg_M = int(pm["degree"]) if isinstance(pm, dict) and pm.get("degree") else None
            loc_ok = bool(cert.get("local_optimality_certified", False))
            in_global = (m, n) in global_pairs

            if st == "EXACT_GLOBAL_PROVEN" or in_global:
                status_code = 1
            elif deg_lam is not None and (loc_ok or st == "EXACT_LOCAL_CERTIFIED"):
                status_code = 2
            elif loc_ok or st == "NUMERICAL_ONLY":
                status_code = 3
            else:
                status_code = 4

            lam = extract_lambda_decimal(cert)
            delta = None
            if lam is not None:
                delta = Decimal(0) if r == 0 else (lam - Decimal(q))

            max_nnz = extract_max_nnz(cert, ideal_p)
            height = (
                extract_poly_height(cert, manifest_idx.get((m, n)), data_dir, scan_blobs, m, n)
                if deg_lam is not None
                else None
            )

            split_state = None
            if deg_lam is not None and deg_M is not None:
                if deg_M == deg_lam:
                    split_state = "split"
                elif deg_M == 2 * deg_lam:
                    split_state = "non_split"
                else:
                    split_state = "other"

            records[(m, n)] = {
                "m": m, "n": n, "q": q, "r": r,
                "present": True, "status_code": status_code, "raw_status": st,
                "in_global": in_global,
                "lam": lam, "delta": delta, "max_nnz": max_nnz,
                "deg_lam": deg_lam, "deg_M": deg_M, "height": height,
                "split_state": split_state, "regime": None,
            }

    # Extend globally proven (1, k) solutions to all multiples (m, m*k) [Trace Identity]
    extended_multiples = 0
    for k in range(1, n_max + 1):
        if (1, k) in records and records[(1, k)]["status_code"] == 1:
            for m in range(2, m_max + 1):
                n_mult = m * k
                if n_mult > n_max:
                    break
                rec = records[(m, n_mult)]
                if rec["status_code"] != 1:
                    rec["status_code"] = 1
                    if rec["deg_lam"] is None:
                        rec["deg_lam"] = 1
                    if rec["lam"] is None:
                        rec["lam"] = Decimal(k)
                        rec["delta"] = Decimal(0)
                    extended_multiples += 1

    # Second pass: structural family classification
    tol = Decimal("1e-25")
    for (m, n), rec in records.items():
        if not rec["present"] and rec["r"] != 0:
            rec["regime"] = "Missing"
            continue
        if rec["r"] == 0 and rec["status_code"] == 1:
            rec["regime"] = "Pure (m | n)"
            continue
        if not rec["present"] or rec["lam"] is None:
            rec["regime"] = "Missing"
            continue
        q, r = rec["q"], rec["r"]
        lam = rec["lam"]
        delta = rec["delta"]
        g = math.gcd(m, n)

        if r == 0:
            regime = "Pure (m | n)"
        elif (
            g > 1
            and (m // g, n // g) in records
            and records[(m // g, n // g)]["lam"] is not None
            and abs(lam - records[(m // g, n // g)]["lam"]) < tol
        ):
            regime = "DirectSum (composite)"
        elif m >= 2 and r == m - 1 and abs(delta - delta_hubstar(m)) < tol:
            regime = "HubStar (r = m-1)"
        elif m >= 2 and r == 1 and q >= 2 * m - 3 and abs(delta - delta_invhubstar(m)) < tol:
            regime = "InvHubStar (r = 1)"
        elif m >= 5 and (m % 2 == 1) and r == m - 2 and abs(delta - delta_odd2m2(m)) < tol:
            regime = "Odd2m2 (r = m-2)"
        elif rec["max_nnz"] is not None and rec["max_nnz"] <= 2:
            regime = "Bridge Crystal (nnz <= 2)"
        else:
            regime = "Frustrated Core (nnz >= 3)"
        rec["regime"] = regime

    return records, global_pairs, manifest_idx, extended_multiples


# ---------------------------------------------------------------------------
# Console Summary Printer
# ---------------------------------------------------------------------------

def print_console_summary(
    records: dict,
    m_max: int,
    n_max: int,
    global_pairs: set,
    manifest_idx: dict,
    extended_multiples: int,
    low_deg_cutoff: int,
):
    present = [r for r in records.values() if r["present"]]
    total_valid = len(records)
    st_cnt = Counter(r["status_code"] for r in records.values())
    reg_cnt = Counter(r["regime"] for r in records.values() if r["regime"] != "Missing")
    exact_recs = [r for r in records.values() if r["deg_lam"] is not None]
    open_recs = [r for r in present if r["status_code"] == 3]

    print("=" * 78)
    print(f"GENERALIZED PRINCE RUPERT — EXPERIMENTAL SUMMARY (1 <= m <= {m_max}, m <= n <= {n_max})")
    print("=" * 78)
    print(f"Total valid (m, n) cells : {total_valid:,}  (present: {len(present):,}, missing: {st_cnt[5]:,})")
    print(f"Global/ entries          : {len(global_pairs):,}  |  Extended (1,k) multiples: {extended_multiples:,}  |  Manifest blobs: {len(manifest_idx):,}")
    n_exact = st_cnt[1] + st_cnt[2]
    print(f"  [1] Globally proven (exact)          : {st_cnt[1]:4d} ({100.0 * st_cnt[1] / total_valid:5.2f}%)")
    print(f"  [2] Locally certified (exact minpoly): {st_cnt[2]:4d} ({100.0 * st_cnt[2] / total_valid:5.2f}%)")
    print(f"  --> Total Exact Minimal Polynomials  : {n_exact:4d} ({100.0 * n_exact / total_valid:5.2f}%)")
    print(f"  [3] Locally certified (numerical)    : {st_cnt[3]:4d} ({100.0 * st_cnt[3] / total_valid:5.2f}%)")
    if st_cnt[4]:
        print(f"  [4] Numerical / uncertified          : {st_cnt[4]:4d} ({100.0 * st_cnt[4] / total_valid:5.2f}%)")

    # Degree tier breakdown matching Panel C
    low_cnt = Counter()
    dec_cnt = Counter()
    for r in exact_recs:
        d = r["deg_lam"]
        if d < low_deg_cutoff:
            low_cnt[d] += 1
        else:
            k = int(math.floor(math.log10(d)))
            dec_cnt[k] += 1

    print(f"\n--- Minimal Polynomial Degree Tiers (Panel C; low < {low_deg_cutoff}, log decades >= {low_deg_cutoff}) ---")
    print("  Distinct low degrees present (only existing degrees allocated colors):")
    for d in sorted(low_cnt):
        print(f"    deg = {d:<3d}            : {low_cnt[d]:4d} pairs")
    print("  Logarithmic decade blocks present:")
    for k in sorted(dec_cnt):
        print(f"    deg in {format_decade_label(k):14s}: {dec_cnt[k]:4d} pairs")

    print("\n--- Structural Regime Breakdown ---")
    for name, cnt in reg_cnt.most_common():
        open_in_reg = sum(1 for r in open_recs if r["regime"] == name)
        print(f"  {name:28s}: {cnt:4d} ({100.0 * cnt / max(1, total_valid):5.1f}%) | open={open_in_reg:3d}")

    print("\n--- Per-Dimension Exact Closure & Peak Degree ---")
    for m in range(1, m_max + 1):
        row_recs = [records[(m, n)] for n in range(m, n_max + 1)]
        ex_m = [r for r in row_recs if r["status_code"] in (1, 2)]
        gl_m = [r for r in row_recs if r["status_code"] == 1]
        op_m = [r for r in row_recs if r["status_code"] == 3]
        pk = max((r for r in ex_m if r["deg_lam"] is not None), key=lambda r: r["deg_lam"], default=None)
        pk_s = f"deg {pk['deg_lam']:,} at ({pk['m']},{pk['n']})" if pk else "-"
        pct = 100.0 * len(ex_m) / len(row_recs)
        print(f"  m={m:2d}: {len(ex_m):3d}/{len(row_recs):3d} ({pct:5.1f}%) | glob={len(gl_m):2d} open={len(op_m):2d} | peak={pk_s}")

    split_cnt = Counter(r["split_state"] for r in exact_recs if r["deg_lam"] and r["deg_lam"] >= 2)
    with_h = [r for r in exact_recs if r["deg_lam"] and r["deg_lam"] >= 2 and r["height"] is not None]
    print(f"\n--- Algebraic Complexity (deg >= 2: {sum(split_cnt.values()):,} pairs, height available: {len(with_h):,}) ---")
    print(f"  Non-split (deg P_M = 2 deg P_lam): {split_cnt['non_split']:,}")
    print(f"  Split     (deg P_M =   deg P_lam): {split_cnt['split']:,}")

    top_deg = sorted(exact_recs, key=lambda r: (r["deg_lam"] or 0, r["height"] or 0), reverse=True)[:10]
    print("  Top 10 Highest-Degree Certified Polynomials:")
    for r in top_deg:
        h_s = f"{r['height']:,}d" if r["height"] is not None else "ext"
        sp_s = r["split_state"] or "?"
        print(f"    ({r['m']:2d},{r['n']:3d}) q={r['q']:2d} r={r['r']:2d} | deg={r['deg_lam']:9,d} | h={h_s:>9s} | {sp_s:9s} | {r['regime']}")

    if open_recs:
        clusters = defaultdict(list)
        for r in open_recs:
            dkey = f"{r['delta']:.12f}" if r["delta"] is not None else "None"
            clusters[(r["m"], r["r"], dkey)].append(r["n"])
        multi = sorted(
            ((len(ns), m, r, sorted(ns)) for (m, r, _), ns in clusters.items() if len(ns) >= 2),
            key=lambda x: (-x[0], x[1], x[3][0]),
        )
        print(f"\n--- Remaining Open Frontier: {len(open_recs)} pairs in {len(clusters)} shift-twin clusters ---")
        print(f"  Multi-pair shift-twin clusters (mult >= 2): {len(multi)} clusters covering {sum(x[0] for x in multi)} pairs")
        for mult, m, r, ns in multi[:8]:
            print(f"    m={m:2d}, r={r:2d} (x{mult}): n in {ns}")


# ---------------------------------------------------------------------------
# Shared Square-Grid Formatting Helper for Panels (A), (B), (C)
# ---------------------------------------------------------------------------

def style_mn_grid_axis(ax, m_max: int, n_max: int, show_xlabel: bool):
    """Apply square-cell geometry, crisp cell borders, and quotient/crystallization guides."""
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(0.5, n_max + 0.5)
    ax.set_ylim(0.5, m_max + 0.5)

    # Crisp thin white cell boundaries so every (m, n) cell reads as an exact square
    ax.set_xticks([1] + list(range(5, n_max + 1, 5)))
    ax.set_yticks([1] + list(range(5, m_max + 1, 5)))
    ax.set_xticks(np.arange(0.5, n_max + 1, 1), minor=True)
    ax.set_yticks(np.arange(0.5, m_max + 1, 1), minor=True)
    ax.grid(which="minor", color="#ffffff", linestyle="-", linewidth=0.35, alpha=0.82)
    ax.tick_params(which="minor", length=0)
    ax.tick_params(which="major", labelsize=8.5)

    # Quotient rays n = q*m (q = 1..4) and r=1 crystallization curve n = m*(2m - 3) + 1
    ms_line = np.linspace(0.5, m_max + 0.5, 250)
    for q_ray in (1, 2, 3, 4):
        xs_r = q_ray * ms_line
        mask = xs_r <= n_max + 0.5
        lw = 0.85 if q_ray == 1 else 0.65
        ax.plot(xs_r[mask], ms_line[mask], color="#1f2937", lw=lw, ls="--", alpha=0.52, zorder=4)

    ms_cryst = np.linspace(2.0, m_max, 250)
    ns_cryst = ms_cryst * (2.0 * ms_cryst - 3.0) + 1.0
    mc_mask = ns_cryst <= n_max + 0.5
    if np.any(mc_mask):
        ax.plot(ns_cryst[mc_mask], ms_cryst[mc_mask], color="#0f172a", lw=1.25, ls=":", alpha=0.88, zorder=5)

    ax.set_ylabel("Inner cube $m$", fontsize=10.0, fontweight="bold")
    if show_xlabel:
        ax.set_xlabel("Outer cube dimension $n$", fontsize=10.0, fontweight="bold")


# ---------------------------------------------------------------------------
# 5-Panel Synthesis Figure
# ---------------------------------------------------------------------------

def build_figure(
    records: dict,
    m_max: int,
    n_max: int,
    low_deg_cutoff: int,
    flat_decades: bool,
    out_dir: Path,
    out_name: str,
    formats: list[str],
    dpi: int,
):
    # Compute exact dynamic height so every (m, n) map cell is an exact square with zero cramping
    map_w_in = 13.5
    leg_w_in = 4.1
    fig_w_in = map_w_in + leg_w_in + 1.1  # ~18.7 in total
    map_h_in = max(2.6, map_w_in * (m_max / n_max))
    bot_h_in = 5.0
    row_pad_in = 0.55
    fig_h_in = 3.0 * (map_h_in + row_pad_in) + bot_h_in + 1.15

    fig = plt.figure(figsize=(fig_w_in, fig_h_in), constrained_layout=False)
    # Outer vertical split: top 3 square-cell maps + bottom 2 analytical charts
    outer = fig.add_gridspec(
        nrows=2, ncols=1,
        height_ratios=[3.0 * (map_h_in + row_pad_in), bot_h_in],
        hspace=0.14,
        left=0.048, right=0.985, top=0.935, bottom=0.045,
    )

    top_gs = outer[0].subgridspec(
        nrows=3, ncols=2,
        width_ratios=[map_w_in, leg_w_in],
        wspace=0.025,
        hspace=0.28,
    )
    bot_gs = outer[1].subgridspec(
        nrows=1, ncols=2,
        width_ratios=[1.0, 1.0],
        wspace=0.16,
    )

    axA = fig.add_subplot(top_gs[0, 0])
    axA_leg = fig.add_subplot(top_gs[0, 1])
    axB = fig.add_subplot(top_gs[1, 0])
    axB_leg = fig.add_subplot(top_gs[1, 1])
    axC = fig.add_subplot(top_gs[2, 0])
    axC_leg = fig.add_subplot(top_gs[2, 1])
    for axl in (axA_leg, axB_leg, axC_leg):
        axl.axis("off")

    axD = fig.add_subplot(bot_gs[0, 0])
    axE = fig.add_subplot(bot_gs[0, 1])

    st_cnt = Counter(r["status_code"] for r in records.values())
    total_valid = len(records)
    n_exact = st_cnt[1] + st_cnt[2]

    # ------------------------------------------------------------------
    # PANEL A: Certification & Status Map (exact square cells, external key)
    # ------------------------------------------------------------------
    st_colors = [
        "#f7f7f7",  # 0: n < m (N/A)
        "#1b7837",  # 1: Globally proven (exact)
        "#86efac",  # 2: Locally certified (exact minpoly)
        "#e69f00",  # 3: Locally certified (numerical only)
        "#762a83",  # 4: Numerical / uncertified
        "#e06666",  # 5: Unknown / missing
    ]
    st_labels = {
        1: "Globally proven (exact)",
        2: "Local exact minpoly",
        3: "Local numerical (open)",
        4: "Uncertified",
        5: "Unknown / missing",
    }
    grid_st = np.zeros((m_max, n_max), dtype=int)
    for (m, n), rec in records.items():
        grid_st[m - 1, n - 1] = rec["status_code"]

    cmap_st = ListedColormap(st_colors)
    norm_st = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5], cmap_st.N)
    axA.imshow(
        grid_st, origin="lower", cmap=cmap_st, norm=norm_st,
        extent=[0.5, n_max + 0.5, 0.5, m_max + 0.5], interpolation="nearest",
    )
    style_mn_grid_axis(axA, m_max, n_max, show_xlabel=False)
    axA.set_title(
        f"(A) Certification Status Map — Exact: {n_exact:,}/{total_valid:,} ({100.0*n_exact/total_valid:.2f}%)",
        fontsize=11.5, fontweight="bold", loc="left", pad=6,
    )
    legA = [
        Patch(facecolor=st_colors[k], edgecolor="#333333", lw=0.55, label=f"{st_labels[k]} ({st_cnt[k]:,})")
        for k in (1, 2, 3, 4, 5)
        if st_cnt[k] > 0 or k in (1, 2, 3)
    ]
    legA.append(Patch(facecolor=st_colors[0], edgecolor="#cccccc", lw=0.55, label="N/A ($n < m$)"))
    legA.append(Line2D([0], [0], color="#1f2937", lw=0.85, ls="--", label=r"Quotient rays $n = qm$ ($q=1..4$)"))
    legA.append(Line2D([0], [0], color="#0f172a", lw=1.25, ls=":", label=r"$r=1$ cryst. $q = 2m - 3$"))
    axA_leg.legend(
        handles=legA, loc="center left", bbox_to_anchor=(0.0, 0.5),
        fontsize=8.8, frameon=True, framealpha=0.96, edgecolor="#cbd5e1",
        title="Status Key", title_fontsize=9.2,
    )

    # ------------------------------------------------------------------
    # PANEL B: Structural Regime & Row-Weight Phase Map (exact squares, external key)
    # ------------------------------------------------------------------
    regimes = [
        ("Pure (m | n)",               "#d4d4d8"),
        ("DirectSum (composite)",      "#67e8f9"),
        ("HubStar (r = m-1)",          "#2563eb"),
        ("InvHubStar (r = 1)",         "#16a34a"),
        ("Odd2m2 (r = m-2)",           "#f97316"),
        ("Bridge Crystal (nnz <= 2)",  "#7c3aed"),
        ("Frustrated Core (nnz >= 3)", "#dc2626"),
        ("Missing",                    "#e06666"),
    ]
    reg_to_idx = {name: i + 1 for i, (name, _) in enumerate(regimes)}
    reg_colors = ["#f7f7f7"] + [c for _, c in regimes]
    reg_cnt = Counter(r["regime"] for r in records.values())

    grid_reg = np.zeros((m_max, n_max), dtype=int)
    for (m, n), rec in records.items():
        if rec["regime"] in reg_to_idx:
            grid_reg[m - 1, n - 1] = reg_to_idx[rec["regime"]]

    cmap_reg = ListedColormap(reg_colors)
    norm_reg = BoundaryNorm(np.arange(-0.5, len(reg_colors) + 0.5, 1.0), cmap_reg.N)
    axB.imshow(
        grid_reg, origin="lower", cmap=cmap_reg, norm=norm_reg,
        extent=[0.5, n_max + 0.5, 0.5, m_max + 0.5], interpolation="nearest",
    )
    style_mn_grid_axis(axB, m_max, n_max, show_xlabel=False)
    axB.set_title(
        "(B) Structural Phase & Row-Weight Regimes (Aligned Column-for-Column with Panels A & C)",
        fontsize=11.5, fontweight="bold", loc="left", pad=6,
    )
    legB = [
        Patch(facecolor=col, edgecolor="#333333", lw=0.55, label=f"{name} ({reg_cnt[name]:,})")
        for name, col in regimes
        if reg_cnt[name] > 0
    ]
    legB.append(Patch(facecolor="#f7f7f7", edgecolor="#cccccc", lw=0.55, label="N/A ($n < m$)"))
    axB_leg.legend(
        handles=legB, loc="center left", bbox_to_anchor=(0.0, 0.5),
        fontsize=8.6, frameon=True, framealpha=0.96, edgecolor="#cbd5e1",
        title="Structural Phase Key", title_fontsize=9.2,
    )

    # ------------------------------------------------------------------
    # PANEL C: Minimal Polynomial Degree Map (exact squares, hybrid discrete + log-decade)
    # ------------------------------------------------------------------
    # Discover ONLY the low degrees (< low_deg_cutoff) and decade blocks (>= low_deg_cutoff) that exist
    low_deg_counts = Counter()
    dec_counts = Counter()
    n_open_deg = 0
    n_miss_deg = 0

    for rec in records.values():
        d = rec["deg_lam"]
        if d is not None and d >= 1:
            if d < low_deg_cutoff:
                low_deg_counts[d] += 1
            else:
                k = int(math.floor(math.log10(d)))
                dec_counts[k] += 1
        elif rec["present"]:
            n_open_deg += 1
        else:
            n_miss_deg += 1

    present_low_degs = sorted(low_deg_counts.keys())
    present_decades = sorted(dec_counts.keys())

    # Allocate distinct colors ONLY to present low degrees
    low_deg_color: dict[int, tuple[float, float, float]] = {}
    for idx_d, d in enumerate(present_low_degs):
        hex_c = LOW_DEG_PALETTE[idx_d % len(LOW_DEG_PALETTE)]
        low_deg_color[d] = to_rgb(hex_c)

    # Build RGB image directly so each decade can smoothly shade log-linearly within [10^k, 10^(k+1))
    na_rgb = to_rgb("#f7f7f7")
    open_rgb = to_rgb("#d6d3d1")
    miss_rgb = to_rgb("#9ca3af")
    grid_rgb = np.empty((m_max, n_max, 3), dtype=float)
    grid_rgb[:, :, :] = na_rgb

    for (m, n), rec in records.items():
        d = rec["deg_lam"]
        if d is not None and d >= 1:
            if d < low_deg_cutoff:
                rgb = low_deg_color[d]
            else:
                k = int(math.floor(math.log10(d)))
                c_lo, c_hi = decade_ramp_colors(k)
                if flat_decades:
                    rgb = blend_rgb(c_lo, c_hi, 0.58)
                else:
                    # Smooth log position within [10^k, 10^(k+1)): t in [0, 1)
                    frac = math.log10(d) - k
                    # Avoid ultra-pale near-white at t=0 by mapping [0, 1] -> [0.12, 0.96]
                    rgb = blend_rgb(c_lo, c_hi, 0.12 + 0.84 * frac)
        elif rec["present"]:
            rgb = open_rgb
        else:
            rgb = miss_rgb
        grid_rgb[m - 1, n - 1, :] = rgb

    axC.imshow(
        grid_rgb, origin="lower",
        extent=[0.5, n_max + 0.5, 0.5, m_max + 0.5], interpolation="nearest",
    )
    style_mn_grid_axis(axC, m_max, n_max, show_xlabel=True)
    shade_note = "flat decade colors" if flat_decades else "log-shaded within each decade"
    axC.set_title(
        rf"(C) Minimal Polynomial Degree $\deg P_\lambda$ — Distinct Low Degrees ($< {low_deg_cutoff}$) & Log-Decade Blocks ({shade_note})",
        fontsize=11.5, fontweight="bold", loc="left", pad=6,
    )

    legC_handles = []
    legC_labels = []
    for d in present_low_degs:
        legC_handles.append(Patch(facecolor=low_deg_color[d], edgecolor="#333333", lw=0.55))
        legC_labels.append(f"deg {d} ({low_deg_counts[d]:,})")

    for k in present_decades:
        c_lo, c_hi = decade_ramp_colors(k)
        if flat_decades:
            legC_handles.append(Patch(facecolor=blend_rgb(c_lo, c_hi, 0.58), edgecolor="#333333", lw=0.55))
        else:
            legC_handles.append(GradientPatch(c_lo, c_hi, edgecolor="#333333", lw=0.55))
        legC_labels.append(f"deg {format_decade_label(k)} ({dec_counts[k]:,})")

    if n_open_deg > 0:
        legC_handles.append(Patch(facecolor=open_rgb, edgecolor="#555555", lw=0.55))
        legC_labels.append(f"Open / no poly ({n_open_deg:,})")
    if n_miss_deg > 0:
        legC_handles.append(Patch(facecolor=miss_rgb, edgecolor="#555555", lw=0.55))
        legC_labels.append(f"Missing ({n_miss_deg:,})")

    n_legC = len(legC_handles)
    ncol_C = 2 if n_legC > 9 else 1
    fs_C = 8.0 if ncol_C == 2 else 8.6
    axC_leg.legend(
        handles=legC_handles,
        labels=legC_labels,
        handler_map={GradientPatch: GradientPatchHandler()},
        loc="center left",
        bbox_to_anchor=(0.0, 0.5),
        ncol=ncol_C,
        columnspacing=0.9,
        handletextpad=0.55,
        fontsize=fs_C,
        frameon=True,
        framealpha=0.96,
        edgecolor="#cbd5e1",
        title=r"Degree Key ($\deg P_\lambda$)",
        title_fontsize=9.2,
    )

    # ------------------------------------------------------------------
    # PANEL D: Excess Topography log10(Delta) & Cross-Dimensional Tracks
    # ------------------------------------------------------------------
    bg_m, bg_y = [], []
    codim1_pts, q2r1_pts, hub_pts, invhub_pts = [], [], [], []
    for (m, n), rec in sorted(records.items()):
        if not rec["present"] or rec["r"] == 0 or rec["delta"] is None or rec["delta"] <= 0:
            continue
        ld = float(rec["delta"].log10())
        bg_m.append(m)
        bg_y.append(ld)
        if n == m + 1 and m >= 2:
            codim1_pts.append((m, ld))
        if n == 2 * m + 1 and m >= 2:
            q2r1_pts.append((m, ld))
        if rec["r"] == m - 1 and rec["q"] == 1 and m >= 2:
            hub_pts.append((m, ld))
        if rec["r"] == 1 and rec["q"] == 2 * m - 3 and m >= 2:
            invhub_pts.append((m, ld))

    if bg_m:
        rng = np.random.default_rng(42)
        jitter = rng.uniform(-0.18, 0.18, size=len(bg_m))
        axD.scatter(
            np.array(bg_m) + jitter, bg_y,
            s=9, color="#94a3b8", alpha=0.36, edgecolors="none", zorder=1,
            label=f"All non-divisible pairs ({len(bg_m):,})",
        )
    if hub_pts:
        axD.plot(
            [p[0] for p in hub_pts], [p[1] for p in hub_pts],
            color="#2563eb", lw=2.0, marker="s", ms=4.2, zorder=4,
            label=r"HubStar $(m, 2m-1)$ [$r=m-1$]",
        )
    if invhub_pts:
        axD.plot(
            [p[0] for p in invhub_pts], [p[1] for p in invhub_pts],
            color="#16a34a", lw=2.0, marker="^", ms=4.8, zorder=4,
            label=r"InvHubStar onset $(m, m(2m-3)+1)$",
        )
    if q2r1_pts:
        axD.plot(
            [p[0] for p in q2r1_pts], [p[1] for p in q2r1_pts],
            color="#f97316", lw=2.0, marker="D", ms=4.2, zorder=4,
            label=r"BinaryDeficitTree $(m, 2m+1)$ [$q=2, r=1$]",
        )
    if codim1_pts:
        cm = np.array([p[0] for p in codim1_pts], dtype=float)
        cy = np.array([p[1] for p in codim1_pts], dtype=float)
        axD.plot(
            cm, cy, color="#dc2626", lw=2.2, marker="o", ms=4.5, zorder=5,
            label=r"Codim-1 Staircase $(m, m+1)$",
        )
        m_ref = np.linspace(2.0, max(cm), 100)
        y_ref = math.log10(11.042549) - m_ref * math.log10(9.0)
        axD.plot(
            m_ref, y_ref, color="#7f1d1d", lw=1.2, ls="--", alpha=0.75, zorder=3,
            label=r"Asymptotic $11.0425 \times 9^{-m}$",
        )

    axD.set_xlim(0.5, m_max + 0.8)
    axD.set_xticks([1] + list(range(5, m_max + 1, 5)))
    axD.set_xlabel("Inner cube dimension $m$", fontsize=10.5, fontweight="bold")
    axD.set_ylabel(r"$\log_{10}\Delta(m, n)$, where $\Delta = \lambda^* - \lfloor n/m \rfloor$", fontsize=10.5, fontweight="bold")
    axD.set_title(
        r"(D) Excess Topography $\log_{10}\Delta(m, n)$ & Asymptotic Decay Laws",
        fontsize=11.5, fontweight="bold", loc="left", pad=6,
    )
    axD.grid(True, alpha=0.28, ls="-")
    axD.legend(loc="lower left", fontsize=8.3, frameon=True, framealpha=0.94)

    # ------------------------------------------------------------------
    # PANEL E: Algebraic Complexity — Degree vs. Digit Height (Log-Log)
    # ------------------------------------------------------------------
    pts_ns_d, pts_ns_h = [], []
    pts_sp_d, pts_sp_h = [], []
    pts_un_d, pts_un_h = [], []
    pts_c1_d, pts_c1_h = [], []
    plotted_recs = []
    missing_h_cnt = 0

    for (m, n), rec in records.items():
        d = rec["deg_lam"]
        if not rec["present"] or d is None or d < 2:
            continue
        h = rec["height"]
        if h is None:
            missing_h_cnt += 1
            continue
        plotted_recs.append(rec)
        if n == m + 1 and m >= 3:
            pts_c1_d.append(d)
            pts_c1_h.append(h)
        if rec["split_state"] == "split":
            pts_sp_d.append(d)
            pts_sp_h.append(h)
        elif rec["split_state"] == "non_split":
            pts_ns_d.append(d)
            pts_ns_h.append(h)
        else:
            pts_un_d.append(d)
            pts_un_h.append(h)

    if pts_ns_d:
        axE.scatter(
            pts_ns_d, pts_ns_h, s=24, color="#2563eb", alpha=0.68, edgecolors="white", lw=0.3, zorder=3,
            label=f"Non-split ($\\deg P_M = 2\\deg P_\\lambda$, n={len(pts_ns_d):,})",
        )
    if pts_sp_d:
        axE.scatter(
            pts_sp_d, pts_sp_h, s=50, marker="*", color="#16a34a", alpha=0.94, edgecolors="#14532d", lw=0.35, zorder=5,
            label=f"Field-collapse / Split ($\\deg P_M = \\deg P_\\lambda$, n={len(pts_sp_d):,})",
        )
    if pts_un_d:
        axE.scatter(
            pts_un_d, pts_un_h, s=22, marker="^", color="#64748b", alpha=0.72, zorder=3,
            label=f"Other / poly_M N/A (n={len(pts_un_d):,})",
        )
    if pts_c1_d:
        axE.scatter(
            pts_c1_d, pts_c1_h, s=66, facecolors="none", edgecolors="#dc2626", lw=1.25, zorder=6,
            label=f"Codim-1 Staircase $(m, m+1)$ (n={len(pts_c1_d)})",
        )

    if plotted_recs:
        d_max_obs = max(r["deg_lam"] for r in plotted_recs)
        d_grid = np.logspace(math.log10(2), math.log10(max(16, d_max_obs * 1.8)), 100)
        axE.plot(d_grid, 0.476 * d_grid, color="#dc2626", lw=1.15, ls="--", alpha=0.78, label=r"Codim-1 law $h \approx 0.476\,d$")
        axE.plot(d_grid, 0.55 * d_grid, color="#475569", lw=1.05, ls=":", alpha=0.78, label=r"General trend $h \approx 0.55\,d$")

        landmarks = []
        by_deg = sorted(plotted_recs, key=lambda r: (r["deg_lam"], r["height"]), reverse=True)
        seen_ld = set()
        for r in by_deg:
            key = (r["m"], r["n"])
            if key in seen_ld:
                continue
            if all(abs(math.log10(r["deg_lam"]) - math.log10(x["deg_lam"])) > 0.34 for x in landmarks):
                landmarks.append(r)
                seen_ld.add(key)
            if len(landmarks) >= 5:
                break
        split_recs = sorted([r for r in plotted_recs if r["split_state"] == "split"], key=lambda r: r["deg_lam"], reverse=True)
        if split_recs and (split_recs[0]["m"], split_recs[0]["n"]) not in seen_ld:
            landmarks.append(split_recs[0])

        for idx_l, r in enumerate(landmarks):
            dx, dy = (-8, 8) if (idx_l % 2 == 0) else (7, -11)
            ha = "right" if dx < 0 else "left"
            tag_lbl = f"({r['m']},{r['n']})" + ("*" if r["split_state"] == "split" else "")
            axE.annotate(
                tag_lbl,
                xy=(r["deg_lam"], r["height"]),
                xytext=(dx, dy),
                textcoords="offset points",
                fontsize=8.0,
                fontweight="bold",
                color="#14532d" if r["split_state"] == "split" else "#0f172a",
                ha=ha,
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.6, alpha=0.7),
                zorder=7,
            )

    axE.set_xscale("log")
    axE.set_yscale("log")
    axE.set_xlabel(r"Minimal polynomial degree $\deg P_\lambda$", fontsize=10.5, fontweight="bold")
    axE.set_ylabel(r"Coefficient height $h$ (max decimal digits)", fontsize=10.5, fontweight="bold")
    h_note = f" | {missing_h_cnt} ext. blobs w/o inline height" if missing_h_cnt else ""
    axE.set_title(
        f"(E) Algebraic Complexity & Field-Split Dichotomy (n={len(plotted_recs):,}{h_note})",
        fontsize=11.5, fontweight="bold", loc="left", pad=6,
    )
    axE.grid(True, which="major", alpha=0.30)
    axE.grid(True, which="minor", alpha=0.10)
    axE.legend(loc="lower right", fontsize=8.1, frameon=True, framealpha=0.94)

    fig.suptitle(
        f"Generalized Prince Rupert Problem — Experimental Landscape Summary (1 ≤ m ≤ {m_max}, m ≤ n ≤ {n_max})\n"
        f"Exact: {n_exact:,}/{total_valid:,} ({100.0*n_exact/total_valid:.2f}%)  |  "
        f"Global Proofs: {st_cnt[1]:,}  |  Local Exact: {st_cnt[2]:,}  |  Open Frontier: {st_cnt[3]:,}",
        fontsize=14.0, fontweight="bold", y=0.982,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    saved = []
    for fmt in formats:
        ext = fmt.lstrip(".").lower()
        out_p = out_dir / f"{out_name}.{ext}"
        if ext in ("png", "jpg", "jpeg", "tif", "tiff"):
            fig.savefig(out_p, dpi=dpi)
        else:
            fig.savefig(out_p)
        saved.append(out_p)

    # Also support standalone degree map if requested via out_name=None? Handled by separate helper.
    plt.close(fig)
    return saved


def build_standalone_degree_map(
    records: dict,
    m_max: int,
    n_max: int,
    low_deg_cutoff: int,
    flat_decades: bool,
    out_dir: Path,
    stem: str,
    formats: list[str],
    dpi: int,
):
    """Optional standalone square-cell Minimal Polynomial Degree Map (matching Panel C)."""
    map_w_in = 13.8
    leg_w_in = 4.2
    fig_w_in = map_w_in + leg_w_in + 1.0
    map_h_in = max(3.6, map_w_in * (m_max / n_max))
    fig_h_in = map_h_in + 1.45

    fig = plt.figure(figsize=(fig_w_in, fig_h_in), constrained_layout=False)
    gs = fig.add_gridspec(
        nrows=1, ncols=2,
        width_ratios=[map_w_in, leg_w_in],
        wspace=0.025,
        left=0.048, right=0.985, top=0.84, bottom=0.14,
    )
    ax = fig.add_subplot(gs[0, 0])
    ax_leg = fig.add_subplot(gs[0, 1])
    ax_leg.axis("off")

    low_deg_counts = Counter()
    dec_counts = Counter()
    n_open_deg = 0
    n_miss_deg = 0
    for rec in records.values():
        d = rec["deg_lam"]
        if d is not None and d >= 1:
            if d < low_deg_cutoff:
                low_deg_counts[d] += 1
            else:
                dec_counts[int(math.floor(math.log10(d)))] += 1
        elif rec["present"]:
            n_open_deg += 1
        else:
            n_miss_deg += 1

    present_low_degs = sorted(low_deg_counts.keys())
    present_decades = sorted(dec_counts.keys())
    low_deg_color = {d: to_rgb(LOW_DEG_PALETTE[i % len(LOW_DEG_PALETTE)]) for i, d in enumerate(present_low_degs)}

    na_rgb = to_rgb("#f7f7f7")
    open_rgb = to_rgb("#d6d3d1")
    miss_rgb = to_rgb("#9ca3af")
    grid_rgb = np.empty((m_max, n_max, 3), dtype=float)
    grid_rgb[:, :, :] = na_rgb

    for (m, n), rec in records.items():
        d = rec["deg_lam"]
        if d is not None and d >= 1:
            if d < low_deg_cutoff:
                rgb = low_deg_color[d]
            else:
                k = int(math.floor(math.log10(d)))
                c_lo, c_hi = decade_ramp_colors(k)
                rgb = blend_rgb(c_lo, c_hi, 0.58 if flat_decades else (0.12 + 0.84 * (math.log10(d) - k)))
        elif rec["present"]:
            rgb = open_rgb
        else:
            rgb = miss_rgb
        grid_rgb[m - 1, n - 1, :] = rgb

    ax.imshow(grid_rgb, origin="lower", extent=[0.5, n_max + 0.5, 0.5, m_max + 0.5], interpolation="nearest")
    style_mn_grid_axis(ax, m_max, n_max, show_xlabel=True)

    total_valid = len(records)
    n_exact = sum(low_deg_counts.values()) + sum(dec_counts.values())
    shade_note = "flat decade colors" if flat_decades else "log-shaded within each decade"
    fig.suptitle(
        f"Generalized Prince Rupert Problem — Minimal Polynomial Degree Map (1 ≤ m ≤ {m_max}, m ≤ n ≤ {n_max})",
        fontsize=13.5, fontweight="bold", y=0.96,
    )
    ax.set_title(
        f"Exact: {n_exact:,}/{total_valid:,} ({100.0*n_exact/total_valid:.2f}%)  |  "
        f"Distinct low degrees (< {low_deg_cutoff}): {present_low_degs}  |  Log-decade blocks ({shade_note})",
        fontsize=10.2, pad=8,
    )

    leg_h, leg_l = [], []
    for d in present_low_degs:
        leg_h.append(Patch(facecolor=low_deg_color[d], edgecolor="#333333", lw=0.55))
        leg_l.append(f"deg {d} ({low_deg_counts[d]:,})")
    for k in present_decades:
        c_lo, c_hi = decade_ramp_colors(k)
        leg_h.append(
            Patch(facecolor=blend_rgb(c_lo, c_hi, 0.58), edgecolor="#333333", lw=0.55)
            if flat_decades
            else GradientPatch(c_lo, c_hi, edgecolor="#333333", lw=0.55)
        )
        leg_l.append(f"deg {format_decade_label(k)} ({dec_counts[k]:,})")
    if n_open_deg > 0:
        leg_h.append(Patch(facecolor=open_rgb, edgecolor="#555555", lw=0.55))
        leg_l.append(f"Open / no poly ({n_open_deg:,})")
    if n_miss_deg > 0:
        leg_h.append(Patch(facecolor=miss_rgb, edgecolor="#555555", lw=0.55))
        leg_l.append(f"Missing ({n_miss_deg:,})")

    ncol = 2 if len(leg_h) > 9 else 1
    ax_leg.legend(
        handles=leg_h, labels=leg_l,
        handler_map={GradientPatch: GradientPatchHandler()},
        loc="center left", bbox_to_anchor=(0.0, 0.5),
        ncol=ncol, columnspacing=0.9, handletextpad=0.55,
        fontsize=8.2 if ncol == 2 else 8.8,
        frameon=True, framealpha=0.96, edgecolor="#cbd5e1",
        title=r"Degree Key ($\deg P_\lambda$)", title_fontsize=9.4,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    saved = []
    for fmt in formats:
        ext = fmt.lstrip(".").lower()
        out_p = out_dir / f"{stem}.{ext}"
        fig.savefig(out_p, dpi=dpi) if ext in ("png", "jpg", "jpeg", "tif", "tiff") else fig.savefig(out_p)
        saved.append(out_p)
    plt.close(fig)
    return saved


def parse_formats(fmt_args: list[str]) -> list[str]:
    out = []
    for token in fmt_args:
        for part in token.split(","):
            p = part.strip().lower().lstrip(".")
            if p and p not in out:
                out.append(p)
    return out or ["pdf"]


def main():
    ap = argparse.ArgumentParser(
        description="Generate a 5-panel square-cell experimental summary figure and console audit from Rupert/Exploration."
    )
    ap.add_argument("--repo", type=Path, default=None, help="Path to Rupert/Exploration (auto-detected if omitted)")
    ap.add_argument("--out-dir", type=Path, default=Path("."), help="Output directory (default: current directory)")
    ap.add_argument(
        "--out-name", type=str, default=Path(__file__).stem,
        help="Output base filename without extension (default: script basename)",
    )
    ap.add_argument(
        "--formats", nargs="+", default=["pdf"],
        help="Output formats (e.g. --formats pdf png svg; default: pdf)",
    )
    ap.add_argument("--m-max", type=int, default=25, help="Maximum inner dimension m (default: 25)")
    ap.add_argument("--n-max", type=int, default=100, help="Maximum outer dimension n (default: 100)")
    ap.add_argument(
        "--low-deg-cutoff", type=int, default=10,
        help="Degrees strictly below this cutoff get distinct individual colors if present; >= cutoff use log decades (default: 10)",
    )
    ap.add_argument(
        "--flat-decades", action="store_true",
        help="Use a single flat color per logarithmic decade block instead of within-decade log shading",
    )
    ap.add_argument(
        "--also-degree-map", action="store_true",
        help="Also write a standalone square-cell Minimal Polynomial Degree Map file (<out-name>_degree_map.<ext>)",
    )
    ap.add_argument("--dpi", type=int, default=220, help="DPI for raster formats like PNG (default: 220)")
    ap.add_argument(
        "--data-dir", type=Path, default=Path.home() / "RupertData" / "polys",
        help="Optional RupertData/polys directory for --scan-blobs (default: ~/RupertData/polys)",
    )
    ap.add_argument(
        "--scan-blobs", action="store_true",
        help="Also read off-repo .json.gz blobs for heights missing from cert_*.json / data_manifest.json",
    )
    args = ap.parse_args()

    repo = resolve_repo(args.repo)
    formats = parse_formats(args.formats)
    data_dir = args.data_dir.expanduser().resolve() if args.data_dir else None

    print(f"Scanning repository (read-only): {repo}")
    records, global_pairs, manifest_idx, ext_mult = load_dataset(
        repo=repo,
        m_max=args.m_max,
        n_max=args.n_max,
        data_dir=data_dir,
        scan_blobs=args.scan_blobs,
    )
    print_console_summary(
        records, args.m_max, args.n_max, global_pairs, manifest_idx, ext_mult, args.low_deg_cutoff
    )

    out_dir = args.out_dir.expanduser().resolve()
    saved = build_figure(
        records=records,
        m_max=args.m_max,
        n_max=args.n_max,
        low_deg_cutoff=args.low_deg_cutoff,
        flat_decades=args.flat_decades,
        out_dir=out_dir,
        out_name=args.out_name,
        formats=formats,
        dpi=args.dpi,
    )
    if args.also_degree_map:
        saved.extend(
            build_standalone_degree_map(
                records=records,
                m_max=args.m_max,
                n_max=args.n_max,
                low_deg_cutoff=args.low_deg_cutoff,
                flat_decades=args.flat_decades,
                out_dir=out_dir,
                stem=f"{args.out_name}_degree_map",
                formats=formats,
                dpi=args.dpi,
            )
        )
    print("\nSaved figure(s):")
    for p in saved:
        print(f"  {p} ({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
