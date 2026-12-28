#!/usr/bin/env python3
"""Register verified (11, 12) exact polynomials in ~/RupertData & data_manifest.json,
and promote (11, 12) + direct-sum lift (22, 24) to EXACT_LOCAL_CERTIFIED.

Matches the exact schema of (10, 11) and (20, 22). Refuses to run until
Local/rupert_011_012/irred_proof_011_012.json confirms z_irreducible_proven=True.
"""

# [reorg] ensure Exploration/ imports resolve
import sys as _sys
from pathlib import Path as _Path
for _d in (_Path(__file__).resolve().parent.parent.parent, _Path(__file__).resolve().parent.parent,):
    if str(_d) not in _sys.path:
        _sys.path.insert(0, str(_d))


import argparse
import hashlib
import json
import re
import shutil
import sys
import time
from pathlib import Path

import poly_io

DEG = 262144
DEG_M = 524288


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(8 * 1024 * 1024)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_subset_sum_collapse(witnesses: list, deg: int) -> bool:
    cur = (1 << (deg + 1)) - 1
    target = 1 | (1 << deg)
    for w in witnesses:
        degs = w["degs"]
        if sum(degs) != deg:
            return False
        mask = 1
        for d in degs:
            mask |= mask << d
        cur &= mask
    return cur == target


def format_field_split_proof(witnesses: list) -> str:
    primes_sorted = sorted({int(w["p"]) for w in witnesses})
    p_str = ", ".join(str(p) for p in primes_sorted)
    examples = []
    seen_p = set()
    for w in witnesses:
        p = int(w["p"])
        if p in seen_p:
            continue
        seen_p.add(p)
        examples.append(f"r={w['root']} with P'(r)={w['dP_mod_p']} mod {p}")
        if len(examples) == 3:
            break
    ex_str = "; ".join(examples)
    return (
        f"Hensel lift of {len(witnesses)} simple roots across p in {{{p_str}}} "
        f"(e.g. {ex_str}), lc!=0 mod p, Legendre(r/p)=-1"
    )


def update_summary_txt(summary_path: Path, deg: int, deg_m: int, witnesses: list):
    if not summary_path.exists():
        return
    txt = summary_path.read_text(encoding="utf-8")
    txt = txt.replace(
        "Status        : NUMERICAL_ONLY (local_certified=True)",
        "Status        : EXACT_LOCAL_CERTIFIED (local_certified=True)",
    )
    txt = re.sub(
        r"poly_k=None",
        f"poly_k=EXACT(deg={deg},deg_M={deg_m},irred_p={witnesses})",
        txt,
    )
    note_line = (
        f"  - Exact degree-{deg} P_Delta/P_lambda (deg P_M={deg_m}) reconstructed via 60-bit CRT, "
        f"Arb IVT verified, Z-irreducibility proven via modular subset-sum intersection "
        f"(witnesses {witnesses}), and stored externally in ~/RupertData/polys/."
    )
    if note_line not in txt:
        if not txt.endswith("\n"):
            txt += "\n"
        txt += note_line + "\n"
    summary_path.write_text(txt, encoding="utf-8")


def main():
    ap = argparse.ArgumentParser(description="Register (11, 12) blobs & promote (11, 12) + (22, 24)")
    ap.add_argument("--dry-run", action="store_true", help="Validate inputs and print plan without modifying files")
    ap.add_argument("--skip-sha256", action="store_true", help="Skip re-hashing the two 12 GB .json.gz blobs")
    args = ap.parse_args()

    meta_p = Path("Local/rupert_011_012/meta_011_012.json")
    irred_p = Path("Local/rupert_011_012/irred_proof_011_012.json")
    manifest_p = Path("data_manifest.json")
    cert_1112_p = Path("Local/rupert_011_012/cert_011_012.json")
    cert_2224_p = Path("Local/rupert_022_024/cert_022_024.json")

    assert meta_p.exists(), f"Missing {meta_p}"
    assert irred_p.exists(), f"Missing {irred_p} — wait for prove_irred_1112.py to finish!"
    meta = json.loads(meta_p.read_text(encoding="utf-8"))
    irred = json.loads(irred_p.read_text(encoding="utf-8"))

    assert irred.get("z_irreducible_proven") is True, "irred_proof_011_012.json does not certify Z-irreducibility!"
    assert irred.get("surviving_count") == 0, f"surviving_count={irred.get('surviving_count')} != 0"
    wit_recs = irred["minimal_witnesses"]
    assert verify_subset_sum_collapse(wit_recs, DEG), "Independent subset-sum re-check FAILED!"
    wit_primes = sorted(int(p) for p in irred["minimal_witness_primes"])
    print(f"[1/5] Independent subset-sum re-check PASS: {len(wit_primes)} witness primes = {wit_primes}")
    if irred.get("sqrt2_not_subfield_proven"):
        print(f"      Q(sqrt(2)) not subset Q(lambda) witnesses: {irred.get('sqrt2_not_subfield_witnesses')}")

    # Locate source/destination paths for both 12 GB blobs
    data_polys_dir = poly_io.get_data_dir() / "polys"
    blobs = [
        (
            "delta",
            "D",
            "polys/poly_delta_011_012.json.gz",
            Path("Local/rupert_011_012/poly_delta_011_012.json.gz"),
            data_polys_dir / "poly_delta_011_012.json.gz",
            int(meta["poly_delta_gz_bytes"]),
            meta["poly_delta_gz_sha256"],
            meta["poly_delta_raw_sha256"],
        ),
        (
            "lambda",
            "k",
            "polys/poly_lambda_011_012.json.gz",
            Path("Local/rupert_011_012/poly_lambda_011_012.json.gz"),
            data_polys_dir / "poly_lambda_011_012.json.gz",
            int(meta["poly_lambda_gz_bytes"]),
            meta["poly_lambda_gz_sha256"],
            meta["poly_lambda_raw_sha256"],
        ),
    ]

    for kind, _, _, src, dst, exp_bytes, exp_gz_sha, _ in blobs:
        active = dst if dst.exists() else src
        assert active.exists(), f"Missing {kind} blob at both {src} and {dst}"
        got_bytes = active.stat().st_size
        assert got_bytes == exp_bytes, f"{kind} size mismatch: {got_bytes} != {exp_bytes}"
        print(f"[2/5] Found {kind} blob at {active} ({got_bytes:,} bytes — exact match)")
        if not args.skip_sha256:
            t0 = time.time()
            got_sha = sha256_file(active)
            assert got_sha == exp_gz_sha, f"{kind} SHA-256 mismatch: {got_sha} != {exp_gz_sha}"
            print(f"      SHA-256 verified in {time.time() - t0:.1f}s: {got_sha}")

    # Build shared poly_lambda and poly_M blocks matching (10, 11) / (20, 22)
    poly_lambda_block = {
        "variable": "k",
        "degree": DEG,
        "irreducible": True,
        "irreducibility_proof": "modular_subset_sum_intersection",
        "irred_proof_file": str(irred_p),
        "irred_witness_primes": wit_primes,
        "sqrt2_not_subfield_proven": bool(irred.get("sqrt2_not_subfield_proven", False)),
        "sqrt2_not_subfield_witnesses": irred.get("sqrt2_not_subfield_witnesses", []),
        "coeffs_asc_file": "polys/poly_lambda_011_012.json.gz",
        "coeffs_asc_gz_bytes": int(meta["poly_lambda_gz_bytes"]),
        "coeffs_asc_sha256_gz": meta["poly_lambda_gz_sha256"],
        "coeffs_asc_sha256_raw": meta["poly_lambda_raw_sha256"],
        "gz_bytes": int(meta["poly_lambda_gz_bytes"]),
        "gz_sha256": meta["poly_lambda_gz_sha256"],
        "raw_sha256": meta["poly_lambda_raw_sha256"],
        "delta_coeffs_asc_file": "polys/poly_delta_011_012.json.gz",
        "delta_gz_bytes": int(meta["poly_delta_gz_bytes"]),
        "delta_gz_sha256": meta["poly_delta_gz_sha256"],
        "delta_raw_sha256": meta["poly_delta_raw_sha256"],
        "max_coeff_digits": int(meta["h_k_digits"]),
        "delta_max_coeff_digits": int(meta["h_D_digits"]),
        "delta_lc_desc": meta["lc_D_desc"],
        "delta_c0": meta["c0_D"],
        "arb_P_Delta_val": meta["arb_P_Delta_val"],
        "arb_ivt_ok": bool(meta["arb_ivt_ok"]),
        "arb_diff_f": meta["arb_diff_f"],
        "arb_diff_D": meta["arb_diff_D"],
        "arb_polished_f_200d": meta["arb_polished_f_200d"],
        "arb_polished_D_200d": meta["arb_polished_D_200d"],
        "meta_file": str(meta_p),
    }

    poly_M_block = {
        "variable": "M",
        "degree": DEG_M,
        "irreducible": True,
        "coeffs_asc_omitted": "derivable_via_M^(2d)*P_lambda(1/M^2)",
        "field_split_proof": format_field_split_proof(meta["legendre_witnesses"]),
        "legendre_stats": meta["legendre_stats"],
        "legendre_witnesses": meta["legendre_witnesses"],
    }

    if args.dry_run:
        print("\n[DRY RUN] Would move blobs to ~/RupertData/polys/, update data_manifest.json, "
              "and promote cert_011_012.json + cert_022_024.json.")
        return

    # 3. Move blobs to ~/RupertData/polys/
    data_polys_dir.mkdir(parents=True, exist_ok=True)
    for kind, _, _, src, dst, _, _, _ in blobs:
        if src.exists() and not dst.exists():
            shutil.move(str(src), str(dst))
            print(f"[3/5] Moved {src} -> {dst}")
        elif dst.exists():
            print(f"[3/5] Already in place: {dst}")

    # 4. Update data_manifest.json
    manifest = json.loads(manifest_p.read_text(encoding="utf-8"))
    for kind, var, rel_key, _, _, gz_bytes, gz_sha, raw_sha in blobs:
        manifest["blobs"][rel_key] = {
            "m": 11,
            "n": 12,
            "kind": kind,
            "var": var,
            "degree": DEG,
            "gz_bytes": gz_bytes,
            "gz_sha256": gz_sha,
            "raw_sha256": raw_sha,
            "source_meta": str(meta_p),
            "archive_url": None,
            "shared_by": [[11, 12], [22, 24]],
        }
    manifest_p.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[4/5] Updated {manifest_p} (total blobs={len(manifest['blobs'])})")

    # 5. Promote cert_011_012.json & cert_022_024.json + summary cards
    for label, cp, sp_txt in (
        ("(11, 12)", cert_1112_p, Path("Local/rupert_011_012/summary_011_012.txt")),
        ("(22, 24)", cert_2224_p, Path("Local/rupert_022_024/summary_022_024.txt")),
    ):
        assert cp.exists(), f"Missing {cp}"
        c = json.loads(cp.read_text(encoding="utf-8"))
        assert c.get("local_optimality_certified") is True, f"{label} not local_optimality_certified!"
        c["status"] = "EXACT_LOCAL_CERTIFIED"
        c["poly_lambda"] = poly_lambda_block
        c["poly_M"] = poly_M_block
        cp.write_text(json.dumps(c, indent=2) + "\n", encoding="utf-8")
        update_summary_txt(sp_txt, DEG, DEG_M, wit_primes)
        print(f"[5/5] Promoted {label} -> EXACT_LOCAL_CERTIFIED ({cp})")

    # Quick poly_io resolution check (metadata-only, does not decompress 24 GB)
    m_check = poly_io.load_manifest()
    for kind in ("delta", "lambda"):
        rel = f"polys/poly_{kind}_011_012.json.gz"
        entry = m_check["blobs"][rel]
        resolved = poly_io.resolve_blob_path(rel)
        assert resolved.exists(), f"Resolved path missing: {resolved}"
        print(f"      poly_io resolved (11,12) {kind}: {resolved} ({entry['gz_bytes']:,} bytes)")
    print("\n=== Registration & Certification Promotion COMPLETE! ===")


if __name__ == "__main__":
    main()
