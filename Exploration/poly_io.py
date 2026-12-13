#!/usr/bin/env python3
"""Unified loader & verifier for inline and external Rupert polynomial blobs.

Resolution order for external blobs:
  1. $RUPERT_DATA_DIR/<rel_path>  (defaults to ~/RupertData/<rel_path>)
  2. <Symbolic>/<rel_path>        (back-compat for blobs still inside Local/)

CLI usage:
  python3 poly_io.py --verify            # Verify SHA-256 of every manifest blob
  python3 poly_io.py --check 10 11       # Verify & inspect (10, 11) lambda + delta
"""

import argparse
import gzip
import hashlib
import json
import os
import sys
from pathlib import Path
from typing import List, Optional, Tuple, Union

sys.set_int_max_str_digits(0)

SYMBOLIC_DIR = Path(__file__).resolve().parent
MANIFEST_PATH = SYMBOLIC_DIR / "data_manifest.json"


def get_data_dir(data_dir: Optional[Union[str, Path]] = None) -> Path:
    if data_dir is not None:
        return Path(data_dir).expanduser().resolve()
    env = os.environ.get("RUPERT_DATA_DIR")
    if env:
        return Path(env).expanduser().resolve()
    return (Path.home() / "RupertData").resolve()


def load_manifest(symbolic_dir: Path = SYMBOLIC_DIR) -> dict:
    p = Path(symbolic_dir) / "data_manifest.json"
    if not p.exists():
        return {"schema_version": 1, "blobs": {}}
    return json.loads(p.read_text(encoding="utf-8"))


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(4 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def resolve_blob_path(
    rel_path: str,
    symbolic_dir: Path = SYMBOLIC_DIR,
    data_dir: Optional[Union[str, Path]] = None,
) -> Path:
    ddir = get_data_dir(data_dir)
    sdir = Path(symbolic_dir)
    candidates = [
        ddir / rel_path,
        ddir / "polys" / Path(rel_path).name,
        sdir / rel_path,
    ]
    for cand in candidates:
        if cand.exists():
            return cand
    raise FileNotFoundError(
        f"Polynomial blob '{rel_path}' not found in {ddir} or {sdir}. "
        f"Set RUPERT_DATA_DIR or sync ~/RupertData/."
    )


def find_manifest_entry(
    m: int, n: int, kind: str = "lambda", symbolic_dir: Path = SYMBOLIC_DIR
) -> Tuple[Optional[str], Optional[dict]]:
    manifest = load_manifest(symbolic_dir)
    for rel_path, entry in manifest.get("blobs", {}).items():
        if entry.get("m") == m and entry.get("n") == n and entry.get("kind") == kind:
            return rel_path, entry
    return None, None


def load_poly_coeffs(
    m: int,
    n: int,
    kind: str = "lambda",
    as_int: bool = False,
    verify_sha256: bool = False,
    symbolic_dir: Path = SYMBOLIC_DIR,
    data_dir: Optional[Union[str, Path]] = None,
) -> List[Union[str, int]]:
    """Return ascending coefficient list [c_0, ..., c_d] for (m, n).

    Defaults to as_int=False (exact base-10 strings) so callers using FLINT can
    pass strings directly to flint.fmpz(s) without Python int overhead.
    """
    sdir = Path(symbolic_dir)
    tag = f"{m:03d}_{n:03d}"

    # 1. Check external manifest first
    rel_path, entry = find_manifest_entry(m, n, kind=kind, symbolic_dir=sdir)
    if rel_path is not None:
        blob = resolve_blob_path(rel_path, symbolic_dir=sdir, data_dir=data_dir)
        if verify_sha256 and entry.get("gz_sha256"):
            got = sha256_file(blob)
            if got != entry["gz_sha256"]:
                raise ValueError(f"SHA-256 mismatch for {blob}: {got} != {entry['gz_sha256']}")
        with gzip.open(blob, "rt", encoding="utf-8") as fh:
            coeffs = json.load(fh)["coeffs_asc"]
        return [int(c) for c in coeffs] if as_int else coeffs

    # 2. Fall back to cert_MMM_NNN.json (inline or external pointer for lambda/delta)
    cert_path = sdir / "Local" / f"rupert_{tag}" / f"cert_{tag}.json"
    if kind in ("lambda", "delta") and cert_path.exists():
        cert = json.loads(cert_path.read_text(encoding="utf-8"))
        pl = cert.get("poly_lambda")
        if isinstance(pl, dict):
            if kind == "lambda" and pl.get("coeffs_asc"):
                coeffs = pl["coeffs_asc"]
                return [int(c) for c in coeffs] if as_int else coeffs
            file_key = "coeffs_asc_file" if kind == "lambda" else "delta_coeffs_asc_file"
            sha_key = "gz_sha256" if kind == "lambda" else "delta_gz_sha256"
            if pl.get(file_key):
                blob = resolve_blob_path(pl[file_key], symbolic_dir=sdir, data_dir=data_dir)
                if verify_sha256 and pl.get(sha_key):
                    got = sha256_file(blob)
                    if got != pl[sha_key]:
                        raise ValueError(f"SHA-256 mismatch for {blob}: {got} != {pl[sha_key]}")
                with gzip.open(blob, "rt", encoding="utf-8") as fh:
                    coeffs = json.load(fh)["coeffs_asc"]
                return [int(c) for c in coeffs] if as_int else coeffs

    # 3. Direct fallback to ~/RupertData/polys/poly_{kind}_MMM_NNN.json.gz
    blob = resolve_blob_path(f"polys/poly_{kind}_{tag}.json.gz", symbolic_dir=sdir, data_dir=data_dir)
    with gzip.open(blob, "rt", encoding="utf-8") as fh:
        coeffs = json.load(fh)["coeffs_asc"]
    return [int(c) for c in coeffs] if as_int else coeffs


def verify_all_manifest_blobs(
    symbolic_dir: Path = SYMBOLIC_DIR, data_dir: Optional[Union[str, Path]] = None
) -> int:
    manifest = load_manifest(symbolic_dir)
    blobs = manifest.get("blobs", {})
    if not blobs:
        print("Manifest has 0 blobs.")
        return 0
    ddir = get_data_dir(data_dir)
    print(f"Verifying {len(blobs)} manifest blob(s) (RUPERT_DATA_DIR={ddir}):")
    failures = 0
    for rel_path, entry in sorted(blobs.items()):
        try:
            p = resolve_blob_path(rel_path, symbolic_dir=symbolic_dir, data_dir=data_dir)
        except FileNotFoundError as exc:
            print(f"  MISSING  {rel_path}: {exc}")
            failures += 1
            continue
        sz = p.stat().st_size
        got = sha256_file(p)
        ok_sz = entry.get("gz_bytes") in (None, sz)
        ok_h = got == entry.get("gz_sha256")
        status = "OK" if (ok_sz and ok_h) else "FAIL"
        if status != "OK":
            failures += 1
        print(
            f"  {status:4s}  ({entry['m']},{entry['n']}) {entry['kind']:6s} "
            f"deg={entry['degree']:5d}  {sz/1e6:7.2f} MB  sha256={got[:16]}...  [{p}]"
        )
    return failures


def main():
    ap = argparse.ArgumentParser(description="Verify or inspect Rupert polynomial blobs.")
    ap.add_argument("--verify", action="store_true", help="Verify SHA-256 of all manifest blobs")
    ap.add_argument("--check", nargs=2, type=int, metavar=("M", "N"), help="Test-load (M, N) polynomial(s)")
    ap.add_argument("--data-dir", type=Path, default=None, help="Override RUPERT_DATA_DIR")
    args = ap.parse_args()

    if args.verify:
        fails = verify_all_manifest_blobs(data_dir=args.data_dir)
        sys.exit(1 if fails else 0)

    if args.check:
        m, n = args.check
        for kind in ("lambda", "delta"):
            try:
                cs = load_poly_coeffs(m, n, kind=kind, as_int=False, verify_sha256=True, data_dir=args.data_dir)
                h = max(len(s.lstrip("-")) for s in cs)
                print(f"({m},{n}) {kind:6s}: deg={len(cs)-1}, h={h}d, c0={cs[0][:24]}, lc_digits={len(cs[-1])}")
            except FileNotFoundError:
                print(f"({m},{n}) {kind:6s}: not present")
        return

    ap.print_help()


if __name__ == "__main__":
    main()
