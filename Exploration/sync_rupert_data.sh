#!/usr/bin/env bash
# Sync ~/RupertData between this machine and spencer using safe, resumable rsync,
# and optionally verify all blobs against data_manifest.json via poly_io.py.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REMOTE_HOST="${RUPERT_REMOTE_HOST:-spencer}"
REMOTE_DIR="${RUPERT_REMOTE_DIR:-RupertData}"
LOCAL_DIR="${RUPERT_DATA_DIR:-$HOME/RupertData}"

DO_PULL=0
DO_PUSH=0
DO_VERIFY=0
QUICK_VERIFY=0
DRY_RUN=0
EXTRA_RSYNC_ARGS=()

usage() {
    cat << 'USAGE'
Usage: ./sync_rupert_data.sh [OPTIONS]

Actions (combine freely; at least one required):
  --pull              Pull newer/missing files from remote -> local
  --push              Push newer/missing files from local -> remote
  --both              Two-way non-destructive sync (--pull then --push)
  --verify            Full SHA-256 check of all data_manifest.json blobs locally
  --quick-verify      Fast existence + byte-size check of all manifest blobs

Options:
  -n, --dry-run       Preview rsync transfers without copying anything
  --host HOST         SSH host (default: $RUPERT_REMOTE_HOST or "spencer")
  --local-dir DIR     Local data dir (default: $RUPERT_DATA_DIR or "$HOME/RupertData")
  --remote-dir DIR    Remote data dir (default: $RUPERT_REMOTE_DIR or "RupertData")
  --max-size SIZE     Skip files larger than SIZE (e.g., 1G)
  --exclude PATTERN   Exclude pattern passed to rsync (repeatable)
  -h, --help          Show this help

Examples:
  ./sync_rupert_data.sh --pull --dry-run
  ./sync_rupert_data.sh --pull --verify
  ./sync_rupert_data.sh --both --quick-verify
  ./sync_rupert_data.sh --pull --max-size 1G
  ./sync_rupert_data.sh --verify
USAGE
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --pull)         DO_PULL=1; shift ;;
        --push)         DO_PUSH=1; shift ;;
        --both|--sync)  DO_PULL=1; DO_PUSH=1; shift ;;
        --verify)       DO_VERIFY=1; QUICK_VERIFY=0; shift ;;
        --quick-verify) DO_VERIFY=1; QUICK_VERIFY=1; shift ;;
        -n|--dry-run)   DRY_RUN=1; shift ;;
        --host)         REMOTE_HOST="$2"; shift 2 ;;
        --local-dir)    LOCAL_DIR="$2"; shift 2 ;;
        --remote-dir)   REMOTE_DIR="$2"; shift 2 ;;
        --max-size)     EXTRA_RSYNC_ARGS+=(--max-size="$2"); shift 2 ;;
        --exclude)      EXTRA_RSYNC_ARGS+=(--exclude="$2"); shift 2 ;;
        -h|--help)      usage; exit 0 ;;
        *)
            echo "Unknown option: $1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if [[ $DO_PULL -eq 0 && $DO_PUSH -eq 0 && $DO_VERIFY -eq 0 ]]; then
    usage >&2
    exit 2
fi

# Guard against accidentally running against spencer from spencer itself
if [[ $DO_PULL -eq 1 || $DO_PUSH -eq 1 ]]; then
    THIS_HOST="$(hostname -s 2>/dev/null || hostname)"
    REMOTE_SHORT="${REMOTE_HOST#*@}"
    REMOTE_SHORT="${REMOTE_SHORT%%.*}"
    if [[ "$THIS_HOST" == "$REMOTE_SHORT" ]]; then
        echo "Refusing to rsync: current host ($THIS_HOST) matches --host ($REMOTE_HOST)." >&2
        echo "Run from your laptop, or pass --host <other-machine>." >&2
        exit 1
    fi
fi

# -a: archive, -v: verbose, -h: human sizes, -u: skip newer dest, -P: partial+progress
# Intentionally omits -z (blobs are already .json.gz) and --delete (non-destructive).
RSYNC_FLAGS=(-avhuP)
if [[ $DRY_RUN -eq 1 ]]; then
    RSYNC_FLAGS+=(-n)
fi

LOCAL_SRC="${LOCAL_DIR%/}/"
REMOTE_SRC="${REMOTE_HOST}:${REMOTE_DIR%/}/"

if [[ $DO_PULL -eq 1 ]]; then
    mkdir -p "$LOCAL_DIR"
    echo "=== Pulling $REMOTE_SRC -> $LOCAL_SRC ==="
    rsync "${RSYNC_FLAGS[@]}" ${EXTRA_RSYNC_ARGS[@]+"${EXTRA_RSYNC_ARGS[@]}"} "$REMOTE_SRC" "$LOCAL_SRC"
fi

if [[ $DO_PUSH -eq 1 ]]; then
    if [[ ! -d "$LOCAL_DIR" ]]; then
        echo "Local directory not found: $LOCAL_DIR" >&2
        exit 1
    fi
    echo "=== Pushing $LOCAL_SRC -> $REMOTE_SRC ==="
    rsync "${RSYNC_FLAGS[@]}" ${EXTRA_RSYNC_ARGS[@]+"${EXTRA_RSYNC_ARGS[@]}"} "$LOCAL_SRC" "$REMOTE_SRC"
fi

if [[ $DO_VERIFY -eq 1 ]]; then
    if [[ $DRY_RUN -eq 1 && ($DO_PULL -eq 1 || $DO_PUSH -eq 1) ]]; then
        echo "=== Skipping --verify during --dry-run ==="
        exit 0
    fi
    echo "=== Verifying data_manifest.json blobs in $LOCAL_DIR (quick=$QUICK_VERIFY) ==="
    python3 - "$SCRIPT_DIR" "$LOCAL_DIR" "$QUICK_VERIFY" << 'PYEOF'
import sys
import time
from pathlib import Path

script_dir = Path(sys.argv[1])
local_dir = Path(sys.argv[2])
quick = bool(int(sys.argv[3]))

sys.path.insert(0, str(script_dir))
import poly_io

manifest = poly_io.load_manifest(script_dir)
blobs = manifest.get("blobs", {})
ok = 0
missing = []
bad_size = []
bad_sha = []
t0 = time.time()

for rel, entry in sorted(blobs.items()):
    path = poly_io.resolve_blob_path(rel, symbolic_dir=script_dir, data_dir=local_dir)
    if not path.exists():
        missing.append(rel)
        continue
    exp_sz = int(entry["gz_bytes"])
    got_sz = path.stat().st_size
    if got_sz != exp_sz:
        bad_size.append((rel, got_sz, exp_sz))
        continue
    if not quick:
        got_sha = poly_io.sha256_file(path)
        exp_sha = entry["gz_sha256"]
        if got_sha != exp_sha:
            bad_sha.append((rel, got_sha, exp_sha))
            continue
    ok += 1

mode = "size-only" if quick else "SHA-256"
print(f"Checked {len(blobs)} manifest blobs ({mode}) in {time.time() - t0:.1f}s: "
      f"{ok} OK, {len(missing)} missing, {len(bad_size)} bad size, {len(bad_sha)} bad SHA-256.")

for rel in missing:
    print(f"  [MISSING]  {rel}")
for rel, got, exp in bad_size:
    print(f"  [BAD SIZE] {rel}: got {got:,} != expected {exp:,}")
for rel, got, exp in bad_sha:
    print(f"  [BAD SHA]  {rel}: got {got} != expected {exp}")

if missing or bad_size or bad_sha:
    sys.exit(1)
PYEOF
fi
