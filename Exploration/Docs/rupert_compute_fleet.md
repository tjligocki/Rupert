# Generalized Prince Rupert Problem — Compute Fleet, Connectivity & Operations Appendix

*Living operational reference (last verified December 27, 2026, repo commit `943f1e1`). Serves as the shared infrastructure appendix for `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_master_roadmap.md`, and `Docs/rupert_theory_handoff_brief.md`.*

---

## 1. Fleet Summary & Governance Matrix

The four active compute environments share **no common disks or filesystems** with one another (only the 24 nodes inside `tjl-pi-pharm` share `/shared`). Code and lightweight certificates synchronize via GitHub (`Rupert` repo); large $\deg > 256$ polynomial blobs (`~/RupertData/polys/`, 135 verified `.json.gz` files = 128 `poly_lambda` + 7 split `poly_M`, 25.28 GiB) synchronize via `rsync` + `poly_io.py` SHA-256 verification.

| Machine | Architecture & Compute | RAM & Storage | Privileges | Contention & Guardrails | Verified Math Stack | Primary Rupert Role |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **MacBook Pro** | Apple M1 Max (`10` cores: `8` P + `2` E) | `32.0 GiB` unified; `927 GB` SSD (`~242 GB` avail) | **Full admin** | Personal daily machine; cap batch runs at `<= 8` P-cores (`nice -n 16`), pin BLAS/OMP `= 1`, keep multi-GB CRT accumulators off unified RAM, avoid disruptive system-wide edits. | Homebrew Python `3.15.3`, `msolve 0.12.0`, `numpy 2.5.5`, `scipy 1.18.1`, `sympy 1.14.0`, `mpmath 1.3.0`, `gmpy2 2.3.2`, `flint 0.9.0`, `matplotlib 3.11.2`; `135/135` blobs. | Git/orchestration hub, fast single-core `msolve` & low-$m$ sweeps, docs/table builds, SSH/Wi-Fi relay. |
| **`spencer`** (`keep.lbl.gov`) | `2 x 24` AMD EPYC 7451 (`48` physical cores / `96` threads) | `~252 GiB` RAM; `3.6 TB` `/home`, `11 TB` `/scratch` | **User-space only** (no root) | **Shared interactive + batch host** (e.g., `dmartin` BISICLES MPI jobs). **Always** check `uptime`, `free -h`, `swapon --show`, `ps` before sizing jobs; keep **>= 25% free** for interactivity on top of active jobs; `nice -n 16`; watch swap. | Python `3.14.6`, `msolve 0.10.1`, `flint 0.9.0`, `numpy 2.5.3`, `sympy 1.14.0`, `mpmath 1.3.0`, `gcc`, `pdflatex`; `135/135` blobs. | Fast x86 single-core & mid-width `msolve` / CRT sweeps, LBL canonical archive, LaTeX/PDF builds. |
| **`ravioli`** | `4 x 12` AMD Opteron 6172 (2.1 GHz K10, `48` physical cores, no SMT) | `251 GiB` RAM (`~248 GiB` avail); `22 TB` `/data` (`~12 TB` free) | **User-space only** (no root) | **Dedicated / unshared**; full `48` cores & `248 GiB` RAM available anytime. **Quirks:** x86-64-v1 ISA only (no SSSE3/SSE4.1/SSE4.2/AVX); default shell exports `OMP_NUM_THREADS=16`. | Python `3.14.6`, `msolve 0.10.1`, `flint 0.9.0`, `gmpy2 2.3.1`, `mpmath 1.3.0`, `sympy 1.14.0`; isolated `~/venv_rupert_ravioli` (`numpy < 2.4`) for `numpy`/`scipy`; `135/135` blobs. | Primary wide-parallel & high-RAM compute anchor; single writer for `data_manifest.json` / blobs; Wave 2 pull-queue coordinator. |
| **`tjl-pi-pharm`** (`tjl-4B-4GB-001`..`024`) | `24 x 4` ARM Cortex-A72 (`96` `aarch64` cores; 23x 1.5 GHz + `003` Rev 1.5 @ 1.8 GHz) | `3,795 MB`/node OS RAM; Slurm `85,300 MB` (`2500 MB` on `001`, `3600 MB` on `002-024`); `1.8 TB` `/shared` NFSv4 | **Full root / Ansible** (`~/tjl-pharm-ansible`) | **Dedicated cluster**; no competing users. Respect per-node RAM (`~625 MB/core` on `001`, `~900 MB/core` on `002-024` at 4 ranks/node) and **never** put high-frequency small files on `/shared`. | Debian 13 Trixie, Slurm `24.11`, Open MPI/PMIx, C-FLINT `3.1.0` (`libflint-dev 3.1.3-2`), `gmp 6.3.0`, `mpfr 4.2.2`, Python `3.13.5` + `/shared/ligocki/venv_rupert` (`flint 0.9.0`, `numpy 2.2.4`, `scipy 1.15.3`, `sympy 1.13.3`, `mpmath 1.3.0`, `gmpy2 2.2.1`, `mpi4py 4.0.3`). No `msolve` (APT `0.7.5` too old). | Embarrassingly parallel, low-RAM Slurm/MPI batches: C-FLINT 3 per-prime modular CRT sweeps, parallel `find_opt` searches, stratum-level `Global/` batches. |
| **`maple`** *(standby)* | `16` physical cores (`32` logical) | `~60.5 GiB` RAM | User-space only | Not currently used in active Rupert waves; lacks `flint`/`msolve` and direct `rsync` to `ravioli`. | System Python (`numpy`, `mpmath`, `sympy`, `gcc`). | Reserve capacity if ever outfitted. |

---

## 2. Network & SSH Connectivity Topology

    [tjl-pi-pharm: 002..024] <-- 1GbE (10.10.0.0/24) + /shared NFSv4 --> [tjl-4B-4GB-001]
                                                                                ^
                                                                  5 GHz Wi-Fi   | (tjl-4B-4GB-001.local / 10.0.0.6)
                                                                                v
                                                                         [MacBook Pro] <---> [GitHub: Rupert]
                                                                                |
                                                                       SSH/rsync| (keep.lbl.gov)
                                                                                v
                                                                           [spencer] <--- LAN SSH/rsync ---> [ravioli]

* **MacBook Pro:** Connects via SSH to `spencer` as `keep.lbl.gov` and to `tjl-4B-4GB-001.local` (`10.0.0.6`) over Wi-Fi. Cannot reach `ravioli` directly; routes through `keep.lbl.gov` (`ssh -J keep.lbl.gov ravioli`).
* **`tjl-4B-4GB-001` (Pi Pharm head):** Connects over Wi-Fi to the MacBook Pro (and internet/GitHub). By workflow convention, data and jobs flow between the cluster and LBL hosts through the MacBook Pro and GitHub rather than directly to `keep.lbl.gov`.
* **`spencer` (`keep.lbl.gov`):** Bidirectional SSH/`rsync` with `ravioli` (using hostname `ravioli`). Cannot initiate outbound SSH to the MacBook Pro or Pi Pharm.
* **`ravioli`:** Connects only to and from `spencer` (using hostname `spencer`).

### Multi-Host Pull-Queue Tunneling Pattern (Wave 2B+)

* **Coordinator on `ravioli`:** Bind stdlib HTTP + SQLite WAL coordinator to `127.0.0.1:8765` so `ravioli` remains the single writer for staged results, `data_manifest.json`, and `~/RupertData/polys/`.
* **`ravioli` workers:** Connect locally to `http://127.0.0.1:8765`.
* **`spencer` workers:** `ssh -fNT -L 8765:127.0.0.1:8765 ravioli` (adjustable core count; stop anytime—expired leases automatically requeue).
* **MacBook Pro workers:** `ssh -fNT -J keep.lbl.gov -L 8765:127.0.0.1:8765 ravioli`.
* **`tjl-pi-pharm` (modular prime waves):** Dispatched offline from MacBook Pro via `rsync` to `tjl-4B-4GB-001.local:/shared/ligocki/...`, executed via Slurm, and harvested back as compact `.jsonl` prime shards.

---

## 3. Host-Specific Operational Rules & Measured Benchmarks

### `ravioli` (Opteron 6172 Guardrails)
* **Avoid `SIGILL` (`exit 132`):** Any script importing `numpy` or `scipy` must run under `$HOME/venv_rupert_ravioli/bin/python3` (`numpy < 2.4` built for x86-64-v1). Pure `flint`/`gmpy2`/`mpmath`/`sympy`/`msolve` scripts work under `/home/ligocki/Software/Linux/bin/python3`.
* **Unlock all 48 cores:** Always `unset OMP_NUM_THREADS` (or explicitly set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1`) because login shells inherit `OMP_NUM_THREADS=16`, which makes `nproc` report `16` despite `0-47` CPU affinity.
* **Relative speed:** ~`0.23x` per-core speed of Apple M1 Max (~`4.4x` slower per core); at 36-40 workers (e.g., `10` workers x `4` `msolve` threads with `/dev/shm` scratch), aggregate throughput slightly exceeds 8 M1 Max P-cores.

### `spencer` (`keep.lbl.gov` Shared-Host Protocol)
* Always run a read-only check (`uptime; free -h; swapon --show; ps -eo user,pid,ni,pcpu,pmem,rss,etime,comm --sort=-pcpu | head -n 15`) before starting any multi-core job.
* Reserve at least `~1/4` of cores and RAM for interactive responsiveness **plus** headroom for active user jobs (e.g., Wave 1 used `4 x 3 = 12` cores at `nice -n 16` with `/dev/shm` scratch alongside 6 `driver2d` ranks and ~7.8/8.0 GiB swap in use).

### `tjl-pi-pharm` (Measured December 24, 2026)
* **96-core scaling & thermals:** Full 24-node / 96-rank 60-bit modular arithmetic burn (C-FLINT proxy) ran in `16.38 s` at **`2,115.1 Mops/s` aggregate** (`21.61-26.29 Mops/s` per rank; `tjl-003` Rev 1.5 @ 1.8 GHz is ~`21%` faster than `1.5 GHz` Rev 1.1/1.2 nodes). Post-load temperatures peaked at **`42.8C`** (`tjl-001`), with `throttled=0x0` across all `24/24` nodes.
* **Python single-core (`tjl-002` / `tjl-003`):** `40x SVD(100x25)` in `0.180 s` / `0.148 s`; `250x 40k-bit` integer multiplies in `0.343 s` / `0.286 s`.
* **Hard I/O rule (`/dev/shm` vs. `/shared`):** Sequential 16 MiB write measured `568 MB/s` (`/dev/shm`) vs. `40.4 MB/s` (`/shared`); 50 `fsync`ed JSON files took `0.004 s` (`13,654 files/s`) in `/dev/shm` vs. `8.089 s` (`6.2 files/s`) on `/shared` (`~2,200x` NFSv4 `sync` small-file penalty over USB 3.0). **All worker scratch files must live in node-local `/dev/shm` (`1.9 GB`) or `/tmp`; write only coarse batched outputs (e.g., per-rank `.jsonl`) to `/shared`.**
* **Head-node protection:** `tjl-4B-4GB-001` runs Prometheus (`:9090`), Grafana (`:3000`), NFSv4, `dnsmasq`, and `slurmctld` (~`948 MB` idle used); its Slurm `RealMemory` is pinned to `2500 MB` in `~/tjl-pharm-ansible/inventory.ini` (`3600 MB` on `002-024`).
* **Software activation:** Use `/shared/ligocki/venv_rupert/bin/python3` for Python jobs requiring `flint 0.9.0` (inherits all APT math packages), and `gcc -O3 ... -lflint -lgmp` for native C-FLINT 3.1.0 workers.

---


### Python 3.14 `forkserver` & Production Patterns (Dec 27, 2026)
* **Python 3.14 `forkserver` (`spencer` & `ravioli`):** Workers do not inherit mutated module globals; initialize read-only tables lazily inside workers (e.g., `_get_fk3_int()`).
* **Single-writer & split-$P_M$ lifter (`spencer`):** Keep `spencer` as single writer for `certify.py`, `Local/`, and `data_manifest.json`. High-degree split fields use two-stage Hensel sign-ID + half-degree Newton lifting ($E(k)^2 - k O(k)^2 = P_\lambda(k)$ over $\mathbb{Z}[k]$), proven through `(9, 73)` at deg 32,768.
* **Streaming probes & measured Wave-1 rates:** `ravioli` sustained ~218 primes/hr on `(14, 85)` (deg 68,608, 40w); `tjl-pi-pharm` sustained ~232 primes/hr on `(10, 81)` (deg 65,536, 96 ranks, 0 skips). Always stream multi-GB shard JSONLs line-by-line on Pi head node.

---

## 4. Active Resumable Checkpoints on Disk (As of December 27, 2026)

| Host | Target & Family | Banked Progress | Location |
| :--- | :--- | :--- | :--- |
| **`tjl-pi-pharm`** | `(10, 81)` Leaf2Staircase (deg 65,536) | 2,208 60-bit primes (96x23 shards, M~39,862d, 2.6 GB) | `/shared/ligocki/rupert_crt_1081/` |
| **`ravioli`** | `(14, 85)` PureL2Stair(k=5)+K3 (deg 68,608) | 2,160 60-bit primes (M~39,013d, idx=0 hit 2/2, 2.7 GB) | `~/RupertData/crt_m11_13/work_1485/` |
| **`spencer`** | `(17, 58/75)` RUR-CRT (deg 2,056, 2 pairs) | 342 30-bit primes (3.54 MB) | `~/RupertData/spencer_overnight_m15_25/ckpt/ckpt_017_058.pkl` |
| **`spencer`** | `(25, 61/86)` RUR-CRT (deg 4,096, 2 pairs) | 438 30-bit primes (M~3,956d, 9.02 MB) | `~/RupertData/spencer_overnight_m15_25/ckpt/ckpt_025_061.pkl` |
## 5. Context Continuity & Documentation Workflow

To prevent context loss across long research threads and avoid NotebookLM's 500,000-word per-source limit:
1. **Two-tier documentation:** Keep **Living State Docs** (`README.md`, `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`, `Docs/rupert_master_roadmap.md`, `Docs/rupert_compute_fleet.md`) updated in place at every milestone, paired with **Rolling Session Logs** (`Docs/session_log_YYYY_MM.md`) appending concise 15-30 line milestone entries.
2. **Rotate chats by milestone/wave** rather than running multi-week marathon threads; refresh the Living State Markdown sources in the `Generalized Rupert Problem` notebook at milestone boundaries (unchecking superseded raw chat transcripts once folded in).
3. **Never dump raw high-degree coefficients (`coeffs_asc`, `U_exact_str`) into chat**; clip inspection outputs to concise metadata summaries.
