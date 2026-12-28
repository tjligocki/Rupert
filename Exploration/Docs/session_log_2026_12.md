# Generalized Prince Rupert Problem — Rolling Session Log (December 2026)

*Tier-2 chronological milestone log (companion to Living State Docs: `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`, `Docs/rupert_master_roadmap.md`, and `Docs/rupert_compute_fleet.md`).*

---

## 2026-12-22 to 2026-12-23 — $n \le 100$ Local Certification Expansion & `m = 1..6` Closures (`fd364e8` .. `9661dd3`)
* **Scope:** Expand `Local/` from $n \le 50$ (`925` pairs) to $1 \le m \le 25,\; m \le n \le 100$ (`2,200` workspaces including `25` $m = n$ diagonals); extend `Global/` proofs for $m = 1, 2$ through $n = 100$; close $m = 1..6$ exact minimal polynomials through $n = 100$.
* **Commits & artifacts:**
  * `1b8117b`: Finalized $n \le 50$ archival refresh (`815 / 925` exact, `64` verified external blobs in `~/RupertData/polys/` mirrored to `spencer`, MacBook Pro, and `ravioli`).
  * `fd364e8` / `dbf0ae8`: Added `qr1_trees.py` ($q \ge 3,\; r = 1$ `BinaryDeficitTree`) into `seed_crystals.py`; completed `2,175 / 2,175` 100-dps `Local/` certification for $m < n \le 100$ (`0` audit violations; `197-0` strict improvements over `ResultsCombinedOrig.txt`).
  * `f394f67` / `001ca51`: Extended `Global/` + `Local/` `EXACT_GLOBAL_PROVEN` proofs through $n = 100$ for `m = 1` (`100/100`) and `m = 2` (`99/99`, computed on `ravioli`), bringing `Global/` to `211` proofs (`100 + 99 + 12`).
  * `1b51389`, `a55cdf9`, `915adb9`, `9661dd3`: Closed `m = 3, 4, 5, 6` (diagonals + $n = 51..100$) in `Local/` on MacBook Pro (`0` violations).
* **Traps resolved:**
  * `ravioli` AMD Opteron 6172 (x86-64-v1) hits `SIGILL` on PyPI `numpy >= 2.4`; fixed via isolated `~/venv_rupert_ravioli` (`numpy < 2.4`).
  * Login env exports `OMP_NUM_THREADS=16` on `ravioli`, making `nproc` report `16` despite `48` unlocked cores (`0-47`).
  * `spencer` shared-host guardrail reinforced: always inspect live load/swap first and keep >= 25% interactive headroom alongside `dmartin`'s `driver2d` MPI ranks.

## 2026-12-23 to 2026-12-24 — Wave 1 Exact `Local/` Sweep (`3a5597a` .. `4a7f89e`) & Wave 2 Inventory
* **Scope:** Disjoint $m$-band Wave 1 exact `Local/` sweep across all three hosts (`ravioli` $m=7..13$, `spencer` $m=14..20$, MacBook Pro $m=21..25$) and Wave 2 backlog triage.
* **Commits & verified state (`4a7f89e`):**
  * `3a5597a` (`ravioli`): `322` workspaces certified in 19.4 min; **`m = 7` closed completely (`94/94`)**.
  * `25e07dc` (`spencer`, 12 cores @ `nice -n 16`): `246` workspaces certified.
  * `4a7f89e` (MacBook Pro, 6 cores @ `nice -n 16`): `145` workspaces certified.
  * **Scoreboard at `4a7f89e`:** `1,834 / 2,200` (`83.4%`) exact in `Local/` (`25/25` diagonals, `815/925` for $n \le 50$, `994/1,250` for $51 \le n \le 100$; `946/955` for $m \le 10$; `1,182/1,222` for $m \le 13$), `211` `Global/` proofs, `64` manifest blobs, `0` audit violations.
* **Wave 2 discoveries & traps:**
  * All-variable coordinate saturation (`sat_DL_all_y`) cracked 2-block `BalancedStaircase(m, q=m, r=1)` orbits `(8, 65)` (`deg 120`, 5.05 s) and `(9, 82)` (`deg 128`, 5.22 s), confirming $\deg P_\lambda = 2^{m-2}$ (odd $m$) and $2^{m-1} - 2^{(m-2)/2}$ (even $m$) through $m = 9$.
  * Wave 2A (`35` ready closures: `23` `DirectSum` `deg > 256` lifts + `8` soluble `10v..13v` orbits = `12` workspaces) stalled at 11.5 min on `ravioli` due to `target_dps = h_lam0 + 120` forcing >10,000-digit pure-Python `mpmath` Horner loops under the GIL; killed cleanly (`git status` clean, `64` blobs intact) pending a fix before re-running.
  * Wave 2B inventory mapped: `67` remaining `12v..20v` quotient orbits (`81` workspaces) + `7` remaining $m = 8..10,\; r = 1$ staircase CRT targets (`(8, 57)`, `(9, 55/64/73)`, `(10, 71/81/91)`).

## 2026-12-24 — `tjl-pi-pharm` Integration & Documentation Parity
* **Scope:** Benchmark `tjl-pi-pharm`, expand its math software stack via Ansible, harden head-node Slurm RAM, and establish two-tier living documentation + compute-fleet appendix before resuming Wave 2.
* **Verified changes on `tjl-pi-pharm`:**
  * Benchmarked 96-core Slurm burn: `2,115.1 Mops/s` aggregate 60-bit modular ops (`16.38 s`), max `42.8C`, `throttled=0x0` (`24/24`). Measured `~2,200x` small-file latency penalty on `/shared` NFSv4 `sync` (`6.2 files/s`) vs. `/dev/shm` (`13,654 files/s`).
  * Deployed Trixie APT math stack (`libflint-dev` / C-FLINT `3.1.0`, `libgmp-dev`, `libmpfr-dev`, `scipy`, `sympy`, `mpmath`, `gmpy2`, `mpi4py`) via `~/tjl-pharm-ansible/packages.yml` + `/shared/ligocki/venv_rupert` (`python-flint 0.9.0`), verified `24/24` nodes.
  * Lowered `tjl-4B-4GB-001` `slurm_real_memory` from `3600` to `2500` MB via `inventory.ini` + `slurm.yml`, verified `24/24` `IDLE` and `96/96` ranks healthy.
* **Next concrete step:** Synchronize `README.md`, `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`, and `Docs/rupert_master_roadmap.md` to `4a7f89e`, commit/push, refresh the `Generalized Rupert Problem` notebook sources, then execute fixed Wave 2A and Wave 2B.

## 2026-12-25 to 2026-12-27 — Wave 2A/2B Closures (`m = 8, 9` 100% Closed), Split-Field Newton Lifter & `Exploration/` Reorg (`9319e56` .. `943f1e1`)
* **Scope:** Execute fixed Wave 2A (35 pairs) and Wave 2B across `ravioli`, `spencer`, and `tjl-pi-pharm`; close $m = 8, 9$ through $n = 100$; extract high-degree split $P_M(M)$ via two-stage Hensel + half-degree Newton; bank Wave-1 CRT shards on `(10, 81)` & `(14, 85)` plus RUR-CRT on $m = 17..25$; reorganize `Exploration/` and refresh living docs.
* **Scoreboard (+69 exact pairs -> `1,903 / 2,200` = `86.50%`; `64 -> 135` blobs, `25.28 GiB`; `0` audit violations):**
  * `9319e56`: Wave 2A closed 35 pairs (33 new blobs -> `1,869 / 2,200`) after migrating Horner checks to C-FLINT/Arb.
  * `dcb6fa9`..`14edf21`: Pure-FLINT w-chain / Leaf2Staircase / PureL2Stair+K3 & signed s-chain CRT closed **`m = 8` 100% (93/93)** via `(8, 57)` (deg 8,128), `(9, 64)` (deg 16,639), split `(9, 55)`, `(10, 71)`, `(11, 89)`, `(13, 79)`, and `(12, 61)` (deg 17,408, leaving only `(12, 13)` in $m=12$ without full CRT).
  * `41a592d`..`980bad7`: Closed 17 pairs across $m = 11..25$ via short-chain FLINT CRT and saturated `msolve` RUR-CRT (`(11, 61)`, `(13, 55/66/68/72/92/93)`, `(14, 47/99)`, `(16, 97)`, `(17, 56)` split, `(20, 69/89)`, `(23, 55)`, `(24, 59/83)`, `(25, 89)`).
  * `3a80102`: Two-stage Hensel sign-ID + half-degree Newton lifter proved $E(k)^2 - k O(k)^2 = P_\lambda(k)$ over $\mathbb{Z}[k]$ for `(14, 57)` (deg 11,648), `(13, 27)` (deg 26,096, lifting $m \le 13, n \le 50$ to 555/559 = 99.28%), and `(9, 73)` (deg 32,768, **closing `m = 9` 100% at 92/92**; all $m = 1..9$ now 864/864 closed).
  * `943f1e1`: RUR-CRT closed `(23, 79)` (474 primes, deg 1,984 non-split via Hensel $k=7 \pmod{41}$ -> `1,903 / 2,200`, 135 blobs).
* **Banked Wave-1 shards & cleanup:** `(10, 81)` banked 2,208 primes on `tjl-pi-pharm` (6.3 GB certified scratch reclaimed); `(14, 85)` banked 2,160 primes on `ravioli` with `idx=0` converged 2/2 (135/135 blobs mirrored, 2.59 GB reclaimed); `(17, 58/75)` (342 primes) & `(25, 61/86)` (438 primes) checkpointed on `spencer` (7.87 GB ignored clutter reclaimed).
* **Reorganization & traps fixed:** Modularized `Exploration/` (53 -> 17 root files) into `Solvers/` (+ `Codim1/`), `GlobalProofs/`, `Tools/` (+ portable `plot_rupert_status_map.py`), and `Archive/`; handled Python 3.14 `forkserver` worker initialization and equation-verified `msolve -P 2` RUR extraction.
