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
