# Generalized Prince Rupert Problem — Flat Symbolic & Certified Global Framework

A self-contained, flat-directory Python framework and LaTeX/PDF proof suite for discovering, algebraically solving, invariant-auditing, and globally certifying optimal embeddings of an $m$-dimensional hypercube inside an $n$-dimensional unit hypercube.

## Problem Formulation

The Generalized Prince Rupert constant $f(m, n)$ is the maximum side length of an $m$-cube that fits inside $[0, 1]^n$. Equivalently, over the Stiefel manifold $V_m(\mathbb{R}^n) = \{U \in \mathbb{R}^{n \times m} : U^T U = I_m\}$,

$$
M^*(m, n) = \min_{U \in V_m(\mathbb{R}^n)} \max_{1 \le i \le n} \Vert u_i \Vert_1,
\qquad
f(m, n) = \frac{1}{M^*(m, n)},
\qquad
\lambda^*(m, n) = f(m, n)^2 = \frac{1}{(M^*)^2}.
$$

Normalizing $\hat{U} = U / M$ turns the problem into maximizing $\lambda$ subject to $\hat{U}^T \hat{U} = \lambda I_m$ and $\Vert \hat{u}_i \Vert_1 \le 1$ for all $i \in \{1, \dots, n\}$. Every pipeline stage runs with **zero symmetry assumptions** (`symmetry_reduced = false`), enforces strict epistemic separation between local (`EXACT_LOCAL_CERTIFIED` / `NUMERICAL_ONLY` / `CONJECTURED_PSLQ`) and global (`EXACT_GLOBAL_PROVEN`) certificates, and serializes exact polynomial coefficients as base-10 strings (`coeffs_asc`).

## Repository Layout & Epistemic Conventions

All active executable `.py` scripts live flat at the repository root (marked `chmod +x` and invoked directly via `#!/usr/bin/env python3`), while outputs and documentation are separated into four capitalized directories so rigorous global proofs and empirical exploration never mix:

| Directory | Purpose & Epistemic Scope |
| ----- | ----- |
| `Global/` | **Machine-verified global optimality proofs only (`EXACT_GLOBAL_PROVEN`).** Contains $109$ `Global/rupert_MMM_NNN/` proof workspaces (audited via `verify_certs.py Global`) and `Global/m3_126_cores/` (holding the audited all-$n$ $m = 3$ closure certificate `cert_m3_126_cores.json`, `cert_m3_126_pass1.json`, and audit logs). |
| `Local/` | **Empirical Layer 1 discovery & 100-dps local certification (`EXACT_LOCAL_CERTIFIED` / `NUMERICAL_ONLY`).** Contains all **322 / 322** completed `Local/rupert_MMM_NNN/` workspaces for $1 \le m \le 7, m < n \le 50$, sweep roll-ups (`survey_mMMM_NSTART_NEND.{txt,json}`), and invariant audit reports (`audit_m1_to_m7_n50_clean.txt`). Never treated as global proofs except for trivial $m \mid n$ Trace Identity closure. |
| `Docs/` | Complete LaTeX/PDF proof suite (Milestones 1–4, $m = 1, 2, 3$ proofs), the consolidated **$m = 1 \dots 7, n \le 50$ Family Atlas (`rupert_m1_to_m7_atlas.{md,tex,pdf}`)**, and analytical notes. |
| `Archive/` | Historical scratch runs, superseded one-off diagnostics, and archived logs. |

Every per-dimension workspace embeds the zero-padded three-digit identifier `MMM_NNN` (e.g., `rupert_007_050/`).

## Framework Architecture

### Layer 1 — Local Discovery, Exact Algebra & 100-dps Certification (Any $m \le n$)

| Script | Responsibility |
| ----- | ----- |
| `find_opt.py` | Multi-start epigraph SLSQP on $V_m(\mathbb{R}^n)$ with analytical Jacobians, compact SVD Stiefel projection, and $B_n \times B_m$ clustering. |
| `build_ideal.py` | Extracts active rows $\mathcal{I}$, inactive rows $\mathcal{J}$, zeros $\mathcal{Z}$, and signs $\sigma$ without assuming symmetries; classifies rigid vertex vs. KKT; performs canonical linear $\ell_1$ elimination. |
| `eliminate.py` | Computes exact primitive $\mathbb{Q}$-irreducible minimal polynomials $P_\lambda(k)$ and $P_M(M)$ via `msolve`, `sympy`, `wolframscript`, or explicitly flagged `pslq`. Includes factored-RUR Krylov recovery in $\mathbb{Q}[t]/(f(t))$ and an exact zero-assumption Rabinowitsch saturation ladder ($M \neq 0$, pure-column decoupling, and binomial collapse) to strip positive-dimensional boundary curves. |
| `certify.py` | Polishes $U^*$ in `mpmath` via twice-orthogonalized MGS-QR Gauss-Newton, verifies Stiefel/$\ell_1$/minimal-polynomial residuals, solves the unassumed Theorem 1 KKT system, and certifies Theorem 3(1) Regime A sharpness or SONC/SOSC. |
| `survey_local.py` | Parameterized Layer 1 driver (`find_opt.py` $\to$ `build_ideal.py` $\to$ `eliminate.py` $\to$ `certify.py`) with `--adaptive` incremental batching, automatic Lemma 1 forward peeling-floor escalation, ruggedness detection, and resumable per-case workspaces under `Local/`. |

### Layer 2 — Zero-Empirical-Data Global Optimality Proofs (`Global/`)

| Script | Responsibility |
| ----- | ----- |
| `enum_strata.py` | Enumerates all canonical sign strata modulo $B_n \times B_m$ using exact sign-orthogonality, subset-support bounds, and Universal Theorem B ($\vert\mathcal{J}\vert = 0$ for all $m \le 3$). |
| `solve_stratum.py` | Symbolic per-stratum solver (`PRIMAL_VERTEX` $\to$ $M \neq 0$ saturation $\to$ `PRIMAL_DUAL_KKT`) with exact `Fraction` box filtering (`msolve` / `sympy`), exact `EXCLUDED_TRACE_IDENTITY` closure for all $m \mid n$, and exact $6$-variable Theorem 1 KKT Case A collapse for $m = 2$, odd $n$. |
| `select_global.py` | Aggregates per-stratum symbolic outputs, audits `EXCLUDED_TRACE_IDENTITY`, prunes suboptimal boxes in exact rational arithmetic, pipes winners through `eliminate.py` and `certify.py`, and enforces strict zero-blocker epistemic gating. |
| `path_a_iv.py` | Audited Path A v5.1 outward-rounded IEEE-754 5D $\Gamma$-space interval exclusion engine (NumPy only) with monotone Branch $\{+, -, 0\}$ enclosures, $10$ directional Stiefel identities, collective column-deficit sum bounds $S_k$, and batch-vectorized corner refutation. |
| `prove_m3_path_a.py` | Hardened $3$-stage global prover for $m = 3$ (Stage A exact `Fraction` vertex solving + zero-prior `msolve` elimination + $140$-dps witness polishing; Stage B Path A v5.1 or Trace Identity; Stage C exact `Fraction` generic `msolve` + degenerate Path A). |
| `run_global.py` | Unified resumable driver (`--engine {auto,symbolic,path_a}`) with fast `m | n` Trace Identity closure and `ProcessPoolExecutor` in-process stratum solving. |
| `finish_stage_c.py` | Resumes and audits only unresolved degenerate Stage C checks in place. |
| `verify_certs.py` | Zero-internal-import independent auditor re-verifying manifest SHA-256, `SymPy` irreducibility, exact `Fraction` root isolation and separation, and $140$-dps `mpmath` KKT witness residuals directly from disk. |

### Layer 3 — All-$n$ ($m = 3$) Closure & Multi-Core Auditing / Campaign Tools

| Script | Responsibility |
| ----- | ----- |
| `gen_126_cores.py` | Enumerates the exact $126$ residual $B_2$-canonical irreducible cores for $m = 3$, $q \in \{5, 6, 7\}$, verifies SHA-256 digests and exact `Fraction` cutoffs, and runs Pass 1 ($\Gamma$-space Path A v5.1: $122 / 126$ in $57.15\text{ s}$). |
| `close_126_cores.py` | Independently audits Pass 1 and closes the remaining $4$ all-$T_3$ survivors via outward-rounded interval branch-and-bound in normalized inverse-dual $B = \Gamma^{-1}$ space in $0.31\text{ s}$, emitting `Global/m3_126_cores/cert_m3_126_cores.json` (`EXACT_126_CORES_PROVEN`). |
| `audit_table.py` | 220-digit `Decimal` invariant auditor (`[I1]` $n$-monotonicity, `[I2]` floor/trace, `[I3]` forward & reverse peeling, `[I4]` direct-sum floor, `[I5]` analytic witnesses) and forensic cross-source comparator (`ResultsCombinedOrig.txt` vs. `Local/` & `Global/`). |
| `inspect_rupert.py` | Fast read-only structural inspector printing 50-digit $\lambda$/$\Delta$, rational-hit detection, pure-row deficits $d_k = q - p_k$, grouped normalized mixed-row orbits, and top `find_opt.py` cluster spectra. |
| `export_audited_table.py` | Zero-dependency exporter generating 50-digit `ResultsAudited_m1_to_m7_n50.{txt,tsv}` master tables with strict epistemic provenance tags directly from `Global/` and `Local/`. |
| `run_m7_ubuntu.py` & `run_ext_n50_ubuntu.py` | Multi-core Ubuntu AMD campaign schedulers with full single-thread BLAS/OpenMP/BLIS pinning, predecessor anchor checks, and concurrent core-budget backfilling. |
| `certify_m7_cleanup.py` | Exact 60-dps analytic crystal constructor (Double-Hub and Balanced Staircase partitions) piping into the full unreduced `build_ideal.py` $\to$ `certify.py --dps 100` verifier with automatic backups. |

## Mathematical Proof & Atlas Suite (`Docs/`)

| Document | Scope & Main Results |
| ----- | ----- |
| `generalized_rupert_m1.tex` | Complete all-$n$ ($n \ge 1$) proof for $m = 1$: $\lambda^*(1, n) = n$. |
| `generalized_rupert_m2.tex` | Complete all-$n$ ($n \ge 2$) proof for $m = 2$: $\lambda^*(2, 2q) = q$ and $\lambda^*(2, 2q + 1) = q + \frac{1}{8}$. |
| `rupert_m3_summary.tex` | Summary of the $12$ independently audited finite-base global proofs for $m = 3$, $3 \le n \le 14$ ($484{,}342$ strata). |
| `m3_milestone1_peeling_finiteness.tex` | Exact Pure-Row Peeling, Dominant-Bin Partition, Theorem C (all $m, n$), and moment-fiber caps proving $\lambda^*(3, n) = \lambda^*(3, n - 3) + 1$ for all $n \ge 63$. |
| `m3_milestone2a_rank1_rank3.tex` | Theorem 1 KKT framework, unconditional elimination of $\operatorname{rank}(\Gamma) = 1$, and $\operatorname{rank}(\Gamma) = 3$ core bounds ($q \le 7$ generic, $q \le 4$ pair-degenerate). |
| `m3_milestone2b_rank2_synthesis.tex` | Endpoint-Pair 1D Moment-Fiber Lemma, $\operatorname{rank}(\Gamma) = 2$ core bound ($q \le 6$), global pair non-degeneracy for $q \ge 5$, and sharp peeling cutoff $n \ge 24$. |
| `m3_milestone3_residual_reduction.tex` | Complete analytic elimination of $\operatorname{rank}(\Gamma) = 2$ for all $q \ge 5$, reducing all-$n$ $m = 3$ crystallization to exactly $126$ generic $\operatorname{rank}(\Gamma) = 3$ cores. |
| `m3_milestone4_unified_theorem.tex` | **Unconditional all-$n$ ($n \ge 3$) classification theorem for $m = 3$**, closed-form KKT & Regime A sharpness proofs, exact $P_M(M)$ degree-collapse classification ($n \in \{10, 47, 127\}$), normalized $B$-space polytope reduction, and audited `126/126` ledger. |
| `rupert_m1_to_m7_atlas.{md,tex}` | **Consolidated Tree of Knowledge & Complete Audited Family Atlas ($1 \le m \le 7, m < n \le 50$, 322/322 cases, 0 invariant violations)** covering all eight structural laws, exact minimal polynomials, $m = 7$ quartic trees, the exact rational odd-$(m, 2m - 2)$ family, and the 15-for-15 Balanced Staircase-Partition Law. |

## Current Verified Milestones

### 1. Unconditional All-$n$ Global Proofs ($m = 1, 2, 3$ & All $m \mid n$)

* **$m = 1$ (all $n \ge 1$):** $\lambda^*(1, n) = n$ (independently verified in `Global/` for $2 \le n \le 50$).
* **$m = 2$ (all $n = 2q + r \ge 2$):** $\lambda^*(2, 2q) = q$ and $\lambda^*(2, 2q + 1) = q + \frac{1}{8}$ (independently verified in `Global/` for $3 \le n \le 50$).
* **$m = 3$ (all $n = 3q + r \ge 3$):** Unconditionally proven globally across all $n \ge 3$: $\lambda^*(3, 3q) = q$; frustrated optima at $(3, 4)$ ($\deg 4$) and $(3, 7)$ ($\deg 8$); crystallized $\lambda^*(3, 3q + 1) = q + 15 - 4\sqrt{14}$ ($q \ge 3$, $\deg P_M = 2$ iff $n \in \{10, 127\}$) and $\lambda^*(3, 3q + 2) = q + 10 - 4\sqrt{6}$ ($q \ge 1$, $\deg P_M = 2$ iff $n = 47$). Backed by $12$ audited finite-base certificates ($3 \le n \le 14$, $484{,}342$ strata) and `Global/m3_126_cores/cert_m3_126_cores.json` (`126/126` `EXACT_126_CORES_PROVEN`).

### 2. Complete Audited Frontier ($1 \le m \le 7,\; m < n \le 50$ — 322 / 322 Clean)

* **Coverage & Geometry:** All **322 / 322** cases completed in `Local/`, **100%** all-active ($\vert\mathcal{J}\vert = 0$) and certified `REGIME_A_SHARP_VERTEX` at $100$ decimal digits with zero symmetry assumptions.
* **Invariant Audit & Historical Comparison:** **0** invariant violations across `[I1]`–`[I5]` in `Local/` (322), `Global/` (109), and `Merged` (505), eliminating all $17$ historical violations in `ResultsCombinedOrig.txt` with a **29–0** win record across $320$ overlapping pairs ($19$ genuinely new higher basins + $10$ double-precision kink-stall fixes, plus the new `(7, 50)` balanced `(3, 3)` record).
* **Key Higher-Dimensional Discoveries:**
  * **Rational Scale-Invariance:** 100% composite direct-sum decoupling across all $m = 4, 6$ non-coprime cases (even in frustrated regimes).
  * **Low-Degree Crystallization ($\deg P_\Delta \le 4$ for all $m \le 7$):** Universal Hub-Stars $K_{1, m - 1}$ ($\deg 2$ at $r = m - 1$ for $q \ge 1$ and $r = 1$ for $q \ge 2m - 3$), $m = 5$ Path-$P_5$ quartics ($r = 2, 3$), Universal $k$-Leg Spider $S(2, \dots, 2)$ ($m = 2k + 1, r = k, q \ge 3$), and $m = 7$ Double-Hub / Spider $S(2, 2, 2)$ dual quartic trees ($r = 2, 3, 4, 5$).
  * **Exact Rational Infinite Family:** Odd $(m, 2m - 2)$ quadratic family turning exact rational whenever $m = s^2 + s + 1$ (`(7, 12)` $\to \lambda = 98/81$ verified to 50 digits; `(13, 24)` $\to 162/121$).
  * **Universal Balanced Staircase-Partition Law:** Strict convexity of $M(s) = \sqrt{2} + \sum_{r=2}^s 2\sqrt{r/(r+1)}$ matches **15 / 15** $r = 1$ upper-frustrated cases ($m - 1 \le q \le 2m - 3$, $m = 3 \dots 7$), including new certified records at `(6, 37)`, `(6, 49)`, `(7, 43)`, and `(7, 50)`.

## Dependencies & Quick Start (`tcsh`)

**Requirements:** Python 3.10+, `numpy`, `scipy`, `sympy`, `mpmath`, and [`msolve`](https://msolve.lip6.fr/) on `PATH`. All root `.py` scripts are executable (`chmod +x *.py`).

```tcsh
# 1. Independent readback verification of all global certificates in Global/
verify_certs.py Global

# 2. Full invariant & cross-source audit across all 322 cases (m = 1..7, n <= 50)
audit_table.py --results ResultsCombinedOrig.txt --local-dir Local --global-dir Global \
  --m 1 2 3 4 5 6 7 --show-families 3 4 5 6 7 --out-txt Local/audit_m1_to_m7_n50_clean.txt

# 3. Export 50-digit audited master tables (txt + metadata tsv)
export_audited_table.py --local-dir Local --global-dir Global --m-max 7 --n-max 50 \
  --out-txt ResultsAudited_m1_to_m7_n50.txt --out-tsv ResultsAudited_m1_to_m7_n50.tsv

# 4. Inspect 50-digit structure, deficits, and find_opt clusters for any workspace
inspect_rupert.py Local/rupert_007_012 Local/rupert_007_023 Local/rupert_007_050

# 5. Adaptive Layer 1 local discovery & certification sweep -> Local/
survey_local.py 5 31 36 --step 5 --base-dir Local --adaptive --restarts-max 3200 \
  --workers 8 --threads 8 --elim-timeout 120 |& tee Local/survey_005_r1.log

# 6. Reproduce global proof or 126-core all-n m=3 closure -> Global/
run_global.py 3 10 --base-dir Global --workers 8 --stratum-timeout 30
gen_126_cores.py --workers 8 --timeout 30 --out Global/m3_126_cores/cert_m3_126_pass1.json
close_126_cores.py --in Global/m3_126_cores/cert_m3_126_pass1.json --out Global/m3_126_cores/cert_m3_126_cores.json
```