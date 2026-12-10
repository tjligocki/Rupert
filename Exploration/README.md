# Generalized Prince Rupert Problem — Flat Symbolic & Certified Global Framework

A self-contained, flat-directory Python framework and LaTeX/PDF proof suite for discovering, algebraically solving, invariant-auditing, and certifying optimal embeddings of an $m$-dimensional hypercube inside an $n$-dimensional unit hypercube.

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

All active executable `.py` scripts live flat in `Symbolic/` (marked `chmod +x` and invoked directly via `#!/usr/bin/env python3`), while outputs and documentation are separated into four capitalized directories so rigorous global proofs and empirical exploration never mix:

| Directory | Purpose & Epistemic Scope |
| ----- | ----- |
| `Global/` | **Machine-verified global optimality proofs only (`EXACT_GLOBAL_PROVEN`).** Contains $109$ `Global/rupert_MMM_NNN/` proof workspaces (audited via `verify_certs.py Global`) and `Global/m3_126_cores/` (holding the audited all-$n$ $m = 3$ closure certificate `cert_m3_126_cores.json`, `cert_m3_126_pass1.json`, and audit logs). |
| `Local/` | **Complete $100$-dps unreduced local certification archive (`EXACT_GLOBAL_PROVEN` / `EXACT_LOCAL_CERTIFIED` / `NUMERICAL_ONLY`).** Contains all **925 / 925** completed `Local/rupert_MMM_NNN/` workspaces for $1 \le m \le 25,\; m < n \le 50$, the machine-readable archival summary (`rupert_m1_to_m25_n50_archival.csv`), and the finalized `0`-violation audit report (`audit_m1_to_m25_n50_complete.txt`). Never treated as global proofs except for trivial $m \mid n$ Trace Identity closure. |
| `Docs/` | Complete LaTeX/PDF proof suite (Milestones 1–4, $m = 1, 2, 3$ proofs), the **$m = 1 \dots 7,\; n \le 50$ Family Atlas** (`rupert_m1_to_m7_atlas.{md,tex,pdf}`), the **925-pair Archival Tables & PDF** (`rupert_m1_to_m25_n50_tables.{tex,pdf}` + `Docs/tables/`), the research handoff brief (`rupert_project_handoff_brief.md`), and the strategic roadmap (`rupert_master_roadmap.md`). |
| `Archive/` | Historical scratch runs, superseded one-off diagnostics, and archived logs (gitignored). |

Every per-dimension workspace embeds the zero-padded three-digit identifier `MMM_NNN` (e.g., `rupert_025_050/`).

## Framework Architecture

### Layer 1 — Local Discovery, Exact Algebra & 100-dps Certification (Any $m \le n$)

| Script | Responsibility |
| ----- | ----- |
| `find_opt.py` | Two-phase optimizer on $V_m(\mathbb{R}^n)$: $O(n m^2)$ Riemannian smooth-max L-BFGS with polar retraction and $(\beta, \varepsilon)$ homotopy, followed by dimensionless $r_{\mathrm{tr}}$-scaled split-variable Tangent-SLP in HiGHS with quadratic Newton-SLP Stiefel feasibility restoration and $B_n \times B_m$ clustering. |
| `build_ideal.py` | Extracts active rows $\mathcal{I}$, inactive rows $\mathcal{J}$, zeros $\mathcal{Z}$, and signs $\sigma$ without assuming symmetries; accepts exact 130-digit `U_str` seeds to preserve tiny-$\Delta$ active sets without float64 truncation; classifies rigid vertex vs. KKT; performs canonical linear $\ell_1$ elimination. |
| `eliminate.py` | Computes exact primitive $\mathbb{Q}$-irreducible minimal polynomials $P_\lambda(k)$ and $P_M(M)$ via `msolve`, `sympy`, `wolframscript`, or explicitly flagged `pslq`. Includes factored-RUR Krylov recovery in $\mathbb{Q}[t]/(f(t))$ and an exact zero-assumption Rabinowitsch saturation ladder. |
| `certify.py` | Polishes $U^*$ in `mpmath` via twice-orthogonalized MGS-QR Gauss-Newton, verifies Stiefel/$\ell_1$/minimal-polynomial residuals, solves the unassumed Theorem 1 KKT system via a three-tier arbitrary-precision solver (block-diagonal decomposition $\to$ $\mu_i$-normalized zero-column LP $\to$ exact-nullspace complete-pivoting RREF $\mu_i$-normalized LP), and certifies Theorem 3(1) Regime A sharpness via reduced-space critical-cone RRQR. |
| `survey_local.py` | Parameterized Layer 1 driver (`find_opt.py` $\to$ `build_ideal.py` $\to$ `eliminate.py` $\to$ `certify.py`) with `--adaptive` incremental batching, automatic Lemma 1 forward peeling-floor escalation, and resumable per-case workspaces under `Local/`. |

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

### Layer 3 — Analytic Crystal Constructors, All-$n$ Closure, Auditing & Tables

| Script | Responsibility |
| ----- | ----- |
| `seed_crystals.py` | Deterministic arbitrary-precision constructor for fifteen universal analytic crystal families (`Pure`, `HubStar`, `InvHubStar`, `Spider`, `InvSpider`, `DoubleHub`, `InvDoubleHub`, `Odd2m2`, `BalancedStaircase`, `Codim1Staircase`, `MultiBranchStaircase`, `BinaryDeficitTree`, `PenultStarOfHubs`, `PenultQuadW4`, `StarOfHubs`) plus composite `DirectSum` lifts, emitting up to 130-digit `U_str` seeds piped through unreduced `build_ideal.py` $\to$ `certify.py --dps 100`. |
| `star_hub_families.py` | Shared arbitrary-precision solver and `[I5]` witness module for `PenultStarOfHubs(t, s)`, `PenultQuadW4(k)`, and `StarOfHubs(t, s)`, unifying `(3, 7)` with balanced $q = 2$ penultimate compressions and $q \ge 3$ multi-hub bridge trees. |
| `q2_r1_trees.py` | Standalone exact rank-1 Gram-deficit ($I - U^T U = w w^T$) binary merge tree solver (`BinaryDeficitTree`) over atomic blocks $\{P_2, P_1, P_0, K_2, K_3, K_4\}$ for the $(m, 2m+1)$ ladder ($m \ge 6$). |
| `gen_126_cores.py` & `close_126_cores.py` | Enumerates and closes the exact $126$ residual $B_2$-canonical irreducible cores for $m = 3$, $q \in \{5, 6, 7\}$ (Pass 1 $\Gamma$-space Path A v5.1: $122/126$; Pass 2 inverse-dual $B = \Gamma^{-1}$ interval B&B: $4/4$ in $0.31\text{ s}$), emitting `Global/m3_126_cores/cert_m3_126_cores.json` (`EXACT_126_CORES_PROVEN`). |
| `audit_table.py` | 220-digit `Decimal` invariant auditor (`[I1]` $n$-monotonicity, `[I2]` floor/trace, `[I3]` forward & reverse peeling, `[I4]` direct-sum floor, `[I5]` analytic witnesses) and forensic cross-source comparator (`ResultsCombinedOrig.txt` vs. `Local/` & `Global/`). |
| `run_m8_to_m25_ubuntu.py` | Multi-core AMD EPYC (`spencer`) Phase C campaign scheduler with single-thread BLAS/OpenMP pinning, live Lemma 1 peeling floors, automatic `DirectSum` lifts, and post-wave `audit_table.py` verification. |
| `generate_tables.py` | Builds four modular, `\input`-ready LaTeX tables (`Docs/tables/*.tex`) and the compilable 17-page archival catalog (`Docs/rupert_m1_to_m25_n50_tables.{tex,pdf}`) directly from `Local/rupert_m1_to_m25_n50_archival.csv` using exact `Decimal` arithmetic. |
| `inspect_rupert.py` & `export_audited_table.py` | Fast read-only structural inspector (50-digit $\lambda$/$\Delta$, deficits, mixed-row orbits, cluster spectra) and 50-digit master table exporter. |

## Mathematical Proof, Atlas & Table Suite (`Docs/`)

| Document | Scope & Main Results |
| ----- | ----- |
| `generalized_rupert_m1.{tex,pdf}` | Complete all-$n$ ($n \ge 1$) proof for $m = 1$: $\lambda^*(1, n) = n$. |
| `generalized_rupert_m2.{tex,pdf}` | Complete all-$n$ ($n \ge 2$) proof for $m = 2$: $\lambda^*(2, 2q) = q$ and $\lambda^*(2, 2q + 1) = q + \frac{1}{8}$. |
| `rupert_m3_summary.{tex,pdf}` | Summary of the $12$ independently audited finite-base global proofs for $m = 3$, $3 \le n \le 14$ ($484{,}342$ strata). |
| `m3_milestone1_peeling_finiteness.{tex,pdf}` | Exact Pure-Row Peeling, Dominant-Bin Partition, Theorem C (all $m, n$), and moment-fiber caps proving $\lambda^*(3, n) = \lambda^*(3, n - 3) + 1$ for all $n \ge 63$. |
| `m3_milestone2a_rank1_rank3.{tex,pdf}` | Theorem 1 KKT framework, unconditional elimination of $\operatorname{rank}(\Gamma) = 1$, and $\operatorname{rank}(\Gamma) = 3$ core bounds ($q \le 7$ generic, $q \le 4$ pair-degenerate). |
| `m3_milestone2b_rank2_synthesis.{tex,pdf}` | Endpoint-Pair 1D Moment-Fiber Lemma, $\operatorname{rank}(\Gamma) = 2$ core bound ($q \le 6$), global pair non-degeneracy for $q \ge 5$, and sharp peeling cutoff $n \ge 24$. |
| `m3_milestone3_residual_reduction.{tex,pdf}` | Complete analytic elimination of $\operatorname{rank}(\Gamma) = 2$ for all $q \ge 5$, reducing all-$n$ $m = 3$ crystallization to exactly $126$ generic $\operatorname{rank}(\Gamma) = 3$ cores. |
| `m3_milestone4_unified_theorem.{tex,pdf}` | **Unconditional all-$n$ ($n \ge 3$) classification theorem for $m = 3$**, closed-form KKT & Regime A sharpness proofs, exact $P_M(M)$ degree-collapse classification ($n \in \{10, 47, 127\}$), normalized $B$-space polytope reduction, and audited `126/126` ledger. |
| `rupert_m1_to_m7_atlas.{md,tex,pdf}` | Consolidated Tree of Knowledge & Audited Family Atlas for $1 \le m \le 7,\; m < n \le 50$ (`322 / 322` cases, exact minimal polynomials, $m = 7$ quartic trees, Balanced Staircase-Partition Law). |
| `rupert_m1_to_m25_n50_tables.{tex,pdf}` | **Manuscript-ready 17-page archival tables** (plus modular `Docs/tables/*.tex`) covering all **925 / 925** certified pairs for $1 \le m \le 25,\; m < n \le 50$, per-dimension rollups, and the $(m, 2m+1)$ `BinaryDeficitTree` ladder. |
| `rupert_project_handoff_brief.md` | Self-contained research state & manuscript drafting handoff brief reflecting the finalized 925-pair baseline. |
| `rupert_master_roadmap.md` & `m4_feasibility_assessment.md` | Strategic roadmap (Phases A–C complete; Phases D–E active) and rigorous $m = 4$ global feasibility analysis. |

## Current Verified Milestones

### 1. Unconditional All-$n$ Global Proofs ($m = 1, 2, 3$ & All $m \mid n$)

* **$m = 1$ (all $n \ge 1$):** $\lambda^*(1, n) = n$ (independently verified in `Global/` for $2 \le n \le 50$).
* **$m = 2$ (all $n = 2q + r \ge 2$):** $\lambda^*(2, 2q) = q$ and $\lambda^*(2, 2q + 1) = q + \frac{1}{8}$ (independently verified in `Global/` for $3 \le n \le 50$).
* **$m = 3$ (all $n = 3q + r \ge 3$):** Unconditionally proven globally across all $n \ge 3$: $\lambda^*(3, 3q) = q$; frustrated optima at $(3, 4)$ ($\deg 4$) and $(3, 7)$ ($\deg 8$); crystallized $\lambda^*(3, 3q + 1) = q + 15 - 4\sqrt{14}$ ($q \ge 3$, $\deg P_M = 2$ iff $n \in \{10, 127\}$) and $\lambda^*(3, 3q + 2) = q + 10 - 4\sqrt{6}$ ($q \ge 1$, $\deg P_M = 2$ iff $n = 47$). Backed by $12$ audited finite-base certificates ($3 \le n \le 14$, $484{,}342$ strata) and `Global/m3_126_cores/cert_m3_126_cores.json` (`126/126` `EXACT_126_CORES_PROVEN`).

### 2. Complete Certified Archival Dataset ($1 \le m \le 25,\; m < n \le 50$ — 925 / 925 Clean)

* **Coverage & Certification:** All **925 / 925** pairs in $1 \le m \le 25,\; m < n \le 50$ are certified in `Local/` at uniform `100`-dps working precision with zero symmetry assumptions (`local_optimality_certified = True`, **925 / 925** `REGIME_A_SHARP_VERTEX`, `0` primal / Theorem A / Theorem 1 KKT / SONC / SOSC failures).
* **Epistemic Status & Residuals:** `121` `EXACT_GLOBAL_PROVEN`, `185` `EXACT_LOCAL_CERTIFIED`, and `619` `NUMERICAL_ONLY` (`306 / 925` carry exact minimal polynomials `poly_lambda` and `elim_*.json`, covering `306 / 322` pairs in $m \le 7$ and 100% of all `246` $r \ne 1$ pairs). Worst Stiefel residual is `9.948e-116` at `(17, 28)`, worst KKT equality residual is `4.889e-146` at `(24, 49)`, and smallest active row multiplier is $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)`.
* **Invariant Audit & Historical Benchmark (`Local/audit_m1_to_m25_n50_complete.txt`):** **0** invariant violations across `[I1]`–`[I5]` in `Local/` (`925`), `Global/` (`109`), and `Merged` (`950`), eliminating all `135` historical violations in `ResultsCombinedOrig.txt` (`791` entries). Across `767` overlapping pairs (`|dl| > 1e-8`), `Local/`/`Global/` achieves a **197–0** strict win record (gains up to $\Delta\lambda = +6.134 \times 10^{-3}$ at `(15, 39)`), `570` ties within `1e-8` (max sub-threshold `|dl| = 7.273e-9`), `0` regressions, plus `158` net-new pairs.
* **Key Structural Discoveries Across $m \le 25$:**
  * **Rational Scale-Invariance (`[I4]`):** Zero counterexamples across all `950` merged entries (`composite > reduced sub-block: 0`), strongly supporting $f(cm, cn) = f(m, n)$.
  * **Universal Analytic Families:** Fifteen exact infinite families (`Pure`, `HubStar`, `InvHubStar`, `Spider`, `InvSpider`, `DoubleHub`, `InvDoubleHub`, `Odd2m2`, `BalancedStaircase`, `Codim1Staircase`, `MultiBranchStaircase`, `BinaryDeficitTree`, `PenultStarOfHubs`, `PenultQuadW4`, and `StarOfHubs`) plus composite `DirectSum` lifts.
  * **Exact `BinaryDeficitTree` ($q = 2, r = 1$) Ladder:** Atomic 4-column block $K_4(P_2, P_1)$ matches `(16, 33)` to 50 digits (`3.38e-50`), upgrades `(17, 35)` and `(18, 37)`, and certifies `(19, 39)`–`(24, 49)` at 100 dps ($\Delta \approx 1.496 \times 10^{-7} \to 1.747 \times 10^{-8}$, step decay $\approx 1.50\text{--}1.60\times$).
  * **Exact Rational Families:** `HubStar` turns exact rational whenever $2m = s^2$ (e.g. `(18, 35) = 49/32`); `Odd2m2` turns exact rational whenever $m = s^2 + s + 1$ (e.g. `(7, 12) = 98/81`, `(13, 24) = 162/121`, `(21, 40) = 242/169`).

## Dependencies & Quick Start (`tcsh`)

**Requirements:** Python 3.10+, `numpy`, `scipy`, `sympy`, `mpmath`, and [`msolve`](https://msolve.lip6.fr/) on `PATH` (plus `pdflatex` to rebuild PDFs in `Docs/`). All root `.py` scripts are executable (`chmod +x *.py`).

```tcsh
# 1. Independent readback verification of all global certificates in Global/
verify_certs.py Global

# 2. Full invariant & cross-source audit across all 925 pairs (1 <= m <= 25, m < n <= 50)
audit_table.py --m-range 1 25 --n-max 50 --results ResultsCombinedOrig.txt \
  --out-txt Local/audit_m1_to_m25_n50_complete.txt

# 3. Regenerate modular LaTeX tables and 17-page archival PDF from the 925-pair CSV
generate_tables.py && ( cd Docs && pdflatex rupert_m1_to_m25_n50_tables.tex && pdflatex rupert_m1_to_m25_n50_tables.tex )

# 4. Construct and certify analytic crystal seeds at 100 dps (dry-run or install)
seed_crystals.py --workers 4 --dps 100 18_37 19_39 24_49

# 5. Inspect 50-digit structure, deficits, and find_opt clusters for any workspace
inspect_rupert.py Local/rupert_016_033 Local/rupert_019_039 Local/rupert_025_026

# 6. Reproduce global proof or 126-core all-n m=3 closure -> Global/
run_global.py 3 10 --base-dir Global --workers 8 --stratum-timeout 30
gen_126_cores.py --workers 8 --timeout 30 --out Global/m3_126_cores/cert_m3_126_pass1.json
close_126_cores.py --in Global/m3_126_cores/cert_m3_126_pass1.json --out Global/m3_126_cores/cert_m3_126_cores.json
```
