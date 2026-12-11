# Generalized Prince Rupert Problem: Strategic Master Plan ($m \le 25$, Theory, and Two Papers)

*Updated December 11, 2026: **Phases A, B, and C are complete**, and the consolidated exact minimal polynomial archive now stands at **`803 / 925` (`86.8%`, `290` unique $P_\Delta$)** across $1 \le m \le 25,\; m < n \le 50$ — including **100% closure for $m \le 8$ (`364 / 364`)**, **`546 / 559` (`97.7%`) for $m \le 13$**, and **`257 / 366` (`70.2%`) for $m > 13$** (archived as a frozen checkpoint for $m > 13$). Active work now centers on closing the remaining `13` algebraic pairs in $m \le 13$, **Phase D (Theory & Open Conjectures)**, and **Phase E (Drafting Papers 1 & 2 with Greg Huber)**.*

---

## Executive Map of the Five Phases & Status

| Phase | Status | Primary Tracks | Concrete Milestones |
| :--- | :--- | :--- | :--- |
| **Phase A** | **COMPLETE** | Track 3 & Track 4 prep | Upgraded `certify.py` (reduced-space critical cone), expanded `audit_table.py` `[I5]` witnesses, audited all historical entries in $m \le 25,\; n \le 50$, and mapped the two-paper architecture. |
| **Phase B** | **COMPLETE** | Track 2 & Track 3 | Completed all **322 / 322** $m \le 7,\; n \le 50$ workspaces (`0` violations) and published `Docs/rupert_m1_to_m7_atlas.{md,tex,pdf}`. |
| **Phase C** | **COMPLETE** | Track 1 & Track 3 | Deployed Riemannian L-BFGS + Newton-SLP (`find_opt.py`), 130-digit `U_str` handoff (`build_ideal.py`), exact-nullspace scaled KKT LP (`certify.py`), 15 analytic crystal families (`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`), and pure-FLINT / commuting-matrix CRT engines (`solve_wchain_matrix_crt.py`, `solve_codim1_89_crt.py`, `sweep_exact_range.py`). Achieved **925 / 925** certified `REGIME_A_SHARP_VERTEX` pairs (`0` violations, **197–0** vs. `ResultsCombinedOrig.txt`), **`803 / 925`** exact minimal polynomials (up to $\deg P_\lambda = 7168$ at `(12, 49)`), rebuilt `Local/rupert_m1_to_m25_n50_archival.csv`, `Docs/rupert_m1_to_m25_n50_tables.{tex,pdf}`, and both $m \le 25$ / $m \le 13$ degree-map plots. |
| **Phase C+ ($m \le 13$ Algebraic Push)** | **ACTIVE** | Track 2 & Track 3 | Targeted closure of the last **`13 / 559`** open pairs in $m \le 13$: `(11, 37)` (running on `spencer`), `(13, 28)`, five `Codim1Staircase` boundary pairs `(9, 10)`–`(13, 14)`, and six $r = 1, q \ge 2$ trees `(11, 23)`, `(11, 34)`, `(12, 25)`, `(12, 37)`, `(13, 27)`, `(13, 40)`. ($m > 13$ exact polynomial sweeps are paused at the consolidated `257 / 366` checkpoint.) |
| **Phase D** | **ACTIVE** | Track 4 | Prove general structural laws (Universal Bridge-Tree Characterization, $(m, m+1)$ $9^{-m}$ staircase asymptotics, $K_3$/$K_4$ rank-1 Gram-deficit trees) and attack flagship open conjectures (Theorem B for $m \ge 4$, $\lambda^*(4, 6) = \frac{9}{8}$). |
| **Phase E** | **ACTIVE** | Track 5 | Finalize thematic split, align notation with Greg Huber, and draft publication-ready LaTeX manuscripts, theorem proofs, audited tables, and reproducibility bundles for **Paper 1** and **Paper 2**. |

---

## Completed Computational, Symbolic & Certification Upgrades (Phases A–C)

All four scaling walls identified at $m = 7$ — plus the subsequent high-degree symbolic elimination wall at $m = 8 \dots 25$ — were resolved during the campaign:

| Bottleneck | Implemented Solution | Verified Impact ($m \le 25,\; n \le 50$) |
| :--- | :--- | :--- |
| **1. Dense $nm \times nm$ critical cone in `certify.py`** | Reduced-space critical-cone assembly ($A_{\mathrm{red}} = A_{\mathrm{stief}} E$) with RRQR singular-value bounds. | Shrunk $1250 \times 1250$ dense matrices to $d_{\mathrm{red}} \in [0, 126]$; certified `(25, 49)` in `18.5 s` and `(24, 49)` in `239.6 s`. |
| **2. Blind Haar restart collapse on high-$m$ decoys** | Deterministic arbitrary-precision seeder (`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`) covering 15 universal families + composite `DirectSum` lifts, paired with `run_m8_to_m25_ubuntu.py` peeling floors. | Closed all `925 / 925` pairs with `0` invariant violations and `197–0` strict gains over historical DP tables. |
| **3. Dense epigraph SLSQP scaling & Maratos stalls** | Two-phase `find_opt.py`: $O(n m^2)$ Riemannian smooth-max L-BFGS + dimensionless split-variable Tangent-SLP with quadratic Newton-SLP feasibility restoration. | Solved 1,225-variable `(25, 49)` in `26.3 s` and snapped tiny-$\Delta$ valleys to `~1e-16` KKT gaps. |
| **4. Float64 truncation & tiny-$\mu_{\min}$ KKT failure** | 130-digit `U_str` handoff (`build_ideal.py`) + three-tier `mpmath` KKT solver in `certify.py` culminating in exact-nullspace complete-pivoting RREF $\mu_i$-normalized LP (`_try_nullspace_scaled_kkt_mp`). | Certified down to $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)` and closed `(19, 39)`–`(24, 49)` with KKT residuals $\le 4.89 \times 10^{-146}$. |
| **5. High-degree symbolic elimination (`deg` $2000 \to 7168$)** | Quotient/ratio-cluster `msolve` CRT (`sweep_exact_range.py`, `sweep_exact_m9_to_m13.py`) plus pure-FLINT rank-1 `w`-chain pushing, $32 \times 32$ commuting-matrix Schur-complement norms over `Local/universal_F_K3.json`, and `Codim1Staircase` Padé-CRT (`solve_wchain_matrix_crt.py`, `solve_codim1_89_crt.py`). | Upgraded **`803 / 925`** pairs (`364 / 364` for $m \le 8$, `546 / 559` for $m \le 13$, `257 / 366` for $m > 13$), certifying up to `(12, 49)` at $\deg P_\lambda = 7168$, $\deg P_M = 14336$, `5802`-digit $P_\lambda$ height in `~1 hr` on 8 cores. |

### Archival Verification Summary (925 / 925 Pairs, $1 \le m \le 25,\; m < n \le 50$)
* **Status & polynomial coverage:** `157` `EXACT_GLOBAL_PROVEN`, `646` `EXACT_LOCAL_CERTIFIED`, and `122` `NUMERICAL_ONLY` (**`803 / 925`** = `86.8%` carry exact minimal polynomials `poly_lambda`, collapsing to **`290` unique $P_\Delta$**; **100% closure (`364 / 364`)** for $1 \le m \le 8$, **`546 / 559` (`97.7%`, `174` unique $P_\Delta$)** for $m \le 13$, and **`257 / 366` (`70.2%`)** for $m > 13$).
* **Residuals:** Worst Stiefel `9.948e-116` at `(17, 28)`; worst KKT eq `4.889e-146` at `(24, 49)`; smallest active multiplier $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)`.
* **Invariants (`[I1]`–`[I5]`):** `0` violations in `Local/` (`925`), `Global/` (`109`), and `Merged` (`950`), vs. `135` violations in `ResultsCombinedOrig.txt` (`791`). Rational Scale-Invariance (`[I4]`) holds `950 / 950` (`composite > reduced sub-block: 0`).
* **Compact B archival storage:** High-degree `Local/rupert_*/cert_*.json` files ($\deg P_\lambda > 64$) preserve `poly_lambda.coeffs_asc` losslessly while omitting redundant string expressions and derivable `poly_M.coeffs_asc` when $\deg P_M = 2\deg P_\lambda$ (keeping max file size at `35.19 MB` at `(12, 49)`).
* **Archival outputs:** `Local/rupert_m1_to_m25_n50_archival.csv`, `Local/audit_m1_to_m25_n50_complete.txt`, `Local/universal_F_K3.json`, `Docs/rupert_m1_to_m25_n50_tables.{tex,pdf}`, `Docs/tables/*.tex`, `Docs/rupert_poly_degree_map.{pdf,png}` ($m \le 25$), `Docs/rupert_poly_degree_map_m13.{pdf,png}` ($m \le 13$), `Docs/rupert_lambda_by_mr_*.{pdf,png}`, and `Docs/rupert_project_handoff_brief.md`.

---

## Phase D (Track 4): Theoretical Synthesis & Forward Research Plan

### What Is Currently Known Rigorously (Zero Assumptions)

1. **Complete Unconditional All-$n$ Classifications ($m = 1, 2, 3$):**
   * Exact $\lambda^*(m, n)$, irreducible $P_\lambda(k)$ and $P_M(M)$, and Regime A sharpness for all $n \ge m$ at $m \in \{1, 2, 3\}$ (Universal Theorem B + audited base $3 \le n \le 14$ + Milestones 1–3 + audited $126$-core certificate $\mathcal{E}_{126}$).
   * Exact classification of every $P_M(M)$ degree collapse at $m = 3$ ($n \in \{10, 47, 127\}$) and crystallized $m = 4$ ($n \in \{7, 23, 113\}$).
2. **General Dimension-Independent Structural Theorems (All $m \le n$):**
   * Exact Trace Identity: $\lambda^*(m, mq) = q$ for all $m, q \ge 1$.
   * Theorem A ($|\mathcal{J}| \le \dim\ker\Gamma \le m - 1$), Theorem 1 (KKT), Theorems 2–3 (SONC/SOSC/Regime A sharpness).
   * Lemma 1 (Exact Pure-Row Peeling): $\lambda^*(m, n) \ge \lambda^*(m, n - m) + 1$, with equality whenever $\min_k p_k \ge 1$.
   * **Theorem C (Exact Closed-Form No-Duplicate-Mixed-Row Perturbation):** Proven for **every** $m \ge 2,\; n \ge m$.
   * Universal Dominant-Bin Partition (Lemma 2): extends directly to general $m$ via $\delta(\hat{u}_i) \ge 2\hat{u}_{i,k}^2$ for $i \notin B_k$.
3. **Exact Constructive Infinite Lower-Bound Families (Sharp Local Optima Across All $m$):**
   * **Immediate Hub-Star $K_{1, m-1}$** ($r = m - 1, q \ge 1$): $\deg 2$, exact rational whenever $2m = s^2$ ($m = 2, 8, 18, 32, \dots$).
   * **Delayed Inverted Hub-Star $K_{1, m-1}$** ($r = 1, q \ge 2m - 3$): $\deg 2$.
   * **Universal $k$-Leg Spider $S(2,\dots,2)$ & Inverted $k$-Leg Spider** ($m = 2k + 1$, $r \in \{k, k+1\}$): $\deg 2$ when $k = s^2$, else $\deg 4$.
   * **Double-Hub & Inverted Double-Hub** (odd $m \ge 5$, $r \in \{2, m-2\}$): exact quartic bridge trees.
   * **Odd $(m, 2m - 2)$ Quadratic Family** ($q = 1, r = m - 2$, odd $m \ge 5$): exact rational whenever $m = s^2 + s + 1$ ($m = 7, 13, 21, 31, \dots$).
   * **`StarOfHubs(t, s)`, `PenultStarOfHubs(t, s)`, & `PenultQuadW4(k)`:** Balanced multi-hub bridge-tree and $q = 2$ penultimate compression families.
   * **Balanced, Codim-1, Leaf-2, and Multi-Branch Staircase Families** ($r = 1$): cover the frustrated and codimension-1 $r = 1$ ladders through $m = 25$; `Codim1Staircase(m)` satisfies $\deg P_\lambda = 2^{2m-4}$ for odd $m \in \{3, 5, 7\}$ (`4, 64, 1024`) and $2^{2m-4} - 2^{m-3}$ for even $m \in \{4, 6, 8\}$ (`14, 248, 4064`).
   * **Rank-1 Gram-Deficit `BinaryDeficitTree` & $\{S_1, L_2, K_3, B_{\mathrm{sym}}\}$ Tree Algebra:** Universal degree-8 $K_3$ block polynomial $F_{K3}(w, \Delta)$ plus atomic $\{P_2, P_1, P_0, K_2, K_3, K_4\}$ merge trees governing `(m, qm+1)` crystals through `(12, 49)` ($\deg 7168$) and `(24, 49)`.

### Prioritized Theoretical Research Plan

1. **Short-Term Theorems (High Probability of Complete Proofs):**
   * **Formalize the Rank-1 Gram-Deficit Tree Algebra (`BinaryDeficitTree` & $\{S_1, L_2, K_3, B_{\mathrm{sym}}\}$):** Prove sharpness, KKT uniqueness of $\mu$, degree-growth laws, and asymptotic decay exponent of the $(m, 2m+1)$ $K_4$-merge ladder.
   * **Exact Asymptotics & Degree Laws of the $(m, m + 1)$ Lower-Triangular Staircase:** Prove the limiting continuum/recurrence law ($9^m \Delta(m, m + 1) \to C \approx 11.0425$) and the odd/even degree formulas $2^{2m-4}$ and $2^{2m-4} - 2^{m-3}$.
   * **Universal Bridge-Tree Characterization:** Prove that any all-$2$-nonzero crystal with $\Gamma \succ 0$ is a forest ($\le 2(m - 1)$ mixed rows per component) and classify optimal trees by residue fraction $r/m$.
   * **Generalize Exact Regime A Sharpness & $\Gamma \succ 0$ Proofs** to all symmetric bridge-tree families above (extending Milestone 4, Proposition 1 to arbitrary $m$).
2. **Medium-Term Breakthroughs (Core Open Conjectures):**
   * **Universal Theorem B ($|\mathcal{J}| = 0$) Beyond $m = 3$:** Direct geometric/perturbative proof for $m = 4$ (which immediately yields a finite peeling threshold via Theorem C + Lemma 4).
   * **Rational Scale-Invariance Conjecture ($\lambda^*(d m_0, d n_0) = \lambda^*(m_0, n_0)$):** Attack the flagship test case $\lambda^*(4, 6) = \lambda^*(2, 3) = \frac{9}{8}$ (now supported by `950 / 950` zero-counterexample evidence).
   * **Unified Frustrated-Stage Laws:** Formalize $4$-to-$3$ penultimate bridge compression and glued-staircase constructions.
3. **Long-Term Flagship Goals:**
   * Zero-assumption global proof of $(4, 5)$ ($291$ all-active strata) via Krawczyk/interval-Newton + SDP bounds.
   * Analytic localization theorem proving crystallization for all $m \ge 4$ without enumerating residual cores.

---

## Phase E (Track 5): Structuring the Two Collaborative Papers (with Greg Huber)

To preserve the strict epistemic firewall between **unconditional global proofs** and **higher-dimensional local certification / constructive families**, here is the working split for the two manuscripts (see also `Docs/rupert_project_handoff_brief.md`):

### Paper 1 — *Rigorous Theory and Complete All-$n$ Classification for $m \le 3$*
* **Core Thesis:** Complete, zero-symmetry-assumption global optimality classification of $f(m, n)$ for $m \in \{1, 2, 3\}$ and all $n \ge m$, together with the general structural optimization theory on $V_m(\mathbb{R}^n)$.
* **Key Sections:**
  1. Stiefel $\ell_1$-minimax formulation, exact Trace Identity ($m \mid n$), and general structural theorems (Theorem A, Theorem 1 KKT, Theorems 2–3 SONC/SOSC/Regime A sharpness, Lemma 1 Pure-Row Peeling, **Theorem C No-Duplicate-Mixed-Rows for all $m, n$**).
  2. Complete all-$n$ classifications for $m = 1$ and $m = 2$ (including the exact 6-variable KKT collapse).
  3. Universal Theorem B ($|\mathcal{J}| = 0$ for all $m = 3, n \ge 3$).
  4. Hybrid zero-assumption finite-base global certification ($m = 3, 3 \le n \le 14$, $484{,}342$ strata, exact `msolve` + outward-rounded 5D Path A v5.1 + independent `verify_certs.py` audit).
  5. Analytic peeling & rank stratification (Milestones 1–3: $n \ge 63 \to n \ge 24 \to$ exact $126$-core generic rank-$3$ reduction).
  6. Normalized inverse-dual $B$-space polytope reduction, audited $126$-core closure certificate $\mathcal{E}_{126}$, closed-form witness sharpness, and exact $P_M(M)$ degree-collapse classification ($n \in \{10, 47, 127\}$).
* **Readiness:** **~90% already written** across `generalized_rupert_m1.tex`, `generalized_rupert_m2.tex`, `rupert_m3_summary.tex`, and `m3_milestone1–4.tex`.

### Paper 2 — *Higher-Dimensional Landscape ($m \ge 4$), Universal Crystal Families, and Certified Exploration ($m \le 25,\; n \le 50$)*
* **Core Thesis:** Mapping the higher-dimensional Generalized Prince Rupert landscape across all $925$ pairs in $1 \le m \le 25,\; m < n \le 50$ via 100-dps sharp-vertex certification and exact algebraic elimination (`803 / 925` minimal polynomials, `100%` through $m \le 8$, `97.7%` through $m \le 13$), exposing universal infinite crystal families, frustrated-to-crystallized phase transitions, and core structural conjectures.
* **Key Sections:**
  1. Computational, symbolic & certification methodology: Riemannian L-BFGS + Newton-SLP discovery, 130-digit exact seeding, reduced-space critical cones, exact-nullspace scaled KKT certification, pure-FLINT commuting-matrix Padé-CRT elimination up to $\deg 7168$, and 5-invariant auditing (`[I1]`–`[I5]`) achieving `0` violations and a `197–0` improvement record over historical DP tables.
  2. Universal closed-form / exact infinite families (Hub-Stars, Inverted Hub-Stars, $k$-Leg & Inverted Spiders, Double-Hubs, `StarOfHubs` / `PenultStarOfHubs` / `PenultQuadW4`, odd-$(m, 2m-2)$ exact rational family, Balanced / Codim-1 / Leaf-2 / Multi-Branch Staircases, and the `BinaryDeficitTree` / $K_3$ merge-tree hierarchy).
  3. Structural phenomenology: empirical all-activity ($|\mathcal{J}| = 0$) and universal Regime A sharpness (`925 / 925`), composite direct-sum decoupling & Rational Scale-Invariance (`950 / 950`), algebraic degree-map phase structure (`290` unique $P_\Delta$), and frustrated-to-crystallized transitions.
  4. Archival catalog, figures, and tables: exact algebraic $m \le 7$ atlas (`rupert_m1_to_m7_atlas.tex`), degree-map & $\lambda$-family plots (`Docs/rupert_poly_degree_map*.pdf`, `Docs/rupert_lambda_by_mr_*.pdf`), plus the complete 925-pair 100-dps archival tables (`Docs/rupert_m1_to_m25_n50_tables.tex`, `Docs/tables/*.tex`, `Local/rupert_m1_to_m25_n50_archival.csv`).
  5. Open conjectures and future directions (Theorem B for $m \ge 4$, $\lambda^*(4, 6) = \frac{9}{8}$, bridge-tree and deficit-tree optimality).
* **Readiness:** Complete data, archival tables, figures, and handoff brief (`Docs/rupert_project_handoff_brief.md`) are finalized and ready for collaborative drafting with Greg Huber.
