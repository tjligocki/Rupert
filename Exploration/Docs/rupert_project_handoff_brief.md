# Generalized Prince Rupert Problem — Research State & Handoff Brief

*Prepared as a self-contained reference source for manuscript drafting (with Greg Huber). Reflects the finalized, archival-verified 925-pair dataset (including the 8 `PenultStarOfHubs`/`PenultQuadW4` record upgrades, December 9, 2026) for the complete $1 \le m \le 25,\; m < n \le 50$ campaign.*

---

## 1. Problem Formulation & Core Notation

For integers $1 \le m \le n$, the **Generalized Prince Rupert Problem** asks for the largest side length $f(m, n)$ of an $m$-dimensional hypercube that can pass through a straight tunnel cut through the unit $n$-dimensional hypercube $[0, 1]^n$. Equivalently, in dual Stiefel-manifold form:

$$M^*(m, n) \;=\; \min_{U \in V_m(\mathbb{R}^n)} \max_{1 \le i \le n} \|u_i\|_1, \qquad V_m(\mathbb{R}^n) = \{ U \in \mathbb{R}^{n \times m} : U^T U = I_m \},$$

where $u_i \in \mathbb{R}^m$ denotes the $i$-th row of $U$. The primary reported invariants are:
* **Rupert side length:** $l(m, n) = f(m, n) = 1 / M^*(m, n)$,
* **Squared Rupert number:** $\lambda^*(m, n) = f(m, n)^2 = 1 / M^*(m, n)^2$,
* **Quotient–remainder decomposition:** $n = q m + r$ with $q = \lfloor n / m \rfloor \ge 1$ and $0 \le r < m$,
* **Excess over the integer floor:** $\Delta(m, n) = \lambda^*(m, n) - q \ge 0$ (with $\Delta = 0$ if and only if $r = 0$, i.e., $m \mid n$).

In normalized row coordinates $\hat{u}_i = u_i / M$, every active row satisfies $\|\hat{u}_i\|_1 = 1$, every inactive row satisfies $\|\hat{u}_i\|_1 < 1$, and $\hat{U}^T \hat{U} = \lambda I_m$.

---

## 2. Theoretical & Optimality Framework

All local and global certificates in our pipeline are built on zero-assumption variational conditions on $V_m(\mathbb{R}^n)$:

1. **Theorem A (Non-degeneracy & Inactive Row Independence):**
   At any local minimizer $U$, no row is identically zero, and the strictly inactive rows $\{u_i : i \in J\}$ are linearly independent (hence $|J| \le m$).
2. **Theorem 1 (First-Order KKT Conditions):**
   There exist a symmetric matrix $\Lambda \in \mathbb{R}^{m \times m}$ (with $\Gamma = \Lambda / M$, $\operatorname{tr}(\Gamma) = 1$), row weights $\mu_i \ge 0$ ($\sum_{i \notin J} \mu_i = 1$, $\mu_i = 0$ for $i \in J$), and subgradient entries $S_{ij} \in \partial |U_{ij}|$ ($S_{ij} = \operatorname{sgn}(U_{ij})$ if $U_{ij} \ne 0$, $|S_{ij}| \le 1$ if $U_{ij} = 0$) such that
   $$U \Lambda = \operatorname{diag}(\mu)\, S.$$
3. **Theorems 2 & 3 (Critical Cone $C(U)$, SONC, and SOSC):**
   * **Regime A (Sharp Vertex, $C(U) = \{0\}$):** Row locks and directional equalities combined with Stiefel tangency force $\Delta U = 0$ identically. This is a strict first-order local optimum (Theorem 3(1)). **All 925 / 925** certified pairs in $1 \le m \le 25,\; m < n \le 50$ classify as `REGIME_A_SHARP_VERTEX`.
   * **Regime B (Quadratic Curvature, $C(U) \ne \{0\}$):** Second-order necessary (SONC) and sufficient (SOSC) conditions test the quadratic form $\sum_i \delta_i^T \Gamma \delta_i$ over the multiplier polytope $\mathcal{M}_\Gamma(U)$ and critical cone $C(U)$.
4. **Structural Invariants & Bounds (`[I1]`–`[I5]`):**
   * **`[I1]` Strict $n$-monotonicity:** $l(m, n) > l(m, n - 1)$ for $n > m$.
   * **`[I2]` Integer floor / trace bound:** $q \le \lambda^*(m, n) \le n / m$, with $\lambda^*(m, n) = q$ iff $m \mid n$ (exact global proof via trace identity).
   * **`[I3]` Forward & Reverse Pure-Row Peeling (Lemma 1):** Appending $I_m$ (one pure unit row per column) to any feasible $U(m, n - m)$ yields $\lambda^*(m, n) \ge \lambda^*(m, n - m) + 1$. Conversely, if an optimal matrix at $(m, n + t m)$ contains at least $t$ pure rows in every column, peeling them yields a lower bound at $(m, n)$.
   * **`[I4]` Direct-Sum Floor & Rational Scale-Invariance:** For any common divisor $c \mid \gcd(m, n)$, block-diagonal repetition $U(m/c, n/c)^{\oplus c}$ gives $l(m, n) \ge l(m/c, n/c)$. Across all **925** certified `Local/` entries and all **950** merged entries in $1 \le m \le 25,\; n \le 50$, **zero** composite pairs strictly exceed their reduced coprime sub-block (`composite > reduced sub-block: 0`), strongly supporting **Rational Scale-Invariance**: $f(cm, cn) = f(m, n)$.
   * **`[I5]` Analytic Witness Lower Bounds:** Every entry must meet or beat all applicable exact analytic crystal constructions below.

---

## 3. Universal Analytic Crystal Families (`seed_crystals.py`, `star_hub_families.py`, & `q2_r1_trees.py`)

Fifteen infinite analytic families (plus block-diagonal `DirectSum` lifts) have been constructed in arbitrary-precision `mpmath` arithmetic (emitting up to 130-digit `U_str` seeds) and verified through the full unreduced 100-dps pipeline (`symmetry_reduced = false`):

| # | Family | Regime | Key Structure / Algebraic Character |
| :-: | :--- | :--- | :--- |
| 1 | **`Pure(m \| n)`** | $r = 0,\; q \ge 1$ | Exact global optimum $\lambda = q$ (trace bound). |
| 2 | **`HubStar(m, r = m - 1)`** | $m \ge 2,\; q \ge 1$ | Universal $K_{1, m-1}$ star with $2(m-1)$ bridges; exact quadratic (exact rational whenever $2m$ is a square, e.g. `(18, 35) = 49/32`). |
| 3 | **`InvHubStar(m, r = 1)`** | $m \ge 2,\; q \ge 2m - 3$ | Delayed inverted $K_{1, m-1}$ star; exact quadratic. |
| 4 | **`Spider(2k+1, r = k)`** | odd $m = 2k+1,\; q \ge 3$ | Universal $k$-leg Spider $S(2,\dots,2)$; exact quadratic when $k$ is a square (e.g. $m = 9, k = 4$: $\Delta = 140 - 24\sqrt{34}$). |
| 5 | **`InvSpider(2k+1, r = k+1)`** | odd $m = 2k+1,\; q \ge 2k - 1$ | Inverted $k$-leg Spider; quartic/algebraic. |
| 6 | **`DoubleHub(2k+1, r = 2)`** | odd $m \ge 5,\; q \ge 2k - 1$ | Symmetric Double-Hub bridge tree. |
| 7 | **`InvDoubleHub(2k+1, r = m-2)`** | odd $m \ge 5,\; q \ge 3$ | Inverted Double-Hub bridge tree (quartic). |
| 8 | **`Odd2m2(m, r = m - 2)`** | odd $m \ge 5,\; q \ge 1$ | Quadratic family with 4 weight-3 rows; turns **exact rational** whenever $m = s^2 + s + 1$ (e.g. `(13, 24) = 162/121`, `(21, 40) = 242/169`). |
| 9 | **`BalancedStaircase(m, r = 1)`** | $m \ge 3,\; m - 1 \le q \le 2m - 4$ | Equipartition of $m - 1$ spokes into $k = q - m + 2$ disjoint staircase blocks. |
| 10 | **`Codim1Staircase`** | $r = 1$ (codim-1 ladder) | Exact staircase construction for tiny-$\Delta$ codimension-1 instances, handed off via 130-digit `U_str` precision (`d40f624f`). |
| 11 | **`MultiBranchStaircase`** | $r = 1$ (connected multi-branch) | Connected multi-branch staircase ladder closing intermediate $r = 1$ gaps where cross-branch $\Lambda_{pq}$ entries decouple in $A_{\mathrm{eq}}$ (`9abddf5b`). |
| 12 | **`BinaryDeficitTree(m, q=2, r=1)`** | $(m, 2m + 1),\; m \ge 6$ | Exact rank-1 Gram-deficit ($I - U^T U = w w^T$) binary merge trees built from atomic blocks $\{P_2, P_1, P_0, K_2, K_3, K_4\}$ via 1-row merges $M_1$ and closed by root rows $[w_A, \pm w_B]/\sqrt{2}$ (`q2_r1_trees.py`, `3aff9f98`). |
| 13 | **`PenultStarOfHubs(t, s)`** | $q = 2,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced 4-to-3 penultimate bridge-compression stars (`star_hub_families.py`); unifies globally proven `(3, 7)` ($t=1, s=0$), odd-$m$ $r=m-2$ winners, and `PenultSpider` ($s=0$). |
| 14 | **`PenultQuadW4(k)`** | $q = 2,\; m = 4k + 5,\; r = m - 4$ | Five-variable weight-4 penultimate family (`star_hub_families.py`); matches `(9, 23)`, `(13, 35)` and upgrades `(17, 47)`. |
| 15 | **`StarOfHubs(t, s)`** | $q \ge 3,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced weight-2 bridge-tree stars (`star_hub_families.py`); unifies `Spider` ($s=0$), `InvDoubleHub` ($t=1$), `SPIDER([1,3,...,3])` ($s=1$), and `TripleHub` ($t=2$). |
| 16 | **`DirectSum(m_0, n_0)^d`** | $\gcd(m, n) = d > 1$ | Block-diagonal lift of any certified workspace or analytic seed at $(m/d, n/d)$. |

---

## 4. Upgraded Computational & Certification Stack

All major numerical, precision, and certification walls through $(25, 50)$ have been resolved:

* **`find_opt.py` (Riemannian Smooth-Max L-BFGS + Newton-SLP):**
  * *Phase 1:* $O(n m^2)$ Riemannian L-BFGS on $V_m(\mathbb{R}^n)$ with polar retraction, projected vector transport, and a 7-stage $(\beta, \varepsilon)$ homotopy down to $\varepsilon \sim 2 \times 10^{-7}$.
  * *Phase 2:* Dimensionless $r_{\mathrm{tr}}$-scaled, zero-extra-row split-variable Tangent-SLP in HiGHS, paired with **quadratic Newton-SLP Stiefel feasibility restoration** to eliminate the Maratos effect on curved tiny-$\Delta$ valleys.
* **`build_ideal.py` (130-Digit Seed Handoff & Tightened Ideal Extraction):**
  * Accepts exact 130-digit `U_str` seeds directly from `seed_crystals.py` and `q2_r1_trees.py`, preserving active-set and zero-entry separation on vertices with $\Delta \sim 10^{-8}\text{--}10^{-23}$ without float64 truncation (`d40f624f`, `eda0c9e6`).
* **`certify.py` (Reduced-Space 100-dps Certifier & Multi-Tier Exact KKT Solver):**
  * *Reduced-space critical cone:* Eliminates locked zeros and one pivot column per active row before assembling $A_{\mathrm{red}} = A_{\mathrm{stief}} E$, shrinking dense linear algebra from $nm$ (up to $1250$) to $d_{\mathrm{red}} \in [0, 126]$ with RRQR singular-value bounds.
  * *Three-tier arbitrary-precision KKT solver (`verify_theorem_1_kkt_mp`):*
    1. Connected-component / block-diagonal KKT decomposition (`_try_block_diagonal_kkt_mp`, `d40f624f`),
    2. $\mu_i$-normalized zero-column LP solver (`_try_zero_col_scaled_kkt_mp`, `9abddf5b`) for connected multi-branch staircases,
    3. **Exact-nullspace $\mu_i$-normalized KKT LP** (`_try_nullspace_scaled_kkt_mp`, `3aff9f98`): computes an exact particular solution $y_0$ and right nullspace basis $N$ of $A_{\mathrm{eq}}$ via complete-pivoting RREF at full `mpmath` working precision (145 dps), then solves a $\mu_i$-normalized, column-equilibrated LP over nullspace coordinates $z \in \mathbb{R}^d$. This eliminates float64 HiGHS feasibility failures when $\mu_{\min} \lesssim 10^{-7}$, certifying down to $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)` with KKT equality residuals $\le 4.89 \times 10^{-146}$.
* **`run_global.py` / `solve_stratum.py` / `eliminate.py`:** Zero-empirical-data exact global proof pipeline (`Global/`).
* **`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`, `run_m8_to_m25_ubuntu.py`, & `audit_table.py`:** Deterministic analytic seeder, 36-core AMD EPYC (`spencer`) campaign scheduler with live Lemma 1 peeling floors and post-wave `DirectSum` lifts, and automated `[I1]`–`[I5]` invariant auditing.

---

## 5. Verified Dataset Snapshot (Finalized Complete $1 \le m \le 25,\; m < n \le 50$ Campaign)

| Source / Metric | Verified Result | Notes |
| :--- | :---: | :--- |
| **`Global/` (exact global proofs)** | **109** | `0` invariant violations across `[I1]`–`[I5]`. |
| **`Local/` (100-dps unreduced certs)** | **925 / 925 (100%)** | Complete coverage of $1 \le m \le 25,\; m < n \le 50$; `0` missing; uniform `precision_dps = 100`. |
| **Certification & Regime Breakdown** | **925 / 925 `REGIME_A_SHARP_VERTEX`** | `local_optimality_certified = True` for all 925 pairs; `0` primal, Theorem A, KKT, SONC, or SOSC failures. |
| **Epistemic Status Breakdown** | **121 / 201 / 603** | `121` `EXACT_GLOBAL_PROVEN`, `201` `EXACT_LOCAL_CERTIFIED`, and `603` `NUMERICAL_ONLY` (`322 / 925` carry exact minimal polynomials `poly_lambda` and `elim_*.json`, achieving **100% closure (`322 / 322`)** across all pairs in $1 \le m \le 7,\; m < n \le 50$). |
| **Worst Numerical Residuals** | **$\le 9.95 \times 10^{-116}$** | Worst Stiefel residual `9.948e-116` at `(17, 28)`; worst KKT equality residual `4.889e-146` at `(24, 49)`; smallest active $\mu_i = 2.791 \times 10^{-23}$ at `(25, 26)`. |
| **`Merged` Invariant Audit ($m \le 25,\; n \le 50$)** | **950 entries, `0` violations** | `925` pairs ($m < n$) + `25` diagonal ($n = m$); `0` violations across `[I1]`–`[I5]` for `Local/`, `Global/`, and `Merged`. |
| **Historical `ResultsCombinedOrig.txt` Audit** | **791 entries, `135` violations** | `15` `[I1]` monotonicity, `15` `[I2]` floor/trace, `34` `[I3]` forward peeling, `32` `[I4]` direct-sum floor, `39` `[I5]` analytic witness. |
| **Head-to-Head vs. `ResultsCombinedOrig.txt`** | **197–0 (`NEW` wins)** | Across `767` overlapping pairs (`|dl| > 1e-8`): `197` strict `Local/`/`Global/` improvements (up to $\Delta\lambda = +6.134 \times 10^{-3}$ at `(15, 39)`), `570` ties within `1e-8` (max sub-threshold `|dl| = 7.273e-9`), `0` regressions (`LOCAL_BASIN_TRAP = 0`), plus `158` net-new pairs in $m < n \le 50$. |
| **`[I4]` Rational Scale-Invariance** | **950 / 950** | `composite > reduced sub-block: 0` across the entire $m \le 25,\; n \le 50$ table. |

### Notable Concrete Discoveries
* **Exact `BinaryDeficitTree` ($q = 2, r = 1$) ladder on $(m, 2m + 1)$:**
  * The 4-column atomic block $K_4(P_2, P_1)$ reproduces the numerically discovered `(16, 33)` vertex to full 50-digit storage precision (`|diff| = 3.38e-50`) and strictly improves previous numerical vertices at `(17, 35)` and `(18, 37)` ($\Delta = 2.390 \times 10^{-7}$, `+1.525e-06` over historical).
  * Closed all 6 previously uncertified top-of-ladder pairs `(19, 39)`–`(24, 49)` at 100 dps (`REGIME_A_SHARP_VERTEX`, Stiefel residuals $\sim 10^{-130}$) with smooth geometric decay ($\Delta_{m-1}/\Delta_m \approx 1.50\text{--}1.60$): `(19, 39)` $\Delta = 1.496 \times 10^{-7}$, `(20, 41)` $\Delta = 9.546 \times 10^{-8}$, `(21, 43)` $\Delta = 6.111 \times 10^{-8}$, `(22, 45)` $\Delta = 4.055 \times 10^{-8}$, `(23, 47)` $\Delta = 2.624 \times 10^{-8}$, and `(24, 49)` $\Delta = 1.747 \times 10^{-8}$.
* **Balanced multi-hub unification & 8 new $q = 2$ records (`star_hub_families.py`):** `PenultStarOfHubs(t, s)` and `PenultQuadW4(k)` unify globally proven `(3, 7)` with 19 existing $q = 2$ vertices and strictly upgrade 8 pairs at 100 dps (`REGIME_A_SHARP_VERTEX`, Stiefel residuals $\le 2.6 \times 10^{-120}$): `(11, 31)` (`+2.742e-3`), `(13, 37)` (`+2.304e-3`), `(15, 43)` (`+1.981e-3`), `(17, 42)` (`+1.312e-3`), `(17, 45)` (`+2.763e-3`), `(17, 47)` (`+3.829e-4`), `(17, 48)` (`+2.874e-3`), and `(17, 49)` (`+1.732e-3`); `StarOfHubs(t, s)` unifies all balanced $q \ge 3$ multi-hub bridge trees.
* **7 new coprime analytic records at $m = 9, 11$:** `(9, 31)`, `(9, 40)`, `(9, 49)` via `Spider(9, r=4)` ($\Delta = 140 - 24\sqrt{34}$); `(9, 34)`, `(9, 43)` via `InvDoubleHub(9, r=7)`; `(11, 38)` via `Spider(11, r=5)`; `(11, 42)` via `InvDoubleHub(11, r=9)`.
* **Even-$m$ bridge-tree crystals at $m = 8$:** `(8, 37)` (`nnz=(1:23 2:14)`, $\Delta\lambda = +2.057 \times 10^{-3}$) and `(8, 43)` (`nnz=(1:29 2:14)`, $\Delta\lambda = +7.550 \times 10^{-4}$), both with exactly $2(m - 1) = 14$ weight-2 bridge rows.
* **Tiny-$\Delta$ floor-collapse repairs ($m = 12 \dots 25$):** Every historical floor-collapse and monotonicity failure (`(12, 25)`, `(12, 37)`, `(13, 27)`, `(13, 40)`, `(14, 29)`, `(14, 43)`, `(15, 31)`, `(16, 33)`, `(17, 20)`, `(17, 35)`, `(18, 37)`, `(20, 23)`, and the codimension-1 staircase through `(25, 26)`) is certified strictly above $\sqrt{q}$ with Stiefel residuals $\le 10^{-115}$.

---

## 6. Archival Repository State & Key Artifacts (`Symbolic/`)

Both `spencer` and the local laptop are synced to `origin/main` (base dataset commit `9a52f892`, zero `backup_*` subdirectories or superseded wave audits remaining):

* **`Local/rupert_XXX_YYY/` (`925` directories, ~656 MB):** Uniform archival workspaces containing `cert_*.json`, `ideal_*.json`, `find_*.json`, and `summary_*.txt` for every pair $1 \le m \le 25,\; m < n \le 50$, plus all `322 / 322` `elim_*.json` files for $m \le 7$.
* **`Local/rupert_m1_to_m25_n50_archival.csv`:** Machine-readable 925-row summary table with exact 50-digit $\lambda^*$ and $l^*$, epistemic status, `REGIME_A_SHARP_VERTEX` flag, residuals, $\mu_{\min}$, and `has_poly_lambda`.
* **`Local/audit_m1_to_m25_n50_complete.txt`:** Final `[I1]`–`[I5]` invariant audit and 195–0 historical cross-source comparison report.
* **`Global/` (`109` exact global certificates):** Verified exact global proofs (`0` violations).
* **`Docs/`:** Complete LaTeX/PDF milestone library (`generalized_rupert_m1`, `m2`, `m3_milestone1`–`4`, `rupert_m3_summary`, `rupert_m1_to_m7_atlas`, `research_notes_algebraic_rupert`, `rupert_master_roadmap.md`, `m4_feasibility_assessment.md`, and this handoff brief).

---

## 7. Context for the Two Collaborative Papers (with Greg Huber)

* **Campaign status:** The $1 \le m \le 25,\; m < n \le 50$ computational and 100-dps certification campaign is **complete and archival-ready**, providing a clean frozen baseline for manuscript drafting, theorem polishing, and table generation.
* **Open editorial decisions for the Papers chat:**
  1. Finalize the exact thematic boundary and division of theorems/tables between **Paper 1** and **Paper 2**.
  2. Choose the exact dataset presentation scope (e.g., $m \le 7$ complete algebraic/local catalog + universal analytic families for all $m$, supplemented by the complete $925$-pair $m \le 25,\; n \le 50$ invariant audit, Rational Scale-Invariance evidence, and `BinaryDeficitTree` ladder).
  3. Align notation ($f(m,n)$ vs. $l(m,n)$ vs. $\lambda(m,n)$, $M^*(m,n)$, active-set/bridge-tree/deficit-tree terminology) with Greg's existing drafts.
