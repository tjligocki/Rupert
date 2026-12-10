# Generalized Prince Rupert Problem — Research State & Handoff Brief

*Prepared as a self-contained reference source for manuscript drafting (with Greg Huber). Reflects the finalized, archival-verified **925-pair** dataset for $1 \le m \le 25,\; m < n \le 50$ AND the **100% complete (`322 / 322`) exact algebraic minimal polynomial closure for $1 \le m \le 7,\; m < n \le 50$** (December 10, 2026).*

---

## 1. Problem Formulation & Core Notation

For integers $1 \le m \le n$, the **Generalized Prince Rupert Problem** asks for the largest side length $f(m, n)$ of an $m$-dimensional hypercube that can pass through a straight tunnel cut through the unit $n$-dimensional hypercube $[0, 1]^n$. Equivalently, in dual Stiefel-manifold form:

$$M^*(m, n) \;=\; \min_{U \in V_m(\mathbb{R}^n)} \max_{1 \le i \le n} \|u_i\|_1, \qquad V_m(\mathbb{R}^n) = \{ U \in \mathbb{R}^{n \times m} : U^T U = I_m \},$$

where $u_i \in \mathbb{R}^m$ denotes the $i$-th row of $U$. The primary reported invariants are:
* **Rupert side length:** $l(m, n) = f(m, n) = 1 / M^*(m, n)$,
* **Squared Rupert number:** $\lambda^*(m, n) = f(m, n)^2 = 1 / M^*(m, n)^2$,
* **Quotient–remainder decomposition:** $n = q m + r$ with $q = \lfloor n / m \rfloor \ge 1$ and $0 \le r < m$,
* **Excess over the integer floor:** $\Delta(m, n) = \lambda^*(m, n) - q \ge 0$ (with $\Delta = 0$ if and only if $r = 0$, i.e., $m \mid n$),
* **Primitive $\mathbb{Q}$-irreducible minimal polynomials:** $P_\lambda(k) \in \mathbb{Z}[k]$, $P_\Delta(\Delta) = P_\lambda(\Delta + q) \in \mathbb{Z}[\Delta]$, and $P_M(M) \in \mathbb{Z}[M]$ (positive leading coefficients).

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

Sixteen infinite analytic families (plus block-diagonal `DirectSum` lifts) have been constructed in arbitrary-precision `mpmath` arithmetic (emitting up to 130-digit `U_str` seeds) and verified through the full unreduced 100-dps pipeline (`symmetry_reduced = false`):

| # | Family | Regime | Key Structure / Algebraic Character |
| :-: | :--- | :--- | :--- |
| 1 | **`Pure(m \| n)`** | $r = 0,\; q \ge 1$ | Exact global optimum $\lambda = q$ (trace bound). |
| 2 | **`HubStar(m, r = m - 1)`** | $m \ge 2,\; q \ge 1$ | Universal $K_{1, m-1}$ star with $2(m-1)$ bridges; exact quadratic (exact rational whenever $2m$ is a square, e.g. `(18, 35) = 49/32`). |
| 3 | **`InvHubStar(m, r = 1)`** | $m \ge 2,\; q \ge 2m - 3$ | Delayed inverted $K_{1, m-1}$ star; exact quadratic. |
| 4 | **`Spider(2k+1, r = k)`** | odd $m = 2k+1,\; q \ge 3$ | Universal $k$-leg Spider $S(2,\dots,2)$; exact quadratic when $k$ is a square (e.g. $m = 9, k = 4$: $\Delta = 140 - 24\sqrt{34}$), quartic otherwise. |
| 5 | **`InvSpider(2k+1, r = k+1)`** | odd $m = 2k+1,\; q \ge 2k - 1$ | Inverted $k$-leg Spider; quartic/algebraic. |
| 6 | **`DoubleHub(2k+1, r = 2)`** | odd $m \ge 5,\; q \ge 2k - 1$ | Symmetric Double-Hub bridge tree (quartic at $m = 7$). |
| 7 | **`InvDoubleHub(2k+1, r = m-2)`** | odd $m \ge 5,\; q \ge 3$ | Inverted Double-Hub bridge tree (quartic at $m = 7$). |
| 8 | **`Odd2m2(m, r = m - 2)`** | odd $m \ge 5,\; q \ge 1$ | Quadratic family with 4 weight-3 rows; turns **exact rational** whenever $m = s^2 + s + 1$ (e.g. `(7, 12) = 98/81`, `(13, 24) = 162/121`, `(21, 40) = 242/169`). |
| 9 | **`BalancedStaircase(m, r = 1)`** | $m \ge 3,\; m - 1 \le q \le 2m - 4$ | Equipartition of $m - 1$ spokes into $k = q - m + 2$ disjoint staircase blocks. At $q = m - 1$, odd $m$ follows $\deg P_\lambda = \deg P_M = 2^{2m-3}$ (`8, 128, 2048` for $m = 3, 5, 7$, monic in $\Delta$); even $m$ doubles `Codim1Staircase` (`28, 496` for $m = 4, 6$). |
| 10 | **`Codim1Staircase(m)`** | $(m, m + 1)$ ($q = 1, r = 1$) | Exact lower-triangular staircase with $9^{-m}$ decay; odd $m$ follows $\deg P_\lambda = 2^{2m-4}$ (`4, 64, 1024`), even $m$ hits `1, 14, 248`, all with $c_0(P_\Delta) = 1$ and $\deg P_M = 2\deg P_\lambda$. |
| 11 | **`Leaf2Staircase(m, q = m - 2)`** | $q = m - 2,\; r = 1$ ($m \ge 5$) | Rank-1 staircase terminated by a 2-column leaf block (`(5, 16)` $\deg 80$, `(6, 25)` $\deg 256$, `(7, 36)` $\deg 1088$), collapsing algebraically to $m$ variables $(c_0, \dots, c_{m-3}, s, \widehat{M})$ via $s = \sqrt{2(1+\Delta)}$. |
| 12 | **`MultiBranchStaircase`** | $r \ge 1$ (connected multi-branch) | Connected multi-branch staircase ladder closing intermediate $r = 1$ and $r \ge 2$ gaps (`(7, 9)`, `(7, 10)`, etc.). |
| 13 | **`BinaryDeficitTree(m, q=2, r=1)`** | $(m, 2m + 1),\; m \ge 6$ | Exact rank-1 Gram-deficit ($I - U^T U = w w^T$) binary merge trees over atomic blocks $\{P_2, P_1, P_0, K_2, K_3, K_4\}$ (`q2_r1_trees.py`); exact minimal polynomials proven at `(6, 13)` ($\deg 448$) and `(7, 15)` ($\deg 200$, $\deg P_M = 200$). |
| 14 | **`PenultStarOfHubs(t, s)`** | $q = 2,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced 4-to-3 penultimate bridge-compression stars (`star_hub_families.py`); unifies globally proven `(3, 7)` ($t=1, s=0$), odd-$m$ $r=m-2$ winners, and `PenultSpider` ($s=0$). |
| 15 | **`PenultQuadW4(k)`** | $q = 2,\; m = 4k + 5,\; r = m - 4$ | Five-variable weight-4 penultimate family (`star_hub_families.py`); matches `(9, 23)`, `(13, 35)` and upgrades `(17, 47)`. |
| 16 | **`StarOfHubs(t, s)`** | $q \ge 3,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced weight-2 bridge-tree stars (`star_hub_families.py`); unifies `Spider` ($s=0$), `InvDoubleHub` ($t=1$), `SPIDER([1,3,...,3])` ($s=1$), and `TripleHub` ($t=2$). |
| 17 | **`DirectSum(m_0, n_0)^d`** | $\gcd(m, n) = d > 1$ | Block-diagonal lift of any certified workspace or analytic seed at $(m/d, n/d)$. |

---

## 4. Upgraded Computational, Symbolic Elimination & Certification Stack

All major numerical, symbolic elimination, precision, and certification walls through $(25, 50)$ (and exact minimal polynomials through $m = 7$) have been resolved:

* **`find_opt.py` (Riemannian Smooth-Max L-BFGS + Newton-SLP):**
  * *Phase 1:* $O(n m^2)$ Riemannian L-BFGS on $V_m(\mathbb{R}^n)$ with polar retraction, projected vector transport, and a 7-stage $(\beta, \varepsilon)$ homotopy down to $\varepsilon \sim 2 \times 10^{-7}$.
  * *Phase 2:* Dimensionless $r_{\mathrm{tr}}$-scaled, zero-extra-row split-variable Tangent-SLP in HiGHS, paired with **quadratic Newton-SLP Stiefel feasibility restoration** to eliminate the Maratos effect on curved tiny-$\Delta$ valleys.
* **`build_ideal.py` (130-Digit Seed Handoff & Tightened Ideal Extraction):**
  * Accepts exact 130-digit `U_str` seeds directly from `seed_crystals.py` and `q2_r1_trees.py`, preserving active-set and zero-entry separation on vertices with $\Delta \sim 10^{-8}\text{--}10^{-23}$ without float64 truncation.
* **Exact Symbolic Elimination & High-Degree Minimal Polynomial Recovery (`eliminate.py` + `msolve` + `python-flint`):**
  * Uses `msolve` Gröbner/RUR computation paired with Rabinowitsch $\Delta \ne 0$ saturation (`sat_M_and_pure_q`, stripping spurious positive-dimensional $\Delta = 0$ boundary manifolds), exact $\mathbb{Z}/2\mathbb{Z}$-quotient staircase recurrences ($u = M^2$, $z_j = c_j / M^{p_j}$, $u \cdot s_u = 1$), and C-speed `python-flint` (`fmpz_poly.factor()`, `nmod_poly`).
  * For degree-$2048$ non-generic RURs (`(7, 8)`, `(7, 43)`), uses an **8-core parallel FLINT Wiedemann / Padé-GCD CRT Krylov solver** with Paterson–Stockmeyer baby-step/giant-step modular verification and a **Legendre-norm field-split test** (proving $\sqrt{\lambda} \notin \mathbb{Q}(\lambda)$ when $\deg P_M = 2\deg P_\lambda$, or recovering $P_M(M)$ directly inside $\mathbb{Q}(z_1)$ when $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$).
* **`certify.py` (Reduced-Space 100-dps Certifier, Multi-Tier Exact KKT & Scaled Polynomial Evaluation):**
  * *Reduced-space critical cone:* Eliminates locked zeros and one pivot column per active row before assembling $A_{\mathrm{red}} = A_{\mathrm{stief}} E$, shrinking dense linear algebra from $nm$ (up to $1250$) to $d_{\mathrm{red}} \in [0, 126]$ with RRQR singular-value bounds.
  * *Three-tier arbitrary-precision KKT solver (`verify_theorem_1_kkt_mp`):* Block-diagonal decomposition $\to$ $\mu_i$-normalized zero-column LP $\to$ **exact-nullspace $\mu_i$-normalized KKT LP** via complete-pivoting RREF at full `mpmath` working precision, certifying down to $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)` with KKT equality residuals $\le 4.89 \times 10^{-146}$.
  * *High-degree / high-height polynomial verification:* Caps primal/KKT/RRQR `work_dps` at `max(dps + 45 + min(max_coeff_digits, 100), 140)` while evaluating `poly_lambda` and `poly_M` in a dedicated `poly_work_dps` sized to $\lceil \log_{10}(\text{term bound}) \rceil + \text{eff\_dps} + 60$, recording scale-invariant `minpoly_lambda_rel_residual` and `minpoly_M_rel_residual` (certifying up to `(7, 43)`'s degree-`2048`, `1586`-digit $P_\lambda$ to relative residual `1.38e-1264` in `3.4 s`).
* **`run_global.py` / `solve_stratum.py` / `verify_certs.py`:** Zero-empirical-data exact global proof pipeline (`Global/`).
* **`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`, `run_m8_to_m25_ubuntu.py`, `generate_tables.py`, & `audit_table.py`:** Deterministic analytic seeder, 36-core AMD EPYC (`spencer`) campaign scheduler, archival LaTeX table generator, and automated `[I1]`–`[I5]` invariant auditing.

---

## 5. Verified Dataset Snapshot (Finalized $1 \le m \le 25,\; m < n \le 50$ & 100% $m \le 7$ Polynomial Closure)

| Source / Metric | Verified Result | Notes |
| :--- | :---: | :--- |
| **`Global/` (exact global proofs)** | **109** | `0` invariant violations across `[I1]`–`[I5]`. |
| **`Local/` (100-dps unreduced certs)** | **925 / 925 (100%)** | Complete coverage of $1 \le m \le 25,\; m < n \le 50$; `0` missing; uniform `precision_dps = 100`. |
| **Certification & Regime Breakdown** | **925 / 925 `REGIME_A_SHARP_VERTEX`** | `local_optimality_certified = True` for all 925 pairs; `0` primal, Theorem A, KKT, SONC, or SOSC failures. |
| **Epistemic Status Breakdown** | **121 / 201 / 603** | `121` `EXACT_GLOBAL_PROVEN`, `201` `EXACT_LOCAL_CERTIFIED`, and `603` `NUMERICAL_ONLY` (`322 / 925` carry exact minimal polynomials `poly_lambda` and `elim_*.json`, achieving **100% closure (`322 / 322`)** across all pairs in $1 \le m \le 7,\; m < n \le 50$, collapsing to **`59` unique algebraic surpluses $P_\Delta$**). |
| **Worst Numerical Residuals** | **$\le 9.95 \times 10^{-116}$** | Worst Stiefel residual `9.948e-116` at `(17, 28)`; worst KKT equality residual `4.889e-146` at `(24, 49)`; smallest active $\mu_i = 2.791 \times 10^{-23}$ at `(25, 26)`. |
| **`Merged` Invariant Audit ($m \le 25,\; n \le 50$)** | **950 entries, `0` violations** | `925` pairs ($m < n$) + `25` diagonal ($n = m$); `0` violations across `[I1]`–`[I5]` for `Local/`, `Global/`, and `Merged`. |
| **Historical `ResultsCombinedOrig.txt` Audit** | **791 entries, `135` violations** | `15` `[I1]` monotonicity, `15` `[I2]` floor/trace, `34` `[I3]` forward peeling, `32` `[I4]` direct-sum floor, `39` `[I5]` analytic witness. |
| **Head-to-Head vs. `ResultsCombinedOrig.txt`** | **197–0 (`NEW` wins)** | Across `767` overlapping pairs (`|dl| > 1e-8`): `197` strict `Local/`/`Global/` improvements (up to $\Delta\lambda = +6.134 \times 10^{-3}$ at `(15, 39)`), `570` ties within `1e-8` (max sub-threshold `|dl| = 7.273e-9`), `0` regressions (`LOCAL_BASIN_TRAP = 0`), plus `158` net-new pairs in $m < n \le 50$. |
| **`[I4]` Rational Scale-Invariance** | **950 / 950** | `composite > reduced sub-block: 0` across the entire $m \le 25,\; n \le 50$ table. |

### Notable Concrete Discoveries
* **Complete 322 / 322 exact minimal polynomial closure for $1 \le m \le 7,\; m < n \le 50$ (`59` unique $P_\Delta$):**
  * **Exact odd-$m$ staircase power-of-two laws:** `Codim1Staircase(m)` satisfies $\deg P_\lambda = 2^{2m-4}$ (`4, 64, 1024` for $m = 3, 5, 7$) with $\deg P_M = 2\deg P_\lambda$ and $c_0(P_\Delta) = 1$; `BalancedStaircase(m, (m-1))` satisfies $\deg P_\lambda = 2^{2m-3}$ (`8, 128, 2048` for $m = 3, 5, 7$), is **monic in $\Delta$** ($\mathrm{lc}(P_\Delta) = 1$), and exhibits exact field collapse $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$ ($\deg P_M = \deg P_\lambda$). Peak polynomial in the atlas is `(7, 43)` with $\deg P_\lambda = \deg P_M = 2048$ and `1185`-digit $P_\Delta$ height (`1586`-digit $P_\lambda$ height).
  * **Even-$m$ staircase doubling:** `BalancedStaircase(m, (m-1))` exactly doubles `Codim1Staircase(m)` at both $m = 4$ (`14 → 28`) and $m = 6$ (`248 → 496`, `358`-digit $P_\Delta$ height).
  * **`Leaf2Staircase(m, q = m - 2)` exact algebraic ladder:** `(5, 16)` $\deg 80$ ($\deg P_M = 80$), `(6, 25)` $\deg 256$ ($\deg P_M = 512$), and `(7, 36)` $\deg 1088$ ($\deg P_M = 2176$, `735`-digit $P_\Delta$ height).
  * **Low-degree crystallized ceiling:** Every crystallized residue across $1 \le m \le 7$ collapses to $\deg P_\Delta \in \{1, 2, 4\}$.
* **Exact `BinaryDeficitTree` ($q = 2, r = 1$) ladder on $(m, 2m + 1)$:**
  * Proven exact minimal polynomials at `(6, 13)` ($\deg P_\lambda = 448$, $\deg P_M = 896$, `216`-digit $P_\Delta$) and `(7, 15)` ($\deg P_\lambda = \deg P_M = 200$, `101`-digit $P_\Delta$).
  * The 4-column atomic block $K_4(P_2, P_1)$ reproduces the numerically discovered `(16, 33)` vertex to full 50-digit storage precision (`|diff| = 3.38e-50`), strictly improves `(17, 35)` and `(18, 37)` ($\Delta = 2.390 \times 10^{-7}$), and certifies `(19, 39)`–`(24, 49)` at 100 dps ($\Delta = 1.496 \times 10^{-7} \to 1.747 \times 10^{-8}$, smooth decay $\Delta_{m-1}/\Delta_m \approx 1.50\text{--}1.60$).
* **Balanced multi-hub unification & 8 new $q = 2$ records (`star_hub_families.py`):** `PenultStarOfHubs(t, s)` and `PenultQuadW4(k)` unify globally proven `(3, 7)` with 19 existing $q = 2$ vertices and strictly upgrade 8 pairs at 100 dps: `(11, 31)`, `(13, 37)`, `(15, 43)`, `(17, 42)`, `(17, 45)`, `(17, 47)`, `(17, 48)`, and `(17, 49)`; `StarOfHubs(t, s)` unifies all balanced $q \ge 3$ multi-hub bridge trees.
* **7 new coprime analytic records at $m = 9, 11$:** `(9, 31)`, `(9, 40)`, `(9, 49)` via `Spider(9, r=4)` ($\Delta = 140 - 24\sqrt{34}$); `(9, 34)`, `(9, 43)` via `InvDoubleHub(9, r=7)`; `(11, 38)` via `Spider(11, r=5)`; `(11, 42)` via `InvDoubleHub(11, r=9)`.
* **Even-$m$ bridge-tree crystals at $m = 8$:** `(8, 37)` (`nnz=(1:23 2:14)`) and `(8, 43)` (`nnz=(1:29 2:14)`), both with $2(m - 1) = 14$ weight-2 bridge rows.
* **Tiny-$\Delta$ floor-collapse repairs ($m = 12 \dots 25$):** Every historical floor-collapse and monotonicity failure through `(25, 26)` is certified strictly above $\sqrt{q}$ with Stiefel residuals $\le 10^{-115}$.

---

## 6. Archival Repository State & Key Artifacts (`Symbolic/`)

The repository on `origin/main` holds the finalized dataset and documentation cleanly synchronized:

* **`Local/rupert_XXX_YYY/` (`925` directories):** Uniform archival workspaces containing `cert_*.json`, `ideal_*.json`, `find_*.json`, and `summary_*.txt` for every pair $1 \le m \le 25,\; m < n \le 50$, plus all **`322 / 322`** `elim_*.json` files for $m \le 7$.
* **`Local/rupert_m1_to_m25_n50_archival.csv`:** Machine-readable 925-row summary table with exact 50-digit $\lambda^*$ and $l^*$, epistemic status (`121 / 201 / 603`), `REGIME_A_SHARP_VERTEX` flag, residuals, $\mu_{\min}$, and `has_poly_lambda` (`322 / 925`).
* **`Local/audit_m1_to_m25_n50_complete.txt`:** Final `[I1]`–`[I5]` invariant audit (`0` violations across `950` merged entries) and **197–0** historical cross-source comparison report.
* **`Global/` (`109` exact global certificates):** Verified exact global proofs (`0` violations), plus `Global/m3_126_cores/` (`126/126` `EXACT_126_CORES_PROVEN`).
* **`Docs/`:** Complete LaTeX/PDF milestone library (`generalized_rupert_m1`, `m2`, `m3_milestone1`–`4`, `rupert_m3_summary`, updated `rupert_m1_to_m7_atlas.{md,tex,pdf}`, `rupert_m1_to_m25_n50_tables.{tex,pdf}` + modular `Docs/tables/*.tex`, `rupert_poly_degree_map.{pdf,png}`, `research_notes_algebraic_rupert`, `rupert_master_roadmap.md`, `m4_feasibility_assessment.md`, and this handoff brief).

---

## 7. Context for the Two Collaborative Papers (with Greg Huber)

* **Campaign status:** Both the $1 \le m \le 25,\; m < n \le 50$ local certification campaign (`925 / 925`) and the $1 \le m \le 7,\; m < n \le 50$ exact minimal polynomial closure (`322 / 322`) are **complete and archival-ready**, providing a clean frozen baseline for manuscript drafting, theorem polishing, and table generation.
* **Open editorial decisions for the Papers chat:**
  1. Finalize the exact thematic boundary and division of theorems/tables between **Paper 1** and **Paper 2**.
  2. Choose the exact dataset presentation scope (e.g., complete `322 / 322` $m \le 7$ exact algebraic catalog + `59` unique $P_\Delta$ degree map + universal analytic families for all $m$, supplemented by the complete `925`-pair $m \le 25,\; n \le 50$ invariant audit, Rational Scale-Invariance evidence, and `BinaryDeficitTree` ladder).
  3. Align notation ($f(m,n)$ vs. $l(m,n)$ vs. $\lambda(m,n)$, $M^*(m,n)$, active-set/bridge-tree/deficit-tree terminology) with Greg's existing drafts.
