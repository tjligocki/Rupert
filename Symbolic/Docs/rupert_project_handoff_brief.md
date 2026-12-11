# Generalized Prince Rupert Problem — Research State & Handoff Brief

*Prepared as a self-contained reference source for manuscript drafting (with Greg Huber). Reflects the finalized, archival-verified **925-pair** dataset for $1 \le m \le 25,\; m < n \le 50$, the consolidated **`803 / 925` (`86.8%`, `290` unique $P_\Delta$)** exact algebraic minimal polynomial archive (including **100% closure for $1 \le m \le 8$ (`364 / 364`)**, **`546 / 559` (`97.7%`) for $m \le 13$**, and **`257 / 366` (`70.2%`) for $m > 13$**), and the archival checkpoint prior to focusing exclusively on the remaining `13` pairs in $m \le 13$ (December 11, 2026).*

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
| 10 | **`Codim1Staircase(m)`** | $(m, m + 1)$ ($q = 1, r = 1$) | Exact lower-triangular staircase with $9^{-m}$ decay; odd $m$ follows $\deg P_\lambda = 2^{2m-4}$ (`4, 64, 1024`), even $m$ extends $2^{2m-4} - 2^{m-3}$ across $m = 4, 6, 8$ (`14, 248, 4064`), all with $c_0(P_\Delta) = 1$ and $\deg P_M = 2\deg P_\lambda$. |
| 11 | **`Leaf2Staircase(m, q = m - 2)`** | $q = m - 2,\; r = 1$ ($m \ge 5$) | Rank-1 staircase terminated by a 2-column leaf block $L_2$: `(5, 16)` $\deg 80$, `(6, 25)` $\deg 256$, `(7, 36)` $\deg 1088$, and `(8, 49)` $\deg 4096$ ($\deg P_M = 8192$, `2400`-digit $P_\Delta$). |
| 12 | **`MultiBranchStaircase`** | $r \ge 1$ (connected multi-branch) | Connected multi-branch staircase ladder closing intermediate $r = 1$ and $r \ge 2$ gaps (`(7, 9)`, `(7, 10)`, etc.). |
| 13 | **`BinaryDeficitTree(m, q, r=1)`** | $(m, qm + 1),\; m \ge 6$ | Exact rank-1 Gram-deficit ($I - U^T U = w w^T$) merge trees over atomic blocks $\{S_1, L_2, K_3, K_4, P_2, P_1, P_0, B_{\mathrm{sym}}\}$ (`q2_r1_trees.py`, `Local/universal_F_K3.json`); exact polynomials proven at `(6, 13)` ($\deg 448$), `(7, 15)` ($\deg 200$), `(10, 21)` ($\deg 4096$), `(10, 41)` ($\deg 4864$), and `(12, 49)` ($\deg 7168$). |
| 14 | **`PenultStarOfHubs(t, s)`** | $q = 2,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced 4-to-3 penultimate bridge-compression stars (`star_hub_families.py`); unifies globally proven `(3, 7)` ($t=1, s=0$), odd-$m$ $r=m-2$ winners, and `PenultSpider` ($s=0$). |
| 15 | **`PenultQuadW4(k)`** | $q = 2,\; m = 4k + 5,\; r = m - 4$ | Five-variable weight-4 penultimate family (`star_hub_families.py`); matches `(9, 23)`, `(13, 35)` and upgrades `(17, 47)`. |
| 16 | **`StarOfHubs(t, s)`** | $q \ge 3,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced weight-2 bridge-tree stars (`star_hub_families.py`); unifies `Spider` ($s=0$), `InvDoubleHub` ($t=1$), `SPIDER([1,3,...,3])` ($s=1$), and `TripleHub` ($t=2$). |
| 17 | **`DirectSum(m_0, n_0)^d`** | $\gcd(m, n) = d > 1$ | Block-diagonal lift of any certified workspace or analytic seed at $(m/d, n/d)$ (e.g. `(16, 18)`, `(20, 42)`, `(24, 27)`). |

---

## 4. Upgraded Computational, Symbolic Elimination & Certification Stack

All major numerical, precision, certification, and high-degree elimination walls through $(25, 50)$ have been resolved:

* **`find_opt.py` (Riemannian Smooth-Max L-BFGS + Newton-SLP):**
  * *Phase 1:* $O(n m^2)$ Riemannian L-BFGS on $V_m(\mathbb{R}^n)$ with polar retraction, projected vector transport, and a 7-stage $(\beta, \varepsilon)$ homotopy down to $\varepsilon \sim 2 \times 10^{-7}$.
  * *Phase 2:* Dimensionless $r_{\mathrm{tr}}$-scaled, zero-extra-row split-variable Tangent-SLP in HiGHS, paired with **quadratic Newton-SLP Stiefel feasibility restoration** to eliminate the Maratos effect on curved tiny-$\Delta$ valleys.
* **`build_ideal.py` (130-Digit Seed Handoff & Tightened Ideal Extraction):**
  * Accepts exact 130-digit `U_str` seeds directly from `seed_crystals.py` and `q2_r1_trees.py`, preserving active-set and zero-entry separation on vertices with $\Delta \sim 10^{-8}\text{--}10^{-23}$ without float64 truncation.
* **Exact Symbolic Elimination & High-Degree Minimal Polynomial Recovery (`eliminate.py`, `sweep_exact_range.py`, `solve_wchain_matrix_crt.py`, `solve_codim1_89_crt.py`):**
  * *Modular `msolve` + FLINT CRT:* Combines Rabinowitsch $\Delta \ne 0$ saturation, $\mathbb{Z}/2\mathbb{Z}$-quotient and wide ratio-cluster reductions, multi-core `msolve` modular F4/RUR evaluation, parallel rational reconstruction, and C-speed `python-flint` (`fmpz_poly.factor()`, `nmod_poly`) verification (handling up to `deg_k = 2560` systems such as `(11, 35)`, `(18, 43)`, `(18, 49)` and `(13, 15)` `deg_k = 2048`).
  * *Pure-FLINT `w`-Chain, Commuting-Matrix Schur-Complement & Staircase Padé-CRT:* Bypasses Gröbner bases altogether on rank-1 merge trees and staircases by pushing monic polynomials through quadratic merge / closure recurrences or $32 \times 32$ commuting-matrix companion blocks over the universal degree-8 $K_3$ block polynomial `Local/universal_F_K3.json` (plus a validated quotient-field resultant engine over $\mathbb{F}_p[w]/(f_j(w))$). Fast subproduct-tree interpolation + Padé rational reconstruction over primes $p \equiv 3 \pmod 4$ (or $p \equiv 7 \pmod 8$) certified `(8, 9)` ($\deg 4064$, `12.1 min`), `(8, 49)` ($\deg 4096$, `6.3 min`), `(10, 21)` ($\deg 4096$, `23.4 min`), and `(12, 49)` ($\deg 7168$, `59.8 min`) on an 8-core laptop.
* **`certify.py` (Reduced-Space 100-dps Certifier, Multi-Tier Exact KKT & Scaled Polynomial Evaluation):**
  * *Reduced-space critical cone:* Eliminates locked zeros and one pivot column per active row before assembling $A_{\mathrm{red}} = A_{\mathrm{stief}} E$, shrinking dense linear algebra from $nm$ (up to $1250$) to $d_{\mathrm{red}} \in [0, 126]$ with RRQR singular-value bounds.
  * *Three-tier arbitrary-precision KKT solver (`verify_theorem_1_kkt_mp`):* Block-diagonal decomposition $\to$ $\mu_i$-normalized zero-column LP $\to$ **exact-nullspace $\mu_i$-normalized KKT LP** via complete-pivoting RREF at full `mpmath` working precision, certifying down to $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)` with KKT equality residuals $\le 4.89 \times 10^{-146}$.
  * *High-degree / high-height polynomial verification:* Caps primal/KKT/RRQR `work_dps` while evaluating `poly_lambda` and `poly_M` in a dedicated `poly_work_dps`, certifying up to `(12, 49)`'s degree-`7168`, `5802`-digit $P_\lambda$ to relative residual `1.45e-5904`.
* **`run_global.py` / `solve_stratum.py` / `verify_certs.py`:** Zero-empirical-data exact global proof pipeline (`Global/`).
* **`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`, `run_m8_to_m25_ubuntu.py`, `generate_tables.py`, `plot_poly_degree_map.py`, `plot_lambda_families.py`, & `audit_table.py`:** Deterministic analytic seeder, 36-core AMD EPYC (`spencer`) campaign scheduler, archival LaTeX table generator, degree-map/family plotters, and automated `[I1]`–`[I5]` invariant auditing.

---

## 5. Verified Dataset Snapshot (Finalized $1 \le m \le 25,\; m < n \le 50$ & `803 / 925` Polynomial Archive)

| Source / Metric | Verified Result | Notes |
| :--- | :---: | :--- |
| **`Global/` (exact global proofs)** | **109** | `0` invariant violations across `[I1]`–`[I5]`. |
| **`Local/` (100-dps unreduced certs)** | **925 / 925 (100%)** | Complete coverage of $1 \le m \le 25,\; m < n \le 50$; `0` missing; uniform `precision_dps = 100`. |
| **Certification & Regime Breakdown** | **925 / 925 `REGIME_A_SHARP_VERTEX`** | `local_optimality_certified = True` for all 925 pairs; `0` primal, Theorem A, KKT, SONC, or SOSC failures. |
| **Epistemic Status Breakdown** | **157 / 646 / 122** | `157` `EXACT_GLOBAL_PROVEN`, `646` `EXACT_LOCAL_CERTIFIED`, and `122` `NUMERICAL_ONLY` (**`803 / 925`** = `86.8%` carry exact minimal polynomials `poly_lambda`, collapsing to **`290` unique algebraic surpluses $P_\Delta$**). |
| **Polynomial Coverage by Subdomain** | **$m \le 8$: `364/364` · $m \le 13$: `546/559` · $m > 13$: `257/366`** | **100%** closed through $m = 8$; **`97.7%`** (`174` unique $P_\Delta$, `13` open) for $m \le 13$; **`70.2%`** archived for $m > 13$. |
| **Worst Numerical Residuals** | **$\le 9.95 \times 10^{-116}$** | Worst Stiefel residual `9.948e-116` at `(17, 28)`; worst KKT equality residual `4.889e-146` at `(24, 49)`; smallest active $\mu_i = 2.791 \times 10^{-23}$ at `(25, 26)`. |
| **`Merged` Invariant Audit ($m \le 25,\; n \le 50$)** | **950 entries, `0` violations** | `925` pairs ($m < n$) + `25` diagonal ($n = m$); `0` violations across `[I1]`–`[I5]` for `Local/`, `Global/`, and `Merged`. |
| **Historical `ResultsCombinedOrig.txt` Audit** | **791 entries, `135` violations** | `15` `[I1]` monotonicity, `15` `[I2]` floor/trace, `34` `[I3]` forward peeling, `32` `[I4]` direct-sum floor, `39` `[I5]` analytic witness. |
| **Head-to-Head vs. `ResultsCombinedOrig.txt`** | **197–0 (`NEW` wins)** | Across `767` overlapping pairs (`|dl| > 1e-8`): `197` strict `Local/`/`Global/` improvements (up to $\Delta\lambda = +6.134 \times 10^{-3}$ at `(15, 39)`), `570` ties within `1e-8` (max sub-threshold `|dl| = 7.273e-9`), `0` regressions (`LOCAL_BASIN_TRAP = 0`), plus `158` net-new pairs in $m < n \le 50$. |
| **`[I4]` Rational Scale-Invariance** | **950 / 950** | `composite > reduced sub-block: 0` across the entire $m \le 25,\; n \le 50$ table. |

### Notable Concrete Discoveries
* **100% Exact Minimal Polynomial Closure Through $m \le 8$ (`364 / 364`) & `97.7%` Through $m \le 13$ (`546 / 559`):**
  * **Peak certified polynomial:** `(12, 49)` ($L_2 + K_3^3$) achieves $\deg P_\lambda = 7168$, $\deg P_M = 14336$, `3760`-digit $P_\Delta$ height (`5802`-digit $P_\lambda$ height), proven $\mathbb{Z}$-irreducible by FLINT (`stiefel = 5.35e-196`, `rel_k = 1.45e-5904`).
  * **Staircase degree laws extended to $m = 8$:** `Codim1Staircase(m)` satisfies $\deg P_\lambda = 2^{2m-4}$ for odd $m \in \{3, 5, 7\}$ (`4, 64, 1024`) and $2^{2m-4} - 2^{m-3}$ for even $m \in \{4, 6, 8\}$ (`14, 248, 4064`, with `(8, 9)` certified at `h_D = 1937d` and lifted to `(16, 18)` and `(24, 27)`); `BalancedStaircase(m, m - 1)` hits `8, 128, 2048` (monic in $\Delta$, $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$) for odd $m = 3, 5, 7$ and doubles `Codim1Staircase` at $m = 4, 6$ (`28, 496`).
  * **`Leaf2Staircase(m, q = m - 2)` exact algebraic ladder:** `(5, 16)` $\deg 80$ ($\deg P_M = 80$), `(6, 25)` $\deg 256$ ($\deg P_M = 512$), `(7, 36)` $\deg 1088$ ($\deg P_M = 2176$), and `(8, 49)` $\deg 4096$ ($\deg P_M = 8192$, `2400`-digit $P_\Delta$).
  * **High-degree $m = 9 \dots 25$ milestones:** `(10, 41)` ($\deg 4864$), `(10, 21)` & `(20, 42)` ($K_3^2 + L_2$, $\deg 4096$, `2026`-digit $P_\Delta$), `(11, 35)` / `(18, 43)` / `(18, 49)` ($\deg 2560$), `(13, 15)` ($\deg 2048$, `1498`-digit $P_\Delta$), `(18, 41)` ($\deg 1920$), `(9, 28)` ($\deg 1568$), `(9, 19)` ($\deg 1520$), `(8, 25)` ($\deg 1264$), `(13, 33)` ($\deg 896$), and `(15, 23)` ($\deg 780$).
  * **Remaining `13` open pairs in $m \le 13$:** Five `Codim1Staircase` boundary pairs `(9, 10)`–`(13, 14)`, two non-$r = 1$ pairs `(11, 37)` (running on `spencer`, target $\deg 2560$) and `(13, 28)`, and six $r = 1, q \ge 2$ trees `(11, 23)`, `(11, 34)`, `(12, 25)`, `(12, 37)`, `(13, 27)`, and `(13, 40)` — of which `(11, 34)`, `(13, 40)`, `(12, 25)`, and `(13, 27)` have exact closed-form $\{S_1, L_2, K_3, B_{\mathrm{sym}}\}$ tree equations verified to ~46–47 digits (`7.3e-47` to `9.8e-46`).
* **Exact `BinaryDeficitTree` ($q = 2, r = 1$) ladder on $(m, 2m + 1)$:**
  * Proven exact minimal polynomials at `(6, 13)` ($\deg 448$), `(7, 15)` ($\deg 200$), `(8, 17)`, `(9, 19)` ($\deg 1520$), and `(10, 21)` ($\deg 4096$).
  * The 4-column atomic block $K_4(P_2, P_1)$ reproduces `(16, 33)` to full 50-digit precision (`3.38e-50`), strictly improves `(17, 35)` and `(18, 37)` ($\Delta = 2.390 \times 10^{-7}$), and certifies `(19, 39)`–`(24, 49)` at 100 dps ($\Delta = 1.496 \times 10^{-7} \to 1.747 \times 10^{-8}$, smooth decay $\Delta_{m-1}/\Delta_m \approx 1.50\text{--}1.60$).
* **Balanced multi-hub unification & 8 new $q = 2$ records (`star_hub_families.py`):** `PenultStarOfHubs(t, s)` and `PenultQuadW4(k)` unify globally proven `(3, 7)` with 19 existing $q = 2$ vertices and strictly upgrade 8 pairs at 100 dps: `(11, 31)`, `(13, 37)`, `(15, 43)`, `(17, 42)`, `(17, 45)`, `(17, 47)`, `(17, 48)`, and `(17, 49)`; `StarOfHubs(t, s)` unifies all balanced $q \ge 3$ multi-hub bridge trees.
* **Tiny-$\Delta$ floor-collapse repairs ($m = 12 \dots 25$):** Every historical floor-collapse and monotonicity failure through `(25, 26)` is certified strictly above $\sqrt{q}$ with Stiefel residuals $\le 10^{-115}$.

---

## 6. Archival Repository State & Key Artifacts (`Symbolic/`)

The repository on `origin/main` holds the consolidated `803 / 925` dataset, compact certificates, tables, figures, and documentation:

* **`Local/rupert_XXX_YYY/` (`925` directories):** Uniform archival workspaces containing `cert_*.json`, `ideal_*.json`, `find_*.json`, and `summary_*.txt` for every pair $1 \le m \le 25,\; m < n \le 50$ (`803 / 925` with exact `poly_lambda`; `deg > 64` certificates stored in lossless Compact B format keeping max file size at `35.19 MB`; heavy regenerable `Local/crt_*` checkpoints and duplicate high-degree `elim_*.json` dumps are gitignored).
* **`Local/universal_F_K3.json`:** Exact universal degree-8 polynomial $F_{K3}(w, \Delta)$ for the 3-column $K_3$ Gram-deficit block.
* **`Local/rupert_m1_to_m25_n50_archival.csv`:** Machine-readable 925-row summary table with exact 50-digit $\lambda^*$ and $l^*$, epistemic status (`157 / 646 / 122`), `REGIME_A_SHARP_VERTEX` flag, residuals, $\mu_{\min}$, and `has_poly_lambda` (`803 / 925`).
* **`Local/audit_m1_to_m25_n50_complete.txt`:** Final `[I1]`–`[I5]` invariant audit (`0` violations across `950` merged entries) and **197–0** historical cross-source comparison report.
* **`Global/` (`109` exact global certificates):** Verified exact global proofs (`0` violations), plus `Global/m3_126_cores/` (`126/126` `EXACT_126_CORES_PROVEN`).
* **`Docs/`:** Complete LaTeX/PDF milestone library (`generalized_rupert_m1`, `m2`, `m3_milestone1`–`4`, `rupert_m3_summary`, `rupert_m1_to_m7_atlas.{md,tex,pdf}`, `rupert_m1_to_m25_n50_tables.{tex,pdf}` + modular `Docs/tables/*.tex`, `rupert_poly_degree_map.{pdf,png}` [$m \le 25$], `rupert_poly_degree_map_m13.{pdf,png}` [$m \le 13$], `rupert_lambda_by_mr_{combined,panels}.{pdf,png}`, `research_notes_algebraic_rupert`, `rupert_master_roadmap.md`, `m4_feasibility_assessment.md`, and this handoff brief).

---

## 7. Context for the Two Collaborative Papers (with Greg Huber)

* **Campaign status:** The $1 \le m \le 25,\; m < n \le 50$ local certification campaign (`925 / 925`) and the consolidated **`803 / 925`** exact minimal polynomial archive (**100%** through $m \le 8$, **`97.7%`** through $m \le 13$, **`70.2%`** for $m > 13$) are **archived and publication-ready**, while targeted algebraic work continues only on the last `13` pairs in $m \le 13$.
* **Open editorial decisions for the Papers chat:**
  1. Finalize the exact thematic boundary and division of theorems/tables between **Paper 1** and **Paper 2**.
  2. Choose the exact dataset presentation scope (e.g., complete $m \le 8$ exact algebraic catalog + $m \le 13$ / $m \le 25$ degree maps + `290` unique $P_\Delta$ + universal analytic families, supplemented by the complete `925`-pair $m \le 25,\; n \le 50$ invariant audit, Rational Scale-Invariance evidence, and `BinaryDeficitTree` ladder).
  3. Align notation ($f(m,n)$ vs. $l(m,n)$ vs. $\lambda(m,n)$, $M^*(m,n)$, active-set/bridge-tree/deficit-tree terminology) with Greg's existing drafts.
