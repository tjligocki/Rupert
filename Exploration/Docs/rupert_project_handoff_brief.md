# Generalized Prince Rupert Problem — Research State & Handoff Brief

*Prepared as a self-contained reference source for manuscript drafting (with Greg Huber). Reflects the finalized, archival-verified **925-pair** dataset for $1 \le m \le 25,\; m < n \le 50$, the consolidated **`815 / 925` (`88.1%`, `298` unique $P_\Delta$)** full-CRT exact algebraic minimal polynomial archive (including **100% closure for $1 \le m \le 10$ (`445 / 445`)**, **`483 / 484` (`99.8%`) for $m \le 11$**, **`554 / 559` (`99.1%`, `182` unique $P_\Delta$) for $m \le 13$**, and **`261 / 366` (`71.3%`) for $m > 13$**), unconditional full-CRT certification of `(9, 10)`–`(11, 12)` up to $\deg P_\lambda = 262{,}144$ / $\deg P_M = 524{,}288$, **unconditional algebraic, irreducibility, field-split, and Galois certification of `(12, 13)` at $\deg P_\lambda = 1{,}048{,}064$ / $\deg P_M = 2{,}096{,}128$ without full CRT expansion** (via the all-$m$ resultant degree theorem in `Docs/codim1_staircase_degree_proof.{tex,pdf}` + 4-prime C-FLINT DDF + 18-prime Legendre sweep), and the off-repo `~/RupertData/` external blob layer (updated December 27, 2026, post-Wave-2A/2B `943f1e1` + `Exploration/` reorg: `Local/` holds `2,200` certified workspaces for $1 \le m \le 25,\; m \le n \le 100$ with `1,903 / 2,200` [`86.50%`] exact minimal polynomials [`819 / 925` live for $m < n \le 50$, `1,059 / 1,250` for $51 \le n \le 100$], `135` verified off-repo blobs [`25.28 GiB`], `211` `Global/` proofs closing $m = 1, 2$ through $n = 100$, and $m = 1..9$ [`864 / 864`] 100% closed through $n = 100$; compute fleet documented in `Docs/rupert_compute_fleet.md`).*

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
| 2 | **`HubStar(m, r = m - 1)`** | $m \ge 2,\; q \ge 1$ | Universal $K_{1, m-1}$ star with $2(m-1)$ bridges; unified formula $\lambda = q + (m-1)/(\sqrt{m}+\sqrt{2})^2$; exact quadratic (exact rational whenever $2m$ is a square, e.g. `(18, 35) = 49/32`). |
| 3 | **`InvHubStar(m, r = 1)`** | $m \ge 2,\; q \ge 2m - 3$ | Delayed inverted $K_{1, m-1}$ star; exact quadratic. |
| 4 | **`Spider(2k+1, r = k)`** | odd $m = 2k+1,\; q \ge 3$ | Universal $k$-leg Spider $S(2,\dots,2)$; exact quadratic when $k$ is a square (e.g. $m = 9, k = 4$: $\Delta = 140 - 24\sqrt{34}$), quartic otherwise. |
| 5 | **`InvSpider(2k+1, r = k+1)`** | odd $m = 2k+1,\; q \ge 2k - 1$ | Inverted $k$-leg Spider; quartic/algebraic. |
| 6 | **`DoubleHub(2k+1, r = 2)`** | odd $m \ge 5,\; q \ge 2k - 1$ | Symmetric Double-Hub bridge tree (quartic at $m = 7$). |
| 7 | **`InvDoubleHub(2k+1, r = m-2)`** | odd $m \ge 5,\; q \ge 3$ | Inverted Double-Hub bridge tree (quartic at $m = 7$). |
| 8 | **`Odd2m2(m, r = m - 2)`** | odd $m \ge 5,\; q \ge 1$ | Quadratic family with 4 weight-3 rows; turns **exact rational** whenever $m = s^2 + s + 1$ (e.g. `(7, 12) = 98/81`, `(13, 24) = 162/121`, `(21, 40) = 242/169`). |
| 9 | **`BalancedStaircase(m, r = 1)`** | $m \ge 3,\; m - 1 \le q \le 2m - 4$ | Equipartition of $m - 1$ spokes into $k = q - m + 2$ disjoint staircase blocks. At $q = m - 1$, odd $m$ follows $\deg P_\lambda = \deg P_M = 2^{2m-3}$ (`8, 128, 2048` for $m = 3, 5, 7$, monic in $\Delta$); even $m$ doubles `Codim1Staircase` (`28, 496` for $m = 4, 6$). |
| 10 | **`Codim1Staircase(m)`** | $(m, m + 1)$ ($q = 1, r = 1$) | Exact lower-triangular staircase with $9^{-m}$ decay; all-$m$ resultant degree & $\mathrm{lc}/c_0 = 2^{e_m}$ law proven unconditionally (`Docs/codim1_staircase_degree_proof.tex`), with full-CRT certification through $m = 11$ and unconditional modular-DDF + Legendre certification at $m = 12$: odd $m$ has $\deg P_\lambda = 2^{2m-4}$ (`4, 64, 1024, 16384, 262144`) and even $m$ has $2^{2m-4} - 2^{m-3}$ (`14, 248, 4064, 65408, 1048064`), with $\mathbb{Q}(M) = \mathbb{Q}(\lambda, \sqrt{2})$ and $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda)$. |
| 11 | **`Leaf2Staircase(m, q = m - 2)`** | $q = m - 2,\; r = 1$ ($m \ge 5$) | Rank-1 staircase terminated by a 2-column leaf block $L_2$: `(5, 16)` $\deg 80$, `(6, 25)` $\deg 256$, `(7, 36)` $\deg 1088$, and `(8, 49)` $\deg 4096$ ($\deg P_M = 8192$, `2400`-digit $P_\Delta$). |
| 12 | **`MultiBranchStaircase`** | $r \ge 1$ (connected multi-branch) | Connected multi-branch staircase ladder closing intermediate $r = 1$ and $r \ge 2$ gaps (`(7, 9)`, `(7, 10)`, etc.). |
| 13 | **`BinaryDeficitTree(m, q, r=1)`** | $(m, qm + 1),\; m \ge 6$ | Exact rank-1 Gram-deficit ($I - U^T U = w w^T$) merge trees over atomic blocks $\{S_1, L_2, K_3, K_4, P_2, P_1, P_0, B_{\mathrm{sym}}\}$ (`q2_r1_trees.py`, `Local/universal_F_K3.json`); exact polynomials proven at `(6, 13)` ($\deg 448$), `(7, 15)` ($\deg 200$), `(10, 21)` ($\deg 4096$), `(10, 41)` ($\deg 4864$), and `(12, 49)` ($\deg 7168$). |
| 14 | **`PenultStarOfHubs(t, s)`** | $q = 2,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced 4-to-3 penultimate bridge-compression stars (`star_hub_families.py`); unifies globally proven `(3, 7)` ($t=1, s=0$), odd-$m$ $r=m-2$ winners, and `PenultSpider` ($s=0$). |
| 15 | **`PenultQuadW4(k)`** | $q = 2,\; m = 4k + 5,\; r = m - 4$ | Five-variable weight-4 penultimate family (`star_hub_families.py`); matches `(9, 23)`, `(13, 35)` and upgrades `(17, 47)`. |
| 16 | **`StarOfHubs(t, s)`** | $q \ge 3,\; m = (t+1)s + 2t + 1,\; r = m - (t+1)$ | Balanced weight-2 bridge-tree stars (`star_hub_families.py`); unifies `Spider` ($s=0$), `InvDoubleHub` ($t=1$), `SPIDER([1,3,...,3])` ($s=1$), and `TripleHub` ($t=2$). |
| 17 | **`DirectSum(m_0, n_0)^d`** | $\gcd(m, n) = d > 1$ | Block-diagonal lift of any certified workspace or analytic seed at $(m/d, n/d)$ (e.g. `(16, 18)`, `(18, 20)`, `(20, 22)`, `(22, 24)`). |

---

## 4. Upgraded Computational, Symbolic Elimination & Certification Stack

All major numerical, precision, certification, and ultra-high-degree elimination walls through $(25, 50)$ have been resolved:

* **`find_opt.py` (Riemannian Smooth-Max L-BFGS + Newton-SLP):**
  * *Phase 1:* $O(n m^2)$ Riemannian L-BFGS on $V_m(\mathbb{R}^n)$ with polar retraction, projected vector transport, and a 7-stage $(\beta, \varepsilon)$ homotopy down to $\varepsilon \sim 2 \times 10^{-7}$.
  * *Phase 2:* Dimensionless $r_{\mathrm{tr}}$-scaled, zero-extra-row split-variable Tangent-SLP in HiGHS, paired with **quadratic Newton-SLP Stiefel feasibility restoration** to eliminate the Maratos effect on curved tiny-$\Delta$ valleys.
* **`build_ideal.py` (130-Digit Seed Handoff & Tightened Ideal Extraction):**
  * Accepts exact 130-digit `U_str` seeds directly from `seed_crystals.py` and `q2_r1_trees.py`, preserving active-set and zero-entry separation on vertices with $\Delta \sim 10^{-8}\text{--}10^{-23}$ without float64 truncation.
* **Exact Symbolic Elimination, High-Degree CRT & Modular DDF Irreducibility Proving (`eliminate.py`, `sweep_exact_range.py`, `solve_wchain_matrix_crt.py`, `solve_codim1_*_crt.py`, `codim1_1112_worker.c`, `codim1_1213_worker.c`, `ddf_1112.c`, `prove_irred_*.py`, `probe_field_split_1213.py`, `prove_ddf_1213.py`):**
  * *Modular `msolve` + FLINT CRT:* Combines Rabinowitsch $\Delta \ne 0$ saturation, $\mathbb{Z}/2\mathbb{Z}$-quotient and wide ratio-cluster reductions, multi-core `msolve` modular F4/RUR evaluation, parallel rational reconstruction, and C-speed `python-flint` verification (handling up to `deg_k = 2560` systems such as `(11, 35)`, `(11, 37)`, `(18, 43)`, `(18, 49)` and `(13, 15)` `deg_k = 2048`).
  * *Pure-FLINT `w`-Chain, Commuting-Matrix Schur-Complement & C-FLINT MITM-CRT:* Bypasses Gröbner bases altogether on rank-1 merge trees and staircases by pushing monic polynomials through quadratic merge/closure recurrences or $32 \times 32$ commuting-matrix companion blocks over `Local/universal_F_K3.json`, at `(11, 12)` via C-FLINT 5+3 MITM over `6,920` 60-bit primes + chunked CRT + Arb IVT bracketing (`solve_codim1_1112_crt.py`, `codim1_1112_worker.c`), and at `(12, 13)` via C-FLINT 6+3 MITM (`codim1_1213_worker.c`, `probe_field_split_1213.py`).
  * *Parallel C-FLINT Distinct-Degree Factorization (DDF) Irreducibility:* Proves $\mathbb{Z}$-irreducibility via modular subset-sum degree intersection and simultaneously certifies $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda)$ and broader subfield/Galois obstructions on split primes $p \equiv 1, 7 \pmod{8}$ — achieving an **unconditional** degree-`1,048,064` irreducibility and Galois proof at `(12, 13)` without full CRT reconstruction once paired with the exact resultant degree theorem (`prove_irred_1011.py`, `prove_irred_1112.py`, `prove_ddf_1213.py`, `ddf_1112.c`, `Docs/codim1_staircase_degree_proof.tex`).
* **`certify.py` (Reduced-Space 100-dps Certifier, Multi-Tier Exact KKT & Scaled Polynomial Evaluation):**
  * *Reduced-space critical cone:* Eliminates locked zeros and one pivot column per active row before assembling $A_{\mathrm{red}} = A_{\mathrm{stief}} E$, shrinking dense linear algebra from $nm$ (up to $1250$) to $d_{\mathrm{red}} \in [0, 126]$ with RRQR singular-value bounds.
  * *Three-tier arbitrary-precision KKT solver (`verify_theorem_1_kkt_mp`):* Block-diagonal decomposition $\to$ $\mu_i$-normalized zero-column LP $\to$ **exact-nullspace $\mu_i$-normalized KKT LP** via complete-pivoting RREF at full `mpmath` working precision, certifying down to $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)` with KKT equality residuals $\le 4.89 \times 10^{-146}$.
* **Off-Repo Data Layer (`poly_io.py`, `data_manifest.json`, `sync_rupert_data.sh`, `register_1112.py`):**
  * Externalizes all $\deg > 256$ polynomial blobs (`64` `.json.gz` files, up to `12.0 GB` each) into `~/RupertData/polys/` with strict SHA-256 verification and safe resumable `rsync` syncing between `spencer` and laptop.
* **`run_global.py` / `solve_stratum.py` / `verify_certs.py`:** Zero-empirical-data exact global proof pipeline (`Global/`).
* **`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`, `qr1_trees.py`, `generate_tables.py`, `plot_poly_degree_map.py`, `plot_lambda_families.py`, & `audit_table.py`:** Deterministic analytic seeder, archival LaTeX table generator, degree-map/family plotters, and automated `[I1]`–`[I5]` invariant auditing.

---

## 5. Verified Dataset Snapshot (Finalized $1 \le m \le 25,\; m < n \le 50$, `815 / 925` Full-CRT Archive & Unconditional `(12, 13)` DDF Proof)

| Source / Metric | Verified Result | Notes |
| :--- | :---: | :--- |
| **`Global/` (exact global proofs)** | **109** | `0` invariant violations across `[I1]`–`[I5]`. |
| **`Local/` (100-dps unreduced certs)** | **925 / 925 (100%)** | Complete coverage of $1 \le m \le 25,\; m < n \le 50$; `0` missing; uniform `precision_dps = 100`. |
| **Certification & Regime Breakdown** | **925 / 925 `REGIME_A_SHARP_VERTEX`** | `local_optimality_certified = True` for all 925 pairs; `0` primal, Theorem A, KKT, SONC, or SOSC failures. |
| **Epistemic Status Breakdown (CSV / Full CRT)** | **`157` / `658` / `110`** | `157` `EXACT_GLOBAL_PROVEN`, `658` `EXACT_LOCAL_CERTIFIED`, and `110` `NUMERICAL_ONLY` (**`815 / 925`** = `88.1%` carry full CRT-expanded `poly_lambda`, collapsing to **`298` unique algebraic surpluses $P_\Delta$**). |
| **Polynomial Coverage by Subdomain (Full CRT)** | **$m \le 10$: `445/445` · $m \le 11$: `483/484` · $m \le 13$: `554/559` · $m > 13$: `261/366`** | **100%** closed through $m = 10$; **`99.8%`** through $m = 11$; **`99.1%`** (`182` unique $P_\Delta$, `5` without full CRT) for $m \le 13$; **`71.3%`** for $m > 13$. Additionally, **`(12, 13)`** is **unconditionally proven** at $\deg P_\lambda = 1{,}048{,}064$ / $\deg P_M = 2{,}096{,}128$ without full CRT (`Docs/codim1_staircase_degree_proof.tex`, `field_split_1213.json`, `ddf_1213_proof.json`). |
| **Worst Numerical Residuals** | **$\le 9.95 \times 10^{-116}$** | Worst Stiefel residual `9.948e-116` at `(17, 28)`; worst KKT equality residual `4.889e-146` at `(24, 49)`; smallest active $\mu_i = 2.791 \times 10^{-23}$ at `(25, 26)`. |
| **`Merged` Invariant Audit ($m \le 25,\; n \le 50$)** | **950 entries, `0` violations** | `925` pairs ($m < n$) + `25` diagonal ($n = m$); `0` violations across `[I1]`–`[I5]` for `Local/`, `Global/`, and `Merged`. |
| **Historical `ResultsCombinedOrig.txt` Audit** | **791 entries, `135` violations** | `15` `[I1]` monotonicity, `15` `[I2]` floor/trace, `34` `[I3]` forward peeling, `32` `[I4]` direct-sum floor, `39` `[I5]` analytic witness. |
| **Head-to-Head vs. `ResultsCombinedOrig.txt`** | **197–0 (`NEW` wins)** | Across `767` overlapping pairs (`|dl| > 1e-8`): `197` strict `Local/`/`Global/` improvements (up to $\Delta\lambda = +6.134 \times 10^{-3}$ at `(15, 39)`), `570` ties within `1e-8` (max sub-threshold `|dl| = 7.273e-9`), `0` regressions (`LOCAL_BASIN_TRAP = 0`), plus `158` net-new pairs in $m < n \le 50$. |
| **`[I4]` Rational Scale-Invariance** | **950 / 950** | `composite > reduced sub-block: 0` across the entire $m \le 25,\; n \le 50$ table. |

### Post-Wave-2A/2B Extended Dataset Snapshot ($1 \le m \le 25,\; m \le n \le 100$, Commit `943f1e1`)

| Domain / Slice | Exact Minimal Polynomials | Status Breakdown & Notes |
| :--- | :---: | :--- |
| **Diagonals ($m = n,\; 1 \le m \le 25$)** | **`25 / 25` (`100%`)** | `25` `EXACT_GLOBAL_PROVEN`, `0` missing. |
| **Core grid ($1 \le m < n \le 50$, live `Local/`)** | **`819 / 925` (`88.54%`)** | `157` `EXACT_GLOBAL_PROVEN`, `662` `EXACT_LOCAL_CERTIFIED`, `106` `NUMERICAL_ONLY` ($m \le 13$: `555/559` = `99.28%` after closing `(13, 27)` split & `(14, 47)`; frozen Dec 23 CSV/tables stand at `815 / 925`). |
| **Extended grid ($51 \le n \le 100$)** | **`1,059 / 1,250` (`84.72%`)** | `192` `EXACT_GLOBAL_PROVEN`, `867` `EXACT_LOCAL_CERTIFIED`, `191` `NUMERICAL_ONLY`. |
| **Full unified `Local/` ($m \le n \le 100$)** | **`1,903 / 2,200` (`86.50%`)** | `374` `EXACT_GLOBAL_PROVEN`, `1,529` `EXACT_LOCAL_CERTIFIED`, `297` `NUMERICAL_ONLY`; **`0` invariant violations** across all `2,200` entries. |
| **Subdomain closure ($m \le n \le 100$)** | **$m \le 9$: `864/864` · $m \le 10$: `953/955` · $m \le 13$: `1,211/1,222`** | **$m = 1..9$ 100% closed** through $n = 100$ (closed `m = 8` via `(8, 57)` & `m = 9` via `(9, 73)` deg 32,768 split); $m \le 11$: `1,041/1,045`; $m \le 12$: `1,129/1,134` (only `(12, 13)` lacks full CRT). |
| **`Global/` exact global proofs** | **`211`** | `m = 1`: `100` (`n = 1..100`), `m = 2`: `99` (`n = 2..100`), `m = 3`: `12` (`n = 3..14`) + `126/126` residual cores (`0` violations). |
| **Active Wave-2 CRT checkpoints** | **4 targets banked on disk** | `(10, 81)` (deg 65,536, 2,208 primes on `tjl-pi-pharm`), `(14, 85)` (deg 68,608, 2,160 primes on `ravioli`, `idx=0` converged 2/2), `(17, 58/75)` (deg 2,056, 342 primes) & `(25, 61/86)` (deg 4,096, 438 primes) on `spencer`. |
### Notable Concrete Discoveries
* **100% Exact Minimal Polynomial Closure Through $m \le 10$ (`445 / 445`), `99.8%` Through $m \le 11$ (`483 / 484`), `99.1%` Full-CRT Closure Through $m \le 13$ (`554 / 559`), Plus Unconditional Modular DDF Proof of `(12, 13)`:**
  * **Peak full-CRT polynomial — `(11, 12)` (lifted to `(22, 24)`):** $\deg P_\Delta = \deg P_\lambda = 262{,}144$, $\deg P_M = 524{,}288 = 2^{19}$, $c_0(P_\Delta) = 1$, $\mathrm{lc}(P_\Delta) = 2^{174592}$, `124,639`-digit $P_\Delta$ height (`118,141`-digit $P_\lambda$ height), reconstructed from `6,920` 60-bit primes via C-FLINT 5+3 MITM + chunked CRT, Arb IVT verified and polished to 200 digits, proven $\mathbb{Z}$-irreducible via 4-prime FLINT DDF subset-sum intersection ($p \in \{17, 29, 61, 73\}$), with $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda)$ certified by split primes $p = 47$ (`max_deg = 159,883`) and $p = 17$ (`max_deg = 159,425`).
  * **Peak unconditionally proven degree — `(12, 13)` (without full CRT expansion):**
    * **Unconditional all-$m$ resultant degree & code-to-proof bridge (`Docs/codim1_staircase_degree_proof.{tex,pdf}`):** Reformulating `Codim1Staircase(m)` in $s = \sqrt{2} M$ over $\mathbb{Z}[s, x]$ and applying a weighted Sylvester degree bound plus $s$-adic Puiseux root valuations proves **for every $m \ge 3$** that the cleared resultant $R_m(D) \in \mathbb{Z}[D]$ satisfies $R_m(\Delta^*) = 0$, exact degree $\deg_D R_m(D) = d_m$ ($2^{2m-4}$ for odd $m$, $2^{2m-4} - 2^{m-3}$ for even $m$; $d_{12} = 1{,}048{,}064$), and positive power-of-$2$ endpoints $\mathrm{lc}(R_m) / R_m(0) = 2^{e_m}$ (good reduction at every odd prime). Auditing `codim1_1213_worker.c` proves its `6 + 3` MITM evaluator equals $C_0 R_{12}(D) \bmod p$ ($C_0 \in 2^{\mathbb{Z}} \subset \mathbb{F}_p^\times$) identically, guaranteeing alias-free interpolation at `1,048,065` points.
    * **18-prime modular law & Legendre sweep (`Local/rupert_012_013/field_split_1213.json`, `309.57 s`):** Across 18 primes near $5 \times 10^6$ (6 each with $p \equiv 3, 5, 7 \pmod 8$), every prime confirmed exact $\deg P_\Delta = 1{,}048{,}064$, squarefreeness, 5-point fresh verification, $c_0 \ne 0$, and normalized $\mathrm{lc}(P_\Delta) \equiv 2^{699,904} \pmod p$, with **`9` simple Hensel non-square witnesses** (`0` sq / `5` nonsq for $p \equiv 3 \pmod 8$; `0` sq / `4` nonsq for $p \equiv 5 \pmod 8$; `7` sq / `0` nonsq for $p \equiv 7 \pmod 8$).
    * **4-prime parallel C-FLINT DDF proof (`Local/rupert_012_013/ddf_1213_proof.json`, `165.47 h` on `spencer`, `~28.5–29.2 GB` peak RSS/prime):** Three primes (`p = 5000263` [`13` factors, `max_deg = 359,362`], `p = 5000299` [`12` factors, `max_deg = 689,043`], `p = 5000087` [`15` factors, `max_deg = 472,683`]) collapsed the subset-sum intersection from `8,192` $\to$ `26` $\to$ **`2`** (`{0, 1,048,064}`), **unconditionally proving** $\mathbb{Q}$-irreducibility of $R_{12}(D)$, $\deg P_\lambda = 1{,}048{,}064$, $\mathrm{lc}(P_\Delta)/c_0(P_\Delta) = 2^{699,904}$, and $\sqrt{2} M^* \in \mathbb{Q}(\lambda^*)$ (hence $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$). A fourth prime `p = 5000111` ($p \equiv 7 \pmod 8$, `17` factors, `max_deg = 676,266 > 524,032`) unconditionally proves $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ and $\deg P_M = 2{,}096{,}128$.
    * **Unconditional Dedekind–Kummer Galois/subfield theorems:** Because $\mathrm{lc}(P_\Delta) \in 2^{\mathbb{Z}}$, localizing at each odd prime applies Dedekind–Kummer unconditionally: $\mathbb{Q}(\lambda^*)$ contains **no** quadratic subfield (via `5000111` and `5000299`) and **no** quartic subfield (via `5000087`'s factor of degree `337,463 > d/4 = 262,016` with $\gcd(337{,}463, 6) = 1$), and $\mathrm{Gal}(P_\Delta / \mathbb{Q}) \not\subset A_{1,048,064}$ (odd cycle counts $k \in \{13, 15, 17\}$ at `5000263`, `5000087`, `5000111`, so $\operatorname{disc}(P_\Delta)$ is not a rational square).
  * **Complete `Codim1Staircase(m)` exact algebraic laws (all-$m$ resultant theorem + unconditional irreducibility through $m = 12$):**
    * Odd $m \ge 3$: $\deg_D R_m = 2^{2m-4}$ (proven irreducible for $m \in \{3, 5, 7, 9, 11\}$: `4, 64, 1024, 16384, 262144`), $\mathrm{lc}(R_m)/R_m(0) = 2^{e_{2k+1}}$ with $e_{2k+1} = 2^{2k-1}(4^k - 1)/3$ (`2, 40, 672, 10880, 174592`).
    * Even $m \ge 4$: $\deg_D R_m = 2^{2m-4} - 2^{m-3}$ (proven irreducible for $m \in \{4, 6, 8, 10, 12\}$: `14, 248, 4064, 65408, 1048064`), $\mathrm{lc}(R_m)/R_m(0) = 2^{e_{2k}}$ with $e_{2k} = 2^{2k-3}(4^k + 5)/3$ (`14, 184, 2784, 43904, 699904`).
    * Universal invariants: $c_0(P_\Delta) = 1$ (through $m = 11$), linear height scaling $h(P_\Delta)/\deg \approx 0.475\text{--}0.476$ (through $m = 11$; projected `~498,400` digits at $m = 12$), and unconditional $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ with $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ and $\deg P_M = 2\deg P_\lambda$ through $m = 12$ (contrast with monic odd `BalancedStaircase(m, m-1)`, where $\deg P_M = \deg P_\lambda = 2^{2m-3}$ gives exact field collapse $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$).
    * Remaining $(m, m+1)$ proof & tightening targets ($m \le 12$, detailed in `Docs/rupert_theory_handoff_brief.md` Section 4.4): global optimality over $V_m(\mathbb{R}^{m+1})$ remains open for $m \ge 4$ (and local `REGIME_A_SHARP_VERTEX` certification for $4 \le m \le 12$ can be upgraded from 100-dps `mpmath` to interval-verified `flint.arb`); for `(12, 13)` specifically, proving $c_0(P_\Delta) = 1$ (via $2$-adic Newton polygons) and adding a 1D `flint.arb` IVT bracket on $g_{12}(M) = c_{11}(M) - (\sqrt{2}M - 1)$ close the last two algebraic/numerical loose ends; and immediate upgrades include certifying primitivity + $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \cong S_{d_m}$ and $\mathrm{Gal}(P_M/\mathbb{Q}) \cong S_{d_m} \times C_2$ via existing DDF spectra (Jordan $q$-cycles), exact Sturm real-root counts ($m \le 11$), and an all-$m$ Königs-linearization proof of $9^m \Delta \to C \approx 11.042549\dots$.
    * Certified direct-sum lifts: `(16, 18)` = `(8, 9)^2`, `(18, 20)` = `(9, 10)^2`, `(20, 22)` = `(10, 11)^2`, `(22, 24)` = `(11, 12)^2`, `(24, 27)` = `(8, 9)^3`.
  * **`Leaf2Staircase(m, q = m - 2)` exact algebraic ladder:** `(5, 16)` $\deg 80$ ($\deg P_M = 80$), `(6, 25)` $\deg 256$ ($\deg P_M = 512$), `(7, 36)` $\deg 1088$ ($\deg P_M = 2176$), and `(8, 49)` $\deg 4096$ ($\deg P_M = 8192$, `2400`-digit $P_\Delta$).
  * **High-degree non-codim-1 milestones ($m = 8 \dots 25$):** `(12, 25)` & `(24, 50)` ($\deg 22{,}144$, $\deg P_M = 44{,}288$, 14,330-digit $P_\lambda$), `(13, 40)` ($\deg 13{,}312$, $\deg P_M = 26{,}624$, 11,043-digit $P_\lambda$), `(12, 37)` ($\deg 11{,}264$, $\deg P_M = 22{,}528$, 9,020-digit $P_\lambda$), `(11, 34)` ($\deg 7{,}360$, $\deg P_M = 14{,}720$, 5,312-digit $P_\lambda$), `(10, 41)` ($\deg 4864$), `(10, 21)` & `(20, 42)` ($K_3^2 + L_2$, $\deg 4096$), `(11, 35)` / `(11, 37)` / `(18, 43)` / `(18, 49)` ($\deg 2560$), `(13, 15)` ($\deg 2048$), `(18, 41)` ($\deg 1920$), `(9, 19)` ($\deg 1520$), `(8, 25)` ($\deg 1264$), `(13, 33)` ($\deg 896$), and `(15, 23)` ($\deg 780$).
  * **Remaining `5` pairs without full-CRT polynomials in $m \le 13$ ($n \le 50$):** Two codim-1 staircases `(12, 13)` *(unconditionally proven via all-$m$ degree theorem + 4-prime DDF; only full-CRT coefficient expansion omitted)* and `(13, 14)`, two $q = 2, r = 1$ trees `(11, 23)` and `(13, 27)`, and one $r = 2$ pair `(13, 28)` (all seven `qr1_trees.py` upgrades in $m \le 13$ were re-certified with compact polynomials: `(8, 41)` $\deg 72$, `(9, 28)` $\deg 32$, `(12, 41)` $\deg 56$, `(12, 43)` $\deg 128$, `(12, 49)` $\deg 352$, `(13, 44)` $\deg 64$, `(13, 47)` $\deg 32$).
* **Exact `BinaryDeficitTree` ($q = 2, r = 1$) ladder on $(m, 2m + 1)$:**
  * Proven exact minimal polynomials at `(6, 13)` ($\deg 448$), `(7, 15)` ($\deg 200$), `(8, 17)`, `(9, 19)` ($\deg 1520$), and `(10, 21)` ($\deg 4096$).
  * The 4-column atomic block $K_4(P_2, P_1)$ reproduces `(16, 33)` to full 50-digit precision (`3.38e-50`), strictly improves `(17, 35)` and `(18, 37)` ($\Delta = 2.390 \times 10^{-7}$), and certifies `(19, 39)`–`(24, 49)` at 100 dps ($\Delta = 1.496 \times 10^{-7} \to 1.747 \times 10^{-8}$, smooth decay $\Delta_{m-1}/\Delta_m \approx 1.50\text{--}1.60$).
* **Balanced multi-hub unification & 8 new $q = 2$ records (`star_hub_families.py`):** `PenultStarOfHubs(t, s)` and `PenultQuadW4(k)` unify globally proven `(3, 7)` with 19 existing $q = 2$ vertices and strictly upgrade 8 pairs at 100 dps: `(11, 31)`, `(13, 37)`, `(15, 43)`, `(17, 42)`, `(17, 45)`, `(17, 47)`, `(17, 48)`, and `(17, 49)`; `StarOfHubs(t, s)` unifies all balanced $q \ge 3$ multi-hub bridge trees.
* **Tiny-$\Delta$ floor-collapse repairs ($m = 12 \dots 25$):** Every historical floor-collapse and monotonicity failure through `(25, 26)` is certified strictly above $\sqrt{q}$ with Stiefel residuals $\le 10^{-115}$.

---

## 6. Archival Repository State & Key Artifacts (`Exploration/` + `~/RupertData/`)

The repository on `origin/main` holds the consolidated `815 / 925` full-CRT dataset, lightweight certificates, `(12, 13)` unconditional modular DDF/Legendre proofs, tables, figures, and documentation, paired with an off-repo `~/RupertData/` blob store for multi-MB/multi-GB polynomials:

* **`Local/rupert_XXX_YYY/` (`2,200` directories):** Uniform archival workspaces containing `cert_*.json`, `ideal_*.json`, and `summary_*.txt` for every pair $1 \le m \le 25,\; m \le n \le 100$ (`25` diagonals + `925` for $n \le 50$ + `1,250` for $51 \le n \le 100$, of which `1,903 / 2,200` carry exact `poly_lambda`), plus `meta_*.json` and `irred_proof_*.json` for high-degree CRT/DDF certifications, and `Local/rupert_012_013/{field_split_1213.json,ddf_1213_progress.jsonl,ddf_1213_proof.json}` for `(12, 13)` (regenerable `find_*.json`, `strata_*.json`, `elim_*.json`, and `crt_*` intermediates are archived/gitignored).
* **`data_manifest.json`, `poly_io.py`, & `sync_rupert_data.sh`:** Manifest of `135` SHA-256-verified `.json.gz` polynomial blobs (`128` `poly_lambda` + `7` split `poly_M`, `25.28 GiB`, `deg > 256`) stored in `~/RupertData/polys/` (including `poly_delta_011_012.json.gz` and `poly_lambda_011_012.json.gz`, `~12.0 GB` each, `shared_by=[[11, 12], [22, 24]]`), transparent loader/verifier (`poly_io.py`), and resumable `rsync` sync helper (`sync_rupert_data.sh`).
* **`Local/universal_F_K3.json`:** Exact universal degree-8 polynomial $F_{K3}(w, \Delta)$ for the 3-column $K_3$ Gram-deficit block.
* **`Local/rupert_m1_to_m25_n50_archival.csv`:** Machine-readable 925-row summary table with exact 50-digit $\lambda^*$ and $l^*$, epistemic status (`157 / 658 / 110`), `REGIME_A_SHARP_VERTEX` flag, residuals, $\mu_{\min}$, and `has_poly_lambda` (`815 / 925`).
* **`Local/audit_m1_to_m25_n50_complete.txt`:** Final `[I1]`–`[I5]` invariant audit (`0` violations across `950` merged entries) and **197–0** historical cross-source comparison report.
* **`Global/` (`211` exact global certificates):** Verified exact global proofs (`m = 1`: `100`, `m = 2`: `99`, `m = 3`: `12`; `0` violations), plus `Global/m3_126_cores/` (`126/126` `EXACT_126_CORES_PROVEN`).
* **`Docs/`:** Complete LaTeX/PDF milestone library (`generalized_rupert_m1`, `m2`, `m3_milestone1`–`4`, `rupert_m3_summary`, `codim1_staircase_degree_proof.{tex,pdf}`, `rupert_m1_to_m7_atlas.{md,tex,pdf}`, `rupert_m1_to_m25_n50_tables.{tex,pdf}` + modular `Docs/tables/*.tex`, `rupert_poly_degree_map.{pdf,png}` [$m \le 25$], `rupert_poly_degree_map_m13.{pdf,png}` [$m \le 13$], `rupert_lambda_by_mr_{combined,panels}.{pdf,png}`, `research_notes_algebraic_rupert`, `rupert_master_roadmap.md`, `m4_feasibility_assessment.md`, `rupert_theory_handoff_brief.md`, `rupert_compute_fleet.md`, `session_log_2026_12.md`, and this handoff brief).
* **Modular code subdirectories (`Solvers/`, `GlobalProofs/`, `Tools/`, `Archive/`):** Core 4-stage pipeline, auditors, analytic families, and `poly_io.py` remain at `Exploration/` root; modular CRT/RUR solvers live in `Solvers/` (+ `Solvers/Codim1/`), $m \le 3$ global provers in `GlobalProofs/`, table/plotting utilities (including portable `plot_rupert_status_map.py`) in `Tools/`, and historical baselines in `Archive/`.

---

## 7. Context for the Two Collaborative Papers (with Greg Huber)

* **Campaign status:** The $1 \le m \le 25,\; m < n \le 50$ local certification campaign (`925 / 925`), the consolidated **`815 / 925`** full-CRT exact minimal polynomial archive (**100%** through $m \le 10$, **`99.8%`** through $m \le 11$, **`99.1%`** through $m \le 13$, **`71.3%`** for $m > 13$), the all-$m$ `Codim1Staircase` resultant degree/$\mathrm{lc}$-ratio theorem (`Docs/codim1_staircase_degree_proof.tex`), and the **unconditional** modular DDF/Legendre certification of **`(12, 13)`** ($\deg P_\lambda = 1{,}048{,}064$, $\deg P_M = 2{,}096{,}128$) are **archived and publication-ready**.
* **Open editorial decisions for the Papers chat:**
  1. Finalize the exact thematic boundary and division of theorems/tables between **Paper 1** and **Paper 2**.
  2. Choose the exact dataset presentation scope (e.g., complete $m \le 10$ exact algebraic catalog (`445 / 445`) + `(11, 12)` full-CRT peak + all-$m$ `Codim1Staircase` resultant theorem & unconditional `(12, 13)` degree-$1{,}048{,}064$ modular DDF/Galois proof + $m \le 13$ / $m \le 25$ degree maps + `298` unique $P_\Delta$ + universal analytic families, supplemented by the complete `925`-pair $m \le 25,\; n \le 50$ invariant audit, Rational Scale-Invariance evidence, and `BinaryDeficitTree` ladder).
  3. Align notation ($f(m,n)$ vs. $l(m,n)$ vs. $\lambda(m,n)$, $M^*(m,n)$, active-set/bridge-tree/deficit-tree terminology) with Greg's existing drafts.

---

## Appendix: Compute Fleet, Connectivity & Operations

The `Rupert` campaign spans four independent, non-shared-disk compute environments synchronized via GitHub (`Rupert` repo) and SHA-256-verified `~/RupertData/polys/` mirrors (`135` blobs, `25.28 GiB`, mirrored across `spencer` and `ravioli`, syncable via `./sync_rupert_data.sh`):
* **MacBook Pro (Apple M1 Max, 8 P + 2 E cores, 32 GiB RAM, full admin):** Git/orchestration hub, `msolve 0.12.0`, capped at `<= 8` P-cores (`nice -n 16`). Connects to `spencer` via `keep.lbl.gov` and to `tjl-4B-4GB-001.local` over 5 GHz Wi-Fi; reaches `ravioli` via `ssh -J keep.lbl.gov ravioli`.
* **`spencer` (`keep.lbl.gov`, 48 physical EPYC 7451 cores / 96 threads, ~252 GiB RAM, user-space only):** Shared interactive + batch host; always inspect live load/swap first and preserve `>= 25%` interactive headroom plus headroom for active jobs (`nice -n 16`). Bidirectional LAN SSH with `ravioli`.
* **`ravioli` (48 physical Opteron 6172 cores, 251 GiB RAM, 12 TB free `/data`, user-space only):** Dedicated/unshared 40-worker pure-FLINT CRT anchor (~218 primes/hr on deg 68,608) and `135/135` blob mirror (`spencer` serves as single writer for `Local/` certs and `data_manifest.json`). Requires `~/venv_rupert_ravioli` (`numpy < 2.4`) for x86-64-v1 `SIGILL` safety and `unset OMP_NUM_THREADS` to unlock all 48 cores. Connects only to/from `spencer`.
* **`tjl-pi-pharm` (`tjl-4B-4GB-001..024`, 96 `aarch64` cores, 85.3 GB Slurm RAM [`2500 MB` on `001`, `3600 MB` on `002–024`], 1.8 TB `/shared` NFSv4, full root/Ansible):** Dedicated Slurm + Open MPI cluster outfitted with C-FLINT `3.1.0` and `/shared/ligocki/venv_rupert` (`python-flint 0.9.0`, `scipy`, `sympy`, `mpmath`, `gmpy2`, `mpi4py`). Measured `2,115.1 Mops/s` aggregate 60-bit modular burn (max `42.8C`, `throttled=0x0`); keep worker scratch strictly in node-local `/dev/shm` (`~2,200x` faster small-file I/O than `/shared` NFSv4 `sync`).

See **`Docs/rupert_compute_fleet.md`** for full specifications, SSH tunnel commands, and workflow safeguards, and **`Docs/session_log_2026_12.md`** for the chronological milestone log.

---

<!-- JAN_1_2027_R45_GLOBAL_UPDATE -->
## Snapshot Addendum (January 1, 2027)

* **`Local/` Archive ($1 \le m \le 25,\; m \le n \le 100$):** `2,200 / 2,200` 100-dps certified (`0` audit violations), **`1,922 / 2,200` (`87.36%`)** exact minimal polynomials, `157` verified external blobs in `data_manifest.json` (plus `(14, 43)` deg `24,576` non-split staged on `tjl-pi-pharm`, and `(10, 91)` deg `130,816` in multi-wave cluster CRT).
* **`Global/` Archive:** **`212`** unconditional zero-assumption global proofs (`m = 1`: `100`, `m = 2`: `99`, `m = 3`: `12` + `126/126` cores, **`m = 4`: `(4, 5)`** via `Global/rupert_004_005/` and `Docs/rupert_45_global_proof.{tex,pdf}`).

---

<!-- JAN_1_2027_HALF_INTEGER_UPDATE -->
## Addendum (January 1, 2027) — Half-Integer Global Closure & `393` Audited `Global/` Certificates

* **`Global/` Archive:** Expanded from `212` to **`393`** independently audited certificates (`verify_certs.py`: PASS; `audit_table.py`: `0` violations across `393` `Global/` and `2,200` `Local/` entries), adding all `95` non-divisible $m \ge 4$ half-integer pairs $(2d, (2q+1)d)$ through $n \le 100$ (`Docs/half_integer_scale_invariance_proof.{tex,pdf}`) and syncing all `86` remaining $m = 3$ certificates (`n = 15..100`).
* **`Local/` Status Counts ($m \le 25,\; m \le n \le 100$):** **`535`** `EXACT_GLOBAL_PROVEN`, **`1,387`** `EXACT_LOCAL_CERTIFIED`, **`278`** `NUMERICAL_ONLY` (`1,922 / 2,200` [`87.36%`] exact minimal polynomials).

---

<!-- JAN_2_2027_HUBSTAR_W2_UPDATE -->
## Addendum (January 2, 2027) — All-$m$, All-$q$ Weight-$\le 2$ Hub-Star Proof Archived

* **New Formal Proof:** Added `Docs/hubstar_weight2_all_m_q_proof.{tex,pdf}` proving Hub-Star $K_{1,m-1}$ global optimality and uniqueness over all weight-$\le 2$ matrices (zero symmetry or all-activity assumptions) for every $m \ge 2$ and every $q \ge 1$ ($n = mq + m - 1$), completely computer-free.
* **Updated Epistemic Boundaries:** Updated Google Doc *Generalized Prince Rupert Problem — Theoretical Status & Epistemic Boundaries* with the weight-$\le 2$ all-$m$, all-$q$ closure and arbitrary-weight $m \ge 4$ progress (`Global/` remains at `393` audited certificates; arbitrary-weight $m \ge 4$ Hub-Star remains open).

<!-- JAN_2_2027_1443_UPDATE -->
* **`(14, 43)` Promoted & Updated `Local/` Counts (`2b3e9b25`):** Relayed `poly_Delta_014_043.json.gz` from `tjl-pi-pharm` and certified unreduced at 100 dps on `spencer` ($\deg P_\lambda = 24{,}576$, $\deg P_M = 49{,}152$, $h_\lambda = 20{,}913\text{d}$, non-split proven at $q = 53, r = 20$). `Local/` ($m \le 25,\; m \le n \le 100$) now stands at **`1,923 / 2,200` (`87.41%`)** exact (`535` `EXACT_GLOBAL_PROVEN`, `1,388` `EXACT_LOCAL_CERTIFIED`, `277` `NUMERICAL_ONLY`), core grid $m < n \le 50$ at **`821 / 925` (`88.76%`)** (`232` / `589` / `104`), **`158`** verified external blobs in `data_manifest.json`, and `0` audit violations.
