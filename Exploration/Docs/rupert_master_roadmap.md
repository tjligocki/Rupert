# Generalized Prince Rupert Problem: Strategic Master Plan ($m \le 25$, Theory, and Two Papers)

*Updated December 27, 2026 (post-Wave-2A/2B `943f1e1` + `Exploration/` reorg): **Phases A, B, and C are complete** (`1,903 / 2,200` [`86.50%`] exact in the expanded $m \le n \le 100$ `Local/` grid, `211` `Global/` proofs closing $m = 1, 2$ through $n = 100$, $m = 1..9$ [`864 / 864`] 100% closed through $n = 100$, and `135` SHA-256-verified off-repo blobs [`25.28 GiB`]; compute infrastructure documented in `Docs/rupert_compute_fleet.md`), the consolidated full-CRT exact minimal polynomial archive stands at **`815 / 925` (`88.1%`, `298` unique $P_\Delta$)** across $1 \le m \le 25,\; m < n \le 50$ (peaking at full-CRT **`(11, 12)`**, $\deg P_\lambda = 262{,}144$, $\deg P_M = 524{,}288$), and **`(12, 13)`** is now **unconditionally proven** without full CRT expansion ($\deg P_\lambda = 1{,}048{,}064$, $\deg P_M = 2{,}096{,}128$, $\mathrm{lc}(P_\Delta)/c_0(P_\Delta) = 2^{699904}$, 3-prime irreducibility + `5000111` split witness + no quadratic/quartic subfields + $\mathrm{Gal} \not\subset A_d$) via the all-$m$ resultant degree theorem in `Docs/codim1_staircase_degree_proof.{tex,pdf}`. Active work centers on **Phase D (Theory & Open Conjectures)** and **Phase E (Drafting Papers 1 & 2 with Greg Huber)**.*

---

## Executive Map of the Five Phases & Status

| Phase | Status | Primary Tracks | Concrete Milestones |
| :--- | :--- | :--- | :--- |
| **Phase A** | **COMPLETE** | Track 3 & Track 4 prep | Upgraded `certify.py` (reduced-space critical cone), expanded `audit_table.py` `[I5]` witnesses, audited all historical entries in $m \le 25,\; n \le 50$, and mapped the two-paper architecture. |
| **Phase B** | **COMPLETE** | Track 2 & Track 3 | Completed all **322 / 322** $m \le 7,\; n \le 50$ workspaces (`0` violations) and published `Docs/rupert_m1_to_m7_atlas.{md,tex,pdf}`. |
| **Phase C** | **COMPLETE** | Track 1 & Track 3 | Deployed Riemannian L-BFGS + Newton-SLP (`find_opt.py`), 130-digit `U_str` handoff (`build_ideal.py`), exact-nullspace scaled KKT LP (`certify.py`), 16 analytic crystal families (`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`), and pure-FLINT / C-FLINT MITM-CRT + distinct-degree irreducibility engines (`solve_wchain_matrix_crt.py`, `solve_codim1_*_crt.py`, `prove_irred_*.py`). Achieved **925 / 925** certified `REGIME_A_SHARP_VERTEX` pairs (`0` violations, **197–0** vs. `ResultsCombinedOrig.txt`), **`815 / 925`** exact minimal polynomials (plus **`2,175 / 2,175`** certified through $n \le 100$), externalized `deg > 256` blobs (`64` entries in `data_manifest.json` + `~/RupertData/polys/`), and synchronized archival CSV, LaTeX/PDF tables, and both $m \le 25$ / $m \le 13$ degree maps. |
| **Phase C+ ($m \le 13$ Algebraic Push)** | **MILESTONE COMPLETE (`5` WITHOUT FULL CRT)** | Track 2 & Track 3 | Closed `(11, 37)` and full-CRT codimension-1 staircases **`(9, 10)`** ($\deg 16{,}384$), **`(10, 11)`** ($\deg 65{,}408$), and **`(11, 12)`** ($\deg 262{,}144$) plus their $\times 2$ lifts `(18, 20)`, `(20, 22)`, `(22, 24)` — plus full-CRT `(11, 34)` ($\deg 7{,}360$), `(12, 37)` ($\deg 11{,}264$), `(13, 40)` ($\deg 13{,}312$), and `(12, 25)`/`(24, 50)` ($\deg 22{,}144$) — and **unconditionally closed `(12, 13)`** without full CRT via the all-$m$ resultant degree theorem (`Docs/codim1_staircase_degree_proof.tex`) + 4-prime DDF + 18-prime Legendre sweep ($\deg P_\lambda = 1{,}048{,}064$, $\mathrm{lc}/c_0 = 2^{699904}$, $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$, no quadratic/quartic subfields, $\mathrm{Gal} \not\subset A_d$). All 7 `qr1_trees.py` higher-basin upgrades were also re-certified (`(8, 41)` $\deg 72$, `(9, 28)` $\deg 32$, `(12, 41)` $\deg 56$, `(12, 43)` $\deg 128$, `(12, 49)` $\deg 352$, `(13, 44)` $\deg 64$, `(13, 47)` $\deg 32$), restoring **100% full-CRT closure through $m \le 10$ (`445 / 445`)**, **`99.8%` through $m \le 11$ (`483 / 484`)**, and **`99.1%` through $m \le 13$ (`554 / 559`)**, leaving only `5 / 559` pairs without full-CRT blobs (`(11, 23)`, unconditionally proven `(12, 13)`, `(13, 14)`, `(13, 27)`, `(13, 28)`). |
| **Phase C++ ($n \le 100$ Expansion & Wave 1/2)** | **IN PROGRESS (WAVE 2A COMPLETE, WAVE 2B ACTIVE)** | Track 1 & Track 3 | Extended `Local/` to all **`2,200 / 2,200`** certified workspaces (`0` violations) and `Global/` to **`211`** proofs, completed Wave 1 (`1,834`), Wave 2A (`+35` -> `1,869`), and Wave 2B batches through `943f1e1` (`+34`) to reach **`1,903 / 2,200` (`86.50%`)** exact (`135` verified blobs, `25.28 GiB`; **`m = 1..9` 100% closed [`864/864`]**; $m \le 10$: `953/955`; $m \le 11$: `1,041/1,045`; $m \le 12$: `1,129/1,134`; $m \le 13$: `1,211/1,222`; live $m < n \le 50$: `819/925`). Deployed two-stage Hensel + half-degree Newton split-$P_M$ lifter (closing `(14, 57)` deg 11,648, `(13, 27)` deg 26,096, and `(9, 73)` deg 32,768) and verified `msolve -P 2` RUR-CRT (closing `(23, 79)` deg 1,984). Banked Wave-1 CRT shards awaiting Wave 2 for `(10, 81)` (2,208 primes on `tjl-pi-pharm`), `(14, 85)` (2,160 primes on `ravioli`), `(17, 58/75)` (342 primes), and `(25, 61/86)` (438 primes on `spencer`); reorganized `Exploration/` into modular subdirectories. |
| **Phase D** | **ACTIVE** | Track 4 | Prove general structural laws (all-$m$ `Codim1Staircase` resultant degree, $\mathrm{lc}/c_0 = 2^{e_m}$, and $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ theorem **COMPLETE** in `Docs/codim1_staircase_degree_proof.tex`; remaining: all-$m$ irreducibility & $c_0 = 1$, Universal Bridge-Tree Characterization, $9^{-m}$ asymptotics, $K_3$/$K_4$ deficit-tree algebra) and attack flagship open conjectures (Theorem B for $m \ge 4$, $\lambda^*(4, 6) = \frac{9}{8}$). |
| **Phase E** | **ACTIVE** | Track 5 | Finalize thematic split, align notation with Greg Huber, and draft publication-ready LaTeX manuscripts, theorem proofs, audited tables, and reproducibility bundles for **Paper 1** and **Paper 2**. |

---

## Completed Computational, Symbolic & Certification Upgrades (Phases A–C+)

All four scaling walls identified at $m = 7$ — plus the subsequent ultra-high-degree symbolic elimination and irreducibility walls through $\deg P_\lambda = 262{,}144$ — were resolved during the campaign:

| Bottleneck | Implemented Solution | Verified Impact ($m \le 25,\; n \le 50$) |
| :--- | :--- | :--- |
| **1. Dense $nm \times nm$ critical cone in `certify.py`** | Reduced-space critical-cone assembly ($A_{\mathrm{red}} = A_{\mathrm{stief}} E$) with RRQR singular-value bounds. | Shrunk $1250 \times 1250$ dense matrices to $d_{\mathrm{red}} \in [0, 126]$; certified `(25, 49)` in `18.5 s` and `(24, 49)` in `239.6 s`. |
| **2. Blind Haar restart collapse on high-$m$ decoys** | Deterministic arbitrary-precision seeder (`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`) covering 16 universal families + composite `DirectSum` lifts, paired with `run_m8_to_m25_ubuntu.py` peeling floors. | Closed all `925 / 925` pairs with `0` invariant violations and `197–0` strict gains over historical DP tables. |
| **3. Dense epigraph SLSQP scaling & Maratos stalls** | Two-phase `find_opt.py`: $O(n m^2)$ Riemannian smooth-max L-BFGS + dimensionless split-variable Tangent-SLP with quadratic Newton-SLP feasibility restoration. | Solved 1,225-variable `(25, 49)` in `26.3 s` and snapped tiny-$\Delta$ valleys to `~1e-16` KKT gaps. |
| **4. Float64 truncation & tiny-$\mu_{\min}$ KKT failure** | 130-digit `U_str` handoff (`build_ideal.py`) + three-tier `mpmath` KKT solver in `certify.py` culminating in exact-nullspace complete-pivoting RREF $\mu_i$-normalized LP (`_try_nullspace_scaled_kkt_mp`). | Certified down to $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)` and closed `(19, 39)`–`(24, 49)` with KKT residuals $\le 4.89 \times 10^{-146}$. |
| **5. High-degree symbolic elimination (`deg` $2000 \to 1{,}048{,}064$) & $\mathbb{Z}$-irreducibility** | Modular `msolve` CRT (`sweep_exact_range.py`), pure-FLINT commuting-matrix Schur-complement norms (`solve_wchain_matrix_crt.py`), C-FLINT 5+3 / 6+3 MITM (`codim1_1112_worker.c`, `solve_codim1_1112_crt.py`, `codim1_1213_worker.c`, `probe_field_split_1213.py`), Arb IVT root verification, and parallel C-FLINT distinct-degree factorization (`ddf_1112.c`, `prove_irred_1112.py`, `prove_ddf_1213.py`). | Upgraded **`815 / 925`** full-CRT pairs (peaking at **`(11, 12)`**, $\deg 262{,}144$) and **unconditionally proved `(12, 13)`** via the all-$m$ resultant degree theorem + audited `6+3` MITM bridge (`Docs/codim1_staircase_degree_proof.tex`) + 4-prime DDF (`165.47 h` on `spencer`, `~28.5–29.2 GB` RSS/prime, $\deg 1{,}048{,}064$, $\mathrm{lc}/c_0 = 2^{699904}$, `5000111` split witness + `9` Hensel non-square witnesses). |
| **6. Multi-GB polynomial & archive storage** | Off-repo data layer (`poly_io.py`, `data_manifest.json`, `sync_rupert_data.sh`) externalizing all $\deg > 256$ `.json.gz` blobs to `~/RupertData/polys/` (`135` SHA-256-verified blobs = `128` `poly_lambda` + `7` split `poly_M`, `25.28 GiB`, including two `12 GB` `(11, 12)` blobs) and archiving regenerable `find_*.json`/`strata_*.json` dumps to `~/RupertData/archives/`. | Keeps `Exploration/` lightweight and git-friendly (`Local/rupert_011_012/` is `68 KB`) while preserving full SHA-256 reproducibility and transparent `poly_io` loading across `spencer` and laptop. |
| **7. DDF threading & HPC scalability benchmarks** | Benchmarked FLINT DDF threading (`flint_set_num_threads` on `distinct_deg` vs. `distinct_deg_threaded`) and mapped distributed-memory CRT/DDF ceilings (NERSC Perlmutter). | `distinct_deg` + `2` threads achieves `~1.98×` wall speedup for `+6.9%` RAM (plateauing at 4–8T; `_threaded` duplicates state to `~6×` RAM). Streaming mod-$p$ shift + Horner Arb IVT puts `(12, 13)` CRT (`~210 GB` binary) within single-node reach and Perlmutter full-machine CRT at `(14, 15)` (`~54 TB`, hours) / `(15, 16)` (`~865 TB`, days), while single-prime Brent–Kung DDF hits the memory wall at $m \ge 13$ (`~220 GB`/prime). |

### Archival Verification Summary (925 / 925 Pairs, $1 \le m \le 25,\; m < n \le 50$)
* **Status & polynomial coverage:** `157` `EXACT_GLOBAL_PROVEN`, `658` `EXACT_LOCAL_CERTIFIED`, and `110` `NUMERICAL_ONLY` (**`815 / 925`** = `88.1%` carry exact minimal polynomials `poly_lambda`, collapsing to **`298` unique $P_\Delta$**; **100% closure (`445 / 445`)** for $1 \le m \le 10$, **`483 / 484` (`99.8%`)** for $m \le 11$, **`554 / 559` (`99.1%`, `182` unique $P_\Delta$)** for $m \le 13$, and **`261 / 366` (`71.3%`)** for $m > 13$).
* **Residuals:** Worst Stiefel `9.948e-116` at `(17, 28)`; worst KKT eq `4.889e-146` at `(24, 49)`; smallest active multiplier $\mu_{\min} = 2.791 \times 10^{-23}$ at `(25, 26)`.
* **Invariants (`[I1]`–`[I5]`):** `0` violations in `Local/` (`925`), `Global/` (`109`), and `Merged` (`950`), vs. `135` violations in `ResultsCombinedOrig.txt` (`791`). Rational Scale-Invariance (`[I4]`) holds `950 / 950` (`composite > reduced sub-block: 0`).
* **Externalized archival storage (`data_manifest.json` + `~/RupertData/`):** Certificates with $\deg P_\lambda > 256$ store exact SHA-256 pointers to `~/RupertData/polys/poly_*_*.json.gz` (`135` blobs total [`25.28 GiB`], resolved via `poly_io.py` and synced via `sync_rupert_data.sh`), while smaller degrees remain inline in `cert_*.json`.
* **Archival outputs:** `data_manifest.json`, `Local/rupert_m1_to_m25_n50_archival.csv`, `Local/audit_m1_to_m25_n50_complete.txt`, `Local/universal_F_K3.json`, `Docs/rupert_m1_to_m25_n50_tables.{tex,pdf}`, `Docs/tables/*.tex`, `Docs/rupert_poly_degree_map.{pdf,png}` ($m \le 25$), `Docs/rupert_poly_degree_map_m13.{pdf,png}` ($m \le 13$), `Docs/rupert_lambda_by_mr_*.{pdf,png}`, `Docs/codim1_staircase_degree_proof.{tex,pdf}`, `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`, `Docs/rupert_compute_fleet.md`, and `Docs/session_log_2026_12.md`.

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
   * **Immediate Hub-Star $K_{1, m-1}$** ($r = m - 1, q \ge 1$): unified formula $\lambda = q + (m-1)/(\sqrt{m}+\sqrt{2})^2$, $\deg 2$, exact rational whenever $2m = s^2$ ($m = 2, 8, 18, 32, \dots$).
   * **Delayed Inverted Hub-Star $K_{1, m-1}$** ($r = 1, q \ge 2m - 3$): $\deg 2$.
   * **Universal $k$-Leg Spider $S(2,\dots,2)$ & Inverted $k$-Leg Spider** ($m = 2k + 1$, $r \in \{k, k+1\}$): $\deg 2$ when $k = s^2$, else $\deg 4$.
   * **Double-Hub & Inverted Double-Hub** (odd $m \ge 5$, $r \in \{2, m-2\}$): exact quartic bridge trees.
   * **Odd $(m, 2m - 2)$ Quadratic Family** ($q = 1, r = m - 2$, odd $m \ge 5$): exact rational whenever $m = s^2 + s + 1$ ($m = 7, 13, 21, 31, \dots$).
   * **`StarOfHubs(t, s)`, `PenultStarOfHubs(t, s)`, & `PenultQuadW4(k)`:** Balanced multi-hub bridge-tree and $q = 2$ penultimate compression families.
   * **Balanced, Codim-1, Leaf-2, and Multi-Branch Staircase Families** ($r = 1$): cover the frustrated and codimension-1 $r = 1$ ladders through $m = 25$; the all-$m$ resultant degree, $\mathrm{lc}(R_m)/R_m(0) = 2^{e_m}$, and $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ laws for `Codim1Staircase(m)` are **proven unconditionally for all $m \ge 3$** (`Docs/codim1_staircase_degree_proof.tex`), with unconditional irreducibility and $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ proven through $m = 12$ (full CRT through $m = 11$ + audited modular DDF at $m = 12$: odd $m$ $\deg = 2^{2m-4}$ up to `262,144`, even $m$ $\deg = 2^{2m-4} - 2^{m-3}$ up to `1,048,064`, plus no quadratic/quartic subfields and $\mathrm{Gal} \not\subset A_d$ at $m = 12$).
   * **Rank-1 Gram-Deficit `BinaryDeficitTree` & $\{S_1, L_2, K_3, B_{\mathrm{sym}}\}$ Tree Algebra:** Universal degree-8 $K_3$ block polynomial $F_{K3}(w, \Delta)$ plus atomic $\{P_2, P_1, P_0, K_2, K_3, K_4\}$ merge trees governing `(m, qm+1)` crystals through `(12, 49)` ($\deg 7168$) and `(24, 49)`.

### Prioritized Theoretical Research Plan

1. **Short-Term Theorems (High Probability of Complete Proofs):**
   * **Remaining Proof & Tightening Targets for $(m, m + 1)$ ($m \le 12$ and All-$m$):** Building on `Docs/codim1_staircase_degree_proof.tex` (exact degree $d_m$, $\mathrm{lc}(R_m)/R_m(0) = 2^{e_m}$, and $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ modulo irreducibility; detailed audit in `Docs/rupert_theory_handoff_brief.md` Section 4.4):
     * *Immediate `(12, 13)` & $m \le 12$ tightening:* (a) 1D `flint.arb` IVT root bracket on $g_{12}(M) = c_{11}(M) - (\sqrt{2}M - 1)$ linking `cert_012_013.json` unconditionally; (b) `flint.arb` interval verification of Regime A local optimality for $4 \le m \le 12$; (c) primitivity (subset-sum block exclusion via degree-$1$ factors) + Jordan $q$-cycle certification of $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \cong S_{d_m}$ and $\mathrm{Gal}(P_M/\mathbb{Q}) \cong S_{d_m} \times C_2$ across $m = 3 \dots 12$; and (d) Sturm/FLINT real-root counts for $m = 3 \dots 11$.
     * *All-$m$ algebraic & analytic closures:* (a) prove $c_0(P_\Delta) = 1$ via $2$-adic Newton polygons on $G_k(x, y; s)$ (closing exact $\mathrm{lc}(P_\Delta) = 2^{699,904}$ at $m = 12$) and $\mathbb{Q}$-irreducibility of $R_m(D)$ for all $m \ge 3$; (b) explain $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ vs. field collapse on odd `BalancedStaircase`; (c) prove $9^m \Delta(m, m + 1) \to C \approx 11.042549\dots$ via Königs linearization of $c_{k+1} = \frac{c_k(3-c_k^2)}{1+c_k^2}$ plus an all-$m$ $\Gamma^* \succ 0$ sharpness proof. *(Global optimality over $V_m(\mathbb{R}^{m+1})$ remains open for all $m \ge 4$.)*
   * **Formalize the Rank-1 Gram-Deficit Tree Algebra (`BinaryDeficitTree` & $\{S_1, L_2, K_3, B_{\mathrm{sym}}\}$):** Prove sharpness, KKT uniqueness of $\mu$, degree-growth laws, and asymptotic decay exponent of the $(m, 2m+1)$ $K_4$-merge ladder.
   * **Universal Bridge-Tree Characterization:** Prove that any all-$2$-nonzero crystal with $\Gamma \succ 0$ is a forest ($\le 2(m - 1)$ mixed rows per component) and classify optimal trees by residue fraction $r/m$.
   * **Generalize Exact Regime A Sharpness & $\Gamma \succ 0$ Proofs** to all symmetric bridge-tree families above (extending Milestone 4, Proposition 1 to arbitrary $m$).
2. **Medium-Term Breakthroughs (Core Open Conjectures):**
   * **Universal Theorem B ($|\mathcal{J}| = 0$) Beyond $m = 3$:** Direct geometric/perturbative proof for $m = 4$ (which immediately yields a finite peeling threshold via Theorem C + Lemma 4).
   * **Rational Scale-Invariance Conjecture ($\lambda^*(d m_0, d n_0) = \lambda^*(m_0, n_0)$):** Attack the flagship test case $\lambda^*(4, 6) = \lambda^*(2, 3) = \frac{9}{8}$ (supported by `950 / 950` zero-counterexample evidence).
   * **Unified Frustrated-Stage Laws:** Formalize $4$-to-$3$ penultimate bridge compression and glued-staircase constructions.
3. **Long-Term Flagship Goals:**
   * Zero-assumption global proof of $(4, 5)$ ($291$ all-active strata) via Krawczyk/interval-Newton + SDP bounds.
   * Analytic localization theorem proving crystallization for all $m \ge 4$ without enumerating residual cores.

---

## Phase E (Track 5): Structuring the Two Collaborative Papers (with Greg Huber)

To preserve the strict epistemic firewall between **unconditional global proofs** and **higher-dimensional local certification / constructive families**, here is the working split for the two manuscripts (see also `Docs/rupert_project_handoff_brief.md` and `Docs/rupert_theory_handoff_brief.md`):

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
* **Core Thesis:** Mapping the higher-dimensional Generalized Prince Rupert landscape across all $925$ pairs in $1 \le m \le 25,\; m < n \le 50$ via 100-dps sharp-vertex certification and exact algebraic elimination (`815 / 925` full-CRT minimal polynomials, `100%` through $m \le 10$, `99.1%` through $m \le 13$, peaking at full-CRT $\deg P_\lambda = 262{,}144$ / $\deg P_M = 524{,}288$ at `(11, 12)` and unconditional modular-DDF $\deg P_\lambda = 1{,}048{,}064$ / $\deg P_M = 2{,}096{,}128$ at `(12, 13)` via the all-$m$ resultant theorem), exposing universal infinite crystal families, exact codimension-1 staircase algebraic laws, frustrated-to-crystallized phase transitions, and core structural conjectures.
* **Key Sections:**
  1. Computational, symbolic & certification methodology: Riemannian L-BFGS + Newton-SLP discovery, 130-digit exact seeding, reduced-space critical cones, exact-nullspace scaled KKT certification, pure-FLINT / C-FLINT MITM-CRT elimination and DDF subset-sum irreducibility up to $\deg 262{,}144$, and 5-invariant auditing (`[I1]`–`[I5]`) achieving `0` violations and a `197–0` improvement record over historical DP tables.
  2. Universal closed-form / exact infinite families (Hub-Stars, Inverted Hub-Stars, $k$-Leg & Inverted Spiders, Double-Hubs, `StarOfHubs` / `PenultStarOfHubs` / `PenultQuadW4`, odd-$(m, 2m-2)$ exact rational family, Balanced / Codim-1 / Leaf-2 / Multi-Branch Staircases, and the `BinaryDeficitTree` / $K_3$ merge-tree hierarchy).
  3. Structural phenomenology: empirical all-activity ($|\mathcal{J}| = 0$) and universal Regime A sharpness (`925 / 925`), composite direct-sum decoupling & Rational Scale-Invariance (`950 / 950`), exact codimension-1 staircase degree/leading-coefficient/Galois laws through $m = 12$, algebraic degree-map phase structure (`298` unique $P_\Delta$), and frustrated-to-crystallized transitions.
  4. Archival catalog, figures, and tables: exact algebraic $m \le 7$ atlas (`rupert_m1_to_m7_atlas.tex`), degree-map & $\lambda$-family plots (`Docs/rupert_poly_degree_map*.pdf`, `Docs/rupert_lambda_by_mr_*.pdf`), the complete 925-pair 100-dps archival tables (`Docs/rupert_m1_to_m25_n50_tables.tex`, `Docs/tables/*.tex`, `Local/rupert_m1_to_m25_n50_archival.csv`), and the SHA-256-verified off-repo polynomial archive (`data_manifest.json`, `poly_io.py`).
  5. Open conjectures and future directions (Theorem B for $m \ge 4$, $\lambda^*(4, 6) = \frac{9}{8}$, staircase Galois/degree proofs, bridge-tree and deficit-tree optimality).
* **Readiness:** Complete data, archival tables, figures, and both handoff briefs (`Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`) are finalized and ready for collaborative drafting with Greg Huber.

---

## Appendix: Compute Fleet, Connectivity & Continuity Workflow

Full hardware profiles, user-space vs. root governance, SSH/Wi-Fi connectivity topology (MacBook Pro, `spencer`/`keep.lbl.gov`, `ravioli`, and the 24-node / 96-core `tjl-pi-pharm` Slurm cluster), measured benchmarks, and the two-tier Living State + Rolling Session Log workflow are maintained in **`Docs/rupert_compute_fleet.md`** and **`Docs/session_log_2026_12.md`**.

---

<!-- JAN_1_2027_R45_GLOBAL_UPDATE -->
## January 1, 2027 Milestone — Phase D Breakthrough: `(4, 5)` Unconditionally Proved Globally

* **Closed:** All-$m$ Codimension-1 All-Activity ($|\mathcal{J}| = 0$ for every $(m, m+1)$, $m \ge 2$) and full zero-assumption global optimality of **`(4, 5)`** (`Codim1Staircase(4)`, $\deg P_\lambda = 14$, `5,795 / 5,795` competing strata eliminated in 96-bit `flint.arb`, archived in `Global/rupert_004_005/` and `Docs/rupert_45_global_proof.{tex,pdf}`).
* **Next Global Theory Targets (Phase D):** Extend the `B&B-DNN + flint.arb` framework to **`(4, 6)`** (Rational Scale-Invariance $\lambda^*(4, 6) = 9/8$) and **`(4, 7)`** (Hub-Star $K_{1,3}$), and generalize Theorem B to arbitrary codimension $r \ge 2$ for $m \ge 4$.

---

<!-- JAN_1_2027_HALF_INTEGER_UPDATE -->
## January 1, 2027 Addendum — Half-Integer Rational Scale-Invariance Proved for All $(2d, (2q+1)d)$

* **Closed:** Unconditional, computer-free proof of $\lambda^*(2d, (2q+1)d) = q + 1/8$ and uniqueness of $U^*(2, 2q+1)^{\oplus d}$ for all $d, q \ge 1$ (`Docs/half_integer_scale_invariance_proof.{tex,pdf}`), closing `(4, 6)`, all even $n = 2\nu$ for $m = 4$, and `95` $m \ge 4$ pairs in `Global/` (now **`393`** audited certificates including all `m = 1, 2, 3` through `n = 100`; **`535`** `EXACT_GLOBAL_PROVEN` in `Local/`).
* **Next Phase D Targets:** Attack all-$m$ Hub-Star ($r = m - 1$, $m \ge 4$) via the coupled multi-column orthogonality-triangle relaxation (tight on `(4, 7)`, `(4, 11)`, `(5, 9)`, `(6, 11)`), and investigate odd $p = 3$ scale-invariance (`(6, 8)`, `(6, 10)`).

---

<!-- JAN_2_2027_HUBSTAR_W2_UPDATE -->
## January 2, 2027 Addendum — Weight-$\le 2$ Hub-Star Closed for All $m \ge 2,\; q \ge 1$

* **Closed:** Computer-free proof of Hub-Star $K_{1,m-1}$ global optimality and uniqueness over all weight-$\le 2$ matrices for every $m \ge 2,\; q \ge 1$ (`Docs/hubstar_weight2_all_m_q_proof.{tex,pdf}`), providing a reusable Edge-Compression + Monotone Cycle-Breaking toolkit for bridge-crystal regimes.
* **Remaining Arbitrary-Weight Hub-Star Frontier:** Complete `flint.arb` certification of the 5 finite-dimensional zero-assumption $r = 2$ Master Spoke reductions (10D--14D) and attack the symmetric Unbalanced Hub-Star Inequality ($n = 2m - 1$, $L_{\min} - 1 \le \sum_{c \ne \arg\min} f(L_c)$) for arbitrary weights at $m \ge 4$.
