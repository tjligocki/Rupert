# Generalized Prince Rupert Problem — Symbolic & Certification Workspace (`Exploration/`)

Zero-assumption variational certification, exact symbolic minimal-polynomial elimination, and global proof artifacts for the **Generalized Prince Rupert Problem** across $1 \le m \le 25,\; m \le n \le 100$ (finalized archival catalog for $m < n \le 50$ plus expanded Wave 1-2 dataset through $n \le 100$).

## Current Dataset Snapshot (December 27, 2026 — Commit `943f1e1`)

| Metric | Verified Status |
| :--- | :--- |
| **100-dps unreduced local certificates (`Local/`)** | **`925 / 925` (`100%`, $m < n \le 50$)** `REGIME_A_SHARP_VERTEX` (Stiefel $\le 9.95 \times 10^{-116}$, KKT $\le 4.89 \times 10^{-146}$); **`2,200 / 2,200`** total through $m \le n \le 100$ (including `25 / 25` $m = n$ diagonals) |
| **Exact global proofs (`Global/`)** | **`211`** base certificates (`m = 1`: `100`, `m = 2`: `99`, `m = 3`: `12`) + **`126 / 126`** $m = 3$ residual cores (`0` violations) |
| **Exact minimal polynomial archive ($m < n \le 50$)** | **`819 / 925` (`88.54%`)** — `157` `EXACT_GLOBAL_PROVEN`, `662` `EXACT_LOCAL_CERTIFIED`, `106` `NUMERICAL_ONLY` (incl. `(13, 27)` deg 26,096 split & `(14, 47)` deg 3,320) |
| **Exact minimal polynomial archive ($m \le n \le 100$)** | **`1,903 / 2,200` (`86.50%`)** — `374` `EXACT_GLOBAL_PROVEN`, `1,529` `EXACT_LOCAL_CERTIFIED`, `297` `NUMERICAL_ONLY` (`25/25` diagonals, `819/925` for $m < n \le 50$, `1,059/1,250` for $51 \le n \le 100$) |
| **Subdomain closure ($m < n \le 50$)** | **$m \le 10$:** `445 / 445` (`100%`) · **$m \le 11$:** `483 / 484` (`99.79%`) · **$m \le 13$:** `555 / 559` (`99.28%`) · **$m > 13$:** `264 / 366` (`72.13%`) |
| **Subdomain closure ($m \le n \le 100$)** | **$m = 1..9$:** `864 / 864` (**`100%` closed**) · **$m \le 10$:** `953 / 955` (`99.79%`, open: `(10, 81)`, `(10, 91)`) · **$m \le 11$:** `1,041 / 1,045` (`99.62%`) · **$m \le 12$:** `1,129 / 1,134` (`99.56%`) · **$m \le 13$:** `1,211 / 1,222` (`99.10%`) |
| **Peak full-CRT polynomial** | **`(11, 12)`** & lift `(22, 24)`: $\deg P_\Delta = \deg P_\lambda = 262{,}144$, $\deg P_M = 524{,}288$, $\mathrm{lc}(P_\Delta) = 2^{174592}$, `124,639`-digit $P_\Delta$ height, $\mathbb{Z}$-irreducible ($p \in \{17, 29, 61, 73\}$), $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda)$ ($p = 47, 17$) |
| **Peak unconditionally proven degree** | **`(12, 13)`** (unconditional without full CRT, via `Docs/codim1_staircase_degree_proof.tex`): $\deg P_\Delta = \deg P_\lambda = 1{,}048{,}064$, $\deg P_M = 2{,}096{,}128$, $\mathrm{lc}(P_\Delta)/c_0(P_\Delta) = 2^{699904}$, 3-prime $\mathbb{Q}$-irreducibility ($p \in \{5000263, 5000299, 5000087\}$), $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ with $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ ($p = 5000111$, `max_deg = 676,266`, plus `9` Hensel non-square witnesses), no quadratic/quartic subfields, $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \not\subset A_{1,048,064}$ |
| **Invariant audit (`[I1]`–`[I5]`)** | **`0` violations** across all `2,200` `Local/` and `211` `Global/` entries through $n \le 100$ (and `950` archival $n \le 50$ merged entries); **197–0** strict wins vs. historical `Archive/ResultsCombinedOrig.txt`; **`950 / 950`** Rational Scale-Invariance |

## Off-Repo Polynomial Data Layer (`~/RupertData/`)

To keep the git repository lightweight, polynomial coefficient blobs with $\deg > 256$ (`135` `.json.gz` files = `128` `poly_lambda` + `7` split `poly_M`, `25.28 GiB` total, up to `12.0 GB` for `(11, 12)`) are stored outside git in `~/RupertData/polys/` (override with `$RUPERT_DATA_DIR`) and indexed with SHA-256 checksums in `data_manifest.json`:

```sh
# Pull newer/missing blobs from spencer and verify SHA-256 digests
./sync_rupert_data.sh --pull --verify

# Fast existence + byte-size verification against data_manifest.json
./sync_rupert_data.sh --quick-verify
```

All analysis and plotting scripts resolve blobs transparently via `poly_io.py`.

## Directory Layout & Key Scripts (`Exploration/`)

* **Root (`Exploration/`):** Core pipeline (`find_opt.py`, `build_ideal.py`, `eliminate.py`, `certify.py`, `survey_local.py`), auditors (`audit_table.py`, `verify_certs.py`, `inspect_rupert.py`), analytic families (`seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`, `qr1_trees.py`), and blob layer (`poly_io.py`, `data_manifest.json`, `sync_rupert_data.sh`).
* **`Solvers/` & `Solvers/Codim1/`:** Modular/CRT/RUR elimination engines (`sweep_exact_m9_to_m13.py`, `sweep_exact_range.py`, `solve_quotient_exact.py`, `solve_wchain_matrix_crt.py`, `solve_m12_m13_r1_crt.py`, `solve_universal_fk4_crt.py`) and codim-1 C-FLINT/Python CRT & DDF provers.
* **`GlobalProofs/`:** Zero-assumption global stratum enumeration and $m \le 3$ proofs (`enum_strata.py`, `solve_stratum.py`, `run_global.py`, `select_global.py`, `path_a_iv.py`, `prove_m3_path_a.py`, `gen_126_cores.py`, `close_126_cores.py`, `finish_stage_c.py`).
* **`Tools/`:** Exporters and plotting (`export_audited_table.py`, `generate_tables.py`, `plot_lambda_families.py`, `plot_poly_degree_map.py`, `plot_rupert_status_map.py`).
* **`Archive/`:** Historical baselines and completed sweep drivers (`ResultsCombinedOrig.txt`, `ResultsAudited_m1_to_m7_n50.{tsv,txt}`, `run_m8_to_m25_ubuntu.py`).
## Documentation & Archival Artifacts (`Docs/` & `Local/`)

* **Living handoff briefs, fleet appendix & session log:** `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`, `Docs/rupert_master_roadmap.md`, `Docs/rupert_compute_fleet.md`, `Docs/session_log_2026_12.md`
* **Complete $m \le 3$ global proofs, all-$m$ codim-1 resultant proof & $m \le 7$ atlas:** `Docs/generalized_rupert_m1.pdf`, `Docs/generalized_rupert_m2.pdf`, `Docs/rupert_m3_summary.pdf`, `Docs/m3_milestone1..4.pdf`, `Docs/codim1_staircase_degree_proof.{tex,pdf}`, `Docs/rupert_m1_to_m7_atlas.pdf`
* **925-pair archival catalog & figures:** `Local/rupert_m1_to_m25_n50_archival.csv`, `Local/audit_m1_to_m25_n50_complete.txt`, `Docs/rupert_m1_to_m25_n50_tables.pdf`, `Docs/tables/*.tex`, `Docs/rupert_poly_degree_map.pdf` ($m \le 25$), `Docs/rupert_poly_degree_map_m13.pdf` ($m \le 13$), `Docs/rupert_lambda_by_mr_*.pdf`

<!-- JAN_1_2027_R45_GLOBAL_UPDATE -->
## January 1, 2027 Update — Unconditional Global Proof of `(4, 5)`

* **First Non-Divisible $m \ge 4$ Global Proof (`Global/rupert_004_005/`):** `Codim1Staircase(4)` ($\deg P_\lambda = 14$, $M^* \approx 0.999161257221$, $\lambda^* \approx 1.001679598390$) is unconditionally proven globally optimal over $V_4(\mathbb{R}^5)$ (`5,795 / 5,795` competing canonical all-active strata eliminated via zero-assumption cascade + lifted `B&B-DNN` 96-bit `flint.arb` Cholesky + Taylor-free coupled sharp-minimum forbidden ball $r_{\mathrm{forb}} = 0.0440$ + fold-free Krawczyk Interval-Newton; `0` unresolved; verified by `verify_certs.py` and `audit_table.py`).
* **Global Archive Count:** **`212`** base certificates (`m = 1`: `100`, `m = 2`: `99`, `m = 3`: `12`, `m = 4`: `1` at `(4, 5)`) + `126 / 126` $m = 3$ residual cores (`0` violations).
* **Local Exact Archive ($m \le n \le 100$):** **`1,922 / 2,200` (`87.36%`)** exact minimal polynomials, `157` verified external blobs in `data_manifest.json`.
* **Formal Proof & Raw Bundle:** `Docs/rupert_45_global_proof.{tex,pdf}`; raw machine-checkable bundle archived in `RupertData/archives/rupert_004_005_global_proof_bundle.tar.gz`.

<!-- JAN_1_2027_HALF_INTEGER_UPDATE -->
## January 1, 2027 Addendum — Half-Integer Rational Scale-Invariance (`(2d, (2q+1)d)`) & Full `m = 3` Sync

* **Elementary Computer-Free Proof (`Docs/half_integer_scale_invariance_proof.{tex,pdf}`):** Proportional row-slack allocation + the Single-Column Triangle Lemma establish:
  1. *Universal All-$(m, n)$ Upper Bound:* $\lambda^*(m, mq+r) \le q + \alpha - \beta(1 - \beta/2)$ ($\alpha = r/m$, $\beta = \min(\alpha, 1-\alpha)$), strictly improving the trace ceiling $n/m$ for every non-divisible pair.
  2. *Half-Integer Rational Scale-Invariance & Uniqueness:* $\lambda^*(2d, (2q+1)d) = q + 1/8 = \lambda^*(2, 2q+1)$ for all $d, q \ge 1$, with unique global minimizer $U^*(2, 2q+1)^{\oplus d}$—resolving `(4, 6)`, all even $n = 2\nu$ for $m = 4$, and `95` non-divisible $m \ge 4$ pairs in $m \le 25,\; n \le 100$.
* **Updated Global & Local Counts:** **`393`** independently verified `Global/` certificates (`m = 1`: `100`, `m = 2`: `99`, `m = 3`: `98` + `126/126` cores, `m = 4`: `(4, 5)` + `24` half-integer, `m = 6..24`: `71` half-integer) and **`535`** `EXACT_GLOBAL_PROVEN` entries in `Local/` (`1,922 / 2,200` exact minimal polynomials, `0` audit violations).
* **Status Map (`Tools/plot_rupert_status_map.py`):** Updated to render all `(1, n)`, `(2, n)`, `(3, n)`, `m | n`, and `(2d, (2q+1)d)` rays as dark green (`807 / 4,775` [`16.90%`] globally proven on the `50 x 120` grid).

<!-- JAN_2_2027_HUBSTAR_W2_UPDATE -->
## January 2, 2027 Addendum — All-$m$, All-$q$ Weight-$\le 2$ Hub-Star Optimality & Uniqueness (`Docs/hubstar_weight2_all_m_q_proof.{tex,pdf}`)

* **Computer-Free All-Dimension Bridge-Crystal Theorem:** For every $m \ge 2$ and every $q \ge 1$ ($n = mq + m - 1$), every nonnegative matrix $A \in \mathbb{R}_{\ge 0}^{n \times m}$ with row supports $|\operatorname{supp}(A_i)| \le 2$, row $\ell_1$-sums $\le 1$, equal column squared norms $\lambda$, and pairwise orthogonality-triangle $2 A_{i,a} A_{i,b} \le \sum_j A_{j,a} A_{j,b}$ (including every weight-$\le 2$ Stiefel matrix $U \in V_m(\mathbb{R}^n)$ with zero symmetry or all-activity assumptions) satisfies $\lambda \le q + (m-1)/(\sqrt{m}+\sqrt{2})^2 = \lambda_{\mathrm{HS}}(m, q)$, with unique equality at Hub-Star $K_{1,m-1}$.
* **Proof Structure:** Single direct induction on $m$ from the trivial $m = 1$ base case via four elementary lemmas: (1) Edge Compression, (2) Monotone Cycle Breaking, (3) Disconnected Forest Elimination & Tree Balancing, and (4) Canonical Tree Orientation ($p_w + \operatorname{outdeg}(w) = q$).
* **Arbitrary-Weight $m \ge 4$ Status:** Pairwise-triangle relaxation empirically tight through $m = 16,\; q = 1..3$ (`0` counterexamples); exact Fake-$(3,5)$ crossover $L_{\mathrm{cross}} = 11 - 6\sqrt{2} - 4\sqrt{10 - 7\sqrt{2}} \approx 1.246617$ identified; zero-assumption $r = 2$ Master Spoke reduction completed (arbitrary-weight $m \ge 4$ remains open).

<!-- JAN_2_2027_1443_UPDATE -->
* **`(14, 43)` Exact Minimal Polynomial Promoted (`2b3e9b25`):** Certified `(14, 43)` ($\deg P_\lambda = 24{,}576$, $\deg P_M = 49{,}152$, $h_\lambda = 20{,}913\text{d}$, non-split proven at $q = 53, r = 20$, Stiefel `5.1899e-176`, poly rel `4.5057e-17931`) -> **`1,923 / 2,200` (`87.41%`)** exact minimal polynomials (`535` `EXACT_GLOBAL_PROVEN`, `1,388` `EXACT_LOCAL_CERTIFIED`, `277` `NUMERICAL_ONLY`; core $m < n \le 50$: **`821 / 925` (`88.76%`)** = `232` / `589` / `104`), **`158`** verified external blobs in `data_manifest.json`, `0` audit violations.
