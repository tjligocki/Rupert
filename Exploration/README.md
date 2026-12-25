# Generalized Prince Rupert Problem — Symbolic & Certification Workspace (`Exploration/`)

Zero-assumption variational certification, exact symbolic minimal-polynomial elimination, and global proof artifacts for the **Generalized Prince Rupert Problem** across $1 \le m \le 25,\; m \le n \le 100$ (finalized archival catalog for $m < n \le 50$ plus expanded post-Wave-1 dataset through $n \le 100$).

## Current Dataset Snapshot (December 24, 2026 — Post-Wave-1)

| Metric | Verified Status |
| :--- | :--- |
| **100-dps unreduced local certificates (`Local/`)** | **`925 / 925` (`100%`, $m < n \le 50$)** `REGIME_A_SHARP_VERTEX` (Stiefel $\le 9.95 \times 10^{-116}$, KKT $\le 4.89 \times 10^{-146}$); **`2,200 / 2,200`** total through $m \le n \le 100$ (including `25 / 25` $m = n$ diagonals) |
| **Exact global proofs (`Global/`)** | **`211`** base certificates (`m = 1`: `100`, `m = 2`: `99`, `m = 3`: `12`) + **`126 / 126`** $m = 3$ residual cores (`0` violations) |
| **Exact minimal polynomial archive ($m < n \le 50$)** | **`815 / 925` (`88.1%`, `298` unique $P_\Delta$)** — `157` `EXACT_GLOBAL_PROVEN`, `658` `EXACT_LOCAL_CERTIFIED`, `110` `NUMERICAL_ONLY` |
| **Exact minimal polynomial archive ($m \le n \le 100$)** | **`1,834 / 2,200` (`83.4%`)** — `374` `EXACT_GLOBAL_PROVEN`, `1,460` `EXACT_LOCAL_CERTIFIED`, `366` `NUMERICAL_ONLY` (`25/25` diagonals, `815/925` for $m < n \le 50$, `994/1,250` for $51 \le n \le 100$) |
| **Subdomain closure ($m < n \le 50$)** | **$m \le 10$:** `445 / 445` (`100%`) · **$m \le 11$:** `483 / 484` (`99.8%`) · **$m \le 13$:** `554 / 559` (`99.1%`) · **$m > 13$:** `261 / 366` (`71.3%`) |
| **Subdomain closure ($m \le n \le 100$)** | **$m \le 7$:** `100%` closed (`m = 1..7` through $n = 100$) · **$m \le 10$:** `946 / 955` (`99.1%`) · **$m \le 13$:** `1,182 / 1,222` (`96.7%`) |
| **Peak full-CRT polynomial** | **`(11, 12)`** & lift `(22, 24)`: $\deg P_\Delta = \deg P_\lambda = 262{,}144$, $\deg P_M = 524{,}288$, $\mathrm{lc}(P_\Delta) = 2^{174592}$, `124,639`-digit $P_\Delta$ height, $\mathbb{Z}$-irreducible ($p \in \{17, 29, 61, 73\}$), $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda)$ ($p = 47, 17$) |
| **Peak unconditionally proven degree** | **`(12, 13)`** (unconditional without full CRT, via `Docs/codim1_staircase_degree_proof.tex`): $\deg P_\Delta = \deg P_\lambda = 1{,}048{,}064$, $\deg P_M = 2{,}096{,}128$, $\mathrm{lc}(P_\Delta)/c_0(P_\Delta) = 2^{699904}$, 3-prime $\mathbb{Q}$-irreducibility ($p \in \{5000263, 5000299, 5000087\}$), $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ with $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ ($p = 5000111$, `max_deg = 676,266`, plus `9` Hensel non-square witnesses), no quadratic/quartic subfields, $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \not\subset A_{1,048,064}$ |
| **Invariant audit (`[I1]`–`[I5]`)** | **`0` violations** across all `2,200` `Local/` and `211` `Global/` entries through $n \le 100$ (and `950` archival $n \le 50$ merged entries); **197–0** strict wins vs. historical `ResultsCombinedOrig.txt`; **`950 / 950`** Rational Scale-Invariance |

## Off-Repo Polynomial Data Layer (`~/RupertData/`)

To keep the git repository lightweight, polynomial coefficient blobs with $\deg > 256$ (`64` `.json.gz` files, up to `12.0 GB` each for `(11, 12)`) are stored outside git in `~/RupertData/polys/` (override with `$RUPERT_DATA_DIR`) and indexed with SHA-256 checksums in `data_manifest.json`:

```sh
# Pull newer/missing blobs from spencer and verify SHA-256 digests
./sync_rupert_data.sh --pull --verify

# Fast existence + byte-size verification against data_manifest.json
./sync_rupert_data.sh --quick-verify
```

All analysis and plotting scripts resolve blobs transparently via `poly_io.py`.

## Key Scripts & Workflows

* **Discovery, ideal extraction & 100-dps certification:** `find_opt.py`, `build_ideal.py`, `certify.py`, `seed_crystals.py`, `star_hub_families.py`, `q2_r1_trees.py`, `qr1_trees.py`
* **Global proof pipeline:** `run_global.py`, `solve_stratum.py`, `eliminate.py`, `verify_certs.py`
* **High-degree CRT elimination & irreducibility provers:** `sweep_exact_range.py`, `solve_wchain_matrix_crt.py`, `solve_codim1_1011_crt.py`, `solve_codim1_1112_crt.py`, `codim1_1112_worker.c`, `codim1_1213_worker.c`, `prove_irred_1011.py`, `prove_irred_1112.py`, `ddf_1112.c`, `probe_field_split_1213.py`, `prove_ddf_1213.py`, `register_1112.py`
* **Auditing, tables & plots:** `audit_table.py`, `export_audited_table.py`, `generate_tables.py`, `plot_poly_degree_map.py`, `plot_lambda_families.py`

## Documentation & Archival Artifacts (`Docs/` & `Local/`)

* **Living handoff briefs, fleet appendix & session log:** `Docs/rupert_project_handoff_brief.md`, `Docs/rupert_theory_handoff_brief.md`, `Docs/rupert_master_roadmap.md`, `Docs/rupert_compute_fleet.md`, `Docs/session_log_2026_12.md`
* **Complete $m \le 3$ global proofs, all-$m$ codim-1 resultant proof & $m \le 7$ atlas:** `Docs/generalized_rupert_m1.pdf`, `Docs/generalized_rupert_m2.pdf`, `Docs/rupert_m3_summary.pdf`, `Docs/m3_milestone1..4.pdf`, `Docs/codim1_staircase_degree_proof.{tex,pdf}`, `Docs/rupert_m1_to_m7_atlas.pdf`
* **925-pair archival catalog & figures:** `Local/rupert_m1_to_m25_n50_archival.csv`, `Local/audit_m1_to_m25_n50_complete.txt`, `Docs/rupert_m1_to_m25_n50_tables.pdf`, `Docs/tables/*.tex`, `Docs/rupert_poly_degree_map.pdf` ($m \le 25$), `Docs/rupert_poly_degree_map_m13.pdf` ($m \le 13$), `Docs/rupert_lambda_by_mr_*.pdf`
