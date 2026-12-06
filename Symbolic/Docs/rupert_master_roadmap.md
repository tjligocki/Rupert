# Generalized Prince Rupert Problem: Strategic Master Plan ($m \le 25$, Theory, and Two Papers)

While `spencer` finishes the remaining 69 cases for $m \le 7, m < n \le 50$, this roadmap coordinates your five tracks so that computational upgrades, theoretical discoveries, table consolidation, and paper writing reinforce each other cleanly without wasted effort.

---

## Executive Map of the Five Tracks & Sequencing

| Phase | Timing | Primary Tracks | Concrete Milestones |
| :--- | :--- | :--- | :--- |
| **Phase A** | Now (while `spencer` runs $m \le 7$) | **Track 3 & Track 4 prep** | Upgrade `certify.py` ($1000\times$ reduced-cone speedup), expand `audit_table.py` witnesses, audit all 925 historical entries in $m \le 25, n \le 50$, and lock down the two-paper outlines. |
| **Phase B** | Immediately after `spencer` finishes | **Track 2 & Track 3** | Sync `Local/`, repair the 5 known $m \le 7$ local traps (`(3, 10)`, `(4, 29)`, `(7, 37)`, `(7, 43)`, `(7, 44)`), achieve **0 invariant violations across all 322 cases ($m \le 7, n \le 50$)**, and update `README.md`, `rupert_m1_to_m7_atlas.{md,tex,pdf}`. |
| **Phase C** | Next computational wave | **Track 1 & Track 3** | Deploy the **hybrid seeded + Riemannian L-BFGS + bridge-tree discovery engine** to sweep $8 \le m \le 25, m < n \le 50$ (603 cases) on `spencer` and other hosts, maintaining `0` invariant violations throughout. |
| **Phase D** | Parallel with Phase C | **Track 4** | Prove new universal closed-form families (Inverted $k$-Leg Spider, $9^{-m}$ staircase asymptotics, $4$-to-$3$ compression) and attack the flagship open problems ($m = 4$ Theorem B, $\lambda^*(4, 6) = \frac{9}{8}$). |
| **Phase E** | Drafting & polishing | **Track 5** | Assemble publication-ready LaTeX sections, theorem proofs, audited tables, and reproducibility appendices for both collaborative papers. |

---

## Track 2: Consolidation & Documentation Update for $m \le 7, n \le 50$

Once `run_ext_n50_ubuntu.py` finishes on `spencer`, you will have complete coverage of all **322 cases** in $1 \le m \le 7, m < n \le 50$.

### Consolidation Checklist
1. **Sync & Audit:** Pull all `Local/rupert_00[34567]_*` directories back to your laptop and run a full `audit_table.py` pass for $m = 1 \dots 7$ against `ResultsCombinedOrig.txt` and `Global/`.
2. **Close the Remaining Local Traps (Target: 0 Violations Across All 322 Cases):**
   * Certify the exact `DoubleHub(7, r=2)` quartic witness at `(7, 37)` and `(7, 44)` (removing the only 2 `[I5]` flags in `m = 7`).
   * Top up `(7, 43)` (or inspect any `[PEEL_WARN]` / `[I5]` flags from `m6_r1`, `m5_r1`, `m7_r1`).
   * Optionally re-certify `(3, 10)` and `(4, 29)` in `Local/` so `Local/` itself has zero discrepancies against `Global/` and `ResultsCombinedOrig.txt`.
3. **Update Core Documents & Build Unified Atlas:**
   * Upgrade `rupert_m1_to_m6_atlas.{md,tex}` $\to$ **`Docs/rupert_m1_to_m7_atlas.{md,tex,pdf}`** incorporating all $m \le 7, n \le 50$ results, the four $m = 7$ quartic trees, the `(7, 12)` exact rational family, the `(7, 23)` pure-$3$-nonzero quadratic crystal, the universal $k$-Leg Spider theorem, and the `(6, 49)` penultimate-stage test.
   * Update `README.md` with the new active tools (`audit_table.py`, `inspect_rupert.py`, `run_ext_n50_ubuntu.py`) and updated coverage counts.
   * Emit a clean, audited master numerical table (e.g., `ResultsAudited_m1_to_m7_n50.txt`) recording exact provenance (`GLOBAL_PROVEN`, `LOCAL_CERT`, `NUM_SHARP_VTX`) for every entry.

---

## Track 1 & Track 3: Why Algorithms Must Evolve for $m \le 25, m < n \le 50$

### Anatomy of the $m \le 25, m < n \le 50$ Frontier

The full triangle $1 \le m \le 25, m < n \le 50$ contains **925 cases** in total:
* **322 cases** ($m \le 7$): completing now on `spencer`.
* **603 remaining cases** ($8 \le m \le 25$):
  * **36 trivial cases** ($r = 0$, $m \mid n$): instantly proven $\lambda^* = q$.
  * **$\sim 210\text{--}230$ composite cases** ($\gcd(m, n) > 1$, $r \neq 0$): immediately inherit exact direct-sum witnesses from smaller reduced pairs $(m_0, n_0)$ with $m_0 \le 12$.
  * **$\sim 340\text{--}360$ genuinely new coprime cases** ($\gcd(m, n) = 1$).
* **Crucial structural gift of $n \le 50$:** For every $m \ge 17$, $3m \ge 51 > 50$, so **100% of non-divisible cases have $q \in \{1, 2\}$** (and for $m = 25$, $q = 1$ exclusively). Even for $13 \le m \le 16$, $q \le 3$. This means the $m = 8 \dots 25$ frontier is dominated by:
  * The **$q = 1$ ($n = m + r$)** and **$q = 2$ ($n = 2m + r$)** frustrated/immediate-crystal regimes (where we already have exact families at $r = 1$, $r = m - 1$, and $r = m - 2$ for *both* odd and even $m$!), plus
  * Early $q = 3 \dots 6$ crystallization windows at $m = 8 \dots 16$ (including our $k$-Leg Spider new-record predictions at `(9, 31)`, `(9, 40)`, `(11, 38)`, `(11, 49)`, and `(13, 45)`!).

### Four Algorithmic Bottlenecks Exposed by $m = 7$ — And Concrete Upgrades

Running the *current* pipeline unchanged up to $m = 25, n = 50$ will hit four hard walls that we already saw beginning to appear at $m = 7$:

| Bottleneck | What Happened at $m = 7$ | What Happens at $m = 25, n = 50$ | Targeted Algorithmic Fix |
| :--- | :--- | :--- | :--- |
| **1. `certify.py` Critical-Cone Matrix** | Dense $mn \times mn$ ($336 \times 336$) 145-dps `mp.eigsy` took $> 300\text{ s}$ on Zen 1. | $mn = 1250 \implies 1250 \times 1250$ `mp.eigsy` takes hours/days per case! | **Reduced-space critical cone:** Strip all locked zero entries ($\Delta_{ij} = 0$ where $|s_{ij}| < 1$) and locked pure rows *before* forming $A_C^T A_C$. Dimension drops from $1250 \to \sim 40\text{--}120$: **$1000\times$–$10{,}000\times$ speedup**, 100% exact! |
| **2. Blind Haar Restart Collapse** | `r = 2` (`(7, 37)`, `(7, 44)`) got `0/3200` hits on Double-Hub; `r = 3` got `1/3200`. | Exponentially many partial-crystallization decoys make blind Haar hit rates $< 10^{-6}$. | **Two-lane Seeded + Blind Discovery:** Keep blind restarts cleanly tracked, *plus* inject deterministic warm starts from (a) forward peeling, (b) all direct-sum partitions $U_1 \oplus U_2$, (c) our analytic witness library, and (d) a fast **discrete bridge-tree solver** over $2$-nonzero trees on $m$ vertices. |
| **3. Dense Epigraph SLSQP Scaling** | Per-restart cost scaled $\sim O(n^2)$ to $2.4\text{ s/r}$ on M1 at $(7, 45)$. | Dense SLSQP scales $O((mn)^3)$: $\sim 60\times$ slower per restart at $(25, 50)$. | **Riemannian Smooth-Max L-BFGS + Active-Set Polish:** Minimize smooth log-sum-exp $\frac{1}{\beta}\log\sum_i e^{\beta \|u_i\|_1}$ directly on $V_m(\mathbb{R}^n)$ via Cayley/polar retraction ($O(m^2 n)$ per step, $\beta$ continuation), then snap onto the sharp vertex with local SLSQP / active-set Newton! |
| **4. Exact Algebra (`eliminate.py`)** | Unreduced `msolve` timed out at $m \ge 6$ even on degree-$2$ Hub-Stars. | Unreduced `msolve` is infeasible for $m \ge 8$. | **Symmetry-Assisted Exact Verification:** Detect exact entry-magnitude orbits from the 100-dps polished $U^*$, solve the tiny reduced ideal ($2\text{--}5$ vars) with `msolve` to obtain candidate $(P_\lambda, P_M)$, and **symbolically verify** the parameterized matrix solves the full *unreduced* Stiefel equations + run full *unreduced* `certify.py` (100% rigorous `EXACT_LOCAL_CERTIFIED`!). |

### Applying These Improvements Retroactively to Existing Data
1. **Full Audit of `ResultsCombinedOrig.txt` ($m \le 25, n \le 50$):** First add the Universal $k$-Leg Spider, Inverted $k$-Leg Spider, and odd-$(m, 2m - 2)$ rational families into `audit_table.py`'s `[I5]` checker and run it over `m = 1..25` right now. That immediately generates a prioritized target list of every historical violation across $m \le 25$ (e.g., `(9, 31)`, `(9, 40)`, `(8, 34)`, `(8, 42)`, `(10, 36)`, `(12, 25)`, etc.).
2. **Retroactive Cleanup Pass on $m \le 7$:** Re-run `eliminate.py` with symmetry-assisted exact verification on the remaining `NUM_ONLY` crystallized cases (`(6, 11)`, `(6, 17)`, `(6, 23)`, `(7, 12)`, `(7, 23)`, `(7, 24)`, `(7, 26)`, `(7, 39)`, etc.) to upgrade them to full `EXACT_LOCAL_CERTIFIED` minimal polynomials!

---

## Track 4: Theoretical Synthesis & Forward Research Plan

### What Is Currently Known Rigorously (Zero Assumptions)

1. **Complete Unconditional All-$n$ Classifications ($m = 1, 2, 3$):**
   * Exact $\lambda^*(m, n)$, irreducible $P_\lambda(k)$ and $P_M(M)$, and Regime A sharpness for all $n \ge m$ at $m \in \{1, 2, 3\}$ (Universal Theorem B + audited base $3 \le n \le 14$ + Milestones 1–3 + audited $126$-core certificate $\mathcal{E}_{126}$).
   * Exact classification of every $P_M(M)$ degree collapse at $m = 3$ ($n \in \{10, 47, 127\}$) and crystallized $m = 4$ ($n \in \{7, 23, 113\}$).
2. **General Dimension-Independent Structural Theorems (All $m \le n$):**
   * Exact Trace Identity: $\lambda^*(m, mq) = q$ for all $m, q \ge 1$.
   * Theorem A ($|\mathcal{J}| \le \dim\ker\Gamma \le m - 1$), Theorem 1 (KKT), Theorems 2–3 (SONC/SOSC/Regime A sharpness).
   * Lemma 1 (Exact Pure-Row Peeling): $\lambda^*(m, n) \ge \lambda^*(m, n - m) + 1$, with equality whenever $\min_k p_k \ge 1$.
   * **Theorem C (Exact Closed-Form No-Duplicate-Mixed-Row Perturbation):** Proven for **every** $m \ge 2, n \ge m$.
   * Universal Dominant-Bin Partition (Lemma 2): extends directly to general $m$ via $\delta(\hat{u}_i) \ge 2\hat{u}_{i,k}^2$ for $i \notin B_k$.
3. **Exact Constructive Infinite Lower-Bound Families (Sharp Local Optima Across All $m$):**
   * **Immediate Hub-Star $K_{1, m-1}$** ($r = m - 1, q \ge 1$): $\deg 2$, exact rational whenever $2m = s^2$ ($m = 2, 8, 18, 32, \dots$).
   * **Delayed Inverted Hub-Star $K_{1, m-1}$** ($r = 1, q \ge 2m - 3$): $\deg 2$.
   * **Universal $k$-Leg Spider $S(2,\dots,2)$** ($m = 2k + 1, r = k, q \ge 3$): $\deg 2$ when $k = s^2$, else $\deg 4$; $\Delta(k) \to \frac{1}{8}^-$ as $k \to \infty$.
   * **Odd $(m, 2m - 2)$ Quadratic Family** ($q = 1, r = m - 2$, odd $m \ge 5$): $\lambda = 2\big(\frac{\sqrt{4m-3}+2}{\sqrt{4m-3}+4}\big)^2$, **exact rational** whenever $m = s^2 + s + 1$ ($m = 7, 13, 21, 31, \dots$).
   * **Even $(m, 2m - 2)$ Direct-Sum Family:** $(m/2, m - 1)^{\oplus 2}$ (two Hub-Stars).
   * **$m = 5$ Path-$P_5$ ($r = 2, 3$) & $m = 7$ Double-Hub / Inverted Spider ($r = 2, 4, 5$):** Exact quartic bridge trees.

### Prioritized Theoretical Research Plan (Short $\to$ Medium $\to$ Long Term)

1. **Short-Term Theorems (Weeks — High Probability of Complete Proofs):**
   * **Universal Inverted $k$-Leg Spider ($m = 2k + 1, r = k + 1, q \ge 2k - 1$):** Check whether $(3, 2)$ ($k = 1, q \ge 1$), $(5, 3)$ ($k = 2, q \ge 3$), and $(7, 4)$ ($k = 3, q \ge 5$) unite into a single exact dual formula to the $k$-Leg Spider, immediately predicting records at $(9, 68)$, $(11, 105)$, etc.
   * **Exact Asymptotics of the $(m, m + 1)$ Lower-Triangular Staircase:** Derive the limiting continuum/recurrence law explaining why $9^m \Delta(m, m + 1) \to C \approx 11.0425$ with ratio $\Delta(m-1)/\Delta(m) \to 9$.
   * **Universal Bridge-Tree Characterization:** Prove that any all-$2$-nonzero crystal with $\Gamma \succ 0$ is a **forest** (acyclic, hence $\le 2(m - 1)$ mixed rows per connected component) and classify optimal trees as a function of the residue fraction $r/m$.
   * **Generalize Exact Regime A Sharpness & Diagonal $\Gamma \succ 0$ Proofs** to all symmetric bridge-tree families above (extending Milestone 4, Proposition 1 to arbitrary $m$).

2. **Medium-Term Breakthroughs (Months — Core Open Conjectures):**
   * **Universal Theorem B ($|\mathcal{J}| = 0$) Beyond $m = 3$:** Investigate whether a direct geometric/perturbative proof (avoiding rank-by-rank casework) proves $\mathcal{J} = \emptyset$ for all $m \le n$, or at least for $m = 4$. (Once $|\mathcal{J}| = 0$ holds for $m = 4$, Theorem C + Lemma 4 immediately yield a finite peeling threshold for $m = 4$!)
   * **Rational Scale-Invariance Conjecture ($\lambda^*(d m_0, d n_0) = \lambda^*(m_0, n_0)$):** Attack the cleanest non-trivial test case **$\lambda^*(4, 6) = \lambda^*(2, 3) = \frac{9}{8}$**. Standard convex/SDP relaxations cap out at $n/m = \frac{3}{2}$, so proving $\lambda^*(4, 6) = \frac{9}{8}$ will likely uncover the exact discrete integrality obstruction governing the whole problem.
   * **Unified Frustrated-Stage Laws:** Formalize the $4$-to-$3$ penultimate bridge compression (`2:(2m-5) 3:2` at $q = 2m - 4$) and the glued-staircase construction (`(7, 9)` = two glued `(4, 5)` staircases).

3. **Long-Term Flagship Goals:**
   * Zero-assumption global proof of $(4, 5)$ ($291$ all-active strata) via Krawczyk/interval-Newton + SDP bounds.
   * Analytic localization theorem proving crystallization for all $m \ge 4$ without enumerating residual cores.

---

## Track 5: Structuring the Two Collaborative Papers

To preserve the strict epistemic firewall we have maintained between **unconditional global proofs** and **higher-dimensional local discovery / constructive families**, here is a natural strawman split for the two papers you are writing with your colleague *(we can adjust this immediately once you share the actual working scopes you and your colleague have in mind)*:

### Paper 1 — *Rigorous Theory and Complete All-$n$ Classification for $m \le 3$*
* **Core Thesis:** Complete, zero-symmetry-assumption global optimality classification of $f(m, n)$ for $m \in \{1, 2, 3\}$ and all $n \ge m$, together with the general structural optimization theory on $V_m(\mathbb{R}^n)$.
* **Key Sections:**
  1. Stiefel $\ell_1$-minimax formulation, exact Trace Identity ($m \mid n$), and general structural theorems (Theorem A, Theorem 1 KKT, Theorems 2–3 SONC/SOSC/Regime A sharpness, Lemma 1 Pure-Row Peeling, **Theorem C No-Duplicate-Mixed-Rows for all $m, n$**).
  2. Complete all-$n$ classifications for $m = 1$ and $m = 2$ (including the exact 6-variable KKT collapse).
  3. Universal Theorem B ($|\mathcal{J}| = 0$ for all $m = 3, n \ge 3$).
  4. Hybrid zero-assumption finite-base global certification ($m = 3, 3 \le n \le 14$, $484{,}342$ strata, exact `msolve` + outward-rounded 5D Path A v5.1 + independent `verify_certs.py` audit).
  5. Analytic peeling & rank stratification (Milestones 1–3: $n \ge 63 \to n \ge 24 \to$ exact $126$-core generic rank-$3$ reduction).
  6. Normalized inverse-dual $B$-space polytope reduction, audited $126$-core closure certificate $\mathcal{E}_{126}$, closed-form witness sharpness, and exact $P_M(M)$ degree-collapse classification ($n \in \{10, 47, 127\}$).
* **Readiness:** **~90% already written** across `generalized_rupert_m1.tex`, `generalized_rupert_m2.tex`, `rupert_m3_summary.tex`, and `m3_milestone1–4.tex`—primarily needs cohesive editing, unified notation, and a clean reproducibility artifact bundle.

### Paper 2 — *Higher-Dimensional Landscape ($m \ge 4$), Universal Bridge-Tree Crystals, and Certified Computational Exploration ($m \le 25, n \le 50$)*
* **Core Thesis:** Mapping the higher-dimensional Generalized Prince Rupert landscape up to $m \le 25, n \le 50$ via exact-algebraic local certification, exposing universal closed-form infinite families, frustrated-to-crystallized phase transitions, and key structural conjectures.
* **Key Sections:**
  1. High-precision discovery, symmetry-assisted exact elimination, 100-dps KKT/Regime-A certification, and 5-invariant table auditing (`[I1]`–`[I5]`)—showing how partial-crystallization decoy ladders trap naive numerical optimizers and how invariant auditing + hybrid seeding resolves them.
  2. Universal closed-form infinite families (Hub-Stars $K_{1, m-1}$, Inverted Hub-Stars, $k$-Leg Spiders & Inverted Spiders, odd-$(m, 2m-2)$ exact rational family, $m = 5$ Path-$P_5$ and $m = 7$ Double-Hub/Spider crystals, and $(m, m+1)$ $9^{-m}$ staircase scaling).
  3. Structural phenomenology: empirical all-activity ($|\mathcal{J}| = 0$), composite direct-sum decoupling & the **Rational Scale-Invariance Conjecture**, frustrated degree peaks vs. crystallized low-degree plateaus, and $4$-to-$3$ penultimate bridge compression.
  4. Curated, invariant-audited atlas for $m \le 7, n \le 50$ (exact algebraic polynomials) and $8 \le m \le 25, n \le 50$ (100-dps sharp-vertex certificates + new records over historical tables).
  5. Open conjectures and future directions (Theorem B for $m \ge 4$, $\lambda^*(4, 6) = \frac{9}{8}$, bridge-tree optimality).
* **Readiness:** **Core foundation established** through $m \le 7$ (`rupert_m1_to_m6_atlas.tex`, `m7_complete_findings.md`); will grow directly as Phases A–D execute.

---

## Immediate High-Value Actions We Can Start Right Now (While `spencer` Runs)

1. **Upgrade `certify.py` with the reduced-space critical cone** (eliminates the $O((mn)^3)$ bottleneck before we touch $m \ge 8$, and lets `certify.py` finish $n = 50$ in $< 2\text{ s}$ instead of $5\text{--}10\text{ min}$!).
2. **Expand `audit_table.py` (`[I5]` witnesses)** with the Universal $k$-Leg Spider and odd-$(m, 2m - 2)$ families, and run a diagnostic audit of `ResultsCombinedOrig.txt` across $m = 1 \dots 25, n \le 50$ to see the entire existing $8 \le m \le 25$ landscape before designing our Phase C runner.
3. **Align Track 5** with the actual division of topics between your two collaborative papers.