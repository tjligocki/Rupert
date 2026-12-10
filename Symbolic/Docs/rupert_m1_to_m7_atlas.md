# Generalized Prince Rupert Tree of Knowledge ($m = 1 \dots 7$, $m < n \le 50$): Unified Laws, Exact Minimal Polynomials & Complete Family Atlas

Across all **322 cases** spanning $1 \le m \le 7,\; m < n \le 50$ ($49$ at $m = 1$, $48$ at $m = 2$, $47$ at $m = 3$, $46$ at $m = 4$, $45$ at $m = 5$, $44$ at $m = 6$, and $43$ at $m = 7$), **100% (`322 / 322`) carry exact primitive $\mathbb{Q}$-irreducible minimal polynomials $P_\lambda(k)$ and $P_M(M)$** (`121` `EXACT_GLOBAL_PROVEN` + `201` `EXACT_LOCAL_CERTIFIED`, **`0` remaining `NUMERICAL_ONLY`**), collapsing across shift-invariance to exactly **`59` unique algebraic surpluses $P_\Delta(\Delta) = P_\lambda(\Delta + q)$**. Every single instance is strictly all-active ($|\mathcal{J}| = 0$) and certified as a Regime A first-order sharp vertex (`REGIME_A_SHARP_VERTEX`) at $100$-digit arbitrary precision with zero symmetry assumptions (`symmetry_reduced = false`) in `certify.py`.

Running `audit_table.py` yields **0 invariant violations** across all five mathematical invariants (`[I1]`–`[I5]`) in `Local/`, `Global/`, and `Merged`, finishing **29–0 unbeaten** against `ResultsCombinedOrig.txt` across the 320 overlapping $m \le 7$ pairs (and **197–0 unbeaten** across the full $m \le 25,\; n \le 50$ archival dataset). See `Docs/rupert_poly_degree_map.pdf` for the complete $(m, r)$ degree heatmap and log–log degree-vs-height distribution of all 59 unique $P_\Delta$.

---

## 1. Formulation & Strict Epistemic Boundaries

For integers $1 \le m \le n$, write $n = mq + r$ with $q = \lfloor n / m \rfloor \ge 1$ and $r \in \{0, 1, \dots, m - 1\}$. Over the Stiefel manifold $V_m(\mathbb{R}^n) = \{U \in \mathbb{R}^{n \times m} : U^T U = I_m\}$,

$$
M^*(m, n) := \min_{U \in V_m(\mathbb{R}^n)} \max_{1 \le i \le n} \Vert u_i \Vert_1,
\qquad
f(m, n) := \frac{1}{M^*(m, n)},
\qquad
\lambda^*(m, n) := f(m, n)^2 = \frac{1}{(M^*(m, n))^2},
$$

with excess $\Delta(m, q, r) := \lambda(m, mq + r) - q$, inactive-row set $\mathcal{J} := \{i : \Vert u_i \Vert_1 < M\}$, and primitive $\mathbb{Q}$-irreducible minimal polynomials $P_\lambda(k) \in \mathbb{Z}[k]$, $P_\Delta(\Delta) = P_\lambda(\Delta + q)$, and $P_M(M) \in \mathbb{Z}[M]$ (positive leading coefficients).

We strictly preserve the separation between global optimality proofs and exact algebraic local certificates:

1. **`EXACT_GLOBAL_PROVEN` (`121 / 322` in $m \le 7$):** Unconditionally proven for every $n \ge m$ at $m \in \{1, 2, 3\}$ (via the Trace Identity, Universal Theorem B, pure-row peeling, Milestones 1–4, and the audited $126$-core closure certificate $\mathcal{E}_{126}$) and for every divisible pair $m \mid n$ ($r = 0$, all $m \ge 1$).
2. **`EXACT_LOCAL_CERTIFIED` (`201 / 322` in $m \le 7$):** Exact primitive $\mathbb{Q}$-irreducible minimal polynomials $P_\lambda(k)$ and $P_M(M)$ extracted via `msolve` Gröbner/RUR elimination (augmented where needed with Rabinowitsch $\Delta \ne 0$ saturation, exact $\mathbb{Z}/2\mathbb{Z}$-quotient staircase recurrences, C-speed `python-flint` factorization, parallel FLINT Wiedemann / Padé-GCD CRT Krylov recovery, and Legendre-norm field-split verification) and verified **unreduced** (`symmetry_reduced = false`) at $100$-dps in `certify.py` for primal feasibility, scale-invariant polynomial residuals ($\le 10^{-80}$, reaching $1.38 \times 10^{-1264}$ at `(7, 43)`), Theorem 1 KKT, and Theorem 3(1) Regime A sharpness ($\mathcal{C}(U^*) = \{0\}$). These prove strict local optimality and exact algebraic lower bounds $\lambda^*(m, n) \ge \lambda$, not global optimality.
3. **`NUMERICAL_ONLY` (`0 / 322` in $m \le 7$):** Fully retired across $1 \le m \le 7,\; m < n \le 50$ (active only for higher dimensions $8 \le m \le 25$ in the 925-pair archival dataset).

---

## 2. The Nine Structural Laws ("Tree of Knowledge")

### Law 1: Composite Direct-Sum Decoupling & The Rational Scale-Invariance Conjecture

Across all 322 audited cases ($m \le 7, n \le 50$) — and across all 950 merged entries through $m \le 25$ — whenever $d = \gcd(m, n) = \gcd(m, r) > 1$, the discovered optimum decouples identically into $d$ independent copies of the reduced coprime problem $(m_0, n_0) = (m/d, n/d)$, with **0** exceptions across both frustrated and crystallized regimes:

* **$m = 4, r = 2$ ($d = 2$):** $(4, 4q + 2) = (2, 2q + 1)^{\oplus 2}$ ($\Delta = \frac{1}{8}$) for all $q = 1 \dots 12$.
* **$m = 6, r = 2$ ($d = 2$):** $(6, 6q + 2) = (3, 3q + 1)^{\oplus 2}$ across both frustrated stages ($(6, 8) = (3, 4)^{\oplus 2}$, $(6, 14) = (3, 7)^{\oplus 2}$) and all crystallized multiples $q = 3 \dots 8$ ($\Delta = 15 - 4\sqrt{14}$).
* **$m = 6, r = 3$ ($d = 3$):** $(6, 6q + 3) = (2, 2q + 1)^{\oplus 3}$ ($\Delta = \frac{1}{8}$) for all $q = 1 \dots 7$.
* **$m = 6, r = 4$ ($d = 2$):** $(6, 6q + 4) = (3, 3q + 2)^{\oplus 2}$ ($\Delta = 10 - 4\sqrt{6}$) for all $q = 1 \dots 7$.
* **$r = 0$ ($d = m$, proven globally):** $(m, mq) = (1, q)^{\oplus m}$ ($\Delta = 0$).

> **Rational Scale-Invariance Conjecture.** For every integer $d \ge 1$ and $1 \le m_0 \le n_0$, $\lambda^*(d m_0, d n_0) = \lambda^*(m_0, n_0)$, i.e., $\lambda^*(m, n)$ depends exclusively on the reduced rational ratio $n / m \in \mathbb{Q}_{\ge 1}$.

---

### Law 2: Frustrated-to-Crystallized Phase Transitions & Low-Degree Plateaus

Along every coprime residue class $(m, r)$ ($\gcd(m, r) = 1$), any all-$2$-nonzero bridge tree with column pure-row deficits $d_k = q - p_k \ge 0$ unlocks at $q_{\mathrm{crit}} = d_{\max} = \max_k d_k$:

* For $q < q_{\mathrm{crit}}$ (**Frustrated Regime**), higher-support rows ($3$- through $m$-nonzero) couple into sharp vertices whose algebraic degree climbs dramatically before collapsing: peaking at $\deg P_\lambda = 8$ at `(3, 7)`, `28` at `(4, 13)`, `128` at `(5, 21)`, `496` at `(6, 31)`, and **`2048`** (`1185`-digit $P_\Delta$ height) at `(7, 43)`. Across all 59 unique $P_\Delta$, the logarithmic height scales tightly as $\log_{10} \|P_\Delta\|_\infty \approx 0.55\,\deg P_\Delta$.
* For $q \ge q_{\mathrm{crit}}$ (**Crystallized Regime**), an all-$2$-nonzero bridge tree unlocks and propagates permanently via Lemma 1 pure-row peeling ($\lambda(m, mq + r) = q + \Delta^*(m, r)$), locking onto a strictly shift-invariant minimal polynomial $P_\lambda(k; q) = P_\Delta(k - q)$.
* **Decisive prime-$m = 7$ finding:** Every single crystallized family across $m = 1 \dots 7$ stabilizes at **$\deg P_\Delta \in \{1, 2, 4\}$** (at $m = 7$, symmetric diameter-$\le 4$ trees—Double-Hub and Spider $S(2, 2, 2)$—strictly beat $3$-edge-class paths such as $P_7$, keeping $\deg P_\Delta \le 4$).

---

### Law 3: Universal All-$m$ Hub-Star Families ($r = m - 1$ and $r = 1$)

For **every** $m \ge 2$, the two extreme coprime residues admit exact all-active $2(m - 1)$-bridge $K_{1, m - 1}$ Hub-Star witnesses:

1. **Immediate Hub-Star ($r = m - 1$, $n = mq + m - 1$, all $q \ge 1$):** Pure counts $(q, q - 1, \dots, q - 1)$ achieve
   $$
   \Delta_+(2) = \frac{1}{8},
   \qquad
   \Delta_+(m) = \frac{(m - 1)\big(m + 2 - 2\sqrt{2m}\big)}{(m - 2)^2} \quad (m \ge 3),
   $$
   solving $(m - 2)^2 \Delta^2 - 2(m - 1)(m + 2)\Delta + (m - 1)^2 = 0$. Confirmed across **100%** of $m = 2 \dots 7, n \le 50$ (and all 110 $r = m - 1$ pairs through $m = 25$); collapses to exact rational $\lambda$ whenever $2m = s^2$ ($m = 2, 8, 18, 32, \dots$).
2. **Delayed Inverted Hub-Star ($r = 1$, $n = mq + 1$, all $q \ge q_{\mathrm{crit}}(m, 1) = 2m - 3$):** Pure counts $(q, \dots, q, q - (2m - 3))$ achieve
   $$
   \Delta_-(2) = \frac{1}{8},
   \qquad
   \Delta_-(m) = \frac{(4m^2 - 9m + 6) - 2(m - 1)\sqrt{4m^2 - 10m + 8}}{(m - 2)^2} \quad (m \ge 3),
   $$
   solving $(m - 2)^2 \Delta^2 - 2(4m^2 - 9m + 6)\Delta + 1 = 0$. Confirmed through $m = 5$ (`(5, 36), (5, 41), (5, 46)` at $q_{\mathrm{crit}} = 7$); predicted exact onset at `(6, 55)` ($q = 9$) and `(7, 78)` ($q = 11$).

---

### Law 4: Universal $k$-Leg Spider Family ($m = 2k + 1,\; r = k,\; q \ge 3$)

Every odd dimension $m = 2k + 1$ at residue $r = k$ follows a universal three-stage ladder: Stage 1 (`1:1 2:k 3:(2k)` at $q = 1$), Stage 2 (`1:(2k+2) 2:k 3:(2k)` at $q = 2$), and crystallization at **$q \ge 3$** onto the $k$-Leg Spider $S(2, \dots, 2)$ (`1:((2k+1)q - 3k) 2:(4k)`), where the $2k a^2$ terms cancel identically to yield:

$$
a(k) = 1 + \sqrt{k} - \sqrt{k + \tfrac{1}{2} + 2\sqrt{k}},
\qquad
\Delta(k) = 2k\,a(k)^2 \xrightarrow{k \to \infty} \frac{1}{8}^-,
$$

with exact shift-invariant polynomial:
* **Quadratic ($\deg 2$) whenever $k = s^2$ is a square ($m = 3, 9, 19, 33, \dots$):** $\Delta^2 - 2s^2(4s^2 + 8s + 3)\Delta + s^4 = 0$ ($k = 1$: $m = 3, r = 1$; $k = 4$: confirmed at `(9, 31)`, `(9, 40)`, `(9, 49)` with $\Delta = 140 - 24\sqrt{34}$).
* **Quartic ($\deg 4$) for non-square $k$ ($m = 5, 7, 11, 13, \dots$):** $\big(\Delta^2 - 2k(4k + 3)\Delta + k^2\big)^2 - 256 k^3 \Delta^2 = 0$ (exact match at $m = 5, r = 2$, $m = 7, r = 3$, and `(11, 38)`).

---

### Law 5: Prime-$m = 7$ Symmetric Dual Bridge Trees ($r \in \{2, 3, 4, 5\}$)

All four intermediate coprime residues of $m = 7$ crystallize onto two dual pairs of symmetric $12$-bridge ($2m - 2 = 12$) diameter-$\le 4$ quartic trees, all certified as `EXACT_LOCAL_CERTIFIED` Regime A sharp vertices:

| Residue | Crystal Topology ($12$ bridges) | Pure Deficits $d_k$ | Onset $q_{\mathrm{crit}}$ ($n_{\mathrm{crit}}$) | Exact Shift Quartic $P_\Delta(\Delta) = 0$ | Exact $\Delta = \lambda - q$ |
| :---: | :--- | :---: | :---: | :--- | :---: |
| $r = 2$ | **Double-Hub** | $(0,0,0,0,0,5,5)$ | $5$ (`(7, 37)`) | $81\Delta^4 - 2376\Delta^3 + 9304\Delta^2 - 1056\Delta + 16$ | $0.017989837225$ |
| $r = 3$ | **Spider $S(2, 2, 2)$** | $(0,0,0,0,3,3,3)$ | $3$ (`(7, 24)`) | $\Delta^4 - 180\Delta^3 + 1206\Delta^2 - 1620\Delta + 81$ | $0.051997140363$ |
| $r = 4$ | **Inverted Spider $S(2, 2, 2)$** | $(0,0,0,1,1,1,5)$ | $5$ (`(7, 39)`) | $\Delta^4 - 112\Delta^3 - 3360\Delta^2 - 64768\Delta + 8704$ | $0.133459237376$ |
| $r = 5$ | **Inverted Double-Hub** | $(0,0,1,1,1,1,3)$ | $3$ (`(7, 26)`) | $81\Delta^4 - 540\Delta^3 - 3962\Delta^2 - 43868\Delta + 9649$ | $0.215636263214$ |

*(Note: Both `r = 2` and `r = 3` admit closed-form nested/biquadratic radicals: $\Delta(7, 2) = \frac{66 + 32\sqrt{2} - \sqrt{6368 + 4224\sqrt{2}}}{9}$ and $\Delta(7, 3) = 45 + 24\sqrt{3} - 30\sqrt{2} - 18\sqrt{6}$.)*

---

### Law 6: Universal Odd-$(m, 2m - 2)$ Quadratic Family & Exact Rational Optima ($m = s^2 + s + 1$)

For **every odd $m \ge 5$ at $q = 1, r = m - 2$ ($n = 2m - 2$)** with `row_nnz = 1:2 2:(2m-8) 3:4`:

$$
a(m) = \frac{2}{\sqrt{4m - 3} + 4},
\qquad
\lambda(m, 2m - 2) = 2\left(\frac{\sqrt{4m - 3} + 2}{\sqrt{4m - 3} + 4}\right)^2,
$$

satisfying $(4m - 19)^2 \lambda^2 - 4(16m^2 - 72m + 109)\lambda + 4(4m - 7)^2 = 0$. Whenever $m = s^2 + s + 1$ ($s \ge 2$, so $4m - 3 = (2s + 1)^2$), the radical vanishes completely, producing an infinite family of **exact rational sharp vertices**:
* $s = 2$: $(7, 12) \to \lambda = \frac{98}{81}$ ($f = \frac{7\sqrt{2}}{9}$ — `EXACT_LOCAL_CERTIFIED`);
* $s = 3$: $(13, 24) \to \lambda = \frac{162}{121}$ ($f = \frac{9\sqrt{2}}{11}$ — certified at 100 dps in `Local/`);
* $s = 4$: $(21, 40) \to \lambda = \frac{242}{169}$ (certified at 100 dps in `Local/`); $s = 5$: $(31, 60) \to \lambda = \frac{338}{225}$.

---

### Law 7: The Universal Balanced Staircase-Partition Law for $r = 1$ ($m - 1 \le q \le 2m - 3$)

On the upper frustrated ladder of $r = 1$ ($n = mq + 1$, $m - 1 \le q \le 2m - 3$), pure-row counts are $(q, \dots, q, 0)$, leaving $q + 1$ mixed rows organized into $k = q - m + 2 \in \{1, \dots, m - 1\}$ disjoint spoke-staircase blocks of sizes $s_1 + \dots + s_k = m - 1$ (each size-$s$ block using $s + 1$ mixed rows). To leading order in $\varepsilon = \sqrt{\Delta}$, a size-$s$ block incurs hub $\ell_1$-cost $M(s)\,\varepsilon$, where

$$
M(s) := \sqrt{2} + \sum_{r = 2}^{s} 2\sqrt{\frac{r}{r + 1}},
\qquad
\Delta \approx \frac{1}{4\left(\sum_{i = 1}^{k} M(s_i)\right)^2}.
$$

Because $M(r) - M(r - 1) = 2\sqrt{\frac{r}{r + 1}}$ is **strictly increasing**, $M(s)$ is **strictly convex**, proving that $\Delta$ is uniquely maximized by the **balanced equipartition** of $m - 1$ into $k = q - m + 2$ parts. All **15 / 15** cases across $m = 3 \dots 7$ now carry exact minimal polynomials, revealing an exact algebraic degree pattern at $k = 1$ ($q = m - 1$):
* **Odd $m$ (`(3, 7)`, `(5, 21)`, `(7, 43)`):** $\deg P_\lambda = \deg P_M = 2^{2m - 3} \in \{8, 128, 2048\}$, every $P_\Delta$ is **monic** ($\mathrm{lc}(P_\Delta) = 1$), and $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$ collapses completely.
* **Even $m$ (`(4, 13)`, `(6, 31)`):** $\deg P_\lambda = 2\,\deg P_\lambda(m, m + 1) \in \{28, 496\}$ with $\deg P_M = 2\deg P_\lambda$ (`56, 992`).

| $(m, n)$ | $q$ | $k = q - m + 2$ | Balanced Partition | Certified `row_nnz` | Certified $\Delta = \lambda - q$ | $\deg P_\lambda$ | $\deg P_M$ | $P_\Delta$ Height / Notes |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `(3, 7)` | $2$ | $1$ | `(2)` | `1:4 2:1 3:2` | `$0.0302763684` | $8$ | $8$ | `3d`, monic (`Global`) |
| `(3, 10)` | $3$ | $2$ | `(1, 1)` | `1:6 2:4` | `$0.0333704529` | $2$ | $2$ | `2d`, (`Global`, $K_{1,2}$) |
| `(4, 13)` | $3$ | $1$ | `(3)` | `1:9 2:1 3:1 4:2` | `$0.0121398138` | $28$ | $56$ | `17d`, (`EXACT_LOCAL`) |
| `(4, 17)` | $4$ | $2$ | `(2, 1)` | `1:12 2:3 3:2` | `$0.0136041075` | $6$ | $12$ | `5d`, (`EXACT_LOCAL`) |
| `(4, 21)` | $5$ | $3$ | `(1, 1, 1)` | `1:15 2:6` | `$0.0147186258` | $2$ | $4$ | `2d`, ($K_{1,3}$) |
| `(5, 21)` | $4$ | $1$ | `(4)` | `1:16 2:1 3:1 4:1 5:2` | `$0.0063155732` | $128$ | $128$ | `55d`, monic in $\Delta$ |
| `(5, 26)` | $5$ | $2$ | `(2, 2)` | `1:20 2:2 3:4` | `$0.0072246480` | $8$ | $16$ | `7d`, (`EXACT_LOCAL`) |
| `(5, 31)` | $6$ | $3$ | `(2, 1, 1)` | `1:24 2:5 3:2` | `$0.0076933083` | $8$ | $16$ | `6d`, (`EXACT_LOCAL`) |
| `(5, 36)` | $7$ | $4$ | `(1, 1, 1, 1)` | `1:28 2:8` | `$0.0082016837` | $2$ | $4$ | `3d`, ($K_{1,4}$) |
| `(6, 31)` | $5$ | $1$ | `(5)` | `1:25 2:1 3:1 4:1 5:1 6:2` | `$0.0038142708` | $496$ | $992$ | `358d`, (`EXACT_LOCAL`) |
| `(6, 37)` | $6$ | $2$ | `(3, 2)` | `1:30 2:2 3:3 4:2` | `$0.0043470443` | $28$ | $56$ | `26d`, (**new basin record**) |
| `(6, 43)` | $7$ | $3$ | `(2, 2, 1)` | `1:35 2:4 3:4` | `$0.0046865090` | $6$ | $12$ | `6d`, (`EXACT_LOCAL`) |
| `(6, 49)` | $8$ | $4$ | `(2, 1, 1, 1)` | `1:40 2:7 3:2` | `$0.0049392833` | $8$ | $16$ | `8d`, (**new basin record**) |
| `(7, 43)` | $6$ | $1$ | `(6)` | `1:36 2:1 3:1 4:1 5:1 6:1 7:2` | `$0.0025337911` | $2048$ | $2048$ | `1185d`, **monic in $\Delta$** (peak) |
| `(7, 50)` | $7$ | $2$ | `(3, 3)` | `1:42 2:2 3:2 4:4` | `$0.0028927895` | $32$ | $32$ | `28d`, $\mathbb{Q}(M)=\mathbb{Q}(\lambda)$ |

---

### Law 8: The $(m, m + 1)$ Lower-Triangular Staircase Law ($9^{-m}$ Decay & $2^{2m-4}$ Degrees)

At $q = 1, r = 1$ ($n = m + 1$), every dimension $m = 2 \dots 7$ selects the exact lower-triangular staircase (`1:1 2:1 ... (m-1):1 m:2`), with $\Delta(m, m + 1)$ decaying asymptotically by a factor of $9$ per dimension. With all six minimal polynomials now proven, every member has constant term $c_0(P_\Delta) = 1$, $\deg P_M = 2\deg P_\lambda$, and odd dimensions follow the exact power-of-two law $\deg P_\lambda = 2^{2m - 4}$ (`4, 64, 1024` for $m = 3, 5, 7$):

| $(m, m + 1)$ | `row_nnz` | $\Delta(m, m + 1) = \lambda - 1$ | Ratio $\Delta(m - 1) / \Delta(m)$ | Rescaled $9^m \Delta(m, m + 1)$ | $\deg P_\lambda$ | $\deg P_M$ | $h(P_\Delta)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $(2, 3)$ | `1:1 2:2` | $0.125000000000$ | — | $10.12500$ | $1$ | $2$ | `1d` |
| $(3, 4)$ | `1:1 2:1 3:2` | $0.014924789378$ | $8.3753$ | $10.88017$ | $4$ | $8$ | `2d` |
| $(4, 5)$ | `1:1 2:1 3:1 4:2` | $0.001679598390$ | $8.8859$ | $11.01985$ | $14$ | $28$ | `6d` |
| $(5, 6)$ | `1:1 2:1 3:1 4:1 5:2` | $0.000186955890$ | $8.9839$ | $11.03956$ | **`64`** | `128` | `29d` |
| $(6, 7)$ | `1:1 2:1 3:1 4:1 5:1 6:2` | $0.000020777783$ | $8.9979$ | $11.04217$ | **`248`** | `496` | `119d` |
| $(7, 8)$ | `1:1 2:1 3:1 4:1 5:1 6:1 7:2` | $0.000002308713$ | $8.9997$ | $11.04250$ | **`1024`** | `2048` | `483d` |

---

### Law 9: Exact `Leaf2Staircase(m, q = m - 2)` & `BinaryDeficitTree(m, q = 2)` Ladders ($r = 1$)

Two additional $r = 1$ families govern the intermediate frustrated corridor $2 \le q \le m - 2$:

1. **`Leaf2Staircase(m, q = m - 2)` (`(5, 16)`, `(6, 25)`, `(7, 36)`):** A rank-1 staircase terminated by a 2-column leaf block (`(c_{m-3}, c_{m-2})`), which eliminates algebraically via $s = \sqrt{2(1 + \Delta)}$ and $\widehat{M} = 1/\sqrt{\Delta}$ to the $m$-variable system $c_0^2 = 1 + q\widehat{M}^2$, $\widehat{M}^2(s^2 - 2) = 2$, and $((s - 1)c_{m-3})^2 = 2((s - 1)\widehat{M} - 1)^2$. Exact minimal polynomials hit $\deg P_\lambda = 80$ (`h = 41d`, $\deg P_M = 80$) at `(5, 16)`, `256` (`h = 120d`, $\deg P_M = 512$) at `(6, 25)`, and `1088` (`h = 735d`, $\deg P_M = 2176$) at `(7, 36)`.
2. **`BinaryDeficitTree(m, q = 2)` (`(6, 13)`, `(7, 15)` — extending through `(24, 49)`):** Rank-1 Gram-deficit ($I - U^T U = w w^T$) binary merge trees built from atomic blocks $\{P_2, P_1, P_0, K_2, K_3, K_4\}$. Exact elimination proves $\deg P_\lambda = 448$ (`h = 216d`, $\deg P_M = 896$) at `(6, 13)` and $\deg P_\lambda = 200$ (`h = 101d`, exact field collapse $\deg P_M = 200$) at `(7, 15)`.

---

## 3. Partial-Crystallization Decoy Ladders & The 29–0 Audit Ledger

A central computational lesson of the $m = 5 \dots 7$ campaign is that complex bridge crystals crystallize **one leg or hub at a time** (via the $4$-to-$3$ compression motif `2:9 3:2`), creating chains of strictly sharp local optima whose attraction basins shrink exponentially as each piece locks in:

* **$m = 7, r = 3$ (Spider $S(2, 2, 2)$ legs):** $0 \to 1 \to 2 \to 3$ crystallized legs (`0.04897 -> 0.05006 [73 hits] -> 0.05106 [18 hits] -> 0.051997 [2 hits]`). The $2$-leg decoy trapped historical `(7, 38)`.
* **$m = 7, r = 2$ (Double-Hub deficit-$5$ hubs):** $0 \to 1 \to 2$ crystallized hubs (`0.016936 [14 hits] -> 0.017498 [1 hit] -> 0.017990 [0/3200 blind, certified via DoubleHub seed]`). The $1$-hub decoy trapped both `ResultsCombinedOrig.txt` and blind 3200-restart search at `(7, 37)` and `(7, 44)`.

Combining adaptive Lemma 1 peeling, `[I1]`–`[I5]` invariant auditing (`audit_table.py`), and unreduced analytic-seed certification produced a clean **29–0** sweep over `ResultsCombinedOrig.txt` in $m \le 7$ (`19` new higher basins + `10` kink-stall fixes + the new `(7, 50)` record).

---

## 4. Complete Family Tables ($m = 1 \dots 7$, $m < n \le 50$ — 322 / 322 Exact)

### Families $m = 1, 2, 3$ (All $n \ge m$, Unconditionally `EXACT_GLOBAL_PROVEN`)

| $(m, n)$ | $(q, r)$ | `row_nnz` | $\lambda^*(m, n)$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(1, q)$ | $(q, 0)$, $q \ge 1$ | `1:q` | $q$ | $0$ | $1$ | $k - q$ |
| $(2, 2q)$ | $(q, 0)$, $q \ge 1$ | `1:2q` | $q$ | $0$ | $1$ | $k - q$ |
| $(2, 2q + 1)$ | $(q, 1)$, $q \ge 1$ | `1:(2q-1) 2:2` | $q + \frac{1}{8}$ | $0.1250000000$ | $1$ | $8k - (8q + 1)$ |
| $(3, 3q)$ | $(q, 0)$, $q \ge 1$ | `1:3q` | $q$ | $0$ | $1$ | $k - q$ |
| $(3, 4)$ | $(1, 1)$ | `1:1 2:1 3:2` | $1.014924789378$ | $0.0149247894$ | $4$ | $4k^4 - 28k^3 - 7k^2 + 16k + 16$ |
| $(3, 7)$ | $(2, 1)$ | `1:4 2:1 3:2` | $2.030276368396$ | $0.0302763684$ | $8$ | $k^8 - 24k^7 + 212k^6 - 896k^5 + 1910k^4 - 1912k^3 + 740k^2 - 464k + 625$ |
| $(3, 3q + 1)$ | $(q, 1)$, $q \ge 3$ | `1:(3q-3) 2:4` | $q + 15 - 4\sqrt{14}$ | $0.0333704529$ | $2$ | $k^2 - 2(q + 15)k + (q^2 + 30q + 1)$ *(confirmed through $q = 16$, $n = 49$)* |
| $(3, 3q + 2)$ | $(q, 2)$, $q \ge 1$ | `1:(3q-2) 2:4` | $q + 10 - 4\sqrt{6}$ | $0.2020410289$ | $2$ | $k^2 - 2(q + 10)k + (q^2 + 20q + 4)$ *(confirmed through $q = 16$, $n = 50$; $\deg P_M = 2$ at $n = 47$)* |

---

### Families $m = 4$ ($n = 5 \dots 50$; $r = 0$ Proven Global, $r \neq 0$ `EXACT_LOCAL_CERTIFIED`)

| $(4, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(4, 4q)$ | $(q, 0)$, $q = 2 \dots 12$ | `1:4q` | $q$ | $0$ | $1$ | $k - q$ |
| $(4, 5)$ | $(1, 1)$ | `1:1 2:1 3:1 4:2` | $1.001679598390$ | $0.0016795984$ | $14$ | $16384k^{14} - 311296k^{13} + 1953792k^{12} - \dots - 21600k + 10000$ |
| $(4, 9)$ | $(2, 1)$ | `1:5 2:2 4:2` | $2.007518613992$ | $0.0075186140$ | $14$ | $65536k^{14} - 2228224k^{13} + 30457856k^{12} - \dots - 2222764498k + 274598041$ |
| $(4, 13)$ | $(3, 1)$ | `1:9 2:1 3:1 4:2` | $3.012139813752$ | $0.0121398138$ | $28$ | $268435456k^{28} - 20937965568k^{27} + \dots + 128344235888121365025$ |
| $(4, 17)$ | $(4, 1)$ | `1:12 2:3 3:2` | $4.013604107520$ | $0.0136041075$ | $6$ | $1024k^6 - 36928k^5 + 529121k^4 - 3898328k^3 + 15696472k^2 - 32931936k + 28242192$ |
| $(4, 4q + 1)$ | $(q, 1)$, $q = 5 \dots 12$ | `1:(4q-5) 2:6` | $q + \frac{17 - 12\sqrt{2}}{2}$ | $0.0147186258$ | $2$ | $4k^2 - 4(2q + 17)k + (4q^2 + 68q + 1)$ *(all 8 multiples $n = 21 \dots 49$)* |
| $(4, 4q + 2)$ | $(q, 2)$, $q = 1 \dots 12$ | `1:(4q-2) 2:4` | $q + \frac{1}{8}$ | $0.1250000000$ | $1$ | $8k - (8q + 1)$ *(direct sum $(2, 2q + 1)^{\oplus 2}$, $n = 6 \dots 50$)* |
| $(4, 4q + 3)$ | $(q, 3)$, $q = 1 \dots 11$ | `1:(4q-3) 2:6` | $q + \frac{9 - 6\sqrt{2}}{2}$ | $0.2573593129$ | $2$ | $4k^2 - 4(2q + 9)k + (4q^2 + 36q + 9)$ *(Hub-Star $K_{1,3}$, $n = 7 \dots 47$; $\deg P_M = 2$ at $n = 7, 23$)* |

---

### Families $m = 5$ ($n = 6 \dots 50$; $r = 0$ Proven Global, $r \neq 0$ `EXACT_LOCAL_CERTIFIED`)

| $(5, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ / $P_\Delta(\Delta)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(5, 5q)$ | $(q, 0)$, $q = 2 \dots 10$ | `1:5q` | $q$ | $0$ | $1$ | $k - q$ (**proven global**) |
| $(5, 6)$ | $(1, 1)$ | `1:1 2:1 3:1 4:1 5:2` | $1.000186955890$ | $0.0001869559$ | $64$ | `Codim1Staircase(5)`; exact $P_\Delta$ ($h = 29\text{d}$, $\mathrm{lc} = 1099511627776$, $c_0 = 1$, $\deg P_M = 128$) |
| $(5, 11)$ | $(2, 1)$ | `1:6 2:2 3:1 5:2` | $2.002789231972$ | $0.0027892320$ | $28$ | Frustrated Stage 2; exact $P_\Delta$ ($h = 12\text{d}$, $\mathrm{lc} = 4096$, $c_0 = 256$, $\deg P_M = \deg P_\lambda$) |
| $(5, 16)$ | $(3, 1)$ | `1:11 2:2 3:1 5:2` | $3.004375528501$ | $0.0043755285$ | $80$ | `Leaf2Staircase(5, q=3)`; exact $P_\Delta$ ($h = 41\text{d}$, $\mathrm{lc} = 2^{48}$, $c_0 = 1.214\times 10^{20}$, $\deg P_M = \deg P_\lambda$) |
| $(5, 21)$ | $(4, 1)$ | `1:16 2:1 3:1 4:1 5:2` | $4.006315573235$ | $0.0063155732$ | $128$ | Balanced `(4)`, monic in $\Delta$; exact $P_\Delta$ ($h = 55\text{d}$, $\mathrm{lc} = 1$, $c_0 = 3.418\times 10^{34}$, $\deg P_M = \deg P_\lambda$) |
| $(5, 26)$ | $(5, 1)$ | `1:20 2:2 3:4` | $5.007224647975$ | $0.0072246480$ | $8$ | $625k^8 - 26800k^7 + 459120k^6 - \dots + 384160000$ (balanced `(2, 2)`, $\deg P_M = 16$) |
| $(5, 31)$ | $(6, 1)$ | `1:24 2:5 3:2` | $6.007693308269$ | $0.0076933083$ | $8$ | $16k^8 - 1728k^7 + 74856k^6 - \dots + 2566674097$ (balanced `(2, 1, 1)`, $\deg P_M = 16$) |
| $(5, 5q + 1)$ | $(q, 1)$, $q = 7, 8, 9$ | `1:(5q-7) 2:8` | $q + \frac{61 - 8\sqrt{58}}{9}$ | $0.0082016837$ | $2$ | $9k^2 - (18q + 122)k + (9q^2 + 122q + 1)$ (Inverted $K_{1,4}$, $n = 36, 41, 46$) |
| $(5, 7)$ | $(1, 2)$ | `1:1 2:2 3:4` | $1.024350640340$ | $0.0243506403$ | $8$ | $625k^8 - 13800k^7 + 61100k^6 - \dots + 2401$ |
| $(5, 12)$ | $(2, 2)$ | `1:6 2:2 3:4` | $2.041696179020$ | $0.0416961790$ | $8$ | $625k^8 - 21800k^7 + 222520k^6 - \dots + 102400$ |
| $(5, 5q + 2)$ | $(q, 2)$, $q = 3 \dots 9$ | `1:(5q-6) 2:8` | $q + 22 + 16\sqrt{2} - 4\sqrt{62 + 44\sqrt{2}}$ | $0.0448380247$ | $4$ | $\Delta^4 - 88\Delta^3 - 104\Delta^2 - 352\Delta + 16 = 0$ (Path $P_5$, $n = 17 \dots 47$) |
| $(5, 8)$ | $(1, 3)$ | `1:2 2:2 3:4` | $298 - 72\sqrt{17}$ | $0.1363949555$ | $2$ | $k^2 - 596k + 676$ (`Odd2m2(5)`) |
| $(5, 13)$ | $(2, 3)$ | `1:6 2:5 3:2` | $2.142414002608$ | $0.1424140026$ | $16$ | Frustrated Stage 2; exact $P_\Delta$ ($h = 12\text{d}$, $\mathrm{lc} = 1$, $c_0 = 1700545409$, $\deg P_M = \deg P_\lambda$) |
| $(5, 5q + 3)$ | $(q, 3)$, $q = 3 \dots 9$ | `1:(5q-5) 2:8` | $q + 0.1443658515$ | $0.1443658515$ | $4$ | $\Delta^4 - 44\Delta^3 - 1386\Delta^2 - 12108\Delta + 1777 = 0$ (Path $P_5$, $n = 18 \dots 48$) |
| $(5, 5q + 4)$ | $(q, 4)$, $q = 1 \dots 9$ | `1:(5q-4) 2:8` | $q + \frac{28 - 8\sqrt{10}}{9}$ | $0.3001976354$ | $2$ | $9k^2 - (18q + 56)k + (9q^2 + 56q + 16)$ (Hub-Star $K_{1,4}$, $n = 9 \dots 49$) |

---

### Families $m = 6$ ($n = 7 \dots 50$; $r = 0$ Proven Global, $r \neq 0$ `EXACT_LOCAL_CERTIFIED`)

| $(6, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ / $P_\Delta(\Delta)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(6, 6q)$ | $(q, 0)$, $q = 2 \dots 8$ | `1:6q` | $q$ | $0$ | $1$ | $k - q$ (**proven global**) |
| $(6, 7)$ | $(1, 1)$ | `1:1 2:1 3:1 4:1 5:1 6:2` | $1.000020777783$ | $0.0000207778$ | $248$ | `Codim1Staircase(6)`; exact $P_\Delta$ ($h = 119\text{d}$, $\mathrm{lc} = 2^{184}$, $c_0 = 1$, $\deg P_M = 496$) |
| $(6, 13)$ | $(2, 1)$ | `1:6 2:4 3:1 6:2` | $2.000794099439$ | $0.0007940994$ | $448$ | `BinaryDeficitTree(6, q=2)`; exact $P_\Delta$ ($h = 216\text{d}$, $\mathrm{lc} = 3.402\times 10^{102}$, $c_0 = 5.097\times 10^{95}$, $\deg P_M = 896$) |
| $(6, 19)$ | $(3, 1)$ | `1:13 2:2 4:4` | $3.002116472675$ | $0.0021164727$ | $6$ | Frustrated Stage 3; $1024\Delta^6 + 3328\Delta^5 + 3856\Delta^4 + 1504\Delta^3 - 232\Delta^2 - 472\Delta + 1 = 0$ ($\deg P_M = \deg P_\lambda$) |
| $(6, 25)$ | $(4, 1)$ | `1:19 2:2 3:1 4:1 6:2` | $4.002834319143$ | $0.0028343191$ | $256$ | `Leaf2Staircase(6, q=4)`; exact $P_\Delta$ ($h = 120\text{d}$, $\mathrm{lc} = 2^{64}$, $c_0 = 1.168\times 10^{69}$, $\deg P_M = 512$) |
| $(6, 31)$ | $(5, 1)$ | `1:25 2:1 3:1 4:1 5:1 6:2` | $5.003814270816$ | $0.0038142708$ | $496$ | Balanced `(5)`; exact $P_\Delta$ ($h = 358\text{d}$, $\mathrm{lc} = 2^{368}$, $c_0 = 1.474\times 10^{296}$, $\deg P_M = 992$) |
| $(6, 37)$ | $(6, 1)$ | `1:30 2:2 3:3 4:2` | $6.004347044332$ | $0.0043470443$ | $28$ | Balanced `(3, 2)`; exact $P_\Delta$ ($h = 26\text{d}$, $\mathrm{lc} = 68719476736$, $c_0 = 4.304\times 10^{15}$, $\deg P_M = 56$) |
| $(6, 43)$ | $(7, 1)$ | `1:35 2:4 3:4` | $7.004686509038$ | $0.0046865090$ | $6$ | Balanced `(2, 2, 1)`; $1024\Delta^6 - 8448\Delta^5 + 7952\Delta^4 + 39520\Delta^3 + 8024\Delta^2 - 133400\Delta + 625 = 0$ ($\deg P_M = 12$) |
| $(6, 49)$ | $(8, 1)$ | `1:40 2:7 3:2` | $8.004939283270$ | $0.0049392833$ | $8$ | Balanced `(2, 1, 1, 1)`; exact $P_\Delta$ ($h = 8\text{d}$, $\mathrm{lc} = 10000$, $c_0 = 16$, $\deg P_M = 16$) |
| *(Pred. $q \ge 9$)* | $(q, 1)$ | `1:(6q-9) 2:10` | $q + \frac{24 - 5\sqrt{23}}{4}$ | $0.0052126700$ | $2$ | $16k^2 - (32q + 192)k + (16q^2 + 192q + 1)$ (analytic $K_{1,5}$ witness) |
| $(6, 8)$ | $(1, 2)$ | `1:2 2:2 3:4` | $1.014924789378$ | $0.0149247894$ | $4$ | $4k^4 - 28k^3 - 7k^2 + 16k + 16$ (exact $(3, 4)^{\oplus 2}$) |
| $(6, 14)$ | $(2, 2)$ | `1:8 2:2 3:4` | $2.030276368396$ | $0.0302763684$ | $8$ | $k^8 - 24k^7 + 212k^6 - \dots + 625$ (exact $(3, 7)^{\oplus 2}$) |
| $(6, 6q + 2)$ | $(q, 2)$, $q = 3 \dots 8$ | `1:(6q-6) 2:8` | $q + 15 - 4\sqrt{14}$ | $0.0333704529$ | $2$ | $k^2 - 2(q + 15)k + (q^2 + 30q + 1)$ (exact $(3, 3q + 1)^{\oplus 2}$, $n = 20 \dots 50$) |
| $(6, 6q + 3)$ | $(q, 3)$, $q = 1 \dots 7$ | `1:(6q-3) 2:6` | $q + \frac{1}{8}$ | $0.1250000000$ | $1$ | $8k - (8q + 1)$ (exact $(2, 2q + 1)^{\oplus 3}$, $n = 9 \dots 45$) |
| $(6, 6q + 4)$ | $(q, 4)$, $q = 1 \dots 7$ | `1:(6q-4) 2:8` | $q + 10 - 4\sqrt{6}$ | $0.2020410289$ | $2$ | $k^2 - 2(q + 10)k + (q^2 + 20q + 4)$ (exact $(3, 3q + 2)^{\oplus 2}$, $n = 10 \dots 46$) |
| $(6, 6q + 5)$ | $(q, 5)$, $q = 1 \dots 7$ | `1:(6q-5) 2:10` | $q + \frac{5(2 - \sqrt{3})}{4}$ | $0.3349364905$ | $2$ | $16k^2 - (32q + 80)k + (16q^2 + 80q + 25)$ (Hub-Star $K_{1,5}$, $n = 11 \dots 47$) |

---

### Families $m = 7$ ($n = 8 \dots 50$; $r = 0$ Proven Global, $r \neq 0$ `EXACT_LOCAL_CERTIFIED`)

| $(7, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ / $P_\Delta(\Delta)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(7, 7q)$ | $(q, 0)$, $q = 2 \dots 7$ | `1:7q` | $q$ | $0$ | $1$ | $k - q$ (**proven global**) |
| $(7, 8)$ | $(1, 1)$ | `1:1 2:1 3:1 4:1 5:1 6:1 7:2` | $1.000002308713$ | $0.0000023087$ | $1024$ | `Codim1Staircase(7)`; exact $P_\Delta$ ($h = 483\text{d}$, $\mathrm{lc} = 2^{672}$, $c_0 = 1$, $\deg P_M = 2048$) |
| $(7, 15)$ | $(2, 1)$ | `1:6 2:6 4:1 7:2` | $2.000308315717$ | $0.0003083157$ | $200$ | `BinaryDeficitTree(7, q=2)`; exact $P_\Delta$ ($h = 101\text{d}$, $\mathrm{lc} = 4.743\times 10^{36}$, $c_0 = 1.864\times 10^{59}$, $\deg P_M = \deg P_\lambda$) |
| $(7, 22)$ | $(3, 1)$ | `1:15 2:3 3:1 5:1 7:2` | $3.001070498836$ | $0.0010704988$ | $128$ | Frustrated Stage 3; exact $P_\Delta$ ($h = 64\text{d}$, $\mathrm{lc} = 2^{64}$, $c_0 = 1.214\times 10^{20}$, $\deg P_M = 256$) |
| $(7, 29)$ | $(4, 1)$ | `1:22 2:3 5:4` | $4.001550994266$ | $0.0015509943$ | $24$ | Frustrated Stage 4; exact $P_\Delta$ ($h = 12\text{d}$, $\mathrm{lc} = 256$, $c_0 = 256$, $\deg P_M = \deg P_\lambda$) |
| $(7, 36)$ | $(5, 1)$ | `1:29 2:2 3:1 4:1 5:1 7:2` | $5.001975560004$ | $0.0019755600$ | $1088$ | `Leaf2Staircase(7, q=5)`; exact $P_\Delta$ ($h = 735\text{d}$, $\mathrm{lc} = 2^{704}$, $c_0 = 2.174\times 10^{592}$, $\deg P_M = 2176$) |
| $(7, 43)$ | $(6, 1)$ | `1:36 2:1 3:1 4:1 5:1 6:1 7:2` | $6.002533791080$ | $0.0025337911$ | $2048$ | Balanced `(6)`, monic in $\Delta$; exact $P_\Delta$ ($h = 1185\text{d}$, $\mathrm{lc} = 1$, $c_0 = 3.801\times 10^{984}$, $\deg P_M = \deg P_\lambda$) |
| $(7, 50)$ | $(7, 1)$ | `1:42 2:2 3:2 4:4` | $7.002892789478$ | $0.0028927895$ | $32$ | Balanced `(3, 3)`; exact $P_\Delta$ ($h = 28\text{d}$, $\mathrm{lc} = 6975757441$, $c_0 = 1.298\times 10^{19}$, $\deg P_M = \deg P_\lambda$) |
| *(Pred. $q \ge 11$)* | $(q, 1)$ | `1:(7q-11) 2:12` | $q + \frac{139 - 12\sqrt{134}}{25}$ | $0.0035982908$ | $2$ | $25\Delta^2 - 278\Delta + 1 = 0$ (analytic $K_{1,6}$ witness) |
| $(7, 9)$ | $(1, 2)$ | `1:1 2:2 3:2 4:4` | $1.002752887804$ | $0.0027528878$ | $32$ | `MultiBranchStaircase`; exact $P_\Delta$ ($h = 23\text{d}$, $\mathrm{lc} = 6975757441$, $c_0 = 4294967296$, $\deg P_M = 64$) |
| $(7, 16)$ | $(2, 2)$ | `1:8 2:4 4:4` | $2.010649854576$ | $0.0106498546$ | $24$ | Frustrated Stage 2; exact $P_\Delta$ ($h = 12\text{d}$, $\mathrm{lc} = 1$, $c_0 = 65536$, $\deg P_M = 48$) |
| $(7, 23)$ | $(3, 2)$ | `1:15 3:8` | $3.015429482220$ | $0.0154294822$ | $2$ | $49k^2 - 554k + 1225 = 0$ (pure $3$-nz quadratic, $\deg P_M = 2$) |
| $(7, 30)$ | $(4, 2)$ | `1:20 2:6 3:4` | $4.016935842462$ | $0.0169358425$ | $8$ | Frustrated Stage 4; exact $P_\Delta$ ($h = 8\text{d}$, $\mathrm{lc} = 1$, $c_0 = 4096$, $\deg P_M = 16$) |
| $(7, 7q + 2)$ | $(q, 2)$, $q = 5, 6$ | `1:(7q-10) 2:12` | $q + 0.017989837225$ | $0.0179898372$ | $4$ | $81\Delta^4 - 2376\Delta^3 + 9304\Delta^2 - 1056\Delta + 16 = 0$ (Double-Hub, $n = 37, 44$) |
| $(7, 10)$ | $(1, 3)$ | `1:1 2:3 3:6` | $1.031199911789$ | $0.0311999118$ | $8$ | $S_3$ Spider Stage 1; exact $P_\Delta$ ($h = 6\text{d}$, $\mathrm{lc} = 4096$, $c_0 = 6561$, $\deg P_M = \deg P_\lambda$) |
| $(7, 17)$ | $(2, 3)$ | `1:8 2:3 3:6` | $2.048971348033$ | $0.0489713480$ | $8$ | $S_3$ Spider Stage 2; exact $P_\Delta$ ($h = 6\text{d}$, $\mathrm{lc} = 256$, $c_0 = 6561$, $\deg P_M = 16$) |
| $(7, 7q + 3)$ | $(q, 3)$, $q = 3 \dots 6$ | `1:(7q-9) 2:12` | $q + 0.051997140363$ | $0.0519971404$ | $4$ | $\Delta^4 - 180\Delta^3 + 1206\Delta^2 - 1620\Delta + 81 = 0$ (Spider $S(2,2,2)$, $n = 24 \dots 45$) |
| $(7, 11)$ | $(1, 4)$ | `1:2 2:4 3:3 4:2` | $1.126883347827$ | $0.1268833478$ | $28$ | Frustrated Stage 1; exact $P_\Delta$ ($h = 19\text{d}$, $\mathrm{lc} = 83521$, $c_0 = 419833053184$, $\deg P_M = \deg P_\lambda$) |
| $(7, 18)$ | $(2, 4)$ | `1:9 2:5 3:2 4:2` | $2.129630777086$ | $0.1296307771$ | $48$ | Frustrated Stage 2; exact $P_\Delta$ ($h = 32\text{d}$, $\mathrm{lc} = 1$, $c_0 = 4.219\times 10^{18}$, $\deg P_M = 96$) |
| $(7, 25)$ | $(3, 4)$ | `1:15 2:7 3:1 4:2` | $3.131923013304$ | $0.1319230133$ | $64$ | Frustrated Stage 3; exact $P_\Delta$ ($h = 50\text{d}$, $\mathrm{lc} = 1$, $c_0 = 2.469\times 10^{43}$, $\deg P_M = 128$) |
| $(7, 32)$ | $(4, 4)$ | `1:21 2:9 3:2` | $4.132790591505$ | $0.1327905915$ | $16$ | Penultimate $4$-to-$3$; exact $P_\Delta$ ($h = 15\text{d}$, $\mathrm{lc} = 1$, $c_0 = 2014433050624$, $\deg P_M = 32$) |
| $(7, 7q + 4)$ | $(q, 4)$, $q = 5, 6$ | `1:(7q-8) 2:12` | $q + 0.133459237376$ | $0.1334592374$ | $4$ | $\Delta^4 - 112\Delta^3 - 3360\Delta^2 - 64768\Delta + 8704 = 0$ (Inv. Spider, $n = 39, 46$) |
| $(7, 12)$ | $(1, 5)$ | `1:2 2:6 3:4` | $\frac{98}{81} = 1.209876543210$ | $\frac{17}{81}$ | $1$ | $81k - 98 = 0$ (exact rational `Odd2m2(7)`, $\deg P_M = 2$) |
| $(7, 19)$ | $(2, 5)$ | `1:8 2:9 3:2` | $2.214205381598$ | $0.2142053816$ | $16$ | Penultimate $4$-to-$3$; exact $P_\Delta$ ($h = 9\text{d}$, $\mathrm{lc} = 1$, $c_0 = 2308577$, $\deg P_M = \deg P_\lambda$) |
| $(7, 7q + 5)$ | $(q, 5)$, $q = 3 \dots 6$ | `1:(7q-7) 2:12` | $q + 0.215636263214$ | $0.2156362632$ | $4$ | $81\Delta^4 - 540\Delta^3 - 3962\Delta^2 - 43868\Delta + 9649 = 0$ (Inv. Double-Hub, $n = 26 \dots 47$) |
| $(7, 7q + 6)$ | $(q, 6)$, $q = 1 \dots 6$ | `1:(7q-6) 2:12` | $q + \frac{6(9 - 2\sqrt{14})}{25}$ | $0.3640044543$ | $2$ | $25\Delta^2 - 108\Delta + 36 = 0$ (Hub-Star $K_{1,6}$, $n = 13 \dots 48$) |

---

## 5. Forward Program Beyond $m = 7$

Both the complete $1 \le m \le 7,\; m < n \le 50$ exact algebraic closure (`322 / 322`, `59` unique $P_\Delta$) and the complete $1 \le m \le 25,\; m < n \le 50$ unreduced $100$-dps local certification campaign (`925 / 925`, `0` violations, `197–0` vs. historical) are finished and archival-ready. The active forward priorities are:

1. **Exact minimal polynomial extraction for $m \ge 8$:** Extending the `msolve` + FLINT Wiedemann/CRT pipeline into $m = 8$ (starting with rational/quadratic/quartic crystals and low-degree frustrated vertices).
2. **Analytic & algebraic proof targets:** Proving the exact odd-$m$ staircase degree laws ($2^{2m-4}$ and $2^{2m-3}$), the $9^{-m}$ $(m, m+1)$ staircase asymptotic constant $C \approx 11.0425$, the `BinaryDeficitTree` asymptotic decay, and Rational Scale-Invariance.
3. **Manuscript drafting (Papers 1 and 2 with Greg Huber):** Incorporating the global $m \le 3$ closure, the complete `322 / 322` $m \le 7$ exact algebraic atlas, and the `925`-pair $m \le 25$ archival catalog (`Docs/rupert_m1_to_m25_n50_tables.pdf`).
