# Generalized Prince Rupert Tree of Knowledge ($m = 1 \dots 7$, $m < n \le 50$): Unified Laws, Audit Ledger & Complete Family Atlas

Across all **322 cases** spanning $1 \le m \le 7, m < n \le 50$ ($49$ at $m = 1$, $48$ at $m = 2$, $47$ at $m = 3$, $46$ at $m = 4$, $45$ at $m = 5$, $44$ at $m = 6$, and $43$ at $m = 7$), **100% of discovered optima are strictly all-active ($\vert\mathcal{J}\vert = 0$) and certified as Regime A first-order sharp vertices (`REGIME_A_SHARP_VERTEX`)** at $100$-digit arbitrary precision with zero symmetry assumptions (`symmetry_reduced = false`).

Running `audit_table.py` across the complete dataset yields **0 invariant violations** across all five mathematical invariants (`[I1]`–`[I5]`) in `Local/` (322 entries), `Global/` (109 entries), and `Merged` (505 entries)—eliminating all **17** historical violations in `ResultsCombinedOrig.txt` (`6` forward-peeling dips and `11` analytic-witness shortfalls) and finishing **29–0 unbeaten** against `ResultsCombinedOrig.txt` across the 320 overlapping $(m, n)$ pairs (**19** genuinely new higher basins + **10** double-precision $\ell_1$-kink stall improvements, **0** losses).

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

with excess $\Delta(m, q, r) := \lambda(m, mq + r) - q$, inactive-row set $\mathcal{J} := \{i : \Vert u_i \Vert_1 < M\}$, and primitive $\mathbb{Q}$-irreducible minimal polynomial $P_\lambda(k) \in \mathbb{Z}[k]$ (positive leading coefficient).

We strictly preserve three non-overlapping epistemic tiers throughout this atlas:

1. **`EXACT_GLOBAL_PROVEN` (Global Optimality Proofs):** Unconditionally proven for every $n \ge m$ at $m \in \{1, 2, 3\}$ (via the Trace Identity, Universal Theorem B, pure-row peeling, Milestones 1–4, and the audited $126$-core closure certificate $\mathcal{E}_{126}$) and for every divisible pair $m \mid n$ ($r = 0$, all $m \ge 1$).
2. **`EXACT_LOCAL_CERTIFIED` (Exact Algebraic Local Certificates):** Exact zero-symmetry-assumption `msolve` minimal polynomials verified at $100$-dps for primal feasibility, Theorem 1 KKT, and Theorem 3(1) Regime A sharpness ($\mathcal{C}(U^*) = \{0\}$). These prove strict local optimality and exact algebraic lower bounds $\lambda^*(m, n) \ge \lambda$, not global optimality.
3. **`NUMERICAL_ONLY` (100-dps Sharp Vertices + Analytic Witnesses):** Cases where `certify.py` verified an unreduced $100$-dps Regime A sharp vertex ($\mathcal{C}(U^*) = \{0\}$, Stiefel residual $\lesssim 10^{-116}$) but unreduced `msolve` elimination was skipped or exceeded timeout. Where an explicit closed-form analytic construction matches the certified vertex to all 50 decimal digits and identical support structure (such as $K_{1,5}$, $K_{1,6}$, `(7, 12)`, `(7, 23)`, and the four $m = 7$ quartic trees), the exact polynomial is explicitly identified as an analytic witness rather than an unreduced `msolve` elimination output. Four narrow-basin $m = 7$ cases (`(7, 37)`, `(7, 43)`, `(7, 44)`, `(7, 50)`) were constructed from exact analytic seeds and certified through the full unreduced `build_ideal.py` $\to$ `certify.py --dps 100` pipeline (`hit_count = 0`, `seeded_analytic = true`).

---

## 2. The Eight Structural Laws ("Tree of Knowledge")

### Law 1: Composite Direct-Sum Decoupling & The Rational Scale-Invariance Conjecture

Across all 322 audited cases ($m \le 7, n \le 50$), whenever $d = \gcd(m, n) = \gcd(m, r) > 1$, the discovered optimum decouples identically into $d$ independent copies of the reduced coprime problem $(m_0, n_0) = (m/d, n/d)$—with **0** exceptions across both frustrated and crystallized regimes:

* **$m = 4, r = 2$ ($d = 2$):** $(4, 4q + 2) = (2, 2q + 1)^{\oplus 2}$ ($\Delta = \frac{1}{8}$) for all $q = 1 \dots 12$.
* **$m = 6, r = 2$ ($d = 2$):** $(6, 6q + 2) = (3, 3q + 1)^{\oplus 2}$ across both frustrated stages ($(6, 8) = (3, 4)^{\oplus 2}$, $(6, 14) = (3, 7)^{\oplus 2}$) and all crystallized multiples $q = 3 \dots 8$ ($\Delta = 15 - 4\sqrt{14}$).
* **$m = 6, r = 3$ ($d = 3$):** $(6, 6q + 3) = (2, 2q + 1)^{\oplus 3}$ ($\Delta = \frac{1}{8}$) for all $q = 1 \dots 7$.
* **$m = 6, r = 4$ ($d = 2$):** $(6, 6q + 4) = (3, 3q + 2)^{\oplus 2}$ ($\Delta = 10 - 4\sqrt{6}$) for all $q = 1 \dots 7$.
* **$r = 0$ ($d = m$, proven globally):** $(m, mq) = (1, q)^{\oplus m}$ ($\Delta = 0$).

> **Rational Scale-Invariance Conjecture.** For every integer $d \ge 1$ and $1 \le m_0 \le n_0$, $\lambda^*(d m_0, d n_0) = \lambda^*(m_0, n_0)$, i.e., $\lambda^*(m, n)$ depends exclusively on the reduced rational ratio $n / m \in \mathbb{Q}_{\ge 1}$.

---

### Law 2: Frustrated-to-Crystallized Phase Transitions & Low-Degree Plateaus

Along every coprime residue class $(m, r)$ ($\gcd(m, r) = 1$), any all-$2$-nonzero bridge tree with column pure-row deficits $d_k = q - p_k \ge 0$ unlocks at $q_{\mathrm{crit}} = d_{\max} = \max_k d_k$:

* For $q < q_{\mathrm{crit}}$ (**Frustrated Regime**), higher-support rows ($3$- through $m$-nonzero) couple into sharp vertices whose algebraic degree often **rises to a peak** ($\deg P_\lambda = 8$ at $(3, 7)$, $28$ at $(4, 13)$ and $(5, 11)$, $16$ at $(5, 13)$) before dropping.
* For $q \ge q_{\mathrm{crit}}$ (**Crystallized Regime**), an all-$2$-nonzero bridge tree unlocks and propagates permanently via Lemma 1 pure-row peeling ($\lambda(m, mq + r) = q + \Delta^*(m, r)$), locking onto a strictly shift-invariant minimal polynomial $P_\lambda(k; q) = P_\Delta(k - q)$.
* **Decisive prime-$m = 7$ finding:** Every single crystallized family across $m = 1 \dots 7$ stabilizes at **$\deg P_\Delta \in \{1, 2, 4\}$** (at $m = 7$, symmetric diameter-$\le 4$ trees—Double-Hub and Spider $S(2, 2, 2)$—strictly beat $3$-edge-class paths such as $P_7$, keeping $\deg P_\Delta \le 4$!).

---

### Law 3: Universal All-$m$ Hub-Star Families ($r = m - 1$ and $r = 1$)

For **every** $m \ge 2$, the two extreme coprime residues admit exact all-active $2(m - 1)$-bridge $K_{1, m - 1}$ Hub-Star witnesses:

1. **Immediate Hub-Star ($r = m - 1$, $n = mq + m - 1$, all $q \ge 1$):** Pure counts $(q, q - 1, \dots, q - 1)$ achieve
   $$
   \Delta_+(2) = \frac{1}{8},
   \qquad
   \Delta_+(m) = \frac{(m - 1)\big(m + 2 - 2\sqrt{2m}\big)}{(m - 2)^2} \quad (m \ge 3),
   $$
   solving $(m - 2)^2 \Delta^2 - 2(m - 1)(m + 2)\Delta + (m - 1)^2 = 0$. Confirmed across **100%** of $m = 2 \dots 7, n \le 50$; collapses to exact rational $\lambda$ whenever $2m = s^2$ ($m = 2, 8, 18, 32, \dots$).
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
* **Quadratic ($\deg 2$) whenever $k = s^2$ is a square ($m = 3, 9, 19, 33, \dots$):** $\Delta^2 - 2s^2(4s^2 + 8s + 3)\Delta + s^4 = 0$ (gives $m = 3, r = 1$ at $k = 1$, and predicts a new quadratic record $\Delta = 140 - 24\sqrt{34} \approx 0.05715452$ at `(9, 31)` and `(9, 40)`).
* **Quartic ($\deg 4$) for non-square $k$ ($m = 5, 7, 11, 13, \dots$):** $\big(\Delta^2 - 2k(4k + 3)\Delta + k^2\big)^2 - 256 k^3 \Delta^2 = 0$ (exact match at $m = 5, r = 2$ and $m = 7, r = 3$!).

---

### Law 5: Prime-$m = 7$ Symmetric Dual Bridge Trees ($r \in \{2, 3, 4, 5\}$)

All four intermediate coprime residues of $m = 7$ crystallize onto two dual pairs of symmetric $12$-bridge ($2m - 2 = 12$) diameter-$\le 4$ quartic trees, all verified to 50 decimal digits as unreduced Regime A sharp vertices:

| Residue | Crystal Topology ($12$ bridges) | Pure Deficits $d_k$ | Onset $q_{\mathrm{crit}}$ ($n_{\mathrm{crit}}$) | Exact Shift Quartic $P_\Delta(\Delta) = 0$ | Exact $\Delta = \lambda - q$ |
| :---: | :--- | :---: | :---: | :--- | :---: |
| $r = 2$ | **Double-Hub** | $(0,0,0,0,0,5,5)$ | $5$ (`(7, 37)`) | $81\Delta^4 - 2376\Delta^3 + 9304\Delta^2 - 1056\Delta + 16$ | $0.017989837225$ |
| $r = 3$ | **Spider $S(2, 2, 2)$** | $(0,0,0,0,3,3,3)$ | $3$ (`(7, 24)`) | $\Delta^4 - 180\Delta^3 + 1206\Delta^2 - 1620\Delta + 81$ | $0.051997140363$ |
| $r = 4$ | **Inverted Spider $S(2, 2, 2)$** | $(0,0,0,1,1,1,5)$ | $5$ (`(7, 39)`) | $\Delta^4 - 112\Delta^3 - 3360\Delta^2 - 64768\Delta + 8704$ | $0.133459237376$ |
| $r = 5$ | **Inverted Double-Hub** | $(0,0,1,1,1,1,3)$ | $3$ (`(7, 26)`) | $81\Delta^4 - 540\Delta^3 - 3962\Delta^2 - 43868\Delta + 9649$ | $0.215636263214$ |

*(Note: Both `r = 2` and `r = 3` admit closed-form nested/biquadratic radicals: $\Delta(7, 2) = \frac{66 + 32\sqrt{2} - \sqrt{6368 + 4224\sqrt{2}}}{9}$ and $\Delta(7, 3) = 45 + 24\sqrt{3} - 30\sqrt{2} - 18\sqrt{6}$.)*

---

### Law 6: Universal Odd-$(m, 2m - 2)$ Quadratic Family & Exact Rational Optima ($m = s^2 + s + 1$)

Comparing `(5, 8)` (`1:2 2:2 3:4`, $\lambda = 298 - 72\sqrt{17}$) and `(7, 12)` (`1:2 2:6 3:4`, **exact rational $\lambda = 98/81$** verified to 50 digits, `err = 2.35e-50`) yields a closed-form family for **every odd $m \ge 5$ at $q = 1, r = m - 2$ ($n = 2m - 2$)** with `row_nnz = 1:2 2:(2m-8) 3:4`:

$$
a(m) = \frac{2}{\sqrt{4m - 3} + 4},
\qquad
\lambda(m, 2m - 2) = 2\left(\frac{\sqrt{4m - 3} + 2}{\sqrt{4m - 3} + 4}\right)^2,
$$

satisfying $(4m - 19)^2 \lambda^2 - 4(16m^2 - 72m + 109)\lambda + 4(4m - 7)^2 = 0$. Whenever $m = s^2 + s + 1$ ($s \ge 2$, so $4m - 3 = (2s + 1)^2$), the radical vanishes completely, producing an infinite family of **exact rational sharp vertices**:
* $s = 2$: $(7, 12) \to \lambda = \frac{98}{81}$ ($f = \frac{7\sqrt{2}}{9}$ — certified to 50 digits);
* $s = 3$: $(13, 24) \to \lambda = \frac{162}{121}$ ($f = \frac{9\sqrt{2}}{11}$ — confirmed in `ResultsCombinedOrig.txt`);
* $s = 4$: $(21, 40) \to \lambda = \frac{242}{169}$; $s = 5$: $(31, 60) \to \lambda = \frac{338}{225}$.

---

### Law 7: The Universal Balanced Staircase-Partition Law for $r = 1$ ($m - 1 \le q \le 2m - 3$)

On the upper frustrated ladder of $r = 1$ ($n = mq + 1$, $m - 1 \le q \le 2m - 3$), pure-row counts are $(q, \dots, q, 0)$, leaving $q + 1$ mixed rows organized into $k = q - m + 2 \in \{1, \dots, m - 1\}$ disjoint spoke-staircase blocks of sizes $s_1 + \dots + s_k = m - 1$ (each size-$s$ block using $s + 1$ mixed rows). To leading order in $\varepsilon = \sqrt{\Delta}$, a size-$s$ block incurs hub $\ell_1$-cost $M(s)\,\varepsilon$, where

$$
M(s) := \sqrt{2} + \sum_{r = 2}^{s} 2\sqrt{\frac{r}{r + 1}},
\qquad
\Delta \approx \frac{1}{4\left(\sum_{i = 1}^{k} M(s_i)\right)^2}.
$$

Because $M(r) - M(r - 1) = 2\sqrt{\frac{r}{r + 1}}$ is **strictly increasing**, $M(s)$ is **strictly convex**, proving that $\Delta$ is uniquely maximized by the **balanced equipartition** of $m - 1$ into $k = q - m + 2$ parts! This single theorem matches **15 / 15** cases across $m = 3 \dots 7$:

| $(m, n)$ | $q$ | $k = q - m + 2$ | Balanced Partition | Certified `row_nnz` | Certified $\Delta = \lambda - q$ | Notes |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `(3, 7)` | $2$ | $1$ | `(2)` | `1:4 2:1 3:2` | `0.0302763684` | `Global` ($\deg 8$) |
| `(3, 10)` | $3$ | $2$ | `(1, 1)` | `1:6 2:4` | `0.0333704529` | `Global` ($\deg 2$, $K_{1,2}$) |
| `(4, 13)` | $3$ | $1$ | `(3)` | `1:9 2:1 3:1 4:2` | `0.0121398138` | `Local` ($\deg 28$) |
| `(4, 17)` | $4$ | $2$ | `(2, 1)` | `1:12 2:3 3:2` | `0.0136041075` | `Local` ($\deg 6$) |
| `(4, 21)` | $5$ | $3$ | `(1, 1, 1)` | `1:15 2:6` | `0.0147186258` | `Local` ($\deg 2$, $K_{1,3}$) |
| `(5, 21)` | $4$ | $1$ | `(4)` | `1:16 2:1 3:1 4:1 5:2` | `0.0063155732` | `Local` (`SHARP_VTX`) |
| `(5, 26)` | $5$ | $2$ | `(2, 2)` | `1:20 2:2 3:4` | `0.0072246480` | `Local` ($\deg 8$) |
| `(5, 31)` | $6$ | $3$ | `(2, 1, 1)` | `1:24 2:5 3:2` | `0.0076933083` | `Local` ($\deg 8$) |
| `(5, 36)` | $7$ | $4$ | `(1, 1, 1, 1)` | `1:28 2:8` | `0.0082016837` | `Local` ($\deg 2$, $K_{1,4}$) |
| `(6, 31)` | $5$ | $1$ | `(5)` | `1:25 2:1 3:1 4:1 5:1 6:2` | `0.0038142708` | `Local` (`SHARP_VTX`) |
| `(6, 37)` | $6$ | $2$ | `(3, 2)` | `1:30 2:2 3:3 4:2` | `0.0043470443` | **New basin record** ($+4.04 \times 10^{-5}$) |
| `(6, 43)` | $7$ | $3$ | `(2, 2, 1)` | `1:35 2:4 3:4` | `0.0046865090` | `Local` (`SHARP_VTX`) |
| `(6, 49)` | $8$ | $4$ | `(2, 1, 1, 1)` | `1:40 2:7 3:2` | `0.0049392833` | **New basin record** ($+3.64 \times 10^{-4}$) |
| `(7, 43)` | $6$ | $1$ | `(6)` | `1:36 2:1 3:1 4:1 5:1 6:1 7:2` | `0.0025337911` | **Seeded new record** ($+1.96 \times 10^{-5}$) |
| `(7, 50)` | $7$ | $2$ | `(3, 3)` | `1:42 2:2 3:2 4:4` | `0.002892789` | **Seeded new record** ($+3.27 \times 10^{-5}$ vs. `(4,2)`) |

---

### Law 8: The $(m, m + 1)$ Lower-Triangular Staircase Law ($9^{-m}$ Decay)

At $q = 1, r = 1$ ($n = m + 1$), every dimension $m = 2 \dots 7$ selects the exact lower-triangular staircase (`1:1 2:1 ... (m-1):1 m:2`), with $\Delta(m, m + 1)$ decaying asymptotically by a factor of $9$ per dimension:

| $(m, m + 1)$ | `row_nnz` | $\Delta(m, m + 1) = \lambda - 1$ | Ratio $\Delta(m - 1) / \Delta(m)$ | Rescaled $9^m \Delta(m, m + 1)$ | $\deg P_\lambda$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $(2, 3)$ | `1:1 2:2` | $0.125000000000$ | — | $10.12500$ | $1$ |
| $(3, 4)$ | `1:1 2:1 3:2` | $0.014924789378$ | $8.3753$ | $10.88017$ | $4$ |
| $(4, 5)$ | `1:1 2:1 3:1 4:2` | $0.001679598390$ | $8.8859$ | $11.01985$ | $14$ |
| $(5, 6)$ | `1:1 2:1 3:1 4:1 5:2` | $0.000186955890$ | $8.9839$ | $11.03956$ | — |
| $(6, 7)$ | `1:1 2:1 3:1 4:1 5:1 6:2` | $0.000020777783$ | $8.9979$ | $11.04217$ | — |
| $(7, 8)$ | `1:1 2:1 3:1 4:1 5:1 6:1 7:2` | $0.000002308713$ | $8.9997$ | $11.04250$ | — |

---

## 3. Partial-Crystallization Decoy Ladders & The 29–0 Audit Ledger

A central computational lesson of the $m = 5 \dots 7$ campaign is that complex bridge crystals crystallize **one leg or hub at a time** (via the $4$-to-$3$ compression motif `2:9 3:2`), creating chains of strictly sharp local optima whose attraction basins shrink exponentially as each piece locks in:

* **$m = 7, r = 3$ (Spider $S(2, 2, 2)$ legs):** $0 \to 1 \to 2 \to 3$ crystallized legs (`0.04897 -> 0.05006 [73 hits] -> 0.05106 [18 hits] -> 0.051997 [2 hits]`). The $2$-leg decoy trapped historical `(7, 38)`.
* **$m = 7, r = 2$ (Double-Hub deficit-$5$ hubs):** $0 \to 1 \to 2$ crystallized hubs (`0.016936 [14 hits] -> 0.017498 [1 hit] -> 0.017990 [0/3200 blind, certified via DoubleHub seed]`). The $1$-hub decoy trapped both `ResultsCombinedOrig.txt` and blind 3200-restart search at `(7, 37)` and `(7, 44)`.

Combining adaptive Lemma 1 peeling, `[I1]`–`[I5]` invariant auditing (`audit_table.py`), and unreduced analytic-seed certification (`certify_m7_cleanup.py`) produced a clean **29–0** sweep over `ResultsCombinedOrig.txt` (`19` new higher basins: `(6, 19)`, `(6, 37)`, `(6, 49)`, `(7, 11)`, `(7, 15)`, `(7, 22)`, `(7, 25)`, `(7, 26)`, `(7, 29)`, `(7, 32)`, `(7, 33)`, `(7, 36)`, `(7, 37)`, `(7, 38)`, `(7, 39)`, `(7, 40)`, `(7, 43)`, `(7, 44)`, `(7, 46)`; plus `10` kink-stall fixes: `(5, 11)`, `(5, 16)`, `(5, 26)`, `(5, 47)`, `(6, 13)`, `(6, 25)`, `(7, 16)`, `(7, 23)`, `(7, 31)`, `(7, 45)`—plus the new `(7, 50)` record beyond the historical table).

---

## 4. Complete Family Tables ($m = 1 \dots 7$, $m < n \le 50$)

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
| $(4, 5)$ | $(1, 1)$ | `1:1 2:1 3:1 4:2` | $1.001679598390$ | $0.0016795984$ | $14$ | $16384k^{14} - 311296k^{13} + 1953792k^{12} - 5911552k^{11} + 9990656k^{10} - 9787648k^9 + 5277456k^8 - 1401760k^7 + 560248k^6 - 705736k^5 + 375249k^4 - 50488k^3 + 6296k^2 - 21600k + 10000$ |
| $(4, 9)$ | $(2, 1)$ | `1:5 2:2 4:2` | $2.007518613992$ | $0.0075186140$ | $14$ | $65536k^{14} - 2228224k^{13} + 30457856k^{12} - 237305856k^{11} + 1211721216k^{10} - 4355959808k^9 + 11477899200k^8 - 22670497536k^7 + 33899045281k^6 - 38346042290k^5 + 32418579527k^4 - 19931104092k^3 + 8453554143k^2 - 2222764498k + 274598041$ |
| $(4, 13)$ | $(3, 1)$ | `1:9 2:1 3:1 4:2` | $3.012139813752$ | $0.0121398138$ | $28$ | $268435456k^{28} - 20937965568k^{27} + 728399609856k^{26} - \dots - 1855415965164986239128k + 128344235888121365025$ *(exact $11328911505^2$ constant term)* |
| $(4, 17)$ | $(4, 1)$ | `1:12 2:3 3:2` | $4.013604107520$ | $0.0136041075$ | $6$ | $1024k^6 - 36928k^5 + 529121k^4 - 3898328k^3 + 15696472k^2 - 32931936k + 28242192$ |
| $(4, 4q + 1)$ | $(q, 1)$, $q = 5 \dots 12$ | `1:(4q-5) 2:6` | $q + \frac{17 - 12\sqrt{2}}{2}$ | $0.0147186258$ | $2$ | $4k^2 - 4(2q + 17)k + (4q^2 + 68q + 1)$ *(all 8 multiples $n = 21 \dots 49$ certified)* |
| $(4, 4q + 2)$ | $(q, 2)$, $q = 1 \dots 12$ | `1:(4q-2) 2:4` | $q + \frac{1}{8}$ | $0.1250000000$ | $1$ | $8k - (8q + 1)$ *(direct sum $(2, 2q + 1)^{\oplus 2}$, $n = 6 \dots 50$)* |
| $(4, 4q + 3)$ | $(q, 3)$, $q = 1 \dots 11$ | `1:(4q-3) 2:6` | $q + \frac{9 - 6\sqrt{2}}{2}$ | $0.2573593129$ | $2$ | $4k^2 - 4(2q + 9)k + (4q^2 + 36q + 9)$ *(Hub-Star $K_{1,3}$, $n = 7 \dots 47$; $\deg P_M = 2$ at $n = 7, 23$)* |

---

### Families $m = 5$ ($n = 6 \dots 50$; $r = 0$ Proven Global, $r \neq 0$ Local)

| $(5, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ / Status |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(5, 5q)$ | $(q, 0)$, $q = 2 \dots 10$ | `1:5q` | $q$ | $0$ | $1$ | $k - q$ |
| $(5, 6)$ | $(1, 1)$ | `1:1 2:1 3:1 4:1 5:2` | $1.000186955890$ | $0.0001869559$ | — | `NUM_ONLY` (`SHARP_VTX`) |
| $(5, 11)$ | $(2, 1)$ | `1:6 2:2 3:1 5:2` | $2.002789231972$ | $0.0027892320$ | $28$ | $4096k^{28} - 270336k^{27} + 7997440k^{26} - \dots - 457587163136k + 90788921344$ ($\deg P_M = 28$) |
| $(5, 16)$ | $(3, 1)$ | `1:11 2:2 3:1 5:2` | $3.004375528501$ | $0.0043755285$ | — | `NUM_ONLY` (`SHARP_VTX`) |
| $(5, 21)$ | $(4, 1)$ | `1:16 2:1 3:1 4:1 5:2` | $4.006315573235$ | $0.0063155732$ | — | `NUM_ONLY` (`SHARP_VTX`) |
| $(5, 26)$ | $(5, 1)$ | `1:20 2:2 3:4` | $5.007224647975$ | $0.0072246480$ | $8$ | $625k^8 - 26800k^7 + 459120k^6 - 4039232k^5 + 19709024k^4 - 56526080k^3 + 121440000k^2 - 274816000k + 384160000$ |
| $(5, 31)$ | $(6, 1)$ | `1:24 2:5 3:2` | $6.007693308269$ | $0.0076933083$ | $8$ | $16k^8 - 1728k^7 + 74856k^6 - 1712128k^5 + 22850401k^4 - 184078692k^3 + 882005278k^2 - 2315684164k + 2566674097$ |
| $(5, 5q + 1)$ | $(q, 1)$, $q = 7, 8, 9$ | `1:(5q-7) 2:8` | $q + \frac{61 - 8\sqrt{58}}{9}$ | $0.0082016837$ | $2$ | $9k^2 - (18q + 122)k + (9q^2 + 122q + 1)$ *(Inverted $K_{1,4}$ certified at $n = 36, 41, 46$)* |
| $(5, 7)$ | $(1, 2)$ | `1:1 2:2 3:4` | $1.024350640340$ | $0.0243506403$ | $8$ | $625k^8 - 13800k^7 + 61100k^6 - 103480k^5 + 72246k^4 - 16408k^3 - 5172k^2 + 2744k + 2401$ |
| $(5, 12)$ | $(2, 2)$ | `1:6 2:2 3:4` | $2.041696179020$ | $0.0416961790$ | $8$ | $625k^8 - 21800k^7 + 222520k^6 - 1004512k^5 + 2265616k^4 - 2511104k^3 + 1082880k^2 - 28672k + 102400$ |
| $(5, 5q + 2)$ | $(q, 2)$, $q = 3 \dots 9$ | `1:(5q-6) 2:8` | $q + 22 + 16\sqrt{2} - 4\sqrt{62 + 44\sqrt{2}}$ | $0.0448380247$ | $4$ | $(k - q)^4 - 88(k - q)^3 - 104(k - q)^2 - 352(k - q) + 16$ *(Path $P_5$, $n = 17 \dots 47$)* |
| $(5, 8)$ | $(1, 3)$ | `1:2 2:2 3:4` | $298 - 72\sqrt{17}$ | $0.1363949555$ | $2$ | $k^2 - 596k + 676$ *(odd-$(m, 2m - 2)$ family)* |
| $(5, 13)$ | $(2, 3)$ | `1:6 2:5 3:2` | $2.142414002608$ | $0.1424140026$ | $16$ | $k^{16} - 240k^{15} + 19064k^{14} - \dots - 212942390320k + 214081110721$ ($\deg P_M = 16$) |
| $(5, 5q + 3)$ | $(q, 3)$, $q = 3 \dots 9$ | `1:(5q-5) 2:8` | $q + 0.1443658515$ | $0.1443658515$ | $4$ | $(k - q)^4 - 44(k - q)^3 - 1386(k - q)^2 - 12108(k - q) + 1777$ *(Path $P_5$, $n = 18 \dots 48$)* |
| $(5, 5q + 4)$ | $(q, 4)$, $q = 1 \dots 9$ | `1:(5q-4) 2:8` | $q + \frac{28 - 8\sqrt{10}}{9}$ | $0.3001976354$ | $2$ | $9k^2 - (18q + 56)k + (9q^2 + 56q + 16)$ *(Hub-Star $K_{1,4}$, $n = 9 \dots 49$)* |

---

### Families $m = 6$ ($n = 7 \dots 50$; $r = 0$ Proven Global, $r \in \{2, 3, 4\}$ Local Certified Direct Sums, $r \in \{1, 5\}$ 100-dps Sharp Vertices)

| $(6, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ / Status |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $(6, 6q)$ | $(q, 0)$, $q = 2 \dots 8$ | `1:6q` | $q$ | $0$ | $1$ | $k - q$ |
| $(6, 7)$ | $(1, 1)$ | `1:1 2:1 3:1 4:1 5:1 6:2` | $1.000020777783$ | $0.0000207778$ | — | `NUM_ONLY` (`SHARP_VTX`, $6\mathrm{D}$ staircase) |
| $(6, 13)$ | $(2, 1)$ | `1:6 2:4 3:1 6:2` | $2.000794099439$ | $0.0007940994$ | — | `NUM_ONLY` (`SHARP_VTX`) |
| $(6, 19)$ | $(3, 1)$ | `1:13 2:2 4:4` | $3.002116472675$ | $0.0021164727$ | — | `NUM_ONLY` (`SHARP_VTX`, new basin record) |
| $(6, 25)$ | $(4, 1)$ | `1:19 2:2 3:1 4:1 6:2` | $4.002834319143$ | $0.0028343191$ | — | `NUM_ONLY` (`SHARP_VTX`) |
| $(6, 31)$ | $(5, 1)$ | `1:25 2:1 3:1 4:1 5:1 6:2` | $5.003814270816$ | $0.0038142708$ | — | `NUM_ONLY` (`SHARP_VTX`, balanced `(5)`) |
| $(6, 37)$ | $(6, 1)$ | `1:30 2:2 3:3 4:2` | $6.004347044332$ | $0.0043470443$ | — | `NUM_ONLY` (`SHARP_VTX`, balanced `(3, 2)`, new record) |
| $(6, 43)$ | $(7, 1)$ | `1:35 2:4 3:4` | $7.004686509038$ | $0.0046865090$ | — | `NUM_ONLY` (`SHARP_VTX`, balanced `(2, 2, 1)`) |
| $(6, 49)$ | $(8, 1)$ | `1:40 2:7 3:2` | $8.004939283270$ | $0.0049392833$ | — | `NUM_ONLY` (`SHARP_VTX`, balanced `(2, 1, 1, 1)`, new record) |
| *(Pred. $q \ge 9$)* | $(q, 1)$ | `1:(6q-9) 2:10` | $q + \frac{24 - 5\sqrt{23}}{4}$ | $0.0052126700$ | $2$ | $16k^2 - (32q + 192)k + (16q^2 + 192q + 1)$ *(analytic $K_{1,5}$ witness)* |
| $(6, 8)$ | $(1, 2)$ | `1:2 2:2 3:4` | $1.014924789378$ | $0.0149247894$ | $4$ | $4k^4 - 28k^3 - 7k^2 + 16k + 16$ *(exact $(3, 4)^{\oplus 2}$)* |
| $(6, 14)$ | $(2, 2)$ | `1:8 2:2 3:4` | $2.030276368396$ | $0.0302763684$ | $8$ | $k^8 - 24k^7 + 212k^6 - \dots + 625$ *(exact $(3, 7)^{\oplus 2}$)* |
| $(6, 6q + 2)$ | $(q, 2)$, $q = 3 \dots 8$ | `1:(6q-6) 2:8` | $q + 15 - 4\sqrt{14}$ | $0.0333704529$ | $2$ | $k^2 - 2(q + 15)k + (q^2 + 30q + 1)$ *(exact $(3, 3q + 1)^{\oplus 2}$, $n = 20 \dots 50$)* |
| $(6, 6q + 3)$ | $(q, 3)$, $q = 1 \dots 7$ | `1:(6q-3) 2:6` | $q + \frac{1}{8}$ | $0.1250000000$ | $1$ | $8k - (8q + 1)$ *(exact $(2, 2q + 1)^{\oplus 3}$, $n = 9 \dots 45$)* |
| $(6, 6q + 4)$ | $(q, 4)$, $q = 1 \dots 7$ | `1:(6q-4) 2:8` | $q + 10 - 4\sqrt{6}$ | $0.2020410289$ | $2$ | $k^2 - 2(q + 10)k + (q^2 + 20q + 4)$ *(exact $(3, 3q + 2)^{\oplus 2}$, $n = 10 \dots 46$)* |
| $(6, 6q + 5)$ | $(q, 5)$, $q = 1 \dots 7$ | `1:(6q-5) 2:10` | $q + \frac{5(2 - \sqrt{3})}{4}$ | $0.3349364905$ | $(2)^*$ | `SHARP_VTX` ($n = 11 \dots 47$); matches $16k^2 - (32q + 80)k + (16q^2 + 80q + 25)$ ($K_{1,5}$) |

---

### Families $m = 7$ ($n = 8 \dots 50$; $r = 0$ Proven Global, $r \neq 0$ 100-dps Unreduced `SHARP_VTX` + Analytic Witnesses)

| $(7, n)$ | $(q, r)$ | `row_nnz` | $\lambda$ | $\Delta = \lambda - q$ | Analytic Witness Polynomial $P_\lambda(k)$ / Structure |
| :---: | :---: | :---: | :---: | :---: | :--- |
| $(7, 7q)$ | $(q, 0)$, $q = 2 \dots 7$ | `1:7q` | $q$ | $0$ | $k - q$ (**proven global**) |
| $(7, 8)$ | $(1, 1)$ | `1:1 2:1 3:1 4:1 5:1 6:1 7:2` | $1.000002308713$ | $0.0000023087$ | $7\mathrm{D}$ staircase ($9^7 \Delta = 11.04250$) |
| $(7, 15)$ | $(2, 1)$ | `1:6 2:6 4:1 7:2` | $2.000308315717$ | $0.0003083157$ | Frustrated Stage 2 *(new basin record)* |
| $(7, 22)$ | $(3, 1)$ | `1:15 2:3 3:1 5:1 7:2` | $3.001070498836$ | $0.0010704988$ | Frustrated Stage 3 *(new basin record)* |
| $(7, 29)$ | $(4, 1)$ | `1:22 2:3 5:4` | $4.001550994266$ | $0.0015509943$ | Frustrated Stage 4 *(new basin record)* |
| $(7, 36)$ | $(5, 1)$ | `1:29 2:2 3:1 4:1 5:1 7:2` | $5.001975560004$ | $0.0019755600$ | Frustrated Stage 5 *(new basin record)* |
| $(7, 43)$ | $(6, 1)$ | `1:36 2:1 3:1 4:1 5:1 6:1 7:2` | $6.002533791080$ | $0.0025337911$ | Balanced `(6)` staircase *(seeded new record)* |
| $(7, 50)$ | $(7, 1)$ | `1:42 2:2 3:2 4:4` | $7.002892789$ | $0.002892789$ | Balanced `(3, 3)` staircase *(seeded new record)* |
| *(Pred. $q \ge 11$)* | $(q, 1)$ | `1:(7q-11) 2:12` | $q + \frac{139 - 12\sqrt{134}}{25}$ | $0.0035982908$ | $25\Delta^2 - 278\Delta + 1 = 0$ *(analytic $K_{1,6}$ witness)* |
| $(7, 9)$ | $(1, 2)$ | `1:1 2:2 3:2 4:4` | $1.002752887804$ | $0.0027528878$ | Two glued `(4, 5)` staircases sharing hub col $0$ |
| $(7, 16)$ | $(2, 2)$ | `1:8 2:4 4:4` | $2.010649854576$ | $0.0106498546$ | Frustrated Stage 2 |
| $(7, 23)$ | $(3, 2)$ | `1:15 3:8` | $3.015429482220$ | $0.0154294822$ | **Exact quadratic pure-$3$-nz crystal:** $49k^2 - 554k + 1225 = 0$ (50-digit match) |
| $(7, 30)$ | $(4, 2)$ | `1:20 2:6 3:4` | $4.016935842462$ | $0.0169358425$ | Frustrated Stage 4 ($0$-hub Double-Hub precursor) |
| $(7, 7q + 2)$ | $(q, 2)$, $q = 5, 6$ | `1:(7q-10) 2:12` | $q + 0.017989837225$ | $0.0179898372$ | **Double-Hub quartic** ($81\Delta^4 - 2376\Delta^3 + 9304\Delta^2 - 1056\Delta + 16 = 0$, seeded at $n = 37, 44$) |
| $(7, 10)$ | $(1, 3)$ | `1:1 2:3 3:6` | $1.031199911789$ | $0.0311999118$ | $S_3$-symmetric Spider Stage 1 |
| $(7, 17)$ | $(2, 3)$ | `1:8 2:3 3:6` | $2.048971348033$ | $0.0489713480$ | $S_3$-symmetric Spider Stage 2 |
| $(7, 7q + 3)$ | $(q, 3)$, $q = 3 \dots 6$ | `1:(7q-9) 2:12` | $q + 0.051997140363$ | $0.0519971404$ | **Spider $S(2, 2, 2)$ quartic** ($\Delta^4 - 180\Delta^3 + 1206\Delta^2 - 1620\Delta + 81 = 0$, $n = 24 \dots 45$) |
| $(7, 11)$ | $(1, 4)$ | `1:2 2:4 3:3 4:2` | $1.126883347827$ | $0.1268833478$ | Frustrated Stage 1 *(new basin record)* |
| $(7, 18)$ | $(2, 4)$ | `1:9 2:5 3:2 4:2` | $2.129630777086$ | $0.1296307771$ | Frustrated Stage 2 |
| $(7, 25)$ | $(3, 4)$ | `1:15 2:7 3:1 4:2` | $3.131923013304$ | $0.1319230133$ | Frustrated Stage 3 *(new basin record)* |
| $(7, 32)$ | $(4, 4)$ | `1:21 2:9 3:2` | $4.132790591505$ | $0.1327905915$ | Penultimate $4$-to-$3$ compression *(new basin record)* |
| $(7, 7q + 4)$ | $(q, 4)$, $q = 5, 6$ | `1:(7q-8) 2:12` | $q + 0.133459237376$ | $0.1334592374$ | **Inverted Spider $S(2, 2, 2)$ quartic** ($\Delta^4 - 112\Delta^3 - 3360\Delta^2 - 64768\Delta + 8704 = 0$, $n = 39, 46$) |
| $(7, 12)$ | $(1, 5)$ | `1:2 2:6 3:4` | $\frac{98}{81} = 1.209876543210$ | $\frac{17}{81}$ | **Exact rational crystal** ($81k - 98 = 0$, odd-$(m, 2m - 2)$ family, 50-digit match) |
| $(7, 19)$ | $(2, 5)$ | `1:8 2:9 3:2` | $2.214205381598$ | $0.2142053816$ | Penultimate $4$-to-$3$ compression |
| $(7, 7q + 5)$ | $(q, 5)$, $q = 3 \dots 6$ | `1:(7q-7) 2:12` | $q + 0.215636263214$ | $0.2156362632$ | **Inverted Double-Hub quartic** ($81\Delta^4 - 540\Delta^3 - 3962\Delta^2 - 43868\Delta + 9649 = 0$, $n = 26 \dots 47$) |
| $(7, 7q + 6)$ | $(q, 6)$, $q = 1 \dots 6$ | `1:(7q-6) 2:12` | $q + \frac{6(9 - 2\sqrt{14})}{25}$ | $0.3640044543$ | **Hub-Star $K_{1,6}$ quadratic** ($25\Delta^2 - 108\Delta + 36 = 0$, $n = 13 \dots 48$) |