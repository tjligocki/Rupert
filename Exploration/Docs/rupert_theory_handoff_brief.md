# Generalized Prince Rupert Problem — Theoretical Framework, Complete $m \le 3$ Proofs & Open Targets

*Theory handoff brief prepared December 12, 2026 (updated December 27, 2026 — incorporating the $n \le 100$ post-Wave-2A/2B empirical confirmations at commit `943f1e1` after proving the all-$m$ `Codim1Staircase` resultant degree & leading-coefficient theorem in `Docs/codim1_staircase_degree_proof.{tex,pdf}`, sealing the unconditional 4-prime DDF irreducibility, field-split, and Galois proof of `(12, 13)`, and auditing remaining proof & tightening targets for $(m, m+1)$ through $m \le 12$) for the **Theory** workspace of the Generalized Rupert Problem notebook (companion to `Docs/rupert_project_handoff_brief.md`). Synthesizes the zero-assumption variational theory, the complete unconditional all-$n$ global proofs for $m = 1, 2, 3$, the core structural and algebraic laws uncovered in $m \ge 4$ (including the unconditional all-$m$ codimension-1 staircase resultant theorem and `(12, 13)` proof), and the open theoretical problems ready for first-principles attack.*

---

## 1. Axiomatic Formulation, Equivalent Forms & Symmetries

For integers $1 \le m \le n$, let $Q_d = [-\tfrac{1}{2}, \tfrac{1}{2}]^d$ be the centered unit $d$-cube. The **Generalized Prince Rupert Problem** asks for the largest edge length $f(m, n)$ of an isometric copy of $Q_m$ contained in $Q_n$:
$$f(m, n) := \sup \left\{ s > 0 : \exists\, U \in V_m(\mathbb{R}^n),\; c \in \mathbb{R}^n \text{ such that } s U Q_m + c \subseteq Q_n \right\},$$
where $V_m(\mathbb{R}^n) = \{U \in \mathbb{R}^{n \times m} : U^T U = I_m\}$ is the Stiefel manifold of orthonormal $m$-frames in $\mathbb{R}^n$.

**Centering Lemma (zero assumptions):** By central symmetry of $Q_m, Q_n$ and convexity of $Q_n$, $s U Q_m + c \subseteq Q_n \implies s U Q_m - c \subseteq Q_n \implies s U Q_m \subseteq Q_n$. Hence $c = 0$ is without loss of generality.

Evaluating $\max_{x \in Q_m} |s(Ux)_i| = \frac{s}{2}\|u_i\|_1 \le \frac{1}{2}$ (where $u_i^T \in \mathbb{R}^m$ is the $i$-th row of $U$) yields three algebraically equivalent formulations for $M^*(m, n) := 1/f(m, n)$ and $\lambda^*(m, n) := f(m, n)^2 = 1/M^*(m, n)^2$:

1. **Stiefel $\ell_\infty \to \ell_\infty$ Operator-Norm Form (Primal):**
   $$M^*(m, n) = \min_{U \in V_m(\mathbb{R}^n)} \|U\|_{\infty \to \infty} = \min_{U \in V_m(\mathbb{R}^n)} \max_{1 \le i \le n} \sum_{j=1}^m |u_{ij}|, \qquad \lambda^*(m, n) = \frac{1}{M^*(m, n)^2}.$$
2. **Parseval Frame / Cross-Polytope Form (Geometric):** Rescaling rows by $v_i := \sqrt{\lambda}\, u_i = u_i / M$ places every row in the unit cross-polytope $B_1^m = \{v \in \mathbb{R}^m : \|v\|_1 \le 1\}$:
   $$\lambda^*(m, n) = \max \left\{ \lambda > 0 : \exists\, v_1, \dots, v_n \in B_1^m \text{ such that } \sum_{i=1}^n v_i v_i^T = \lambda I_m \right\}.$$
   Here the active row set is $\mathcal{I}(V) = \{i : \|v_i\|_1 = 1\}$ and the strictly inactive row set is $\mathcal{J}(V) = \{i : \|v_i\|_1 < 1\}$.
3. **Orthogonal Complement Form (Codimension $k = n - m$):** Completing $[U \mid W] \in O(n)$ gives $U U^T = I_n - W W^T$ with $W \in V_k(\mathbb{R}^n)$. When $k = n - m$ is small (especially $k = 1$), the $k$-plane spanned by $W$ governs the row geometry up to $O(m)$.

**Standard Invariants & Symmetries:**
* **Quotient–remainder split:** $n = qm + r$ with $q = \lfloor n/m \rfloor \ge 1$ and $0 \le r < m$.
* **Surplus & global defect:** $\Delta(m, n) := \lambda^*(m, n) - q \ge 0$, and $D(V) := n - m\lambda$.
* **Symmetry group:** The hyperoctahedral group $B_n \times B_m$ (signed row permutations and signed column permutations) leaves both $V_m(\mathbb{R}^n)$ and $\|U\|_{\infty \to \infty}$ invariant.
* **Algebraic invariants:** Primitive $\mathbb{Q}$-irreducible minimal polynomials with positive leading coefficients: $P_\lambda(k) \in \mathbb{Z}[k]$, shifted surplus polynomial $P_\Delta(\Delta) = P_\lambda(\Delta + q) \in \mathbb{Z}[\Delta]$, and $P_M(M) \in \mathbb{Z}[M]$ (dividing $M^{2d} P_\lambda(1/M^2)$, with $\deg P_M \in \{\deg P_\lambda, 2\deg P_\lambda\}$).

---

## 2. Zero-Assumption Variational & Optimality Theory

The entire global and local proof machinery rests on exact first- and second-order nonsmooth variational analysis on $V_m(\mathbb{R}^n)$, with **no symmetry ansatzes**.

Because $F(U) = \max_{1 \le i \le n} \|u_i\|_1$ is polyhedral convex (hence Clarke regular everywhere) and $U \mapsto U^T U - I_m$ is a smooth submersion on $V_m(\mathbb{R}^n)$ (so LICQ holds everywhere), there is **zero gap** between Riemannian Clarke stationarity and directional (Dini/Bouligand) stationarity:
$$0 \in \partial_R (F|_{V_m(\mathbb{R}^n)})(U) \iff \max_{i \in \mathcal{I}(V)} \psi_i(\delta_i) \ge 0 \;\;\forall\,\Delta \in T_V \iff \partial F(U) \cap N_U V_m(\mathbb{R}^n) \neq \emptyset,$$
where $T_V = \{\Delta \in \mathbb{R}^{n \times m} : V^T \Delta + \Delta^T V = 0\}$ and $\psi_i(\delta_i) = \sum_{v_{ij} \ne 0} \operatorname{sgn}(v_{ij})\delta_{ij} + \sum_{v_{ij} = 0} |\delta_{ij}|$.

### Theorem A (Unconditional Linear Independence of Strictly Inactive Rows)
At **any** local optimizer $U \in V_m(\mathbb{R}^n)$ of $\min \|U\|_{\infty \to \infty}$, the strictly inactive rows $\{u_i : i \in \mathcal{J}\}$ are **linearly independent** in $\mathbb{R}^m$ (equivalently, $\ker(U_{\mathcal{J}}^T) = \{0\}$).

*Proof mechanism (Sequential Givens Descent):* If a unit vector $c^{(0)}$ supported on $\mathcal{J}$ satisfies $U^T c^{(0)} = 0$, applying $m$ small planar rotations $R_k(t_k) \in SO(n)$ in $\operatorname{span}(q_k, c^{(k-1)})$ (where $q_k$ is column $k$ of $U^{(k-1)}$) modifies only column $k$ at step $k$, keeps all previously inactive rows strictly below $M$, drops every active row with nonzero entry in column $k$ strictly below $M$, and preserves $\operatorname{supp}(c^{(k)}) \subseteq \mathcal{J}_k$. After $m$ steps every row is strictly inactive ($\|U^{(m)}\|_{\infty \to \infty} < M$) within arbitrary $\varepsilon$-neighborhood of $U$, contradicting local optimality. $\blacksquare$

**Immediate zero-assumption corollaries of Theorem A:**
1. **No zero rows** at any local or global optimizer.
2. **Strict $n$-monotonicity (`[I1]`):** $\lambda^*(m, n + 1) > \lambda^*(m, n)$ for every $n \ge m \ge 1$ (appending a zero row fails local optimality).
3. **Hard inactive-row bound:** $|\mathcal{J}| \le m - \max_{\Gamma \in \mathcal{M}_\Gamma(V)} \operatorname{rank}(\Gamma) \le m - 1$.

*Important subtlety (local vs. global inactive rows):* Strictly inactive nonzero rows **can** exist at strict *local* optimizers when $M > 1$ ($\lambda < 1$). A certified counterexample at $(4, 5)$ is $U = \operatorname{diag}(1, U_{\mathrm{loc}})$ with $U_{\mathrm{loc}} \in V_3(\mathbb{R}^4)$ having $M = \frac{1+\sqrt{2}}{2} > 1$ and $\Gamma = \operatorname{diag}(0, \sqrt{2}-1, 1 - 1/\sqrt{2}, 1 - 1/\sqrt{2})$, which is a Regime A sharp local optimizer with row 1 strictly inactive. However, **Obstruction 1** shows that block-decoupled inactive rows ($U_{\mathcal{I}} K = \{0\}$ for $K = \operatorname{row}(V_{\mathcal{J}})$) force $p = \sum_{i \in \mathcal{J}} \|u_i\|_2^2 < p M^2 \implies M > 1$, so they can never occur at any global optimizer (or any local optimizer with $\lambda \ge 1$).

### Theorem 1 (First-Order KKT Conditions in Frame Variables)
If $V = [v_1, \dots, v_n]^T$ is a local optimizer, there exist a symmetric matrix $\Gamma \in \mathcal{S}^m$ (normalized via $\Gamma = \Lambda/M = \sqrt{\lambda}\Lambda$), row weights $\mu \in \mathbb{R}_{\ge 0}^n$, and subgradients $S = [s_1, \dots, s_n]^T \in \mathbb{R}^{n \times m}$ such that:
1. **Stationarity:** $\Gamma v_i = \lambda \mu_i s_i$ for all $i = 1, \dots, n$ (equivalently $U \Lambda = \operatorname{diag}(\mu) S$).
2. **Subgradient inclusion:** $s_{ij} = \operatorname{sgn}(v_{ij})$ if $v_{ij} \neq 0$, and $|s_{ij}| \le 1$ if $v_{ij} = 0$.
3. **Complementary slackness & normalization:** $\mu_i \ge 0$, $\mu_i(1 - \|v_i\|_1) = 0$, and $\sum_{i=1}^n \mu_i = 1$.

Let $\mathcal{M}(V)$ be the compact convex polytope of multiplier tuples and $\mathcal{M}_\Gamma(V)$ its projection onto $\Gamma \in \mathcal{S}^m$. Immediate algebraic consequences:
* **Reconstruction & unit trace:** $\Gamma = \sum_{i=1}^n \mu_i s_i v_i^T = \sum_{i=1}^n \mu_i v_i s_i^T$ (zero $O(m)$-torque) and $\operatorname{tr}(\Gamma) = 1$ (so $\lambda_{\max}(\Gamma) \ge 1/m > 0$).
* **Exact weight formula:** $\mu_i = \frac{1}{\lambda} \|\Gamma v_i\|_\infty$ for every active row $i \in \mathcal{I}(V)$.
* **Kernel Lock:** Every inactive row satisfies $\Gamma v_i = 0$ ($v_i \in \ker \Gamma$). Hence **if $\mathcal{M}_\Gamma(V)$ contains any invertible $\Gamma$, then $\mathcal{J} = \emptyset$**.

### Critical Cone, Exact Global Frame Identity, and Theorems 2–3 (SONC & SOSC)
Define the **critical cone** of zero-first-order-change tangent directions:
$$\mathcal{C}(V) := \left\{ \Delta \in T_V : \psi_i(\delta_i) \le 0 \;\;\forall\, i \in \mathcal{I}(V) \right\}.$$
For every $(\Gamma, \mu, S) \in \mathcal{M}(V)$ and $\Delta \in \mathcal{C}(V)$, orthogonality forces $\psi_i(\delta_i) = 0$ whenever $\mu_i > 0$, and at every zero entry $v_{ij} = 0$ of a row with $\mu_i > 0$: strict interior $|s_{ij}| < 1$ **locks** $\delta_{ij} = 0$, while $s_{ij} = \pm 1$ enforces $\pm \delta_{ij} \ge 0$.

Because $F$ is piecewise linear, all curvature comes from the second fundamental form of $V_m(\mathbb{R}^n)$ — yielding a **globally exact** identity linking any Clarke stationary frame $(V, \lambda)$ with multiplier $(\Gamma, \mu, S) \in \mathcal{M}(V)$ to **any** feasible frame $(V', \lambda')$:
$$\lambda' - \lambda \;=\; \sum_{i=1}^n (v'_i - v_i)^T \Gamma (v'_i - v_i) \;-\; 2\lambda \sum_{i=1}^n \mu_i \big(1 - s_i^T v'_i\big),$$
where the penalty decomposes into two non-negative pieces:
$$1 - s_i^T v'_i = \underbrace{(1 - \|v'_i\|_1)}_{\ge 0 \text{ (row slack)}} + \underbrace{\sum_{j=1}^m (|v'_{ij}| - s_{ij} v'_{ij})}_{\ge 0 \text{ (sign flip / zero activation)}} \ge 0.$$
Dropping the non-negative penalty gives the global upper bound $\lambda' - \lambda \le \sum_i (v'_i - v_i)^T \Gamma (v'_i - v_i)$ and yields exact second-order conditions with zero gap:
* **Theorem 2 (SONC):** At any local optimizer $V$, $\min_{\Gamma \in \mathcal{M}_\Gamma(V)} \sum_i \delta_i^T \Gamma \delta_i \le 0$ for all $\Delta \in \mathcal{C}(V)$.
* **Theorem 3(1) (Regime A — First-Order Sharp Vertex):** If $\mathcal{C}(V) = \{0\}$, then $V$ is a strict sharp local optimizer: $\lambda' \le \lambda - c\|V' - V\|_F$ locally.
* **Theorem 3(2) (Regime B — Quadratic Curvature):** If $\min_{\Gamma \in \mathcal{M}_\Gamma(V)} \sum_i \delta_i^T \Gamma \delta_i < 0$ for all $\Delta \in \mathcal{C}(V) \setminus \{0\}$, then $\lambda' \le \lambda - c\|V' - V\|_F^2$ locally.

### Universal Structural Invariants (`[I1]`–`[I5]`)
* **`[I1]` Strict $n$-monotonicity:** $f(m, n) > f(m, n - 1)$ for $n > m$.
* **`[I2]` Trace / Integer-Floor Bound:** From $\sum_{i=1}^n \|u_i\|_2^2 = m$ and $\|u_i\|_2 \le \|u_i\|_1 \le M$, we have $q \le \lambda^*(m, n) \le n/m$, with **exact global equality $\lambda^*(m, n) = q$ if and only if $m \mid n$** (attained by $q$ stacked $m \times m$ identity blocks, i.e., $q$ pure rows per column, zero cross-term waste).
* **`[I3]` Forward & Reverse Pure-Row Peeling (Lemma 1):** Appending $I_m$ (one pure row per column) to any feasible $U(m, n - m)$ proves $\lambda^*(m, n) \ge \lambda^*(m, n - m) + 1$. Conversely, if an optimal matrix at $(m, n)$ contains at least one pure row in every column, deleting one pure row per column yields a valid matrix at $(m, n - m)$ and forces exact **peeling equality** $\lambda^*(m, n) = \lambda^*(m, n - m) + 1$.
* **`[I4]` Direct-Sum Floor:** For any $c \mid \gcd(m, n)$, $U(m/c, n/c)^{\oplus c}$ gives $f(m, n) \ge f(m/c, n/c)$ (unconditionally proven; equality is the **Rational Scale-Invariance Conjecture**).
* **`[I5]` Analytic Witness Bounds:** Any explicit feasible Stiefel crystal family provides a rigorous lower bound on $\lambda^*(m, n)$.

---

## 3. Complete All-$n$ Global Solutions for $m = 1, 2, 3$

### 3.1 Dimension $m = 1$ (All $n \ge 1$ — Elementary Global Closure)
For $U \in V_1(\mathbb{R}^n)$ (a unit vector $u \in S^{n-1}$), $\|u_i\|_1 = |u_i| = \|u_i\|_2$, so $1 = \sum_{i=1}^n u_i^2 \le n M^2 \implies \lambda^*(1, n) \le n$. Equality is attained uniquely (up to $B_n \times B_1$) by $u_i = 1/\sqrt{n}$ ($n$ pure rows). Thus:
$$\lambda^*(1, n) = n, \qquad M^*(1, n) = \frac{1}{\sqrt{n}}, \qquad P_\lambda(k) = k - n.$$

### 3.2 Dimension $m = 2$ (All $n \ge 2$ — Complete Parity Classification)
Write $n = 2q + r$ with $q = \lfloor n/2 \rfloor \ge 1$ and $r \in \{0, 1\}$.

**Theorem ($m = 2$, all $n \ge 2$, zero assumptions):**
1. **Even $n = 2q$ ($r = 0$):** $\lambda^*(2, 2q) = q$, $M^* = 1/\sqrt{q}$, $P_\lambda(k) = k - q$. Unique optimizer up to $B_n \times B_2$: $q$ pure rows $(M^*, 0)$ and $q$ pure rows $(0, M^*)$, defect $D(U^*) = 0$.
2. **Odd $n = 2q + 1$ ($r = 1$):**
   $$\lambda^*(2, 2q + 1) = q + \frac{1}{8} = \frac{4n - 3}{8}, \qquad M^* = \sqrt{\frac{8}{8q + 1}}, \qquad f(2, 2q + 1) = \sqrt{\frac{4n - 3}{8}},$$
   with $P_\lambda(k) = 8k - (8q + 1)$ and $P_M(M) = (8q + 1)M^2 - 8$ (irreducible for all $q \ge 1$). Unique optimizer up to $B_n \times B_2$: $q$ pure rows $(M^*, 0)$, $q - 1$ pure rows $(0, M^*)$, and two mixed rows $(\tfrac{1}{4}M^*, \pm\tfrac{3}{4}M^*)$ (at $n = 3$, this is Nieuwland's classical Prince Rupert constant $\frac{3\sqrt{2}}{4}$). It is a Regime A sharp vertex with unique KKT multiplier $\Gamma = \operatorname{diag}(\tfrac{3}{4}, \tfrac{1}{4})$ and constant defect $D(U^*) = \tfrac{3}{4}$.

**How the zero-assumption proof works:**
1. **Elimination of inactive rows (Theorem B for $m = 2$):** Theorem A forces $|\mathcal{J}| \le 1$. If row $0 \in \mathcal{J}$, Kernel Lock forces $\operatorname{rank}(\Gamma) = 1$, so $\Gamma = w w^T$ ($\|w\|_2 = 1$, $w \perp u_0$). For every active row with $w^T u_i \ne 0$, Theorem 1 forces $|w^T u_i| = M \|w\|_\infty$. Let $p$ be the count of such rows ($1 = p M^2 \|w\|_\infty^2$).
   * If $|w_0| \ne |w_1|$ (say $|w_0| > |w_1|$), then $|s_{i,1}| = |w_1/w_0| < 1$ forces $u_{i,1} = 0$, and orthogonality $(Uw)^T(U\hat{v}) = 0$ forces $w_0 w_1 = 0$, decoupling the matrix into $p$ rows on column 0 and $n - p$ rows (including inactive row 0) on column 1, giving $p < n - p \implies \lambda = p \le q$ (strictly $< q$ if $n = 2q$).
   * If $|w_0| = |w_1| = 1/\sqrt{2}$, then $\|w\|_\infty^2 = \tfrac{1}{2} \implies \lambda = p/2 \le (n-1)/2 \le q$ (strictly $< q$ if $n = 2q$).
   Comparing against the feasible witnesses ($\lambda = q$ for even $n$, $\lambda = q + \tfrac{1}{8}$ for odd $n$) proves $\mathcal{J} = \emptyset$ globally.
2. **Exact stratum classification modulo $B_n \times B_2$:** With $\mathcal{J} = \emptyset$, there are only 4 nonzero sign types $e_0 = (1,0)$, $e_1 = (0,1)$, $r_\pm = (1, \pm 1)$ with multiplicities $(p_0, p_1, k_+, k_-)$ normalized to $p_0 \ge p_1$, $k_+ \ge k_-$. Sign-orthogonality forces $k_+ = k_- = 0$ or $k_+ \ge k_- \ge 1$, and Cauchy–Schwarz / exact elimination on the mixed rows proves $k = 2$ with $(a, b) = (\tfrac{1}{4}, \tfrac{3}{4})$ uniquely maximizes $\lambda$ for all odd $n$.

### 3.3 Dimension $m = 3$ (All $n \ge 3$ — Complete Unconditional Closure)

**Unified Theorem ($m = 3$, all $n \ge 3$, unconditionally proven):** Write $n = 3q + r$ ($q \ge 1$, $r \in \{0, 1, 2\}$). Every global optimizer is a Regime A sharp vertex with $\mathcal{J} = \emptyset$:

| $(3, n)$ | $(q, r)$ | Regime | Row `nnz` | Exact $\lambda^*(3, n)$ | $\deg P_\lambda$ | Exact Minimal Polynomial $P_\lambda(k)$ |
| :--- | :---: | :--- | :--- | :--- | :-: | :--- |
| $(3, 3q)$ | $(q, 0)$, $q \ge 1$ | Pure ($3 \mid n$) | `1:3q` | $q$ | $1$ | $k - q$ |
| $(3, 4)$ | $(1, 1)$ | Frustrated | `1:1 2:1 3:2` | $1.0149247894\dots$ | $4$ | $4k^4 - 28k^3 - 7k^2 + 16k + 16$ |
| $(3, 7)$ | $(2, 1)$ | Frustrated | `1:4 2:1 3:2` | $2.0302763684\dots$ | $8$ | $k^8 - 24k^7 + 212k^6 - 896k^5 + 1910k^4 - 1912k^3 + 740k^2 - 464k + 625$ |
| $(3, 3q+1)$ | $(q, 1)$, $q \ge 3$ | Crystallized | `1:(3q-3) 2:4` | $q + 15 - 4\sqrt{14}$ | $2$ | $k^2 - 2(q+15)k + (q^2 + 30q + 1)$ |
| $(3, 3q+2)$ | $(q, 2)$, $q \ge 1$ | Crystallized | `1:(3q-2) 2:4` | $q + 10 - 4\sqrt{6}$ | $2$ | $k^2 - 2(q+10)k + (q^2 + 20q + 4)$ |

**Exact Algebraic Structure of the Crystallized Witnesses (Milestone 4):**
* **Closed-form KKT & Regime A sharpness for all $q$:** Both crystallized families admit exact diagonal interior dual matrices for all $q$:
  $$\Gamma^*_{r=2} = \operatorname{diag}\!\left(\frac{2\sqrt{6}-3}{3},\; \frac{3-\sqrt{6}}{3},\; \frac{3-\sqrt{6}}{3}\right) \;\;(q \ge 1), \qquad \Gamma^*_{r=1} = \operatorname{diag}\!\left(\frac{7-\sqrt{14}}{7},\; \frac{7-\sqrt{14}}{7},\; \frac{2\sqrt{14}-7}{7}\right) \;\;(q \ge 3),$$
  proving $\mathcal{C}(U^*) = \{0\}$ (Theorem 3(1) sharp local optimality) uniformly for every $q$.
* **Exact classification of $P_M(M)$ degree collapses:** Across all crystallized dimensions $n \ge 3$, the quartic $P_M(M)$ collapses to a quadratic ($\deg P_M = 2$, i.e., $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$) at **precisely three** dimensions:
  * $(3, 10)$ ($q=3, r=1$): $10M^2 - 4M - 1$,
  * $(3, 47)$ ($q=15, r=2$): $23M^2 - 2M - 1$,
  * $(3, 127)$ ($q=42, r=1$): $55M^2 - 2M - 1$.

**How the Four-Pillar Unconditional Proof Closes All $n \ge 3$:**

1. **Pillar 1 — Universal Theorem B ($|\mathcal{J}| = 0$ for all $m = 3, n \ge 3$):** Using Theorem A ($|\mathcal{J}| \le 2$), Kernel Lock, and rank analysis of $\Gamma \in \mathcal{S}^3$, any stationary point with $|\mathcal{J}| \ge 1$ is bounded strictly below the explicit feasible lower bounds ($\lambda > q$ for $r \ne 0$, $\lambda = q$ for $r = 0$), reducing the global problem to all-active strata ($\mathcal{J} = \emptyset$).
2. **Pillar 2 — Audited Zero-Assumption Base Closure ($3 \le n \le 14$, `484,342` total canonical strata):** A three-stage exact pipeline (`enum_strata.py` $\to$ `prove_m3_path_a.py` $\to$ `verify_certs.py`) closed all 12 base dimensions $3 \le n \le 14$ ($q \le 4$) with independent readback verification:
   * *Stage A (Rigid Vertices):* Exact Gröbner/RUR elimination (`msolve`) + 256-bit `Fraction` separation on all $\mathrm{dof} = 0$ strata.
   * *Stage B (Path A v5.1 Interval Branch-and-Bound):* Sound outward-rounded IEEE-754 interval enclosures in the 5D normalized $\Gamma$-space ($\operatorname{tr}(\Gamma) = 1$), reinforced by static directional lower bounds, column back-propagation, and collective column-deficit sum bounds $S_k$.
   * *Stage C (Exact Generic + Refined Degenerate):* Exact `Fraction` `msolve` on generic $\det(\Gamma) \ne 0$ ideals plus tightened Path A on degenerate loci.
3. **Pillar 3 — Analytic Peeling & KKT Rank-Reduction (Milestones 1 & 2):**
   * *Milestone 1 (Peeling Finiteness, $n \ge 63$):* Purely geometric lemmas — dominant-bin partition of rows, **Theorem C (No-Duplicate-Mixed-Row Theorem)**, and the **1D Quadratic Moment-Fiber Lemma** (via the Submersion Theorem on 3-nonzero moment fibers) — prove that every global optimizer for $n \ge 63$ ($q \ge 21$) must contain at least one pure row in each of the 3 columns, forcing unconditional peeling $\lambda^*(3, n) = \lambda^*(3, n - 3) + 1$ by Lemma 1.
   * *Milestone 2 (KKT $\operatorname{rank}(\Gamma)$ Sharpening, $n \ge 24$):* Bringing Theorem 1 KKT into the core bound eliminates $\operatorname{rank}(\Gamma) = 1$ unconditionally (Part 2A), caps $\operatorname{rank}(\Gamma) = 3$ irreducible (non-peelable) cores at $q \le 7$ generic and $q \le 4$ pair-degenerate (Part 2A), and uses the **Endpoint-Plus-Two 1D Moment-Fiber Lemma** to cap $\operatorname{rank}(\Gamma) = 2$ irreducible cores at $q \le 6$ (Part 2B). Together, Milestones 1–2 sharpen the unconditional peeling threshold down to **$n \ge 24$ ($q \ge 8$)**.
4. **Pillar 4 — Finite 126-Core Closure ($q \in \{5, 6, 7\}$, `EXACT_126_CORES_PROVEN`):** Between the audited base cases ($q \le 4$, $n \le 14$) and the peeling threshold ($q \ge 8$, $n \ge 24$), Milestone 2 leaves a finite residual census of **126** irreducible generic $\operatorname{rank}(\Gamma) = 3$ cores across $q \in \{5, 6, 7\}$ (counts: `59, 35, 16, 10, 4, 2`). Reparameterizing in lossless inverse-multiplier coordinates $B = \Gamma^{-1}$ (normalized to $b_{22} = 1$), having all four 3-nonzero sign types with $\det \Gamma \ne 0$ forces **strict diagonal dominance** ($b_{ii} > \sum_{j \ne i} |b_{ij}|$, hence $B \succ 0$ and $\Gamma \succ 0$), a compact global box $b_{00} + b_{11} < \frac{1-\sqrt{\delta}}{1+\sqrt{\delta}} < 0.935414$, and factor-canceled 2-nonzero cofactor bounds. Outward IEEE-754 interval branch-and-bound (`close_126_cores.py`) with exact `Fraction` cutoffs closed all **126 / 126** cores with zero unresolved leaves — sealing $m = 3$ unconditionally for all $n \ge 3$.

---

## 4. Core Theoretical Phenomena Uncovered in $m \ge 4$

Empirical and exact symbolic certification across all **925** pairs in $1 \le m \le 25,\; m < n \le 50$ (`925 / 925` 100-dps unreduced local certifications; `815 / 925` full-CRT exact minimal polynomials archived, including `100%` (`445 / 445`) through $m \le 10$, `483 / 484` (`99.8%`) for $m \le 11$, and `554 / 559` (`99.1%`) for $m \le 13$, plus unconditional modular DDF/Legendre certification of `(12, 13)` — and extended through December 27, 2026 (`943f1e1`) to all **`2,200`** certified workspaces in $1 \le m \le 25,\; m \le n \le 100$ with `0` invariant violations, **`1,903 / 2,200` (`86.50%`)** exact minimal polynomials (`819 / 925` live for $m < n \le 50$, `135` verified blobs), `m = 1..9` (`864 / 864`) 100% closed through $n = 100$, and **`211`** `Global/` proofs closing $m = 1, 2$ through $n = 100$) reveals sharp structural laws that await general proof:

### 4.1 Complement-Rank Frustration vs. Crystallization
The smallest fractional core for residue $r \in \{1, \dots, m - 1\}$ borrows one full block and has $N_{\mathrm{core}} = m + r$ rows. Its Gram projection $U U^T$ has rank $m$, so its orthogonal complement has rank exactly $(m + r) - m = r$:
* **High complement rank ($r = m - 1$):** Immediately unfrustrated at $q = 1$. Eliminating the symmetric $K_{1, m-1}$ `HubStar` equations yields the **Unified Master Formula** (eliminating the apparent $m = 2$ singularity and uniting $m = 1, 2, 3$ with all $m \ge 4$):
  $$\lambda_{\mathrm{HubStar}}(m, qm + m - 1) = q + \frac{m - 1}{(\sqrt{m} + \sqrt{2})^2}, \qquad (q \ge 1).$$
  This collapses to an **exact rational** whenever $2m$ is a perfect square (e.g., $m = 2 \implies \Delta = \frac{1}{8}$; $m = 8 \implies \Delta = \frac{7}{18}$; $m = 18 \implies \Delta = \frac{17}{32}$).
* **Low complement rank ($r = 1$):** Rank-1 complement locks all pairwise row inner products through a single vector $w w^T$, choking the core and delaying crystallization until $q_{\mathrm{cryst}}(m, 1) = 2m - 3$ (`InvHubStar` $K_{1, m-1}$, exact quadratic). Between $q = 1$ and $q = 2m - 3$, the system passes through a rich sequence of frustrated multi-weight staircases and deficit trees.
* **Crystallized regime simplicity:** Once $q \ge q_{\mathrm{cryst}}(m, r)$, an all-weight-2 bridge tree unlocks and propagates shift-invariantly via Lemma 1 pure-row peeling ($\lambda(m, qm+r) = q + \Delta^*(m, r)$). Across all $m \le 7$, every crystallized family stabilizes at $\deg P_\Delta \in \{1, 2, 4\}$.
* **Sixteen universal crystal families + `DirectSum` lifts:** Beyond `Pure`, `HubStar`, and `InvHubStar`, infinite analytic families govern the landscape — including `Spider`/`InvSpider` ($m = 2k+1, r = k$ or $k+1$; quadratic when $k$ is a square), `DoubleHub`/`InvDoubleHub`, `Odd2m2` (odd $m, r = m - 2$; exact rational whenever $m = s^2 + s + 1$), `StarOfHubs(t, s)` / `PenultStarOfHubs(t, s)`, `BalancedStaircase`, `Codim1Staircase`, `Leaf2Staircase`, and rank-1 Gram-deficit `BinaryDeficitTree` over atomic blocks $\{S_1, L_2, K_3, K_4, \dots\}$.

### 4.2 Exact Empirical Regularities Across All 925 Certified Pairs ($m \le 25, n \le 50$)
1. **Universal Regime A Sharpness & All-Activity:** Every single certified optimum (`925 / 925`) satisfies $|\mathcal{J}| = 0$ and $\mathcal{C}(U^*) = \{0\}$ (`REGIME_A_SHARP_VERTEX`), with zero Regime B optima ever observed.
2. **Rational Scale-Invariance (`950 / 950`):** Across all 925 pairs plus 25 diagonals, **zero** composite pairs strictly beat their reduced coprime sub-block $U(m/d, n/d)^{\oplus d}$ (including frustrated composites like $(6, 8) = (3, 4)^{\oplus 2}$, $(6, 14) = (3, 7)^{\oplus 2}$, $(16, 18) = (8, 9)^{\oplus 2}$, $(18, 20) = (9, 10)^{\oplus 2}$, $(20, 22) = (10, 11)^{\oplus 2}$, and $(22, 24) = (11, 12)^{\oplus 2}$). The scaling plot of $\Delta(m, n)$ vs. $r/m$ displays discrete convex scallops pinned at $r/m = \frac{k-1}{k}$ onto the `HubStar` curve.
3. **Extended $n \le 100$ Confirmations & 2-Block `BalancedStaircase` Degree Pattern:** All `2,200 / 2,200` certified workspaces through $m \le n \le 100$ pass `[I1]`–`[I5]` with `0` violations (and `197–0` strict gains vs. `ResultsCombinedOrig.txt`), while `qr1_trees.py` extends rank-1 `BinaryDeficitTree` solutions to $q \ge 3,\; r = 1$. In addition, all-variable coordinate saturation (`sat_DL_all_y`) solved the 2-block `BalancedStaircase(m, q = m, r = 1)` orbits `(8, 65)` ($\deg P_\lambda = 120$) and `(9, 82)` ($\deg P_\lambda = 128$), confirming $\deg P_\lambda = 2^{m-2}$ for odd $m \in \{3, 5, 7, 9\}$ (`2, 8, 32, 128`) and $\deg P_\lambda = 2^{m-1} - 2^{(m-2)/2}$ for even $m \in \{4, 6, 8\}$ (`6, 28, 120`).

### 4.3 Exact Algebraic Laws on the Codimension-1 Staircase $(m, m + 1)$
For $(m, m + 1)$, the codimension-1 lower-triangular staircase (`Codim1Staircase(m)`) yields a polynomial recurrence whose exact reduced bivariate step polynomial (after factoring out $(1 + x^2)$) is
$$F_{\mathrm{red}}(x, y) = (1 + x^2) y^2 - 4 M x y + M^2 (1 + x^2) - (1 - x^2)^2.$$

**Unconditional All-$m$ Resultant Theorem (`Docs/codim1_staircase_degree_proof.{tex,pdf}`):** Reformulating the staircase in $s = \sqrt{2} M$ with parity-scaled coordinates $w_k = c_k / \sqrt{\alpha_k}$ eliminates all radicals into an integer iterated resultant $Q_m^{\mathrm{raw}}(s) = P_{m-1}(s-1; s) \in \mathbb{Z}[s]$. A weighted Sylvester total-degree bound gives $\deg_s Q_m^{\mathrm{raw}} \le 2^{2m-4}$, while $s$-adic Puiseux root valuations show that the $s = 0$ two-cycle produces an exact $s^{2^{m-3}}$ collision at even $m$ (and valuation $0$ at odd $m$). Defining $Q_m(s) = Q_m^{\mathrm{raw}}(s)$ (odd $m$) or $Q_m^{\mathrm{raw}}(s)/s^{2^{m-3}}$ (even $m$), $N_m(s^2) = Q_m(s)Q_m(-s)$, and $R_m(D) = (1+D)^{d_m} N_m(2/(1+D)) \in \mathbb{Z}[D]$ proves **unconditionally for every $m \ge 3$**:
1. $R_m(\Delta^*(m, m+1)) = 0$ with exact degree $\deg_D R_m(D) = d_m := 2^{2m-4}$ (odd $m$) and $d_m := 2^{2m-4} - 2^{m-3}$ (even $m$).
2. Both $\mathrm{lc}(R_m) = Q_m(0)^2 > 0$ and $R_m(0) = Q_m(\sqrt{2})Q_m(-\sqrt{2}) > 0$ are positive pure powers of $2$ with $\mathrm{lc}(R_m)/R_m(0) = 2^{e_m}$ ($e_{2k+1} = 2^{2k-1}(4^k-1)/3$, $e_{2k} = 2^{2k-3}(4^k+5)/3$), giving good reduction and localized Dedekind–Kummer applicability at every odd prime $p$.
3. Whenever $R_m(D)$ is $\mathbb{Q}$-irreducible, $P_\Delta(D) = R_m(D)/\mathrm{cont}(R_m)$ has exact degree $d_m$, $\mathrm{lc}(P_\Delta)/c_0(P_\Delta) = 2^{e_m}$, and $s^* = \sqrt{2} M^* \in \mathbb{Q}(\lambda^*)$, forcing $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$.

Combined with full-CRT certification for $m = 3 \dots 11$ — including `(9, 10)` (cross-verified to **1,000,000 decimal digits** via Arb IVT), `(10, 11)` (`1,760` primes), and **`(11, 12)`** (`6,920` primes via C-FLINT 5+3 MITM + chunked CRT + Arb IVT + 4-prime DDF $p \in \{17, 29, 61, 73\}$) — and the audited `6 + 3` MITM equivalence (`val_out(D) = C_0 R_{12}(D) mod p`, $C_0 \in 2^{\mathbb{Z}}$) + 4-prime DDF + 18-prime Legendre certificates for **`(12, 13)`** (`Local/rupert_012_013/{field_split_1213.json,ddf_1213_proof.json}`), irreducibility and the exact algebraic laws are **unconditionally proven through $m = 12$**:

| $m$ | Pair | Parity Law for $\deg P_\lambda$ | Proven $\deg P_\lambda$ | Proven $\deg P_M$ | $c_0(P_\Delta)$ | $\mathrm{lc}(P_\Delta)/c_0(P_\Delta)$ | $h(P_\Delta)$ / $h(P_\lambda)$ (digits) |
| :-: | :--- | :--- | --: | --: | :-: | :--- | --: |
| 3 | $(3, 4)$ | $2^{2m-4}$ (odd) | `4` | `8` | `1` | $2^2$ | `2` / `2` |
| 4 | $(4, 5)$ | $2^{2m-4} - 2^{m-3}$ (even) | `14` | `28` | `1` | $2^{14}$ | `6` / `6` |
| 5 | $(5, 6)$ | $2^{2m-4}$ (odd) | `64` | `128` | `1` | $2^{40}$ | `30` / `29` |
| 6 | $(6, 7)$ | $2^{2m-4} - 2^{m-3}$ (even) | `248` | `496` | `1` | $2^{184}$ | `119` / `113` |
| 7 | $(7, 8)$ | $2^{2m-4}$ (odd) | `1,024` | `2,048` | `1` | $2^{672}$ | `483` / `460` |
| 8 | $(8, 9)$ | $2^{2m-4} - 2^{m-3}$ (even) | `4,064` | `8,128` | `1` | $2^{2784}$ | `1,937` / `1,837` |
| 9 | $(9, 10)$ | $2^{2m-4}$ (odd) | `16,384` | `32,768` | `1` | $2^{10880}$ | `7,777` / `7,378` |
| 10 | $(10, 11)$ | $2^{2m-4} - 2^{m-3}$ (even) | `65,408` | `130,816` | `1` | $2^{43904}$ | `31,136` / `29,528` |
| 11 | $(11, 12)$ | $2^{2m-4}$ (odd) | `262,144` | `524,288` | `1` | $2^{174592}$ | `124,639` / `118,141` |
| 12 | $(12, 13)$* | $2^{2m-4} - 2^{m-3}$ (even) | `1,048,064` | `2,096,128` | $2^{\ge 0}$ | $2^{699904}$ | *(uncond. mod-$p$ DDF; no full CRT)* |

*\*For `(12, 13)`, the all-$m$ resultant theorem proves $\deg_D R_{12}(D) = 1{,}048{,}064$ and $\mathrm{lc}(R_{12})/R_{12}(0) = 2^{699904}$; the audited `6 + 3` MITM evaluator in `codim1_1213_worker.c` recovers $R_{12}(D) \bmod p$ alias-free; and 3-prime FLINT DDF (`p = 5000263, 5000299, 5000087`) collapses the subset-sum intersection to `{0, 1,048,064}`, unconditionally proving $\mathbb{Q}$-irreducibility of $R_{12}(D)$ and $\deg P_\Delta = \deg P_\lambda = 1{,}048{,}064$.*

* **Leading-coefficient exponent law:** Proven unconditionally for all $m \ge 3$ as $\mathrm{lc}(R_m)/R_m(0) = 2^{e_m}$ with $e_{2k+1} = 2^{2k-1}(4^k - 1)/3$ and $e_{2k} = 2^{2k-3}(4^k + 5)/3$; height scales linearly at $h(P_\Delta)/\deg \approx 0.475\text{--}0.476$ and $h(P_\lambda)/\deg \approx 0.451$ through $m = 11$.
* **Quadratic field-split & Galois structure ($\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ with $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$):**
  * By the all-$m$ resultant theorem, $\mathbb{Q}$-irreducibility of $R_m(D)$ immediately forces $s^* = \sqrt{2} M^* \in \mathbb{Q}(\lambda^*)$, hence $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ unconditionally through $m = 12$ — explaining the exact $p \bmod 8$ Legendre dichotomy observed across `(8, 9)`–`(12, 13)` (`0` sq / `9` nonsq for $p \equiv 3, 5 \pmod 8$ and `7` sq / `0` nonsq for $p \equiv 7 \pmod 8$ across 18 primes at `(12, 13)`).
  * Modular factorizations of $P_\Delta \bmod p$ for $p \equiv 1, 7 \pmod 8$ produce irreducible factors of degree strictly exceeding $\frac{1}{2}\deg P_\Delta$ (e.g., `3,100 > 2,032` at $p = 7$ for `(8, 9)`; `34,489 > 32,704` at $p = 23$ and `39,197 > 32,704` at $p = 71$ for `(10, 11)`; `159,883 > 131,072` at $p = 47$ and `159,425 > 131,072` at $p = 17$ for `(11, 12)`; `676,266 > 524,032` at $p = 5000111$ for `(12, 13)`), unconditionally proving $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ and $\deg P_M = 2\deg P_\lambda$ through $m = 12$.
  * **Unconditional Dedekind–Kummer Galois/subfield theorems at `(12, 13)`:** Localizing at each odd prime ($\mathrm{lc}(P_\Delta) \in 2^{\mathbb{Z}}$), the four completed DDF spectra (`ddf_1213_proof.json`) unconditionally exclude **every** quadratic subfield (via `5000111` [`max_deg = 676,266` plus odd factors] and `5000299` [`max_deg = 689,043`, odd]), exclude **every** quartic subfield (via `5000087`'s factor of degree `337,463 > d/4 = 262,016` with $\gcd(337{,}463, 6) = 1$), and prove $\mathrm{Gal}(P_\Delta / \mathbb{Q}) \not\subset A_{1,048,064}$ (odd cycle counts $k \in \{13, 15, 17\}$ at `5000263`, `5000087`, `5000111`, so $\operatorname{disc}(P_\Delta)$ is not a rational square).
* **Sharp contrast with `BalancedStaircase(m, m-1)` (odd $m = 3, 5, 7$):** At $q = m - 1, r = 1$, $P_\Delta$ is **monic** with $\deg P_\lambda = \deg P_M = 2^{2m-3}$ (`8, 128, 2048`) — exact field collapse $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$.
* **Asymptotic decay:** $\Delta(m, m + 1) \approx 11.0425 \cdot 9^{-m}$ holds with striking precision down to $m = 25$ ($\Delta \sim 10^{-23}$).

### 4.4 Epistemic Status Audit & Remaining Proof / Tightening Targets for $(m, m + 1)$ ($m \le 12$)

Separating what is **algebraically proven** for the `Codim1Staircase(m)` curve itself from what is **geometrically proven** over $V_m(\mathbb{R}^{m+1})$ clarifies all remaining gaps and immediate upgrades for $m \le 12$:

| Aspect for $(m, m+1)$ | $m = 1, 2, 3$ | $m = 4 \dots 11$ | $m = 12$ |
| :--- | :--- | :--- | :--- |
| **Global optimality** over $V_m(\mathbb{R}^{m+1})$ | **Unconditionally proven** | **Open** (only local 100-dps sharp vertex) | **Open** (only local 100-dps sharp vertex) |
| **Local optimality** (`REGIME_A_SHARP_VERTEX`) | Proven exact | 100-dps `mpmath` certified (not interval-verified) | 100-dps `mpmath` certified (not interval-verified) |
| **Exact $\deg P_\lambda$, $\mathbb{Q}$-irred, $\deg P_M = 2\deg P_\lambda$** | **Unconditionally proven** | **Unconditionally proven** (full CRT) | **Unconditionally proven** (mod-$p$ DDF + all-$m$ thm) |
| **Exact $c_0(P_\Delta) = 1$ & $\mathrm{lc}(P_\Delta) = 2^{e_m}$** | **Unconditionally proven** | **Unconditionally proven** (full CRT) | **Open** ($\mathrm{lc}/c_0 = 2^{699,904}$ proven; $c_0 \in 2^{\mathbb{Z}_{\ge 0}}$) |
| **Exact Arb IVT root bracket** | Exact | Proven for $m = 9, 10, 11$ | **Open** (fast 1D Arb check on $c_{11}(M) = \sqrt{2}M - 1$) |
| **Full Galois group $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \cong S_{d_m}$** | Checkable / open | **Open** (not yet formally certified) | **Open** ($\not\subset A_d$, no deg-$2$/$4$ subfields; $S_d$ testable from existing DDF data) |

1. **Fundamental Geometric Gap — Global & Interval-Verified Local Optimality ($4 \le m \le 12$):**
   * *Global optimality:* Everything proven for $4 \le m \le 12$ concerns the `Codim1Staircase(m)` local optimizer, not yet global optimality over $V_m(\mathbb{R}^{m+1})$. Closing `(4, 5)` requires (a) Theorem B for $m = 4$ (eliminating *coupled* inactive rows where active rows project onto $\ker \Gamma$) and (b) closing `291` all-active canonical strata in 9D normalized $\Gamma$-space (via `msolve` + interval B&B or an SOS/Lasserre dual); $m \ge 5$ likely requires a dimension-independent dual/analytic argument.
   * *Rigorous local optimality:* Passing the 100-dps KKT multiplier $\Gamma$ and reduced critical-cone matrix $A_{\mathrm{red}}$ through outward-rounded `flint.arb` (interval Krawczyk/Newton feasibility + full-column-rank check on $A_{\mathrm{red}}$ + strict interior $|s_{ij}| < 1$ and $\mu_i > 0$ enclosures) upgrades local optimality of `(4, 5)`–`(12, 13)` from 100-dps floating-point to a computer-assisted proof (or an all-$m$ closed-form $\Gamma^* \succ 0$ proof).
2. **Two Remaining Loose Ends in the Unconditional `(12, 13)` Algebraic Proof:**
   * *Proving $c_0(P_\Delta) = 1$ (and exact $\mathrm{lc}(P_\Delta) = 2^{e_m}$) for all $m \ge 3$:* Equivalent to proving $v_2(\mathrm{cont}(R_m)) = v_2(R_m(0))$, i.e., every $2$-adic root $\Delta \in \overline{\mathbb{Q}_2}$ of $R_m(D)$ satisfies $v_2(\Delta) \le 0$ (equivalently $v_2(s^2 - 2) \le v_2(s^2)$ for every root $s$ of $Q_m(s)$), attackable via $2$-adic Newton polygons on $G_k(x, y; s)$.
   * *Rigorous 1D Arb IVT root bracket for `(12, 13)`:* Evaluating the 11-step scalar map $g_{12}(M) := c_{11}(M) - (\sqrt{2}M - 1)$ in `flint.arb` around $M^*_{12}$ ($< 1\text{ s}$) unconditionally certifies existence, local uniqueness ($g'_{12} > 0$), and 100+ digit agreement with `cert_012_013.json` without full CRT.
3. **High-Payoff Tighter Results Within Immediate Reach ($m \le 12$):**
   * *Primitivity & full symmetric Galois group $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \cong S_{d_m}$ and $\mathrm{Gal}(P_M/\mathbb{Q}) \cong S_{d_m} \times C_2$:* Because `5000087`, `5000111`, and `5000299` each have a degree-$1$ irreducible factor, any proper subfield of $\mathbb{Q}(\lambda^*)$ of index $b \mid d_{12}$ (`38` proper nontrivial divisors of $d_{12} = 2^9 \cdot 23 \cdot 89$) must have $b - 1$ appear as a subset sum of the remaining factor degrees in all three primes simultaneously. Once primitivity is certified, Jordan's Theorem upgrades $\mathrm{Gal}(P_\Delta/\mathbb{Q})$ to $S_{d_m}$ as soon as any prime contains an isolated prime cycle length $q \le d_m - 3$ dividing no other cycle length in that prime (e.g., testing `47` in `5000087` or `157` in `5000263`), since $\mathrm{Gal} \not\subset A_{d_m}$ is already proven. Moreover, for $S_d$ ($d \ge 5$), $\widetilde{\mathbb{Q}(\lambda^*)}$ has unique quadratic subfield $\mathbb{Q}(\sqrt{\operatorname{disc}(P_\Delta)})$; because `p = 5000263 ≡ 7 (mod 8)` splits in $\mathbb{Q}(\sqrt{2})$ yet has odd Frobenius parity (`13` cycles), $\mathbb{Q}(\sqrt{2}) \not\subset \widetilde{\mathbb{Q}(\lambda^*)}$ follows immediately, giving $\mathrm{Gal}(P_M/\mathbb{Q}) \cong S_{d_{12}} \times C_2$. The same test applies across $m = 3 \dots 11$.
   * *Real-root counts & signature ($m = 3 \dots 11$):* Sturm/FLINT real-root enumeration of $P_\Delta(m, m+1)$ to determine how many of the $d_m$ roots are real and whether $\Delta^*$ is unique in $(0, 1)$.
   * *All-$m$ $9^{-m}$ asymptotics & Regime A sharpness:* At $M = 1$, the step map collapses to $c_{k+1} = \frac{c_k(3 - c_k^2)}{1 + c_k^2}$ (repelling fixed point $c = 0$, multiplier $3$), enabling a rigorous proof of $9^m \Delta(m, m+1) \to C \approx 11.042549\dots$ via Königs/Poincaré linearization $\Psi(3z) = f(\Psi(z))$ with explicit error bounds, alongside an analytic all-$m$ proof of $\Gamma^* \succ 0$ and $\mathcal{C}(U^*) = \{0\}$.

---

## 5. Open Theoretical Targets (Agenda for the `Theory` Chat)

The following six problems connect the completed $m \le 3$ theory directly to the earlier `Theory` chat threads and the $m \ge 4$ discoveries:

1. **Rational Scale-Invariance ($f(d m_0, d n_0) = f(m_0, n_0)$) — Flagship Case $\lambda^*(4, 6) = \frac{9}{8}$:**
   * *Existing `Theory` threads:* Dual SDP / LMI tensorization ($\Lambda = \frac{1}{d}(I_d \otimes \Lambda_0)$), Naimark frame compression, Palais symmetric criticality, and Banach $\ell_2 \to \ell_1$ tensorization.
   * *New leverage:* We now have the **Exact Global Frame Identity** and exact Theorem 1 multipliers ($\Gamma = \operatorname{diag}(\frac{3}{4}, \frac{1}{4})$ for $(2, 3)$). Can the Global Frame Identity or a lifted SOS/SDP dual prove $\lambda^*(4, 6) \le \frac{9}{8}$ directly without enumerating $m = 4$ strata?
2. **Universal Theorem B for $m \ge 4$ ($|\mathcal{J}| = 0$ at Every Global Optimizer):**
   * Theorem A gives $|\mathcal{J}| \le m - 1$ and Obstruction 1 rules out block-decoupled inactive rows whenever $\lambda \ge 1$. What general argument eliminates *coupled* inactive rows (rank-deficient $\Gamma$ with active rows projecting non-trivially onto $\ker \Gamma$) for $m = 4$ or all $m$?
3. **Why Are All Observed Global/Local Optima Regime A Sharp Vertices ($\mathcal{C}(U^*) = \{0\}$)?**
   * Is there a structural theorem (via the Global Frame Identity, $\Gamma$-signature, or polyhedral extreme-point counting on $B_1^m$) proving that global optimizers of $\lambda(m, n)$ must be first-order sharp vertices, or constructing a Regime B global counterexample?
4. **Why the $m = 3$ Global Proof Recipe Breaks at $m = 4$ — and Alternatives:**
   * At $m = 4$, normalized $\Gamma$-space jumps from 5D to 9D, mixed row types touching a column jump to 26, $r = 1$ crystallization delays to $n = 21$ (vs. $n = 10$ at $m = 3$), and stratum counts explode. Proving $(4, 5)$ or $(4, 6)$ globally likely requires either (a) a low-degree Lasserre/SOS dual certificate built directly on the cross-polytope frame formulation, or (b) sharper analytic rank/defect bounds before branching.
5. **Remaining `Codim1Staircase` Algebraic, Galois & Asymptotic Problems (Building on `Docs/codim1_staircase_degree_proof.tex` & Section 4.4):**
   * Now that exact resultant degree $d_m$, $\mathrm{lc}(R_m)/R_m(0) = 2^{e_m}$, and $\mathbb{Q}(M^*) = \mathbb{Q}(\lambda^*, \sqrt{2})$ (modulo irreducibility) are proven for all $m \ge 3$, the remaining open targets are: (i) prove $c_0(P_\Delta) = 1$ via $2$-adic Newton polygons on $G_k(x, y; s)$ and $\mathbb{Q}$-irreducibility of $R_m(D)$ for all $m \ge 3$ (proven through $m = 12$), (ii) certify full primitivity and $\mathrm{Gal}(P_\Delta/\mathbb{Q}) \cong S_{d_m}$ / $\mathrm{Gal}(P_M/\mathbb{Q}) \cong S_{d_m} \times C_2$ for $m = 3 \dots 12$ via subset-sum block exclusion + Jordan $q$-cycles, (iii) add rigorous `flint.arb` IVT root bracketing for `(12, 13)` and interval-verified Regime A local optimality for $4 \le m \le 12$, (iv) explain why $\mathbb{Q}(\sqrt{2}) \not\subset \mathbb{Q}(\lambda^*)$ on `Codim1Staircase` while $\mathbb{Q}(M) = \mathbb{Q}(\lambda)$ collapses on odd `BalancedStaircase`, and (v) prove $9^m \Delta(m, m+1) \to C \approx 11.042549\dots$ via Königs linearization of $c_{k+1} = \frac{c_k(3-c_k^2)}{1+c_k^2}$ alongside an all-$m$ $\Gamma^* \succ 0$ sharpness proof.
6. **General Peeling & Bridge-Tree Crystallization Theorem:**
   * Extend Milestone 1 (peeling finiteness for $q \ge q_0(m)$) from $m = 3$ to arbitrary $m$, and prove whether every crystallized optimum ($q \ge q_{\mathrm{cryst}}(m, r)$) is necessarily supported on pure rows plus weight-2 bridge rows forming a tree (or forest) on the $m$ columns.

---

## Appendix: Compute Fleet & Living Documentation Reference

Computational infrastructure specifications, host-specific guardrails (MacBook Pro, `spencer`, `ravioli`, and `tjl-pi-pharm`), SSH connectivity topology, and the two-tier Living State + Rolling Session Log continuity workflow are maintained in **`Docs/rupert_compute_fleet.md`** and **`Docs/session_log_2026_12.md`**.

---

<!-- JAN_1_2027_R45_GLOBAL_UPDATE -->
## Update (January 1, 2027) — Unconditional Codimension-1 Theory & Global Proof of `(4, 5)`

* **All-$m$ Codimension-1 All-Activity & Structure (All $m \ge 2$):** Every global minimizer of $(m, m+1)$ is all-active ($|\mathcal{J}| = 0$) without KKT assumptions; every $U \in V_m(\mathbb{R}^{m+1})$ with $F(U) < 1$ has a unique twin column ($S = w_{t_1}^2 + w_{t_2}^2 > 2 - \sqrt{2}$), at least two full-support rows, acyclic zero-graph $G_\pi$ (zero-edge contraction $\Phi(i) < \frac{1}{2}\Phi(j)$ explaining Hessenberg emergence), twin-opposite dominant signs, and universal cross-term sign locks $u_{i,\pi(i)} u_{j,\pi(i)} + u_{i,\pi(j)} u_{j,\pi(j)} < 0$.
* **Unconditional Global Optimality of `(4, 5)` (`Docs/rupert_45_global_proof.{tex,pdf}`):** All `5,795` competing canonical all-active sign strata (`5,703` cascade + `92` post-cascade) are eliminated unconditionally in 96-bit `flint.arb` arithmetic, establishing `Codim1Staircase(4)` ($\deg P_\lambda = 14$, $\deg P_M = 28$) as the unique global optimum of $(4, 5)$ up to $B_5 \times B_4$ symmetry (`Global/rupert_004_005/`).
* **Three General Higher-$m$ Certification Methods:**
  1. *Lifted Doubly Nonnegative (`B&B-DNN`) + 96-bit `flint.arb` Cholesky Dual Verification* (zero float64 solver trust; rational quadratic Codimension-1 cuts).
  2. *Exact Taylor-Free Coupled Sharp-Minimum Forbidden Ball* (coupling $\|D\|_F$ and $\|D\|_{\Gamma^*}$ via $L_{qF} \le 7.20191$ and $L_{qGF} \le 5.93340$ without $\Gamma^{*-1/2}$ blowup, proving $0 < \|U - U^*\|_F \le 0.0440$ universally).
  3. *Split-Linearity Global Uniqueness ($c_T \le 11.31308$) + Fold-Free Krawczyk Interval-Newton Annulus Closure* (at $R_F = 0.08$ on the final 10 low-DOF strata and fold-free $R_F = 0.065$ on Stratum #2 $S_2$, with exact rational Gram-matrix `L_local` pruning and witnessed $S_5 \times B_4$ / $S_3$ / $C_2$ orbit reductions).

---

<!-- JAN_1_2027_HALF_INTEGER_UPDATE -->
## Addendum (January 1, 2027) — Half-Integer Rational Scale-Invariance & Universal Single-Column Triangle Bound

* **Universal Single-Column Triangle Upper Bound (`Docs/half_integer_scale_invariance_proof.{tex,pdf}`, Theorem 3.1):** For every $2 \le m < n$ ($n = mq + r$, $\alpha = r/m$, $\beta = \min(\alpha, 1-\alpha)$), proportional slack allocation ($u_i = s_i^2$, $t_{i,c} = A_{i,c}/s_i$) and column-wise projection of the orthogonality-triangle inequality ($2p_{i,c} \le \sum_j p_{j,c}$) prove $\lambda^*(m, mq+r) \le q + \alpha - \beta(1 - \beta/2)$ with zero assumptions and zero computer assistance.
* **Half-Integer Rational Scale-Invariance & Uniqueness (Theorem 3.2):** At $\alpha = 1/2$, $\lambda^*(2d, (2q+1)d) = q + 1/8 = \lambda^*(2, 2q+1)$ for all $d, q \ge 1$; equality forces all-activity ($|\mathcal{J}| = 0$) and Type-A/Type-B column multisets $\{1^{(q)}, 1/4, 1/4\}$ or $\{1^{(q-1)}, 3/4, 3/4\}$, while pigeonhole sign-orthogonality eliminates $\{1/4, 1/4, 1/4, 1/4\}$ rows and proves uniqueness of $U^*(2, 2q+1)^{\oplus d}$ up to $B_n \times B_m$. This completely resolves all $(4, 2\nu)$ (including `(4, 6)`) and upgrades `95` non-divisible $m \ge 4$ pairs in $m \le 25,\; n \le 100$.
* **Next Multi-Column Lead:** Adversarial testing on `spencer` showed the coupled multi-column sign-free triangle relaxation $\lambda_{\mathrm{tri}}$ is empirically tight to 8 decimal places on `(4, 7)`, `(4, 11)`, `(5, 9)`, and `(6, 11)` (all-$m$ Hub-Star $K_{1,m-1}$ for $m \ge 4$), whereas odd $p = 3$ multiples like `(3, 5)` and `(6, 10)` require an extra 3-sign parity obstruction.

---

<!-- JAN_2_2027_HUBSTAR_W2_UPDATE -->
## Addendum (January 2, 2027) — All-$m$, All-$q$ Weight-$\le 2$ Hub-Star Proof & Arbitrary-Weight Barrier Map

* **Closed for All $m \ge 2,\; q \ge 1$ over Weight-$\le 2$ Matrices (`Docs/hubstar_weight2_all_m_q_proof.{tex,pdf}`):** Completely elementary, computer-free proof of $\lambda \le q + (m-1)/(\sqrt{m}+\sqrt{2})^2$ and uniqueness of $K_{1,m-1}$ over all weight-$\le 2$ matrices satisfying pairwise orthogonality-triangle (zero symmetry, all-activity, or sign-stratum assumptions), resolving Open Target #6 for all $r = m - 1$ bridge crystals via single induction on $m$ from $m = 1$ using Edge Compression (Theorem 3.1 + 3-line No-Big-Entry Lemma), Monotone Cycle Breaking ($c_0'(t) = 4 x_0(1 - P(x)) > 0$), Disconnected Forest Elimination & Tree Balancing, and Canonical Tree Orientation ($p_w + \operatorname{outdeg}(w) = q \implies D \ge 4(m-1)x_0(1-x_0)$).
* **Arbitrary-Weight Pairwise-Triangle Map ($m \ge 4$):**
  * Confirmed $\lambda_{\mathrm{tri}}(m, mq+m-1) = \lambda_{\mathrm{HS}}(m, q)$ to `1e-8` across $m = 4, 5, 6, 7, 8, 10, 12, 16$ and $q = 1, 2, 3$ (crossing $\Delta_{\mathrm{HS}} = 1/2$ at $m = 15$), while single-column triangle, all-cuts subset triangle, smooth quartic $\sum A_{i,a}^2 A_{i,b}^2 \le \frac{1}{2} G_{ab}^2$, and degree-2 sign-free lifted DNN without discrete splitting all fail at some $(m, q)$.
  * Identified the exact universal runner-up crossover $L_{\mathrm{cross}} = 11 - 6\sqrt{2} - 4\sqrt{10 - 7\sqrt{2}} \approx 1.24661728$ where Hub-Star overtakes Fake-$(3, 5)$ (explaining $m = 3$ vs. $m \ge 4$), and mapped real-Stiefel `(4, 7)` (`21,124` canonical strata; Path $P_4$ runner-up at `1.220703`, gap `+0.0367`).
  * **Zero-Assumption $r = 2$ Master Spoke Reduction:** Column merging preserves pairwise triangle for arbitrary weights and reduces the 3-column merged Hub-Star inequality $L_0 - (2k+1) \le f(L_1) + f(L_2)$ (all $k \ge 1$, arbitrary $N$, inactive rows allowed) to $\mathcal{M}_1(h, a, b) \ge 0$ on $[L_{\mathrm{cross}}, 2]^2$. Big-entry splitting $(k_a, k_b)$ closes $k_a = 0$ ($\ge 3 - 2\sqrt{2}$) and $k_a + k_b \ge 5$ ($\ge 1/6$) algebraically without triangle, and reduces $(1,1), (1,2), (1,3), (2,2)$ via a unified 5-term Type-S LP (plus $\Pi(S, A)$ and 1–2 row extraction) to finite 10D--14D bounds verified nonnegative on $[L_{\mathrm{cross}}, 2]^2$. For $r \ge 3$, row-count-free decoupling fails via self-contained Hub-Star sub-blocks inside $B$, while the symmetric Unbalanced Hub-Star Inequality ($L_{\min} - 1 \le \sum_{c \ne \arg\min} f(L_c)$ on $n = 2m - 1$) holds with `0` violations across $m = 4, 5, 6$.
