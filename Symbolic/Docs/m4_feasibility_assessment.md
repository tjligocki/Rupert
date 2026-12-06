# Feasibility Assessment: Can $m = 4$ Be Solved Rigorously Like $m = 3$ (Zero A Priori Assumptions)?

## Short Verdict

* **Replicating the exact $m = 3$ hybrid recipe verbatim for *all* $n \ge 4$:** **No** — three distinct combinatorial/dimensional walls (9D $\Gamma$-space, millions of residual cores, and a delayed $r = 1$ crystallization onset around $q \ge 5$, i.e. $n \ge 21$) prevent brute-force stratum enumeration plus interval branch-and-bound from closing all $n$ at $m = 4$ without a genuinely new analytic breakthrough.
* **Achieving partial rigorous milestones without a priori assumptions:** **Yes** — $r = 0$ is already proven for all $n = 4q$; Universal Theorem~B ($|\mathcal{J}| = 0$) and a finite peeling threshold ($n \ge N_0$) are plausibly provable analytically; and a rigorous global proof for $(4, 5)$ (and possibly $(4, 6)$) is realistic with a stronger solver (SDP/interval-Newton + exact `msolve`).
* **Why empirical exploration (Layer 1) is the exact right first step:** Running fast `find_opt.py` $\to$ `certify.py` sweeps across $n = 5 \dots 25$ will reveal in minutes whether $m = 4$ is all-active, where crystallization actually sets in for $r \in \{1, 2, 3\}$, and what geometric structures win—information you genuinely need before investing in an analytic $m = 4$ proof.

---

## 1. Pillar-by-Pillar Lift from $m = 3$ to $m = 4$

### What Carries Over Immediately (Zero Assumptions)

1. **Exact Trace Identity ($r = 0$, $n = 4q$):** Already proven unconditionally for all $q \ge 1$:
   $$4\lambda = \sum_{i=1}^{4q} \|\hat{u}_i\|_2^2 \le \sum_{i=1}^{4q} \|\hat{u}_i\|_1^2 \le 4q \implies \lambda^*(4, 4q) = q.$$
2. **Exact Pure-Row Peeling (Milestone 1, Lemma 1):** Identical—if any global maximizer has $\min(p_0, p_1, p_2, p_3) \ge 1$, removing one pure row per column yields $\lambda^*(4, n) = \lambda^*(4, n - 4) + 1$.
3. **Theorem C (No Duplicate Mixed Rows):** Already proven in Milestone 1 for **all** $m \ge 2, n \ge m$.
4. **Universal Dominant-Bin Partition (Milestone 1, Lemma 2):** Still works verbatim! The bins $B_k := \{i : |\hat{u}_{i,k}| > \frac{1}{2}\}$ ($k \in \{0, 1, 2, 3\}$) remain pairwise disjoint, $\hat{u}_{i,k}^2 \le \frac{1}{2}\delta(\hat{u}_i)$ still holds for $i \notin B_k$, and with $D = r - 4\Delta$ we get
   $$|B_k| \ge q + 3\Delta - \frac{r}{2}.$$
   This forces $|B_k| \ge q$ automatically for $r \in \{0, 1, 2\}$ (whenever $\Delta > 0$) and also for $r = 3$ whenever $\Delta > \frac{1}{6}$ (which holds for every $q \ge 1$ by the explicit star witness $\Delta \ge \frac{9 - 6\sqrt{2}}{2} \approx 0.2574$ below). Likewise, $p_3 = 0 \implies |M_3| \ge q + 1$ holds verbatim.
5. **Primal Moment-Fiber Finiteness (Milestone 1, Lemma 4):** *Conditional on Universal Theorem~B ($|\mathcal{J}| = 0$) for $m = 4$*, the same Fritz John moment-fiber induction caps multiplicities of $2$-, $3$-, and $4$-nonzero types at $2, 3, 4$, respectively. Because column $3$ is touched by $6$ two-nonzero, $12$ three-nonzero, and $8$ four-nonzero types ($26$ total), even purely primally we would obtain $q \le 6(2) + 12(3) + 8(4) = 80$ ($n \ge 324$ peels automatically), and generic $\operatorname{rank}(\Gamma) = 4$ (multiplicity $\le 1$) gives $q \le 25$.

---

### The Four Genuine Walls at $m = 4$

| Dimension / Metric | $m = 3$ (Solved) | $m = 4$ (Challenge) | Impact |
| :--- | :---: | :---: | :--- |
| Nonzero row sign types | $13$ | $40$ | Combinatorial explosion in stratum count |
| Mixed types touching col $m - 1$ | $8$ | $26$ | Residual core subsets jump $2^8 \to 2^{26}$ |
| Dual $\Gamma$-space dimension ($\operatorname{tr}\Gamma = 1$) | $5\mathrm{D}$ | $9\mathrm{D}$ | Curse of dimensionality in interval B&B |
| Inactive-row bound (Theorem A) | $|\mathcal{J}| \le 2$ | $|\mathcal{J}| \le 3$ | Must rule out $\operatorname{rank}(\Gamma) \in \{1, 2, 3\}$ |
| First crystallized $r = 1$ onset | $q = 3$ ($n = 10$) | Likely $q \ge 5$ ($n \ge 21$) | Finite base far exceeds full enumeration |

Specifically:

1. **Wall 1 — Universal Theorem B ($|\mathcal{J}| = 0$) Is Unproven at $m = 4$:**
   Theorem A allows $|\mathcal{J}| \in \{0, 1, 2, 3\}$, forcing us to exclude $\operatorname{rank}(\Gamma) \in \{1, 2, 3\}$ with $|\mathcal{J}| \ge 1$. While $\operatorname{rank}(\Gamma) = 1$ and $2$ are likely tractable analytically, $\operatorname{rank}(\Gamma) = 3$ with $|\mathcal{J}| = 1$ (where $\dim\ker(\Gamma) = 1$) is much more delicate—especially at $r = 1$ where the optimal surplus $\lambda^* - q$ is tiny ($0.00168$ at $(4, 5)$, nearly $9\times$ smaller than at $(3, 4)$).
2. **Wall 2 — Exponential Blowup of the Finite Base:**
   At $m = 3$, $(3, 4)$ had $13$ all-active strata and $(3, 14)$ had $249{,}057$ strata ($3.75\text{ h}$). At $m = 4$, $(4, 5)$ *already* has $291$ all-active strata ($5{,}796$ with $|\mathcal{J}| \le 3$). By the time $n$ reaches $13$–$21$ (where $r = 1$ crystallization likely begins), unrestricted canonical all-active strata number in the billions or trillions—completely unreachable by full `enum_strata.py`.
3. **Wall 3 — 9D Dual Space Breaks Naive Path A Branch-and-Bound:**
   In $5\mathrm{D}$ $\Gamma$-space, bisecting to width $1/16$ takes $10^3$–$10^5$ boxes per stratum. In $9\mathrm{D}$ $\Gamma$-space, naive bisection suffers a $16\times$–$10^4\times$ branching blowup per depth level. Moreover, at $(4, 5)$ the tiny gap $\lambda^* - 1 \approx 0.00168$ makes separating interior optima from the $\lambda = 1$ boundary faces far tighter than at $(3, 4)$.
4. **Wall 4 — Residual Irreducible Cores Jump from $126$ to Millions:**
   At $m = 3$, capping $q \le 7$ with $8$ mixed types touching column $2$ left only $126$ residual cores modulo $B_2$. At $m = 4$, $26$ mixed types touching column $3$ leave millions of $B_3$-canonical subsets even on the generic $\operatorname{rank}(\Gamma) = 4$ stratum—plus far richer $\operatorname{rank}(\Gamma) \in \{2, 3\}$ degeneracies to eliminate analytically.

---

## 2. Analytic Benchmark Witnesses to Test Against Empirical $m = 4$ Discovery

Before running `find_opt.py` on $m = 4$, we already have four clean explicit feasible families that establish concrete lower bounds and hint at rich multi-stage transitions:

1. **$r = 0$ ($n = 4q$, $q \ge 1$) — Proven Exact:**
   $$\lambda^*(4, 4q) = q.$$
2. **$r = 2$ ($n = 4q + 2$, $q \ge 1$) — Direct-Sum $(2, 2q + 1) \oplus (2, 2q + 1)$ Witness:**
   Pure rows $(q, q - 1, q, q - 1)$ plus $4$ bridge rows $(\frac{1}{4}, \pm\frac{3}{4}, 0, 0)$ and $(0, 0, \frac{1}{4}, \pm\frac{3}{4})$:
   $$\lambda(4, 4q + 2) \ge q + \frac{1}{8} = q + 0.125.$$
   *(Open empirical question: can coupled $m = 4$ rows beat $q + \frac{1}{8}$ at any $q \ge 1$, or does $r = 2$ split cleanly into two independent $m = 2$ subproblems?)*
3. **$r = 3$ ($n = 4q + 3$, $q \ge 1$) — $6$-Bridge Hub-Star Witness:**
   Pure rows $(q, q - 1, q - 1, q - 1)$ plus $6$ bridge rows $(a, \pm b, 0, 0)$, $(a, 0, \pm b, 0)$, $(a, 0, 0, \pm b)$ with $a = \frac{\sqrt{2} - 1}{2}$, $b = \frac{3 - \sqrt{2}}{2}$:
   $$\lambda(4, 4q + 3) \ge q + \frac{9 - 6\sqrt{2}}{2} \approx q + 0.2573593129 \qquad (P_\lambda(k) = 4k^2 - (8q + 36)k + (4q^2 + 36q + 9)).$$
   *(Available immediately at $(4, 7)$!)*
4. **$r = 1$ ($n = 4q + 1$) — Multi-Stage Transition Candidates:**
   * **$q = 1$ ($(4, 5)$):** Certified lower-triangular staircase gives $\lambda \approx 1.00167960$ ($\deg P_\lambda = 14$).
   * **$q \ge 3$ ($n \ge 13$) — Hadamard $4$-Nonzero Witness:** Pure rows $(q, q, q, q - 3)$ plus $4$ Hadamard-skew rows $(a, a, a, b)$, $(a, -a, -a, b)$, $(-a, a, -a, b)$, $(-a, -a, a, b)$ with $a = \frac{3 - \sqrt{7}}{8}$, $b = \frac{3\sqrt{7} - 1}{8}$:
     $$\lambda(4, 4q + 1) \ge q + 1 - \frac{3\sqrt{7}}{8} \approx q + 0.00784326.$$
   * **$q \ge 5$ ($n \ge 21$) — Inverted $6$-Bridge Hub-Star Witness:** Pure rows $(q, q, q, q - 5)$ plus $6$ bridge rows $(a, 0, 0, \pm b)$, $(0, a, 0, \pm b)$, $(0, 0, a, \pm b)$ with $a = \frac{3 - 2\sqrt{2}}{2}$, $b = \frac{2\sqrt{2} - 1}{2}$:
     $$\lambda(4, 4q + 1) \ge q + \frac{17 - 12\sqrt{2}}{2} \approx q + 0.0147186258.$$

---

## 3. Realistic Rigorous Roadmap for $m = 4$

If we want to pursue $m = 4$ rigorously *after* exploring it empirically, the highest-leverage path is:

1. **Phase 1 (Empirical Discovery & Local Certification, $n = 5 \dots 25$):** Run `find_opt.py` $\to$ `build_ideal.py` $\to$ `eliminate.py` $\to$ `certify.py` to map out the true crystallized constants $c_1, c_2, c_3$, verify whether $|\mathcal{J}| = 0$ empirically everywhere, and check whether any unexpected $3$- or $4$-nonzero structures beat the witnesses above.
2. **Phase 2 (Single-Case Global Proof of $(4, 5)$):** Attack Universal Theorem~B for $m = 4$ (cutting $(4, 5)$ from $5{,}796$ to $291$ strata), then close the $291$ all-active strata using a stronger engine than naive 9D interval B&B (e.g., exact `msolve` on vertices + SDP/SOS global upper bounds + Krawczyk/interval-Newton contraction in $B$-space).
3. **Phase 3 (New Analytic Localization for All-$n$):** Rather than enumerating millions of residual cores, solving all $n$ at $m = 4$ will require a purely analytic localization theorem showing that the defect budget $D = r - 4\Delta$ and orthogonality directly prevent $p_3 = 0$ for large $q$ (or bounding $|M_3|$ far below $26$).