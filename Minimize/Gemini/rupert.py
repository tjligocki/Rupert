import argparse
import time
import numpy as np
from scipy.linalg import expm, qr, solve


class RobustRiemannianOptimizer:

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m

        # Active rotation pairs in so(n) that rotate the first m columns
        self.active_pairs = []
        for p in range(n):
            for q in range(p + 1, n):
                if p < m:
                    self.active_pairs.append((p, q))
        self.d_st = len(self.active_pairs)

    def exact_row_sums(self, M: np.ndarray) -> np.ndarray:
        return np.sum(np.abs(M[:, : self.m]), axis=1)

    def exact_cost(self, M: np.ndarray) -> float:
        return float(np.max(self.exact_row_sums(M)))

    # -------------------------------------------------------------
    # Stage 1: Smoothed First-Order Riemannian Descent
    # -------------------------------------------------------------
    def _smoothed_eval(self, M: np.ndarray, beta: float, eps: float):
        M_sub = M[:, : self.m]
        abs_s = np.sqrt(M_sub**2 + eps**2)
        r = np.sum(abs_s, axis=1)

        max_r = np.max(r)
        shift_r = r - max_r
        exp_shift = np.exp(beta * shift_r)
        sum_exp = np.sum(exp_shift)
        f_val = max_r + np.log(sum_exp) / beta

        w = exp_shift / sum_exp
        G = np.zeros((self.n, self.n), dtype=np.float64)
        G[:, : self.m] = w[:, None] * (M_sub / abs_s)
        return f_val, G, w

    def _cayley_retraction(
        self, M: np.ndarray, Omega: np.ndarray, alpha: float
    ) -> np.ndarray:
        W = (0.5 * alpha) * Omega
        I = np.eye(self.n)
        return M @ solve(I + W, I - W)

    def stage1_descent(
        self, M0: np.ndarray, max_stages: int = 4, inner_iters: int = 1200
    ) -> tuple[np.ndarray, np.ndarray, float]:
        Q, R = qr(M0)
        M = Q @ np.diag(np.sign(np.diag(R)))

        betas = np.logspace(1.5, 3.5, max_stages)
        epss = np.logspace(-2.0, -5.0, max_stages)

        w = np.ones(self.n) / self.n
        for beta, eps in zip(betas, epss):
            alpha = 1.0
            for _ in range(inner_iters):
                f_val, G, w = self._smoothed_eval(M, beta, eps)
                MtG = M.T @ G
                Omega = 0.5 * (MtG - MtG.T)
                grad_norm = np.linalg.norm(Omega, "fro")

                if grad_norm < 1e-6:
                    break

                step_size = alpha
                descent = -(grad_norm**2)
                while step_size > 1e-14:
                    M_trial = self._cayley_retraction(M, Omega, step_size)
                    f_trial, _, _ = self._smoothed_eval(M_trial, beta, eps)
                    if f_trial <= f_val + 1e-4 * step_size * descent:
                        M = M_trial
                        alpha = min(step_size * 1.2, 1.0)
                        break
                    step_size *= 0.5
                else:
                    break

        return M, w, self.exact_cost(M)

    # -------------------------------------------------------------
    # Stage 2: Exact Damped Riemannian Newton-Raphson
    # -------------------------------------------------------------
    def _evaluate_system(
        self, M: np.ndarray, w: np.ndarray, mu: float, S_full: np.ndarray
    ):
        # 1. Row sums: R1_i = (M S^T)_{i,i} - mu
        R1 = np.sum(S_full * M, axis=1) - mu

        # 2. Stationarity: R2 = skew(M^T diag(w) S_full)
        H = M.T @ (w[:, None] * S_full)
        R2 = np.zeros(self.d_st, dtype=np.float64)
        for idx, (a, b) in enumerate(self.active_pairs):
            R2[idx] = H[a, b] - H[b, a]

        # 3. Weights normalization: R3 = sum(w) - 1
        R3 = np.array([np.sum(w) - 1.0])

        F = np.concatenate([R1, R2, R3])
        return F, H

    def stage2_newton(
        self,
        M_init: np.ndarray,
        w_init: np.ndarray,
        max_iters: int = 50,
        tol: float = 1e-13,
    ) -> tuple[np.ndarray, float, np.ndarray, float]:
        M = M_init.copy()
        w = np.maximum(w_init.copy(), 1e-4)
        w /= np.sum(w)

        # Fix discrete subgradient signs
        S_full = np.zeros((self.n, self.n), dtype=np.float64)
        for i in range(self.n):
            for j in range(self.m):
                S_full[i, j] = 1.0 if M[i, j] >= 0 else -1.0

        mu = float(np.mean(np.sum(S_full[:, : self.m] * M[:, : self.m], axis=1)))
        total_dim = self.d_st + self.n + 1

        F, H = self._evaluate_system(M, w, mu, S_full)
        res_norm = float(np.linalg.norm(F))

        for _ in range(max_iters):
            if res_norm < tol:
                break

            # Assemble Exact Analytical Jacobian
            J = np.zeros((total_dim, total_dim), dtype=np.float64)

            # Block 1: d(R1)
            for i in range(self.n):
                for col_idx, (p, q) in enumerate(self.active_pairs):
                    val = 0.0
                    if q < self.m:
                        val += S_full[i, q] * M[i, p]
                    if p < self.m:
                        val -= S_full[i, p] * M[i, q]
                    J[i, col_idx] = val
                J[i, self.d_st + self.n] = -1.0  # d(R1)/d(mu)

            # Block 2: d(R2)
            row_offset = self.n
            for idx, (a, b) in enumerate(self.active_pairs):
                eq_row = row_offset + idx

                # d(R2)/d(w_i)
                for i in range(self.n):
                    J[eq_row, self.d_st + i] = (
                        M[i, a] * S_full[i, b] - M[i, b] * S_full[i, a]
                    )

                # d(R2)/d(omega_pq) = - (delta_ap H_qb - delta_aq H_pb) + (delta_bp H_qa - delta_bq H_pa)
                for col_idx, (p, q) in enumerate(self.active_pairs):
                    val = 0.0
                    if a == p:
                        val -= H[q, b]
                    if a == q:
                        val += H[p, b]
                    if b == p:
                        val += H[q, a]
                    if b == q:
                        val -= H[p, a]
                    J[eq_row, col_idx] = val

            # Block 3: d(R3)
            J[self.n + self.d_st, self.d_st : self.d_st + self.n] = 1.0

            # Solve linear Newton step
            try:
                delta = solve(J, -F)
            except np.linalg.LinAlgError:
                delta, _, _, _ = np.linalg.lstsq(J, -F, rcond=1e-14)

            d_omega = delta[: self.d_st]
            d_w = delta[self.d_st : self.d_st + self.n]
            d_mu = delta[self.d_st + self.n]

            # Damped Line Search (Armijo on residual norm)
            step_size = 1.0
            best_res = res_norm
            best_M, best_w, best_mu = M, w, mu

            Omega_step = np.zeros((self.n, self.n), dtype=np.float64)
            for (p, q), val in zip(self.active_pairs, d_omega):
                Omega_step[p, q] = val
                Omega_step[q, p] = -val

            while step_size > 1e-6:
                M_trial = M @ expm(step_size * Omega_step)
                w_trial = w + step_size * d_w
                mu_trial = mu + step_size * d_mu

                F_trial, _ = self._evaluate_system(
                    M_trial, w_trial, mu_trial, S_full
                )
                trial_res = float(np.linalg.norm(F_trial))

                if trial_res < best_res:
                    best_res = trial_res
                    best_M = M_trial
                    best_w = w_trial
                    best_mu = mu_trial
                    break
                step_size *= 0.5

            if step_size <= 1e-6:
                # Local basin line search stalled
                break

            M, w, mu, res_norm = best_M, best_w, best_mu, best_res

        # Cleanup projection on O(n)
        Q, R = qr(M)
        M = Q @ np.diag(np.sign(np.diag(R)))
        mu = self.exact_cost(M)

        return M, mu, w, res_norm

    # -------------------------------------------------------------
    # Full Optimization with Multi-Start Basin Search
    # -------------------------------------------------------------
    def optimize_global(self, num_restarts: int = 30) -> dict:
        best_overall = None
        min_mu = float("inf")

        # Generate diversified starting seeds
        candidates = []
        for k in range(num_restarts):
            if k == 0:
                # Symmetric balanced start (Householder frame)
                u = np.ones((self.n, 1)) / np.sqrt(self.n)
                M_init = np.eye(self.n) - 2.0 * (u @ u.T)
            else:
                X = np.random.randn(self.n, self.n)
                Q, _ = qr(X)
                M_init = Q

            M_s1, w_s1, c_s1 = self.stage1_descent(M_init)
            candidates.append((c_s1, M_s1, w_s1))

        # Sort candidates and polish top candidates with Stage 2 Newton
        candidates.sort(key=lambda x: x[0])

        for _, M_s1, w_s1 in candidates[: min(8, len(candidates))]:
            M_opt, mu_opt, w_opt, res = self.stage2_newton(M_s1, w_s1)
            if mu_opt < min_mu:
                min_mu = mu_opt
                l_opt = 1.0 / mu_opt if mu_opt > 0 else np.inf
                row_sums = self.exact_row_sums(M_opt)
                active_rows = np.where(row_sums >= mu_opt - 1e-9)[0]

                best_overall = {
                    "M_optimal": M_opt,
                    "mu": mu_opt,
                    "l": l_opt,
                    "row_sums": row_sums,
                    "active_rows": active_rows,
                    "newton_residual": res,
                    "weights": w_opt,
                }

        return best_overall


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Robust multi-start solver for global minimum of mu(m, n) on O(n)."
    )
    parser.add_argument(
        "-m", type=int, required=True, help="Number of active columns (m)"
    )
    parser.add_argument(
        "-n", type=int, required=True, help="Matrix dimension (n)"
    )
    parser.add_argument(
        "-r",
        "--restarts",
        type=int,
        default=30,
        help="Number of random restarts for global basin search (default: 30)",
    )
    parser.add_argument(
        "-s",
        "--seed",
        type=int,
        default=None,
        help="Random seed (default: derived from time.time())",
    )
    return parser.parse_args()


if __name__ == "__main__":
    args = parse_arguments()

    if args.seed is None:
        seed = int(time.time() * 1000) % (2**32 - 1)
        seed_source = "time.time()"
    else:
        seed = args.seed
        seed_source = "command-line argument"

    np.random.seed(seed)
    np.set_printoptions(precision=12, suppress=True, linewidth=120)

    print(f"Parameters : m = {args.m}, n = {args.n}, restarts = {args.restarts}")
    print(f"Random Seed: {seed} (from {seed_source})")
    print("-" * 65)

    optimizer = RobustRiemannianOptimizer(n=args.n, m=args.m)
    result = optimizer.optimize_global(num_restarts=args.restarts)

    print("Final High-Precision Global Matrix M:")
    print(result["M_optimal"])
    print("-" * 65)

    print("Row L1 sums across first m columns:")
    print(result["row_sums"])
    print("-" * 65)

    mu_val = result["mu"]
    l_val = result["l"]
    deficit_2 = (1.0 / (l_val**2)) - 1.0  # (mu^2 - 1)
    inv_l2 = 1.0 / (l_val**2)

    print(f"mu({args.m}, {args.n}) (exact min max row L1) : {mu_val:.16f}")
    print(f"l({args.m}, {args.n})  (1 / mu)                 : {l_val:.16f}")
    print(f"1 / l(m,n)^2                            : {1.0/(l_val**2):.16f}")
    print(f"1 / l(m,n)^2 - 1 (Deficit)              : {deficit_2:.16e}")
    print(
        f"Active Rows Count                       : {len(result['active_rows'])} / {args.n}"
    )
    print(
        f"Stage 2 Newton Residual                 : {result['newton_residual']:.3e}"
    )