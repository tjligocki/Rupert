import argparse
import time
import numpy as np
from scipy.linalg import expm, qr, solve


class HybridRiemannianOptimizer:
    """Two-stage Riemannian optimizer on O(n) / St(m, n):

    - Stage 1: Continuation-smoothed Riemannian gradient descent to locate the
    basin.
    - Stage 2: Exact Active-Set Riemannian Newton-Raphson to achieve full
    machine precision (14-16 digits).
    """

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m

        # Active non-gauge pairs in so(n) that affect the first m columns
        # (Excludes rotations purely among the null columns m < p < q <= n)
        self.active_pairs = []
        for p in range(n):
            for q in range(p + 1, n):
                if p < m:  # At least one index is within the first m columns
                    self.active_pairs.append((p, q))
        self.d_st = len(self.active_pairs)

    def exact_row_sums(self, M: np.ndarray) -> np.ndarray:
        return np.sum(np.abs(M[:, : self.m]), axis=1)

    def exact_cost(self, M: np.ndarray) -> float:
        return float(np.max(self.exact_row_sums(M)))

    # -------------------------------------------------------------
    # Stage 1: Smoothed First-Order Continuation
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

    def run_stage1_continuation(
        self, M0: np.ndarray, max_stages: int = 4, inner_iters: int = 1500
    ) -> tuple[np.ndarray, np.ndarray]:
        Q, R = qr(M0)
        M = Q @ np.diag(np.sign(np.diag(R)))

        betas = np.logspace(1.5, 3.5, max_stages)
        epss = np.logspace(-2.0, -5.0, max_stages)

        w = np.ones(self.n) / self.n
        for stage, (beta, eps) in enumerate(zip(betas, epss)):
            alpha = 1.0
            for _ in range(inner_iters):
                f_val, G, w = self._smoothed_eval(M, beta, eps)
                MtG = M.T @ G
                Omega = 0.5 * (MtG - MtG.T)
                grad_norm = np.linalg.norm(Omega, "fro")

                if grad_norm < 1e-6 and stage == max_stages - 1:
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

        return M, w

    # -------------------------------------------------------------
    # Stage 2: Exact Riemannian Newton-Raphson Refiner
    # -------------------------------------------------------------
    def run_stage2_newton(
        self,
        M_init: np.ndarray,
        w_init: np.ndarray,
        max_iters: int = 25,
        tol: float = 1e-13,
        zero_thresh: float = 1e-5,
    ) -> tuple[np.ndarray, float, np.ndarray, float]:
        M = M_init.copy()
        w = w_init.copy()

        # Fix subgradient signs (zeroing out entries that collapse to zero)
        S = np.zeros((self.n, self.m), dtype=np.float64)
        for i in range(self.n):
            for j in range(self.m):
                if abs(M[i, j]) > zero_thresh:
                    S[i, j] = np.sign(M[i, j])

        S_full = np.zeros((self.n, self.n), dtype=np.float64)
        S_full[:, : self.m] = S

        mu = float(np.mean(np.sum(S * M[:, : self.m], axis=1)))
        total_dim = self.d_st + self.n + 1
        res_norm = 1.0

        for it in range(max_iters):
            # 1. Evaluate Residuals
            # R1: Row sum equality (n equations)
            R1 = np.sum(S * M[:, : self.m], axis=1) - mu

            # R2: Riemannian Stationarity / Symmetry (d_st equations)
            Mt_diagW_S = M.T @ (w[:, None] * S_full)
            R2 = np.zeros(self.d_st, dtype=np.float64)
            for idx, (a, b) in enumerate(self.active_pairs):
                if b < self.m:
                    R2[idx] = Mt_diagW_S[a, b] - Mt_diagW_S[b, a]
                else:
                    R2[idx] = Mt_diagW_S[b, a]

            # R3: Weight normalization (1 equation)
            R3 = np.array([np.sum(w) - 1.0])

            F = np.concatenate([R1, R2, R3])
            res_norm = float(np.linalg.norm(F))
            if res_norm < tol:
                break

            # 2. Build Exact Jacobian Matrix
            J = np.zeros((total_dim, total_dim), dtype=np.float64)

            # Block 1: d(R1) / d(omega), d(R1) / d(w), d(R1) / d(mu)
            for i in range(self.n):
                for col_idx, (p, q) in enumerate(self.active_pairs):
                    val = 0.0
                    if q < self.m:
                        val += S[i, q] * M[i, p]
                    if p < self.m:
                        val -= S[i, p] * M[i, q]
                    J[i, col_idx] = val
                J[i, self.d_st + self.n] = -1.0  # d(R1)/d(mu)

            # Block 2: d(R2) / d(omega), d(R2) / d(w), d(R2) / d(mu)
            row_offset = self.n
            for idx, (a, b) in enumerate(self.active_pairs):
                eq_row = row_offset + idx
                # d(R2) / d(w_i)
                for i in range(self.n):
                    if b < self.m:
                        J[eq_row, self.d_st + i] = (
                            M[i, a] * S_full[i, b] - M[i, b] * S_full[i, a]
                        )
                    else:
                        J[eq_row, self.d_st + i] = M[i, b] * S_full[i, a]

                # d(R2) / d(omega_pq)
                for col_idx, (p, q) in enumerate(self.active_pairs):
                    val = 0.0
                    for i in range(self.n):
                        if b < self.m:
                            term1 = (
                                (M[i, p] if q == a else 0.0)
                                - (M[i, q] if p == a else 0.0)
                            ) * S_full[i, b]
                            term2 = (
                                (M[i, p] if q == b else 0.0)
                                - (M[i, q] if p == b else 0.0)
                            ) * S_full[i, a]
                            val += w[i] * (term1 - term2)
                        else:
                            term = (
                                (M[i, p] if q == b else 0.0)
                                - (M[i, q] if p == b else 0.0)
                            ) * S_full[i, a]
                            val += w[i] * term
                    J[eq_row, col_idx] = val

            # Block 3: d(R3) / d(w)
            J[self.n + self.d_st, self.d_st : self.d_st + self.n] = 1.0

            # 3. Solve Linear System
            try:
                delta = solve(J, -F)
            except np.linalg.LinAlgError:
                delta, _, _, _ = np.linalg.lstsq(J, -F, rcond=1e-14)

            d_omega = delta[: self.d_st]
            d_w = delta[self.d_st : self.d_st + self.n]
            d_mu = delta[self.d_st + self.n]

            # 4. Retraction on O(n) via Matrix Exponential
            Omega = np.zeros((self.n, self.n), dtype=np.float64)
            for (p, q), val in zip(self.active_pairs, d_omega):
                Omega[p, q] = val
                Omega[q, p] = -val

            M = M @ expm(Omega)
            w = w + d_w
            mu = mu + d_mu

        # Exact re-orthonormalization cleanup to machine precision
        Q, R = qr(M)
        M = Q @ np.diag(np.sign(np.diag(R)))
        mu = self.exact_cost(M)

        return M, mu, w, res_norm

    def optimize(self, M0: np.ndarray) -> dict:
        M_s1, w_s1 = self.run_stage1_continuation(M0)
        M_opt, mu_opt, w_opt, res = self.run_stage2_newton(M_s1, w_s1)
        l_opt = 1.0 / mu_opt if mu_opt > 0 else np.inf

        row_sums = self.exact_row_sums(M_opt)
        active_rows = np.where(row_sums >= mu_opt - 1e-10)[0]

        return {
            "M_optimal": M_opt,
            "mu": mu_opt,
            "l": l_opt,
            "row_sums": row_sums,
            "active_rows": active_rows,
            "newton_residual": res,
            "weights": w_opt,
        }


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Two-stage high-precision optimizer for mu(m, n) and l(m, n) on O(n)."
    )
    parser.add_argument(
        "-m", type=int, required=True, help="Number of active columns (m)"
    )
    parser.add_argument(
        "-n", type=int, required=True, help="Matrix dimension (n)"
    )
    parser.add_argument(
        "-s",
        "--seed",
        type=int,
        default=None,
        help="Random seed (default: derived from current time.time())",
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

    print(f"Parameters : m = {args.m}, n = {args.n}")
    print(f"Random Seed: {seed} (from {seed_source})")
    print("-" * 65)

    X = np.random.randn(args.n, args.n)
    Q, R = qr(X)
    Q0 = Q @ np.diag(np.sign(np.diag(R)))

    print("Initial Orthogonal Matrix Q0:")
    print(Q0)
    print("-" * 65)

    optimizer = HybridRiemannianOptimizer(n=args.n, m=args.m)
    result = optimizer.optimize(Q0)

    print("Final High-Precision Orthogonal Matrix M:")
    print(result["M_optimal"])
    print("-" * 65)

    print("Row L1 sums across first m columns:")
    print(result["row_sums"])
    print("-" * 65)

    mu_val = result["mu"]
    l_val = result["l"]
    deficit_1 = l_val - 1.0
    deficit_2 = (mu_val**2) - 1.0

    print(f"mu({args.m}, {args.n}) (exact min max row L1) : {mu_val:.16f}")
    print(f"l({args.m}, {args.n})  (1 / mu)                 : {l_val:.16f}")
    print(f"1 / l(m,n)^2 - 1 (Deficit)             : {deficit_2:.16e}")
    print(
        f"Active Rows Count                       : {len(result['active_rows'])} / {args.n}"
    )
    print(
        f"Stage 2 Newton Residual                 : {result['newton_residual']:.3e}"
    )