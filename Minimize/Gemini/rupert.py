import argparse
import time
import numpy as np
from scipy.linalg import solve


class RiemannianLocalOptimizer:
    """Computes a local minimum of mu(m, n) = min max_i ||M_{i, 1:m}||_1

    over M in O(n) using Riemannian gradient descent with Cayley retraction
    and adaptive continuation.
    """

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m

    def exact_row_sums(self, M: np.ndarray) -> np.ndarray:
        return np.sum(np.abs(M[:, : self.m]), axis=1)

    def exact_cost(self, M: np.ndarray) -> float:
        return float(np.max(self.exact_row_sums(M)))

    def smoothed_eval(self, M: np.ndarray, beta: float, eps: float):
        M_sub = M[:, : self.m]
        abs_s = np.sqrt(M_sub**2 + eps**2)
        r = np.sum(abs_s, axis=1)

        # Log-Sum-Exp for numerical stability
        max_r = np.max(r)
        shift_r = r - max_r
        exp_shift = np.exp(beta * shift_r)
        sum_exp = np.sum(exp_shift)
        f_val = max_r + np.log(sum_exp) / beta

        # Softmax weights
        w = exp_shift / sum_exp

        # Euclidean gradient
        G = np.zeros((self.n, self.n), dtype=np.float64)
        G[:, : self.m] = w[:, None] * (M_sub / abs_s)

        return f_val, G

    def cayley_retraction(
        self, M: np.ndarray, Omega: np.ndarray, alpha: float
    ) -> np.ndarray:
        """Retraction on O(n): M_next = M * (I + W)^(-1) * (I - W), where W = (alpha/2) * Omega"""
        W = (0.5 * alpha) * Omega
        I = np.eye(self.n)
        return M @ solve(I + W, I - W)

    def solve_kkt_stationarity(self, M: np.ndarray, tol: float = 1e-5):
        r = self.exact_row_sums(M)
        max_r = np.max(r)
        active_indices = np.where(r >= max_r - tol)[0]
        return active_indices, max_r

    def optimize(
        self,
        M0: np.ndarray,
        max_stages: int = 5,
        inner_iters: int = 2000,
        grad_tol: float = 1e-8,
    ) -> dict:
        # Project initial matrix to O(n) via QR decomposition
        Q, R = np.linalg.qr(M0)
        M = Q @ np.diag(np.sign(np.diag(R)))

        betas = np.logspace(1.5, 5.0, max_stages)
        epss = np.logspace(-2.0, -9.0, max_stages)

        grad_norm = 0.0
        for stage, (beta, eps) in enumerate(zip(betas, epss)):
            alpha = 1.0
            for _ in range(inner_iters):
                f_val, G = self.smoothed_eval(M, beta, eps)

                # Skew-symmetric Lie algebra element Omega = M^T G - G^T M
                MtG = M.T @ G
                Omega = 0.5 * (MtG - MtG.T)

                grad_norm = np.linalg.norm(Omega, "fro")
                if grad_norm < grad_tol and stage == max_stages - 1:
                    break

                # Armijo line search along Cayley curve
                c1 = 1e-4
                step_size = alpha
                descent = -(grad_norm**2)

                while step_size > 1e-14:
                    M_trial = self.cayley_retraction(M, Omega, step_size)
                    f_trial, _ = self.smoothed_eval(M_trial, beta, eps)
                    if f_trial <= f_val + c1 * step_size * descent:
                        M = M_trial
                        alpha = min(step_size * 1.2, 1.0)
                        break
                    step_size *= 0.5
                else:
                    break

        mu_val = self.exact_cost(M)
        l_val = 1.0 / mu_val if mu_val > 0 else np.inf
        active_idx, _ = self.solve_kkt_stationarity(M)

        return {
            "M_optimal": M,
            "mu": mu_val,
            "l": l_val,
            "active_rows": active_idx,
            "num_active_rows": len(active_idx),
            "riemannian_grad_norm": grad_norm,
        }


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Compute local minimum of mu(m, n) and maximum of l(m, n) over O(n)."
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
        help="Random seed for reproducibility (default: derived from current time.time())",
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
    np.set_printoptions(precision=8, suppress=True, linewidth=120)

    print(f"Parameters : m = {args.m}, n = {args.n}")
    print(f"Random Seed: {seed} (from {seed_source})")
    print("-" * 50)

    # Initialize random starting matrix in O(n)
    X = np.random.randn(args.n, args.n)
    Q, R = np.linalg.qr(X)
    Q0 = Q @ np.diag(np.sign(np.diag(R)))

    print("Initial Orthogonal Matrix Q0:")
    print(Q0)
    print("-" * 50)

    optimizer = RiemannianLocalOptimizer(n=args.n, m=args.m)
    result = optimizer.optimize(Q0)

    print("Final Optimized Orthogonal Matrix M:")
    print(result["M_optimal"])
    print("-" * 50)

    row_l1s = optimizer.exact_row_sums(result["M_optimal"])
    print("Row L1 sums across first m columns:")
    print(row_l1s)
    print("-" * 50)

    print(f"mu({args.m}, {args.n}) (min max row L1) : {result['mu']:.15f}")
    print(f"l({args.m}, {args.n})  (1 / mu)            : {result['l']:.15f}")
    print(f"1 / l^2 - 1                        : {(result['mu']**2) - 1.0:.15e}")
    print(f"Active Rows Count                  : {result['num_active_rows']} / {args.n}")
    print(f"Riemannian Gradient Norm           : {result['riemannian_grad_norm']:.3e}")