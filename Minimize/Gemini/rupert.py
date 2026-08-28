import argparse
import time
import numpy as np
from scipy.linalg import expm, qr
from scipy.optimize import linprog


class RiemannianSLPOptimizer:
    """Exact Non-Smooth Riemannian Trust-Region Solver on O(n).

    Directly minimizes mu(m, n) = max_i ||M_{i, 1:m}||_1 without any smoothing
    bias.
    """

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m

        # Indexing for skew-symmetric Lie algebra basis elements (p < q)
        self.pairs = []
        for p in range(n):
            for q in range(p + 1, n):
                self.pairs.append((p, q))
        self.num_rot = len(self.pairs)

    def exact_row_sums(self, M: np.ndarray) -> np.ndarray:
        return np.sum(np.abs(M[:, : self.m]), axis=1)

    def exact_cost(self, M: np.ndarray) -> float:
        return float(np.max(self.exact_row_sums(M)))

    def solve_trust_region_subproblem(
        self, M: np.ndarray, delta: float
    ) -> tuple[np.ndarray, float]:
        """Solves the exact linearized L1/L_inf trust-region subproblem on so(n).

        Variables: x = [mu (1), omega (num_rot), u (n * m)] Total variables K =
        1 + num_rot + n * m
        """
        n, m, num_rot = self.n, self.m, self.num_rot
        K = 1 + num_rot + n * m

        # Objective: minimize mu
        c = np.zeros(K)
        c[0] = 1.0

        # Constraints:
        # 1. (M Omega)_{ij} - u_{ij} <= -M_{ij}
        # 2. -(M Omega)_{ij} - u_{ij} <= M_{ij}
        # 3. sum_{j=1}^m u_{ij} - mu <= 0
        num_constraints = 2 * (n * m) + n
        A_ub = np.zeros((num_constraints, K))
        b_ub = np.zeros(num_constraints)

        row_cnt = 0
        for i in range(n):
            for j in range(m):
                # (M Omega)_{ij} coefficients
                u_idx = 1 + num_rot + (i * m + j)

                # Upper bound: (M Omega)_{ij} - u_{ij} <= -M_{ij}
                A_ub[row_cnt, u_idx] = -1.0
                for rot_idx, (p, q) in enumerate(self.pairs):
                    coeff = 0.0
                    if q == j:
                        coeff += M[i, p]
                    if p == j:
                        coeff -= M[i, q]
                    A_ub[row_cnt, 1 + rot_idx] = coeff
                b_ub[row_cnt] = -M[i, j]
                row_cnt += 1

                # Lower bound: -(M Omega)_{ij} - u_{ij} <= M_{ij}
                A_ub[row_cnt, u_idx] = -1.0
                for rot_idx, (p, q) in enumerate(self.pairs):
                    coeff = 0.0
                    if q == j:
                        coeff += M[i, p]
                    if p == j:
                        coeff -= M[i, q]
                    A_ub[row_cnt, 1 + rot_idx] = -coeff
                b_ub[row_cnt] = M[i, j]
                row_cnt += 1

        # Row sum constraints: sum_j u_{ij} - mu <= 0
        for i in range(n):
            A_ub[row_cnt, 0] = -1.0  # -mu
            for j in range(m):
                u_idx = 1 + num_rot + (i * m + j)
                A_ub[row_cnt, u_idx] = 1.0
            b_ub[row_cnt] = 0.0
            row_cnt += 1

        # Bounds on variables
        bounds = [(0, None)]  # mu >= 0
        for _ in range(num_rot):
            bounds.append((-delta, delta))  # -delta <= omega_pq <= delta
        for _ in range(n * m):
            bounds.append((0, None))  # u_ij >= 0

        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            return np.zeros((n, n)), self.exact_cost(M)

        omega_vec = res.x[1 : 1 + num_rot]
        pred_mu = res.x[0]

        Omega = np.zeros((n, n))
        for idx, (p, q) in enumerate(self.pairs):
            Omega[p, q] = omega_vec[idx]
            Omega[q, p] = -omega_vec[idx]

        return Omega, pred_mu

    def optimize_local(
        self, M_init: np.ndarray, max_iters: int = 150, tol: float = 1e-15
    ) -> tuple[np.ndarray, float]:
        Q, R = qr(M_init)
        M = Q @ np.diag(np.sign(np.diag(R)))

        delta = 0.5
        f_cur = self.exact_cost(M)

        for _ in range(max_iters):
            Omega, pred_mu = self.solve_trust_region_subproblem(M, delta)
            step_norm = np.max(np.abs(Omega))

            if step_norm < tol or delta < 1e-16:
                break

            M_trial = M @ expm(Omega)
            # Ensure numerical orthogonality
            Q_t, R_t = qr(M_trial)
            M_trial = Q_t @ np.diag(np.sign(np.diag(R_t)))

            f_trial = self.exact_cost(M_trial)
            act_red = f_cur - f_trial
            pred_red = f_cur - pred_mu

            # Trust-region ratio test
            if pred_red > 1e-16:
                ratio = act_red / pred_red
            else:
                ratio = 1.0 if act_red >= 0 else -1.0

            if ratio > 0.1:  # Accept step
                M = M_trial
                f_cur = f_trial
                if ratio > 0.75 and step_norm > 0.8 * delta:
                    delta = min(delta * 2.0, 1.0)
            else:  # Reject step and shrink trust region
                delta *= 0.25

        return M, f_cur

    def optimize_global(self, num_restarts: int = 50) -> dict:
        best_M = None
        min_mu = float("inf")

        for k in range(num_restarts):
            if k == 0:
                # Balanced Householder reflection start
                u = np.ones((self.n, 1)) / np.sqrt(self.n)
                M0 = np.eye(self.n) - 2.0 * (u @ u.T)
            else:
                X = np.random.randn(self.n, self.n)
                Q, R = qr(X)
                M0 = Q @ np.diag(np.sign(np.diag(R)))

            M_opt, mu_opt = self.optimize_local(M0)
            if mu_opt < min_mu:
                min_mu = mu_opt
                best_M = M_opt

        l_val = 1.0 / min_mu if min_mu > 0 else np.inf
        row_sums = self.exact_row_sums(best_M)
        active_rows = np.where(row_sums >= min_mu - 1e-9)[0]

        return {
            "M_optimal": best_M,
            "mu": min_mu,
            "l": l_val,
            "row_sums": row_sums,
            "active_rows": active_rows,
        }


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Exact Non-Smooth Riemannian SLP Solver for mu(m, n) and l(m, n)."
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
        default=50,
        help="Number of random restarts (default: 50)",
    )
    parser.add_argument(
        "-s",
        "--seed",
        type=int,
        default=None,
        help="Random seed (default: current time)",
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

    optimizer = RiemannianSLPOptimizer(n=args.n, m=args.m)
    result = optimizer.optimize_global(num_restarts=args.restarts)

    print("Final Global Optimal Matrix M:")
    print(result["M_optimal"])
    print("-" * 65)

    print("Row L1 sums across first m columns:")
    print(result["row_sums"])
    print("-" * 65)

    mu_val = result["mu"]
    l_val = result["l"]
    inv_l2 = 1.0 / (l_val**2)
    deficit_2 = (1.0 / (l_val**2)) - 1.0

    print(f"mu({args.m}, {args.n}) (exact min max row L1) : {mu_val:.16f}")
    print(f"l({args.m}, {args.n})  (1 / mu)                 : {l_val:.16f}")
    print(f"1 / l({args.m}, {args.n})^2                     : {inv_l2:.16f}")
    print(f"1 / l(m,n)^2 - 1 (Deficit)              : {deficit_2:.16e}")
    print(
        f"Active Rows Count                       : {len(result['active_rows'])} / {args.n}"
    )