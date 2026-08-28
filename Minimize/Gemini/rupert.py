import argparse
import sys
import time
import numpy as np
from scipy.linalg import expm, qr
from scipy.optimize import linprog


class RiemannianSLPOptimizer:
    """Exact Non-Smooth Riemannian Trust-Region Sequential Linear Programming (SLP)

    Solver on the Orthogonal Lie Group O(n) / Stiefel Manifold St(m, n).

    Directly minimizes mu(m, n) = max_{1 <= i <= n} ||M_{i, 1:m}||_1 without any
    smoothing bias by solving linearized L1 / L_inf subproblems on the Lie
    algebra so(n).
    """

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m

        # Indexing for skew-symmetric Lie algebra basis elements (p < q)
        # Tangent vector at M is M @ Omega where Omega in so(n)
        self.pairs = []
        for p in range(n):
            for q in range(p + 1, n):
                self.pairs.append((p, q))
        self.num_rot = len(self.pairs)

    def exact_row_sums(self, M: np.ndarray) -> np.ndarray:
        """Computes the exact L1-norm for each row across the first m columns."""
        return np.sum(np.abs(M[:, : self.m]), axis=1)

    def exact_cost(self, M: np.ndarray) -> float:
        """Objective function: maximum row L1-norm across the first m columns."""
        return float(np.max(self.exact_row_sums(M)))

    def solve_trust_region_subproblem(
        self, M: np.ndarray, delta: float
    ) -> tuple[np.ndarray, float]:
        """Solves the exact linearized L1/L_inf trust-region subproblem on so(n).

        First-order expansion on O(n):
            (M exp(Omega))_{i,j} approx (M)_{i,j} + (M Omega)_{i,j}
        where (M Omega)_{i,j} = sum_{p < q} Omega_pq * (M_{i,p} delta_{q,j} - M_{i,q} delta_{p,j}).

        Variables:
            x = [mu, omega_1, ..., omega_num_rot, u_{1,1}, ..., u_{n,m}]
            Total dimensions K = 1 + num_rot + n * m
        """
        n, m, num_rot = self.n, self.m, self.num_rot
        K = 1 + num_rot + n * m

        # Linear objective: minimize the scalar bound mu
        c = np.zeros(K)
        c[0] = 1.0

        # Linear Inequality Constraints:
        # 1. Upper bound:  (M Omega)_{i,j} - u_{i,j} <= -M_{i,j}   ==>  M_{i,j} + (M Omega)_{i,j} <= u_{i,j}
        # 2. Lower bound: -(M Omega)_{i,j} - u_{i,j} <=  M_{i,j}   ==> -u_{i,j} <= M_{i,j} + (M Omega)_{i,j}
        # 3. Row sum:     sum_{j=1}^m u_{i,j} - mu   <= 0
        num_constraints = 2 * (n * m) + n
        A_ub = np.zeros((num_constraints, K))
        b_ub = np.zeros(num_constraints)

        row_cnt = 0
        for i in range(n):
            for j in range(m):
                u_idx = 1 + num_rot + (i * m + j)

                # Constraint 1: (M Omega)_{i,j} - u_{i,j} <= -M_{i,j}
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

                # Constraint 2: -(M Omega)_{i,j} - u_{i,j} <= M_{i,j}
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

        # Constraint 3: sum_{j=1}^m u_{i,j} - mu <= 0 (for each row i)
        for i in range(n):
            A_ub[row_cnt, 0] = -1.0  # -mu
            for j in range(m):
                u_idx = 1 + num_rot + (i * m + j)
                A_ub[row_cnt, u_idx] = 1.0
            b_ub[row_cnt] = 0.0
            row_cnt += 1

        # Variable Bounds:
        # mu >= 0
        # -delta <= omega_pq <= delta (L_inf trust-region ball in Lie algebra)
        # u_{i,j} >= 0 (magnitudes of matrix entries)
        bounds = [(0, None)]
        for _ in range(num_rot):
            bounds.append((-delta, delta))
        for _ in range(n * m):
            bounds.append((0, None))

        # Solve exact LP subproblem via SciPy HiGHS simplex/interior-point engine
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        if not res.success:
            return np.zeros((n, n)), self.exact_cost(M)

        omega_vec = res.x[1 : 1 + num_rot]
        pred_mu = res.x[0]

        # Reconstruct the skew-symmetric matrix Omega in so(n)
        Omega = np.zeros((n, n))
        for idx, (p, q) in enumerate(self.pairs):
            Omega[p, q] = omega_vec[idx]
            Omega[q, p] = -omega_vec[idx]

        return Omega, pred_mu

    def optimize_local(
        self,
        M_init: np.ndarray,
        max_iters: int = 150,
        tol: float = 1e-15,
        start_time: float = None,
        time_limit: float = None,
        verbose: bool = False,
        restart_idx: int = 1,
    ) -> tuple[np.ndarray, float]:
        """Runs the trust-region Sequential Linear Programming iteration from a given M_init."""
        # Ensure initial point is strictly on O(n) via QR decomposition
        Q, R = qr(M_init)
        M = Q @ np.diag(np.sign(np.diag(R)))

        delta = 0.5  # Initial trust-region radius
        f_cur = self.exact_cost(M)

        for it in range(max_iters):
            # Check time limit inside inner loop
            if (
                time_limit is not None
                and start_time is not None
                and (time.time() - start_time) >= time_limit
            ):
                break

            Omega, pred_mu = self.solve_trust_region_subproblem(M, delta)
            step_norm = np.max(np.abs(Omega))

            if step_norm < tol or delta < 1e-16:
                break

            # Retraction to O(n) via matrix exponential: M_trial = M * exp(Omega)
            M_trial = M @ expm(Omega)

            # Re-orthogonalize to eliminate numerical floating-point drift
            Q_t, R_t = qr(M_trial)
            M_trial = Q_t @ np.diag(np.sign(np.diag(R_t)))

            f_trial = self.exact_cost(M_trial)
            act_red = f_cur - f_trial
            pred_red = f_cur - pred_mu

            # Trust-Region Step Acceptance Ratio
            if pred_red > 1e-16:
                ratio = act_red / pred_red
            else:
                ratio = 1.0 if act_red >= 0 else -1.0

            if ratio > 0.1:
                # Accept step
                M = M_trial
                f_cur = f_trial
                if ratio > 0.75 and step_norm > 0.8 * delta:
                    delta = min(delta * 2.0, 1.0)
            else:
                # Reject step and shrink trust region
                delta *= 0.25

            # Periodic progress output
            if verbose and (it % 10 == 0 or it == max_iters - 1):
                row_sums = self.exact_row_sums(M)
                print(
                    f"  [Restart {restart_idx:2d} | Iter {it:3d}] "
                    f"Current mu: {f_cur:.12f} | delta: {delta:.2e} | "
                    f"Row sums: {np.array2string(row_sums, precision=8, separator=', ')}",
                    flush=True,
                )

        return M, f_cur

    def optimize_global(
        self,
        num_restarts: int = 50,
        time_limit: float = None,
        verbose: bool = False,
    ) -> dict:
        """Executes multi-start exploration across O(n) with time-budget monitoring."""
        best_M = None
        min_mu = float("inf")
        start_time = time.time()
        completed_restarts = 0
        timed_out = False

        for k in range(num_restarts):
            # Check time limit before starting a new restart
            if (
                time_limit is not None
                and (time.time() - start_time) >= time_limit
            ):
                timed_out = True
                break

            if verbose:
                print(
                    f"\n--- Starting restart {k + 1}/{num_restarts} ---",
                    flush=True,
                )

            if k == 0:
                # Deterministic balanced Householder reflection start
                u = np.ones((self.n, 1)) / np.sqrt(self.n)
                M0 = np.eye(self.n) - 2.0 * (u @ u.T)
            else:
                # Uniform Haar-distributed random orthogonal start
                X = np.random.randn(self.n, self.n)
                Q, R = qr(X)
                M0 = Q @ np.diag(np.sign(np.diag(R)))

            M_opt, mu_opt = self.optimize_local(
                M0,
                start_time=start_time,
                time_limit=time_limit,
                verbose=verbose,
                restart_idx=k + 1,
            )
            completed_restarts += 1

            if verbose:
                row_sums_k = self.exact_row_sums(M_opt)
                print(
                    f"Completed restart {k + 1}: mu = {mu_opt:.15f} | "
                    f"Row sums: {np.array2string(row_sums_k, precision=8, separator=', ')}",
                    flush=True,
                )

            if mu_opt < min_mu:
                min_mu = mu_opt
                best_M = M_opt

        elapsed_total = time.time() - start_time
        l_val = 1.0 / min_mu if min_mu > 0 else np.inf
        row_sums = self.exact_row_sums(best_M)
        active_rows = np.where(row_sums >= min_mu - 1e-9)[0]

        return {
            "M_optimal": best_M,
            "mu": min_mu,
            "l": l_val,
            "row_sums": row_sums,
            "active_rows": active_rows,
            "completed_restarts": completed_restarts,
            "elapsed_time": elapsed_total,
            "timed_out": timed_out,
        }


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Exact Non-Smooth Riemannian SLP Solver for mu(m, n) and l(m, n).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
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
        help="Number of random restarts",
    )
    parser.add_argument(
        "-t",
        "--time-limit",
        type=float,
        default=None,
        help="Maximum run time in seconds (None means unlimited)",
    )
    parser.add_argument(
        "-s",
        "--seed",
        type=int,
        default=None,
        help="Random seed for reproducibility (None derives from current time.time())",
    )
    parser.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable detailed periodic progress output",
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

    # Disable array truncation completely: print every entry across all dimensions
    np.set_printoptions(
        threshold=sys.maxsize,
        precision=12,
        suppress=True,
        linewidth=160,
        nanstr="nan",
        infstr="inf",
    )

    print(
        f"Parameters   : m = {args.m}, n = {args.n}, restarts = {args.restarts}",
        flush=True,
    )
    print(f"Random Seed  : {seed} (from {seed_source})", flush=True)
    if args.time_limit is not None:
        print(f"Time Limit   : {args.time_limit:.2f} seconds", flush=True)
    print("-" * 65, flush=True)

    optimizer = RiemannianSLPOptimizer(n=args.n, m=args.m)
    result = optimizer.optimize_global(
        num_restarts=args.restarts,
        time_limit=args.time_limit,
        verbose=args.verbose,
    )

    print("\n" + "=" * 65, flush=True)
    print("FINAL OPTIMIZATION SUMMARY", flush=True)
    print("=" * 65, flush=True)

    print("Final Global Optimal Matrix M:", flush=True)
    print(result["M_optimal"], flush=True)
    print("-" * 65, flush=True)

    print("Row L1 sums across first m columns:", flush=True)
    print(result["row_sums"], flush=True)
    print("-" * 65, flush=True)

    mu_val = result["mu"]
    l_val = result["l"]
    inv_l2 = 1.0 / (l_val**2)
    deficit_2 = (1.0 / (l_val**2)) - 1.0

    print(
        f"mu({args.m}, {args.n}) (exact min max row L1) : {mu_val:.16f}",
        flush=True,
    )
    print(
        f"l({args.m}, {args.n})  (1 / mu)                 : {l_val:.16f}",
        flush=True,
    )
    print(
        f"1 / l({args.m}, {args.n})^2                     : {inv_l2:.16f}",
        flush=True,
    )
    print(
        f"1 / l(m,n)^2 - 1 (Deficit)              : {deficit_2:.16e}", flush=True
    )
    print(
        f"Active Rows Count                       : {len(result['active_rows'])} / {args.n}",
        flush=True,
    )
    print(
        f"Completed Restarts                      : {result['completed_restarts']} / {args.restarts}",
        flush=True,
    )
    print(
        f"Total Elapsed Time                      : {result['elapsed_time']:.3f} s",
        flush=True,
    )
    if result["timed_out"]:
        print(
            "Execution terminated early due to user time limit.", flush=True
        )