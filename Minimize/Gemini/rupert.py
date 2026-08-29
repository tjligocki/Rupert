import argparse
import sys
import time
import cProfile
import pstats
import numpy as np
from scipy.linalg import expm, qr
from scipy.optimize import linprog


class RiemannianSLPOptimizer:
    """Exact Non-Smooth Riemannian Trust-Region Sequential Linear Programming (SLP)

    Solver on the Orthogonal Lie Group O(n) / Stiefel Manifold St(m, n).
    """

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m

        self.pairs = []
        for p in range(n):
            for q in range(p + 1, n):
                self.pairs.append((p, q))
        self.num_rot = len(self.pairs)
        
        self.reset_diagnostics()

    def reset_diagnostics(self):
        """Resets the telemetry counters for a new global run."""
        self.diagnostics = {
            "lp_calls": 0,
            "lp_time": 0.0,
            "lp_iters": 0,
            "tr_steps_accepted": 0,
            "tr_steps_rejected": 0,
            "degeneracy_kicks": 0,
            "expm_time": 0.0,
            "total_local_iters": 0,
            "qr_time": 0.0
        }

    def exact_row_sums(self, M: np.ndarray) -> np.ndarray:
        return np.sum(np.abs(M[:, : self.m]), axis=1)

    def exact_cost(self, M: np.ndarray) -> float:
        return float(np.max(self.exact_row_sums(M)))

    def solve_trust_region_subproblem(
            self, M: np.ndarray, delta: float, lp_maxiter: int
        ) -> tuple[np.ndarray, float, bool]:
            n, m, num_rot = self.n, self.m, self.num_rot
            K = 1 + num_rot + n * m

            c = np.zeros(K)
            c[0] = 1.0

            num_constraints = 2 * (n * m) + n
            A_ub = np.zeros((num_constraints, K))
            b_ub = np.zeros(num_constraints)

            row_cnt = 0
            for i in range(n):
                for j in range(m):
                    u_idx = 1 + num_rot + (i * m + j)

                    # Upper bound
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

                    # Lower bound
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

            # Row sum bounds
            for i in range(n):
                A_ub[row_cnt, 0] = -1.0
                for j in range(m):
                    u_idx = 1 + num_rot + (i * m + j)
                    A_ub[row_cnt, u_idx] = 1.0
                b_ub[row_cnt] = 0.0
                row_cnt += 1

            bounds = [(0, None)]
            for _ in range(num_rot):
                bounds.append((-delta, delta))
            for _ in range(n * m):
                bounds.append((0, None))

            # Time the exact LP solver execution with anti-degeneracy options
            t0 = time.time()
            res = linprog(
                c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs",
                options={
                    "maxiter": lp_maxiter,
                    "simplex_dual_edge_weight_strategy": "steepest"
                }
            )
            t1 = time.time()
            
            self.diagnostics["lp_calls"] += 1
            self.diagnostics["lp_time"] += (t1 - t0)
            if hasattr(res, 'nit'):
                self.diagnostics["lp_iters"] += res.nit

            degenerate = False
            if not res.success:
                # Status 4 identifies Iteration Limit reached in SciPy
                if res.status == 4 or "iteration limit" in str(res.message).lower():
                    degenerate = True
                return np.zeros((n, n)), self.exact_cost(M), degenerate

            omega_vec = res.x[1 : 1 + num_rot]
            pred_mu = res.x[0]

            Omega = np.zeros((n, n))
            for idx, (p, q) in enumerate(self.pairs):
                Omega[p, q] = omega_vec[idx]
                Omega[q, p] = -omega_vec[idx]

            return Omega, pred_mu, False

    def optimize_local(
        self,
        M_init: np.ndarray,
        lp_maxiter: int = 5000,
        kick_size: float = 1e-8,
        max_iters: int = 150,
        tol: float = 1e-15,
        start_time: float = None,
        time_limit: float = None,
        verbose: bool = False,
        restart_idx: int = 1,
    ) -> tuple[np.ndarray, float]:
        
        t0_qr = time.time()
        Q, R = qr(M_init)
        M = Q @ np.diag(np.sign(np.diag(R)))
        self.diagnostics["qr_time"] += (time.time() - t0_qr)

        delta = 0.5
        f_cur = self.exact_cost(M)

        for it in range(max_iters):
            self.diagnostics["total_local_iters"] += 1
            
            if (
                time_limit is not None
                and start_time is not None
                and (time.time() - start_time) >= time_limit
            ):
                break

            Omega, pred_mu, degenerate = self.solve_trust_region_subproblem(M, delta, lp_maxiter)
            
            # --- DEGENERACY RECOVERY TRAP ---
            if degenerate:
                self.diagnostics["degeneracy_kicks"] += 1
                if verbose:
                    print(
                        f"  [Restart {restart_idx:2d} | Iter {it:3d}] "
                        f"DEGENERACY DETECTED. Applying random micro-kick (size={kick_size:.1e}).",
                        flush=True,
                    )
                
                # Apply random geometric micro-perturbation
                Omega_noise = np.random.randn(self.n, self.n) * kick_size
                Omega_noise = 0.5 * (Omega_noise - Omega_noise.T)
                
                t0_expm = time.time()
                M = M @ expm(Omega_noise)
                self.diagnostics["expm_time"] += (time.time() - t0_expm)

                t0_qr = time.time()
                Q_t, R_t = qr(M)
                M = Q_t @ np.diag(np.sign(np.diag(R_t)))
                self.diagnostics["qr_time"] += (time.time() - t0_qr)

                f_cur = self.exact_cost(M)
                continue  # Skip standard trust-region acceptance step

            step_norm = np.max(np.abs(Omega))

            if step_norm < tol or delta < 1e-16:
                break

            t0_expm = time.time()
            M_trial = M @ expm(Omega)
            self.diagnostics["expm_time"] += (time.time() - t0_expm)

            t0_qr = time.time()
            Q_t, R_t = qr(M_trial)
            M_trial = Q_t @ np.diag(np.sign(np.diag(R_t)))
            self.diagnostics["qr_time"] += (time.time() - t0_qr)

            f_trial = self.exact_cost(M_trial)
            act_red = f_cur - f_trial
            pred_red = f_cur - pred_mu

            if pred_red > 1e-16:
                ratio = act_red / pred_red
            else:
                ratio = 1.0 if act_red >= 0 else -1.0

            if ratio > 0.1:
                self.diagnostics["tr_steps_accepted"] += 1
                M = M_trial
                f_cur = f_trial
                if ratio > 0.75 and step_norm > 0.8 * delta:
                    delta = min(delta * 2.0, 1.0)
            else:
                self.diagnostics["tr_steps_rejected"] += 1
                delta *= 0.25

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
        lp_maxiter: int = 5000,
        kick_size: float = 1e-8,
        time_limit: float = None,
        verbose: bool = False,
    ) -> dict:
        self.reset_diagnostics()
        best_M = None
        min_mu = float("inf")
        start_time = time.time()
        completed_restarts = 0
        timed_out = False

        for k in range(num_restarts):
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
                u = np.ones((self.n, 1)) / np.sqrt(self.n)
                M0 = np.eye(self.n) - 2.0 * (u @ u.T)
            else:
                X = np.random.randn(self.n, self.n)
                Q, R = qr(X)
                M0 = Q @ np.diag(np.sign(np.diag(R)))

            M_opt, mu_opt = self.optimize_local(
                M0,
                lp_maxiter=lp_maxiter,
                kick_size=kick_size,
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
            "diagnostics": self.diagnostics
        }


def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Exact Non-Smooth Riemannian SLP Solver with Anti-Degeneracy Hybrid Kick.",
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
        "-i",
        "--lp-maxiter",
        type=int,
        default=5000,
        help="Simplex pivot limit before detecting LP degeneracy",
    )
    parser.add_argument(
        "-k",
        "--kick-size",
        type=float,
        default=1e-8,
        help="Amplitude of the random Lie algebra kick to escape degeneracy",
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
    parser.add_argument(
        "--profile",
        action="store_true",
        help="Enable cProfile execution profiling",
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
    print(f"Anti-Degen   : lp_maxiter = {args.lp_maxiter}, kick_size = {args.kick_size:.1e}", flush=True)
    if args.time_limit is not None:
        print(f"Time Limit   : {args.time_limit:.2f} seconds", flush=True)
    print(f"Profiling    : {'Enabled' if args.profile else 'Disabled'}", flush=True)
    print("-" * 65, flush=True)

    optimizer = RiemannianSLPOptimizer(n=args.n, m=args.m)

    if args.profile:
        profiler = cProfile.Profile()
        profiler.enable()

    result = optimizer.optimize_global(
        num_restarts=args.restarts,
        lp_maxiter=args.lp_maxiter,
        kick_size=args.kick_size,
        time_limit=args.time_limit,
        verbose=args.verbose,
    )

    if args.profile:
        profiler.disable()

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
    diag = result["diagnostics"]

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

    print("\n" + "=" * 65, flush=True)
    print("TELEMETRY & PERFORMANCE DIAGNOSTICS", flush=True)
    print("=" * 65, flush=True)
    
    print(f"Completed Restarts                      : {result['completed_restarts']} / {args.restarts}", flush=True)
    print(f"Total Elapsed Time                      : {result['elapsed_time']:.3f} s", flush=True)
    if result["timed_out"]:
        print("Execution terminated early due to user time limit.", flush=True)
    
    print(f"\nOuter Trust-Region Loop Metrics:", flush=True)
    print(f"  Total Local Iterations                : {diag['total_local_iters']}", flush=True)
    print(f"  Trust-Region Steps Accepted           : {diag['tr_steps_accepted']}", flush=True)
    print(f"  Trust-Region Steps Rejected           : {diag['tr_steps_rejected']}", flush=True)
    rejection_rate = 0
    if diag['total_local_iters'] > 0:
        rejection_rate = (diag['tr_steps_rejected'] / diag['total_local_iters']) * 100
    print(f"  Step Rejection Rate                   : {rejection_rate:.1f}%", flush=True)
    print(f"  Degeneracy Escape Kicks Applied       : {diag['degeneracy_kicks']}", flush=True)

    print(f"\nInner LP Solver (HiGHS) Metrics:", flush=True)
    print(f"  Total linprog Calls                   : {diag['lp_calls']}", flush=True)
    print(f"  Total LP Iterations (nit)             : {diag['lp_iters']}", flush=True)
    avg_lp_iters = diag['lp_iters'] / max(1, diag['lp_calls'])
    print(f"  Average LP Iterations / Call          : {avg_lp_iters:.1f}", flush=True)
    print(f"  Total Time in linprog                 : {diag['lp_time']:.3f} s", flush=True)
    avg_lp_time = diag['lp_time'] / max(1, diag['lp_calls'])
    print(f"  Average Time / linprog Call           : {avg_lp_time:.4f} s", flush=True)

    print(f"\nManifold Operation Metrics:", flush=True)
    print(f"  Total Time in Matrix Expm             : {diag['expm_time']:.3f} s", flush=True)
    print(f"  Total Time in QR Projections          : {diag['qr_time']:.3f} s", flush=True)

    if args.profile:
        print("\n" + "=" * 65, flush=True)
        print("cProfile OUTPUT (Top 20 Functions by Cumulative Time)", flush=True)
        print("=" * 65, flush=True)
        stats = pstats.Stats(profiler).sort_stats('cumtime')
        stats.print_stats(20)
