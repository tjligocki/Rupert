import argparse
import sys
import time
import cProfile
import pstats
import random
from mpmath import mp
from rupert_math import mp_qr_orthogonalize
from rupert_slp import ArbitraryPrecisionRiemannianSLP

def parse_arguments():
    parser = argparse.ArgumentParser(
        description="Strict Arbitrary Precision Riemannian SLP Solver.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-m", type=int, required=True, help="Number of active columns (m)")
    parser.add_argument("-n", type=int, required=True, help="Matrix dimension (n)")
    parser.add_argument("-r", "--restarts", type=int, default=50, help="Random restarts")
    parser.add_argument("-dps", "--decimals", type=int, default=100, help="Target arbitrary precision decimal places")
    parser.add_argument("-i", "--lp-maxiter", type=int, default=5000, help="Simplex pivot limit before kicking")
    parser.add_argument("-k", "--kick-size", type=float, default=1e-8, help="Kick amplitude")
    parser.add_argument("-t", "--time-limit", type=float, default=None, help="Max run time in seconds")
    parser.add_argument("-s", "--seed", type=int, default=None, help="Random seed")
    parser.add_argument("-v", "--verbose", action="store_true", help="Print progress")
    parser.add_argument("--profile", action="store_true", help="Enable cProfile execution profiling")
    return parser.parse_args()

def main():
    args = parse_arguments()
    
    # Allow buffer digits to completely absorb pivot truncation over thousands of iterations
    mp.dps = args.decimals + 15 

    seed = args.seed if args.seed is not None else int(time.time() * 1000) % (2**32 - 1)
    random.seed(seed)
    mp.rand = lambda: mp.mpf(random.random())

    print(f"Parameters   : m = {args.m}, n = {args.n}, restarts = {args.restarts}")
    print(f"Precision    : {args.decimals} decimal places")
    print(f"Random Seed  : {seed}")
    print(f"Anti-Degen   : lp_maxiter = {args.lp_maxiter}, kick_size = {args.kick_size:.1e}")
    if args.time_limit is not None:
        print(f"Time Limit   : {args.time_limit:.2f} seconds")
    print("-" * 65)

    if args.profile:
        profiler = cProfile.Profile()
        profiler.enable()

    optimizer = ArbitraryPrecisionRiemannianSLP(n=args.n, m=args.m)
    best_M = None
    min_mu = mp.inf
    start_time = time.time()
    completed_restarts = 0
    tol = mp.power(10, -args.decimals + 2)

    for k in range(args.restarts):
        if args.time_limit and (time.time() - start_time) >= args.time_limit: break
        if args.verbose: print(f"\n--- Starting restart {k + 1}/{args.restarts} ---", flush=True)

        M0 = mp.matrix(args.n, args.n)
        if k == 0:
            val_diag = mp.mpf('1.0') - (mp.mpf('2.0') / mp.mpf(args.n))
            val_off  = - (mp.mpf('2.0') / mp.mpf(args.n))
            for i in range(args.n):
                for j in range(args.n):
                    M0[i, j] = val_diag if i == j else val_off
        else:
            for i in range(args.n):
                for j in range(args.n):
                    M0[i, j] = (mp.rand() - mp.mpf('0.5'))
            M0 = mp_qr_orthogonalize(M0)

        M_opt, mu_opt = optimizer.optimize_local(
            M_init=M0, lp_maxiter=args.lp_maxiter, kick_size=mp.mpf(str(args.kick_size)), 
            max_iters=1000, tol=tol, start_time=start_time, 
            time_limit=args.time_limit, verbose=args.verbose, restart_idx=k + 1
        )
        completed_restarts += 1

        if args.verbose:
            print(f"Completed restart {k + 1}: mu = {mp.nstr(mu_opt, 15)}", flush=True)

        if mu_opt < min_mu:
            min_mu = mu_opt
            best_M = M_opt

    if args.profile:
        profiler.disable()

    # Apply strict formatting bounds for final output reporting
    mp.dps = args.decimals
    l_val = mp.mpf('1.0') / min_mu if min_mu > 0 else mp.inf
    inv_l2 = mp.mpf('1.0') / (l_val * l_val)
    deficit_2 = inv_l2 - mp.mpf('1.0')
    
    print("\n" + "=" * 65)
    print("FINAL ARBITRARY PRECISION SUMMARY")
    print("=" * 65)
    print(f"mu({args.m}, {args.n}) (exact min max row L1):\n{mp.nstr(min_mu, args.decimals, strip_zeros=False)}\n")
    print(f"l({args.m}, {args.n})  (1 / mu):\n{mp.nstr(l_val, args.decimals, strip_zeros=False)}\n")
    print(f"1 / l({args.m}, {args.n})^2:\n{mp.nstr(inv_l2, args.decimals, strip_zeros=False)}\n")
    print(f"1 / l({args.m}, {args.n})^2 - 1 (Deficit):\n{mp.nstr(deficit_2, args.decimals, strip_zeros=False)}\n")
    
    print("-" * 65)
    print("Row L1 sums across first m columns:")
    row_sums = optimizer.exact_row_sums(best_M)
    for i, row_s in enumerate(row_sums):
        print(f"Row {i:2d}: {mp.nstr(row_s, args.decimals, strip_zeros=False)}")

    print("\n" + "=" * 65)
    print("TELEMETRY & PERFORMANCE DIAGNOSTICS")
    print("=" * 65)
    diag = optimizer.diagnostics
    print(f"Completed Restarts                      : {completed_restarts} / {args.restarts}")
    print(f"Total Elapsed Time                      : {time.time() - start_time:.3f} s")
    print(f"\nOuter Trust-Region Loop Metrics:")
    print(f"  Total Local Iterations                : {diag['total_local_iters']}")
    print(f"  Trust-Region Steps Accepted           : {diag['tr_steps_accepted']}")
    print(f"  Trust-Region Steps Rejected           : {diag['tr_steps_rejected']}")
    rejection_rate = 0 if diag['total_local_iters'] == 0 else (diag['tr_steps_rejected'] / diag['total_local_iters']) * 100
    print(f"  Step Rejection Rate                   : {rejection_rate:.1f}%")
    print(f"  Degeneracy Escape Kicks Applied       : {diag['degeneracy_kicks']}")
    
    print(f"\nInner LP Solver (Pure mp_linprog) Metrics:")
    print(f"  Total linprog Calls                   : {diag['lp_calls']}")
    print(f"  Total LP Iterations (nit)             : {diag['lp_iters']}")
    avg_lp_iters = diag['lp_iters'] / max(1, diag['lp_calls'])
    print(f"  Average LP Iterations / Call          : {avg_lp_iters:.1f}")
    print(f"  Total Time in linprog                 : {diag['lp_time']:.3f} s")
    avg_lp_time = diag['lp_time'] / max(1, diag['lp_calls'])
    print(f"  Average Time / linprog Call           : {avg_lp_time:.4f} s")

    print(f"\nManifold Operation Metrics:")
    print(f"  Total Time in Matrix Expm             : {diag['expm_time']:.3f} s")
    print(f"  Total Time in QR Projections          : {diag['qr_time']:.3f} s")
    
    if args.profile:
        print("\n" + "=" * 65)
        print("cProfile OUTPUT (Top 20 Functions by Cumulative Time)")
        print("=" * 65)
        stats = pstats.Stats(profiler).sort_stats('cumtime')
        stats.print_stats(20)

if __name__ == "__main__":
    main()