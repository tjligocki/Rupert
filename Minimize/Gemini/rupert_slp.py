import time
from mpmath import mp
from rupert_math import mp_expm, mp_qr_orthogonalize
from rupert_simplex import mp_linprog


class ArbitraryPrecisionRiemannianSLP:
    """Exact Non-Smooth Riemannian Trust-Region SLP Solver purely in mpmath."""

    def __init__(self, n: int, m: int):
        if not (1 <= m <= n):
            raise ValueError(f"m must satisfy 1 <= m <= n (got m={m}, n={n})")
        self.n = n
        self.m = m
        self.pairs = [(p, q) for p in range(n) for q in range(p + 1, n)]
        self.num_rot = len(self.pairs)
        self.reset_diagnostics()

    def reset_diagnostics(self):
        self.diagnostics = {
            "lp_calls": 0, "lp_time": 0.0, "lp_iters": 0, 
            "tr_steps_accepted": 0, "tr_steps_rejected": 0, 
            "degeneracy_kicks": 0, "total_local_iters": 0, 
            "expm_time": 0.0, "qr_time": 0.0
        }

    def exact_cost(self, M: mp.matrix) -> mp.mpf:
        cost = mp.mpf('0.0')
        for i in range(self.n):
            row_sum = sum(mp.fabs(M[i, j]) for j in range(self.m))
            if row_sum > cost: cost = row_sum
        return cost

    def exact_row_sums(self, M: mp.matrix):
        return [sum(mp.fabs(M[i, j]) for j in range(self.m)) for i in range(self.n)]

    def solve_trust_region_subproblem(self, M: mp.matrix, delta: mp.mpf, lp_maxiter: int):
        n, m, num_rot = self.n, self.m, self.num_rot
        K = 1 + num_rot + n * m

        c = [mp.mpf('0.0')] * K
        c[0] = mp.mpf('1.0')

        num_constraints = 2 * (n * m) + n
        A_ub = [[mp.mpf('0.0') for _ in range(K)] for _ in range(num_constraints)]
        b_ub = [mp.mpf('0.0')] * num_constraints

        row_cnt = 0
        for i in range(n):
            for j in range(m):
                u_idx = 1 + num_rot + (i * m + j)

                A_ub[row_cnt][u_idx] = mp.mpf('-1.0')
                for rot_idx, (p, q) in enumerate(self.pairs):
                    coeff = mp.mpf('0.0')
                    if q == j: coeff += M[i, p]
                    if p == j: coeff -= M[i, q]
                    A_ub[row_cnt][1 + rot_idx] = coeff
                b_ub[row_cnt] = -M[i, j]
                row_cnt += 1

                A_ub[row_cnt][u_idx] = mp.mpf('-1.0')
                for rot_idx, (p, q) in enumerate(self.pairs):
                    coeff = mp.mpf('0.0')
                    if q == j: coeff += M[i, p]
                    if p == j: coeff -= M[i, q]
                    A_ub[row_cnt][1 + rot_idx] = -coeff
                b_ub[row_cnt] = M[i, j]
                row_cnt += 1

        for i in range(n):
            A_ub[row_cnt][0] = mp.mpf('-1.0')
            for j in range(m):
                u_idx = 1 + num_rot + (i * m + j)
                A_ub[row_cnt][u_idx] = mp.mpf('1.0')
            b_ub[row_cnt] = mp.mpf('0.0')
            row_cnt += 1

        bounds = [(mp.mpf('0.0'), None)]
        for _ in range(num_rot):
            bounds.append((-delta, delta))
        for _ in range(n * m):
            bounds.append((mp.mpf('0.0'), None))

        t0 = time.time()
        res = mp_linprog(c, A_ub, b_ub, bounds, maxiter=lp_maxiter)
        self.diagnostics["lp_time"] += (time.time() - t0)
        self.diagnostics["lp_calls"] += 1
        if hasattr(res, 'nit'):
            self.diagnostics["lp_iters"] += res.nit

        degenerate = False
        if not res.success:
            if res.status == 4 or "limit" in str(res.message).lower():
                degenerate = True
            return mp.matrix(n, n), self.exact_cost(M), degenerate

        omega_vec = res.x[1 : 1 + num_rot]
        pred_mu = res.x[0]

        Omega = mp.matrix(n, n)
        for idx, (p, q) in enumerate(self.pairs):
            Omega[p, q] = omega_vec[idx]
            Omega[q, p] = -omega_vec[idx]

        return Omega, pred_mu, False

    def optimize_local(self, M_init: mp.matrix, lp_maxiter: int, kick_size: mp.mpf, 
                       max_iters: int, tol: mp.mpf, start_time: float, time_limit: float, 
                       verbose: bool, restart_idx: int):
        
        t0_qr = time.time()
        M = mp_qr_orthogonalize(M_init)
        self.diagnostics["qr_time"] += (time.time() - t0_qr)
        
        delta = mp.mpf('0.5')
        f_cur = self.exact_cost(M)

        for it in range(max_iters):
            self.diagnostics["total_local_iters"] += 1
            if time_limit and start_time and (time.time() - start_time) >= time_limit:
                break

            Omega, pred_mu, degenerate = self.solve_trust_region_subproblem(M, delta, lp_maxiter)
            
            if degenerate:
                self.diagnostics["degeneracy_kicks"] += 1
                if verbose:
                    print(f"  [Restart {restart_idx:2d} | Iter {it:3d}] DEGENERACY DETECTED. Applying random micro-kick.", flush=True)
                
                Omega_noise = mp.matrix(self.n, self.n)
                for p in range(self.n):
                    for q in range(p + 1, self.n):
                        val = (mp.rand() - mp.mpf('0.5')) * kick_size
                        Omega_noise[p, q] = val
                        Omega_noise[q, p] = -val
                
                t0_expm = time.time()
                M = M * mp_expm(Omega_noise)
                self.diagnostics["expm_time"] += (time.time() - t0_expm)
                
                t0_qr = time.time()
                M = mp_qr_orthogonalize(M)
                self.diagnostics["qr_time"] += (time.time() - t0_qr)
                
                f_cur = self.exact_cost(M)
                continue

            step_norm = max(mp.fabs(Omega[i, j]) for i in range(self.n) for j in range(self.n))
            
            # Base precision termination tolerance
            precision_floor = mp.power(10, -mp.dps + 4)
            if step_norm < tol or delta < precision_floor:
                break

            t0_expm = time.time()
            M_trial = M * mp_expm(Omega)
            self.diagnostics["expm_time"] += (time.time() - t0_expm)
            
            t0_qr = time.time()
            M_trial = mp_qr_orthogonalize(M_trial)
            self.diagnostics["qr_time"] += (time.time() - t0_qr)

            f_trial = self.exact_cost(M_trial)
            act_red = f_cur - f_trial
            pred_red = f_cur - pred_mu

            if pred_red > precision_floor:
                ratio = act_red / pred_red
            else:
                ratio = mp.mpf('1.0') if act_red >= mp.mpf('0.0') else mp.mpf('-1.0')

            if ratio > mp.mpf('0.1'):
                self.diagnostics["tr_steps_accepted"] += 1
                M = M_trial
                f_cur = f_trial
                if ratio > mp.mpf('0.75') and step_norm > mp.mpf('0.8') * delta:
                    delta = min(delta * mp.mpf('2.0'), mp.mpf('1.0'))
            else:
                self.diagnostics["tr_steps_rejected"] += 1
                delta *= mp.mpf('0.25')

            if verbose and (it % 10 == 0 or it == max_iters - 1):
                row_sums = self.exact_row_sums(M)
                rs_strs = [mp.nstr(rs, 12) for rs in row_sums]
                print(f"  [Restart {restart_idx:2d} | Iter {it:3d}] Current mu: {mp.nstr(f_cur, 16)} | delta: {mp.nstr(delta, 5)} | Row sums: [{', '.join(rs_strs)}]")

        return M, f_cur