from mpmath import mp

class OptimizeResult:
    def __init__(self, x, success, status, message, nit):
        self.x = x
        self.success = success
        self.status = status
        self.message = message
        self.nit = nit

def mp_linprog(c, A_ub, b_ub, bounds, maxiter=5000):
    """
    Arbitrary precision Two-Phase Tableau Simplex solver.
    """
    zero_tol = mp.power(10, -mp.dps + 4)
    N = len(c)
    
    shifts = []
    upper_bounds = []
    
    for i, (lb, ub) in enumerate(bounds):
        shift = lb if lb is not None else mp.mpf('0.0')
        shifts.append(shift)
        if ub is not None:
            upper_bounds.append((i, ub - shift))
            
    b_new = []
    for i in range(len(b_ub)):
        val = b_ub[i]
        for j in range(N):
            val -= A_ub[i][j] * shifts[j]
        b_new.append(val)
        
    M_constraints = len(b_new) + len(upper_bounds)
    
    num_art = 0
    needs_art = []
    for i in range(len(b_new)):
        if b_new[i] < -zero_tol:
            needs_art.append(True)
            num_art += 1
        else:
            needs_art.append(False)
            
    total_cols = N + M_constraints + num_art + 1
    total_rows = M_constraints + 2
    
    T = mp.matrix(total_rows, total_cols)
    rhs_col = total_cols - 1
    
    for j in range(N):
        T[1, j] = c[j]
        
    basis = []
    art_col_idx = N + M_constraints
    
    for i in range(len(b_new)):
        row = i + 2
        for j in range(N):
            T[row, j] = A_ub[i][j]
        
        slack_col = N + i
        if needs_art[i]:
            for j in range(N): T[row, j] = -T[row, j]
            T[row, slack_col] = mp.mpf('-1.0')
            T[row, rhs_col] = -b_new[i]
            T[row, art_col_idx] = mp.mpf('1.0')
            T[0, art_col_idx] = mp.mpf('1.0')
            basis.append(art_col_idx)
            art_col_idx += 1
        else:
            T[row, slack_col] = mp.mpf('1.0')
            T[row, rhs_col] = b_new[i]
            basis.append(slack_col)
            
    row_offset = len(b_new)
    for idx, (var_idx, ub_val) in enumerate(upper_bounds):
        row = row_offset + idx + 2
        T[row, var_idx] = mp.mpf('1.0')
        slack_col = N + row_offset + idx
        T[row, slack_col] = mp.mpf('1.0')
        T[row, rhs_col] = ub_val
        basis.append(slack_col)
        
    for i in range(M_constraints):
        row = i + 2
        basic_col = basis[i]
        if basic_col >= N + M_constraints:
            for j in range(total_cols): T[0, j] -= T[row, j]
                
    nit = 0
    
    def pivot(r_piv, c_piv):
        nonlocal nit
        nit += 1
        pivot_val = T[r_piv, c_piv]
        for j in range(total_cols): T[r_piv, j] /= pivot_val
        for r in range(total_rows):
            if r != r_piv:
                mult = T[r, c_piv]
                if mp.fabs(mult) > zero_tol:
                    for j in range(total_cols): T[r, j] -= mult * T[r_piv, j]
        basis[r_piv - 2] = c_piv
        
    # Phase 1
    while nit < maxiter:
        enter_c = -1
        for j in range(total_cols - 1):
            if T[0, j] < -zero_tol:
                enter_c = j
                break
        if enter_c == -1: break
            
        leave_r, min_ratio = -1, mp.inf
        for i in range(M_constraints):
            row = i + 2
            if T[row, enter_c] > zero_tol:
                ratio = T[row, rhs_col] / T[row, enter_c]
                if ratio < min_ratio:
                    min_ratio = ratio
                    leave_r = row
                    
        if leave_r == -1: return OptimizeResult(None, False, 3, "Unbounded P1", nit)
        pivot(leave_r, enter_c)
        
    if T[0, rhs_col] > zero_tol or nit >= maxiter:
        return OptimizeResult(None, False, 2, "Infeasible", nit)
        
    # Phase 2
    for i in range(M_constraints):
        row = i + 2
        basic_col = basis[i]
        mult = T[1, basic_col]
        if mp.fabs(mult) > zero_tol:
            for j in range(total_cols): T[1, j] -= mult * T[row, j]
                
    while nit < maxiter:
        enter_c = -1
        for j in range(N + M_constraints):
            if T[1, j] < -zero_tol:
                enter_c = j
                break
        if enter_c == -1: break
            
        leave_r, min_ratio = -1, mp.inf
        for i in range(M_constraints):
            row = i + 2
            if T[row, enter_c] > zero_tol:
                ratio = T[row, rhs_col] / T[row, enter_c]
                if ratio < min_ratio:
                    min_ratio = ratio
                    leave_r = row
                    
        if leave_r == -1: return OptimizeResult(None, False, 3, "Unbounded", nit)
        pivot(leave_r, enter_c)
        
    if nit >= maxiter:
        return OptimizeResult(None, False, 4, "Iteration limit", nit)
        
    x_hat = [mp.mpf('0.0')] * N
    for i in range(M_constraints):
        basic_col = basis[i]
        if basic_col < N:
            x_hat[basic_col] = T[i + 2, rhs_col]
            
    x_final = [x_hat[j] + shifts[j] for j in range(N)]
    return OptimizeResult(x_final, True, 0, "Success", nit)