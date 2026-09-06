from mpmath import mp

def mp_expm(A: mp.matrix) -> mp.matrix:
    """
    Arbitrary precision Matrix Exponential using Scaling and Squaring with Taylor Series.
    Guarantees no silent downcasting to 64-bit SciPy routines.
    """
    n = A.rows
    
    # Infinity norm of A
    normA = mp.mpf('0.0')
    for i in range(n):
        row_sum = sum(mp.fabs(A[i, j]) for j in range(n))
        if row_sum > normA: 
            normA = row_sum
            
    # Scaling to ensure convergence (norm <= 0.1)
    k = 0
    if normA > mp.mpf('0.1'):
        val = normA / mp.mpf('0.1')
        while val > mp.mpf('1.0'):
            val /= mp.mpf('2.0')
            k += 1
            
    scale_factor = mp.power(2, k)
    A_scaled = A / scale_factor
    
    term = mp.eye(n)
    E = mp.eye(n)
    
    max_terms = mp.dps + 40
    zero_tol = mp.power(10, -mp.dps - 5)
    
    # Taylor Series Expansion
    for i in range(1, max_terms):
        term = (term * A_scaled) / mp.mpf(str(i))
        E = E + term
        
        # Check convergence via infinity norm of the term
        term_norm = mp.mpf('0.0')
        for r in range(n):
            r_sum = sum(mp.fabs(term[r, c]) for c in range(n))
            if r_sum > term_norm: 
                term_norm = r_sum
                
        if term_norm < zero_tol:
            break
            
    # Squaring phase
    for _ in range(k):
        E = E * E
        
    return E


def mp_qr_orthogonalize(A: mp.matrix) -> mp.matrix:
    """
    Arbitrary precision Modified Gram-Schmidt Orthogonalization.
    Forces the matrix strictly back onto the O(n) manifold.
    """
    n = A.rows
    Q = mp.matrix(n, n)
    for j in range(n):
        v = mp.matrix(n, 1)
        for i in range(n): v[i, 0] = A[i, j]
        
        for k in range(j):
            u = mp.matrix(n, 1)
            for i in range(n): u[i, 0] = Q[i, k]
            
            proj = sum(u[i, 0] * v[i, 0] for i in range(n))
            for i in range(n): v[i, 0] -= proj * u[i, 0]
            
        norm_v = mp.sqrt(sum(v[i, 0]**2 for i in range(n)))
        for i in range(n): Q[i, j] = v[i, 0] / norm_v
    return Q