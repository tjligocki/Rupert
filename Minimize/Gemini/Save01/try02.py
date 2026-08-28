import sys,time
import numpy as np
from scipy.linalg import expm

# =====================================================================
# 1. Riemannian Gradient Descent Helper Functions for SO(n)
# =====================================================================

def riemannian_gradient(Q, grad_euclidean):
    """
    Project Euclidean gradient onto the tangent space of SO(n).
    Returns the skew-symmetric matrix Omega.
    """
    # Ω = 0.5 * (Q^T * ∇f(Q) - (∇f(Q))^T * Q)
    return 0.5 * (Q.T @ grad_euclidean - grad_euclidean.T @ Q)

def retraction_cayley(Q, Omega, alpha):
    """
    Cayley transform update.
    """
    n = Q.shape[0]
    I = np.eye(n)
    A = (alpha / 2.0) * Omega
    return Q @ np.linalg.solve(I + A, I - A)

def optimize_so_n(cost_fn, grad_fn, Q_init, lr=0.05, max_iter=1000, tol=1e-6):
    """
    Riemannian Gradient Descent on SO(n).
    """
    Q = Q_init.copy()
    
    for i in range(max_iter):
        grad_e = grad_fn(Q)
        Omega = riemannian_gradient(Q, grad_e)
        
        grad_norm = np.linalg.norm(Omega, ord='fro')
        if (i % 10000 == 0):
            print(f"{i:10d} | {grad_norm:.3e}")
        if grad_norm < tol:
            print(f"Converged in {i} iterations. Grad norm: {grad_norm:.2e}")
            break
            
        Q = retraction_cayley(Q, Omega, lr)
            
    return Q

def generate_random_so_n(n):
    """
    Generates a uniform random orthogonal matrix Q in SO(n) with det(Q) = +1.
    Works for any dimension n >= 2.
    """
    X = np.random.randn(n, n)
    Q, _ = np.linalg.qr(X)
    
    # If det(Q) == -1, negate the first column to switch to SO(n)
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1
        
    return Q

# =====================================================================
# 2. Main Script with Command Line Arguments
# =====================================================================

if __name__ == "__main__":
    # Default values
    n = 3
    max_iter = 1000
    tol = 1e-6

    # Parse Command Line Arguments
    if len(sys.argv) > 1:
        n = int(sys.argv[1])
    if len(sys.argv) > 2:
        max_iter = int(sys.argv[2])
    if len(sys.argv) > 3:
        tol = float(sys.argv[3])

    lr = 0.05 * (4.0 / n)**2  

    print(f"Running SO({n}) optimization | Max Iter: {max_iter} | Tol: {tol:.1e} | Scale: {lr:.3e}")

    np.random.seed(int(time.time()))

    # Setup diagonal matrices for Brockett cost function for dimension n
    # A has ascending values 1..n; N has descending values n..1
    A = np.diag(np.arange(1.0, n + 1.0))
    N = np.diag(np.arange(float(n), 0.0, -1.0))

    def cost_fn(Q):
        return np.trace(Q.T @ A @ Q @ N)

    def grad_fn(Q):
        return A @ Q @ N + A.T @ Q @ N.T

    # Generate initial matrix in SO(n)
    Q_init = generate_random_so_n(n)

    print("\n--- Optimization Start ---")
    print(f"Initial Cost: {cost_fn(Q_init):.4f}")
    
    # Run Optimization
    Q_opt = optimize_so_n(cost_fn, grad_fn, Q_init, lr=lr, max_iter=max_iter, tol=tol)
    
    print("\n--- Optimization Results ---")
    print(f"Final Cost:   {cost_fn(Q_opt):.4f}")
    print("Orthogonality Error ||Q^T Q - I||:", np.linalg.norm(Q_opt.T @ Q_opt - np.eye(n)))
    print("Determinant of Q:", np.linalg.det(Q_opt))
