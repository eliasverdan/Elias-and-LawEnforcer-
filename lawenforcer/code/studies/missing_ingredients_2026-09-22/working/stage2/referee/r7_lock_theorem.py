"""P4 referee: can the all-orders f0 lock be proved for EVERY cutoff F?
Kernel forms (derived in P4_referee.md, section 2 note R1-12):
  gauge form factor   pi(q)  = int_0^{q/4} F(v) k_q(v) dv,  k_q(v) = (8 v/q^2) (1 - 4v/q)^(-1/2)  >= 0
                      (equivalently pi(4s) = int_0^1 F(s x) (x/2)(1-x)^(-1/2) dx);  pi(0) = (2/3) F(0)
  potential, rank-one minus k-fold spread at fixed sum M:
                      dV_k(M) = int_0^M F(u) K_k(u) du,  K_k(u) = (M-u) - k (M/k - u)_+  >= 0  (tent)
Claim to test: K_k lies in the closed convex cone spanned by the gauge kernels {k_{4s}(u) : 0 < s <= M}.
If so, dV_k(M) = int mu(ds) pi(4s) with mu >= 0, hence  pi >= 0 on (0, 4M]  ==>  dV_k(M) >= 0  for EVERY F:
healthy gauge kinetic form factor up to p^2 = 4M Lambda^2 forbids a rank-one preference at total scale M.
Method: (1) check the kernel formula against the direct F-only formula of r6 for a sign-changing F;
        (2) non-negative least squares on a fine grid (M = 1 by scaling), k = 2, 3, 4; report relative residual;
        (3) also the analytic Abel-type construction check: residual of the NNLS solution evaluated on a finer grid.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.integrate import quad
from scipy.optimize import nnls

# (1) kernel formula check
F = lambda u: (1 - u/5e-5)*np.exp(-u/1e-3)
def pi_direct(q):
    def integrand(xi):
        w = xi*(1-xi)*q; return F(w) - (2/q)*quad(F, 0, w, limit=200)[0]
    return quad(integrand, 0, 1, limit=200)[0]
def pi_kernel(q):
    return quad(lambda x: F(q*x/4)*(x/2)/np.sqrt(1 - x), 0, 1, limit=400)[0]
for q in (1e-4, 3e-4, 1e-3, 1e-2):
    print("CHECK kernel form vs direct: q = %-6g  %.10f  %.10f" % (q, pi_kernel(q), pi_direct(q)))

# (2) cone membership by NNLS.  Represent everything by cell-averages on a u-grid (handles the integrable singularity).
def cell_avg_kernel(s, edges):
    """average of k_{4s}(u) = (1/(2s)) (u/s) (1 - u/s)^(-1/2) over each cell [a,b] (0 outside u<s); exact antiderivative"""
    # antiderivative of (u/(2 s^2)) (1-u/s)^(-1/2) du: with y = 1 - u/s: u = s(1-y), du = -s dy -> integrand (1-y)/(2) y^(-1/2) (-dy)
    # A(u) = -[ y^(1/2) - y^(3/2)/3 ]  evaluated at y = 1 - u/s   (times 1)
    def A(u):
        y = np.clip(1 - u/s, 0, 1); return -(np.sqrt(y) - y**1.5/3)
    a, b = edges[:-1], edges[1:]
    bb = np.minimum(b, s); aa = np.minimum(a, s)
    return (A(bb) - A(aa))/(b - a)
def tent_avg(k, edges):
    uu = np.linspace(0, 1, 200001); K = (1 - uu) - k*np.clip(1/k - uu, 0, None)
    return np.array([K[(uu >= a) & (uu <= b)].mean() for a, b in zip(edges[:-1], edges[1:])])
for n in (200, 400):
    edges = np.linspace(0, 1, n + 1)
    ss = np.linspace(1/n, 1, n)                       # support points s of the mixing measure (s <= M = 1)
    A = np.array([cell_avg_kernel(s, edges) for s in ss]).T
    # the kernel of s = u-cell has an integrable spike; add delta-like weight columns are already included by fine s-grid
    for k in (2, 3, 4):
        Kt = tent_avg(k, edges)
        mu, res = nnls(A, Kt, maxiter=20*n)
        print("n = %d, k = %d: NNLS relative residual ||A mu - K||/||K|| = %.3e ; total mass %.4f ; #positive atoms %d"
              % (n, k, res/np.linalg.norm(Kt), mu.sum(), int(np.sum(mu > 1e-12))))
# (3) show the structure of the solution for k = 4, n = 400
edges = np.linspace(0, 1, 401); ss = np.linspace(1/400, 1, 400)
A = np.array([cell_avg_kernel(s, edges) for s in ss]).T; Kt = tent_avg(4, edges); mu, res = nnls(A, Kt, maxiter=8000)
idx = np.where(mu > 1e-10)[0]
print("k = 4 solution: mass in s <= 1/4: %.4f ; in s > 1/4: %.4f ; largest atoms at s =" % (mu[ss <= 0.25].sum(), mu[ss > 0.25].sum()),
      np.round(ss[idx[np.argsort(-mu[idx])][:6]], 4))
# control: a function NOT in the cone must give a large residual (sanity of the test): K = indicator of [0.2, 0.3] (not a mixture)
Kbad = ((edges[:-1] > 0.2) & (edges[1:] < 0.3)).astype(float)
mu_b, res_b = nnls(A, Kbad, maxiter=8000)
print("CONTROL (box function, should NOT be representable): relative residual %.3e" % (res_b/np.linalg.norm(Kbad)))
print("DONE")
