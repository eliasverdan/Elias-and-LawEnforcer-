"""K2(a),(b),(d): classical stability of the Krein-signed Majorana sector on the composite cone, the Higgs-mechanism
consequence of a Krein-negative Sigma, and the doubled-space (Krein-square) spectrum versus the majorant spectrum.

Cone: X in M_{4x2}(C) (16 real coords), H = composite(X), D = DE(0, H).  Healthy reference functional (spectral, eps = 1):
    V_+(X) = -A Tr D^2 + B Tr D^4 = -2A z^2 + 2B (z^4 - 4 z^2 d + 4 d^2),   kinetic metric G = Re Tr(dD dD) (pullback)
With kinetic sign sK and potential sign sV:  L = sK K - sV V_+  =>  omega^2 = (sV/sK) eig(G^-1 Hess V_+).
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from k_common import *
A, B = 1.0, 1.0
Z22 = np.zeros((2, 2), complex)
def Xof(x): return (x[:8] + 1j*x[8:]).reshape(4, 2)
def Dof(x): return DE(Z22, composite(Xof(x)))
def Vp(x, c2dt=0.0):
    D = Dof(x); D2 = D @ D
    t2 = np.trace(D2).real
    return -A*t2 + B*np.trace(D2 @ D2).real + c2dt*t2*t2
def grad_hess(f, x, h=1e-4):
    n = len(x); g = np.zeros(n); Hs = np.zeros((n, n)); f0 = f(x)
    for i in range(n):
        e = np.zeros(n); e[i] = h
        g[i] = (f(x+e) - f(x-e))/(2*h)
        Hs[i, i] = (f(x+e) - 2*f0 + f(x-e))/h**2
        for j in range(i):
            e2 = np.zeros(n); e2[j] = h
            Hs[i, j] = Hs[j, i] = (f(x+e+e2) - f(x+e-e2) - f(x-e+e2) + f(x-e-e2))/(4*h*h)
    return g, Hs
def metric(x, h=1e-6):
    n = len(x); J = []
    for i in range(n):
        e = np.zeros(n); e[i] = h
        J.append((Dof(x+e) - Dof(x-e))/(2*h))
    return np.array([[np.trace(J[a] @ J[b]).real for b in range(n)] for a in range(n)])
def analyse(label, x, c2dt=0.0):
    g, Hs = grad_hess(lambda y: Vp(y, c2dt), x)
    G = metric(x)
    ev_G = np.linalg.eigvalsh(G)
    # restrict to the range of G (pullback metric is non-degenerate on the cone away from X = 0 up to the discrete Z2)
    w, U = np.linalg.eigh(G); keep = w > 1e-8*w.max()
    Gr = np.diag(w[keep]); Ur = U[:, keep]
    Hr = Ur.T @ Hs @ Ur
    om2 = np.sort(np.linalg.eigvals(np.linalg.solve(Gr, Hr)).real)
    zero = np.abs(om2) < 1e-5*np.max(np.abs(om2))
    print(f"  {label}: |grad V| = {np.linalg.norm(g):.1e}; G rank {keep.sum()}/16; eig(G^-1 Hess V_+) nonzero: {np.round(om2[~zero], 4)}; zero modes: {zero.sum()}")
    return om2[~zero]

print("(a) stationary points of the healthy cone functional V_+ = -A Tr D^2 + B Tr D^4 (A = B = 1)")
v = (A/(2*B))**0.125           # rank one: u = z^2 = v^8?  z = v^2, u = z^2 = v^4 ;  V = -2A u + 2B u^2 -> u* = A/2B
v = (A/(2*B))**0.25
x_r1 = np.zeros(16); x_r1[3*2+0] = v            # X[3,0] = v (nu_R slot)
xs = (A/(2*B))**0.25                              # spread: X = x (e30 + e01), V = -8A x^4 + 8B x^8 -> x^4 = A/2B
x_sp = np.zeros(16); x_sp[3*2+0] = xs; x_sp[0*2+1] = xs
print(f"  V_+(rank one) = {Vp(x_r1):.4f} (analytic -A^2/2B = {-A*A/(2*B):.4f});  V_+(spread) = {Vp(x_sp):.4f} (analytic -2A^2/B = {-2*A*A/B:.4f})")
om_r1 = analyse("rank one (nu_R ring)", x_r1)
om_sp = analyse("maximally spread point", x_sp)
print("  => healthy / whole-sector Krein flip (sK = sV = -1): omega^2 = eig above.")
print("     rank one: negative eigenvalue(s) = imaginary frequency in the shape direction (saddle); spread: all real (stable).")
print("  => kinetic-only flip (CLE reading A: Sigma kinetic negative, potential spectral): omega^2 = -eig:")
print(f"     rank one {np.round(-om_r1, 4)}  (radial imaginary);  spread {np.round(-om_sp, 4)} (all imaginary)")
print("  => potential-only flip (majorant kinetic, Krein-signed potential -V_+): omega^2 = -eig at the same points, and -V_+ is")
print("     unbounded below along every ray; rank one: shape stable, radial unstable (needs a positive double trace).")

print("\n    potential-only flip WITH a declared positive double trace c (Tr D^2)^2 (Q9-type): V = -V_+ + c (Tr D^2)^2 on the cone")
for c in [0.6, 1.0, 2.0]:
    # V(u,d) = 2A u - 2B(u^2 - 4 u d/z^0 ...) ; on the rank-one ray: V = 2A u - 2B u^2 + 4 c u^2 -> needs c > B/2 for boundedness
    def Vq(y, c=c): return -Vp(y) + c*np.trace(Dof(y) @ Dof(y)).real**2
    # rank-one ray: find stationary u
    us = np.linspace(1e-3, 3, 3000)
    vals = [Vq(np.r_[np.zeros(6), [u**0.25], np.zeros(9)]) for u in us]
    i = int(np.argmin(vals))
    print(f"     c = {c}: along rank one V(u) min at u = {us[i]:.3f}, V = {vals[i]:+.4f}; V(u=3) = {vals[-1]:+.3f}"
          f"  (Majorana a2 term flipped: +2A u, so the minimum is at u = 0 unless the a2 sign is kept spectral)")

print("\n(b) Higgs-mechanism lock: vector M^2 at the nu_R vacuum = Sigma kinetic form on gauge directions / vector kinetic form")
def vec_masses(eps_w, K0, beta=None):
    D = DE(Z22, Hnu(1.0)); W = grading(eps_w)
    n = len(GALL)
    C = [GALL[a] @ D - D @ GALL[a] for a in range(n)]
    if beta is None:
        M = np.array([[np.trace(W @ C[a] @ C[b]).real for b in range(n)] for a in range(n)])
    else:
        M = np.array([[np.real(np.trace(beta @ dag(C[a]) @ beta @ C[b])) for b in range(n)] for a in range(n)])
    K = np.array([[-np.trace(W @ GALL[a] @ GALL[b]).real for b in range(n)] for a in range(n)]) + K0*np.eye(n)
    M = (M+M.T)/2; K = (K+K.T)/2
    mu = np.linalg.eigvals(np.linalg.solve(K, M))
    mu = mu[np.abs(mu) > 1e-9]
    # Krein signature of each massive mode: sign of v^T K v
    w_, V_ = np.linalg.eig(np.linalg.solve(K, M))
    sig = []
    for k in range(len(w_)):
        if abs(w_[k]) > 1e-9:
            vv = V_[:, k].real if np.allclose(V_[:, k].imag, 0) else V_[:, k]
            sig.append((np.round(w_[k].real, 4), int(np.sign(np.real(np.conj(vv) @ K @ vv)))))
    return sorted(sig)
for s in [1.0, -0.5]:
    for K0 in [0.0, 32.0]:
        print(f"  LIN w=(1,{s},1,{s}), fundamental YM K0={K0}: (M^2, kinetic sign) = {vec_masses((1, s, 1, s), K0)}")
print("  auxiliary Sigma (total Sigma kinetic Z = 0, e.g. induced 2s cancelled by a fundamental +|2s|): vector mass term = Z x (...) = 0,")
print("  so the 9 PS->SM vectors stay massless; a Krein-negative Sigma cannot be removed by a constraint without losing the Higgs mechanism.")

print("\n(d) doubled-space (Krein-square) versus physical (majorant) spectrum in the neutrino block")
print("    Euclidean block D_E = [[0,m],[m,M]] on (nu_L, nu_R); chi_- = diag(+1,-1); D_L = chi_- D_E = [[0,m],[-m,-M]]")
for (m, M) in [(1.0, 10.0), (1.0, 2.0), (1.0, 1.0), (1.0, 0.0)]:
    DEb = np.array([[0, m], [m, M]]); DLb = np.diag([1, -1]) @ DEb
    eL = np.linalg.eigvals(DLb); eE = np.linalg.eigvalsh(DEb); sL = np.linalg.svd(DLb, compute_uv=False)
    print(f"    m={m}, M={M}: eig D_L = {np.round(eL, 4)} ; eig D_E = {np.round(eE, 4)} ; sing(D_L) = {np.round(sL, 4)};"
          f" doubled poles p^2 = -eig(D_L)^2 = {np.round(-eL**2, 4)} ; physical m^2 = sing^2 = {np.round(sL**2, 4)}")
print("    exceptional point (Krein collision) of D_L at M = 2m: real spectrum for M > 2m (seesaw side), complex pair for M < 2m;")
print("    the physical spectrum sing(D_L) = |eig D_E| is smooth through M = 2m.")
