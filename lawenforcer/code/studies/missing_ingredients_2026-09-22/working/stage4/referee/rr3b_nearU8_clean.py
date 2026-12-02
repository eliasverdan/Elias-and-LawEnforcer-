"""RR3b: clean diagnostics for the near-U(8) test of rr3 (d).  The descent leaves O(1e-7) noise, which the strict
commutant tolerance (1e-9) reads as symmetry breaking.  Here: exact line manifold analysis + loose-tolerance commutant +
Takagi truncation.  V = -|H|^2 + |H|^4 - 0.5 tr((HH^+)^2) + kappa |P6 H|^2."""
from rr_common import *
rng = np.random.default_rng(9)
f = np.eye(2); e = np.eye(4)
def line(t): return sq(np.cos(t)*vec(f[0], e[3]) + np.sin(t)*vec(f[1], e[0]))
def V(H, kap):
    HH = H @ dag(H); x = np.trace(HH).real
    return -x + x**2 - 0.5*np.trace(HH @ HH).real + kap*np.linalg.norm(P6(H))**2
def G(H, kap):
    HH = H @ dag(H); x = np.trace(HH).real
    return -H + 2*x*H - HH @ H + kap*P6(H)
def descend(H, kap, steps=60000, eta=0.03):
    for _ in range(steps):
        g = G(H, kap); H = (H - eta*g); H = (H + H.T)/2
        if np.linalg.norm(g) < 1e-13: break
    return H
print("== exact line manifold: V restricted to lines zz^T (Schmidt angle t), minimised over the radius ==")
for kap in (+0.05, -0.05):
    best = []
    for t in np.linspace(0, np.pi/4, 7):
        M = line(t); p = np.linalg.norm(P6(M))**2        # |P6|^2 fraction at unit norm (|M| = 1)
        # V(r M) = -r^2 + r^4 - 0.5 r^4 + kap p r^2  ->  min over r
        c2 = -1 + kap*p; c4 = 0.5
        best.append((t, p, -c2**2/(4*c4)))
    print("  kappa = %+.2f: (t, |P6|^2, min_r V) = %s" % (kap, ", ".join("(%.3f, %.3f, %.5f)" % b for b in best)))
print("\n== full linear arena descent, cleaned diagnostics ==")
for kap in (+0.05, -0.05, -0.01):
    H = 0.3*(rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8))); H = (H + H.T)/2
    H = descend(H, kap)
    u, s, vh = np.linalg.svd(H)
    z = u[:, 0]*np.sqrt(s[0]); ph = (z @ H.conj() @ z.conj()) ; Ht = np.outer(z, z)
    Ht = Ht*np.exp(1j*np.angle(np.vdot(Ht, H)))           # rank-one truncation with the right phase
    print("  kappa = %+.2f: V = %.6f  |grad| = %.1e  singular values %s" % (kap, V(H, kap), np.linalg.norm(G(H, kap)),
          np.array2string(s[:5], precision=5)))
    print("                 Schmidt values of leading vector: %s ;  |P6 H|/|H| = %.4f" % (
          np.array2string(np.linalg.svd(u[:, 0].reshape(2, 4), compute_uv=False), precision=4), np.linalg.norm(P6(H))/np.linalg.norm(H)))
    print("                 commutant(H, tol 1e-6) = %d ;  commutant(rank-one truncation, tol 1e-6) = %d" % (
          commutant_dim(D(H), tol=1e-6), commutant_dim(D(Ht), tol=1e-6)))
