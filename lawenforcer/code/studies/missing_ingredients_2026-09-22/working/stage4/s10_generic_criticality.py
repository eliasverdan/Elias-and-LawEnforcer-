"""S10 (P5 sharpened: Michel + genericity).  On the LINEAR Majorana arena H in Sym^2(C^8) = (10,1,3) + (6,1,1), is a Majorana LINE
H = z z^T a critical point (on the fixed-norm sphere) of a GENERIC PS-invariant potential?
 - Michel: an orbit isolated in its stratum is critical for every invariant function.  s6 found the D5 line isolated and the
   maximally entangled line not.
 - Here: random PS-invariant potentials V = sum_k c_k I_k(H) built from invariants that break the accidental U(8):
     I1 = |P10 H|^2, I2 = |P6 H|^2 (the sextet-decuplet mass split), I3 = Tr (H H^dag)^2, I4 = (Tr H H^dag)^2,
     I5 = sum_a |<H, T_a.H>|^2 over su(4), I6 = same over su(2)_R, I7 = Tr (P10H P10H^dag)^2, I8 = Tr (P6H P6H^dag)^2,
     I9 = Tr (P10H P10H^dag P6H P6H^dag)
   Tangential gradient g_perp = grad V - (grad V . H^) H^ on the unit sphere (automatically orthogonal to the orbit).
   |g_perp| / |grad V| at: D5 line, Schmidt-ratio lines, maximally entangled line; and the rank of H - eps g_perp (does the
   descent leave the line arena?).
 - Also: U(8)-invariant potentials only (I3, I4): every line is critical (U(8) acts transitively on lines) -> U(8)-breaking terms
   (gauge loops, sextet/decuplet split) are what make entangled lines non-stationary.
"""
from p_common import *
rng = np.random.default_rng(31)
IU = np.triu_indices(8); WT = np.where(IU[0] == IU[1], 1.0, np.sqrt(2.0))
def rH(H): u = H[IU]*WT; return np.concatenate([u.real, u.imag])
def cH(v):
    u = (v[:36] + 1j*v[36:])/WT
    H = np.zeros((8, 8), complex); H[IU] = u; return H + H.T - np.diag(np.diag(H))
def P6(H):
    Ht = H.reshape(4, 2, 4, 2); return ((Ht - Ht.transpose(2, 1, 0, 3))/2).reshape(8, 8)
def P10(H): return H - P6(H)
T4g = [np.kron(t, f2) for t in T4]; T2g = [np.kron(e4, t) for t in T2]
def mm(H, gens): return sum(abs(np.vdot(H, t @ H + H @ t.T))**2 for t in gens)
def invs(H):
    A, B = P10(H), P6(H); HH = H @ dag(H)
    return np.array([np.linalg.norm(A)**2, np.linalg.norm(B)**2, np.real(np.trace(HH @ HH)), np.real(np.trace(HH))**2,
                     mm(H, T4g), mm(H, T2g), np.real(np.trace((A @ dag(A)) @ (A @ dag(A)))),
                     np.real(np.trace((B @ dag(B)) @ (B @ dag(B)))), np.real(np.trace(A @ dag(A) @ B @ dag(B)))])
def grad(f, v, h=1e-6):
    g = np.zeros_like(v)
    for k in range(len(v)):
        e = np.zeros_like(v); e[k] = h; g[k] = (f(v + e) - f(v - e))/(2*h)
    return g
def line(t):
    Z = np.cos(t)*np.outer(e4[LEP], f2[UP]) + np.sin(t)*np.outer(e4[0], f2[DN]); z = vecZ(Z.astype(complex)); return np.outer(z, z)
# invariance sanity check
H0 = cH(rng.normal(size=72)); g = [np.kron(t, f2) for t in T4] + [np.kron(e4, t) for t in T2]
X = sum(rng.normal()*t for t in g); from scipy.linalg import expm; U = expm(1j*X)
print("invariance check (max rel. change of the 9 invariants under a random PS element): %.1e" %
      np.max(np.abs(invs(U @ H0 @ U.T) - invs(H0))/np.maximum(1, np.abs(invs(H0)))))
coeff_sets = [rng.normal(size=9) for _ in range(6)]
print("\n|g_perp|/|grad V| for 6 random PS-invariant potentials (U(8)-breaking), and rank of the descended H (tol 1e-6):")
for t, nm in ((0.0, 'D5 line (t = 0)'), (0.15, 'Schmidt t = 0.15'), (0.4, 'Schmidt t = 0.40'), (np.pi/4, 'max entangled')):
    H = line(t); v = rH(H); v = v/np.linalg.norm(v)
    ratios, ranks = [], []
    for c in coeff_sets:
        f = lambda w: float(c @ invs(cH(w)))
        gv = grad(f, v); gp = gv - (gv @ v)*v
        ratios.append(np.linalg.norm(gp)/max(1e-30, np.linalg.norm(gv)))
        Hd = cH(v - 1e-3*gp/max(1e-30, np.linalg.norm(gp)))
        s = np.linalg.svd(Hd, compute_uv=False); ranks.append(int(np.sum(s > 1e-6*s[0])))
    print("   %-20s ratios %s   descended rank %s" % (nm, np.array2string(np.array(ratios), precision=2), ranks))
print("\nU(8)-invariant potentials only (c on I3, I4): |g_perp|/|grad V|")
for t, nm in ((0.0, 'D5 line'), (0.4, 'Schmidt t = 0.40'), (np.pi/4, 'max entangled')):
    H = line(t); v = rH(H); v /= np.linalg.norm(v)
    out = []
    for _ in range(3):
        c = np.zeros(9); c[2:4] = rng.normal(size=2)
        f = lambda w: float(c @ invs(cH(w))); gv = grad(f, v); gp = gv - (gv @ v)*v
        out.append(np.linalg.norm(gp)/max(1e-30, np.linalg.norm(gv)))
    print("   %-20s %s" % (nm, np.array2string(np.array(out), precision=2)))
print("\nSextet-decuplet split alone, V = b |P6 H|^2 + a |P10 H|^2 (a = 1): gradient at the Schmidt line t = 0.4, components")
H = line(0.4); v = rH(H); v /= np.linalg.norm(v)
for b in (2.0, 0.5):
    c = np.zeros(9); c[0] = 1.0; c[1] = b
    f = lambda w: float(c @ invs(cH(w))); gv = grad(f, v); gp = gv - (gv @ v)*v
    # tangent space of the line arena at z z^T: {z w^T + w z^T}
    Z = np.cos(0.4)*np.outer(e4[LEP], f2[UP]) + np.sin(0.4)*np.outer(e4[0], f2[DN]); z = vecZ(Z.astype(complex))
    Tv = []
    for k in range(8):
        for ph in (1, 1j):
            w = np.zeros(8, complex); w[k] = ph; Tv.append(rH(np.outer(z, w) + np.outer(w, z)))
    Q, _ = np.linalg.qr(np.array(Tv).T)
    inT = np.linalg.norm(Q.T @ gp)/np.linalg.norm(gp)
    print("   b = %.1f: |g_perp|/|grad| = %.3f; fraction of the descent inside the line arena %.3f, off it (rank-raising) %.3f" %
          (b, np.linalg.norm(gp)/np.linalg.norm(gv), inT, np.sqrt(max(0, 1 - inT**2))))
