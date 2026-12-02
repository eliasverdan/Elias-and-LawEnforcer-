"""S8 (P2/P3/P6 sharpened): ONE-BODY alignment.
Claim to test: the Majorana line is D5 (product c x r) whenever it is an EXTREMAL eigenvector of a one-body internal
Hamiltonian h = A (x) 1 + 1 (x) B (A in u(4), B in u(2)_R, Hermitian); entangled lines can be extremal only if B ~ 1 and the
extremal eigenvalue of A is degenerate; NON-extremal (excited) levels can contain entangled lines.  This is the precise
content of 'coherent state = ground state of a Hamiltonian linear in the generators' on the (4bar,1,2) carrier.
 A. random h (generic), h with B = 0 and a degenerate top of A, h with B != 0 and a degenerate top of A, and Q_J (a middle
    level): max Schmidt ratio s2/s1 over random unit vectors of the extremal / chosen eigenspace.
 B. Pair (Majorana) channel: the one-body splitting induced on the pair field H in Sym^2(C^8), K_h(H) = h H + H h^T.
    Its extremal eigenvector is z0 z0^T with z0 the extremal eigenvector of h (a LINE and a PRODUCT), provided the extremal
    eigenvalue of h is simple.  Check numerically.
 C. What one-body operators are available without breaking PS: the PS commutant on C^8 (Schur) -> multiples of 1 only.
 D. Order of magnitude: one-body splitting needed to hold the product line against a shape term kappa*sextet with the
    'wrong' (lock) sign, versus a physical asymmetry.
"""
from p_common import *
rng = np.random.default_rng(21)

def herm(n):
    X = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)); return (X + dag(X))/2
def schmidt_ratio(v):
    s = np.linalg.svd(v.reshape(4, 2), compute_uv=False); return s[1]/s[0]
def max_ratio_in_space(V, trials=4000):
    """max s2/s1 over random unit vectors in the column span of V (and the best of a local search)"""
    if V.shape[1] == 1: return schmidt_ratio(V[:, 0])
    best = 0.0
    for _ in range(trials):
        c = rng.normal(size=V.shape[1]) + 1j*rng.normal(size=V.shape[1]); v = V @ c; v /= np.linalg.norm(v)
        best = max(best, schmidt_ratio(v))
    return best
def eigspace(h, which='top', tol=1e-8):
    w, V = np.linalg.eigh(h)
    lam = w[-1] if which == 'top' else w[0]
    return V[:, np.abs(w - lam) < tol], lam

print("A. extremal eigenspaces of one-body h = A x 1 + 1 x B on C^4 x C^2 (max Schmidt ratio s2/s1; 0 = product only)")
cases = []
for t in range(200):
    A = herm(4); B = herm(2); cases.append(np.kron(A, f2) + np.kron(e4, B))
r_top = [max_ratio_in_space(eigspace(h, 'top')[0], 50) for h in cases]
r_bot = [max_ratio_in_space(eigspace(h, 'bot')[0], 50) for h in cases]
print("   200 random one-body h:           top max ratio %.1e, bottom max ratio %.1e" % (max(r_top), max(r_bot)))
A = np.diag([1.0, 1.0, 0.2, -2.2]).astype(complex)                     # degenerate top (multiplicity 2)
for nm, B in (('B = 0, A top doubly degenerate', np.zeros((2, 2), complex)),
              ('B = 0.3 s3, A top doubly degenerate', 0.3*s3),
              ('B = 1e-3 s1, A top doubly degenerate', 1e-3*s1)):
    h = np.kron(A, f2) + np.kron(e4, B); V, lam = eigspace(h, 'top')
    print("   %-38s top eigenspace dim %d, max ratio %.3f" % (nm, V.shape[1], max_ratio_in_space(V)))
A2 = np.diag([0.5, 0.2, -0.1, -0.6]).astype(complex)
h = np.kron(A2, f2) + np.kron(e4, 0.35*s3)                                # a middle-level degeneracy: 0.5-0.35 = 0.2+... no
# construct an explicit middle-level degeneracy a1 + b2 = a2 + b1
A3 = np.diag([0.9, 0.2, -0.3, -0.8]).astype(complex); b = 0.35
h = np.kron(A3, f2) + np.kron(e4, b*s3)
w, V = np.linalg.eigh(h)
vals, cnt = np.unique(np.round(w, 9), return_counts=True)
for v_, c_ in zip(vals, cnt):
    if c_ > 1:
        Vs = V[:, np.abs(w - v_) < 1e-8]
        print("   middle level %.3f of A=diag(.9,.2,-.3,-.8), B=.35 s3: multiplicity %d, max ratio %.3f (entangled allowed)" %
              (v_, c_, max_ratio_in_space(Vs)))
# Q_J (framed observer) : levels
T3R = np.array([0.5, -0.5]); BL = np.array([1/3, 1/3, 1/3, -1.0])
QJ = np.kron(np.diag(-1.5*BL), f2) + np.kron(e4, np.diag(2*T3R))
for which in ('top', 'bot'):
    Vq, lam = eigspace(QJ, which)
    print("   Q_J = 2T3R - 3/2(B-L): %s level %.2f dim %d, max ratio %.3f" % (which, lam, Vq.shape[1], max_ratio_in_space(Vq)))
w, V = np.linalg.eigh(QJ); Vm = V[:, np.abs(w - 0.5) < 1e-8]
print("   Q_J middle level +0.50: dim %d, max ratio %.3f" % (Vm.shape[1], max_ratio_in_space(Vm)))

print("\nB. pair channel: K_h(H) = h H + H h^T on Sym^2(C^8) (36 complex dims)")
# basis of Sym^2(C^8)
Sb = []
for i in range(8):
    for j in range(i, 8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; E[j, i] = 1
        Sb.append(E/np.linalg.norm(E))
def K_matrix(hh):
    M = np.zeros((36, 36), complex)
    for k, E in enumerate(Sb):
        KE = hh @ E + E @ hh.T
        for l, F in enumerate(Sb):
            M[l, k] = np.vdot(F, KE)
    return M
ok = 0; worst = 0.0
for t in range(100):
    hh = cases[t]
    M = K_matrix(hh); M = (M + dag(M))/2
    w, V = np.linalg.eigh(M)
    Htop = sum(V[k, -1]*Sb[k] for k in range(36))
    sv = np.linalg.svd(Htop, compute_uv=False)
    rank = int(np.sum(sv > 1e-8*sv[0]))
    wz, Vz = np.linalg.eigh(hh); z0 = Vz[:, -1]
    ov = abs(np.vdot(np.outer(z0, z0).ravel(), Htop.ravel()))/np.linalg.norm(Htop)
    ok += (rank == 1 and abs(ov - 1) < 1e-8)
    worst = max(worst, schmidt_ratio(z0))
print("   100 random one-body h: top pair mode = z0 z0^T (rank one, overlap 1) in %d/100 cases; max Schmidt ratio of z0 = %.1e" % (ok, worst))

print("\nC. PS commutant on C^8 (one-body operators that commute with su(4)+su(2)_R):")
rows = []
for t in GEN8:
    rows.append(np.array([vec for vec in []]))
# solve [X, t] = 0 for X in gl(8,C)
basis = []
for i in range(8):
    for j in range(8):
        E = np.zeros((8, 8), complex); E[i, j] = 1; basis.append(E)
Mc = np.array([np.concatenate([np.concatenate([(E @ t - t @ E).real.ravel(), (E @ t - t @ E).imag.ravel()]) for t in GEN8])
               for E in basis]).T
s = np.linalg.svd(Mc, compute_uv=False)
print("   complex dim of {X : [X, T_a] = 0 for all PS generators} = %d  (1 = multiples of the identity only: Schur)" %
      (64 - int(np.sum(s > 1e-9))))

print("\nD. order of magnitude (inference): shape term V = kappa v^4 sin^2(2t)/4 on the Schmidt family (sextet fraction),")
print("   one-body term delta v^2 <h> with <h>(t) - <h>(0) = Delta_h sin^2 t (extremal gap Delta_h).")
for kappa in (-1e-3, -1e-2):
    # product (t=0) is a local minimum iff second derivative > 0 : V'' = 2 kappa v^4 + 2 delta Delta_h v^2 > 0
    need = -kappa   # delta*Delta_h/v^2 must exceed |kappa|
    print("   kappa = %.0e (lock sign): need delta*Delta_h > %.0e v^2, i.e. a one-body splitting ~ %.1f%% of v^2" % (kappa, need, 100*need))
