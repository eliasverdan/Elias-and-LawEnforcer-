"""P4 referee, check R1-a: independent re-derivation (own conventions, no import of P1/P2 code) of
 (1) single / double trace cone shapes (1,-4,4), (1,0,0) and ||P6 H||^2 proportional to d, over RANDOM X in M_{4x2}(C);
 (2) vector-mass shapes on the cone: tr M_V^2 = 13 z^2 - 8 d (P1 normalisation), tr M_V^4 ~ (33,-88,64), D-term (2.5,-8,0);
 (3) the Peskin-Preskill / Casimir energy on the rank-one U(8) orbit H = w w^T: 13/2 at product w, 11/2 at maximally entangled w
     (P2 T2b), and the sextet fraction.
Conventions (mine): C^8 = C^4 (colour, I) x C^2 (SU(2)_R, a), index 2I+a. Group acts on H in Sym^2(C^8) by H -> g H g^T
(infinitesimally dH = T H + H T^T for T in the complexified algebra; Hermitian generators, tr(T T) = 1/2 in the fundamental).
Cone: H_(Ia),(Jb) = X_(Ja) X_(Ib).  Invariants of X: s = tr X^dag X, p = det X^dag X (= sum |2x2 minors|^2).
Normalisation: z := s (so that z^2 = ||H||^2) and d := p.  [P1 uses the slice X = x e30 + y e01, z = x^2+y^2, d = x^2 y^2: same.]
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
rng = np.random.default_rng(20260922)
np.set_printoptions(precision=6, suppress=True, linewidth=160)

def gellmann_like(n):
    """Hermitian generators of su(n), tr(T_a T_b) = delta/2"""
    out = []
    for i in range(n):
        for j in range(i+1, n):
            A = np.zeros((n, n), complex); A[i, j] = A[j, i] = 0.5; out.append(A)
            B = np.zeros((n, n), complex); B[i, j] = -0.5j; B[j, i] = 0.5j; out.append(B)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k
        out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
T4 = gellmann_like(4); T2 = gellmann_like(2)
for T in T4 + T2:
    assert abs(np.trace(T@T) - 0.5) < 1e-14
GENS = [np.kron(T, np.eye(2)) for T in T4] + [np.kron(np.eye(4), t) for t in T2]   # su(4) + su(2)_R on C^8 (equal couplings)

def composite(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[2*I+a, 2*J+b] = X[J, a]*X[I, b]
    return H
def act(T, H): return T@H + H@T.T
def inner(A, B): return np.real(np.trace(A.conj().T@B))

# projector onto (6,1,1): antisymmetric in colour AND antisymmetric in R (for symmetric H)
def P6(H):
    Ht = H.reshape(4, 2, 4, 2)
    A = (Ht - Ht.transpose(2, 1, 0, 3))/2          # antisymmetrise colour I<->J (keeping a,b)
    return A.reshape(8, 8)
# checks on the projector
Hs = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); Hs = Hs + Hs.T
print("CHECK P6 idempotent:", np.allclose(P6(P6(Hs)), P6(Hs)), " P6 image symmetric:", np.allclose(P6(Hs), P6(Hs).T),
      " commutes with generators:", max(np.max(np.abs(P6(act(T, Hs)) - act(T, P6(Hs)))) for T in GENS) < 1e-12)

def inv(X):
    G = X.conj().T@X
    return np.real(np.trace(G)), np.real(np.linalg.det(G))

def fit3(fun, n=40):
    rows, vals = [], []
    for _ in range(n):
        X = (rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))*rng.uniform(0.3, 1.5)
        z, d = inv(X); rows.append([z**4, z**2*d, d**2]); vals.append(fun(composite(X)))
    A = np.array(rows); v = np.array(vals); c = np.linalg.lstsq(A, v, rcond=None)[0]
    return c, float(np.max(np.abs(A@c - v))/np.max(np.abs(v)))
def fit2(fun, n=40):
    rows, vals = [], []
    for _ in range(n):
        X = (rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)))*rng.uniform(0.3, 1.5)
        z, d = inv(X); rows.append([z**2, d]); vals.append(fun(composite(X)))
    A = np.array(rows); v = np.array(vals); c = np.linalg.lstsq(A, v, rcond=None)[0]
    return c, float(np.max(np.abs(A@c - v))/np.max(np.abs(v)))

single = lambda H: np.real(np.trace(np.linalg.matrix_power(H.conj().T@H, 2)))
double = lambda H: np.real(np.trace(H.conj().T@H))**2
normsq = lambda H: np.real(np.trace(H.conj().T@H))
print("\n(1) cone shapes over random X (basis z^4, z^2 d, d^2 with z = tr X^dag X, d = det X^dag X)")
c, r = fit3(single); print("   single trace tr(H^dag H)^2 :", np.round(c, 8), " resid %.1e   [expect (1,-4,4)]" % r)
c, r = fit3(double); print("   double trace (tr H^dag H)^2:", np.round(c, 8), " resid %.1e   [expect (1,0,0)]" % r)
c, r = fit2(normsq); print("   ||H||^2                    :", np.round(c, 8), " resid %.1e   [expect (1,0)]" % r)
c, r = fit2(lambda H: normsq(P6(H))); print("   ||P6 H||^2                 :", np.round(c, 8), " resid %.1e   [expect (0,c) : prop. to d]" % r)

# (2) vector-mass matrix  (M_V^2)_{ab} = Re <T_a.H, T_b.H>  (g = 1)
def MV2(H):
    V = [act(T, H) for T in GENS]
    return np.array([[inner(A, B) for B in V] for A in V])
c, r = fit2(lambda H: np.trace(MV2(H)))
print("\n(2) tr M_V^2 on cone:", np.round(c, 6), " resid %.1e ; ratio d/z^2 coeff = %.4f  [P1: 13 z^2 - 8 d, ratio -0.6154]" % (r, c[1]/c[0]))
c, r = fit3(lambda H: np.trace(np.linalg.matrix_power(MV2(H), 2)))
print("    tr M_V^4 on cone:", np.round(c/c[0]*33, 5), "(scaled to alpha=33) resid %.1e  eta/alpha = %.5f  [P1: (33,-88,64), -2.6667]" % (r, c[1]/c[0]))
def Dterm(H): return sum(inner(H, act(T, H))**2 for T in GENS)
c, r = fit3(Dterm)
print("    D-term sum_a <H,T_a H>^2 :", np.round(c/c[0]*2.5, 5), "(scaled to alpha=2.5) resid %.1e eta/alpha = %.5f  [P1: (2.5,-8,0), -3.2]" % (r, c[1]/c[0]))
print("    D-term raw coefficients:", np.round(c, 6))

# (3) rank-one U(8) orbit H = w w^T, w in C^8 = C^4 x C^2; product w = c x r vs entangled w = s1 c1 x r1 + s2 c2 x r2
def casimir_energy(H): return sum(normsq(act(T, H)) for T in GENS)/normsq(H)
def nmassive(H):
    ev = np.linalg.eigvalsh(MV2(H)); return int(np.sum(ev > 1e-9*max(1, ev.max())))
print("\n(3) rank-one U(8) orbit: energy sum_a ||T_a H||^2/||H||^2, sextet fraction, tr M_V^4/||H||^4, #massive vectors, tr(H^dag H)^2/||H||^4")
for s2 in [0.0, 0.3, 0.5, 1/np.sqrt(2)]:
    s1 = np.sqrt(1 - s2**2)
    # random orthonormal colour pair and R pair (generic orientation), to show it is orientation independent
    Qc, _ = np.linalg.qr(rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)))
    Qr, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)))
    w = s1*np.kron(Qc[:, 0], Qr[:, 0]) + s2*np.kron(Qc[:, 1], Qr[:, 1])
    H = np.outer(w, w)
    E_ = casimir_energy(H); f6 = normsq(P6(H))/normsq(H); m4 = np.trace(np.linalg.matrix_power(MV2(H), 2))/normsq(H)**2
    print("   s2 = %.4f : energy %.6f  sextet frac %.6f  (6.5 - 4*frac = %.6f)  trMV4 %.5f  massive %d  single-trace/norm^2 %.6f"
          % (s2, E_, f6, 6.5 - 4*f6, m4, nmassive(H), single(H)/normsq(H)**2))
# analytic: sextet fraction of rank-one w w^T with Schmidt coefficients (s1,s2) is 2 s1^2 s2^2 / (1) ... compare
print("   analytic check: sextet fraction of w w^T = s1^2 s2^2 * 2 / (s1^2+s2^2)^2 * ... printed above; max at s1=s2 ->", end=" ")
s1 = s2 = 1/np.sqrt(2); w = s1*np.kron(np.eye(4)[0], np.eye(2)[0]) + s2*np.kron(np.eye(4)[1], np.eye(2)[1]); H = np.outer(w, w)
print("%.6f" % (normsq(P6(H))/normsq(H)))
# where is the SM direction on the cone? rank-one X (d = 0) gives product w = c x r
X = np.zeros((4, 2), complex); X[3, 0] = 1
H = composite(X); print("   cone point X = e_(lepton, R-up): energy %.4f, sextet frac %.4f, rank(H) = %d" % (casimir_energy(H), normsq(P6(H))/normsq(H), np.linalg.matrix_rank(H)))
X = np.zeros((4, 2), complex); X[3, 0] = 1; X[0, 1] = 1
H = composite(X); print("   cone point X = e30 + e01 (d>0): energy %.4f, sextet frac %.4f, rank(H) = %d, delta = d/z^2 = %.3f" % (casimir_energy(H), normsq(P6(H))/normsq(H), np.linalg.matrix_rank(H), inv(X)[1]/inv(X)[0]**2))
print("DONE")
