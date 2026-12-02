"""P4 referee, check R1-b: independent 32-dim one-family finite space (own conventions) for
 (A) P1's f0-lock table: per PS-isotypic sector s in {pL,pR,aL,aR}: Majorana cone quartic tr(P_s D^4), gauge kinetic
     weights sum_gen tr(P_s rho(T)^2), scalar kinetic weights tr(P_s dD dD), up/down portal at the nu_R Majorana vacuum.
 (B) P2's Q9 (Li-regime finite functional V = -c1 Tr D^4 + c2 (Tr D^2)^2): up vs down quadratic coefficients, EW quartic.
 (C) ADVERSARIAL: Q9 on the FULL (1+15,2,2) Dirac block with a universal PS mass: content of the lightest eigenspace
     (leptoquark hazard) and the tree quartic restricted to it (colour-singlet vs colour-triplet direction).
 (D) the 2x2 (1,2,2)-(15,2,2) mixing condition for a light colour-singlet doublet with a non-tachyonic leptoquark.
H_F = pL + pR + aL + aR, each C^4(colour) x C^2(weak), index 2I + alpha.  D blocks: D[pL,pR] = B, D[pR,pL] = B^dag,
D[aL,aR] = conj(B), D[aR,aL] = B^T, D[aR,pR] = H (symmetric), D[pR,aR] = H^dag.   Lepton = colour index 3, R-up = 0.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[6]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
rng = np.random.default_rng(11)
np.set_printoptions(precision=5, suppress=True, linewidth=160)
SL = {'pL': slice(0, 8), 'pR': slice(8, 16), 'aL': slice(16, 24), 'aR': slice(24, 32)}
names = ['pL', 'pR', 'aL', 'aR']
def Pr(s):
    P = np.zeros((32, 32)); P[SL[s], SL[s]] = np.eye(8); return P
PS_ = {s: Pr(s) for s in names}
def D_of(B, H):
    D = np.zeros((32, 32), complex)
    D[SL['pL'], SL['pR']] = B; D[SL['pR'], SL['pL']] = B.conj().T
    D[SL['aL'], SL['aR']] = B.conj(); D[SL['aR'], SL['aL']] = B.T
    D[SL['aR'], SL['pR']] = H; D[SL['pR'], SL['aR']] = H.conj().T
    return D
def gl(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            A = np.zeros((n, n), complex); A[i, j] = A[j, i] = .5; out.append(A)
            B = np.zeros((n, n), complex); B[i, j] = -.5j; B[j, i] = .5j; out.append(B)
    for k in range(1, n):
        d = np.zeros(n); d[:k] = 1; d[k] = -k; out.append(np.diag(d).astype(complex)/np.sqrt(2*k*(k+1)))
    return out
T4, T2 = gl(4), gl(2); I2, I4 = np.eye(2), np.eye(4)
def rho(tpL, tpR):
    R = np.zeros((32, 32), complex)
    R[SL['pL'], SL['pL']] = tpL; R[SL['pR'], SL['pR']] = tpR
    R[SL['aL'], SL['aL']] = -tpL.conj(); R[SL['aR'], SL['aR']] = -tpR.conj()
    return R
G4 = [rho(np.kron(t, I2), np.kron(t, I2)) for t in T4]
GLg = [rho(np.kron(I4, t), 0*np.eye(8)) for t in T2]
GRg = [rho(0*np.eye(8), np.kron(I4, t)) for t in T2]
# covariance check: for g = exp(i eps T), D(g-transformed fields) = rho(g) D rho(g)^dag  (fields: B -> U_L B U_R^dag, H -> conj(U_R) H U_R^dag)
from scipy.linalg import expm
cL = sum(rng.normal()*t for t in T4); lL = sum(rng.normal()*t for t in T2); rR = sum(rng.normal()*t for t in T2)
UL = expm(1j*(np.kron(cL, I2) + np.kron(I4, lL))); UR = expm(1j*(np.kron(cL, I2) + np.kron(I4, rR)))
B0 = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H0 = rng.normal(size=(8, 8)) + 1j*rng.normal(size=(8, 8)); H0 = H0 + H0.T
Rg = expm(1j*rho(np.kron(cL, I2) + np.kron(I4, lL), np.kron(cL, I2) + np.kron(I4, rR)))
lhs = D_of(UL@B0@UR.conj().T, UR.conj()@H0@UR.conj().T); rhs = Rg@D_of(B0, H0)@Rg.conj().T
print("CHECK gauge covariance of D_F:", np.allclose(lhs, rhs), "; D Hermitian:", np.allclose(D_of(B0, H0), D_of(B0, H0).conj().T))
# commutant of the gauge action
rows = [np.kron(np.eye(32), g) - np.kron(g.T, np.eye(32)) for g in G4 + GLg + GRg]
s = np.linalg.svd(np.vstack(rows), compute_uv=False); print("CHECK commutant dim of PS on H_F:", int(np.sum(s < 1e-9)), "(expect 4)")

def composite(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2): H[2*I+a, 2*J+b] = X[J, a]*X[I, b]
    return H
def inv(X):
    G = X.conj().T@X; return np.real(np.trace(G)), np.real(np.linalg.det(G))
def trP4(P, D): D2 = D@D; return np.real(np.trace(P@D2@D2))
print("\n(A) sector table")
Z8 = np.zeros((8, 8), complex)
for sname in names:
    rows_, vals = [], []
    for _ in range(30):
        X = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); z, d = inv(X)
        rows_.append([z**4, z**2*d, d**2]); vals.append(trP4(PS_[sname], D_of(Z8, composite(X))))
    c = np.linalg.lstsq(np.array(rows_), np.array(vals), rcond=None)[0]
    gk = [np.mean([np.real(np.trace(PS_[sname]@g@g)) for g in grp])*8 for grp in (G4, GLg, GRg)]   # x8: P1 normalisation (per 16 = 2x8 ...)
    Emaj = np.zeros((8, 8), complex); Emaj[2*3+0, 2*3+0] = 1          # nu_R nu_R unit direction
    Eoff = np.zeros((8, 8), complex); Eoff[2*3+0, 2*0+0] = Eoff[2*0+0, 2*3+0] = 1/np.sqrt(2)
    Bbid = np.kron(I4/2, np.array([[1, 0], [0, 0]], complex))       # colour-universal bidoublet, unit norm
    kin = [np.real(np.trace(PS_[sname]@D_of(Z8, E)@D_of(Z8, E))) for E in (Emaj, Eoff)] + [np.real(np.trace(PS_[sname]@D_of(Bbid, Z8)@D_of(Bbid, Z8)))]
    # portal: quadratic coefficient in phi of tr(P_s D^4) at H = e e^T (nu_R), B = I4/2 (x) E_(alpha,a)
    Hn = np.zeros((8, 8), complex); Hn[6, 6] = 1.0
    def portal(alpha, a):
        E = np.zeros((2, 2), complex); E[alpha, a] = 1; Bu = np.kron(I4/2, E); eps = 1e-3
        f = lambda t: trP4(PS_[sname], D_of(t*Bu, Hn))
        return (f(eps) + f(-eps) - 2*f(0))/(2*eps**2) - (trP4(PS_[sname], D_of(eps*Bu, Z8)) + trP4(PS_[sname], D_of(-eps*Bu, Z8)))/(2*eps**2)
    por = [portal(0, 0), portal(1, 0), portal(0, 1), portal(1, 1)]
    print("  %s: cone quartic (a,eta,k) = %s | gauge kin (su4, su2L, su2R) x8 = %s | kin (Maj nu_R, Maj off, bidoublet) = %s | portal up (a=0) %s down (a=1) %s"
          % (sname, np.round(c, 6), np.round(gk, 4), np.round(kin, 4), np.round(por[:2], 4), np.round(por[2:], 4)))
print("  NOTE: gauge weights printed as 8 x mean_gen tr(P_s rho(T)^2); P1 prints (4, 8, 8) with its generator normalisation; ratios are what matter.")

# (B) Q9 on the colour-universal (1,2,2) direction
def TrD2(D): return np.real(np.trace(D@D))
def TrD4(D): D2 = D@D; return np.real(np.trace(D2@D2))
c1, c2 = 1.0, 1.5
VQ9 = lambda D: -c1*TrD4(D) + c2*TrD2(D)**2
Hn = np.zeros((8, 8), complex); Hn[6, 6] = 1.0
def quad(Vf, B, H, eps=1e-4):
    return (Vf(D_of(eps*B, H)) + Vf(D_of(-eps*B, H)) - 2*Vf(D_of(0*B, H)))/(2*eps**2)
Bu = np.kron(I4/2, np.array([[1, 0], [0, 0]], complex)); Bd = np.kron(I4/2, np.array([[0, 0], [0, 1]], complex))
print("\n(B) Q9 V = -Tr D^4 + 1.5 (Tr D^2)^2 at the nu_R Majorana vacuum (|w| = 1): colour-universal up, down quadratic coeffs:",
      np.round([quad(VQ9, Bu, Hn), quad(VQ9, Bd, Hn)], 5), "; spectral +Tr D^4:", np.round([quad(TrD4, Bu, Hn), quad(TrD4, Bd, Hn)], 5))
print("    normalisation: Tr D^2 per unit B = %.3f, per unit H = %.3f (32-dim H_F has both particle and antiparticle copies)" % (TrD2(D_of(Bu, Z8)), TrD2(D_of(Z8, Hn))))
vals = []
for th in np.linspace(0, np.pi/2, 5):
    B = np.kron(I4/2, np.diag([np.cos(th), np.sin(th)]).astype(complex)); vals.append(VQ9(D_of(B, Z8)))
print("    Q9 EW quartic on neutral (cos th, sin th), th = 0..pi/2:", np.round(vals, 5), " (min at rank one = th 0 or pi/2)")
vals = [TrD4(D_of(np.kron(I4/2, np.diag([np.cos(th), np.sin(th)]).astype(complex)), Z8)) for th in np.linspace(0, np.pi/2, 5)]
print("    spectral +Tr D^4 EW quartic on the same line:", np.round(vals, 5), " (min at k_u = k_d)")

# (C) full (1+15,2,2) Dirac block: all 64 complex entries of B (128 real), orthonormal real basis
basis = []
for i in range(8):
    for j in range(8):
        for ph in (1, 1j):
            M = np.zeros((8, 8), complex); M[i, j] = ph; basis.append(M)
nb = len(basis)
def quadform(Vf, H):
    Q = np.zeros((nb, nb))
    base = Vf(D_of(Z8, H))
    for i in range(nb):
        Q[i, i] = quad(Vf, basis[i], H)
    for i in range(nb):
        for j in range(i+1, nb):
            Q[i, j] = Q[j, i] = (quad(Vf, basis[i] + basis[j], H) - Q[i, i] - Q[j, j])/2
    return Q
QQ9 = quadform(VQ9, Hn)
ev, U = np.linalg.eigh(QQ9)
vals_, counts = np.unique(np.round(ev, 6), return_counts=True)
print("\n(C) Q9 quadratic form on the FULL Dirac block (128 real) at the nu_R vacuum (universal PS mass = the c2 double trace only):")
print("    distinct eigenvalues (multiplicity):", list(zip(vals_, counts)))
low = U[:, np.abs(ev - ev.min()) < 1e-6]
# colour content of the lowest eigenspace: index of B entry (row = (I,alpha) left, col = (J,a) right)
w_row = np.zeros(8); w_col = np.zeros(8)
for k in range(low.shape[1]):
    Bk = sum(low[i, k]*basis[i] for i in range(nb))
    w_row += np.sum(np.abs(Bk)**2, axis=1); w_col += np.sum(np.abs(Bk)**2, axis=0)
print("    lowest eigenspace dim %d; weight by LEFT (colour,alpha) index:" % low.shape[1], np.round(w_row/w_row.sum(), 4))
print("    weight by RIGHT (colour,a) index:", np.round(w_col/w_col.sum(), 4), " (index 2I+a; lepton R-up = 6)")
# quartic on the lowest eigenspace: colour-singlet (left colour lepton) vs leptoquark (left colour quark), same norm
def Bdir(Ileft, alpha):
    M = np.zeros((8, 8), complex); M[2*Ileft+alpha, 6] = 1; return M
Hz = Z8
for nm, B in (("colour-singlet  (left lepton, R nu slot)", Bdir(3, 0)), ("leptoquark      (left quark 0, R nu slot)", Bdir(0, 0)),
              ("mixed 1/sqrt2 (singlet + LQ)", (Bdir(3, 0) + Bdir(0, 0))/np.sqrt(2))):
    print("    Q9 at Majorana vacuum, B = t*[%s]: quadratic coeff %.5f ; pure-B quartic Q9(t=1) %.5f ; spectral TrD4 quartic %.5f"
          % (nm, quad(VQ9, B, Hn), VQ9(D_of(B, Hz)), TrD4(D_of(B, Hz))))
# also the Tr D^4 cross terms of fourth order in B at the vacuum (B^4 and B^2 H^2 terms): full V(t) along both directions
for nm, B in (("singlet", Bdir(3, 0)), ("leptoquark", Bdir(0, 0))):
    print("    full Q9 V(t) - V(0) along %s, t = 0.5, 1, 2:" % nm, np.round([VQ9(D_of(t*B, Hn)) - VQ9(D_of(0*B, Hn)) for t in (0.5, 1, 2)], 5))
# spectral sign: the 48-dim null space content
QS = quadform(TrD4, Hn); evS, US = np.linalg.eigh(QS)
vS, cS = np.unique(np.round(evS, 6), return_counts=True)
print("\n    spectral +Tr D^4 quadratic form on the full Dirac block: eigenvalues (mult):", list(zip(vS, cS)))
lowS = US[:, np.abs(evS - evS.min()) < 1e-6]
w_col = np.zeros(8); w_row = np.zeros(8)
for k in range(lowS.shape[1]):
    Bk = sum(lowS[i, k]*basis[i] for i in range(nb)); w_col += np.sum(np.abs(Bk)**2, axis=0); w_row += np.sum(np.abs(Bk)**2, axis=1)
print("    spectral lowest (massless) space dim %d, weight by RIGHT index:" % lowS.shape[1], np.round(w_col/w_col.sum(), 4))
print("    spectral lowest space, weight by LEFT index:", np.round(w_row/w_row.sum(), 4))

# (D) 2x2 colour-singlet block with independent PS masses m1^2 (on (1,2,2)) and m15^2 (on (15,2,2)); Q9 portal P = -c1 * portal
s1 = np.kron(I4/2, np.array([[1, 0], [0, 0]], complex))
s15 = np.kron(np.diag([1, 1, 1, -3]).astype(complex)/np.sqrt(12), np.array([[1, 0], [0, 0]], complex))
def Pform(A, B_):   # bilinear portal form from the SPECTRAL Tr D^4 at the Majorana vacuum (quadratic part minus pure-B part)
    q = lambda M: quad(TrD4, M, Hn) - quad(TrD4, M, Z8)
    return (q(A + B_) - q(A - B_))/4
Pm = np.array([[Pform(a, b) for b in (s1, s15)] for a in (s1, s15)])
Plq = quad(TrD4, Bdir(0, 0), Hn) - quad(TrD4, Bdir(0, 0), Z8)
print("\n(D) spectral portal on (s1, s15) colour-singlet up directions:\n", np.round(Pm, 5), "\n    portal on a leptoquark direction:", round(Plq, 5))
print("    eigenvalues of the 2x2 portal:", np.round(np.linalg.eigvalsh(Pm), 5), "(max = the pure-lepton direction diag(0,0,0,1))")
# Q9: M^2 = diag(m1^2, m15^2) - (c1/..)*Pm  ; leptoquark: m15^2 - c1*Plq.  Tune the singlet light: find m1^2 given m15^2.
for m15 in [Plq*1.0, Plq*1.25, Plq*2.0]:
    # det(diag(m1,m15) - Pm) = 0 -> m1 = Pm11 + Pm12^2/(m15 - Pm22)
    m1 = Pm[0, 0] + Pm[0, 1]**2/(m15 - Pm[1, 1])
    M2 = np.diag([m1, m15]) - Pm
    print("    m15^2 = %.3f (units c1 w^2): tuned m1^2 = %.4f ; singlet-block eigenvalues %s ; leptoquark m^2 = %.4f"
          % (m15, m1, np.round(np.linalg.eigvalsh(M2), 5), m15 - Plq))
print("DONE")
