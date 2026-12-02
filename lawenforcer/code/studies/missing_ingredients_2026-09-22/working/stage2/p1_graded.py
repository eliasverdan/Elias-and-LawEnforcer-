"""P1 stage 2: graded / weighted / family-graded / super traces on the one-family (and three-family)
CCvS Pati-Salam finite space, same conventions as SR/scripts/dynamics_model_III.py (DE, T, finitegen),
re-implemented here in numpy (no corpus import, no file writes outside this folder).

Outputs (printed): for a weight operator eps commuting with the PS gauge action,
  (a) (alpha, eta, kappa) of the Majorana quartic tr(eps D^4) on the composite cone slice
      X = x e_(3,0) + y e_(0,1), z = x^2 + y^2, d = x^2 y^2
  (b) gauge kinetic weights tr(eps rho(T)^2) for su(4), su(2)_L, su(2)_R
  (c) scalar kinetic weights tr(eps dD dD) for Majorana and bidoublet directions
  (d) Higgs quartic, Majorana-Higgs portal (up / down doublet at the nu_R slot)
as exact linear functions of the four sector weights (pL, pR, aL, aR), then family gradings,
exact (untruncated) flat-space functional along rays, super-trace counting, D-term / vector shapes.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys, itertools
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from fractions import Fraction
np.set_printoptions(precision=5, suppress=True, linewidth=150)
rng = np.random.default_rng(7)

def kron(*a):
    out = np.array([[1.0+0j]])
    for x in a: out = np.kron(out, x)
    return out
def dag(A): return A.conj().T
def E(n, i, j):
    M = np.zeros((n, n), complex); M[i, j] = 1; return M
# ---- conventions of dynamics_model_III ----
T = np.zeros((16, 8), complex)
for i in range(4):
    for a in range(2):
        T[4*i+2+a, 2*i+a] = 1
def composite(X):  # H_(ia),(jb) = X_(j a) X_(i b)   (index 2*i+a)
    H = np.zeros((8, 8), complex)
    for i in range(4):
        for a in range(2):
            for j in range(4):
                for b in range(2):
                    H[2*i+a, 2*j+b] = X[j, a]*X[i, b]
    return H
def DE(phi, H, K=None, Y=None):
    """one family if K,Y None; else family matrices K (Majorana, sym nf x nf), Y (Dirac nf x nf)"""
    h = np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]])
    A = kron(np.eye(4), h); M = T @ H @ T.T
    if K is None:
        return np.block([[A, M], [dag(M), A.conj()]])
    nf = K.shape[0]
    hA = kron(np.eye(4), np.block([[np.zeros((2, 2)), phi], [dag(phi), np.zeros((2, 2))]]))
    # Dirac block with family matrix: phi (x) Y on L->R, phi^dag (x) Y^dag on R->L
    hY = np.zeros((4*nf, 4*nf), complex)
    hY[:2*nf, 2*nf:] = np.kron(phi, Y); hY[2*nf:, :2*nf] = np.kron(dag(phi), dag(Y))
    # reorder: we build particle space as colour(4) x [weak(4) x family(nf)] with weak blocks (L1 L2 R1 R2)
    # hY is in basis (weak L (2) x fam, weak R (2) x fam) = weak(4) x fam since L block first. OK.
    Ap = np.kron(np.eye(4), hY)
    Tf = np.kron(T, np.eye(nf))  # R slots x family
    # T acts on colour x weak (16); with family appended to weak index: index (4i+w)*nf+f matches kron(T,I)
    Mp = Tf @ np.kron(H, K) @ Tf.T
    return np.block([[Ap, Mp], [dag(Mp), Ap.conj()]])
def sun(n):
    g = []
    for i in range(n):
        for j in range(i+1, n):
            g.append(E(n, i, j) - E(n, j, i)); g.append(1j*(E(n, i, j) + E(n, j, i)))
    for i in range(n-1):
        g.append(1j*(E(n, i, i) - E(n, i+1, i+1)))
    return g
def finitegen(c, l, r, nf=1):
    p = kron(c, np.eye(4)) + kron(np.eye(4), np.block([[l, np.zeros((2, 2))], [np.zeros((2, 2)), r]]))
    p = np.kron(p, np.eye(nf))
    return np.block([[p, np.zeros_like(p)], [np.zeros_like(p), p.conj()]])
Z2, Z4 = np.zeros((2, 2)), np.zeros((4, 4))
G4 = [finitegen(a, Z2, Z2) for a in sun(4)]
GL = [finitegen(Z4, a, Z2) for a in sun(2)]
GR = [finitegen(Z4, Z2, a) for a in sun(2)]

def sector_proj(nf=1):
    """indicator matrices of the four PS-isotypic sectors pL, pR, aL, aR"""
    out = {}
    for name, (blk, wk) in {'pL': (0, (0, 1)), 'pR': (0, (2, 3)), 'aL': (1, (0, 1)), 'aR': (1, (2, 3))}.items():
        v = np.zeros(32*nf)
        for i in range(4):
            for w in wk:
                for f in range(nf):
                    v[blk*16*nf + (4*i + w)*nf + f] = 1
        out[name] = np.diag(v).astype(complex)
    return out
SP = sector_proj()
names = ['pL', 'pR', 'aL', 'aR']

# ---- check: the sector projectors are the full commutant of the gauge action (one family) ----
def commutant_dim(gens, n):
    rows = []
    for g in gens:
        # vec(gX - Xg) = (I (x) g - g^T (x) I) vec(X)
        rows.append(np.kron(np.eye(n), g) - np.kron(g.T, np.eye(n)))
    A = np.vstack(rows)
    s = np.linalg.svd(A, compute_uv=False)
    return int(np.sum(s < 1e-9)) + max(0, n*n - A.shape[1])
cd = commutant_dim(G4 + GL + GR, 32)
print("CHECK commutant of PS gauge action on H_F (one family), complex dim =", cd, "(expect 4: sectors pL,pR,aL,aR)")
for P in SP.values():
    assert all(np.allclose(P @ g, g @ P) for g in G4 + GL + GR)
print("CHECK sector projectors commute with all PS generators: True")
# gauge invariance of D: D(g.phi, g.H) = [rho(g), D]
def variation(phi, H, c, l, r):
    A = kron(c, np.eye(2)) + kron(np.eye(4), r)
    return l @ phi - phi @ r, A @ H + H @ A.T
phi0 = rng.normal(size=(2, 2)) + 1j*rng.normal(size=(2, 2)); X0r = rng.normal(size=(4, 2)) + 1j*rng.normal(size=(4, 2)); H0 = composite(X0r)
c, l, r = sun(4)[3]*0.7 + sun(4)[10]*0.2, sun(2)[1], sun(2)[2]*0.4
dphi, dH = variation(phi0, H0, c, l, r)
g = finitegen(c, l, r)
lhs = DE(dphi, dH); rhs = g @ DE(phi0, H0) - DE(phi0, H0) @ g
print("CHECK covariance D(g.phi,g.H) = [rho(g),D]:", np.allclose(lhs, rhs), " (sign convention check; else try +)", np.allclose(lhs, -rhs))

# ---- (a) Majorana quartic shape on the cone, per sector ----
def cone_X(x, y):
    X = np.zeros((4, 2), complex); X[3, 0] = x; X[0, 1] = y; return X
def fit_shape(fun, n=14):
    rows, vals = [], []
    for _ in range(n):
        x, y = rng.uniform(0.3, 1.4, 2)
        zz, d = x*x + y*y, x*x*y*y
        rows.append([zz**4, zz*zz*d, d*d]); vals.append(fun(x, y))
    sol, *_ = np.linalg.lstsq(np.array(rows), np.array(vals), rcond=None)
    res = np.max(np.abs(np.array(rows) @ sol - np.array(vals)))
    return sol, res
def frac(v, den=64):
    return str(Fraction(v).limit_denominator(den))
print("\n(a) Majorana quartic tr(P_s D_F^4) on the cone, per sector s (alpha, eta, kappa), residual:")
maj = {}
for s in names:
    sol, res = fit_shape(lambda x, y, s=s: np.trace(SP[s] @ np.linalg.matrix_power(DE(np.zeros((2, 2)), composite(cone_X(x, y))), 4)).real)
    maj[s] = sol
    print(f"   {s}: ({frac(sol[0])}, {frac(sol[1])}, {frac(sol[2])})  resid {res:.1e}")
tot = sum(maj.values())
print(f"   eps = 1 (sum): ({frac(tot[0])}, {frac(tot[1])}, {frac(tot[2])}); normalised eta/alpha = {tot[1]/tot[0]:.6f}, kappa/alpha = {tot[2]/tot[0]:.6f}  [CONSISTENCY: expect (1,-4,4)]")

# ---- (b) gauge kinetic weights ----
print("\n(b) gauge kinetic weights  -tr(P_s rho(T)^2) summed over generators / number of generators:")
gk = {}
for s in names:
    gk[s] = [(-sum(np.trace(SP[s] @ t @ t) for t in G)/len(G)).real for G in (G4, GL, GR)]
    print(f"   {s}: su(4) {gk[s][0]:.3f}  su(2)_L {gk[s][1]:.3f}  su(2)_R {gk[s][2]:.3f}")

# ---- (c) scalar kinetic weights tr(P_s dD dD) ----
print("\n(c) scalar kinetic weights tr(P_s dD dD) for unit directions:")
dMaj = DE(np.zeros((2, 2)), composite(cone_X(1, 0)))  # radial Majorana direction at nu_R slot (quadratic in X; use H direction)
Hdir = np.zeros((8, 8), complex); Hdir[6, 6] = 1  # nu_R nu_R entry (i=3,a=0 -> 6)
dMaj = DE(np.zeros((2, 2)), Hdir)
Hsp = np.zeros((8, 8), complex); Hsp[1, 6] = Hsp[6, 1] = 1  # a mixed (colour 0 R-down , lepton R-up) direction
dMaj2 = DE(np.zeros((2, 2)), Hsp)
phid = np.zeros((2, 2), complex); phid[0, 0] = 1
dPhi = DE(phid, np.zeros((8, 8)))
kin = {}
for s in names:
    kin[s] = [np.trace(SP[s] @ D @ D).real for D in (dMaj, dMaj2, dPhi)]
    print(f"   {s}: Majorana(nu_R nu_R) {kin[s][0]:.3f}  Majorana(off-diag) {kin[s][1]:.3f}  bidoublet {kin[s][2]:.3f}")

# ---- (d) Higgs quartic and Majorana-Higgs portal at the nu_R slot ----
print("\n(d) Higgs quartic and portal (bidoublet phi, H = w^2 * composite(e_(3,0)), w=1):")
Hnu = composite(cone_X(1, 0))
def portal_form(W):
    """quadratic form in the 4 complex phi entries of the mixed quartic tr(W (D(phi,H)^4 - D(phi,0)^4 - D(0,H)^4)) at O(phi^2)"""
    basis = []
    for i in range(2):
        for j in range(2):
            for ph in (1, 1j):
                m = np.zeros((2, 2), complex); m[i, j] = ph; basis.append(m)
    n = len(basis); Q = np.zeros((n, n))
    def f(p):
        return np.trace(W @ (np.linalg.matrix_power(DE(p, Hnu), 4) - np.linalg.matrix_power(DE(p, 0*Hnu), 4) - np.linalg.matrix_power(DE(0*p, Hnu), 4))).real
    t = 1e-3
    for a in range(n):
        for b in range(n):
            Q[a, b] = (f(t*(basis[a]+basis[b])) - f(t*(basis[a]-basis[b])))/(4*t*t)
    return Q
for s in names:
    Q = portal_form(SP[s])
    # columns: phi[:,0] couples to R index 0 (nu_R/u_R) = 'up-type', phi[:,1] to R index 1 = 'down-type'
    up = Q[0, 0] + Q[4, 4]; dn = Q[2, 2] + Q[6, 6]
    hq = np.trace(SP[s] @ np.linalg.matrix_power(DE(phid, 0*Hnu), 4)).real
    print(f"   {s}: portal diag up-col {Q[0,0]:.3f},{Q[4,4]:.3f}  down-col {Q[2,2]:.3f},{Q[6,6]:.3f} ; Higgs quartic tr(P D(phi_11)^4) {hq:.3f}")
Qtot = sum(portal_form(SP[s]) for s in names)
print("   eps=1 portal diag:", np.round(np.diag(Qtot), 4), " (expect up-type column positive = heavy, down-type 0)")
