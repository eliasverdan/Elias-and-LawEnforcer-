# ref_b.py (referee, Lead B). Own code. Part 1 exact (Fractions); part 2 numerical (numpy SVD, tol 1e-9).
# EXPECTATIONS before running:
#  Y1 Casimirs from (lam, lam+2rho)/2: SU(4) 4:15/8, 6:5/2, 10:9/2, 15:4; SU(2) 2:3/4, 3:2.
#     Channel coefficients (g4^2, gL^2, gR^2): RR(6,1,1) (5/4,0,3/2); RR(6,1,3) (5/4,0,-1/2); RR(10,1,1) (-3/4,0,3/2);
#     RR(10,1,3) (-3/4,0,-1/2); LR(1,2,2) (15/4,0,0); LR(15,2,2) (-1/4,0,0). Statistics: Sym^2(4b,1,2) = (10b,1,3)+(6,1,1).
#  Y2 On a rational grid of the simplex: LR(1,2,2) is a MAC iff g4^2 >= (3/5) max(gL^2,gR^2); (10,1,3) never > 0.
#  Y3 Stabilisers in su(4)+su(2)L+su(2)R (dim 21) and invariants in the (10b,1,3) space (dim 30):
#     a nu_R nu_R control: 12, 1 invariant.   b Phi=aligned: 18, 0.   c RR sextet J: 16, 0.   d J_R + J_L + Phi aligned: 13, 0.
#     e k=1, GENERIC complex sextets Sigma_R, Sigma_L plus unitary Phi: stabiliser contains an SU(2)_V: invariants 0.
#     f k=1, generic sextets plus NON-unitary Phi=diag(1,0.4): residual U(1) from the isospins only; the T3R=0
#       component of the triplet is neutral, colour stabiliser small: invariants >= 1  (a challenge to "no product").
#     g k=2, Phi unitary in U(4) but not of the form (2x2) x (family): SU(2)_L x SU(2)_R broken completely, stabiliser 15.
#     h k=2, g plus family-dependent sextets with three independent colour directions: invariants >= 1.
from fractions import Fraction as F
from itertools import product
import numpy as np

# ---------- part 1 ----------
def cas_su4(a):   # Dynkin labels; C2 with T(4)=1/2
    # e-basis weight: x_i = partition minus mean
    lam = [a[0]+a[1]+a[2], a[1]+a[2], a[2], 0]
    m = F(sum(lam), 4); x = [F(l) - m for l in lam]
    rho = [F(3, 2), F(1, 2), F(-1, 2), F(-3, 2)]
    return sum(xi*(xi + 2*r) for xi, r in zip(x, rho))/2
def cas_su2(twoj): return F(twoj, 2)*(F(twoj, 2)+1)
print("Y1 Casimirs SU(4): 4", cas_su4((1,0,0)), " 6", cas_su4((0,1,0)), " 10", cas_su4((2,0,0)), " 15", cas_su4((1,0,1)),
      "| SU(2): 2", cas_su2(1), " 3", cas_su2(2))
c4, c2 = cas_su4((1,0,0)), cas_su2(1)
chan = {}
for nm4, a in (('6', (0,1,0)), ('10', (2,0,0))):
    for nm2, j in (('1', 0), ('3', 2)):
        sym4 = nm4 == '10'; sym2 = nm2 == '3'
        fam = 'sym' if sym4 == sym2 else 'anti'       # total must be symmetric: gauge sym <=> family sym
        co = (2*c4 - cas_su4(a), 2*c2 - cas_su2(j))
        chan[f"RR({nm4},1,{nm2})"] = ((co[0], F(0), co[1]), fam)
        chan[f"LL({nm4},{nm2},1)"] = ((co[0], co[1], F(0)), fam)
chan["LR(1,2,2)"] = ((2*c4 - 0, F(0), F(0)), 'any')
chan["LR(15,2,2)"] = ((2*c4 - cas_su4((1,0,1)), F(0), F(0)), 'any')
for k, v in chan.items(): print("   ", k.ljust(12), [str(x) for x in v[0]], v[1])
# dimension check of the statistics: Sym^2(8) = 36 = 10*3 + 6*1 ; Lambda^2(8) = 28 = 10*1 + 6*3
print("    dims: Sym^2", 10*3 + 6*1, "(=36)  Lambda^2", 10*1 + 6*3, "(=28)")
n = 40; viol = 0; pts = 0; pos10 = 0
for i in range(n+1):
    for j in range(n+1-i):
        g = (F(i, n), F(j, n), F(n-i-j, n)); pts += 1       # (g4^2, gL^2, gR^2)
        for k in (1, 2):
            val = {c: sum(x*y for x, y in zip(co, g)) for c, (co, fam) in chan.items() if k >= 2 or fam != 'anti'}
            mx = max(val.values())
            lr = val["LR(1,2,2)"] == mx
            if lr != (g[0] >= F(3, 5)*max(g[1], g[2])): viol += 1
            if val["RR(10,1,3)"] > 0 or val["LL(10,3,1)"] > 0 or (val["RR(10,1,3)"] == mx): pos10 += 1
            if not lr:
                best = [c for c in val if val[c] == mx]
                if not all(('6' in c and ',1,1)' in c) or (g[0] == 0) for c in best): viol += 1
print(f"Y2 grid points {pts}: violations of the 3/5 rule or of 'otherwise a sextet (6,1,1)' {viol}; points with (10,.,3) attractive or MAC {pos10}")

# ---------- part 2 ----------
def gm():   # su(4) antihermitian basis
    B = []
    for a in range(4):
        for b in range(a+1, 4):
            X = np.zeros((4, 4), complex); X[a, b] = 1; X[b, a] = -1; B.append(X)
            X = np.zeros((4, 4), complex); X[a, b] = 1j; X[b, a] = 1j; B.append(X)
    for a in range(3):
        X = np.zeros((4, 4), complex); X[a, a] = 1j; X[a+1, a+1] = -1j; B.append(X)
    return B
sig = [np.array([[0, 1j], [1j, 0]]), np.array([[0, 1], [-1, 0]], complex), np.array([[1j, 0], [0, -1j]])]
I2, I4 = np.eye(2), np.eye(4)
def gens(k):
    out = []
    Ik = np.eye(k)
    def blk(XL, XR):
        Z = np.zeros((16, 16), complex); Z[:8, :8] = XL; Z[8:, 8:] = XR
        return np.kron(Z, Ik)
    for A in gm(): out.append(blk(np.kron(A, I2), np.kron(A.conj(), I2)))      # 4 on L, 4bar on R
    for s in sig: out.append(blk(np.kron(I4, s), np.zeros((8, 8))))
    for s in sig: out.append(blk(np.zeros((8, 8)), np.kron(I4, s)))
    return out
def nullspace(M, tol=1e-9):
    u, s, vh = np.linalg.svd(M)
    rank = int((s > tol*max(1, s[0] if len(s) else 1)).sum())
    return vh[rank:].conj().T
def stabiliser(M, k):
    gs = gens(k)
    cols = []
    for X in gs:
        C = X.T @ M + M @ X
        cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
    ns = nullspace(np.array(cols).T)
    return [sum(c*X for c, X in zip(v.real, gs)) for v in ns.T]
def inv10(stab, k):
    # invariants N in Sym^2(4bar) x Sym^2(2_R), family-blind: N acts on the R block (8x8), symmetric in colour and in isospin
    bas = []
    for a in range(4):
        for b in range(a, 4):
            S4 = np.zeros((4, 4)); S4[a, b] = S4[b, a] = 1
            for c in range(2):
                for d in range(c, 2):
                    S2 = np.zeros((2, 2)); S2[c, d] = S2[d, c] = 1
                    bas.append(np.kron(S4, S2))
    if not stab: return len(bas), bas
    cols = []
    for N in bas:
        col = []
        for X in stab:
            XR = X[8*k:, 8*k:]
            # family-blind restriction: X = Z (x) 1_k, take Z
            Z = XR.reshape(8, k, 8, k)[:, 0, :, 0]
            col.append((Z.T @ N + N @ Z).ravel())
        cols.append(np.concatenate(col))
    ns = nullspace(np.array(cols).T)
    return ns.shape[1], [sum(c*N for c, N in zip(v, bas)) for v in ns.T]
def Mmat(k, LR=None, RR=None, LL=None):
    M = np.zeros((16*k, 16*k), complex)
    if LL is not None: M[:8*k, :8*k] = LL
    if RR is not None: M[8*k:, 8*k:] = RR
    if LR is not None: M[:8*k, 8*k:] = LR; M[8*k:, :8*k] = LR.T
    assert np.allclose(M, M.T)
    return M
eps = np.array([[0, 1], [-1, 0]], complex)
J = np.kron(eps, I2)                      # symplectic form on colour
rng = np.random.default_rng(20261120)
def rsext():                              # generic complex antisymmetric 4x4
    A = rng.normal(size=(4, 4)) + 1j*rng.normal(size=(4, 4)); return A - A.T
def runit(nn):
    A = rng.normal(size=(nn, nn)) + 1j*rng.normal(size=(nn, nn)); q, _ = np.linalg.qr(A); return q
def report(tag, M, k):
    st = stabiliser(M, k); n, inv = inv10(st, k)
    extra = ""
    if n:
        N = inv[0]; T = N.reshape(4, 2, 4, 2)
        comp = {"T3R=+1": np.abs(T[:, 0, :, 0]).max(), "T3R=0": np.abs(T[:, 0, :, 1]).max(), "T3R=-1": np.abs(T[:, 1, :, 1]).max()}
        extra = " components " + ", ".join(f"{a}:{b:.3f}" for a, b in comp.items())
    print(f"   {tag.ljust(66)} stabiliser dim {len(st):2d}; invariants in (10b,1,3): {n}{extra}")
print("Y3")
nu = np.zeros((8, 8), complex); nu[6, 6] = 1          # colour 4 (lepton), isospin up, squared
report("a control nu_R nu_R", Mmat(1, RR=nu), 1)
report("b Phi aligned (delta_colour x 1)", Mmat(1, LR=np.kron(I4, I2)), 1)
report("c RR sextet J x eps", Mmat(1, RR=np.kron(J, eps)), 1)
report("d RR J + LL J + Phi aligned", Mmat(1, RR=np.kron(J, eps), LL=np.kron(J, eps), LR=np.kron(I4, I2)), 1)
SR, SL = rsext(), rsext()
report("e k=1 generic Sigma_R, Sigma_L, Phi unitary", Mmat(1, RR=np.kron(SR, eps), LL=np.kron(SL, eps), LR=np.kron(I4, runit(2))), 1)
report("e' k=1 generic Sigma_R only", Mmat(1, RR=np.kron(SR, eps)), 1)
report("e'' k=1 generic Sigma_R, Sigma_L", Mmat(1, RR=np.kron(SR, eps), LL=np.kron(SL, eps)), 1)
report("f k=1 generic Sigma_R, Sigma_L, Phi = diag(1,0.4)", Mmat(1, RR=np.kron(SR, eps), LL=np.kron(SL, eps), LR=np.kron(I4, np.diag([1, 0.4]))), 1)
report("f' k=1 J_R, J_L aligned, Phi = diag(1,0.4)", Mmat(1, RR=np.kron(J, eps), LL=np.kron(J, eps), LR=np.kron(I4, np.diag([1, 0.4]))), 1)
report("f'' k=1 Phi = diag(1,0.4) only", Mmat(1, LR=np.kron(I4, np.diag([1, 0.4]))), 1)
k = 2
U4 = runit(4)                                          # acts on (isospin x family)
report("g k=2 Phi generic in U(4) (isospin x family), colour delta", Mmat(2, LR=np.kron(I4, U4)), 2)
report("g0 k=2 Phi = 1 x 1 (aligned)", Mmat(2, LR=np.kron(I4, np.eye(4))), 2)
def famsext():
    S = np.zeros((16, 16), complex)
    for f in ((0, 0), (0, 1), (1, 1)):
        Sf = np.zeros((2, 2)); Sf[f] = Sf[f[::-1]] = 1
        S += np.kron(np.kron(rsext(), eps), Sf)
    return S
FS = famsext()
report("h0 k=2 family-dependent RR sextets only", Mmat(2, RR=FS), 2)
report("h1 k=2 aligned RR sextet J x eps x 1 + generic U(4) Phi", Mmat(2, RR=np.kron(np.kron(J, eps), np.eye(2)), LR=np.kron(I4, U4)), 2)
report("h k=2 family-dependent RR sextets + generic U(4) Phi", Mmat(2, RR=FS, LR=np.kron(I4, U4)), 2)
