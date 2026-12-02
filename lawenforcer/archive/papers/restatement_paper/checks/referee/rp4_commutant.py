"""rp4: referee checks for Section 7 (Thm 7.1, Cor 7.2, Rem 7.3, Prop 7.4, Cor 7.5)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import sys
sys.path.insert(0, str(_REPO / "code/scripts/_deps"))
import numpy as np
from scipy.linalg import null_space
import itertools

rng = np.random.default_rng(99)
def rc(*s): return rng.normal(size=s) + 1j*rng.normal(size=s)

def Tmat():
    T = np.zeros((16, 8))
    for I in range(4):
        for r in range(2):
            T[I*4 + 2 + r, I*2 + r] = 1
    return T
T = Tmat()
def D_E(phi, H):
    A = np.kron(np.eye(4), np.block([[np.zeros((2, 2)), phi], [phi.conj().T, np.zeros((2, 2))]]))
    M = T @ H @ T.T
    return np.block([[A, M], [M.conj().T, A.conj()]])
def quat(a, b, c, d):
    return np.array([[a + 1j*b, c + 1j*d], [-c + 1j*d, a - 1j*b]])
def pi_rep(m, qL, qR):
    top = np.kron(np.eye(4), np.block([[qL, np.zeros((2, 2))], [np.zeros((2, 2)), qR]]))
    bot = np.kron(m, np.eye(4))
    return np.block([[top, np.zeros((16, 16))], [np.zeros((16, 16)), bot]])
# real basis of A_PS = M4(C) + H_L + H_R  (32 + 4 + 4 = 40)
basis = []
for i in range(4):
    for j in range(4):
        for ph in (1, 1j):
            m = np.zeros((4, 4), complex); m[i, j] = ph
            basis.append(("m", pi_rep(m, np.zeros((2, 2)), np.zeros((2, 2)))))
for k in range(4):
    e = [0, 0, 0, 0]; e[k] = 1
    basis.append(("qL", pi_rep(np.zeros((4, 4)), quat(*e), np.zeros((2, 2)))))
for k in range(4):
    e = [0, 0, 0, 0]; e[k] = 1
    basis.append(("qR", pi_rep(np.zeros((4, 4)), np.zeros((2, 2)), quat(*e))))
def commutant(H):
    D = D_E(np.zeros((2, 2)), H)
    cols = []
    for _, P in basis:
        C = D @ P - P @ D
        cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
    ns = null_space(np.array(cols).T, rcond=1e-10)
    return ns
def center_dim(ns):
    # algebra spanned by the commutant elements; center = elements commuting with all of them
    els = [sum(c*basis[i][1] for i, c in enumerate(v)) for v in ns.T]
    cols = []
    for v in ns.T:
        Z = sum(c*basis[i][1] for i, c in enumerate(v))
        cols.append(np.concatenate([np.concatenate([(Z @ E - E @ Z).real.ravel(), (Z @ E - E @ Z).imag.ravel()]) for E in els]))
    A = np.array(cols).T
    ev = np.linalg.eigvalsh(A.T @ A)
    return int((ev < 1e-9*max(1.0, ev.max())).sum())

print("=== Thm 7.1: commutant dimensions ===")
c, r = rc(4), rc(2)
z = np.kron(c, r)
Hprod = np.outer(z, z)
ns = commutant(Hprod)
print("product square (c x r)(c x r)^T : dim C =", ns.shape[1], "(24);  centre dim =", center_dim(ns), "(C+H+M3(C) has centre dim 2+1+2 = 5)")
S = rc(2, 2); S = S + S.T
print("w=1, S invertible            : dim C =", commutant(np.kron(np.outer(c, c), S)).shape[1], "(23)")
s = rc(2)
print("w=1, S rank one (= product)  : dim C =", commutant(np.kron(np.outer(c, c), np.outer(s, s))).shape[1], "(24)")
def Hcone(X):
    H = np.zeros((8, 8), complex)
    for I in range(4):
        for a in range(2):
            for J in range(4):
                for b in range(2):
                    H[I*2 + a, J*2 + b] = X[J, a]*X[I, b]
    return H
print("cone, rank X = 2             : dim C =", commutant(Hcone(rc(4, 2))).shape[1], "(<= 16)")
print("cone, rank X = 1             : dim C =", commutant(Hcone(np.outer(rc(4), rc(2)))).shape[1], "(24)")
Hr = rc(8, 8); Hr = Hr + Hr.T
print("generic linear H             : dim C =", commutant(Hr).shape[1])
# w = 2 examples
e = np.eye(4)
Hw2 = np.kron(np.outer(e[0], e[0]), np.outer(s, s)) + np.kron(np.outer(e[1], e[1]), np.outer(s, s))
print("w=2, e1e1 x ss + e2e2 x ss   : dim C =", commutant(Hw2).shape[1], "(<= 16)")
# rank-one entangled z z^T
zE = rc(8)
print("rank-one zz^T, z entangled   : dim C =", commutant(np.outer(zE, zE)).shape[1])
# random sparse scan in the standard basis: 1-3 nonzero symmetric entry pairs
Eij = [(i, j) for i in range(8) for j in range(i, 8)]
dims, maxers, viol = [], [], 0
for trial in range(1500):
    k = rng.integers(1, 4)
    sel = rng.choice(len(Eij), size=k, replace=False)
    H = np.zeros((8, 8), complex)
    for t in sel:
        i, j = Eij[t]; v = rc(1)[0]
        H[i, j] += v; H[j, i] += v if i != j else 0
    d = commutant(H).shape[1]
    dims.append(d)
    if d > 24: viol += 1
    if d == 24:
        # check product square: rank one and the Takagi vector has Schmidt rank one
        u, sv, vh = np.linalg.svd(H)
        is_prod = (np.sum(sv > 1e-9) == 1) and np.linalg.matrix_rank(u[:, 0].reshape(4, 2), tol=1e-9) == 1
        maxers.append(is_prod)
print(f"sparse scan (1500): max dim = {max(dims)}, #>24 = {viol}, #dim=24: {len(maxers)}, all product squares: {all(maxers)}")
print("   histogram:", {d: dims.count(d) for d in sorted(set(dims))})

print("\n=== Cor 7.2(d): electric-charge kernel on Sym^2(C^8) ===")
q = np.array([(0.5 if a == 0 else -0.5) + 0.5*(1/3 if I < 3 else -1) for I in range(4) for a in range(2)])
print("charges of right-handed states (I,a):", np.round(q, 6))
cols = []
for (i, j) in Eij:
    Hb = np.zeros((8, 8)); Hb[i, j] = 1; Hb[j, i] = 1
    cols.append((np.diag(q) @ Hb + Hb @ np.diag(q)).ravel())
ker = null_space(np.array(cols).T)
print("dim ker(H -> QH+HQ) =", ker.shape[1], "; kernel entry:", [Eij[k] for k in np.nonzero(np.abs(ker[:, 0]) > 1e-9)[0]], "(nu_R = index 6)")

print("\n=== Rem 7.3: order-one relative to the SM algebra, and the photon condition ===")
# SM algebra (lam, qq, m3) -> A_PS: m4 = diag(m3, lam), qL = qq, qR = diag(lam, conj lam)
def sm_basis():
    out = []
    for ph in (1, 1j):   # lambda
        m4 = np.zeros((4, 4), complex); m4[3, 3] = ph
        out.append(pi_rep(m4, np.zeros((2, 2)), np.diag([ph, np.conj(ph)])))
    for k in range(4):
        ee = [0, 0, 0, 0]; ee[k] = 1
        out.append(pi_rep(np.zeros((4, 4)), quat(*ee), np.zeros((2, 2))))
    for i in range(3):
        for j in range(3):
            for ph in (1, 1j):
                m4 = np.zeros((4, 4), complex); m4[i, j] = ph
                out.append(pi_rep(m4, np.zeros((2, 2)), np.zeros((2, 2))))
    return out
SMB = sm_basis()
def Jconj(X):   # J X J^-1 for J(xi,eta) = (conj eta, conj xi):  diag(Xa_bar, Xp_bar) for block X
    Xp, Xpa, Xap, Xa = X[:16, :16], X[:16, 16:], X[16:, :16], X[16:, 16:]
    return np.block([[Xa.conj(), Xap.conj()], [Xpa.conj(), Xp.conj()]])
Hbasis = []
for (i, j) in Eij:
    for ph in (1, 1j):
        Hb = np.zeros((8, 8), complex); Hb[i, j] = ph; Hb[j, i] = ph
        Hbasis.append(Hb)
Ds = [D_E(np.zeros((2, 2)), Hb) for Hb in Hbasis]
bo = [Jconj(b.conj().T) for b in SMB]
NtN = np.zeros((72, 72))
for a in SMB:
    comms = [D @ a - a @ D for D in Ds]
    for b in bo:
        cols = [np.concatenate([(C @ b - b @ C).real.ravel(), (C @ b - b @ C).imag.ravel()]) for C in comms]
        Am = np.array(cols).T
        NtN += Am.T @ Am
ev, vec = np.linalg.eigh(NtN)
kerdim = int((ev < 1e-9*ev.max()).sum())
kerv = vec[:, ev < 1e-9*ev.max()]
support = sorted({Eij[k//2] for k in np.nonzero(np.abs(kerv).sum(axis=1) > 1e-8)[0]})
names = {0: "u_R", 1: "d_R"}
lab = lambda idx: (["r", "g", "b", "l"][idx//2]) + ("up" if idx % 2 == 0 else "dn")
print("real dim of Majorana H obeying order one for the SM algebra:", kerdim, "(paper: 16)")
print("   supported on entries:", [(lab(i), lab(j)) for (i, j) in support])
print("   order zero check [a, J b* J^-1] = 0:", all(np.allclose(a @ b, b @ a) for a in SMB for b in bo))
# photon condition, two readings of C_F: (lam, lam, 0) and (lam, lam, lam 1_3)
for label, withM3 in (("C_F=(lam,lam,0)", False), ("C_F=(lam,lam,lam 1_3)", True)):
    gens = []
    for ph in (1, 1j):
        m4 = np.diag([ph if withM3 else 0]*3 + [ph]).astype(complex)
        gens.append(pi_rep(m4, np.diag([ph, np.conj(ph)]), np.diag([ph, np.conj(ph)])))
    cols = []
    for Hb, D in zip(Hbasis, Ds):
        cols.append(np.concatenate([np.concatenate([(D @ g - g @ D).real.ravel(), (D @ g - g @ D).imag.ravel()]) for g in gens]))
    kk = null_space(np.array(cols).T, rcond=1e-10)
    sup = sorted({Eij[k//2] for k in np.nonzero(np.abs(kk).sum(axis=1) > 1e-8)[0]})
    print(f"photon condition {label:22s}: real dim {kk.shape[1]}, entries {[(lab(i), lab(j)) for (i, j) in sup]}")

print("\n=== Prop 7.4: gauge dressing ===")
def gellmann(n):
    out = []
    for i in range(n):
        for j in range(i+1, n):
            M = np.zeros((n, n), complex); M[i, j] = M[j, i] = 1; out.append(M)
            M = np.zeros((n, n), complex); M[i, j] = -1j; M[j, i] = 1j; out.append(M)
    for k in range(1, n):
        M = np.zeros((n, n), complex)
        M[np.arange(k), np.arange(k)] = 1; M[k, k] = -k
        out.append(M*np.sqrt(2/(k*(k+1))))
    return [x/2 for x in out]   # tr T_A T_B = delta/2
T4 = gellmann(4); T2 = gellmann(2)
print("normalisation tr T_A T_B = delta/2:", np.allclose([[np.trace(a @ b) for b in T4] for a in T4], np.eye(15)/2))
print("Casimirs: C2(4) =", np.round(sum(t @ t for t in T4)[0, 0].real, 6), " C2(2) =", np.round(sum(t @ t for t in T2)[0, 0].real, 6))
def dress(H, g4=1.0, gR=1.0):
    out = np.zeros_like(H)
    for t in T4:
        G = np.kron(t, np.eye(2)); out += g4**2*G @ H @ G.T
    for t in T2:
        G = np.kron(np.eye(4), t); out += gR**2*G @ H @ G.T
    return out
def sw_col(H):   # H_{(i a)(j b)} -> H_{(j a)(i b)}
    return H.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)
def sw_wk(H):
    return H.reshape(4, 2, 4, 2).transpose(0, 3, 2, 1).reshape(8, 8)
def P10(H): return 0.25*(H + sw_col(H) + sw_wk(H) + sw_col(sw_wk(H)))
def P6(H): return 0.25*(H - sw_col(H) - sw_wk(H) + sw_col(sw_wk(H)))
for g4, gR in ((1.0, 1.0), (0.7, 1.3)):
    Hs = rc(8, 8); Hs = Hs + Hs.T
    c10 = 3/8*g4**2 + 1/4*gR**2; c6 = -5/8*g4**2 - 3/4*gR**2
    a10 = dress(P10(Hs), g4, gR); a6 = dress(P6(Hs), g4, gR)
    print(f"g4={g4}, gR={gR}: D(P10 H) = c10 P10 H: {np.allclose(a10, c10*P10(Hs))};  D(P6 H) = c6 P6 H: {np.allclose(a6, c6*P6(Hs))};"
          f"  P10+P6 = id on Sym^2: {np.allclose(P10(Hs) + P6(Hs), Hs)}")
    # Casimir-derived scalars
    C = {"4": 15/8, "10": 9/2, "6": 5/2, "2": 3/4, "3": 2.0, "1": 0.0}
    print(f"      from Casimirs: c10 = {0.5*(C['10']-2*C['4'])*g4**2 + 0.5*(C['3']-2*C['2'])*gR**2:.6f} (paper {c10:.6f}),"
          f" c6 = {0.5*(C['6']-2*C['4'])*g4**2 + 0.5*(C['1']-2*C['2'])*gR**2:.6f} (paper {c6:.6f})")
# minor formula and ranks
zz = rc(4, 2); zv = zz.reshape(-1); Hz = np.outer(zv, zv)
minor_ok = all(np.isclose(P6(Hz)[i*2 + al, j*2 + be], 0.5*(zz[i, al]*zz[j, be] - zz[j, al]*zz[i, be])) for i in range(4) for j in range(4) for al in range(2) for be in range(2))
print("(P6 zz^T) entries = half the 2x2 minors:", minor_ok)
for eps in (1e-3, -0.05, 0.2):
    zp = np.kron(rc(4), rc(2))
    rp = np.linalg.matrix_rank(np.outer(zp, zp) + eps*dress(np.outer(zp, zp)), tol=1e-9)
    ze = rc(8); He = np.outer(ze, ze)
    re_ = np.linalg.matrix_rank(He + eps*dress(He), tol=1e-9)
    print(f"eps={eps:+.3f}: rank(H+eps D(H)) product -> {rp}, entangled -> {re_}")
# 2x2 block determinants in the Schmidt basis
a, b, kap = 0.8 + 0.3j, -0.5 + 0.9j, 0.37
B1 = np.array([[a*a, a*b*(1 + kap/2)], [a*b*(1 + kap/2), b*b]]); B2 = np.array([[0, -kap*a*b/2], [-kap*a*b/2, 0]])
print("det B1 =", np.round(np.linalg.det(B1), 12), " formula -a^2b^2 kappa(1+kappa/4) =", np.round(-a*a*b*b*kap*(1 + kap/4), 12))
print("det B2 =", np.round(np.linalg.det(B2), 12), " formula -kappa^2 a^2 b^2/4 =", np.round(-kap*kap*a*a*b*b/4, 12))
# direct: bracket H + kappa P6 H for z = a e1f1 + b e2f2
zS = np.zeros((4, 2), complex); zS[0, 0] = a; zS[1, 1] = b
Hs2 = np.outer(zS.reshape(-1), zS.reshape(-1)); Br = Hs2 + kap*P6(Hs2)
idx = [0*2 + 0, 1*2 + 1, 0*2 + 1, 1*2 + 0]   # e1f1, e2f2, e1f2, e2f1
print("bracket in basis (e1f1,e2f2,e1f2,e2f1):\n", np.round(Br[np.ix_(idx, idx)], 10))
print("bracket zero outside these 4 vectors:", np.allclose(np.delete(np.delete(Br, idx, 0), idx, 1), 0) and np.allclose(np.delete(Br, idx, 0), 0))
print("kappa = eps(c6-c10)/(1+eps c10) with c6-c10 = -(g4^2+gR^2): check at g4=0.7,gR=1.3:",
      np.isclose((-5/8*0.49 - 3/4*1.69) - (3/8*0.49 + 1/4*1.69), -(0.49 + 1.69)))
