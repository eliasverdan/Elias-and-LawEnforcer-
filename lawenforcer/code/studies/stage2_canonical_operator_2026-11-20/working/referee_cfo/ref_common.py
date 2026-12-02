# Referee CFO: independent construction (no code shared with c1_*.py / c2_symbols.py).
# Builds: Lorentz reps on vector, Weyl spinors (from Dirac gammas), Sym^2 T* with the DeWitt form, Cl(6,4),
# the half-spin 16 with the induced Lorentz action, source W = Sigma_+ x S+, target W' = Sigma_- x S+,
# irreducible projectors by Casimirs, and one intertwiner per edge (blockwise null space).
import numpy as np, itertools

eta = np.diag([-1.0, 1, 1, 1])
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def null(M, tol=1e-6):
    if M.shape[0] >= M.shape[1]:
        A = M.conj().T @ M
        w, v = np.linalg.eigh(A)
        s = np.sqrt(np.abs(w[::-1])); vh = v[:, ::-1].conj().T
    else:
        u, s, vh = np.linalg.svd(M, full_matrices=True)
    r = int((s > tol * max(1.0, s[0] if len(s) else 1.0)).sum())
    return vh[r:].conj().T, s


def comm(a, b):
    return a @ b - b @ a


# vector rep (contravariant): (L_ab)^mu_nu = d^mu_a eta_{b nu} - d^mu_b eta_{a nu}
def vec_gens():
    out = []
    for a, b in PAIRS:
        L = np.zeros((4, 4))
        for n in range(4):
            L[a, n] += eta[b, n]
            L[b, n] -= eta[a, n]
        out.append(L)
    return out


V = vec_gens()
COV = [-L.T for L in V]  # covector rep

# Dirac gammas, Weyl basis, {g_a,g_b} = 2 eta_ab
s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.array([[1, 0], [0, -1]], dtype=complex)
sig = [s0, sx, sy, sz]
Z2 = np.zeros((2, 2), dtype=complex)
# gamma^mu = [[0, sig^mu],[sigbar^mu, 0]] with signature (-+++): use i factors
gam_up = []
for mu in range(4):
    up = sig[mu] if mu == 0 else sig[mu]
    lo = sig[mu] if mu == 0 else -sig[mu]
    g = np.block([[Z2, up], [lo, Z2]])
    gam_up.append(1j * g)  # (i gamma)^2 flips sign: mostly-plus
for a in range(4):
    for b in range(4):
        assert np.allclose(gam_up[a] @ gam_up[b] + gam_up[b] @ gam_up[a], 2 * np.linalg.inv(eta)[a, b] * np.eye(4))
gam_dn = [sum(eta[a, b] * gam_up[b] for b in range(4)) for a in range(4)]


# spinor rep: find the sign s with D(L_ab) = s/4 [g_a, g_b] making xi_mu gamma^mu an intertwiner
def dirac_gens():
    for sgn in (+1, -1):
        D = [sgn * 0.25 * comm(gam_dn[a], gam_dn[b]) for a, b in PAIRS]
        ok = True
        for L, cov in zip(D, COV):
            for mu in range(4):
                # covector action on index mu: (cov xi)_mu ; intertwiner: sum_mu (cov)_{nu mu}... test
                lhs = comm(L, gam_up[mu])
                rhs = sum(cov[nu, mu] * gam_up[nu] for nu in range(4))
                if not np.allclose(lhs, rhs):
                    ok = False
        if ok:
            return D
    raise RuntimeError("no sign works")


DIR = dirac_gens()
SP = [D[:2, :2] for D in DIR]  # Sigma_+  (upper block)
SM = [D[2:, 2:] for D in DIR]  # Sigma_-
for D in DIR:
    assert np.allclose(D[:2, 2:], 0) and np.allclose(D[2:, :2], 0)
SBAR = [g[2:, :2] for g in gam_up]  # Sigma_+ -> Sigma_-   (index up: sigma(xi) = xi_mu SBAR[mu])
SIGM = [g[:2, 2:] for g in gam_up]  # Sigma_- -> Sigma_+


def check_rep(G, name):
    # structure constants from the vector rep
    for i in range(6):
        for j in range(6):
            c = comm(V[i], V[j])
            # expand c in V
            A = np.array([v.flatten() for v in V]).T
            coef = np.linalg.lstsq(A, c.flatten(), rcond=None)[0]
            assert np.allclose(A @ coef, c.flatten())
            tgt = sum(coef[k] * G[k] for k in range(6))
            assert np.allclose(comm(G[i], G[j]), tgt, atol=1e-9), name
    return True


check_rep(SP, "S+"); check_rep(SM, "S-"); check_rep(COV, "cov")

# Sym^2 T*: basis E_{mu nu}, mu<=nu; action h -> -(L^T h + h L)
IDX = [(m, n) for m in range(4) for n in range(m, 4)]


def sym_basis():
    B = []
    for m, n in IDX:
        E = np.zeros((4, 4))
        E[m, n] = 1; E[n, m] = 1
        B.append(E)
    return B


SB = sym_basis()


def coords(h):
    return np.array([h[m, n] for m, n in IDX])


etainv = np.linalg.inv(eta)


def dewitt(h, k):
    hu = etainv @ h @ etainv
    return np.trace(hu @ k.T) - 0.5 * np.trace(etainv @ h) * np.trace(etainv @ k)


GRAM = np.array([[dewitt(a, b) for b in SB] for a in SB])
SYM = []
for L in V:
    M = np.zeros((10, 10))
    for j, E in enumerate(SB):
        M[:, j] = coords(-(L.T @ E + E @ L))
    SYM.append(M)
check_rep(SYM, "Sym2")
for M in SYM:
    assert np.allclose(M.T @ GRAM + GRAM @ M, 0)
w, U = np.linalg.eigh(GRAM)
SIGNATURE = (int((w > 0).sum()), int((w < 0).sum()))
ON = U / np.sqrt(np.abs(w))  # columns: orthonormal basis
gsign = np.sign(w)
ONinv = np.linalg.inv(ON)
XON = [ONinv @ M @ ON for M in SYM]  # X^a_b

# Cl(6,4) on C^32
def kron(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms:
        out = np.kron(out, m)
    return out


EUC = []
for k in range(5):
    pre = [sz] * k
    post = [s0] * (4 - k)
    EUC.append(kron(*pre, sx, *post))
    EUC.append(kron(*pre, sy, *post))
GAM = [EUC[a] if gsign[a] > 0 else 1j * EUC[a] for a in range(10)]
for a in range(10):
    for b in range(10):
        assert np.allclose(GAM[a] @ GAM[b] + GAM[b] @ GAM[a], 2 * (gsign[a] if a == b else 0) * np.eye(32))
GAMU = [gsign[a] * GAM[a] for a in range(10)]
SPIN32 = []
for X in XON:
    R = np.zeros((32, 32), dtype=complex)
    for a in range(10):
        for b in range(10):
            xab = gsign[a] * X[a, b]
            if abs(xab) > 1e-14:
                R += 0.25 * xab * GAMU[a] @ GAMU[b]
    SPIN32.append(R)
for X, R in zip(XON, SPIN32):
    for c in range(10):
        assert np.allclose(comm(R, GAM[c]), sum(GAM[a] * X[a, c] for a in range(10)), atol=1e-9)
check_rep(SPIN32, "spin32")
CHI = np.eye(32, dtype=complex)
for a in range(10):
    CHI = CHI @ EUC[a]
CHI = CHI / np.sqrt((CHI @ CHI)[0, 0])
ev, evec = np.linalg.eigh((CHI + CHI.conj().T) / 2)
Qp = evec[:, ev > 0]; Qm = evec[:, ev < 0]
S16 = [Qp.conj().T @ R @ Qp for R in SPIN32]
S16m = [Qm.conj().T @ R @ Qm for R in SPIN32]
check_rep(S16, "16")


def casimirs(G):
    # J1 = L23, J2 = -L13, J3 = L12 ; K_i = L0i.  A = (J + iK)/2, B = (J - iK)/2 ; Casimir = -sum A_i^2
    K1, K2, K3, J3, mJ2, J1 = G
    J = [J1, -mJ2, J3]; K = [K1, K2, K3]
    A = [(J[i] + 1j * K[i]) / 2 for i in range(3)]
    B = [(J[i] - 1j * K[i]) / 2 for i in range(3)]
    CA = -sum(a @ a for a in A); CB = -sum(b @ b for b in B)
    CJ = -sum(j @ j for j in J)
    return CA, CB, CJ, J, K


def spin_of(c):
    return round((-1 + np.sqrt(1 + 4 * c.real)) / 2 * 2) / 2


def irreps(G):
    """return list of (label(jA,jB), Vcols, Vinv rows, restricted gens)"""
    CA, CB, CJ, J, K = casimirs(G)
    M = CA + np.pi * CB
    ev, Vm = np.linalg.eig(M)
    Vi = np.linalg.inv(Vm)
    groups = {}
    for i, e in enumerate(ev):
        key = round(e.real, 5)
        groups.setdefault(key, []).append(i)
    out = []
    for key, idx in groups.items():
        Vc = Vm[:, idx]; Vr = Vi[idx, :]
        ca = np.trace(Vr @ CA @ Vc) / len(idx); cb = np.trace(Vr @ CB @ Vc) / len(idx)
        lab = (spin_of(ca), spin_of(cb))
        out.append((lab, Vc, Vr, [Vr @ g @ Vc for g in G]))
    out.sort(key=lambda t: (-t[0][0], -t[0][1]))
    return out


def tens(G1, G2):
    n1 = G1[0].shape[0]; n2 = G2[0].shape[0]
    return [np.kron(a, np.eye(n2)) + np.kron(np.eye(n1), b) for a, b in zip(G1, G2)]


if irreps(SP)[0][0] != (0.5, 0.0):   # make Sigma_+ the (1/2,0) block in the (A,B) labelling used here
    SP, SM = SM, SP
    SBAR, SIGM = SIGM, SBAR
assert irreps(SP)[0][0] == (0.5, 0.0) and irreps(SM)[0][0] == (0.0, 0.5)
W = tens(SP, S16)     # source  Sigma_+ x S+
WT = tens(SM, S16)    # target  Sigma_- x S+
IRS = irreps(W)
IRT = irreps(WT)
SRC = {'a': (2.0, 0.5), 'b': (1.0, 0.5), 'c': (1.0, 1.5), 'd': (0.0, 1.5)}
TGT = {'p': (1.5, 1.0), 'q': (1.5, 0.0), 'r': (0.5, 2.0), 's': (0.5, 1.0)}


def find(irs, lab):
    for t in irs:
        if t[0] == lab:
            return t
    raise KeyError(lab)


def intertwiners(Gs, Gt):
    """null space of Phi: C^4(cov) x s -> t ; returns list of arrays Phi[mu] (dt x ds)"""
    ds = Gs[0].shape[0]; dt = Gt[0].shape[0]
    rows = []
    n = dt * 4 * ds
    for g in range(6):
        src = np.kron(COV[g], np.eye(ds)) + np.kron(np.eye(4), Gs[g])  # on C^4 x s
        # Phi src - Gt Phi = 0 ; vec row-major: Phi (dt x 4ds)
        Mx = np.kron(np.eye(dt), src.T) - np.kron(Gt[g], np.eye(4 * ds))
        rows.append(Mx)
    Mbig = np.vstack(rows)
    N, s = null(Mbig)
    out = []
    for k in range(N.shape[1]):
        Phi = N[:, k].reshape(dt, 4, ds)
        out.append([Phi[:, mu, :] for mu in range(4)])
    return out


def build_edges():
    E = {}
    count = {}
    for sn, sl in SRC.items():
        _, Vc, Vr, Gs = find(IRS, sl)
        for tn, tl in TGT.items():
            _, Tc, Tr, Gt = find(IRT, tl)
            sols = intertwiners(Gs, Gt)
            count[sn + tn] = len(sols)
            if len(sols) == 1:
                E[sn + tn] = [Tc @ sols[0][mu] @ Vr for mu in range(4)]
    return E, count


def proj(irs, lab):
    _, Vc, Vr, _ = find(irs, lab)
    return Vc @ Vr


def symbol(S, xi):
    return sum(xi[mu] * S[mu] for mu in range(4))
