"""End-to-end vacuum test (E2E_FROZEN.txt): common module. Import-safe: nothing runs or is written on import.

Canonical units of the engine (Lambda = 1). H_c = sum_A q_A Hbasis_A, q in R^72; phi = 0 (the bidoublet enters through
its loop). V_eff = V_tree + V_1 + wall (E2E_FROZEN D2-D4):
  V_tree = m0^2 T + (1/b)[(1 - kappa) S + (kappa/8) T^2],  T = tr G, S = tr G^2, G = H_c H_c^dag;
  V_1 = tr f_v(M_V^2) + tr f_s(Hess V_tree) + 4 tr f_s(a + B_c/(2b)) + tr f_F(yM^2 G).
All gradients are analytic; the H-loop gradient uses tr(f_s'(Hess) dHess), with the third derivatives of V_tree.
"""
import sys
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
RO = HERE.parents[1] / 'rankone_orientation_2026-10' / 'working'
if str(RO) not in sys.path:
    sys.path.insert(0, str(RO))
from ro_common import Hbasis, PSModel, vector_mass2  # noqa: E402  (unchanged record engine module)
import numpy as np  # noqa: E402

G_COUP = 0.53513
GSQ = G_COUP**2
B = 1/(8*GSQ)              # b, the spectral single-trace coefficient (mass-valued units)
YM = np.sqrt(8)*G_COUP     # Majorana Yukawa, yM^2 = 8 g^2 = 1/b
P64 = 64*np.pi**2
K_WALL = 1e4

LAM_GEV, MN_GEV, MR_GEV = 9.766e14, 1.479e14, 4.431e13
W_MN = MN_GEV/LAM_GEV
W_MR = MR_GEV/LAM_GEV

BS = np.array(Hbasis)                          # (72, 8, 8)
BSc = np.conj(BS)
BSd = np.conj(np.transpose(BS, (0, 2, 1)))     # B_A^dag
MODEL = PSModel('complex')
_TH = MODEL.theta[:, :72, :72]
ACT = [X for X in range(_TH.shape[0]) if np.max(np.abs(_TH[X])) > 0]
THH = _TH[ACT]                                 # (18, 72, 72): SU(4) and SU(2)_R generators on H
I72 = np.eye(72)

CONFIGS = {
    'R': dict(mu0=1.0, w=W_MN, a_over_sigma=0.0),
    'M1': dict(mu0=0.5, w=W_MN, a_over_sigma=0.0),
    'M2': dict(mu0=2.0, w=W_MN, a_over_sigma=0.0),
    'W': dict(mu0=1.0, w=W_MR, a_over_sigma=0.0),
    'A': dict(mu0=1.0, w=W_MN, a_over_sigma=1.0),
}


def cfg_params(name):
    c = dict(CONFIGS[name])
    c['mu2'] = c['mu0']**2
    c['sigma'] = c['w']**2/2
    c['a'] = c['a_over_sigma']*c['sigma']
    c['r_w'] = c['w']*np.sqrt(B)          # canonical Takagi value of the D5 vacuum
    return c


# ---------------- coordinates ----------------
def H_of(q):
    return np.tensordot(q, BS, axes=(0, 0))


def q_of_H(H):
    return 2*np.real(np.einsum('aij,ij->a', BSc, H))


def tree_parts(q):
    H = H_of(q)
    G = H @ H.conj().T
    T = float(np.real(np.trace(G)))
    S = float(np.real(np.trace(G @ G)))
    return H, G, T, S


def dtrX(H, X):
    """d/dq_A tr(X G) at fixed Hermitian X: 2 Re tr(H^dag X B_A)."""
    M = H.conj().T @ X
    return 2*np.real(np.einsum('ij,aji->a', M, BS))


# ---------------- one-loop functions ----------------
def _logabs(x, mu2):
    return np.log(np.abs(x)/mu2)


def fs(x, mu2):
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    m = np.abs(x) > 1e-300
    out[m] = x[m]**2*(_logabs(x[m], mu2) - 1.5)/P64
    return out


def dfs(x, mu2):
    x = np.asarray(x, float)
    out = np.zeros_like(x)
    m = np.abs(x) > 1e-300
    out[m] = x[m]*(2*_logabs(x[m], mu2) - 2)/P64
    return out


def fv(x, mu2):
    x = np.clip(np.asarray(x, float), 0, None)
    out = np.zeros_like(x)
    m = x > 1e-300
    out[m] = 3*x[m]**2*(np.log(x[m]/mu2) - 5/6)/P64
    return out


def dfv(x, mu2):
    x = np.clip(np.asarray(x, float), 0, None)
    out = np.zeros_like(x)
    m = x > 1e-300
    out[m] = 3*x[m]*(2*np.log(x[m]/mu2) - 2/3)/P64
    return out


def fF(x, mu2):
    x = np.clip(np.asarray(x, float), 0, None)
    out = np.zeros_like(x)
    m = x > 1e-300
    out[m] = -2*x[m]**2*(np.log(x[m]/mu2) - 1.5)/P64
    return out


def dfF(x, mu2):
    x = np.clip(np.asarray(x, float), 0, None)
    out = np.zeros_like(x)
    m = x > 1e-300
    out[m] = -2*x[m]*(2*np.log(x[m]/mu2) - 2)/P64
    return out


# ---------------- tree ----------------
def V_tree(q, m0sq, kap):
    H, G, T, S = tree_parts(q)
    return m0sq*T + (1/B)*((1 - kap)*S + (kap/8)*T*T)


def grad_tree(q, m0sq, kap):
    H, G, T, S = tree_parts(q)
    dS = 2*dtrX(H, G)
    return m0sq*q + (1/B)*((1 - kap)*dS + (kap/8)*2*T*q)


def hess_tree(q, m0sq, kap):
    H, G, T, S = tree_parts(q)
    Hd = H.conj().T
    dG = BS @ Hd + H[None] @ BSd                               # B_A H^dag + H B_A^dag
    dGf = dG.reshape(72, 64)
    t1 = 2*np.real(dGf @ np.transpose(dG, (0, 2, 1)).reshape(72, 64).T)   # 2 tr(dG_A dG_B)
    GB = np.einsum('ij,ajk->aik', G, BS).reshape(72, 64)
    X = GB @ BSc.reshape(72, 64).T                             # tr(G B_A B_B^dag)
    HS = t1 + 4*np.real(X)
    HD = 2*np.outer(q, q) + 2*T*I72
    return m0sq*I72 + (1/B)*((1 - kap)*HS + (kap/8)*HD)


def hloop_grad_contract(q, kap, W):
    """sum_AB W_AB d Hess_AB / dq_C for the quartic part of V_tree (the mass term has no third derivative)."""
    H, G, T, S = tree_parts(q)
    Hd = H.conj().T
    dG = BS @ Hd + H[None] @ BSd
    Z = np.tensordot(W, dG, axes=(1, 0))                      # Z_A = sum_B W_AB dG_B
    P1 = np.einsum('aij,ajk->ik', Z, BS)                       # sum_A Z_A B_A
    P2 = np.einsum('aij,ajk->ik', BSd, Z)                      # sum_A B_A^dag Z_A
    term1 = 2*(np.einsum('cji,ji->c', BSc, P1) + np.einsum('cij,ji->c', BS, P2))
    Y = np.tensordot(W, BS, axes=(1, 0))                      # Y_A = sum_B W_AB B_B
    R = np.einsum('aij,akj->ik', BS, np.conj(Y))               # sum_A B_A Y_A^dag
    term3 = 4*(np.einsum('cij,ji->c', BS, Hd @ R) + np.einsum('cji,ji->c', BSc, R @ H))
    contrS = np.real(2*term1 + term3)
    contrD = 4*(W @ q) + 2*q*np.trace(W)
    return (1/B)*((1 - kap)*contrS + (kap/8)*contrD)


# ---------------- loop pieces ----------------
def vec_part(q, mu2, grad=True):
    v = np.einsum('xab,b->xa', THH, q)                         # theta_X q
    M2 = GSQ*(v @ v.T)
    e, U = np.linalg.eigh(M2)
    V = float(np.sum(fv(e, mu2)))
    if not grad:
        return V, None
    Fm = (U*dfv(e, mu2)) @ U.T
    u = Fm @ v
    return V, 2*GSQ*np.einsum('xac,xa->c', THH, u)


def ferm_part(q, mu2, grad=True):
    H = H_of(q)
    G = H @ H.conj().T
    e, U = np.linalg.eigh(YM**2*G)
    V = float(np.sum(fF(e, mu2)))
    if not grad:
        return V, None
    Fm = (U*dfF(e, mu2)) @ U.conj().T
    return V, YM**2*dtrX(H, Fm)


def Bc_of(G):
    return sum(G[2*c:2*c+2, 2*c:2*c+2] for c in range(4))


def phi_part(q, mu2, a, grad=True):
    H = H_of(q)
    G = H @ H.conj().T
    M = a*np.eye(2) + Bc_of(G)/(2*B)
    e, U = np.linalg.eigh(M)
    V = float(4*np.sum(fs(e, mu2)))
    if not grad:
        return V, None
    Fphi = (U*dfs(e, mu2)) @ U.conj().T
    X = (2/B)*np.kron(np.eye(4), Fphi)
    return V, dtrX(H, X)


def hloop_part(q, m0sq, kap, mu2, grad=True):
    Hs = hess_tree(q, m0sq, kap)
    e, U = np.linalg.eigh(Hs)
    V = float(np.sum(fs(e, mu2)))
    if not grad:
        return V, None
    W = (U*dfs(e, mu2)) @ U.T
    return V, hloop_grad_contract(q, kap, W)


def wall_part(q, mu2, grad=True):
    H = H_of(q)
    G = H @ H.conj().T
    e, U = np.linalg.eigh(YM**2*G)
    x = np.clip(e - mu2, 0, None)
    V = float(K_WALL*np.sum(x**2))
    if not grad:
        return V, None
    X = (U*(2*K_WALL*x)) @ U.conj().T*YM**2
    return V, dtrX(H, X)


def V_and_grad(q, m0sq, kap, cp, loops=True, hloop=True, wall=True):
    mu2, a = cp['mu2'], cp['a']
    V = V_tree(q, m0sq, kap)
    g = grad_tree(q, m0sq, kap)
    parts = []
    if loops:
        parts += [vec_part(q, mu2), ferm_part(q, mu2), phi_part(q, mu2, a)]
        if hloop:
            parts.append(hloop_part(q, m0sq, kap, mu2))
    if wall:
        parts.append(wall_part(q, mu2))
    for v_, g_ in parts:
        V += v_
        g = g + g_
    return V, g


def pieces(q, m0sq, kap, cp):
    mu2, a = cp['mu2'], cp['a']
    return dict(tree=V_tree(q, m0sq, kap), vec=vec_part(q, mu2, False)[0], ferm=ferm_part(q, mu2, False)[0],
                phi=phi_part(q, mu2, a, False)[0], hloop=hloop_part(q, m0sq, kap, mu2, False)[0],
                wall=wall_part(q, mu2, False)[0])


# ---------------- named points (unit T = 1) ----------------
def _e(i):
    v = np.zeros(8, complex)
    v[i] = 1.0
    return v


def unitT(H):
    return H/np.sqrt(np.real(np.trace(H @ H.conj().T)))


def named_points():
    e = _e
    hE = (e(0) + e(3))/np.sqrt(2)
    v1 = (e(0) + e(3))/np.sqrt(2)
    v2 = (e(4) + e(7))/np.sqrt(2)
    Sx = np.zeros((8, 8), complex)
    Sx[0, 3] = Sx[3, 0] = 1.0
    Sx[1, 2] = Sx[2, 1] = -1.0
    pts = {
        'D5': np.outer(e(6), e(6)),
        'E': np.outer(hE, hE),
        'S_decuplet': np.outer(e(6), e(6)) + np.outer(e(7), e(7)),
        'T_colour2': np.outer(e(0), e(0)) + np.outer(e(2), e(2)),
        'C4_decuplet': sum(np.outer(e(2*c), e(2*c)) for c in range(4)),
        'E_decuplet': np.outer(v1, v1) + np.outer(v2, v2),
        'spread': np.eye(8, dtype=complex),
        'sextet': Sx,
    }
    return {k: unitT(v) for k, v in pts.items()}


QD5 = q_of_H(named_points()['D5'])     # unit T: |q| = sqrt 2


def rank_one_q(delta):
    """Rank-one point with Schmidt weights (x^2, y^2), x^2 y^2 = delta: h = x e_(lep, up) + y e_(colour 0, dn)."""
    y2 = (1 - np.sqrt(max(0.0, 1 - 4*delta)))/2
    h = np.sqrt(1 - y2)*_e(6) + np.sqrt(y2)*_e(1)
    return q_of_H(np.outer(h, h))


# ---------------- classification ----------------
def classify(q, cp):
    H = H_of(q)
    U_, s, Vh = np.linalg.svd(H)
    G = H @ H.conj().T
    T = float(np.real(np.trace(G)))
    ratio = float(s[1]/s[0]) if s[0] > 0 else 1.0
    rank1 = ratio < 1e-4
    sw = np.linalg.svd(U_[:, 0].reshape(4, 2), compute_uv=False)**2
    sw = sw/np.sum(sw)
    delta = float(sw[0]*sw[1])
    G4 = G.reshape(4, 2, 4, 2)
    A = np.einsum('iaja->ij', G4)
    Bm = np.einsum('iaib->ab', G4)
    Hm = H.reshape(4, 2, 4, 2)
    Hs = (Hm - Hm.transpose(2, 1, 0, 3))/2
    sext = float(np.sum(np.abs(Hs)**2)/np.sum(np.abs(H)**2))
    maj = YM*s
    wall = bool(maj[0]**2 > 0.98*cp['mu2'])
    return dict(rank_one=bool(rank1), sigma_ratios=(s/s[0]).round(6).tolist(), delta=delta,
                D5_orbit=bool(rank1 and delta < 1e-6), colour_marg=np.sort(np.linalg.eigvalsh(A)/T)[::-1].round(6).tolist(),
                weak_marg=np.sort(np.linalg.eigvalsh(Bm)/T)[::-1].round(6).tolist(), sextet_frac=sext,
                majorana_masses=maj.round(6).tolist(), wall=wall)
