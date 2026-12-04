"""Test TS-N2: the minimal left-right model for the record's one-loop engine (betacore.py, copied unchanged from
gauge_loop_so77_2026-11-05/w1/). numpy only.

Gauge group SU(3) x SU(2)_L x SU(2)_R x U(1)_{B-L}; factors 'L', 'R', 'B' act on the scalars, '3' on quarks only.
Scalars (20 real canonical coordinates x; complex entries z = (x + i y)/sqrt2):
  P = Phi (2,2,0):   Phi[al,a], x[0:4] = sqrt2 Re (row-major), x[4:8] = sqrt2 Im;      Phi -> U_L Phi U_R^dag
  L = Delta_L (3,1,2): Delta_L = sum_k z_k sigma_k/sqrt2, x[8:11] Re, x[11:14] Im;     Delta -> U Delta U^dag
  R = Delta_R (1,3,2): same, x[14:17], x[17:20].
  |x|^2 = 2 (tr Phi^dag Phi + tr Delta_L^dag Delta_L + tr Delta_R^dag Delta_R).
Generators (unit coupling): L_k: dPhi = i t_k Phi, dDelta_L = i [t_k, Delta_L]; R_k: dPhi = -i Phi t_k,
  dDelta_R = i [t_k, Delta_R]; B = (B-L)/2: dDelta = i Delta, dPhi = 0   (TSN1_PROTOCOL s.2).
Fermions, one family, 16 Weyl: Q_L (c,al) -> 2c+al; Q^c (c,a) -> 6+2c+a; L_L (al) -> 12+al; L^c (a) -> 14+a.
  L = -1/2 psi^T M_F psi + h.c.,
  'ht': -h_t Q_L^T (1_3 (x) conj Phi) Q^c        (no Phi-tilde coupling, as W1)
  'yn': -y_nu L_L^T conj(Phi) L^c
  'f' : -1/2 f [ L^c^T H_R L^c + L_L^T conj(H_L) L_L ],  H = Delta eps  (symmetric 2x2), eps = [[0,1],[-1,0]].
Quartic basis: 27 named real invariants, normalised as the literature's potential (Deshpande et al. form quoted in
working/L_literature.txt L2.1), with L and R parts kept separate and real/imaginary parts separate.
"""
import itertools
import math

import numpy as np

from betacore import Model

RT2 = math.sqrt(2.0)
s1 = np.array([[0, 1], [1, 0]], dtype=complex)
s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
s3 = np.array([[1, 0], [0, -1]], dtype=complex)
SU2 = [s1 / 2, s2 / 2, s3 / 2]
TB = [s1 / RT2, s2 / RT2, s3 / RT2]              # orthonormal traceless basis, tr(TB_i^dag TB_j) = delta
EPS = np.array([[0.0, 1.0], [-1.0, 0.0]])
N = 20
SL = {'P': slice(0, 8), 'L': slice(8, 14), 'R': slice(14, 20)}
GROUPS = ['P', 'L', 'R']

lam = [np.zeros((3, 3), complex) for _ in range(8)]
lam[0][0, 1] = lam[0][1, 0] = 1; lam[1][0, 1] = -1j; lam[1][1, 0] = 1j; lam[2][0, 0] = 1; lam[2][1, 1] = -1
lam[3][0, 2] = lam[3][2, 0] = 1; lam[4][0, 2] = -1j; lam[4][2, 0] = 1j; lam[5][1, 2] = lam[5][2, 1] = 1
lam[6][1, 2] = -1j; lam[6][2, 1] = 1j; lam[7] = np.diag([1, 1, -2]) / np.sqrt(3)
SU3 = [l / 2 for l in lam]


# ---------------------------------------------------------------- fields
def field_tensors():
    DP = np.zeros((N, 2, 2), complex); DL = np.zeros((N, 2, 2), complex); DR = np.zeros((N, 2, 2), complex)
    for k in range(4):
        E = np.zeros((2, 2), complex); E.reshape(-1)[k] = 1.0
        DP[k] = E / RT2; DP[4 + k] = 1j * E / RT2
    for k in range(3):
        DL[8 + k] = TB[k] / RT2; DL[11 + k] = 1j * TB[k] / RT2
        DR[14 + k] = TB[k] / RT2; DR[17 + k] = 1j * TB[k] / RT2
    D = {'P': DP, 'L': DL, 'R': DR}
    D['Pd'] = DP.conj().transpose(0, 2, 1); D['Ld'] = DL.conj().transpose(0, 2, 1); D['Rd'] = DR.conj().transpose(0, 2, 1)
    D['Pt'] = np.einsum('ij,ajk,kl->ail', s2, DP.conj(), s2)          # Phi-tilde = s2 Phi^* s2
    D['Ptd'] = D['Pt'].conj().transpose(0, 2, 1)
    return D


DT = field_tensors()


def fields(x):
    """x (20,) -> (Phi, Delta_L, Delta_R) complex 2x2."""
    return (np.tensordot(x, DT['P'], 1), np.tensordot(x, DT['L'], 1), np.tensordot(x, DT['R'], 1))


def coords(P, L, R):
    x = np.zeros(N)
    p = P.reshape(-1)
    x[0:4] = RT2 * p.real; x[4:8] = RT2 * p.imag
    for k in range(3):
        zl = np.trace(TB[k].conj().T @ L); zr = np.trace(TB[k].conj().T @ R)
        x[8 + k] = RT2 * zl.real; x[11 + k] = RT2 * zl.imag
        x[14 + k] = RT2 * zr.real; x[17 + k] = RT2 * zr.imag
    return x


def gauge_generators():
    """7 real antisymmetric 20x20 matrices (unit coupling), order L1..L3, R1..R3, B; and their factor labels."""
    gens = []; gf = []
    Z = np.zeros((2, 2), complex)
    for kind in ('L', 'R', 'B'):
        for k in range(3 if kind != 'B' else 1):
            t = np.zeros((N, N))
            for j in range(N):
                e = np.zeros(N); e[j] = 1.0
                P, L, R = fields(e)
                if kind == 'L':
                    d = (1j * SU2[k] @ P, 1j * (SU2[k] @ L - L @ SU2[k]), Z)
                elif kind == 'R':
                    d = (-1j * P @ SU2[k], Z, 1j * (SU2[k] @ R - R @ SU2[k]))
                else:
                    d = (Z, 1j * L, 1j * R)
                t[:, j] = coords(*d)
            gens.append(t); gf.append(kind)
    gens = np.array(gens)
    assert np.allclose(gens, -gens.transpose(0, 2, 1), atol=1e-13)
    return gens, gf


# ---------------------------------------------------------------- invariants
# name: (list of traces, each a list of field keys; 're'/'im'; overall factor)
TERMS = [
    ('lam1',   [['Pd', 'P'], ['Pd', 'P']], 're', 1.0),
    ('lam2r',  [['Pt', 'Pd'], ['Pt', 'Pd']], 're', 2.0),
    ('lam2i',  [['Pt', 'Pd'], ['Pt', 'Pd']], 'im', 2.0),
    ('lam3',   [['Pt', 'Pd'], ['Ptd', 'P']], 're', 1.0),
    ('lam4r',  [['Pd', 'P'], ['Pt', 'Pd']], 're', 2.0),
    ('lam4i',  [['Pd', 'P'], ['Pt', 'Pd']], 'im', 2.0),
    ('rho1L',  [['L', 'Ld'], ['L', 'Ld']], 're', 1.0),
    ('rho1R',  [['R', 'Rd'], ['R', 'Rd']], 're', 1.0),
    ('rho2L',  [['L', 'L'], ['Ld', 'Ld']], 're', 1.0),
    ('rho2R',  [['R', 'R'], ['Rd', 'Rd']], 're', 1.0),
    ('rho3',   [['L', 'Ld'], ['R', 'Rd']], 're', 1.0),
    ('rho4r',  [['L', 'L'], ['Rd', 'Rd']], 're', 2.0),
    ('rho4i',  [['L', 'L'], ['Rd', 'Rd']], 'im', 2.0),
    ('al1L',   [['Pd', 'P'], ['L', 'Ld']], 're', 1.0),
    ('al1R',   [['Pd', 'P'], ['R', 'Rd']], 're', 1.0),
    ('al2Lr',  [['L', 'Ld'], ['Pt', 'Pd']], 're', 2.0),
    ('al2Li',  [['L', 'Ld'], ['Pt', 'Pd']], 'im', 2.0),
    ('al2Rr',  [['R', 'Rd'], ['Ptd', 'P']], 're', 2.0),
    ('al2Ri',  [['R', 'Rd'], ['Ptd', 'P']], 'im', 2.0),
    ('al3L',   [['P', 'Pd', 'L', 'Ld']], 're', 1.0),
    ('al3R',   [['Pd', 'P', 'R', 'Rd']], 're', 1.0),
    ('be1r',   [['P', 'R', 'Pd', 'Ld']], 're', 2.0),
    ('be1i',   [['P', 'R', 'Pd', 'Ld']], 'im', 2.0),
    ('be2r',   [['Pt', 'R', 'Pd', 'Ld']], 're', 2.0),
    ('be2i',   [['Pt', 'R', 'Pd', 'Ld']], 'im', 2.0),
    ('be3r',   [['P', 'R', 'Ptd', 'Ld']], 're', 2.0),
    ('be3i',   [['P', 'R', 'Ptd', 'Ld']], 'im', 2.0),
]
NAMES = [t[0] for t in TERMS]
IDX = {n: i for i, n in enumerate(NAMES)}
PERMS = list(itertools.permutations(range(4)))


def term_tensor(traces, part, factor):
    """symmetric real 20^4 tensor T with I(x) = T x x x x."""
    letters = iter('ijklmnopqrstuvw')
    subs = []; ops = []
    slot = 0
    for tr in traces:
        idx = [next(letters) for _ in tr]
        for k, key in enumerate(tr):
            subs.append('abcd'[slot] + idx[k] + idx[(k + 1) % len(tr)]); ops.append(DT[key]); slot += 1
    T = np.einsum(','.join(subs) + '->abcd', *ops, optimize=True)
    T = factor * (T.real if part == 're' else T.imag)
    return sum(T.transpose(p) for p in PERMS) / 24.0


def field_degrees(traces):
    d = {'P': 0, 'L': 0, 'R': 0}
    for tr in traces:
        for key in tr:
            d[key[0]] += 1
    return [d[g] for g in GROUPS]


class TensorBasis:
    """basis object for betacore.Model: val/grad/hess/K/deg/groups from symmetric tensors."""
    def __init__(self, terms=TERMS):
        self.names = [t[0] for t in terms]
        self.K = len(terms)
        self.T = np.array([term_tensor(t[1], t[2], t[3]) for t in terms])       # (K, 20,20,20,20)
        self.T2 = self.T.reshape(self.K, N * N, N * N)
        self.deg = np.array([field_degrees(t[1]) for t in terms])
        self.groups = list(GROUPS)

    def val(self, x):
        w = np.outer(x, x).reshape(-1)
        return (self.T2 @ w) @ w

    def grad(self, x):
        w = np.outer(x, x).reshape(-1)
        return 4.0 * np.einsum('kab,b->ka', (self.T2 @ w).reshape(self.K, N, N), x)

    def hess(self, x):
        w = np.outer(x, x).reshape(-1)
        return 12.0 * (self.T2 @ w).reshape(self.K, N, N)

    def tensor(self, c):
        return np.tensordot(c, self.T, 1)


# ---------------------------------------------------------------- fermions
NF = 16
I3 = np.eye(3)


def yukawa_tensors():
    """unit structures Y_s[a] = dM_F/dx_a, (20, 16, 16) complex symmetric."""
    Y = {s: np.zeros((N, NF, NF), complex) for s in ('ht', 'yn', 'f')}
    for a in range(N):
        e = np.zeros(N); e[a] = 1.0
        P, L, R = fields(e)
        M = np.zeros((NF, NF), complex)
        D = np.kron(I3, P.conj())
        M[0:6, 6:12] = D; M[6:12, 0:6] = D.T
        Y['ht'][a] = M
        M = np.zeros((NF, NF), complex)
        M[12:14, 14:16] = P.conj(); M[14:16, 12:14] = P.conj().T
        Y['yn'][a] = M
        M = np.zeros((NF, NF), complex)
        M[12:14, 12:14] = (L @ EPS).conj(); M[14:16, 14:16] = R @ EPS
        Y['f'][a] = M
    for s in Y:
        assert np.allclose(Y[s], Y[s].transpose(0, 2, 1), atol=1e-14)
    return Y


YT = yukawa_tensors()


def ferm_generators():
    """Hermitian 16x16 generators on one family: list of (factor, G), with psi -> (1 + i theta G) psi."""
    I2 = np.eye(2)
    fg = []
    for T in SU3:
        G = np.zeros((NF, NF), complex); G[0:6, 0:6] = np.kron(T, I2); G[6:12, 6:12] = -np.kron(T.conj(), I2); fg.append(('3', G))
    for T in SU2:
        G = np.zeros((NF, NF), complex); G[0:6, 0:6] = np.kron(I3, T); G[12:14, 12:14] = T; fg.append(('L', G))
    for T in SU2:
        G = np.zeros((NF, NF), complex); G[6:12, 6:12] = -np.kron(I3, T.conj()); G[14:16, 14:16] = -T.conj(); fg.append(('R', G))
    G = np.zeros((NF, NF), complex)
    G[0:6, 0:6] = -np.eye(6) / 6; G[6:12, 6:12] = np.eye(6) / 6; G[12:14, 12:14] = np.eye(2) / 2; G[14:16, 14:16] = -np.eye(2) / 2
    fg.append(('B', G))
    return fg


def build(npts=None, seed=11, verbose=True):
    B = TensorBasis()
    gens, gf = gauge_generators()
    ys = {s: (lambda x, s=s: np.tensordot(x, YT[s], 1)) for s in ('ht', 'yn', 'f')}
    M = Model(B, gens, gf, dict(SL), ys, ferm_generators(), ['L', 'R', 'B'])
    M.fit(npts=npts, seed=seed, verbose=verbose)
    return M


def yukawa_invariance(model):
    """max |M_s(t_A x) + i (G_A^T M_s(x) + M_s(x) G_A)| over generators with a scalar action, structures, 3 points."""
    rng = np.random.default_rng(5)
    worst = 0.0
    fg = [(f, G) for f, G in model.fg if f != '3']
    for _ in range(3):
        x = rng.normal(size=N)
        for A, (f, G) in enumerate(fg):
            for s in model.ys:
                Ms = model.ys[s](x); dM = model.ys[s](model.t[A] @ x)
                worst = max(worst, np.abs(dM + 1j * (G.T @ Ms + Ms @ G)).max())
    for f, G in model.fg:
        if f == '3':
            x = rng.normal(size=N)
            for s in model.ys:
                Ms = model.ys[s](x)
                worst = max(worst, np.abs(G.T @ Ms + Ms @ G).max())
    return worst


def fermion_C2(model, g):
    C2 = np.zeros((NF, NF), complex)
    for f, G in model.fg:
        C2 += g[f] ** 2 * G @ G
    return C2


def gauge_b(model):
    """b_f with 16 pi^2 dg/dt = -b g^3: 11/3 C2(G) - 2/3 S2(Weyl, 3 families) - 1/6 S2(real scalars)."""
    b = {}
    CG = {'3': 3.0, 'L': 2.0, 'R': 2.0, 'B': 0.0}
    for f in ('3', 'L', 'R', 'B'):
        Gs = [G for ff, G in model.fg if ff == f]
        S2F = 3 * np.mean([np.trace(G @ G).real for G in Gs])
        sel = [A for A, ff in enumerate(model.gf) if ff == f]
        S2S = np.mean([-np.trace(model.t[A] @ model.t[A]) for A in sel]) if sel else 0.0
        b[f] = 11 / 3 * CG[f] - 2 / 3 * S2F - 1 / 6 * S2S
    return b


# ---------------------------------------------------------------- named directions and parity
def named_points():
    Z = np.zeros((2, 2), complex)
    e21 = np.array([[0, 0], [1, 0]], complex); e11 = np.array([[1, 0], [0, 0]], complex)
    e12 = np.array([[0, 1], [0, 0]], complex); e22 = np.array([[0, 0], [0, 1]], complex)
    pts = {'NEUTRAL_R': (Z, Z, e21), 'NEUTRAL_L': (Z, e21, Z), 'CB_R': (Z, Z, s3 / RT2), 'CB_L': (Z, s3 / RT2, Z),
           'PHI_11': (e11, Z, Z), 'PHI_12': (e12, Z, Z), 'PHI_21': (e21, Z, Z), 'PHI_22': (e22, Z, Z),
           'PHI_diag': (np.eye(2, dtype=complex) / RT2, Z, Z), 'LR_mix': (Z, e21 / RT2, e21 / RT2),
           'LR_mix_CB': (Z, s3 / 2, s3 / 2)}
    out = {}
    for k, v in pts.items():
        x = coords(*v); out[k] = x / np.linalg.norm(x)
    return out


def parity_P(x):
    """P-type: Phi -> Phi^dag, Delta_L <-> Delta_R."""
    P, L, R = fields(x)
    return coords(P.conj().T, R, L)


def parity_C(x):
    """C-type (the linear symmetry of the Yukawa terms above): Phi -> Phi^T, Delta_L <-> Delta_R^*."""
    P, L, R = fields(x)
    return coords(P.T, R.conj(), L.conj())


def cp(x):
    P, L, R = fields(x)
    return coords(P.conj(), L.conj(), R.conj())


def linmap(fn):
    return np.array([fn(e) for e in np.eye(N)]).T
