"""ref_indep.py -- REFEREE's independent re-derivation for Test FPS (29 Oct 2026).

Does NOT import fps_engine, fps_run or fps_vacuum. Everything here is written from the protocol's sec. 2.1 Lagrangian:
  L = (D_l h_mn)^+ (D^l h^mn) - 2 (D^m h_mn)^+ (D_l h^ln) + [(D^m h_mn)^+ (D^n h) + (D^n h)^+ (D^m h_mn)]
      - (D_l h)^+ (D^l h) - m^2 (h^+_mn h^mn - h^+ h) + i g alpha h^+_ml F^mn h_n^l ,    D = d - i g A^a T^a,
  eta = diag(1,-1,-1,-1), gauge field -1/2 tr F F, Feynman gauge.
Choices that differ from the engine on purpose:
  * every tensor is stored with UPPER indices (the engine stores lower ones);
  * vertices are hand-derived (below) and validated against an independent Lagrangian evaluator by a
    cube-root-of-unity multilinear filter (the engine uses a +-1 sign filter);
  * the propagator is the explicit Pi/(q^2 - m^2) (the engine inverts K numerically);
  * spin-2 polarisations from sympy Clebsch-Gordan coefficients, with the Jacob-Wick phase (-1)^(s-lambda) for the
    second particle;
  * Wigner d from the explicit factorial sum;
  * SU(2) colour handled with explicit 2x2 matrices, epsilon^{abc}, and an SVD of the full colour matrix
    (the engine uses colour-ordered amplitudes and a Casimir-channel formula).
m = 1, g = 1 inside the amplitudes (every 2 -> 2 amplitude is proportional to g^2).
"""
import sys, math, pathlib, itertools
HERE = pathlib.Path(__file__).resolve().parent
DEPS = HERE.parent.parent.parent / 'scripts' / '_deps'
if str(DEPS) not in sys.path:
    sys.path.insert(0, str(DEPS))
import numpy as np

ED = np.array([1., -1., -1., -1.])          # diagonal of eta (= eta^-1)


# ----------------------------------------------------------------------------------------- contractions (upper)
def dot(a, b):                 # a^m eta_mn b^n
    return np.sum(a * ED * b, axis=-1)


def uT(u, T):                  # (u.T)^n = u^m eta_mk T^kn   -> upper vector
    return np.einsum('...m,...mn->...n', u * ED, T)


def uTv(u, T, v):              # u^m eta_mk T^kl eta_ln v^n
    return np.einsum('...m,...mn,...n->...', u * ED, T, v * ED)


def ddot(A, B):                # A^mn eta eta B^mn
    return np.einsum('...mn,...mn->...', A * ED[:, None] * ED[None, :], B)


def tr(T):                     # eta_mn T^mn
    return np.einsum('...mm->...', T * ED[None, :])


# ----------------------------------------------------------------------------------------- hand-derived vertices
def V3(Tb, pb, T, p, e, k, alpha):
    """Coefficient of (hbar-wave)(h-wave)(A-wave) in L, colour stripped (the colour matrix multiplies it).
    Incoming momenta; hbar = Tb e^{-i pb x}, h = T e^{-i p x}, A = e e^{-i k x}. Upper-index Tb, T, e, pb, p, k."""
    ep, epb = dot(e, p), dot(e, pb)
    t1 = (ep - epb) * ddot(Tb, T)
    t2 = -2. * (dot(uT(e, Tb), uT(p, T)) - dot(uT(pb, Tb), uT(e, T)))
    t3 = (uTv(e, Tb, p) - uTv(pb, Tb, e)) * tr(T) + tr(Tb) * (uTv(p, T, e) - uTv(e, T, pb))
    t4 = -(ep - epb) * tr(Tb) * tr(T)
    dip = dot(uT(k, Tb), uT(e, T)) - dot(uT(e, Tb), uT(k, T))
    return t1 + t2 + t3 + t4 + alpha * dip


def Q4(Tb, T, eL, eR, alpha):
    """Coefficient of hbar T^L T^R h (eL the gauge wave next to hbar), colour stripped."""
    LR = dot(eL, eR)
    q = LR * ddot(Tb, T) - 2. * dot(uT(eL, Tb), uT(eR, T)) + uTv(eL, Tb, eR) * tr(T) + tr(Tb) * uTv(eL, T, eR) \
        - LR * tr(Tb) * tr(T)
    dip = dot(uT(eL, Tb), uT(eR, T)) - dot(uT(eR, Tb), uT(eL, T))
    return q + alpha * dip


def YM3(e1, k1, e2, k2, e3, k3):
    """Coefficient of A^{a1}(e1,k1) A^{a2}(e2,k2) A^{a3}(e3,k3) in -1/4 F^a F^a, divided by f^{a1 a2 a3}:
    i [ (e1.e2)((k2-k1).e3) + (e2.e3)((k3-k2).e1) + (e3.e1)((k1-k3).e2) ]  (from L3 = -f (d_m A^a_n) A^bm A^cn)."""
    return 1j * (dot(e1, e2) * dot(k2 - k1, e3) + dot(e2, e3) * dot(k3 - k2, e1) + dot(e3, e1) * dot(k1 - k3, e2))


# ----------------------------------------------------------------------------------------- independent L evaluator
def lagrangian(hb_waves, h_waves, A_waves, alpha, m=1.0, with_ym=False, nc=None):
    """Evaluate L at x = 0 for superpositions of plane waves. Waves: (coef, upper tensor or vector, upper momentum,
    colour object). hbar colour: row vector (nc,); h colour: column vector (nc,); A colour: matrix (nc, nc)."""
    if nc is None:
        nc = len(h_waves[0][3]) if h_waves else A_waves[0][3].shape[0]
    h = np.zeros((4, 4, nc), complex); dh = np.zeros((4, 4, 4, nc), complex)       # dh[l, m, n, c] = d_l h^mn
    hb = np.zeros((4, 4, nc), complex); dhb = np.zeros((4, 4, 4, nc), complex)
    for c, T, p, col in h_waves:
        f = c * np.einsum('mn,c->mnc', T, col)
        h = h + f
        dh = dh + np.einsum('l,mnc->lmnc', -1j * ED * p, f)
    for c, T, p, row in hb_waves:
        f = c * np.einsum('mn,c->mnc', T, row)
        hb = hb + f
        dhb = dhb + np.einsum('l,mnc->lmnc', -1j * ED * p, f)
    A = np.zeros((4, nc, nc), complex); dA = np.zeros((4, 4, nc, nc), complex)       # A[m] = A^m (upper)
    for c, e, k, M in A_waves:
        A = A + c * np.einsum('m,ij->mij', e, M)
        dA = dA + c * np.einsum('l,m,ij->lmij', -1j * ED * k, e, M)                # dA[l, m] = d_l A^m
    Al = A * ED[:, None, None]                                                      # A_l (lower)
    Dh = dh - 1j * np.einsum('lij,mnj->lmni', Al, h)                               # D_l h^mn  (colour i)
    Dhb = dhb + 1j * np.einsum('mnj,lji->lmni', hb, Al)                            # (D_l h)^+ ^mn (row colour i)
    T1 = np.einsum('l,m,n,lmnc,lmnc->', ED, ED, ED, Dhb, Dh)
    divb_low = ED[:, None] * np.einsum('mmnc->nc', Dhb)                            # (D^m hbar_mn), lower n
    div_up = np.einsum('mmnc->nc', Dh)                                              # D_l h^ln, upper n
    T2 = -2. * np.einsum('nc,nc->', divb_low, div_up)
    trDh = np.einsum('a,laac->lc', ED, Dh)                                         # D_l h, lower l
    trDhb = np.einsum('a,laac->lc', ED, Dhb)
    T3 = np.einsum('nc,n,nc->', divb_low, ED, trDh) + np.einsum('n,nc,nc->', ED, trDhb, ED[:, None] * div_up)
    T4 = -np.einsum('l,lc,lc->', ED, trDhb, trDh)
    hl = h * ED[:, None, None] * ED[None, :, None]
    Lm = -m * m * (np.einsum('mnc,mnc->', hb, hl) - np.einsum('m,mmc->c', ED, hb) @ np.einsum('m,mmc->c', ED, h))
    dAl = dA * ED[None, :, None, None]                                              # d_l A_m
    Fl = dAl - np.transpose(dAl, (1, 0, 2, 3)) - 1j * (np.einsum('mij,njk->mnik', Al, Al)
                                                       - np.einsum('nij,mjk->mnik', Al, Al))
    Ld = 1j * alpha * np.einsum('l,mlc,mncd,nld->', ED, hb, Fl, h)                 # i a hbar_ml F^mn h_n^l
    L = T1 + T2 + T3 + T4 + Lm + Ld
    if with_ym:
        L = L - 0.5 * np.einsum('m,n,mnij,mnji->', ED, ED, Fl, Fl)
    return L


def multilinear_cuberoot(fun, n):
    """Coefficient of c_1 ... c_n (each to the first power) of a polynomial with degree <= 2 in every c_i and
    total degree <= n + 1 (cube-root-of-unity filter: picks exponents = 1 mod 3)."""
    w = np.exp(2j * math.pi / 3)
    tot = 0
    for js in itertools.product(range(3), repeat=n):
        cs = [w ** j for j in js]
        tot = tot + fun(cs) * w ** (-sum(js))
    return tot / 3 ** n


# ----------------------------------------------------------------------------------------- polarisations
def _cg_table():
    from sympy.physics.quantum.cg import CG
    from sympy import S
    tab = {}
    for M in range(-2, 3):
        for m1 in (-1, 0, 1):
            m2 = M - m1
            if abs(m2) <= 1:
                tab[(M, m1, m2)] = float(CG(S(1), S(m1), S(1), S(m2), S(2), S(M)).doit())
    return tab


CG2 = _cg_table()


def Ry(th):
    c, s = math.cos(th), math.sin(th)
    R = np.eye(4)
    R[1, 1], R[1, 3], R[3, 1], R[3, 3] = c, s, -s, c
    return R


def spin1_z(pm, E, m=1.0):
    """Helicity states along +z (Condon-Shortley spherical basis, boosted): upper index."""
    return {1: np.array([0, -1, -1j, 0]) / math.sqrt(2), 0: np.array([pm / m, 0, 0, E / m], complex),
            -1: np.array([0, 1, -1j, 0]) / math.sqrt(2)}


def spin2_z(pm, E, m=1.0):
    v = spin1_z(pm, E, m)
    out = {}
    for M in range(-2, 3):
        T = np.zeros((4, 4), complex)
        for (MM, m1, m2), c in CG2.items():
            if MM == M:
                T = T + c * np.outer(v[m1], v[m2])
        out[M] = T
    return out


HELS2 = (2, 1, 0, -1, -2)
HELS1 = (1, -1)


def pol_spin2(R, pm, E, second=False):
    """(5, 4, 4) upper-index polarisations, helicities 2..-2, for a particle along R zhat.
    second=True: Jacob-Wick particle 2, |-z, l> = (-1)^(s-l) R_y(pi) |z, l>, then R."""
    t = spin2_z(pm, E)
    out = []
    for l in HELS2:
        if second:
            Rp = R @ Ry(math.pi)
            out.append((-1) ** (2 - l) * Rp @ t[l] @ Rp.T)
        else:
            out.append(R @ t[l] @ R.T)
    return np.array(out)


def pol_photon(R, second=False):
    """(2, 4) helicity +1, -1 upper vectors along R zhat (particle 2: along -R zhat, phase (-1)^(1-l))."""
    v = {1: np.array([0, -1, -1j, 0]) / math.sqrt(2), -1: np.array([0, 1, -1j, 0]) / math.sqrt(2)}
    out = []
    for l in HELS1:
        if second:
            out.append((-1) ** (1 - l) * (R @ Ry(math.pi)) @ v[l])
        else:
            out.append(R @ v[l])
    return np.array(out)


def Pi_up(q, m=1.0):
    q = np.asarray(q)
    P = np.diag(ED) - np.einsum('...a,...b->...ab', q, q) / m ** 2           # P^ab = eta^ab - q^a q^b / m^2
    return 0.5 * (np.einsum('...ac,...bd->...abcd', P, P) + np.einsum('...ad,...bc->...abcd', P, P)) \
        - np.einsum('...ab,...cd->...abcd', P, P) / 3.


# ----------------------------------------------------------------------------------------- amplitudes
UNITS = np.eye(4).astype(complex)                                               # UNITS[mu] = upper e_(mu)
EMAT = np.zeros((4, 4, 4, 4), complex)                                          # EMAT[r, s] = unit matrix E^(rs)
for r_ in range(4):
    for s_ in range(4):
        EMAT[r_, s_, r_, s_] = 1.


def kinematics(rs, th, m=1.0):
    E = rs / 2.
    pm = math.sqrt(E * E - m * m)
    p1 = np.array([E, 0, 0, pm])
    p2 = np.array([E, 0, 0, -pm])
    n = np.stack([np.zeros_like(th), np.sin(th), np.zeros_like(th), np.cos(th)], -1)
    k1 = E * (np.array([1., 0, 0, 0]) + n)
    k2 = E * (np.array([1., 0, 0, 0]) - n)
    return E, pm, p1, p2, k1, k2


def X_hbar_slot(T, p, e, k, qin, alpha):
    """X[..., r, s] with V3(Tb, qin, T, p, e, k) = sum_rs X_rs Tb^rs for symmetric Tb. T (..., 4, 4); p, e, k, qin
    (..., 4) broadcastable."""
    Tb = EMAT                                                                      # (4, 4 | 4, 4)
    X = V3(Tb, qin[..., None, None, :], T[..., None, None, :, :], p[..., None, None, :],
           e[..., None, None, :], k[..., None, None, :], alpha)
    return 0.5 * (X + np.swapaxes(X, -1, -2))


def Y_h_slot(Tb, pb, e, k, qin, alpha):
    T = EMAT
    Y = V3(Tb[..., None, None, :, :], pb[..., None, None, :], T, qin[..., None, None, :],
           e[..., None, None, :], k[..., None, None, :], alpha)
    return 0.5 * (Y + np.swapaxes(Y, -1, -2))


def annihilation(rs, th, alpha, ward=None):
    """h(p1, l1) hbar(p2, l2) -> V^a(k1, s1) V^b(k2, s2), colour-stripped pieces, each (N, 5, 5, 2, 2) indexed
    [theta, l1, l2, s1, s2]:
      'A1' = coefficient of (T^a T^b)_{ji}  (V2 emitted first from the h line, plus the contact with V1 next to hbar),
      'A2' = coefficient of (T^b T^a)_{ji},
      'S'  = coefficient of f^{abc} (T^c)_{ji} (s-channel gauge boson; zero for U(1)).
    ward = 'k1' replaces V1's polarisation by its momentum."""
    th = np.atleast_1d(th).astype(float)
    N = len(th)
    E, pm, p1, p2, k1, k2 = kinematics(rs, th)
    eps1 = pol_spin2(np.eye(4), pm, E)                                   # incoming h (h slot)
    eps2 = pol_spin2(np.eye(4), pm, E, second=True)                     # incoming hbar (hbar slot, unconjugated)
    e1 = np.conj(np.array([pol_photon(Ry(t)) for t in th]))              # (N, 2, 4), outgoing V1
    e2 = np.conj(np.array([pol_photon(Ry(t), second=True) for t in th]))
    if ward == 'k1':
        e1 = np.broadcast_to(k1[:, None, :], e1.shape).astype(complex)
    if ward == 'k2':
        e2 = np.broadcast_to(k2[:, None, :], e2.shape).astype(complex)

    def exchange(ea, ka, eb, kb):
        q = p1[None, :] - ka                                             # internal momentum from the h vertex
        X = X_hbar_slot(eps1[None, :, None], p1[None, None, None], ea[:, None, :, :], -ka[:, None, None, :],
                        -q[:, None, None, :], alpha)                      # (N, 5[l1], 2[sa], 4, 4)
        Y = Y_h_slot(eps2[None, :, None], p2[None, None, None], eb[:, None, :, :], -kb[:, None, None, :],
                     q[:, None, None, :], alpha)                          # (N, 5[l2], 2[sb], 4, 4)
        P = Pi_up(q)                                                     # (N, 4, 4, 4, 4)
        den = dot(q, q) - 1.
        return -np.einsum('nixrs,nrsab,njyab->nijxy', X, P, Y) / den[:, None, None, None, None]

    Mt = exchange(e1, k1, e2, k2)                                        # [n, l1, l2, s1, s2]; colour T^b T^a
    Mu = np.swapaxes(exchange(e2, k2, e1, k1), -1, -2)                   # colour T^a T^b
    Tb = eps2[None, None, :, None, None]
    Tt = eps1[None, :, None, None, None]
    cA = Q4(Tb, Tt, e1[:, None, None, :, None, :], e2[:, None, None, None, :, :], alpha)   # T^a T^b
    cB = Q4(Tb, Tt, e2[:, None, None, None, :, :], e1[:, None, None, :, None, :], alpha)   # T^b T^a
    # s-channel: current J_mu (coefficient of A^mu) and the YM vertex W_nu (coefficient of f^{c a b} A^{c nu})
    P12 = p1 + p2
    J = V3(eps2[None, :, None, :, :], p2, eps1[:, None, None, :, :], p1, UNITS[None, None, :, :], -P12, alpha)
    #   J[l1, l2, mu]
    W = YM3(UNITS[None, None, None, :, :], P12, e1[:, :, None, None, :], -k1[:, None, None, None, :],
            e2[:, None, :, None, :], -k2[:, None, None, None, :])         # (N, 2[s1], 2[s2], 4[nu])
    s = rs * rs
    S = np.einsum('ijm,m,nxym->nijxy', J, ED, W) / s                      # coefficient of f^{cab} T^c = f^{abc} T^c
    return {'A1': Mu + cA, 'A2': Mt + cB, 'S': S}, dict(E=E, pm=pm, p1=p1, p2=p2, k1=k1, k2=k2)


def hh_s(rs, th, alpha):
    """h(p1,l1) hbar(p2,l2) -> V* -> h'(p3,l3) hbar'(p4,l4), s-channel only, colour stripped: (N, 5, 5, 5, 5)."""
    th = np.atleast_1d(th).astype(float)
    E, pm, p1, p2, _, _ = kinematics(rs, th)
    n = np.stack([np.zeros_like(th), np.sin(th), np.zeros_like(th), np.cos(th)], -1)
    p3 = np.concatenate([np.full((len(th), 1), E), pm * n[:, 1:]], -1)
    p4 = np.concatenate([np.full((len(th), 1), E), -pm * n[:, 1:]], -1)
    eps1 = pol_spin2(np.eye(4), pm, E)
    eps2 = pol_spin2(np.eye(4), pm, E, second=True)
    eps3 = np.conj(np.array([pol_spin2(Ry(t), pm, E) for t in th]))               # outgoing h' (hbar slot)
    eps4 = np.conj(np.array([pol_spin2(Ry(t), pm, E, second=True) for t in th]))  # outgoing hbar' (h slot)
    P12 = p1 + p2
    J1 = V3(eps2[None, :, None, :, :], p2, eps1[:, None, None, :, :], p1, UNITS[None, None, :, :], -P12, alpha)
    J2 = V3(eps3[:, :, None, None, :, :], -p3[:, None, None, None, :], eps4[:, None, :, None, :, :],
            -p4[:, None, None, None, :], UNITS[None, None, None, :, :], (p3 + p4)[:, None, None, None, :], alpha)
    s = rs * rs
    return np.einsum('ijm,m,nklm->nijkl', J1, ED, J2) / s


# ----------------------------------------------------------------------------------------- Wigner d, partial waves
def wigner_d(j, mp, m, beta):
    """d^j_{m' m}(beta) = <j m'| exp(-i beta J_y) |j m>, explicit Wigner sum (integer j)."""
    beta = np.asarray(beta, float)
    c, s = np.cos(beta / 2), np.sin(beta / 2)
    out = np.zeros_like(beta)
    if abs(mp) > j or abs(m) > j:
        return out
    pref = math.sqrt(math.factorial(j + m) * math.factorial(j - m) * math.factorial(j + mp) * math.factorial(j - mp))
    for k in range(0, 2 * j + 1):
        a1, a2, a3, a4 = j + m - k, k, j - k - mp, k - m + mp
        if min(a1, a2, a3, a4) < 0:
            continue
        coef = (-1) ** (k - m + mp) * pref / (math.factorial(a1) * math.factorial(a2) * math.factorial(a3)
                                              * math.factorial(a4))
        out = out + coef * c ** (2 * j - 2 * k + m - mp) * s ** (2 * k - m + mp)
    return out


def gauss_legendre(n=200):
    x, w = np.polynomial.legendre.leggauss(n)
    return np.arccos(x), w


TH, WT = gauss_legendre(200)
JMAX = 12
DCACHE = {}


def dfun(J, lam, mu):
    key = (J, lam, mu)
    if key not in DCACHE:
        DCACHE[key] = wigner_d(J, lam, mu, TH)
    return DCACHE[key]


def pw_annihilation(M, rs):
    """a^J[l1, l2, s1, s2, ...colour] = sqrt(beta)/(32 pi sqrt 2) int d^J_{l1-l2, s1-s2} M dcos(theta).
    M: (200, 5, 5, 2, 2, ...). Returns dict J -> array (5, 5, 2, 2, ...)."""
    beta = math.sqrt(1 - 4 / rs ** 2)
    pref = math.sqrt(beta) / (32 * math.pi * math.sqrt(2))
    out = {}
    for J in range(JMAX + 1):
        a = np.zeros(M.shape[1:], complex)
        for i, l1 in enumerate(HELS2):
            for j, l2 in enumerate(HELS2):
                for x, s1 in enumerate(HELS1):
                    for y, s2 in enumerate(HELS1):
                        lam, mu = l1 - l2, s1 - s2
                        if J < max(abs(lam), abs(mu)):
                            continue
                        d = dfun(J, lam, mu)
                        a[i, j, x, y] = pref * np.tensordot(WT * d, M[:, i, j, x, y], axes=(0, 0))
        out[J] = a
    return out


def pw_hh(M, rs):
    beta = math.sqrt(1 - 4 / rs ** 2)
    a = np.zeros(M.shape[1:], complex)
    for i, l1 in enumerate(HELS2):
        for j, l2 in enumerate(HELS2):
            for k, l3 in enumerate(HELS2):
                for l, l4 in enumerate(HELS2):
                    lam, mu = l1 - l2, l3 - l4
                    if max(abs(lam), abs(mu)) > 1:
                        continue
                    a[i, j, k, l] = beta / (32 * math.pi) * np.sum(WT * dfun(1, lam, mu) * M[:, i, j, k, l])
    return a


# ----------------------------------------------------------------------------------------- colour
SIG = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
T_SU2 = SIG / 2
EPS3 = np.zeros((3, 3, 3))
for (a_, b_, c_), sg in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1),
                         ((1, 0, 2), -1)):
    EPS3[a_, b_, c_] = sg


def colour_matrix_su2(A1, A2, S):
    """Full amplitude M[..., (a,b), (j,i)] = A1 (T^a T^b)_ji + A2 (T^b T^a)_ji + S eps^{abc} (T^c)_ji."""
    TT = np.einsum('ajm,bmi->abji', T_SU2, T_SU2)                                 # (T^a T^b)_{ji}
    TTr = np.einsum('bjm,ami->abji', T_SU2, T_SU2)                                # (T^b T^a)_{ji}
    ET = np.einsum('abc,cji->abji', EPS3, T_SU2)
    M = (A1[..., None, None, None, None] * TT + A2[..., None, None, None, None] * TTr
         + S[..., None, None, None, None] * ET)
    return M.reshape(M.shape[:-4] + (9, 4))


def F_u1(rs, alpha):
    P, _ = annihilation(rs, TH, alpha)
    M = P['A1'] + P['A2']
    a = pw_annihilation(M, rs)
    best, arg = 0., None
    for J, v in a.items():
        mx = np.abs(v).max()
        if mx > best:
            best, arg = mx, (J,) + np.unravel_index(np.abs(v).argmax(), v.shape)
    return best, arg


def F_su2(rs, alpha):
    P, _ = annihilation(rs, TH, alpha)
    Mc = colour_matrix_su2(P['A1'], P['A2'], P['S'])                                # (200, 5, 5, 2, 2, 9, 4)
    a = pw_annihilation(Mc, rs)
    best, arg = 0., None
    for J, v in a.items():
        sv = np.linalg.svd(v, compute_uv=False)[..., 0]                            # largest singular value
        mx = sv.max()
        if mx > best:
            best, arg = mx, (J,) + np.unravel_index(sv.argmax(), sv.shape)
    return best, arg


def F_hh(rs, alpha, TR=1.0):
    return TR * np.abs(pw_hh(hh_s(rs, TH, alpha), rs)).max()


def unitarity_scale(Ffun, g, lo=2.0001, hi=2000., thr=0.5, ngrid=120):
    """Smallest sqrt(s)/m with g^2 F >= thr: log grid then bisection to 1e-6 relative."""
    xs = np.geomspace(lo, hi, ngrid)
    prev = lo
    for x in xs:
        if g * g * Ffun(x) >= thr:
            a, b = prev, x
            while (b - a) / b > 1e-6:
                mid = 0.5 * (a + b)
                if g * g * Ffun(mid) >= thr:
                    b = mid
                else:
                    a = mid
            return b
        prev = x
    return float('inf')


# ----------------------------------------------------------------------------------------- couplings
def couplings_indep(mu):
    MZ, MR = 91.1876, 4.52e13
    alpha_em_inv, s2w, a_s = 127.952, 0.23122, 0.1180
    a_em = 1 / alpha_em_inv
    a2 = a_em / s2w
    aY = a_em / (1 - s2w)
    a1 = aY * 5 / 3                                         # GUT normalised
    inv0 = {1: 1 / a1, 2: 1 / a2, 3: 1 / a_s}
    b = {1: 41 / 10, 2: -19 / 6, 3: -7.0}                   # d g / d ln mu = b g^3 / 16 pi^2

    def ainv(i, x):
        return inv0[i] - b[i] / (2 * math.pi) * math.log(x / MZ)
    if mu < MR:
        g = {i: math.sqrt(4 * math.pi / ainv(i, mu)) for i in (1, 2, 3)}
        gY = g[1] * math.sqrt(3 / 5)
        return {'g1': g[1], 'g2': g[2], 'g3': g[3], 'e': g[2] * gY / math.hypot(g[2], gY)}
    a4 = ainv(3, MR) - (-14 / 3) / (2 * math.pi) * math.log(mu / MR)
    aL = ainv(2, MR) - (11 / 3) / (2 * math.pi) * math.log(mu / MR)
    return {'g4': math.sqrt(4 * math.pi / a4), 'gL': math.sqrt(4 * math.pi / aL)}
