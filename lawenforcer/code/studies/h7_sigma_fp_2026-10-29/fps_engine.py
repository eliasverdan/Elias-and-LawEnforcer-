"""fps_engine.py -- the Part W engine of Test FPS (protocol sec. 2): tree amplitudes of a charged massive field of
spin 0, 1 or 2 with gauge bosons, their partial waves and colour channels.

Conventions (protocol P-SIG): eta = diag(1,-1,-1,-1); momenta are upper-index 4-vectors; field polarisations are
lower-index (A_mu: e_mu; W_mu: e_mu; h_{mu nu}: eps_{mu nu}); D = d - i g A^a T^a. All momenta at a vertex are
incoming; a plane wave X e^{-i p.x} gives d_mu -> -i p_mu. A vertex 'coefficient' is the multilinear coefficient of
the Lagrangian density (not of iL); i M = prod(i * coefficient) * prod(propagators), with <x x-bar> = i K^{-1} for
L_2 = x-bar K x and <A_mu A_nu> = -i eta_{mu nu} / k^2 (Feynman gauge).
The dipole (alpha) or magnetic (kappa) coefficient enters every vertex linearly, so every amplitude is returned as
the three coefficients of 1, alpha, alpha^2 (index 'pow'). Colour: amplitudes are colour-stripped and split into the
colour-ordered A1 (coefficient of T^a T^b) and A2 (coefficient of T^b T^a); for U(1), A = A1 + A2.
m = 1 and g = 1 throughout; every 2 -> 2 amplitude here is exactly proportional to g^2.
"""
import math
import numpy as np
from scipy.special import eval_jacobi

ED = np.array([1., -1., -1., -1.])
ETA = np.diag(ED)
SQ2 = math.sqrt(2.)


# ------------------------------------------------------------------ small tensor helpers (last axes)
def vm(x, M):          # x^m M_{mn} (plain sum over m) -> (..., n)
    return np.matmul(x[..., None, :], M)[..., 0, :]


def mv(M, x):          # M_{mn} x^n -> (..., m)
    return np.matmul(M, x[..., :, None])[..., 0]


def sdot(a, b):        # plain sum over the last axis
    return np.sum(a * b, axis=-1)


def up2(T):
    return T * ED[:, None] * ED[None, :]


def tr2(T):            # eta^{mu nu} T_{mu nu}
    return np.einsum('...mm->...', T * ED[None, :])


def ddot2(A, B):       # A_{mu nu} B^{mu nu}, B lower -> raised
    return np.sum(A * up2(B), axis=(-2, -1))


# ------------------------------------------------------------------ Lorentz transformations on upper vectors
def Ry(th):
    c, s = math.cos(th), math.sin(th)
    return np.array([[1, 0, 0, 0], [0, c, 0, s], [0, 0, 1, 0], [0, -s, 0, c]], dtype=float)


def Rz(ph):
    c, s = math.cos(ph), math.sin(ph)
    return np.array([[1, 0, 0, 0], [0, c, -s, 0], [0, s, c, 0], [0, 0, 0, 1]], dtype=float)


def Ry_batch(ths):
    return np.array([Ry(t) for t in np.atleast_1d(ths)])


# ------------------------------------------------------------------ polarisations
def vec_pols_massive(pm, E, m=1.):
    """Helicity +1, 0, -1 vectors (upper) of a massive spin one moving along +z with |p| = pm."""
    ep = np.array([0, -1, -1j, 0]) / SQ2
    em = np.array([0, 1, -1j, 0]) / SQ2
    e0 = np.array([pm, 0, 0, E], dtype=complex) / m
    return {1: ep, 0: e0, -1: em}


def vec_pols_massless():
    return {1: np.array([0, -1, -1j, 0]) / SQ2, -1: np.array([0, 1, -1j, 0]) / SQ2}


def spin2_from_vecs(v):
    o = np.outer
    return {2: o(v[1], v[1]), 1: (o(v[1], v[0]) + o(v[0], v[1])) / SQ2,
            0: (o(v[1], v[-1]) + o(v[-1], v[1]) + 2 * o(v[0], v[0])) / math.sqrt(6.),
            -1: (o(v[-1], v[0]) + o(v[0], v[-1])) / SQ2, -2: o(v[-1], v[-1])}


class Field:
    """A charged field of spin 0, 1 or 2 (protocol sec. 2.1)."""

    def __init__(self, spin, m=1.):
        self.spin, self.m = spin, m
        if spin == 0:
            self.hels = [0]
            self.basis = np.ones((1,), dtype=complex)
            self.tshape = ()
        elif spin == 1:
            self.hels = [1, 0, -1]
            self.basis = np.eye(4, dtype=complex)
            self.tshape = (4,)
        else:
            self.hels = [2, 1, 0, -1, -2]
            B = []
            for a in range(4):
                for b in range(a, 4):
                    T = np.zeros((4, 4), dtype=complex)
                    if a == b:
                        T[a, a] = 1
                    else:
                        T[a, b] = T[b, a] = 1 / SQ2
                    B.append(T)
            self.basis = np.array(B)
            self.tshape = (4, 4)
        self.nb = self.basis.shape[0]

    # polarisations (lower index), stacked over helicities, for a particle moving along Lam @ zhat
    def pols(self, Lam, pm, E):
        m = self.m
        if self.spin == 0:
            return np.ones((1,), dtype=complex)
        v = vec_pols_massive(pm, E, m)
        v = {k: Lam @ x for k, x in v.items()}
        if self.spin == 1:
            return np.array([x * ED for x in (v[1], v[0], v[-1])])
        t = spin2_from_vecs(v)
        return np.array([up2(t[l]) for l in self.hels])

    # bilinear form K(q) in the orthonormal basis; q (..., 4) upper
    def K(self, q):
        q = np.asarray(q, dtype=float)
        shp = q.shape[:-1]
        qf = q.reshape(-1, 4)
        m2 = self.m ** 2
        q2 = sdot(qf, qf * ED)
        if self.spin == 0:
            K = (q2 - m2)[:, None, None].astype(complex)
        elif self.spin == 1:
            # K_ab = L2(u_a, u_b) = -(q^2 - m^2) eta^{ab} + q^a q^b  (u_a the lower-index unit vectors)
            K = (-(q2 - m2))[:, None, None] * ETA + qf[:, :, None] * qf[:, None, :]
            K = K.astype(complex)
        else:
            B = self.basis
            K = self.L2(B[None, :, None], B[None, None, :], qf[:, None, None, :])
        return K.reshape(shp + (self.nb, self.nb))

    def L2(self, Eb, E, q):
        """spin-2 bilinear: q^2 Eb:E - 2(q.Eb).(q.E) + (q.Eb.q) trE + trEb (q.E.q) - q^2 trEb trE - m^2(Eb:E - trEb trE)"""
        m2 = self.m ** 2
        q2 = sdot(q, q * ED)
        EbE = ddot2(Eb, E)
        tb, te = tr2(Eb), tr2(E)
        qEb = vm(q, Eb)
        qE = vm(q, E) * ED
        qEbq = sdot(qEb, q)
        qEq = sdot(vm(q, E), q)
        return q2 * EbE - 2 * sdot(qEb, qE) + qEbq * te + tb * qEq - q2 * tb * te - m2 * (EbE - tb * te)

    # cubic vertex coefficient (colour-stripped), returns (c0, c1): c = c0 + alpha c1
    def C3(self, Eb, E, e, pb, p, k):
        if self.spin == 0:
            c0 = sdot(e, p) - sdot(pb, e)
            c0 = c0 * Eb * E
            return c0, np.zeros_like(c0)
        if self.spin == 1:
            el = lambda x, y: sdot(x * ED, y)          # eta-contraction of two lower vectors
            ebe, eba, ae = el(Eb, E), el(Eb, e), el(e, E)
            c0 = (sdot(pb, e) * ebe - sdot(pb, E) * eba) - (sdot(e, p) * ebe - sdot(Eb, p) * ae)
            c1 = sdot(Eb, k) * ae - eba * sdot(k, E)
            return c0, c1
        eu = e * ED
        EbE = ddot2(Eb, E)
        tb, te = tr2(Eb), tr2(E)
        vEb_e, vEb_pb, vEb_k = vm(eu, Eb), vm(pb, Eb), vm(k, Eb)            # lower index
        vE_p, vE_e, vE_k = vm(p, E) * ED, vm(eu, E) * ED, vm(k, E) * ED     # upper index
        e_p, pb_e = sdot(e, p), sdot(pb, e)
        t1 = (e_p - pb_e) * EbE
        t2 = -2 * (sdot(vEb_e, vE_p) - sdot(vEb_pb, vE_e))
        t3 = (sdot(vEb_e, p) - sdot(vEb_pb, eu)) * te + tb * (sdot(vm(p, E), eu) - sdot(vm(eu, E), pb))
        t4 = -(e_p - pb_e) * tb * te
        dip = sdot(vEb_k, vE_e) - sdot(vEb_e, vE_k)
        return t1 + t2 + t3 + t4, dip

    # quartic vertex coefficient, slot-ordered: eL on the h-bar side (colour T^L T^R); returns (q0, q1)
    def Q4(self, Eb, E, eL, eR):
        el = lambda x, y: sdot(x * ED, y)
        if self.spin == 0:
            q0 = el(eL, eR) * Eb * E
            return q0, np.zeros_like(q0)
        if self.spin == 1:
            ebe = el(Eb, E)
            q0 = -(el(eL, eR) * ebe - el(eL, E) * el(Eb, eR))
            q1 = el(Eb, eL) * el(eR, E) - el(Eb, eR) * el(eL, E)
            return q0, q1
        eLu, eRu = eL * ED, eR * ED
        EbE = ddot2(Eb, E)
        tb, te = tr2(Eb), tr2(E)
        LR = el(eL, eR)
        vEb_L, vEb_R = vm(eLu, Eb), vm(eRu, Eb)
        vE_L, vE_R = vm(eLu, E) * ED, vm(eRu, E) * ED
        q1_ = LR * EbE
        q2_ = -2 * sdot(vEb_L, vE_R)
        q3_ = sdot(vEb_L, eRu) * te + tb * sdot(vm(eLu, E), eRu)
        q4_ = -LR * tb * te
        qd = sdot(vEb_L, vE_R) - sdot(vEb_R, vE_L)
        return q1_ + q2_ + q3_ + q4_, qd


def ym3(e1, k1, e2, k2, e3, k3):
    """Colour-stripped Yang-Mills cubic coefficient (of f^{a1 a2 a3}) from L3 = -g f^{abc} (d_mu A^a_nu) A^{b mu} A^{c nu}:
    i g sum_perm eps_{ijl} (k_i.e_j)(e_i.e_l)."""
    E = (e1, e2, e3)
    K = (k1, k2, k3)
    out = 0
    for (i, j, l), s in (((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 0, 2), -1)):
        out = out + s * sdot(K[i], E[j]) * sdot(E[i] * ED, E[l])
    return 1j * out


# ------------------------------------------------------------------ polynomial helpers in alpha
def pmul(a, b):          # (a0 + x a1)(b0 + x b1) -> 3 coefficients
    return [a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[1] * b[1]]


def p3(c, n=3):
    c = list(c)
    while len(c) < n:
        c.append(np.zeros_like(c[0]))
    return c


def exchange(Y, Kinv, X, spec):
    """-sum_{IJ} Y_J Kinv_{JI} X_I as an alpha-polynomial; Y, X are (c0, c1) pairs."""
    out = [0, 0, 0]
    for i in range(2):
        for j in range(2):
            out[i + j] = out[i + j] - np.einsum(spec, Y[i], Kinv, X[j])
    return out


# ------------------------------------------------------------------ kinematics of the CM processes
def cm(sqrt_s, thetas, m=1.):
    E = sqrt_s / 2.
    pm = math.sqrt(max(E * E - m * m, 0.))
    th = np.atleast_1d(thetas).astype(float)
    p1 = np.array([E, 0, 0, pm])
    p2 = np.array([E, 0, 0, -pm])
    n = np.stack([np.zeros_like(th), np.sin(th), np.zeros_like(th), np.cos(th)], -1)
    k1 = E * (np.array([1., 0, 0, 0]) + n)
    k2 = E * (np.array([1., 0, 0, 0]) - n)
    return E, pm, p1, p2, k1, k2, th


def photon_pols(Rot):
    """(N, 2, 4) lower-index helicity (+1, -1) vectors of massless bosons along Rot @ zhat; Rot (N, 4, 4)."""
    v = vec_pols_massless()
    return np.stack([np.einsum('nab,b->na', Rot, v[s]) * ED for s in (1, -1)], 1)


def amp_annihilation(F, sqrt_s, thetas, gluon=True, ward=None, kin=False):
    """h(p1) hbar(p2) -> V(k1) V(k2). Returns A1, A2: lists of 3 arrays (pow), shape (N, nl, nl, 2, 2)
    [theta, lambda1, lambda2, sigma1, sigma2]. ward: None, 'k1' or 'k2' (replace that boson's polarisation by k)."""
    E, pm, p1, p2, k1, k2, th = cm(sqrt_s, thetas, F.m)
    N = len(th)
    eps1 = F.pols(np.eye(4), pm, E)                    # incoming h, h slot
    eps2 = F.pols(Ry(math.pi), pm, E)                  # incoming hbar, h-bar slot (unconjugated)
    R3 = Ry_batch(th)
    R4 = np.array([Ry(t) @ Ry(math.pi) for t in th])
    e3 = np.conj(photon_pols(R3))                      # outgoing, conjugated
    e4 = np.conj(photon_pols(R4))
    if ward == 'k1':
        e3 = np.broadcast_to((k1 * ED)[:, None, :], e3.shape).astype(complex)
    if ward == 'k2':
        e4 = np.broadcast_to((k2 * ED)[:, None, :], e4.shape).astype(complex)
    B = F.basis
    ts = F.tshape
    nl, nb = len(F.hels), F.nb
    sh = lambda a, shape: a.reshape(shape + ts) if ts else a.reshape(shape)
    # V1 first (V1 at the vertex of the incoming h): colour T^b T^a -> A2
    q = p1[None, :] - k1
    X = F.C3(sh(B, (1, 1, 1, nb)), sh(eps1, (1, nl, 1, 1)), e3[:, None, :, None, :],
             -q[:, None, None, None, :], p1, -k1[:, None, None, None, :])
    Y = F.C3(sh(eps2, (1, nl, 1, 1)), sh(B, (1, 1, 1, nb)), e4[:, None, :, None, :],
             p2, q[:, None, None, None, :], -k2[:, None, None, None, :])
    Kinv = np.linalg.inv(F.K(q))
    X = [np.broadcast_to(x, (N, nl, 2, nb)) for x in X]
    Y = [np.broadcast_to(y, (N, nl, 2, nb)) for y in Y]
    M12 = exchange(Y, Kinv, X, 'tbsj,tji,tari->tabrs')
    # V2 first: colour T^a T^b -> A1
    q2 = p1[None, :] - k2
    X2 = F.C3(sh(B, (1, 1, 1, nb)), sh(eps1, (1, nl, 1, 1)), e4[:, None, :, None, :],
              -q2[:, None, None, None, :], p1, -k2[:, None, None, None, :])
    Y2 = F.C3(sh(eps2, (1, nl, 1, 1)), sh(B, (1, 1, 1, nb)), e3[:, None, :, None, :],
              p2, q2[:, None, None, None, :], -k1[:, None, None, None, :])
    Kinv2 = np.linalg.inv(F.K(q2))
    X2 = [np.broadcast_to(x, (N, nl, 2, nb)) for x in X2]
    Y2 = [np.broadcast_to(y, (N, nl, 2, nb)) for y in Y2]
    M21 = exchange(Y2, Kinv2, X2, 'tbrj,tji,tasi->tabrs')
    # contact terms
    Eb = sh(eps2, (1, 1, nl, 1, 1))
    Ee = sh(eps1, (1, nl, 1, 1, 1))
    QA1 = F.Q4(Eb, Ee, e3[:, None, None, :, None, :], e4[:, None, None, None, :, :])
    QA2 = F.Q4(Eb, Ee, e4[:, None, None, None, :, :], e3[:, None, None, :, None, :])
    full = (N, nl, nl, 2, 2)
    A1 = [M21[i] + (np.broadcast_to(QA1[i], full) if i < 2 else 0) for i in range(3)]
    A2 = [M12[i] + (np.broadcast_to(QA2[i], full) if i < 2 else 0) for i in range(3)]
    if gluon:
        U = np.eye(4, dtype=complex)
        Z = F.C3(sh(eps2, (1, nl, 1)), sh(eps1, (nl, 1, 1)), U[None, None, :, :], p2, p1, -(p1 + p2))
        W = ym3(e3[:, :, None, None, :], -k1[:, None, None, None, :], e4[:, None, :, None, :],
                -k2[:, None, None, None, :], U[None, None, None, :, :], (k1 + k2)[:, None, None, None, :])
        s = sqrt_s ** 2
        for i in range(2):
            Mg = np.einsum('abp,trsp->tabrs', Z[i] * ED, W) / s
            A1[i] = A1[i] - 1j * Mg
            A2[i] = A2[i] + 1j * Mg
    if kin:
        return A1, A2, dict(p1=p1, p2=p2, k1=k1, k2=k2, e3=e3, e4=e4, eps1=eps1, eps2=eps2)
    return A1, A2


def amp_compton(F, sqrt_s, thetas, gluon=True, ward=None, kin=False):
    """h(p1) V(k1) -> h(p2) V(k2), CM frame: h along +z, V(k1) along -z, outgoing h at angle theta.
    Returns A1 (coefficient of T^a T^b, a = incoming boson), A2 (T^b T^a), shape (N, nl, nl, 2, 2)
    [theta, lambda_in, lambda_out, sigma_in, sigma_out]."""
    m = F.m
    s = sqrt_s ** 2
    kk = (s - m * m) / (2 * sqrt_s)
    Eh = math.sqrt(kk * kk + m * m)
    th = np.atleast_1d(thetas).astype(float)
    N = len(th)
    p1 = np.array([Eh, 0, 0, kk])
    k1 = np.array([kk, 0, 0, -kk])
    n = np.stack([np.zeros_like(th), np.sin(th), np.zeros_like(th), np.cos(th)], -1)
    p2 = np.concatenate([np.full((N, 1), Eh), kk * n[:, 1:]], -1)
    k2 = np.concatenate([np.full((N, 1), kk), -kk * n[:, 1:]], -1)
    eps1 = F.pols(np.eye(4), kk, Eh)                                   # incoming h, h slot
    R2 = Ry_batch(th)
    eps2 = np.conj(np.array([F.pols(R, kk, Eh) for R in R2]))         # outgoing h, h-bar slot (N, nl, ...)
    v = vec_pols_massless()
    e1 = np.stack([(Ry(math.pi) @ v[s_]) * ED for s_ in (1, -1)])     # incoming boson along -z (2, 4)
    R4 = np.array([Ry(t) @ Ry(math.pi) for t in th])
    e2 = np.conj(photon_pols(R4))                                      # outgoing boson along -n
    if ward == 'k1':
        e1 = np.broadcast_to(k1 * ED, e1.shape).astype(complex)
    if ward == 'k2':
        e2 = np.broadcast_to((k2 * ED)[:, None, :], e2.shape).astype(complex)
    B, ts, nl, nb = F.basis, F.tshape, len(F.hels), F.nb
    sh = lambda a, shape: a.reshape(shape + ts) if ts else a.reshape(shape)
    full = (N, nl, nl, 2, 2)
    # s-channel: absorb a first -> T^b T^a (A2)
    q = p1 + k1
    X = F.C3(sh(B, (1, 1, 1, nb)), sh(eps1, (1, nl, 1, 1)), e1[None, None, :, None, :], -q, p1, k1)
    Y = F.C3(sh(eps2, (N, nl, 1, 1)), sh(B, (1, 1, 1, nb)), e2[:, None, :, None, :],
             -p2[:, None, None, None, :], q, -k2[:, None, None, None, :])
    Kinv = np.linalg.inv(F.K(np.broadcast_to(q, (N, 4))))
    X = [np.broadcast_to(x, (N, nl, 2, nb)) for x in X]
    Y = [np.broadcast_to(y, (N, nl, 2, nb)) for y in Y]
    Ms = exchange(Y, Kinv, X, 'tbsj,tji,tari->tabrs')
    # u-channel: emit b first -> T^a T^b (A1)
    qu = p1[None, :] - k2
    X2 = F.C3(sh(B, (1, 1, 1, nb)), sh(eps1, (1, nl, 1, 1)), e2[:, None, :, None, :],
              -qu[:, None, None, None, :], p1, -k2[:, None, None, None, :])
    Y2 = F.C3(sh(eps2, (N, nl, 1, 1)), sh(B, (1, 1, 1, nb)), e1[None, None, :, None, :],
              -p2[:, None, None, None, :], qu[:, None, None, None, :], k1)
    Kinv2 = np.linalg.inv(F.K(qu))
    X2 = [np.broadcast_to(x, (N, nl, 2, nb)) for x in X2]
    Y2 = [np.broadcast_to(y, (N, nl, 2, nb)) for y in Y2]
    Mu = exchange(Y2, Kinv2, X2, 'tbrj,tji,tasi->tabrs')
    Eb = sh(eps2, (N, 1, nl, 1, 1))
    Ee = sh(eps1, (1, nl, 1, 1, 1))
    QA1 = F.Q4(Eb, Ee, e1[None, None, None, :, None, :], e2[:, None, None, None, :, :])
    QA2 = F.Q4(Eb, Ee, e2[:, None, None, None, :, :], e1[None, None, None, :, None, :])
    A1 = [Mu[i] + (np.broadcast_to(QA1[i], full) if i < 2 else 0) for i in range(3)]
    A2 = [Ms[i] + (np.broadcast_to(QA2[i], full) if i < 2 else 0) for i in range(3)]
    if gluon:
        U = np.eye(4, dtype=complex)
        Z = F.C3(sh(eps2, (N, 1, nl, 1)), sh(eps1, (1, nl, 1, 1)), U[None, None, None, :, :],
                 -p2[:, None, None, None, :], p1, (p2 - p1)[:, None, None, None, :])
        W = ym3(e1[None, :, None, None, :], k1, e2[:, None, :, None, :], -k2[:, None, None, None, :],
                U[None, None, None, :, :], (k2 - k1)[:, None, None, None, :])
        t = sdot(p1 - p2, (p1 - p2) * ED)
        for i in range(2):
            Mt = np.einsum('tabp,trsp->tabrs', Z[i] * ED, W) / t[:, None, None, None, None]
            A1[i] = A1[i] - 1j * Mt
            A2[i] = A2[i] + 1j * Mt
    if kin:
        return A1, A2, dict(p1=p1, p2=p2, k1=k1, k2=k2, e1=e1, e2=e2, eps1=eps1, eps2=eps2)
    return A1, A2


def amp_hh_s(F, sqrt_s, thetas):
    """h(p1) hbar(p2) -> V* -> h'(p3) hbar'(p4), distinct species, s-channel only. Returns M as 3 pow arrays
    (N, nl, nl, nl, nl) [theta, l1, l2, l3, l4]."""
    E, pm, p1, p2, _, _, th = cm(sqrt_s, thetas, F.m)
    N = len(th)
    n = np.stack([np.zeros_like(th), np.sin(th), np.zeros_like(th), np.cos(th)], -1)
    p3 = np.concatenate([np.full((N, 1), E), pm * n[:, 1:]], -1)
    p4 = np.concatenate([np.full((N, 1), E), -pm * n[:, 1:]], -1)
    eps1 = F.pols(np.eye(4), pm, E)
    eps2 = F.pols(Ry(math.pi), pm, E)
    eps3 = np.conj(np.array([F.pols(Ry(t), pm, E) for t in th]))
    eps4 = np.conj(np.array([F.pols(Ry(t) @ Ry(math.pi), pm, E) for t in th]))
    ts, nl = F.tshape, len(F.hels)
    sh = lambda a, shape: a.reshape(shape + ts) if ts else a.reshape(shape)
    U = np.eye(4, dtype=complex)
    Z = F.C3(sh(eps2, (1, nl, 1)), sh(eps1, (nl, 1, 1)), U[None, None, :, :], p2, p1, -(p1 + p2))
    Zp = F.C3(sh(eps3, (N, nl, 1, 1)), sh(eps4, (N, 1, nl, 1)), U[None, None, None, :, :],
              -p3[:, None, None, None, :], -p4[:, None, None, None, :], (p3 + p4)[:, None, None, None, :])
    s = sqrt_s ** 2
    out = [0, 0, 0]
    for i in range(2):
        for j in range(2):
            out[i + j] = out[i + j] + np.einsum('abp,tcdp->tabcd', Z[i] * ED, Zp[j]) / s
    return out, (Z, p1 + p2)


# ------------------------------------------------------------------ brute-force Lagrangian (for W2(a))
def L_bruteforce(spin, hb_w, h_w, A_w, alpha=0.5, m=1.):
    """Evaluate the Lagrangian density at x = 0 for plane-wave superpositions.
    hb_w: list of (coef, pol, mom, row); h_w: list of (coef, pol, mom, col); A_w: list of (coef, pol, mom, T)."""
    Nc = (h_w[0][3]).shape[0]

    def field(waves, colour_outer):
        val = 0
        dval = 0
        for c, pol, mom, col in waves:
            f = c * np.multiply.outer(col, pol)            # (Nc, *ts)
            val = val + f
            dval = dval + np.multiply.outer(-1j * (mom * ED), f)   # (4, Nc, *ts)
        return val, dval
    h, dh = field(h_w, None)
    hb, dhb = field(hb_w, None)
    A = 0
    dA = 0
    for c, pol, mom, T in A_w:
        A = A + c * np.multiply.outer(pol, T)                       # (4, Nc, Nc)
        dA = dA + c * np.multiply.outer(np.multiply.outer(-1j * (mom * ED), pol), T)   # (4, 4, Nc, Nc)
    if not A_w:
        A = np.zeros((4, Nc, Nc), dtype=complex)
        dA = np.zeros((4, 4, Nc, Nc), dtype=complex)
    # covariant derivatives: D_r h = d_r h - i A_r h ; (D_r h)^dagger := d_r hb + i hb A_r
    Dh = dh - 1j * np.einsum('rcd,d...->rc...', A, h)
    Dhb = dhb + 1j * np.einsum('d...,rdc->rc...', hb, A)
    comm = np.einsum('rcd,sde->rsce', A, A) - np.einsum('scd,rde->rsce', A, A)
    Fl = dA - np.transpose(dA, (1, 0, 2, 3)) - 1j * comm             # F_{rs} (lower), colour matrix
    Fu = Fl * ED[:, None, None, None] * ED[None, :, None, None]       # F^{rs}
    if spin == 0:
        L = np.einsum('r,rc,rc->', ED, Dhb, Dh) - m * m * np.einsum('c,c->', hb, h)
        return L
    if spin == 1:
        Gm = Dh - np.transpose(Dh, (2, 1, 0))                        # G_{r nu}[c] stored (r, c, nu)
        Gb = Dhb - np.transpose(Dhb, (2, 1, 0))
        L = -0.5 * np.einsum('r,n,rcn,rcn->', ED, ED, Gb, Gm) + m * m * np.einsum('n,cn,cn->', ED, hb, h)
        L = L + 1j * alpha * np.einsum('cr,rscd,ds->', hb, Fu, h)
        return L
    # spin 2: arrays (r, c, mu, nu)
    T1 = np.einsum('r,m,n,rcmn,rcmn->', ED, ED, ED, Dhb, Dh)
    divb = np.einsum('m,mcmn->cn', ED, Dhb)                           # lower nu
    div = np.einsum('l,n,lcln->cn', ED, ED, Dh)                       # upper nu
    T2 = -2 * np.einsum('cn,cn->', divb, div)
    trDh = np.einsum('a,rcaa->rc', ED, Dh)
    trDhb = np.einsum('a,rcaa->rc', ED, Dhb)
    div_low = np.einsum('m,mcmn->cn', ED, Dh)
    T3 = np.einsum('cn,n,nc->', divb, ED, trDh) + np.einsum('n,nc,cn->', ED, trDhb, div_low)
    T4 = -np.einsum('r,rc,rc->', ED, trDhb, trDh)
    hu = h * ED[None, :, None] * ED[None, None, :]
    trh = np.einsum('a,caa->c', ED, h)
    trhb = np.einsum('a,caa->c', ED, hb)
    Lm = -m * m * (np.einsum('cmn,cmn->', hb, hu) - np.einsum('c,c->', trhb, trh))
    h_mixed = h * ED[None, None, :]                                   # h_nu^lambda = h_{nu b} eta^{b lambda}
    Ld = 1j * alpha * np.einsum('cml,mncd,dnl->', hb, Fu, h_mixed)
    return T1 + T2 + T3 + T4 + Lm + Ld


def L_ym_bruteforce(A_w, fabc):
    """-1/4 F^a F^a with F^a = dA^a - dA^a + f^{abc} A^b A^c (g = 1); A_w: list of (coef, pol, mom, colour vector)."""
    na = fabc.shape[0]
    A = np.zeros((4, na), dtype=complex)
    dA = np.zeros((4, 4, na), dtype=complex)
    for c, pol, mom, col in A_w:
        A = A + c * np.multiply.outer(pol, col)
        dA = dA + c * np.multiply.outer(np.multiply.outer(-1j * (mom * ED), pol), col)
    Fl = dA - np.transpose(dA, (1, 0, 2)) + np.einsum('abc,rb,sc->rsa', fabc, A, A)
    return -0.25 * np.einsum('r,s,rsa,rsa->', ED, ED, Fl, Fl)


def multilinear(fun, nvars):
    """Coefficient of c_1 ... c_n in fun(c) (polynomial of degree <= 2 in each c_i, total degree <= n + 1)."""
    import itertools
    tot = 0
    for signs in itertools.product((1, -1), repeat=nvars):
        tot = tot + np.prod(signs) * fun(signs)
    return tot / 2 ** nvars


# ------------------------------------------------------------------ Wigner d and partial waves
def wigner_d(j, mp, m, beta):
    k = min(j + m, j - m, j + mp, j - mp)
    if k < 0:
        return np.zeros_like(np.asarray(beta, dtype=float))
    if k == j + m:
        a, lam = mp - m, mp - m
    elif k == j - m:
        a, lam = m - mp, 0
    elif k == j + mp:
        a, lam = m - mp, 0
    else:
        a, lam = mp - m, mp - m
    b = 2 * j - 2 * k - a
    pref = (-1) ** lam * math.sqrt(math.comb(2 * j - k, k + a) / math.comb(k + b, b))
    beta = np.asarray(beta, dtype=float)
    return pref * np.sin(beta / 2) ** a * np.cos(beta / 2) ** b * eval_jacobi(k, a, b, np.cos(beta))


def gl_nodes(n=200):
    x, w = np.polynomial.legendre.leggauss(n)
    return np.arccos(x), w


def dmatrix(hels_in, hels_out, Jmax, thetas):
    """D[J, a, b, r, s, n] = d^J_{lambda mu}(theta_n), lambda = hin[a] - hin[b], mu = hout[r] - hout[s]; 0 if J < max."""
    na, nr = len(hels_in), len(hels_out)
    D = np.zeros((Jmax + 1, na, na, nr, nr, len(thetas)))
    for J in range(Jmax + 1):
        for a in range(na):
            for b in range(na):
                lam = hels_in[a] - hels_in[b]
                for r in range(nr):
                    for s in range(nr):
                        mu = hels_out[r] - hels_out[s]
                        if J >= max(abs(lam), abs(mu)):
                            D[J, a, b, r, s] = wigner_d(J, lam, mu, thetas)
    return D


# ------------------------------------------------------------------ colour
def sun_generators(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            M = np.zeros((N, N), dtype=complex)
            M[i, j] = M[j, i] = 0.5
            T.append(M)
            M = np.zeros((N, N), dtype=complex)
            M[i, j], M[j, i] = -0.5j, 0.5j
            T.append(M)
    for k in range(1, N):
        M = np.zeros((N, N), dtype=complex)
        for i in range(k):
            M[i, i] = 1
        M[k, k] = -k
        T.append(M / math.sqrt(2 * k * (k + 1)))
    return np.array(T)


def structure_constants(T):
    """f^{abc} = -2 i tr([T^a, T^b] T^c) for tr(T^a T^b) = delta/2."""
    comm = np.einsum('aij,bjk->abik', T, T) - np.einsum('bij,ajk->abik', T, T)
    return np.real(-2j * np.einsum('abik,cki->abc', comm, T))


def wedge2_rep(T):
    """The representation on Lambda^2 C^N (basis e_i ^ e_j, i < j) induced by T (n_gen, N, N)."""
    N = T.shape[1]
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    pos = {p: n for n, p in enumerate(pairs)}
    out = np.zeros((T.shape[0], len(pairs), len(pairs)), dtype=complex)
    for g in range(T.shape[0]):
        for col, (i, j) in enumerate(pairs):
            for k in range(N):
                for (x, y, c) in ((k, j, T[g, k, i]), (i, k, T[g, k, j])):
                    if c == 0 or x == y:
                        continue
                    sgn = 1 if x < y else -1
                    out[g, pos[(min(x, y), max(x, y))], col] += sgn * c
    return out


def colour_channels(T):
    """Channel coefficients for |a1 X + a2 Y| with X_{(ab),(ij)} = (T^a T^b)_{ji}, Y = (T^b T^a)_{ji}.
    Returns list of (casimir, dim, xx, yy, xy) over the irreducible pieces of R x Rbar, plus X, Y."""
    ng, d = T.shape[0], T.shape[1]
    X = np.einsum('ajm,bmi->abji', T, T).reshape(ng * ng, d * d)    # (T^a T^b)_{ji}: rows (a,b), cols (j,i)
    Y = np.einsum('bjm,ami->abji', T, T).reshape(ng * ng, d * d)
    # initial-state colour space ordered (j, i): h-bar index j, h index i. Generator: 1 x T on i, -T^T on j
    gen = [np.kron(-T[a].T, np.eye(d)) + np.kron(np.eye(d), T[a]) for a in range(ng)]
    C = sum(G @ G for G in gen)
    w, V = np.linalg.eigh((C + C.conj().T) / 2)
    chans = []
    used = np.zeros(len(w), bool)
    for i in range(len(w)):
        if used[i]:
            continue
        grp = np.where(np.abs(w - w[i]) < 1e-8)[0]
        used[grp] = True
        P = V[:, grp] @ V[:, grp].conj().T
        dim = len(grp)
        XX, YY, XY = X.conj().T @ X, Y.conj().T @ Y, X.conj().T @ Y
        xx = np.trace(P @ XX).real / dim
        yy = np.trace(P @ YY).real / dim
        xy = np.trace(P @ XY) / dim
        res = max(np.abs(XX @ P - xx * P).max(), np.abs(YY @ P - yy * P).max(), np.abs(XY @ P - xy * P).max())
        chans.append({'casimir': float(w[i]), 'dim': dim, 'xx': xx, 'yy': yy, 'xy': xy, 'schur_residual': res})
    return chans, X, Y


def colour_norm2(a1, a2, chans):
    """max over channels of |a1|^2 xx + |a2|^2 yy + 2 Re(conj(a1) a2 xy)."""
    best = None
    for ch in chans:
        v = np.abs(a1) ** 2 * ch['xx'] + np.abs(a2) ** 2 * ch['yy'] + 2 * np.real(np.conj(a1) * a2 * ch['xy'])
        best = v if best is None else np.maximum(best, v)
    return best


# ------------------------------------------------------------------ couplings (protocol W3)
MZ, MR, MPLB = 91.1876, 4.52e13, 2.435e18


def couplings(mu):
    """One-loop g1 (GUT-normalised), g2, g3 below m_R; g4, gL = gR above. Returns dict."""
    ainv_em, s2w, a_s = 127.952, 0.23122, 0.1180
    e2 = 4 * math.pi / ainv_em
    g2sq = e2 / s2w
    gpsq = e2 / (1 - s2w)
    a0 = {'1': 4 * math.pi / (gpsq * 5 / 3), '2': 4 * math.pi / g2sq, '3': 1 / a_s}
    b = {'1': 41 / 10, '2': -19 / 6, '3': -7.}

    def ainv(i, x):
        return a0[i] - b[i] / (2 * math.pi) * math.log(x / MZ)
    out = {}
    if mu < MR:
        for i in '123':
            out['g' + i] = math.sqrt(4 * math.pi / ainv(i, mu))
        gp = out['g1'] * math.sqrt(3 / 5)
        out['e'] = out['g2'] * gp / math.sqrt(out['g2'] ** 2 + gp ** 2)
    else:
        a3R, a2R = ainv('3', MR), ainv('2', MR)
        a4 = a3R - (-14 / 3) / (2 * math.pi) * math.log(mu / MR)
        aL = a2R - (11 / 3) / (2 * math.pi) * math.log(mu / MR)
        out['g4'] = math.sqrt(4 * math.pi / a4)
        out['gL'] = math.sqrt(4 * math.pi / aL)
    return out
