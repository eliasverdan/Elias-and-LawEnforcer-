"""psc_common.py -- shared construction and closed-form kernel engine for Test PSC (31 Oct 2026).

Construction COPIED (not imported) from the record's
  notes/indefinite_trace_lemma_2026-10-28/working/referee_checks/rc1_independent_construction.py
(Jordan-Wigner Cl(6,4) module on C^32 conjugated by a fixed random unitary; J = C o conj solved from a linear
system; chi_+ = i G1..G6, chi_- = G7 G8 G9 G10; sector projectors; Dmaj(H) = M + M^dag, M = sum H_ab |J r_a><r_b|;
PS generators so(6) + su(2)_L + su(2)_R).  Added here: a labelled orthonormal basis of the 21 generators
(-tr_32 T_a T_b = 4 delta_ab, i.e. tr = 1/2 on the defining reps), the D5 point, the D_F level projectors, the 72-dim
real basis of Sym^2(C^8), and the group-factor tensors.

Kernel engine (derived in REPORT.txt sec. 3.0): units Lambda = 1, q = p^2.  For D_F levels i (left, momentum k+p) and
j (right, momentum k) with signed masses mu_i, mu_j, a = mu_i^2, b = mu_j^2, E(xi) = xi(1-xi) q + (1-xi) a + xi b,
J_n = int_0^1 xi^n f(E(xi)) dxi:
  vector, transverse  VT = [16 q (J1-J2) + 4 (mu_i-mu_j)^2 J0 + 4 (b-a)(2 J1 - J0)] / 16 pi^2
  vector, longitud.   VL = [4 (mu_i-mu_j)^2 J0 + 4 (b-a)(2 J1 - J0)] / 16 pi^2
  scalar (gamma_5)    SS = 4 [(q + (mu_i+mu_j)^2) J0 - f1(a) - f1(b)] / 16 pi^2        (f1(E) = int_E^inf f)
  mixing (p^mu coef.) VS = [4 (mu_i-mu_j) J0 - 4 (mu_i+mu_j)(2 J1 - J0)] / 16 pi^2
and S2 = sum_ij sum_AB Phi^A_ij conj(Phi^B_ij) K^AB_ij for delta D = O e^{ipx} + h.c., O = sum_A Gamma_A (x) Phi^A.
"""
import numpy as np

PI16 = 16.0 * np.pi ** 2
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]], complex)
sz = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2, dtype=complex)


def kron(*ms):
    out = np.array([[1.0 + 0j]])
    for m in ms:
        out = np.kron(out, m)
    return out


def mx(a):
    return float(np.max(np.abs(a)))


def rand_unitary(n, rng):
    Zm = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    Q, R = np.linalg.qr(Zm)
    return Q @ np.diag(np.diag(R) / np.abs(np.diag(R)))


# ====================================================================================== the finite geometry
def build_model(seed=31101):
    rng = np.random.default_rng(seed)
    JW = []
    for k in range(5):
        pre = [sz] * k
        post = [I2] * (4 - k)
        JW.append(kron(*(pre + [sx] + post)))
        JW.append(kron(*(pre + [sy] + post)))
    U0 = rand_unitary(32, rng)
    pos = [U0 @ JW[j] @ U0.conj().T for j in range(4, 10)]
    neg = [U0 @ (1j * JW[j]) @ U0.conj().T for j in range(0, 4)]
    G = pos + neg
    N = 32
    Id = np.eye(N)
    chi_p = 1j * G[0] @ G[1] @ G[2] @ G[3] @ G[4] @ G[5]
    chi_m = G[6] @ G[7] @ G[8] @ G[9]
    rows = [np.kron(np.conj(Ga).T, Id) - np.kron(Id, Ga) for Ga in G]
    gram = sum(r.conj().T @ r for r in rows)
    ev, evec = np.linalg.eigh(gram)
    C = evec[:, 0].reshape(N, N, order='F')
    C = C / np.sqrt(np.real(np.trace(C.conj().T @ C)) / N)

    def Jv(v):
        return C @ np.conj(v)

    P = {'L': (Id + chi_p) @ (Id + chi_m) / 4, 'R': (Id + chi_p) @ (Id - chi_m) / 4,
         'Lb': (Id - chi_p) @ (Id + chi_m) / 4, 'Rb': (Id - chi_p) @ (Id - chi_m) / 4}
    PLw, PRw = (Id + chi_m) / 2, (Id - chi_m) / 2
    so6 = [0.5 * G[a] @ G[b] / np.sqrt(2) for a in range(6) for b in range(a + 1, 6)]   # -tr = 4
    suL = [0.5 * G[6] @ G[b] @ PLw for b in range(7, 10)]
    suR = [0.5 * G[6] @ G[b] @ PRw for b in range(7, 10)]
    # Cartan data and labels
    H1, H2, H3 = (1j * 0.5 * G[0] @ G[1], 1j * 0.5 * G[2] @ G[3], 1j * 0.5 * G[4] @ G[5])
    T3R = 1j * suR[0]                     # Hermitian, +-1/2 on R
    T3L = 1j * suL[0]
    # orthonormal basis of R and a joint eigenbasis of (H1,H2,H3,T3R)
    w_, V_ = np.linalg.eigh(P['R'])
    Rmat0 = V_[:, w_ > 0.5]
    A = Rmat0.conj().T @ (H1 + 0.37 * H2 + 0.11 * H3 + 2.3 * T3R) @ Rmat0
    wa, Va = np.linalg.eigh(A)
    rvecs = [Rmat0 @ Va[:, k] for k in range(8)]
    wts = [tuple(float(np.real(np.vdot(r, Hm @ r))) for Hm in (H1, H2, H3, T3R)) for r in rvecs]
    lep = [k for k in range(8) if abs(wts[k][0] - wts[k][1]) < 1e-9 and abs(wts[k][1] - wts[k][2]) < 1e-9]
    sgn = np.sign(wts[lep[0]][0])
    BL = -(2.0 / 3.0) * sgn * (H1 + H2 + H3)
    Yh = T3R + BL / 2
    # order the r-basis: nu_R first, then e_R, then u_1..3, then d_1..3
    nu = [k for k in lep if wts[k][3] > 0][0]
    e_ = [k for k in lep if wts[k][3] < 0][0]
    qu = [k for k in range(8) if k not in lep and wts[k][3] > 0]
    qd = [k for k in range(8) if k not in lep and wts[k][3] < 0]
    order = [nu, e_] + qu + qd
    rb = [rvecs[k] for k in order]
    rlabel = ['nu', 'e', 'u1', 'u2', 'u3', 'd1', 'd2', 'd3']
    # ---- labelled generators (antihermitian, orthonormal -tr T_a T_b = 4 delta)
    T15 = -1j * np.sqrt(3.0 / 8.0) * BL
    # su(3) and leptoquarks inside so(6): commutant of B-L
    Mc = np.array([(t @ BL - BL @ t).ravel() for t in so6]).T          # 1024 x 15, real-linear map
    Mr = np.vstack([Mc.real, Mc.imag])
    u, s, vh = np.linalg.svd(Mr, full_matrices=True)
    nullc = vh[int(np.sum(s > 1e-9 * s[0])):]                           # real rows spanning the commutant (9)
    # coordinates of T15 in the so6 basis
    c15 = np.array([np.real(-np.trace(t @ T15)) / 4 for t in so6])
    # remove T15 direction, orthonormalise -> 8 gluons
    proj = nullc - np.outer(nullc @ c15, c15) / (c15 @ c15)
    ug, sg, vg = np.linalg.svd(proj)
    glu_c = vg[:8]
    comp = np.linalg.svd(nullc)[2][:9]                                   # basis of commutant (9)
    Pcomm = comp.T @ comp
    lq_c = np.linalg.svd(np.eye(15) - Pcomm)[2][:6]
    gluons = [sum(c[i] * so6[i] for i in range(15)) for c in glu_c]
    lqs = [sum(c[i] * so6[i] for i in range(15)) for c in lq_c]
    Ygen = (suR[0] + np.sqrt(2.0 / 3.0) * T15) / np.sqrt(5.0 / 3.0)
    Zgen = (np.sqrt(2.0 / 3.0) * suR[0] - T15) / np.sqrt(5.0 / 3.0)
    gens = gluons + suL + [Ygen, Zgen] + [suR[1], suR[2]] + lqs
    glabel = ['g'] * 8 + ['WL'] * 3 + ['Y', 'Zp'] + ['WR'] * 2 + ['LQ'] * 6
    iT = np.array([1j * t for t in gens])                                # Hermitian vertices
    # ---- Majorana block
    Rmat = np.array(rb).T

    def Dmaj(H):
        Mm = np.zeros((N, N), complex)
        for a in range(8):
            Ja = Jv(rb[a])
            for b in range(8):
                if H[a, b] != 0:
                    Mm += H[a, b] * np.outer(Ja, rb[b].conj())
        return Mm + Mm.conj().T

    def wmat(T):                                                         # PS action on H: H -> w H + H w^T
        return np.conj(Rmat.conj().T @ T @ Rmat)

    # ---- 72-dim real basis of Sym^2(C^8)
    Ebasis, Elab, Epair = [], [], []
    for a in range(8):
        for b in range(a, 8):
            E = np.zeros((8, 8), complex)
            if a == b:
                E[a, a] = 1.0
            else:
                E[a, b] = E[b, a] = 1 / np.sqrt(2)
            for ph, nm in ((1.0, 're'), (1j, 'im')):
                Ebasis.append(ph * E)
                Epair.append((a, b, nm))
                Elab.append(scalar_label(a, b, nm))
    DS = np.array([Dmaj(E) for E in Ebasis])
    return dict(G=G, C=C, Jv=Jv, P=P, chi_p=chi_p, chi_m=chi_m, gens=gens, iT=iT, glabel=glabel, rb=rb,
                rlabel=rlabel, Rmat=Rmat, Dmaj=Dmaj, wmat=wmat, BL=BL, Yh=Yh, T3R=T3R, T3L=T3L, wts=[wts[k] for k in order],
                Ebasis=Ebasis, Elab=Elab, Epair=Epair, DS=DS, so6=so6, suL=suL, suR=suR, N=N)


def scalar_label(a, b, nm):
    # r-basis order: 0 nu, 1 e, 2-4 u, 5-7 d
    if a == 0 and b == 0:
        return 'radial' if nm == 're' else 'G_Zp'
    if a == 0:
        if b == 1:
            return 'G_WR'
        if 2 <= b <= 4:
            return 'G_LQ'
        return 'extra'          # nu d : U(8) zero mode, not a PS Goldstone
    return 'partner'


def coords(X, Ebasis):
    """real coordinates of a complex symmetric 8x8 matrix in the orthonormal real basis (Re tr X E^dag)."""
    return np.array([np.real(np.trace(X @ E.conj().T)) for E in Ebasis])


def d5_data(md):
    """level projectors at D5 (independent of the Takagi value s > 0) and group-factor tensors."""
    H0 = np.zeros((8, 8), complex)
    H0[0, 0] = 1.0
    DF = md['Dmaj'](H0)
    w, V = np.linalg.eigh(DF)
    Pp = V[:, w > 0.5] @ V[:, w > 0.5].conj().T
    Pm = V[:, w < -0.5] @ V[:, w < -0.5].conj().T
    PRb = md['P']['R'] + md['P']['Rb']
    PLb = md['P']['L'] + md['P']['Lb']
    P0 = PRb - Pp - Pm
    lev = {'+': Pp, '-': Pm, '0': P0}
    iT, DS = md['iT'], md['DS']
    CV, CS, CVS = {}, {}, {}
    for A in lev:
        for B in lev:
            XA = np.einsum('ij,ajk,kl->ail', lev[A], iT, lev[B])
            CV[(A, B)] = np.einsum('aij,bji->ab', XA, iT)
            CVS[(A, B)] = np.einsum('aij,rji->ar', XA, DS)
            SA = np.einsum('ij,rjk,kl->ril', lev[A], DS, lev[B])
            CS[(A, B)] = np.einsum('rij,sji->rs', SA, DS)
    XL = np.einsum('ij,ajk,kl->ail', PLb, iT, PLb)
    CVL = np.einsum('aij,bji->ab', XL, iT)
    # Goldstone directions (broken generators acting on H0) in real coordinates
    gold = []
    for a, t in enumerate(md['gens']):
        wv = md['wmat'](t)
        dH = wv @ H0 + H0 @ wv.T
        gold.append(coords(dH, md['Ebasis']))
    return dict(H0=H0, DF1=DF, lev=lev, PRb=PRb, PLb=PLb, CV=CV, CS=CS, CVS=CVS, CVL=CVL, gold=np.array(gold))


# ====================================================================================== cutoffs
_P1 = 16.0 / 35.0


def _Pb(x):      # antiderivative of (1-x^2)^3
    return x - x ** 3 + 0.6 * x ** 5 - x ** 7 / 7.0


def _Qb(x):      # antiderivative of x (1-x^2)^3
    return -(1 - x * x) ** 4 / 8.0


def _g2(x):
    """(x + expm1(-x))/x^2, stable (complex ok)."""
    x = np.asarray(x, dtype=complex)
    out = np.empty_like(x)
    small = np.abs(x) < 1e-2
    xs = x[small]
    out[small] = 0.5 - xs / 6 + xs ** 2 / 24 - xs ** 3 / 120 + xs ** 4 / 720 - xs ** 5 / 5040
    xl = x[~small]
    out[~small] = (xl + np.expm1(-xl)) / xl ** 2
    return out


class Cutoff:
    """f(u) = sum of components: ('exp', c, tau) -> Re c e^{-tau u};  ('cm3', c) -> c (1+u)^-3;
    ('bump', c, u0, w) -> c B((u-u0)/w), B(x) = (1-x^2)^3 on |x|<1 (C^2, compact support)."""

    def __init__(self, comps, name='', params=None):
        self.comps = comps
        self.name = name
        self.params = params or {}

    # --- values
    def f(self, E):
        E = np.asarray(E, float) if np.isrealobj(E) else np.asarray(E)
        out = np.zeros(np.shape(E))
        for cp in self.comps:
            if cp[0] == 'exp':
                out = out + np.real(cp[1] * np.exp(-cp[2] * E))
            elif cp[0] == 'cm3':
                out = out + cp[1] * (1.0 + E) ** -3
            else:
                x = (E - cp[2]) / cp[3]
                out = out + cp[1] * np.where(np.abs(x) < 1, (1 - x * x) ** 3, 0.0)
        return out

    def f1(self, E):                      # int_E^inf f
        E = np.asarray(E, float)
        out = np.zeros(np.shape(E))
        for cp in self.comps:
            if cp[0] == 'exp':
                out = out + np.real(cp[1] / cp[2] * np.exp(-cp[2] * E))
            elif cp[0] == 'cm3':
                out = out + cp[1] * 0.5 * (1.0 + E) ** -2
            else:
                xc = np.clip((E - cp[2]) / cp[3], -1, 1)
                out = out + cp[1] * cp[3] * (_P1 - _Pb(xc))
        return out

    def fint(self, a, b):                 # int_a^b f, stable
        out = 0.0
        for cp in self.comps:
            if cp[0] == 'exp':
                c, t = cp[1], cp[2]
                out += np.real(c / t * np.exp(-t * a) * (-np.expm1(-t * (b - a))))
            elif cp[0] == 'cm3':
                out += cp[1] * 0.5 * ((1 + a) ** -2 - (1 + b) ** -2)
            else:
                xa = np.clip((a - cp[2]) / cp[3], -1, 1)
                xb = np.clip((b - cp[2]) / cp[3], -1, 1)
                out += cp[1] * cp[3] * (_Pb(xb) - _Pb(xa))
        return out

    def Gred(self, m):                    # int_0^m (m-v) f(v) dv  (reduced potential, V = const + sum_k Gred(m_k))
        m = np.asarray(m, float)
        out = np.zeros(np.shape(m))
        for cp in self.comps:
            if cp[0] == 'exp':
                out = out + np.real(cp[1] * m ** 2 * _g2(cp[2] * m))
            elif cp[0] == 'cm3':
                out = out + cp[1] * m ** 2 / (2 * (1 + m))
            else:
                c, u0, w = cp[1], cp[2], cp[3]
                xc = np.clip((m - u0) / w, -1, 1)
                val = w * ((m - u0) * (_Pb(xc) + _P1) - w * _Qb(xc))
                out = out + c * np.where(m > u0 - w, val, 0.0)
        return out

    def dGred(self, m):                   # Gred'(m) = int_0^m f
        return self.fint(0.0, np.asarray(m, float))

    def F(self, m):                       # int_m^inf (v-m) f(v) dv
        m = np.asarray(m, float)
        out = np.zeros(np.shape(m))
        for cp in self.comps:
            if cp[0] == 'exp':
                out = out + np.real(cp[1] / cp[2] ** 2 * np.exp(-cp[2] * m))
            elif cp[0] == 'cm3':
                out = out + cp[1] * 0.5 / (1 + m)
            else:
                c, u0, w = cp[1], cp[2], cp[3]
                xm = (m - u0) / w
                xc = np.clip(xm, -1, 1)
                val = w * w * (-_Qb(xc) - xm * (_P1 - _Pb(xc)))
                out = out + c * np.where(xm < 1, val, 0.0)
        return out

    def describe(self):
        return self.name + ' ' + str(self.params)


def cut_exp():
    return Cutoff([('exp', 1.0, 1.0)], 'exp', {})


def cut_cm3():
    return Cutoff([('cm3', 1.0)], 'cm3', {})


# ====================================================================================== Feynman-parameter integrals
_GX, _GW = np.polynomial.legendre.leggauss(8)


def _base_bounds(K=46):
    left = [0.0] + [2.0 ** (-k) for k in range(K, 0, -1)]
    right = [1.0 - 2.0 ** (-k) for k in range(2, K + 1)] + [1.0]
    return np.array(left + right)


_BASE = _base_bounds()


def _nodes_from_bounds(bnd, nsub):
    """composite GL8 on panels [bnd_i, bnd_i+1], panel i split into nsub[i] equal parts."""
    x1, x2 = bnd[:-1], bnd[1:]
    nsub = np.maximum(nsub.astype(int), 1)
    idx = np.repeat(np.arange(x1.size), nsub)
    k = np.arange(idx.size) - np.repeat(np.cumsum(nsub) - nsub, nsub)
    h = (x2 - x1)[idx] / nsub[idx]
    a = x1[idx] + k * h
    mid = a + h / 2
    nodes = (mid[:, None] + (h / 2)[:, None] * _GX[None, :]).ravel()
    wts = ((h / 2)[:, None] * _GW[None, :]).ravel()
    return nodes, wts


def J_smooth(cut, qs, a, b, chunk=16, nmax_nodes=400000):
    """J_n(q) n=0,1,2 for the exp and cm3 components (vectorised over q in chunks)."""
    qs = np.atleast_1d(np.asarray(qs, float))
    out = np.zeros((3, qs.size))
    comps = [cp for cp in cut.comps if cp[0] in ('exp', 'cm3')]
    if not comps:
        return out
    taus = [cp[2] if cp[0] == 'exp' else 1.0 for cp in comps]
    dx = np.diff(_BASE)
    for s0 in range(0, qs.size, chunk):
        qc = qs[s0:s0 + chunk]
        slope = np.max(np.abs(qc)) + abs(b - a)
        # E range over each panel and a decay test
        x1 = _BASE[:-1]
        x2 = _BASE[1:]
        nsub = np.ones(dx.size)
        for t in taus:
            # minimum of E on panel (over the chunk) for the negligibility test
            Emin = np.min(np.minimum(x1[None, :] * (1 - x1[None, :]) * qc[:, None] + (1 - x1[None, :]) * a + x1[None, :] * b,
                                     x2[None, :] * (1 - x2[None, :]) * qc[:, None] + (1 - x2[None, :]) * a + x2[None, :] * b),
                          axis=0)
            if np.min(qc) < 0:
                Emin = Emin - np.max(np.abs(qc)) * dx ** 2 / 4
            live = np.real(t) * Emin < 80
            need = np.ceil(abs(t) * slope * dx / 2.0)
            nsub = np.where(live, np.maximum(nsub, need), nsub)
        nsub = np.minimum(nsub, nmax_nodes // 8)
        xi, w = _nodes_from_bounds(_BASE, nsub)
        E = xi[None, :] * (1 - xi[None, :]) * qc[:, None] + (1 - xi[None, :]) * a + xi[None, :] * b
        fv = np.zeros(E.shape)
        for cp in comps:
            if cp[0] == 'exp':
                fv += np.real(cp[1] * np.exp(-cp[2] * E))
            else:
                fv += cp[1] * (1.0 + E) ** -3
        out[0, s0:s0 + chunk] = fv @ w
        out[1, s0:s0 + chunk] = fv @ (w * xi)
        out[2, s0:s0 + chunk] = fv @ (w * xi * xi)
    return out


def _roots_E(q, a, b, c):
    """xi in (0,1) with E(xi) = c, E = -q xi^2 + (q+b-a) xi + a."""
    B = q + b - a
    out = []
    if abs(q) < 1e-300:
        if b != a:
            x = (c - a) / (b - a)
            if 0 < x < 1:
                out.append(x)
        return out
    disc = B * B + 4 * q * (a - c)
    if disc < 0:
        return out
    sq = np.sqrt(disc)
    for x in ((B - sq) / (2 * q), (B + sq) / (2 * q)):
        if 0 < x < 1:
            out.append(x)
    return out


def J_bump(cut, qs, a, b):
    """J_n for the bump components: exact piecewise GL8 (the bump is a polynomial between crossings)."""
    qs = np.atleast_1d(np.asarray(qs, float))
    out = np.zeros((3, qs.size))
    comps = [cp for cp in cut.comps if cp[0] == 'bump']
    if not comps:
        return out
    for iq, q in enumerate(qs):
        for cp in comps:
            c, u0, w = cp[1], cp[2], cp[3]
            pts = [0.0, 1.0]
            for cc in (u0 - w, u0, u0 + w):
                pts += _roots_E(q, a, b, cc)
            if abs(q) > 0:
                xv = (q + b - a) / (2 * q)
                if 0 < xv < 1:
                    pts.append(xv)
            pts = np.unique(np.array(pts))
            for x1, x2 in zip(pts[:-1], pts[1:]):
                xm = 0.5 * (x1 + x2)
                Em = xm * (1 - xm) * q + (1 - xm) * a + xm * b
                if abs(Em - u0) >= w:
                    continue
                xi = xm + 0.5 * (x2 - x1) * _GX
                ww = 0.5 * (x2 - x1) * _GW
                E = xi * (1 - xi) * q + (1 - xi) * a + xi * b
                x = (E - u0) / w
                fv = c * np.where(np.abs(x) < 1, (1 - x * x) ** 3, 0.0)
                out[0, iq] += fv @ ww
                out[1, iq] += fv @ (ww * xi)
                out[2, iq] += fv @ (ww * xi * xi)
    return out


def Jn(cut, qs, a, b):
    return J_smooth(cut, qs, a, b) + J_bump(cut, qs, a, b)


def pi_f(cut, qs):
    """RS lem:formfactor: pi_f(q) = 4 int xi(1-xi) f(xi(1-xi) q)."""
    J = Jn(cut, qs, 0.0, 0.0)
    return 4 * (J[1] - J[2])


def pi_H(cut, qs):
    """symmetric-phase Majorana kinetic kernel pi_H(q) = int_0^1 f(xi(1-xi) q) dxi."""
    return Jn(cut, qs, 0.0, 0.0)[0]


# ====================================================================================== pair kernels and assembly
LEVELS = ('+', '-', '0')


def pair_kernels(cut, qs, M, mult=True):
    """all level-pair kernels on the q array, for the R block of a D5 background with Takagi value s = sqrt(M)."""
    s = np.sqrt(M)
    mu = {'+': s, '-': -s, '0': 0.0}
    qs = np.atleast_1d(np.asarray(qs, float))
    Jc = {}
    for a2 in (0.0, M):
        for b2 in (0.0, M):
            Jc[(a2, b2)] = Jn(cut, qs, a2, b2)
    f1 = {0.0: float(cut.f1(0.0)), M: float(cut.f1(M))}
    fint0M = float(cut.fint(0.0, M))
    K = {}
    for A in LEVELS:
        for B in LEVELS:
            mA, mB = mu[A], mu[B]
            aa = 0.0 if A == '0' else M
            bb = 0.0 if B == '0' else M
            J0, J1, J2 = Jc[(aa, bb)]
            VT = (16 * qs * (J1 - J2) + 4 * (mA - mB) ** 2 * J0 + 4 * (bb - aa) * (2 * J1 - J0)) / PI16
            VL = (4 * (mA - mB) ** 2 * J0 + 4 * (bb - aa) * (2 * J1 - J0)) / PI16
            if mult:
                nz = (A == '0') + (B == '0')
                SS = 4 * ((qs + (mA + mB) ** 2) * J0 - nz * fint0M) / PI16
            else:
                SS = 4 * ((qs + (mA + mB) ** 2) * J0 - f1[aa] - f1[bb]) / PI16
            VS = (4 * (mA - mB) * J0 - 4 * (mA + mB) * (2 * J1 - J0)) / PI16
            K[(A, B)] = dict(VT=VT, VL=VL, SS=SS, VS=VS)
    return K


def L_kernel(cutL, qs):
    """L block (massless at phi = 0): transverse vector kernel per unit group factor = 4 q pi_fL(q)/16pi^2."""
    J = Jn(cutL, qs, 0.0, 0.0)
    return 16 * np.atleast_1d(qs) * (J[1] - J[2]) / PI16


def assemble_T(d5, K, KL, lamL, iq):
    G = lamL * d5['CVL'] * KL[iq]
    for key, C in d5['CV'].items():
        G = G + C * K[key]['VT'][iq]
    return 0.5 * (G + G.conj().T)


def assemble_S(d5, K, iq):
    G = 0
    for key, C in d5['CS'].items():
        G = G + C * K[key]['SS'][iq]
    return 0.5 * (G + G.conj().T)


def assemble_L(d5, K, iq):
    G = 0
    for key, C in d5['CV'].items():
        G = G + C * K[key]['VL'][iq]
    return 0.5 * (G + G.conj().T)


def assemble_VS(d5, K, iq):
    G = 0
    for key, C in d5['CVS'].items():
        G = G + C * K[key]['VS'][iq]
    return G
