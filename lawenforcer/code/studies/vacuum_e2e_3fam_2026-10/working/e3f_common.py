"""Three-family NLL vacuum band (E3F_FROZEN.txt): common module. Import-safe: nothing runs or is written on import.

Canonical units of the engine (Lambda = 1). Three families of 16 left-handed Weyl fermions, index
(chirality block, 8-component, family) -> 24*chir + 3*comp + fam. Yukawa tensor Y^A (80 x 48 x 48):
  H_A:   [R, R] = sqrt8 g (H_A (x) Fhat)                 (E3F F1; conjugations as the engine's build_Y)
  phi_A: [L, R] = (g/sqrt2)(1_4 (x) Cb_A) (x) Dhat, [R, L] its transpose.
The record's engine (ro_common) and the one-family test's module (e2e_common) are imported unchanged.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import sys
import json
import hashlib
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
E2E = HERE.parents[1] / 'vacuum_e2e_2026-10' / 'working'
RO = HERE.parents[1] / 'rankone_orientation_2026-10' / 'working'
for _p in (str(E2E), str(RO)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
import e3f_deps  # noqa: E402,F401  (numpy 2.5.3, scipy 1.18.1 from scripts/_deps; before numpy)
import numpy as np  # noqa: E402
import ro_common as RC  # noqa: E402  (record engine module, unchanged)
import e2e_common as EC  # noqa: E402  (one-family test module, unchanged)

PROTOCOL = HERE / 'E3F_FROZEN.txt'
SCRATCH = pathlib.Path(str(_REPO / "scratch/e3f"))
G_COUP = EC.G_COUP
GSQ = EC.GSQ
YM1 = EC.YM                 # one-family Majorana Yukawa sqrt8 g
B1 = EC.B                   # one-family b = 1/(8 g^2)
P16 = 16*np.pi**2
P64 = 64*np.pi**2
K_WALL = EC.K_WALL
KAP_REF = 1.07
MODEL = EC.MODEL            # PSModel('complex'): 80 scalars, theta, P10, P6, Pphi
P10 = MODEL.P10[:72, :72]
P6 = MODEL.P6[:72, :72]
THH = EC.THH                # (18, 72, 72): 15 SU(4) then 3 SU(2)_R generators acting on H
I3 = np.eye(3)
E3 = np.diag([0.0, 0.0, 1.0]).astype(complex)


def protocol_sha():
    return hashlib.sha256(PROTOCOL.read_bytes()).hexdigest()


def cfg(name):
    """E2E configurations R, M1, M2, W (a = 0 in all); r_w is set per texture (F5)."""
    c = EC.cfg_params(name)
    assert c['a'] == 0.0
    c['t'] = float(np.log(c['w']/c['mu0']))
    return c


# ---------------------------------------------------------------- textures (E3F TEXTURES)
LEPTON_D1 = dict(s12sq=0.308, s13sq=0.02215, s23sq=0.470, delta_deg=212.0, dm21=7.49e-5, dm31=2.513e-3)


def pmns(d=LEPTON_D1):
    s12, s13, s23 = np.sqrt(d['s12sq']), np.sqrt(d['s13sq']), np.sqrt(d['s23sq'])
    c12, c13, c23 = np.sqrt(1 - s12**2), np.sqrt(1 - s13**2), np.sqrt(1 - s23**2)
    de = np.exp(1j*np.deg2rad(d['delta_deg']))
    return np.array([[c12*c13, s12*c13, s13/de],
                     [-s12*c23 - c12*s23*s13*de, c12*c23 - s12*s23*s13*de, s23*c13],
                     [s12*s23 - c12*c23*s13*de, -c12*s23 - s12*c23*s13*de, c23*c13]])


def texture(name):
    """Returns (Fhat, Dhat, kind) with Frobenius norms 1 (record class) or the X3 illustration."""
    univ = I3.astype(complex)/np.sqrt(3)
    if name == 'P-H':
        return E3.copy(), E3.copy(), 'record'
    if name == 'P-U':
        return univ.copy(), univ.copy(), 'record'
    if name.startswith('A(') or name.startswith('B('):
        s = float(name[2:-1])
        F = np.diag([s, s, 1.0]).astype(complex)/np.sqrt(1 + 2*s*s)
        return F, (E3.copy() if name[0] == 'A' else univ.copy()), 'record'
    if name.startswith('T2('):
        m1 = float(name[3:-1])
        m = np.array([m1, np.sqrt(m1**2 + LEPTON_D1['dm21']), np.sqrt(m1**2 + LEPTON_D1['dm31'])])
        U = pmns()
        F = np.conj(U) @ np.diag(m) @ U.conj().T
        F = (F + F.T)/2
        return F/np.linalg.norm(F), E3.copy(), 'record'
    if name == 'X3':
        return I3.astype(complex), I3.astype(complex), 'illustration'
    raise ValueError(name)


def family_data(name):
    F, D, kind = texture(name)
    fhat = np.linalg.svd(F, compute_uv=False)
    yhat = np.sqrt(8)*G_COUP*fhat
    rho = float(np.sum(fhat**4)/np.sum(fhat**2)**2)
    c = float(np.real(np.trace(F.conj().T @ F @ D.conj().T @ D)))
    return dict(name=name, kind=kind, fhat=fhat.tolist(), yhat=yhat.tolist(), yhat_max=float(yhat.max()),
                rho_M=rho, c=c, trYM2_over_g2=float(np.sum(yhat**2)/GSQ),
                lam_S=float(np.sum(yhat**4)/(8*GSQ)), F=F, D=D)


# ---------------------------------------------------------------- the three-family model
def _yukawa_convention():
    rng = np.random.default_rng(1)
    for cpj in (False, True):
        for ch in (False, True):
            if RC.invariance_residual(MODEL.build_Y(G_COUP, YM1, cpj, ch), MODEL.theta, MODEL.tauF, rng) < 1e-9:
                return cpj, ch
    raise RuntimeError('no gauge-invariant Yukawa convention')


CONV = None


def yukawa16():
    global CONV
    if CONV is None:
        CONV = _yukawa_convention()
    return MODEL.build_Y(G_COUP, YM1, *CONV)


def tauF48():
    out = []
    for tf in MODEL.tauF:
        out.append(RC.blockdiag(np.kron(tf[:8, :8], I3), np.kron(tf[8:, 8:], I3)))
    return out


def yukawa48(F, D):
    """Lift the one-family tensor (yD = g, yM = sqrt8 g) with family matrices F (Majorana) and D (Dirac)."""
    Y16 = yukawa16()
    Y = np.zeros((80, 48, 48), complex)
    for A in range(80):
        Y[A, 24:, 24:] = np.kron(Y16[A, 8:, 8:], F)
        Y[A, :24, 24:] = np.kron(Y16[A, :8, 8:], D)
        Y[A, 24:, :24] = np.kron(Y16[A, 8:, :8], D.T)
    return Y


def engine48():
    return RC.Engine(MODEL.theta, tauF48(), MODEL.grp, 3, 1, [4, 2, 2])


def engine16():
    return RC.Engine(MODEL.theta, MODEL.tauF, MODEL.grp, 3, 3, [4, 2, 2])


def lam_spec_of(eng, Y):
    return RC.Engine.three_channels(eng.fermion_tensor(Y))/GSQ


def T2_tensor_H():
    """2 (dd + dd + dd) on the 72 H fields, as a 5184 x 5184 matrix: q^4/24 contraction gives T^2."""
    d = np.eye(72)
    return (2*(np.einsum('ab,cd->abcd', d, d) + np.einsum('ac,bd->abcd', d, d)
               + np.einsum('ad,bc->abcd', d, d))).reshape(5184, 5184)


def H_block(lam):
    return np.ascontiguousarray(lam[:72, :72, :72, :72]).reshape(5184, 5184)


def portal_block(lam):
    return np.ascontiguousarray(lam[72:, 72:, :72, :72]).copy()       # (8, 8, 72, 72)


def lam0_full(lam_spec, lam_X_H, kap):
    lam = lam_spec.copy()
    lam[:72, :72, :72, :72] += kap*lam_X_H.reshape(72, 72, 72, 72)
    return lam


def majorana_family_matrix(Y):
    """Read Y_M from the H couplings, assuming the form Y^A_RR = c (H_A or conj H_A) (x) Y_M; return (Y_M, residual)."""
    Y16 = yukawa16()
    best = None
    for A in range(72):
        X = Y16[A, 8:, 8:]
        n2 = np.real(np.vdot(X, X))
        if n2 < 1e-12:
            continue
        blk = Y[A, 24:, 24:].reshape(8, 3, 8, 3)
        YM = np.einsum('ij,iajb->ab', np.conj(X), blk)/n2
        best = (A, X, YM)
        break
    A0, X0, YM = best
    YM = YM*YM1                       # Y16's Majorana block is yM1 H_A; so this is the canonical family matrix
    res = 0.0
    for A in range(72):
        X = Y16[A, 8:, 8:]/YM1
        res = max(res, float(np.max(np.abs(Y[A, 24:, 24:] - np.kron(X, YM)))))
    return YM, res


# ---------------------------------------------------------------- one-loop functions (as E2E D3)
def _cw(x, mu2, c, n, clip):
    x = np.asarray(x, float)
    if clip:
        x = np.clip(x, 0, None)
    ax = np.abs(x)
    m = ax > 1e-300
    out = np.zeros_like(x)
    out[m] = x[m]**2*(np.log(ax[m]/mu2) - c)
    return n*out/P64


def _d1(x, mu2, c, n, clip):
    x = np.asarray(x, float)
    if clip:
        x = np.clip(x, 0, None)
    out = np.zeros_like(x)
    m = np.abs(x) > 1e-300
    out[m] = x[m]*(2*np.log(np.abs(x[m])/mu2) - 2*c + 1)
    return n*out/P64


def _d2(x, mu2, c, n, clip):
    x = np.asarray(x, float)
    if clip:
        x = np.clip(x, 0, None)
    out = np.full_like(x, -np.inf)
    m = np.abs(x) > 1e-300
    out[m] = 2*np.log(np.abs(x[m])/mu2) - 2*c + 3
    return n*out/P64


SC = (1.5, 1.0, False)       # real scalar
VE = (5/6, 3.0, True)        # massive vector
FE = (1.5, -2.0, True)       # Weyl/Majorana fermion


def cw(x, mu2, kind):
    return _cw(x, mu2, *kind)


def cw1(x, mu2, kind):
    return _d1(x, mu2, *kind)


def cw2(x, mu2, kind):
    return _d2(x, mu2, *kind)


# ---------------------------------------------------------------- the NLL potential on the whole arena (E3F F6)
class NLLPot:
    """V(q) = (m0/2) q.M q + LH q^4/24 + sum f_s(eig(m0 M + K(q)); w) + vectors + fermions + bidoublet + wall.

    LH: 5184 x 5184 H-block quartic; u = (u10, u6, uphi): block-mass factors (M = u10 P10 + u6 P6; m_phi^2 = uphi m0^2
    + mphi_add); portal: (8, 8, 72, 72) phi-phi-H-H block of the quartic used for the bidoublet's masses; g4, gR: vector
    couplings; yhat: Majorana family Yukawas (singular values) in the loop; yhat0: matching-scale ones (wall); mu2: loop
    scale^2 (w^2); mu02: wall scale^2 (mu0^2). hloop=False drops the H loop (not used for cited results)."""

    def __init__(self, LH, u, portal, g4, gR, yhat, yhat0, mu2, mu02, mphi_add=0.0, hloop=True):
        self.LH = LH
        self.u = np.asarray(u, float)
        self.M = self.u[0]*P10 + self.u[1]*P6
        self.mdiag = None
        self.portal = portal
        self.Pf = portal.reshape(64, 5184)
        self.gg = np.array([g4]*15 + [gR]*3)
        self.yh2 = np.asarray(yhat, float)**2
        self.yh02 = np.asarray(yhat0, float)**2
        self.mu2, self.mu02 = float(mu2), float(mu02)
        self.mphi_add = float(mphi_add)
        self.hloop = hloop

    def mphi(self, m0):
        return self.u[2]*m0 + self.mphi_add

    def V_and_grad(self, q, m0, parts=False):
        qq = np.kron(q, q)
        Lq = self.LH @ qq
        L2 = Lq.reshape(72, 72)
        Mq = self.M @ q
        V = {}
        g = {}
        V['tree'] = 0.5*m0*float(q @ Mq) + float(qq @ Lq)/24
        g['tree'] = m0*Mq + L2 @ q/6
        if self.hloop:
            x, U = np.linalg.eigh(m0*self.M + L2/2)
            V['hloop'] = float(np.sum(cw(x, self.mu2, SC)))
            Wm = (U*cw1(x, self.mu2, SC)) @ U.T
            g['hloop'] = (Wm.reshape(-1) @ self.LH).reshape(72, 72) @ q
        # vectors
        v = np.einsum('xab,b->xa', THH, q)
        M2 = np.outer(self.gg, self.gg)*(v @ v.T)
        e, Uv = np.linalg.eigh(M2)
        V['vec'] = float(np.sum(cw(e, self.mu2, VE)))
        Fm = (Uv*cw1(e, self.mu2, VE)) @ Uv.T
        Fp = (self.gg[:, None]*Fm*self.gg[None, :]) @ v
        g['vec'] = 2*np.einsum('xac,xa->c', THH, Fp)
        # fermions (24 Majorana masses^2 yhat_j^2 g_k) and the wall
        H = EC.H_of(q)
        G = H @ H.conj().T
        eg, Ug = np.linalg.eigh(G)
        X = self.yh2[:, None]*eg[None, :]
        V['ferm'] = float(np.sum(cw(X, self.mu2, FE)))
        dF = np.sum(self.yh2[:, None]*cw1(X, self.mu2, FE), axis=0)
        g['ferm'] = EC.dtrX(H, (Ug*dF) @ Ug.conj().T)
        X0 = np.clip(self.yh02[:, None]*eg[None, :] - self.mu02, 0, None)
        V['wall'] = float(K_WALL*np.sum(X0**2))
        dW = np.sum(2*K_WALL*X0*self.yh02[:, None], axis=0)
        g['wall'] = EC.dtrX(H, (Ug*dW) @ Ug.conj().T)
        # bidoublet
        Kp = (self.Pf @ qq).reshape(8, 8)/2
        ep, Up = np.linalg.eigh(self.mphi(m0)*np.eye(8) + Kp)
        V['phi'] = float(np.sum(cw(ep, self.mu2, SC)))
        Fphi = (Up*cw1(ep, self.mu2, SC)) @ Up.T
        g['phi'] = (Fphi.reshape(64) @ self.Pf).reshape(72, 72) @ q
        Vt = sum(V.values())
        gt = sum(g.values())
        if parts:
            return Vt, gt, V, g
        return Vt, gt

    def V0(self, m0):
        """V at H = 0: the H block masses m0 u10 (x60), m0 u6 (x12) and the bidoublet (x8)."""
        return float(60*cw(np.array([m0*self.u[0]]), self.mu2, SC)[0] + 12*cw(np.array([m0*self.u[1]]), self.mu2, SC)[0]
                     + 8*cw(np.array([self.mphi(m0)]), self.mu2, SC)[0])


# ---------------------------------------------------------------- exact ray evaluation (E3F F7, RC)
class Ray:
    """Along q = r qhat (qhat = q_of_H of a unit-T direction): every piece is exact in r."""

    def __init__(self, pot, Hhat, QK=None):
        self.pot = pot
        self.qhat = EC.q_of_H(Hhat)
        qq = np.kron(self.qhat, self.qhat)
        if QK is None:
            Lq = pot.LH @ qq
            self.Q = float(qq @ Lq)/24
            self.K = Lq.reshape(72, 72)/2
        else:
            self.Q, self.K = float(QK[0]), QK[1]
        self.A2 = 0.5*float(self.qhat @ pot.M @ self.qhat)            # (m0/2) q.M q = m0 A2 r^2
        v = np.einsum('xab,b->xa', THH, self.qhat)
        ev = np.linalg.eigvalsh(np.outer(pot.gg, pot.gg)*(v @ v.T))
        ev[np.abs(ev) < 1e-12*max(1.0, np.max(np.abs(ev)))] = 0.0
        self.v = ev
        G = Hhat @ Hhat.conj().T
        eg = np.linalg.eigvalsh(G)
        eg[np.abs(eg) < 1e-12] = 0.0
        self.f = (pot.yh2[:, None]*eg[None, :]).ravel()
        self.f0 = (pot.yh02[:, None]*eg[None, :]).ravel()
        Kp = (pot.Pf @ qq).reshape(8, 8)/2
        ep = np.linalg.eigvalsh(Kp)
        ep[np.abs(ep) < 1e-12*max(1.0, np.max(np.abs(ep)))] = 0.0
        self.mu = ep

    @staticmethod
    def _simple(alpha, beta, r, mu2, kind):
        x = alpha + beta*r*r
        xp, xpp = 2*beta*r, 2*beta
        V = float(np.sum(cw(x, mu2, kind)))
        d1 = float(np.sum(cw1(x, mu2, kind)*xp))
        with np.errstate(invalid='ignore'):
            t2 = cw2(x, mu2, kind)*xp*xp
        t2 = np.where(np.abs(xp) < 1e-300, 0.0, t2)
        return V, d1, float(np.sum(t2 + cw1(x, mu2, kind)*xpp))

    def _hloop(self, m0, r, need=2):
        mu2 = self.pot.mu2
        x, U = np.linalg.eigh(m0*self.pot.M + r*r*self.K)
        V = float(np.sum(cw(x, mu2, SC)))
        if need == 0:
            return V, 0.0, 0.0
        D = U.T @ (2*r*self.K) @ U
        f1 = cw1(x, mu2, SC)
        d1 = float(np.sum(f1*np.diag(D)))
        if need == 1:
            return V, d1, 0.0
        D2 = U.T @ (2*self.K) @ U
        f2 = cw2(x, mu2, SC)
        dx = x[:, None] - x[None, :]
        with np.errstate(divide='ignore', invalid='ignore'):
            Dl = (f1[:, None] - f1[None, :])/dx
        close = np.abs(dx) < 1e-10*max(1e-30, np.max(np.abs(x)))
        Dl[close] = ((f2[:, None] + f2[None, :])/2)[close]
        return V, d1, float(np.sum(Dl*D*D) + np.sum(f1*np.diag(D2)))

    def derivs(self, m0, r, need=2):
        p = self.pot
        out = [m0*self.A2*r*r + self.Q*r**4, 2*m0*self.A2*r + 4*self.Q*r**3, 2*m0*self.A2 + 12*self.Q*r*r]
        pieces = []
        if p.hloop:
            pieces.append(self._hloop(m0, r, need))
        pieces.append(self._simple(0.0, self.v, r, p.mu2, VE))
        pieces.append(self._simple(0.0, self.f, r, p.mu2, FE))
        pieces.append(self._simple(p.mphi(m0), self.mu, r, p.mu2, SC))
        x0 = self.f0*r*r - p.mu02
        on = x0 > 0
        wall = (K_WALL*float(np.sum(x0[on]**2)), K_WALL*float(np.sum(2*x0[on]*2*self.f0[on]*r)),
                K_WALL*float(np.sum(2*(2*self.f0[on]*r)**2 + 2*x0[on]*2*self.f0[on])))
        pieces.append(wall)
        for pc in pieces:
            for i in range(3):
                out[i] += pc[i]
        return tuple(out)

    def V(self, m0, r):
        return self.derivs(m0, r, need=0)[0]


def QK_of(A, Hhat):
    """(Q, K) of a 5184 x 5184 quartic tensor A on the unit-T direction Hhat: Q = qq.A.qq/24, K = (A qq)/2."""
    qh = EC.q_of_H(Hhat)
    qq = np.kron(qh, qh)
    Aq = A @ qq
    return float(qq @ Aq)/24, Aq.reshape(72, 72)/2


def tune_D5(pot, r_w, ray=None):
    """m0^2 with dV/dr = 0 at r_w on the D5 ray (brentq; bracket as r6). Returns dict or None."""
    from scipy.optimize import brentq
    ray = ray or Ray(pot, EC.named_points()['D5'])
    m_LL = -2*ray.Q*r_w*r_w/max(ray.A2, 1e-300)
    D = max(abs(m_LL), 1e-3)
    lo, hi = m_LL - D, m_LL + D
    f = lambda m: ray.derivs(m, r_w, need=1)[1]
    flo, fhi = f(lo), f(hi)
    k = 0
    while flo*fhi > 0 and k < 40:
        D *= 2
        lo, hi = m_LL - D, m_LL + D
        flo, fhi = f(lo), f(hi)
        k += 1
    if flo*fhi > 0:
        return None
    m0 = brentq(f, lo, hi, xtol=1e-16, rtol=1e-14, maxiter=500)
    V, d1, d2 = ray.derivs(m0, r_w)
    return dict(m0sq=float(m0), m_LL=float(m_LL), V_D5=float(V), d1=float(d1), d2=float(d2), vacuum=bool(d2 > 0),
                Q_D5=ray.Q, A2=ray.A2)


def ray_min(ray, m0, r_w, rlo=0.02, rhi=3.0, n=60):
    from scipy.optimize import minimize_scalar
    rs = r_w*np.geomspace(rlo, rhi, n)
    Vs = np.array([ray.V(m0, r) for r in rs])
    i = int(np.argmin(Vs))
    a = rs[max(i - 1, 0)]
    b = rs[min(i + 1, n - 1)]
    if b > a:
        res = minimize_scalar(lambda r: ray.V(m0, r), bounds=(a, b), method='bounded', options=dict(xatol=1e-10*r_w))
        if res.fun < Vs[i]:
            return float(res.fun), float(res.x)
    return float(Vs[i]), float(rs[i])


RAY_NAMES = ['E', 'S_decuplet', 'T_colour2', 'C4_decuplet', 'E_decuplet', 'spread', 'sextet']


def ray_criteria(pot, r_w, rays=None):
    """RC(kappa) of E3F F7. rays: dict name -> Ray (built here if None)."""
    named = EC.named_points()
    if rays is None:
        rays = {k: Ray(pot, named[k]) for k in ['D5'] + RAY_NAMES}
    tu = tune_D5(pot, r_w, rays['D5'])
    out = dict(tuned=tu is not None)
    if tu is None:
        out.update(RC=False, fail='no tuning root')
        return out
    m0 = tu['m0sq']
    V0 = pot.V0(m0)
    out.update(tune=tu, V0=V0, dV0=tu['V_D5'] - V0)
    mins = {}
    for k in RAY_NAMES:
        Vm, rm = ray_min(rays[k], m0, r_w)
        mins[k] = dict(V=Vm, r=rm/r_w, dV=Vm - tu['V_D5'])
    out['ray_mins'] = mins
    fails = []
    if not tu['vacuum']:
        fails.append('D5 not a vacuum')
    if not tu['V_D5'] < V0:
        fails.append('symmetric point below D5')
    for k, d in mins.items():
        if not d['V'] > tu['V_D5']:
            fails.append(f'{k} ray below D5')
    out['RC'] = not fails
    out['fail'] = '; '.join(fails)
    return out


# ---------------------------------------------------------------- classification (E2E D6 with yhat_max)
def classify(q, yhat_max, mu02):
    H = EC.H_of(q)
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
    nrm = np.sum(np.abs(H)**2)
    sext = float(np.sum(np.abs(Hs)**2)/nrm) if nrm > 0 else 0.0
    return dict(rank_one=bool(rank1), sigma_ratios=(s/s[0]).round(6).tolist() if s[0] > 0 else [0.0]*8, delta=delta,
                D5_orbit=bool(rank1 and delta < 1e-6),
                colour_marg=(np.sort(np.linalg.eigvalsh(A)/T)[::-1].round(6).tolist() if T > 0 else []),
                weak_marg=(np.sort(np.linalg.eigvalsh(Bm)/T)[::-1].round(6).tolist() if T > 0 else []),
                sextet_frac=sext, wall=bool(yhat_max**2*s[0]**2 > 0.98*mu02), T=T)


# ---------------------------------------------------------------- starts (E3F F7: 34 record + 20 as r6)
def starts54():
    import e2e_run as ER
    rng = np.random.default_rng(778)
    st = list(ER.STARTS)
    for i in range(20):
        z = rng.normal(size=72)
        st.append((f'gauss{i:02d}', [0.5, 0.8, 1.0, 1.3, 2.0][i % 5], z*np.sqrt(2)/np.linalg.norm(z)))
    return st


def multistart_D7(pot, r_w, yhat_max, mu02, m0=None, starts=None, log=None):
    """D7 of E3F F7 at the tuned m0^2 (tuned here unless given)."""
    from scipy.optimize import minimize
    import time
    t0 = time.time()
    tu = tune_D5(pot, r_w)
    if tu is None:
        return dict(tuned=False, D7=False, reason='no tuning root')
    m0 = tu['m0sq'] if m0 is None else m0
    qd = r_w*EC.QD5
    VD = pot.V_and_grad(qd, m0)[0]
    scale = abs(VD) if VD != 0 else 1.0
    rows = []
    for name, rad, uu in (starts or starts54()):
        def fun(q):
            V, g = pot.V_and_grad(q, m0)
            return V/scale, g/scale
        res = minimize(fun, rad*r_w*uu, jac=True, method='L-BFGS-B',
                       options=dict(maxiter=5000, ftol=1e-16, gtol=1e-14, maxls=50))
        cl = classify(res.x, yhat_max, mu02)
        rows.append(dict(start=name, V=float(res.fun*scale), dV_rel=float(res.fun - VD/scale), nit=int(res.nit),
                         status=int(res.status), cls=cl))
        if log:
            log(f"    {name}: dV/|V| {rows[-1]['dV_rel']:+.3e} D5orbit {cl['D5_orbit']} wall {cl['wall']} nit {res.nit}")
    tol = 1e-9*scale
    bad = [x for x in rows if x['V'] < VD - tol and ((not x['cls']['D5_orbit']) or x['cls']['wall'])]
    on = [x for x in rows if x['cls']['D5_orbit'] and not x['cls']['wall']]
    orbit_spread = max((abs(x['V'] - VD)/scale for x in on), default=0.0)
    nonD5 = [x for x in rows if not x['cls']['D5_orbit']]
    best = min(nonD5, key=lambda x: x['V']) if nonD5 else None
    return dict(tuned=True, tune=tu, m0sq=m0, V_D5=VD, vacuum=tu['vacuum'], D7=bool(tu['vacuum'] and not bad),
                n=len(rows), n_D5=len(on), n_bad=len(bad), orbit_spread=orbit_spread, best_nonD5=best,
                seconds=round(time.time() - t0, 1), rows=rows)


# ---------------------------------------------------------------- I/O helpers
def tdir(name):
    d = SCRATCH / name.replace('(', '_').replace(')', '').replace('.', 'p')
    d.mkdir(parents=True, exist_ok=True)
    keep = d / '.keep'                     # an empty folder in the scratchpad can be removed before the first save (N6)
    if not keep.exists():
        keep.write_text(name, encoding='utf-8')
    return d


def jdump(path, obj):
    pathlib.Path(path).write_text(json.dumps(obj, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist')
                                             else (float(o) if isinstance(o, (np.floating,)) else str(o))),
                                  encoding='utf-8')
