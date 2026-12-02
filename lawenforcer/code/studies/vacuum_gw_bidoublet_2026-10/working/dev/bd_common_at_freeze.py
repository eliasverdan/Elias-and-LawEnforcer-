"""Bidoublet follow-up to the Gildener-Weinberg vacuum test (BD_FROZEN.txt): common module.

Import-safe apart from one check: once PREFIX_SHA is pinned, importing verifies the frozen prefix's sha256 and refuses
to continue on a mismatch. Nothing heavy is built on import; tensors are built by explicit calls.

Canonical units of the engine, mu0 = Lambda = 1. Fields x in R^80 (BD_FROZEN D1): x[:72] = q (H, the parent's
coordinates) and x[72:] = the complex bidoublet in the record's basis (Phi = sum_A x[72+A] Cb_A, |Phi|_F = |x[72:]|).
Treatment T2 only (the parent's resummed RK4 flow of lam, Y, g), with the block masses m = (m10^2, m6^2, mphi^2) run at
every RK4 stage by the record's mass_beta_matrix (D2).
V_eff(x; t) = (1/2) x.M2.x + lam(x,x,x,x)/24 + V_1(x; mu = e^t) + wall (D3). V_1 runs over the 80 x 80 scalar mass
matrix M2 + lam.(x x)/2, all 21 vectors (weights g[grp]) and all 16 Weyl fermions (mass matrix x.Y), MS-bar, Landau
gauge. The wall acts on the fermion masses at the matching-scale Yukawas Y0.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import os
import sys
import time
import pathlib
import hashlib
HERE = pathlib.Path(__file__).resolve().parent
GW = HERE.parents[1] / 'vacuum_gw_2026-10' / 'working'
if str(GW) not in sys.path:
    sys.path.insert(0, str(GW))
os.environ.setdefault('GW_SCRATCH', str(_REPO / "scratch/bd_tensors"))
import gw_deps  # noqa: E402,F401  (the parent's guard, unchanged; it must come before numpy)
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402  (unchanged; it verifies GW_FROZEN.txt's prefix on import)
import e2e_common as EC  # noqa: E402  (unchanged)
from ro_common import PI16, mass_beta_matrix, Cb  # noqa: E402  (unchanged record engine module)

PROTOCOL = HERE / 'BD_FROZEN.txt'
PREFIX_SHA = '59bf253dbdadc9f0b863a86bde59fab78538902a567be3c31e2ebc0330f88a87'
MARKER = b'\n=== END OF FROZEN PREFIX ===\n'


def protocol_sha():
    b = PROTOCOL.read_bytes()
    j = b.index(MARKER) + len(MARKER)
    return hashlib.sha256(b[:j]).hexdigest()


FROZEN = PREFIX_SHA != 'PLACEHOLDER'
SHA = protocol_sha() if PROTOCOL.exists() else None
if FROZEN and SHA != PREFIX_SHA:
    raise RuntimeError(f'BD_FROZEN.txt frozen prefix sha256 {SHA} != pinned {PREFIX_SHA}')

SCR = pathlib.Path(os.environ['GW_SCRATCH'])
KAP_REF = 1.07
GRID = [1.000, 1.010, 1.020, 1.030, 1.050, 1.070, 1.100, 1.130, 1.1425]     # the parent's T2 grid
K_TOL = 2.5e-3
H_STEP = -0.5
T_FLOOR = -12.0
FLAT_TOL = 1e-10
GLOB_TOL = 1e-9
SEC_TOL = 1e-12
ORBIT_TOL = 1e-4
SHARE_TOL = 1e-6
HESS_REL = 1e-5
HESS_TOL = 1e-8
LADDER = (1.05, 2.0, 4.0)
M_CAP = 1.0                                   # bidoublet masses above the matching scale are outside the EFT
OPT = dict(maxiter=5000, ftol=1e-15, gtol=1e-12, maxls=50)
P64 = 64*np.pi**2
LAM_GEV = EC.LAM_GEV
MODEL = EC.MODEL
THETA = np.array(MODEL.theta)                 # (21, 80, 80): 15 SU(4), 3 SU(2)_L, 3 SU(2)_R generators
GRP = np.array(MODEL.grp)                     # 0, 1, 2
P10, P6, PPHI = MODEL.P10, MODEL.P6, MODEL.Pphi
CB = np.array(Cb)                             # (8, 2, 2)
QD5 = GC.QD5
XD5 = np.concatenate([QD5, np.zeros(8)])      # |XD5| = sqrt 2; x = rho XD5 is the parent's D5 ray (rho = Takagi value)
ND5 = XD5/np.sqrt(2)
CPR = EC.cfg_params('R')
H_IDX = list(range(72))
PHI_IDX = list(range(72, 80))


def plog(s):
    print(s, flush=True)


def jsonable(x):
    return GC.jsonable(x)


# ---------------------------------------------------------------- engine, masses and the flow (D2)
def setup():
    """The parent's engine (gw_common.setup_engine, unchanged) and the tree kernel of K_phi(QD5): the doublet that the
    product vacuum leaves massless (D4)."""
    E = GC.setup_engine()
    K0 = (GC.Pblock(E['lam_spec']) @ np.kron(QD5, QD5)).reshape(8, 8)/2
    w, U = np.linalg.eigh(K0)
    E['ker'] = U[:, np.abs(w) < 1e-12*np.max(np.abs(w))]
    E['K0_eig'] = w
    return E


def M2_of(m):
    """The mass matrix (V contains (1/2) x.M2.x) of the block masses m = (m10^2, m6^2, mphi^2)."""
    return m[0]*P10 + m[1]*P6 + m[2]*PPHI


def rk4m_step(eng, lam, Y, g, m, h):
    """One RK4 step of (lam, Y, g), arithmetically identical to gw_common.rk4_step, and of the block masses with
    16 pi^2 dm/dt = B(lam, Y, g) m (ro_common.mass_beta_matrix at every stage, as e2e referee r7). Returns the new state
    and the largest block-closure residual seen."""
    accL = np.zeros_like(lam)
    accY = np.zeros_like(Y)
    accg = np.zeros_like(g)
    accm = np.zeros(3)
    lam_s, Y_s, g_s, m_s = lam, Y, g, m
    offd = 0.0
    for wgt, fac in ((1, 0.5), (2, 0.5), (2, 1.0), (1, None)):
        dl, dY, dg = eng.beta(lam_s, Y_s, g_s)
        Bm, od = mass_beta_matrix(eng, MODEL, lam_s, Y_s, g_s)
        offd = max(offd, float(od))
        dm = Bm @ m_s
        accL += wgt*dl
        accY += wgt*dY
        accg += wgt*dg
        accm += wgt*dm
        if fac is not None:
            lam_s = lam + fac*h*dl/PI16
            Y_s = Y + fac*h*dY/PI16
            g_s = g + fac*h*dg/PI16
            m_s = m + fac*h*dm/PI16
        del dl
    return lam + h*accL/(6*PI16), Y + h*accY/(6*PI16), g + h*accg/(6*PI16), m + h*accm/(6*PI16), offd


class Flow80:
    def __init__(self, E, kap, m0=(0.0, 0.0, 1.0)):
        self.eng = E['eng']
        self.lam = E['lam_spec'] + kap*E['lam_X']
        self.Y = E['Y0'].copy()
        self.g = E['g0'].copy()
        self.m = np.array(m0, float)
        self.t = 0.0
        self.offd = 0.0

    def state(self):
        return (self.lam, self.Y, self.g, self.m, self.t)

    def step(self, h):
        self.lam, self.Y, self.g, self.m, od = rk4m_step(self.eng, self.lam, self.Y, self.g, self.m, h)
        self.t += h
        self.offd = max(self.offd, od)


# ---------------------------------------------------------------- the quartic form on the 80 fields
def Lmat(lam):
    return np.ascontiguousarray(lam).reshape(6400, 6400)


DROP_REL = 1e-15
GAP_REL = 1e-12
GAP_LOG = []


def Lsparse(lam):
    """The quartic tensor as a 6400 x 6400 CSR matrix for the analysis products (D3): entries at or below
    DROP_REL max|lam| (roundoff residues of symmetry zeros) are dropped. The gap is checked: if any kept entry lies
    below GAP_REL max|lam|, the dense matrix is returned instead. The flow always uses the dense tensor."""
    import scipy.sparse as sp
    L = Lmat(lam)
    a = np.abs(L)
    mx = float(a.max())
    keep = a > DROP_REL*mx
    dropped = float(a[~keep].max()) if (~keep).any() else 0.0
    kept_min = float(a[keep].min())
    info = dict(nnz=int(keep.sum()), max=mx, dropped_max_rel=dropped/mx, kept_min_rel=kept_min/mx)
    del a
    if kept_min < GAP_REL*mx:
        info['dense'] = True
        GAP_LOG.append(info)
        return L
    S = sp.csr_matrix(np.where(keep, L, 0.0))
    info['dense'] = False
    GAP_LOG.append(info)
    return S


def as_L(lam_or_L):
    """A 4-index tensor becomes Lsparse(tensor); a prepared 6400 x 6400 matrix (dense or CSR) is used as is."""
    if getattr(lam_or_L, 'ndim', 2) == 4:
        return Lsparse(lam_or_L)
    return lam_or_L


def quartic80(x, L):
    xx = np.kron(x, x)
    Lx = L @ xx
    return float(xx @ Lx)/24, Lx.reshape(80, 80) @ x/6


def R80(x, L):
    return quartic80(x, L)[0]/float(x @ x)**2


def R80g(x, L):
    V, g = quartic80(x, L)
    n2 = float(x @ x)
    return V/n2**2, g/n2**2 - 4*V*x/n2**3


def quartic_batch(L, X):
    n = X.shape[1]
    XX = (X[:, None, :]*X[None, :, :]).reshape(6400, n)
    LQ = L @ XX
    return np.einsum('kn,kn->n', XX, LQ)/24, np.einsum('abn,bn->an', LQ.reshape(80, 80, n), X)/6


def plane80(lam):
    """The (D5, doublet) plane (A7): Q = V_4(XD5), the portal eigenvalues of K_phi(QD5) = lam[phi phi H H].(QD5 QD5)/2,
    d = V_4 along the lowest eigenvector, and the plane's minimum of R."""
    L = Lmat(lam)
    Q = 4*R80(XD5, L)
    Kp = (GC.Pblock(lam) @ np.kron(QD5, QD5)).reshape(8, 8)/2
    w, U = np.linalg.eigh(Kp)
    e = np.concatenate([np.zeros(72), U[:, 0]])
    d = R80(e, L)
    k = float(w[0])
    us = np.linspace(0.0, 1.0, 20001)
    Rp = (Q/4)*us**2 + (k/4)*us*(1 - us) + d*(1 - us)**2
    i = int(np.argmin(Rp))
    return dict(Q=Q, k=k, k_hi=float(w[-1]), d=d, disc=k*k - 16*Q*d, R_plane_min=float(Rp[i]),
                phi_share_at_min=float(1 - us[i]))


# ---------------------------------------------------------------- V_eff on the 80 fields (D3)
def _sym_apply(U, d):
    return (U*d[..., None, :]) @ np.swapaxes(U, -1, -2).conj()


class Pot80:
    """V_eff(x; t) of D3 on the 80 fields: tree (1/2) x.M2.x + V_4; one loop with the scalar mass matrix
    M2 + lam.(x x)/2 (80 x 80), the vector mass matrix g_X g_Y (theta_X x).(theta_Y x) (21 x 21) and the fermion mass
    matrix x.Y (16 x 16, Weyl), MS-bar at mu = e^t, Landau gauge; plus the wall on the fermion masses at Y0."""

    def __init__(self, lam, Y, g, t, Y0, M2=None, wall=True):
        self.L = as_L(lam)
        self.Y = np.asarray(Y)
        self.Y0 = np.asarray(Y0)
        self.g = np.asarray(g, float)
        self.w = self.g[GRP]
        self.WTH = (self.w[:, None, None]*THETA).reshape(1680, 80)      # rows (X, a): g_X theta_X[a, :]
        self.Yf = self.Y.reshape(80, 256)
        self.t = float(t)
        self.mu2 = float(np.exp(2*t))
        self.M2 = np.zeros((80, 80)) if M2 is None else np.asarray(M2, float)
        self.wall = bool(wall)
        self.V0 = float(np.sum(EC.fs(np.linalg.eigvalsh(self.M2), self.mu2)))
        self.yM = GC.yM_of(self.Y)

    # single point
    def parts(self, x):
        xx = np.kron(x, x)
        Lx = self.L @ xx
        out = [('tree', float(xx @ Lx)/24 + 0.5*float(x @ self.M2 @ x), Lx.reshape(80, 80) @ x/6 + self.M2 @ x)]
        e, U = np.linalg.eigh(self.M2 + Lx.reshape(80, 80)/2)
        W = (U*EC.dfs(e, self.mu2)) @ U.T
        out.append(('scal', float(np.sum(EC.fs(e, self.mu2))), (self.L @ W.reshape(-1)).reshape(80, 80) @ x))
        wv = (self.WTH @ x).reshape(21, 80)
        e, U = np.linalg.eigh(wv @ wv.T)
        u = ((U*EC.dfv(e, self.mu2)) @ U.T) @ wv
        out.append(('vec', float(np.sum(EC.fv(e, self.mu2))), 2*(self.WTH.T @ u.reshape(-1))))
        M = np.tensordot(x, self.Y, axes=(0, 0))
        e, U = np.linalg.eigh(M @ M.conj().T)
        F = (U*EC.dfF(e, self.mu2)) @ U.conj().T
        out.append(('ferm', float(np.sum(EC.fF(e, self.mu2))),
                    2*np.real(self.Yf @ (M.conj().T @ F).T.reshape(-1))))
        if self.wall:
            out.append(('wall',) + wall80(x, self.Y0))
        return out

    def __call__(self, x):
        V, g = 0.0, np.zeros(80)
        for _, v_, g_ in self.parts(x):
            V += v_
            g = g + g_
        return V, g

    def loops(self, x):
        return sum(v_ for n_, v_, _ in self.parts(x) if n_ not in ('tree', 'wall'))

    # batched (D5): columns of X (80, n)
    def batch(self, X):
        """V (n,) and gradients (80, n). The scalar-loop gradient uses L's (ab)<->(cd) symmetry, (W L)^T = L W^T, for
        a fast GEMM shape (K5 reports the asymmetry of L)."""
        X = np.asarray(X, float)
        n = X.shape[1]
        XX = (X[:, None, :]*X[None, :, :]).reshape(6400, n)
        LQ = self.L @ XX
        M2X = self.M2 @ X
        V = np.sum(XX*LQ, axis=0)/24 + 0.5*np.sum(X*M2X, axis=0)
        G = np.einsum('abn,bn->an', LQ.reshape(80, 80, n), X)/6 + M2X
        S = self.M2[None] + np.moveaxis(LQ.reshape(80, 80, n), 2, 0)/2
        e, U = np.linalg.eigh(S)
        V = V + np.sum(EC.fs(e, self.mu2), axis=1)
        Wm = _sym_apply(U, EC.dfs(e, self.mu2))
        GW_ = self.L @ Wm.reshape(n, 6400).T
        G = G + np.einsum('abn,bn->an', GW_.reshape(80, 80, n), X)
        wvT = np.ascontiguousarray(np.transpose((self.WTH @ X).reshape(21, 80, n), (2, 0, 1)))
        e, U = np.linalg.eigh(wvT @ np.swapaxes(wvT, 1, 2))
        V = V + np.sum(EC.fv(e, self.mu2), axis=1)
        u = _sym_apply(U, EC.dfv(e, self.mu2)) @ wvT
        G = G + 2*(self.WTH.T @ u.reshape(n, 1680).T)
        M = np.tensordot(X.T, self.Y, axes=(1, 0))
        Md = np.conj(np.swapaxes(M, 1, 2))
        e, U = np.linalg.eigh(M @ Md)
        V = V + np.sum(EC.fF(e, self.mu2), axis=1)
        F = _sym_apply(U, EC.dfF(e, self.mu2))
        G = G + 2*np.real(self.Yf @ np.swapaxes(Md @ F, 1, 2).reshape(n, 256).T)
        if self.wall:
            Vw, Gw = wall80_batch(X, self.Y0)
            V = V + Vw
            G = G + Gw
        return V, G

    def spectrum(self, nhat):
        """(k, n, C) with m^2 = k s^2 along x = s nhat, |nhat| = 1, for the mass-independent part (A3)."""
        xx = np.kron(nhat, nhat)
        out = [(x, 1.0, 1.5) for x in np.linalg.eigvalsh((self.L @ xx).reshape(80, 80)/2)]
        wv = self.w[:, None]*np.einsum('xab,b->xa', THETA, nhat)
        out += [(x, 3.0, 5/6) for x in np.linalg.eigvalsh(wv @ wv.T)]
        M = np.tensordot(nhat, self.Y, axes=(0, 0))
        out += [(x, -2.0, 1.5) for x in np.linalg.eigvalsh(M @ M.conj().T)]
        return out


def wall80(x, Y0):
    M = np.tensordot(x, Y0, axes=(0, 0))
    e, U = np.linalg.eigh(M @ M.conj().T)
    xp = np.clip(e - 1.0, 0, None)
    X = (U*(2*EC.K_WALL*xp)) @ U.conj().T
    return float(EC.K_WALL*np.sum(xp**2)), 2*np.real(Y0.reshape(80, 256) @ (M.conj().T @ X).T.reshape(-1))


def wall80_batch(X, Y0):
    n = X.shape[1]
    M = np.tensordot(X.T, Y0, axes=(1, 0))
    Md = np.conj(np.swapaxes(M, 1, 2))
    e, U = np.linalg.eigh(M @ Md)
    xp = np.clip(e - 1.0, 0, None)
    W = _sym_apply(U, 2*EC.K_WALL*xp)
    return (EC.K_WALL*np.sum(xp**2, axis=1),
            2*np.real(Y0.reshape(80, 256) @ np.swapaxes(Md @ W, 1, 2).reshape(n, 256).T))


def fermion_mass_max(x, Y):
    return float(np.linalg.svd(np.tensordot(x, Y, axes=(0, 0)), compute_uv=False)[0])


def gw_analytic80(pot, nhat, mu):
    """A3's analytic radius along nhat (mass-independent part): V = s^4 [Q + B ln(s^2/mu^2) + D]."""
    nhat = nhat/np.linalg.norm(nhat)
    Q = quartic80(nhat, pot.L)[0]
    sp = pot.spectrum(nhat)
    kmax = max(abs(k) for k, _, _ in sp)
    B = sum(n*k*k for k, n, _ in sp if abs(k) > 1e-14*kmax)/P64
    D = sum(n*k*k*(np.log(abs(k)) - C) for k, n, C in sp if abs(k) > 1e-14*kmax)/P64
    out = dict(Q=Q, B=B, D=D, n_neg_scalar=int(sum(1 for k, n, _ in sp if n == 1.0 and k < -1e-10*kmax)))
    if B > 0:
        lr2 = -(Q + D)/B - 0.5
        out.update(ln_s2_over_mu2=lr2, s=float(mu*np.exp(lr2/2)), rho_eq=float(mu*np.exp(lr2/2)/np.sqrt(2)))
    return out


# ---------------------------------------------------------------- the radial minimum (A3, B0, B3)
def radial80(pot, nhat, mu):
    """G7 of the parent (with its N2 fix) along a unit direction nhat: x = s nhat, a 200-point grid in ln s on
    [ln(sqrt2 1e-3 mu), ln s_wall] with s_wall = 0.98/sigma_max(nhat.Y0) (the largest fermion mass at the matching-scale
    Yukawas reaches 0.98 mu0), then the refinement bracketing the best grid point with its neighbour(s); interior iff
    dV/ds changes sign inside the bracket (or an interior grid minimum). GW iff interior, V - V0 < 0 and d2V/ds2 > 0.
    For D5 (nhat = ND5) s = sqrt2 rho and the grid is the parent's."""
    from scipy.optimize import minimize_scalar, brentq
    nhat = nhat/np.linalg.norm(nhat)
    s_wall = 0.98/fermion_mass_max(nhat, pot.Y0)
    lo, hi = np.log(np.sqrt(2)*1e-3*mu), np.log(s_wall)
    if lo >= hi:
        return dict(GW=False, interior=False, reason='empty grid', s_wall=s_wall)
    xs = np.linspace(lo, hi, 200)
    vals = pot.batch(np.exp(xs)[None, :]*nhat[:, None])[0]
    i = int(np.argmin(vals))

    def dVds(s):
        return float(pot(s*nhat)[1] @ nhat)
    ia, ib = max(i - 1, 0), min(i + 1, len(xs) - 1)
    a, b = float(np.exp(xs[ia])), float(np.exp(xs[ib]))
    if dVds(a) < 0 < dVds(b):
        s = brentq(dVds, a, b, xtol=1e-15*b, rtol=1e-14, maxiter=500)
        interior = True
    elif 0 < i < len(xs) - 1:
        r = minimize_scalar(lambda x: pot(np.exp(x)*nhat)[0], bounds=(xs[ia], xs[ib]), method='bounded',
                            options=dict(xatol=1e-13))
        s = float(np.exp(r.x))
        interior = True
    else:
        s = float(np.exp(xs[i]))
        interior = False
    V = float(pot(s*nhat)[0])
    h = 1e-4*s
    d2 = (dVds(s + h) - dVds(s - h))/(2*h)
    return dict(s=s, rho_eq=s/np.sqrt(2), V=V, dV0=V - pot.V0, d2_s=float(d2), d2_rho=float(2*d2), dVds=dVds(s),
                grid_index=i, interior=bool(interior), s_wall=s_wall,
                GW=bool(interior and V - pot.V0 < 0 and d2 > 0))


# ---------------------------------------------------------------- Hessians (D7)
def hess80(pot, x, idx):
    """Central differences of the analytic gradient (one batched call), step HESS_REL |x|, symmetrised."""
    idx = list(idx)
    h = HESS_REL*float(np.linalg.norm(x))
    cols = []
    for a in idx:
        e = np.zeros(80)
        e[a] = h
        cols += [x + e, x - e]
    _, G = pot.batch(np.array(cols).T)
    Hm = np.array([(G[:, 2*j] - G[:, 2*j + 1])/(2*h) for j in range(len(idx))]).T
    Hb = Hm[idx, :]
    return (Hb + Hb.T)/2


def n_negative(eigs):
    tol = HESS_TOL*max(float(np.max(np.abs(eigs))), 1e-300)
    return int(np.sum(eigs < -tol)), tol


# ---------------------------------------------------------------- classification and orbits (D6)
def phi_mat(p):
    return np.tensordot(p, CB, axes=(0, 0))


def classify80(x, Y0):
    q, p = x[:72], x[72:]
    n2 = float(x @ x)
    sh, sp = float(q @ q)/n2, float(p @ p)/n2
    out = dict(norm=float(np.sqrt(n2)), H_share=sh, phi_share=sp)
    H = EC.H_of(q)
    G = H @ H.conj().T
    if sh > 1e-30:
        c = EC.classify(q, CPR)
        out['H'] = dict(rank_one=c['rank_one'], sigma_ratios=c['sigma_ratios'][:4], delta=c['delta'],
                        D5_orbit=c['D5_orbit'], colour_marg=c['colour_marg'], weak_marg=c['weak_marg'],
                        sextet_frac=c['sextet_frac'])
    else:
        out['H'] = None
    Phi = phi_mat(p)
    sv = np.linalg.svd(Phi, compute_uv=False)
    out['phi_sv'] = sv.tolist()
    if sp > 1e-30 and sh > 1e-30:
        w, U = np.linalg.eigh(EC.Bc_of(G))
        out['phi_in_light_R'] = float(np.linalg.norm(Phi @ U[:, 0])**2/np.linalg.norm(Phi)**2)
    mf = fermion_mass_max(x, Y0)
    out['fermion_mass_max_Y0'] = mf
    out['wall'] = bool(mf**2 > 0.98)
    out['D5_orbit80'] = bool(out['H'] is not None and out['H']['D5_orbit'] and sp < SHARE_TOL)
    return out


def invariants80(x):
    q, p = x[:72], x[72:]
    n = float(np.linalg.norm(x))
    H = EC.H_of(q)
    sH = np.sort(np.linalg.svd(H, compute_uv=False))[::-1]
    Phi = phi_mat(p)
    sP = np.sort(np.linalg.svd(Phi, compute_uv=False))[::-1]
    al = float(np.real(np.trace(EC.Bc_of(H @ H.conj().T) @ Phi.conj().T @ Phi)))
    return np.concatenate([sH/n, sP/n, [al/n**4]]), n


def same_orbit80(x, y, tol=ORBIT_TOL):
    a, na = invariants80(x)
    b, nb = invariants80(y)
    return bool(np.max(np.abs(a - b)) < tol and abs(na - nb) < tol*max(na, nb))


# ---------------------------------------------------------------- starts (D4)
def sphere_starts(ker, seed=20261021):
    """174 directions on the 80-sphere: the parent's 54 (phi = 0), the same 54 with a phi part (share 1/4), 16 D5 plus
    massless-doublet directions (phi shares spread over (0, 1)), 20 pure-phi and 30 Gaussian 80-dim directions."""
    rng = np.random.default_rng(seed)
    out = []
    for name, rad, u in GC.STARTS:
        out.append((name, np.concatenate([u/np.linalg.norm(u), np.zeros(8)])))
    for name, rad, u in GC.STARTS:
        w = rng.normal(size=8)
        w /= np.linalg.norm(w)
        out.append((name + '+phi', np.concatenate([np.cos(np.pi/6)*u/np.linalg.norm(u), np.sin(np.pi/6)*w])))
    for i in range(16):
        th = (i + 0.5)/16*np.pi/2
        e = ker @ rng.normal(size=ker.shape[1])
        e /= np.linalg.norm(e)
        out.append((f'D5dbl{i:02d}', np.concatenate([np.cos(th)*ND5[:72], np.sin(th)*e])))
    for i in range(20):
        w = rng.normal(size=8)
        out.append((f'phi{i:02d}', np.concatenate([np.zeros(72), w/np.linalg.norm(w)])))
    for i in range(30):
        z = rng.normal(size=80)
        out.append((f'g80_{i:02d}', z/np.linalg.norm(z)))
    return out


def light_starts(ss):
    """The 32 light starts (A1): the 16 D5-doublet directions, the first 8 phi-perturbed parent directions and the first
    8 Gaussian ones."""
    d = [s for s in ss if s[0].startswith('D5dbl')]
    p = [s for s in ss if s[0].endswith('+phi')][:8]
    g = [s for s in ss if s[0].startswith('g80_')][:8]
    return d + p + g


def arena_starts(x_ref, ker, seed=20261022):
    """120 arena starts scaled by the reference point's radius s (D4): the parent's 54 G9 starts (phi = 0), 27 of them
    with a phi part, 15 D5 plus massless-doublet points, 2 perturbed copies of the reference, 8 pure-phi and 14 Gaussian
    80-dim points."""
    rng = np.random.default_rng(seed)
    s = float(np.linalg.norm(x_ref))
    rho = s/np.sqrt(2)
    out = []
    for name, rad, u in GC.STARTS:
        out.append((name, np.concatenate([rad*rho*u, np.zeros(8)])))
    for name, rad, u in GC.STARTS[::2]:
        w = rng.normal(size=8)
        w /= np.linalg.norm(w)
        out.append((name + '+phi', rad*s*np.concatenate([np.cos(np.pi/6)*u/np.linalg.norm(u), np.sin(np.pi/6)*w])))
    for c in (0.7, 1.0, 1.4):
        for th in (0.1, 0.25, 0.4, 0.55, 0.7):
            e = ker @ rng.normal(size=ker.shape[1])
            e /= np.linalg.norm(e)
            a = th*np.pi/2
            out.append((f'D5dbl_c{c}_th{th}', c*s*np.concatenate([np.cos(a)*ND5[:72], np.sin(a)*e])))
    for i in range(2):
        z = rng.normal(size=80)
        out.append((f'ref{i}', x_ref + 1e-3*s*z/np.linalg.norm(z)))
    for c in (0.5, 0.7, 1.0, 1.4, 2.0, 0.6, 1.2, 1.7):
        w = rng.normal(size=8)
        out.append((f'phi_c{c}', c*s*np.concatenate([np.zeros(72), w/np.linalg.norm(w)])))
    for i in range(14):
        z = rng.normal(size=80)
        r = float(np.exp(rng.uniform(np.log(0.3), np.log(3.0))))
        out.append((f'g80_{i:02d}', r*s*z/np.linalg.norm(z)))
    return out


# ---------------------------------------------------------------- optimisers (D5)
def sphere_descend(L, X, iters):
    """Batched projected descent of V_4 on the unit sphere (referee r4c's descend): a column takes its step only if V_4
    does not increase; steps grow by 1.3 on success and shrink by 0.4 on failure."""
    X = X/np.linalg.norm(X, axis=0)
    V, G = quartic_batch(L, X)
    eta = np.full(X.shape[1], 1.0)
    for _ in range(iters):
        RG = G - np.sum(G*X, axis=0)*X
        Xn = X - eta*RG
        Xn /= np.linalg.norm(Xn, axis=0)
        Vn, Gn = quartic_batch(L, Xn)
        acc = Vn <= V
        X[:, acc] = Xn[:, acc]
        V[acc] = Vn[acc]
        G[:, acc] = Gn[:, acc]
        eta = np.where(acc, eta*1.3, eta*0.4)
    return X, V


def polish_sphere(L, x0, scale):
    from scipy.optimize import minimize

    def fun(x):
        R, g = R80g(x, L)
        return R/scale, g/scale
    r = minimize(fun, x0/np.linalg.norm(x0), jac=True, method='L-BFGS-B', options=OPT)
    x = r.x/np.linalg.norm(r.x)
    return R80(x, L), x, int(r.nit)


def sphere_min80(L, starts, scale, Y0, n_polish=12, iters=400):
    """FIRST on the 80-sphere (A2): batched descent of all starts, L-BFGS-B polish of the n_polish lowest."""
    names = [s[0] for s in starts]
    X, V = sphere_descend(L, np.array([s[1] for s in starts], float).T, iters)
    order = np.argsort(V)
    pol = []
    for i in order[:n_polish]:
        R, x, nit = polish_sphere(L, X[:, i], scale)
        pol.append(dict(R=R, start=names[i], x=x, nit=nit))
    pol.sort(key=lambda z: z['R'])
    best = pol[0]
    other = [p_ for p_ in pol[1:] if not same_orbit80(p_['x'], best['x'])]
    return dict(Rmin=best['R'], start=best['start'], x=best['x'], n=len(starts),
                n_below=int(np.sum(V < -FLAT_TOL)), descended_min=float(V.min()), cls=classify80(best['x'], Y0),
                second_orbit=(None if not other else dict(R=other[0]['R'], start=other[0]['start'],
                                                          cls=classify80(other[0]['x'], Y0))))


def sphere_light(L, starts, scale, iters=300, n_polish=3):
    names = [s[0] for s in starts]
    X, V = sphere_descend(L, np.array([s[1] for s in starts], float).T, iters)
    order = np.argsort(V)
    best = None
    for i in order[:n_polish]:
        R, x, _ = polish_sphere(L, X[:, i], scale)
        if best is None or R < best[0]:
            best = (R, x, names[i])
    return best


def lbfgs_batch(fg, X0, iters=400, mem=8, step0=1e-2, c1=1e-4):
    """Vectorised L-BFGS over the columns of X0 (D5). One batched evaluation per iteration: each active column tries
    X + eta P (P its two-loop direction); the trial is taken iff the Armijo condition holds for that column, and then
    eta grows by 2 (capped at 1); otherwise eta shrinks by 4 and the point is kept. Columns stop when their relative
    decrease is below 1e-15, their gradient is below 1e-10 or eta < 1e-14. Curvature pairs are kept in a shared ring of
    `mem` slots (an empty slot contributes nothing). fg(X) returns the scaled objective (n,) and its gradient (d, n)."""
    X = np.array(X0, float)
    d, n = X.shape
    F, G = fg(X)
    S = np.zeros((mem, d, n))
    Yh = np.zeros((mem, d, n))
    RHO = np.zeros((mem, n))
    order = []
    gam0 = step0/np.maximum(np.linalg.norm(G, axis=0), 1e-300)
    gam = gam0.copy()
    eta = np.ones(n)
    active = np.ones(n, bool)
    conv = np.zeros(n, bool)
    it = 0
    for it in range(iters):
        idx = np.where(active)[0]
        if idx.size == 0:
            break
        q = G[:, idx].copy()
        alph = []
        for j in reversed(order):
            a = RHO[j, idx]*np.sum(S[j][:, idx]*q, axis=0)
            q -= a*Yh[j][:, idx]
            alph.append(a)
        r = gam[idx]*q
        for j, a in zip(order, reversed(alph)):
            b = RHO[j, idx]*np.sum(Yh[j][:, idx]*r, axis=0)
            r += S[j][:, idx]*(a - b)
        P = -r
        slope = np.sum(P*G[:, idx], axis=0)
        bad = slope >= 0
        if bad.any():
            P[:, bad] = -gam0[idx][bad]*G[:, idx][:, bad]
            slope[bad] = np.sum(P[:, bad]*G[:, idx][:, bad], axis=0)
            RHO[:, idx[bad]] = 0.0
        Xt = X[:, idx] + eta[idx]*P
        Ft, Gt = fg(Xt)
        acc = Ft <= F[idx] + c1*eta[idx]*slope
        slot = it % mem
        if slot in order:
            order.remove(slot)
        order.append(slot)
        s_ = Xt - X[:, idx]
        y_ = Gt - G[:, idx]
        sy = np.sum(s_*y_, axis=0)
        ok = acc & (sy > 1e-12*np.linalg.norm(s_, axis=0)*np.linalg.norm(y_, axis=0))
        S[slot][:, idx] = np.where(ok, s_, 0.0)
        Yh[slot][:, idx] = np.where(ok, y_, 0.0)
        RHO[slot, idx] = np.where(ok, 1.0/np.where(ok, sy, 1.0), 0.0)
        gam[idx] = np.where(ok, sy/np.maximum(np.sum(y_*y_, axis=0), 1e-300), gam[idx])
        dF = F[idx] - Ft
        ia = idx[acc]
        X[:, ia] = Xt[:, acc]
        F[ia] = Ft[acc]
        G[:, ia] = Gt[:, acc]
        eta[idx] = np.where(acc, np.minimum(1.0, 2*eta[idx]), eta[idx]/4)
        done = (acc & (dF <= 1e-15*np.maximum(1.0, np.abs(F[idx])))) | (np.max(np.abs(G[:, idx]), axis=0) < 1e-10) \
            | (eta[idx] < 1e-14)
        conv[idx[done]] = True
        active[idx[done]] = False
    return X, F, G, dict(iterations=it + 1, n_active=int(active.sum()), converged=conv)


def polish(pot, x0, scale, ref0=0.0):
    from scipy.optimize import minimize

    def fun(x):
        V, g = pot(x)
        return (V - ref0)/scale, g/scale
    r = minimize(fun, x0, jac=True, method='L-BFGS-B', options=OPT)
    return float(r.fun*scale + ref0), r.x, int(r.nit)


def arena80(pot, starts, V_ref, on_orbit, scale, Y0, iters=400):
    """GLOBAL on the 80-space (A5, B3, B5): batched L-BFGS of every start (D5), then L-BFGS-B polish of every endpoint the
    batch left unconverged, of every off-orbit endpoint below V_ref + 0.1 scale and of the 3 lowest off-orbit endpoints.
    bad = a minimiser below V_ref - GLOB_TOL scale that is off the reference orbit, or any wall point below V_ref."""
    names = [s[0] for s in starts]
    X0 = np.array([s[1] for s in starts], float).T
    s_ref = float(np.median(np.linalg.norm(X0, axis=0)))

    def fg(X):
        V, G = pot.batch(X)
        return (V - pot.V0)/scale, G/scale
    Xb, Fb, Gb, info = lbfgs_batch(fg, X0, iters=iters, step0=1e-2*s_ref)
    Vb = Fb*scale + pot.V0
    clsb = [classify80(Xb[:, i], Y0) for i in range(len(names))]
    orbb = [bool(on_orbit(Xb[:, i], clsb[i])) for i in range(len(names))]
    off = [i for i in range(len(names)) if not orbb[i]]
    lowest = set(sorted(off, key=lambda i: Vb[i])[:3])
    rows = []
    for i, name in enumerate(names):
        x, V, cls, orb = Xb[:, i], float(Vb[i]), clsb[i], orbb[i]
        conv = bool(info['converged'][i])
        need = (not conv) or ((not orb) and V < V_ref + 0.1*scale) or (i in lowest)
        nit = 0
        if need:
            V, x, nit = polish(pot, x, scale, pot.V0)
            cls = classify80(x, Y0)
            orb = bool(on_orbit(x, cls))
        rows.append(dict(start=name, V=V, dV_rel=(V - V_ref)/scale, polished=bool(need), nit_polish=nit,
                         batch_converged=conv, orbit=orb, x=x, cls=cls))
    bad = [r for r in rows if r['V'] < V_ref - GLOB_TOL*scale and ((not r['orbit']) or r['cls']['wall'])]
    orbit_below = [r for r in rows if r['orbit'] and (not r['cls']['wall']) and r['V'] < V_ref - GLOB_TOL*scale]
    non = [r for r in rows if not r['orbit']]
    bn = min(non, key=lambda r: r['V']) if non else None
    wb = min(bad, key=lambda r: r['V']) if bad else None

    def brief(r):
        return None if r is None else {k: r[k] for k in ('start', 'V', 'dV_rel', 'polished', 'cls')}
    return dict(n=len(rows), n_orbit=int(sum(r['orbit'] for r in rows)), n_bad=len(bad), GLOBAL=not bad,
                n_orbit_below=len(orbit_below), best_off_orbit=brief(bn), worst_bad=brief(wb),
                batch=dict(iterations=info['iterations'], n_active=info['n_active'],
                           n_converged=int(info['converged'].sum())),
                rows=[dict(start=r['start'], dV_rel=r['dV_rel'], orbit=r['orbit'], polished=r['polished'],
                           phi_share=r['cls']['phi_share'], wall=r['cls']['wall']) for r in rows],
                _best_off_x=(None if bn is None else bn['x']), _worst_bad_x=(None if wb is None else wb['x']))


def strip(d):
    return {k: v for k, v in d.items() if not k.startswith('_')}


# ---------------------------------------------------------------- crossings (A1, B0)
def crossing_full(eng, prev, h, nxt, scale, warm=()):
    """A1: the first full-space crossing inside (prev node, prev node + h), by an Illinois secant on partial RK4 steps
    from the previous node (the parent's G5 scheme). F(t) = min R80, by L-BFGS-B polish from the two bracketing nodes'
    minimisers, the last iterate's and any extra warm directions. prev = (lam, Y, g, m, t, F, x, R_D5); nxt = (F, x).
    Returns (lam, Y, g, m, t, F, x, iterations)."""
    lam0, Yp, gp, mp, tp, Fp, xp, _ = prev
    Fn, xn = nxt
    ta, fa, tb, fb = 0.0, Fp, h, Fn
    cur = None
    for it in range(60):
        tc = tb - fb*(tb - ta)/(fb - fa)
        lam_c, Y_c, g_c, m_c, _ = rk4m_step(eng, lam0, Yp, gp, mp, tc)
        L = Lsparse(lam_c)
        cand = [xp, xn] + ([cur[6]] if cur is not None else []) + list(warm)
        best = None
        for x0 in cand:
            R, x, _ = polish_sphere(L, x0, scale)
            if best is None or R < best[0]:
                best = (R, x)
        cur = (lam_c, Y_c, g_c, m_c, tp + tc, best[0], best[1], it + 1)
        del lam_c, L
        fc = best[0]
        if abs(fc) < SEC_TOL or abs(tb - ta) < 1e-13:
            break
        if fc*fb < 0:
            ta, fa = tb, fb
        else:
            fa = fa/2
        tb, fb = tc, fc
    return cur


def crossing_D5(eng, prev, h, Rn):
    """B0: D5's crossing (the parent's G5: R(XD5) = R(QD5) = 0) inside (prev node, prev node + h), same secant."""
    lam0, Yp, gp, mp, tp, _, _, Rp = prev
    ta, fa, tb, fb = 0.0, Rp, h, Rn
    cur = None
    for it in range(60):
        tc = tb - fb*(tb - ta)/(fb - fa)
        lam_c, Y_c, g_c, m_c, _ = rk4m_step(eng, lam0, Yp, gp, mp, tc)
        fc = R80(XD5, Lmat(lam_c))
        cur = (lam_c, Y_c, g_c, m_c, tp + tc, fc, it + 1)
        del lam_c
        if abs(fc) < SEC_TOL or abs(tb - ta) < 1e-13:
            break
        if fc*fb < 0:
            ta, fa = tb, fb
        else:
            fa = fa/2
        tb, fb = tc, fc
    return cur


# ---------------------------------------------------------------- case (a): classical scale invariance for H and phi
def vacuum_label(cls):
    """A6: PHI0 (phi share < 1e-6, H part on D5's orbit), OTHER (phi share < 1e-6, H part elsewhere), PURE-PHI (H share
    < 1e-6), MIXED (both shares >= 1e-6)."""
    if cls['H_share'] < SHARE_TOL:
        return 'PURE-PHI'
    if cls['phi_share'] < SHARE_TOL:
        return 'PHI0' if cls['H']['D5_orbit'] else 'OTHER'
    return 'MIXED'


def scales_of(x, pot):
    """Reported scales at a point: the largest fermion mass (run Yukawas), |q|, |phi| and the vector masses (mu0 units;
    the largest also in GeV)."""
    wv = pot.w[:, None]*np.einsum('xab,b->xa', THETA, x)
    mv = np.sqrt(np.clip(np.linalg.eigvalsh(wv @ wv.T), 0, None))
    mf = np.linalg.svd(np.tensordot(x, pot.Y, axes=(0, 0)), compute_uv=False)
    return dict(norm=float(np.linalg.norm(x)), q_norm=float(np.linalg.norm(x[:72])),
                phi_norm=float(np.linalg.norm(x[72:])), phi_GeV=float(np.linalg.norm(x[72:])*LAM_GEV),
                fermion_max=float(mf[0]), fermion_max_GeV=float(mf[0]*LAM_GEV),
                vector_masses=np.sort(mv)[::-1].tolist(), vector_max_GeV=float(mv.max()*LAM_GEV))


def analyse_a(cur, Y0, ker, ss, scale, log=None, save=None):
    """A2-A6 at the full-space crossing cur = (lam, Y, g, m, t, F, x, iterations)."""
    lam, Y, g, m, t, F, x1, nit = cur
    mu = float(np.exp(t))
    out = dict(t1=t, mu1=mu, F_t1=F, secant_iterations=nit, g=np.asarray(g).tolist(), yM=GC.yM_of(Y),
               plane=plane80(lam), flat=classify80(x1, Y0))
    L = Lsparse(lam)
    first = sphere_min80(L, ss + [('tracked', x1)], scale, Y0)
    out['first'] = strip({k: v for k, v in first.items() if k != 'x'})
    out['first']['tracked_is_best_orbit'] = same_orbit80(first['x'], x1)
    if save is not None:
        np.savez(save, lam=lam, Y=Y, g=g, m=m, t=np.array(t), x1=x1)
    if first['Rmin'] < -FLAT_TOL:
        out['reason'] = 'CROSSING-MISSED'
        out['_missed_x'] = first['x']
        return out
    pot = Pot80(L, Y, g, t, Y0)
    rad = radial80(pot, x1, mu)
    out['radial'] = rad
    out['analytic'] = gw_analytic80(pot, x1, mu)
    if not rad['GW']:
        out['reason'] = 'NO-GW'
        return out
    x_gw = rad['s']*x1/np.linalg.norm(x1)
    scl = abs(rad['V'])
    V_vac, x_vac, nitp = polish(pot, x_gw, scl)
    cls = classify80(x_vac, Y0)
    out['vacuum'] = dict(V=V_vac, dV_from_gw_point=(V_vac - rad['V'])/scl, nit=nitp, cls=cls,
                         scales=scales_of(x_vac, pot), label=vacuum_label(cls),
                         moved=float(np.linalg.norm(x_vac - x_gw)/np.linalg.norm(x_gw)))
    if log is not None:
        log(f"(a) GW point s {rad['s']:.6e} V {rad['V']:+.6e}; vacuum V {V_vac:+.6e} label {out['vacuum']['label']} "
            f"phi share {cls['phi_share']:.4f}")
    if cls['wall']:
        out['reason'] = 'NO-GW'
        out['no_gw_detail'] = 'the local minimum from the GW point lies at the wall'
        return out
    if out['vacuum']['label'] == 'PHI0':
        def on_orbit(x_, c_):
            return c_['D5_orbit80']
    else:
        def on_orbit(x_, c_):
            return same_orbit80(x_, x_vac)
    ar = arena80(pot, arena_starts(x_vac, ker), V_vac, on_orbit, abs(V_vac), Y0)
    if ar['_worst_bad_x'] is not None:
        out['competitor'] = dict(cls=ar['worst_bad']['cls'], label=vacuum_label(ar['worst_bad']['cls']),
                                 scales=scales_of(ar['_worst_bad_x'], pot))
    out['arena'] = strip(ar)
    out['reason'] = 'VACUUM' if ar['GLOBAL'] else 'NOT-GLOBAL'
    out['x_vac'] = x_vac.tolist()
    return out


# ---------------------------------------------------------------- case (b): a declared bidoublet mass
def d5_point(lam, Y, g, t, Y0, u, mphi2, ker, do_global, log=None, phi_only=False):
    """B3/B5: with M2 = mphi2 * M2_of(u) at mu = e^t, the D5 radial minimum (radial80 along ND5), its phi and H
    Hessians, and GLOBAL if both are PSD (Goldstone zeros allowed, D7). phi_only: the phi Hessian alone (B4's scans)."""
    mu = float(np.exp(t))
    mm = mphi2*np.asarray(u, float)
    pot = Pot80(lam, Y, g, t, Y0, M2=M2_of(mm))
    r = radial80(pot, ND5, mu)
    res = dict(mphi2=mphi2, masses_at_mu=mm.tolist(), V0=pot.V0, radial=r)
    if not r['GW']:
        res['label'] = 'NO-GW-b'
        return res
    x = r['s']*ND5
    ep = np.linalg.eigvalsh(hess80(pot, x, PHI_IDX))
    npn, tp = n_negative(ep)
    res.update(phi_eig=ep.tolist(), phi_min=float(ep[0]), phi_neg=npn, depth=r['V'] - pot.V0,
               induced_term=float(mm[0]*r['rho_eq']**2))
    if phi_only:
        res['label'] = 'PHI-ONLY'
        return res
    eh = np.linalg.eigvalsh(hess80(pot, x, H_IDX))
    nhn, th = n_negative(eh)
    res.update(H_eig_low=eh[:12].tolist(), H_neg=nhn, H_tol=th, scales=scales_of(x, pot))
    if npn > 0:
        res['label'] = 'PHI-UNSTABLE'
        return res
    if nhn > 0:
        res['label'] = 'H-UNSTABLE'
        return res
    if not do_global:
        res['label'] = 'LOCAL'
        return res
    ar = arena80(pot, arena_starts(x, ker), r['V'], lambda x_, c_: c_['D5_orbit80'], abs(r['V'] - pot.V0), Y0)
    if ar['_worst_bad_x'] is not None:
        res['competitor'] = dict(cls=ar['worst_bad']['cls'], label=vacuum_label(ar['worst_bad']['cls']),
                                 scales=scales_of(ar['_worst_bad_x'], pot))
    res['arena'] = strip(ar)
    res['label'] = 'D7b' if ar['GLOBAL'] else 'NOT-GLOBAL'
    if log is not None:
        log(f"(b) m_phi^2 {mphi2:.5e}: D5 rho {r['rho_eq']:.6e} depth {res['depth']:+.5e} phi_min {ep[0]:+.3e} "
            f"H_neg {nhn}: {res['label']} ({ar['n_orbit']}/{ar['n']} on D5, bad {ar['n_bad']})")
    return res


def _root(f, a, b, rel):
    from scipy.optimize import brentq
    return brentq(f, a, b, xtol=rel*b, rtol=1e-14, maxiter=200)


def analyse_b(st, Y0, ker, ss, log=None, save=None):
    """B0-B6 at D5's crossing st = (lam, Y, g, u, t, R, iterations); u = the run block masses per unit mphi^2(mu0)."""
    lam, Y, g, u, t, Rc, nit = st
    mu = float(np.exp(t))
    out = dict(t_D5=t, mu_star=mu, R_at_t=Rc, secant_iterations=nit, u=np.asarray(u).tolist(), g=np.asarray(g).tolist(),
               yM=GC.yM_of(Y), plane=plane80(lam))
    if save is not None:
        np.savez(save, lam=lam, Y=Y, g=g, m=u, t=np.array(t))
    L = Lsparse(lam)
    sc0 = max(abs(out['plane']['Q'])/4, 1e-3)
    full = sphere_min80(L, ss, sc0, Y0)
    out['full_sphere_at_tD5'] = strip({k: v for k, v in full.items() if k != 'x'})
    hs = sphere_min80(L, ss[:54], sc0, Y0)
    out['H_sphere_at_tD5'] = dict(Rmin=hs['Rmin'], start=hs['start'], cls=hs['cls'], second_orbit=hs['second_orbit'])
    lam = L                                   # the analysis below uses the prepared (sparse) matrix
    pot0 = Pot80(lam, Y, g, t, Y0)
    ref = radial80(pot0, ND5, mu)
    out['ref'] = ref
    if not ref['GW']:
        out['reason'] = 'NO-REF'
        out['D7b'] = False
        return out
    rho = ref['rho_eq']
    xs = ref['s']*ND5
    uphi = float(u[2])
    k = out['plane']['k']
    out['m_th_tree'] = float(max(0.0, -k*rho*rho/uphi))

    # B1: the threshold at D5's GW point (the induced H masses off)
    def f_th(mp):
        pot = Pot80(lam, Y, g, t, Y0, M2=mp*uphi*PPHI)
        return float(np.linalg.eigvalsh(hess80(pot, xs, PHI_IDX))[0])
    f0 = f_th(0.0)
    hi = max(2*out['m_th_tree'], 1e-6)
    fh = f_th(hi)
    n_ = 0
    while fh < 0 and n_ < 40:
        hi *= 2
        fh = f_th(hi)
        n_ += 1
    out['phi_min_at_ref_massless'] = f0
    if f0 >= 0:
        m_th = 0.0
    elif fh < 0:
        out['reason'] = 'NO-TH'
        out['D7b'] = False
        return out
    else:
        m_th = _root(f_th, 0.0, hi, 1e-7)
    out['m_th'] = m_th
    # B2: the induced H masses at m_th, against the GW depth
    mm = m_th*np.asarray(u, float)
    out['induced_at_th'] = dict(m10_sq=float(mm[0]), m6_sq=float(mm[1]), mphi_sq=float(mm[2]),
                                term_on_D5_at_rho_star=float(mm[0]*rho*rho), gw_depth=ref['V'],
                                ratio_to_depth=float(mm[0]*rho*rho/abs(ref['V'])),
                                referee_LL_estimate=float(t*(2/EC.B)*m_th/PI16))
    if log is not None:
        log(f"(b) ref rho* {rho:.8f} V* {ref['V']:+.6e}; m_th {m_th:.6e} (tree {out['m_th_tree']:.6e}); induced "
            f"m10^2(mu*) {mm[0]:+.4e} (LL estimate {out['induced_at_th']['referee_LL_estimate']:+.4e}), m6^2 "
            f"{mm[1]:+.4e}; term/depth {out['induced_at_th']['ratio_to_depth']:+.3f}")
    # B3: at m_th with the induced masses
    out['at_th'] = d5_point(lam, Y, g, t, Y0, u, m_th, ker, True, log)

    # B4: the self-consistent threshold and the window
    def f_sc(mp):
        p_ = d5_point(lam, Y, g, t, Y0, u, mp, ker, False, phi_only=True)
        return (p_['phi_min'] if p_['radial']['GW'] else None), p_
    scan = []
    m_lo = None
    m_hi = None
    mp = max(m_th, 1e-6)/16
    for _ in range(40):
        f, p_ = f_sc(mp)
        scan.append(dict(mphi2=mp, phi_min=f, rho=p_['radial'].get('rho_eq'), GW=p_['radial']['GW']))
        if f is None:
            break
        if f >= 0:
            m_hi = mp
            break
        m_lo = mp
        if mp > M_CAP:
            break
        mp *= 2
    out['sc_scan'] = scan
    if m_hi is None:
        out['reason'] = 'NO-SC'
        out['D7b'] = out['at_th']['label'] == 'D7b'
        if out['D7b']:
            out['reason'] = 'D7b@th'
        return out
    if m_lo is None:
        m_sc = m_hi
        out['sc_note'] = 'phi stable already at the lowest scanned mass'
    else:
        m_sc = _root(lambda z: f_sc(z)[0], m_lo, m_hi, 1e-6)
    out['m_sc'] = m_sc
    psc = d5_point(lam, Y, g, t, Y0, u, m_sc, ker, False)
    out['at_sc_local'] = psc
    mm = m_sc*np.asarray(u, float)
    out['induced_at_sc'] = dict(m10_sq=float(mm[0]), m6_sq=float(mm[1]), mphi_sq=float(mm[2]),
                                term_on_D5=float(mm[0]*psc['radial']['rho_eq']**2), depth=psc.get('depth'))
    # the window's upper end: the D5 radial minimum leaves the EFT domain
    def radial_ok(mp):
        return radial80(Pot80(lam, Y, g, t, Y0, M2=M2_of(mp*np.asarray(u, float))), ND5, mu)['GW']
    mw_ok, mw_bad = m_sc, None
    mp = 2*m_sc
    for _ in range(40):
        if mp > M_CAP:
            break
        if not radial_ok(mp):
            mw_bad = mp
            break
        mw_ok = mp
        mp *= 2
    if mw_bad is not None:
        for _ in range(60):
            if mw_bad - mw_ok <= 1e-3*mw_bad:
                break
            mid = (mw_ok*mw_bad)**0.5
            if radial_ok(mid):
                mw_ok = mid
            else:
                mw_bad = mid
    out['m_wall'] = mw_ok if mw_bad is not None else None
    out['m_wall_bracket'] = [mw_ok, mw_bad]
    top = min(M_CAP, mw_ok) if mw_bad is not None else M_CAP
    out['window'] = [m_sc, top]
    if log is not None:
        log(f"(b) m_sc {m_sc:.6e} (= {m_sc/max(m_th, 1e-300):.3f} m_th); window [{m_sc:.4e}, {top:.4e}]")
    # B5: the ladder
    rungs = []
    d7 = out['at_th']['label'] == 'D7b'
    for c in LADDER:
        if d7:
            break
        mp = c*m_sc
        if mp > top:
            rungs.append(dict(c=c, mphi2=mp, label='BEYOND-WINDOW'))
            continue
        r_ = d5_point(lam, Y, g, t, Y0, u, mp, ker, True, log)
        r_['c'] = c
        rungs.append(r_)
        d7 = r_['label'] == 'D7b'
    out['rungs'] = rungs
    out['D7b'] = bool(d7)
    if out['at_th']['label'] == 'D7b':
        out['reason'] = 'D7b@th'
    else:
        hit = [r_ for r_ in rungs if r_['label'] == 'D7b']
        out['reason'] = (f"D7b@{hit[0]['c']}m_sc" if hit else
                         'NOT-RESCUED:' + '/'.join(r_['label'] for r_ in rungs))
    return out


# ---------------------------------------------------------------- the per-kappa task
def task_bd(kap, diag=False, save=False, log=plog):
    """One T2 flow per kappa (D2): nodes every H_STEP with the light 80-sphere check (A1), the full-space crossing and
    case (a) there, then D5's crossing and case (b) there."""
    t0 = time.time()
    E = setup()
    eng, Y0, ker = E['eng'], E['Y0'], E['ker']
    fl = Flow80(E, kap)
    del E
    ss = sphere_starts(ker)
    ls = light_starts(ss)
    out = dict(kappa=kap, nodes=[], protocol_sha256=SHA)

    def note(s):
        if log is not None:
            log(f'  k={kap}: {s} [{round(time.time() - t0)} s]')
    L = Lsparse(fl.lam)
    R0 = R80(XD5, L)
    scale = abs(R0) if R0 != 0 else 1.0
    first0 = sphere_min80(L, ss, scale, Y0)
    out['R0_D5'] = R0
    out['first_t0'] = strip({k: v for k, v in first0.items() if k != 'x'})
    a = b = None
    if first0['Rmin'] <= 0:
        a = dict(reason='UV')
    if R0 <= 0:
        b = dict(reason='UV', D7b=False)
    prev = None
    xprev = first0['x']
    retry = False
    while a is None or b is None:
        Rd = R80(XD5, L)
        lt = sphere_light(L, ls + [('prev', xprev)], scale)
        node = dict(t=fl.t, R_D5=Rd, F=lt[0], F_start=lt[2], F_cls=classify80(lt[1], Y0), plane=plane80(fl.lam),
                    m=fl.m.tolist(), g=fl.g.tolist(), offd=fl.offd)
        out['nodes'].append(node)
        note(f"node t={fl.t:+.2f} R_D5={Rd:+.6e} F={lt[0]:+.4e} (phi share {node['F_cls']['phi_share']:.3f}) "
             f"k={node['plane']['k']:+.5f} u={np.round(fl.m, 5).tolist()}")
        if prev is not None:
            if a is None and lt[0] < -FLAT_TOL:
                h = fl.t - prev[4]
                cur = crossing_full(eng, prev, h, (lt[0], lt[1]), scale)
                note(f"full-space crossing t1 = {cur[4]:+.7f} ({cur[7]} secant steps), F = {cur[5]:+.2e}")
                sv = (SCR/f'bd_lam_t1_{kap:.6f}.npz') if save else None
                a = analyse_a(cur, Y0, ker, ss, scale, log=note, save=sv)
                if a['reason'] == 'CROSSING-MISSED' and not retry:
                    retry = True
                    xm = a.pop('_missed_x')
                    Rm, _, _ = polish_sphere(Lsparse(prev[0]), xm, scale)
                    note(f'crossing missed: a direction is below at t1; at the previous node it has R = {Rm:+.3e}')
                    if Rm >= -FLAT_TOL:
                        del cur
                        cur = crossing_full(eng, prev, h, (lt[0], lt[1]), scale, warm=(xm,))
                        a2 = analyse_a(cur, Y0, ker, ss, scale, log=note, save=sv)
                        a2['first_attempt'] = {k: v for k, v in a.items() if not k.startswith('_')}
                        a = a2
                if a['reason'] == 'CROSSING-MISSED':
                    a.pop('_missed_x', None)
                    a['reason'] = 'CROSSING-UNRESOLVED'
                del cur
                note(f"(a) reason {a['reason']}")
            if b is None and Rd <= 0:
                h = fl.t - prev[4]
                st = crossing_D5(eng, prev, h, Rd)
                note(f"D5 crossing t_D5 = {st[4]:+.7f} ({st[6]} secant steps), R = {st[5]:+.2e}")
                sv = (SCR/f'bd_lam_tD5_{kap:.6f}.npz') if save else None
                b = analyse_b(st, Y0, ker, ss, log=note, save=sv)
                del st
                note(f"(b) reason {b['reason']}")
        if a is not None and b is not None:
            break
        if fl.t < T_FLOOR:
            if a is None:
                a = dict(reason='NOCROSS')
            if b is None:
                b = dict(reason='NOCROSS', D7b=False)
            break
        prev = (fl.lam, fl.Y, fl.g, fl.m, fl.t, lt[0], lt[1], Rd)
        xprev = lt[1]
        fl.step(H_STEP)
        L = Lsparse(fl.lam)
    out['a'] = {k: v for k, v in a.items() if not k.startswith('_')}
    out['b'] = b
    out['PHI0'] = bool(a.get('reason') == 'VACUUM' and a.get('vacuum', {}).get('label') == 'PHI0')
    out['D7b'] = bool(b.get('D7b'))
    out['closure_residual_max'] = fl.offd
    out['sparse_gap'] = dict(n=len(GAP_LOG), dropped_max_rel=max(i_['dropped_max_rel'] for i_ in GAP_LOG),
                             kept_min_rel=min(i_['kept_min_rel'] for i_ in GAP_LOG),
                             dense_fallbacks=int(sum(i_['dense'] for i_ in GAP_LOG)))
    out['seconds'] = round(time.time() - t0, 1)
    note(f"done: (a) {out['a']['reason']} {out['a'].get('vacuum', {}).get('label')} | (b) {b.get('reason')}")
    return jsonable(out)
