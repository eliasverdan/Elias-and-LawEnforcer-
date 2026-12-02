"""Referee library for the independent read of Test GL-EB (8 Nov 2026). Referee's own code.

Reused from the record (model code only, read-only, no bytecode written):
  - the 191-element X-neutral quartic basis and its one-loop structure constants: gleb/vendor_glhe/basis_191.pkl and
    gleb/vendor_glhe/m191/gls_fit_sigma.npz (+ meta), loaded through GL-S's GLS class (gls/gls_rg.py) with its module
    paths pointed at the vendor copy in this process only;
  - W1's content (fields: generators, vector mass matrix C.mass2, field tensors) and Yukawa structures (gls_model), W1's
    Basis (val, grad, hess), W1's Yukawa beta (betacore.yukawa_beta_matrices through GLS.beta_gy);
  - GL-H's two-loop SM side (glh_lib.sm_run, lam_crit) for lambda(m_R) -> M_h and the lifetime.
Written here (used for every checked number): the quartic beta assembly, the up- and down-run integrator calls, the GW
crossing and CW coefficients, the light 4x4 block and light state, the Yukawa fit, the plane couplings, the tree
exchange, the heavy one-loop pieces (dl_1loop, the cubic dK1), the radial stiffness with any spectrum, (iv)."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, pathlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent                 # working/referee_gleb
GLMF = HERE.parents[1]                                         # N/gl_mechanisms_2026-11-06
VEND = GLMF / 'gleb' / 'vendor_glhe'
for sub in ('gls', 'glh'):
    p = str(GLMF / sub)
    if p not in sys.path:
        sys.path.insert(0, p)
import gls_rg as gr            # noqa: E402  GL-S (model code)
import gls_model as gm         # noqa: E402
import glh_lib as L            # noqa: E402  GL-H (SM side only)

PI = math.pi; K16 = 16 * PI * PI; K64 = 1.0 / (64 * PI * PI)
MR = 4.518000e13
V_EW = 174.104
YT = 0.458480; YB = 1.099884 / V_EW; YTAU = 1.700188 / V_EW
KQ = 1 / math.sqrt(12.0); KL = -3 / math.sqrt(12.0)
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}
NN = 83; KT = 191
SM_WINDOW = (122.2, 128.2)


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


# ------------------------------------------------------------------------------------------------ model (record code)
def build_model():
    """GL-S's GLS object on the 191 basis (vendor copy). Module paths patched in this process only."""
    oldH, oldB = gr.HERE, gm.BASIS_FILE
    try:
        gr.HERE = VEND / 'm191'; gm.BASIS_FILE = VEND / 'basis_191.pkl'
        S = gr.GLS('sigma')
    finally:
        gr.HERE, gm.BASIS_FILE = oldH, oldB
    assert S.K == KT
    return S


# ------------------------------------------------------------------------------------------------ own index bookkeeping
class Idx:
    """real-coordinate bookkeeping, written from the content layout (C.off, C.nc): for each complex field the real
    parts come first, then the imaginary parts. Phi: 4 complex (2x2), Sigma: 60 complex (15 adjoint x 4)."""

    def __init__(self, C):
        oP, oS = C.off['P'], C.off['S']
        assert C.nc['P'] == 4 and C.nc['S'] == 60
        self.xP = list(range(oP, oP + 4)); self.yP = list(range(oP + 4, oP + 8))
        self.xS = list(range(oS, oS + 60)); self.yS = list(range(oS + 60, oS + 120))
        # neutral up = (Phi[0,0], Sigma15[0,0]) ; neutral down = (Phi[1,1], Sigma15[1,1]); 2x2 entry k = 2 al + a
        # Sigma complex index 4 A + k, A = 14 the B-L generator
        self.cu = [(self.xP[0], self.yP[0]), (self.xS[56], self.yS[56])]
        self.cd = [(self.xP[3], self.yP[3]), (self.xS[59], self.yS[59])]
        self.DOUB = self.xP + self.yP + self.xS[56:60] + self.yS[56:60]          # 16 real colour-singlet bidoublet fields
        sing = set(self.DOUB)
        self.COLB = [i for i in self.xS + self.yS if i not in sing]               # coloured Sigma components (112 real)
        self.n = C.n


def light_block(Vpp, ix):
    """M_u, M_d (Hermitian neutral up/down blocks) and E (holomorphic up-down block) of the real Hessian Vpp, in
    complex coordinates z = (x + i y)/sqrt2:  (1/2) X^T Vpp X = z^dag Mh z + Re(z^T Mhol z)."""
    def herm(p, q):
        (xp, yp), (xq, yq) = p, q
        return 0.5 * (Vpp[xp, xq] + Vpp[yp, yq] + 1j * (Vpp[yp, xq] - Vpp[xp, yq]))

    def hol(p, q):
        (xp, yp), (xq, yq) = p, q
        return 0.5 * (Vpp[xp, xq] - Vpp[yp, yq] - 1j * (Vpp[xp, yq] + Vpp[yp, xq]))
    Mu = np.array([[herm(a, b) for b in ix.cu] for a in ix.cu])
    Md = np.array([[herm(a, b) for b in ix.cd] for a in ix.cd])
    E = np.array([[hol(a, b) for b in ix.cd] for a in ix.cu])
    Hud = np.array([[herm(a, b) for b in ix.cd] for a in ix.cu])
    return Mu, Md, E, float(np.abs(Hud).max())


def branch_XY(sig):
    XD = (YB - sig * YTAU) / (KQ - KL)
    YD = YB - KQ * XD
    return XD, YD


def light_fit(Mu, Md, E, sig, yt=YT):
    """h = lowest eigenvector of M4 = [[Mu, E], [E^T, Md]] (real parts); (y, s) from the b and tau equations on h's
    down part; R_G = y_t residual on its up part."""
    XD, YD = branch_XY(sig)
    M4 = np.block([[np.real(Mu), np.real(E)], [np.real(E).T, np.real(Md)]])
    w, U = np.linalg.eigh(M4); h = U[:, 0].copy()
    cb, sb = np.linalg.norm(h[:2]), np.linalg.norm(h[2:])
    d = h[2:] / sb
    if d[0] * YD < 0:
        h[2:] *= -1; d = -d
    u = h[:2] / cb
    y = YD / (sb * d[0]); s = XD / (sb * d[1])
    yuk = y * u[0] + KQ * s * u[1]
    if yuk < 0:
        h[:2] *= -1; u = -u; yuk = -yuk
    return dict(y=float(y), s=float(s), RG=float(cb * yuk - yt), lam_h=float(w[0]), eig=w, h=h, u=u, d=d,
                tb=float(sb / cb), Enorm=float(np.linalg.norm(np.real(E))), M4=M4)


def real_dir(h, ix):
    """unit real 248-vector of the light direction (real h: x-components only; the down part enters conjugated,
    which for real h is the same)."""
    r = np.zeros(ix.n)
    r[ix.cu[0][0]], r[ix.cu[1][0]] = h[0], h[1]
    r[ix.cd[0][0]], r[ix.cd[1][0]] = h[2], h[3]
    return r / np.linalg.norm(r)


# ------------------------------------------------------------------------------------------------ own running
class Beta:
    """16 pi^2 dc/dt = 1/2 Gm(c, c) + 3/2 sum g^2 g^2 T - sum_fam prod(y) F + (deg . gamma) c, gamma = Y2 - 3 C2
    (GL-S's formula), assembled here from the structure constants."""

    def __init__(self, S):
        K = S.K; self.K = K
        self.G2 = np.ascontiguousarray(S.Gm.reshape(K * K, K))
        fi = {'4': 0, 'L': 1, 'R': 2}
        self.T = [(fi[a], fi[b], np.asarray(v, float)) for (a, b), v in S.Tm.items()]
        self.names = list(S.names)
        self.F = [(np.array([self.names.index(x) for x in key]), np.asarray(v, float)) for key, v in S.Fm.items()]
        self.Y2m = np.array([[S.Y2[(gg, x)] for x in self.names] for gg in S.groups])
        self.C2m = np.array([[S.C2[(gg, f)] for f in ('4', 'L', 'R')] for gg in S.groups])
        self.deg = np.asarray(S.deg, float)

    def __call__(self, c, v):
        K = self.K
        g = v[:3]; Y = v[3:].reshape(3, len(self.names))
        bt = 0.5 * ((self.G2 @ c).reshape(K, K) @ c)
        for i1, i2, Tv in self.T:
            bt += 1.5 * g[i1] ** 2 * g[i2] ** 2 * Tv
        for idx, Fv in self.F:
            bt -= np.sum(np.prod(Y[:, idx], axis=1)) * Fv
        gam = self.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (self.C2m @ (g ** 2))
        bt += (self.deg @ gam) * c
        return bt / K16


def up_run(S, st, y, s, Ltop, rtol=1e-11, atol=1e-13):
    """one-loop gauge + Yukawa running from the matching scale (W1's Yukawa beta through GLS.beta_gy), own DOP853 call.
    st: dict(fm, pat, mend, g0). Packing [g4, gL, gR, fam_i(f, y, s)]."""
    names = S.names
    fams0 = [{'f': st['fm'] * PATS[st['pat']][i], 'y': (y if i == 2 else 0.0), 's': (s if i == 2 else 0.0)}
             for i in range(3)]
    g0 = st.get('g0', G0)
    v0 = np.array([g0['4'], g0['L'], g0['R']] + [fams0[i][x] for i in range(3) for x in names])

    def unpack(v):
        g = {'4': v[0], 'L': v[1], 'R': v[2]}
        fam = [{x: v[3 + 3 * i + j] for j, x in enumerate(names)} for i in range(3)]
        return g, fam

    def rhs(t, v):
        g, fam = unpack(v)
        dg, dfam, _ = S.beta_gy(g, fam)
        return np.array([dg['4'], dg['L'], dg['R']] + [dfam[i][x] for i in range(3) for x in names])

    def blow(t, v):
        return math.sqrt(4 * PI) - np.abs(v).max()
    blow.terminal = True
    sol = solve_ivp(rhs, (math.log(st['mend']), math.log(Ltop)), v0, method='DOP853', rtol=rtol, atol=atol,
                    dense_output=True, events=blow)
    sol.unpack = unpack
    sol.blew = bool(len(sol.t_events[0]))
    return sol


def down_run(beta, su, c0, Lb, mend, rtol=1e-11, atol=1e-14, method='DOP853'):
    f = lambda t, c: beta(c, su.sol(t))
    return solve_ivp(f, (math.log(Lb), math.log(mend)), np.asarray(c0, float), method=method, rtol=rtol, atol=atol,
                     dense_output=True)


# ------------------------------------------------------------------------------------------------ own GW / CW pieces
def fermion_m2(S, fam, phi):
    out = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names)
        out += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    return np.array(out)


def gdict(g):
    return {0: g['4'], 1: g['L'], 2: g['R']}


def cw_AB_own(S, c, g, fam):
    """W1/GL-S convention: V_CW(phi n) = phi^4 [A + B ln(phi^2/mu^2)], all masses per unit field at n_D5, untuned,
    every scalar (zeros dropped), vectors x3 (5/6), fermions x(-2) (3/2)."""
    n = S.nD5
    ms = np.linalg.eigvalsh(np.tensordot(c, S.H_D5, axes=1))
    mv = np.linalg.eigvalsh(S.C.mass2(n, gdict(g)))
    mf = fermion_m2(S, fam, n)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(mv, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    return K64 * (aS + aV + aF), K64 * (bS + bV + bF), dict(BS=K64 * bS, BV=K64 * bV, BF=K64 * bF)


def gw_point(S, sd, su, vD5):
    """the first crossing of V_4(n_D5) through zero on the way down; A, B there; v = mu* exp(-A/(2B) - 1/4)."""
    ts = np.linspace(sd.t[0], sd.t[-1], 400)
    vals = np.array([sd.sol(t) @ vD5 for t in ts])
    k = np.where(vals <= 0)[0]
    if not len(k):
        return None
    k = int(k[0])
    ts_ = brentq(lambda t: sd.sol(t) @ vD5, ts[k], ts[k - 1], xtol=1e-13)
    cs = sd.sol(ts_); g, fam = su.unpack(su.sol(ts_))
    A, B, parts = cw_AB_own(S, cs, g, fam)
    out = dict(t=ts_, mu=math.exp(ts_), A=A, B=B, parts=parts, c=cs, g=g, fam=fam)
    if B > 0:
        v = math.exp(ts_) * math.exp(-A / (2 * B) - 0.25)
        mv = np.linalg.eigvalsh(S.C.mass2(v * S.nD5, gdict(g)))
        M2 = S.C.mass2(v * S.nD5, gdict(g))
        out.update(v=v, MWR=math.sqrt(M2[18, 18]), mv_max=math.sqrt(mv.max()))
    return out


def plane_coefs(S, c, r):
    """V_4(a n + b r) = sum of monomials a^i b^(4-i); exact solve on 5 points (odd terms included as a check)."""
    n = S.nD5; B = S.M.B
    pts = [(1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (2, 1), (1, -2), (2, -1)]
    M = np.array([[a ** 4, a ** 3 * b, a * a * b * b, a * b ** 3, b ** 4] for a, b in pts], float)
    yv = np.array([c @ np.asarray(B.val(a * n + b * r)) for a, b in pts])
    co, *_ = np.linalg.lstsq(M, yv, rcond=None)
    return dict(lD=co[0], a3b=co[1], K=co[2], ab3=co[3], Lam=co[4], res=float(np.linalg.norm(M @ co - yv)))


class PlaneH:
    """V_4''(a n + b r) = a^2 H(n) + b^2 H(r) + 2 a b H(n, r) (V_4'' is a quadratic form in phi)."""

    def __init__(self, S, c, r):
        B = S.M.B
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.Hr = np.tensordot(c, np.array(B.hess(r)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(S.nD5 + r)), axes=1)
        self.Hnr = 0.5 * (Hs - self.Hn - self.Hr)

    def __call__(self, a, b):
        return a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr


def goldstones(S):
    U, sv, _ = np.linalg.svd((S.C.t @ S.nD5).T, full_matrices=False)
    return U[:, sv > 1e-9 * sv.max()]


def heavy_projector_overlap(Hvac, light_vecs, n_light_extra_tol=1e-9):
    """heavy subspace by eigen-decomposition of the tuned vacuum Hessian Hvac (per v^2) on the complement of the given
    light vectors (Goldstones, n, r): drop also exact zero modes |w| < tol. Returns an orthonormal basis (columns)."""
    N = Hvac.shape[0]
    U, sv, _ = np.linalg.svd(light_vecs, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
    P = np.eye(N) - U @ U.T
    w, V = np.linalg.eigh(P @ Hvac @ P)
    keep = np.abs(w) > n_light_extra_tol
    return V[:, keep], w[keep], int((~keep).sum())


def part_cw(m2, cst, mult, mu):
    m2 = m2[np.abs(m2) > 1e-30]
    return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))


# ------------------------------------------------------------------------------------------------ SM side (GL-H's code)
def Mh_of(lam, mu1=MR):
    lam_at = lambda x: L.sm_run(x, mu1=mu1).y[4, -1]
    if lam_at(1e-4) > lam:
        return None, None
    l = brentq(lambda x: lam_at(x) - lam, 1e-4, 0.4, xtol=1e-12)
    return 125.15 + (l - 0.12604 + 0.00004 * (172.57 - 173.34)) / 0.00206, l


def stability(lMt, mu1=MR):
    s = L.sm_run(lMt, mu1=mu1, dense=True)
    ts = np.linspace(math.log(172.57), math.log(mu1), 600)
    lam = s.sol(ts)[4]
    margin = lam - np.array([L.lam_crit(math.exp(t)) for t in ts])
    return dict(lam_min=float(lam.min()), margin=float(margin.min()), stable=bool(lam.min() >= 0),
                long_lived=bool(margin.min() >= 0))


def jdump(obj, path):
    def conv(x):
        if isinstance(x, dict):
            return {str(k): conv(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [conv(v) for v in x]
        if isinstance(x, np.ndarray):
            return conv(x.tolist())
        if isinstance(x, (np.floating, np.integer)):
            return x.item()
        if isinstance(x, (complex, np.complexfloating)):
            return [float(x.real), float(x.imag)]
        return x
    json.dump(conv(obj), open(path, 'w'), indent=1)
