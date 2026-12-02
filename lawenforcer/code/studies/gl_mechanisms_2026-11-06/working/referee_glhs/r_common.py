"""Referee GL-HS: shared helpers written by the referee (independent of glhs_lib / glh_lib).

Uses only the record's MODEL definitions (GL-S's GLS: field content, 83-element basis B.val / B.hess, the
one-loop beta functions run_up / run_down / beta_c, the gauge and Yukawa mass matrices), imported read-only.
Everything GL-HS-specific (boundary c0, blocks, the light state with the rank-one E, the fit, Lam_h, K with E, the
GW point and B, the two-field part, the S1 test, the SM side) is re-implemented here.
"""
import os, sys, math, json, pathlib
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '2')
sys.dont_write_bytecode = True
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parents[1]                       # N/gl_mechanisms_2026-11-06
GLHS = GLMF / 'glhs'
sys.path.insert(0, str(GLMF / 'gls'))
import gls_rg as gr                          # GL-S engine (read-only)
import gls_model as gm                       # noqa: F401

PI = math.pi; K16 = 16 * PI * PI; K64 = 1.0 / (64 * PI * PI)
MR = 4.518000e13
G0 = {'4': 0.568090, 'L': 0.540755, 'R': 0.540755}
V_EW = 174.104
YT = 0.458480; YB = 1.099884 / V_EW; YTAU = 1.700188 / V_EW
KQ = 1 / math.sqrt(12.0); KL = -3 / math.sqrt(12.0)
PATS = {'S': (0, 0, 1.0), 'H': (0.01, 0.1, 1.0), 'D': (1.0, 1.0, 1.0)}


def emit(fh, rec):
    def cl(x):
        if isinstance(x, dict):
            return {k: cl(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [cl(v) for v in x]
        if isinstance(x, np.ndarray):
            return cl(x.tolist())
        if isinstance(x, (np.floating, np.integer)):
            return x.item()
        if isinstance(x, complex):
            return [x.real, x.imag]
        return x
    fh.write(json.dumps(cl(rec)) + '\n'); fh.flush()


class Ref:
    """the referee's pipeline on GL-S's model."""

    def __init__(self, fast=False):
        self.S = gr.GLS('sigma'); S = self.S; C = S.C; self.C = C
        self.n = C.n; self.nD5 = S.nD5
        off, nc = C.off, C.nc
        self.idxA = np.r_[off['R']:off['R'] + 2 * nc['R'], off['L']:off['L'] + 2 * nc['L']]
        self.idxP = np.r_[off['P']:off['P'] + 2 * nc['P'], off['S']:off['S'] + 2 * nc['S']]
        self.idxR = np.r_[off['R']:off['R'] + 2 * nc['R']]
        # the four neutral colour-singlet doublet components, complex coordinates z (64 = 4 Phi + 60 Sigma)
        # up: Phi k = 0 (alpha 0, a 0) and Sigma (generator 14 = T15, k = 0); down: Phi k = 3, Sigma (14, 3)
        self.cu_idx = (0, 4 + 4 * 14 + 0)
        self.cd_idx = (3, 4 + 4 * 14 + 3)
        assert self.cu_idx == (0, 60) and self.cd_idx == (3, 63)
        self.xi = list(S.xi); self.yi = list(S.yi)
        self._basis_expansions()
        self.fast = fast
        if fast:
            # the record's fast components (validated separately by the referee: r_item8.py)
            sys.path.insert(0, str(GLMF / 'glw')); sys.path.insert(0, str(GLHS))
            import glw_lib as W
            import glhs_lib as G
            self.FB = W.FastBeta(S)
            self.PY = G.PolyYukawa(S)

    # ------------------------------------------------------------------ boundary c0 (own least squares)
    def _basis_expansions(self, seed=20261107, npts=400):
        S = self.S; rng = np.random.default_rng(seed)
        pts = [rng.normal(size=self.n) for _ in range(npts)]
        V = np.array([S.M.B.val(p) for p in pts])
        def fit(fn):
            yv = np.array([fn(p) for p in pts]); c, *_ = np.linalg.lstsq(V, yv, rcond=None)
            return c, float(np.linalg.norm(V @ c - yv) / np.linalg.norm(yv))
        A = lambda p: float(p[self.idxA] @ p[self.idxA]); P = lambda p: float(p[self.idxP] @ p[self.idxP])
        self.eA2, r1 = fit(lambda p: A(p) ** 2 / 4)
        self.eP2, r2 = fit(lambda p: P(p) ** 2 / 4)
        self.eAP, r3 = fit(lambda p: A(p) * P(p) / 4)
        self.exp_res = max(r1, r2, r3)

    def c0(self, lN, rho, sb):
        lP = rho * lN
        return lN * self.eA2 + lP * self.eP2 + 2 * sb * math.sqrt(lN * lP) * self.eAP

    # ------------------------------------------------------------------ running
    def fam(self, fm, pat, y, s):
        return [{'f': fm * PATS[pat][i], 'y': (y if i == 2 else 0.0), 's': (s if i == 2 else 0.0)} for i in range(3)]

    def up(self, fm, pat, y, s, Lb, g0=None, mR=MR, rtol=1e-9, atol=1e-12):
        """one-loop gauge + Yukawa up-run. fast=False: GL-S's run_up (W1's original Yukawa beta, slow);
        fast=True: the record's PolyYukawa (same RK45 settings). Returns (sol, admissible)."""
        g0 = dict(g0 or G0); S = self.S
        if not self.fast:
            sol = S.run_up(g0, self.fam(fm, pat, y, s), Lb, mR=mR)
            return sol, bool(sol.admissible and S.maxres < 1e-8)
        v0 = np.array([g0['4'], g0['L'], g0['R']] + [x for d in self.fam(fm, pat, y, s) for x in (d['f'], d['y'], d['s'])])
        bv = np.array([S.b['4'], S.b['L'], S.b['R']]); PY = self.PY

        def rhs(t, v):
            g = v[:3]
            return np.concatenate([-bv * g ** 3 / K16, (PY.beta16(v[3:].reshape(3, 3), g * g) / K16).reshape(-1)])

        def blow(t, v):
            return math.sqrt(4 * PI) - np.abs(v).max()
        blow.terminal = True
        sol = solve_ivp(rhs, (math.log(mR), math.log(Lb)), v0, method='RK45', rtol=rtol, atol=atol, dense_output=True,
                        events=blow)
        nm = S.names

        def unpack(v):
            g = {'4': v[0], 'L': v[1], 'R': v[2]}
            return g, [{s_: v[3 + 3 * i + j] for j, s_ in enumerate(nm)} for i in range(3)]
        S.unpack = unpack
        return sol, bool(sol.status == 0 and len(sol.t_events[0]) == 0)

    def down(self, su, c0, Lb, mR=MR, rtol=1e-9, atol=1e-13, nsave=400):
        S = self.S
        if not self.fast:
            return S.run_down(su, c0, Lb, mR=mR, nsave=nsave)
        FB = self.FB
        ts = np.linspace(math.log(Lb), math.log(mR), nsave)
        return solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (math.log(Lb), math.log(mR)), c0, method='RK45',
                         rtol=rtol, atol=atol, t_eval=ts, dense_output=True)

    def couplings(self, su, t):
        v = su.sol(t)
        g = {'4': v[0], 'L': v[1], 'R': v[2]}
        fam = [{s_: v[3 + 3 * i + j] for j, s_ in enumerate(self.S.names)} for i in range(3)]
        return g, fam

    # ------------------------------------------------------------------ GW point (own CW sums)
    def cw_AB_own(self, c, g, fam):
        """A, B with V_1 = K64 sum_i (+-) m_i^4 (ln m_i^2 - c_i) at the unit D5 vector (MS-bar, Landau gauge;
        c = 3/2 scalars and Weyl fermions, 5/6 vectors; multiplicities +1 real scalar, +3 vector, -2 Weyl fermion)."""
        S = self.S; n = self.nD5
        Hs = np.tensordot(c, S.H_D5, axes=1); ms = np.linalg.eigvalsh(0.5 * (Hs + Hs.T))
        mv = np.linalg.eigvalsh(self.C.mass2(n, {0: g['4'], 1: g['L'], 2: g['R']}))
        mf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](n) for k in S.names)
            mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
        mf = np.array(mf)
        A = 0.0; B = 0.0
        for m2, cst, mult in ((ms, 1.5, 1.0), (mv, 5.0 / 6.0, 3.0), (mf, 1.5, -2.0)):
            m2 = m2[np.abs(m2) > 1e-14]
            B += mult * np.sum(m2 ** 2); A += mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
        return K64 * A, K64 * B

    def gw(self, sd, su, mR=MR):
        """W1's convention: the first zero of lambda_D5(mu) below Lambda_b (scanning the dense down-run on a fine
        grid), v = mu* exp(-A/2B - 1/4); else the extended convention at the matching scale."""
        S = self.S
        t_hi, t_lo = sd.t[0], sd.t[-1]
        ts = np.linspace(t_hi, t_lo, 4001)
        lam = np.array([sd.sol(t) @ S.vD5 for t in ts])
        neg = np.where(lam <= 0)[0]
        out = {}
        if len(neg):
            k = neg[0]
            ts_ = ts[0] if k == 0 else brentq(lambda t: sd.sol(t) @ S.vD5, ts[k], ts[k - 1], xtol=1e-13)
            conv = 'M1'
        else:
            ts_ = t_lo; conv = 'EXT'
        c = sd.sol(ts_); g, fam = self.couplings(su, ts_)
        A, B = self.cw_AB_own(c, g, fam)
        lamD5 = float(c @ S.vD5)
        out.update(conv=conv, t_e=ts_, mu_e=math.exp(ts_), c_e=c, g=g, fam=fam, A=A, B=B, lam_D5=lamD5)
        if B > 0:
            v = math.exp(ts_ - (lamD5 + A) / (2 * B) - 0.25)
            mv = np.sqrt(np.clip(np.linalg.eigvalsh(self.C.mass2(v * self.nD5, {0: g['4'], 1: g['L'], 2: g['R']})), 0, None))
            out.update(v=v, mv=mv)
        return out

    # ------------------------------------------------------------------ blocks of V_4'' at D5 (own extraction)
    def hess_D5(self, c):
        H = np.tensordot(c, self.S.H_D5, axes=1)
        return 0.5 * (H + H.T)

    def cblock(self, H, idx):
        """2x2 Hermitian mass matrix d^2 V / dz_k^* dz_l for z = (x + i y)/sqrt2 on the complex coordinates idx."""
        M = np.zeros((2, 2), complex)
        for a, k in enumerate(idx):
            for b, l in enumerate(idx):
                xk, yk, xl, yl = self.xi[k], self.yi[k], self.xi[l], self.yi[l]
                M[a, b] = 0.5 * (H[xk, xl] + H[yk, yl] + 1j * (H[yk, xl] - H[xk, yl]))
        return M

    def blocks(self, c):
        H = self.hess_D5(c)
        return self.cblock(H, self.cu_idx), self.cblock(H, self.cd_idx), H

    # ------------------------------------------------------------------ the light direction
    def real_dir(self, zu, zd_conj):
        """unit real 248-vector for complex coordinates z[cu_idx] = zu, z[cd_idx] = zd_conj (the down part enters
        conjugated, as in GL-H)."""
        r = np.zeros(self.n)
        for k, z in zip(self.cu_idx, zu):
            r[self.xi[k]] = np.real(z); r[self.yi[k]] = np.imag(z)
        for k, z in zip(self.cd_idx, zd_conj):
            r[self.xi[k]] = np.real(z); r[self.yi[k]] = np.imag(z)
        return r / np.linalg.norm(r)

    def V4(self, c, phi):
        return float(c @ self.S.M.B.val(phi))

    def E_term(self, E, phi):
        """the declared mixing as a potential term: |Delta_R(phi)|^2 * 2 Re(z_u^dag E conj(z_d)), z = (x + i y)/sqrt2."""
        z = lambda k: (phi[self.xi[k]] + 1j * phi[self.yi[k]]) / math.sqrt(2)
        zu = np.array([z(k) for k in self.cu_idx]); zd = np.array([z(k) for k in self.cd_idx])
        return float(phi[self.idxR] @ phi[self.idxR]) * 2.0 * float(np.real(zu.conj() @ E @ zd.conj()))


# ---------------------------------------------------------------------- 2x2 / fit / light state (own)
def low_eig(M):
    w, U = np.linalg.eigh(np.real(M)); return w, U[:, 0]


def branch(sig, yb=YB, ytau=YTAU):
    XD = (yb - sig * ytau) / (KQ - KL); YD = yb - KQ * XD
    return XD, YD


def fit_G(y, s, sig, yb=YB, ytau=YTAU):
    """model G at (y, s): sin b and d from the b and tau equations (sb y cd = YD, sb s sd = XD)."""
    XD, YD = branch(sig, yb, ytau)
    A_, B_ = YD / y, XD / s
    sb2 = A_ * A_ + B_ * B_
    if sb2 >= 1:
        return None
    sb = math.sqrt(sb2); cb = math.sqrt(1 - sb2)
    return dict(sb=sb, cb=cb, tb=sb / cb, d=np.array([A_ / sb, B_ / sb]))


def light_state(Mu, Md, u0, d, sb, cb):
    """rank-one E = u0 x^T making h = (cb u0, sb d) an eigenvector of M4 = [[Mu, E], [E^T, Md]] (real blocks):
    solve the two block equations directly (no closed form copied)."""
    Mu = np.real(Mu); Md = np.real(Md)
    wu0 = float(u0 @ Mu @ u0); dM = float(d @ Md @ d)
    # upper: cb wu0 + sb (x.d) = lam cb ; lower: cb x + sb Md d = lam sb d  =>  x = (sb/cb)(lam - Md) d
    # => x.d = (sb/cb)(lam - dM) ; substitute: cb wu0 + sb^2/cb (lam - dM) = lam cb
    lam = (cb * cb * wu0 - sb * sb * dM) / (cb * cb - sb * sb)
    x = (sb / cb) * (lam * d - Md @ d)
    E = np.outer(u0, x)
    M4 = np.block([[Mu, E], [E.T, Md]])
    w, U = np.linalg.eigh(M4)
    h = np.concatenate([cb * u0, sb * d])
    resid = float(np.linalg.norm(M4 @ h - lam * h))
    return dict(lam=lam, E=E, Enorm=float(np.linalg.norm(E)), M4=M4, eig=w, h=h, resid=resid,
                S1=bool(lam <= w[0] + 1e-12), S1_gap=float(w[1] - lam) if abs(lam - w[0]) < 1e-9 else float(w[0] - lam))


# ---------------------------------------------------------------------- SM side (own two-loop RGEs)
def sm_beta(t, x):
    """two-loop SM RGEs for (g1 (GUT norm), g2, g3, yt, lam), V = lam |H|^4 (M_h^2 = 2 lam v^2, v = 246),
    top Yukawa only (Machacek-Vaughn; Luo-Xiao; as in Buttazzo et al. 1307.3536 eqs. in their normalisation)."""
    g1, g2, g3, yt, lam = x
    k1 = 1 / K16; k2 = k1 * k1
    gp2 = 0.6 * g1 * g1; g22 = g2 * g2; g32 = g3 * g3; yt2 = yt * yt
    # gauge (with g1 GUT normalised: b1 = 41/10)
    b1 = k1 * 41 / 10 * g1 ** 3 + k2 * g1 ** 3 * (199 / 50 * g1 * g1 + 27 / 10 * g22 + 44 / 5 * g32 - 17 / 10 * yt2)
    b2 = k1 * (-19 / 6) * g2 ** 3 + k2 * g2 ** 3 * (9 / 10 * g1 * g1 + 35 / 6 * g22 + 12 * g32 - 3 / 2 * yt2)
    b3 = k1 * (-7) * g3 ** 3 + k2 * g3 ** 3 * (11 / 10 * g1 * g1 + 9 / 2 * g22 - 26 * g32 - 2 * yt2)
    # top Yukawa (gp2 = g'^2 = 3/5 g1^2)
    byt = k1 * yt * (9 / 2 * yt2 - 8 * g32 - 9 / 4 * g22 - 17 / 12 * gp2) + k2 * yt * (
        -12 * yt2 * yt2 + yt2 * (36 * g32 + 225 / 16 * g22 + 131 / 16 * gp2 - 12 * lam) + 6 * lam * lam
        - 108 * g32 * g32 + 9 * g22 * g32 + 19 / 9 * gp2 * g32 - 23 / 4 * g22 * g22 - 3 / 4 * g22 * gp2 + 1187 / 216 * gp2 * gp2)
    # Higgs quartic, V = lam |H|^4
    bl1 = 24 * lam * lam - 6 * yt2 * yt2 + 12 * lam * yt2 - 3 * lam * (3 * g22 + gp2) + 3 / 8 * (2 * g22 * g22 + (g22 + gp2) ** 2)
    bl2 = (-312 * lam ** 3 - 144 * lam * lam * yt2 + 36 * lam * lam * (3 * g22 + gp2) - 3 * lam * yt2 * yt2
           + 80 * lam * g32 * yt2 + lam * yt2 * (45 / 2 * g22 + 85 / 6 * gp2)
           + lam * (-73 / 8 * g22 * g22 + 39 / 4 * g22 * gp2 + 629 / 24 * gp2 * gp2)
           + 30 * yt2 ** 3 - 32 * g32 * yt2 * yt2 - 8 / 3 * gp2 * yt2 * yt2
           + yt2 * (-9 / 4 * g22 * g22 + 21 / 2 * g22 * gp2 - 19 / 4 * gp2 * gp2)
           + 305 / 16 * g22 ** 3 - 289 / 48 * g22 * g22 * gp2 - 559 / 48 * g22 * gp2 * gp2 - 379 / 48 * gp2 ** 3)
    return [b1, b2, b3, byt, k1 * bl1 + k2 * bl2]


def sm_init(lamMt, Mt=172.57, als=0.1180, MW=80.3692):
    """MS-bar couplings at mu = M_t (Buttazzo et al. 1307.3536 eq. (60)-type fits, the record's inputs)."""
    yt = 0.93690 + 0.00556 * (Mt - 173.34) - 0.00042 * (als - 0.1184) / 0.0007
    g2 = 0.64779 + 0.00004 * (Mt - 173.34) + 0.00011 * (MW - 80.384) / 0.014
    gY = 0.35830 + 0.00011 * (Mt - 173.34) - 0.00020 * (MW - 80.384) / 0.014
    g3 = 1.1666 + 0.00314 * (als - 0.1184) / 0.0007 - 0.00046 * (Mt - 173.34)
    return [math.sqrt(5 / 3) * gY, g2, g3, yt, lamMt]


def sm_run(lamMt, mu1=MR, dense=False):
    return solve_ivp(sm_beta, (math.log(172.57), math.log(mu1)), sm_init(lamMt), method='DOP853', rtol=1e-11,
                     atol=1e-14, dense_output=dense)


TAU_U = 13.8e9 * 3.156e7 / 6.582e-25


def lam_crit(mu):
    return -2 * PI * PI / (3 * math.log(TAU_U * mu))
