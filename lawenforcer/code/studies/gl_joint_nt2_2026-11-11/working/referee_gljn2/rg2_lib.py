"""Referee library for Test GL-JN2 (11 Nov 2026). Own read-outs on top of GL-HE's engine PRIMITIVES only:
the quartic basis (S.M.B.val / grad / hess), the gauge generators and mass matrix (C.t, C.mass2), the Yukawa
matrices (S.M.ys), the engine's two RG runs (HE.evaluate -> r['su'], r['sd']) and GL-H's two-loop SM beta function
(L.beta_sm, L.sm_init). It imports neither the builder's gljn2 code, nor GL-JN's gljn code, nor the first referee's
ref_lib. What is NOT independent of the engine: the RG runs themselves, the basis, the Yukawa/gauge mass matrices,
the SM beta function and its initial values, and the identification of the neutral light direction (HE.light_fit).

Formulas (re-derived by the referee, report Q3):
 GW      V(phi n) = phi^4 [lam + A + B ln(phi^2/mu^2)], A, B = (1/64 pi^2) sum_i (+1, +3, -2) m_i^4 (ln m_i^2 - c_i), m_i^4
         over scalars (c 3/2), vectors (5/6), fermions (3/2); at mu* with lam(mu*) = 0: v = mu* exp(-A/2B - 1/4).
 plane   V(a n + b r) = lD a^4 + K a^2 b^2 + Lh b^4;  K = r.V''(n).r / 2 (exact), Lh = V(r), lD = V(n).
 tree    J_i = V'''(n)[r, r, i] = 2 (V''(r) n)_i (exact for a quartic); dl = -1/2 J.H^+.J on the complement of
         (gauge orbit of n, n, the massless doublet directions).
 loop    W(a, b) = one-loop potential of the heavy states at phi = v (a n + b r), scale mu;
         dl_1loop = 4 x [b^4 coefficient at a = 1] / v^4; dK1 = (1 / 2 v^4) d/da [b^2 coefficient] at a = 1.
 lambda  lam(mu) = 4 (Lh - (K + dK1)^2 / 4B) + dl_tree + dl_1loop;  M_h from the two-loop SM run from M_t."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import glhe_lib as HE

G = HE.G; L = HE.L; gr = HE.gr
K64 = 1.0 / (64.0 * math.pi ** 2)
MR = HE.MR
HERE = pathlib.Path(__file__).resolve().parent
J2 = HERE.parents[1]
BOUT = J2 / 'gljn2' / 'out'            # the builder's outputs (read-only; stored numbers for comparison)


def stored(name):
    return json.loads((BOUT / name).read_text(encoding='utf-8'))


def setting(f):
    """three Majorana couplings at m_R under an own pattern key (the up-run reads fm * PATS[pat][i] only)."""
    f = [float(x) for x in f]; fm = max(f)
    pat = 'RG2(' + ','.join(repr(x) for x in f) + ')'
    gr.PATS[pat] = tuple(x / fm for x in f)
    HE.ST = G.Setting(fm, pat)
    return HE.ST


def restore():
    HE.ST = G.Setting(0.4, 'D'); HE.LB = 1.5e15


def boundary(R, fb, a=None):
    return HE.c0_L1(R, fb['p'], (fb['a'] if a is None else a) * np.array(fb['bhat'], float))


# ------------------------------------------------------------------------------------------------- spectra at D5
def spectra_unit(R, c, g, fam, phi=None):
    """m^2 per unit field of scalars, vectors and fermions at phi (default n_D5); scalar Hessian recomputed from
    the basis (B.hess), not taken from the engine's cached S.H_D5."""
    S = R.S
    phi = S.nD5 if phi is None else phi
    Vpp = np.tensordot(np.asarray(c), np.array(S.M.B.hess(phi)), axes=1)
    ms = np.linalg.eigvalsh(0.5 * (Vpp + Vpp.T))
    mv = np.linalg.eigvalsh(S.C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names)
        mf.append(np.linalg.svd(MF, compute_uv=False) ** 2)
    return ms, mv, mf, Vpp


def AB(R, c, g, fam):
    ms, mv, mf, _ = spectra_unit(R, c, g, fam)
    A = 0.0; B = 0.0; parts = {}
    for nm, m2, cst, mult in (('S', ms, 1.5, 1.0), ('V', mv, 5.0 / 6.0, 3.0), ('F', np.concatenate(mf), 1.5, -2.0)):
        m2 = m2[np.abs(m2) > 1e-14]
        b = mult * float(np.sum(m2 ** 2)); a = mult * float(np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst)))
        A += K64 * a; B += K64 * b; parts[nm] = K64 * b
    return A, B, parts


def gw_own(R, r, ngrid=4000):
    """own GW point from the engine's runs: the highest scale below Lambda_b at which lam_D5(t) = c(t).V(n) crosses
    zero from above (dense scan, then brentq); A, B there from own spectra; v, M_WR = g_R v / sqrt2.
    Also the 'EXT' reading at the matching scale: v = m_R exp(-(lam + A)/2B - 1/4)."""
    S = R.S; st = HE.ST
    vn = float(1.0) * np.asarray(S.M.B.val(S.nD5))
    f = lambda t: float(r['sd'].sol(t) @ vn)
    ts = np.linspace(math.log(HE.LB), math.log(st.mend), ngrid)
    vals = np.array([f(t) for t in ts])
    out = dict(lam_at_Lb=float(vals[0]), lam_at_mR=float(vals[-1]), n_sign_changes=int(np.sum(vals[1:] * vals[:-1] < 0)))
    k = np.where(vals <= 0)[0]
    if len(k) and k[0] > 0:
        tstar = brentq(f, ts[k[0]], ts[k[0] - 1], xtol=1e-13)
        c = r['sd'].sol(tstar); g, fam = R.hs.unpack(r['su'].sol(tstar))
        A, B, parts = AB(R, c, g, fam)
        v = math.exp(tstar) * math.exp(-A / (2 * B) - 0.25)
        out['M1'] = dict(mu=math.exp(tstar), A=A, B=B, parts=parts, v=v, MWR=g['R'] * v / math.sqrt(2),
                         k=g['R'] * v / math.sqrt(2) / MR, c=c, g=g, fam=fam)
    tm = math.log(st.mend)
    c = r['sd'].sol(tm); g, fam = R.hs.unpack(r['su'].sol(tm))
    A, B, parts = AB(R, c, g, fam); lam = float(c @ vn)
    v = st.mend * math.exp(-(lam + A) / (2 * B) - 0.25)
    out['EXT'] = dict(mu=st.mend, A=A, B=B, parts=parts, lam=lam, v=v, MWR=g['R'] * v / math.sqrt(2),
                      k=g['R'] * v / math.sqrt(2) / MR, c=c, g=g, fam=fam)
    return out


# ------------------------------------------------------------------------------------------------- Hessian on the sphere
def hessian_own(R, ce, tol=1e-9):
    """spherical Hessian of V4 at n_D5 at the coefficients ce (Hessian and gradient recomputed from the basis);
    zero modes against the gauge orbit: rank of {T_a n} from the generators, and the residual of the zero-mode space
    outside span({T_a n}, n). Also which blocks the lowest non-zero modes live in."""
    S = R.S; C = S.C; n = S.nD5; ce = np.asarray(ce)
    Vpp = np.tensordot(ce, np.array(S.M.B.hess(n)), axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
    g = ce @ np.array(S.M.B.grad(n))
    V = float(ce @ np.asarray(S.M.B.val(n)))
    P = np.eye(C.n) - np.outer(n, n)
    Hs = P @ (Vpp - (g @ n) * np.eye(C.n)) @ P
    w, U = np.linalg.eigh(0.5 * (Hs + Hs.T))
    Tn = np.array([t @ n for t in C.t])                      # (ngen, n)
    svT = np.linalg.svd(Tn, compute_uv=False)
    rankT = int(np.sum(svT > 1e-9 * svT.max()))
    zero = np.abs(w) < tol
    Z = U[:, zero]
    Bs = np.concatenate([Tn.T, n[:, None]], axis=1)
    Ub, sb, _ = np.linalg.svd(Bs, full_matrices=False); Ub = Ub[:, sb > 1e-9 * sb.max()]
    zres = float(np.linalg.norm(Z - Ub @ (Ub.T @ Z)))
    # the converse: every orbit direction is a zero mode
    orb_res = float(np.linalg.norm(Hs @ Ub))
    blk = {nm: np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm]) for nm in ('R', 'L', 'P', 'S')}
    D = list(R.H.DOUB)
    nz_idx = np.where(~zero)[0]
    desc = []
    for k in nz_idx[:10]:
        u = U[:, k]
        desc.append(dict(eig=float(w[k]), doublet=float(np.sum(u[D] ** 2)),
                         **{nm: float(np.sum(u[i] ** 2)) for nm, i in blk.items()}))
    # degeneracies of the low non-zero levels
    lv = []
    for x in w[nz_idx][:40]:
        if lv and abs(x - lv[-1][0]) < 1e-8:
            lv[-1][1] += 1
        else:
            lv.append([float(x), 1])
    return dict(V_D5=V, g_dot_n=float(g @ n), four_V=4 * V, grad_tan=float(np.linalg.norm(P @ g)),
                n_gen=int(len(C.t)), rankT=rankT, nzero=int(zero.sum()), n_neg=int(np.sum(w < -tol)),
                min_eig=float(w.min()), lowest_nonzero=float(w[nz_idx[0]]), zres=zres, orbit_is_zero=orb_res,
                gap_zero=float(np.abs(w[zero]).max()), levels=lv[:8], desc=desc, dim=int(C.n))


# ------------------------------------------------------------------------------------------------- the light doublet
def light_own(R, c, sig=1):
    """lowest level of V''(n) on the 16 real doublet coordinates (4-fold: one complex doublet); the engine's neutral
    direction (HE.light_fit + real_dir) projected on it; an own unit vector r in that level along the projection."""
    S = R.S; D = list(R.H.DOUB)
    Vpp = np.tensordot(np.asarray(c), np.array(S.M.B.hess(S.nD5)), axes=1); Vpp = 0.5 * (Vpp + Vpp.T)
    w, U = np.linalg.eigh(Vpp[np.ix_(D, D)])
    deg = int(np.sum(np.abs(w - w[0]) < 1e-9))
    E0 = np.zeros((R.S.C.n, deg)); E0[D, :] = U[:, :deg]
    Mu, Md, E, _ = HE.M4_parts(R, c)
    lf = HE.light_fit(Mu, Md, E, sig)
    rd = R.H.real_dir(lf['h'].astype(complex))
    pr = E0 @ (E0.T @ rd)
    r = pr / np.linalg.norm(pr)
    return dict(lam_h=float(w[0]), deg=deg, wD=w.tolist(), E0=E0, r=r, r_engine=rd, overlap=float(np.linalg.norm(pr)),
                lf=lf, Vpp=Vpp, off_block=float(np.abs(np.delete(Vpp[D, :], D, axis=1)).max()))


def plane_own(R, c, r, Vpp):
    S = R.S; n = S.nD5; c = np.asarray(c)
    val = lambda p: float(c @ np.asarray(S.M.B.val(p)))
    lD = val(n); Lh = val(r); K = 0.5 * float(r @ Vpp @ r)
    return dict(lD=lD, Lh=Lh, K=K, chk=val(n + r) - (lD + K + Lh), odd=val(n + 0.7 * r) - val(n - 0.7 * r))


def tree_own(R, c, r, lam_h, Vpp):
    S = R.S; n = S.nD5; c = np.asarray(c); C = S.C
    Hr = np.tensordot(c, np.array(S.M.B.hess(r)), axes=1)
    J = 2.0 * (0.5 * (Hr + Hr.T)) @ n                       # V'''(n)[r, r, .]
    Hm = Vpp.copy()
    D = list(R.H.DOUB)
    Hm[D, D] -= lam_h
    Tn = np.array([t @ n for t in C.t])
    Bs = np.concatenate([Tn.T, n[:, None], r[:, None]], axis=1)
    Ub, sb, _ = np.linalg.svd(Bs, full_matrices=False); Ub = Ub[:, sb > 1e-9 * sb.max()]
    P = np.eye(C.n) - Ub @ Ub.T
    w, V = np.linalg.eigh(P @ Hm @ P)
    keep = np.abs(w) > 1e-6
    Jh = V[:, keep].T @ J
    return dict(dl=float(-0.5 * np.sum(Jh ** 2 / w[keep])), n_heavy=int(keep.sum()), heavy_min=float(w[keep].min()),
                J_dropped=float(np.linalg.norm(J - V[:, keep] @ Jh - Ub @ (Ub.T @ J))), J_on_n=float(J @ n),
                J_norm=float(np.linalg.norm(J)))


class Loop:
    """one-loop potential of the heavy states at phi = v (a n + b r), MS-bar, Landau gauge, scale mu; uniform doublet
    shift -lam_h v^2 on the 16 doublet coordinates. 'proj': heavy subspaces fixed at (1, 0) (the engine's definition);
    'exact': exact eigenvalues at (a, b) with the lightest states dropped by count (the count of 'proj')."""

    def __init__(self, R, c, g, fam, v, r, lam_h, mu):
        S = R.S; C = S.C; n = S.nD5
        self.R, self.S, self.C, self.n, self.r, self.v, self.mu = R, S, C, n, np.asarray(r, float), float(v), float(mu)
        self.gg = {0: g['4'], 1: g['L'], 2: g['R']}; self.fam = fam; self.c = np.asarray(c)
        hs = lambda p: np.tensordot(self.c, np.array(S.M.B.hess(p)), axes=1)
        self.Hn = hs(n); self.Hr = hs(self.r); self.Hnr = 0.5 * (hs(n + self.r) - self.Hn - self.Hr)
        self.chk_poly = float(np.abs(hs(0.6 * n - 1.3 * self.r) - (0.36 * self.Hn + 1.69 * self.Hr
                                                                 - 2 * 0.78 * self.Hnr)).max())
        self.D = list(R.H.DOUB); self.lam_h = lam_h
        Tn = np.array([t @ n for t in C.t])
        Bs = np.concatenate([Tn.T, n[:, None], self.r[:, None]], axis=1)
        Ub, sb, _ = np.linalg.svd(Bs, full_matrices=False); Ub = Ub[:, sb > 1e-9 * sb.max()]
        P = np.eye(C.n) - Ub @ Ub.T
        w, V = np.linalg.eigh(P @ (self.Ms(1.0, 0.0) / v ** 2) @ P)
        self.Q = V[:, np.abs(w) > 1e-6]
        self.heavy_min = float(np.abs(w[np.abs(w) > 1e-6]).min())
        wv, Vv = np.linalg.eigh(C.mass2(v * n, self.gg)); self.Qv = Vv[:, wv > 1e-8 * v * v]
        self.Qf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names)
            wf, Uf = np.linalg.eigh(MF @ MF.conj().T); self.Qf.append(Uf[:, wf > 1e-8 * v * v])
        self.counts = dict(s=int(self.Q.shape[1]), v=int(self.Qv.shape[1]), f=[int(q.shape[1]) for q in self.Qf])

    def Ms(self, a, b):
        M = self.v ** 2 * (a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr)
        M = 0.5 * (M + M.T)
        M[self.D, self.D] -= self.lam_h * self.v ** 2
        return M

    def W(self, a, b, mode='proj'):
        S = self.S; v = self.v; mu2 = self.mu ** 2
        phi = v * (a * self.n + b * self.r)
        Ms = self.Ms(a, b); Mv = self.C.mass2(phi, self.gg)
        if mode == 'proj':
            ms = np.linalg.eigvalsh(self.Q.T @ Ms @ self.Q); mv = np.linalg.eigvalsh(self.Qv.T @ Mv @ self.Qv)
        else:
            w = np.linalg.eigvalsh(Ms); ms = w[np.argsort(np.abs(w))[len(w) - self.Q.shape[1]:]]
            w = np.linalg.eigvalsh(Mv); mv = w[np.argsort(np.abs(w))[len(w) - self.Qv.shape[1]:]]
        mf = []
        for cp, Qk in zip(self.fam, self.Qf):
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names)
            if mode == 'proj':
                mf.append(np.linalg.eigvalsh(Qk.conj().T @ (MF @ MF.conj().T) @ Qk))
            else:
                sv = np.sort(np.linalg.svd(MF, compute_uv=False) ** 2)[::-1]; mf.append(sv[:Qk.shape[1]])

        def part(m2, cst, mult):
            m2 = np.asarray(m2, float); m2 = m2[np.abs(m2) > 1e-30]
            return mult * float(np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu2) - cst)))
        return K64 * np.array([part(ms, 1.5, 1.0), part(mv, 5.0 / 6.0, 3.0)] + [part(x, 1.5, -2.0) for x in mf])

    def b_coefs(self, a, mode, ts=(0.008, 0.014, 0.020, 0.026, 0.032, 0.038, 0.044, 0.050), deg=3):
        """even polynomial in b up to b^(2 deg): returns (b^2 coefficients, b^4 coefficients) per sector."""
        vals = np.array([self.W(a, t, mode) for t in ts])
        X = np.array([[t ** (2 * k) for k in range(deg + 1)] for t in ts])
        co, *_ = np.linalg.lstsq(X, vals, rcond=None)
        return co[1], co[2]

    def thresholds(self, mode):
        c2, c4 = self.b_coefs(1.0, mode)
        _, c4b = self.b_coefs(1.0, mode, deg=4)
        return 4 * c4 / self.v ** 4, 4 * np.abs(c4 - c4b) / self.v ** 4

    def dK1(self, mode, d=(1.5e-3, 3e-3)):
        D = []
        for da in d:
            p2, _ = self.b_coefs(1 + da, mode); m2, _ = self.b_coefs(1 - da, mode)
            D.append((p2 - m2) / (2 * da))
        DR = (4 * D[0] - D[1]) / 3
        return DR / (2 * self.v ** 4), np.abs(D[0] - DR) / (2 * self.v ** 4)


# ------------------------------------------------------------------------------------------------- SM side
def sm_run(l, Mt, als, mu1, dense=False):
    return solve_ivp(L.beta_sm, (math.log(Mt), math.log(mu1)), L.sm_init(l, Mt=Mt, als=als), method='DOP853',
                     rtol=1e-11, atol=1e-14, dense_output=dense)


def sm_side(lam, mu1, Mt=172.57, als=0.1180):
    """M_h (GL-H's linear conversion from lambda(M_t)), y_t(mu1), and the lifetime criterion lambda(mu) >= lam_crit(mu)
    on [M_t, mu1], for the matching value lam at mu1."""
    f = lambda x: sm_run(x, Mt, als, mu1).y[4, -1] - lam
    if f(1e-4) > 0:
        return dict(Mh=None)
    l = brentq(f, 1e-4, 0.4, xtol=1e-13)
    s = sm_run(l, Mt, als, mu1, dense=True)
    ts = np.linspace(math.log(Mt), math.log(mu1), 800)
    lt = s.sol(ts)[4]
    mg = lt - np.array([L.lam_crit(math.exp(t)) for t in ts])
    return dict(Mh=125.15 + (l - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206, lMt=float(l), yt=float(s.y[3, -1]),
                lam_min=float(lt.min()), margin_min=float(mg.min()), stable=bool(lt.min() >= 0),
                long_lived=bool(lt.min() >= 0 or mg.min() >= 0))


# ------------------------------------------------------------------------------------------------- the matching
def matching(R, r, sig=1, conv='M1', gw=None, modes=('proj', 'exact'), Mt=172.57, als=0.1180, log=None):
    """lambda(m_R) and M_h at the matching scale from the engine's runs r, with own code throughout (see the header).
    conv: which own GW reading supplies B and v ('M1' or 'EXT')."""
    st = HE.ST; mu = st.mend; t = math.log(mu)
    c = r['sd'].sol(t); g, fam = R.hs.unpack(r['su'].sol(t))
    gw = gw_own(R, r) if gw is None else gw
    Bg = gw[conv]['B']; v = gw[conv]['v']
    li = light_own(R, c, sig)
    pl = plane_own(R, c, li['r'], li['Vpp'])
    tr = tree_own(R, c, li['r'], li['lam_h'], li['Vpp'])
    W = Loop(R, c, g, fam, v, li['r'], li['lam_h'], mu)
    out = dict(conv=conv, B=Bg, v=v, k=gw[conv]['k'], lam_h=li['lam_h'], deg=li['deg'], overlap=li['overlap'],
               RG=li['lf']['RG'], tb=li['lf']['tb'], y_fit=li['lf']['y'], s_fit=li['lf']['s'], plane=pl, tree=tr,
               counts=W.counts, heavy_min=W.heavy_min, chk_poly=W.chk_poly, two_field=4 * (pl['Lh'] - pl['K'] ** 2 / (4 * Bg)))
    res = {}
    for mode in modes:
        d1, s1 = W.thresholds(mode)
        k1, sk = W.dK1(mode)
        dk = float(k1.sum())
        lam0 = 4 * (pl['Lh'] - pl['K'] ** 2 / (4 * Bg)) + tr['dl'] + float(d1.sum())
        lam1 = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * Bg)) + tr['dl'] + float(d1.sum())
        s0 = sm_side(lam0, mu, Mt, als); s1_ = sm_side(lam1, mu, Mt, als)
        res[mode] = dict(dl_1loop=float(d1.sum()), dl_parts=d1.tolist(), dl_spread=float(s1.sum()), dK1=dk,
                         dK1_parts=k1.tolist(), dK1_spread=float(sk.sum()), dK1_over_K=dk / pl['K'], lam=lam0,
                         lam_dK1=lam1, Mh=s0['Mh'], Mh_dK1=s1_['Mh'], sm=s1_)
        if log:
            log(f"  own matching {conv} {mode}: K {pl['K']:.10f} Lh {pl['Lh']:.10f} B {Bg:.8e} tree {tr['dl']:+.4e} "
                f"dl1 {d1.sum():+.6e} dK1 {dk:+.7e} lam {lam0:+.8f} -> {lam1:+.8f}  M_h {s0['Mh']} -> {s1_['Mh']} "
                f"long-lived {s1_.get('long_lived')} margin {s1_.get('margin_min')}")
    out['modes'] = res
    out['_light'] = li; out['_W'] = W
    return out


# ------------------------------------------------------------------------------------------------- (iv)
def V1_full_own(R, phi, c, g, fam, mu):
    ms, mv, mf, _ = spectra_unit(R, c, g, fam, phi=phi)

    def part(m2, cst, mult):
        m2 = np.asarray(m2, float); m2 = m2[np.abs(m2) > 1e-30]
        return mult * float(np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst)))
    return K64 * (part(ms, 1.5, 1.0) + part(mv, 5.0 / 6.0, 3.0) + part(np.concatenate(mf), 1.5, -2.0))


def iv_own(R, gwp, r_light):
    """(iv): lowest coloured level of V4''(n) at the GW coefficients (real Hessian on the real span of the six
    coloured sectors of the (1,2,2)+(15,2,2) block) minus the light doublet level, tree and with the second
    derivative of the full one-loop potential along each direction at phi = (v/mu_e) n, mu = 1."""
    S = R.S; H = R.H; ce = np.asarray(gwp['c'])
    Hreal = np.tensordot(ce, np.array(S.M.B.hess(S.nD5)), axes=1); Hreal = 0.5 * (Hreal + Hreal.T)
    vecs = []
    for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
        Q = S.sec[nm]
        for kk in range(Q.shape[1]):
            for ph in (1.0, 1j):
                z = ph * Q[:, kk]; x = np.zeros(S.C.n)
                x[np.asarray(S.xi)] = z.real; x[np.asarray(S.yi)] = z.imag
                vecs.append(x / np.linalg.norm(x))
    Us, sv, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
    Qr = Us[:, sv > 1e-10 * sv.max()]
    wr, Ur = np.linalg.eigh(Qr.T @ Hreal @ Qr)
    ecol = Qr @ Ur[:, 0]
    D = list(H.DOUB)
    wl, Ul = np.linalg.eigh(Hreal[np.ix_(D, D)])
    lam_light = float(wl[0])
    vr = gwp['v'] / gwp['mu']; phi0 = vr * S.nD5
    fun = lambda p: V1_full_own(R, p, ce, gwp['g'], gwp['fam'], 1.0)
    f0 = fun(phi0)

    def d2(e, h):
        sd = lambda hh: (fun(phi0 + hh * e) - 2 * f0 + fun(phi0 - hh * e)) / hh ** 2
        a, b = sd(h), sd(2 * h)
        return (4 * a - b) / 3, a - b
    dcol, e1 = d2(ecol, 0.015 * vr); dl, e2 = d2(r_light, 0.015 * vr)
    dcol /= vr ** 2; dl /= vr ** 2
    return dict(dim=int(Qr.shape[1]), lam_col=float(wr[0]), lam_light=lam_light, tree=float(wr[0] - lam_light),
                dcol=float(dcol), dlight=float(dl), CW=float((wr[0] + dcol) - (lam_light + dl)),
                fd_err=[float(e1 / vr ** 2), float(e2 / vr ** 2)], col_levels=wr[:6].tolist())


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items() if not str(k).startswith('_')}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.bool_):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.floating):
        return float(x)
    if isinstance(x, complex):
        return [x.real, x.imag]
    return x


def dump(path, obj):
    p = pathlib.Path(path)
    assert not p.exists(), f'{p} exists'
    p.write_text(json.dumps(clean(obj), indent=1), encoding='utf-8', newline='\n')
