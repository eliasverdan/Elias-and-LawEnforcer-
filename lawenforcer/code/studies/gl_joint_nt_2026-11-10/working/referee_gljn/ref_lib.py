"""Referee library for Test GL-JN (own read-outs on top of GL-HE's engine primitives: the quartic basis B.val / B.grad /
B.hess, the gauge mass matrix C.mass2, the Yukawa matrices M.ys, the up- and down-runs). Nothing here imports gljn code.
All formulas are re-derived in working/referee_gljn.txt (Q2)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
import glhe_lib as HE

G = HE.G; L = HE.L; gr = HE.gr
K64 = 1 / (64 * math.pi ** 2)
MR = HE.MR
HERE = pathlib.Path(__file__).resolve().parent
NOTE = HERE.parents[1]
GOUT = NOTE / 'gljn' / 'out'
TS = (0.012, 0.018, 0.024, 0.030, 0.036, 0.042, 0.048, 0.054)


def stored(cand, it):
    return json.loads((GOUT / f'S2_c{cand}_it{it}.json').read_text(encoding='utf-8'))


def my_setting(f):
    """three Majorana couplings at m_R: own pattern key (the engine's up-run reads fm * PATS[pat][i] only)."""
    f = [float(x) for x in f]; fm = max(f)
    pat = 'REF(' + ','.join(repr(x) for x in f) + ')'
    gr.PATS[pat] = tuple(x / fm for x in f)
    st = G.Setting(fm, pat)
    HE.ST = st
    return st


def restore():
    HE.ST = G.Setting(0.4, 'D'); HE.LB = 1.5e15


def boundary(R, fb, a=None):
    return HE.c0_L1(R, fb['p'], (fb['a'] if a is None else a) * np.array(fb['bhat'], float))


# ------------------------------------------------------------------------------------------------ light state (own)
def own_light(R, c):
    """lowest state of V4''(n_D5) on the 8 real neutral coordinates (Phi_u, Sigma_u, Phi_d, Sigma_d; re and im), and
    the spectrum on the whole doublet block."""
    S = R.S
    Vpp = np.tensordot(np.asarray(c), S.H_D5, axes=1)
    xi, yi = S.xi, S.yi
    idx = [xi[0], yi[0], xi[60], yi[60], xi[3], yi[3], xi[63], yi[63]]
    w, U = np.linalg.eigh(0.5 * (Vpp[np.ix_(idx, idx)] + Vpp[np.ix_(idx, idx)].T))
    D = list(R.H.DOUB)
    wD = np.linalg.eigvalsh(Vpp[np.ix_(D, D)])
    wall = np.linalg.eigvalsh(Vpp)
    return dict(w8=w, U8=U, idx=idx, wD=wD, wall=wall, Vpp=Vpp)


def own_yukawas(R, fam3, r):
    """sqrt2 x the Dirac entries of the third family's Yukawa matrix along the unit direction r:
    (t, b, tau, nu) = entries (0,8), (1,9), (7,15), (6,14)."""
    ys = R.S.M.ys
    M = fam3['y'] * ys['y'](r) + fam3['s'] * ys['s'](r)
    s2 = math.sqrt(2)
    return dict(t=abs(M[0, 8]) * s2, b=abs(M[1, 9]) * s2, tau=abs(M[7, 15]) * s2, nu=abs(M[6, 14]) * s2,
                sym=float(np.abs(M - M.T).max()), other=float(np.abs(M).sum() - 2 * sum(
                    abs(M[i, j]) for i, j in ((0, 8), (1, 9), (2, 10), (3, 11), (4, 12), (5, 13), (6, 14), (7, 15)))))


# ------------------------------------------------------------------------------------------------ plane (own)
def own_plane(R, c, r):
    B = R.S.M.B; n = R.S.nD5; c = np.asarray(c)
    V = lambda a, b: float(c @ B.val(a * n + b * r))
    lD = V(1, 0); Lh = V(0, 1)
    Vp, Vm = V(1, 0.5), V(1, -0.5)
    K = (0.5 * (Vp + Vm) - lD - Lh * 0.5 ** 4) / 0.25
    return dict(lD=lD, Lh=Lh, K=K, odd=Vp - Vm, chk11=V(1, 1) - (lD + K + Lh), chk21=V(2, 1) - (16 * lD + 4 * K + Lh))


# ------------------------------------------------------------------------------------------------ GW (own)
def own_AB(R, c, g, fam):
    S = R.S; n = S.nD5
    Vpp = np.tensordot(np.asarray(c), S.H_D5, axes=1)
    ms = np.linalg.eigvalsh(0.5 * (Vpp + Vpp.T))
    mv = np.linalg.eigvalsh(S.C.mass2(n, {0: g['4'], 1: g['L'], 2: g['R']}))
    mf = []
    for cp in fam:
        MF = sum(cp[k] * S.M.ys[k](n) for k in S.names)
        mf += list(np.linalg.svd(MF, compute_uv=False) ** 2)
    mf = np.array(mf)

    def part(m2, cst, mult):
        m2 = m2[np.abs(m2) > 1e-14]
        return mult * np.sum(m2 ** 2), mult * np.sum(m2 ** 2 * (np.log(np.abs(m2)) - cst))
    bS, aS = part(ms, 1.5, 1); bV, aV = part(mv, 5 / 6, 3); bF, aF = part(mf, 1.5, -2)
    return dict(A=K64 * (aS + aV + aF), B=K64 * (bS + bV + bF), BS=K64 * bS, BV=K64 * bV, BF=K64 * bF,
                lam=float(np.asarray(c) @ S.vD5), mf=sorted(mf.tolist())[-3:])


# ------------------------------------------------------------------------------------------------ tree exchange (own)
def own_tree(R, c, r, lam_h):
    """lambda from the exchange of the heavy scalars other than the radial mode: -1/2 J H^-1 J, J = V'''(n)[r, r, .]
    (second difference of the gradient, exact for a quartic), H = V''(n) with the uniform doublet shift."""
    S = R.S; B = S.M.B; n = S.nD5; c = np.asarray(c); H_ = R.H
    gfun = lambda p: c @ np.array(B.grad(p))
    eps = 0.05
    J = (gfun(n + eps * r) + gfun(n - eps * r) - 2 * gfun(n)) / eps ** 2
    Hm = np.tensordot(c, S.H_D5, axes=1).copy()
    for i in H_.DOUB:
        Hm[i, i] -= lam_h
    Gs = np.concatenate([H_.Tn.T, n[:, None], r[:, None]], axis=1)
    U, sv, _ = np.linalg.svd(Gs, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
    P = np.eye(len(n)) - U @ U.T
    w, V = np.linalg.eigh(P @ Hm @ P)
    keep = np.abs(w) > 1e-6
    Jh = V[:, keep].T @ J
    return dict(dl=float(-0.5 * np.sum(Jh ** 2 / w[keep])), J_norm=float(np.linalg.norm(J)), J_on_n=float(J @ n),
                J_on_r=float(J @ r), n_heavy=int(keep.sum()), heavy_min=float(w[keep].min()),
                J_light=float(np.linalg.norm(V[:, ~keep].T @ (P @ J))))


# ------------------------------------------------------------------------------------------------ one-loop W(a, b) (own)
class OwnW:
    """one-loop potential of the heavy states at phi = v (a n + b r), MS-bar, Landau gauge, scale mu; uniform doublet
    shift -lam_h v^2. Sectors returned separately: scalars, vectors, fermions (per family).
    mode 'proj': heavy subspaces fixed at (a, b) = (1, 0) (the engine's definition);
    mode 'exact': the exact eigenvalues at (a, b), the lightest states dropped by count (the same number as in 'proj')."""

    def __init__(self, R, c, g, fam, v, r, lam_h, mu):
        S = R.S; C = S.C; B = S.M.B; n = S.nD5; H_ = R.H
        self.R, self.S, self.C = R, S, C
        self.n, self.r, self.v, self.mu = n, np.asarray(r, float), float(v), float(mu)
        self.gg = {0: g['4'], 1: g['L'], 2: g['R']}; self.fam = fam
        c = np.asarray(c)
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.Hr = np.tensordot(c, np.array(B.hess(self.r)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(n + self.r)), axes=1)
        self.Hnr = 0.5 * (Hs - self.Hn - self.Hr)
        self.shift = np.zeros(C.n); self.shift[list(H_.DOUB)] = -lam_h * v * v
        # heavy subspaces at (1, 0)
        Gs = np.concatenate([H_.Tn.T, n[:, None], self.r[:, None]], axis=1)
        U, sv, _ = np.linalg.svd(Gs, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
        P = np.eye(C.n) - U @ U.T
        w, V = np.linalg.eigh(P @ (self.Ms(1.0, 0.0) / (v * v)) @ P)
        self.Q = V[:, np.abs(w) > 1e-6]
        self.n_light_s = C.n - self.Q.shape[1]
        wv, Vv = np.linalg.eigh(C.mass2(v * n, self.gg)); self.Qv = Vv[:, wv > 1e-8 * v * v]
        self.n_light_v = len(wv) - self.Qv.shape[1]
        self.Qf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A = MF @ MF.conj().T
            wf, Uf = np.linalg.eigh(A); self.Qf.append(Uf[:, wf > 1e-8 * v * v])

    def Ms(self, a, b):
        v = self.v
        M = v * v * (a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr)
        M[np.diag_indices_from(M)] += self.shift
        return M

    def spectra(self, a, b, mode):
        S = self.S; v = self.v
        phi = v * (a * self.n + b * self.r)
        Ms = self.Ms(a, b); Mv = self.C.mass2(phi, self.gg)
        if mode == 'proj':
            ms = np.linalg.eigvalsh(self.Q.T @ Ms @ self.Q)
            mv = np.linalg.eigvalsh(self.Qv.T @ Mv @ self.Qv)
        else:
            w = np.linalg.eigvalsh(Ms); ms = w[np.argsort(np.abs(w))[self.n_light_s:]]
            w = np.linalg.eigvalsh(Mv); mv = w[np.argsort(np.abs(w))[self.n_light_v:]]
        mf = []
        for cp, Qk in zip(self.fam, self.Qf):
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names)
            if mode == 'proj':
                mf.append(np.linalg.eigvalsh(Qk.conj().T @ (MF @ MF.conj().T) @ Qk))
            else:
                sv = np.sort(np.linalg.svd(MF, compute_uv=False) ** 2)[::-1]
                mf.append(sv[:Qk.shape[1]])
        return ms, mv, mf

    def parts(self, a, b, mode):
        mu = self.mu

        def part(m2, cst, mult):
            m2 = np.asarray(m2); m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
        ms, mv, mf = self.spectra(a, b, mode)
        return np.array([K64 * part(ms, 1.5, 1), K64 * part(mv, 5 / 6, 3)] + [K64 * part(x, 1.5, -2) for x in mf])

    def coefs(self, a, mode, ts=TS, order=4):
        """even-polynomial fit in t of W(a, t): returns (t^2 coefficients, t^4 coefficients) per sector, and the
        change of each when the highest power is dropped."""
        vals = np.array([self.parts(a, t, mode) for t in ts])                 # (nt, nsec)
        out = []
        for od in (order, order - 1):
            X = np.array([[t ** (2 * k) for k in range(od + 1)] for t in ts])
            co, *_ = np.linalg.lstsq(X, vals, rcond=None)
            out.append(co)
        return out[0][1], out[0][2], np.abs(out[0][1] - out[1][1]), np.abs(out[0][2] - out[1][2])

    def dl_1loop(self, mode):
        """4 x the t^4 coefficient / v^4 at a = 1, per sector."""
        _, c4, _, s4 = self.coefs(1.0, mode)
        return 4 * c4 / self.v ** 4, 4 * s4 / self.v ** 4

    def dK1(self, mode, d=(1e-3, 2e-3)):
        """(1 / 2 v^4) d/da of the t^2 coefficient at a = 1 (central differences, Richardson), per sector."""
        D = []
        for da in d:
            p2, _, _, _ = self.coefs(1 + da, mode); m2, _, _, _ = self.coefs(1 - da, mode)
            D.append((p2 - m2) / (2 * da))
        DR = (4 * D[0] - D[1]) / 3
        return DR / (2 * self.v ** 4), np.abs(D[0] - DR) / (2 * self.v ** 4)


# ------------------------------------------------------------------------------------------------ SM side (own wrapper)
def mh_of(lam, mu1, Mt=172.57, als=0.1180):
    """M_h from lambda(mu1) with the two-loop SM running of GL-H (L.beta_sm, L.sm_init), top mass Mt, alpha_s als."""
    from scipy.integrate import solve_ivp

    def lam_top(l):
        return solve_ivp(L.beta_sm, (math.log(Mt), math.log(mu1)), L.sm_init(l, Mt=Mt, als=als), method='DOP853',
                         rtol=1e-11, atol=1e-14).y[4, -1]
    if lam_top(1e-4) > lam:
        return None, None
    l = brentq(lambda x: lam_top(x) - lam, 1e-4, 0.4, xtol=1e-12)
    return 125.15 + (l - 0.12604 + 0.00004 * (Mt - 173.34)) / 0.00206, l


# ------------------------------------------------------------------------------------------------ the matching (own)
def run_below(R, r, x_min=0.4):
    """the engine's one-loop running continued below the matching scale (for the scale variation only): gauge and
    Yukawa couplings with the engine's own up-run routine integrated downwards from m_R, the quartics with the
    engine's FastBeta from c(m_R). Returns (sol_gy, sol_c), dense on [x_min m_R, m_R]."""
    from scipy.integrate import solve_ivp
    st = HE.ST; hs = R.hs
    g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
    su = hs.run_up(st.fm, st.pat, fam_m[2]['y'], fam_m[2]['s'], x_min * st.mend, g0=st.g0, mR=st.mend)
    FB = hs.FB
    sc = solve_ivp(lambda t, c: FB.beta(c, su.sol(t)), (math.log(st.mend), math.log(x_min * st.mend)),
                   np.asarray(r['c_m'], float), method='RK45', rtol=1e-9, atol=1e-13, dense_output=True)
    return su, sc


def own_matching(R, r, t=None, modes=('proj', 'exact'), Bgw=None, v=None, log=None, do_dk1=True, below=None):
    """the matching at ln mu = t (default: the matching scale m_R) from the engine's runs r = HE.evaluate(...):
    light state, plane, tree exchange, thresholds and dK1 with own code; lambda(mu) and M_h (SM two-loop from mu).
    below = (sol_gy, sol_c) from run_below for t < ln m_R."""
    st = HE.ST
    t = math.log(st.mend) if t is None else t
    mu = math.exp(t)
    if below is not None and t < math.log(st.mend):
        c = below[1].sol(t); g, fam = R.hs.unpack(below[0].sol(t))
    else:
        c = r['sd'].sol(t); g, fam = R.hs.unpack(r['su'].sol(t))
    gw = r['gw']
    Bgw = gw['B'] if Bgw is None else Bgw; v = gw['v'] if v is None else v
    ol = own_light(R, c)
    r8 = ol['U8'][:, 0]
    rdir = np.zeros(R.S.C.n); rdir[ol['idx']] = r8
    # put the lowest state on the real axis of the up part (the two lowest are degenerate: h0 real and imaginary)
    idx = ol['idx']
    lam_h = float(ol['w8'][0])
    out = dict(mu=mu, w8=ol['w8'].tolist(), lam_h=lam_h, wD_low=ol['wD'][:6].tolist(), wall_low=ol['wall'][:16].tolist())
    # use the engine's direction convention only to fix the phase inside the degenerate pair: project the engine's
    # real_dir of the M4 eigenvector on the degenerate pair
    Mu, Md, E, _ = HE.M4_parts(R, c)
    lf = HE.light_fit(Mu, Md, E, 1)
    rd_e = R.H.real_dir(lf['h'].astype(complex))
    pair = ol['U8'][:, :2]
    proj = pair @ (pair.T @ rd_e[idx])
    out['engine_dir_in_own_pair'] = float(np.linalg.norm(proj))
    out['engine_dir_outside_idx'] = float(np.linalg.norm(np.delete(rd_e, idx)))
    rdir = np.zeros(R.S.C.n); rdir[idx] = proj / np.linalg.norm(proj)
    out['lam_h_engine'] = lf['lam_h']; out['RG_engine'] = lf['RG']; out['tb_engine'] = lf['tb']
    out['own_r_Hess'] = float(rdir @ ol['Vpp'] @ rdir)
    out['yuk_own'] = own_yukawas(R, fam[2], rdir)
    pl = own_plane(R, c, rdir); out['plane'] = pl
    tr = own_tree(R, c, rdir, lam_h); out['tree'] = tr
    W = OwnW(R, c, g, fam, v, rdir, lam_h, mu)
    out['n_heavy'] = dict(s=int(W.Q.shape[1]), v=int(W.Qv.shape[1]), f=[int(q.shape[1]) for q in W.Qf])
    res = {}
    for mode in modes:
        d1, s1 = W.dl_1loop(mode)
        ent = dict(dl_1loop_parts=d1.tolist(), dl_1loop=float(d1.sum()), dl_1loop_spread=float(s1.sum()))
        if do_dk1:
            k1, sk = W.dK1(mode)
            ent.update(dK1_parts=k1.tolist(), dK1=float(k1.sum()), dK1_spread=float(sk.sum()))
        dk = ent.get('dK1', 0.0)
        lam0 = 4 * (pl['Lh'] - pl['K'] ** 2 / (4 * Bgw)) + tr['dl'] + ent['dl_1loop']
        lam1 = 4 * (pl['Lh'] - (pl['K'] + dk) ** 2 / (4 * Bgw)) + tr['dl'] + ent['dl_1loop']
        ent.update(lam=lam0, lam_dK1=lam1, Mh=mh_of(lam0, mu)[0], Mh_dK1=mh_of(lam1, mu)[0])
        res[mode] = ent
        if log:
            log(f"  mu/mR {mu / MR:.4f} {mode}: Lh {pl['Lh']:.8f} K {pl['K']:.8f} B {Bgw:.6e} tree {tr['dl']:+.2e} "
                f"dl1 {ent['dl_1loop']:+.6e} dK1 {dk:+.6e} lam {lam0:+.6f} -> {lam1:+.6f} Mh {ent['Mh']} -> "
                f"{ent['Mh_dK1']}")
    out['modes'] = res
    out['_rdir'] = rdir; out['_W'] = W; out['_c'] = c; out['_g'] = g; out['_fam'] = fam
    return out


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items() if not str(k).startswith('_')}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, (np.bool_,)):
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
