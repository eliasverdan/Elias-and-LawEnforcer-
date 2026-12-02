"""Referee's own evaluation of a GL-EB controlled point: the record's pieces (GL-HS's matching formula) and the item-2
pieces (the one-loop cubic dK1 and the radial stiffness with the tuned spectrum). Own code throughout (rb_lib)."""
import math, time
import numpy as np
from rb_lib import (MR, K64, KT, NN, YT, G0, light_block, light_fit, real_dir, up_run, down_run, gw_point, plane_coefs,
                    PlaneH, goldstones, part_cw, gdict, fermion_m2, cw_AB_own, Mh_of, stability, Idx, log)


def _safe_log(x, mu):
    ax = np.abs(np.asarray(x, float))
    return np.log(np.where(ax > 0, ax, 1.0) / mu ** 2), ax > 0


def F_cw(x, mu, c):
    x = np.asarray(x, float); Lg, nz = _safe_log(x, mu)
    return np.where(nz, x * x * (Lg - c), 0.0)


def Fp_cw(x, mu, c):
    """f'(x); f'(0) = 0 (the limit)."""
    x = np.asarray(x, float); Lg, nz = _safe_log(x, mu)
    return np.where(nz, x * (2 * Lg - 2 * c + 1), 0.0)


def Fpp_cw(x, mu, c):
    """f''(x); at x = 0 (log-singular) returned as 0: such states are light and their pairs are excluded."""
    x = np.asarray(x, float); Lg, nz = _safe_log(x, mu)
    return np.where(nz, 2 * Lg - 2 * c + 3, 0.0)


def dk_second(M0, M1, M2, mu, c, drop=None):
    """d^2/db^2 Tr f(M0 + b M1 + b^2 M2) at b = 0, f(x) = x^2 (ln|x|/mu^2 - c) (Daleckii-Krein; Hermitian M).
    drop: boolean mask on M0's eigenvalues (sorted) of states whose f is not counted (pairs with both dropped are
    excluded; a dropped state still enters the mixed pairs)."""
    w, U = np.linalg.eigh(M0)
    A1 = U.conj().T @ M1 @ U; A2 = U.conj().T @ M2 @ U
    fp = Fp_cw(w, mu, c); fpp = Fpp_cw(w, mu, c)
    dw = w[:, None] - w[None, :]
    scale = max(1.0, float(np.abs(w).max()))
    deg = np.abs(dw) < 1e-10 * scale
    with np.errstate(divide='ignore', invalid='ignore'):
        Gm = (fp[:, None] - fp[None, :]) / dw
    Gm[deg] = (0.5 * (fpp[:, None] + fpp[None, :]))[deg]
    keep = np.ones(len(w), bool) if drop is None else ~drop
    t1 = 2 * np.sum((fp * np.real(np.diag(A2)))[keep])
    pair = np.ones_like(Gm, bool) if drop is None else ~(drop[:, None] & drop[None, :])
    t2 = float(np.sum((Gm * np.abs(A1) ** 2)[pair]))
    return float(t1 + t2)


class HeavyPlane:
    """the heavy one-loop potential W(a, b) on phi = v (a n + b r) at scale mu, GL-HS's convention: scalar mass^2
    v^2 V_4''(a n + b r) - lam_h v^2 on the 16 colour-singlet doublet fields (the tuning), projected on the heavy
    subspace fixed at (1, 0) (complement of the 9 Goldstones, n, r and the remaining zero modes of the tuned Hessian);
    vectors and fermions massive at (1, 0)."""

    def __init__(self, S, ix, PH, g, fam, v, lam_h, r, mu, ztol=1e-6):
        self.S, self.PH, self.v, self.mu, self.lam_h, self.r = S, PH, float(v), float(mu), float(lam_h), r
        C = S.C; n = S.nD5; self.n = n
        self.PD = np.zeros(C.n); self.PD[ix.DOUB] = 1.0
        Hvac = PH(1.0, 0.0) - lam_h * np.diag(self.PD)                    # per v^2
        G9 = goldstones(S)
        Lv = np.concatenate([G9, n[:, None], r[:, None]], axis=1)
        U, sv, _ = np.linalg.svd(Lv, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
        P = np.eye(C.n) - U @ U.T
        w, V = np.linalg.eigh(P @ Hvac @ P)
        keep = np.abs(w) > ztol
        self.Q = V[:, keep]; self.nzero = int((~keep).sum()); self.heavy_min = float(w[keep].min())
        # light subspace: the 11 projected-out directions plus the genuine zero modes of the tuned Hessian (the zero
        # eigenvectors of P Hvac P include the 11 projected-out directions; remove them before counting)
        Zc = V[:, (~keep)]; Zc = Zc - U @ (U.T @ Zc)
        Uz, sz, _ = np.linalg.svd(Zc, full_matrices=False); Zc = Uz[:, sz > 0.5]
        self.Lfull = np.concatenate([U, Zc], axis=1)
        self.n_genuine_zero = int(Zc.shape[1])
        gg = gdict(g); self.gg = gg
        self.MVn = C.mass2(n, gg); self.MVr = C.mass2(r, gg)
        self.MVnr = 0.5 * (C.mass2(n + r, gg) - self.MVn - self.MVr)
        wv, Vv = np.linalg.eigh(self.MVn); self.Qv = Vv[:, wv > 1e-8]          # GL-HS: massive iff > 1e-8 v^2
        self.MFn = []; self.MFr = []; self.Qf = []
        for cp in fam:
            Mn = sum(cp[k] * S.M.ys[k](n) for k in S.names); Mr = sum(cp[k] * S.M.ys[k](r) for k in S.names)
            self.MFn.append(Mn); self.MFr.append(Mr)
            A = Mn @ Mn.conj().T; wf, Uf = np.linalg.eigh(A)
            self.Qf.append(Uf[:, wf > 1e-8])                                   # GL-HS: heavy iff > 1e-8 v^2

    # ---- full potential at (a, b) (GL-HS's V1 with the plane Hessian), GeV^4
    def W(self, a, b):
        v, mu = self.v, self.mu
        Ms = v * v * (self.PH(a, b) - self.lam_h * np.diag(self.PD))
        ms = np.linalg.eigvalsh(self.Q.T @ Ms @ self.Q)
        MV = v * v * (a * a * self.MVn + b * b * self.MVr + 2 * a * b * self.MVnr)
        mv = np.linalg.eigvalsh(self.Qv.T @ MV @ self.Qv)
        mf = []
        for Mn, Mr, Qk in zip(self.MFn, self.MFr, self.Qf):
            MF = v * (a * Mn + b * Mr); A = MF @ MF.conj().T
            mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))
        return K64 * (part_cw(ms, 1.5, 1, mu) + part_cw(mv, 5 / 6, 3, mu) + part_cw(np.array(mf), 1.5, -2, mu))

    # ---- the b^2 coefficient w2(a) = (1/2) d^2 W / d b^2 at b = 0, exact (projected subspaces)
    def w2(self, a):
        v, mu = self.v, self.mu
        Q = self.Q
        M0 = Q.T @ (v * v * (a * a * self.PH.Hn - self.lam_h * np.diag(self.PD))) @ Q
        M1 = Q.T @ (2 * a * v * v * self.PH.Hnr) @ Q
        M2 = Q.T @ (v * v * self.PH.Hr) @ Q
        s_ = dk_second(M0, M1, M2, mu, 1.5)
        Qv = self.Qv
        V0 = Qv.T @ (v * v * a * a * self.MVn) @ Qv; V1 = Qv.T @ (2 * a * v * v * self.MVnr) @ Qv
        V2 = Qv.T @ (v * v * self.MVr) @ Qv
        v_ = dk_second(V0, V1, V2, mu, 5 / 6)
        f_ = 0.0
        for Mn, Mr, Qk in zip(self.MFn, self.MFr, self.Qf):
            if Qk.shape[1] == 0:
                continue
            A0 = v * v * a * a * (Mn @ Mn.conj().T); A1 = v * v * a * (Mn @ Mr.conj().T + Mr @ Mn.conj().T)
            A2 = v * v * (Mr @ Mr.conj().T)
            f_ += dk_second(Qk.conj().T @ A0 @ Qk, Qk.conj().T @ A1 @ Qk, Qk.conj().T @ A2 @ Qk, mu, 1.5)
        return 0.5 * K64 * (s_ + 3 * v_ - 2 * f_), dict(S=0.5 * K64 * s_, V=0.5 * K64 * 3 * v_, F=-0.5 * K64 * 2 * f_)

    # ---- the same with the full scalar space (heavy-light mixing kept; light-light pairs excluded)
    def w2_full(self, a, parts=False):
        v, mu = self.v, self.mu; N = self.S.C.n
        M0 = v * v * (a * a * self.PH.Hn - self.lam_h * np.diag(self.PD))
        M1 = 2 * a * v * v * self.PH.Hnr; M2 = v * v * self.PH.Hr
        w, U = np.linalg.eigh(M0)
        ov = np.sum((self.Lfull.T @ U) ** 2, axis=0)
        nl = self.Lfull.shape[1]
        drop = np.zeros(N, bool); drop[np.argsort(-ov)[:nl]] = True
        s_ = dk_second(M0, M1, M2, mu, 1.5, drop=drop)
        # vectors and fermions: full spaces, the massless-at-(1,0) states dropped as light
        V0 = v * v * a * a * self.MVn; V1 = 2 * a * v * v * self.MVnr; V2 = v * v * self.MVr
        wv = np.linalg.eigvalsh(V0); dv = np.abs(wv) < 1e-8 * v * v * a * a
        v_ = dk_second(V0, V1, V2, mu, 5 / 6, drop=dv)
        f_ = 0.0
        for Mn, Mr in zip(self.MFn, self.MFr):
            A0 = v * v * a * a * (Mn @ Mn.conj().T); A1 = v * v * a * (Mn @ Mr.conj().T + Mr @ Mn.conj().T)
            A2 = v * v * (Mr @ Mr.conj().T)
            wf = np.linalg.eigvalsh(A0); df = np.abs(wf) < 1e-8 * v * v * a * a
            if df.all():
                continue
            f_ += dk_second(A0, A1, A2, mu, 1.5, drop=df)
        tot = 0.5 * K64 * (s_ + 3 * v_ - 2 * f_)
        if parts:
            return tot, dict(S=0.5 * K64 * s_, V=0.5 * K64 * 3 * v_, F=-0.5 * K64 * 2 * f_)
        return tot

    def b_fit(self, a, ts=(0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)):
        vals = np.array([self.W(a, t) for t in ts])
        X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in ts])
        co, *_ = np.linalg.lstsq(X, vals, rcond=None)
        co2, *_ = np.linalg.lstsq(X[:-1], vals[:-1], rcond=None)
        return dict(w0=co[0], w2=co[1], w4=co[2], w4_spread=abs(co[2] - co2[2]))


def dK1_of(HP, v, steps=(4e-3, 2e-3, 1e-3, 5e-4), full=False):
    f = HP.w2_full if full else (lambda a: HP.w2(a)[0])
    D = {}
    for da in steps:
        D[da] = (f(1 + da) - f(1 - da)) / (2 * da) / (2 * v ** 4)
    s = sorted(steps)
    rich = (4 * D[s[0]] - D[s[1]]) / 3
    return rich, D


def stiffness_tuned(S, ix, c, v, lam_t, mu, B_ref):
    """the doublet part of the radial potential along a n, tuned (mass^2 mu_i a^2 v^2 - t, t = lam_t v^2; the four
    light-doublet states, mu_i = lam_t, dropped) minus untuned (mu_i a^2 v^2, all 16 kept). Returns Delta'(v) and
    Delta''(v) in the radial variable (per v^3, per v^2), the shifted stiffness B_t = B_ref + Delta''/(8 v^2)
    - 3 Delta'/(8 v^3) and the vacuum shift d ln v = -Delta'/(8 B_ref v^3)."""
    Vpp = np.tensordot(c, S.H_D5, axes=1)
    Dd = Vpp[np.ix_(ix.DOUB, ix.DOUB)]
    off = float(np.abs(Vpp[np.ix_(ix.DOUB, [i for i in range(S.C.n) if i not in set(ix.DOUB)])]).max())
    mu_i = np.linalg.eigvalsh(Dd)
    t = lam_t * v * v
    light = np.abs(mu_i - lam_t) < 1e-7 * max(1.0, abs(lam_t))
    d1 = d2 = 0.0
    for m, isl in zip(mu_i, light):
        xu = m * v * v
        du1 = Fp_cw(xu, mu, 1.5) * 2 * m * v * v
        du2 = Fpp_cw(xu, mu, 1.5) * (2 * m * v * v) ** 2 + Fp_cw(xu, mu, 1.5) * 2 * m * v * v
        if isl:
            d1 -= du1; d2 -= du2
        else:
            xt = m * v * v - t
            dt1 = Fp_cw(xt, mu, 1.5) * 2 * m * v * v
            dt2 = Fpp_cw(xt, mu, 1.5) * (2 * m * v * v) ** 2 + Fp_cw(xt, mu, 1.5) * 2 * m * v * v
            d1 += dt1 - du1; d2 += dt2 - du2
    d1 *= K64; d2 *= K64                                   # d/da, d^2/da^2 of Delta(a v) at a = 1 (GeV^4)
    Dp = d1 / v ** 4; Dpp = d2 / v ** 4                    # Delta'(v)/v^3 and Delta''(v)/v^2
    return dict(mu_doublet=mu_i.tolist(), n_light=int(light.sum()), off_block=off, Dp=Dp, Dpp=Dpp,
                B_t=B_ref + Dpp / 8 - 3 * Dp / 8, dB=Dpp / 8 - 3 * Dp / 8, dlnv=-Dp / (8 * B_ref),
                tuned_masses=sorted(set(np.round((mu_i[~light] - lam_t), 10).tolist())))


def tree_exchange(S, PH, lam_h, r, PD, ztol=1e-6):
    """-1/2 J^T H^-1 J over the heavy scalars (Goldstones, n, r and the zero modes of the tuned Hessian excluded),
    J = V_4'''(n)[r, r, .] = 2 H(n, r) r; SM normalisation (x 4 included)."""
    n = S.nD5
    J = 2.0 * PH.Hnr @ r
    Hh = PH.Hn - lam_h * np.diag(PD)
    G9 = goldstones(S)
    Lv = np.concatenate([G9, n[:, None], r[:, None]], axis=1)
    U, sv, _ = np.linalg.svd(Lv, full_matrices=False); U = U[:, sv > 1e-9 * sv.max()]
    P = np.eye(S.C.n) - U @ U.T
    w, V = np.linalg.eigh(P @ Hh @ P)
    Q = V[:, np.abs(w) > ztol]
    Jh = Q.T @ J; Hq = Q.T @ Hh @ Q
    return float(-0.5 * Jh @ np.linalg.solve(Hq, Jh)), float(J @ n), float(np.linalg.norm(J))


def evaluate(S, ix, be, st, Lb, y, s, sig, bdict, lN=1e4, logf=log, item2=True, rtol=1e-11, keep=False):
    t0 = time.time()
    su = up_run(S, st, y, s, 1.05 * Lb)
    assert not su.blew and su.status == 0, 'up-run not admissible'
    c0 = lN * S.cN.copy(); c0[NN:] = 0.0
    for k, val in bdict.items():
        c0[int(k)] = float(val)
    sd = down_run(be, su, c0, Lb, st['mend'], rtol=rtol)
    assert sd.status == 0
    tm = math.log(st['mend'])
    c_m = sd.sol(tm)
    out = dict(nfev=int(sd.nfev), t_run=round(time.time() - t0, 1), cmax_charged=float(np.abs(c_m[NN:]).max()))
    Vpp = np.tensordot(c_m, S.H_D5, axes=1)
    Mu, Md, E, hud = light_block(Vpp, ix)
    lf = light_fit(Mu, Md, E, sig, st.get('yt', YT))
    out.update(y_fit=lf['y'], s_fit=lf['s'], fp_res=abs(lf['y'] - y) + abs(lf['s'] - s), RG=lf['RG'], tb=lf['tb'],
               Enorm=lf['Enorm'], E=np.real(E).tolist(), E_imag=float(np.abs(np.imag(E)).max()),
               Mu=np.real(Mu).tolist(), Md=np.real(Md).tolist(), herm_ud=hud, lam_h=lf['lam_h'],
               M4_eig=lf['eig'].tolist(), u=lf['u'].tolist(), d=lf['d'].tolist(), phi_u=float(lf['u'][0] ** 2))
    r = real_dir(lf['h'], ix)
    pc = plane_coefs(S, c_m, r)
    out.update(Lam_h=pc['Lam'], K=pc['K'], lD=pc['lD'], odd=(pc['a3b'], pc['ab3']), plane_res=pc['res'],
               K_over_lamh2=pc['K'] / (lf['lam_h'] / 2))
    gw = gw_point(S, sd, su, S.vD5)
    out.update(mu_star=gw['mu'], A=gw['A'], B=gw['B'], Bparts=gw['parts'], v=gw.get('v'), MWR=gw.get('MWR'),
               MWR_over_mR=(gw['MWR'] / MR if gw.get('MWR') else None))
    v = gw['v']
    g_m, fam_m = su.unpack(su.sol(tm))
    A_m, B_m, _ = cw_AB_own(S, c_m, g_m, fam_m)
    out['B_at_mR_untuned_cwAB'] = B_m
    PH = PlaneH(S, c_m, r)
    PD = np.zeros(S.C.n); PD[ix.DOUB] = 1.0
    dl_mf, Jn, Jnorm = tree_exchange(S, PH, lf['lam_h'], r, PD)
    HP = HeavyPlane(S, ix, PH, g_m, fam_m, v, lf['lam_h'], r, st['mend'])
    bf = HP.b_fit(1.0)
    dl_1loop = 4 * bf['w4'] / v ** 4
    K = pc['K']; Lh = pc['Lam']; B = gw['B']
    two = 4 * (Lh - K * K / (4 * B))
    lam0 = two + dl_mf + dl_1loop
    Mh0, lMt0 = Mh_of(lam0, st['mend'])
    out.update(dl_mf=dl_mf, J_dot_n=Jn, two_field=two, dl_1loop=dl_1loop, dl_1loop_spread=4 * bf['w4_spread'] / v ** 4,
               heavy_min=HP.heavy_min, nzero=HP.nzero, lam_GLHS=lam0, Mh_GLHS=Mh0,
               stab_GLHS=(stability(lMt0, st['mend']) if Mh0 is not None else None))
    logf(f'  record pieces: lam_h {lf["lam_h"]:.10f} tb {lf["tb"]:.8f} |E| {lf["Enorm"]:.8f} RG {lf["RG"]:+.2e} '
         f'fp_res {out["fp_res"]:.2e}; Lam_h {Lh:.8f} K {K:.8f} (K/(lam_h/2) {out["K_over_lamh2"]:.10f}) lD {pc["lD"]:+.6f}; '
         f'B {B:.8f} mu* {gw["mu"]:.6e} v {v:.6e} MWR/mR {out["MWR_over_mR"]:.6f}; dl_mf {dl_mf:+.3e} dl_1loop '
         f'{dl_1loop:+.6f}; lambda {lam0:+.6f} M_h {Mh0}  ({out["t_run"]} s run, nfev {out["nfev"]})')
    if not item2:
        if keep:
            out['_keep'] = dict(c_m=c_m, sd=sd, su=su, r=r, PH=PH, HP=HP, gw=gw, lf=lf)
        return out
    # ---------------- item 2 (a): the one-loop cubic dK1
    w2_dk, parts = HP.w2(1.0)
    out['w2_check'] = dict(dk=w2_dk / v ** 4, fit=bf['w2'] / v ** 4, parts={k: x / v ** 4 for k, x in parts.items()})
    dK1, Dsteps = dK1_of(HP, v)
    dK1f, Dstepsf = dK1_of(HP, v, full=True)
    # the fit route (GL-T's cubic_1loop construction) with small steps, as a cross-check
    fitD = {}
    for da in (2e-3, 1e-3):
        fitD[da] = (HP.b_fit(1 + da)['w2'] - HP.b_fit(1 - da)['w2']) / (2 * da) / (2 * v ** 4)
    dK1_fit = (4 * fitD[1e-3] - fitD[2e-3]) / 3
    out.update(dK1=dK1, dK1_steps=Dsteps, dK1_full=dK1f, dK1_full_steps=Dstepsf, dK1_fit=dK1_fit, dK1_fit_steps=fitD,
               dK1_over_K=dK1 / K)
    # ---------------- item 2 (b): the stiffness with the tuned spectrum
    stR = stiffness_tuned(S, ix, c_m, v, lf['lam_h'], st['mend'], B)
    c_e = gw['c']
    Vpe = np.tensordot(c_e, S.H_D5, axes=1)
    Mue, Mde, Ee, _ = light_block(Vpe, ix)
    lfe = light_fit(Mue, Mde, Ee, sig)
    stE = stiffness_tuned(S, ix, c_e, v, lfe['lam_h'], gw['mu'], B)
    out.update(stiff_mR=stR, stiff_mustar=stE, lam_h_mustar=lfe['lam_h'])
    # ---------------- corrected matching
    var = {}
    for tag, dk, Bx in (('GLHS', 0.0, B), ('a', dK1, B), ('b', 0.0, stR['B_t']), ('ab', dK1, stR['B_t']),
                        ('ab_mustar', dK1, stE['B_t']), ('ab_full', dK1f, stR['B_t'])):
        lam = 4 * (Lh - (K + dk) ** 2 / (4 * Bx)) + dl_mf + dl_1loop
        Mh, lMt = Mh_of(lam, st['mend'])
        var[tag] = dict(lam=lam, Mh=Mh, stab=(stability(lMt, st['mend']) if Mh is not None else None), B=Bx, dK1=dk)
    # strict first-order truncation in the relative corrections dK1/K and dB/B
    lam_s = 4 * Lh - K * K / B * (1 + 2 * dK1 / K - stR['dB'] / B) + dl_mf + dl_1loop
    Mh_s, lMt_s = Mh_of(lam_s, st['mend'])
    var['ab_strict'] = dict(lam=lam_s, Mh=Mh_s, stab=(stability(lMt_s, st['mend']) if Mh_s is not None else None))
    out['variants'] = var
    logf(f'  item 2: dK1 {dK1:+.7f} ({dK1 / K:+.4f} K; steps {[round(x, 9) for x in Dsteps.values()]}), full {dK1f:+.7f}, '
         f'fit {dK1_fit:+.7f}; w2 dk {w2_dk / v ** 4:+.6e} fit {bf["w2"] / v ** 4:+.6e}')
    logf(f'  item 2: B {B:.6f} -> tuned (m_R) {stR["B_t"]:.6f} (dB {stR["dB"]:+.3e}; dln v {stR["dlnv"]:+.2e}), '
         f'(mu*) {stE["B_t"]:.6f}; B(m_R) untuned cw_AB {B_m:.6f}; light states {stR["n_light"]}, off-block {stR["off_block"]:.1e}')
    for k, x in var.items():
        logf(f'    {k:10s} lambda {x["lam"]:+.6f}  M_h {x["Mh"]}  '
             f'{"" if x["stab"] is None else ("stable" if x["stab"]["stable"] else ("long-lived" if x["stab"]["long_lived"] else "short-lived"))}')
    if keep:
        out['_keep'] = dict(c_m=c_m, sd=sd, su=su, r=r, PH=PH, HP=HP, gw=gw, lf=lf)
    return out
