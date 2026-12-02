"""Test GL-JN, engine side (machinery; rules and labels are in ../working/GLJN_PROTOCOL.txt).

GL-HE's engine (glhe/glhe_lib.py and what it imports) is used read-only: imported, never edited; module attributes
are set in this process only (glhe_lib.ST, one new key per Majorana setting in gls_rg.PATS).
What is added here:
- set_majorana: three unequal Majorana couplings (f1, f2, f3) at m_R as a new pattern key (the engine multiplies
  Setting.fm by PATS[pat][i], family by family; nothing else reads the pattern);
- majorana: the heavy-neutrino masses at D5, family by family, from the engine's own Yukawa matrices at the GW point;
- left_levels: Delta_L's tree levels at D5 (as GL-J0's gj_lib.run);
- order_check: GL-S's flat_first multistart (16 random starts) AND the local-minimum check of Test B1T's referee
  (L-BFGS from D5 with small kicks at the GW coefficients; spherical Hessian at D5);
- dk1: the one-loop dilaton-h^2 cubic. Plane, Wplane, b_coefs, cubic_1loop and the correction formula are copied
  verbatim from GL/working/main_checks/check_dk1_other_session.py
  (sha256 recorded in the protocol; there "GL-T's refereed Plane, Wplane, b_coefs and cubic_1loop, copied verbatim");
- iv_full: (iv) with the coloured holomorphic block (same file, its last section, copied);
- typeII: the Delta_L tadpole that the computed quartic induces at D5 + light Higgs, and the rephasing-invariant
  ratio rho = M_L M_R / m_D^2 of the third family from the engine's own Yukawa matrices;
- record: all of the above at one (boundary, y, s); solve: GL-HE's amplitude solve (glhe_run.solve_dir, copied)."""
import sys, math, json, time, pathlib
sys.dont_write_bytecode = True
import numpy as np
import gljn_common as CM
import glhe_lib as HE                     # GL-HE (read-only); the worker has put glhe/ on sys.path

RL = HE.RL; G = HE.G; L = HE.L; gr = HE.gr
K64 = 1 / (64 * math.pi * math.pi)
MR = HE.MR
NU_L, NU_R = 6, 14                        # nu and nu^c in the 16 = psi_L (4 x 2) + psi^c (4 x 2): colour 3, isospin 0
_A = {}


# --------------------------------------------------------------------------------------------- point A and settings
def point_A(R):
    """GL-HE's point A: L1 idx 134 + the four PQ-charged couplings; A's (y, s); the direction b_R6 and amplitude."""
    if 'A' not in _A:
        A = json.load(open(CM.GLMF / 'glhe' / 'out' / 'A.json'))
        b = np.zeros(HE.KTOT - HE.NN)
        for k, v in A['b_nonzero'].items():
            b[int(k) - HE.NN] = v
        _A['A'] = dict(A=A, b=b, y=A['y'], s=A['s'], sig=A['sig'], a=A['a'], bhat=np.array(A['b_R6']),
                       p=dict(HE.P134))
    d = dict(_A['A'])
    d['c0'] = HE.c0_L1(R, d['p'], d['b'])
    return d


def set_majorana(f):
    """the engine's Majorana setting: three couplings (f1, f2, f3) at the matching scale m_R (GL-HS's Setting with a
    new pattern key). Returns the Setting; glhe_lib.ST is set to it (this process only)."""
    f = tuple(float(x) for x in f)
    fm = max(f)
    assert fm > 0 and min(f) >= 0
    pat = 'JN(' + ','.join('%.17g' % x for x in f) + ')'
    gr.PATS[pat] = tuple(x / fm for x in f)
    st = G.Setting(fm, pat)
    HE.ST = st
    return st


def restore_setting():
    HE.ST = G.Setting(0.4, 'D')
    HE.LB = CM.LB_A
    return HE.ST


def set_Lb(Lb):
    """the engine's Lambda_b (glhe_lib.LB, read by evaluate and full_record at call time; this process only)."""
    HE.LB = float(Lb)
    return HE.LB


# --------------------------------------------------------------------------------------------- read-outs at D5
def majorana(R, gw):
    """heavy-neutrino masses at D5 from the engine's own matrices: M_i = largest singular value of
    f_i(mu_e) M_f(v n_D5); also f_i(mu_e) and the ratio M_i / (f_i v / sqrt2)."""
    S = R.S
    Mf = S.M.ys['f'](gw['v'] * S.nD5)
    sv = np.linalg.svd(Mf, compute_uv=False)
    f_e = [float(cp['f']) for cp in gw['fam']]
    Mi = [float(fi * sv[0]) for fi in f_e]
    return dict(f_mu_e=f_e, M=Mi, sv_unit=float(sv[0] / gw['v']), rank=int((sv > 1e-9 * sv[0]).sum()),
                entry=[int(x) for x in np.unravel_index(int(np.argmax(np.abs(Mf))), Mf.shape)],
                y_mu_e=float(gw['fam'][2]['y']), s_mu_e=float(gw['fam'][2]['s']),
                gR_mu_e=float(gw['g']['R']), MWR_over_gRv=float(gw['MWR'] / (gw['g']['R'] * gw['v'])))


def clusters(w, tol=1e-6):
    out = []
    for x in w:
        if out and abs(x - out[-1][0]) <= tol * max(1.0, abs(x)):
            out[-1][1] += 1
        else:
            out.append([float(x), 1])
    return [(a, n) for a, n in out]


def left_levels(R, gw):
    """Delta_L's tree-level masses at D5 at the GW scale (per v^2), as GL-J0's gj_lib.run."""
    S = R.S; C = S.C
    sl = slice(C.off['L'], C.off['L'] + 2 * C.nc['L'])
    Vpp = np.tensordot(np.asarray(gw['c_e']), S.H_D5, axes=1)
    VL = Vpp[sl, sl]; w = np.linalg.eigvalsh(0.5 * (VL + VL.T))
    cl = clusters(w)
    vm = gw['v'] / gw['MWR']
    return dict(levels=cl, M_over_MWR=[(math.sqrt(a) * vm if a > 0 else -math.sqrt(-a) * vm, n) for a, n in cl],
                six=float(cl[0][0]) if cl[0][1] == 6 else None,
                six_M_over_MWR=(math.sqrt(cl[0][0]) * vm if (cl[0][1] == 6 and cl[0][0] > 0) else None))


def order_check(R, ce, nrand=16, seed=77, kseed=31337, kick=1e-2, nkick=2):
    """ORDER (GL-S flat_first, nrand random + special + Sigma starts) and the local-minimum check at the same
    coefficients: L-BFGS (gtol 1e-10) from D5 with Gaussian kicks of relative size kick in: all fields, Delta_R,
    Delta_L, Phi, Sigma (nkick each); D5 is a local minimum iff no kicked start ends below V(D5) - 1e-9 and the
    spherical Hessian at D5 has no eigenvalue below -1e-9."""
    S = R.S; C = S.C; n = S.nD5
    t0 = time.time()
    ce = np.asarray(ce)
    ff, fv = gr.flat_first(S, ce, nrand=nrand, seed=seed)
    vD5 = float(fv.val_grad(n[None, :])[0][0])
    rng = np.random.default_rng(kseed)
    blk = {'all': np.arange(C.n)}
    for nm in ('R', 'L', 'P', 'S'):
        blk[nm] = np.arange(C.off[nm], C.off[nm] + 2 * C.nc[nm])
    starts = []; tags = []
    for nm, idx in blk.items():
        for j in range(nkick):
            k = np.zeros(C.n); k[idx] = rng.normal(size=len(idx)); k -= (k @ n) * n
            starts.append(n + kick * k / np.linalg.norm(k)); tags.append(nm)
    kicks = []
    for st_, tg in zip(starts, tags):
        v, x = gr.sphere_min_lbfgs(fv, np.array([st_]), gtol=1e-10, ftol=1e-15)[0]
        info = gr.orbit_info_S(S, x)
        kicks.append(dict(block=tg, value=float(v), isD5=bool(gr.is_D5_S(info)), normR=info['normR'],
                          normL=info['normL'], normP=info['normP'], normS=info['normS'], rankR=info['rankR'],
                          stab=info['stab']))
    sph = S.sph_hess_min(ce)
    kmin = min(k['value'] for k in kicks)
    local_min = bool(kmin >= vD5 - 1e-9 and sph >= -1e-9)
    info = {k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in ff['info'].items()
            if isinstance(v, (int, float, np.floating, str, bool))}
    return dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'], nstarts=ff['nstarts'], info=info,
                V_D5=vD5, kicks=kicks, kick_min=float(kmin), kick_all_D5=bool(all(k['isD5'] for k in kicks)),
                sph_hess_min=float(sph), local_min=local_min, sec=round(time.time() - t0, 1))


# --------------------------------------------------------------- dK1: copied verbatim from check_dk1_other_session.py
def gdict(g):
    return {0: g['4'], 1: g['L'], 2: g['R']}


class Plane:
    def __init__(self, hs, c, r):
        S = hs.S; B = S.M.B
        self.n = S.nD5; self.r = np.asarray(r, float)
        self.Hn = np.tensordot(c, S.H_D5, axes=1)
        self.Hr = np.tensordot(c, np.array(B.hess(self.r)), axes=1)
        Hs = np.tensordot(c, np.array(B.hess(self.n + self.r)), axes=1)
        self.Hnr = 0.5 * (Hs - self.Hn - self.Hr)

    def hess(self, a, b):
        return a * a * self.Hn + b * b * self.Hr + 2 * a * b * self.Hnr


class Wplane:
    def __init__(self, hs, plane, g, fam, v, mu2, lam_h, Em, mu, r):
        S = hs.S; C = hs.C; H = hs.H; n = S.nD5
        self.hs, self.plane, self.v, self.mu = hs, plane, float(v), float(mu)
        self.gg = gdict(g); self.fam = fam; self.r = np.asarray(r, float); self.n = n
        self.E1 = hs.E_hess(Em)
        PD = np.zeros(C.n); PD[H.DOUB] = 1.0
        self.shift = -2.0 * mu2 * (1.0 - PD) - lam_h * v * v * PD
        self.Q = H.heavy_basis(self.Ms(1.0, 0.0) / (v * v), self.r)
        MV0 = C.mass2(v * n, self.gg); wv, Vv = np.linalg.eigh(MV0); self.Qv = Vv[:, wv > 1e-8 * v * v]
        self.Qf = []
        for cp in fam:
            MF = sum(cp[k] * S.M.ys[k](v * n) for k in S.names); A = MF @ MF.conj().T
            w, U = np.linalg.eigh(A); self.Qf.append(U[:, w > 1e-8 * v * v])
        self.heavy_min = float(np.linalg.eigvalsh(self.Q.T @ self.Ms(1.0, 0.0) @ self.Q).min() / (v * v))

    def Ms(self, a, b):
        v = self.v
        M = v * v * (self.plane.hess(a, b) + a * a * self.E1)
        M[np.diag_indices_from(M)] += self.shift
        return M

    def __call__(self, a, b):
        S = self.hs.S; C = self.hs.C; v = self.v; mu = self.mu
        phi = v * (a * self.n + b * self.r)
        ms = np.linalg.eigvalsh(self.Q.T @ self.Ms(a, b) @ self.Q)
        mv = np.linalg.eigvalsh(self.Qv.T @ C.mass2(phi, self.gg) @ self.Qv)
        mf = []
        for cp, Qk in zip(self.fam, self.Qf):
            MF = sum(cp[k] * S.M.ys[k](phi) for k in S.names); A = MF @ MF.conj().T
            mf += list(np.linalg.eigvalsh(Qk.conj().T @ A @ Qk))

        def part(m2, cst, mult):
            m2 = m2[np.abs(m2) > 1e-30]
            return mult * np.sum(m2 ** 2 * (np.log(np.abs(m2) / mu ** 2) - cst))
        return K64 * (part(ms, 1.5, 1) + part(mv, 5 / 6, 3) + part(np.array(mf), 1.5, -2))


TS = (0.01, 0.015, 0.02, 0.025, 0.03, 0.035, 0.04)


def b_coefs(Wf, a, ts=TS):
    vals = {t: Wf(a, t) for t in ts}

    def fit(tt):
        X = np.array([[1, t ** 2, t ** 4, t ** 6] for t in tt]); yv = np.array([vals[t] for t in tt])
        co, *_ = np.linalg.lstsq(X, yv, rcond=None)
        return co
    c1 = fit(ts); c2 = fit(ts[:-1])
    return float(c1[1]), float(c1[2]), float(abs(c1[2] - c2[2]))


def cubic_1loop(Wf, v, d=(0.01, 0.02)):
    D = []
    for da in d:
        wp, _, _ = b_coefs(Wf, 1 + da); wm, _, _ = b_coefs(Wf, 1 - da)
        D.append((wp - wm) / (2 * da))
    DR = (4 * D[0] - D[1]) / 3
    return float(DR / (2 * v ** 4)), float(abs(D[0] - DR) / (2 * v ** 4))


DK1_STEPS = (1e-3, 2e-3)                  # the check's last (finest) step pair; its quoted value


def dk1(R, r, lf, lam, Kp, st):
    """the dK1 correction as the check does it: lam = the uncorrected lambda(m_R) of the matching, Kp the plane K."""
    hs = R.hs; H = R.H
    c_m = np.asarray(r['c_m']); gw = r['gw']; Bgw = gw['B']; v = gw['v']
    rdir = H.real_dir(lf['h'].astype(complex))
    g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
    pl = Plane(hs, c_m, rdir)
    Wf = Wplane(hs, pl, g_m, fam_m, v, 0.0, lf['lam_h'], np.zeros((2, 2)), st.mend, rdir)
    w2, w4, sp2 = b_coefs(Wf, 1.0)
    d1, dsp = cubic_1loop(Wf, v, d=DK1_STEPS)
    dlc = -(2 * Kp * d1 + d1 * d1) / Bgw
    Mc, lMc = G.Mh_of_at(lam + dlc, st.mend)
    stb = G.stability_at(lMc, st.mend) if Mc is not None else None
    return dict(dK1=d1, dK1_over_K=d1 / Kp, spread=dsp, dl_cubic=dlc, lam_dK1=lam + dlc, Mh_dK1=Mc,
                four_w4=4 * w4 / v ** 4, heavy_min=Wf.heavy_min, stability=stb,
                long_lived=None if stb is None else bool(stb['stable'] or stb['long_lived']))


def iv_full(R, gw, iv):
    """(iv) with the coloured holomorphic block: the lowest eigenvalue of the real Hessian on the full real span of the
    coloured sectors (copied from the check's last section); iv = GL-HS's iv_at record at the same coefficients."""
    hs = R.hs; H = R.H; S = R.S
    ce = np.asarray(gw['c_e'])
    Hreal = np.tensordot(ce, S.H_D5, axes=1)
    vecs = []
    for nm in ('LQ1_a0', 'LQ1_a1', 'LQ2_a0', 'LQ2_a1', 'oct_a0', 'oct_a1'):
        Q = S.sec[nm]
        for kk in range(Q.shape[1]):
            vecs.append(H.zdir(Q[:, kk])); vecs.append(H.zdir(1j * Q[:, kk]))
    Us, sv, _ = np.linalg.svd(np.array(vecs).T, full_matrices=False)
    Qr = Us[:, sv > 1e-10 * sv.max()]
    wr, Ur = np.linalg.eigh(Qr.T @ Hreal @ Qr)
    emin = Qr @ Ur[:, 0]
    vr = gw['v'] / gw['mu_e']; phi0 = vr * H.n; hh = 0.02 * vr
    fun = lambda p: G.V1_full(hs, p, ce, gw['g'], gw['fam'], 1.0)
    dcol = G.d2(fun, phi0, emin, hh) / vr ** 2
    return dict(dim=int(Qr.shape[1]), lam_col_full=float(wr[0]), diff_to_hermitian=float(wr[0] - iv['lam_col']),
                tree=float(wr[0] - iv['lam_light']), dcol=float(dcol),
                CW=float((wr[0] + dcol) - (iv['lam_light'] + iv['dlight'])))


# --------------------------------------------------------------------------------------------- the type-II coefficient
def typeII(R, c, fam3, rdir, mu, Lb=None):
    """At the coefficients c (scale mu) and phi = v (n_D5 + t r + d): the Delta_L tadpole T_L t^2 (exact second
    difference of the gradient of the quartic polynomial) and its minimum d = -H_L^-1 T_L t^2; then, from the engine's
    Yukawa matrices of the third family (couplings fam3 at mu), the rephasing-invariant ratio
    rho = M_L M_R / m_D^2 (M_L = nu nu entry from d, M_R = nu^c nu^c entry from n_D5, m_D = nu nu^c entry from r).
    The record's P_F formula (Test BAU-S) reads rho = -c_coef f^4 / lambda_L for one family (vt > 0 for c_coef > 0:
    type II adds to type I); so c_eng = -rho lambda_L / f^4 is compared with the leading log
    c_LL = ln(Lb^2 / mu^2) / (32 pi^2)."""
    S = R.S; C = S.C; B = S.M.B; n = S.nD5
    Lb = HE.LB if Lb is None else Lb
    c = np.asarray(c)
    sl = slice(C.off['L'], C.off['L'] + 2 * C.nc['L'])
    grad = lambda p: c @ np.array(B.grad(p))
    eps = 0.05
    g0 = grad(n); gp = grad(n + eps * rdir); gm_ = grad(n - eps * rdir)
    TL = (0.5 * (gp + gm_) - g0)[sl] / eps ** 2
    HL = np.tensordot(c, S.H_D5, axes=1)[sl, sl]; HL = 0.5 * (HL + HL.T)
    w, U = np.linalg.eigh(HL)
    d_L = -np.linalg.solve(HL, TL)
    six = U[:, :6]
    share6 = float(np.linalg.norm(six.T @ TL) ** 2 / max(np.linalg.norm(TL) ** 2, 1e-300))
    d = np.zeros(C.n); d[sl] = d_L
    f, y, s = fam3['f'], fam3['y'], fam3['s']
    ys = S.M.ys
    MR_ = f * ys['f'](n)[NU_R, NU_R]
    ML_mat = f * ys['f'](d)
    ML = ML_mat[NU_L, NU_L]
    mD = (y * ys['y'](rdir) + s * ys['s'](rdir))[NU_L, NU_R]
    rho = ML * MR_ / mD ** 2
    lamL = float(w[0])
    c_eng = -rho * lamL / f ** 4
    c_LL = math.log(Lb ** 2 / mu ** 2) / (32 * math.pi ** 2)
    dadd = 1 / (32 * math.pi ** 2)
    # the parity-symmetric direction of the tadpole: overlap of d with D5_L (the Delta_L image of n_D5)
    eL = S.sp['D5_L']
    return dict(mu=float(mu), TL_norm=float(np.linalg.norm(TL)), g0_L=float(np.abs(g0[sl]).max()), share_six=share6,
                lamL_six=lamL, d_norm=float(np.linalg.norm(d_L)), d_on_D5L=float(d @ eL),
                d_off_D5L=float(np.linalg.norm(d - (d @ eL) * eL)),
                ML_offdiag=float(np.abs(ML_mat[:8, :8]).sum() - abs(ML)), MR=[MR_.real, MR_.imag],
                ML=[ML.real, ML.imag], mD=[mD.real, mD.imag], rho=[rho.real, rho.imag],
                c_eng=[c_eng.real, c_eng.imag], c_LL=c_LL, ratio=float(c_eng.real / c_LL) if c_LL != 0 else None,
                PF_band=[c_LL / 2 - dadd, 2 * c_LL + dadd], f=float(f), y=float(y), s=float(s))


# --------------------------------------------------------------------------------------------- one full record
def record(R, c0, sig, y, s, nrand=16, do_order=True, do_dk1=True, do_iv=True, do_t2=True, log=None):
    """GL-HE's full_record (its own ORDER switched off) + ORDER with 16 random starts and the local-minimum check +
    dK1 + (iv) with the holomorphic coloured block + Majorana masses + Delta_L levels + the type-II coefficient;
    and the flags N1-N4 of the protocol."""
    t0 = time.time(); st = HE.ST
    base = HE.full_record(R, c0, sig, y, s, 'gljn', do_order=False, do_iv=do_iv)
    out = dict(setting=dict(fm=st.fm, pat=st.pat, f=[st.fm * x for x in gr.PATS[st.pat]]), y=y, s=s, sig=sig,
               Lb=float(HE.LB))
    if not base.get('adm', True):
        out.update(adm=False, N1=False, N2=False, N3=False, N4=False)
        return out
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    lf = HE.light_fit(r['Mu'], r['Md'], r['E'], sig)
    gw = r['gw']; gw_ok = bool(gw['B'] > 0 and gw['MWR'] is not None)
    out.update(adm=True, base=base, gw_ok=gw_ok, conv=gw['conv'], MWR_over_mR=base.get('MWR_over_mR'),
               yuk=dict(y_fit=lf['y'], s_fit=lf['s'], dy=lf['y'] - y, ds=lf['s'] - s, RG=lf['RG'], tb=lf['tb'],
                        u=lf['u'], d=lf['d'], Enorm=lf['Enorm'], lam_h=lf['lam_h'],
                        ynu_light=float(math.cos(math.atan(lf['tb'])) * (y * lf['u'][0] + HE.KL * s * lf['u'][1])),
                        yt_light=float(math.cos(math.atan(lf['tb'])) * (y * lf['u'][0] + HE.KQ * s * lf['u'][1]))))
    mt = base.get('match', {})
    if gw_ok:
        out['majorana'] = majorana(R, gw)
        out['L_levels'] = left_levels(R, gw)
        if log:
            log(f"   GW {gw['conv']} MWR/mR {out['MWR_over_mR']:.6f} B {gw['B']:.6e} v {gw['v']:.6e} S3 {base['S3']} "
                f"RG {lf['RG']:+.3e} Mh {mt.get('Mh')} lam {mt.get('lam_mR')}")
        if do_order:
            out['order'] = order_check(R, gw['c_e'], nrand=nrand)
            if log:
                o = out['order']
                log(f"   ORDER isD5 {o['isD5']} minV {o['minV']:+.3e} | kicks min {o['kick_min']:+.3e} allD5 "
                    f"{o['kick_all_D5']} sphHess {o['sph_hess_min']:+.4e} local_min {o['local_min']} [{o['sec']} s]")
        if do_dk1 and mt.get('lam_mR') is not None:
            out['dk1'] = dk1(R, r, lf, mt['lam_mR'], mt['K'], st)
            if log:
                log(f"   dK1 {out['dk1']['dK1']:+.6e} ({out['dk1']['dK1_over_K']:+.4f} K) Mh_dK1 {out['dk1']['Mh_dK1']} "
                    f"long-lived {out['dk1']['long_lived']}")
        if do_iv and isinstance(base.get('iv'), dict) and 'lam_col' in base['iv']:
            out['iv_full'] = iv_full(R, gw, base['iv'])
        if do_t2:
            rdir = R.H.real_dir(lf['h'].astype(complex))
            g_m, fam_m = R.hs.unpack(r['su'].sol(math.log(st.mend)))
            try:
                out['typeII'] = dict(at_mR=typeII(R, r['c_m'], fam_m[2], rdir, st.mend),
                                     at_mu_e=typeII(R, gw['c_e'], gw['fam'][2], rdir, gw['mu_e']))
            except Exception as e:                       # reported, never decisive by itself
                out['typeII'] = dict(error=repr(e))
    # ---- flags (protocol s.2)
    out['N1'] = bool(gw_ok and base.get('band', False))
    o = out.get('order')
    out['N2_order'] = bool(o is not None and o['isD5'] and o['minV'] >= -1e-9 and base.get('Lh_min', -1) > 0)
    out['N2_localmin'] = bool(o is not None and o['local_min'])
    out['N2'] = bool(out['N2_order'] and out['N2_localmin'])
    d = out.get('dk1')
    out['Mh'] = mt.get('Mh'); out['Mh_dK1'] = None if d is None else d['Mh_dK1']
    out['N3_selfcons'] = bool(base.get('S3', False))
    out['N3_window'] = bool(d is not None and d['Mh_dK1'] is not None
                            and CM.MH_WINDOW[0] <= d['Mh_dK1'] <= CM.MH_WINDOW[1])
    out['N3_longlived'] = bool(d is not None and d['long_lived'])
    out['N3'] = bool(out['N3_selfcons'] and out['N3_window'] and out['N3_longlived'])
    ivf = out.get('iv_full')
    out['N4'] = bool(ivf is not None and ivf['CW'] > 0)
    out['sec'] = round(time.time() - t0, 1)
    return out


def summary(rec):
    if not rec.get('adm'):
        return 'INADMISSIBLE (up-run or runaway)'
    o = rec.get('order') or {}; d = rec.get('dk1') or {}; ivf = rec.get('iv_full') or {}; m = rec.get('majorana') or {}
    lv = rec.get('L_levels') or {}
    return (f"k {rec.get('MWR_over_mR')} conv {rec.get('conv')} | N1 {rec['N1']} N2 {rec['N2']} (order "
            f"{rec['N2_order']}, local min {rec['N2_localmin']}; minV {o.get('minV')}, kick min {o.get('kick_min')}, "
            f"sph {o.get('sph_hess_min')}) N3 {rec['N3']} (S3 {rec['N3_selfcons']}, RG {rec['yuk']['RG']:+.3e}, M_h "
            f"{rec.get('Mh')}, with dK1 {rec.get('Mh_dK1')}, long-lived {d.get('long_lived')}) N4 {rec['N4']} "
            f"((iv) CW full {ivf.get('CW')}) | M_i {m.get('M')} f(mu_e) {m.get('f_mu_e')} | M_DeltaL/M_WR "
            f"{lv.get('six_M_over_MWR')} | y {rec['y']:.6f} s {rec['s']:.6f} tb {rec['yuk']['tb']:.4f}")


# --------------------------------------------------------------------------------------------- GL-HE's amplitude solve
def solve(R, p, bhat, sig, a_c, y0, s0, log=None):
    """GL-HE's solve_dir without the record (glhe_run.solve_dir, copied): the amplitude a of b = a bhat with RG = 0 on
    the fixed point (y, s); brackets [0.7, 1.3] a_c, then [0.4, 1.8] a_c (GL-HE's stage C). Returns dict(a, y, s, c0)
    or dict(fail)."""
    last = None
    for lo, hi in ((0.7, 1.3), (0.4, 1.8)):
        try:
            a, ys = HE.solve_amp(R, p, bhat, sig, lo * a_c, hi * a_c, y0, s0, log=log)
        except ValueError as e:
            last = dict(fail=str(e), bracket=(lo, hi)); continue
        if a is None:
            last = dict(fail='nobracket', info=ys, bracket=(lo, hi)); continue
        c0 = HE.c0_L1(R, p, a * bhat)
        lf, r = HE.fixed_point(R, c0, sig, *ys, tol=1e-11)
        if lf is None:
            last = dict(fail='fp-final ' + str(r), a=a, bracket=(lo, hi)); continue
        return dict(a=float(a), y=float(lf['y']), s=float(lf['s']), c0=c0, RG=float(lf['RG']), bracket=(lo, hi))
    return last
