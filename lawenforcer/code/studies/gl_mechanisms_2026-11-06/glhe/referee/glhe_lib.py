"""Test GL-HE library (machinery only). Protocol: ../working/GLHE_PROTOCOL.txt.

The PQ-breaking input (iii) promoted to boundary couplings: the 108 PQ-charged X-neutral quartic invariants
(glhe/basis_191.pkl, entries 83..190; entries 0..82 are GL-S's PQ-neutral basis, unchanged), run with the 83 neutral
ones at one loop (structure constants glhe/m191/gls_fit_sigma.npz, from glhe_fit.py). The mixing E at m_R is then
read off the computed quartic (holomorphic up-down block of V_4''(n_D5)), not declared.

Reuses read-only: GL-HR glhr_lib (HR, chain, light_eval, ...), GL-HS glhs_lib, GL-H glh_lib, GL-S gls_rg/gls_model.
The 191 model is built by constructing GL-HR's HR object while gls_rg.HERE and gls_model.BASIS_FILE point to glhe/m191
(module attributes patched in this process only; no file outside glhe/ is written)."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent.parent
GLMF = HERE.parent
for sub in ('glhr', 'glhs', 'glh', 'glw', 'gls'):
    p = str(GLMF / sub)
    if p not in sys.path:
        sys.path.insert(0, p)
import glhr_lib as RL                    # noqa: E402 (read-only)
G = RL.G; L = RL.L; gr = RL.gr; gm = gr.gm
IU, ID = L.IU, L.ID
MR = gr.MR; BAND = gr.BAND; YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
M191 = HERE / 'm191'
NN = 83; KTOT = 191
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = GLMF / 'working' / 'GLHE_PROTOCOL.txt'
WITNESS = GLMF / 'working' / 'GLHE_FREEZE_WITNESS.txt'
ST = G.Setting(0.4, 'D'); LB = 1.5e15; LN = 1.0
P134 = dict(pF=0.3, q=3.0, sAF=1.0, sAS=1.0, sFS=1.0)        # GL-HR L1 idx 134
R6 = dict(sig=1, y=0.5288135593220339, s=0.005994461723512596)  # GL-HR R6 / referee c_134_E029


def proto_hash(path=PROTO):
    b = pathlib.Path(path).read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    w = WITNESS.read_text(encoding='utf-8')
    frozen = w.split('sha256 ')[1].split()[0]
    h = proto_hash()
    assert h == frozen, 'GLHE protocol prefix changed'
    return h


def make_HR(model='191'):
    """GL-HR's HR object on the 191 basis ('191') or on GL-S's 83 basis ('83')."""
    if model == '83':
        return RL.HR()
    oldH, oldB = gr.HERE, gm.BASIS_FILE
    try:
        gr.HERE = M191; gm.BASIS_FILE = HERE / 'basis_191.pkl'
        R = RL.HR()
    finally:
        gr.HERE, gm.BASIS_FILE = oldH, oldB
    assert R.S.K == KTOT
    return R


def c0_L1(R, p, b=None):
    """L1 boundary (GL-HR's) with the PQ-charged part set to b (length 108) exactly; the neutral expansions' charged
    components (lstsq noise) are set to zero."""
    c = np.array(R.c0_L1(LN, p['pF'], p['q'] * p['pF'], p['sAF'], p['sAS'], p['sFS']), float)
    if len(c) == KTOT:
        c[NN:] = 0.0 if b is None else np.asarray(b, float)
    return c


# ------------------------------------------------------------------------------------------- the light 4x4 block
def M4_parts(R, c):
    """Mu, Md (Hermitian neutral up / down blocks, GL-H's), E (holomorphic up-down block in GL-H's E convention,
    fixed by the control K-E: E_hess(E) is read back as E), all at the unit D5 vector, per v^2."""
    S = R.S
    Vpp = np.tensordot(c, S.H_D5, axes=1); xi, yi = S.xi, S.yi
    Vxx = Vpp[np.ix_(xi, xi)]; Vyy = Vpp[np.ix_(yi, yi)]; Vxy = Vpp[np.ix_(xi, yi)]; Vyx = Vpp[np.ix_(yi, xi)]
    Mh = 0.5 * (Vxx + Vyy + 1j * (Vyx - Vxy))
    Mhol = 0.5 * (Vxx - Vyy - 1j * (Vxy + Vyx))
    Mu = Mh[np.ix_(IU, IU)]; Md = Mh[np.ix_(ID, ID)]
    E = Mhol[np.ix_(IU, ID)]
    return Mu, Md, E, dict(hol_uu=float(np.abs(Mhol[np.ix_(IU, IU)]).max()), hol_dd=float(np.abs(Mhol[np.ix_(ID, ID)]).max()),
                           herm_ud=float(np.abs(Mh[np.ix_(IU, ID)]).max()))


def M4_of(Mu, Md, E):
    return np.block([[Mu, E], [E.conj().T, Md]])


def light_fit(Mu, Md, E, sig):
    """controlled light state: h = lowest eigenvector of the computed M4 (S1 automatic after the uniform doublet
    tuning); (y, s) from the b and tau equations on h's down part; y_t residual RG on h's up part."""
    XD, YD = RL.branch(sig)
    M4 = M4_of(np.real(Mu), np.real(Md), np.real(E))
    w, U = np.linalg.eigh(M4); h = U[:, 0].copy()
    hu, hd = h[:2], h[2:]
    cb, sb = float(np.linalg.norm(hu)), float(np.linalg.norm(hd))
    d = hd / sb; u = hu / cb
    if d[0] * YD < 0:
        d = -d; h[2:] = -h[2:]
    y = YD / (sb * d[0]); s = XD / (sb * d[1])
    yuk = y * u[0] + KQ * s * u[1]
    if yuk < 0:
        u = -u; h[:2] = -h[:2]; yuk = -yuk
    RG = cb * yuk - YT
    return dict(y=float(y), s=float(s), RG=float(RG), lam_h=float(w[0]), M4_eig=w.tolist(), gap=float(w[1] - w[0]),
                tb=sb / cb, u=u, d=d, h=h, Enorm=float(np.linalg.norm(E)), M4=M4,
                yb=float(sb * (y * d[0] + KQ * s * d[1])), ytau=float(sb * (y * d[0] + KL * s * d[1])))


def evaluate(R, c0, y, s, want_gw=True):
    r = R.at(ST, LB, c0, y, s, want_gw=want_gw)
    if not r['adm']:
        return r
    Mu, Md, E, extra = M4_parts(R, r['c_m'])
    r.update(Mu=Mu, Md=Md, E=E, holinfo=extra)
    return r


def fixed_point(R, c0, sig, y0, s0, tol=1e-9, itmax=40, damp=1.0, log=None):
    """(y, s) -> run -> M4 -> h -> (y, s) from the down Yukawas, until |dy| + |ds| < tol. Returns (rec, r) or
    (None, reason)."""
    y, s = y0, s0
    for it in range(itmax):
        r = evaluate(R, c0, y, s, want_gw=False)
        if not r['adm']:
            return None, 'S4'
        lf = light_fit(r['Mu'], r['Md'], r['E'], sig)
        dy, ds = lf['y'] - y, lf['s'] - s
        if log:
            log(f'    fp it {it}: y {y:.8f} s {s:.8f} -> {lf["y"]:.8f} {lf["s"]:.8f} RG {lf["RG"]:+.3e}')
        if not (0 < lf['y'] < 3.5 and abs(lf['s']) < 3.5):
            return None, 'fit-out'
        if abs(dy) + abs(ds) < tol:
            lf['iters'] = it; return lf, r
        y, s = y + damp * dy, s + damp * ds
    return None, 'noconv'


def solve_amp(R, p, bhat, sig, a_lo, a_hi, y0, s0, log=None, xtol=1e-10):
    """root of RG(a) for b = a bhat on [a_lo, a_hi] (fixed point at each a). Returns (a, rec) or (None, info)."""
    cache = {}

    def F(a):
        st = cache.get('last', (y0, s0))
        lf, r = fixed_point(R, c0_L1(R, p, a * bhat), sig, *st)
        if lf is None:
            lf, r = fixed_point(R, c0_L1(R, p, a * bhat), sig, y0, s0)
        if lf is None:
            raise ValueError(r)
        cache['last'] = (lf['y'], lf['s'])
        if log:
            log(f'  a {a:+.6e}: RG {lf["RG"]:+.4e} y {lf["y"]:.5f} s {lf["s"]:.5f} tb {lf["tb"]:.4f} |E| {lf["Enorm"]:.5f}')
        return lf['RG']
    fa, fb = F(a_lo), F(a_hi)
    if fa * fb > 0:
        return None, dict(fa=fa, fb=fb)
    a = brentq(F, a_lo, a_hi, xtol=xtol, rtol=1e-12)
    return a, cache['last']


def full_record(R, c0, sig, y, s, key, nrand=6, seed=77, do_order=True, do_iv=True):
    """C1-C4 at the converged controlled point (y, s): exact pieces with E inside c (no declared E anywhere)."""
    hs = R.hs; H = R.H; S = R.S
    t0 = time.time()
    r = evaluate(R, c0, y, s, want_gw=True)
    if not r['adm']:
        return dict(adm=False)
    lf = light_fit(r['Mu'], r['Md'], r['E'], sig)
    rec = dict(y=y, s=s, sig=sig, RG=lf['RG'], tb=lf['tb'], Enorm=lf['Enorm'], E=np.real(r['E']).tolist(),
               E_imag=float(np.abs(np.imag(r['E'])).max()), holinfo=r['holinfo'], lam_h=lf['lam_h'],
               M4_eig=lf['M4_eig'], u=lf['u'].tolist(), d=lf['d'].tolist(), yfit=(lf['y'], lf['s']),
               Mu=np.real(r['Mu']).tolist(), Md=np.real(r['Md']).tolist(),
               fit_res=(abs(lf['y'] - y) + abs(lf['s'] - s), lf['yb'] - YB, lf['ytau'] - sig * YTAU))
    rec['S3'] = bool(abs(lf['RG']) < 1e-4 and abs(lf['y'] - y) + abs(lf['s'] - s) < 1e-6)
    gw = r['gw']
    rec['GW'] = dict(conv=gw['conv'], mu_e=gw['mu_e'], B=gw['B'], v=gw['v'], MWR=gw['MWR'], A=gw['A'])
    gw_ok = gw['B'] > 0 and gw['MWR'] is not None
    rec['band'] = bool(gw_ok and BAND[0] <= gw['MWR'] <= BAND[1])
    rec['MWR_over_mR'] = None if not gw['MWR'] else gw['MWR'] / MR
    h = lf['h'].astype(complex); rdir = H.real_dir(h); c_m = r['c_m']
    rec['grad_D5_charged'] = float(np.abs(np.asarray(c_m[NN:]) @ S.gD5[NN:]).max()) if S.K == KTOT else 0.0
    # tilt of the flat direction: gradient of V_4(c_e) at n_D5 orthogonal to n_D5
    ge = np.asarray(gw['c_e']) @ S.gD5; ge = ge - (ge @ S.nD5) * S.nD5
    rec['tilt_D5'] = float(np.linalg.norm(ge))
    if gw_ok:
        ts = np.linspace(math.log(gw['mu_e']), math.log(LB), 40)
        rec['Lh_min'] = min(float(r['sd'].sol(t) @ S.M.B.val(rdir)) for t in ts)
        if do_order:
            ff, _ = gr.flat_first(S, gw['c_e'], nrand=nrand, seed=seed)
            rec['ORDER'] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']), second=ff['second'],
                                ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and rec['Lh_min'] > 0))
    (lD, Kp, Lh), pres = H.plane(c_m, rdir)
    out = dict(Lam_h=float(Lh), K=float(Kp), K_lamh2=lf['lam_h'] / 2, lD=float(lD), plane_res=pres)
    if gw_ok:
        B = gw['B']
        out['two_field'] = float(4 * (Lh - Kp * Kp / (4 * B)))
        out['two_field_Klamh2'] = float(4 * (Lh - (lf['lam_h'] / 2) ** 2 / (4 * B)))
        Z = np.zeros((S.C.n, S.C.n))
        out['dl_mf'], out['mf_heavy_min'], _ = G.tree_multifield_E(hs, c_m, rdir, lf['lam_h'], Z)
        g_m, fam_m = hs.unpack(r['su'].sol(math.log(ST.mend)))
        V1, hmin = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, lf['lam_h'], ST.mend, np.zeros((2, 2)))
        a4, sp = L.GLH.quartic_coef(V1, gw['v'])
        out['dl_1loop'] = 4 * a4; out['dl_1loop_spread'] = 4 * sp; out['heavy_min'] = hmin
        lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
        out['lam_mR'] = lam
        Mh, lMt = G.Mh_of_at(lam, ST.mend)
        out['Mh'] = Mh
        if Mh is not None:
            out['stability'] = G.stability_at(lMt, ST.mend)
        if do_iv:
            try:
                _, _, Ee, _ = M4_parts(R, gw['c_e'])
                rec['iv'] = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, Ee)
            except Exception as e:
                rec['iv'] = dict(error=str(e))
    rec['match'] = out
    stb = out.get('stability')
    rec['C4'] = bool(out.get('Mh') is not None and G.SM_HIGGS[0] <= out['Mh'] <= G.SM_HIGGS[1] and stb is not None
                     and (stb['stable'] or stb['long_lived']))
    rec['all'] = bool(rec['S3'] and rec.get('ORDER', {}).get('ok', False) and rec['band'] and rec['C4'])
    rec['sec'] = round(time.time() - t0, 1)
    return rec


clean = L.clean
