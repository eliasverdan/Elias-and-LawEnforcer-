"""Test GL-HR library (machinery only). Protocol: ../working/GLHR_PROTOCOL.txt.

Inverse map: which boundary c0 at Lambda_b gives a correct light Higgs with D5 first. Reuses, read-only:
GL-HS glhs_lib (HS: GL-S model with Sigma, polynomial Yukawa beta, FastBeta down-run, GW point, E Hessian, tree
exchange and thresholds with E, (iv) with CW, SM side at any scale), and through it GL-H glh_lib and GL-S gls_rg.

Boundary (general, per irreducible multiplet; each term direction-blind inside its multiplet):
  c0 = lA A^2 + pF F^2 + pS S^2 + 2 kAF A F + 2 kAS A S + 2 kFS F S,
  A = |Delta_R|^2 + |Delta_L|^2, F = |Phi|^2, S = |Sigma|^2.
  L0 (GL-H's family): pF = pS = kFS = lP, kAF = kAS = s_b sqrt(lA lP).
  L1: kAF = sAF sqrt(lA pF), kAS = sAS sqrt(lA pS), kFS = sFS sqrt(pF pS).
  L2 adds direction-dependent light-sector terms (only if L0 and L1 are empty)."""
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

HERE = pathlib.Path(__file__).resolve().parent
GLMF = HERE.parent
for sub in ('glhs', 'glh', 'glw'):
    p = str(GLMF / sub)
    if p not in sys.path:
        sys.path.insert(0, p)
import glhs_lib as G                     # noqa: E402 (read-only)
L = G.L; gr = G.gr; W = G.W
PI = math.pi
MR = gr.MR; BAND = gr.BAND; YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = GLMF / 'working' / 'GLHR_PROTOCOL.txt'
WITNESS = GLMF / 'working' / 'GLHR_FREEZE_WITNESS.txt'
LAM_TARGET = -0.0086          # lambda(m_R) for M_h = 125.2 GeV (GL-H C6)
YGRID = (0.3, 0.45, 0.6, 0.8, 1.0, 1.25, 1.5, 1.8)
S_REF = 0.01                  # blocks on the y-line are evaluated at this s (window |s| <= 0.1; s^2 effects < 1e-2)
SMAX = 0.1


def proto_hash(path=PROTO):
    b = pathlib.Path(path).read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    w = WITNESS.read_text(encoding='utf-8')
    frozen = w.split('sha256 ')[1].split()[0]
    h = proto_hash()
    assert h == frozen, 'GLHR protocol prefix changed'
    return h


class HR:
    def __init__(self):
        self.hs = G.HS(); hs = self.hs
        self.S = hs.S; self.H = hs.H; self.C = hs.C; S = self.S; C = self.C
        rng = np.random.default_rng(13)
        pts = [rng.normal(size=C.n) for _ in range(2 * S.K + 20)]
        V = np.array([S.M.B.val(p) for p in pts])
        mA = np.zeros(C.n, bool); mF = np.zeros(C.n, bool); mS = np.zeros(C.n, bool)
        for nm in ('R', 'L'):
            mA[C.off[nm]:C.off[nm] + 2 * C.nc[nm]] = True
        mF[C.off['P']:C.off['P'] + 2 * C.nc['P']] = True
        mS[C.off['S']:C.off['S'] + 2 * C.nc['S']] = True
        q = lambda p, m: p[m] @ p[m]
        res = []

        def ex(fn):
            yv = np.array([fn(p) for p in pts]); c, *_ = np.linalg.lstsq(V, yv, rcond=None)
            res.append(float(np.linalg.norm(V @ c - yv) / np.linalg.norm(yv))); return c
        self.A2 = ex(lambda p: q(p, mA) ** 2 / 4)
        self.F2 = ex(lambda p: q(p, mF) ** 2 / 4)
        self.S2 = ex(lambda p: q(p, mS) ** 2 / 4)
        self.AF = ex(lambda p: q(p, mA) * q(p, mF) / 4)
        self.AS = ex(lambda p: q(p, mA) * q(p, mS) / 4)
        self.FS = ex(lambda p: q(p, mF) * q(p, mS) / 4)
        self.exp_res = max(res)
        self.ev = G.Evaluator(hs)
        self.FLAT = {}

    # ------------- boundaries
    def c0(self, lA, pF, pS, kAF, kAS, kFS, extra=None):
        c = lA * self.A2 + pF * self.F2 + pS * self.S2 + 2 * kAF * self.AF + 2 * kAS * self.AS + 2 * kFS * self.FS
        if extra is not None:
            c = c + extra
        return c

    def c0_L0(self, lN, rho, sb):
        lP = rho * lN; k = sb * math.sqrt(lN * lP)
        return self.c0(lN, lP, lP, k, k, lP)

    def c0_L1(self, lA, pF, pS, sAF, sAS, sFS):
        return self.c0(lA, pF, pS, sAF * math.sqrt(lA * pF), sAS * math.sqrt(lA * pS), sFS * math.sqrt(pF * pS))

    # ------------- one exact evaluation
    def at(self, st, Lb, c0, y, s, want_gw=True):
        hs = self.hs
        su = self.ev.up(st, y, s)
        if not hs.admissible(su, Lb):
            return dict(adm=False, t_ok=su.t_ok)
        sd = hs.run_down(su, c0, Lb, st.mend)
        if sd.status != 0 or not np.isfinite(sd.y).all() or np.abs(sd.y[:, 1:]).max() > G.RUNAWAY_C:
            return dict(adm=False, runaway=True, t_ok=su.t_ok)
        c_m = sd.sol(math.log(st.mend))
        bl = hs.blocks(c_m)
        out = dict(adm=True, c_m=c_m, su=su, sd=sd, bl=bl, MuR=np.real(bl['Mu']), MdR=np.real(bl['Md']))
        if want_gw:
            out['gw'] = hs.gw_point(sd, su, st.mend)
        return out


def eigs(M):
    w, U = np.linalg.eigh(np.real(M)); u = U[:, 0]
    if u[0] < 0 or (abs(u[0]) < 1e-14 and u[1] < 0):
        u = -u
    return w, u


def branch(sig):
    return G.branch_data(sig)          # (XD, YD)


def light_eval(Mu, Md, y, s, sig, model_d=None):
    """model G at (y, s): sb, d from the b and tau equations; returns the y_t residual RG on the lowest up state,
    lam_h, S1 margin (closed form, rank-one E interlacing), |E|, tan b. model_d: if given (model P), d = d0 line."""
    XD, YD = branch(sig)
    wu, u0 = eigs(Mu); wd, d0 = eigs(Md)
    A_ = YD / y; B_ = XD / s; sb2 = A_ * A_ + B_ * B_
    if sb2 >= 1:
        return None
    sb = math.sqrt(sb2); cb = math.sqrt(1 - sb2); cd, sd = A_ / sb, B_ / sb
    d = np.array([cd, sd])
    yuk = y * u0[0] + KQ * s * u0[1]
    RG = cb * abs(yuk) - YT
    dM = d @ np.real(Md) @ d
    if abs(sb2 - cb * cb) < 1e-12:
        return None
    lam = (sb2 * dM - cb * cb * wu[0]) / (sb2 - cb * cb)
    tb = sb / cb
    x = tb * ((lam * np.eye(2) - np.real(Md)) @ d)
    S1m = min(wd[0], wu[1]) - lam
    RP = float(G.wrap_pi(G.line_angle(cd, sd) - G.line_angle(d0[0], d0[1])))
    return dict(RG=float(RG), lam=float(lam), S1_margin=float(S1m), Enorm=float(np.linalg.norm(x)), tb=float(tb),
                sb=sb, cb=cb, d=d, u0=u0, d0=d0, wu=wu.tolist(), wd=wd.tolist(), RP=RP,
                phi_share_u=float(u0[0] ** 2), sigma_share_d=float(sd * sd), sigma_share_d0=float(d0[1] ** 2))


def s_root(Mu, Md, y, sig, smax=SMAX):
    """model G: s in the window (XD/sqrt(1-(YD/y)^2), smax] solving RG = 0 (blocks held); None if no root."""
    XD, YD = branch(sig)
    if abs(YD / y) >= 1:
        return None
    smin = abs(XD) / math.sqrt(1 - (YD / y) ** 2) * (1 + 1e-9)
    if smin >= smax:
        return None
    ss = np.geomspace(smin * (1 + 1e-7), smax, 120)
    f = []
    for s in ss:
        r = light_eval(Mu, Md, y, s, sig)
        f.append(np.nan if r is None else r['RG'])
    f = np.array(f)
    for i in range(len(ss) - 1):
        if np.isfinite(f[i]) and np.isfinite(f[i + 1]) and f[i] * f[i + 1] < 0:
            return brentq(lambda s: light_eval(Mu, Md, y, s, sig)['RG'], ss[i], ss[i + 1], xtol=1e-14)
    return None


def fitP(Mu, Md, y_in, sig):
    """model P fit on the computed states: d = d0; returns (y_fit, s_fit, tanb) (GL-H's fit_primary, both branches)."""
    XD, YD = branch(sig)
    wu, u0 = eigs(Mu); wd, d0 = eigs(Md)
    cu, su = u0; cd, sd = d0
    if abs(cd) < 1e-14 or abs(sd) < 1e-14:
        return None
    T = YD * cu / cd + KQ * XD * su / sd
    if T < 0:
        T = -T; cd, sd = -cd, -sd
    beta = math.atan(T / YT); sb = math.sin(beta)
    return dict(y=YD / (sb * cd), s=XD / (sb * sd), tanb=T / YT, d=np.array([cd, sd]), beta=beta)


def json_default(o):
    return L.clean(o)


# ------------------------------------------------------------------------------------------------ y-line and screen
def yline(R, st, Lb, c0, yg=YGRID, s=S_REF):
    """exact evaluations on the y-line at s = S_REF: blocks, c_m, GW. Returns rows + splines in y."""
    rows = []
    for y in yg:
        r = R.at(st, Lb, c0, y, s, want_gw=True)
        if not r['adm']:
            rows.append(dict(y=y, adm=False, runaway=bool(r.get('runaway')))); continue
        g = r['gw']
        rows.append(dict(y=y, adm=True, c_m=r['c_m'], B=g['B'], MWR=g['MWR'], conv=g['conv'], mu_e=g['mu_e'],
                         c_e=g['c_e']))
    ok = [x for x in rows if x['adm']]
    out = dict(rows=rows, nadm=len(ok))
    if len(ok) >= 4:
        ys = np.array([x['y'] for x in ok])
        out['ys'] = ys
        out['cm'] = CubicSpline(ys, np.array([x['c_m'] for x in ok]))
        out['B'] = CubicSpline(ys, np.array([x['B'] for x in ok]))
        out['MWR'] = CubicSpline(ys, np.array([x['MWR'] if x['MWR'] else np.nan for x in ok]))
    return out


def plane_two_field(R, c_m, h, lam_h, B):
    """two-field lambda at the matching scale with K including E (K = lam_h / 2, GL-HS K8)."""
    rdir = R.H.real_dir(h)
    (lD, Kp, Lh), _ = R.H.plane(c_m, rdir)
    K = lam_h / 2
    return dict(Lam_h=float(Lh), K=float(K), K_plane=float(Kp), two_field=float(4 * (Lh - K * K / (4 * B))),
                two_field_Kplane=float(4 * (Lh - Kp * Kp / (4 * B))), scalon=float(K * K / (4 * B)))


def screen_curve(R, line, sig, ny=60):
    """model G curve s(y) on the interpolated y-line (blocks from the spline of c_m); per y: s, tan b, S1 margin,
    |E|, the cheap two-field lambda (B from its spline). Model P: y_fit(y) on the same line."""
    ys = line['ys']; out = []
    for y in np.linspace(ys[0], ys[-1], ny):
        c_m = line['cm'](y); B = float(line['B'](y))
        bl = R.hs.blocks(c_m); Mu, Md = np.real(bl['Mu']), np.real(bl['Md'])
        rec = dict(y=float(y), B=B)
        s = s_root(Mu, Md, y, sig)
        if s is not None:
            le = light_eval(Mu, Md, y, s, sig)
            LS, u0 = G.light_from(R.hs, bl, le['d'], math.atan(le['tb']), y, s)
            tf = plane_two_field(R, c_m, LS['h'], LS['lam'], B) if B > 0 else None
            rec['G'] = dict(s=s, tb=le['tb'], S1_margin=le['S1_margin'], S1=bool(LS['lowest']), Enorm=LS['Enorm'],
                            lam_h=LS['lam'], phi_u=le['phi_share_u'], sig_d=le['sigma_share_d'],
                            two_field=None if tf is None else tf['two_field'], Lam_h=None if tf is None else tf['Lam_h'],
                            scalon=None if tf is None else tf['scalon'])
        fp = fitP(Mu, Md, y, sig)
        if fp is not None:
            rec['P'] = dict(y_fit=abs(fp['y']), s_fit=abs(fp['s']), tb=fp['tanb'])
        wu, u0 = eigs(Mu); wd, d0 = eigs(Md)
        rec['Delta_ii'] = float(wu[0] - wd[0]); rec['phi_u0'] = float(u0[0] ** 2); rec['sig_d0'] = float(d0[1] ** 2)
        out.append(rec)
    return out


def chain(R, st, Lb, c0, key, sig, y, s, model, d=None, do_full=True):
    """GL-HS's chain (glhs_run.chain, copied and adapted to a general c0): self-consistency S1-S4 at the exact
    (y, s), ORDER (multistart once per boundary key), GW and band, matching (two-field with E in K, tree exchange,
    one-loop thresholds), SM running, stability, (iv) with CW parts."""
    hs = R.hs; H = R.H; S = R.S
    t0 = time.time()
    r = R.at(st, Lb, c0, y, s, want_gw=True)
    rec = dict(sig=sig, model=model, y=y, s=s)
    if not r['adm']:
        rec.update(S4=False, self_consistent=False, fail='S4'); return rec
    bl = r['bl']
    le = light_eval(r['MuR'], r['MdR'], y, s, sig)
    if le is None:
        rec.update(self_consistent=False, fail='nofit'); return rec
    dd = le['d'] if d is None else np.asarray(d)
    beta = math.atan(le['tb'])
    LS, u0 = G.light_from(hs, bl, dd, beta, y, s)
    cb, sb = math.cos(beta), math.sin(beta)
    yt_e = cb * (y * u0[0].real + KQ * s * u0[1].real)
    yb_e = sb * (y * dd[0] + KQ * s * dd[1]); ytau_e = sb * (y * dd[0] + KL * s * dd[1])
    rec.update(S4=True, tanb=le['tb'], d=dd.tolist(), u0=u0.real.tolist(), d0=le['d0'].tolist(), wu=le['wu'],
               wd=le['wd'], lam_h=LS['lam'], M4_eig=LS['eig'], Enorm=LS['Enorm'], S1=bool(LS['lowest']),
               S1_margin=float(min(le['wd'][0], le['wu'][1]) - LS['lam']), S2=bool(LS['Enorm'] <= 0.01),
               RG=le['RG'], RP=le['RP'], yt_fit=yt_e, yb_fit=yb_e, ytau_fit=ytau_e,
               phi_u=float(u0[0].real ** 2), sig_d=float(dd[1] ** 2), Delta_ii=float(le['wu'][0] - le['wd'][0]))
    S3 = abs(abs(yt_e) - YT) < 1e-4 and abs(abs(yb_e) - YB) < 1e-8 and abs(abs(ytau_e) - YTAU) < 1e-8 and \
        (model != 'P' or abs(rec['RP']) < 1e-3)
    rec['S3'] = bool(S3)
    rec['self_consistent'] = bool(rec['S1'] and rec['S2'] and S3)
    gw = r['gw']
    rec['GW'] = dict(conv=gw['conv'], mu_e=gw['mu_e'], B=gw['B'], v=gw['v'], MWR=gw['MWR'], A=gw['A'])
    gw_ok = gw['B'] > 0 and gw['MWR'] is not None
    rec['band'] = bool(gw_ok and BAND[0] <= gw['MWR'] <= BAND[1])
    rec['MWR_over_mR'] = None if not gw['MWR'] else gw['MWR'] / MR
    h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]; c_m = r['c_m']
    if gw_ok:
        ts = np.linspace(math.log(gw['mu_e']), math.log(Lb), 40)
        Lh_min = min(float(r['sd'].sol(t) @ S.M.B.val(rdir)) for t in ts)
        if key not in R.FLAT:
            ff, _ = gr.flat_first(S, gw['c_e'], nrand=6)
            R.FLAT[key] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']))
        ff = R.FLAT[key]
        rec['ORDER'] = dict(Lh_min=Lh_min, minV=ff['minV'], isD5=ff['isD5'],
                            ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and Lh_min > 0))
    else:
        rec['ORDER'] = None
    out = plane_two_field(R, c_m, h, LS['lam'], gw['B']) if gw_ok else {}
    rec['match'] = out
    if gw_ok and do_full:
        Eh = hs.E_hess(E)
        out['dl_mf'], out['mf_heavy_min'], _ = G.tree_multifield_E(hs, c_m, rdir, LS['lam'], Eh)
        g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
        V1, hmin = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, LS['lam'], st.mend, E)
        a4, sp = L.GLH.quartic_coef(V1, gw['v'])
        out['dl_1loop'] = 4 * a4; out['dl_1loop_spread'] = 4 * sp; out['heavy_min'] = hmin
        lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
        out['lam_mR'] = lam
        Mh, lMt = G.Mh_of_at(lam, st.mend)
        out['Mh'] = Mh; out['lam_Mt'] = lMt
        if Mh is not None:
            out['stability'] = G.stability_at(lMt, st.mend)
        try:
            rec['iv'] = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, E)
        except Exception as e:                       # (iv) is reported, not required
            rec['iv'] = dict(error=str(e))
    stb = out.get('stability')
    rec['C4'] = bool(out.get('Mh') is not None and G.SM_HIGGS[0] <= out['Mh'] <= G.SM_HIGGS[1] and stb is not None
                     and (stb['stable'] or stb['long_lived']))
    rec['admissible'] = bool(rec['self_consistent'] and rec['ORDER'] and rec['ORDER']['ok'] and rec['band']
                             and rec['C4'])
    rec['sec'] = round(time.time() - t0, 1)
    return rec
