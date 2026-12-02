"""Test GL-EB library (machinery only; no decisive output of its own). Protocol: ../working/GLEB_PROTOCOL.txt.

GL-EB: the PQ-breaking input (iii) treated exactly at B1 itself (lambda_N = 1e4, no L1 numbers) at GL-HS's tan b -> 1
corner. Two pipelines:
  Declared  - GL-HS's own chain on the 83-element PQ-neutral model (glhs/glhs_lib.py, read-only), E declared at the
              matching scale (rank one, model G), S2 (|E| <= 0.01) dropped.  [E-1]
  Controlled - GL-HE's method (vendor copy gleb/vendor_glhe/glhe_lib.py, imported from the copy only) on the 191-element
              X-neutral basis at B1: (iii) = PQ-charged boundary couplings b at Lambda_b, all 191 run at one loop,
              E(m_R) read off V_4''(n_D5), h = lowest eigenvector of the computed M4, (y, s) fixed point, amplitude
              solve, full record with E inside c.  [E-2 to E-4]
Read-only imports (sys.dont_write_bytecode): glhr/glhr_lib.py (through the vendor glhe_lib), glhs/, glh/, glw/, gls/,
and W1's modules (through gls/). Nothing is written outside gleb/.

Adapted copies (documented): light_fit, fixed_point, solve_amp and full_record are glhe_lib's with the setting, the
boundary scale and the setting's (y_t, y_b, y_tau) passed in (glhe_lib uses module globals ST, LB, YT for its idx 134
point); chain() is the main session's copy of glhs_run.chain (working/main_checks/check_glhs_corners.py) with the
setting passed in."""
import os
for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import sys, math, json, pathlib, hashlib, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent           # gleb/
GLMF = HERE.parent                                       # N/gl_mechanisms_2026-11-06
VEND = HERE / 'vendor_glhe'
for sub in ('gls', 'glw', 'glh', 'glhs', 'glhr'):
    p = str(GLMF / sub)
    if p not in sys.path:
        sys.path.insert(0, p)
if str(VEND) not in sys.path:
    sys.path.insert(0, str(VEND))
import glhe_lib as VE                                    # noqa: E402  (the vendor COPY of GL-HE's library)
assert pathlib.Path(VE.__file__).resolve().parent == VEND, 'glhe_lib must be the vendor copy'
RL = VE.RL; G = VE.G; L = G.L; gr = G.gr; gm = gr.gm; W = G.W
assert pathlib.Path(RL.__file__).resolve().parent == GLMF / 'glhr'
assert pathlib.Path(G.__file__).resolve().parent == GLMF / 'glhs'

PI = math.pi
MR = gr.MR; BAND = gr.BAND; YT, YB, YTAU, KQ, KL = gr.YT, gr.YB, gr.YTAU, gr.KQ, gr.KL
IU, ID = L.IU, L.ID
NN = 83; KTOT = 191
LN = 1e4
B1 = (1.0, 1.0)
SM_HIGGS = G.SM_HIGGS
MARKER = b'----- marker: everything above this line is frozen -----'
PROTO = GLMF / 'working' / 'GLEB_PROTOCOL.txt'
WITNESS = GLMF / 'working' / 'GLEB_FREEZE_WITNESS.txt'
clean = L.clean


def proto_hash(path=PROTO):
    """GL-HS's convention: sha256 of the bytes up to and including the marker text."""
    b = pathlib.Path(path).read_bytes()
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def assert_frozen():
    w = WITNESS.read_text(encoding='utf-8')
    frozen = w.split('sha256 ')[1].split()[0]
    h = proto_hash()
    assert h == frozen, 'GLEB protocol prefix changed'
    return h


def log(*a):
    print(time.strftime('%H:%M:%S', time.gmtime()), *a, flush=True)


# ------------------------------------------------------------------------------------------------ protocol constants
E1_TB = (0.90, 0.92, 0.94, 0.95, 0.96, 0.965, 0.97, 0.9725, 0.975, 0.9775, 0.98, 0.9825, 0.985, 0.9875, 0.99,
         0.9925, 0.995, 0.996, 0.9965, 0.997, 0.9975, 0.998, 0.9985, 0.999, 0.9995)     # E-1 tan b grid (s.3.1)
E_MAX = 0.05                     # E-1/E-2: declared |E| considered up to this
E2_MH = (114.0, 136.0)           # E-2 grid targets: declared C1-C3 records with M_h in this range
MH_TARGET = 125.2                # the controlled 125.2 GeV point (E-2 H steps)
H_STEPS = 3                      # at most three H (secant) steps per corner point
AMP_BRACKETS = ((0.7, 1.3), (0.4, 1.8))
AMP_SCAN = (0.2, 3.0, 15)        # fallback: log-spaced scan of the amplitude for a sign change of RG
AMP_XTOL = 1e-10                 # brentq xtol of the amplitude solve (GL-HE's); E-3/E-4 scripts set 1e-7 (D2)
AMP_XTOL_D2 = 1e-7
D4_ONE_FILTER = True             # D4: E-3 (c) refines only sign changes with both screen ends in the fit domain
WIDE_MH = (114.0, 138.0)         # D4: controlled widening solves at declared C1-C3 roots with M_h in this range,
WIDE_NMAX = 6                    #     nearest 125.2 GeV first, at most this many
EPSJ = 1e-3
PQ_MAIN = 0.01                   # E-4 PQ steps (x max|b|), +-: MAIN 0.01; FINE 0.001 where a 0.01 side is not
PQ_COARSE = 0.1                  #   feasible; COARSE 0.1 (GL-HE's base step)
PQ_FINE = 0.001
LB_STEP = 0.01                   # E-4 Lambda_b +-1 % (MAIN); +-0.1 % (FINE) where a +-1 % side is not feasible
LB_FINE = 0.001
WIDTH_MIN = 1e-2
DM_WINDOW = 6.0                  # GeV, the window's width (122.2-128.2)
ATTR_OVERLAP = 0.99
ATTR_NRAND = 8
ATTR_SEED = 2026
ATTR_FEED = 1e-2                 # single invariants enter the attractor set if |E|/|b| >= ATTR_FEED x the largest
LN_SET = (1e3, 1e4, 1e5)

# ------------------------------------------------------------------------------------------------ points
WJ = json.load(open(GLMF / 'glw' / 'glw_windows.json'))


def window(case, fit='F:0.8'):
    for r in WJ['rows']:
        if r['case'] == list(case) and r['fit'] == fit:
            return r['window']
    raise KeyError(case)


def _sc_settings():
    SC = {(1e-05, 'H'): None, (0.5681, 'D'): None, (0.5681, 'S'): None}
    for k in range(3):
        d = json.load(open(GLMF / 'glw' / 'glw_thr_out' / f'worker{k}.json'))
        for c in d['combos']:
            if c['fit'] == 'F:0.8' and c.get('sc') and tuple(c['case']) in SC:
                SC[tuple(c['case'])] = c['sc']
    return SC


def primary_points():
    """GL-HS's 18 primary points (glhs_run.settings, protocol s.2.10): list of (name, label, Setting, Lb)."""
    out = []
    for case in [(1e-05, 'H'), (0.4, 'D'), (0.5681, 'D'), (0.5681, 'S')]:
        w = window(case)
        st = G.Setting(case[0], case[1], label='m_R')
        for lab, Lb in (('LO', w['L_lo_M1'] * 1.001), ('Lc', w['L_c']), ('HI', w['L_hi'])):
            out.append((f'{case[0]}{case[1]}_mR', lab, st, Lb))
    for case in [(0.3, 'H'), (0.5, 'D'), (0.5681, 'H')]:
        w = window(case)
        out.append((f'{case[0]}{case[1]}_mR', 'Lc', G.Setting(case[0], case[1], label='m_R'), w['L_c']))
    SC = _sc_settings()
    for case in ((1e-05, 'H'), (0.5681, 'D'), (0.5681, 'S')):
        sc = SC[case]
        st = G.Setting(case[0], case[1], mend=sc['mu_m'], g0={'4': sc['g4_match'], 'L': sc['gL_match'], 'R': sc['gL_match']},
                       yt=sc['yt_match'], label='mu_m')
        out.append((f'{case[0]}{case[1]}_sc', 'SC', st, sc['Lb']))
    return out


def corner_points():
    """the two corner points of the brief (GL-HS referee C-M1): (name, label, Setting, Lb, sig)."""
    w1 = window((0.4, 'D')); w2 = window((1e-05, 'H'))
    return [('0.4D_mR', 'Lc', G.Setting(0.4, 'D', label='m_R'), w1['L_c'], -1),
            ('1e-05H_mR', 'LO', G.Setting(1e-05, 'H', label='m_R'), w2['L_lo_M1'] * 1.001, +1)]


def u_of(y, s, sig, yb=YB, ytau=YTAU):
    XD, YD = G.branch_data(sig, yb, ytau)
    return (y / s) * abs(XD) / YD


# ------------------------------------------------------------------------------------------------ declared (E-1)
class Declared:
    """GL-HS's pipeline on the 83-element model (glhs_lib.HS, Evaluator), B1, E declared at the matching scale."""

    def __init__(self):
        self.hs = G.HS(); self.S = self.hs.S; self.H = self.hs.H
        self.ev = G.Evaluator(self.hs)
        self.FLAT = {}

    def root(self, st, Lb, sig, tb, ua, ub, lN=LN, flag='ok'):
        return G.refine_G(self.ev, st, Lb, B1, sig, tb, ua, ub, lN=lN, flag=flag)

    def chain(self, st, Lb, sig, y, s, ignore_S1=False, ignore_S2=True, lN=LN, cfg=B1, full=True):
        """the main session's copy of glhs_run.chain (working/main_checks/check_glhs_corners.py), setting passed in."""
        hs, S, H, ev = self.hs, self.S, self.H, self.ev
        r = ev.at(st, Lb, cfg, y, s, want_gw=True, lN=lN)
        rec = dict(y=y, s=s, sig=sig)
        if not r['adm']:
            rec.update(S4=False); return rec
        Mu = tuple(np.array([x]) for x in r['Mu']); Md = tuple(np.array([x]) for x in r['Md'])
        c = {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in
             G.conditions(Mu, Md, np.array([y]), np.array([s]), sig, st.yt, st.yb, st.ytau).items()}
        bl = r['bl']; beta = math.atan(c['tb']); d = np.array([c['cd'], c['sd']])
        LS, u0 = G.light_from(hs, bl, d, beta, y, s)
        cb, sb = math.cos(beta), math.sin(beta)
        yt_e = cb * (y * u0[0].real + G.KQ * s * u0[1].real)
        yb_e = sb * (y * d[0] + G.KQ * s * d[1]); ytau_e = sb * (y * d[0] + G.KL * s * d[1])
        rec.update(S4=True, tanb=c['tb'], lam_h=LS['lam'], Enorm=LS['Enorm'], S1=bool(LS['lowest']),
                   S1_closed=bool(c['S1']), S1_margin=c['S1_margin'], S2=bool(LS['Enorm'] <= 0.01), RG=c['RG'],
                   Delta_ii=c['wu0'] - c['wd0'], sigma_u=float(u0[1].real ** 2), d=d.tolist(), u0=u0.real.tolist(),
                   E=np.real(LS['M4'][:2, 2:]).tolist(), M4_eig=LS['eig'],
                   masses=dict(mt=abs(yt_e) * gr.V_EW, mb=abs(yb_e) * gr.V_EW, mtau=abs(ytau_e) * gr.V_EW))
        S3 = abs(c['RG']) < 1e-8 and abs(abs(yb_e) - st.yb) < 1e-10 and abs(abs(ytau_e) - st.ytau) < 1e-10
        rec['S3'] = bool(S3)
        rec['self_consistent'] = bool(rec['S1'] and rec['S2'] and S3)
        rec['self_consistent_noS2'] = bool(rec['S1'] and S3)
        gw = r['gw']
        rec['MWR_over_mR'] = (gw['MWR'] / G.MR) if gw['MWR'] is not None else None
        gw_ok = gw['B'] > 0 and gw['MWR'] is not None
        rec['band'] = bool(gw_ok and G.BAND[0] <= gw['MWR'] <= G.BAND[1])
        rec['B'] = gw['B']; rec['GW'] = dict(conv=gw['conv'], mu_e=gw['mu_e'], A=gw['A'], B=gw['B'], v=gw['v'], MWR=gw['MWR'])
        gate = (rec['S1'] or ignore_S1) and (rec['S2'] or ignore_S2) and S3
        if not gate:
            return rec
        h = LS['h']; rdir = H.real_dir(h); E = LS['M4'][:2, 2:]
        c_m = r['c_m']
        if gw_ok:
            ts = np.linspace(math.log(gw['mu_e']), math.log(Lb), 40)
            Lh_min = min(float(r['sd'].sol(t) @ S.M.B.val(rdir)) for t in ts)
            key = (round(Lb, -6), cfg, st.key(), lN)
            if key not in self.FLAT:
                ff, _ = gr.flat_first(S, gw['c_e'], nrand=6)
                self.FLAT[key] = dict(minV=float(ff['minV']), isD5=bool(ff['isD5']))
            ff = self.FLAT[key]
            rec['ORDER'] = dict(Lh_min=Lh_min, minV=ff['minV'], isD5=ff['isD5'],
                                ok=bool(ff['isD5'] and ff['minV'] >= -1e-9 and Lh_min > 0))
        else:
            rec['ORDER'] = None
        (lD, Kp, Lh), pres = H.plane(c_m, rdir)
        hbd = float(np.real(h.conj() @ np.block([[bl['Mu'], np.zeros((2, 2))], [np.zeros((2, 2)), bl['Md']]]) @ h))
        Kf = Kp + (LS['lam'] - hbd) / 2
        out = dict(Lam_h=Lh, K=Kf, K_over_half_lam=Kf / (LS['lam'] / 2))
        if gw_ok:
            out['two_field'] = 4 * (Lh - Kf * Kf / (4 * gw['B']))
        fullm = bool(full and gw_ok and rec['band'] and rec['ORDER'] and rec['ORDER']['ok'])
        if fullm:
            Eh = hs.E_hess(E)
            out['dl_mf'], _, _ = G.tree_multifield_E(hs, c_m, rdir, LS['lam'], Eh)
            g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
            V1, _ = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, LS['lam'], st.mend, E)
            a4, _ = L.GLH.quartic_coef(V1, gw['v'])
            out['dl_1loop'] = 4 * a4
            lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
            out['lam_mR'] = lam
            Mh, lMt = G.Mh_of_at(lam, st.mend)
            out['Mh'] = Mh
            if Mh is not None:
                out['stability'] = G.stability_at(lMt, st.mend)
            iv = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, E)
            out['iv'] = {k: v for k, v in iv.items() if isinstance(v, (int, float, bool, np.floating))} if isinstance(iv, dict) else iv
        rec['match'] = out
        stb = out.get('stability')
        rec['C4'] = bool(out.get('Mh') is not None and SM_HIGGS[0] <= out['Mh'] <= SM_HIGGS[1] and stb is not None
                         and (stb['stable'] or stb['long_lived']))
        rec['C13'] = bool(rec['S1'] and S3 and rec['band'] and rec['ORDER'] and rec['ORDER']['ok'])
        rec['all'] = bool(rec['C13'] and rec['C4'])
        return rec


# ------------------------------------------------------------------------------------------------ controlled (E-2..4)
def light_fit(Mu, Md, E, sig, yt=YT, yb=YB, ytau=YTAU):
    """glhe_lib.light_fit with the setting's Yukawa data: h = lowest eigenvector of the computed M4 (real parts);
    (y, s) from the b and tau equations on h's down part; y_t residual RG on h's up part."""
    XD, YD = G.branch_data(sig, yb, ytau)
    M4 = VE.M4_of(np.real(Mu), np.real(Md), np.real(E))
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
    RG = cb * yuk - yt
    return dict(y=float(y), s=float(s), RG=float(RG), lam_h=float(w[0]), M4_eig=w.tolist(), gap=float(w[1] - w[0]),
                tb=sb / cb, u=u, d=d, h=h, Enorm=float(np.linalg.norm(E)), M4=M4,
                yb=float(sb * (y * d[0] + KQ * s * d[1])), ytau=float(sb * (y * d[0] + KL * s * d[1])),
                phi_u=float(u[0] ** 2), sig_d=float(d[1] ** 2))


class BlockBeta:
    """glw_lib.FastBeta for the 191 model with the PQ selection rule imposed on the quartic structure constants: the
    blocks Gm[m, k, l] whose |PQ| classes (0, 2, 4) cannot conserve the charge (|q_m| not in {|q_k - q_l|, q_k + q_l})
    are dropped (they are fit noise, <= 1.2e-11 against a scale 496; control C7). The kept blocks are contracted
    exactly as FastBeta does; the gauge (T), Yukawa (F) and wave-function parts are FastBeta's own arrays. Same beta to
    rounding, about 2.5 times fewer bytes per call (the down-run at lambda_N = 1e4 is memory-bound)."""

    def __init__(self, FB, S, pq_abs):
        self.FB = FB; K = S.K; self.K = K
        q = np.asarray(pq_abs)
        self.i = {c: np.where(q == c)[0] for c in (0, 2, 4)}
        Gm = S.Gm
        keep = [(0, 0, 0), (0, 2, 2), (0, 4, 4), (2, 0, 2), (2, 2, 0), (2, 2, 4), (2, 4, 2), (4, 0, 4), (4, 4, 0), (4, 2, 2)]
        self.blocks = []
        for (a, b, c) in keep:
            ia, ib, ic = self.i[a], self.i[b], self.i[c]
            Gb = np.ascontiguousarray(Gm[np.ix_(ia, ib, ic)].reshape(len(ia) * len(ib), len(ic)))
            self.blocks.append((a, b, c, Gb, len(ia), len(ib)))
        self.dropped_max = 0.0
        for a in (0, 2, 4):
            for b in (0, 2, 4):
                for c in (0, 2, 4):
                    if (a, b, c) not in keep:
                        self.dropped_max = max(self.dropped_max,
                                               float(np.abs(Gm[np.ix_(self.i[a], self.i[b], self.i[c])]).max()))

    def beta(self, c, v):
        FB = self.FB; K = self.K
        g2 = v[:3] ** 2
        Y = v[3:3 + 3 * FB.ns].reshape(3, FB.ns)
        cs = {k: c[ix] for k, ix in self.i.items()}
        bt = np.zeros(K)
        for (a, b, cc, Gb, na, nb) in self.blocks:
            bt[self.i[a]] += 0.5 * ((Gb @ cs[cc]).reshape(na, nb) @ cs[b])
        bt += (1.5 * g2[FB.Ti1] * g2[FB.Ti2]) @ FB.Tarr
        wF = np.prod(Y[:, FB.Fidx], axis=2).sum(axis=0)
        bt -= wF @ FB.Farr
        gam = FB.Y2m @ (Y ** 2).sum(axis=0) - 3.0 * (FB.C2m @ g2)
        bt += (FB.deg @ gam) * c
        return bt / W.K16


class Controlled:
    """GL-HE's machinery (vendor copy) on the 191 model at B1 = lambda_N (A + P)^2 / 4 (= lambda_N cN).
    fast=True replaces the HS object's FastBeta (in this process only) by BlockBeta (control C7)."""

    def __init__(self, fast=True):
        self.R = VE.make_HR('191'); R = self.R
        self.S = R.S; self.hs = R.hs; self.H = R.H; self.C = R.C
        assert self.S.K == KTOT
        self.JSET = [84, 85, 86, 90, 93, 94, 96]
        self.SUB = [84, 85, 86, 93]
        self.FLAT = {}
        import pickle
        self.basis = pickle.load(open(VEND / 'basis_191.pkl', 'rb'))
        self.pq_abs = np.array([abs(gm.pq_charge(b[0])) for b in self.basis])
        self.FB_orig = self.hs.FB
        self.BB = BlockBeta(self.FB_orig, self.S, self.pq_abs)
        if fast:
            self.hs.FB = self.BB

    def c0(self, lN=LN, b=None):
        c = np.array(self.R.c0_L0(lN, 1.0, 1.0), float)
        c[NN:] = 0.0 if b is None else np.asarray(b, float)
        return c

    def evaluate(self, st, Lb, c0, y, s, want_gw=True):
        r = self.R.at(st, Lb, c0, y, s, want_gw=want_gw)
        if not r['adm']:
            return r
        Mu, Md, E, extra = VE.M4_parts(self.R, r['c_m'])
        r.update(Mu=Mu, Md=Md, E=E, holinfo=extra)
        return r

    fp_method = 'broyden'            # D1 (protocol, 2026-11-07T19:00Z); 'plain' is GL-HE's iteration

    def fixed_point(self, st, Lb, c0, sig, y0, s0, tol=1e-9, itmax=40, damp=1.0, logf=None):
        """D1: the fixed point (y, s) -> run -> M4 -> h -> (y, s) found with good Broyden on g(x) = f(x) - x, x = (y, s),
        started as the plain iteration (B = -1). The stopping rule and tolerance are GL-HE's: return the light fit at
        x once |f(x) - x|_1 < tol. A step leaving the fit domain or an inadmissible run falls back to GL-HE's plain
        iteration from f(x). Same fixed point, fewer evaluations."""
        if self.fp_method == 'plain':
            return self.fixed_point_plain(st, Lb, c0, sig, y0, s0, tol, itmax, damp, logf)

        def ev(x):
            r = self.evaluate(st, Lb, c0, float(x[0]), float(x[1]), want_gw=False)
            if not r['adm']:
                return None, None, 'S4'
            lf = light_fit(r['Mu'], r['Md'], r['E'], sig, st.yt, st.yb, st.ytau)
            if not (0 < lf['y'] < 3.5 and abs(lf['s']) < 3.5):
                return None, None, 'fit-out'
            return lf, r, None
        x = np.array([y0, s0], float)
        lf, r, err = ev(x)
        if err:
            return None, err
        g = np.array([lf['y'], lf['s']]) - x
        B = -np.eye(2); nev = 1
        for it in range(itmax):
            if logf:
                logf(f'    fp it {it}: y {x[0]:.8f} s {x[1]:.8f} -> {lf["y"]:.8f} {lf["s"]:.8f} RG {lf["RG"]:+.3e}')
            if np.abs(g).sum() < tol:
                lf['iters'] = it; lf['nev'] = nev; return lf, r
            try:
                dx = -np.linalg.solve(B, g)
            except np.linalg.LinAlgError:
                dx = g.copy()
            lim = 4 * np.abs(g).sum(); nd = np.abs(dx).sum()
            if nd > lim:
                dx *= lim / nd
            xn = x + dx
            lfn, rn, err = ev(xn); nev += 1
            if err:
                return self.fixed_point_plain(st, Lb, c0, sig, x[0] + g[0], x[1] + g[1], tol, itmax, damp, logf)
            gn = np.array([lfn['y'], lfn['s']]) - xn
            dg = gn - g
            B = B + np.outer(dg - B @ dx, dx) / (dx @ dx)
            x, g, lf, r = xn, gn, lfn, rn
        return None, 'noconv'

    def fixed_point_plain(self, st, Lb, c0, sig, y0, s0, tol=1e-9, itmax=40, damp=1.0, logf=None):
        y, s = y0, s0
        for it in range(itmax):
            r = self.evaluate(st, Lb, c0, y, s, want_gw=False)
            if not r['adm']:
                return None, 'S4'
            lf = light_fit(r['Mu'], r['Md'], r['E'], sig, st.yt, st.yb, st.ytau)
            dy, ds = lf['y'] - y, lf['s'] - s
            if logf:
                logf(f'    fp it {it}: y {y:.8f} s {s:.8f} -> {lf["y"]:.8f} {lf["s"]:.8f} RG {lf["RG"]:+.3e}')
            if not (0 < lf['y'] < 3.5 and abs(lf['s']) < 3.5):
                return None, 'fit-out'
            if abs(dy) + abs(ds) < tol:
                lf['iters'] = it; return lf, r
            y, s = y + damp * dy, s + damp * ds
        return None, 'noconv'

    def solve_amp(self, st, Lb, lN, bhat, sig, a_lo, a_hi, y0, s0, logf=None, xtol=None):
        """root of R_G(a) for b = a bhat on [a_lo, a_hi] (fixed point at each a). D2: the values F(a) are memoised
        within one solve (brentq re-evaluates the bracket ends), and xtol defaults to the module's AMP_XTOL (GL-HE's
        1e-10 unless a script sets the D2 value)."""
        cache = {}; memo = {}
        xtol = AMP_XTOL if xtol is None else xtol

        def F(a):
            if a in memo:
                return memo[a]
            stt = cache.get('last', (y0, s0))
            lf, r = self.fixed_point(st, Lb, self.c0(lN, a * bhat), sig, *stt)
            if lf is None:
                lf, r = self.fixed_point(st, Lb, self.c0(lN, a * bhat), sig, y0, s0)
            if lf is None:
                raise ValueError(r)
            cache['last'] = (lf['y'], lf['s'])
            if logf:
                logf(f'  a {a:+.6e}: RG {lf["RG"]:+.4e} y {lf["y"]:.5f} s {lf["s"]:.5f} tb {lf["tb"]:.5f} |E| {lf["Enorm"]:.5f}')
            memo[a] = lf['RG']
            return lf['RG']
        fa, fb = F(a_lo), F(a_hi)
        if fa * fb > 0:
            return None, dict(fa=fa, fb=fb)
        a = brentq(F, a_lo, a_hi, xtol=xtol, rtol=(1e-12 if xtol <= 1e-10 else 1e-10))
        return a, cache['last']

    def response(self, st, Lb, lN, y, s, cols, eps=1e-3, full_dc=False):
        """J[:, i] = d E(m_R) / d b_cols[i] (complex 2x2 flattened, finite difference at fixed (y, s)); E is linear in
        b up to O(b^2) back-reaction (T1). Also a linearity check at 2 eps on the largest column."""
        r0 = self.evaluate(st, Lb, self.c0(lN), y, s, want_gw=False)
        assert r0['adm']
        E0 = np.asarray(r0['E']).reshape(-1)
        J = np.zeros((4, len(cols)), complex); D = np.zeros((KTOT, len(cols))) if full_dc else None
        for i, j in enumerate(cols):
            b = np.zeros(KTOT - NN); b[j - NN] = eps
            r1 = self.evaluate(st, Lb, self.c0(lN, b), y, s, want_gw=False)
            J[:, i] = (np.asarray(r1['E']).reshape(-1) - E0) / eps
            if full_dc:
                D[:, i] = (np.asarray(r1['c_m']) - np.asarray(r0['c_m'])) / eps
        i = int(np.argmax(np.linalg.norm(J, axis=0))); j = cols[i]
        b = np.zeros(KTOT - NN); b[j - NN] = 2 * eps
        r2 = self.evaluate(st, Lb, self.c0(lN, b), y, s, want_gw=False)
        lin = float(np.abs((np.asarray(r2['E']).reshape(-1) - E0) / (2 * eps) - J[:, i]).max() / np.abs(J[:, i]).max())
        return dict(J=J, D=D, E0=E0, lin=lin, r0=r0)

    def E_of_b(self, st, Lb, lN, y, s, b):
        r = self.evaluate(st, Lb, self.c0(lN, b), y, s, want_gw=False)
        return None if not r['adm'] else np.asarray(r['E']), r

    def declared_target(self, st, Lb, lN, sig, y, s):
        """GL-HS's declared rank-one E (model G) at (y, s), on this model with zero charged couplings."""
        r = self.evaluate(st, Lb, self.c0(lN), y, s, want_gw=False)
        Mu, Md = np.real(r['Mu']), np.real(r['Md'])
        Mu_t = (Mu[0, 0], Mu[1, 1], Mu[0, 1]); Md_t = (Md[0, 0], Md[1, 1], Md[0, 1])
        c = {k: (float(v[0]) if isinstance(v, np.ndarray) else v) for k, v in
             G.conditions(tuple(np.array([x]) for x in Mu_t), tuple(np.array([x]) for x in Md_t), np.array([y]),
                          np.array([s]), sig, st.yt, st.yb, st.ytau).items()}
        d = np.array([c['cd'], c['sd']])
        LS, u0 = G.light_from(self.hs, r['bl'], d, math.atan(c['tb']), y, s)
        return np.real(LS['M4'][:2, 2:]), dict(tb=c['tb'], lam=LS['lam'], Enorm=LS['Enorm'], RG=c['RG'], lowest=LS['lowest'])

    def full_record(self, st, Lb, c0, sig, y, s, nrand=6, seed=77, do_order=True, do_iv=True, order_key=None):
        """glhe_lib.full_record (copied) with the setting and Lambda_b passed in: C1-C4 at the converged controlled
        point (y, s), E inside c (no declared E anywhere)."""
        R = self.R; hs = R.hs; H = R.H; S = R.S
        t0 = time.time()
        r = self.evaluate(st, Lb, c0, y, s, want_gw=True)
        if not r['adm']:
            return dict(adm=False, S4=False)
        lf = light_fit(r['Mu'], r['Md'], r['E'], sig, st.yt, st.yb, st.ytau)
        rec = dict(y=y, s=s, sig=sig, RG=lf['RG'], tb=lf['tb'], Enorm=lf['Enorm'], E=np.real(r['E']).tolist(),
                   E_imag=float(np.abs(np.imag(r['E'])).max()), holinfo=r['holinfo'], lam_h=lf['lam_h'],
                   M4_eig=lf['M4_eig'], gap=lf['gap'], u=lf['u'].tolist(), d=lf['d'].tolist(), yfit=(lf['y'], lf['s']),
                   phi_u=lf['phi_u'], sig_d=lf['sig_d'],
                   Mu=np.real(r['Mu']).tolist(), Md=np.real(r['Md']).tolist(),
                   fit_res=(abs(lf['y'] - y) + abs(lf['s'] - s), lf['yb'] - st.yb, lf['ytau'] - sig * st.ytau),
                   masses=dict(mt=(lf['RG'] + st.yt) * gr.V_EW, mb=abs(lf['yb']) * gr.V_EW, mtau=abs(lf['ytau']) * gr.V_EW),
                   b_charged_mR_max=float(np.abs(np.asarray(r['c_m'])[NN:]).max()), S4=True)
        rec['S3'] = bool(abs(lf['RG']) < 1e-4 and abs(lf['y'] - y) + abs(lf['s'] - s) < 1e-6)
        gw = r['gw']
        rec['GW'] = dict(conv=gw['conv'], mu_e=gw['mu_e'], B=gw['B'], v=gw['v'], MWR=gw['MWR'], A=gw['A'])
        gw_ok = gw['B'] > 0 and gw['MWR'] is not None
        rec['band'] = bool(gw_ok and BAND[0] <= gw['MWR'] <= BAND[1])
        rec['MWR_over_mR'] = None if not gw['MWR'] else gw['MWR'] / MR
        h = lf['h'].astype(complex); rdir = H.real_dir(h); c_m = np.asarray(r['c_m'])
        rec['grad_D5_charged'] = float(np.abs(c_m[NN:] @ S.gD5[NN:]).max())
        ge = np.asarray(gw['c_e']) @ S.gD5; ge = ge - (ge @ S.nD5) * S.nD5
        rec['tilt_D5'] = float(np.linalg.norm(ge))
        vr = np.asarray(S.M.B.val(rdir))
        rec['Lam_h_charged_part'] = float(c_m[NN:] @ vr[NN:])
        if gw_ok:
            ts = np.linspace(math.log(gw['mu_e']), math.log(Lb), 40)
            rec['Lh_min'] = min(float(r['sd'].sol(t) @ vr) for t in ts)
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
            g_m, fam_m = hs.unpack(r['su'].sol(math.log(st.mend)))
            V1, hmin = G.V1_heavy_E(hs, c_m, g_m, fam_m, gw['v'], rdir, lf['lam_h'], st.mend, np.zeros((2, 2)))
            a4, sp = L.GLH.quartic_coef(V1, gw['v'])
            out['dl_1loop'] = 4 * a4; out['dl_1loop_spread'] = 4 * sp; out['heavy_min'] = hmin
            lam = out['two_field'] + out['dl_mf'] + out['dl_1loop']
            out['lam_mR'] = lam
            Mh, lMt = G.Mh_of_at(lam, st.mend)
            out['Mh'] = Mh
            if Mh is not None:
                out['stability'] = G.stability_at(lMt, st.mend)
            if do_iv:
                try:
                    _, _, Ee, _ = VE.M4_parts(R, gw['c_e'])
                    iv = G.iv_at(hs, gw['c_e'], gw['g'], gw['fam'], gw, Ee)
                    rec['iv'] = {k: v for k, v in iv.items() if isinstance(v, (int, float, bool, np.floating))}
                except Exception as e:
                    rec['iv'] = dict(error=str(e))
        rec['match'] = out
        stb = out.get('stability')
        rec['C4'] = bool(out.get('Mh') is not None and SM_HIGGS[0] <= out['Mh'] <= SM_HIGGS[1] and stb is not None
                         and (stb['stable'] or stb['long_lived']))
        rec['C13'] = bool(rec['S3'] and rec.get('ORDER', {}).get('ok', False) and rec['band'])
        rec['all'] = bool(rec['C13'] and rec['C4'])
        rec['sec'] = round(time.time() - t0, 1)
        return rec


def solve_direction(CT, st, Lb, lN, bhat, sig, y0, s0, a_center=1.0, logf=None, record=True, do_order=True, do_iv=True):
    """the exact amplitude solve along b = a bhat (protocol s.3.2): brackets AMP_BRACKETS x a_center, then the
    log-spaced fallback scan AMP_SCAN x a_center; final fixed point (tol 1e-11); full record."""
    a = None; ys = None; info = {}
    for lo, hi in AMP_BRACKETS:
        try:
            a, ys = CT.solve_amp(st, Lb, lN, bhat, sig, lo * a_center, hi * a_center, y0, s0, logf=logf)
        except ValueError as e:
            info[f'{lo}-{hi}'] = str(e); a = None; continue
        if a is not None:
            break
        info[f'{lo}-{hi}'] = ys
    if a is None:
        amps = a_center * np.geomspace(AMP_SCAN[0], AMP_SCAN[1], AMP_SCAN[2])
        prev = None; st_ys = (y0, s0)
        for am in amps:
            lf, r = CT.fixed_point(st, Lb, CT.c0(lN, am * bhat), sig, *st_ys)
            if lf is None:
                prev = None; continue
            st_ys = (lf['y'], lf['s'])
            if prev is not None and prev[1] * lf['RG'] < 0:
                try:
                    a, ys = CT.solve_amp(st, Lb, lN, bhat, sig, prev[0], am, *prev[2], logf=logf)
                except ValueError as e:
                    info['scan_refine'] = str(e); a = None
                if a is not None:
                    break
            prev = (am, lf['RG'], (lf['y'], lf['s']))
        if a is None:
            return dict(fail='nobracket', info=info)
    c0 = CT.c0(lN, a * bhat)
    lf, r = CT.fixed_point(st, Lb, c0, sig, *ys, tol=1e-11)
    if lf is None:
        return dict(fail='fp-final ' + str(r), a=a)
    if not record:
        return dict(a=a, y=lf['y'], s=lf['s'], RG=lf['RG'], tb=lf['tb'], Enorm=lf['Enorm'])
    rec = CT.full_record(st, Lb, c0, sig, lf['y'], lf['s'], do_order=do_order, do_iv=do_iv)
    rec['a'] = a
    rec['b_nonzero'] = {int(NN + i): float(a * v) for i, v in enumerate(bhat) if v != 0}
    rec['b_maxabs'] = float(np.abs(a * np.asarray(bhat)).max())
    rec['amp_info'] = info
    return rec


def target_direction(CT, st, Lb, lN, sig, y, s, J=None):
    """E-2's direction: the 4 x 4 solve of J[:, SUB] b = vec(E_target) (GL-HE stage A), J = d E(m_R)/d b over JSET at
    (y, s) (computed here unless given), E_target = GL-HS's declared rank-one E at (y, s) on the 191 model, b = 0."""
    out = {}
    if J is None:
        rsp = CT.response(st, Lb, lN, y, s, CT.JSET, eps=EPSJ)
        J = rsp['J']; out['lin'] = rsp['lin']
    Jr = np.real(J); out['J_imag'] = float(np.abs(np.imag(J)).max())
    Et, info = CT.declared_target(st, Lb, lN, sig, y, s)
    cols = [CT.JSET.index(j) for j in CT.SUB]
    bsub, *_ = np.linalg.lstsq(Jr[:, cols], Et.reshape(-1), rcond=None)
    out['lstsq_res'] = float(np.linalg.norm(Jr[:, cols] @ bsub - Et.reshape(-1)) / np.linalg.norm(Et))
    bhat = np.zeros(KTOT - NN)
    for i, j in enumerate(CT.SUB):
        bhat[j - NN] = bsub[i]
    out.update(J=J, J_sv=np.linalg.svd(Jr, compute_uv=False).tolist(), E_target=Et, target_info=info, bhat=bhat)
    return out


def headline(OUT):
    """H* (protocol s.3.3): P1's feasible H records (the last), then P1's feasible grid records (M_h nearest 125.2),
    then the same for P2; else the controlled C1-C3 record (either point) with M_h nearest 125.2; else the E-2 record
    with S3 whose M_h is nearest 125.2."""
    recs = []
    for P in ('P1', 'P2'):
        f = pathlib.Path(OUT) / f'E2_{P}.jsonl'
        if f.exists():
            recs += [json.loads(l) for l in open(f)]
    mh = lambda r: (r['rec'].get('match') or {}).get('Mh')
    for P in ('P1', 'P2'):
        Hs = [r for r in recs if r['point'] == P and r['kind'] == 'H' and r['rec'].get('all')]
        if Hs:
            return Hs[-1]
        Gd = [r for r in recs if r['point'] == P and r['kind'] == 'grid' and r['rec'].get('all')]
        if Gd:
            return min(Gd, key=lambda r: abs(mh(r) - MH_TARGET))
    Cs = [r for r in recs if r['rec'].get('C13') and mh(r) is not None]
    if Cs:
        return min(Cs, key=lambda r: abs(mh(r) - MH_TARGET))
    Ss = [r for r in recs if r['rec'].get('S3')]
    if Ss:
        return min(Ss, key=lambda r: abs((mh(r) or 1e9) - MH_TARGET))
    raise RuntimeError('no E-2 record can serve as H*')


def summary(rec):
    mt = rec.get('match', {}) or {}
    stb = mt.get('stability') or {}
    iv = rec.get('iv') or mt.get('iv') or {}
    return dict(y=rec.get('y'), s=rec.get('s'), tb=rec.get('tb', rec.get('tanb')), E=rec.get('Enorm'), S3=rec.get('S3'),
                ORDER=(rec.get('ORDER') or {}).get('ok'), band=rec.get('band'), MWR=rec.get('MWR_over_mR'),
                Mh=mt.get('Mh'), lam=mt.get('lam_mR'), long_lived=stb.get('long_lived'), stable=stb.get('stable'),
                C4=rec.get('C4'), all=rec.get('all'), iv_CW=iv.get('Delta_iv_CW'), a=rec.get('a'), fail=rec.get('fail'))
