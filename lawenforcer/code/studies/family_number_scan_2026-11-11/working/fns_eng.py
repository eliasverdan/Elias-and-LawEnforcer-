"""Scoping FNS, engine side (machinery). GL-JN's engine (gljn_eng.py on glhe_lib.py) with N families.

Nothing outside this folder is edited: module attributes are set in this process only, as gljn_eng.py does.
Where the family number enters the engine, and what is set here (found by reading the code, 11 Nov):
  1. gauge one-loop coefficients above m_R: gls_rg.GLS.gauge_b has S2F = 3 * 2.0 (as w1_rg.py). Set: R.hs.b and
     R.S.b get b_a(N) = b_a(3) - (4/3)(N - 3) (engine sign: 16 pi^2 dg/dt = -b g^3).
  2. the family list: glhs_lib.HS.run_up (range(3), reshape(3, 3)), HS.unpack (nf = 3), glw_lib.FastBeta.beta
     (reshape(3, ns)), gljn_eng.record (fam[2] = the third family). NOT changed: the engine keeps three slots. A
     family whose f, y, s are zero is inert in the Yukawa and quartic beta functions and in the one-loop potential
     (every term is a product of its couplings), so
       N > 3: the added families have f = y = s = 0 and enter through the gauge coefficients only;
       N = 2: slot 1 gets f_1 = 0; N = 1: slots 1 and 2 get f = 0.
  3. the matching data at m_R: gls_rg.G0, MR, YT, YB, YTAU (three-family SM running). Set: a glhs_lib.Setting with
     g0, mend, yt, yb, ytau from fns_sm.point(N); glhe_lib.YT, YB, YTAU, MR, BAND; the default arguments of
     glhs_lib.branch_data.
  4. the SM running of lambda below m_R: glh_lib.beta_sm (three families) and glh_lib.sm_init. Set to
     fns_sm.beta_sm_N and fns_sm.sm_init_N.
  5. two-loop gauge above m_R (glw_lib.Gauge2L, nfam = 3): not used by GL-JN's chain; used here in F1 only, through
     twoloop.GaugeData(..., nfam = N).
"""
import sys, math, json, pathlib
sys.dont_write_bytecode = True
import numpy as np
import fns_sm as FS
import gljn_eng as EN
import gljn_common as CM

HE = EN.HE; G = HE.G; L = HE.L; gr = HE.gr
_ORIG = {}
C1 = dict(p=dict(pF=0.3, q=3.0, sAF=1.0, sAS=1.0, sFS=1.0), a=0.8119270816898014, y=0.5128239918370594,
          s=0.006668362782939359, f=[4.598640106487041e-10, 0.000599388008816293, 0.07454781433223111], Lb=1.5e15)
C1_FILE = pathlib.Path(EN.__file__).resolve().parent / 'out' / 'S2_c1_it1.json'


def c1_boundary():
    d = json.loads(C1_FILE.read_text(encoding='utf-8'))
    fb = d['final_boundary']
    return dict(p=dict(fb['p']), bhat=np.array(fb['bhat'], float), a=float(fb['a']), y=float(fb['y']),
                s=float(fb['s']), f=[float(x) for x in d['f_in']], Lb=float(fb['Lb']))


def setup(R, N, f, Lb=1.5e15, mend='own', point=None):
    """the engine at N families (see the module text). f = the three Majorana couplings at m_R of the three slots.
    Returns (setting, point)."""
    hs = R.hs; S = R.S
    if not _ORIG:
        _ORIG.update(b=dict(hs.b), beta_sm=L.beta_sm, sm_init=L.sm_init, bd=G.branch_data.__defaults__,
                     YT=HE.YT, YB=HE.YB, YTAU=HE.YTAU, MR=HE.MR, BAND=HE.BAND)
    p = point or FS.point(N, mend)
    if not p['ok']:
        raise ValueError('no matching point at N = %d: %s' % (N, p.get('why')))
    for k in ('4', 'L', 'R'):
        hs.b[k] = _ORIG['b'][k] - 4.0 / 3.0 * (N - 3)
        S.b[k] = hs.b[k]
    f = [float(x) for x in f]
    if N == 2:
        f[0] = 0.0
    if N == 1:
        f[0] = 0.0; f[1] = 0.0
    fm = max(f)
    pat = 'FNS%d(' % N + ','.join('%.17g' % x for x in f) + ')'
    gr.PATS[pat] = tuple(x / fm for x in f)
    st = G.Setting(fm, pat, mend=p['mR'], g0=p['g0'], yt=p['yt'], yb=p['yb'], ytau=p['ytau'], label='N=%d' % N)
    HE.ST = st; HE.LB = float(Lb)
    HE.YT, HE.YB, HE.YTAU = p['yt'], p['yb'], p['ytau']
    HE.MR = p['mR']; HE.BAND = (0.6 * p['mR'], 1.7 * p['mR'])
    G.branch_data.__defaults__ = (p['yb'], p['ytau'])
    L.beta_sm = lambda t, y: FS.beta_sm_N(t, y, N)
    L.sm_init = lambda lam, **kw: FS.sm_init_N(lam, N, **kw)
    R.ev.cache.clear(); del R.ev.order[:]
    return st, p


def restore(R):
    if not _ORIG:
        return
    for k in ('4', 'L', 'R'):
        R.hs.b[k] = _ORIG['b'][k]; R.S.b[k] = _ORIG['b'][k]
    L.beta_sm = _ORIG['beta_sm']; L.sm_init = _ORIG['sm_init']; G.branch_data.__defaults__ = _ORIG['bd']
    HE.YT, HE.YB, HE.YTAU, HE.MR, HE.BAND = (_ORIG[k] for k in ('YT', 'YB', 'YTAU', 'MR', 'BAND'))
    EN.restore_setting()
    R.ev.cache.clear(); del R.ev.order[:]


def brief(rec):
    """the numbers of one gljn_eng.record that the report uses."""
    if not rec.get('adm'):
        return dict(adm=False)
    b = rec['base']; gw = b['GW']; m = b.get('match', {}); d = rec.get('dk1') or {}; ivf = rec.get('iv_full') or {}
    o = rec.get('order') or {}; st = (d.get('stability') or {})
    return dict(adm=True, conv=gw['conv'], k=rec.get('MWR_over_mR'), mu_e=gw['mu_e'], B=gw['B'], v=gw['v'],
                MWR=gw['MWR'], A=gw['A'], band=b.get('band'), RG=rec['yuk']['RG'], dy=rec['yuk']['dy'],
                ds=rec['yuk']['ds'], tb=rec['yuk']['tb'], Enorm=rec['yuk']['Enorm'], lam_h=rec['yuk']['lam_h'],
                S3=rec.get('N3_selfcons'), lam_mR=m.get('lam_mR'), Mh=rec.get('Mh'), Mh_dK1=rec.get('Mh_dK1'),
                dK1_over_K=d.get('dK1_over_K'), lam_dK1=d.get('lam_dK1'), long_lived=d.get('long_lived'),
                margin_min=st.get('margin_min'), Lam_h=m.get('Lam_h'), K=m.get('K'), two_field=m.get('two_field'),
                dl_1loop=m.get('dl_1loop'), Lh_min=b.get('Lh_min'), tilt_D5=b.get('tilt_D5'),
                iv_CW=ivf.get('CW'), iv_tree=ivf.get('tree'), order_isD5=o.get('isD5'), order_minV=o.get('minV'),
                kick_min=o.get('kick_min'), sph=o.get('sph_hess_min'), local_min=o.get('local_min'),
                N1=rec.get('N1'), N2=rec.get('N2') if o else None, N3=rec.get('N3'), N3_window=rec.get('N3_window'),
                N4=rec.get('N4') if ivf else None, M=(rec.get('majorana') or {}).get('M'),
                L_six=(rec.get('L_levels') or {}).get('six_M_over_MWR'), y=rec['y'], s=rec['s'])


def sph(R, rec_or_ce):
    """the spherical Hessian's lowest non-zero eigenvalue at D5 (one part of GL-JN's local-minimum check; cheap)."""
    ce = rec_or_ce
    return float(R.S.sph_hess_min(np.asarray(ce)))


def gw_ce(R, c0, y, s):
    r = HE.evaluate(R, c0, y, s, want_gw=True)
    return None if not r['adm'] else r['gw']


def dump(path, obj):
    return CM.dump(path, obj)
