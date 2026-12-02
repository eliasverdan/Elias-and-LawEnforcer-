"""tsc_common.py -- Test TSC (RESULTS_2026-11-30_testTSC_two_step_corner.md): Test A's spectral relations on the two-step
line, at the corner where g_3 = g_{B-L} = g_L = g_R meet (Lambda = M_C).

Test A (RESULTS_2026-09-24_predictive_tests.md; scripts/pt_engine.py, unchanged and imported) imposes the spectral
boundary conditions at Lambda with Pati-Salam running down to m_R (one step). Here Pati-Salam breaks to
G_3221 = SU(3) x SU(2)_L x SU(2)_R x U(1)_{B-L} at M_C = Lambda, and G_3221 runs down to m_R with the strict-K2 minimal
content (bidoublet + Delta_R(1,1,3) + Delta_L(1,3,1); obstruction audit's data line, b = (-7, -7/3, -7/3, 7)).

Reduced field set and conventions as Test A (pt_engine docstring): h = radial mode of h_u in the bidoublet, s = radial
mode of the neutral nu_R nu_R component of Delta_R, couplings y_t, y_nu, f, lam_h, lam_hs, lam_s; B-L normalised as
SU(4) (charge sqrt(3/8)(B-L)). One-loop coefficients in G_3221 (derivation in the protocol sec. 1.3):
  y_t:  9/2 T + N - (8 g3^2 + 9/4 gL^2 + 9/4 gR^2 + 1/4 gBL^2)
  y_nu: 5/2 N + 3 T + 1/2 F - (9/4 gL^2 + 9/4 gR^2 + 9/4 gBL^2)
  f:    4 F + 2 N - (9/2 gR^2 + 9/4 gBL^2)
  lam_h, as Test A (the bidoublet has no colour or B-L);
  lam_hs: lhs[12 lh + 6 ls + 8 lhs + 6 T + 2 N + 2 F - 6 C2h - 6 C2s] - 4 F N + 3 gR^4
  lam_s:  18 ls^2 + 8 lhs^2 + ls(4 F - 12 C2s) - 4 F^2 + 9 gR^4 + 18 gR^2 gBL^2 + 27/2 gBL^4
  C2h = 3/4 (gL^2 + gR^2), C2s = 2 gR^2 + 3/2 gBL^2  (boxes and Casimirs from tsc_boxes.py, controls passed).
Gauge: two-loop, general formula (as the record's two_step_line_2loop.py), with two-loop Yukawa feedback
  (2, 3/2, 3/2, 1/2) y_t^2 + (0, 1/2, 1/2, 3/2) y_nu^2 for (g3, gL, gR, gBL).
Matching at m_R (tree, as Test A's primary): 1/g1^2 = (3/5)/gR^2 + (2/5)/gBL^2, g2 = gL, g3 = g3, y_t continuous,
lam_SM = lam_h - lam_hs^2/lam_s.
"""
import sys
import math
import json
import time
import hashlib
import pathlib
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_engine as PT  # noqa: E402  (Test A's engine, unchanged; its startup() is not called)
import numpy as np  # noqa: E402
from scipy.optimize import root, brentq  # noqa: E402

PI, K1 = math.pi, 1.0 / (16 * math.pi ** 2)
ROOT = HERE.parent
PROTO = ROOT / 'RESULTS_2026-11-30_testTSC_two_step_corner.md'
MARKER = b'(Results follow below; nothing above this line was edited after the run.)'
EXPECTED_SHA = 'a478fd026725b219bbdaae73b4c732adfc8838011f78c1e27d7f9efa57b7f632'

# ------------------------------------------------------------------------------------------- G_3221 gauge coefficients
REP = {'SU3': {'1': (1, 0, 0), '3': (3, .5, 4 / 3), '3b': (3, .5, 4 / 3)},
       'SU2': {'1': (1, 0, 0), '2': (2, .5, .75), '3': (3, 2, 2)}}
CG = {'SU3': 3.0, 'SU2': 2.0, 'U1': 0.0}


def coeffs(factors, fermions, scalars):
    n = len(factors)
    b = np.array([-11 / 3 * CG[f] for f in factors])
    B = np.diag([-34 / 3 * CG[f] ** 2 for f in factors])
    for kind, lst in (('F', fermions), ('S', scalars)):
        for reps, mult in lst:
            data = [(1, r * r, r * r) if f == 'U1' else REP[f][r] for f, r in zip(factors, reps)]
            dims = [d[0] for d in data]
            S2 = [data[a][1] * np.prod([dims[c] for c in range(n) if c != a]) for a in range(n)]
            C2 = [d[2] for d in data]
            for a in range(n):
                if kind == 'F':
                    b[a] += mult * 2 / 3 * S2[a]
                    B[a, a] += mult * (2 * C2[a] + 10 / 3 * CG[factors[a]]) * S2[a]
                else:
                    b[a] += mult * 1 / 3 * S2[a]
                    B[a, a] += mult * (4 * C2[a] + 2 / 3 * CG[factors[a]]) * S2[a]
                for c in range(n):
                    if c != a:
                        B[a, c] += mult * (2.0 if kind == 'F' else 4.0) * C2[c] * S2[a]
    return b, B


qt = lambda bl: math.sqrt(3 / 8) * bl
LRF = ['SU3', 'SU2', 'SU2', 'U1']
LR_FERM = [(('3', '2', '1', qt(1 / 3)), 3), (('3b', '1', '2', qt(-1 / 3)), 3),
           (('1', '2', '1', qt(-1)), 3), (('1', '1', '2', qt(1)), 3)]
LR_SCAL = [(('1', '2', '2', 0.0), 1), (('1', '1', '3', qt(2)), 1), (('1', '3', '1', qt(2)), 1)]
S35 = math.sqrt(3 / 5)
SM_F = [((S35 / 6, '2', '3'), 3), ((-S35 * 2 / 3, '1', '3b'), 3), ((S35 / 3, '1', '3b'), 3), ((-S35 / 2, '2', '1'), 3),
        ((S35, '1', '1'), 3)]
SM_S = [((S35 / 2, '2', '1'), 1)]
SM_B_REF = np.array([[199 / 50, 27 / 10, 44 / 5], [9 / 10, 35 / 6, 12], [11 / 10, 9 / 2, -26]])
B1, B2 = coeffs(LRF, LR_FERM, LR_SCAL)
YUK2_T = np.array([2.0, 1.5, 1.5, 0.5])
YUK2_N = np.array([0.0, 0.5, 0.5, 1.5])


def g3221_rhs(t, y, P):
    """y = [g3, gL, gR, gBL, yt, ynu, f, lh, lhs, ls]."""
    g = np.array(y[:4])
    yt, yn, f, lh, lhs, ls = y[4:10]
    G = g * g
    T, Nn, F = yt * yt, yn * yn, f * f
    G3, GL, GR, GB = G
    two = K1 * K1 * (B2 @ G - YUK2_T * T - YUK2_N * Nn) if P['gl'] >= 2 else np.zeros(4)
    dg = g * G * (K1 * B1 + two)
    gq = 8 * G3 + 9 / 4 * GL + 9 / 4 * GR + 1 / 4 * GB
    gl = 9 / 4 * GL + 9 / 4 * GR + 9 / 4 * GB
    dyt = K1 * yt * (4.5 * T + Nn - gq)
    dyn = K1 * yn * (2.5 * Nn + 3.0 * T + 0.5 * F - gl)
    df = K1 * f * (4.0 * F + 2.0 * Nn - (4.5 * GR + 2.25 * GB))
    C2h = 0.75 * (GL + GR)
    C2s = 2.0 * GR + 1.5 * GB
    box_h = 3 / 8 * (2 * GL * GL + 2 * GR * GR + (GL + GR) ** 2)
    dlh = K1 * (24 * lh * lh + 2 * lhs * lhs + lh * (12 * T + 4 * Nn - 9 * GL - 9 * GR) - 6 * T * T - 2 * Nn * Nn + box_h)
    dlhs = K1 * (lhs * (12 * lh + 6 * ls + 8 * lhs + 6 * T + 2 * Nn + 2 * F - 6 * C2h - 6 * C2s) - 4 * F * Nn
                 + 3.0 * GR * GR)
    dls = K1 * (18 * ls * ls + 8 * lhs * lhs + ls * (4 * F - 12 * C2s) - 4 * F * F
                + 9.0 * GR * GR + 18.0 * GR * GB + 13.5 * GB * GB)
    return list(dg) + [dyt, dyn, df, dlh, dlhs, dls]


def boundary(g, n):
    """Test A's spectral boundary conditions (pt_engine.boundary_at_Lambda) with g3 = g4 = gBL = g at Lambda = M_C."""
    b = PT.boundary_at_Lambda(g, n)          # [g4, gL, gR, yt, ynu, f, lh, lhs, ls]
    return [b[0], b[1], b[2], b[0]] + b[3:]


def match_to_sm(y):
    g3, gL, gR, gB = y[:4]
    i1 = 0.6 / (gR * gR) + 0.4 / (gB * gB)
    lam = y[7] - y[8] ** 2 / y[9]
    return [1.0 / math.sqrt(i1), gL, g3, y[4], lam]


def default_cfg(**kw):
    cfg = dict(gl=2, sm_loops=2, qcd4=False, alphas=PT.INPUTS['alphas'], Mt_in=PT.INPUTS['Mt'], Mh_in=PT.INPUTS['Mh'],
               MW=PT.INPUTS['MW'], dlam=0.0, dyt=0.0, up=None, dlam_mR=0.0)
    cfg.update(kw)
    return cfg


def down_run(x, n, cfg, t_end=None, dense=False):
    """x = (ln m_R, ln(M_C/m_R), alpha_U^-1). Primary: Lambda = M_C. Variant V-UP (cfg['up'] = rho > 0):
    Lambda = M_C e^rho with Test A's PS 'general' segment (pt_engine.ps_rhs) from Lambda to M_C, then G_3221."""
    tR, u, aU = x
    tC = tR + u
    g = math.sqrt(4 * PI / aU)
    if t_end is None:
        t_end = math.log(cfg['Mt_in'])
    out = {}
    if cfg['up']:
        tL = tC + cfg['up']
        yps0 = PT.boundary_at_Lambda(g, n)
        P = dict(gl=cfg['gl'], content=PT.CONTENTS['general'], has_s=True, has_N=True)
        ps = PT.integrate(PT.ps_rhs, tL, tC, yps0, args=(P,))
        yc = ps.y[:, -1]
        y0 = [yc[0], yc[1], yc[2], yc[0]] + list(yc[3:])     # PS -> G_3221 at M_C: g3 = gBL = g4
        out['ps'] = ps
    else:
        y0 = boundary(g, n)
    seg = PT.integrate(g3221_rhs, tC, tR, y0, args=(dict(gl=cfg['gl']),), dense=dense)
    ym = list(seg.y[:, -1])
    ysm0 = match_to_sm(ym)
    ysm0[4] += cfg.get('dlam_mR', 0.0)        # V-TH: a shift of the matched quartic (threshold proxy)
    sm = PT.integrate(PT.sm_rhs, tR, t_end, ysm0, args=(cfg['sm_loops'], cfg['qcd4']), dense=dense)
    out.update(seg=seg, sm=sm, y_mR=ym, lam_match=ysm0[4], y_end=sm.y[:, -1])
    return out


def gauge_fit(n, cfg, guess):
    ainv_t, _ = PT.targets_alpha_inv(cfg)

    def res(x):
        g = down_run(x, n, cfg)['y_end'][:3]
        return 4 * PI / g ** 2 - ainv_t
    sol = root(res, guess, method='hybr', options=dict(xtol=1e-13, maxfev=400))
    r = res(sol.x)
    if np.max(np.abs(r)) > 1e-8:
        raise RuntimeError('gauge fit failed for n=%g: %s residual %s' % (n, sol.message, r))
    return sol.x, float(np.max(np.abs(r)))


GUESS0 = np.array([math.log(3.236e10), math.log(2.315e15 / 3.236e10), 4 * PI / 0.5385 ** 2])


def evaluate(n, cfg, guess=None, predict=True):
    x, gres = gauge_fit(n, cfg, GUESS0 if guess is None else guess)
    o = dict(n=n, x=x, gauge_residual=gres, mR=math.exp(x[0]), MC=math.exp(x[0] + x[1]), g=math.sqrt(4 * PI / x[2]))
    if not predict:
        return o
    tr = down_run(x, n, cfg, t_end=math.log(PT.INPUTS['MZ']), dense=True)
    ys = tr['sm'].sol(math.log(cfg['Mt_in']))
    Mh, Mt = PT.invert_pole(ys[4], ys[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])
    o.update(yt_Mt=float(ys[3]), lam_Mt=float(ys[4]), Mh=Mh, Mt=Mt, lam_match=tr['lam_match'],
             y_mR=[float(v) for v in tr['y_mR']])

    def sc(M):
        yy = tr['sm'].sol(math.log(M))
        return PT.invert_pole(yy[4], yy[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])[1] - M
    try:
        Msc = brentq(sc, 150.0, 220.0, xtol=1e-10)
        yy = tr['sm'].sol(math.log(Msc))
        o['Mh_sc'], o['Mt_sc'] = PT.invert_pole(yy[4], yy[3], cfg['alphas'], cfg['dlam'], cfg['dyt'])
    except ValueError:
        o['Mh_sc'] = o['Mt_sc'] = float('nan')
    # perturbativity / stability flags along the G_3221 segment
    Y = tr['seg'].y
    o['max_abs_coupling_3221'] = float(np.max(np.abs(Y[4:10])))
    o['min_lam_s_3221'] = float(np.min(Y[9]))
    return o


def fit_n(cfg, target=None, ngrid=None, log=print):
    target = PT.INPUTS['Mh'] if target is None else target
    ngrid = np.linspace(0.0, 3.0, 31) if ngrid is None else ngrid
    rows, guess = [], None
    for n in ngrid:
        r = evaluate(float(n), cfg, guess)
        guess = r['x']
        rows.append(r)
        log('  scan n=%.3f  m_R=%.4e  M_C=%.4e  g=%.5f  y_t(M_t)=%.5f  lam(M_t)=%.5f  M_h=%.3f  M_t=%.3f'
            % (n, r['mR'], r['MC'], r['g'], r['yt_Mt'], r['lam_Mt'], r['Mh'], r['Mt']))
    vals = [r['Mh'] - target for r in rows]
    roots = []
    for i in range(len(rows) - 1):
        if vals[i] * vals[i + 1] < 0:
            cache = {'x': rows[i]['x']}

            def fun(nn):
                rr = evaluate(nn, cfg, cache['x'])
                cache['x'] = rr['x']
                return rr['Mh'] - target
            ns = brentq(fun, rows[i]['n'], rows[i + 1]['n'], xtol=1e-9)
            roots.append(evaluate(ns, cfg, cache['x']))
    return roots, rows


def prefix_sha():
    b = PROTO.read_bytes()
    assert b.count(MARKER) == 1
    return hashlib.sha256(b[:b.index(MARKER) + len(MARKER)]).hexdigest()


def startup(script_file, dry=False):
    h = prefix_sha() if PROTO.exists() else None
    if not dry and (EXPECTED_SHA == 'TO_BE_FROZEN' or h != EXPECTED_SHA):
        raise SystemExit('ABORT: protocol prefix %s != EXPECTED_SHA %s' % (h, EXPECTED_SHA))
    print('Test TSC -- %s -- %s%s' % (pathlib.Path(script_file).name, time.strftime('%Y-%m-%d %H:%M:%S'),
                                      ' -- DRY' if dry else ''), flush=True)
    print('frozen_prefix_sha256 %s ; EXPECTED_SHA %s' % (h, EXPECTED_SHA), flush=True)
    for f in (script_file, __file__, HERE / 'pt_engine.py', HERE / 'tsc_boxes.py'):
        p = pathlib.Path(f).resolve()
        print('sha256 %s = %s' % (p.name, hashlib.sha256(p.read_bytes()).hexdigest()), flush=True)
    return h
