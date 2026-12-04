"""srb_ma_lib.py -- the two-doublet (h_u, h_d) + singlet down-run for mechanism M-a of Test SRB.

PS phase: gauge (two-loop, coefficients of Test A's content from the engine; two-loop Yukawa trace 3/2(y_t^2+y_b^2) +
1/2(y_nu^2+y_tau^2) in each factor, f excluded as in Test A), one-loop Yukawas and quartics from the polynomials derived
and checked in srb_02_beta.py (srb_beta_coeffs.json, run 2).  Matching at m_R (tree): g's as the engine; the light
doublet h = c h_u~ + s h_d (c = cos beta, s = sin beta):
    y_t^SM = c y_t, y_b^SM = s y_b, y_tau^SM = s y_tau,
    lam^SM = lu c^4 + ld s^4 + l3 c^2 s^2 - (lhs c^2 + lds s^2)^2 / ls      (l4 drops on the light direction)
SM phase: the engine's two-loop sm_rhs (with y_b, y_tau when they are nonzero).  Pole masses read at mu = M_t.

BOUNDARY READINGS AT LAMBDA (physical Yukawas; derived in REPORT_SRB section 3; reduce to Test A at y_b = y_tau = 0):
  common:  g4 = gL = gR = g, f = 2g, ls = 8 g^2, l3 = 0, lds = 0,
           lu = (3 y_t^4 + y_nu^4)/(4 g^2), ld = (3 y_b^4 + y_tau^4)/(4 g^2), l4 = 2 (3 y_t^2 y_b^2 + y_nu^2 y_tau^2)/(4 g^2),
           lhs = 2 y_nu^2
  'P'  per-doublet trace (each doublet canonically normalised by its own kinetic term):
           3 y_t^2 + y_nu^2 = 4 g^2  and  3 y_b^2 + y_tau^2 = 4 g^2   (n = y_nu^2/y_t^2, nd = y_tau^2/y_b^2)
  'Q'  joint trace (the record's Sigma_16 = 4 g^2 imposed on the bidoublet couplings together):
           3 y_t^2 + y_nu^2 + 3 y_b^2 + y_tau^2 = 4 g^2 with y_b, y_tau inputs at Lambda
  'Qp' as Q, but ld and l4 in the per-doublet ratio form 4g^2(3+nd^2)/(3+nd)^2 and 8g^2(3+n nd)/((3+n)(3+nd)) (sensitivity)
  track_hd = False freezes ld, l3, l4, lds at 0 (Test A's prescription; control).
"""
import math, json
from fractions import Fraction
import numpy as np
from scipy.optimize import root, brentq
from scipy.integrate import quad
import srb_lib as L
E = L.E
PI = math.pi
K1 = E.K1
I = E.INPUTS
HERE = L.HERE
BC = json.loads((HERE / 'srb_beta_coeffs.json').read_text(encoding='utf-8'))
LAMS = ['lu', 'ld', 'l3', 'l4', 'lhs', 'lds', 'ls']
YS = ['yt', 'ynu', 'yb', 'ytau', 'f']
GS = ['g4', 'gL', 'gR']
NAMES = GS + YS + LAMS                      # state order (15)
IDX = {k: i for i, k in enumerate(NAMES)}


def _rat(x):
    fr = Fraction(x).limit_denominator(2000)
    assert abs(float(fr) - x) < 1e-9, (x, fr)
    return float(fr)


MONO_Q = [tuple(m) for m in BC['MONO_Q']]
CQ = np.array([[_rat(v) for v in BC['coeffs'][q]] for q in LAMS])          # 7 x 105
CY = np.array([[_rat(v) for v in BC['coeffs'][y]] for y in YS])            # 5 x 8
# monomial index arrays
_mq_kind = [m[0] for m in MONO_Q]
_mq_a = np.array([IDX[m[1]] for m in MONO_Q])
_mq_b = np.array([IDX[m[2]] for m in MONO_Q])
_pow_a = np.array([1 if k in ('L', 'LY', 'LG') else 2 for k in _mq_kind])
_pow_b = np.array([1 if k == 'L' else 2 for k in _mq_kind])
_iy = np.array([IDX[k] for k in YS + GS])
CONTENT = E.CONTENTS['composite']
B1, BAB = CONTENT['b'], CONTENT['bab']


def ps_rhs2(t, y, P):
    y = np.asarray(y)
    g4, gL, gR = y[0], y[1], y[2]
    G = y[:3] ** 2
    yt, ynu, yb, ytau = y[3], y[4], y[5], y[6]
    if P['gl'] >= 2:
        Y2 = 1.5 * (yt * yt + yb * yb) + 0.5 * (ynu * ynu + ytau * ytau)
        two = [K1 * K1 * (BAB[a][0] * G[0] + BAB[a][1] * G[1] + BAB[a][2] * G[2] - Y2) for a in range(3)]
    else:
        two = [0.0, 0.0, 0.0]
    dg = [y[a] * G[a] * (K1 * B1[a] + two[a]) for a in range(3)]
    sq = y[_iy] ** 2
    dyuk = K1 * y[3:8] * (CY @ sq)
    monos = (y[_mq_a] ** _pow_a) * (y[_mq_b] ** _pow_b)
    dq = K1 * (CQ @ monos)
    if not P['track_hd']:
        dq[1] = dq[2] = dq[3] = dq[5] = 0.0
    return np.concatenate([dg, dyuk, dq])


def boundary(g, n, reading, nd=1.0, yb0=0.0, ytau0=0.0, track_hd=True):
    G2 = g * g
    if reading == 'P':
        yt = 2 * g / math.sqrt(3 + n); ynu = math.sqrt(n) * yt
        yb = 2 * g / math.sqrt(3 + nd); ytau = math.sqrt(nd) * yb
    elif reading in ('Q', 'Qp'):
        yb, ytau = yb0, ytau0
        yt = math.sqrt((4 * G2 - 3 * yb * yb - ytau * ytau) / (3 + n)); ynu = math.sqrt(n) * yt
    elif reading == 'A':                    # Test A (control)
        yt = 2 * g / math.sqrt(3 + n); ynu = math.sqrt(n) * yt; yb = ytau = 0.0
    else:
        raise ValueError(reading)
    lu = (3 * yt ** 4 + ynu ** 4) / (4 * G2)
    ld = (3 * yb ** 4 + ytau ** 4) / (4 * G2)
    l4 = 2 * (3 * yt * yt * yb * yb + ynu * ynu * ytau * ytau) / (4 * G2)
    if reading == 'Qp':
        ndq = (ytau / yb) ** 2 if yb > 0 else nd
        ld = 4 * G2 * (3 + ndq ** 2) / (3 + ndq) ** 2
        l4 = 8 * G2 * (3 + n * ndq) / ((3 + n) * (3 + ndq))
    lhs = 2 * ynu * ynu
    if not track_hd:
        ld = l4 = 0.0
    return np.array([g, g, g, yt, ynu, yb, ytau, 2 * g, lu, ld, 0.0, l4, lhs, 0.0, 8 * G2])


class Traj:
    pass


def down_run2(x, n, beta, opt, t_end=None, dense=False):
    """x = (ln m_R, ln(Lambda/m_R), 1/alpha_U).  opt: reading, nd, yb0, ytau0, track_hd, gl, sm_loops, alphas."""
    tR, u, aU = x
    tL = tR + u
    g = math.sqrt(4 * PI / aU)
    y0 = boundary(g, n, opt['reading'], opt.get('nd', 1.0), opt.get('yb0', 0.0), opt.get('ytau0', 0.0),
                  opt.get('track_hd', True))
    P = dict(gl=opt.get('gl', 2), track_hd=opt.get('track_hd', True))
    ps = E.integrate(ps_rhs2, tL, tR, y0, args=(P,), dense=True)
    yp = ps.y[:, -1]
    c, s = math.cos(beta), math.sin(beta)
    g1, g2, g3 = E.match_ps_to_sm(yp[:3])
    lu, ld, l3, l4, lhs, lds, ls = yp[8:15]
    lam = lu * c ** 4 + ld * s ** 4 + l3 * c * c * s * s - (lhs * c * c + lds * s * s) ** 2 / ls
    ytS, ybS, ytauS = yp[3] * c, yp[5] * s, yp[6] * s
    if t_end is None:
        t_end = math.log(I['Mt'])
    ybt = (abs(ybS) > 0 or abs(ytauS) > 0)
    if ybt:
        sm = E.integrate(lambda t, yy: E.sm_rhs(t, yy, opt.get('sm_loops', 2), False, True), tR, t_end,
                         [g1, g2, g3, ytS, lam, ybS, ytauS], dense=dense)
    else:
        sm = E.integrate(E.sm_rhs, tR, t_end, [g1, g2, g3, ytS, lam], args=(opt.get('sm_loops', 2), False), dense=dense)
    tr = Traj()
    tr.x, tr.n, tr.beta, tr.ps, tr.sm, tr.yp, tr.lam_match, tr.ybt, tr.g = np.array(x), n, beta, ps, sm, yp, lam, ybt, g
    tr.tR, tr.tL = tR, tL
    return tr


def targets(opt):
    cfg = E.default_cfg(alphas=opt.get('alphas', I['alphas']))
    return E.targets_alpha_inv(cfg)[0]


def gauge_fit2(n, beta, opt, guess):
    tg = targets(opt)

    def res(x):
        tr = down_run2(x, n, beta, opt)
        return 4 * PI / tr.sm.y[:3, -1] ** 2 - tg
    sol = root(res, guess, method='hybr', options=dict(xtol=1e-13, maxfev=300))
    r = res(sol.x)
    if np.max(np.abs(r)) > 1e-8:
        raise RuntimeError('gauge fit failed: %s %s' % (sol.message, r))
    return sol.x


def evaluate2(n, beta, opt, guess):
    x = gauge_fit2(n, beta, opt, guess)
    tr = down_run2(x, n, beta, opt, t_end=math.log(I['MZ']), dense=True)
    alphas = opt.get('alphas', I['alphas'])

    def sc(M):
        yy = tr.sm.sol(math.log(M))
        return E.invert_pole(yy[4], yy[3], alphas)[1] - M
    Msc = brentq(sc, 100.0, 320.0, xtol=1e-11)
    yy = tr.sm.sol(math.log(Msc))
    Mh, Mt = E.invert_pole(yy[4], yy[3], alphas)
    yfix = tr.sm.sol(math.log(I['Mt']))
    out = dict(n=n, beta=beta, x=x, mR=math.exp(x[0]), Lambda=math.exp(x[0] + x[1]), g=math.sqrt(4 * PI / x[2]),
               Mh=Mh, Mt=Mt, lam_match=tr.lam_match, yp=tr.yp.tolist(), traj=tr)
    if tr.ybt:
        out['yb_SM'] = float(yfix[5]); out['ytau_SM'] = float(yfix[6])
    return out


def fit_n2(beta, opt, guess, nlo=0.0, nhi=3.0, ngrid=None, target=None):
    target = L.MH_T if target is None else target
    if ngrid is None:
        ngrid = np.linspace(nlo, nhi, 13)
    rows, gx = [], guess
    for n in ngrid:
        try:
            r = evaluate2(float(n), beta, opt, gx)
        except Exception as ex:
            rows.append(dict(n=float(n), error=str(ex))); continue
        gx = r['x']; rows.append(r)
    good = [r for r in rows if 'Mh' in r]
    br = None
    for a, b in zip(good[:-1], good[1:]):
        if (a['Mh'] - target) * (b['Mh'] - target) < 0:
            br = (a, b); break
    if br is None:
        return None, good
    cache = {'x': br[0]['x']}

    def fun(n):
        r = evaluate2(n, beta, opt, cache['x'])
        cache['x'] = r['x']
        return r['Mh'] - target
    ns = brentq(fun, br[0]['n'], br[1]['n'], xtol=1e-9)
    return evaluate2(ns, beta, opt, cache['x']), good


# ------------------------------------------------------------------------------------------------------------
# diagnostics: PS boundedness / perturbativity, neutrino mass
# ------------------------------------------------------------------------------------------------------------
def copositive3(A):
    a11, a22, a33 = A[0, 0], A[1, 1], A[2, 2]
    a12, a13, a23 = A[0, 1], A[0, 2], A[1, 2]
    if min(a11, a22, a33) < 0:
        return False
    s12, s13, s23 = a12 + math.sqrt(a11 * a22), a13 + math.sqrt(a11 * a33), a23 + math.sqrt(a22 * a33)
    if min(s12, s13, s23) < 0:
        return False
    tot = (math.sqrt(a11 * a22 * a33) + a12 * math.sqrt(a33) + a13 * math.sqrt(a22) + a23 * math.sqrt(a11)
           + math.sqrt(max(2 * s12 * s13 * s23, 0.0)))
    return tot >= 0


def ps_diag(tr):
    tt = np.linspace(tr.tL, tr.tR, 400)
    Y = tr.ps.sol(tt)
    bnd = True; min_margin = []
    for k in range(Y.shape[1]):
        lu, ld, l3, l4, lhs, lds, ls = Y[8:15, k]
        l3p = l3 + min(0.0, l4)
        A = np.array([[lu, l3p / 2, lhs / 2], [l3p / 2, ld, lds / 2], [lhs / 2, lds / 2, ls / 4]])
        ok = copositive3(A)
        bnd = bnd and ok
    S = tr.sm.sol(np.linspace(tr.sm.t[0], math.log(I['Mt']), 600))
    pert = (np.max(np.abs(Y[8:15])) < 4 * PI and np.max(np.abs(Y[3:8])) < math.sqrt(4 * PI)
            and np.max(np.abs(S[4])) < 4 * PI)
    return dict(PS_bounded=bool(bnd), perturbative=bool(pert), PS_max_lambda=float(np.max(np.abs(Y[8:15]))),
                PS_min_lu=float(np.min(Y[8])), PS_min_ld=float(np.min(Y[9])), PS_min_ls=float(np.min(Y[14])),
                PS_max_yuk=float(np.max(np.abs(Y[3:8]))), SM_min_lambda=float(np.min(S[4])))


def neutrino2(tr, MN_factor):
    """m_nu3^min with the light Higgs's nu coupling c*y_nu; M_N = MN_factor * f(m_R) * w, w = 2 m_R/gR(m_R)
    (composite carrier; MN_factor = 1 engine, 1/sqrt2 Ua-1).  eta_W: SM part from the SM trajectory, PS part with
    the engine's prescription (-3 gL^2 + 4 lam_light + 6 y_t(h)^2), lam_light = lu c^4 + ld s^4 + l3 c^2 s^2."""
    c, s = math.cos(tr.beta), math.sin(tr.beta)
    yp = tr.yp
    w = 2.0 * math.exp(tr.tR) / yp[2]
    MN = MN_factor * yp[7] * w
    tN = math.log(MN)
    tZ = math.log(I['MZ'])
    g_sm = lambda t: E.sm_weinberg_gamma(tr.sm.sol(t)[1], tr.sm.sol(t)[3], tr.sm.sol(t)[4])
    Ism = quad(g_sm, tZ, tr.tR, limit=200)[0]

    def g_ps(t):
        q = tr.ps.sol(t)
        lam_l = q[8] * c ** 4 + q[9] * s ** 4 + q[10] * c * c * s * s
        return K1 * (-3 * q[1] ** 2 + 4 * lam_l + 6 * (c * q[3]) ** 2)
    if tN > tr.tR:
        Ips = quad(g_ps, tr.tR, tN, limit=200)[0]
        ynuN = c * float(tr.ps.sol(tN)[4])
    else:
        Ips = 0.0; ynuN = c * yp[4]
    eta = math.exp(-(Ism + Ips))
    return dict(M_N=MN, y_nu_light=ynuN, eta=eta, m_nu3_eV=ynuN ** 2 * E.V_EW ** 2 / (2 * MN) * eta * 1e9)
