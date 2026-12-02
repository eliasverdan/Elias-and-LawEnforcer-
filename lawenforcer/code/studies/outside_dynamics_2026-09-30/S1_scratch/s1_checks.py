"""s1_checks.py -- exploratory scratch checks for the S1 scoping report (option 1: Planck-scale criticality).

NOT pre-registered; changes no verdict. It computes only:
  A. the PS Clebsch map n <-> r (T3A sec. 1.1: n = ((1-3r)/(1+r))^2) on the recorded n values;
  B. one-loop PS gauge coefficients b of several scalar contents (engine formula, pt_engine.ps_gauge_coeffs);
  C. couplings at k_tr read from the recorded (k_tr, n) map (results/pbm_curve_LRT.json), and where the
     heterotic string scale M_str = 5.27e17 g GeV (Kaplunovsky 1988, [L]) falls on it;
  D. Standard-Model-only calibrations (no PS content): lambda = beta_lambda = 0 at several scales, the SM
     multiple-point scale fitted to M_h, and lambda(m_R) = 0;
  E. arithmetic: the left-doublet vev a doublet carrier needs to reproduce Test BAU-S's type-II sizes, and the
     linear-seesaw analogue;
  F. arithmetic: a dimension-five Majorana operator suppressed by M_str.
It does NOT run the PS engine for any M_t or M_h of a PS model, and evaluates no T0 leptogenesis quantity.
"""
import sys, math, json, pathlib
HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]
sys.path.insert(0, str(SR / 'scripts'))
import pt_engine as E                      # side-effect free on import; startup() not called
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

IN = E.INPUTS
print(__doc__.split('\n')[0])
print('python', sys.version.split()[0], 'numpy', np.__version__)

# ---------------------------------------------------------------- A. Clebsch
print('\nA. Clebsch map n = ((1-3r)/(1+r))^2  [T3A 1.1]')
def r_of_n(n):
    s = math.sqrt(n)
    return (1 - s) / (3 + s), (1 + s) / (3 - s)      # branch y_nu/y_t = +sqrt(n), -sqrt(n)
for lab, n in (('map lower edge 10^16.12', 1.13), ('grid lower 10^16.25', 1.1955), ('10^17.0', 1.3663),
               ('10^17.5', 1.4475), ('map upper edge 10^17.77', 1.49), ('Test M n* (Mbar_Pl)', 1.55834),
               ('T4.P n* (M_Pl)', 1.604667), ('b-tau common n_btau', 2.3562)):
    rp, rm = r_of_n(n)
    print('  %-26s n = %.4f  sqrt(n) = %.4f  r(+) = %+.4f  r(-) = %+.4f  (y_nu3 = %.3f y_t)' % (lab, n, math.sqrt(n), rp, rm, math.sqrt(n)))
# down sector from T3A (iii): y_tau/y_b = 1.535 at m_R
yr = 1.535
print('  down sector: y_tau/y_b(m_R) = 1.535 -> r_d(+) = %+.4f' % ((1 - yr) / (3 + yr)))

# ---------------------------------------------------------------- B. gauge coefficients
print('\nB. one-loop PS b = (b4, bL, bR) (engine formula; complex multiplets mult 1, real 0.5)')
F = E.FERMIONS_PS
contents = {
    'LRT (Test M)': [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5), ('1', '3', '1', 0.5)],
    'LR0 (no triplets; level-one allowed)': [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1)],
    'LRT + Sigma(15,2,2) complex': [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5),
                                    ('1', '3', '1', 0.5), ('15', '2', '2', 1)],
    'LRT + Sigma(15,2,2) real': [('1', '2', '2', 1), ('4', '1', '2', 1), ('4', '2', '1', 1), ('1', '1', '3', 0.5),
                                 ('1', '3', '1', 0.5), ('15', '2', '2', 0.5)],
    'LD (Test LD, (10,1,3)+(10,3,1))': [('1', '2', '2', 1), ('10', '1', '3', 1), ('10', '3', '1', 1), ('1', '1', '3', 0.5),
                                        ('1', '3', '1', 0.5)],
    'MENU-LR (DIP/BAU)': [('1', '2', '2', 1), ('15', '2', '2', 1), ('6', '1', '1', 1), ('6', '1', '1', 1),
                          ('10', '1', '3', 1), ('10', '3', '1', 1)],
}
B = {}
for k, sc in contents.items():
    b, _ = E.ps_gauge_coeffs(F, sc)
    B[k] = b
    print('  %-38s b = (%+.4f, %+.4f, %+.4f)' % (k, *b))
db = B['LRT + Sigma(15,2,2) complex'] - B['LRT (Test M)']
print('  shift from a complex Sigma: (%+.4f, %+.4f, %+.4f)' % tuple(db))
# drafting estimate only: one-loop change of 1/alpha over ln(k/M_Sigma) for Sigma at m_R and k = Mbar_Pl, 10^17
for lab, lk in (('Mbar_Pl', math.log10(E.MPL_RED)), ('10^17.0', 17.0)):
    t = math.log(10 ** lk / 4.431e13)
    print('  drafting: Sigma at m_R, k = %-7s: Delta(1/alpha_a) = -Delta b t/2pi = (%+.2f, %+.2f, %+.2f) over t = %.2f e-folds'
          % (lab, *(-db * t / (2 * math.pi)), t))

# ---------------------------------------------------------------- C. map records
print('\nC. couplings at k_tr on the recorded fitted curve (results/pbm_curve_LRT.json; consistent points)')
d = json.load(open(SR / 'results' / 'pbm_curve_LRT.json'))
pts = dict(d['points']); pts['%.3f' % d['anchor']['logk']] = d['anchor']
rows = []
for key, p in pts.items():
    if not p.get('consistent'):
        continue
    y = p['y_ktr']; g4, gL = y[0], y[1]
    ainv4, ainvL = 4 * math.pi / g4 ** 2, 4 * math.pi / gL ** 2
    rows.append((p['logk'], p['n'], p['Mt'], g4, gL, y[3], y[4], y[5], ainv4 - ainvL, p['mR'], p['Lambda']))
rows.sort()
print('  log10k    n*     M_t     g4     gL=gR   y_t    y_nu   f     1/a4-1/aL   log10 M_str(g4..gL)')
for r in rows:
    ms_lo, ms_hi = math.log10(5.27e17 * r[3]), math.log10(5.27e17 * r[4])
    print('  %6.3f  %.4f  %7.3f  %.4f  %.4f  %.4f %.4f %.4f   %+6.2f      %.3f .. %.3f' % (r[0], r[1], r[2], r[3], r[4],
          r[5], r[6], r[7], r[8], ms_lo, ms_hi))
print('  Lambda (g4 = gL = gR crossing) on the curve: %.3e .. %.3e GeV' % (min(r[10] for r in rows), max(r[10] for r in rows)))

# ---------------------------------------------------------------- D. SM-only calibrations
print('\nD. Standard-Model-only calibrations (pt_engine SM RGEs and Buttazzo matching; 2 and 3 loops)')
def run_sm(Mt, Mh, mu_end, loops):
    c = E.buttazzo_couplings(Mt, Mh, IN['alphas'], IN['MW'])
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    sol = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=loops), (math.log(Mt), math.log(mu_end)), y0,
                    rtol=1e-10, atol=1e-12, method='DOP853')
    y = sol.y[:, -1]
    return y, E.sm_rhs(math.log(mu_end), y, loops=loops)[4]
for loops in (2, 3):
    print('  %d-loop:' % loops)
    for lab, mu in (('m_R 4.43e13', 4.431e13), ('Lambda_MENU 1.35e15', 1.3527e15), ('10^16.12', 10 ** 16.12),
                    ('10^16.57', 10 ** 16.57), ('10^17.0', 1e17), ('10^17.44 (M_str, g=0.52)', 5.27e17 * 0.52),
                    ('10^17.77', 10 ** 17.77), ('Mbar_Pl', E.MPL_RED)):
        def lb(v):
            yv, dv = run_sm(v[0], v[1], mu, loops)
            return [yv[4], dv]
        sol, info, ier, msg = fsolve(lb, [171.0, 127.0], full_output=True, xtol=1e-12)
        ylam, _ = run_sm(IN['Mt'], IN['Mh'], mu, loops)
        print('    mu* = %-26s lambda(mu*) at measured masses %+.5f | lambda = beta = 0: M_t = %.2f, M_h = %.2f%s'
              % (lab, ylam[4], sol[0], sol[1], '' if ier == 1 else ' [fsolve: %s]' % msg))
    # SM multiple-point scale fitted to M_h = 125.20
    def fit_mu(v):
        Mt, lg = v
        yv, dv = run_sm(Mt, IN['Mh'], 10 ** lg, loops)
        return [yv[4], dv]
    sol, info, ier, msg = fsolve(fit_mu, [171.0, 17.5], full_output=True, xtol=1e-12)
    print('    SM MPP with mu* fitted to M_h = 125.20: log10 mu* = %.3f, M_t = %.3f GeV (measured 172.57 +- 0.29)%s'
          % (sol[1], sol[0], '' if ier == 1 else ' [fsolve: %s]' % msg))
    # lambda(m_R) = 0 alone (the boundary a compactification at 1/R ~ m_R would supply, SM running below)
    for mR in (4.431e13, 4.518e13):
        mh = brentq(lambda Mh: run_sm(IN['Mt'], Mh, mR, loops)[0][4], 110.0, 150.0, xtol=1e-7)
        mt = brentq(lambda Mt: run_sm(Mt, IN['Mh'], mR, loops)[0][4], 160.0, 180.0, xtol=1e-7)
        print('    lambda(%.3e) = 0: M_h = %.2f GeV at M_t = 172.57, or M_t = %.2f GeV at M_h = 125.20' % (mR, mh, mt))

# ---------------------------------------------------------------- E. doublet-carrier type II
print('\nE. doublet carrier with exact P: vt/w = (v_L/v_R)^2 (heavy-mediator completion), v = 246.22 GeV')
w_dip = 1.1815567500730402e14          # Test BAU w (triplet normalisation, M_WR = gR w/sqrt2)
mR_dip, gR_dip = 4.5179895474961920e13, 0.5408
vR_dbl = 2 * mR_dip / gR_dip           # doublet normalisation, M_WR = gR v_R/2
print('  v_R(doublet) = 2 m_R/g_R = %.4e GeV' % vR_dbl)
for vt in (3.3e-11, 3.9e-11, 8.6e-11, 1.34e-10, 1.45e-10):
    vL = vR_dbl * math.sqrt(vt / w_dip)
    s = vL / E.V_EW
    txt = 'tan(theta) = %.2f, cos(theta) = %.3f, y_t^PS/y_t^SM = %.3f' % (s / math.sqrt(1 - s * s), math.sqrt(1 - s * s),
          1 / math.sqrt(1 - s * s)) if s < 1 else 'exceeds v'
    print('  vt = %.2e GeV -> v_L = %6.1f GeV, v_L/v = %.3f, sin^2 = %.3f; %s' % (vt, vL, s, s * s, txt))
print('  linear-seesaw analogue (singlet-fermion completion): m_lin ~ 2 (v_L/v_R) m_D3 per unit non-type-I mass')
for mneed in (1e-11, 2e-11, 5e-11):
    for mD3 in (79.82319316226037, 79.82319316226037 * math.sqrt(1.558)):
        vL = vR_dbl * mneed / (2 * mD3)
        print('    m_needed = %.0f meV, m_D3 = %5.1f GeV -> v_L = %5.1f GeV (sin^2 = %.4f)' % (mneed * 1e12, mD3, vL, (vL / E.V_EW) ** 2))

# ---------------------------------------------------------------- F. dimension-five Majorana at M_str
print('\nF. dimension-five Majorana operator suppressed by M_str (level-one string reading)')
w_M = 2 * 4.431e13 / 0.54086            # Test M w (M_WR = gR w/2)
for g in (0.47, 0.52):
    Ms = 5.27e17 * g
    MN = w_M ** 2 / Ms
    for n in (1.0, 1.558):
        mD3 = 0.46381 * math.sqrt(n) * 174.1   # Test M y_t(m_R) = 0.46381, v/sqrt2 = 174.1
        mnu = mD3 ** 2 / MN * 1e9 * 0.73      # eV, eta ~ 0.73
        print('  g = %.2f: M_str = %.2e, M_N ~ w^2/M_str = %.2e GeV, f_eff = M_N/w = %.1e; n = %.3f: m_nu3 ~ %.0f eV'
              % (g, Ms, MN, MN / w_M, n, mnu))
print('  Test M needs f(m_R) = 0.903 (M_N = 1.48e14 GeV); T3B: f ~ 0.41-0.44 already gives lambda_s(m_R) < 0.')
print('\ndone')
