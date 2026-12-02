"""sm_criticality_baseline.py -- the Standard Model's own Planck-scale criticality, as a calibration for Test M
(exploratory, not pre-registered; it cannot change any verdict).

Question. How much of Test M's agreement (M_t = 173.53 GeV at M_h = 125.20 GeV, one fitted parameter) is the Standard
Model's own near-criticality, and how much does the Pati-Salam completion move it?

Method.
- pt_engine.py is imported unchanged: Buttazzo et al. matching at mu = M_t (eqs. 55, 57-60) and the SM RGEs of their
  app. B at two and three loops. Its startup() is not called; its sha256 is printed for provenance.
- For each loop order and each Planck scale (reduced 2.435e18 GeV and 1.22e19 GeV):
  (a) M_t such that lambda(mu) = 0 with M_h = 125.20 GeV fixed;
  (b) the pair (M_t, M_h) such that lambda(mu) = 0 and beta_lambda(mu) = 0 (the SM's multiple-point point).
- Test M's central values are read from results/mp_run.json.
"""
import sys, math, json, hashlib, pathlib

HERE = pathlib.Path(__file__).resolve().parent
ROUTE = HERE.parents[2]                       # spectral_route_2026-09
sys.path.insert(0, str(ROUTE / 'scripts'))
import pt_engine as E                          # puts scripts/_deps on sys.path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve

IN = E.INPUTS


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def run_sm(Mt, Mh, mu_end, loops):
    c = E.buttazzo_couplings(Mt, Mh, IN['alphas'], IN['MW'])
    y0 = [c['g1'], c['g2'], c['g3'], c['yt'], c['lam']]
    sol = solve_ivp(lambda t, y: E.sm_rhs(t, y, loops=loops), (math.log(Mt), math.log(mu_end)), y0,
                    rtol=1e-10, atol=1e-12, method='DOP853')
    y = sol.y[:, -1]
    return y, E.sm_rhs(math.log(mu_end), y, loops=loops)[4]


def main():
    print(__doc__.split('\n')[0])
    print('pt_engine.py sha256 =', sha(ROUTE / 'scripts' / 'pt_engine.py'))
    print('python', sys.version.split()[0], 'numpy', np.__version__)
    print('inputs: M_h = %.2f GeV, alpha_s = %.4f, M_W = %.4f GeV, measured M_t = %.2f +- %.2f GeV' % (
        IN['Mh'], IN['alphas'], IN['MW'], IN['Mt'], IN['sMt']))
    out = {}
    for loops in (2, 3):
        for name, mu in (('reduced M_Pl 2.435e18', E.MPL_RED), ('M_Pl 1.22e19', E.MPL)):
            y, _ = run_sm(IN['Mt'], IN['Mh'], mu, loops)
            mt_crit = brentq(lambda Mt: run_sm(Mt, IN['Mh'], mu, loops)[0][4], 165.0, 180.0, xtol=1e-7)
            _, dl = run_sm(mt_crit, IN['Mh'], mu, loops)
            def lam_beta(v):
                yv, dv = run_sm(v[0], v[1], mu, loops)
                return [yv[4], dv]
            sol, info, ier, msg = fsolve(lam_beta, [171.0, 129.0], full_output=True, xtol=1e-12)
            mt_m, mh_m = sol
            print('  %d-loop, mu = %-22s: lambda(mu) at measured M_t %+.5f | lambda = 0 at M_h = 125.20 needs '
                  'M_t = %.3f GeV (beta_lambda there %+.1e) | lambda = beta = 0: M_t = %.2f, M_h = %.2f GeV%s' % (
                      loops, name, y[4], mt_crit, dl, mt_m, mh_m, '' if ier == 1 else ' [fsolve: %s]' % msg))
            out['%d-loop %s' % (loops, name)] = dict(lambda_at_measured=y[4], Mt_lambda0=mt_crit,
                                                     beta_at_lambda0=dl, MPP_Mt=mt_m, MPP_Mh=mh_m)
    tm = json.load(open(ROUTE / 'results' / 'mp_run.json'))['central']
    print('\nTest M central (results/mp_run.json): n* = %.4f, M_t = %.3f GeV at M_h = %.2f GeV' % (
        tm['n'], tm['Mt'], tm['Mh']))
    ref = out['3-loop reduced M_Pl 2.435e18']
    print('  against the SM with lambda = 0 at the same scale and the same M_h: %+.2f GeV' % (tm['Mt'] - ref['Mt_lambda0']))
    print('  against the measured top: %+.2f GeV' % (tm['Mt'] - IN['Mt']))
    print('  the SM multiple-point pair misses M_h by %+.2f GeV and M_t by %+.2f GeV' % (
        ref['MPP_Mh'] - IN['Mh'], ref['MPP_Mt'] - IN['Mt']))
    json.dump(dict(sm=out, testM=dict(n=tm['n'], Mt=tm['Mt'], Mh=tm['Mh'])),
              open(HERE / 'sm_criticality_baseline.json', 'w'), indent=1)
    print('written', HERE / 'sm_criticality_baseline.json')


if __name__ == '__main__':
    main()
