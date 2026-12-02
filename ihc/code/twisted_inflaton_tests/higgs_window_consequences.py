"""Consequences of the post-inflation Higgs window xi_H ~ -0.25 to -0.6 (higgs_postinflation_scan.log):
N*, n_s, r (paper 3's self-consistent reheating, as in higgs_stability_xi_test.py) and the thermal
leptogenesis margin through the full reheating history (as in leptogenesis_reheating.py)."""
import os, io, contextlib, numpy as np
here = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(here, '..', 'weyl_tests', 'reheating_selfconsistent.py')).read()
with contextlib.redirect_stdout(io.StringIO()):
    exec(src.split("for lab, kw in")[0])
lsrc = open(os.path.join(here, 'leptogenesis_reheating.py')).read().split('Ks = np.logspace')[0]
ns_ = {}
with contextlib.redirect_stdout(io.StringIO()):
    exec(lsrc, ns_)
Ks = np.logspace(np.log10(0.3), 2, 10)
Ms = np.logspace(np.log10(3e9), np.log10(5e10), 7)
print("xi_H    (1+6xi)^2  Gamma[GeV]  T_rh[GeV]   N*      n_s      r          thermal lepto margin (best M1)")
for xi in [0.0, -0.06, -0.25, -0.3, -0.4, -0.5, -0.6]:
    d = run(xiH=xi)
    G = ns_['Gamma0'] * (1 + 6 * xi) ** 2
    best, Mb = max((max(ns_['run'](M1, K, G)[0] for K in Ks), M1) for M1 in Ms)
    print("%+.2f   %6.2f     %8.3g    %.2e    %.2f   %.4f   %.2e    %.2f (%.1e GeV)"
          % (xi, (1 + 6 * xi) ** 2, d['G'], d['T'], d['N'], d['ns'], d['r'], best, Mb))
