"""Margin of thermal leptogenesis against xi_H between the Higgs-stability bound and minimal coupling.
Same equations as leptogenesis_reheating.py (full reheating history, Davidson-Ibarra eps, decays and
inverse decays). Higgs stability during inflation needs xi_H <~ -0.06 in paper 3's convention, or
-0.03 at the loose end of the Hawking-Moss estimate (higgs_stability_xi_test.py)."""
import numpy as np
src = open('leptogenesis_reheating.py').read().split('Ks = np.logspace')[0]
exec(src)
Ks = np.logspace(np.log10(0.3), 2, 12)
Ms = np.logspace(np.log10(2e9), np.log10(2e10), 9)
print("xi_H     T_rh [GeV]   best eta_B/eta_obs   at M1 [GeV]")
for xi in [-0.06, -0.05, -0.04, -0.03, -0.02, -0.01, 0.0, 0.05, 0.1]:
    G = Gamma0 * (1 + 6 * xi) ** 2
    best, Mb = max((max(run(M1, K, G)[0] for K in Ks), M1) for M1 in Ms)
    print("%+5.2f    %.2e     %.2f                 %.1e" % (xi, T_rh_of(G), best, Mb))
print("Note: xi_H > 0 makes the Higgs lighter than at minimal coupling during inflation (tachyonic for xi_H > 0).")
