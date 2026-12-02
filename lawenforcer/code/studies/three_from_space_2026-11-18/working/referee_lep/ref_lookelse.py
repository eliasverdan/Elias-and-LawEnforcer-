# Referee, 19 Nov 2026. Look-elsewhere within the ring texture (task 4a): chance that one of its six solutions lands on
# the two predicted quantities by accident, under stated priors. Run: py -3.11 ref_lookelse.py > ref_lookelse_output.txt
# The six predictions (ref_core, set B): s13^2 = 0.018, 0.022, 0.038, 0.043, 0.079, 0.207; s23^2 = 0.08, 0.46, 0.11, 0.51, 0.06, 0.62.
# Errors: s13^2 measurement 0.00057, prediction (propagated from s12^2 and r, NuFIT 6.0) 0.00102 -> total 0.00117;
#         with the JUNO s12^2: prediction 0.00057 -> total 0.00081.  s23^2: 0.015 (one sigma), 3-sigma range [0.435, 0.585].
import numpy as np
rng = np.random.default_rng(0)
N = 2_000_000; NS = 6
obs13, obs23 = 0.02215, 0.470
PRIORS = {
 'A: s13^2 log-uniform [0.010, 0.25], s23^2 uniform [0, 0.7] (the span of the six)': lambda n: (np.exp(rng.uniform(np.log(0.010), np.log(0.25), n)), rng.uniform(0, 0.7, n)),
 'B: s13^2 uniform [0.010, 0.25], s23^2 uniform [0, 0.7]':                           lambda n: (rng.uniform(0.010, 0.25, n), rng.uniform(0, 0.7, n)),
 'C: s13^2 uniform [0.014, 0.045] (the four hierarchical solutions), s23^2 uniform [0, 0.7], 4 solutions': lambda n: (rng.uniform(0.014, 0.045, n), rng.uniform(0, 0.7, n)),
}
for sig13, lab in ((0.00117, 'NuFIT 6.0 errors'), (0.00081, 'with JUNO s12^2')):
    print('total error on s13^2: %.5f (%s)' % (sig13, lab))
    for name, draw in PRIORS.items():
        ns = 4 if name.startswith('C') else NS
        a13, a23 = draw(N * ns); a13 = a13.reshape(N, ns); a23 = a23.reshape(N, ns)
        chi = ((a13 - obs13) / sig13)**2 + ((a23 - obs23) / np.where(a23 > obs23, 0.017, 0.013))**2
        box = (np.abs(a13 - obs13) < 3 * sig13) & (a23 > 0.435) & (a23 < 0.585)
        print('   prior %s:' % name)
        print('      P(at least one solution inside the 3-sigma box)        = %.3f' % box.any(axis=1).mean())
        print('      P(best chi^2 <= 5.99, the 95%% acceptance for 2 dof)    = %.3f' % (chi.min(axis=1) <= 5.99).mean())
        print('      P(best chi^2 <= 1.14, as close as observed)            = %.4f' % (chi.min(axis=1) <= 1.14).mean())
print('Empirical alternative: see ref_family_output.txt and ref_family2_output.txt (fraction of all exact solutions of')
print('comparable textures that fall in the strict window).')
