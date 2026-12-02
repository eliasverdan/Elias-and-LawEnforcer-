"""referee_cosmo_prior_toy.py -- pre-freeze referee, 28 Sep 2026. NOT a frozen test; a toy, not a data analysis.

Question: is the data sheet's "m_lightest < 0.023 eV (95 %) with the oscillation prior" inconsistent with the DESI DR2
LambdaCDM bound Sigma < 0.0642 eV (95 %, prior Sigma > 0), as design.txt sec. 0.5 and Z2 claim?
Toy: a Gaussian likelihood in Sigma with mean mu and width sigma, tuned so that the Sigma > 0 prior gives the 95 %
upper limit 0.0642 eV. With the normal-ordering prior (Sigma >= Sigma_min(NO)) the 95 % limit is then computed, and
converted to m_lightest with the NuFIT 6.0 IC24 NO splittings. Also: the V-MIN proton-decay counterfactual numbers.
"""
import math
from statistics import NormalDist

N = NormalDist()
DM21, DM31 = 7.49e-5, 2.513e-3
SMIN = math.sqrt(DM21) + math.sqrt(DM31)


def sig_no(m1):
    return m1 + math.sqrt(m1 ** 2 + DM21) + math.sqrt(m1 ** 2 + DM31)


def m1_of(S):
    lo, hi = 0.0, 0.5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if sig_no(mid) < S else (lo, mid)
    return 0.5 * (lo + hi)


def upper95(mu, s, t):
    q = 1 - N.cdf((t - mu) / s)
    return mu + s * N.inv_cdf(1 - 0.05 * q)


print('Sigma_min(NO) = %.5f eV' % SMIN)
for mu in (0.0, -0.02, -0.05):
    lo, hi = 1e-4, 0.5
    for _ in range(200):
        s = 0.5 * (lo + hi)
        lo, hi = (s, hi) if upper95(mu, s, 0.0) < 0.0642 else (lo, s)
    s = 0.5 * (lo + hi)
    S95 = upper95(mu, s, SMIN)
    print('toy likelihood mu = %+.3f eV, sigma = %.4f eV: 95%% limit with prior Sigma>0 = %.4f eV; with NO prior'
          ' Sigma >= %.4f: Sigma < %.4f eV, i.e. m_lightest < %.4f eV' % (mu, s, upper95(mu, s, 0.0), SMIN, S95, m1_of(S95)))
print('-> a 95%% bound with the oscillation prior is weaker than the Sigma>0-prior bound applied as a hard cut inside'
      ' the NO region (m_1 < %.2e eV); the two numbers are not inconsistent.' % m1_of(0.0642))

# V-MIN counterfactual: S at Lambda(V-MIN, one loop) = 9.478e14 GeV (theory_lambda_run1_output.txt)
tau_mR = 9.45e25            # yr at |y y'| = 1, M_S = m_R = 4.518e13 (referee_protocol_checks run1 (F))
for M, lab in ((9.478e14, 'Lambda(V-MIN, 1 loop)'), (1.3527e15, 'Lambda(MENU-LR, 2 loops)')):
    r = (M / 4.51799e13) ** 4
    print('M_S = %s = %.3e GeV: tau(|yy\'| = 1) = %.2e yr ; tau(|yy\'| = 1e-2) = %.2e yr ; D7 = 2.4e34, D7/100 = 2.4e32'
          % (lab, M, tau_mR * r, tau_mR * r * 1e4))
print('largest M_S that is DISCRIMINATING under the B4 rule (|yy\'| = 1e-2, tau < 2.4e32 yr): %.2e GeV'
      % (4.51799e13 * (2.4e32 / (tau_mR * 1e4)) ** 0.25))
print('largest M_S that is DISCRIMINATING under the sec. 1.4 rule (couplings <= 1, tau < 2.4e34 yr): %.2e GeV'
      % (4.51799e13 * (2.4e34 / tau_mR) ** 0.25))
print('done')
