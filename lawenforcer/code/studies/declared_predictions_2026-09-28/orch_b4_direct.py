"""orch_b4_direct.py -- orchestrator, 28 Sep 2026 (pre-freeze drafting aid for the Test DIP B4 rule; not a frozen test).

Re-evaluates the B4 proton-decay counterfactual of protocol_v2.txt with the direct lattice form factor instead of the
tree-level chiral (BChPT) estimate. Source (web, 28 Sep 2026): Aoki, Izubuchi, Shintani, Soni, PRD 96 (2017) 014506,
arXiv:1705.01338: Gamma(N -> P + lbar) = m_N/(32 pi) [1 - (m_P/m_N)^2]^2 |sum_i C^i W0^i|^2 (their eq. 1);
W0(<pi0|(ud)_R u_L|p>) = -0.131(4)(13) GeV^2, W0(<pi0|(ud)_L u_L|p>) = 0.134(5)(16) GeV^2 at mu = 2 GeV (Table 4);
the authors state that the indirect (BChPT) method "works poorly" and overestimates the amplitude by 1.3-1.4.
The protocol_v2 formula [m_p/(32 pi f_pi^2)] alpha_H^2 A_R^2 (1+D+F)^2 |C|^2 with f_pi = 0.130 GeV corresponds to an
effective W0 = alpha_H (1+D+F)/f_pi = 0.251 GeV^2 (a further sqrt2 above the BChPT value alpha_H (1+D+F)/(sqrt2 f)).
"""
import math

HBAR, YR, PI = 6.582119569e-25, 3.15576e7, math.pi
mp, mpi0 = 0.938272, 0.134977
W0, AR = 0.131, 1.25
aH, fpi, DF = 0.0144, 0.130, 1.267
pref_dir = mp / (32 * PI) * (1 - (mpi0 / mp) ** 2) ** 2 * (W0 * AR) ** 2
pref_old = mp / (32 * PI * fpi ** 2) * aH ** 2 * AR ** 2 * (1 + DF) ** 2
print('effective W0 of the protocol_v2 formula: %.4f GeV^2; BChPT value alpha(1+D+F)/(sqrt2 f): %.4f GeV^2; direct %.3f'
      % (aH * (1 + DF) / fpi, aH * (1 + DF) / (math.sqrt(2) * fpi), W0))
print('rate ratio direct/protocol_v2 = %.4f (lifetimes x %.3f)' % (pref_dir / pref_old, pref_old / pref_dir))
tau = lambda C, pref: HBAR / (pref * C ** 2) / YR
mR, Lam = 4.51799e13, 1.3527e15
D7 = 2.4e34
for lab, Ml in (('C0 (m_R)', mR), ('V-mu x3 (3 m_R)', 3 * mR), ('V-mu /3 (m_R/3)', mR / 3)):
    yy = 1e-2
    t1 = tau(yy / Ml ** 2, pref_dir)
    t2 = tau(yy / 2 * (1 / Ml ** 2 - 1 / Lam ** 2), pref_dir)
    t = min(t1, t2)
    print('%-16s |yy\'| = 1e-2: route 1 %.3e yr, route 2 %.3e yr; D7/tau = %.1f; factor-100 rule %s (margin %.2f); '
          'factor-10 rule %s (margin %.1f)' % (lab, t1, t2, D7 / t, t < D7 / 100, D7 / 100 / t, t < D7 / 10, D7 / 10 / t))
for fac in (100, 10):
    Mmax = (1e-2 / math.sqrt(HBAR / (D7 / fac * YR * pref_dir))) ** 0.5
    print('factor %d: largest discriminating heavy-state scale (route 1) %.3e GeV = %.2f m_R' % (fac, Mmax, Mmax / mR))
b1 = math.sqrt(HBAR / (D7 * YR * pref_dir)) * mR ** 2
print("D7 alone at M_S = m_R requires |y y'| < %.2e (route 1)" % b1)
# error budget of the direct method (rate): hadronic |W0| 0.131 +- 0.0137 (stat+syst in quadrature) -> amplitude 10 %;
# running factor A_R = 1.25 taken with +-20 % in amplitude; O(1) operator normalisation (Clebsch, Fierz, sqrt2
# conventions) taken as a factor 2 in amplitude.
amp = math.sqrt(0.1 ** 2 + 0.2 ** 2)
print('rate uncertainty factor: hadronic+running (1 + %.2f)^2 = %.2f; with a factor 2 in amplitude: %.1f'
      % (amp, (1 + amp) ** 2, (1 + amp) ** 2 * 4))
