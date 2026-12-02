"""The Higgs factor on RP^4 at minimal coupling (xi_H = 0, paper 3), with the quartic.

Under the CP-type identification the Higgs doublet splits into 2 untwisted and 2 twisted real
components (flat_sectors_test). At xi_H = 0 the Higgs is massless on the saddle (mu2 = 0); the two
untwisted components then have a constant (zero) mode, which the Gaussian cannot fix and the quartic
lambda (h1^2 + h2^2)^2 / 4 does. The twisted components have no constant mode (lowest eigenvalue 4).

  Higgs factor = Z_t^2 x [Z_u'^2 x zero-mode integral],
  zero-mode integral = int d^2h (Vol mu_R^2 / 2 pi) exp(-Vol lambda r^4 / 4)
                     = mu_R^2 sqrt(pi Vol / lambda) / 2         (unit radius, Vol(RP^4) = 4 pi^2 / 3),
  Z' = det'^(-1/2) by zeta functions over the non-constant modes (even l >= 2 untwisted, odd l twisted),
  ln Z' = zeta'(0)/2 + zeta(0) ln(mu_R R), with mu_R R = M/H = sqrt(48 beta) as in higgs_coupling_test.

Checks: (a) the factor is finite and positive for every lambda > 0, so it cannot cancel the RP^4
weight or change its sign; (b) the zeta(0) bookkeeping: the zero-mode measure carries mu_R^2, which
restores the mu_R dependence of the 2 removed modes; (c) continuity: at small mu2 > 0 the exact
zero-mode integral matches the Gaussian (mu2)^(-1) when the quartic is negligible.
"""
import mpmath as mp
mp.mp.dps = 30
J = 6

def zeta(s, mu2, a):
    nu2 = mp.mpf(9) / 4 - mu2
    tot = mp.mpf(0)
    for j in range(J):
        n = 2 * (j + a)
        tot += n * (n * n - mp.mpf(1) / 4) / 3 * (n * n - nu2) ** (-s)
    a2 = a + J
    for m in range(60):
        c = mp.binomial(-s, m) * (-nu2) ** m
        t1 = 2 ** (3 - 2 * s - 2 * m) * mp.zeta(2 * s + 2 * m - 3, a2)
        t2 = -mp.mpf(1) / 4 * 2 ** (1 - 2 * s - 2 * m) * mp.zeta(2 * s + 2 * m - 1, a2)
        tot += c * (t1 + t2) / 3
    return tot

def stats(mu2, a):
    h = mp.mpf(10) ** -12
    zp, zm = zeta(h, mu2, a), zeta(-h, mu2, a)
    return (zp + zm) / 2, (zp - zm) / (2 * h)

beta = mp.mpf('4.8e8'); muR = mp.sqrt(48 * beta); lnmuR = mp.log(muR)
Vol = 4 * mp.pi ** 2 / 3
a_u_nonconst, a_t = mp.mpf(7) / 4, mp.mpf(5) / 4      # even l >= 2 ; odd l

def lnZ(mu2, a):
    z0, zp = stats(mu2, a)
    return zp / 2 + z0 * lnmuR, z0

print("mu_R R = sqrt(48 beta) = %s,  Vol(RP^4) = %s" % (mp.nstr(muR, 6), mp.nstr(Vol, 8)))
lnZu1, z0u1 = lnZ(0, a_u_nonconst)
lnZt, z0t = lnZ(0, a_t)
z0u_full = stats(mp.mpf('1e-8'), mp.mpf(3) / 4)[0]
print("\nzeta(0): untwisted (all modes, mu2 -> 0) = %s ; untwisted without the constant mode = %s ; difference = %s (expect 1)"
      % (mp.nstr(z0u_full, 10), mp.nstr(z0u1, 10), mp.nstr(z0u_full - z0u1, 10)))
print("zeta(0) twisted = %s" % mp.nstr(z0t, 10))
print("\nHiggs factor at xi_H = 0 (2 untwisted + 2 twisted components):")
print("  %-8s %-16s %-16s %-16s %-14s" % ("lambda", "ln ZM (2 modes)", "2 ln Z_u'", "2 ln Z_t", "ln(factor)"))
for lam in ['0.001', '0.01', '0.13']:
    lam = mp.mpf(lam)
    lnZM = mp.log(muR ** 2 * mp.sqrt(mp.pi * Vol / lam) / 2)
    tot = lnZM + 2 * lnZu1 + 2 * lnZt
    print("  %-8s %-16s %-16s %-16s %-14s" % (mp.nstr(lam, 3), mp.nstr(lnZM, 8), mp.nstr(2 * lnZu1, 8), mp.nstr(2 * lnZt, 8), mp.nstr(tot, 8)))
print("  -> finite and real for every lambda > 0: the factor is positive and cannot cancel the weight.")

print("\nContinuity with the Gaussian: exact zero-mode integral against (mu2)^(-1) for 2 modes (lambda = 0.13)")
lam = mp.mpf('0.13')
for mu2 in ['1e-6', '1e-4', '1e-2', '0.05']:
    mu2 = mp.mpf(mu2)
    exact = (Vol * muR ** 2 / (2 * mp.pi)) * 2 * mp.pi * mp.quad(lambda r: r * mp.exp(-Vol * (mu2 * r ** 2 / 2 + lam * r ** 4 / 4)), [0, 1e-3, 1e-1, mp.inf])
    gauss = (mu2 / muR ** 2) ** -1
    print("  mu2 = %-7s exact/gaussian = %s" % (mp.nstr(mu2, 2), mp.nstr(exact / gauss, 6)))
print("  The quartic matters only where mu2 <~ sqrt(lambda / Vol); above that the Gaussian table applies.")
