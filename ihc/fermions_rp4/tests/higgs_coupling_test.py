"""
Higgs coupling check for 4e (pin_sm_test assumed a conformally coupled Higgs).
=============================================================================
In paper 2's Weyl-gauged theory a scalar of Weyl weight -1 enters through D phi, and Weyl invariance allows any
coefficient of |H|^2 R~ (as for Phi's eta). No mass term exists (Principle S), and the portal to Phi vanishes at
the hilltop Phi = 0. With -(1/2) xi_H |H|^2 R~ (Phi's sign convention, m_Phi^2/H^2 = -12 eta), the Higgs
fluctuation on the RP^4 saddle has  m_H^2 / H^2 = mu2 = -12 xi_H;  conformal coupling is mu2 = 2.
The Weyl-vector coupling of h is cubic (h^2 omega) at H = 0, so it does not enter at one loop.

H1  zeta functions of -Lap + mu2 on unit RP^4, untwisted (even l) and twisted (odd l) sectors:
      eigenvalue l(l+3) + mu2 = n^2 - nu2,  n = l + 3/2,  nu2 = 9/4 - mu2,  degeneracy n (n^2 - 1/4)/3.
    First J modes summed directly, the tail by binomial expansion into Hurwitz zetas (convergent for any mu2).
H2  ln Z_t - ln Z_u per real scalar, and zeta_t(0) - zeta_u(0), which multiplies ln(mu R). In paper 2 the
    renormalisation scale is a field, mu ~ M, and M R = M/H = sqrt(48 beta) ~ 1.5e5.
H3  Without the Z2/Z6 quotient the RP^4 weight is cos(pi nu/16) [Z_u^4 - Z_t^4] x common factors: it cancels
    only where Z_u = Z_t. Scan mu2 for such a point. With the quotient there is one sector and no cancellation.
"""
import mpmath as mp
mp.mp.dps = 30
J = 6

def zeta(s, mu2, a):
    nu2 = mp.mpf(9)/4 - mu2
    tot = mp.mpf(0)
    for j in range(J):                                   # explicit low modes
        n = 2*(j + a)
        tot += n*(n*n - mp.mpf(1)/4)/3 * (n*n - nu2)**(-s)
    a2 = a + J
    for m in range(60):                                  # tail n = 2(j + a2), j >= 0
        c = mp.binomial(-s, m)*(nu2)**m                  # (n^2 - nu2)^-s = sum C(-s,m)(-nu2)^m n^{-2s-2m}; (-1)^m from C with -nu2
        c = mp.binomial(-s, m)*(-nu2)**m
        t1 = 2**(3 - 2*s - 2*m)*mp.zeta(2*s + 2*m - 3, a2)
        t2 = -mp.mpf(1)/4*2**(1 - 2*s - 2*m)*mp.zeta(2*s + 2*m - 1, a2)
        tot += c*(t1 + t2)/3
    return tot

def stats(mu2, a):
    h = mp.mpf(10)**-12
    zp, zm = zeta(h, mu2, a), zeta(-h, mu2, a)
    return (zp + zm)/2, (zp - zm)/(2*h)

au, at = mp.mpf(3)/4, mp.mpf(5)/4
print("=" * 78); print(" H1  CHECKS"); print("=" * 78)
for mu2 in [2, 5]:
    for name, a in [("untwisted", au), ("twisted", at)]:
        direct = mp.nsum(lambda j: (2*(j+a))*((2*(j+a))**2 - mp.mpf(1)/4)/3*((2*(j+a))**2 - mp.mpf(9)/4 + mu2)**(-3), [0, mp.inf])
        print(f"  mu2 = {mu2}, {name:<9}: zeta(3) series {mp.nstr(zeta(3, mu2, a), 12)}  direct {mp.nstr(direct, 12)}")
z0u, zpu = stats(2, au); z0t, zpt = stats(2, at)
print(f"  conformal (mu2 = 2): zeta_u(0) = {mp.nstr(z0u, 10)}, zeta_t(0) = {mp.nstr(z0t, 10)}, "
      f"ln Z_t - ln Z_u = {mp.nstr((zpt - zpu)/2, 10)}  (pin_sm_test: -0.1065695997)")

print("\n" + "=" * 78); print(" H2/H3  SCAN OVER THE HIGGS COUPLING"); print("=" * 78)
beta = mp.mpf('4.8e8'); lnMR = mp.log(mp.sqrt(48*beta))
print(f"  ln(M R) = ln sqrt(48 beta) = {mp.nstr(lnMR, 6)}")
print(f"  {'mu2 = m_H^2/H^2':>16} {'xi_H':>8} {'dzeta(0)':>11} {'dlnZ (muR=1)':>13} {'dlnZ (mu=M)':>12} {'Z_t^4/Z_u^4 (mu=M)':>19}")
rows = []
for mu2 in [mp.mpf(x) for x in ['0.05', '0.1', '0.25', '0.5', '1', '1.5', '2', '3', '4', '6', '8', '12', '20', '40']]:
    z0u, zpu = stats(mu2, au); z0t, zpt = stats(mu2, at)
    dz0 = z0t - z0u
    d1 = (zpt - zpu)/2                                  # ln Z = zeta'(0)/2 + zeta(0) ln(mu R)
    dM = d1 + dz0*lnMR
    r = mp.e**(4*dM)
    rows.append((mu2, dM))
    print(f"  {mp.nstr(mu2, 4):>16} {mp.nstr(-mu2/12, 4):>8} {mp.nstr(dz0, 5):>11} {mp.nstr(d1, 6):>13} {mp.nstr(dM, 6):>12} {mp.nstr(r, 6):>19}")
sign_changes = [(rows[i][0], rows[i+1][0]) for i in range(len(rows)-1) if rows[i][1]*rows[i+1][1] < 0]
print(f"\n  sign changes of ln Z_t - ln Z_u (mu = M) between grid points: {[(mp.nstr(a,4), mp.nstr(b,4)) for a,b in sign_changes]}")
for a_, b_ in sign_changes:
    f = lambda x: (lambda u, t: (t[1]-u[1])/2 + (t[0]-u[0])*lnMR)(stats(x, au), stats(x, at))
    root = mp.findroot(f, ((a_ + b_)/2))
    print(f"  Z_t = Z_u at mu2 = {mp.nstr(root, 8)}  (xi_H = {mp.nstr(-root/12, 8)})")
print("""
  mu2 -> 0 (minimal coupling, xi_H -> 0): the untwisted sector has the constant mode with eigenvalue mu2 -> 0,
  so Z_u grows without bound (that mode is then set by the quartic, not the Gaussian) and Z_u >> Z_t.
  mu2 < 0 (xi_H > 0): the untwisted constant mode is unstable at the hilltop; the twisted sector is stable while
  mu2 > -4 (its lowest eigenvalue is 4 + mu2).""")
