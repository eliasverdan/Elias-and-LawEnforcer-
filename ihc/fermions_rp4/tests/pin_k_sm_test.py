"""Does RP^4 survive with Standard-Model fermions for EVERY pin+ counterterm k?

pin_k_test gives the light-fermion weight on RP^4, summed over the two pin+ structures:
    2|Pf| cos(pi (nu + 2n + 2k)/16),
nu = light Majoranas (Weyl = Majorana for a CP-invariant action), n = heavy Majoranas with
mass opposite to the regulator, k = explicit pin+ invertible term (Z16 label). pin_sm_test
evaluated the SM only at k = 0 (n = 0). Here k runs over Z16.

Sectors (pin_sm_test): with SU(2) holonomy +1 all fermions are on one structure (count nu);
with holonomy -1 the 24 doublet Weyl components are twisted (count nu - 48). k is a property of
the action, so it shifts both sectors equally. The Higgs determinants differ between the sectors:
Z_t^4/Z_u^4 = 0.653 at conformal coupling, and below 1 for every stable coupling (higgs_coupling_test).

Weight:
  with a Z2 or Z6 quotient (one sector):  W = cos(pi(nu+2k)/16) Z_u^4
  without the quotient (two sectors):     W = cos(pi(nu+2k)/16) Z_u^4 + cos(pi(nu-48+2k)/16) Z_t^4
"""
import numpy as np

ratio = 0.65293454          # Z_t^4/Z_u^4 at conformal coupling (pin_sm_test M6)
print("%-9s %-4s | %-22s | %-22s" % ("content", "k", "quotient: cos(pi(nu+2k)/16)", "no quotient: net / Z_u^4"))
zeros = {}
for label, nu in [("no nu_R", 45), ("with nu_R", 48)]:
    zeros[label] = []
    for k in range(16):
        c1 = np.cos(np.pi * (nu + 2 * k) / 16)
        c2 = np.cos(np.pi * (nu - 48 + 2 * k) / 16)
        net = c1 + c2 * ratio
        if abs(c1) < 1e-12:
            zeros[label].append(k)
        print("%-9s %-4d | %+22.5f | %+22.5f" % (label, k, c1, net))
    print()
print("Sectors always opposite: cos(pi(nu-48+2k)/16) = cos(pi(nu+2k)/16 - 3 pi) = -cos(pi(nu+2k)/16).")
print("So in both global forms the weight vanishes iff cos(pi(nu+2k)/16) = 0, i.e. nu + 2k = 8 mod 16.")
for label, ks in zeros.items():
    print("  %-9s: RP^4 weight vanishes for k in %s" % (label, ks if ks else "none (nu odd: nu + 2k is never 8 mod 16)"))
print("\nGeneral rule. nu = 45 + l, where l is the number of nu_R lighter than the saddle's H; heavier")
print("nu_R add an even amount (2n). The weight can vanish only if nu is even (l odd), and then only for")
print("one value of k mod 8. For l even (no nu_R, or two light ones) RP^4 survives for every k.")
print("k = 0 (no explicit pin+ term) is safe for every l:")
for l in range(4):
    print("  l = %d light nu_R: nu = %d, cos(pi nu/16) = %+.4f" % (l, 45 + l, np.cos(np.pi * (45 + l) / 16)))
