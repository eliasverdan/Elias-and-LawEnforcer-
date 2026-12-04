# Referee A, script 5. (i) exp(-2 pi/alpha) from the 1/alpha_L values that REPORT_NMIN s.3 cites
# (family_number_scan REPORT.txt Table 1, l.112-117, read by me at source); (ii) the same weight for SMALLER instantons,
# using the one-loop coefficient b_L of the same table (16 pi^2 dg/dt = -b g^3, b_L = -14/3 - 4N/3 < 0: NOT
# asymptotically free, so 1/alpha_L FALLS towards the ultraviolet and small instantons are LESS suppressed).
from math import pi, log, log10, exp
tab = {1: (54.40, 51.06, -6.000), 2: (48.69, 44.60, -7.333), 3: (42.97, 38.14, -8.667), 4: (37.26, 31.69, -10.000)}
mR, Lb, MP = 4.518e13, 1.5e15, 2.435e18
print('control: one-loop running reproduces the table\'s second column from the first: 1/a(mu) = 1/a(mR) + (b/2pi) ln(mu/mR)')
for N, (a_mR, a_Lb, b) in tab.items():
    print('   N = %d: predicted 1/alpha_L(1.5e15) = %.2f ; table %.2f' % (N, a_mR + b / (2 * pi) * log(Lb / mR), a_Lb))
print()
print('N | 1/alpha_L at Lambda_b | log10 exp(-2pi/alpha) | two instantons | 1/alpha_L at 1e16 | log10 | 1/alpha_L at M_Pl(red.) | log10')
for N, (a_mR, a_Lb, b) in tab.items():
    def a(mu): return a_Lb + b / (2 * pi) * log(mu / Lb)
    def l10(x): return -2 * pi * x / log(10)
    print('%d | %.2f | %.1f | %.1f | %.2f | %.1f | %.2f | %.1f' % (N, a_Lb, l10(a_Lb), 2 * l10(a_Lb), a(1e16), l10(a(1e16)),
                                                                 a(MP), l10(a(MP))))
print()
print('Instanton-size integral for a DIMENSIONLESS coupling: d rho/rho x exp(-2 pi/alpha(1/rho)) x (powers).')
print('With b < 0 the integrand grows as rho -> 0 like (1/rho)^{|b|}: it is dominated by the SMALLEST instantons the')
print('description allows, not by rho = 1/Lambda_b. Exponent |b_L| per unit of ln(1/rho):',
      {N: round(-v[2], 3) for N, v in tab.items()})
print('Ratio of the weight at M_Pl to the weight at Lambda_b: (M_Pl/Lambda_b)^|b| =',
      {N: '1e%.1f' % (-v[2] * log10(MP / Lb)) for N, v in tab.items()})
