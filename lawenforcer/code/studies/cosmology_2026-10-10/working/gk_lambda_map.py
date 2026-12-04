"""Map Giulini-Kiefer's Wheeler-DeWitt family onto the programme's spacetime DeWitt parameter (NOT a frozen protocol).

Giulini & Kiefer, Phys. Lett. A 193 (1994) 21 [gr-qc/9405040], eqs. (3)-(5), (8), (11):
  momentum metric  G^alpha_abcd = (1/2 sqrt h)(h_ac h_bd + h_ad h_bc - 2 alpha h_ab h_cd), GR alpha = 1/2;
  line element     G_beta^abcd dh_ab dh_cd with G_beta^abcd = (sqrt h/2)(h^ac h^bd + h^ad h^bc - 2 beta h^ab h^cd),
                   alpha + beta = 3 alpha beta, GR beta = 1;
  degenerate at beta = 1/3; indefinite (conformal mode negative) for beta > 1/3, where gravity attracts and a
  positive Lambda accelerates (their eq. 8); Friedmann: adot^2 / (2(3 alpha - 1)) = ... so G_cosmo = 2 G/(3 beta - 1);
  helium (Y = 0.22 +- 0.03, 1994): alpha in [0.40, 0.55].
On velocities the line element is tr(H^2) - beta (tr H)^2, i.e. the programme's lambda_3 = -beta.
The lapse reduction of cc_fibre_checks.py part C gives lambda_3 = lambda/(1+lambda), i.e. lambda = lambda_3/(1-lambda_3).
"""
from fractions import Fraction


def beta_of_alpha(a):
    return a / (3 * a - 1)


def lam4_of_lam3(l3):
    return l3 / (1 - l3)


def show(label, l3):
    l4 = lam4_of_lam3(l3)
    print('   %-44s lambda_3 = %+.4f  ->  lambda (spacetime fibre) = %+.4f' % (label, l3, l4))


print('Thresholds and GR point')
show('critical beta = 1/3 (GK degenerate point)', -1 / 3)
show('GR beta = 1', -1.0)
print('   (lambda = -1/4 is where the 4D trace direction is null and the fibre changes from (7,3) to (6,4))')
print()
print('Giulini-Kiefer 1994 helium estimate, alpha in [0.40, 0.55]')
for a in (0.40, 0.55):
    b = beta_of_alpha(a)
    show('alpha = %.2f (beta = %.3f)' % (a, b), -b)
print()
print('Expansion-rate bound written as G_cosmo / G_N = 2/(3 beta - 1) in [0.90, 1.13] (BBN-level, order of magnitude)')
for ratio in (0.90, 1.13):
    b = (2 / ratio + 1) / 3
    show('G_cosmo/G_N = %.2f (beta = %.4f)' % (ratio, b), -b)
print()
print('Exact: lambda = -1/2 <-> lambda_3 = %s ; lambda = -1/4 <-> lambda_3 = %s'
      % (Fraction(-1, 2) / (1 + Fraction(-1, 2)), Fraction(-1, 4) / (1 + Fraction(-1, 4))))
print()
print('Below lambda = -1 the lapse coefficient 4(1+lambda) is negative: lambda_3 = lambda/(1+lambda) > 1, beta < -1,')
print('so the reduced canonical metric is definite (GK repulsive side) while the 4D form is still (6,4):')
for lam in (-1.5, -2.0, -3.0):
    l3 = lam / (1 + lam)
    print('   lambda = %+.1f : lambda_3 = %+.3f, beta = %+.3f' % (lam, l3, -l3))
print()
print('For comparison, the record\'s restriction bridge (monolith prop:param, lambda = -alpha; Gate 588: a match to the')
print('ADM momentum co-metric): attraction alpha > 1/3 <=> lambda < -1/3; G_cosmo/G_N = 2(3 alpha - 1) = 2(-3 lambda - 1).')
for a in (0.40, 0.55):
    print('   helium alpha = %.2f -> lambda = %+.3f' % (a, -a))
for ratio in (0.90, 1.13):
    print('   G_cosmo/G_N = %.2f -> lambda = %+.4f' % (ratio, -(1 + ratio / 2) / 3))
print('   The two bridges agree at GR (lambda = -1/2) and disagree on -1/3 < lambda < -1/4 (attractive under the lapse')
print('   reduction, repulsive under the restriction).')
