"""
Weyl-vector (Proca) one-loop coefficient zeta(0) on S^4 and RP^4, spectral vs heat kernel (3 Oct 2026).
Covariant Stueckelberg form (the Stueckelberg scalar is the eaten dilaton): Z = det_1(Delta_1 + m^2)^(-1/2) det_0(-nabla^2 + m^2)^(+1/2).
Unit radius a = 1, x = m^2 a^2.  1-form spectrum on S^4: co-exact (l+1)(l+2), l>=1, deg l(l+3)(2l+3)/2;
exact forms d(Y_l), eigenvalue l(l+3), l>=1, cancel against the scalar determinant except the l = 0 mode.
Parity under the antipodal map: co-exact degree-l harmonic has parity (-1)^(l+1); exact forms inherit (-1)^l of Y_l.
So the untwisted Weyl vector on RP^4 keeps odd-l co-exact forms (l = 1: all ten Killing vectors) and even-l scalars.
"""
from mpmath import mp, zeta, mpf, nsum, inf
mp.dps = 30
def zeta0_spectral(x, parity=None):
    # zeta(0) of sum_l deg(l) (nu^2 - b)^(-s), nu = l + 3/2, deg = nu^3 - 9/4 nu, b = 1/4 - x; analytic continuation
    b = mpf(1)/4 - x
    if parity is None:                       # full S^4: nu = 5/2, 7/2, ...
        H = lambda s: zeta(s, mpf(5)/2); w = 1
    else:                                    # odd l only (l = 1, 3, ...): nu = 5/2 + 2j = 2 (j + 5/4)
        H = lambda s: 2**(-s)*zeta(s, mpf(5)/4); w = 1
    # sum deg nu^(-2s-2k): first piece H(2s+2k-3), second -9/4 H(2s+2k-1); pole residues of H at 1: 1 (full) or 1/2 (odd)
    res = 1 if parity is None else mpf(1)/2
    val = H(-3) - mpf(9)/4*H(-1) + (-mpf(9)/8*b + b**2/4)*res
    return val
def heat(x, frac=1):
    return frac*(-mpf(11)/30 + x + x**2/4) + 1     # zeta_T(0) = zeta_Proca(0) + 1 (the l=0 scalar mode)
print(" x = m^2 a^2   zeta_T(0) S^4: spectral  heat-kernel |  RP^4 (odd l): spectral  heat-kernel(half vol)")
for x in (mpf(0), mpf('0.5'), mpf(2), mpf(10), mpf(100)):
    sS = zeta0_spectral(x); hS = heat(x)
    sR = zeta0_spectral(x, 'odd'); hR = heat(x, mpf(1)/2)
    print(f"  {float(x):7.1f}   {float(sS):+.12f}  {float(hS):+.12f}  |  {float(sR):+.12f}  {float(hR):+.12f}")
print("""
  zeta_Proca(0) = zeta_T(0) - 1 (scalar l = 0 mode). Heat kernel for D = -nabla^2 + E:
    b4 = tr[(Riem^2 - Ric^2)/180 + (R/6 - E)^2/2 + Omega^2/12];  vector E = Ric + m^2, scalar E = m^2.
  => zeta_Proca(0; S^4) = -11/30 + x + x^2/4,  zeta_Proca(0; RP^4) = half the volume part, + zero-mode bookkeeping:
     on RP^4 the l = 0 scalar mode survives (even), so zeta_Proca(RP^4) = zeta_T(RP^4) - 1.""")
for x in (mpf(0), mpf(2)):
    print(f"  x = {float(x)}: zeta_Proca S^4 = {float(zeta0_spectral(x) - 1):+.6f},  RP^4 = {float(zeta0_spectral(x,'odd') - 1):+.6f}")
