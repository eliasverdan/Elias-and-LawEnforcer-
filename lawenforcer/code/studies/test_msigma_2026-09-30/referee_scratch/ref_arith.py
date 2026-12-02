"""Referee scratch: arithmetic only (no engine). Clebsch admixture r(n), the protocol's r^2, and the size of the
dropped Sigma-Yukawa loops relative to Phi's at maximal mixing: (15/8) (Y15/Y1)^2 with Y15 = 2 sqrt6 r Y1 cot(theta);
one-loop g_L lifts after the refit for M_Sigma < Lambda; the singlet mass ratio M_s/m_R = 2 sqrt(2 lam_s)/g_R."""
import math
for n in (1.13, 1.30, 1.49, 1.558, 2.0, 3.0, 4.0, 6.0):
    s = math.sqrt(n); r = (1 - s) / (3 + s)
    print('n = %.3f  r = %+.4f  r^2 = %.4f  45 r^2 (theta = 45 deg) = %.3f' % (n, r, r * r, 45 * r * r))
print('Clebsch: (2 sqrt6)^2 = %.1f ; x C2(4) = 15/8 -> %.1f' % (24.0, 24 * 15 / 8))
# one-loop refit lifts at log10 k = 16.25 (m_R = 4.500e13 from the map), g_L(LRT, k_tr) = 0.529856
k = 10 ** 16.25; mR = 4.500e13; g0 = 0.529856; a0 = 4 * math.pi / g0 ** 2
for lab, M in (('m_R', mR), ('10 m_R', 10 * mR), ('1e15', 1e15), ('3e15', 3e15), ('4e15', 4e15)):
    a = a0 - 5 / (2 * math.pi) * math.log(k / M)
    print('one-loop refit lift at 16.25, M_Sigma = %-7s %+.4f' % (lab, math.sqrt(4 * math.pi / a) / g0 - 1))
# one-loop Lambda shift (build report I3) and domain end
for lab, L in (('LRT', 28.78 / 8), ('central', 28.78 / (23 / 3.0))):
    print('%-8s ln(Lambda/m_R) = %.3f' % (lab, L))
gR = 0.54
for ls in (0.0008, 0.004, 0.011, 0.0199, 0.1585):
    print('lam_s(rm) = %.4f -> M_s/m_R = %.3f' % (ls, 2 * math.sqrt(2 * ls) / gR))
