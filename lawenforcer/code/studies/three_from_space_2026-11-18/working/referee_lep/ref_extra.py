# Referee, 19 Nov 2026. (a) the ring texture against the two-zero texture A1 of Frampton-Glashow-Marfatia
# (m_ee = m_emu = 0 with diagonal charged leptons); (b) sensitivity to the charged-lepton input.
# Run: py -3.11 ref_extra.py > ref_extra_output.txt
import numpy as np
from scipy.optimize import brentq
from ref_core import T, eig_sorted, angles
from ref_stats import pred, ME0
np.set_printoptions(linewidth=150, suppress=True)
s12c, rc = 0.308, 7.49e-5 / 2.513e-3
s13, s23, t0, a, c, Oe, O, wn = pred(s12c, rc, full=True)
mfl = Oe.T @ T(c) @ Oe; mfl = mfl / np.abs(wn).max()
print('(a) The surviving solution in the FLAVOUR basis (rows/columns e, mu, tau; units of m3):'); print(np.round(mfl, 4))
print('    m_ee/m3 = %.4f, m_emu/m3 = %.4f, m_etau/m3 = %.4f, m_mumu/m3 = %.4f, m_mutau/m3 = %.4f, m_tautau/m3 = %.4f'
      % (mfl[0, 0], mfl[0, 1], mfl[0, 2], mfl[1, 1], mfl[1, 2], mfl[2, 2]))
print('    charged-lepton rotation O_e (columns e, mu, tau in the basis 1, p, p^2):'); print(np.round(Oe, 4))
def U_std(s12, s13, s23, cd):
    s1, s2, s3 = np.sqrt(s12), np.sqrt(s13), np.sqrt(s23); c1, c2, c3 = np.sqrt(1 - s12), np.sqrt(1 - s13), np.sqrt(1 - s23)
    return np.array([[c1 * c2, s1 * c2, s2 * cd], [-s1 * c3 - c1 * s3 * s2 * cd, c1 * c3 - s1 * s3 * s2 * cd, s3 * c2],
                     [s1 * s3 - c1 * c3 * s2 * cd, -c1 * s3 - s1 * c3 * s2 * cd, c3 * c2]])
def r_A1(s12, s13, s23, cd):
    U = U_std(s12, s13, s23, cd)       # real case: m_ee = sum U_ei^2 mu_i = 0, m_emu = sum U_ei U_mui mu_i = 0, mu_3 = 1
    A = np.array([[U[0, 0]**2, U[0, 1]**2], [U[0, 0] * U[1, 0], U[0, 1] * U[1, 1]]]); b = -np.array([U[0, 2]**2, U[0, 2] * U[1, 2]])
    mu = np.linalg.solve(A, b); return (mu[1]**2 - mu[0]**2) / (1 - mu[0]**2), mu
print('\n    Texture A1 (exact, real, diagonal charged leptons): s13^2 required by r = %.5f and s12^2 = %.3f' % (rc, s12c))
for s23v in (0.4558, 0.470, 0.561):
    for cd in (1, -1):
        try:
            x = brentq(lambda z: r_A1(s12c, z, s23v, cd)[0] - rc, 0.005, 0.08); mu = r_A1(s12c, x, s23v, cd)[1]
            print('      s23^2 = %.4f, delta = %s: s13^2 = %.5f  (m1/m3 = %+.4f, m2/m3 = %+.4f)' % (s23v, '0 ' if cd > 0 else 'pi', x, mu[0], mu[1]))
        except Exception as e: print('      s23^2 = %.4f, delta = %s: no root in [0.005, 0.08]' % (s23v, '0 ' if cd > 0 else 'pi'))
lead = lambda s13v, s23v: s13v * s23v / (1 - s23v) * abs(s12c / (1 - s12c) - (1 - s12c) / s12c)
print('    FGM leading-order relation R = s13^2 tan^2(th23) |tan^2(th12) - cot^2(th12)| at the observed angles:')
for s23v in (0.4558, 0.470, 0.561): print('      s23^2 = %.4f, s13^2 = 0.02215: R = %.5f (observed r = %.5f)' % (s23v, lead(0.02215, s23v), rc))
print('    ring solution: m1/m3 = %+.4f, m2/m3 = %+.4f' % (wn[0] / wn[2], wn[1] / wn[2]))

print('\n(b) Charged-lepton input: running masses at M_Z (0.48657, 102.718, 1746.24 MeV) against pole masses')
for name, ME in (('running at M_Z', ME0), ('pole masses (0.51100, 105.658, 1776.86)', np.array([0.51100, 105.658, 1776.86])),
                 ('M_Z values with m_tau +- 1 %', ME0 * np.array([1, 1, 1.01]))):
    p = pred(s12c, rc, ME); print('    %-40s m_e/m_mu %.6f m_mu/m_tau %.6f -> s13^2 %.5f, s23^2 %.4f' % (name, ME[0] / ME[1], ME[1] / ME[2], p[0], p[1]))
