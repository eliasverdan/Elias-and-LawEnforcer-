"""T4, B1-origin scoping (8 Nov 2026): where do g_4 and g_L = g_R meet with GL-W's content above m_R?
The comparison rule was written into ../SCOPING_REPORT.txt at 2026-11-08T16:22:23Z, before this script existed
(witness: T4_RULE_WITNESS.txt, sha256 e25612ec...432bb).

Own implementation (no record code imported):
- group theory of SU(4) x SU(2)_L x SU(2)_R from dimension, Dynkin index and Casimir tables (checked: SM b and B_ab);
- one loop: closed form 1/alpha_a(mu) = 1/alpha_a(m_R) - (b_a / 2 pi) ln(mu/m_R) with 16 pi^2 dg/dt = -b g^3;
- two loops: the standard Machacek-Vaughn product-group gauge terms, (16 pi^2)^2 dg_a/dt = g_a^3 sum_b B_ab g_b^2, plus
  the third-family Dirac Yukawa exactly as the record's W2 code treats it (Y_a = 4 y^2 for all three factors, y run at
  one loop with W2's beta), because the rule allows only the Yukawa terms the record's code has.
Inputs (W1's matching, record): m_R = 4.518e13 GeV, g_4 = 0.568090, g_L = g_R = 0.540755, y = 0.458480.
Contents: K1 = W1 (B2: complex (10,1,3), (10b,3,1), (1,2,2)); K3 = GL-W's B2 + Sigma (adds complex (15,2,2)).
Controls: SM one- and two-loop coefficients; W2's printed M_U for K1 and K3 (w2_scales_run1_output.txt).
"""
import sys, math, json
from fractions import Fraction as Fr
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi
K16 = 16 * PI * PI


def S2(rep, a):
    """Dynkin index of factor a times the dimension under the other factors."""
    out = rep[a][1]
    for b, r in enumerate(rep):
        if b != a:
            out *= r[0]
    return out


def coeffs(CG, weyl, cscal):
    """CG: adjoint Casimirs; weyl / cscal: lists of (rep, multiplicity), rep = list of (dim, T, C2) per factor.
    Returns b (16 pi^2 dg/dt = -b g^3) and B ((16 pi^2)^2 dg_a/dt = g_a^3 sum_b B_ab g_b^2)."""
    n = len(CG)
    b = [Fr(11, 3) * CG[a] - Fr(2, 3) * sum(m * S2(r, a) for r, m in weyl) - Fr(1, 3) * sum(m * S2(r, a) for r, m in cscal)
         for a in range(n)]
    B = [[Fr(0)] * n for _ in range(n)]
    for a in range(n):
        for c in range(n):
            if a == c:
                v = -Fr(34, 3) * CG[a] ** 2
                v += sum(m * S2(r, a) * (Fr(10, 3) * CG[a] + 2 * r[a][2]) for r, m in weyl)
                v += sum(m * S2(r, a) * (Fr(2, 3) * CG[a] + 4 * r[a][2]) for r, m in cscal)
            else:
                v = sum(m * S2(r, a) * 2 * r[c][2] for r, m in weyl) + sum(m * S2(r, a) * 4 * r[c][2] for r, m in cscal)
            B[a][c] = v
    return b, B


# ---------------- control: the SM (GUT-normalised U(1)) ----------------
def u1(Y):
    q = Fr(3, 5) * Y * Y
    return (1, q, q)


SU3 = {1: (1, Fr(0), Fr(0)), 3: (3, Fr(1, 2), Fr(4, 3))}
SU2 = {1: (1, Fr(0), Fr(0)), 2: (2, Fr(1, 2), Fr(3, 4)), 3: (3, Fr(2), Fr(2))}
SU4 = {1: (1, Fr(0), Fr(0)), 4: (4, Fr(1, 2), Fr(15, 8)), 6: (6, Fr(1), Fr(5, 2)), 10: (10, Fr(3), Fr(9, 2)),
       15: (15, Fr(4), Fr(4))}
fam = [[u1(Fr(1, 6)), SU2[2], SU3[3]], [u1(Fr(-2, 3)), SU2[1], SU3[3]], [u1(Fr(1, 3)), SU2[1], SU3[3]],
       [u1(Fr(-1, 2)), SU2[2], SU3[1]], [u1(Fr(1)), SU2[1], SU3[1]]]
bSM, BSM = coeffs([Fr(0), Fr(2), Fr(3)], [(r, 3) for r in fam], [([u1(Fr(1, 2)), SU2[2], SU3[1]], 1)])
okb = [-x for x in bSM] == [Fr(41, 10), Fr(-19, 6), Fr(-7)]
okB = BSM == [[Fr(199, 50), Fr(27, 10), Fr(44, 5)], [Fr(9, 10), Fr(35, 6), Fr(12)], [Fr(11, 10), Fr(9, 2), Fr(-26)]]
print('control SM one loop -b = %s : %s' % ([str(-x) for x in bSM], 'PASS' if okb else 'FAIL'))
print('control SM two loop B   = %s : %s' % ([[str(x) for x in row] for row in BSM], 'PASS' if okB else 'FAIL'))

# ---------------- Pati-Salam contents ----------------
CG_PS = [Fr(4), Fr(2), Fr(2)]
WEYL = [([SU4[4], SU2[2], SU2[1]], 3), ([SU4[4], SU2[1], SU2[2]], 3)]       # (4,2,1) + (4b,1,2), 3 families
K1 = [([SU4[10], SU2[1], SU2[3]], 1), ([SU4[10], SU2[3], SU2[1]], 1), ([SU4[1], SU2[2], SU2[2]], 1)]
K3 = K1 + [([SU4[15], SU2[2], SU2[2]], 1)]
MR = 4.518e13
G0 = (0.568090, 0.540755, 0.540755)
Y0 = 0.458480


def one_loop(content):
    b, _ = coeffs(CG_PS, WEYL, content)
    bv = [float(x) for x in b]
    ia = [4 * PI / g ** 2 for g in G0]
    # 1/alpha_a(t) = ia_a + b_a t / (2 pi), t = ln(mu/m_R) (since 16 pi^2 dg/dt = -b g^3)
    t = (ia[1] - ia[0]) / ((bv[0] - bv[1]) / (2 * PI))
    return MR * math.exp(t), ia[0] + bv[0] * t / (2 * PI), b


def two_loop(content, with_y=True):
    b, B = coeffs(CG_PS, WEYL, content)
    bv = np.array([float(x) for x in b])
    Bm = np.array([[float(x) for x in row] for row in B])

    def rhs(t, z):
        g = z[:3]
        y = z[3]
        g2 = g * g
        dg = -bv * g ** 3 / K16 + g ** 3 * (Bm @ g2 - (4.0 * y * y if with_y else 0.0)) / K16 ** 2
        dy = y * (4.5 * y * y - (45 / 4 * g2[0] + 9 / 4 * g2[1] + 9 / 4 * g2[2])) / K16
        return np.array([*dg, dy])

    def ev(t, z):
        return z[0] - z[1]
    ev.terminal = True
    sol = solve_ivp(rhs, (0.0, math.log(1e19 / MR)), [*G0, Y0], method='DOP853', rtol=1e-12, atol=1e-14, events=[ev])
    tU = sol.t_events[0][0]
    gU = sol.y_events[0][0]
    return MR * math.exp(tU), 4 * PI / gU[0] ** 2, abs(gU[1] - gU[2])


RES = {}
for name, content in (('K1 (B2, W1 content)', K1), ('K3 (B2 + Sigma, GL-W content)', K3)):
    m1, ia1, b = one_loop(content)
    m2, ia2, lr = two_loop(content)
    m2n, _, _ = two_loop(content, with_y=False)
    RES[name] = dict(b=[str(x) for x in b], mu1=m1, inv_alpha1=ia1, mu2=m2, inv_alpha2=ia2, mu2_noy=m2n)
    print('%-32s b = %s ; one loop mu_meet = %.4e GeV (1/alpha_U %.3f) ; two loops %.4e GeV (1/alpha_U %.3f; '
          'without y_t %.4e; |g_L - g_R| %.1e)' % (name, [str(x) for x in b], m1, ia1, m2, ia2, m2n, lr))
print('control (record, W2 run 1 output): K1 1-loop 9.4749e+14, 2-loop 8.6312e+14; K3 1-loop 1.0756e+15, 2-loop 1.0033e+15')

# ---------------- the frozen rule ----------------
LO, HI = 1.52e15, 2.52e15


def verdict(mu):
    if LO <= mu <= HI:
        return 'COINCIDES', 1.0
    F = LO / mu if mu < LO else mu / HI
    return ('NEAR' if F <= 1.5 else 'MISSES'), F


k3 = RES['K3 (B2 + Sigma, GL-W content)']
for tag, mu in (('one loop (primary)', k3['mu1']), ('two loops', k3['mu2'])):
    w, F = verdict(mu)
    print('RULE %-20s mu_meet = %.4e GeV -> %s, factor %.3f (NEAR bound 1.5; window %.2e-%.2e GeV)' % (tag, mu, w, F, LO, HI))
    k3['verdict_' + tag.split()[0]] = (w, F)
print('ratios: mu_meet/m_R = %.2f (1 loop), %.2f (2 loops); window/m_R = %.1f-%.1f' %
      (k3['mu1'] / MR, k3['mu2'] / MR, LO / MR, HI / MR))
# how far would m_R or the window edge have to move for NEAR at two loops?
print('two-loop NEAR would need mu_meet >= %.4e GeV, i.e. a rise of %.2f %% (equivalently m_R x %.4f)' %
      (LO / 1.5, 100 * (LO / 1.5 / k3['mu2'] - 1), LO / 1.5 / k3['mu2']))
with open('t4_meeting_output.json', 'w') as fh:
    json.dump(RES, fh, indent=1)
