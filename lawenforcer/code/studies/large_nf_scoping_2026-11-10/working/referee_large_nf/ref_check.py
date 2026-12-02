# Referee check of SCOPING_REPORT.txt s.4.2-4.3 (large-N_F scoping, 10 Nov 2026).
# Exact fractions for the one-loop coefficients; floats for the running. Single process, no numpy.
from fractions import Fraction as F
import math

# Dynkin indices T(R) (T(fund) = 1/2) and dimensions.
T4 = {'1': F(0), '4': F(1, 2), '6': F(1), '10': F(3), '15': F(4), '20': F(13, 2), "20''": F(21, 2), '36': F(33, 2)}
D4 = {'1': 1, '4': 4, '6': 6, '10': 10, '15': 15, '20': 20, "20''": 20, '36': 36}
T2 = {1: F(0), 2: F(1, 2), 3: F(2), 4: F(5)}


def contrib(r4, dL, dR, kind):
    """Contribution to b_a in the convention 16 pi^2 dg_a/dt = -b_a g_a^3 (b > 0 asymptotically free).
    kind: 'weyl' -> 2/3 T, 'dirac' -> 4/3 T, 'cscalar' -> 1/3 T, 'rscalar' -> 1/6 T. Returned with a minus sign."""
    w = {'weyl': F(2, 3), 'dirac': F(4, 3), 'cscalar': F(1, 3), 'rscalar': F(1, 6)}[kind]
    b4 = w * T4[r4] * dL * dR
    bL = w * T2[dL] * D4[r4] * dR
    bR = w * T2[dR] * D4[r4] * dL
    return (-b4, -bL, -bR)


def add(*xs):
    return tuple(sum(x[i] for x in xs) for i in range(3))


gauge = (F(11, 3) * 4, F(11, 3) * 2, F(11, 3) * 2)
fam = add(contrib('4', 2, 1, 'weyl'), contrib('4', 1, 2, 'weyl'))  # one 16 = (4,2,1) + (4bar,1,2), Weyl
fam3 = tuple(3 * x for x in fam)
dR_ = contrib('10', 1, 3, 'cscalar')
dL_ = contrib('10', 3, 1, 'cscalar')
phi = contrib('1', 2, 2, 'cscalar')  # complex bidoublet
B0 = add(gauge, fam3, dR_, dL_, phi)
print('B0 one-loop b (b>0 AF):', B0, ' record: (14/3, -11/3, -11/3)')
print('  scalar part on SU(2)_R:', -(dR_[2] + phi[2]), ' (report: 7)')

pair = add(contrib('4', 2, 1, 'dirac'), contrib('4', 1, 2, 'dirac'))
print('one parity pair Dirac (4,2,1) + Dirac (4,1,2): Delta b =', tuple(-x for x in pair), ' (report: 8/3 each)')
print('Dirac (4,1,1):', tuple(-x for x in contrib('4', 1, 1, 'dirac')), ' (report: 2/3 on SU(4))')
trip = add(contrib('4', 3, 1, 'dirac'), contrib('4', 1, 3, 'dirac'))
print('pair Dirac (4,3,1) + (4,1,3):', tuple(-x for x in trip), ' (report: 4 and 32/3)')
for r in ('20', "20''", '36'):
    p = add(contrib(r, 2, 1, 'dirac'), contrib(r, 1, 2, 'dirac'))
    print('pair Dirac (%s,2,1) + (%s,1,2):' % (r, r), tuple(-x for x in p))
print('Weyl states per parity pair of 4-doublets:', 2 * (4 * 2 + 4 * 2))

g4, g2, mR = 0.568090, 0.540755, 4.518e13
print('\nN_max from g* > g(m_R): SU(4) %.1f, SU(2) %.1f' % (6 * math.pi ** 2 / g4 ** 2, 6 * math.pi ** 2 / g2 ** 2))
print('\n   N   Delta_b   g*^2    scalar/fermion on SU(2)   mu*(SU4) GeV   mu*(SU2) GeV   [M_V = m_R, one loop]')
for N in (5, 10, 15, 20, 30, 50, 100, 150):
    db = F(8, 3) * N
    gs2 = 16 * math.pi ** 2 / float(db)
    out = []
    for g0, b0 in ((g4, B0[0]), (g2, B0[1])):
        btot = float(b0 - db)  # negative: not asymptotically free
        # 1/g^2(mu) = 1/g0^2 + btot/(8 pi^2) ln(mu/mR); solve g^2 = gs2
        lnr = (1 / gs2 - 1 / g0 ** 2) * 8 * math.pi ** 2 / btot
        out.append(mR * math.exp(lnr))
    print('%4d  %7.2f  %6.3f   %5.1f %%                   %.2e      %.2e' % (N, float(db), gs2, 100 * 7 / float(db), out[0], out[1]))

# Validity criterion used: Antipin-Sannino, N_f >~ 10 N_c Dirac fundamentals.
print('\nDirac fundamentals seen per pair: SU(4): 4, SU(2)_L: 4, SU(2)_R: 4')
print('N_f >= 10 N_c: SU(4) needs 4N >= 40 -> N >= 10; SU(2) needs 4N >= 20 -> N >= 5')

# Single-quartic illustration of the sign change (Pelaggi et al. eq. 12-15 at A = 1):
# beta = a lam^2 - c g^2 R_lam lam + C g^4 R_g, with R_lam = 1/9, R_g = -2/9; a, c, C > 0.
a, c, C = 24.0, 9.0, 9.0 / 8.0
for (Rl, Rg, tag) in ((1.0, 1.0, 'one loop'), (1 / 9, -2 / 9, 'at A = 1')):
    disc = (c * Rl) ** 2 - 4 * a * C * Rg
    if disc < 0:
        print('SM-like single quartic, gauge terms only, %s: no real zero (disc = %.2f)' % (tag, disc))
    else:
        r1 = (c * Rl + math.sqrt(disc)) / (2 * a)
        r2 = (c * Rl - math.sqrt(disc)) / (2 * a)
        print('SM-like single quartic, gauge terms only, %s: zeros lam/g^2 = %.4f, %.4f; d beta/d lam at the positive one > 0 (UV-irrelevant)' % (tag, r1, r2))
