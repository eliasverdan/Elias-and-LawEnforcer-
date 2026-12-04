"""cr_postref.py -- POST-REFEREE checks for the creative round on SO(10) (29 Oct 2026).

Labelled post-referee: written after the referee's report (working/referee.txt) and not pre-registered. Self-contained:
it imports nothing from cr_checks.py, cr_yukawa_144.py, working/referee_checks/ or the record's scripts. Floating point
throughout; the running uses fixed-step RK4 in t = ln(mu).

Parts
  P1 (referee m2)  MacDowell-Mansouri's single coupling with the REDUCED Planck mass, 1/g^2 ~ (3/4) Mbar^2/Lambda.
  P2 (M3)  the X-vector threshold's finite part in three schemes (MS-bar, DR-bar, momentum cutoff): the crossover
           boundaries, the window in which the log is no larger than the spread of the scheme constants, and the
           mu0 = M_X values of g4_eq and of the dimension-two term of tau in the note's normalisation (F = 1, mu = m_R).
  P3 (M3)  RO's U(8)-symmetric boundary, 22 m_R, read as an SO(10)-universal boundary.
  P4 (S2)  blind data on the 54's own quartics: l2 (the tr Phi^4 coupling) = 0 at Mbar_Pl with l1 free, run at one
           loop with the soldering-numbers referee's r5 betas down to M_X. The soldered PS vacuum needs c4 = l2 > 0
           there (SOL L3).
  P5 (M1, m1) the complex 1728 lever: the cubic coupling |y|/M needed for g4(M_X) > 0 against the X threshold from a
           blind boundary at Mbar_Pl, at leading log and with m1's gauge-only RG improvement (running g; the gauge
           anomalous dimension -135 g^2 g4; the 1728 in the running above its mass).
  P6 (S3)  the Li-sign coefficient inside Delta under S1's gauge shift, from SO10S's closed form and S1's three values.
Inputs as in cr_checks.py part D, i.e. 14D's "K2" row (a content label, used as an illustration): 1/alpha_U = 37.3,
M_X = 1.35e15 GeV, m_R = 4.517990e13 GeV; Mbar_Pl = 2.435e18 GeV; SO(10) b0 = 34/3 (AF-positive) for the soldered
content.
Run with python -B.
"""
import math
import sys

sys.dont_write_bytecode = True
CHECKS = []


def say(*a):
    print(*a, flush=True)


def check(name, cond, detail=''):
    CHECKS.append((name, bool(cond)))
    say(f"[{'PASS' if cond else 'FAIL'}] {name}" + (f'  {detail}' if detail else ''))


AINV_U = 37.3
MX = 1.35e15
MR = 4.517990e13
MPL = 2.435e18
G2X = 4 * math.pi / AINV_U
KAP = 3 * G2X ** 2 / (16 * math.pi ** 2)        # 3 g^4 / 16 pi^2 at M_X
B0 = 34 / 3                                       # soldered content, AF-positive convention
T1728 = 672
C1728 = 2.4 / 21                                  # g4 per |y|^2/M^2 from tree exchange of the 1728 (share (12 - C_X)/21)
SCHEMES = (('MS-bar', -1 / 3), ('DR-bar', -1.0), ('cutoff', 0.0))


def g2_soldered(mu):
    return 4 * math.pi / (AINV_U + B0 / (2 * math.pi) * math.log(mu / MX))


def rk4(f, t0, t1, y0, steps):
    h = (t1 - t0) / steps
    t, y = t0, list(y0)
    n = len(y)
    for _ in range(steps):
        k1 = f(t, y)
        k2 = f(t + h / 2, [y[i] + h / 2 * k1[i] for i in range(n)])
        k3 = f(t + h / 2, [y[i] + h / 2 * k2[i] for i in range(n)])
        k4 = f(t + h, [y[i] + h * k3[i] for i in range(n)])
        y = [y[i] + h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(n)]
        t += h
    return y


def main():
    say('creative round SO(10) -- cr_postref.py (POST-REFEREE, 29 Oct) -- python', sys.version.split()[0])
    say('=' * 110)

    say('P1. MacDowell-Mansouri (referee m2): one coupling for the gravitational and gauge curvature-squared terms')
    rho_l = (2.24e-12) ** 4                       # GeV^4, the observed dark-energy density (2.24 meV)^4 [L, standard]
    lam = rho_l / MPL ** 2                        # Lambda = rho / Mbar^2, with 8 pi G = 1/Mbar^2
    r_red = lam / MPL ** 2
    r_non = lam / (8 * math.pi * MPL ** 2)        # Lambda / M_Pl^2, with M_Pl^2 = 8 pi Mbar^2
    inv_g2 = 0.75 / r_red
    say(f'    Lambda = {lam:.3e} GeV^2;  Lambda/Mbar^2 = {r_red:.3e};  Lambda/M_Pl^2 (non-reduced) = {r_non:.3e}')
    say(f'    1/g^2 ~ (3/4) Mbar^2/Lambda = {inv_g2:.2e},  g ~ {inv_g2 ** -0.5:.1e}')
    say('    cr_checks.py part G used 2.9e-122, which is Lambda/M_Pl^2 with the non-reduced M_Pl (its line is kept as run)')
    check('P1 with the reduced Planck mass g ~ 1e-60 (not 1e-61); one coupling is still excluded',
          3e-61 < inv_g2 ** -0.5 < 3e-60 and 2.5e-122 < r_non < 3.2e-122, f'Lambda/Mbar^2 = {r_red:.2e}')

    say('=' * 110)
    say('P2. the X threshold in three schemes (referee M3): g4_eq(mu0) = (3 g^4/16 pi^2)(ln(M_X^2/mu0^2) + s)')
    lo, hi = math.exp(-0.5), math.exp(0.5)
    for nm, s in SCHEMES:
        say(f'    {nm:>7}: s = {s:+.4f};  g4_eq = 0 (the sign flips) at mu0 = M_X e^(s/2) = {math.exp(s / 2):.3f} M_X')
    say(f'    window |ln(M_X^2/mu0^2)| <= 1, i.e. mu0 in [{lo:.3f}, {hi:.3f}] M_X: there the log is no larger than the spread')
    say('    of the scheme constants (0 to -1), so the sign is a finite part; above about 1.6 M_X the leading log decides in')
    say('    every scheme whose constant has |s| <= 1')
    check('P2 the three crossovers lie in the window, and all three schemes give anti-D5 above it',
          all(lo - 1e-12 <= math.exp(s / 2) <= hi for _, s in SCHEMES)
          and all(math.log(1 / hi ** 2) + s < 0 for _, s in SCHEMES))
    say('    at mu0 = M_X (the note\'s row "M_X"): g4_eq, the D5 threshold -g4_eq, and the dimension-two term of tau')
    say('    in the note\'s normalisation (F = 1, mu = m_R, zeta = 1)')
    d2 = {}
    for nm, s in SCHEMES:
        g4 = KAP * s
        d2[nm] = 4 * g4 / (G2X * (MR / MX) ** 2)
        say(f'    {nm:>7}: g4_eq = {g4:+.3e};  threshold {-g4:+.2e};  dimension-two term of tau = {d2[nm]:+.2f}')
    check('P2 at mu0 = M_X the tau entry is -7.6 in MS-bar (the note), -22.9 in DR-bar and 0 with a cutoff',
          abs(d2['MS-bar'] + 7.619) < 0.005 and abs(d2['DR-bar'] + 22.858) < 0.005 and d2['cutoff'] == 0.0)

    say('=' * 110)
    mu_ro = 22 * MR
    say(f'P3. RO\'s U(8)-symmetric boundary 22 m_R = {mu_ro:.3e} GeV = {mu_ro / MX:.3f} M_X (RO l.50-51), read as an')
    say('    SO(10)-universal boundary for the X threshold')
    g4ro = {}
    for nm, s in SCHEMES[:2]:
        g4ro[nm] = KAP * (math.log(MX ** 2 / mu_ro ** 2) + s)
        say(f'    {nm:>7}: g4_eq = {g4ro[nm]:+.2e}  ({"D5" if g4ro[nm] > 0 else "anti-D5"})')
    say('    (the referee\'s +5.8e-4 rounds 22 m_R to 0.74 M_X; a momentum cutoff at 22 m_R lies below M_X)')
    check('P3 RO\'s boundary gives the D5 sign in MS-bar and anti-D5 in DR-bar', g4ro['MS-bar'] > 0 > g4ro['DR-bar'])

    say('=' * 110)
    say('P4. blind data on the 54\'s own quartics (referee S2): V54 = (l1/4)(tr Phi^2)^2 + (l2/4) tr Phi^4 (r5 normalisation)')
    say('    16pi^2 b1 = 124 l1^2 + 44.8 l1 l2 + 3.18 l2^2 - 120 g^2 l1 + 18 g^4;  16pi^2 b2 = 24 l1 l2 + 25.4 l2^2 - 120 g^2 l2 + 60 g^4')
    say('    l2(Mbar_Pl) = 0 (tr Phi^4 is not a norm), l1(Mbar_Pl) free; one loop, g running with b0 = 34/3, down to M_X')

    def f54(t, y):
        g2 = g2_soldered(math.exp(t))
        l1, l2 = y
        b1 = 124 * l1 ** 2 + 44.8 * l1 * l2 + 3.18 * l2 ** 2 - 120 * g2 * l1 + 18 * g2 ** 2
        b2 = 24 * l1 * l2 + 25.4 * l2 ** 2 - 120 * g2 * l2 + 60 * g2 ** 2
        return [b1 / (16 * math.pi ** 2), b2 / (16 * math.pi ** 2)]

    all_neg = True
    for l1uv in (0.0, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
        # follow l2 on a grid of scales to see whether it ever returns to zero
        t_grid = [math.log(MPL) + (math.log(MX) - math.log(MPL)) * k / 40 for k in range(41)]
        y = [l1uv, 0.0]
        l2_max_below = -float('inf')
        for k in range(40):
            y = rk4(f54, t_grid[k], t_grid[k + 1], y, 500)
            l2_max_below = max(l2_max_below, y[1])
        bounded = all(y[0] + x * y[1] > 0 for x in (0.1, 73 / 90))
        all_neg = all_neg and l2_max_below < 0
        say(f'    l1(Mbar_Pl) = {l1uv:4.2f}:  at M_X  l1 = {y[0]:+.4f}, l2 = c4 = {y[1]:+.4f};  max of l2 below Mbar_Pl '
            f'{l2_max_below:+.2e};  bounded (l1 + x l2 > 0): {bounded}')
    check('P4 with l2 = 0 at Mbar_Pl, c4 = l2 is negative on a 40-point grid down to M_X for every l1 tested (no interior PS '
          'minimum by SOL L3), as in (beta)', all_neg)

    say('=' * 110)
    say('P5. the complex 1728 lever (referee M1, m1): g4 += (12/5)/21 |y|^2/M^2 = 0.1143 |y|^2/M^2 at M = M_1728')
    g4x_ll = KAP * (math.log(MX ** 2 / MPL ** 2) - 1 / 3)
    r_ll = math.sqrt(-g4x_ll / C1728)
    say(f'    leading log (MS-bar), blind boundary at Mbar_Pl: g4_X = {g4x_ll:+.4f}, so |y|/M > {r_ll:.2f}')

    def run_g4(mu_from, mu_to, y0, g2fun, steps=20000):
        def f(t, y):
            gg = g2fun(math.exp(t))
            return [(6 * gg * gg - 135 * gg * y[0]) / (16 * math.pi ** 2)]
        return rk4(f, math.log(mu_from), math.log(mu_to), [y0], steps)[0]

    ref = run_g4(MPL, MX, 0.0, g2_soldered)
    say(f'    no 1728, gauge-only RG improvement from Mbar_Pl (finite part not included): g4(M_X) = {ref:+.4e}')
    check('P5 the no-1728 RG-improved value reproduces the referee\'s rc1 (d) (-6.5375e-2) to 0.5 %',
          abs(ref / -6.5375e-2 - 1) < 5e-3)
    rows = []
    for frac in (0.5, 0.35):
        M = frac * MPL
        ainv_m = AINV_U + B0 / (2 * math.pi) * math.log(M / MX)
        b_above = T1728 / 3 - B0                  # matter-adds b above M, complex 1728: +212.7

        def g2fun(mu, M=M, ainv_m=ainv_m, b_above=b_above):
            if mu <= M * (1 + 1e-12):
                return g2_soldered(mu)
            ainv = ainv_m - b_above / (2 * math.pi) * math.log(mu / M)
            return 4 * math.pi / ainv
        ainv_pl = ainv_m - b_above / (2 * math.pi) * math.log(MPL / M)

        def g4mx(r2):
            y = run_g4(MPL, M, 0.0, g2fun)
            y += C1728 * r2
            y = run_g4(M, MX, y, g2fun)
            return y - KAP / 3                    # MS-bar finite part at M_X
        A = g4mx(0.0)
        B = g4mx(1.0) - A
        r_rg = math.sqrt(-A / B)
        rows.append((frac, r_rg))
        say(f'    M_1728 = {frac:.2f} Mbar_Pl: 1/alpha(Mbar_Pl) = {ainv_pl:.1f};  g4(M_X) = {A:+.4f} + {B:.4f} |y|^2/M^2 '
            f'(tree piece enhanced x{B / C1728:.2f} by the anomalous dimension);  |y|/M > {r_rg:.2f}')
    say('    (M_1728 below 0.24 Mbar_Pl puts the one-loop pole below Mbar_Pl; the 1728\'s own loops above M are not included)')
    check('P5 a perturbative cubic coupling suffices at leading log and with the gauge-only RG improvement',
          r_ll < 1 and all(r < 1 for _, r in rows), f'leading log {r_ll:.2f}; RG ' + ', '.join(f'{r:.2f}' for _, r in rows))

    say('=' * 110)
    say('P6. the Li sign inside Delta under S1 (referee S3): eta(zeta) = (1/9)|2+zeta|^2 A + (4/9)|1-zeta|^2 B (SO10S sec. 0)')
    dA = 24.0                                      # zeta = 1: eta = A
    dB = (64.0 - 16 / 9 * dA) * 9 / 4              # zeta = 2: (16/9) A + (4/9) B = 64
    z = math.sqrt(2)
    mid = (1 / 9) * (2 + z) ** 2 * dA + (4 / 9) * (1 - z) ** 2 * dB
    coef = (4 / 9) * (dA + dB)                     # zeta -> 0: the Delta-projected entangling coefficient (SO10S-R S4)
    say(f'    from S1\'s +24c (zeta = 1) and +64c (zeta = 2): Delta A = {dA:.0f}c, Delta B = {dB:.0f}c; zeta = sqrt2 gives '
        f'{mid:.4f}c against S1\'s (80 - 32 sqrt2)c = {80 - 32 * z:.4f}c')
    say(f'    zeta -> 0: (4/9)(Delta A + Delta B) = {coef:+.1f}c, the D5 side')
    check('P6 S1 fixes the named Li-sign coefficient inside Delta at +32c (D5)',
          abs(dB - 48) < 1e-12 and abs(mid - (80 - 32 * z)) < 1e-12 and abs(coef - 32) < 1e-12)

    say('=' * 110)
    npass = sum(1 for _, ok in CHECKS if ok)
    say(f'checks: {npass}/{len(CHECKS)} pass')


if __name__ == '__main__':
    main()
