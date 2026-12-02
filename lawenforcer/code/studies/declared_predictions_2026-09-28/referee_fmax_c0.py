"""referee_fmax_c0.py -- physics referee, 28 Sep 2026. One-loop estimate of f_max(m_R) for the C0 content (full
one-family menu with parity, b = (+4/3, +26/3, +26/3), theory_lambda_run1_output.txt), compared with the draft's
drafting value 1.581 (Test LR content b = (-28/3, -2, -2)). Also: the largest Yukawa singular value of the draft's
fixed Casas-Ibarra construction of B6(a) (M = cap (0.01, 0.1, 1), R = 1) at m_lightest = 0.1 eV, as a function of
f_max, to show whether B6(a) can return RESTRICTED as an artefact of the construction.
"""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts' / '_deps'))
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi
mR = 4.518031e13
g40, gR0 = 0.5680729, 0.5407439          # repo: jl_fits 'LR|central' yps_m


def lam_one_loop(b4, bR):
    a4, aR = g40 ** 2 / (4 * PI), gR0 ** 2 / (4 * PI)
    return mR * math.exp(2 * PI * (1 / a4 - 1 / aR) / (b4 - bR))


def fmax(b4, bR, Lam, ynu, cf=8.5):
    def run(f0):
        def rhs(t, y):
            f, g4, gR = y
            return [f * (cf * f * f + 2 * ynu ** 2 - 45 / 4 * g4 ** 2 - 4.5 * gR ** 2) / (16 * PI * PI),
                    b4 * g4 ** 3 / (16 * PI * PI), bR * gR ** 3 / (16 * PI * PI)]
        ev = lambda t, y: y[0] - 50.0
        ev.terminal = True
        s = solve_ivp(rhs, (0, math.log(Lam / mR)), [f0, g40, gR0], rtol=1e-10, atol=1e-12, events=ev)
        return s.y[0, -1] if s.status == 0 else 1e9
    return brentq(lambda f0: run(f0) - math.sqrt(4 * PI), 0.3, 5.0)


print('referee_fmax_c0.py (physics referee, 28 Sep 2026)')
for name, b4, bR in (('Test LR content', -28 / 3, -2.0), ('C0 MENU-LR', 4 / 3, 26 / 3), ('MIN-LR', -14 / 3, 11 / 3)):
    Lam = lam_one_loop(b4, bR)
    for ynu in (0.0, 0.46, 0.5):
        print('  %-16s b = (%+.3f, %+.3f): Lambda(1-loop) = %.3e GeV ; y_nu = %.2f: f_max(m_R) = %.3f'
              % (name, b4, bR, Lam, ynu, fmax(b4, bR, Lam, ynu)))

w = math.sqrt(2) * mR / gR0
eta = 0.7821
m3 = math.sqrt(0.1 ** 2 + 2.513e-3) * 1e-9 / eta          # GeV, at m_R
print('\n  B6(a) fixed construction at m_lightest = 0.1 eV (NO): m3(m_R) = %.3e GeV' % m3)
for fm in (1.4, 1.581, 1.7, 1.8, 2.0, 2.2):
    ymax = math.sqrt(m3 * fm * w) * math.sqrt(2) / 246.22
    print('    f_max = %.3f: cap = %.3e GeV, largest Y_nu singular value = %.3f (rule requires <= 1)' % (fm, fm * w, ymax))
print('done')
