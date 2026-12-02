"""theory_fpert.py -- agent "theory", 28 Sep 2026. Largest Majorana coupling f(m_R) that stays <= sqrt(4 pi) up to Lambda.
One loop: 16 pi^2 df/dt = f (c_f f^2 + 2 y_nu^2 - 45/4 g4^2 - 9/2 gR^2), with c_f = 4 (pt_engine singlet stand-in)
or c_f = 17/2 (covariant (10,1,3) carrier, restatement sec:testM); y_nu = 0.5 constant (declared, illustrative);
gauge couplings run at one loop from the LR-fit values at m_R with b = (-28/3, -2, -2) (Test LR content, K-J6).
"""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / 'scripts' / '_deps'))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi
mR, Lam = 4.518031e13, 1.345188e15
g40, gR0 = 0.5680729, 0.5407439
b4, bR = -28 / 3, -2.0


def run(f0, cf, ynu=0.5, t_end=math.log(Lam / mR)):
    def rhs(t, y):
        f, g4, gR = y
        return [f * (cf * f * f + 2 * ynu ** 2 - 45 / 4 * g4 ** 2 - 4.5 * gR ** 2) / (16 * PI * PI),
                b4 * g4 ** 3 / (16 * PI * PI), bR * gR ** 3 / (16 * PI * PI)]
    ev = lambda t, y: y[0] - 50.0
    ev.terminal = True
    s = solve_ivp(rhs, (0, t_end), [f0, g40, gR0], rtol=1e-10, atol=1e-12, events=ev)
    return s.y[0, -1] if s.status == 0 else 1e9


for cf in (4.0, 8.5):
    fmax = brentq(lambda f0: run(f0, cf) - math.sqrt(4 * PI), 0.3, 5.0)
    fmax1 = brentq(lambda f0: run(f0, cf) - 1.0 * 4 * PI, 0.3, 5.0)
    print('c_f = %.1f: f(m_R) <= %.3f keeps f(Lambda) <= sqrt(4 pi); f(m_R) <= %.3f keeps f(Lambda) <= 4 pi' % (cf, fmax, fmax1))
