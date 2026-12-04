"""Referee LGV: how much does H change over the plateau in the E- and T-model alpha-attractors of PIX (slow roll,
M_P = 1)? H(N)/H(N_*) for N = e-folds before the end; where does H cross the doublet onset; N_C from PIX's N_*."""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

def model(kind, alpha):
    if kind == 'E':
        k = math.sqrt(2 / (3 * alpha))
        V = lambda p: (1 - math.exp(-k * p)) ** 2
        dV = lambda p: 2 * k * math.exp(-k * p) * (1 - math.exp(-k * p))
    else:
        c = 1 / math.sqrt(6 * alpha)
        V = lambda p: math.tanh(c * p) ** 2
        dV = lambda p: 2 * c * math.tanh(c * p) / math.cosh(c * p) ** 2
    eps = lambda p: 0.5 * (dV(p) / V(p)) ** 2
    pe = brentq(lambda p: eps(p) - 1, 1e-3, 50)
    def Nof(p):
        return quad(lambda q: V(q) / dV(q), pe, p, limit=200)[0]
    def phiN(N):
        return brentq(lambda p: Nof(p) - N, pe, 200)
    return V, dV, eps, pe, phiN

NSTAR = 51.8
print('N_C check: our future-reach region (radius ~4.5/a0H0) exits at N_* + ln(k_*/(a0H0)) + ln 4.5 =',
      f'{NSTAR} + 5.404 + {math.log(4.5):.2f} = {NSTAR + 5.404 + math.log(4.5):.1f} (PIX N_* = 51.7-51.9 at T_RH 1e10;'
      ' +~1 at T_RH 2.5e11)')
H_on = 0.3468
for kind, alphas in (('E', {0.3468: 1.019, 0.36: None, 0.38: 1.252, 0.42: 1.575, 0.4515: 1.865}),
                     ('T', {0.3468: 0.933, 0.36: None, 0.38: 1.130, 0.42: 1.395, 0.4515: 1.627})):
    # alpha at 0.36 by interpolation in H^2 (r ~ H^2 ~ alpha)
    a0 = alphas[0.3468]; a1 = alphas[0.38]
    alphas[0.36] = a0 + (a1 - a0) * (0.36 ** 2 - 0.3468 ** 2) / (0.38 ** 2 - 0.3468 ** 2)
    for Hs, al in alphas.items():
        V, dV, eps, pe, phiN = model(kind, al)
        ps = phiN(NSTAR)
        Hn = lambda N: math.sqrt(V(phiN(N)) / V(ps))
        r = 16 * eps(ps)
        row = {N: Hn(N) for N in (400, 300, 240, 200, 120, 62, 10, 5, 2, 1, 0)}
        # onset crossing (H(N) * Hs = H_on) for Hs > H_on
        Nx = None
        if Hs > H_on:
            Nx = brentq(lambda N: Hn(N) * Hs - H_on, 0.0, NSTAR)
        print(f'{kind} alpha {al:.3f} H_* {Hs}: r {r:.2e}; H(N)/H_*: ' + ' '.join(f'N{N}:{v:.4f}' for N, v in row.items()) +
              (f'; crosses onset at N = {Nx:.1f}' if Nx is not None else '; at onset at N_*'))
