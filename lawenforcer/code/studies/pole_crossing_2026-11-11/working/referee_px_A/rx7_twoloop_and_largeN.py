"""Referee A, checks 2a and 1b (side remarks made quantitative).
(1) Is the arc rule tied to the one-loop truncation? One coupling, O(n) norm coupling in W1's normalisation, with the
    record's two-loop coefficient (GL-W R9 for n = 248: b_1 = +3.2423, b_2 = -0.36476 per e-fold; GL-C's n = 128
    values are computed from the same Kleinert et al. formula). Flat start with a constant source.
    One loop: a simple pole. Two loops, from the negative side: d lam/dt -> b_2 lam^3, a square-root branch point.
(2) The large-n effective potential of the O(n) model with the coupling of this protocol (MS-bar):
    V(phi, chi) = chi phi^2/2 + (n/64pi^2) chi^2 (ln(chi/Lambda_pole^2) - 3/2),  phi^2 = (n/16pi^2) chi ln(e Lambda^2/chi).
    Branches, the maximal field, the second branch at phi = 0. (Own derivation; leading large n.)
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PI = math.pi; K16 = 16 * PI * PI


def on_b12(n):
    c1 = (n + 8) / 6; c2 = -(3 * n + 14) / 6
    return [ck * 6 ** (k + 2) / (3 * K16 ** (k + 1)) for k, ck in enumerate((c1, c2))]


print('(1) one coupling, flat start, source s = 6 x 0.16 / 16pi^2 per e-fold')
for n in (128, 248):
    b1, b2 = on_b12(n); s = 6 * 0.16 / K16
    print(f'  n = {n}: b_1 = {b1:.5f}, b_2 = {b2:.5f}  (two-loop zero of the beta function at lam = {-b1 / b2:.3f})')
    for loops in (1, 2):
        beta = (lambda lam: b1 * lam * lam + s) if loops == 1 else (lambda lam: b1 * lam * lam + b2 * lam ** 3 + s)
        rhs = lambda t, y: [beta(y[0])]
        for lx in (3, 10, 30, 100):
            ev = lambda t, y: -y[0].real - lx
            ev.terminal = True; ev.direction = 1
            sol = solve_ivp(rhs, (0, -200), [0.0], method='DOP853', rtol=1e-12, atol=1e-15, events=ev)
            t_in = sol.t_events[0][0]; lam_in = sol.y_events[0][0][0]
            # draft s.4.3: s = 1/nu, t_p = t_in - s/s'
            snu = 1 / lx; ds = beta(lam_in) / lam_in ** 2          # d(1/nu)/dt with nu = -lam
            t_p = t_in - snu / ds; R = t_in - t_p
            def arc(sign):
                f = lambda th, y: [(1j * sign * R * np.exp(1j * sign * th)) * beta(y[0])]
                r = solve_ivp(f, (0, PI), [complex(lam_in)], method='DOP853', rtol=1e-12, atol=1e-15)
                return r.y[0, -1]
            cp, cm = arc(+1), arc(-1)
            print(f'    {loops} loop(s), lam_x = {lx:4d}: R = {R:.5f}; upper arc lam(t_out) = {cp.real:+.5f} {cp.imag:+.5f} i; '
                  f'lower arc {cm.real:+.5f} {cm.imag:+.5f} i; Re = {0.5 * (cp + cm).real:+.5f}')
print('  [one loop: Re = +lam_x, Im = 0. Two loops: the estimate t_p of s.4.3 assumes a simple pole; the arc returns a')
print('   value with |Im| of the order of |Re| or larger, and Re does not grow with lam_x: the rule has no two-loop version.]')

print('\n(2) the large-n effective potential (units Lambda_pole = 1, MS-bar)')
for n in (120, 128, 248):
    k = n / (16 * PI * PI)
    phi2 = lambda chi: k * chi * (1 - math.log(chi))
    V = lambda chi: (n / (64 * PI * PI)) * chi * chi * (0.5 - math.log(chi))
    print(f'  n = {n}: phi_max = sqrt(n)/(4 pi) = {math.sqrt(k):.4f} Lambda_pole (at chi = Lambda_pole^2), V there = {V(1.0):+.4f}; '
          f'second branch at phi = 0: chi = e Lambda_pole^2, V = {V(math.e):+.4f} Lambda_pole^4')
    for v in (0.3, 0.5, 0.76, 0.87, 1.0, 1.2):
        if v * v >= k:
            print(f'      field value {v:.2f} Lambda_pole: beyond phi_max (no real solution of the gap equation)')
            continue
        c1 = brentq(lambda c: phi2(c) - v * v, 1e-12, 1.0); c2 = brentq(lambda c: phi2(c) - v * v, 1.0, math.e)
        print(f'      field value {v:.2f} Lambda_pole: branch I chi = {c1:.4f}, V = {V(c1):+.5f} (effective lam = chi/phi^2 = {c1 / v ** 2:.3f}); '
              f'branch II chi = {c2:.4f}, V = {V(c2):+.5f}')
print('  [GW depth of a vacuum at v: -B v^4/2 with B of order 0.004-0.1, i.e. at most -0.05 v^4.]')
