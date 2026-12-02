"""Referee, ADS2.md, numerics part (a): solver validation and Lemma Xi.

A0  my collocation solver against the authors' contour integrator (comparison only) and against itself (N vs 2N)
A1  Lemma Xi: Xi(R) = K3(R) for complex mu, cavities on both sides of r*, AdS and flat; b(R) != 0
A2  c/b at r* equals (mu r*^2 - 2 f)/2 (complex mu)
A3  real mu: d/dmu [ (m+1/3)/(mu-2s) ] = K3/(k b^2 (mu-2s)^2)  by central differences
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..'))
from ads2_lib import Geo
import ads_beyond as ab          # authors' integrator: for comparison only

geoms = [(1, 0.3, 0.45), (1, 1.0, 2.5), (0, 1.0, 1.3),                       # inside r*
         (1, 0.3, 0.55), (1, 0.3, 1.0), (1, 0.6, 1.3), (1, 0.6, 2.4), (1, 0.6, 6.0), (1, 1.0, 3.2), (1, 1.0, 10.0),
         (1, 0.45, 1.0), (0, 1.0, 1.6), (0, 1.0, 3.0), (0, 1.0, 1.52)]
mus = [complex(-1, 2), complex(0, 0.5), complex(-5, 0.2), complex(-0.1, 7), complex(1.5, 1.0), complex(-20, 3), complex(0, 1e-2), complex(-3, 1e-3)]

print('== A0 solver validation')
worst_ab = worst_self = 0
for (s, rh, R) in geoms:
    g1, g2 = Geo(s, rh, R, 70), Geo(s, rh, R, 120)
    for mu in mus:
        b1, c1, r1 = g1.solve(mu)
        b2, c2, r2 = g2.solve(mu)
        m1, m2 = c1[-1] / b1[-1], c2[-1] / b2[-1]
        worst_self = max(worst_self, abs(m1 - m2) / abs(m2))
        ba, ca = ab.solve_bc(mu, s, rh, R)
        worst_ab = max(worst_ab, abs(ca / ba - m2) / abs(m2))
print('   m(R): N=70 vs N=120 worst rel. diff %.1e ; N=120 vs authors\' contour integrator worst rel. diff %.1e' % (worst_self, worst_ab))

print('== A1 Lemma Xi')
worst = 0
minK = np.inf
minb = np.inf
for (s, rh, R) in geoms:
    g = Geo(s, rh, R, 120)
    for mu in mus:
        b, c, _ = g.solve(mu)
        integrand = g.r ** 2 * np.abs(c + b / 3) ** 2 + (2.0 / 9.0) * g.r ** 2 * np.abs(b) ** 2
        K3 = np.sum(g.w * integrand)
        kcb = g.kR * c[-1] * np.conj(b[-1])
        Xi = -kcb.real - g.kR * abs(b[-1]) ** 2 / 3 + (mu.real - 2 * s) * kcb.imag / mu.imag
        rel = abs(Xi - K3) / K3
        worst = max(worst, rel)
        minK = min(minK, K3)
        minb = min(minb, abs(b[-1]) / np.abs(b).max())
        if rel > 1e-6:
            print('   large: s=%g rh=%g R=%g mu=%s Xi=%.10g K3=%.10g' % (s, rh, R, mu, Xi, K3))
print('   %d cases (%d geometries, 11 beyond r*, 3 flat): worst |Xi - K3|/K3 = %.1e ; min K3 = %.3g ; min |b(R)|/max|b| = %.2e'
      % (len(geoms) * len(mus), len(geoms), worst, minK, minb))

print('== A2 value of c/b at r*')
worst = 0
for (s, rh, R) in geoms[3:]:
    g = Geo(s, rh, R, 120)
    fs = 1 + s * g.rs ** 2 - g.M / g.rs
    for mu in mus:
        b, c, _ = g.solve(mu)
        bs, cs = g.interp(b, g.rs)[0], g.interp(c, g.rs)[0]
        worst = max(worst, abs(cs / bs - (mu * g.rs ** 2 - 2 * fs) / 2) / abs(cs / bs))
print('   worst rel. deviation of c/b at r* from (mu r*^2 - 2f)/2: %.1e' % worst)

print('== A3 real mu: Z\'(mu) against K3/(k b^2 (mu - 2s)^2)')
worst = 0
signs = set()
for (s, rh, R) in geoms:
    g = Geo(s, rh, R, 120)
    for mu in (-0.05, -0.7, -3.0, -11.0, 0.9, 3.7):
        if abs(mu - 2 * s) < 0.3:
            continue
        h = 1e-4 * max(1, abs(mu))
        Z = []
        for w in (mu - h, mu + h, mu):
            b, c, _ = g.solve(w)
            Z.append((c[-1] / b[-1] + 1 / 3) / (w - 2 * s))
        K3 = np.sum(g.w * (g.r ** 2 * (c + b / 3) ** 2 + (2.0 / 9.0) * g.r ** 2 * b ** 2))
        rhs = K3 / (g.kR * b[-1] ** 2 * (mu - 2 * s) ** 2)
        lhs = (Z[1] - Z[0]) / (2 * h)
        worst = max(worst, abs(lhs - rhs) / abs(rhs))
        signs.add((R > g.rs, np.sign(lhs)))
print('   worst rel. diff %.1e ; (beyond r*, sign of dZ/dmu) pairs seen: %s' % (worst, sorted(signs)))
