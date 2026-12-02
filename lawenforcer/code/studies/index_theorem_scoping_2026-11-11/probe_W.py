"""Scoping probe 6: dense test of the alpha-independent criterion  Re W(mu) > 0 on the closed left half-plane,
  W(mu) = (c - a)/((f'/2) c - (f/R) a) at the wall, for the regular TT solution (n = 4).
Also W on the negative real axis: W > 0 there iff no real negative root is possible."""
import numpy as np
import secular as sc

def W(mu, s, rh, R):
    f, f1, m = sc.f_num(s, rh)
    _, (a, b, c) = sc.theta_TT(mu, s, rh, R)
    return (c - a) / ((f1(R) / 2) * c - (f(R) / R) * a)

def Tw(x, s, R):
    ff, ff1, _ = sc.f_num(s, x)
    return ff1(x) / np.sqrt(ff(R))

geoms = [(0, 1.0, y) for y in (1.1, 1.3, 1.49, 1.51, 1.8, 2.5, 4.0)] + \
        [(1, rh, rh * y) for rh in (0.3, 0.55, 0.6, 1.0, 3.0) for y in (1.2, 2.0, 4.0)]
res = np.concatenate([[0.0], np.logspace(-3, 2.5, 30)])
ims = np.logspace(-4, 2.5, 30)
neg = -np.logspace(-4, 3, 200)
nbad_total = 0
for (s, rh, R) in geoms:
    stable = Tw(rh * 1.0001, s, R) > Tw(rh * 0.9999, s, R)      # dT_wall/dr_h > 0  <=>  C > 0
    vals = np.array([[W(complex(-re, im), s, rh, R) for im in ims] for re in res])
    nbad = int(np.sum(vals.real <= 0)); nbad_total += nbad
    wn = np.array([W(x, s, rh, R) for x in neg])
    nneg = int(np.sum(wn <= 0))
    print('%-4s rh=%.2f R=%.2f  C %s 0 | Re W <= 0 at %d of %d points of Q2 (min Re W %.3g) | negative axis: W <= 0 at %d of %d, W(0-) = %.4g'
          % ('flat' if s == 0 else 'AdS', rh, R, '>' if stable else '<', nbad, vals.size, vals.real.min(), nneg, len(neg), wn[0]))
print('total Q2 points with Re W <= 0:', nbad_total)
