"""Scoping probe 5: where does the TT-side function live?
  Y(mu) = mu (c - a)/((f'/2) c - (f/R) a) at the wall  (the scalar log-derivative the TT solution demands, times n-2)
  X(mu) = Y/(-mu);  a root needs X(mu) = x_lam(mu), and x_lam maps the closed second quadrant into the first quadrant.
Report the range of arg X and the signs of Im Y, Im X, Re X over the second quadrant (Q2) and the first (Q1)."""
import numpy as np
import secular as sc

geoms = [('flat', 0, 1.0, 1.2), ('flat', 0, 1.0, 1.45), ('flat', 0, 1.0, 1.55), ('flat', 0, 1.0, 2.0), ('flat', 0, 1.0, 3.0),
         ('AdS', 1, 1.0, 1.5), ('AdS', 1, 1.0, 4.0), ('AdS', 1, 0.3, 1.0), ('AdS', 1, 0.3, 3.0), ('AdS', 1, 2.0, 2.4)]
res = np.concatenate([[0.0], np.logspace(-2, 2.3, 14)])
ims = np.logspace(-2, 2.3, 14)
for (name, s, rh, R) in geoms:
    f, f1, m = sc.f_num(s, rh)
    out = {}
    for quad, sgn in (('Q2', -1), ('Q1', +1)):
        Xs, Ys = [], []
        for re in res:
            for im in ims:
                mu = complex(sgn * re, im)
                _, (a, b, c) = sc.theta_TT(mu, s, rh, R)
                Y = mu * (c - a) / ((f1(R) / 2) * c - (f(R) / R) * a)
                Ys.append(Y); Xs.append(Y / (-mu))
        Xs, Ys = np.array(Xs), np.array(Ys)
        ang = np.angle(Xs, deg=True)
        out[quad] = (ang.min(), ang.max(), np.mean(Ys.imag > 0), np.mean(Xs.imag > 0), np.mean(Xs.real > 0))
    print('%-4s rh=%.1f R=%.2f | Q2: arg X in [%7.1f, %7.1f] deg, frac ImY>0 %.2f, ImX>0 %.2f, ReX>0 %.2f | Q1: arg X in [%7.1f, %7.1f], ImY>0 %.2f, ImX>0 %.2f, ReX>0 %.2f'
          % ((name, rh, R) + out['Q2'] + out['Q1']))
