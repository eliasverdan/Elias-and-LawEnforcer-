"""Scoping probe 4: the alpha-independent sufficient condition.

For Lambda <= 0 and alpha in the window, T_lam(mu) lies in the half-disc D with diameter [1, tau_inf]
(upper half-plane if tau_inf > 1, lower if tau_inf < 1) for every mu with Re mu <= 0 < Im mu, and in the
segment between 1 and tau_inf for real mu < 0.  So an eigenvalue in the closed left half-plane needs Theta(mu) in D
(or in the segment).  Here: (i) check the claim about T_lam directly; (ii) map Theta over the second quadrant and
report whether it enters D."""
import numpy as np
import secular as sc

def in_D(z, tinf, tol=0.0):
    c, rad = (1 + tinf) / 2, abs(tinf - 1) / 2
    side = z.imag if tinf > 1 else -z.imag
    return (abs(z - c) < rad + tol) and (side > -tol)

geoms = [('flat', 0, 1.0, 1.2), ('flat', 0, 1.0, 1.45), ('flat', 0, 1.0, 1.55), ('flat', 0, 1.0, 2.0), ('flat', 0, 1.0, 3.0),
         ('AdS', 1, 1.0, 1.5), ('AdS', 1, 1.0, 4.0), ('AdS', 1, 0.3, 1.0), ('AdS', 1, 0.3, 3.0), ('AdS', 1, 0.5, 0.8),
         ('AdS', 1, 2.0, 2.4), ('AdS', 1, 0.57, 0.9), ('AdS', 1, 0.6, 3.0)]
res = np.concatenate([[0.0], np.logspace(-2, 2.3, 16)])
ims = np.logspace(-2, 2.3, 16)
print('(i) T_lam(mu) in D for mu in the closed second quadrant, alpha in the window')
bad = tot = 0
for (name, s, rh, R) in geoms[:6]:
    f, f1, m = sc.f_num(s, rh)
    tinf = R * f1(R) / (2 * f(R))
    for al in (-0.55, -1.0, -1.5, -1.95):
        for re in res[::3]:
            for im in ims[::3]:
                T = sc.T_band(complex(-re, im), al, s, rh, R)
                tot += 1
                if not in_D(T, tinf, tol=1e-6 * max(1, abs(tinf))):
                    bad += 1
print('   %d points, outside D: %d' % (tot, bad))
print('   control, alpha outside the window (-0.3 and -2.3):', end=' ')
out = 0; tot2 = 0
for (name, s, rh, R) in geoms[:6]:
    f, f1, m = sc.f_num(s, rh); tinf = R * f1(R) / (2 * f(R))
    for al in (-0.3, -2.3):
        for re in res[::3]:
            for im in ims[::3]:
                tot2 += 1
                out += not in_D(sc.T_band(complex(-re, im), al, s, rh, R), tinf, tol=1e-6)
print('%d of %d outside D' % (out, tot2))

print('(ii) Theta over the second quadrant: does it enter D?')
for (name, s, rh, R) in geoms:
    f, f1, m = sc.f_num(s, rh)
    tinf = R * f1(R) / (2 * f(R))
    hits = []; dmin = np.inf
    c, rad = (1 + tinf) / 2, abs(tinf - 1) / 2
    for re in res:
        for im in ims:
            mu = complex(-re, im)
            Th = sc.theta_TT(mu, s, rh, R)[0]
            if in_D(Th, tinf):
                hits.append(mu)
            side = Th.imag if tinf > 1 else -Th.imag
            d = max(abs(Th - c) - rad, -side) / max(rad, 1e-12)   # > 0 outside D, in units of the radius
            dmin = min(dmin, d)
    # thermodynamics: sign of d^2 I / d r_h^2 by finite differences of T_wall
    def Tw(x):
        ff, ff1, _ = sc.f_num(s, x)
        return ff1(x) / np.sqrt(ff(R))
    dT = (Tw(rh * 1.0001) - Tw(rh * 0.9999))
    print('%-4s rh=%.2f R=%.2f tau_inf=%.4f  C %s 0 | Theta enters D at %d of %d points; min distance to D %.3g radii%s' % (
        name, rh, R, tinf, '>' if dT > 0 else '<', len(hits), len(res) * len(ims), dmin,
        ('  e.g. mu=%s' % np.round(hits[0], 3)) if hits else ''))
