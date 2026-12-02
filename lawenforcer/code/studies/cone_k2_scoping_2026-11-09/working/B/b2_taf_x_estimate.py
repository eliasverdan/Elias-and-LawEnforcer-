"""Brief B scoping ESTIMATE (9 Nov 2026). Partial content; not a test and not decisive.

Question used only to set a prior for a later pre-registered test: in the product-form content, whose one-loop gauge
coefficients are b = (b4, bL, bR) = (10, 7/3, 7/3) (NC sec. 2.1, crux rig:prop:taf), does the X quartic sector ALONE
(V = alpha t^2 + beta q, t = tr X^+X, q = tr (X^+X)^2) have a real totally-asymptotically-free fixed flow?
Coefficients are the record's (RESULTS_2026-09-24_planck_scale_tests.md, VA controls and l.298-307):
  16 pi^2 beta_alpha = 48 a^2 + 48 a b + 12 b^2 + (27/32 g4^4 + 27/8 g4^2 gR^2 + 9/8 gR^4) - (22.5 g4^2 + 9 gR^2) a
  16 pi^2 beta_beta  = 24 a b + 24 b^2 + 2.25 g4^2 (g4^2 - gR^2)                         - (22.5 g4^2 + 9 gR^2) b
Rescaled x = alpha/gR^2, y = beta/gR^2, r = g4^2/gR^2 -> bR/b4 = 7/30 (UV-attractive), RG time ds = gR^2 dt/16 pi^2;
d(lambda/gR^2)/ds picks up + 2 bR lambda/gR^2. Left out (all declared later in the drafted test): X_L, Phi, portals,
Yukawas (only y_N psi.X N is renormalisable for X), two loops.
Run: py -3.11 -B b2_taf_x_estimate.py > b2_taf_x_estimate_output.txt
"""
import numpy as np

b4, bR = 10.0, 7.0 / 3.0
r = bR / b4


def F(x, y, r=r):
    lin = 2 * bR - (22.5 * r + 9.0)
    fx = 48 * x * x + 48 * x * y + 12 * y * y + (27 / 32 * r * r + 27 / 8 * r + 9 / 8) + lin * x
    fy = 24 * x * y + 24 * y * y + 2.25 * r * (r - 1.0) + lin * y
    return fx, fy


xs = np.linspace(-3, 3, 1201)
ys = np.linspace(-3, 3, 1201)
Xg, Yg = np.meshgrid(xs, ys)
fx, fy = F(Xg, Yg)
norm = np.hypot(fx, fy)
i = np.unravel_index(np.argmin(norm), norm.shape)
print(f"r* = bR/b4 = {r:.6f}; linear coefficient 2bR - 12C2 = {2 * bR - (22.5 * r + 9.0):.4f}")
print(f"grid min |F| over x,y in [-3,3]: {norm[i]:.4f} at x = {Xg[i]:.3f}, y = {Yg[i]:.3f}")
print(f"min of F_x over the grid: {fx.min():.4f} (F_x < 0 in a band, so an x-nullcline exists; see below)")

# exact statement on the x-nullcline: x = (12 u^2 + B)/L with u = 2x + y, L = 9.5833, B = constant term
L = -(2 * bR - (22.5 * r + 9.0))
B = 27 / 32 * r * r + 27 / 8 * r + 9 / 8
print(f"F_x = 12(2x+y)^2 + {B:.4f} - {L:.4f} x; on F_x = 0: x = (12u^2 + {B:.4f})/{L:.4f} >= {B / L:.4f}")
u = np.linspace(-5, 5, 200001)
xn = (12 * u * u + B) / L
yn = u - 2 * xn
fyn = F(xn, yn)[1]
print(f"on the x-nullcline: max y = {yn.max():.4f}; F_y ranges over [{fyn.min():.4f}, {fyn.max():.4f}]"
      f" (no sign change means no real fixed point)")
print(f"sign changes of F_y on the nullcline: {int(np.sum(np.diff(np.sign(fyn)) != 0))}")

# the shape direction's linearisation dF_y/dy = 24x + 48y + lin over the physically relevant band x in [0, 1]
lin = 2 * bR - (22.5 * r + 9.0)
for x0 in (0.0, 0.2, 0.5, 1.0):
    v = 24 * x0 + lin
    print(f"dF_y/dy at x = {x0}, y = 0: {v:+.3f} ({'UV-attractive' if v < 0 else 'UV-repulsive'} shape direction)")
dfy = 24 * xn + 48 * yn + lin
print(f"dF_y/dy on the whole x-nullcline (where any X-only fixed point would sit): max {dfy.max():+.3f}"
      f" ({'always UV-attractive' if dfy.max() < 0 else 'sign changes'}); Yukawa and portal terms move this")

# how the conclusion depends on r (for orientation only): real fixed points of the X-only system vs r
print("X-only system, existence of a real fixed point as r varies (bR fixed at 7/3):")
for rr in (0.1, 7 / 30, 0.5, 1.0, 2.0, 4.0):
    fxr, fyr = F(Xg, Yg, rr)
    print(f"  r = {rr:.4f}: min |F| = {np.hypot(fxr, fyr).min():.4f}")
