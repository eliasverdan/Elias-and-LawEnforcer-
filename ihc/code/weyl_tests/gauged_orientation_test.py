"""Option (c) against Principle O, in paper 2's framework (22 Nov 2026).

Question: if orientations of orientable geometries are treated as gauge-equivalent (reflections gauged; option (c) of
paper 1 §5.1) rather than excluded (option (d), Principle O), does the twisted-inflaton argument still exclude the
orientable saddles?

Setting (paper 2): a Weyl-invariant scalar Phi entering through Phi^2; Phi -> -Phi tied to orientation by the
parity-odd coupling h(Phi/sqrt F) C C~ (h odd), so Phi is a section of the orientation bundle det(TM). Potential with a
hilltop at Phi = 0 (energy U0) and a late vacuum at Phi = +-Phi_v (energy U*), U* << U0. Saddle action
I = -24 pi^2 v / U with v = Vol/Vol(S^4) at fixed U (units 8 pi G = 1). Bottom-up reading, comparisons at fixed lambda.

Checks
 1. Gauging reflections does not add an independent Z2 bundle for Phi: its twist is det(TM), fixed by the manifold.
    On orientable M, det(TM) is trivial, so constant Phi = Phi_v is allowed; identifying orientations identifies
    (M, o, Phi) ~ (M, -o, -Phi), which keeps the configuration (one gauge orbit) and changes only a multiplicity.
 2. Multiplicity/gauge-volume factors: (a) both orientations counted: x2; (c) identified: x1, with Z2 gauge volume 1/2.
    Effect on log-weight: |ln 2| at most, against log ratios ~1e122.
 3. Inequality: S^4 at the late vacuum outweighs the RP^4 hilltop iff 1/U* > 1/(2 U0), i.e. U* < 2 U0. Always true
    for a late vacuum below the hilltop. Even the S^4 hilltop outweighs the RP^4 hilltop (v = 1 vs 1/2).
 4. Non-orientable saddles: twisted Phi is odd on the double cover, so it vanishes somewhere; no constant late vacuum.
    The only constant saddle is the hilltop Phi = 0.
 5. Robustness scan over U0 (hilltop scale) and U*.
 6. Non-constant twisted saddles (added 22 Nov). On the double cover a non-constant saddle is an O(4)-symmetric
    bounce crossing the hilltop once, odd under theta -> pi - theta (Hackworth-Weinberg 2005, k = 1). Linearised, it
    appears at beta = |V''(0)|/H0^2 = k(k+3) = 4, the lowest Laplacian eigenvalue on odd functions on S^4. Probe-limit
    shooting for V = U0 (1 - Phi^2/Phi_v^2)^2 (beta = 12/Phi_v^2 = 3|eta|): no odd solution for beta < 4, so an
    inflationary hilltop (|eta| < 4/3) is the only twisted saddle in the O(4) class.
"""
import numpy as np

def logw(v, U):           # log weight -I = 24 pi^2 v / U
    return 24 * np.pi**2 * v / U

beta = 4.6e8; U0 = 1/(16*beta); Ustar = 7e-121
print("=== 1-2. Option (c): orientable saddles enter once, orientations identified ===")
cases = {"(a) orientations chosen, both counted": np.log(2.0),
         "(c) orientations identified (gauged reflections)": 0.0,
         "(c') identified, Z2 gauge volume 1/2": np.log(0.5)}
base = logw(1.0, Ustar) - logw(0.5, U0)
for k, m in cases.items():
    print("  %-52s log[w(S4, late) / w(RP4, hilltop)] = %.6e  (multiplicity term %+.3f)" % (k, base + m, m))
print("  -> identification changes the log ratio by at most ln 2; S^4 at the late vacuum still dominates.\n")

print("=== 3. When does an orientable late-vacuum saddle beat the RP^4 hilltop? ===")
print("  condition U* < 2 U0;  here U*/U0 = %.2e  -> %s" % (Ustar/U0, Ustar < 2*U0))
print("  S^4 hilltop vs RP^4 hilltop: log ratio = %.3e (> 0: S^4 wins at equal energy too)\n" % (logw(1,U0)-logw(0.5,U0)))

print("=== 4. Non-orientable saddles admit no constant twisted Phi != 0 ===")
rng = np.random.default_rng(1)
x = rng.normal(size=(100000,5)); x /= np.linalg.norm(x,axis=1)[:,None]
ok = True
for t in range(5):
    c = rng.normal(size=5); f = (x@c)*np.exp(0.5*np.sin(x@rng.normal(size=5))**2)   # odd x even
    ok &= (f.min() < 0 < f.max())
print("  random odd functions on S^4 all change sign: %s  -> on RP^4 the only constant saddle is Phi = 0 (hilltop)\n" % ok)

print("=== 5. Scan: is (c) ever rescued? ===")
worst = np.inf
for U0s in np.logspace(-14, -6, 9):
    for Us in np.logspace(-125, -100, 6):
        r = logw(1.0, Us) - logw(0.5, U0s) + np.log(0.5)
        worst = min(worst, r)
print("  minimum over scan of log[w(S4 late)/w(RP4 hill)] with the least favourable multiplicity: %.3e (> 0: never rescued)" % worst)

print("=== 6. Non-constant twisted saddles: odd O(4) bounces on S^4 (probe limit, H0 = 1) ===")
from scipy.integrate import solve_ivp

def first_zero(a, beta):
    """Shoot x'' + 3 cot(t) x' = -beta x (1 - x^2) from x(0) = a; return first zero in (0, pi) or None."""
    t0 = 1e-4; f = -beta * a * (1 - a * a)
    rhs = lambda t, y: [y[1], -beta * y[0] * (1 - y[0]**2) - 3 * np.cos(t) / np.sin(t) * y[1]]
    ev = lambda t, y: y[0]; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, [t0, np.pi - 1e-4], [a + f * t0**2 / 8, f * t0 / 4], events=ev, rtol=1e-10, atol=1e-12)
    return sol.t_events[0][0] if len(sol.t_events[0]) else None

def odd_bounce_exists(beta):
    """An odd one-crossing solution needs first zero exactly at pi/2 for some amplitude a in (0, 1)."""
    zs = [first_zero(a, beta) for a in np.linspace(0.01, 0.99, 99)]
    zs = [z for z in zs if z is not None]
    return (min(zs) <= np.pi / 2 <= max(zs)) if zs else False, (min(zs) if zs else None)

print("  linear threshold: lowest odd eigenvalue l(l+3), l = 1  ->  beta_c = 4  (|eta| = 4/3)")
for beta in [0.3, 1.0, 2.0, 3.0, 3.9, 4.1, 5.0, 8.0]:
    ex, zmin = odd_bounce_exists(beta)
    zs = "none" if zmin is None else "%.4f" % zmin
    print("  beta = %4.1f (|eta| = %.2f): earliest first zero %s vs pi/2 = %.4f -> odd bounce %s"
          % (beta, beta / 3, zs, np.pi / 2, "EXISTS" if ex else "none"))
print("  -> below beta = 4 no non-constant twisted saddle; slow-roll hilltops (|eta| << 1) are far below.\n")

print("""
=== Result ===
  In option (c) the orientable saddles are not removed by treating their orientations as gauge-equivalent: S^4 (and
  every orientable Einstein saddle) carries the twisted scalar at its late vacuum, and outweighs the RP^4 hilltop by
  exp(~1e122). Read bottom-up, option (c) predicts a universe that begins in its late vacuum: empty, with no
  inflation. This is the familiar empty-universe (insufficient-inflation) problem of the no-boundary weight. Option (d)
  removes it: on a non-orientable saddle the twisted scalar must vanish somewhere, and the only constant saddle is
  the hilltop, and for an inflationary hilltop (beta < 4) no non-constant twisted saddle exists in the O(4)
  class (check 6). So, given this field content and reading, (c) and (d) differ observably, and only (d) is consistent
  with a universe that did not begin empty.
  Limits: depends on the field content (a scalar whose Z2 is tied to orientation), on the bottom-up reading, and on
  comparisons at fixed lambda; in a top-down reading conditioned on observers, empty histories drop out and (c)
  survives.""")
