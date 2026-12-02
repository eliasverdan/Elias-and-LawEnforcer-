# ref_fact3d.py - Referee of Scoping EMJ. Fact 3: real combinations cos(t) w_a + sin(t) w_b of the two Lorentz-invariant
# 5-forms (w_a P-odd = omega4 ^ g type, p = 1, 3; w_b P-even = omega5, p = 3, 5), aligned real soldering with ratio s.
# Majorana block M(t, s) = cos t s^2 (s^2 A1 + A3) + sin t (s^2 A3' + A5). Where does its rank drop?
import numpy as np, itertools
from ref_common import *
exec(open('ref_fact3c.py', encoding='utf-8').read().split('print("\n(a) aligned')[0])
PB = block(1, 1)
def part(w, p):
    return PB.T @ CE @ sum(w[k] * GI[k] for k in range(252) if PCOUNT[k] == p and abs(w[k]) > 1e-14) @ PB
A1, A3, A3p, A5 = part(w_a, 1), part(w_a, 3), part(w_b, 3), part(w_b, 5)
# coefficients in the SO(3)_u-invariant basis (covariant): (10,1,3) piece H10 and (6,1,1) piece H6
H10 = A3 / np.linalg.norm(A3)
c3p = np.vdot(H10.ravel(), A3p.ravel()); print("A3' = c A3/|A3|, c =", np.round(c3p, 4), " residual", f"{np.linalg.norm(A3p - c3p * H10):.1e}")
H6 = A1 / np.linalg.norm(A1)
c5 = np.vdot(H6.ravel(), A5.ravel()); print("A5 = c A1/|A1|, c =", np.round(c5, 4), " residual", f"{np.linalg.norm(A5 - c5 * H6):.1e}")
nu = np.linalg.eigvals(np.linalg.solve(H6, H10))
print("pencil x H10 + y H6 drops rank at y/x = -1/nu, nu in", np.round(sorted(set(np.round(nu, 6)), key=lambda z: z.real), 4))
ratios = sorted(set(np.round(-1 / nu, 6)), key=lambda z: z.real)
for r in ratios:
    sv = np.linalg.svd(H10 + r * H6, compute_uv=False); print(f"   y/x = {np.round(r,4)}: rank {(sv/sv[0] > 1e-8).sum()}")
a1, a3, a3p, a5 = np.linalg.norm(A1), np.linalg.norm(A3), c3p, c5
print("x(t,s) = cos t s^2 |A3| + sin t s^2 c3', y(t,s) = cos t s^4 |A1| + sin t c5")
# real (t, s): need y/x = r for some drop ratio r (complex condition)
best = []
for t in np.linspace(0, np.pi, 3601)[:-1]:
    for s in np.linspace(0.02, 4, 400):
        x = np.cos(t) * s**2 * a3 + np.sin(t) * s**2 * a3p
        y = np.cos(t) * s**4 * a1 + np.sin(t) * a5
        if abs(x) < 1e-12:
            continue
        for r in ratios:
            best.append((abs(y / x - r) / (1 + abs(r)), t, s, r))
best.sort(key=lambda z: z[0])
print("closest approaches to a rank drop over real (t, s):")
for b in best[:5]:
    t, s = b[1], b[2]
    M = np.cos(t) * s**2 * (s**2 * A1 + A3) + np.sin(t) * (s**2 * A3p + A5)
    sv = np.linalg.svd(M, compute_uv=False)
    print(f"   dist {b[0]:.3e} at t = {t:.4f}, s = {s:.4f} (target y/x = {np.round(b[3],4)}): sv/s1 {np.round(sv/sv[0], 4)}")
print("phases: arg(c3'/|A3|) =", np.round(np.angle(a3p), 4), ", arg(c5/|A1|) =", np.round(np.angle(a5), 4), ", arg of drop ratios:", [np.round(np.angle(r), 4) for r in ratios])
