# Referee check (13 Nov): size of the portal term against the Casimir split under opposite-sign boundary masses.
# P2_qft.md l.141-142: boundary mass-beta matrix, rows/cols (10, 6, phi), in units of 16 pi^2 beta_{m^2}.
# Frozen-coupling (boundary matrix held fixed) linear flow dm/dt = B m / (16 pi^2), t = ln(mu/Lambda), run to t = -4.
import numpy as np
B = np.array([[58.52, 13.44, 2.24], [67.2, 11.48, 2.24], [33.6, 6.72, 1.4]])
k = 1.0 / (16 * np.pi**2)
def run(m0, t_end=-4.0, n=4000):
    m = np.array(m0, float); dt = t_end / n
    for _ in range(n):
        m = m + dt * k * (B @ m)
    return m
for label, m0 in (("common tachyonic (-1,-1,-1)", (-1, -1, -1)),
                  ("carrier tachyonic, bidoublet positive (-1,-1,+1)", (-1, -1, +1))):
    m = run(m0)
    print(f"{label}: m^2(t=-4) = 10:{m[0]:+.3f} 6:{m[1]:+.3f} phi:{m[2]:+.3f}; "
          f"(m6^2-m10^2) = {m[1]-m[0]:+.3f}; phi shift = {m[2]-m0[2]:+.3f}")
g2 = 0.28
print(f"Casimir-only (15,2,2)-(1,2,2) split from |m^2| = 1 over 4 e-folds, 6 g^2 dC2 |t|/16pi^2 = {6*g2*4*4*k:.3f}")
