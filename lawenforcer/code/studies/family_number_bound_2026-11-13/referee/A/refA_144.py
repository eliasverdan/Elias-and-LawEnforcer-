# Referee A, script 7. NOTE s.4, second bullet: the 144 (gamma-traceless vector-spinor, 10 x 16 - 16bar) under
# SU(3)_c x SU(2)_L: which coloured SU(2)_L doublets does it contain? Character inner products by torus quadrature.
# Convention: 16 = (4,2,1) + (4bar,1,2); 10 = (6,1,1) + (1,2,2); 4 -> 3 + 1 under SU(3).
import numpy as np
from math import pi
M = 24
t = 2 * pi * np.arange(M) / M
A, B, P = np.meshgrid(t, t, t, indexing='ij')                 # SU(3) torus (A,B), SU(2)_L angle P ; SU(2)_R, U(1) at identity
z = [np.exp(1j * A), np.exp(1j * B), np.exp(-1j * (A + B))]
w3 = np.ones_like(A)
for i in range(3):
    for j in range(i + 1, 3):
        w3 = w3 * np.abs(z[i] - z[j]) ** 2
w = w3 / 6 * 2 * np.sin(P) ** 2 / M ** 3
p1 = z[0] + z[1] + z[2]; p2 = z[0] ** 2 + z[1] ** 2 + z[2] ** 2
c3 = p1; c3b = np.conj(p1); c6 = (p1 * p1 + p2) / 2; c6b = np.conj(c6); c8 = np.abs(p1) ** 2 - 1; c1 = np.ones_like(p1)
d2 = 2 * np.cos(P); d1 = np.ones_like(P); d3 = 1 + 2 * np.cos(2 * P)
c4 = c3 + 1; c4b = c3b + 1; c6v = c3 + c3b            # 6 of SU(4) = 3 + 3bar
ch16 = c4 * d2 + c4b * 2                               # (4,2,1) + (4bar,1,2) with SU(2)_R at identity (dim 2)
ch16b = c4b * d2 + c4 * 2
ch10 = c6v + d2 * 2
ch144 = ch10 * ch16 - ch16b
print('dimension check: 144 at identity =', round(float((ch10 * ch16 - ch16b)[0, 0, 0].real)))
print('norm control <3x2,3x2> =', round(float((w * np.abs(c3 * d2) ** 2).sum().real), 9))
col = {'3': c3, '3bar': c3b, '6': c6, '6bar': c6b, '8': c8, '1': c1}
anom = {'3': 1, '3bar': -1, '6': 7, '6bar': -7, '8': 0, '1': 0}
for nm, ch in (('16', ch16), ('144', ch144)):
    print('%s: multiplicity of (colour rep, SU(2)_L doublet)  [SU(2)_R multiplicity included in the count]' % nm)
    tot = 0
    for cn, cc in col.items():
        m = (w * ch * np.conj(cc * d2)).sum().real
        tot += round(m) * anom[cn]
        print('    (%-4s, 2): %d' % (cn, round(m)))
    print('    SU(3)^3 anomaly carried by the SU(2)_L doublets: %d' % tot)
