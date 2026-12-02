"""C4 - (i) channel strengths of one-PS-gauge-boson exchange in the psi psi channels of Sym^2(16), on top of a
flavour-blind hypercolour binding at criticality; per-channel tuning size against the record's B3 tolerance.
(ii) G_SM-invariant directions of Sym^2(16) (rank).
(iii) gauged Z_3 = exp(2 pi i X/3) anomaly with N_hc hyperquark 16s.
Channel strength Delta C = C(r1) + C(r2) - C(R) (> 0 attractive); MAC/ladder criticality alpha Delta C ~ 2 pi/3.
"""
import numpy as np
from itertools import combinations_with_replacement

C4 = {'4': 15 / 8, '6': 5 / 2, '10': 9 / 2, '15': 4.0, '1': 0.0}
C2 = {'2': 3 / 4, '1': 0.0, '3': 2.0}
a4 = aL = aR = 1 / 37.5   # PS couplings near the meeting point / Lambda_b [R: TD s.1]
crit = 2 * np.pi / 3
chan = {
    'Delta_R (10b,1,3) from (4b,1,2)^2': (C4['4'] * 2 - C4['10'], 0.0, C2['2'] * 2 - C2['3']),
    'sextet (6,1,1) from (4b,1,2)^2':    (C4['4'] * 2 - C4['6'], 0.0, C2['2'] * 2 - C2['1']),
    'Phi (1,2,2) from (4,2,1)(4b,1,2)':  (C4['4'] * 2 - C4['1'], 0.0, 0.0),
    'Sigma (15,2,2)':                    (C4['4'] * 2 - C4['15'], 0.0, 0.0),
}
print("PS channel strengths (Delta C_4, Delta C_L, Delta C_R), alpha*DeltaC and relative shift delta = alpha DC/(2pi/3):")
d = {}
for k, (c4, cl, cr) in chan.items():
    s = a4 * c4 + aL * cl + aR * cr
    d[k] = s / crit
    print(f"  {k:36s} ({c4:+.3f}, {cl:+.3f}, {cr:+.3f})  alpha DC = {s:+.4f}  delta = {d[k]:+.4f}")
dD = d['Delta_R (10b,1,3) from (4b,1,2)^2']
print("Relative to Delta (tuned critical): Phi %+.3f, sextet %+.3f, Sigma %+.3f"
      % (d['Phi (1,2,2) from (4,2,1)(4b,1,2)'] - dD, d['sextet (6,1,1) from (4b,1,2)^2'] - dD, d['Sigma (15,2,2)'] - dD))
tol = (5.0e-5, 6.9e-5)
print(f"NJL near criticality: m^2_ch ~ -(delta_ch - delta_Delta) Lambda^2 x O(1); record B3 tolerance m^2 <= {tol[0]:.1e}-{tol[1]:.1e} Lambda_b^2"
      f" [R: DISPOSITIONS_BS S4]: Phi off by ~{(d['Phi (1,2,2) from (4,2,1)(4b,1,2)']-dD)/tol[1]:.0f}-{(d['Phi (1,2,2) from (4,2,1)(4b,1,2)']-dD)/tol[0]:.0f}x")

# (ii) G_SM content of the 16 (left-handed Weyl): (SU3 dim/conj, SU2 dim, Y)
f16 = [('Q', '3', 2, 1 / 6), ('uc', '3b', 1, -2 / 3), ('dc', '3b', 1, 1 / 3), ('L', '1', 2, -1 / 2), ('ec', '1', 1, 1.0), ('nc', '1', 1, 0.0)]
def has_singlet(a, b):
    (na, ca, sa, ya), (nb, cb, sb, yb) = a, b
    col = (ca == '1' and cb == '1') or (ca == '3' and cb == '3b') or (ca == '3b' and cb == '3')
    return col and sa == sb and abs(ya + yb) < 1e-12
print("\nG_SM singlets in Sym^2(16): pairs with a singlet:",
      [(a[0], b[0]) for a, b in combinations_with_replacement(f16, 2) if has_singlet(a, b)])
print("  (nc nc only: one direction, rank one; for a pair of SU(2) doublets L L the singlet is antisymmetric -> not in Sym^2 of"
      " one flavour block; no G_SM-invariant full-rank symmetric matrix exists)")

# (iii) Z_3 anomalies: X = +1 on (4,2,1), -1 on (4b,1,2); Z_N - G^2 condition: sum_i q_i * 2T(r_i) = 0 mod N
def z3(nfam):
    su2L = 4 * (+1) * nfam    # 4 SU(2)_L doublets with X=+1 per 16 (2T=1 each)
    su2R = 4 * (-1) * nfam
    su4 = 2 * (+1) * nfam + 2 * (-1) * nfam
    return su2L % 3, su2R % 3, su4 % 3
print("\nZ_3 - G^2 anomalies (mod 3) for n copies of the 16 [SU(2)_L, SU(2)_R, SU(4)]:")
print("  3 families:", z3(3))
for N in range(4, 16):
    print(f"  families + N_hc={N:2d} hyperquark 16s: {z3(3 + N)}  {'OK' if z3(3+N)==(0,0,0) else 'ANOMALOUS'}")
