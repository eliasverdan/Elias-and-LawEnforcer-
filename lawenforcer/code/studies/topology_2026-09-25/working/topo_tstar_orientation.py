"""topo_tstar_orientation.py -- the monolith's Z3 sector energies on the actual quotient S^3/T*, in both statistics
orientations (exploratory). Uses the monolith's exact per-weight Casimirs (script 232: e_s = 7/9 spinor, e_v = -2/9
transverse vector) and counts twisted weights F (fermions), G (gauge) directly from Pati-Salam weights.
Committed orientation (monolith): V9 = 9 (F e_s - G e_v) = 7F + 2G ; standard/raw orientation: V9 = -(7F + 2G)."""
from fractions import Fraction as Fr
import itertools
w = {0: Fr(0), 1: Fr(1, 3), 2: Fr(2, 3)}
SU4 = {'A': (0, 0, 0, 0), 'B': (1, 1, 1, 0), 'C': (1, 1, 2, 2), 'D': (0, 0, 1, 2)}   # exponents of omega
SU2 = {'I': 0, 'w': 1}                                                              # diag(w^k, w^-k)
def ph(x): return x % 3
def weights16(a, l, r):
    out = []
    for i in range(4):
        for s in (1, -1):
            out.append(a[i] + s * l)          # (4,2,1)
            out.append(-a[i] + s * r)         # (4bar,1,2)
    return out
def weights45(a, l, r):
    out = [a[i] - a[j] for i in range(4) for j in range(4) if i != j]   # 12 off-diagonal of 15
    out += [0, 0, 0]                                                    # Cartan of su(4)
    out += [2 * l, 0, -2 * l, 2 * r, 0, -2 * r]
    for i in range(4):
        for j in range(i + 1, 4):
            for sl in (1, -1):
                for sr in (1, -1):
                    out.append(a[i] + a[j] + sl * l + sr * r)            # (6,2,2)
    return out
def gauge(a, l, r):
    return [a[i] - a[j] for i in range(4) for j in range(4) if i != j] + [0, 0, 0, 2 * l, 0, -2 * l, 2 * r, 0, -2 * r]
def tw(ws): return sum(1 for x in ws if ph(x) != 0)
rows = []
for n4, a in SU4.items():
    for nl, l in SU2.items():
        for nr, r in SU2.items():
            G = tw(gauge(a, l, r))
            F16 = tw(weights16(a, l, r)); F45 = tw(weights45(a, l, r))
            rows.append((n4 + '-' + ('I' if nl == 'I' else 'w') + '-' + ('I' if nr == 'I' else 'w'), F16, F45, G))
print('sector    tw16 tw45  G | 3x16+2x45: F   7F+2G  committed  raw | 3x16 only: 7F+2G')
for name, F16, F45, G in rows:
    F = 3 * F16 + 2 * F45
    v = 7 * F + 2 * G
    v3 = 7 * 3 * F16 + 2 * G
    print('%-8s %4d %4d %3d |            %3d  %5d  %+6d   %+6d | %5d' % (name, F16, F45, G, F, v, v, -v, v3))
best_raw = max(rows, key=lambda t: 7 * (3 * t[1] + 2 * t[2]) + 2 * t[3])
best_raw3 = max(rows, key=lambda t: 7 * 3 * t[1] + 2 * t[3])
print('raw orientation (standard statistics) minimum, 3x16+2x45:', best_raw[0], '; 3x16 only:', best_raw3[0])
print('committed orientation minimum: A-I-I (trivial, 7F+2G = 0) for any content')

# ---- lens L(3,1) actual kernels from script 232 (e_s = 1/18, e_v = -4/9): committed V = F/18 + 4G/9
print('\nactual lens L(3,1) kernels (script 232: e_s = 1/18, e_v = -4/9):')
for label, fam in (('3x16+2x45', lambda t: 3 * t[1] + 2 * t[2]), ('3x16 only', lambda t: 3 * t[1])):
    vals = {t[0]: Fr(fam(t), 18) + Fr(4 * t[3], 9) for t in rows}
    cmin = min(vals, key=vals.get)
    rmin = max(vals, key=vals.get)
    print('  %-10s committed minimum %s ; standard (raw) minimum %s ; B-I-I rank under raw: %d of 16' % (
        label, cmin, rmin, sorted(vals, key=lambda k: -vals[k]).index('B-I-I') + 1))
