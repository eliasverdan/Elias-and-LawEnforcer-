"""Referee scratch: the floor logic of bau_delta_common (and the C3 reference in bau_delta_controls) on hand-built
grids where one strict pass sits on the lower chart boundary of its m_1 bin (log_m1 = 0), as Card.point computes it.
Pure logic; no evaluation of any texture."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[3] / 'scripts'))
import bau_delta_common as D
import bau_delta_controls as C

def boundary_ml(k):                      # m_1 at log_m1 = 0 in cell M_k, exactly as Card.point computes it
    lo, hi = math.log10(D.M1_BINS[k][0]), math.log10(D.M1_BINS[k][1])
    return float(10 ** (lo + (hi - lo) * D.np.array([0.0]))[0])

p5 = boundary_ml(5)
print('m_1 at log_m1 = 0 in M_5: %r (edge %r)' % (p5, D.M1_BINS[5][0]))
cases = []
# (1) every column: M0-M4 EMPTY, M5 PASS -> protocol: DELTA-FLAT (k = 5).  One column's pass sits at log_m1 = 0.
g1 = [C._col('E E E E E P P', {5: 4.6e-3}) for _ in range(8)]
g1[3] = C._col('E E E E E P P', {5: p5})
cases.append(('FLAT at k=5, one pass on the M5 lower boundary', g1))
# (2) a single column: M0-M4 EMPTY, M5 PASS at its lower boundary; the other columns undecided (SL at M0)
g2 = [C._col('SL P P P P P P', {1: 1.9e-3})] * 0 + [C._col('E E E E E P P', {5: p5})] + \
     [C._col('SL SL SL SL SL P P', {5: 4.7e-3}) for _ in range(7)]
cases.append(('one column c = edge, p = edge - 1 ulp (others SL below M5)', g2))
for name, g in cases:
    lab, cols = D.floor_label(g, False)
    ref = C._ref(g, False)
    within = [(j, c, p) for j, (c, p, _) in enumerate(cols) if c > p]
    print('%-62s -> code %-15s ref %-15s ; columns with c > p: %s' % (name, lab, ref[0], within))
    print('   DESI codes: %s' % ''.join(D.desi_code(col, False) for col in g))
