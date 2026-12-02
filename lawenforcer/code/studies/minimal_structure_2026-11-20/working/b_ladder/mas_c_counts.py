# Test MAS part C: supplementary jet count.  Written 20 Nov 2026 after run 1 of mas_b5_projected.py, whose count rows
# stopped at r = 320 and so could not separate N = 62 from N = 63 (CHOICE recorded: that script is left as run; this
# one extends the range and varies the operator order q).
# EXPECTED (before the first run): with dim J^r(N fields) = N*C(r+4,4) and gauge classes of (r-q)-jets of
# K-connections = 84*C(r-q+4,4) - 21*(C(r-q+5,4)-1), every N <= 62 fails (source smaller than target) for all large r,
# for every operator order q >= 0; every N >= 63 passes for all r when q >= 1.  The first failing r for N = 62, q = 1
# is near 332 (hand estimate 332/(63-N)).
from math import comb
out = open(__file__.replace('.py', '_output.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
def src(N, r): return N * comb(r + 4, 4)
def tgt(s): return 84 * comb(s + 4, 4) - 21 * (comb(s + 5, 4) - 1)
for q in (0, 1, 2, 5):
    for N in (24, 42, 57, 62, 63, 64):
        fails = [r for r in range(q + 1, 20001) if src(N, r) < tgt(r - q)]
        P('q = %d  N = %2d : %s' % (q, N, ('first failing r = %d, fails for all r >= %d: %s' % (
            fails[0], fails[0], fails == list(range(fails[0], 20001)))) if fails else 'never fails up to r = 20000'))
out.close()
