# Compact result table for the report (from the full-grid library scan).
import pickle, numpy as np
from collections import defaultdict, Counter
outs = []
for w in range(3): outs += pickle.load(open('scan_A_w%d.pkl' % w, 'rb'))
SCH = ['0.5', '1', '2', 'auto']
by = defaultdict(list)
for o in outs: by[(o['key'][0], o['key'][1])].append(o)
def cnt(L, f): return sum(bool(f(o)) for o in L)
print("Lambda_b   lamN   N | (1)  | (2)  | (3)  (3i) | (4)  (4i) | (4')  (4'i)| (5)  (5a) (5') | phi_D5/Lb (c=1; auto)       | heaviest vector/Lb at D5 min (auto)")
tot = Counter()
for key in sorted(by):
    L = by[key]
    r = dict(n=len(L),
             c1=cnt(L, lambda o: o['first_D5']), c2=cnt(L, lambda o: o['fo']['win_D5']),
             c3=cnt(L, lambda o: o['rg'][('1', 'R1')]['win_D5']), c3i=cnt(L, lambda o: o['rg'][('1', 'R1')]['imin']['win_D5']),
             c4=cnt(L, lambda o: all(o['rg'][(s, 'R1')]['win_D5'] for s in SCH)), c4i=cnt(L, lambda o: all(o['rg'][(s, 'R1')]['imin']['win_D5'] for s in SCH)),
             c4b=cnt(L, lambda o: all(o['rg'][(s, 'R1')]['win_D5'] for s in ['0.5', 'auto'])), c4bi=cnt(L, lambda o: all(o['rg'][(s, 'R1')]['imin']['win_D5'] for s in ['0.5', 'auto'])),
             c5=cnt(L, lambda o: o['rg'][('1', 'R3')]['imin']['win_D5']), c5a=cnt(L, lambda o: all(o['rg'][(s, 'R3')]['imin']['win_D5'] for s in SCH)),
             c5b=cnt(L, lambda o: all(o['rg'][(s, 'R3')]['imin']['win_D5'] for s in ['0.5', 'auto'])))
    def rng_(s, rg, q):
        v = [q(o['rg'][(s, rg)]['imin']) for o in L if np.isfinite(o['rg'][(s, rg)]['imin']['V_D5'])]
        return "%.3g-%.3g" % (min(v), max(v)) if v else "none"
    ph1 = rng_('1', 'R1', lambda r_: np.exp(r_['lnphi_D5'])) if key[1] >= 0.03 else rng_('1', 'R3', lambda r_: np.exp(r_['lnphi_D5']))
    pha = rng_('auto', 'R3', lambda r_: np.exp(r_['lnphi_D5']))
    mm = rng_('auto', 'R3', lambda r_: np.sqrt(r_['m2max_D5'])*np.exp(r_['lnphi_D5']))
    print("%-9.3e %-6g %2d | %3d  | %3d  | %3d  %3d  | %3d  %3d  | %3d   %3d  | %3d  %3d  %3d  | %-27s | %s" % (key[0], key[1], r['n'], r['c1'], r['c2'], r['c3'], r['c3i'], r['c4'], r['c4i'], r['c4b'], r['c4bi'], r['c5'], r['c5a'], r['c5b'], ph1+' ; '+pha, mm))
    for k, v in r.items(): tot[k] += v
print("TOTAL            %4d | %4d | %4d | %4d %4d | %4d %4d | %4d  %4d | %4d %4d %4d" % (tot['n'], tot['c1'], tot['c2'], tot['c3'], tot['c3i'], tot['c4'], tot['c4i'], tot['c4b'], tot['c4bi'], tot['c5'], tot['c5a'], tot['c5b']))
print("by lamN (162 points each):")
for lam in sorted(set(k[1] for k in by)):
    L = [o for k in by if k[1] == lam for o in by[k]]
    print("  lamN=%-6g (1) %3d (2) %3d (3) %3d (3i) %3d (4) %3d (4i) %3d (4') %3d (4'i) %3d (5) %3d (5a) %3d (5') %3d" % (lam, cnt(L, lambda o: o['first_D5']), cnt(L, lambda o: o['fo']['win_D5']),
          cnt(L, lambda o: o['rg'][('1', 'R1')]['win_D5']), cnt(L, lambda o: o['rg'][('1', 'R1')]['imin']['win_D5']),
          cnt(L, lambda o: all(o['rg'][(s, 'R1')]['win_D5'] for s in SCH)), cnt(L, lambda o: all(o['rg'][(s, 'R1')]['imin']['win_D5'] for s in SCH)),
          cnt(L, lambda o: all(o['rg'][(s, 'R1')]['win_D5'] for s in ['0.5', 'auto'])), cnt(L, lambda o: all(o['rg'][(s, 'R1')]['imin']['win_D5'] for s in ['0.5', 'auto'])),
          cnt(L, lambda o: o['rg'][('1', 'R3')]['imin']['win_D5']), cnt(L, lambda o: all(o['rg'][(s, 'R3')]['imin']['win_D5'] for s in SCH)), cnt(L, lambda o: all(o['rg'][(s, 'R3')]['imin']['win_D5'] for s in ['0.5', 'auto']))))
# which patterns give the R1 'auto' non-D5 boundary winners; margins
print("R1 boundary cases where a non-D5 library direction is lowest (scheme, key, direction, V_win/V_D5 - 1):")
n = 0
for o in outs:
    for s in SCH:
        r = o['rg'][(s, 'R1')]
        if not r['win_D5'] and o['key'][1] < 0.3:
            n += 1
            if n <= 12: print("   c=%s %s %s  %.2e  (boundary: %s)" % (s, o['key'], r['win'], r['V_win']/r['V_D5']-1, not r['int_win']))
print("   total such cases: %d" % n)
# margins: ratio of the best non-D5-orbit library minimum to D5's, interior minima within phi<=Lb, by lamN (structured named directions only)
print("depth of first-flat check: fraction of points with first-flat direction R vs L rank-one:", Counter(o['first'][:12] for o in outs))
# M_WR spread at the physically relevant corner
for o in outs:
    if o['key'] in [(1e16, 1.0, 'D', 0.5681), (1e16, 1.0, 'D', 0.3), (1e16, 1.0, 'S', 1e-5)]:
        g2 = o['u_star'][1]
        s_ = "%s: mu*=%.4e ; M_WR fixed order %.4e |" % (o['key'], o['mu_star'], g2*o['key'][0]*np.exp(o['fo']['lnphi_D5'])/np.sqrt(2))
        for s in SCH:
            r = o['rg'][(s, 'R1p')]['imin']
            s_ += " c=%s: phi=%.4e M_WR~%.3e depth/FO %.2f |" % (s, o['key'][0]*np.exp(r['lnphi_D5']), g2*o['key'][0]*np.exp(r['lnphi_D5'])/np.sqrt(2), r['V_D5']/o['fo']['V_D5']) if np.isfinite(r['V_D5']) else " c=%s: no interior minimum in the perturbative window |" % s
        print(s_)
