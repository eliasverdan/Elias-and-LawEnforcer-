"""Builder scratch: z_i = M_i/T_c of every state of the 42 carriers at their own W_R mass (published spectra only), and
whether each candidate tail threshold z_tail changes the carrier's tail set {i : z_i > z_tail or M_i > M_WR/3}.
No leptogenesis is evaluated: if the tail set does not change, the frozen exact evaluator returns the same numbers
(exact_from_mhat reads TAIL_Z only through that set), so the carrier's strictness is unchanged by logic."""
import json
import sys
from collections import Counter

REC = sys.argv[1]
SIG_HI = 2.0408163265
M_R = 45179895474961.92
d = json.load(open(REC))
dec = d['decisive']['decisive']
pk = dec['per_k']
fp = d['fixed_point']['decisive']
G = d['grid']['inputs']
ZT = (3.0, 2.9, 3.0 / 1.4, 2.0, 1.0)


def tc_of(hist, M):
    return M / 13.0 if hist == 'H1' else 1e12 * M / M_R


def tail_set(Ms, M, Tc, zt):
    return tuple(i for i in range(3) if Ms[i] / Tc > zt or Ms[i] > M / 3.0)


rows = []
for k in sorted(pk, key=int):
    for e in pk[k]['entries']:
        if e['link']['consistent'] and 'row' in e and e['row']['sigma'] >= SIG_HI:
            M = G[str(e['k'])]['M']
            Tc = G[str(e['k'])]['T_G'] if e['history'] == 'H1' else G[str(e['k'])]['T_RH']
            rows.append(('cell k%d' % e['k'], e['sources'][0], M, Tc, e['M'], e['row']['sigma'], e['history']))
for r in fp['rows']:
    if r['status'] == 'converged' and r.get('strict_star') and r['sigma_star'] >= SIG_HI:
        h = r['sources'][0].split('|')[1]
        M = r['M_star']
        rows.append(('fp from k%d' % r['k'], r['sources'][0], M, tc_of(h, M), r['M_p'], r['sigma_star'], h))

print('%-12s %-11s %-11s %-30s %-8s %s' % ('kind', 'source', 'M_WR', 'z_i = M_i/T_c', 'sigma', 'tail set at z_tail 3 / 2.9 / 2.143 / 2 / 1'))
chg = Counter()
zprod = []
for kind, src, M, Tc, Ms, sig, h in rows:
    z = [m / Tc for m in Ms]
    ts = [tail_set(Ms, M, Tc, zt) for zt in ZT]
    # the producing state: the largest z_i <= 3 (the staged non-tail state nearest the edge)
    zin = max(x for x in z if x <= 3.0 + 1e-12)
    zprod.append((kind, zin, sig))
    for j, zt in enumerate(ZT[1:], 1):
        if ts[j] != ts[0]:
            chg[zt] += 1
    print('%-12s %-11s %.4e  (%.5f, %.5f, %.3f)  %-8.3f %s' % (kind, src, M, z[0], z[1], z[2], sig,
                                                               ' / '.join(str(list(t)) for t in ts)))
print()
print('carriers whose tail set changes, per z_tail:', {('%.4f' % k): v for k, v in sorted(chg.items(), reverse=True)})
print('of %d carriers' % len(rows))
cells = [x for x in zprod if x[0].startswith('cell')]
fps = [x for x in zprod if x[0].startswith('fp')]
print('cell carriers: largest non-tail z in [%.6f, %.6f]' % (min(x[1] for x in cells), max(x[1] for x in cells)))
print('fixed-point carriers: largest non-tail z in [%.6f, %.6f]' % (min(x[1] for x in fps), max(x[1] for x in fps)))
for zt in ZT[1:]:
    keep = [x for x in zprod if x[1] <= zt]
    print('  z_tail %.4f: carriers with every non-tail state at z <= z_tail (tail set unchanged if none in (z_tail, 3]): %d, '
          'sigma max among them %s' % (zt, len(keep), ('%.3f' % max(x[2] for x in keep)) if keep else '-'))
# interior in BAU-E's sense (z < z_tail - 0.1 with z_tail = 3)
print('interior (largest non-tail z < 2.9): cells %d, fixed points %d' % (sum(1 for x in cells if x[1] < 2.9),
                                                                        sum(1 for x in fps if x[1] < 2.9)))
