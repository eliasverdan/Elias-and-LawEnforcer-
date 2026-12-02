"""Referee scratch (Test S-nu-T): published fields of Test S-nu run 1 only (no evaluation).
Checks the scope argument of protocol sec. 2.3 (grid points 0-2 omitted) and the M* >= M_k pattern of strict fixed
points."""
import json
import sys
import math
from collections import defaultdict

REC = sys.argv[1]
d = json.load(open(REC, encoding='utf-8'))
SIG_HI = 2.0408163265
pk = d['decisive']['decisive']['per_k']
G = d['grid']['inputs']
rows = d['fixed_point']['decisive']['rows']
GM = {int(k): G[k]['M'] for k in G}

print('entries per grid point: n, z_dom range, r range, n with z_dom < 2.9, n lighter, n consistent')
for k in sorted(pk, key=int):
    ents = pk[k]['entries']
    zs = [e['z_dom'] for e in ents if e.get('z_dom') is not None]
    rs = [e['link']['r'] for e in ents]
    print('  k%s n %d z_dom [%s] r [%.3f, %.3f] interior(<2.9) %d lighter %d consistent %d' % (
        k, len(ents), ('%.4f, %.4f' % (min(zs), max(zs))) if zs else '-', min(rs), max(rs),
        sum(1 for z in zs if z < 2.9), sum(1 for e in ents if e['link']['lighter']),
        sum(1 for e in ents if e['link']['consistent'])))
    # interior producers by history
    for e in ents:
        if e.get('z_dom') is not None and e['z_dom'] < 2.9:
            print('     interior entry k%s %s z_dom %.4f r %.4f M %s' % (k, ','.join(e['sources']), e['z_dom'],
                                                                         e['link']['r'], ['%.3e' % x for x in e['M']]))

by_k = defaultdict(list)
for r in rows:
    by_k[r['k']].append(r)
print()
print('fixed-point rows per start grid point: statuses; strict converged M* range; M*/M_k range; sigma range')
for k in sorted(by_k):
    rr = by_k[k]
    st = defaultdict(int)
    for r in rr:
        st[r['status']] += 1
    sc = [r for r in rr if r['status'] == 'converged' and r.get('strict_star')]
    nsc = [r for r in rr if r['status'] == 'converged' and not r.get('strict_star')]
    print('  k%d (M_k %.4e) %s ; strict conv %d: M* [%s] M*/M_k [%s] sigma [%s] ; non-strict conv %d: M* [%s]' % (
        k, GM[k], dict(st), len(sc),
        ('%.4e, %.4e' % (min(r['M_star'] for r in sc), max(r['M_star'] for r in sc))) if sc else '-',
        ('%.4f, %.4f' % (min(r['M_star'] / GM[k] for r in sc), max(r['M_star'] / GM[k] for r in sc))) if sc else '-',
        ('%.3f, %.3f' % (min(r['sigma_star'] for r in sc), max(r['sigma_star'] for r in sc))) if sc else '-',
        len(nsc), ('%.4e, %.4e' % (min(r['M_star'] for r in nsc), max(r['M_star'] for r in nsc))) if nsc else '-'))
allsc = [r for r in rows if r['status'] == 'converged' and r.get('strict_star')]
viol = [r for r in allsc if r['M_star'] < GM[r['k']] * (1 - 1e-9)]
print()
print('strict converged fixed points: %d ; with M* < M_k(start): %d' % (len(allsc), len(viol)))
for r in viol:
    print('   k%d M* %.4e M_k %.4e ratio %.4f sources %s sigma %.3f' % (r['k'], r['M_star'], GM[r['k']],
                                                                      r['M_star'] / GM[r['k']], r['sources'],
                                                                      r['sigma_star']))
lo = [r for r in rows if r['status'] == 'converged' and r['k'] <= 2]
print('k0-k2 converged (strict or not) with M* <= 2.407e13: %d' % sum(1 for r in lo if r['M_star'] <= 2.407e13))
for r in lo:
    if r['M_star'] <= 2.97e13:
        print('   k%d M* %.4e strict %s sigma %.3f' % (r['k'], r['M_star'], r.get('strict_star'), r['sigma_star']))
# sigma of strict fps between 2.407e13 and 2.969e13
mid = [r for r in allsc if 2.407e13 < r['M_star'] <= 2.969e13]
print('strict fps with 2.407e13 < M* <= 2.969e13: %d, sigma %s' % (len(mid), sorted('%.3f' % r['sigma_star'] for r in mid)))
# the best cell sigma at k2 and the cell entries at k0-k2
for k in ('0', '1', '2'):
    cons = [e for e in pk[k]['entries'] if e['link']['consistent']]
    print('k%s cell-consistent: %d, sigma %s' % (k, len(cons), sorted('%.3f' % e['row']['sigma'] for e in cons)))
# M_eff^2/sum M^2 of the 42 carriers (where on the band they sit)
def meff_ratio(M):
    s2 = sum(x * x for x in M)
    s4 = sum(x ** 4 for x in M)
    return s4 / s2 / s2
rat = []
for r in allsc:
    rat.append(meff_ratio(r['M_p']))
print('strict fps: M_eff^2/sum M^2 range [%.4f, %.4f]' % (min(rat), max(rat)))
