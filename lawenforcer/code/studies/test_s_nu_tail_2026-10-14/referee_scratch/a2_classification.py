"""Referee scratch (Test S-nu-T): arithmetic on Test S-nu run 1's published spectra and W_R masses only (no evaluation).
Replicates, in double precision and with the code's own expressions, the exact evaluator's tail classification
  tail = {i : M_i / T_c > TAIL_Z or M_i > TAIL_M}
for the 42 carriers (a) at the frozen rule, (b) in design A2 (T_c -> x T_c, TAIL_Z = 3/x), and (c) at the thresholds of
design A1, to see whether floating-point rounding can move the A2 classification (build report sec. 8) and to recheck
sec. 1.4's table.  TYPED_GRID and the expressions are copied from tsn_common (inputs_from, grid_inputs)."""
import json
import sys

REC = sys.argv[1]
M_R = 45179895474961.92
T_RH_H2 = 1e12
GRID_M = (45179895474961.92, 36143916379969.54, 28915133103975.63, 23132106483180.504, 18505685186544.402,
          14804548149235.523, 11843638519388.418, 9474910815510.734)
SIG_HI = 2.0408163265
X_A2 = (0.5, 1.0 / 1.4, 1.4, 2.0)
Z_A = (3.0, 2.9, 3.0 / 1.4, 2.0, 1.0)

d = json.load(open(REC, encoding='utf-8'))
pk = d['decisive']['decisive']['per_k']
rows = d['fixed_point']['decisive']['rows']


def inputs(M):
    M = float(M)
    return dict(M=M, T_G=M / 13.0, T_RH=T_RH_H2 * (M / M_R), TAIL_M=M / 3.0)


def tail(Ms, T_c, tz, tm):
    return sorted(i for i in range(3) if Ms[i] / T_c > tz or Ms[i] > tm)


car = []
for k in sorted(pk, key=int):
    for e in pk[k]['entries']:
        if e['link']['consistent'] and 'row' in e and e['row']['sigma'] >= SIG_HI:
            car.append(('cell', int(k), e['history'], GRID_M[int(k)], [float(x) for x in e['M']]))
for r in rows:
    if r['status'] == 'converged' and r.get('strict_star') and r['sigma_star'] >= SIG_HI:
        h = r['sources'][0].split('|')[1]
        car.append(('fp', r['k'], h, float(r['M_star']), [float(x) for x in r['M_p']]))
print('carriers', len(car))
moved = {x: [] for x in X_A2}
unch = {z: 0 for z in Z_A}
closest = []
for kind, k, h, Mw, Ms in car:
    g = inputs(Mw)
    Tc0 = g['T_G'] if h == 'H1' else g['T_RH']
    t3 = tail(Ms, Tc0, 3.0, g['TAIL_M'])
    for z in Z_A:
        unch[z] += int(tail(Ms, Tc0, z, g['TAIL_M']) == t3)
    for x in X_A2:
        Tcx = (x * g['T_G']) if h == 'H1' else (x * g['T_RH'])
        tx = tail(Ms, Tcx, 3.0 / x, g['TAIL_M'])
        if tx != t3:
            moved[x].append((kind, k, h))
    zz = [m / Tc0 for m in Ms]
    near = min(abs(z - 3.0) for z in zz)
    closest.append((near, kind, k, h, ['%.17g' % z for z in zz if abs(z - 3.0) < 1e-3]))
print('tail set unchanged vs z_tail 3 at z_tail 3 / 2.9 / 3/1.4 / 2 / 1:', [unch[z] for z in Z_A])
print('A2 classification moved (count per x):', {('%.6g' % x): len(v) for x, v in moved.items()}, moved)
closest.sort()
print('carriers with a state nearest to z = 3 (|z-3|, kind, k, hist, z values within 1e-3 of 3):')
for c in closest[:12]:
    print('  %.3e %s k%d %s %s' % c)
