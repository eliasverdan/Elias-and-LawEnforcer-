"""TS-N2: extra statistics over the CONTROLLED points of the grid (reads the two grid files)."""
import json, math
import numpy as np
recs = [json.loads(l) for fn in ('tsn2_grid_A_run1.jsonl', 'tsn2_grid_B_run1.jsonl') for l in open(fn) if l.strip()]
seen = {(r['mR'], r['lamN'], r['pattern'], r['ynu_mode'], r['f']): r for r in recs}
MPL = 2.435e18
def low(r, kind='tree'):
    return min(np.mean(r['vac'][kind]['m2_u']), np.mean(r['vac'][kind]['m2_d']))
for label, sel in (('CONTROLLED (tree masses, protocol-literal)', [r for r in recs if r['controlled_tree']]),
                   ('CONTROLLED (one-loop masses of the non-doublet states too)', [r for r in recs if r['controlled_loop']])):
    print(label, ':', len(sel), 'records')
    print('  lam_N values:', sorted(set(r['lamN'] for r in sel)), ' f values:', sorted(set(r['f'] for r in sel)))
    print('  lighter doublet m^2/v^2: tree %.5f .. %.5f ; one-loop %.5f .. %.5f' %
          (min(low(r) for r in sel), max(low(r) for r in sel), min(low(r, 'loop') for r in sel), max(low(r, 'loop') for r in sel)))
    mw = [math.sqrt(low(r) / (r['g_star'] ** 2 / 2)) for r in sel]; mwl = [math.sqrt(low(r, 'loop') / (r['g_star'] ** 2 / 2)) for r in sel]
    print('  lighter doublet mass / M_WR: tree %.4f .. %.4f ; one-loop %.4f .. %.4f' % (min(mw), max(mw), min(mwl), max(mwl)))
    print('  lighter doublet mass in GeV (M_WR = m_R): tree %.3e .. %.3e' %
          (min(m * r['mR'] for m, r in zip(mw, sel)), max(m * r['mR'] for m, r in zip(mw, sel))))
    for mR in sorted(set(r['mR'] for r in sel)):
        s2 = [r for r in sel if r['mR'] == mR]
        m2 = [math.sqrt(low(r) / (r['g_star'] ** 2 / 2)) * mR for r in s2]
        print('     m_R %.3e: lighter doublet mass %.3e .. %.3e GeV (tree), %.3e .. %.3e GeV (one-loop)' %
              (mR, min(m2), max(m2), min(math.sqrt(low(r, 'loop') / (r['g_star'] ** 2 / 2)) * mR for r in s2),
               max(math.sqrt(low(r, 'loop') / (r['g_star'] ** 2 / 2)) * mR for r in s2)))
    rat = []
    for r in sel:
        r0 = seen[(r['mR'], r['lamN'], r['pattern'], r['ynu_mode'], 0.0)]
        rat.append((low(r) / low(r0), low(r, 'loop') / low(r0, 'loop'), r))
    rat.sort(key=lambda z: z[0])
    r = rat[0][2]
    print('  smallest [lighter doublet m^2 at f] / [at f = 0]: tree %.4f (one-loop %.4f) at m_R %.3e lam_N %.3f %s f %.1f y_nu %s' %
          (rat[0][0], rat[0][1], r['mR'], r['lamN'], r['pattern'], r['f'], r['ynu_mode']))
    r1 = min(rat, key=lambda z: z[1])
    print('  smallest one-loop ratio: %.4f at m_R %.3e lam_N %.3f %s f %.1f y_nu %s' %
          (r1[1], r1[2]['mR'], r1[2]['lamN'], r1[2]['pattern'], r1[2]['f'], r1[2]['ynu_mode']))
    print('  B: %.3e .. %.3e ; B_fermion/B_vector %.3f .. %.3f ; scalar share of B %.3f .. %.3f' %
          (min(r['vac']['B'] for r in sel), max(r['vac']['B'] for r in sel), min(r['vac']['B_fermion'] / r['vac']['B_vector'] for r in sel),
           max(r['vac']['B_fermion'] / r['vac']['B_vector'] for r in sel), min(r['vac']['B_scalar'] / r['vac']['B'] for r in sel),
           max(r['vac']['B_scalar'] / r['vac']['B'] for r in sel)))
    print('  Lam_b/M_WR %.4g .. %.4g ; Lam_b %.3e .. %.3e GeV ; points with Lam_b above 2.435e18 GeV: %d' %
          (min(r['Lb_over_MWR'] for r in sel), max(r['Lb_over_MWR'] for r in sel), min(r['Lb_GeV'] for r in sel),
           max(r['Lb_GeV'] for r in sel), sum(1 for r in sel if r['Lb_GeV'] > MPL)))
    for lN in sorted(set(r['lamN'] for r in sel)):
        s2 = [r for r in sel if r['lamN'] == lN]
        print('     lam_N %.3f: %3d points, Lam_b/M_WR %.4g .. %.4g, ln(Lam_b/mu*) %.3f .. %.3f, pole %.1f .. %.1f e-folds, doublet/M_WR %.3f .. %.3f, D_L mass/M_WR %.3f .. %.3f' %
              (lN, len(s2), min(r['Lb_over_MWR'] for r in s2), max(r['Lb_over_MWR'] for r in s2), min(r['lnLb_mustar'] for r in s2),
               max(r['lnLb_mustar'] for r in s2), min(r['pole_efolds'] for r in s2), max(r['pole_efolds'] for r in s2),
               min(math.sqrt(low(r) / (r['g_star'] ** 2 / 2)) for r in s2), max(math.sqrt(low(r) / (r['g_star'] ** 2 / 2)) for r in s2),
               min(math.sqrt(np.mean(r['vac']['tree']['m2_L']) / (r['g_star'] ** 2 / 2)) for r in s2),
               max(math.sqrt(np.mean(r['vac']['tree']['m2_L']) / (r['g_star'] ** 2 / 2)) for r in s2)))
    le = [r['lam_eff_d'] if np.mean(r['vac']['tree']['m2_d']) <= np.mean(r['vac']['tree']['m2_u']) else r['lam_eff_u'] for r in sel]
    print('  4 (Lam_h - K^2/4B) for the lighter doublet: %.4f .. %.4f ; positive at %d points' % (min(le), max(le), sum(1 for x in le if x > 0)))
print('one-loop failures by (lam_N, f):')
from collections import Counter
c = Counter((r['lamN'], r['f'], r['pattern']) for r in recs if r['controlled_tree'] and not r['controlled_loop'])
for k in sorted(c):
    print('   lam_N %.3f f %.1f %s: %d of %d' % (k[0], k[1], k[2], c[k], sum(1 for r in recs if (r['lamN'], r['f'], r['pattern']) == k)))
print('seconds of computing in the grid: %.0f' % sum(r['seconds'] for r in recs if not r.get('copy_of_S')))
print('lam_N = 0.6: unitarity %.4f ; pole e-folds %.2f .. %.2f' % (2 * 0.6 * 22 / (16 * math.pi), min(r['pole_efolds'] for r in recs if r['lamN'] == 0.6), max(r['pole_efolds'] for r in recs if r['lamN'] == 0.6)))
