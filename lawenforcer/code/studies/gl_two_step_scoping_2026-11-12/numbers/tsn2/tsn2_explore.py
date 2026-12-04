"""Test TS-N2, EXPLORATORY additions (outside the frozen grid; they cannot change the word).
 X1. f beyond the grid's 0.8: for a few (m_R, lam_N, pattern, y_nu) lines, f is raised in steps of 0.1 until the point
     can no longer be solved (B <= 0 on NEUTRAL, a pole below Lam_b, or no vacuum). Question: does the lighter
     doublet's mass^2 reach zero before B does?
 X2. depth of the one-loop potential along named directions at a few CONTROLLED grid points: for a unit direction n
     with B(n) > 0 the ray has its minimum at r = mu* exp(-(lam + A)/2B - 1/4) with V = -(B/2) r^4. This is NOT the
     protocol's "lowest stationary point" test (that test is defined at a crossing f*, and there is none); it is a
     look at the same question at ordinary points.
Usage: python tsn2_explore.py > tsn2_explore_run1_output.txt
"""
import json
import math
import sys
import time

import numpy as np

from tsn2_engine import Engine
import tsn2_flow as fl

E = Engine()
print('python', sys.version.split()[0], 'numpy', np.__version__)
t0 = time.time()
print('\n===== X1: f beyond the grid =====')
print(' m_R        lam_N  pat ynu    f     status                         ln(Lb/mu*)  Lb/M_WR     B x1e3   Bferm/Bvec  pole  '
      'm2_d/v2 tree|loop     m2_u/v2 tree|loop     m2(D_L) tree  dR++ tree  neutral ctrl')
lines = [(mR, lN, p, ym) for mR in (3.236e10, 3.162e13) for lN in (0.01, 0.1) for p in ('S', 'D') for ym in ('0', 'ht')]
out = open('tsn2_explore_run1.jsonl', 'a')
for mR, lN, p, ym in lines:
    L0 = None
    f = 0.8
    while f < 3.01:
        try:
            r = fl.solve_point(E, mR, lN, p, f, ym, L0=L0)
        except Exception as ex:
            r = dict(status='EXCEPTION %r' % (ex,))
        r['explore'] = 'X1'
        out.write(json.dumps(r, default=float) + '\n'); out.flush()
        if r.get('status') == 'ok' and 'vac' in r and 'tree' in r['vac']:
            v = r['vac']; L0 = r['L']
            ct, cl, why = fl.controlled(r)
            print(' %.3e  %.3f  %s   %-4s  %.2f  %-30s %8.3f  %10.4g  %7.4f  %8.4f  %5.1f  %.5f|%.5f  %.5f|%.5f  %.5f  %.5f  %s %s' %
                  (mR, lN, p, ym, f, r['status'], r['lnLb_mustar'], r['Lb_over_MWR'], 1e3 * v['B'], v['B_fermion'] / v['B_vector'],
                   r['pole_efolds'], np.mean(v['tree']['m2_d']), np.mean(v['loop']['m2_d']) if 'loop' in v else float('nan'),
                   np.mean(v['tree']['m2_u']), np.mean(v['loop']['m2_u']) if 'loop' in v else float('nan'),
                   np.mean(v['tree']['m2_L']), max(v['tree']['m2_R']), r.get('first_flat', {}).get('neutral'), ct), flush=True)
        else:
            extra = ''
            if 'B' in r:
                extra = 'B = %.3e (scalar %.2e, vector %.2e, fermion %.2e) at L = %.2f' % (r['B'], r['B_scalar'], r['B_vector'],
                                                                                         r['B_fermion'], r['L'])
            print(' %.3e  %.3f  %s   %-4s  %.2f  %s %s' % (mR, lN, p, ym, f, r.get('status'), extra), flush=True)
            break
        f = round(f + 0.1, 10)
print('X1 time %.0f s' % (time.time() - t0))

print('\n===== X2: depth along named directions at CONTROLLED grid points =====')
print(' V_min(n) = -(B/2) r^4, r = mu* exp(-(lam + A)/2B - 1/4); printed: lam(n), A, B, ln(r/mu*), ln|V_min/V_min(NEUTRAL)|')
for mR, lN, p, f, ym in ((3.162e13, 0.1, 'S', 0.4, 'ht'), (3.236e10, 0.1, 'D', 0.6, 'ht'), (3.162e13, 0.01, 'S', 0.0, '0'),
                          (3.236e10, 0.3, 'D', 0.8, 'ht')):
    r = fl.solve_point(E, mR, lN, p, f, ym, with_loop=False, verify=False)
    y0, sm = fl.start_state(E, mR, p, f, ym)
    yL = E.run_gy(y0, r['L']); rd = fl.run_down(E, yL, lN * E.cN, r['L']); ys = rd['ystar']
    C2d = E.C2d(ys[8:]); g, gB, yv = ys[1], ys[2], ys[3:8]
    print(' point m_R %.3e lam_N %.3f %s f %.1f y_nu %s (ln Lb/mu* = %.3f):' % (mR, lN, p, f, ym, r['lnLb_mustar']))
    ref = None
    rng = np.random.default_rng(5)
    dirs = dict(E.named)
    for k in range(6):
        x = rng.normal(size=20); dirs['random_%d' % k] = x / np.linalg.norm(x)
    for name, n in dirs.items():
        lam = float(ys[8:] @ E.B.val(n)); A, B = E.AB(C2d, n, g, gB, yv)
        if B > 0:
            lnr = -(lam + A) / (2 * B) - 0.25
            lnV = math.log(B / 2) + 4 * lnr
            if name == 'NEUTRAL_R':
                ref = lnV
            print('   %-11s lam %+.6f A %+.6f B %+.6f ln(r/mu*) %+10.3f  ln(depth/depth_NEUTRAL) %+10.3f' %
                  (name, lam, A, B, lnr, lnV - ref))
        else:
            print('   %-11s lam %+.6f A %+.6f B %+.6f  B <= 0: no minimum along this ray at one loop' % (name, lam, A, B))
print('total time %.0f s' % (time.time() - t0))
