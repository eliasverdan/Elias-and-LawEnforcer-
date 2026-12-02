"""hgl_diag.py -- POST-HOC DIAGNOSTICS for Test HG-L (3 Nov 2026), written after the frozen run. NOT pre-registered;
nothing here can change the verdict. It imports the frozen hgl_scan.py (whose start-up hash check runs) and reuses its
functions unchanged, to locate the roots that hgl_scan_output.txt does not list:
  D1 the decisive-content roots at the small (S) sets, including the protocol's predicted (11;9,9);
  D2 the least g_s over all roots at each scale tolerance (the cap-tolerance frontier);
  D3 the one-loop closed form at (11;9,9) next to the two-loop root, to show where the prediction went wrong.
Run from this folder: python -B hgl_diag.py > hgl_diag_output.txt
"""
import math
import numpy as np
import hgl_scan as H

print()
print('POST-HOC DIAGNOSTICS (not pre-registered; they cannot change the verdict)')
MR0 = H.find_mr0()
S = [(k4, k) for k4 in range(1, H.KMAX + 1) for k in range(1, H.KMAX + 1) if H.strict_k2(k4, k, k) and H.s_pass(k4, k)]
print('m_R0 = %.4e GeV; (S) sets: %d' % (MR0, len(S)))
SMALL = [(11, 9), (9, 11), (15, 7), (39, 5), (13, 9), (11, 11), (13, 11), (15, 9), (15, 11), (17, 13), (19, 15),
         (21, 17), (23, 19), (25, 19)]
for name in ('G-min', 'G-conj'):
    s = H.ps_path(MR0, H.CONT[name])
    grid = H.path_grid(s)
    pts = [H.point(k4, k, L, s.sol(L), MR0) for (k4, k) in S for L in H.roots(s, grid, k4, k)]
    print()
    print('D1 %s: roots at small (S) sets (mu, M_s, log10(mu/M_s), g_s, 1/a4, 1/aL)' % name)
    for (k4, k) in SMALL:
        rs = [p for p in pts if (p['k4'], p['k']) == (k4, k)]
        if not rs:
            print('   (%2d;%2d,%2d) no root in (m_R0, 1e21 GeV]' % (k4, k, k))
        for p in rs:
            print('   (%2d;%2d,%2d) mu %.3e  M_s %.3e  %+0.3f  g_s %.3f  1/a4 %.2f  1/aL %.2f'
                  % (k4, k, k, p['mu'], p['Ms'], p['mism'], p['gs'], p['a4'], p['aL']))
    print('D2 %s: least g_s over all roots with |log10(mu/M_s)| <= tol:' % name)
    for tol in (0.1, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 99.0):
        c = [p for p in pts if abs(p['mism']) <= tol]
        if c:
            p = min(c, key=lambda q: q['gs'])
            print('   tol %5.2f: g_s %.4f at (%d;%d,%d), mu %.3e, log10 %+0.3f' % (tol, p['gs'], p['k4'], p['k'], p['k'],
                                                                              p['mu'], p['mism']))
        else:
            print('   tol %5.2f: none' % tol)
    print('   least g_s over every root at k = 9: %s' %
          ', '.join('(%d;9,9) %.3f' % (p['k4'], p['gs']) for p in sorted([q for q in pts if q['k'] == 9],
                                                                         key=lambda q: q['gs'])[:3]))
# D3: the one-loop closed form at (11;9,9), G-min, from the two-loop values at m_R0
y0 = H.match_up(H.run_sm(MR0, loops=2))
a40, aL0 = H.AI(y0[0]), H.AI(y0[1])
b = H.CONT['G-min']['b']
r4, rL = -b[0] / (2 * math.pi), -b[1] / (2 * math.pi)
t = (11 / 9 * aL0 - a40) / (r4 - 11 / 9 * rL)
mu1 = MR0 * math.exp(t)
aL1 = aL0 + rL * t
gs1 = math.sqrt(4 * math.pi * 9 / aL1)
print()
print('D3 (11;9,9), G-min, one loop from m_R0 (1/a4 %.3f, 1/aL %.3f; rates %+.4f, %+.4f per e-fold): mu %.3e, '
      'g_s %.3f, log10(mu/M_s) %+0.3f' % (a40, aL0, r4, rL, mu1, gs1, math.log10(mu1 / (H.KAP * gs1))))
s = H.ps_path(MR0, H.CONT['G-min'])
for Lq in np.linspace(math.log(MR0), math.log(1e18), 5)[1:]:
    yq = s.sol(Lq)
    print('   two loops at mu %.3e: 1/a4 %.3f (one loop %.3f), 1/aL %.3f (one loop %.3f)'
          % (math.exp(Lq), H.AI(yq[0]), a40 + r4 * (Lq - math.log(MR0)), H.AI(yq[1]), aL0 + rL * (Lq - math.log(MR0))))
