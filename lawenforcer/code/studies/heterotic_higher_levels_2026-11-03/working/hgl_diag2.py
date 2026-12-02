"""hgl_diag2.py -- POST-HOC CROSS-CHECKS for Test HG-L, written at the referee dispositions (3 Nov 2026, REPORT
sec. 9). NOT pre-registered; nothing here can change the verdict. It imports the frozen hgl_scan.py (whose start-up
hash check runs) and reuses its functions unchanged, to check with the author's engine three numbers the referee
computed with its own code (working/referee_checks/rc4, rc5):
  D4 (referee O1) the decisive contents over EVERY strict-K2 LR set with k4, k <= 99, not only the (S) sets;
  D5 (referee O3, S2) the B-fam bound from m_R = M_t, as PROTOCOL sec. 4.6 states, and the k = 5, 7 bounds on g_s;
  D6 (referee S3) the couplings where the G-X path stops.
Run from this folder: python -B hgl_diag2.py > hgl_diag2_output.txt
"""
import math
import hgl_scan as H

print()
print('POST-HOC CROSS-CHECKS AT THE DISPOSITIONS (not pre-registered; they cannot change the verdict)')
MR0 = H.find_mr0()
ALL = [(k4, k) for k4 in range(1, H.KMAX + 1) for k in range(1, H.KMAX + 1) if H.strict_k2(k4, k, k)]
S = [(k4, k) for (k4, k) in ALL if H.s_pass(k4, k)]
print('m_R0 = %.4e GeV; strict-K2 LR sets with k4, k <= %d: %d; of them (S) sets: %d' % (MR0, H.KMAX, len(ALL), len(S)))

print()
print('D4 decisive contents over every strict-K2 LR set (k4, k odd <= %d)' % H.KMAX)
for name in ('G-min', 'G-conj'):
    s = H.ps_path(MR0, H.CONT[name])
    grid = H.path_grid(s)
    pts = [H.point(k4, k, L, s.sol(L), MR0) for (k4, k) in ALL for L in H.roots(s, grid, k4, k)]
    win = [p for p in pts if p['win']]
    ins = [p for p in pts if abs(p['mism']) <= H.TOL_LOG and p['mu'] > p['mR']]
    print('  %s: %d roots; window points at the cap: %s' % (name, len(pts), ', '.join(
        '(%d;%d,%d) g_s %.3f' % (p['k4'], p['k'], p['k'], p['gs']) for p in win) or 'NONE'))
    if ins:
        p = min(ins, key=lambda q: q['gs'])
        print('    least g_s with |log10(mu/M_s)| <= 0.3: %.4f at (%d;%d,%d), mu %.3e, log10 %+0.3f, (S) set: %s'
              % (p['gs'], p['k4'], p['k'], p['k'], p['mu'], p['mism'], (p['k4'], p['k']) in S))
    lo = [p for p in pts if p['gs'] <= H.GS_MAX]
    if lo:
        p = min(lo, key=lambda q: abs(q['mism']))
        print('    roots with g_s <= 1.5: %d; nearest to the window: (%d;%d,%d) mu %.3e log10 %+0.3f g_s %.3f'
              % (len(lo), p['k4'], p['k'], p['k'], p['mu'], p['mism'], p['gs']))
    print('    max 1/aL on the path above m_R0: %.3f' % max(H.path_grid(s)[2]))

print()
print('D5 bound check on B-fam from m_R = M_t = %.2f GeV, at MU_CAP = %.4e GeV' % (H.Mt, H.MU_CAP))
s = H.ps_path(H.Mt * (1 + 1e-9), H.CONT['B-fam'], mu_max=H.MU_CAP)
y = s.sol(math.log(H.MU_CAP))
a4, aL = H.AI(y[0]), H.AI(y[1])
print('  1/a4 %.3f, 1/aL %.3f (the frozen run started at 200 GeV: 72.679, 49.088)' % (a4, aL))
for k, k4min in ((9, 9), (7, 15), (5, 39)):
    bound = min(aL, k / k4min * a4)
    print('  k = %d (least k4 in (S) %d): 1/aL at a window point <= min(%.3f, (k/k4) x %.3f) = %.3f -> g_s >= %.4f'
          % (k, k4min, aL, a4, bound, math.sqrt(4 * math.pi * k / bound)))

print()
print('D6 where the G-X path stops')
s = H.ps_path(MR0, H.CONT['G-X'])
y = s.y[:, -1]
print('  status %d, stop at mu %.4e GeV: 1/a4 %.3f, 1/aL %.3f, 1/aR %.3f' % (s.status, math.exp(s.t[-1]), H.AI(y[0]),
                                                                          H.AI(y[1]), H.AI(y[2])))
