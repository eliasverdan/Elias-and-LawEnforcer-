"""Referee GL-N, items 2 and 4 (readings): which admitted (vt > 0, P_F) strict passes of the record can coincide with an
in-band point of W1, and at what M_WR' = k m_R; and whether the type-II size each would then need stays inside that
pass's own P_F window.

Scaling used (ARGUED from the record's equations; Test BAU sec. 1.3-1.5, Test BAU-S sec. 1.3-1.4):
  - At fixed heavy masses M_i the light block mhat = (vt/w) M_R^* + m_D M_R^{-1} m_D^T and every leptogenesis input of
    H2 (h, K, eps^I, eps^II with mhat^II = (vt/w) M_R^*) depend on vt/w only, so w -> k w needs vt -> k vt.
  - P_F's own size: vt = 4 c_eff w T_b / M_Delta^2 with T_b = Re Tr(G^* m_D^* G m_D^dag) ~ 1/w^2 at fixed M_i, and
    c_eff fixed by the masses. The window in |vt| therefore scales as 1/k with the record's absolute M_Delta band
    [m_R/3, 3 m_R], and as 1/k^3 if that band moves with M_WR'. Needed/window: k^2 or k^4 times the record's ratio.
In-band k ranges per W1 point (Lambda_b = 1e16): natural reading lambda_N <= 1, and lambda_N <= 30 (GL-N's range).
The running factor K (r7_running) lowers every in-band M_3 by 0.1-1.5 %; it is applied as K = 0.988 at k ~ 1.5.
Read-only.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json
import math
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
MR, GR, KRUN = 4.518e13, 0.540755, 0.988
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def num(v):
    return float(v) if isinstance(v, str) and v in ('inf', '-inf', 'nan') else v


def strict(e):
    if not e.get('accepted'):
        return False
    p = num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
    return bool(p and e.get('hierarchical') and num(e['Delta']) <= 10.0)


# in-band points: (f, pattern) -> (k at lambda_N = 30, k at lambda_N = 1, k at band entry = 1.7)
PTS = {(0.4, 'D'): (5.90e13 / MR, 7.634e13 / MR), (0.5, 'D'): (5.52e13 / MR, 7.155e13 / MR),
       (0.5681, 'D'): (5.106e13 / MR, 6.621e13 / MR), (0.5681, 'S/H'): (5.818e13 / MR, 7.52e13 / MR)}
light = []
d2 = json.loads((RES / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
light += [('BAU-S ' + k, e) for k, j in d2['jobs'].items() for e in j.get('exact', [])]
dd = json.loads((RES / 'bau_delta_run_run1.json').read_text(encoding='utf-8'))
light += [('BAU-D ' + k, e) for k, j in dd['jobs'].items() for e in j.get('exact', [])]
light = sorted([(k, e) for k, e in light if strict(e) and e['sgn'] > 0 and max(e['M']) < 8.2e13], key=lambda z: max(z[1]['M']))
say('admitted strict passes with M_3 < 8.2e13 GeV: %d (all vt > 0, all H2: %s)' % (len(light), all(k.endswith('H2') for k, _ in light)))
tally = {'nat': set(), 'l30': set(), 'nat_win2': set(), 'l30_win2': set(), 'nat_win4': set(), 'l30_win4': set()}
for k, e in light:
    M3 = max(e['M']); vt = num(e['avt']); hi = e['pf']['window_abs_vt'][1]
    say('  %-22s M_3 %.4g  vt %.3g  window_hi %.3g  (delta %.0f deg, R_lo %.3g)' % (
        k, M3, vt, hi, e['delta'] * 180 / math.pi if abs(e['delta']) < 7 else e['delta'], num(e['R_lo'])))
    for (f, pat), (k30, k1) in PTS.items():
        kneed = GR * M3 / (f * MR * KRUN)            # M_3 = K f k m_R / g_R
        for tag, lo in (('nat', k1), ('l30', k30)):
            if lo <= kneed <= 1.7:
                w2 = kneed ** 2 * vt <= hi
                w4 = kneed ** 4 * vt <= hi
                tally[tag].add(f)
                if w2:
                    tally[tag + '_win2'].add(f)
                if w4:
                    tally[tag + '_win4'].add(f)
                say('      matched by (%.4g, %s) in the %s reading at k = %.3f: window holds with absolute M_Delta band: %s ; with M_Delta ~ M_WR: %s'
                    % (f, pat, 'natural' if tag == 'nat' else 'lambda_N<=30', kneed, w2, w4))
say('f_max values with some admitted match:')
for tag, lab in (('nat', 'natural (lambda_N <= 1)'), ('l30', 'lambda_N <= 30 (GL-N)')):
    say('  %-24s any size: %s ; window held (k^2): %s ; window held (k^4): %s' % (
        lab, sorted(tally[tag]), sorted(tally[tag + '_win2']), sorted(tally[tag + '_win4'])))
(pathlib.Path(__file__).with_name('r9_match_light_passes_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
