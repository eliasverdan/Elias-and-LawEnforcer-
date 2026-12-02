"""Referee scratch, round 2 (Test M-Sigma). Label logic only: no solve, no Sigma, no engine run.

Question: can the frozen label code (msig_common.member_summary, v3) turn a MARGINAL miss into NO TARGET (robust) when
the grid points where the curve comes closest are explored only thinly (a census that solved a few scan points and
found no root)?

Construction (synthetic records built from the map's LRT curve, as control K9 does):
 A. the map's curve lifted by +0.8 GeV: the closest point (10^16.50) misses W_exp by 0.314 GeV, inside the kill window
    (0.58 + 0.3946) -> expected NO TARGET (marginal);
 B. the same curve with 16.25, 16.50, 16.75 and 17.00 replaced by 'no fit' points whose rule scan and census each
    solved 3 of 116 scan points (at n = 5.90-6.00, M_h below 125.20, no root). Nothing else changes.
"""
import os, sys, json, copy, pathlib
os.environ.setdefault('MSIG_DRY', '1')
SCR = pathlib.Path(__file__).resolve().parents[3] / 'scripts'
sys.path.insert(0, str(SCR))
sys.path.insert(0, str(SCR / '_deps'))
import msig_common as S

cur = json.loads((S.SR / 'results' / 'pbm_curve_LRT.json').read_text(encoding='utf-8'))
DK = 0.3946                                    # the dry run's Delta'_kill (C4 of run 4)


def lifted(c, d):
    c = copy.deepcopy(c)
    for rr in list(c['points'].values()) + [c['anchor']]:
        if 'Mt' in rr:
            rr['Mt'] += d
    return c


A = lifted(cur, 0.8)
sA = S.member_summary(A, True, None, None, DK)
thin_grid = [(5.9, -3.0, 0.1, True, None), (5.95, -3.2, 0.1, True, None), (6.0, -3.4, 0.1, True, None)]
B = copy.deepcopy(A)
hidden = (16.25, 16.5, 16.75, 17.0)
for lk in hidden:
    B['points']['%.2f' % lk] = dict(logk=lk, error='no genuine root (synthetic)',
                                    fit=dict(method='scan', n_grid_solved=3, max_Mh_consistent_grid=121.8,
                                             grid=thin_grid))
census = dict(points=[dict(label='synthetic', logk=lk, scan=dict(roots=[], n_grid_solved=3, above_range=False))
                      for lk in hidden])
sB = S.member_summary(B, True, None, census, DK)
for lab, s in (('A (lifted +0.8, full curve)', sA), ('B (A with 16.25-17.00 thinly explored)', sB)):
    print('%-40s label %-22s miss %+.4f  statuses %s  unsolved_for_cap %d  reason: %s'
          % (lab, s['label'], s['miss'], [(p['logk'], p['status']) for p in s['curve'] if 16.0 <= p['logk'] <= 17.25],
             s['counts']['unsolved_for_cap'], s['label_reason']))
print('verdict if all three labelled members looked like B:', S.verdict_of({k: sB['label'] for k in S.LABELLED}, True))
print('verdict if all three labelled members looked like A:', S.verdict_of({k: sA['label'] for k in S.LABELLED}, True))
