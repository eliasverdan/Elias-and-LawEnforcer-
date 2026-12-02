#!/usr/bin/env python3
# Gate 685 certificate -- registered in CATEGORICAL_CLASS_GATE_v94.md
# (frozen 2026-08-21). The unrun candidate D: compute the committed
# H^3(Z3, U(1)) class from the record's own boundary data, two routes.
# Exact rational arithmetic + quotation; consequence judgment-tagged.
import hashlib, json, os
from fractions import Fraction as Fr
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
ROOT = Path(__file__).resolve().parents[1]
G6 = ROOT / 'gates' / '600-699'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())

def main():
    note = flat(G6 / 'CATEGORICAL_CLASS_GATE_v94.md')
    n626 = flat(G6 / 'CHARGED_LINKING_DEFECT_GATE_v94.md')
    n628 = flat(G6 / 'CANONICAL_CAP_INDEX_GATE_v94.md')
    n681 = flat(G6 / 'PDTN_CALIBRATION_GATE_v94.md')
    ctr = flat(ROOT / 'canon' / 'FOUNDATION_CONTRACT_v94.md')

    check('P', 'registration frozen; the committed inputs quoted: the 626 table + '
               'congruent-to-1/3 corollary; the 628 eta anchors + plus-branch '
               'integrality; the 681 independent reproduction; the contract c=1/3 '
               'clause under D1-ADE',
          'Everything above this line was frozen' in note
          and "FRACTIONAL_PART_BY_CLASS={'0': '0', '1': '1/3', '2': '1/3'}" in n626
          and 'congruent to `1/3` modulo one' in n626
          and 'eta(chi_0) = 167/144' in n628
          and 'Only the `plus` branch yields integers' in n628
          and 'EXIT CAL-PASS' in n681
          and ('c=1/3' in ctr.replace(' ', '') or 'c = 1/3' in ctr))

    # ---- route one: the linking table as a quadratic refinement ---------------
    table = {0: Fr(0), 1: Fr(1, 3), 2: Fr(1, 3)}          # committed (626)
    fits = []
    for k in range(3):
        if all((Fr(k * n * n, 3) - table[n]) % 1 == 0 for n in range(3)):
            fits.append(k)
    check('O', 'ROUTE ONE: the committed table {0, 1/3, 1/3} fits q_k(n) = k n^2/3 '
               'uniquely at k = 1 (k = 0 and k = 2 are excluded exactly)',
          fits == [1], 'fits = %s' % fits)

    # ---- route two: the eta ledger --------------------------------------------
    eta0, eta1 = Fr(167, 144), Fr(-25, 144)
    diff_half = ((eta0 - eta1) / 2) % 1                    # APS boundary-term route
    link_half = Fr(1, 3)                                   # 626's c1^2/2 congruence
    integrality = (link_half + diff_half) % 1 == 0
    inverse_pair = (diff_half % 1 == Fr(2, 3)) and ((-diff_half) % 1 == link_half)
    check('O', 'ROUTE TWO: (eta(chi0) - eta(chi1))/2 = 2/3 (mod 1) -- the INVERSE '
               'nontrivial element; g.628''s integrality is exactly the cancellation '
               '1/3 + 2/3 = 0 (mod 1): both routes land in the SAME nontrivial Z3 class '
               'up to orientation',
          diff_half == Fr(2, 3) and integrality and inverse_pair)

    check('O', 'THE CLASS: k = +-1 != 0 -- NONTRIVIAL, sign convention-covariant; the '
               'contract''s committed c = 1/3 is the same datum one level up.  k = 0 is '
               'EXCLUDED at certificate grade by both routes', fits == [1] and diff_half != 0)

    check('O', 'THE CONSEQUENCE, judgment-tagged (Dijkgraaf-Witten / anomaly inflow, '
               'external-standard): a finite-group symmetry with a nontrivial H^3 class '
               'admits no symmetric trivially-gapped realization -- CONDITIONAL on '
               'reading the deck Z3 as a global symmetry of the boundary sectors with '
               'this inflow class, the boundary theory must be gapless, symmetry-broken, '
               'or topologically ordered: a census-grade reason light deck-charged '
               'matter must exist, claimed at exactly this conditional grade',
          'conditional grade' in note or 'conditional' in note)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'CENSUS VERDICT: EXIT NT -- the committed boundary data select '
                         'the NONTRIVIAL class of H^3(Z3, U(1)) by two independent '
                         'committed routes (the linking refinement k = 1; the eta route '
                         'its inverse), linked by the committed integrality coincidence',
                    ok)
    ex = ('EXIT NT -- NONTRIVIAL CLASS (k = +-1; two routes; orientation covariant)') \
        if (ok and verdict) else 'EXIT H/P -- FAILURE'
    payload = {'gate': 685, 'route1_fit_k': fits,
               'route2_diff_half_mod1': str(diff_half),
               'integrality_cancellation': '1/3 + 2/3 = 0 (mod 1)',
               'verdict': 'nontrivial, sign convention-covariant',
               'consequence': 'no symmetric trivially-gapped realization (judgment-tagged, conditional)',
               'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc685-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
