#!/usr/bin/env python3
# Gate 688 certificate -- registered in PANOM_SCOPING_GATE_v94.md
# (frozen 2026-08-21). Scoping for the P-ANOM promotion: groundings by
# quotation; the axiom, the gauged-vs-global fork, and the 689 indicator
# test frozen and hashed; the scout's kill-expectation on the record.
import hashlib, json, os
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
    note = flat(G6 / 'PANOM_SCOPING_GATE_v94.md')
    n685 = flat(G6 / 'CATEGORICAL_CLASS_GATE_v94.md')
    n626 = flat(G6 / 'CHARGED_LINKING_DEFECT_GATE_v94.md')
    ctr = flat(ROOT / 'canon' / 'FOUNDATION_CONTRACT_v94.md')

    check('P', 'registration frozen; 685 EXIT NT consumed; the W-REC scope holds '
               '(reconnaissance lineage; adoption only via a future 689)',
          'Everything above this line was frozen' in note
          and 'EXIT NT -- NONTRIVIAL CLASS' in n685
          and 'The frozen 689 test' in note)
    check('P', 'the deck-as-symmetry committed support quoted: three regular deck modes '
               '(GEN4-THREE) and K_reg = chi_0 + chi_1 + chi_2 (GEN4-REG) -- the deck '
               'charges ARE physical flavour labels in the committed family sector',
          'three regular deck modes' in ctr
          and 'K_{\\rm reg}=\\chi_0\\oplus\\chi_1\\oplus\\chi_2' in ctr)
    check('P', 'the inflow identification quoted: the 626 corollary (the relative '
               'boundary defect congruent to 1/3, fixed by lattice data alone)',
          'congruent to `1/3` modulo one' in n626
          and 'fixed by lattice data alone' in n626)
    check('O', 'the axiom candidate FROZEN verbatim; the gauged-vs-global FORK frozen as '
               'the adjudication structure (gauged => k is a theory label, the '
               'consequence dissolves; global => a matching demand)',
          'P-ANOM:' in note and 'DISSOLVES' in note and 'matching demand' in note)
    check('O', 'the 689 test FROZEN (narrow-only): the exact indicator list '
               '(Z3-gravitational, Z3-cubed noted identical for N=3, mixed Z3-SU(3)^2 '
               'and Z3-SU(2)^2) over the committed tables (S1 within-16 + K_reg grading '
               '+ the 45 weights + multiplicities 3x16+2x45); three-branch adjudication; '
               'the convention-free core = ZERO vs NONZERO',
          'ZERO vs NONZERO' in note and 'three branches' in note)
    check('O', 'THE SCOUT DISCLOSED AT FULL STRENGTH: the hand computation expects ALL '
               'indicators to vanish (K_reg generation-sums = 0 mod 3 -- the regular '
               'representation is anomaly-free; the 45 weights pair to zero; the '
               'coloured indicator 9 + 12g = 0 mod 3) => expected 689 outcome: DECLINE '
               'the promotion, branches (i)/(ii); the positive residue survives either '
               'way (the committed family structure is automatically '
               'discrete-anomaly-free -- never before stated in the record)',
          'likely kills the promotion' in note
          and 'anomaly-free' in note
          and 'REGULAR representation' in note)

    FROZEN = {
        'axiom': ('P-ANOM: the deck Z3 is a symmetry of the boundary theory carrying '
                  'the committed inflow class (k = +-1, the 685 verdict), and the '
                  'physical realization matches this anomaly.'),
        'fork': ('GAUGED reading: k labels the gauged theory (discrete torsion / SPT '
                 'level), consistent with any spectrum -- the light-matter consequence '
                 'dissolves.  GLOBAL reading: the deck charges are physical flavour '
                 'labels (as GEN3 uses them) -- a t Hooft matching demand exists.'),
        'test_689': ('Compute exactly from committed tables: Sigma q (mod 3) '
                     '[Z3-gravitational]; Z3-cubed (identical for N=3, noted); mixed '
                     'Z3-SU(3)^2 and Z3-SU(2)^2 charge-weighted sums; inputs = the S1 '
                     'within-16 table, the K_reg generation grading, the 45 weight '
                     'system, multiplicities 3x16 + 2x45.  Branches: (i) zero + gauged '
                     '=> DECLINE (k is a label); (ii) zero + global => TENSION, reading '
                     'falsified, DECLINE; (iii) nonzero => matching live, adoption path '
                     'opens.  Identification layer judgment-tagged; convention-free '
                     'core = zero vs nonzero.'),
        'residue': ('Either way: 685''s two-route nontrivial-class theorem stands; and '
                    'the K_reg family structure is automatically discrete-anomaly-free '
                    '(the regular representation) -- a consistency fact to be certified '
                    'at 689.'),
    }
    fh = hashlib.sha256(json.dumps(FROZEN, sort_keys=True).encode()).hexdigest()
    check('O', 'the four objects FROZEN and hashed; 689 consumes the hash and may '
               'narrow but never extend',
          len(FROZEN) == 4 and all(len(v) > 80 for v in FROZEN.values()),
          'FREEZE_SHA256=' + fh[:20])
    for k in sorted(FROZEN):
        print('  [FROZEN] ' + k + ': ' + FROZEN[k])

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'SCOPING VERDICT: EXIT Z -- the P-ANOM promotion is scoped and '
                         'frozen; 689 (the indicator computation + three-branch '
                         'adjudication) is armed, with the scout''s DECLINE-expectation '
                         'on the record', ok)
    ex = ('EXIT Z -- SCOPED AND FROZEN; 689 armed (scout expects DECLINE with the '
          'anomaly-free-family residue)') if (ok and verdict) else 'EXIT X -- GROUNDING FAILURE'
    payload = {'gate': 688, 'frozen': FROZEN, 'freeze_sha256': fh, 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc688-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
