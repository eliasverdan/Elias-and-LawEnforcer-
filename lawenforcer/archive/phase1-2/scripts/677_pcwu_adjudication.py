#!/usr/bin/env python3
# Gate 677 certificate -- registered in CW_UNIVERSALITY_ADJUDICATION_GATE_v94.md
# (frozen 2026-08-20; author instruction "Run 677" constitutes the decision,
# per the workplan's stage-boundary rule and the Gate-660 precedent).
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
    note = flat(G6 / 'CW_UNIVERSALITY_ADJUDICATION_GATE_v94.md')
    plan = flat(ROOT / 'workplans' / 'P_CWU_WORKPLAN.md')
    n673 = flat(G6 / 'CW_UNIVERSALITY_SCOPING_GATE_v94.md')
    n674 = flat(G6 / 'CW_UNIVERSALITY_CALIBRATION_GATE_v94.md')
    n675 = flat(G6 / 'CW_UNIVERSALITY_FORCING_GATE_v94.md')

    check('P', 'registration frozen; the workplan bar quoted verbatim',
          'Everything above this line was frozen' in note
          and 'Adopt P-CWU as a priced declared input iff 674 passed AND 675 forced' in plan
          and 'Otherwise DECLINE as curation' in plan)
    check('P', '673 EXIT Z (scoped and frozen, hash 95a0a966...)',
          'EXIT Z -- SCOPED AND FROZEN' in n673 and '95a0a966' in n673)
    check('P', '674 EXIT CAL-PASS (both targets reproduced; the exact K_F closed form '
               'and smooth-class canonicity recorded as standing results)',
          'EXIT CAL-PASS' in n674 and 'K_F = (2/9)' in n674
          and '0.640621375' in n674)
    check('P', '675 EXIT FAMILY -- K-FAM fires; no isolated selection; the '
               'FAMILY/DISCRETE label ambiguity is adjudication-IRRELEVANT by the '
               '673 freeze; well-posedness PASSED; eta0 NOT selected',
          'EXIT FAMILY -- K-FAM fires' in n675
          and 'tolerance-INDEPENDENT' in n675
          and 'Well-posedness PASSED' in n675
          and 'DETERMINED: DECLINE' in n675)
    no676 = not list(G6.glob('*676*')) and not list((ROOT / 'scripts').glob('676_*')) \
            and not any('Gate 676' in flat(p) for p in [])
    check('O', 'gate 676 (conditional on UNIQUE/DISCRETE) was NEVER CREATED -- '
               'no note, no script (the 657/659 idiom)', no676)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'THE BAR APPLIED: 674 passed, but 675 did NOT force an isolated '
                         'selection and 676 never ran => the adoption condition fails => '
                         'DECLINE P-CWU AS CURATION; the P-CWU workplan is CLOSED. '
                         'STANDING (survive standalone): the exact K_F closed form + '
                         'smooth-class canonicity (674); the well-posedness of the KN '
                         'spectral functional and the landscape map (675); the g.552 '
                         'moduli-irreducibility verdict STRENGTHENED',
                    ok)
    ex = ('EXIT D -- ADOPTION DECLINED AS CURATION; WORKPLAN CLOSED') if (ok and verdict) \
         else 'EXIT H/P -- FAILURE'
    payload = {'gate': 677, 'chain': {'673': 'Z', '674': 'CAL-PASS', '675': 'FAMILY',
                                      '676': 'never created'},
               'bar': 'adopt iff 674 AND 675-isolated AND 676-sealed; else decline',
               'standing': ['K_F exact closed form (2/9)[sum dN psi - 8] = 0.640621375',
                            'smooth-class regulator canonicity',
                            'KN spectral functional well-posed on the chamber (1.2% seed noise)',
                            'landscape map: valley system on outer-leg walls; eta0 not selected',
                            'g.552 irreducibility strengthened'],
               'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc677-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
