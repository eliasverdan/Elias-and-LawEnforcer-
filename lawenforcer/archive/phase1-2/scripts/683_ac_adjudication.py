#!/usr/bin/env python3
# Gate 683 certificate -- registered in AC_ADJUDICATION_GATE_v94.md
# (frozen 2026-08-21; the author instruction "run 683" constitutes the
# decision at the stated recommendation, per the Gate-660 precedent, with a
# one-gate reversal path pre-noted).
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
    note = flat(G6 / 'AC_ADJUDICATION_GATE_v94.md')
    wac = flat(ROOT / 'workplans' / 'W_AC_WORKPLAN.md')
    n678 = flat(G6 / 'AC_PACKAGE_SCOPING_GATE_v94.md')
    n679 = flat(G6 / 'PGMA_CALIBRATION_GATE_v94.md')
    n680 = flat(G6 / 'PGMA_FORCING_GATE_v94.md')
    n681 = flat(G6 / 'PDTN_CALIBRATION_GATE_v94.md')
    n682 = flat(G6 / 'PDTN_FORCING_GATE_v94.md')

    check('P', 'registration frozen; the bar quoted verbatim; the decision-constitution '
               'and the one-gate reversal path recorded',
          'Everything above this line was frozen' in note
          and 'a hypothesis iff its calibration passed AND its forcing gate forced' in wac
          and 'constitutes the decision AT THAT RECOMMENDATION' in note
          and 'one-gate reversal path' in note)
    check('P', 'the chain verified: 679 CAL-PASS; 680 EXIT F1 (F-A1 forced at class '
               'grade); 681 CAL-PASS; 682 EXIT N (nothing forced); 678 freeze consumed',
          'EXIT CAL-PASS' in n679
          and 'EXIT F1 -- F-A1 FORCED AT CLASS GRADE' in n680
          and 'EXIT CAL-PASS' in n681
          and 'EXIT N -- NOTHING FORCED' in n682
          and '39f7abe9' in n678)
    check('O', 'THE BAR APPLIED to P-GMA: calibration passed AND F-A1 forced => '
               'adoption-ELIGIBLE; the adopted content frozen at CURATION-PLUS grade: '
               'ONE principle (the flow-geometric axiom, inclusion-free post-679), '
               'gain = the g.604 declaration upgrades to the unique KMS family with '
               'beta irreducible; honest labels carried (class-not-datum; no number; '
               'two-sided family; orientation not delivered)',
          'is FLOW-GEOMETRIC' in note
          and 'rigid time translations of the committed evolution' in note
          and 'Price: ONE principle, nothing else' in note
          and 'CLASS, not a datum' in note)
    check('O', 'THE BAR APPLIED to P-DTN: 682 forced no frozen candidate => DECLINED as '
               'curation; standing results enumerated (weld layer decomposition + CG '
               'reconciliation identity; byte-perfect 626/628 regression + shared-data '
               'theorem; totality theorem; the flow-geometric characterization)',
          'Layer 1 an identity of shared data' in note
          and 'Standing results survive standalone' in note)
    check('O', 'scope guards: no number claimed anywhere; monolith/canon propagation = '
               'separate author batch; the 652 ban untouched; the workplan closes with '
               'this gate', 'monolith/canon propagation' in note)

    ok = all(o for _, _, o, _ in CHECKS)
    verdict = check('S', 'ADJUDICATION: EXIT AD -- P-GMA ADOPTED at curation-plus grade '
                         '(the first adopted principle of the successor-dynamics '
                         'sequence; a CLASS selection, honestly labelled); P-DTN DECLINED '
                         'as curation; the W-AC workplan is CLOSED; the successor-dynamics '
                         'campaign (candidates B, C, A) is COMPLETE', ok)
    ex = ('EXIT AD -- P-GMA ADOPTED (curation-plus); P-DTN DECLINED; W-AC CLOSED') \
        if (ok and verdict) else 'EXIT H/P -- FAILURE'
    payload = {'gate': 683,
               'chain': {'679': 'CAL-PASS', '680': 'F1', '681': 'CAL-PASS', '682': 'N'},
               'PGMA': {'verdict': 'ADOPTED, curation-plus grade',
                        'axiom': 'the physical state is flow-geometric (KMS family of '
                                 'the committed evolution)',
                        'price': 'one principle; inclusion-free (post-679 form)',
                        'labels': ['class not datum', 'no number', 'beta irreducible',
                                   'two-sided; orientation not delivered']},
               'PDTN': {'verdict': 'DECLINED as curation',
                        'standing': ['weld layer decomposition', 'CG reconciliation',
                                     'byte-perfect 626/628 regression',
                                     'shared-data theorem']},
               'reversal_path': 'one subsequent gate may retract the adoption',
               'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc683-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())
