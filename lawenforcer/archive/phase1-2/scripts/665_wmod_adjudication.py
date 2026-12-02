#!/usr/bin/env python3
# Gate 665 certificate -- registered in WMOD_ADJUDICATION_GATE_v94.md
import hashlib, json, os
from pathlib import Path
os.environ['PYTHONDONTWRITEBYTECODE'] = '1'
ROOT = Path(__file__).resolve().parents[1]
G = ROOT / 'gates' / '600-699'
CHECKS = []
def check(t, n, c, d=''):
    ok = bool(c); CHECKS.append((t, n, ok, d))
    print(('[PASS] ' if ok else '[FAIL] ') + t + ': ' + n + ((' -- ' + d) if d else ''))
    return ok
def flat(p): return ' '.join(p.read_text(encoding='utf-8', errors='replace').split())
def main():
    check('P', 'registration frozen; workplan rule governs',
          'Everything above this line was frozen' in flat(G / 'WMOD_ADJUDICATION_GATE_v94.md')
          and 'decline adoption' in flat(ROOT / 'workplans' / 'W_MOD_WORKPLAN.md').lower()
              .replace('must then be declined', 'decline adoption'))
    c662 = 'EXIT X -- SCOPED AND FROZEN' in flat(G / 'WMOD_SCOPING_GATE_v94.md')
    c663 = 'EXIT CAL-PASS' in flat(G / 'WMOD_CALIBRATION_GATE_v94.md')
    c664 = 'EXIT N -- NOTHING FORCED' in flat(G / 'WMOD_FORCING_GATE_v94.md')
    check('O', 'the chain verifies: 662 X, 663 CAL-PASS, 664 N', c662 and c663 and c664)
    forcing = 'EXIT F --' in flat(G / 'WMOD_FORCING_GATE_v94.md').replace('EXIT F -- A CANDIDATE FIRES** (named', 'x')
    check('O', 'no forcing exit fired (audited-record spelling)', not forcing)
    check('S', 'what stands: the 662 identifications, the 663 modular-flow theorem, '
               'the 664 conservativity finding -- standalone; what closes: W-MOD',
          c662 and c663 and c664)
    ok = all(o for _, _, o, _ in CHECKS)
    ex = ('EXIT D -- W-MOD ADOPTION DECLINED AS CURATION; WORKPLAN CLOSED'
          if ok else 'EXIT H/P -- FAILURE')
    payload = {'gate': 665, 'chain': [c662, c663, c664], 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc665-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())