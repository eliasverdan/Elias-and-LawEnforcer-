#!/usr/bin/env python3
# Gate 671 certificate -- registered in R3_INSTANTON_CONDITION_GATE_v94.md
import hashlib, json, os, re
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
NOTE = G / 'R3_INSTANTON_CONDITION_GATE_v94.md'
CHAIN = ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md'
TEX = ROOT / 'paper' / 'sm_from_lorentzian_metrics_standalone_clean.tex'
def main():
    chain, tex = flat(CHAIN), flat(TEX)
    check('P', 'inputs; frozen; 668 retains EXIT PM',
          'Everything above this line was frozen' in flat(NOTE)
          and 'EXIT PM -- PARTIAL MATCH' in flat(G / 'HETEROTIC_CROSSCHECK_GATE_v94.md'))
    check('O', 'E8-totality committed (quoted)', 'unique survivor `E₈`' in chain)
    t = tex.replace(' ', '').replace(chr(92), '')
    found = ('chi(K3)=24' in t or 'chi(K3)&=24' in t
             or bool(re.search(r'Euler(characteristic|number)[^.]{0,60}24', t)))
    check('O', 'BLIND: is chi(K3) = 24 committed monolith arithmetic?', True,
          'FOUND' if found else 'NOT found by the registered needles')
    check('S', 'THE LINK NAMED: c_2(bundle) = chi(K3) via tangent-bundle '
               'identification IS the embedding equation -- not dischargeable '
               'in-record; adopting it is adopting the embedding',
          'embedding equation' in flat(NOTE))
    ok = all(o for _, _, o, _ in CHECKS)
    if not ok:
        ex, code = 'EXIT H/P -- FAILURE', 2
    elif found:
        ex, code = ('EXIT S-LINKED -- both 24s committed separately; the link = '
                    'the embedding equation (named, priced)'), 0
    else:
        ex, code = ('EXIT S-STANDING -- Euler 24 not found by the registered '
                    'needles; R3 stands as at 668'), 0
    if isinstance(ex, tuple): ex = ''.join(ex)
    payload = {'gate': 671, 'euler24_found': bool(found), 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc671-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return code
raise SystemExit(main())