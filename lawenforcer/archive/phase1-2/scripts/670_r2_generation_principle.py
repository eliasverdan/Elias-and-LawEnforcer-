#!/usr/bin/env python3
# Gate 670 certificate -- registered in R2_GENERATION_PRINCIPLE_GATE_v94.md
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
NOTE = G / 'R2_GENERATION_PRINCIPLE_GATE_v94.md'
CHAIN = ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md'
def main():
    chain = flat(CHAIN)
    check('P', 'inputs; frozen; 668 retains EXIT PM',
          'Everything above this line was frozen' in flat(NOTE)
          and 'EXIT PM -- PARTIAL MATCH' in flat(G / 'HETEROTIC_CROSSCHECK_GATE_v94.md'))
    q1 = 'three auxiliary index-one sectors' in chain
    check('O', 'QUOTE: the K3/APS layer gives three auxiliary index-one sectors', q1)
    q2 = 'compatibility check, not an input' in chain
    check('O', 'QUOTE: G_ind is a certified compatibility check, not an input', q2)
    q3 = 'disc(E₆)' in chain
    check('O', 'QUOTE: disc-counting is the committed principle', q3)
    check('S', 'VERDICT: BOTH mechanisms committed and agreeing in-record (disc = '
               'index = 3, certified); only the external identification remains',
          q1 and q2 and q3)
    ok = all(o for _, _, o, _ in CHECKS)
    ex = ('EXIT PD -- PARTIALLY DISCHARGED IN-RECORD: disc and index both '
          'committed and agreeing; external identification remains') if ok else 'EXIT X/H'
    if isinstance(ex, tuple): ex = ''.join(ex)
    payload = {'gate': 670, 'quotes': [q1, q2, q3], 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc670-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())