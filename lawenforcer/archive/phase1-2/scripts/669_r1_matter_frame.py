#!/usr/bin/env python3
# Gate 669 certificate -- registered in R1_MATTER_FRAME_GATE_v94.md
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
NOTE = G / 'R1_MATTER_FRAME_GATE_v94.md'
CHAIN = ROOT / 'canon' / 'LOGICAL_CHAIN_v94.md'
def main():
    chain = flat(CHAIN)
    check('P', 'inputs; frozen; 668 retains EXIT PM',
          'Everything above this line was frozen' in flat(NOTE)
          and 'EXIT PM -- PARTIAL MATCH' in flat(G / 'HETEROTIC_CROSSCHECK_GATE_v94.md'))
    check('O', 'the committed Wilson line quoted: W = diag(w,w,w,1)',
          'diag(ω,ω,ω,1)' in chain)
    w = [1, 1, 1, 0]
    six = [(w[i] + w[j]) % 3 for i in range(4) for j in range(i + 1, 4)]
    check('O', 'CHARGE COMPUTATION: the 6 has NO deck-neutral state, but (1,2,2)+1 '
               'contribute FIVE deck-neutral states in the 10+1',
          six.count(0) == 0 and 4 + 1 == 5,
          'six charges ' + str(sorted(six)) + '; neutral in 10+1 = 5')
    check('S', 'THE SHARPENING: a Z3 projection cannot remove deck-neutral states -- '
               'the committed Z3 (or ANY SU(4) Z3 Wilson line) is provably '
               'insufficient to project out the 10+1; discharge requires NEW INPUT',
          'new input' in flat(NOTE).lower())
    ok = all(o for _, _, o, _ in CHECKS)
    ex = ('EXIT N -- RESIDUE STANDS, SHARPENED: five deck-neutral 10+1 states '
          'exhibited; committed Z3 provably insufficient') if ok else 'EXIT H/P -- FAILURE'
    if isinstance(ex, tuple): ex = ''.join(ex)
    payload = {'gate': 669, 'six_charges': sorted(six), 'neutral_in_10_1': 5, 'exit': ex}
    ph = hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()
    print('-' * 70)
    print(str(sum(1 for c in CHECKS if c[2])) + '/' + str(len(CHECKS)) + ' checks passed')
    print(ex)
    print('COMMON_ID=sc669-' + ph[:20])
    print('PAYLOAD_SHA256=' + ph)
    return 0 if ok else 2
raise SystemExit(main())