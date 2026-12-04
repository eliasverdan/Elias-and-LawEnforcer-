"""s2_summarise.py -- Test S2: compact tables from the decisive records s2_scan_<part>.jsonl (no new computation).
Usage: python s2_summarise.py > s2_summarise_run1_output.txt   (from working/)
"""
import sys
import json
import pathlib
from collections import defaultdict

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent


def load(part):
    p = HERE / ('s2_scan_%s.jsonl' % part)
    if not p.exists():
        return []
    return [json.loads(l) for l in p.read_text(encoding='utf-8').splitlines() if l.strip()]


def say(*a):
    print(*a, flush=True)


ORDER = ['D5', 'E', 'R1(pi/16)', 'R1(pi/8)', 'R1(3pi/16)', 'CB', 'CB(1/2)', 'T(01)', 'T(23)', 'KB', 'S8', 'LK', 'S6',
         'ED']


def table(rows, key, title):
    say('\n' + title)
    g = defaultdict(list)
    for r in rows:
        g[key(r)].append(r)
    for k in sorted(g, key=lambda k: (ORDER.index(k[0]) if k[0] in ORDER else 99, str(k[1:]))):
        rs = g[k]
        dims = defaultdict(int)
        for r in rs:
            dims[(r.get('dimClp'), r.get('dimCl'))] += 1
        na = sum(r['a'] for r in rs)
        nb = sum(r['b'] for r in rs)
        nbp = sum(r['bp'] for r in rs)
        r1 = [r['r1'] for r in rs]
        r2 = [r['r2'] for r in rs]
        rk = sorted(set(r.get('rank2') for r in rs))
        fb = sum(1 for r in rs if r.get('fallback'))
        so = sum(1 for r in rs if not r.get('struct_ok', True))
        gaps = [r.get('gap') for r in rs if isinstance(r.get('gap'), (int, float))]
        say('  %-28s n %3d | (a) %3d (b) %3d (b\') %3d | (dim Cl\', dim Cl): %s | r1 [%.1e, %.1e] r2 [%.1e, %.1e] '
            'rank2 %s | flags %d fallback %d | min gap %.1e'
            % (' '.join(str(x) for x in k), len(rs), na, nb, nbp, dict(dims), min(r1), max(r1), min(r2), max(r2),
               rk[:6], so, fb, min(gaps) if gaps else float('nan')))


P = load('P')
if P:
    table([r for r in P if r.get('kind') != 'f0'], lambda r: (r['orbit'], r['f']), 'PART P (A_PS, one family), per orbit and f')
    table([r for r in P if r.get('kind') == 'f0'], lambda r: ('f0',), 'PART P f = 0 reference')
Lr = load('L')
if Lr:
    table([r for r in Lr if r['locus'] == 'grid'], lambda r: (r['orbit'],), 'PART L T3A grid on A_PS, f = 0.7')
    table([r for r in Lr if r['locus'] != 'grid'], lambda r: (r['orbit'], r['locus']), 'PART L loci L1-L3 on A_PS')
V = load('V')
if V:
    for rd in ('V-EQ', 'V-EQ-grid', 'V-EQF', 'align', 'C-SM'):
        rows = [r for r in V if r.get('reading') == rd]
        if rd == 'V-EQ':
            table(rows, lambda r: (r['orbit'], r['f']), 'PART V reading %s, per orbit and f (dim A shown in V output)' % rd)
        elif rd == 'align':
            table(rows, lambda r: (r['orbit'], 'rot%d' % r['rot'], 'dimA %d' % r['dimA']), 'PART V alignment')
        else:
            table(rows, lambda r: (r['orbit'],), 'PART V reading %s' % rd)
F = load('F')
if F:
    table(F, lambda r: (r['orbit'], r['reading'], r['pattern']), 'PART F three families (f = 0.7)')
for part in ('RB1', 'RB2', 'RB3', 'RB4', 'RB5'):
    pass
RB = load('RB')
if RB:
    table([r for r in RB if r['part'] == 'RB1'], lambda r: (r['orbit'], r['variant'], r['alg']), 'RB1 (6,1,1) removed / alone')
    table([r for r in RB if r['part'] == 'RB2'], lambda r: (r['orbit'], r['alg']), 'RB2 Krein form D_L')
    table([r for r in RB if r['part'] == 'RB3'], lambda r: (r['orbit'], 'dimR %s' % r.get('dimR'), 'real_a %s' % r.get('real_a')),
          'RB3 real Cl_R (V-EQ)')
    table([r for r in RB if r['part'] == 'RB4'], lambda r: (r['orbit'], r['eps']), 'RB4 the Pi_F carrier')
    table([r for r in RB if r['part'] == 'RB5'], lambda r: (r['orbit'],), 'RB5 colour-breaking Dirac blocks, A_PS')
