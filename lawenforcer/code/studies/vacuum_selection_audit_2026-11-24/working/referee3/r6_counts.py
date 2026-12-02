"""Referee 3: count the statuses of the complex-field table of census_report.txt and of census/cen_table.txt."""
import re, sys, os, collections
here = os.path.dirname(os.path.abspath(__file__))
work = os.path.dirname(here)

def parse(path):
    rows = []
    mode = None
    for line in open(path, encoding='utf-8', errors='replace'):
        if line.startswith('COMPLEX FIELD'):
            mode = 'c'; continue
        if line.startswith('REAL FIELD'):
            mode = 'r'; continue
        if mode is None or line.startswith('case') or line.startswith('---') or not line.strip():
            continue
        if line.startswith('====') or re.match(r'^\d+\. ', line):
            mode = None; continue
        m = re.match(r'^(\S+ \S+)\s+(\S+)\s+(\([0-9,]+\))\s+(\d+)\s+(\w+)\s+(.*)$', line)
        if not m:
            continue
        rows.append((mode, m.group(1), m.group(2), m.group(3), int(m.group(4)), m.group(5), m.group(6)))
    return rows

for fn in ('census_report.txt', os.path.join('census', 'cen_table.txt')):
    rows = parse(os.path.join(work, fn))
    c = [r for r in rows if r[0] == 'c']
    rr = [r for r in rows if r[0] == 'r']
    print('==', fn, ': complex rows', len(c), ' real rows', len(rr))
    cnt = collections.Counter()
    for r in c:
        rest = r[6]
        if 'PROVED-CASIMIR' in rest: st = 'PROVED-CASIMIR'
        elif 'PROVED-LP' in rest: st = 'PROVED-LP'
        elif 'REFUTED' in rest: st = 'REFUTED'
        elif 'NUMERICAL' in rest: st = 'NUMERICAL'
        else: st = '??'
        typ = 'complex' if r[5].startswith('compl') else 'selfconj'
        cnt[(st, typ)] += 1
        cnt[(st, 'all')] += 1
    for k in sorted(cnt): print('   ', k, cnt[k])
    # refuted with max proved by LP
    print('    REFUTED (max proved by LP):', sum(1 for r in c if 'max proved by LP' in r[6]))
    # groups
    print('    groups:', len(set(r[2] for r in c)), sorted(set(r[2] for r in c)))
    # trivial self-conjugate proved
    for r in c:
        if 'PROVED-CASIMIR' in r[6] and not r[5].startswith('compl'):
            print('      selfconj proved:', r[1], r[3], r[6][-60:].strip())
    # Hessian columns for NUMERICAL complex-type and REFUTED complex-type
    for r in c:
        if r[5].startswith('compl') and ('NUMERICAL' in r[6] or 'REFUTED' in r[6]):
            m = re.search(r'\s(\d+,\d+|-)\s+(NUMERICAL|REFUTED)', r[6])
            print('      complex-type', r[1], r[3], 'dim', r[4], 'Hess', m.group(1) if m else '?', m.group(2) if m else '?')
    # self-conjugate REFUTED with Hess (0,*)  (Q <= 0 and still loses)
    l = [r[1] + r[3] for r in c if not r[5].startswith('compl') and 'REFUTED' in r[6] and re.search(r'\s0,\d+\s+REFUTED', r[6])]
    print('    self-conjugate REFUTED with Q <= 0:', len(l), l)
    l = [r[1] + r[3] for r in c if not r[5].startswith('compl') and 'NUMERICAL' in r[6]]
    print('    self-conjugate NUMERICAL:', len(l))
    print('    real-field rows with LP/max 1.0000 (to be read by eye):', len(rr))
