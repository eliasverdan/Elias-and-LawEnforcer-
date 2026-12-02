"""r2f_pass2_digest.py - digest of analysed_pass2.pkl (and pass 1): notable classes. No expectations (listing only).
Prints: per tier and group counts; the WT candidates (wanted singlet is the PS tie-break winner of the MAC channel)
with fewest fields; the tumbling (T) candidates at AF3/AF1; candidates with LA and their MAC winners;
for WT candidates: class, HCV, IRFP statistics. T is recomputed from the fields as listed (the listed orientation
is the canonical one, which may be the L<->R mirror of the orientation found first; CHOICE recorded in the report)."""
import pickle, sys
from fractions import Fraction as Fr
from cb_lib import *
which = sys.argv[1]
R = pickle.load(open('analysed_pass%s.pkl' % which, 'rb'))
def fname(f):
    (r, Rn), k = f
    return '%s%s;%s)' % ('' if k == 1 else '%d x ' % k, ps_name(r)[:-1], Rn)
def Tof(r):
    G = hc_group(r['group']); reps = HC[r['group']]['reps']
    return tuple(sum(k * ps_T(p)[i] * G.dim(reps[Rn]) for (p, Rn), k in r['fields']) for i in range(3))
def line(r):
    T = Tof(r)
    return '[%s %s] %s | T=(%s,%s,%s) b_HC=%s cls %s HCV %s W %s WM %s WT %s LA %s IRFP %s | winners %s' % (
        r['group'], r['tier'], ' + '.join(fname(f) for f in r['fields']), T[0], T[1], T[2], r['b0'], r['cls'], r['HCV'],
        r['W'], r['WM'], r['WT'], r['LA'], r['IRFP'], ','.join(r['best']))
print('PASS', which, len(R))
for t in ('AF3', 'AF1', 'LP'):
    S = [r for r in R if r['tier'] == t]
    print('tier', t, 'by group:', {g: sum(1 for r in S if r['group'] == g) for g in sorted({r['group'] for r in S})})
WT = [r for r in R if r['WT']]
print('\nWT candidates: %d; classes %s; HCV %d; IRFP %d; LA %d; tiers %s' % (len(WT), {c: sum(1 for r in WT if r['cls'] == c) for c in 'VTM'},
      sum(r['HCV'] for r in WT), sum(bool(r['IRFP']) for r in WT), sum(r['LA'] for r in WT), {t: sum(1 for r in WT if r['tier'] == t) for t in ('AF3','AF1','LP')}))
WT.sort(key=lambda r: (sum(k for _, k in r['fields']), sum(Tof(r))))
for r in WT[:14]:
    print('  ', line(r))
    for l in r['maclines'][:6]:
        print('   ', l.strip())
print('\nWT and not IRFP: %d' % sum(1 for r in WT if not r['IRFP']))
for r in [r for r in WT if not r['IRFP']][:10]:
    print('  ', line(r))
print('\nAll AF3 and AF1 candidates:')
for r in R:
    if r['tier'] in ('AF3', 'AF1'):
        print('  ', line(r))
print('\nLA candidates in LP tier: %d; with W: %d; MAC winners:' % (sum(1 for r in R if r['LA'] and r['tier'] == 'LP'), sum(1 for r in R if r['LA'] and r['W'])))
fr = {}
for r in R:
    if r['LA']:
        for b in r['best']:
            fr[b] = fr.get(b, 0) + 1
print('  ', fr)
print('\nTumbling (T) candidates: %d; with W (wanted in some H_C-singlet bilinear): %d; WM: %d' % (
    sum(r['cls'] == 'T' for r in R), sum(r['cls'] == 'T' and r['W'] for r in R), sum(r['cls'] == 'T' and r['WM'] for r in R)))
for r in [r for r in R if r['cls'] == 'T' and r['WM']][:6]:
    print('  ', line(r))
    for l in r['maclines'][:4]:
        print('   ', l.strip())

# ---- added after run 1 (CHOICE: global tie-break WTG, class M statistics, wanted-score statistics)
print('\nGLOBAL TIE-BREAK (all MAC channels compared by PS score, equal couplings):')
for t in ('AF3', 'AF1', 'LP'):
    S = [r for r in R if r['tier'] == t]
    ws = [r['wscore'] for r in S if r['wscore'] is not None]
    print('  tier %-3s: %5d candidates; wanted irreducible in a MAC channel: %4d; it attains the global best PS score (WTG): %d;'
          ' its best score ranges %s .. %s; gap to the global best ranges %s .. %s' % (
              t, len(S), len(ws), sum(r['WTG'] for r in S), min(ws) if ws else '-', max(ws) if ws else '-',
              min(r['gscore'] - r['wscore'] for r in S if r['wscore'] is not None) if ws else '-',
              max(r['gscore'] - r['wscore'] for r in S if r['wscore'] is not None) if ws else '-'))
fr = {}
for r in R:
    for b in r['gbest']:
        fr[b] = fr.get(b, 0) + 1
print('  global winners by frequency:', sorted(fr.items(), key=lambda kv: -kv[1])[:12])
WG = [r for r in R if r['WTG']]
print('  WTG candidates: %d' % len(WG), {c: sum(1 for r in WG if r['cls'] == c) for c in 'VTM'}, 'IRFP', sum(bool(r['IRFP']) for r in WG), 'LA', sum(r['LA'] for r in WG))
for r in sorted(WG, key=lambda r: sum(Tof(r)))[:8]:
    print('   ', line(r), '| gbest', r['gbest'], 'gscore', r['gscore'])
print('\nCLASSES: ', {c: sum(1 for r in R if r['cls'] == c) for c in 'VTM'})
for c in 'TM':
    S = [r for r in R if r['cls'] == c]
    print('  class %s: %d; W %d; WM %d; LA %d; W and LA %d; by tier %s' % (c, len(S), sum(r['W'] for r in S), sum(r['WM'] for r in S), sum(r['LA'] for r in S),
          sum(r['W'] and r['LA'] for r in S), {t: sum(1 for r in S if r['tier'] == t) for t in ('AF3', 'AF1', 'LP')}))
SV = [r for r in R if r['cls'] == 'V']
print('  class V: %d; W %d; LA %d; W and LA %d; IRFP %d' % (len(SV), sum(r['W'] for r in SV), sum(r['LA'] for r in SV), sum(r['W'] and r['LA'] for r in SV), sum(bool(r['IRFP']) for r in SV)))
print('  class M with W (first 8 by size):')
for r in sorted([r for r in R if r['cls'] == 'M' and r['W']], key=lambda r: sum(Tof(r)))[:8]:
    print('   ', line(r), '| gbest', r['gbest'])
    for l in r['maclines'][:4]:
        print('      ', l.strip()[:260])
print('  class T at AF3/AF1 (first 12):')
for r in [r for r in R if r['cls'] == 'T' and r['tier'] != 'LP'][:12]:
    print('   ', line(r))
    for l in r['maclines'][:2]:
        print('      ', l.strip()[:260])
