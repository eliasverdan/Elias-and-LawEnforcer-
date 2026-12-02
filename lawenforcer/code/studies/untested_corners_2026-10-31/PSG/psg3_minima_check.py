"""psg3_minima_check.py -- Test PSG: compare the PSG-3 global minima with V(sextet Pf!=0) and V(S8) (31 Oct 2026).
Reads psg3_summary.json only (no new computation).  Writes psg3_minima_check.txt."""
import json, os, io
base = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(base, 'psg3_summary.json')))
buf = io.StringIO()
def say(s=''):
    print(s); buf.write(s + '\n')
say("PSG-3 minima check (read from psg3_summary.json): for each block and w, the global min against V(sextet Pf!=0) and V(S8)")
worst_sext = 0.0; worst_pur = 0.0; lowerS8 = []
for k, r in d['runs'].items():
    A, B = r['refs']['sextet Pf!=0']; AS, BS = r['refs']['S8']
    for w, m in r['multistart'].items():
        wv = float(w); vs = A + wv * B; v8 = AS + wv * BS
        c = m['cls']
        if wv < 0:
            worst_sext = max(worst_sext, abs(m['best'] - vs) / max(1e-300, abs(vs)))
            worst_pur = max(worst_pur, abs(c['q'] - 0.125), abs(c['pA'] - 0.25), abs(c['pB'] - 0.5), abs(c['s'] - 1))
        else:
            lowerS8.append((k, w, m['best'] - v8, c['s'], round(c['q'], 4)))
say(f"w < 0: max relative |min - V(sextet Pf!=0)| = {worst_sext:.1e}; max deviation of (q,pA,pB,s) from (1/8,1/4,1/2,1) = {worst_pur:.1e}")
say("w > 0: min - V(S8) per run (<= 0 means at or below S8), sextet fraction, q:")
for t in lowerS8:
    say(f"   {t[0]:14s} w={t[1]:>5s}  min - V(S8) = {t[2]:+.3e}  s = {t[3]:.1e}  q = {t[4]}")
open(os.path.join(base, 'psg3_minima_check.txt'), 'w').write(buf.getvalue())
