"""Referee GL-N, item 2c (continued): strict M_3 ranges of Test BAU-D (P_F, (delta, m_1) grid) and Test BAU-L (doublet
content), with Test BAU's strict predicate, checked against each job's own recorded strict count. Read-only.
"""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json
import pathlib
import sys

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
OUT = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    OUT.append(s)


def num(v):
    if isinstance(v, str) and v in ('inf', '-inf', 'nan'):
        return float(v)
    return v


def is_strict(e):
    if not e.get('accepted'):
        return False
    p = (num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2'])
    return bool(p and e.get('hierarchical') and num(e['Delta']) <= 10.0)


def vt_of(e):
    return e['sgn'] * num(e['avt'])


def m3rng(lst):
    if not lst:
        return '-'
    m3 = sorted(max(e['M']) for e in lst)
    return '[%.4g, %.4g] (n=%d)' % (m3[0], m3[-1], len(lst))


# ---------------- Test BAU-D ----------------
d = json.loads((RES / 'bau_delta_run_run1.json').read_text(encoding='utf-8'))
say('Test BAU-D run 1 (record of 8 Oct 2026)')
allst = {'H1': [], 'H2': []}
mismatch = 0
for k, j in d['jobs'].items():
    ex = j.get('exact', [])
    st = [e for e in ex if is_strict(e)]
    nfro = j['summary'].get('n_passing_strict')
    if nfro is not None and nfro != len(st):
        mismatch += 1
    h = k.split('|')[-1]
    allst[h].extend(st)
say('  jobs %d, strict-count mismatches against summary.n_passing_strict: %d' % (len(d['jobs']), mismatch))
for h in ('H1', 'H2'):
    st = allst[h]
    pos = [e for e in st if vt_of(e) > 0]
    say('  %s jobs: strict M_3 %s ; vt>0 %s ; vt<0 %s' % (h, m3rng(st), m3rng(pos), m3rng([e for e in st if vt_of(e) < 0])))
    if st:
        lo = min(st, key=lambda e: max(e['M']))
        say('     lightest: M = (%s), vt %.3g, delta %.1f deg, s23 %.3f, m_1 %.3g meV, R_lo %.3g' % (
            ', '.join('%.3g' % m for m in lo['M']), vt_of(lo), lo['delta'] * 180 / 3.141592653589793 if lo['delta'] < 7 else lo['delta'],
            lo['s23'], lo['ml'] * 1e3, num(lo['R_lo'])))
# the points list (seeds and known points evaluated in the run)
pts = [p['rec'] for p in d['points'] if isinstance(p.get('rec'), dict) and 'M' in p['rec']]
pst = [e for e in pts if is_strict(e)]
say('  points list: %d records, %d strict by the predicate, M_3 %s' % (len(pts), len(pst), m3rng(pst)))
say('  record labels: %s' % json.dumps(d['labels'])[:400])

# ---------------- Test BAU-L ----------------
dl = json.loads((RES / 'baul_run_run1.json').read_text(encoding='utf-8'))
say('Test BAU-L run 1 (doublet content; not W1\'s decuplet carrier)')
for k, j in dl['jobs'].items():
    ex = j.get('exact', [])
    st = [e for e in ex if is_strict(e)]
    nfro = (j.get('summary') or {}).get('n_passing_strict')
    say('  %-12s strict %2d (summary %s): M_3 %s ; vt>0 %s' % (k, len(st), nfro, m3rng(st), m3rng([e for e in st if vt_of(e) > 0])))
cst = dl.get('constants', {})
say('  constants: w_d = %s, cap = %s, vt_EW = %s' % (cst.get('w_d'), cst.get('cap'), cst.get('vt_EW')))

(pathlib.Path(__file__).with_name('r2_record_m3_bau_d_l_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
