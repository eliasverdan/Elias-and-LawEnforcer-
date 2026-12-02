"""Referee GL-N: why the superset read-out's lower edges are not strict passes (which predicate term fails). Read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, pathlib, sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def num(v):
    return float(v) if isinstance(v, str) and v in ('inf', '-inf', 'nan') else v
def sup(e):
    return num(e['R_lo']) >= 0.980392 and e.get('hierarchical') and num(e.get('Delta', 99)) < 10
def why(e):
    r = []
    if not e.get('accepted'): r.append('not accepted')
    if not num(e['R_core_lo']) >= R_THR / 2: r.append('R_core_lo %.3g < R_thr/2' % num(e['R_core_lo']))
    if e['DL2']: r.append('DL2')
    return ', '.join(r) or 'STRICT'
def show(label, ex, below):
    s = sorted([e for e in ex if sup(e) and max(e['M']) < below], key=lambda e: max(e['M']))
    say('%s: %d superset entries below %.3g GeV' % (label, len(s), below))
    for e in s[:12]:
        say('   M_3 %.4g  vt %+.3g  R_lo %.3g  R_core_lo %.3g  accepted %s  DL2 %s -> %s' % (
            max(e['M']), e['sgn'] * num(e['avt']), num(e['R_lo']), num(e['R_core_lo']), e.get('accepted'), e['DL2'], why(e)))
d = json.loads((RES / 'bau_run_run1.json').read_text(encoding='utf-8'))
show('Test BAU run 1 H1', d['cards']['T0-P(real)|H1']['exact'], 1.512e14)
show('Test BAU run 1 H2 (vt>0 strict edge 1.322e14)', [e for e in d['cards']['T0-P(real)|H2']['exact'] if e['sgn'] > 0], 1.322e14)
d2 = json.loads((RES / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
ex = []
for k, j in d2['jobs'].items():
    if k.startswith('S|') or k.startswith('S-profile'):
        ex += j.get('exact', [])
show('Test BAU-S S+profile', ex, 8.961e13)
(pathlib.Path(__file__).with_name('r3_superset_vs_strict_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
