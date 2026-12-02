"""Referee GL-N: the admitted (vt > 0, triplet content) strict passes with M_3 below 8.1e13 GeV (the in-band maximum),
with their angles and spectra. Read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, math, pathlib, sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def num(v):
    return float(v) if isinstance(v, str) and v in ('inf', '-inf', 'nan') else v
def strict(e):
    if not e.get('accepted'): return False
    p = num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
    return bool(p and e.get('hierarchical') and num(e['Delta']) <= 10.0)
def deg(x):
    return x * 180 / math.pi if abs(x) < 7 else x
CUT = 8.1e13
def show(label, items):
    sel = sorted([(k, e) for k, e in items if strict(e) and e['sgn'] > 0 and max(e['M']) < CUT], key=lambda z: max(z[1]['M']))
    say('%s: %d admitted strict passes with M_3 < %.2g GeV' % (label, len(sel), CUT))
    for k, e in sel:
        M = sorted(e['M'])
        say('   %-22s M = (%.3g, %.3g, %.4g)  vt %.3g  delta %.1f  s23 %.3f  m_1 %.3g meV  R_lo %.3g  dominant %.3g  z?' % (
            k, M[0], M[1], M[2], e['sgn'] * num(e['avt']), deg(e['delta']), e['s23'], e['ml'] * 1e3, num(e['R_lo']),
            e['M'][e['dominant']] if e.get('dominant') is not None else float('nan')))
d2 = json.loads((RES / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
items = [(k, e) for k, j in d2['jobs'].items() for e in j.get('exact', [])]
show('Test BAU-S (all jobs)', items)
dd = json.loads((RES / 'bau_delta_run_run1.json').read_text(encoding='utf-8'))
items = [(k, e) for k, j in dd['jobs'].items() for e in j.get('exact', [])]
show('Test BAU-D (all jobs)', items)
de = json.loads((RES / 'bau_edge_run_run1.json').read_text(encoding='utf-8'))
items = [(k, e) for k, j in de['e1'].items() for e in j['exact']]
show('Test BAU-E e1', items)
d = json.loads((RES / 'bau_run_run1.json').read_text(encoding='utf-8'))
items = [(k, e) for k in ('T0-P(real)|H1', 'T0-P(real)|H2', 'V3 delta,s23 free T0-P|H1', 'V3 delta,s23 free T0-P|H2')
         for e in d['cards'][k]['exact']]
show('Test BAU run 1 T0-P(real) and V3', items)
# the vt<0 class-2 strict passes of run 1 (excluded by P_F): their M_3
neg = sorted(max(e['M']) for e in d['cards']['T0-P(real)|H2']['exact'] if strict(e) and e['sgn'] < 0)
say('Test BAU run 1 H2 vt<0 strict M_3: %s' % ', '.join('%.4g' % m for m in neg))
(pathlib.Path(__file__).with_name('r4_light_admitted_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
