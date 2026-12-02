"""Referee GL-N, item 4 (reading): for the admitted (vt > 0, P_F) strict passes light enough to meet an in-band M_3
(M_3 < 8.1e13 GeV), the M_WR' = k m_R they would need on W1's grid (f <= 0.5681, band k <= 1.7), and whether k^2 |vt|
stays inside each point's own P_F size window (the window in |vt| scales as 1/k and the needed |vt| as k; ARGUED from the
record's equations, protocol BAU-S sec. 1.4). Read-only."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[5]  # public repository root
import json, math, pathlib, sys
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
RES = pathlib.Path(str(_REPO / "code/results"))
R_THR = 6.00 / 6.12
MR, GR = 4.518e13, 0.540755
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
first = True
def show(label, items):
    global first
    sel = sorted([(k, e) for k, e in items if strict(e) and e['sgn'] > 0 and max(e['M']) < 8.1e13], key=lambda z: max(z[1]['M']))
    say('%s: %d light admitted strict passes' % (label, len(sel)))
    for k, e in sel:
        pf = e.get('pf') or {}
        if first:
            say('   pf keys: %s' % sorted(pf.keys())); first = False
        M3 = max(e['M']); vt = num(e['avt'])
        kmin = GR * M3 / (0.5681 * MR)          # f = 0.5681 at the grid cap
        kmax = min(1.7, GR * M3 / (0.4 * MR))   # f = 0.4 (lowest in-band f on W1's natural grid), capped by the band
        win = pf.get('window_abs_vt')
        hi = win[1] if isinstance(win, (list, tuple)) and len(win) == 2 else float('nan')
        kcap = math.sqrt(hi / vt) if hi == hi else float('nan')   # largest k with k^2 |vt| <= window_hi
        ok = 'inside up to k = %.3f' % kcap
        verdict = ('window OK on all of [kmin, kmax]' if kcap >= kmax else
                   ('window OK only for k <= %.3f' % kcap if kcap >= kmin else 'OUTSIDE the window for every k needed'))
        say('   %-16s M_3 %.4g  vt %.3g  delta %.0f  R_lo %.3g  c(m_R) %.3g  c_band %s  window |vt| [%.3g, %.3g]  k needed [%.3f, %.3f] -> %s'
            % (k, M3, vt, deg(e['delta']), num(e['R_lo']), pf.get('c_at_mR'),
               ['%.3g' % x for x in (pf.get('c_band') or [])], win[0] if win else float('nan'), hi, kmin, kmax, verdict))
d2 = json.loads((RES / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
show('Test BAU-S', [(k, e) for k, j in d2['jobs'].items() for e in j.get('exact', [])])
dd = json.loads((RES / 'bau_delta_run_run1.json').read_text(encoding='utf-8'))
show('Test BAU-D', [(k, e) for k, j in dd['jobs'].items() for e in j.get('exact', [])])
(pathlib.Path(__file__).with_name('r5_light_pf_window_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')

# addendum: the record's own P_F verdict at these light passes (pf_consistent, verdict)
for lab, dd_ in (('BAU-S', d2), ('BAU-D', dd)):
    rows = [e for k, j in dd_['jobs'].items() for e in j.get('exact', []) if strict(e) and e['sgn'] > 0 and max(e['M']) < 8.1e13]
    say('%s light admitted: pf_consistent %s ; verdicts %s' % (lab, sorted({bool((e.get('pf') or {}).get('pf_consistent')) for e in rows}),
        sorted({(e.get('pf') or {}).get('verdict') for e in rows})))
(pathlib.Path(__file__).with_name('r5_light_pf_window_output.txt')).write_text('\n'.join(OUT) + '\n', encoding='utf-8')
