"""Referee scratch (recorded Test BAU-S run 1 only): at P_F-accepted points with vt > 0, is the chart ceiling
|vt| <= 5e-10 GeV (Test BAU's VT_HI) binding, and how often does the P_F window reach above it?"""
import json, math, pathlib
SR = pathlib.Path(__file__).resolve().parents[3]
rec = json.loads((SR / 'results' / 'bau_sign_run_run1.json').read_text(encoding='utf-8'))
num = lambda x: float(x) if isinstance(x, str) else x
R_THR = 6.00e-10 / 6.12e-10
VT_HI = 5e-10
def strict(e):
    return bool(e.get('accepted') and num(e['R_lo']) >= R_THR and num(e['R_core_lo']) >= R_THR / 2 and not e['DL2']
                and e.get('hierarchical') and num(e['Delta']) <= 10.0)
n = n_ceiling = n_clip = n_win_above = 0
strict_ceiling = 0
ex = []
for key, job in rec['jobs'].items():
    name, h = key.split('|')
    if name.startswith('V4'):
        continue
    for e in job['exact']:
        pf = e.get('pf') or {}
        if not (e.get('accepted') and pf.get('pf_consistent') and e['sgn'] > 0):
            continue
        n += 1
        avt = num(e['avt'])
        uvt = num(e['u'][5])
        at_clip = uvt >= 1 - 1.1e-12
        n_clip += at_clip
        ceil = abs(avt / VT_HI - 1) < 1e-6
        n_ceiling += ceil
        if ceil and strict(e):
            strict_ceiling += 1
        whi = pf['window_abs_vt'][1] if pf.get('window_abs_vt') else None
        if whi is not None and num(whi) > VT_HI:
            n_win_above += 1
        if ceil and len(ex) < 6:
            ex.append((name, h, round(num(e['ml']) * 1e3, 3), avt, num(whi) if whi else None, round(num(e['R_hi']), 3)))
print('P_F-accepted vt > 0 points (S, S-sign, V3-S, profile):', n)
print('  u_vt on the upper clip:', n_clip)
print('  |vt| at the 5e-10 GeV ceiling (VT_HI binding):', n_ceiling, '; of them strict passes:', strict_ceiling)
print('  P_F window upper edge above 5e-10 GeV:', n_win_above)
for r in ex:
    print('  example at ceiling:', r)

# over all ceiling points: max window upper edge and max R_hi; m_1 range
vals = []
for key, job in rec['jobs'].items():
    name, h = key.split('|')
    if name.startswith('V4'):
        continue
    for e in job['exact']:
        pf = e.get('pf') or {}
        if e.get('accepted') and pf.get('pf_consistent') and e['sgn'] > 0 and abs(num(e['avt']) / VT_HI - 1) < 1e-6:
            vals.append((num(pf['window_abs_vt'][1]), num(e['R_hi']), num(e['ml'])))
print('ceiling points: %d ; window upper edge max %.3e ; R_hi max %.4g ; m_1 range %.3g-%.3g meV'
      % (len(vals), max(v[0] for v in vals), max(v[1] for v in vals), min(v[2] for v in vals) * 1e3,
         max(v[2] for v in vals) * 1e3))
