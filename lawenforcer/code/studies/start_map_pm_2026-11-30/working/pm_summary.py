"""Test PM: table of the finished points by scan (descriptive; the readings are PROTOCOL_PM s.5).
Usage: py -3.11 pm_summary.py > pm_table.txt"""
import sys, json, pathlib
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
grid = json.loads((HERE / 'grid_pm.json').read_text(encoding='utf-8'))
rows = {}
for nm, spec, tags in grid:
    f = HERE / 'out' / f'PM_{nm}.json'
    rows[nm] = (spec, tags, json.loads(f.read_text(encoding='utf-8')) if f.exists() else None)
order = ['control', 'A', 'B', 'C', 'D', 'E', 'F']
done = sum(1 for v in rows.values() if v[2] is not None)
print(f'Test PM: {done} of {len(grid)} points finished')
for key in order:
    sel = [(s, t, d) for s, t, d in rows.values() if t[0].startswith(key)]
    if not sel:
        continue
    print(f'\n== {sel[0][1][0]} ==')
    print('  lam_N    pF     pS    sAF   sAS   sFS  | label                      M_h(dK1)   dM_h   M_WR/m_R  margin   ORDER gap   t84    sec')
    var = 0 if key in ('A', 'B') else {'C': 3, 'D': 4, 'E': 5, 'F': 3}.get(key, 0)
    for s, t, d in sorted(sel, key=lambda q: q[0][var]):
        base = '  %5.2f  %5.3f  %5.3f  %4.2f  %4.2f  %4.2f  | ' % tuple(s)
        if d is None:
            print(base + 'NOT-RUN'); continue
        st = d.get('standing') or {}; o = d.get('order') or {}
        gap = (o.get('lowest_nonD5') or {}).get('gap')
        f = lambda x, w, p: (('%' + f'{w}.{p}f') % x) if isinstance(x, (int, float)) else ' ' * (w - 1) + '-'
        print(base + '%-26s %s %s %s %s  %s %s %s' % (
            d.get('label'), f(d.get('Mh_dK1'), 9, 3), f(d.get('dMh_vs_Hb'), 7, 2), f(d.get('k'), 8, 3),
            f(st.get('margin'), 7, 2), ('%+.2e' % gap) if gap is not None else '        -',
            f((d.get('boundary') or {}).get('t84'), 6, 3), f(d.get('sec'), 6, 0)))
        if d.get('label') in ('NO-FIT', 'ERROR'):
            print('      ' + str(d.get('reason') or d.get('error'))[:150])
ref = HERE.parents[1] / 'weight_region_wr_2026-11-27' / 'working' / 'out' / 'WR_f0300_s1000.json'
c = [d for s, t, d in rows.values() if t[0].startswith('control')][0]
if c is not None and ref.exists():
    w = json.loads(ref.read_text(encoding='utf-8'))
    print(f"\ncontrol against Test WR's stored tie: label {c.get('label')} / {w.get('label')}; M_h(dK1) difference "
          f"{abs(c['Mh_dK1'] - w['Mh_dK1']):.2e} GeV; M_WR/m_R difference {abs(c['k'] - w['k']):.2e}; standing margin "
          f"difference {abs(c['standing']['margin'] - w['standing']['margin']):.2e}")
