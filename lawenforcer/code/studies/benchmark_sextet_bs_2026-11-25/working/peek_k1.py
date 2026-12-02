"""Read-only peek at the K1 records (no computation)."""
_REPO = __import__("pathlib").Path(__file__).resolve().parents[4]  # public repository root
import json, pathlib, sys
N = pathlib.Path(str(_REPO / "code/studies"))
OUT = N / 'gl_joint_nt4_2026-11-11' / 'gljn4' / 'out'
d = json.loads((OUT / 'S2_c1_it1.json').read_text(encoding='utf-8'))
print('keys', list(d.keys()))
fb = d['final_boundary']; print('final_boundary', json.dumps(fb)[:1500])
print('f_in', d.get('f_in'))
fin = d['final']
print('final keys', list(fin.keys()))
b = fin['base']; print('base keys', list(b.keys()))
print('GW', b['GW'])
print('MWR/mR', fin.get('MWR_over_mR'), 'conv', fin.get('conv'))
print('yuk', fin.get('yuk'))
print('iv_full', fin.get('iv_full'))
print('second_doublet', fin.get('second_doublet'))
print('lowE', {k: v for k, v in (fin.get('lowE') or {}).items() if k in ('tb', 'gap', 'lam_h', 'Enorm', 'E', 'RG')})
print('hess', fin.get('hess'))
print('hess_mirror', fin.get('hess_mirror'))
print('Mh', fin.get('Mh'), fin.get('Mh_dK1'))
print('L_levels', fin.get('L_levels'))
print('majorana', fin.get('majorana'))
for f in sorted(OUT.glob('O_c1_it1*.json')):
    o = json.loads(f.read_text(encoding='utf-8'))
    rows = o.get('rows', [])
    nd = sorted([r['value'] for r in rows if not r['isD5']])
    print(f.name, 'n', len(rows), 'V_D5', o.get('V_D5'), 'lowest', min(r['value'] for r in rows) if rows else None,
          'nonD5 lowest', nd[:3])
m = json.loads((OUT / 'M_c1_it1.json').read_text(encoding='utf-8'))
print('M keys', list(m.keys())[:30])
