"""Referee: compare REF_<name>.json (re-run from scratch) with out/WR_<name>.json field by field."""
import json, pathlib, sys
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / 'out'
L = []
for f in sorted(HERE.glob('REF_*.json')):
    r = json.loads(f.read_text(encoding='utf-8'))
    nm = r['name']; w = OUT / f'WR_{nm}.json'
    L.append(f'== {nm}: label {r.get("label")}  M_h(dK1) {r.get("Mh_dK1")}  k {r.get("k")}')
    ds = r.get('ref_direct_solve') or {}
    L.append(f'   direct solve from H_b (no continuation): ok {ds.get("ok")} a {ds.get("a")} y {ds.get("y")} s {ds.get("s")} '
             f't84 {ds.get("t84")} nfev {ds.get("nfev")}; continuation a {r["solve"]["a"]} t84 {r["solve"]["t84"]}')
    if ds.get('ok'):
        L.append('   |direct - continuation| max %.2e' % max(abs(ds[k] - r['solve'][k]) for k in ('a', 'y', 's', 't84')))
    if r.get('order'):
        o = r['order']; L.append(f'   OR {o["OR"]} lowest non-D5 {o["lowest_nonD5"]}')
    if r.get('standing'):
        s = r['standing']; L.append(f'   standing {s["STANDING"]} margin {s["margin"]:+.6f} at {s["margin_at"]} row {[round(x, 4) for x in s["row"]]}')
    if not w.exists():
        L.append('   (no stored WR point: new point)'); continue
    d = json.loads(w.read_text(encoding='utf-8'))
    L.append(f'   stored label {d["label"]}; same: {d["label"] == r["label"]}')
    for k in ('Mh_dK1', 'Mh', 'k', 'iv', 'E_ud', 'tb'):
        L.append(f'   {k}: |d| {abs(d[k] - r[k]):.3e}')
    L.append('   solve |d| max %.3e' % max(abs(d['solve'][k] - r['solve'][k]) for k in ('a', 'y', 's', 't84')))
    if d.get('margin'):
        dv = max(abs(d['margin']['V'][k]['Mh'] - r['margin']['V'][k]['Mh']) for k in d['margin']['V'] if isinstance(d['margin']['V'][k], dict) and d['margin']['V'][k].get('Mh') is not None)
        dsr = max(abs(a['Mh_B_mu'] - b['Mh_B_mu']) for a, b in zip(d['margin']['scale'], r['margin']['scale']))
        L.append(f'   V0-V7 |d| max {dv:.3e}; scale row |d| max {dsr:.3e}; margin |d| {abs(d["standing"]["margin"] - r["standing"]["margin"]):.3e}')
    if d.get('order'):
        a = {z['i']: z for z in d['order']['rows']}; b = {z['i']: z for z in r['order']['rows']}
        L.append(f'   ORDER rows: same set {set(a) == set(b)}; max |dV| {max(abs(a[i]["value"] - b[i]["value"]) for i in a):.3e}; '
                 f'same D5 class {all(a[i]["isD5"] == b[i]["isD5"] for i in a)}; OR {d["order"]["OR"]} vs {r["order"]["OR"]}')
txt = '\n'.join(L)
(HERE / 'ref_compare.txt').write_text(txt + '\n', encoding='utf-8', newline='\n')
print(txt)
