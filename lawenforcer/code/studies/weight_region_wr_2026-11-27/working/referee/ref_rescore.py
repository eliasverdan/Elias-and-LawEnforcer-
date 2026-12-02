"""Referee: independent re-score of every WR_*.json from its stored rows (not from its stored flags where avoidable).
Writes ref_rescore.txt next to this script. Read-only on out/."""
import json, pathlib, math
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / 'out'
W = (122.2, 128.2); ROOM = (123.2, 127.2)
inw = lambda x, w: x is not None and w[0] <= x <= w[1]
lines = []; mism = []; notes = []
E_T = None
rows_out = []
for f in sorted(OUT.glob('WR_*.json')):
    d = json.loads(f.read_text(encoding='utf-8'))
    E_T = d.get('E_target', E_T)
    nm = d['name']; lab = d.get('label')
    if lab in ('NO-FIT', 'ERROR', 'NOT-RUN', None):
        mism.append(f'{nm}: label {lab}'); continue
    st = d['flags']
    # flags recomputed from stored quantities
    m = d.get('margin') or {}
    S3 = m.get('S3', st['F'])  # S3 is stored inside margin only when margin ran
    N3 = bool(S3 and inw(d['Mh_dK1'], W) and d.get('long_lived'))
    N1 = bool(d.get('k') is not None and 0.6 <= d['k'] <= 1.7)
    N4 = bool(d.get('iv') is not None and d['iv'] > 0)
    h = d.get('hess') or {}
    N2 = bool(h.get('ok') and h.get('n_neg', 1) == 0 and (d.get('Lh_min') or -1) > 0)
    Eh = bool(d.get('E_ud') is not None and abs(d['E_ud'] - d['E_target']) <= 1e-9)
    mine = dict(F=bool(S3), N1=N1, N2_hess=N2, N3=N3, N4=N4, parity_ok=st['parity_ok'], E_held=Eh)
    for k, v in mine.items():
        if v != st[k]:
            mism.append(f'{nm}: flag {k} mine {v} stored {st[k]}')
    bad = [k for k in ('F', 'N1', 'N2_hess', 'N3', 'N4', 'parity_ok', 'E_held') if not mine[k]]
    if bad:
        my = 'FAILS-' + '+'.join(bad)
        stand = None; OR = None; gap = None; marg = None
    else:
        V = m['V']
        n04 = ('V0', 'V1', 'V2', 'V3'); n47 = ('V4', 'V5', 'V6', 'V7')
        have = all(V.get(k, {}).get('Mh') is not None and V[k].get('usable') for k in n04 + n47)
        inner = all(V[k].get('usable') and inw(V[k].get('Mh'), ROOM) and V[k].get('long_lived') for k in n04)
        outer = all(inw(V[k].get('Mh'), W) and V[k].get('long_lived') for k in n47)
        N3R = bool(have and inner and outer)
        row = [q['Mh_B_mu'] for q in m['scale']]
        rowin = all(inw(x, W) for x in row)
        stand = bool(N3R and rowin)
        if N3R != bool(m.get('N3R')):
            mism.append(f'{nm}: N3R mine {N3R} stored {m.get("N3R")}')
        # my own signed margin, only over usable entries
        mg = []
        for k in n04:
            x = V[k].get('Mh')
            if x is not None and V[k].get('usable'):
                mg.append((min(x - ROOM[0], ROOM[1] - x), k))
        for k in n47:
            x = V[k].get('Mh')
            if x is not None:
                mg.append((min(x - W[0], W[1] - x), k))
        for q in m['scale']:
            mg.append((min(q['Mh_B_mu'] - W[0], W[1] - q['Mh_B_mu']), 'x%.2f' % q['x']))
        marg = min(mg)
        ll_all = all(V[k].get('long_lived') for k in n04 + n47 if k in V)
        if (marg[0] > 0) != stand:
            notes.append(f'{nm}: my margin {marg[0]:+.4f} ({marg[1]}) but standing {stand} (have {have}, '
                         f'long-lived all {ll_all}, unusable {[k for k in n04 if not V[k].get("usable")]})')
        o = d['order']; rws = o['rows']; vD5 = o['V_D5']
        low = min(rws, key=lambda z: z['value'])
        nd = [z for z in rws if not z['isD5']]
        OR = bool(low['isD5'] and all(z['value'] >= vD5 - 1e-9 for z in nd))
        gap = (min(z['value'] for z in nd) - vD5) if nd else None
        # D5 classification sanity: isD5 rows must sit at V(D5); non-D5 rows within 1e-9 flagged
        for z in rws:
            if z['isD5'] and abs(z['value'] - vD5) > 1e-8:
                notes.append(f'{nm}: row {z["i"]} isD5 but V-V(D5) {z["value"] - vD5:+.2e}')
            if (not z['isD5']) and abs(z['value'] - vD5) < 1e-7:
                notes.append(f'{nm}: row {z["i"]} non-D5 within {z["value"] - vD5:+.2e} of V(D5) |P| {z["normP"]:.3g} |S| {z["normS"]:.3g} |X| {z["normX"]:.3g}')
        n_exp = len([i for i in range(o['n_starts']) if i < 20 or i % 4 == 0])
        if o['n_run'] != n_exp or o['n_starts'] != 127:
            mism.append(f'{nm}: ORDER n_run {o["n_run"]} n_starts {o["n_starts"]} expected {n_exp}/127')
        if not OR:
            my = 'FAILS-OR'
        else:
            my = 'WORKS-STANDING' if stand else 'WORKS-FLAGS'
    if my != lab:
        mism.append(f'{nm}: label mine {my} stored {lab}')
    rows_out.append((d['pF'], d['pS'], my, d['Mh_dK1'], d.get('k'), None if marg is None else marg[0],
                     None if marg is None else marg[1], gap))
lines.append(f'points re-scored: {len(rows_out)}')
lines.append('MISMATCHES (label / flag / N3R / ORDER depth):')
lines += ['  ' + x for x in mism] or ['  none']
lines.append('NOTES (margin sign vs standing; D5 classification):')
lines += ['  ' + x for x in notes] or ['  none']
from collections import Counter
lines.append('label counts: ' + str(Counter(r[2] for r in rows_out)))
lines.append('table: pF pS label Mh_dK1 k margin(at) gap')
for r in sorted(rows_out, key=lambda r: (r[1], r[0])):
    lines.append('  %.3f %.3f %-22s %.4f %.4f %s %s %s' % (r[0], r[1], r[2], r[3], r[4] or float('nan'),
                 '' if r[5] is None else '%+.4f' % r[5], r[6] or '', '' if r[7] is None else '%+.3e' % r[7]))
txt = '\n'.join(lines)
(HERE / 'ref_rescore.txt').write_text(txt + '\n', encoding='utf-8', newline='\n')
print('\n'.join(lines[:60]))
