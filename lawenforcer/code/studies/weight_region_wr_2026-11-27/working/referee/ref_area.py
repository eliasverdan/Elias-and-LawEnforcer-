"""Referee: region edges and areas by linear interpolation of the deciding quantity between neighbours (instead of
phase-1 lattice cells). Per pS row: R-FLAGS lower pF edge from M_h = 128.2 (N3) or ORDER gap = 0 (OR); upper edge
from M_h = 122.2; R-STANDING edges from the signed standing margin = 0. Top edge in pS from M_WR/m_R = 1.7; bottom
of R-STANDING from margin = 0 between pS 0.85 and 0.9; bottom of R-FLAGS between pS 0.5 and 0.6 [E, stated].
Trapezoid in pS. Writes ref_area.txt."""
import json, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / 'out'
P = {}
for f in OUT.glob('WR_*.json'):
    d = json.loads(f.read_text(encoding='utf-8'))
    P[(round(d['pF'], 3), round(d['pS'], 3))] = d
c1 = json.loads((OUT / 'CTRL_C1.json').read_text(encoding='utf-8'))
L = []


def mh(k): return P[k]['Mh_dK1']
def mg(k): return P[k]['standing']['margin']
def gap(k): return P[k]['order']['lowest_nonD5']['gap']


def cross(x0, y0, x1, y1, t=0.0):
    return x0 + (t - y0) * (x1 - x0) / (y1 - y0)


def row_edges(pS):
    ks = sorted(k for k in P if k[1] == pS)
    lab = {k: P[k]['label'] for k in ks}
    flags = lambda k: lab[k] in ('WORKS-FLAGS', 'WORKS-STANDING')
    stand = lambda k: lab[k] == 'WORKS-STANDING' or (k == (0.3, 0.9))
    res = {}
    # R-FLAGS
    pas = [k for k in ks if flags(k)]
    if pas:
        a, b = pas[0], pas[-1]
        i = ks.index(a); j = ks.index(b)
        lo = hi = None
        if i > 0:
            f = ks[i - 1]
            if lab[f] == 'FAILS-OR':
                lo = cross(f[0], gap(f), a[0], gap(a))
            elif 'N3' in lab[f] and mh(f) > 128.2:
                lo = cross(f[0], mh(f), a[0], mh(a), 128.2)
        if j < len(ks) - 1:
            f = ks[j + 1]
            if 'N3' in lab[f] and mh(f) < 122.2:
                hi = cross(b[0], mh(b), f[0], mh(f), 122.2)
        res['flags'] = (lo, hi, a[0], b[0])
    # R-STANDING
    pas = [k for k in ks if stand(k)]
    if pas:
        a, b = pas[0], pas[-1]
        i = ks.index(a); j = ks.index(b)
        lo = hi = None
        if i > 0 and P[ks[i - 1]].get('standing'):
            f = ks[i - 1]; lo = cross(f[0], mg(f), a[0], 0.0 if a == (0.3, 0.9) else mg(a)) if a != (0.3, 0.9) else None
        if j < len(ks) - 1 and P[ks[j + 1]].get('standing'):
            f = ks[j + 1]; hi = cross(b[0], mg(b), f[0], mg(f))
        res['stand'] = (lo, hi, a[0], b[0])
    return res


# H_b is not a WR json; add its margin for the 0.9 row
P[(0.3, 0.9)] = dict(label='WORKS-STANDING', Mh_dK1=c1['record']['Mh_dK1'],
                     standing=dict(margin=c1['margin']['standing']['margin']),
                     order=dict(lowest_nonD5=c1['order']['lowest_nonD5']))
rows = [0.6, 0.7, 0.8, 0.9, 0.95, 1.0, 1.1, 1.25, 1.4]
E = {}
for pS in rows:
    E[pS] = row_edges(pS)
    L.append(f'pS {pS:5.3f}: ' + '; '.join(f'{k}: lo {v[0] if v[0] is None else round(v[0], 4)} hi '
                                            f'{v[1] if v[1] is None else round(v[1], 4)} (sampled {v[2]}-{v[3]})'
                                            for k, v in E[pS].items()))
# top: k = 1.7 between 1.4 and 1.5 at pF 0.2, 0.25, 0.3, 0.35, 0.4
tops = [cross(1.4, P[(f, 1.4)]['k'], 1.5, P[(f, 1.5)]['k'], 1.7) for f in (0.2, 0.25, 0.3, 0.35, 0.4)]
top = float(np.mean(tops))
L.append(f'top edge (M_WR = 1.7 m_R): pS {[round(t, 4) for t in tops]} -> {top:.4f}')
# R-STANDING bottom: margin = 0 between pS 0.85 and 0.9 at pF 0.27..0.33
bots = {f: cross(0.85, mg((f, 0.85)), 0.9, mg((f, 0.9))) for f in (0.27, 0.29, 0.3, 0.31, 0.33)}
L.append('R-STANDING floor (margin = 0 between pS 0.85 and 0.9): ' + str({k: round(v, 4) for k, v in bots.items()}))


def integrate(key, extra_rows):
    xs = []; ws = []
    for pS in rows:
        v = E[pS].get(key)
        if v is None or v[0] is None or v[1] is None:
            continue
        xs.append(pS); ws.append(v[1] - v[0])
    xs = extra_rows[0] + xs + extra_rows[1]
    ws = extra_rows[2] + ws + extra_rows[3]
    return float(np.trapz(ws, xs)), list(zip(xs, ws))


# R-STANDING: tip at the floor (width 0 at min floor), top at k = 1.7 with the 1.4 width carried
fl = min(bots.values())
w14 = E[1.4]['stand'][1] - E[1.4]['stand'][0]
A_st, prof_st = integrate('stand', ([fl], [top], [0.0], [w14]))
L.append(f'R-STANDING area {A_st:.4f}; profile {[(round(a, 3), round(b, 4)) for a, b in prof_st]}')
# R-FLAGS: pS 0.6 upper edge unsampled -> two variants: (a) cut at the last sampled pass + half step (0.475),
# (b) extrapolated M_h = 122.2 from (0.40, 0.45); bottom at pS 0.52 with width 0 (a) or the 0.6 width (b)
lo6 = E[0.6]['flags'][0]
w14f = E[1.4]['flags'][1] - E[1.4]['flags'][0]
hi6a = 0.475
hi6b = cross(0.4, mh((0.4, 0.6)), 0.45, mh((0.45, 0.6)), 122.2)
res = {}
for tag, hi6, wb in (('a (conservative)', hi6a, 0.0), ('b (extrapolated)', hi6b, None)):
    E[0.6]['flags'] = (lo6, hi6, 0.25, 0.45)
    w6 = hi6 - lo6
    A, prof = integrate('flags', ([0.52], [top], [w6 if wb is None else wb], [w14f]))
    res[tag] = A
    L.append(f'R-FLAGS area {tag}: {A:.4f} (pS 0.6 width {w6:.3f}); ratio R-STANDING/R-FLAGS {A_st / A:.3f}')
L.append('author (phase-1 lattice): R-FLAGS 0.2812, R-STANDING 0.0875, ratio 0.311')
txt = '\n'.join(L)
(HERE / 'ref_area.txt').write_text(txt + '\n', encoding='utf-8', newline='\n')
print(txt)
