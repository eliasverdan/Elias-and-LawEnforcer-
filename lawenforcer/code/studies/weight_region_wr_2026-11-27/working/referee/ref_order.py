"""Referee: ORDER analysis over every WR point that ran ORDER: distinct non-D5 orbits (clustered by value to 1e-7),
their |P|, |S|, |X|, which start indices reach each, the Sigma-like orbit's gap vs pS, and the hit rates."""
import json, pathlib
from collections import defaultdict
HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / 'out'
L = []
sig_hits = defaultdict(list)
summary = []
for f in sorted(OUT.glob('WR_*.json')):
    d = json.loads(f.read_text(encoding='utf-8'))
    o = d.get('order')
    if not o:
        continue
    vD5 = o['V_D5']; rows = o['rows']
    nd = sorted([z for z in rows if not z['isD5']], key=lambda z: z['value'])
    cl = []
    for z in nd:
        g = z['value'] - vD5
        for c in cl:
            if abs(c['gap'] - g) < 1e-7 * max(1, abs(g)) + 1e-9:
                c['i'].append(z['i']); break
        else:
            cl.append(dict(gap=g, P=z['normP'], S=z['normS'], X=z['normX'], i=[z['i']]))
    nD5 = sum(1 for z in rows if z['isD5'])
    sigma_like = [c for c in cl if c['S'] > 0.5 and c['P'] < 0.05]
    phi_only = [c for c in cl if c['P'] > 0.6 and c['S'] < 0.05 and c['X'] < 1e-3]
    s = (d['pF'], d['pS'], d['label'], nD5, len(cl),
         cl[0] if cl else None,
         sigma_like[0] if sigma_like else None, phi_only[0] if phi_only else None)
    summary.append(s)
L.append('pF pS label nD5 n_orbits | lowest non-D5 (gap, |P|, |S|, |X|, #starts, starts) | lowest Sigma-like '
         '(gap, #starts, starts) | lowest Phi-only (gap, #starts)')
for pF, pS, lab, nD5, nc, c0, cs, cp in sorted(summary, key=lambda s: (s[1], s[0])):
    a = '-' if c0 is None else f"{c0['gap']:+.3e} P{c0['P']:.3f} S{c0['S']:.3f} X{c0['X']:.3f} n{len(c0['i'])} {c0['i'][:6]}"
    b = '-' if cs is None else f"{cs['gap']:+.3e} n{len(cs['i'])} {cs['i'][:8]}"
    c = '-' if cp is None else f"{cp['gap']:+.3e} n{len(cp['i'])}"
    L.append(f'{pF:.3f} {pS:.3f} {lab:15s} {nD5:2d} {nc:2d} | {a} | {b} | {c}')
txt = '\n'.join(L)
(HERE / 'ref_order.txt').write_text(txt + '\n', encoding='utf-8', newline='\n')
print(txt)
