"""Referee check 2, continued: where is the best certificate margin positive in the (f_max, y3) plane, and at which
uniform shift does it change sign. Directions of ref_scan.py (ref_scan_dirs.npz). Usage: python ref_map.py"""
import sys, json, time, math
import numpy as np
from ref_lib import Ref, G0, Y3, fam_of
sys.stdout.reconfigure(encoding='utf-8')
r = Ref(); K = r.K; t0 = time.time()
P = lambda *a: print(*a, flush=True)
D = np.load('ref_scan_dirs.npz', allow_pickle=True); Pm = D['Pm']; kind = D['kind']; ND = len(Pm)
WP = np.zeros((ND, K, K))
for j in range(ND):
    A = r.A_fit(Pm[j]); w, V = np.linalg.eigh(A); null = w < 1e-9 * w[-1]
    sc = np.where(null, 1e8, 1.0 / np.sqrt(np.where(null, 1.0, w))); WP[j] = Pm[j][:, None] * (V * sc[None, :])
def margins(s, d):
    q = np.einsum('jkl,k->jl', WP, d); return Pm @ s - 0.5 * np.sum(q * q, axis=1)
def best(g, fam, shift=0.0):
    s, d = r.sd(g, fam); m = margins(s, d + shift); j = int(np.argmax(m)); return float(m[j]), j, m
out = {}
ys = [0.0, 0.2, 0.4, 0.458, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.9, 1.0, 1.2, 1.5]
fs = [round(0.1 * i, 1) for i in range(0, 36)]
GP4 = {'4': 0.5409, 'L': 0.5617, 'R': 0.5617}
for gname, g in (('W1 gauge couplings at m_R', dict(G0)), ('gauge couplings of P4 (1e16 GeV)', GP4)):
    for pat in ('D', 'S'):
        P(f'{gname}, pattern {pat}: for each y3, the f_max values (0 to 3.5, step 0.1) at which the best margin is <= 0; and the margin of the best direction of kind P (bidoublet only)')
        tab = {}
        for y in ys:
            row = []; mp = None
            for f in fs:
                mb, jb, m = best(g, fam_of(f, pat, y)); row.append(mb)
                if mp is None: mp = float(m[kind == 'P'].max()), float(m[6])
            neg = [f for f, mb in zip(fs, row) if mb <= 0]
            P(f'   y3 = {y:5.3f}: ' + (f'negative for f_max from {neg[0]} to {neg[-1]} ({len(neg)} values; lowest margin {min(row):+.3f})' if neg else f'positive at every f_max (lowest {min(row):+.4f})')
              + f'; bidoublet-only margin {mp[0]:+.4f} (Phi_diag {mp[1]:+.4f})')
            tab[str(y)] = row
        out[f'{gname}|{pat}'] = tab
# the bidoublet direction's margin as a function of y3 / gR (it does not depend on f or g4)
P('bidoublet-only certificate against y3 (W1 gauge couplings; independent of f and g4):')
row = []
for y in np.arange(0.0, 0.81, 0.02):
    mb, jb, m = best(dict(G0), fam_of(0.0, 'D', float(y))); row.append((float(y), float(max(m[kind == 'P'].max(), m[6:9].max()))))
P('   ' + '  '.join(f'{y:.2f}:{v:+.4f}' for y, v in row))
out['phi_only'] = row
# uniform shifts, fine
xs = [-20, -19, -18, -17, -16, -15, -14, -13, -12, 40, 50, 55, 60, 65, 70, 80]
for name, (g, fam) in {'P1': (dict(G0), fam_of(0.5, 'D')), 'P0': (dict(G0), fam_of(0.0, 'D', 0.0)), 'P3': (dict(G0), fam_of(0.9, 'D')), 'P2': (dict(G0), fam_of(0.3, 'H')), 'P4': (GP4, [{'f': 0.4412, 'y': 0.0}, {'f': 0.4412, 'y': 0.0}, {'f': 0.4472, 'y': 0.4161}])}.items():
    res = {x: best(g, fam, x)[0] for x in xs}
    P(f'{name}, uniform shift: ' + '  '.join(f'{x}:{v:+.3f}' for x, v in res.items()))
    out[f'shift_{name}'] = {str(k_): v for k_, v in res.items()}
json.dump(out, open('ref_map.json', 'w'))
P('sec', round(time.time() - t0, 1))
