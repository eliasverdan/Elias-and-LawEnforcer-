"""Referee check 3d: are the stable runaway rays degenerate over a whole sector? For each end point of the flow search
(ref_sinks_E0.json, ref_sinks_E.json): the range of V over 400 random unit vectors of each sector (Delta_R only,
Delta_L only, both triplets, bidoublet only, all fields), and V at D5_R. Values in units of the library mean |V|."""
import sys, json
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, HERE, FastV2
sys.stdout.reconfigure(encoding='utf-8')
u = Ref(); C = u.w.C; rng = np.random.default_rng(12)
sl = {name: slice(C.off[name], C.off[name] + 2 * nc) for name, nc in C.fields}
print('fields:', {k: (v.start, v.stop) for k, v in sl.items()})
def rand(names, n=400):
    X = np.zeros((n, u.n))
    for nm in names:
        X[:, sl[nm]] = rng.normal(size=(n, sl[nm].stop - sl[nm].start))
    return X / np.linalg.norm(X, axis=1, keepdims=True)
names = list(sl)
sets = {'R only': [n_ for n_ in names if n_ == 'R'], 'L only': [n_ for n_ in names if n_ == 'L'], 'R and L': [n_ for n_ in names if n_ in ('R', 'L')],
        'P only': [n_ for n_ in names if n_ == 'P'], 'all': names}
for W in ('E0', 'E'):
    D = json.load(open(HERE / f'ref_sinks_{W}.json'))
    for s in sorted(D['sinks'], key=lambda s: -s['hits']):
        c = u.norm_c(np.array(s['c'])); fv = FastV2(u.w, c)
        row = []
        for nm, flds in sets.items():
            V, _ = fv.val_grad(rand(flds)); row.append(f'{nm} [{V.min():.4f}, {V.max():.4f}]')
        vD5 = float(u.LibI[0] @ c)
        print(f"{W}: |c*|/|cN| {s['norm_over_cN']:.4f} hits {s['hits']} | V(D5_R) {vD5:.4f} | range of V: " + '; '.join(row), flush=True)
