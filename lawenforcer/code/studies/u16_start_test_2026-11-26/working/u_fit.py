"""Test FG machinery: fit the one-loop beta-functional structure constants (W1 betacore Model.fit) for a content tag,
the norm expansions needed by the starts, and a direct beta-functional check at random points.
Usage: py -3.11 fg_fit.py TAG   -> fit_TAG.npz, fit_TAG_meta.json"""
import sys, time, json, pathlib
sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fg_model as fm

tag = sys.argv[1]
t0 = time.time()
M = fm.build(tag); C = M.C; K = M.B.K; names = list(tag)
M.fit(npts=2 * K + 16, seed=101)
print(f'{tag}: K = {K}, fit done in {time.time() - t0:.0f} s; worst residual {max(M.res.values()):.2e}', flush=True)
rng = np.random.default_rng(7)
pts = [rng.normal(size=C.n) for _ in range(2 * K + 16)]
V = np.array([M.B.val(p) for p in pts])
def expand(fn):
    y = np.array([fn(p) for p in pts])
    c, *_ = np.linalg.lstsq(V, y, rcond=None)
    return c, float(np.linalg.norm(V @ c - y) / np.linalg.norm(y))
n2 = {nm: (lambda p, nm=nm: C.norm2(p, nm)) for nm in names}
# quadratic pieces needed: every product N_a N_b (a <= b), so any start sum_ab w_ab N_a N_b can be assembled
prods = {}
worst = 0.0
for i, a in enumerate(names):
    for b in names[i:]:
        c, r = expand(lambda p, a=a, b=b: n2[a](p) * n2[b](p))
        prods[f'{a}{b}'] = c; worst = max(worst, r)
print(f'norm-product expansions: worst residual {worst:.1e}', flush=True)
if set('XY') <= set(names):
    import u16map as um
    for key, fn in (('I1', lambda p: um.I1(um.S_of(C, p))), ('I2', lambda p: um.I2(um.S_of(C, p))),
                    ('I2m', lambda p: um.I2(um.S_of(C, p, -1.0)))):
        c, r = expand(fn); prods[key] = c
        print(f'U16 invariant {key}: expansion residual {r:.2e}', flush=True)
    tot = sum(prods[f'{a}{b}'] * (1 if a == b else 2) for i, a in enumerate(names) for b in names[i:])
    print(f'I1 vs (sum N)^2 coefficient difference {np.abs(prods["I1"] - tot).max():.2e}', flush=True)
np.savez(HERE / f'fit_{tag}.npz', Gm=M.Gm, Tkeys=np.array([f'{a}{b}' for (a, b) in M.Tm]), Tvals=np.array(list(M.Tm.values())),
         Fkeys=np.array([''.join(k) for k in M.Fm]), Fvals=np.array(list(M.Fm.values())), deg=M.B.deg,
         groups=np.array(M.B.groups), **{f'NN_{k}': v for k, v in prods.items()})
json.dump({'Y2': {f'{g}|{s}': v for (g, s), v in M.Y2.items()}, 'C2': {f'{g}|{f}': v for (g, f), v in M.C2.items()},
           'res': M.res, 'K': K, 'structures': list(M.ys)}, open(HERE / f'fit_{tag}_meta.json', 'w'), indent=1)
print('C2:', {k: round(float(v), 10) for k, v in M.C2.items()}, flush=True)

def direct_beta(c, g, fam, phi):
    H = np.tensordot(c, M.B.hess(phi), axes=1)
    out = 0.5 * np.sum(H * H)
    MV = C.mass2(phi, {0: g['4'], 1: g['L'], 2: g['R']}); out += 1.5 * np.sum(MV * MV)
    for cp in fam:
        MF = sum(cp[s] * M.ys[s](phi) for s in M.ys); A = MF @ MF.conj().T
        out -= np.real(np.trace(A @ A))
    grad = c @ M.B.grad(phi)
    for gname in M.B.groups:
        sl = M.gs[gname]
        y2 = sum(M.Y2[(gname, s)] * sum(cp[s]**2 for cp in fam) for s in M.ys)
        c2 = sum(M.C2[(gname, f)] * g[f]**2 for f in ('4', 'L', 'R'))
        out += (y2 - 3 * c2) * (phi[sl] @ grad[sl])
    return out
rs = np.random.default_rng(99); worst = 0.0
for trial in range(2):
    c = rs.normal(size=K); g = {'4': 0.6, 'L': 0.5, 'R': 0.55}
    fam = [{s: rs.normal() * 0.3 for s in M.ys} for _ in range(3)]
    ysum4 = {key: sum(np.prod([cp[s] for s in key]) for cp in fam) for key in M.Fm}
    ysum2 = {s: sum(cp[s]**2 for cp in fam) for s in M.ys}
    bc = M.beta_c(c, g, ysum4, ysum2)
    for _ in range(2):
        phi = rs.normal(size=C.n)
        a = bc @ M.B.val(phi); b = direct_beta(c, g, fam, phi)
        worst = max(worst, abs(a - b) / abs(b))
print(f'direct beta-functional check: worst relative difference {worst:.2e}; total {time.time() - t0:.0f} s', flush=True)
