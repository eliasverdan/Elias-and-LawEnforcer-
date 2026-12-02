"""Referee check of W3 C1 (R1). (a) Dimension of the space of symmetric bilinear forms on so(7,7) invariant under
H = so(1,3) + so(6) + so(4) (connected), block pair by block pair (H preserves the six blocks, so an invariant form
splits into pieces S_ij : V_i x V_j -> R that are invariant separately), and the same with one reflection in each of
the plane, V+ and V- added (no orientation forms, i.e. 'built from G, P_e and P_+'). (b) kappa(x,y) and the
vanishing / health conditions of W2's class, symbolically. (First version solved the whole 91x91 system at once and was
stopped for memory and time; this version replaces it. Nothing was read from it.)"""
import sys, json
import numpy as np
import sympy as sp
sys.stdout.reconfigure(encoding='utf-8')
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float)
def gen(A, B):
    X = np.zeros((14, 14)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]; return X
plane, Vp, Vm = list(range(4)), list(range(4, 10)), list(range(10, 14))
def blk(A): return 'P' if A in plane else ('+' if A in Vp else '-')
names = {'PP': 'Lorentz', '++': 'so(6)', '--': 'so(4)', '+-': 'boost', '+P': 'mixed P-V+', '-P': 'mixed P-V-'}
pairs = [(A, B) for A in range(14) for B in range(A + 1, 14)]
labels = [names[''.join(sorted(blk(A) + blk(B)))] for (A, B) in pairs]
basis = [gen(A, B) for (A, B) in pairs]
Bmat = np.array([X.ravel() for X in basis]).T
pinv = np.linalg.pinv(Bmat)
def coords(X): return pinv @ X.ravel()
Hgens = [gen(A, B) for blk_ in (plane, Vp, Vm) for A in blk_ for B in blk_ if A < B]
ads = [np.array([coords(h @ X - X @ h) for X in basis]).T for h in Hgens]     # 91 x 91
def refl_adj(A):
    R = np.eye(14); R[A, A] = -1.0
    return np.array([coords(R @ X @ R) for X in basis]).T
refls = [refl_adj(A) for A in (1, 4, 10)]
blocks = ['Lorentz', 'so(6)', 'so(4)', 'boost', 'mixed P-V+', 'mixed P-V-']
ix = {b: [i for i, l in enumerate(labels) if l == b] for b in blocks}
def invariant_dim(bi, bj, with_refl):
    I, Jx = ix[bi], ix[bj]; di, dj = len(I), len(Jx)
    rows = []
    for A in ads:
        Ai = A[np.ix_(I, I)]; Aj = A[np.ix_(Jx, Jx)]
        # S (di x dj): Ai^T S + S Aj = 0  ->  (kron(I_dj, Ai^T) + kron(Aj^T, I_di)) vec(S) = 0  (column-major vec)
        rows.append(np.kron(np.eye(dj), Ai.T) + np.kron(Aj.T, np.eye(di)))
    if with_refl:
        for Rm in refls:
            Ri = Rm[np.ix_(I, I)]; Rj = Rm[np.ix_(Jx, Jx)]
            rows.append(np.kron(Rj.T, Ri.T) - np.eye(di * dj))                 # Ri^T S Rj = S
    G2 = sum(r.T @ r for r in rows)                                             # (di dj) x (di dj), PSD
    w, V = np.linalg.eigh(G2)
    null = V[:, w < 1e-10 * max(1.0, w.max())].T
    if bi == bj:        # keep symmetric solutions only
        sym = []
        for v in null:
            S = v.reshape(dj, di).T
            sym.append((0.5 * (S + S.T)).ravel())
        if not sym: return 0
        return int(np.linalg.matrix_rank(np.array(sym), tol=1e-8))
    return null.shape[0]
out = {}
for with_refl in (False, True):
    tot = 0; tab = {}
    for i, bi in enumerate(blocks):
        for bj in blocks[i:]:
            d = invariant_dim(bi, bj, with_refl)
            if d: tab[f'{bi} x {bj}'] = d
            tot += d
    lab = 'H + reflections (no orientation forms)' if with_refl else 'H connected'
    print(f'(a) {lab}: invariant symmetric forms, nonzero block pairs {tab}; total {tot}')
    out[lab] = dict(tab=tab, total=tot)
# (b)
al, be, ga, de, a, b, c = sp.symbols('alpha beta gamma delta a b c')
kap = lambda x_, y_: al + be * x_ * y_ + ga * (x_ ** 2 + y_ ** 2) / 2 + de * (x_ + y_) / 2
rng = np.random.default_rng(1); pv = rng.normal(size=7)
Phi = np.diag([pv[4]] * 4 + [pv[5]] * 6 + [pv[6]] * 4); ev = {'P': pv[4], '+': pv[5], '-': pv[6]}
dev = 0.0
for X, (A, B) in zip(basis, pairs):
    val = pv[0] * np.trace(X @ X) + pv[1] * np.trace(X @ Phi @ X @ Phi) + pv[2] * np.trace(X @ Phi @ Phi @ X) + pv[3] * np.trace(X @ Phi @ X)
    pred = float(kap(ev[blk(A)], ev[blk(B)]).subs({al: pv[0], be: pv[1], ga: pv[2], de: pv[3]})) * np.trace(X @ X)
    dev = max(dev, abs(val - pred))
print(f'(b) kappa(x,y) formula on all 91 generators, random coefficients: max deviation {dev:.1e}')
sol = sp.solve([kap(a, a), kap(a, b), kap(a, c)], [al, ga, de], dict=True)
print('    Lorentz and both mixed blocks zero =>', sol)
s0 = sol[0]
print(f'    then kappa_6 = {sp.factor(kap(b, b).subs(s0))}, kappa_4 = {sp.factor(kap(c, c).subs(s0))}, '
      f'kappa_b = {sp.factor(kap(b, c).subs(s0))}')
out['dev'] = dev; out['sol'] = str(sol)
json.dump(out, open(__file__.replace('.py', '_output.json'), 'w'), indent=1)
print('done')
