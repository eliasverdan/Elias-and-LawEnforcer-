"""W3 C1 and C2(iii): invariant quadratic forms on so(7,7) built from G, the plane projector and the majorant, and the
signs of the internal sector (protocol working/W3_PROTOCOL.txt, frozen 17d2daec...4ae6).
Generators X of so(7,7) in the vector representation, eta = diag(+,-,-,-, +x6, -x4). Health convention (mostly minus):
the term -(1/4) K(F,F) gives a generator X the kinetic coefficient -(1/4) K(X,X) F^X F^X, healthy iff K(X,X) > 0."""
import sys, json, itertools
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
eta = np.array([1, -1, -1, -1] + [1] * 6 + [-1] * 4, float); E = np.diag(eta)
gens, lab = [], []
P, Vp, Vm = list(range(4)), list(range(4, 10)), list(range(10, 14))
def blk(A):
    return 'P' if A in P else ('+' if A in Vp else '-')
names = {'PP': 'Lorentz', '++': 'so(6)', '--': 'so(4)', '+-': 'boost', '+P': 'mixed P-V+', '-P': 'mixed P-V-'}
for A in range(14):
    for B in range(A + 1, 14):
        X = np.zeros((14, 14)); X[A, B] = 1.0; X[B, A] = -eta[A] * eta[B]
        assert np.allclose(X.T @ E + E @ X, 0)
        gens.append(X); lab.append(names[''.join(sorted(blk(A) + blk(B)))])
out = {}
# C1(a): the projector forms tr(X P_A X P_B) separate the six blocks
Pr = {'P': np.diag([1.] * 4 + [0.] * 10), '+': np.diag([0.] * 4 + [1.] * 6 + [0.] * 4), '-': np.diag([0.] * 10 + [1.] * 4)}
pairs = [('P', 'P'), ('+', '+'), ('-', '-'), ('+', '-'), ('P', '+'), ('P', '-')]
Mx = np.array([[np.trace(X @ Pr[a] @ X @ Pr[b]) + np.trace(X @ Pr[b] @ X @ Pr[a]) for (a, b) in pairs] for X in gens])
blocks = ['Lorentz', 'so(6)', 'so(4)', 'boost', 'mixed P-V+', 'mixed P-V-']
sup = {nm: sorted({pairs[j] for i, X in enumerate(gens) if lab[i] == nm for j in range(6) if abs(Mx[i, j]) > 1e-12}) for nm in blocks}
print('C1(a) each block is seen by exactly one projector pair:', {nm: [''.join(p) for p in v] for nm, v in sup.items()})
out['C1a'] = {nm: [''.join(p) for p in v] for nm, v in sup.items()}
# C1(b): W2's polynomial class kappa(x,y) and the unique choice that kills the Lorentz and mixed blocks
def kvals(al, be, ga, de, a, b, c):
    Phi = np.diag([a] * 4 + [b] * 6 + [c] * 4)
    return [al * np.trace(X @ X) + be * np.trace(X @ Phi @ X @ Phi) + ga * np.trace(X @ Phi @ Phi @ X) + de * np.trace(X @ Phi @ X)
            for X in gens]
rng = np.random.default_rng(3)
worst = 0.0
for _ in range(20):
    al, be, ga, de, a, b, c = rng.normal(size=7)
    kv = kvals(al, be, ga, de, a, b, c); ev = {'P': a, '+': b, '-': c}
    for i, X in enumerate(gens):
        A_, B_ = [k for k in range(14) if np.abs(X[k]).max() > 0][:2]
        x, y = ev[blk(A_)], ev[blk(B_)]
        pred = (al + be * x * y + ga * (x * x + y * y) / 2 + de * (x + y) / 2) * np.trace(X @ X)
        worst = max(worst, abs(kv[i] - pred))
print(f'C1(b) kappa(x,y) = alpha + beta x y + gamma (x^2+y^2)/2 + delta (x+y)/2 times tr(XX): max deviation {worst:.1e}')
out['C1b_max_dev'] = worst
# solve: Lorentz and both mixed blocks zero for generic (a,b,c)
for (a, b, c) in [(-0.5, 1.0, -1.0), (0.3, 1.2, -1.7), (-1.1, 0.4, 2.2)]:
    rows = []
    for (x, y) in [(a, a), (a, b), (a, c)]:
        rows.append([1.0, x * y, (x * x + y * y) / 2, (x + y) / 2])
    ns = np.linalg.svd(np.array(rows))[2][-1]; ns = ns / ns[1]
    print(f'   (a,b,c) = ({a},{b},{c}): null vector (alpha, beta, gamma, delta)/beta = {np.round(ns, 10).tolist()}; '
          f'expected ({a * a:.4g}, 1, 0, {-2 * a:.4g})')
# C2(iii): majorant K(X,X) = -tr(X Psi X Psi), Psi = 0 on the plane, b on V+, c on V-
def report(b, c, label):
    Psi = np.diag([0.] * 4 + [b] * 6 + [c] * 4)
    vals = {}
    for i, X in enumerate(gens):
        vals.setdefault(lab[i], []).append(-np.trace(X @ Psi @ X @ Psi))
    s = {nm: (round(float(min(v)), 6), round(float(max(v)), 6)) for nm, v in vals.items()}
    print(f'C2(iii) {label}: K(X,X) = -tr(X Psi X Psi) per block (min, max):', s)
    return s
out['C2iii_involutive'] = report(1.0, -1.0, 'involutive majorant b = 1, c = -1')
out['C2iii_squashed'] = report(1.127, -1.0, 'squashed majorant b = 1.127, c = -1')
out['C2iii_samesign'] = report(1.0, 0.5, 'control bc > 0 (b = 1, c = 0.5)')
# sigma-model metric on the 24 boost directions: L = -(f^2/16) tr(d theta d theta), theta = exp(pi) theta0 exp(-pi)
th0 = np.diag([0.] * 4 + [1.] * 6 + [-1.] * 4)
boosts = [X for i, X in enumerate(gens) if lab[i] == 'boost']
Gm = np.array([[-(1 / 16) * np.trace((X @ th0 - th0 @ X) @ (Y @ th0 - th0 @ Y)) for Y in boosts] for X in boosts])
evg = np.linalg.eigvalsh(Gm)
print(f'C2(iii) sigma-model metric -(1/16) tr([X,theta0][Y,theta0]) on the 24 boosts: eigenvalues in [{evg.min():.4f}, {evg.max():.4f}] '
      '(positive = healthy Goldstones; gauged, a positive Proca mass^2)')
out['sigma_metric_eigs'] = [float(evg.min()), float(evg.max())]
# the same expression on the 40 mixed generators (theta defined on V only): contributes an algebraic term there
mixed = [X for i, X in enumerate(gens) if lab[i].startswith('mixed')]
vals = [-(1 / 16) * np.trace((X @ th0 - th0 @ X) @ (X @ th0 - th0 @ X)) for X in mixed]
print(f'C2(iii) the same form on the 40 mixed generators (algebraic term for the auxiliary mixed connection): '
      f'values {sorted(set(np.round(vals, 6)))} (both signs: sign eta_aa G_II)')
json.dump(out, open('w3_blocks_output.json', 'w'), indent=1, default=str)
