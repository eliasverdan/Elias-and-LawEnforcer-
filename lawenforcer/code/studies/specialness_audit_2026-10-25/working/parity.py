import numpy as np, itertools
exec(open('audit.py').read().split('L = lambda d')[0])
L = lambda d: [-1] + [1] * (d - 1)
def blockdets(Gm, R):
    """R: isometry of Gm (matrix on fibre coords). det of R on positive and negative eigenspaces (R preserves them up to
    mixing; use projection of R onto maximal positive/negative subspaces when R commutes with the chosen split)."""
    assert np.allclose(R.T @ Gm @ R, Gm), 'not an isometry'
    w, U = np.linalg.eigh(Gm); Pp = U[:, w > 0]; Pn = U[:, w < 0]
    # R preserves the split iff it commutes with Gm's eigenspaces here (diagonal R in these bases)
    Rp = Pp.T @ R @ Pp; Rn = Pn.T @ R @ Pn
    mix = max(np.abs(Pn.T @ R @ Pp).max(), np.abs(Pp.T @ R @ Pn).max())
    return round(np.linalg.det(Rp)), round(np.linalg.det(Rn)), mix
def sym_action(Pm, d):
    B = sym_basis(d)
    coords = lambda h: np.array([h[i, j] for i in range(d) for j in range(i, d)])
    return np.array([coords(Pm @ b @ Pm.T) for b in B]).T
def lam2_action(Pm):
    d = len(Pm); pairs = list(itertools.combinations(range(d), 2))
    def wedge(a, b):
        M = np.zeros((d, d)); M[a, b] = 1; M[b, a] = -1; return M
    coords = lambda M: np.array([M[a, b] for a, b in pairs])
    return np.array([coords(Pm @ wedge(a, b) @ Pm.T) for a, b in pairs]).T
def report(name, Gm, R):
    dp, dn, mix = blockdets(Gm, R)
    p, q, _ = inertia(Gm)
    # PS: so(6) on the 6-dim block, so(4)=su2L+su2R on the 4-dim block
    six = 'pos' if p == 6 else ('neg' if q == 6 else '-')
    d6 = dp if six == 'pos' else dn; d4 = dn if six == 'pos' else dp
    if (p, q) in ((6, 4), (4, 6)):
        verdict = {(-1, -1): 'LR PARITY: (4,2,1) <-> (4bar,1,2), maps the 16 to itself',
                   (1, -1): 'swaps su2L<->su2R only: (4,2,1) -> (4,1,2), leaves the 16',
                   (-1, 1): 'swaps 4<->4bar only: leaves the 16',
                   (1, 1): 'inner: no LR exchange'}[(d6, d4)]
    else:
        verdict = 'det on blocks (%d,%d)' % (dp, dn)
    print('%-42s inertia (%d,%d)  det6=%+d det4=%+d  -> %s' % (name, p, q, d6, d4, verdict))
P4 = np.diag([1., -1, -1, -1]); T4 = np.diag([-1., 1, 1, 1])
P5 = np.diag([1., -1, -1, -1, 1]); T5 = np.diag([-1., 1, 1, 1, 1])
for lam in (-0.5, -1.0):
    G = dewitt(L(4), lam)
    report('Sym2 d=4 Lor lam=%g, parity' % lam, G, sym_action(P4, 4))
    report('Sym2 d=4 Lor lam=%g, time reversal' % lam, G, sym_action(T4, 4))
    report('Sym2 d=4 Lor lam=%g, single reflection x1' % lam, G, sym_action(np.diag([1., -1, 1, 1]), 4))
G = lambda2(L(5))
report('so(1,4) (dS), 4D parity', G, lam2_action(P5))
report('so(1,4) (dS), 4D time reversal', G, lam2_action(T5))
report('so(1,4) (dS), single reflection x1', G, lam2_action(np.diag([1., -1, 1, 1, 1])))
GA = lambda2([-1, 1, 1, 1, -1])
report('so(2,3) (AdS), 4D parity', GA, lam2_action(np.diag([1., -1, -1, -1, 1])))
report('so(2,3) (AdS), 4D time reversal', GA, lam2_action(np.diag([-1., 1, 1, 1, 1])))
