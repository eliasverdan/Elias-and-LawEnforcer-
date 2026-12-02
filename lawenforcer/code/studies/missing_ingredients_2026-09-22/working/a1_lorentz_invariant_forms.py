"""A1 follow-up: Lorentz-invariant k-forms on V (k=4,5): which PS / SM symmetry do they preserve?
Imports the definitions of a1_frame_chain.py by exec (scratchpad only)."""
import numpy as np, itertools, io, contextlib
src = open('a1_frame_chain.py', encoding='utf-8').read().split("print('\n--- invariant k-forms")[0]
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    exec(src)
def invariants(gens, k):
    A = np.vstack([wedge_rep(M, k) for M in gens]); u, s, vt = np.linalg.svd(A)
    r = (s > 1e-9).sum(); return vt[r:], wedge_rep
for k in (1, 4, 5):
    inv, _ = invariants(Lor, k)
    print(f'k={k}: {len(inv)} Lorentz-invariant forms')
    for t, w in enumerate(inv):
        # stabilisers
        def st(basis):
            cols = [wedge_rep(X, k) @ w for X in basis]
            A = np.array(cols).T; s = np.linalg.svd(A, compute_uv=False)
            return A.shape[1] - (s > 1e-9).sum()
        dims = [st(PS)]
        for key in sorted(results):
            Jk, U32k, SMk = results[key]
            dims += [st(U32k), st(SMk)]
        print(f'   form {t}: dim stab in ps = {dims[0]}; for the four framed J: (u3+u2, SM) = {[(dims[1+2*i], dims[2+2*i]) for i in range(4)]}')
    if k == 5 and len(inv) == 2:
        # Hodge star on Lambda^5 restricted to the invariant plane: is it a complex line (126 + 126bar)?
        idx = list(itertools.combinations(range(10), 5)); pos = {t: i for i, t in enumerate(idx)}
        g = np.diag(Gd)
        star = np.zeros((252, 252))
        for c, t in enumerate(idx):
            comp = tuple(sorted(set(range(10)) - set(t)))
            perm = list(t) + list(comp); sign = round(np.linalg.det(np.eye(10)[perm]))
            star[pos[comp], c] = sign * np.prod(g[list(t)])
        P = inv @ star @ inv.T
        print('   Hodge star on the invariant plane:\n', np.round(P, 6), '\n   star^2 =', np.round(P @ P, 6))
# SO(2)_u charge of the nu_R Majorana condensate l(x)l: the weight of L_z on the pure spinor is (1/2) tr_C(L_z) = 2 (see main script) -> 4 on l(x)l
print('L_z weight on pure spinor = tr_C(L_z)/2 = 2 ; on l(x)l = 4 -> the framed SM vacuum is not invariant under the frame rotation (only rotation by pi survives).')
