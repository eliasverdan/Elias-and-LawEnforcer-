"""K6: the Newton-Cartan 6+4 split of V = Sym^2 R^{1,3} versus the observer polarisation (BIG Def. type:polarisation).

EXPECTED OUTCOME (written before first run):
 - On the spatial block (h_ij, 6 dims) G_lambda = tr(h^2) + lambda (tr h)^2: definite iff lambda > -1/3; at lambda=-1/2
   it is (5,1). The coordinate 4-block (h00, h0i) is (1,3) at any c. So at lambda=-1/2 the NC split is
   (5,1)+(1,3), not a polarisation.
 - For -1/3 < lambda < -1/4 (where V is (6,4)) the spatial block is (6,0) and its G-orthogonal complement is (0,4):
   then (spatial, complement) IS a polarisation, fixed by the unit timelike u (= NC clock form), i.e. an observer
   polarisation; at lambda=-1/2 BIG's polarisation is V_- = shifts + g, V_+ = traceless spatial + lapse-like mode.
 - Galilei boosts (c->oo limit, E_{i0}) on covariant h map the spatial block into the time-index block (raise n0):
   neither summand of the split is invariant except as a filtration; the structure group of the split is
   O(V_+) x O(V_-) only for the observer's stabiliser, and Galilei boosts are not in so(V_+)+so(V_-).
"""
import numpy as np
import sympy as sp
import importlib.util, os
spec = importlib.util.spec_from_file_location('k56', os.path.join(os.path.dirname(__file__), 'k56_contractions.py'))
k = importlib.util.module_from_spec(spec); spec.loader.exec_module(k)

def sig(M):
    ev = np.linalg.eigvalsh(np.array(M, dtype=float))
    return (int((ev > 1e-9).sum()), int((ev < -1e-9).sum()), int((abs(ev) <= 1e-9).sum()))

sp_idx = [i for i in range(10) if k.n0[i] == 0]
t_idx = [i for i in range(10) if k.n0[i] > 0]
eta1 = sp.diag(-1, 1, 1, 1)
for lam in [sp.Rational(-1, 2), sp.Rational(-3, 10), sp.Rational(-2, 7), sp.Rational(-1, 5)]:
    G = k.dewitt(eta1, lam=lam)
    Gn = np.array(G, dtype=float)
    Gs = Gn[np.ix_(sp_idx, sp_idx)]; Gt = Gn[np.ix_(t_idx, t_idx)]
    # G-orthogonal complement of spatial block
    P = np.zeros((10, 6)); P[sp_idx, range(6)] = 1
    comp = k.nullspace_np(P.T @ Gn)
    Gc = comp.T @ Gn @ comp
    print(f"lambda={lam}: G {sig(G)}; spatial block {sig(Gs)}; coord 4-block {sig(Gt)}; "
          f"G-complement of spatial {sig(Gc)}")
    if sig(Gs) == (6, 0, 0):
        print("   complement basis (columns, rows = pairs):")
        for r, pr in enumerate(k.pairs):
            print("   ", pr, np.round(comp[r], 3))

# lambda = -1/2: BIG polarisation
lam = sp.Rational(-1, 2)
Gn = np.array(k.dewitt(eta1, lam=lam), dtype=float)
def vec(H):
    return np.array([float(H[m, n]) for (m, n) in k.pairs])
Vm = [vec(eta1)] + [vec(k.E(0, i)) for i in (1, 2, 3)]
lapse = vec(sp.diag(1, sp.Rational(1, 3), sp.Rational(1, 3), sp.Rational(1, 3)))
tl = [vec(k.E(1, 2)), vec(k.E(1, 3)), vec(k.E(2, 3)), vec(sp.diag(0, 1, -1, 0)), vec(sp.diag(0, 1, 1, -2))]
Vp = tl + [lapse]
Am, Ap = np.array(Vm).T, np.array(Vp).T
print("\nBIG polarisation at lambda=-1/2: V- sig", sig(Am.T @ Gn @ Am), " V+ sig", sig(Ap.T @ Gn @ Ap),
      " cross max", np.abs(Ap.T @ Gn @ Am).max())
# overlap of NC spatial block with V+ : dimension of intersection
S = np.zeros((10, 6)); S[sp_idx, range(6)] = 1
print("dim(spatial block cap V+) =", 6 + 6 - np.linalg.matrix_rank(np.hstack([S, Ap])),
      "; dim(time block cap V-) =", 4 + 4 - np.linalg.matrix_rank(np.hstack([np.eye(10)[:, t_idx], Am])))

# Galilei boosts (covariant, s=0, a=-2): limit generators, action on blocks
c = k.c
gal = [k.limit_matrix(c**-2 * k.rep(K), sp.oo) for K in k.boosts]
g1 = np.array(gal[0], dtype=float)
print("\nGalilei boost K_1 maps spatial->time block (norm):", np.abs(g1[np.ix_(t_idx, sp_idx)]).max(),
      " time->spatial:", np.abs(g1[np.ix_(sp_idx, t_idx)]).max())
car = [k.limit_matrix(k.rep(K), 0) for K in k.boosts]
c1 = np.array(car[0], dtype=float)
print("Carroll boost K_1 maps spatial->time block:", np.abs(c1[np.ix_(t_idx, sp_idx)]).max(),
      " time->spatial:", np.abs(c1[np.ix_(sp_idx, t_idx)]).max())
# is a Galilei boost in so(V+) + so(V-) for BIG polarisation (block diagonal in basis Vp,Vm)?
B = np.hstack([Ap, Am]); Bi = np.linalg.inv(B)
gb = Bi @ g1 @ B
print("Galilei boost in polarisation basis: off-diagonal block norm", np.abs(gb[:6, 6:]).max(), np.abs(gb[6:, :6]).max(),
      "; skew w.r.t. G?", np.abs(g1.T @ Gn + Gn @ g1).max())
# stabiliser of the NC data (u and spatial metric) inside so(V,G) at c=1 = rho(so(3)) only? compute
I = k.iso_algebra(Gn)
Pt = np.zeros((10, 10)); Pt[t_idx, t_idx] = 1  # projector onto coordinate time block
pres = k.centraliser(I, [Pt])
print("subalgebra of so(V,G) preserving the coordinate split 6+4 (lambda=-1/2): dim", len(pres),
      k.lie_structure(pres) if pres else '')
Rp = B @ np.diag([1]*6 + [-1]*4) @ Bi
kpol = k.centraliser(I, [Rp])
print("stabiliser of BIG polarisation involution in so(V,G): dim", len(kpol), "(expect 15+6=21)")
