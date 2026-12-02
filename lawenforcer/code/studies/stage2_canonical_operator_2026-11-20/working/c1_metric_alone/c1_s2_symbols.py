# c1_s2_symbols.py -- Test CFO / C1, script 2: spaces of Lorentz-equivariant symbols and zeroth-order maps.
# EXPECTATIONS (written before the first run, not edited afterwards):
#  X1  Hom_L(T* x Sigma_+ x S+, Sigma_- x S+) is 10-dimensional, by characters (3+2+2+3 over the irreps
#      (3/2,1),(3/2,0),(1/2,2),(1/2,1)) and by an explicit nullspace computation. Same (10) for target Sigma_- x S-.
#      Targets Sigma_+ x S+-: 0.  Antilinear symbols (source conjugated): 10 into Sigma_+ x S+-, 0 into Sigma_- x S+-.
#  X2  The 10 decompose over a bipartite graph: sources a=(2,1/2) b=(1,1/2) c=(1,3/2) d=(0,3/2), targets
#      p=(3/2,1) q=(3/2,0) r=(1/2,2) s=(1/2,1); edges ap aq bp bq bs cp cr cs dr ds, each of multiplicity one.
#  X3  gamma^mu x 1 (the Weyl symbol tensor the identity of S+) has nonzero weight on exactly the 8 edges
#      ap aq bp bq cr cs dr ds and zero weight on bs and cp (it preserves the two blocks of S+).
#  X4  Zeroth order: no complex-linear invariant map Sigma_+ x S+ -> Sigma_- x S+- (dim 0). Antilinear
#      (Majorana-type) invariant maps: 4 complex dimensions, one per irrep; the corresponding invariant bilinear
#      forms on Sigma_+ x S+ are all antisymmetric (so they do not vanish for anticommuting fields).
#      Commutant of Lorentz in End(Sigma_+ x S+): 4 (so field redefinitions are a 4-torus), in End(target): 4.
#  X5  Invariant sesquilinear pairings conj(Sigma_+ x S+) x (Sigma_- x S+) -> C: 4 complex dimensions.
# Output: out_s2_symbols.txt, data_s2.npz
import numpy as np, sys, os, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from c1_common import *

out = open(os.path.join(here, 'out_s2_symbols.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); out.write(s + '\n')

D = build_all()
Lvec = D['J'] + D['K']
Wp, Wm = weyl_gens(+1), weyl_gens(-1)
def gens(weyl, chir, conj=False):
    S = (D['JSp'], D['KSp']) if chir > 0 else (D['JSm'], D['KSm'])
    Jf, Kf = tensor_gens(*weyl, *S)
    G = Jf + Kf
    if conj: G = [g.conj() for g in G]
    return G

def char_dim(src, tgt):
    """dimension of Hom_L(T* x src, tgt) from isotypic multiplicities (characters)"""
    # T* generators: xi -> -L^T xi
    Tg = [-L.T.astype(complex) for L in Lvec]
    n = src[0].shape[0]
    G = [np.kron(Tg[i], np.eye(n)) + np.kron(np.eye(4), src[i]) for i in range(6)]
    c1 = content(G[:3], G[3:]); c2 = content(tgt[:3], tgt[3:])
    return sum(c1.get(k, 0) * c2[k] for k in c2), c1, c2

def symbol_space(src, tgt, seed=0):
    """nullspace of rho_t s^mu - s^mu rho_s + sum_nu L[mu,nu] s^nu = 0, unknown s[mu,i,j] (4 x nt x ns)"""
    nt, ns = tgt[0].shape[0], src[0].shape[0]
    N = 4 * nt * ns
    MM = np.zeros((N, N), dtype=complex)
    I4, It, Is = np.eye(4), np.eye(nt), np.eye(ns)
    for g in range(6):
        M = np.kron(I4, np.kron(tgt[g], Is)) - np.kron(I4, np.kron(It, src[g].T)) + np.kron(Lvec[g], np.kron(It, Is))
        MM += M.conj().T @ M
    ev, V = np.linalg.eigh(MM)
    k = int((ev < 1e-9 * ev[-1]).sum())
    gap = ev[k] if k < N else None
    return [V[:, i].reshape(4, nt, ns) for i in range(k)], ev[:k + 1]

def hom(src, tgt):
    nt, ns = tgt[0].shape[0], src[0].shape[0]
    rows = [np.kron(tgt[g], np.eye(ns)) - np.kron(np.eye(nt), src[g].T) for g in range(6)]
    Nn, s = nullspace(np.vstack(rows))
    return [Nn[:, i].reshape(nt, ns) for i in range(Nn.shape[1])]

src = gens(Wp, +1)
targets = {'Sigma_- x S+': gens(Wm, +1), 'Sigma_- x S-': gens(Wm, -1), 'Sigma_+ x S+': gens(Wp, +1), 'Sigma_+ x S-': gens(Wp, -1)}
P('X1 dimensions of symbol spaces from Sigma_+ x S+ (complex-linear) and from its conjugate (antilinear operators)')
basis_main = None
for conj in (False, True):
    s_ = [g.conj() for g in src] if conj else src
    for name, tg in targets.items():
        t0 = time.time()
        cd, c1, c2 = char_dim(s_, tg)
        sp, ev = symbol_space(s_, tg)
        P('   %-10s -> %-13s characters: %2d   explicit nullspace: %2d   (largest null eig %.1e, first nonzero %.3f)  [%.0fs]' %
          ('conj src' if conj else 'src', name, cd, len(sp), ev[len(sp) - 1] if len(sp) else 0, ev[-1], time.time() - t0))
        if not conj and name == 'Sigma_- x S+':
            basis_main = sp
            P('      content of T* x source:', c1); P('      content of target    :', c2)
tgt = targets['Sigma_- x S+']

# X2 edge decomposition
Ps = isotypic_projectors(src[:3], src[3:]); Pt = isotypic_projectors(tgt[:3], tgt[3:])
sl = {'a': (2.0, 0.5), 'b': (1.0, 0.5), 'c': (1.0, 1.5), 'd': (0.0, 1.5)}
tl = {'p': (1.5, 1.0), 'q': (1.5, 0.0), 'r': (0.5, 2.0), 's': (0.5, 1.0)}
P('X2 source irreps:', {k: (v, int(round(np.trace(Ps[v]).real))) for k, v in sl.items()})
P('   target irreps:', {k: (v, int(round(np.trace(Pt[v]).real))) for k, v in tl.items()})
edges = {}
for x in 'abcd':
    for t in 'pqrs':
        proj = np.array([[Pt[tl[t]] @ b[m] @ Ps[sl[x]] for m in range(4)] for b in basis_main]).reshape(len(basis_main), -1)
        sv = np.linalg.svd(proj, compute_uv=False)
        mult = int((sv > 1e-8).sum())
        if mult:
            u, s_, vh = np.linalg.svd(proj, full_matrices=False)
            G = vh[0].reshape(4, 32, 32)
            G = G / np.linalg.norm(G) * np.sqrt(32.0)
            edges[x + t] = (mult, G)
P('   edges (multiplicity):', {k: v[0] for k, v in edges.items()}, ' total', sum(v[0] for v in edges.values()))
enames = sorted(edges.keys())
E = np.array([edges[k][1] for k in enames])
# equivariance residual of each edge symbol
def eq_res(sym, s_, t_):
    r = 0
    for g in range(6):
        for m in range(4):
            r = max(r, np.abs(t_[g] @ sym[m] - sym[m] @ s_[g] + sum(Lvec[g][m, n] * sym[n] for n in range(4))).max())
    return r
P('   equivariance residuals of the edge symbols:', ['%.1e' % eq_res(E[i], src, tgt) for i in range(len(enames))])

# X3 gamma^mu x 1
ws, ev = symbol_space(Wp[0] + Wp[1], Wm[0] + Wm[1])
P('X3 Weyl symbols Sigma_+ -> Sigma_-: dim =', len(ws))
w = ws[0]; w = w / w[0][0, 0]
P('   Weyl symbol normalised: w^0 =', np.round(w[0], 6).tolist(), ' w^3 =', np.round(w[3], 6).tolist())
gam1 = np.array([np.kron(w[m], np.eye(16)) for m in range(4)])
P('   equivariance residual of gamma x 1: %.1e' % eq_res(gam1, src, tgt))
A = E.reshape(len(enames), -1).T
def coeffs(sym):
    c, res, rk, sv = np.linalg.lstsq(A, sym.reshape(-1), rcond=None)
    return c, np.abs(A @ c - sym.reshape(-1)).max()
c0, r0 = coeffs(gam1)
P('   gamma x 1 in the edge basis (residual %.1e):' % r0)
for k, v in zip(enames, c0): P('      %s  |w| = %.6f   w = %s' % (k, abs(v), np.round(v, 6)))
PrS = isotypic_projectors(D['JSp'], D['KSp'])
PA, PB = PrS[(1.5, 0.5)], PrS[(0.5, 1.5)]
cA, rA = coeffs(np.array([np.kron(w[m], PA) for m in range(4)]))
cB, rB = coeffs(np.array([np.kron(w[m], PB) for m in range(4)]))
P('   gamma x P_A [block (3/2,1/2)] edges:', {k: round(abs(v), 6) for k, v in zip(enames, cA) if abs(v) > 1e-9})
P('   gamma x P_B [block (1/2,3/2)] edges:', {k: round(abs(v), 6) for k, v in zip(enames, cB) if abs(v) > 1e-9})

# X4 zeroth-order maps
P('X4 zeroth-order invariant maps:')
for name, tg in targets.items():
    P('   linear     Sigma_+ x S+ -> %-13s dim %d' % (name, len(hom(src, tg))))
    P('   antilinear Sigma_+ x S+ -> %-13s dim %d' % (name, len(hom([g.conj() for g in src], tg))))
P('   commutant of Lorentz in End(source): %d ; in End(target): %d' % (len(hom(src, src)), len(hom(tgt, tgt))))
# invariant bilinear forms on the source: X^T m + m X = 0
rows = [np.kron(g.T, np.eye(32)) + np.kron(np.eye(32), g.T) for g in src]
Nn, s_ = nullspace(np.vstack(rows))
bil = [Nn[:, i].reshape(32, 32) for i in range(Nn.shape[1])]
P('   invariant bilinear forms on Sigma_+ x S+: dim %d ; max|m + m^T| = %.1e (antisymmetric), max|m - m^T| = %.3f' %
  (len(bil), max(np.abs(m + m.T).max() for m in bil), min(np.abs(m - m.T).max() for m in bil)))
for x in 'abcd':
    Px = Ps[sl[x]]
    r = np.linalg.matrix_rank(np.array([(Px.T @ m @ Px).reshape(-1) for m in bil]), tol=1e-8)
    P('      mass term on irrep %s %s: multiplicity %d' % (x, sl[x], r))

# X5 invariant sesquilinear pairings psi^dag B phi, psi in source, phi in target: rho_s^dag B + B rho_t = 0
rows = [np.kron(src[g].conj().T, np.eye(32)) + np.kron(np.eye(32), tgt[g].T) for g in range(6)]
Nn, s_ = nullspace(np.vstack(rows))
Bs = np.array([Nn[:, i].reshape(32, 32) for i in range(Nn.shape[1])])
P('X5 invariant sesquilinear pairings conj(source) x target: complex dim', len(Bs))
conjmap = {}
for x in 'abcd':
    for t in 'pqrs':
        r = np.linalg.matrix_rank(np.array([(Ps[sl[x]].conj().T @ B @ Pt[tl[t]]).reshape(-1) for B in Bs]), tol=1e-8)
        if r: conjmap[x] = t
P('   which target irrep pairs with the conjugate of which source irrep:', conjmap)

np.savez(os.path.join(here, 'data_s2.npz'), E=E, enames=np.array(enames), gam1=gam1, c0=c0, Bs=Bs, w=w,
         src=np.array(src), tgt=np.array(tgt), Lvec=np.array(Lvec), bil=np.array(bil),
         Ps=np.array([Ps[sl[x]] for x in 'abcd']), Pt=np.array([Pt[tl[t]] for t in 'pqrs']), PA=PA, PB=PB)
out.close()
