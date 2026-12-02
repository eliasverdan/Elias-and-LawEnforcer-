# c1_s2b_symbols_fast.py -- Test CFO / C1, script 2b: the same computation as c1_s2_symbols.py by a faster route.
# WHY: c1_s2_symbols.py solves the equivariance equations as one 4096-dimensional null-space problem per target and
# was still running after 20 minutes with no visible output. This script solves the same equations irrep by irrep:
# Hom_L(U,W) = sum over irreps lambda of Hom_L(U_lambda, W_lambda), U = T* x source, each a small null-space problem.
# No definition is changed. EXPECTATIONS: exactly X1-X5 of c1_s2_symbols.py (written there before any run):
#  X1 10 / 10 / 0 / 0 linear, 0 / 0 / 10 / 10 antilinear;  X2 the ten edges ap aq bp bq bs cp cr cs dr ds;
#  X3 gamma x 1 on the 8 edges ap aq bp bq cr cs dr ds, zero on bs, cp;  X4 no linear mass map, 4 antilinear,
#  bilinears antisymmetric, commutants 4 and 4;  X5 pairings: 4.
# Output: out_s2b_symbols.txt, data_s2b.npz
import numpy as np, sys, os, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from c1_common import *

out = open(os.path.join(here, 'out_s2b_symbols.txt'), 'w')
def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); out.write(s + '\n'); out.flush()

D = build_all()
Lvec = D['J'] + D['K']
Wp, Wm = weyl_gens(+1), weyl_gens(-1)
def gens(weyl, chir):
    S = (D['JSp'], D['KSp']) if chir > 0 else (D['JSm'], D['KSm'])
    Jf, Kf = tensor_gens(*weyl, *S)
    return Jf + Kf
Tg = [-L.T.astype(complex) for L in Lvec]   # covectors

def range_basis(Pm):
    u, s, vh = np.linalg.svd(Pm)
    k = int((s > 1e-8).sum())
    return u[:, :k]

def hom_iso(U, W):
    """all intertwiners U -> W (generator lists), solved irrep by irrep; returns list of matrices (dimW x dimU)"""
    PU = isotypic_projectors(U[:3], U[3:]); PW = isotypic_projectors(W[:3], W[3:])
    res = []
    for lam in PW:
        if lam not in PU: continue
        bu = range_basis(PU[lam]); bw = range_basis(PW[lam])
        bui = np.linalg.pinv(bu); bwi = np.linalg.pinv(bw)
        Ur = [bui @ g @ bu for g in U]; Wr = [bwi @ g @ bw for g in W]
        nu, nw = bu.shape[1], bw.shape[1]
        rows = [np.kron(Wr[g], np.eye(nu)) - np.kron(np.eye(nw), Ur[g].T) for g in range(6)]
        Nn, s = nullspace(np.vstack(rows))
        for i in range(Nn.shape[1]):
            res.append(bw @ Nn[:, i].reshape(nw, nu) @ bui @ PU[lam])
    return res

def symbols(s_, t_):
    n = s_[0].shape[0]
    U = [np.kron(Tg[i], np.eye(n)) + np.kron(np.eye(4), s_[i]) for i in range(6)]
    hs = hom_iso(U, t_)
    # Phi (nt x 4n) -> sigma^mu = Phi[:, mu-block]
    return [np.array([h[:, m * n:(m + 1) * n] for m in range(4)]) for h in hs], U

def eq_res(sym, s_, t_):
    r = 0
    for g in range(6):
        for m in range(4):
            r = max(r, np.abs(t_[g] @ sym[m] - sym[m] @ s_[g] + sum(Lvec[g][m, n] * sym[n] for n in range(4))).max())
    return r

src = gens(Wp, +1)
targets = {'Sigma_- x S+': gens(Wm, +1), 'Sigma_- x S-': gens(Wm, -1), 'Sigma_+ x S+': gens(Wp, +1), 'Sigma_+ x S-': gens(Wp, -1)}
P('X1 dimensions of symbol spaces from Sigma_+ x S+ (complex-linear) and from its conjugate (antilinear operators)')
basis_main = None
for conj in (False, True):
    s_ = [g.conj() for g in src] if conj else src
    for name, tg in targets.items():
        sp, U = symbols(s_, tg)
        c1 = content(U[:3], U[3:]); c2 = content(tg[:3], tg[3:])
        cd = sum(c1.get(k, 0) * c2[k] for k in c2)
        rr = max([eq_res(x, s_, tg) for x in sp]) if sp else 0.0
        rk = np.linalg.matrix_rank(np.array([x.reshape(-1) for x in sp]), tol=1e-8) if sp else 0
        P('   %-10s -> %-13s characters: %2d   explicit intertwiners: %2d (rank %2d, max equivariance residual in the ORIGINAL equations %.1e)' %
          ('conj src' if conj else 'src', name, cd, len(sp), rk, rr))
        if not conj and name == 'Sigma_- x S+':
            basis_main = sp
            P('      content of T* x source:', dict(sorted(c1.items()))); P('      content of target    :', dict(sorted(c2.items())))
tgt = targets['Sigma_- x S+']

Ps = isotypic_projectors(src[:3], src[3:]); Pt = isotypic_projectors(tgt[:3], tgt[3:])
sl = {'a': (2.0, 0.5), 'b': (1.0, 0.5), 'c': (1.0, 1.5), 'd': (0.0, 1.5)}
tl = {'p': (1.5, 1.0), 'q': (1.5, 0.0), 'r': (0.5, 2.0), 's': (0.5, 1.0)}
P('X2 source irreps:', {k: (v, int(round(np.trace(Ps[v]).real))) for k, v in sl.items()})
P('   target irreps:', {k: (v, int(round(np.trace(Pt[v]).real))) for k, v in tl.items()})
edges = {}
for x in 'abcd':
    for t in 'pqrs':
        proj = np.array([[Pt[tl[t]] @ b[m] @ Ps[sl[x]] for m in range(4)] for b in basis_main]).reshape(len(basis_main), -1)
        u, s_, vh = np.linalg.svd(proj, full_matrices=False)
        mult = int((s_ > 1e-8).sum())
        if mult:
            G = vh[0].reshape(4, 32, 32)
            edges[x + t] = (mult, G / np.linalg.norm(G) * np.sqrt(32.0))
P('   edges (multiplicity):', {k: v[0] for k, v in edges.items()}, ' total', sum(v[0] for v in edges.values()))
enames = sorted(edges.keys())
E = np.array([edges[k][1] for k in enames])
P('   equivariance residuals of the edge symbols:', ['%.1e' % eq_res(E[i], src, tgt) for i in range(len(enames))])

ws, _ = symbols(Wp[0] + Wp[1], Wm[0] + Wm[1])
P('X3 Weyl symbols Sigma_+ -> Sigma_-: dim =', len(ws))
w = ws[0]; w = w / w[0][0, 0]
P('   Weyl symbol normalised: w^0 =', np.round(w[0], 6).tolist(), ' w^1 =', np.round(w[1], 6).tolist(), ' w^2 =', np.round(w[2], 6).tolist(), ' w^3 =', np.round(w[3], 6).tolist())
gam1 = np.array([np.kron(w[m], np.eye(16)) for m in range(4)])
P('   equivariance residual of gamma x 1: %.1e' % eq_res(gam1, src, tgt))
A = E.reshape(len(enames), -1).T
def coeffs(sym):
    c = np.linalg.lstsq(A, sym.reshape(-1), rcond=None)[0]
    return c, np.abs(A @ c - sym.reshape(-1)).max()
c0, r0 = coeffs(gam1)
P('   gamma x 1 in the edge basis (residual %.1e):' % r0)
for k, v in zip(enames, c0): P('      %s  |w| = %.6f' % (k, abs(v)))
PrS = isotypic_projectors(D['JSp'], D['KSp'])
PA, PB = PrS[(1.5, 0.5)], PrS[(0.5, 1.5)]
cA, rA = coeffs(np.array([np.kron(w[m], PA) for m in range(4)]))
cB, rB = coeffs(np.array([np.kron(w[m], PB) for m in range(4)]))
P('   gamma x P_A [block (3/2,1/2)] edges:', {k: round(abs(v), 6) for k, v in zip(enames, cA) if abs(v) > 1e-9})
P('   gamma x P_B [block (1/2,3/2)] edges:', {k: round(abs(v), 6) for k, v in zip(enames, cB) if abs(v) > 1e-9})

P('X4 zeroth-order invariant maps:')
for name, tg in targets.items():
    P('   linear     Sigma_+ x S+ -> %-13s dim %d' % (name, len(hom_iso(src, tg))))
    P('   antilinear Sigma_+ x S+ -> %-13s dim %d' % (name, len(hom_iso([g.conj() for g in src], tg))))
P('   commutant of Lorentz in End(source): %d ; in End(target): %d' % (len(hom_iso(src, src)), len(hom_iso(tgt, tgt))))
dual = [-g.T for g in src]          # dual representation; bilinear forms = Hom_L(source, dual)
bil = hom_iso(src, dual)
P('   invariant bilinear forms on Sigma_+ x S+: dim %d ; invariance residual %.1e ; max|m + m^T| = %.1e (antisymmetric) ; min max|m - m^T| = %.3f' %
  (len(bil), max(np.abs(g.T @ m + m @ g).max() for m in bil for g in src), max(np.abs(m + m.T).max() for m in bil), min(np.abs(m - m.T).max() for m in bil)))
for x in 'abcd':
    Px = Ps[sl[x]]
    r = np.linalg.matrix_rank(np.array([(Px.T @ m @ Px).reshape(-1) for m in bil]), tol=1e-8)
    P('      mass term on irrep %s %s: multiplicity %d' % (x, sl[x], r))

cdual = [-g.conj().T for g in src]  # psi^dag B phi invariant <=> B in Hom_L(target, conj-dual of source)
Bs = np.array(hom_iso(tgt, cdual))
P('X5 invariant sesquilinear pairings conj(source) x target: complex dim %d ; invariance residual %.1e' %
  (len(Bs), max(np.abs(src[g].conj().T @ B + B @ tgt[g]).max() for B in Bs for g in range(6))))
conjmap = {}
for x in 'abcd':
    for t in 'pqrs':
        r = np.linalg.matrix_rank(np.array([(Ps[sl[x]].conj().T @ B @ Pt[tl[t]]).reshape(-1) for B in Bs]), tol=1e-8)
        if r: conjmap[x] = t
P('   which target irrep pairs with the conjugate of which source irrep:', conjmap)

np.savez(os.path.join(here, 'data_s2b.npz'), E=E, enames=np.array(enames), gam1=gam1, c0=c0, Bs=Bs, w=w,
         src=np.array(src), tgt=np.array(tgt), Lvec=np.array(Lvec), bil=np.array(bil),
         Ps=np.array([Ps[sl[x]] for x in 'abcd']), Pt=np.array([Pt[tl[t]] for t in 'pqrs']), PA=PA, PB=PB)
out.close()
