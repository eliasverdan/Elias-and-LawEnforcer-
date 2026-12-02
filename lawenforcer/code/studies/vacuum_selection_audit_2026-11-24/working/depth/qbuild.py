# Build the sparse fourth-derivative tensor of the quartic on the subspace of couplings reached from the norm-only start.
#   Q(c)[(i,j),(k,l)] = (1/2) d^4 V4 / dx_i dx_j dx_k dx_l,   H(x) = reshape(Q vec(x x^T)),  Q symmetric as a matrix.
# Output qdata.npz: rows, cols (union pattern, CSR-sorted), D (nnz, nsub), Qb (37, nsub).
import time, itertools, numpy as np, scipy.sparse as sp
t0 = time.time()
import dlib as D
from dlib import rge, m
NX = 128
RANGE = {'R': (0, 60), 'Rc': (0, 60), 'L': (60, 120), 'Lc': (60, 120), 'F': (120, 128), 'Fc': (120, 128)}
# ---- reachable subspace
samples = []
for (Lb, lam, pat, fm) in [(1e16, 1.0, 'D', 0.5681), (1e16, 0.01, 'H', 0.3), (2.435e18, 0.1, 'S', 0.5681), (1e17, 0.3, 'D', 0.1), (3e16, 0.003, 'H', 0.5681), (1e18, 1.0, 'S', 1e-5)]:
    fl = D.Flow(Lb, lam, D.pattern(pat, fm))
    for t in np.linspace(fl.t_bot+0.05, fl.t_top-0.02, 40):
        c = fl.c(t); samples.append(c/np.linalg.norm(c))
S = np.array(samples)
U, sv, Vt = np.linalg.svd(S, full_matrices=False)
print("singular values of sampled coupling vectors:", np.array2string(sv[:18], precision=3), flush=True)
nsub = int(np.sum(sv > 1e-8*sv[0]))
Qb = Vt[:nsub].T
print("reachable subspace dimension:", nsub, " residual max:", np.max(np.abs(S-S @ Qb @ Qb.T)), flush=True)
active = np.where(np.max(np.abs(Qb), axis=1) > 1e-12)[0]
print("basis invariants with nonzero coefficient:", len(active), flush=True)

def swap_rows(M):
    M = M.tocoo(); i = M.row//NX; j = M.row % NX
    return sp.coo_matrix((M.data, (j*NX+i, M.col)), shape=M.shape).tocsr()
def swap_cols(M):
    M = M.tocoo(); k = M.col//NX; l = M.col % NX
    return sp.coo_matrix((M.data, (M.row, l*NX+k)), shape=M.shape).tocsr()
_cache = {}
def pair_matrix(I, p, q):
    """sparse (NX*NX, Dopen) complex: rows global (i,j) for slots p,q; cols open indices (sorted letters)."""
    key = (I.letters[p], I.epsaxes[p], I.subs[p], I.letters[q], I.epsaxes[q], I.subs[q])
    if key in _cache: return _cache[key]
    sP, sQ = I.subs[p], I.subs[q]
    opn = ''.join(sorted(set(sP) ^ set(sQ)))
    a0, a1 = RANGE[I.letters[p]]; b0, b1 = RANGE[I.letters[q]]
    Bp = m.basis_var(I.letters[p], I.epsaxes[p])[a0:a1]; Bq = m.basis_var(I.letters[q], I.epsaxes[q])[b0:b1]
    out = np.einsum('I'+sP+',J'+sQ+'->IJ'+opn, Bp, Bq, optimize=True)
    out = out.reshape((a1-a0)*(b1-b0), -1)
    out[np.abs(out) < 1e-14] = 0
    M = sp.coo_matrix(out)
    i = M.row//(b1-b0)+a0; j = M.row % (b1-b0)+b0
    R = sp.coo_matrix((M.data, (i*NX+j, M.col)), shape=(NX*NX, out.shape[1])).tocsr()
    _cache[key] = (R, opn)
    return _cache[key]
Tk = {}
for k in active:
    I = rge.basis[k]; t1 = time.time()
    T = None
    for (p, q, r, t) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        Pa, oa = pair_matrix(I, p, q); Pb, ob = pair_matrix(I, r, t)
        assert oa == ob, (oa, ob)
        M1 = (Pa @ Pb.T).tocsr()
        M1 = M1.real if I.part == 're' else M1.imag
        M1 = M1.tocsr()
        Sm = M1+swap_rows(M1); Sm = Sm+swap_cols(Sm)
        Sm = Sm+Sm.T
        T = Sm if T is None else T+Sm
    T = (0.5*T).tocsr(); T.data[np.abs(T.data) < 1e-13] = 0; T.eliminate_zeros()
    Tk[k] = T
    print("invariant %2d %-40s nnz=%8d  %.1fs" % (k, I.name()[:40], T.nnz, time.time()-t1), flush=True)
    _cache.clear()
# ---- combine on the subspace: Q_j = sum_k Qb[k,j] T_k
Qs = []
for j in range(nsub):
    Qj = None
    for k in active:
        if abs(Qb[k, j]) < 1e-14: continue
        Qj = Qb[k, j]*Tk[k] if Qj is None else Qj+Qb[k, j]*Tk[k]
    Qs.append(Qj.tocoo())
keys = np.unique(np.concatenate([Q.row.astype(np.int64)*(NX*NX)+Q.col for Q in Qs]))
print("union nnz:", len(keys), flush=True)
Dm = np.zeros((len(keys), nsub))
for j, Q in enumerate(Qs):
    kk = Q.row.astype(np.int64)*(NX*NX)+Q.col
    idx = np.searchsorted(keys, kk)
    np.add.at(Dm[:, j], idx, Q.data)
rows = (keys//(NX*NX)).astype(np.int32); cols = (keys % (NX*NX)).astype(np.int32)
np.savez('qdata.npz', rows=rows, cols=cols, D=Dm, Qb=Qb)
print("saved qdata.npz  (%.0fs)" % (time.time()-t0), flush=True)
# ---- validation against the exact Hessian of the audit engine
rng = np.random.default_rng(3)
indptr = np.concatenate([[0], np.cumsum(np.bincount(rows, minlength=NX*NX))])
for trial in range(4):
    a = rng.normal(size=nsub); c = Qb @ a
    if trial == 3:
        fl = D.Flow(1e16, 1.0, D.pattern('D', 0.3)); c = fl.c(1.0); a = Qb.T @ c
        print("  flow point: |c - Qb Qb^T c|/|c| = %.2e" % (np.linalg.norm(c-Qb @ a)/np.linalg.norm(c)))
    Q = sp.csr_matrix((Dm @ a, cols, indptr), shape=(NX*NX, NX*NX))
    x = rng.normal(size=NX)
    H = (Q @ np.outer(x, x).ravel()).reshape(NX, NX)
    P = D.Pot(c, [0.5, 0.5, 0.1, 0.1, 0.1, 0.4])
    H0 = D.hess_fast(P.F, P.gE, x)
    print("trial %d: max|H_Q - H_exact| = %.2e  (max|H| = %.2e)  Q symmetric: %.1e" % (trial, np.max(np.abs(H-H0)), np.max(np.abs(H0)), abs(Q-Q.T).max()), flush=True)
print("DONE %.0fs" % (time.time()-t0))
