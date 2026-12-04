"""Referee check r1: the C1 lemma, written independently of snc_checks.py (nothing imported from it).

Claims tested (NOTE.md section 2 C1):
  L-a  The O(V,G)-invariant symmetric bilinear forms on gl(V) (conjugation action A -> M^-1 A M) form a 3-dim space,
       spanned by tr(AB), trA trB, tr(G^-1 A^T G B).
  L-b  Transported through sigma (A = sigma^-1 F sigma, F in so(10)), they give tr(F F'), 0, tr(F^T Phi^-1 F' Phi).
  L-c  At every PS vacuum Phi0 = diag(a 1_p, -b 1_q), both nonzero transported forms give f_p = f_q (c' = 0), at every
       lambda (sector (6,4) for lambda < -1/4, (7,3) above).
  L-d  The subtlety the note does not discuss: the transported form only ever sees A in the union Y of the subspaces
       sigma^-1 so(10) sigma.  Invariance is only required there.  Count the quadratic forms on sl(V) whose restriction
       to Y is redundancy-invariant (expected 2: tr(AB) and tr(A^dag B); trA trB vanishes on Y).
Independent choices: a sqrt(2)-orthonormal basis of V = Sym^2(R^4); a basis of V in which G = diag(1_6, -1_4); the
full sparse null-space count over all 45 generators; a Casimir decomposition; finite group elements in all four
components of O(6,4).
"""
import math, itertools, time
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla

OUT = Path(__file__).resolve().parent / 'r1_c1_lemma_output.txt'
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)

rng = np.random.default_rng(77001)
eta = np.diag([1., -1., -1., -1.])
# --- V = Sym^2 R^4 with a sqrt(2)-orthonormal basis (Frobenius)
Vb = []
for a in range(4):
    for b in range(a, 4):
        E = np.zeros((4, 4))
        if a == b: E[a, a] = 1.0
        else: E[a, b] = E[b, a] = 1/math.sqrt(2)
        Vb.append(E)
def vcoord(h):  # Frobenius-orthonormal coordinates
    return np.array([np.sum(E*h) for E in Vb])
def DeWitt(lam):
    G = np.zeros((10, 10))
    for i, h in enumerate(Vb):
        for j, k in enumerate(Vb):
            G[i, j] = np.trace(eta@h@eta@k) + lam*np.trace(eta@h)*np.trace(eta@k)
    return G
def inertia(S, tol=1e-9):
    w = np.linalg.eigvalsh((S+S.T)/2); return int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum())

lam = -0.5
G = DeWitt(lam)
p(f'[setup] lambda = {lam}: inertia(G) = {inertia(G)}; G(g,g) = {vcoord(eta)@G@vcoord(eta):+.6f} (4(1+4 lambda) = {4*(1+4*lam):+.1f})')
# basis change y = P^-1 x with P^T G P = J
w, Q = np.linalg.eigh(G); order = np.argsort(-w); w, Q = w[order], Q[:, order]
P = Q @ np.diag(1/np.sqrt(abs(w))); Pinv = np.linalg.inv(P)
J = np.diag(np.sign(w))
p(f'[setup] P^T G P = J: residual {abs(P.T@G@P - J).max():.1e}; J = diag{tuple(int(x) for x in np.diag(J))}')
n = 10
# o(J) basis: m_ij = E_ij - J_ii J_jj E_ji
gens = []
for i in range(n):
    for j in range(i+1, n):
        m = np.zeros((n, n)); m[i, j] = 1; m[j, i] = -J[i, i]*J[j, j]; gens.append(m)
assert all(abs(m.T@J + J@m).max() < 1e-14 for m in gens)
p(f'[setup] dim o(V,G) = {len(gens)}')

# --- L-a(i): full sparse null-space count of invariant symmetric bilinear forms on gl(V)
def ad_matrix(m):   # R_m vec(A) = vec(A m - m A), vec row-major index k*n + l
    R = np.zeros((n*n, n*n))
    for k in range(n):
        for l in range(n):
            A = np.zeros((n, n)); A[k, l] = 1
            R[:, k*n+l] = (A@m - m@A).ravel()
    return R
sym_idx = [(i, j) for i in range(n*n) for j in range(i, n*n)]
NS = len(sym_idx)
t0 = time.time()
# symmetric parametrisation S: k (NS) -> vec(K) (row-major, 10000)
srow, scol = [], []
for c, (i, j) in enumerate(sym_idx):
    srow.append(i*n*n + j); scol.append(c)
    if i != j:
        srow.append(j*n*n + i); scol.append(c)
S = sp.csr_matrix((np.ones(len(srow)), (srow, scol)), shape=((n*n)**2, NS))
I100 = sp.identity(n*n, format='csr')
blocks_N = []
for m in gens:
    Rt = sp.csr_matrix(ad_matrix(m).T)
    L = sp.kron(Rt, I100, format='csr') + sp.kron(I100, Rt, format='csr')   # vec(R^T K + K R), row-major
    blocks_N.append(L @ S)
Nmat = sp.vstack(blocks_N).tocsr()
p(f'[L-a] invariance system: {Nmat.shape[0]} equations x {NS} unknowns (symmetric K on gl(V)), nnz {Nmat.nnz}, built in {time.time()-t0:.0f} s')
NtN = (Nmat.T @ Nmat).toarray()
ev = np.linalg.eigvalsh(NtN)
p(f'[L-a] smallest eigenvalues of N^T N: {np.array2string(ev[:6], precision=3)}')
nnull = int((ev < 1e-9*ev[-1]).sum())
p(f'[L-a] dimension of the space of invariant symmetric bilinear forms on gl(V): {nnull}  (claim: 3)')
# the three named forms, in y-coordinates (G -> J): tr(AB), trA trB, tr(J^-1 A^T J B)
def form_matrix(f):
    K = np.zeros((n*n, n*n))
    basis = []
    for k in range(n*n):
        A = np.zeros(n*n); A[k] = 1; basis.append(A.reshape(n, n))
    for a_ in range(n*n):
        for b_ in range(n*n):
            K[a_, b_] = f(basis[a_], basis[b_])
    return (K + K.T)/2
Jinv = np.linalg.inv(J)
named = {'tr(AB)': lambda A, B: np.trace(A@B), 'trA trB': lambda A, B: np.trace(A)*np.trace(B),
         'tr(G^-1 A^T G B)': lambda A, B: np.trace(Jinv@A.T@J@B)}
Ks = {k: form_matrix(f) for k, f in named.items()}
for k, K in Ks.items():
    p(f'[L-a] {k:18s}: |N vec| = {np.linalg.norm(Nmat@np.array([K[i, j] for (i, j) in sym_idx])):.1e}')
Mstack = np.array([[K[i, j] for (i, j) in sym_idx] for K in Ks.values()])
p(f'[L-a] rank of the three named forms = {np.linalg.matrix_rank(Mstack)}; they therefore span the invariant space')
# finite elements in the four components of O(6,4): identity component, a positive reflection, a negative reflection, both
def rand_oJ():
    x = sum(rng.normal()*m for m in gens); return sla.expm(0.4*x)
R_pos = np.eye(n); R_pos[0, 0] = -1
R_neg = np.eye(n); R_neg[n-1, n-1] = -1
for lab, Mf in (('identity component', rand_oJ()), ('x reflection(+)', rand_oJ()@R_pos),
                ('x reflection(-)', rand_oJ()@R_neg), ('x both', rand_oJ()@R_pos@R_neg)):
    assert abs(Mf.T@J@Mf - J).max() < 1e-10
    A, B = rng.normal(size=(n, n)), rng.normal(size=(n, n))
    Mi = np.linalg.inv(Mf)
    res = max(abs(f(Mi@A@Mf, Mi@B@Mf) - f(A, B)) for f in named.values())
    p(f'[L-a] finite check, {lab:20s}: max |kappa(M^-1AM, M^-1BM) - kappa(A,B)| = {res:.1e}')

# --- L-a(ii): Casimir decomposition of gl(V) and absolute irreducibility of each piece
B = np.array([[np.trace(x@y) for y in gens] for x in gens])
Binv = np.linalg.inv(B)
ads = [ad_matrix(m) for m in gens]
Cas = sum(Binv[i, j]*ads[i]@ads[j] for i in range(len(gens)) for j in range(len(gens)))
cev = np.linalg.eigvals(Cas)
vals_r = np.round(cev.real, 6)
uniq, counts = np.unique(vals_r, return_counts=True)
p(f'[L-a] Casimir eigenvalues on gl(V) (value: multiplicity): {dict(zip(uniq.tolist(), counts.tolist()))}; max |imag| {abs(cev.imag).max():.1e}')
for u in uniq:
    # eigenspace basis (real), then commutant of the restricted rep for 3 random algebra elements
    Nsp = sla.null_space(Cas - u*np.eye(n*n), rcond=1e-8)
    d = Nsp.shape[1]
    if d == 1:
        p(f'[L-a]   piece with Casimir {u:+.4f}: dim 1 (commutant 1)'); continue
    pinvN = np.linalg.pinv(Nsp)
    eqs = []
    for _ in range(3):
        X = sum(rng.normal()*a for a in ads)
        Xr = pinvN @ X @ Nsp                # restricted d x d
        eqs.append(np.kron(np.eye(d), Xr) - np.kron(Xr.T, np.eye(d)))   # vec(C Xr - Xr C) in column-major
    Ecom = np.vstack(eqs)
    s = np.linalg.svd(Ecom, compute_uv=False)
    p(f'[L-a]   piece with Casimir {u:+.4f}: dim {d}, real commutant dimension {int((s < 1e-8*s[0]).sum())} (1 = absolutely irreducible)')

# --- L-b: transport through sigma, in the ORIGINAL x-coordinates on V
Gi = np.linalg.inv(G)
sig = rng.normal(size=(10, 10))
Phi = sig@Gi@sig.T
def so10_rand():
    X = rng.normal(size=(10, 10)); return X - X.T
F1, F2 = so10_rand(), so10_rand()
A1, A2 = np.linalg.solve(sig, F1@sig), np.linalg.solve(sig, F2@sig)
p(f'[L-b] tr(A1A2) - tr(F1F2) = {np.trace(A1@A2) - np.trace(F1@F2):.1e}')
p(f'[L-b] trA1 trA2 = {np.trace(A1)*np.trace(A2):.1e}')
p(f'[L-b] tr(G^-1 A1^T G A2) - tr(F1^T Phi^-1 F2 Phi) = {np.trace(Gi@A1.T@G@A2) - np.trace(F1.T@np.linalg.solve(Phi, F2@Phi)):.1e}')
Mx = P@rand_oJ()@R_neg@Pinv                # an element of O(V,G) in x-coordinates (non-identity component)
assert abs(Mx.T@G@Mx - G).max() < 1e-9
sigM = sig@Mx
A1M, A2M = np.linalg.solve(sigM, F1@sigM), np.linalg.solve(sigM, F2@sigM)
p(f'[L-b] redundancy sigma -> sigma M: |Phi change| = {abs(sigM@Gi@sigM.T - Phi).max():.1e}; '
  f'transported DeWitt form change = {abs(np.trace(Gi@A1M.T@G@A2M) - np.trace(Gi@A1.T@G@A2)):.1e}')

# --- L-c: block coefficients at PS vacua for several lambda
def ps_sigma(lam_, a_, b_):
    G_ = DeWitt(lam_); Gi_ = np.linalg.inv(G_)
    w_, U_ = np.linalg.eigh(Gi_); o_ = np.argsort(-w_); w_, U_ = w_[o_], U_[:, o_]
    npos = int((w_ > 0).sum())
    scal = np.array([math.sqrt(a_/w_[i]) if w_[i] > 0 else math.sqrt(b_/(-w_[i])) for i in range(10)])
    s0 = np.diag(scal)@U_.T
    return G_, Gi_, s0, npos
def gen(i, j):
    F = np.zeros((10, 10)); F[i, j] = 1; F[j, i] = -1; return F
for lam_ in (-1.0, -0.5, -0.3, 0.0, 0.5):
    for (a_, b_) in ((1.3, 0.7), (1.0, 1.0), (0.4, 2.5)):
        G_, Gi_, s0, npos = ps_sigma(lam_, a_, b_)
        Phi0 = s0@Gi_@s0.T
        Phi0i = np.linalg.inv(Phi0)
        blocks = {'so(p)': [gen(i, j) for i in range(npos) for j in range(i+1, npos)],
                  'so(q)': [gen(i, j) for i in range(npos, 10) for j in range(i+1, 10)],
                  'X': [gen(i, j) for i in range(npos) for j in range(npos, 10)]}
        coef = {}
        for bl, Fs in blocks.items():
            vals_ = []
            for F in Fs:
                A = np.linalg.solve(s0, F@s0)
                vals_.append(np.trace(Gi_@A.T@G_@A)/np.trace(F.T@F))
            coef[bl] = (np.mean(vals_), np.ptp(vals_))
        cprime = (coef['so(p)'][0] - coef['so(q)'][0])/(coef['so(p)'][0] + coef['so(q)'][0])
        p(f'[L-c] lambda {lam_:+.2f} sector ({npos},{10-npos}) a,b = {a_},{b_}: transported DeWitt form f_p {coef["so(p)"][0]:+.4f}, '
          f'f_q {coef["so(q)"][0]:+.4f}, f_X {coef["X"][0]:+.4f} (-(a/b+b/a)/2 = {-(a_/b_+b_/a_)/2:+.4f}); c\' = {cprime:+.1e}')

# --- L-d: invariance required only on Y = union of sigma^-1 so(10) sigma.  Quadratic forms on sl(V).
# sl(V) basis in y-coordinates: E_kl (k != l) and E_kk - E_{k+1,k+1}
slb = []
for k in range(n):
    for l in range(n):
        if k != l:
            E = np.zeros((n, n)); E[k, l] = 1; slb.append(E)
for k in range(n-1):
    E = np.zeros((n, n)); E[k, k] = 1; E[k+1, k+1] = -1; slb.append(E)
Sb = np.array([E.ravel() for E in slb]).T          # 100 x 99
Sb_pinv = np.linalg.pinv(Sb)
d_sl = Sb.shape[1]
qidx = [(i, j) for i in range(d_sl) for j in range(i, d_sl)]
nq = len(qidx)
I_, J_ = np.array([i for i, j in qidx]), np.array([j for i, j in qidx])
def quad_row(A):
    c = Sb_pinv @ A.ravel()
    return c[I_]*c[J_]
def sample_Y():
    s = rng.normal(size=(10, 10)); F = so10_rand()
    A = Pinv @ np.linalg.solve(s, F@s) @ P          # sigma^-1 F sigma, in y-coordinates
    return A/np.linalg.norm(A)
t0 = time.time()
Nsamp = nq + 1200
rows_inv, rows_ev = [], []
for _ in range(Nsamp):
    A = sample_Y()
    Mf = rand_oJ() @ (R_neg if rng.random() < 0.5 else np.eye(n))
    MA = np.linalg.solve(Mf, A@Mf)
    rows_inv.append(quad_row(MA) - quad_row(A))
    rows_ev.append(quad_row(A))
Rinv = np.array(rows_inv); Rev = np.array(rows_ev)
s_inv = np.linalg.svd(Rinv, compute_uv=False)
s_ev = np.linalg.svd(Rev, compute_uv=False)
null_inv = int((s_inv < 1e-9*s_inv[0]).sum()) + (nq - len(s_inv) if len(s_inv) < nq else 0)
rank_ev = int((s_ev > 1e-9*s_ev[0]).sum())
p(f'[L-d] {Nsamp} samples A in Y, {nq} quadratic forms on sl(V); SVDs in {time.time()-t0:.0f} s')
p(f'[L-d] quadratic forms on sl(V) vanishing on Y: {nq - rank_ev}; forms whose restriction to Y is redundancy-invariant: '
  f'{null_inv}  (expected 0 and 2)')
p(f'[L-d] smallest singular values of the invariance system: {np.array2string(np.sort(s_inv)[:4], precision=2)}')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')
