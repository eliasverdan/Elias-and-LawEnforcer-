"""Referee check r2: Lorentz-invariant k-forms on V = Sym^2(R^{1,3}), their P and T parities, and the composite list.

Independent of snc_checks.py. Methods:
  (1) finite proper-orthochronous Lorentz transformations acting on Lambda^k V through minors; common fixed space;
  (2) an independent count by the Weyl integration formula on the compact form SO(4) (unitary trick);
  (3) P = diag(1,-1,-1,-1) and T = diag(-1,1,1,1) on V, and their eigenvalues on each invariant space;
  (4) decomposability of the invariant forms (rank of the contraction map);
  (5) composites of sigma that are Lorentz scalars but are NOT images Lambda^k sigma(omega) of fixed invariant forms:
      T ^ Phi T (in Lambda^2 E = 45), T ^ Phi T ^ Phi^2 T and i_T Omega_4 (in Lambda^3 E = 120);
  (6) PS-invariant 4-, 5- and 6-forms on E = R^6 + R^4.
"""
import math, itertools
from pathlib import Path
import numpy as np
import scipy.linalg as sla

OUT = Path(__file__).resolve().parent / 'r2_kforms_composites_output.txt'
log = []
def p(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); log.append(s)
rng = np.random.default_rng(77002)
eta = np.diag([1., -1., -1., -1.])
Vb = []
for a in range(4):
    for b in range(a, 4):
        E = np.zeros((4, 4))
        if a == b: E[a, a] = 1.0
        else: E[a, b] = E[b, a] = 1/math.sqrt(2)
        Vb.append(E)
def vc(h): return np.array([np.sum(E*h) for E in Vb])
def rho(L):
    return np.array([vc(L.T@E@L) for E in Vb]).T
lor_gens = []
for (i, j) in ((1, 2), (1, 3), (2, 3)):
    X = np.zeros((4, 4)); X[i, j] = 1; X[j, i] = -1; lor_gens.append(X)
for i in (1, 2, 3):
    X = np.zeros((4, 4)); X[0, i] = 1; X[i, 0] = 1; lor_gens.append(X)
def rand_lorentz(scale=0.7):
    X = sum(rng.normal()*x for x in lor_gens)*scale
    L = sla.expm(X); assert abs(L.T@eta@L - eta).max() < 1e-9; return L
def wedge(M, k):
    idx = list(itertools.combinations(range(M.shape[0]), k))
    W = np.empty((len(idx), len(idx)))
    for a, I in enumerate(idx):
        for b, Jx in enumerate(idx):
            W[a, b] = np.linalg.det(M[np.ix_(I, Jx)])
    return W, idx

# (1) invariant k-forms on V (multivectors; V ~ V* for the counts, and rho(P) is diagonal +-1 in this basis)
Ls = [rho(rand_lorentz()) for _ in range(3)]
Pm, Tm = rho(np.diag([1., -1, -1, -1])), rho(np.diag([-1., 1, 1, 1]))
p(f'(3) rho(P) == rho(T) on V exactly: {np.array_equal(Pm, Tm)}; rho(P) eigenvalues: '
  f'{sorted(np.round(np.linalg.eigvals(Pm).real).astype(int).tolist())}')
inv_spaces = {}
counts = {}
for k in range(0, 11):
    if k == 0:
        counts[0] = 1; continue
    Ws = [wedge(L, k)[0] for L in Ls]
    stack = np.vstack([W - np.eye(W.shape[0]) for W in Ws])
    # absolute tolerance: for k = 10 the stacked matrix is 3 x 1 with entries ~1e-15 (det rho(L) = 1), and a
    # relative rcond would wrongly call that rank 1
    u_, s_, vt_ = np.linalg.svd(stack)
    r_ = int((s_ > 1e-8*max(1.0, s_[0] if len(s_) else 0)).sum())
    ns = vt_[r_:].T
    counts[k] = ns.shape[1]
    inv_spaces[k] = ns
    par = ''
    if ns.shape[1]:
        WP = wedge(Pm, k)[0]
        # P restricted to the invariant space (it preserves it: P normalises the identity component)
        Pr = np.linalg.lstsq(ns, WP@ns, rcond=None)[0]
        par = f'; P (= T) eigenvalues on it: {sorted(np.round(np.linalg.eigvals(Pr).real, 6).tolist())}'
    p(f'(1) k = {k:2d}: invariant k-vectors {counts[k]}{par}')
p(f'(1) list: {counts}  (claim: 1,1,0,0,1,2,1,0,0,1,1)')

# (2) Weyl integration over the maximal torus of SO(4) on Sym^2(C^4)
Ngrid = 64
th = 2*np.pi*np.arange(Ngrid)/Ngrid
T1, T2 = np.meshgrid(th, th, indexing='ij')
z = [np.exp(1j*T1), np.exp(-1j*T1), np.exp(1j*T2), np.exp(-1j*T2)]
eig = []
for a in range(4):
    for b in range(a, 4):
        eig.append(z[a]*z[b])
dens = np.abs(np.exp(1j*(T1-T2)) - 1)**2*np.abs(np.exp(1j*(T1+T2)) - 1)**2/4   # |Delta|^2 / |W|, |W| = 4
def esym(vals, k):
    # elementary symmetric polynomial e_k of a list of arrays
    e = [np.ones_like(vals[0])] + [np.zeros_like(vals[0]) for _ in range(len(vals))]
    for v in vals:
        for j in range(len(vals), 0, -1):
            e[j] = e[j] + v*e[j-1]
    return e[k]
wcount = {k: float(np.real(np.mean(esym(eig, k)*dens))) for k in range(11)}
p(f'(2) Weyl-integration counts (SO(4), compact form of so(1,3)_C): ' + ', '.join(f'{k}:{v:.6f}' for k, v in wcount.items()))

# (4) decomposability: a k-vector w is decomposable iff the span of its contractions with all (k-1)-covectors has dim k
def contraction_rank(wvec, k):
    idx = list(itertools.combinations(range(10), k)); pos = {I: c for c, I in enumerate(idx)}
    vecs = []
    for Jm in itertools.combinations(range(10), k-1):
        v = np.zeros(10)
        for i in range(10):
            if i in Jm: continue
            I = tuple(sorted(Jm + (i,)))
            sgn = (-1)**sum(1 for j in Jm if j > i)
            v[i] += sgn*wvec[pos[I]]
        vecs.append(v)
    return np.linalg.matrix_rank(np.array(vecs), tol=1e-8)
for k in (4, 5, 6):
    ns = inv_spaces[k]
    ranks = []
    for ang in np.linspace(0, np.pi, 7 if ns.shape[1] > 1 else 1, endpoint=False):
        wv = ns[:, 0]*math.cos(ang) + (ns[:, 1]*math.sin(ang) if ns.shape[1] > 1 else 0)
        ranks.append(int(contraction_rank(wv, k)))
    p(f'(4) k = {k}: contraction ranks of invariant k-vectors {ranks} (decomposable iff = {k})')

# (5) composites. DeWitt G at lambda = -1/2 in these coordinates; sigma random
lam = -0.5
G = np.array([[np.trace(eta@h@eta@k) + lam*np.trace(eta@h)*np.trace(eta@k) for k in Vb] for h in Vb])
Gi = np.linalg.inv(G)
g = vc(eta)
sig = rng.normal(size=(10, 10))
def composites(s):
    Phi = s@Gi@s.T; T = s@g
    PT, P2T = Phi@T, Phi@Phi@T
    C45 = np.outer(T, PT) - np.outer(PT, T)
    C120 = np.einsum('i,j,k->ijk', T, PT, P2T)
    C120 = sum(np.sign(np.linalg.det(np.eye(3)[list(pm)]))*C120.transpose(pm) for pm in itertools.permutations(range(3)))
    # Omega_4 = Lambda^4 sigma (omega_4); i_T Omega_4 contracted with delta
    W4, idx4 = wedge(s, 4)
    Om = W4 @ inv_spaces[4][:, 0]
    Om_full = np.zeros((10,)*4)
    for c, I in enumerate(idx4):
        for pm in itertools.permutations(range(4)):
            Om_full[tuple(I[q] for q in pm)] = np.sign(np.linalg.det(np.eye(4)[list(pm)]))*Om[c]
    iT = np.einsum('abcd,d->abc', Om_full, T)
    # the 'linear' check: the contraction with Phi^-1 T corresponds to i_{G g} omega_4 = 0 on V
    iPT = np.einsum('abcd,d->abc', Om_full, np.linalg.solve(Phi, T))
    return Phi, T, C45, C120, iT, iPT
Phi, T, C45, C120, iT, iPT = composites(sig)
p(f'(5) |T ^ Phi T| = {np.linalg.norm(C45):.3e} (a Lorentz-scalar composite in Lambda^2 E = 45)')
p(f'(5) |T ^ Phi T ^ Phi^2 T| = {np.linalg.norm(C120):.3e} (in Lambda^3 E = 120)')
p(f'(5) |i_T Omega_4| (delta-contraction) = {np.linalg.norm(iT):.3e} (in Lambda^3 E = 120); '
  f'|i_(Phi^-1 T) Omega_4| = {np.linalg.norm(iPT):.1e} (= i_(Gg) omega_4, must vanish: no invariant 3-forms)')
# Lorentz invariance: sigma -> sigma rho(L)
L = rand_lorentz(1.0); sL = sig@rho(L)
_, TL, C45L, C120L, iTL, _ = composites(sL)
p(f'(5) Lorentz check sigma -> sigma rho(L): |dT| {np.linalg.norm(TL-T):.1e}, |dC45| {np.linalg.norm(C45L-C45):.1e}, '
  f'|dC120| {np.linalg.norm(C120L-C120):.1e}, |d i_T Omega_4| {np.linalg.norm(iTL-iT):.1e}')
# not invariant under the full redundancy O(V,G): take M = exp(m), m in o(G) generic
w, Q = np.linalg.eigh(G); o_ = np.argsort(-w); w, Q = w[o_], Q[:, o_]
Pb = Q@np.diag(1/np.sqrt(abs(w))); Jd = np.diag(np.sign(w))
X = rng.normal(size=(10, 10)); mJ = X - Jd@X.T@Jd          # m^T J + J m = 0  <=>  m = -J m^T J
assert abs(mJ.T@Jd + Jd@mJ).max() < 1e-12
M = Pb@sla.expm(0.3*mJ)@np.linalg.inv(Pb)
assert abs(M.T@G@M - G).max() < 1e-9
_, TM, C45M, _, _, _ = composites(sig@M)
p(f'(5) generic redundancy sigma -> sigma M (M in O(V,G)): |dPhi| {np.linalg.norm((sig@M)@Gi@(sig@M).T - Phi):.1e}, '
  f'|dT| {np.linalg.norm(TM-T):.2e}, |dC45| {np.linalg.norm(C45M-C45):.2e} (physical only once T is)')
# at a PS vacuum with T_+ = 0: where do T ^ Phi T and its first variation live?
a_, b_ = 1.3, 0.7
Phi0 = np.diag([a_]*6 + [-b_]*4)
t = rng.normal(size=4); t *= math.sqrt(4*b_)/np.linalg.norm(t)
T0 = np.concatenate([np.zeros(6), t])
p(f'(5) PS vacuum, T_+ = 0: T^T Phi^-1 T = {T0@np.linalg.solve(Phi0, T0):+.6f} (-4); |T ^ Phi T| = '
  f'{np.linalg.norm(np.outer(T0, Phi0@T0) - np.outer(Phi0@T0, T0)):.1e}')
dT = rng.normal(size=10); dS = rng.normal(size=(10, 10)); dS = dS + dS.T
dC = (np.outer(dT, Phi0@T0) - np.outer(Phi0@T0, dT)) + (np.outer(T0, dS@T0) - np.outer(dS@T0, T0)) \
     + (np.outer(T0, Phi0@dT) - np.outer(Phi0@dT, T0))
p(f'(5) first variation of T ^ Phi T at the vacuum: |so(6) block| {np.linalg.norm(dC[:6, :6]):.1e}, '
  f'|so(4) block| {np.linalg.norm(dC[6:, 6:]):.2e}, |X block| {np.linalg.norm(dC[:6, 6:]):.2e}')

# (6) PS-invariant k-forms on E = R^6 + R^4 (identity component SO(6) x SO(4)), and with D (a reflection in each block)
def so_gen(i, j, N=10):
    F = np.zeros((N, N)); F[i, j] = 1; F[j, i] = -1; return F
ps = [so_gen(i, j) for i in range(6) for j in range(i+1, 6)] + [so_gen(i, j) for i in range(6, 10) for j in range(i+1, 10)]
Xps = [sla.expm(sum(rng.normal()*x for x in ps)) for _ in range(3)]
for k in (4, 5, 6):
    Ws = [wedge(Xg, k) for Xg in Xps]
    idx = Ws[0][1]
    stack = np.vstack([W - np.eye(W.shape[0]) for W, _ in Ws])
    ns = sla.null_space(stack, rcond=1e-9)
    desc = []
    for c in range(ns.shape[1]):
        v = ns[:, c]; big = [idx[i] for i in np.argsort(-abs(v))[:2]]
        desc.append(f'support {big[0]}')
    p(f'(6) PS-invariant {k}-forms on E: {ns.shape[1]} {desc}')
OUT.write_text('\n'.join(log) + '\n', encoding='utf-8')
