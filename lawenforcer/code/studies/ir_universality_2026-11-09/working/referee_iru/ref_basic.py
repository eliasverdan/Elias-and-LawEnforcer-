"""Referee check 0: machinery. Subspaces, cN's spectrum, beta cross-check, gradient structure, timings."""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
from ref_common import Ref, A0, K16, MR, G0, Y3, FastV2
sys.stdout.reconfigure(encoding='utf-8')
t0 = time.time(); u = Ref(); print('load sec', round(time.time() - t0, 1))
print('K', u.K, 'n', u.n, '|cN|', np.linalg.norm(u.cN))
PT = u.PT
print('Pm^2 = 1:', np.abs(PT @ PT - np.eye(u.K)).max(), ' dims: E', u.QE.shape[1], 'E0', u.QE0.shape[1], ' pq block closed', u.pq_block_closed)
# parity equivariance of the scalar flow under c -> PT c, and under c -> Pm c (which is the right action?)
rng = np.random.default_rng(1); c = rng.normal(size=u.K)
for name, P in (('Pm^T', PT), ('Pm', PT.T)):
    b1 = u.beta_s(P @ c); b2 = P @ u.beta_s(c)
    print('scalar beta equivariant under c ->', name, 'c :', np.abs(b1 - b2).max() / np.abs(b2).max())
# direct check of the action on coefficients: V_c(P phi) = c.I(P phi) = c.(Pm I(phi)) = (Pm^T c).I(phi)
# need the field-space parity; test instead: I(phi) for D5_R against D5_L
IR = u.w.M.B.val(u.sp['D5_R']); IL = u.w.M.B.val(u.sp['D5_L'])
print('I(D5_L) = Pm I(D5_R):', np.abs(IL - PT.T @ IR).max(), ' I(D5_L) = Pm^T I(D5_R):', np.abs(IL - PT @ IR).max())
x = rng.normal(size=u.n); x /= np.linalg.norm(x)
# invariance of subspaces
for nm, Q in u.Q.items():
    cc = Q @ rng.normal(size=Q.shape[1]); b = u.beta_s(cc)
    print(nm, 'dim', Q.shape[1], 'flow-invariance residual', np.linalg.norm(b - Q @ (Q.T @ b)) / np.linalg.norm(b),
          ' cN inside:', np.linalg.norm(u.cN - Q @ (Q.T @ u.cN)) / np.linalg.norm(u.cN))
# full flow: are E and E0 invariant under the gauge and Yukawa terms too?
su = u.gauge_yukawa(1e16)
g, fam = u.w.unpack(su.sol(np.log(1e15)))
print('gL = gR along the flow:', g['L'] - g['R'])
for nm, Q in u.Q.items():
    cc = Q @ rng.normal(size=Q.shape[1]); b = u.beta_full(cc, g, fam)
    print(nm, 'full-flow invariance residual', np.linalg.norm(b - Q @ (Q.T @ b)) / np.linalg.norm(b))
# beta cross-check against W1.beta_c
cc = rng.normal(size=u.K)
print('beta_full vs W1.beta_c:', np.abs(u.beta_full(cc, g, fam) / K16 - u.w.beta_c(cc, g, fam)).max())
# cN: fixed ray and spectrum
b = u.beta_s(u.cN); print('beta(cN) - 272 cN residual', np.abs(b - A0 * u.cN).max())
ev = np.linalg.eigvals(np.einsum('mkl,k->ml', u.Gm, u.cN) / A0)
vals, cnt = np.unique(np.round(ev.real, 6), return_counts=True)
print('eigenvalues of Gm(cN,.)/272:', dict(zip(vals.tolist(), cnt.tolist())), 'max imag', np.abs(ev.imag).max(), ' 24/272 =', 24 / 272, '288/272 =', 288 / 272)
for nm in ('E0', 'E'):
    Q = u.Q[nm]; evq = np.linalg.eigvals(Q.T @ np.einsum('mkl,k->ml', u.Gm, u.cN) @ Q / A0)
    vals, cnt = np.unique(np.round(evq.real, 6), return_counts=True)
    print('  within', nm, dict(zip(vals.tolist(), cnt.tolist())))
# one-loop identity: beta(c).I(phi) = 1/2 Tr (V'')^2 >= 0 pointwise. Check non-negativity of the potential beta(c) on the library
for trial in range(3):
    cc = rng.normal(size=u.K); bb = u.beta_s(cc)
    print('min over library of beta(c).I(phi) for a random c:', (u.LibI @ bb).min(), ' (mean', (u.LibI @ bb).mean(), ')')
# gradient structure: is there a symmetric positive M with M.Gm totally symmetric?
K = u.K; iu = [(a, b) for a in range(K) for b in range(a, K)]
rows = []
rs = np.random.default_rng(2)
# use random projections of the antisymmetry condition: sum_k' M[m,k'] Gm[k',k,l] - M[k,k'] Gm[k',m,l] = 0
G = u.Gm
nun = len(iu); col = {p: i for i, p in enumerate(iu)}
A = np.zeros((K * K * K, nun))
# build densely but vectorised: for each unknown M[a,b]=M[b,a]
for i, (a, b_) in enumerate(iu):
    E = np.zeros((K, K)); E[a, b_] = 1; E[b_, a] = 1
    Tt = np.einsum('mp,pkl->mkl', E, G)
    A[:, i] = (Tt - Tt.transpose(1, 0, 2)).reshape(-1)
sv = np.linalg.svd(A, compute_uv=False)
print('gradient structure: smallest singular values of the symmetry system', sv[-5:], ' largest', sv[0])
_, _, Vt = np.linalg.svd(A, full_matrices=False)
nnull = int((sv < 1e-8 * sv[0]).sum()); print('null dimension', nnull)
if nnull >= 1:
    best = None
    for j in range(1, nnull + 1):
        m = Vt[-j]; M = np.zeros((K, K))
        for i, (a, b_) in enumerate(iu):
            M[a, b_] = M[b_, a] = m[i]
        e = np.linalg.eigvalsh(M)
        print('  null vector', j, 'eigenvalue range of M', e.min(), e.max())
    np.save('ref_metric_nullspace.npy', Vt[-nnull:])
# timings
cc = u.norm_c(u.cN + 0.3 * rng.normal(size=u.K) * np.linalg.norm(u.cN) / 6)
fv = FastV2(u.w, cc)
for B in (1, 64, 256):
    X = rng.normal(size=(B, u.n)); t1 = time.time()
    for _ in range(5):
        fv.val_grad(X)
    print('val_grad batch', B, 'sec per call', (time.time() - t1) / 5)
