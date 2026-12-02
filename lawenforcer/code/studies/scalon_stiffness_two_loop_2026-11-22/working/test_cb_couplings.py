"""Computation CB, control of cb_couplings.py against the record's own Basis.hess. Writes test_cb_couplings_output.txt.

EXPECTED OUTCOME (written before the first run):
 - third_tensor agrees with exact differences of c.B.hess (H is quadratic in phi, so [H(p + e_k) - H(p - e_k)]/2 =
   T(p)[:,:,k] exactly) for 12 random columns k, at a random phi and a random c, to 1e-10 relative;
 - T is totally symmetric to 1e-12, and T(phi).phi contracted twice equals 6 V0(phi) (homogeneity) to 1e-10;
 - quartic_AA(c, A1, A2) agrees with 2 sum_k w_k tr(A1 H(u_k)) for a rank-3 A2 = sum_k w_k u_k u_k^T, to 1e-10, and
   quartic_AA(c, pp^T, pp^T) = 24 V0(p);
 - the structure constants close the algebra ([t_A, t_B] = f_ABC t_C, residual < 1e-12), with f^ACD f^BCD per factor
   proportional to the identity;
 - takagi reconstructs M = W diag(m) W^T to 1e-12, with W unitary, for the record's fermion mass matrix at a random phi
   (one family, f, y, s couplings), including exact zero modes.
RUN 1: test_cb_couplings_run1_output.txt (all pass; the '6 V0' slip noted there).
RUN 2 (after caching the einsum contraction paths in quartic_AA, 22 Nov): EXPECTED OUTCOME (written before it): the same
 numbers as run 1 to rounding, and quartic_AA faster.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cb_couplings as CB   # noqa: E402

G = CB.G
out = []


def log(s):
    print(s, flush=True); out.append(s)


t0 = time.time()
hs = G.HS(); S = hs.S; B = S.M.B
cp = CB.Couplings(hs)
rng = np.random.default_rng(20261122)
c = rng.normal(size=B.K)
phi = rng.normal(size=cp.n); phi /= np.linalg.norm(phi)
log(f'K = {B.K} basis terms, n = {cp.n}; setup {time.time() - t0:.1f} s')

t1 = time.time()
T = cp.third_tensor(c, phi)
log(f'third_tensor: {time.time() - t1:.1f} s; max |T| {np.abs(T).max():.3e}')
ks = rng.choice(cp.n, size=12, replace=False)
worst = 0.0
for k in ks:
    e = np.zeros(cp.n); e[k] = 1.0
    Hp = np.tensordot(c, np.array(B.hess(phi + e)), axes=1); Hm = np.tensordot(c, np.array(B.hess(phi - e)), axes=1)
    col = 0.5 * (Hp - Hm)
    worst = max(worst, float(np.abs(col - T[:, :, k]).max() / max(np.abs(col).max(), 1e-300)))
log(f'  T vs Hessian differences (12 columns): max rel {worst:.2e} (pass < 1e-10: {worst < 1e-10})')
sym = max(float(np.abs(T - T.transpose(1, 0, 2)).max()), float(np.abs(T - T.transpose(0, 2, 1)).max()),
          float(np.abs(T - T.transpose(2, 1, 0)).max())) / np.abs(T).max()
log(f'  symmetry residual {sym:.2e} (pass < 1e-12: {sym < 1e-12})')
V0 = float(c @ B.val(phi))
hom = float(np.einsum('abk,a,b,k->', T, phi, phi, phi))
log(f'  T.phi.phi.phi = {hom:.12e} vs 6 V0 = {6 * V0:.12e}: rel {abs(hom - 6 * V0) / abs(6 * V0):.2e}')

t1 = time.time()
U = np.linalg.qr(rng.normal(size=(cp.n, 3)))[0]; w = rng.normal(size=3)
A2 = (U * w) @ U.T
X = rng.normal(size=(cp.n, cp.n)); A1 = 0.5 * (X + X.T)
q = cp.quartic_AA(c, A1, A2)
ref = 0.0
for kk in range(3):
    Hu = np.tensordot(c, np.array(B.hess(U[:, kk])), axes=1)
    ref += 2 * w[kk] * float(np.trace(A1 @ Hu))
log(f'quartic_AA: {time.time() - t1:.1f} s; {q:.12e} vs reference {ref:.12e}: rel {abs(q - ref) / abs(ref):.2e}')
P = np.outer(phi, phi)
q2 = cp.quartic_AA(c, P, P)
log(f'  quartic_AA(pp, pp) = {q2:.12e} vs 24 V0 = {24 * V0:.12e}: rel {abs(q2 - 24 * V0) / abs(24 * V0):.2e}')

t = cp.t; f = cp.f
res = 0.0
for A in range(cp.NA):
    for Bb in range(cp.NA):
        com = t[A] @ t[Bb] - t[Bb] @ t[A]
        res = max(res, float(np.abs(com - np.einsum('c,cij->ij', f[A, Bb], t)).max()))
log(f'structure constants: closure residual {res:.2e}')
for fac_ in (0, 1, 2):
    idx = np.where(cp.fac == fac_)[0]
    Cmat = np.einsum('acd,bcd->ab', f[np.ix_(idx, idx, idx)], f[np.ix_(idx, idx, idx)])
    log(f'  factor {fac_}: f f diag {np.diag(Cmat).min():.6f}..{np.diag(Cmat).max():.6f}, off-diag max '
        f'{np.abs(Cmat - np.diag(np.diag(Cmat))).max():.2e}; cross-factor f max '
        f'{np.abs(f[np.ix_(idx, [i for i in range(cp.NA) if i not in idx], range(cp.NA))]).max():.2e}')

fam = {'f': 0.3, 'y': 0.7, 's': 0.4}
M = sum(fam[k] * S.M.ys[k](phi) for k in ('f', 'y', 's'))
m, W = cp.takagi(M)
rec = W @ np.diag(m) @ W.T
log(f'takagi (generic): recon {np.abs(rec - M).max():.2e}, unitarity {np.abs(W.conj().T @ W - np.eye(16)).max():.2e}, '
    f'masses {np.array2string(m, precision=4)}')
fam0 = {'f': 0.0, 'y': 0.7, 's': 0.0}
M0 = sum(fam0[k] * S.M.ys[k](phi) for k in ('f', 'y', 's'))
m0, W0 = cp.takagi(M0)
rec0 = W0 @ np.diag(m0) @ W0.T
log(f'takagi (Dirac only, zero modes): recon {np.abs(rec0 - M0).max():.2e}, unitarity '
    f'{np.abs(W0.conj().T @ W0 - np.eye(16)).max():.2e}, masses {np.array2string(m0, precision=4)}')
log(f'total {time.time() - t0:.1f} s')
(HERE / 'test_cb_couplings_run2_output.txt').write_text('\n'.join(out) + '\n', encoding='utf-8', newline='\n')
