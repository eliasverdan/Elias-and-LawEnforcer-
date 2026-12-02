"""Check VC: feasibility only, before the protocol is frozen (no label quantity). Which field directions besides the
D5 direction n and the 16-component doublet block are sourced linearly by h^2 at the D5 vacuum (the tree exchange
that GL-H's tree_multifield_E sums): J_i = d/dr (Hessian at n) . r, at K1's couplings at m_R. Its weight per block
(R = Delta_R, L = Delta_L, P = Phi, S = Sigma) and its part outside span(n) + doublets; the overlap of that part with
the mirror direction D5_L.

Usage: py -3.11 vc_feasibility2.py    Output: stdout only.
"""
import pathlib
import sys
import time

sys.dont_write_bytecode = True
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
RIW = HERE.parents[1] / 'rg_improved_matching_ri_2026-11-23' / 'working'
sys.path.insert(0, str(RIW))
import numpy as np   # noqa: E402

t0 = time.time()
import ri_common as RC   # noqa: E402  (read-only)

S, C, hs = RC.S, RC.C, RC.hs
N = C.n; DOUB = list(hs.H.DOUB); B = S.M.B
n = np.array(S.nD5, float); n /= np.linalg.norm(n)
nL = np.array(S.sp['D5_L'], float); nL /= np.linalg.norm(nL)
r = RC.RDIR
c0, g0, fam0 = RC.couplings(0.0)
eps = 1e-4
Hp = np.tensordot(c0, np.array(B.hess(n + eps * r)), axes=1)
Hm = np.tensordot(c0, np.array(B.hess(n - eps * r)), axes=1)
J = ((Hp - Hm) / (2 * eps)) @ r
off = C.off
blocks = {'R': range(off['R'], off['L']), 'L': range(off['L'], off['P']), 'P': range(off['P'], off['S']),
          'S': range(off['S'], N)}
tot = float(J @ J)
print(f'|J|^2 {tot:.6e}; per block: ' + ', '.join(f'{k} {float(np.sum(J[list(v)] ** 2)) / tot:.4f}'
                                                  for k, v in blocks.items()), flush=True)
P = np.zeros((N, N)); P[np.ix_(DOUB, DOUB)] = np.eye(len(DOUB)); P += np.outer(n, n)
Jperp = J - P @ J
print(f'part outside span(n) + doublets: {float(Jperp @ Jperp) / tot:.6f} of |J|^2; per block: ' +
      ', '.join(f'{k} {float(np.sum(Jperp[list(v)] ** 2)) / max(float(Jperp @ Jperp), 1e-300):.4f}'
                for k, v in blocks.items()), flush=True)
if float(Jperp @ Jperp) > 0:
    u = Jperp / np.linalg.norm(Jperp)
    print(f'overlap of the outside part with D5_L: {abs(u @ nL):.6f}; with n: {abs(u @ n):.2e}', flush=True)
    nz = np.argsort(-np.abs(u))[:8]
    print('largest components of the outside part (index, value):', [(int(i), round(float(u[i]), 6)) for i in nz],
          flush=True)
print(f'n . nL {n @ nL:.2e}; nL in the doublet block {np.sum(nL[DOUB] ** 2):.2e}', flush=True)
RC.EN.restore_setting()
print(f'done {time.time() - t0:.0f} s', flush=True)
