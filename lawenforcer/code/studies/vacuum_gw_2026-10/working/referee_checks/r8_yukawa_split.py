"""Referee r8: does the running keep the Majorana Yukawa U(8)-shaped? (T2's loops use one number yM(t) for every q.)

One beta call at t = 0 (kappa_ref). For directions q: the Majorana mass matrix per unit field M(q) = sum_A q_A Y^A[8:, 8:]
and its running dM(q) = sum_A q_A beta_Y^A[8:, 8:]. If the running is U(8)-shaped, dM(q) = c M(q) with one c for
every q. Directions: D5, E, the C4 decuplet, the decuplet point 1_8, the maximally spread sextet Omega x eps, the
rank-four sextet, and random q.
Usage: python r8_yukawa_split.py
"""
import os
import sys
import pathlib
os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
HERE = pathlib.Path(__file__).resolve().parent
W = HERE.parent
sys.path.insert(0, str(W))
import gw_deps  # noqa: E402,F401
import numpy as np  # noqa: E402
import gw_common as GC  # noqa: E402
import e2e_common as EC  # noqa: E402

E = GC.setup_engine()
lam0 = E['lam_spec'] + 1.07*E['lam_X']
_, dY, dg = E['eng'].beta(lam0, E['Y0'], E['g0'])
Y0 = E['Y0']
named = EC.named_points()
e = np.eye(4)
eps = np.array([[0, 1], [-1, 0]], complex)
Om = np.outer(e[0], e[1]) - np.outer(e[1], e[0]) + np.outer(e[2], e[3]) - np.outer(e[3], e[2])
dirs = {k: EC.q_of_H(named[k]) for k in ('D5', 'E', 'C4_decuplet', 'spread', 'sextet')}
dirs['sextet_spread'] = EC.q_of_H(np.kron(Om, eps)/np.sqrt(np.real(np.trace(np.kron(Om, eps) @ np.kron(Om, eps).conj().T))))
rng = np.random.default_rng(8)
for i in range(3):
    dirs[f'random{i}'] = rng.normal(size=72)
print(f'beta of the gauge couplings at mu0: {np.round(dg, 6).tolist()}')
for k, q in dirs.items():
    M = np.tensordot(q, Y0[:72, 8:, 8:], axes=(0, 0))
    dM = np.tensordot(q, dY[:72, 8:, 8:], axes=(0, 0))
    c = float(np.real(np.vdot(M, dM))/np.real(np.vdot(M, M)))
    res = float(np.linalg.norm(dM - c*M)/np.linalg.norm(dM))
    print(f'{k:<14} 16pi^2 d ln yM/dt along q: c = {c:+.6f}; non-U(8) residual |dM - cM|/|dM| = {res:.2e}')
