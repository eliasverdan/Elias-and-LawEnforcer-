"""Timing probe (no result used)."""
import time, sys
import numpy as np
import tl_paths
import glc_common as G
import twoloop as TL

t0 = time.time()
m = G.Model(npts=32)
w = m.w
print('model', time.time() - t0, flush=True)
U = m.sym_basis()
print('sym basis', U.shape, flush=True)
print('cN in sym subspace:', np.linalg.norm(w.cN - U @ (U.T @ w.cN)) / np.linalg.norm(w.cN))
t1 = time.time()
V3E = G.V3Eval(w, U[:, 0])
P = m.pts[:2]
V3 = V3E.v3(P)
print('v3 eval 2 pts', time.time() - t1, V3.shape, flush=True)
t1 = time.time()
V3E = G.V3Eval(w, w.cN)
V3 = V3E.v3(P)
print('v3 eval cN 2 pts', time.time() - t1, flush=True)
# analytic norm-only check
lam = 1.0
phi = P[0]
V3a = 2 * lam * (np.einsum('ab,c->abc', np.eye(128), phi) + np.einsum('ac,b->abc', np.eye(128), phi) + np.einsum('bc,a->abc', np.eye(128), phi))
print('analytic V3 vs V3Eval(cN):', np.abs(V3a - V3[0]).max())
gA = m.gA(G.G0)
fam = G.fam0_of(0.5681, 'D')
Yf = m.Yfams(fam)
C2S, C2Sf = TL.scalar_casimir(m.gd, gA); C2F = TL.fermion_casimir(m.gd, gA)
inv = TL.yukawa_invariants(Yf, C2F, diag_only=True)
t1 = time.time()
ph13 = np.repeat(P[:1], 13, axis=0)
V2 = np.repeat(0.5 * np.einsum('xabc,xc->xab', V3[:1], P[:1]), 13, axis=0)
f, parts = TL.functional_terms(ph13, V2, None, m.gd, gA, Yf, inv, C2S, C2F, return_parts=True)
print('functional_terms nb=13 (3 families, no V3):', time.time() - t1, {k: float(v[0]) for k, v in parts.items()}, flush=True)
t1 = time.time()
f, parts = TL.functional_terms(P, 0.5 * np.einsum('xabc,xc->xab', V3, P), V3, m.gd, gA, Yf, inv, C2S, C2F, return_parts=True)
print('functional_terms nb=2 with V3:', time.time() - t1, flush=True)
t1 = time.time()
b2, dg = m.beta2(1.0 * w.cN, G.G0, fam, fit='sym')
print('beta2 sym', time.time() - t1, dg['fit_res'], flush=True)
print('Y2S diag groups', m.group_values(inv['Y2S']), 'offdiag', np.abs(inv['Y2S'] - np.diag(np.diag(inv['Y2S']))).max())
print('pq', w.pq, 'deg', w.deg[:5])
