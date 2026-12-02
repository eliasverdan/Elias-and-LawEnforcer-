"""Second method for the scalar-loop and gauge-box parts of the quartic beta functional (W1 step 2-3).
On the Delta_R subsystem (60 real fields): build the explicit quartic tensor lambda_abcd = d^4 V of a random
combination of the five Delta_R invariants, and compare
   (1/24) [Lambda2_abcd + 3 A_abcd] phi^a phi^b phi^c phi^d     (record's refereed pl_common.lam2 and gauge_box)
with my functional engine's 1/2 tr V''^2 + 3/2 tr M_V^4 at random phi.  Also: gauge and Yukawa invariance checks,
and the claim of P0.1 / W1 step 3 that the gauge part along phi is 3/2 tr M_V(phi)^4."""
import sys, pathlib, itertools, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
from ps_model import build, check_invariance
# verbatim copies of the record's pure tensor helpers, spectral_route_2026-09/scripts/pl_common.py l.329-347
if True:
    def gauge_box(Rlists, couplings):
        G = np.array([g * R for (Rs, g) in zip(Rlists, couplings) for R in Rs])
        M = np.einsum('Aab,Bbc->ABac', G, G)
        K = M + np.transpose(M, (1, 0, 2, 3))
        A = (np.einsum('ABab,ABcd->abcd', K, K, optimize=True) + np.einsum('ABac,ABbd->abcd', K, K, optimize=True)
             + np.einsum('ABad,ABbc->abcd', K, K, optimize=True))
        return 3.0 * A
    def lam2(L):
        return (np.einsum('abef,efcd->abcd', L, L, optimize=True) + np.einsum('acef,efbd->abcd', L, L, optimize=True)
                + np.einsum('adef,efbc->abcd', L, L, optimize=True))
    print("using verbatim copies of the record's pl_common.lam2 and gauge_box")

M = build()
C = M.C
print('invariance of the 37 basis elements under finite gauge rotations: worst rel. change', f'{check_invariance(M):.1e}')
# Yukawa gauge invariance: M(t_A phi) = -i (G^T M + M G)
rng = np.random.default_rng(9)
phi = rng.normal(size=C.n); worst = 0
for A in range(21):
    lab = {0: '4', 1: 'L', 2: 'R'}[C.factor[A]]
    pass
fl = [f for f, _ in M.fg]; Gl = [Gm for _, Gm in M.fg]
for A in range(21):
    G = Gl[A]   # same ordering: 15 su4, 3 L, 3 R
    for s in M.ys:
        lhs = M.ys[s](C.t[A] @ phi); rhs = -1j * (G.T @ M.ys[s](phi) + M.ys[s](phi) @ G)
        worst = max(worst, np.abs(lhs - rhs).max())
print(f'Yukawa gauge invariance M(t_A phi) = -i(G^T M + M G): worst {worst:.1e}')

# Delta_R invariants = basis elements whose slots are all R
idxR = [m for m, (slots, spec, neps, part) in enumerate(M.B.terms) if all(f == 'R' for f, cj in slots)]
print('Delta_R-only basis elements:', idxR)
sl = slice(C.off['R'], C.off['R'] + 60)
DR = C.dtensor('R')          # (60, 4,2,4,2)

def fourth_derivative(m):
    slots, spec, neps, part = M.B.terms[m]
    lhs = spec.split('->')[0].split(',')
    letters = [c for c in 'ZYXW']
    ops = []; subs = []
    for s, (f, cj) in enumerate(slots):
        ops.append(DR.conj() if cj else DR); subs.append(letters[s] + lhs[s])
    ops += [M.B.EPS] * neps; subs += lhs[len(slots):]
    E = np.einsum(','.join(subs) + '->ZYXW', *ops, optimize=True)
    E = E.real if part == 're' else E.imag
    L = np.zeros_like(E)
    for p in itertools.permutations(range(4)):
        L += np.transpose(E, p)
    return L

t0 = time.time()
coef = rng.normal(size=len(idxR))
Lt = sum(c * fourth_derivative(m) for c, m in zip(coef, idxR))
print(f'built lambda_abcd (60^4) in {time.time()-t0:.1f}s')
cfull = np.zeros(M.B.K); cfull[idxR] = coef
# check: (1/24) lambda phi^4 = V(phi)
for trial in range(2):
    p = np.zeros(C.n); p[sl] = rng.normal(size=60)
    v_t = np.einsum('abcd,a,b,c,d->', Lt, p[sl], p[sl], p[sl], p[sl]) / 24
    print(f'V from tensor {v_t:.10e}  V from basis {cfull @ M.B.val(p):.10e}')
L2 = lam2(Lt)
g4, gR = 0.83, 1.17
Rl4 = [C.t[A][sl, sl] for A in range(15)]; RlR = [C.t[A][sl, sl] for A in range(18, 21)]
A3 = gauge_box([Rl4, RlR], [g4, gR])
for trial in range(3):
    p = np.zeros(C.n); p[sl] = rng.normal(size=60); q = p[sl]
    s_t = np.einsum('abcd,a,b,c,d->', L2, q, q, q, q) / 24
    g_t = np.einsum('abcd,a,b,c,d->', A3, q, q, q, q) / 24
    Hs = M.B.hess(p); Vpp = np.tensordot(cfull, Hs, axes=1)
    s_f = 0.5 * np.sum(Vpp * Vpp)
    Mv = C.mass2(p, {0: g4, 1: 0.0, 2: gR})
    g_f = 1.5 * np.sum(Mv * Mv)
    print(f'scalar loop: tensor {s_t:.10e} functional {s_f:.10e} | gauge box: tensor {g_t:.10e} functional {g_f:.10e}')
