"""Referee identity test of GL-C's two-loop functional (glc/twoloop.py) for the Pati-Salam group: SU(4) x SU(2)_L x
SU(2)_R with real scalars (4,1,2) + (1,2,2) (complex; 24 real) and Weyl fermions (4,2,1) + (4bar,1,2) per family (three
families), random symmetric quartic tensor and random symmetric complex Yukawas on family 3 (non-invariant: an algebraic
test of the functional reduction, the structure constants of su(4) in A^g, and the per-factor K7/K8 brackets), against
the referee's index form (ref_lwx_index.py).
Usage: python ref_pstoy.py > ref_pstoy_run1_output.txt"""
import sys, math, pathlib, time
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parents[1] / 'glc'))
import ref_lwx_index as R
import twoloop as TL

rng = np.random.default_rng(1106)
t0 = time.time()
G4 = R.su_gens(4); G2 = R.su_gens(2)
I2 = np.eye(2); I4 = np.eye(4)
gens = [('4', T) for T in G4] + [('L', T) for T in G2] + [('R', T) for T in G2]
factor = np.array([0] * 15 + [1] * 3 + [2] * 3)
# scalars: S = (4,1,2) complex (8 complex), P = (1,2,2) complex (4 complex: Phi[al, a] -> 2 al + a)
def scal(kind, T):
    S = np.zeros((8, 8), complex); Pm = np.zeros((4, 4), complex)
    if kind == '4':
        S = np.kron(T, I2)
    elif kind == 'R':
        S = np.kron(I4, T); Pm = -np.kron(I2, T.T)
    else:
        Pm = np.kron(T, I2)
    t = np.zeros((24, 24))
    t[:16, :16] = R.real_gen(S); t[16:, 16:] = R.real_gen(Pm)
    return t
t_s = np.array([scal(k, T) for k, T in gens])
def ferm(kind, T):
    F = np.zeros((16, 16), complex)
    if kind == '4':
        F[:8, :8] = np.kron(T, I2); F[8:, 8:] = -np.kron(T.conj(), I2)
    elif kind == 'L':
        F[:8, :8] = np.kron(I4, T)
    else:
        F[8:, 8:] = np.kron(I4, T)
    return F
tF1 = np.array([ferm(k, T) for k, T in gens])
tF3 = np.zeros((21, 48, 48), complex)
for f in range(3):
    tF3[:, 16 * f:16 * (f + 1), 16 * f:16 * (f + 1)] = tF1
M_ref = R.Model(-1j * t_s, tF3, np.array(['4'] * 15 + ['L'] * 3 + ['R'] * 3), {'4': 4.0, 'L': 2.0, 'R': 2.0})
gd = TL.GaugeData(t_s, factor, tF1, {0: 4.0, 1: 2.0, 2: 2.0}, nfam=3)
print('referee: S2S', M_ref.S2S, 'S2F', M_ref.S2F, '| GL-C: S2S', gd.S2S, 'S2F', gd.S2F, 'f-check', f'{gd.check_fstruct():.1e}', flush=True)
n = 24
lam = R.sp(rng.normal(size=(n,) * 4)) / 24
Y1 = rng.normal(size=(n, 16, 16)) + 1j * rng.normal(size=(n, 16, 16)); Y1 = 0.2 * (Y1 + np.transpose(Y1, (0, 2, 1)))
Y = np.zeros((n, 48, 48), complex); Y[:, 32:, 32:] = Y1
gA = np.array([0.57] * 15 + [0.54] * 3 + [0.50] * 3)
b1, b2, parts = M_ref.beta(lam, Y, gA, parts=True)
print(f'referee index form done ({time.time() - t0:.0f} s)', flush=True)
Yf = [np.zeros_like(Y1), np.zeros_like(Y1), Y1]
C2S, C2Sf = TL.scalar_casimir(gd, gA); C2F = TL.fermion_casimir(gd, gA)
inv = TL.yukawa_invariants(Yf, C2F)
P = rng.normal(size=(4, n))
V3 = np.einsum('abcd,xd->xabc', lam, P); V2 = 0.5 * np.einsum('xabc,xc->xab', V3, P)
_, pg = TL.functional_terms(P, V2, V3, gd, gA, Yf, inv, C2S, C2F, return_parts=True)
Q = TL.wavefunction_Q(gd, gA, inv, np.einsum('acde,bcde->ab', lam, lam) / 6, C2S, C2Sf)
pg['wf'] = np.einsum('xa,xa->x', P @ Q.T, np.einsum('abcd,xb,xc,xd->xa', lam, P, P, P) / 6)
worst = 0.0
for k_, T in parts.items():
    v = np.einsum('abcd,xa,xb,xc,xd->x', T, P, P, P, P) / 24
    d = np.abs(v - pg[k_]).max() / max(np.abs(v).max(), 1e-300)
    worst = max(worst, d)
    print(f'  {k_:8s}: size {np.abs(v).max():.3e}; GL-C functional vs referee index form {d:.1e}')
f1 = TL.one_loop_functional(P, V2, gd, gA, Yf) + np.einsum('xa,xa->x', P @ (inv['Y2S'] - 3 * C2S).T, np.einsum('abcd,xb,xc,xd->xa', lam, P, P, P) / 6)
v1 = np.einsum('abcd,xa,xb,xc,xd->x', b1, P, P, P, P) / 24
print(f'  one loop: {np.abs(v1 - f1).max() / np.abs(v1).max():.1e}')
print(f'worst {worst:.1e}; done in {time.time() - t0:.0f} s')
