"""P0.2: structure of tr M^4 on the decuplet and on Sym^2(C^8).

(1) Isotypic decomposition of Sym^2(W10) (W10 = decuplet) by the Casimirs of su(4) and su(2)_R; check that
    tr M^4(H) = sum_R k_R(g) ||P_R(H (x) H)||^2 with k_R = 4(x w4 + y w2)^2 + 4 x^2 w4 + 2 y^2 w2,
    x = g4^2, y = gR^2, w = (C2(R) - 2 C2(W))/2, on random H and several couplings.
(2) The same for the sextet and the cross sector (full Sym^2(C^8)).
(3) Exact counterexample family: S-invertible decuplet vs D5.
(4) Multi-start maxima of tr M^4 over a grid of t = gR^2/g4^2 on the decuplet and on Sym^2(C^8).
"""
import sys, json, time
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
sys.stdout.reconfigure(encoding='utf-8')
from pscore import *

rng = np.random.default_rng(20261105)
B10 = sym_basis('10'); B6 = sym_basis('6'); Ball = sym_basis('all')

def rep_matrices(basis):
    """rho_A on the span of basis: (rho_A)_{kl} = <B_k, T_A . B_l>."""
    N = len(basis); flat = basis.reshape(N, -1)
    R = np.zeros((18, N, N), complex)
    for A in range(18):
        img = np.array([(GENS[A] @ b + b @ GENS[A].T).reshape(-1) for b in basis])
        R[A] = flat.conj() @ img.T
    return R

def sym2_basis(N):
    """orthonormal basis of Sym^2(C^N) inside C^N (x) C^N, as N^2 x d matrix."""
    cols = []
    for i in range(N):
        for j in range(i, N):
            v = np.zeros((N, N))
            if i == j: v[i, i] = 1.0
            else: v[i, j] = v[j, i] = 1 / np.sqrt(2)
            cols.append(v.reshape(-1))
    return np.array(cols).T

out = {}
# ---------------- (1) decuplet ----------------
R10 = rep_matrices(B10)
N = 30
S = sym2_basis(N)                 # 900 x 465
def two_body(R, f):
    I = np.eye(R.shape[1])
    ops = [np.kron(R[A], I) + np.kron(I, R[A]) for A in range(18) if FACTOR[A] == f]
    return sum(o @ o for o in ops)
C4 = S.conj().T @ two_body(R10, 0) @ S
C2 = S.conj().T @ two_body(R10, 1) @ S
# joint diagonalisation: C4 + pi*C2 has distinct eigenvalues on the irreps
Mix = C4 + np.pi * C2
w, V = np.linalg.eigh(Mix)
labels = {}
for lam, v in zip(w, V.T):
    c4 = np.real(v.conj() @ C4 @ v); c2 = np.real(v.conj() @ C2 @ v)
    key = (round(c4, 6), round(c2, 6))
    labels.setdefault(key, []).append(v)
print('Sym^2(W10) isotypic components (C2_su4, C2_su2): dim')
names = {(12.0, 6.0): '(35,5)', (12.0, 0.0): '(35,1)', (6.0, 6.0): "(20',5)", (6.0, 0.0): "(20',1)", (8.0, 2.0): '(45,3)'}
proj = {}
for key, vs in sorted(labels.items()):
    nm = names.get(key, str(key)); proj[nm] = np.array(vs).T
    print(f'  {nm:8s} C2 = {key}: dim {len(vs)}')
C2W = {'su4': 4.5, 'su2': 2.0}
cas = {'(35,5)': (12, 6), '(35,1)': (12, 0), "(20',5)": (6, 6), "(20',1)": (6, 0), '(45,3)': (8, 2)}
def kR_formula(nm, x, y, CW4=Fr(9, 2), CW2=Fr(2), CW4b=None, CW2b=None):
    c4, c2 = cas[nm]
    CW4b = CW4 if CW4b is None else CW4b; CW2b = CW2 if CW2b is None else CW2b
    w4 = (Fr(c4) - CW4 - CW4b) / 2; w2 = (Fr(c2) - CW2 - CW2b) / 2
    return 4 * (x * w4 + y * w2)**2 + 4 * x * x * w4 + 2 * y * y * w2

def components(H, basis, projs, Smat):
    z = basis.reshape(len(basis), -1).conj() @ H.reshape(-1)
    zz = Smat.conj().T @ np.kron(z, z)
    return {nm: float(np.linalg.norm(P.conj().T @ zz)**2) for nm, P in projs.items()}

# exact k_R as polynomials (coefficients of x^2, xy, y^2)
from sympy import symbols, expand, Rational, Poly
X, Y = symbols('x y')
kpoly = {}
for nm in cas:
    c4, c2 = cas[nm]
    w4 = Rational(c4 - 9, 2); w2 = Rational(c2 - 4, 2)
    kpoly[nm] = expand(4 * (X * w4 + Y * w2)**2 + 4 * X**2 * w4 + 2 * Y**2 * w2)
    print(f'  k_{nm} = {kpoly[nm]}')
out['k_R_decuplet'] = {nm: str(p) for nm, p in kpoly.items()}

maxerr = 0
for trial in range(20):
    z = rng.normal(size=30) + 1j * rng.normal(size=30)
    H = np.tensordot(z, B10, axes=1); H /= np.linalg.norm(H)
    p = components(H, B10, proj, S)
    for (g4, gR) in [(1, 1), (0.7, 1.3), (1.2, 0.5)]:
        x, y = g4**2, gR**2
        pred = sum(float(kpoly[nm].subs({X: x, Y: y})) * p[nm] for nm in p)
        _, tm4 = trM2_trM4(H, g4, gR)
        maxerr = max(maxerr, abs(pred - tm4))
print(f'(1) decuplet decomposition check on 20 random H x 3 couplings: max |pred - trM4| = {maxerr:.2e}')
out['decuplet_decomposition_maxerr'] = maxerr

# ---------------- (2) full Sym^2(C^8): sextet sector and cross sector ----------------
# For H = H10 + H6: trM4 = Q10(H10) + 6 x^2 |H10|^2 |H6|^2 + Q6(H6), Q6 = 3x^2 |P20'(H6 H6)|^2 + 15 x^2 |P1(H6 H6)|^2
R6 = rep_matrices(B6)
S6 = sym2_basis(6)
C4s = S6.conj().T @ two_body(R6, 0) @ S6
w6, V6 = np.linalg.eigh(C4s)
proj6 = {"(20',1)": V6[:, np.abs(w6 - 6) < 1e-6], '(1,1)': V6[:, np.abs(w6) < 1e-6]}
print('Sym^2(W6): dims', {k: v.shape[1] for k, v in proj6.items()})
maxerr2 = 0
for trial in range(20):
    z10 = rng.normal(size=30) + 1j * rng.normal(size=30); z6 = rng.normal(size=6) + 1j * rng.normal(size=6)
    H10 = np.tensordot(z10, B10, axes=1); H6 = np.tensordot(z6, B6, axes=1)
    a = rng.uniform(0.1, 1.0)
    H10 *= np.sqrt(a) / np.linalg.norm(H10); H6 *= np.sqrt(1 - a) / np.linalg.norm(H6)
    H = H10 + H6
    for (g4, gR) in [(1, 1), (0.7, 1.3), (1.2, 0.5)]:
        x, y = g4**2, gR**2
        p10 = components(H10, B10, proj, S)
        Q10 = sum(float(kpoly[nm].subs({X: x, Y: y})) * p10[nm] for nm in p10)
        p6 = components(H6, B6, proj6, S6)
        Q6 = 3 * x * x * p6["(20',1)"] + 15 * x * x * p6['(1,1)']
        pred = Q10 + 6 * x * x * np.linalg.norm(H10)**2 * np.linalg.norm(H6)**2 + Q6
        _, tm4 = trM2_trM4(H, g4, gR)
        maxerr2 = max(maxerr2, abs(pred - tm4))
print(f'(2) full-space decomposition check: max |pred - trM4| = {maxerr2:.2e}')
out['full_decomposition_maxerr'] = maxerr2

# ---------------- (3) exact competitor values ----------------
def unit(H): return H / np.linalg.norm(H)
c3 = np.zeros(4); c3[3] = 1
Sinv = unit(np.kron(np.outer(c3, c3), np.eye(2)))
D5 = unit(np.outer(e8(3, 0), e8(3, 0)))
for (g4, gR) in [(1, 1), (1, 2.4), (1, np.sqrt(6)), (1, 2.5), (1, 3)]:
    print(f'(3) g4={g4}, gR={gR:.4f} (t={gR**2/g4**2:.3f}): trM4 D5 = {trM2_trM4(D5,g4,gR)[1]:.6f} '
          f'(15x^2+12xy+6y^2 = {15*g4**4+12*g4**2*gR**2+6*gR**4:.6f}), S-inv = {trM2_trM4(Sinv,g4,gR)[1]:.6f} '
          f'(15x^2+8y^2 = {15*g4**4+8*gR**4:.6f})')
json.dump(out, open('p02_output_part1.json', 'w'), indent=1)
print('written p02_output_part1.json')
