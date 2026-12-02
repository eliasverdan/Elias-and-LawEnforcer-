"""Referee check rc2 (3 Nov 2026): R7 without the block-diagonal assumption.

The full algebra gl(V + R^4), 196 unknowns, acting on (h, delta u) for a dynamical timelike frame u = (1,0,0,0),
delta u^mu = -(u.k) eta^{mu nu} xi_nu. Condition: every joint gauge plane J_k = {(k (.) xi, delta u(xi))} is
mapped into itself, for 13 null and 11 off-shell covectors k. Prints the stabiliser's dimension and whether every
element is a multiple of the identity. Part 2: the derived series of that stabiliser algebra (exact) and the
largest |Im eigenvalue| over 2000 random elements (numpy, seed 1); a compact direction would show non-real
eigenvalues. Runs: run 1 (part 1 only), run 2 (parts 1-2), run 3 (docstring only changed; final).
Run: python rc2_joint_planes_full.py (sympy, numpy; no files read or written).
"""
import sympy as sp

n = 4
eta = sp.diag(-1, 1, 1, 1)
pairs = [(a, b) for a in range(n) for b in range(a, n)]
dimV = len(pairs)
D = dimV + n


def coords(S):
    return sp.Matrix([S[a, b] for (a, b) in pairs])


ks = [(1, 1, 0, 0), (1, -1, 0, 0), (1, 0, 1, 0), (1, 0, -1, 0), (1, 0, 0, 1), (1, 0, 0, -1),
      (5, 3, 4, 0), (5, 0, 3, 4), (5, 4, 0, 3), (3, 2, 2, 1), (3, 1, -2, 2), (7, 2, 3, 6), (9, 4, 4, 7),
      (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1), (2, 1, 0, 0), (2, 0, 1, 1), (1, 2, 0, 0),
      (1, 1, 1, 1), (3, 1, 2, 0), (1, 0, 2, 3), (2, 3, 1, 0)]
u = sp.Matrix([1, 0, 0, 0])
Z = sp.Matrix(D, D, sp.symbols('z0:%d' % (D * D)))
eqs = []
for kt in ks:
    k = sp.Matrix(kt)
    uk = (u.T * k)[0, 0]
    cols = []
    for i in range(n):
        xi = sp.Matrix([1 if t == i else 0 for t in range(n)])
        cols.append(sp.Matrix.vstack(coords(k * xi.T + xi * k.T), -uk * (eta.inv() * xi)))
    J = sp.Matrix.hstack(*cols)
    ann = (J.T).nullspace()
    for c in cols:
        img = Z * c
        for a in ann:
            eqs.append((a.T * img)[0, 0])
A, _ = sp.linear_eq_to_matrix(eqs, list(Z))
ns = A.nullspace()
print("rc2 dim of the stabiliser of all joint planes in gl(V + R^4):", len(ns))
mats = [sp.Matrix(D, D, list(v)) for v in ns]
print("rc2 every element a multiple of the identity:",
      all((M - (M.trace() / D) * sp.eye(D)).is_zero_matrix for M in mats))
for M in mats:
    print("rc2 basis element eigenvalues:", M.eigenvals())

# Part 2: does the stabiliser algebra contain a compact (elliptic) direction?
# (a) derived series dimensions; (b) numerical spectra of random elements: a compact direction would give
# non-real eigenvalues for generic elements of any subalgebra containing it.
import random
import numpy as np


def span_dim(ms):
    if not ms:
        return 0
    return sp.Matrix.hstack(*[m.reshape(D * D, 1) for m in ms]).rank()


def bracket_span(ms1, ms2):
    out = []
    for a in ms1:
        for b in ms2:
            c = a * b - b * a
            if not c.is_zero_matrix:
                out.append(c)
    if not out:
        return []
    M = sp.Matrix.hstack(*[m.reshape(D * D, 1) for m in out])
    basis = M.columnspace()
    return [sp.Matrix(D, D, list(v)) for v in basis]


g0 = mats
dims = [span_dim(g0)]
g = g0
for _ in range(6):
    g = bracket_span(g, g)
    dims.append(len(g))
    if not g:
        break
print("rc2 derived series dimensions:", dims)
random.seed(1)
fm = [np.array(M.tolist(), dtype=float) for M in mats]
maximag = 0.0
for _ in range(2000):
    cs = [random.uniform(-1, 1) for _ in fm]
    X = sum(c * M for c, M in zip(cs, fm))
    ev = np.linalg.eigvals(X)
    maximag = max(maximag, float(np.max(np.abs(ev.imag))))
print("rc2 max |Im eigenvalue| over 2000 random elements:", maximag)
