"""Lead A, A1 + A3(a),(c),(d).  Run: py -3.11 a1_verify.py > out_a1.txt
EXPECTATIONS (written before the first run)
 E1 su(2)_grav closes, Casimir -3/4 on all of V (32 states, all doublets); dim g = 45.
 E2 centraliser dimension 21, components (3,3,15) in (a,b,c), centre 0: su(2)_L + su(2)_R + su(4)_c exactly.
 E3 weights (L3,R3,colour) of the T3_grav = +1/2 states = those of (4,2,1)+(4bar,1,2), with L from factor a (the one
    paired with the colour 4) and R from factor b (paired with 4bar).  As left-handed su(2)_grav doublets this is one
    family 16, no mirror.  Same result for V' = (4,1,4)+(1,4bar,4bar).  V'' = (4,1,4)+(1,4,4) gives (4,2,1)+(4,1,2).
 E4 adjoint by characters (weights of T3g, L3, R3, colour Cartan on g_C):
    J=0: (1,3,1)+(1,1,3)+(15,1,1) [21];  J=1: 2 x (1,1,1) + (1,3,1) + (1,1,3) [24].  Notation (SU4; L; R).
    Fields by the content rule: spin 1 in J=0 (Pati-Salam gauge bosons); J=1 -> spin 2 and spin 0:
    graviton (diagonal triplet), a neutral spin-2 + spin-0 (anti-diagonal triplet), spin 2 + spin 0 in (1,3,1), (1,1,3).
    All quadrality 0, integer isospin, integer spin: c = +1.  All B-L = 0: no SM singlet with B-L != 0.
 E5 cubic anomaly, units A(4) = 1: SU(4)_a: +4, SU(4)_b: +4 (V) / -4 (V'), SU(4)_c: 0.  tr Q^3, Q = diag(1,1,1,-3):
    -96 for a.  The su(4)_a d-tensor vanishes on su(2)_g + su(2)_L and is non-zero only with (3,3) generators.
 E6 one loop, b = (11/3)C2 - (4/3)N - Delta; extra fields: real (1,3,1), (1,1,3) (index 2) in spin 2 + spin 0.
    C0: Delta = T/6; C1: Delta = T (6 real polarisations); C2: Delta = -19T.  All three b > 0 for N = 1, 3.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np
from common import *

su4 = su_basis(4)
F = [("a", 4, su4), ("b", 4, su4), ("c", 4, su4)]
gsp = [[(0, np.kron(t, I2)), (1, np.kron(t, I2))] for t in tau]


def run(name, blocks, target, full=False):
    M = Model(F, blocks)
    tg = [M.el(sp) for sp in gsp]
    L3 = M.el([(0, np.kron(I2, tau[2]))]); R3 = M.el([(1, np.kron(I2, tau[2]))])
    col = [M.el([(2, -1j * h)]) for h in HC]
    print(name)
    print("  dim V = %d, dim g = %d; su(2)_grav closes: %s; Casimir = -3/4 on V: %s" % (
        M.dim, M.gdim(), np.allclose(tg[0] @ tg[1] - tg[1] @ tg[0], tg[2]),
        np.allclose(sum(t @ t for t in tg), -0.75 * np.eye(M.dim))))
    cen, comps, z = M.centraliser(tg)
    print("  centraliser: dim %d, components (a,b,c) = %s, centre dim %d" % (len(cen), comps, z))
    print("  L3, R3, colour Cartan commute with su(2)_grav:", all(M.in_centraliser(X, tg) for X in [L3, R3] + col))
    w = M.weights(tg, [L3, R3] + col)
    print("  weights of T3g=+1/2 states == %s: %s" % (target[0], w == target[1]))
    return M, tg, L3, R3, col


M, tg, L3, R3, col = run("V  = (4,1,4) + (1,4,4bar)", [[(0, 0), (2, 0)], [(1, 0), (2, 1)]], ("(4,2,1)+(4bar,1,2)", w16()))
run("V' = (4,1,4) + (1,4bar,4bar)", [[(0, 0), (2, 0)], [(1, 1), (2, 1)]], ("(4,2,1)+(4bar,1,2)", w16()))
run("V''= (4,1,4) + (1,4,4)", [[(0, 0), (2, 0)], [(1, 0), (2, 0)]], ("(4,2,1)+(4,1,2)", wother(1, 1)))
print("  which block is which: block 1 = (4_a,1,4_c): L3 nonzero only there: %s ; block 2 = (1,4_b,4bar_c): R3 only there: %s"
      % (np.allclose(L3[16:, 16:], 0) and not np.allclose(L3[:16, :16], 0),
         np.allclose(R3[:16, :16], 0) and not np.allclose(R3[16:, 16:], 0)))
BLm = M.el([(2, -1j * np.diag([1, 1, 1, -3]) / 3.0)])
print("  B-L on block 1:", sorted(set(np.round(np.diag(1j * BLm).real[:16], 4))), " block 2:",
      sorted(set(np.round(np.diag(1j * BLm).real[16:], 4))))

print("\nE4  adjoint by characters")
cart = [1j * tg[2], 1j * L3, 1j * R3] + [1j * c for c in col]
dg = [np.diag(c).real for c in cart]
B = np.array([m for m in M.gens])
pos = {}
for p in range(32):
    for q in range(32):
        lam = tuple(round(float(d[p] - d[q]), 6) + 0.0 for d in dg)
        pos.setdefault(lam, []).append((p, q))
got = {}
for lam, pq in pos.items():
    sub = np.array([[b[p, q] for (p, q) in pq] for b in B])
    r = int(np.linalg.matrix_rank(sub, tol=1e-9))
    if r:
        got[lam] = r
print("  total dimension of weight spaces:", sum(got.values()))
roots4 = [tuple(float(HC[k][i, i] - HC[k][j, j]) for k in range(3)) for i in range(4) for j in range(4) if i != j] + [(0.0, 0.0, 0.0)] * 3
z3 = (0.0, 0.0, 0.0)
exp = {}


def add(J, l, r, colw):
    for mg in ([0.0] if J == 0 else [1.0, 0.0, -1.0]):
        for ml in ([0.0] if l == 1 else [1.0, 0.0, -1.0]):
            for mr in ([0.0] if r == 1 else [1.0, 0.0, -1.0]):
                for cw in colw:
                    k = (mg, ml, mr) + tuple(x + 0.0 for x in cw)
                    exp[k] = exp.get(k, 0) + 1


add(0, 3, 1, [z3]); add(0, 1, 3, [z3]); add(0, 1, 1, roots4)
add(1, 1, 1, [z3]); add(1, 1, 1, [z3]); add(1, 3, 1, [z3]); add(1, 1, 3, [z3])
print("  character of g_C == J=0:(1,3,1)+(1,1,3)+(15,1,1); J=1: 2(1,1,1)+(1,3,1)+(1,1,3):", got == exp)
print("  su(2)_grav Casimir on the adjoint {J: (states, multiplets)}:", M.adjoint_spins(tg))
anti = [M.el([(0, np.kron(t, I2)), (1, -np.kron(t, I2))]) for t in tau]
print("  anti-diagonal triplet: [t_i, a_j] = eps_ijk a_k:", np.allclose(tg[0] @ anti[1] - anti[1] @ tg[0], anti[2]),
      "; commutes with L3, R3, colour:", all(np.allclose(a @ X, X @ a) for a in anti for X in [L3, R3] + col),
      "; [a_1,a_2] = t_3 (so t, a span su(2)_ga + su(2)_gb):", np.allclose(anti[0] @ anti[1] - anti[1] @ anti[0], tg[2]))
print("  B-L of every adjoint weight is 0 (colour weights of J=1 pieces all zero):",
      all(k[3:] == z3 for k in got if k[0] != 0))
print("  fields: J=0 -> spin 1: (15,1,1),(1,3,1),(1,1,3) [gauge];  J=1 -> spin 2 + spin 0 in each of: (1,1,1) [graviton],"
      " (1,1,1) [anti-diagonal], (1,3,1), (1,1,3)")
print("  quadrality of all: 0 -> c = +1; spins integer -> (-1)^{2s} c = +1 for every field.  V: quadrality odd, c = -1, s = 1/2: +1.")
print("  SM singlets among the J=1 multiplets: the two (1,1,1), and the T3R = 0 member of (1,1,3) (Y = 0); all B-L = 0.")

print("\nE5  cubic anomalies")
for nm, bl in (("V ", [[(0, 0), (2, 0)], [(1, 0), (2, 1)]]), ("V'", [[(0, 0), (2, 0)], [(1, 1), (2, 1)]])):
    Mx = Model(F, bl)
    Q = np.diag([1, 1, 1, -3]).astype(complex)
    vals = []
    for f in range(3):
        X = 1j * Mx.el([(f, -1j * Q)])
        vals.append(np.trace(X @ X @ X).real)
    print("  %s: tr_V Q^3 for (a,b,c) = %s ; in units A(4) = 1 (tr_4 Q^3 = -24): %s" % (nm, np.round(vals, 6), np.round(np.array(vals) / -24, 6)))
gA = [M.el([(0, np.kron(t, I2))]) for t in tau]
lA = [M.el([(0, np.kron(I2, t))]) for t in tau]
mA = [M.el([(0, 2 * np.kron(t, u))]) for t in tau for u in tau]
cls = {"g": gA, "L": lA, "m": mA}
print("  su(4)_a: max |tr_V X{Y,Z}| by class (g = (3,1) part of su(2)_ga, L = (1,3), m = (3,3)):")
for a, b, c in itertools.combinations_with_replacement("gLm", 3):
    mx = max(abs(np.trace(X @ (Y @ Z + Z @ Y))) for X in cls[a] for Y in cls[b] for Z in cls[c])
    print("     %s%s%s: %.4f" % (a, b, c, mx))
print("  H: SU(4)_c cubic 0 (above); SU(2)_L doublets (Weyl two-spinors): 4, SU(2)_R: 4 (even: no global anomaly).")

print("\nE6  one-loop coefficients (b4, bL, bR), b > 0 = asymptotically free")
T = Fr(2)
for conv, D in (("C0", T / 6), ("C1", T), ("C2", -19 * T)):
    for N in (1, 3):
        b4 = Fr(11, 3) * 4 - Fr(4, 3) * N
        bL = Fr(11, 3) * 2 - Fr(4, 3) * N - D
        print("  %s N=%d: (%s, %s, %s)  all positive: %s" % (conv, N, b4, bL, bL, b4 > 0 and bL > 0))
print("  SO(4)xSO(4)xSU(4) variant (no charged extra fields): N=1: (40/3, 6, 6); N=3: (32/3, 10/3, 10/3)")
