"""T2/T3 sign checks, B1-origin scoping (8 Nov 2026). Small symbolic and numerical checks, no record code.

C1 Dilaton (scale-invariant spectral action, Jordan frame, constant mode): V = A x^2 - B t x + Q, x = e^{2 phi} > 0,
   A = f4-type cosmological coefficient > 0, B = f2-type coefficient, t = tr D_F^2. Eliminate x: the (tr D_F^2)^2 term.
C2 Heavy real singlet coupled to the total norm: V = M^2 X^2/2 + g X t. Eliminate X.
C3 Fuzzy induced action A2: F(t) = (1/2) N^2 log[t/(1 - e^{-t})]; Taylor coefficients (record B_literature A2).
C4 Concavity of the induced potential for a bosonic sector coupled to t (one loop, hard cutoff): V_b(t) =
   (1/2) int d^4k/(2pi)^4 log(k^2 + m^2 + g t) has V_b'' < 0; a fermion sector with mass^2 = m^2 + g t has
   V_f = -2 V_b per Weyl pair, V_f'' > 0. (The general statement: log Z[J] is convex in a source J for a positive
   measure, so -log Z is concave; Grassmann measures are not positive.)
C5 The singlet-partner fermion structure: M = y phi e^T (phi a complex n-vector, e one singlet) gives
   tr (M^dag M)^2 = y^4 |phi|^4 (shape-blind), against a generic Yukawa tensor.
C6 Clifford systems: the largest number of pairwise anticommuting Hermitian involutions on C^n, n = 2^k m (m odd),
   is 2k + 1 (checked constructively for n = 32: 11; and that a 12th does not exist, by the dimension of the
   commutant argument is not re-proved here -- only the construction of 11 and the equality tr Phi^4 = (tr Phi^2)^2/n).
"""
import math
import numpy as np
import sympy as sp

print('C1 dilaton elimination')
A, B, t, x, Q = sp.symbols('A B t x Q', positive=True)
V = A * x ** 2 - B * t * x + Q
xs = sp.solve(sp.diff(V, x), x)[0]
Vmin = sp.simplify(V.subs(x, xs))
print('   x* =', xs, ';  V(x*) =', Vmin, ';  coefficient of t^2:', sp.simplify(sp.diff(Vmin, t, 2) / 2), '(negative)')

print('C2 heavy singlet')
M, g = sp.symbols('M g', positive=True)
X = sp.symbols('X', real=True)        # run 1 declared X positive, so the root X* = -g t/M^2 was excluded (kept, failed)
V2 = M ** 2 * X ** 2 / 2 + g * X * t
Xs = sp.solve(sp.diff(V2, X), X)[0]
print('   V(X*) =', sp.simplify(V2.subs(X, Xs)), '(negative square)')

print('C3 fuzzy induced action')
N = sp.symbols('N', positive=True)
F = sp.Rational(1, 2) * N ** 2 * sp.log(t / (1 - sp.exp(-t)))
ser = sp.series(F, t, 0, 6).removeO()
print('   F(t) =', sp.expand(ser), ";  F''(0)/2 =", sp.simplify(sp.diff(ser, t, 2).subs(t, 0) / 2), '(negative)')

print('C4 concavity (one loop, hard cutoff Lambda = 1, m^2 = 0.01, g = 1)')
Lam, m2 = 1.0, 0.01
k = np.linspace(0.0, Lam, 200001)
def Vb(tt):
    # (1/2) int d^4k/(2pi)^4 log(k^2 + m^2 + t) = (1/2) (1/(8 pi^2)) int_0^Lam k^3 log(k^2 + m^2 + t) dk
    f = k ** 3 * np.log(k * k + m2 + tt)
    return 0.5 / (8 * math.pi ** 2) * np.trapezoid(f, k)
h = 1e-3
for tt in (0.0, 0.05, 0.2):
    d2 = (Vb(tt + h) - 2 * Vb(tt) + Vb(tt - h)) / h ** 2 if tt >= h else (Vb(tt + 2 * h) - 2 * Vb(tt + h) + Vb(tt)) / h ** 2
    print('   t = %.2f: V_boson\'\' = %+.4e (concave); V_fermion\'\' (= -2 V_b\'\' per Weyl pair) = %+.4e (convex)' % (tt, d2, -2 * d2))

print('C5 singlet-partner Yukawa structure')
rng = np.random.default_rng(1)
n = 124
worst = 0.0
for _ in range(5):
    phi = rng.normal(size=n) + 1j * rng.normal(size=n)
    Mm = np.outer(phi, [1.0])                    # n x 1: psi_i couples phi_i to the singlet chi
    q = np.trace((Mm.conj().T @ Mm) @ (Mm.conj().T @ Mm)).real
    worst = max(worst, abs(q - np.vdot(phi, phi).real ** 2) / q)
print('   tr (M^dag M)^2 / |phi|^4 - 1: max %.1e over 5 random phi (shape-blind)' % worst)
T = rng.normal(size=(n, 6, 6)) + 1j * rng.normal(size=(n, 6, 6))  # a generic Yukawa tensor on 6 fermions
vals = []
for _ in range(200):
    phi = rng.normal(size=n) + 1j * rng.normal(size=n)
    Mg = np.tensordot(phi, T, axes=1)
    vals.append(np.trace((Mg.conj().T @ Mg) @ (Mg.conj().T @ Mg)).real / np.vdot(phi, phi).real ** 2)
print('   generic tensor: tr (M^dag M)^2 / |phi|^4 ranges %.2f-%.2f over 200 random phi (shape-dependent)' % (min(vals), max(vals)))

print('C6 Clifford system on C^32')
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2)
def kr(*ms):
    out = np.array([[1.0 + 0j]])
    for mm in ms:
        out = np.kron(out, mm)
    return out
G = []
for j in range(5):
    pre, post = [s3] * j, [I2] * (4 - j)
    G.append(kr(*(pre + [s1] + post)))
    G.append(kr(*(pre + [s2] + post)))
G.append(kr(*([s3] * 5)))
ok = all(np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (a == b) * np.eye(32)) for a in range(11) for b in range(11))
c = rng.normal(size=11)
Phi = sum(ci * Gi for ci, Gi in zip(c, G))
r = np.trace(np.linalg.matrix_power(Phi, 4)).real / np.trace(Phi @ Phi).real ** 2
print('   11 anticommuting Hermitian involutions on C^32: %s; tr Phi^4/(tr Phi^2)^2 = %.6f (1/32 = %.6f)' % (ok, r, 1 / 32))
