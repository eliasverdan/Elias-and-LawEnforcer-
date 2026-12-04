# K23 54-condensate checks.
# EXPECTATION (written before first run):
#  1. so(10) adjoint is the 45; the 54 is built as M_ij = sum_A s_A (F_A F_A^T)_ij (F_A = 10x10 antisymmetric,
#     A = spacetime 2-form index, s_A = +1 magnetic (ij spatial), -1 electric in the Lorentz-scalar F.F).
#  2. Energy-weighted M (all s_A=+1, i.e. T_00 ~ E^2+B^2) is PSD for any F: inertia (r,0).
#  3. Traceless part of any (6 equal, 4 equal) non-scalar diagonal has signs opposite (6a+4b=0): (6,4) automatic.
#  4. Stabiliser of diag(a^6,b^4), a!=b, has dim 15+6=21 (PS); generic F in so(6)+so(4) gives M of that block form.
#  5. Lorentz-scalar M (B^2-E^2) can be full-form (6,4) only if the so(4) block is electric-dominated: allowed,
#     not forbidden by positivity of energy; sign pattern is set by E vs B content, not by group theory.
import numpy as np
rng = np.random.default_rng(1)
N = 10

def asym(n):
    X = rng.normal(size=(n, n)); return X - X.T

def block(F6, F4):
    F = np.zeros((N, N)); F[:6, :6] = F6; F[6:, 6:] = F4; return F

def inertia(M, tol=1e-9):
    w = np.linalg.eigvalsh(M); return (int((w > tol).sum()), int((w < -tol).sum()), int((abs(w) <= tol).sum()))

# 2. energy-weighted PSD
F = [asym(N) for _ in range(6)]
Men = sum(f @ f.T for f in F)
print("2. energy-weighted M inertia (generic F):", inertia(Men))

# 3. traceless pattern
for a, b in [(1, 0), (0, 1), (5, 3), (-2, 7)]:
    d = np.array([a] * 6 + [b] * 4, float); d -= d.mean()
    print("3. traceless of diag(%g^6,%g^4):" % (a, b), np.round(d[[0, 6]], 3), inertia(np.diag(d)))

# 4. stabiliser dimension of diag(a^6,b^4)
D = np.diag([2.] * 6 + [-3.] * 4)
basis = []
for i in range(N):
    for j in range(i + 1, N):
        E = np.zeros((N, N)); E[i, j] = 1; E[j, i] = -1; basis.append(E)
A = np.array([(X @ D - D @ X).ravel() for X in basis]).T
print("4. dim stabiliser of diag(2^6,-3^4):", len(basis) - np.linalg.matrix_rank(A))
# isotropic so(6)+so(4) condensate: average over random rotations -> block-scalar
acc = np.zeros((N, N))
for _ in range(4000):
    f = block(asym(6), asym(4)); acc += f @ f.T  # run2 fix: run1 multiplied two independent blocks
acc /= 4000
print("4. averaged block condensate diag:", np.round(np.diag(acc), 2), "offdiag max", round(abs(acc - np.diag(np.diag(acc))).max(), 2))

# 5. Lorentz-scalar M = sum_B FF^T - sum_E FF^T
Fm = [block(asym(6), 0.1 * asym(4)) for _ in range(3)]   # magnetic mostly in so(6)
Fe = [block(0.1 * asym(6), asym(4)) for _ in range(3)]   # electric mostly in so(4)
Ml = sum(f @ f.T for f in Fm) - sum(f @ f.T for f in Fe)
print("5. Lorentz-scalar M, B in so(6), E in so(4): inertia", inertia(Ml))
Ml2 = sum(f @ f.T for f in Fe) - sum(f @ f.T for f in Fm)
print("5. swapped (E in so(6), B in so(4)): inertia", inertia(Ml2))
print("5. energy of that config PSD:", inertia(sum(f @ f.T for f in Fm + Fe)))
