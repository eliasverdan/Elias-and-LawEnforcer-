"""Secondary item S1 (NOTE.md 1.6): K(E10) on the total spinor C^4 (x) C^32 of Cl(1,3) (x)^ Cl(6,4).

The programme's physical family is Majorana-Weyl in the total space: the total grading is Gamma = gamma_5 (x) gamma_F,
and {gamma_F = -1} carries the family's conjugates paired with the opposite spacetime chirality. Question: can a
K(E10) action on the total spinor commute with Gamma, and at what price?

Level zero acts on the fibre factor: x_i -> 1 (x) x_i. Three level-one assignments, each with A^2 = 1:
  U1: x_10 -> 1 (x) x_10        (fibre only)
  U2: x_10 -> gamma_5 (x) x_10  (the fibre three-form inside the graded product Cl(1,3) (x)^ Cl(6,4))
  D : x_10 -> gamma^0 (x) x_10  (dressed by an odd spacetime element; gamma^0 = an observer's time direction)
"""
import itertools
import time

import numpy as np

from ke10_common import (berman_residuals, comm, e10, generators_32, highest_weights, K, null_space, nrm, placement,
                         programme_gammas, sign_character, spin, torus_commutant, weyl_dim_D)

np.set_printoptions(precision=4, suppress=True, linewidth=150)
T0 = time.time()
P = programme_gammas()
Gam, gF = P["Gam"], P["gF"]
roots, A = e10()
pi, eps = placement([0, 1, 2, 3])
s = sign_character(eps, roots)
X32, Gp = generators_32(Gam, pi, eps)
I4, I32 = np.eye(4), np.eye(32)

# Cl(1,3), mostly-minus, Weyl basis
sx = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2, E2 = np.zeros((2, 2)), np.eye(2)
g = [np.block([[Z2, E2], [E2, Z2]])] + [np.block([[Z2, sk], [-sk, Z2]]) for sk in sx]
metric = [1, -1, -1, -1]
print("Cl(1,3) relations {g^mu, g^nu} = 2 eta^{mu nu}: max residual",
      f"{max(nrm(g[m] @ g[v] + g[v] @ g[m] - 2 * (metric[m] if m == v else 0) * I4) for m in range(4) for v in range(4)):.1e}")
g5 = 1j * g[0] @ g[1] @ g[2] @ g[3]
print(f"gamma_5 = i g0 g1 g2 g3: square 1 {nrm(g5 @ g5 - I4):.1e}, anticommutes with all g^mu "
      f"{max(nrm(g5 @ gm + gm @ g5) for gm in g):.1e}; diag = {np.diag(g5).real}")
Gtot = np.kron(g5, gF)
L0 = [np.kron(I4, x) for x in X32[:9]]
TOR5 = (0, 2, 4, 6, 8)
lor_rot = [np.kron(g[i] @ g[j], I32) for i in range(1, 4) for j in range(i + 1, 4)]
lor_boost = [np.kron(g[0] @ g[i], I32) for i in range(1, 4)]
variants = {"U1: 1 (x) x_10": np.kron(I4, X32[9]), "U2: gamma_5 (x) x_10": np.kron(g5, X32[9]),
            "D : gamma^0 (x) x_10": np.kron(g[0], X32[9])}
planes = [(0, 1), (2, 3), (4, 5), (6, 7), (8, 9)]
so10 = [K(a, b, eps) for a in range(10) for b in range(a + 1, 10)]
rep = lambda Y: np.kron(I4, spin(Y, Gp, eps))
for name, X10 in variants.items():
    full = L0 + [X10]
    a_, n_ = berman_residuals(full, A, s)
    Cs, meta = torus_commutant(full, [L0[i] for i in TOR5])
    span = np.array([c.ravel() for c in Cs]).T
    inC = nrm(span @ np.linalg.lstsq(span, Gtot.ravel(), rcond=None)[0] - Gtot.ravel())
    print(f"\n{name}: relation residuals adj {a_:.1e}, non-adj {n_:.1e}; K(E10) commutant dim {len(Cs)} "
          f"(torus method; null/next {meta['gap'][0]:.1e}/{meta['gap'][1]:.1e})")
    print(f"   |[Gamma_tot, x_10]| = {nrm(comm(Gtot, X10)):.3f}, |{{Gamma_tot, x_10}}| = {nrm(Gtot @ X10 + X10 @ Gtot):.3f}; "
          f"Gamma_tot in the commutant: residual {inC:.1e}")
    print(f"   commutes with spatial rotations (max |[R, x_10]|) {max(nrm(comm(R, X10)) for R in lor_rot):.3f}; "
          f"with boosts {max(nrm(comm(B, X10)) for B in lor_boost):.3f}")
    if nrm(comm(Gtot, X10)) < 1e-10:
        w, V = np.linalg.eigh(Gtot)
        Q = V[:, w > 0]
        inv = max(nrm(x @ Q - Q @ (Q.conj().T @ x @ Q)) for x in full)
        print(f"   the Gamma_tot = +1 subspace (dim {Q.shape[1]}) is K(E10)-invariant: residual {inv:.1e}")
        g5s = Q.conj().T @ np.kron(g5, I32) @ Q
        gFs = Q.conj().T @ np.kron(I4, gF) @ Q
        for sg5 in (1, -1):
            for sgF in (1, -1):
                Pr = (np.eye(Q.shape[1]) + sg5 * g5s) @ (np.eye(Q.shape[1]) + sgF * gFs) / 4
                dimP = int(round(np.trace(Pr).real))
                if dimP:
                    print(f"     gamma_5 = {sg5:+d}, gamma_F = {sgF:+d}: dim {dimP}")
        hw = highest_weights(rep, Q, so10, planes, eps)
        print("   level-zero content of that subspace: " +
              ", ".join(f"{m} x so(10) irrep {wt} (dim {weyl_dim_D(wt)})" for wt, m in sorted(hw.items())))
        Csub, _ = torus_commutant([Q.conj().T @ x @ Q for x in full], [Q.conj().T @ L0[i] @ Q for i in TOR5])
        print(f"   K(E10) commutant on that subspace: dim {len(Csub)}  (4 = M_2(C): two copies of the irreducible 32)")

# no Lorentz-invariant odd element A of Cl(1,3)
basis = []
for r in range(5):
    for S in itertools.combinations(range(4), r):
        M = I4.astype(complex)
        for k in S:
            M = M @ g[k]
        basis.append(M)
lor = [g[i] @ g[j] for i in range(4) for j in range(i + 1, 4)]
rows = []
for M in basis:
    rows.append(np.concatenate([comm(L, M).ravel() for L in lor] + [(g5 @ M + M @ g5).ravel()]))
Nl, _ = null_space(np.array(rows).T)
print(f"\nelements A of Cl(1,3) with [A, spin(1,3)] = 0 and {{A, gamma_5}} = 0: dimension {Nl.shape[1]} "
      "(so a dressing that commutes with Gamma_tot must break boosts)")
print(f"\nrun time {time.time() - T0:.1f} s")
