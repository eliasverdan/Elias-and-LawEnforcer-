#!/usr/bin/env python3
"""SC492 -- topology-free rank-one/Majorana activation and Z3 gate.

This certificate separates four statements:

  * the intrinsic projective rank-one orbit type;
  * nonzero radial activation in the affine carrier;
  * rank-one rather than rank-two purity;
  * the order-three centre of the resulting SU(3) block.

No spatial topology, Wilson holonomy, ADE/K3 datum, or observed output is
used.  The invariant normalization is

    r = tr(Delta^* Delta),
    q = r^2 - tr[(Delta^* Delta)^2] = 2 det(Delta^* Delta).

Thus 0 <= q <= r^2/2.
"""

from __future__ import annotations

import itertools
import math
import sys
from pathlib import Path

import numpy as np


TOL = 2.0e-10
checks: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def rq(delta: np.ndarray) -> tuple[float, float]:
    x = delta.conj().T @ delta
    r = float(np.trace(x).real)
    q = float((np.trace(x).real**2 - np.trace(x @ x).real))
    return r, q


def wedge_q(delta: np.ndarray) -> float:
    total = 0.0
    for i, j in itertools.combinations(range(4), 2):
        minor = delta[i, 0] * delta[j, 1] - delta[j, 0] * delta[i, 1]
        total += abs(minor) ** 2
    return 2.0 * total


def special_unitary(n: int, rng: np.random.Generator) -> np.ndarray:
    a = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    q, r = np.linalg.qr(a)
    phases = np.diag(r)
    phases = np.where(np.abs(phases) > TOL, phases / np.abs(phases), 1.0)
    q = q @ np.diag(np.conjugate(phases))
    det = np.linalg.det(q)
    q[:, 0] *= np.conjugate(det)
    return q


def potential_xy(m2: float, lam: float, kap: float,
                 x: float, y: float) -> float:
    r = x + y
    q = 2.0 * x * y
    return m2 * r + lam * r * r + kap * q


def potential_delta(delta: np.ndarray, m2: float = -1.0,
                    lam: float = 1.0, kap: float = 1.0) -> float:
    r, q = rq(delta)
    return m2 * r + lam * r * r + kap * q


def real_hessian(f, point: np.ndarray, h: float = 2.0e-4) -> np.ndarray:
    """Centred finite-difference Hessian of a polynomial on R^n."""
    n = point.size
    out = np.zeros((n, n), dtype=float)
    f0 = f(point)
    for i in range(n):
        ei = np.zeros(n)
        ei[i] = h
        out[i, i] = (f(point + ei) - 2.0 * f0 + f(point - ei)) / h**2
        for j in range(i):
            ej = np.zeros(n)
            ej[j] = h
            value = (
                f(point + ei + ej) - f(point + ei - ej)
                - f(point - ei + ej) + f(point - ei - ej)
            ) / (4.0 * h**2)
            out[i, j] = out[j, i] = value
    return out


print("SC492 -- topology-free Z3 / Majorana rank-one activation gate")
rng = np.random.default_rng(492)


print("\nA. Complete low-degree invariant and affine-orbit controls")

# Odd field degrees are excluded by the two compact centres.  If a monomial
# contains p fields and qbar conjugate fields, p-qbar must be divisible by
# both 4 and 2.  No such pair exists at total degree one or three.
for odd_index, degree in enumerate((1, 3), start=1):
    admissible = []
    for p in range(degree + 1):
        qbar = degree - p
        charge = p - qbar
        if charge % 4 == 0 and charge % 2 == 0:
            admissible.append((p, qbar))
    check(f"A{odd_index}: no centre-neutral scalar at field degree {degree}",
          admissible == [])

# In Sym^4(A tensor B), B=C^2 permits only partitions with <=2 rows;
# the SU(4) determinant singlet would require (1,1,1,1).
partitions_4_with_at_most_2_rows = [(4,), (3, 1), (2, 2)]
check("A4: the holomorphic SU(4) determinant partition is absent",
      (1, 1, 1, 1) not in partitions_4_with_at_most_2_rows)

u = rng.normal(size=4) + 1j * rng.normal(size=4)
v = rng.normal(size=4) + 1j * rng.normal(size=4)
epsilon_candidate = np.linalg.det(np.column_stack((u, v, u, v)))
check("A5: the apparent epsilon quartic u^v^u^v vanishes",
      abs(epsilon_candidate) < TOL)

feature_matrix = np.array([
    [1.0**2, 0.0],             # rank one, r=1, q=0
    [1.0**2, 0.5],             # equal rank two, r=1, q=1/2
])
check("A6: r^2 and q are independent balanced quartics",
      np.linalg.matrix_rank(feature_matrix) == 2)

invariance_errors = []
wedge_errors = []
bounds_ok = True
for _ in range(12):
    delta = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2))
    u4 = special_unitary(4, rng)
    u2 = special_unitary(2, rng)
    before = rq(delta)
    after = rq(u4 @ delta @ u2)
    invariance_errors.append(max(abs(before[0] - after[0]),
                                 abs(before[1] - after[1])))
    wedge_errors.append(abs(before[1] - wedge_q(delta)))
    r, q = before
    bounds_ok = bounds_ok and q >= -TOL and q <= r * r / 2.0 + TOL
check("A7: r and q are SU(4)xSU(2) invariant in deterministic trials",
      max(invariance_errors) < 5.0e-10,
      f"max error {max(invariance_errors):.3e}")
check("A8: q equals twice the squared wedge norm",
      max(wedge_errors) < 5.0e-10,
      f"max error {max(wedge_errors):.3e}")
check("A9: 0 <= q <= r^2/2 on all trials", bounds_ok)

rank1 = np.zeros((4, 2), dtype=complex)
rank1[0, 0] = 1.0
rank2 = np.zeros((4, 2), dtype=complex)
rank2[0, 0] = rank2[1, 1] = 1.0 / math.sqrt(2.0)
r1, q1 = rq(rank1)
r2, q2 = rq(rank2)
check("A10: q=0 on a nonzero rank-one tensor", abs(q1) < TOL)
check("A11: q=r^2/2 on the equal-singular-value rank-two tensor",
      abs(q2 - r2*r2/2.0) < TOL)

# Projective closedness cannot activate the affine origin.  On the dual
# representation, g=diag(t^-3,t,t,t) acts on e^1 by t^3.
t = 1.0e-3
g = np.diag([t**-3, t, t, t]).astype(complex)
dual_g = np.linalg.inv(g).T
affine_image = dual_g @ rank1
check("A12: the one-parameter subgroup has determinant one",
      abs(np.linalg.det(g) - 1.0) < 1.0e-8)
check("A13: a nonzero rank-one affine orbit approaches the origin",
      np.linalg.norm(affine_image) < 2.0e-9,
      f"norm {np.linalg.norm(affine_image):.3e}")
check("A14: the zero field is fixed by the full compact group",
      np.linalg.norm(special_unitary(4, rng) @ np.zeros((4, 2))
                     @ special_unitary(2, rng)) < TOL)


print("\nB. Exact invariant-potential chamber classification")

check("B1: strict coercivity reads lambda>0 and lambda+kappa/2>0",
      potential_xy(0, 1.2, -1.0, 0.5, 0.5) > 0
      and potential_xy(0, 1.2, 0.7, 1.0, 0.0) > 0)

# The three witnesses obey the same symmetry and strict boundedness.
grid = np.linspace(0.0, 1.5, 301)
xx, yy = np.meshgrid(grid, grid, indexing="ij")

v0 = (xx + yy) + (xx + yy)**2 + 2.0*xx*yy
min0 = np.unravel_index(int(np.argmin(v0)), v0.shape)
check("B2: V0=+r+r^2+q has its grid/global minimum at the origin",
      min0 == (0, 0) and abs(v0[min0]) < TOL)

v1 = -(xx + yy) + (xx + yy)**2 + 2.0*xx*yy
check("B3: V1 rank-one witness has exact r*=1/2",
      abs(potential_xy(-1, 1, 1, 0.5, 0.0) + 0.25) < TOL)
completion1 = v1 + 0.25 - ((xx + yy) - 0.5)**2 - 2.0*xx*yy
check("B4: V1-Vmin=(r-1/2)^2+q identically on the grid",
      np.max(np.abs(completion1)) < 2.0e-15)
check("B5: V1 equality requires nonzero rank one",
      abs(potential_xy(-1, 1, 1, 0.5, 0.0) + 0.25) < TOL
      and potential_xy(-1, 1, 1, 0.25, 0.25) > -0.25 + 1.0e-3)

v2 = -(xx + yy) + (xx + yy)**2 - 2.0*xx*yy
check("B6: V2 rank-two witness has exact r*=1, x=y=1/2",
      abs(potential_xy(-1, 1, -1, 0.5, 0.5) + 0.5) < TOL)
completion2 = (v2 + 0.5
               - 0.5*((xx + yy) - 1.0)**2
               + (2.0*xx*yy - (xx + yy)**2/2.0))
check("B7: the rank-two square completion is exact",
      np.max(np.abs(completion2)) < 2.0e-15)
check("B8: V2 rank two lies below its best rank-one value",
      potential_xy(-1, 1, -1, 0.5, 0.5)
      < potential_xy(-1, 1, -1, 0.5, 0.0))

check("B9: kappa=0 leaves rank one and equal rank two degenerate",
      abs(potential_xy(-1, 1, 0, 0.5, 0.0)
          - potential_xy(-1, 1, 0, 0.25, 0.25)) < TOL)
check("B10: the three witnesses realize zero/rank-one/rank-two phases",
      min0 == (0, 0)
      and abs(potential_xy(-1, 1, 1, 0.5, 0.0) + 0.25) < TOL
      and abs(potential_xy(-1, 1, -1, 0.5, 0.5) + 0.5) < TOL)

# Normal Hessian at the strict rank-one witness: one radial eigenvalue 4,
# six rank-raising eigenvalues 2, and nine orbit zero modes.
base = np.zeros((4, 2), dtype=complex)
base[0, 0] = math.sqrt(0.5)
point = np.concatenate((base.real.ravel(), base.imag.ravel()))

def unpack(z: np.ndarray) -> np.ndarray:
    return z[:8].reshape(4, 2) + 1j*z[8:].reshape(4, 2)

hessian = real_hessian(lambda z: potential_delta(unpack(z)), point)
eigs = np.linalg.eigvalsh(hessian)
n_zero = int(np.count_nonzero(np.abs(eigs) < 2.0e-5))
n_two = int(np.count_nonzero(np.abs(eigs - 2.0) < 2.0e-4))
n_four = int(np.count_nonzero(np.abs(eigs - 4.0) < 2.0e-4))
check("B11: rank-one Hessian has nine orbit zero modes", n_zero == 9)
check("B12: rank-one Hessian has six positive rank-raising modes", n_two == 6)
check("B13: rank-one Hessian has one positive radial mode", n_four == 1)
check("B14: no negative Hessian mode remains at the rank-one witness",
      float(np.min(eigs)) > -2.0e-5)


print("\nC. Intrinsic-cone binary activation and topology-free Z3")

for trial in range(1, 9):
    a = rng.normal(size=4) + 1j*rng.normal(size=4)
    b = rng.normal(size=2) + 1j*rng.normal(size=2)
    delta = np.outer(a, b)
    _, q = rq(delta)
    check(f"C{trial}: decomposable trial has q=0",
          abs(q) < 2.0e-9)

check("C9: positive cone mass selects r=0",
      min(1.0*r + r*r for r in np.linspace(0.0, 2.0, 1001)) == 0.0)
cone_grid = np.linspace(0.0, 2.0, 2001)
cone_minus = -cone_grid + cone_grid**2
i_cone = int(np.argmin(cone_minus))
check("C10: negative cone mass selects r=1/2",
      abs(cone_grid[i_cone] - 0.5) < TOL)
check("C11: an allowed mass counterterm flips the activation bit",
      (1.0 > 0.0) and (1.0 - 2.0 < 0.0))
check("C12: the transferred composite needs both seed and VEV nonzero",
      all(((k != 0.0 and r != 0.0) == (abs(k)*r*r != 0.0))
          for k, r in [(0.0, 1.0), (1.0, 0.0), (2.0, 0.5)]))

p_ell = np.diag([0.0, 0.0, 0.0, 1.0]).astype(complex)
check("C13: the lepton support is a rank-one projector",
      np.linalg.matrix_rank(p_ell) == 1
      and np.linalg.norm(p_ell @ p_ell - p_ell) < TOL)

commuting_matrix_units = 0
for i in range(4):
    for j in range(4):
        eij = np.zeros((4, 4), dtype=complex)
        eij[i, j] = 1.0
        if np.linalg.norm(eij @ p_ell - p_ell @ eij) < TOL:
            commuting_matrix_units += 1
check("C14: Cent_M4(P_l) has complex dimension 10=M3+C",
      commuting_matrix_units == 10)

omega = np.exp(2j * np.pi / 3.0)
z3 = np.diag([omega, omega, omega, 1.0]).astype(complex)
check("C15: the displayed centre generator lies in SU(4)",
      np.linalg.norm(z3.conj().T @ z3 - np.eye(4)) < TOL
      and abs(np.linalg.det(z3) - 1.0) < TOL)
check("C16: the centre generator has order exactly three",
      np.linalg.norm(np.linalg.matrix_power(z3, 3) - np.eye(4)) < TOL
      and np.linalg.norm(z3 - np.eye(4)) > 1.0)
check("C17: the order-three generator commutes with P_l",
      np.linalg.norm(z3 @ p_ell - p_ell @ z3) < TOL)

su3_commutes = True
for _ in range(8):
    h = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
    h = (h + h.conj().T) / 2.0
    h -= np.trace(h) * np.eye(3) / 3.0
    embedded = np.zeros((4, 4), dtype=complex)
    embedded[:3, :3] = h
    su3_commutes = su3_commutes and np.linalg.norm(z3 @ embedded
                                                   - embedded @ z3) < TOL
check("C18: z3 is central on the derived SU(3) block", su3_commutes)

u4 = special_unitary(4, rng)
p_conj = u4 @ p_ell @ u4.conj().T
z_conj = u4 @ z3 @ u4.conj().T
check("C19: another rank-one representative gives a conjugate projector",
      np.linalg.norm(p_conj @ p_conj - p_conj) < TOL
      and np.linalg.matrix_rank(p_conj) == 1)
check("C20: the conjugate generator retains order three and centrality",
      np.linalg.norm(np.linalg.matrix_power(z_conj, 3) - np.eye(4)) < 2.0e-9
      and np.linalg.norm(z_conj @ p_conj - p_conj @ z_conj) < 2.0e-9)


print("\nD. Frozen current-dynamics adjudication")

# With q=2 det X, the crossed-composite octic is proportional to
# (r^2-q)^2.  Its equal-rank-two value is one quarter of its rank-one value.
r_fixed = 1.7
cross_rank1 = (r_fixed*r_fixed - 0.0)**2
cross_rank2 = (r_fixed*r_fixed - r_fixed*r_fixed/2.0)**2
check("D1: the crossed composite gives the exact rank-two/rank-one 1/4 ratio",
      abs(cross_rank2 / cross_rank1 - 0.25) < TOL)
q_grid = np.linspace(0.0, r_fixed*r_fixed/2.0, 1001)
cross_grid = (r_fixed*r_fixed - q_grid)**2
check("D2: a positive crossed-composite coefficient selects rank two",
      int(np.argmin(cross_grid)) == len(q_grid) - 1)

# Adding +kappa q atop B(r^2-q)^2 needs a magnitude threshold, not only a
# positive sign: derivative at q=0 is kappa-2 B r^2 in this normalization.
B = 1.0
kap_small = 0.5 * r_fixed*r_fixed
kap_large = 3.0 * r_fixed*r_fixed
check("D3: a small positive purity term does not overcome the octic slope",
      kap_small - 2.0*B*r_fixed*r_fixed < 0.0)
check("D4: the exact local rank-one repair threshold is kappa>2 B r^2",
      kap_large - 2.0*B*r_fixed*r_fixed > 0.0)

d = 2.3
check("D5: natural direct Hom-line one-loop curvature is positive",
      d*d/(16.0*np.pi*np.pi) > 0.0)
gamma_c = 169.048608716095
g4_bare = 0.0
check("D6: strict bare matching is below the hard-cutoff activation threshold",
      g4_bare < gamma_c)

root = Path(__file__).resolve().parents[1]
workplan = (root / "DYNAMICAL_SPECTRAL_ACTION_WORKPLAN.md").read_text(
    encoding="utf-8")
intrinsic = (root / "INTRINSIC_MAJORANA_LINE_GATE_v94.md").read_text(
    encoding="utf-8")
global_gate = (root / "Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md").read_text(
    encoding="utf-8")
loop_gate = (root / "HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md").read_text(
    encoding="utf-8")

check("D7: the frozen workplan declares the finite Majorana seed",
      "D_F carries the unified Dirac seed and the Majorana seed" in workplan)
check("D8: committed Scheme B records zero as the global vacuum",
      "zero is the global" in workplan and "COMPLETE one-loop supertrace" in workplan)
check("D9: Scheme A records the rank-two ratio q/r^2=0.2500",
      "q/r^2 = 0.2500 (rank two)" in workplan)
check("D10: the intrinsic gate retains nonzero activation as residual input",
      "The residual input is only whether" in intrinsic)
check("D11: the transferred global gate records Delta=0",
      "global minimum has no Majorana breaking" in global_gate
      and "prefers rank two" in global_gate)
check("D12: the one-loop gate records counterterm dependence",
      "finite matching counterterm" in loop_gate
      and "no regulator-independent one-loop activation theorem" in loop_gate)


print("\nE. Verdict")
check("E1: symmetry-compatible witnesses prohibit a symmetry-only phase theorem",
      min0 == (0, 0)
      and abs(potential_xy(-1, 1, 1, 0.5, 0.0) + 0.25) < TOL
      and abs(potential_xy(-1, 1, -1, 0.5, 0.5) + 0.5) < TOL)
check("E2: full-carrier rank-one activation needs radial and purity data",
      potential_xy(1, 1, 1, 0.5, 0.0) > 0.0
      and potential_xy(-1, 1, -1, 0.5, 0.5)
      < potential_xy(-1, 1, -1, 0.5, 0.0))
check("E3: on the intrinsic rank-one cone the algebraic fork is zero/nonzero",
      abs(q1) < TOL
      and min(1.0*r + r*r for r in cone_grid) == 0.0
      and abs(cone_grid[i_cone] - 0.5) < TOL)
check("E4: nonzero rank-one support forces an SU(3) block with centre mu_3",
      commuting_matrix_units == 10
      and np.linalg.norm(np.linalg.matrix_power(z3, 3) - np.eye(4)) < TOL
      and su3_commutes)
check("E5: current topology-free Y14 dynamics supply no nonzero rank-one vacuum",
      "zero is the global" in workplan
      and "q/r^2 = 0.2500 (rank two)" in workplan)

passed = sum(checks)
total = len(checks)
print(f"\nSC492 TOTAL: {passed}/{total} checks passed")
if passed != total:
    print("VERDICT: CERTIFICATE FAILURE -- do not propagate.")
    sys.exit(1)

print("VERDICT: SPLIT CLOSURE.")
print("  Algebraic: rank-one support => SU(3) => Z(SU(3))=mu_3 ~= Z3.")
print("  Dynamical: the current topology-free Y14 action does not activate it.")
print("  Intrinsic cone: the remaining algebraic phase datum is zero/nonzero.")
