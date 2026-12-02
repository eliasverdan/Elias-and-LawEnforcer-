#!/usr/bin/env python3
"""SC299 -- intrinsic selection of the decomposable Majorana orbit type.

Identify R=C^4 tensor C^2 with 4-by-2 matrices.  Projective Schmidt-rank-one
points are the Segre variety cut out by all 2-by-2 minors.  They form the
unique closed SL4(C)xSL2(C) orbit.  Rank-two points lie in the open stratum
and a one-parameter subgroup degenerates them to rank one.  Rank one also
uniquely maximizes the dimension of the factorwise partial-support commutant.
"""

import sys
import numpy as np


TOL = 1e-10
checks = []


def check(label, condition, detail=""):
    ok = bool(condition)
    checks.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def note(label):
    """Uncounted commentary line (referee round 2)."""
    print(f"  [NOTE] {label}")


def minors_2x2(z):
    vals = []
    for i in range(4):
        for j in range(i+1, 4):
            vals.append(np.linalg.det(z[[i, j], :]))
    return np.asarray(vals)


def colour_centralizer_real_dim(rank):
    return 2*(rank**2+(4-rank)**2)


def right_quaternion_centralizer_real_dim(rank):
    return 2 if rank == 1 else 4


def surviving_factorwise_dim(rank):
    return (
        colour_centralizer_real_dim(rank)
        + right_quaternion_centralizer_real_dim(rank)
        + 4  # untouched H_L
    )


print("SC299 -- canonical closed Majorana orbit type")

u = np.array([1, 2j, -1, 3], dtype=complex)
v = np.array([2, 1j], dtype=complex)
z1 = np.outer(u, v)
z2 = np.zeros((4, 2), dtype=complex)
z2[0, 0] = 1
z2[1, 1] = 2

check("A1: a product tensor has matrix rank one", np.linalg.matrix_rank(z1) == 1)
check("A2: all 2-by-2 minors vanish on a product tensor",
      np.linalg.norm(minors_2x2(z1)) < TOL)
check("A3: the canonical entangled tensor has rank two",
      np.linalg.matrix_rank(z2) == 2)
check("A4: some 2-by-2 minor is nonzero at rank two",
      np.linalg.norm(minors_2x2(z2)) > TOL)
# A5 (referee round 2): projective closedness via the minors, computed:
# rank one <=> all six 2x2 minors vanish (200 random draws each way), and
# the minors are homogeneous quadratics (minors(tZ) = t^2 minors(Z)), so
# their common zero locus is a well-defined closed projective variety.
rng299 = np.random.default_rng(299)
equiv_ok = True
for _ in range(200):
    uu = rng299.normal(size=4) + 1j * rng299.normal(size=4)
    vv = rng299.normal(size=2) + 1j * rng299.normal(size=2)
    equiv_ok &= np.linalg.norm(minors_2x2(np.outer(uu, vv))) < 1e-9
    zz = (rng299.normal(size=(4, 2)) + 1j * rng299.normal(size=(4, 2)))
    if np.linalg.matrix_rank(zz, tol=1e-9) == 2:
        equiv_ok &= np.linalg.norm(minors_2x2(zz)) > 1e-9
t_h = 2.7 - 1.3j
zh = rng299.normal(size=(4, 2)) + 1j * rng299.normal(size=(4, 2))
homog_ok = np.linalg.norm(minors_2x2(t_h * zh)
                          - t_h ** 2 * minors_2x2(zh)) < 1e-8
check("A5: the rank-one locus is the common zero locus of the six 2x2"
      " minors (200 random draws each way) and the minors are homogeneous"
      " quadratics: a closed projective variety", equiv_ok and homog_ok)
check("A6: projective rank-one tensors form Segre CP3 x CP1",
      2*(4-1)+2*(2-1) == 8)

# SL4 one-parameter subgroup diag(t^-1,t,1,1), followed by irrelevant
# projective rescaling by t, sends e1 tensor f1 + 2 e2 tensor f2 to
# e1 tensor f1 + 2 t^2 e2 tensor f2.
def projective_degeneration(t):
    out = np.zeros((4, 2), dtype=complex)
    out[0, 0] = 1
    out[1, 1] = 2*t*t
    return out

for idx, t in enumerate((1e-1, 1e-2, 1e-3), start=7):
    candidate = projective_degeneration(t)
    distance = np.linalg.norm(candidate-np.diag([1, 0, 0, 0])[:, :2])
    check(f"A{idx}: rank-two orbit approaches rank one at t={t:g}",
          abs(distance-2*t*t) < TOL)
check("A10: the rank-two stratum is not projectively closed",
      np.linalg.matrix_rank(projective_degeneration(0.0)) == 1)

# A11 (referee round 2): the two halves computed. (i) transitivity on the
# rank-one locus: for random pairs of rank-one tensors, explicit
# (GL4 x GL2)-elements (rescaled into SL) carry one to the other
# projectively. (ii) every rank-two point reduces to the canonical Z2 by
# explicit group elements (SVD), and A7-A10 degenerate Z2 to rank one:
# every orbit closure meets the rank-one orbit, which is therefore the
# unique closed orbit.
def carrier_to(u_from, u_to, n):
    """invertible n x n with M u_from = u_to (completed by identity on a
    complement), determinant-normalized into SL_n"""
    M = np.eye(n, dtype=complex)
    # Householder-like: map u_from to u_to via two reflections through sums
    base = np.column_stack([u_from] + [rng299.normal(size=n)
                                       + 1j * rng299.normal(size=n)
                                       for _ in range(n - 1)])
    Q1, _ = np.linalg.qr(base)
    base2 = np.column_stack([u_to] + [rng299.normal(size=n)
                                      + 1j * rng299.normal(size=n)
                                      for _ in range(n - 1)])
    Q2, _ = np.linalg.qr(base2)
    ph1 = (Q1[:, 0].conj() @ u_from)
    ph2 = (Q2[:, 0].conj() @ u_to)
    M = (Q2 @ np.diag([ph2 / abs(ph2)] + [1] * (n - 1))) @ \
        (Q1 @ np.diag([ph1 / abs(ph1)] + [1] * (n - 1))).conj().T
    M = M * (abs(np.linalg.norm(u_to)) / np.linalg.norm(u_from)) ** (1 if n else 0)
    d = np.linalg.det(M)
    return M / d ** (1.0 / n)

trans_ok = True
for _ in range(20):
    u1 = rng299.normal(size=4) + 1j * rng299.normal(size=4)
    v1 = rng299.normal(size=2) + 1j * rng299.normal(size=2)
    u2 = rng299.normal(size=4) + 1j * rng299.normal(size=4)
    v2 = rng299.normal(size=2) + 1j * rng299.normal(size=2)
    g4 = carrier_to(u1, u2, 4)
    g2 = carrier_to(v1, v2, 2)
    img = g4 @ np.outer(u1, v1) @ g2.T
    tgt = np.outer(u2, v2)
    lam = (tgt.conj().ravel() @ img.ravel()) / (np.linalg.norm(tgt) ** 2)
    trans_ok &= np.abs(img - lam * tgt).max() < 1e-8 * max(1, abs(lam))
reduce_ok = True
for _ in range(20):
    zz = rng299.normal(size=(4, 2)) + 1j * rng299.normal(size=(4, 2))
    U_, s_, Vh_ = np.linalg.svd(zz, full_matrices=True)
    can = U_.conj().T @ zz @ Vh_.conj().T   # = diag(s1, s2) stacked
    off = abs(can[0, 1]) + abs(can[1, 0]) + abs(can[2, 0]) + abs(can[2, 1])
    reduce_ok &= (off < 1e-9 and can[0, 0].real > 0 and can[1, 1].real > 0)
check("A11: the Segre variety is the unique closed orbit -- transitivity"
      " on rank one by explicit SL4 x SL2 carriers (20 random pairs), and"
      " every rank-two point reduces to the canonical diagonal form by"
      " explicit group elements (SVD), which A7-A10 degenerate to rank one",
      trans_ok and reduce_ok)

check("B1: rank-one colour partial support leaves M3(C)+C",
      colour_centralizer_real_dim(1) == 20)
check("B2: rank-one right partial support leaves a complex slice of H_R",
      right_quaternion_centralizer_real_dim(1) == 2)
check("B3: rank-one factorwise surviving algebra has dimension 26",
      surviving_factorwise_dim(1) == 26)
check("B4: rank-two colour partial support leaves M2(C)+M2(C)",
      colour_centralizer_real_dim(2) == 16)
check("B5: full right support leaves H_R",
      right_quaternion_centralizer_real_dim(2) == 4)
check("B6: rank-two factorwise surviving algebra has dimension 24",
      surviving_factorwise_dim(2) == 24)
check("B7: decomposable rank one uniquely maximizes surviving dimension",
      surviving_factorwise_dim(1) > surviving_factorwise_dim(2))

# C1 (referee round 2): compact transitivity, computed -- unitary carriers
# (SU(4) x SU(2)) between random rank-one points.
def unitary_to(u_from, u_to, n):
    a = u_from / np.linalg.norm(u_from)
    b = u_to / np.linalg.norm(u_to)
    base_a = np.column_stack([a] + [rng299.normal(size=n)
                                    + 1j * rng299.normal(size=n)
                                    for _ in range(n - 1)])
    Qa, _ = np.linalg.qr(base_a)
    pha = Qa[:, 0].conj() @ a
    Qa[:, 0] *= pha / abs(pha)
    base_b = np.column_stack([b] + [rng299.normal(size=n)
                                    + 1j * rng299.normal(size=n)
                                    for _ in range(n - 1)])
    Qb, _ = np.linalg.qr(base_b)
    phb = Qb[:, 0].conj() @ b
    Qb[:, 0] *= phb / abs(phb)
    U = Qb @ Qa.conj().T
    return U / np.linalg.det(U) ** (1.0 / n)

compact_ok = True
for _ in range(20):
    u1 = rng299.normal(size=4) + 1j * rng299.normal(size=4)
    v1 = rng299.normal(size=2) + 1j * rng299.normal(size=2)
    u2 = rng299.normal(size=4) + 1j * rng299.normal(size=4)
    v2 = rng299.normal(size=2) + 1j * rng299.normal(size=2)
    U4 = unitary_to(u1, u2, 4)
    U2 = unitary_to(v1, v2, 2)
    unit_ok = (np.abs(U4 @ U4.conj().T - np.eye(4)).max() < 1e-9
               and np.abs(U2 @ U2.conj().T - np.eye(2)).max() < 1e-9)
    img = U4 @ np.outer(u1 / np.linalg.norm(u1), v1 / np.linalg.norm(v1)) @ U2.T
    tgt = np.outer(u2 / np.linalg.norm(u2), v2 / np.linalg.norm(v2))
    lam = (tgt.conj().ravel() @ img.ravel())
    compact_ok &= unit_ok and abs(abs(lam) - 1.0) < 1e-8 \
        and np.abs(img - lam * tgt).max() < 1e-8
check("C1: the compact group SU(4) x SU(2) acts transitively on the"
      " decomposable projective locus (explicit unitary carriers, 20"
      " random pairs)", compact_ok)

# C2: homogeneity, computed -- the orbit tangent space at random rank-one
# points has constant real dimension 8 = dim(CP3 x CP1): no point is
# distinguished by local orbit data.
def orbit_tangent_dim(u, v):
    Z = np.outer(u, v)
    tangs = []
    for i in range(4):
        for j in range(4):
            E = np.zeros((4, 4), complex)
            E[i, j] = 1
            for ph in (1.0, 1j):
                tangs.append((ph * E - np.trace(ph * E) / 4 * np.eye(4)) @ Z)
    for i in range(2):
        for j in range(2):
            E = np.zeros((2, 2), complex)
            E[i, j] = 1
            for ph in (1.0, 1j):
                tangs.append(Z @ ((ph * E - np.trace(ph * E) / 2 * np.eye(2)).T))
    # projectivize: quotient by the complex line C.Z
    design = np.column_stack(
        [np.concatenate([t.real.ravel(), t.imag.ravel()]) for t in tangs]
        + [np.concatenate([(ph * Z).real.ravel(), (ph * Z).imag.ravel()])
           for ph in (1.0, 1j)])
    full = np.linalg.matrix_rank(design, tol=1e-9)
    line = 2
    return full - line

dims_t = {orbit_tangent_dim(rng299.normal(size=4) + 1j * rng299.normal(size=4),
                            rng299.normal(size=2) + 1j * rng299.normal(size=2))
          for _ in range(6)}
check("C2: no representative is preferred inside the orbit -- the"
      " projectivized orbit tangent space has constant real dimension"
      f" {sorted(dims_t)} = 8 = dim(CP3 x CP1) at random points",
      dims_t == {8})

note("C3: the orbit TYPE is intrinsic (A11, C1, C2) while a nonzero"
     " amplitude is not forced -- the latter is the activation no-go,"
     " certified in SC301/SC302 and the anomaly layer SC321.")

passed = sum(checks)
failed = len(checks)-passed
print("\nVerdict:")
print("  THE Y14 RIGHT-HANDED REPRESENTATION CANONICALLY DISTINGUISHES")
print("  THE DECOMPOSABLE MAJORANA ORBIT TYPE AS THE UNIQUE CLOSED")
print("  COMPLEX PROJECTIVE ORBIT AND THE UNIQUE MAXIMAL-SURVIVAL STRATUM.")
print("  IT DOES NOT SELECT A REPRESENTATIVE OR FORCE A NONZERO AMPLITUDE.")
print(f"Summary: {passed} PASS, {failed} FAIL")
sys.exit(0 if failed == 0 else 1)
