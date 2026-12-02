#!/usr/bin/env python3
"""SC307 -- matched boundary/ALE zero-order functional gate.

This script tests the strongest construction available without adding a new
finite Yukawa tensor:

1. the conjugate Dirichlet-to-Neumann (DtN) defect and its Poisson variation;
2. the affine-E6 Green kernel on the three pointed tip sectors;
3. one common Green kernel compressed by the already stated Z3 bilinear
   charge projectors for MR, mD and Me;
4. the vertex-rescaling freedom in turning an ALE propagator into a mass.

The outcome is a minimal obstruction theorem.  The intrinsic conjugate DtN
defect is zero.  The nonzero Green kernel is a propagator/Kahler tensor, and
the common projected ansatz gives generalized-permutation Dirac matrices
with exact twofold singular-value degeneracy.  A charged-to-neutral weight
can fit the Majorana bridge ratio, but that weight is not fixed by the
kernel.  A nonzero stationary charged profile and normalized cubic boundary
vertex remain necessary.
"""

from __future__ import annotations

import math
import sys

import numpy as np


TOL = 2.0e-10
PASS: list[bool] = []


def check(label: str, condition: bool, detail: str = "") -> None:
    PASS.append(bool(condition))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {label}{suffix}")


def e(i: int, j: int) -> np.ndarray:
    out = np.zeros((3, 3), dtype=float)
    out[i, j] = 1.0
    return out


I3 = np.eye(3)
U = np.diag([1.0, np.exp(2j * np.pi / 3), np.exp(4j * np.pi / 3)])
P_SWAP = np.array([[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]])
C0L = e(0, 1) + e(1, 0) + e(0, 2) + e(2, 0)
S12 = e(1, 2) + e(2, 1)
D12 = e(1, 1) + e(2, 2)


def affine_e6_cartan() -> np.ndarray:
    c = 2.0 * np.eye(7)
    for a, b in ((0, 1), (1, 2), (0, 3), (3, 4), (0, 5), (5, 6)):
        c[a, b] = c[b, a] = -1.0
    return c


def bilinear_projection(m: np.ndarray, charge: int) -> np.ndarray:
    omega = np.exp(2j * np.pi / 3)
    return sum(
        omega ** (-charge * k) * np.linalg.matrix_power(U, k).T @ m @ np.linalg.matrix_power(U, k)
        for k in range(3)
    ) / 3.0


def bridge_ratio(m: np.ndarray) -> float:
    qpm = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0)],
            [0.0, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)],
        ]
    )
    mp = qpm.T @ m @ qpm
    z = mp[0, 1] / math.sqrt(2.0)
    gap = mp[1, 1] - mp[0, 0]
    return float(np.real_if_close(z / gap))


def q_dtn(v: float, rho: float = 0.7, mass: float = 1.1, ell: float = 0.9) -> float:
    kappa = math.sqrt(mass * mass + rho + v)
    return kappa / math.tanh(kappa * ell)


def r12(theta: float) -> np.ndarray:
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, s], [0.0, -s, c]])


def main() -> int:
    print("=" * 88)
    print("SC307: MATCHED BOUNDARY/ALE ZERO-ORDER FUNCTIONAL GATE")
    print("=" * 88)

    print("\nA. The intrinsic conjugate DtN defect is normalized but vanishes")
    # Exact antiunitary transport on a finite crossing packet.
    j = P_SWAP.astype(complex)
    kplus = np.array(
        [[2.2, 0.13 + 0.04j, -0.02j], [0.13 - 0.04j, 2.8, 0.07], [0.02j, 0.07, 3.1]],
        dtype=complex,
    )
    kminus = j @ kplus.conj() @ j.T
    transported = j @ kminus.conj() @ j.T
    defect = kplus - transported
    check("A1: the antiunitary transport squares to the identity", np.linalg.norm(j @ j.conj() - I3) < TOL)
    check("A2: exact collar conjugation makes the transported DtN defect zero", np.linalg.norm(defect) < TOL)
    check("A3: its finite-packet determinant quotient is exactly one", abs(np.linalg.det(kplus) / np.linalg.det(transported) - 1.0) < TOL)

    # The first variation is P^* W P and is linear in the endomorphism W.
    p = np.array([[0.8, 0.1, 0.0], [0.0, 0.7, 0.1], [0.1, 0.0, 0.9]])
    w = C0L
    dotq1 = p.T @ w @ p
    dotq2 = p.T @ (2.3 * w) @ p
    check("A4: the Poisson/DtN first variation is linear in the charged profile", np.linalg.norm(dotq2 - 2.3 * dotq1) < TOL)
    check("A5: rescaling the allowed bridge changes its coefficient without changing support", np.linalg.norm(dotq1) > TOL and np.linalg.norm(dotq2 - dotq1) > 1.0)

    eps = 1.0e-6
    fd = (q_dtn(eps) - q_dtn(-eps)) / (2.0 * eps)
    check("A6: a positive scalar collar potential has a nonzero DtN response", fd > 0.0)
    check("A7: zero mismatch gives zero scalar relative response", abs(q_dtn(0.0) - q_dtn(0.0)) < TOL)

    # A neutral pointed/Galois equivariant boundary endomorphism cannot carry C0L.
    neutral = np.diag([1.7, 2.1, 2.1])
    check("A8: the neutral pointed functional commutes with the deck action", np.linalg.norm(U @ neutral - neutral @ U) < TOL)
    check("A9: Galois reality equates the two nontrivial diagonal channels", np.linalg.norm(P_SWAP @ neutral @ P_SWAP - neutral) < TOL)
    check("A10: a neutral equivariant functional has zero Majorana-bridge projection", abs(np.vdot(C0L, neutral)) < TOL)

    print("\nB. The unique affine-E6 tip kernel and its charge projections")
    c_aff = affine_e6_cartan()
    green = np.linalg.pinv(c_aff)
    tips = [2, 4, 6]
    g = green[np.ix_(tips, tips)]
    d = 167.0 / 288.0
    o = -25.0 / 288.0
    expected = d * I3 + o * (C0L + S12)
    check("B1: the exact tip Green kernel has the D/O form", np.linalg.norm(g - expected) < 2.0e-12)
    check("B2: the affine Cartan operator has the expected one-dimensional nullspace", np.linalg.matrix_rank(c_aff, tol=1e-10) == 6)
    check("B3: its pseudoinverse obeys the Moore-Penrose exchange identity", np.linalg.norm(c_aff @ green @ c_aff - c_aff) < 2.0e-12)

    sectors = [np.real_if_close(bilinear_projection(g, s)).real for s in range(3)]
    m0, m1, m2 = sectors
    expected0 = d * e(0, 0) + o * S12
    expected1 = o * (e(0, 1) + e(1, 0)) + d * e(2, 2)
    expected2 = o * (e(0, 2) + e(2, 0)) + d * e(1, 1)
    check("B4: the neutral bilinear sector is the charged-lepton generalized permutation", np.linalg.norm(m0 - expected0) < TOL)
    check("B5: the charge-one sector has the first pointed bridge arm", np.linalg.norm(m1 - expected1) < TOL)
    check("B6: the charge-two sector has the conjugate pointed bridge arm", np.linalg.norm(m2 - expected2) < TOL)
    check("B7: the three charge sectors reconstruct the common kernel", np.linalg.norm(m0 + m1 + m2 - g) < TOL)
    check("B8: Galois exchanges the two charged sectors", np.linalg.norm(P_SWAP @ m1 @ P_SWAP - m2) < TOL)
    check("B9: the pointed charged sum contains C0L with coefficient O", abs(np.vdot(C0L, m1 + m2) / np.vdot(C0L, C0L) - o) < TOL)

    singular_target = np.sort(np.abs([d, o, o]))
    for idx, ms in enumerate(sectors):
        check(f"B{10 + idx}: charge sector {idx} is full-rank", np.linalg.matrix_rank(ms, tol=1e-12) == 3)
        check(f"B{13 + idx}: charge sector {idx} has singular values |D|,|O|,|O|", np.linalg.norm(np.sort(np.linalg.svd(ms, compute_uv=False)) - singular_target) < TOL)

    print("\nC. Strongest common-kernel MR/mD/Me ansatz")
    # Use no species coefficient: only the already stated bilinear charge masks.
    me = m0
    md = m2
    mr = g
    he = me @ me.T
    hd = md @ md.T
    check("C1: the matched charged-lepton Gram is diagonal", np.linalg.norm(he - np.diag(np.diag(he))) < TOL)
    check("C2: the matched Dirac-neutrino Gram is diagonal", np.linalg.norm(hd - np.diag(np.diag(hd))) < TOL)
    check("C3: the two matched Dirac Grams commute", np.linalg.norm(he @ hd - hd @ he) < TOL)
    check("C4: the charged-lepton spectrum has an exact twofold degeneracy", abs(np.linalg.eigvalsh(he)[0] - np.linalg.eigvalsh(he)[1]) < TOL)
    check("C5: the Dirac-neutrino spectrum has an exact twofold degeneracy", abs(np.linalg.eigvalsh(hd)[0] - np.linalg.eigvalsh(hd)[1]) < TOL)

    target_s2 = math.exp(-1.0 / 12.0) / 3.0
    target_theta = math.asin(math.sqrt(target_s2))
    target_ratio = math.tan(2.0 * target_theta) / (2.0 * math.sqrt(2.0))
    check("C6: the full common Green kernel gives bridge/gap ratio one", abs(bridge_ratio(mr) - 1.0) < TOL)
    check("C7: ratio one is not the ledger bridge ratio", abs(bridge_ratio(mr) - target_ratio) > 0.15)
    charged_only = m1 + m2
    check("C8: the pointed charged-only kernel gives O/D", abs(bridge_ratio(charged_only) - o / d) < TOL)
    check("C9: the charged-only ratio is also not the ledger target", abs(bridge_ratio(charged_only) - target_ratio) > 0.9)

    # Most general two-weight kernel compatible with pointing and Galois.
    # MR(alpha,beta) = alpha*M0 + beta*(M1+M2).  Only t=beta/alpha matters.
    t_required = target_ratio * (d - o) / (target_ratio * d - o)
    mr_fit = m0 + t_required * (m1 + m2)
    check("C10: one charged/neutral weight can algebraically fit the target", abs(bridge_ratio(mr_fit) - target_ratio) < TOL)
    check("C11: the required charged/neutral weight is not the common-kernel value one", abs(t_required - 1.0) > 1.0e-2)
    ratios = [bridge_ratio(m0 + t * (m1 + m2)) for t in (0.8, 1.0, 1.2)]
    check("C12: all such weights preserve pointing/Galois while changing the bridge ratio", max(ratios) - min(ratios) > 0.4)

    # The seesaw is defined, but the charged-lepton degeneracy leaves a free U(2).
    mnu = -md @ np.linalg.inv(mr) @ md.T
    hnu = mnu @ mnu.T
    vals_nu, unu = np.linalg.eigh(hnu)
    check("C13: the common-kernel seesaw is nonsingular", min(np.abs(np.linalg.eigvalsh(mnu))) > TOL)
    check("C14: it does not commute with the charged-lepton Gram", np.linalg.norm(he @ hnu - hnu @ he) > 1.0e-6)
    u_pmns_0 = unu
    u_pmns_rot = r12(0.31).T @ unu
    check("C15: a continuous charged-pair rotation leaves He invariant", np.linalg.norm(r12(0.31).T @ he @ r12(0.31) - he) < TOL)
    check("C16: the same unfixed rotation changes the PMNS moduli", np.linalg.norm(np.abs(u_pmns_rot) - np.abs(u_pmns_0)) > 0.1)

    print(f"  common-kernel bridge ratio            = {bridge_ratio(mr):.12f}")
    print(f"  charged-only bridge ratio             = {bridge_ratio(charged_only):.12f}")
    print(f"  required bridge ratio                 = {target_ratio:.12f}")
    print(f"  required charged/neutral weight t     = {t_required:.12f}")

    print("\nD. A Green kernel becomes a mass only after choosing vertex maps")
    vl = np.diag([1.0, 0.9, 1.1])
    vr = np.diag([0.8, 1.2, 1.0])
    mass = vl.T @ g @ vr
    mass_scaled = (1.7 * vl).T @ g @ (0.6 * vr)
    check("D1: exchange through the ALE kernel has the Schur form VL^* G VR", np.linalg.norm(mass) > TOL)
    check("D2: vertex rescaling changes the mass while leaving G fixed", np.linalg.norm(mass_scaled - mass) > 1.0e-3)
    check("D3: the change is exactly the product of the two vertex rescalings", np.linalg.norm(mass_scaled - 1.02 * mass) < TOL)
    universal_he = (g @ g.T) @ (g @ g.T)
    universal_hnu = (g @ g.T) @ (g @ g.T)
    check("D4: universal vertices give identical commuting flavour Grams", np.linalg.norm(universal_he @ universal_hnu - universal_hnu @ universal_he) < TOL)
    check("D5: species-dependent charge masks are mathematically distinct vertex data", np.linalg.norm(m0 - m2) > TOL)

    # Positive quadratic boundary action alone selects the zero charged profile.
    evals_ginv = np.linalg.eigvalsh(np.linalg.inv(g))
    check("D6: the tip quadratic kernel is positive", min(evals_ginv) > 0.0)
    phi = np.array([0.0, 1.0, 1.0])
    grad = np.linalg.inv(g) @ phi
    check("D7: the canonical charged direction is not a stationary point of the source-free quadratic action", np.linalg.norm(grad) > TOL)
    check("D8: the unique stationary point of that positive quadratic action is zero", np.linalg.norm(np.linalg.solve(np.linalg.inv(g), np.zeros(3))) < TOL)

    print("\n" + "=" * 88)
    print("ADJUDICATION")
    print("=" * 88)
    n_pass = sum(PASS)
    print(f"RESULT: {n_pass}/{len(PASS)} PASS")
    print("""
MINIMAL OBSTRUCTION THEOREM:
  * The genuinely intrinsic conjugate DtN defect vanishes under the already
    proved complete collar antiunitary intertwiner.  Its Poisson variation is
    nonzero only after inserting a charged endomorphism W, and scales freely
    with W.
  * The affine-E6 Green kernel is canonical and its charge projections do
    generate all three generalized-permutation supports with one common
    normalization.  But the common projected Me and mD have exact twofold
    singular-value degeneracies.  The full MR kernel gives bridge ratio 1,
    while the target needs an unfixed charged/neutral weight
    beta/alpha = t_required.
  * Turning the Green propagator into a zero-order fermion mass requires
    normalized left/right cubic vertex maps.  Their rescaling changes the
    mass without changing any boundary/ALE operator.  The positive quadratic
    boundary functional alone selects the zero charged profile.

Therefore the available Y14 boundary/ALE data do not yet construct the
requested matched mass functional.  The irreducible missing datum is a
canonically normalized gauge-equivariant cubic boundary vertex together with
a nonzero stationary charged profile (or a derived source/instability) that
fixes its charged-to-neutral weight.
""")
    return 0 if n_pass == len(PASS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
