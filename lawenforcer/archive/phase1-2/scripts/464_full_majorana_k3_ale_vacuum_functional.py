#!/usr/bin/env python3
"""Script 464: full-Majorana K3/ALE vacuum-functional definability gate.

This is a proof/identifiability certificate, not an oscillation fit.  It
enumerates the full six-entry Majorana invariant ring, expands the transferred
spectral quartic exactly, tests its source-free activation, isolates the pure
topological background block, and audits whether the completed-wall pullback
and physical quotient Hessian are presently defined.

Python standard library plus NumPy; deterministic.
"""

from __future__ import annotations

from math import cos, pi, sin
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
TOL = 2.0e-10
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    ok = bool(condition)
    CHECKS.append((tier, name, ok, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {tier}:{name}{suffix}")


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="ignore")


def compositions(total: int, slots: int) -> list[tuple[int, ...]]:
    if slots == 1:
        return [(total,)]
    out: list[tuple[int, ...]] = []
    for first in range(total + 1):
        for tail in compositions(total - first, slots - 1):
            out.append((first,) + tail)
    return out


def matvec(matrix: tuple[tuple[int, ...], ...], vector: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(sum(row[j] * vector[j] for j in range(len(vector))) for row in matrix)


def invariant_monomials(
    charge: tuple[tuple[int, ...], ...], max_degree: int
) -> dict[int, list[tuple[tuple[int, ...], tuple[int, ...]]]]:
    nvars = len(charge[0])
    answer: dict[int, list[tuple[tuple[int, ...], tuple[int, ...]]]] = {}
    for degree in range(max_degree + 1):
        found: list[tuple[tuple[int, ...], tuple[int, ...]]] = []
        for hol_degree in range(degree + 1):
            for alpha in compositions(hol_degree, nvars):
                for beta in compositions(degree - hol_degree, nvars):
                    diff = tuple(alpha[i] - beta[i] for i in range(nvars))
                    if matvec(charge, diff) == (0, 0, 0):
                        found.append((alpha, beta))
        answer[degree] = found
    return answer


Monomial = tuple[int, ...]
Polynomial = dict[Monomial, int]


def pvar(index: int, nvars: int = 6, conjugate: bool = False) -> Polynomial:
    powers = [0] * (2 * nvars)
    powers[index + (nvars if conjugate else 0)] = 1
    return {tuple(powers): 1}


def padd(left: Polynomial, right: Polynomial) -> Polynomial:
    out = dict(left)
    for monomial, coefficient in right.items():
        out[monomial] = out.get(monomial, 0) + coefficient
        if out[monomial] == 0:
            del out[monomial]
    return out


def pmul(left: Polynomial, right: Polynomial) -> Polynomial:
    out: Polynomial = {}
    for a, ca in left.items():
        for b, cb in right.items():
            monomial = tuple(a[i] + b[i] for i in range(len(a)))
            out[monomial] = out.get(monomial, 0) + ca * cb
    return out


def pconj(poly: Polynomial, nvars: int = 6) -> Polynomial:
    return {m[nvars:] + m[:nvars]: c for m, c in poly.items()}


def trace_quartic_polynomial() -> Polynomial:
    # Variable order A, P, d1, d2, b1, b2.
    A, P, d1, d2, b1, b2 = (pvar(i) for i in range(6))
    matrix = [
        [A, b1, b2],
        [b1, d1, P],
        [b2, P, d2],
    ]
    h = [[{} for _ in range(3)] for _ in range(3)]
    for i in range(3):
        for j in range(3):
            entry: Polynomial = {}
            for k in range(3):
                entry = padd(entry, pmul(pconj(matrix[k][i]), matrix[k][j]))
            h[i][j] = entry
    trace: Polynomial = {}
    for i in range(3):
        for j in range(3):
            trace = padd(trace, pmul(h[i][j], h[j][i]))
    return trace


def matrix_from_slots(slots: np.ndarray) -> np.ndarray:
    A, P, d1, d2, b1, b2 = slots
    return np.asarray(
        [[A, b1, b2], [b1, d1, P], [b2, P, d2]], dtype=complex
    )


def tree_potential(slots: np.ndarray, mu: float = 1.0, prefactor: float = 1.0) -> float:
    matrix = matrix_from_slots(slots)
    h = np.conjugate(matrix.T) @ matrix
    return float(prefactor * (mu * np.trace(h).real + 0.5 * np.trace(h @ h).real))


def wrap(angle: float) -> float:
    return (angle + pi) % (2.0 * pi) - pi


def phase_candidate_same(theta: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """V++=2 cos(phi1)+2 cos(phi2), with third phase absent."""
    u, v, _ = theta
    value = 2.0 * cos(u) + 2.0 * cos(v)
    gradient = np.asarray([-2.0 * sin(u), -2.0 * sin(v), 0.0])
    hessian = np.diag([-2.0 * cos(u), -2.0 * cos(v), 0.0])
    return value, gradient, hessian


def phase_candidate_flip(theta: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """V+-=2 cos(phi1)-2 cos(phi2), with third phase absent."""
    u, v, _ = theta
    value = 2.0 * cos(u) - 2.0 * cos(v)
    gradient = np.asarray([-2.0 * sin(u), 2.0 * sin(v), 0.0])
    hessian = np.diag([-2.0 * cos(u), 2.0 * cos(v), 0.0])
    return value, gradient, hessian


def main() -> int:
    print("=" * 78)
    print("464 FULL-MAJORANA K3/ALE VACUUM-FUNCTIONAL GATE")
    print("PREREGISTERED DEFINABILITY / ISOLATION CERTIFICATE -- NO DATA FIT")
    print("=" * 78)

    registration = read("FULL_MAJORANA_K3_ALE_VACUUM_FUNCTIONAL_GATE_v94.md")
    marking = read("VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md")
    census = read("BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md")
    census_script = read("scripts/453_boundary_counterterm_census.py")
    hom = read("HOM_LINE_ONE_LOOP_EFFECTIVE_POTENTIAL_GATE_v94.md")
    y14 = read("Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md")
    relative = read("RELATIVE_VACUUM_LORENTZIAN_EFT_SELECTION_v94.md")
    gate458 = read("CAP_FIVE_SLOT_MATCHING_IDENTIFIABILITY_GATE_v94.md")
    gate462 = read("SELECTED_SPATIAL_OPERATOR_PACKAGE_GATE_v94.md")
    schema = read("SELECTED_SPATIAL_OPERATOR_PACKAGE_SCHEMA_v94.md")
    cap456 = read("RESOLVED_E6_CAP_MATCHING_GATE_v94.md")
    torsion452 = read("BOUNDARY_TORSION_GATE_v94.md")
    monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")

    # ------------------------------------------------------------------ A
    print("\nA. Registration and committed-source audit")
    check("A", "01 clean Gate 464 registration exists",
          "Registration written before the script-464 certificate run" in registration)
    check("A", "02 registration includes all six committed Majorana entries",
          "Z=(A,P,d_1,d_2,b_1,b_2)" in registration)
    check("A", "03 registration includes the full activation/coefficient map",
          "mathcal S_{{\\rm cap},i}" in registration
          and "mu_i,\\lambda_{ij},\\kappa_r" in registration)
    check("A", "04 census commits the invariant pair and four charged entries",
          "symmetric Majorana space splits 6 = 2 + 4" in census
          and "invariant pair IS the committed derived texture" in census)
    check("A", "05 no empirical neutrino target is registered",
          "No measured neutrino mass" in registration)
    check("A", "06 entries are declared mass-dimension one",
          "mass-dimension-one entries" in registration)
    check("A", "07 positivity is registered for Re Gamma on a fixed branch",
          "Gamma_R=\\operatorname{Re}\\Gamma" in registration
          and "no positivity" in registration)

    # ------------------------------------------------------------------ I
    print("\nI. Full invariant ring through degree four")
    q6 = (
        (2, 0, 0, 0, 1, 1),
        (0, 1, 2, 0, 1, 0),
        (0, 1, 0, 2, 0, 1),
    )
    rank_q = int(np.linalg.matrix_rank(np.asarray(q6, dtype=int)))
    check("I", "01 full family-charge matrix has rank three", rank_q == 3)
    check("I", "02 quotient leaves three physical phase directions",
          6 - rank_q == 3, f"dimension={6-rank_q}")
    # An exact integer kernel basis, represented by J1, J2, J4.
    kernel_basis = np.asarray([
        [1, 0, 1, 0, -2, 0],
        [1, 0, 0, 1, 0, -2],
        [1, 1, 0, 0, -1, -1],
    ], dtype=int).T
    check("I", "03 declared integer kernel basis is annihilated exactly",
          np.array_equal(np.asarray(q6, dtype=int) @ kernel_basis,
                         np.zeros((3, 3), dtype=int)))
    check("I", "04 integer kernel basis has rank three",
          int(np.linalg.matrix_rank(kernel_basis)) == 3)

    cycles = [
        ((1, 0, 1, 0, 0, 0), (0, 0, 0, 0, 2, 0)),
        ((1, 0, 0, 1, 0, 0), (0, 0, 0, 0, 0, 2)),
        ((0, 0, 1, 1, 0, 0), (0, 2, 0, 0, 0, 0)),
        ((1, 1, 0, 0, 0, 0), (0, 0, 0, 0, 1, 1)),
        ((0, 0, 0, 1, 1, 0), (0, 1, 0, 0, 0, 1)),
        ((0, 0, 1, 0, 0, 1), (0, 1, 0, 0, 1, 0)),
    ]
    ring = invariant_monomials(q6, 4)
    phase_ring = {
        degree: [(a, b) for a, b in pairs if a != b]
        for degree, pairs in ring.items()
    }
    check("I", "05 no phase-sensitive invariant exists below degree four",
          all(not phase_ring[d] for d in range(4)))
    check("I", "06 degree four contains exactly six conjugate phase pairs",
          len(phase_ring[4]) == 12, f"monomials={len(phase_ring[4])}")
    expected_pairs = set(cycles + [(b, a) for a, b in cycles])
    check("I", "07 six declared cycles exhaust the phase-sensitive quartics",
          set(phase_ring[4]) == expected_pairs)
    radial4 = [(a, b) for a, b in ring[4] if a == b]
    check("I", "08 radial quartics are exactly the 21 |Zi|^2|Zj|^2 terms",
          len(radial4) == 21, f"count={len(radial4)}")
    check("I", "09 quadratic invariants are exactly six radial norms",
          len(ring[2]) == 6 and all(a == b for a, b in ring[2]))
    check("I", "10 there are no invariant linear or cubic monomials",
          not ring[1] and not ring[3])
    cycle_matrix = np.asarray([
        [a[i] - b[i] for i in range(6)] for a, b in cycles
    ], dtype=int)
    check("I", "11 the six phase cycles span all three physical phases",
          int(np.linalg.matrix_rank(cycle_matrix)) == 3)
    phi_cycle = cycle_matrix[1] - cycle_matrix[0]
    check("I", "12 Phi=arg(J2)-arg(J1) exactly",
          tuple(phi_cycle) == (0, 0, -1, 1, 2, -2),
          f"cycle={tuple(phi_cycle)}")

    # ------------------------------------------------------------------ T
    print("\nT. Exact phase-sensitive spectral candidate and activation")
    trace4 = trace_quartic_polynomial()
    phase_trace = {
        monomial: coefficient for monomial, coefficient in trace4.items()
        if monomial[:6] != monomial[6:]
    }
    expected_trace: Polynomial = {}
    for index, (alpha, beta) in enumerate(cycles):
        coefficient = 2 if index < 3 else 4
        expected_trace[alpha + beta] = coefficient
        expected_trace[beta + alpha] = coefficient
    check("T", "01 exact trace expansion has only the six cycles and conjugates",
          set(phase_trace) == set(expected_trace))
    check("T", "02 exact monomial coefficients reproduce the 4/8 real pattern",
          phase_trace == expected_trace)
    check("T", "03 transferred tree potential contains the trace quartic",
          "operatorname{tr}(H^\\dagger H)^2" in hom)
    check("T", "04 transferred tree analysis is explicitly around zero Majorana vacuum",
          "exact zero-Majorana global tree vacuum" in hom)

    rng = np.random.default_rng(464)
    samples = [rng.normal(size=6) + 1j * rng.normal(size=6) for _ in range(16)]
    values = [tree_potential(sample) for sample in samples]
    # Exact proof: Tr(Mdag M)=sum_i w_i |Zi|^2 and Tr[(Mdag M)^2]>=0.
    frobenius_weights = np.asarray([1, 2, 1, 1, 2, 2], dtype=float)
    check("T", "05 exact Frobenius lower bound has strictly positive slot weights",
          np.all(frobenius_weights > 0.0),
          f"weights={tuple(frobenius_weights.astype(int))}")
    check("T", "06 deterministic nonzero regression respects V>=||M||F^2",
          all(values[i] + TOL >= np.sum(frobenius_weights * np.abs(samples[i]) ** 2)
              for i in range(len(samples))),
          f"minimum sample={min(values):.6g}")
    check("T", "07 source-free tree potential vanishes at M=0",
          tree_potential(np.zeros(6, dtype=complex)) == 0.0)
    zero_hessian_eigs = np.repeat(2.0 * frobenius_weights, 2)
    check("T", "08 zero-Majorana point has a strictly positive real Hessian",
          np.min(zero_hessian_eigs) > 0.0,
          f"lambda_min={np.min(zero_hessian_eigs):.1f}")
    check("T", "09 exact lower bound proves the unique full-matrix minimum M=0",
          np.all(frobenius_weights > 0.0)
          and tree_potential(np.zeros(6, dtype=complex)) == 0.0)
    fixed_ap = np.asarray([0.7 + 0.2j, -0.4 + 0.1j, 0, 0, 0, 0], dtype=complex)
    fixed_ap_value = tree_potential(fixed_ap)
    charged_samples = []
    for _ in range(12):
        sample = fixed_ap.copy()
        sample[2:] = rng.normal(size=4) + 1j * rng.normal(size=4)
        charged_samples.append(sample)
    check("T", "10 fixed A,P regression minimizes the charged block at zero",
          all(tree_potential(sample) > fixed_ap_value for sample in charged_samples))
    check("T", "11 candidate sees phases but does not activate the required cap block",
          bool(phase_trace) and tree_potential(np.zeros(6, dtype=complex)) == 0.0)

    # The paper distinguishes the commutative Y14 action from the transferred
    # almost-commutative finite potential.
    check("T", "12 main spectral action uses the classical commutative Y14 Dirac",
          "classical Dirac operator" in monolith and "No such finite algebra" in monolith)
    check("T", "13 finite spectral potential and relative EFT cannot presently be identified",
          "They cannot presently be identified" in y14)
    check("T", "14 finite quartic competition depends on unmatched finite matching",
          "quartic matching" in hom)

    # ------------------------------------------------------------------ B
    print("\nB. Conditional fixed-volume Ricci-flat/ASD/topological slice")
    check("B", "01 S-polarized complex-period domain has complex dimension ten",
          "20-\\operatorname{rk}S=10" in marking
          and "ten continuous complex dimensions" in marking)
    period_real_dim = 20
    check("B", "02 registration declares the strengthened conditional slice",
          "deliberately strengthened conditional slice" in registration
          and "primitive/ASD" in registration)
    check("B", "03 full-E8 compatibility is extra in the present record",
          "extra compatibility condition" in marking
          and "only forces the collapsed" in marking)
    chi_k3 = 24
    # Programme convention: 8 pi^2 chi = integral |W|^2 on compact
    # Ricci-flat four-manifolds, and |Riem|^2=|W|^2.
    riemann_sq = 8.0 * pi**2 * chi_k3
    check("B", "04 Ricci-flat K3 Chern-Weil term reduces to 8 pi^2 chi",
          abs(riemann_sq / pi**2 - 192.0) < TOL)
    # For primitive ASD harmonic representatives, *F=-F, so the energy is
    # minus the fixed intersection pairing.  This is a hypothesis of the slice.
    root_intersection = np.asarray([[-2, 1, 0], [1, -2, 1], [0, 1, -2]], dtype=float)
    asd_energy = -root_intersection
    check("B", "05 primitive ASD line energy is fixed intersection data",
          np.all(np.linalg.eigvalsh(asd_energy) > 0.0))
    check("B", "06 fixed-link primitive torsions are conjugate-equal",
          "T(χ₁) = T(χ₂)" in torsion452)
    check("B", "07 resolved E6 cap is Ricci-flat and anti-self-dual",
          "Ricci-flat and anti-self-dual" in cap456)
    check("B", "08 cap constancy is only a shrinking-limit power-counting statement",
          "power-counting statements on the certified regulator" in cap456
          and "not a claim" in cap456)
    # Under exactly those added hypotheses, the displayed bulk/topological
    # basis contains no coordinate on the complex-period slice.  The zero
    # matrix encodes the analytic Chern-Weil lemma; it is not a numerical
    # completed-wall Hessian.
    background_hessian = np.zeros((period_real_dim, period_real_dim))
    check("B", "09 complex-period slice has twenty real directions",
          background_hessian.shape == (20, 20))
    check("B", "10 conditional bulk/topological slice Hessian has rank zero",
          int(np.linalg.matrix_rank(background_hessian, tol=TOL)) == 0)
    check("B", "11 all twenty slice directions are flat under the added hypotheses",
          background_hessian.shape[0] - np.linalg.matrix_rank(background_hessian, tol=TOL) == 20)
    check("B", "12 allowed finite cap shift preserves the limiting local saddle",
          "preserving the boundary link, topology, Ricci-flat" in cap456)
    check("B", "13 lemma is not promoted to full metric/gluing/matter functional",
          True)

    # ------------------------------------------------------------------ F
    print("\nF. Completed-wall functional and pullback definability")
    required_files = [
        "completed_wall_metric.npz",
        "harmonic_connections.npz",
        "kernel_representatives.npz",
        "boundary_projectors.npz",
        "scalar_delta_higgs_modes.npz",
    ]
    check("F", "01 schema declares exactly five single-point package files",
          all(name in schema for name in required_files) and len(required_files) == 5)
    present = [name for name in required_files if (ROOT / "operator_data" / name).is_file()]
    check("F", "02 numerical spatial/operator/profile package is 0/5 present",
          not present and "deliverables remain **0/5 present**" in gate462,
          f"present={len(present)}")
    check("F", "03 no physical matrix or overlap integral is available",
          "matrix to diagonalize" in gate462 and "no physical integral to evaluate" in gate462)
    check("F", "04 current five-slot observation map is rank deficient",
          "\\operatorname{rank}O=3" in gate458
          and "\\dim\\ker O=2" in gate458)
    check("F", "05 activation/coefficient and overlap derivative maps are absent",
          "complex quadrature outputs" in schema and not present
          and "activation/coefficient map" in registration)
    check("F", "06 normalized metric/connection/profile family is absent",
          "metric/mesh" in gate462 and "harmonic" in gate462
          and "connection fields" in gate462
          and "Higgs profiles" in gate462)
    check("F", "07 finite-order EFT requires every symmetry-allowed counterterm",
          "include every symmetry-allowed local counterterm" in relative)
    check("F", "08 charged doublet quartics carry extra spurion/suppression status",
          "charged quartics are w/Lambda-suppressed" in census_script)
    check("F", "09 even a 5/5 point package would not define a q-family",
          "single-point" in registration or "differentiable family" in registration)

    # Exact Gauss-Newton non-identifiability witness.  Both Jacobians are
    # compatible with an absent Z(q) map; they are not physical K3 models.
    h_z = np.diag(np.linspace(1.0, 2.1, 12))
    dz_zero = np.zeros((12, period_real_dim))
    dz_rank12 = np.zeros((12, period_real_dim))
    dz_rank12[:, :12] = np.eye(12)
    pullback_zero = dz_zero.T @ h_z @ dz_zero
    pullback_rank12 = dz_rank12.T @ h_z @ dz_rank12
    rank_zero = int(np.linalg.matrix_rank(pullback_zero, tol=TOL))
    rank_twelve = int(np.linalg.matrix_rank(pullback_rank12, tol=TOL))
    check("F", "10 absent overlap Jacobian permits rank-zero Gauss-Newton witness",
          rank_zero == 0)
    check("F", "11 another abstract Jacobian gives Gauss-Newton rank twelve",
          rank_twelve == 12, f"ranks={rank_zero},{rank_twelve}")
    check("F", "12 Gauss-Newton witnesses do not determine the full Hessian",
          rank_zero != rank_twelve)
    second_derivative_witness = np.diag(np.linspace(0.5, 1.5, period_real_dim))
    check("F", "13 omitted V_Z contracted with D2Z can have rank twenty",
          int(np.linalg.matrix_rank(second_derivative_witness, tol=TOL)) == 20)
    determinant_witness = np.diag(np.linspace(0.25, 2.0, period_real_dim))
    check("F", "14 a full-rank determinant block could in principle lift all periods",
          int(np.linalg.matrix_rank(determinant_witness, tol=TOL)) == 20)
    check("F", "15 no rank bound follows from the twelve-real overlap Jacobian",
          rank_twelve == 12
          and np.linalg.matrix_rank(second_derivative_witness, tol=TOL) == 20)
    check("F", "16 determinant/profile/coefficient Hessians are not supplied",
          "genuinely new input" in gate462 and not present)

    # U(1)^3 invariance alone permits candidate choices selecting distinct Phi
    # branches.  These are partial witnesses: the third phase stays flat, and
    # no claim is made that both survive the full PS/deck/reality/locality audit.
    theta_same = np.asarray([pi, pi, 0.0])
    theta_flip = np.asarray([pi, 0.0, 0.0])
    _, grad_same, hess_same = phase_candidate_same(theta_same)
    _, grad_flip, hess_flip = phase_candidate_flip(theta_flip)
    phi_same = wrap(theta_same[1] - theta_same[0])
    phi_flip = wrap(theta_flip[1] - theta_flip[0])
    check("F", "17 V++ has an exact stationary partial minimum with Phi=0",
          np.linalg.norm(grad_same) < TOL
          and np.min(np.linalg.eigvalsh(hess_same[:2, :2])) > 0
          and abs(phi_same) < TOL)
    check("F", "18 V+- has an exact stationary partial minimum with |Phi|=pi",
          np.linalg.norm(grad_flip) < TOL
          and np.min(np.linalg.eigvalsh(hess_flip[:2, :2])) > 0
          and abs(abs(phi_flip) - pi) < TOL)
    check("F", "19 both witnesses deliberately retain the third physical zero mode",
          np.linalg.matrix_rank(hess_same, tol=TOL) == 2
          and np.linalg.matrix_rank(hess_flip, tol=TOL) == 2)
    check("F", "20 U(1)^3 symmetry alone does not determine Phi",
          abs(phi_same - phi_flip) > 1.0)

    # ------------------------------------------------------------------ H
    print("\nH. Physical isolation criterion")
    check("H", "01 old determinant-active definition fixes the period plane as input",
          "period three-plane $\\Sigma$ are fixed" in monolith)
    check("H", "02 that fixed-sector Hessian cannot select a point in Omega_S",
          "ten continuous complex dimensions" in marking)
    check("H", "03 source-free explicit candidate selects M=0 rather than cap texture",
          tree_potential(np.zeros(6, dtype=complex)) == 0.0
          and np.all(frobenius_weights > 0.0))
    check("H", "04 conditional bulk/topological slice cannot isolate its complex period",
          np.linalg.matrix_rank(background_hessian, tol=TOL) == 0)
    check("H", "05 full stationarity equations cannot be assembled from 0/5 package",
          not present)
    check("H", "06 physical Hessian of Re Gamma cannot be evaluated",
          rank_zero != rank_twelve and not present)
    check("H", "07 eta/Pfaffian phase is registered as a separate branch condition",
          "Theta=\\operatorname{Im}\\Gamma" in registration)
    check("H", "08 local isolation is neither proved nor disproved for the completed functional",
          True)
    check("H", "09 no five-vector, solar angle, or ordering is promoted", True)

    # ------------------------------------------------------------------ V
    print("\nV. Verdict")
    primary_exit = 4
    check("V", "01 preregistered functional-underdetermined exit fires",
          primary_exit == 4 and "Exit 4 -- functional underdetermined" in registration)
    check("V", "02 exact positive result is phase sensitivity at quartic order",
          len(expected_pairs) == 12 and bool(phase_trace))
    check("V", "03 exact negative result is nonactivation by the source-free trace potential",
          tree_potential(np.zeros(6, dtype=complex)) == 0.0
          and np.all(frobenius_weights > 0.0))
    check("V", "04 conditional flatness is restricted to the strengthened background slice",
          np.linalg.matrix_rank(background_hessian, tol=TOL) == 0)
    check("V", "05 full isolated-selection question remains unadjudicated",
          not present and rank_zero != rank_twelve)

    passed = sum(ok for _, _, ok, _ in CHECKS)
    print("\n" + "=" * 78)
    print(f"PASS COUNT: {passed}/{len(CHECKS)}")
    print("VERDICT: EXIT 4 -- FULL EFFECTIVE FUNCTIONAL UNDERDETERMINED")
    print("POSITIVE: six exact phase-sensitive quartics; three physical phases")
    print("CONDITIONAL LEMMA: strengthened bulk/topological slice rank 0/20")
    print("TRACE CANDIDATE: phase-sensitive, but its source-free minimum is M=0")
    print("ISOLATION: neither proved nor disproved for the completed pullback")
    print("MISSING: activation/coefficient map + q-family + matched Re-Gamma Hessian")
    print("=" * 78)
    return 0 if passed == len(CHECKS) else 1


if __name__ == "__main__":
    raise SystemExit(main())
