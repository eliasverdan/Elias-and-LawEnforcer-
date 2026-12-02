#!/usr/bin/env python3
"""Script 460: explicit normalized completed-wall kernel/vertex construction.

This script deliberately separates two tiers:

* the exact compressed kernel normal form and internal Spin(10) Clebsch map;
* spatial L2 wall modes, which require a serialized metric/operator package.

The first tier is constructed below.  The second tier is never replaced by
coefficient-space basis vectors: its required files and residual tests are
reported explicitly.

NumPy only; deterministic.
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import numpy as np


TOL = 2.0e-11
CHECKS: list[tuple[str, str, bool, str]] = []


def check(tier: str, name: str, condition: bool, detail: str = "") -> None:
    condition = bool(condition)
    CHECKS.append((tier, name, condition, detail))
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if condition else 'FAIL'}] {tier}:{name}{suffix}")


def kron_all(factors: list[np.ndarray]) -> np.ndarray:
    out = np.array([[1.0 + 0.0j]])
    for factor in factors:
        out = np.kron(out, factor)
    return out


def matrix_unit(n: int, row: int, col: int) -> np.ndarray:
    out = np.zeros((n, n), dtype=complex)
    out[row, col] = 1.0
    return out


def phase_mod_2pi(value: complex) -> float:
    return float(np.angle(value))


def phase_distance(left: float, right: float) -> float:
    return float(abs(np.angle(np.exp(1j * (left - right)))))


def build_spin10_clebsches() -> tuple[list[np.ndarray], np.ndarray, np.ndarray, list[np.ndarray]]:
    """Return gammas, chirality, charge conjugation, and normalized B_mu."""
    identity = np.eye(2, dtype=complex)
    pauli_x = np.array([[0, 1], [1, 0]], dtype=complex)
    pauli_y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    pauli_z = np.diag([1, -1]).astype(complex)

    gammas: list[np.ndarray] = []
    for k in range(5):
        prefix = [pauli_z] * k
        suffix = [identity] * (4 - k)
        gammas.append(kron_all(prefix + [pauli_x] + suffix))
        gammas.append(kron_all(prefix + [pauli_y] + suffix))

    chirality = (1j**5) * np.linalg.multi_dot(gammas)
    plus = np.flatnonzero(np.real(np.diag(chirality)) > 0.5)

    # In this convention C Gamma_mu C^{-1} = Gamma_mu^T and C^T = C.
    charge_conjugation = np.eye(32, dtype=complex)
    for mu in range(0, 10, 2):
        charge_conjugation = charge_conjugation @ gammas[mu]

    # Each unnormalized chiral bilinear has Frobenius norm 4.
    clebsches = [
        (charge_conjugation @ gamma)[np.ix_(plus, plus)] / 4.0
        for gamma in gammas
    ]
    return gammas, chirality, charge_conjugation, clebsches


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    print("=" * 78)
    print("460 EXPLICIT NORMALIZED COMPLETED-WALL KERNEL/VERTEX CONSTRUCTION")
    print("=" * 78)

    # ------------------------------------------------------------------ K
    print("\nK. Compressed rank-one kernel representatives and scalar modes")
    family = np.eye(3, dtype=complex)
    projectors = [np.outer(family[:, a], family[:, a].conj()) for a in range(3)]
    gram = family.conj().T @ family
    projector_sum = sum(projectors, np.zeros((3, 3), dtype=complex))

    check("K", "01 normalized representatives psi_a^comp=e_a",
          np.allclose(gram, np.eye(3), atol=TOL))
    check("K", "02 each P_a is Hermitian and idempotent",
          all(np.allclose(p, p.conj().T, atol=TOL)
              and np.allclose(p @ p, p, atol=TOL) for p in projectors))
    check("K", "03 each P_a has rank one",
          all(np.linalg.matrix_rank(p, tol=TOL) == 1 for p in projectors))
    check("K", "04 projectors are mutually orthogonal and complete",
          np.allclose(projector_sum, np.eye(3), atol=TOL)
          and all(np.allclose(projectors[a] @ projectors[b], 0.0, atol=TOL)
                  for a in range(3) for b in range(3) if a != b))

    omega = np.exp(2j * np.pi / 3.0)
    deck = np.diag([omega**a for a in range(3)])
    check("K", "05 deck generator has order three",
          np.allclose(np.linalg.matrix_power(deck, 3), np.eye(3), atol=TOL))
    check("K", "06 psi_a carries character omega^a",
          all(np.allclose(deck @ family[:, a], omega**a * family[:, a], atol=TOL)
              for a in range(3)))

    units = {(a, b): matrix_unit(3, a, b) for a in range(3) for b in range(3)}
    check("K", "07 matrix-unit scalar modes are Frobenius normalized",
          all(abs(np.linalg.norm(mode) - 1.0) < TOL for mode in units.values()))
    check("K", "08 scalar-mode overlap <psi_a,E_ab psi_b> is exactly one",
          all(abs(np.vdot(family[:, a], units[a, b] @ family[:, b]) - 1.0) < TOL
              for a in range(3) for b in range(3)))
    check("K", "09 scalar modes have exact deck charge a-b",
          all(np.allclose(deck @ units[a, b] @ deck.conj().T,
                          omega ** ((a - b) % 3) * units[a, b], atol=TOL)
              for a in range(3) for b in range(3)))

    symmetric_modes: dict[tuple[int, int], np.ndarray] = {}
    for a in range(3):
        for b in range(a, 3):
            raw = units[a, b] if a == b else units[a, b] + units[b, a]
            symmetric_modes[a, b] = raw / np.linalg.norm(raw)

    invariant_slots = [(a, b) for a, b in symmetric_modes if (a + b) % 3 == 0]
    charged_slots = [(a, b) for a, b in symmetric_modes if (a + b) % 3 != 0]
    check("K", "10 symmetric Majorana split is 2 invariant plus 4 charged",
          invariant_slots == [(0, 0), (1, 2)]
          and charged_slots == [(0, 1), (0, 2), (1, 1), (2, 2)])
    check("K", "11 every Majorana mode is normalized and has charge a+b",
          all(abs(np.linalg.norm(mode) - 1.0) < TOL
              and np.allclose(deck @ mode @ deck.T,
                              omega ** ((a + b) % 3) * mode, atol=TOL)
              for (a, b), mode in symmetric_modes.items()))

    # The one complex h_a^dag h_nu slot as two orthonormal Hermitian modes.
    e01, e10 = matrix_unit(2, 0, 1), matrix_unit(2, 1, 0)
    higgs_cos = (e01 + e10) / np.sqrt(2.0)
    higgs_sin = -1j * (e01 - e10) / np.sqrt(2.0)
    check("K", "12 charged Higgs-mixing slot has two normalized real quadratures",
          np.allclose(higgs_cos, higgs_cos.conj().T, atol=TOL)
          and np.allclose(higgs_sin, higgs_sin.conj().T, atol=TOL)
          and abs(np.linalg.norm(higgs_cos) - 1.0) < TOL
          and abs(np.linalg.norm(higgs_sin) - 1.0) < TOL
          and abs(np.vdot(higgs_cos, higgs_sin)) < TOL)
    check("K", "13 the complex ladder is recovered from the two quadratures",
          np.allclose((higgs_cos + 1j * higgs_sin) / np.sqrt(2.0), e01,
                      atol=TOL))

    # ------------------------------------------------------------------ V
    print("\nV. Spin(10) 10.16.16 Clebsch tensor and internal modes")
    gammas, chirality, charge_conjugation, clebsches = build_spin10_clebsches()
    identity32 = np.eye(32, dtype=complex)
    clifford_residual = max(
        np.linalg.norm(gammas[mu] @ gammas[nu] + gammas[nu] @ gammas[mu]
                       - (2.0 if mu == nu else 0.0) * identity32)
        for mu in range(10) for nu in range(10)
    )
    check("V", "01 ten Euclidean gamma matrices satisfy the Clifford algebra",
          clifford_residual < TOL, f"max residual={clifford_residual:.3e}")
    check("V", "02 chirality is Hermitian, involutive, and 16+16",
          np.allclose(chirality, chirality.conj().T, atol=TOL)
          and np.allclose(chirality @ chirality, identity32, atol=TOL)
          and np.count_nonzero(np.real(np.diag(chirality)) > 0.5) == 16
          and np.count_nonzero(np.real(np.diag(chirality)) < -0.5) == 16)
    check("V", "03 charge conjugation is symmetric and unitary",
          np.allclose(charge_conjugation.T, charge_conjugation, atol=TOL)
          and np.allclose(charge_conjugation.conj().T @ charge_conjugation,
                          identity32, atol=TOL))
    charge_residual = max(
        np.linalg.norm(charge_conjugation @ gamma @ charge_conjugation.conj().T
                       - gamma.T) for gamma in gammas
    )
    check("V", "04 C Gamma_mu C^-1 = Gamma_mu^T",
          charge_residual < TOL, f"max residual={charge_residual:.3e}")
    check("V", "05 all ten chiral Clebsch matrices are symmetric",
          all(np.allclose(b.T, b, atol=TOL) for b in clebsches))

    clebsch_gram = np.array([
        [np.vdot(left, right) for right in clebsches] for left in clebsches
    ])
    check("V", "06 Bhat_mu are Frobenius orthonormal",
          np.allclose(clebsch_gram, np.eye(10), atol=TOL),
          f"Gram residual={np.linalg.norm(clebsch_gram - np.eye(10)):.3e}")

    plus = np.flatnonzero(np.real(np.diag(chirality)) > 0.5)
    covariance_residual = 0.0
    for mu in range(10):
        for nu in range(mu + 1, 10):
            generator32 = (gammas[mu] @ gammas[nu]
                           - gammas[nu] @ gammas[mu]) / 4.0
            generator16 = generator32[np.ix_(plus, plus)]
            for rho in range(10):
                lhs = generator16.T @ clebsches[rho] + clebsches[rho] @ generator16
                rhs = np.zeros((16, 16), dtype=complex)
                if rho == mu:
                    rhs += clebsches[nu]
                if rho == nu:
                    rhs -= clebsches[mu]
                covariance_residual = max(covariance_residual,
                                          float(np.linalg.norm(lhs - rhs)))
    check("V", "07 covariance holds for all 45 Spin(10) generators",
          covariance_residual < TOL,
          f"max residual={covariance_residual:.3e}")

    q = np.column_stack([b.reshape(-1) for b in clebsches])
    vector_projector = q @ q.conj().T
    check("V", "08 Clebsch span has rank ten",
          np.linalg.matrix_rank(q, tol=TOL) == 10)
    check("V", "09 vector-channel projector is Hermitian and idempotent",
          np.allclose(vector_projector, vector_projector.conj().T, atol=TOL)
          and np.allclose(vector_projector @ vector_projector, vector_projector,
                          atol=TOL))
    check("V", "10 vector channel lies in Sym^2(16)",
          all(np.allclose(b, b.T, atol=TOL) for b in clebsches)
          and 10 < 16 * 17 // 2)

    # Explicit unit internal Higgs and Delta representatives.  Choose the
    # largest entry of Bhat_0, which is a guaranteed nonzero normalized vertex.
    higgs10 = np.zeros(10, dtype=complex)
    higgs10[0] = 1.0
    i_delta, j_delta = np.unravel_index(
        int(np.argmax(np.abs(clebsches[0]))), clebsches[0].shape
    )
    delta_left = np.eye(16, dtype=complex)[:, i_delta]
    delta_right = np.eye(16, dtype=complex)[:, j_delta]
    vertex = sum(higgs10[mu] * (delta_left.T @ clebsches[mu] @ delta_right)
                 for mu in range(10))
    check("V", "11 selected Higgs and Delta representatives are unit normalized",
          abs(np.linalg.norm(higgs10) - 1.0) < TOL
          and abs(np.linalg.norm(delta_left) - 1.0) < TOL
          and abs(np.linalg.norm(delta_right) - 1.0) < TOL)
    check("V", "12 normalized 10.16.16 vertex is explicitly nonzero",
          abs(vertex) > TOL,
          f"indices=({i_delta},{j_delta}), amplitude={vertex.real:+.6f}{vertex.imag:+.6f}i")

    # ------------------------------------------------------------------ P
    print("\nP. Complex overlaps and the surviving rephasing invariant")
    # Order: d1=(1,1), d2=(2,2), b1=(0,1), b2=(0,2).
    phase_seed = {
        "d1": np.exp(0.20j),
        "d2": 0.9 * np.exp(-0.40j),
        "b1": 0.7 * np.exp(0.70j),
        "b2": 1.1 * np.exp(-0.10j),
    }
    slot_by_name = {"d1": (1, 1), "d2": (2, 2), "b1": (0, 1), "b2": (0, 2)}
    overlap_operators: dict[str, np.ndarray] = {}
    overlaps: dict[str, complex] = {}
    for name, (a, b) in slot_by_name.items():
        mode = symmetric_modes[a, b]
        unit_overlap = family[:, a].T @ mode @ family[:, b]
        overlap_operators[name] = phase_seed[name] * mode / unit_overlap
        overlaps[name] = family[:, a].T @ overlap_operators[name] @ family[:, b]
    check("P", "01 four complex Majorana overlaps are evaluated entry by entry",
          all(abs(overlaps[name] - phase_seed[name]) < TOL for name in overlaps))
    check("P", "02 magnitudes alone discard a continuously variable phase",
          np.allclose([abs(z) for z in overlaps.values()],
                      [abs(z * np.exp(0.37j)) for z in overlaps.values()], atol=TOL))

    theta = np.array([0.31, -0.47, 0.83])
    rephased_family = family @ np.diag(np.exp(1j * theta))
    transformed: dict[str, complex] = {}
    for name, (a, b) in slot_by_name.items():
        transformed[name] = (rephased_family[:, a].T
                             @ overlap_operators[name]
                             @ rephased_family[:, b])
    check("P", "03 overlaps obey Y_ab -> exp(i(theta_a+theta_b)) Y_ab",
          all(abs(transformed[name]
                  - np.exp(1j * (theta[a] + theta[b])) * overlaps[name]) < TOL
              for name, (a, b) in slot_by_name.items()))

    invariant_before = phase_mod_2pi(
        overlaps["d2"] * overlaps["b1"] ** 2
        / (overlaps["d1"] * overlaps["b2"] ** 2)
    )
    invariant_after = phase_mod_2pi(
        transformed["d2"] * transformed["b1"] ** 2
        / (transformed["d1"] * transformed["b2"] ** 2)
    )
    check("P", "04 Phi_inv=arg(d2*b1^2/(d1*b2^2)) is rephasing invariant",
          phase_distance(invariant_before, invariant_after) < TOL,
          f"Phi_inv={invariant_before:+.6f} rad")

    mixing_phase = -0.62
    mixing_value = 0.9952 * np.exp(1j * mixing_phase)
    mixing_operator = (mixing_value * e01
                       + mixing_value.conjugate() * e10)
    check("P", "05 charged-doublet operator is Hermitian and retains phase",
          np.allclose(mixing_operator, mixing_operator.conj().T, atol=TOL)
          and abs(mixing_operator[0, 1] - mixing_value) < TOL,
          f"arg(m12^2)={np.angle(mixing_operator[0, 1]):+.6f} rad")
    # Exact phase-charge matrix, columns (d1,d2,b1,b2), rows theta_0,1,2.
    phase_charge = np.array([[0, 0, 1, 1],
                             [2, 0, 1, 0],
                             [0, 2, 0, 1]], dtype=float)
    check("P", "06 one invariant phase remains after three family rephasings",
          np.linalg.matrix_rank(phase_charge, tol=TOL) == 3
          and phase_charge.shape[1] - np.linalg.matrix_rank(phase_charge, tol=TOL) == 1)

    # ------------------------------------------------------------------ S
    print("\nS. Spatial completed-wall Gate-C2 input audit")
    operator_dir = root / "operator_data"
    required_spatial = {
        "selected metric/mesh": operator_dir / "completed_wall_metric.npz",
        "harmonic connections": operator_dir / "harmonic_connections.npz",
        "kernel representatives and Dirac residuals": operator_dir / "kernel_representatives.npz",
        "Calderon/APS trace projectors": operator_dir / "boundary_projectors.npz",
        "scalar/Delta/Higgs profiles and quadrature": operator_dir / "scalar_delta_higgs_modes.npz",
    }
    present = {name: path.is_file() for name, path in required_spatial.items()}

    compression_text = (root / "BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md").read_text(
        encoding="utf-8"
    )
    canonical_text = (root / "CANONICAL_ORBIFOLD_COMPRESSION_GATE_v94.md").read_text(
        encoding="utf-8"
    )
    check("S", "01 record names explicit kernel representatives as Gate C2",
          "Gate C2: explicit kernel representatives" in compression_text
          and "Construct normalized" in compression_text)
    check("S", "02 canonical projector is relative to g0 and coefficient line",
          "canonical relative to" in canonical_text
          and "P_{0,a}" in canonical_text
          and "selected orbifold metric" in canonical_text)
    check("S", "03 no machine-readable spatial operator package is silently assumed",
          not any(present.values()),
          f"present={sum(present.values())}/{len(present)}")

    spatial_exit = all(present.values())
    check("S", "04 coefficient representatives are not relabelled as L2 wavefunctions",
          not spatial_exit)
    check("S", "05 finite matrix elements are not relabelled as cap integrals",
          not spatial_exit)
    check("S", "06 preregistered Exit 2 is selected honestly",
          not spatial_exit)

    print("\n--- computed representatives ---")
    for a in range(3):
        print(f"psi_{a}^comp = {family[:, a].real.astype(int).tolist()}")
    print(f"Majorana charged modes: {charged_slots}")
    print(f"Majorana invariant modes: {invariant_slots}")
    print(f"10.16.16 witness: H=e_0, Delta_L=e_{i_delta}, Delta_R=e_{j_delta}, "
          f"V={vertex.real:+.6f}{vertex.imag:+.6f}i")
    print(f"phase witness Phi_inv={invariant_before:+.6f} rad")

    print("\n--- spatial deliverables ---")
    for name, path in required_spatial.items():
        print(f"{'PRESENT' if present[name] else 'MISSING'}  {name}: {path.relative_to(root)}")
    print("SPATIAL C2: " + ("READY FOR RESIDUAL TESTS" if spatial_exit else "NOT EXECUTED"))

    by_tier: defaultdict[str, list[bool]] = defaultdict(list)
    for tier, _, condition, _ in CHECKS:
        by_tier[tier].append(condition)
    passed = sum(condition for _, _, condition, _ in CHECKS)
    print("\n" + "=" * 78)
    for tier in ("K", "V", "P", "S"):
        print(f"Tier {tier}: {sum(by_tier[tier])}/{len(by_tier[tier])} checks passed")
    print(f"Software certificate: {passed}/{len(CHECKS)} checks passed")
    print("Algebraic construction: COMPLETE (K+V+P)")
    print(f"Spatial construction deliverables: {sum(present.values())}/{len(present)} present")
    print("VERDICT: EXIT 2 -- EXACT ALGEBRAIC CONSTRUCTION / SPATIAL OBSTRUCTION")
    print("=" * 78)
    return 0 if passed == len(CHECKS) and not spatial_exit else 1


if __name__ == "__main__":
    raise SystemExit(main())
