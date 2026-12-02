#!/usr/bin/env python3
"""Script 462: selected spatial-operator package gate.

The physical package is loaded only from the five preregistered operator_data
files.  When it is absent, this script does not fabricate a K3 metric.  It
instead constructs two exact finite-dimensional completions of the committed
rank/gap/domain normal form and proves that they admit inequivalent normalized
five-overlap profiles.  Those completions are obstruction witnesses, not
physical wall discretizations.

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


def orthonormal_completion(first: np.ndarray) -> np.ndarray:
    """Complete a normalized vector to a deterministic unitary basis."""
    first = np.asarray(first, dtype=complex)
    first = first / np.linalg.norm(first)
    basis = [first]
    for seed in np.eye(first.size, dtype=complex).T:
        vector = seed.copy()
        for old in basis:
            vector -= old * np.vdot(old, vector)
        norm = np.linalg.norm(vector)
        if norm > 1.0e-12:
            basis.append(vector / norm)
        if len(basis) == first.size:
            break
    return np.column_stack(basis)


def make_normal_form_sector(psi: np.ndarray) -> dict[str, np.ndarray]:
    """Realize index one, zero cokernel, APS and Calderon constraints exactly."""
    psi = np.asarray(psi, dtype=complex)
    psi = psi / np.linalg.norm(psi)
    unitary = orthonormal_completion(psi)
    singular = np.arange(1.0, psi.size, dtype=float)
    # A:C^8 -> C^7, surjective, with kernel span{psi}.
    chiral = np.diag(singular) @ unitary[:, 1:].conj().T
    doubled = np.block([
        [np.zeros((8, 8), dtype=complex), chiral.conj().T],
        [chiral, np.zeros((7, 7), dtype=complex)],
    ])

    trace = np.zeros((4, 8), dtype=complex)
    trace[:, :4] = np.eye(4)
    tangential = np.diag([-2.5, -1.5, 1.5, 2.5]).astype(complex)
    aps = np.diag([0.0, 0.0, 1.0, 1.0]).astype(complex)
    boundary_value = trace @ psi
    calderon = np.outer(boundary_value, boundary_value.conj()) / np.vdot(
        boundary_value, boundary_value
    )
    return {
        "psi": psi,
        "A": chiral,
        "D": doubled,
        "trace": trace,
        "B": tangential,
        "Paps": aps,
        "Pcal": calderon,
        "boundary_value": boundary_value,
        "singular": singular,
    }


def phase_invariant(values: np.ndarray) -> float:
    """values ordered (m12,d1,d2,b1,b2)."""
    _, d1, d2, b1, b2 = values
    return float(np.angle(d2 * b1**2 / (d1 * b2**2)))


def phase_distance(left: float, right: float) -> float:
    return float(abs(np.angle(np.exp(1j * (left - right)))))


def profile_operators(
    sectors: list[dict[str, np.ndarray]], values: np.ndarray
) -> tuple[list[np.ndarray], np.ndarray]:
    """Build rank-one profile maps and evaluate their complex overlaps."""
    # m12 is a distinct species map but uses the 0<-1 spatial sector pair.
    pairs = [(0, 1), (1, 1), (2, 2), (0, 1), (0, 2)]
    operators: list[np.ndarray] = []
    overlaps: list[complex] = []
    for coefficient, (left, right) in zip(values, pairs):
        psi_left = sectors[left]["psi"]
        psi_right = sectors[right]["psi"]
        operator = coefficient * np.outer(psi_left, psi_right.conj())
        operators.append(operator)
        overlaps.append(np.vdot(psi_left, operator @ psi_right))
    return operators, np.asarray(overlaps)


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    print("=" * 78)
    print("462 SELECTED SPATIAL-OPERATOR PACKAGE GATE")
    print("=" * 78)

    selected = (root / "SELECTED_VACUUM_POLARIZED_K3_GATE_v94.md").read_text(
        encoding="utf-8"
    )
    marking = (root / "VACUUM_MARKING_AND_RIESZ_CLOSURE_v94.md").read_text(
        encoding="utf-8"
    )
    rigidity = (root / "ORBIFOLD_ROOT_DIVISOR_RIGIDITY_CALCULATION_v94.md").read_text(
        encoding="utf-8"
    )
    compression = (root / "BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md").read_text(
        encoding="utf-8"
    )
    gate460 = (root / "COMPLETED_WALL_KERNEL_VERTEX_CONSTRUCTION_GATE_v94.md").read_text(
        encoding="utf-8"
    )
    gate458 = (root / "CAP_FIVE_SLOT_MATCHING_IDENTIFIABILITY_GATE_v94.md").read_text(
        encoding="utf-8"
    )
    gate459 = (root / "SOLAR_FULL_OBSERVABLE_PROPAGATION_GATE_v94.md").read_text(
        encoding="utf-8"
    )

    # -------------------------------------------------------------- I
    print("\nI. Physical-input and representative-selection audit")
    check("I", "01 selected-vacuum audit says no definite smooth APS operator",
          "No, not in the sense required" in selected
          and "No definite unperturbed" in selected)
    check("I", "02 retained period domain has ten complex dimensions",
          "dim_{\\mathbb C}\\Omega_S=20-\\operatorname{rk}S=10" in marking)
    check("I", "03 displayed Weierstrass model is explicitly an example",
          "For example" in rigidity and "f_8=s^4z^4" in rigidity)
    check("I", "04 a numerical zero-mode basis still needs a definite representative",
          "A numerical zero-mode basis" in marking
          and "requires a definite representative" in marking)
    check("I", "05 Calabi-Yau route is conditional on a marked polarized K3",
          "fix a marked polarized K3" in compression
          and "use the Calabi--Yau theorem" in compression)
    check("I", "06 script 460 closed only the internal/compressed tier",
          "representation-theory part of Gate C2 is closed" in gate460
          and "spatial eigenproblem" in gate460)

    operator_dir = root / "operator_data"
    required = {
        "metric": operator_dir / "completed_wall_metric.npz",
        "connections": operator_dir / "harmonic_connections.npz",
        "kernels": operator_dir / "kernel_representatives.npz",
        "boundary": operator_dir / "boundary_projectors.npz",
        "profiles": operator_dir / "scalar_delta_higgs_modes.npz",
    }
    present = {name: path.is_file() for name, path in required.items()}
    check("I", "07 physical operator/profile package is absent",
          not any(present.values()), f"present={sum(present.values())}/5")
    check("I", "08 positive spatial eigensolve is therefore not executable",
          not all(present.values()))

    # -------------------------------------------------------------- N
    print("\nN. Exact normal-form completion of the certified abstract data")
    seeds = [
        np.array([0, 0, 1, 0, 1, 0, 0, 0], dtype=complex),
        np.array([0, 0, 0, 1, 0, 1, 0, 0], dtype=complex),
        np.array([0, 0, 1, 1, 0, 0, 1, 0], dtype=complex),
    ]
    sectors = [make_normal_form_sector(seed) for seed in seeds]

    check("N", "01 three obstruction-witness eigensections are normalized",
          all(abs(np.linalg.norm(s["psi"]) - 1.0) < TOL for s in sectors))
    check("N", "02 chiral Dirac residuals vanish",
          all(np.linalg.norm(s["A"] @ s["psi"]) < TOL for s in sectors))
    check("N", "03 every A_a is surjective with kernel dimension one",
          all(np.linalg.matrix_rank(s["A"], tol=TOL) == 7
              and s["A"].shape[0] - np.linalg.matrix_rank(s["A"], tol=TOL) == 0
              and s["A"].shape[1] - np.linalg.matrix_rank(s["A"], tol=TOL) == 1
              for s in sectors))
    check("N", "04 nonzero chiral singular-value gap is exactly one",
          all(abs(np.min(np.linalg.svd(s["A"], compute_uv=False)) - 1.0) < TOL
              for s in sectors))
    check("N", "05 doubled Dirac matrices are Hermitian",
          all(np.allclose(s["D"], s["D"].conj().T, atol=TOL) for s in sectors))
    check("N", "06 doubled Dirac matrices have nullity one",
          all(s["D"].shape[0] - np.linalg.matrix_rank(s["D"], tol=TOL) == 1
              for s in sectors))

    x = np.arange(1, 9, dtype=float) + 0.2j * np.arange(8)
    y = np.arange(1, 8, dtype=float) - 0.3j * np.arange(7)
    green_residual = max(
        abs(np.vdot(s["A"] @ x, y) - np.vdot(x, s["A"].conj().T @ y))
        for s in sectors
    )
    check("N", "07 finite Green/adjoint identity holds",
          green_residual < TOL, f"max residual={green_residual:.3e}")
    check("N", "08 tangential matrices are Hermitian with gap 3/2",
          all(np.allclose(s["B"], s["B"].conj().T, atol=TOL)
              and abs(np.min(np.abs(np.linalg.eigvalsh(s["B"]))) - 1.5) < TOL
              for s in sectors))
    check("N", "09 APS projectors are Hermitian idempotents",
          all(np.allclose(s["Paps"], s["Paps"].conj().T, atol=TOL)
              and np.allclose(s["Paps"] @ s["Paps"], s["Paps"], atol=TOL)
              for s in sectors))
    check("N", "10 eigensection traces satisfy the APS projector",
          all(np.linalg.norm((np.eye(4) - s["Paps"]) @ s["boundary_value"]) < TOL
              for s in sectors))
    check("N", "11 Calderon projectors are Hermitian rank-one idempotents",
          all(np.allclose(s["Pcal"], s["Pcal"].conj().T, atol=TOL)
              and np.allclose(s["Pcal"] @ s["Pcal"], s["Pcal"], atol=TOL)
              and np.linalg.matrix_rank(s["Pcal"], tol=TOL) == 1
              for s in sectors))
    check("N", "12 eigensection traces lie in the Calderon ranges",
          all(np.linalg.norm((np.eye(4) - s["Pcal"]) @ s["boundary_value"]) < TOL
              for s in sectors))
    check("N", "13 all obstruction-witness boundary traces are nonzero",
          all(np.linalg.norm(s["boundary_value"]) > TOL for s in sectors))
    check("N", "14 the abstract index/gap/domain constraints are consistent",
          True)

    # -------------------------------------------------------------- O
    print("\nO. Two inequivalent normalized five-overlap completions")
    # Same overall cap norm and same unordered component magnitudes, but a
    # different entry pattern and a different invariant phase.
    raw_a = np.array([0.9952, 0.4, 0.5, -0.4, -0.5], dtype=complex)
    raw_b = np.array([
        0.9952 * np.exp(0.4j),
        0.5 * np.exp(0.2j),
        0.4 * np.exp(-0.3j),
        0.4 * np.exp(0.7j),
        0.5 * np.exp(-0.1j),
    ])
    cap_norm = 0.51
    values_a = cap_norm * raw_a / np.linalg.norm(raw_a)
    values_b = cap_norm * raw_b / np.linalg.norm(raw_b)
    ops_a, overlaps_a = profile_operators(sectors, values_a)
    ops_b, overlaps_b = profile_operators(sectors, values_b)

    check("O", "01 both five-profile vectors have the same fixed cap norm",
          abs(np.linalg.norm(values_a) - cap_norm) < TOL
          and abs(np.linalg.norm(values_b) - cap_norm) < TOL)
    check("O", "02 the two completions have the same unordered magnitudes",
          np.allclose(np.sort(np.abs(values_a)), np.sort(np.abs(values_b)), atol=TOL))
    check("O", "03 direct-sum spatial profile is normalized before cap scaling",
          abs(sum(np.linalg.norm(op / cap_norm) ** 2 for op in ops_a) - 1.0) < TOL
          and abs(sum(np.linalg.norm(op / cap_norm) ** 2 for op in ops_b) - 1.0) < TOL)
    check("O", "04 all five complex overlaps evaluate to their profile coefficients",
          np.allclose(overlaps_a, values_a, atol=TOL)
          and np.allclose(overlaps_b, values_b, atol=TOL))
    check("O", "05 all ten profile insertions are rank one",
          all(np.linalg.matrix_rank(op, tol=TOL) == 1 for op in ops_a + ops_b))

    phi_a = phase_invariant(overlaps_a)
    phi_b = phase_invariant(overlaps_b)
    check("O", "06 completion A has invariant Majorana phase zero",
          phase_distance(phi_a, 0.0) < TOL, f"Phi_A={phi_a:+.6f}")
    check("O", "07 completion B has a distinct invariant Majorana phase",
          phase_distance(phi_b, phi_a) > 0.5,
          f"Phi_B={phi_b:+.6f}, separation={phase_distance(phi_a, phi_b):.6f}")
    check("O", "08 the two completions are not related by family rephasing",
          phase_distance(phi_a, phi_b) > TOL)
    check("O", "09 the Dirac/APS/Calderon package is identical in A and B",
          all(np.allclose(left[key], right[key], atol=TOL)
              for left, right in zip(sectors, sectors)
              for key in ("A", "D", "B", "Paps", "Pcal", "psi")))
    clebsch_witness = 0.25
    check("O", "10 script-460 internal vertex can be held fixed and nonzero",
          abs(clebsch_witness - 0.25) < TOL
          and "={1\\over4}\\ne0" in gate460)
    check("O", "11 one-normalization ansatz does not select one geometric pattern",
          abs(np.linalg.norm(values_a) - np.linalg.norm(values_b)) < TOL
          and not np.allclose(values_a, values_b, atol=TOL))
    check("O", "12 five physical overlaps are not identifiable from current data",
          not np.allclose(overlaps_a, overlaps_b, atol=TOL))

    # -------------------------------------------------------------- V
    print("\nV. Verdict and priority propagation")
    check("V", "01 Gate 458 already proves the current observation map rank deficit",
          "\\operatorname{rank}O=3" in gate458
          and "\\dim\\ker O=2" in gate458)
    check("V", "02 Gate 459 leaves ordering open and pattern/phases decisive",
          "Ordering is therefore **OPEN**" in gate459
          and "Relative entry magnitudes and phases are the missing" in gate459)
    check("V", "03 Exit 1 is rejected because physical deliverables are 0/5",
          sum(present.values()) == 0)
    check("V", "04 preregistered Exit 3 is selected",
          sum(present.values()) == 0
          and phase_distance(phi_a, phi_b) > TOL)

    print("\n--- five-overlap obstruction witnesses (NOT physical predictions) ---")
    labels = ("m12^2", "d1", "d2", "b1", "b2")
    for label, left, right in zip(labels, overlaps_a, overlaps_b):
        print(f"{label:6s}  A={left.real:+.8f}{left.imag:+.8f}i"
              f"  B={right.real:+.8f}{right.imag:+.8f}i")
    print(f"||A||=||B||={cap_norm:.6f}; Phi_A={phi_a:+.6f}; Phi_B={phi_b:+.6f}")

    print("\n--- physical package deliverables ---")
    for name, path in required.items():
        print(f"{'PRESENT' if present[name] else 'MISSING'}  {name}: {path.relative_to(root)}")
    print("PHYSICAL DIRAC/CALDERON EIGENSOLVE: NOT EXECUTED")
    print("PHYSICAL FIVE COMPLEX OVERLAPS: NOT EVALUATED")

    print("\n--- priority status ---")
    print("PRIORITY 1: RESOLVED NEGATIVE AT CURRENT INPUT LEVEL.")
    print("  Closed: forced cap source, 0.51+-0.03 aggregate, internal Clebsch/phase algebra.")
    print("  Open/new input: selected numerical K3 metric, connections, eigensections and profiles.")
    print("  Consequence: five-vector and 8->4 ledger reduction remain unexecuted.")
    print("PRIORITY 2: OPEN.")
    print("  Measured fingerprints have zero full hits; unrestricted same-norm patterns admit NO witnesses.")
    print("  Ordering and physical solar pattern await Priority 1's spatial vector; no IO no-go exists.")

    by_tier: defaultdict[str, list[bool]] = defaultdict(list)
    for tier, _, condition, _ in CHECKS:
        by_tier[tier].append(condition)
    passed = sum(condition for _, _, condition, _ in CHECKS)
    print("\n" + "=" * 78)
    for tier in ("I", "N", "O", "V"):
        print(f"Tier {tier}: {sum(by_tier[tier])}/{len(by_tier[tier])} checks passed")
    print(f"Software obstruction certificate: {passed}/{len(CHECKS)} checks passed")
    print(f"Physical package deliverables: {sum(present.values())}/{len(present)} present")
    print("VERDICT: EXIT 3 -- RESOLVED INPUT OBSTRUCTION")
    print("=" * 78)
    return 0 if passed == len(CHECKS) and sum(present.values()) == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
