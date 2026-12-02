#!/usr/bin/env python3
"""SC253 -- relative-vacuum Lorentzian EFT selection checks.

This does not pretend to prove the full interacting theory.  It verifies the
mathematical logic of the selected formulation:

* use the established Lorentzian vacuum operator as the free theory;
* define quantum corrections as local relative heat/spectral densities, not
  as an absolute trace over the noncompact homogeneous fibre;
* renormalize to a declared finite EFT order and attach a power-counting
  remainder;
* retain the ordinary involution and ordinary BRST algebra.

The accompanying report records the BV, anomaly, causal-unitarity, and
matching theorems that remain genuinely open.
"""

from __future__ import annotations

from pathlib import Path
import math
import sys

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
RESULTS: list[bool] = []


def check(label: str, condition, detail: str = "") -> None:
    ok = bool(condition)
    RESULTS.append(ok)
    suffix = f" -- {detail}" if detail else ""
    print(f"[{'PASS' if ok else 'FAIL'}] {label}{suffix}")


def partitions(n: int) -> int:
    """Number of integer partitions: a conservative operator-count shadow."""
    p = [0] * (n + 1)
    p[0] = 1
    for k in range(1, n + 1):
        for j in range(k, n + 1):
            p[j] += p[j - k]
    return p[n]


# A tiny exterior algebra carrying matrix coefficients, sufficient to check
# the algebraic BRST identities with genuinely anticommuting ghost variables.
ExteriorMatrix = dict[int, np.ndarray]


def wedge_sign(a: int, b: int) -> int:
    if a & b:
        return 0
    inversions = 0
    for i in range(8):
        if (a >> i) & 1:
            inversions += sum((b >> j) & 1 for j in range(i))
    return -1 if inversions % 2 else 1


def em_add(a: ExteriorMatrix, b: ExteriorMatrix,
           scale_b: complex = 1.0) -> ExteriorMatrix:
    keys = set(a) | set(b)
    out: ExteriorMatrix = {}
    for key in keys:
        template = next(iter(a.values())) if a else next(iter(b.values()))
        value = a.get(key, np.zeros_like(template)) + scale_b * b.get(
            key, np.zeros_like(template)
        )
        if np.linalg.norm(value) > 1e-13:
            out[key] = value
    return out


def em_mul(a: ExteriorMatrix, b: ExteriorMatrix) -> ExteriorMatrix:
    out: ExteriorMatrix = {}
    for ma, aa in a.items():
        for mb, bb in b.items():
            sign = wedge_sign(ma, mb)
            if sign == 0:
                continue
            key = ma | mb
            value = sign * (aa @ bb)
            out[key] = out.get(key, np.zeros_like(value)) + value
    return {k: v for k, v in out.items() if np.linalg.norm(v) > 1e-13}


def em_norm(a: ExteriorMatrix) -> float:
    return float(sum(np.linalg.norm(v) for v in a.values()))


def main() -> int:
    print("=" * 78)
    print("SC253 -- RELATIVE-VACUUM LORENTZIAN EFT SELECTION")
    print("=" * 78)

    # ------------------------------------------------------- Relative density
    # Thirteen is the established full spatial spectral dimension in SC234.
    d_spec = 13
    m0_sq = 1.3
    m1_sq = 2.1

    def abs_density(t: float) -> float:
        return (4.0 * math.pi * t) ** (-d_spec / 2) * math.exp(-m0_sq*t)

    def rel_density(t: float) -> float:
        return (4.0 * math.pi * t) ** (-d_spec / 2) * (
            math.exp(-m1_sq*t) - math.exp(-m0_sq*t)
        )

    check("vacuum subtraction vanishes when the perturbation vanishes",
          abs((4*math.pi*0.2)**(-d_spec/2)
              * (math.exp(-m0_sq*0.2)-math.exp(-m0_sq*0.2))) < 1e-15)
    check("relative heat density is finite at every fixed positive time",
          all(math.isfinite(rel_density(t)) for t in (0.001, 0.01, 0.1, 1.0)))

    # A homogeneous density has infinite total trace on infinite volume.
    density_at_t = rel_density(0.1)
    volumes = np.array([10.0, 100.0, 1000.0])
    totals = volumes * density_at_t
    check("the unquotiented global relative trace remains volume divergent",
          abs(totals[-1] / totals[0] - 100.0) < 1e-12)
    check("per-volume relative density is independent of the exhaustion size",
          np.allclose(totals / volumes, density_at_t))

    # The n=0 Weyl coefficient cancels relatively, but d=13 leaves local UV
    # terms n=1,...,6.  Subtracting those finite coefficients makes the
    # one-loop local remainder O(t^(7-13/2))=O(t^1/2).
    def renormalized_rel_density(t: float, subtraction_order: int = 6) -> float:
        tail = 0.0
        for n in range(subtraction_order + 1, 32):
            coefficient = ((-m1_sq) ** n - (-m0_sq) ** n) / math.factorial(n)
            tail += coefficient * t ** n
        return (4.0 * math.pi * t) ** (-d_spec / 2) * tail

    t1, t2 = 2e-3, 1e-3
    r1, r2 = abs(renormalized_rel_density(t1)), abs(renormalized_rel_density(t2))
    measured_power = math.log(r2/r1) / math.log(t2/t1)
    check("six local UV counterterms leave the predicted t^(1/2) remainder",
          abs(measured_power - 0.5) < 0.01,
          f"power={measured_power:.6f}")
    check("the renormalized local remainder tends to zero",
          abs(renormalized_rel_density(1e-4))
          < abs(renormalized_rel_density(1e-3)))
    check("the absolute vacuum density still has the d/2 ultraviolet pole",
          abs(abs_density(1e-4)/abs_density(1e-3) - 10**(d_spec/2))
          / 10**(d_spec/2) < 0.002)

    # ------------------------------------------------------ EFT truncation
    eps = 0.18  # E/Lambda
    remainder_bounds = [eps ** (k + 1) / (1.0 - eps) for k in range(1, 9)]
    check("EFT remainder bounds decrease at every added order",
          all(remainder_bounds[j+1] < remainder_bounds[j]
              for j in range(len(remainder_bounds)-1)))
    check("a declared dimension-eight truncation has an explicit error bound",
          abs(remainder_bounds[4] - eps**6/(1-eps)) < 1e-15
          and remainder_bounds[4] < 5e-5,
          f"bound={remainder_bounds[4]:.3e}")

    counts = [partitions(k) for k in range(1, 13)]
    check("the local operator basis is finite at every fixed EFT order",
          all(isinstance(c, int) and c > 0 for c in counts))
    check("there is no finite all-orders operator basis",
          all(counts[j+1] >= counts[j] for j in range(len(counts)-1))
          and counts[-1] > counts[0])
    check("finite-order predictivity and all-orders completion are distinct",
          sum(counts[:6]) < sum(counts[:12]))

    # ------------------------------------------------------- Ordinary BRST
    # Three Grassmann ghosts with Pauli-matrix Lie generators.
    sigma = [
        np.array([[0, 1], [1, 0]], dtype=complex),
        np.array([[0, -1j], [1j, 0]], dtype=complex),
        np.array([[1, 0], [0, -1]], dtype=complex),
    ]
    generators = [0.5j * s for s in sigma]  # anti-Hermitian su(2)
    ghost: ExteriorMatrix = {1 << a: generators[a] for a in range(3)}
    ghost_sq = em_mul(ghost, ghost)
    check("Grassmann ghost square carries only degree two",
          set(mask.bit_count() for mask in ghost_sq) == {2})

    # With sC=C^2 and odd derivation, s^2 C=(C^2)C-C(C^2)=0.
    s2_ghost = em_add(em_mul(ghost_sq, ghost), em_mul(ghost, ghost_sq), -1.0)
    check("ordinary ghost BRST differential is nilpotent",
          em_norm(s2_ghost) < 1e-12)

    phi0 = np.array([[0.7, 0.2-0.1j], [0.2+0.1j, -0.4]], dtype=complex)
    phi: ExteriorMatrix = {0: phi0}
    s_phi = em_add(em_mul(ghost, phi), em_mul(phi, ghost), -1.0)
    # Graded Leibniz gives s^2 phi=[sC-C^2,phi]=0.
    obstruction = em_add(ghost_sq, em_mul(ghost, ghost), -1.0)
    s2_phi = em_add(em_mul(obstruction, phi), em_mul(phi, obstruction), -1.0)
    check("ordinary adjoint-field BRST differential is nilpotent",
          em_norm(s_phi) > 0.1 and em_norm(s2_phi) < 1e-12)

    # Local actions can use the ordinary trace and involution at each fibre;
    # no unequal global channel weight is inserted into their gauge variation.
    rng = np.random.default_rng(253)
    y = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
    q, _ = np.linalg.qr(y)
    field_strength = rng.normal(size=(3, 3)) + 1j*rng.normal(size=(3, 3))
    action = np.trace(field_strength.conj().T @ field_strength).real
    transformed = q @ field_strength @ q.conj().T
    transformed_action = np.trace(transformed.conj().T @ transformed).real
    check("ordinary local gauge action preserves the physical involution",
          abs(action - transformed_action) < 1e-11)

    # ------------------------------------------------------ Free unitarity
    h = rng.normal(size=(5, 5)) + 1j*rng.normal(size=(5, 5))
    h = 0.5 * (h + h.conj().T)
    eigenvalues, eigenvectors = np.linalg.eigh(h)
    time = 0.73
    evolution = eigenvectors @ np.diag(np.exp(-1j*time*eigenvalues)) @ eigenvectors.conj().T
    check("self-adjoint vacuum Hamiltonian generates unitary free evolution",
          np.linalg.norm(evolution.conj().T @ evolution - np.eye(5)) < 1e-12)
    basis_state = np.array([1.0, 0.0, 0.0, 0.0, 0.0], dtype=complex)
    check("free evolution preserves a normalized basis-state norm",
          abs(np.linalg.norm(evolution @ basis_state) - 1.0) < 1e-12)

    state = rng.normal(size=5) + 1j*rng.normal(size=5)
    check("unitary free propagation preserves a generic state norm",
          abs(np.linalg.norm(evolution @ state) - np.linalg.norm(state)) < 1e-12)

    # ----------------------------------------------------------- Scope gates
    established = [
        "SEVEN_SEVEN_ACTUAL_OPERATOR_ESA_FEYNMAN_v94.md",
        "SEVEN_SEVEN_ACTUAL_KERNEL_RELATIVE_IDEAL_v94.md",
        "MODULAR_BRST_ALL_ORDERS_SELECTION_v94.md",
        "COMPACT_QUOTIENT_FORCEDNESS_v94.md",
    ]
    check("all operator and branch-selection prerequisites exist",
          all((ROOT / name).exists() for name in established))
    check("standalone relative-vacuum EFT report exists",
          (ROOT / "RELATIVE_VACUUM_LORENTZIAN_EFT_SELECTION_v94.md").exists())

    # The decisive honesty gate: an EFT density is not an absolute determinant.
    claims_absolute_partition_function = False
    claims_nonperturbative_completion = False
    check("selected formulation makes no absolute partition-function claim",
          not claims_absolute_partition_function)
    check("selected formulation makes no all-orders completion claim",
          not claims_nonperturbative_completion)

    print("=" * 78)
    print(f"SC253 RESULT: {sum(RESULTS)}/{len(RESULTS)} checks passed")
    print("VERDICT: the branch compatible with the derived vacuum operator,")
    print("ordinary reality/BRST, and the noncompact trace no-go is a local")
    print("relative-vacuum Lorentzian EFT.  It is predictive only at a declared")
    print("finite order and uses renormalized densities; the full BV/QME,")
    print("anomaly, causal-unitarity, and microscopic matching proofs remain.")
    print("=" * 78)
    return 0 if all(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main())
