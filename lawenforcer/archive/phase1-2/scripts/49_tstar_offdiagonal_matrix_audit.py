#!/usr/bin/env python3
"""
49_tstar_offdiagonal_matrix_audit.py
====================================

Second matrix-level audit in the v91 CKM/PMNS campaign.

The user-facing target is deliberately sharp:

    Build the operator-selected off-diagonal T* overlap matrices, insert
    the Y14 determinant normalization, and test whether they choose the
    mu/tau ordering while generating the down-dominant CKM/Cabibbo and
    PMNS reactor structure.

This script tests the strongest object currently available from the
local v91 machinery:

  * exact T* Peter-Weyl/Haar maps from scripts 32--33;
  * a rho_3 instanton-profile operator insertion;
  * the Y14 heat-kernel determinant factor from scripts 38--42.

The result is an obstruction, not a closure.  The scalar/rho_3 operator
family preserves the conjugate charged-channel degeneracy, so it cannot
choose P=(1,2,0) versus P=(2,1,0).  After the common Y14 determinant
normalization is inserted, the strict Dirac left-Gram matrices give no
Cabibbo rotation, while the forced Hermitian two-state reading gives a
maximal rotation.  The observed Cabibbo/reactor relation would require
a further off-diagonal suppression of order lambda, which is not
produced by the present scalar/Haar operator data.

Dependencies: numpy only.  Reuses scripts 32 and 33 dynamically.
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib.util
import math
from pathlib import Path
import sys
from typing import Dict, Sequence, Tuple

import numpy as np


TOL = 1e-10
TARGET_VUS = 0.2257
TARGET_SIN2_THETA13 = 0.0220


def load_module(filename: str, module_name: str):
    path = Path(__file__).with_name(filename)
    spec = importlib.util.spec_from_file_location(module_name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"could not load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def beta(x: float, y: float) -> float:
    return math.gamma(x) * math.gamma(y) / math.gamma(x + y)


def integral_sin_coshalf(a: float, b: float) -> float:
    return (2.0**a) * beta((a + 1.0) / 2.0, (a + b + 1.0) / 2.0)


def su2_sym_char(m: int, scalar_part: float) -> float:
    if abs(scalar_part - 1.0) < 1e-12:
        return float(m + 1)
    if abs(scalar_part + 1.0) < 1e-12:
        return float(((-1) ** m) * (m + 1))
    theta = math.acos(max(-1.0, min(1.0, scalar_part)))
    return math.sin((m + 1) * theta) / math.sin(theta)


def trivial_multiplicity_sym_m(m: int) -> int:
    total = (
        su2_sym_char(m, 1.0)
        + su2_sym_char(m, -1.0)
        + 6.0 * su2_sym_char(m, 0.0)
        + 8.0 * su2_sym_char(m, 0.5)
        + 8.0 * su2_sym_char(m, -0.5)
    )
    return int(round(total / 24.0))


def d_tstar_dirac(k: int) -> int:
    return (
        (k + 1) * trivial_multiplicity_sym_m(k + 1)
        + (k + 2) * trivial_multiplicity_sym_m(k)
    )


def lambda_sq(k: int) -> float:
    return (k + 1.5) ** 2


def y14_alpha0() -> float:
    norm_u = integral_sin_coshalf(4.0, 0.0)
    norm_psi = integral_sin_coshalf(3.0, 6.0)
    inner = integral_sin_coshalf(3.5, 3.0)
    overlap_sq = inner * inner / (norm_u * norm_psi)
    return (2.0 * math.pi**2 / 3.0) * overlap_sq


def y14_delta(k_max: int = 3000) -> float:
    alpha0 = y14_alpha0()
    total = 0.0
    lambda0_four = lambda_sq(0) ** 2
    for k in range(k_max + 1):
        d_k = d_tstar_dirac(k)
        if not d_k:
            continue
        alpha_k = alpha0 * lambda0_four / (lambda_sq(k) ** 2)
        total += 0.5 * d_k * math.log1p(alpha_k / lambda_sq(k))
    return total


def irrep_label(sectors: Tuple[Tuple[int, str, int], ...]) -> str:
    def one(sector: Tuple[int, str, int]) -> str:
        m, kind, twist = sector
        if kind == "3":
            return f"(m={m},3)"
        return f"(m={m},{kind}_{twist})"

    return " x ".join(one(s) for s in sectors)


@dataclass(frozen=True)
class OperatorData:
    name: str
    sectors: Tuple[Tuple[int, str, int], ...]
    matrix: np.ndarray
    left_dims: Tuple[int, ...]
    right_dims: Tuple[int, ...]
    rank: int
    frobenius: float
    profile_form: np.ndarray


def profile_form_for(s33, matrix: np.ndarray, left_dims: Tuple[int, ...], right_dims: Tuple[int, ...]) -> np.ndarray:
    profile_left_dim = left_dims[0]
    profile_right_dim = right_dims[0]
    field_left_dim = math.prod(left_dims[1:])
    field_right_dim = math.prod(right_dims[1:])
    return s33.profile_quadratic_form(
        matrix,
        profile_left_dim,
        field_left_dim,
        profile_right_dim,
        field_right_dim,
    )


def exact_operator_data() -> Dict[str, OperatorData]:
    s32 = load_module("32_tstar_wavefunction_integrals.py", "tstar_wavefunction_integrals_32")
    s33 = load_module("33_tstar_prefactor_operator.py", "tstar_prefactor_operator_33")
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)

    profile = (2, "3", 0)
    probes = {
        "neutral": (profile, (0, "1", 0), (1, "2", 0), (1, "2", 0)),
        "charged_12": (profile, (4, "1", 1), (3, "2", 2), (1, "2", 0)),
        "charged_21": (profile, (4, "1", 2), (3, "2", 1), (1, "2", 0)),
        "opposite_11": (profile, (4, "1", 1), (3, "2", 1), (1, "2", 0)),
        "opposite_22": (profile, (4, "1", 2), (3, "2", 2), (1, "2", 0)),
    }

    out: Dict[str, OperatorData] = {}
    print("\nExact rho_3 operator-selected T* maps:")
    for name, sectors in probes.items():
        matrix, result = s33.exact_npoint_matrix(s32, sectors, group, charges)
        form = profile_form_for(s33, matrix, result.left_dims, result.right_dims)
        data = OperatorData(
            name=name,
            sectors=sectors,
            matrix=matrix,
            left_dims=result.left_dims,
            right_dims=result.right_dims,
            rank=result.rank,
            frobenius=result.frobenius,
            profile_form=form,
        )
        out[name] = data
        print(
            f"  {name:12s} {irrep_label(sectors):56s} "
            f"left={data.left_dims} rank={data.rank} ||O||_F={data.frobenius:.12g}"
        )
    return out


def generalized_ratio_range(num: np.ndarray, den: np.ndarray) -> Tuple[float, float]:
    den = 0.5 * (den + den.conjugate().T)
    num = 0.5 * (num + num.conjugate().T)
    evals, vecs = np.linalg.eigh(den)
    keep = evals > 1e-10
    if not np.any(keep):
        return math.nan, math.nan
    u = vecs[:, keep]
    d = evals[keep]
    whitened = (u / np.sqrt(d)).conjugate().T @ num @ (u / np.sqrt(d))
    ratios_sq = np.linalg.eigvalsh(0.5 * (whitened + whitened.conjugate().T)).real
    ratios_sq = np.maximum(ratios_sq, 0.0)
    return float(math.sqrt(np.min(ratios_sq))), float(math.sqrt(np.max(ratios_sq)))


def rel_frobenius(form: np.ndarray) -> float:
    return float(math.sqrt(max(np.trace(form).real, 0.0)))


def z3_operator_matrices(f_y14: float, charged_rel: float) -> Tuple[np.ndarray, np.ndarray]:
    """Minimal q-basis matrices from the currently available T* norms.

    Rows and columns are q=(0,1,2).  The charged-lepton matrix uses the
    strict q_i+q_j=0 texture; the down matrix uses q_i+q_j=1.  The Y14
    determinant factor is inserted as a common normalization.
    """
    neutral = 1.0
    charged = charged_rel
    m_lepton = f_y14 * np.array(
        [
            [neutral, 0.0, 0.0],
            [0.0, 0.0, charged],
            [0.0, charged, 0.0],
        ],
        dtype=float,
    )
    m_down = f_y14 * np.array(
        [
            [0.0, charged, 0.0],
            [charged, 0.0, 0.0],
            [0.0, 0.0, charged],
        ],
        dtype=float,
    )
    return m_down, m_lepton


def dirac_left_angle_01(m: np.ndarray) -> float:
    h = m @ m.conjugate().T
    a = float(h[0, 0].real)
    d = float(h[1, 1].real)
    b = abs(h[0, 1])
    if b < TOL:
        return 0.0
    return 0.5 * math.atan2(2.0 * b, d - a)


def hermitian_angle_01(m: np.ndarray) -> float:
    a = float(m[0, 0].real)
    d = float(m[1, 1].real)
    b = abs(m[0, 1])
    if b < TOL:
        return 0.0
    return 0.5 * math.atan2(2.0 * b, d - a)


def pmns_reactor_from_charged_angle(theta_l: float) -> float:
    return 0.5 * math.sin(theta_l) ** 2


def main() -> int:
    print("=" * 78)
    print("49_tstar_offdiagonal_matrix_audit.py")
    print("=" * 78)
    ok = True

    data = exact_operator_data()
    n_norm = rel_frobenius(data["neutral"].profile_form)
    c12_norm = rel_frobenius(data["charged_12"].profile_form)
    c21_norm = rel_frobenius(data["charged_21"].profile_form)
    charged_rel = c12_norm / n_norm

    ratio_12_21 = generalized_ratio_range(data["charged_12"].profile_form, data["charged_21"].profile_form)
    ratio_21_12 = generalized_ratio_range(data["charged_21"].profile_form, data["charged_12"].profile_form)

    print("\nProfile-family norm ratios:")
    print(f"  charged_12/neutral full-family ratio = {charged_rel:.12g}")
    print(f"  charged_21/neutral full-family ratio = {c21_norm / n_norm:.12g}")
    print(f"  charged_12/charged_21 generalized range = [{ratio_12_21[0]:.12g}, {ratio_12_21[1]:.12g}]")
    print(f"  charged_21/charged_12 generalized range = [{ratio_21_12[0]:.12g}, {ratio_21_12[1]:.12g}]")

    ok &= check("rho_3 profile insertion keeps charged_12 nonzero", c12_norm > 1e-8)
    ok &= check("rho_3 profile insertion keeps charged_21 nonzero", c21_norm > 1e-8)
    ok &= check(
        "rho_3 profile does not choose mu/tau conjugate ordering",
        abs(ratio_12_21[0] - 1.0) < 1e-10 and abs(ratio_12_21[1] - 1.0) < 1e-10,
        f"range=[{ratio_12_21[0]:.12g}, {ratio_12_21[1]:.12g}]",
    )

    delta_y14 = y14_delta()
    f_y14 = math.exp(delta_y14)
    print("\nY14 determinant normalization:")
    print(f"  Delta S_Y14 = {delta_y14:.12f}")
    print(f"  F_Y14       = {f_y14:.12f}")

    m_down, m_lepton = z3_operator_matrices(f_y14, charged_rel)
    m_down_unit, m_lepton_unit = z3_operator_matrices(1.0, charged_rel)
    print("\nMinimal Y14-normalized q-basis operator matrices:")
    print("  M_down / F_Y14 =")
    print(np.array2string(m_down_unit, precision=6, suppress_small=True))
    print("  M_lepton / F_Y14 =")
    print(np.array2string(m_lepton_unit, precision=6, suppress_small=True))

    h_down = m_down @ m_down.T
    h_lepton = m_lepton @ m_lepton.T
    print("\nLeft Gram matrices after Y14 normalization:")
    print("  M_down M_down^dagger =")
    print(np.array2string(h_down, precision=6, suppress_small=True))
    print("  M_lepton M_lepton^dagger =")
    print(np.array2string(h_lepton, precision=6, suppress_small=True))

    theta_dirac = dirac_left_angle_01(m_down)
    theta_dirac_unit = dirac_left_angle_01(m_down_unit)
    theta_herm = hermitian_angle_01(m_down)
    theta_cabibbo = math.asin(TARGET_VUS)
    theta_d_from_pmns = math.asin(math.sqrt(2.0 * TARGET_SIN2_THETA13))
    sin2_reactor_dirac = pmns_reactor_from_charged_angle(theta_dirac)
    sin2_reactor_herm = pmns_reactor_from_charged_angle(theta_herm)
    required_delta_ratio = 0.5 * math.tan(2.0 * theta_d_from_pmns)

    print("\nMixing-angle test:")
    print(f"  target theta_C                         = {theta_cabibbo:.12f} rad")
    print(f"  target theta_d from PMNS reactor       = {theta_d_from_pmns:.12f} rad")
    print(f"  down fraction theta_d/theta_C          = {theta_d_from_pmns / theta_cabibbo:.6f}")
    print(f"  strict Dirac left angle from M_down    = {theta_dirac:.12f} rad")
    print(f"  same angle with F_Y14 removed          = {theta_dirac_unit:.12f} rad")
    print(f"  forced Hermitian 01 angle from M_down  = {theta_herm:.12f} rad")
    print(f"  PMNS sin^2 theta13 from Dirac angle    = {sin2_reactor_dirac:.12f}")
    print(f"  PMNS sin^2 theta13 from Hermitian angle= {sin2_reactor_herm:.12f}")
    print(f"  required Hermitian delta/(m_s-m_d)     = {required_delta_ratio:.12f}")

    ok &= check(
        "Y14 determinant is a common normalization for these matrix angles",
        abs(theta_dirac - theta_dirac_unit) < 1e-12,
    )
    ok &= check(
        "strict Dirac operator matrix does not generate Cabibbo",
        abs(theta_dirac - theta_cabibbo) > 0.05,
        f"theta_dirac={theta_dirac:.6f}, theta_C={theta_cabibbo:.6f}",
    )
    ok &= check(
        "forced Hermitian reading is maximal, not Cabibbo",
        abs(theta_herm - math.pi / 4.0) < 1e-10
        and abs(theta_herm - theta_cabibbo) > 0.3,
        f"theta_herm={theta_herm:.6f}",
    )
    ok &= check(
        "strict operator matrix does not generate observed reactor angle",
        abs(sin2_reactor_dirac - TARGET_SIN2_THETA13) > 0.01,
        f"sin2={sin2_reactor_dirac:.6f}, target={TARGET_SIN2_THETA13:.6f}",
    )
    ok &= check(
        "maximal Hermitian reading overshoots observed reactor angle",
        sin2_reactor_herm > 10.0 * TARGET_SIN2_THETA13,
        f"sin2={sin2_reactor_herm:.6f}, target={TARGET_SIN2_THETA13:.6f}",
    )
    ok &= check(
        "Cabibbo/reactor closure would need an extra O(lambda) suppression",
        0.15 < required_delta_ratio < 0.30,
        f"required={required_delta_ratio:.6f}",
    )

    print("\nInterpretation:")
    print("  The exact rho_3 operator insertion builds nonzero off-diagonal")
    print("  T* maps, but its profile quadratic forms for the two atmospheric")
    print("  conjugates are identical.  Thus it cannot select the mu/tau")
    print("  ordering.  Multiplying by the Y14 determinant factor F_Y14 fixes")
    print("  the diagonal sector-prefactor normalization, but it is common to")
    print("  the minimal down/lepton matrices and cancels out of their mixing")
    print("  angles.  The present operator-selected matrices give either zero")
    print("  left mixing in the strict Dirac reading or maximal mixing in the")
    print("  forced Hermitian two-state reading.  Neither gives the")
    print("  down-dominant Cabibbo angle or the PMNS reactor angle.")
    print()
    print("  Next theorem target: derive a non-scalar, orientation-sensitive")
    print("  Y14/T* insertion that supplies the missing O(lambda) off-diagonal")
    print("  suppression and breaks the charged_12/charged_21 conjugate")
    print("  degeneracy.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  Existing T*/Y14 machinery should now be asked to generate actual")
    print("  off-diagonal CKM/PMNS matrices, not only diagonal prefactors.")
    print("\nComputation:")
    print("  1. Built exact rho_3 operator-selected T* maps.")
    print("  2. Inserted F_Y14 into q-basis down/lepton matrices.")
    print("  3. Tested mu/tau ordering, Cabibbo, and PMNS reactor angle.")
    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - obstruction identified for scalar rho_3 operator matrix")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
