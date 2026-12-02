#!/usr/bin/env python3
"""
58_y14_flavour_prefactor_table.py
=================================

Master determinant-prefactor table for the v91 flavour campaign.

This script consolidates the scattered sector audits into one table:

  * the diagonal Y^14 heat-kernel bridge from scripts 38--42;
  * the primitive A4 Schur threshold from scripts 52--55;
  * the sub-leading A4 heat-kernel placements from scripts 56--57.

It is deliberately a table audit, not a new fit.  All numbers are
forward computations from the existing determinant/orientation
normalisations:

    Delta S_Y        = full Y^14 Schur heat-kernel determinant,
    A4 primitive     = 1/12,
    direct cell      = +1/12,
    inverse cell     = -1/12,
    A4 scalar moment = I_3/3,
    CP orientation   = positive tetrahedral pseudoscalar.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np


R_UP_LEDGER = 588.0
R_LEPTON = 206.8
R_DOWN_GJ = 180.0
DOWN_MS_OVER_MD = 20.0
DELTA_TWO_INSTANTON = 2.07
C_HAAR = math.sqrt(2.0)
M_TOP_GEV = 172.7
M_CHARM_GEV = 1.27
M_UP_GEV = 0.0022
VUS = 0.2257
TARGET_SIN2_THETA13 = 0.0220
TARGET_SIN2_THETA12_PMNS = 0.307
TARGET_VCB = 0.0410
TARGET_VUB = 0.00382
TARGET_JARLSKOG = 3.0e-5
A4_CELL = 1.0 / 12.0


@dataclass(frozen=True)
class PrefactorRow:
    observable: str
    sector: str
    operator_block: str
    determinant_placement: str
    coefficient: str
    orientation: str
    prediction: float
    target: float | None
    tolerance: float
    kind: str


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"[{status}] {name}{suffix}")
    return condition


def relerr(value: float, reference: float) -> float:
    return abs(value / reference - 1.0)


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


def r12(theta: float) -> np.ndarray:
    c = math.cos(theta)
    s = math.sin(theta)
    return np.array(
        [
            [c, s, 0.0],
            [-s, c, 0.0],
            [0.0, 0.0, 1.0],
        ]
    )


def r23(theta: float) -> np.ndarray:
    c = math.cos(theta)
    s = math.sin(theta)
    return np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, c, s],
            [0.0, -s, c],
        ]
    )


def ckm_standard(s12: float, s23: float, s13: float, delta: float) -> np.ndarray:
    c12 = math.sqrt(1.0 - s12 * s12)
    c23 = math.sqrt(1.0 - s23 * s23)
    c13 = math.sqrt(1.0 - s13 * s13)
    phase = complex(math.cos(delta), math.sin(delta))
    phase_conj = phase.conjugate()
    return np.array(
        [
            [c12 * c13, s12 * c13, s13 * phase_conj],
            [
                -s12 * c23 - c12 * s23 * s13 * phase,
                c12 * c23 - s12 * s23 * s13 * phase,
                s23 * c13,
            ],
            [
                s12 * s23 - c12 * c23 * s13 * phase,
                -c12 * s23 - s12 * c23 * s13 * phase,
                c23 * c13,
            ],
        ],
        dtype=complex,
    )


def jarlskog(v: np.ndarray) -> float:
    return float(np.imag(v[0, 0] * v[1, 1] * np.conjugate(v[0, 1]) * np.conjugate(v[1, 0])))


def format_value(value: float | None, kind: str) -> str:
    if value is None:
        return "n/a"
    if kind == "angle":
        return f"{value:.12f} rad"
    if kind == "j":
        return f"{value:.12e}"
    if abs(value) >= 100.0:
        return f"{value:.6f}"
    return f"{value:.12f}"


def markdown_table(rows: list[PrefactorRow]) -> str:
    headers = [
        "Observable",
        "Sector",
        "Block",
        "Placement",
        "Coeff.",
        "Orientation",
        "Prediction",
        "Target",
    ]
    out = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join("---" for _ in headers) + " |",
    ]
    for row in rows:
        out.append(
            "| "
            + " | ".join(
                [
                    row.observable,
                    row.sector,
                    row.operator_block,
                    row.determinant_placement,
                    row.coefficient,
                    row.orientation,
                    format_value(row.prediction, row.kind),
                    format_value(row.target, row.kind),
                ]
            )
            + " |"
        )
    return "\n".join(out)


def latex_table(rows: list[PrefactorRow]) -> str:
    out = [
        r"\begin{tabular}{lllll}",
        r"\toprule",
        r"Observable & sector & placement & coefficient & prediction \\",
        r"\midrule",
    ]
    for row in rows:
        out.append(
            f"{row.observable} & {row.sector} & {row.determinant_placement} "
            f"& {row.coefficient} & {format_value(row.prediction, row.kind)} \\\\"
        )
    out.extend([r"\bottomrule", r"\end{tabular}"])
    return "\n".join(out)


def main() -> int:
    print("=" * 78)
    print("58_y14_flavour_prefactor_table.py")
    print("=" * 78)
    ok = True

    s_eff_lepton = math.log(R_LEPTON)
    s_eff_down = math.log(R_DOWN_GJ)
    s_eff_clean = 0.5 * (s_eff_lepton + s_eff_down)
    clean_ratio = math.exp(s_eff_clean)
    delta_y14 = y14_delta()
    f_y14 = math.exp(delta_y14)
    pred_mc_mu = clean_ratio * f_y14

    s_frac_common = s_eff_clean + DELTA_TWO_INSTANTON
    yc_over_yt = 8.0 * C_HAAR * math.exp(-s_frac_common)
    yu_over_yt = yc_over_yt / pred_mc_mu
    target_yc_over_yt = M_CHARM_GEV / M_TOP_GEV
    target_yu_over_yt = M_UP_GEV / M_TOP_GEV

    eta = math.exp(A4_CELL)
    inv_eta = math.exp(-A4_CELL)
    r_ds = DOWN_MS_OVER_MD * eta
    theta_d = math.atan(1.0 / math.sqrt(r_ds))
    theta_c = math.asin(VUS)
    theta_u = theta_c - theta_d

    u_pmns = r12(-theta_d) @ r23(math.pi / 4.0)
    sin2_theta13 = float(abs(u_pmns[0, 2]) ** 2)
    sin2_solar = inv_eta / 3.0
    v_cb = theta_d * theta_d * inv_eta
    v_ub = theta_d * theta_u * eta
    delta_ckm = math.acos(1.0 / 3.0)
    v_ckm = ckm_standard(VUS, v_cb, v_ub, delta_ckm)
    j_ckm = jarlskog(v_ckm)

    rows = [
        PrefactorRow(
            observable="m_c/m_u",
            sector="up diagonal",
            operator_block="full Y14 Schur heat-kernel bridge",
            determinant_placement="direct trace-class determinant",
            coefficient=f"Delta S_Y={delta_y14:.6f}",
            orientation="SU(2)+ Haar Vol(S3)/3",
            prediction=pred_mc_mu,
            target=R_UP_LEDGER,
            tolerance=0.02,
            kind="ratio",
        ),
        PrefactorRow(
            observable="y_c/y_t",
            sector="up endpoint",
            operator_block="normalized-Haar charged overlap",
            determinant_placement="common R3 anchor",
            coefficient="8 sqrt(2)",
            orientation="Haar T* branch",
            prediction=yc_over_yt,
            target=target_yc_over_yt,
            tolerance=0.03,
            kind="rel",
        ),
        PrefactorRow(
            observable="y_u/y_t",
            sector="up endpoint",
            operator_block="Haar endpoint divided by Y14 bridge",
            determinant_placement="common R3 anchor",
            coefficient="8 sqrt(2)/F_Y14",
            orientation="Haar T* branch",
            prediction=yu_over_yt,
            target=target_yu_over_yt,
            tolerance=0.05,
            kind="rel",
        ),
        PrefactorRow(
            observable="r_ds",
            sector="down/lepton 12",
            operator_block="rank-one Schur plus primitive A4 square",
            determinant_placement="direct primitive A4 cell",
            coefficient="+1/12",
            orientation="center-even charged rho_3 Pauli/Schur square",
            prediction=r_ds,
            target=1.0 / (2.0 * TARGET_SIN2_THETA13) - 1.0,
            tolerance=0.001,
            kind="ratio",
        ),
        PrefactorRow(
            observable="theta_d/theta_C",
            sector="CKM 12 split",
            operator_block="Schur GST down block plus residual up",
            determinant_placement="A4-corrected down block",
            coefficient="+1/12 in r_ds",
            orientation="down-dominant 12 orientation",
            prediction=theta_d / theta_c,
            target=0.928,
            tolerance=0.002,
            kind="ratio",
        ),
        PrefactorRow(
            observable="sin^2 theta13",
            sector="PMNS reactor",
            operator_block="U_l^dagger U_nu = R12(-theta_d) R23(pi/4)",
            determinant_placement="leading charged Schur/A4 block",
            coefficient="+1/12 in r_ds",
            orientation="atmospheric T* assignment",
            prediction=sin2_theta13,
            target=TARGET_SIN2_THETA13,
            tolerance=2.0e-5,
            kind="small",
        ),
        PrefactorRow(
            observable="sin^2 theta12",
            sector="PMNS solar",
            operator_block="pseudo-Dirac Majorana degeneracy lifting",
            determinant_placement="inverse Schur/resolvent cell",
            coefficient="-1/12",
            orientation="A4 scalar moment I_3/3",
            prediction=sin2_solar,
            target=TARGET_SIN2_THETA12_PMNS,
            tolerance=0.015,
            kind="small",
        ),
        PrefactorRow(
            observable="|V_cb|",
            sector="CKM 23",
            operator_block="charged down/lepton symmetric square",
            determinant_placement="inverse Schur/resolvent cell",
            coefficient="-1/12",
            orientation="center-even A4 symmetric square",
            prediction=v_cb,
            target=TARGET_VCB,
            tolerance=0.003,
            kind="small",
        ),
        PrefactorRow(
            observable="|V_ub|",
            sector="CKM 13",
            operator_block="mixed up/down commutator",
            determinant_placement="direct primitive A4 cell",
            coefficient="+1/12",
            orientation="mixed primitive A4 orientation",
            prediction=v_ub,
            target=TARGET_VUB,
            tolerance=0.0006,
            kind="small",
        ),
        PrefactorRow(
            observable="delta_CKM",
            sector="weak CP",
            operator_block="anti-Hermitian CKM commutator",
            determinant_placement="orientation phase",
            coefficient="phase",
            orientation="positive A4 pseudoscalar",
            prediction=delta_ckm,
            target=1.196,
            tolerance=0.15,
            kind="angle",
        ),
        PrefactorRow(
            observable="J_CKM",
            sector="weak CP",
            operator_block="standard CKM reconstruction",
            determinant_placement="orientation phase",
            coefficient="phase",
            orientation="positive A4 pseudoscalar",
            prediction=j_ckm,
            target=TARGET_JARLSKOG,
            tolerance=0.5e-5,
            kind="j",
        ),
    ]

    print("\nMaster determinant-prefactor table:")
    print(markdown_table(rows))

    print("\nPaper-ready compact LaTeX table:")
    print(latex_table(rows))

    print("\nDerived constants:")
    print(f"  clean lepton/down ratio sqrt(206.8*180)  = {clean_ratio:.12f}")
    print(f"  Delta S_Y                                = {delta_y14:.12f}")
    print(f"  F_Y14=exp(Delta S_Y)                     = {f_y14:.12f}")
    print(f"  r_ds=20 exp(1/12)                        = {r_ds:.12f}")
    print(f"  theta_d                                  = {theta_d:.12f} rad")
    print(f"  theta_u                                  = {theta_u:.12f} rad")
    print(f"  exp(+1/12)                               = {eta:.12f}")
    print(f"  exp(-1/12)                               = {inv_eta:.12f}")

    print("\nIntegrity checks:")
    for row in rows:
        if row.target is None:
            continue
        if row.kind in {"ratio", "rel"}:
            if row.observable == "r_ds":
                condition = relerr(row.prediction, row.target) < row.tolerance
                detail = (
                    f"pred={row.prediction:.12f}, target={row.target:.12f}, "
                    f"relerr={relerr(row.prediction, row.target):.3e}"
                )
            elif abs(row.target) > 0:
                condition = relerr(row.prediction, row.target) < row.tolerance
                detail = (
                    f"pred={row.prediction:.12g}, target={row.target:.12g}, "
                    f"relerr={relerr(row.prediction, row.target):.3e}"
                )
            else:
                condition = abs(row.prediction - row.target) < row.tolerance
                detail = f"pred={row.prediction:.12g}, target={row.target:.12g}"
        else:
            condition = abs(row.prediction - row.target) < row.tolerance
            detail = f"pred={row.prediction:.12g}, target={row.target:.12g}"
        ok &= check(row.observable, condition, detail)

    ok &= check(
        "CKM matrix remains unitary at table precision",
        np.linalg.norm(v_ckm.conjugate().T @ v_ckm - np.eye(3)) < 1e-12,
    )
    ok &= check(
        "PMNS reactor entry matches closed-form 1/(2(1+r_ds))",
        abs(sin2_theta13 - 1.0 / (2.0 * (1.0 + r_ds))) < 1e-12,
    )

    print("\nInterpretation:")
    print("  The flavour determinant data now fits in one table.  The diagonal")
    print("  bridge is the full Y14 Schur heat-kernel determinant; the leading")
    print("  CKM/PMNS 12 block is the direct primitive A4 Schur square; solar")
    print("  and CKM 23 are inverse Schur/resolvent A4 cells; CKM 13 is a")
    print("  direct mixed A4 cell; and weak CP is the positive A4 pseudoscalar")
    print("  orientation.  No continuous coefficient is introduced by the")
    print("  table.")

    print("\n" + "=" * 78)
    print("INTEGRITY CHECK")
    print("=" * 78)
    print("Paper claim tested:")
    print("  The v91 flavour campaign can be represented as a single")
    print("  determinant-normalized prefactor table covering diagonal masses,")
    print("  CKM, PMNS, and weak CP.")
    print("\nComputation:")
    print(f"  rows = {len(rows)}")
    print(f"  Delta S_Y = {delta_y14:.12f}")
    print(f"  F_Y14 = {f_y14:.12f}")
    print(f"  sin^2 theta13 = {sin2_theta13:.12f}")
    print(f"  sin^2 theta12 = {sin2_solar:.12f}")
    print(f"  |V_cb| = {v_cb:.12f}")
    print(f"  |V_ub| = {v_ub:.12f}")
    print(f"  J_CKM = {j_ckm:.12e}")
    print(
        "\nRESULT: "
        + ("PASS" if ok else "FAIL")
        + " - master Y14 flavour determinant-prefactor table"
    )
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
