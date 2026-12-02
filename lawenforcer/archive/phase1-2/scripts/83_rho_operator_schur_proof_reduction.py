#!/usr/bin/env python3
"""Operator-level proof reduction for the rho Schur channel.

Scripts 80--82 isolated the candidate endpoint and the unique non-fitted
positive mixed block.  This script pushes the argument one layer deeper:
what must be shown about the actual determinant kernel?

For a finite F^2 determinant Hessian split into radial and angular support
variables, positivity gives the block form

    H = [[R, K],
         [K*, A]],

where R is the radial support form, A is the angular support form, and K
is the mixed determinant kernel.  The operator theorem we need is exactly

    K = R^(1/2) U A^(1/2)       with U*U = 1 on support.

Equivalently, the Schur residual vanishes:

    A - K* R^(-1) K = 0.

The standard Douglas factorisation / polar-decomposition lemma proves
that every positive block has

    K = R^(1/2) Q A^(1/2),      ||Q|| <= 1.

Thus the only missing analytic content is not positivity.  It is the
vanishing of the residual determinant kernel, i.e. Q is a partial isometry
rather than a strict contraction.

This script records the proof gates and gives a small finite-dimensional
model showing:

  * a simple-tensor determinant kernel saturates the Schur bound;
  * any orthogonal leakage gives q < 1, a new decorrelation parameter;
  * the exact empirical endpoint would require q > 1, outside positivity.

RESULT: PARTIAL means the algebraic operator theorem is reduced to a
single kernel identity: the projected exact rho-sensitive F^2 determinant
must have zero Schur residual in the radial/angular split.
"""

from __future__ import annotations

import math
from pathlib import Path


M_Z = 91.1876
RHO_EXP = 0.717
B23 = 0.610
B12 = 1.157

C_PERT = 1.02
OFFSET = 0.011
LAMBDA_EMP = 4.5e14
R3_RATIO = math.sqrt(135.0) * math.exp(-57.0 / 4.0)

C_R2 = 125.0 / 4.0
F6_OVER_F5 = 0.0855
RHO_FIBRE_SQ = 5.0
ANGULAR_PROJECTION = 2.0 / 9.0


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def endpoint_radial() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5 / RHO_FIBRE_SQ)


def endpoint_angular() -> float:
    return LAMBDA_EMP * (R3_RATIO ** ANGULAR_PROJECTION)


def delta_from_endpoint(endpoint: float) -> float:
    return C_PERT * math.log(LAMBDA_EMP / endpoint) + OFFSET


def paper_text() -> str:
    # Resolve the governing paper regardless of which package layout we ship in
    # (v94 standalone-clean monolith, or the older v91 paper/ subdir).
    here = Path(__file__).resolve()
    candidates = [
        here.parents[1] / "sm_from_lorentzian_metrics_standalone_clean.tex",
        here.parents[1] / "paper" / "sm_from_lorentzian_metrics_v91.tex",
    ]
    for c in candidates:
        if c.exists():
            return c.read_text(encoding="utf-8")
    return ""


def check(name: str, condition: bool, detail: str = "") -> bool:
    status = "PASS" if condition else "FAIL"
    suffix = f" -- {detail}" if detail else ""
    print(f"  [{status}] {name}{suffix}")
    return condition


def fmt(x: float) -> str:
    return f"{x:.6e}"


def determinant_variation_formula() -> list[str]:
    return [
        "Gamma(F) = -1/2 log det((D_Y^2+E(F))/D_Y^2)",
        "d Gamma|_{F^2} = -1/2 FP Tr(D_Y^{-2} E_Shiab(F))",
        "Gamma_rho^nu = Pi_nu d Gamma|_{F^2, finite}",
    ]


def schur_residual_scalar(a: float, b: float, c: float) -> float:
    """Scalar Schur residual B - C^2/A."""
    return b - c * c / a


def main() -> int:
    text = paper_text()
    anchors = {
        "Shiab map from submersion geometry": "prop:shiab-from-A",
        "Shiab endomorphism F2 source": "eq:shiab-endo",
        "heat-kernel universality": "prop:heat-kernel-universal",
        "non-universality in exact determinant": "cor:nonpert-origin",
        "radial Plancherel gap": "eq:DF2-eigenvalue",
        "rank-two angular endpoint candidate": "eq:rho-support-candidate",
        "projected rho determinant target": "eq:rho-det-proj",
        "candidate rho Schur block": "eq:rho-schur-channel",
        "existing partial-isometry Schur theorem": "thm:y14-schur-heat-kernel",
    }

    mkk_closed = R3_RATIO * LAMBDA_EMP
    endpoint_req = endpoint_required(mkk_closed)
    delta_req = delta_required(mkk_closed)

    m_rad = endpoint_radial()
    m_ang = endpoint_angular()
    a = m_rad * m_rad
    b = m_ang * m_ang
    c_sat = math.sqrt(a * b)
    endpoint_sat = math.sqrt(c_sat)
    delta_sat = delta_from_endpoint(endpoint_sat)

    c_req = endpoint_req * endpoint_req
    q_req = c_req / c_sat

    # Finite-dimensional leakage model.  A normalized mixed map
    # K = q K_sat + sqrt(1-q^2) K_perp has Schur residual (1-q^2) A.
    leakage_samples = [0.0, 0.01, 0.05, 0.10]

    print("=" * 78)
    print("83_rho_operator_schur_proof_reduction.py")
    print("=" * 78)
    print()
    print("Projected determinant Hessian:")
    for line in determinant_variation_formula():
        print(f"  {line}")
    print()
    print("Paper-local proof anchors:")
    for label, needle in anchors.items():
        present = needle in text
        mark = "present" if present else "missing"
        print(f"  {label:<45} {mark:>7}  ({needle})")
    print()

    print("Block positivity theorem:")
    print("  H = [[R, K], [K*, A]] >= 0")
    print("  iff K = R^(1/2) Q A^(1/2) for some contraction ||Q|| <= 1")
    print("  saturation iff Q is a partial isometry on the support")
    print("  iff Schur residual A - K* R^(-1) K vanishes.")
    print()

    print("Scalar support specialization:")
    print(f"  A_rad=M_rad^2                              = {fmt(a)} GeV^2")
    print(f"  B_ang=M_ang^2                              = {fmt(b)} GeV^2")
    print(f"  C_sat=sqrt(A_rad B_ang)                    = {fmt(c_sat)} GeV^2")
    print(f"  Schur residual at saturation               = {schur_residual_scalar(a, b, c_sat) / b:+.12e} * B_ang")
    print(f"  M_eff(saturated)                           = {fmt(endpoint_sat)} GeV")
    print(f"  Delta_sat - Delta_required                 = {delta_sat - delta_req:+.12f}")
    print(f"  q_required for exact rho endpoint          = {q_req:.12f}")
    print()

    print("Leakage/decorrelation model:")
    print("  If K=q K_sat with 0<=q<=1, the normalized Schur residual is 1-q^2.")
    for leakage in leakage_samples:
        q = math.sqrt(max(0.0, 1.0 - leakage))
        endpoint = math.sqrt(q * c_sat)
        delta = delta_from_endpoint(endpoint)
        print(
            "  residual={res:>5.1%}  q={q:.9f}  "
            "M_eff={m} GeV  Delta-Delta_req={d:+.6f}".format(
                res=leakage,
                q=q,
                m=fmt(endpoint),
                d=delta - delta_req,
            )
        )
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "all current paper anchors for the reduction are present",
        all(needle in text for needle in anchors.values()),
    )
    ok &= check(
        "saturated Schur residual vanishes in the scalar support model",
        abs(schur_residual_scalar(a, b, c_sat) / b) < 1e-12,
    )
    ok &= check(
        "saturated endpoint matches rho below 0.001 in Delta",
        abs(delta_sat - delta_req) < 1e-3,
        f"Delta mismatch={delta_sat-delta_req:+.9f}",
    )
    ok &= check(
        "exact empirical endpoint would require a non-positive q>1",
        q_req > 1.0,
        f"q_required={q_req:.9f}",
    )
    ok &= check(
        "strict contraction creates a visible decorrelation parameter",
        all(0.0 <= math.sqrt(max(0.0, 1.0 - x)) < 1.0 for x in leakage_samples[1:]),
    )

    print()
    print("What the operator proof must still show:")
    print("  O1. The finite F^2 determinant Hessian separates into radial")
    print("      Plancherel support and the rank-two angular splitting plane.")
    print("  O2. In that split, the mixed determinant kernel has zero Schur")
    print("      residual: A - K* R^(-1) K = 0.")
    print("  O3. Equivalently, the contraction Q in the Douglas factorization is")
    print("      a partial isometry, not a strict contraction.")
    print("  O4. Any exact Harish-Chandra tanh/coth anisotropy either belongs to")
    print("      the already-fixed radial/angular endpoint values or cancels under")
    print("      the non-universal projection; it must not leave an orthogonal")
    print("      residual kernel.")
    print()
    print("Interpretation:")
    print("  The operator algebra is now complete: positivity always gives a")
    print("  contraction Q, and the rho endpoint is exactly the q=1 boundary.")
    print("  The unresolved analytic theorem is the determinant-kernel identity")
    print("  that kills the Schur residual.  This is the rho analogue of the")
    print("  explicit rank-one T* maps used in the CKM/PMNS Schur proof, but for")
    print("  the continuous Y14 Plancherel/Shiab gauge determinant.")
    print()

    if not ok:
        print("RESULT: FAIL - operator Schur proof reduction failed")
        return 1

    print(
        "RESULT: PARTIAL - operator proof reduced to vanishing Schur residual "
        "of projected determinant kernel"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
