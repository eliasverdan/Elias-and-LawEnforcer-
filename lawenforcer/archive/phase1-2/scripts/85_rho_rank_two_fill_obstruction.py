#!/usr/bin/env python3
"""Coefficient-source rank-two obstruction for the rho Schur theorem.

The requested final step is:

    the projected finite F^2 determinant Hessian fills the rank-two
    non-universal gauge quotient and has zero radial/angular Schur
    residual.

Scripts 83--84 showed the Schur residual condition and verified that the
Shiab Clifford leg supplies partial isometries.  This script asks a
deliberately narrow question: does the currently derived aggregate
coefficient source contain two independent directions on the gauge
quotient?

Answer: not yet.  The derived Shiab/signature source treats SU(2)_L and
SU(2)_R equally.  After quotienting the universal direction, the vector

    s = (+1, -1, -1)

spans only one direction in the two-dimensional quotient of
(alpha_4, alpha_2L, alpha_2R).  The PS-to-SM observable map has rank two,
but the determinant source currently feeding it is rank one.

Therefore the independent-coefficient-source route does not force the
rank-two 2/9 angular projection.  A later Hessian-level audit
(`86_rho_projected_hessian_rank_two.py`) checks the actual quadratic
operator and shows that the Hessian support does fill the quotient; this
script should be read as the obstruction to the stronger claim that two
independent coefficient shifts have already been derived.

RESULT: PARTIAL/OBSTRUCTION means the independent L/R coefficient-source
route is not currently derived.  It does not rule out the Hessian polar
support route.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np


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
TRACeless_FIBRE_DIM = 9


def projector_universal(dim: int = 3) -> np.ndarray:
    one = np.ones((dim, 1), dtype=float) / math.sqrt(dim)
    return np.eye(dim) - one @ one.T


def ps_to_sm_difference_map() -> np.ndarray:
    return np.array(
        [
            [-1.0, 1.0, 0.0],
            [2.0 / 5.0, -1.0, 3.0 / 5.0],
        ]
    )


def rank(matrix: np.ndarray, tol: float = 1e-12) -> int:
    return int(np.linalg.matrix_rank(matrix, tol=tol))


def normalized(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    if n == 0.0:
        return v
    return v / n


def delta_required(mkk: float) -> float:
    coeff = (RHO_EXP * B12 - B23) / (1.0 + 3.0 * RHO_EXP / 5.0)
    return coeff * math.log(mkk / M_Z)


def endpoint_required(mkk: float) -> float:
    return LAMBDA_EMP * math.exp(-(delta_required(mkk) - OFFSET) / C_PERT)


def endpoint_radial() -> float:
    return LAMBDA_EMP * math.sqrt((10.0 / C_R2) * F6_OVER_F5 / RHO_FIBRE_SQ)


def endpoint_angular(rank_: int) -> float:
    return LAMBDA_EMP * (R3_RATIO ** (rank_ / TRACeless_FIBRE_DIM))


def delta_from_endpoint(endpoint: float) -> float:
    return C_PERT * math.log(LAMBDA_EMP / endpoint) + OFFSET


def fmt(x: float) -> str:
    return f"{x:.6e}"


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


def main() -> int:
    p_univ = projector_universal()
    diff = ps_to_sm_difference_map()

    shiab = np.array([1.0, -1.0, -1.0])
    lr = np.array([0.0, 1.0, -1.0])
    su4_vs_l = np.array([-1.0, 1.0, 0.0])

    q_shiab = p_univ @ shiab
    q_lr = p_univ @ lr
    q_su4_vs_l = p_univ @ su4_vs_l

    source_rank_shiab = rank(q_shiab.reshape(1, 3))
    source_rank_with_lr = rank(np.vstack([q_shiab, q_lr]))
    quotient_rank = rank(diff @ p_univ)
    observable_rank_shiab = rank((diff @ q_shiab).reshape(2, 1))

    mkk_closed = R3_RATIO * LAMBDA_EMP
    delta_req = delta_required(mkk_closed)
    endpoint_req = endpoint_required(mkk_closed)
    m_rad = endpoint_radial()

    rows = []
    for r in (1, 2):
        m_ang = endpoint_angular(r)
        m_eff = math.sqrt(m_rad * m_ang)
        delta = delta_from_endpoint(m_eff)
        rows.append((r, r / TRACeless_FIBRE_DIM, m_ang, m_eff, delta, delta - delta_req))

    text = paper_text()
    anchors = {
        "Shiab signs equal for SU(2)L/R": "eq:shiab-signs",
        "trace reversal forces alpha2L=alpha2R": r"\alpha_{2L}=\alpha_{2R}",
        "topological corrections are universal": "thm:topo-universal",
        "rank-two rho candidate currently stated": "eq:rho-support-candidate",
        "Schur residual target currently stated": "eq:rho-schur-residual",
    }

    print("=" * 78)
    print("85_rho_rank_two_fill_obstruction.py")
    print("=" * 78)
    print()
    print("Gauge quotient linear algebra:")
    print(f"  universal projector rank                    = {rank(p_univ)}")
    print(f"  PS-to-SM difference map rank on quotient    = {quotient_rank}")
    print(f"  Shiab/signature vector                      = {tuple(float(x) for x in shiab)}")
    print(f"  projected Shiab vector                      = {tuple(float(x) for x in q_shiab)}")
    print(f"  rank of derived Shiab source on quotient    = {source_rank_shiab}")
    print(f"  observable rank fed by Shiab source         = {observable_rank_shiab}")
    print(f"  independent L/R vector, if available        = {tuple(float(x) for x in q_lr)}")
    print(f"  rank with an extra L/R source               = {source_rank_with_lr}")
    print()
    print("Orthogonality diagnostics:")
    print(f"  <q_shiab, q_lr>                             = {float(np.dot(normalized(q_shiab), normalized(q_lr))):+.3e}")
    print(f"  <q_shiab, q_SU4vsL>                         = {float(np.dot(normalized(q_shiab), normalized(q_su4_vs_l))):+.3e}")
    print()

    print("Endpoint consequence of angular rank:")
    print(f"  M_required                                  = {fmt(endpoint_req)} GeV")
    for r, proj, m_ang, m_eff, delta, mismatch in rows:
        print(
            f"  rank={r}: projection={proj:.12f}, "
            f"M_ang={fmt(m_ang)} GeV, M_eff={fmt(m_eff)} GeV, "
            f"Delta-Delta_req={mismatch:+.6f}"
        )
    print()

    print("Paper anchors:")
    for label, needle in anchors.items():
        present = needle in text
        mark = "present" if present else "missing"
        print(f"  {label:<45} {mark:>7}  ({needle})")
    print()

    ok = True
    print("Integrity checks:")
    ok &= check(
        "the observable PS-to-SM quotient is rank two",
        quotient_rank == 2,
        f"rank={quotient_rank}",
    )
    ok &= check(
        "the derived Shiab/signature source is only rank one",
        source_rank_shiab == 1,
        f"rank={source_rank_shiab}",
    )
    ok &= check(
        "an independent L/R source would fill rank two",
        source_rank_with_lr == 2,
        f"rank={source_rank_with_lr}",
    )
    ok &= check(
        "rank-one angular projection does not close rho",
        abs(rows[0][5]) > 0.05,
        f"rank1 mismatch={rows[0][5]:+.6f}",
    )
    ok &= check(
        "rank-two angular projection is the numerically sharp candidate",
        abs(rows[1][5]) < 1e-3,
        f"rank2 mismatch={rows[1][5]:+.6f}",
    )
    ok &= check(
        "paper contains the anchors diagnosing the obstruction",
        all(needle in text for needle in anchors.values()),
    )

    print()
    print("Interpretation:")
    print("  The independent coefficient-source route does not follow from the")
    print("  current ingredients.  The observable coupling quotient is rank two,")
    print("  but the aggregate finite F^2 coefficient source from Shiab/signature")
    print("  is SU(2)_L/SU(2)_R symmetric and hence rank one on that quotient.")
    print("  A separate L/R coefficient source would fill rank two, but is not")
    print("  currently derived.  This does not rule out the Hessian-support")
    print("  route: the determinant object is a quadratic Hessian, audited")
    print("  separately in script 86.  The numerical success of 2/9 therefore")
    print("  marks a polar-support theorem target, not an independent-source")
    print("  result.")
    print()

    if not ok:
        print("RESULT: FAIL - coefficient-source obstruction audit failed internally")
        return 1

    print(
        "RESULT: PARTIAL - coefficient-source obstruction: current aggregate "
        "finite F^2 source is rank one; Hessian polar-support route must do "
        "the rank-two work"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
