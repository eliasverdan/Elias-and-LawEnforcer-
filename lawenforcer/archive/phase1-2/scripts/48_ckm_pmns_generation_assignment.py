#!/usr/bin/env python3
"""
48_ckm_pmns_generation_assignment.py
====================================

First matrix-level audit in the v91 CKM/PMNS generation-assignment
campaign.

Scripts 31--33 establish the exact T* selection and normalized Haar
overlap layer.  This script asks what that layer already fixes about
the generation assignment and what remains open:

  * reuse the full T* irrep overlap probes from script 32;
  * verify that the two conjugate charged channels are nonzero and
    exactly degenerate, while the opposite conventions vanish;
  * construct the Z3 seesaw texture in the q=(0,1,2) basis;
  * enumerate the six assignments P=(q_tau,q_mu,q_e);
  * identify the two assignments that place the maximal q1-q2
    neutrino rotation in the atmospheric (mu,tau) plane;
  * record the obstruction: the current scalar/Haar T* data cannot
    choose between the two atmospheric conjugates or generate the CKM
    off-diagonal matrix entries.

Dependencies: numpy only, plus dynamic reuse of script 32.
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib.util
import itertools
import math
from pathlib import Path
import sys
from typing import Dict, Sequence, Tuple

import numpy as np


TOL = 1e-10
FLAVOURS = ("tau", "mu", "e")


def load_script32():
    path = Path(__file__).with_name("32_tstar_wavefunction_integrals.py")
    spec = importlib.util.spec_from_file_location("tstar_wavefunction_integrals_32", path)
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


def irrep_label(sectors: Tuple[Tuple[int, str, int], ...]) -> str:
    def one(sector: Tuple[int, str, int]) -> str:
        m, kind, twist = sector
        if kind == "3":
            return f"(m={m},3)"
        return f"(m={m},{kind}_{twist})"

    return " x ".join(one(s) for s in sectors)


@dataclass(frozen=True)
class ProbeSummary:
    name: str
    sectors: Tuple[Tuple[int, str, int], Tuple[int, str, int], Tuple[int, str, int]]
    left_dims: Tuple[int, int, int]
    rank: int
    frobenius: float
    max_abs_entry: float


def exact_tstar_probe() -> Dict[str, ProbeSummary]:
    s32 = load_script32()
    group = s32.tstar_elements()
    q8 = s32.commutator_subgroup(group)
    charges = s32.quotient_charge_map(group, q8)

    probes = {
        "neutral": ((0, "1", 0), (1, "2", 0), (1, "2", 0)),
        "charged_12": ((4, "1", 1), (3, "2", 2), (1, "2", 0)),
        "charged_21": ((4, "1", 2), (3, "2", 1), (1, "2", 0)),
        "forbidden_11": ((4, "1", 1), (3, "2", 1), (1, "2", 0)),
        "forbidden_22": ((4, "1", 2), (3, "2", 2), (1, "2", 0)),
    }

    summaries: Dict[str, ProbeSummary] = {}
    print("\nExact T* irrep overlap probes:")
    for name, sectors in probes.items():
        _, result = s32.exact_irrep_overlap_matrix(sectors, group, charges)
        summary = ProbeSummary(
            name=name,
            sectors=sectors,
            left_dims=result.left_dims,
            rank=result.rank,
            frobenius=result.frobenius,
            max_abs_entry=result.max_abs_entry,
        )
        summaries[name] = summary
        print(
            f"  {name:12s} {irrep_label(sectors):44s} "
            f"left={summary.left_dims} rank={summary.rank} "
            f"||I||_F={summary.frobenius:.12g}"
        )

    neutral = summaries["neutral"].frobenius
    charged_12 = summaries["charged_12"].frobenius
    charged_21 = summaries["charged_21"].frobenius
    print("\nNormalized Frobenius ratios:")
    print(f"  charged_12 / neutral = {charged_12 / neutral:.12g}")
    print(f"  charged_21 / neutral = {charged_21 / neutral:.12g}")

    return summaries


def z3_seesaw_texture(
    a: float = 2.0,
    b: float = 3.0,
    c: float = 5.0,
    m_tau_mu: float = 7.0,
    m_ee: float = 11.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (M_R, m_D, m_nu, expected m_nu) in q=(0,1,2) order."""
    mr = np.array(
        [
            [0.0, m_tau_mu, 0.0],
            [m_tau_mu, 0.0, 0.0],
            [0.0, 0.0, m_ee],
        ]
    )
    md = np.array(
        [
            [0.0, 0.0, a],
            [0.0, b, 0.0],
            [c, 0.0, 0.0],
        ]
    )
    mnu = -md @ np.linalg.inv(mr) @ md.T
    expected = -np.array(
        [
            [a * a / m_ee, 0.0, 0.0],
            [0.0, 0.0, b * c / m_tau_mu],
            [0.0, b * c / m_tau_mu, 0.0],
        ]
    )
    return mr, md, mnu, expected


def charge_to_flavour(p_assignment: Tuple[int, int, int]) -> Tuple[str, str, str]:
    """Convert P=(q_tau,q_mu,q_e) to flavours in q0,q1,q2 order."""
    q_to_flavour: Dict[int, str] = {}
    for flavour, charge in zip(FLAVOURS, p_assignment):
        q_to_flavour[charge] = flavour
    return tuple(q_to_flavour[q] for q in range(3))


def rotation_plane(flavour_by_q: Sequence[str]) -> str:
    pair = frozenset((flavour_by_q[1], flavour_by_q[2]))
    if pair == frozenset(("mu", "tau")):
        return "theta23 atmospheric"
    if pair == frozenset(("e", "tau")):
        return "theta13 reactor"
    if pair == frozenset(("e", "mu")):
        return "theta12 solar"
    raise AssertionError(pair)


def enumerate_assignments() -> Tuple[Tuple[int, int, int], ...]:
    rows = []
    print("\nGeneration assignments:")
    print("  convention: P=(q_tau,q_mu,q_e)")
    print("  P           q0->   q1->   q2->   leading maximal plane")
    for assignment in itertools.permutations((0, 1, 2)):
        by_q = charge_to_flavour(assignment)
        plane = rotation_plane(by_q)
        rows.append((assignment, by_q, plane))
        print(
            f"  {assignment!s:11s} {by_q[0]:5s}  {by_q[1]:5s}  "
            f"{by_q[2]:5s}  {plane}"
        )

    viable = tuple(row[0] for row in rows if row[2] == "theta23 atmospheric")
    print("\nAtmospheric assignments:")
    for assignment in viable:
        by_q = charge_to_flavour(assignment)
        print(f"  P={assignment}: q0->{by_q[0]}, q1->{by_q[1]}, q2->{by_q[2]}")
    return viable


def leading_pmns_for_assignment(assignment: Tuple[int, int, int]) -> np.ndarray:
    """Leading neutrino diagonalisation in PMNS flavour order."""
    by_q = charge_to_flavour(assignment)
    index = {flavour: i for i, flavour in enumerate(("e", "mu", "tau"))}

    # Columns are the isolated q0 state and the two q1/q2 eigenvectors.
    u_q = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, 1 / math.sqrt(2), 1 / math.sqrt(2)],
            [0.0, -1 / math.sqrt(2), 1 / math.sqrt(2)],
        ]
    )
    perm = np.zeros((3, 3))
    for q, flavour in enumerate(by_q):
        perm[index[flavour], q] = 1.0
    return perm @ u_q


def main() -> int:
    print("=" * 72)
    print("48_ckm_pmns_generation_assignment.py")
    print("=" * 72)

    ok = True
    summaries = exact_tstar_probe()

    neutral = summaries["neutral"].frobenius
    charged_12 = summaries["charged_12"].frobenius
    charged_21 = summaries["charged_21"].frobenius
    forbidden_11 = summaries["forbidden_11"].frobenius
    forbidden_22 = summaries["forbidden_22"].frobenius

    ok &= check("neutral 1_0 x 2_0 x 2_0 channel is nonzero", neutral > 1e-8)
    ok &= check("charged 1_1 x 2_2 x 2_0 channel is nonzero", charged_12 > 1e-8)
    ok &= check("charged 1_2 x 2_1 x 2_0 channel is nonzero", charged_21 > 1e-8)
    ok &= check("opposite 1_1 x 2_1 x 2_0 convention vanishes", forbidden_11 < 1e-10)
    ok &= check("opposite 1_2 x 2_2 x 2_0 convention vanishes", forbidden_22 < 1e-10)
    ok &= check(
        "conjugate charged channels are degenerate",
        abs(charged_12 - charged_21) < 1e-10,
        f"difference={abs(charged_12 - charged_21):.3e}",
    )
    ok &= check(
        "charged/neutral normalized Haar ratio is sqrt(2)",
        abs(charged_12 / neutral - math.sqrt(2)) < 1e-10,
        f"ratio={charged_12 / neutral:.12g}",
    )

    print("\nZ3 seesaw texture in q=(0,1,2) order:")
    mr, md, mnu, expected = z3_seesaw_texture()
    print("  M_R =")
    print(mr)
    print("  m_D =")
    print(md)
    print("  m_nu = -m_D M_R^{-1} m_D^T =")
    print(mnu)
    ok &= check(
        "seesaw gives isolated q0 plus off-diagonal q1-q2 block",
        np.allclose(mnu, expected, atol=TOL),
    )

    charged_lepton_left = md @ md.T
    ok &= check(
        "leading charged-lepton permutation texture has diagonal left Gram",
        np.allclose(charged_lepton_left, np.diag(np.diag(charged_lepton_left)), atol=TOL),
    )

    viable = enumerate_assignments()
    ok &= check(
        "exactly two assignments give leading atmospheric mixing",
        viable == ((1, 2, 0), (2, 1, 0)),
        f"viable={viable}",
    )
    ok &= check(
        "atmospheric assignments are precisely q_e=0 with q_mu,q_tau={1,2}",
        all(assignment[2] == 0 and set(assignment[:2]) == {1, 2} for assignment in viable),
    )

    print("\nLeading PMNS matrices for atmospheric assignments:")
    for assignment in viable:
        matrix = leading_pmns_for_assignment(assignment)
        print(f"  P={assignment}")
        print(np.array2string(matrix, precision=6, suppress_small=True))
        ok &= check(
            f"P={assignment} has |U_e3|=0 at strict leading order",
            abs(matrix[0, 2]) < TOL,
        )

    print("\nInterpretation:")
    print("  The exact scalar/Haar T* data fixes the allowed conjugate")
    print("  charged channels and excludes the opposite conventions.")
    print("  It does not yet choose P=(1,2,0) versus P=(2,1,0), because")
    print("  the conjugate charged-channel norms are equal.")
    print("  The strict Z3 charged-lepton texture is a permutation texture,")
    print("  so CKM and the observed reactor angle require subleading")
    print("  operator-selected off-diagonal matrices, not only scalar norms.")

    # === INTEGRITY CHECK ===
    print("\n" + "=" * 72)
    print("INTEGRITY CHECK")
    print("=" * 72)
    print("Paper claim audited:")
    print("  1. The q1-q2 seesaw pair gives one leading maximal rotation.")
    print("  2. Only assignments placing q1,q2 on mu,tau give theta23.")
    print("  3. The current exact T* scalar overlaps do not yet derive the")
    print("     full CKM/PMNS matrices or the mu/tau ordering.")
    print("\nComputation:")
    print(f"  1. T* charged conjugate norms: {charged_12:.12g}, {charged_21:.12g}")
    print(f"  2. Atmospheric assignments: {viable}")
    print("  3. Leading charged-lepton left Gram is diagonal.")
    print("\nRESULT: " + ("PASS" if ok else "FAIL") + " - CKM/PMNS generation-assignment audit")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
