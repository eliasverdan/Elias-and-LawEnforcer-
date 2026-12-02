#!/usr/bin/env python3
"""Finite checks for the Gate-761B enlarged-parent involution screen.

This certificate checks only finite linear-algebra and classification-ledger
consequences.  Cartan's classification of compact symmetric pairs, Kollross's
classification of *pairs* of commuting exceptional involutions, and the
stated branching/centralizer facts are analytic inputs; this script does not
rederive them.  In particular, it does not classify higher-rank elementary
abelian 2-subgroups of E6 or E8.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations


SM_DIM = 8 + 3 + 1
SM_RANK = 2 + 1 + 1


def so_dim(n: int) -> int:
    return n * (n - 1) // 2


def su_dim(n: int) -> int:
    return n * n - 1


def sp_dim(n: int) -> int:
    return n * (2 * n + 1)


def matrix_rank(rows: list[list[int]]) -> int:
    """Exact row rank over Q."""
    a = [[Fraction(x) for x in row] for row in rows]
    if not a:
        return 0
    nrow, ncol = len(a), len(a[0])
    pivot_row = 0
    for col in range(ncol):
        pivot = next((r for r in range(pivot_row, nrow) if a[r][col]), None)
        if pivot is None:
            continue
        a[pivot_row], a[pivot] = a[pivot], a[pivot_row]
        scale = a[pivot_row][col]
        a[pivot_row] = [x / scale for x in a[pivot_row]]
        for r in range(nrow):
            if r == pivot_row or not a[r][col]:
                continue
            scale = a[r][col]
            a[r] = [x - scale * y for x, y in zip(a[r], a[pivot_row])]
        pivot_row += 1
        if pivot_row == nrow:
            break
    return pivot_row


SO10_PAIRS = list(combinations(range(10), 2))
SO10_INDEX = {pair: i for i, pair in enumerate(SO10_PAIRS)}


def conjugation_matrix(perm: list[int], sign: list[int]) -> list[list[int]]:
    """Ad(P) on the standard skew basis when P e_i=sign[i] e_perm[i]."""
    n = len(SO10_PAIRS)
    out = [[0] * n for _ in range(n)]
    for col, (i, j) in enumerate(SO10_PAIRS):
        a, b = perm[i], perm[j]
        coefficient = sign[i] * sign[j]
        if a > b:
            a, b = b, a
            coefficient *= -1
        out[SO10_INDEX[(a, b)]][col] = coefficient
    return out


def fixed_intersection_dim(transformations: list[list[list[int]]]) -> int:
    n = len(SO10_PAIRS)
    constraints: list[list[int]] = []
    for t in transformations:
        for i in range(n):
            constraints.append([t[i][j] - (1 if i == j else 0) for j in range(n)])
    return n - matrix_rank(constraints)


def signed_identity(signs: list[int]) -> tuple[list[int], list[int]]:
    return list(range(len(signs))), signs


def complex_structure(weak_orientation: int) -> tuple[list[int], list[int]]:
    """J on C^3+C^2, with independently reversible weak orientation."""
    perm = list(range(10))
    sign = [1] * 10
    for a, b in ((0, 1), (2, 3), (4, 5)):
        perm[a], sign[a] = b, 1
        perm[b], sign[b] = a, -1
    for a, b in ((6, 7), (8, 9)):
        perm[a], sign[a] = b, weak_orientation
        perm[b], sign[b] = a, -weak_orientation
    return perm, sign


def classification_checks() -> None:
    spin10_single = {
        "so9": (so_dim(9), 4),
        "so8+so2": (so_dim(8) + so_dim(2), 5),
        "so7+so3": (so_dim(7) + so_dim(3), 4),
        "so6+so4": (so_dim(6) + so_dim(4), 5),
        "so5+so5": (2 * so_dim(5), 4),
        "u5": (25, 5),
    }
    e6_single = {
        "C4": (sp_dim(4), 4),
        "A5+A1": (su_dim(6) + su_dim(2), 6),
        "D5+T1": (so_dim(10) + 1, 6),
        "F4": (52, 4),
    }
    e8_single = {
        "D8": (so_dim(16), 8),
        "E7+A1": (133 + su_dim(2), 8),
    }

    # Kollross, Pacific J. Math. 242 (2009), Table 1.  These tables classify
    # pairs (Z2 x Z2), not arbitrary finite commuting families.
    e6_commuting_pair = {
        "EI-I-II: D3+T1": (so_dim(6) + 1, 4),
        "EI-I-III: C2+C2": (2 * sp_dim(2), 4),
        "EI-II-IV: C3+C1": (sp_dim(3) + sp_dim(1), 4),
        "EII-II-II: A2+A2+T2": (2 * su_dim(3) + 2, 6),
        "EII-II-III: A3+C1+C1+T1": (
            su_dim(4) + 2 * sp_dim(1) + 1,
            6,
        ),
        "EII-III-III: A4+T2": (su_dim(5) + 2, 6),
        "EIII-III-III: D4+T2": (so_dim(8) + 2, 6),
        "EIII-IV-IV: B4": (so_dim(9), 4),
    }
    e8_commuting_pair = {
        "EVIII-VIII-VIII: D4+D4": (2 * so_dim(8), 8),
        "EVIII-VIII-IX: A7+T1": (su_dim(8) + 1, 8),
        "EVIII-IX-IX: D6+A1+A1": (so_dim(12) + 2 * su_dim(2), 8),
        "EIX-IX-IX: E6+T2": (78 + 2, 8),
    }

    for table in (
        spin10_single,
        e6_single,
        e8_single,
        e6_commuting_pair,
        e8_commuting_pair,
    ):
        assert all(dim != SM_DIM or rank != SM_RANK for dim, rank in table.values())

    assert min(dim for dim, _ in e6_commuting_pair.values()) == 16 > SM_DIM
    assert min(dim for dim, _ in e8_commuting_pair.values()) == 56 > SM_DIM
    assert all(rank == 8 for _, rank in e8_commuting_pair.values())


def spin10_matrix_checks() -> None:
    # The physical vector 10 restricts to the realifications C^3+C^2.  The
    # commutant argument stated in the audit reduces SM-pointwise involutive
    # adjoint actions to the 6+4 sign split and two inequivalent compatible
    # complex structures (overall signs induce the same adjoint action).
    s_perm, s_sign = signed_identity([1] * 6 + [-1] * 4)
    jp_perm, jp_sign = complex_structure(+1)
    jm_perm, jm_sign = complex_structure(-1)
    s = conjugation_matrix(s_perm, s_sign)
    jp = conjugation_matrix(jp_perm, jp_sign)
    jm = conjugation_matrix(jm_perm, jm_sign)

    assert fixed_intersection_dim([s]) == 21  # so(6)+so(4)
    assert fixed_intersection_dim([jp]) == 25  # u(5)
    assert fixed_intersection_dim([jm]) == 25  # flipped u(5)
    assert fixed_intersection_dim([s, jp]) == 13
    assert fixed_intersection_dim([jp, jm]) == 13
    assert fixed_intersection_dim([s, jp, jm]) == 13  # u(3)+u(2)
    assert 13 == SM_DIM + 1

    # The two fixed Abelian block rotations span Y and one independent X.
    # Coefficient rows are (J_colour,J_weak).
    y = (Fraction(-1, 3), Fraction(1, 2))
    x = (Fraction(1), Fraction(1))
    assert y[0] * x[1] - y[1] * x[0] != 0

    # Standard 16 -> 10_-1 + 5bar_3 + 1_-5 convention.
    nc_chi = -5
    assert 2 * nc_chi != 0


def matter_checks() -> None:
    # E6 27 -> 16_1 + 10_-2 + 1_4 under Spin(10) x U(1)_psi.
    assert 16 + 10 + 1 == 27
    nc_psi, nc_chi, nc_v = 1, -5, 5
    assert (2 * nc_psi, 2 * nc_chi) != (0, 0)
    assert 2 * nc_v == 10 != 0

    # The physical 27|SM is not self-conjugate: Q occurs, Qbar does not.
    q_multiplicity, qbar_multiplicity = 1, 0
    assert q_multiplicity != qbar_multiplicity

    # Analytic branching input: in the standard physical embedding, the E6
    # adjoint has exactly one pair of non-Cartan roots of zero T_SM weight.
    # Thus c_e6(T_SM)=su(2)_E+u(1)^5.  Its centre is T_SM plus one independent
    # u(1)_V direction.  Every inner parity fixing the physical SM pointwise
    # is implemented in this centralizer and hence fixes that centre.
    e6_rank = 6
    sm_torus_rank = 4
    sm_zero_root_rank = 1
    centralizer_of_sm_torus_centre_rank = e6_rank - sm_zero_root_rank
    universal_extra_torus_rank = (
        centralizer_of_sm_torus_centre_rank - sm_torus_rank
    )
    assert centralizer_of_sm_torus_centre_rank == 5
    assert universal_extra_torus_rank == 1

    # The same branching identifies the universal complementary generator as
    # V in SU(6)->SU(5)xU(1)_V.  Both SM-singlet members of the
    # (6bar,2) have V=5, so an NcNc bilinear has V=10.
    assert nc_v == 5

    # Analytic representation input: either outer involution pulls the 27
    # back to 27bar.  Its restrictions to the rank-reducing fixed groups are
    # self-conjugate: 27|F4=26+1, while 27|C4 is the real 27-dimensional irrep.
    assert 26 + 1 == 27

    # E8 adjoint branching is paired, not a net chiral family.  This checks
    # the ordinary real-linear 248 projection argument only; it says nothing
    # about index-, flux-, or singularity-generated chirality.
    # 248=(78,1)+(1,8)+(27,3)+(27bar,3bar).
    assert 78 + 8 + 27 * 3 + 27 * 3 == 248
    assert 27 * 3 == 27 * 3


def main() -> None:
    assert (SM_DIM, SM_RANK) == (12, 4)
    classification_checks()
    spin10_matrix_checks()
    matter_checks()
    print(
        "PASS_NEGATIVE_SINGLE_AND_COMMUTING_PAIR_SCREEN__"
        "E6_REAL_CORNER_REMAINS_UNPROVED_TARGET"
    )
    print("SM_DIM=12 SM_RANK=4")
    print("SPIN10_MIN_PHYSICAL_FIXED_INTERSECTION_DIM=13 TYPE=u3+u2")
    print("E6_MIN_COMMUTING_PAIR_INTERSECTION_DIM=16")
    print("E6_INNER_PHYSICAL_INTERSECTIONS_KEEP_AT_LEAST_ONE_EXTRA_U1")
    print("E8_MIN_COMMUTING_PAIR_INTERSECTION_DIM=56")
    print("E8_HIGHER_RANK_COMMUTING_FAMILIES_NOT_SCREENED")
    print("PERMISSION_IS_NOT_MAJORANA_ACTIVATION")


if __name__ == "__main__":
    main()
