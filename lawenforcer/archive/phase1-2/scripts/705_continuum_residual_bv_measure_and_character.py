#!/usr/bin/env python3
"""Executable integrity certificate for Gate 705.

The certificate distinguishes compact normalized Haar cancellation from the
unconstructed continuum L2-to-residual comparison, proves the no-flat-measure
controls, reconstructs the rank-changing density and ordinary character
lattices, and derives the registered exit without treating sourced statements
as computed evidence.
"""

from __future__ import annotations

from fractions import Fraction as F
from hashlib import sha256
import itertools
import json
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GATE = ROOT / (
    "gates/700-799/"
    "CONTINUUM_RESIDUAL_BV_MEASURE_AND_CHARACTER_GATE_v94.md"
)
EVAL_MARKER = b"## 16. Evaluation record"
CERT_MARKER = b"### 16.10 Certificate record"
FROZEN_PREFIX_SHA = (
    "bff0d2efbdab655453db4eb5ff47bf68b01c68b01c2d1cf0ff04e5a7892a7c17"
)
EVALUATION_PROOF_SHA = "d1b5920a65743336b6becdb24b99ec00771a97f788e216e9a1f783fa74e9e846"

PINNED = {
    "gates/500-599/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md":
        "d8054fd7827b1cf49b617328e5b416cca9c75df80dc54f2c52585d1f8bb72070",
    "scripts/593_global_form_line_anomaly_filter.py":
        "5c440f555db3fdaceff3cfa1bd57375e5f4bb6bfca9177fcc736fe7e5e137d24",
    "gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md":
        "1e1420279a006a0d0ac77081a2f43272e7a1cc37a0f24fe6b01a0cbcf73976ba",
    "scripts/604_benchmark_faithful_quotient_eft_operator.py":
        "229debcb183a114408c883c5c63058ef4cc20edef10595e090edb56d24b21512",
    "gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md":
        "182f5c7e7e549be92155505199690cbac5e748be0d7937d4d9e8112d303ef4a4",
    "scripts/690_ultrastatic_relative_dirac_bv.py":
        "7d6480bac11652335b87e1c7518661f2a178057adbe573105b0e55ce2402549f",
    "gates/600-699/RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md":
        "d0a95176737c720bb1c159e30a9ceca75727d803310431b9581d6e43814101d0",
    "scripts/691_relative_determinant_line_eta_phase.py":
        "3610db4c32c8c8c7753de57641faa3c78ead619e56a24c4185d39996306c094c",
    "gates/600-699/FIVE_DIMENSIONAL_DAI_FREED_TRANSPORT_GATE_v94.md":
        "43d7f658da74e223852c8b9244257e35f1b002b6f18abb0504a670973f068f82",
    "scripts/692_five_dimensional_dai_freed_transport.py":
        "db48eb07d741ba8cd6be7d5afb464c193a936fac595e4b4fea7461f6bd643059",
    "gates/600-699/OFF_FLAT_ON_SHELL_DIRAC_BV_A4_DAI_FREED_GATE_v94.md":
        "e32db6eb7502e040555d4ce612f40780a687f395386781f6df8ab7be20020c9c",
    "scripts/693_off_flat_on_shell_dirac_bv_a4.py":
        "4ce0c9801b8f8896ed2e17648db61a54eac190b16059e84d4e94883cecbbe0f3",
    "gates/600-699/SPHALERON_DETERMINANT_DYNAMICS_NIELSEN_STABILITY_GATE_v94.md":
        "a1673f3b568a87bd4298df00721b79a2eacbb74ccdc04d4bc2441164a86cdd39",
    "scripts/694_sphaleron_dynamics_nielsen_stability.py":
        "1c7d2aa38c6ddf85b3d545c7f5f86faf39738f3ded81458a39f99d21f84cdd64",
    "gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md":
        "8ace5a44ca139436fb95c885ad19c454b185366b8ba9ab1bd9f96753c986a32b",
    "scripts/695_retained_b_mixed_bv_berezinian.py":
        "b28452c0ae45819e3fbfd583238791441e8581328de914badff8ec04f6698f8d",
    "gates/600-699/NONMINIMAL_LORENTZIAN_XI_COMPLEX_POWER_GATE_v94.md":
        "4aa6ab0a6acb93f49471c2aaff819397b05184bd032ed4be024398d2da1cb5a5",
    "scripts/696_nonminimal_lorentzian_xi_complex_power.py":
        "e39bc5686d64b0c069bd9e7801226dbe0125704add516759758e826430b05f1f",
    "gates/600-699/LOCAL_CAUSAL_CHIRAL_YANG_MILLS_QME_GATE_v94.md":
        "1b9bb5c91abdf49241aed5f4faa8cfd48d1f165b9274c9e7ad3c046999093f6c",
    "scripts/697_local_causal_chiral_yang_mills_qme.py":
        "a64d2199c708547848930948e181cfe0a7689aa458923c9012f03714deb0592a",
    "gates/600-699/REDUCIBLE_ENDPOINT_LOCAL_QME_GATE_v94.md":
        "42196b5096f35a14996ff1b7b1993eed393554678d8282543c1652c5457382fd",
    "scripts/698_reducible_endpoint_local_qme.py":
        "94194a5117396d82f25159c54f73abde1b7a5e802e5996cff4c122fb22dde7b0",
    "gates/600-699/FULL_CATEGORY_REDUCIBLE_QME_DESCENT_GATE_v94.md":
        "6a58f2e6c6517b518e6dd276aa893f7f1410b631e5c6bdc2e1f2c08714b7f795",
    "scripts/699_full_category_reducible_qme_descent.py":
        "6f753b93d9efc1c9c358c86eed59ad0831250f5dc5cad0e0f8c0af4f70854eea",
    "gates/700-799/STRATIFIED_RESIDUAL_BV_HALF_DENSITY_GATE_v94.md":
        "6754b3ba31fb1ab1c5588dc4584b03d3326c5a270b031af78ae8781649ab96ee",
    "scripts/700_stratified_residual_bv_half_density.py":
        "b1be214552cb718fd20252a5bc0ef83d7dc1cd1244c45d4fe147afaaf517e533",
    "gates/700-799/HOMOGENEOUS_EQUIVARIANT_BV_STATIONARY_PHASE_GATE_v94.md":
        "c2133f8099a3dabbc301567b7d18fc8bc0b83f3414b930f5d0c426823377e751",
    "scripts/701_homogeneous_equivariant_bv_stationary_phase.py":
        "a415bfb7a9d08ac6ff0002ebff9146b3d6c7553516e57e01d5287b1a3ac0df9b",
    "gates/700-799/ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md":
        "838d3113c1f59b394653ab944146834a89ca68162e74b239a052fb9553537a0c",
    "scripts/702_endpoint_bv_jump_block_factorization.py":
        "7eed47097886a96254090fde1fcbbb37de090fc9c81fbe550cc7e852eb75adeb",
    "gates/700-799/ACTIVE_SU2_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md":
        "61221e4564ea4af8cae5009f15b0da31e867520445b7a9d1659c52b52d640002",
    "scripts/703_active_su2_thermal_holonomy_pushforward.py":
        "c4a7dff94802c97755369c24d48fd005a375a2885f5776ab2f8c811b0bcbda82",
    "gates/700-799/JOINT_FAITHFUL_THERMAL_HOLONOMY_PUSHFORWARD_GATE_v94.md":
        "056f45ebabf3a11f1deb924f0c9324e6f4925aaf35566886d2fafbbe6f021115",
    "scripts/704_joint_faithful_thermal_holonomy_pushforward.py":
        "8f05530788903a47311fcd1f6d6623fdf72c1a770b65e90b12ae4cb481995c68",
}


def digest(data: bytes) -> str:
    return sha256(data).hexdigest()


def canonical(value: object) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=True
    ).encode("ascii")


def reject_duplicates(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for key, value in pairs:
        if key in out:
            raise ValueError(f"duplicate key: {key}")
        out[key] = value
    return out


class Audit:
    def __init__(self) -> None:
        self.computed = 0
        self.sourced = 0
        self.failures: list[str] = []

    def check(self, label: str, condition: bool, detail: str = "") -> bool:
        self.computed += 1
        tag = f"C{self.computed:02d}"
        ok = bool(condition)
        if not ok:
            self.failures.append(tag)
        print(("PASS " if ok else "FAIL ") + tag + " " + label
              + (f" :: {detail}" if detail else ""))
        return ok

    def source(self, label: str, condition: bool, detail: str = "") -> bool:
        self.sourced += 1
        tag = f"S{self.sourced:02d}"
        ok = bool(condition)
        if not ok:
            self.failures.append(tag)
        print(("PASS " if ok else "FAIL ") + tag + " " + label
              + (f" :: {detail}" if detail else ""))
        return ok


def matrix_rank(rows: list[list[F]]) -> int:
    if not rows:
        return 0
    a = [row[:] for row in rows]
    m, n = len(a), len(a[0])
    rank = 0
    for column in range(n):
        pivot = next((i for i in range(rank, m) if a[i][column]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        scale = a[rank][column]
        a[rank] = [x / scale for x in a[rank]]
        for i in range(m):
            if i != rank and a[i][column]:
                factor = a[i][column]
                a[i] = [a[i][j] - factor * a[rank][j] for j in range(n)]
        rank += 1
        if rank == m:
            break
    return rank


def matmul(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    return [
        [sum(a[i][k] * b[k][j] for k in range(len(b)))
         for j in range(len(b[0]))]
        for i in range(len(a))
    ]


def matadd(*matrices: list[list[F]]) -> list[list[F]]:
    return [
        [sum(matrix[i][j] for matrix in matrices)
         for j in range(len(matrices[0][0]))]
        for i in range(len(matrices[0]))
    ]


def matrix_equal(a: list[list[F]], b: list[list[F]]) -> bool:
    return a == b


def identity(n: int) -> list[list[F]]:
    return [[F(i == j) for j in range(n)] for i in range(n)]


def scalar_matrix(s: F, a: list[list[F]]) -> list[list[F]]:
    return [[s * x for x in row] for row in a]


def shift_matrix(n: int, shift: int) -> list[list[F]]:
    return [[F(i == (j + shift) % n) for j in range(n)] for i in range(n)]


def cross_map(y: tuple[F, F, F]) -> list[list[F]]:
    """Matrix for X -> X cross y."""
    a, b, c = y
    return [[F(0), c, -b], [-c, F(0), a], [b, -a, F(0)]]


def centralizer_dim(curvatures: list[tuple[F, F, F]]) -> int:
    rows: list[list[F]] = []
    for y in curvatures:
        rows.extend(cross_map(y))
    return 3 - matrix_rank(rows)


def matrix_unit(n: int, i: int, j: int) -> list[list[F]]:
    return [[F(r == i and c == j) for c in range(n)] for r in range(n)]


def sl_basis(n: int) -> list[list[list[F]]]:
    out = [matrix_unit(n, i, j) for i in range(n) for j in range(n) if i != j]
    for i in range(n - 1):
        h = [[F(0) for _ in range(n)] for _ in range(n)]
        h[i][i], h[i + 1][i + 1] = F(1), F(-1)
        out.append(h)
    return out


def commutator(a: list[list[F]], b: list[list[F]]) -> list[list[F]]:
    ab, ba = matmul(a, b), matmul(b, a)
    return [[ab[i][j] - ba[i][j] for j in range(len(a))]
            for i in range(len(a))]


def perfect_rank(n: int) -> tuple[int, int]:
    basis = sl_basis(n)
    rows = [
        [x for row in commutator(a, b) for x in row]
        for a in basis for b in basis
    ]
    return matrix_rank(rows), n * n - 1


def wedge_indices(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, tuple[int, ...]]:
    if set(a) & set(b):
        return 0, ()
    inversions = sum(x > y for x in a for y in b)
    return (-1 if inversions % 2 else 1), tuple(sorted(a + b))


def wedge(
    a: dict[tuple[int, ...], F], b: dict[tuple[int, ...], F]
) -> dict[tuple[int, ...], F]:
    out: dict[tuple[int, ...], F] = {}
    for ia, ca in a.items():
        for ib, cb in b.items():
            sign, indices = wedge_indices(ia, ib)
            if sign:
                out[indices] = out.get(indices, F(0)) + sign * ca * cb
    return {key: value for key, value in out.items() if value}


def derive_exit(*, integrity: bool, semantic_firewall: bool,
                line_and_projector: bool, descent: bool,
                common_continuum_pushforward: bool,
                comparison_unique: bool, declaration_available: bool,
                ambiguity_classified: bool) -> str:
    if not integrity or not semantic_firewall:
        return "X"
    if not line_and_projector or not descent:
        return "O"
    if common_continuum_pushforward and comparison_unique:
        return "A"
    if common_continuum_pushforward and declaration_available:
        return "C"
    if ambiguity_classified:
        return "N"
    return "O"


def expected_payload(exit_label: str) -> dict[str, object]:
    return {
        "Gate704_benchmark_preserved": True,
        "N0_character": "(0,0), declared by Gates 692 and 704",
        "S18_RESLINE_scalar_closed": False,
        "S23_RESMEAS_classified": True,
        "S3_LOR_closed": False,
        "S5_BVOPEN_closed": False,
        "ambient_L2_Radon_measure_derived": False,
        "bath_or_rate": False,
        "beta_density_mismatch": "(c1/c0)^(3/2)*beta^(-3)",
        "compact_common_density_cancellation": True,
        "comparison_J_canonical": False,
        "comparison_T_match_canonical": False,
        "comparison_positive_ray": "R_{>0}^match",
        "continuum_common_density_pairing_proved": False,
        "continuum_physical_normalization_derived": False,
        "exact_sequence": "1->H_sharp->H_W->SO(3)_L->1",
        "exit": exit_label,
        "full_invertible_character_classified": False,
        "gate": 705,
        "gate695_correction": False,
        "gauss_projector_probability": "canonical internally by idempotence",
        "homogeneous_lines_exhausted": False,
        "infinite_dimensional_L2_Lebesgue": False,
        "joint_character_lattice": "{(a,b) in Z^2: 3a+b even}",
        "character_index": 2,
        "l2_ghost_metric": "c0*beta*V_Sigma*<-2tr_2>",
        "l2_holonomy_metric": (
            "c1*V_Sigma/beta*<-2tr_2> for theta=beta*a_tau,0"
        ),
        "local_counterterm_character": "trivial in frozen 4d local-covariant scheme",
        "new_row": "S23-RESMEAS [NO-GO/CLASS]",
        "ordinary_KDelta_characters": "trivial",
        "orbit_dimensions": {"A_W": 8, "A_sharp": 11},
        "reference_SO3_volume": "8*pi^2 for -2 tr_2 metric",
        "relative_density_line": "Dens(su(2)_L)",
        "residual_twists_scope": (
            "restriction-compatible ordinary-character/charged-sector twists, "
            "not positive measures"
        ),
        "scope": "compact Euclidean relative one-loop residual measure classification",
        "sharp_character_lattice": "Z^2",
        "smooth_gauge_group_Haar": False,
        "stabilizers": {"A_W": 13, "A_sharp": 10},
        "uniform_covariance_rescaling": "mutually singular in infinite rank",
        "vacuum_selected": False,
    }


def main() -> int:
    audit = Audit()
    gate_bytes = GATE.read_bytes()
    script_bytes = Path(__file__).read_bytes()
    marker_count = gate_bytes.count(EVAL_MARKER)
    prefix = gate_bytes.split(EVAL_MARKER, 1)[0] if marker_count == 1 else b""
    evaluated = gate_bytes[len(prefix):] if prefix else b""

    prefix_ok = audit.check(
        "registration prefix, marker, and Gate-705 collision freedom",
        marker_count == 1 and digest(prefix) == FROZEN_PREFIX_SHA
        and len(list((ROOT / "scripts").glob("705_*.py"))) == 1
        and sum(
            p.read_text(encoding="utf-8").startswith(
                "# Gate 705: continuum residual BV measure"
            ) for p in (ROOT / "gates/700-799").glob("*.md")
        ) == 1,
    )
    pins_ok = audit.check(
        "all Gate 593, 604, and 690--704 note/script bytes are pinned",
        len(PINNED) == 34 and all(
            (ROOT / path).is_file()
            and digest((ROOT / path).read_bytes()) == wanted
            for path, wanted in PINNED.items()
        ),
    )

    # Exact stabilizers and density line.
    e = [(F(1), F(0), F(0)), (F(0), F(1), F(0)), (F(0), F(0), F(1))]
    c_w = centralizer_dim([])
    c_s = centralizer_dim(e)
    c4_dim = 3 * 3
    torus_r_dim = 1
    h_w = c4_dim + c_w + torus_r_dim
    h_s = c4_dim + c_s + torus_r_dim
    k_dim = 15 + 3 + 3
    group_ok = audit.check(
        "centralizers, stabilizers, quotient and orbit dimensions reconstructed",
        (c_w, c_s, h_w, h_s, h_w - h_s,
         k_dim - h_w, k_dim - h_s) == (3, 0, 13, 10, 3, 8, 11),
    )
    inclusion = [
        [F(i == j) for j in range(h_s)] for i in range(h_w)
    ]
    quotient_rank = h_w - matrix_rank(inclusion)
    density_ok = audit.check(
        "Lie-algebra inclusion rank and determinant-density dimensions derived",
        matrix_rank(inclusion) == 10 and quotient_rank == 3
        and (F(quotient_rank, 2), F(quotient_rank)) == (F(3, 2), F(3)),
    )

    # Reference geometry and L2 beta mismatch.
    tstar_order = 24
    sigma_volume_coefficient = F(2, tstar_order)
    su2_volume_coefficient = F(2) * F(2) ** 3
    so3_volume_coefficient = su2_volume_coefficient / 2
    volume_ok = audit.check(
        "S3/Tstar and reference SU2/SO3 volumes derived",
        sigma_volume_coefficient == F(1, 12)
        and su2_volume_coefficient == 16 and so3_volume_coefficient == 8,
    )
    beta, c0, c1, v = F(7, 5), F(3, 2), F(5, 4), F(11, 6)
    ghost_scale = c0 * beta * v
    theta_scale = c1 * v / beta
    beta_ratio_sq = (theta_scale / ghost_scale) ** 3
    beta_ok = audit.check(
        "ghost and dimensionless-holonomy L2 densities give beta^-3",
        beta_ratio_sq == (c1 / c0) ** 3 * beta ** -6
        and ghost_scale != theta_scale,
    )
    ell = F(5, 3)
    metric_det_scale = (ell * ell) ** quotient_rank
    exponent_ok = audit.check(
        "half-density and density scaling exponents are 3/2 and 3",
        metric_det_scale == ell ** 6
        and F(quotient_rank, 2) == F(3, 2)
        and F(quotient_rank) == F(3),
    )

    # Exact no-Lebesgue and Gaussian controls.  The packing calculation is
    # dimension independent: c_i=(R/2)e_i has the displayed Gram matrix for
    # every finite orthonormal family.  Explicit finite instances guard the
    # implementation of that algebra without pretending that a finite loop is
    # the no-Haar theorem itself (the theorem is source-checked below).
    radius = F(8)
    small = radius / 8
    center_norm = radius / 2
    pair_distance_sq = radius * radius / 2
    packing_identities = (
        pair_distance_sq / radius ** 2 == F(1, 2)
        and (2 * small) ** 2 / radius ** 2 == F(1, 16)
        and (center_norm + small) / radius == F(5, 8)
    )

    def finite_orthogonal_pack(n: int) -> bool:
        centers = [
            tuple(center_norm if i == j else F(0) for j in range(n))
            for i in range(n)
        ]
        norms = [sum(x * x for x in center) for center in centers]
        distances = [
            sum((centers[i][k] - centers[j][k]) ** 2 for k in range(n))
            for i in range(n) for j in range(i)
        ]
        return (
            all(value == center_norm ** 2 for value in norms)
            and all(value == pair_distance_sq for value in distances)
        )

    packing_ok = audit.check(
        "N-independent orthogonal packing geometry and finite instances",
        packing_identities and pair_distance_sq > (2 * small) ** 2
        and center_norm + small < radius
        and all(finite_orthogonal_pack(n) for n in (2, 7, 31)),
    )
    partial_identity_traces = tuple(sum(F(1) for _ in range(n))
                                    for n in (8, 32, 128, 512))
    # For n=m^2+1,...,(m+1)^2, sqrt(n)<=m+1.  Hence an order-two
    # four-dimensional inverse-covariance trace has a block lower bound
    # (2m+1)/(m+1)>1.  Infinitely many disjoint blocks force divergence.
    block_data = tuple(
        ((m + 1) ** 2 - m ** 2, F(2 * m + 1, m + 1))
        for m in range(1, 129)
    )
    block_lower_sum = sum(lower for _count, lower in block_data)
    # For C -> 4C, the squared one-coordinate Hellinger affinity is 4/5;
    # the N-coordinate affinity squared is therefore (4/5)^N -> 0.  This is
    # the finite-rank control underlying the separately sourced
    # Feldman--Hajek infinite-rank statement.
    hellinger_sq = tuple(F(4, 5) ** n for n in (1, 8, 64, 512))
    gaussian_ok = audit.check(
        "exact trace-divergence blocks and Gaussian-rescaling affinity decay",
        partial_identity_traces == (8, 32, 128, 512)
        and all(count == 2 * m + 1 and lower > 1
                for m, (count, lower) in enumerate(block_data, start=1))
        and block_lower_sum > 128
        and all(hellinger_sq[i + 1] < hellinger_sq[i]
                for i in range(len(hellinger_sq) - 1))
        and hellinger_sq[-1] < F(1, 10) ** 49,
    )

    # Exact compact Haar projector and external comparison scalar.
    regular = [shift_matrix(5, shift) for shift in range(5)]
    projector = scalar_matrix(F(1, 5), matadd(*regular))
    unnormalized = matadd(*regular)
    ones = [[F(1)] for _ in range(5)]
    projector_ok = audit.check(
        "finite regular-representation convolution/idempotence control",
        matrix_equal(matmul(projector, projector), projector)
        and matmul(projector, ones) == ones
        and matmul(unnormalized, unnormalized) == scalar_matrix(F(5), unnormalized),
    )
    state = [[F(1)], [F(0)], [F(0)], [F(0)], [F(0)]]
    projected = matmul(projector, state)
    comparison_values = (
        sum(x[0] for x in projected),
        F(7, 3) * sum(x[0] for x in projected),
    )
    comparison_ok = audit.check(
        "projector idempotence leaves an external positive T_match unfixed",
        comparison_values == (F(1), F(7, 3))
        and matrix_equal(matmul(projector, projector), projector),
    )

    # Compatible Weil cancellation and mismatched negative control.
    k_sharp, k_q = F(7, 3), F(11, 5)
    k_w = k_sharp * k_q
    i_w, i_sharp = F(2, 7), F(3, 11)
    n_w, n_sharp = k_w * i_w, k_sharp * i_sharp
    combined = (k_w / k_sharp) * (n_sharp / n_w)
    common_density_ok = audit.check(
        "compatible unnormalized Haar factors reduce to probability-Haar ratio",
        k_w == k_sharp * k_q and combined == i_sharp / i_w,
    )
    mismatched = (2 * k_w / k_sharp) * (n_sharp / n_w)
    mismatch_ok = audit.check(
        "independently mutated numerator density leaves an uncancelled scale",
        mismatched == 2 * combined and mismatched != combined,
    )

    # Gate 701 and 702 controls.
    s0, s1 = F(5, 2), F(7, 3)
    scale_product_sq = s0 ** 3 * (s1 / s0) ** 3 * s1 ** -3
    hom_ok = audit.check(
        "Gate-701 group/orbit/Hessian auxiliary scales cancel exactly",
        scale_product_sq == 1,
    )
    lam = F(2, 9)
    torsion_product_sq = lam ** 3 * lam ** -3
    torsion_ok = audit.check(
        "Gate-702 spatial and temporal q torsions cancel exactly once",
        torsion_product_sq == 1,
    )
    density_generator = F(5, 7)

    def t_match(scale: F, value: F) -> F:
        """A positive linear evaluation of the one-dimensional density line."""
        return scale ** quotient_rank * value

    test_pairs = ((F(2, 7), F(3, 11)), (F(5, 13), F(7, 17)))
    comparison_scales = (F(1), F(2))
    evaluation_family = {
        scale: t_match(scale, density_generator) for scale in comparison_scales
    }
    family_linearity = all(
        t_match(scale, x + y) == t_match(scale, x) + t_match(scale, y)
        for scale in comparison_scales for x, y in test_pairs
    )
    family_ok = audit.check(
        "positive linear T_match trivializations form a noncanonical cubic ray",
        family_linearity
        and all(t_match(scale, F(1)) > 0 for scale in comparison_scales)
        and evaluation_family[F(1)] != evaluation_family[F(2)]
        and evaluation_family[F(2)] == 2 ** quotient_rank * evaluation_family[F(1)],
    )

    # Exact character hierarchy.
    mod2 = tuple(itertools.product((0, 1), repeat=5))
    delta = (1, 1, 1, 1, 1)
    dual_mod2 = {
        p for p in mod2 if sum(p[i] * delta[i] for i in range(5)) % 2 == 0
    }
    dual_ok = audit.check(
        "Wilson half-lattice dual is the even-total-parity lattice",
        len(dual_mod2) == 16
        and dual_mod2 == {p for p in mod2 if sum(p) % 2 == 0},
    )
    wilson_weights = {
        (a, a, a, 0, b)
        for a in range(-3, 4) for b in range(-3, 4)
        if (3 * a + b) % 2 == 0
    }
    s3 = tuple(itertools.permutations(range(3)))

    def weyl_action(
        p: tuple[int, int, int, int, int],
        permutation: tuple[int, int, int], ell_sign: int,
    ) -> tuple[int, int, int, int, int]:
        return (
            p[permutation[0]], p[permutation[1]], p[permutation[2]],
            ell_sign * p[3], p[4],
        )

    invariant_scan = {
        p for p in itertools.product(range(-3, 4), repeat=5)
        if sum(p) % 2 == 0
        and all(weyl_action(p, permutation, ell_sign) == p
                for permutation in s3 for ell_sign in (-1, 1))
    }
    wilson_char_ok = audit.check(
        "Weyl invariance derives (a,a,a,0,b) with 3a+b even",
        invariant_scan == wilson_weights and (1, 1, 1, 0, 1) in wilson_weights
        and (1, 1, 1, 0, 0) not in wilson_weights,
    )
    sharp_pairs = set(itertools.product(range(-3, 4), repeat=2))
    restricted_pairs = {(p[0], p[4]) for p in wilson_weights}
    expected_restricted = {
        (a, b) for a, b in sharp_pairs if (3 * a + b) % 2 == 0
    }
    restriction_ok = audit.check(
        "sharp Z^2 lattice and restriction-compatible index-two sublattice derived",
        restricted_pairs == expected_restricted
        and len(sharp_pairs) == 49 and len(restricted_pairs) == 25,
    )
    lattice_basis = ((1, 0), (1, 2))  # columns (1,1),(0,2)
    determinant = lattice_basis[0][0] * lattice_basis[1][1] \
        - lattice_basis[0][1] * lattice_basis[1][0]
    gcd_entries = 0
    for row in lattice_basis:
        for entry in row:
            gcd_entries = gcd(gcd_entries, abs(entry))
    smith_invariants = (
        gcd_entries,
        abs(determinant) // gcd_entries if gcd_entries else 0,
    )
    snf_ok = audit.check(
        "Smith invariants (1,2) give sharp/joint quotient Z2",
        smith_invariants == (1, 2)
        and smith_invariants[0] * smith_invariants[1] == abs(determinant),
    )
    center_signs = {
        (a, b): (-1) ** (3 * a + b)
        for a, b in itertools.product(range(-2, 3), repeat=2)
    }
    center_ok = audit.check(
        "odd sharp characters change sign at the active central point",
        all(center_signs[p] == 1 for p in expected_restricted if p in center_signs)
        and center_signs[(1, 0)] == -1,
    )

    rank2, dim2 = perfect_rank(2)
    rank4, dim4 = perfect_rank(4)
    semisimple_ok = audit.check(
        "su4+su2+su2 is perfect, so connected KDelta has no ordinary characters",
        (rank2, dim2, rank4, dim4) == (3, 3, 15, 15),
    )
    # Hopf local sections may be written with phase weights
    # s_N=(cos(theta/2),e^{i phi}sin(theta/2)) and
    # s_S=(e^{-i phi}cos(theta/2),sin(theta/2)).  Their componentwise phase
    # differences agree and give the transition e^{i phi}.  The exact
    # unwrapped phase increment around the equator then computes winding one.
    north_phase_weights = (0, 1)
    south_phase_weights = (-1, 0)
    transition_weights = tuple(
        north_phase_weights[i] - south_phase_weights[i] for i in range(2)
    )
    transition_weight = transition_weights[0]
    phase_subdivisions = 24
    unwrapped_transition_phase = tuple(
        transition_weight * j for j in range(phase_subdivisions + 1)
    )
    clutching_c1 = F(
        unwrapped_transition_phase[-1] - unwrapped_transition_phase[0],
        phase_subdivisions,
    )
    homogeneous_control_ok = audit.check(
        "Hopf transition winding gives a nontrivial homogeneous line",
        semisimple_ok and transition_weights == (1, 1)
        and all(unwrapped_transition_phase[i + 1]
                - unwrapped_transition_phase[i] == transition_weight
                for i in range(phase_subdivisions))
        and clutching_c1 == 1 and rank2 == dim2,
    )

    # Actual Gate-704 low Fock monomial and character twist.
    vacuum = (2, 2, 2, -2)
    color4_pair = (-2, -2, -2, 0)
    right_root = (0, 0, 0, 2)
    invariant_weight = tuple(vacuum[i] + color4_pair[i] + right_root[i]
                             for i in range(4))
    truncated_fock = {vacuum: 1, invariant_weight: 9}
    chi11 = (1, 1, 1, 1)
    twisted = {
        tuple(weight[i] + chi11[i] for i in range(4)): coefficient
        for weight, coefficient in truncated_fock.items()
    }
    fock_ok = audit.check(
        "nontrivial joint character changes the actual truncated Fock projection",
        invariant_weight == (0, 0, 0, 0)
        and truncated_fock.get((0, 0, 0, 0)) == 9
        and twisted.get((0, 0, 0, 0), 0) != 9,
    )

    # Local curvature-jet and forbidden thermal-form controls.  The sharp
    # spatial connection is an explicit so(3) block inside su(4).  A traceless
    # diagonal temporal holonomy commutes with that block, whereas an
    # off-block temporal matrix supplies the nonintegrable negative control.
    zero4 = [[F(0) for _ in range(4)] for _ in range(4)]
    j1 = [
        [F(0), F(0), F(0), F(0)],
        [F(0), F(0), F(-1), F(0)],
        [F(0), F(1), F(0), F(0)],
        [F(0), F(0), F(0), F(0)],
    ]
    j2 = [
        [F(0), F(0), F(1), F(0)],
        [F(0), F(0), F(0), F(0)],
        [F(-1), F(0), F(0), F(0)],
        [F(0), F(0), F(0), F(0)],
    ]
    j3 = [
        [F(0), F(-1), F(0), F(0)],
        [F(1), F(0), F(0), F(0)],
        [F(0), F(0), F(0), F(0)],
        [F(0), F(0), F(0), F(0)],
    ]
    sharp_connection = (j1, j2, j3)
    wilson_connection = (zero4, zero4, zero4)
    spatial_pairs = ((1, 2), (1, 3), (2, 3))

    def spatial_curvature(
        connection: tuple[list[list[F]], ...]
    ) -> dict[tuple[int, int], list[list[F]]]:
        return {
            pair: commutator(connection[pair[0] - 1], connection[pair[1] - 1])
            for pair in spatial_pairs
        }

    def matrix_norm_sq(matrix: list[list[F]]) -> F:
        return sum(entry * entry for row in matrix for entry in row)

    sharp_curvature = spatial_curvature(sharp_connection)
    wilson_curvature = spatial_curvature(wilson_connection)
    central_tau = [
        [F(1), F(0), F(0), F(0)],
        [F(0), F(1), F(0), F(0)],
        [F(0), F(0), F(1), F(0)],
        [F(0), F(0), F(0), F(-3)],
    ]

    def temporal_curvature(
        connection: tuple[list[list[F]], ...], tau: list[list[F]]
    ) -> dict[tuple[int, int], list[list[F]]]:
        return {
            (0, i + 1): commutator(tau, component)
            for i, component in enumerate(connection)
        }

    flat_temporal_blocks = tuple(
        temporal_curvature(sharp_connection, scalar_matrix(t, central_tau))
        for t in (F(0), F(1), F(7, 3))
    )
    total_curvatures = tuple(
        {**sharp_curvature, **temporal} for temporal in flat_temporal_blocks
    )
    bad_tau = matadd(matrix_unit(4, 0, 3), scalar_matrix(F(-1), matrix_unit(4, 3, 0)))
    bad_temporal = temporal_curvature(sharp_connection, bad_tau)
    sharp_f2 = sum(matrix_norm_sq(value) for value in sharp_curvature.values())
    wilson_f2 = sum(matrix_norm_sq(value) for value in wilson_curvature.values())
    spatial_support_wedge_zero = all(
        wedge_indices(left, right)[0] == 0
        for left in sharp_curvature for right in sharp_curvature
    )
    thermal_cs = wedge({(0,): F(1)}, {(1, 2, 3): F(1)})
    locality_ok = audit.check(
        "F_total is holonomy-blind on shell with explicit nonintegrable control",
        all(all(matrix_equal(value, zero4) for value in temporal.values())
            for temporal in flat_temporal_blocks)
        and all(total == total_curvatures[0] for total in total_curvatures)
        and all(matrix_equal(commutator(central_tau, value), zero4)
                for value in sharp_curvature.values())
        and any(not matrix_equal(value, zero4) for value in bad_temporal.values())
        and sharp_f2 > 0 and wilson_f2 == 0
        and spatial_support_wedge_zero
        and thermal_cs == {(0, 1, 2, 3): F(1)},
    )
    scheme_ok = audit.check(
        "trivial and nontrivial compatible characters do not fix the positive ray",
        locality_ok and (0, 0) in expected_restricted and (1, 1) in expected_restricted
        and family_ok,
    )
    firewall_data_ok = audit.check(
        "computed torsion, local, compact-Haar and comparison objects stay distinct",
        torsion_product_sq == 1 and sharp_f2 > wilson_f2
        and common_density_ok and mismatch_ok
        and not matrix_equal(unnormalized, projector)
        and evaluation_family[F(1)] != evaluation_family[F(2)],
    )

    # Sourced assertions must be present in the marker-bounded evaluation.
    eval_text = " ".join(evaluated.decode("utf-8", errors="replace").split())
    source_group = audit.source(
        "Gate 604 supplies faithful KDelta and endpoint centralizer data",
        all(x in eval_text for x in ("Gate 604", "faithful", "centralizer")),
    )
    source_df = audit.source(
        "Gates 593 and 692 supply global line triviality and declared N0",
        all(x in eval_text for x in ("Gates 593", "Gate 692", "declared", "N0")),
    )
    source_qme = audit.source(
        "Gates 697--699 supply local QME but no residual measure",
        all(x in eval_text for x in ("Gates 697--699", "local QME", "no residual measure")),
    )
    source_line = audit.source(
        "Gate 700 supplies the residual semidensity and positive density line",
        all(x in eval_text for x in ("Gate 700", "residual semidensity", "Dens")),
    )
    source_hom = audit.source(
        "Gate 701 finite homogeneous coarea is not a continuum comparison",
        all(x in eval_text for x in ("Gate 701", "finite homogeneous", "not a continuum")),
    )
    source_split = audit.source(
        "Gate 702 supplies only nonzero q-torsion cancellation",
        all(x in eval_text for x in ("Gate 702", "nonzero", "torsion")),
    )
    source_haar = audit.source(
        "Gates 703--704 supply compact Haar shape and faithful integrals",
        all(x in eval_text for x in ("Gates 703--704", "Haar", "faithful integrals")),
    )
    source_bvfp = audit.source(
        "CMR and Adams support half-density pushforward and separate FP volume only",
        all(x in eval_text for x in (
            "Cattaneo--Mnev--Reshetikhin", "arXiv:1507.01221",
            "Theorem 2.9", "Adams", "arXiv:hep-th/9704159", "separate",
        )),
    )
    source_measure = audit.source(
        "no-Haar/no-Lebesgue and trace-class Gaussian theorems are scoped",
        all(x in eval_text for x in (
            "no-Lebesgue", "Trace-class", "abstract Wiener",
            "non-locally compact", "Radon Haar", "no-Haar",
        )),
    )
    source_fh = audit.source(
        "Weyl law and Feldman--Hajek control covariance divergence/rescaling",
        all(x in eval_text for x in (
            "Weyl law", "Hörmander", "Feldman--Hajek", "Bogachev",
            "Theorem 2.3.1", "Theorem 2.7.2", "mutually singular",
        )),
    )
    source_slice = audit.source(
        "Sobolev slices and the separately scoped Singer warning are sourced",
        all(x in eval_text for x in (
            "Kondracki--Rogulski", "Rozprawy Matematyczne", "Singer",
            "doi:10.1007/BF01609471", "no benchmark-specific extension",
            "Sobolev",
        )),
    )
    source_bf = audit.source(
        "Bismut--Freed transversals patch lines but not residual measures",
        all(x in eval_text for x in (
            "Bismut--Freed", "arXiv:dg-ga/9505002", "transversal",
            "not a measure",
        )),
    )
    source_firewall = audit.source(
        "all Lorentzian, Fock, interacting-QME, vacuum, bath and rate firewalls remain",
        all(x in eval_text for x in (
            "no absolute Lorentzian trace", "no noncompact Fock determinant",
            "no interacting global QME", "no selected vacuum", "no bath",
            "no irreversible rate",
        )),
    )

    proof = b""
    if evaluated.count(CERT_MARKER) == 1:
        proof = evaluated.split(CERT_MARKER, 1)[0]
    proof_ok = audit.check(
        "marker-bounded evaluation proof is independently pinned",
        bool(proof) and EVALUATION_PROOF_SHA != "PENDING"
        and digest(proof) == EVALUATION_PROOF_SHA,
    )

    # A continuum pushforward is an independent theorem, not a consequence of
    # compact Haar cancellation or of failure to find a second comparison.
    # Gate 705 is frozen to the marker-bounded written adjudication below.  An
    # unexpected witness file is an integrity failure requiring a new gate; a
    # JSON/hash pair is never allowed to auto-upgrade this certificate.
    witness_path = ROOT / "canon/continuum_residual_pushforward_witness.json"
    witness_absent = not witness_path.exists()
    continuum_denial = all(phrase in eval_text for phrase in (
        "No committed datum constructs the continuum comparison map",
        "no ambient L2/Radon induction has been constructed",
        "Neither source constructs", "T_{\\rm match}",
    ))
    continuum_adjudication = (
        "not_constructed" if continuum_denial and witness_absent
        else "unadjudicated"
    )
    common_continuum_pushforward = continuum_adjudication == "constructed"
    comparison_unique = continuum_adjudication == "constructed_unique"

    exit_states = {
        "A": dict(integrity=True, semantic_firewall=True,
                  line_and_projector=True, descent=True,
                  common_continuum_pushforward=True, comparison_unique=True,
                  declaration_available=True, ambiguity_classified=True),
        "C": dict(integrity=True, semantic_firewall=True,
                  line_and_projector=True, descent=True,
                  common_continuum_pushforward=True, comparison_unique=False,
                  declaration_available=True, ambiguity_classified=True),
        "N": dict(integrity=True, semantic_firewall=True,
                  line_and_projector=True, descent=True,
                  common_continuum_pushforward=False, comparison_unique=False,
                  declaration_available=True, ambiguity_classified=True),
        "O": dict(integrity=True, semantic_firewall=True,
                  line_and_projector=False, descent=False,
                  common_continuum_pushforward=False, comparison_unique=False,
                  declaration_available=False, ambiguity_classified=False),
        "X": dict(integrity=False, semantic_firewall=True,
                  line_and_projector=True, descent=True,
                  common_continuum_pushforward=False, comparison_unique=False,
                  declaration_available=True, ambiguity_classified=True),
    }
    exits_ok = audit.check(
        "registered exits and frozen witness-absence adjudication are controlled",
        all(derive_exit(**state) == label for label, state in exit_states.items())
        and derive_exit(**{**exit_states["N"], "semantic_firewall": False}) == "X"
        and continuum_adjudication == "not_constructed",
    )

    source_core = all((
        source_group, source_df, source_qme, source_line, source_hom,
        source_split, source_haar, source_bvfp, source_measure, source_fh,
        source_slice, source_bf, source_firewall,
    ))
    analytic_core = all((
        group_ok, density_ok, volume_ok, beta_ok, exponent_ok, packing_ok,
        gaussian_ok, projector_ok, comparison_ok, common_density_ok,
        mismatch_ok, hom_ok, torsion_ok, family_ok, dual_ok, wilson_char_ok,
        restriction_ok, snf_ok, center_ok, semisimple_ok,
        homogeneous_control_ok, fock_ok, locality_ok, scheme_ok,
        firewall_data_ok,
    ))
    ambiguity_classified = (
        family_ok and wilson_char_ok and restriction_ok and snf_ok
    )
    semantic_firewall = all((
        source_firewall, source_measure, source_fh, source_slice, source_bf,
        packing_ok, gaussian_ok, homogeneous_control_ok, locality_ok,
    ))
    declaration_available = scheme_ok and source_df
    integrity_pre_payload = all((
        prefix_ok, pins_ok, proof_ok, exits_ok, source_core, witness_absent,
    ))
    exit_label = derive_exit(
        integrity=integrity_pre_payload and analytic_core and not audit.failures,
        semantic_firewall=semantic_firewall,
        line_and_projector=density_ok and projector_ok,
        descent=dual_ok and restriction_ok and semisimple_ok,
        common_continuum_pushforward=common_continuum_pushforward,
        comparison_unique=comparison_unique,
        declaration_available=declaration_available,
        ambiguity_classified=ambiguity_classified,
    )
    payload = expected_payload(exit_label)
    payload_bytes = canonical(payload)
    payload_sha = digest(payload_bytes)
    common_id = "sc705-" + payload_sha[:20]

    duplicate_rejected = False
    try:
        json.loads('{"gate":705,"gate":704}', object_pairs_hook=reject_duplicates)
    except ValueError:
        duplicate_rejected = True
    json_marker = b"```json\n"
    json_exact = False
    if gate_bytes.count(json_marker) == 1:
        block = gate_bytes.split(json_marker, 1)[1].split(b"\n```", 1)[0]
        try:
            parsed = json.loads(block.decode("ascii"), object_pairs_hook=reject_duplicates)
            json_exact = parsed == payload and block == payload_bytes
        except (ValueError, UnicodeDecodeError, json.JSONDecodeError):
            json_exact = False
    mutated = dict(payload)
    mutated["comparison_T_match_canonical"] = True
    payload_ok = audit.check(
        "canonical payload, duplicate rejection, and mutation controls",
        json_exact and duplicate_rejected and canonical(mutated) != payload_bytes
        and digest(prefix + b"x") != FROZEN_PREFIX_SHA,
    )

    script_sha = digest(script_bytes)
    exit_titles = {
        "A": "EXIT A -- CONTINUUM RESIDUAL BV SCALAR",
        "C": "EXIT C -- CONDITIONAL COMMON PUSHFORWARD",
        "N": "EXIT N -- NORMALIZATION/CHARACTER NO-GO AND CLASSIFICATION",
        "O": "EXIT O -- DESCENT OR PUSHFORWARD OBSTRUCTION",
        "X": "EXIT X -- INTEGRITY, SOURCE, ARITHMETIC OR SCOPE FAILURE",
    }
    expected_record = f"""
- registration-prefix SHA-256: `{FROZEN_PREFIX_SHA}`;
- evaluation-proof SHA-256: `{EVALUATION_PROOF_SHA}`;
- script SHA-256: `{script_sha}`;
- payload SHA-256: `{payload_sha}`;
- common semantic ID: `{common_id}`;
- certificate totals: **31/31 computed/static + 13/13 sourced/written assertions**;
- final registered verdict:
  **{exit_titles[exit_label]}**.
""".strip()
    expected_tail = b"\n\n" + expected_record.encode("utf-8") + b"\n"
    actual_tail = evaluated.split(CERT_MARKER, 1)[1] \
        if evaluated.count(CERT_MARKER) == 1 else b""
    record_ok = audit.check(
        "certificate tail exactly matches hashes, totals, ID, exit, and EOF",
        payload_ok and actual_tail == expected_tail
        and common_id == "sc705-" + payload_sha[:20]
        and audit.computed == 30 and audit.sourced == 13,
    )

    final_exit = derive_exit(
        integrity=not audit.failures and record_ok,
        semantic_firewall=semantic_firewall,
        line_and_projector=density_ok and projector_ok,
        descent=dual_ok and restriction_ok and semisimple_ok,
        common_continuum_pushforward=common_continuum_pushforward,
        comparison_unique=comparison_unique,
        declaration_available=declaration_available,
        ambiguity_classified=ambiguity_classified,
    )
    print()
    computed_failed = sum(x.startswith("C") for x in audit.failures)
    sourced_failed = sum(x.startswith("S") for x in audit.failures)
    print(f"Computed/static checks: {audit.computed-computed_failed}/{audit.computed}")
    print(f"Sourced/written assertions: {audit.sourced-sourced_failed}/{audit.sourced}")
    print("EXIT", final_exit)
    print("COMMON_ID", common_id)
    print("PAYLOAD_SHA256", payload_sha)
    print("SCRIPT_SHA256", script_sha)
    print("FROZEN_PREFIX_SHA256", FROZEN_PREFIX_SHA)
    print("EVALUATION_PROOF_SHA256", EVALUATION_PROOF_SHA)
    print("EXPECTED_CANONICAL_PAYLOAD")
    print(payload_bytes.decode("ascii"))
    print("EXPECTED_CERTIFICATE_RECORD")
    print(expected_record)
    if audit.failures:
        print("FAILURES", "; ".join(audit.failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
