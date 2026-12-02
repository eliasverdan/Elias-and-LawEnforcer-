#!/usr/bin/env python3
"""Conditional chart-free Route-H transverse gauge template for Gate 761B.

This is a finite algebra/transfer certificate, not a regulated functional
determinant.  It reads the frozen synthetic Card A without changing a
coefficient and, for its strict successor run, also reads the explicit
standard-representation-trace coordinate sidecar.  The electroweak system is
assembled in raw connection/conormal coordinates, with auxiliary variables
only for the shifted boundary trace of the *same* bulk connection.  No
hypercharge angle is inserted.

The current Card names its generator trace convention only as ``synthetic``
and serializes normal F_{mu5} action forms rather than conormal shears.  The
action-to-shear conversion is derived here, including the orientation fixed
by the frozen graph.  The no-fit sidecar now supplies the missing
Gram/coordinate and charged-realification maps for a successor fixture.
Accordingly the strict frozen-Card result remains NOT NUMERICALLY EVALUABLE,
while the successor coordinate layer is closed.  A second unit-named run is
retained only as an underdetermination witness for the opaque original
serialization; it is not a passive coordinate description of the successor.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np


TOL = 5.0e-10


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def complex_matrix(payload: dict[str, list[list[float]]]) -> np.ndarray:
    return np.asarray(payload["real"], dtype=float) + 1j * np.asarray(
        payload["imag"], dtype=float
    )


def realify_hermitian(matrix: np.ndarray) -> np.ndarray:
    """Realification in the ordered basis (Re z_1,...,Re z_n,Im z_1,...)."""
    return np.block([[matrix.real, -matrix.imag], [matrix.imag, matrix.real]])


def antisymmetric_generator(a: int, b: int, n: int = 5) -> np.ndarray:
    generator = np.zeros((n, n), dtype=float)
    generator[a, b] = 1.0
    generator[b, a] = -1.0
    return generator


def so5_basis() -> list[np.ndarray]:
    """Auxiliary E=(L_i,R_i,H_i) frame, orthonormal under -Tr(AB)/2.

    The successor's dynamical coordinates use e=E/sqrt(2), which is unit
    Gram under the canonical -Tr_5 form.  A uniform frame rescaling leaves
    the matrix of a fixed adjoint map unchanged, so E is used here only to
    compute that map.
    """
    m12 = antisymmetric_generator(0, 1)
    m13 = antisymmetric_generator(0, 2)
    m14 = antisymmetric_generator(0, 3)
    m15 = antisymmetric_generator(0, 4)
    m23 = antisymmetric_generator(1, 2)
    m24 = antisymmetric_generator(1, 3)
    m25 = antisymmetric_generator(1, 4)
    m34 = antisymmetric_generator(2, 3)
    m35 = antisymmetric_generator(2, 4)
    m45 = antisymmetric_generator(3, 4)
    root2 = math.sqrt(2.0)
    left = [
        (m23 + m14) / root2,
        (-m13 + m24) / root2,
        (m12 + m34) / root2,
    ]
    right = [
        (m23 - m14) / root2,
        (-m13 - m24) / root2,
        (m12 - m34) / root2,
    ]
    return left + right + [m15, m25, m35, m45]


def generator_inner(a: np.ndarray, b: np.ndarray) -> float:
    return float(-0.5 * np.trace(a @ b))


def long_wilson_rotation(theta: float) -> np.ndarray:
    """Ad(exp(theta_f M_45)) on so(5), plus the inert X direction.

    theta_f is the frozen geometric/cocharacter angle.  If e_H=M_45/sqrt(2)
    is used as the unit-Gram component generator, theta_e=sqrt(2)*theta_f.
    """
    basis = so5_basis()
    rotation = np.eye(5)
    c, s = math.cos(theta), math.sin(theta)
    rotation[3, 3] = c
    rotation[3, 4] = s
    rotation[4, 3] = -s
    rotation[4, 4] = c
    adjoint = np.empty((10, 10), dtype=float)
    for column, generator in enumerate(basis):
        image = rotation @ generator @ rotation.T
        for row, target in enumerate(basis):
            adjoint[row, column] = generator_inner(target, image)
    result = np.eye(11)
    result[:10, :10] = adjoint
    return result


def electroweak_junction_embedding(theta: float) -> np.ndarray:
    """Common (SU2_L,Y) connection in successor native coordinates."""
    base = np.zeros((18, 4), dtype=float)
    for a in range(3):
        base[a, a] = 1.0
        base[7 + a, a] = 1.0
    # Card neutral ordering is (X_w,R3_w,R3_H,X_H); the raw generator is
    # literally Y=R3+X on both sides.
    for index in (5, 6, 7 + 5, 7 + 10):
        base[index, 3] = 1.0
    rotation = np.eye(18)
    rotation[7:, 7:] = long_wilson_rotation(theta)
    return rotation @ base


def lift_junction_normal_form(card: dict) -> np.ndarray:
    """Lift every theta=0 electroweak Card action block to one real 18-space."""
    junction = card["boundary_gauge"]["normal"]["junction"]
    lifted = np.zeros((18, 18), dtype=float)

    weak = np.asarray(junction["weak_triplet_1_3_0"]["matrix"], dtype=float)
    for a in range(3):
        indices = [a, 7 + a]
        lifted[np.ix_(indices, indices)] = weak

    neutral = np.asarray(
        junction["neutral_singlet_1_1_0"]["matrix"], dtype=float
    )
    neutral_indices = [6, 5, 7 + 5, 7 + 10]
    lifted[np.ix_(neutral_indices, neutral_indices)] = neutral

    charged = complex_matrix(junction["charged_singlet_1_1_1"]["matrix"])
    charged_real = realify_hermitian(charged)
    # Re/Im of (short,long) are identified with (R1_s,R1_H,R2_s,R2_H).
    charged_indices = [3, 7 + 3, 4, 7 + 4]
    lifted[np.ix_(charged_indices, charged_indices)] = charged_real

    z_higgs = float(junction["higgs_doublet_1_2_1over2"]["coefficient"])
    lifted[13:17, 13:17] = z_higgs * np.eye(4)
    return lifted


def action_form_to_shear(
    action_form: np.ndarray,
    density: np.ndarray,
    orientation: np.ndarray | None = None,
) -> np.ndarray:
    """Convert N_perp in F^T N_perp F to Z in Q=q+ZE.

    With outward conormal E=-O G F_(mu5)=O G F_(5mu), the canonical generator is
    Z=O G^{-1} N_perp G^{-1} O.  The default orientation is +I.
    """
    inverse = np.diag(1.0 / np.asarray(density, dtype=float))
    if orientation is None:
        orientation = np.eye(len(density))
    return orientation @ inverse @ action_form @ inverse @ orientation


def transfer_from_junction(
    length: float, density: np.ndarray, momentum: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return q_f=Aq q_j+Ae E_j and E_f=Bq q_j+Be E_j.

    Coordinates point from the junction to the far end.  E is the outward
    conormal, hence E_j=-density*f'(0) and E_f=+density*f'(length).
    """
    dimension = len(density)
    c = math.cosh(momentum * length)
    if momentum == 0.0:
        s_over_p = length
        p_s = 0.0
    else:
        s = math.sinh(momentum * length)
        s_over_p = s / momentum
        p_s = momentum * s
    aq = c * np.eye(dimension)
    ae = -np.diag(s_over_p / density)
    bq = np.diag(density * p_s)
    be = -c * np.eye(dimension)
    return aq, ae, bq, be


def electroweak_arrays(card: dict, nu_ps: float) -> dict[str, np.ndarray | float]:
    """Convert the named Card blocks into raw-coordinate transfer arrays."""
    ell_s = float(card["geometry"]["short_length"])
    ell_l = float(card["geometry"]["long_length"])
    bulk_s = card["bulk_gauge"]["short"]["coefficients"]
    bulk_l = card["bulk_gauge"]["long"]["coefficients"]
    tangential = card["boundary_gauge"]["tangential"]
    normal = card["boundary_gauge"]["normal"]

    density_s = np.asarray(
        [bulk_s["SU2L"] / ell_s] * 3
        + [bulk_s["SU2R"] / ell_s] * 3
        + [nu_ps * bulk_s["SU4"] / ell_s],
        dtype=float,
    )
    density_l = np.asarray(
        [bulk_l["Spin5"] / ell_l] * 10
        + [bulk_l["U1X"] / ell_l], dtype=float
    )

    ts = tangential["short_far"]
    tl = tangential["long_far"]
    tj = tangential["junction"]
    ks = np.diag(
        [ts["SU2L"]] * 3
        + [ts["SU2R"]] * 3
        + [nu_ps * ts["SU4"]]
    )
    kl = np.diag([tl["SU2L"]] * 3 + [tl["SU2R"]] * 3 + [tl["U1X"]])
    kj = np.diag([tj["SU2L"]] * 3 + [tj["U1Y"]])

    ns = normal["short_far"]
    nl = normal["long_far"]
    ns_action = np.diag([ns["SU2L"]] * 3 + [ns["SU2R"]] * 3 + [ns["SU4"]])
    nl_action = np.diag(
        [nl["SU2L"]] * 3
        + [nl["SU2R"]] * 3
        + [nl["Spin5_over_Spin4_coset4"]] * 4
        + [nl["U1X"]]
    )
    zs = action_form_to_shear(ns_action, density_s)
    zl = action_form_to_shear(nl_action, density_l)
    junction_action = lift_junction_normal_form(card)
    junction_density = np.concatenate((density_s, density_l))
    # The frozen graph uses I_w=[-ell_w,0] and I_H=[0,L].  In those native
    # coordinates the junction outward signs are + on the short edge and -
    # on the long edge.  This flips every short-long action-form cross term
    # when it is converted to a conormal shear.
    native_junction_orientation = np.diag([1.0] * 7 + [-1.0] * 11)
    z_j0 = action_form_to_shear(
        junction_action, junction_density, native_junction_orientation
    )
    return {
        "ell_s": ell_s,
        "ell_l": ell_l,
        "density_s": density_s,
        "density_l": density_l,
        "K_s": ks,
        "K_l": kl,
        "K_j": kj,
        "Z_s": zs,
        "Z_l": zl,
        "Z_j0": z_j0,
    }


def electroweak_matching_matrix(
    card: dict, momentum: float, theta: float, nu_ps: float
) -> np.ndarray:
    """47x47 global chart-free transverse matching matrix.

    Unknown order:
      (q_s,E_s,q_H,E_H,eta_J,eta_Hfar), dimensions (7,7,11,11,4,7).
    The eta variables are constrained shifted traces of the same connection;
    they are Wentzell boundary states, not new fields or coefficients.
    """
    arrays = electroweak_arrays(card, nu_ps)
    aq_s, ae_s, bq_s, be_s = transfer_from_junction(
        arrays["ell_s"], arrays["density_s"], momentum
    )
    aq_l, ae_l, bq_l, be_l = transfer_from_junction(
        arrays["ell_l"], arrays["density_l"], momentum
    )

    n = 47
    qs, es = slice(0, 7), slice(7, 14)
    ql, el = slice(14, 25), slice(25, 36)
    eta_j, eta_f = slice(36, 40), slice(40, 47)

    qsf = np.zeros((7, n))
    esf = np.zeros((7, n))
    qlf = np.zeros((11, n))
    elf = np.zeros((11, n))
    qsf[:, qs], qsf[:, es] = aq_s, ae_s
    esf[:, qs], esf[:, es] = bq_s, be_s
    qlf[:, ql], qlf[:, el] = aq_l, ae_l
    elf[:, ql], elf[:, el] = bq_l, be_l

    q_short_far_shifted = qsf + arrays["Z_s"] @ esf
    far_short = esf + momentum**2 * arrays["K_s"] @ q_short_far_shifted

    j_far = np.zeros((11, 7))
    j_far[:6, :6] = np.eye(6)
    j_far[10, 6] = 1.0
    q_long_far_shifted = qlf + arrays["Z_l"] @ elf
    far_long_value = q_long_far_shifted.copy()
    far_long_value[:, eta_f] -= j_far
    far_long_flux = j_far.T @ elf
    far_long_flux[:, eta_f] += momentum**2 * arrays["K_l"]

    q_junction = np.zeros((18, n))
    e_junction = np.zeros((18, n))
    q_junction[:7, qs] = np.eye(7)
    q_junction[7:, ql] = np.eye(11)
    e_junction[:7, es] = np.eye(7)
    e_junction[7:, el] = np.eye(11)
    rotation = np.eye(18)
    rotation[7:, 7:] = long_wilson_rotation(theta)
    z_junction = rotation @ arrays["Z_j0"] @ rotation.T
    j_junction = electroweak_junction_embedding(theta)
    q_junction_shifted = q_junction + z_junction @ e_junction
    junction_value = q_junction_shifted.copy()
    junction_value[:, eta_j] -= j_junction
    junction_flux = j_junction.T @ e_junction
    junction_flux[:, eta_j] += momentum**2 * arrays["K_j"]

    # Independent positive row scalings control hyperbolic growth and cancel
    # in every same-momentum theta ratio.
    far_short *= math.exp(-momentum * arrays["ell_s"])
    far_long_value *= math.exp(-momentum * arrays["ell_l"])
    far_long_flux *= math.exp(-momentum * arrays["ell_l"])
    matrix = np.vstack(
        (far_short, far_long_value, far_long_flux, junction_value, junction_flux)
    )
    assert matrix.shape == (47, 47)
    return matrix


def two_edge_common_matrix(
    momentum: float,
    ell_s: float,
    ell_l: float,
    density_s: float,
    density_l: float,
    z_far_s: float,
    z_far_l: float,
    k_far_s: float,
    k_far_l: float,
    z_junction: np.ndarray,
    k_junction: float,
) -> np.ndarray:
    """5x5 chart-free scalar common-connection matrix (one irrep component)."""
    aq_s, ae_s, bq_s, be_s = transfer_from_junction(
        ell_s, np.asarray([density_s]), momentum
    )
    aq_l, ae_l, bq_l, be_l = transfer_from_junction(
        ell_l, np.asarray([density_l]), momentum
    )
    matrix = np.zeros((5, 5), dtype=float)
    # Far Wentzell equations.
    matrix[0, 0] = (
        bq_s + momentum**2 * k_far_s * (aq_s + z_far_s * bq_s)
    )[0, 0]
    matrix[0, 1] = (
        be_s + momentum**2 * k_far_s * (ae_s + z_far_s * be_s)
    )[0, 0]
    matrix[1, 2] = (
        bq_l + momentum**2 * k_far_l * (aq_l + z_far_l * bq_l)
    )[0, 0]
    matrix[1, 3] = (
        be_l + momentum**2 * k_far_l * (ae_l + z_far_l * be_l)
    )[0, 0]
    # Junction shifted-value equality to eta.
    matrix[2:4, 0] = [1.0, 0.0]
    matrix[2:4, 1] = z_junction[:, 0]
    matrix[2:4, 2] = [0.0, 1.0]
    matrix[2:4, 3] = z_junction[:, 1]
    matrix[2:4, 4] = -1.0
    # Conserved conormal plus junction Wentzell state.
    matrix[4, 1] = 1.0
    matrix[4, 3] = 1.0
    matrix[4, 4] = momentum**2 * k_junction
    matrix[0] *= math.exp(-momentum * ell_s)
    matrix[1] *= math.exp(-momentum * ell_l)
    return matrix


def octet_matching_matrix(card: dict, momentum: float) -> np.ndarray:
    geometry = card["geometry"]
    bulk_s = card["bulk_gauge"]["short"]["coefficients"]
    bulk_l = card["bulk_gauge"]["long"]["coefficients"]
    tangential = card["boundary_gauge"]["tangential"]
    normal = card["boundary_gauge"]["normal"]
    density_s = bulk_s["SU4"] / geometry["short_length"]
    density_l = bulk_l["SU3c"] / geometry["long_length"]
    junction_action = np.asarray(
        normal["junction"]["octet_8_1_0"]["matrix"], dtype=float
    )
    junction_shear = action_form_to_shear(
        junction_action,
        np.asarray([density_s, density_l]),
        np.diag([1.0, -1.0]),
    )
    return two_edge_common_matrix(
        momentum,
        geometry["short_length"],
        geometry["long_length"],
        density_s,
        density_l,
        normal["short_far"]["SU4"] / density_s**2,
        normal["long_far"]["SU3c"] / density_l**2,
        tangential["short_far"]["SU4"],
        tangential["long_far"]["SU3c"],
        junction_shear,
        tangential["junction"]["SU3c"],
    )


def leptoquark_matching_matrix(card: dict, momentum: float) -> np.ndarray:
    """2x2 one-edge shifted-Dirichlet junction / Wentzell far matrix."""
    geometry = card["geometry"]
    ell = float(geometry["short_length"])
    bulk = card["bulk_gauge"]["short"]["coefficients"]
    tangential = card["boundary_gauge"]["tangential"]["short_far"]
    normal = card["boundary_gauge"]["normal"]
    density = np.asarray([bulk["SU4"] / ell])
    aq, ae, bq, be = transfer_from_junction(ell, density, momentum)
    density_value = float(density[0])
    z_j = (
        normal["junction"]["leptoquark_3_1_2over3"]["coefficient"]
        / density_value**2
    )
    z_f = normal["short_far"]["SU4"] / density_value**2
    k_f = tangential["SU4"]
    far = bq + momentum**2 * k_f * (aq + z_f * bq)
    far_e = be + momentum**2 * k_f * (ae + z_f * be)
    matrix = np.asarray([[1.0, z_j], [far[0, 0], far_e[0, 0]]])
    matrix[1] *= math.exp(-momentum * ell)
    return matrix


def long_bare_matching_matrix(momentum: float, theta: float, beta_y: float) -> np.ndarray:
    """33x33 long-edge bare cap used for an independent reflection anchor."""
    aq, ae, bq, be = transfer_from_junction(1.0, np.ones(11), momentum)
    n = 33
    qj, ej = slice(0, 11), slice(11, 22)
    eta_j, eta_f = slice(22, 26), slice(26, 33)
    qf = np.zeros((11, n))
    ef = np.zeros((11, n))
    qf[:, qj], qf[:, ej] = aq, ae
    ef[:, qj], ef[:, ej] = bq, be

    j_far = np.zeros((11, 7))
    j_far[:6, :6] = np.eye(6)
    j_far[10, 6] = 1.0
    far_value = qf.copy()
    far_value[:, eta_f] -= j_far
    far_flux = j_far.T @ ef

    j_zero = np.zeros((11, 4))
    j_zero[:3, :3] = np.eye(3)
    j_zero[5, 3] = math.cos(beta_y)
    j_zero[10, 3] = math.sin(beta_y)
    j_junction = long_wilson_rotation(theta) @ j_zero
    junction_value = np.zeros((11, n))
    junction_value[:, qj] = np.eye(11)
    junction_value[:, eta_j] -= j_junction
    junction_flux = np.zeros((4, n))
    junction_flux[:, ej] = j_junction.T

    far_value *= math.exp(-momentum)
    far_flux *= math.exp(-momentum)
    matrix = np.vstack((far_value, far_flux, junction_value, junction_flux))
    assert matrix.shape == (33, 33)
    return matrix


def bare_reflection_logratio(momentum: float, theta: float, beta_y: float) -> float:
    j_far = np.zeros((11, 7))
    j_far[:6, :6] = np.eye(6)
    j_far[10, 6] = 1.0
    j_zero = np.zeros((11, 4))
    j_zero[:3, :3] = np.eye(3)
    j_zero[5, 3] = math.cos(beta_y)
    j_zero[10, 3] = math.sin(beta_y)

    def projector(columns: np.ndarray) -> np.ndarray:
        return columns @ np.linalg.inv(columns.T @ columns) @ columns.T

    p_far = projector(j_far)
    r_far = 2.0 * p_far - np.eye(11)
    p_zero = projector(j_zero)
    p_theta = projector(long_wilson_rotation(theta) @ j_zero)
    r_zero = 2.0 * p_zero - np.eye(11)
    r_theta = 2.0 * p_theta - np.eye(11)
    attenuation = math.exp(-2.0 * momentum)
    return logabsdet(np.eye(11) - attenuation * r_far @ r_theta) - logabsdet(
        np.eye(11) - attenuation * r_far @ r_zero
    )


def hypercharge_readout(
    card: dict, nu_ps: float, completion_label: str
) -> dict[str, object]:
    bulk_s = card["bulk_gauge"]["short"]["coefficients"]
    bulk_l = card["bulk_gauge"]["long"]["coefficients"]
    tangential = card["boundary_gauge"]["tangential"]
    ts, tl, tj = tangential["short_far"], tangential["long_far"], tangential["junction"]
    terms = {
        "bulk.short.T_R3": float(bulk_s["SU2R"]),
        "bulk.short.X_PS": float(nu_ps * bulk_s["SU4"]),
        "bulk.long.T_R3": float(bulk_l["Spin5"]),
        "bulk.long.X": float(bulk_l["U1X"]),
        "far.short.T_R3": float(ts["SU2R"]),
        "far.short.X_PS": float(nu_ps * ts["SU4"]),
        "far.long.T_R3": float(tl["SU2R"]),
        "far.long.X": float(tl["U1X"]),
        "junction.Y": float(tj["U1Y"]),
    }
    inverse_g_y_squared = float(sum(terms.values()))
    if inverse_g_y_squared <= 0.0:
        raise ValueError("the total hypercharge zero-mode kinetic coefficient is not positive")
    long_r = terms["bulk.long.T_R3"] + terms["far.long.T_R3"]
    long_x = terms["bulk.long.X"] + terms["far.long.X"]
    beta_long = None
    if long_r > 0.0 and long_x > 0.0:
        beta_long = math.atan2(math.sqrt(long_x), math.sqrt(long_r))
    return {
        "completion_label": completion_label,
        "generator": (
            "successor native-coordinate realization Y=T_R3+X from the "
            "no-fit standard-trace sidecar"
            if completion_label == "representation-successor-sidecar"
            else "unit-named witness completion of the original opaque serialization"
        ),
        "term_ledger": terms,
        "inverse_gY_squared": inverse_g_y_squared,
        "gY_in_card_units": 1.0 / math.sqrt(inverse_g_y_squared),
        "canonical_raw_common_amplitude": 1.0 / math.sqrt(inverse_g_y_squared),
        "canonical_junction_column_in_card_neutral_order": [
            1.0 / math.sqrt(inverse_g_y_squared)
        ]
        * 4,
        "bare_long_subspace_beta_Y": beta_long,
        "warning": (
            "beta_Y is only a zero-mode/bare-subspace readout and the "
            "chart-free finite-p matrix uses no inserted angle; only the "
            "representation-successor-sidecar run is selected"
        ),
    }


def logabsdet(matrix: np.ndarray) -> float:
    sign, value = np.linalg.slogdet(matrix)
    if sign == 0:
        raise np.linalg.LinAlgError("singular matching matrix")
    return float(value)


def conditional_completion_checks(
    card: dict, nu_ps: float, completion_label: str
) -> dict[str, object]:
    basis = so5_basis()
    gram = np.asarray([[generator_inner(a, b) for b in basis] for a in basis])
    max_gram_error = float(np.max(np.abs(gram - np.eye(10))))
    # This auxiliary E frame is orthonormal for the half-trace transfer
    # algebra, not charge normalized under the canonical Spin(5) form:
    # [R1,R2] = -sqrt(2) R3.  The physical SU(2) generators in this matrix
    # convention are R_i/sqrt(2).  An explicit coordinate map is therefore
    # required before an all-ones junction column can be read literally.
    r1, r2, r3 = basis[3:6]
    r_commutator = r1 @ r2 - r2 @ r1
    r_charge_normalization_residual = float(
        np.linalg.norm(r_commutator + math.sqrt(2.0) * r3, ord=2)
    )

    angles = np.linspace(0.0, 2.0 * math.pi, 17)
    max_rotation_error = 0.0
    max_embedding_rank_defect = 0
    max_z_spectrum_error = 0.0
    n0 = lift_junction_normal_form(card)
    z0 = electroweak_arrays(card, nu_ps)["Z_j0"]
    z0_eigs = np.linalg.eigvalsh(z0)
    for theta in angles:
        r_long = long_wilson_rotation(float(theta))
        max_rotation_error = max(
            max_rotation_error,
            float(np.max(np.abs(r_long.T @ r_long - np.eye(11)))),
        )
        embedding = electroweak_junction_embedding(float(theta))
        max_embedding_rank_defect = max(max_embedding_rank_defect, 4 - np.linalg.matrix_rank(embedding))
        r_all = np.eye(18)
        r_all[7:, 7:] = r_long
        z_theta_eigs = np.linalg.eigvalsh(r_all @ z0 @ r_all.T)
        max_z_spectrum_error = max(
            max_z_spectrum_error,
            float(np.max(np.abs(z_theta_eigs - z0_eigs))),
        )

    # Verify that every serialized theta=0 junction block is recovered by the lift.
    junction = card["boundary_gauge"]["normal"]["junction"]
    weak = np.asarray(junction["weak_triplet_1_3_0"]["matrix"], dtype=float)
    neutral = np.asarray(junction["neutral_singlet_1_1_0"]["matrix"], dtype=float)
    charged = complex_matrix(junction["charged_singlet_1_1_1"]["matrix"])
    weak_error = max(
        float(np.max(np.abs(n0[np.ix_([a, 7 + a], [a, 7 + a])] - weak)))
        for a in range(3)
    )
    neutral_indices = [6, 5, 12, 17]
    neutral_error = float(
        np.max(np.abs(n0[np.ix_(neutral_indices, neutral_indices)] - neutral))
    )
    charged_indices = [3, 10, 4, 11]
    charged_error = float(
        np.max(
            np.abs(
                n0[np.ix_(charged_indices, charged_indices)]
                - realify_hermitian(charged)
            )
        )
    )

    momenta = np.geomspace(0.03, 12.0, 72)
    scan_angles = np.linspace(0.0, math.pi, 13)
    minimum_singular = float("inf")
    minimum_location = None
    for momentum in momenta:
        for theta in scan_angles:
            matrix = electroweak_matching_matrix(card, float(momentum), float(theta), nu_ps)
            singular = float(np.linalg.svd(matrix, compute_uv=False)[-1])
            if singular < minimum_singular:
                minimum_singular = singular
                minimum_location = [float(momentum), float(theta)]

    representative = []
    max_even_error = 0.0
    max_periodicity_error = 0.0
    for momentum in (0.2, 0.7, 2.0, 6.0, 10.0):
        reference = logabsdet(electroweak_matching_matrix(card, momentum, 0.0, nu_ps))
        for theta in (0.4, 1.1, 2.4):
            value = logabsdet(electroweak_matching_matrix(card, momentum, theta, nu_ps)) - reference
            negative = logabsdet(electroweak_matching_matrix(card, momentum, -theta, nu_ps)) - reference
            periodic = logabsdet(
                electroweak_matching_matrix(card, momentum, theta + 2.0 * math.pi, nu_ps)
            ) - reference
            max_even_error = max(max_even_error, abs(value - negative))
            max_periodicity_error = max(max_periodicity_error, abs(value - periodic))
            representative.append(
                {"p": momentum, "theta": theta, "logabsdet_ratio": value}
            )

    octet_minimum = min(
        float(np.linalg.svd(octet_matching_matrix(card, float(p)), compute_uv=False)[-1])
        for p in momenta
    )
    leptoquark_minimum = min(
        float(np.linalg.svd(leptoquark_matching_matrix(card, float(p)), compute_uv=False)[-1])
        for p in momenta
    )

    # Independent bare long-edge anchor: the global chart-free matrix must
    # reproduce the reflection determinant of the earlier continuum core.
    beta_anchor = 0.63
    maximum_reflection_anchor_error = 0.0
    for momentum in (0.11, 0.37, 0.9, 2.3, 5.0):
        bare_reference = logabsdet(long_bare_matching_matrix(momentum, 0.0, beta_anchor))
        for theta in (0.2, 0.8, 1.7, 2.6):
            chart_free = (
                logabsdet(long_bare_matching_matrix(momentum, theta, beta_anchor))
                - bare_reference
            )
            reflection = bare_reflection_logratio(momentum, theta, beta_anchor)
            maximum_reflection_anchor_error = max(
                maximum_reflection_anchor_error, abs(chart_free - reflection)
            )

    assert max_gram_error < TOL
    assert r_charge_normalization_residual < TOL
    assert max_rotation_error < TOL
    assert max_embedding_rank_defect == 0
    assert max_z_spectrum_error < TOL
    assert max(weak_error, neutral_error, charged_error) < TOL
    assert minimum_singular > 0.0
    assert octet_minimum > 0.0
    assert leptoquark_minimum > 0.0
    assert max_even_error < TOL
    assert max_periodicity_error < TOL
    assert maximum_reflection_anchor_error < TOL
    return {
        "completion_label": completion_label,
        "nu_PS": nu_ps,
        "hypercharge": hypercharge_readout(card, nu_ps, completion_label),
        "so5_basis_orthonormality_error": max_gram_error,
        "so5_R_commutator_relation": "[R1,R2]=-sqrt(2)R3; unit-Gram SU(2) generators are R_i/sqrt(2)",
        "so5_R_commutator_residual": r_charge_normalization_residual,
        "maximum_wilson_rotation_orthogonality_error": max_rotation_error,
        "maximum_common_embedding_rank_defect": max_embedding_rank_defect,
        "maximum_rotated_Z_spectrum_error": max_z_spectrum_error,
        "theta0_block_lift_errors": {
            "weak": weak_error,
            "neutral": neutral_error,
            "charged_realification": charged_error,
        },
        "electroweak_matrix_shape": [47, 47],
        "minimum_sampled_electroweak_singular_value": minimum_singular,
        "minimum_sampled_electroweak_location_p_theta": minimum_location,
        "minimum_sampled_octet_singular_value": octet_minimum,
        "minimum_sampled_leptoquark_singular_value": leptoquark_minimum,
        "maximum_bare_reflection_anchor_error": maximum_reflection_anchor_error,
        "maximum_logabsdet_evenness_error": max_even_error,
        "maximum_logabsdet_2pi_periodicity_error": max_periodicity_error,
        "representative_electroweak_logabsdet_ratios": representative,
    }


def main() -> None:
    audit_dir = Path(__file__).resolve().parent
    card_path = audit_dir / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
    package_path = audit_dir / "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json"
    card = json.loads(card_path.read_text(encoding="utf-8"))
    package = json.loads(package_path.read_text(encoding="utf-8"))

    if package["source_card"]["sha256"] != sha256(card_path):
        raise AssertionError("successor coordinate sidecar is not bound to this Card")
    if package["common_embeddings"]["nu_PS"] != 2.0 / 3.0:
        raise AssertionError("unexpected successor X_PS Gram factor")
    if package["selection_rule"]["coefficient_changes"] != 0:
        raise AssertionError("successor coordinate sidecar changed a coefficient")

    standard = conditional_completion_checks(
        card,
        float(package["common_embeddings"]["nu_PS"]),
        "representation-successor-sidecar",
    )
    unit_named = conditional_completion_checks(card, 1.0, "opaque-unit-named-witness")
    ambiguity = abs(
        standard["hypercharge"]["gY_in_card_units"]
        - unit_named["hypercharge"]["gY_in_card_units"]
    )
    assert ambiguity > 1.0e-3

    result = {
        "certificate": "GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY",
        "status": "SUCCESSOR SIDECAR PASS / ROUTE-H TRANSVERSE TEMPLATE; STRICT FROZEN CARD NOT EVALUABLE",
        "card_sha256": sha256(card_path),
        "successor_coordinate_package_sha256": sha256(package_path),
        "script_sha256": sha256(Path(__file__).resolve()),
        "coefficient_changes": 0,
        "new_structural_convention": True,
        "observed_data_used": [],
        "new_boundary_field": False,
        "new_independent_electroweak_scalar": False,
        "conditional_template_structure": {
            "raw_hypercharge_generator": "successor native-coordinate Y=T_R3+X; the frozen Card alone remains opaque",
            "spin5_dynamical_frame": "e_A=E_A/sqrt(2), unit Gram under -Tr_5; e_H is not the vector cocharacter",
            "spin5_auxiliary_adjoint_frame": "displayed E_A matrices under -Tr_5/2",
            "wilson_angle": "theta_f is the vector/SO(5) cocharacter angle in exp(theta_f M45); theta_e=sqrt(2) theta_f and the Spin(5) path ends at -I after 2pi",
            "wilson_action": "rotate long junction embedding and complete long-supported part of Z_J by Ad_U(theta)",
            "chart_free_global_electroweak_matrix": "47x47 in (q_s,E_s,q_H,E_H,eta_J,eta_Hfar)",
            "junction_action_blocks_lifted_and_converted_after_declaring_generator_coordinates": [
                "weak_triplet_1_3_0",
                "neutral_singlet_1_1_0",
                "charged_singlet_1_1_1 conditional on realification convention",
                "higgs_doublet_1_2_1over2",
            ],
            "separate_chart_free_blocks": ["octet_8_1_0", "leptoquark_3_1_2over3"],
            "dtn_inversion_used": False,
            "inserted_hypercharge_angle_used": False,
            "action_to_shear_map": "Z=O B^{-1} N_perp B^{-1} O; frozen native coordinates give O_J=diag(+short,-long)",
        },
        "strict_card_obstruction": {
            "field": "normalization.generator_trace_convention",
            "serialized_value": card["normalization"]["generator_trace_convention"],
            "problem": "the opaque identifier has no resolvable Gram/coordinate map inside the frozen Card",
            "successor_repair": "GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json supplies an explicit standard-representation-trace coordinate/realification convention with no serialized coefficient change; the cross-factor trace scale is a structural successor input",
            "also_missing_in_successor_coordinate_layer": [],
            "minimal_repair": "use the explicit sidecar as a successor fixture; do not relabel the frozen opaque Card as strict",
            "strict_numeric_hypercharge_column": None,
            "strict_full_card_transverse_determinant": "NOT EVALUABLE",
        },
        "normalization_ambiguity_witness": {
            "two_distinct_template_completions_of_the_original_opaque_serialization": ["representation sidecar nu_PS=2/3", "unit-named witness nu_PS=1"],
            "absolute_gY_difference": ambiguity,
            "basis_covariance_claimed": False,
            "selected_successor_completion": "representation sidecar nu_PS=2/3",
            "selection_uses_observed_data": False,
            "selection_forced_by_parent_geometry": False,
        },
        "successor_representation_normalization": standard,
        "conditional_unit_named_generator_normalization": unit_named,
        "hard_split": {
            "representation_complete_RouteH_chart_free_transverse_template": "PASS for the declared successor sidecar; full BFV determinant still open",
            "adjoint_Wilson_rotation_and_matrix_2pi_periodicity": "PASS",
            "faithful_quotient_large_gauge_closing_map": "NOT EVALUATED",
            "synthetic_card_open_grid_no_zero_under_each_declared_completion": "PASS evidence only; not a gap proof",
            "canonical_hypercharge_from_current_serialization": "NOT EVALUABLE",
            "normal_action_form_to_conormal_shear": "ALGEBRAIC PASS in the successor coordinate fixture; frozen Card alone remains opaque",
            "full_BFV_functional_determinant_and_source_measure": "NOT EVALUATED",
            "coexact_ghost_B_and_residual_ledger": "NOT PART OF THIS CERTIFICATE",
            "nonabelian_background_Ward_identity": "NOT EVALUATED",
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
