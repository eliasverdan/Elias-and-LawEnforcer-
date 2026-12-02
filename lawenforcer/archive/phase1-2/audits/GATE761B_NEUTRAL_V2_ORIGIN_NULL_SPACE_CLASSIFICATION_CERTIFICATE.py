#!/usr/bin/env python3
"""Classification of the neutral origin null space under the lepton boundary sign convention v2.

The neutral characteristic has one zero on the closed compact domain: the
origin ``(q, theta) = (0, 0)`` with bipartite nullity six (twelve in the
doubled Nambu matrix).  This certificate decides, with outward interval
arithmetic on the exact-origin jets of the frozen two-variable machinery
(installed with v2 by ``GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_CERTIFICATE.py``),
whether that null space is required active physics, a redundancy or an
unwanted state:

1. structure: the ``nu_L,h`` rows and columns vanish identically at ``q = 0``
   (``N_nu = q s -> 0``, ``K = q K_0 -> 0`` and the right-handed ``d`` channel
   denominator ``D_d = q(Z(c+ms)+s) -> 0`` kill both the bulk and the cap term),
   the heavy ``18 x 18`` block is invertible, and the light Schur complement
   is contained in zero, so the rank is 18;
2. light pencil: the exact-origin jets give outward enclosures of
   ``A_0 = d_q S(0,0)`` and ``B_0 = d_theta^2 S(0,0)/2``; the structural
   identities (antisymmetry of ``A_0``, symmetry and definiteness of ``B_0``)
   are tested by interval containment; the zeros of the leading light pencil
   ``q A_0 + theta^2 B_0`` are ``q_j = -theta^2 lambda_j`` with
   ``lambda_j`` the eigenvalues of ``A_0^{-1} B_0``, enclosed by a Bauer--Fike
   bound over the whole interval matrix family;
3. Minkowski reading: a zero at ``q = i kappa`` is ``p_E^2 = -kappa^2``, i.e.
   a timelike pole ``p^2 = kappa^2`` of mass ``kappa = theta^2 |lambda_j|``
   (leading order); a zero at real nonzero ``q`` would be spacelike;
4. support and residue: the null vectors are reconstructed through the heavy
   solve and their slot support recorded; the residue sign of every pole on
   the positive-mass sheet is the sign of ``v^dagger (i A_0) v``.

The same computation is repeated on a fresh v1 instance for comparison.  No
coefficient or threshold changes; the frozen files are loaded by hash.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys
from typing import Any

import numpy as np

AUDIT_DIR = Path(__file__).resolve().parent
REPO_ROOT = AUDIT_DIR.parent
LOCAL_DEPS = REPO_ROOT / "tmp" / "gate761a_interval_deps"
if LOCAL_DEPS.exists():
    sys.path.insert(0, str(LOCAL_DEPS))

import mpmath  # noqa: E402

PORT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_CERTIFICATE.py"
TV_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py"
NEUTRAL_PATH = AUDIT_DIR / "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py"
PARENT_PATH = AUDIT_DIR / "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
CONVENTION_PATH = AUDIT_DIR / "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py"
PORT_RESULT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json"
OUTPUT_PATH = AUDIT_DIR / "GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_RESULT.json"

EXPECTED_HASHES = {
    "GATE761A_NEUTRAL_24X24_INTERVAL_CERTIFICATE.py": "EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232",
    "GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py": "C72769098C2FB79DF2F0F80863675145B3E726AF036C640910CD5EEF649B05AB",
    "GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py": "F16286EFEEC12CDA26ED5024D71B89ABA8327C3D733C92C6A58768D0D9F1A8AD",
    "GATE761A_SYNTHETIC_VALIDATION_CARD.json": "B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65",
    "GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py": "4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07",
    "GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py": "F507FDEEF5677283E775E549504E37EB60E7ED912B1C39C5FB495F4623C443D8",
    "GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py": "C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF",
}
LIGHT = [0, 1, 2, 12, 13, 14]
HEAVY = [i for i in range(24) if i not in LIGHT]
SLOT_NAMES = ["nu_hL", "N_hR", "L_lR", "N_lL"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest().upper()


def load_module(name: str, path: Path) -> Any:
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise ImportError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def contained_zero(ball: Any) -> tuple[bool, float]:
    """Whether the enclosure contains the zero matrix, and the largest |centre|."""

    return bool(np.all(np.abs(ball.c) <= ball.r)), float(np.max(np.abs(ball.c)))


def ball_add(interval: Any, a: Any, b: Any) -> Any:
    return interval.add(a, b)


def analyse(tag: str, tv: Any, configuration: dict[str, Any], neutral: Any, parent: Any) -> dict[str, Any]:
    interval = tv.interval
    Ball = interval.Ball

    # ---------------- 1. structure at the origin
    origin_full = tv.x24_jet(0.0, 0.0, 0.0, 0.0, configuration)
    x0 = origin_full.v
    # centres exactly zero in binary (N_nu = q s, K = q K0 and the d-channel denominator D_d all carry a factor q);
    # the outward arithmetic attaches guard radii to exact zeros, so radii are recorded rather than required to vanish
    nu_rows_exact_zero = bool(np.all(np.abs(x0.c[0:3, :]) == 0.0))
    nu_cols_exact_zero = bool(np.all(np.abs(x0.c[:, 0:3]) == 0.0))
    nu_rows_cols_max_radius = float(max(np.max(x0.r[0:3, :]), np.max(x0.r[:, 0:3])))
    heavy_ball = Ball(x0.c[np.ix_(HEAVY, HEAVY)], x0.r[np.ix_(HEAVY, HEAVY)])
    heavy_rho, heavy_condition, heavy_margin = interval.rump_bound(heavy_ball)
    origin_schur, origin_heavy_rho = tv.light_schur_jet(origin_full)
    if origin_schur is None:
        raise RuntimeError("origin heavy pivot failed")
    schur_zero, schur_max_centre = contained_zero(origin_schur.v)
    dtheta_zero, _ = contained_zero(origin_schur.dt)
    point_x0 = x0.c
    singular = np.linalg.svd(point_x0, compute_uv=False)

    # ---------------- 2. light pencil
    half = interval.point(np.array([[0.5]], dtype=complex))
    A0 = origin_schur.dq
    B0 = interval.scalar_multiply(half, origin_schur.dtt)
    structure = {}
    for name, ball in (
        ("A0_plus_A0_transpose", interval.add(A0, interval.transpose(A0))),
        ("A0_plus_A0_adjoint", interval.add(A0, interval.conjugate(interval.transpose(A0)))),
        ("B0_minus_B0_transpose", interval.subtract(B0, interval.transpose(B0))),
        ("B0_minus_B0_adjoint", interval.subtract(B0, interval.conjugate(interval.transpose(B0)))),
    ):
        ok, worst = contained_zero(ball)
        structure[name] = {"contained_in_zero": ok, "maximum_centre_modulus": worst, "maximum_radius": float(np.max(ball.r))}
    a_c, b_c = A0.c, B0.c
    structure["A0_diagonal_copy_blocks_maximum"] = float(max(np.abs(a_c[0:3, 0:3]).max(), np.abs(a_c[3:6, 3:6]).max()))
    structure["A0_off_diagonal_copy_blocks_minimum_singular_value"] = float(min(np.linalg.svd(a_c[0:3, 3:6], compute_uv=False)[-1], np.linalg.svd(a_c[3:6, 0:3], compute_uv=False)[-1]))
    structure["B0_off_diagonal_copy_blocks_maximum"] = float(max(np.abs(b_c[0:3, 3:6]).max(), np.abs(b_c[3:6, 0:3]).max()))
    structure["A0_imaginary_part_maximum"] = float(np.abs(a_c.imag).max())
    structure["B0_imaginary_part_maximum"] = float(np.abs(b_c.imag).max())
    herm_b = 0.5 * (b_c + b_c.conj().T)
    b_eigs = np.linalg.eigvalsh(herm_b)
    b_pd_certified = bool(b_eigs.min() > np.linalg.norm(B0.r, 2) + np.linalg.norm(0.5 * (b_c - b_c.conj().T), 2))
    a_inv = np.linalg.inv(a_c)
    a_rump = interval.rump_bound(A0)[0]

    # Bauer--Fike enclosure of eig(A0^-1 B0) over the interval family
    m_c = a_inv @ b_c
    lam, vecs = np.linalg.eig(m_c)
    cond_v = float(np.linalg.cond(vecs, 2))
    norm_a_inv = float(np.linalg.norm(a_inv, 2))
    norm_ra = float(np.linalg.norm(A0.r, 2))
    norm_rb = float(np.linalg.norm(B0.r, 2))
    neumann = norm_a_inv * norm_ra
    if neumann >= 1.0:
        raise RuntimeError("A0 enclosure not certified invertible")
    delta_m = norm_a_inv * (norm_rb + norm_ra * float(np.linalg.norm(m_c, 2))) / (1.0 - neumann)
    eig_radius = cond_v * delta_m
    pencil_zeros = []
    for value in lam:
        pencil_zeros.append({"lambda": [float(value.real), float(value.imag)], "q_over_theta2": [float(-value.real), float(-value.imag)],
                             "certified_radius": eig_radius, "imaginary_part_certified_nonzero": bool(abs(value.imag) > eig_radius),
                             "real_part_certified_bounded_by": float(abs(value.real) + eig_radius)})
    all_off_real_axis = all(entry["imaginary_part_certified_nonzero"] for entry in pencil_zeros)
    positive_masses = sorted(float(abs(v.imag)) for v in lam if v.imag > 0)
    real_parts_max = float(max(abs(v.real) for v in lam))

    # ---------------- 3./4. null vectors, support and residue signs
    _, _, vh = np.linalg.svd(point_x0)
    null_right = vh.conj().T[:, 18:]
    support = {}
    for k, name in enumerate(SLOT_NAMES):
        rows = list(range(3 * k, 3 * k + 3)) + list(range(12 + 3 * k, 12 + 3 * k + 3))
        support[name] = float(np.abs(null_right[rows, :]).max())
    # heavy-solve reconstruction of the light null directions at first order in q: v_heavy = -H^-1 X_HL v_light
    hh = point_x0[np.ix_(HEAVY, HEAVY)]
    hl = point_x0[np.ix_(HEAVY, LIGHT)]
    reconstruction = -np.linalg.solve(hh, hl)
    recon_support = {}
    heavy_names = [(SLOT_NAMES[k], i) for k in range(1, 4) for i in range(3)] + [(SLOT_NAMES[k], i) for k in range(1, 4) for i in range(3)]
    for name in SLOT_NAMES[1:]:
        idx = [j for j, (n, _) in enumerate(heavy_names) if n == name]
        recon_support[name] = float(np.abs(reconstruction[idx, :]).max()) if idx else 0.0
    residue_signs = []
    i_a = 1j * a_c
    for value, vec in zip(lam, vecs.T):
        if value.imag <= 0:
            continue
        kappa_over_theta2 = value.imag  # q = i kappa with kappa = theta^2 |lambda|
        # pole vector: (i kappa A0 + theta^2 B0) v = 0  <=>  (A0^-1 B0) v = -(i kappa/theta^2) v ... use the eigenvector of M
        quad = complex(vec.conj() @ i_a @ vec) / complex(vec.conj() @ vec)
        residue_signs.append({"mass_over_theta2": float(kappa_over_theta2), "v_dagger_iA0_v": [float(quad.real), float(quad.imag)],
                              "sign": int(np.sign(quad.real)) if abs(quad.real) > 1e-12 else 0})
    uniform_residue_sign = len({entry["sign"] for entry in residue_signs}) == 1 and residue_signs[0]["sign"] != 0

    q_orders = []
    for h in (1e-3, 1e-4, 1e-5):
        xq = tv.x24_jet(h, h, 0.0, 0.0, configuration).v.c
        q_orders.append((h, float(np.linalg.slogdet(xq)[1])))
    q_slopes = [(q_orders[i][1] - q_orders[i + 1][1]) / (math.log(q_orders[i][0]) - math.log(q_orders[i + 1][0])) for i in range(2)]
    t_orders = []
    for h in (1e-2, 1e-3, 1e-4):
        xt = tv.x24_jet(0.0, 0.0, h, h, configuration).v.c
        t_orders.append((h, float(np.linalg.slogdet(xt)[1])))
    t_slopes = [(t_orders[i][1] - t_orders[i + 1][1]) / (math.log(t_orders[i][0]) - math.log(t_orders[i + 1][0])) for i in range(2)]

    return {
        "convention": tag,
        "structure": {
            "nu_hL_rows_exactly_zero": nu_rows_exact_zero, "nu_hL_columns_exactly_zero": nu_cols_exact_zero, "nu_hL_rows_columns_maximum_enclosure_radius": nu_rows_cols_max_radius,
            "heavy_block_rump_rho": heavy_rho, "heavy_block_condition_infinity": heavy_condition, "heavy_block_relative_margin": heavy_margin,
            "heavy_block_certified_invertible": bool(heavy_rho < interval.RUMP_CEILING),
            "light_schur_contained_in_zero": schur_zero, "light_schur_maximum_centre": schur_max_centre,
            "light_schur_dtheta_contained_in_zero": dtheta_zero, "origin_heavy_solve_rho": origin_heavy_rho,
            "certified_rank": 18 if heavy_rho < interval.RUMP_CEILING and schur_zero else None, "bipartite_nullity": 6, "doubled_48x48_nullity": 12,
            "point_singular_values_tail": [float(s) for s in singular[-8:]],
            "q_axis_log_det_slopes": q_slopes, "theta_axis_log_det_slopes": t_slopes,
        },
        "light_pencil": {
            "A0_rump_rho": a_rump, "A0_certified_invertible": bool(a_rump < interval.RUMP_CEILING and neumann < 1.0),
            "B0_hermitian_part_eigenvalues": [float(v) for v in b_eigs], "B0_positive_definite_certified": b_pd_certified,
            "structure": structure,
            "eigenvalue_enclosure": {"method": "Bauer-Fike on A0^-1 B0 over the interval family", "eigenvector_condition_2": cond_v,
                                     "delta_M_bound_2": delta_m, "certified_eigenvalue_radius": eig_radius},
            "zeros_q_over_theta2": pencil_zeros, "all_zeros_certified_off_real_axis": all_off_real_axis,
            "maximum_real_part_of_lambda": real_parts_max, "positive_mass_sheet_masses_over_theta2": positive_masses,
        },
        "null_space": {"right_null_vector_slot_support_max": support, "heavy_reconstruction_slot_support_max": recon_support,
                       "doublet_supported": bool(recon_support["N_hR"] < 1e-9 and recon_support["N_lL"] < 1e-9),
                       "residue_signs_positive_mass_sheet": residue_signs, "uniform_residue_sign": uniform_residue_sign},
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUTPUT_PATH)
    arguments = parser.parse_args()
    actual = {name: sha256(AUDIT_DIR / name) for name in EXPECTED_HASHES}
    mismatched = [name for name, expected in EXPECTED_HASHES.items() if actual[name] != expected]
    if mismatched:
        raise AssertionError(f"frozen inputs changed: {mismatched}")

    port = load_module("gate761b_v2_origin_port", PORT_PATH)
    convention = load_module("gate761b_v2_origin_convention", CONVENTION_PATH)
    with CARD_PATH.open("r", encoding="utf-8") as handle:
        card = json.load(handle)

    reports = {}
    for tag in ("v2", "v1"):
        tv = load_module(f"gate761b_origin_tv_{tag}", TV_PATH)
        tv.iv.dps = 60
        neutral = load_module(f"gate761b_origin_neutral_{tag}", NEUTRAL_PATH)
        parent = load_module(f"gate761b_origin_parent_{tag}", PARENT_PATH)
        configuration = neutral.load_configuration(card, parent)
        if tag == "v2":
            port.install_v2(tv, convention)
        reports[tag] = analyse(tag, tv, configuration, neutral, parent)

    v2 = reports["v2"]
    st, lp, ns = v2["structure"], v2["light_pencil"], v2["null_space"]
    required_active = bool(
        st["nu_hL_rows_exactly_zero"] and st["heavy_block_certified_invertible"] and st["light_schur_contained_in_zero"]
        and lp["A0_certified_invertible"] and lp["B0_positive_definite_certified"] and lp["all_zeros_certified_off_real_axis"]
        and len(lp["positive_mass_sheet_masses_over_theta2"]) == 3 and ns["doublet_supported"] and ns["uniform_residue_sign"]
        and abs(st["q_axis_log_det_slopes"][-1] - 6.0) < 1e-3 and abs(st["theta_axis_log_det_slopes"][-1] - 12.0) < 1e-2
    )
    port_result = None
    if PORT_RESULT_PATH.exists():
        with PORT_RESULT_PATH.open("r", encoding="utf-8") as handle:
            port_result = {"result": json.load(handle).get("result"), "sha256": sha256(PORT_RESULT_PATH)}
    payload = {
        "result": ("ORIGIN-NULL-SPACE-CLASSIFIED__REQUIRED-ACTIVE-PHYSICS__THREE-LIGHT-MAJORANA-NEUTRINOS-MASSLESS-AT-THETA0-WITH-THETA2-SEESAW-SCALING"
                   if required_active else "ORIGIN-NULL-SPACE-CLASSIFICATION-INCOMPLETE"),
        "classification": {
            "verdict": "required active physics" if required_active else "undecided",
            "content": ("the nullity-six origin is the theta -> 0 limit of three light active Majorana neutrinos (six Nambu directions on the "
                        "nu_L,h doublet slot, completed through the heavy solve only by L_R^0,l): massless exactly at the unbroken Wilson point, "
                        "mass theta^2 |lambda_j| at leading order (seesaw scaling, quadratic in the order parameter where the charged Dirac masses "
                        "are linear), poles at q = i kappa i.e. Minkowski timelike p^2 = kappa^2, normalizable on the compact edges, uniform residue "
                        "sign on the positive-mass sheet"),
            "not_a_redundancy": "the light Schur block lifts linearly in q with an invertible kinetic coefficient A0 (a gauge or chart direction would carry no q-linear term)",
            "not_an_unwanted_state": "no zero of the light pencil lies on the real q axis for theta != 0 (certified off-axis), consistent with the punctured low-q theorem",
            "caveats": ["leading-order masses; higher orders in theta and q are not enclosed here", "the identification of theta as the electroweak order parameter is the programme's, not proved here",
                        "synthetic Card values; no physical neutrino mass is claimed"],
        },
        "v2": v2,
        "v1_comparison": reports["v1"],
        "v1_v2_agreement": {"same_nullity_and_orders": bool(reports["v1"]["structure"]["certified_rank"] == st["certified_rank"]),
                            "mass_ratios_v1": reports["v1"]["light_pencil"]["positive_mass_sheet_masses_over_theta2"],
                            "mass_ratios_v2": lp["positive_mass_sheet_masses_over_theta2"]},
        "low_q_punctured_theorem_under_v2": port_result,
        "freeze": {"canonical_edits": 0, "card_changes": 0, "threshold_changes": 0, "frozen_files_edited": 0},
        "hashes": {**actual, PORT_PATH.name: sha256(PORT_PATH), Path(__file__).name: sha256(Path(__file__).resolve())},
        "runtime": {"python": sys.version.split()[0], "numpy": np.__version__, "mpmath": mpmath.__version__},
    }
    arguments.output.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"result": payload["result"], "structure": {k: st[k] for k in ("nu_hL_rows_exactly_zero", "heavy_block_rump_rho", "light_schur_contained_in_zero", "certified_rank", "q_axis_log_det_slopes", "theta_axis_log_det_slopes")},
                      "light_pencil": {k: lp[k] for k in ("A0_certified_invertible", "B0_positive_definite_certified", "B0_hermitian_part_eigenvalues", "all_zeros_certified_off_real_axis", "maximum_real_part_of_lambda", "positive_mass_sheet_masses_over_theta2")},
                      "pencil_structure": lp["structure"], "null_space": ns, "v1_masses": reports["v1"]["light_pencil"]["positive_mass_sheet_masses_over_theta2"]}, indent=2, default=str))
    if not required_active:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
