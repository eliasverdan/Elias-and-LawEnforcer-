#!/usr/bin/env python3
"""No-fit algebraic certificate for the Gate-761B Majorana-support fork.

This certificate does not define a new fermion domain.  It checks the source
Card and two deliberately limited algebraic statements:

1. the registered Card has a genuinely nonzero long--long Majorana block;
2. for one high/long pair, a bare direct-bilinear additive charge cannot
   allow ``hh`` and ``hl`` while forbidding the corresponding ``ll`` term;
   this does not classify charged-spurion, non-Abelian-tensor or holomorphic
   operator completions; and
3. if a primitive long--long block is omitted and the effective high and
   bridge blocks obey the already preregistered canonical large-W powers,
   their finite-dimensional Schur contribution scales as 1/W.

The last statement does not prove locality, wall-to-junction transfer, or a
uniform shrinking-edge limit.  It is not a replacement for the missing
first-order graph domain or Pfaffian response.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np


REPO_ROOT = Path(__file__).resolve().parents[1]
AUDIT_DIR = REPO_ROOT / "audits"
CARD_PATH = AUDIT_DIR / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"
FAMILY_PATH = AUDIT_DIR / "GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json"

EXPECTED_CARD_SHA256 = (
    "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
)
EXPECTED_FAMILY_SHA256 = (
    "23fc9ec3efdffb0e4b4c2197dfc5a1e497fc40e7515dfc9f0ea9846b27d7a1dc"
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def complex_matrix(payload: dict[str, list[list[float]]]) -> np.ndarray:
    return np.asarray(payload["real"], dtype=float) + 1j * np.asarray(
        payload["imag"], dtype=float
    )


def numerical_rank(matrix: np.ndarray) -> int:
    singular_values = np.linalg.svd(matrix, compute_uv=False)
    tolerance = max(matrix.shape) * np.finfo(float).eps * singular_values[0]
    return int(np.count_nonzero(singular_values > tolerance))


def bare_cyclic_charge_spot_check(maximum_order: int = 128) -> dict[str, int | bool]:
    checked = 0
    counterexamples = 0
    for order in range(2, maximum_order + 1):
        for q_high in range(order):
            for q_long in range(order):
                high_majorana_allowed = (2 * q_high) % order == 0
                bridge_allowed = (q_high + q_long) % order == 0
                long_majorana_allowed = (2 * q_long) % order == 0
                if high_majorana_allowed and bridge_allowed:
                    checked += 1
                    if not long_majorana_allowed:
                        counterexamples += 1
    if counterexamples:
        raise AssertionError("bare same-site cyclic-charge lemma has a counterexample")
    return {
        "cyclic_groups_checked_from_Z2_through": maximum_order,
        "allowed_high_plus_bridge_assignments_checked": checked,
        "counterexamples": counterexamples,
        "passed": True,
    }


def main() -> None:
    card_hash = sha256(CARD_PATH)
    family_hash = sha256(FAMILY_PATH)
    if card_hash != EXPECTED_CARD_SHA256:
        raise AssertionError(f"unexpected Card hash: {card_hash}")
    if family_hash != EXPECTED_FAMILY_SHA256:
        raise AssertionError(f"unexpected large-W family hash: {family_hash}")

    card = json.loads(CARD_PATH.read_text(encoding="utf-8"))
    family = json.loads(FAMILY_PATH.read_text(encoding="utf-8"))
    mass = complex_matrix(card["junction_masses"]["neutral_6x6"])
    if np.max(np.abs(mass - mass.T)) > 1.0e-14:
        raise AssertionError("registered neutral mass is not complex symmetric")

    high_high = mass[:3, :3]
    high_long = mass[:3, 3:]
    long_long = mass[3:, 3:]
    long_norm = float(np.linalg.norm(long_long, ord="fro"))
    if long_norm <= 0.0:
        raise AssertionError("the registered Card does not exercise nonzero M_ll")
    if numerical_rank(high_high) != 3:
        raise AssertionError("the high-high witness is not invertible")

    rule = family["scaled_serialized_coordinates"]["neutral_junction_mass"]["rule"]
    if "sqrt(s)*M_hl" not in rule or "M_ll(W0)" not in rule:
        raise AssertionError("large-W Majorana scaling rule changed")

    # Auxiliary canonical-block scaling lemma.  The preregistered family gives
    # M_hh^can(W)=(W/W0) M_hh^can(W0) and Lambda^can(W)=O(1).
    # The coefficient normalization is illustrative Card units; only the
    # W-power and rank statements are asserted.  No separated-wall transfer
    # operator is represented by this finite matrix calculation.
    w0 = 2.0 * math.pi
    factors = [1.0, 2.0, 4.0, 16.0, 128.0]
    schur_rows: list[dict[str, float | int]] = []
    scaled_reference: np.ndarray | None = None
    maximum_scaled_error = 0.0
    for factor in factors:
        high_at_w = factor * high_high
        induced = -high_long.T @ np.linalg.solve(high_at_w, high_long)
        scaled = factor * induced
        if scaled_reference is None:
            scaled_reference = scaled
        maximum_scaled_error = max(
            maximum_scaled_error,
            float(np.max(np.abs(scaled - scaled_reference))),
        )
        schur_rows.append(
            {
                "W_over_W0": factor,
                "W": factor * w0,
                "induced_frobenius_norm": float(np.linalg.norm(induced, ord="fro")),
                "induced_rank": numerical_rank(induced),
            }
        )
    if maximum_scaled_error > 1.0e-13:
        raise AssertionError("auxiliary Schur term is not 1/W")

    finite_no_go = bare_cyclic_charge_spot_check()
    result = {
        "result": "PASS_BARE_ADDITIVE_CHARGE_NO_GO_AND_AUXILIARY_SCHUR_SCALING_LEMMA",
        "source_hashes": {
            str(CARD_PATH.relative_to(REPO_ROOT)): card_hash,
            str(FAMILY_PATH.relative_to(REPO_ROOT)): family_hash,
        },
        "registered_card": {
            "M_hh_frobenius_norm": float(np.linalg.norm(high_high, ord="fro")),
            "M_hh_rank": numerical_rank(high_high),
            "M_hl_frobenius_norm": float(np.linalg.norm(high_long, ord="fro")),
            "M_hl_rank": numerical_rank(high_long),
            "M_ll_frobenius_norm": long_norm,
            "M_ll_rank": numerical_rank(long_long),
            "pure_high_defect_LNV": False,
        },
        "same_junction_bare_additive_charge_no_go": {
            "symbolic_identity": (
                "2*q_h=0 and q_h+q_l=0 imply "
                "2*q_l=-2*q_h=0 in every additive charge group"
            ),
            "operator_scope": (
                "one high/long pair with bare direct bilinears hh, hl and ll "
                "and neutral coefficients"
            ),
            "not_classified": [
                "family-dependent networks not containing the same hh and hl pair",
                "charged-spurion insertions",
                "non-Abelian tensor contractions",
                "holomorphic or other operator-degree selection rules",
            ],
            **finite_no_go,
        },
        "auxiliary_zero_mode_schur_scaling_lemma": {
            "formula": "M_eff_ll=-Lambda_hl^T*(M_hh)^(-1)*Lambda_hl",
            "assumed_preregistered_canonical_powers": {
                "M_hh": "W/W0",
                "Lambda_hl": "1",
            },
            "conclusion": (
                "if primitive M_ll is absent, this algebraic contribution is "
                "proportional to W0/W; absence of other O(1/L) terms is not proved"
            ),
            "separated_wall_transfer_assumed": True,
            "separated_wall_transfer_computed": False,
            "maximum_scaled_matrix_error": maximum_scaled_error,
            "rows": schur_rows,
            "card_witness_rank_warning": (
                "the synthetic Card bridge has rank one; this witness does not derive "
                "a phenomenologically complete neutrino matrix"
            ),
        },
        "scope": {
            "new_coefficient_values": 0,
            "card_changed": False,
            "charged_spurion_selection_analyzed": False,
            "nonabelian_tensor_invariants_analyzed": False,
            "separate_high_wall_domain_constructed": False,
            "pati_salam_compatible_real_boundary_constructed": False,
            "wall_to_junction_transfer_computed": False,
            "fixed_separation_locality_theorem_proved": False,
            "uniform_collapsing_edge_locality_proved": False,
            "compensated_triality_of_new_domain_checked": False,
            "full_graph_response_or_pfaffian_computed": False,
            "gate_761b_reentry_licensed": False,
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
