#!/usr/bin/env python3
"""Create the deterministic, observation-free Gate-761A validation fixture.

The generated card is deliberately marked ``not_evaluable`` and all engine
tests remain ``not_run``.  Its only purpose is to exercise the complete Card-A
serialization and semantic validator with nontrivial matrix blocks.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any


HERE = Path(__file__).resolve().parent
DEFAULT_SCHEMA = HERE / "GATE761A_MAXIMAL_GAUSSIAN_CARD.schema.json"
DEFAULT_OUTPUT = HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--schema", type=Path, default=DEFAULT_SCHEMA)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


class ExampleBuilder:
    def __init__(self, schema: dict[str, Any]):
        self.schema = schema

    def resolve(self, reference: str) -> dict[str, Any]:
        if not reference.startswith("#/"):
            raise ValueError(f"only local references are supported: {reference}")
        value: Any = self.schema
        for component in reference[2:].split("/"):
            value = value[component.replace("~1", "/").replace("~0", "~")]
        return value

    def build(self, node: dict[str, Any], path: str = "$") -> Any:
        if "$ref" in node:
            return self.build(self.resolve(node["$ref"]), path)
        if "const" in node:
            return node["const"]
        if "allOf" in node:
            if len(node["allOf"]) != 1:
                raise ValueError(f"unsupported multi-branch allOf at {path}")
            return self.build(node["allOf"][0], path)
        if "oneOf" in node:
            for branch in node["oneOf"]:
                branch_type = branch.get("type")
                if branch_type == "null" or (
                    isinstance(branch_type, list) and "null" in branch_type
                ):
                    return None
            return self.build(node["oneOf"][0], path)
        if "enum" in node:
            return node["enum"][0]

        declared_type = node.get("type")
        if isinstance(declared_type, list):
            if "null" in declared_type:
                return None
            declared_type = declared_type[0]

        if declared_type == "object":
            properties = node.get("properties", {})
            return {
                key: self.build(properties[key], f"{path}.{key}")
                for key in node.get("required", [])
            }
        if declared_type == "array":
            if "prefixItems" in node:
                return [
                    self.build(item, f"{path}[{index}]")
                    for index, item in enumerate(node["prefixItems"])
                ]
            count = int(node.get("minItems", 0))
            return [
                self.build(node["items"], f"{path}[{index}]")
                for index in range(count)
            ]
        if declared_type == "string":
            if node.get("format") == "date-time":
                return "2026-09-01T00:00:00Z"
            if node.get("pattern") == "^[0-9a-f]{64}$":
                return "0" * 64
            return "synthetic"
        if declared_type == "boolean":
            return False
        if declared_type == "integer":
            if "exclusiveMinimum" in node:
                return int(node["exclusiveMinimum"]) + 1
            return int(node.get("minimum", 0))
        if declared_type == "number":
            if "exclusiveMinimum" in node:
                return float(node["exclusiveMinimum"]) + 1.0
            return float(node.get("minimum", 0.0))
        if declared_type == "null":
            return None
        raise ValueError(f"cannot construct schema node at {path}: {node}")


def complex_matrix(dimension: int, diagonal: float = 0.0) -> dict[str, Any]:
    real = [[0.0 for _ in range(dimension)] for _ in range(dimension)]
    imag = [[0.0 for _ in range(dimension)] for _ in range(dimension)]
    for index in range(dimension):
        real[index][index] = diagonal
    return {"real": real, "imag": imag}


def set_hermitian_entry(
    block: dict[str, Any], row: int, column: int, real: float, imag: float
) -> None:
    block["real"][row][column] = real
    block["real"][column][row] = real
    block["imag"][row][column] = imag
    block["imag"][column][row] = -imag


def set_nontrivial_values(card: dict[str, Any]) -> None:
    metadata = card["metadata"]
    metadata.update(
        {
            "card_id": "gate761a-synthetic-validation-v1",
            "card_role": "synthetic_engine_validation",
            "coordinate_origin": "synthetic",
            "created_utc": "2026-09-01T00:00:00Z",
            "observables_used_to_select": [],
            "notes": (
                "Deterministic rational/identity fixture; no observed datum "
                "selected any coordinate; all engine tests remain not_run."
            ),
        }
    )

    card["geometry"]["short_length"] = 0.25
    card["geometry"]["long_length"] = 1.0
    card["geometry"]["length_unit"] = "synthetic-L-unit"
    for block in card["bulk_gauge"].values():
        for key in block["coefficients"]:
            block["coefficients"][key] = 1.0

    representations = {
        "Psi_L": "(4,2,1)",
        "Psi_R": "(4,1,2)",
        "Q": "(3,4)_(1/6)",
        "L_m": "(1,4)_(-1/2)",
    }
    masses = {
        "Psi_L": [-0.30, 0.00, 0.30],
        "Psi_R": [-0.25, 0.05, 0.35],
        "Q": [-0.20, 0.10, 0.40],
        "L_m": [-0.15, 0.15, 0.45],
    }
    for name, block in card["bulk_fermions"].items():
        block["representation"] = representations[name]
        block["mass_eigenvalues"] = masses[name]

    gauge_junction = card["boundary_gauge"]["normal"]["junction"]
    gauge_junction["octet_8_1_0"]["matrix"] = [[0.20, 0.03], [0.03, 0.24]]
    gauge_junction["weak_triplet_1_3_0"]["matrix"] = [
        [0.18, -0.02],
        [-0.02, 0.21],
    ]
    gauge_junction["neutral_singlet_1_1_0"]["matrix"] = [
        [0.25, 0.01, 0.02, 0.00],
        [0.01, 0.23, 0.00, 0.02],
        [0.02, 0.00, 0.27, 0.01],
        [0.00, 0.02, 0.01, 0.29],
    ]
    charged = complex_matrix(2, diagonal=0.22)
    charged["real"][1][1] = 0.26
    charged["real"][0][1] = charged["real"][1][0] = 0.02
    charged["imag"][0][1] = 0.01
    charged["imag"][1][0] = -0.01
    gauge_junction["charged_singlet_1_1_1"]["matrix"] = charged

    kinetics = card["boundary_fermion_kinetics"]
    kinetics["short_far"]["Psi_L"] = complex_matrix(3, 0.10)
    kinetics["short_far"]["Psi_R"] = complex_matrix(3, 0.11)
    set_hermitian_entry(kinetics["short_far"]["Psi_L"], 0, 1, 0.008, 0.003)
    set_hermitian_entry(kinetics["short_far"]["Psi_R"], 1, 2, -0.007, 0.004)
    for side_index, side in enumerate(("high_nonneutral", "long_nonneutral")):
        for species_index, name in enumerate(("q", "u", "d", "ell", "e")):
            kinetics["junction"][side][name] = complex_matrix(
                3, 0.12 + 0.01 * side_index + 0.005 * species_index
            )
            set_hermitian_entry(
                kinetics["junction"][side][name],
                species_index % 2,
                2,
                0.004 + 0.001 * side_index,
                0.002 + 0.0005 * species_index,
            )
    kinetics["junction"]["neutral_6x6"] = complex_matrix(6, 0.16)
    set_hermitian_entry(
        kinetics["junction"]["neutral_6x6"], 0, 3, 0.006, 0.003
    )
    for species_index, name in enumerate(
        ("Q_2_1", "Q_1_2", "L_m_2_1", "L_m_1_2")
    ):
        kinetics["long_far"][name] = complex_matrix(
            3, 0.18 + 0.01 * species_index
        )
        set_hermitian_entry(
            kinetics["long_far"][name],
            species_index % 2,
            2,
            0.005,
            0.001 * (species_index + 1),
        )

    bridges = card["junction_masses"]["charged"]
    for index, name in enumerate(
        ("lambda_q", "lambda_u", "lambda_d", "lambda_ell", "lambda_e")
    ):
        bridges[name] = complex_matrix(3)
        bridges[name]["real"][0][0] = 0.04 + 0.01 * index
        bridges[name]["real"][1][1] = 0.05 + 0.01 * index
        bridges[name]["real"][2][2] = 0.06 + 0.01 * index
        bridges[name]["real"][0][1] = 0.006 + 0.001 * index
        bridges[name]["imag"][0][1] = 0.003
        bridges[name]["real"][2][0] = -0.004
        bridges[name]["imag"][2][0] = 0.002 + 0.001 * index

    neutral = complex_matrix(6)
    for index, value in enumerate((0.40, 0.50, 0.60, 0.70, 0.80, 0.90)):
        neutral["real"][index][index] = value
    neutral["real"][0][3] = neutral["real"][3][0] = 0.08
    neutral["imag"][0][3] = neutral["imag"][3][0] = 0.03
    card["junction_masses"]["neutral_6x6"] = neutral

    realization = card["regulator"]["boundary_realization"]
    realization.update(
        {
            "mode": "closed_quadratic_form",
            "prescription_id": "synthetic-closed-form-v1",
            "trace_map_id": "canonical-darboux-trace-v1",
            "green_boundary_form_id": "dirac-green-form-v1",
            "jump_map_id": "synthetic-local-jump-v1",
            "brst_domain_id": "synthetic-brst-domain-v1",
            "fermion_nambu_domain_id": "synthetic-nambu-domain-v1",
            "normal_derivative_reduction_checked": False,
            "thickness_over_L": None,
            "profile_id": None,
            "zero_thickness_limit_order": None,
        }
    )

    for test in card["validation"].values():
        test["status"] = "not_run"
        test["evidence"] = None
        test["notes"] = "Awaiting the full boundary-response engine."
    card["open_breaking"].update(
        {
            "status": "not_run",
            "evidence": None,
            "coordinate_norm_id": None,
            "center_card_sha256": None,
            "radius": None,
            "theta_star": None,
            "higgs_curvature_margin": None,
            "kernel_margin": None,
            "pole_margin_times_L": None,
            "quadrature_resolutions": [],
            "cutoffs_times_L": [],
            "observed_data_used": [],
        }
    )
    card["outcome"].update(
        {
            "status": "not_evaluable",
            "gate761_reentry_licensed": False,
            "gate762_licensed": False,
            "proof_evidence": None,
        }
    )


def main() -> None:
    args = parse_args()
    schema = json.loads(args.schema.read_text(encoding="utf-8"))
    card = ExampleBuilder(schema).build(schema)
    set_nontrivial_values(card)
    args.output.write_text(
        json.dumps(card, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(args.output)


if __name__ == "__main__":
    main()
