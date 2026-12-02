#!/usr/bin/env python3
"""Independent artifact verifier for Gate 738.

This script does not import or rerun the numerical certificate.  It verifies
the canonical payload digest, recorded source digests, complete table shape,
registered tolerances, the EXIT-I logic, and the absence of Gate 739.
"""

import hashlib
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PAYLOAD_PATH = ROOT / "scripts" / "_738_payload.json"
NOTE_PATH = ROOT / "gates" / "700-799" / "SCALE_HONEST_FRAMED_WALL_CONTINUATION_GATE_v94.md"
CHECKS = []


def check(name, condition, detail=""):
    ok = bool(condition)
    CHECKS.append(ok)
    print(("[PASS] " if ok else "[FAIL] ") + name
          + ((" -- " + detail) if detail else ""))


def sha256_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    record = json.loads(PAYLOAD_PATH.read_text(encoding="utf-8"))
    payload = record["payload"]
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":"), ensure_ascii=True)
    canonical_hash = hashlib.sha256(canonical.encode("utf-8")).hexdigest()
    check(
        "canonical payload hash",
        canonical_hash == record["payload_sha256"]
        and record["common_id"] == "sc738-" + canonical_hash[:20],
        canonical_hash,
    )

    note_source = NOTE_PATH.read_text(encoding="utf-8", errors="replace")
    registration = note_source.split("## Post-registration clarification", 1)[0]
    registration_hash = hashlib.sha256(registration.encode("utf-8")).hexdigest()
    check(
        "frozen registration hash",
        registration_hash == payload["registration_sha256"],
        registration_hash,
    )

    source_failures = []
    for relative, expected in payload["source_sha256"].items():
        actual = sha256_file(ROOT / Path(relative))
        if actual != expected:
            source_failures.append(relative)
    check("all recorded source hashes", not source_failures,
          "mismatches=" + repr(source_failures))

    constants = payload["constants"]
    runs = payload["runs"]
    points = [point for run in runs for point in run["points"]]
    check(
        "registered run matrix",
        len(runs) == 6
        and sorted(run["points_count"] for run in runs) == [9, 9, 17, 17, 17, 17]
        and len(points) == 86,
        f"runs={len(runs)}, points={len(points)}",
    )
    check(
        "complete low-twenty tables",
        all(len(point["low_twenty"]) == 20 for point in points),
        f"tables={len(points)}",
    )
    check(
        "solver residual bound",
        all(point["moment_relative"] <= constants["moment_tolerance"] for point in points),
        f"max={max(point['moment_relative'] for point in points):.3e}",
    )
    check(
        "stable four-dimensional structural kernel",
        all(point["kernel_rank"] == 4 for point in points)
        and all(point["kernel_charge_counts"] == {"0": 4, "1": 0, "2": 0}
                for point in points),
    )
    check(
        "deck equivariance and charge purity",
        all(point["relative_deck_commutator"] <= constants["commutator_tolerance"]
                and point["maximum_charge_purity_error"] <= constants["purity_tolerance"]
                and point["maximum_charge_eigenvector_error"] <= constants["purity_tolerance"]
                for point in points),
    )
    check(
        "both paths end on their exact registered walls",
        all(abs(run["points"][-1]["wall_distance"]) <= 1e-14 for run in runs),
    )

    u = payload["assessments"]["U"]
    f = payload["assessments"]["F"]
    exhaustive = (
        len(u["all_nonstructural_charged_branches"]) == 66
        and len(f["all_nonstructural_charged_branches"]) == 66
        and not u["passing_branches"] and not f["passing_branches"]
    )
    check("all charged branches tested with no passing branch", exhaustive)

    framed_lightest = f["lightest_wall_branch"]
    framed_strongest = f["strongest_fractional_descent"]
    no_l = (
        not f["closes"]
        and framed_lightest["rho_wall"] >= framed_lightest["rho_interior"]
        and framed_strongest["endpoint_factor"] > 0.25
        and framed_strongest["descent"] <= 10.0 * framed_strongest["empirical_error"]
    )
    check(
        "EXIT L does not fire",
        no_l,
        "lightest %.3e->%.3e; strongest factor %.3f, descent/E %.3f"
        % (framed_lightest["rho_interior"], framed_lightest["rho_wall"],
           framed_strongest["endpoint_factor"],
           framed_strongest["descent"] / framed_strongest["empirical_error"]),
    )

    min_charged = payload["deck_diagnostics"]["minimum_nonstructural_charged_rho"]
    no_g = min_charged <= constants["closing_ratio"]
    check(
        "EXIT G does not fire",
        no_g,
        f"minimum charged rho={min_charged:.3e} <= {constants['closing_ratio']:.1e}",
    )
    check(
        "EXIT I and Gate-739 prohibition encoded",
        payload["exit"].startswith("EXIT I")
        and payload["trapping_gate_739_licensed"] is False,
    )

    gate739 = list((ROOT / "scripts").glob("739_*"))
    gate739 += list((ROOT / "gates" / "700-799").glob("*739*"))
    check("Gate 739 artifact absent", not gate739,
          "found=" + repr([str(path.relative_to(ROOT)) for path in gate739]))

    note_has_record = (
        record["common_id"] in note_source
        and record["payload_sha256"] in note_source
        and sha256_file(PAYLOAD_PATH).lower() in note_source.lower()
    )
    check("gate report records the final payload identifiers", note_has_record)

    print("-" * 72)
    print(f"{sum(CHECKS)}/{len(CHECKS)} independent checks passed")
    print("VERIFIED " + record["common_id"])
    print("PAYLOAD_FILE_SHA256=" + sha256_file(PAYLOAD_PATH))
    return 0 if all(CHECKS) else 2


if __name__ == "__main__":
    raise SystemExit(main())
