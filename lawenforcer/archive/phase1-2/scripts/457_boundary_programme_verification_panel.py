#!/usr/bin/env python3
"""Gate 457: verification panel for boundary-programme gates 441--456."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
import os
import re
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
PAPER = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"


@dataclass(frozen=True)
class Expected:
    filename: str
    passed: int
    total: int
    returncode: int


EXPECTED = {
    441: Expected("441_boundary_matter_residue_gate.py", 27, 27, 0),
    442: Expected("442_aps_transmission_domain_equivalence.py", 20, 20, 0),
    443: Expected("443_tstar_cmb_transfer_implementation.py", 24, 24, 0),
    444: Expected("444_mixing_mass_interface_datum.py", 23, 23, 0),
    445: Expected("445_solar_block_replacement.py", 19, 19, 0),
    446: Expected("446_g6p_reinterpretation.py", 20, 20, 0),
    447: Expected("447_cap_flux_deck_breaking.py", 25, 25, 0),
    448: Expected("448_cap_overlap_quadrature.py", 10, 12, 1),
    449: Expected("449_cap_overlap_connected.py", 9, 10, 1),
    450: Expected("450_density_weighted_aggregate.py", 4, 6, 1),
    451: Expected("451_wall_operator_profile.py", 5, 7, 1),
    452: Expected("452_boundary_torsion_invariants.py", 12, 12, 0),
    453: Expected("453_boundary_counterterm_census.py", 17, 17, 0),
    454: Expected("454_orbifold_hh_amplitude.py", 15, 15, 0),
    455: Expected("455_orbifold_graviton_ghost_cone.py", 22, 22, 0),
    456: Expected("456_resolved_e6_cap_matching.py", 29, 29, 0),
}

RESULT_PATTERNS = (
    re.compile(r"RESULT:\s*(\d+)/(\d+)\s+checks passed", re.I),
    re.compile(r"Script\s+\d+:\s*(\d+)/(\d+)\s+checks passed", re.I),
    re.compile(r"RESULT:\s*(\d+)/(\d+)\s+PASS", re.I),
)


checks: list[tuple[str, bool, str]] = []
outputs: dict[int, str] = {}


def check(name: str, condition: bool, detail: str) -> None:
    checks.append((name, bool(condition), detail))


def parse_result(output: str) -> tuple[int, int] | None:
    for pattern in RESULT_PATTERNS:
        match = pattern.search(output)
        if match:
            return int(match.group(1)), int(match.group(2))
    return None


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8")


def run_gate(gate: int, expected: Expected) -> None:
    env = os.environ.copy()
    env["PYTHONUTF8"] = "1"
    try:
        proc = subprocess.run(
            [sys.executable, str(SCRIPTS / expected.filename)],
            cwd=ROOT,
            env=env,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=180,
            check=False,
        )
        output = proc.stdout + "\n" + proc.stderr
        outputs[gate] = output
        parsed = parse_result(output)
        ok = parsed == (expected.passed, expected.total) and proc.returncode == expected.returncode
        detail = f"observed={parsed}, rc={proc.returncode}; expected={(expected.passed, expected.total)}, rc={expected.returncode}"
    except subprocess.TimeoutExpired:
        outputs[gate] = "TIMEOUT"
        ok = False
        detail = "timed out after 180 s"
    check(f"G{gate} registered rerun", ok, detail)


def record_checks() -> None:
    gates = tuple(EXPECTED)
    check("C01 sequence complete and collision-free", gates == tuple(range(441, 457)),
          f"gates={gates[0]}..{gates[-1]}, count={len(gates)}")
    honest = {g for g, item in EXPECTED.items() if item.returncode == 1}
    check("C02 honest-failure set preserved", honest == {448, 449, 450, 451},
          f"honest failures={sorted(honest)}")

    out449 = outputs.get(449, "")
    out451 = outputs.get(451, "")
    v449 = re.search(r"grand mean = ([0-9.]+)", out449)
    v451 = re.search(r"grand = ([0-9.]+)", out451)
    a = float(v449.group(1)) if v449 else float("nan")
    b = float(v451.group(1)) if v451 else float("nan")
    midpoint = (a + b) / 2
    halfspan = abs(a - b) / 2
    check("C03 cap-magnitude envelope arithmetic",
          round(midpoint, 2) == 0.51 and round(halfspan, 2) == 0.03
          and 0.512 < midpoint < 0.515 and 0.027 < halfspan < 0.029,
          f"retained=({a:.3f},{b:.3f}), midpoint={midpoint:.4f}, halfspan={halfspan:.4f} => 0.51+-0.03")

    summary_files = (
        "WALL_OPERATOR_PROFILE_GATE_v94.md",
        "BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md",
        "BOUNDARY_PROGRAMME_WORKPLAN.md",
        "scripts/453_boundary_counterterm_census.py",
    )
    stale = [name for name in summary_files if "0.49 ± 0.03" in read(name) or "0.49 +- 0.03" in read(name)]
    check("C04 no non-covering 0.49+-0.03 summary remains", not stale,
          f"stale files={stale if stale else 'none'}")

    wall = read("WALL_OPERATOR_PROFILE_GATE_v94.md")
    torsion = read("BOUNDARY_TORSION_GATE_v94.md")
    check("C05 magnitude robust; pattern not promoted",
          "MAGNITUDE IS MULTIPLY-DERIVED AND ROBUST" in wall
          and "pattern is not yet formulation-stable" in wall.lower()
          and "BC" in torsion and "GRAM" in torsion,
          "Gate A magnitude survives; Gate B is a fingerprint, not a unique entry derivation")
    check("C06 torsion conjugate-pair equality",
          "T(χ₁) = T(χ₂)" in torsion and "3/2" in torsion,
          "T(chi1)=T(chi2)=3/2 to certified tolerance")

    census = read("BOUNDARY_COUNTERTERM_CENSUS_GATE_v94.md")
    check("C07 smooth/interface census scope and conditional reduction",
          "COMPLETENESS" in census and "MINIMALITY" in census
          and "If that" in census and "reduction completes" in census,
          "exact counts; five-slot one-normalization class remains predicted")
    check("C08 orbifold extension adds one point slot without refuting Gate C",
          "remains valid for its" in census and "S-VI-b" in census
          and "one independent continuous datum" in census,
          "smooth census preserved; orbifold-isotropy coupling added")

    hh = read("ORBIFOLD_HH_AMPLITUDE_GATE_v94.md")
    cap = read("RESOLVED_E6_CAP_MATCHING_GATE_v94.md")
    check("C09 Gate-D composition is conditional-naturalness plus terminal negative",
          "conditional S³ preference" in hh
          and "SCHEME-DEPENDENT FINITE LIMIT" in cap
          and "not a theorem" in cap,
          "ordinary matching preference survives; parameter-free selection does not")
    predictions = read("PREDICTIONS_LEDGER_v94.md")
    check("C10 Sigma_cosm remains underived/open",
          "Sigma_cosm = UNDERIVED independent global datum" in predictions
          and "Row 12" in predictions and "remains OPEN" in predictions,
          "prediction row 12 is not upgraded")


def paper_checks() -> None:
    paper = PAPER.read_text(encoding="utf-8")
    check("P01 named boundary-programme synthesis present",
          "\\label{sec:boundary-programme-verification}" in paper,
          "E6-cap synthesis section")
    check("P02 Gate-A magnitude/pattern carried honestly",
          "0.513\\pm0.028" in paper and "not formulation-stable" in paper,
          "exact envelope plus pattern caveat")
    check("P03 solar cap quadrature updated",
          "solar-block source" in paper and "scripts~\\texttt{448--451}" in paper,
          "no longer called unexecuted")
    check("P04 Higgs/interface cap quadrature updated",
          "mixing-mass source" in paper and "0.9952\\,w^2" in paper,
          "m12^2 remains conditional despite O(1) cap channel")
    check("P05 torsion and census carried",
          "T(\\chi_1)=T(\\chi_2)=3/2" in paper
          and "completeness/minimality" in paper,
          "Gates B and C")
    check("P06 Gate-D exact cone coefficients carried",
          "1505/1728" in paper and "-1543/1728" in paper,
          "scalar and graviton-ghost fixed-point layers")
    check("P07 resolved-cap energy and matching obstruction carried",
          "167\\pi^2/3" in paper and "c_{T^*}(\\mu)" in paper
          and "scheme-dependent" in paper,
          "universal energy distinct from finite coupling")
    check("P08 topology status remains underived/open",
          "parameter-free selection of $\\Sigma_{\\mathrm{cosm}}$" in paper
          and "does not follow" in paper,
          "no topology promotion")
    check("P09 prediction table updated through gate 456",
          "gates 434--456" in paper and "Gate D negative" in paper,
          "summary table current")
    stale_phrases = (
        "defined, unexecuted overlap quadrature",
        "none of which has been computed",
        "relative cap amplitude remains an open calculation",
        "The saddle-point ratio is unambiguous",
    )
    live_stale = [phrase for phrase in stale_phrases if phrase in paper]
    check("P10 superseded live wording removed", not live_stale,
          f"stale phrases={live_stale if live_stale else 'none'}")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--paper", action="store_true", help="also verify monolith propagation")
    args = parser.parse_args()

    print("Gate 457 — boundary-programme verification panel")
    for gate, expected in EXPECTED.items():
        run_gate(gate, expected)
    record_checks()
    if args.paper:
        paper_checks()

    passed = sum(ok for _, ok, _ in checks)
    total = len(checks)
    print()
    for name, ok, detail in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print()
    phase = "record + paper" if args.paper else "record"
    print(f"PHASE: {phase}")
    print(f"RESULT: {passed}/{total} PASS")
    return 0 if passed == total else 1


if __name__ == "__main__":
    raise SystemExit(main())
