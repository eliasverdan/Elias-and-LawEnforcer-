#!/usr/bin/env python3
"""Corrective Gate-641 audit, 2026-09-07; historical EXIT F is withdrawn.

Real eta and a fixed CS rational do not imply a trivial exponentiated phase.
This read-only evaluator tests those implications rather than treating source
quotation as proof. The physical phase remains NOT ADJUDICABLE from those data.
Exit zero means the corrective checks passed, not that the phase has been fixed.
See audits/STRONG_CP_REPAIR_REGISTRATION_2026-09-07.md and the dated addendum.
"""

from __future__ import annotations

import cmath
import hashlib
import json
import math
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
NOTE = ROOT / "gates" / "600-699" / "PHASE_LEDGER_AUDIT_GATE_v94.md"
TEX = ROOT / "paper" / "sm_from_lorentzian_metrics_standalone_clean.tex"
TOPIC = ROOT / "topics" / "STRONG_CP_DENOTE_v94.md"
EXIT = "EXIT H -- NOT ADJUDICABLE: complete exponentiated physical phase remains OPEN"


def inventory(paths):
    return {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in paths if p.is_file()}


def main():
    checks = []

    def record(name, condition, detail):
        checks.append({"name": name, "ok": bool(condition), "detail": detail})

    inputs = (Path(__file__).resolve(), NOTE, TEX, TOPIC)
    before = inventory(inputs)
    record("relocated inputs exist", all(p.is_file() for p in inputs),
           "Sources resolve under scripts/, gates/600-699/, paper/ and topics/ from any working directory.")
    if not all(p.is_file() for p in inputs):
        payload = {"gate": 641, "checks": checks, "exit": "INPUT FAILURE", "scientific_closure": False}
        print(json.dumps(payload) if "--json" in sys.argv else str(payload))
        return 2

    note = NOTE.read_text(encoding="utf-8")
    record("historical result and correction both retained", "EXIT F -- FIXED, NOT CHOSEN" in note
           and "2026-09-07 correction" in note and "historical EXIT F is withdrawn" in note,
           "This is provenance only. Finding these words is not a test of a physical theorem.")

    eta = 0.5
    phase = cmath.exp(-1j * math.pi * eta / 2)
    record("real-eta implication refuted", abs(phase.imag) > 0.5 and abs(phase - 1) > 0.5,
           "Real eta=1/2 gives exp(-i*pi/4) in a common complex-fermion convention. Regulator/representation conventions still need fixing.")
    cs = 1 / 24
    cs_phase = cmath.exp(2j * math.pi * cs)
    record("fixed-rational implication refuted", abs(cs_phase - 1) > 0.2,
           "A fixed CS=1/24 at illustrative level one has a nontrivial phase. This is not an evaluation of the programme's physical level.")
    record("weighted pairing condition", abs(phase * phase.conjugate() - 1) < 1e-12
           and abs(phase ** 2 * phase.conjugate() - 1) > 0.5,
           "Conjugate phases cancel with equal multiplicities and matching domains/regulators; unequal weights need not cancel.")

    # A modulus consumer can be phase-insensitive without proving other consumers immune.
    z = 3.0 * phase
    record("modulus insensitivity has limited scope", abs(abs(z) - 3) < 1e-12 and abs(z.imag) > 1,
           "A phase leaves |Z| unchanged while changing Z. This validates only the separation, not the cutoff theorem itself.")
    record("parity does not select a unique theta branch", all(abs(cmath.exp(1j * math.pi * q)
           - cmath.exp(-1j * math.pi * q)) < 1e-12 for q in range(-3, 4)),
           "Theta=pi as well as zero is invariant for integer charges; a vacuum/branch condition remains.")

    record("inputs unchanged during evaluation", before == inventory(inputs), "Read-only before/after SHA-256 comparison.")
    payload = {
        "gate": 641,
        "revision": "2026-09-07",
        "checks": checks,
        "checks_passed": sum(c["ok"] for c in checks),
        "checks_total": len(checks),
        "inputs": before,
        "exit": EXIT,
        "scientific_closure": False,
        "historical_exit_superseded": "EXIT F -- FIXED, NOT CHOSEN",
        "phase_is_free_parameter": "NOT ESTABLISHED",
        "phase_shifts_QCD_theta": "NOT ESTABLISHED -- requires matching, not merely a complex phase",
        "required_data": ["physical manifold and all quotient gauge bundles",
                          "orientation/antiunitary symmetry lift and invariant vacuum",
                          "self-adjoint domains, regulator signs and multiplicity weights",
                          "weighted exponentiated relative eta/CS phase and holonomy on loops",
                          "QCD matching separating mass phases to avoid double counting"],
    }
    if "--json" in sys.argv:
        print(json.dumps(payload, sort_keys=True))
    else:
        for c in checks:
            print(f"[{'PASS' if c['ok'] else 'FAIL'}] {c['name']}: {c['detail']}")
        print(f"Corrective checks: {payload['checks_passed']}/{len(checks)} passed.")
        print(EXIT)
        print("No claim that the residual is free, cancels, or necessarily shifts QCD theta.")
    return 0 if all(c["ok"] for c in checks) else 1


if __name__ == "__main__":
    raise SystemExit(main())
