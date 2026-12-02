#!/usr/bin/env python3
"""Gate 594 -- propagate and release-check Gates 591--593.

Registered in FRONTIER_TRIPTYCH_PROPAGATION_GATE_v94.md before this file was
written or executed.  This is a semantic/control-surface certificate.  It does
not recompute the mathematics of Gates 591--593.
"""
from __future__ import annotations

import hashlib
from pathlib import Path
import re
import sys
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="replace")


def sem(text: str) -> str:
    text = re.sub(r"(?m)^\s*>\s?", "", text)
    text = re.sub(r"\\(?:emph|textbf|textit|texttt|textsf)\{([^{}]*)\}", r"\1", text)
    return norm(text).casefold()


def has(text: str, phrase: str) -> bool:
    return sem(phrase) in sem(text)


def row(text: str, claim_id: str) -> str:
    needle = f"| `{claim_id}` |"
    return next((line for line in text.splitlines() if line.startswith(needle)), "")


def ledger_row(text: str, number: int) -> str:
    needle = f"| {number} |"
    return next((line for line in text.splitlines() if line.startswith(needle)), "")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


c = Cert(
    "594", "frontier triptych propagation and release boundary",
    scope=("Maintained semantics and release state for the Krein, cover-"
           "primitivity and global-form/anomaly audits."),
)

contract = read("FOUNDATION_CONTRACT_v94.md")
start = read("../record/START_HERE.md")
overview = read("overview/metric_bundle_overview.tex")
monolith = read("sm_from_lorentzian_metrics_standalone_clean.tex")
readme = read("../record/README_working_repository.md")
zenodo = read("ZENODO_DESCRIPTION.md")
logical = read("LOGICAL_CHAIN_v94.md")
ledger = read("ledger/500-599.md")
script_ledger = read("SCRIPT_NUMBER_LEDGER.md")
gate_index = read("GATE_INDEX.md")

c.section("P1 -- physical Krein--Dirac boundary")
for claim in ("K3-FSPIN", "S0-KREIN", "S1-SA"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
c.check("formal spin bundle is rank 32 with chiral ranks 16+16",
        has(row(contract, "K3-FSPIN"), "rank-32")
        and has(row(contract, "K3-FSPIN"), "16+16"))
c.check("contract records invariant-positive-majorant obstruction",
        has(row(contract, "S0-KREIN"), "does not determine")
        and has(row(contract, "S0-KREIN"), "positive Hilbert majorant"))
c.check("observer/Cartan realization is explicitly auxiliary",
        has(row(contract, "S0-KREIN"), "auxiliary")
        and (has(monolith, "auxiliary polarized model")
             or has(monolith, "auxiliary Cartan/Wick choice")))
c.check("spectrum/kernel remain conditional on selected operator data",
        has(row(contract, "S0-KREIN"), "No spectrum, kernel")
        and has(monolith, "physical Krein operator/domain remains open"))
c.check("no single chiral 16 is promoted to the full self-adjoint Dirac",
        not has(monolith, "a chiral 16 is the self-adjoint Dirac operator"))

c.section("P2 -- cover primitivity and full-T* extension")
for claim in ("GEN3-NOAQFT", "GEN3-COV", "GEN3-FAC",
              "GEN4-THREE", "GEN4-REG"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
c.check("three-mode theorem depends on cover primitivity only",
        "`GEN3-COV`" in row(contract, "GEN4-THREE")
        and "`GEN3-FAC`" not in row(contract, "GEN4-THREE"))
c.check("full regular T* theorem depends on both independent premises",
        all(x in row(contract, "GEN4-REG")
            for x in ("`GEN3-COV`", "`GEN3-FAC`")))
c.check("ordinary AQFT/CAR conditions are reported amplification-blind",
        all(has(row(contract, "GEN3-NOAQFT"), phrase) for phrase in
            ("graded locality", "irreducible CAR GNS", "arbitrary")))
c.check("haploidity is a restatement rather than a derivation",
        has(row(contract, "GEN3-NOAQFT"), "equivalent to cover-module simplicity"))
c.check("wrong-module warning is retained",
        has(row(contract, "GEN3-NOAQFT"), "selects the triplet"))
c.check("retired pointed-GNS shortcut is absent",
        not any(has(body, "pointed cover-GNS")
                for body in (contract, start, overview, monolith, logical)))
c.check("maintained exposition separates deck count from full T* Kreg",
        has(overview, "three deck modes") and has(overview, "quotient factorisation")
        and has(monolith, "Cover-primitivity gives the unique three-dimensional simple cover carrier")
        and has(monolith, "canonical pushforward makes")
        and has(monolith, "act trivially"))

c.section("P3 -- global form, genuine lines and anomaly scope")
for claim in ("G1-KER", "G2-LINES", "D2-DECKANOM"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
c.check("cover and quotient remain live local-field forms",
        has(row(contract, "G2-LINES"), "product cover")
        and has(row(contract, "G2-LINES"), "faithful quotient"))
c.check("genuine lines and discrete theta remain input",
        has(row(contract, "G2-LINES"), "genuine dyonic lines")
        and has(row(contract, "G2-LINES"), "discrete theta"))
c.check("deck anomaly is conditional on internal gauging",
        has(row(contract, "D2-DECKANOM"), "promoted")
        and has(row(contract, "D2-DECKANOM"), "gauged"))
c.check("uniform charged one-16 is excluded but regular amplifications cancel",
        has(row(contract, "D2-DECKANOM"), "uniformly nonzero")
        and has(row(contract, "D2-DECKANOM"), "every")
        and has(row(contract, "D2-DECKANOM"), "amplification"))
c.check("anomaly cancellation is not used as positive selection",
        has(contract, "anomaly freedom is not selection")
        and not has(monolith, "gauged deck-Z3 anomaly vanishes identically"))
c.check("bare LR swap is not promoted to chiral full-quantum symmetry",
        has(monolith, "is not by itself a symmetry of the chiral matter theory")
        and not has(monolith, "is a symmetry of the full quantum theory"))

c.section("P4 -- maintained surfaces and control ledgers")
for name, body in (("START_HERE", start), ("overview", overview),
                   ("monolith", monolith), ("README", readme),
                   ("Zenodo", zenodo)):
    c.check(f"{name} names Gates 591--593",
            all(has(body, f"Gate {n}") or has(body, f"Gate~{n}")
                or has(body, f"Gates 591--593")
                for n in (591, 592, 593)))
for number in (591, 592, 593, 594):
    c.check(f"detailed ledger contains script {number}",
            bool(ledger_row(ledger, number)))
c.check("script-number index reflects four new entries",
        "| 500-599 | 75 |" in script_ledger
        and "**303 entries total.**" in script_ledger)
c.check("gate index contains 591--594",
        all(re.search(rf"(?m)^\|\s*{n}\s*\|", gate_index)
            for n in (591, 592, 593, 594)))

c.section("P4b -- release-currentness determination")
zip_path = ROOT / "publication" / "monolith" / "metric_bundle_SM_v94.zip"
release_ok = False
release_detail = "archive absent"
try:
    with zipfile.ZipFile(zip_path) as archive:
        names = set(archive.namelist())
        top = "metric_bundle_SM_v94"
        required = {
            f"{top}/notes/PHYSICAL_KREIN_DIRAC_WELLPOSEDNESS_GATE_v94.md",
            f"{top}/notes/OPERATOR_ALGEBRAIC_COVER_PRIMITIVITY_GATE_v94.md",
            f"{top}/notes/GLOBAL_FORM_GENUINE_LINE_ANOMALY_GATE_v94.md",
            f"{top}/notes/FRONTIER_TRIPTYCH_PROPAGATION_GATE_v94.md",
            f"{top}/scripts/591_physical_krein_dirac_wellposedness_gate.py",
            f"{top}/scripts/592_operator_algebraic_cover_primitivity.py",
            f"{top}/scripts/593_global_form_line_anomaly_filter.py",
            f"{top}/scripts/594_frontier_triptych_propagation.py",
        }
        source_name = f"{top}/sm_from_lorentzian_metrics_standalone_clean.tex"
        pdf_name = f"{top}/sm_from_lorentzian_metrics_standalone_clean.pdf"
        release_ok = (required <= names and source_name in names and pdf_name in names
                      and hashlib.sha256(archive.read(source_name)).hexdigest()
                      == sha256(ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex")
                      and hashlib.sha256(archive.read(pdf_name)).hexdigest()
                      == sha256(ROOT / "sm_from_lorentzian_metrics_standalone_clean.pdf"))
        release_detail = f"{len(required & names)}/{len(required)} frontier files; source/PDF hashes checked"
except (OSError, zipfile.BadZipFile, KeyError) as exc:
    release_detail = f"{type(exc).__name__}: {exc}"
c.determine("current archive contains Gates 591--594 and byte-current monolith", release_ok)
c.determine("archive audit detail", release_detail)

if c.failed:
    exit_line = "EXIT CONTRADICTED -- maintained frontier semantics/control surfaces fail"
elif release_ok:
    exit_line = "EXIT PROPAGATED / RELEASE VERIFIED"
else:
    exit_line = "EXIT PROPAGATED / RELEASE REBUILD REQUIRED"
raise SystemExit(c.report(exit_line))
