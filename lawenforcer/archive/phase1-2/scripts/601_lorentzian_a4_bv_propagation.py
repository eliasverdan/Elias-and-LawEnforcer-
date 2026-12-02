#!/usr/bin/env python3
"""Gate 601 -- propagate Gates 599--600 and verify the release boundary.

Registered in LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md before this file was
written or executed and before maintained-source propagation or rebuilding.
This certificate checks semantics and release currentness; it does not upgrade
the scientific exits of Gates 599 or 600.
"""
from __future__ import annotations

from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import sys
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE / "tools"))
from gatelib import Cert, norm  # noqa: E402


def read(name: str) -> str:
    return (ROOT / name).read_text(encoding="utf-8", errors="strict")


def sem(value: str) -> str:
    value = re.sub(r"(?m)^\s*>\s?", "", value)
    value = re.sub(
        r"\\(?:emph|textbf|textit|texttt|textsf|operatorname)\{([^{}]*)\}",
        r"\1",
        value,
    )
    value = value.replace("\\,", " ").replace("\\!", "").replace("~", " ")
    return norm(value).casefold()


def has(body: str, phrase: str) -> bool:
    return sem(phrase) in sem(body)


def has_all(body: str, *phrases: str) -> bool:
    return all(has(body, phrase) for phrase in phrases)


def row(body: str, claim_id: str) -> str:
    prefix = f"| `{claim_id}` |"
    return next((line for line in body.splitlines() if line.startswith(prefix)), "")


def ledger_row(body: str, number: int) -> str:
    prefix = f"| {number} |"
    return next((line for line in body.splitlines() if line.startswith(prefix)), "")


def ledger_count(body: str) -> int:
    return len(re.findall(r"(?m)^\|\s*\d{3}\s*\|", body))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def no_c0(path: Path) -> bool:
    return all(byte >= 32 or byte in (9, 10, 13) for byte in path.read_bytes())


def tex_environments_balanced(body: str) -> bool:
    begins = Counter(re.findall(r"\\begin\{([^}]+)\}", body))
    ends = Counter(re.findall(r"\\end\{([^}]+)\}", body))
    return begins == ends


def markdown_math_balanced(body: str) -> bool:
    return (body.count(r"\(") == body.count(r"\)")
            and body.count(r"\[") == body.count(r"\]"))


def pdf_pages(path: Path) -> int:
    if not path.exists():
        return 0
    data = path.read_bytes()
    return len(re.findall(rb"/Type\s*/Page(?!s)\b", data))


def manifest_ok(archive: zipfile.ZipFile, top: str, name: str) -> tuple[bool, int]:
    try:
        raw = archive.read(name).decode("utf-8")
    except (KeyError, UnicodeDecodeError):
        return False, 0
    checked = 0
    for line in raw.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        match = re.match(r"^([0-9a-fA-F]{64})\s+[*]?(.+)$", line)
        if not match:
            return False, checked
        expected, rel = match.groups()
        rel = rel.replace("\\", "/").lstrip("./")
        candidate = rel if rel.startswith(top + "/") else f"{top}/{rel}"
        try:
            payload = archive.read(candidate)
        except KeyError:
            return False, checked
        if hashlib.sha256(payload).hexdigest().casefold() != expected.casefold():
            return False, checked
        checked += 1
    return checked > 0, checked


c = Cert(
    "601",
    "Lorentzian a4 and BV/BRST propagation and release boundary",
    scope=("Maintained semantics and release state for the exact formal a4 "
           "coefficient, direct-Lorentzian obstruction, and common-BV audit."),
)

paths = {
    "contract": "FOUNDATION_CONTRACT_v94.md",
    "start": "../record/START_HERE.md",
    "readme": "../record/README_working_repository.md",
    "zenodo": "ZENODO_DESCRIPTION.md",
    "publication zenodo": "publication/ZENODO_MONOLITH.md",
    "overview": "overview/metric_bundle_overview.tex",
    "overview readme": "overview/README.md",
    "monolith": "sm_from_lorentzian_metrics_standalone_clean.tex",
    "logical": "LOGICAL_CHAIN_v94.md",
    "builder": "scripts/489_build_publication_packages.py",
}
texts = {key: read(value) for key, value in paths.items()}
contract = texts["contract"]
gate599 = read("LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md")
gate600 = read("BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md")
gate601 = read("LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md")
ledger500 = read("ledger/500-599.md")
ledger600 = read("ledger/600-699.md")
script_ledger = read("SCRIPT_NUMBER_LEDGER.md")
gate_index = read("GATE_INDEX.md")
gate_records = json.loads(read("gates.json"))

c.section("P0 -- frozen inputs and certificate integrity")
c.check("Gate 601 registration predates this certificate",
        has_all(gate601, "before the Gate 600 certificate",
                "before any Gate 599--600 result was propagated"))
c.check("Gate 599 final certificate is exact",
        has_all(gate599, "59/59", "12 literature statements", "EXIT L"))
c.check("Gate 600 final certificate is exact",
        has_all(gate600, "96/96", "13", "EXIT O"))
c.check("Gate 600 discloses intermediate probe-only runs",
        has_all(gate600, "93/96", "95/96", "96/96"))
for name in (
    "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md",
    "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md",
    "LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md",
    "scripts/599_lorentzian_dirac_a4_yang_mills.py",
    "scripts/600_bv_brst_lorentzian_supertrace.py",
    "scripts/601_lorentzian_a4_bv_propagation.py",
):
    c.check(f"no forbidden control bytes: {name}", no_c0(ROOT / name))
c.check("Gate 599 Markdown math delimiters balance", markdown_math_balanced(gate599))
c.check("Gate 600 Markdown math delimiters balance", markdown_math_balanced(gate600))
c.check("Gate 601 Markdown math delimiters balance", markdown_math_balanced(gate601))
c.check("overview TeX environments balance", tex_environments_balanced(texts["overview"]))
c.check("monolith TeX environments balance", tex_environments_balanced(texts["monolith"]))

c.section("P1 -- exact formal coefficient without analytic promotion")
for claim in ("S1-SA", "S2-LOCAL", "S3-LOR", "S4-MICRO",
              "S5-BVOPEN", "S6-A4FORMAL", "S7-BVPAIR"):
    c.check(f"contract contains {claim}", bool(row(contract, claim)))
a4formal = row(contract, "S6-A4FORMAL")
micro = row(contract, "S4-MICRO")
c.check("formal coefficient fixes the full spacetime-Dirac convention",
        has_all(a4formal, "full four-component spacetime-Dirac",
                "24\\pi^2", "Gate 270"))
c.check("formal coefficient retains PS indices and moment",
        has_all(a4formal, "(2,2,2)", "\\mathcal M_\\chi", "g_i^{-2}"))
c.check("formal coefficient is not called directly Lorentzian",
        has_all(a4formal, "formal Wick/local identity",
                "not a directly Lorentzian"))
c.check("Weyl, phase, parity-odd and moment scope are explicit",
        has_all(a4formal, "Weyl", "Lorentzian phase", "parity-odd",
                "cutoff-moment"))
c.check("constant-order obstruction is canonicalized",
        has_all(micro, "regular", "O(h^0)", "f(0)\\Pi", "contour"))
c.check("S3-LOR remains OPEN", "| `[OPEN]` |" in row(contract, "S3-LOR"))

formal_surfaces = (
    "start", "readme", "zenodo", "publication zenodo", "overview",
    "monolith", "logical", "builder",
)
for name in formal_surfaces:
    body = texts[name]
    c.check(f"{name} separates formal and direct-Lorentzian results",
            has(body, "Gate 599")
            and (has(body, "formal") or has(body, "Wick/local"))
            and has(body, "direct Lorentzian"))

forbidden_a4 = (
    "Gate 599 proves the Lorentzian a4 F2 theorem",
    "Gate 599 closes the Lorentzian a4 F2 theorem",
    "Gate 599 derives the Lorentzian Yang--Mills spectral action",
)
c.check("no maintained formal-to-Lorentzian upgrade",
        not any(has(body, phrase) for body in texts.values()
                for phrase in forbidden_a4))

c.section("P2 -- BV/BRST survivor and open common calculus")
bvopen = row(contract, "S5-BVOPEN")
bvpair = row(contract, "S7-BVPAIR")
c.check("open BV row names every standard obstruction",
        has_all(bvopen, "nonminimal", "order-zero", "B", "graph domains",
                "contours", "resonance", "Gaussian weights", "eta"))
c.check("conditional doublet row has the exact analytic hypotheses",
        has_all(bvpair, "xi=1", "closed domains", "contour", "cutoff",
                "contracting homotopy", "resolvents", "resonance projector"))
c.check("conditional doublet row retains cohomology/phase and trace firewall",
        has_all(bvpair, "modulo cohomology", "eta phase",
                "not the Gaussian one-loop determinant supertrace",
                "not", "gauge-parameter-independence"))
c.check("S5-BVOPEN remains OPEN", "| `[OPEN]` |" in bvopen)

bv_surfaces = (
    "start", "readme", "zenodo", "publication zenodo", "overview",
    "monolith", "logical", "builder",
)
for name in bv_surfaces:
    body = texts[name]
    c.check(f"{name} retains conditional/local versus common-BV distinction",
            has(body, "Gate 600") and has(body, "conditional")
            and (has(body, "common Gaussian") or has(body, "common BV"))
            and (has(body, "not") or has(body, "open")))

c.check("monolith separates spectral action from BV determinant",
        has_all(texts["monolith"], "fermionic spectral-triple trace",
                "classical bosonic spectral-action", "quantum one-loop BV"))
c.check("monolith names nonminimal xi, B and eta",
        has_all(texts["monolith"], "xi\\ne1", "Nakanishi--Lautrup",
                "mixed-order", "eta phase"))
forbidden_bv = (
    "Gate 600 proves a common BV supertrace",
    "Gate 600 proves gauge-fixing independence",
    "xi=1 therefore gauge-parameter independent",
)
c.check("no maintained conditional-to-common-BV upgrade",
        not any(has(body, phrase) for body in texts.values()
                for phrase in forbidden_bv))

c.section("P3 -- ledgers, generated index, and builder")
c.check("500 ledger has 80 entries including Gate 599",
        ledger_count(ledger500) == 80 and bool(ledger_row(ledger500, 599)))
c.check("600 ledger retains Gates 600--601 after successor entries",
        ledger_count(ledger600) >= 2
        and all(ledger_row(ledger600, number) for number in (600, 601)))
c.check("script-number index links both current parts and total",
        "| 600-699 | 6 |" in script_ledger
        and "| 500-599 | 80 |" in script_ledger
        and "**314 entries total.**" in script_ledger)
c.check("generated Markdown index contains Gates 599--601",
        all(re.search(rf"(?m)^\|\s*{number}\s*\|", gate_index)
            for number in (599, 600, 601)))
record_by_gate = {item.get("gate"): item for item in gate_records
                  if isinstance(item, dict)}
c.check("generated JSON index contains Gates 599--601",
        all(number in record_by_gate for number in (599, 600, 601)))
c.check("Gate 601 generated record has current note size",
        601 in record_by_gate
        and record_by_gate[601].get("bytes")
            == (ROOT / "LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md").stat().st_size)
c.check("builder template retains Gate-601 scope in the current range",
        has(texts["builder"], "Gates 584--605")
        and has_all(texts["builder"], "Gate 599", "direct Lorentzian",
                    "Gate 600", "common Gaussian", "gauge-fixing"))
c.check("builder template preserves both new scope distinctions",
        has_all(texts["builder"], "Gate 599", "direct Lorentzian",
                "Gate 600", "common Gaussian", "gauge-fixing"))
c.check("overview README points to Gates 599--600",
        has_all(texts["overview readme"], "Gate 599", "Gate 600"))

c.section("P4 -- release-currentness determination")
zip_path = ROOT / "publication" / "monolith" / "metric_bundle_SM_v94.zip"
root_tex = ROOT / "sm_from_lorentzian_metrics_standalone_clean.tex"
root_pdf = ROOT / "sm_from_lorentzian_metrics_standalone_clean.pdf"
pub_tex = ROOT / "publication" / "monolith" / root_tex.name
pub_pdf = ROOT / "publication" / "monolith" / root_pdf.name
over_tex = ROOT / "overview" / "metric_bundle_overview.tex"
over_pdf = ROOT / "overview" / "metric_bundle_overview.pdf"

release_ok = False
release_detail = "archive absent"
manifest_detail = "not checked"
try:
    with zipfile.ZipFile(zip_path) as archive:
        names = set(archive.namelist())
        top = "metric_bundle_SM_v94"
        notes = (
            "LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md",
            "BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md",
            "LORENTZIAN_A4_BV_PROPAGATION_GATE_v94.md",
        )
        scripts = (
            "599_lorentzian_dirac_a4_yang_mills.py",
            "600_bv_brst_lorentzian_supertrace.py",
            "601_lorentzian_a4_bv_propagation.py",
        )
        required = ({f"{top}/notes/{name}" for name in notes}
                    | {f"{top}/scripts/{name}" for name in scripts})
        source_name = f"{top}/{root_tex.name}"
        pdf_name = f"{top}/{root_pdf.name}"
        manifest_name = f"{top}/PACKAGE_MANIFEST.sha256"
        manifest_valid, manifest_count = manifest_ok(archive, top, manifest_name)
        manifest_detail = f"{manifest_count} manifest payload hashes verified"
        files_current = (
            required <= names
            and all(path.exists() for path in (root_pdf, pub_tex, pub_pdf, over_pdf))
            and source_name in names and pdf_name in names
            and hashlib.sha256(archive.read(source_name)).hexdigest() == sha256(root_tex)
            and hashlib.sha256(archive.read(pdf_name)).hexdigest() == sha256(root_pdf)
            and sha256(pub_tex) == sha256(root_tex)
            and sha256(pub_pdf) == sha256(root_pdf)
        )
        pdfs_fresh = (root_pdf.stat().st_mtime_ns >= root_tex.stat().st_mtime_ns
                      and over_pdf.stat().st_mtime_ns >= over_tex.stat().st_mtime_ns
                      and pdf_pages(root_pdf) >= 400 and pdf_pages(over_pdf) >= 10)
        metadata_current = (
            has_all(read("publication/README_MONOLITH.md"), "Gates 584--605",
                    "Gate 599", "Gate 600")
            and has_all(read("ZENODO_DESCRIPTION.md"), "PUBLIC ARCHIVE CURRENT",
                        "through Gate 605")
            and has_all(read("publication/ZENODO_MONOLITH.md"),
                        "PUBLIC ARCHIVE CURRENT", "through Gate 605")
            and has_all(read("../record/README_working_repository.md"), "rebuilt through Gate 605")
        )
        release_ok = files_current and pdfs_fresh and manifest_valid and metadata_current
        release_detail = (
            f"{len(required & names)}/{len(required)} Gates 599--601 files; "
            f"monolith pages={pdf_pages(root_pdf)}; overview pages={pdf_pages(over_pdf)}; "
            "live/archive/publication hashes checked"
        )
except (OSError, zipfile.BadZipFile, KeyError, ValueError) as exc:
    release_detail = f"{type(exc).__name__}: {exc}"

c.determine("release archive/currentness", release_ok)
c.determine("release detail", release_detail)
c.determine("manifest detail", manifest_detail)

if c.failed:
    exit_line = "EXIT CONTRADICTED -- maintained semantics/control surfaces fail"
elif release_ok:
    exit_line = "EXIT PROPAGATED / RELEASE VERIFIED"
else:
    exit_line = "EXIT PROPAGATED / RELEASE REBUILD REQUIRED"
raise SystemExit(c.report(exit_line))
