"""Artifact validation; finite identity checks do not certify the PDE proofs."""
from pathlib import Path
import datetime
import hashlib
import json
import re

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "audits"
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
errors = []
docs = sorted(HERE.glob("FOUNDATION_NONLINEAR*2026-09-08*.md"))
assert len(docs) == 6
reports = []
links = []
manifest = HERE / "FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json"
for p in docs:
    text = p.read_text(encoding="utf-8")
    tags = re.findall(r"\\tag\{([^}]+)\}", text)
    if len(tags) != len(set(tags)):
        errors.append("Duplicate tags: " + p.name)
    # Count delimiters, excluding TeX row spacing such as \\[2mm].
    if len(re.findall(r"^\s*\\\[\s*$", text, re.M)) != len(
            re.findall(r"^\s*\\\]\s*$", text, re.M)):
        errors.append("Unbalanced math: " + p.name)
    if re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]", text):
        errors.append("Control character: " + p.name)
    reports.append(dict(file=p.name, words=len(text.split()), equation_tags=len(tags)))
for p in docs + [ROOT / "canon/PROGRAMME_STATUS_2026-09-07.md",
                 ROOT / "canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md"]:
    for a, b in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)", p.read_text(encoding="utf-8")):
        target = (a or b).split("#")[0]
        if not target or target.startswith(("http:", "https:", "mailto:")):
            continue
        path = Path(target)
        if not path.is_absolute():
            path = p.parent / path
        # This manifest is created by the present successful run.
        exists = path.exists() or path.resolve() == manifest.resolve()
        links.append(dict(source=str(p.relative_to(ROOT)), target=target, exists=exists))
        if not exists:
            errors.append("Missing local link: " + str(path))

exact = json.loads((HERE / "FOUNDATION_NONLINEAR_2026-09-08_RESULT.json").read_text())
assert exact["status"] == "PASS" and exact["passed"] == exact["total"] == 41
assert exact["script_sha256"] == sha(HERE / "FOUNDATION_NONLINEAR_2026-09-08_CHECKS.py")
preserved = {}
for filename, prefixes in [
    ("FOUNDATION_COUPLED_2026-09-08_VALIDATION.json", ("audits", "paper")),
    ("FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json", ("audits", "paper")),
    ("FOUNDATION_ACTION_2026-09-07_VALIDATION.json", ("audits",)),
]:
    old = json.loads((HERE / filename).read_text())
    for name, digest in old["artifact_sha256"].items():
        if name.startswith(prefixes):
            preserved[name] = sha(ROOT / Path(name)) == digest
assert all(preserved.values())
assert sha(HERE / "GATE761A_SYNTHETIC_VALIDATION_CARD.json") == (
    "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65")

build = json.loads((ROOT / "paper/MONOLITH_NONLINEAR_BUILD_2026-09-08.json").read_text())
assert build["build_exit"] == 0 and build["pages"] == 466 and build["visual_review_passed"]
assert build["source_sha256"] == sha(ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex")
assert build["pdf_sha256"] == sha(ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.pdf")
assert build["pdf_sha256"] == sha(ROOT / "output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf")
status = (ROOT / "canon/PROGRAMME_STATUS_2026-09-07.md").read_text(encoding="utf-8")
assert "Foundation step 6, incorporated" in status and "all six foundation passes" in status
corrections = (ROOT / "canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md").read_text(encoding="utf-8")
for n in range(55, 60):
    assert f"C{n}-" in corrections
artifacts = docs + sorted(HERE.glob("FOUNDATION_NONLINEAR*2026-09-08*.py")) + [
    HERE / "FOUNDATION_NONLINEAR_2026-09-08_RESULT.json",
    ROOT / "canon/PROGRAMME_STATUS_2026-09-07.md",
    ROOT / "canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    ROOT / "paper/MONOLITH_NONLINEAR_BUILD_2026-09-08.json"]
result = dict(
    status="PASS" if not errors else "FAIL",
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    exact_checks=41,
    check_scope=exact["scope"],
    documents=reports,
    local_links=links,
    errors=errors,
    prior_artifacts_preserved=preserved,
    original_card_preserved=True,
    manuscript=dict(pages=466, foundation_pages=build["foundation_pages"],
                    build_record="paper/MONOLITH_NONLINEAR_BUILD_2026-09-08.json",
                    source_pdf_mirror_match=True, visual_review_passed=True),
    independent_reviews=[
        "Root, fermion/geometry reviewer and constraint reviewer checked the analytic construction: single analytic-width loss, bounded actual endpoint evaluation, holomorphic interval/Wilson maps, finite nilpotent operator inverse, all-order corner identity theorem and full coupled subsidiaries. The scope is the selected leading two-derivative action, not literal fourth-order curvature dynamics or smooth Sobolev existence.",
        "Root and constraint reviewer checked the moving-domain forced fermion identity and affine maximal-domain lift, source/complement jets, finite-odd triangularity and the separate common bosonic forced tangent hypothesis. The fermion stress alone is not conserved on an arbitrary evolving body.",
        "Root checked nonlinear Gauss complement inversion, stabilizer compatibility, the seven-coefficient nonlinear Einstein constraint formula, magnetic cocharacter/flux normalization, balanced Cartan character cancellation, the actual scalar/PQ/sigma/messenger equations and Bianchi-I constraint propagation.",
        "Root reviewed transported current cancellation, the unitary/Lorenz boundary-count obstruction and form-domain counterexample, the actual augmented Coulomb/Robin slice and the distinction between the positive Gauss operator and cross temporal reconstruction. The comparison is scoped to already smooth solutions with specified coefficient bounds, sectors and sources; compatible approximation and the source-dependent bosonic tangent construction remain open.",
        "The fermion/geometry reviewer independently checked the final boundary note: slice-map Sobolev spaces, conversion of transported curvature back to the two original slice representatives, lower frame-curvature products, positive Gauss versus cross temporal operator, and explicit PQ/identically-prescribed-coefficient restrictions. No material defect was found within the conditional smooth-solution comparison scope; it does not establish BT or a free Einstein/scalar comparison.",
        "Root inspected all rendered contact sheets and individual new manuscript pages 27-29. No new overfull warning, clipping, overlap, undefined reference or missing glyph was found. Historical audit hashes and the original validation card are checked independently of mutable current canon files."
    ],
    artifact_sha256={str(p.relative_to(ROOT)): sha(p) for p in artifacts},
    scope="Analytic local existence for the complete selected two-derivative classical action on admitted all-order-compatible analytic data, including fixed finite Grassmann coefficients; smooth forced fermions; transported gauge comparison/local slice; nonlinear constraints; ordinary balanced colour-flux/gravity solutions. General smooth body and common forced tangent evolution, literal higher-curvature completion, quantum construction and geometric/observed action selection remain open.")
manifest.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(dict(status=result["status"], exact_checks=41, documents=len(docs),
                     links=len(links), preserved_artifacts=len(preserved),
                     pages=466, errors=errors)))
raise SystemExit(0 if not errors else 1)
