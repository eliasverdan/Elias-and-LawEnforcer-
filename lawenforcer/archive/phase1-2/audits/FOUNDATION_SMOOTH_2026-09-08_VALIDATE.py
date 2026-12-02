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
docs = sorted(HERE.glob("FOUNDATION_SMOOTH*2026-09-08*.md"))
assert len(docs) == 6
reports = []
links = []
manifest = HERE / "FOUNDATION_SMOOTH_2026-09-08_VALIDATION.json"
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
    link_text = re.sub(r"(?ms)^[ \t]*\\\[\s*\n.*?^[ \t]*\\\][ \t]*$", "",
                       p.read_text(encoding="utf-8"))
    for a, b in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)", link_text):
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

exact = json.loads((HERE / "FOUNDATION_SMOOTH_2026-09-08_RESULT.json").read_text())
assert exact["status"] == "PASS" and exact["passed"] == exact["total"] == 51
assert exact["script_sha256"] == sha(HERE / "FOUNDATION_SMOOTH_2026-09-08_CHECKS.py")
preserved = {}
for filename, prefixes in [
    ("FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json", ("audits", "paper")),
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

build = json.loads((ROOT / "paper/MONOLITH_SMOOTH_BUILD_2026-09-08.json").read_text())
assert build["build_exit"] == 0 and build["pages"] == 468 and build["visual_review_passed"]
assert build["source_sha256"] == sha(ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.tex")
previous_build = json.loads((ROOT / "paper/MONOLITH_NONLINEAR_BUILD_2026-09-08.json").read_text())
assert previous_build["source_sha256"] == sha(
    ROOT / "tmp/foundation_smooth_2026-09-08/before/sm_from_lorentzian_metrics_standalone_clean.tex")
assert build["foundation_pages"] == [29, 31]
assert build["pdf_sha256"] == sha(ROOT / "paper/sm_from_lorentzian_metrics_standalone_clean.pdf")
assert build["pdf_sha256"] == sha(ROOT / "output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf")
status = (ROOT / "canon/PROGRAMME_STATUS_2026-09-07.md").read_text(encoding="utf-8")
assert "Foundation step 7, incorporated" in status and "all seven foundation passes" in status
corrections = (ROOT / "canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md").read_text(encoding="utf-8")
for n in range(60, 65):
    assert f"C{n}-" in corrections
artifacts = docs + sorted(HERE.glob("FOUNDATION_SMOOTH*2026-09-08*.py")) + [
    HERE / "FOUNDATION_SMOOTH_2026-09-08_RESULT.json",
    ROOT / "canon/PROGRAMME_STATUS_2026-09-07.md",
    ROOT / "canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    ROOT / "paper/MONOLITH_SMOOTH_BUILD_2026-09-08.json"]
result = dict(
    status="PASS" if not errors else "FAIL",
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    exact_checks=51,
    check_scope=exact["scope"],
    documents=reports,
    local_links=links,
    errors=errors,
    prior_artifacts_preserved=preserved,
    original_card_preserved=True,
    manuscript=dict(pages=468, foundation_pages=build["foundation_pages"],
                    build_record="paper/MONOLITH_SMOOTH_BUILD_2026-09-08.json",
                    source_pdf_mirror_match=True, visual_review_passed=True),
    independent_reviews=[
        "Root independently checked the Lorentz Hodge identities, equal Cartan norms, factor-four stress, global exactness and zero periods, all S2 variations, positive nonlinear conformal equation, near-reference nonanalytic data and compatible smooth approximation. The primary Einstein-Maxwell Cauchy source was inspected. Substitution before varying the metric-dependent dual ansatz is explicitly excluded.",
        "Root reviewed the complete constructive moving-form proof: corrected time-jet energies, mass and gyroscopic derivative counts, spectral Galerkin weak limit, one-higher time regularity, Borel flat residual, joint V-star elliptic lift and direct finite-seminorm continuity. The constraint reviewer independently checked the Borel/lift/continuity and full source Ward sections; the geometry reviewer checked the ordinary Gauss H1 projection application.",
        "Root, boundary, geometry and constraint reviewers checked the stationary tangent assembly. It uses the actual fixed completed gauge operators, full integrated stationary stress variation, source lifts, zero-mode spectral limit, compatible time-jet recursion and fixed elliptic spatial recovery. Compact initial range conditions and all supercorners are retained.",
        "Root checked the moving Einstein weights, physical-current and messenger derivative constraints, shared flux factors, endpoint source value estimate and base-H to graph-V-star cross-form bound. The harmonic estimate is an auxiliary positive wave estimate, not a positive gravitational action Hessian. The full reduced spatial/mass realization remains an application requirement.",
        "Root inspected rendered source updates and repaired a lone final bibliography entry by shortening internal repository references. The final PDF has no new overfull warning, undefined reference, missing glyph, clipping or overlap on inspected pages. Historical source snapshot and audit hashes are checked separately from mutable current canon files."
    ],
    artifact_sha256={str(p.relative_to(ROOT)): sha(p) for p in artifacts},
    scope="Infinite-dimensional smooth nonanalytic ordinary full-S2 colour/gravity sector with exact constraints and compatible approximation; constructed C-infinity-time augmented H1 form evolution under stated hypotheses; physical-current and mixed-form coupling; full stationary BT and finite-Grassmann continuation. The moving augmented spatial elliptic upgrade, uniform nonlinear graph convergence, quantum construction and geometric/observed action selection remain open.")
manifest.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
print(json.dumps(dict(status=result["status"], exact_checks=51, documents=len(docs),
                     links=len(links), preserved_artifacts=len(preserved),
                     pages=468, errors=errors)))
raise SystemExit(0 if not errors else 1)
