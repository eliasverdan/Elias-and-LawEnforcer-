"""Artifact integrity and build QA; exact controls do not certify PDE estimates."""
from pathlib import Path
import datetime
import hashlib
import json
import re

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/"audits"
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
errors=[]
docs=sorted(HERE.glob("FOUNDATION_INVERSE*2026-09-08*.md"))
assert len(docs)==6
manifest=HERE/"FOUNDATION_INVERSE_2026-09-08_VALIDATION.json"
reports=[]
links=[]
for p in docs:
    text=p.read_text(encoding="utf-8")
    tags=re.findall(r"\\tag\{([^}]+)\}",text)
    if len(tags)!=len(set(tags)):
        errors.append("Duplicate equation tags: "+p.name)
    if len(re.findall(r"^\s*\\\[\s*$",text,re.M))!=len(re.findall(r"^\s*\\\]\s*$",text,re.M)):
        errors.append("Unbalanced display math: "+p.name)
    if re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]",text):
        errors.append("Control character: "+p.name)
    reports.append(dict(file=p.name,words=len(text.split()),equation_tags=len(tags)))
for p in docs+[ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md",
               ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md"]:
    text=re.sub(r"(?ms)^[ \t]*\\\[\s*\n.*?^[ \t]*\\\][ \t]*$","",p.read_text(encoding="utf-8"))
    for a,b in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)",text):
        target=(a or b).split("#")[0]
        if not target or target.startswith(("https:","http:","mailto:")):continue
        path=Path(target)
        if not path.is_absolute():path=p.parent/path
        exists=path.exists() or path.resolve()==manifest.resolve()
        links.append(dict(source=str(p.relative_to(ROOT)),target=target,exists=exists))
        if not exists:errors.append("Missing local link: "+str(path))

exact=json.loads((HERE/"FOUNDATION_INVERSE_2026-09-08_RESULT.json").read_text())
assert exact["status"]=="PASS_FINITE_CONTROLS_ONLY"
assert exact["summary"]["passed"]==exact["summary"]["grouped_checks"]==48
assert exact["summary"]["expected_negative_detections"]==15
assert exact["checker_sha256"]==sha(HERE/"FOUNDATION_INVERSE_2026-09-08_CHECKS.py")
assert all(sha(HERE/name)==digest for name,digest in exact["input_sha256"].items())
preserved={}
for filename,prefixes in [
    ("FOUNDATION_REGULARITY_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_SMOOTH_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_COUPLED_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_ACTION_2026-09-07_VALIDATION.json",("audits",)),
]:
    old=json.loads((HERE/filename).read_text())
    for name,digest in old["artifact_sha256"].items():
        if name.startswith(prefixes):preserved[name]=sha(ROOT/Path(name))==digest
assert all(preserved.values())
assert sha(HERE/"GATE761A_SYNTHETIC_VALIDATION_CARD.json")==(
    "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65")

build=json.loads((ROOT/"paper/MONOLITH_INVERSE_BUILD_2026-09-08.json").read_text())
assert build["build_exit"]==0 and build["pages"]==474
assert build["foundation_pages"]==[33,36] and build["visual_review_passed"]
assert build["source_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.tex")
assert build["pdf_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.pdf")
assert build["pdf_sha256"]==sha(ROOT/"output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf")
prior_build=json.loads((ROOT/"paper/MONOLITH_REGULARITY_BUILD_2026-09-08.json").read_text())
assert prior_build["source_sha256"]==sha(
    ROOT/"tmp/foundation_inverse_2026-09-08/before/sm_from_lorentzian_metrics_standalone_clean.tex")
status=(ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md").read_text(encoding="utf-8")
assert "Foundation step 9, incorporated" in status and "all nine foundation passes" in status
corrections=(ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md").read_text(encoding="utf-8")
for n in range(70,75):assert f"C{n}-" in corrections
reviewed={
    "FOUNDATION_INVERSE_REDUCTION_2026-09-08.md":"64c838f955699181ba9bf9520412b665e97e26afa9775462922800c57a77aed0",
    "FOUNDATION_INVERSE_TAME_2026-09-08.md":"aa9407a7bcce42e19c80a78f17dd75eb303d64a2dbaad801e8f9b3e6a29bad08",
    "FOUNDATION_INVERSE_ITERATION_2026-09-08.md":"e3056cf72493ab39f3cd32e13f894adc5410478af34da62b35bffe10df5455ff",
}
assert all(sha(HERE/name)==digest for name,digest in reviewed.items())
artifacts=docs+sorted(HERE.glob("FOUNDATION_INVERSE*2026-09-08*.py"))+[
    HERE/"FOUNDATION_INVERSE_2026-09-08_RESULT.json",
    ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md",
    ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    ROOT/"paper/MONOLITH_INVERSE_BUILD_2026-09-08.json"]
result=dict(
    status="PASS" if not errors else "FAIL",
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    exact_checks=48,expected_negative_controls=15,check_scope=exact["scope"],
    documents=reports,local_links=links,errors=errors,
    prior_artifacts_preserved=preserved,original_card_preserved=True,
    manuscript=dict(pages=474,foundation_pages=[33,36],
        build_record="paper/MONOLITH_INVERSE_BUILD_2026-09-08.json",
        source_pdf_mirror_match=True,visual_review_passed=True),
    independent_reviews=[
        "Root and iteration reviewer independently checked the exact complementary Routhian, raw natural/independent-sigma pressure source map, off-shell Schur/chart and harmonic derivatives, and the applicability of the smooth form/elliptic inverse without on-shell equations. Spatial light-cone support for Coulomb coordinates is not inferred from temporal causality.",
        "Root derived the retained finite K0 Noether identity and physical pressure/harmonic recovery. Reduction reviewer checked the finite sign and complete pairing and requested the explicit actual-Phi coordinate gauge convention, now included. Initial finite Gauss, Einstein and all corner constraints remain premises.",
        "Root and independent reviewers checked the time-energy derivative-weight table, finite interpolation tree, full V-star source lift, and total-order elliptic reconstruction, including its first X2 rung and highest H velocity. Stationary source loss two is distinguished from the open moving spatial high-low coefficient estimate.",
        "Root independently verified the all-moment coefficient sequence, signed causal Schwartz kernel, universal Seeley sequence, differentiated-kernel moments and theta-dependent forbidden-value collar. The latter repairs the genuine H0 bound absent from a fixed-width trace lift. The highest-time H0 and half-order natural source terms are retained in the joint scale.",
        "Root and iteration reviewer verified Secchi assumptions 2.1-2.2, definition 2.3, theorem 2.4 and section 3.7 against primary full text. Root accessed the institutional PDF; reviewer used the author's uploaded full text. Full moving tame/F-second-derivative estimates and a controlled short-time threshold remain application obligations, with no unrestricted smooth nonlinear theorem claimed.",
        "Reduction reviewer independently passed the synthesis with the explicit minus Schur sign and temporal-causality clarification. Root inspected the final rendered new and summary pages and checked build warnings, labels, source/PDF hashes and historical artifact preservation."
    ],
    reviewed_companion_sha256=reviewed,
    artifact_sha256={str(p.relative_to(ROOT)):sha(p) for p in artifacts},
    scope="Selected S2 positive reference chart: exact off-shell pressure/harmonic map and smooth zero-past linear inverse, finite-Gauss/physical recovery at a compatible reduced zero, moving time-form tameness, stationary total-order fixed source loss two, all-grade causal/spatial smoothing and a conditional iteration interface. Full moving spatial tameness, nonlinear F-second-derivative bounds, controlled common-time threshold/convergence, geometric action selection, observed matching, total PQ quality and quantum construction remain open.")
manifest.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(dict(status=result["status"],exact_checks=48,negative_controls=15,
    documents=len(docs),links=len(links),preserved_artifacts=len(preserved),pages=474,errors=errors)))
raise SystemExit(0 if not errors else 1)
