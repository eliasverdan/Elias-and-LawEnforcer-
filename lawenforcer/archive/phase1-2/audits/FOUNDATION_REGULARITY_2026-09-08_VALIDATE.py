"""Artifact validation; finite controls are separate from the written PDE proofs."""
from pathlib import Path
import datetime
import hashlib
import json
import re

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/"audits"
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
errors=[]
docs=sorted(HERE.glob("FOUNDATION_REGULARITY*2026-09-08*.md"))
assert len(docs)==6
manifest=HERE/"FOUNDATION_REGULARITY_2026-09-08_VALIDATION.json"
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

exact=json.loads((HERE/"FOUNDATION_REGULARITY_2026-09-08_RESULT.json").read_text())
assert exact["status"]=="PASS" and exact["passed"]==exact["total"]==87
assert exact["expected_negative_controls"]==8
assert exact["script_sha256"]==sha(HERE/"FOUNDATION_REGULARITY_2026-09-08_CHECKS.py")
preserved={}
for filename,prefixes in [
    ("FOUNDATION_SMOOTH_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_NONLINEAR_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_COUPLED_2026-09-08_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json",("audits","paper")),
    ("FOUNDATION_ACTION_2026-09-07_VALIDATION.json",("audits",)),
]:
    old=json.loads((HERE/filename).read_text())
    for name,digest in old["artifact_sha256"].items():
        if name.startswith(prefixes):
            preserved[name]=sha(ROOT/Path(name))==digest
assert all(preserved.values())
assert sha(HERE/"GATE761A_SYNTHETIC_VALIDATION_CARD.json")==(
    "b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65")

build=json.loads((ROOT/"paper/MONOLITH_REGULARITY_BUILD_2026-09-08.json").read_text())
assert build["build_exit"]==0 and build["pages"]==470
assert build["foundation_pages"]==[31,33] and build["visual_review_passed"]
assert build["source_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.tex")
assert build["pdf_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.pdf")
assert build["pdf_sha256"]==sha(ROOT/"output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf")
prior_build=json.loads((ROOT/"paper/MONOLITH_SMOOTH_BUILD_2026-09-08.json").read_text())
assert prior_build["source_sha256"]==sha(
    ROOT/"tmp/foundation_regularity_2026-09-08/before/sm_from_lorentzian_metrics_standalone_clean.tex")
status=(ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md").read_text(encoding="utf-8")
assert "Foundation step 8, incorporated" in status and "all eight foundation passes" in status
corrections=(ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md").read_text(encoding="utf-8")
for n in range(65,70):assert f"C{n}-" in corrections
reviewed={
    "FOUNDATION_REGULARITY_ELLIPTIC_2026-09-08.md":"d48bb62f9547cbe6852cca2fcb749fe892ba0da0e0d81050e1ab137a673cd621",
    "FOUNDATION_REGULARITY_TANGENT_2026-09-08.md":"c12f74c83c8e5fea6bf3b3dee030c012d309f07d30fb5fc55063d01d5fe6220e",
    "FOUNDATION_REGULARITY_COMPATIBILITY_2026-09-08.md":"90dfffd92761e81ae475e7ce575a6caca65de9693b9fa75264261e5a101d54ac",
}
assert all(sha(HERE/name)==digest for name,digest in reviewed.items())
artifacts=docs+sorted(HERE.glob("FOUNDATION_REGULARITY*2026-09-08*.py"))+[
    HERE/"FOUNDATION_REGULARITY_2026-09-08_RESULT.json",
    ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md",
    ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    ROOT/"paper/MONOLITH_REGULARITY_BUILD_2026-09-08.json"]
result=dict(
    status="PASS" if not errors else "FAIL",
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    exact_checks=87,expected_negative_controls=8,check_scope=exact["scope"],
    documents=reports,local_links=links,errors=errors,
    prior_artifacts_preserved=preserved,original_card_preserved=True,
    manuscript=dict(pages=470,foundation_pages=[31,33],
        build_record="paper/MONOLITH_REGULARITY_BUILD_2026-09-08.json",
        source_pdf_mirror_match=True,visual_review_passed=True),
    independent_reviews=[
        "Root independently derived the cross-projected reduced-mass inverse and checked its weak-domain and actual essential-row preservation. Geometry supplied all-order ordinary Robin/relative maps. The public stdlib checker verifies the finite identities and their parameter derivatives.",
        "Root, geometry and compatibility reviewers checked the local pressure/stiffness-auxiliary saddle, temporal/stiffness sign distinction, decaying absolute and relative Stokes modes, half-derivative sigma coupling table, Fredholm reference inverse and weak-to-strong identification. The final affine divergence data norm and mixed spacetime coefficient norms are explicit.",
        "Root and compatibility independently checked the two-level spatial/time bootstrap, including time-differentiated natural rows. Review corrected the shift source split: the reduced cross is first order while its quadratic Schur stiffness remains second order. Final moving BT is on an admitted on-shell body with full source, initial and finite-complement constraints.",
        "Root and elliptic reviewer checked the finite boundary lifts and corrected spatial/causal smoothing. Root and compatibility reviewer separately derived the off-shell Noether and chart-Hessian residual identities. Fixed Borel existence is separated from the unavailable continuous linear unrestricted-jet section. No fixed-loss off-shell inverse or general nonlinear convergence is inferred.",
        "Root inspected all rendered contact sheets and the new pages individually, including the final revised earlier scope paragraphs. The final monolith has 470 pages, section 3.12 on pages 31-33, retained prior labels and the same eight pre-existing overfull warnings. Source, delivery PDF and build-record hashes are checked; historical manifests are preserved."
    ],
    reviewed_companion_sha256=reviewed,
    artifact_sha256={str(p.relative_to(ROOT)):sha(p) for p in artifacts},
    scope="Ordinary augmented moving elliptic regularity, all-order complementary Gauss and reduced-mass maps, coupled smooth on-shell BT and fixed finite-Grassmann continuation in the stated positive principal chart; finite compatible smoothing and off-shell identity repairs. A complete fixed-loss off-shell inverse and common-time nonlinear convergence, geometric action selection, observed matching, total PQ quality and quantum construction remain open.")
manifest.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(dict(status=result["status"],exact_checks=87,documents=len(docs),
    links=len(links),preserved_artifacts=len(preserved),pages=470,errors=errors)))
raise SystemExit(0 if not errors else 1)
