"""Artifact checks only. Mathematical scope and independent reviews are explicit."""
from pathlib import Path
import datetime,hashlib,json,re
ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/"audits"
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
errors=[]
docs=sorted(HERE.glob("FOUNDATION_COUPLED*2026-09-08*.md"))
reports=[]
links=[]
assert len(docs)==5
for p in docs:
    text=p.read_text(encoding="utf-8")
    tags=re.findall(r"\\tag\{([^}]+)\}",text)
    if len(tags)!=len(set(tags)):
        errors.append("Duplicate tags: "+p.name)
    if text.count(r"\[")!=text.count(r"\]"):
        errors.append("Unbalanced math: "+p.name)
    if re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]",text):
        errors.append("Control character: "+p.name)
    reports.append(dict(file=p.name,words=len(text.split()),equation_tags=len(tags)))
for p in docs+[ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md",
               ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md"]:
    for a,b in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)",p.read_text(encoding="utf-8")):
        target=(a or b).split("#")[0]
        if not target or target.startswith(("http:","https:","mailto:")):
            continue
        path=Path(target)
        if not path.is_absolute():
            path=p.parent/path
        exists=path.exists()
        links.append(dict(source=str(p.relative_to(ROOT)),target=target,exists=exists))
        if not exists:
            errors.append("Missing local link: "+str(path))
exact=json.loads((HERE/"FOUNDATION_COUPLED_2026-09-08_RESULT.json").read_text())
assert exact["status"]=="PASS" and exact["passed"]==exact["total"]==42
assert exact["script_sha256"]==sha(HERE/"FOUNDATION_COUPLED_2026-09-08_CHECKS.py")
old=json.loads((HERE/"FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json").read_text())
preserved={}
for name,digest in old["artifact_sha256"].items():
    if name.startswith(("audits","paper")):
        preserved[name]=sha(ROOT/Path(name))==digest
assert all(preserved.values())
older=json.loads((HERE/"FOUNDATION_ACTION_2026-09-07_VALIDATION.json").read_text())
for name,digest in older["artifact_sha256"].items():
    if name.startswith("audits"):
        preserved[name]=sha(ROOT/Path(name))==digest
assert all(preserved.values())
assert sha(HERE/"GATE761A_SYNTHETIC_VALIDATION_CARD.json")=="b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
build=json.loads((ROOT/"paper/MONOLITH_COUPLED_BUILD_2026-09-08.json").read_text())
assert build["build_exit"]==0 and build["pages"]==463 and build["visual_review_passed"]
assert build["source_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.tex")
assert build["pdf_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.pdf")
assert build["pdf_sha256"]==sha(ROOT/"output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf")
status=(ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md").read_text(encoding="utf-8")
assert "Foundation step 5, incorporated" in status and "all five foundation passes" in status
corrections=(ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md").read_text(encoding="utf-8")
for n in range(50,55):
    assert f"C{n}-" in corrections
artifacts=docs+sorted(HERE.glob("FOUNDATION_COUPLED*2026-09-08*.py"))+[
    HERE/"FOUNDATION_COUPLED_2026-09-08_RESULT.json",
    ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md",
    ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    ROOT/"paper/MONOLITH_COUPLED_BUILD_2026-09-08.json"]
result=dict(
    status="PASS" if not errors else "FAIL",
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    exact_checks=42,
    check_scope=exact["scope"],
    documents=reports,local_links=links,errors=errors,
    prior_artifacts_preserved=preserved,original_card_preserved=True,
    manuscript=dict(pages=463,foundation_pages=build["foundation_pages"],
                    build_record="paper/MONOLITH_COUPLED_BUILD_2026-09-08.json",
                    source_pdf_mirror_match=True,visual_review_passed=True),
    independent_reviews=[
        "Root and spin/gravity reviewer checked the sigma current-map parallelism, canonical/Levi-Civita distinction, collar signs, time-curvature trace order, exact energy cancellation and Gauss/Bianchi normal recovery. The smooth-solution a priori estimate is not promoted to nonlinear existence.",
        "Root, boundary reviewer and spin/gravity reviewer checked the charged same-mass massive-dispersion gap, true Grassmann adjoint/difference harmonics, weak endpoint resolvents, Ward subsidiary equations and fully stationary integrated bosonic stress needed for the exact two-generator solution.",
        "Root and constraint reviewer checked the Jordan trace/Ricci identities, four-dimensional Einstein conformal exponents, boundary kinetic/Green scaling and affine jet trace. The source-map derivative was retained explicitly in the synthesis and monolith.",
        "Root reviewed the stationary forced fermion lift and smooth-domain induction, conditional higher-Grassmann hierarchy, finite causal source-space inverse and the separate gauge-independence obligation.",
        "Constraint and spin/gravity agents reviewed the final synthesis sections within their remits. The time-dependent nilpotent solution is correctly described as having a stationary body; rest-state helicity wording was corrected.",
        "Root reviewed the final rendered manuscript synthesis, revised layer table and bibliography. No new overfull warning or visible clipping was found. Artifact validation found and repaired one escaped fraction control character in the new boundary note before final validation."
    ],
    artifact_sha256={str(p.relative_to(ROOT)):sha(p) for p in artifacts},
    scope="One selected action: exact stationary-body two-generator classical Grassmann solutions; smooth-solution gauge/sigma a priori estimate; Ricci and Einstein-spinor normalization identities; actual compact constraint inverses and stationary smooth forced response. General real-body coupled boundary iteration, full boundary Ward/ghost quotient, quantum regulator/matching and geometric action selection remain open.")
(HERE/"FOUNDATION_COUPLED_2026-09-08_VALIDATION.json").write_text(
    json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(dict(status=result["status"],exact_checks=42,documents=len(docs),
                     links=len(links),preserved_artifacts=len(preserved),pages=463,errors=errors)))
raise SystemExit(0 if not errors else 1)
