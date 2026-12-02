"""Verify artifacts and exact witnesses; mathematical reviews are recorded separately."""
from pathlib import Path
import datetime, hashlib, json, re

ROOT=Path(__file__).resolve().parents[1]
HERE=ROOT/"audits"
errors=[]
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
docs=sorted(HERE.glob("FOUNDATION_EVOLUTION*2026-09-07*.md"))
report_docs=[]
links=[]
for p in docs:
    text=p.read_text(encoding="utf-8")
    tags=re.findall(r"\\tag\{([^}]+)\}",text)
    if len(tags)!=len(set(tags)):
        errors.append(f"Duplicate equation tag: {p.name}")
    if text.count(r"\[")!=text.count(r"\]"):
        errors.append(f"Unbalanced display math: {p.name}")
    if re.search(r"[\x00-\x08\x0b\x0c\x0e-\x1f]",text):
        errors.append(f"Stray control character: {p.name}")
    if "^{,2}" in text:
        errors.append(f"Stray exponent comma: {p.name}")
    report_docs.append(dict(file=p.name,words=len(text.split()),
                            display_blocks=text.count(r"\["),equation_tags=len(tags)))
    for target in re.findall(r"\]\((?:<([^>]+)>|([^)]+))\)",text):
        t=(target[0] or target[1]).split("#")[0]
        if t.startswith(("http:","https:","mailto:")) or not t:
            continue
        path=Path(t)
        if not path.is_absolute():
            path=p.parent/path
        exists=path.exists()
        links.append(dict(source=p.name,target=t,exists=exists))
        if not exists:
            errors.append(f"Missing local link: {p.name}: {t}")
main_result=json.loads((HERE/"FOUNDATION_EVOLUTION_2026-09-07_RESULT.json").read_text())
assert main_result["status"]=="PASS" and main_result["passed"]==main_result["total"]==26
assert main_result["script_sha256"]==sha(HERE/"FOUNDATION_EVOLUTION_2026-09-07_CHECKS.py")
boson=json.loads((HERE/"FOUNDATION_EVOLUTION_BOSON_2026-09-07_CHECKS.json").read_text())
assert boson["status"]=="PASS" and boson["exact_checks"]==23
assert all(c["passed"] for c in boson["checks"])
assert boson["script_sha256"]==sha(HERE/"FOUNDATION_EVOLUTION_BOSON_2026-09-07_CHECKS.py")
assert boson["note_sha256"]==sha(HERE/"FOUNDATION_EVOLUTION_BOSON_2026-09-07.md")
old=json.loads((HERE/"FOUNDATION_ACTION_2026-09-07_VALIDATION.json").read_text())
preserved={}
for name,digest in old["artifact_sha256"].items():
    if name.startswith("audits"):
        p=ROOT/Path(name)
        preserved[name]=sha(p)==digest
assert all(preserved.values())
assert sha(HERE/"GATE761A_SYNTHETIC_VALIDATION_CARD.json")=="b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65"
build=json.loads((ROOT/"paper/MONOLITH_FOUNDATION_BUILD_2026-09-07.json").read_text())
assert build["build_exit"]==0 and build["pages"]==461
assert build["visual_review_passed"] is True
assert build["source_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.tex")
assert build["pdf_sha256"]==sha(ROOT/"paper/sm_from_lorentzian_metrics_standalone_clean.pdf")
assert build["pdf_sha256"]==sha(ROOT/"output/pdf/sm_from_lorentzian_metrics_standalone_clean.pdf")
current=(ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md").read_text(encoding="utf-8")
assert "Foundation step 4, incorporated" in current
assert "have not yet been incorporated" not in current
artifacts=docs+sorted(HERE.glob("FOUNDATION_EVOLUTION*2026-09-07*.py"))+[
    HERE/"FOUNDATION_EVOLUTION_2026-09-07_RESULT.json",
    HERE/"FOUNDATION_EVOLUTION_BOSON_2026-09-07_CHECKS.json",
    ROOT/"canon/PROGRAMME_STATUS_2026-09-07.md",
    ROOT/"canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md",
    ROOT/"paper/MONOLITH_FOUNDATION_BUILD_2026-09-07.json",
]
result=dict(status="PASS" if not errors else "FAIL",
    generated_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    core_exact_checks=26,independent_boson_exact_checks=23,
    check_scope="Finite rational and exterior-algebra witnesses; neither suite is a PDE existence or QME test.",
    documents=report_docs,local_links=links,errors=errors,
    prior_action_artifacts_preserved=preserved,original_card_preserved=True,
    manuscript=dict(pages=build["pages"],foundation_pages=build["foundation_pages"],
                    build_record="paper/MONOLITH_FOUNDATION_BUILD_2026-09-07.json",
                    source_pdf_mirror_match=True,visual_review_passed=True),
    independent_reviews=[
        "Root and geometry reviewed the fermion two-sided resolvent/maximality proof and bounded compatible jet prolongation.",
        "Root and PQ/boson reviewer checked the invariant real-messenger sector, fixed zero-flux boundary, source trace estimates, normal recovery, compatibility-preserving iteration and Einstein constraints.",
        "Geometry reviewed the finite trace-constrained inverse, normalization connection and continuum weak/strong distinction; the D(H²) tangent-vector qualification was incorporated.",
        "Root and geometry checked the coefficient-force identity; the PQ/boson reviewer checked the synthesis signs, canonical colour/PQ distinction, stationary Schur form and conditional Grassmann scope.",
        "Root visually inspected the revised manuscript synthesis and bibliography after the final build; existing minor overfull warnings are unchanged.",
    ],
    artifact_sha256={str(p.relative_to(ROOT)):sha(p) for p in artifacts},
    scope="Selected action: prescribed smooth spacetime fermion theorem; coupled nonlinear g,b,c/full-real-Q invariant sector; stationary forced bosonic blocks and exact canonical repairs. General interacting gauge/sigma/fermion evolution, strong continuum graded reduction, quantum matching and metric selection remain open.")
(HERE/"FOUNDATION_EVOLUTION_2026-09-07_VALIDATION.json").write_text(
    json.dumps(result,indent=2)+"\n",encoding="utf-8")
print(json.dumps(dict(status=result["status"],core_checks=26,boson_checks=23,
                     documents=len(docs),links=len(links),
                     preserved_action_artifacts=len(preserved),pages=build["pages"],errors=errors)))
raise SystemExit(0 if not errors else 1)
