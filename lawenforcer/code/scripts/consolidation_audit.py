"""Mechanical consolidation checks. Manual semantic/evidence audit is in the memo."""
from pathlib import Path
import re, json, hashlib
root=Path(".."); P=root/"../archive/papers/reading_A"
main=(P/"main.tex").read_text(encoding="utf-8-sig")
inputs=re.findall(r"\\input\{([^}]+)\}",main)
paths=[P/"main.tex"]+[P/(name+".tex") for name in inputs]
missing=[str(p) for p in paths if not p.exists()]
texts={p.name:p.read_text(encoding="utf-8-sig") for p in paths if p.exists()}
alltext="\n".join(texts.values())
labels=re.findall(r"\\label\{([^}]+)\}",alltext)
dupes=sorted({l for l in labels if labels.count(l)>1})
refs=re.findall(r"\\(?:ref|eqref|autoref|pageref)\{([^}]+)\}",alltext)
badrefs=sorted(set(refs)-set(labels))
bibs=re.findall(r"\\bibitem(?:\[[^\]]*\])?\{([^}]+)\}",alltext)
cites=[k for group in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}",alltext) for k in group.split(",")]
badcites=sorted(set(cites)-set(bibs))
formal=re.findall(r"\\begin\{(?:proposition|theorem|corollary|lemma)\}(?:\[[\s\S]*?\])?\\label\{([^}]+)\}",alltext)
memo=(root/"PROMOTION_MEMO_2026-09-18.md").read_text(encoding="utf-8-sig")
unclassified=[x for x in formal if "| "+x+" |" not in memo]
shared=all(r"\InputInventory" in texts[p] for p in ["sec1_intro.tex","sec3_triple.tex","sec8_status.tex"])
abstract=main.split(r"\begin{abstract}")[1].split(r"\end{abstract}")[0]
categories=["almost-commutative framework","framed\nobserver","Chamseddine--Connes form","number of families","Yukawa","cutoff moments","two of the three vacuum choices","Euclidean spectral action"]
# Inventory in the abstract uses the same literal paragraph as the shared macro.
inv=main.split(r"\newcommand{\InputInventory}{",1)[1].split("\n\n"+r"\newcommand{\gF}",1)[0]
inv=inv.rsplit("}",1)[0]
same_inventory=shared and inv in abstract
print("P1 inputs =",len(inputs),"missing =",missing,"duplicate labels =",dupes,"unresolved references =",badrefs,"unresolved citations =",badcites)
print("P2 shared inventory identical in abstract and all three source sections =",same_inventory)
print("P3 manual appendix evidence entries =",sum("| A."+str(i)+":" in memo for i in range(10,18)))
print("P4 manual full-source semantic review = documented in promotion memo; no automatic theorem verifier claimed")
print("P6 formal statements =",len(formal),"unclassified =",unclassified)
print("FORMAL LABELS",formal)
print("INFORMATIVE unreferenced formal labels =",sorted(set(formal)-set(refs)))
out=dict(missing_inputs=missing,duplicate_labels=dupes,unresolved_references=badrefs,unresolved_citations=badcites,identical_inventory=same_inventory,formal_statement_count=len(formal),unclassified=unclassified)
log=(P/"main.log").read_text(errors="replace")
errs=re.findall(r"^!.*",log,re.M); undef=[line for line in log.splitlines() if "undefined" in line.lower()]
over=[line for line in log.splitlines() if "Overfull" in line]
print("P5 final log errors =",len(errs),"undefined lines =",len(undef),"overfull boxes =",len(over))
for line in errs+undef+over: print(line)
pdf=P/"main.pdf"; delivered=root/"finite_geometry_reading_A_draft.pdf"
match=pdf.exists() and delivered.exists() and hashlib.sha256(pdf.read_bytes()).digest()==hashlib.sha256(delivered.read_bytes()).digest()
print("P5 delivered PDF equals main.pdf =",match)
out.update(tex_error_count=len(errs),undefined_count=len(undef),overfull_count=len(over),pdf_matches=match)
(root/"results/consolidation_audit_numbers.json").write_text(json.dumps(out,indent=2))
# Output source hashes, preserving evidence locations without touching them.
(root/"results/consolidated_source_hashes.json").write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.exists()},indent=2))
assert not(missing or dupes or badrefs or badcites or unclassified or errs or undef)
assert same_inventory and match

