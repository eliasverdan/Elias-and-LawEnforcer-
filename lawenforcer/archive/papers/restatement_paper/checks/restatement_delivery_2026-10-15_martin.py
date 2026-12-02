"""Post-build QA for the 15 October 2026 edit of the restatement: Martin 1992 cited for the order-parameter rule.

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of a73a233 with the two edits that
    checks/martin_citation_2026-10-15_apply.py declares, and nothing else, and that the apply manifest matches;
  - the content of the edit (the sentence after prop:spinps-fields, cited once, and the bibitem Martin1992);
  - that the check rows are still exactly A1-A30;
  - that the source exists: the 14 Oct survey's reading of Martin (C_uv_k2prime.txt, sec. C2) and the K2 screen note's
    addendum of 15 Oct;
  - that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the edit.

The W_B QA (restatement_delivery_2026-10-14_wb.py) pins restatement.tex to 643f72e plus its seven edits; a73a233 is
that text, and this edit adds two on top, so the W_B QA's K7 no longer applies to the current text. This script
replaces it for the current text.

Run from restatement_paper/checks/ after the build:
    python restatement_delivery_2026-10-15_martin.py
"""
import hashlib
import importlib.util
import json
import pathlib
import re
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BEFORE = RS / "before_2026-10-07"
SR = ROOT / "../../code"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha(path):
    return sha_bytes(path.read_bytes())


flat = lambda s: " ".join(s.split())

log = (RS / "restatement.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines() if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("K1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = int(re.search(r"Output written on restatement\.pdf \((\d+) pages", log).group(1))
check("K2 the page count is 40 (40 before the edit)", pages == 40, f"{pages} pages")

tex = (RS / "restatement.tex").read_text(encoding="utf-8")
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("K3 labels are unique", len(labels) == len(set(labels)), f"{len(labels)} labels")
check("K4 every reference has a label", refs <= set(labels), f"missing {sorted(refs - set(labels))}")
body = tex.split(r"\begin{thebibliography}")[0]
cite_groups = re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", body)
cites = {c.strip() for g in cite_groups for c in g.split(",")}
bib = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
check("K5 every citation has a bibitem", cites <= bib, f"missing {sorted(cites - bib)}")
check("K6 every bibitem is cited", bib <= cites, f"uncited {sorted(bib - cites)}")

# K7: a73a233 text + the declared edits == the working file
spec = importlib.util.spec_from_file_location("apply_martin", HERE / "martin_citation_2026-10-15_apply.py")
apply_martin = importlib.util.module_from_spec(spec)
spec.loader.exec_module(apply_martin)
BASE_COMMIT = "a73a233"   # the commit whose restatement.tex the edit was applied to
base = subprocess.run(["git", "show", f"{BASE_COMMIT}:restatement_paper/restatement.tex"], cwd=ROOT,
                      capture_output=True, check=True).stdout
man = json.loads((HERE / "martin_citation_2026-10-15_manifest.json").read_text(encoding="utf-8"))
problems = []
if sha_bytes(base) != man["before_sha256"]:
    problems.append("the base text differs from the manifest's before hash")
text = base.decode("utf-8")
for (name, old, new), rec in zip(apply_martin.EDITS, man["edits"]):
    if rec["edit"] != name or sha_bytes(old.encode()) != rec["old_sha"] or sha_bytes(new.encode()) != rec["new_sha"]:
        problems.append(f"{name}: differs from the manifest")
    if text.count(old) != 1:
        problems.append(f"{name}: anchor not unique in the base text")
    text = text.replace(old, new)
if text != tex or sha_bytes(tex.encode("utf-8")) != man["after_sha256"]:
    problems.append("restatement.tex is not the base text with exactly the declared edits")
check("K7 restatement.tex = a73a233 + the two declared edits, nothing else; the manifest matches",
      not problems and len(apply_martin.EDITS) == 2 and len(man["edits"]) == 2, f"problems {problems}")

# K8: content of the edit
start = tex.index(r"\label{prop:spinps-fields}")
stop = tex.index(r"\label{cor:spinps-strings}")
para = flat(tex[start:stop])
bibm = flat([ln for ln in tex.split("\n") if ln.startswith(r"\bibitem{Martin1992}")][0])
n_martin = sum(1 for g in cite_groups for c in g.split(",") if c.strip() == "Martin1992")
content = {
    "sentence after prop:spinps-fields, before the corollary": (
        "For the order parameters the rule is the criterion of \\cite{Martin1992} for gauged \\(R\\)-parity in "
        "Pati--Salam form" in para
        and "has even \\(\\SU(4)\\) quadrality" in para
        and "follows from the global form of the fermions rather than being imposed" in para),
    "Martin cited exactly once": n_martin == 1,
    "bibitem: author, title, journal, arXiv": (
        "S.~P.~Martin" in bibm and "Some simple criteria for gauged \\(R\\)-parity" in bibm
        and "Phys.\\ Rev.\\ D 46 (1992) R2769" in bibm and "arXiv:hep-ph/9207218" in bibm),
}
check("K8 the edit is in place", all(content.values()), f"failing {[k for k, v in content.items() if not v]}")

# K9: check rows unchanged
appx = tex[tex.index(r"\section{Sources and numerical checks}"):tex.index(r"\begin{thebibliography}")]
rows = set(int(n) for n in re.findall(r"\nA([0-9]+) &", appx))
check("K9 the check rows are still exactly A1-A30", rows == set(range(1, 31)), f"{len(rows)} rows")

# K10: the source
survey = (SR / "notes/gauge_bundle_mechanisms_2026-10-14/working/C_uv_k2prime.txt").read_text(encoding="utf-8")
k2note = (SR / "notes/k2_uv_screen_2026-10-11/NOTE.md").read_text(encoding="utf-8")
srcs = {
    "survey C read Martin in full, with the PS criterion": (
        "Martin, PRD 46 (1992) R2769 [L FULL]" in survey and "even SU(4)_PS quadrality" in survey),
    "K2 screen note addendum of 15 Oct": (
        "## Addendum (15 Oct): G2 is prior art (Martin 1992), and what K2′ adds" in k2note
        and "martin_citation_2026-10-15_apply.py" in k2note),
}
check("K10 the source exists: the survey's full reading of Martin and the screen note's addendum", all(srcs.values()),
      f"failing {[k for k, v in srcs.items() if not v]}")

rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
check("K11 the snapshot before_2026-10-07/ is intact", not bad_snap, f"changed {bad_snap}")

readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start_here = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
book = {
    "README section": ("## Edit of 15 October 2026 (40 pp): Martin 1992 cited for the order-parameter rule" in readme
                       and "martin_citation_2026-10-15_apply.py" in readme),
    "PAPERS row": ("Martin's 1992 criterion for gauged R-parity, now cited" in papers
                   and "martin_citation_2026-10-15_apply.py" in papers and "yes (15 Oct)" in papers),
    "START_HERE entry": "martin_citation_2026-10-15_apply.py" in start_here,
}
check("K12 README, PAPERS and START_HERE record the edit", all(book.values()),
      f"failing {[k for k, v in book.items() if not v]}")

out = {"revision": "2026-10-15: Martin 1992 cited for the order-parameter rule", "pages": pages,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "apply_manifest_sha256": sha(HERE / "martin_citation_2026-10-15_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-15_martin_manifest.json").write_bytes(json.dumps(out, indent=1).encode("utf-8"))
print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed")
