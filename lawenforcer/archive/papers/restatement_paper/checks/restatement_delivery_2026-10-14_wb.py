"""Post-build QA for the 14 October 2026 edit of the restatement: the holonomy sector of W_B is a declared alternative.

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of 643f72e with the seven edits that
    checks/wb_sector_2026-10-14_apply.py declares, and nothing else, and that the apply manifest matches;
  - the content of the edit (the sentence after prop:chargebit, Remark rem:principles, the Conclusion, row A25, the
    bibliography entry Completions) and that the old "undecided" wording is gone;
  - that the check rows are still exactly A1-A30;
  - that Test S-nu exists with the frozen prefix and the verdict the edit relies on, and its referee record;
  - that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the edit.

The observers QA (restatement_delivery_2026-10-12_observers.py) pins restatement.tex to ff5f001 plus its three edits;
643f72e is that text, and this edit adds seven on top, so the observers QA's K7 no longer applies to the current text.
This script replaces it for the current text.

Run from restatement_paper/checks/ after the build:
    python restatement_delivery_2026-10-14_wb.py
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
cites = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", body) for c in g.split(",")}
bib = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
check("K5 every citation has a bibitem", cites <= bib, f"missing {sorted(cites - bib)}")
check("K6 every bibitem is cited", bib <= cites, f"uncited {sorted(bib - cites)}")

# K7: 643f72e text + the declared edits == the working file
spec = importlib.util.spec_from_file_location("apply_wb", HERE / "wb_sector_2026-10-14_apply.py")
apply_wb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(apply_wb)
BASE_COMMIT = "643f72e"   # the commit whose restatement.tex the edit was applied to
base = subprocess.run(["git", "show", f"{BASE_COMMIT}:restatement_paper/restatement.tex"], cwd=ROOT,
                      capture_output=True, check=True).stdout
man = json.loads((HERE / "wb_sector_2026-10-14_manifest.json").read_text(encoding="utf-8"))
problems = []
if sha_bytes(base) != man["before_sha256"]:
    problems.append("the base text differs from the manifest's before hash")
text = base.decode("utf-8")
for (name, old, new), rec in zip(apply_wb.EDITS, man["edits"]):
    if rec["edit"] != name or sha_bytes(old.encode()) != rec["old_sha"] or sha_bytes(new.encode()) != rec["new_sha"]:
        problems.append(f"{name}: differs from the manifest")
    if text.count(old) != 1:
        problems.append(f"{name}: anchor not unique in the base text")
    text = text.replace(old, new)
if text != tex or sha_bytes(tex.encode("utf-8")) != man["after_sha256"]:
    problems.append("restatement.tex is not the base text with exactly the declared edits")
check("K7 restatement.tex = 643f72e + the seven declared edits, nothing else; the manifest matches",
      not problems and len(apply_wb.EDITS) == 7 and len(man["edits"]) == 7, f"problems {problems}")

# K8: content of the edit
ft = flat(tex)
remp = flat(tex[tex.index(r"\label{rem:principles}"):tex.index(r"\end{remark}", tex.index(r"\label{rem:principles}"))])
concl = flat(tex[tex.index(r"\section{Conclusion"):tex.index(r"\appendix") if r"\appendix" in tex else len(tex)])
appx = tex[tex.index(r"\section{Sources and numerical checks}"):tex.index(r"\begin{thebibliography}")]
a25 = flat([ln for ln in appx.split("\n") if ln.startswith("A25 &")][0])
bibc = flat([ln for ln in tex.split("\n") if ln.startswith(r"\bibitem{Completions}")][0])
content = {
    "after prop:chargebit: a declared alternative": "its holonomy sector is a declared alternative (Remark~\\ref{rem:principles})" in ft,
    "rem:principles: outcome list": "selecting against it, a declared alternative, or available only in the identified reading" in remp,
    "rem:principles: W_B row says OVERLAP with its numbers": ("a declared alternative (label OVERLAP)" in remp
                                                               and "\\(1\\)--\\(2.4\\times10^{13}\\)~GeV" in remp
                                                               and "\\(26\\)-fold under one \\(X\\)-parity" in remp
                                                               and "holds the vacuum metastably \\cite{Completions}" in remp),
    "Conclusion: metastable choice, further declared inputs, stability not tested": (
        "holds it as a metastable choice of sector" in concl and "rather than deriving it" in concl
        and "the sector's own stability is not tested" in concl),
    "old 'undecided' wording gone": ("undecided" not in ft and "label MARGINAL" not in ft
                                     and "a window opens only at a lower" not in ft),
    "A25 names Test S-nu and its scripts": ("Test S-nu" in a25 and "RESULTS\\_2026-10-13\\_testS-nu\\_link\\_consistent\\_W\\_B.md" in a25
                                           and "tsn\\_run.py" in a25),
    "Completions adds S-nu, to 13 October": "M-Sigma and S-nu" in bibc and "29 September -- 13 October 2026" in bibc,
}
check("K8 the edit is in place", all(content.values()), f"failing {[k for k, v in content.items() if not v]}")

# K9: check rows unchanged
rows = set(int(n) for n in re.findall(r"\nA([0-9]+) &", appx))
check("K9 the check rows are still exactly A1-A30", rows == set(range(1, 31)), f"{len(rows)} rows")

# K10: the source: Test S-nu, frozen, run, with the verdict the edit relies on
proto = (SR / "RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md").read_bytes()
MARK = b"(Results follow below; nothing above this line was edited after the run.)"
run = json.loads((SR / "results/tsn_run_run1.json").read_text(encoding="ascii"))
fps = run["fixed_point"]["decisive"]["rows"]
hi = 2.0408163265
fp_hi = [r for r in fps if r["status"] == "converged" and r.get("strict_star") and r["sigma_star"] >= hi]
srcs = {
    "protocol prefix e49ee447 (one marker)": (proto.count(MARK) == 1 and sha_bytes(proto[:proto.index(MARK) + len(MARK)])
                                              == "f62556eb38337cd220961196f4e5cb43f360b2a00202ada664928866a74666c1"),
    "results section: verdict OVERLAP": b"## Results (run 1, 13 October 2026)" in proto and b"Test S-nu: OVERLAP" in proto,
    "run 1 real, OVERLAP, P_U SUPERSELECTED": (not run["dry"] and not run["synthetic"] and run["head"] == "OVERLAP"
                                               and run["pu"] == "P_U SUPERSELECTED"),
    "fixed points at or above sigma_hi: M* 1.0-2.4e13, factor up to 26, all X-parity P": (
        fp_hi and min(r["M_star"] for r in fp_hi) > 1.0e13 and max(r["M_star"] for r in fp_hi) < 2.4e13
        and 25 < max(r["sigma_star"] for r in fp_hi) / hi < 26.5 and all(r["parities"] == ["P"] for r in fp_hi)),
    "referee report and dispositions": ((SR / "notes/test_s_nu_2026-10-13/referee_report.txt").exists()
                                        and (SR / "notes/test_s_nu_2026-10-13/referee_disposition.txt").exists()),
}
check("K10 Test S-nu exists, frozen and run, with the verdict and numbers the edit relies on", all(srcs.values()),
      f"failing {[k for k, v in srcs.items() if not v]}")

rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
check("K11 the snapshot before_2026-10-07/ is intact", not bad_snap, f"changed {bad_snap}")

readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
book = {
    "README section": "## Edit of 14 October 2026 (40 pp)" in readme and "wb_sector_2026-10-14_apply.py" in readme,
    "PAPERS row": "the W_B holonomy sector, as a superselection, is a declared alternative" in papers
                  and "wb_sector_2026-10-14_apply.py" in papers,
    "START_HERE entry": "wb_sector_2026-10-14_apply.py" in start,
}
check("K12 README, PAPERS and START_HERE record the edit", all(book.values()),
      f"failing {[k for k, v in book.items() if not v]}")

out = {"revision": "2026-10-14: the holonomy sector of W_B is a declared alternative (Test S-nu)", "pages": pages,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "apply_manifest_sha256": sha(HERE / "wb_sector_2026-10-14_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-14_wb_manifest.json").write_bytes(json.dumps(out, indent=1).encode("utf-8"))
print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed")
