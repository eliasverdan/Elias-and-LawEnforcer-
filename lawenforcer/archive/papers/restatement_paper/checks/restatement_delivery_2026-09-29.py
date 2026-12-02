"""Post-build QA for the 29 September 2026 revision of the restatement paper (Section 5.2, the global form of the
gauge group, and check A23).

Read-only apart from its manifest. Modelled on restatement_delivery_2026-09-27.py. It checks the LaTeX log, the page
count, that labels are unique, that every reference and citation resolves, that the new labels and bibliography
entries exist and are cited, that the appendix row A23 exists and the files it names exist, that the check script's
recorded output ends in ALL OK, that the conventions line cites (A1)--(A23), and which files changed against the
snapshot in restatement_paper/before_2026-09-29/.

Run from restatement_paper/checks/ with a CPython 3.12 interpreter:
    python restatement_delivery_2026-09-29.py
"""
import hashlib
import json
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BEFORE = RS / "before_2026-09-29"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


log = (RS / "restatement.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines() if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("C1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = int(re.search(r"Output written on restatement\.pdf \((\d+) pages", log).group(1))
pages_before = int(re.search(r"Output written on restatement\.pdf \((\d+) pages",
                             (BEFORE / "restatement.log").read_text(encoding="utf-8", errors="replace")).group(1))
check("C2 the build reports its page count", pages > 0, f"{pages} pages (before: {pages_before})")

tex = (RS / "restatement.tex").read_text(encoding="utf-8")
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("C3 labels are unique", len(labels) == len(set(labels)), f"{len(labels)} labels")
check("C4 every reference has a label", refs <= set(labels), f"missing {sorted(refs - set(labels))}")
cites = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex) for c in g.split(",")}
bib = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
check("C5 every citation has a bibitem", cites <= bib, f"missing {sorted(cites - bib)}")
new_bib = ("HawkingPope", "BackFreundForger", "WangWenWitten", "WanWang", "GompfStipsicz")
check("C6 the new bibliography entries exist and are cited", all(b in bib and b in cites for b in new_bib),
      str([b for b in new_bib if b not in bib or b not in cites]))
new_labels = ("sec:globalform", "prop:spinps", "prop:spinps-exist", "prop:spinps-fields", "cor:spinps-strings")
cited_new = ("prop:spinps", "prop:spinps-fields", "cor:spinps-strings")      # the theorem cites the range and the corollary
check("C7 the new labels exist and the ones the main theorem cites are referenced", all(l in labels for l in new_labels)
      and all(l in refs for l in cited_new),
      str([l for l in new_labels if l not in labels] + [l for l in cited_new if l not in refs]))
row = re.search(r"\nA23 & (.*?)\\\\\n", tex)
files = re.findall(r"\\texttt\{([^}]*)\}", row.group(1)) if row else []
paths = [RS / "checks" / "restatement_checks4.py",
         ROOT / "../../code/studies/topology_cosmology_2026-09-29/SCOPING.md",
         ROOT / "../../code/studies/topology_cosmology_2026-09-29/working/spin_ps_check.py"]
check("C8 appendix row A23 exists and the files it names exist", bool(row) and all(p.exists() for p in paths),
      f"{len(files)} names; missing {[str(p) for p in paths if not p.exists()]}")
out = (RS / "checks" / "restatement_checks4_run1_output.txt").read_text(encoding="utf-8").strip().splitlines()
check("C9 the A23 check output ends in ALL OK and has no FAIL line",
      out and out[-1] == "ALL OK" and not any(" FAIL" in l for l in out), out[-1] if out else "empty")
check("C10 the conventions cite (A1)--(A23)", "(A1)--(A23) and listed in Appendix" in tex)
changed = []
for p in sorted(BEFORE.glob("*")):
    q = RS / p.name
    if q.exists() and p.suffix in (".tex",) and sha(p) != sha(q):
        changed.append(p.name)
check("C11 the files changed against the snapshot are the expected ones", changed == ["restatement.tex"], str(changed))

man = {"revision": "2026-09-29", "pages": pages, "pages_before": pages_before,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "checks4_sha256": sha(RS / "checks" / "restatement_checks4.py"), "checks": checks}
(HERE / "restatement_delivery_2026-09-29_manifest.json").write_text(json.dumps(man, indent=1), encoding="utf-8")
print("%d/%d checks passed" % (sum(c["passed"] for c in checks), len(checks)))
