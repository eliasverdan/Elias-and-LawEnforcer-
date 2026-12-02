"""Post-build QA for the 12 October 2026 (later) edit of the restatement: the escape clause of Remark rem:observers.

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of ff5f001 with the three edits that
    checks/observers_2026-10-12_apply.py declares, and nothing else, and that the apply manifest matches;
  - the content of the edit (Remark rem:observers and Section 9) and that the old escape clause is gone;
  - that the check rows are still exactly A1-A30;
  - that the source note and Test TT exist with the verdicts the edit relies on;
  - that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the edit.

The 12 Oct principle QA (restatement_delivery_2026-10-12_principle.py) pins restatement.tex to 08da488 plus its fourteen
edits; this edit adds three more on top, so that script's K7 no longer applies to the current text. This script
replaces it for the current text.

Run from restatement_paper/checks/ after the build:
    python restatement_delivery_2026-10-12_observers.py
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
check("K2 the page count is 40-41 (40 before the edit)", 40 <= pages <= 41, f"{pages} pages")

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

# K7: ff5f001 text + the declared edits == the working file
spec = importlib.util.spec_from_file_location("apply_obs", HERE / "observers_2026-10-12_apply.py")
apply_obs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(apply_obs)
BASE_COMMIT = "ff5f001"   # the commit whose restatement.tex the edit was applied to
base = subprocess.run(["git", "show", f"{BASE_COMMIT}:restatement_paper/restatement.tex"], cwd=ROOT,
                      capture_output=True, check=True).stdout
man = json.loads((HERE / "observers_2026-10-12_manifest.json").read_text(encoding="utf-8"))
problems = []
if sha_bytes(base) != man["before_sha256"]:
    problems.append("the base text differs from the manifest's before hash")
text = base.decode("utf-8")
for (name, old, new), rec in zip(apply_obs.EDITS, man["edits"]):
    if rec["edit"] != name or sha_bytes(old.encode()) != rec["old_sha"] or sha_bytes(new.encode()) != rec["new_sha"]:
        problems.append(f"{name}: differs from the manifest")
    if text.count(old) != 1:
        problems.append(f"{name}: anchor not unique in the base text")
    text = text.replace(old, new)
if text != tex or sha_bytes(tex.encode("utf-8")) != man["after_sha256"]:
    problems.append("restatement.tex is not the base text with exactly the declared edits")
check("K7 restatement.tex = ff5f001 + the three declared edits, nothing else; the manifest matches",
      not problems and len(apply_obs.EDITS) == 3 and len(man["edits"]) == 3, f"problems {problems}")

# K8: content of the edit
remo = flat(tex[tex.index(r"\label{rem:observers}"):tex.index(r"\end{remark}", tex.index(r"\label{rem:observers}"))])
sec9 = flat(tex[tex.index(r"\section{What the failed routes have in common}"):tex.index(r"\section{Conclusion")])
content = {
    "rem:observers: the escape is open but buys nothing": "The escape \\(c_3=-c_1\\) is open, but it buys nothing the vacuum lacks." in remo,
    "rem:observers: Maxwell / nonlinear gauge, cited": "electrodynamics in a nonlinear gauge" in remo and r"\cite{EscobarUrrutia}" in remo,
    "rem:observers: imposed against c_3 = 0, declared c_2 > c_1": "imposed against the induced \\(c_3=0\\)" in remo and "\\(c_2>c_1\\)" in remo,
    "rem:observers: isotropy supplies no axis, cited": "an isotropic universe supplies none" in remo and r"\cite{SaadehIsotropy}" in remo,
    "rem:observers: old escape clause removed": "unless a symmetry enforces" not in flat(tex),
    "Section 9: updated escape clause": "is excluded by GW170817 unless \\(c_3=-c_1\\) is imposed" in sec9 and r"\ref{rem:observers}" in sec9,
}
check("K8 the edit is in place", all(content.values()), f"failing {[k for k, v in content.items() if not v]}")

# K9: check rows unchanged
appendix = tex[tex.index(r"\section{Sources and numerical checks}"):tex.index(r"\begin{thebibliography}")]
rows = set(int(n) for n in re.findall(r"\nA([0-9]+) &", appendix))
check("K9 the check rows are still exactly A1-A30", rows == set(range(1, 31)), f"{len(rows)} rows")

# K10: sources of the edit
note = (SR / "notes/time_direction_scoping_2026-10-12/NOTE.md").read_text(encoding="utf-8")
tt = (SR / "RESULTS_2026-10-12_testTT_time_reversal_twist.md").read_text(encoding="utf-8")
ttj = json.loads((SR / "results/tt_check_run1.json").read_text(encoding="utf-8"))
srcs = {
    "scoping note section 3 verdict": "The escape clause is non-empty but buys nothing the vacuum lacks." in flat(note),
    "Test TT run 1 EXIT N": "**VERDICT: EXIT N." in tt and ttj.get("verdict") == "EXIT N" and not ttj.get("dry"),
    "Test TT referee report": (SR / "notes/test_tt_2026-10-12/referee_2026-10-12.txt").exists(),
}
check("K10 the source note and Test TT exist with the verdicts the edit relies on", all(srcs.values()),
      f"failing {[k for k, v in srcs.items() if not v]}")

rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
check("K11 the snapshot before_2026-10-07/ is intact", not bad_snap, f"changed {bad_snap}")

readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
book = {
    "README section": "the escape clause of the observers remark" in readme and "observers_2026-10-12_apply.py" in readme,
    "PAPERS row": "rem:observers' escape clause made precise" in papers,
    "START_HERE entry": "observers_2026-10-12_apply.py" in start,
}
check("K12 README, PAPERS and START_HERE record the edit", all(book.values()),
      f"failing {[k for k, v in book.items() if not v]}")

out = {"revision": "2026-10-12 (later): the escape clause of rem:observers made precise", "pages": pages,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "apply_manifest_sha256": sha(HERE / "observers_2026-10-12_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-12_observers_manifest.json").write_bytes(json.dumps(out, indent=1)
                                                                                .encode("utf-8"))
print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed")
