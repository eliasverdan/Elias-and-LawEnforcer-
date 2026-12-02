"""Post-build QA for the 12 October 2026 revision of the restatement: the selection rests on the gauge condition.

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of 08da488 with the fourteen edits that
    checks/gauge_principle_2026-10-12_apply.py declares, and nothing else, and that the apply manifest matches;
  - that the check rows are exactly A1-A30, every row is used in the text, and the new rows' sources exist and pass:
    Test DH (EXIT F), Test VH (EXIT V), the so(4) checks (31/31) and the companion paper's ancillary (87/87);
  - the placement and content of the revision (abstract, Main Theorem A, Remarks rem:lambda, rem:volume and rem:so4,
    Section 9, Conclusion);
  - that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the revision.

The 10 Oct QA (restatement_delivery_2026-10-10_gauge.py) checked that Main Theorem A kept the phrase "the sign of the
conformal mode in general relativity". This revision rewords that premise on purpose, so that one check of the 10 Oct
script no longer applies; this script replaces it.

Run from restatement_paper/checks/ after the build:
    python restatement_delivery_2026-10-12_principle.py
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
check("K2 the page count is 39-42 (39 before the revision)", 39 <= pages <= 42, f"{pages} pages")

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

# K7: HEAD text + the declared edits == the working file
spec = importlib.util.spec_from_file_location("apply12", HERE / "gauge_principle_2026-10-12_apply.py")
apply12 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(apply12)
BASE_COMMIT = "08da488"   # the commit whose restatement.tex the revision was applied to
base = subprocess.run(["git", "show", f"{BASE_COMMIT}:restatement_paper/restatement.tex"], cwd=ROOT,
                      capture_output=True, check=True).stdout
man = json.loads((HERE / "gauge_principle_2026-10-12_manifest.json").read_text(encoding="utf-8"))
problems = []
if sha_bytes(base) != man["before_sha256"]:
    problems.append("the base text differs from the manifest's before hash")
text = base.decode("utf-8")
for (name, old, new), rec in zip(apply12.EDITS, man["edits"]):
    if rec["edit"] != name or sha_bytes(old.encode()) != rec["old_sha"] or sha_bytes(new.encode()) != rec["new_sha"]:
        problems.append(f"{name}: differs from the manifest")
    if text.count(old) != 1:
        problems.append(f"{name}: anchor not unique in the base text")
    text = text.replace(old, new)
if text != tex or sha_bytes(tex.encode("utf-8")) != man["after_sha256"]:
    problems.append("restatement.tex is not the base text with exactly the declared edits")
check("K7 restatement.tex = 08da488 + the fourteen declared edits, nothing else; the manifest matches",
      not problems and len(apply12.EDITS) == 14 and len(man["edits"]) == 14, f"problems {problems}")

# K8: check rows and their sources
appendix = tex[tex.index(r"\section{Sources and numerical checks}"):tex.index(r"\begin{thebibliography}")]
rows = set(int(n) for n in re.findall(r"\nA([0-9]+) &", appendix))
main = tex[:tex.index(r"\section{Sources and numerical checks}")]
used = set()
for m in re.finditer(r"\(A([0-9]+)(?:--A?([0-9]+))?\)|\bA([0-9]+)\b", main):
    if m.group(1):
        lo = int(m.group(1)); hi = int(m.group(2)) if m.group(2) else lo
        used.update(range(lo, hi + 1))
    elif m.group(3):
        used.add(int(m.group(3)))
used = {u for u in used if 1 <= u <= 30}
src = {
    "A28 ancillary 87/87": re.search(r"(\d+)/(\d+) checks passed",
                                     (ROOT / "../../papers/S1_gauge_metric/ancillary/gauge_metric_checks_output.txt")
                                     .read_text(encoding="utf-8")),
    "A29 Test DH EXIT F": "VERDICT: EXIT F" in (SR / "results/dh_check_run1_output.txt").read_text(encoding="utf-8"),
    "A29 Test VH EXIT V": "VERDICT: EXIT V" in (SR / "results/vh_check_run1_output.txt").read_text(encoding="utf-8"),
    "A30 so(4) 31/31": "31/31 checks passed" in (SR / "notes/so4_soldering_2026-10-12/so4_soldering_checks_run1_output"
                                                  ".txt").read_text(encoding="utf-8"),
    "A29/A30 scripts exist": all(p.exists() for p in (SR / "scripts/dh_check.py", SR / "scripts/vh_check.py",
                                                      SR / "notes/so4_soldering_2026-10-12/so4_soldering_checks.py")),
}
m = src["A28 ancillary 87/87"]
src["A28 ancillary 87/87"] = bool(m) and m.group(1) == m.group(2) == "87"
check("K8 the check rows are exactly A1-A30, all used in the text, and the new sources exist and pass",
      rows == set(range(1, 31)) and used == rows and "(A1)--(A30)" in tex and all(src.values()),
      f"rows {sorted(rows)[:1]}..{sorted(rows)[-1:]} ({len(rows)}); unused {sorted(rows - used)}; "
      f"no-row {sorted(used - rows)}; sources {src}")

# K9: placement and content
abstract = flat(tex[tex.index(r"\begin{abstract}"):tex.index(r"\end{abstract}")])
mtA = flat(tex[tex.index(r"\label{mt:type}"):tex.index(r"\end{mainthm}", tex.index(r"\label{mt:type}"))])
reml = flat(tex[tex.index(r"\label{rem:lambda}"):tex.index(r"\end{remark}", tex.index(r"\label{rem:lambda}"))])
remv = flat(tex[tex.index(r"\label{rem:volume}"):tex.index(r"\section{The internal type selected")])
sec6 = tex[tex.index(r"\section{The gauge bundle"):tex.index(r"\subsection{Where the gauge fields could come from}")]
sec9 = flat(tex[tex.index(r"\section{What the failed routes have in common}"):tex.index(r"\section{Conclusion")])
concl = flat(tex[tex.index(r"\section{Conclusion"):tex.index(r"\section{Pre-registered tests")])
place = {
    "abstract: the condition forces the sign": ("that condition alone forces its conformal direction to have the sign of "
                                                "the shifts" in abstract),
    "Main Theorem A: premise is the gauge condition": ("let the fibre metric give the pure-gauge directions of light-like "
                                                      "waves zero norm" in mtA and "use only this sign" in mtA
                                                      and r"\ref{cor:conformalsign}" in mtA),
    "Main Theorem A: old premise removed": "For a Lorentzian base and \\(\\lambda<-1/4\\), the sign" not in mtA,
    "rem:lambda: premise and chain": ("We take as premise the gauge condition" in reml and "The chain." in reml
                                      and r"\cite{GaugeMetric}" in reml and "Characterised, not derived." in reml
                                      and "Within that range" not in reml and "KO-six requirement" in reml),
    "rem:volume: field variables, off shell": ("Field variables." in remv and "G_{+1/2}" in remv
                                               and "off-shell statement" in remv),
    "rem:so4 in Section 6 after rem:observers": (sec6.find(r"\label{rem:observers}") < sec6.find(r"\label{rem:so4}")
                                                 and sec6.find(r"\label{rem:observers}") >= 0),
    "rem:so4 keeps diffeomorphism vs internal gauge apart": ("diffeomorphism-gauge planes" in flat(sec6)
                                                            and "no connection passes between them" in flat(sec6)),
    "Section 9: lapse and shift onto V_-": "lapse-and-shift directions" in sec9 and r"\ref{rem:so4}" in sec9,
    "Section 9 heading": "is the sign of gravity's gauge structure" in sec9,
    "companion cited without a repository path": ("in the programme's repository"
                                                 not in tex[tex.index(r"\bibitem{GaugeMetric}"):].split(r"\bibitem")[1]),
    "Conclusion: premise": "forces the gravitational sign" in concl and "pure-gauge directions of light-like waves" in concl,
    "no 'derived' overclaim about lambda": not re.search(r"\\lambda=-1/2\\?\)? is derived", flat(tex)),
}
check("K9 the revision is in place", all(place.values()), f"failing {[k for k, v in place.items() if not v]}")

rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
check("K10 the snapshot before_2026-10-07/ is intact", not bad_snap, f"changed {bad_snap}")

readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
book = {
    "README revision section": "Revision of 12 October 2026" in readme and "A1–A30" in readme,
    "PAPERS row": "12 Oct: the selection rests on the gauge condition" in papers,
    "START_HERE entry": "gauge_principle_2026-10-12_apply.py" in start,
}
check("K11 README, PAPERS and START_HERE record the revision", all(book.values()),
      f"failing {[k for k, v in book.items() if not v]}")

out = {"revision": "2026-10-12: the selection rests on the gauge condition", "pages": pages,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "apply_manifest_sha256": sha(HERE / "gauge_principle_2026-10-12_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-12_principle_manifest.json").write_bytes(json.dumps(out, indent=1)
                                                                                .encode("utf-8"))
print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed")
