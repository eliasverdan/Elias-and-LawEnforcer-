"""Post-build QA for the 10 October 2026 addition to the restatement: a gauge characterisation of the DeWitt metric
(Theorem thm:gauge) and the volume element as a second characterisation (Proposition prop:volume).

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of 72c3ee9 with the twelve edits that
    checks/gauge_metric_2026-10-10_apply.py declares in its manifest, and nothing else;
  - that the check labels used in the text are exactly the rows A1-A28, and that rows A27 and A28 name check folders
    whose scripts exist and whose run logs end in an all-PASS summary (A28 includes the standalone paper's ancillary
    script, which checks the general form of the theorem, the conformal sign and the shear identity);
  - the placement of the new blocks in Section 2 and the edited premises (abstract, introduction, Main Theorem A,
    Section 3, Section 9, Conclusion);
  - that the earlier text-independent checks still hold (the 7 Oct cut's labels and must-fix items, the Kac--Moody
    paragraph) and that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the addition.

Run from restatement_paper/checks/:
    python restatement_delivery_2026-10-10_gauge.py
"""
import hashlib
import json
import pathlib
import re
import subprocess

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BEFORE = RS / "before_2026-10-07"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha(path):
    return sha_bytes(path.read_bytes())


log = (RS / "restatement.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines() if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("K1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = int(re.search(r"Output written on restatement\.pdf \((\d+) pages", log).group(1))
check("K2 the page count is 35-39 (33 before the addition)", 35 <= pages <= 39, f"{pages} pages")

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

man = json.loads((HERE / "gauge_metric_2026-10-10_manifest.json").read_text(encoding="utf-8"))
base = subprocess.run(["git", "show", f"{man['base_commit']}:restatement_paper/restatement.tex"], cwd=ROOT,
                      capture_output=True, check=True).stdout
problems = []
if sha_bytes(base) != man["base_sha256"]:
    problems.append("the base text differs from the manifest's base hash")
text = base.decode("utf-8")
for e in man["edits"]:
    if sha_bytes(e["old"].encode()) != e["old_sha256"] or sha_bytes(e["new"].encode()) != e["new_sha256"]:
        problems.append(f"{e['name']}: edit text differs from its recorded hash")
    if text.count(e["old"]) != 1:
        problems.append(f"{e['name']}: anchor not unique")
    text = text.replace(e["old"], e["new"])
if sha_bytes(text.encode("utf-8")) != man["output_sha256"] or text != tex:
    problems.append("restatement.tex is not the base text with exactly the declared edits")
blocks_ok = all(sha(HERE / "gauge_metric_2026-10-10" / nm) == h for nm, h in man["blocks"].items())
check("K7 restatement.tex = 72c3ee9 + the twelve declared edits, nothing else; the block files match the manifest",
      not problems and len(man["edits"]) == 12 and blocks_ok, f"{len(man['edits'])} edits; problems {problems}")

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
used = {u for u in used if 1 <= u <= 28}
logs = {
    "A27": HERE / "volume_principle_2026-10-10" / "volume_principle_checks_run1_output.txt",
    "A28": HERE / "gauge_metric_2026-10-10" / "gauge_metric_checks_run1_output.txt",
}
scripts = [HERE / "volume_principle_2026-10-10" / "volume_principle_checks.py",
           HERE / "gauge_metric_2026-10-10" / "gauge_metric_checks.py"]
summ = {}
for k, p in logs.items():
    m = re.search(r"SUMMARY: (\d+)/(\d+) PASS", p.read_text(encoding="utf-8")) if p.exists() else None
    summ[k] = (m.group(1), m.group(2)) if m else None
anc = ROOT / "../../papers/S1_gauge_metric/ancillary"
scripts.append(anc / "gauge_metric_checks.py")
anc_log = anc / "gauge_metric_checks_output.txt"
m = re.search(r"(\d+)/(\d+) checks passed", anc_log.read_text(encoding="utf-8")) if anc_log.exists() else None
summ["A28 (general form)"] = (m.group(1), m.group(2)) if m else None
logs_ok = all(v is not None and v[0] == v[1] for v in summ.values()) and all(s.exists() for s in scripts)
check("K8 the check labels used in the text are exactly the rows A1-A28; the A27 and A28 checks exist and all pass",
      rows == set(range(1, 29)) and used == rows and "(A1)--(A28)" in tex and logs_ok,
      f"rows {min(rows)}-{max(rows)} ({len(rows)}); used-but-no-row {sorted(used - rows)}; "
      f"row-but-unused {sorted(rows - used)}; summaries {summ}")

sec2 = tex[tex.index(r"\section{The fibre and the DeWitt family}"):tex.index(r"\section{The internal type selected")]
order = ["\\label{prop:inertia}", "\\label{def:gaugeplane}", "\\label{lem:quadric}", "\\label{thm:gauge}",
         "\\label{prop:gaugestructure}", "\\label{cor:conformalsign}", "\\label{cor:psgauge}", "\\label{rem:lambda}",
         "\\label{prop:volume}", "\\label{rem:volume}"]
pos = [sec2.find(s) for s in order]
abstract = tex[tex.index(r"\begin{abstract}"):tex.index(r"\end{abstract}")]
mtA = tex[tex.index(r"\label{mt:type}"):tex.index(r"\end{mainthm}", tex.index(r"\label{mt:type}"))]
intro = tex[tex.index(r"\subsection{The question}"):tex.index(r"\subsection{Main results}")]
sec3 = tex[tex.index(r"\section{The internal type selected"):tex.index(r"\section{Real structure")]
sec9 = tex[tex.index(r"\section{What the failed routes have in common}"):tex.index(r"\section{Conclusion")]
concl = tex[tex.index(r"\section{Conclusion"):tex.index(r"\section{Pre-registered tests")]
flat = lambda s: " ".join(s.split())
place = {
    "Section 2 order": all(p >= 0 for p in pos) and pos == sorted(pos),
    "Main Theorem A keeps the ray lambda < -1/4": "the sign of the conformal mode in general relativity" in flat(mtA),
    "Main Theorem A states the characterisation and cites the theorem": ("pure-gauge directions of light-like waves"
                                                                        in flat(mtA) and r"\ref{thm:gauge}" in mtA
                                                                        and r"\ref{cor:psgauge}" in mtA),
    "abstract": "pure-gauge directions of light-like gravitational waves have zero norm" in flat(abstract)
                and "fixed by one requirement" not in flat(abstract),
    "introduction": r"\ref{thm:gauge}" in intro,
    "Section 3 majorant": r"\ref{prop:volume}(v)" in sec3,
    "Section 9 sentence and Kac-Moody clause": (r"\ref{prop:gaugestructure}" in sec9
                                                and "the metric characterised by Theorem" in flat(sec9)),
    "Conclusion premise": ("gauge condition of Theorem" in flat(concl) and "the gravitational sign" in flat(concl)),
    "remark states characterised, not derived": "Characterised, not derived." in flat(sec2),
    "general theorem (arbitrary B) and the conformal sign": ("It is not assumed to be symmetric or invariant."
                                                            in flat(sec2) and r"\ref{cor:conformalsign}" in sec2),
    "Gamma is twice the differential, not the gradient": ("twice its gradient" not in flat(sec2)
                                                         and "twice the differential" in flat(sec2)),
}
check("K9 the blocks sit in Section 2 in order, and the edited premises are in place", all(place.values()),
      f"failing {[k for k, v in place.items() if not v]}; positions {pos}")

kept_labels = ["mt:type", "mt:sm", "mt:lorentzian", "mt:separate", "mt:lock", "mt:datum", "def:dewitt", "prop:unique",
               "prop:inertia", "prop:compact", "prop:unitary", "prop:sixteen", "prop:hypercharge", "prop:real",
               "thm:reconstruction", "prop:32", "prop:pure", "thm:sm", "cor:pure-sm", "sec:finitegeom",
               "prop:lorentzian", "prop:centraliser", "cor:separate", "prop:holonomy", "prop:parity", "rem:observers",
               "sec:gaugeorigin", "rem:elementary", "prop:spinps", "prop:spinps-exist", "prop:spinps-fields",
               "cor:spinps-strings", "lem:density", "prop:notree", "prop:schur", "lem:formfactor", "thm:lock",
               "rem:lockscope", "prop:shapes", "prop:doublet", "rem:boundaries", "sec:structural", "thm:commutant",
               "rem:families", "cor:equivalent", "rem:orderone", "prop:dressing", "cor:onebit", "ass:vacuum",
               "rem:local", "rem:principles", "prop:chargebit", "prop:orbifold-lift", "app:completions",
               "app:sources"]
ft = flat(tex)
earlier = {
    "retained labels present": not [l for l in kept_labels if l not in labels],
    "must-fix M1-M9 of the 7 Oct cut": all(s in ft for s in (
        "diagnosis of the routes tested, not a no-go theorem",
        "The three that keep the spectral action's Yukawa--gauge relations",
        "violated only through the electroweak anomaly, in units of three", "no reading has a prediction",
        "Boundaries do not select the vacuum", "Bulk fermion traces are Schur-convex",
        "the block and fibre chiralities of Proposition", r"Throughout this section \(D_F=D_E(\phi,H)\)",
        "contains no propagating component")),
    "Kac-Moody paragraph": ("A hidden symmetry of supergravity is not chiral." in ft
                            and "the Kac--Moody obstruction are theorems" in ft),
    "abstract keeps the kinematic answer": "kinematic type" in abstract,
}
check("K10 the earlier text-independent checks still hold", all(earlier.values()),
      f"failing {[k for k, v in earlier.items() if not v]}")

rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
check("K11 the snapshot before_2026-10-07/ is intact", not bad_snap, f"changed {bad_snap}")

readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
book = {
    "README entry and A1-A28": "diffeomorphism symmetry" in readme and "A1–A28" in readme,
    "PAPERS row": "diffeomorphism symmetry" in papers,
    "START_HERE entry": "lambda_from_geometry_2026-10-10" in start,
}
check("K12 README, PAPERS and START_HERE record the addition", all(book.values()),
      f"failing {[k for k, v in book.items() if not v]}")

out = {"revision": "2026-10-10: a gauge characterisation of the DeWitt metric (referee-revised; Section 2 revised "
                   "again after the outside review of the standalone paper)", "pages": pages,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "apply_manifest_sha256": sha(HERE / "gauge_metric_2026-10-10_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-10_gauge_manifest.json").write_bytes(json.dumps(out, indent=1).encode("utf-8"))
print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed")
