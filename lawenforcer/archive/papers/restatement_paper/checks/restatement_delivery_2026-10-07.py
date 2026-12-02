"""Post-build QA for the 7 October 2026 revision of the restatement: the cut to the kinematic answer.

Read-only apart from its manifest. Modelled on restatement_delivery_2026-09-27.py and -09-29.py. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that the new restatement.tex is exactly what checks/cut_2026-10-07_assemble.py produced, and that every kept
    segment equals the snapshot's lines up to the substitutions the assembly manifest declares;
  - that every theorem-type number and appendix entry cited from Reading A exists in Reading A's current build;
  - that the numerical-check labels cited in the text and the rows of Appendix B agree, and that the files named by
    the new rows exist;
  - that the material moved out is gone, that the retained results are present, and that the abstract no longer
    carries the completions;
  - that the snapshot before_2026-10-07/ is intact.

Run from restatement_paper/checks/:
    python restatement_delivery_2026-10-07.py
"""
import hashlib
import json
import pathlib
import re

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
RA = ROOT / "reading_A"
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
check("C1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = int(re.search(r"Output written on restatement\.pdf \((\d+) pages", log).group(1))
# The snapshot's log is ignored by git (*.log), so a fresh clone has only its .tex and .pdf: fall back to the page
# count recorded at the snapshot (40) when the log is absent.
_blog = BEFORE / "restatement.log"
pages_before = (int(re.search(r"Output written on restatement\.pdf \((\d+) pages",
                              _blog.read_text(encoding="utf-8", errors="replace")).group(1)) if _blog.exists() else 40)
check("C2 the cut is shorter than the snapshot", pages < pages_before, f"{pages} pages (before: {pages_before})")

tex = (RS / "restatement.tex").read_text(encoding="utf-8")
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("C3 labels are unique", len(labels) == len(set(labels)), f"{len(labels)} labels")
check("C4 every reference has a label", refs <= set(labels), f"missing {sorted(refs - set(labels))}")
body = tex.split(r"\begin{thebibliography}")[0]
cites = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", body) for c in g.split(",")}
bib = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
check("C5 every citation has a bibitem", cites <= bib, f"missing {sorted(cites - bib)}")
check("C6 every bibitem is cited", bib <= cites, f"uncited {sorted(bib - cites)}")

# C7: the assembly is reproducible from the snapshot and the declared substitutions
man = json.loads((HERE / "cut_2026-10-07_manifest.json").read_text(encoding="utf-8"))
snap_text = (BEFORE / "restatement.tex").read_text(encoding="utf-8")
snap_lines = snap_text.split("\n")
problems = []
if sha(BEFORE / "restatement.tex") != man["snapshot_sha256"]:
    problems.append("snapshot hash differs from the assembly manifest")
if sha(RS / "restatement.tex") != man["output_sha256"]:
    problems.append("restatement.tex differs from the assembled output")
pos = 0
for seg in man["segments"]:
    if seg["kind"] != "keep":
        continue
    a, b = seg["lines"]
    src = "".join(snap_lines[i - 1] + "\n" for i in range(a, b + 1))
    if sha_bytes(src.encode("utf-8")) != seg["source_sha256"]:
        problems.append(f"source lines {a}-{b} changed")
        continue
    dst = src
    for s in seg["substitutions"]:
        if dst.count(s["old"]) != 1:
            problems.append(f"substitution not unique in {a}-{b}")
        dst = dst.replace(s["old"], s["new"])
    if sha_bytes(dst.encode("utf-8")) != seg["output_sha256"]:
        problems.append(f"output of {a}-{b} does not match the manifest")
    if a == 2750:   # the bibliography segment: some entries were pruned afterwards
        kept = [l for l in dst.split("\n") if not any(l.startswith("\\bibitem{%s}" % k) for k in man["pruned_bibitems"])]
        if "\n".join(kept) not in tex:
            problems.append("bibliography segment not found after pruning")
        continue
    at = tex.find(dst, pos)
    if at < 0:
        problems.append(f"kept segment {a}-{b} not found in order")
    else:
        pos = at + len(dst)
n_keep = sum(1 for s in man["segments"] if s["kind"] == "keep")
n_sub = sum(len(s["substitutions"]) for s in man["segments"] if s["kind"] == "keep")
check("C7 every kept segment equals the snapshot up to the declared substitutions, in order", not problems,
      f"{n_keep} kept segments, {n_sub} substitutions; problems {problems}")

# C8, C9: Reading A cross-references
aux = (RA / "main.aux").read_text(encoding="utf-8", errors="replace")
num2labels = {}
for lab, num in re.findall(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux):
    num2labels.setdefault(num, []).append(lab)
cited_ra = re.findall(r"\\cite\[(Thms?|Prop|Rem|Lem|Cor)\.~([0-9]+\.[0-9]+)(?:--([0-9]+\.[0-9]+))?(?:\([a-z]+\))?\]\{ReadingA\}",
                      tex)
missing = [f"{k}. {a}" for k, a, b in cited_ra if a not in num2labels or (b and b not in num2labels)]
want = {"Rem.~7.5": "rem:lock-sectors", "Rem.~7.4": "rem:lorentzian-lock", "Thm.~4.2": "thm:menu",
        "Prop.~4.9": "prop:wick", "Thm.~7.3": "thm:lock"}
bad_map = [key for key, lab in want.items()
           if f"\\cite[{key}]{{ReadingA}}" not in tex or lab not in num2labels.get(key.split("~")[1], [])]
check("C8 every theorem-type number cited from Reading A exists and the mapped ones point where intended",
      not missing and not bad_map, f"{len(cited_ra)} citations, missing {missing}; bad map {bad_map}")
ra_app = (RA / "appA_numerics.tex").read_text(encoding="utf-8", errors="replace")
app_cited = re.findall(r"\\cite\[App\.~A, (A\.[0-9]+)(?:--(A\.[0-9]+))?\]\{ReadingA\}", tex)
app_missing = [x for a, b in app_cited for x in (a, b)
               if x and re.search(r"(\\item\[|\\paragraph\{)" + re.escape(x) + r"[ :]", ra_app) is None]
check("C9 every Reading A appendix entry cited here exists", app_cited and not app_missing,
      f"{len(app_cited)} citations, missing {app_missing}")

# C10: the numerical-check labels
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
used = {u for u in used if 1 <= u <= 25}
named = ["../../code/RESULTS_2026-09-28_declared_input_predictions.md",
         "../../code/studies/declared_predictions_2026-09-28",
         "../../code/RESULTS_2026-09-29_testBAU_baryogenesis.md",
         "../../code/RESULTS_2026-09-29_testBAU-E_edge_followup.md",
         "../../code/RESULTS_2026-09-30_testBAU-S_typeII_sign.md",
         "../../code/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md",
         "../../code/RESULTS_2026-09-30_testS_superselected_D5.md",
         "../../code/RESULTS_2026-09-30_testMSigma_mpp_sigma_closure.md",
         "../../code/RESULTS_2026-09-30_testBAU-D_delta_floor.md",
         "../../code/RESULTS_2026-10-01_testMJ_joint_option1.md",
         "restatement_paper/before_2026-10-07/restatement.tex"]
miss = [n for n in named if not (ROOT / n).exists()]
check("C10 the check labels used in the text are exactly the rows of Appendix B (A1-A25), and the new rows' files exist",
      rows == set(range(1, 26)) and used == rows and not miss,
      f"rows {sorted(rows)}; used-but-no-row {sorted(used - rows)}; row-but-unused {sorted(rows - used)}; missing files {miss}")

# C11: material moved out is gone; retained results present
gone_labels = ["prop:kk", "rem:kkcouplings", "prop:kkindex", "prop:control", "cor:subplanck", "prop:nohiggs",
               "rem:finitehiggs", "prop:fvs", "prop:hls", "thm:lockcurved", "rem:curvedscan", "prop:classlock",
               "rem:gauge-caveat", "lem:onemode", "prop:bag", "prop:outside", "cor:josephson",
               "prop:unitout", "prop:bidoublet", "thm:tworegion", "sec:tests", "prop:testA", "rem:sumrule",
               "prop:testC", "sec:testM", "prop:testM", "prop:testT4", "prop:testLD", "mt:boundary", "mt:tests"]
kept_labels = ["mt:type", "mt:sm", "mt:lorentzian", "mt:separate", "mt:lock", "mt:datum", "def:dewitt", "prop:inertia",
               "prop:compact", "prop:unitary", "prop:sixteen", "prop:hypercharge", "prop:real", "thm:reconstruction",
               "prop:32", "prop:pure", "thm:sm", "cor:pure-sm", "sec:finitegeom", "prop:lorentzian",
               "prop:centraliser", "cor:separate", "prop:holonomy", "prop:parity", "rem:observers", "sec:gaugeorigin",
               "rem:elementary", "prop:spinps", "prop:spinps-exist", "prop:spinps-fields", "cor:spinps-strings",
               "lem:density", "prop:notree", "prop:schur", "lem:formfactor", "thm:lock", "rem:lockscope",
               "prop:shapes", "prop:doublet", "rem:boundaries", "sec:structural", "thm:commutant", "rem:families",
               "cor:equivalent", "rem:orderone", "prop:dressing", "cor:onebit", "ass:vacuum", "rem:local",
               "rem:principles", "prop:chargebit", "prop:orbifold-lift", "app:completions", "app:sources"]
present_gone = [l for l in gone_labels if l in labels]
absent_kept = [l for l in kept_labels if l not in labels]
check("C11 the material moved out is gone and the retained results are present", not present_gone and not absent_kept,
      f"still present {present_gone}; missing {absent_kept}")

# C12: the abstract carries the kinematic answer, not the completions
abstract = tex[tex.index(r"\begin{abstract}"):tex.index(r"\end{abstract}")]
stale = [w for w in ("182", "top-quark", "Kaluza", "Planck", "criticality") if w in abstract]
check("C12 the abstract no longer carries the completions", not stale and "kinematic type" in abstract, f"stale words {stale}")

# C13: the three-family Peccei-Quinn correction and the input list
c13 = ("are one-family" in tex.replace("\n", " ") and "Yukawa structure breaks the phase itself" in tex.replace("\n", " ")
       and r"\cite{DIP}" in tex)
check("C13 the one-family Peccei-Quinn correction is in Section 7.4 and in input (iii)", c13)

# C14: the snapshot is intact
rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
# .log/.aux/.out/.toc are ignored by git, so only the committed .tex and .pdf are required to be present.
required = ["restatement.tex", "restatement.pdf"]
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
absent = [k for k in required if not (BEFORE / k).exists()]
check("C14 the snapshot before_2026-10-07/ is intact", not bad_snap and not absent,
      f"changed {bad_snap}; required but absent {absent}")

# C15: the referee's must-fix items (checks/referee/REPORT_cut_2026-10-07.txt) are reflected in the text
flat = " ".join(tex.split())
m_checks = {
    "M1 the diagnosis is not called a no-go": ("diagnosis of the routes tested, not a no-go theorem" in flat
                                               and "explains why nothing else built from the fibre" not in flat),
    "M2 the completions statement names the three spectral completions": "The three that keep the spectral action's Yukawa--gauge relations" in flat,
    "M3 baryon number violated only through the anomaly": "violated only through the electroweak anomaly, in units of three" in flat,
    "M4 the RV-100 consequence is stated": "no reading has a prediction" in flat,
    "M5 boundaries do not select the vacuum": "Boundaries do not select the vacuum" in flat,
    "M6 bulk fermion traces": "Bulk fermion traces are Schur-convex" in flat,
    "M7 Theorem C names its candidate set": ("the block and fibre chiralities of Proposition" in flat and "Among these data," in flat),
    "M8 D_F is D_E in Section 7": r"Throughout this section \(D_F=D_E(\phi,H)\)" in flat,
    "M9 V_- contains no propagating component": "contains no propagating component" in flat,
}
bad_m = [k for k, v in m_checks.items() if not v]
check("C15 the referee's must-fix items M1-M9 are reflected in the text", not bad_m, f"missing {bad_m}")

out = {"revision": "2026-10-07", "pages": pages, "pages_before": pages_before,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "assembly_manifest_sha256": sha(HERE / "cut_2026-10-07_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-07_manifest.json").write_bytes(json.dumps(out, indent=1).encode("utf-8"))
print("%d/%d checks passed" % (sum(c["passed"] for c in checks), len(checks)))
