"""Post-build QA for the 7 October 2026 (later) addition to the restatement: the Kac--Moody paragraph in Section 9.

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count, unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of f063dd0 with the six edits that
    checks/ke10_paragraph_2026-10-07_apply.py declares in its manifest, and nothing else;
  - that the check labels used in the text are exactly the rows A1-A26, and that the files row A26 names exist;
  - that the paragraph sits in Section 9 after the boundary/topology heuristic, that the closing sentence names the
    new obstruction, and that the seven new bibitems are cited there;
  - that the 7 Oct cut's text-independent checks still hold (moved-out and retained labels, the abstract, the
    Peccei-Quinn correction, the referee's must-fix items) and that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the addition.

Run from restatement_paper/checks/:
    python restatement_delivery_2026-10-07_ke10.py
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
check("K2 the page count stays within one page of the 7 Oct cut (33)", 33 <= pages <= 34, f"{pages} pages")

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

# K7: exactly the declared edits on top of the committed text
man = json.loads((HERE / "ke10_paragraph_2026-10-07_manifest.json").read_text(encoding="utf-8"))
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
        problems.append(f"{e['name']}: anchor not unique in the base text")
    text = text.replace(e["old"], e["new"])
if sha_bytes(text.encode("utf-8")) != man["output_sha256"] or text != tex:
    problems.append("restatement.tex is not the base text with exactly the declared edits")
check("K7 restatement.tex = f063dd0 + the six declared edits, nothing else", not problems,
      f"{len(man['edits'])} edits; problems {problems}")

# K8: the numerical-check labels, rows A1-A26, and the files row A26 names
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
used = {u for u in used if 1 <= u <= 26}
note = ROOT / "../../code/studies/e_series_2026-10"
named = ["NOTE.md", "ke10_spinor32.py", "ke10_vector_spinor320.py", "ke10_total_space.py",
         "ke10_spinor32_run1_output.txt", "ke10_vector_spinor320_run1_output.txt", "ke10_total_space_run1_output.txt"]
miss = [n for n in named if not (note / n).exists()]
check("K8 the check labels used in the text are exactly the rows A1-A26, and the files of row A26 exist",
      rows == set(range(1, 27)) and used == rows and not miss and "(A1)--(A26)" in tex,
      f"rows {min(rows)}-{max(rows)} ({len(rows)}); used-but-no-row {sorted(used - rows)}; "
      f"row-but-unused {sorted(rows - used)}; missing files {miss}")

# K9: placement and content of the paragraph
sec9 = tex[tex.index(r"\section{What the failed routes have in common}"):tex.index(r"\section{Conclusion")]
i_heur = sec9.find("A heuristic covers the boundary and topological routes.")
i_par = sec9.find(r"\emph{A hidden symmetry of supergravity is not chiral.}")
i_surv = sec9.find("What survives lies outside these classes")
flat9 = " ".join(sec9.split())
new_keys = ["KE10Test", "EHTW", "EnglertHouart", "DHNbilliards", "dBHP", "DKN", "KN13"]
cited9 = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", sec9) for c in g.split(",")}
ok9 = (0 <= i_heur < i_par < i_surv and "anticommute with this lift" in flat9 and "(A26)" in flat9
       and "the Kac--Moody obstruction are theorems" in flat9 and set(new_keys) <= cited9 and set(new_keys) <= bib)
check("K9 the paragraph is in Section 9 after the heuristic, the closing sentence names it, the new bibitems are cited",
      ok9, f"order {i_heur} < {i_par} < {i_surv}; new keys cited in Sec 9: {sorted(set(new_keys) & cited9)}")

# K10: the 7 Oct cut's text-independent checks (labels, abstract, PQ correction, must-fix items)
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
abstract = tex[tex.index(r"\begin{abstract}"):tex.index(r"\end{abstract}")]
flat = " ".join(tex.split())
cut_ok = {
    "moved-out labels gone": not [l for l in gone_labels if l in labels],
    "retained labels present": not [l for l in kept_labels if l not in labels],
    "abstract without the completions": (not [w for w in ("182", "top-quark", "Kaluza", "Planck", "criticality")
                                              if w in abstract] and "kinematic type" in abstract),
    "one-family Peccei-Quinn correction": ("are one-family" in tex.replace("\n", " ")
                                           and "Yukawa structure breaks the phase itself" in tex.replace("\n", " ")
                                           and r"\cite{DIP}" in tex),
    "must-fix M1-M9": all(s in flat for s in (
        "diagnosis of the routes tested, not a no-go theorem",
        "The three that keep the spectral action's Yukawa--gauge relations",
        "violated only through the electroweak anomaly, in units of three", "no reading has a prediction",
        "Boundaries do not select the vacuum", "Bulk fermion traces are Schur-convex",
        "the block and fibre chiralities of Proposition", r"Throughout this section \(D_F=D_E(\phi,H)\)",
        "contains no propagating component")),
}
check("K10 the 7 Oct cut's text-independent checks still hold", all(cut_ok.values()),
      f"failing {[k for k, v in cut_ok.items() if not v]}")

# K11: the snapshot of the full draft is intact
rec = json.loads((BEFORE / "SNAPSHOT_SHA256.json").read_text(encoding="utf-8"))
bad_snap = [k for k, v in rec.items() if not k.startswith("_") and (BEFORE / k).exists() and sha(BEFORE / k) != v]
absent = [k for k in ("restatement.tex", "restatement.pdf") if not (BEFORE / k).exists()]
check("K11 the snapshot before_2026-10-07/ is intact", not bad_snap and not absent,
      f"changed {bad_snap}; required but absent {absent}")

# K12: the bookkeeping records the addition
readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
book = {
    "README entry and A1-A26": "Kac–Moody paragraph" in readme and "A1–A26" in readme,
    "PAPERS row RS": "Kac–Moody paragraph" in papers,
    "START_HERE kill-test entry": "e_series_2026-10" in start and "Kac–Moody paragraph" in start,
}
check("K12 README, PAPERS and START_HERE record the addition", all(book.values()),
      f"failing {[k for k, v in book.items() if not v]}")

out = {"revision": "2026-10-07 (later): the Kac--Moody paragraph", "pages": pages,
       "restatement_tex_sha256": sha(RS / "restatement.tex"), "restatement_pdf_sha256": sha(RS / "restatement.pdf"),
       "apply_manifest_sha256": sha(HERE / "ke10_paragraph_2026-10-07_manifest.json"), "checks": checks}
(HERE / "restatement_delivery_2026-10-07_ke10_manifest.json").write_bytes(json.dumps(out, indent=1).encode("utf-8"))
print(f"{sum(c['passed'] for c in checks)}/{len(checks)} checks passed")
