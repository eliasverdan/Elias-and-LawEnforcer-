"""Post-build QA for the 2026-09-27 revision of Reading A (the physical-hierarchy revision) and the citation edit to
P1 (series/paper1_kinematic_core.tex).

Read-only apart from its manifest.  Modelled on lorentzian_repair_delivery.py.  For Reading A it checks the LaTeX log,
the page count, that labels are unique, that every reference and citation resolves, that the delivered copy is
byte-identical to the build, that every label keeps its number (so that the restatement's numbered citations of
Reading A still hold), that no withdrawn phrase survives (each checked to be present in the pre-edit snapshot, so the
check is not vacuous), that the certificate register has the rerun paragraph of A.29 and entries A.30-A.32 and every
single-file path they name exists, that the numbers quoted in the text match the records, and which sources changed
against the snapshot in results/paper_edits_2026-09-27_before/.  For P1 it checks the log, the page count, the
citations, the phrases that scripts/585_foundation_contract_audit.py tests (that script's own path to the foundation
contract predates the 22 Sep consolidation), and that the source differs from its snapshot only by the added
citation text.  Paths in the manifest are relative to the workplan root.

Run from scripts/ with a CPython 3.12 interpreter:
    python paper_edits_2026-09-27_delivery.py
"""
import hashlib
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
V94 = ROOT.parent
PAPER = ROOT / "../archive/papers/reading_A"
OUT = ROOT / "results"
BEFORE = OUT / "paper_edits_2026-09-27_before"
P1 = V94 / "archive/phase1-2/series/paper1_kinematic_core.tex"
P1_BEFORE = V94 / "archive/phase1-2/series/before_2026-09-27"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pages_of(log_text, stem):
    m = re.search(r"Output written on " + re.escape(stem) + r"\.pdf \((\d+) pages", log_text)
    return int(m.group(1)) if m else None


def bad_lines(log_text):
    return [l for l in log_text.splitlines()
            if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
            or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]


norm = lambda s: re.sub(r"\s+", " ", s)
LABEL = re.compile(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}")

# ---------------------------------------------------------------------------------------------------------------
# Reading A
# ---------------------------------------------------------------------------------------------------------------
log = (PAPER / "main.log").read_text(encoding="utf-8", errors="replace")
bad = bad_lines(log)
check("A1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = pages_of(log, "main")
pages_before = pages_of((BEFORE / "main.log").read_text(encoding="utf-8", errors="replace"), "main")
check("A2 the build reports its page count", pages is not None, f"{pages} pages (before: {pages_before})")

tex = "".join((PAPER / p.name).read_text(encoding="utf-8", errors="replace") for p in sorted(PAPER.glob("*.tex")))
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("A3 labels are unique", len(labels) == len(set(labels)), f"{len(labels)} labels, {len(set(labels))} distinct")
check("A4 every reference has a label", refs <= set(labels), f"{len(refs)} referenced, missing {sorted(refs - set(labels))}")
cites = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex) for c in g.split(",")}
main_tex = (PAPER / "main.tex").read_text(encoding="utf-8", errors="replace")
bibitems = set(re.findall(r"\\bibitem\{([^}]*)\}", main_tex))
check("A5 every citation has a bibitem", cites <= bibitems, f"{len(cites)} cited, missing {sorted(cites - bibitems)}")

delivered = ROOT / "finite_geometry_reading_A_draft.pdf"
check("A6 the delivered copy matches the build", delivered.exists() and sha(delivered) == sha(PAPER / "main.pdf"))

num_before = dict(LABEL.findall((BEFORE / "main.aux").read_text(encoding="utf-8", errors="replace")))
num_after = dict(LABEL.findall((PAPER / "main.aux").read_text(encoding="utf-8", errors="replace")))
moved = {k: (v, num_after.get(k)) for k, v in num_before.items() if num_after.get(k) != v}
check("A7 every label keeps its number", num_before and not moved and set(num_after) == set(num_before),
      f"{len(num_before)} labels; moved {moved}")

WITHDRAWN = [
    "This energetic\ntension is stated here, not resolved.",
    "The two are probably compatible as a\ndifference of regime",
    "has not been recomputed, and the question\nis open.",
    "The protocol's formal label is inconclusive only because",
    "the \\(\\Delta\\)-Hessian of \\cite{CCvS2013} at the\nphysical hierarchy \\(v/w\\sim10^{-12}\\); and the three-family version.",
    "Lorentzian lock scan are recorded in A.27--A.29;",
    "\\date{26 September 2026 (Lorentzian-repair revision)}",
]
old_tex = "".join((BEFORE / p.name).read_text(encoding="utf-8", errors="replace") for p in sorted(BEFORE.glob("*.tex")))
not_before = [w[:45] for w in WITHDRAWN if norm(w) not in norm(old_tex)]
surviving = [w[:45] for w in WITHDRAWN if norm(w) in norm(tex)]
check("A8 no withdrawn phrase survives, and each was present before the edit", not surviving and not not_before,
      f"surviving {surviving}; not present before {not_before}")

check("A9 the date line names this revision", r"\date{27 September 2026 (physical-hierarchy revision)}" in main_tex)
new_bib = ["AustermannNotice", "AustermannNoGo", "CMunification"]
check("A10 the new bibliography entries exist and are cited",
      all(b in bibitems and b in cites for b in new_bib), str([b for b in new_bib if b not in bibitems or b not in cites]))

appendix = (PAPER / "appA_numerics.tex").read_text(encoding="utf-8", errors="replace")
has = all(f"A.{k}:" in appendix for k in (29, 30, 31, 32)) and "The rerun (2026-09-26)" in appendix
check("A11 the register has the A.29 rerun paragraph and entries A.30, A.31 and A.32", has)
tail = appendix[appendix.find("A.29:"):]
named = re.findall(r"\\path\{([^}]*)\}", tail)
missing = [n for n in named if "*" not in n and not (ROOT / n).exists()]
check("A12 every single-file path named in A.29-A.32 exists", named and not missing,
      f"{len(named)} paths named, missing {missing}")

phh = json.loads((OUT / "phh_run.json").read_text(encoding="utf-8"))
cmk = json.loads((OUT / "cmk_run.json").read_text(encoding="utf-8"))
llr = json.loads((OUT / "llr_rerun.json").read_text(encoding="utf-8"))
sgl = json.loads((OUT / "sgl_tests.json").read_text(encoding="utf-8"))
h1 = phh["tests"]["H1"]
full = sorted(round(x, 6) + 0.0 for x in h1["full"])
ok = (phh["verdict"] == "SADDLE AT THE PHYSICAL HIERARCHY" and max(abs(x) for x in h1["shape"]) < 6e-13
      and h1["n_negative_full"] == 1 and abs(full[0] + 2.0) < 1e-9 and phh["tests"]["H2_saddle_condition"])
xb = sorted(round(x, 6) + 0.0 for x in h1["xblock"])
ok &= xb == [0.0] * 9 + [4.0] * 6 + [8.0]
t = cmk["tests"]
ok &= (cmk["verdict"] == "GHOSTS / HEALTHY-BY-REDUCTION" and t["T2"]["(7,7)"]["induced_signature"][:2] == [21, 24]
       and t["T3"]["K0_signature"][:2] == [32, 32] and t["T5"]["dim_hom"] == 84
       and all(v["dim_hom"] == 180 for v in t["T1"].values()) and t["T5"]["mass_form"] == [24, 0, 21])
n2 = llr["checks"]["N2"]["counts"]
ok &= (llr["label"].startswith("LOCK HOLDS") and n2["preferred"] == 90000 and n2["counterexamples"] == 0
       and n2["cases"] == 180000 and llr["N3"]["gap"] == 8333
       and [llr["N3"]["by_M"][k] for k in ("0.0003", "0.01", "0.3", "1.0", "3.0")] == [0, 75, 1650, 3953, 2655])
ok &= sgl["verdict"] == "LEAD CLOSED"
check("A13 the numbers quoted in the text match the records", ok,
      f"phh {phh['verdict']}, full[0] {full[0]}, X-block {xb[:1]}..{xb[-1:]}; cmk {cmk['verdict']}; "
      f"llr {llr['label']} {n2['preferred']}/{n2['counterexamples']} gap {llr['N3']['gap']}; sgl {sgl['verdict']}")

changed, unchanged = [], []
for p in sorted(PAPER.glob("*.tex")):
    b = BEFORE / p.name
    (changed if not b.exists() or sha(b) != sha(p) else unchanged).append(p.name)
check("A14 the pre-edit snapshot exists and only the revised sections changed",
      BEFORE.exists() and set(changed) <= {"main.tex", "sec1_intro.tex", "sec2_fibre.tex", "sec7_spectral.tex",
                                           "sec8_status.tex", "sec9_dynamics.tex", "appA_numerics.tex"},
      f"changed {changed}")

# ---------------------------------------------------------------------------------------------------------------
# P1
# ---------------------------------------------------------------------------------------------------------------
p1_log = (V94 / "series" / "paper1_kinematic_core.log").read_text(encoding="utf-8", errors="replace")
p1_bad = bad_lines(p1_log)
p1_pages = pages_of(p1_log, "paper1_kinematic_core")
p1_pages_before = pages_of((P1_BEFORE / "paper1_kinematic_core.log").read_text(encoding="utf-8", errors="replace"),
                           "paper1_kinematic_core")
check("P1 LaTeX log is clean and reports its page count", not p1_bad and p1_pages is not None,
      f"{len(p1_bad)} offending lines; {p1_pages} pages (before: {p1_pages_before})")
p1 = P1.read_text(encoding="utf-8", errors="replace")
p1_cites = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", p1) for c in g.split(",")}
p1_bib = set(re.findall(r"\\bibitem\{([^}]*)\}", p1))
check("P2 every P1 citation has a bibitem, and the two new entries are cited",
      p1_cites <= p1_bib and {"AustermannNotice2026", "AustermannNoGo2026"} <= (p1_cites & p1_bib),
      f"missing {sorted(p1_cites - p1_bib)}")


def between(s, a, b):
    i = s.find(a)
    j = s.find(b, i + len(a)) if i >= 0 else -1
    return s[i:j] if i >= 0 and j >= 0 else ""


phrase = lambda s, x: norm(x) in norm(s)
p1_abs = between(p1, r"\begin{abstract}", r"\end{abstract}")
p1_inputs = between(p1, r"\section{Inputs, claim, and limitations}", r"\section")
ok_found = (not phrase(p1_abs, "Chirality forces that regime") and phrase(p1_abs, "selecting $\\lambda=-1/2$")
            and phrase(p1_abs, "does not assert a physical field") and phrase(p1_inputs, "(I1)")
            and phrase(p1_inputs, "Fibre selector") and phrase(p1_inputs, "(I2)")
            and phrase(p1_inputs, "Physical extension") and r"\begin{corollary}[No ledger reduction]" in p1
            and phrase(p1, "pseudoreal") and phrase(p1, "global-anomaly analysis"))
check("P3 the foundation-contract phrases of scripts/585_foundation_contract_audit.py are intact", ok_found)
added = [
    ("; he has since withdrawn\r\nthe frame-free bidoublet reading, the claim that no gauge group is assumed and\r\n"
     "his Gauss-equation Yang--Mills term~\\cite{AustermannNotice2026,AustermannNoGo2026}.\r\nSections", ".  Sections"),
    ("\r\n\r\n\\bibitem{AustermannNotice2026}\r\n  S.~Austermann, ``The Lorentzian DeWitt metric and the Pati--Salam gauge\r\n"
     "  group,'' Zenodo, v6 with the correction notice of 15 September 2026,\r\n  doi:10.5281/zenodo.20447801.\r\n\r\n"
     "\\bibitem{AustermannNoGo2026}\r\n  S.~Austermann, ``No covariant reduction of $O(6,4)$ to Pati--Salam: the\r\n"
     "  pre-registered kill test,'' Zenodo (2026), doi:10.5281/zenodo.22779766.\r\n", "\r\n"),
]
raw_new = P1.read_bytes().decode("utf-8")
undone = raw_new
for new, old in added:
    undone = undone.replace(new, old, 1)
check("P4 the P1 source differs from its snapshot only by the added citation text",
      undone.encode("utf-8") == (P1_BEFORE / "paper1_kinematic_core.tex").read_bytes())

manifest = {
    "note": "2026-09-27 revision of paper_reading_A (physical-hierarchy revision) and the P1 citation edit",
    "paths_are": "relative to the workplan root (P1: relative to the repository root)",
    "pages": pages, "pages_before": pages_before, "p1_pages": p1_pages, "p1_pages_before": p1_pages_before,
    "checks": checks,
    "changed_sources": changed,
    "files": sorted(({"path": p.relative_to(ROOT).as_posix(), "sha256": sha(p)}
                     for p in list(PAPER.glob("*.tex")) + [PAPER / "main.pdf", delivered]),
                    key=lambda r: r["path"])
    + [{"path": "archive/phase1-2/series/paper1_kinematic_core.tex", "sha256": sha(P1)},
       {"path": "archive/phase1-2/series/paper1_kinematic_core.pdf", "sha256": sha(V94 / "archive/phase1-2/series/paper1_kinematic_core.pdf")}],
}
(OUT / "paper_edits_2026-09-27_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed; wrote results/paper_edits_2026-09-27_manifest.json")
sys.exit(0 if passed == len(checks) else 1)
