"""Post-build QA for the 2026-09-23 missing-ingredients revision of Reading A.

Read-only apart from its manifest.  Modelled on audit_integration_delivery.py:
checks the LaTeX log, the page count, that labels are unique, that every
reference and citation resolves, that the delivered copy is byte-identical
to the build, that the new labels are present, and that no withdrawn phrase
survives in any section (the revision's own list plus the 22 September C7
list).  It also records which sources changed against the pre-edit snapshot
in results/missing_ingredients_before/.  Paths in the manifest are relative
to the workplan root.

Run from scripts/ with a CPython 3.12 interpreter:
    python missing_ingredients_delivery.py
"""
import hashlib
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parent
PAPER = ROOT / "../archive/papers/reading_A"
OUT = ROOT / "results"
BEFORE = OUT / "missing_ingredients_before"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pages_of(log_text):
    m = re.search(r"Output written on main\.pdf \((\d+) pages", log_text)
    return int(m.group(1)) if m else None


log = (PAPER / "main.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines()
       if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("C1 LaTeX log has no error, undefined reference, overfull box or warning",
      not bad, f"{len(bad)} offending lines")

pages = pages_of(log)
before_log = BEFORE / "main.log"
pages_before = (pages_of(before_log.read_text(encoding="utf-8", errors="replace"))
                if before_log.exists() else None)
check("C2 the build reports its page count", pages is not None,
      f"{pages} pages (before: {pages_before})")

tex = "".join((PAPER / p.name).read_text(encoding="utf-8", errors="replace")
              for p in sorted(PAPER.glob("*.tex")))
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("C3 labels are unique", len(labels) == len(set(labels)),
      f"{len(labels)} labels, {len(set(labels))} distinct")
check("C4 every reference has a label", refs <= set(labels),
      f"{len(refs)} referenced, missing {sorted(refs - set(labels))}")

# \cite{...} and \cite[...]{...}
cites = set(re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex))
cites = {c.strip() for group in cites for c in group.split(",")}
bibitems = set(re.findall(r"\\bibitem\{([^}]*)\}",
                          (PAPER / "main.tex").read_text(encoding="utf-8", errors="replace")))
check("C5 every citation has a bibitem", cites <= bibitems,
      f"{len(cites)} cited, missing {sorted(cites - bibitems)}")

delivered = ROOT / "finite_geometry_reading_A_draft.pdf"
check("C6 the delivered copy matches the build",
      delivered.exists() and sha(delivered) == sha(PAPER / "main.pdf"))

# Withdrawn phrasing.  The first three are this revision's corrections: the
# nu_R direction is not selected by order one alone (the photon condition is
# needed, and after the lock theorem the choice is an input), and the missing
# ingredient is a negative purity-type single trace under a dominant double
# trace, not "a multi-trace term".  The rest is the 22 September C7 list.
WITHDRAWN = [
    "selected by the order-one axiom",
    "requires a multi-trace term",
    "a multi-trace term in the finite space",
    "still selects the wrong",
    "the strict trace potential still fails",
    "unstable even after restricting",
    "vacuum obstruction",
    "unstable saddle",
    "stationary saddle",
    "global minimum and surviving",
    "does not remove the strict spectral vacuum",
    "select it dynamically",
    "symbol argument bounding",
]
gone = [(p.name, s) for p in sorted(PAPER.glob("*.tex")) for s in WITHDRAWN
        if s in p.read_text(encoding="utf-8", errors="replace")]
check("C7 no withdrawn phrasing survives in any section", not gone, str(gone))

required = ["sec:lock", "thm:lock", "sec:tworegion",
            "prop:schur", "rem:lock-sectors", "prop:unit-outside",
            "ass:vacuum", "sec:reading"]
check("C8 the new labels are present",
      all(r in labels for r in required),
      str([r for r in required if r not in labels]))

main_tex = (PAPER / "main.tex").read_text(encoding="utf-8", errors="replace")
check("C9 the date line names this revision",
      r"\date{23 September 2026 (missing-ingredients revision)}" in main_tex)

new_bib = ["Li1974", "KuchimanchiMohapatra", "BoyleFarnsworth",
           "JackiwRebbi", "Beenakker", "ALMR"]
check("C10 the new bibliography entries exist and are cited",
      all(b in bibitems and b in cites for b in new_bib),
      str([b for b in new_bib if b not in bibitems or b not in cites]))

appendix = (PAPER / "appA_numerics.tex").read_text(encoding="utf-8", errors="replace")
check("C11 the certificate register has entries A.25 and A.26",
      "A.25:" in appendix and "A.26:" in appendix)

# Every script and log path named in A.25/A.26 that is a single file exists.
tail = appendix[appendix.find("A.25:"):]
named = re.findall(r"\\path\{([^}]*)\}", tail)
missing = []
work = ROOT / "studies/missing_ingredients_2026-09-22"
for n in named:
    if "*" in n or "runN" in n:
        continue
    candidates = [ROOT / n, work / n, work / "working" / n,
                  work / "working" / "stage2" / n,
                  work / "working" / "stage2" / "referee" / n,
                  work / "working" / "stage4" / "referee" / n]
    if not any(c.exists() for c in candidates):
        missing.append(n)
check("C12 every single-file path named in A.25 and A.26 exists",
      not missing, f"{len(named)} paths named, missing {missing}")

# Source changes against the pre-edit snapshot.
changed, unchanged = [], []
for p in sorted(PAPER.glob("*.tex")):
    b = BEFORE / p.name
    (changed if not b.exists() or sha(b) != sha(p) else unchanged).append(p.name)
check("C13 the pre-edit snapshot exists and the unedited sections are unchanged",
      BEFORE.exists() and set(changed) <= {
          "main.tex", "sec1_intro.tex", "sec3b_correlated.tex",
          "sec7_spectral.tex", "sec8_status.tex", "sec9_dynamics.tex",
          "appA_numerics.tex"},
      f"changed {changed}")

manifest = {
    "note": "2026-09-23 missing-ingredients revision of paper_reading_A",
    "paths_are": "relative to the workplan root",
    "pages": pages,
    "pages_before": pages_before,
    "checks": checks,
    "changed_sources": changed,
    "files": sorted(
        ({"path": p.relative_to(ROOT).as_posix(), "sha256": sha(p)}
         for p in list(PAPER.glob("*.tex")) + [PAPER / "main.pdf", delivered]),
        key=lambda r: r["path"]),
}
(OUT / "missing_ingredients_manifest.json").write_text(
    json.dumps(manifest, indent=2), encoding="utf-8")

passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed; "
      f"wrote results/missing_ingredients_manifest.json")
sys.exit(0 if passed == len(checks) else 1)
