"""Post-build QA for the 2026-09-22 independent-audit integration.

Read-only apart from its manifest.  Checks the LaTeX log, that every
reference resolves, the page count, and that the delivered copy is
byte-identical to the build; then records a manifest.

Unlike the earlier delivery manifests, paths are stored relative to the
workplan root, so the record survives the workplan being moved.

Run from scripts/ with a CPython 3.12 interpreter:
    python audit_integration_delivery.py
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

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


log = (PAPER / "main.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines()
       if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("C1 LaTeX log has no error, undefined reference, overfull box or warning",
      not bad, f"{len(bad)} offending lines")

pages = re.search(r"Output written on main\.pdf \((\d+) pages", log)
check("C2 the build reports its page count", pages, pages.group(1) if pages else "absent")

# every \label is unique and every \ref has a label
tex = "".join((PAPER / p.name).read_text(encoding="utf-8", errors="replace")
              for p in sorted(PAPER.glob("*.tex")))
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("C3 labels are unique", len(labels) == len(set(labels)),
      f"{len(labels)} labels, {len(set(labels))} distinct")
check("C4 every reference has a label", refs <= set(labels),
      f"{len(refs)} referenced, missing {sorted(refs - set(labels))}")

cites = set(re.findall(r"\\cite\{([^}]*)\}", tex))
cites = {c.strip() for group in cites for c in group.split(",")}
bibitems = set(re.findall(r"\\bibitem\{([^}]*)\}",
                          (PAPER / "main.tex").read_text(encoding="utf-8", errors="replace")))
check("C5 every citation has a bibitem", cites <= bibitems,
      f"missing {sorted(cites - bibitems)}")

delivered = ROOT / "finite_geometry_reading_A_draft.pdf"
check("C6 the delivered copy matches the build",
      delivered.exists() and sha(delivered) == sha(PAPER / "main.pdf"))

# The audit's change list is applied: no withdrawn phrasing survives
# anywhere.  A first pass checked three strings in three files and missed
# five surviving assertions in untouched passages, so this scans every
# section.  Each phrase asserts a tree-level vacuum verdict that audit error
# E1 downgraded to "not decided", or inverts the twist symbol argument.
WITHDRAWN = [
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

required = ["prop:no-tree-vacuum", "sec:rg", "sec:twist", "sec:a6"]
check("C8 the new propositions and sections are present",
      all(r in labels for r in required),
      str([r for r in required if r not in labels]))

manifest = {
    "note": "2026-09-22 independent-audit integration of paper_reading_A",
    "paths_are": "relative to the workplan root",
    "pages": int(pages.group(1)) if pages else None,
    "checks": checks,
    "files": sorted(
        ({"path": p.relative_to(ROOT).as_posix(), "sha256": sha(p)}
         for p in list(PAPER.glob("*.tex")) + [PAPER / "main.pdf", delivered]),
        key=lambda r: r["path"]),
}
(OUT / "audit_integration_manifest.json").write_text(
    json.dumps(manifest, indent=2), encoding="utf-8")

passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed; "
      f"wrote results/audit_integration_manifest.json")
sys.exit(0 if passed == len(checks) else 1)
