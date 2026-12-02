"""Post-build QA for the 27 September 2026 revision of the restatement paper.

Read-only apart from its manifest. Modelled on restatement_delivery_2026-09-26.py. It checks the LaTeX log, the page
count, that labels are unique, that every reference and citation resolves, that the new bibliography entries exist and
are cited, that no withdrawn phrase survives (each checked to be present in the pre-edit snapshot, so the check is not
vacuous), that every theorem-type number cited from Reading A exists in Reading A's current build and the mapped ones
point where intended, that Reading A's appendix entries cited here exist, that the appendix rows A14-A16 exist and the
files they name exist, and which files changed against the snapshot in restatement_paper/before_2026-09-27/.

Run from restatement_paper/checks/ with a CPython 3.12 interpreter:
    python restatement_delivery_2026-09-27.py
"""
import hashlib
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BEFORE = RS / "before_2026-09-27"
RA = ROOT / "reading_A"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


norm = lambda s: re.sub(r"\s+", " ", s)
log = (RS / "restatement.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines() if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("C1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = int(re.search(r"Output written on restatement\.pdf \((\d+) pages", log).group(1))
pages_before = int(re.search(r"Output written on restatement\.pdf \((\d+) pages",
                             (BEFORE / "restatement.log").read_text(encoding="utf-8", errors="replace")).group(1))
check("C2 the build reports its page count", pages > 0, f"{pages} pages (before: {pages_before})")

tex = (RS / "restatement.tex").read_text(encoding="utf-8")
old = (BEFORE / "restatement.tex").read_text(encoding="utf-8")
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("C3 labels are unique", len(labels) == len(set(labels)), f"{len(labels)} labels")
check("C4 every reference has a label", refs <= set(labels), f"missing {sorted(refs - set(labels))}")
cites = {c.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex) for c in g.split(",")}
bib = set(re.findall(r"\\bibitem\{([^}]*)\}", tex))
check("C5 every citation has a bibitem", cites <= bib, f"missing {sorted(cites - bib)}")
new_bib = ("AustermannNotice", "AustermannNoGo", "CMunification")
check("C6 the new bibliography entries exist and are cited", all(b in bib and b in cites for b in new_bib),
      str([b for b in new_bib if b not in bib or b not in cites]))

WITHDRAWN = [
    "The protocol's label is\nformally inconclusive because one finite-difference sub-check had an\nunreachable tolerance",
    "one-sided cutoff class, with a formally inconclusive numerical check",
    "and the one-sided Lorentzian class up to a\nformally inconclusive numerical check",
    "the comparison at the\nphysical hierarchy \\(v/w\\sim10^{-12}\\) has not been made.",
    "(d) A completion that breaks the Yukawa--gauge sum rule",
    "\\date{24 September 2026; revised 26 September 2026}",
]
present_before = [w[:40] for w in WITHDRAWN if norm(w) not in norm(old)]
gone = [w[:40] for w in WITHDRAWN if norm(w) in norm(tex)]
check("C7 no withdrawn phrase survives, and each was present before the edit", not gone and not present_before,
      f"surviving {gone}; not present before {present_before}")

aux = (RA / "main.aux").read_text(encoding="utf-8", errors="replace")
num2labels = {}
for lab, num in re.findall(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux):
    num2labels.setdefault(num, []).append(lab)
cited = re.findall(r"\\cite\[(Thms?|Prop|Rem|Lem|Cor)\.~([0-9]+\.[0-9]+)(?:--([0-9]+\.[0-9]+))?(?:\([a-z]+\))?\]\{ReadingA\}", tex)
missing = [f"{k}. {a}" for k, a, b in cited if a not in num2labels or (b and b not in num2labels)]
want = {"Rem.~7.5": "rem:lock-sectors", "Prop.~7.6": "prop:unit-outside", "Rem.~7.4": "rem:lorentzian-lock",
        "Thm.~4.2": "thm:menu", "Prop.~4.9": "prop:wick", "Thm.~7.3": "thm:lock"}
bad_map = [key for key, lab in want.items()
           if f"\\cite[{key}]{{ReadingA}}" not in tex or lab not in num2labels.get(key.split("~")[1], [])]
check("C8 every theorem-type number cited from Reading A exists and the mapped ones point where intended",
      not missing and not bad_map, f"{len(cited)} citations, missing {missing}; bad map {bad_map}")
ra_app = (RA / "appA_numerics.tex").read_text(encoding="utf-8", errors="replace")
app_cited = re.findall(r"\\cite\[App\.~A, (A\.[0-9]+)(?:--(A\.[0-9]+))?\]\{ReadingA\}", tex)
def app_entry(x):
    """Reading A writes its early entries as \\item[A.1 title] and its later ones as \\paragraph{A.27: title}."""
    return re.search(r"(\\item\[|\\paragraph\{)" + re.escape(x) + r"[ :]", ra_app) is not None


app_missing = [x for a, b in app_cited for x in (a, b) if x and not app_entry(x)]
check("C9 every Reading A appendix entry cited here exists", app_cited and not app_missing,
      f"{len(app_cited)} citations, missing {app_missing}")

appendix = tex[tex.index("\\section{Sources and numerical checks}"):]
named = ["../../code/RESULTS_2026-09-26_lorentzian_lock_rerun.md", "../../code/scripts/llr_rerun.py",
         "../../code/RESULTS_2026-09-27_physical_hierarchy_hessian.md",
         "../../code/scripts/phh_run.py", "../../code/scripts/phh_common.py",
         "../../code/RESULTS_2026-09-27_cm_enlarged_tangent_group.md",
         "../../code/scripts/cmk_run.py"]
miss = [n for n in named if not (ROOT / n).exists()]
texnames = [n.split("/")[-1].replace("_", "\\_") for n in named]
absent = [n for n in texnames if n not in appendix]
check("C10 the appendix rows A14-A16 exist and name existing files",
      all(f"A{k} &" in appendix for k in (14, 15, 16)) and not miss and not absent,
      f"missing files {miss}; not named {absent}")

changed = [p.name for p in (RS / "restatement.tex", RS / "restatement.pdf", RS / "restatement.log")
           if sha(p) != sha(BEFORE / p.name)]
check("C11 the snapshot exists and the source changed", BEFORE.exists() and "restatement.tex" in changed, str(changed))

manifest = {"note": "2026-09-27 revision of restatement_paper", "pages": pages, "pages_before": pages_before,
            "checks": checks, "files": [{"path": p.name, "sha256": sha(p)} for p in
                                        (RS / "restatement.tex", RS / "restatement.pdf")]}
(HERE / "restatement_delivery_2026-09-27_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed; wrote checks/restatement_delivery_2026-09-27_manifest.json")
sys.exit(0 if passed == len(checks) else 1)
