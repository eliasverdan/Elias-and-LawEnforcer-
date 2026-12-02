"""Post-build QA for the 26 September 2026 revision of the restatement paper.

Read-only apart from its manifest. It checks the LaTeX log, the page count, that labels are unique, that every
reference and citation resolves, that the new labels are present, that no withdrawn phrase survives (each checked to
be present in the pre-edit snapshot, so the check is not vacuous), that every theorem-type number cited from Reading A
exists in Reading A's current build and that the renumbered citations point where intended, that the T1 insert's body
went in verbatim apart from the stated macro and appendix-tag substitutions, and which files changed against the
snapshot in restatement_paper/before_2026-09-26/.

Run from restatement_paper/checks/ with a CPython 3.12 interpreter:
    python restatement_delivery_2026-09-26.py
"""
import hashlib
import json
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
BEFORE = RS / "before_2026-09-26"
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

new_labels = ["prop:lorentzian", "prop:classlock", "rem:gauge-caveat", "prop:chargebit", "prop:orbifold-lift"]
check("C6 the new labels are present", all(l in labels for l in new_labels), str([l for l in new_labels if l not in labels]))
check("C7 the new bibliography entries exist and are cited", all(b in bib and b in cites for b in ("BBB", "DangWrochna")))

WITHDRAWN = [
    "the fixed-norm maximum persists on every curved or compact\nbackground. (Lemma",
    "Theorem~\\ref{thm:lockcurved} extends the lock to curved and\ncompact backgrounds for completely monotone cutoffs. The tests of",
    "or to Lorentzian or Krein signature.",
    "and for every\ncompletely monotone cutoff on any curved or compact background. No boundary",
    "and the choice of\nfinite Krein form in the Lorentzian formulation.",
    "No input has been removed by a mechanism.",
    "order, and a Lorentzian spectral action. Curved and compact backgrounds are\nsettled by",
    "\\cite[Rem.~7.4]{ReadingA}. Theorem~\\ref{thm:lockcurved} below",
    "\\cite[Prop.~7.5]{ReadingA}",
    "draft, 23 September 2026.",
]
present_before = [w[:40] for w in WITHDRAWN if norm(w) not in norm(old)]
gone = [w[:40] for w in WITHDRAWN if norm(w) in norm(tex)]
check("C8 no withdrawn phrase survives, and each was present before the edit", not gone and not present_before,
      f"surviving {gone}; not present before {present_before}")

# Reading A citations: every Thm/Prop/Rem/Lemma/Cor number cited must exist in Reading A's current aux; the
# renumbered ones must point to the intended labels.
aux = (RA / "main.aux").read_text(encoding="utf-8", errors="replace")
num2labels = {}
for lab, num in re.findall(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux):
    num2labels.setdefault(num, []).append(lab)
cited = re.findall(r"\\cite\[(Thms?|Prop|Rem|Lem|Cor)\.~([0-9]+\.[0-9]+)(?:--([0-9]+\.[0-9]+))?(?:\([a-z]+\))?\]\{ReadingA\}", tex)
missing = [f"{k}. {a}" for k, a, b in cited if a not in num2labels or (b and b not in num2labels)]
check("C9 every theorem-type number cited from Reading A exists in its current build", not missing,
      f"{len(cited)} citations, missing {missing}")
want = {"Rem.~7.5": "rem:lock-sectors", "Prop.~7.6": "prop:unit-outside", "Rem.~7.4": "rem:lorentzian-lock",
        "Thm.~4.2": "thm:menu", "Prop.~4.9": "prop:wick", "Thm.~7.3": "thm:lock"}
bad_map = []
for key, lab in want.items():
    num = key.split("~")[1]
    if f"\\cite[{key}]{{ReadingA}}" not in tex or lab not in num2labels.get(num, []):
        bad_map.append(key)
thms = ["thm:physical", "thm:shells", "thm:repair", "rem:repair", "thm:fermionic"]
rng_ok = "\\cite[Thms.~4.4--4.8]{ReadingA}" in tex and all(
    any(l == t for l in sum((num2labels.get(f"4.{k}", []) for k in range(4, 9)), [])) for t in thms)
check("C10 the renumbered and new Reading A citations point where intended", not bad_map and rng_ok,
      f"bad {bad_map}; Thms 4.4-4.8 cover {thms}: {rng_ok}")

ins = (ROOT / "../../code/studies/dynamics_tests_2026-09-25/T1_restatement_insert.tex").read_text(encoding="utf-8")
body = ins[ins.index("\\subsection{Flat gauge backgrounds}"):ins.index("% ---- replacement")].rstrip()
body = body.replace("\\H_R", "\\HH_R").replace("\\H_L", "\\HH_L")
body = body.replace("see the note in A\\,T1", "see (A13)").replace("(A\\,T1)", "(A13)").replace("of A\\,T1)", "of (A13))")
body = body.replace("H_F", "\\Hf")
check("C11 the T1 insert went in verbatim up to the stated substitutions", norm(body) in norm(tex))

appendix = tex[tex.index("\\section{Sources and numerical checks}"):]
paths = re.findall(r"\\texttt\{([^}]*)\}", appendix)
named = ["../../code/RESULTS_2026-09-25_T1_topology_check.md", "../../code/scripts/dt1_run.py",
         "../../code/results/dt1_run_run2_output.txt",
         "../../code/RESULTS_2026-09-26_lorentzian_spectral_action.md",
         "../../code/RESULTS_2026-09-26_reading_A_lorentzian_repair.md",
         "../../code/scripts/lsa_job1_mass_shell.py", "../../code/scripts/lsa_job2_lorentzian_lock.py",
         "../../code/scripts/rar_repair.py", "../../code/scripts/lorentzian_repair_certificates.py"]
miss = [n for n in named if not (ROOT / n).exists()]
check("C12 the appendix rows A13 and A14 exist and the files they name exist",
      "A13 &" in appendix and "A14 &" in appendix and not miss, f"missing {miss}")

changed = [p.name for p in (RS / "restatement.tex", RS / "restatement.pdf", RS / "restatement.log")
           if sha(p) != sha(BEFORE / p.name)]
check("C13 the snapshot exists and the source changed", BEFORE.exists() and "restatement.tex" in changed, str(changed))

manifest = {"note": "2026-09-26 revision of restatement_paper", "pages": pages, "pages_before": pages_before,
            "checks": checks, "files": [{"path": p.name, "sha256": sha(p)} for p in
                                        (RS / "restatement.tex", RS / "restatement.pdf")]}
(HERE / "restatement_delivery_2026-09-26_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed; wrote checks/restatement_delivery_2026-09-26_manifest.json")
sys.exit(0 if passed == len(checks) else 1)
