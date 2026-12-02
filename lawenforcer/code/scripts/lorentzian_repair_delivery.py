"""Post-build QA for the 2026-09-26 Lorentzian-repair revision of Reading A.

Read-only apart from its manifest.  Modelled on missing_ingredients_delivery.py: checks the LaTeX log, the page
count, that labels are unique, that every reference and citation resolves, that the delivered copy is
byte-identical to the build, that the new labels are present, that no withdrawn phrase survives in any section,
that the certificate register has entries A.27-A.29 and every single-file path they name exists, that the numbers
quoted in the text match the records, and which sources changed against the pre-edit snapshot in
results/lorentzian_repair_before/.  Paths in the manifest are relative to the workplan root.

Run from scripts/ with a CPython 3.12 interpreter:
    python lorentzian_repair_delivery.py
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
BEFORE = OUT / "lorentzian_repair_before"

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
pages_before = pages_of((BEFORE / "main.log").read_text(encoding="utf-8", errors="replace"))
check("C2 the build reports its page count", pages is not None, f"{pages} pages (before: {pages_before})")

tex = "".join((PAPER / p.name).read_text(encoding="utf-8", errors="replace") for p in sorted(PAPER.glob("*.tex")))
labels = re.findall(r"\\label\{([^}]*)\}", tex)
refs = set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex))
check("C3 labels are unique", len(labels) == len(set(labels)), f"{len(labels)} labels, {len(set(labels))} distinct")
check("C4 every reference has a label", refs <= set(labels), f"{len(refs)} referenced, missing {sorted(refs - set(labels))}")

cites = set(re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex))
cites = {c.strip() for group in cites for c in group.split(",")}
main_tex = (PAPER / "main.tex").read_text(encoding="utf-8", errors="replace")
bibitems = set(re.findall(r"\\bibitem\{([^}]*)\}", main_tex))
check("C5 every citation has a bibitem", cites <= bibitems, f"{len(cites)} cited, missing {sorted(cites - bibitems)}")

delivered = ROOT / "finite_geometry_reading_A_draft.pdf"
check("C6 the delivered copy matches the build", delivered.exists() and sha(delivered) == sha(PAPER / "main.pdf"))

# Withdrawn phrasing: the claims of the earlier revisions that the repair supersedes.
WITHDRAWN = [
    "Assumption\n\\ref{ass:A} is the statement that we take the second",
    "four candidate finite readings include exactly two",
    "only the readings with\nthe weak chirality as fundamental symmetry have a definite kinetic metric",
    "A second decision remains open: the finite Krein form",
    "\\item the reading decisions of Section~\\ref{sec:reading}: the separated\nreading, and the finite Krein form.",
    "in\nreading A the fibre is finite, so the only Lorentzian issue is the base",
    "or to the Lorentzian or Krein setting",
    "We adopt the unrestricted Weyl Grassmann bilinear; no equivalence",
    "\\beta=\\beta_M\\otimes\\chip\\) and\n\\(D=i\\gamma^\\mu\\partial_\\mu\\otimes1+\\chi_M\\otimes D_F\\), the adopted action",
    "\\bigl(i\\gamma^\\mu\\nabla^{\\rm gauge}_\\mu+\\chi_M\\otimes D_L\\bigr)",
    "The fermionic prescription is the unrestricted\nWeyl Grassmann bilinear.",
]
norm = lambda s: re.sub(r"\s+", " ", s)
gone = [(p.name, w[:50]) for p in sorted(PAPER.glob("*.tex")) for w in WITHDRAWN
        if norm(w) in norm(p.read_text(encoding="utf-8", errors="replace"))]
check("C7 no withdrawn phrasing survives in any section", not gone, str(gone))

required = ["thm:shells", "thm:repair", "rem:repair", "eq:weyl-form", "rem:lorentzian-lock",
            "prop:readings", "tab:readings", "thm:menu", "prop:vectors", "thm:physical", "thm:fermionic",
            "sec:adopted", "prop:wick", "prop:signs"]
check("C8 the new and revised labels are present", all(r in labels for r in required),
      str([r for r in required if r not in labels]))

check("C9 the date line names this revision", r"\date{26 September 2026 (Lorentzian-repair revision)}" in main_tex)

new_bib = ["Barrett2007", "DangWrochna"]
check("C10 the new bibliography entries exist and are cited",
      all(b in bibitems and b in cites for b in new_bib), str([b for b in new_bib if b not in bibitems or b not in cites]))

appendix = (PAPER / "appA_numerics.tex").read_text(encoding="utf-8", errors="replace")
check("C11 the certificate register has entries A.27, A.28 and A.29",
      all(f"A.{k}:" in appendix for k in (27, 28, 29)))

tail = appendix[appendix.find("A.27:"):]
named = re.findall(r"\\path\{([^}]*)\}", tail)
missing = [n for n in named if "*" not in n and not (ROOT / n).exists()]
check("C12 every single-file path named in A.27-A.29 exists", not missing, f"{len(named)} paths named, missing {missing}")

# Numbers quoted in the text against the records.
rar = json.loads((OUT / "rar_repair.json").read_text(encoding="utf-8"))
j1 = json.loads((OUT / "lsa_job1.json").read_text(encoding="utf-8"))
j2 = json.loads((OUT / "lsa_job2.json").read_text(encoding="utf-8"))
q1 = rar["Q1"]["data"]
herm = {k: v["herm_dim"] for k, v in q1.items()}
ok_n = (rar["verdicts"]["Q1"] == "UNIQUE REPAIR" and rar["verdicts"]["Q2"] == "REPAIR HEALTHY"
        and [herm[str(("J+", b))] for b in ("1", "gF", "chi+", "chi-")] == [272, 0, 128, 144]
        and [herm[str(("J-", b))] for b in ("1", "gF", "chi+", "chi-")] == [240, 0, 128, 112]
        and q1[str(("J-", "gF"))]["menu_dim"] == 272 and q1[str(("J+", "gF"))]["menu_dim"] == 240
        and rar["Q2"]["G"]["eq_repaired"] == {"segre": 24, "rank2": 13, "dirac": 40, "full": 24}
        and rar["Q2"]["H"]["dims"]["R_full"] == 24
        and j1["label"] == "TACHYONIC-nu")
nuc = sorted(round(z[0], 6) for z in j1["points"]["central f=0.7"]["nu_E2"])
ok_n &= nuc[0] == -0.353964 and nuc[-1] == -0.011036
n2 = j2["checks"]["N2"]["counts"]
ok_n &= (n2.get("counterexamples") == 0 and n2.get("preferred") == 90000 and n2.get("cases") == 180000
         and j2.get("N3", {}).get("gap") == 7715)
check("C13 the numbers quoted in the text match the records", ok_n,
      f"herm dims {herm}; central nu E^2 {nuc[0]}, {nuc[-1]}; N2 {n2.get('preferred')}/{n2.get('counterexamples')}; "
      f"N3 {j2.get('N3', {}).get('gap')}")

cert = (OUT / "lorentzian_repair_certificates_run1_output.txt").read_text(encoding="utf-8", errors="replace")
check("C14 the exact-identity certificates all pass", "ALL PASS" in cert and "FAIL" not in cert)

changed, unchanged = [], []
for p in sorted(PAPER.glob("*.tex")):
    b = BEFORE / p.name
    (changed if not b.exists() or sha(b) != sha(p) else unchanged).append(p.name)
check("C15 the pre-edit snapshot exists and only the revised sections changed",
      BEFORE.exists() and set(changed) <= {
          "main.tex", "sec1_intro.tex", "sec4_lorentzian.tex", "sec6_dirac.tex", "sec7_spectral.tex",
          "sec7c_join.tex", "sec8_status.tex", "sec9_dynamics.tex", "appA_numerics.tex"},
      f"changed {changed}")

manifest = {
    "note": "2026-09-26 Lorentzian-repair revision of paper_reading_A",
    "paths_are": "relative to the workplan root",
    "pages": pages,
    "pages_before": pages_before,
    "checks": checks,
    "changed_sources": changed,
    "files": sorted(({"path": p.relative_to(ROOT).as_posix(), "sha256": sha(p)}
                     for p in list(PAPER.glob("*.tex")) + [PAPER / "main.pdf", delivered]),
                    key=lambda r: r["path"]),
}
(OUT / "lorentzian_repair_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed; wrote results/lorentzian_repair_manifest.json")
sys.exit(0 if passed == len(checks) else 1)
