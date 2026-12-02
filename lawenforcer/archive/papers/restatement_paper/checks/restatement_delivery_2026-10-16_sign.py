"""Post-build QA for the 16 October 2026 edit of the restatement: Remark rem:sign (where the sign comes from, and what
it means) and its companion edits.

Read-only apart from its manifest. It checks:
  - the LaTeX log, the page count (41), unique labels, resolving references and citations, no uncited bibitem;
  - that restatement.tex is exactly the committed text of 6efa277 with the seven edits that
    checks/sign_reading_2026-10-16/apply_draft.py declares (S1-S7), and nothing else, and that the apply manifest matches;
  - the content of the edit (the remark, the LMS bibitem, the GaugeMetric fourth version, check row A31, (A1)-(A31));
  - that the snapshot before_2026-10-07/ is intact;
  - that README, PAPERS and START_HERE record the edit.

The Martin QA (restatement_delivery_2026-10-15_martin.py) pins restatement.tex to a73a233 plus its two edits; 6efa277
is that text, and this edit adds seven on top, so the Martin QA's text pin no longer applies to the current text. This
script replaces it for the current text.

Run from restatement_paper/checks/ after the build:
    python restatement_delivery_2026-10-16_sign.py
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
BASE = "6efa277"

checks = []


def check(name, condition, detail=""):
    checks.append({"name": name, "passed": bool(condition), "detail": str(detail)})
    print(f"[{'PASS' if condition else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))
    return bool(condition)


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


log = (RS / "restatement.log").read_text(encoding="utf-8", errors="replace")
bad = [l for l in log.splitlines() if l.startswith("!") or "undefined" in l.lower() or "Overfull" in l
       or "LaTeX Warning:" in l or "Package hyperref Warning:" in l]
check("K1 LaTeX log has no error, undefined reference, overfull box or warning", not bad, f"{len(bad)} offending lines")
pages = int(re.search(r"Output written on restatement\.pdf \((\d+) pages", log).group(1))
check("K2 the page count is 41 (40 before the edit)", pages == 41, f"{pages} pages")

tex_bytes = (RS / "restatement.tex").read_bytes()
tex = tex_bytes.decode("utf-8")
labels = re.findall(r"\\label\{([^}]+)\}", tex)
dups = sorted({l for l in labels if labels.count(l) > 1})
check("K3 labels are unique", not dups, f"{len(labels)} labels, duplicates {dups}")

aux = (RS / "restatement.aux").read_text(encoding="utf-8", errors="replace")
cites = set()
for m in re.finditer(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", tex):
    cites.update(k.strip() for k in m.group(1).split(","))
bibitems = set(re.findall(r"\\bibitem\{([^}]+)\}", tex))
check("K4 every citation has a bibitem and every bibitem is cited", cites <= bibitems and bibitems <= cites,
      f"uncited {sorted(bibitems - cites)}, missing {sorted(cites - bibitems)}")

# K5: the text is exactly 6efa277 plus the seven declared edits
spec = importlib.util.spec_from_file_location("apply_draft", HERE / "sign_reading_2026-10-16" / "apply_draft.py")
ad = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ad)
base = subprocess.run(["git", "show", f"{BASE}:restatement_paper/restatement.tex"], cwd=ROOT, capture_output=True,
                      check=True).stdout
text = base.decode("utf-8")
edits = [(ad.S1_OLD, ad.S1_NEW_HEAD + ad.remark_body() + ad.S1_NEW_TAIL), (ad.S2_OLD, ad.S2_NEW),
         (ad.S3_OLD, ad.S3_NEW), (ad.S4_OLD, ad.S4_NEW), (ad.S5_OLD, ad.S5_NEW), (ad.S6_OLD, ad.S6_NEW),
         (ad.S7_OLD, ad.S7_NEW)]
ok_once = all(text.count(old) == 1 for old, _ in edits)
for old, new in edits:
    text = text.replace(old, new)
check("K5 restatement.tex is exactly the text of 6efa277 with the seven declared edits", ok_once and
      text.encode("utf-8") == tex_bytes, f"base sha {sha_bytes(base)[:16]}, current {sha_bytes(tex_bytes)[:16]}")
man = json.loads((HERE / "sign_reading_2026-10-16_manifest.json").read_text(encoding="utf-8"))
check("K6 the apply manifest matches (before = 6efa277's text, after = the current text, seven edits)",
      man["sha256_before"] == sha_bytes(base) and man["sha256_after"] == sha_bytes(tex_bytes) and len(man["edits"]) == 7)

check("K7 the remark rem:sign is in Section 2 after rem:lambda and before prop:volume, and resolves",
      tex.index(r"\label{rem:lambda}") < tex.index(r"\label{rem:sign}") < tex.index(r"\label{prop:volume}")
      and r"\newlabel{rem:sign}" in aux)
check("K8 the bibliography has LMS (cited) and GaugeMetric as the fourth version",
      "LMS" in cites and "fourth version, 15 October 2026" in tex and r"\bibcite{LMS}" in aux)
check("K9 check row A31 exists and Section 1.4 says (A1)--(A31)",
      "A31 & Where the sign comes from" in tex and "(A1)--(A31)" in tex and "(A1)--(A30)" not in tex)

snap = RS / "before_2026-10-07" / "restatement.tex"
snap_head = subprocess.run(["git", "show", "HEAD:restatement_paper/before_2026-10-07/restatement.tex"], cwd=ROOT,
                           capture_output=True, check=True).stdout
check("K10 the snapshot before_2026-10-07/ is intact", snap.read_bytes() == snap_head)

readme = (RS / "README.md").read_text(encoding="utf-8")
papers = (ROOT / "../record/PAPERS.md").read_text(encoding="utf-8")
start = (ROOT / "../record/START_HERE.md").read_text(encoding="utf-8")
check("K11 README, PAPERS and START_HERE record the edit",
      "## Edit of 16 October 2026 (40 → 41 pp)" in readme and "Status: **DRAFT**, 41 pp." in readme
      and "Applied (16 Oct), on the author's instruction." in papers and "| 41 | yes (16 Oct) |" in papers
      and "rem:sign, was applied on 16 Oct" in start)

passed = sum(c["passed"] for c in checks)
print(f"\n{passed}/{len(checks)} checks passed")
(HERE / "restatement_delivery_2026-10-16_sign_manifest.json").write_text(
    json.dumps({"base": BASE, "sha256_tex": sha_bytes(tex_bytes), "pages": pages, "checks": checks}, indent=2),
    encoding="utf-8", newline="\n")
