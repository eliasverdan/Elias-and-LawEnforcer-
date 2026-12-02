"""Bring CHANGES.md up to date after the draft was applied to gauge_metric_paper/ (21 Oct 2026).

- the header and the status bullets: decisions accepted, draft applied and committed;
- section 2: D1-D7 accepted as drafted; the two AUTHOR TO DECIDE comments removed;
- every reference "l.N" or "l.N-M" to the paper (not "RS l.N") is remapped to the applied file, which lost one line at
  l.45 and two at l.1420-1421;
- files table and a new section 10 on the application.

Usage: python finalise_changes.py CHANGES.md"""
import re
import sys
from pathlib import Path

p = Path(sys.argv[1])
s = p.read_bytes().decode("utf-8")


def sub_once(old, new):
    global s
    n = s.count(old)
    assert n == 1, f"expected one occurrence, found {n}: {old[:80]!r}"
    s = s.replace(old, new)


# 1. header and status bullets
sub_once("# Gauge-metric paper: submission draft for review (21 Oct 2026)",
         "# Gauge-metric paper: submission draft, reviewed and applied (21 Oct 2026)")
sub_once("""disposition of every referee finding.*
""", """disposition of every referee finding.*

*Applied the same night. The request was: "Accept the bracketed defaults for D1-D7 in CHANGES.md §2. Then apply the
draft to gauge_metric_paper/ (paper, PDF and ancillary files), remove the AUTHOR TO DECIDE comments and commit locally.
No push." §10 describes the application.*
""")
sub_once("""- **The committed files are untouched.** `gauge_metric_paper/gauge_metric.tex` and `gauge_metric_paper/ancillary/` were
  not changed, and nothing in this folder is committed.""",
         """- **The draft is now the paper.** `gauge_metric_paper/gauge_metric.tex` and the files in `gauge_metric_paper/ancillary/`
  are identical to this folder's `gauge_metric.tex` and `anc/`. The fourth version is in
  `gauge_metric_paper/before_2026-10-21/`. The change was committed locally, not pushed (§10).""")
sub_once("- **Line numbers** below are those of the draft `gauge_metric.tex` (1,620 lines).",
         "- **Line numbers** below are those of `gauge_metric.tex` as applied and committed (1,617 lines). This folder's\n"
         "  `gauge_metric.tex` is the same file.")

# 2. section 2: the decisions, accepted
sub_once("""## 2. Decisions left to you

The draft's current choice is given in brackets.

- **D1 Author line** [L. McCurrach, Independent researcher, as in the restatement].
  - There is no contact address. A comment at l.45 marks where one goes: a journal needs it, arXiv does not.
  - `\\date{}` is empty.
- **D2 Statement on the use of language models** [drafted at l.1422–1426 from the wording of the Cartan paper and
  Paper I]. You need to confirm that it is accurate.
  - Acknowledgements [none]. A comment at l.1420 marks the place.
  - Remove both `% AUTHOR TO DECIDE` comments (l.45, l.1420) before uploading: arXiv serves the `.tex` source.""",
         """## 2. Decisions

On 21 Oct the author accepted the drafted choice for every decision; each is given in brackets.

- **D1 Author line** [L. McCurrach, Independent researcher, as in the restatement].
  - There is no contact address: a journal needs one, arXiv does not.
  - `\\date{}` is empty.
- **D2 Statement on the use of language models** [as drafted at l.1419–1423, from the wording of the Cartan paper and
  Paper I].
  - Acknowledgements [none].
  - The two `% AUTHOR TO DECIDE` comments, which marked the contact address and the acknowledgements, were removed
    when the draft was applied, because arXiv serves the `.tex` source.""")

# 3. remap the paper's line numbers (skip references to the restatement, "RS l.N")
def remap(n):
    n = int(n)
    if n <= 44:
        return n
    if 46 <= n <= 1419:
        return n - 1
    if n >= 1422:
        return n - 3
    raise SystemExit(f"line {n} was removed; rewrite its reference by hand")


def fix(m):
    if m.group(1):
        return m.group(0)
    a = remap(m.group(2))
    return f"l.{a}" + (f"–{remap(m.group(3))}" if m.group(3) else "")


# the D2 reference was written in the new numbering above; protect it from the remap
s = s.replace("l.1419–1423, from", "@@D2REF@@, from")
s = re.sub(r"(RS )?l\.(\d+)(?:–(\d+))?", fix, s)
s = s.replace("@@D2REF@@, from", "l.1419–1423, from")

# 4. files table and section 10
sub_once("| `gauge_metric.tex` | the edited copy |",
         "| `gauge_metric.tex` | the final text, identical to `gauge_metric_paper/gauge_metric.tex` |")
sub_once("| `working/gauge_metric.tex.diff`, `working/gauge_metric.tex.wdiff` | line and word diffs against the committed paper |",
         "| `working/gauge_metric.tex.diff`, `working/gauge_metric.tex.wdiff` | line and word diffs against the fourth version |")
sub_once("| `working/gauge_metric_checks.py.diff` | the diff of the script |",
         "| `working/gauge_metric_checks.py.diff` | the diff of the script against the fourth version's |")
sub_once("| `working/gauge_metric_checks_output_committed.txt` | the committed log, for comparison |",
         "| `working/gauge_metric_checks_output_committed.txt` | the fourth version's log, for comparison |")

s = s.rstrip("\n") + """

## 10. Applied to gauge_metric_paper/ (21 Oct)

- **Decisions.** D1–D7 were accepted as drafted (§2).
- **Comments removed.** The two `% AUTHOR TO DECIDE` comments were removed from the draft first, so the draft and the
  applied paper are the same file (1,617 lines). The paper has no comment lines now.
- **The fourth version** (c55f8f8) was saved in `gauge_metric_paper/before_2026-10-21/`, as the folder does for every
  version: `gauge_metric.tex`, `gauge_metric.pdf`, `gauge_metric_checks.py`, `gauge_metric_checks_output.txt` and
  `README.md`. Each was compared byte for byte with the committed file.
- **Copied in:**
  - `gauge_metric.tex` from this folder;
  - `ancillary/gauge_metric_checks.py` and `ancillary/gauge_metric_checks_output.txt` from `anc/`.
  - Each was compared byte for byte with its source.
- **The PDF** was rebuilt in place from the applied source, three pdflatex passes: 31 pages, 644,919 bytes. The log
  has no warning, bad box or undefined reference, and all 48 labels keep their numbers.
- **The folder keeps the name `ancillary/`,** because other files in the repository point to it. For the arXiv
  upload, take `gauge_metric.tex` and this folder's `anc/`; the files in `anc/` are identical to those in `ancillary/`.
- **README.** `gauge_metric_paper/README.md` has a new header, a "Submission version (21 Oct)" section and updated
  status lines.
- **Not changed:** START_HERE, PAPERS.md, the context packs and the restatement. Their GM entries still describe the
  fourth version; see READINESS.md §3 for the record items.
"""
p.write_bytes(s.encode("utf-8"))
print("CHANGES.md finalised")
