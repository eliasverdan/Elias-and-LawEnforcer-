"""Record the 14 October 2026 restatement edit (the holonomy sector of W_B) in README, PAPERS and START_HERE.

README.md (LF): two rows in the file table and a section for the edit. PAPERS.md (CRLF): row RS gains the 14 Oct entry
and its build date. START_HERE.md (CRLF): the 13 Oct Test S-nu entry says the restatement now records it.
Byte-level and newline-preserving; every anchor must occur exactly once; refuses to run twice."""
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]


def edit(path, reps, crlf):
    raw = path.read_bytes()
    assert (b'\r\n' in raw) == crlf, path
    s = raw.decode('utf-8')
    if crlf:
        s = s.replace('\r\n', '\n')
    for a, b in reps:
        n = s.count(a)
        assert n == 1, (path.name, n, a[:90])
        s = s.replace(a, b)
    out = s.replace('\n', '\r\n') if crlf else s
    path.write_bytes(out.encode('utf-8'))
    chk = path.read_bytes()
    if crlf:
        assert chk.count(b'\r\n') == chk.count(b'\n'), 'mixed newlines in %s' % path.name
    print('updated %s (%d anchors)' % (path.name, len(reps)))


readme = ROOT / 'restatement_paper' / 'README.md'
if 'wb_sector_2026-10-14_apply.py' in readme.read_text(encoding='utf-8'):
    raise SystemExit('already recorded; refusing to run twice')

edit(readme, [
    ("| `checks/restatement_delivery_2026-10-12_observers.py` and its `_manifest.json` | QA of that edit; it replaces the principle QA's K7 for the current text |\n",
     "| `checks/restatement_delivery_2026-10-12_observers.py` and its `_manifest.json` | QA of that edit; it replaces the principle QA's K7 for the current text |\n"
     "| `checks/wb_sector_2026-10-14_apply.py` and its `_manifest.json` | the 14 Oct edit: seven edits at exact anchors of the committed text of 643f72e (the sentence after prop:chargebit, the outcome list and the W_B row of rem:principles, the Conclusion, check row A25 in two parts, the bibliography entry Completions) |\n"
     "| `checks/restatement_delivery_2026-10-14_wb.py` and its `_manifest.json` | QA of that edit; it replaces the observers QA's K7 for the current text |\n"),
    ("## Edit of 12 October 2026, later (40 pp): the escape clause of the observers remark\n",
     "## Edit of 14 October 2026 (40 pp): the holonomy sector of W_B is a declared alternative\n"
     "\n"
     "**What.** The restatement recorded the W_B holonomy sector, as a superselection of the six shape directions, as\n"
     "undecided (Test S, label MARGINAL: \"a window opens only at a lower W_R mass, not tested\"). Test S-nu tested that\n"
     "window (`../spectral_route_2026-09/RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`, frozen e49ee447, refereed,\n"
     "run 1): OVERLAP, P_U SUPERSELECTED. With each heavy spectrum's leptogenesis computed at its own link W_R mass,\n"
     "strict passes at 1.0-2.4e13 GeV clear the pre-registered margin up to 26-fold at exact fixed points of the link,\n"
     "robustly under X-parity P. Applied by `checks/wb_sector_2026-10-14_apply.py`: seven exact-anchor edits on the\n"
     "committed text of 643f72e, with a manifest beside it.\n"
     "- **After Proposition `prop:chargebit`.** The W_B holonomy sector, as a superselection, is a declared alternative\n"
     "  (was: left undecided).\n"
     "- **Remark `rem:principles`.** The list of outcomes reads \"a declared alternative\" where it read \"undecided\"; the\n"
     "  W_B row gives the OVERLAP with its numbers (the leptogenesis at the spectra's own link W_R mass, 1-2.4e13 GeV, the\n"
     "  margin cleared up to 26-fold under one X-parity; the sector holds the vacuum metastably).\n"
     "- **Conclusion.** The sector holds the vacuum as a metastable choice for spectra that make the baryon asymmetry at\n"
     "  their own link scale. That replaces the datum by further declared inputs (the sector, its compact space and\n"
     "  stabilisation, brane families and a bulk carrier) rather than deriving it, and the sector's own stability is not\n"
     "  tested.\n"
     "- **Check row A25 and the bibliography entry Completions** add Test S-nu (protocol and scripts; dates to 13 Oct).\n"
     "- **Layout.** The W_B row and the sentence before the remark keep the old line counts, so the table still ends page\n"
     "  29 and the paper stays at 40 pp.\n"
     "- **QA:** `checks/restatement_delivery_2026-10-14_wb.py`. It pins the text to 643f72e plus these seven edits, so it\n"
     "  replaces the observers QA's K7 for the current text.\n"
     "\n"
     "## Edit of 12 October 2026, later (40 pp): the escape clause of the observers remark\n"),
], crlf=False)

papers = ROOT / '../record/PAPERS.md'
raw = papers.read_bytes().decode('utf-8').replace('\r\n', '\n')
row = [ln for ln in raw.split('\n') if ln.startswith('| RS | **Restatement**')]
assert len(row) == 1
old_row = row[0]
assert old_row.count('| yes (12 Oct) |') == 1
assert old_row.endswith("QA restatement_delivery_2026-10-12_observers.py 12/12 (40 pp) |")
new_row = old_row.replace('| yes (12 Oct) |', '| yes (14 Oct) |')
new_row = new_row[:-2] + (" 14 Oct: the W_B holonomy sector, as a superselection, is a declared alternative, no longer"
                          " undecided (Test S-nu OVERLAP: strict passes with leptogenesis at their own link W_R mass,"
                          " 1-2.4e13 GeV, clear the margin up to 26-fold under X-parity P; it holds the vacuum metastably,"
                          " with more inputs), with the Conclusion to match; 7 exact-anchor edits by"
                          " checks/wb_sector_2026-10-14_apply.py, QA restatement_delivery_2026-10-14_wb.py (40 pp) |")
edit(papers, [(old_row, new_row)], crlf=True)

start = ROOT / '../record/START_HERE.md'
edit(start, [
    ("    dynamics, and the input count does not fall. Under X-parity P∘Z₂ᴸ the OVERLAP rests on one grid-cell entry whose\n"
     "    exact fixed point is not a strict pass (fragile); under P it is robust.\n",
     "    dynamics, and the input count does not fall. Under X-parity P∘Z₂ᴸ the OVERLAP rests on one grid-cell entry whose\n"
     "    exact fixed point is not a strict pass (fragile); under P it is robust.\n"
     "  - The restatement records it (14 Oct): the W_B sector is a declared alternative in Remark rem:principles and the\n"
     "    Conclusion, no longer undecided (`restatement_paper/checks/wb_sector_2026-10-14_apply.py`, 40 pp).\n"),
], crlf=True)
