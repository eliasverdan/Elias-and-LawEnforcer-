"""Bring the record of the 10 October 2026 addition in line with the referee verdict.

The first bookkeeping script (gauge_metric_2026-10-10_bookkeeping.py) described the theorem as fixing the fibre metric
and Main Theorem A's premise as changed. After the referee pass the theorem characterises lambda = -1/2 under a premise,
Main Theorem A keeps lambda < -1/4, the restatement has 38 pages and the standalone paper (11 pages) has no author line
in this version. This script rewords restatement_paper/README.md, PAPERS.md and START_HERE.md accordingly.

Exact-anchor edits; each anchor must occur exactly once. PAPERS.md and START_HERE.md use CRLF line endings, README.md
uses LF; endings are preserved. Run once, from restatement_paper/checks/.
"""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent


PENDING = []


def edit(path, pairs):
    """Check every anchor and stage the result; nothing is written until all three files pass."""
    raw = path.read_bytes()
    crlf = b"\r\n" in raw
    text = raw.decode("utf-8")
    for name, old, new in pairs:
        if crlf:
            old, new = old.replace("\n", "\r\n"), new.replace("\n", "\r\n")
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{path.name} {name}: anchor occurs {n} times; nothing written")
        text = text.replace(old, new)
    PENDING.append((path, text.encode("utf-8"), f"{path.name}: {len(pairs)} edits ({'CRLF' if crlf else 'LF'})"))


PREMISE = "Giacchini–de Paula Netto–Shapiro 2020; Vilkovisky 1984"

README_PREMISES_OLD = """- **Premises changed.**
  - Main Theorem A, the abstract, the introduction, Section 3 (the majorant Σh²), Section 9 (the four negative
    directions; the Kac–Moody clause) and the Conclusion now state the gauge condition instead of
    "λ < −1/4, the sign of the conformal mode".
  - Remark `rem:lambda` is rewritten. The condition is stated as an added principle, the one that fixes the photon's
    field-space metric, not as a consequence of the bundle alone."""

README_PREMISES_NEW = f"""- **Premises.**
  - Main Theorem A keeps its hypothesis "λ < −1/4, the sign of the conformal mode". It adds that within this range
    the gauge condition characterises λ = −1/2.
  - The abstract, the introduction, Section 3 (the majorant Σh²), Section 9 (the four negative directions; the
    Kac–Moody clause) and the Conclusion mention the characterisation.
  - Remark `rem:lambda` is rewritten: λ = −1/2 is characterised, not derived. The premise is that the fibre metric is
    the graviton's field-space metric with null gauge modes (the minimal-gauge, or Vilkovisky, choice). Within the
    DeWitt family part (b) is known ({PREMISE}).
- **Refereed** (10 Oct). The mathematics is correct. The framing was corrected from "fixed" to "characterised", and
  the prior art was added. Findings and dispositions: `checks/gauge_metric_2026-10-10/DRAFT_NOTES.md`."""

edit(RS / "README.md", [
    ("title", "# Restatement paper (23–24 September 2026, revised 26–29 September and 7 October 2026)",
     "# Restatement paper (23–24 September 2026, revised 26–29 September, 7 October and 10 October 2026)"),
    ("status", "(L. McCurrach). Status: **DRAFT**, 33 pp.", "(L. McCurrach). Status: **DRAFT**, 38 pp."),
    ("appendix B", "A27 (the volume element) and A28 (the fibre metric fixed by\n  the diffeomorphism symmetry) are new",
     "A27 (the volume element) and A28 (the fibre metric characterised\n  by the diffeomorphism symmetry) are new"),
    ("files row", "(the Section 2 blocks, the premise of Main Theorem A, the abstract",
     "(the Section 2 blocks, Main Theorem A, the abstract"),
    ("files row bib", "checks A27–A28, three bibliography entries)", "checks A27–A28, five bibliography entries)"),
    ("heading", "## Addition of 10 October 2026 (33 → 36 pp): the fibre metric fixed by the diffeomorphism symmetry",
     "## Addition of 10 October 2026 (33 → 38 pp): the fibre metric characterised by the diffeomorphism symmetry"),
    ("what", "**What.** Section 2 gains a theorem that fixes the DeWitt parameter. Source:",
     "**What.** Section 2 gains a theorem that characterises the DeWitt parameter by a gauge condition. Source:"),
    ("premises", README_PREMISES_OLD, README_PREMISES_NEW),
    ("bib", "- **New bibliography entries:** Gupta 1952, Nakanishi–Ojima 1990, Landau–Lifshitz.",
     "- **New bibliography entries:** Gupta 1952, Nakanishi–Ojima 1990, Landau–Lifshitz, Giacchini–de Paula\n"
     "  Netto–Shapiro 2020, Vilkovisky 1984."),
    ("standalone", "- **Standalone version:** `../gauge_metric_paper/gauge_metric.tex` (9 pp).",
     "- **Standalone version:** `../gauge_metric_paper/gauge_metric.tex` (11 pp; no author line in this version)."),
])

GM_ROW_OLD = ("| GM | **Gauge-metric paper**: *Diffeomorphism invariance fixes the metric on the space of Lorentzian metrics* "
              "(L. McCurrach) | **DRAFT** | `gauge_metric_paper/gauge_metric.tex` | 9 | yes (10 Oct) | 10 Oct: standalone "
              "paper. Among all symmetric bilinear forms on the fibre's tangent space, the ones vanishing on the pure-gauge "
              "planes of light-like waves (the diffeomorphism symbol) are the multiples of the DeWitt metric G_{−1/2}; "
              "harmonic gauge, the positive graviton quotient and the signature (6,4) = (2 + 4, 4) follow, hence the "
              "Pati–Salam compact type; the volume element as a second characterisation. Same results as the "
              "restatement's Section 2 (checks A27–A28) |")
GM_ROW_NEW = ("| GM | **Gauge-metric paper**: *Which metric on the space of metrics? A gauge characterisation of the DeWitt "
              "metric and its Pati–Salam type* (no author line in this version) | **DRAFT** | "
              "`gauge_metric_paper/gauge_metric.tex` | 11 | yes (10 Oct) | 10 Oct: standalone paper. Among all bilinear "
              "forms on the fibre's tangent space, the ones vanishing on the pure-gauge planes of light-like waves (the "
              "diffeomorphism symbol) are the multiples of the DeWitt metric G_{−1/2}; harmonic gauge, the positive "
              "graviton quotient and the signature (6,4) = (2 + 4, 4) follow, hence the Pati–Salam compact type; the "
              "volume element as a second characterisation; Sec. 7 on why it matters. Characterised under a premise (the "
              "fibre metric is the graviton's field-space metric with null gauge modes), not derived; within the DeWitt "
              f"family part (b) is known ({PREMISE}). Same results as the restatement's Section 2 (checks A27–A28) |")

edit(ROOT / "../record/PAPERS.md", [
    ("RS pages", "| `restatement_paper/restatement.tex` | 36 | yes (10 Oct) |",
     "| `restatement_paper/restatement.tex` | 38 | yes (10 Oct) |"),
    ("RS tail", "10 Oct: Section 2 gains the theorem that the diffeomorphism symmetry fixes the fibre metric to G_{−1/2} "
                "(no invariance or λ assumed), with harmonic gauge, the graviton quotient and the (6,4) signature, and "
                "the volume element as a second characterisation; Main Theorem A's premise is now this gauge condition; "
                "checks A27–A28 (33 → 36 pp) |",
     "10 Oct: Section 2 gains a gauge characterisation of the fibre metric by the diffeomorphism symmetry (the forms "
     "giving the pure-gauge planes of light-like waves zero norm are the multiples of G_{−1/2}; no invariance or λ "
     "assumed), with harmonic gauge, the graviton quotient and the (6,4) signature, and the volume element as a second "
     "characterisation; Main Theorem A keeps λ < −1/4 and adds the characterisation of −1/2; refereed (characterised "
     "under a premise, not derived); checks A27–A28 (33 → 38 pp) |"),
    ("GM row", GM_ROW_OLD, GM_ROW_NEW),
    ("section head", "- **The fibre metric fixed by the diffeomorphism symmetry (10 Oct; 36 pp).**",
     "- **The fibre metric characterised by the diffeomorphism symmetry (10 Oct; 38 pp).**"),
    ("premise", "  - Main Theorem A's premise changes accordingly.\n",
     "  - Main Theorem A keeps λ < −1/4 as its hypothesis; within that range the gauge condition characterises −1/2.\n"
     "  - Refereed: −1/2 is characterised under a premise (the fibre metric is the graviton's field-space metric with\n"
     f"    null gauge modes), not derived. Within the DeWitt family part (b) is known ({PREMISE}).\n"),
    ("standalone", "  - Standalone version: `gauge_metric_paper/gauge_metric.tex` (9 pp, row GM).",
     "  - Standalone version: `gauge_metric_paper/gauge_metric.tex` (11 pp, row GM; no author line in this version)."),
])

edit(ROOT / "../record/START_HERE.md", [
    ("head", "- **λ from the diffeomorphism symmetry (10 Oct).**",
     "- **λ characterised by the diffeomorphism symmetry (10 Oct; refereed).**"),
    ("F2", "  - F2 (\"N_v totally null only at λ = −1/2\", 16 Sep) was the computational core. The new content is the gauge\n"
           "    reading, uniqueness without invariance and the forced signature.",
     "  - F2 (\"N_v totally null only at λ = −1/2\", 16 Sep) was the computational core. The new content is the gauge\n"
     "    reading and uniqueness without invariance. The de Donder identification, the (2,0) quotient (F2) and the\n"
     "    signature at −1/2 (F1-SIG) were already on record."),
    ("principle", "  - It is an added principle, the one that fixes the photon's field-space metric, and it replaces the inputs\n"
                  "    \"Lorentz-invariant fibre metric\" and \"λ < −1/4\".",
     "  - Referee verdict: −1/2 is characterised, not derived.\n"
     "    - The premise, that the fibre metric is the graviton's field-space metric with null gauge modes (the\n"
     "      minimal-gauge, or Vilkovisky, choice), is a physical input that the bundle does not contain.\n"
     "    - Under Gate 588 it is a one-for-one exchange, AX-LAMBDA ⇝ AX-GAUGE-ISO, not a reduction of the inputs.\n"
     f"    - Within the DeWitt family part (b) is known ({PREMISE}).\n"
     "    - For the photon, Lorentz invariance alone already fixes the field-space metric."),
    ("restatement", "    A27–A28; 33 → 36 pp). A standalone paper is `gauge_metric_paper/gauge_metric.tex` (9 pp).",
     "    A27–A28; 33 → 38 pp); Main Theorem A keeps λ < −1/4. A standalone paper is\n"
     "    `gauge_metric_paper/gauge_metric.tex` (11 pp; no author line in this version)."),
    ("reading list", "cut to the kinematic answer 7 Oct, 33 pp)",
     "cut to the kinematic answer 7 Oct; gauge characterisation of λ added 10 Oct, 38 pp)"),
])

for path, data, msg in PENDING:
    path.write_bytes(data)
    print(msg)
