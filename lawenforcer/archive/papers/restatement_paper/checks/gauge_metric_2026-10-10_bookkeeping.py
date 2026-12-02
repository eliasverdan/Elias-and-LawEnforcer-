"""Record the 10 October 2026 addition in restatement_paper/README.md, PAPERS.md and START_HERE.md.

Exact-anchor edits; each anchor must occur exactly once. PAPERS.md and START_HERE.md use CRLF line endings, README.md
uses LF; endings are preserved. Run from restatement_paper/checks/.
"""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent


def edit(path, pairs):
    raw = path.read_bytes()
    crlf = b"\r\n" in raw
    text = raw.decode("utf-8")
    for name, old, new in pairs:
        if crlf:
            old, new = old.replace("\n", "\r\n"), new.replace("\n", "\r\n")
        n = text.count(old)
        if n != 1:
            raise SystemExit(f"{path.name} {name}: anchor occurs {n} times")
        text = text.replace(old, new)
    path.write_bytes(text.encode("utf-8"))
    print(f"{path.name}: {len(pairs)} edits ({'CRLF' if crlf else 'LF'})")


README_SECTION = """## Addition of 10 October 2026 (33 → 36 pp): the fibre metric fixed by the diffeomorphism symmetry

**What.** Section 2 gains a theorem that fixes the DeWitt parameter. Source:
`../spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`.
- **Theorem 2.x (`thm:gauge`).** The gauge plane N_k = {k⊙ξ} is the principal symbol of the diffeomorphism action,
  i.e. the pure-gauge modes of a wave with covector k. Among all symmetric bilinear forms on Sym²T*, with no invariance
  assumed:
  - those vanishing on N_k for every null k are exactly the multiples of G_{−1/2};
  - G_{−1/2} is the unique form with homothetic gauge symbol, i.e. a Laplace-type orbit operator.
- **Proposition `prop:gaugestructure`.**
  - N_k^⊥ is the harmonic condition.
  - N_k^⊥/N_k is the positive graviton space, of dimension n(n−3)/2.
  - The inertia is (n(n−3)/2 + n, n), i.e. (6,4) = (2 + 4, 4).
- **Corollary `cor:psgauge`.** The Pati–Salam compact type follows.
- **Second characterisation.** Proposition `prop:volume` and Remark `rem:volume`: the volume element.
- **Premises changed.**
  - Main Theorem A, the abstract, the introduction, Section 3 (the majorant Σh²), Section 9 (the four negative
    directions; the Kac–Moody clause) and the Conclusion now state the gauge condition instead of
    "λ < −1/4, the sign of the conformal mode".
  - Remark `rem:lambda` is rewritten. The condition is stated as an added principle, the one that fixes the photon's
    field-space metric, not as a consequence of the bundle alone.
- **New checks.** A27 (`checks/volume_principle_2026-10-10/`, 21 checks) and A28 (`checks/gauge_metric_2026-10-10/`,
  11 checks). The range in Section 1.4 is now (A1)–(A28).
- **New bibliography entries:** Gupta 1952, Nakanishi–Ojima 1990, Landau–Lifshitz.
- **Applied by** `checks/gauge_metric_2026-10-10_apply.py`: twelve edits at exact anchors of the committed text of
  72c3ee9, with a manifest. QA: `checks/restatement_delivery_2026-10-10_gauge.py`.
- **Standalone version:** `../gauge_metric_paper/gauge_metric.tex` (9 pp).

"""

edit(RS / "README.md", [
    ("appendix B", "- **Appendix B**: sources and numerical checks A1–A26. A24 (Test DIP), A25 (the later tests) and A26 (the\n"
                   "  K(E10) kill test, with the Kac–Moody paragraph) are new; A1–A23 keep the labels of the full draft.",
     "- **Appendix B**: sources and numerical checks A1–A28. A24 (Test DIP), A25 (the later tests), A26 (the\n"
     "  K(E10) kill test, with the Kac–Moody paragraph), A27 (the volume element) and A28 (the fibre metric fixed by\n"
     "  the diffeomorphism symmetry) are new; A1–A23 keep the labels of the full draft."),
    ("files table", "| `checks/restatement_delivery_2026-10-07_ke10.py` and its `_manifest.json` | QA of that addition (12/12) |",
     "| `checks/restatement_delivery_2026-10-07_ke10.py` and its `_manifest.json` | QA of that addition (12/12) |\n"
     "| `checks/gauge_metric_2026-10-10_apply.py` and its `_manifest.json`; `checks/gauge_metric_2026-10-10/`; "
     "`checks/volume_principle_2026-10-10/` | the 10 Oct addition: twelve edits at exact anchors of the committed text of "
     "72c3ee9 (the Section 2 blocks, the premise of Main Theorem A, the abstract, the introduction, Sections 3 and 9, "
     "the Conclusion, checks A27–A28, three bibliography entries); the block sources, check scripts and draft notes |\n"
     "| `checks/restatement_delivery_2026-10-10_gauge.py` and its `_manifest.json` | QA of that addition |"),
    ("section", "## Addition of 7 October 2026, later (33 → 33 pp): the Kac–Moody paragraph",
     README_SECTION + "## Addition of 7 October 2026, later (33 → 33 pp): the Kac–Moody paragraph"),
])

PAPERS_ROW_GM = ("| GM | **Gauge-metric paper**: *Diffeomorphism invariance fixes the metric on the space of Lorentzian "
                 "metrics* (L. McCurrach) | **DRAFT** | `gauge_metric_paper/gauge_metric.tex` | 9 | yes (10 Oct) | "
                 "10 Oct: standalone paper. Among all symmetric bilinear forms on the fibre's tangent space, the ones "
                 "vanishing on the pure-gauge planes of light-like waves (the diffeomorphism symbol) are the multiples of "
                 "the DeWitt metric G_{−1/2}; harmonic gauge, the positive graviton quotient and the signature "
                 "(6,4) = (2 + 4, 4) follow, hence the Pati–Salam compact type; the volume element as a second "
                 "characterisation. Same results as the restatement's Section 2 (checks A27–A28) |")

edit(ROOT / "../record/PAPERS.md", [
    ("RS pages", "| **DRAFT** | `restatement_paper/restatement.tex` | 33 | yes (7 Oct) |",
     "| **DRAFT** | `restatement_paper/restatement.tex` | 36 | yes (10 Oct) |"),
    ("RS notes", "(the K(E10) kill test: no K(E10) spinor carries one fibre chirality), check A26 |",
     "(the K(E10) kill test: no K(E10) spinor carries one fibre chirality), check A26. 10 Oct: Section 2 gains the "
     "theorem that the diffeomorphism symmetry fixes the fibre metric to G_{−1/2} (no invariance or λ assumed), with "
     "harmonic gauge, the graviton quotient and the (6,4) signature, and the volume element as a second "
     "characterisation; Main Theorem A's premise is now this gauge condition; checks A27–A28 (33 → 36 pp) |\n"
     + PAPERS_ROW_GM),
    ("changelog", "  - QA: `checks/restatement_delivery_2026-10-07_ke10.py` passes 12/12.",
     "  - QA: `checks/restatement_delivery_2026-10-07_ke10.py` passes 12/12.\n"
     "- **The fibre metric fixed by the diffeomorphism symmetry (10 Oct; 36 pp).** Section 2 gains Theorem `thm:gauge`\n"
     "  (`spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`).\n"
     "  - The forms on Sym²T* that give the pure-gauge planes of light-like waves zero norm are the multiples of\n"
     "    G_{−1/2}. No invariance or value of λ is assumed.\n"
     "  - Main Theorem A's premise changes accordingly.\n"
     "  - The volume element is a second characterisation (Proposition `prop:volume`). Checks A27–A28 are new.\n"
     "  - Applied by `restatement_paper/checks/gauge_metric_2026-10-10_apply.py` to 72c3ee9; QA\n"
     "    `checks/restatement_delivery_2026-10-10_gauge.py`.\n"
     "  - Standalone version: `gauge_metric_paper/gauge_metric.tex` (9 pp, row GM)."),
])

START_BULLET = """- **λ from the diffeomorphism symmetry (10 Oct).**
  (`spectral_route_2026-09/notes/lambda_from_geometry_2026-10-10/NOTE.md`; uncommitted.)
  - Diffeomorphisms act on the bundle of metrics. Their symbol at a covector k is the gauge plane
    N_k = {k⊙ξ}, the pure-gauge modes of a wave.
  - Among all symmetric bilinear forms on Sym²T*, with no invariance assumed, those that vanish on N_k for every
    null k are exactly the multiples of G_{−1/2}. The proof is elementary, and the uniqueness is checked exactly.
  - With it come:
    - harmonic gauge as N_k^⊥;
    - the graviton polarisations as the positive quotient N_k^⊥/N_k;
    - the signature (6,4) = (2 + 4, 4), and so the Pati–Salam compact type.
  - F2 ("N_v totally null only at λ = −1/2", 16 Sep) was the computational core. The new content is the gauge
    reading, uniqueness without invariance and the forced signature.
  - It is an added principle, the one that fixes the photon's field-space metric, and it replaces the inputs
    "Lorentz-invariant fibre metric" and "λ < −1/4".
  - The restatement carries it in Section 2, with the volume element as a second characterisation (checks
    A27–A28; 33 → 36 pp). A standalone paper is `gauge_metric_paper/gauge_metric.tex` (9 pp).
- **Dark energy, dark matter and singularities: a brainstorm (10 Oct, exploratory, refereed).**
  (`spectral_route_2026-09/notes/cosmology_2026-10-10/BRAINSTORM.md`; uncommitted.)
  - No cosmological ingredient supplies the vacuum dynamics.
  - The cosmological term's second variation is G_{−1/2}.
  - The spin–PS global form excludes N = 1 supersymmetry, and with it R-odd dark matter.
  - The 29 Sep inflaton check used the non-conformal sign of ξ. With the conformal sign no spectral scalar inflates.
"""

edit(ROOT / "../record/START_HERE.md", [
    ("header", "## Where things stand (9 October 2026)", "## Where things stand (10 October 2026)"),
    ("block", "### Since 27 September (28 Sep – 9 Oct)", "### Since 27 September (28 Sep – 10 Oct)"),
    ("bullet", "- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`). They",
     START_BULLET + "- **Housekeeping.** Git now ignores the `*_checkpoint.jsonl` run checkpoints (`.gitignore`). They"),
])
