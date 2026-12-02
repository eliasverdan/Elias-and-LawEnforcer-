"""Record the second revision of the restatement's Section 2 (10 October 2026, later) in README, PAPERS and START_HERE.

After the outside review of the standalone paper, Section 2 carries Theorem thm:gauge in its general form (arbitrary
bilinear forms, any indefinite signature, an open set of null directions; condition (b) with any metric M), Lemma
lem:quadric, Corollary cor:conformalsign (null gauge planes force the conformal sign), Gamma as twice the differential
of vol, the weight-one mechanism for the volume Hessian, and the 1 + 5 rotation content of the observer's six-plane.
The restatement grows from 38 to 39 pp. Check A28 also cites the standalone paper's ancillary script (64 checks).

Exact-anchor edits; each anchor must occur exactly once. PAPERS.md and START_HERE.md use CRLF line endings, README.md
uses LF; endings are preserved. Nothing is written unless every anchor matches. Run once, from anywhere.
"""
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
RS = HERE.parent
ROOT = RS.parent
PENDING = []


def edit(path, pairs):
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


THM_OLD = """- **Theorem 2.x (`thm:gauge`).** The gauge plane N_k = {k⊙ξ} is the principal symbol of the diffeomorphism action,
  i.e. the pure-gauge modes of a wave with covector k. Among all symmetric bilinear forms on Sym²T*, with no invariance
  assumed:
  - those vanishing on N_k for every null k are exactly the multiples of G_{−1/2};
  - G_{−1/2} is the unique form with homothetic gauge symbol, i.e. a Laplace-type orbit operator."""
THM_NEW = """- **Lemma `lem:quadric` and Theorem `thm:gauge`, in the general form since the second revision.** The gauge plane
  N_k = {k⊙ξ} is the principal symbol of the diffeomorphism action, i.e. the pure-gauge modes of a wave with covector
  k. Let B be a bilinear form on Sym²T*, not assumed symmetric or invariant.
  - B vanishes on N_k for every k in an open set of null covectors (any indefinite signature, n ≥ 3) iff B is a
    multiple of G_{−1/2}.
  - B has a product gauge symbol Φ(k)M(ξ,η), i.e. a minimal ghost operator, iff B = cG^M_{−1/2}. No base metric is
    used."""

edit(RS / "README.md", [
    ("status", "(L. McCurrach). Status: **DRAFT**, 38 pp.", "(L. McCurrach). Status: **DRAFT**, 39 pp."),
    ("heading", "## Addition of 10 October 2026 (33 → 38 pp): the fibre metric characterised by the diffeomorphism symmetry",
     "## Addition of 10 October 2026 (33 → 39 pp): the fibre metric characterised by the diffeomorphism symmetry"),
    ("theorem", THM_OLD, THM_NEW),
    ("corollaries", "- **Corollary `cor:psgauge`.** The Pati–Salam compact type follows.",
     "- **Corollary `cor:conformalsign`.** Null gauge planes force the conformal sign: they need n negative directions,\n"
     "  and the traceless sector supplies only the n − 1 shifts. This is the sign λ < −1/4 that the selection results\n"
     "  use.\n"
     "- **Corollary `cor:psgauge`.** The Pati–Salam compact type follows. It depends only on the sign."),
    ("second revision", "  the prior art was added. Findings and dispositions: `checks/gauge_metric_2026-10-10/DRAFT_NOTES.md`.",
     "  the prior art was added. Findings and dispositions: `checks/gauge_metric_2026-10-10/DRAFT_NOTES.md`.\n"
     "- **Revised again after the outside review** of the standalone paper (10 Oct, later; 38 → 39 pp).\n"
     "  - Theorem `thm:gauge` is in its general form, with Lemma `lem:quadric` and a Step 0 for the antisymmetric part.\n"
     "  - Corollary `cor:conformalsign` is new.\n"
     "  - Γ is twice the differential of vol, not its gradient.\n"
     "  - Remark `rem:volume` explains the volume Hessian: vol is a density of weight one, and the rank-one shears that\n"
     "    generate N_k have affine Jacobians.\n"
     "  - Remark `rem:lambda` notes that the observer's six-plane is Sym²R³ = 1 ⊕ 5 under spatial rotations."),
    ("checks", "- **New checks.** A27 (`checks/volume_principle_2026-10-10/`, 21 checks) and A28 (`checks/gauge_metric_2026-10-10/`,\n"
               "  11 checks). The range in Section 1.4 is now (A1)–(A28).",
     "- **New checks.**\n"
     "  - A27: `checks/volume_principle_2026-10-10/`, 21 checks.\n"
     "  - A28: `checks/gauge_metric_2026-10-10/`, 11 checks, plus the standalone paper's\n"
     "    `../gauge_metric_paper/ancillary/gauge_metric_checks.py`, 64 checks, for the general form.\n"
     "  - The range in Section 1.4 is now (A1)–(A28)."),
    ("bib", "- **New bibliography entries:** Gupta 1952, Nakanishi–Ojima 1990, Landau–Lifshitz, Giacchini–de Paula\n"
            "  Netto–Shapiro 2020, Vilkovisky 1984.",
     "- **New bibliography entries:** Gupta 1952, Nakanishi–Ojima 1990, Landau–Lifshitz, Giacchini–de Paula\n"
     "  Netto–Shapiro 2020, Vilkovisky 1984, Mazur–Mottola 1990."),
    ("applied", "- **Applied by** `checks/gauge_metric_2026-10-10_apply.py`: twelve edits at exact anchors of the committed text of\n"
                "  72c3ee9, with a manifest. QA: `checks/restatement_delivery_2026-10-10_gauge.py`.",
     "- **Applied by** `checks/gauge_metric_2026-10-10_apply.py`: twelve edits at exact anchors of the committed text of\n"
     "  72c3ee9, with a manifest; re-run after each revision of the blocks.\n"
     "- **QA:** `checks/restatement_delivery_2026-10-10_gauge.py`, 12/12. K8 also reads the standalone paper's check log,\n"
     "  and K9 checks the new block order and the Γ wording."),
    ("files row", "checks A27–A28, five bibliography entries)", "checks A27–A28, six bibliography entries)"),
])

edit(ROOT / "../record/PAPERS.md", [
    ("RS pages", "| `restatement_paper/restatement.tex` | 38 | yes (10 Oct) |",
     "| `restatement_paper/restatement.tex` | 39 | yes (10 Oct) |"),
    ("RS tail", "refereed (characterised under a premise, not derived); checks A27–A28 (33 → 38 pp) |",
     "refereed (characterised under a premise, not derived); checks A27–A28 (33 → 38 pp). 10 Oct (later): Section 2 "
     "revised after the outside review of the standalone paper (Theorem thm:gauge in its general form, Corollary "
     "cor:conformalsign, Gamma as twice the differential, the weight-one mechanism for the volume Hessian; 38 → 39 pp) |"),
    ("section head", "- **The fibre metric characterised by the diffeomorphism symmetry (10 Oct; 38 pp).**",
     "- **The fibre metric characterised by the diffeomorphism symmetry (10 Oct; 39 pp).**"),
    ("second revision", "  - Standalone version: `gauge_metric_paper/gauge_metric.tex` (11 pp, row GM; no author line in this version).",
     "  - Standalone version: `gauge_metric_paper/gauge_metric.tex` (11 pp, row GM; no author line in this version).\n"
     "  - Revised again after the outside review of the standalone paper (38 → 39 pp).\n"
     "    - Theorem `thm:gauge` is in its general form: arbitrary B, any indefinite signature, an open set of null\n"
     "      directions, (b) with any M.\n"
     "    - Corollary `cor:conformalsign` is new; Γ is twice the differential.\n"
     "    - A28 also cites the paper's ancillary checks (64/64)."),
])

edit(ROOT / "../record/START_HERE.md", [
    ("theorem", "  - Among all symmetric bilinear forms on Sym²T*, with no invariance assumed, those that vanish on N_k for every\n"
                "    null k are exactly the multiples of G_{−1/2}. The proof is elementary, and the uniqueness is checked exactly.",
     "  - Among all bilinear forms on Sym²T*, assumed neither symmetric nor invariant, those that vanish on N_k for every\n"
     "    k in an open set of null covectors (any indefinite signature) are exactly the multiples of G_{−1/2}. The proof\n"
     "    is elementary, and the uniqueness is checked exactly.\n"
     "  - A product ghost symbol Φ(k)M forces the DeWitt form of M, so no base metric is needed.\n"
     "  - Null gauge planes force the conformal sign (n negative directions are needed, the shifts supply n − 1)."),
    ("restatement", "    A27–A28; 33 → 38 pp); Main Theorem A keeps λ < −1/4. A standalone paper is\n"
                    "    `gauge_metric_paper/gauge_metric.tex` (11 pp; no author line in this version).",
     "    A27–A28; 33 → 39 pp after the second revision); Main Theorem A keeps λ < −1/4. A standalone paper is\n"
     "    `gauge_metric_paper/gauge_metric.tex`.\n"
     "    - 11 pp; no author line in this version.\n"
     "    - Second version: recast around the gravity side after an outside review; Pati–Salam is a scoped remark.\n"
     "    - Ancillary checks 64/64."),
    ("reading list", "gauge characterisation of λ added 10 Oct, 38 pp)", "gauge characterisation of λ added 10 Oct, 39 pp)"),
])

for path, data, msg in PENDING:
    path.write_bytes(data)
    print(msg)
