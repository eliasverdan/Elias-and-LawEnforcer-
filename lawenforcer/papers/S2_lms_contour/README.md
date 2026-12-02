# S2: The LMS contour in a cavity — the heat-capacity criterion for every DeWitt parameter in the window

*Draft of 13 November 2026, written from the scoping record `gauge_metric_paper/index_theorem_scoping_2026-11-11/`
and its referee files. Paper S2 of `PAPER_PLAN.md`. Refereed once as a whole on 13 Nov
(`REFEREE_S2_2026-11-13.txt`; every item disposed in `DISPOSITIONS_S2_2026-11-13.txt`). On the author's decision
(13 Nov) the cone-angle section (old Section 7) was split off into `../S2b_cone_angle_note/`. Nothing committed.* *14 Nov (record update): committed since, in b117ba9, 7c81044 and 3694105 (13 Nov).*

## Files

| file | contents |
|---|---|
| `S2.tex`, `S2.pdf` | the paper after the referee round and the split (21 pp, pdflatex ×3: no errors, no undefined references or citations, no overfull boxes) |
| `S2_pre_referee_2026-11-13.tex` | the draft as refereed (23 pp) |
| `S2_before_split_2026-11-13.tex` | all referee items applied, Section 7 still in (27 pp) |
| `REFEREE_S2_2026-11-13.txt`, `DISPOSITIONS_S2_2026-11-13.txt` | the referee report and the dispositions (one line per item) |
| `CLAIMS.txt` | every claim with source, referee status and grade (updated 13 Nov) |
| `NEW_REFS.txt` | status of every reference: all verified on the arXiv API or INSPIRE (closed) |
| `ancillary/` | scripts cited in the paper, logs; `ancillary/referee/` the S2 referee's independent scripts |

## Claims (grades in `CLAIMS.txt`)

**Proved, n = 4, Λ ≤ 0, static spherical sector, every α in (−2, −1/2):**

1. *Main theorem.* Eigenvalues of the LMS operator with Re μ ≤ 0: none if I″ > 0, exactly one (real; zero at the
   marginal radius) if I″ ≤ 0, at every wall radius (Theorems A, 4.6, B, C, the marginal radius). At α = −1 this also
   proves Marolf–Santos's numerical agreement in this sector.
2. *Secular equation*: eigenmode = conformal slice mode h_c + regular TT solution; α enters only through x_λ, which has
   positive real part on the closed left half-plane throughout the window (Lemma 3.6) and not outside it (Remark
   `rem:outside`, proved 13 Nov from the referee's sketch).
3. *Closed-form zero mode*: wall value ∝ York's I″; R_z > r* in AdS. The two new symbolic results (I″ relation,
   R_z > r*) are now refereed once: correct.
4. *Gregory–Ross*: poles of W = their eigenvalues; checked at their 3M threshold and against their large-cavity value
   (−0.19191/M² vs −0.19/M², `s2_gr_poles.py`); no negative mode for walls inside 3M, proved.

**Exact:** the ghost factorisation at μ = 0; the Gaussian identity.
**Numerical (labelled):** the GPY limit, the referee spot checks, the tied truncation artefact near α = −2.

## What was checked for this revision

- `s2_identities.py` 36/36, `s2_thermo.py` 7/7 (adds T3c, the simpler R_z > r* identity, and T4, the sign of the
  near-bolt log dressing used in S2b), `s2_outside_window.py` ALL PASS, `s2_gr_poles.py` (log in `ancillary/`).
- All four record scripts of Table 1 were rerun (`ancillary/rerun_logs/`).

## Open questions answered in this round

1. Referee read of the two new symbolic results: done, both correct (Q1 of the previous README).
2. Reall hep-th/0104071 is the right paper ("Classical and thermodynamic stability of black branes"); the wording
   "at α = −1" was dropped (Q2).
3. Section 7: split off on the author's decision (Q3); see `../S2b_cone_angle_note/README.md`.
4. Gregory–Ross comparison: done at two points (Remark `rem:GR`).

## Still open for the author

1. Section 6: keep the Louko–Whiting paragraph (consistency only), or cut to the ghost factorisation?
2. NOTE.md's index theorem and no-wall theorem: referee them for a later paper?
3. Algebraic multiplicity (strict monotonicity of Z − Z_λ is there).
4. The title: accepted by the author, 13 Nov. Still open: naming the model generation in the LLM statement (referee m12,
   left to the author).
5. X. Liu's thesis ("On Contours and Boundary Conditions for the Gravitational Path Integral") was not read; check it
   before finalising the novelty claim.

## The split (13 Nov)

Removed from S2.tex: old Section 7 (labels `sec:cone`, `sec:coneaction`, `sec:conenum`, `sec:alpha`,
`prop:Vtrunc`, `prop:degenerate`, eqs. `coneaction`, `Qcone`, `V`, `Viso`, `dressed`), the cone sentences of the
abstract, item 5 of "What is new", the Plan clause, the Discussion paragraph "The canonical contour" and open question 4,
the cone scripts in App. A, the Section 7 sentences of App. B, and the bibitems WY88, BTZ94, CT95, KM26, Marolf22.
One sentence in "What is not claimed" points to the companion note (in preparation). Moved to `../S2b_cone_angle_note/`:
`cone_repair.py`, `cone_iso.py`, `cone_alpha.py` and their logs (the engine is copied, not moved; `tied_check.py` stays,
it belongs to Section 7, numerics).

## Discrepancies between notes (reported, not fixed)

1. `DET.md` writes D_TT = −2 f(R) I″_York; S2 writes (f b + q c)(R) = f(R) I″/(π r_h(1 + 3 s r_h²)). Both are right
   (normalisations; confirmed again by the S2 referee).
2. `PAPER_PLAN.md` describes S2's sources as "CONE.md, ALPHA.md refereed": per their dispositions the rewritten
   versions were not re-refereed; that material is now in S2b, labelled.
3. Dates: the referee files carry "session date 11 Nov" next to "12 Nov" (left).
