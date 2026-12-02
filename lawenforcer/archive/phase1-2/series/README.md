> # FOUNDATION REVISION APPLIED — 2026-08-14
> `paper1_kinematic_core.tex` is reset against
> `../FOUNDATION_CONTRACT_v94.md`. Its former chirality-removes-the-selector
> claim is withdrawn, and its half-spin result is kinematic rather than a proof
> of a physical generation. The rebuilt PDF is logically current; complete the
> verification-table layout pass before submission.

# Standalone papers

Two self-contained papers extracted from the metric-bundle work. **Each is
written to stand alone as published**: no reference to a wider programme, to
companion papers, to the monolith, or to earlier versions of itself. Each
ships its own ancillary scripts with no external dependencies.

| File | Pages | Ancillary | Status |
|---|---|---|---|
| `paper1_kinematic_core.tex` | 27 | `ancillary/` (13 scripts, S01–S13) | foundation reset applied; builds without hard errors or undefined references; verification-table layout debt remains |
| `paper2_discrete_sector_stub.tex` | 4 | `ancillary_paper2/` (9 scripts, T01–T09) | working draft — maths complete, exposition unwritten |

## Paper I — kinematics, force localisation, the O'Neill reduction

Reset input ledger: X⁴ is oriented, time-oriented and spin; the canonical
fibre geometry uses the explicit GR/trace-reversal selector λ = −1/2. A
propagating matter field, selected compact reduction/global group and physical
connection are separate extension data. The former gate-505 argument proves
self-conjugacy on the other ray but does not settle pseudoreal mass terms or a
global anomaly, so it is a diagnostic rather than an input-removing theorem.

Delivers kinematically: signature (6,4) after the selector; the Pati–Salam
maximal-compact algebra type; Cl(7,7) and Majorana–Weyl representation
branching with the slots of a 16; and the curved homogeneous-fibre result
$R_F=-9$ in the printed variation-metric normalization. The former flat-fibre tree-potential/mass claims are suspended
pending a single-geometry recomputation.

Negative results carry equal weight (N1–N4): colour is not selected; the
generation number is not fixed; the CC magnitude does not follow; and the
Pati–Salam **connection** is not derivable from the metric — now stated
order-independently (§7.3) rather than order-by-order, with a Weinberg–Witten
corroboration (§7.3, Prop. 7.12).

## Self-containment pass (2026-08-07)

Removed from Paper I: the four-paper series table; "a programme developed
elsewhere"; every `Paper~II/III/IV` cross-reference; "earlier presentations of
this material"; "the published statement omits"; "the later papers in this
series"; the "what is deferred, and to where" section (replaced by "what is
not attempted"). Inputs relabelled (I1′)/(H1) → **(I)/(H)**.

Removed from Paper II: series framing and Paper I dependencies (the needed
kinematic background is now restated self-containedly in the abstract and
§1); inputs relabelled (I3)/(I4) → **(D1)/(D2)**; title no longer numbered.

**Ancillary scripts renamed and scrubbed.** The old numbering (`01`, `18`,
`288`, `503`–`508`, `91`–`102`) implied an external corpus, so scripts were
renamed `S01`–`S13` and `T01`–`T09` in a citation order matching each paper.
All internal cross-reference labels (`thm:`, `prop:`, `rem:`, `cor:`),
"monolith", "programme", and `Paper I/II` mentions were stripped from
docstrings and printed output.

**One real dependency was found and fixed.** `S07` (canonical first-jet
connection) read the monolith `.tex` file and grepped it for labels — it would
have failed on any other machine. The eight documentation-consistency checks
(D1–D8) were removed and the file dependency deleted; the 23 mathematical
checks remain and pass. Its cited count in the paper changed 30/30 → 23/23.

All 22 scripts re-run after the pass: every one exits 0.

| Paper I | | Paper II | |
|---|---|---|---|
| S01 fibre signature | PASS | T01 ADE inventory | 22/22 |
| S02 dimension rigidity | 22/22 | T02 A₂ embedding uniqueness | 14/14 |
| S03 involution characterisation | 21/21 | T03 sector triple | PASS |
| S04 chirality selects branch | 18/18 | T04 period-fixed selection | PASS |
| S05 spin structure | 13/13 | T05 BPS period stability | 25/25 |
| S06 fibre curvature | PASS | T06 E₆ massless roots | 10/10 |
| S07 canonical first-jet connection | 23/23 | T07 determinant sign | 8/8 |
| S08 complement decomposition | 5/5 | T08 E₈ singularity | 12/12 |
| S09 order-3 reach vanishes | PASS | T09 chiral equivalence | 8/8 |
| S10 order-4 reach | 5/5 | | |
| S11 all-orders reach | 14/14 | | |
| S12 matter-sourced connection | 15/15 | | |
| S13 Weinberg–Witten | 18/18 | | |

Scripts need only `numpy` and `sympy`. Two print non-ASCII; run with
`PYTHONIOENCODING=utf-8` on a default Windows code page.

## Outstanding — author decision

**The byline still reads "Metric-bundle programme".** That is the one
remaining reference to a wider body of work, and it was left alone
deliberately: changing an author line is not a call to make unilaterally. Set
it to the intended byline before submission.

## Build

```bash
pdflatex -interaction=nonstopmode paper1_kinematic_core.tex   # run 3x for TOC
```

Both: 0 errors, 0 undefined references, 0 undefined citations. Paper I cites
ten external references only (DeWitt, Pati–Salam, GHP, Giulini–Kiefer,
O'Neill, Besse, Slansky, Hosotani, Weinberg–Witten, Gilkey) and no unpublished
notes.

## Provenance (not part of the papers)

Source material: `../sm_from_lorentzian_metrics_standalone_clean.tex`.
Original script numbering, for tracing back to `../scripts/`:

S01←01, S02←288, S03←504, S04←505, S05←503, S06←108, S07←265, S08←18,
S09←266, S10←20, S11←507, S12←506, S13←508;
T01←93, T02←96, T03←91, T04←92, T05←94, T06←100, T07←101, T08←99, T09←102.
