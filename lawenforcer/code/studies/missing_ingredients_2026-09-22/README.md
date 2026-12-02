# Missing ingredients (22–23 September 2026): index of this folder

*Written 2026-09-23. Non-canonical working notes of the spectral route (phase
IV). They changed nothing in `canon/`, `gates/`, `paper/`, `paper_reading_A/`
or the ledgers. For how they fit the route's timeline and its correction map,
see [`../../INDEX.md`](../../INDEX.md); for the programme state, see
[`../../../START_HERE.md`](../../../START_HERE.md).*

The folder answers four questions in four multi-agent stages. Each stage had a
brief and several lens reports, checked by a critic (stage 1) or by an
adversarial referee who re-derived the load-bearing numbers with independent
code (stages 2–4).
1. What did the programme miss? (22 Sep)
2. What could supply the missing ingredients? (22 Sep)
3. Are the inputs connected, and what is on the "other side" of the wall?
   (23 Sep)
4. Can the vacuum premise D5 be derived as a physical requirement? (23 Sep)

The one decisive calculation that stage 3 proposed, the two-region boundary
test, was run at the route's top level:
[`../../RESULTS_2026-09-23_two_region_boundary.md`](../../RESULTS_2026-09-23_two_region_boundary.md).

## Read in this order
1. `SYNTHESIS.md` (22 Sep): stages 1–2. The one wall, the lock theorem, the Li
   sign, the doublet and axion wall, the exclusion of the identified reading,
   everything tested, and a first list of inputs. **Its input list (§0 item 5,
   §3) is superseded**: read it with the two addenda.
2. `ADDENDUM_2026-09-23_other_side.md`: stage 3. The wall is the boundary
   stratum of the orbit space, and the spacetime-boundary term is its
   Schur-concave mirror; the Majorana-shape input is D5; the revised input
   count (§4); the two-region proposal (§5, with its outcome box).
3. `ADDENDUM_2026-09-23b_D5.md`: stage 4. The identification is not new; D5 is
   not derivable; the one-bit reduction; the cleanest statement to adopt as a
   hard constraint; the corrections owed; the open tests.
4. `../../RESULTS_2026-09-23_two_region_boundary.md`: the frozen protocol and
   its FAIL.
5. For detail, the working reports below. The referee reports
   (`working/P4_referee.md`, `working/R3_referee.md`, `working/R4_referee.md`)
   are the checked versions of stages 2–4.

## Stage-by-stage verdicts

| stage | question | verdict | written up in |
|---|---|---|---|
| 1 (22 Sep) | what did we miss? | the tree and boundary walls of phases II–IV are one wall ("one wall, one sign" at a₄); the missing ingredients are M1–M5 | `working/BRIEF2.md`; `SYNTHESIS.md` §2 |
| 2 (22 Sep) | what could supply them? | no principle does. The lock theorem extends the wall to every cutoff, in flat space with constant fields and one Dirac-type sector (`working/P4_referee.md` R1-12); the fix is the Li sign, which the paper's sec9 EFT already has; the identified reading is excluded (`working/P3_structure.md`); the best compression, Q9, is a compression of sec9, not a supplier | `SYNTHESIS.md` §2–4 |
| 3 (23 Sep) | connected inputs; the other side | the wall and the boundary are one object, but the boundary term carries both missing signs only on the doubled Hilbert space; the Majorana-shape input is the KO-6 premise D5; no input is eliminated; no "other side" candidate survives as physics (§2) | `ADDENDUM_2026-09-23_other_side.md` |
| 4 (23 Sep) | can D5 be derived? | not new (CCvS, CCM, Reading A); no derivation, since every candidate is equivalent, circular, insufficient or dead; the one reduction makes the Majorana vacuum datum one bit | `ADDENDUM_2026-09-23b_D5.md` |
| two-region test (23 Sep) | does a physical outside phase make the interface select the SM vacuum? | FAIL. Majorana outsides transfer their orientation (a linear Josephson term); the custodial-bidoublet outside keeps the rank bit but ties the SM line with entangled lines by an exact U(8) symmetry. The boundary line is closed | `../../RESULTS_2026-09-23_two_region_boundary.md` |

## Files

**Top level**

| file | what it is |
|---|---|
| `README.md` | this index |
| `SYNTHESIS.md` | the 22 Sep write-up of stages 1–2 by the orchestrating session, with [E]/[C]/[I]/[S] labels; it carries a "Read with" note at the top |
| `ADDENDUM_2026-09-23_other_side.md` | the stage-3 write-up; §1.2 carries a correction box, §5 the two-region outcome |
| `ADDENDUM_2026-09-23b_D5.md` | the stage-4 write-up, with the two-region outcome in its open tests |

**`working/`: briefs**

| file | what it is |
|---|---|
| `BRIEF.md` | the shared brief of stage 1: rules and the programme summary. Its Gate 538 statement is wrong (see below) |
| `BRIEF2.md` | the stage-1 synthesis, which is also the brief of stage 2: what was missed, the missing ingredients M1–M5 |
| `BRIEF3.md` | the brief of stage 3; its fact 9 has a typo (see below) |
| `BRIEF4.md` | the brief of stage 4 |

**`working/`: reports**

| stage | file | lens |
|---|---|---|
| 1 | `A1_implications.md` | internal: results in hand whose implications were never drawn. `A1_implications_interim_backup.md` is an early partial copy, superseded by it |
| 1 | `A2_walls.md` | anatomy of the walls: common cause, shared premises |
| 1 | `A3_literature.md` | what the literature has for each wall |
| 1 | `A4_critic.md` | completeness critic and verifier |
| 2 | `P1_ncg.md` | NCG and bosonic principles: the f₀ lock; graded, family-graded and super traces; Connes–Lott–Elsner |
| 2 | `P2_qft.md` | QFT dynamics: the accidental U(8); running; the doublet and Peccei–Quinn wall; Q9 |
| 2 | `P3_structure.md` | gravitational and structural: the identified reading excluded; soldering; the 54′; parity = left–right parity |
| 2 | `P4_referee.md` | referee of P1–P3; the lock theorem (R1-12) |
| 3 | `K_krein_graph.md` | Krein structure and the graph of inputs |
| 3 | `B_boundary.md` | boundary terms |
| 3 | `O_otherside.md` | orbit space and the other side of the wall |
| 3 | `R3_referee.md` | referee of K, B and O |
| 4 | `E_equivalences.md` | what D5 is equivalent to, arena by arena |
| 4 | `P_principles.md` | whether a physical principle derives D5 |
| 4 | `R4_referee.md` | referee of E and P |

**`working/`: scripts and data** (each script has its `_output.txt` next to
it)
- Stage 1: `a1_frame_chain.py`, `a1_helicity_patterns.py`,
  `a1_lorentz_invariant_forms.py`; `a2/cone_invariants.py`;
  `a4_lorentz_invariants.py`; `a4_khozani.txt` (text extracted from
  arXiv:1905.04533).
- Stage 2: `stage2/` holds the P1–P3 scripts (`p1_*`, `p2_*`, `p3_*`, some with
  JSON records). `stage2/cle/` holds the Connes–Lott–Elsner runs, with scratch
  copies of the corpus `fst_check*.py`. `stage2/referee/` holds P4's scripts
  `r1`–`r9` and `cle_rerun/`.
- `orch_lock_check.py`: the orchestrator's independent spot-check of the lock
  theorem (16 of 40 random cutoffs (34 sign-changing, the 16 among them; 30 Oct, spectral-action audit) prefer rank one; all 16 have
  π < 0; no counterexample). Its log is
  `../../results/missing_ingredients_orch_lock_check_run1_output.txt`.
- Stage 3: `stage3/` holds the `k*`, `b*` and `o*` scripts, the shared
  definitions `k_common.py` and `b_common.py`, and `_fixpath.py` (a helper that
  rewrites a script's `_deps` import line). `stage3/lit/` holds texts of
  arXiv:1008.3980 and 1001.3927; `stage3/referee/` holds R3's `r1`–`r4`, with
  the CCM text (hep-th/0610241) in `referee/lit/`.
- Stage 4: `stage4/` holds the `e*` and `s*` scripts and the shared
  definitions `e_common.py` and `p_common.py`. `stage4/lit/` holds texts of
  CCvS (arXiv:1304.8050), arXiv:1001.5212 and arXiv:1404.7839;
  `stage4/referee/` holds R4's `rr*` scripts, with the Boyle–Farnsworth text
  (arXiv:1401.5083) in `referee/lit/`.

## Paths, and what must not move
- The reports, and the tracebacks and warnings in some output logs, cite the
  agents' original scratchpad locations, `...\scratchpad\missing\...` (for
  example `scratchpad\missing\stage2\referee\`). Read `scratchpad\missing\` as
  `working/`. The reports' "nothing was written to the repository" describes
  the run: the files were placed here afterwards, which is why the scripts
  cite their original scratchpad paths (`SYNTHESIS.md` header).
- The reports abbreviate `ROOT` = the repository, `SR` =
  `spectral_route_2026-09`, and `PA` = `SR\paper_reading_A`.
- The scripts that use the vendored packages load them, directly or through
  their `*_common.py` modules, by the absolute path
  `<repo>\spectral_route_2026-09\scripts\_deps`,
  and their sibling modules by paths relative to themselves. Run them with the
  CPython 3.12 interpreter named in `../../README.md`.
- **`working/stage3/b_common.py` is load-bearing.** Three route scripts
  (`../../scripts/two_region_modes_lib.py`,
  `two_region_galerkin_controls.py` and `two_region_xcheck_validate.py`)
  import it by absolute path. `working/stage3/__pycache__/` is the byte-code
  cache those imports left behind.

## Statements corrected later

Report names given without a folder (`P4_referee.md`, `R3_referee.md`,
`R4_referee.md`) are in `working/`.

| statement | where | corrected by |
|---|---|---|
| the Gate 538 naturality bound cited as a general result | `working/BRIEF.md` | `working/BRIEF2.md`: suspended by the 9 Sep bridge audit (`../../../audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` l.37–54); what survives is the holonomy statement and the flat-germ isotropy argument |
| fact 9, h = log 2 − x²/8 + x⁴/192 … | `working/BRIEF3.md` | `ADDENDUM_2026-09-23_other_side.md` header and `R3_referee.md` headline 1: the x⁴ coefficient is 1/64 |
| "for ANY single trace on the cone, η > 0 ⟺ α < 0" (headline 5) | `working/P1_ncg.md` | `P4_referee.md` headline 4: false as stated. A fermion whose (6,1,1) Majorana Yukawa is −2 times its (10,1,3) Yukawa gives the single trace (1, 5, 3.25), bounded with a rank-one minimum; this is model building, not a principle |
| Q9 "promising as an input principle" | `working/P2_qft.md` | `P4_referee.md` headline 2: overstated. On the full (1+15, 2, 2) block a colour-triplet leptoquark is exactly degenerate with the Higgs; it predicts nothing; the radiative breaking sits near the cutoff |
| the (15,2,2) light-doublet route (Q7) | `working/P2_qft.md` | `P4_referee.md` headline 5: worse than reported (112 exact zero modes at the ν_R vacuum) |
| "the boundary datum IS reading A's Krein form χ₋" | `working/B_boundary.md` | `R3_referee.md` headline 2(a): the datum is J-compatibility of the boundary; χ_F = 1 gives the same two signs |
| the separability lock is "NEW" | `working/B_boundary.md` | `R3_referee.md` headline 2(b): it is Li's classic single-trace result, restated with the cone multiplicities |
| M1(a) and the bidoublet orientation are "one datum" | `working/O_otherside.md` | `R3_referee.md` headline 2(c): overstated; they share the Schur structure but carry different coefficients |
| the boundary F² term has the bulk's sign | `working/B_boundary.md`; `ADDENDUM_2026-09-23_other_side.md` §1.1 | `../../RESULTS_2026-09-23_two_region_boundary.md` (informative, T3 cutoff dependence): true for completely monotone cutoffs only |
| identifying the vacuum-shape input with D5 is new | `ADDENDUM_2026-09-23_other_side.md` §1.2 | `ADDENDUM_2026-09-23b_D5.md` §1 and `R4_referee.md` headline 1 (the correction box in §1.2 records it): not new |
| the naturalness argument F1 "DERIVES" D5 | `working/P_principles.md` | `R4_referee.md` headline 3: a restatement (EQUIVALENT), not a derivation; F1 and F9 are the same argument |
| the list of irreducible inputs | `SYNTHESIS.md` §0 item 5, §3 | `ADDENDUM_2026-09-23_other_side.md` §4 and `ADDENDUM_2026-09-23b_D5.md` §2 |
| the two-region calculation as the one open candidate (prior about 10%) | `ADDENDUM_2026-09-23_other_side.md` §5; `ADDENDUM_2026-09-23b_D5.md` §2 | run on 23 Sep: FAIL (outcome boxes in both files) |
| galerkin's printed cone minimisation for P_a at t = 1 | `../../results/two_region_report_galerkin.md` | `../../RESULTS_2026-09-23_two_region_boundary.md`: it omitted the global phase of X; with the phase, spread wins at every t |

Corrections these notes make to documents outside the folder (the 22 Sep
audit's "multi-trace" pointer and "exhausted" wording, Gate 538 in
`../status_report.md`, Reading A's `sec:vacuum`) are in the correction map of
[`../../INDEX.md`](../../INDEX.md) and in the trust rules of
[`../../../START_HERE.md`](../../../START_HERE.md).
