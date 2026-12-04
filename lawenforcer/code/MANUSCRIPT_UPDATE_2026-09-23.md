# Manuscript update: the missing-ingredients revision (23 September 2026)

`paper_reading_A/` now incorporates the missing-ingredients work of 22–23
September: `notes/missing_ingredients_2026-09-22/SYNTHESIS.md`, read with its
two addenda (`ADDENDUM_2026-09-23_other_side.md`,
`ADDENDUM_2026-09-23b_D5.md`), and the frozen two-region boundary calculation
`RESULTS_2026-09-23_two_region_boundary.md` (decision: FAIL). The draft goes
from 60 to **69 pages**, dated "23 September 2026 (missing-ingredients
revision)".

- **Computation.** No new physics was computed. One existing script was re-run
  so that the certificate register could cite a log: the orchestrator's lock
  spot check `notes/missing_ingredients_2026-09-22/working/orch_lock_check.py`.
  Its seeded re-run, `results/missing_ingredients_orch_lock_check_run1_output.txt`,
  reproduces the SYNTHESIS numbers: 16 of 40 cutoffs prefer rank one, and none
  of the 16 has π ≥ 0 on (0, 4M].
- **QA.** `scripts/missing_ingredients_delivery.py` passes 13/13 checks and
  writes `results/missing_ingredients_manifest.json`. The 22 September script
  `scripts/audit_integration_delivery.py` passes 8/8 on the new build. Its C6
  (delivered copy) and C8 (22 Sep labels) still apply.
- **Snapshot.** The pre-edit sources, `main.pdf`, `main.log` and the 22 Sep
  manifest are in `results/missing_ingredients_before/`.

## What changed, against the task list

**(a) Vacuum selection** (`sec7_spectral.tex`, `sec:vacuum`). The passage
claimed that the ν_R direction was selected by the order-one axiom and was
"not" an input. It is rewritten in six steps (ADDENDUM b §1, R3 item 4, R4
items 1, 5, 6):

1. The three vacuum choices are all inputs.
2. **Bidoublet choices (doublet wall).** At the ν_R slot the Majorana-induced
   mass form on the full (1+15,2,2) block is PSD up and zero down, with an exact
   PQ U(1). So the light doublet is down-type. Both vevs would give a visible
   axion. The doublet splitting and explicit PQ breaking are therefore inputs.
3. **Majorana direction: not new.** The identification is attributed to CCvS
   and to CCM Prop. 2.11, and stated as not new.
4. **Correction 1.** Order one alone admits ν_R e_R, u_R ν_R and u_R e_R
   entries. The selection needs CCM's photon condition as well
   ([D, C_F] = 0, Def. 2.20, Remark 2.19). Also stated: the photon condition
   alone suffices on the Majorana block, Boyle–Farnsworth's associativity
   derivation presupposes the SM algebra, and the linear-field commutant bound
   (≤ 24, equality only on Segre squares) makes ν_R the maximal first-order
   vacuum, which is the companion paper's maximality premise.
5. **Correction 2.** After the lock theorem the choice is an input. A soft
   order-one penalty (∝ y⁴) cannot beat the −8y² tachyon; a hard constraint can.
6. **The declared vacuum.** A new `Assumption (Majorana vacuum)`
   (`ass:vacuum`) states the cleanest SM-free form. Around it the text gives:
   - the equivalent forms of the assumption;
   - the one-bit reduction via technical naturalness, labelled a restatement,
     not a derivation;
   - the near-U(8) sign;
   - the no-derivation verdict;
   - the energetic tension;
   - the unresolved tension with CCvS's local-minimum claim, including their
     hand-picked Yukawas and the uncomputed Δ-Hessian at v/w ~ 1e-12.

`sec:align` now refers to the constraint. It adds one clause: the charge-free
form, like order one and associativity, is blind to Dirac-block alignment
(ADDENDUM b "What it leaves open").

**(b) The multi-trace pointers.** A grep found two:
- `sec7_spectral.tex`, `sec:twist`, the old l.383;
- `sec8_status.tex`, "complete account" item 5, the old l.197.

Both now state the precise requirement: a negative purity-type single-trace
coefficient held up by a dominant double trace (Li 1974; Karimi Khozani 2019).
A double trace alone has shape (1,0,0) and leaves η unchanged. Both point to
`eq:positive-potential`, which already has the sign. A third mention, in
`sec7c_join.tex` ("the single-trace and double-trace parts"), is about the
DeWitt metric and was left alone.

**(c) New subsection `sec:lock`**, *One wall: Schur convexity and the
gauge-kinetic lock* (end of `sec7_spectral.tex`, after `sec:a6`). It contains:
- `Proposition (Schur convexity)` (`prop:schur`), with the Karamata proof, in
  the paper's notation (exact density Σ F, F'' = f);
- `Theorem (Gauge-kinetic lock)` (`thm:lock`), with the exact scope of P4 R1-12
  and a proof sketch that follows R1-12: the kernel identity, the positive
  gauge kernel, and the Abel representation with μ ≥ 0;
- the certificate checks (r6, r7, orch);
- the reading: a spectral SM preference costs a gauge ghost below about 2m_R;
- what the theorem does not cover: curvature and a₆ terms, Wilson-line
  backgrounds, the Lorentzian/Krein setting;
- the Li shapes, and Q9 recorded as a compression, not a supplier (P4 §1
  item 2, SYNTHESIS §3);
- `Remark (Sector weights, bosonic partners and the accidental U(8))`
  (`rem:lock-sectors`): P1's f₀ lock and portal weights, the family window,
  bosonic partners with Kuchimanchi–Mohapatra, P2's U(8), and the 13/2 vs 11/2
  alignment energy with its regulator caveat.

**(d) New subsection `sec:tworegion`**, *Boundaries and a physical outside
phase*. It covers:
- **The stage-3 bag.** Its boundary term is the Schur-concave mirror of the
  bulk, 1 − e^{−tλ²} per pair, carrying both signs. It selects nothing, for
  three reasons: area suppression (0.89/Λ), separability, and the fact that it
  exists only on the doubled space. The effect needs J-compatibility, not χ₋.
- **The protocol.** Model, outsides, criteria T1–T3, and the controls.
- **The M → ∞ limit.** It gives the bag with sign P, and the 0/π-junction
  average.
- **The Josephson term** (`eq:josephson`), with the Andreev/Jackiw–Rebbi
  reading.
- **`Proposition (Unit outsides are flavour-blind)`** (`prop:unit-outside`):
  the U(8)/O(8) theorem with its proof.
- **The criteria table** and the FAIL decision.
- **Informative results:**
  - the P_b rank bit φ(m) = e^{−m/2}I₀(m/2) − e^{−m}, which matters only for
    Vol/Area ≲ 0.5/Λ (ℓ* = 0.53/Λ);
  - the non-monotone wall F² weight for smooth steps;
  - the generic-outside check (run3).
- **The general reading and the scope.**

**(e) Status** (`sec8_status.tex`):
- a paragraph in "What has been established" summarising `sec:lock` and
  `sec:tworegion`;
- the spectral-branch paragraph now states the declared constraint;
- a numbered list of the remaining inputs (fact 8);
- a paragraph on the routes closed in the same exercise (SYNTHESIS §4; fact 7);
- a new subsection **`sec:reading`, *The reading decision***:
  - the identified reading is excluded, for four reasons: centraliser 0 (A.7),
    the FRW congruence, GW170817 by six to nine orders, and soldering;
  - the separated reading is adopted;
  - the observers are gauge labels;
  - the kinematic core is a type-matching rule with λ < −1/4;
  - PS is selected by gauge unitarity;
  - λ = −1/2 is a statement about the gravitational contour;
  - parity = LR parity;
  - the finite Krein form is the open second decision;
- a correction paragraph in "Failures and superseded conclusions";
- item 5 of "complete account" rewritten. The choice is now made: the vacuum is
  declared through `ass:vacuum`, and the alternative functional is stated
  precisely. The open tests are listed: the constrained theory's predictions,
  the lock theorem on non-constant or curved backgrounds, the Spin(6,4) Michel
  analysis, CCvS's Δ-Hessian, and three families.
- the closing paragraph gains two sentences.

**(f) Inventory, abstract, introduction.**
- **`\InputInventory`** (`main.tex`): the spectral branch's "a vacuum
  prescription" now reads "the Majorana vacuum as a one-bit hard constraint (one
  superheavy right-handed state per family, technically natural), the doublet
  splitting and an explicit Peccei–Quinn breaking". The macro prints in four
  places: abstract, §1, §3 and §13.
- **Abstract.** Three sentences:
  - the obstruction is one inequality (Schur convexity, and the lock with a
    gauge ghost below about 2m_R);
  - a physical outside phase does not evade it;
  - the vacuum is declared, equivalent to CCM's first-order and photon
    conditions.
- **Introduction.** Results item (vi) gains the same content with references.
  The "Complete input inventory" paragraph now states the declared constraint
  and points to the status list.

**(g) Certificate register** (`appA_numerics.tex`), in the A.20–A.24
paragraph format:
- **A.25, the lock theorem and the vacuum datum.** Scripts under
  `notes/missing_ingredients_2026-09-22/working/`, with printed values from:
  - r3, r6, r7, orch (the rerun log), r1, p1_graded/r2, p2_t3_ew;
  - `r4_order_one`, rr1–rr4, and the near-U(8) κ = ±0.05 result.
- **A.26, the two-region calculation.** It records:
  - the frozen protocol and its hash prefix;
  - the three engines, with their script globs and reports;
  - all four controls with their tolerances, and cross-engine agreement;
  - the symmetry residuals;
  - the T3 smooth-step eigenvalues;
  - the run3 numbers, and the run1/run2 failures, which are kept;
  - the phase-omission discrepancy;
  - the lost referee step.

**(h) Bibliography.**
- Existing keys reused: CCM hep-th/0610241 is the existing `CC2007`, to which
  its arXiv number was added. Karimi Khozani is the existing `Karimi`.
- Six entries added, all cited:
  - `Li1974`;
  - `KuchimanchiMohapatra` (hep-ph/9306290);
  - `BoyleFarnsworth` (NJP 16 (2014) 123027, arXiv:1401.5083);
  - `JackiwRebbi`;
  - `Beenakker`;
  - `ALMR` (J. Éc. polytech. Math. 6 (2019) 329, arXiv:1808.09746).

**(i) Date line:** "23 September 2026 (missing-ingredients revision)".

## Integrated beyond the task list

- **Gate 538** (`sec1_intro.tex`, `sec8_status.tex`). Both passages said "the
  naturality bound, Gate 538 and the charged-graviton obstruction remain".
  SYNTHESIS §2.5 records that reliance on that bound was suspended by the
  9 September audit. Both passages now say the charged-graviton obstruction
  remains and the general naturality bound is not relied on.
- **Two cross-references.**
  - `sec9_dynamics.tex`: one sentence says the −κq term of
    `eq:positive-potential` is Li's sign, and points to `thm:lock`.
  - `sec3b_correlated.tex`: one sentence says the surviving alignment statement
    is the Schur convexity of `sec:lock`.
- **A typo in A.24.** A tab character had turned `\times` into "imes" in the
  printed "9×10⁻¹⁵" of the stage-F entry. This was fixed against
  `RESULTS_2026-09-22_cone_rg_flow.md` l.78, which says 9e-15.

## Departures

- **Manifest restored.** Running `audit_integration_delivery.py` rewrites
  `results/audit_integration_manifest.json`, the 22 September delivery record.
  To keep that record, the original was restored from the snapshot; it is
  byte-identical to the committed file. The regenerated manifest is saved as
  `results/missing_ingredients_audit_integration_recheck_manifest.json`, and
  the logs as `results/missing_ingredients_audit_integration_recheck_run1_output.txt`
  and `_run2_output.txt`.
- **Build history and two delivery runs.**
  - The first build had seven new underfull lines: three table cells and four
    A.26 lines with long paths. Ragged-right cells and restructured A.26
    sentences removed them before any QA run. The final build has the pre-edit
    count of 27 underfull lines, none in the new text. Underfull boxes are not
    a QA criterion.
  - `missing_ingredients_delivery_run1_output.txt` ran on that clean build.
  - A proofreading pass then made three small wording changes: "underlies" for
    "gives" in `sec:lock`, "at every M" in the P_b sentence, and the status
    sentence on sector weightings and bosonic partners. It also re-applied the
    A.24 typo fix, which an intermediate edit had undone.
  - `run2` was the valid run on the build delivered before the verification
    pass below; `run3` is the valid run on the final build.
  - Both passed 13/13.
- **Stricter citation check.** The new QA's citation check also reads
  `\cite[...]{...}`. The 22 Sep regex skips optional arguments, which is why its
  C5 stays green without checking the three `\cite[Def. 2.20]{CC2007}`-type
  calls.
- **Notation.** The lock theorem is written in the paper's notation, where the
  cutoff f is P4's F and the paper's F is P4's G. It uses the Takagi values of
  the Majorana block (each twice in D_F²), so M = Tr D_F²/(2Λ²). The statement
  "M = (m_R/Λ)², p ≲ 2m_R" is P4's.
- **Script locations.** A.25 cites scripts in
  `notes/missing_ingredients_2026-09-22/working/`, where they live, not in
  `scripts/`. The entry says so.
- **Criteria condensed.** The two-region criteria are condensed in the text.
  The full protocol wording stays in the RESULTS file above its marker.

## What was deliberately not changed

- **Protected files.** No frozen document, `canon/`, `gates/`, the root
  `paper/`, `ledger/` or `topics/` was edited. The Gate 538 "GENERAL" label in
  `notes/status_report.md` l.55 and in the gate's RESULT section is untouched;
  under the repository rules that correction belongs in START_HERE and INDEX,
  not in those files.
- **Unedited sections.** Eleven section files are byte-identical to the
  snapshot (checked by C13): `sec2`, `sec3_triple`, `sec4`, `sec5`, `sec6`,
  `sec7b`, `sec7c`, `sec9b`, `sec10`, `sec11` and `appB`.
  - The observer, uniqueness, framed-observer and kinetic-sign propositions keep
    their statements.
  - The reading decision is recorded in the status section, not by rewriting
    them.
  - "Gravitational/Higgs half" was already labelled an interpretation in
    `prop:signs`.
- **Earlier negative results kept.** The RG-flow, twist and a₆ results of
  22 September stand. The lock theorem explains them; it does not replace them.
- **No new claims.**
  - Nothing is promoted to the canonical programme.
  - Q9 is recorded as a compression of the sec9 EFT, not as a supplier.
  - The CCvS tension is stated as open, not resolved.
  - The lock theorem is stated only within its scope: flat space, constant
    fields, one Dirac-type sector, Euclidean signature.
- **Companion paper untouched.** The KO-6 companion paper
  (`spectral_algebra_paper/`) was not edited. Its maximality premise is cited
  through `\cite{Finite}`.
- **No coset citations.** SYNTHESIS §5 item 3 also asks for Isham–Salam–
  Strathdee 1971 and Borisov–Ogievetsky 1974 for the coset diagnosis. The
  paper does not make that diagnosis, so neither was added.
- **No git operation** was performed.

## Verification pass (later on 23 September)

A verifier checked every new sentence against the primary sources and made
four text corrections:
- `sec1_intro.tex` and `sec8_status.tex`: "equivalently one superheavy
  right-handed state per family" now ends "technically natural", as in
  ADDENDUM b §2 and `\InputInventory`. Rank one alone includes the entangled
  lines.
- `sec7_spectral.tex`, `sec:vacuum`: "no gauge-invariant weighting of the
  trace changes this" is limited to weightings that keep the gauge kinetic
  terms healthy (SYNTHESIS §4; the portal (k_L + 3k_R)/8 is positive only for
  healthy weights).
- `sec7_spectral.tex`, `sec:tworegion`: the lead-in to the criteria table said
  "for both cutoffs, both variants and every M tested". It now says "in both
  variants", and the P_b T1 cell carries the RESULTS scope (every t,
  M ≥ 10 and M → ∞, both cutoffs), since the P_b T3 cell differs by cutoff.
- `appA_numerics.tex`, A.25: the rr1 scan is the exhaustive scan of the 7806
  blocks with one to three nonzero entries
  (`notes/missing_ingredients_2026-09-22/working/stage4/referee/rr1_commutant.py`
  l.54).

The rebuild (three passes) is again 69 pages, with no errors or warnings and
27 underfull boxes; the delivered copy is byte-identical. Both QA scripts pass
on it: `results/missing_ingredients_delivery_run3_output.txt` (13/13) and
`results/missing_ingredients_audit_integration_recheck_run3_output.txt`
(8/8). As before, `results/audit_integration_manifest.json` was restored
afterwards, and the regenerated one was saved as
`results/missing_ingredients_audit_integration_recheck_manifest.json`.

## Orchestrator's final pass (later on 23 September)

- **Appendix header.** The stale path `workplans/spectral_route_2026-09/scripts/`, which predated this revision, now
  names the work plan's `scripts/` and `results/` folders. It notes the move out of `workplans/` on 22 Sep, and that
  some entries (A.25) name another location.
- **The first rewording overflowed a line.** It was rephrased so the log is clean again.
- **Rebuild.** Three passes: 69 pages, no errors or warnings, 27 underfull boxes. The delivered copy is byte-identical.
- **QA:**
  - `results/missing_ingredients_delivery_run4_output.txt` (13/13);
  - `results/missing_ingredients_audit_integration_recheck_run4_output.txt` (8/8);
  - `results/audit_integration_manifest.json` restored afterwards and identical to HEAD.
