# S3: The lock (draft of 13 Nov 2026, referee report applied)

*"The lock: the spectral action of the spectral Pati–Salam model and its Majorana vacuum. A gauge-kinetic lock and a
vacuum-selection no-go." L. McCurrach, Independent researcher. Paper S3 of `PAPER_PLAN.md` (decision D1: S3 owns the
full proofs; BIG states the results and cites S3). Refereed once (`REFEREE_S3_2026-11-13.txt`: 3 MUST, 7 SHOULD,
9 MINOR, verdict minor-to-major); all items applied, see `DISPOSITIONS_S3_2026-11-13.txt`.* *14 Nov (record update): the title is now "A gauge-kinetic lock on the Majorana vacuum of the spectral Pati–Salam model" (S3.tex l.54-55), chosen 13 Nov under the author's delegation (PAPER_PLAN.md, "Titles and AI disclosure").*

## Referee round of 13 Nov 2026 (summary)

- **M1** Prop 7.5 (unit outsides are flavour-blind) was false as stated: with U acting as in Lemma 2.1 (on R only),
  V_U does not fix P_b = D_E(1_2,0) (‖V P_b V* − P_b‖ = 7.9). The frozen lock's Prop 4.6 action (U identically on the
  L and R slots, Ū on antiparticles) is correct (1.8e-15; `anc/referee/m1_fix_check.py`: all identities ≤ 6e-15 over
  20 Haar draws, control fails at ≥ 7.5). Prop 7.5 then left S3 with the rest of the computed Section 7 (scope item);
  the corrected wording is recorded in the header of `removed_sec7_2026-11-13.tex`. **For the long paper:** BIG does
  not state the unit-outsides result (it has only the one-sentence "two-region protocol ... decided FAIL" in
  `rem:boundaries`, l.~3390-3397), so nothing there carries the wrong action; any future statement of it in BIG
  Part IV must use the frozen lock's action (U on colour ⊗ weak slot of both L and R, Ū on L̄, R̄).
- **M2** Novelty: Lemma 4.3 (gauge form factor for Laplace-transform cutoffs) is in Iochum–Levy–Vassilevich, CMP 316
  (2012) 595, arXiv:1108.3749 (not new); Lemma 6.1 in the symmetric phase for the heat kernel is Kurkov–Lizzi–
  Vassilevich, PLB 731 (2014) 311, arXiv:1312.2235, eq. (9); S3's version (massless levels of a nonzero D_F,
  admissible cutoffs, also C² cutoffs by a divided-difference route) is a modest extension. Both verified on INSPIRE
  (records 924385, 1268316) via `big_paper/tools/inspire_bib.py`; cited in "What is new", Lemma 4.3's proof and after
  Lemma 6.1. Genuinely new, as far as the novelty pass found: the Abel-transform lock identity (Thm 4.4), the Majorana
  kinetic and partner locks (Thms 6.3, 6.4, Cor 6.5), the exact homogeneous/Schur statements applied to the Majorana
  shape (Schur convexity itself is elementary: Karamata).
- **M3** The LLM section is now a `\draftnote{}` placeholder for the author. *14 Nov (record update): replaced on 13 Nov (3694105) by a final "Use of generative AI" section (S3.tex l.853); `\draftnote` is defined but unused.*
- **Scope** (referee's recommendation, adopted): the computed material of Section 7 (twist and Krein, supertrace,
  a_6/fibre premise, RG, boundaries with the two-region table and Prop 7.5) moved out; one paragraph (§7.3) lists it
  and cites the long paper (`\cite{Big}`, "in preparation", Part IV) and the record. Kept: the a_4 single-trace line
  (§7.1), sector weights (Rem 7.1, two sentences), weighted traces (Rem 7.2), ensembles (Rem 7.3), CCvS (Rem 8.1).
  **20 pp → 18 pp.**

## Files

- `S3.tex`, `S3.pdf`: the paper. pdflatex ×3: **18 pp**, no errors, no undefined references or citations, no
  overfull or underfull boxes, no warnings.
- `S3_pre_referee_2026-11-13.tex`: the draft as refereed (20 pp).
- `removed_sec7_2026-11-13.tex`: the old Section 7 verbatim, with a header recording what stayed and the M1 correction.
- `REFEREE_S3_2026-11-13.txt`, `DISPOSITIONS_S3_2026-11-13.txt`: the report and what was done with each item.
- `NEW_REFS.txt`: bibliography provenance (two new references, ILV2012 and KLV2014, INSPIRE-verified; one placeholder,
  Big).
- `anc/`: the ancillary scripts and their outputs (below); `anc/referee/`: the referee's scratch checks with outputs,
  and `m1_fix_check.py`.

## Claims, grades and sources

Grades: THEOREM = proved in S3; COMPUTED = numerical result of the record, stated as such in the paper.

| S3 | statement | grade | source |
|---|---|---|---|
| Lemma 2.1 | accidental U(8); spec D_E(0,H) = ±σ_k and 16 zeros | THEOREM | BIG `dat:lem:U8` |
| Prop 3.1 | image of the colour-universal seed: φ ∈ ℍ, X ∈ M_{4×2}(ℂ), H = H(X), 20 coordinates | THEOREM (+ exact checks in the record) | frozen lock Prop 3.1 |
| Lemma 3.2 | exact homogeneous density, F'' = f | THEOREM | BIG `lem:density` |
| Prop 3.3 | no tree vacuum below the cutoff for f ≥ 0 | THEOREM | BIG `prop:notree`; lock Prop 3.3 (audit F-1 wording) |
| Rem 3.4 | (i) explicit admissible f = 3e^{-2u} − e^{-u} with radial minimum at ln(3/2); compact support degenerate; (ii) rank one never the unique unconstrained minimiser | THEOREM (elementary) | (i) new here (the audit's own example, m* = 0.446, is another cutoff); (ii) audit NOTE §0 |
| Prop 3.5 | stationary points and spectrum of the truncation (K-units) | THEOREM, Hessian certified in the record | lock Prop 3.2 (audit F-2 convention) |
| Prop 4.1 | Schur convexity | THEOREM | BIG `prop:schur` |
| Def 4.2 | admissible cutoffs, with the integrability proof | — | BIG `sign:admissible` |
| Lemma 4.3 | gauge form factor π_f for admissible f | THEOREM, NOT NEW (Iochum–Levy–Vassilevich 2012; standard proper-time vacuum polarisation; checked to 1e-13) | BIG `lem:formfactor`; audit L |
| Thm 4.4 | gauge-kinetic lock, full Abel proof | THEOREM | BIG `thm:lock` (proof verbatim in substance) |
| Rem 4.5 | scope and extensions (i)–(vi) | COMPUTED/record theorems, cited | BIG `rem:lockscope`; audit L-2, L-3 |
| Rem 4.6 | Lorentzian one-sided class, φ(0) = φ'(0) = 0 | argument + COMPUTED scans | lock Rem 4.4 (referee S2) |
| Prop 5.1 | shapes on the cone, incl. partial traces (1,−2,0); Li's regime | THEOREM | BIG `prop:shapes`; partial traces proved here (BIG cites the record) |
| Lemma 6.1 | second variation between massless levels: (4Λ²/16π²) tr OO† [qπ_H − 2∫f] | THEOREM, modest extension of Kurkov–Lizzi–Vassilevich 2014 eq. (9) (full proof: Duhamel + Gaussian integral + superposition; C² route by divided differences noted and checked, 2e-10) | PSC REPORT §3.0 (untested_corners) |
| Rem 6.2 | kernels for general level pairs; W_R mass term | COMPUTED | PSC REPORT §3.0 |
| Thm 6.3 | Majorana kinetic lock | THEOREM | BIG `sign:majorana`; PSC §3.5.1 |
| Thm 6.4 | partner lock under (H1)–(H4), incl. "no mixing" | THEOREM (refereed THEOREM in the record; full proof here) | BIG `sign:partner`; PSC §3.5.2; untested_corners NOTE §0, §7 |
| Cor 6.5 | the cone's six colour-triplet shape modes have kernel x²Γ_P | THEOREM (new proof; the record has it as a referee check) | referee_record_2026-10-31.txt §1.1 |
| Rem 6.6 | (H2) essential; per-sector cutoffs (0 of 1396) | COMPUTED | BIG `sign:partnerscope`; PSC |
| §7.1 | a_4 single trace, shape (1,−4,4) | argument (one line) | lock §4.3 |
| Rem 7.1 | sector weights: weights multiply both sides; sign flips exactly with SU(2)_R and Majorana ghosts | argument + record | lock Rem 4.5; BIG `sign:split` |
| Rem 7.2 | weighted traces beyond a_4 (extension of Thm 4.4 by its own proof; four ways to Li's sign) | THEOREM (extension) + record | BIG `sign:split` |
| Rem 7.3 | ensembles/averaged geometries | THEOREM (short argument) + COMPUTED | BIG `sign:ensembles`; untested_corners DE |
| §7.3 | one paragraph listing the computed tests now only in BIG Part IV / the record (twist, Krein, supertrace, a_6, RG, boundaries) | pointer | — |
| Rem 8.1 | CCvS local question, physical-hierarchy Hessian | COMPUTED | lock §4.1, A.7; BIG `rem:local` |

Removed after the referee round (in `removed_sec7_2026-11-13.tex`): the twist/Krein computations of old §7.1, old
Rem 7.3 (vector supertrace), old §7.3 (fibre curvature), §7.4 (RG), §7.5 (chiral bag, two-region protocol and table,
Prop 7.5).

Proved vs computed, in one line: every numbered theorem, proposition, lemma and corollary is proved in S3; everything
labelled "computed" in the paper (Rem 4.5 items, Rem 4.6 scans, Rem 6.2, Rem 6.6, Rem 7.1's computed basis, the last
sentence of Rem 7.3, Rem 8.1, the spectrum certificate of Prop 3.5) rests on the record. Lemma 4.3 is proved by citing
the standard proper-time vacuum polarisation for exponentials (and ILV 2012) and superposing; S3 does not rederive the
vector loop. Lemma 6.1's proof is at the usual level of rigour for traces per unit volume (Duhamel, Fubini).

## What was rerun (13 Nov, Python 3.11.9, NumPy 2.3.3, SciPy 1.16.2)

Copied into `anc/` and rerun; outputs are `*_rerun_output.txt` (or the script's own output file):

| script | origin | result |
|---|---|---|
| `s3_checks.py` (new) | written for S3 | C1–C7 all PASS: density vs 4D quadrature 3.5e-9; radial minimum at ln(3/2); lock identity with the proof's explicit Abel weight, 60 cases, 4.4e-8, μ ≥ 0, 16 rank-one-preferred all with π_f < 0, control fails; Majorana identity 2.2e-11; Lemma 6.1's two momentum integrals 3.0e-8, control fails; partner constant-field Hessian 4e-5 (finite-difference), U(8) directions flat, Γ_P < 0 on [0,4M) for 200/200; shapes incl. partial traces; Cor 6.5 map |
| `L_lock_check.py` | audit, `notes/spectral_action_audit_2026-10-30/working/L/` | identical to the record's output (1200 comparisons, 365 rank-one-preferred, 0 without ghost; φ-on scaling power 2.00; 3-family and unconstrained-minimum checks) |
| `L_formfactor_check.py` | same | identical apart from a SciPy roundoff warning; 1.07e-13, controls fail |
| `psc_theorems.py` (+ `psc_common.py`) | `notes/untested_corners_2026-10-31/PSC/` | identical to the record's output (T1, T2 PASS, 400 cutoffs) |
| `orch_lock_check.py` | `notes/missing_ingredients_2026-09-22/working/` | identical numbers to `results/missing_ingredients_orch_lock_check_run1_output.txt` (16 of 40 prefer rank one, 0 violations) |
| `r7_lock_theorem.py`, `r6_formfactor.py`, `r1_cone_casimir.py`, `r3_so64_flat.py` | `.../stage2/referee/` | identical where printed; r1 residuals differ in the last digit. **Note:** the recorded outputs of r7 and r6 contain extra lines (r7's "INDEPENDENT CHECK" against the spinor-QED kernel; r6's control dV = 3.37e-8) that the scripts as they stand in the record do not print: those outputs came from a later or earlier version of the scripts. The frozen lock's A.4 quotes both lines. |

After the referee round `s3_checks.py` was rerun with plain `python` (13 Nov): output
`anc/s3_checks_rerun_postreferee.txt`, identical line for line to `s3_checks_output.txt`, C1–C7 PASS. (It does not run
under `python -I`: numpy is in the user site-packages.) `anc/referee/`: `unit_outside_check.py` (refutes old Prop 7.5),
`lemma61_dk_check.py` (Lemma 6.1 by Daletskii–Krein + Hermite–Genocchi for (1−u)_+^3, 1.1e-10 or better at q = 0.3, 1,
3; tadpole exact; the (1+u)^−4 case is 1e-5, limited by the k ≤ 6 truncation of the quadrature),
`m1_fix_check.py` (new: corrected action), each with `*_output.txt`; `s3_checks_rerun.txt` is the referee's own rerun.

The five record scripts carried a `sys.path.insert` to the record's vendored `scripts/_deps` (built for another Python);
in the `anc/` copies that one line is replaced by a comment, nothing else changed. `psc_controls.py` was copied (it
is imported context for the PSC kernels) but not rerun. Not copied or rerun: the correlated-image, truncation, Krein,
a_6, RG-flow, Lorentzian-scan, two-region and physical-hierarchy scripts (`spectral_route_2026-09/scripts/`): they
import a chain of record modules and write into the record's `results/`, so running them from a copy would either
fail or write into the record.

## Differences from the frozen lock paper (`paper_reading_A_split_2026-10-22/frozen/lock/`, 22 pp)

- **Restructured around the proofs** (D1, settling referee M1): full proofs of Lemma 3.2, Thm 4.4 (Abel step, K ≥ 0),
  Lemma 4.3, Prop 5.1, and the new Section 6 (Lemma 6.1, Thm 6.3, Thm 6.4, Cor 6.5), none of which the lock had in
  full; the lock cited the restatement for Lemma 7.4 and the admissible class.
- **Removed (BIG owns them under D1):** the vacuum-datum part of lock §4.1 (linear-field ratios 1/16 vs 1/2, the doublet
  wall and its sector-weight portal, Peccei–Quinn and strong CP, the order-one/photon/maximal-commutant discussion,
  Assumption 4.1, technical naturalness, the principles examined, Michel–Radicati). S3 keeps only the soft-penalty
  sentence (§8) and the CCvS comparison (Rem 8.1).
- **Removed:** the [ExchangeCheck] su(16) depth result and the tuned-doublet sentence of lock §4.5 (referee L1's
  preferred option); the compressed functional is kept with the reasons it is not a spectral action.
- **Own work** now cited as one `\cite{Record}` (was FiniteGeometry, Finite, DynamicsRecord, Restatement, ExchangeCheck).
- **Condensed:** RG flow (§7.4), twist/Krein (§7.1), a_6 (§7.3), boundaries (§7.5; the table is kept), the quantum
  diagnostics of lock §3.3 (one paragraph), the general-seed paragraph.
- **Added:** Rem 3.4 (explicit radial-minimum example; unconstrained minimum), Rem 6.2, Rem 7.2–7.4 (from BIG), the
  "ghost in the unbroken sector" and bidoublet/three-family items of Rem 4.5 (audit L-2, L-3).
- **Corrected relative to the lock:** (a) lock vacuum.tex l.177 says rank one is a fixed-z local minimum "exactly when
  η > 0"; at η = 0 < κ it is also a strict local minimum, so S3 says "if η > 0 or η = 0 < κ, and not if η < 0"
  (completed after referee S5); (b) Karimi's paper
  is described with BIG's wording ("what the potential would need if its coefficients were free, noting that the
  spectral action supplies no double trace"), not the lock's "the window stated for the spectral PS model";
  (c) notation: weak basis e_↑, e_↓ instead of e_0, e_1; the Majorana vector of a rank-one block is v (z is x²+y²).
- Kept from the lock: the precursor written as 4 ⊗ 2_R (BIG writes (4̄,1,2); a convention, both of odd quadrality).

## Differences from BIG (`big_paper/big.tex`)

*Update 13 Nov, after the referee round:* points 1 and 6 below are now fixed in BIG (see `big_paper/README.md`, entry
"S3 referee fixes"): `sign:partner` (H2) and the radius clause now use the referee's wording (a term depending on H only
through the scalar field tr H(x)H(x)†; "local" was sufficient but narrower than needed), and `rem:local` (and the
matching sentence in the declared-vacuum paragraph) says "saddle of the truncated potential". BIG also now cites ILV2012
at `lem:formfactor` and KLV2014 at the Majorana form-factor paragraph. The original list follows.

S3 matches BIG's statements of `prop:notree`, `prop:schur`, `sign:admissible`, `lem:formfactor`, `thm:lock`/`sign:lockid`,
`rem:lockscope`, `prop:shapes`, `sign:majorana`/`sign:majid`, `sign:partner`, `sign:partnerscope`, `sign:split`,
`sign:supertrace`, `sign:ensembles` and `blind:prop:fact1` (= S3 Lemma 2.1). No statement disagrees. Points for BIG:

1. **Radius term.** BIG `sign:partner` holds the radius "by any function of tr HH†"; S3 says "any *local* function"
   (the proof needs a potential term ∫g(tr HH†) d⁴x for the constant-term argument). Suggest adding "local" in BIG.
2. **Partner kernel and Majorana form factor.** BIG cites the record for Γ_P and for "π_H is the Majorana field's own
   kinetic form factor"; S3 now proves both (Lemma 6.1). BIG can cite S3 there.
3. **Partial traces.** BIG's text after `prop:shapes` cites the record for the (1,−2,0) shape; S3 Prop 5.1 proves it.
4. **Sign-changing radial point.** BIG (after `prop:notree`) cites the record; S3 Rem 3.4 gives f = 3e^{-2u} − e^{-u},
   m* = ln(3/2).
5. **Notation.** BIG writes r = x² + y² and shapes (a₁,a₂,a₃); S3 (like the lock) writes z and (α,η,κ). BIG's "strict
   fixed-norm minimum" wording is consistent with S3's correction above.
6. **"Saddle of the spectral potential".** BIG `rem:local` (l.3197) ends "a saddle of the spectral potential"; the lock
   referee's S12 and the audit's F-2 context call it a saddle of the *truncated* potential, as S3 Rem 8.1 does.
7. BIG's mention of the ghost in the unbroken sector and its three extensions of `rem:lockscope` are copied with their
   justification; nothing to change.

No discrepancy with the record was found. The record items used, with their dated corrections: the audit's F-1, F-2,
L-1, L-2, L-3, L-6, L-9 and the Lorentzian-condition drift (all respected); the 31 Oct PSC answer to L-1; the partner
lock's hypotheses (H1)–(H4) as restored after the record-turn referee's MUST.

## Questions answered by the referee round

- **Scope of S3** (old Q1): answered: computed Section 7 moved to BIG Part IV / the record; S3 is 18 pp.
- **Novelty pass** (old Q2): answered (referee §7): Lemma 4.3 not new (ILV 2012), Lemma 6.1 a modest extension (KLV
  2014), Thm 4.4, Thms 6.3/6.4, Cor 6.5 not found in the literature searched; Schur convexity elementary. The referee
  searched arXiv full texts and the web, not INSPIRE/MathSciNet directly; Marcolli–Pierpaoli and van Suijlekom's book
  were not read page by page.
- **Karimi** (old Q3): answered: the paraphrase is fair against the full text of arXiv:1905.04533 (his eq. (7) and
  conclusion); m7 adds that Karimi already found the truncation's negative masses (after Prop 3.5).
- **Refereeing** (old Q7): done once; the new proofs (Lemma 6.1, no-mixing step of Thm 6.4, Cor 6.5) were re-derived
  by the referee and found sound; (H1)'s trace now carries the projection P_{R⊕R̄} (S7), (H2) covers the full action (S2).

## Open questions for the author

1. **Title and subtitle**: the two-line form follows PAPER_PLAN; not yet accepted by the author. *14 Nov (record update): title chosen 13 Nov under the author's delegation (PAPER_PLAN.md, "Titles and AI disclosure"; S3.tex l.54-55).*
2. **LLM statement**: now a `\draftnote{}` placeholder (M3); the author writes it, including what was personally
   checked. The intro's "obtained and checked in the author's research record" (was "refereed", m9) may be adjusted to
   match. *14 Nov (record update): the LLM section is now a final "Use of generative AI" section (S3.tex l.853; 3694105), no longer a placeholder; see the 13 Nov line at the end of this file.*
3. **Citations unsorted.** natbib/cite are not installed in this MiKTeX (pdflatex hung trying to fetch natbib), so
   multiple citations print in the order written.
4. **anc file names** keep the record's names (r7, orch, L_, psc_), as the archive plan's D4 decided for the lock.
5. **(H3) could be weakened** to C² with decay (m6: the divided-difference route is noted after Lemma 6.1 and checked
   numerically, but not made the proof); a Daletskii–Krein reference would then be needed (NEW_REFS, not added).
6. **`\cite{Big}`** is a placeholder bibitem ("in preparation"); update when the long paper has an arXiv number, and
   check that its Part IV numbering still holds.

**13 Nov: titles chosen and AI disclosure rewritten** (see PAPER_PLAN.md, "Titles and AI disclosure"). Builds clean.

**14 Nov: the three-family item of the scope remark, from Test L3F** (`../../spectral_route_2026-09/notes/three_family_lock_2026-11-14/NOTE.md`,
refereed, LOCK3-HOLDS; applied at the author's instruction; edited by hand; git holds the text before).
- The last item of the scope remark no longer says that the weak sense of "prefers" does not carry over at three
  families. It now says the weak sense carries over against every spectrum with the same heavy-neutrino masses, each
  spread within its family: a ghost below 2 max m_R,i for a preference, and below 2 min m_R,i for a minimum, even a local
  one, unless f vanishes on that window (cites Record). It fails only against spectra that change the heavy masses (item
  A4), and the family matrix that fixes them is declared.
- S3.tex: 18 pp, no errors, warnings, undefined references or overfull boxes. Not re-refereed.
