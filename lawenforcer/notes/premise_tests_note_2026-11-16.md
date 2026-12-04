# Tests PT-M and PT-CP: two premises put to the flavour data (16 November 2026)

> **Status, 16 Nov night: refereed once, MAJOR REVISION (`working/REFEREE.txt`; `DISPOSITIONS.txt` takes precedence).**
> §0–§7 stand with small corrections. In §8–§10 three things are withdrawn or corrected, in §11: "the aligned form
> fails the data" (withdrawn: only one sign class of H was searched, and the referee found an ACCEPTABLE aligned fit
> in the other); "the leptonic phase is a problem" (wrong); the loop numbers (too large by one to two orders).
> Read §11 before citing anything from §8–§10.

*Author, 16 Nov: "do the untested ones" (the two premises the inventory of the same day left untested).*

- *Files: `PROTOCOL_PT.txt` (frozen before any fit; prefix hash printed by the runs, whole-file hash and time in
  `working/FREEZE_WITNESS_PT.txt`); `working/pt_models.py`, `pt_run.py`, `pt_jobs.jsonl`, `pt_run_run1_output.txt`;
  post hoc: `working/pt_run_posthoc.py`, `pt_jobs_posthoc.jsonl`, `pt_run_posthoc_run1_output.txt`.*
- *Engine: Test Y's (`scripts/ty_common.py`), imported read-only, on its own interpreter with the vendored numpy 2.5.3
  and scipy 1.18.1; its runtime check passes. The premises are imposed by a subclass that overwrites the constrained
  coordinates. Budget: Test Y's variant budget, 400 starts, one seed per job, 11 workers.*
- *Not refereed. Not blind: the protocol states the expectations. Nothing outside this folder was edited.*
- *Tags: [C] computed here, [A] short argument, [I] inference, [R] record.*

## 0. Results

| Premise | Word | In short |
|---|---|---|
| PT-M, a family-blind Majorana matrix | **FAILS** | POOR in both forms and both orderings; χ² 70 to 188, against 0 unconstrained |
| PT-CP, CP a symmetry of the start | **FITS** | GOOD in both orderings; χ² 0.00 and 0.002 |
| PT-CP-th, the same with θ̄ = 0 at tree level, frozen form | THETA-TENSION by the letter; **not converged** | POOR, χ² 646 and 3298, both searches still falling when stopped |
| the same, θ̄ = 0 imposed exactly (post hoc) | **fits exactly** | GOOD in all three branches and both orderings, χ² < 10⁻²² |

The screening agent had expected PT-M to fit broadly. It does not. I had expected PT-CP to fit and θ̄ to be generic at
its fits; that is what happened.

## 1. PT-M: three degenerate heavy neutrinos

| Form | Ordering | χ² | Largest pulls | Search |
|---|---|---|---|---|
| (b) F = f exp(iA), 29 parameters | NO | 70.1 | τ 6.9, b 4.6 | converged (70.48, 70.15, 70.14) |
| (b) | IO | 133.9 | τ 9.7, b 6.3 | still falling slowly (142, 136, 134): capped |
| (a) F = f·1, aligned, 23 parameters | NO | 177.8 | τ 10.5, b 7.1, s 3.9 | converged |
| (a) | IO | 188.4 | τ 10.1, b 7.1, s 5.9 | converged |

- **Why** [A]. In Test Y's form one matrix F is the Majorana matrix and the 126-type Dirac term, and it enters M_d and
  M_e with weights +1 and −3. It is what separates the b and τ masses and the s and μ masses. A matrix with F†F ∝ 1
  has three singular values equal, so it cannot do that family by family.
- **Scope.** The failure belongs to the declared form in which F does both jobs (Test Y's declaration, a minimal-SO(10)
  type sum rule). The construction itself imposes no relation between the Majorana matrix and the (15,2,2) Yukawa
  matrix (BIG, Remark `num:rem:menu`). With the two independent, the premise costs nothing and constrains only the
  heavy masses. So PT-M says: *family-blind Majorana masses and the minimal sum rule cannot both hold.*
- One seed and 400 starts per job. Evidence, not a certificate; (b)-IO in particular had not finished descending.

## 2. PT-CP: real Yukawa matrices, phases only from the vacuum

- **It fits** [C]. NO: χ² = 2 × 10⁻²⁵. IO: χ² = 0.0017, max pull 0.03. All twenty lowest distinct fits are GOOD in both
  orderings. The CKM phase is reproduced from the phases of the VEV ratios alone.
- **θ̄ at tree level is generic at those fits** [C]: |θ_tree| from 0.19 to 3.13 (NO) and 0.05 to 2.97 (IO).
- **It does not look predictive** [C, indication only]: over the lowest fits the lightest neutrino mass runs from
  3 × 10⁻⁴ to 6 × 10⁻³ eV (NO) and the leptonic Dirac phase takes values all round the circle. No profiles were run.

## 3. θ̄ = 0 at tree level

- **The frozen form** added 1000 |θ_tree| to the engine's feasibility measure. Both jobs ended POOR (χ² 646, worst
  pull the CKM phase at 23σ; χ² 3298), with the search capped while still falling by 10 % or more per round. By the
  protocol's letter that is THETA-TENSION. It is an artefact of a stiff penalty, as the next item shows.
- **Post hoc, exact** [C; not in the protocol]. With H, F, G real, det M_d is real and det M_u = r³ det(H + sF + t_u G).
  So θ_tree = 0 is one equation for the phase of r, with three branches. Solving it removes one parameter (23 left).
  All six jobs (three branches, two orderings) are GOOD with χ² below 10⁻²², and |θ_tree| < 10⁻¹⁴ at every fit.
- **Why it is free** [A]. The phase of r is an overall phase of M_u and M_D. It drops out of every quark observable and
  enters the neutrinos only through the relative phase of the type-I term (∝ r²) and the type-II term. The neutrino
  sector has room to absorb that.
- **What it does and does not give** [I].
  - It gives: a CP-symmetric start is compatible with all eighteen observables and with θ̄ = 0 at tree level at once.
  - It does not give a reason for θ̄ = 0. The phase of r has to take one particular value; nothing computed here
    says the scalar potential puts it there. That is one phase tuned to 10⁻¹⁰, in place of the thirteen or
    fourteen CP-odd zeros the record declares now.
  - It says nothing beyond tree level. The record's estimate is that running regenerates 10⁻⁵ to 10⁻⁴ (θ̄ scoping,
    unrefereed). Whether real matrices change that estimate was not computed.
  - It needs the vacuum's phases to come from somewhere: spontaneous CP violation in the scalar potential, which the
    15 Nov scoping counted as a declared sector.

## 4. For the ledger

No entry changes.
- PT-M removes nothing and rules out one combination of declarations.
- PT-CP would replace "the CP-odd couplings vanish" by "CP is a symmetry, broken by the vacuum, with one vacuum phase
  at a special value". On the record's count rule that is a trade, and θ̄ stays an input until something fixes that
  phase. It is the first form in the record in which θ̄ = 0 at tree level and the CKM phase are obtained together from
  one symmetry statement, and it is cheap to take further.

## 5. What would take PT-CP further

1. Does the scalar potential of the declared content, with CP imposed, have a minimum whose VEV phases satisfy
   arg det(M_u M_d) = 0? A statement about the potential, not a fit.
2. The one-loop θ̄ with real matrices and complex VEV ratios, using the θ̄ scoping's trace formulas.
3. Profiles of the lightest neutrino mass and the leptonic phase in the exact θ̄ = 0 model, to decide broad against
   predictive by Test Y's own rule.

## 6. Proposed record lines (not applied)

1. θ̄ scoping and SPEC J8: "16 Nov, Test PT-CP (unrefereed): with real Yukawa matrices and complex VEV ratios the
   eighteen flavour observables are fitted exactly in both orderings, and θ̄ = 0 at tree level can be imposed exactly
   at no cost in the fit (post hoc). The phase that does it is not fixed by anything computed."
2. Test Y's note: "16 Nov, Test PT-M (unrefereed): F†F ∝ 1 in the declared form fits in neither ordering (χ² ≥ 70,
   τ and b)."

## 7. Test PT-H: does the CP-symmetric potential fix the phase? (16 Nov, later; frozen protocol, unrefereed)

*Author: "Yes, check it". Files: `PROTOCOL_PTH.txt` (frozen before the algebra check and the fits;
`working/FREEZE_WITNESS_PTH.txt`); `working/pth_algebra.py` and output; `working/pth_run.py`, `pth_jobs.jsonl`,
`pth_run_run1_output.txt`. Same engine and budget as above.*

**Answer: not in general; yes at one symmetric point, and the form that point gives fits the data.**

**Step 1, the algebra: ALGEBRA-HOLDS** [C].
- *No-go.* For mass matrices built from real Yukawa matrices of one symmetry type, arg det is independent of the
  Yukawa values only when the VEVs are relatively real (phases 0 and π, of 181 values scanned). The matrices are then
  real and the Jarlskog invariant vanishes. So a vacuum cannot give θ_tree = 0 for every coupling and a CKM phase.
- *Exception.* With a symmetric and an antisymmetric type, M = S + e^{ip}A, arg det is also independent of the
  couplings at p = π/2. There M is Hermitian: det(S + tA) is even in t (max relative difference 10⁻¹² over 20 000
  cases), arg det(M_u M_d) is 0 or π to 10⁻¹¹, and the Jarlskog invariant is non-zero generically.
- *Why π/2 is special* [A]. It is the point fixed by CP combined with a sign change of the antisymmetric-type
  scalars. A potential with both symmetries is stationary there. The Yukawa couplings do not respect the sign change.
- *Record.* Exact parity already gives Hermitian Dirac matrices and θ̄ = 0 or π for real VEVs (Test DIP C9, quoted in
  the θ̄ scoping l.58-60). In Test Y's labelled form that is the same statement: symmetric and Hermitian means real,
  antisymmetric and Hermitian means imaginary.

**Step 2, the fit: PT-H FITS in both orderings** [C].

| Ordering | Seed | χ² | Label |
|---|---|---|---|
| NO | 9101 | 1 × 10⁻²⁴ | GOOD |
| NO | 9102 | 3 × 10⁻²⁴ | GOOD |
| IO | 9201 | 5 × 10⁻²² | GOOD |
| IO | 9202 | 0.064 (max pull 0.2) | GOOD |

Model: H real diagonal, F real symmetric, G imaginary antisymmetric, all VEV ratios real. 19 parameters, 18
observables. θ_tree is 0 or π at every fit, as it must be; the sign of r, which no observable sees, chooses between
them.

**What the fits look like** [C; an indication only: no profiles, twenty lowest distinct fits per job].
- *Normal ordering:* many distinct exact solutions. Lightest neutrino mass 2 to 7 × 10⁻³ eV; the leptonic Dirac
  phase takes values all round the circle; m_ββ 10⁻⁴ to 3 × 10⁻³ eV. Not predictive on this evidence.
- *Inverted ordering:* the solutions cluster. Lightest mass 0.049 eV (one at 0.053), m_ββ 0.057 eV, leptonic phase
  286° or its mirror 74°. But a lightest mass of 0.049 eV is above the cosmological bound the record uses for this
  ordering, 0.024 eV (Test Y's ML_MAX). So on this evidence the inverted solutions found are excluded by cosmology.
  Whether other inverted solutions exist was not searched for.

**What it means** [I].
- With exact parity and CP at the start, and the vacuum at the symmetric phase point, the eighteen flavour
  observables are reproduced and θ̄ vanishes at tree level because the mass matrices are Hermitian, not because a
  coupling or a phase was set to zero by hand. I did not find this form fitted in the record.
- It is not new physics: Hermitian mass matrices from a 10, a 126 and a 120 with spontaneous CP violation are in the
  literature on minimal SO(10) [from memory, unchecked]. A literature check is needed before any claim of novelty.
- It rests on Test Y's declared labelled form. In the construction's own content one bidoublet carries a general
  family matrix, symmetric and antisymmetric parts together, with one VEV; the Hermitian structure then needs
  parity, not a vacuum phase.
- It is a tree-level statement. The sign-change symmetry that protects π/2 is broken by the Yukawa couplings, at one
  loop through traces such as Tr(H²FG) [A, not computed]. The record's estimate for the benchmark, 10⁻⁵ to 10⁻⁴ from
  running, is the scale to beat.
- For the ledger: θ̄ would move from "declared zeros" to "a consequence of two symmetries and a vacuum at a symmetric
  point, at tree level". That is a trade on the count rule, and a better-motivated one. It becomes a reduction only if
  the loop corrections are shown to be small.

**Next, in order of cost.**
1. A literature check on the Hermitian 10 + 126 + 120 form and on the no-go statement.
2. The one-loop shift of the vacuum phase from π/2, and θ̄ from it.
3. Profiles in normal ordering; a search for inverted solutions below the cosmological bound.
4. A referee read of this section and of §1–§3.

## 8. Test PT-L: the one-loop regeneration of θ̄ in the Hermitian form (16 Nov, later; frozen protocol, unrefereed)

*Author: "Loop correction first". Files: `PROTOCOL_PTL.txt` (frozen before the computation;
`working/FREEZE_WITNESS_PTL.txt`); `working/ptl_loop.py` and `ptl_loop_output.txt`. Grade: ESTIMATE, as the record's
θ̄ scoping is. It uses that scoping's trace identities and its two response factors.*

**Verdict: LOOP-TENSION in both orderings. The tree-level zero of §7 does not survive one loop.**
*[The word stands; the numbers in this section are too large by one to two orders (§11.2 item 3): medians 0.06 and
0.05, not 1.4 and 0.2.]*

| | Normal ordering (40 fits) | Inverted ordering (40 fits) |
|---|---|---|
| \|c₁₂(m_R)\|, median | 10⁻³ to 10⁻² | about 10⁻³ |
| \|c₈₇(m_R)\|, median | 3 × 10⁻⁵ to 7 × 10⁻⁴ | 5 × 10⁻⁵ to 10⁻⁴ |
| \|Im Tr(f†f Y Ỹ)\|, median | 3 × 10⁻⁴ to 8 × 10⁻³ | 6 × 10⁻⁴ to 10⁻³ |
| θ̄ estimate, median | 1.4 | 0.2 |
| θ̄ estimate, smallest over the fits | 3 × 10⁻³ | 2 × 10⁻² |

(Completion with the largest bidoublet VEV, hence the smallest Yukawa couplings; the other completion is larger by
about a factor of seven.)

- **The size.** The regenerated CP-odd couplings are 10⁻⁵ to 10⁻² at m_R. The record's scoping needs the combinations
  that feed θ̄ below 10⁻¹⁴ to 10⁻¹⁰, and the literature bounds it quotes on the trace are 3 × 10⁻¹¹ and 10⁻¹¹. The miss
  is seven orders of magnitude or more before any response factor. With the record's responses the estimate of θ̄
  is of order 0.1 to 1, which means "order one": the leading-log formula is outside its range there.
- **Why it is larger than at the record's benchmark** (10⁻⁵ to 10⁻⁴) [C, I]. The fits of §7 were not asked to keep the
  matrices nearly commuting. Their largest Dirac Yukawa is 0.7 to 4, the Majorana Yukawa reaches the engine's limit
  1.59 in three of the four jobs, and the normalised invariant Tr(F²[H, G′]) is 0.005 to 0.6. In the inverted fits the
  largest Dirac Yukawa, 4.1, is above √(4π): those points are outside perturbation theory in this completion.
- **The structure** [C]. With f real symmetric and the Dirac matrices of the Hermitian form, every trace reduces to
  one invariant: Im Tr(F²(H + iaG′)(F + ibG′)) = (b/2) Tr(F²[H, G′]) (checked to 10⁻¹¹ on 2000 random cases). The
  element with two (15,2,2) matrices, c₉₂, vanishes identically. So the regeneration is zero exactly when
  Tr(F²[H, G′]) = 0, one real condition that no symmetry of the form imposes.
- **So** [I]. The Hermitian form is not safer than the record's benchmark at one loop. It is the "leptonic CP problem"
  of parity models that the θ̄ scoping already identified, in a form where the couplings are larger. Making the angle
  small would need Tr(F²[H, G′]) tuned to about 10⁻⁸ of its natural size at this order, and again at the next.
- **Not included:** the shift of the vacuum phase from π/2; finite threshold parts; two loops; running of the Yukawa
  matrices over the 3.5 e-folds; a search for fits with small Tr(F²[H, G′]). The response factors are the benchmark's
  and were not recomputed for these VEVs.

**For §7's reading.** "θ̄ vanishes at tree level for a structural reason" stands as a tree-level statement. It is not
a reduction of the ledger: θ̄ stays a declared input, in the form of one invariant tuned at each order. The
publishable content, if any, is the no-go and its exception as a remark, subject to the literature check.

**One thing that could still be asked** [I]: whether a PT-H fit exists with Tr(F²[H, G′]) = 0 imposed exactly (18
parameters for 18 observables). A pass would be a tuned point, not an explanation, and would say nothing about two
loops.

## 9. Test PT-A: can the Hermitian form be made safe at one loop, and does it then fit? (16 Nov; frozen, unrefereed)

*Author, after §8: "the fact it fits perfectly at tree level is important - we shouldnt give up this result so
easily." Files: `PROTOCOL_PTA.txt` (frozen before the fits; `working/FREEZE_WITNESS_PTA.txt`); `working/pta_run.py`,
`pta_jobs.jsonl`, `pta_run_run1_output.txt`. Loop terms recomputed at the fits with §8's formulas.*

**PT-A, the aligned form (H and F diagonal together; 16 parameters for 18 observables): FAILS in both orderings.**
*[WITHDRAWN, §11.2 item 1: this covers the (+,+,+) sign class of H only; in (+,+,−) the referee found an ACCEPTABLE
fit in normal ordering. The "converged", "does not fit the data" and "fails the data" lines below are withdrawn with
it, and so is the leptonic-phase objection to the tuned solution (§11.2 item 2).]*

| Ordering | Seed | χ² | Largest pulls |
|---|---|---|---|
| NO | 9301 | 49.46 | t −4.0, sin²θ₁₂ −3.6, CKM s₁₂ +2.2, sin²θ₂₃ +1.8 |
| NO | 9302 | 49.46 | the same minimum |
| IO | 9401 | 948 | CKM phase −23, d −12 |
| IO | 9402 | 311 (capped) | s −11, τ −10, b +7 |

- In normal ordering both seeds reach the same minimum, so that search has converged: the aligned form misses by
  χ² = 49 for two degrees of freedom.
- At every aligned point the invariant Tr(F²[H, G′]) and the six regeneration coefficients vanish identically, as
  they must. So the structural route to one-loop safety exists and does not fit the data.

**PT-Z, the tuned form (Tr(F²[H, G′]) = 0 imposed exactly; 18 parameters): one seed fits, one does not.**

| Seed | χ² | Label | At the best fit |
|---|---|---|---|
| 9501 | 7 × 10⁻²⁵ | GOOD | all Yukawa couplings ≤ 0.39, Majorana 0.23; regeneration coefficients 10⁻²² |
| 9502 | 33.1 | POOR | a different basin, with a Dirac Yukawa at √(4π) |

- The fit of seed 9501 is perturbative and has no leading-log regeneration. Its twenty lowest fits cluster: lightest
  neutrino mass 3.8 × 10⁻³ eV, m_ββ 3.9 × 10⁻⁴ eV, leptonic Dirac phase 62° (one at 52°), heavy masses 1.1 × 10¹¹,
  1.1 × 10¹² and 2.8 × 10¹³ GeV. With as many parameters as observables the solution is isolated, as expected.
- **The leptonic phase is a problem for it** [C, from the engine's own table]. The fit does not use the leptonic Dirac
  phase. NuFIT 6.0's 3σ range for normal ordering with SK, as stored in Test Y's runner, is 124° to 364°. 62° is
  outside it. So the one tuned point found is disfavoured by data the fit did not see.
- Only one of two seeds found it; whether other tuned solutions exist was not established.

**Reading** [I].
- The author's point is right in one respect: §8 closed the question without asking whether the regeneration could be
  switched off inside the Hermitian form. It can, in two ways.
- The way that would have been an explanation, commuting symmetric matrices, fails the data with the search
  converged in normal ordering.
- The way that is a tuning has a perturbative solution with no one-loop regeneration at leading log. It is one
  condition on the Yukawa matrices that nothing protects, it would be disturbed again at the next order, and the
  solution found predicts a leptonic phase outside the 3σ range.
- So the tree-level result stands as stated in §7, the one-loop result of §8 stands for generic fits, and no version
  found is both safe and unforced. θ̄ stays a declared input.

**What is still unexamined.**
1. Whether the tuned form has other solutions, with a leptonic phase inside the allowed range (more seeds; cheap).
2. The size of the next order at the tuned point: the antisymmetric coupling misaligns H and F at one loop.
3. The literature check of §7.

## 10. The three follow-ups of §9 (16 Nov, evening; unrefereed)

*Author: "lets do this now". Files: `PROTOCOL_PTZ.txt` (frozen; `working/FREEZE_WITNESS_PTZ.txt`), `working/ptz_run.py`,
`ptz_jobs.jsonl`, `ptz_solutions_output.txt`; `working/ptz_nextorder.py` and output; `working/LITERATURE.txt`.*

### 10.1 Other tuned solutions (Test PT-Z2, frozen): ALLOWED-SOLUTION-FOUND in both orderings

Ten more seeds of the tuned Hermitian form (Tr(F²[H, G′]) = 0 exactly; 18 parameters). All ten end GOOD or ACCEPTABLE.

| | Distinct solutions listed | ALLOWED |
|---|---|---|
| Normal ordering, eight seeds | 32 | 18 |
| Inverted ordering, two seeds | 4 | 1 |

ALLOWED means: leptonic phase inside NuFIT's 3σ range, lightest mass under the record's cosmological bound, a VEV
completion with every Yukawa coupling at most √(4π), and the invariant zero to rounding (it is, at every solution:
10⁻¹⁶ or below).

- **So the phase problem of §9 belonged to one solution, not to the form.** The 62° solution was found again (seed
  9505); the allowed normal-ordering solutions have phases from 135° to 360°.
- **The tuned form is not predictive** [C, indication]. Over the allowed normal-ordering solutions the lightest mass
  runs from 1.9 × 10⁻³ to 2.0 × 10⁻² eV, m_ββ from 5 × 10⁻⁶ to 1.8 × 10⁻² eV, and the leptonic phase over most of its
  allowed range. Several have a lightest heavy neutrino at 10⁵ to 10⁷ GeV. With as many parameters as observables one
  expects isolated solutions; there are many of them.
- Not all solutions are equally good fits: χ² runs from 10⁻²⁴ to 5. The exact ones that are ALLOWED are from seeds 9506
  (351°), 9508 (325°) and 9509 (303° and 232°).

### 10.2 The next order at the tuned point (order-of-magnitude estimate, no frozen word)

At the best fit of §9's tuned solution (all Yukawa couplings ≤ 0.39), each matrix was shifted by
(ln(Λ_b/m_R)/16π²) times the cubic terms of the general one-loop Yukawa beta function, with random weights of order
one in place of the group-theory factors (4000 draws), and the regeneration recomputed.

| | Regenerated couplings | θ̄ estimate |
|---|---|---|
| The same matrices untuned (sign of G′₀₁ flipped) | 6 × 10⁻⁷ to 1.4 × 10⁻⁶ | 2 × 10⁻³ |
| Tuned, leading log | 10⁻²² | 0 |
| Tuned, after the next-order shift | \|c₁₂\| 2 × 10⁻¹⁰, \|c₈₇\| 8 × 10⁻¹¹ (medians) | 1.2 to 4.6 × 10⁻⁷, median 3 × 10⁻⁷ |
| Bound | | 10⁻¹⁰ |

- The tuning gains about four orders of magnitude, and the next order leaves θ̄ about three orders above the bound.
- For comparison the aligned point of §9, which does not fit, gives 5 × 10⁻² at the next order: its couplings are large.
- Limits: random weights, not the model's beta function; the benchmark's response factors; one solution. Good to an
  order of magnitude at best.

### 10.3 Literature (one agent, web search; `working/LITERATURE.txt`)

Each reference there is marked by how it was read. "Full text" means through a summarising fetch tool; equations and
numbers need checking against the PDFs before citation. No citation-tree or INSPIRE search was done.

| Claim | Assessment | Nearest prior work |
|---|---|---|
| A. The Hermitian form: θ̄ = 0 at tree level, CKM phase free | KNOWN, in supersymmetric SO(10) | Grimus–Kühböck, EPJC 51 (2007) 721, hep-ph/0612132: real couplings, real 10 and 126 VEVs, imaginary 120 VEVs, spontaneous CP. Mohapatra–Severson 1805.05776 and Mimura–Mohapatra–Severson 1903.07506: arg det(M_u M_d) = 0 at tree level, attributed to parity. Dutta–Mimura–Mohapatra hep-ph/0406262. |
| B. The no-go for one symmetry type and the π/2 exception | ingredients KNOWN; the statement NOT FOUND | Parity gives Hermitian couplings and θ̄ = 0 for real VEVs: standard since 1978. The evenness of det(S + tA) is elementary. |
| C. A 19-parameter fit without supersymmetry, type I and II | KNOWN IN SUBSTANCE; this version NOT FOUND | Grimus–Kühböck fit the Hermitian form with 18 parameters, type I, supersymmetric inputs. Non-supersymmetric fits with a 120: Babu–Bajc–Saad 1612.04329 (complex couplings); Babu–Fong–Saad 2508.14969 (CP-invariant couplings, a CP-odd 54, 19 parameters). |
| D. One-loop regeneration and its reduction to one invariant | mechanism KNOWN; the reduction NOT FOUND | Kuchimanchi 1408.6382; Senjanović–Tello 2004.04036. No paper found applying it to a 126 or (15,2,2) Higgs sector. |

Two flags from the agent, neither followed up:
- Mohapatra–Severson remark that the solution does not seem to work without supersymmetry. Their reason was not read.
- A search snippet attributes to Maiezza–Nemevšek the statement that there is no one-loop contribution of this kind
  when α₂ is real at tree level, against Kuchimanchi. Not opened.

### 10.4 Where the strong-CP result stands after §7–§10 [I]

*[SUPERSEDED by §11.3: the "Structural cure" line is withdrawn and the loop figures are one to two orders too large.]*

- **Tree level:** parity and CP at the start, with the vacuum at the symmetric phase point, give Hermitian mass
  matrices and θ̄ = 0. Known in the supersymmetric literature. It fits the data here without supersymmetry (§7).
- **One loop:** generic fits regenerate θ̄ at order 0.1 to 1 (§8). The regeneration is controlled by one invariant.
- **Structural cure:** commuting symmetric matrices. Fails the data (§9).
- **Tuned cure:** the invariant set to zero. Many perturbative solutions exist that are allowed by the neutrino data
  (§10.1); they predict nothing; and the next order brings θ̄ back at about 3 × 10⁻⁷ (§10.2).
- **So θ̄ stays a declared input.** In this form "declared" means: one invariant of the Yukawa matrices tuned to about
  10⁻⁷ of its natural size, order by order.
- **What could be written up:** a paragraph for BIG's strong-CP discussion and a row in S7's screens, not a paper.
  The possibly new items are small (the single-invariant form of the regeneration in this Higgs sector; the failure of
  the commuting form; the next-order size), and the literature search was not thorough enough to call them new.

### 10.5 Before any of this is cited

1. A referee read of §1–§10.
2. Read Mohapatra–Severson's reason for "not without supersymmetry", and the Maiezza–Nemevšek statement.
3. An INSPIRE citation search on hep-ph/0612132 and 1408.6382.
4. The real one-loop Yukawa beta function for this content, in place of §10.2's random weights.


## 11. Referee read and corrections (16 Nov, night)

*One independent referee, own code: `working/REFEREE.txt`, `working/referee/`. Verdict: MAJOR REVISION. Dispositions:
`DISPOSITIONS.txt`, which takes precedence over §0–§10. The referee's new numbers below are single-source and
unrefereed; I checked its output files, not its fits.*

### 11.1 What stands

- Every stored χ² reproduces; all hashes match; parameter counts 19, 16, 18 are right; the frozen words are used.
- §1 PT-M, §2 PT-CP, §3: stand. PT-M's scope is "the declared form with the record's scale windows".
- §7 algebra: stands, and the exception is exact (det(S + zA) = det S + z²q). One more coupling-independent case,
  arg r = π/3, changes nothing. The potential was not examined: the symmetric phase point is a stationary point by
  symmetry, no more.
- §8 structure: stands. Every trace is a multiple of Tr(F²[H, G′]), for any completion; c₉₂ = 0. LOOP-TENSION stands.

### 11.2 What is withdrawn or corrected

1. **The aligned form does not "fail the data" (§9, §10.4). Withdrawn.**
   - The engine takes the entries of H positive. With H, F real and G imaginary the signature of H, (+,+,+) or
     (+,+,−), is physical. PT-H, PT-A, PT-Z, PT-Z2 and PT-CP searched (+,+,+) only. My error.
   - In (+,+,−) the referee found a fit of the aligned form in normal ordering:

     | | |
     |---|---|
     | χ², record's scale windows | 5.93 (largest pull 1.58): ACCEPTABLE |
     | χ², windows released | 5.49 |
     | Parameters / observables | 16 / 18 |
     | Largest Yukawa couplings | 0.38 (Dirac), 0.28 (Majorana) |
     | θ̄ at tree level; leading-log regeneration | 0; identically 0 |
     | Leptonic phase; lightest mass; m_ββ | 344°; 3.6 × 10⁻³ eV; 4.8 × 10⁻⁴ eV |
     | Heavy neutrino masses | 1.1 × 10¹¹, 2.8 × 10¹², 3.4 × 10¹³ GeV |

   - Limits: one basin, found by one seed of four; p ≈ 0.05; not under a frozen protocol; unrefereed. With NuFIT 6.1's
     smaller error on sin²θ₁₂ the point would sit near the χ² = 9 line. Inverted ordering stays POOR.
   - The (+,+,+) minimum, χ² 49.46, is real but sits on two of the record's scale windows; released, it is 19.2.
   - By `PROTOCOL_PTA.txt`'s own words a perturbative PT-A fit is "a result worth a referee, a literature check and a
     two-loop estimate". It needs a frozen rerun first (Test PT-A2, owed).
2. **The leptonic phase is not a problem for any solution (§9, §10.1). Withdrawn.** Reversing the signs of t_e and
   t_D conjugates the lepton sector alone, so each solution has a partner at 360° − δ. In normal ordering the allowed
   range and its mirror cover the circle. Up to the mirror the tuned form has six isolated exact solutions in ten
   seeds, in one sign class.
3. **The loop numbers were too large (§8, §10.2). Corrected.** My conversion from mass matrices to Yukawa matrices was
   not a point of the one-bidoublet model whose identities I used. Corrected by the referee (`referee/ref3_output.txt`);
   `ptl_loop.py` and `ptz_nextorder.py` are superseded for the numbers and kept as run.

   | θ̄ estimate | §8 / §10.2 | Corrected |
   |---|---|---|
   | Generic fits, normal ordering, median | 1.4 | 0.06 |
   | Generic fits, inverted ordering, median | 0.2 | 0.05 |
   | Tuned point, untuned comparison | 1.9 × 10⁻³ | 5.8 × 10⁻⁵ |
   | Tuned point, after the shift | 2.9 × 10⁻⁷ | 5.8 × 10⁻⁹ |
   | Aligned (+,+,−) point, after the shift | | 2 × 10⁻¹⁰ |
   | Bound | 10⁻¹⁰ | 10⁻¹⁰ |

   All of these use the benchmark's response factors, which were not computed for these vacuum values. Order of
   magnitude at best.
4. **"Next order" was the wrong name (§10.2).** The quantity is the second-order leading logarithm of the same
   one-loop running. It can be absorbed by re-tuning and is overcounted by about 2. Quote 10⁻⁹ to 10⁻⁷ for the tuned
   point. True two-loop terms and thresholds have not been estimated.
5. **Literature (§10.3).** Mimura–Mohapatra–Severson protect the zero at one and two loops by supersymmetry plus an
   extra discrete symmetry. Mohapatra–Severson give no reason for "not without supersymmetry". Maiezza–Nemevšek did
   not compute the term; that is not a dissent. All read through a summarising tool; nothing is quotable.
6. Smaller corrections (ranges, wording, "frozen before the run") are in `DISPOSITIONS.txt`, S1–S13.

### 11.3 Where the strong-CP question stands now [I]

- **Tree level:** as §10.4. Known in the supersymmetric literature.
- **One loop, generic fits:** θ̄ of order 0.05. Too large by eight or nine orders.
- **Aligned form (H and F commute):** no leading-log regeneration, fewer parameters than observables, and an
  unrefereed ACCEPTABLE fit in normal ordering. **Open.** Nothing protects [H, F] = 0 that anyone has identified, so
  even a confirmed fit is a declared alignment until a symmetry is found for it.
- **Tuned form:** exact solutions exist; one condition that nothing protects.
- **θ̄ stays a declared input in the record.** The unforced route is no longer closed.

### 11.4 Owed

1. Test PT-A2: the aligned form in both sign classes, frozen protocol, more seeds, primary budget, with and without
   the scale windows, NuFIT 6.0 and 6.1; then a referee.
2. The (+,+,−) class for PT-H, PT-Z and PT-CP.
3. If PT-A2 passes: what symmetry could make H and F commute; the second-order leading log and two-loop size at the
   aligned point with response factors computed there; an INSPIRE search and the PDFs.


## 12. Test PT-A2: the aligned form in every discrete class (17 Nov; refereed once, MAJOR REVISION of the reading)

> **Refereed 17 Nov (`working/REFEREE_PTA2.txt`); `DISPOSITIONS_PTA2.txt` takes precedence over this section.**
> The frozen result (12.1) stands. WITHDRAWN: "sII = +1 does not help" / "sII = −1 only" (the same solution exists
> with sII = +1, χ² 6.67); "(+++, −1) is searched out"; "isolated" and the P2 basin-width reading (a second minimum
> at 6.42 lies 1.3 % away). CORRECTED: degrees of freedom are 3 under the record windows (p = 0.115 and 0.051), and
> the point sits on the lower edge of the v_t band, which this section failed to say. Hit rate: 0 of 13 fresh seeds.

Protocol `PROTOCOL_PTA2.txt` (frozen; witness `working/FREEZE_WITNESS_PTA2.txt`). Scripts `working/pta2_models.py`,
`pta2_run.py`, `pta2_analyse.py`; outputs `pta2_run_run1_output.txt`, `pta2_analyse_output.txt`, `pta2_jobs.jsonl`.
Post-hoc work, outside the protocol: `pta2_posthoc.py`, `pta2_posthoc_output.txt`, `pta2_posthoc.jsonl`.

### 12.1 The frozen result

Four classes (signature of H, sign sII of the type-II term). Record windows, NuFIT 6.0. Best χ² after stage 2:

| class | normal ordering (two hops) | inverted ordering |
|---|---|---|
| (+++, −1) | 49.46 / 49.46 | 242.1 |
| (++−, −1) | 25.85 / 30.67 | 274.1 |
| (+++, +1) | 41.19 / 41.19 | 344.0 |
| (++−, +1) | 53.08 / 85.92 | 90.3 |

Stage-1 seeds in (++−, −1), normal ordering: 30.67, 248.79, 25.85, 82.11. No hop moved its starting point.

**Words, as frozen: normal ordering PT-A2 FAILS; inverted ordering PT-A2 FAILS.** Stage 3 did not run (no class
reached ACCEPTABLE). By the protocol's own sentence, "the referee's point is not confirmed under a frozen search".

### 12.2 What the word does and does not say

The word describes the search. It does not say the form has no fit, because the referee's point
(`working/referee/ref8_polish_jobs.jsonl`, first record) evaluated in my model, class (++−, −1), gives χ² 5.92836,
ACCEPTABLE, max pull 1.58. This was checked before the freeze and the protocol says so ("NOT blind"). The frozen
search, 4 seeds × 800 starts plus two hops, did not reach it. The same coordinates with sII = +1 give χ² 863.7.

Facts that do not depend on that point:
- Inverted ordering fails in every class (best 90.3).
- sII = +1 does not help in normal ordering (best 41.2).
- (+++, −1) reproduces PT-A's 49.46 on all four seeds: that class is searched out and fails.

### 12.3 POST HOC: direct tests of the point (not in the protocol; no word attaches)

All in class (++−, −1), normal ordering.

P1, basin hopping started at the point (6 rounds; no round moved it):

| | χ² | label | max pull | largest pulls |
|---|---|---|---|---|
| record windows, NuFIT 6.0 | 5.928 | ACCEPTABLE | 1.58 | s +1.58, s12sq +1.38, d −1.10 |
| scales free, NuFIT 6.0 | 5.491 | ACCEPTABLE | 1.36 | s +1.36, d −1.34, s12sq +1.16 |
| record windows, θ12 = 0.3088 ± 0.0067 | 7.782 | ACCEPTABLE | 1.91 | s +1.91, s12sq +1.34, d −1.01 |
| scales free, same θ12 | 6.630 | ACCEPTABLE | 1.54 | s +1.54, d −1.35, s12sq +1.05 |

δ_PMNS 344–345° (or 15–16° by the lepton mirror); lightest mass 3.5–3.6 meV. The θ12 datum is the partial NuFIT 6.1
update of the protocol (secondary source; every other datum at 6.0).

P2, basin width: 100 restarts at each perturbation scale, counting those that end within 0.5 of 5.928:
scale 0.05: 21; 0.2: 6; 0.5: 5; 1.0: 1. None of the 400 ended lower.

P3, hit rate of the global search (400 starts, then a hop): the referee's seed 9301 reaches 22.06 and the hop takes
it to 5.9284. Six new seeds 9801–9806 end at 199.5, 70.3, 216.3, 82.1, 211.0, 206.5. With the four frozen seeds
(800 starts each): the point is reached from 1 seed in 11, and that one is the seed it was first found with.

### 12.4 Reading

1. The point is a true local minimum of the aligned form, reproduced by two independent codes, and nothing lower has
   been found in about 8,000 global starts and 400 local restarts. It is not a numerical accident.
2. Its basin is narrow: a 5 % perturbation leaves it four times in five. That is why the frozen search missed it, and
   it means the searches cannot claim to have found every such minimum. "Best found 25.9" is an upper bound on what
   the search reaches, not a statement about the form.
3. It holds under the two checks the protocol would have applied in stage 3: released scales (5.49) and the tighter
   solar angle (7.78, still under the line at 9; the referee guessed "near the line", which is right).
4. Counting: 16 parameters, 18 observables, so two degrees of freedom. χ² 5.93 on two is p ≈ 0.05; 7.78 is p ≈ 0.02.
   The labels of Test Y do not use degrees of freedom, so ACCEPTABLE here means "no pull above 3 and χ² ≤ 9", not a
   comfortable fit. The pulls are spread (strange mass, solar angle, down mass), none above 2.
5. In the author's frozen sense of "survives" (FITS + REPRODUCED + ACCEPTABLE under the θ12 update) the answer by
   the protocol is no, since FITS was not reached. In substance: the fit exists, is isolated and hard to find, is
   marginal on two degrees of freedom, and passes the two robustness checks. Status: **an indication, not a result.**

### 12.5 What this changes

- Section 11.3 ("aligned form OPEN") stays OPEN, with this content: one known acceptable point in one class of four,
  normal ordering only, sII = −1 only.
- θ̄ stays a declared input. Even granted the fit, nothing known enforces [H, F] = 0, so the alignment is a declared
  condition and the count does not drop (as the protocol said in advance).
- Predictions at the point, if it were taken seriously: normal ordering; lightest mass ≈ 3.6 meV; δ_PMNS ≈ 344° or 16°.

### 12.6 Owed

A referee read of this section with independent code (launched 17 Nov). Then, only if it stands: a search designed for
narrow basins (the frozen global search is the wrong tool); the second-order log and two-loop θ̄ at the point; a
reason for [H, F] = 0; the official NuFIT 6.1 table; the (++−) and sII classes for PT-H, PT-Z, PT-CP (section 11.4).


## 13. Test PT-A3: a search with shown power (17 Nov; refereed once, MAJOR REVISION of the reading)

> **Refereed 17 Nov (`working/REFEREE_PTA3.txt`); `DISPOSITIONS_PTA3.txt` takes precedence over this section.**
> The frozen words (13.2) stand. WITHDRAWN: "one fit" (with the scale windows released, (+++, −1) fits at χ² 2.20,
> better than the known solution; the 36.86 point sat on the upper v_t edge, unsaid here); "nothing below 240" in
> inverted ordering (PT-A2 has 90.25; no power shown there); the 5 % miss probability (about 29 % in the calibration
> class); the NuFIT remark (15° is outside the 3σ range, 345° inside). 13.3 item 4 was an analysis slip of mine.

Protocol `PROTOCOL_PTA3.txt` (frozen; witness `working/FREEZE_WITNESS_PTA3.txt`). Scripts `working/pta3_run.py`,
`pta3_analyse.py` (with `pta2_analyse_lib.py`, the `detail` routine of PT-A2 copied verbatim); outputs
`pta3_run_run1_output.txt`, `pta3_analyse_output.txt`, `pta3_stageA.jsonl`, `pta3_stageB.jsonl`, `pta3_stageC.jsonl`.
Read with `DISPOSITIONS_PTA2.txt`.

### 13.1 Design

The 13 charged observables depend on 13 of the 16 parameters and not on the class or the ordering. Stage A solves
that sector alone (neutrino errors × 10⁶) from 8,000 starts per signature of H, all signs of F, G′, s, t sampled.
Stage B starts 12 neutrino scans (t_D, v126, v_t) from every charged solution, for each of the four classes and both
orderings, with the full data. Stage C polishes the best 20 and hops from the best. Not blind: the known solution in
(++−, −1), normal ordering, is the calibration, with its word fixed in advance.

### 13.2 Result

Stage A: (+++) 990 admissible end points with charged χ² ≤ 9 (259 exact), 665 distinct; (++−) 1011 (136 exact),
759 distinct. The cap of 1500 was not reached.

| class | normal ordering | inverted ordering |
|---|---|---|
| (+++, −1) | 36.86 POOR — NOT FOUND | 242.1 POOR — NOT FOUND |
| (++−, −1) | **5.928 ACCEPTABLE — FITS** | 274.0 POOR — NOT FOUND |
| (+++, +1) | 41.19 POOR — NOT FOUND | 634.0 POOR — NOT FOUND |
| (++−, +1) | **6.668 ACCEPTABLE — FITS** | 378.5 POOR — NOT FOUND |

**Calibration: CALIBRATED.** The search, started from nothing, reaches χ² 5.9284 with lightest mass 3.618 meV in
(++−, −1), normal ordering.

The two FITS are the known solution (DISPOSITIONS_PTA2.txt): the same H, F, r, s, t_u to a few per cent; lightest
mass 3.62 / 3.58 meV; δ_PMNS 15.6° / 15.2° or the mirror; v_t on the lower band edge in both; 15 active coordinates,
Jacobian rank 15, so three degrees of freedom; largest Yukawa coupling 0.37. Stage B found exactly one distinct end
point with χ² ≤ 9 in each of the two classes and none anywhere else. The polished lists show the neighbours already
known (6.417, 12.06 for sII = −1) and one more for sII = +1 (7.381, not examined).

### 13.3 Reading, with the limits

1. As far as a search with demonstrated power can tell, the aligned form has one fit: normal ordering, signature
   (++−), either sign of the type-II term. This replaces "one known point, nothing else shown" of the PT-A2
   dispositions.
2. (+++): best 36.86 (sII = −1) and 41.19 (sII = +1) from about 8,000 scans on 665 charged solutions each; no end
   point below 30. PT-A2 had 49.46 and 41.19. Inverted ordering: nothing below 240 in any class.
3. How much power: the known solution was hit by 3 of 9,108 stage-B starts in each (++−) class. So a solution of the
   same kind elsewhere would be expected a few times and missed with a probability of order 5 % (Poisson, mean 3);
   a solution with a narrower basin, or one far from every exact charged solution, could be missed more easily.
   NOT FOUND is a search result, not a proof.
4. Not understood: the nearest kept stage-A solution to the known point's own charged solution is 0.43 away in the
   engine's coordinates, more than the rounding of 0.05, yet the scan reaches the known point. Either the exact
   charged solutions are not isolated (a soft direction) or a neighbouring solution feeds the same basin. If the
   former, "discrete set" in the protocol's design idea is wrong and the enumeration is a sampling. Put to the referee.
5. Unchanged: three degrees of freedom, p ≈ 0.12 (0.05 with the partial θ12 update); the fit is pressed against the
   lower edge of the v_t band; nothing enforces [H, F] = 0, so θ̄ stays a declared input.

### 13.4 Status

Aligned Hermitian form: one solution, found twice by independent codes and now by a frozen search from scratch.
In the sense the author asked ("see if it survives"): it survives a search with power and the robustness checks of
PT-A2 (free scales, partial θ12 update), at a marginal goodness of fit and on a window edge. If taken as a
description of nature it gives normal ordering, lightest mass 3.6 meV, δ_PMNS near 15° or 345° (NuFIT's preferred
region for normal ordering does not single out either). It lowers no input count.
