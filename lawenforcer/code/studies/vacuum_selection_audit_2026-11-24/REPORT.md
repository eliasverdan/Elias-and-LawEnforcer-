# Independent assessment of "Gauge loops select the Standard-Model direction of a Pati–Salam triplet vacuum from a shape-blind start"

24 November 2026. Subject: `vacuum_selection_note_2026-11-07/vacuum_selection.tex` (the attached PDF is this file's
build of 7 November). Folder of this audit: `spectral_route_2026-09/notes/vacuum_selection_audit_2026-11-24/`.

Labels used below: **THEOREM** (proved by hand, steps checked numerically), **NUMERICAL** (computed, not proved),
**RECORD** (taken from the project record's refereed notes; not re-derived here), **ESTIMATE**, **CONJECTURE**,
**SPECULATIVE**.

## 0. Bottom line

1. **The central claim survives, and its one unproved step is now proved.** The Standard-Model orbit is the unique
   maximiser of tr M_V⁴ on the (10,1,3) for every coupling ratio 0 < g_R²/g_4² < 6, which covers the physical value
   0.91. The proof is short (`PROOF_trM4_maximum.md`). A separate referee instance with its own code found it
   sound, with no must-fix item. It extends to the whole 128-field content of the model.
2. **With an exact norm-only start the selection is robust; what is delicate is the start.** Which orbit inside
   the triplet is chosen is group theory and is insensitive to the strongly coupled scalar sector. With an exact
   start no competitor is close: the nearest is the parity-symmetric direction Δ_R = Δ_L, which D5 leads by 29 % of
   the gauge-driven drop, and the bidoublet is far behind. The selection fails for Majorana couplings above about
   0.95 (three equal families), and at the three smallest values of λ_N on the note's grid "first flat" is not
   "deepest" (Section 2.3).
3. **The one-loop computation is reproducible.** A from-scratch reimplementation that never saw the repository
   reproduced the count of 37 invariants, the selection at 11 of 11 test points, and the note's M_WR to four
   digits. It also found where the selection breaks (Sections 2.2 and 2.4).
4. **The result is conditional on a boundary condition that nothing explains and that is not stable.** The
   norm-only start is a repulsive ray of the scalar flow. Direction-dependent quartics at the start must stay
   below about 0.02–0.10 in absolute size, which is 3.5–9 % of the norm coupling at λ_N = 1, the only corner where
   the breaking scale comes out near m_R, and about 60 % at λ_N = 0.1. It comes with a second tuned condition (no
   scalar masses, a few parts in 10⁴). The record has searched for an origin at length and found none.
5. **It is not a general principle that selects the observed gauge structure.** The rule "gauge loops pick the
   orbit that maximises tr M_V⁴" is general, but its outcome depends on the representation. A census of 134
   representations (Section 3.1) finds the highest-weight orbit winning provably in 37, numerically in 45 and
   losing in 52. It gives the Standard-Model group for the Majorana triplet of Pati–Salam; it gives SU(4)×U(1)
   rather than the Standard Model for the adjoint of SU(5), and in SO(10) it fails for every commonly used Higgs
   field except the 126, where it holds numerically and is not proved.
6. **The most promising way to make it a broader contribution** is as a theorem about radiative vacuum alignment
   (Section 4), not as a derivation of the Standard-Model group.
7. **Second round, late on 24 November** (the four follow-up items):
   - *Two loops.* By the first-flat criterion the selection survives two-loop running of the gauge and quartic
     couplings at all 24 points tested (Yukawa couplings at one loop). The one sizeable two-loop effect opposes
     D5 by about 13 % but is a uniform rescaling of the gauge shape, and the claim that the scalar coupling
     enters only through the two one-loop shapes holds with exact coefficients (Section 2.4).
   - *Depth across the grid.* D5 is first flat at all 1134 points but is the deepest minimum found only at the
     648 with λ_N ≥ 0.03. At λ_N ≤ 0.01 its stationary point lies above Λ and is a saddle, and deeper minima
     exist. At the physically relevant corner (λ_N = 1, Λ = 10¹⁶ GeV) D5 is the deepest minimum found and all
     132 gradient flows end on it; M_WR carries about 15 % from the choice of scale, and the one-loop potential
     is marginal there (Section 2.3). Refereed.
   - *Referees (25 November).* The census, the depth comparison and the 126 reduction were each checked by a
     separate instance with its own code: all sound with corrections, no error in any number, corrections
     applied. The two-loop test was spot-checked.
   - *Census.* Done, with the rule above (Section 3.1).
   - *SO(10) 126.* Not proved. Reduced to a single matrix inequality with a new closed form, proved on a
     subspace and locally, and shown to be out of reach of the method that settles the easy cases
     (`SO10_126_reduction.md`).

On novelty: the method (loops fix the direction when the scalar sector is more symmetric than the gauge group;
the first flat surface reached under running is the vacuum) is established in the literature. The specific
result, the Casimir formula and the theorem were not found anywhere (Section 2.6).

## 1. What this audit did

| Piece | Method | Independence |
|---|---|---|
| tr M_V⁴ on the triplet | New closed form and proof; brute-force checks | Fresh code; no import from the record |
| Proof check | Separate referee instance with its own code | Read only the proof file |
| One-loop running and selection | Separate instance, from scratch | Forbidden to read the repository |
| Literature and novelty | Separate instance, web search, citations verified by fetching | Forbidden to read the repository |
| Other groups and multiplets | Generic maximiser of tr M_V⁴ for any representation | Fresh code |
| Boundary condition, control, Higgs, neutrinos | Read from the record's refereed notes | Not re-derived |

All instances are Claude models. This is an internal audit, not peer review.

The attached note is the 7 November version. The record has moved since: six corrections to it were proposed on
8 November and are still not applied (`gl_mechanisms_2026-11-06/VACUUM_NOTE_EDITS_PROPOSED.md`). They change the
note's statements on the light Higgs and on neutrinos, not the selection result. See Section 5.

## 2. Part A: audit of the existing result

### 2.1 The maximum of tr M_V⁴ (the note's Proposition)

**Finding: the gap is closed. THEOREM.** Write the triplet as three complex symmetric 4×4 matrices A_i, with
G_ik = tr A_i†A_k and ρ = Σ_i A_i A_i†. In the record's normalisation, at unit norm and with t = g_R²/g_4²,

tr M_V⁴(SM) − tr M_V⁴(H) ≥ 4 g_4⁴ [ (1 − t + t²/2)(1 − tr G²) + 2(1 − tr ρ²) + (t/2)(6 − t) ‖Σ_i A_i ⊗ A_i‖² ].

Each bracket is non-negative for 0 ≤ t ≤ 6, and all three vanish only on the Standard-Model orbit when 0 < t < 6.
The proof has three steps:

1. A closed form for tr M_V⁴ in four invariants. This is the record's Theorem A rewritten; it was re-derived
   independently and agrees with a brute-force sum over generators to 4×10⁻¹⁵.
2. A lemma: the sum of the 2×2-minor tensors of the A_i is bounded by the second elementary symmetric function of
   ρ. In Casimir language, the one piece of Sym²(10,3) whose coefficient exceeds the top one, (20′,1), satisfies
   p_(20′,1) ≤ ½ p_(20′,5) + ⅓ p_(45,3). The proof uses Cauchy–Binet and the fact that a decomposable 2-vector has
   overlap at most 1/√3 with the relevant six-dimensional subspace.
3. A rearrangement into the three non-negative terms above.

This is exactly what Phase 0 said was missing ("a proof for general H must use that H⊗H is decomposable; none was
found"). The lemma is where decomposability enters.

What the theorem adds beyond closing the gap:

- **Sharpness.** The value 6 is exact. Above it a real SU(2)_R direction, which keeps a U(1) inside SU(2)_R and
  breaks B − L completely, overtakes the null direction, which keeps hypercharge. The record's counterexample is
  reproduced: the difference is 2 g_R² (6 g_4² − g_R²).
- **Whole field space. THEOREM for the note's content, NUMERICAL with the (15,2,2).** The vector mass matrix is
  additive over irreducible fields, so tr M_V⁴ is a convex function of the norm fractions and its maximum on the
  full unit sphere lies in a single multiplet. On the bidoublet the maximum is 3 g_R⁴, below the triplet's
  15 g_4⁴ + 12 g_4² g_R² + 6 g_R⁴ for every coupling. So on all of Δ_R ⊕ Δ_L ⊕ Φ the maximisers are the
  Standard-Model orbit and its parity image. On the (15,2,2) the maximum found numerically is 0.44 of the
  triplet's value at the physical couplings (0.37 at t = 3, 0.39 at t = 5.9).
- **A quantitative gap**, which bounds how large a competing direction-dependent effect must be to overturn the
  choice of orbit.

**Referee read** (`working/referee_proof.txt`; scripts in `working/referee_proof/`). Verdict: sound. No must-fix,
three should-fix, six minor, all applied to the proof file. The referee re-derived every step by hand, checked the
closed form at 360 points, ran 194 starts per coupling at seven couplings (nothing above the Standard-Model value;
the excess above t = 6 equals (t/2)(t − 6) as predicted) and tested the bound up to t = 50. Three points worth
carrying into the note:

- The maximum is non-degenerate for 0 < t < 6: the Hessian on the sphere has exactly nine zero modes, the orbit
  directions, and fifty definite ones. This needed a separate second-order computation; it does not follow from
  the bound alone, as my first draft said.
- The extension to the full symmetric tensor Sym²(ℂ⁸), with the colour sextet, was re-derived independently of
  the record's Theorem B.
- The lemma is a corollary of a classical inequality (the triangle inequality plus the Marcus–Lopes
  superadditivity of elementary symmetric functions; citation from the referee's memory, to be checked). So the
  lemma is not new mathematics; its use here is.

Numerical evidence that the note already had (201 of about 204 starts) is consistent with the theorem. My own
multistart at the physical ratio returns the Standard-Model value from 30 of 30 starts.

### 2.2 The 37-coupling running

**Finding: reproduced from scratch. NUMERICAL.** A separate instance, forbidden to read the repository, rebuilt the
computation from the model's definition (`working/rg_report.txt`, code in `working/rg/`). The record already had
two implementations (the author's and a referee's); this is a third.

*Invariant count.* By Weyl integration of characters and, separately, by explicit enumeration of index
contractions with numerical rank:

| Symmetry imposed | Independent real quartics |
|---|---|
| Gauge group only | 43 |
| Gauge + U(1)_X (fermion number; both triplets charge 2) | **37** |
| Gauge + U(1)_X + parity | 21 |
| Gauge + U(1)_X + Peccei–Quinn + parity | 13 |

So "37" is right, and it means gauge-invariant and U(1)_X-neutral, with no parity imposed. The six dropped
invariants are the real and imaginary parts of the determinant-like Δ_R⁴, Δ_L⁴ and Δ_R²Δ_L². U(1)_X is an exact
symmetry of the stated Lagrangian, so they cannot be generated at any order: the 37-dimensional space is closed
(by argument, and numerically: projection residuals below 10⁻¹⁴). The note's phrase "all 37 independent quartic
invariants" is correct but hides two things. Six gauge-invariant quartics are excluded by a global symmetry that
the note never names. And the flow from a norm-only start stays in the 13-dimensional subspace that is also
parity-even and Peccei–Quinn-neutral, so only 13 couplings ever move.

*Engine.* The functional beta function was re-derived and agrees in form with the record's. It reproduces the
Standard-Model beta functions of the Higgs quartic and the top Yukawa to 10⁻¹⁰, the O(128) coefficient
2(n + 8) λ_N² exactly, and the gauge coefficients (14/3, −11/3, −11/3).

*Selection.* At 11 of 11 test points (Λ = 10¹⁶, 10¹⁷ and 2.4×10¹⁸ GeV; λ_N = 0.01, 0.1, 1; three Majorana
patterns) the first flat direction is the Standard-Model orbit or its parity image, reached from 78–98 % of 146
starts on the full 128-dimensional sphere. The Hessian there has no negative eigenvalue and exactly nine zero
modes, the Goldstone directions. B is positive at every point. The note's number is matched:
M_WR = 6.621×10¹³ GeV at (10¹⁶ GeV, λ_N = 1, three equal couplings 0.5681), against 6.62×10¹³.

*The competitor.* The only other local minimum found on the sphere at the flat scale is the bidoublet with
Φ proportional to a unitary matrix, clearly above zero at these points. This is the direction that the alignment
rule picks on the bidoublet alone (Section 3.5) and the face the record's tolerance test hits first.

*A caveat the reproduction raised.* Only the corner λ_N ≈ 1, Λ = 10¹⁶ GeV gives a breaking scale near m_R.
Elsewhere on the grid M_WR is ten to ten thousand times larger, so running the inputs "up from m_R" in the
unbroken theory is not self-consistent there. The direction selected does not depend on this; the scales do. The
note's "every point of a large grid" is therefore a statement about the direction only.

*Break tests.* Nothing broke the selection inside its stated range. The tests located where it does break.

- **Majorana coupling.** The selection fails above 0.94–0.96 for three equal families and 1.13–1.23 for one
  family, depending on the grid point. This agrees with the record's 0.952 and 1.253. The note's grid stops at
  0.57, a margin of 1.65 to 2.2 in the coupling. Just above the threshold the first flat direction is the
  parity-symmetric one, Δ_R = Δ_L, both of rank one along the same vector; at small λ_N it is a triplet of full
  rank.
- **Perturbed start.** With V₄(Λ) = λ_N N² + εP at Λ = 10¹⁶ GeV, the critical |ε|/λ_N and the direction that takes
  over:

  | Perturbation P | λ_N = 0.1 | λ_N = 1 | Takes over |
  |---|---|---|---|
  | A negative quartic of the triplet that vanishes on D5, Σ[tr(R_a R_b†)]² | 0.22 (upper bound) | 0.035 | colour rank one with real SU(2)_R part |
  | +Tr(H†H H†H), both triplets | 0.67 | 0.095 | Δ_R = Δ_L, rank one |
  | −(Tr Φ†Φ)² | 0.60 | 0.085 | pure bidoublet |
  | −N_R N_L | 0.93 | 0.19 | Δ_R = Δ_L, rank one |
  | −Tr Φ†Φ (N_R + N_L) | 1.9 | 1.9 | D5 becomes a saddle |

  In absolute terms the tolerance is nearly independent of λ_N: about 0.06–0.10 for the self-quartics and
  0.02–0.035 for the most dangerous triplet term. That is because the lead of D5 over its competitors is a fixed
  gauge-loop quantity. Relative to λ_N the start must be norm-only to about 60 % at λ_N = 0.1 and to 3.5–9 % at
  λ_N = 1. The 8.5 % for the bidoublet quartic agrees with the record's Test B1T (7–8 %). The search did not cover
  the worst direction in the full 13-dimensional space, nor parity-odd or Peccei–Quinn-charged perturbations.
- **Bidoublet first?** No, in 0 of 14 cases, including λ_N from 0.001 to 10 and a top Yukawa up to 1.3. With an
  exact norm-only start the bidoublet is never close: at λ_N ≥ 1 its quartic is still at +0.018 on the unit sphere
  when D5 reaches zero, and the ratio of crossing scales is 150–200. The nearest competitor is Δ_R = Δ_L, which D5
  leads by 29 % of the gauge-driven drop (by hand, 0.285).
- **Unphysical couplings.** The selection flips between g_R²/g_4² = 5.91 and 6.26, evaluated at the flat scale, to
  the direction of colour rank one with real SU(2)_R part. This is an independent numerical confirmation of the
  sharp bound 6 of the theorem.
- **Scale.** At Λ = 10¹⁶ GeV the ratio Λ/M_WR is 2.2, 7.9, 22, 52, 100 and 127 for λ_N = 0.01, 0.05, 0.1, 0.2, 0.5
  and 1, and it saturates near 130–170 for larger λ_N because the norm coupling itself runs as
  1/(1.72 ln(Λ/μ)). A norm-only start therefore cannot put the breaking scale more than about two orders of
  magnitude below Λ. This is not new: it reproduces the record (RECORD, Test GL-C: Λ/M_WR = 163–201 on the
  strong-coupling limit, and the scale window of Workstream 5). What it means for the note is that the grid
  points with Λ at 10¹⁷ GeV and above, including the Planck-scale ones, illustrate the direction only; their
  breaking scale is nowhere near m_R.
- **Zero quartics at the Planck scale.** The one-loop flow hits a pole near 1.5×10¹⁴ GeV, above m_R, so "the
  minimiser at m_R" is not defined there. The note's statement about "all 1296 points" needs this exception; the
  record had noticed the same thing (pole-crossing draft, 11 November).

*Not done by the reproduction:* the full product grid (39 points were sampled), any two-loop calculation, and a
global minimisation of the full one-loop potential over directions.

### 2.3 Does "flat first" establish the global vacuum?

Mostly yes at one loop, with three conditions that the note should state.

1. **Flat first is a proxy for deepest, and the proxy fails at small λ_N.** Along a direction n whose quartic
   crosses zero at μ*_n, the Gildener–Weinberg minimum has depth −½ B_n ⟨φ⟩_n⁴ with ⟨φ⟩_n ≈ μ*_n e^(−1/4). The first
   flat direction is the deepest unless a later one has B larger by more than (μ*_first/μ*_later)⁴. That needs the
   crossings to be separated by more than a fraction of an e-fold, which needs the start value of the quartic to
   be large compared with B. This was first seen on a library of 60 directions at one scale, and has now been
   computed across the whole grid with the renormalisation-group-improved one-loop potential
   (`working/depth_report.txt`; NUMERICAL; refereed on 25 November, `working/referee4.txt`: SOUND WITH
   CORRECTIONS, no must-fix, every recomputed number reproduced with independent loop functions; the wording
   below is the referee's). Results on the note's 1134 points:

   | Statement | Points where it holds |
   |---|---|
   | D5 is the first direction whose quartic reaches zero | 1134 of 1134 (library of 59 directions) |
   | D5 is the deepest minimum found below Λ, in every scale choice tried (μ = φ/2, φ, 2φ, and the choice that removes the loop term) | 324 (λ_N = 0.03, 0.1) |
   | The same, but only for scale choices μ ≤ φ/2 and at fixed order; larger choices have no controlled one-loop potential there | a further 324 (λ_N = 0.3, 1) |
   | D5 shown to be the vacuum at λ_N = 0.001, 0.003, 0.01 | 0 of 486 |

   - **λ_N ≤ 0.01 (486 points): the note's inference fails.** D5 has no Gildener–Weinberg minimum below Λ. Its
     radial stationary point lies at 1.1–1.7 Λ and is a saddle there, with 6 negative directions at λ_N = 0.01
     (a colour-breaking multiplet inside Δ_R) and many more at 0.001. Other minima of the one-loop potential are
     deeper: at 0.01 a colour-rank-one triplet with the SU(2)_R identity (unbroken SU(3)×SU(2)_L×SO(2), 11–32 %
     deeper for the scale choices checked by the referee, 70 % for μ = 2φ), with all its vector masses below Λ;
     at 0.001 a completely broken Δ_R = Δ_L vacuum, 5–11 times deeper.
     The referee showed that the saddle is not an artefact: it appears with exactly 6 negative modes in six
     versions of the potential, including two that never use a coupling above Λ and one with the scalar loop
     switched off. The mechanism is simple: with an isotropic quartic at Λ the direction dependence is
     2B(n) ln(μ/Λ), and D5 has the largest B, so it is lowest on the sphere below Λ and highest above; for
     λ_N ≤ 0.01 its stationary point sits on the wrong side.
     What can be said: that D5 is the vacuum is not established at these points; in the model continued to
     1.5 Λ (at 0.01) or 4–5 Λ (at 0.001) it is not the vacuum; if Λ is a cut-off above which the model is not
     trusted, nothing is known. The Gildener–Weinberg premise fails when λ_N/4 is below B ≈ 3.5×10⁻³.
   - **The boundary** lies at λ_N = 0.012–0.021 depending on the scale choice (about 4B = 0.014; 5–13 % above
     that at fixed order), the same for Λ = 10¹⁶ and 2.4×10¹⁸ GeV and for three Majorana patterns. The grid has
     no point between 0.01 and 0.03.
   - **λ_N = 1, Λ = 10¹⁶ GeV (the only corner with a self-consistent scale): D5 is the deepest minimum found.**
     It is a true local minimum in all 128 directions; every other stationary point found is a saddle with at
     most 1.3 % of D5's depth; 132 of 132 gradient-flow trajectories from random directions end on D5. Two
     caveats. First, the quartic flow blows up at 1.5 Λ, so the region between about 0.5 Λ and Λ is not under
     one-loop control in any scale choice, and a deeper point there can be neither excluded nor established.
     Second, the scale: M_WR is 6.6×10¹³ GeV at fixed order and 6.6–7.5×10¹³ for a factor two either side of
     the scale that removes the logarithms (μ ≈ 0.3 φ at this corner, not φ/2). For μ = φ it is 1.1×10¹⁴ and for
     μ ≥ 1.4 φ there is no minimum along D5. So the honest uncertainty is about 15 %, plus the statement that
     the one-loop potential is marginal at λ_N = 1; my earlier "factor 1.6" compared μ = φ with the log-free
     scale and overstated it.
   - Coverage: the library on all 1134 points. Of the 648 points with λ_N ≥ 0.03: global searches on the sphere
     at 8, full Hessians and descents at 7, gradient flow at 3, plus the referee's own descents at two (λ_N = 0.03
     and 0.1: 10 of 10 random starts end on D5 or its parity image at each; the same code at λ_N = 0.01 ends on
     D5 in 0 of 10). The rest relies on the observed independence of Λ and
     of the Majorana pattern. A search is not a proof. The 162 points with all quartics zero at Λ were not run;
     they are the λ_N → 0 limit.

   **The note's "first to become flat at all 1134 points" is true, and D5 is the deepest minimum found at the
   648 points with λ_N ≥ 0.03.** The claim should be restricted to λ_N ≥ 0.03.
   With the (15,2,2) the record finds a pure-bidoublet direction within 0.2–0.5 % of D5 at the lower edge of its
   window (RECORD, gauge-origin re-screen of 16 November); its "ORDER" criterion handles this, and the note does
   not mention it.
2. **Local stability is checked, global optimality is sampled.** The Hessian on the sphere is positive at every
   grid point (RECORD). The global search with 60 random starts was run on 24 of the 1296 points; a 195-start
   search by a referee at the meeting-point start found nothing lower (RECORD, Test MP). With the theorem of 2.1
   the gauge part no longer rests on sampling; the scalar-loop and Yukawa parts still do.
3. **The statement is about the classically scale-invariant theory.** With any tuned light doublet the picture
   changes, as the note's item 3 says: the doublet direction can lie deeper.

The literature has a standing warning here. In Coleman–Weinberg SU(5) the stratum the field reaches first,
SU(4)×U(1), is not the global minimum of those models (Section 3.6). The difference from the present case is the
start: there the tree-level couplings at the high scale favour the other stratum, so the preferred direction
changes with field value. With a norm-only start the preference for D5 grows monotonically below the boundary
scale, so the direction that is lowest at small field values is also lowest at the minimum. The note should say
this, because a reader who knows the SU(5) history will ask.

At the 162 grid points with all quartics zero at Λ the flat-first test is empty and the radiative vacuum sits at
the boundary scale itself (M_WR ≥ 6×10¹⁵ GeV, RECORD). Those points are not a mechanism for a hierarchy.

### 2.4 Strong coupling and robustness beyond one loop

**The scale is not under control; the choice of orbit is.** These should be separated.

*Scale (RECORD, Test GL-C and Scoping NP2).* The band for M_WR is reached only on the strong-coupling asymptote of
the norm coupling. There the boundary scale is the one-loop pole. The two- and four-loop truncations have
ultraviolet fixed points instead of a pole, the series is ordered only below λ_N ≈ 0.5, and the position of the
pole is scheme-dependent by about one e-fold. Two-loop running of the quartics and gauge couplings moves M_WR by
2–4 % at fixed boundary scale, so the uncertainty is in what the boundary scale means, not in the running below it.

*Orbit (derived here by hand; confirmed at two loops, see the end of this section).* Treat the gauge and Yukawa couplings as small and the O(128)-symmetric
scalar self-coupling as arbitrary. The gauge interaction enters the scalar sector through one spurion,
Σ_a g_a² θ_a ⊗ θ_a. At second order in it, the only quartic structures are Σ_ab g_a² g_b² (φᵀ{θ_a,θ_b}φ)², which
is tr M_V⁴, and products (φᵀQφ)(φᵀQ′φ) with Q, Q′ invariant symmetric matrices. By Schur's lemma the latter are
constant on the unit sphere of an irreducible multiplet. The same holds for the Yukawa couplings at fourth order,
with tr (M_F M_F†)², and the mixed g²f² terms are again of the product type. Therefore:

> Inside an irreducible multiplet, and to leading order in the gauge and Yukawa couplings, the direction-dependent
> part of the effective quartic is c_V · tr M_V⁴ + c_F · tr (M_F M_F†)², with c_V and c_F independent of direction,
> to all orders in the norm coupling.

At weak scalar coupling c_V < 0 < c_F in the running-down convention (gauge loops lower the quartic most where
tr M_V⁴ is largest, the Majorana box raises it most on rank-one directions). So the orbit chosen inside the triplet
is the maximiser of tr M_V⁴ − κ tr (M_F M_F†)² for a single number κ, and strong scalar coupling can change only κ
and the overall sign. This explains why the record finds the selection unchanged along the whole strong-coupling
limit. Nothing of this kind protects the *inter-multiplet* ordering, which depends on Casimir-weighted norms and
on the scalar anomalous dimensions. In practice that ordering is safe for an exact norm-only start (the
reproduction found the bidoublet first in 0 of 14 cases, with λ_N up to 10) and becomes an issue only when the
start is perturbed or the (15,2,2) is added.

Corrections to this picture are of relative order g²/16π² times group factors (a few per cent) and the non-linear
feedback of the generated anisotropy.

*The Yukawa term works against the result.* D5 is first only for Majorana couplings below about 0.95 for three
equal families, 1.25 for one (RECORD, referee of Test GL-Z: 0.952 and 1.253; this audit's reproduction:
0.94–0.96 and 1.13–1.23 across grid points). The grid stops at 0.57, so the note's "every point" is true of its
grid, and the note should state the bound.

*Two loops (computed late on 24 November; `working/twoloop_report.txt`; NUMERICAL unless marked; spot-checked by
a referee, `working/referee2.txt` Part 2: coefficients confirmed by hand and on a toy model, headline wording
tightened as below).* The record's two-loop quartic functional was evaluated directly at a norm-only point and
then used to run the selection.

- **The protection statement holds, with exact coefficients.** On the triplet, the pieces of order λ³, λ²g², λ²Y²
  and λg²Y² are direction-blind to 10⁻¹⁴. The λg⁴ piece is a constant plus 12 λ_N tr M_V⁴ and the λY⁴ piece a
  constant plus 4 λ_N tr (M_F M_F†)², both to 10⁻¹³, with hand derivations of the 12 and the 4. One prediction of
  mine was wrong in a harmless direction: the g²Y⁴ piece is also of the fermion shape on a single multiplet. The
  statement is tested only at the orders a two-loop functional contains.
- **The largest two-loop effect is not a strong-coupling effect and it works against D5.** The g⁶ piece has its
  minimum on the triplet sphere at D5 and removes 12–17 % of D5's one-loop lead. Almost all of it is one term,
  −15 C₂(Δ_R) tr M_V⁴, a uniform rescaling of the gauge shape by −13 %, which by itself cannot reorder directions
  that differ only in tr M_V⁴. The λg⁴ term gives back 5 % per unit of λ_N, and the λ-enhanced terms reduce the
  fermion penalty by 2.5 % per unit of λ_N, so they shift the balance between the two shapes slightly in D5's
  favour. Net change of D5's lead: about −15 % + 5 % × λ_N. These statements hold at the norm-only point on one
  multiplet.
- **The selection survives two-loop running, by the first-flat criterion.** With two-loop gauge and quartic
  running from a norm-only start, D5 is the first direction whose quartic reaches zero, the global minimum on the
  sphere at that scale (86 starts) and stable, at 24 of 24 points (Λ = 10¹⁶ and 10¹⁷ GeV; λ_N = 0.03, 0.1, 0.3, 1;
  three Majorana patterns), and in 15 of 15 stress runs at λ_N = 3 and on the record's strong-coupling limit.
  Margins shrink by 4–13 %; the flat scale moves by −10 % to +5 %. This is not yet "the vacuum at next order":
  the direction-dependent constants of the one-loop potential are of the same size as the two-loop running terms.
  With them included D5 stays the deepest of a list of 59 directions for λ_N ≥ 0.03 in the rows computed (by a
  factor of about 3 at 0.03 and 20–40 from 0.1 up), and loses below λ_N ≈ 0.013, as at one loop.
- **Both break points move the wrong way, slightly.** The tolerance on the start falls by 15 % at λ_N = 1: the
  most dangerous deviation must stay below 2.9 % of λ_N instead of 3.4 %. The critical Majorana coupling for
  three equal families moves from 0.96 to 0.94–0.95, but that number is not established, possibly not even in
  sign, because the Yukawa couplings whose fourth power it balances still run at one loop.
- **Where the expansion is reliable.** The two-loop correction to the direction-dependent running is at most
  17 % for λ_N ≤ 3 and stays below 25 % up to λ_N ≈ 7. The norm coupling's own series is worse (the pure scalar
  term is −11 % per unit of λ_N, although gauge terms cancel most of it at λ_N ≈ 1), and the worst series is the
  common factor by which the norm coupling dresses all shape quartics (two-loop term 76 % of one-loop at
  λ_N = 1), which moves margins but not the ordering.
- **Limits.** Yukawa couplings run at one loop. The consistent next order is the one-loop potential with
  two-loop running, which is what the depth comparison uses; the gap is that it was done on a list of directions
  and not as a global minimisation, and not for every row. No scheme variation was run, and the flat scale moves
  between orders by about the size of the effect discussed. Searches are multistart. Λ = 2.4×10¹⁸ GeV, the third
  Majorana pattern and parity-odd or CP-odd deformations were not run.

So the earlier estimate (5–15 % of the one-loop term) was right in size and wrong in what it implied: the
correction is real, it opposes D5, and it is too uniform to matter for the choice of orbit.

### 2.5 The norm-only boundary condition

This is the weakest part of the result, and the record already knows it. Collected from the record (RECORD
throughout; I did not re-derive these):

| Question | Finding | Source |
|---|---|---|
| Is it stable under the flow? | No. It is an unstable ray; from generic strongly coupled starts D5 came first in 1 of 48 | Tests IRU, GL-HS |
| How exactly must it hold? | Bidoublet quartic may be lowered 7–8 % at λ_N = 1 (2.9×10⁻³ in the record's gradient-flow metric); the allowed region reaches 0.10–0.33 in other directions | Test B1T |
| The same, this audit | 3.5–9 % at λ_N = 1, about 60 % at λ_N = 0.1; 0.02–0.10 in absolute size (Section 2.2) | reproduction |
| Does it need a second condition? | Yes: no scalar masses, to a few parts in 10⁴ of their natural size | B3 scoping |
| Does the spectral action give it? | No: tr D_F² is the total norm, but the action has no double trace | B1 scoping |
| Can a hidden sector induce it? | No: norm-coupled sectors with positive measure induce a negative square | B1 scoping (concavity theorem) |
| An O(N) ultraviolet fixed point? | No (triviality) | B1 scoping |
| Gravity, asymptotic safety? | Form argued, scale 10–100× too high | gauge-origin re-screen |
| A strongly coupled boundary sector? | Nothing natural survives; needs its own O(248) | boundary-sector scoping |
| Large-N_F safety? | Closed on the literature | large-N_F scoping |
| Start at the gauge-coupling meeting point? | Selection holds; the scale test is undecided at one loop and scheme-ambiguous beyond | Tests MP, MP-SC, NP2 |

Two points an outside reader would raise and the note does not state:

- **Norm-only is not a symmetry of the theory.** O(128) is broken by the gauge couplings at order g², so the
  condition can hold at one scale at most, and that scale is a new physical input.
- **The scalar content is also a choice.** The colour sextet (6,1,1), which completes the triplet to the full
  symmetric tensor, is left out. The gauge part of the result survives it (Theorem B), but the running with
  sextets was not done (RECORD, W1 variant V-6 "not run").

What the theorem of 2.1 and the remark of 2.4 change: for the choice of orbit inside the triplet the full
norm-only condition is not needed. It is enough that the four direction-dependent quartics *of the triplet itself*
are small at the start compared with what the gauge loops generate. The reproduction measured this: the most
dangerous triplet term flips the selection at 0.02–0.035 in absolute size. The other 32 conditions decide which
multiplet condenses and at what scale, and they are looser (0.06–0.10 for the self-quartics; the portals are
almost free).

There is a tension the note does not state. The tolerance is fixed in absolute size, while the breaking scale
needs a large norm coupling to sit two orders of magnitude below Λ. So the corner that gives the right scale for
Λ = 10¹⁶ GeV (λ_N ≳ 1) is the corner where the start must be most exact in relative terms and where 128 scalars
are only marginally perturbative.

### 2.6 Novelty

From the literature check (`working/lit_report.txt`; every reference there was fetched and verified, and what was
only recalled is marked as such). **The method and the general idea are known. The specific result appears to be
new.**

Known:

- Loops fix the breaking direction when the scalar sector has more symmetry than the gauge group (Coleman and
  E. Weinberg 1973; S. Weinberg 1973; Georgi and Pais 1975). This is the conceptual ancestor of the whole result.
- The criterion "the vacuum is the Gildener–Weinberg surface the flow reaches first when run down from a high
  scale": Holthausen, Lindner and Schmidt 2010 (a classically conformal left–right model with doublets, generic
  Planck-scale couplings; they note that gauge terms steer the flow), and Held, Kwapisz and Sartore 2022 for an
  SO(10) 45, who also compare the depths of competing minima.
- Minimising the gauge-loop potential over the orbits of a unified-theory scalar: Kuzmin, Shaposhnikov and
  Tkachev 1981; Breit, Gupta and Zaks 1983; Kim and Kim 1984 (a general orbit-space method for any irreducible
  representation); Adler 2016 (SU(8) with a 56, gauge loops only).
- A norm-only quartic imposed at a high scale and broken by running: Dev and Pilaftsis 2014, in a two-doublet
  model, with no ultraviolet reason offered.
- Highest-weight vectors extremise the first-moment invariant Σ_a⟨T_a⟩² (Delbourgo and Fox 1977).
- In the minimal left–right model the published beta function of the triplet quartic ρ₂ has the gauge term
  3 g_R² (g_R² − 4 g_{B−L}²), which is the left–right shadow of the bound g_R² < 6 g_4² (Section 3.1). The papers
  that print it do not draw the conclusion.

Not found anywhere:

- a renormalisation-group study of the full quartic system of Pati–Salam with (10,1,3) + (10,3,1) + (1,2,2), with
  or without the (15,2,2);
- a statement that gauge loops pick the ν_R ν_R direction of the (10,1,3);
- the Casimir decomposition of tr M_V⁴ on Sym² and the highest-weight criterion that follows from it;
- the theorem of 2.1 with its sharp bound.

Two limits of the check. Kim and Kim 1984 could be read only in abstract; it is the most likely place for an
earlier orbit-space statement about the gauge term and should be read in full before novelty is claimed for the
general formulation. Sher's 1989 review was not read.

A mathematician would regard the highest-weight criterion as a short consequence of known facts. The lemma of 2.1
and the sharp bound are the parts with content.

### 2.7 Hidden assumptions

1. The start is norm-only at one scale (36 conditions on 37 couplings) and there are no scalar masses there.
2. The scalar content is exactly Δ_R, Δ_L, Φ (optionally the (15,2,2)); no colour sextet.
3. Exact left–right parity above the breaking scale, g_L = g_R, and one-step breaking.
4. g_R²/g_4² < 6. Physically 0.9–1.3; not a real restriction.
5. Majorana couplings below about 0.95 (three equal families).
6. Majorana and Dirac Yukawa matrices aligned and family-diagonal; no second Dirac coupling, so a Peccei–Quinn
   symmetry is exact (RECORD: the misaligned variant was not computed).
7. A global U(1)_X (fermion number) is exact, which removes six of the 43 gauge-invariant quartics. This is a
   property of the stated Lagrangian, not an extra condition, but the note should name it.
8. The boundary scale is a sharp threshold with nothing else there.
9. One-loop effective potential in the Gildener–Weinberg approximation, which requires the start value of the
   quartic to be large compared with B: λ_N ≳ 0.03.
10. Inputs fixed at m_R and run up in the unbroken theory, which is self-consistent only where the breaking scale
    comes out near m_R (λ_N ≳ 1 at Λ = 10¹⁶ GeV on the note's grid).

### 2.8 Minimum additional work to make the result convincing

1. Replace the numerical bullet of the Proposition by the theorem, after the referee's corrections.
2. State what is theorem (the orbit inside the triplet, on the whole field space) and what is numerical (the
   margins over Δ_R = Δ_L and the bidoublet), and quote the margins.
3. State the Majorana-coupling bound and the tolerance of the boundary condition in the note itself.
4. Apply the six pending corrections of 8 November (light Higgs, neutrinos).
5. Restrict the flat-first claim to λ_N ≥ 0.03, or compare depths across the grid; name the exception at zero
   quartics and a Planck-scale start; say which grid points have a self-consistent scale.
6. For the scale, either present a weakly coupled version (smaller Λ/M_WR at the price of declaring λ_N; see 3.4)
   or compute the two-loop effective potential along D5.
7. Cite the precedents of Section 2.6.

## 3. Part B: the follow-on programme

### 3.1 A general representation-theoretic statement

**ESTABLISHED.**

- *The alignment rule.* From a start with no direction preference inside a multiplet, one-loop gauge running picks
  the orbit that maximises tr M_V⁴ at fixed norm. Since tr M_V² is the same in all directions (Schur), this is the
  orbit with the most unequal vector spectrum.
- *The formula.* For any group and couplings, tr M_V⁴(H) = ⟨H⊗H| 4Ω_g² + Σ_f g_f⁴ C_adj(f) Ω_f |H⊗H⟩ with
  Ω_g = Σ_f g_f² Ω_f (the record's Theorem A; re-derived). On an irreducible piece R of Sym² the operator is a
  number k_R fixed by Casimirs.
- *A sufficient criterion.* If k_top ≥ k_R for all R, the highest-weight orbit is the maximiser, and it is the
  unique one when the inequalities are strict (the orbit is cut out by H⊗H ∈ V_2λ, Kostant). For a simple group
  with one coupling the criterion reads ω_top + ω_R + C_adj/4 ≥ 0 with ω_R = ½(C₂(R) − 2C₂(V)).
- *The criterion is far from necessary.* It fails whenever Sym² contains a piece with a very negative ω, such as a
  singlet in one factor. The Pati–Salam triplet is such a case, and the lemma of 2.1 is what replaces it.

**CENSUS (added late on 24 November; `working/census_report.txt`, 134 entries over 20 simple groups plus six
product-group cases; refereed on 25 November, `working/referee3.txt`: SOUND WITH CORRECTIONS, no must-fix; 27
entries recomputed with independent constructions, all 25 exact certificates verified, thresholds re-derived by
hand).** There is no general principle. With a complex field the highest-weight orbit

- is the maximiser, proved by the Casimir criterion, in 37 entries;
- is the maximiser numerically, unproved, in 45;
- is beaten by an explicit vector in 52.

The split by type matters and should be quoted with the totals: 44 of the 52 failures are self-conjugate
representations (real or pseudoreal). Among the 53 entries that are not self-conjugate the highest-weight orbit
wins in 45 (29 proved, 16 numerical) and loses in 8.

What decides it:

- **Symmetric powers of the fundamental of SU(N), N ≥ 3, always win (THEOREM).** The Pati–Salam triplet belongs
  to this family through its SU(4) factor. It is one of the families where the statement is a theorem; the
  others are the two- and three-index antisymmetric tensors of SU(N) for N ≥ 7 and a few isolated cases.
- **Two-piece case (THEOREM).** When Sym² has only two Casimir values, tr M_V⁴ is an affine function of the
  squared moment map, and the criterion is necessary and sufficient. This settles the antisymmetric tensors of
  SU(N) (the highest weight wins exactly for N ≥ 7), the three-index ones (N ≥ 7; constant at N = 6), the
  spinors of SO(2n) (lose for n = 4, 5; constant at n = 6; win at n = 7), the vectors of SO(N) (always lose) and
  the 27 of E₆ (loses to F₄).
- **Self-conjugate representations never have the highest-weight orbit as unique maximiser (THEOREM).** Adjoints
  and vectors lose outright; the others can only tie with a "cat" combination of highest and lowest weight.
- **An abelian factor always helps the highest weight (THEOREM).** This is the left–right condition
  4g_{B−L}² > g_R² and its analogues.
- **No size threshold works across groups (THEOREM).** For k times the vector weight of SO(N) the
  SO(N−1)-invariant direction wins whenever k < 1 + √((N−1)/2). In SO(10) the 10, the 54 and the 210′ all lose.

For the fields used in model building:

| Outcome | Fields |
|---|---|
| Highest weight wins, proved | SU(5) 5, 15; SU(3) 3, 6, 10; SU(4) 4, 10, 35; trinification (3,3̄) at every coupling ratio |
| Highest weight wins, numerical only | SU(5) 45, 50; SO(10) 126; E₆ 351′ |
| Highest weight loses | SU(5) 10, 24, 75; SO(10) 10, 16, 45, 54, 120, 144, 210; E₆ 27, 78, 351; SU(4) 6, 15, 20′, 20 |
| Depends on a coupling ratio | Pati–Salam (10,1,3): wins for g_R² < 6g_4². Pati–Salam (4,1,2): wins for g_R² < g_4². Left–right triplet: wins for 4g_{B−L}² ≥ g_R². Flipped SU(5) (10,1): wins only if the U(1) coupling is about 11 times the SO(10) value |

Three points from this table matter for the note.

1. In SO(10), every commonly used Higgs representation fails except the 126, and that one is not proved
   (`SO10_126_reduction.md`). To be precise about the field: with a complex field the 10, 16, 45, 54, 120, 144
   and 210 all fail; with a real field, which is the physical case for the 45, 54, 120 and 210, the real part of
   the highest-weight vector is not the maximiser either (it falls short by factors 8/7, 25/18, 1.16 and 1.27);
   the real 10 is a single orbit, so there is nothing to select. Size does not rescue the statement: the 144
   loses by 9 % and the 351 of E₆ by 2 %.
2. The doublet alternative to the triplet, (4,1,2), selects the Standard-Model direction only for g_R < g_4.
   At the note's couplings g_R²/g_4² = 0.91, so it holds with a 9 % margin, against a factor 6.6 for the triplet.
3. When the highest weight loses, the winner follows no simple rule: it is neither always the orbit with the
   largest unbroken group nor always one with zero moment map (SU(5) 75 and SO(10) 120 are counterexamples).

Two conjectures come out of the census. (C1) For a representation that is not self-conjugate, the
highest-weight orbit is the global maximiser exactly when it is a local one; this held in all 51 such entries
tested (49 distinct ones; the referee added 14 more outside the census, including the 560 of SO(10), and found
no counterexample), and its analogue is false for self-conjugate representations (10 counterexamples). (C2) For multiples
kλ of a fixed weight the highest-weight orbit wins from some k₀ on; k₀ = 2 for the SO(10) spinor and the E₆ 27.
Neither is proved.

The crossing programme (positivity of the weights of H⊗H and H⊗H̄) never proved a highest-weight case beyond
the Casimir criterion. It did prove the true maximum in 26 of the 52 losing cases, 25 with exact rational
certificates.

**EARLIER TABLE (this audit, `working/a3_output.txt`), kept for the unbroken groups.** Maximiser of tr M_V⁴ on the
unit sphere, one coupling:

| Group, representation | Highest-weight orbit keeps | Maximiser keeps | Highest weight wins? |
|---|---|---|---|
| SU(2), complex triplet | (nothing; hypercharge with an extra U(1)) | U(1) | no (by hand) |
| SU(N), symmetric tensor, N = 3…8 | SU(N−1) | SU(N−1) | yes (criterion holds for N ≥ 3) |
| SU(4), antisymmetric (6) | SU(2)×SU(2) | Sp(4) | no |
| SU(5), antisymmetric (10) | SU(3)×SU(2) | Sp(4) | no |
| SU(6), antisymmetric (15) | SU(4)×SU(2) | Sp(6) | no |
| SU(8), antisymmetric (28) | SU(6)×SU(2) | SU(6)×SU(2) | yes (criterion holds for N ≥ 7) |
| SU(5), adjoint (real) | — | SU(4)×U(1), not the Standard Model | — |
| SO(10), 45 (real) | — | SO(8)×U(1), not SU(5)×U(1) (by hand) | — |
| SO(10), 54 (real) | — | SO(9), not Pati–Salam (by hand) | — |
| SO(10), 16 | SU(5) | Spin(7) | no |
| SO(10), 126 | SU(5) | SU(5) | yes numerically (not proved); a second local maximum, SO(5)×SO(5), sits at 56 % |
| Pati–Salam, (10,1,3) | Standard Model | Standard Model for t < 6 | yes (THEOREM) |

**CONJECTURE, now weakened.** I had conjectured that for a "Majorana-type" Higgs, the top component V_2μ of the
symmetric square of a fermion representation V_μ, the maximiser is always a single fermion state squared when the
rank is at least two. The census leaves this standing only where V_μ is not self-conjugate and the doubled
representation passes the local test: symmetric tensors of SU(N) (proved), the Pati–Salam triplet (proved), the
126 of SO(10) and the 351′ of E₆ (numerical). The doubled spinors of SO(7), SO(8) and SO(9) lose, so the
statement is not general even among doubled spinors. C1 above is the better-supported replacement.

**The SO(10) 126 case: attempted, not proved (`SO10_126_reduction.md`).** What was established:

- A closed form. Writing the 126 as a symmetric 16×16 matrix S with no 10 component, ρ = SS† and
  T_ab = tr(SΓ_a†SΓ_b†): tr M_V⁴ ∝ F = 13 + 32 tr ρ² + ‖T‖², with F = 45 on the SU(5) orbit (THEOREM; the referee
  verified it in exact integer arithmetic).
- The claim is equivalent to one inequality, ‖T‖² ≤ 32(1 − tr ρ²): the pairing of the state with itself cannot
  grow faster than its impurity.
- Numerically the inequality holds with room: the supremum of the ratio is 7/13, reached on the Spin(7) orbit,
  which is the nearest competitor at 92.4 % of the SU(5) value. There is also a second, much lower local maximum
  (SO(5)×SO(5), 56 % of the SU(5) value).
- The inequality is proved with 128 in place of 32 (the referee's two lemmas), and exactly for every state whose
  Takagi vectors are pure spinors. That class misses the Spin(7) direction. The SU(5) orbit is a strict local
  maximum.
- It cannot be proved from positivity of quartic invariants: that programme gives 52.7, not 45. The same
  programme proves the Pati–Salam theorem only up to g_R²/g_4² = 0.73, so the lemma of 2.1 is a genuinely
  stronger ingredient, and its proof does not carry over because it separates a colour index from an isospin
  index, which SO(10) does not allow.

**Concrete next calculations, in order.**

1. Prove ‖T‖² ≤ 32(1 − tr ρ²) for the 126, by a matrix argument that uses the vanishing 10 component, or by a
   degree-six sum-of-squares certificate (a finite but heavy computation).
2. Prove or refute C1. A proof would turn every "numerical" entry of the census into a theorem at once, since
   the local test is a finite computation.
3. Phase diagrams for product groups in the coupling ratios, as the value 6 here. The minimal left–right model
   gives a one-line example: for the triplet of SU(2)_R × U(1)_{B−L}, tr M_V⁴ is linear in Σ_j⟨J_j⟩², and the
   hypercharge-preserving direction wins exactly when 4 g_{B−L}² > g_R² (by hand, this audit). With the
   Pati–Salam relation g_{B−L}² = (3/2) g_4² this is g_R² < 6 g_4², the bound of the theorem: the value 6 is
   4 × 3/2. The literature check then found the same factor in print: the pure-gauge term of the one-loop beta
   function of the quartic ρ₂, whose sign separates the two triplet vacua, is 3 g_R² (g_R² − 4 g_{B−L}²)
   (Chauhan, Dev, Mohapatra and Zhang 2019, eq. A.10; Cao et al. 2018; the public code of Chakrabortty et al.
   2016). None of those papers discusses the charge-breaking vacuum or reads the sign as a selection. So in the
   left–right subgroup the ingredient is published and the interpretation is not.
4. The same question for the Yukawa term, which is Schur-convex in the Takagi values and always opposes rank one:
   the phase boundary in f/g for general groups.

### 3.2 Why the Standard-Model orbit maximises tr M_V⁴

**ESTABLISHED.** At the highest-weight vector of weight λ the Cartan block of the mass matrix has the single
eigenvalue |λ|² (the Z′), and each root pair has mass² (λ,α)/2. For the triplet this is the note's spectrum: Z′ at
3g_4² + 2g_R², six leptoquarks at g_4², two W_R at g_R². For a doubled weight λ = 2μ the Z′ mass² is four times,
and the root masses twice, those of the fermion representation, so the Z′ dominates the fourth-power trace. That
is why the 126 and the triplet select the highest-weight orbit while the 16 does not.

**ESTABLISHED.** The Standard-Model group is the stabiliser in the Pati–Salam group of a single right-handed
neutrino state. The selected vacuum is that state squared.

**ESTABLISHED.** The competitor is the real SU(2)_R direction, the charge-breaking vacuum of left–right models.
The inequality t < 6 is the statement that the SU(4) contribution to the Z′ outweighs what SU(2)_R gains by
keeping a U(1).

**SPECULATIVE.** A geometric restatement: tr M_V⁴ is the squared norm of the "second moment map" H ↦ ⟨H|{T_a,T_b}|H⟩.
The first moment map's norm is always maximal on the highest-weight orbit (coherent states). A theorem
characterising when the second is would be the natural general form of 3.1.

### 3.3 Can the boundary condition be derived?

**RECORD: every route examined so far is closed** (table in 2.5). I add no new candidate, and I do not re-offer
the closed ones. Two remarks that narrow the question:

- By 2.4–2.5 the condition actually needed for the *orbit* is four small numbers (the triplet's own
  direction-dependent quartics), not thirty-six. A symmetry acting on the triplet alone, such as an accidental
  U(30), would be enough for that layer. The record's concavity theorem and instability results apply to this
  weaker condition too, so this is a reformulation, not an escape.
- Any derivation has to deliver two more things at the same scale: the absence of masses and the ordering of
  triplet before bidoublet. A mechanism that gives only the norm form does not lower the count of inputs.

**SPECULATIVE, listed in the record as not yet covered** (gauge-origin re-screen, 16 November; I did not check
whether later notes closed them): induced Pati–Salam vectors with a pole at the boundary scale; one sector that
completes gauge fields and scalars together; a dual origin at the boundary; gauged Weyl symmetry as the source of
the absent masses; a physical definition of the boundary that fixes the scheme constants (Scoping NP2).

### 3.4 Higher loops and a reliable scale

**ESTABLISHED (RECORD).** Two-loop running exists for the content without the (15,2,2) and moves M_WR by 2–4 %.
The limiting uncertainty is the boundary region, not the running.

**Remark (this audit).** Strong coupling is needed only because the boundary scale was taken high and the norm
coupling was removed as a parameter by going to its asymptote. The Gildener–Weinberg vacuum exists for every
λ_N > 0, with Λ/M_WR growing with λ_N. A weakly coupled version (λ_N ≲ 0.1–0.2, inside tree unitarity) has a
smaller ratio and a fully perturbative scale, at the price of declaring λ_N. The reproduction's numbers: Λ/M_WR
is 22 at λ_N = 0.1 and 52 at λ_N = 0.2, against 127 at λ_N = 1 (Section 2.2). At λ_N = 0.1 the start also needs
to be norm-only only to about 60 %, against 3.5–9 % at λ_N = 1. So the weakly coupled version is better
controlled and far less tuned in the start; what it gives up is the high boundary scale.
The trade is one declared number against perturbative control; it does not change the input count the record
uses.

**Concrete calculations.**

1. The two-loop effective potential along D5 (RECORD: the missing piece of a next-to-leading-order build; to be
   presented as a check of the gauge-loop line, not as a test of the premise).
2. Done (Section 2.4): the protection statement holds at two loops with coefficients 12 and 4, and the selection
   survives two-loop running at all 24 points tested. What remains at this order is two-loop Yukawa running and
   the two-loop effective potential.
3. The sign and size of c_V at strong coupling in the large-n expansion.

### 3.5 Electroweak Higgs, fermion masses, neutrinos

**RECORD.** The note's items 3–5 are out of date. Current state, as recorded:

- A light Higgs near 125 GeV is accommodated only in a parity-complete benchmark with about seven additional
  declared items; its mass is fitted, not predicted (Ranking RK, Audit AA, Check IC, Checks BV, RI, LD of
  22–23 November).
- The light Higgs is tachyonic during inflation unless the inflaton is small-field; whether the benchmark's
  history survives turns on a matched Higgs mass near 125.6 GeV and is undecided (Checks VC, IH, IH-R).
- Leptogenesis reaches the allowed range of right-handed neutrino masses only with a light left-handed triplet
  and vanishing parity-odd couplings near the Planck scale (Test GL-NR).
- The up–down doublet splitting has the wrong sign from the Majorana–Dirac box (a first-order theorem).

**This audit adds one observation.** Applied to the bidoublet alone, the alignment rule picks Φ ∝ 1, the direction
that keeps the diagonal SU(2) (tan β = 1). That is the wrong electroweak direction for m_t ≫ m_b. The mechanism
therefore does not extend to the second breaking step by itself.

I propose no new calculation here; the record's Higgs line is ahead of anything an outside programme would start
with.

### 3.6 Relation to vacuum-alignment results and consequences for unification

**Relation to the classic alignment results (ESTABLISHED, from the literature check).** In Dashen's, Peskin's and
Preskill's alignment the orbit of the condensate is fixed by strong dynamics and only its orientation relative to
a weakly gauged subgroup is open; the force is of order g² and keeps as much of the gauged group unbroken as it
can. Here the scalar is elementary and sits in one irreducible representation, so tr M_V² is the same in every
direction and the order-g² force is blind. The selection is an order-g⁴ effect at fixed tr M_V², and it chooses
between inequivalent orbits with different unbroken groups. The nearest classic analogue is therefore the
pseudo-Goldstone alignment of S. Weinberg 1973 and Georgi and Pais 1975, not technicolour alignment.

**The SU(5) precedent confirms the sign and shows the limitation.** In Coleman–Weinberg SU(5) the field released
from the origin heads first to the SU(4)×U(1) stratum (Breit, Gupta and Zaks 1983; Okada 1984), which is where
tr M_V⁴ is largest, while the Standard-Model vacuum of those models is put in through the tree-level couplings at
the unification scale. That is the same alignment rule at work, with the unwanted outcome.

**The closest ultraviolet idea** is that of Eichhorn, Held and Wetterich 2019: if quantum gravity fixes all
quartics above the Planck scale, the breaking direction becomes predictable. In their fixed-point structure the
gravitational term is the same for every quartic, so the quartics go to zero together and are then shifted by
direction-dependent gauge and Yukawa terms. That is a vanishing start corrected by gauge terms, not a non-zero
norm-only start. It corresponds to the note's 162 points with zero quartics, where the vacuum sits at the
boundary scale.

**No attractor.** The O(n)-symmetric fixed point of multi-quartic scalar theories is stable only for n < 4 at
leading order (Brézin, Le Guillou and Zinn-Justin 1974), and gauge couplings generically remove stable fixed
points. This agrees with the record's finding that the norm-only ray is unstable.

Consequences that follow from 3.1 alone:

- In SO(10) with a 126 the same mechanism selects the SU(5)-preserving ν_R ν_R direction (NUMERICAL), so the
  Pati–Salam result is not an accident of the subgroup.
- It does not carry SU(5) to the Standard Model: on the adjoint, gauge loops prefer SU(4)×U(1). It does not carry
  SO(10) to Pati–Salam either: on the 54 they prefer SO(9). Nor does it work with a 16 in place of the 126. The
  one step that is aligned radiatively is the Majorana step: Pati–Salam to the Standard Model by the triplet, or
  SO(10) to SU(5) by the 126.
- In left–right and Pati–Salam model building the sign of the quartic that separates the hypercharge-preserving
  vacuum from the charge-breaking one is usually chosen. The theorem says the gauge loops generate the right sign
  whenever 4 g_{B−L}² > g_R² (left–right) or g_R² < 6 g_4² (Pati–Salam). That is a statement of radiative
  naturalness for a standard assumption, and it is the most defensible physical reading of the result.

## 4. The overarching question

**Is this merely an interesting Pati–Salam result, or does it point to a general principle?**

It is an interesting Pati–Salam result with a clean and general group-theoretic core. It does not point to a
principle by which gauge dynamics select the observed gauge structure, for three reasons:

1. The same rule gives the wrong answer in the best-known alternatives (SU(5) adjoint and 10; SO(10) 16, 45, 54,
   120, 144, 210; E₆ 27), and the census shows this is the common case, not the exception.
2. It selects a vacuum orbit of a given Higgs field in a given gauge group. The group, the field content and the
   second breaking step are inputs.
3. It needs a start that is unexplained, unstable and tuned, and the record's search for an origin is extensive
   and negative.

**The most promising path** is to publish the core as mathematics and model-building physics rather than as a
selection principle:

1. *Theorem paper.* "Radiative alignment of Higgs fields by gauge loops": the formula, the criterion in closed
   form, the two-piece dichotomy, the self-conjugate no-go, the Pati–Salam theorem with its sharp bound, the
   census with its exact certificates, and the two open problems (the SO(10) 126 inequality and the conjecture
   that local implies global for representations that are not self-conjugate). This is new as far as the
   literature check shows (with Kim and Kim 1984 still to be read in full), and checkable by a reader. After
   the census it is a classification with counterexamples, which is a stronger paper than a single positive
   case.
2. *Physics statement.* "In left–right, Pati–Salam and SO(10) models the Standard-Model-preserving vacuum of the
   Majorana Higgs is the radiatively preferred one." Conditional, generic, and honest about the start.
3. *Only then* the stronger claim, and only if one of the uncovered origins in 3.3 produces the start, the absent
   masses and the multiplet ordering together. On present evidence I would not put a high prior on that.

## 5. Changes to the note (applied 25 November, except item 8)

*Status, 25 November.* On the author's go-ahead, items 1–7 and 9 were applied to
`vacuum_selection_note_2026-11-07/vacuum_selection.tex`, with E1–E6 updated to the refereed text of the big paper
(Remark "Gauge loops from a shape-neutral start" and the non-thermal subsection). The revised note was then read
against its sources by a separate instance (`working/referee5_note.txt`: MINOR REVISION, one must-fix, all 24
findings applied by `working/apply_referee5_to_note.py`). The PDF (7 pages, no warnings) and the zip are rebuilt.
Copies before each step: `working/note_before_audit_edits_2026-11-25.{tex,pdf,zip}` and
`working/note_before_referee5_fixes_2026-11-25.tex`. Not re-read after the referee's fixes. Item 8 was then applied
too, on a second go-ahead, as dated riders that leave the original text in place: `phase0/P0_RESULTS.md` P0.2 now
records the theorem, and `gl_mechanisms_2026-11-06/VACUUM_NOTE_EDITS_PROPOSED.md` records that its edits are applied
in updated form.

1. Proposition, second bullet: replace "numerically, not proved" by the theorem and cite the proof.
2. Proposition: add the whole-field-space statement (maximum over Δ_R ⊕ Δ_L ⊕ Φ).
3. Result: add the bound on the Majorana coupling (about 0.95 for three equal families) and the margins over the
   nearest competitors.
4. Result: restrict "first to become flat" as a statement about the vacuum to λ_N ≥ 0.03 (648 of the 1134
   points; at the other 486 D5 has no minimum below Λ and is a saddle where its stationary point lies,
   Section 2.3); say that at λ_N = 1 the one-loop potential is marginal (no minimum for μ ≥ 1.4 φ); qualify "all 1296
   points" for zero quartics with a Planck-scale start, where the flow has a pole above m_R; say that only the
   corner λ_N ≳ 1, Λ = 10¹⁶ GeV has a self-consistent scale.
5. Result: "37 independent quartic invariants" should read "37 gauge-invariant quartics neutral under the exact
   global U(1) of fermion number (43 without it), of which the flow from a norm-only start sources 13".
6. "What the result does not do": add the instability and tolerance of the start (3.5–9 % at λ_N = 1), and the
   absent sextet.
7. Apply E1–E6 of `VACUUM_NOTE_EDITS_PROPOSED.md`, updated to the 22–24 November Higgs results.
8. `phase0/P0_RESULTS.md` P0.2: the status line "NUMERICAL for √3 − 1 < g_R²/g_4² < 6" becomes THEOREM.
9. Cite the precedents of Section 2.6, and the left–right beta function of ρ₂.

## 6. What this audit did not do

- It did not re-derive the record's results on the boundary condition's origin, strong coupling, the Higgs sector
  or neutrinos; they are quoted from the record's summaries and corrected notes.
- It did not run the model with the (15,2,2) or the sextet.
- At two loops it ran the quartics and gauge couplings only: Yukawa couplings stay at one loop and there is no
  two-loop effective potential.
- The reproduction sampled 39 grid points, not the full 1296, and several tolerance entries rest on a finite
  library of directions.
- The whole-field-space corollary is unrefereed. The census, the depth comparison and the 126 reduction were
  refereed (`working/referee3.txt`, `referee4.txt`, `referee2.txt`); the two-loop test was spot-checked (three
  coefficients by hand and on a toy model; its tables were not rerun). The census referee did not rerun the
  crossing programme, the E₆ and F₄ entries, or most of the real-field table.
- The depth comparison has global searches at 12 of 1134 points and did not run λ_N = 3, 10 or the points with
  zero quartics at Λ. The census's "numerical" entries (45,
  including SO(10) 126) rest on multistart searches; one case (SO(10) 210′) was missed by random starts and
  caught only by a structured one, which shows what that label is worth.
- The SO(10) 126 case is not proved.
- Kim and Kim 1984 and the Marcus–Lopes citation were not read at source.

## 7. Files

- `PROOF_trM4_maximum.md` — the theorem and its proof.
- `working/a1_trm4.py`, `a2_proof_checks.py`, `a2_output.txt` — closed form, lemma and theorem checks.
- `working/engine.py`, `a3_other_groups.py`, `a3_output.txt` — other groups and representations.
- `working/a4_other_multiplets.py`, `a4_output.txt` — bidoublet and (15,2,2).
- `working/referee_proof.txt`, `working/referee_proof/` — the referee's report on the proof and its scripts.
- `working/rg_report.txt`, `working/rg/` — the independent one-loop reproduction, its scripts and logs.
- `working/lit_report.txt` — the literature report (Section 10 is the follow-up on the left–right beta function).
- `SO10_126_reduction.md`, `working/census/c1`–`c7` and `crossing.py` — the SO(10) 126 reduction and its checks.
- `working/census_report.txt`, `working/census/cen_*` — the census of 134 representations, with proofs and
  exact certificates.
- `working/twoloop_report.txt`, `working/twoloop/` — the two-loop test of the protection statement and of the
  selection.
- `working/depth_report.txt`, `working/depth/` — the depth comparison across the grid.
- `working/referee2.txt`, `working/referee2/` — the referee's report on the 126 reduction and the two-loop test.
- `working/referee3.txt`, `working/referee3/` — the referee's report on the census.
- `working/referee4.txt`, `working/referee4/` — the referee's report on the depth comparison.
