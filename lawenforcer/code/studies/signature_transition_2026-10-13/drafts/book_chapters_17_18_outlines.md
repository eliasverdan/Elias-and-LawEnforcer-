# Companion book *Geometry All the Way Down*: revised outlines for chapters 17 and 18

*Draft, 13 Oct 2026. Source text: `geometry_all_the_way_down.pdf` (April 2026), chapter 17 "The Bottom
of a Black Hole" (pp. 65–68) and chapter 18 "Before the Beginning" (pp. 69–72). The technical basis is
`../NOTE.md` and the checks ST01–ST10.*

## What has to change, and why

- **Both chapters rest on the "time component passes through zero" picture.** Ch. 17 says "the component
  of the metric that … distinguishes the temporal direction … passes through zero and emerges on the
  other side with the opposite sign". The framework does not support this. An earlier analysis in the
  programme ("Route 1", not re-checked in this round) found that nothing can be carried through a
  degenerate metric. The replacement picture is a rotation of phases.
- **Ch. 18 says Hartle–Hawking "follows from the apparatus already in place".** It does not. The
  construction does not choose the no-boundary (Euclidean-first) contour over the tunnelling (causal
  Lorentzian) one; the record's Test G (24 Sep) is CONDITIONAL.
- **Ch. 17 claims the singularity is resolved and the infinities are "artefacts".** For black holes the
  framework gives no passage through the singularity: an allowable rotation around it does not exist
  while the two-sphere stays real (NOTE §4.7; known from Liu–Quintin–Afshordi 2024). The degeneration
  route rests on the earlier, unre-checked analysis.
- **Ch. 18 calls the pre-Big-Bang Euclidean phase "one of the framework's most distinctive achievements",
  and calls the qualitative claim "firm".** Both overstate it. What the framework adds is kinematic and
  modest (below).

The brief proposed four themes for the rewrite. Three are not adopted:
- **"An SO(10)-symmetric timeless phase turns into the Lorentzian phase."** Not adopted. SO(10) is the
  symmetry of one choice of integration slice, not of the geometry. The Euclidean geometry of the space of
  metrics is (9,1), with compact symmetry SO(9). Calling it an SO(10) phase revives a claim the record
  killed in September (v50 claim C40).
- **"Pati–Salam symmetry persists through the interior."** Not adopted. It holds for one representative
  contour only; other equally valid contours have SO(10), and the geometry itself has only SO(5)×SO(3)
  in between.
- **"Chiral (KO-6) matter lives where geometry and integration agree."** Adopted only in the weaker,
  correct form: at the Lorentzian end the geometry's real structure has the same KO class (6) as the
  convergent integration slice. At the Euclidean end the two differ. This holds in every dimension
  divisible by four, so it does not single out four. It says nothing about where matter "lives".
- **"Inflation begins at the landing."** Not adopted. The framework supplies no inflaton: the spectral
  action has no R² term.

## Chapter 17, revised: "What lies at the bottom of a black hole: an honest no"

**Proposed placement.** Move the chapter from Part VII ("What the Framework Sees That Physics Couldn't")
to Part VIII ("Honest Limits"), or retitle Part VII.

1. **The puzzle.** Keep the opening (pp. 65–66, first half): the singularity in general relativity, and
   why it has resisted a century of attempts.
2. **What this book used to say.**
   - The earlier story: time "passes through zero" at the centre into a timeless Euclidean region. State
     plainly that it is withdrawn.
3. **Why it fails: three walls.**
   - *A degenerate metric is not a doorway.* An earlier analysis in the programme found that at det g = 0
     nothing defined on one side can be carried across. Cite it as that analysis; it was not re-checked
     here.
   - *The usual Euclidean black hole stops at the horizon.* The smooth "Euclidean" version of a black hole
     that physicists use for its temperature (Gibbons–Hawking) ends at the horizon. It never reaches the
     centre.
   - *The trick that works for the Big Bang fails here.* Rotating the metric through complex values (the
     Kontsevich–Segal–Witten rule) smooths the beginning of the universe. Inside a black hole, any such
     path around the singularity gives the spheres' squared radius a phase the rule forbids, as long as the
     spheres themselves stay spheres. Physicists working on these rules have noticed this before
     (Liu–Quintin–Afshordi 2024).
     - The curvature there (48M²/t⁶) stays infinite however one rotates.
     - There is also no smooth spherically symmetric way to round the centre off, by Birkhoff's theorem.
4. **What the framework does say about black holes.**
   - Outside the singularity the space of metrics keeps its (6,4) shape, so the Pati–Salam type is the
     same inside the horizon as outside.
   - Black-hole temperature and entropy come out as in standard gravity.
   - Nothing new is said about the centre.
5. **Withdrawn predictions.** Each gets one paragraph of why:
   - B−L violation in the final burst of evaporation;
   - no remnants;
   - "information preserved through smooth continuation".
   - All three depended on the abandoned picture (and on a Euclidean "SO(10)" phase that the corrected
     fibre (9,1) does not have).
6. **Where this leaves the singularity.** It is an open problem, as in general relativity. The framework
   does not solve it, and that is reported as a result.

## Chapter 18, revised: "Before the beginning: what a rotation can and cannot say"

1. **The question.** Keep pp. 69–70 (the extrapolation to the Big Bang, the unanswerable "before").
2. **Hartle and Hawking's idea, told carefully.**
   - The rounded-off Euclidean cap is a *saddle point of a sum over geometries*: a complex geometry that
     dominates a calculation. It is not a past era that existed.
   - Choosing it is a choice of how to do the calculation (Euclidean-first). The framework does not make
     that choice for us.
3. **The rotation, in this framework's language.**
   - One angle turns the time direction's "phase" smoothly from Euclidean to Lorentzian, and the metric
     never degenerates.
   - The fluctuations of the metric are integrated over a slice that has to be chosen.
     - The conformal mode must be rotated onto the imaginary axis (Gibbons, Hawking and Perry), as the
       conformal-factor paper explains.
     - In the standard (Feynman) gauge, a slice that keeps the integral finite all along the path is the
       usual Wick-rotated one, held fixed.
     - The real Lorentzian slice is never reached that way. That is the textbook iε rule seen in this
       geometry, not a new effect.
4. **A modest structural fact, told without drama.**
   - The space of metrics has a "real structure" of a particular kind (KO class 6) when spacetime is
     Lorentzian. It is the class the noncommutative Standard Model needs.
   - The Euclidean-type slice on which the integral converges has the same class at the Lorentzian end,
     and a different one at the Euclidean end.
   - This works in every dimension divisible by four (4, 8, 12, …) and fails in 3, 5, 6 or 7. It does not
     single out four on its own.
   - Present it as kinematics, not as "matter being born".
5. **What the framework does not supply.**
   - *No inflaton.* The spectral action has no R² (Starobinsky) term; the old c(R²) = 125/4 was a sign
     error.
   - *If one is added by hand,* the no-boundary saddles exist and pass the Kontsevich–Segal test
     (A ≈ 0.02 at sixty e-folds).
   - *But the no-boundary weight then favours almost no inflation,* by a factor of order e^{10¹¹}. All
     versions of the proposal share this "measure problem", and the framework's own measure does not
     fix it.
6. **What changed since April.**
   - Gone: "time became time" as a derived statement; "a structural feature that follows from the
     apparatus"; "one of the framework's most distinctive achievements".
   - Kept: the honest picture of a rotation, the KO fact of point 4 (with its "every dimension divisible by
     four" caveat), and the open measure problem.
7. **Bridge to chapter 19.** Keep it.
