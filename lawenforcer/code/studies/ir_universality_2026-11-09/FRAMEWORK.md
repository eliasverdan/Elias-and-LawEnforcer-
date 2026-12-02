# A framework to test: infrared universality of the Pati–Salam scalar potential (9 November 2026)

*Written at the author's request ("be limitlessly creative and create a new framework to test", 9 Nov), after a
fresh look found no missed mechanism. Exploratory and unrefereed. Tags: [R] the record, with the source; [I] proposed
here; [L] literature from memory, unchecked. The test is `working/IRU_PROTOCOL.txt`, frozen before any decisive
number was computed; its results go below its marker. N = `spectral_route_2026-09/notes/`.*

## 0. In one paragraph

Every route in the record treats the quartic couplings of the scalar potential as data: declared (the elementary
reading), fixed by one trace (the spectral reading), or set on a chosen boundary (B1 in the gauge-loop line). This
framework drops that. Its one premise is that the scalar sector which strict K2 and parity force is strongly
self-coupled at one scale Λ_c, with unspecified ratios. Below Λ_c the potential is whatever the renormalisation group
leaves. With 128 real scalars the one-loop flow forgets its ultraviolet data quickly, so the infrared potential may be
universal: a property of the representation content, not of any boundary. The vacuum orbit, the signs (ii) and (iv),
the heavy scalar spectrum in units of M_WR and the bidoublet's quartic would then be outputs. Whether the universal
potential has D5 as its vacuum is a computation, and Test IRU does it.

## 1. Why this is not in the record

- FD §9.2 row 7 (reduction of couplings; quasi-fixed points) is "CLOSED (tested) for the top; other relations not
  examined" [R: `../framework_design_2026-10-26/NOTE.md` l.381].
- The gauge-loop line starts on B1, the shape-neutral ray. GL-HS found that ray unstable, to be held to about 10⁻⁶
  [R: `../outside_dynamics_brief_2026-11-08/BRIEF.md` §4, "B1 itself"; `../b1_origin_scoping_2026-11-08/BRIEF.txt`
  l.25]. GL-HS's referee asked where a start off that ray goes within the bi-O(n) family (it decouples or runs away
  within 0.01 to 0.07 e-folds; `../gl_mechanisms_2026-11-06/working/referee_glhs.txt` A4). Nothing asks it in the
  full coupling space. *(Corrected after refereeing, item 9: the first version said "Nothing asks where a start off
  that ray goes.")*
- GL-EB's attractor test (E-3) covers the PQ-charged couplings on top of B1 only: NO-ATTRACTOR there [R: GL NOTE
  §7.2].
- Safe Pati–Salam (SPS-0, SPS-F) looks for ultraviolet fixed points of the gauge–Yukawa–quartic system. This
  framework asks the opposite question: the infrared attractor of the quartic flow [I].
- Checked by grep on 9 Nov over `spectral_route_2026-09`: no hit for "infrared attractor", "basin of attraction",
  "generic start". *(Corrected after refereeing, item 9.)* "fixed ray" is in GL-HS's referee read (A4),
  "fluctuation-induced" in `missing_ingredients_2026-09-22/working/P4_referee.md`, "random quartic" in the
  spectral-action audit (F) and W1's referee read; none treats the full quartic flow.
- **A recorded statement this note missed.** GL-EB's A1: at the O(248) point a traceless rank-4 perturbation runs as
  (λ/λ_N)^(3/64), "so the pole does not wash out shape couplings" [R: `../b1_origin_scoping_2026-11-08/BRIEF.txt`
  l.27–28, two lines below the line cited above]. That already says the strong limit does not forget, and §0's
  "forgets its ultraviolet data quickly" should have been set against it.

## 2. The mechanism [I]

Write the quartic potential as V = c·I(φ) on W1's basis of invariants, and c = r ĉ.

- **One loop, scalars only.** 16π² dc/dt = ½ Gm(c, c), homogeneous of degree two. In the variable dτ = r dt/16π²
  the direction ĉ obeys an autonomous flow on the sphere, and ln r changes at the rate ĉ·β(ĉ).
- **Forgetting.** Between a scale where r = r₀ and one where r = r₁ the angular time is (1/a) ln(r₀/r₁). It grows
  without bound as r₀ → ∞ only if the trajectory stays in the cone, that is, in the basin of a stable infrared-free
  ray. Otherwise the angular time to the exit is fixed by the start's direction and does not depend on r₀
  (homogeneity). *(Corrected after refereeing, item 3. The first version said the direction reaches a sink "whatever
  it was at Λ_c"; that was wrong, and it means the whole mechanism reduces to whether a stable ray exists.)*
- **Two kinds of sink.**
  - An infrared-free fixed ray inside the cone of bounded potentials. The potential then keeps a fixed shape while
    its size decays like 1/ln. Gauge loops or a mass term break the symmetry along that shape's flattest direction.
  - A runaway ray. The trajectory leaves the cone of bounded potentials at a finite scale: a fluctuation-induced
    first-order transition (Coleman–Weinberg; Gildener–Weinberg), along the direction where the potential first
    turns negative [L: Iacobson–Amit 1981; Yamagishi 1981].
- **What the record already has.** B1 is a fixed ray with a = 2(n+8) = 272. Its linearisation has 32 unstable
  directions (eigenvalue 0.088 a), 4 weakly stable ones (1.059 a) and the ray itself (2 a). This was recomputed on
  9 Nov as a machinery check and agrees with GL-HS's instability.
- **Why strict K2 matters here.** K2 forbids the (4̄,1,2) boson, so the breaking field is the (10,1,3), and parity
  doubles it: 128 real scalars with the bidoublet. That multiplicity is what makes the flow fast, about
  (n+8)λ/8π² per e-fold. The same fact stops a Planck-scale boundary from reaching m_R (W1: V₄(D5) < 0 at m_R at
  1296 of 1296 points). Here it is the engine, not the obstacle.

## 3. What would count [I]

- **Success.** From generic starts in the cone, with gauge and Yukawa terms on, at least 95 % of trajectories end
  with D5 as the first flat direction, in every ensemble tested. Then (i) is an output of the premise, and B1 and
  λ_N leave the gauge-loop line's list. The same attractor then has to be put through GL's other tests: the light
  doublet, (ii), (iv), the parity-odd couplings that GL-NR needed and B1 switched off.
- **Count conserved.** The starts split between D5 and another orbit, and the split survives the strong limit. Then
  the premise needs a declared basin, which is one declared item again.
- **Excluded.** Generic starts end on one orbit that is not D5. Then a strongly coupled scalar sector without B1
  gives the wrong vacuum, and the compositeness door closes without the shape-blind premise.

## 4. Limits, stated before the run

- One loop. Near Λ_c the expansion is not under control (GL-C: BR-UNCONTROLLED), so "universal" can only mean up to
  powers of r(m_R)/r_max, with r_max the largest coupling the expansion allows.
- The measure on starts is a choice. The protocol uses two subspaces and four widths, and reports each.
- Content B2 without the (15,2,2). PQ was to be handled both ways; the verdict set has exact PQ only (the ensemble
  with PQ-charged quartics had no bounded start).
- It is generic to left–right-symmetric Pati–Salam with this content. The bundle enters through strict K2 only (S4).
- Michel's theorem [L] allows at most one stable fixed point of this kind. Runaway basins can coexist with it, as
  for cubic anisotropy with N > 4.

## 5. Result (10 November; refereed the same day, corrections applied)

**Verdict by the frozen rule: IRU-SPLIT, and kill K1 fires, by one start.** The framework does not supply (i).
Deviations D1–D11, results R1–R7, the caveats and the referee's correction block are below the marker of
`working/IRU_PROTOCOL.txt`. The referee's report is `working/referee_iru.txt` (1 MUST-FIX, 9 SHOULD-FIX, 7 MINOR);
what was done with each item is in `working/DISPOSITIONS_IRU.txt`.

- **No infrared-free fixed ray is stable.** Among the rays found (29, 99 and 556 solutions in the three subspaces)
  each has at least 7, 13 and 25 unstable directions. The referee adds: the flow is a gradient flow, and 3000 random
  starts in each subspace all end on runaway rays. So a generic flow runs away, and the transition is
  fluctuation-induced. [NUMERICAL; not a proof]
- **The runaway does not go to D5 in these ensembles.** In the verdict set (full flow, R = 10⁴, 24 starts in each
  of two ensembles) D5 is the first flat direction in 1 and 0 starts. The pure bidoublet takes 2 and 2; the other
  21 and 22 are spread over ten or more orbits, the commonest having both triplets and the bidoublet condensed. The
  referee certified all 47 non-D5 labels by an explicit negative direction before D5's zero.
- **Nothing is forgotten.** The scalar flow is homogeneous, so the path of the direction and its exit from the cone
  do not depend on R; R = 10⁴ only shortens the scale (x_exit scales as 1/R to 7 %). The 48-of-48 agreement is this
  identity, not a second test.
  - Before the exit the direction turns by 0.06 to 0.11 rad (median).
  - Near B1, where the flow is long, the 32 unstable directions share one exponent, so the shape of the departure
    is kept there too (GL-EB A1 has this for 248 fields).
  - The outcome is the start's. Without a stable ray the premise's mechanism has nothing to converge to.
- **A one-sided library screen is weaker than the labels.** Among the 24 accepted starts of each ensemble D5 is
  first among library directions in 3 and 0. The counts 6 of 100 and 3 of 100 quoted in the first version are over
  prescreen-pass draws, most of them outside the cone, and do not bound the rate.
- **What the verdict rests on.**
  - Two of the three frozen ensembles; the third had no bounded start. Both are in the PQ-neutral subspace.
  - 24 starts each: D5 in 1 of 48. The exact 95 % limits are 18 % and 12 % per ensemble and about 10 % pooled. K1
    fires by one start.
  - The rate belongs to these ensembles. The measure changes the bidoublet's own quartic by 12 to 33 times its
    shape-neutral value, and close to B1 the rate is not small: up to 3 of 12 in the natural metric at σ_M = 0.2
    (referee, beyond the protocol).
  - The fast exit search replaced the frozen minimiser. Against it, it placed 1 of 10 exits late; the frozen
    minimiser in turn misses the first flat direction of (E0, 1.0) #21 (referee). Neither is exhaustive. A late
    exit cannot hide a D5 (up to the bisection tolerance), and the five labels that decide the word are confirmed.
  - Part B stopped at 39 of 384 starts (D5 0); R = 30, the pattern (0.3, H) and the Planck-scale variant not run.
- **Reading.** As GL NOTE §6.3 already has it, D5 from gauge loops needs B1. What this test adds is the census of
  fixed rays in the 37-coupling space and the outcome for starts far from B1.
  - For starts as far from B1 as these the scalar terms decide before the gauge terms act, and they still decide
    at R = 0.01 to 0.1 (referee).
  - Close to B1 the outcome turns over to D5, which is B1's instability seen from the other side.
  - B1 stays a premise and no input moves.
