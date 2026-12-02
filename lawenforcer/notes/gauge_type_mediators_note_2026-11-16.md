# Screen GTM: can gauge-type mediators give (iv) and the ordering? (16 November 2026)

*Author, 16 Nov, in reply to my two suggested tracks (a (6,2,2) mediator from SO(10) thresholds; a negative-norm
route): "lets do both!", then "Yes, referee it".*

- *Files: `working/gtm_check.py` and its output; `working/REFEREE.txt` with the referee's code in `working/referee/`;
  `DISPOSITIONS.txt`, which takes precedence over this note.*
- *Refereed once on 16 Nov: STANDS-WITH-CORRECTIONS, 2 MUST, 8 SHOULD, 7 MINOR, all accepted. The text below is the
  corrected version. Nothing outside this folder was edited.*
- *No brief was frozen. The verdict labels, the definition of row 2 and the choice of benchmark were all fixed after
  the record check, and the first MUST bit exactly there.*
- *Tags: [R] record, [C] computed here or by the referee, [I] inference.*

## 0. Short answer

- **Verdict: no input moves [I]. For (iv) with the ordering the question is UNDETERMINED, not closed.**
- **The record had most of both tracks already.** I had not checked before suggesting them.
  - *SO(10).* The author closed the SO(10) line on 30 Oct. Its creative round (refereed) has the X-vector threshold:
    the X-Casimir is 10, 7, 6 on the 126's sextet, the (15,2,2) and the decuplets, half this note's C_p. From a
    universal boundary above about 1.6 M_X it makes the sextet lightest, anti-D5 (l.77-82). Nearer M_X the sign is
    scheme-dependent and graded UNDETERMINED at one loop.
  - *Negative norm for the vacuum.* BIG's door H0a is CLOSED (tested) for the locks: they need a negative Euclidean
    kernel, and Lee–Wick and fakeon poles are timelike (BIG l.3964-3966, l.5043-5046). My statement that the
    negative-norm route "has never been pursued as a design problem" was wrong for input (i).
  - *Equal couplings.* Screen L120 already had gauge loops failing for every real boost weight when both sextets are
    present. New here is the form with unequal couplings.
- **The result** [C]. With compact weights of gauge type, one sign on both blocks, and both sextets as whole
  multiplets:
  - the compact sign is that of mass-independent running from a tachyonic boundary mass;
  - the su(2)_R weight must exceed half the su(4) weight: a_R > a₆/2, that is g_R² L_R > g₄² L₄;
  - one family: the boost weight has the opposite sign, in the window a₆ < p < a₆/2 + a_R;
  - three families, whole multiplets, symmetric (1,2,2) lightest: 2a₆ < p < a₆/2 + a_R, which needs g_R² L_R >
    3g₄² L₄.
- **The coupling condition depends on the boundary scale** [C, referee, one loop; leading log, I].
  - At m_R, α_R/α₄ = 0.906 with the record's two-loop inputs.
  - Above m_R the running is Pati–Salam: g_R = g₄ at 1.235 × 10¹⁵ GeV for the benchmark content, the spectral
    boundary.
  - With weights ∫α dt from m_R to the boundary, the condition fails by 5 % from the spectral boundary and holds, by
    up to 7 %, for boundaries above about 3 × 10¹⁶ GeV (2 × 10¹⁶ for two of the record's four contents).
  - The three-family whole-multiplet form needs a ratio above 3. The largest reached is 1.35.
- **What can supply a boost weight of the opposite sign** [R, I].
  - A negative-norm (6,2,2) vector [I].
  - Healthy X vectors from a universal boundary within about 0.6–1.0 M_X: scheme-dependent, UNDETERMINED at one loop
    (creative round l.81-83).
  - The declared complex 1728, on the 126 block: MODEL-BUILDING. Its action on the Dirac block is not computed.
- **SO(10) with one common sign fails at leading log in both readings** [C]: X vectors run over a shorter range, so
  p ≤ a₆. In the threshold-dominated regime p is far too large for the ordering when both sextets are present, which
  is the record's anti-D5 result.

## 1. The computation

Weights w = (s a₆, s a_L, s a_R, t p) on (su(4), su(2)_L, su(2)_R, (6,2,2)), with a, p ≥ 0 and signs s, t. A gauge
loop shifts a mass by g₄² C₆/2 + g_L² C_L/4 + g_R² C_R/4, which gives BIG's 11/2, 3/2, 13/2, 5/2. So gauge type is
a₆ : a_L : a_R = g₄² L₄ : g_L² L_L/2 : g_R² L_R/2. Channel vectors are those refereed in Screen L120.

| Case | Feasible signs | Conditions |
|---|---|---|
| One family, both sextets | s = −, t = + only | a₆ < p < a₆/2 + a_R |
| Three families, whole multiplets, symmetric (1,2,2) lightest | s = −, t = + only | 2a₆ < p < a₆/2 + a_R, so a_R > 3a₆/2 |
| Three families, whole multiplets, any (1,2,2) lightest (L120's definition) | s = −, both t | both need a_R > 3a₆/2 |
| Three families, fixed matrices, t = + | s = − | k′ = 8 − 4α₁₅ − 12α₁ > 0, p k′ > 8a₆, p < a₆/2 + a_R |
| Three families, fixed matrices, t = − (L120) | s = − | κ = −k′ > 0, p κ > 8a₆, p < a₆/2 + a_R |

The hand forms agree with direct tests, mine on random samples and the referee's on an exact grid with zeros and
boundaries. In the fixed-matrix rows a_R/a₆ > 8/|k′| − ½, which reaches ½ only at |k′| = 8. A top-dominated light
doublet with t = − needs a_R/a₆ > 3.5.

**Which (1,2,2) is lightest.** With the boost weight of opposite sign the lighter (1,2,2) is the family-symmetric one,
since B − A = +12p. It is the lightest Dirac multiplet only for p > 2a₆, row 2, which is never met. For
a₆ < p < 2a₆ the lightest whole multiplet is (15,2,2) ⊗ Λ² and (iv) fails. So L120's m_t = m_c problem is avoided only
in the fixed-matrix reading with k′ > 0.

**Other multiplets.** The 120's Majorana multiplets and the L-decuplet add nothing beyond a₆ > 0 and a_R > 0.

## 2. Limits

- **One sign on both blocks.** That is T3's (H2), and it means a tachyonic boundary mass on the Dirac block too. With
  opposite boundary-mass signs, healthy Pati–Salam loops order both pairs with no boost weight at all, and the portal
  couplings, larger than the Casimir split, then decide (iv) (BIG l.4660-4662).
- **Both sextets.** With one right-handed-only sextet there is no condition on a_R. One family then needs only t = +
  and p > a₆, and the coupling comparison does not apply. The record's benchmark is parity-complete.
- **Vector masses.** At D5, M_X = 1.05 M_WR and M_Z′ = 2.30 M_WR. The mass logs shift L_R − L₄ by about −0.1, the
  wrong way, against +0.3 to +2.3 needed at fixed couplings [C, referee; generator-averaged]. The running of the
  couplings above m_R decides the sign, not finite parts.
- **Not computed:** per-multiplet finite parts; two-loop Pati–Salam running; the m²(μ) factor inside the leading-log
  integral; two-step breaking.
- **The negative-norm vector.** It has the quantum numbers and the norm sign of the fibre's boost channel [I], but it
  is a declared massive vector, a different object from the so(6,4) gauging that the record closes. Whether a purely
  virtual treatment is consistent, and whether door H0a's reason (timelike poles) also blocks its mass shift, are
  untested.
- **Single sextet and SO(10) thresholds.** The leading-log bound covers the single-sextet reading. The
  threshold-dominated case does not, and is excluded only because an SO(10) completion contains both sextets [I].

## 3. What this leaves for "building a theory ourselves" [I]

- **For (i):** nothing new. The record closes positive fermion-trace functionals, redundancies and timelike
  negative-norm poles; a true ghost destabilises the vacuum.
- **For (iv) with the ordering:** two concrete, computable questions, both model-building.
  1. From a boundary above about 3 × 10¹⁶ GeV, with a boost weight in the window, do both orderings come out once the
     running masses and the portal couplings are included? The one-family window is narrow (a few per cent of a₆).
  2. Does any healthy source give the boost weight its needed sign at the needed size: X vectors near threshold, or
     the 1728 acting on both blocks?
  A pass would trade two declared signs for a boundary scale and a declared sector. It would not lower the count
  unless that sector is there for another reason.
- **A coincidence worth recording** [I, referee]: the record's X gauge box for the orientation needs the opposite
  inequality, g₄ > g_R on average, with its crossover at 4.0 × 10¹⁶ GeV (BIG l.2280, l.2432). The two conditions are
  nearly complementary in the boundary scale.
- **For (ii):** nothing here bears on it.

## 4. Proposed record lines (not applied)

1. SPEC J3, (iv)/ordering bullet: "16 Nov, Screen GTM (refereed once): with gauge-type compact weights of one sign on
   both blocks and both sextets, (iv) and the ordering need g_R² L_R > g₄² L₄ and, at one family, a boost weight of
   opposite sign in a₆ < p < a₆/2 + a_R. At leading log the coupling condition fails by 5 % from the spectral boundary
   and holds above about 3 × 10¹⁶ GeV. Sources of the boost weight: a negative-norm (6,2,2) vector, X vectors near
   threshold (UNDETERMINED), the 1728 (MODEL-BUILDING)."
2. S7, Remark 5.8: one sentence with the coupling condition.

## 5. Addendum, 16 Nov later: "compute it" (unrefereed)

*Author: "Yes, compute it", to "compute the full check from a high boundary, with running masses and portals?". Files:
`working/gtm_unified.py` and its output. Written after the referee read; not refereed.*

**What I offered was mostly not a new computation.** I checked the record after offering it.
- The Pati–Salam part, with the full set of quartic and portal couplings, is the record's gauge-loop line (6–11 Nov,
  refereed tests on boundaries from about 10¹⁵ to 10¹⁶ GeV, with no mass terms). There (iv) comes out wrong from the
  loops alone, and right only where fitted couplings accommodate the Higgs mass (BIG, Table `led:tab:inputs`, row
  (iv); Remark `sign:neutral`).
- With mass terms the portal couplings are free and larger than the Casimir split (BIG l.4660-4662). A run "with
  portals" therefore returns whatever the declared portals say. It tests nothing unless a premise fixes them.
- So the one piece that is both new and well posed is the coupling condition against the possible sources of the
  boost weight. That is what was computed.

**Result** [C, leading log, one loop; the record's four contents].
- R = ∫α_R dt / ∫α₄ dt must exceed 1. The one-family window for the boost weight has relative width (R − 1)/2.
- **(A) If Pati–Salam unifies at the crossing of g₄ and g_R** (0.95–1.44 × 10¹⁵ GeV), R < 1 for every boundary and
  every unified beta coefficient tried: 0.95 at the crossing, 0.97 a decade above, 0.98–0.99 three decades above.
  Below the crossing α₄ > α_R; above it both weights grow by the same amount.
- **(B) If Pati–Salam continues above the crossing**, R passes 1 near 3–4 × 10¹⁶ GeV. The window is then +0.1 % to
  +0.6 % at 4 × 10¹⁶ GeV, about 1 % at 10¹⁷ GeV and 3–5 % at the Planck scale.

**What follows** [I].
- The two healthy sources of the boost weight named by the referee, X vectors near threshold and the 1728, both belong
  to an SO(10) phase, which is case (A). So at leading log the coupling condition and a unified origin of the boost
  weight exclude each other.
- What is left is case (B) with a declared non-unified source: a (6,2,2) vector of negative norm, or something not yet
  named. Its weight must sit in a window a few per cent wide at most, from a boundary above about 3 × 10¹⁶ GeV.
- Caveat: in (A) the shortfall is 2–5 % of a log of about three e-folds, and the X-vector source lives exactly where
  finite parts matter. The referee's mass logs at D5 go the wrong way (−0.1), but per-multiplet finite parts at the X
  threshold were not computed. So (A) is closed at leading log only.
- No input moves. The route trades two signs for a boundary scale, a declared sector and a weight tuned to a few per
  cent: worse on the count than what it replaces.

**Revised reading of the screen:** for (iv) with the ordering, MODEL-BUILDING with a tuned window, not a lead.
