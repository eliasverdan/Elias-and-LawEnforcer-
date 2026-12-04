# Scoping note: does the construction fix the direction of the gravitational Wick rotation? (24 September 2026)

*Scoping only.*
- *Nothing here has been computed, and no decision rule is frozen.*
- *If the question is pursued, a decision rule should be frozen first, as for the other tests.*
- *Companion to `RESULTS_2026-09-24_planck_scale_tests.md` (frozen 24 Sep; drafted as
  `PROTOCOL_DRAFT_2026-09-24_planck_scale_tests.md`).*

## The question

Quantum cosmology weights a de Sitter phase with vacuum energy density V in one of two ways:
- **No-boundary** (Hartle–Hawking 1983; Baum 1983 and Hawking 1984 for Λ).
  - P ∝ exp(+24π² M̄_Pl⁴/V).
  - A small positive V is favoured.
- **Tunnelling** (Linde 1984; Vilenkin 1984, 1986).
  - P ∝ exp(−24π² M̄_Pl⁴/V).
  - A large V is favoured.

The two differ by the sign with which the four-sphere's Euclidean action, −24π² M̄_Pl⁴/V, enters the exponent. Which
sign a path integral gives depends on how its gravitational integration contour is rotated, and that is still argued
over:
- **Gibbons, Hawking and Perry (1978):** rotate the conformal factor to make the Euclidean action bounded below.
- **Halliwell and Louko (1989):** the lapse contours of de Sitter minisuperspace, and which weight each gives.
- **Feldbrugge, Lehners and Turok (2017, arXiv:1703.02076):** the Lorentzian integral (lapse on (0, ∞), evaluated by
  Picard–Lefschetz theory) gives the tunnelling weight.
- **Diaz Dorronsoro, Halliwell, Hartle, Hertog and Janssen (2017, arXiv:1705.05340):** a different contour gives the
  no-boundary weight.

**Question.** Does anything in the construction fix that orientation?

## Why it matters here

- **It is our own input.** It is the one question about the cosmological constant on which the construction has an
  input of its own: it already fixes the Euclidean real form of the quadratic gravitational path integral (next
  section).
- **A no-boundary answer would help.** The smallness and the sign of Λ would become a consequence, as a probability
  weight, though not its value. The monolith found the same limit for Hartle–Hawking
  (`canon/CURRENT_STATE_LEDGER.md` §4, entry 184).
- **A tunnelling answer would cost Q its motivation.** Coleman's wormhole argument (Nucl. Phys. B 310 (1988) 643)
  motivates the multiple-point principle of test Q, and it needs the no-boundary sign. A tunnelling answer would take
  that motivation away inside the construction.

## What the construction already supplies

- **Observer Euclideanisation.** Sources: Reading A Prop. 2.1, `paper_reading_A/sec2_fibre.tex`, label `prop:euclid`;
  `RESULTS_2026-09-18_qg_tests.md` Q1; restatement Rem. `rem:lambda`.
  - The physical Euclideanisation is the time Wick rotation followed by the Gibbons–Hawking–Perry rotation of the
    conformal direction.
  - At λ = −½, R_n = G_η⁻¹Q_E is a polarisation of the DeWitt form.
    - Its negative space V₋ is spanned by the three shifts and the conformal mode.
    - Its positive space V₊ is spanned by the five traceless spatial modes and the lapse-like mode diag(1, ⅓, ⅓, ⅓).
    - Its stabiliser is so(6) ⊕ so(4), Pati–Salam.
  - Closed FLRW minisuperspace lives in the (h₀₀, s) plane, and there R_n mixes the lapse u₁ = diag(1,0,0,0) with the
    spatial trace u₂ = diag(0,1,1,1)/√3.
    - Its −1 eigenvector is the conformal mode u₁ − √3u₂; its +1 eigenvector is u₁ + u₂/√3.
    - So the construction's Euclidean slice is neither "rotate the lapse" nor "rotate the scale factor".
- **Finite Wick rotation.** Source: Reading A Prop. `prop:wick`, `sec4_lorentzian.tex`.
  - χ₋ = Γ₆Γ₇Γ₈Γ₉, the Clifford lift of R_n, maps the Lorentzian finite Dirac operators onto the Euclidean ones by
    multiplication.
  - Part (iii) notes that the continuous rotation V₋ → iV₋ alone does not preserve J-reality. The finite Wick
    rotation is an involution, not a path.
- **Kinetic signs.** Sources: Reading A Prop. `prop:signs`, `sec7c_join.tex`; Q2 of 18 Sep.
  - The de Donder quadratic form is ½k²G_{−1/2}.
  - Gravity's kinetic sign on the fibre is the West-coast form and matter's the East-coast form. Q_E agrees with
    gravity on V₊ and with matter on V₋.
  - The matter Krein form treats the conformal mode as spacelike, while DeWitt's canonical time is the conformal mode.
    What is invariant is their relative sign, and it is opposite.

## What is not yet determined

A polarisation fixes the real slice the contour ends on, not the direction in which it is rotated to get there.
- Turning V₋ by e^{+iθ} or by e^{−iθ}, with θ running from 0 to π/2, reaches the same Q_E.
- Whether that orientation decides the lapse contour, and with it the weight, is part of the question.

## Three ways the construction might fix it

1. **so(4) covariance.**
   - The stabiliser's so(4) acts absolutely irreducibly on V₋ (its complexification is the (2,2)). So a rotation that
     commutes with the stabiliser is a single phase on all of V₋.
   - The shifts' phase is set by the time Wick rotation: t → −iτ, from the Feynman iε.
   - If the rotation must commute with the stabiliser, the conformal mode therefore has to turn in the same direction as
     the shifts.
2. **The relative gravity–matter sign.**
   - Linde's proposal amounts to rotating gravity opposite to matter.
   - Prop. `prop:signs` and Q2 fix the relative sign of the gravitational and matter quadratic forms on each block.
   - Whether that forces equal or opposite orientations is a direct question.
3. **Nothing.**
   - Prop. `prop:wick`(iii) suggests the finite data see only the involution χ₋, up to sign, and not a path.
   - Then the orientation is an input, like the vacuum.

## Minimal first calculation

1. Place closed FLRW minisuperspace with Λ (lapse N, scale factor a) in the (h₀₀, s) plane of the fibre.
2. Impose candidate 1, and separately candidate 2, as a condition on the deformation from the Lorentzian contour to Q_E.
3. Identify which Halliwell–Louko lapse-contour class results, and compute the semiclassical weight: no-boundary,
   tunnelling, or not fixed.
4. Check that matter gets a convergent Euclidean action under the same rotation: one scalar, and the finite fermions
   with the kinetic signs of `prop:signs`.
5. Beyond minisuperspace: check whether the perturbation argument of Feldbrugge, Lehners and Turok applies to the
   selected contour.

## Possible outcomes

| outcome | meaning |
|---|---|
| no-boundary | The smallness and sign of Λ follow as a weight, not its value. Coleman-type reasoning, and with it the motivation for Q, gets a footing inside the construction. |
| tunnelling | Large Λ is favoured. This is no help with the cosmological constant, and Coleman-type selection loses its footing here. |
| undetermined | The construction fixes the real form only, and the orientation is a declared input. |

Prior: undetermined about 50 %, no-boundary about 25 %, tunnelling about 25 %.

## Limits

- Euclidean quantum gravity is contested, and so are wormhole arguments and Coleman's mechanism.
- Minisuperspace is a truncation.
- Even the best outcome gives a probability weight for Λ, not its value, and says nothing about the vacuum shape.
- The question is independent of tests P and Q, which do not use Λ.

## Cost

A short analytic study with a small numerical check: roughly a day. No engine work.
