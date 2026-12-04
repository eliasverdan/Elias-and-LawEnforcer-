# Outreach memo: which signature-transition results would interest whom

*Draft, 13 Oct 2026, revised after the referee round. Nothing has been sent; contacting anyone is the
authors' decision. Each result is listed with its check ID in `../checks/` and its tier: P (proved) or V
(verified numerically).*

## Hertog, Janssen and Karlsson (Kontsevich–Segal–Witten criterion and the no-boundary state)

1. **Gravitons need more than allowability of the background (P/V; ST06).** On the KSW path g_θ the
   de Donder-gauge Einstein–Hilbert Gaussian converges on an x-independent slice iff Re F > 0 **and**
   Re(e^{−iθ}F) > 0. The second condition comes from the momentum factor.
   - The contour that rotates only the conformal mode against coordinate-real shifts diverges for θ > π/3.
     This holds in every covariant gauge we scanned.
   - Every convergent family ends on a slice where F/i is positive *semi*definite, so the geometric
     Lorentzian slice is never a limit.
   - The tetrad-real slice (conformal mode times i) converges, but only in Feynman–de Donder gauge.
   - This is consistent with Kontsevich and Segal's remark that their conditions do not cover other tensor
     fields. Whether a convergent local contour exists outside Feynman gauge is open.
2. **Higher derivatives (P; ST06.f, ST09.6b).**
   - In the single-field fourth-order formulation, Weyl² and the Jordan-frame R² conformal sector admit no
     local contour for θ ≥ π/2.
   - Second-order two-field formulations (Einstein frame, or Jordan with the auxiliary scalar) converge
     throughout.
3. **Convexity (P; ST05).** For a nondegenerate complex quadratic form, the slices with Re F > 0 are graphs
   (1 + iY)Γ₀ with ‖Y‖ < 1, a convex set. This is a standard Siegel-domain-type fact. Its use here: the
   Gaussian with the holomorphic volume form is contour-independent with no symmetry ansatz.
4. **Numerics (V; ST08).** Exact α = 1 (Starobinsky/E-model) saddles through 60 e-folds, in arbitrary
   precision.
   - The integrated zero-form test reproduces Janssen's 1 − A to 0.02% at N = 60.
   - The extremal curve, run at N = 2 and 6, agrees.
   - Allowability beyond 10 e-folds rests on these and is therefore supported, not proved.

## Juan Maldacena (no-boundary measure)

- **Exact-saddle confirmation of the preference for short histories (V; ST08.g).** With V₀ fixed by A_s,
  the weight favours 1 e-fold over 60 by e^{8.7×10¹¹}, and 2 over 60 by e^{6.6×10¹¹}.
- **A framework-specific measure does not change it (P/V; ST09.7).**
  - The density-weighted DeWitt measure is field independent in four dimensions.
  - One-loop power laws move ln|Ψ|² by at most about 10⁶.
  - The Mazur–Mottola sign is set by the same trace coefficient 1 + 4λ that defines the Pati–Salam branch;
    this is cited, not checked against his conventions.

## Walter van Suijlekom (spectral triples)

1. **Real structures along a complex-metric path (P; ST10).** The base Dirac operator
   e^{−iθ/2}γ⁰∂₀ + γʲ∂ⱼ admits J D J⁻¹ = λD only at θ ∈ {0, π}, in either of two settings:
   - for local J;
   - for any J at all on a compact torus. The argument is spectral multiplicity: the unit shell
     {e^{−iθ} ×2, 1 ×6} has no matching conjugate.

   But with the adjoint axiom J D J⁻¹ = −D†, natural for non-normal D, the standard J works at every θ. The
   question of which axiom is right for non-normal Dirac operators may interest him.
2. **KO bookkeeping (P; ST10.d).**
   - The Euclidean-end integration slice gives the total 4 + 6 ≡ 2, the noncommutative Standard Model value.
   - Geometry (6,4) and the positive contour (10,0) are Morita equivalent. This holds in every dimension
     n ≡ 0 mod 4; it is a consistency observation, not a selection of n = 4.
3. **Lorentzian spectral action (P; ST06.g).** On the KSW path, Tr e^{−tD²} is not defined as a trace for
   θ > π/2. A holomorphic continuation needs a cutoff that decays in the slit plane.

## Not for outreach (internal only)

- Result 6 and items 5–7 are generic to any model with a declared R² sector.
- The black-hole obstruction is already in Liu–Quintin–Afshordi (2411.19311 §6.2).
