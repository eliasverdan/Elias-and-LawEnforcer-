# Results: which polarisations of the DeWitt form are Euclideanisations (Q4, 2026-09-18)

> **Banner, 16 Oct 2026.** Added after the fact: the frozen block and the results below are unchanged. Deleting this
> box and the blank line after it restores the bytes pinned in `results/manuscript_IX_baseline.json`.
> - **What stands: the rigidity theorem, for ultralocal data.** Within Q4's class (a Euclidean metric δ′ and the flip
>   of one negative line of G_δ′, one contour for every momentum), the data that give a polarisation of G_η are,
>   locally, exactly the observer family (Q4.4). Q1's R_phys = R_n holds for the ultralocal Gibbons–Hawking–Perry flip
>   of the trace.
> - **What does not: its physical reading.** Q4.5's "the Cartan datum is then forced, up to the choice of observer, by
>   the convergence of the gravitational path integral at quadratic order", and the verdict's "it is the observer's
>   Euclideanisation", do not survive gauge-covariant contours.
>   - The gauge-covariant (per-wave, Liu–Marolf–Santos) contour defines a polarisation only of the physical quotient
>     V/N_k, wave by wave.
>   - No polarisation of the fibre that preserves the gauge plane and induces it is an observer polarisation: η =
>     c_k − (2/c)kk with G_η(kk,kk) = c²/2 > 0, while every observer polarisation flips η (theorem CC05.e).
>   - Within ultralocal contours, the 13 Oct study had already shown that convergence does not select the Lorentzian
>     end plane (`notes/signature_transition_2026-10-13/NOTE.md`, ST05.g and ST06.d2–d4).
> - **What is left to the observer:** a time direction at spacelike momenta (the little-group obstruction).
> - Source: `notes/covariant_contours_2026-10-15/NOTE.md` §0 item 3, §4.4 and §5 (refereed; 45/45 checks).

Non-canonical; no gate. Follows Q1 of RESULTS_2026-09-18_qg_tests.md. Script `scripts/qg_q4_euclideanisation_map.py`; output `results/qg_q4_output.txt`; numbers `results/qg_q4_numbers.json`.

Question. Q1 showed that the observer Euclideanisation R_n (coordinate Wick rotation with respect to the observer n, then the Gibbons–Hawking–Perry flip of the trace direction of the Euclidean DeWitt form) is a polarisation of the Lorentzian DeWitt form G_η with stabiliser Pati–Salam, and that the observers give a 3-dimensional family inside the 24-dimensional space of polarisations. The question here is whether the remaining 21 directions are Euclideanisations of anything: is the observer family exactly the set of polarisations that arise from a convergent Euclidean contour for the quadratic gravitational action?

Why the Kontsevich–Segal criterion is not applied directly. The allowability condition Σ|arg λ_i| < π (equivalently Re(√det g · Λ^p g⁻¹) ≻ 0 for every p) is a condition on a complex background metric, derived from the convergence of the path integrals of p-form matter fields on that background. A Euclideanisation of the gravitational fluctuation is a real 10-dimensional contour Γ ⊂ V_ℂ through the background on which the fluctuation Gaussian converges; Γ is a linear space and contains h and −h, whereas the allowable set near a Lorentzian point is a cone, so no linear fluctuation contour lies in it, for any polarisation. Witten's observation that the full Gibbons–Hawking–Perry rotation of the conformal factor leaves the allowable domain (allowable only up to a conformal phase of π/8) is the same fact. So the criterion is calibrated (Q4.1) and the question is posed at the level at which it is well defined: the Euclideanisation map.

Definitions. A Euclideanisation datum is a pair (δ', S): a positive-definite metric δ' at the point (the endpoint of a complex rotation of the frame; the observer Wick rotations give δ_n = 2n⊗n − η in the mostly-minus convention), and a polarisation S of the Euclidean DeWitt form G_{δ'} (inertia (9,1)), i.e. the choice of the negative line ℝv, G_{δ'}(v,v) < 0, that is rotated by i; on the contour Γ = v^⊥ ⊕ iℝv the form G_{δ'} is real and positive, so every such datum gives a convergent Gaussian. The Euclideanised positive form is Q(δ',S) = G_{δ'}(S·,·), and the datum is a Euclideanisation of the Lorentzian form if R = G_η⁻¹Q is a multiple of a polarisation of G_η, i.e. R² ∝ 1. The Gibbons–Hawking–Perry datum of the observer n is (δ_n, trace flip); Q1 showed that it gives R_n.

## FROZEN BLOCK (written before the run)

Q4.1 Calibration of the Kontsevich–Segal criterion (INFORMATIVE, no pass/fail). Σ|arg λ_i| along the Wick rotation g_θ = diag(−e^{−2iθ}, 1, 1, 1) (mostly-plus) decreases from π at θ = 0 to 0 at θ = π/2: allowable for all θ ∈ (0, π/2]. Along the conformal rotation e^{2iφ}δ of the Euclidean metric it equals 8|φ|: allowable iff |φ| < π/8, so the full Gibbons–Hawking–Perry rotation φ = π/2 is outside (Witten). Along the Lorentzian conformal direction (1 + is)η it equals π + 2 arctan|s| for both signs of s: immediately outside. The p-form form of the criterion agrees with the angle form on these families.

Q4.2 Euclidean-side contour family, fixed observer (PASS/FAIL). For S = flip of v_φ' = cos φ' δ̂ + sin φ' û (δ̂ the unit trace direction, û the G_δ-positive unit direction of the (h₀₀, s) block; these are the SO(3)_n-invariant polarisations of G_δ, |φ'| < 45°), R = G_η⁻¹ G_δ S satisfies R² = 1 iff φ' = 0. Analytic reason (2×2 block; unit-determinant positive forms as the hyperbolic plane): the Euclidean flips trace the geodesic through the identity in the direction of the reflection σ(30°), the norms G_η(R·,·) of the G_η-polarisations trace the geodesic in the direction σ(−30°) (the reflection anticommuting with G_η|block = σ(60°)); two distinct geodesics through a point meet only there. Prediction: ‖R² − 1‖ has a simple zero at φ' = 0 and is of order 1 away from it; for random S on the full 9-dimensional hyperboloid ‖R² − 1‖ = O(1). PASS iff both.

Q4.3 Euclidean-metric family, Gibbons–Hawking–Perry flip fixed (PASS/FAIL). For δ' = δ_n with random observers n, R = G_η⁻¹|G_{δ_n}| satisfies R² = 1 (control, 10⁻¹⁴). For random positive-definite δ' not of the form cδ_n, R² is not a multiple of 1: ‖R²/(tr R²/10) − 1‖ = O(1); in particular the isotropic spatial rescaling diag(1, b, b, b) gives R² equal to b⁻⁴ on the traceless-spatial block and b⁻² on the shifts. PASS iff both.

Q4.4 Local rigidity (PASS/FAIL, the decisive item). In the 20-dimensional redundant parametrisation (δ' ∈ Sym(4), v ∈ V), the Jacobian of F(δ', v) = R² − (tr R²/10)·1 at (δ, δ̂) has a kernel of dimension exactly 5: the two scalings (of δ' and of v) and the three boosts. A larger kernel would signal additional Euclideanisations near the observer one. PASS iff dim ker = 5 with a clear singular-value gap.

Q4.5 Consequence (no computation). If Q4.2–Q4.4 pass, the polarisations of the Lorentzian DeWitt form that are Euclideanisations of the quadratic gravitational action form exactly the observer family, and the 21 non-observer directions of the polarisation space are not Euclideanisations for any choice of Euclidean metric and convergent contour. The Cartan datum is then forced, up to the choice of observer, by the convergence of the gravitational path integral at quadratic order.

Decision rule. Q4.4 decides. If the kernel is larger than 5, the extra directions are reported and identified (which blocks they mix) and Q4.5 is withdrawn.

Not claimed: anything beyond quadratic order; anything about the interacting contour; a derivation of the gauge connection.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/qg_q4_euclideanisation_map.py`; output `results/qg_q4_output.txt`; numbers `results/qg_q4_numbers.json`)

One defect was found and fixed between the first and the reported run: in Q4.3 the first version took the modulus |G_{δ'}| in the e₀ frame (an eigen-decomposition in the fixed component basis), which is not the Gibbons–Hawking–Perry flip for a boosted observer; the flip is the G_{δ'}-orthogonal reflection in the trace direction of δ', which is frame independent and is what Q4.4 always used. With the wrong modulus the observer control gave 8×10²; with the reflection it gives 2×10⁻⁷. Nothing else changed, and Q4.1, Q4.2 and Q4.4 were identical in both runs.

Q4.1 (INFORMATIVE), as stated in the frozen block. The Wick rotation is allowable for θ ∈ (0, π/2] (Σ|arg| = π − 2θ) and not at θ = 0; the Euclidean conformal rotation is allowable iff |φ| < π/8 (Σ = 8|φ|; φ = 0.383 allowed, 0.403 not); the Lorentzian conformal direction never (π + 2 arctan|s| for both signs of s); the imaginary shift direction, which lies in every observer contour, is not allowable for either sign (worst Hermitian eigenvalue −0.05 in the one-form condition). The p-form and angle forms of the criterion agree wherever both apply. So the criterion cannot select among fluctuation contours, as argued in the preamble.

Q4.2 PASS. On the (h₀₀, s) plane G_δ has eigenvalues ±1 with the trace as its negative direction. The SO(3)_n-invariant flips give ‖R² − 1‖ = 0 at φ' = 0, 4.9×10⁻⁴ at φ' = ±10⁻⁴ rad (a simple zero, slope 4.9 per radian), 0.45 at ±5°, 1.0 at ±10°, 11 at ±30° and 112 at ±40°, where G_δ(v,v) → 0⁻. Twenty random negative lines of G_δ give ‖R² − 1‖ between 0.45 and 9.1 (median 2.5).

Q4.3 PASS. Ten random observers with rapidity up to 2: ‖R² − 1‖ ≤ 1.7×10⁻⁷ (rounding at large boosts, where the components of δ_n reach cosh 4 ≈ 27). Twenty random unit-determinant positive metrics: ‖R²/μ − 1‖ between 6.1 and 60 (median 18). The isotropic spatial rescaling diag(1, b, b, b) gives R² with eigenvalues b⁻⁴ (×5), b⁻² (×3) and two others (1.92 and 8.33 for b = ½; 0.120 and 0.521 for b = 2), as predicted for the first eight.

Q4.4 PASS. The Jacobian of F at the observer datum has singular values 5.04 (×6), 3.55 (×6), 3.16 (×3) and then 1.6×10⁻¹⁰ (×5): a kernel of dimension exactly 5 with a gap of ten orders of magnitude. The five expected kernel vectors (the two scalings and the three boosts) lie in the numerical kernel with residual 0 to eight digits, and F along the boost family at rapidity 10⁻³ is 1.5×10⁻¹⁵. No extra kernel directions.

Q4.5 holds.

## Verdict

The polarisations of the Lorentzian DeWitt form that are Euclideanisations of the quadratic gravitational action are exactly the observer ones. Locally this is a theorem: the rank computation of Q4.4 shows that the zero set of the defect map near the observer datum is the three-parameter observer family, and on the rotation-invariant subfamily it is the geodesic argument of the frozen block. Globally, random sampling of both the Euclidean metric and the contour finds nothing else. The 21 non-observer directions of the 24-dimensional space of polarisations are polarisations that no Wick rotation and no convergent Euclidean contour produce. Together with Q1 this fixes the Cartan datum of the programme up to the choice of observer: it is the observer's Euclideanisation, and Pati–Salam is its stabiliser. The Kontsevich–Segal criterion plays no part in the selection; it was calibrated and found, as expected from Witten's analysis, to constrain backgrounds rather than contours.

Not claimed: anything beyond quadratic order (the interacting contour); a global proof of uniqueness (local rigidity plus sampling); anything about the gauge connection.
