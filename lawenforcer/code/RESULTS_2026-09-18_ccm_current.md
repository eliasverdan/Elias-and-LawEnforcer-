# Results: the matter correction to the volume identity, its structure, and the frozen weak quantum (Q3c, 2026-09-18)

Non-canonical; no gate. Follows Q3b (RESULTS_2026-09-18_ccm_finite_dirac.md). Script `scripts/qg_q3c_ccm_current.py`; output `results/qg_q3c_output.txt`; numbers `results/qg_q3c_numbers.json`.

Algebraic facts worked out by hand before the run, to be certified by the script.
(F1) The J-real Hermitian Yukawa directions of the Euclidean (Chamseddine–Connes) form are iχ₊Γ(d), d ∈ V₋ real. As elements of C₊ they are vectors (fifth component zero), and K = [iχ₊Γ(d), Z] is built from the C₊ bivector d∧y, which vanishes iff y ∥ d. So for such a block every K-term vanishes at the points where Y = ±d̂ whatever the derivatives; this is why the Q3b alignment check came out zero, and it is not evidence for a closed form.
(F2) The J-real Krein-self-adjoint Yukawa directions of reading A are iΓ(d)γ_F = iχ₊Γ(d)·χ₋, the Euclidean directions multiplied by the weak chirality χ₋ = ω, the fifth generator of C₊. As elements of C₊ they are the bivectors d∧e₅. Then K ∝ y₅Γ(d) − (d·y)Γ(e₅) = Γ(k), a C₊ vector with k = y₅d − (d·y)e₅, which vanishes iff y ⊥ d and y₅ = 0 and does not vanish at y = ±d̂. So for reading A the exactness locus is not the Higgs pole; the Q3b interpretation "aligned with the Higgs direction" was drawn from the Hermitian block and does not carry over.

## FROZEN BLOCK (written before the run)

Q3c.0 (PASS/FAIL). The reading-A block D_dir1 lies in span{iΓ_bγ_F, b = 6..9} and the fst_check3 block lies in span{iχ₊Γ_b} (fit residuals < 10⁻¹⁰); K for the reading-A block equals Γ(k)-type (rank structure) and vanishes on the circle {y ⊥ d, y₅ = 0} and not at y = d̂.

Q3c.1 Frozen weak quantum (PASS/FAIL, the physical item). With the weak variations set to zero (dy_μ = 0) and generic colour variations, every K-term vanishes for every block (Hermitian, reading-A, Majorana; all orders k = 1..4; ≤ 10⁻¹²) at any point y, and T = ½ ε(y',dy') γ_M. Reason: the odd-k pieces then contain only colour variations, whose Clifford traces vanish for an odd number of colour gammas, and the even-k pieces vanish by the anticommutation argument of Q3b.2. Consequence if PASS: the identity with matter is exact wherever the weak quantum is constant, with the colour quantum carrying the volume.

Q3c.2 Colour independence (PASS/FAIL). With generic weak variations and the colour variations set to zero, the k = 1 coefficients of the reading-A block are unchanged (≤ 10⁻¹²). For the Hermitian block a cross term ∝ (∂Y'·∂Y') ∂(d·Y) is expected from the four-gamma trace tr(Γ_yΓ_dΓ_yΓ_{dy}) = −(d·dy); prediction, low confidence: the Hermitian block's k = 1 term changes when the colour variations are removed, the reading-A block's does not.

Q3c.3 Closed form (recorded either way). The k = 1 coefficient vectors c_σ (vector type for reading A, axial type for the Hermitian block) are fitted, over three random frames (twelve equations), to the five candidates
  W^ε_σ = ε^{σμνρ} ε_{ABCDE} k^A y^B dy^C_μ dy^D_ν dy^E_ρ (pullback of the interior product of the sphere volume form with k),
  W1_σ = Σ_μ (dy_μ·dy_μ)(k·dy_σ), W2_σ = Σ_μ (dy_μ·dy_σ)(k·dy_μ), X1_σ = Σ_μ (dy'_μ·dy'_μ)(k·dy_σ), X2_σ = Σ_μ (dy'_μ·dy'_σ)(k·dy_μ),
with k = y₅d − (d·y)e₅ for the reading-A block and k = d for the Hermitian block. Prediction: reading A is pure W^ε (relative residual < 10⁻⁸, the other coefficients zero); the Hermitian block is a combination of W1, W2, X1, X2 with no W^ε part. PASS iff the fit residual is < 10⁻⁸ for both.

Q3c.4 (INFORMATIVE). Sizes of the k = 1 coefficients for unit blocks and unit frames against the volume term at the same point, and the size on the exactness circle.

Decision rule. Q3c.1 decides the physical statement; Q3c.3 decides whether the current has a closed geometric form.

Not claimed: manifold statements; the size of the quantum of volume; that a wrapping map with a constant weak quantum exists on a given four-manifold (it forces the colour map alone to have Jacobian one, which restricts the manifold to a cover of the sphere by the authors' own one-sided argument).

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/qg_q3c_ccm_current.py`; output `results/qg_q3c_output.txt`; numbers `results/qg_q3c_numbers.json`)

After the first run two diagnostics were added, the decomposition of the reading-A block in the full bidoublet space and the currents of the two pure fibre-vector types; nothing else changed and all first-run numbers were reproduced (fixed seed).

Q3c.0 FAIL as frozen for the reading-A block, PASS for the Hermitian one, and informative. The identities iχ₊Γ_b = 1⊗Gp_b and iΓ_bγ_F = 1⊗Gp_bω hold. The Hermitian block is a pure C₊ vector (residual 3×10⁻¹⁶, coefficients equal to the fst_check3 direction). The reading-A block is not of the form iΓ(d)γ_F (residual 0.92): it is a combination of both fibre-vector types of the reading-A menu, Γ part (0, 0, −0.0163, −0.1621) and twisted part iΓγ_F (0, 0, −0.0588, 0.0348), residual 2×10⁻¹⁵; the real fibre vectors Γ_b are colour-odd C₊ vectors and their twisted partners iΓ_bγ_F are colour-even C₊ bivectors, and the eight together are exactly the colour-singlet bidoublet part of the menu (finite_wick_rotation.py). Hand fact F2 was therefore incomplete: reading A's neutral directions carry both types.

Q3c.1 PASS. With the weak variations set to zero, every K-term vanishes for every block (reading-A, Hermitian, Majorana, reading-A plus Majorana; k = 1..4; ≤ 1.2×10⁻¹⁶) at the generic point, at the pole and on the circle, and the γ_M coefficient equals ½ε(y',dy') = −0.105667 in all cases. The identity with matter is exact wherever the weak quantum is constant, with the colour quantum carrying the volume.

Q3c.2 PASS as predicted. The reading-A vector coefficients are unchanged when the colour variations are removed (difference 3×10⁻¹⁷); the Hermitian axial coefficients change (difference 0.56): the Hermitian current has colour–weak cross terms, the reading-A current has none.

Q3c.3 PASS, with exact closed forms.
- Reading-A block: c_σ = (1/6)·W^ε_σ(k) with k = y₅d₂ − (d₂·y)e₅ and d₂ the twisted (bivector-type) component, relative residual 4×10⁻¹⁵; the δ-type candidates alone leave a residual of 0.82. The pure bivector block iΓ(d)γ_F gives the same law, (1/6)W^ε(k) with residual 6×10⁻¹⁶, and the pure colour-odd vector block Γ(d) gives no current at any order (≤ 8×10⁻¹⁷) although its K is not small (‖K‖ = 7.9). So the current of reading A is the pullback by Y of the interior product of the sphere's volume form with the y-dependent vector k, sourced only by the twisted component of the Yukawa block; it vanishes on the circle {y ⊥ d₂, y₅ = 0} (7×10⁻¹⁷ there) and not at the pole (0.043).
- Hermitian block: c^axial_σ = (1/8)[Σ_μ(∂_μy·∂_μy) + Σ_μ(∂_μy'·∂_μy')] ∂_σ(d·y) + (1/12) Σ_μ(∂_μy'·∂_σy') ∂_μ(d·y), relative residual 8×10⁻¹⁶; the ε candidate alone leaves 0.76. It vanishes where the height function d·y is stationary, i.e. at the poles y = ±d̂.

Q3c.4. At the generic point with unit frames and unit blocks the reading-A current has size 0.014 against a volume term of 0.14; the Hermitian block of norm 9.1 gives 1.4.

## Verdict

The matter correction to the volume identity has a closed geometric form, and it is confined to the motion of the weak quantum. For reading A it is the vector current J = (1/6)Y*(ι_k vol_{S⁴}), k = y₅d₂ − (d₂·y)e₅, sourced by the chirality-twisted component of the Yukawa block only; the untwisted fibre-vector component and the Majorana line are invisible to the identity, and so is the colour quantum. Wherever the weak quantum is constant, the identity with the full Standard-Model finite Dirac operator is exact and the colour quantum alone carries the volume. Where the weak quantum moves, the correction is first order in the fermion masses over the scale of ∂Y. The Q3b interpretation that exactness requires alignment with the Higgs direction is withdrawn: it described the Hermitian (Chamseddine–Connes) block, whose current vanishes at the Higgs poles, whereas reading A's current vanishes on the circle orthogonal to the twisted Yukawa direction on the equator of the weak sphere.

Not claimed: manifold statements; the value of the quantum of volume; whether the two-sided equation admits solutions with a constant weak quantum on a given four-manifold (the one-sided obstruction of the authors applies).
