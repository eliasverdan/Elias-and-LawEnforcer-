# Extending "Which metric on the space of metrics?" — directions A–F

*15 October 2026. Working report on the third version of the paper (12 Oct 2026). Exploratory and not yet refereed.
Nothing in the paper has been changed.*

## Files and verification

| file | contents |
|---|---|
| `gm_extension_checks.py` | single script, sections A–F; `python gm_extension_checks.py [A B C D E F]` |
| `gm_extension_checks_log.txt` | full run: **148/148 checks pass** (A 28, B 32, C 24, D 38, E 18, F 8), about 8 minutes |
| `literature_C_F_report.txt`, `literature_D_report.txt` | literature notes from two delegated searches. I spot-checked their key claims; items they mark `[NV]` or `[ATTRIB]` are second-hand |

Each check is tagged with its method:
- `[exact (mod p + witness)]`: the rank of an integer or Gaussian-integer system modulo a prime bounds the solution space from above. An explicit solution, checked exactly, bounds it from below.
- `[symbolic]`: sympy identities in symbolic variables.
- `[exact at random rational points]`: rational-function identities evaluated exactly at sample points.
- `[numerical]`: floating point, with the tolerance stated.

Coverage: every algebraic claim was checked in n = 3, 4 and 5. Each was checked in at least two signatures, among Lorentzian (1,n−1), split (2,2) and (2,3), and Euclidean (n,0), unless the claim is signature-specific. Exceptions:
- E1 (the direct curvature computation) was run for n = 3 and 4 only, on spheres and hyperbolic spaces.
- D3 (gravitino) uses the n = 4 Dirac matrices only.
- D7 (Hořava) uses spatial d = 2, 3, 4.

**Conventions** are the paper's:
- G_λ(h,h′) = tr(g⁻¹hg⁻¹h′) + λ tr(g⁻¹h) tr(g⁻¹h′), and k⊙ξ = k⊗ξ + ξ⊗k.
- Q_k(h) = −½⟨k,k⟩(trH² − t²) + ⟨kh,kh⟩ − t h(k,k) is the Fierz–Pauli (FP) symbol.
- The (P) gauge condition is N_k^⊥ = {h : F_k(h) = 0}, where F_k(h) ∈ T is the vector ζ ↦ G_{−1/2}(k⊙ζ, h) = 2(kh − ½tk)(ζ).
- Liu–Marolf–Santos (LMS) use α = 2λ and d = n (verified in their source; B4).

## Summary of outcomes

| | question | outcome | status |
|---|---|---|---|
| **A** | Fierz–Pauli from (P)? | **Yes, without Lorentz covariance:** gauge invariance + minimality in the (P) gauge ⇒ FP(g), G_{−1/2}, the Feynman weight and g's light cone. Under the brief's covariant assumptions the result is true but trivial. | new (elementary), proved, checked |
| **B** | Explain the LMS window | **Not accidental.** Both are the Schur complement of G_λ over a gauge plane N_k. The window is exactly where the LMS rule converges at the level of the principal symbol. λ = −½ is the unique isotropic point (ρ = 1). The direction "agreement ⇒ window" is proved; "window ⇒ agreement" rests on LMS's numerics. | new, proved at symbol level |
| **C** | Holomorphic (P), contours | Holomorphic (P) holds for any complex metric and gives G_{−1/2} in Euclidean signature. It does **not** pick a contour. It reproduces only the gauge-invariant form of the Gibbons–Hawking–Perry (GHP) rotation. KSW does not reduce to (P)'s structure. | C2 new (elementary); contours: negative |
| **D** | (P) in other gauge theories | Fronsdal: unique (new characterisation of a known metric). Yang–Mills, gravitino: vacuous. Unimodular (TDiff): vacuous; WTDiff: λ = −1/n (known value). Weyl × Diff: no solution. **Quadratic and infinite-derivative gravity: (P) plus minimality ⟺ the BGKM condition a = c (degenerate Stelle, m₀ = m₂).** Hořava: not formulable. | mixed; D6 reading new |
| **E** | Beyond the symbol | The (P)-gauge closure holds for the full operator on Einstein backgrounds (known). The O(Λ) terms are not G_{−1/2}-isotropic. **On Sⁿ the LMS gauge-positivity fails for every λ in the window (the conformal-Killing modes).** (P) constrains curvature corrections to the field-space metric. | E5, E6 new; rest known |
| **F** | Is λ observable? | **No, on shell.** λ enters only through local terms and off-shell structures. Every argument that singles out −½ is a form of the closure premise. The sign of 1+nλ shows up only in contour and phase prescriptions. | known + small extensions |

---

## A. Reversing the closure: Fierz–Pauli from (P)

**Question.** Is the FP symbol the unique gauge-invariant symbol Q_k that becomes ⟨k,k⟩ × (fibre metric) when gauge-fixed with (P)'s gauge N_k^⊥? Which assumptions are needed?

**Theorem A (reverse closure).**
- *Setting.* g is nondegenerate, of any signature, and n ≥ 3. U is a nonempty open set of non-null covectors. For k ∈ U, Q_k is a bilinear form on V; nothing is assumed about its symmetry, its Lorentz covariance, its locality or its dependence on k. W is a bilinear form on T. It may depend on k with homogeneity degree 0. G is a k-independent bilinear form on V.
- *Hypotheses.* For all k ∈ U, h, h′ ∈ V and ξ ∈ T*:
  - (i) Q_k(h, k⊙ξ) = 0 (gauge invariance);
  - (ii) Q_k(h,h′) = ⟨k,k⟩ G(h,h′) + W(F_k h, F_k h′) (minimality in the (P) gauge).
- *Conclusion.* W = b·g with b constant, G = −2b·G_{−1/2}, and Q_k = 4b·Q_k^{FP}.

*Proof.*
1. By identity (∗) at λ = −½, F_k(k⊙ξ) = 2⟨k,k⟩ξ^♯: the ghost of N_k^⊥ is minimal.
2. Put h′ = k⊙ξ in (ii) and use (i). This gives G(h, k⊙ξ) = −2W(F_k h, ξ^♯) = −2G_{−1/2}(h, k⊙ω_kξ), where ω_k: T* → T* is defined by W.
3. Let A be the endomorphism with G = −2G_{−1/2}(·, A·). Then A(k⊙ξ) = k⊙ω_kξ. Since k⊙ξ = ξ⊙k, for independent k, ξ ∈ U we get k⊙ω_kξ = ξ⊙ω_ξk.
4. Evaluate both sides on x ∈ ker k ∩ ker ξ, which exists because n ≥ 3. This gives ω_kξ ∈ span(k, ξ), and then ω_kξ = cξ and ω_ξk = ck with the same c.
5. A linear map with an open set of eigenvectors is scalar, so ω_k = c·1 with c constant on U.
6. The k⊙ξ span V, so G = −2bG_{−1/2}. Substituting in (ii) gives b[−2⟨k,k⟩G_{−1/2} + g(F,F)] = 4bQ^{FP}. ∎

**What is needed and what is not.**
- *Needed:*
  - n ≥ 3;
  - gauge invariance in one argument;
  - a k-independent fibre form G;
  - a gauge condition whose ghost is minimal. The proof uses (P) only through F_k(k⊙ξ) = 2⟨k,k⟩ξ^♯, which is Theorem 3.2(b).
- *Not needed:*
  - Lorentz covariance, locality or polynomial dependence on k. Q is determined by (ii).
  - Second order: it is derived.
  - Symmetry of Q, G or W.
  - The Feynman weight: it is derived (W = b g).
  - The signature. In Euclidean signature (P) itself is vacuous, but its gauge N_k^⊥, de Donder, is still defined as the G_{−1/2}-orthogonal complement.

**Further results.**
- **A2.** Replace N_k^⊥ by the G_λ-orthogonal gauge. Then the system has a nonzero solution only at λ = −½: dimension 0 at seven other values of λ, in five signatures. The reason is that the ghost F^λ_k(k⊙ξ) = 2⟨k,k⟩ξ + (2+4λ)⟨k,ξ⟩k is not minimal. So the reverse closure itself selects λ = −½.
- **Metric-free form (A3, checked for non-diagonal integer M of every inertia in n = 3, 4).** Replace g by any nondegenerate M in F_k and in ⟨k,k⟩. Then Q = 4b·Q^{FP}[M] and G = −2bG^M_{−1/2}.
  - *Proof sketch, general version.* Suppose a first-order gauge condition L_k has a minimal ghost L_k(k⊙ξ) = Φ(k)m(ξ), Q is gauge invariant, and Q_k − W(L_k,L_k) = Φ(k)G.
  - Then G(k⊙η, k⊙ξ) = −Φ(k)W(mη, mξ).
  - Theorem 3.2(b) then gives G ∝ G^{M}_{−1/2} with M ∝ W(m·,m·), Φ ∝ M(k,k), L the M–de Donder gauge, and Q ∝ FP[M].
  - So "double minimality" (gauge-fixed operator and ghost) determines the symbol *and* the metric. Only the special case L = M–de Donder was checked by computer.
- **A4, the size of the problem without covariance.**
  - In n = 4, the gauge-invariant quadratic-in-k symbols with no covariance assumed form a **10-dimensional** space, exactly. It is spanned by FP(g′) for metrics g′, i.e. the forms εε kk hh X with X ∈ Sym²T.
  - This matches the gauge-invariant mass-dimension-4 class s⁽⁴⁾ of Kostelecký–Mewes, which has (d−3)(d−2)(d+1) = 10 components (PLB 779 (2018) 136, arXiv:1712.10268, Table 1). That class contains the Lorentz-violating operators.
  - Theorem A selects X ∝ g. **Minimality in the (P) gauge therefore fixes the graviton's characteristic cone to be the light cone of g.**
  - In n = 3, gauge invariance *alone* already forces FP: the space is 1-dimensional, because the 3-d linearized Einstein symbol is metric-free.
- **A5.** With Lorentz covariance, gauge invariance alone fixes the FP ratios (1, −1, −2, 2). Property (ii) is then redundant.

**Literature.**
- Covariant uniqueness of the massless spin-2 Lagrangian is classical: Fierz–Pauli 1939; van Nieuwenhuizen, NPB 60 (1973) 478 (INSPIRE-verified).
- The 10-component class appears in Kostelecký–Mewes, as above.
- Not located: the non-covariant reverse closure, the A2 selection, and the double-minimality corollary.

**Status.** New, elementary, proved; checked in A1–A5 (28 checks).
**Next step.** E2 shows that the closure persists for the full operator on Einstein backgrounds. A "curved Theorem A" would replace ⟨k,k⟩ by Δ_L and ask whether gauge invariance plus minimality fix the curvature couplings.

---

## B. The Liu–Marolf–Santos window

**Question.** Is "path-integral stability agrees with thermodynamic stability" equivalent to the reduced supermetric of Prop. 6.1 being indefinite, with the lower endpoint at the lapse-block degeneration?

**LMS, read in full from the arXiv source.**
- **Conventions.**
  - G^{abcd}_α = ½(gg + gg + α gg), so α = 2λ (B4). d is the bulk spacetime dimension.
  - Their inverse parameter ᾱ = −2α/(2+dα) is twice the paper's co-metric coefficient −λ/(1+nλ).
  - Their relation for L_α (§2.1) is the paper's Prop. 7.6 (B4).
- **The rule (§2.2).**
  - The fluctuation operator L_α is defined by S⁽²⁾(h) = (h, L_αh)_{G_α}.
  - Negative-norm eigenvectors, and the imaginary parts of complex ones, are Wick-rotated.
  - A saddle is stable iff every eigenvalue has Re > 0.
- **Gauge (§3.2).**
  - The slice is W^⊥, the G_α-orthogonal complement of the pure-gauge modes: ∇^ah_ab + ½α∇_bh = 0.
  - The gauge operator is G = P†P = −[∇² + Ric + (1+α)∇∇·]. Its symbol is k² + (1+α)kk = ½G_λ(k⊙·, k⊙·) (B4).
  - G is positive for α > −2 (when Λ ≤ 0) and hyperbolic for α < −2.
  - Their spherical gauge-mode ODE and eigenvalue law λ_α = (2+α)λ_{−1} − 2(1+α)(d−1)/ℓ² were reproduced exactly from the covariant operator, d = 3, 4, 5 (B5). I refer to their equations by TeX labels: my counted equation numbers did not match theirs.
- **Results.**
  - Agreement holds for α ∈ (−2, −2/d). This is d = 4 numerics, with d = 3 and d = 5 spot checks.
  - The rule fails for α > −2/d, where G_α is positive definite.
  - It also fails for α < −2: a gauge mode changes norm sign and a physical mode is forced through zero (their §4.2).

**Theorem B (Schur complement over a gauge plane).** Let g have any signature, n ≥ 3, k non-null and λ ≠ −1.
1. G_λ(k⊙ξ, k⊙η) = 2⟨k,k⟩⟨ξ,η⟩ + (2+4λ)⟨k,ξ⟩⟨k,η⟩. Relative to ⟨,⟩ it has eigenvalue 4(1+λ)⟨k,k⟩ along k and 2⟨k,k⟩ on k^⊥. This one object is:
   - for k = u^♭, the lapse/shift block of Prop. 6.1;
   - for Euclidean k, LMS's gauge operator;
   - in general, the ghost symbol of the G_λ-orthogonal gauge.
2. **The Schur complement R_k of G_λ over N_k** is tr(γ⁻¹sγ⁻¹s′) + (λ/(1+λ)) tr(γ⁻¹s) tr(γ⁻¹s′). Here s = h|_{ker k} and γ = g|_{ker k}. Equivalently, R_k is G_λ restricted to LMS's slice N_k^⊥(λ).
   - Checked symbolically in λ (B1) for Euclidean k in n = 3, 4, 5, timelike and spacelike k in (1,3), and k in (1,2), (1,4), (2,2), (2,3).
   - For timelike k this is Prop. 6.1(ii). **Prop. 6.1 therefore holds for every non-null k in every signature.**
3. **The gauge-invariant Einstein–Hilbert symbol on V/N_k is the ADM form:** Q_k = −½⟨k,k⟩[tr(γ⁻¹sγ⁻¹s′) − tr(γ⁻¹s) tr(γ⁻¹s′)] (B2).
4. The pencil (Q_k, R_k), which is the principal symbol of LMS's L_α on the slice, has two generalized eigenvalues (B3, B3′):
   - −½⟨k,k⟩ on the k-transverse traceless modes, with multiplicity n(n−1)/2 − 1;
   - −½⟨k,k⟩ρ on the k-transverse trace, where **ρ = (2−n)(1+λ)/(1+nλ)**.

   The Euclidean action has symbol S⁽²⁾ = −½Q_k, which is positive on gravitons. Its eigenvalues are ¼|k|² and ¼|k|²ρ, so the rule is stable for this wave iff ρ > 0.
5. ρ > 0 ⟺ −1 < λ < −1/n ⟺ R_k is indefinite ⟺ α ∈ (−2, −2/n). **ρ = 1 ⟺ λ = −½.**

*Proof.*
- (2) is the block-inverse identity of Prop. 6.1(i), completed exactly as in its proof: the "shifts" decouple and the "lapse" block is 1+λ. Nothing in the computation uses the sign of ⟨k,k⟩.
- (3) is an expansion.
- (4)–(5): both forms are SO(n−1)-invariant DeWitt forms on Sym²(ker k). They are diagonal on the traceless part and on the trace. On the trace, the ratio is (1−m)/(1+mμ) with m = n−1 and μ = λ/(1+λ). ∎

**Corollaries.**
- **B1: the window is forced by the UV.** On any saddle, the high-frequency modes are controlled by the principal symbol. Outside (−2, −2/d), the trace mode transverse to k of *every* high-frequency wave keeps negative action after rotation:
  - for α > −2/d nothing is rotated;
  - for α < −2 the negative direction of G_α sits in the lapse (longitudinal gauge) block, so the gauge-invariant conformal mode has positive norm and is not rotated.

  So there are infinitely many unstable modes on every saddle, thermodynamically stable or not. **Agreement ⇒ window**, for every d ≥ 3. A flat-space simulation of the LMS rule, wave by wave, reproduces the window and the gauge-block positivity exactly (B7).
- **B2: where the conformal direction lives.** inertia(G_λ) = inertia(G_λ|N_k) + inertia(R_k) (B6). In Euclidean signature the single negative direction lies:
  - in the lapse block for λ < −1;
  - in the gauge-invariant part for −1 < λ < −1/n;
  - nowhere for λ > −1/n.

  LMS's "signature conservation" argument (§4.2) is this additivity.
- **B3: what (P) adds.**
  - λ = −½ is the unique point of the window at which the pencil is isotropic. There L_{−1} is of Laplace type (Lichnerowicz, plus terms that vanish in de Donder gauge).
  - Its contour rotates exactly the gauge-invariant conformal mode with the same weight as the gravitons: the gauge-covariant form of the GHP rotation.
  - Other α in the window rotate the same mode with relative weight ρ ≠ 1.

**Answer to the question.**
- The coincidence noted in Remark 6.2 is **not accidental**. The canonical reduced supermetric (timelike k = u^♭) and the LMS slice metric (Euclidean wave covector k) are the same Schur complement of G_λ over a nondegenerate gauge plane.
- The lower endpoint is the degeneration of G_λ on N_k. The lapse block, LMS's gauge operator and the longitudinal ghost symbol are one object. The upper endpoint is the degeneration of G_λ itself.
- "Agreement ⇒ indefinite reduced form" is proved, at the symbol level, for any saddle.
- "Indefinite ⇒ agreement" is **not** proved here. For Λ ≤ 0 it rests on LMS's numerics and their structural argument: zero modes are α-independent, and a collision with a gauge mode needs P†P to degenerate, which cannot happen for α > −2. Theorem B shows that the UV is stable throughout the window, so any failure inside it would have to be an IR effect.
- For Λ > 0 the LMS form of the statement fails; see E5.

**Literature.**
- LMS identify both endpoint mechanisms in their own language.
- Of 18 INSPIRE citers of LMS, none relates the window to the ADM supermetric, a Schur complement or the canonical theory (literature agent).
- Falls (arXiv:1702.03577, §2.2) justifies α = −1 by projecting onto a hypersurface to get the ADM DeWitt metric. That is the λ = −½ case of Prop. 6.1, not the window.

**Status.** New: the identification, the general-signature Prop. 6.1, Theorem B and Corollary B1. The endpoint mechanisms themselves are LMS's.
**Next step.**
1. Prove "window ⇒ agreement" in the ℓ = 0 sector for Λ ≤ 0. LMS's ODEs make the gauge sector exactly solvable.
2. Formulate the Λ > 0 version, with the conformal-Killing modes treated separately (E5).
3. Test it numerically on a de Sitter static-patch cavity.

---

## C. A holomorphic (P) for Euclidean signature

**Question.** Do Lemma 3.1 and Theorem 3.2 extend to complex null covectors, and what does (P) imply for Euclidean contours (GHP; Kontsevich–Segal/Witten, KSW)?

**Proposition C1 (complex lemma).** Let g be any nondegenerate complex symmetric form on ℂⁿ with n ≥ 3. A complex quadratic form that vanishes on a nonempty open subset of the null quadric {⟨k,k⟩ = 0} is α⟨,⟩.
- *Proof.* For n ≥ 3 the quadric is irreducible and reduced, so ⟨k,k⟩ generates its ideal. Its smooth locus is connected, so the identity theorem applies. ∎
- *Checks (C1).* Gaussian-integer null covectors k = r₁ + i r₂, where r₁, r₂ are orthonormal rows of rational orthogonal matrices. Both global samples and samples near a fixed covector were used.

**Theorem C2 (holomorphic (P)).** Let B be complex-bilinear on V_ℂ. B vanishes on N_k × N_k for all complex null k in a nonempty open set ⟺ B = cG_{−1/2}, with c ∈ ℂ.
- *Proof.* Steps 0–2 of Theorem 3.2 are polynomial identities. C1 replaces Lemma 3.1. ∎
- *Checks (C2).* Arbitrary B, Euclidean n = 3, 4, 5; an open subset of the quadric; a non-diagonal complex metric g = UᵀU. All exact modulo a prime p ≡ 1 (mod 4), with i ↦ √−1 mod p.

**Corollary C3 (Euclidean signature).**
- For a real Euclidean g, real (P) is vacuous. Holomorphic (P) selects G_{−1/2}.
- A real form obeying holomorphic (P) is cG_{−1/2} with c real. Its inertia is (N−1, 1), with the conformal mode negative (C4).
- The Wick rotation W = diag(i, 1, …) maps real Lorentzian null covectors to complex Euclidean ones, and G_λ to G_λ (C3). So Lorentzian (P), Euclidean holomorphic (P) and (P) along the KS path g_θ are one polynomial identity.
- **This answers review point 2 at the level of the fibre metric.** The Euclidean conformal sign follows from (P) read holomorphically, i.e. from Lorentzian (P) plus analytic continuation. It follows from no real Euclidean condition. The paper should say exactly that and no more.

**Contours: mostly negative results.**
- **(a) No contour is selected.** (P) is holomorphic; a contour needs a real structure, and (P) does not choose one.
- **(b) Pointwise GHP rotation (Γ = V₀ ⊕ iℝg).** The gauge-fixed Einstein–Hilbert Gaussian converges on Γ exactly when:
  - 1/a > (n−2)/(4(n−1)), and
  - (1−nβ)²/a < (n−1)(n−2)/4.

  This is an open set of covariant gauges around Feynman–de Donder (C8; analytic region confirmed numerically). So the pointwise GHP rotation is not tied to (P)'s gauge. Only at (a, β) = (1, ½) is the gauge-fixed symbol ∝ G_{−1/2}, which makes Γ literally "the G_{−1/2}-positive slice".
- **(c) Gauge compatibility.**
  - At each k, Γ contains only n−1 of the n real gauge directions. The longitudinal one has real trace 2⟨k,ξ⟩ (C7).
  - The contour that keeps every real gauge direction real is momentum-dependent. Wave by wave it is the LMS rule of B. It converges iff λ is in the window, and at λ = −½ it rotates exactly the gauge-invariant conformal mode with ρ = 1.
  - **So (P) reproduces the gauge-invariant form of the GHP rotation** (Mazur–Mottola's "physical conformal factor"), not the ultralocal one.
- **(d) KSW.**
  - Allowability constrains complex backgrounds, not fluctuation directions. Every small complex perturbation of a real Euclidean saddle is allowable (C5a).
  - Along a complex null gauge line g + t k⊙ξ the volume is affine (Prop. 7.1(ii)). So the p = 0 condition is the half-plane Re(1 + t⟨k,ξ⟩) > 0.
  - But the p ≥ 1 conditions, usually the 2-form one, cut the allowable set to a bounded neighbourhood of t = 0 (C5a).
  - For the unimodular null shear δ + t k⊙k with k = ρ(e₁ + ie₂), det = 1 for all t, yet the line is allowable **exactly on |t| < 1/(2ρ²)** (C5b).
  - So KSW does not reduce to the affine-volume condition on (P)'s null gauge planes. Complexified null shears, which are gauge directions, leave the allowable domain at finite amplitude. This is consistent with Witten (arXiv:2111.06514, §2 and §5): complexified diffeomorphisms do not act on the allowable domain.
  - The linear conformal contour g(1+is) is allowable iff |s| < tan(π/n) (C6). This is Witten's remark that the full GHP rotation leaves the domain.

**Literature.**
- Kontsevich–Segal (arXiv:2105.10161) never discuss gravity.
- Witten treats the GHP rotation perturbatively and non-perturbatively, Picard–Lefschetz cycles and complex diffeomorphisms.
- No prior work linking the DeWitt parameter, gauge orbits and allowability was found. About 460 KS/Witten citers were screened by full-text search; the minisuperspace literature links allowability to the complex lapse, not to λ.

**Status.** C2 and C3 are new but elementary. The contour statements are negative or known.
**Next step (low priority).** Look for a contour principle on the complexified fibre that is invariant under real gauge orbits and positive. Theorem B already gives the wave-by-wave solution.

---

## D. (P) in other gauge theories

| theory | gauge directions at momentum k | (P) gives | unique? | matches the known minimal gauge? |
|---|---|---|---|---|
| Yang–Mills | k⊗ε | g^{μν}m_ab plus anything antisymmetric in (μν) (D1) | only for symmetric abelian forms | yes (Feynman), but covariance alone already gives it: **vacuous** |
| Fronsdal, spin s | k⊙ε, ε traceless, φ double-traceless | **φ·φ − (s(s−1)/4)φ′·φ′**, unique among *arbitrary* bilinear forms: s = 3 in n = 3, 4, 5 and (2,2); s = 4 in n = 4 (D2) | yes | yes: the de Donder action ½[φ·□φ − (s(s−1)/4)φ′·□φ′] (Ponomarev–Tseytlin arXiv:1603.06273, eq. 2.11, evaluated by the literature agent). Ghost minimal (D2′); reverse closure holds for s = 3 (D2″) |
| gravitino | k⊗ε (ε a spinor) | every Lorentz-invariant form, since k_μk_νγ^μγ^ν = ⟨k,k⟩ (D3); arbitrary forms: dim 112, including γ^{μν} (D3′) | no | **vacuous**: it neither fixes nor contradicts the Feynman-type gauge ½γ^ν∂̸γ^μ (Rychkov–Strumia hep-ph/0701104) |
| frames e_{aμ} | ξ⊗k (diffeos), Λ² (local Lorentz, momentum-independent) | among invariant forms: 2a·G_{−1/2}(sym e), the pull-back, with **local Lorentz in the radical** (D4); arbitrary forms: dim 76 (n = 4) | invariant: yes; arbitrary: no | consistent: Lorentz directions are degenerate in the action and fixed by a separate weight α_L → 0 (Harst–Reuter 1203.2158; Dona–Percacci 1209.3649). The pull-back statement itself was not found |
| unimodular (TDiff) | k⊙ξ with ⟨k,ξ⟩ = 0 | every G_λ (D5) | no | **vacuous** (λ is irrelevant on traceless h) |
| WTDiff | as TDiff, plus the Weyl direction g | **λ = −1/n**: degenerate, with g in the radical (D5); arbitrary forms: dim 7 (n = 4) | invariant: yes | yes: the "almost unique" natural gauge of Álvarez et al. (arXiv:1505.01995) gives λ = −1/n: **known value, new route** |
| Weyl × Diff | N_k ⊕ ℝg | **no nonzero solution** for n ≥ 3 (n = 2 is consistent) (D5, D5′) | — | — |
| quadratic and infinite-derivative gravity | k⊙ξ | see Theorem D | — | the formula is known; the (P) reading is new |
| Hořava | foliation-preserving diffeos | not formulable (no light cone at z ≠ 1); the formal spatial analogue gives λ_HL = ½ in every d (D7), a value with no known role | — | λ_HL = 1 only via the spacetime route (Prop. 6.1); λ_HL = 1/d is where regular gauges become singular (Barvinsky et al. arXiv:1512.02250) |

**Theorem D (minimal gauge for higher-derivative gravity, D6 and D6′).** Let a covariant gauge-invariant symbol have spin-2 and spin-0 coefficients A and B, at any fixed momentum or as a principal symbol of order 2m.
- A minimal gauge exists: a first-order condition with a local weight of the matching order, making the gauge-fixed symbol c·G_λ.
- Its gauge is the G_λ-orthogonal complement of N_k (β = −λ).
- Its fibre metric is G_λ, with **(1+nλ)/(1+λ) = B/A**. So the theory's spin-0/spin-2 ratio equals the trace eigenvalue of the reduced supermetric R_k of Theorem B.
- For a·Ric² + b·R²: λ = −(a+4b)/(4b) in every n. Weyl² gives λ = −1/n; pure R² gives λ = −1.
- The formula agrees with Avramidi (hep-th/9510140, eq. 4.61) and de Berredo-Peixoto–Shapiro (hep-th/0412249, eqs. 20, 23). Agreement checked by the literature agent: **known.**

**What (P) predicts here (D6, D6″).**
- **(P) is the minimal-gauge metric iff B/A = 2−n**, Einstein's ratio. For a·Ric² + b·R² that means b = −a/2: the four-derivative term is R_μνR^μν − ½R² = G_μνR^μν, whose symbol is k² × FP.
- With the Einstein–Hilbert term present, the massive spin-2 and spin-0 poles then coincide: m₀ = m₂.
- At every derivative order, (P) + minimal-gauge closure ⟺ B(k²)/A(k²) ≡ 2−n ⟺ the quadratic action is GR's, dressed by a single form factor. That is **BGKM's ghost-free condition a(□) = c(□)** (arXiv:1110.5249, eqs. 10–13).
- **This is the one place where (P) makes a structural prediction:** *if* the (P) metric must be the minimal-gauge metric at every order, then higher-derivative corrections must dress spin 2 and spin 0 identically. A standalone R² term (Starobinsky) or Weyl² term breaks the closure: their minimal-gauge metrics are G_{−1} and G_{−1/n}.
- "Degenerate Stelle gravity" (m₀ = m₂) is in the literature (Nenmeli et al. 2106.04141; Chowdhury et al. 2206.06756), but not as the (P) point.
- *Scope caveat.* In low-energy effective field theory, Ric² and R² terms can be removed by field redefinitions g → g + a·Ric + b·R·g, and Riem² reduces to the topological Gauss–Bonnet term in 4D. So the constraint has no low-energy content, consistent with F. It bites only when the higher-derivative sector is treated as exact: Stelle or agravity-type UV theories, or infinite-derivative gravity. There it is a statement about the massive spectrum (m₀ = m₂, or no extra poles with a single form factor).
- A derivative field redefinition also makes the field-space metric non-ultralocal, so (P), a statement about ultralocal metrics, is tied to the chosen variables, as in Prop. 7.4.
- *Cross-reference to the project record:* the spectral action's a₄ is pure Weyl² (Gate SC249). Its minimal-gauge metric is therefore G_{−1/n}, not G_{−1/2}.

**Status.**
- Fronsdal: a new characterisation of a known metric.
- YM and gravitino: negative.
- Frames and WTDiff: consistent with the literature, and the WTDiff value is known.
- Theorem D: the formula is known; the (P)-closure ⇒ degenerate Stelle / BGKM a = c statement was not found. It is **conditional on the closure premise**.

**Next step.**
- A first-order (Dirac-type) analogue of (P) for fermions. The Feynman-gauge gravitino operator −ψ̄P∂̸Pψ, with P = 1 − ½γγ, has eigenvalue 1 − d/2 on γ-traces: a fermionic conformal sign (literature agent's computation).
- Check whether the superspace Fermi–Feynman gauge (Gates–Grisaru–Roček–Siegel §7.4) induces λ = −½ on the graviton component.

---

## E. Beyond the principal symbol

**Question.** Can (P) be strengthened to constrain lower-order terms? What happens at de Sitter: the cosmological-term Hessian, its gauge dependence, and the O(Λ) curvature terms?

**Results.**
- **E1, E2. The closure holds for the full operator on every Einstein background.** Take R_ab = κg_ab and Λ = (n−2)κ/2.
  - The linearized field equation is E(h) = ½Δ_Lh + ∇_(aV_b) − κh − ½g(∇·∇·h − ∇²tr h − κ tr h), with V = ∇·h − ½∇tr h. This was checked against a direct Christoffel computation on S³, H³, H⁴ and S⁴, exactly at random rational points.
  - In the (P) gauge with the Feynman weight, S⁽²⁾_gf = ¼∫G_{−1/2}(h, (Δ_L − 2κ)h).
  - Gauge invariance holds mode by mode, and the coefficient −2κ is the only one compatible with it (E2). The fibre metric factors out of the whole operator, and Δ_L commutes with the trace split.
  - This is **known**: Christensen & Duff, NPB 170 (1980) 480 (INSPIRE-verified). It was re-derived and checked here.
- **E3. The O(Λ) terms are not G_{−1/2}-isotropic.**
  - On a maximally symmetric background the zeroth-order endomorphism is E = (2κ/(n−1))(1 − g⊗tr).
  - Traceless modes get 2κ/(n−1); in n = 4 this is the standard de Sitter graviton operator −□ + 2Λ/3. The conformal mode gets −2κ.
  - The mass form is G_{−1/2}(h, Eh) = (2κ/(n−1))·G_{(n−3)/2}. So the dynamics fixes the O(Λ) terms, with a *different* DeWitt parameter. **No strengthening of (P) can demand isotropic lower-order terms.**
- **E4. The cosmological term at de Sitter.**
  - In g-variables its Hessian is −(Λ/2)G_{−1/2} (Prop. 7.1(i)). It is gauge independent, since it has no derivatives.
  - Its dependence on the field variables (Prop. 7.4) cancels against the Einstein–Hilbert part at a solution. Only the total O(Λ) term is chart-invariant.
  - As coefficients of G_{−1/2}: cosmological term −(n−2)κ/4, Einstein–Hilbert +(n−4)κ/4, total −κ/2. **In n = 4 the uniform −2κ shift comes entirely from the cosmological term**; everything else is Δ_L's Riemann part.
- **E5. de Sitter breaks the window mechanism.** On Sⁿ, the gauge block L*G_λL has eigenvalues 4[(1+λ)L_ℓ − κ] on gradient modes, with L_ℓ = ℓ(ℓ+n−1)κ/(n−1), and 2(M − κ) ≥ 0 on transverse modes (0 on Killing vectors).
  - The ℓ = 1 gradient modes are the conformal Killing vectors. Their gauge modes are **pure trace, with norm ∝ (1+nλ), negative throughout the window**.
  - At λ = −½ there are exactly n+1 negative gauge directions. There are more for λ < −(n+3)/(2(n+1)).
  - So for Λ > 0 the LMS condition "positive gauge block" fails at *every* λ for which G_λ is indefinite: at ℓ = 1 the conformal direction lies in the gauge block.
  - These n+1 modes are the ones behind the phase of the sphere partition function (Polchinski 1989; Anninos–Denef–Law–Sun 2009.12464; Maldacena 2412.14014). Ivo–Maldacena–Sun (2504.00920, App. D.2) find that with an indefinite DeWitt norm the phase becomes gauge dependent.
  - Added here:
    - the sign is that of 1+nλ;
    - λ = −½ lies in the range where the count takes its minimum n+1;
    - the LMS window must be reformulated for Λ > 0.
- **E6. A pointwise strengthening that does work.**
  - (P) is algebraic and pointwise, so it applies to ultralocal field-space metrics with curvature-dependent corrections. These must be scalar multiples c(R, …)·G_{−1/2}.
  - Example: G_{−1/2} + εR_{acbd}h^{ab}h^{cd} is, at a de Sitter point, a DeWitt form with λ_eff = (−½ + εκ/3)/(1 − εκ/3). So (P) forces ε = 0 (E6).
  - This constrains lower-order (curvature) terms of the *measure/field-space metric*, not of the action.

**Verdict on the proposed strengthenings.**
1. "(P) on the full operator" holds automatically in the (P) gauge (known).
2. "Isotropic masses" fails at de Sitter (negative).
3. "LMS-positive gauge block" fails at de Sitter (negative, new).
4. Pointwise (P) on curvature-dependent metrics works (new, elementary).

**Status.** E1–E4 known (re-derived and checked). E5 is a new synthesis of known ingredients. E6 is new and elementary.
**Next step.** Compute the sphere-partition-function phase with the LMS rule as a function of λ, treating the conformal-Killing modes per Ivo–Maldacena–Sun. The expectation is no λ-dependence within (−(n+3)/(2(n+1)), −1/n). That would make E5 a theorem.

---

## F. Does λ affect anything observable?

**Results.**
- **One loop, any scheme.**
  - det(G_λ⁻¹G_{−1/2}) = r = (1−n/2)/(1+nλ) pointwise, for every metric (F2; Prop. 7.6).
  - With the minimal operator, the λ-dependence of the one-loop effective action is ½(log r) times a heat trace over the trace sector. On Einstein backgrounds that sector carries the scalar operator −∇² − 2κ (F2).
  - The result is a sum of local terms (∫√g, ∫√g R, ∫√g curv²). They renormalize Λ, G_N and the curvature-squared couplings, and drop out of renormalized on-shell quantities. In dimensional regularization the term is zero.
- **Vilkovisky–DeWitt.** In Giacchini–de Paula Netto–Shapiro (arXiv:2006.04217) the configuration-space parameter a equals λ.
  - The Vilkovisky correction is proportional to the equations of motion, so on-shell divergences are independent of a: (53/45)Riem² − (58/5)Λ², their eq. 61 counted from the source.
  - The off-shell dependence comes from older work that I know only from abstracts: Huggins–Kunstatter–Leivo–Toms 1988; Odintsov 1991; Barbero–Pérez-Mercader 1993.
  - They fix a = −½ because it makes both the graviton and the ghost operator minimal.
- **Functional RG.** λ enters through the measure, the regulator tensor and the ghost fibre metric. Three consistency arguments single out −½:
  - Falls (1702.03577): the BRST measure, equal to the Laplacian coefficient, avoids δ(0) divergences that the cutoff cannot regulate.
  - Morris–Preston (1602.08993): ERG consistency allows j = −½ or −⅓, which is λ = −½ or −1 by the literature agent's conversion. *I have not verified this.*
  - Donkin–Pawlowski (1203.4207): θ = −1 makes the fibre operator minimal.

  **Each of them is a form of "fibre metric = minimal-gauge kinetic symbol", the closure premise.**
- **Knopki–Kuntz.**
  - Conventions verified in the record (12 Oct): λ_KK = 2λ, and the measure term is ∝ Λⁿ log r.
  - Holding that term fixed gives β_λ = (1+nλ) log r in n dimensions. Its UV-attractive fixed point is λ = −½, with slope −n (F1). Their 4D form is reproduced (F1′).
  - The fixed point is r = 1, i.e. G = the minimal-gauge symbol. The flow exists only because the cosmological counterterm is not allowed to absorb the measure term.
- **Where the sign is visible.** The sign of 1+nλ, not the value −½, enters:
  - the convergence of rule-based Euclidean contours (Theorem B);
  - Knopki–Kuntz's phase;
  - the phase of the sphere partition function through the conformal-Killing modes (E5; Ivo–Maldacena–Sun App. D.2).

  Mottola's review (hep-th/9502109) reports a canonical-quantization value C = −2/3, i.e. λ = −1/3, which is inside the window. *Not verified: the Mazur–Mottola full text was not accessible.*

**Verdict.**
- **No gauge- and parametrization-independent on-shell quantity depends on the value of λ.** The quantities that single out −½ are consistency requirements on the off-shell formalism (minimality and closure, BRST-measure regularity, the RG fixed point), all equivalent to the closure premise.
- The window, i.e. the sign, matters physically only through contour and phase prescriptions.

**Status.** Known (on-shell independence), plus the n-dimensional Knopki–Kuntz flow and its locality. Negative for observability.

---

## Ranking

| direction | (a) strength of the result | (b) potential significance |
|---|---|---|
| **B** | theorem at symbol level, exact; the IR half rests on LMS's numerics | **high**: explains a published coincidence and links canonical gravity to contour prescriptions; testable prediction for Λ > 0 (E5) |
| **A** | complete theorem, exact | **high**: the Einstein symbol, its normalization and its light cone from (P) + minimality, without covariance |
| **D6** (higher-derivative) | theorem; formula known, (P) reading new | **medium–high**: (P)-closure ⇒ degenerate Stelle / BGKM a = c; conditional premise |
| D (others) | Fronsdal positive and unique; YM and gravitino vacuous; frames and WTDiff consistent | medium: shows where (P) has content (bosonic gauge fields with vector or tensor parameters) and where it does not (fermions, unimodular) |
| E | E1–E4 known; E5 a new synthesis; E6 elementary | medium: E5 connects the window to the sphere phase |
| C | C2 an elementary theorem; contour results negative | low–medium: answers review point 2, at the fibre level only |
| F | negative (λ unobservable on shell) | low, but it sharpens §10 |

## Recommendations

**For the next version of the paper:**
1. **Theorem A** as the new centrepiece of §4: "reverse closure". It keeps Prop. 4.2 as the covariant special case, adds A2 (only λ = −½ closes in its own gauge) and the A4 remark (10-dimensional Lorentz-violating class, cone fixed).
2. **Theorem B** in §6. Generalize Prop. 6.1 to every non-null k and every signature. Replace "We note the coincidence; the mechanism is not analysed" in Rem. 6.2 by the Schur-complement explanation, Corollary B1 and ρ = 1 at −½. State honestly that "window ⇒ agreement" is LMS's numerics.
3. **Proposition C2/C3** (holomorphic (P)) in §3 or §5, with the sentence that it fixes the fibre metric and the conformal sign in Euclidean signature but not the contour. Soften Rem. 5.3 accordingly.
4. A short remark with **E2/E6**: the closure persists on Einstein backgrounds, and (P) restricts curvature corrections to the field-space metric to conformal factors. Also add the E3 caveat (O(Λ) masses are G_{(n−3)/2}).
5. Sharpen §10 with **F**: on-shell independence at one loop by locality (F2), and the list of consistency arguments, each equivalent to the closure.

**For a separate paper:**
- *"Null gauge directions and minimal gauges, from Fronsdal fields to infinite-derivative gravity"*: D2 (Fronsdal uniqueness), D3 and D5 (where (P) is vacuous), D5 (WTDiff, Weyl × Diff), and Theorem D with the BGKM characterization. This is the most "predictive" material, but it depends on the closure premise and should be presented that way.
- *"The DeWitt window and the canonical supermetric"*: Theorem B, Corollary B1, and the Λ > 0 analysis (E5) with a numerical test of the reformulated rule on de Sitter. The Λ > 0 test is the most promising new physics question opened by this study.

**Do not pursue:** further KSW-based selection of λ (C5 shows that allowability does not see (P)'s structure), and Hořava-type extensions (D7).
