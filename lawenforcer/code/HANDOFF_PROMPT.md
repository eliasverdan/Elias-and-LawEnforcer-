# Handoff: Lorentzian finite geometry of the (6,4) metric-bundle fibre — three cheap tests and conditional follow-on

**Status of this document:** non-canonical workplan, 2026-09-16. It does not open a numbered gate and must not be used to edit `canon/`. Everything in this folder (`workplans/spectral_route_2026-09/`) is supporting material for the agent executing this prompt.

You are picking up a research thread inside the metric-bundle programme at `<repo>`. The programme's own canon (`canon/FOUNDATION_CONTRACT_v94.md`, `canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md`, `canon/PROGRAMME_STATUS_2026-09-07.md`) is background only; the tests below are self-contained given the scripts and notes in this folder. Do not read `_archive/`, `archive/` or `tmp/`.

## 0. Read first, in this order

1. `notes/orchestrator_notes.md` — the object, stated cleanly (fibre, DeWitt family, frame algebra versus isometry group).
2. `notes/fst_result.md` — step one: the finite spectral triple derived from the fibre (KO survey, real structure, algebra, order zero, inner fluctuations, first-order equalizer). Read its appended correction.
3. `notes/step2_result.md` — step two: unification, spectral boundary conditions, the Dirac-operator menu 10 ⊕ 126.
4. `notes/potential_result.md` — step three: the scalar potential, doublet splitting, vacuum selection, the x-scan.
5. `notes/design_report.md` §3 (the four structural facts) and `notes/status_report.md` §2 and §4 (what is established, what is proved impossible) — skim.
6. The scripts in `scripts/`: `fst_check.py` → `fst_check2.py` → `fst_check3.py` → `fst_check4.py` form an import chain (each imports the previous; run from inside `scripts/`); `potential.py`, `dirac_menu.py`, `gut_rg.py`, `scan_x.py` build on them. `potential.py` takes several minutes. Python 3 with numpy 2.3 and scipy 1.16 is known to work.

## 1. Context in one page

The fibre of the metric bundle at a point is Lor⁺(T*X) ≅ GL⁺(4)/SO₀(1,3); its tangent is V = Sym²(T*X), ten-dimensional, with the DeWitt form G_λ of inertia (6,4) for λ < −1/4 (six positive directions: three spatial shears and three traceless diagonal modes; four negative: three temporal–spatial mixing modes and the conformal mode). The frame algebra of V is so(6,4); with a Cartan datum (a choice of positive 6-plane, i.e. a polarisation R with R² = 1) the maximal compact is Spin(6)×Spin(4), Pati–Salam type. The programme's KO-6 real structure, finite algebra M₄(ℂ)⊕ℍ_L⊕ℍ_R, Connes–Chamseddine bimodule, Pati–Salam gauge group, the Higgs content (1,2,2)⊕(10,1,3)⊕(6,1,1), the reduction to ℂ⊕ℍ⊕M₃(ℂ) along the ν_R line with hypercharge as the shared ℂ, and the Dirac-operator menu 10 ⊕ 126 = Sym²(16) have all been derived from the fibre and verified numerically (step one and two). The spectral action of that triple reproduces the Chamseddine–Connes formulas exactly but gives m_H ≈ 171–178 GeV for the fibre's own Yukawa structure, makes the up-type doublet heavy, and prefers non-Standard-Model vacua (step three).

Three new structural facts, each verified numerically on 2026-09-16, motivate this handoff:

- **F1 (chirality is a double wrong sign).** SU(2)_L×SU(2)_R is the compact rotation group of the 4-block spanned by the temporal–spatial modes h_0i and the conformal mode; that block is definite only because the base is Lorentzian (h_0i negative) and the conformal factor has general relativity's sign (conformal mode negative). Wick-rotating the base makes the block (3,1) and the second SU(2) non-compact.
- **F2 (λ = −1/2 embeds the light cone in the fibre's null cone).** For a null covector v at x, the 4-plane v⊙T*X ⊂ V has induced form (2+4λ)(v·w)(v·w′): it is totally null, and maximal (four-dimensional), exactly at λ = −1/2; for other λ only a three-dimensional null part survives. Its stabiliser in SO(6,4) is a parabolic subgroup with Levi factor GL(4,ℝ)×SO(2).
- **F3 (complex structures on V are forced to type (3,2)).** A complex structure J on V compatible with G has Hermitian signature (r,s) with (2r,2s) = (6,4), so (3,2); Stab(J) = U(3,2) (dimension 25) with maximal compact U(3)×U(2) (dimension 13), i.e. the Standard Model group times a U(1). This is SU(5) ∩ Pati–Salam = Standard Model transplanted to the real form the metric supplies, with the 3+2 split forced by the signature.

Also relevant: Bizi, Brouder and Besnard (arXiv:1611.07062, J. Math. Phys. 59 (2018) 062303) assign to a finite space two numbers mod 8, n = t − s (Connes' KO-dimension) and m = t + s, from the four signs (ε, ε″, κ, κ″) of J², Jχ = ε″χJ, Jβ = κβJ, βχ = κ″χβ, where β is the Krein fundamental symmetry. They give the Lorentzian four-manifold (m,n) = (4,6) in the West-coast convention, an admissible finite space (2,2) with J² = −1 (or (6,6)), and the total (6,0) or (2,4). The total space Y¹⁴ has tangent signature (7,7), which in the same convention is (m,n) = (6,0).

## 2. Conventions you must keep (so that results are comparable)

- Clifford algebra with v² = +G(v,v): six Hermitian gammas Γ₀…Γ₅ (square +1) on the positive block, four anti-Hermitian Γ₆…Γ₉ (square −1) on the negative block, built as the graded tensor product Cl(6,0)⊗̂Cl(0,4) on S = ℂ⁸⊗ℂ⁴ exactly as in `fst_check2.py` (Γ_a = γ_a⊗1 for a ≤ 5, Γ_a = χ₆⊗γ_a for a ≥ 6).
- Block chiralities χ₊ = χ₆⊗1 (colour block; +1 on the "4", −1 on the "4̄") and χ₋ = 1⊗χ₄ (weak block; +1 on 2_L, −1 on 2_R); fibre chirality γ_F = χ₊χ₋. Particle/antiparticle = χ₊, left/right = χ₋.
- Two Clifford-compatible real structures: J₊ = Γ₀Γ₂Γ₄Γ₇Γ₉∘conj with J₊Γ_aJ₊⁻¹ = +Γ_a, J₊² = +1, J₊γ_F = −γ_FJ₊ (KO-6), J₊ anticommutes with χ₊ and commutes with χ₋; and J₋ = γ_F J₊ (equivalently the η = −1 solution) with J₋² = −1, J₋γ_F = −γ_FJ₋. `fst_check.py`'s `real_structures` finds both.
- Algebra: A_F = Cl⁰(V₊)⊕Cl⁰(V₋) ≅ M₄(ℂ)⊕ℍ_L⊕ℍ_R, represented as π(m,q) = P_{4̄}(m̂⊗1) + P₄(1⊗q̂) (`pi_CC` in `fst_check2.py`).
- ν_R line: ℓ = e4[3]⊗e2R[0] (lepton colour index, T_3R = +½). Majorana operator on a line: |Jℓ⟩⟨ℓ| + h.c. Generators T_3L, T_3R, T_BL (with T_BL = (i/2)(B−L)), Q_em = T_3L + T_3R + T_BL are built by least squares in `potential.py`; on ℓ, Q_em = 0, T_3R = +½, (B−L)/2 = −½.
- Tolerances 10⁻⁸ to 10⁻⁷; where a generic element is needed use a fixed random seed and say so.
- Known traps: the so(4) bivector lookup needs antisymmetry for index pairs like (3,1); a background `nohup python` run loses buffered output at exit, so run in the foreground or use `python -u`; the electric charge uses T_BL, not ½T_BL.

## 3. Pre-registration rule

Before running any computation for a test, write the test's expected outcome and the pass/fail criterion into your results note (a "frozen" block at the top). Then run. Report the outcome against the frozen criterion. This is the repository's convention and it is the reason the corpus's negatives are trustworthy.

## 4. Test 1 — the Bizi–Brouder–Besnard signature of the finite space and of the total space

Purpose: decide whether the fibre's finite geometry is naturally the Euclidean KO-6 triple (J₊) or a Lorentzian/Krein finite space (J₋), by checking which composes with Lorentzian spacetime to the (7,7) class of Y.

Steps.
1. Read the definitions of ε, ε″, κ, κ″ and Table 1 of arXiv:1611.07062 (the ar5iv HTML is readable). Record exactly how they define the fundamental symmetry β, which sign of square marks "time", and the product rule for (m,n) under tensor products.
2. There are two readings of which fibre directions are "time": West-coast (time squares to +1: the six positive-norm directions; β ∝ Γ₀…Γ₅ normalised Hermitian with β² = 1, which is χ₊) and East-coast (time squares to −1: the four negative-norm directions; β ∝ Γ₆…Γ₉, which is χ₋). Compute the four signs for each of the four combinations (J₊ or J₋) × (β = χ₊ or β = χ₋), with χ = γ_F. Predicted values (verify, do not assume): J₊ commutes with χ₋ and anticommutes with χ₊; J₋ likewise; γ_F commutes with both χ±; so κ″ = +1 always, κ = +1 for β = χ₋ and κ = −1 for β = χ₊; ε = +1 for J₊, −1 for J₋; ε″ = −1 for both.
3. From Table 1 obtain (m,n) for each combination.
4. Arbiter: build Cl(1,3)⊗̂Cl(6,4) = Cl(7,7) on 128 complex dimensions (use the same graded-tensor construction with the spacetime factor first), find its Clifford-compatible real structures and its natural fundamental symmetry in the same convention, compute its four signs and its (m,n) directly. Then check which finite combination, composed with the spacetime factor (p,q) = (1,3) by the paper's product rule, reproduces the directly computed total.
5. Compare with the paper's stated admissible Lorentzian Standard-Model finite spaces ((2,2) with J² = −1, or (6,6)) and totals ((6,0) or (2,4)).

Expected outcome (frozen prediction): exactly one finite combination composes correctly; it is J₋ with the West-coast β (the colour-block chirality), giving finite (m,n) = (2,2) and total (6,0), which is the (7,7) class of Y. PASS if one combination reproduces the direct total and it is one of the paper's admissible Lorentzian finite types; FAIL if none does or if only the Euclidean J₊ does. Report all four combinations either way.

## 5. Test 2 — the Standard Model group as the joint stabiliser of the polarisation and the ν_R complex structure

Purpose: confirm that fact F3 is realised by the ν_R line of step one, so that the breaking pattern needs no discrete sector.

Steps.
1. With ℓ the ν_R line, compute L_ℓ = {v ∈ V⊗ℂ : Γ(v)ℓ = 0}. Expect a five-dimensional isotropic subspace (ℓ is pure); check L_ℓ ∩ L̄_ℓ = 0.
2. Define J_ℓ on V by +i on L_ℓ and −i on L̄_ℓ. Check J_ℓ is real, J_ℓ² = −1, J_ℓᵀGJ_ℓ = G, and that it commutes with the polarisation R = diag(+1₆, −1₄) (so it is block-diagonal on V₊⊕V₋).
3. Compute the Hermitian signature of (V, G, J_ℓ): expect (3,2). Compute Stab(J_ℓ) ⊂ so(6,4): expect dimension 25; its intersection with so(6)⊕so(4): expect dimension 13.
4. Compare that 13-dimensional compact stabiliser with the anti-Hermitian part of the step-one equalizer algebra ℂ⊕ℍ⊕M₃(ℂ) (u(1)⊕su(2)⊕u(3), dimension 13) as subalgebras of so(6)⊕so(4) acting on S: expect equality as subspaces of End(S).
5. J_ℓ, as an element of so(6,4), acts on the 16. Compute its eigenvalues and multiplicities: expect three eigenvalues with multiplicities (1, 5, 10), the SU(5)-type decomposition 1 ⊕ 5̄ ⊕ 10. Identify the U(1) generated by J_ℓ with a combination of T_3R and T_BL; identify hypercharge as the generator in the compact stabiliser whose eigenvalues on the 16 are the Standard Model hypercharges and confirm it equals T_3R + T_BL (the corpus's Y = T_3R + (B−L)/2).
6. Repeat step 1 for a Schmidt-rank-two line: expect L not five-dimensional (not pure), no complex structure; this matches the step-one equalizer dimensions 24 versus 13.

Expected outcome: PASS on all six steps. PASS means the Pati–Salam → Standard Model breaking pattern is the statement "choose a G-compatible complex structure on V", which the signature forces to be of type (3,2), with the ν_R pure spinor as one realisation; the K3/ADE/S³/T*/Wilson-line apparatus is then unnecessary for the breaking pattern. FAIL if J_ℓ is not real or not G-compatible, or the stabiliser dimensions differ.

## 6. Test 3 — does any spacetime datum induce a compatible complex structure on V?

Purpose: decide whether the complex structure is internal data (as the ν_R condensate is in noncommutative geometry) or could be geometric.

Steps. For each subgroup H ⊂ SO₀(1,3) below, decompose V = Sym²(T*X) into real H-irreducibles and decide whether an H-invariant, G-compatible complex structure on V exists (necessary and sufficient: the H-representation on V admits an invariant complex structure compatible with G, which requires every real irreducible summand of real type to appear with even multiplicity or to admit an invariant complex structure itself, and the resulting Hermitian form to have type (3,2)):
- H = SO₀(1,3) (no datum): V = 1 ⊕ 9; the 9 is odd-dimensional and irreducible of real type → expect NO.
- H = SO(3) (an observer n): V = 1⊕1⊕3⊕5 → the 5 is odd → expect NO.
- H = SO(2) (observer plus axis): compute charges; expect YES but with a continuous family of choices (count the parameters), none canonical.
- H = the little group of a null direction v (ISO(2) ≅ E(2)): compute; expect NO invariant complex structure, but record that v gives the maximal null 4-plane N_v of F2 and that N_v ⊗ ℂ extended by one isotropic vector of N_v^⊥/N_v gives a maximal isotropic 5-plane L with L ∩ L̄ ≠ 0 (a Dirac/generalised-complex structure, not a complex structure).
- H = stabiliser of a Weyl spinor at x (null direction plus screen phase): compute; expect NO on the full V.

Expected outcome: no canonical spacetime datum induces a compatible complex structure on V; the minimal data is an observer, an axis and a pairing, which is Lorentz-violating and non-canonical. PASS/FAIL here means the table is complete and each entry is proved (a representation-theoretic argument or an explicit obstruction), not that the answer is yes.

## 7. Follow-on A (run only if Test 1 passes) — the finite geometry as an indefinite (Krein) spectral triple

Using the (J, β) pair that Test 1 selects:
1. Define the Krein form (ψ,φ) = ⟨ψ, βφ⟩ on S and the Krein-adjoint D‡ = βD†β. Determine the space of odd operators D_F on S with D_F‡ = D_F and JD_F = D_FJ (the Lorentzian analogue of the step-two Dirac menu). Decompose it under su(4)⊕su(2)_L⊕su(2)_R with the Casimir machinery of `fst_check3.py` (`decompose`). Compare with 10 ⊕ 126. Record whether the antisymmetric 120 appears and whether the Majorana blocks are symmetric.
2. Determine the symmetry of the fermionic bilinear A(ψ,χ) = (Jψ, D_Fχ) block by block (Dirac block, right Majorana, left Majorana); for Grassmann fields only the antisymmetric part of a bilinear in identical variables survives. State which Yukawa channels survive.
3. Recompute the inner fluctuations a[D_F,b] and â[A₁,b̂] for a Chamseddine–Connes-form D_F in this setting (same construction as `fst_check3.py`, with the Krein conditions replacing Hilbert self-adjointness in the physical projection). Decompose. Record the Higgs content.
4. The bosonic Lorentzian spectral action is not established in the literature; do not invent one. As a controlled proxy, recompute the step-three quartic V = 4g²Tr(Φ⁴) − μ²Tr(Φ²) with the Euclidean trace but on the fluctuation space obtained in 3, and redo the doublet-splitting analysis of `potential.py` (which doublet is shifted by the ν_R vacuum; the ℓ²s² mixing coefficients). State explicitly that this is a proxy. Report whether the up-type doublet is still the shifted one and whether the light doublet acquires a mixing with the singlet.
5. Deliverable: a note `RESULTS_<date>_krein_triple.md` with the frozen expectations, the four sign tables, the menu decomposition, the bilinear symmetries, the Higgs content, and the proxy potential result, each labelled PASS/FAIL/INFORMATIVE.

## 8. Follow-on B (run only if Test 2 passes) — the breaking-pattern note

Write a short, self-contained note `NOTE_<date>_sm_from_complex_structure.md` (aim for four pages of mathematics, no programme history): definition of V with G; proposition that compatible complex structures have type (3,2) with stabiliser U(3,2) and compact part U(3)×U(2); proposition that the ν_R pure spinor's isotropic 5-plane defines such a J commuting with the polarisation; corollary that Stab(R) ∩ Stab(J) has Lie algebra u(1)⊕su(2)⊕u(3) and that unimodularity leaves the Standard Model group; the branching 16 → 1 ⊕ 5̄ ⊕ 10 and the hypercharge formula; a final remark stating precisely what this replaces in the programme (the discrete-sector derivation of the breaking pattern) and what it does not touch (the generation count, the connection, the dynamics). Include the numerical checks as an appendix with script names.

## 9. Follow-on C (run if Test 3 is negative, as expected) — record the obstruction

Write the representation-theoretic obstruction as a proposition with proof in the same note as Test 3 (`RESULTS_<date>_tests.md`): no H-invariant G-compatible complex structure on Sym²(T*X) exists for any H ⊇ SO(3) or for the null little group; hence the complex structure that selects the Standard Model is internal data. Connect it in one paragraph to the noncommutative-geometry reading in which that datum is the ν_R Majorana vacuum, and to fact F2 (what a null direction does give).

## 10. Optional exploration (only if A–C are complete): the light-cone parabolic reduction

For a null v, decompose the 16 under the Levi factor GL(4,ℝ)×SO(2) of Stab(N_v): expect Λ^{even}(N_v) and Λ^{odd}(N_v) with opposite SO(2) charge, i.e. 16 = (1+6+1) ⊕ (4+4). Compute Stab(N_v) ∩ (Spin(6)×Spin(4)) and Stab(N_v) ∩ U(3,2) and report their Lie algebras and their action on the 16. Report only; draw no physical conclusion without a further argument.

## 11. Rules, deliverables, honesty

- Work in `workplans/spectral_route_2026-09/`. Put new scripts in `scripts/`, notes at the top level of the folder, dated. Do not edit `canon/`, `gates/`, `paper/` or the predictions ledger; do not open a numbered gate. If a result deserves promotion, say so in the note and leave promotion to the human.
- Run scripts in the foreground with `python -u`; save every intermediate result to disk; if you use subagents, run at most three concurrently (this account's usage window is exhausted by larger fan-outs).
- Every claim in a note carries the script name and the printed number. Separate PASS/FAIL against frozen criteria from INFORMATIVE observations.
- Do not claim: a derivation of the gauge connection (the naturality bound, Gate 538, and the charged-graviton argument in `notes/design_report.md` §3 stand); a generation count; a Higgs-mass prediction (step three showed m_H is accommodated by the ratio y_ν²/y_t² ≈ 2, not predicted); a Lorentzian bosonic spectral action.
- If a test fails, report the failure with the numbers and stop the dependent follow-on; a clean negative is a deliverable.

## 12. Report format

End with a summary table:

| item | frozen expectation | outcome | numbers | what it changes |
|---|---|---|---|---|

followed by at most one page stating, for a reader who has not seen this folder, what is now established, what is refuted, and what the next decisive computation is.
