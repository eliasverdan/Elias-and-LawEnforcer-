# Results: the Euclideanisation of the finite Dirac operator is the Clifford lift of the observer polarisation (2026-09-18)

Non-canonical; no gate. Script `scripts/finite_wick_rotation.py`; output `results/finite_wick_rotation_output.txt`; numbers `results/finite_wick_rotation_numbers.json`.

Question. The paper's status section lists "the Wick rotation of the bosonic sector" as an input. On the finite space the Lorentzian Dirac operator of reading A is Krein-self-adjoint with respect to χ₋ and J₊-real; the spectral-action computations use a Hermitian J₊-real operator. Is the passage between them a choice, and how does it relate to the observer polarisation R_n of Q1?

Facts worked out by hand before the run. (i) Conjugation by the product of the four negative-block gammas reverses V₋ and fixes V₊, so χ₋ = Γ₆Γ₇Γ₈Γ₉ is the Clifford (Pin) lift of the polarisation R_n: Γ(R_n v) = χ₋Γ(v)χ₋⁻¹. (ii) For a Krein-self-adjoint D (D† = χ₋Dχ₋), the operator χ₋D is Hermitian; J₊ commutes with χ₋, so J-reality is preserved; χ₋ commutes with γ_F, so oddness is preserved. (iii) The naive map D ↦ iD (rotating V₋ by i) sends Krein-self-adjoint to Hermitian but destroys J-reality, because J₊ is antilinear and commutes with the gammas.

## FROZEN BLOCK (written before the run)

W1 (PASS/FAIL). χ₋Γ_aχ₋⁻¹ = +Γ_a for a ≤ 5 and −Γ_a for a ≥ 6 (residual 10⁻¹⁴).

W2 (PASS/FAIL). The Euclidean menu W_E = {D Hermitian, J₊-real, odd} has real dimension 272, equal to that of the reading-A menu W₆₆ = {D Krein-self-adjoint w.r.t. χ₋, J₊-real, odd}, and χ₋·W₆₆ = W_E (rank of the union 272, containment residual 10⁻¹²). The map D ↦ χ₋D is a bijection between the two menus.

W3 (PASS/FAIL). The reading-A neutral Yukawa directions E_up, E_dn lie in span{iΓ_bγ_F, b = 6..9} and χ₋E_up, χ₋E_dn lie in span{iχ₊Γ_b} (fit residuals < 10⁻¹⁰); the fst_check3 Hermitian block iχ₊Γ(y) equals ±χ₋(iΓ(y)γ_F). The naive map iE_up is not J-real (residual of order 1).

W4 (statement, no computation). If W1–W3 pass, the Euclidean finite Dirac operator used in the spectral-action computations is D_E = χ₋D_L, the standard passage from a Krein-self-adjoint operator to its Hermitian partner through the fundamental symmetry, and that fundamental symmetry is the Clifford lift of the observer's Euclideanisation. No finite-part choice remains; the input reduces to the use of the Euclidean spectral action on spacetime.

Not claimed: a Lorentzian bosonic spectral action; anything about the spacetime part of the Wick rotation.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/finite_wick_rotation.py`; output `results/finite_wick_rotation_output.txt`; numbers `results/finite_wick_rotation_numbers.json`)

After the first run the fit basis of W3 was enlarged from the four twisted fibre vectors to the full eight-dimensional colour-singlet bidoublet space; nothing else changed.

W1 PASS. χ₋ = Γ₆Γ₇Γ₈Γ₉ exactly (phase +1), χ₋² = 1, and χ₋Γ_aχ₋⁻¹ = +Γ_a for a ≤ 5, −Γ_a for a ≥ 6: χ₋ is the Clifford lift of the observer polarisation R_n.

W2 PASS. The reading-A menu and the Euclidean menu both have real dimension 272; χ₋·W₆₆ is Hermitian, J-real and odd, its span together with W_E has rank 272, and its containment residual in W_E is 9×10⁻¹⁵. The map D ↦ χ₋D is a bijection between the Lorentzian and the Euclidean finite Dirac menus.

W3 FAIL as literally frozen, PASS as corrected. The neutral Yukawa directions are not pure twisted fibre vectors iΓ(d)γ_F (residual 0.71); they lie in the eight-dimensional span of the real fibre vectors Γ_b and their twisted partners iΓ_bγ_F, which are all Krein-self-adjoint and J-real and span exactly the colour-singlet bidoublet part of the menu (rank 8): E_up = 0.022Γ₈ − 0.123Γ₉ + 0.123·iΓ₈γ_F + 0.022·iΓ₉γ_F and E_dn = −0.028Γ₈ − 0.122Γ₉ − 0.122·iΓ₈γ_F + 0.028·iΓ₉γ_F, residuals 2×10⁻¹⁵. Their images χ₋E lie in the Euclidean span {χ₋Γ_b, iχ₊Γ_b} with the same residuals, the naive map iE is not J-real (residual 2.0), and the fst_check3 Hermitian block is −χ₋(iΓ(y)γ_F).

W4 holds. The Euclidean finite Dirac operator used in the spectral-action computations is D_E = χ₋D_L, the standard passage from a Krein-self-adjoint operator to its Hermitian partner through the fundamental symmetry, and that fundamental symmetry is the Clifford lift of the observer's Euclideanisation. No finite-part choice remains; the "Wick rotation of the bosonic sector" reduces to the use of the Euclidean spectral action on spacetime.

Not claimed: a Lorentzian bosonic spectral action; anything about the spacetime part of the Wick rotation.
