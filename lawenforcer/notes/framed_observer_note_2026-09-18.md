# Results: framed observers and the complex structure (2026-09-18)

Non-canonical; no gate. Script `scripts/framed_observer.py`; output `results/framed_observer_output.txt`; numbers `results/framed_observer_numbers.json`.

Question. The Standard Model is the stabiliser of (R, J_ℓ, ℓ). R is the observer's Euclideanisation (Q1, Q4). J_ℓ is a compatible complex structure of type (3,2) commuting with R, one point of the Pati–Salam orbit CP³ × S², and Test 3 proved that no Lorentz-covariant datum supplies it. Does a framed observer (n, u), a unit timelike vector and a unit spatial axis, supply it?

Setup. Concrete metric modes in the observer frame: V₊ = five traceless spatial modes ⊕ the lapse-like mode diag(1, ⅓, ⅓, ⅓); V₋ = three shifts ⊕ the conformal mode. The rotation L_u about u acts on V₊ with helicities ±2 (the plane of h₁₁ − h₂₂ and h₁₂ for u = e₃), ±1 (h₁₃, h₂₃), 0 (h₁₁ + h₂₂ − 2h₃₃) and 0 (lapse-like), and on V₋ with helicities ±1 (transverse shifts), 0 (longitudinal shift) and 0 (conformal). The helicity complex structure J_hel(u) is L_u/|m| on every nonzero-helicity plane (positive helicity holomorphic) and, on the two zero-helicity planes, the 90° rotation whose sign is fixed by the orientation classes of the finite geometry (ℓ ∈ (4̄, 1, 2): the class of J₊ is that of the 4̄ pure spinors, the class of J₋ that of the 2_R pure spinors; read off as Pfaffian signs from J_ℓ in the Clifford basis, transported by an orientation-preserving isometry on each block).

## FROZEN BLOCK (written before the run)

FO1 (PASS/FAIL). Every compatible complex structure J₋ on V₋ maps the conformal mode to a unit shift direction u, and is invariant under exactly the rotations about u: its stabiliser in so(3)_n is one-dimensional and spanned by L_u. The sphere of weak complex structures of a given class is the sphere of oriented axes. Certified on ten random J₋ to 10⁻¹².

FO2 (PASS/FAIL). For a fixed axis the compatible complex structures on V₊ invariant under L_u are exactly eight, four per orientation class, each preserving the helicity planes and acting as ±90° rotations on them, and isolated (the invariant tangent space at each has dimension 0); forty random-start minimisations of ‖[J₊, L_u]‖² over SO(6)/U(3) converge to one of them. Hence the framed-observer-invariant complex structures of the class of ℓ form four points per oriented axis, a two-dimensional locus with four sheets in the eight-dimensional orbit.

FO3 (PASS/FAIL, decisive). The positive-helicity condition selects one of the four on V₊, and with the class of the 2_R the structure on V₋ is the right multiplication R_u. J_hel(u) is a compatible complex structure commuting with R_n, unique for the given classes; its pure spinor line ℓ_J (the common null vector of Γ(v), v in the +i eigenspace) has the Test-2 stabilisers: {X ∈ ps : ρ(X)ℓ_J ∈ ℂℓ_J} of dimension 13 and {X ∈ ps : ρ(X)ℓ_J = 0} of dimension 12, the Standard Model. So a framed observer supplies the complex structure, and the datum ℓ is replaced by the frame axis and the two orientation classes.

FO4 (PASS/FAIL, the dictionary). With T_3R = −½R_u, T_3L = ½L_u^{quat} (left multiplication, equal to R_u on the plane of the conformal mode and the longitudinal shift and opposite on the transverse plane) and T_{BL} = (2/3)J₊^{hel} (sign convention recorded), L_u = (T_3L + T_3R) + (3/2)T_{BL} + C with C zero on V₋, commuting with J₊ and complex-traceless (an element of the Cartan subalgebra of su(3)): the spatial rotation about the frame axis is Q_em + ½(B−L) plus a colour Cartan element on the metric modes. [Corrected before the run: the first draft wrote Q_em + C; the helicities 2, 1, 0 of the three colour planes sum to 3 while B−L is 2/3 per plane, so the u(1) part of L_u on V₊ is J₊ = (3/2)T_{BL}, not T_{BL}.] Charges: transverse shifts ±1, conformal mode and longitudinal shift 0, the six positive modes ±2/3. Residual < 10⁻¹².

FO5 (INFORMATIVE). The axis u is the S² factor of the orbit, the R-doublet slot of the Majorana line: ν_R ↔ +u and e_R ↔ −u in the frame, and the neutral Higgs plane is spanned by the conformal mode and the longitudinal shift. The preference of the potential for the charged slot reads as a preference for reversing the axis relative to the Higgs vev.

Decision rule. FO3 decides. If it passes, the Standard-Model embedding is the stabiliser of the positive-helicity complex structure of a framed observer; if it fails, the framed observer narrows the orbit to a two-dimensional locus and no further.

Not claimed: that anything physical selects the axis (it is the Majorana slot, a gauge choice on the orbit until the Higgs vev breaks the symmetry); dynamics; the resolution of the alignment problem; a derivation of the gauge connection.

---

(Results follow below; nothing above this line was edited after the run.)

---

## Results (`scripts/framed_observer.py`; output `results/framed_observer_output.txt`; numbers `results/framed_observer_numbers.json`)

Setup certified. The rotation generators transported to the Clifford basis are G-antisymmetric and preserve V₊ ⊕ V₋; the rotation about e₃ has helicities ±2, ±1, 0, 0 on V₊ and ±1, 0, 0 on V₋, with the zero-helicity planes spanned by the axial shear and the lapse-like mode, and by the longitudinal shift and the conformal mode; the spin representation satisfies [ρ(X), Γ(v)] = Γ(Xv) to 2×10⁻¹⁴. J_ℓ from the ν_R line is real, compatible and block-diagonal, with Pf(J₊) = Pf(J₋) = +1 and sector (χ₊, χ₋) = (1, −1); the e_R line has the same J₊ and the opposite J₋.

FO1 PASS. For ten random compatible J₋: the image of the conformal mode has no conformal component (3×10⁻¹⁷) and unit shift part (5×10⁻¹⁴); the stabiliser in so(3)_n is one-dimensional and is the rotation about u = J₋(conformal) (residual 6×10⁻¹⁴).

FO2 PASS. The eight sign patterns on V₊ are compatible and L_u-invariant, four with each Pfaffian sign, and every invariant tangent space has dimension 0. All forty random-start minimisations converged to one of the eight (hits 5, 1, 5, 4, 12, 9, 2, 2).

FO3 PASS. The four positive-helicity structures (two zero-plane signs) are compatible, commute with L_u, and their pure spinor lines are one-dimensional with stabiliser dimensions (13, 12), the Test-2 values; their sectors are (−1, 1), (−1, −1), (1, 1), (1, −1), one in each chirality sector, and exactly one, (s₀⁺, s₀⁻) = (−1, −1), lies in the ν_R sector (1, −1) of the Majorana line, with Pf(J₊) = Pf(J₋) = +1 as for J_ℓ. So the two zero-plane signs are the orientation classes, and the framed observer with the ν_R sector fixed supplies a unique compatible complex structure whose pure spinor has the Standard Model as stabiliser.

FO4 PASS as corrected before the run. On V₋, T_3L + T_3R = L_u (with T_3R = +½R_u, T_3L = −½L_u^{quat}); on V₊, C = L_u − (3/2)T_{BL} commutes with J₊ (6×10⁻¹⁶) and is complex-traceless (9×10⁻¹⁶), with eigenvalues (±1, 0, 0, ∓1)i, the Cartan element diag(1, 0, −1) of su(3); with T_{BL} alone the remainder has the u(1) component −2. So L_u = T_3L + T_3R + (3/2)T_{BL} + C = Q_em + ½(B−L) + C. Charges: transverse shifts ±1, longitudinal shift and conformal mode 0, the six positive modes ±2/3; the kernel of T_3L + T_3R on V₋ is spanned by the longitudinal shift and the conformal mode.

FO5 confirmed in the reference computation: the e_R line gives −J₋, so the R-doublet slot of the Majorana line is the oriented axis, ν_R ↔ +u and e_R ↔ −u, and the neutral Higgs plane is that of the conformal mode and the longitudinal shift.

## Verdict

A framed observer supplies the complex structure. Its time direction gives the polarisation (Q1, Q4) and Pati–Salam; the positive-helicity complex structure of the rotation about its axis, with the two zero-helicity signs fixed by the requirement that the pure spinor lie in the ν_R sector, gives a compatible complex structure whose pure spinor has the Standard Model as stabiliser. The datum ℓ of Test 2 is therefore replaced by a frame axis and the sector of the Majorana line, which the finite geometry fixes. Test 3's theorem stands: no Lorentz-covariant datum does this; a frame does, and the frame's axis is exactly the Majorana slot, the S² factor of the orbit. Dictionary: the rotation about the frame axis is Q_em + ½(B−L) plus a colour Cartan element on the metric modes; the transverse shifts are the charged Higgs directions, the conformal mode and the longitudinal shift the neutral ones, and the six positive modes carry B−L = ±2/3.

What selects the axis is not settled: on the orbit it is a gauge choice until the Higgs vacuum breaks the symmetry, and the tree potential then prefers the reversed axis relative to the vacuum (RESULTS_2026-09-18_alignment_doublet_identity.md). Not claimed: dynamics; a derivation of the gauge connection; that the frame is anything other than a kinematic datum.
