# Min–max principles for the vacuum sign: a scoping (9 November 2026)

*Fork of the main session. The author chose "Scope min–max" after the creative pass
(`../creative_pass_2026-11-09/NOTE.md`, route (a)).

The question: can a min–max (saddle) principle select D5 from the record's own functionals? Such a principle minimises
over some directions and maximises over others. The scoping asks whether a principle of this kind can give a reason
for which directions are maximised, without a ghost and without declaring the split. Sitarz's fermionic spectral
action, the other item the 30 Oct survey left untested (`untested_corners_2026-10-31/working/survey_2026-10-30.txt`,
C17 l.531–545; Sitarz l.380), is scoped alongside (§4).

Tags: [R] record; [C] computed here (`working/norm_signs.py`, output `working/norm_signs_output.txt`); [A] argued here;
[L] literature; [P] Sitarz's paper. Not pre-registered, not committed. *14 Nov (record update): committed since, in ffc152a (11 Nov).*

**Refereed 9 Nov** (`../h10_scoping_2026-11-09/working/referee_mm_h10.txt`, items MM-1 to MM-12): 1 MUST-FIX,
3 SHOULD-FIX, 8 MINOR, all accepted and applied (§7). The main verdict stands. The Sitarz sub-grade was re-based.*

## 0. In brief

- **Verdict: CLOSED.** No min–max principle adds a route.
  - M1–M7 fall into one of four cases:
    - it reduces to the declared split (M3, M4, M7);
    - it maximises directions where the Majorana field is not (M1, M5, M6);
    - it maximises a mediator, which gives the anti-D5 sign (M2);
    - it needs ghost or constrained shape modes (the lemma, §2).
  - M8–M10 close on their own terms: prop:schur, the six tachyons, strict K2.
- **The lemma** [A].
  - The record's fermion-induced shape functional is Schur-convex and U(8)-invariant. Its fixed-norm maximum is the
    rank-one stratum, D5 and E tied (prop:schur; Theorem T [R]).
  - So a saddle prescription can fix κ only by maximising over the κ directions, and cannot fix η from it at all.
  - A propagating direction is linearly stable at a maximum of the potential only if its kinetic term is negative,
    which makes it a ghost (excluded by H0a).
  - A non-propagating maximised direction is a constraint: the cone, which is declared (scoping A: CIRCULAR).
  - It is the min–max form of the record's "ghost stable at a maximum: dead" (ADDENDUM l.81) and of `thm:lock`.
- **The check** [C; confirmed independently by the referee, who added a third reading].
  - Under the fibre's (6,4) form, every Majorana piece has positive norm in both geometric readings: the 126 as
    self-dual 5-forms, and S as a spinor square. The pieces are the (10,1,3), its parity partner and the (6,1,1).
  - Only the bidoublets are negative: the (1,2,2) in the 10 and the (15,2,2) in the 126.
  - So the principled maximisations, which act on negative-norm directions, never reach the vacuum's shape.
- **A corollary** [A; signs checked by the referee].
  - Maximising over a mediator coupled linearly to the condensate's marginals gives +Q², which is convex and anti-D5:
    the D-term sign. Mediators of this kind are negative-norm or auxiliary: the conformal mode, an auxiliary field, a
    Lagrange multiplier.
  - Only minimising over a positive-norm propagating mediator gives −Q², the D5 sign.
  - So, at tree level, the natural maximisers in physics push the wrong way.
- **Sitarz's action** (§4).
  - It is defined classically. Its second-order non-derivative terms, 3⟨Ψ|DΨ⟩² + ⟨Ψ|D²Ψ⟩ (as printed), have positive
    coefficients.
  - The paper uses the two-fermion piece ⟨Ψ|D²Ψ⟩, with a sterile fermion excluded from the trace, for the
    light-neutrino Weinberg operator [P]. Strict K2 forbids that sterile fermion.
  - Read as a Grassmann theory, the four-fermion term's Hartree and Fock pieces favour rank one [A; checked by the
    referee].
  - They are U(8)-invariant, so they tie D5 and E (NAS Fact 1).
  - Their size for κ depends on the regulator reading and on the cutoff's moments [ESTIMATE, §4].
  - **CLOSED for η; for κ at most MODEL-BUILDING.**
- **Consequence.** Route (a) of the creative pass is closed. What remains is route (b): a boson sector concave in a
  quantity D5 maximises, present for a job of its own. In the record that is the outside door, door 0 / H10 (§5).

## 1. The candidates

| # | principle | what it maximises | outcome here | grade |
|---|---|---|---|---|
| M1 | Gibbons–Hawking–Perry conformal rotation; Krein (indefinite) field-space metrics [L] | the negative-norm directions | The Majorana field is positive-norm in both readings [C, §3]. The negative sector is the two bidoublets [C]. That is consistent with the record's Krein bidoublet, whose Euclidean trace form on the (J₋, χ₋) triple has signature (0,8) (`RESULTS_2026-09-16_krein_triple.md` §4) [R]. | CLOSED |
| M2 | Lagrangian duality: KKT, Legendre transforms, multipliers, auxiliary fields | the dual variables | NAS row A10: a ghost when the multiplier multiplies a full-D trace; a finite-only constraint is declared, and the CCM axiom is D5 itself (`nonadditive_spectral_2026-10/NOTE.md` §3, l.142) [R]. An auxiliary mediator gives the D-term sign (§2 corollary) [A]. The record has the gauge D-terms as antiferromagnetic, η/α = −3.2 (`brainstorm_dynamics_2026-09-28/BRAINSTORM.md` l.159) [R]. | CLOSED |
| M3 | Thermodynamic duality: Gibbs variational principle, entropy representation | the entropy at fixed energy | Maximum entropy at fixed energy is equivalent to minimum free energy, which tends to minimum energy as T → 0 [L]. Nothing derives the split between maximum entropy and least action (`missing_ingredients_2026-09-22/ADDENDUM_2026-09-23_other_side.md` l.87) [R]. At high T the effective quartic is the running quartic at μ ~ πT, up to O(g⁴) matching terms; the shape-dependent thermal terms vanish as T → 0 (creative pass §2(a)) [A]. | CLOSED |
| M4 | Spectral min–max: Courant–Fischer, Ky Fan norms | the top mass at fixed norm | "Maximise the largest Majorana mass at fixed tr MM†" maximises a convex spectral function. That is κ restated, inside Theorem T(a) at U(8) level; the function is U(8)-invariant, so D5 and E tie [A; R]. | REFORMULATION |
| M5 | Lorentzian path integral, Picard–Lefschetz thimbles [L] | whatever the thimbles pick | For positive-norm modes the Feynman iε projects onto the lowest-energy state [L], so the dominant vacuum is the energy minimum [A]. Contours matter for the conformal mode (the record's covariant-contour and LMS work), which is M1. | CLOSED |
| M6 | Lorentzian maximin: Wall's HRT construction; timelike directions maximised, spacelike minimised [L] | the "timelike" (V4-type, negative) field directions | The Majorana shape modes are "spacelike" (positive) [C]. | CLOSED |
| M7 | Lexicographic tie-break: minimise energy, then maximise symmetry among degenerate minima | the stabiliser | It needs an exact shape degeneracy, which is B1, and loops lift it (W1). The tie-break is Michel's principle. Under compact PS it picks the sextet (AS audit item 3: 13 > 9) [R]. Under the fibre group it picks D5, but that is I2-03, graded REFORMULATION (`oa_gap_sweep_2026-11-02/REPORT.txt` l.190). The full analysis, O17, is unrun [R]. | REFORMULATION |
| M8 | Robust spectral action: minimise over fields, maximise over cutoff functions f | the choice of f | For every cutoff f ≥ 0 the whole finite potential is Schur-convex, with rank one at its fixed-norm maximum (RS prop:schur) [R]. So no choice of f, and no maximum over f, reverses the shape. | CLOSED |
| M9 | Saddle vacua and tunnelling-type measures (Vilenkin, Linde), which favour high vacuum energy [L] | the vacuum energy | In the spectral reading D5 is a saddle with six shape tachyons (crux paper l.2045-2061, as cited in `../cone_k2_scoping_2026-11-09/B_REPORT.txt` §2.1(c)) [R]. A universe nucleated there rolls down the tachyons [A]. | CLOSED |
| M10 | a-maximisation, F-maximisation (Intriligator–Wecht; Jafferis) [L] | the trial R-charge | These are genuine maximisation principles in quantum field theory, but they fix a superconformal R-symmetry and so need SUSY. Strict K2 excludes SUSY with PS-neutral supercharges (SPEC K2) [R]. | CLOSED by K2 |

## 2. The lemma and its corollary [A]

- **Setting.** The vacuum is a critical point of the full potential V. A saddle prescription declares it a local
  maximum along a set 𝓜 of field directions and a local minimum along the rest.
- **Step 1.** The record's shape functional from fermions, F, is a U(8)-invariant, Schur-convex function of the Takagi
  values on the unit sphere of Sym²(C⁸) (prop:schur; NAS Fact 1).
  - Its maximum is the whole rank-one stratum, where D5 and E tie. Its minimum is the balanced locus (Theorem T at U(8)
    level) [R].
  - So F can fix κ only if the κ directions lie in 𝓜. It fixes η under no min–max, since it is flat there.
  - A strictly convex function of the PS moment map has exactly D5's orbit as its maximum (T(a)). In the record such
    terms are bosonic, D-term type (AS item 4).
- **Step 2.** Consider a propagating field φ with Lagrangian ±½(∂φ)² − V(φ). Near an extremum, φ̈ − ∇²φ = ∓V″φ.
  - With the normal sign, a maximum (V″ < 0) is tachyonic.
  - With the ghost sign, a maximum is linearly stable.
  - So a maximised propagating direction is a ghost [L].
- **Step 3.** The record excludes ghosts (H0a).
  - The lock's escape needs π_f < 0 at a Euclidean momentum below 2m_R, a gauge ghost (thm:lock). Fakeon and Lee–Wick
    prescriptions do not supply it (`qg_bundle_scoping_2026-10/NOTE.md` l.189;
    `missing_ingredients_2026-09-22/ADDENDUM_2026-09-23_other_side.md` l.89) [R].
  - Step 2's ghost is a shape mode, not the gauge ghost. H0a excludes both, and the ADDENDUM lists "ghost stable at a
    maximum" as dead (l.81).
  - A maximised direction that does not propagate is a constraint. For the shape directions that is the cone, C2 or C3,
    imposed as a hard constraint. Scoping A grades it CIRCULAR: it is κ, or D5, at infinite strength [R].
- **Conclusion.** A min–max prescription fixes κ from the record's functionals only through ghost or constrained shape
  modes, and it cannot fix η from them at all. Either way it adds no route.
- **Corollary: mediators.** Take a mediator χ coupled linearly to a first-moment quantity Q(H), such as a colour or
  weak marginal of the condensate. Write its Euclidean potential term as ½ s a χ² + bχQ, with a > 0 and s = ±1.
  - With s = +1, χ is a positive-norm propagating mediator and is minimised. This gives −b²Q²/2a, which is concave: the
    D5 sign. This is part of the record's corrected exception class (AS audit §4; DISPOSITIONS.txt M1).
  - With s = −1, χ is negative-norm or auxiliary and is maximised. This gives +b²Q²/2a, which is convex: anti-D5, the
    D-term sign.
  - So the principled maximisers in physics push the wrong way when they act through mediators: the GHP-rotated
    conformal mode, auxiliary fields and multipliers.
  - Scope: linear (tree-level) couplings. A multiplier is the a → 0 limit, the constraint Q = 0. At one loop a GHP
    rotation leaves det^(−1/2) unchanged, so a mediator whose mass is affine in Q gives the bidoublet class's D5 sign
    (AS E1; BT) at its recorded 1–7 % of b.

## 3. The check: norm signs under the (6,4) fibre form [C]

`working/norm_signs.py`. Labels are (C₂ su(4) with C₂(4) = 15/8, j(j+1) for either su(2)); the su(2) labels ± are
conventions. The referee re-derived every row with independent code. It also added Sym²(16) under A ⊗ A, and built the
126 as Clifford 5-forms without a Hodge star (referee S2).

| reading | piece | dim_C | signature (+, −) |
|---|---|---|---|
| 10 = Λ¹(V6 ⊕ V4) | (6,1,1) | 6 | (6, 0) |
| | (1,2,2) | 4 | (0, 4) |
| 126 = self-dual Λ⁵ (*² = −1 checked; dimension 126 checked; PS-invariant) | (6,1,1) | 6 | (6, 0) |
| | (10,3,1)-type | 30 | (30, 0) |
| | (10,1,3)-type | 30 | (30, 0) |
| | (15,2,2) | 60 | (0, 60) |
| spinor: Spin(6,4)-invariant form ψ†Aψ, A = E₇E₈E₉E₁₀ (invariance checked on all 45 generators) | Weyl 16 | 16 | (8, 8) |
| | each chiral half | 8 | definite, opposite signs |
| | Sym² of a half (the Majorana S) | 36 | (36, 0) |

So the whole Majorana field is positive-norm in both readings, radial and shape directions alike. The negative-norm
sector is the two bidoublets: the (1,2,2) in the 10 and the (15,2,2) in the 126.

## 4. Sitarz's fermionic spectral action (arXiv:0808.4127, EPL 86 (2009) 10007)

- **What it is** [P].
  - The total action is S = Tr f((D + P_Ψ)²), with P_Ψ the projection on the fermion Ψ (eq. 6).
  - The heat-kernel expansion gives the usual fermion action at leading order. At the next order it gives the
    non-derivative combination Tr(DP_Ψ + P_ΨD)² = 3⟨Ψ|DΨ⟩² + ⟨Ψ|D²Ψ⟩ (eqs. 7–8, as printed), with positive
    coefficients.
    - For a unit Ψ a direct computation gives 2⟨Ψ|DΨ⟩² + 2⟨Ψ|D²Ψ⟩ (referee Z1). The signs are unchanged.
  - With the trace restricted to a "physical" subspace that excludes a sterile fermion (eq. 12), the paper uses the
    two-fermion piece ⟨Ψ|D²Ψ⟩. It gives σH\*HᵀσL-type terms: the light-neutrino Weinberg operator, with m_ν ~ 10⁻² eV
    for Λ = 10¹⁵ GeV.
  - The sterile N is gauge-neutral, which strict K2 excludes (SPEC K2). The four-fermion piece does not need it.
  - Ψ is treated as a classical vector. The paper gives no quantum definition, and says so ("requires more research").
- **What it is not.** It is neither a min–max principle nor a source of the right-handed Majorana vacuum. The record
  listed it as not analysed (NAS row B4) [R].
- **Its sign, read as a Grassmann theory** [A; checked at one loop with a 4D cutoff, referee Z2–Z4].
  - The four-fermion term c(Ψ̄D_FΨ)² with c > 0 contains the Majorana-sector pieces |ψᵀMψ|² and (ψᵀM†ψ)² + h.c.
  - Hartree, c|⟨ψᵀMψ⟩|²: it penalises the total pairing amplitude, which is log-enhanced by spreading, so it is
    smallest at rank one.
  - Fock, the exchange term: it comes from the (ψᵀM†ψ)² + h.c. pieces, carries the Pauli minus sign, and is largest
    at rank one.
  - This is the Stoner structure that the record's "Stoner's lesson" asks for (BRAINSTORM l.162-163): an interaction in
    the action, not one generated by the fermions.
  - Both pieces are functions of the Takagi values, so they tie D5 and E. They bear on κ only.
- **Its size** [ESTIMATE; corrected after the referee, MM-1].
  - Eq. 7's leading term is the fermion kinetic term, so it fixes the normalisation of Ψ: Ψ_c = Λ(2f₂/16π²)^½ Ψ.
  - Then c ≈ 2π²k f₀/(f₂²Λ⁴), with k = 2 (k = 3 as printed in eq. 8). The first version of this note took
    c ~ f₀/(16π²Λ⁴), which missed that normalisation by a factor of about 6×10³/f₂².
  - With loops cut at Λ, the exchange single trace is roughly 0.1–0.4/f₂² of the bosonic single trace. That is not
    negligible unless f₂ is of order one or more.
  - In a mass-independent reading it carries an extra (m_R/Λ)⁴ and is negligible.
  - In a Grassmann reading P² ≠ P, which adds a (Ψ†Ψ)² term at order Λ². The size is not under control.
  - In the spectral action f₂Λ² also sets the Planck mass, so f₂ is of order one only for Λ near the Planck scale.
    This is [A], not computed.
- **Grade.**
  - CLOSED for η: U(8)-invariant on the strict-K2 linear arena (NAS Fact 1).
  - For κ the sign is right, but the size depends on the regulator reading and on f₀/f₂², a property of the declared
    cutoff: at most MODEL-BUILDING.
  - It is not defined as a quantum theory.

## 5. What this leaves

- **Route (a)** (maximise over the internal state, minimise over the fields) is closed. The maximisations that occur
  in physics all act on negative-norm, auxiliary or constrained directions, and none of them reaches the vacuum's
  shape. The fermion functional is flat along η under any prescription.
- **Route (b)** is a boson sector concave in a quantity D5 maximises, stronger than the fermion trace, present for a
  job of its own. It remains, and it is outside the record's content.
  - The gauge fields do it through the running (W1) and fail on the numbers: the light doublet and GL-NR.
  - The bidoublet has the right sign at 1–7 % of b.
  - Every other boson in the content is too weak or declared (AS audit §4).
- **Still untested in the record:**
  - O17, which can only characterise;
  - door 0 / H10 (H10 scoped separately the same day).

  The PS-level gauge–Yukawa asymptotic-safety route with the full (10,1,3), frontier survey row 18, was done on 3 Nov:
  Test SPS-F, SPS-F-DEAD with residue for the fixed-order branch (`../safe_ps_full_2026-11-02/REPORT.txt`; BP l.1349).
  Its large-N_F branch is untested.

## 6. Limits

- The lemma is an argument. Its step 1 rests on prop:schur and Theorem T, which cover the fermion trace and the
  first-moment functionals. Second-moment terms (gauge loops) are outside T; W1 and the gauge-loop line cover them, not
  this lemma.
- The Sitarz sign is a reading checked at one loop by the referee. Its size is an estimate whose regulator dependence
  is not under control. The paper defines no quantum theory to check them against.
- The literature items [L] are from memory and were not re-read. The exceptions are Sitarz's paper, which the session
  and the referee read in full, and the record files, which were checked at the lines cited.

## 7. Referee dispositions (9 Nov)

All 12 MM items of `../h10_scoping_2026-11-09/working/referee_mm_h10.txt` were accepted and applied.

- **MUST-FIX.** [MM-1] The Sitarz size estimate missed Ψ's normalisation from eq. 7's leading term. The main session
  re-derived c = 2π²k f₀/(f₂²Λ⁴) from (f₀/32π²)·k·⟨Ψ|DΨ⟩² with Ψ = Ψ_c/(Λ(2f₂/16π²)^½). "CLOSED on magnitude" is
  replaced by "CLOSED for η; for κ at most MODEL-BUILDING".
- **SHOULD-FIX.**
  - [MM-2] The Weinberg operator comes from ⟨Ψ|D²Ψ⟩ with a sterile N that strict K2 forbids.
  - [MM-3] The fermion functional ties D5 and E; the lemma's step 1 and M4 are restated, which strengthens the
    conclusion.
  - [MM-4] SPS-F was done on 3 Nov.
- **MINOR.**
  - [MM-5] Step 3's citations and the two kinds of ghost.
  - [MM-6] The corollary's scope.
  - [MM-7] prop:schur is stronger than quoted.
  - [MM-8] Eq. 8 as printed against a direct computation.
  - [MM-9] The Hartree–Fock reading checked; it bears on κ only.
  - [MM-10] M8–M10 outside the four cases.
  - [MM-11] Wording.
  - [MM-12] `working/norm_signs.py`: exact key matching. Re-run, output identical.
