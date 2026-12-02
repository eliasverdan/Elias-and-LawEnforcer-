# The indefinite-trace lemma: Krein weights, indefinite spectra and the Y¹⁴ trace (28 October 2026)

*The author asked whether the full Lorentzian trace over Y¹⁴, whose mathematics has not been developed, still leaves a
window for the vacuum bit, and then (28 Oct): "Write the indefinite-trace lemma as a short note: Schur on the Majorana
block for any PS-invariant weighted trace, and the two ways to flip the Li sign. Have it refereed; commit nothing."*
- *Exploratory and not pre-registered. Refereed on 28 Oct: 2 MUST-FIX, 7 SHOULD-FIX and 11 MINOR, all accepted (§8).
  Committed 28 Oct. No record file is edited; §6 lists what a record turn would change.*
  - *29 Oct: §6's record lines were applied in the closure turn (`../dynamics_blueprint_2026-10/NOTE.md` §9.4),
    except the two restatement edits, which wait for the author.*
- *Aliases (paths from this folder):*
  - *RS = `../../../restatement_paper/restatement.tex`; MONO = `../../../paper/sm_from_lorentzian_metrics_standalone_clean.tex`;*
  - *NAS = `../nonadditive_spectral_2026-10/NOTE.md`; BY = `../dynamics_options_2026-10-13/working/B_y14.txt`;*
  - *BP = `../dynamics_blueprint_2026-10/NOTE.md`; LLR = `../../RESULTS_2026-09-26_lorentzian_lock_rerun.md`;*
  - *P1 = `../missing_ingredients_2026-09-22/working/P1_ncg.md`; SYN = `../missing_ingredients_2026-09-22/SYNTHESIS.md`;*
  - *BT = `../bidoublet_tilt_2026-10/NOTE.md`; REF = `working/referee.txt`, with its checks rc1–rc3 in
    `working/referee_checks/`.*
- *Tags: [R] record; [A] short argument here; [C] computed here (`working/itl_checks.py`, output alongside); [C, ref]
  computed by the referee; [I] inference.*

## 0. Short answer

- **What the record already had** [R].
  - At the a₄ level the core of this lemma has been in the record since 22 Sep.
  - The commutant of PS on the one-family H_F is four-dimensional, so every gauge-invariant weight is a sector weight.
  - For any such weight, the Majorana quartic is (w_pR + w_aR)(1,−4,4). That equals one eighth of the SU(2)_R kinetic
    coefficient, which in turn equals the Majorana field's kinetic coefficient.
  - So the four Krein forms give the Li sign only with ghosts (P1 l.55–99, Finding 1.1; SYN l.231; RS l.1789–1790 and
    l.2460–2462).
  - The first draft of this note re-derived this without citing it (REF S4).
- **What this note adds.**
  1. **Fact 1 for any weight** (§2(a)–(c)). Weights may be complex, non-Hermitian, and operator-valued on an extra factor
     whose spectrum has either sign.
     - Fact 1 (U(8) invariance, hence no η_eff) survives for every functional of the operator data that is invariant
       under joint unitary conjugation.
     - It fails for functionals that use the PS generators themselves.
  2. **The lock beyond a₄** (§2(d)). The lock holds with one effective cutoff, f_ρ(v) = ∫ f(v + w) ρ(dw), under four
     conditions: weights trivial on the 4D factor, a regulator that is a function of the total D², a finite effective
     cutoff, and a real trace. A rank-one preference then forces the same trace's SU(2)_R form factor negative below
     2m_R.
  3. **The Dirac blocks on** (§2(e)). A weighted trace over a separate factor is then a 4D sector-weighted spectral
     action, with one effective cutoff per sector.
  4. **The Y¹⁴ dichotomy** (§4).
- **Routes to Li's sign** (§3.1).
  - Inside §2(d), two routes, B1 and B2:
    - **B1**, a negative net weight on R ⊕ R̄. It also flips the Majorana field's own kinetic term (a ghost, door H0a).
    - **B2**, a sign-changing effective cutoff, with π_{f_ρ} < 0 below 2m_R.
  - **B3**, a reflected composition. It needs tachyonic neutrinos. The gap is empty at M = 3 × 10⁻⁴ for cutoffs with
    f₀ = O(1); opening it there needs f₀ ≲ M|f′(0)|, which means strong coupling (REF S2).
  - **B4**, momentum-split or product-of-factor-trace regularisations. These lie outside §2(d) and outside `thm:lock`
    itself, and can prefer rank one at the physical scale with a healthy form factor (rc3 X2, X3).
    - There the sign is set by the regulator's shape, which is a choice.
    - So B4 reformulates the declared sign rather than deriving it [I].
- **The (7,7) trace** (§4).
  - **Horn 1: the Majorana field on the fibre's own spinor module.** PS must then act on V: the charged graviton,
    CLOSED given H7. The record's one (7,7) construction, MONO's compactified vacuum J-trace, is horn 1 and carries no
    Majorana block.
  - **Horn 2: a separate internal factor.** At φ = 0 and constant fields no definition gives η_eff, so on the strict-K2
    linear arena horn 2 does not select D5 at tree level. On the cone it gives Li's sign only through B1–B3, within
    §2(d)'s class, or through a regulator choice (B4).
  - **Not examined:** the one-loop U(8)-breaking carriers (the complex bidoublet, the gauge tilt) with per-sector
    effective cutoffs. *31 Oct (Test PSC, `../untested_corners_2026-10-31/NOTE.md` §3): examined for route B2: no per-sector cutoff in the registered family is healthy at D5, so the carriers do not arise there. The bidoublet's tree fluctuation operator stays affine in ρ_B with per-sector cutoffs, but BT's sign theorem also needs it positive, which a sign-changing f_R does not guarantee (PSC part 6a).*
- **Two record residues.**
  - BY (O8) inherits the lock through MONO's vacuum factorisation. That factorisation's finite factor is the fibre Dirac
    operator at the PS vacuum, with no Majorana block, so §4's dichotomy has to replace that step.
  - MONO's eq:seven-seven-jtrace writes the (7,7) J-trace as a product of factor traces for general f. That is an
    identity only for the heat kernel (rc3 X3).
- **Proposed grade** [I, for the author, scoped as the referee proposed]:
  - Horn 1: CLOSED (theorem), given H7. *3 Nov: or given 𝒦 (Lemma G), or given H0b and H2 (Lemma F), under the Clifford compatibility the record states (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
  - Horn 2: CLOSED (theorem) at tree level on the strict-K2 linear arena, for every definition in §2(b)'s class.
  - The cone: closed within §2(d)'s class. B3 is tachyonic, and B4 is a regulator choice. *(30 Oct, spectral-action audit, its §3 L-1: with sector-dependent cutoffs `thm:lock` forces only the symmetric-phase SU(2)_R form factor negative in route B2, and the unbroken sector stays healthy if π_L ≥ 4|π_R|; only the cone is affected, and strict K2 excludes it.)* *(9 Nov, noted 12 Nov: the cone is admissible as a declared structure; cone scoping A, ADMISSIBLE-NOT-REALISED, `../cone_k2_scoping_2026-11-09/`; see SPEC K2.)* *(31 Oct, Test PSC, refereed: L-1 answered. A ghost or tachyon does result at D5, in the 56 partners (on the cone, its six colour-triplet ones: the record-turn referee, `../untested_corners_2026-10-31/working/referee_record_2026-10-31.txt` §1.1) and in W_R, for every kept pair; the partner lock is a theorem for every admissible cutoff under its hypotheses.)*
  - The one-loop carriers with per-sector cutoffs: not examined. *31 Oct: examined, Test PSC (see l.61).*
  - The definability of the (7,7) trace (S3-LOR) stays open as mathematics.

## 1. Setting

- **(S1) The finite space** [R: `scripts/fst_check2.py` l.11–47; `scripts/dt_fin.py` l.5].
  - H_F = C³² = S(V₊) ⊗ S(V₋), with the ten Cl(6,4) generators Γ^a.
  - χ₊ is +1 on the "4", χ₋ is +1 on 2_L, and γ_F = χ₊χ₋.
  - J = C ∘ conj, with J² = 1.
  - Particles sit in the "4": L = (4,2,1) and R = (4,1,2). L̄ and R̄ are their conjugates; J maps R to R̄.
  - PS acts by Cl⁰(V₊) ⊕ Cl⁰(V₋).
- **(S2) NAS Fact 1's conditions** (NAS l.57–63).
  - The fields are constant.
  - Every Dirac-type block is off: φ = 0, and the (15,2,2) too.
  - There is no PS gauge background.
  - H enters as M = THTᵀ, without Clebsch weights.
  - The Majorana block is D(H) = M + M†, with M = Σ_ab H_ab |Jr_a⟩⟨r_b| mapping R to R̄. H is complex symmetric.
  - With l = Σ c_a r_a, `fst_check3.majorana_on(l)` = D(conj(ccᵀ)). This equals D(llᵀ) for real coordinates, as in the
    record's uses (REF m3).
  - The spectrum of D(H) is {±σ_k} plus sixteen zeros, where the σ_k are the Takagi values of H (RS `lem:density`;
    C3).
- **(S3) The weight.**
  - Any operator 𝒦 on H_X ⊗ H_F that commutes with 1 ⊗ π(PS). Nothing else is assumed: not positivity, not
    Hermiticity, not reality.
  - H_X is everything else: the base, the fibre, any further modes.
  - A is any operator on H_X, so A ⊗ 1 commutes with 1 ⊗ D_F² for every D_F.
- **(S4) For part (d).**
  - H_X = L²(R⁴) ⊗ H_V and A = −∂² ⊗ 1 + 1 ⊗ B. The 4D factor enters as in RS `lem:density` (Euclidean), or as in the
    Feynman class of RS `rem:lockscope` (iii), in its Euclidean-reduced (Lemma W) convention.
  - The weights act trivially on the 4D factor: 𝒦_s = 1 ⊗ k_s, per unit volume (per unit fibre volume for a
    non-compact fibre).
  - The regulator is a function of the total operator, f(A ⊗ 1 + 1 ⊗ D(H)²). A momentum-split prescription, or a product
    of factor traces, does not qualify (REF M2).
  - The effective cutoff f_ρ(v) := Tr_V[(k_R + k_R̄) f(v + B)] is finite. It is defined by the holomorphic calculus,
    which covers a non-normal B.
    - The bare flat (6,4) vertical density of states is infinite: with a fibre-momentum cutoff R it grows like R⁸
      (rc3 X4; MONO l.15160–15166).
    - So this needs a fibre regularisation that keeps the one-variable form.
- **(S5) Reality.** Either of two conditions:
  - The weights are J-compatible, J𝒦J⁻¹ = 𝒦. Then k_R̄ = conj(k_R) and ρ is real (P1 l.58).
  - Or a real-part rule Re(e^{iθ} ·) is applied to the trace before shapes are compared, as LLR does. Then (d) holds
    with Re(e^{iθ} f_ρ).
  - If B has negative spectrum, the admissibility of f_ρ also needs exponential moments of its measure ν (REF S1).
- **(S6) Sign convention.**
  - The Majorana block enters with the base momenta's sign in the Euclidean-reduced convention, as +D(H)². The opposite
    sign is B3. In Lorentzian form the healthy γ_F D_E squares to −D_E² (RS l.1610–1612), so the convention matters.
  - Negative eigenvalues of B are tachyonic 4D modes, a pathology in their own right (REF m8).

## 2. The lemma

**(a) Schur.** 𝒦 = Σ_s 𝒦_s ⊗ P_s, summed over s ∈ {L, R, L̄, R̄}, with the 𝒦_s arbitrary operators on H_X.
- *Proof.* Under SU(4) × SU(2)_L × SU(2)_R the four sectors are irreducible, pairwise inequivalent and multiplicity-free:
  4 ≇ 4̄, and the two doublets belong to different factors. By Schur's lemma an intertwiner is a scalar on each sector
  and zero between sectors. Tensoring with H_X makes each scalar an operator on H_X.
- This is P1's commutant (P1 l.55–58).
- **Checks.**
  - [C2] The commutant of the 21 generators on C³² has dimension 4.
  - [C, ref rc1 R2] The same, from group elements and in another Clifford basis. The controls give 10 when su(2)_R is
    dropped, and 8 when so(6) is replaced by so(4) + so(2).

**(b) Fact 1 for any weight.** For any f for which the trace exists,

  Tr 𝒦 f(A ⊗ 1 + 1 ⊗ D(H)²) = c₀ + Σ_{k=1}^{8} Φ(σ_k²), with Φ(x) = Tr_X (𝒦_R + 𝒦_R̄) f(A + x) and c₀ = 8 Tr_X (𝒦_L + 𝒦_L̄) f(A).

- The trace depends on H only through its Takagi values, so it is invariant under H → WHWᵀ for W ∈ U(8).
- **The general class.** Every functional of (D(H), 𝒦, A, J, γ_F, χ±) that is invariant under joint unitary
  conjugation is U(8)-invariant.
  - U(8) acts by unitaries V_W, with V_W D(H) V_W† = D(WHWᵀ). V_W acts only on the R and R̄ indices and preserves each
    sector, while by (a) 𝒦 acts on each sector as 𝒦_s ⊗ 1.
  - So V_W commutes with 𝒦, with A ⊗ 1, and with J, γ_F and χ± (rc1 R5).
- **Outside the class.** Functionals that use the PS generators themselves. For example Σ_a Tr(T_a D T_a D) separates
  the product line from the isospectral entangled line, 1.4529 against 1.2300 (rc1 R6). *31 Oct (Test PSG, its control C1, confirmed by its referee): the two lines are mislabelled. With H = l lᵀ the Majorana block pairs Σ conj(l_a) r_a, which in rc1's random complex basis is neither product nor maximally entangled ((6,1,1) fractions 0.1901 and 0.2120). The intended product and entangled pair gives 3.3800 against 0.8450. The conclusion, that such functionals are not U(8)-invariant, stands.*
- *Proof.* D(H)² is M†M on R and MM† on R̄, and zero on L ⊕ L̄. Both blocks have eigenvalues σ_k². By (a) the weighted
  trace splits by sector.
- **Checks.**
  - [C4] 20 random cases, four cutoffs (complex and sign-changing among them), complex weights: 5 × 10⁻¹⁵. Nested traces,
    products and a weighted log|det|: 4 × 10⁻¹⁵. rc1 R6 tests the full complex determinant (7 × 10⁻¹⁴).
  - [C6] The reduction holds to 5 × 10⁻¹⁵.
  - [C8] With A of either sign and arbitrary non-Hermitian 𝒦_s: 1.4 × 10⁻¹⁴.
  - [C5] Control: a weight outside the commutant breaks the invariance at O(1). Two are tested: one random on R, and one
    colour-non-universal, with the lepton slot weighted 3.

**(c) Odd part.** Tr 𝒦 (1 ⊗ D(H)) g(A ⊗ 1 + 1 ⊗ D(H)²) = 0 for every g.
- *Proof.* D(H) maps R to R̄ and back, and vanishes elsewhere. 𝒦 and g(…) preserve each sector, so the product has no
  sector-diagonal part.
- [C7] The odd part is below 10⁻¹⁵ (rc1 R7: 2 × 10⁻¹⁴). For a generic weight it is O(1).

**(d) The lock beyond a₄.** Assume (S4)–(S6). Let ρ be the measure with f_ρ(v) = ∫ f(v + w) ρ(dw) = Tr_V[(k_R + k_R̄)
f(v + B)], and suppose ∫∫ (1 + u)|f(u + w)| du |ρ|(dw) < ∞. Then:

  1. **The density.** The H-dependent density is V_ρ(m) = Σ_k F_ρ(m_k), with F_ρ(m) = ∫₀^∞ u f_ρ(u + m) du. This is RS
     `lem:density` with f_ρ in place of f.
  2. **The shape identity.** For every spectrum m′ of the same norm, V_ρ(M,0,…,0) − V_ρ(m′) = ∫₀^M μ(s) π_{f_ρ}(4s) ds,
     with the weight μ ≥ 0 of RS `thm:lock`.
  3. **The form factor.** If f_ρ is admissible (RS l.1699–1707), the part of the same weighted trace quadratic in an
     SU(2)_R field strength is a positive constant times ∫ tr F̃F̃ π_{f_ρ}(p²/Λ²).

So a rank-one preference at M = (m_R/Λ)² forces π_{f_ρ} < 0 at some p ≤ 2m_R. There the weighted trace's own SU(2)_R
form factor is negative.

- *Proof.*
  - Exchange the w-integral with the 4D momentum integral of `lem:density`'s proof; Fubini applies by the hypothesis.
    Up to the positive 4D factor, Φ becomes ∫₀^∞ u f_ρ(u + x) du.
  - `thm:lock`'s proof uses only this form and the integrability of f_ρ. The linear terms cancel at fixed norm.
  - `lem:formfactor` is proved by superposing exponentials, so it applies to f_ρ as to any admissible cutoff.
  - The fermions charged under SU(2)_R are exactly R ⊕ R̄, with equal Casimir weight. Their weights and extra spectrum
    are the ones that make up ρ.
- **Checks.**
  - [C9a] `thm:lock`'s kernel identity holds for signed f_ρ.
  - [C9b] A scan of 400 signed effective cutoffs: 231 prefer rank one, and all 231 have π_{f_ρ} < 0 on [0, 4M].
  - Both check the theorem at the level of f_ρ. The end-to-end check, with an actual extra factor, is the referee's rc2
    [C, ref]:
    - E1: the 128-dimensional weighted trace equals c₀ + Σ F_ρ(σ_k²) to 10⁻¹⁵, with complex non-Hermitian weights and a
      B of both signs.
    - E3: the same trace's SU(2)_R coefficient is 6 f_ρ(0), while SU(2)_L uses ρ_L.
    - E4: the massive-mode kernels sum to π_{f_ρ}, the w < 0 modes included.
    - E5: the μ/π identity holds to 1.7 × 10⁻⁹.
    - E6: under a real-part rule, 152 of 300 cases prefer rank one, and all have π < 0 on [0, 4M].
- **The heat kernel.** For f(u) = e^{−τu}, f_ρ = c(τ) f. Here c(τ) = ∫ e^{−τw} ρ(dw) is the extra factor's weighted heat
  trace, wherever it exists.
  - c(τ) is the vertical factor of MONO's factorised heat trace (l.15064–15067).
  - The shape preference is c(τ) times the positive-trace one, and so is the induced SU(2)_R coefficient.
  - Li's sign holds if and only if c(τ) < 0. The SU(2)_R kinetic term is then negative at every momentum.
- **Outside (d)** [C, ref rc3; REF M2]. Two kinds of regulator escape it:
  - **A weight on the 4D factor**, Tr g(−∂²) f(…), with g and f smooth positive steps (X2). It prefers rank one at
    M = 3 × 10⁻⁴, with π_{gf} > 0 at every momentum.
  - **The product-of-factor-traces prescription**, V = Σ_k f(m_k) (X3). A Gaussian f > 0 prefers rank one at
    M = 3 × 10⁻⁴, 10⁻² and 0.3, with π_f > 0.
  - Both also escape RS `thm:lock`, which is stated for functions of the total D² (`lem:density`).
  - In both, the shape is set by the regulator itself: F_h″(0) = ∫ u g(u) f″(u) du in the split form, f″ in the product
    form. The Li sign becomes a property of the regulator's shape [I].

**(e) The Dirac blocks on** [A; C12]. Take any finite D_F and any 𝒦 as in (S3). Then

  Tr 𝒦 f(A ⊗ 1 + 1 ⊗ D_F²) = Σ_s Tr_F[P_s f_{ρ_s}(D_F²)], with f_{ρ_s}(v) = Tr_X 𝒦_s f(A + v).

- So a weighted trace over a separate factor is a 4D sector-weighted spectral action, with one effective cutoff per
  sector.
- *Proof.* A ⊗ 1 and 1 ⊗ D_F² commute. Apply the spectral calculus in A, then (a).
- **Checks** [C12]. The identity holds to 1.8 × 10⁻¹⁴.
  - With a colour-universal quaternion bidoublet, U(8) survives (10⁻¹⁴), because a rotation of L compensates.
  - With a complex bidoublet, up ≠ down, it is broken at 5 × 10⁻², as NAS c1 T6 found. That is where the U(8)-breaking
    carriers live.

## 3. What follows

### 3.1 Routes to Li's sign (one family, constant fields)

| route | how | what comes with it |
|---|---|---|
| B1 | a negative net weight k_R + k_R̄ (in the heat-kernel case, c(τ) < 0) | the same trace's SU(2)_R form factor carries the same sign, and so does the Majorana field's own kinetic term (P1 Finding 1.1). In the heat-kernel case the whole H sector is multiplied by c(τ), so H itself is a ghost (BP H0a) |
| B2 | a sign-changing effective cutoff f_ρ | π_{f_ρ} < 0 below 2m_R (`thm:lock`) |
| B3 | a reflected composition | outside (d), with tachyonic ν_R. LLR's gap (8 333 of 90 000 cases) is empty at M = 3 × 10⁻⁴ for cutoffs with f₀ = O(1) (LLR l.193–194, l.219–220; RS l.1221–1222). The admissible, positive f = (1+ε)e^{−u} − e^{−2u} opens it there for ε < 1.5 × 10⁻⁴, at f₀ = ε, that is g² ≈ 5 × 10⁵ (rc3 X1) |
| B4 | a momentum-split or product regularisation | outside (d) and `thm:lock`. The form factor is healthy, and the sign is the regulator's (rc3 X2, X3) |

- **Completeness.** Within (d), {f_ρ not ≥ 0 on [0, M]} is exactly B1 ∪ B2. So under (S4)–(S6) the list is complete
  (REF, points checked).
- **Declared kinetic terms.** Suppose the gauge kinetic terms are declared rather than induced.
  - Then B1 and B2 are a declared bosonic term: a sign-flipped single trace. *31 Oct (the partner lock, `../untested_corners_2026-10-31/NOTE.md` §0 item 1; BP H14′): with only the gauge kinetic terms declared, B1 and B2 still induce the Majorana kinetic term from the same trace, and at a stationary D5 the 56 partners then have a Euclidean zero below 2m_R; they land in H13 only if the Majorana kinetic term, or another H-dependent term, is declared too.*
  - By RS `prop:shapes` its sign alone makes rank one the strict fixed-norm minimum. A declared positive double trace is
    still needed for boundedness (NAS row A11b: declared). A double trace alone, row A11a, is closed.
  - The partner-slope closure of H14 does not transfer to B1 (REF S5).
    - The partner masses use the R-sector cutoff: 2g′(0) = −2∫f_ρ.
    - The Einstein–Hilbert term uses the total weight.
    - So the partners can be stable while gravity stays attractive through L and L̄. *31 Oct: stable at q = 0 only. By the partner lock the kernel turns negative below 2m_R; for f_R = −e^{−u} at M = 0.01 it is +0.0199 at q = 0, crosses zero at q = 2M and is −0.0198 at 4M (units 8/16π²; `../untested_corners_2026-10-31/working/referee_record_2026-10-31.txt` S1).*
  - B1 with declared kinetic terms therefore lands in H13. The reason is that a negative R-sector weight is itself a
    declaration: no healthy datum supplies it (§3.2).
- **Gravity.** γ_F, χ₊ and χ₋ have Tr β = 0. As weights they induce no Einstein–Hilbert or cosmological term from H_F,
  so such a trace cannot also be the one that supplies gravity (H14′, H23; rc1 R8).
- **η_eff.** No route gives η_eff at φ = 0 (part (b)).
  - So on the strict-K2 linear arena no weighted trace selects D5 at tree level.
  - On the cone, a U(8)-invariant Li sign alone would select D5 (NAS l.47–48; RS `prop:shapes`). There the trace
    supplies that sign only through B1–B4.

### 3.2 The record's four Krein forms as weights

P1 l.89–99 has this table at a₄. It is recomputed here (C10) and by the referee (rc1 R8, which adds the last three
columns).

| β | k_R + k_R̄ | YM coefficient −Σ_a Tr(β T_a²): SU(4), SU(2)_L, SU(2)_R | Majorana kinetic | bidoublet kinetic | Tr β / 32 (EH) | shape (heat kernel, ‖H‖ = 1.3) |
|---|---|---|---|---|---|---|
| 1 | +2 | +120, +12, +12 | +2 | +4 | 1 | the spread is lowest: the lock |
| γ_F | 0 | 0, 0, 0 | 0 | 0 | 0 | blind to H |
| χ₊ | 0 | 0, 0, 0 | 0 | 0 | 0 | blind to H |
| χ₋ | −2 | 0, +12, −12 | −2 | 0 | 0 | rank one is lowest; D5 ties with the entangled rank-one line (U(8)) |

- **γ_F and χ₊ are J-odd**: Jγ_FJ⁻¹ = −γ_F and Jχ₊J⁻¹ = −χ₊. For J-real D and real f, Tr β f(D²) is real and equals
  minus its own conjugate, so it vanishes, Dirac blocks on included (REF m11).
- **χ₋** is the fibre's own Krein form (RS l.1216–1218). It flips the sign by route B1.
  - The price is an SU(2)_R ghost and a Majorana-field ghost.
  - It induces no SU(4) kinetic term, no bidoublet kinetic term and no Einstein–Hilbert term.
  - As the fermions' Krein form, it makes ν_R tachyonic (RS `prop:lorentzian` (ii)).
- **Bare or composed weight** (REF S3(b)).
  - Under the record's product rule the composed fundamental symmetry is β = β_M ⊗ β_Fγ_F (RS l.1176). The map
    β_F ↦ β_Fγ_F swaps 1 ↔ γ_F and χ₊ ↔ χ₋ (rc1 R8).
  - The healthy datum β_F = γ_F has weight 0 bare (blind) and 1 composed (the lock).
  - The literal datum β_F = χ₋ has weight −2 bare (route B1, with ghosts) and becomes χ₊ when composed (blind).
  - χ₋ arises as a composed weight only from β_F = χ₊, which has no real mass shells (RS `prop:lorentzian` (i)).
  - Neither reading gives a healthy Li sign.

### 3.3 Three families

- With family-graded 𝒦_s, only part (b)'s U(8) invariance and part (c) hold. The reduction to Takagi values does not
  (REF m6). Family-graded weights are declared (NAS §2.2).
- Part (d) with family-universal weights and family-dependent Majorana Yukawas, H = H₈ ⊗ Y [A]:
  - The shape is governed by f_eff(v) = Σ_j y_j⁴ f_ρ(y_j² v), and π_{f_eff}(q) = Σ_j y_j⁴ π_{f_ρ}(y_j² q).
  - So a rank-one preference forces π_{f_ρ} < 0 somewhere on [0, 4M y_max²].
  - The window is set by the heaviest Majorana mass (REF m6).

## 4. The Y¹⁴ trace

- **What is open** [R].
  - No (7,7) trace is defined off the compactified PS vacuum (S3-LOR; BY (O1)).
  - MONO `rem:spectral-scope` (l.4885–4890) says that a reformulation as an indefinite spectral triple "would require a
    signature-(7,7) construction not presently available in the literature".
  - The record's one (7,7) construction is MONO `thm:seven-seven-vacuum-jtrace` (l.15090–15112): a J-regularised trace
    at the PS vacuum ε = I, compactified and ultrastatic.
    - Its J is MONO's own: 1 − 2P₋ on the conformal mode, corrected to a GHP rotation of the conformal tower
      (`rem:conformal-index-correction`).
    - Its base factor is the ordinary Euclidean trace.
    - It is not one of the β-weighted traces of §3.2 (REF S3(c)).
  - RS open problem (a) includes "Lorentzian spectral actions beyond the one-sided cutoff class" (RS l.2478–2480).
- **The dichotomy** [A].
  - A Y¹⁴ trace sees the bit only if the Majorana field enters its Dirac operator, and that operator carries the vertical
    term Γ^a∇_a.
  - Since Cl(6,4) ⊗ C ≅ M(32, C), every module of the ten Γ^a is C³² ⊗ C^n. PS must act either on the multiplicity
    space or by rotating V.
  - **Horn 1: the fibre's own spinor module.**
    - PS acts on C³² and must rotate the index a, that is, act on V. This is H6's second way: the graviton carries
      colour (RS `cor:separate`; BP l.504–509). CLOSED, given H7.
    - MONO's own operator lies here: it gauges so(6,4) on the fibre spinor (eq:gauge-D, MONO l.26877–26884).
  - **Horn 2: a separate internal factor.** At constant fields the operator is A ⊗ 1 + 1 ⊗ D_F².
    - A is built from the base and the fibre, including the fibre's spinor index, which is now PS-neutral.
    - By §2(e) the weighted trace is a 4D sector-weighted spectral action, with one effective cutoff per sector,
      whatever D_F is.
    - At φ = 0, with constant fields and no gauge background, no definition in §2(b)'s class gives η_eff. So on the
      strict-K2 linear arena horn 2 does not select D5 at tree level.
    - On the cone, Li's sign comes only through B1–B3, within §2(d)'s class, or through a regulator choice (B4).
    - With the Dirac blocks on, the U(8)-breaking carriers appear with per-sector effective cutoffs f_{ρ_s}. The
      record's tilt results are for a single regulator:
      - the complex bidoublet's sign holds for every positive regulator, at 1–7 % of b (BT §0, l.58–59);
      - the gauge tilt's sign is regulator-dependent (NAS l.157).
    - Sector-dependent or sign-changing cutoffs are not examined.
    - A candidate argument [I, REF M1]. At small M the single-trace coefficient b is proportional to
      f_ρ(0) = (3/2)π_{f_ρ}(0), which is the same trace's inverse SU(2)_R coupling. So b cannot be made loop-small
      without strong SU(2)_R coupling. This holds only where the same trace induces the SU(2)_R kinetic term.
- **Which weights the (7,7) structure supplies.**
  - The fundamental symmetries are γ⁰ ⊗ χ₊, which is i times the product of the seven positive generators, and
    γ¹γ²γ³ ⊗ χ₋, the product of the seven negative ones (C11; rc1 R9). The factor i is there because the first product
    squares to −1.
  - In horn 2 they act on the base and fibre spinors, not on the internal factor (REF S3(a)).
    - Their fibre-spinor parts χ±^V enter §2(d) as signed weights in ρ.
    - Tr χ₋^V = 0, so the leading heat-trace term cancels and the sign is set by fibre curvature.
    - That is a natural B1/B2 source. The lemma covers it, with the SU(2)_R ghost.
  - Both base factors are traceless. A β-weighted trace with either fundamental symmetry therefore vanishes at constant
    fields, unless its base factor is replaced by the ordinary trace.
  - The internal weight is the internal datum's own. §3.2 lists both readings, bare and composed; neither gives a
    healthy Li sign.
- **Two record residues** [R + A].
  - **BY (O8).**
    - BY l.132–135 inherits the lock through "at the vacuum D_Y² = D_X² ⊗ 1 + 1 ⊗ D_F²" (MONO
      `lem:vacuum-factorisation`, l.15048–15074).
    - There terms (c)–(e) vanish at the PS vacuum (l.15050–15051), and D_F is "the Dirac operator of the curved
      homogeneous DeWitt fibre" (l.15061–15062).
    - So the factorisation carries no Majorana block. The dichotomy does the job instead.
  - **MONO eq:seven-seven-jtrace** (l.15101–15107) writes the trace as Tr_X f(D_X²) · Tr_{J,F} f(D_F²) for general f.
    That is an identity only for the heat kernel: the Gaussian deviates by 0.20 (rc3 X3). Read as a definition, it is
    B4's product prescription.
- **Verdict** [I, proposed; the referee's scoping]:
  - Horn 1: CLOSED (theorem), given H7. *3 Nov: or given 𝒦 (Lemma G), or given H0b and H2 (Lemma F), under the Clifford compatibility the record states (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
  - Horn 2: CLOSED (theorem) at tree level on the strict-K2 linear arena (φ = 0, constant fields, no gauge background),
    for every definition in §2(b)'s class.
  - The cone: closed within §2(d)'s class. B3 is tachyonic, and B4 is a regulator choice. *(30 Oct, spectral-action audit L-1: see l.70.)* *(9 Nov, noted 12 Nov: the cone is admissible as a declared structure; see l.70.)*
  - Not examined: the one-loop U(8)-breaking carriers with per-sector effective cutoffs (§2(e)). *31 Oct: examined, Test PSC (see l.61).*
  - The definability of the (7,7) trace stays OPEN as mathematics.

## 5. Checks [C]

- `working/itl_checks.py` uses numpy only and runs in 20–50 s; its output is `working/itl_checks_output.txt`. All 14
  checks pass:
  - C1: conventions and sectors;
  - C2: the commutant;
  - C3: the Majorana block;
  - C4–C8: parts (a)–(c), with controls (C5);
  - C9: part (d), at the level of f_ρ;
  - C10: the four Krein forms;
  - C11: the (7,7) fundamental symmetries;
  - C12: part (e), with the Dirac blocks on.
- The referee's independent checks are in `working/referee_checks/`, each with its output:
  - rc1 (9/9): an independent construction. It uses another Clifford basis, J solved from its linear system, a random
    basis of R, the Krein table with three more columns, and C11 with a Dirac-representation base.
  - rc2 (6/6): part (d) end to end, with an actual extra factor.
  - rc3 (4/4): the escapes X1–X4.

## 6. Scope, and what a record turn would change

- **Not covered.**
  - The one-loop U(8)-breaking carriers with per-sector effective cutoffs (§2(e), §4). *31 Oct: Test PSC (`../untested_corners_2026-10-31/NOTE.md` §3).*
  - Split and product regularisations (B4), where the sign is the regulator's.
  - Functionals that use the PS generators (§2(b)). *31 Oct: Test PSG (`../untested_corners_2026-10-31/NOTE.md` §2).*
  - Weights that are not PS-invariant. These are declared (C5).
  - Definitions of a Y¹⁴ trace that do not reduce, at constant fields, to §1. *12 Nov (RR1, `../residue_rundown_2026-11-12/NOTE.md` §1; refereed once): RR1-COVERED with one open sub-item. Lemma U [A]: in horn 2, U(8)-blindness holds also for fibre-dependent fields and for Pati–Salam-invariant linear functionals that are not traces, under the hypotheses stated there. Definability is OPEN-IRRELEVANT for η_eff on the linear arena while horn 1 and the Kaluza–Klein branch are closed. Open and not computed: Li's sign for a fibre-dependent profile on the composite cone.*
  - H7.
- **If accepted, a record turn would do the following.** None of it is done here.
  - Add to NAS Fact 1 that it holds for complex, non-Hermitian and operator-valued PS-invariant weights, and for
    commuting extra factors of either sign. P1 already has the real sector weights.
  - Add to RS `rem:lockscope` and open problem (a) two points:
    - `thm:lock` extends beyond a₄ to extra spectral factors of either sign, through the effective cutoff;
    - it is a statement about regulators that are functions of the total D². Split and product regularisations escape
      it (rc3 X2, X3).
  - Replace BY (O8)'s [I] step with §4's dichotomy, and note the eq:seven-seven-jtrace residue.
  - Record the scoped verdict in BP (the H15 row's "open problem (a) open" cell) and in START_HERE.

## 7. Files

- `NOTE.md` (this file).
- `working/itl_checks.py` and `working/itl_checks_output.txt`.
- `working/referee.txt` (the referee's report).
- `working/referee_checks/`: rc1–rc3, each with its output.

## 8. Referee and dispositions

The referee's report is `working/referee.txt` (28 Oct). It has 2 MUST-FIX, 7 SHOULD-FIX and 11 MINOR items, and all are
accepted. It reran the note's script (13/13 at the time, with identical output) and added rc1–rc3.

| item | disposition |
|---|---|
| M1, the grade overreaches | Accepted. The verdict is scoped as the referee proposed (§0, §4). The per-sector reduction is §2(e), checked by C12. The one-loop carriers with per-sector cutoffs are listed as not examined, with the referee's candidate argument tagged [I]. |
| M2, "however the trace is defined" | Accepted. (S4)–(S6) state the class. "Outside (d)" and route B4 record the split and product regularisations (rc3 X2, X3) and the infinite bare density (X4). The cone conclusion is limited to the class. |
| S1, complex weights | Accepted. (S5) requires J-compatible weights or a real-part rule, and the exponential-moment condition. |
| S2, B3 | Accepted. The emptiness is LLR's, for f₀ = O(1). rc3 X1 is cited, and the sign convention is stated in (S6). |
| S3, the (7,7) weights | Accepted. §4 adds the fibre-spinor weights χ±^V in horn 2; §3.2 gives the bare and composed readings; the factor i is fixed; MONO's Tr_J is distinguished. |
| S4, record precedent | Accepted. P1, SYN and RS l.1789–1790 and l.2460–2462 are cited in §0 and §2(a). The table's three columns are added, and §6 now lists only what is new. |
| S5, gravity and H14 | Accepted. §3.1 adds the H14 non-transfer and B1's Majorana ghost (H0a); §3.2 adds Tr β = 0. |
| S6, MONO's construction | Accepted. §4 now reads "off the compactified PS vacuum", places MONO's operator in horn 1, and notes that the product formula holds for the heat kernel only. |
| S7, the checks | Accepted. rc2 is cited as part (d)'s end-to-end check, C9 is described as checking the theorem at the level of f_ρ, and C12 is added. |
| m1 | Accepted: MONO is quoted exactly. |
| m2 | Accepted: A11a is closed, A11b declared; the double trace is for boundedness. |
| m3 | Accepted: (S2). |
| m4 | Accepted: l.15061–15062; terms (c)–(e). |
| m5 | Accepted: §2(b). |
| m6 | Accepted: §3.3. |
| m7 | Accepted: (S3) and (S4) (the holomorphic calculus; per unit fibre volume). |
| m8 | Accepted: (S6). |
| m9 | Accepted: the fibre's directions appear as an extra factor only in horn 2 (§4). |
| m10 | Accepted: §5. |
| m11 | Accepted: §3.2 uses the J-odd argument. |

*One addition after the referee.* C12's first control used fst_check3's Dirac block, which is a quaternion bidoublet.
U(8) survives it, because a rotation of L compensates. The control now also uses a complex bidoublet, and U(8) is broken
there (§2(e)).
