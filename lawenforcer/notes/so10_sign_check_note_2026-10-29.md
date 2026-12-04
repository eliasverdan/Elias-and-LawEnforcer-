# Does SO(10) invariance of the carrier's quartic, imposed at the 54 scale, fix the sign of η_eff? Test SO10S (29 October 2026)

*A short frozen check, at the request of the session that started this one.*
- *Protocol: `../../RESULTS_2026-10-29_testSO10S_carrier_sign.md`. It was frozen at 18:24 (+01:00), before any script
  existed; prefix sha256 `413a63da…`. Results and deviations are appended there.*
- *Scripts are in `working/`: `so10s_common.py`, `so10s_chars.py` and `so10s_run.py`.*
  - *Run of record: `working/out/so10s_run_run1_output.txt` (and `.json`).*
  - *One development run, construction checks only, as the protocol allows: `working/dev/so10s_dev_run1_output.txt`.*
- *Refereed once, on 29 Oct (`working/referee.txt`, sha256 52d0a46f…; checks in `working/referee_checks/`): 4
  MUST-FIX, 5 SHOULD-FIX and 8 MINOR items, all accepted (§8).*
  - *The frozen verdict stands. §0 is rewritten; the other sections keep their text, with dated post-referee notes.*
  - *Post-hoc, labelled checks: `working/so10s_postref.py` (26ab0455…), log `working/posthoc/so10s_postref_output.txt`
    (7fa55e3e…), 13/13.*
  - *A dated post-referee block is appended to the RESULTS file; its frozen prefix is unchanged.*
- *Nothing existing was edited and nothing is committed.*
- *30 Oct: cross-noted from the creative round (`../creative_round_so10_2026-10-29/NOTE.md`, refereed) in §0 and
  §5 and in the RESULTS file's tail, and committed at the author's request. §5's line for ITER_05 went in as a
  dated note there.*
- *Tags: [C] computed here (exact unless marked); [A] short algebra; [R] record; [L] literature; [I] inference.*
- *Everything is about the constructions tested. Nothing here is a claim about nature.*

## 0. Short answer

*Rewritten on 29 Oct after the referee (§8). The frozen verdict is unchanged. New here: the qualifiers on "form", the
combined tilt τ, the X2-compliant pair for the secondary quantity, and a post-hoc running result.*

- **Grade under the frozen rules: FREE** [C]. It holds at all three identifications of the record's H with the 126
  (ζ = 1, √2, 2).
  - The secondary quantity, the quadratic sextet–decuplet splitting at matching, is FREE as well.
  - That rests on a post-hoc X2-compliant pair, because run 1's decision skipped the X2 clause for it (deviation D6).
- **η_eff in SO(10) couplings, for every identification** [C, exact]. Write the 126 quartic as
  V₄ = Σ_R λ_R J_R + (κ I₄ + c.c.), with R ∈ {54, 1050, 4125, 2772}. Map the arena to the record's H by
  ι_ζ(H) = B(H_Δ) + ζ B(H_S), with complex ζ; by Schur this covers every PS-equivariant identification up to scale. Then

  **η_eff = (1/9)|2 + ζ|² (λ₁₀₅₀ − λ₂₇₇₂) + (4/9)|1 − ζ|² (λ₄₁₂₅ − λ₂₇₇₂) + Δη_thr.**
  - ζ = 1, the spinor-square map the record uses for its cone points: η_eff = λ₁₀₅₀ − λ₂₇₇₂ + Δη_thr. The 4125 drops
    out because the orbit is then the squares of 8_R spinors, and Sym⁴(16) = 54 + 1050 + 2772 has no 4125.
  - |ζ| = √2, RA's canonical kinetic normalisation: the weights are 2/3 + 4√2/9 and 4/3 − 8√2/9 ≈ 0.076 at real ζ.
  - ζ = 2, the Majorana block: the weights are 16/9 and 4/9.
  - λ₅₄ never enters at first order. κ drops out, since I₄ vanishes on the orbit. The λ₁₀₅₀ weight vanishes only at
    ζ = −2.
  - In channel form, V₄ = Σ_R′ μ_R′ |(Σ̄Σ)_R′|², at ζ = 1: η_eff = −(6/35)μ₄₅ − (3/5)μ₇₇₀ − (3/7)μ₅₉₄₀ + (6/5)μ₈₉₁₀,
    with μ₁ and μ₂₁₀ dropping out.
  - **The 54 at matching.** It enters only through the two PS-singlet remnants, at first order in δ. For the
    reference potential at a = b = 1, Δη_thr = (16ζ²/21) g₄ (4g₁ + 16g₂ − 2g₃ + 5g₄). It also splits the sextet from
    the decuplet: m²_S − m²_Δ = 4g₄(a + b)².
- **What "fixes the form" means** (corrected after M1 and M2).
  - The expression above holds with renormalisable polynomial Φ couplings and tree-level matching, up to O(M₅₄/Λ).
  - At that order three dimension-5 operators Φ·Σ²Σ̄², with one Φ joining two bilinears, break the SO(10) relations on
    the arena and move η_eff at first order [C, post hoc].
  - With sign(Φ) insertions, which the soldered completion admits, SO(10) fixes nothing beyond PS × D.
  - In no case does it fix the sign.
- **Why FREE.**
  - Bounded witnesses of both signs: W±, λ = (11/10, 11/10, 11/10, 1) and (9/10, 9/10, 9/10, 1).
  - Both signs survive each pre-registered condition:
    - X2, the local Li sign: at λ = (2, 1, 3, 2), D5 is stable against all 28 rank-raising directions and a saddle
      along the entangling ones;
    - X3, the 54-only hierarchy: the sign of −g₃g₄ for the reference potential;
    - X3′, g₄ only: the sign of K₁₁ + K₁₂.
  - W± are witnesses in convention Q. Convention t has its own bounded pairs at every ζ [C, post hoc].
  - As stated, the witnesses violate tree-level s-wave unitarity in the ΣΣ̄ singlet channel, by ×9 to ×24. Every sign
    and certificate is homogeneous in the couplings, so a uniform ×1/30 restores unitarity and changes nothing.
- **The combined tilt τ** [C, post hoc]. It was pre-registered as reported and left out of run 1 (deviation D5).
  - τ = η_eff/F(D5) + 2ζ²c_S (m²_S − m²_Δ)/μ², with μ² the carrier's tachyonic mass at matching.
  - Once g₄ ≠ 0 the quadratic term dominates for a carrier light compared with the 54 scale.
  - T+ has η_eff < 0 but τ > 0 for μ² < 17338/125 ≈ 139 (units a = b = 1); Q− has τ < 0 for μ² < 420. τ's sign then
    follows g₄, which is free.
- **A natural condition that does fix the sign** [C, post hoc, not pre-registered; S1].
  - Assume the 126 quartic is universal (U(126)-invariant) above M₅₄, with no tree-level 54 or Yukawa couplings.
  - One-loop SO(10) gauge running down to M₅₄ then adds −c·G, with G = 1750K₁ + 160K₂₁₀ + 40K₇₇₀ and
    c = (3g⁴/32π²) ln(Λ/M₅₄) > 0.
  - So Δη_eff = +24c at ζ = 1, +(80 − 32√2)c at ζ = √2 and +64c at ζ = 2: toward D5. This is the SO(10) analogue of
    the record's POSITIVE mass-independent tilt.
  - With tree-level 54 couplings, the free Δη_thr competes with it.
  - *30 Oct, cross-note (the creative round, `../creative_round_so10_2026-10-29/NOTE.md` §0 item 3 and §3.4,
    refereed): this condition does not fix the sign once the running is applied to the 770 coupling as well.
    The same one-loop gauge running generates the 770 coupling, g₄ = (3g⁴/16π²)(ln(M_X²/Λ²) − ⅓) in MS-bar from
    g₄(Λ) = 0, with the anti-D5 sign for every Λ above about 1.6 M_X in any scheme (the crossover is 0.85 M_X in
    MS-bar, 0.61 M_X in DR-bar and 1.0 M_X with a cutoff; nearer M_X the sign is a scheme-dependent finite part).
    For a carrier light compared with the 54 scale the dimension-two term then dominates τ, by about ×300 at a fixed
    carrier vev, so universal-blind UV data give anti-D5. With a unitary universal quartic the premise is consistent
    only for Λ ≲ 8–12 M₅₄; beyond that the D5 quartic turns negative at matching.*
- **Reading** [I]. In the constructions tested, SO(10) invariance at the 54 scale constrains the form of η_eff, within
  the qualifiers above, but not its sign. The bit is relocated, not derived.
  - It becomes the sign of λ₁₀₅₀ − λ₂₇₇₂ (at ζ = 1) plus free 54 terms. Once g₄ ≠ 0 it is in effect the sign of g₄:
    which PS block is tuned light.
  - It is free because the UV couplings are free. A universal UV quartic plus gauge running would give D5.
    *30 Oct, cross-note: in the quartic channel only. With the 770 coupling run as well, universal-blind data give
    anti-D5 for boundaries above about 1.6 M_X (the cross-note under "A natural condition" above).*
- **A record claim contradicted** (S3). ITER_05 has "F1 is the SO(10) Clebsch structure: the unique 45 and 210 of
  126 ⊗ 126̄, restricted to the arena". That is false for the 210.
  - On the 126 arena the 210 channel is blind at first order at ζ = 1, and at no ζ does it match F1's slope.
  - F1 is the End(16) structure of H ∈ Sym²(16) = 10 ⊕ 126.
- **The coordinator's variant** (§4). FREE survives both sign(Φ) insertions and the restriction to polynomial couplings.
  The polynomial case carries O(M₅₄/Λ) corrections from dimension 5, not O(M₅₄²/Λ²).
- **Not covered:**
  - running from the UV to M₅₄ with non-universal UV couplings, and from M₅₄ to m_R;
  - one-loop matching;
  - proton decay;
  - strict-K2 subtleties;
  - the 10 sector, and an S placed in the 10;
  - global minimisation over the whole 126 (§6).

## 1. The question and the definition used

- **The question** (the starting session's). In the soldered theory SO(10) is gauged above the scale M₅₄ at which
  Φ ∈ 1 + 54 breaks it to Pati–Salam × D [R: `../soldering_2026-10/NOTE.md` L1, L3].
  - Above M₅₄ the carrier's couplings obey SO(10) relations, and at M₅₄ they are matching conditions.
  - Door H9 found such relations unprotected for so(6,4), which is not gauged there [R: `../door_h9_redundancy_2026-10-15/NOTE.md`
    l.198–208]. Here they hold at M₅₄ at tree level.
  - Do they fix the sign of η_eff?
- **η_eff as the record defines it** [R: `../vacuum_bit_loop_2026-10/iterations/ITER_04.md` l.420–426].
  - It is the coefficient of δ = x²y² = ‖S‖² in the quartic restricted to the rank-one orbit {hhᵀ} at fixed norm.
  - D5 is δ = 0; E, the maximally entangled point, is δ = ¼.
  - ITER_04 l.427–430: global minima on D5's orbit for η_eff > 0, at E for η_eff < 0.
  - It is "RA's η, carried by the couplings": RA's η‖S‖², of mass dimension two [R: `paper_reading_A/sec9_dynamics.tex`
    l.158–162].
- **Transcription** [A, I; protocol §0.2].
  - In the record the rest of the potential is U(8)-invariant, so it is constant on the orbit at fixed t = tr HH†.
  - Above M₅₄ the orbit-blind part is SO(10)-invariant, so it is constant at fixed Q₂ = ‖Σ‖². The graded quantity
    is therefore η_eff := dF/dδ at δ = 0, with F = V₄/Q₂² on the orbit (convention Q).
  - The record's literal fixed-t value is reported beside it (convention t).
- **The carrier and the arena.**
  - Σ is one complex 126 (self-dual 5-forms). The carrier is its (10,1,3)-type block, the one containing the SU(5)
    singlet D5, with its LR partner.
  - The arena of the bit is that block plus the 126's (6,1,1).
  - The record's H ∈ Sym²(ℂ⁸) is mapped to the arena by the Clifford bilinear B(ψ,χ)_I = ψᵀCΓ_Iχ on 8_R ⊂ 16, the
    map the record uses for its cone points [R: `../vacuum_bit_loop_2026-10/working/s3a_quartics.py` docstring
    l.17–18]: ι_ζ(H) = B(H_Δ) + ζ B(H_S).
  - c_S = ½ [C], and three values of ζ are natural:
    - ζ = 1, the record's map;
    - ζ_can = √2, which makes Q₂ = t up to a constant, as RA's canonical kinetic term has it;
    - ζ_Yuk = 2, for which H is the right-handed block of the 126's Yukawa (Majorana) matrix.
  - *29 Oct, post-referee (S5, m4).*
    - *ι_ζ with complex ζ covers every PS-equivariant identification of Sym²(4 ⊗ 2_R) with the 126's
      (10,1,3) ⊕ (6,1,1), up to scale (Schur: two irreducible blocks). The closed form of §0 therefore settles the
      identification question inside the 126.*
    - *Placing S in the 10, or in a 10–126 mixture, gives a different arena, which is not covered (§6).*

## 2. Set-up (all exact)

- **The 126** [C]: Λ⁵ℂ¹⁰ with the 45 generators as signed permutations; the 126 is the Hodge eigenspace that contains
  D5 = (e₀+ie₁)∧⋯∧(e₈+ie₉).
  - PS acts by so(6) on e₀…e₅, so(4) on e₆…e₉, and the 't Hooft su(2)±. SU(2)_R is the factor under which D5 is a
    triplet.
  - Cl(10) is built from Pauli matrices, with C = Γ₁Γ₃Γ₅Γ₇Γ₉. B and v_a = ψᵀCΓ_aψ are equivariant under all 45
    generators.
- **The SO(10)-invariant quartics of the 126** [C; L].
  - The four (2,2) invariants J_R = ⟨Σ⊗Σ, P_R(Σ⊗Σ)⟩, R ∈ {54, 1050, 4125, 2772}, are the record's, with Σ_R J_R = Q₂².
  - There is one holomorphic quartic, I₄ = Σ_ab(ΣΣ)_ab², the literature's η₂.
  - There are no cubic and no (3,1) quartic invariants.
  - The six ph-channel norms K_R′ = |(Σ̄Σ)_R′|², R′ ∈ {1, 45, 210, 770, 5940, 8910}, span the same four-dimensional
    space. The exact Fierz matrix is in the log.
- **The 54** (Φ ∈ 1 + 54, Φ₀ = diag(a 1₆, −b 1₄)) [C].
  - Cubic couplings: g₁ (tr Φ) Q₂, and κ₁ Φ_ab(ΣΣ)_ab + c.c.
  - Quartic couplings: g₂ (tr Φ)² Q₂, g₃ tr(Φ²) Q₂ and g₄ H₃ with H₃ = Φ_ac Φ_bd N_ab,cd; plus κ₂ (tr Φ) Φ·(ΣΣ) and
    κ₃ Φ²·(ΣΣ) + c.c.
  - The 54 does not occur in 126 ⊗ 126̄. So a coupling Φ·Σ·Σ̄ exists only through tr Φ, and the 54 splits the 126's PS
    blocks only through H₃, the 770 channel (no 210 occurs in Sym²(1 + 54)), and through the holomorphic 54 channel.
- **Matching** at M₅₄: the massive remnants (20′,1,1), (1,3,3) and the two singlets are eliminated at tree level and
  zero momentum. The (6,2,2) are eaten.
- *29 Oct, post-referee.*
  - *(m6) "All exact" overstates. These checks are floating point: K3b's kernel dimensions (eigvalsh with a
    tolerance), C1's chirality (eig), C2d (decoded eigenvalues), S1j, S6a′ and S6c (allclose), and K2 (float sums,
    rounded). The numbers that decide the grade are exact.*
  - *(M1) The Φ–Σ list is the renormalisable one. At dimension 5 there are three more operators Φ·Σ²Σ̄², since the 54
    occurs three times in Sym²(126) ⊗ Sym²(126̄) [referee rc5]; see §4.*

## 3. Results

### 3.1 Controls (all pass) [C]

- **C1, the PS decomposition.** 6 + 30 + 30 + 60. The two decuplets have opposite SU(4) chirality, and D5 lies in the
  SU(2)_R decuplet. This is the literature's (6,1,1) + (10,3,1) + (10̄,1,3) + (15,2,2), up to the 4 ↔ 4̄ naming.
- **C2, the counts** (Weyl characters).
  - Sym²(126) = 54 + 1050 + 2772 + 4125 and 126 ⊗ 126̄ = 1 + 45 + 210 + 770 + 5940 + 8910.
  - Quartics: 4 of type (2,2), 1 holomorphic, 0 of type (3,1); no cubics. These are Bertolini–Di Luzio–Malinský's
    λ₀, λ₂, λ₄, λ′₄ and η₂ [L].
  - Φ–Σ couplings: cubic 1 + 1, quartic 3 + 2.
- **Known limits.**
  - K2, the designated one, reproduces ITER_05 F1's End(16) shares exactly.
  - K3 reproduces ITER_03's compact J-vectors and its Hessian kernels (111, 61, 16).
  - K4 is the pure-spinor identity; K1 the uniform limit (η_eff = 0).
- **Totals.** 60/60 checks in run 1. Two internal checks that the protocol lists but run 1 left out pass post hoc
  (RESULTS, deviation D1).
  - *29 Oct, post-referee (m7). That post-hoc invariance check is close to tautological. A finite rotation in the
    (0,6) and (5,9) planes (cos 3/5), induced on Λ⁵ by 5×5 minors without the generator code, leaves every J_R and
    K_R′ invariant exactly [C, post hoc].*

### 3.2 The 126 quartics on the rank-one orbit [C]

- **c_S = ½.** The 126's sextet carries half the Q₂ weight of the RR sextet, so ζ_can = √2 and ζ_Yuk = 2.
- **At ζ = 1:** Q₂(δ)/Q₂(0) = 1 − δ/2; j₅₄ = (7/20)δ²/(1 − δ/2)², j₁₀₅₀ = δ/(1 − δ/2), and j₄₁₂₅ ≡ 0.

| identification | η_eff (convention Q, graded) | convention t |
|---|---|---|
| ζ = 1, the record's map | λ₁₀₅₀ − λ₂₇₇₂ | λ₁₀₅₀ − 2λ₂₇₇₂ |
| ζ_can = √2 | (2/3 + 4√2/9)(λ₁₀₅₀ − λ₂₇₇₂) + (4/3 − 8√2/9)(λ₄₁₂₅ − λ₂₇₇₂) | the same |
| ζ_Yuk = 2 | (16/9)(λ₁₀₅₀ − λ₂₇₇₂) + (4/9)(λ₄₁₂₅ − λ₂₇₇₂) | (16/9)λ₁₀₅₀ + (4/9)λ₄₁₂₅ − (2/9)λ₂₇₇₂ |

- *29 Oct, post-referee (S5).*
  - *For every complex ζ, η_eff = (1/9)|2 + ζ|²(λ₁₀₅₀ − λ₂₇₇₂) + (4/9)|1 − ζ|²(λ₄₁₂₅ − λ₂₇₇₂) [A, from §3.3's Hessian
    entries; referee rc2]. It reproduces the table and the phase values below.*
  - *The old §0's "λ₁₀₅₀ − λ₂₇₇₂ always enters with a positive one" holds for ζ ≠ −2.*
  - *RA's canonical kinetic term is |ζ| = √2. The headline λ₁₀₅₀ − λ₂₇₇₂ is the spinor-square value, ζ = 1.*

- **Why the weights are non-negative** [A]. J_R ≥ 0 and J_R(D5) = 0 for R ≠ 2772, so every j_R′(0) ≥ 0. Since
  Σ_R j_R = 1, η_eff = Σ_{R≠2772} (λ_R − λ₂₇₇₂) j_R′(0).
  - So η_eff > 0 is the first-order, rank-one part of ITER_03's sufficient condition: λ₂₇₇₂ below the others, weighted.
  - The convention-t values differ by a multiple of λ₂₇₇₂. At the radial minimum the SO(10)-invariant mass term cancels
    that multiple (protocol §0.2). At ζ_can the two conventions agree.
  - *29 Oct, post-referee (m1). W± are witnesses in convention Q only: in convention t they share a sign within each
    ζ. Bounded convention-t pairs [C, post hoc]: (3,3,3,1) against W− at ζ = 1 (+1 and −11/10); W± at ζ_can; W+
    against (1,1,1,20) at ζ_Yuk (±20/9).*
- **The phase of ζ.** At |ζ| = √2 the weights stay non-negative for arg ζ ∈ {0, π/2, π, 3π/2}.
- **D5 against E** (ζ = 1): F(E) − F(D5) = (1/35)(λ₅₄ − λ₂₇₇₂) + (2/7)(λ₁₀₅₀ − λ₂₇₇₂).
- **Single channels** at ζ = 1 (η_eff of K_R′ alone): 1: 0; 45: −6/35; 210: 0; 770: −3/5; 5940: −3/7; 8910: 6/5.
  - So an attractive heavy exchange −cK_R′ favours D5 in the 45, 770 and 5940 channels and E in the 8910. The singlet
    and the 210 are blind at first order.
  - Against ITER_05's F1 (η_eff = c₄₅ − c₂₁₀) [I]: the 45 agrees in sign, but the 210 does not (it is blind here). F1
    grades End(16) bilinears of a Sym²(16) = 10 ⊕ 126 element, not of the 126 alone.
  - *29 Oct, post-referee (S3). This contradicts a refereed record claim; see §5.*
- **U(8)** [C]. RA's single trace q is never in the span of the restricted J_R; t² is in it only at ζ_can. The
  SO(10)-matched arena quartic is never the record's U(8)-symmetric starting point.

### 3.3 The Hessian at D5 and the local Li sign [C]

- **The forms.** h₅₄, h₁₀₅₀, h₄₁₂₅ ⪰ 0, with full-126 kernels 111, 61 and 16, as in ITER_03. All three vanish on the
  PS-orbit tangent.
- **The entangling direction u + ζs:** h₅₄ = 0, h₁₀₅₀ = (256/9)(2 + ζ)² and h₄₁₂₅ = (1024/9)(1 − ζ)². These reproduce
  S4's η_eff for every ζ.
- **X2.**
  - The rank-raising complement C has dimension 28 and no common kernel.
  - At λ = (2, 1, 3, 2) the Hessian is positive definite on C and negative along the entangling directions, by exact
    LDLᴴ at all three ζ.
  - So requiring D5 to be locally stable against rank-raising deformations (the Li sign, locally) does not fix the sign
    of η_eff.

### 3.4 The 54 at the matching scale [C]

- **The singlet sources** per PS block, at Φ₀ = diag(a 1₆, −b 1₄): Δ (12a − 12b, 12a − 4b); S (20a − 4b, 4a − 12b).
- **The quadratic splitting** from H₃(Φ₀): m²_S − m²_Δ = 4g₄(a + b)².
- **Orders on the orbit.** The (20′,1,1) sources, holomorphic and Hermitian, are x²y² × const, so their exchange enters
  at O(δ²). The (1,3,3) sources vanish on the arena.
- **The threshold tilt.**
  - General form: Δη_thr = −ζ²c_S g₄ (U + g₄w_Δ)ᵀ K⁻¹ 8(a + b)(1, −1)ᵀ. Here w_Δ = (12(a − b), 12a − 4b),
    U = (6g₁ + 12g₂ tr Φ₀ + 12g₃a, 4g₁ + 8g₂ tr Φ₀ − 8g₃b), and K is the singlet Hessian of V_Φ.
  - With g₄ alone, at a = b = 1, its sign is that of K₁₁ + K₁₂.
- **Witnesses.**
  - T± (g₃ = ±1/10, g₄ = 1/100, λ uniform): Δη_thr = −1/875 and +1/525 at ζ = 1, scaling with ζ².
  - X3′: both signs across the certified V_Φ family.
  - Q± (g₄ = ±1/100): m²_S − m²_Δ = ±4/25.
- **Extended survival** [I]. Suppose the carrier alone is tuned light at M₅₄.
  - The quadratic term then dominates the tilt by about (M₅₄/m_R)², so the bit is set by sign(g₄): by which PS block
    is tuned light.
  - The protocol pre-registered this as not admissible as a condition, because it restates m²_S > m²_Δ. The sibling
    audit's row 2.6 assumes this content (K1).
  - *29 Oct, post-referee (S4): the first sub-bullet claims too much.*
    - *sign(g₄) decides which block is light. With g₄ < 0 the light block would be the sextet, which cannot break PS to
      the SM.*
    - *It does not decide D5 against the other orbits inside Δ. With only Δ light that is a separate quartic condition
      of free sign. One such: the ζ → 0 limit of the closed form, (4/9)(λ₁₀₅₀ + λ₄₁₂₅ − 2λ₂₇₇₂) on the Δ-projected
      entangling direction [referee rc2].*
- *29 Oct, post-referee: the combined tilt τ (M3).* *Pre-registered as reported, omitted from run 1; deviation D5.*
  - *τ = η_eff/F(D5) + 2ζ²c_S (m²_S − m²_Δ)/μ², with μ² the carrier's tachyonic mass at matching, in units a = b = 1
    [C, post hoc, exact].*
  - *T+: τ = −10/8669 + (4/25)/μ² at ζ = 1. It is positive (D5) for μ² < 17338/125 ≈ 139, so for any carrier lighter
    than the 54 scale, although η_eff < 0.*
  - *T−: τ = 50/25967 + (4/25)/μ², always > 0. Q+: 10/26237 + (4/25)/μ² > 0.*
  - *Q−: 10/26237 − (4/25)/μ², negative (E) for μ² < 52474/125 ≈ 420.*
  - *At ζ_can and ζ_Yuk both terms scale by 2 and 4, so the crossovers are the same.*
  - *So once g₄ ≠ 0, τ rather than η_eff decides, and its sign follows g₄. Both signs are available, so no grade
    changes.*
- *29 Oct, post-referee (m3).*
  - *κ₁Φ₀·(ΣΣ) gives the (6,1,1) a holomorphic mass ∝ κ₁(a + b) S·S + c.c. The decuplets get none, since 10 ⊗ 10 has
    no singlet.*
  - *This splits the sextet's two real components by ±|κ′|. It vanishes on the orbit, where S is null, so it does not
    touch η_eff. But "m²_S" in τ and in the block-tuning statement is then two numbers.*

### 3.5 The grade

- A has bounded witnesses of both signs at every ζ, and X2, X3 and X3′ each keep both signs. So the grade is FREE at
  every ζ, and FREE overall.
- The secondary quantity is FREE (g₄ = ±1/100).
- *29 Oct, post-referee (M4).*
  - *The secondary quantity's FREE skipped the rule's X2 clause. Run 1's decide() used Q± only, and uniform λ fails X2
    (M(Δ) = 0).*
  - *Post-hoc pair: λ = (2,2,2,1), so Δ = (1,1,1), whose X2 run 1 certified exactly; g₄ = ±1/100; V_ref [C, post hoc].*
    - *A1: matched quartic ≥ 316861/328125 Q₂² ≈ 0.966 Q₂², and the full-quartic bound holds. A2 as for V_ref.*
    - *m²_S − m²_Δ = ±4/25.*
    - *With the threshold Hessian included X2 still holds. On C the 126 part's second derivative is ≥ 2.67, 2.63 and
      2.52 at ζ = 1, √2 and 2 (unit D5, float margin). The exact bound on the threshold part is 16ε = 0.55, from
      Banach's polarisation equality.*
  - *So FREE stands; deviation D6.*
- *29 Oct, post-referee (S2).*
  - *As stated, the witnesses violate tree-level s-wave unitarity. The ΣΣ̄ singlet-channel amplitude
    −(4/126)Σ_R λ_R dim R is −271 (W+), −237 (W−), −254 (uniform λ) and −606 (the X2 point), against |M| ≤ 8π ≈ 25.
    V_ref's k₁ = 1 also exceeds the corresponding O(55) bound, about 0.44 [referee rc4].*
  - *Every sign and certificate is homogeneous under a common rescaling of (λ_R, g_i, k_i) at fixed Φ₀ [A]. The
    witnesses ×1/30 are unitary and change nothing.*

## 4. Variant, labelled separately: sign(Φ) insertions (the coordinator's question)

*Raised by the sibling audit `../proton_decay_audit_2026-10-29/NOTE.md` §4, before the freeze. The frozen method is
unchanged. This section is argument [A, I], not graded.*

- **The point.** On the soldered sector Φ's inertia is fixed at (6,4), so the SO(10)-symmetric point is never in field
  space. The retraction sign(Φ) = Φ|Φ|⁻¹ is then a smooth, dimensionless, SO(10)-covariant spurion; the audit finds the
  gauge kinetic term c′Tr(F sign(Φ) F) healthy for |c′| < 1.
- **With sign(Φ) insertions in the carrier's potential: the FREE grade survives, trivially** [A].
  - P₊ = (1 + sign Φ)/2 projects onto the 6, and P₋ = 1 − P₊ onto the 4. SO(10)-invariant contractions with P₊ and
    P₋, and with ε₁₀ dressed by them, produce every S(O(6) × O(4))-invariant tensor. That is every PS × D invariant;
    only the D-odd ones, a lone ε₆ or ε₄, are missing.
  - D maps the arena (right-handed block) to its left partner. Every PS-invariant arena quartic Q_R is therefore the
    arena restriction of the D-even combination Q_R + Q_L, which is available.
    - *29 Oct, post-referee (m2). D maps the (6,1,1) to itself, so for Q̃ = Q_R(P_ΔΣ, P_SΣ) the arena restriction of
      Q̃ + D*Q̃ is Q_R + Q_SS, with Q_SS the pure-sextet part of Q_R. Subtracting Q_SS(P_SΣ) fixes this. The conclusion
      is unchanged.*
  - So with sign(Φ) allowed, every PS-invariant quartic of the arena is SO(10)-covariant, and SO(10) adds no constraint
    on η_eff beyond PS. η_eff is then as free as in the record's PS-only setting ("the sign near U(8)" as one free bit;
    ITER_05 l.106–109).
  - Any FIXED or CONDITIONAL result of the frozen run would have been undone at O(1). The frozen result is FREE, so
    nothing changes.
- **With polynomial Φ couplings only.**
  - At renormalisable level, the frozen set A: the result is the one computed here, FREE.
  - Non-renormalisable polynomial couplings: at the vev Φ₀ = ((a − b)/2)·1 + ((a + b)/2)·sign(Φ₀), so every polynomial
    insertion of Φ₀ is a combination of insertions of 1 and sign(Φ₀) [A]. Polynomial couplings of all orders therefore
    generate the same tensor structures as the sign(Φ) variant, each extra insertion suppressed by about M₅₄/Λ, with Λ
    the cutoff of the non-renormalisable terms. The SO(10) relations at matching then hold up to O(M₅₄²/Λ²)
    corrections of either sign. FREE is unaffected.
  - *29 Oct, post-referee (M1): the previous sub-bullet is wrong in its order counting and is superseded.*
    - *The two-index structure is already renormalisable: it is g₄, the 770 channel. The sibling scoping's +6/0/−2
      split is H₃(sign Φ₀)/2, so g₄H₃(Φ₀) = universal + g₄((a + b)/2)² H₃(sign Φ₀).*
    - *Non-renormalisable couplings start at dimension 5, with one Φ joining two bilinears. The 54 occurs three times in
      Sym²(126) ⊗ Sym²(126̄), so there are three operators Φ·Σ²Σ̄².*
    - *At Φ₀ their 54 part is ((a + b)/2) tr(S̃₀T), with S̃₀ = sign Φ₀ − 1/5. That part is outside span{J_R} on the
      arena and moves η_eff at first order [C, post hoc]. For T = XX, with X the 45 current, the slope is −24/5 at
      ζ = 1 (its ratio to tr XX's slope is −1/5), and the rank on the arena is 5. Referee rc3b finds non-zero slopes for
      four of five structures.*
    - *So the SO(10) relations, and the form of η_eff, take O(M₅₄/Λ) corrections, not O(M₅₄²/Λ²). If Λ is the soldered
      EFT's own cutoff, about 4π(a + b), one insertion costs only about 1/(4π).*
    - *"One index at a time" covers single bilinears only.*
    - *FREE is unaffected: every correction adds free terms.*
- **In one line.** The result survives both. With sign(Φ) SO(10) imposes nothing beyond PS × D; with polynomial
  couplings the renormalisable relations leave the sign free, and higher orders only add free terms.
  - *29 Oct, post-referee: "higher orders" means dimension 5 and up, which enter at O(M₅₄/Λ) (M1).*

## 5. Bearing on the record

- **ITER_03's compact control** [R: `../vacuum_bit_loop_2026-10/iterations/ITER_03.md` l.344–345]: "D5 ... is
  selected when λ₂₇₇₂ < min(λ₅₄, λ₁₀₅₀, λ₄₁₂₅)", sufficient and not shown necessary.
  - On the arena's rank-one orbit at ζ = 1, the bit at first order is exactly λ₁₀₅₀ > λ₂₇₇₂ [C].
  - λ₅₄ matters at O(δ²). λ₄₁₂₅ matters only off the orbit, or at the other identifications.
- **ITER_05, I5-01a** (REFORMULATION; η_eff = c₄₅ − c₂₁₀ for the Clifford-graded exchange): the same pattern, a free
  difference. The present check uses the 126's own quartic and includes the 54.
  - *29 Oct, post-referee (S3): stronger than "the same pattern". A refereed record claim is false for the 210.*
    - *The claim: F1 is "the unique 45 and 210 of 126 ⊗ 126̄, restricted to the arena" (ITER_05 l.169; its referee,
      `working/referee_iter05.txt` l.94–95 and l.260–261).*
    - *The 126's own K₂₁₀ has η = 0, −2/5 + 4√2/15 and −2/15 at ζ = 1, √2 and 2. F1's |P₂₁₀X|² = 10/16 + δ has
      relative slope +8/5.*
    - *F1's 45 matches K₄₅'s relative slope, −16/5, only at ζ_can.*
    - *F1 is the Spin(10)-covariant End(16) structure of H ∈ Sym²(16) = 10 ⊕ 126, the 10 part included. c_S = ½ means
      half of a spinor square's sextet norm sits in the 10.*
    - *Proposed record line, not applied: "F1 is the Spin(10)-covariant End(16) structure of H ∈ Sym²(16); on the 126
      arena it is not the 126 ⊗ 126̄ Clebsch structure: there the 210 channel is blind at first order at ζ = 1 (Test
      SO10S)."*
- **H9N §5(c).** For so(6,4) the relations were unprotected. Here they are protected above M₅₄ by the gauged SO(10)
  and hold at matching, yet still leave the sign free.
- **The two untracked notes of 29 Oct.** Neither answers this question (protocol §0.3).
  - `../kappa_group_theory_2026-10-29/NOTE.md`: the sign of the exchange combination flips between natural
    group-theory assignments. Consistent: the SO(10) Clebsches pick no assignment either.
  - `../positivity_vacuum_scoping_2026-10-29/NOTE.md`: boundedness leaves both orbits allowed. Consistent: W± are
    bounded with opposite signs.
- **The sibling audit `../proton_decay_audit_2026-10-29/NOTE.md`, row 2.6.** It says the 54 vev splits the 126
  "through the 210 and 770 channels" (its [I]).
  - The count here [C]: with Φ ∈ 1 + 54 at renormalisable level, Sym²(1 + 54) contains no 210. The Hermitian splitting
    therefore goes through the 770 (H₃) and the singlet only, plus the holomorphic 54 channel, Φ·ΣΣ.
  - A 210 splitting needs a 210 Higgs or non-renormalisable terms.
  - This is passed on; that note is not edited.
  - *29 Oct, post-referee (m5): the quote is stale. The audit NOTE was rewritten at about 19:20; its row 2.6 now reads
    "a quartic coupling through the 770 channel: 126 × 126bar contains no 54", in agreement with the count here.*
- **Doors.** No door count changes.
  - In the record's vocabulary this is a REFORMULATION-type relocation: at the matching scale the bit becomes
    sign(λ₁₀₅₀ − λ₂₇₇₂), plus the 54 terms. Its grade under this protocol is FREE.
  - Proposed record wording, not applied: "SO(10) invariance of the 126 potential at the 54 scale fixes η_eff = λ₁₀₅₀ −
    λ₂₇₇₂ (the record's map), not its sign (Test SO10S: FREE, with or without sign(Φ) insertions)."
  - *29 Oct, post-referee (M2): the line above overclaims, since its main clause holds only without sign(Φ).
    Superseded by: "With renormalisable polynomial Φ couplings and tree-level matching, SO(10) invariance at M₅₄ fixes
    the form of η_eff up to O(M₅₄/Λ): at the spinor-square identification it is λ₁₀₅₀ − λ₂₇₇₂ plus a free 54-threshold
    term. It does not fix its sign. With sign Φ insertions, which the soldered completion admits, SO(10) fixes nothing
    beyond PS × D. FREE in both cases (Test SO10S)."*
  - *29 Oct, post-referee (S1): the post-hoc running result (§0: a universal UV quartic run down with SO(10) gauge
    loops gives D5) is the SO(10) analogue of `../rankone_orientation_2026-10/NOTE.md` §0's POSITIVE mass-independent
    tilt.*
  - *30 Oct, cross-note: that result is the quartic channel's. With the 770 coupling run as well, universal-blind
    data give anti-D5 above about 1.6 M_X (§0, the cross-note under "A natural condition";
    `../creative_round_so10_2026-10-29/NOTE.md` §3.4).*

## 6. Not covered

- **Running from M₅₄ to m_R.** PS loops break the SO(10) relations below M₅₄. The record's estimates: gauge loops move
  η at O(g⁴/16π²) per e-fold; the one-loop tilt in the mass-independent reading is POSITIVE and small
  [R: `../rankone_orientation_2026-10/NOTE.md` §0].
- **One-loop matching** at M₅₄, and the soldering sector's own loops.
- **Proton decay.** The record has the minimal soldered content EXCLUDED [R: `../soldering_2026-10/NOTE.md` §4, §6];
  the sibling audit re-examines that chain.
- **Strict-K2 subtleties** [I].
  - The LR partner (10̄,3,1) and one-sidedness: the SO(10) quartics' LR-mixing terms are not examined here; on the arena
    they vanish.
  - D-parity.
  - The statement of K2 in SO(10) terms. c = exp(3πi(B − L)) is the central element −1 of Spin(10), so strict K2 reads
    "(−1)^{2s} = (−1)_{Spin(10)}" and is SO(10)-compatible; this was not checked further.
- **Other multiplets.** The 10 and its sextet (the "126/10 sector"), a second independent 126̄, a 45 or a 210. Each
  only enlarges the coupling space, and the 126-only witnesses stay admissible with those couplings set to zero [I].
- **Beyond the arena.** Global minimisation over the whole 126, and the protocol's optional S10(ii), which was not
  run (recorded as a deviation).
- **Other matter.** Yukawa and fermion-loop contributions.
- *29 Oct, post-referee additions.*
  - *(S1) Running from the UV to M₅₄. SO(10) gauge loops shift η_eff toward D5 at every ζ: +24c, +(80 − 32√2)c and
    +64c [C, post hoc; §0]. The sign is free only because the UV values of the λ_R (and the tree-level 54 and Yukawa
    couplings) are.*
  - *(m4) An S placed in the 10, or in a 10–126 mixture. This is a different arena, not "the 10 added as an extra
    field", so the 126-only witnesses do not cover it.*
  - *(S2) Unitarity. A3 should have carried the ΣΣ̄ singlet-channel bound, |M| ≤ 8π with the N = 126 enhancement.
    Future protocols should put it in A.*

## 7. Files

- `NOTE.md` (this file).
- `working/so10s_common.py`: the prefix check, logging and the exact construction.
- `working/so10s_chars.py`: Weyl-character counts (S2).
- `working/so10s_run.py`: S1–S10(i), the controls and the decision.
- `working/out/so10s_run_run1_output.txt` and `so10s_run_run1.json`: the run of record. `run1_console.txt` is the
  console copy.
- `working/dev/so10s_dev_run1_output.txt`: the development run (S1–S3 and construction controls only).
- `working/so10s_posthoc_c4.py` and `working/posthoc/so10s_posthoc_c4_output.txt`: the two C4 checks run 1 left out
  (post hoc; deviation D1).
- `working/referee.txt` and `working/referee_checks/`: the referee report and its independent code.
- `working/so10s_postref.py` and `working/posthoc/so10s_postref_output.txt`: the post-referee checks, labelled post hoc
  (13/13):
  - S1's G and its slope;
  - M1's dimension-5 slope and rank;
  - M3's τ;
  - M4's pair, with the X2 margin against the threshold bound;
  - m7's finite rotation;
  - m1's convention-t pairs.

## 8. Referee and dispositions (29 Oct)

*One independent referee read the protocol, the RESULTS file, this NOTE and the scripts, reran them unmodified, and
wrote its own code. Report: `working/referee.txt`. Every item is accepted; none is rejected. FREE stands and the freeze
holds.*

| item | finding | disposition |
|---|---|---|
| M1 | §4's polynomial estimate is wrong: three one-Φ dimension-5 operators move η_eff at O(M₅₄/Λ), not O(M₅₄²/Λ²) | Accepted. §4 carries the corrected text. Checked independently: the XX structure has slope −24/5 at ζ = 1 and is outside span{J_R} (rank 5). §0 and the RESULTS block carry the qualifier |
| M2 | "Fixes the form", and the record line, overclaim | Accepted. The claim is narrowed to ζ = 1 (or the closed form), tree level, renormalisable polynomial couplings, up to O(M₅₄/Λ), plus Δη_thr. With sign(Φ), nothing beyond PS × D. The record line is replaced (§5; RESULTS) |
| M3 | The pre-registered τ is missing, and its omission is not recorded | Accepted. τ is reported for T± and Q± (§3.4, §0): T+ is D5 for μ² < 139 although η_eff < 0, and Q− is E for μ² < 420. Deviation D5 |
| M4 | The secondary quantity's FREE skipped the X2 clause | Accepted. Post-hoc pair λ = (2,2,2,1), g₄ = ±1/100, certified; X2 survives the threshold Hessian (2.52 > 0.55). Deviation D6 |
| S1 | An unregistered natural condition fixes the sign: a universal UV quartic plus one-loop SO(10) gauge running | Accepted. G = 1750K₁ + 160K₂₁₀ + 40K₇₇₀ verified exactly; Δη = +24c, +(80 − 32√2)c, +64c. Recorded in §0 and §6 as post hoc, not pre-registered; "relocated" is qualified to match |
| S2 | The witnesses violate s-wave unitarity by ×9–24 | Accepted. Noted, with the ×1/30 rescaling (homogeneity); A3's bound flagged for future protocols (§3.5, §6) |
| S3 | The result contradicts ITER_05's "F1 is the 126 ⊗ 126̄ Clebsch structure" | Accepted. Stated, with a proposed record line (§5) |
| S4 | "Extended survival" claims too much | Accepted. Reworded: sign(g₄) picks the light block, not D5 inside Δ (§3.4) |
| S5 | Lead with the closed form; "always positive" fails at ζ = −2 | Accepted. §0 leads with it, §3.2 carries it, "always" is corrected, and RA's kinetic identification is named (\|ζ\| = √2) |
| m1 | W± are witnesses in convention Q only | Accepted. Convention-t pairs added (§3.2) |
| m2 | A residual Q_SS in the D-image argument | Accepted. Subtracted (§4); conclusion unchanged |
| m3 | The sextet has a holomorphic mass | Accepted. One sentence added (§3.4) |
| m4 | S placed in the 10 is outside scope | Accepted. Listed under Not covered (§1, §6) |
| m5 | The sibling-audit quote is stale | Accepted. The current wording is cited; it agrees (§5) |
| m6 | Some "exact" labels are floating point | Accepted. Listed (§2) |
| m7 | The post-hoc invariance check is close to tautological | Accepted. A finite-rotation check through 5×5 minors was added; exact PASS (§3.1) |
| m8 | The freeze rests on mutable file times | Accepted as procedure. The referee confirms the times fit and that nothing had been computed before 18:30. Future freezes should send the prefix hash to the coordinator at freezing, or commit the prefix |
