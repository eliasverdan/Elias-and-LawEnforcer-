# Test FPS: the soldering field's Fierz–Pauli branch. Is there a healthy window for Pati–Salam-charged massive spin two from σ? Frozen protocol (29 October 2026)

*Requested on 29 Oct by the session that started this one, on the author's question of what work could show that the
metric-bundle identification is natural and physical: "Run a short, frozen kill check of the one sub-door of door H7
that the record grades UNTESTED and bundle-specific", with the grades WINDOW / MODEL-BUILDING / CLOSED pre-registered.*

- *Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded there
  as deviations, and the verdict under the frozen rules is always reported first.*
- *Disclosure. Before the freeze, the record files of §0.2 and the literature of §0.3 were read. No script for this test
  existed and nothing was computed; the coupling values and sizes quoted in §4 are hand estimates. The protocol was not
  refereed before the freeze. The independent referee pass comes after the run.*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or the blueprint, and nothing is committed (the starting
  session's instruction). Freezing rests on the prefix hash and the file times.*

## 0. Question, sources, premises

### 0.1 The sub-door and the questions

- [R] FD §8.4 (`notes/framework_design_2026-10-26/NOTE.md`): "PS-charged spin two from the soldering's σ", graded "part
  of the H7 door itself (UNTESTED)".
  - SOL L5 (`notes/soldering_2026-10/NOTE.md`): a kinetic term for σ "gives ghosts or, with a Fierz-Pauli structure,
    charged spin-2 fields".
  - The ghost branch is Trap 1 (closed by H0a). The Fierz–Pauli (FP) branch is excluded only by H7; with H7 dropped it
    is "precisely 'a PS-charged massive spin two with its own fibre'" (FD REF2 item 6).
- In the FP branch each internal component σ^A_{μν} (A ∈ E ≅ ℝ¹⁰, the 10 of SO(10)) is an FP field. Its gauge charges
  are those of the internal index: 10 → (6,1,1) ⊕ (1,2,2).
  - In the soldering's vacuum, V₊ → E₊ is the 6 of SU(4), i.e. 3 ⊕ 3̄ of colour, and V₋ → E₋ is the (1,2,2)
    [R: SOL L8; FD §8.2, the charged-graviton row].
- **Q-V (the vacuum).** Does the FP branch have a vacuum that is Lorentz-invariant, keeps the PS gauge group, and
  realises the soldering? Realising it means σ₀ is nondegenerate, so that Φ₀ = σ₀G⁻¹σ₀ᵀ has the inertia (6,4) that
  selects PS × D (SOL L1–L3).
- **Q-W (the window).** With the gauge charges fixed by that embedding, does the PS-charged massive spin-two content
  have a healthy window? That means no ghosts or tachyons, and a range between the mass m and the theory's intrinsic
  cutoff Λ wide enough to count as an effective theory.

### 0.2 Record inputs (read, not redone)

- SOL L1: σ enters only through Φ; its 45 redundant components, every spin-2 part included, are pure redundancy. SOL L5,
  and P4(d): a G-contracted kinetic term for σ has inertia (60,40).
- FD §8.2, §8.4; REF2 items 6 and 8. FD's towers row is MODEL-BUILDING: "A charged massive spin two has an intrinsic
  cutoff near its mass (Porrati–Rahman, abelian case, abstracts checked), so it comes with a tower".
- BP §2.2 (NG-G2 and its H7 door), §9.3 (H7 among the four untested doors).
- Test KS (`RESULTS_2026-10-16_testKS_null_direction_signature.md`, EXIT S): on N's natural (5,3) class the
  Kaluza–Klein spin-2 tower is tachyonic; healthy towers need a declared Riemannian metric (H11†, MODEL-BUILDING).
- OA working file `notes/obstruction_audit_2026-10-28/working/G_work/G_report.txt`, G6 (l.288–293; marked [A] there, and
  not carried into the refereed OA NOTE). In any branch where σ's spin-2 components are physical, a nondegenerate σ₀ is
  Lorentz-invariant only if L ↦ σ₀ρ(L)⁻¹σ₀⁻¹ is a homomorphism so(1,3) → so(10), which is zero. Part V checks this and
  sharpens it.
- SPEC K2: under strict K2 every state obeys (−1)^{2s}c = +1, with c = exp(3πi(B−L)).
- NC §2.1's table: with strict K2's content, b₄ = 14/3 and b_L = b_R = −11/3, in the convention where b > 0 is
  asymptotically free. minimal_rep §1.6: m_R = 4.52 × 10¹³ GeV, with α₃/α₂ = 1.12 there.

### 0.3 Literature (29 Oct; full texts read through ar5iv summaries unless marked)

- **[L-PR1]** Porrati and Rahman, arXiv:0801.2581 (Nucl. Phys. B 801 (2008) 174), full text.
  - A Stückelberg analysis of a charged FP field.
  - Minimal coupling becomes strongly coupled at m e^{−1/4}.
  - A dipole term ieαF h*h at their α = ½ removes the e/m⁴ operators and leaves Λ = m e^{−1/3}, "the highest
    achievable without extra massive degrees of freedom".
  - The minimal theory propagates superluminally in a constant electric field once eE ≥ (√3/2)m².
  - The analysis needs e ≪ 1.
- **[L-PR2]** Porrati and Rahman, arXiv:0812.4254 (Nucl. Phys. B 814 (2009) 370), full text.
  - A model-independent bound Λ_s ≤ C m e^{−1/(2s−1)}, C = O(1), e ≪ 1, for a charged massive spin s coupled to an
    abelian vector.
  - For spin 2, Λ = m/e^{1/3} (their Eq. 25). It is set by an O(e) dimension-7 operator with coefficient e/m³ that
    cannot be removed (their App. A).
  - e ≈ 0.3 is "at the edge" of the bound's validity. Known UV-complete examples have lower cutoffs.
  - Argyres–Nappi's open-string states have cutoff M_S and masses at least M_S.
  - Non-abelian charges are not treated.
- **[L-PR3]** Porrati and Rahman, arXiv:0809.2807 (ICHEP08 proceedings): abstract only.
- **[L-DW]** Deser and Waldron, hep-th/0112182 (Nucl. Phys. B 631 (2002) 369), full text. For spin 2:
  - the DoF count needs g = ½;
  - propagation is acausal for every g (the characteristics degenerate at eB = 2m²/3 in a constant magnetic field);
  - "no s = 2 theory, DoF preserving or otherwise, can be tree unitary";
  - no DoF-preserving coupling exists on general gravitational backgrounds: the traceless Ricci tensor must vanish,
    which a Maxwell stress tensor violates.
  - Deser and Waldron, hep-th/0304050: abstract only.
- **[L-AN]** Argyres and Nappi, Phys. Lett. B 224 (1989) 89. Not on arXiv; read through [L-PRS] and [L-PR2].
  - The first massive level of the open bosonic string in a constant abelian background: g = 2, five propagating DoF,
    causal for weak fields.
  - The Lagrangian needs d = 26.
  - mass² = 1/α′: the charged spin-two state sits at the string scale, with infinitely many non-minimal couplings.
- **[L-PRS]** Porrati, Rahman and Sagnotti, arXiv:1011.6411 (Nucl. Phys. B 846 (2011) 250), full text. As above;
  non-abelian Chan–Paton charges and superstrings are not treated.
- **[L-VZ]** Velo and Zwanziger, Phys. Rev. 186 (1969) 1337 and 188 (1969) 2218. Not read in the original. Their
  content (acausal propagation and loss of constraints for minimally coupled spin ≥ 3/2 in external fields) is taken
  from [L-PR1], [L-DW] and [L-PRS].
- **[L-CGZ]** Canfora, Giacomini and Zerwekh, arXiv:1610.02886, full text. They generalise the PR Lagrangian to SU(N)
  (covariantised, with a dipole term carrying f^{abc}). No non-abelian cutoff is derived.
- **[L-G]** Gravity.
  - Buchbinder, Gitman, Krykhtin and Pershin, hep-th/9910188 (abstract): a massive spin two is consistent only on
    restricted backgrounds, and in general only as an infinite series in 1/m.
  - Bonifacio, Hinterbichler and Rosen, arXiv:1903.09643 (abstract): the tree four-point growth of a massive spin two
    cannot be cured by exchanging scalars and vectors. A weakly coupled completion needs further massive states of
    spin ≥ 2 (Kaluza–Klein, strings).
  - The strong-coupling scales Λ₅ = (m⁴M̄_Pl)^{1/5} (generic) and Λ₃ = (m²M̄_Pl)^{1/3} (the best known) are
    [L, memory].
  - Afkhami-Jeddi, Kundu and Tajdini, arXiv:1811.01952, concerns spin > 2 and is not used.

### 0.4 Premises (declared, not tested)

- **P-FP (the class).**
  - The FP branch is S ⊃ ∫ Σ_A L_FP(σ^A; D), with the internal metric δ_AB and D the gauge-covariant derivative.
  - Add the most general dipole term, with one real coefficient α per gauge factor.
  - Not included: other non-minimal operators (quadrupoles, h†hFF contact terms, couplings to the PS-breaking fields).
    [L-PR1] and [L-PR2] state that they do not raise the cutoff parametrically. This premise fixes the class in which
    the O(1) constant is computed.
- **P-VAC.** A vacuum is a constant σ₀, a classical vev. A vacuum with ⟨σ⟩ = 0 and a bilinear condensate ⟨Φ⟩ of
  inertia (6,4) would need σ to be strongly coupled at the condensation scale. It is not considered.
- **P-SIG.** Mostly-minus η = diag(1,−1,−1,−1); D_μ = ∂_μ − i g A^a_μ T^a; F = (i/g)[D, D].
- **P-CUT.** The intrinsic cutoff is bounded above by the energy at which a tree amplitude violates partial-wave
  unitarity: Λ ≤ E_U. For an inelastic element, unitarity requires |a^J| ≤ ½.

## 1. Part V: the vacuum (exact, Fraction)

**Objects** (as Test KS §1).
- V = Sym²ℝ⁴ with the basis E_ab (a ≤ b): E_aa = e_a e_aᵀ and E_ab = e_a e_bᵀ + e_b e_aᵀ.
- G_λ(h,k) = tr(ηhηk) + λ tr(ηh) tr(ηk), with λ = −½.
- The Lorentz action ρ_*(L)h = Lᵀh + hL, for L ∈ so(1,3) = {L : Lᵀη + ηL = 0}. Three rotations and three boosts.
- E = ℝ¹⁰ with δ. A soldering σ is a 10 × 10 matrix, row A being the functional σ^A on V.
- The redundancy of SOL L1(b) is σ ↦ σM, with M ∈ O(V, G).
- θ(h) = tr(ηh), the trace functional.

**Cards.**
- **V0 (the FP kinetic term breaks the redundancy).**
  - Take the FP operator K(q) of §2.1 (m = 1), written as a bilinear form B(q) in the variables of σ^A.
  - Take four rational momenta q: two timelike, one spacelike, one null.
  - The space {M ∈ o(V, G) : M B(q) + B(q) Mᵀ = 0 for all four q} has dimension 0.
  - So in the FP branch the 45 components that SOL L1 found redundant are physical, and σ₀ is a physical vev.
- **V1 (Lorentz-invariant σ).**
  - The joint left kernel of the six matrices ρ_*(L_i) is one-dimensional, spanned by θ.
  - So the space {σ : σ ρ_*(L) = 0 for all L} has dimension 10, and every element is T θᵀ, of rank ≤ 1.
- **V2 (invariance up to a compact internal rotation).**
  - For each boost K_i, ρ_*(K_i) is diagonalisable over ℚ with eigenvalues {2, −2, 1, 1, −1, −1, 0, 0, 0, 0}. Its
    minimal polynomial is x(x−1)(x+1)(x−2)(x+2).
  - The sum of the three images im ρ_*(K_i) has dimension 9 and equals ker θ.
  - [Derived] Suppose σ ρ_*(K_i) = Ψ_i σ with every Ψ_i ∈ so(10). This is for arbitrary antisymmetric Ψ_i; no
    homomorphism property is needed.
    - Then σ kills every eigenvector with a nonzero real eigenvalue, since an antisymmetric matrix has none.
    - So σ vanishes on ker θ and has rank ≤ 1.
- **V3 (the soldered vacuum in the FP branch).**
  - (a) For any invertible σ₀, the internal stabiliser {X ∈ so(10) : Xσ₀ = 0} is 0. The concrete σ₀ is the congruence
    matrix of G, so Φ₀ is diagonal of inertia (6,4).
  - (b) The residual algebra {(X, L) : Xσ₀ = σ₀ρ_*(L)} is isomorphic to {L : ρ_*(L)ᵀM + Mρ_*(L) = 0}, with M = σ₀ᵀσ₀.
    Its dimension is:
    - 3 for M = G_J (the frame majorant tr(hk); the rotations);
    - 3 for M = ρ(B)ᵀ G_J ρ(B), with the rational boost cosh = 5/4, sinh = 3/4;
    - 0 for a random rational positive-definite M.
  - (c) For σ = T θᵀ, Φ = (θG⁻¹θᵀ) TTᵀ with θG⁻¹θᵀ = 4/(1+4λ) = −4. So inertia(Φ) = (0,1,9).
    - The stabiliser of Φ in so(10) is so(9) (dimension 36), which does not contain PS: the rank of so(6) ⊕ so(4) is 5,
      that of so(9) is 4.

**Reading of SOLDERING-LOST** [derived from V0–V3].
- In the FP branch every Lorentz-invariant vacuum has rank(σ₀) ≤ 1. Then the soldering's (6,4) sector is not realised,
  and SO(10) is unbroken or broken to SO(9).
- A nondegenerate σ₀ breaks the boosts. It also breaks every internal gauge symmetry; at most a rotation subgroup
  twisted with internal rotations survives.

## 2. Part W: the window (numerical; numpy, mpmath)

### 2.1 The Lagrangian (P-FP, complexified per charged component)

For a complex symmetric tensor h_{μν} in a representation R, with hermitian T^a and [T^a,T^b] = i f^{abc}T^c:
- L = (D_λh_{μν})†(D^λh^{μν}) − 2(D^μh_{μν})†(D_λh^{λν}) + [(D^μh_{μν})†(D^νh) + (D^νh)†(D^μh_{μν})]
  − (D_λh)†(D^λh) − m²(h†_{μν}h^{μν} − h†h) + i g α h†_{μλ}F^{μν}h_ν{}^λ,
  with h = η^{μν}h_{μν}.
- The gauge field has the canonical −¼F^aF^a, in Feynman gauge for internal lines.
- α is free, and is optimised (§2.2, W3).
- Representations: U(1) with charge 1; the SU(2) fundamental; the SU(3) fundamental; SU(4) on the 6 = Λ²4, with
  T(6) = 1. The normalisation is tr_□(T^aT^b) = ½δ^{ab}.
- Control theories, on the same engine:
  - the scalar L = (Dφ)†(Dφ) − m²φ†φ;
  - the Proca field L = −½(D_μW_ν − D_νW_μ)†(D^μW^ν − D^νW^μ) + m²W†W + i g κ W†_μF^{μν}W_ν.

### 2.2 Cards

- **W0 (content; exact).**
  - B−L on the 4 is diag(⅓, ⅓, ⅓, −1). On the 6 = Λ²4 it is ±⅔, three each.
  - Q = T3L + T3R + (B−L)/2 gives ±⅓ on (6,1,1) and {1, 0, 0, −1} on (1,2,2).
  - Strict K2: c = exp(3πi(B−L)) = +1 on both, so these spin-two bosons are admissible.
- **W1 (the free multiplet's health; controls).**
  - (a) K(q)⁻¹ = Π(q)/(q² − m²) on symmetric tensors, off shell, at 5 random q, to 10⁻¹⁰ relative. Here
    Π = ½(PP + PP) − ⅓PP, with P_μν = η_μν − q_μq_ν/m².
  - (b) The polarisation tensors ε(p,λ), λ = −2..2, built from spin one by Clebsch–Gordan:
    - they are symmetric, transverse, traceless and orthonormal under ε*_{μν}ε^{μν};
    - Σ_λ ε ε* = Π on shell, to 10⁻¹².
    - So the residue is a positive projector of rank 5 (no ghost), and m² > 0 (no tachyon).
- **W2 (engine controls).**
  - (a) The analytic vertices against a brute-force evaluation of L by multilinear coefficients, to 10⁻¹². For spin 0,
    1 and 2, and for the Yang–Mills cubic vertex.
  - (b) The scalar Compton and annihilation amplitudes against the closed form, to 10⁻¹⁰.
  - (c) Ward identities.
    - For Compton and annihilation; spin 0, 1 and 2; α, κ ∈ {−1, 0, 0.5, 2}; √s/m ∈ {3, 10, 30}.
    - Each colour-ordered amplitude, and their sum, vanishes when one gauge boson's polarisation is replaced by its
      momentum. Tolerance 10⁻⁹, relative to the largest physical helicity amplitude at that point.
    - Current conservation holds for the three-point vertex with on-shell h and h̄.
  - (d) Spin-one growth. At θ = π/2 over √s/m ∈ [10², 10³], fit the exponent n of max over helicities of |M(γγ)|.
    - Some κ* in [−3, 3] (step 0.05) has n ≤ 0.2, and n(κ = 0) ≥ 1.7.
    - The scalar has n ≤ 0.2.
  - (e) Partial waves.
    - d-function orthogonality, with 200-point Gauss–Legendre, to 10⁻¹⁰.
    - Three spin-two γγ helicity amplitudes at √s/m = 5 are reconstructed from J ≤ 40, to 10⁻⁶ of their maximum.
  - (f) Colour.
    - The commutation relations and T(R) hold, to 10⁻¹².
    - The channel formula of W3 reproduces the direct SVD norm for 20 random (a₁, a₂), to 10⁻¹⁰.
  - Any failure makes the run INVALID.
- **W3 (the scan; decides Q-W).**
  - **The process γγ.** h(p₁,λ₁) h̄(p₂,λ₂) → V(k₁,σ₁) V(k₂,σ₂), in the CM frame with h along +z and V₁ at angle θ
    (φ = 0).
    - Diagrams: h exchange in two orderings, the contact term, and for SU(N) the s-channel V exchange.
    - Colour-ordered amplitudes: A₁, the coefficient of T^aT^b, and A₂, the coefficient of T^bT^a.
  - **Partial waves.** a^J = √β/(32π√2) ∫ d^J_{λμ}(θ) A(θ) d cos θ.
    - Here λ = λ₁ − λ₂ and μ = σ₁ − σ₂, with J ≤ 12 and 200-point Gauss–Legendre.
    - Colour: the maximum over the irreducible channels of R ⊗ R̄. For U(1) it is |a₁ + a₂|.
  - **The unitarity scale.**
    - F(E; α, R) := max over J, helicities and colour of |a^J| at g = 1. The amplitude is exactly ∝ g².
    - E_U(g; α, R) := the smallest √s/m with g²F ≥ ½ (the unitarity bound for an inelastic element). It is taken on the
      grid [2(1 + 10⁻⁴), 2000] (400 log points) and refined by bisection to 10⁻⁴.
  - **The best dipole.** α*(g, R) := argmax over α of E_U, for α ∈ [−3, 3] (step 0.01, then golden section within
    ±0.01). If α* lies within 0.05 of ±3, the range is extended to ±10.
  - **Recorded only.**
    - The process hh(s): h h̄ → V* → h′h̄′, with h′ a distinct species of the same charges. Its J = 1 unitarity scale at
      the same α*.
    - The growth exponents of F at α = 0 and at α*, over √s/m ∈ [10², 10³], for both processes.
    - E_U at α = 0, and E_U at |a| = 1.
  - **Couplings** (one loop).
    - Inputs: α_s(M_Z) = 0.1180, α⁻¹(M_Z) = 127.952, s²_W = 0.23122, M_Z = 91.1876 GeV.
    - Below m_R = 4.52 × 10¹³ GeV: b = (41/10, −19/6, −7).
    - Above m_R: g₄ = g₃(m_R) and g_L = g_R = g₂(m_R), with b₄ = −14/3 and b_L = b_R = +11/3, in the convention
      dg/dln μ = b g³/16π² [R: NC §2.1].
  - **Components.**
    - (6,1,1): SU(3)□ with g₃ for m < m_R; SU(4)₆ with g₄ for m ≥ m_R.
    - (1,2,2): SU(2)□ with g₂ for m < m_R; SU(2)□ with g_L for m ≥ m_R.
    - Recorded: U(1) with charge 1 and coupling e(m), for the bidoublet's charged component.
  - **Masses.** m ∈ {10³, 10⁴, …, 10¹⁷} GeV, and m_R. The couplings are taken at μ = m, and recorded also at μ = 10m.
  - **The window measure.**
    - R(c, m) := E_U(g(m); α*, R_c).
    - Gravity [L]: Λ₃/m = (M̄_Pl/m)^{1/3} and Λ₅/m = (M̄_Pl/m)^{1/5}, with M̄_Pl = 2.435 × 10¹⁸ GeV.
    - W(c, m) := min(R, Λ₃/m).

## 3. Decision rules

- **Order:** INVALID, then Part V, then Part W.
- **INVALID** if any W1 or W2 control fails, or if a script crashes before W3 completes.
- **The Part V qualifier.**
  - SOLDERING-LOST if V0–V3 come out as stated in §1.
  - Otherwise V-UNEXPECTED. Investigate before any reading; no qualifier is assigned.
- **The residue grade** (Q-W). It is graded for the content of §2, with PS broken by declared fields in a
  Lorentz-invariant vacuum.
  - **WINDOW** if W(c, m) ≥ 10 for some component c and some m in the scan.
    - Then the signature is that component, a massive spin two with the stated charges.
    - The mass range is the set of scanned m with W ≥ 10. The collider lower bound is not computed.
  - **MODEL-BUILDING** if W < 10 everywhere and W1 holds. Health over a decade then needs new states within a factor
    max W of m: a tower, or a declared completion.
  - **CLOSED** if the free multiplet had a negative-norm or tachyonic mode, i.e. no healthy range at all. W1 is also a
    control, so once W1 passes this grade cannot be reached; it is listed for completeness.
- **The sub-door grade** (the soldering's σ with an FP kinetic term; Q-V and Q-W together).
  - CLOSED if SOLDERING-LOST. No Lorentz-invariant vacuum then realises the PS embedding of the fibre, so with those
    couplings the sub-door has no healthy range.
  - Otherwise, the residue grade.
- **Headline:** "sub-door: <grade>; residue: <grade>".
- **Rails.**
  - Wording stays at "the constructions tested". No statement about nature, and none about the author's beliefs.
  - Strict K2 is kept; K2′ is never re-proposed.
  - Never write that charged massive spin two is inconsistent in general. Strings realise it at the string scale
    ([L-AN]).
  - Each of the following gets one phrase and is not tested:
    - higher-derivative and non-local spin two;
    - spin two on which PS acts through the Lorentz indices (Coleman–Mandula; BP §2.2);
    - condensate vacua (P-VAC);
    - non-minimal classes beyond P-FP;
    - loops;
    - non-constant non-abelian backgrounds beyond tree amplitudes;
    - gravity beyond the [L] scales.

## 4. Stated priors (hand estimates before any script)

| item | prior |
|---|---|
| V0–V3 as stated (SOLDERING-LOST) | 97 % |
| every W1–W2 control passes in run 1 | 65 % (a new engine; a failure means a later run, with the deviation recorded) |
| W2(d): the Yang–Mills-like κ* is unitary (n ≈ 0) and κ = 0 grows like E² | 90 % |
| recorded: the hh(s) exponent of F is 8 at α = 0 and 6 at α* | 70 % |
| recorded: the γγ exponent at α* is ≤ 6 | 60 % |
| R at g²T(R) ≈ 0.15–0.5 (the PS components) lies in 4–9 | 55 %; the bidoublet near m_R is the largest |
| max W ≥ 10 (WINDOW) | 20 % |
| overall: sub-door CLOSED; residue MODEL-BUILDING / WINDOW / INVALID / other | 95 %; 70 / 20 / 7 / 3 % |

Hand estimates behind the R row:
- The one-loop couplings range over g₃ ≈ 1.06 (1 TeV) to 0.57 (m_R), g₄ ≈ 0.57–0.52, g₂ ≈ 0.65–0.54, g_L ≈ 0.54–0.58.
- With F ≈ c (√s/2m)⁶ and c ≈ 10⁻³–10⁻², R ≈ 2 (½/(c g² T))^{1/6}.

## 5. What each outcome means (stated in advance)

- **Sub-door CLOSED, residue MODEL-BUILDING.**
  - The FP branch cannot keep the soldering's vacuum. What it carries, a 10-plet of massive spin two with fixed PS
    charges, has no window in the class P-FP.
  - So the sub-door is not bundle-specific beyond the type dictionary, and its content joins FD §8.4's towers row.
  - H7's untested list loses its bundle-specific entry; the higher-derivative and non-local rows stay UNTESTED.
  - A proposed record wording would go in the NOTE; it is not applied.
- **Residue WINDOW.**
  - A signature exists in the stated mass range: massive spin two with the charges of the colour triplet or of the
    electroweak bidoublet.
  - With SOLDERING-LOST it is generic: any PS or SO(10) model with a 10-plet of massive spin two shares it. It is not
    a bundle-only signature.
- **V-UNEXPECTED.** Investigate before any reading.
- **INVALID.** Fix the engine and rerun, with the deviation recorded.

## 6. Files and rules

- **Freezing.** The sha256 of the bytes up to and including the marker text. The file is LF and is never re-saved;
  results are appended in binary mode. `fps_common.py` refuses a run on any other prefix.
- **Folder:** `notes/h7_sigma_fp_2026-10-29/`.
  - `fps_common.py`: start-up, the prefix check and the environment record.
  - `fps_vacuum.py`: Part V.
  - `fps_engine.py`: the Part W engine.
  - `fps_run.py`: every card, then the decision.
  - Logs: `out/fps_run_runN_output.txt` and `.json`.
- **Runtime:** the Codex CPython 3.12.14, with `scripts/_deps` (numpy 2.5.3, scipy 1.18.1, sympy 1.14.0,
  mpmath 1.3.0), and PYTHONIOENCODING=utf-8.
- **Development checks.** While the engine is written, the control cards W1 and W2 may be run on their own, with logs in
  `dev/`; they are disclosed. No V or W3 card is evaluated before run 1.
- **Crashes.** A crash makes that run INVALID. Its log is kept, and later runs are numbered.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 29 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `0dc823f0785e9c8780681e027303eda5d4c2c45588c2059a4f00b63ae64a0b93`.
- **Frozen at** 2026-10-29 11:33 (+01:00), before any script for this test existed (`notes/h7_sigma_fp_2026-10-29/`
  did not exist).
- **Approval.** Frozen on the starting session's instruction ("Write the protocol as a frozen ... file with a prefix
  hash before any script exists"). Not refereed before the freeze; the referee pass follows the run.
- **Start-up check.** `notes/h7_sigma_fp_2026-10-29/fps_common.py` (PREFIX_SHA) refuses a run on any other prefix.


## Results: Test FPS (run 1, 29 October 2026)

- **Scripts** (sha256), in `notes/h7_sigma_fp_2026-10-29/`:
  - `fps_run.py` c0c5c4a9…, `fps_engine.py` b34d291a…, `fps_vacuum.py` f78aa8ad…, `fps_common.py` 8f12cc97….
  - The prefix check passed (0dc823f0… = PREFIX_SHA).
  - Runtime: the Codex CPython 3.12.14, with numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0 and sympy 1.14.0 from
    `scripts/_deps`. Run time 718 s.
- **Records:** `out/fps_run_run1_output.txt` (sha256 f5460e2c…) and `out/fps_run_run1.json` (095daf1b…).
- **Development run** (protocol §6): `dev/fps_dev_run1_output.txt` (a31eaeaa…).
  - It ran the control cards W1 and W2 only, with the same script hashes as run 1, and every control passed.
  - No V or W3 card was evaluated before run 1.
- **Checks.** No failure line.
  - Every control passes:
    - W1(a) 1.6 × 10⁻¹⁴; W1(b) ≤ 2.7 × 10⁻¹⁵;
    - W2(a) ≤ 1.6 × 10⁻¹⁵; W2(b) 8.5 × 10⁻¹⁴; W2(c) worst 4.2 × 10⁻¹², no failing row;
    - W2(d): κ* = −1.00 with n = 0.000; n(κ = 0) = 2.000; scalar n = 0.000;
    - W2(e) 1.2 × 10⁻¹⁴ and 2.8 × 10⁻¹⁰; W2(f) ≤ 1.5 × 10⁻¹⁵.
  - W0 as stated.
  - Part V exactly as stated in §1:
    - V0: dim o(V, G) = 45, invariant dimension 0;
    - V1: a one-dimensional left kernel, proportional to θ;
    - V2: the stated eigenspaces, with the images summing to ker θ;
    - V3: stabiliser 0; residual dimensions (3, 3, 0); θG⁻¹θᵀ = −4; inertia (0,1,9); stabiliser so(9).
- **Implementation notes** (no deviation of substance).
  - I1. The α scan.
    - The 601 grid values are ranked by the grid-interpolated E_U, and the five best are recomputed with the frozen
      bisection (10⁻⁴).
    - The golden section within ±0.01 (tolerance 10⁻³ in α) uses the bisection. Every reported E_U is a bisection
      value.
    - α* lay between +1.25 and +1.41 everywhere, so the extension to ±10 was not triggered.
  - I2. The log has a table at g ∈ {0.3, 0.5, 0.7, 1.0, 1.3} for each representation. It is labelled as not
    pre-registered, and decides nothing.
  - I3. The console capture of run 1 was byte-identical to the log and was deleted.

**VERDICT: sub-door: CLOSED; residue: MODEL-BUILDING.**
- Part V: SOLDERING-LOST.
- Part W: max W = 5.18, at the (1,2,2) at m_R (SU(2), g = 0.540, α* = +1.25). W is below 10 at every scanned mass.

What the run certifies:

| question | answer | cards |
|---|---|---|
| Q-V | In the FP branch no element of the redundancy algebra o(V, G) preserves the kinetic form, so σ₀ is a physical vev. Lorentz-invariant σ, even up to compensating internal rotations, have rank ≤ 1 and cannot solder: their Φ has inertia (0,1,9) and stabiliser so(9). An invertible σ₀ has a trivial internal stabiliser, so it Higgses every internal gauge symmetry, and it keeps at most a rotation subalgebra (dimensions 3, 3, 0) | V0–V3 |
| Q-W, health | The free FP multiplet is healthy: its residue is the positive projector of rank 5, and m² > 0 | W1 |
| Q-W, window | With the dipole chosen at each point to maximise it, tree unitarity of h h̄ → VV fails at √s/m = R. For the (6,1,1), R runs from 4.03 (1 TeV, SU(3), g = 1.06) to 4.83 (10¹³ GeV), and is 4.40–4.49 above m_R (SU(4) on the 6). For the (1,2,2) it is 4.92–5.18. Gravity's Λ₃ binds only at 10¹⁷ GeV (2.90). No component reaches 10 at any mass | W3 |
| recorded | R(\|a\| = 1) ≤ 5.68; R(μ = 10m) ≤ 5.17; R(α = 0) ≤ 4.00; R_hh(α*) ≤ 4.78; U(1) with e ≈ 0.32: 5.58–5.68. Growth exponents: γγ E⁶ at α = 0 and at α*; hh(s) E⁸ at both. E_U ≈ C m g^{−1/3}, with C ≈ 3.7–4.3 at g = 1 | W3 |

**Post-hoc** (not pre-registered; its question is written in the script, before it ran).
- Files: `notes/h7_sigma_fp_2026-10-29/fps_posthoc_pr_dipole.py` (cf7451ae…), log `posthoc/fps_posthoc_run1_output.txt`
  (35e9a298…).
- The hh(s) growth drops from E⁸ to E⁶ at one dipole strength, α_PR = +1.000. This is Porrati–Rahman's mechanism; in
  this normalisation it is their 2009 α = 1. γγ stays at E⁶ there.
- At α_PR the smaller of the two unitarity scales is 4.85 m (the bidoublet at m_R) and 3.68 m (the triplet at 1 TeV).
  The window does not open there either.

Reading, under the frozen rails:
- **The sub-door does not survive its own kinetic term.**
  - The soldering keeps PS unbroken only because σ's extra components are redundancy.
  - A Fierz–Pauli term makes them physical. An invertible vev then breaks every internal gauge symmetry and the boosts,
    and the Lorentz-invariant vevs cannot solder.
- **The content has no window.** The PS-charged massive spin-two 10-plet is strongly coupled within a factor of about 5
  of its mass at the best dipole, in every colour channel and at every scanned mass.
  - The parametric law is Porrati–Rahman's g^{−1/3}, and the computed constant is about 4.
  - Health over a decade needs new states near the mass: a tower or a declared completion. This is FD §8.4's towers
    row (MODEL-BUILDING).
- **Not touched:**
  - higher-derivative and non-local PS-charged spin two (UNTESTED);
  - condensate vacua (P-VAC);
  - non-minimal classes beyond P-FP, for which PR's bound is parametric only;
  - PS acting through the Lorentz indices (Coleman–Mandula);
  - loops; non-constant non-abelian backgrounds beyond tree amplitudes;
  - gravity beyond the [L] scales.
- **Charged massive spin two in general is not touched.** It exists in string theory at the string scale [L-AN].

### Priors against outcomes

| item | prior | outcome |
|---|---|---|
| V0–V3 as stated (SOLDERING-LOST) | 97 % | yes |
| every W1–W2 control passes in run 1 | 65 % | yes (in the development run too) |
| W2(d): κ* unitary, κ = 0 grows like E² | 90 % | yes: κ* = −1.00 with n = 0.000; n(0) = 2.000 |
| recorded: the hh(s) exponent is 8 at α = 0 and 6 at α* | 70 % | 8 at α = 0, yes. At α* it is 8 too: α* is the γγ optimum. The E⁸ cancels at α = 1.000 (post-hoc) |
| recorded: the γγ exponent at α* is ≤ 6 | 60 % | yes, 6.00; also 6.00 at α = 0 |
| R at g²T(R) ≈ 0.15–0.5 lies in 4–9 | 55 % | yes: 4.03–5.18 |
| max W ≥ 10 (WINDOW) | 20 % | no: 5.18 |
| overall: sub-door CLOSED; residue MODEL-BUILDING / WINDOW / INVALID / other | 95 %; 70 / 20 / 7 / 3 % | **sub-door CLOSED; residue MODEL-BUILDING** |

The independent referee pass follows; its report and dispositions are in `notes/h7_sigma_fp_2026-10-29/NOTE.md` §8.


## Referee (29 October 2026) and dispositions

- **Report:** `notes/h7_sigma_fp_2026-10-29/referee.txt`, with checks in `referee_checks/`.
  - MUST-FIX 0, SHOULD-FIX 4, MINOR 19, all accepted. The verdict is unchanged.
  - The referee reproduced every decisive number with its own code (max W 5.1799 against 5.1801), and Part V in exact
    arithmetic.
  - Dispositions: `notes/h7_sigma_fp_2026-10-29/NOTE.md` §8.
- **Corrections to the results block above.** The frozen prefix is not touched.
  - D1 (was I1). The α scan is a deviation of procedure from §2.2 W3, not only an implementation detail.
    - The 601 grid values were ranked by grid-interpolated E_U, and the five best were recomputed with the frozen
      bisection. A golden section with tolerance 10⁻³ in α followed.
    - No effect. The referee's independent scan over all 601 α values, on a 1001-point energy grid, gives:
      - the triplet at 1 TeV: α* = +1.4109, E_U = 4.03475 (run 1: +1.4108, 4.03489);
      - the bidoublet at m_R: α* = +1.2480, E_U = 5.18003 (run 1: +1.2479, 5.18011).
    - No α in [−3, 3] gives E_U > 10.
  - α* lay between +1.25 and +1.41 on the 32 decisive rows. Over all 68 solutions, the U(1) rows and the I2 table
    included, it lies between +1.156 and +1.476. The extension to ±10 was never triggered.
  - I3. The deleted console capture was the full `2>&1` stream of run 1. `diff` found it byte-identical to the log, so
    stderr was empty. Future runs keep the capture.
  - The Q-V row of "What the run certifies" covers rank 1. Rank 0 (σ₀ = 0) leaves SO(10) unbroken.
  - "R(α = 0) ≤ 4.00" is 4.002.
  - The line "E_U ≈ C m g^{−1/3}, C ≈ 3.7–4.3" comes from the I2 table, which was not pre-registered.
  - In the post-hoc paragraph, "γγ stays at E⁶ there" was computed for U(1).
  - The development disclosure is consistent with the file times and not otherwise verifiable. One further pre-run
    activity is disclosed: a timing call evaluated `amp_annihilation` and `amp_hh_s` at √s = 3.1 and 7.3 (200 nodes)
    and printed only the time per call. No partial wave, F or E_U was computed or printed.
- **Literature corrections.** The frozen §0.3 wording is kept.
  - PR2's statement that the O(e) dimension-7 operators cannot be removed is in its main text (Eqs. 23–25). Its App. A
    treats the O(e²) dimension-11 operator instead.
  - "At the edge" paraphrases PR2's "at the limit of the range of validity".
  - PR1's dipole carries "+ c.c.", so its α = ½ is PR2's α = 1, which is the post-hoc α_PR.

- **Record (29 October 2026, at the author's request).** The record wording of the NOTE's §5 was applied as dated
  "29 Oct (Test FPS)" notes:
  - in `notes/framework_design_2026-10-26/NOTE.md` §8.4: the σ row (CLOSED (tested; Part V exact)), the towers row,
    and the line on H7;
  - in `notes/dynamics_blueprint_2026-10/NOTE.md`: §2.2, §3.1 (the H7 row), §3.2 (item 3) and §9.3 (the H7 item).
  - H7 stays UNTESTED, and the door counts are unchanged. Nothing is committed.
