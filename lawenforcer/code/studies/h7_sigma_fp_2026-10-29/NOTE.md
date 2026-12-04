# Test FPS: the soldering field's Fierz–Pauli branch (door H7) — frozen kill check (29 October 2026)

*Requested on 29 Oct by the session that started this one: "Run a short, frozen kill check of the one sub-door of
door H7 that the record grades UNTESTED and bundle-specific." The sub-door is FD §8.4's "PS-charged spin two from the
soldering's σ": σ gets a Fierz–Pauli (FP) kinetic term, and its Pati–Salam-charged components become massive spin-two
fields. The grades WINDOW / MODEL-BUILDING / CLOSED were set by the request and pre-registered.*

- *Protocol, frozen before any script existed: `../../RESULTS_2026-10-29_testFPS_sigma_fierz_pauli_window.md`
  (prefix sha256 `0dc823f0…0b93`). Results are appended below its marker.*
- *Scripts: `fps_common.py`, `fps_vacuum.py` (Part V), `fps_engine.py` (Part W engine), `fps_run.py`. Run of record:
  `out/fps_run_run1_output.txt` and `.json`. Development runs of the control cards only: `dev/`.*
- *Referee: `referee.txt` (with any checks in `referee_checks/`); dispositions in §8.*
- *Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed. On 29 Oct, at the author's
  request, the record wording of §5 was applied to FD §8.4 and to the blueprint's H7 lines, as dated notes
  (§2.2, §3.1, §3.2, §9.3).*
- *Aliases: FD = `../framework_design_2026-10-26/NOTE.md`; SOL = `../soldering_2026-10/NOTE.md`; BP =
  `../dynamics_blueprint_2026-10/NOTE.md`; OA = `../obstruction_audit_2026-10-28/`; KS =
  `../../RESULTS_2026-10-16_testKS_null_direction_signature.md`. Literature tags as the protocol's §0.3.*

## 0. In brief

- **Verdict, by the frozen rules: sub-door CLOSED; residue MODEL-BUILDING.** Run 1 passed every control and was not
  changed.
- **The vacuum (Part V, exact).** The FP branch cannot keep the soldering's vacuum.
  - This is for constant classical vevs and the positive internal metric δ_AB. Condensate vacua are not covered.
  - The FP kinetic term breaks the O(6,4) redundancy that kept PS unbroken. An invertible σ₀ then leaves no internal
    gauge generator unbroken (photon and gluons included) and breaks the boosts.
  - Every Lorentz-invariant vacuum has rank ≤ 1, so it cannot solder, and SO(10) is unbroken or broken to SO(9).
  - So the sub-door has no healthy range with the couplings of the fibre's PS embedding (SOLDERING-LOST).
- **The window (Part W, computed).** The content the branch carries is a 10-plet of massive spin two with fixed charges:
  a colour triplet with Q = ∓⅓ and an electroweak bidoublet. It has no window.
  - Tree-level unitarity of h h̄ → two gauge bosons fails at √s = 4.0–5.2 m, for every mass from 1 TeV to 10¹⁷ GeV.
    This holds with the dipole coefficient chosen, at each point, to push the failure as high as possible, and in the
    worst colour channel of the full non-abelian amplitude.
  - The pre-registered threshold was 10 m. The largest value found is 5.18 m, for the bidoublet at m_R.
  - Health over a decade therefore needs new states within a factor of about 5 of the mass: a tower or a declared
    completion. This is FD §8.4's towers row.
- **The literature agrees, and extends.** The amplitudes follow Porrati–Rahman's abelian scaling:
  E_U ≈ (3.7–4.3) m g^{−1/3}, read off the fixed-g table (I2, not pre-registered).
  - A post-hoc check finds their mechanism exactly: at dipole strength α = 1.000, the E⁸ growth of the single-boson
    current cancels and E⁶ is left.
  - The same holds for every representation computed: U(1), the SU(2) and SU(3) fundamentals and the 6 of SU(4).
    The E⁶ growth is the same, the g^{−1/3} law is the same, and C = 3.7–4.3 at g = 1. §4 says what extends and what
    does not.
- **What it means for the record.**
  - The request asked about one signature: massive colour-triplet and electroweak-bidoublet spin-two partners of the
    graviton. In the constructions tested it does not arise as an elementary, weakly coupled state with a window.
  - After SOLDERING-LOST that signature is not bundle-only. Any PS or SO(10) model with such a 10-plet shares it
    (protocol §5).
  - Charged spin-two states do exist in known completions (open strings; Kaluza–Klein towers). They come with a tower and
    sit at or near their own cutoff.
  - H7 stays UNTESTED through its higher-derivative and non-local rows. What it loses is its one untested
    bundle-specific sub-door.

## 1. The question

- **The sub-door** [R: FD §8.4, REF2 item 6; SOL L5]. SOL L5: a kinetic term for σ gives "ghosts or, with a Fierz-Pauli
  structure, charged spin-2 fields". The ghost branch is Trap 1 (H0a). The FP branch was excluded only by H7, so with H7
  dropped it is the door.
- **What the FP branch is.** Each internal component σ^A_{μν} (A in the 10 of SO(10)) becomes an FP field with a positive
  internal metric δ_AB. Its gauge charges are those of the internal index: 10 → (6,1,1) ⊕ (1,2,2). In the soldering's
  vacuum V₊ → E₊ (the 6 of SU(4), 3 ⊕ 3̄ of colour) and V₋ → E₋ (the (1,2,2)) [R: SOL L8].
- **Q-V.** Does the FP branch keep a vacuum that is Lorentz-invariant, keeps the PS gauge group, and realises the
  soldering (σ₀ invertible, so that Φ₀ has the inertia (6,4) that selects PS × D)?
- **Q-W.** With the charges fixed by that embedding, is there a healthy window: no ghosts or tachyons, and Λ/m ≥ 10
  between the mass and the intrinsic cutoff?

## 2. Part V: the vacuum — SOLDERING-LOST (exact)

Every card came out as pre-registered (log l. "V0" to "Part V qualifier"):

| card | result |
|---|---|
| V0 | dim o(V, G) = 45; no element of it preserves the FP kinetic form at four momenta (timelike ×2, spacelike, null): dimension 0. Control: G⁻¹ is o(G)-invariant on the rows, as the soldering's Φ needs |
| V1 | the joint left kernel of the six ρ_*(L) is one-dimensional and spanned by θ = tr(η ·); the Lorentz-invariant σ are T θᵀ, dimension 10, rank ≤ 1 |
| V2 | each boost acts diagonalisably over ℚ with eigenvalues {±2, ±1, ±1, 0⁴}; the three images sum to ker θ (dimension 9) |
| V3(a) | the soldered σ₀ (Φ₀ diagonal of inertia (6,4)) is invertible, and its internal stabiliser in so(10) is 0 |
| V3(b) | the residual algebra {(X, L) : Xσ₀ = σ₀ρ_*(L)} has dimension 3 for the frame majorant (the rotations), 3 for a boosted one, 0 for a random positive form. In general [I, referee item 7] it is a compact subalgebra of so(1,3), since ρ_* is faithful and ρ_*(L) is antisymmetric for the positive form σ₀ᵀσ₀. So it is conjugate into so(3), with dimension ≤ 3 |
| V3(c) | for σ = Tθᵀ, θG⁻¹θᵀ = −4 and inertia(Φ) = (0,1,9); its stabiliser is so(9) (dimension 36), which cannot contain PS (rank 5 against 4) |

**What the cards are** (referee item 9).
- V1 is the elementary fact that the only Lorentz-invariant symmetric tensor is η_μν, so ⟨σ^A_μν⟩ = T^A η_μν.
- V0 is the only card that depends on the FP structure. It removes the redundancy as a compensator.
- The referee's robustness checks (`referee_checks/ref_partV*`):
  - V0 stays 0 if σ^A is identified with a tensor through the DeWitt dual G⁻¹ rather than by η-lowering.
  - At a single momentum 13 elements of o(V, G) preserve the form, so the four momenta are needed.
  - No element of the whole of gl(V) preserves the FP form at the four momenta. So the only compensators available to a
    vacuum are the internal so(10) and Lorentz, as V2–V3 assume.

**Reading** [derived from V0–V3].
- **The redundancy is what keeps PS.** In the soldering's own theory, σ enters only through Φ, and an internal rotation R
  of σ₀ is undone by the O(6,4) redundancy when R ∈ S(O(6) × O(4)) (SOL L1, L3). The FP kinetic term breaks that
  redundancy entirely (V0), so σ₀ becomes a physical vev.
- **Then an invertible σ₀ leaves no internal generator unbroken** (V3(a)): Xσ₀ = 0 forces X = 0. The photon and the
  gluons would be massive. At most an so(3) locked to spatial rotations survives, and the boosts are broken (V3(b)).
- **A Lorentz-invariant vacuum has rank ≤ 1** (V1–V2). This holds even when Lorentz is allowed to be compensated by any
  internal rotations, since an antisymmetric matrix has no real nonzero eigenvalue. So the (6,4) sector that selects
  PS × D is not realised, and SO(10) is unbroken or broken to SO(9) (V3(c)).
- **The other horn** [I]. A non-compact internal compensator would need an indefinite internal kinetic metric. That
  makes the E₋ spin-two components ghosts, which is the ghost branch (Trap 1, H0a), and V3(a) still Higgses the gauge
  group. So both horns close.
  - The referee checked this horn (R3). With an internal metric of inertia (6,4), σ₀ is Lorentz-invariant up to an
    so(E, D) compensator, with a 6-dimensional twisted residual algebra. Its stabiliser in the compact so(10) is still 0.
- **What this sharpens.** OA's working note G6 [A] observed that a nondegenerate σ₀ breaks Lorentz. Part V adds that it
  also breaks every internal gauge symmetry, and that the Lorentz-invariant vacua cannot solder.
- Not covered (P-VAC): a vacuum with ⟨σ⟩ = 0 and a bilinear condensate ⟨Φ⟩ of inertia (6,4). It needs σ strongly
  coupled at the condensation scale.

## 3. Part W: the window — no window; residue MODEL-BUILDING

**The controls** (W1, W2; all passed in the development run and again in run 1).
- The FP propagator is Π/(q² − m²) off shell (1.6 × 10⁻¹⁴). The five polarisation tensors are orthonormal and complete,
  so the residue is a positive rank-5 projector: no ghost, no tachyon (W1).
- The analytic vertices for spin 0, 1 and 2, and the Yang–Mills vertex, agree with a brute-force evaluation of the
  Lagrangian to 10⁻¹⁵ (W2(a)).
- Scalar Compton scattering and annihilation agree with the closed form to 8.5 × 10⁻¹⁴ (W2(b)).
- Every Ward identity holds, for each colour-ordered amplitude and their sum (worst 4.2 × 10⁻¹²; W2(c)).
- The Proca control finds the Yang–Mills value κ* = −1 with no growth, and E² growth at κ = 0 (W2(d)). Partial waves
  reconstruct amplitudes to 3 × 10⁻¹⁰ (W2(e)), and the colour-channel formula matches a direct SVD (W2(f)).

**The scan** (W3; E_U = √s/m at which the largest partial wave of h h̄ → VV reaches the inelastic unitarity bound ½,
with the dipole α* chosen per point to maximise it; couplings at μ = m).

| m (GeV) | (6,1,1): group, g | α* | R | (1,2,2): g (SU(2)) | α* | R | Λ₃/m | W = min(R, Λ₃/m): (6,1,1) / (1,2,2) |
|---|---|---|---|---|---|---|---|---|
| 10³ | SU(3), 1.062 | +1.41 | 4.03 | 0.639 | +1.28 | 4.92 | 1.3 × 10⁵ | 4.03 / 4.92 |
| 10⁶ | SU(3), 0.817 | +1.36 | 4.36 | 0.606 | +1.27 | 5.00 | 1.3 × 10⁴ | 4.36 / 5.00 |
| 10⁹ | SU(3), 0.688 | +1.32 | 4.60 | 0.577 | +1.26 | 5.07 | 1.3 × 10³ | 4.60 / 5.07 |
| 10¹² | SU(3), 0.606 | +1.30 | 4.78 | 0.552 | +1.25 | 5.14 | 135 | 4.78 / 5.14 |
| 4.52 × 10¹³ (m_R) | SU(4) on the 6, 0.572 | +1.35 | 4.40 | 0.540 | +1.25 | **5.18** | 37.8 | 4.40 / **5.18** |
| 10¹⁵ | SU(4) on the 6, 0.555 | +1.34 | 4.44 | 0.551 | +1.25 | 5.15 | 13.4 | 4.44 / 5.15 |
| 10¹⁷ | SU(4) on the 6, 0.533 | +1.34 | 4.49 | 0.570 | +1.26 | 5.09 | 2.90 | 2.90 / 2.90 |

Every decade from 10³ to 10¹⁷ GeV is in the log. R rises slowly as the couplings fall; max W = 5.18.

**Recorded quantities** (not decisive).
- With the generous bound |a| = 1, R stays at most 5.68. With couplings at μ = 10m, at most 5.17. At α = 0 (minimal
  coupling), at most 4.002.
- The bidoublet's electric charge alone (U(1), e ≈ 0.32) gives R ≈ 5.6–5.7, below m_R.
- Growth exponents over √s ∈ [10², 10³]:
  - h h̄ → VV grows like E⁶ at every dipole value tried (α = 0 and α*), in every representation;
  - the single-boson process hh(s) grows like E⁸ at both.
- Scaling (from the fixed-g table, I2, not pre-registered).
  - Across g ∈ [0.3, 1.3] the scan gives E_U ≈ C m g^{−1/3}.
  - At g = 1, C ≈ 4.0 for U(1), 4.3 for the SU(2) fundamental, 4.1 for the SU(3) fundamental and 3.7 for the 6 of
    SU(4).
  - The effective exponent between g = 0.3 and 1 is 0.31.
  - [I, extrapolated] A decade would need g ≲ 0.05–0.08, about an order of magnitude below the PS couplings.

**Post-hoc diagnostic** (not pre-registered; question written in `fps_posthoc_pr_dipole.py` before it ran; log
`posthoc/fps_posthoc_run1_output.txt`).
- (a) The hh(s) growth drops from E⁸ to E⁶ at exactly one dipole strength, α_PR = +1.000. The γγ growth stays E⁶ there
  (computed for U(1)).
  - This is Porrati–Rahman's mechanism: the dipole removes the e/m⁴ operators and leaves e/m³ [L-PR1, L-PR2].
  - The magnitude match is a non-trivial check of the engine's dipole vertex (referee item 18(d)).
    - PR1's dipole is ieαF^{μν}h*_{μρ}h^ρ_ν + c.c.; because of the "+ c.c.", their α = ½ is PR2's α = 1.
    - PR2's normalisation, with no c.c., is this protocol's, and in it α_PR = 1.000.
    - The sign depends on conventions.
  - The referee reproduced α_PR = +1.00 independently.
  - It is colour-independent, because the current is colour-stripped.
- (b) At α_PR, the smaller of the two unitarity scales is 4.85 m for the bidoublet at m_R and 3.68 m for the triplet at
  1 TeV. The window does not open there either.

**Reading.**
- Two dipoles differ: the one best for h h̄ → VV (α* ≈ 1.25–1.41), and the one that removes the current's E⁸ growth
  (α_PR = 1).
  - Each process bounds the cutoff from above, so the theory's cutoff lies below the smaller of the two. Using
    h h̄ → VV alone, as frozen, is therefore generous.
  - The referee's estimate S2: for the bidoublet at m_R, the maximum over α of the smaller of the two scales is 5.04 m,
    at α ≈ 1.15.
- No choice in the class P-FP brings the cutoff within reach of 10 m. In the class tested, the PS-charged massive spin
  two is strongly coupled within a factor of about 5 of its own mass: like a hadron, not like an elementary particle
  with an effective field theory above it.

## 4. The literature, and what extends to the non-abelian PS case

**What the abelian literature says** (protocol §0.3; full texts through ar5iv summaries). The frozen §0.3 wording is
kept as frozen, and the corrections below follow the referee's check of the sources (referee item 18).
- **Porrati–Rahman** [L-PR1, L-PR2]. For an FP field of charge e ≪ 1 coupled to an abelian vector, no local Lagrangian
  without further massive states has a cutoff above Λ ≈ C m e^{−1/3}, with C = O(1).
  - Minimal coupling gives m e^{−1/4}.
  - The dipole term removes the e/m⁴ operators. It leaves O(e) dimension-7 operators with coefficient of order e/m³.
  - That these cannot be removed is shown in PR2's main text, at its Eqs. (23)–(25): they are not proportional to any
    equation of motion. PR2's App. A is a different statement, the cohomological argument for the O(e²) dimension-11
    operator of the minimal theory. The frozen protocol's "(their App. A)" points to the wrong place.
  - PR2 put e ≈ 0.3 "at the limit of the range of validity" of their bound (the protocol's "at the edge" is a
    paraphrase).
  - They also note that known UV-complete examples have lower cutoffs.
- Deser–Waldron [L-DW]: the correct DoF count needs g = ½; propagation is acausal for every g (characteristics
  degenerate at eB = 2m²/3); no spin-2 theory is tree unitary; and no DoF-preserving coupling exists on gravitating
  electromagnetic backgrounds.
- Argyres–Nappi [L-AN], through Porrati–Rahman–Sagnotti [L-PRS]: the open bosonic string's first massive level is a
  charged spin two with g = 2, five DoF and causal propagation in weak constant backgrounds, at the price of infinitely
  many non-minimal couplings and d = 26. Its mass is the string scale, mass² = 1/α′, which is also the cutoff.
- Velo–Zwanziger [L-VZ] is taken through these three.

**What extends to the non-abelian case.**
- *Computed here (W2, W3).* The tree amplitudes of an FP field coupled to a gauge group, with the dipole term and the
  Yang–Mills self-coupling.
  - The colour-ordered amplitudes A₁ (T^aT^b) and A₂ (T^bT^a) do not depend on the representation, so the method
    applies to any R by construction.
  - The numbers were computed for U(1), the SU(2) and SU(3) fundamentals and the 6 of SU(4).
  - A₁ and A₂ are separately gauge invariant (W2(c)), and the abelian amplitude is their sum.
  - The unitarity bound is taken in the worst irreducible colour channel of R ⊗ R̄ (W2(f)).
  - The referee reproduced the SU(2) case with a full colour matrix and an SVD. The SU(3) and SU(4) cases rest on W2(f).
- *Argued from the abelian derivation* [I]. PR's obstruction at O(e) comes from the commutator [D_μ, D_ν] = −ieF_μν.
  With a non-abelian group it is −igF^a_μνT^a, and every O(g) step of their Stückelberg analysis is linear in that
  commutator. So the dimension-7 operator survives with coefficient gT^a/m³, and the parametric bound reads
  Λ ≲ m (g × group factor)^{−1/3} at O(g).
- *Constant backgrounds* [I]. A covariantly constant non-abelian field strength can be gauge-rotated into a Cartan
  subalgebra. The multiplet then splits into abelian components with charges g⟨w, f⟩ for the weights w. So the
  external-field analyses of VZ, DW and AN apply weight by weight.

**What does not extend, or is not covered.**
- PR's O(e²) analysis: the counter-terms and the structures with f^{abc}.
- Non-constant non-abelian backgrounds. There is no analogue of AN's constant-field Lagrangian, and strings with
  non-abelian Chan–Paton factors in non-abelian backgrounds are not treated ([L-PRS] does not discuss them).
- AN's realisation needs the open bosonic string (d = 26, with a tachyon). The superstring and type 0 versions are not
  done [L-PRS].
  - As a cross-reference, not a grade of these towers: the record grades moduli-free string vacua with the strict-K2
    content OPEN but EMPTY (FD §9.2 row 2).
- Loops, and the running of g induced by the spin-two multiplet itself.
- Confinement is irrelevant for masses far above Λ_QCD.

## 5. Reading, and what it means for the record

- **The sub-door is CLOSED** (pre-registered rule: SOLDERING-LOST).
  - Giving σ a Fierz–Pauli kinetic term removes the redundancy that the soldering's own selection of PS × D relied on.
  - The resulting theory has no Lorentz-invariant vacuum in which σ solders. Where σ₀ is invertible, no internal gauge
    symmetry survives.
- **What it carried is MODEL-BUILDING.**
  - The PS-charged spin-two 10-plet, with PS broken by declared fields, has no decade between its mass and its tree
    unitarity scale: 5.18 m at best.
  - This is FD §8.4's towers row: "a charged massive spin two has an intrinsic cutoff near its mass … so it comes with
    a tower". The test computed that row's premise for the PS charges, which had only been quoted from the abelian
    literature. It did not compute the towers.
  - The healthy towers the record knows are declared: a Riemannian metric on N (Test KS, H11†), or strings. As a
    cross-reference, the record grades moduli-free string vacua with the strict-K2 content OPEN but EMPTY (FD §9.2
    row 2).
- **The physical signature asked about** (massive colour-triplet and electroweak-bidoublet spin-two partners of the
  graviton) therefore does not arise, in the constructions tested, as an elementary weakly coupled state with a window.
  - After SOLDERING-LOST it is not bundle-only: any PS or SO(10) model with such a 10-plet shares it.
  - No allowed mass range is stated, since the grade is not WINDOW.
  - In the known completions (open strings [L-AN]; Kaluza–Klein towers [L-G]) such states come with a tower and sit at
    or near their own cutoff.
- **Door H7 after this test** [I].
  - Its sub-doors stand as follows:
    - PS on the observed graviton's fibre: CLOSED, given H7 (unchanged);
    - massive towers: MODEL-BUILDING (unchanged; its premise now computed for the PS charges);
    - σ's FP branch: CLOSED (this test);
    - higher-derivative and non-local PS-charged spin two: UNTESTED (unchanged).
  - So H7 stays UNTESTED, and BP's door counts do not change: closed 15, MODEL-BUILDING 9, OPEN-GENERIC 4, UNTESTED 4.
    The untested four are H4, H7, H10 and H17.
  - What it loses is its one untested bundle-specific sub-door.
- **Record wording** (referee item 21). Applied on 29 Oct at the author's request, as dated "29 Oct (Test FPS)" notes,
  and uncommitted.
  - Places: FD §8.4 (the σ row, the towers row, and the line on H7); BP §2.2 (the soldering bullet and a new 29 Oct
    note), §3.1 (the H7 row), §3.2 (item 3) and §9.3 (the H7 item).
  - The wording as proposed: 
  - FD §8.4, σ row: "PS-charged spin two from the soldering's σ: **CLOSED (tested; Part V exact)** (Test FPS, 29 Oct)."
    - "For constant classical vevs and the positive internal metric δ_AB (condensate vacua not covered), the FP branch
      has no Lorentz-invariant soldered vacuum."
    - "An invertible σ₀ leaves no internal generator unbroken (at most an so(3) locked to spatial rotations survives),
      and the Lorentz-invariant vacua have rank ≤ 1."
    - "Its content, a 10-plet of massive spin two with fixed PS charges and PS broken by declared fields, has no window
      at tree level in the class tested (FP plus minimal coupling plus one optimised dipole per gauge factor). Tree
      unitarity of h h̄ → VV fails at √s ≤ 5.2 m, for 1 TeV ≤ m ≤ 10¹⁷ GeV."
    - "It joins the towers row (MODEL-BUILDING)."
  - BP §9.3, the H7 item, now "H7, massive or higher-derivative PS-charged spin two". Proposed: "H7: higher-derivative
    and non-local PS-charged spin two, UNTESTED. Massive: σ's FP branch CLOSED (Test FPS); towers MODEL-BUILDING
    (FD §8.4)."
  - BP §2.2's 28 Oct note, the clause "σ's charged spin two is this door, UNTESTED". Proposed: "σ's charged spin two:
    CLOSED (Test FPS)".
    - BP §2.2's older bullet "In the soldering, a kinetic term for σ describes charged spin-two fields and fails (SOL
      §4) [R]" can then cite Test FPS.
- **Rails kept.**
  - This is about the constructions tested, not about nature, and it states nothing about the author's beliefs.
  - Strict K2 is kept. The spin-two bosons are K2-admissible (c = +1, W0), so K2 played no role in the grade.

## 6. Limits

- **The class P-FP:** FP plus minimal coupling plus the dipole term, optimised.
  - Not included: the parity-odd dipole h†_{μλ}F̃^{μν}h_ν^λ, quadrupoles, h†hFF contact terms, and couplings to the
    PS-breaking fields.
  - PR state that such operators cannot raise the cutoff parametrically. They could change the O(1) constant, which
    this test computes only in its class.
  - A window would need F smaller by about (10/5.18)⁶ ≈ 50 at fixed energy (referee).
- **E_U is a tree-level 2 → 2 unitarity scale.** It bounds the cutoff from above (P-CUT); the true strong-coupling scale
  is usually lower.
- **The real 6.** Above m_R the (6,1,1) is a real 6 of SU(4), treated here as a complex 6.
  - A real field's initial state is two identical bosons, so every partial wave carries an extra 1/√2.
  - The referee's estimate S1 puts R for the (6,1,1) above m_R at 4.59–4.68 instead of 4.40–4.49, about +4 %. Max W is
    unchanged.
  - Below m_R the complex treatment is exact.
- Each component is bounded by its strongest gauge factor alone. Adding the other factors (U(1)_Y, SU(2)_R) can only
  lower E_U, so this is generous.
- The dipole that maximises E_U need not be DW's DoF-preserving value g = ½. Imposing DoF preservation can only lower the
  window, so the scan is again generous.
- **Gravity** enters only through the scales Λ₃ and Λ₅, which are [L, memory], not sourced here.
  - Λ₃, the more generous, is the one used, and it binds only at 10¹⁷ GeV.
  - With Λ₅, gravity would bind from about 10¹⁵ GeV (Λ₅/m = 4.76 < R = 5.15).
  - Neither changes the grade.

## 7. Files

| file | content |
|---|---|
| `fps_common.py` | start-up: prefix check, environment, numbered logs |
| `fps_vacuum.py` | Part V, exact (Fraction) |
| `fps_engine.py` | polarisations; FP, Proca and scalar vertices with brute-force cross-checks; amplitudes; partial waves; colour channels; couplings |
| `fps_run.py` | every card, then the decision |
| `dev/fps_dev_run1_output.txt`, `.json` | development run of the control cards W1–W2 only, before run 1 |
| `out/fps_run_run1_output.txt`, `.json` | run 1 of record |
| `fps_posthoc_pr_dipole.py`, `posthoc/fps_posthoc_run1_output.txt` | the post-hoc dipole diagnostic of §3 (not pre-registered) |

## 8. Referee and dispositions

An independent referee read the protocol and the code before this NOTE's readings. The report is `referee.txt`, and its
own scripts and outputs are in `referee_checks/`.
- The referee recomputed with its own code:
  - the prefix hash;
  - every Part V card, in exact arithmetic;
  - the engine's F at 36 points, to every printed digit;
  - five values of E_U, including the decisive max W (5.1799 against run 1's 5.1801);
  - the couplings, and the post-hoc α_PR.
- **MUST-FIX 0, SHOULD-FIX 4, MINOR 19. All accepted.** The verdict is unchanged.
- The protocol's frozen text is not edited. Corrections to the appended results block go in a dated referee addendum
  below it.
- The dispositions were applied while the referee was finishing.
  - Its report records the 13:06 snapshot, with part of them applied and no new error found in the added text.
  - The remaining dispositions follow the report's own fixes and were checked against it afterwards. They were not
    re-refereed.

| item | grade | disposition |
|---|---|---|
| 18 (literature pointers and quotations) | SHOULD | accepted. In §4: PR2's dimension-7 non-removability is in its main text (Eqs. 23–25), not App. A; "at the edge" is a paraphrase of PR2's "at the limit of the range of validity". In §3: the "+ c.c." remark that makes PR1's α = ½ equal PR2's α = 1 = α_PR. The frozen §0.3 is kept as frozen |
| 19 ("bundle-only") | SHOULD | accepted: §0 and §5 now say the signature is the one the request asked about, and that after SOLDERING-LOST it is generic to any PS or SO(10) model with such a 10-plet (protocol §5) |
| 20 ("the one consistent example") | SHOULD | accepted: "known completions (open strings; Kaluza–Klein towers)", in §0 and §5 |
| 21 (scope of the proposed record wording) | SHOULD | accepted: §5 rewritten. It adds constant classical vevs and δ_AB (condensates not covered); tree level, the class P-FP, PS broken by declared fields; "leaves no internal generator unbroken"; "CLOSED (tested; Part V exact)"; and both BP lines to change, §9.3 and §2.2's 28 Oct clause. The door counts are unchanged, as the referee confirms |
| 1 (I1 is a procedural deviation) | MINOR | accepted: relabelled D1 in the RESULTS addendum, "deviation of procedure, no effect". The referee's independent 601-α scan gives the same α* and E_U to 3 × 10⁻⁵ |
| 2 (α* range) | MINOR | accepted: "+1.25 to +1.41 on the 32 decisive rows; 1.156–1.476 over all 68 solutions" (addendum) |
| 3 (console capture deleted) | MINOR | accepted. The deleted capture was the full `2>&1` stream, and `diff` found it byte-identical to the log, so stderr was empty. Future runs keep the capture (addendum) |
| 4 (not-pre-registered numbers) | MINOR | accepted: the C and g^{−1/3} statements are tagged as from the I2 table, in §0, §3 and the addendum |
| 5 (4.00) | MINOR | accepted: 4.002 |
| 6 (development disclosure) | MINOR | accepted, with an added disclosure in the addendum. Before run 1, one timing call evaluated `amp_annihilation` and `amp_hh_s` at √s = 3.1 and 7.3 and printed only the time per call; no partial wave, F or E_U was computed. "Consistent with the file times; not otherwise verifiable" |
| 7 (residual algebra in general) | MINOR | accepted: the compactness sentence is added to §2's V3(b) row |
| 8 (rank 0) | MINOR | accepted: addendum, "rank 1; rank 0 leaves SO(10) unbroken" |
| 9 (what V0 and V1 are) | MINOR | accepted: §2, "What the cards are", with the referee's robustness checks |
| 10 (real 6) | MINOR | accepted: §6 quotes the size (+4 %, max W unchanged) |
| 11 (parity-odd dipole) | MINOR | accepted: named in §6 among the operators outside P-FP |
| 12 (gravity scales) | MINOR | accepted: §6 keeps the [L, memory] tag, says Λ₃ is used as the generous bound, and gives Λ₅'s effect |
| 13 ("arbitrary R", "channel by channel") | MINOR | accepted: §0 and §4 now say "any R by construction; computed for U(1), SU(2)□, SU(3)□, the 6 of SU(4)" |
| 14 (extrapolated g) | MINOR | accepted: g ≲ 0.05–0.08 |
| 15 (post-hoc wording) | MINOR | accepted: "(computed for U(1))"; "removes the current's E⁸ growth" (§3, addendum) |
| 16 (table header) | MINOR | accepted |
| 17 (post-hoc comment) | MINOR | accepted, not applied. The script is not edited, because its hash is recorded. The code minimises the fitted exponent on a fine α grid, as the referee says |
| 22 ("now computed for the PS charges") | MINOR | accepted: "its premise now computed for the PS charges" |
| 23 (bundle-specific sub-door; FD §9.2) | MINOR | accepted: "its one untested bundle-specific sub-door"; FD §9.2 row 2 is cited as a cross-reference |

Not checked by the referee, as it reports: SU(3) and SU(4)₆ independently (it relied on W2(f) and its SU(2)
reproduction); AN's g = 2 in a primary source; CGZ's full text; the record's own m_R. Not checked by anyone: loops,
condensates, and non-constant non-abelian backgrounds, all outside the test.
