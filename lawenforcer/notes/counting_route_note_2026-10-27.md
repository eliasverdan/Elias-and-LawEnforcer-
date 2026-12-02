# The counting route: discrete Standard Model facts the bundle's global data could fix, and Test B7.1 set up (27 October 2026)

*The author's request (27 Oct): "Scope the counting-target route: list the discrete SM facts the bundle's global data
could fix, check the record for each, and set up GBM B7.1 (the gauged D-parity / Pin anomaly on one 16 and its N_gen
consequence) as the first test."*
- *Exploratory scoping, unrefereed. Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md. Committed 766e264
  (27 Oct).*
- *Tags: [R] record, [L] literature, [I] inference.*
- *Aliases: GBM = `../gauge_bundle_mechanisms_2026-10-14/` (NOTE.md, `working/B_holding.txt`, `working/B_checks*`);
  BP = `../dynamics_blueprint_2026-10/NOTE.md`; BPN = `../bundle_predictions_2026-10/NOTE.md`;
  VBL = `../vacuum_bit_loop_2026-10/CLOSED.md`; FD = `../framework_design_2026-10-26/NOTE.md`.*

## 0. Short answer

- **The idea.** The record's pattern (BP §4) is that what bears on the dynamics is global, discrete,
  signature-specific or at a boundary, and that topology projects but never selects. Selection has failed repeatedly.
  Counting is what topology and anomalies naturally do, so the target changes from "select the vacuum" to "fix a
  discrete fact".
- **The inventory (§1).**
  - Of eleven discrete Standard Model facts, seven are already fixed kinematically, or forced under strict K2.
  - Three are declared: θ̄, the vacuum orbit, and the number of light Higgs doublets.
  - One is genuinely open with a topological handle: **N_gen = 3**.
- **An arithmetic obstruction, before any computation (§2)** [I, simple but unrefereed]. Fermion anomalies add over
  families: N_gen identical 16s give the anomaly N_gen·a. If the anomaly group's torsion is 2-primary (ℤ_{2^k}, as for
  Pin and ℤ₂-type structures), then 3 is a unit mod 2^k, so the anomaly vanishes at N_gen = 3 if and only if it
  vanishes at N_gen = 1.
  - **So a 2-primary anomaly can never single out three generations.** It can only be silent, or demand N_gen even
    (which conflicts with 3), or demand extra content.
  - Deriving "3" needs either 3-torsion (a ℤ₃-type structure, which the fibre lacks: design report Fact 3) or
    family-non-universal anomaly cancellation (the 3-3-1 mechanism, N_gen ≡ 0 mod N_c). Identical 16s exclude the
    latter.
  - The record's own Spin-ℤ₄ check already shows the pattern: 16·N_gen mod 16 = 0, no constraint (GBM B_checks (2)).
- **So Test B7.1 is a consistency or falsification test, not a derivation (§3).** Its question is whether the exact
  gauged parity that m_R = 4.52 × 10¹³ GeV needs (GBM B7.1: quantum gravity forces exact P to be gauged) is
  anomaly-free for an odd number of 16s.
  - If it is, the record's one scale prediction stands, consistent.
  - If an anomaly demands even N_gen, exact gauged parity (and with it the m_R prediction) is in conflict with three
    generations, unless strict-K2-admissible extra content or a TQFT sector cancels it.
  - Either outcome is a real result. Neither derives 3.
- **Literature status.** Wan–Wang 1910.14668 (JHEP 07 (2020) 062) computes the bordism and anomalies for the
  spin-Pati–Salam structure Spin × [SU(4) × (SU(2)×SU(2))/ℤ_q′]/ℤ₂^F, but not, from its abstract, with the ℤ₂
  left–right parity or a Pin structure. Wan–Wang–Zheng 1912.13504 treats Pin± and EPin in general, not Pati–Salam
  [L, abstracts]. So B7.1's group is probably not tabulated, and needs a computation (§3.3).

## 1. Discrete Standard Model facts, against the record

| # | discrete fact | could global data fix it? | record status |
|---|---|---|---|
| 1 | gauge group type, charge quantisation, hypercharges | yes (kinematic) | **fixed**: PS type, `prop:sixteen`, `prop:hypercharge` [R] |
| 2 | one 16 per family, including ν_R | yes (kinematic) | **fixed**: a half-spin module of Cl(6,4) [R] |
| 3 | the global form of the gauge group | yes | **fixed for the fermions**: G_F = (Spin(1,3) × G_PS)/⟨(−1, c)⟩, `prop:spinps`; for every state, declared under strict K2 [R] |
| 4 | spacetime dimension 4 | partly | **characterised, not derived**: the trace-reversal involution exists only for n = 4 (the volume principle, COS §10.1; the BS E-series addendum) [R] |
| 5 | **number of generations = 3** | **the prize** | **open**. Closed routes: no ℤ₃ in the fibre (design report Fact 3); the monolith's ℤ₃ variants (VBL item 3); the imposter generation (mirror only, G13); H8 towers (an index between towers, met for every N_f: OPEN-GENERIC); the Spin-ℤ₄ anomaly (no constraint, GBM B_checks (2)). **Unrun: B7.1** |
| 6 | neutrinos are Majorana | yes, under strict K2 | **forced, given an admitted Majorana mass** (KO-6 / Majorana–Weyl theorem; seesaw-generic) (BPN §1) [R] |
| 7 | no proton decay | partly | **reading N's exact B** (shared with the spectral PS model); no gauge-mediated decay is generic to PS (BPN §1) [R] |
| 8 | θ_QCD ≈ 0 | possibly, via exact gauged parity | **not solved**: "θ̄ = O(1), so strong CP is not solved" (BPN §1) [R]. Gauged P removes θ at tree level, but Yukawa and vev phases regenerate θ̄ (generic LR) [I] |
| 9 | number of light Higgs doublets (1) | no | **declared**: the bidoublet gives two; one light up-type doublet is J3's declared half (SPEC J3) [R] |
| 10 | the vacuum orbit (D5) | tried exhaustively | **declared** (the vacuum bit; FD §9.6 for the latest attempt) [R] |
| 11 | no stable dark-matter candidate from parity | yes, under strict K2 | **forced**: no R-odd states, so dark matter is declared (COS §4) [R] |

Reading [I]:
- The kinematics already fix most discrete facts: rows 1–4, 6, 7 and 11.
- What is left is declared (rows 8–10) or is N_gen (row 5).
- Row 8 has a weak handle through B7.1, since gauged parity is the setting in which θ̄ is computed. It is generic to
  exact-P left–right models.
- So the counting route has exactly one target with a topological handle, N_gen, and §2 limits what an anomaly can say
  about it.

## 2. The arithmetic obstruction [I]

- **Additivity.** For N_gen identical 16s (identical gauge and Pin action), the anomaly theory is the N_gen-fold product
  of one family's. Its class in the anomaly group A (the torsion of Ω₅ of the symmetry structure, plus the free part
  for perturbative anomalies) is N_gen·a.
  - The perturbative part vanishes per family: PS with one 16 is free of perturbative anomalies. So only torsion
    matters.
- **2-primary torsion.** Suppose A ≅ ⊕ ℤ_{2^{k_i}}. For any element a, 3a = 0 if and only if a = 0, because 3 is
  invertible mod 2^k.
  - So "anomalous at N_gen = 1, free at N_gen = 3" is impossible.
  - The possible outcomes are only:
    - (i) a = 0: silent;
    - (ii) a ≠ 0 with 2a = 0, etc.: N_gen must be ≡ 0 mod ord(a), so even, which conflicts with N_gen = 3;
    - (iii) cancellation needs extra content: strict-K2-admissible fermions (odd quadrality), or a gapped TQFT sector.
- **Where 3-torsion could come from.** It needs a ℤ₃ (or ℤ₉) in the symmetry structure. The fibre has none (Fact 3).
  - W_B = exp(4πiY) is a ℤ₃ element, but it lies inside U(1)_Y ⊂ G_PS. Its anomalies are U(1)_Y's, which cancel per
    family [I].
  - So 3-torsion would need new structure beyond 𝒦: a declared input.
- **Family non-universality** (the 3-3-1 mechanism): N_gen ≡ 0 mod N_c when one family transforms differently from the
  others. The bundle's families are identical half-spin modules, so the mechanism is unavailable without new
  structure [I].
- **To be checked in B7.1:** whether the relevant Ω₅ has odd torsion at all. For Pin± × (G_PS ⋊ ℤ₂)-type structures in
  degree 5, 2-primary torsion is expected, but it must be confirmed (§3.3, step 3).

## 3. Test B7.1 set up (not frozen, not run)

### 3.1 The question

- Does gauging the fibre parity P (= LR parity, extended by CRT to D = C₄ ∘ LR), together with the spin-PS gluing, give
  a global anomaly for N_gen copies of the 16?
- Outcomes, to be pre-registered:
  - **B7.1-OK**: silent for every N_gen. Exact gauged parity is consistent, and the m_R prediction is protected from
    Planck-suppressed P violation. Generic: any exact-P LR model gets the same.
  - **B7.1-EVEN**: anomalous for odd N_gen. Exact gauged parity conflicts with three generations unless (iii) applies.
    That is a falsifier for the record's m_R route, and the first bundle-sensitive constraint, though not a derivation.
  - **B7.1-EXTRA**: cancellation needs specific extra content. Check it against strict K2 and the record's menu.
  - **B7.1-ODD**: 3-torsion found, contradicting §2's expectation. Investigate.

### 3.2 Inputs from the record

- **The parity on the fibre** acts as LR parity (`prop:parity`). It is the fibre's geometric reflection, not a label
  (GBM B7.1 (i)).
- **The Pin type.** With r the reflection and J ∈ SU(4) real with J² = −1, (rJ)² = r²·c. So Pin⁺ and Pin⁻ are
  interchangeable once (−1)^F = c is gauged (GBM B_checks (3)). Step 1 records which one the Cl(7,7) real structure
  gives.
- **CRT's internal action** is C₄ (complex conjugation on SU(4)), so D = C₄ ∘ LR is gauged even on orientable manifolds
  (GBM B7.1 (ii)). The internal group becomes G_PS ⋊ ℤ₂^D.
- **The gluing:** (−1) ∈ Spin identified with c = exp(3πi(B − L)) (`prop:spinps`).
- **Fermions per family:** the left-handed Weyl 16 = (4,2,1) ⊕ (4̄,1,2). P exchanges the (4,2,1) with the conjugate
  of the (4̄,1,2) (LR parity together with charge conjugation).

### 3.3 Steps

1. **Fix the symmetry structure** (hours). Write the full group H = [Pin^± × (G_PS ⋊ ℤ₂^D)]/~, with the identifications
   from the gluing and from (rJ)² = r²c. Record which Pin type, and how the ℤ₂^D acts on the 16's representation.
   - Check against the record's Cl(7,7) real structure.
   - Check the reduction to Wan–Wang's Spin × [SU(4) × SU(2)²/ℤ_q′]/ℤ₂^F when the ℤ₂ is dropped.
2. **Literature pass** (a day). Read Wan–Wang 1910.14668 in full for the PS case and any parity extension.
   - Also: Wan–Wang–Zheng 1912.13504 (Pin±, EPin); García-Etxebarria–Montero 1808.00009 (Dai–Freed, Spin-ℤ₄, the
     SM); Debray et al. on bordism for gauged discrete symmetries; Witten, "Fermion path integrals and topological
     phases" (Pin⁺ and ℤ₁₆).
   - Look for a tabulated Ω₅ (or Ω₄ of the boundary theory) for H, or for a subgroup that captures it, such as
     Pin⁺ × ℤ₂ acting on a 16.
3. **Compute, if not tabulated** (1–3 days).
   - Either an Adams spectral sequence for H at the prime 2, plus a check for odd torsion (§2);
   - or, more cheaply, η-invariants of the 16's Dirac operator on generating manifolds: RP⁵-type Pin manifolds,
     mapping tori with ℤ₂^D twists, and lens-space bundles with flat PS connections.
   - The anomaly is a = exp(2πi η) summed over one family. Evaluate it on each generator; N_gen·a then follows.
4. **Interpret.** Classify as OK / EVEN / EXTRA / ODD. Under EVEN or EXTRA, list the strict-K2-admissible ways out:
   - odd-quadrality fermions;
   - a TQFT sector;
   - the symmetric mass generation channel of GBM B3.

   Then say what each would do to m_R.
- **Cost and prior.**
  - About 2–5 days in total.
  - Prior for EVEN or EXTRA: low. Pin⁺ classes in 4D are known to vanish for SM-like content (GBM B7.1 [L]), and the
    record's Spin-ℤ₄ check was silent.
  - Prior for anything that derives 3: essentially zero, by §2.

### 3.4 Screens

- **S4 genericity.** The structure H is the bundle's: the fibre reflection, the CRT link, the gluing. But a generic
  exact-P LR-PS model with the same global form has the same H. So OK or EVEN is shared with that class: "weakly
  bundle-specific", as GBM says.
- **Axiom 5 (the input count).** OK lowers no inputs. EVEN would remove an option rather than derive a number.

## 4. What else the counting route could target, if B7.1 is silent [I]

- **N_gen through 3-torsion or family non-universality** needs new structure (§2). So the counting route on N_gen
  alone ends at B7.1, unless the author wants to declare a ℤ₃-type structure, which is model building.
- **θ̄** through gauged parity plus the record's Yukawa menu: a check of whether the bundle's menu forces Hermitian
  quark mass matrices (θ̄ = 0 at tree level). The record says θ̄ = O(1), but that was not examined in the gauged-P
  setting. Low prior; generic to exact-P LR models (the Babu–Mohapatra class [L]).
- **Spacetime dimension 4** is already characterised (row 4), and turning "characterised" into "derived" is the λ line,
  which is closed (`lambda-line-closed`).

## 5. B7.1 steps 1–2: the symmetry structure and the literature pass (27 Oct, second request)

*The author's request: "Run B7.1 steps 1 and 2: fix the symmetry structure H (Pin type, the ℤ₂^D action, the gluing)
from the record, and do the literature pass for a tabulated Ω₅, then report before any computation." Nothing computed.
Literature tagged [L, abstract] or [L, text] according to what was read.*

### 5.1 Step 1: H from the record

- **The parity on the internal module** (RS `prop:parity` and its proof, submission draft l.867–890) [R]:
  - P = diag(1, −1, −1, −1) acts on V by h ↦ PhP. It is the identity on V₊ and has determinant −1 on V₋ (it reverses
    the three shifts).
  - Its lift to the Cl(6,4) module is, up to a phase, the product of the three shift gamma matrices.
  - The lift exchanges the γ_F = ±1 halves, commutes with su(4), and exchanges su(2)_L and su(2)_R. It maps (4,2,1) to
    (4,1,2).
  - Time reversal acts on V as P does.
- **The Pin type** [R: GBM `working/B_checks_run1_output.txt` (3)].
  - The lift's square is fixed only up to the phase and the Clifford sign convention. With J ∈ SU(4) real and
    J² = −1, (rJ)² = r²·c.
  - So once (−1)^F = c is gauged, Pin⁺ and Pin⁻ give the same structure: one H, written with Pin⁺ below.
- **The gluing** [R: `prop:spinps`]: (−1) ∈ Spin is identified with c ∈ G_PS, where c = [(−1₄,1,1)] = [(1,−1_L,−1_R)]
  and G_PS = (SU(4) × SU(2)_L × SU(2)_R)/⟨(−1,−1,−1)⟩.
- **Two candidate structures** [I]. Step 3 must state which one it computes.
  - **H_min** = [Pin⁺ × (G_PS ⋊ ℤ₂^{LR})]/⟨(−1, c)⟩.
    - The ℤ₂^{LR} holonomy equals the orientation character w₁: reflections act internally as the LR swap.
    - On orientable manifolds it reduces to Spin ×_{ℤ₂} G_PS.
    - In Euclidean signature, CRT is part of the Pin structure.
  - **H_D**: H_min plus an independent internal ℤ₂^D = C₄ ∘ LR on orientable manifolds. This is the case GBM B7.1 (ii)
    argues for when both CRT and P are gauged, with the internal group G_PS ⋊ ℤ₂^D. It matches the soldering's PS × D.
- **The fermion content per family**, as the Euclidean reflection sees it: Ψ_L ∈ (4,2,1), Ψ_R ∈ (4,1,2). The left-handed
  (4̄,1,2) of the 16 is the conjugate of a right-handed (4,1,2). The reflection swaps Ψ_L and Ψ_R, with SU(2)_L ↔ SU(2)_R.
  SU(4) acts vector-like.
- **Reduction check** [L, abstract; I].
  - Dropping the reflections gives Spin × [SU(4) × SU(2)²/ℤ_{q′}]/ℤ₂^F with q′ = 2, which is Wan–Wang's Pati–Salam
    structure.
  - Its global anomalies are the two SU(2) Witten anomalies (Davighi–Gripaios–Lohitsiri, below).
  - One 16 has four SU(2)_L doublets in the (4,2,1), and four SU(2)_R doublets in the (4,1,2). Both counts are even,
    so the orientable part is anomaly-free for any N_gen.
  - **So any B7.1 anomaly lives entirely in the reflection (Pin) part.**

### 5.2 Step 2: the literature pass

| reference | what it covers | B7.1's H? |
|---|---|---|
| Davighi, Gripaios, Lohitsiri, "Global anomalies in the Standard Model(s) and Beyond", arXiv:1910.11277, JHEP 07 (2020) 232 [L, search summary] | spin bordism for Pati–Salam: the global anomalies are the two SU(2) Witten anomalies | **No.** They state that the left–right variants PS × ℤ₂ and PS ⋊ ℤ₂ complicate the computation and are beyond their fibration methods |
| Wan, Wang, arXiv:1910.14668, JHEP 07 (2020) 062 [L, abstract] | bordism and anomalies for the SM, GUTs and BSM, including Spin × [SU(4)×SU(2)²/ℤ_{q′}]/ℤ₂^F | **No** parity or Pin structure in the abstract |
| Wan, Wang, Zheng, arXiv:1912.13504 [L, abstract] | Pin±, EPin, Lorentz-symmetry extensions, by the Adams spectral sequence (d ≤ 5) | general machinery; **no** Pati–Salam |
| García-Etxebarria, Montero, "Dai–Freed anomalies in particle physics", arXiv:1808.00009 [L, text §1, §4.1–4.2] | Spin-ℤ₄: 16 Weyl fermions per generation; **baryon (proton) triality: a mod-9 anomaly, "3 per generation", cancelling only for N_gen a multiple of 3** (for generation-independent charges, MSSM content) | not B7.1, but see §5.3 |
| Tachikawa, Yonekura (cited via GEM) [L, secondary] | Pin⁺ / ℤ₁₆ and 16 per generation (time reversal of 4D topological superconductors) | method |
| Hason, Komargodski, Thorngren, "Anomaly matching in the symmetry broken phase: domain walls, CPT and the Smith isomorphism", arXiv:1910.14039, SciPost Phys. 8, 062 (2020) [L, abstract] | the Smith isomorphism reduces a ℤ₂ or reflection anomaly to the anomaly of the theory on the fixed wall | **the method for step 3** |

- **Verdict: not tabulated.** B7.1's group, in either H_min or H_D, is explicitly outside the published Pati–Salam
  bordism computation (DGL), and the general Pin tables do not include Pati–Salam.
- **Step 3's cheapest route is the Smith map.** Reduce the reflection anomaly to the 3D theory on the reflection-fixed
  wall, with symmetry SU(4) × SU(2)_diag (the LR-fixed subgroup) and the induced Spin structure. Then evaluate that
  theory's Ω₄ anomaly per family. This is a computation of one or two days, in place of a full Adams spectral sequence.

### 5.3 A finding that changes §2: a "3" mechanism exists in the literature

- **What GEM show** [L, text]. A ℤ₃ baryon-type discrete symmetry carries a mod-9 Dai–Freed anomaly worth 3 per
  generation, so N_gen ≡ 0 mod 3 is required. This is genuine 3-torsion: it sits outside §2's 2-primary obstruction.
  It needs a ℤ₃ (or ℤ₉) symmetry acting on the families, not a ℤ₃ in the fibre.
- **The record's candidate source: reading N's exact baryon number** [R].
  - DIP A4: "exact baryon number from the global U(1) that unimodularity removes from the gauge group", with "|ΔB| in
    3ℤ only by instantons" (`../../RESULTS_2026-09-28_declared_input_predictions.md` l.38, l.671).
  - That U(1) comes from the NCG algebra (U(A) → SU(A)), not from the fibre. So Fact 3 (no ℤ₃ in the fibre) does not
    exclude it.
- **The logic, and its circularity risk** [I, unchecked].
  - Quantum gravity forbids exact global symmetries, so reading N's U(1)_B must be broken or gauged.
  - U(1)_B is anomalous (mixed SU(2)_L²), so at most a discrete subgroup survives.
  - The element exp(2πiB/3), with quarks at B = 1/3, acts on quarks as e^{2πi/9}: a ℤ₉ whose cube is the colour
    centre.
  - It survives electroweak instantons (ΔB = N_gen per instanton) iff exp(2πi N_gen/3) = 1, i.e. iff N_gen ≡ 0 mod 3.
  - The record's "|ΔB| ∈ 3ℤ" already takes N_gen = 3 as input. So this is a derivation only if something independent
    of N_gen requires that ℤ₉ to be exact. Otherwise it is circular: the surviving subgroup is just whatever N_gen
    allows.
  - The open question is therefore whether reading N (or the spectral Pati–Salam structure it shares) fixes the order
    of the exact baryon remnant independently of N_gen. For example: does the unimodularity U(1)'s normalisation, or
    its embedding in the NCG algebra, make exp(2πiB/3) a required element?
  - If yes, GEM-type anomaly matching gives N_gen ≡ 0 mod 3, which would be the first "3" in the programme. If no, the
    route is circular.
- **Content caveat.** GEM's "3 per generation" is for MSSM content, which strict K2 excludes. Our content (one 16 per
  family, non-SUSY, with the record's Higgs menu) has to be recounted. Pati–Salam also puts quarks and leptons in one
  4, so a baryon-type ℤ₃ is not a PS gauge element: its existence is exactly reading N's extra U(1).

### 5.4 What to do next (the author's choice)

- **(a) B7.1 step 3 as set up:** the Smith-map computation, 1–2 days, for H_min and then H_D. It is a consistency or
  falsification test of exact gauged parity. By §2 it cannot give "3".
- **(b) A new, cheaper first check, Test B9, "baryon remnant".** Before any computation, read the record's reading-N
  derivation (theory.txt C6; DIP §2 D2 and check S1) and the spectral Pati–Salam literature (CCvS, the unimodularity
  condition) to decide one question: is exp(2πiB/3) required to be exact independently of N_gen?
  - If not, the route is circular and closes in hours.
  - If yes, recount GEM's mod-9 anomaly for the strict-K2 content: a short computation from the anomaly polynomial
    and Dai–Freed conditions (GEM §4.1).
  - Prior: low, but this is the only path in the record that could output "N_gen ≡ 0 mod 3".
- My recommendation is (b) first. It is cheaper, and it aims at the number rather than at a consistency check.

## 6. Test B9 ("baryon remnant"): verdict CIRCULAR (27 Oct, third request; reading only, nothing computed)

*The author's request: "Do Test B9 first: decide from the record (reading N's derivation, DIP S1, theory C6) and the
spectral PS literature whether exp(2πiB/3) must be exact independently of N_gen; report before computing."*

**What the record derives** [R: `../declared_predictions_2026-09-28/theory.txt` C6 (l.341–399); DIP l.38, l.451, l.671].
- The exact symmetry is a classical U(1)_F: fermion number, Ad(u) with u = (e^{−ib}1₄, 1, 1) ∈ U(A_F). It is "the U(1)
  that the unimodularity condition removes from the gauge group".
- Its normalisation is fixed by the algebra (F = ±1 on particles and antiparticles).
- In the D5 vacuum, F + (B − L) = 4B on fermions is unbroken, so B is exact in the broken phase, classically.
- C6 (c): the result is "independent of … the number of families". DIP's check S1 holds for N_f = 1, 2, 3 (l.451).
- C6 (b5): F is anomaly-free under SU(4)², gravity and U(1)_F³, but **anomalous under SU(2)_L² and SU(2)_R²**, as in
  the SM.
- C6 (a) already allows quantum gravity to break it (τ_p ~ 10⁴⁴ yr from Planck-suppressed operators).

**The quantum remnant is set by N_gen** [I, short algebra].
- An SU(2)_L instanton has 4·N_gen doublet zero modes with F = +1 (the (4,2,1) of each family), so ΔF = 4N_gen. Likewise
  for SU(2)_R.
- The exact quantum symmetry is therefore U(1)_F → ℤ_{4N_gen}, times gauged B − L.
- Since 4B = F + (B − L):
  - exp(2πiB/3) = exp(2πiF/12)·exp(2πi(B − L)/12);
  - the second factor is a gauge element, so exp(2πiB/3) is exact iff exp(2πiF/12) ∈ ℤ_{4N_gen};
  - that holds iff 12 | 4N_gen, i.e. iff **N_gen ≡ 0 mod 3**.
- The record's "|ΔB| ∈ 3ℤ only by instantons" (DIP A4) is this statement with N_gen = 3 put in.

**Is exactness required independently of N_gen? No.**
- **Nothing in the construction picks out exp(2πiB/3).** The classical symmetry is the whole U(1)_F, for any N_f. Its
  quantum remnant is whatever N_gen allows. No step of C6, S1 or D2 singles out an order-9 element.
- **Quantum gravity does not pick it out either.** A global U(1)_F must be broken or gauged.
  - Gauging the whole U(1)_F is impossible with this content: its SU(2)² anomalies are non-zero for every N_gen ≥ 1.
  - Gauging a discrete subgroup ℤ_n is a choice. Which n is gauged is an input, and nothing in the record or the
    literature fixes it.
  - Breaking by Planck operators (C6 (a)'s own assumption) requires no exact remnant at all.
- **The spectral literature agrees.** Unimodularity is equivalent to anomaly cancellation within NCG, applied per family
  (hep-th/9506115), and NCG reviews list the number of generations as an input (hep-th/9602134) [L, search summaries].
  No source found fixes a discrete remnant of the unimodularity U(1).

**Verdict: CIRCULAR.**
- "exp(2πiB/3) exact" is equivalent to "N_gen ≡ 0 mod 3", and no record or literature datum requires the former
  independently.
- Gauging that ℤ₉ (baryon triality) would be a declared input, which turns García-Etxebarria–Montero's mod-9 anomaly
  into a consistency condition, not a derivation.
- There is one by-product. With N_gen = 3, reading N's exact baryon number is quantum-exactly B mod 3. That makes the
  record's A4 statement precise, and it is consistent.

**Where this leaves the counting route on N_gen** [I].
- B9 is circular. B7.1 cannot give "3" (§2): it is 2-primary, so at most a falsifier.
- The other sources of 3-torsion need structure beyond 𝒦: a ℤ₃ in the fibre, which Fact 3 excludes, or family
  non-universality, which identical 16s exclude.
- **So no route in the record can output N_gen = 3.**
- What remains of the counting route is B7.1 step 3, as a consistency or falsification test of the exact gauged parity
  behind m_R.

## 7. B7.1 step 3: OK (27 Oct, fourth request; frozen, run, unrefereed)

*Protocol and results: `../../RESULTS_2026-10-27_test_b71.md`. Scripts: `../../scripts/b71_{common,run}.py`.*

- **The method changed before freezing, and this is disclosed in the protocol.** The literature already holds the
  needed classification: Wang–You, arXiv:2106.16248, App. D. For the so(10) GUT with time reversal (Pin±, T commuting
  with Spin(10) or acting by an O(10) reflection), TP₅ = ℤ₂, generated by w₂w₃ of the O(10) bundle. The 16 carries no
  ℤ₂ anomaly of the time-reversal-free structure.
- **The argument therefore runs by embedding and restriction**, instead of the Smith map.
  - Explicit Cl(10) checks show the record's H_min and H_D sit inside that structure, with the record's gluing (E1–E7).
    LR is the O(10) reflection Γ₁₀; D = Γ₆Γ₁₀ ∈ Spin(10) acts as C₄ ∘ LR; −1 = c; and the record's own parity lift lies
    in LR's coset.
  - On orientable manifolds the generator restricts to the Spin(10) generator. So the 16's time-reversal anomaly is
    zero for every number of copies.
- **Run 1 was UNDECIDED** on two wrongly pre-registered expected values in E2: an su(2) bracket sign and the su(4)
  Casimir normalisation. **Run 2 (deviation D1) passes everything: B7.1-OK.**
- **What it means.**
  - Exact gauged parity is anomaly-consistent, so m_R = 4.52 × 10¹³ GeV keeps its footing.
  - The result is generic to any so(10)-embeddable LR-PS model.
  - There is no constraint on N_gen. EVEN, EXTRA and ODD are excluded.
- **The counting route on N_gen is now closed.** B9 is circular, B7.1 is silent, and the other 3-torsion sources need
  structure beyond 𝒦.
