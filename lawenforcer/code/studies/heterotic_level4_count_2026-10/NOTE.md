# The higher-level heterotic count under strict K2 (16 October 2026)

*Exploratory, not pre-registered. Commissioned by another session of 16 Oct to run the feasibility count the record
leaves open: `../gauge_bundle_mechanisms_2026-10-14/NOTE.md` §5, row "Higher-level heterotic PS (k ≥ 4)" (prior about
10 %), and `../dynamics_blueprint_2026-10/SPEC.md` K2, "OPEN but EMPTY, K2 status unknown". Strict K2 is the author's
decision of 16 Oct (SPEC §0).*

*Files.*
- Scripts and their `*_run1_output.txt` logs sit next to this note.
- `working/` holds the three literature reports, the referee report (`referee.txt`) and the refereed first draft
  (`NOTE_v1_refereed.md`). That draft's verdict was CLOSED; the referee's finding F13 reversed it (§10).

*Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md, SPEC.md or the blueprint, and nothing is committed.*

Tags:
- **[C]** computed here, exact rational arithmetic; the script and section are named.
- **[A]** short algebra or an argument done here.
- **[R]** from the record; the file and section are cited.
- **[L]** literature, located and read as the `working/LIT_*.txt` report says.
- **[I]** inference. **[S]** speculation.

Aliases: K2N = `../k2_uv_screen_2026-10-11/NOTE.md`; LITC = `../k2_uv_screen_2026-10-11/LIT_C_levels.txt`;
CGB = `../dynamics_options_2026-10-13/working/C_gauge_bundle.txt`; GBM = `../gauge_bundle_mechanisms_2026-10-14/NOTE.md`;
SPEC = `../dynamics_blueprint_2026-10/SPEC.md`; HC = `hl_count.py`; HR = `hl_realisations.py`; LIT_A, LIT_B, LIT_C =
the reports in `working/`. G_PS = (SU(4) × SU(2)_L × SU(2)_R)/⟨(−1,−1,−1)⟩, the record's Pati–Salam group
(restatement `prop:spinps`).

## 0. Short answer

**Verdict: FEASIBLE, narrowly, and only through diagonal breaking.** The count does not close the class. It closes
the record's level-4 route in every construction and all orbifold-point realisations. It leaves one route open on
weights and central charge, which nobody has built.

1. **The level-4 class closes in every construction, by a level-matching theorem** [A, C: HC C1–C4; checked on both
   supersymmetric and five non-supersymmetric 10D strings, HC C2, and in free fermions, HC C3].
   - Strict K2 makes (−1)^F = c on every state. c = −1 ∈ SU(4) is measured by the simple current J₄² = (k₄, k₄) of
     SU(4)_{k₄}, of weight k₄/2.
   - Modular invariance puts the class (J₄²; right-moving NS vacuum) in the spectrum, and T-invariance then needs
     k₄/2 ≡ 1/2 (mod 1). So **the total SU(4) level k₄ must be odd.**
   - The G_PS quotient adds kL + kR ≡ 2 (mod 4). With left–right parity (kL = kR, K1), **all three levels are odd**.
   - So the record's equal level 4 is excluded, and so is K2N-G3's (3,4) with kL = kR.
   - At level one strict K2 forces the gauge algebra up to SO(10)₁ and a tachyon in its 10.
2. **The record's two named embeddings** [C: HR R0].
   - SU(4)₄ ⊂ SO(15)₁ is never the untwisted fixed algebra of an orbifold, and Higgsing cannot reach it either. Its
     modules carry no 4 and no 10. (Level 4 is excluded anyway.)
   - SU(2)₄ ⊂ SU(3)₁ works, with the triplet at 1/3 and the doublet at 1/8.
3. **At the odd levels, orbifold-point realisations close** [C: HR R1–R4].
   - These are the four families permutation, triality, inner and fermionic. In all of them the 10 of SU(4)_{odd} sits
     at ≥ 3/4 and the SU(2)_{odd} triplet at ≥ 3/8, so h(10,1,3) ≥ 9/8 with kL = kR.
   - Free fermions realise only levels 1, 2, 4, 8 (CCHL §3.2), so they cannot give an odd level at all without
     Higgsing.
4. **Diagonal breaking reopens the odd levels** [C: HR R6; referee F13].
   - Take factors whose levels sum to an odd total. Higgs them to the diagonal Pati–Salam with c-even
     bifundamentals. (−1)^F is then the image of c, so this is still strict K2.
   - The best case is (k₄; kL, kR) = (5; 5, 5): SU(4)₁ × SU(4)₂ × SU(4)₂ (each SU(4)₂ ⊂ SU(6)₁ by its Chevalley
     orbifold), and SU(2)₄ × SU(2)₁ for each of SU(2)_L and SU(2)_R (SU(2)₄ ⊂ SU(3)₁).
   - It reaches **h(10,1,3) ≥ 23/24** with parent central charge 19 of 22.
   - Others: (3; 9, 9) and (5; 7, 7) at 15/16, with c = 18 and 22; (3; 7, 7) exactly at 1.
   - The window is thin (1/24 to 1/16), and nothing in it has been built.
5. **What building a model would take** (§6):
   - a modular-invariant non-supersymmetric orbifold at the unbroken point, with (−1)^F equal to the image of c on
     every sector;
   - the massless ancestors of the (10,1,3) and the (10̄,3,1), and the bifundamental Higgses;
   - three chiral families and no tachyon;
   - a one-loop potential that breaks to the diagonal above m_R, with the dilaton problem common to all
     non-supersymmetric heterotic strings.
6. **K2′, recorded as secondary information only** [C: HR R5]. A hidden h lifts the parity condition. The record's
   equal level 4 then reaches 23/24 with 2 × SU(6)₁ and SU(3)₁ (the first draft said 49/48, an error the referee
   found), and (4; 8, 8) reaches 7/8. K2′ is Martin's generic gauged matter parity (GBM §3).
7. **Not covered.** Interacting worldsheet CFTs; bosonic parents outside the families checked; Pati–Salam currents
   completed by twisted-sector states (CCHL's mechanism). The literature has no Pati–Salam model above level one and
   no SU(4) at level 3, 4 or 5 (LIT_A (b); LIT_C Part 2).

## 1. The question, and where the record leaves it

- **The open row** [R: GBM §5]: "Feasibility count, 2–3 days: with SU(4)₄ ⊂ SO(15)₁ and SU(2)₄ ⊂ SU(3)₁, does the
  central-charge budget (c = 23/2 for the PS factors) and the twisted-sector weights leave room for a hidden h, three
  chiral 16s and a massless (10,1,3) with h = +1? If not, the class closes, and with it every known string route".
  The brief adapts it to strict K2: no hidden h at all.
- **The record's numbers** [R: K2N §2 G3; LITC C1(a)], all reproduced exactly by HC C0:
  - h(10,1,3) = 5/4, 73/70, 43/48 at equal levels 2, 3, 4, from the primary weights C₂/(k + h∨);
  - the smallest unequal choice (k₄, kR) = (3, 4), h = 41/42;
  - c(PS₄) = 23/2 within the internal budget of 22.
- **Why level > 1** [R: K2N G2, G3; SPEC K2]. Under strict K2 every elementary PS → SM Higgs is the (10,1,3) or
  larger, and at level one the only PS → SM Higgs is the (4̄,1,2), which K2 forbids.
- **The record's suggestion** [R: LITC C1(e) [I]; CGB §3 C3]. Realise PS₄ through the conformal embeddings
  SU(4)₄ ⊂ SO(15)₁ and SU(2)₄ ⊂ SU(3)₁. Neither the families nor the (10,1,3) sit in their untwisted modules.
- **What strict K2 asks** [R: SPEC K2; K2N §0; restatement `prop:spinps`].
  - The symmetry group is (Spin(1,3) × G_PS)/⟨(−1, c)⟩, with c = exp(3πi(B−L)).
  - So every state is a G_PS representation, bosons have c = +1 and fermions c = −1, and no hidden factor enters.
  - The G_PS quotient is load-bearing below (§4): K2's equivalent form "(−1)^{2s}c = +1" does not by itself impose it.

## 2. Method

**Premises** (standard for perturbative heterotic strings; §9 lists what they leave out).
- **P1.** A four-dimensional heterotic string in light cone. The internal central charges are (c_L, c_R) = (22, 9).
  On-shell states have h_L − 1 = h_R − 1/2; T-invariance of the trace makes h_L − h_R ∈ 1/2 + ℤ for every class.
- **P2.** The Pati–Salam currents are left-moving, at levels (k₄, kL, kR).
- **P3.** The light-cone partition function Z = Σ M_mn χ_m χ̄_n has signed multiplicities (fermions negative) and is
  modular invariant: S_L M S_R† = M and T_L M T_R† = M.
  - The χ_m are characters of a left chiral algebra containing SU(4)_{k₄} ⊗ C, with C the commutant; the χ̄_n are
    those of the right-moving algebra (transverse SO(2)₁ ⊗ internal).
  - Free fields: Lerche–Schellekens–Warner, Phys. Rep. 177, eqs. (5.29), (5.45), (5.46). Simple currents:
    Dienes–Faraggi–March-Russell hep-th/9510223 §6 (LIT_B items 1–3).
  - *The first draft used a "bosonic L_even" here. That object is not modular invariant, because fusing with ψ leaves
    the R sectors at 1/2 mod 1 (referee F1). The proof below does not need it.*
- **P4.** Spacetime fermion number is the monodromy of the transverse ψ^μ (its vector class V): +1 on NS, −1 on R.

**What "realisation" means** [L: LIT_A §1.1, §3, §7, §8 (a)–(b); A].
- **The literature.**
  - Dienes–March-Russell's criterion is a GSO "dimensional truncation" of a level-one simply-laced parent, plus an
    adjoint-to-adjoint rule. Their §1.2 and §9 leave open whether the projections exist.
  - The builders keep the states invariant under a permutation of identical factors (Kakushadze–Tye, KSTV §I, AFIU
    §5).
  - Kakushadze–Tye reach SU(3)₃ ⊂ SO(8)₁ by an asymmetric ℤ₃ (hep-th/9607138 §IV). That it is of triality class is
    LIT_A's reading [I].
  - SU(2)₄ ⊂ SU(3)₁ is in Dienes–March-Russell §5.1 and is built in Kakushadze–Tye hep-th/9512156 §5. Reading the
    twist as the A2 reflection is LIT_A's [I], and the orbifold's structure is Birke–Fuchs–Schweigert hep-th/9905038
    §3.5.
- **The fixed-algebra lemma** [A, elementary; no source states it, LIT_A (a)].
  - If G_k is the Γ-invariant part of a parent's untwisted currents, every element of Γ fixes g pointwise, so it
    lies in the centraliser of g in Aut(h).
  - If that centraliser acts trivially on h, no orbifold has G_k as its untwisted fixed algebra.
- **Its limits.**
  - Chaudhuri–Chung–Hockney–Lykken's chiral SO(10)₂ model takes most of its gauge bosons from twisted sectors
    (CCHL §4.1), and their root condition limits free-fermionic levels to 1, 2, 4, 8 (16 excluded later; §3.2).
  - The lemma says nothing about Higgsing a product of factors to its diagonal (Font–Ibáñez–Quevedo NPB 345; AFIU
    hep-th/9410206 §6). That is family H below.
- **The families checked.**
  - **P, permutation.** k isomorphic level-one blocks permuted by Γ: diagonal embeddings, Kakushadze–Tye's level 3,
    and the blockwise use of SU(2)₄ ⊂ SU(3)₁ and SU(4)₂ ⊂ SU(6)₁.
  - **T, triality.** SU(3)₃ ⊂ SO(8)₁ and its regular level-3 subgroups (SU(2)₃ × U(1)), bounded at the SU(2)₃
    primary weights.
  - **I, inner.** SU(N)_k ⊂ SU(Nk)₁ through ℂ^N ⊗ ℂ^k, with Γ ⊂ SU(k) irreducible on ℂ^k.
  - **F, fermionic.** SO(6)_k ⊂ SO(6k)₁ through 6 ⊗ ℝ^k with Γ ⊂ O(k); for SU(2), SU(2)_k × Sp(2k)₁ ⊂ SO(4k)₁ with
    Γ ⊂ Sp(2k). At odd k, Γ must be non-abelian, so this is not free-fermionic in the KLT/ABK sense (referee F17).
  - **H, diagonal breaking.** Any product of the realised factors above (levels k_i, any parities), Higgsed to the
    diagonal by c-even bifundamental vevs. The diagonal level is Σk_i, and its states are those of the product.

**Arithmetic.**
- Everything is exact (Python `fractions`; floats appear in no test).
- Weights are h = C₂/(k + h∨), with C₂(adjoint) = h∨.
- An n-cycle twisted sector of a permutation orbifold has ground energy (c/24)(n − 1/n), and a cover state of weight
  H sits at H/n + (c/24)(n − 1/n). Sources: Borisov–Halpern–Schweigert hep-th/9701061 eqs. (2.25), (3.2), with one
  substitution, and Bantay hep-th/9708120. This agrees with the permutation part of Kakushadze–Tye's E_L = −2/9
  (hep-th/9610106 App. A eq. (8)) (LIT_B item 4; LIT_A §3.2).
- Simple-current weights and monodromies: Dienes–Faraggi–March-Russell eqs. (6.6)–(6.8); Fuchs–Schweigert
  hep-th/9908025 §15.2 for SU(2)_k.
- The lower bounds minimise over all sectors and all module classes independently, so they hold for any model built
  in a family. Family H convolves the factor tables (min-plus over weights).

**Not computed.** A full modular-invariant model, family multiplicities, the vacuum, the couplings' running.

## 3. The level-matching theorem

**Statement** [A]. Assume P1–P4. Let z be a central element of a left-moving gauge factor, measured by the simple
current J_z of the left chiral algebra. Suppose (−1)^F = z on every state. Then:
- (i) the class (J_z; right-moving NS vacuum) is in the spectrum, with positive sign (a boson);
- (ii) h(J_z) ≡ 1/2 (mod 1).
- For SU(4)_{k₄} and z = c, J_z = J₄² ⊗ 1_C has h = k₄/2 exactly, so **k₄ is odd**.

**Proof** [A; the argument of Dienes–Faraggi–March-Russell §6.1–§6.3 transposed from charge to spin; referee F1].
- Simple currents act on S-matrices by phases: S_{Ja,m} = e^{2πi Q_J(m)} S_{am}.
- The hypothesis (−1)^F = z says that the pair (J_z; V) has Q_{J_z}(m) = Q_V(n) on every class (m, n) with M_mn ≠ 0.
- Then from S_L M S_R† = M:
  M_{J_z a, V b} = Σ e^{2πi(Q_{J_z}(m) − Q_V(n))} S_am M_mn S*_bn = M_ab for all a, b.
- Take (a, b) = (1, V), the graviton's class (left identity, right ψ^μ), which has M_{1V} > 0. Then
  M_{J_z, 1} = M_{1V} > 0, which is (i).
- T-invariance of that term needs h(J_z) − 1 − (0 − 1/2) ∈ ℤ, which is (ii).
- With the left algebra SU(4)_{k₄} ⊗ C, the module J₄² ⊗ 1_C has lowest weight exactly k₄/2 [C: HC C1].

**Notes.**
- No maximality and no rationality of the full theory is needed, only of SU(4)_{k₄} ⊗ C.
- For irrational points or interacting C, the referee's spectral-flow form gives the same result. Q = H_c·J₀ − J̃₀
  (J̃ = ψ²ψ³, the transverse rotation current) is integral under the hypothesis. Flow by one unit is then a symmetry
  of the spectrum, and it carries the graviton class to (J₄² ground state; NS vacuum) at (k₄/2, 0) (referee F3).
- **The tachyon.** The lowest physical state of the class has h_L = h_min (the lowest weight of the J_z module) and
  h_R = h_min − 1/2. It is a tachyon iff h_min = 1/2.
  - h_min ≤ k₄/2, because the extended chiral algebra may contain J₄² ⊗ ρ with a hidden ρ. In that case (1; ρ) lies in
    the same module.
  - So the tachyon is forced at k₄ = 1, and possible but model-dependent at odd k₄ > 1 (referee F2).
- **The G_PS quotient** [A; DFM §6.3, eqs. (6.22)/(6.25), is the charge-quantisation precedent].
  - All states are G_PS representations iff the quotient current J₄²·J_L·J_R has trivial monodromy on the spectrum.
  - The same argument with the pair (J₄²J_LJ_R; 1) puts (J₄²J_LJ_R; ψ) in the spectrum, so its weight is an integer:
    k₄/2 + kL/4 + kR/4 ∈ ℤ.
  - With k₄ odd: **kL + kR ≡ 2 (mod 4)**, and with kL = kR, **kL = kR odd**.
- **Products** (family H). If the SU(4) of Pati–Salam is the diagonal of factors at levels k_i, then
  z = (c, c, …) = ι(c) and J_z = ⊗ J₄²(k_i), of weight Σk_i/2. The condition applies to the total level, and the
  factors may have even levels.

**Checks** [C].
- **Ten dimensions** (HC C2): both supersymmetric strings and five of the seven non-supersymmetric ones.
  - Partition functions: K2N's `k2_heterotic_10d.py`, plus SO(8)×SO(24) (Blum–Dienes hep-th/9707160 eq. (6.7)) and
    (E7×SU(2))² (AFLP 2407.09597 eq. (2.17)), as located in LIT_C 1.9. U(16) was not located in O, V, S, C form, and
    E8₂ lies outside the premise (§9).
  - A central z with (−1)^F = z exists exactly when (J_z; O8) is a term of Z; h(J_z) = 1/2 mod 1 for every
    solution; the tachyon is present exactly when the lowest weight over the solutions is 1/2; every O8 class
    measures (−1)^F.
  - The pattern:
    - SO(16)×E8, SO(32), SO(8)×SO(24): J_z at 1/2, tachyonic.
    - (E7×SU(2))²: z = (−1, −1) in the two SU(2)s, J_z = (2,1;2,1) at 1/4 + 1/4, tachyonic. So the criterion is the
      weight, not "z inside one simple factor" (LIT_C 1.8(c)).
    - SO(16)×SO(16): J_z = (V16, C16). Its hidden half lifts it to 3/2; this is K2N §3's (ε, εω).
    - Supersymmetric strings: no O8 term, hence no z.
  - Literature consistency: Boyle Smith–Lin–Tachikawa–Zheng 2303.16917 Table 2 (tachyons = free Majorana–Weyl
    fermions, a vector of SO(n_f)); Fraiman–Graña–Parra De Freitas–Sethi 2307.13745 eq. (3.25) (non-chiral matter ⟺
    tachyons) (LIT_C 1.1, 1.4).
- **Free fermions** (HC C3).
  - The NS rule exp(iπ b·F) = δ_b (KLT/ABK) is the input. Given it, the state ψ̄^a_{−1/2}|0⟩ (h_L = 1/2, h_R = 0)
    survives exactly when every basis vector has the same periodicity on ψ^μ and ψ̄^a, which is strict K2. The NS
    projection has no free phase.
  - Under FMP's K2′ identity (ψ̄¹, φ̄⁵, φ̄⁷) the state is projected out, and the three-fermion state at 3/2 survives.
  - The random bases only exercise this equivalence.
  - C3b [A, I]: the all-periodic vector 1 is in every basis. On it the identity reads 1 = (number of fermion groups)
    mod 2, the parity condition in free-fermion form. The picture of "k copies of ψ̄^{1,2,3}" is heuristic.

**Consequences.**
- **Level one** [A, C: HC C4; referee F8].
  - With the quotient, J₄²J_LJ_R = (6,2,2) has weight 1/2 + 1/4 + 1/4 = 1, so (6,2,2) vectors are massless.
  - su(4) + su(2) + su(2) + (6,2,2) = so(10), so the gauge algebra is SO(10)₁, not Pati–Salam.
  - Strict K2 then forces the tachyon in the 10 of SO(10)₁ = (6,1,1) + (1,2,2), in line with BSLTZ.
  - [I] Level-one Pati–Salam with the record's global form therefore does not exist. That fits level-one string PS
    models always carrying states that violate the quotient.
- **The record's level-4 class** [C: HC C4].
  - Equal level 4 has h(J₄²) = 2, so it is excluded.
  - (3,4) with kL = kR = 4 passes the parity of k₄ but fails the quotient: 3/2 + 1 + 1 = 7/2 ∉ ℤ.
  - Both are excluded in every construction, products included, because the theorem uses only P1–P4 and applies to
    total levels.

## 4. The levels strict K2 allows [C: HC C4]

| (k₄; kL, kR) | G_PS quotient | k₄ odd | h(10,1,3), primary | note |
|---|---|---|---|---|
| (4; 4, 4) | yes | **no** (h(J₄²) = 2) | 43/48 | the record's equal level 4 |
| (3; 4, 4) | **no** (7/2) | yes | 41/42 | K2N-G3's (3,4), kL = kR |
| (4; 3, 3) | no | no | 77/80 | LITC |
| (5; 2, 2) | no | yes | 1 | LITC |
| (5; 3, 3) | yes | yes | 9/10 | allowed |
| (3; 5, 5) | yes | yes | 13/14 | allowed |
| (5; 5, 5) | yes | yes | 11/14 | smallest allowed equal level |
| (7; 3, 3) | yes | yes | 89/110 | allowed |

- Every allowed set (levels ≤ 12) has k₄ odd and kL + kR ≡ 2 (mod 4). With kL = kR, all three levels are odd.
- **Equal levels** (g₄ = gL = gR at the string scale, at tree level): k = 5 is the smallest allowed, not 4.
  c(PS₅) = 265/21 ≈ 12.6.
- **The central charge** never excludes a set, since c(PS) < 15 + 3 + 3 = 21 at any levels. The budget bites only
  through the realisations (§5).
- **Without the G_PS quotient** (referee F7): (3; 4, 4) would pass, and (3; 8, 8) with kL = kR reaches exactly 1 in
  family P (3/4 + 1/8 + 1/8). The quotient is part of K2 (G_F uses G_PS), so these do not count.

## 5. Realisations [C: HR]

**R0, the record's two embeddings.**
- **SU(4)₄ ⊂ SO(15)₁.**
  - The commutant of ad(su(4)) in gl(15, ℝ) has dimension 1 (exact elimination). An automorphism of so(15) that
    fixes su(4) pointwise is ±1, and −1 ∉ SO(15) = Aut(so(15)).
  - So su(4)₄ is never the untwisted fixed algebra of an orbifold of SO(15)₁, and the 45 + 45̄ currents of
    Λ²(15) = 15 + 45 + 45̄ (computed) survive. Orbifolds that move su(4) would have to rebuild it from twisted
    currents; that would no longer be this embedding (referee F10).
  - No massless SO(15)₁ representation contains an su(4) singlet: 15 → 15, 105 → 15 + 45 + 45̄, 128 → 2 × 64 [A].
    So Higgsing SO(15) down to SU(4)₄ is impossible too.
  - The modules branch as follows (Coquereaux–Schieber 0710.1397 §3.1 eq. (9), LIT_B item 5):
    - identity → [000] + [210] + [012] + [040];
    - vector → [101] + [400] + [121] + [004];
    - spinor → 2 × [111].
  - Computed here: the grade ≤ 1 content (Kostant's ρ irrep, weight by weight) and every listed weight mod 1. All
    have even quadrality: no 4 and no 10 occurs. Level 4 is excluded by §3 anyway.
- **SU(2)₄ ⊂ SU(3)₁ works** (control).
  - Complex conjugation fixes the spin-1 so(3) (commutant: scalars) and acts as −1 on the 5.
  - The twisted sector is χ_{1/2} + χ_{3/2} (Birke–Fuchs–Schweigert §3.5; `hl_twisted_check.py` matches the
    q-expansion through q^{39/2}).
  - The triplet sits at 1/3 and the doublet at 1/8, both at their primary weights.
- **Other embeddings under the lemma** [A].
  - SO(10)₄ ⊂ SU(16)₁ (Dienes–March-Russell eq. (7.18) item 4, table (7.24)), SU(5)₃ ⊂ SU(10)₁ and
    SU(4)₃ × SU(3)₄ ⊂ SU(12)₁: the commutant is the scalars and the representation is not self-conjugate. So none is
    an untwisted fixed algebra (LIT_A (a) agrees).
  - SO(5)₁ ⊃ SU(2)₁₀ (spin 2): commutant the scalars, and B2 has no outer automorphism [C].
  - Diagonals of inequivalent blocks (for example SU(2)₅ through 5 = 3 + 2 in SU(5)₁): the centraliser keeps both
    factors separately. That is no orbifold realisation, but it is exactly the starting point of family H.
  - Single-block odd indices [I, orbifolds only]:
    - no classical irrep of su(4) or su(2) gives index 3 or 5 (via the 10 the index of su(4) is 6; spin j gives
      2j(j+1)(2j+1)/3 ∈ {1, 4, 10, 20, …} in SU(2j+1), and 2 for spin 1 in SO(3));
    - triality (family T) is the one exception found, at level 3;
    - Dynkin's S-subalgebra tables were not checked line by line for exceptional parents.

**R1–R3 and R6, the lowest weights.** Each row is the minimum over all twisted sectors and module classes.

| factor | realisation (parent c) | 10 or triplet: min h | primary | 4 or doublet: min h |
|---|---|---|---|---|
| SU(4)₃, ₅, ₇ | P: k × SU(4)₁ (3k) | **3/4** | 9/14, 1/2, 9/22 | 3/8 |
| SU(4)₃, ₅ | I: SU(12)₁, SU(20)₁ | ≥ 3/4 (analytic) | | |
| SU(4)_k | F: SO(6k)₁ | 3/4 | | |
| SU(4)₂ | P: SU(6)₁, Chevalley (5) | 3/4 | 3/4 | **5/16** (twisted) |
| SU(4)₄ | P: 2 × SU(6)₁ (10) | **5/8** ((C,C)-twisted 4 ⊗ 4) | 9/16 | 5/16 |
| SU(2)₃ | P: 3 × SU(2)₁ (3) | 7/16 | 2/5 | 3/16 |
| SU(2)₃ | T: SO(8)₁ triality (4) | ≥ 2/5 (primary bound) | 2/5 | ≥ 3/20 |
| SU(2)₅…₁₃ | P: k × SU(2)₁ | 3/8 | 2/7 … 2/15 | 3/16 |
| SU(2)_k | I, F | 1/2 | | |
| SU(2)₄ | P: SU(3)₁, Chevalley (2) | 1/3 | 1/3 | 1/8 |
| SU(2)₈ | P: 2 × SU(3)₁ (4) | 1/4 | 1/5 | 1/8 |
| SU(2)₄, ₈ | P: 2, 4 × SO(3)₁ | 11/32, 1/3 | | 3/16 |

- **The SU(6)₁ block** was missing its Chevalley-twisted states in the first draft (referee F12). SO(6)₂ ⊂ SU(6)₁ is
  conformal, so the twisted module is 4 + 4̄ at 5/16 = rank/16 plus 20 + 20̄ at 13/16.
  - Every Γ whose fixed algebra is diag so(6) contains (C,C) (referee's check). That sector gives 4 ⊗ 4 ∋ 10 at 5/8,
    not the 11/16 of the swap-twisted Λ³.
  - This changes only even-level numbers, i.e. K2′ (§7).
- **Why 3/4 and 3/8 within P, I, F at odd level** [A].
  - A 10 needs two fundamentals. The cheapest 4 of an SU(4)₁ block is 3/8, untwisted or on a 2-cycle, since
    (n + 2/n)/8 ≥ 3/8. A single cover carrying the 10 costs 3/(2n) + (n − 1/n)/8 ≥ 5/6.
  - Family I: 3/(2k) + (3/8)·2(k−2)/k = 3/4. Family F: two periodic 6-plets, or 3β² + 3(1/2 − β) ≥ 3/4.
  - The SU(2) triplet: two doublets at 3/16 each on 2-cycles. A single cycle costs 1/n + (n − 1/n)/24 ≥ 2/5.
    Family I gives 1/2, and family F gives 1/2 (2β² − 2β + 1 ≥ 1/2).
  - Odd SU(2) levels admit only index-one blocks within P (SO(3)₁ has index 2, SU(3)₁ index 4), plus triality at
    level 3.

**R4, orbifold-point realisations at the allowed levels** (P, T, I, F; k₄ odd ≤ 7; quotient satisfied; the same
SU(2) realisation for L and R when kL = kR, referee F16).
- **kL = kR:** every set has bound > 1, and the minimum is 9/8. Only (3; 5, 5) (c = 19) and (5; 3, 3) (P, c = 21;
  19/16) fit c ≤ 22. Triality for both SU(2)s at (5; 3, 3) needs c = 23.
- **kL ≠ kR:** the sets reaching ≤ 1 are exactly kR ≡ 0 (mod 4) with kR ≥ 8 and kL ≡ 2 (mod 4). All reach exactly 1:
  3/4 + 1/4 (two Chevalley-twisted SU(3)₁ doublets). The cheapest is (3; 2, 8). These break K1's left–right parity.

**R6, family H, diagonal breaking** (referee F13).
- **Method.** The unbroken diagonal has level Σk_i, and its states are those of the product. So a diagonal weight is
  a sum of factor weights, and the bound is the min-plus convolution of the factor tables, each with its vacuum.
- **Factors used**, all realised:
  - SU(4): SU(4)₁ (c 3); SU(4)₂ = SU(6)₁/C (c 5); SU(4)₃ = 3 × SU(4)₁ (c 9); SU(4)₄ = 2 × SU(6)₁ (c 10).
  - SU(2): SU(2)₁ (c 1); SO(3)₁ (c 3/2); 3 × SU(2)₁; SU(3)₁/C (c 2); 2 × SU(3)₁ (c 4).
  - Triality enters only at its primary bound and is reported separately, as a bound that may not be reached.
- **Diagonal fronts** [C], as (min h, parent c):
  - SU(4)₃: 11/16 at 8, from 4 ⊗ 4 of SU(4)₁ × SU(6)₁/C (3/8 + 5/16).
  - SU(4)₅: 5/8 at 13, from SU(4)₁ × SU(6)₁/C × SU(6)₁/C (5/16 + 5/16).
  - SU(4)₇: 5/8 at 18.
  - SU(2)₃: 7/16. SU(2)₅: 1/3 at 3, the 3 of SU(3)₁/C. SU(2)₇: 5/16 at 9/2. SU(2)₉, ₁₁, ₁₃: 1/4 at 5, 13/2, 7.
- **Left–right-symmetric strict-K2 level sets with c ≤ 22** [C]:

| (k₄; k, k) | h(10,1,3) ≥ | parent c | realisation |
|---|---|---|---|
| (3; 9, 9) | **15/16** | 18 | SU(4)₁ × SU(4)₂; [SU(2)₁ × SU(2)₄²] for L and R |
| (3; 11, 11) | 15/16 | 21 | |
| (3; 13, 13) | 15/16 | 22 | |
| (5; 7, 7) | 15/16 | 22 | SU(4)₁ × SU(4)₂²; [SU(2)₁ × SU(2)₂ × SU(2)₄] |
| (5; 5, 5) | **23/24** | **19** | SU(4)₁ × SU(4)₂²; [SU(2)₁ × SU(2)₄] |
| (3; 7, 7) | 1 exactly | 17 | |
| (3; 5, 5) | 49/48 | 14 | fails by 1/48 |
| (5; 3, 3) | 17/16 | 18 | |
| (3; 3, 3) | 9/8 | 13 | |

  - With triality at its primary bound, (3; 7, 7) could reach 77/80, (5; 3, 3) 41/40 and (3; 3, 3) 87/80. These are
    bounds only.
    - At the SU(3)₃ point the SU(2)₃ doublet lies in the triality-twisted 3 at 2/9 [A: SU(3)₃ ⊂ SO(8)₁ is conformal,
      and two complex bosons twisted by 1/3 give 2 × 1/9].
    - Whether the ℤ₂ shift sectors lower it towards the primary 3/20 is not computed.
- **Consistency of the route** [A].
  - The total levels are odd and the quotient current has integer weight (for (5; 5, 5): 5/2 + 5/4 + 5/4 = 5).
  - z = (c, c, c) is the image of c, so (−1)^F = c holds on every state and this is strict K2, not K2′.
  - The bifundamental Higgses fit the weight budget: (4̄,4,1) of SU(4)₁ × SU(4)₂ at 3/8 + 5/16 = 11/16, (1,4̄,4) at
    5/8, and (2,2) of SU(2)₁ × SU(2)₄ at 1/4 + 1/8 = 3/8. All are c-even bosons.
  - Equal diagonal levels give g₄ = gL = gR at the breaking scale, at tree level (1/g² = Σ k_i/g_s²).
- **What this falsifies in the first draft** (referee F13): "the 10 of SU(4)_odd ≥ 3/4", "triplet ≥ 3/8", "≥ 9/8 with
  kL = kR", "equal level 5 needs c = 25" and "free-fermionic PS sits at k₄ = 1". All hold only for unbroken
  orbifold-point factors.

## 6. What building a model would take

The count leaves room only for family H. A model would need all of the following. None of it is computed here.
1. **The unbroken point.** A modular-invariant, non-supersymmetric heterotic orbifold whose gauge group contains a
   product such as SU(4)₁ × SU(4)₂² × [SU(2)₁ × SU(2)₄]_L × [SU(2)₁ × SU(2)₄]_R.
   - Each SU(4)₂ ⊂ SU(6)₁ and each SU(2)₄ ⊂ SU(3)₁ comes by a Chevalley (complex-conjugation) orbifold, which needs
     asymmetric twists of Kakushadze–Tye type.
   - A left–right exchange must be a symmetry, for K1.
   - The parent central charge is ≥ 19 of 22, leaving 3 for everything else.
2. **Strict K2 on every sector.** (−1)^F = (c, c, c) must hold on all states. The theorem's conditions (total levels
   odd, quotient current of integer weight) are necessary only; the GSO and orbifold phases must enforce it sector by
   sector.
3. **The massless spectrum at the unbroken point:**
   - the ancestors of the (10,1,3) and (10̄,3,1): the 10 from (1, 4, 4) in the (C,C)-twisted SU(6)₁² sector at 5/8,
     the SU(2)_R triplet from SU(3)₁'s 3 at 1/3, and exactly 1/24 from the rest of the internal CFT;
   - the c-even bifundamentals for the diagonal breaking;
   - three chiral (4,2,1) + (4̄,1,2) of the diagonal, a twisted-sector multiplicity question not addressed here;
   - no tachyon. The J_c module's lowest weight must exceed 1/2, which is model-dependent at k₄ = 5 (§3).
4. **The vacuum.** A one-loop potential that drives the bifundamental vevs above m_R ≈ 4.5 × 10¹³ GeV while the
   (10,1,3) stays light, and the one-loop dilaton tadpole of every non-supersymmetric heterotic string (CGB §3 C).
5. **The numbers.** The diagonal couplings at the breaking scale, the thresholds, and the running down to
   Λ ≈ 1.35 × 10¹⁵ GeV (SPEC J1; CGB's test C1, never run).

The window is thin: the (10,1,3) has 1/24 to spare at (5; 5, 5) and 1/16 at (3; 9, 9). This is a programme of months
(CGB §3 C3).
- Font–Ibáñez–Quevedo describe higher-level models reached by flat directions G × G → diagonal (LIT_A S11; abstract
  only).
- No Pati–Salam model, no (10,1,3) and no non-supersymmetric model above level one is known to have been built this
  way, or any other way (LIT_A (b), (d); LIT_C Part 2).

## 7. K2′, recorded as secondary information only [A, C: HR R5]

- **Level matching.** With a hidden central h, J_z = J_c ⊗ J_h and h(J_h) ≡ 1/2 − k₄/2 (mod 1). At k₄ = 4 any hidden
  current of weight 1/2 mod 1 does it (for example the vector of a hidden SO(2n)₁). This is how SO(16)×SO(16) evades
  its tachyon (§3).
- **The (10,1,3) at even k₄**, orbifold point, corrected for F12:
  - (4; 4, 4): ≥ 5/8 + 1/3 = **23/24** with 2 × SU(6)₁ and SU(3)₁ for each SU(2) (c = 14); 9/8 diagonally. *The
    first draft's 49/48 was wrong: it omitted the (C,C)-twisted 10.* So the record's equal level 4 is not excluded
    under K2′ in the families checked.
  - (4; 8, 8): 5/8 + 1/4 = **7/8**, with c = 18.
  - (2; 8, 8): exactly 1.
- **Costs** [A]. (4; 4, 4) is the record's own equal-level case, at tree level g₄ = gL = gR. (4; 8, 8) has
  g₄² = 2g₂² at the string scale (tree level).
- **Status.** K2′ is Martin's gauged matter parity, which generic models satisfy (GBM §3; SPEC K2). These numbers do
  not reopen the route for the specification; they are recorded for a later change of the K2 decision.

## 8. What this changes in the record (proposed; none applied)

1. **SPEC K2, consequences under strict K2.** Replace "At Kac–Moody level one there is no admissible elementary
   breaking. The (10,1,3) is massless only at equal levels k ≥ 4; the smallest unequal choice is (3,4) (K2N-G3)" with:
   - strict K2 requires the total SU(4) level k₄ odd, and with the G_PS quotient kL + kR ≡ 2 (mod 4); with
     left–right parity all three levels are odd (this note §3);
   - at level one the quotient enhances the gauge algebra to SO(10)₁, and strict K2 forces a tachyon in its 10;
   - equal level 4 and (3,4) with kL = kR are excluded in every construction;
   - at the odd levels, orbifold-point realisations in the families checked give h(10,1,3) ≥ 9/8. Diagonal breaking
     of products reaches 23/24 at (5; 5, 5) (§5 R6).
2. **SPEC K2, "What strict K2 leaves".** The higher-level heterotic item changes from "OPEN but EMPTY, K2 status
   unknown" to: "K2 status settled (even k₄ excluded by theorem); OPEN only through diagonal breaking at odd total
   levels, a thin window on weights (this note); EMPTY (nothing built)".
   - "So strict K2, together with J2 and a stable vacuum, leaves no known string class" stays true, since this class
     is unbuilt.
3. **GBM §5**, row "Higher-level heterotic PS (k ≥ 4)": done 16 Oct, with the outcome of item 2. Also CGB §1 row 27
   and §3 C3, the options note's addendum line on C1 and C3, and the blueprint NOTE §8 line "Outside the doors". The
   next step, if anyone wants it, is §6, a model-building programme.
4. **K2N.**
   - §8 table row "higher-level heterotic PS (k ≥ 4)": the K2 axis is EXCLUDED at even k₄ and allowed at odd total
     k₄; the J2 axis is open only via diagonal breaking; overall OPEN-NARROW, EMPTY.
   - §2 G3: the primary weights are lower bounds that orbifold-point realisations do not reach; the level-one
     statement gains the SO(10)₁ enhancement.
   - §3 "Meaning": in a 10D string with central (−1)^F = z, the tachyon is present exactly when the current measuring
     z has weight 1/2. That holds in the five non-supersymmetric strings checked; the hidden h lifts it in
     SO(16)×SO(16).
5. **LITC C1(e) [I].** "SU(4)₄ ⊂ SO(15)₁ … realises PS₄ with no wasted central charge at all" gets a pointer to §5 R0:
   no orbifold and no Higgsing realises it.
6. **Optional, for the write-up.** The parity theorem with its level-one corollary is short. It could join the
   restatement's UV-filter remark after the novelty check in §9.

## 9. Not verified, and the scope of the verdict

- **The theorem's premises.**
  - **z must be a central element of a left-moving current algebra.** The E8₂ string, where (−1)^F involves the
    outer automorphism and lies in no gauge group, is outside it (LIT_C 1.5, 1.8). Strict K2 puts z = c in SU(4), so
    the premise is part of K2.
  - **Right-moving gauge factors** are not covered. The bosonic-level argument k − 4 ≡ k (mod 2) [A] and the
    referee's check of a left × right diagonal (F4) give the same parity, but this is not computed.
  - **The rationality of SU(4)_{k₄} ⊗ C** is used in the proof. The spectral-flow form removes it (referee F3); it is
    [A], not computed.
- **Family coverage.** The bounds cover families P, T (primary bound only), I, F and H as built from them. Not
  covered:
  - exceptional parents (Dynkin's tables read for A3 at index 3 or 5 [I], not line by line);
  - Pati–Salam currents completed by twisted-sector states in bosonic orbifolds (CCHL's mechanism, LIT_A §7);
  - interacting worldsheet CFTs;
  - products in H whose factors come from such sources.
  The verdict FEASIBLE does not depend on these. They could only widen the window. *3 Nov: for the (10,1,3)'s tree-level vacuum, widening it does not help at weak coupling with the Pati–Salam currents present at the string scale: Test HG-L (`../heterotic_higher_levels_2026-11-03/REPORT.txt`).*
- **Hand-coded or argued.**
  - The Chevalley-twisted SU(3)₁ content is [C] (`hl_twisted_check.py`).
  - The SU(6)₁ twisted content (4 + 4̄ at 5/16, 20 + 20̄ at 13/16) is [A], from the conformal embedding
    SO(6)₂ ⊂ SU(6)₁ and the ground energy rank/16. It was not checked by q-expansion.
  - Lemma cases with complex representations are [A].
- **Grids.** The family-I grids at k = 5 are coarse (step 1/5). They check the analytic bound from above only.
- **Not attempted.** Modular invariance of any full model, family multiplicities, vacuum stability, flatness of the
  breaking direction, couplings.
- **Novelty** [L: LIT_C bottom line; referee F20].
  - The parity theorem is the spin–statistics analogue of Schellekens' charge-quantisation argument (PLB 237 (1990)
    363) and of Dienes–Faraggi–March-Russell §6.3, and it follows their method.
  - No located paper states that (−1)^F is a central heterotic gauge element; BSLTZ and BDDM leave the spin–gauge
    structure open. The 10D global forms are in print (FGPS eq. (3.26); 2604.22915 eq. (1)).
  - The nearest statements are BSLTZ's tachyon count and FGPS's chirality criterion. A novelty claim would need a
    wider search.
- **Recent models** [L: LIT_C Part 2]. From 2020 to 2026 there is no heterotic model with PS, SU(4) or SO(10) above
  level one, none with a massless (10,1,3) or SU(2)_R triplet, and no non-supersymmetric model at level ≥ 3. The
  highest is level 2 (Angelantonj–Florakis–Leone–Perugini 2407.09597).

## 10. Referee dispositions (`working/referee.txt`, verdict REJECT of the first draft)

All twenty-one findings were checked here. Every one is accepted, and all are applied in this version except where
the item says otherwise.
- **MUST-FIX.**
  - **F1** (P3's L_even is not modular invariant; the proof needs repair): accepted. §2 P3 and §3 now use the
    signed-M simple-current argument (DFM §6), and the conclusion is unchanged.
  - **F12** (the SU(6)₁ block omitted its Chevalley-twisted 4, 4̄): accepted and fixed in HR. The 10 of SU(4)₄ drops
    from 11/16 to 5/8; K2′ (4; 4, 4) goes 49/48 → 23/24 and (4; 8, 8) 15/16 → 7/8.
  - **F13** (diagonal breaking is a missing mechanism): accepted. Family H was added (HR R6), and it reproduces the
    referee's numbers: (5; 5, 5) 23/24 at c = 19; (3; 9, 9) 15/16 at c = 18; (3; 7, 7) 1 at c = 17; (3; 5, 5)
    49/48. **The verdict changes from CLOSED to FEASIBLE.**
  - **F19** (§8 would write unsupported closures): accepted. §8 is rewritten to the supported grading.
- **SHOULD-FIX.**
  - F2 (the J_c lowest weight is model-dependent): §3, §6, and HC C4's printed lines.
  - F3 (non-rational points): §3 notes and §9.
  - F7 (define G_PS; the quotient is load-bearing; (3; 8, 8) = 1 without it): aliases, §1, §4.
  - F8 (at level one the gauge algebra is SO(10)₁): §3, and an HC C4 check.
  - F10 (R0 wording; no su(4) singlet for Higgsing): §5 R0.
  - F20 (novelty: Schellekens 1990, DFM §6.3; the dangling §10): §9, and this section now exists.
- **MINOR.**
  - F5: §3 tachyon note.
  - F6 ("five of the seven non-SUSY strings"): §0, §3, HC C2 header.
  - F9 (the C3 sampling only exercises the rule): §3, HC C3.
  - F11 (index of the 10 is 6; [I] tag): §5 R0.
  - F14 ("agrees on the permutation part"): §2.
  - F15 (R1 extended to k ≤ 13): HR.
  - F16 (the same realisation for L and R): HR R4, §5.
  - F17 (family F is not free-fermionic at odd k): §2.
  - F21 (citations of LIT_A's own readings): §2.
- **F4, F14, F18**: checks with no finding.

## Files

- `hl_common.py`: SU(N)_k data, simple currents, central charges.
- `hl_lie.py`: Gelfand–Tsetlin weights, decomposition into irreps, exact commutants.
- `hl_count.py` → `hl_count_run1_output.txt`: C0–C4, 52 checks, ALL PASS.
- `hl_realisations.py` → `hl_realisations_run1_output.txt`: R0–R6, 34 checks, ALL PASS (revised after the referee).
- `hl_twisted_check.py` → `hl_twisted_check_run1_output.txt`: the Chevalley-twisted SU(3)₁ character, PASS.
- Interpreter: the Codex Python 3.12 runtime, `python -I -B <script>`.
- `working/`:
  - `LIT_A_embeddings.txt`, `LIT_B_cft.txt`, `LIT_C_spin_gauge.txt`: the literature reports;
  - `referee.txt`: the referee report;
  - `NOTE_v1_refereed.md`: the draft it refereed.
- The referee's own checks (`ref_check.py`, `ref_check2.py`) are in the session scratchpad, not in the repo.

## Sources

Record: K2N §0, §2–§5, §8 and its `k2_heterotic_10d.py`; LITC C1; CGB §1 row 27, §3 C1–C3; GBM §3, §5; SPEC K1, K2,
J1, J2; restatement `prop:spinps`.

Literature, as located by the three reports (tags there):
- **Higher levels:** Dienes–March-Russell hep-th/9604112; Dienes hep-th/9602045; Kakushadze–Tye hep-th/9605221,
  9607138, 9610106, 9512156; KSTV hep-th/9710149; AFIU hep-th/9410206, 9508033; Erler hep-th/9602032; CCHL
  hep-ph/9501361; Cleaver hep-th/9708023; Font–Ibáñez–Quevedo NPB 345 (abstract only); Lewellen NPB 337 (abstract
  only).
- **CFT:** Dienes–Faraggi–March-Russell hep-th/9510223 §6; Lerche–Schellekens–Warner Phys. Rep. 177 §5, §7;
  Borisov–Halpern–Schweigert hep-th/9701061; Bantay hep-th/9708120; Birke–Fuchs–Schweigert hep-th/9905038;
  Coquereaux–Schieber 0710.1397; DMNO 1009.2117; Kong–Runkel 0708.1897; Fuchs–Schweigert hep-th/9908025;
  Halpern–Obers hep-th/0203056; Kumar–Sharma 1606.00791; Cordova–García-Sepúlveda 2312.16317.
- **Spin and gauge in heterotic strings:** Boyle Smith–Lin–Tachikawa–Zheng 2303.16917; Basile–Debray–Delgado–Montero
  2310.06895; Fraiman–Graña–Parra De Freitas–Sethi 2307.13745; McInnes hep-th/9906059; Blum–Dienes hep-th/9707160;
  Font–Hernández hep-th/0202057; Angelantonj–Florakis–Leone 2301.13702; Angelantonj–Florakis–Leone–Perugini
  2407.09597; Parra De Freitas 2402.15562; Kaidi 2010.10521; "Heterotic Ouroboros" 2604.22915.
- **Schellekens**, PLB 237 (1990) 363, known through DFM §6.1 (L-secondary).

