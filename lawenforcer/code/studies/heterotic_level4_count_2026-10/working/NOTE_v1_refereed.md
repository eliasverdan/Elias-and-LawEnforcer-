# The higher-level heterotic count under strict K2 (16 October 2026)

*Exploratory, not pre-registered. Commissioned by another session of 16 Oct to run the feasibility count the record
leaves open: `../gauge_bundle_mechanisms_2026-10-14/NOTE.md` §5, row "Higher-level heterotic PS (k ≥ 4)" (prior about
10 %), and `../dynamics_blueprint_2026-10/SPEC.md` K2, "OPEN but EMPTY, K2 status unknown". Strict K2 is the author's
decision of 16 Oct (SPEC §0). Scripts and their `*_run1_output.txt` logs sit next to this note; the three
literature reports are in `working/`. Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md, SPEC.md or the
blueprint, and nothing is committed.*

Tags:
- **[C]** computed here, exact rational arithmetic; the script and section are named.
- **[A]** short algebra or an argument done here.
- **[R]** from the record; the file and section are cited.
- **[L]** literature, located and read as the `working/LIT_*.txt` report says. "Summary" means abstract or search
  summary only.
- **[I]** inference. **[S]** speculation.

Aliases: K2N = `../k2_uv_screen_2026-10-11/NOTE.md`; LITC = `../k2_uv_screen_2026-10-11/LIT_C_levels.txt`;
CGB = `../dynamics_options_2026-10-13/working/C_gauge_bundle.txt`; GBM = `../gauge_bundle_mechanisms_2026-10-14/NOTE.md`;
SPEC = `../dynamics_blueprint_2026-10/SPEC.md`; HC = `hl_count.py`; HR = `hl_realisations.py`.

## 0. Short answer

**Verdict: CLOSED.** The higher-level heterotic Pati–Salam class does not meet the specification under strict K2,
and with it no known string route does. The class closes in two layers.

1. **The level-4 class closes in every construction, by level matching** [A, C: HC C1–C4; checked on seven 10D
   strings, HC C2, and in free fermions, HC C3].
   - Strict K2 makes (−1)^F equal to c on every state. c = −1 ∈ SU(4) is measured by the simple current
     J₄² = (k₄, k₄) of SU(4)_{k₄}, of weight k₄/2. A heterotic string can identify (−1)^F with a central element
     only through a current of weight 1/2 mod 1. So **k₄ must be odd.**
   - The Pati–Salam quotient (every state a G_PS representation) adds kL + kR ≡ 2 (mod 4). With left–right parity
     (kL = kR, from K1) **all three levels must be odd**.
   - Equal level 4 is excluded, and so is the (3,4) choice of K2N-G3 with kL = kR. The record's SU(4)₄ ⊂ SO(15)₁
     route falls with them.
   - By-product at level one: strict K2 forces a tachyon, a (6,1,1) and a (1,2,2) at h = 1/2.
   - The criterion behind this is the lowest weight of the current measuring z. In all seven 10D strings checked,
     there is a tachyon exactly when that weight is 1/2. That includes (E7×SU(2))², where z = (−1, −1) spans the
     two SU(2)s and the weight is 1/4 + 1/4. The tachyon-free SO(16)×SO(16) needs the hidden half that lifts it to
     3/2.
2. **The odd levels that strict K2 allows close in every realisation family the literature uses** [C: HR R1–R4;
   L: `working/LIT_A_embeddings.txt`].
   - Free fermions realise only levels 1, 2, 4, 8 (CCHL §3.2, Erler, Cleaver). So a free-fermionic Pati–Salam
     model under strict K2 sits at k₄ = 1, which is tachyonic and has no admissible breaking.
   - The odd levels need bosonic asymmetric orbifolds: permutations of identical factors (Kakushadze–Tye), triality
     (SU(3)₃ ⊂ SO(8)₁, hence SU(2)₃), or inner and fermionic multiplicity-space constructions.
   - In all of them the (10,1,3) is never massless:
     - the 10 of SU(4)_{odd} has weight ≥ 3/4;
     - the SU(2)_{odd} triplet has weight ≥ 3/8, or ≥ 2/5 (its primary) at level 3.
     So h(10,1,3) ≥ 9/8 with kL = kR. The record's bare primary weights (13/14 at (3; 5, 5), 11/14 at equal
     level 5) are not reached.
   - Equal level 5, the smallest equal level strict K2 allows, also exceeds the free-field budget: its diagonal
     parents need central charge 25 > 22.
   - The only level sets that reach h(10,1,3) ≤ 1 have kL ≠ kR (for example (3; 2, 8)), and they reach exactly 1
     with no slack. They break K1's left–right parity, so they are outside the specification.
3. **The record's two named embeddings** [C: HR R0].
   - SU(4)₄ ⊂ SO(15)₁ cannot be realised as an orbifold. The commutant of the adjoint su(4) is the scalars, so no
     automorphism of so(15) other than the identity fixes su(4), and no orbifold breaks SO(15) to SU(4)₄.
   - Its modules carry only even-quadrality irreps: [000], [210], [012], [040]; [101], [400], [121], [004]; and
     twice [111] (Coquereaux–Schieber). So there is no 4 and no 10 at all.
   - SU(2)₄ ⊂ SU(3)₁ works. Dienes–March-Russell §5.1 give it; Kakushadze–Tye built it in an N = 2 model
     (hep-th/9512156 §5); the orbifold's structure is Birke–Fuchs–Schweigert hep-th/9905038 §3.5. The triplet sits at
     1/3 and the doublet at 1/8, both at their primary weights. But level 4 is even, which strict K2 with left–right
     parity excludes.
4. **K2′, recorded as secondary information only** [C: HR R5].
   - A hidden central h lifts the parity condition: a hidden current of weight 1/2 mod 1 does the job.
   - Equal level 4 still fails in every family checked: h(10,1,3) ≥ 49/48 with SU(6)₁² ⊃ SU(4)₄ and SU(3)₁ ⊃ SU(2)₄,
     and ≥ 9/8 diagonally.
   - (k₄; kL, kR) = (4; 8, 8) reaches 15/16, using central charge 18 of 22. It has g₄² = 2g₂² at the string scale
     (tree level). And K2′ is Martin's generic gauged matter parity (GBM §3), so this does not reopen the route for
     the specification.
5. **What remains outside the count.** Each item is unbuilt, and none is a known string route:
   - interacting worldsheet CFTs (WZW, coset or Gepner-type factors) at odd levels;
   - bosonic orbifolds outside the four families checked: exceptional parents, or PS currents completed by
     twisted-sector states, as CCHL do for SO(10)₂ in free fermions;
   - left–right asymmetric levels, which give up K1.
   - The literature has no Pati–Salam model above level one, no SU(4) at level 3, 4 or 5, no SU(2)₅, and no
     non-supersymmetric 4D model above level one with a computed spectrum (`working/LIT_A_embeddings.txt` (b), (d)).

## 1. The question, and where the record leaves it

- **The open row** [R: GBM §5]: "Feasibility count, 2–3 days: with SU(4)₄ ⊂ SO(15)₁ and SU(2)₄ ⊂ SU(3)₁, does the
  central-charge budget (c = 23/2 for the PS factors) and the twisted-sector weights leave room for a hidden h, three
  chiral 16s and a massless (10,1,3) with h = +1? If not, the class closes, and with it every known string route".
  The brief adapts this to strict K2: no hidden h at all.
- **The record's numbers** [R: K2N §2 G3; LITC C1(a)]:
  - h(10,1,3) = 5/4, 73/70, 43/48 at equal levels 2, 3, 4, from the primary weights C₂/(k + h∨);
  - the smallest unequal choice (k₄, kR) = (3, 4), h = 41/42;
  - c(PS₄) = 23/2 within the internal budget of 22.
  HC C0 reproduces all of them exactly.
- **Why level > 1** [R: K2N G2, G3; SPEC K2]. Under strict K2 every elementary PS → SM Higgs is the (10,1,3) or
  larger, and at level one the only PS → SM Higgs is the (4̄,1,2), which K2 forbids.
- **The record's suggestion** [R: LITC C1(e) [I]; CGB §3 C3]. Realise PS₄ through SU(4)₄ ⊂ SO(15)₁ and
  SU(2)₄ ⊂ SU(3)₁, conformal embeddings with no wasted central charge. Neither the families nor the (10,1,3) sit in
  their untwisted modules, so both would have to come from twisted sectors.
- **What strict K2 asks** [R: SPEC K2; K2N §0]: (−1)^{2s}·c = +1 on every state at every mass, with
  c = exp(3πi(B−L)), and the symmetry group (Spin(1,3) × G_PS)/⟨(−1, c)⟩. So every state is a G_PS representation,
  bosons have c = +1 and fermions c = −1, and no hidden factor enters.

## 2. Method

**Premises.** They are standard for perturbative heterotic strings; §9 lists what they leave out.
- **P1.** A four-dimensional heterotic string in light cone. The internal central charges are (c_L, c_R) = (22, 9),
  and physical states obey h_L − 1 = h_R − 1/2, so h_L − h_R ∈ 1/2 + ℤ.
- **P2.** The Pati–Salam currents are left-moving (the bosonic side), at levels (k₄, kL, kR).
- **P3.** The spectrum is a consistent modular-invariant theory. Its physical states are L_phys = L_even × (1; ψ):
  a modular-invariant bosonic theory L_even, shifted on the right by the transverse fermion ψ^μ (weight 1/2). It is
  maximal: a field local with respect to the whole spectrum belongs to it.
  - For free fields this is self-duality of the covariant lattice: Lerche–Schellekens–Warner, Phys. Rep. 177, eqs.
    (5.29), (5.45), (5.46).
  - For simple currents it is Schellekens' theorem: a simple-current field local with respect to everything in a
    modular-invariant spectrum belongs to it (PLB 237 (1990) 363, as stated in Dienes–Faraggi–March-Russell
    hep-th/9510223 §6.1, eqs. (6.1)–(6.2)).
  - In general it is the Lagrangian-algebra property of a full CFT's spectrum (DMNO 1009.2117 Lemma 3.15,
    Rem. 4.3). The step "an invertible object braiding trivially with a Lagrangian algebra lies in it" is [I], a
    short argument from these (`working/LIT_B_cft.txt` items 2–3).
- **P4.** Spacetime fermion number is the monodromy of ψ^μ: +1 on the NS sector, −1 on the R sector.

**What "realisation" means** [L: `working/LIT_A_embeddings.txt` §1.1, §3, §7, §8 (a)–(b); A].
- **The literature.**
  - Dienes–March-Russell's criterion is a GSO "dimensional truncation" of a level-one simply-laced parent H₁, plus
    an adjoint-to-adjoint rule. They leave open whether the projections exist (their §1.2, §9).
  - The builders keep the states invariant under a permutation of identical factors, which they call the outer
    automorphism (Kakushadze–Tye, KSTV §I, AFIU §5), or under triality (SU(3)₃ ⊂ SO(8)₁, Kakushadze–Tye
    hep-th/9607138 §IV), or under a reflection (SU(2)₄ ⊂ SU(3)₁, Kakushadze–Tye hep-th/9512156 §5).
- **The fixed-algebra lemma** [A, elementary; no source states it, LIT_A (a)].
  - When G_k is the Γ-invariant part of the parent's currents, every element of Γ fixes g pointwise, so it lies in
    the centraliser of g in Aut(h).
  - If that centraliser acts trivially on h, no orbifold reduces H₁ to G_k. HR R0 applies this.
- **Its limit.** Chaudhuri–Chung–Hockney–Lykken's chiral SO(10)₂ model takes most of its gauge bosons from twisted
  sectors (CCHL §4.1). So "untwisted fixed subalgebra" is not general. But CCHL's own root condition limits
  free-fermionic levels to 1, 2, 4, 8 (§3.2; also Erler, and Cleaver for SO(10)₃). Under strict K2 that leaves
  free-fermionic Pati–Salam only at k₄ = 1, so the limit matters only for bosonic orbifolds.
- **Four realisation families are checked.** They include every higher-level bosonic construction LIT_A located:
  - **P, permutation.** k isomorphic level-one blocks permuted by Γ: the diagonal embeddings, Kakushadze–Tye's level
    3, and Dienes–March-Russell's SU(2)₄ ⊂ SU(3)₁ used blockwise.
  - **T, triality.** SU(3)₃ ⊂ SO(8)₁ under a fixed-point-free ℤ₃ of triality class, and its regular level-3
    subgroups (SU(2)₃ × U(1), Kakushadze–Tye). The analogous adjoint embeddings SU(4)₄ ⊂ SO(15)₁ and
    SU(5)₅ ⊂ SO(24)₁ have no automorphism to use [C for SO(15): HR R0; A for SO(24): −1 ∈ SO(24) acts trivially].
  - **I, inner.** SU(N)_k ⊂ SU(Nk)₁ through ℂ^N ⊗ ℂ^k, with Γ ⊂ SU(k) acting irreducibly on ℂ^k.
  - **F, fermionic.** SO(6)_k ⊂ SO(6k)₁ through 6 ⊗ ℝ^k, with Γ ⊂ O(k). For SU(2):
    SU(2)_k × Sp(2k)₁ ⊂ SO(4k)₁ (conformal), with Γ ⊂ Sp(2k).

**Arithmetic.**
- Everything is exact (Python `fractions`, no floats in any test).
- Weights are h = C₂/(k + h∨), with C₂(adjoint) = h∨.
- The ground energy of an n-cycle twisted sector of a permutation orbifold is (c/24)(n − 1/n), and a state of cover
  weight H in that sector has weight H/n + (c/24)(n − 1/n). Source: Borisov–Halpern–Schweigert hep-th/9701061
  eqs. (2.25), (3.2), with one substitution, and Bantay hep-th/9708120. It agrees with Kakushadze–Tye's
  E_L = −2/9 for their ℤ₃ (hep-th/9610106 App. A eq. (8)) (`working/LIT_B_cft.txt` item 4; LIT_A §3.2).
- Simple-current weights and monodromies: Dienes–Faraggi–March-Russell eqs. (6.6)–(6.8), and Fuchs–Schweigert
  hep-th/9908025 §15.2 for SU(2)_k (`working/LIT_B_cft.txt` item 1).
- Lattice weights are projected norms; fermion twists add β²/2 per complex fermion.
- The lower bounds take the minimum over all sectors and all module classes independently, so they are valid for any
  model built in a family.

**Not computed.** A full modular-invariant model, family multiplicities, and the vacuum. None is needed for the
verdict, because the count closes before them (§5).

## 3. The level-matching theorem

**Statement** [A]. Assume P1–P4. Let z be a central element of a left-moving gauge factor, measured by the simple
current J_z of the left chiral algebra. Suppose (−1)^F = z on every state. Then:
- (i) h(J_z) ≡ 1/2 (mod 1);
- (ii) the physical spectrum contains (J_z ; right-moving NS vacuum). This is a spacetime scalar with
  α′m²/4 = h_min − 1, where h_min is the lowest weight of the J_z module of the extended chiral algebra. It is a
  tachyon iff h_min = 1/2. The module contains every current that measures z: they differ by currents in the
  algebra.

**Proof** [A].
- (a) Every element a of the bosonic left chiral algebra A appears in the physical state (a; ψ^μ), which is a
  spacetime boson. Since (−1)^F = z, z = +1 on it. So z acts trivially on A.
- (b) A symmetry that is trivial on A acts on each A-module by a phase compatible with fusion. Such a phase is the
  monodromy with a unique simple current J_z. For z = c ∈ SU(4)_{k₄}: c acts as (−1)^{|λ|} on every integrable irrep
  λ [C: HC C1]. That is the monodromy of J₄² = (k₄, k₄), which is local with respect to A by (a). So J_c is the
  A-module induced from J₄² ⊗ 1, and every weight in it is ≡ h(J₄²) = k₄/2 (mod 1) [C: HC C1].
- (c) (−1)^F = z on L_phys says that (J_z; ψ) braids trivially with L_even. By maximality (P3), (J_z; ψ) ∈ L_even.
  Since L_even is bosonic, h(J_z) − 1/2 ∈ ℤ. That is (i).
- (d) Fusing (J_z; ψ) with the shift (1; ψ) puts (J_z; 1) in L_phys, which is (ii). Its lowest state has
  h_L = h(J_z), h_R = 0.

**Strict K2 in Pati–Salam** [A, C: HC C1, C4].
- z = c, and h(J_c) = k₄/2. So **(i) holds iff k₄ is odd.**
- Every state a G_PS representation means the quotient current J₄²·J_L·J_R has trivial monodromy on the whole
  spectrum. By the same maximality it lies in A, so k₄/2 + kL/4 + kR/4 ∈ ℤ.
- With k₄ odd, that gives **kL + kR ≡ 2 (mod 4)**. With kL = kR, **kL = kR is odd**.
- The J_c module contains (J₄²; 1; 1) at h = k₄/2 and (1; J_L; J_R) at (kL + kR)/4. Its lowest weight is 1/2 only
  for k₄ = 1 or kL = kR = 1.

**Checks** [C].
- **Ten dimensions, seven strings** (HC C2).
  - Partition functions: the five of K2N's `k2_heterotic_10d.py`, plus SO(8)×SO(24) (Blum–Dienes hep-th/9707160
    eq. (6.7)) and (E7×SU(2))² (AFLP 2407.09597 eq. (2.17)), as located in `working/LIT_C_spin_gauge.txt` 1.9.
  - Results:
    - a central z with (−1)^F = z exists exactly when the class (J_z; O8) is a term of Z;
    - h(J_z) = 1/2 mod 1 for every solution;
    - the tachyon is present exactly when the lowest weight over the solutions is 1/2;
    - conversely, every O8 class measures (−1)^F.
  - The pattern this exposes:
    - SO(16)×E8, SO(32), SO(8)×SO(24): z = −1 in one Spin(2n), J_z the vector (or the SO(8) spinor) at 1/2, tachyonic.
    - (E7×SU(2))²: z = (−1, −1) in the two SU(2)s, J_z = (2,1;2,1) at 1/4 + 1/4 = 1/2, tachyonic. So "z inside one
      simple factor" is not the criterion; the weight is (LIT_C 1.8(c) makes the same point).
    - SO(16)×SO(16): J_z = (V16, C16). Its hidden half C16 lifts h to 3/2. This is K2N §3's (ε, εω): the hidden h is
      exactly what removes the tachyon.
    - Supersymmetric strings: there is no O8 term, hence no z.
  - Literature consistency [L: LIT_C 1.1, 1.4]:
    - Boyle Smith–Lin–Tachikawa–Zheng (2303.16917, Table 2): the number of tachyons equals the number of free
      Majorana–Weyl fermions, which rotate under SO(n_f); in the reading of LIT_C [I] there, (−1)^F = −1 ∈ Spin(n_f).
      That is the case h(J_z) = 1/2, with J_z the vector of SO(n_f)₁.
    - Fraiman–Graña–Parra De Freitas–Sethi (2307.13745 eq. (3.25)): non-chiral matter ⟺ tachyons.
- **Free fermions** (HC C3, 2000 random bases):
  - the NS state ψ̄^a_{−1/2}|0⟩ (h_L = 1/2, h_R = 0) survives every GSO projection whenever each basis vector has the
    same periodicity on ψ^μ and ψ̄^a, i.e. under strict K2. The NS projection has no free phase, so no choice of
    phases removes it;
  - under FMP's K2′ identity (ψ̄¹, φ̄⁵, φ̄⁷) it is projected out exactly when a basis vector is odd on the hidden pair,
    and the three-fermion state at h = 3/2 survives instead.
  - C3b [A]: the all-periodic vector 1 is in every basis. On it the identity reads 1 = (number of fermion groups)
    mod 2, which is the parity condition in free-fermion form.

**Consequences.**
- **Level one** [A, C]. Strict K2 forces a (6,1,1) and a (1,2,2) tachyon, at h(6 of SU(4)₁) = 1/2 and
  h((2,2) of SU(2)₁²) = 1/2. These are the lowest states of the J_c module, and no projection removes them. This
  adds to K2N-G3: at level one strict K2 allows no admissible breaking, and the theory is also tachyonic.
- **The record's level-4 class** [C: HC C4]. Equal level 4 has h(J₄²) = 2, so it is excluded. (3,4) with kL = kR = 4
  passes the parity of k₄ but fails the quotient: 3/2 + 1 + 1 = 7/2 ∉ ℤ. Both are excluded in every construction,
  free-field or interacting, because the theorem uses only P1–P4.

## 4. The levels strict K2 allows [C: HC C4]

| (k₄; kL, kR) | PS quotient | strict K2 (k₄ odd) | h(10,1,3), primary | note |
|---|---|---|---|---|
| (4; 4, 4) | yes | **no** (h(J₄²) = 2) | 43/48 | the record's equal level 4 |
| (3; 4, 4) | **no** (7/2) | yes | 41/42 | K2N-G3's (3,4), kL = kR |
| (4; 3, 3) | no | no | 77/80 | LITC |
| (5; 2, 2) | no | yes | 1 | LITC |
| (5; 3, 3) | yes | yes | 9/10 | allowed |
| (3; 5, 5) | yes | yes | 13/14 | allowed |
| (5; 5, 5) | yes | yes | 11/14 | smallest allowed equal level |
| (7; 3, 3) | yes | yes | 89/110 | allowed |

- Every allowed set (levels ≤ 12, h ≤ 1, c ≤ 22) has k₄ odd and kL + kR ≡ 2 (mod 4). With kL = kR, all three levels
  are odd.
- **Equal levels** (g₄ = gL = gR at the string scale, at tree level): k = 5 is the smallest allowed, not 4. c(PS₅) =
  265/21 ≈ 12.6.
- **Central charge** never excludes a set: c(PS) < 15 + 3 + 3 = 21 at any levels. The budget bites only through the
  realisations (§5, §6).

## 5. Realisations at the allowed levels [C: HR]

**R0, the record's two embeddings.**
- **SU(4)₄ ⊂ SO(15)₁ is not realisable as an orbifold.**
  - The commutant of ad(su(4)) in gl(15, ℝ) has dimension 1 (exact Gaussian elimination). An automorphism of so(15)
    that fixes su(4) pointwise is therefore ±1, and −1 ∉ SO(15) = Aut(so(15)).
  - So the 45 + 45̄ currents of Λ²(15) = 15 + 45 + 45̄ always survive (decomposition computed).
  - The SO(15)₁ modules branch as follows (Coquereaux–Schieber 0710.1397 §3.1 eq. (9), `working/LIT_B_cft.txt`
    item 5):
    - identity → [000] + [210] + [012] + [040], at h = 0, 1, 1, 2;
    - vector → [101] + [400] + [121] + [004], at h = 1/2, 3/2, 3/2, 3/2;
    - spinor → 2 × [111], at h = 15/16.
  - Computed here: the grade ≤ 1 content (Λ²(15) above; the spinor as 2 × 64, Kostant's ρ irrep, weight by weight),
    and the weights of every listed irrep mod 1. All have even quadrality, so c = +1 on every state, and no 4 and no
    10 occurs.
  - The record's "both would have to come from twisted sectors" (LITC C1(e)) is sharper than stated: there are no
    twisted sectors to use, because no automorphism exists.
- **SU(2)₄ ⊂ SU(3)₁ works** (control).
  - The commutant of spin-1 so(3) in gl(3) is the scalars. Complex conjugation fixes so(3) and acts as −1 on the 5,
    so the Chevalley orbifold leaves SU(2)₄.
  - The triplet sits at 1/3 (the 3 of SU(3)₁) and the doublet at 1/8 (the twisted sector), both at their primary
    weights.
  - The twisted sector is χ_{1/2} + χ_{3/2}, as in Birke–Fuchs–Schweigert §3.5, Table 1. This is checked here by
    q-expansion (`hl_twisted_check.py`).
- The same lemma rules out other conformal embeddings that are absent from the record:
  - SO(10)₄ ⊂ SU(16)₁ (listed by Dienes–March-Russell, eq. (7.18) item 4 and table (7.24), with no mechanism given),
    SU(5)₃ ⊂ SU(10)₁ and SU(4)₃ × SU(3)₄ ⊂ SU(12)₁. In each the commutant is the scalars and the representation is
    not self-conjugate, so no outer automorphism helps [A; LIT_A (a) reaches the same reading].
  - Diagonal subalgebras of inequivalent blocks (for example SU(2)₅ ⊂ SU(2)₄ × SU(2)₁ ⊂ SU(5)₁ through 5 = 3 + 2):
    the centraliser preserves each block, so the fixed algebra contains both factors separately [A].
- SO(5)₁ ⊃ SU(2)₁₀ (spin 2): the commutant is the scalars and B2 has no outer automorphism, so it is not reducible
  either [C: HR R0].
- **Consequence for odd levels** [A]. An index that is an odd prime (3, 5, 7) can come from three places only:
  - isomorphic index-one blocks permuted transitively (family P);
  - a ℂ^k or ℝ^k multiplicity space (families I, F);
  - a single block whose fixed algebra has the right index. The one instance found is triality, which gives
    SU(3)₃ ⊂ SO(8)₁ and, by restriction, SU(2)₃ with SO(8)'s 8 = 3 + 2 + 2 + 1 (family T).
  The evidence that nothing else exists:
  - No classical irrep of su(4) or su(2) has Dynkin index 3 or 5 (T(6) = 1, T(10) = 3 but complex, T(15) = 4; spin j
    has index 2j(j+1)(2j+1)/3 ∈ {1, 4, 10, …}).
  - Reducible mixtures fall under the inequivalent-blocks bullet above.
  - Dynkin's S-subalgebra tables have no A3 of index 3 or 5 in E6, E7 or E8 [I; not checked line by line].

**R1–R3, the lowest weights.** Each row is the minimum over all twisted sectors and module classes of the family.

| factor | family (parent c) | 10 or triplet: min h | primary | 4 or doublet: min h |
|---|---|---|---|---|
| SU(4)₃ | P: 3 × SU(4)₁ (9) | **3/4** | 9/14 | 3/8 |
| SU(4)₅ | P: 5 × SU(4)₁ (15) | **3/4** | 1/2 | 3/8 |
| SU(4)₇ | P: 7 × SU(4)₁ (21) | **3/4** | 9/22 | 3/8 |
| SU(4)₃, SU(4)₅ | I: SU(12)₁, SU(20)₁ | ≥ 3/4 (analytic; grid 3/4, 189/250) | 9/14, 1/2 | — |
| SU(4)_k | F: SO(6k)₁, Γ ⊂ O(k) | 3/4 | — | — |
| SU(4)₄ | P: 2 × SU(6)₁, Chevalley + swap (10) | 11/16 | 9/16 | odd-quadrality sectors |
| SU(2)₃ | P: 3 × SU(2)₁ (3) | **7/16** | 2/5 | 3/16 |
| SU(2)₃ | T: SO(8)₁ triality (4) | ≥ 2/5 (primary bound; not enumerated) | 2/5 | — |
| SU(2)₅, SU(2)₇ | P: 5, 7 × SU(2)₁ | **3/8** | 2/7, 2/9 | 3/16 |
| SU(2)₃, SU(2)₅ | I: SU(6)₁, SU(10)₁ | ≥ 1/2 (analytic; grid 1/2, 64/125) | 2/5, 2/7 | — |
| SU(2)_k, k = 3–5 | F: SO(4k)₁ ⊃ SU(2)_k × Sp(2k)₁, Γ ⊂ Sp(2k) | 1/2 (β grid 1/48) | — | — |
| SU(2)₄ | P: SU(3)₁, Chevalley (2) | 1/3 | 1/3 | 1/8 |
| SU(2)₈ | P: 2 × SU(3)₁ (4) | 1/4 | 1/5 | 1/8 |
| SU(2)₄, SU(2)₈ | P: 2, 4 × SO(3)₁ | 11/32, 1/3 | 1/3, 1/5 | 3/16 |

- **Why 3/4 for the 10** [A].
  - A 10 needs two fundamentals. In family P the cheapest 4 costs 3/8, on an untwisted copy or on a 2-cycle,
    since (n + 2/n)/8 ≥ 3/8. A single cover carrying the 10 costs 3/(2n) + (n − 1/n)/8 ≥ 5/6.
  - In family I the weight is |w|²/(2k) plus half the summed squared distances of a twist θ to the cosets of
    A_{k−1}*. The weighted two-point bound gives 3/(2k) + (3/8)·2(k−2)/k = 3/4 for every k.
  - In family F, two periodic 6-plets cost 3/8 each. The alternative, three twisted excitations, costs
    3β² + 3(1/2 − β) ≥ 3/4.
- **Why 3/8 for the SU(2)_{odd} triplet** [A].
  - Two doublets, each cheapest on a 2-cycle at 3/16. A single cycle costs 1/n + (n − 1/n)/24 ≥ 2/5.
  - Family I gives 1/k + (k−2)/(2k) = 1/2 for every k.
  - Family F gives 1/2: two periodic pairs at 1/4 each, or twisted excitations costing β² + 1/2 − β ≥ 1/4 per unit
    of J3 = 1/2.
  - Other blocks give even indices only: SO(3)₁ has index 2, SU(3)₁ index 4, and SO(5)₁ (index 10) is not reducible
    by the lemma. The exception is level 3, through triality (family T). Its triplet is not enumerated here; the
    bound used is the primary, 2/5, which already suffices because 3/4 + 2/5 = 23/20 > 1.

**R4, the (10,1,3) at every allowed level set** (k₄ odd ≤ 7, kL, kR ≤ 16, quotient satisfied, primary h ≤ 1).
- **kL = kR (K1):** every set has bound > 1. The minimum is 9/8: (3; 5, 5) with parent c = 19, (5; 5, 5) with 25,
  and so on.
  - (5; 3, 3) gives 19/16 in family P (parent c = 21), and ≥ 23/20 with SU(2)_R from triality (parent c = 22).
  - Only (3; 5, 5) and (5; 3, 3) fit c ≤ 22.
- **kL ≠ kR:** the sets with bound ≤ 1 are exactly those with kR ≡ 0 (mod 4), kR ≥ 8, and kL ≡ 2 (mod 4). Every one
  reaches **exactly 1**: 3/4 (two untwisted 4s) + 1/4 (two Chevalley-twisted SU(3)₁ doublets) + 0 for everything
  else. The cheapest is (3; 2, 8), with parent c = 29/2.
  - These sets break left–right parity: gL² = 4 gR² at tree level for (3; 2, 8), and no automorphism exchanges
    SU(2)_L with SU(2)_R.
  - K1 keeps left–right parity, and the record's m_R ≈ 4.5 × 10¹³ GeV is fixed by parity matching. So they are
    outside the specification.

## 6. The budget, and the three families

- **Central charge of the parents** [C: HR R1, R4].
  - (3; 5, 5) needs 9 + 5 + 5 = 19 of the 22 internal units, leaving 3 for the hidden sector, the U(1)s and whatever
    structure three families need.
  - (5; 3, 3) needs 21, leaving 1.
  - Equal level 5 needs 25 in family P; family I needs SU(20)₁, c = 19, for SU(4)₅ alone. **Equal levels therefore
    have no free-field realisation under strict K2.**
  - So the budget the brief asked about is not the binding constraint at level 4, where c(PS₄) = 23/2. It binds at
    the odd levels strict K2 forces.
- **The families** [C: HR R1].
  - The (4,2,1) and (4̄,1,2) reach 3/8 + 3/16 = 9/16 in family P, so the families are not weight-obstructed. Their
    fermion character c = −1 is automatic.
  - Three generations are a multiplicity question about twisted-sector fixed points, which this count cannot
    decide (`working/LIT_A_embeddings.txt`).
  - It is moot: the (10,1,3) fails first.
- **The (10,1,3) with h = +1** of GBM §5's wording: under strict K2 there is no h. The condition becomes the
  parity theorem of §3.

## 7. K2′, recorded as secondary information only [A, C: HR R5]

- **Level matching.** With a hidden central h, J_z = J_c ⊗ J_h and h(J_h) ≡ 1/2 − k₄/2 (mod 1).
  - At k₄ = 4 any hidden current of weight 1/2 mod 1 does it (for example the vector of a hidden SO(2n)₁).
  - The module then starts at 5/2 or above, so it gives no tachyon.
  - This is how SO(16)×SO(16) evades its tachyon (§3 checks).
- **Masslessness of the (10,1,3) at even k₄.**
  - (4; 4, 4): ≥ 49/48 with 2 × SU(6)₁ ⊃ SU(4)₄ and SU(3)₁ ⊃ SU(2)₄; ≥ 9/8 diagonally. The record's equal level 4
    fails even under K2′ in the families checked, by 1/48.
  - (4; 8, 8): 11/16 + 1/4 = 15/16 ≤ 1, with parent c = 18 (2 × SU(6)₁ and 2 × SU(3)₁ for each SU(2)), leaving 4
    for the hidden current and the rest.
  - (2; 8, 8): exactly 1.
- **What (4; 8, 8) would cost** [A, I].
  - Tree level gives k₄g₄² = k₂g₂², so g₄² = 2g₂² at the string scale. The record's g₄ = gL = gR at
    Λ ≈ 1.35 × 10¹⁵ GeV (SPEC J1) would have to come from running and thresholds. That is CGB's test C1, never run.
  - Three families, the vacuum and the hidden sector are all unbuilt.
- **Status.** K2′ is Martin's gauged matter parity, which generic models satisfy (GBM §3; SPEC K2). So this window
  does not reopen the route for the specification. It is recorded so that a later change of the K2 decision has
  the number ready.

## 8. What this changes in the record (proposed; none applied)

1. **SPEC K2, consequences under strict K2.** Replace "At Kac–Moody level one there is no admissible elementary
   breaking. The (10,1,3) is massless only at equal levels k ≥ 4; the smallest unequal choice is (3,4) (K2N-G3)"
   with:
   - strict K2 requires k₄ odd and kL + kR ≡ 2 (mod 4), so with left–right parity all levels are odd (this note §3);
   - at level one strict K2 is also tachyonic;
   - equal level 4 and (3,4) with kL = kR are excluded in every construction;
   - at the allowed levels every free-field realisation gives h(10,1,3) ≥ 9/8 (§5).
2. **SPEC K2, "What strict K2 leaves".** The higher-level heterotic item changes from "OPEN but EMPTY, K2 status
   unknown" to CLOSED (this note). "Strict K2, together with J2 and a stable vacuum, leaves no known string class"
   then holds without the open caveat. The residue (interacting CFTs, exotic parents, kL ≠ kR) goes in a "not
   covered" clause.
3. **GBM §5**, row "Higher-level heterotic PS (k ≥ 4)": done 16 Oct, CLOSED. Same for CGB §1 row 27, the options
   note's addendum line on C1 and C3, and the blueprint NOTE §8 line "Outside the doors".
4. **K2N.**
   - §8 table row "higher-level heterotic PS (k ≥ 4)": K2 axis EXCLUDED at even k₄ (§3); J2 axis ABSENT in
     free-field realisations at odd k₄ (§5); overall CLOSED.
   - §2 G3: note that the primary weights are lower bounds, which the realisations do not reach.
   - §3 "Meaning": add that in a 10D string with central (−1)^F = z, the tachyon is present exactly when the
     current measuring z has weight 1/2 (seven strings, this note §3), and that the hidden h is what lifts it in
     SO(16)×SO(16).
   - §3 "Not verified": the SO(8)×SO(24) and (E7×SU(2))² partition functions are now located and checked (HC C2).
5. **LITC C1(e) [I].** The line "SU(4)₄ ⊂ SO(15)₁ … realises PS₄ with no wasted central charge at all" gets a
   pointer to §5 R0: no orbifold realises it.
6. **Optional, for the write-up.** The level-one statement "strict K2 ⟹ tachyon" and the parity theorem are short.
   They could join the restatement's UV-filter remark after the novelty check in §9.

## 9. Not verified, and the scope of the verdict

- **The maximality premise (P3)** is used in its general form (Lagrangian algebra). It is checked here only on the
  seven 10D theories and on free fermions (HC C2, C3). Non-rational points are covered by the lattice form
  for the abelian parts; the conclusion depends only on h(J₄²) mod 1, which moduli do not change [A].
- **z must be a central element of a left-moving current algebra.** The E8₂ string, where (−1)^F involves the outer
  automorphism exchanging the E8s and lies in no gauge group, is outside the theorem (LIT_C 1.5, 1.8). Strict K2
  puts z = c inside SU(4), so this premise is part of K2 itself.
- **Right-moving gauge factors** (P2) are not covered. For a right-moving SU(4) super-current algebra the same
  parity condition follows from the bosonic level k − 4 ≡ k (mod 2) [A], but this is not checked.
- **The realisation families** are four, P, T, I and F (§2). The family-T triplet is bounded by its primary weight,
  not enumerated. Not covered:
  - exceptional parents (Dynkin's tables read for A3 of index 3 or 5 [I], not line by line);
  - bosonic orbifolds in which some PS currents come from twisted sectors. CCHL's free-fermionic SO(10)₂ shows
    the mechanism is real, but free fermions give only levels 1, 2, 4, 8, which strict K2 rules out above level
    one;
  - interacting worldsheet CFTs.
  The free-field no-go of Dienes–March-Russell for SO(10) above k = 4 has the same scope (LITC C1(b)).
- **The fixed-algebra lemma** is elementary but stated by no source located (LIT_A (a)). The literature's own
  criterion (GSO truncation plus adjoint-to-adjoint, Dienes–March-Russell) leaves realisability open.
- **Hand-coded data.**
  - The Chevalley-twisted SU(3)₁ content (j = 1/2 at 1/8 and j = 3/2 at 5/8, ground degeneracy 2) is now [C].
    `hl_twisted_check.py` matches the twisted-boson character with χ_{1/2} + χ_{3/2} of SU(2)₄ through q^{39/2}.
    Integer spins cannot occur, since their weights are 0 or 1/3 mod 1 and every twisted weight is 1/8 mod 1/2.
  - That the Chevalley-twisted SU(6)₁ sectors carry odd quadrality only is [I].
- **Argued, not computed.** The fixed-algebra lemma for SO(10)₄ ⊂ SU(16)₁ and SU(4)₃ × SU(3)₄ ⊂ SU(12)₁ (complex
  representations) is [A] only.
- **Grids.** The family-I grids at k = 5 are coarse (step 1/5). They check the analytic bound from above only; the
  bound itself is [A].
- **Not attempted.** Family multiplicities, modular invariance of any full model, vacuum stability, couplings.
- **Novelty** [L: LIT_C bottom line].
  - No located paper states that (−1)^F is a central element of a heterotic gauge group. BSLTZ and BDDM leave the
    global spin–gauge structure open.
  - The 10D global forms are in print (FGPS eq. (3.26); "Heterotic Ouroboros" 2604.22915 eq. (1)).
  - BSLTZ's tachyon count and FGPS's chirality criterion are the nearest statements. The parity theorem (k₄ odd)
    and its level-one tachyon corollary were not found. A claim of novelty would still need a wider search.
- **Recent models** [L: LIT_C Part 2]. Between 2020 and 2026 there is no heterotic model with PS, SU(4) or SO(10) above
  level one, none with a massless (10,1,3) or SU(2)_R triplet, and no non-supersymmetric model at level ≥ 3. The
  highest is level 2 (Angelantonj–Florakis–Leone–Perugini 2407.09597, SO(16)₂ in 6D and 4D).

## Files

- `hl_common.py`: SU(N)_k data, simple currents, central charges.
- `hl_lie.py`: Gelfand–Tsetlin weights, decomposition into irreps, exact commutants.
- `hl_count.py` → `hl_count_run1_output.txt`: C0–C4, 51 checks, ALL PASS.
- `hl_realisations.py` → `hl_realisations_run1_output.txt`: R0–R5, 28 checks, ALL PASS.
- `hl_twisted_check.py` → `hl_twisted_check_run1_output.txt`: the Chevalley-twisted SU(3)₁ character, PASS.
- Interpreter: the Codex Python 3.12 runtime, run as `python -I -B <script>`.
- `working/LIT_A_embeddings.txt`, `working/LIT_B_cft.txt`, `working/LIT_C_spin_gauge.txt`: the literature reports.
- `working/referee.txt`: the referee report (§10).

## Sources

Record: K2N §0, §2–§5, §8 and its `k2_heterotic_10d.py`; LITC C1; CGB §1 row 27, §3 C1–C3; GBM §3, §5; SPEC K1, K2,
J1, J2; `../kk_repair_2026-09-27/working/control_report.txt` §3.5.

Literature, as located by the three reports (tags there):
- higher levels: Dienes–March-Russell hep-th/9604112; Dienes hep-th/9602045; Kakushadze–Tye hep-th/9605221,
  9607138, 9610106, 9512156; KSTV hep-th/9710149; AFIU hep-th/9410206, 9508033; Erler hep-th/9602032; CCHL
  hep-ph/9501361; Cleaver hep-th/9708023; Lewellen NPB 337 (abstract only);
- CFT: Dienes–Faraggi–March-Russell hep-th/9510223 §6; Lerche–Schellekens–Warner Phys. Rep. 177 §5, §7;
  Borisov–Halpern–Schweigert hep-th/9701061; Bantay hep-th/9708120; Birke–Fuchs–Schweigert hep-th/9905038;
  Coquereaux–Schieber 0710.1397; DMNO 1009.2117; Kong–Runkel 0708.1897; Fuchs–Schweigert hep-th/9908025;
  Halpern–Obers hep-th/0203056; Kumar–Sharma 1606.00791; Cordova–García-Sepúlveda 2312.16317;
- spin and gauge in heterotic strings: Boyle Smith–Lin–Tachikawa–Zheng 2303.16917; Basile–Debray–Delgado–Montero
  2310.06895; Fraiman–Graña–Parra De Freitas–Sethi 2307.13745; McInnes hep-th/9906059; Blum–Dienes hep-th/9707160;
  Font–Hernández hep-th/0202057; Angelantonj–Florakis–Leone 2301.13702; Angelantonj–Florakis–Leone–Perugini
  2407.09597; Parra De Freitas 2402.15562; Kaidi 2010.10521; Heterotic Ouroboros 2604.22915.
