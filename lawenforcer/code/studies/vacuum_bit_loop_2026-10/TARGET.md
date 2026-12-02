# The vacuum bit: the loop's target

*Condensed from `working/A_target.txt`, which has the citations and the evidence. Tags: [R] record, [I] inference made
here. Paths are relative to this folder.*

*Aliases:*
- *RS = `restatement_paper/restatement.tex`, at the repository root.*
- *BP, SPEC = `../dynamics_blueprint_2026-10/` NOTE.md and SPEC.md.*
- *DN = `../door_h22_sector_selection_2026-10/NOTE.md`.*
- *NGE = `../ng_v5_sector_energetics_2026-10-15/`.*
- *RA = `../../paper_reading_A/`.*
- *BS = `../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`.*
- *A2W = `../missing_ingredients_2026-09-22/working/A2_walls.md`.*
- *H9N = `../door_h9_redundancy_2026-10-15/NOTE.md`.*
- *ITER_01 = `iterations/ITER_01.md`.*

## 1. The bit

- **Statement** [R: RS ass:vacuum]. "The right-handed Majorana mass is carried by a single state per family, and the other
  seven right-handed states are protected by the unbroken symmetry."
  - With several families, all of them sit on one common product line (RS rem:families).
  - It is the one declared condition that breaks Pati–Salam to the Standard Model (D5).
- **Arena** [R].
  - The Majorana block is H ∈ Sym²(C⁸), with C⁸ = C⁴ (colour) ⊗ C² (SU(2)_R).
  - The linear field is H ∈ (10,1,3) ⊕ (6,1,1). The composite cone is H(X), with X ∈ M₄ₓ₂(C).
  - The Standard Model point is H = w e_ν e_νᵀ, with e_ν = e₄ ⊗ e_↑.
- **Equivalent forms** [R: RS cor:equivalent].
  - (a) The commutant is maximal, of dimension 24.
  - (b) H is the square of a product vector c ⊗ r. The competitors are Schmidt-rank-two lines (commutant 13) and, on the
    linear field, ccᵀ ⊗ S with S invertible (commutant 23).
  - (c) H is the square of a pure spinor; its complex structure has the forced type (3,2).
  - (d) The Majorana mass conserves electric charge.
- **Status** [R].
  - It is one condition and technically natural (cor:onebit). It is declared, and the spectral action answers it the
    wrong way (thm:lock).
  - At the physical hierarchy the declared vacuum is a saddle with six colour-triplet shape tachyons (rem:local).
- **In fibre terms** [R]. On the cone the entanglement coordinate is d ∝ ‖P₆H‖² (A2W F7). Here P₆ projects onto
  (6,1,1) = Λ²C⁴ ⊗ Λ²C². As SU(4) representations that is V₊ ⊗ C; "the Majorana shape coordinate S … is V+-type"
  (`../missing_ingredients_2026-09-22/working/O_otherside.md` §1 item 3; BS §4.4).
  - **What the bit asks, arena by arena.**
    - On the cone: no V₊-type component.
    - On the linear arena: no sextet (S = 0), and rank one.
    - In the sector form: B-I-I is the only sector free on V₊ and trivial on V₋ (DN §1.1). All four B sectors are
      free on V₊.
  - **V₊ here is a label, not a sign** [I, after the referee]. The join's statement that V₊ is the wrong-sign half for
    matter (`../../RESULTS_2026-09-18_join.md`) concerns fibre-vector fields such as the 10's sextet. Inside the 126
    the sextet has the decuplet's sign (H9N §6).
  - **The (6,4) sign does not help.** "Avoid V₊", phrased through the 6 of SU(4) alone, is generic (DN §5); a
    bundle-specific principle needs a lever the 6 of SU(4) lacks, and the (6,4) sign alone does not split the 126
    (ITER_01 lessons 1–2).
  - **Status.** This restates the record; it is a reformulation, not a derivation.

## 2. Its two halves [R]

- **Colour half.** The six colour-triplet shape directions. Only declared structure reaches it: the W_B sector, the N3
  lens quotient, a declared Li-sign potential, or an adjoint row split.
- **Charge half.** ν_Rν_R against ν_Re_R and e_Re_R.
  - Topology that keeps a Higgs zero mode cannot reach it (prop:chargebit, prop:orbifold-lift).
  - Heavy (1,1,3) exchange reaches it with no sign choice, but only as a declared extension.
- On the cone the halves are coupled: one purity sign, or W_B, does both.

## 3. The two open routes, and what each must output

### H13: a bosonic term that the fermions do not induce (RS open problem (b))

- **On the cone** [R: prop:shapes]: a negative purity-type (single-trace) quartic under a dominant positive double trace,
  with η ≥ 0 and η + κ/4 ≥ 0. This is the Li sign.
- **On the linear arena** [R: RA Thm 10.2], the strict-K2 arena (10,1,3) ⊕ (6,1,1), it needs two signs:
  - κ > 0 in κ(t² − q), for rank one;
  - η > 0 in η‖S‖², a heavier sextet: the V₊ part made heavy.
    *30 Oct (the SO(10) line, `../creative_round_so10_2026-10-29/NOTE.md` §0 items 2–3 and §5, refereed): with
    an SO(10) stage above the PS scale this sign is that of the 770-channel coupling g₄ at M₅₄
    (m²_S − m²_Δ = 4g₄(a + b)²), and for a carrier light compared with the 54 scale it outweighs the quartic
    channel, by about ×300 at a fixed carrier vev. From universal (gravity-blind) data at a boundary above about
    1.6 M_X, SO(10) gauge loops give the lighter sextet in every scheme. So a source must fix sign(g₄) at M₅₄ above
    a positive one-loop threshold. With no SO(10) stage between a source's boundary and the PS scale that push is
    absent, and the sign is as free as before [I]. Of the sign-fixed effects found, only a declared complex 1728
    near M̄_Pl supplies it (MODEL-BUILDING).*
- It must break the accidental U(8) of Sym²(C⁸), that is, see the colour ⊗ weak split (P2 headline 2).
- **Not a source** [R]:
  - a fermion trace (thm:lock);
  - running: η cannot cross zero under U(8)-invariant flow, and gauge loops move it by O(g⁴/16π²) per e-fold;
    *28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md` §0 item 1): η here is l.70's sextet
    coefficient, which U(8) forbids, so this is exact. The overstated "all orders" claim (BP l.300–301) concerns P2's
    single-trace η = −4a.*
  - Peskin–Preskill gauge alignment, which has the wrong sign;
  - a soft order-one penalty;
  - freezing by inflation;
  - a scheme-dependent sextet–decuplet mass split.
    *30 Oct (the SO(10) line, `../creative_round_so10_2026-10-29/NOTE.md` §3.4, refereed): the X-vector threshold
    at SO(10) → PS is not scheme-dependent at leading log for a universality boundary well above M_X; within a
    factor ~1.6 of M_X it is a scheme-dependent finite part. At leading log it favours a lighter sextet (C_X: 10
    against 6).*
- **Sign-free but declared** [R]: heavy (1,1,3) or (15,1,1) exchange gives the Li sign automatically, with
  c = μ²/(4m²) > 0. The (1,1,3) fixes only the charge half; colour needs an adjoint row split or D5 (Test J; MM).

### H22†: a principle that selects a global sector without minimising an energy

- **Setting** [R: DN §1].
  - The sectors are the 16 flat G-connections on K = L(3,1), labelled SU(4)–SU(2)_L–SU(2)_R.
  - The SU(4) classes are A = 1, B = W_B = (ω,ω,ω,1), C = (1,1,ω,ω̄) and D = (ω,ω,ω̄,ω̄). Each SU(2) is I or (ω,ω̄).
- **Must output B-I-I** over the other 15 sectors, meeting DN's standard:
  - (S-i) W_B is the most probable sector, or comes out deterministically;
  - (S-ii) the weight is not a function of vacuum energy;
  - (S-iii) no Standard-Model datum is used;
  - (S-iv) the sector is not declared;
  - (S-v) on the cone content, where W_B holds D5.
- **It must reach beyond the monotone one-loop class.** For content that obeys the interpolation identity,
  F(W_B) = ¼F(A) + ¾F(D) (DN R1).
  - The identity is proved for SU(4) content 1, 4, 4̄ and 15 with trivial SU(2) holonomies (DN §3.1).
  - It fails for the 6, the 10 and the (10,1,3) (DN). It also fails for other content: the 20′ (twists 12 : 10) and the
    (6,2,2) (24 : 8), per the referee's count [A] in `working/referee_iter01.txt` M4. So the 54 escapes it as well.
- **Hard competitors** [R]: A-I-I; B-ω-I, B-I-ω and B-ω-ω; C-ω-ω (the maximum-entropy favourite).
- **What the record has on it** [R]:
  - BP §8: "weight sectors by something that sees V₊ or the 10 and is not an energy".
  - B-I-I is the only sector free on V₊ and trivial on V₋.

## 4. What counts as success [R: BP §1.2 Tv; SPEC R5; the 7 Oct genericity screen]

- **The target.** The Standard Model orbit as a stable minimum, or a selected sector. It must not be imposed, and the
  up-type doublet must be light.
- **What the result must achieve.** The declared-input count falls, or the result predicts something generic
  left–right Pati–Salam does not.
  - Working through a bundle-specific lever earns OPEN-SPECIFIC, a label the record has never awarded.
  - Anything else is OPEN-GENERIC, MODEL-BUILDING, REFORMULATION, DECLARED, or one of rem:principles' failure names:
    equivalent, circular, insufficient, selects against, declared alternative, identified reading only.

## 5. Constraints [R]

- Strict K2, kept by the author on 16 Oct.
- The separated reading (RS cor:separate).
- K1–K4 (SPEC).
- Trap 1: "the indefinite form may fix a sector, but it may not appear in a kinetic term".
- H9N: no GR-type redundancy for matter.
- The λ line is closed. No §9-style numerology.
