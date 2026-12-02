# Flavour scoping: does the bundle constrain the Yukawa sector? (10 October 2026)

*Scoping at the author's request. The 10 Oct chat proposed testing the bundle through a fermion-mass fit with symmetric
Dirac Yukawas ("Shall I start the flavour scoping?" "yes"). Not a frozen protocol, and no fit was run.*

*Answer: no. The route is closed by the record of 28 September. The proposal rested on an inference in the 7 Oct note
`../minimal_rep_2026-10/NOTE.md` §1.2 that the record had already refuted; it is corrected there.*

Tags: **[R]** record (file named), **[I]** inference, **[L]** literature.

## 0. The question and the answer

**Question.** Does the construction force a flavour structure that fermion data could contradict? There are three
candidates:
- KO-6's "no 120", read as making the Dirac Yukawas symmetric;
- a shared 126-type coupling tying the (15,2,2) Dirac masses to the (10,1,3) Majorana masses, as in minimal SO(10);
- a tie between the (1,2,2) and (15,2,2) couplings.

**Answer: none of the three holds, and each was already established on 28 Sep** [R: Test DIP inventory §3,
`../declared_predictions_2026-09-28/inventory.txt`].
1. **"No 120" is a one-family rule.**
   - With three families the finite datum gives
     Sym²(16 ⊗ C³) = (10 ⊕ 126) ⊗ Sym²(C³) ⊕ 120 ⊗ Λ²(C³).
   - The Dirac channels (1,2,2) and (15,2,2) occur in both, so their family matrices are general complex.
   - Only the Majorana channels' family matrices are forced symmetric, which is automatic for a Majorana mass.
   - Checked numerically in `inv_family_menu_check.py`:
     - the two-family menu has dimension 1056 = 3·272 + 240;
     - a purely antisymmetric (1,2,2) family matrix lies in the menu.
   - Reading A says the same: sec6_dirac §"Family structure" and sec8_status l.22–23.
   - The inventory's reading: "At N_f = 3 it imposes NO restriction on the Dirac Yukawas beyond Hermiticity/J-reality.
     It is not a construction-specific flavour constraint."
2. **The (15,2,2) and (10,1,3) couplings are independent in every source.**
   - The 126 is a label of the Spin(10) decomposition of the menu, but Spin(10) and Spin(6,4) are not symmetries of D_F.
   - The minimal-SO(10) relation (one Y_126 feeding both M_d − M_e and M_R) is therefore not supplied by the
     construction. It would have to be declared as a new principle, a "Spin(10)-factorised Yukawa tensor".
3. **The (1,2,2) and (15,2,2) couplings are independent.** Each Higgs column (up, down) carries its own general complex
   matrix for each.

**Consequence [I].**
- In the bundle's content a fermion-mass fit cannot fail, and it predicts nothing. The inventory counts of order 66
  physical real parameters against 22 low-energy flavour observables (inventory §2(vi), "to be checked").
- With a Spin(10)-factorised Yukawa tensor declared, the sector becomes predictive in the minimal-SO(10) way
  (Babu–Mohapatra 1993; Bajc–Senjanović–Vissani 2003 [L, from memory, as in the inventory]).
- But such a fit would test the declared principle, which any Pati–Salam model can adopt, not the bundle. It fails the
  7 Oct screen ("would a generic LR-symmetric PS model with the same declared inputs give the same answer?").

## 1. What the construction does tie in the matter sector [R]

- **Inside the Majorana block** (inventory 1.19, §3(b)).
  - In the inner-fluctuation reading, the (10,1,3) and (6,1,1) parts of H carry one family matrix, the heavy-neutrino
    matrix.
  - The spectral a₂ term gives m₁₀² = m₆² at Λ.
  - This ties a baryon-number-violating colour triplet to the heavy-neutrino matrix.
- **What that tie gives** (Test DIP verdict, `../../RESULTS_2026-09-28_declared_input_predictions.md`).
  - In reading N, baryon number is exact in its ΔB = 1 part (A4p): no proton decay in any channel. The label is
    "PREDICTIVE-NULL [reading N; A4p; NCG-SHARED]".
  - It is DISCRIMINATING: a generic parity-symmetric PS model with the same fields gives τ(p → e⁺π⁰) = 3.6 × 10³⁰ yr
    at its maximal-rate point.
  - But it is "shared with the CCvS spectral PS model. It tests the noncommutative-geometry form, not the fibre."
  - Under reading G it is ACCOMMODATING.
- **Clebsch structure** (inventory 1.26). The (1,2,2) gives equal quark and lepton entries, and the (15,2,2) gives
  −3 on leptons. This is the generic PS/SO(10) Georgi–Jarlskog structure, not a bundle constraint.
- **The vacuum.** The maximal-commutant vacuum puts the Majorana masses of all families on one product line, with the
  family matrix F free (restatement `rem:families`).

## 2. What this leaves

- **The flavour sector offers no test of the bundle.**
- **The levers.** The bundle's content levers on outside dynamics are two, not three: spin-PS (no elementary (4̄,1,2))
  and the Majorana–Weyl condition. KO-6 is not a flavour lever at three families.
- **The sharpest falsifiable statement in the matter sector** stays DIP's A4p: no proton decay at all, in reading N.
  - An observed proton decay at Hyper-Kamiokande or DUNE would falsify reading N.
  - It is NCG-shared, so it tests the noncommutative-geometry form, not the fibre.
- **Declared-principle option.** A Spin(10)-factorised Yukawa tensor would make the sector predictive.
  - It is not bundle-forced: Spin(6,4) is not a symmetry of D_F, and CCWZ (`../minimal_rep_2026-10/NOTE.md` §1.3)
    does not enforce coset relations.
  - Recommendation: do not freeze it as a bundle test.
- **The other routes named in the 10 Oct chat** are unchanged:
  - Planck-scale quantum-gravity boundary conditions, in the scheme that the gauge characterisation of the DeWitt
    metric fixes. Its prior is low after Tests M, P′, Q-Λ and M-Σ.
  - The O(6,4) minimal representation, which needs a mass rule.

## 3. Record

- **Corrected:** `../minimal_rep_2026-10/NOTE.md` §1.2. The KO-6 lever bullet now carries the correction and points
  here.
- **Not affected:** the restatement and Reading A. Their menu statements are one-family, and Reading A states the
  family caveat itself.
