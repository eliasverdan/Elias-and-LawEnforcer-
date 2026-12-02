# Test MM: minimal chiral anomaly-free spinor matter and the rank of the internal space (17 Nov 2026)

Author, 17 Nov: "'Why nature's fermions should be sections of this bundle is still unexplained' this seems
attackable now no?", then "lets register the minimal-matter result as a frozen test and referee it".

Files: `PROTOCOL_MM.txt` (frozen prefix sha256 3dc20cb7…d422), `working/FREEZE_WITNESS_MM.txt`,
`working/mm_test.py` (sha256 7e42a743…a0cf), `working/mm_test_output.txt`. The prototype that preceded the
registration is kept as `working/NOTE_prototype.md`, `working/mm_check.py`, `working/mm_scan.py`.
**Status: registered, run once, MM-HOLDS, refereed (17 Nov). `DISPOSITIONS_MM.txt` takes precedence over this
note.** Corrections from the referee, not yet worked into the text below: (1) "chiral" in (T) means a complex
representation (no invariant bilinear form at all), which is stronger than "no mass term"; with the mass-term
notion more signatures pass, including (7,3) and realisable ones at rank 11-13, though rank ten stays minimal and
its three realisable signatures are unchanged; (2) the hypercharge is NOT a conclusion, only the Pati-Salam
module is; (3) the (6,4) row has the Maxwell + Kalb-Ramond rival, excluded by irreducibility; (4) (A2') is
independent of the observed family in wording, not in selection; (5) (T) is textbook material rearranged.

## 0. Result

**MM-HOLDS.** Labels: [C] computed by `mm_test.py`; [H] hand argument; [P] premise.

- **(T) [H, C].** Let K be the image of Spin(p) × Spin(q) in Spin(p,q) and S one half-spin module (the spinor
  module for odd rank), read as left-handed Weyl fermions. S admits no K-invariant bilinear form and has no
  perturbative or Witten anomaly **if and only if p and q are even, p + q ≡ 2 mod 4, and p + q ≥ 10.** Checked
  exactly for every signature of rank 1–18 (Part A), and numerically, without the branching rules, for rank 1–12
  (Part B, 90 signatures, full agreement).
- **Rank ten is the smallest**, with six signatures: (10,0), (8,2), (6,4), (4,6), (2,8), (0,10). No signature of
  rank 1–9 passes, and none of rank 11–13.
- **Three of the six are polarisation spaces of free gauge theories** [C, P for the block list]:

  | signature | free theory | compact group K | spinor matter |
  |---|---|---|---|
  | (10,0) | ten scalars | Spin(10) | 16 |
  | (8,2) | two Maxwell fields and two scalars | (Spin(8) × Spin(2))/ℤ₂ | 8_s(+½) ⊕ 8_c(−½) |
  | (6,4) | one graviton | Pati–Salam, geometric global form | (4,2,1) ⊕ (4̄,1,2) |

- **(C1) [C].** For G_PS = (SU(4) × SU(2) × SU(2))/⟨(−1,−1,−1)⟩ the only chiral anomaly-free multisets of
  irreducible representations of total dimension ≤ 31 are (4,2,1) ⊕ (4̄,1,2) and its conjugate. At dimension 32
  sixteen more appear: the doubled 16 and its conjugate, and fourteen sets containing a spin-3/2 multiplet such as
  (4,4,1) ⊕ (4̄,1,4). For the simply connected group there are 663 sets up to dimension 24, the smallest of
  dimension 4. So the global form is what makes the 16 the unique small solution.

## 1. The hand argument for (T) [H]

- p, q even: S = S⁺_p ⊗ S⁺_q ⊕ S⁻_p ⊗ S⁻_q. The dual of S^±_n is S^±_n for n ≡ 0 mod 4 and S^∓_n for n ≡ 2 mod 4.
  So a constituent is dual to a constituent unless exactly one of p, q is 2 mod 4, that is, unless p + q ≡ 2 mod 4.
- p, q odd: S = S_p ⊗ S_q is irreducible and self-dual.
- Odd rank: S = (S⁺_e ⊕ S⁻_e) ⊗ S_o for the even block e and the odd block o; the two constituents are self-dual
  or dual to each other.
- Anomalies, p and q even: Lie(K) has the Cartan subalgebra of so(p+q), where the weights of S are
  (±½, …, ±½) with an even number of minus signs. The sum of the weights vanishes for rank ≥ 4. The cubic sums
  vanish for rank ≥ 8; at rank 6 the coefficient of h₁h₂h₃ does not, which is the SU(4)³ anomaly of the 4 and the
  mixed anomalies of (4,2) and (2,4). An invariant polynomial on Lie(K) is fixed by its restriction to the Cartan
  subalgebra, so this is all of Tr X and Tr X³, mixed terms with the so(2) factor included.
- Witten: only so(4) blocks occur among the chiral cases, and the number of doublets is even from rank 8 on.

## 2. What was and was not blind

Stated in the protocol's DISCLOSURE. Known before registration: even ranks 2–12 numerically (prototype), and (C1)
up to dimension 24 with spins ≤ 2. Blind: odd ranks, ranks 13–18, all exact arithmetic, (C1) with every spin and
for dimension 25–32, and the hand theorem (T), which was written into the protocol unchecked. The script ran once.

Differences from the registered text, none affecting the verdict:
- The registered list of realisable signatures at rank 18 gave (14,4) as one graviton and eight scalars; it is also
  four Maxwell fields and two scalars.
- (C2) expected "the doubled 16 … and sets with spin 3/2"; the run finds sixteen sets at dimension 32, of which
  the hand list named five.
- (C3) expected the prototype's 152 to change; it is 663 with all spins.

## 3. What this would allow in S8, and what it does not

If the referee confirms (T) and (C1), premise (A2) of S8, "a half-spin module carries the net chiral content of one
observed family", could be replaced by a premise that does not mention the observed family:

> (A2′) the half-spin module is chiral and free of gauge anomalies for the compact group of the internal space, and
> the internal space has the smallest rank for which that is possible.

Rank ten would then be a conclusion. With (A1) (the Lorentz group acts nontrivially) removing (10,0), the
candidates are (8,2) and (6,4), and the family with its hypercharges is a conclusion in the (6,4) case. Whether to
make this change is the author's decision.

Limits, as registered:
- **Minimality is a premise.** Ranks 14 and 18 pass too, with realisable members: at rank 14, a graviton with four
  scalars has K = (Spin(10) × Spin(4))/ℤ₂ and matter (16,2,1) ⊕ (16̄,1,2).
- **All of K gauged is a premise** (S8 §8.3).
- **The rival (8,2) is not excluded** by anything here. It goes if K is required to be semisimple, or by (A3)–(A5)
  of S8 as they stand (Test WN, Test RV: the module of two Maxwell fields and two scalars is one of the six
  survivors of the positivity conditions and falls to the diffeomorphism or irreducibility premise).
- **Global anomalies** other than Witten's were not computed.
- **The block list** (graviton, Maxwell, scalar) behind "realisable" is a premise from Test RV and the classical
  classification of free massless fields.
- **(A2′) is not weaker than (A2) in every respect.** It trades an observed fact for two principles (anomaly
  freedom with all of K gauged, and minimality). It says nothing about why fermions are spinors of the internal
  space.
- **Novelty.** That so(10) is the smallest orthogonal algebra with a complex anomaly-free spinor is textbook. The
  list of real forms, the link to polarisation spaces, and (C1) for the quotient group have not been searched in
  the literature.
- In Part C "chiral" means no mass term (a pseudoreal irreducible may appear once); in Parts A and B it means no
  invariant bilinear form at all. For G_PS the two agree, because no allowed irreducible is pseudoreal [C].
