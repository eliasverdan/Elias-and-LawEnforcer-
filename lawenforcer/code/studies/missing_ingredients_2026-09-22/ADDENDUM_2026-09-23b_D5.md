# Addendum b (23 September 2026): is the vacuum identification new, and can D5 be derived?

*Companion to `SYNTHESIS.md` and `ADDENDUM_2026-09-23_other_side.md`.*

- Panel: E (equivalences), P (principles), then an adversarial referee.
- Reports: `working/E_equivalences.md`, `working/P_principles.md`, `working/R4_referee.md`; brief `working/BRIEF4.md`;
  scripts in `working/stage4/`.
- The referee re-implemented the Pati–Salam finite triple independently and re-proved the main theorems.
- Labels: [E] corpus or verified reference, [C] computed, [P] proved, [I] inference.

## 1. Novelty

The identification "Majorana vacuum = order-one-restoring vacuum = D5 = purity" is **not new**.

| statement | source |
|---|---|
| the order-one condition "arises as a vacuum solution" and "as a spontaneously broken phase of higher symmetry" | CCvS arXiv:1304.8050 (local text l.2070–2090, 2856–2859) |
| unique maximal subalgebra admitting a Majorana-type D | CCM hep-th/0610241 Prop. 2.11 |
| [D, C_F] = 0 "is to ensure that the photon will remain massless" | CCM Remark 2.19 |
| the massless-photon condition on the Majorana block follows from associativity, given A_F = ℂ ⊕ ℍ ⊕ M₃(ℂ) | Boyle–Farnsworth arXiv:1401.5083, NJP 16 (2014) 123027 (not previously in the corpus) |
| ν_R direction = order-one vacuum = purity of ℓ | Reading A `sec7_spectral.tex` l.198–205 |

What is new:
- Programme bookkeeping: the dynamical "Majorana-shape sign" and the KO-6 premise D5 are one datum, and the spectral
  action answers it the wrong way (lock theorem).
- Arena-by-arena equivalences, all new to the programme; novelty against the wider literature is unverified.
  - The commutant theorem on the whole linear field Sym²(ℂ⁸): the commutant is at most 24, with equality iff H is the
    square of a Segre vector [P + C, re-proved by the referee].
  - The photon condition alone, without order one, already gives ν_Rν_R only on the Majorana block.
  - The maximal commutant with both blocks active equals CCM Def. 2.20 up to SU(2)_L.
  - Michel's maximal little group anti-selects D5 (the colour-breaking real sextet has the larger stabiliser), while the
    associative commutant selects it.

Corrections owed:
- The Reading A sentence "the ν_R direction ... is selected by the order-one axiom" should read "selected by imposing
  order one together with CCM's photon condition". Order one alone admits ν_R e_R, u_R ν_R and u_R e_R entries.
- After the lock theorem, the paper's claim that this choice is "not" an input is too strong.
- Tension to state: CCvS claim that the SM vev is a local minimum. They do so at hand-picked Yukawas with v ~ w, where
  the Dirac block breaks U(8) at full strength. This is probably compatible with the fixed-norm, U(8)-symmetric lock
  theorem, but it is unresolved and should be said explicitly.

## 2. Can D5 be derived as a physical requirement?

**Verdict: no derivation was found. Every candidate is equivalent, circular, insufficient or dead** [I, high].

| candidate | verdict | reason |
|---|---|---|
| unbroken colour | equivalent on the line and cone; insufficient on the linear arena | SU(3) × SU(2)_L-preserving vacua with rank-two S break hypercharge (commutant 23) |
| U(1) with the observed charges unbroken; CCM's C_F; "only ν_R gets a Majorana mass" | equivalent, but circular | presupposes the photon's embedding |
| charge superselection (Strocchi–Wightman) | insufficient, or circular if sharpened | every line leaves some massless u(1) |
| Fock / Bogoliubov vacuum | blind in second quantisation; equivalent in first | every H gives a pure quasi-free BdG vacuum; "the line is a Fock vacuum of Cl(V)" is D5 |
| coherent state / classical order parameter | coherence equivalent; classicality insufficient | the coherence functional is 5/8 − 2δ, the wall's Schur function; large-N classicality holds for every z |
| NCG axioms on the vacuum | axioms insufficient; maximality equivalent | order one holds for every line's own algebra |
| Michel theorems | maximal isotropy anti-selects D5 | only "isolated + rank one" gives D5 |
| positive-frequency complex structure (Ashtekar–Magnon) | blind; equivalent; dead | only the identified reading supplies J |
| Boyle–Farnsworth associativity | circular for D5 | presupposes the SM algebra and a ν_R Dirac Yukawa; blind to the vacuum's own algebra and to Dirac misalignment |
| one-body internal alignment | circular / dead | no PS-covariant source except the excluded framed observer |
| technical naturalness of a rank-one activation | equivalent, but reduces the count | see below |

**The one reduction that holds** [C + I, high]:
- The KO-6 paper's rank-one activation hypothesis (hyp:activation-global), made radiatively stable, implies D5.
- One-loop gauge dressing is diagonal on (10,1,3) and (6,1,1) with different eigenvalues. So a rank-one line stays rank
  one only if its (6,1,1) part vanishes.
- D5 is the unique rank-one vacuum that is critical for every PS-invariant potential. It protects 7 right-handed states;
  every alternative protects at most 6.
- So D5 is redundant as a separate axiom. The whole Majorana vacuum datum is one bit: **"each family has exactly one
  superheavy right-handed Weyl state, and this is technically natural"**.
- That bit is the wall sign.
- In the near-U(8) regime where the spectral dynamics lives, the choice is the sign of the (6,1,1)–(10,1,3) split. The
  gauge Coleman–Weinberg term prefers the entangled orientation. The single-trace sign prefers spread before that.

**Cleanest physical statement to adopt as a hard constraint.** It is equivalent to D5 and SM-free (it presupposes
neither U(1)_em nor SU(3)):
> The right-handed Majorana mass is carried by a single state per family, and the other seven right-handed states are
> protected by the unbroken symmetry.

Equivalent forms:
- once the charges are named: "the Majorana mass conserves electric charge" (CCM's photon condition);
- in NCG: maximal first-order algebra;
- kinematically: the condensate is the square of a pure spinor (Fock vacuum) of Cl(6,4), which defines a complex
  structure of the forced type (3,2).

**What it leaves open:**
- the doublet splitting (A_SM fluctuations drop the second doublet by truncation; the light mass is CCM's e-term
  tuning);
- the Dirac-block alignment (order one and associativity are blind to it; C_F or the commutant is needed);
- the Yukawas, the scales and N_gen;
- the energetic tension: the constrained SM vacuum is not a stationary point of the unconstrained spectral action.

**Open tests:**
- ~~the two-region boundary calculation (ADDENDUM §5; the only candidate for a genuine derivation; prior about 10%)~~
  **Run on 23 Sep: FAIL** (`spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md`).
  - Every physical outside either transfers its own orientation through a linear Josephson term (Majorana outsides),
    or has an exact U(8)/O(8) symmetry that ties the SM product line with entangled lines (custodial bidoublet).
  - The custodial bidoublet outside does keep the rank-one preference (the rank bit), but only in regions of
    thickness ≲ 0.5/Λ.
  - The boundary line is closed;
- the Spin(6,4) (non-compact) Michel analysis on the full 16;
- CCvS's Δ-Hessian at the physical hierarchy v/w ~ 10⁻¹²;
- the three-family version.
