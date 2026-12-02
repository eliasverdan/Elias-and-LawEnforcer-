# Addendum (23 September 2026): connected inputs, and the other side of the wall

*Companion to `SYNTHESIS.md`. This stage was prompted by the author's challenge: the inputs may be connected
rather than isolated; the wall may have an "other side"; the monolith's boundary terms may be related; and the wall
and the boundary may be the same thing.*

- Panel: three lenses (K: Krein and the input graph; B: boundary terms; O: orbit space and the other side) and one
  adversarial referee.
- Reports: `working/K_krein_graph.md`, `B_boundary.md`, `O_otherside.md`, `R3_referee.md`; brief `working/BRIEF3.md`
  (its fact 9 has a typo: h = log 2 − x²/8 + x⁴/64 …, not x⁴/192); scripts in `working/stage3/`.
- The referee re-derived the load-bearing numbers with independent methods (p-version Galerkin, explicit 4D spinors,
  own cone code).
- Labels: [E] corpus or verified reference, [C] computed, [I] inference, [S] speculation.

## 1. Where the author was right

**1.1 The wall and the boundary are one mathematical object.** [C + E]

- *In field space.* The SM vacuum is the boundary stratum of the orbit space. The rank-one composite is:
  - a pure spinor and a product state;
  - the extreme point of the majorization order;
  - critical for every PS-invariant function (Michel);
  - Morse index 6 under the spectral action, with all six negative directions of d_R type (`o1_orbits.py`;
    referee r3).

  The wall is the statement that a Schur-convex functional makes this extreme point a maximum.
- *In spacetime.* The boundary part of the same spectral action, Tr F(D²) on a manifold with a boundary, is the exact
  Schur-concave mirror of the bulk:
  - with the heat-kernel cutoff, per active pair it is 1 − e^{−tλ²} (`b2_halfspace_exact.py`; re-derived by the
    referee by Galerkin and analytically from the Robin half-line trace), i.e. "constant minus bulk";
  - in the heavy limit it counts the rank of the active mass matrix, i.e. the purity of the condensate;
  - with a J-compatible chiral boundary condition (needed for the Majorana Pfaffian to exist on the domain), it
    carries both missing signs at once: the Li-shaped Majorana quartic (−1, 4, −4) and the lighter up-type doublet;
  - the bulk gauge kinetic terms are untouched, and the boundary F² term has the bulk's sign (referee factorisation
    argument, med-high).

**1.2 The inputs are connected: the vacuum-shape input is the kinematic core's own maximality premise.** [E + C]

> **Correction (later on 23 Sep; see `ADDENDUM_2026-09-23b_D5.md`).** This identification is NOT new.
> - CCvS 2013 state it: the order-one condition "arises as a vacuum solution" and "as a spontaneously broken phase".
> - CCM 2006 Prop. 2.11 is its algebra.
> - Reading A `sec7_spectral.tex` l.198–205 already makes it.
>
> What is new is only that the programme's dynamical "Majorana-shape sign" and D5 are one datum, and that the
> spectral action answers it the wrong way (lock theorem).

- The referee computed the NCG commutant {a ∈ A_PS : [D_F, a] = 0} at representative vacua:
  - the SM ν_R vacuum: 24;
  - the rank-one entangled vacuum: 13;
  - cone generic 14, cone maximally spread 16, the others 5.
- The KO-6 finite-algebra paper (`spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex`, thm:variational,
  l.1205–1225) maximises exactly this first-order equalizer, 𝓔_Z = {a ∈ A_PS : [D_{z,m}, π(a)] = 0}, over Majorana
  lines. It finds 24 on the rank-one Segre orbit and 13 on every Schmidt-rank-two line, and uses the maximiser
  (premise D5) to force PS → SM.
- The paper itself says D5 "remains an independent selection principle" and that "a physical reason to impose the
  maximization principle is not supplied" (l.83–84, l.1221–1222).
- So there are not two inputs, "D5" (kinematics) and "the Majorana-shape sign" (dynamics). There is one datum: that
  the Majorana line is the one of maximal unbroken algebra. This is the NCG form of the "maximal isotropy" (Michel,
  minimal-breaking) principle.
- The spectral action chooses the opposite: the minimal-commutant, spread configuration. The kinematic derivation of
  the SM algebra and the dynamical wall are the same question answered in opposite directions.
- Made precise (referee R1-5), the principle is CCM Def. 2.20 applied to the vacuum: order one plus [D, C_F] = 0 (a
  massless photon). Imposed as a hard constraint, it:
  - is Michel-critical;
  - removes the six d_R tachyons;
  - leaves f₀ and the gauge sector untouched;
  - replaces both the sec9 sign and the double trace.

  Order one alone is not enough: it admits ν_R e_R, u_R ν_R and u_R e_R Majorana entries, and a soft order-one penalty
  (∝ y⁴) can never beat the −8y² tachyon.
- Other connections (K, confirmed):
  - observer = finite Wick rotation = reading A's Krein form = R-chirality is one kinematic node;
  - m_R/Λ, v/Λ and M_Pl² share f₂Λ² (CCM eqs. 3.46, 3.50): one node, two tunings;
  - under a linear R-sector weight s, the Majorana sign (s < 0) and the light up doublet (s < −1/3) are one datum.

## 2. Where the connections did not survive as physics

| candidate "other side" | outcome | why |
|---|---|---|
| Krein-negative R sector (reading A's χ₋ as a weight) | dead | Higgs-mechanism lock: the PS → SM vector masses are the Σ kinetic form on gauge directions, so a Krein-negative Σ makes all 9 Majorana-scale vectors tachyonic, even with a fundamental Yang–Mills term. A whole-sector flip is classically invisible (L → −L). The physical Wick-rotated induced action flips nothing (D_L†D_L = D_E²). |
| ghost stable at a maximum | dead | flipping the whole sector changes no frequency; flipping only the kinetic term leaves PS unbroken |
| family Krein signature (2,1) ⇒ N_gen ≥ 3 | arithmetic true, physics dead | the "negative family" is a Pauli–Villars-type wrong-statistics regulator (heaviest, near-degenerate): two families plus a regulator, not three families; it also needs a declared double trace |
| spacetime boundary as vacuum selector | dead as a selector | it is area-suppressed (matters only for Vol/Area < 0.89/Λ); a single trace, bulk plus boundary, is separable, so its breaking minimum is on the spread ray (4× deeper); for the heat kernel it is literally a negative volume (it flips a₂ with a₄); and the local chiral bag exists only on the doubled Hilbert space (its outside is a Γ-even mass, invisible in the physical Pfaffian; physical Weyl fermions admit no local elliptic boundary condition, the Atiyah–Bott obstruction) |
| the monolith's signature-change surface (6,4) → (9,1) | not the wall | the Majorana wall is signature-blind on the cone (D_L² = D_E²); the (9,1) side has no G-compatible J; the finite Wick rotation (four reflections) is not the signature jump (three) |
| the 761B junction sign W_R = −1/W_L | not the same sign | the source chirality on (pL, pR, aL, aR) is γ_F = (+, −, −, +), not χ₋; γ_F is odd on the Majorana block, so it cannot sign a Majorana potential; it cancels in ± pairs |
| (15,2,2) sign and sextet orientation as one datum | refuted | anti-correlated under every Casimir-monotone mechanism |
| maximum entropy (CCvS entropy is maximised at the SM) | a reading of Q9, not a supplier | the max-entropy/least-action split is underived; applied to gauge fields it flips their sign (the lock) |
| statistics (bosonic partners) | closed in practice | physical, heavier partners leave the residual Schur-convex; exact SUSY defers to D/F-terms, which break Q_em in minimal SUSY left–right models (Kuchimanchi–Mohapatra 1993) |
| Lee–Wick, Legendre duality, GHP on the slice | dead | Lee–Wick poles are timelike while the lock needs Euclidean π < 0; the slice direction is in V₊ |

## 3. What is physically on the other side [C + I; the last item is S]

- A real wall that gaps physical fermions needs a Γ-odd, J-real mass outside.
- PS admits no Γ-odd invariant (its commutant on H_F is four sector scalars), so the outside must be a PS-broken,
  fully gapped phase.
- Cone vacua have rank ≤ 4 on the eight right-handed states, so the outside is a full-rank phase of the linear arena.
  This is the spectral action's own preferred kind of vacuum, the maximally spread direction.
- The boundary then *aligns* the inside with the outside (vacuum transfer, orbifold-like). It does not *select*.
- [S] Suggestive picture: the SM phase, with a rank-one condensate and massless chiral fermions, as the inside or edge
  of a gapped full-rank phase, as in domain-wall fermions (Kaplan; Rubakov–Shaposhnikov). No functional has yet been
  found that makes the inside choose rank one rather than inherit the outside's orientation.

## 4. Revised input count

- No input was eliminated by a mechanism.
- One input is identified with an existing premise: the Majorana-shape input = the KO-6 paper's D5 maximality
  principle = CCM Def. 2.20 on the vacuum (section 1.2).
- The honest list, beyond SM parameters, is:
  - one principle (maximal unbroken algebra / CCM axioms on the vacuum), already used by the kinematic core;
  - the doublet splitting;
  - explicit PQ breaking for m_b;
  - on the extended arena, two anti-correlated colour-partner signs;
    - clarification added later on 23 Sep: once the vacuum is declared through D5, the sextet-orientation sign is part
      of the D5 constraint (on the linear arena, D5 means the Majorana vacuum is the square of a Segre vector);
    - one sign remains, the (15,2,2)-over-(1,2,2) mass ordering, which concerns fluctuation masses, not the vacuum
      (`ADDENDUM_2026-09-23b_D5.md`; `working/R4_referee.md`; `working/P4_referee.md` R2-Q9);
  - two f₂Λ² tunings;
  - N_gen;
  - the Yukawas;
  - the reading decisions (separated reading; the finite Krein form).

## 5. The one decisive calculation left on this line

> **Outcome (run on 23 Sep):** FAIL. See `spectral_route_2026-09/RESULTS_2026-09-23_two_region_boundary.md`.
> - Majorana outsides impose their orientation (Josephson transfer).
> - The custodial-bidoublet outside keeps the rank-one preference but is exactly blind to product versus entangled
>   (U(8) symmetry).

About 1–1.5 days; the referee's prior is about 10%.
- Replace the local chiral bag by a physical two-region problem, with a Γ-odd, J-real outside mass: (a) a full-rank
  Majorana unit, or (b) a custodial bidoublet unit.
- Test (1): does the inside Majorana-shape functional stay Schur-concave?
- Test (2): is its preferred orientation rank one, or merely "aligned with the outside"?
- Test (3): compute the boundary tangential gauge form factor, including the broken generators.
- The code exists (`working/stage3/referee/r1_galerkin_boundary.py`).
- If the line fails, declare the vacuum through the maximal-commutant / CCM axiom as a hard constraint and look for
  predictions of the constrained theory: for example, the radial Majorana quartic with the boundary relations, run to
  m_R.
