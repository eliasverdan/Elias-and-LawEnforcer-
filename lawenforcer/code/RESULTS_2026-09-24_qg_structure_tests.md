# Quantum-gravity structure tests G (the gravitational contour) and U (a state principle for the vacuum): frozen protocol (24 September 2026)

*Pre-registered before any computation. Everything above the marker line at the end of this protocol is frozen.
Results are appended below it; deviations are recorded there, and the verdict under the frozen rules is always reported
first.*

*Frozen at creation on the author's instruction of 24 Sep ("lets do 1 and 2"), as for tests A–C. Companion notes:*
- *`notes/contour_question_2026-09-24.md` (the scoping of G);*
- *`notes/missing_ingredients_2026-09-22/working/P_principles.md` and `E_equivalences.md` (the purity analysis U builds on).*

## 0. Purpose, rules and sources

**Why these two.** After the spectral, asymptotic-safety and multiple-point tests, two routes to a structure above the
metric bundle remain untested:
- **G: quantum gravity on the space of metrics.** The fibre is gravity's configuration space, and the construction's
  best kinematic result comes from its Euclideanisation. G asks whether the construction fixes the direction of the
  gravitational Wick rotation. That direction separates the no-boundary weight exp(+24π² M̄_Pl⁴/V), which favours small
  V, from the tunnelling weight exp(−24π² M̄_Pl⁴/V).
- **U: a state principle for the vacuum.** The review showed that the declared vacuum (D5) is exactly "the heavy state
  is a pure spinor, i.e. a Fock vacuum, of the fibre Clifford algebra". It also showed that no energy principle can
  select it (the lock theorem).
  - It named one untested candidate: a quasi-free (Fock-vacuum) requirement on the fibre's fermionic algebra.
  - U states that requirement precisely, derives its consequences, and searches for a source of the complex structure
    it needs. The search includes new candidates on the gravity side.

**Rules.**
1. Nothing above the marker changes after freezing (sha256 of the prefix up to and including the marker line).
2. Scripts: `scripts/qs_G_contour.py` and `scripts/qs_U_purity.py`, each checking this prefix hash at start-up.
   Logs: `results/qs_*_runN_output.txt`. Records: `results/qs_*.json`. Failed runs are kept.
3. Analytic steps are written out in the results and checked numerically wherever a statement can be.
4. A verdict follows the rules of G.5 and U.5 as written here, whatever the analysis suggests afterwards.

**Sources (the setting, not re-derived).**
- V = Sym²(ℝ^{1,3}), with the DeWitt form G = G_{−1/2}: mostly-minus, inertia (6,4). The trace direction η is
  negative.
- **The observer polarisation R_n** (Reading A Prop. 2.1, `paper_reading_A/sec2_fibre.tex`).
  - V₋ is spanned by the three shifts and the conformal mode η.
  - V₊ is spanned by the five traceless spatial modes and the lapse-like mode ℓ = diag(1, ⅓, ⅓, ⅓).
  - The stabiliser is so(6) ⊕ so(4).
  - The Euclidean form is Q_E = G(R_n·,·), which is positive.
- **The physical Euclideanisation** is the time Wick rotation followed by the Gibbons–Hawking–Perry (GHP) rotation of
  the conformal direction (`RESULTS_2026-09-18_qg_tests.md` Q1).
- **The finite Wick rotation** is D ↦ χ₋D, with χ₋ = Γ₆Γ₇Γ₈Γ₉ the Pin lift of R_n. The naive V₋ → iV₋ breaks J-reality
  (Reading A Prop. `prop:wick`).
- **Minisuperspace** (Feldbrugge, Lehners and Turok 2017, arXiv:1703.02076, in units 8πG = 1).
  - The line element is ds² = −(N²/q)dt² + q dΩ₃², with q(0) = 0 and q(1) = q₁.
  - The on-shell action is S₀(N) = 2π²[Λ²N³/36 + N(3 − Λq₁/2) − 3q₁²/(4N)].

## G. The gravitational contour

### G.1 Orientation lemma (to prove or refute)

- **Claim.** Take a path from the Lorentzian fibre form to the Euclidean one (from G to Q_E) that commutes with the
  stabiliser so(6) ⊕ so(4) at every point.
  - Then on V₋ ⊗ ℂ the path is a single phase e^{−iθ(s)}.
  - If its orientation on the shifts is the Feynman one (t → e^{−iθ}τ, θ: 0 → π/2), the conformal mode rotates with the
    same orientation.
- **Checks.**
  - The commutant of so(4) on V₋ ⊗ ℂ is ℂ·1.
  - The time rotation multiplies the shifts by e^{−iθ} and h₀₀ by e^{−2iθ}.
  - The covariant path P(θ) = 1 ⊕ e^{−iθ} ends on the positive form Q_E.
- **Also record.** Whether the coordinate rotation itself commutes with the stabiliser.
  - It acts on h₀₀ = ¼η + ¾ℓ (up to normalisation), which mixes V₊ and V₋. So the lemma needs the assumption that the
    physical path can be deformed to a covariant one with the same endpoint and the same shift orientation.
  - That assumption is recorded as an assumption.

### G.2 The relative Krein sign (to decide)

- **Question.** Does the construction's opposite relative sign between the gravitational and matter quadratic forms on
  the fibre force gravity to rotate against matter?
  - The sign: gravity's form is West-coast and matter's East-coast, and Q_E agrees with gravity on V₊ and with matter on
    V₋ (Reading A Prop. `prop:signs`; the 18 Sep Q2).
  - Rotating gravity against matter is Linde's opposite orientation.
- **Answer rule.** FORCES OPPOSITE only if a derivation from the stated structures fixes matter's time-rotation
  orientation against gravity's. Otherwise the answer is DOES NOT FORCE.

### G.3 Minisuperspace: Picard–Lefschetz classification (numerical)

- **Parameters.** (Λ, q₁) = (3, 2) and (3, 5), i.e. x = Λq₁/3 = 2 and 5: the classical region.
- **Saddles and actions.**
  - Solve S₀′(N) = 0 and compare with N_s = c₁(3/Λ)[√(x−1) + c₂ i].
  - Evaluate Im S₀(N_s), predicted to be c₁c₂ · 12π²/Λ.
- **Convergence regions** of e^{iS₀}:
  - near N = 0, from the 1/N term;
  - at |N| → ∞, from the N³ term.
- **Thimbles.** For each saddle, integrate its steepest-ascent curves K_σ. The Morse function is h = Re(iS₀), and the
  flow is dN/du = +conj((iS₀)′).
- **Contours.** Count the intersections of each K_σ with these candidates:
  - C_L = (0, +∞), the Lorentzian contour;
  - C_E− = {−it}, the Feynman-Euclidean ray;
  - C_E+ = {+it};
  - the two admissible classes that start at 0 from the upper half-plane and end at +∞ or at −i∞.
  - The contributing saddles give each contour's weight.
- **Controls.**
  - K-G1: C_L receives only the upper-right saddle, with weight e^{−12π²/Λ} (FLT's result).
  - K-G2: the numerical saddles and Im S₀ agree with the analytic formulas to 10⁻⁸.

### G.4 Which contour the construction defines

State which contour class the construction's Euclideanisation defines, from G.1 and G.2 together with G.3. Record:
- whether the choice between the Euclidean-first definition (rotate, then integrate) and the causal Lorentzian
  definition (integrate over N > 0, as FLT do) is fixed by anything in the construction;
- whether the conformal-mode orientation of G.1 changes the weight, or only the phase of the prefactor.

### G.5 Verdict rules

- **FIXES-NB / FIXES-T.** G.1 holds without further assumptions, G.2 is consistent with it, and the construction
  defines a contour whose dominant saddle gives the no-boundary (NB) or tunnelling (T) weight.
- **CONDITIONAL.** The construction fixes the orientation (G.1), but the weight depends on a definitional choice it
  does not make: Euclidean-first or causal Lorentzian. Record which weight each choice gives.
- **UNDETERMINED.** G.1 fails, so not even the orientation is fixed.
- **CONFLICT.** G.1 and G.2 imply opposite orientations.

### G.6 Not in scope

Whether a no-boundary weight, extended with Coleman-type parameters, forces the Planck-scale conditions (degenerate
vacua) for the construction's content. That needs its own protocol, and only after G.

## U. A state principle for the vacuum

### U.1 The principle P_U

> **P_U.** The heavy internal state of each family is a pure quasi-free state of the fibre Clifford algebra Cl(V, G),
> positive for the observer's Krein structure. Equivalently, it is the Fock vacuum ψ_J of a complex structure J on V that
> is orthogonal for both G and Q_E.

### U.2 Consequences to establish (analytic, with numerical checks on a Jordan–Wigner Cl(10))

- **(a) Compatibility.** J ∈ O(G) ∩ O(Q_E) ⟺ [J, R_n] = 0 ⟺ J = J₊ ⊕ J₋, with J₊ on V₊ ≅ ℝ⁶ and J₋ on V₋ ≅ ℝ⁴.
  Generic Q_E-orthogonal J fail G-compatibility.
- **(b) Components and stabilisers.** The space of such J has four components: two orientations of J₊ times the two
  types of J₋, which are self-dual and anti-self-dual. For each component record:
  - the chirality of ψ_J;
  - whether ψ_J lies in the right-chiral Majorana carrier (4,1,2);
  - the stabilisers of the vector and of the line in so(6) ⊕ so(4).
  - Expected: dimension 12 for the vector, s(u(3) ⊕ u(2)), the Standard Model; dimension 13 for the line.
- **(c) D5.** For the component that lands in the carrier, the carrier matrix of ψ_J has rank one and is pure.
- **(d) Families.** One J for all families gives one common product line.
- **(e) Residue.** Up to PS gauge, the principle leaves only the discrete component. Record which choice is the Standard
  Model and which is its left–right mirror.

### U.3 Sources of J in the separated reading (each to be checked)

- **(a) PS-invariant one-body operators** on the family space: the commutant of ρ(so(6) ⊕ so(4)) on the 16.
- **(b) The observer involution χ₋** on the 16: its eigenspaces.
- **(c) The coordinate Wick-rotation generator** ρ_V(E₀₀): is it in so(V, G)? If not, it has no Clifford lift.
- **(d) The covariant rotation of G.1** as a real structure. Is there an so(4)-covariant real J₋ with J₋² = −1 on V₋,
  i.e. does the commutant of so(4) in gl(4, ℝ) contain one? Is P(θ) in O(V ⊗ ℂ, G)?
- **(e) Vertical Lorentz generators**, for example the relative boost of two observers. They do not act on the family
  space in the separated reading; this is structural and recorded without computation.

### U.4 Controls

- **K-U1.** The standard Jordan–Wigner complex structure reproduces the review's E3: its carrier Fock vacuum has rank
  one and is pure, with stabiliser dimensions 12 (vector) and 13 (line).
- **K-U2.** The Schur commutant of U.3(a) has dimension 2: one scalar on each of the two PS irreducibles in the 16.

### U.5 Verdict rules

- **DERIVATION.** Some source in U.3 supplies J (up to gauge) in the separated reading, and P_U then forces D5 and at
  least one further consequence.
- **REFORMULATION.** P_U forces D5, together with (d) and (e), but no source supplies J. The remaining input is then
  quasi-freeness plus a discrete choice.
- **FAILS.** P_U does not force D5, or it is inconsistent.

## P. Stated priors (before any computation)

- **G.** CONDITIONAL about 45 %, UNDETERMINED 25 %, FIXES-NB 15 %, FIXES-T 10 %, CONFLICT 5 %.
- **U.** REFORMULATION about 75 %, FAILS 15 %, DERIVATION 10 %.

## D. What these can and cannot conclude

- **G FIXES-NB** would make the smallness and sign of Λ a consequence of the construction's Euclideanisation, as a weight
  rather than a value. **CONDITIONAL** would reduce the question to one standard choice in quantum cosmology, one the
  construction does not make.
- **U REFORMULATION** would replace the continuous vacuum-shape datum by a state principle plus a discrete choice.
  **DERIVATION** would remove the vacuum as an input.
- Neither test touches the coupling values.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 24 September 2026, at freezing)

- **Prefix sha256**, up to and including the marker line:
  `9a88516fe3914369d7ca986899a22f5b1ba5ca443f59219721db4d554dfc054f`.
- **Frozen at creation.** No earlier draft exists.
- **Scripts** `scripts/qs_G_contour.py` and `scripts/qs_U_purity.py` check this hash at start-up.
- **Interpreter:** the Codex 3.12 runtime with `scripts/_deps`, as for the other 24 Sep runs.


## Results: G, the gravitational contour (appended 24 September 2026, after the run)

- **Script:** `scripts/qs_G_contour.py`. **Log:** `results/qs_G_contour_run1_output.txt`. **Record:**
  `results/qs_G_contour.json`. The hash check passes.

### Verdict under the frozen rules: G is CONDITIONAL

- **The two definitions give opposite weights.**
  - The Euclidean-first definition, with the Feynman orientation, gives the no-boundary weight.
  - The causal Lorentzian definition gives the tunnelling weight.
- **The construction decides neither.** Its own input, the polarisation and the conformal-mode orientation, does not
  reach the weight.

### G.1 Orientation lemma: holds, with the recorded assumption

- **Verified numerically** (tolerances 10⁻¹⁵):
  - the stabiliser of (G, R_n) has dimension 21;
  - the commutant of its so(4) on V₋ ⊗ ℂ is ℂ·1 (and ℝ·1 over ℝ);
  - the time rotation multiplies h₀₀ by e^{−2iθ} and the shifts by e^{−iθ}, and leaves the spatial modes alone;
  - at θ = π/2 it maps G_η to G_δ (the 18 Sep Q1.1).
- **The coordinate rotation is not stabiliser-covariant** (|[T, X]| = 0.73), because h₀₀ = ¼η + ¾ℓ mixes V₋ with V₊.
- **The covariant path does what the lemma needs.** P(θ) = 1 ⊕ e^{−iθ} commutes with the stabiliser, ends on Q_E, and
  has the same orientation on the shifts as the time rotation.
- **Conclusion.** Deform the physical path to a covariant one with the same shift orientation. Then the conformal mode
  rotates with the Feynman orientation e^{−iθ}. That deformation is the recorded assumption.

### G.2 The relative Krein sign: DOES NOT FORCE opposite orientations

- The construction's opposite gravity/matter sign is carried by involutions: R_n on gravity's side, and χ₋ on matter's
  (D ↦ χ₋D).
- Involutions carry no orientation. Orientation enters only through the time rotation, which matter and gravity share.
- So nothing here produces Linde's opposite rotation, and G.2 is consistent with G.1: there is no CONFLICT.
- The numerical facts used:
  - gravity's gauge-fixed form is +1 on V₊ and −1 on V₋;
  - Q_E = +G on V₊ and −G on V₋.

### G.3 Minisuperspace

- **Controls.** K-G1 and K-G2 pass in all six cases: x = 2 and 5, each with q₁ real and with q₁(1 ± 10⁻⁶ i).
- **Saddles.** N_s = c₁(3/Λ)(√(x−1) + c₂ i), with S₀ = −c₁(12π²/Λ)((x−1)^{3/2} − i c₂) exactly.
  - The two lower-half-plane saddles carry the no-boundary weight e^{+12π²/Λ}.
  - The two upper ones carry the tunnelling weight.

| contour | status | contributing saddles | dominant weight |
|---|---|---|---|
| C_L = (0, +∞), Lorentzian | admissible (FLT) | upper right only | tunnelling |
| C_E− = {−it}, the Feynman ray | inadmissible: e^{iS} grows as N → 0 along −i | none | none |
| C_E+ = {+it} | inadmissible: grows at +i∞ | none | none |
| C_A: from 0 (upper half-plane) to −i∞, via Re N > 0 | admissible | lower right (plus an even count for upper right) | no-boundary |
| C_B: from 0 (upper half-plane) to −i∞, via Re N < 0 | admissible | lower left (plus an even count for upper left) | no-boundary |
| extra: the real line passing above 0 | admissible | the two upper saddles | tunnelling |

- **Stokes structure.** The c₁ = +1 pair shares Im(iS₀), so a Stokes line runs through N ≈ 1.22. That is the source
  of the even counts. It does not affect the dominant weight, because the no-boundary saddle's count is 1. All
  classifications are unchanged under the ±10⁻⁶ shifts.
- **The origin forces the route.** The no-boundary endpoint N → 0 can only be approached from the upper half-plane.
  So the Feynman direction at the far end (−i∞) is reachable only around one side or the other (C_A or C_B), and both
  give the no-boundary weight.

### G.4 What the construction defines

- **What it fixes.** The construction's Euclideanisation is a statement about the quadratic fluctuation form at a
  point of the fibre. It fixes the real slice (R_n) and, with G.1, the conformal mode's orientation.
- **That orientation doesn't touch the weight.** In minisuperspace it enters only the branch of the prefactor
  (3πi/(2N))^{1/2}. The two branches have equal modulus (verified: 1.8254 at x = 2), so the weight is unchanged.
- **The lapse contour decides.** The weight is set by where the lapse contour ends at infinity.
  - The Feynman orientation of the time rotation sends it to −i∞, giving the no-boundary weight. That orientation is
    standard; nothing specific to the construction enters.
  - The causal Lorentzian definition, N > 0, gives the tunnelling weight.
- **What stays open.** Nothing in the construction fixes the global lapse contour, i.e. the choice between
  Euclidean-first and causal Lorentzian.


## Results: U, a state principle for the vacuum (appended 24 September 2026, after the run)

- **Script:** `scripts/qs_U_purity.py`. **Log:** `results/qs_U_purity_run1_output.txt`. **Record:**
  `results/qs_U_purity.json`. The hash check passes.

### Verdict under the frozen rules: U is REFORMULATION

- **What P_U forces.** The Standard-Model vacuum shape (D5), a common line for all families, and a discrete residue.
- **What is missing.** Nothing in the separated reading supplies the complex structure J. Quasi-freeness therefore
  remains a postulate.

### U.2 Consequences

- **(a) Compatibility: PASS.** J is orthogonal for both G and Q_E exactly when it commutes with R_n, i.e.
  J = J₊ ⊕ J₋. Generic Q_E-orthogonal J fail: |JᵀGJ − G| ≈ 1.5–1.8.
- **(b) Components.** Every block J has a Fock vacuum whose stabiliser is:
  - dimension 12 for the vector, the Standard Model s(u(3) ⊕ u(2));
  - dimension 13 for the line;
  - dimension 24 in so(10), i.e. su(5).

  Of the four components, two land in the family 16: the Standard-Model type, in the carrier (4,1,2), and the mirror
  type, in (4,2,1). The other two land in the 16′.
- **Gauge covariance.** The data are identical on random PS conjugates.
- **Generic J.** Their Fock vacua keep only a 2-dimensional PS stabiliser. These tests used conjugates of a component
  that lies in the 16′; this doesn't affect (a).
- **(c) D5.** The Standard-Model-type vacuum has carrier rank 1 and is pure.
- **(d) Families.** One J for all families gives one common product line. That is the multi-family condition for the
  maximal commutant 24, which is now a consequence rather than a separate input.
- **(e) Residue.** A discrete left–right choice between the Standard-Model type and its mirror.
  - If the theory has a parity exchanging SU(2)_L and SU(2)_R, the choice is a naming convention.
  - Otherwise it is spontaneous parity breaking.

### U.3 Sources of J: none

- **(a) PS-invariant one-body operators.** The commutant of ρ(ps) on the 16 has dimension 2 (K-U2 passes): scalars on
  the two 8-dimensional halves, so no line.
- **(b) χ₋.** On the 16 it has eigenvalues ±1 with multiplicities 8 and 8: no line.
- **(c) The time-rotation generator ρ_V(E₀₀).** It is not in so(V, G) (|MᵀG + GM| = 2), so it has no one-body lift.
- **(d) The covariant rotation.** The commutant of so(4) in gl(4, ℝ) is ℝ·1, so there is no so(4)-covariant real
  J₋. P(θ) is a complex phase on V₋ ⊗ ℂ and not an isometry of G.
- **(e) Vertical Lorentz generators.** These include the relative boost of two observers. They act on the fibre, not
  on the family space of the separate PS bundle; the one reading in which they would act, the identified reading, is
  already excluded.
- **Controls.** K-U1 passes: the Standard-Model-type vacuum has rank 1 and stabilisers 12 and 13.


## Combined reading of G and U (24 September 2026)

- **G.** The construction does not decide between the no-boundary and tunnelling weights.
  - The question reduces to quantum cosmology's standard open choice: Euclidean-first or causal Lorentzian.
  - Euclidean-first gives the no-boundary weight, which favours a small positive Λ. That is Hartle and Hawking's
    result, not a consequence specific to the construction.
- **U.** The vacuum input has a cleaner, Standard-Model-free form.
  - "The heavy state is a pure quasi-free state of the fibre Clifford algebra, positive for the observer's Krein
    structure."
  - With it come one derived consequence (the common family line) and a discrete left–right residue.
  - It is not derived, because no source of J exists in the separated reading.
- **Together.** In the tested forms, quantum gravity on the space of metrics supplies neither the dynamics nor the
  vacuum. The inputs that remain are:
  - the vacuum principle (quasi-freeness plus the discrete choice);
  - the coupling values;
  - the definition of the gravitational path integral, for Λ's weight.

| test | stated prior | outcome |
|---|---|---|
| G | CONDITIONAL 45 % | CONDITIONAL |
| U | REFORMULATION 75 % | REFORMULATION |
