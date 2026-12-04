# Seam O5: the W_B sector's own stability (estimate, 3 November 2026)

*Analytic estimate, made as task A of `../state_rule_scoping_2026-11-03/NOTE.md`. Not pre-registered (no code was run, so
there was nothing to freeze), not refereed. Nothing in the record is edited, and nothing is committed.* *14 Nov (record update): refereed since (3 Nov): the referee block below (l.17) overrides §0 and §1; committed b78f99f (4 Nov).*
- *Aliases: TS = `../../RESULTS_2026-09-30_testS_superselected_D5.md`; TSN = `../../RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`;
  DN = `../door_h22_sector_selection_2026-10/NOTE.md`; VBL = `../vacuum_bit_loop_2026-10/CLOSED.md` (row O5);
  RS = `restatement_paper/restatement.tex` (repo root).*
- *Tags: [R] record, [A] argument here (unrefereed), [L] literature, [I] inference.*

> **Correction (3 Nov, same day).** §0 and §1 below say that sub-case (g)'s kill test "has not been run". That is wrong:
> it ran on 15 Oct and was refereed, with the verdict CLOSED for K = L(3,1) (`../door_h22_g_cs_parity_2026-10-15/NOTE.md`
> §0). Exact LR parity forbids no sector, because L(3,1) admits no orientation reversal, so parity flips every CS term.
> DN's 15 Oct status block records it (DN l.103–110), with the energetic route NO WINDOW
> (`../ng_v5_sector_energetics_2026-10-15/NOTE.md`). So no class DN screened selects the sector on L(3,1). This is a
> screen, not an exhaustion. The S⁵/ℤ₃ variant is scoped in `../o1_s5z3_scoping_2026-11-03/NOTE.md`.
>
> **Referee (3 Nov, `../state_rule_scoping_2026-11-03/working/referee.txt`, with recomputation `o5_numbers.py`: 1 MUST,
> 4 SHOULD, 3 MINOR; all accepted).** These override §0 and §1 below.
> - MUST, the numbers. B = 3.17×10⁵ κ²/c³ (R-independent; formula and scalings confirmed).
>   - B ≥ 540 needs κ ≥ 0.041 at c = 1 and κ ≥ 0.0013 at c = 0.1, not 0.09 and 0.003.
>   - For κ = 1–20 and c = 0.1–1, B = 3×10⁵ to 10¹¹, not "10³–10⁸".
>   - Thin wall needs c ≪ κ/g₄². At the thresholds it fails: c/(κ/g²) is 7–23 there. In the thick-wall regime B scales
>     like θ⁴/(g₄⁴c), about 200/c, which is not safely above 540.
>   - **Grade: STABLE-PARAMETRIC holds only under the explicit condition κ/g₄² ≫ c.** Otherwise it is UNDECIDED.
>   - The 540 threshold uses M_c ≈ 6×10¹⁶ GeV.
> - SHOULD: "D5 is the only minimum in W_B" is [I], not [R]. TS l.488–489 and l.729–733 give one W_B-invariant
>   zero-mode orbit and perturbative stability once the twisted gap beats 2c₂. Finite-amplitude KK modes, the declared
>   X_L and one-loop shifts are outside TS's scope (TS l.711–714).
> - SHOULD: §1's reduction to door H22† is "no screened class selects the sector", not "the direction is closed".

## 0. Result

**O5: STABLE-PARAMETRIC [A], with the moduli of K out of reach (declared). It does not lower the input count. Its
consequence for the state-rule direction is sharper than its grade: inside W_B there is nothing left to choose, so a
state rule must choose the sector, which is door H22†, already screened. The direction reduces to DN's one UNCLEAR
sub-case (g) and its unrun kill test.**

- **Inside the sector.** D5's six shape tachyons carry the twisted characters ω^{±1} and are lifted by the twisted gap
  3/R² wherever that gap exceeds 2c₂ (TS l.30–36) [R]; TSN finds link-consistent spectra that do this (OVERLAP,
  EDGE-ROBUST) [R]. The W_B-invariant zero-mode carrier is a single orbit (TS l.488–495, "the charge by the single
  zero-mode orbit", TS l.729–731) [R]. So in the W_B sector D5 is not chosen among minima: it is the only one.
- **Between sectors: the bounce W_B → trivial** (TS's R7, "not computed (not cheap)", TS l.514).
  - The sectors are not topological: SU(4) bundles on 3-manifolds are trivial (TS l.731) [R], so W_B and the trivial
    flat connection lie in one connected configuration space.
  - But each flat connection is classically isolated: b₁(L(3,1)) = 0 and positive Ricci curvature leave no harmonic
    twisted 1-form, so there is no Wilson-line modulus (TS l.35) [R], and the gauge Hessian at a flat connection is a
    twisted Laplacian on co-exact 1-forms, bounded below by its lowest eigenvalue (co-exact 4/R², TS l.618) [R]. So the
    sector is a classical local minimum with a gap of order 1/R, and loop corrections of relative size g²/16π² cannot
    remove it [A].
  - Estimate [A]. Write the 4D energy densities as: barrier ΔV_b = κ/(g₄² R⁴); splitting ε = c/R⁴ (R2 puts the trivial
    sector lower at tree level, DN l.717; one-loop Casimir terms are of the same form); field distance Δφ ≈ θ/(g₄ R)
    with θ = 2π/3. Thin wall (valid when c ≪ κ/g₄²) gives σ ≈ √κ θ/(g₄² R³) and
    B = 27π² σ⁴ / (2 ε³) ≈ (27π²/2) θ⁴ κ² / (g₄⁸ c³),
    independent of R. A lifetime beyond the age of the universe needs B ≳ 4 ln(M_c/H₀) ≈ 540.
  - Numbers. With g₄² ≈ 0.3 and the least favourable c = 1 the condition is κ ≳ 0.09; with c = 0.1, κ ≳ 0.003. A
    Yang–Mills barrier on a space of size R with holonomy change θ = 2π/3 has κ of order θ² × (volume factors) ~ 1–20
    [I]. So B is of order 10³–10⁸, and the sector is long-lived unless κ is unexpectedly small.
  - What this is not. κ is not computed: a trial path gives an upper bound on the barrier, hence on B, so no trial path
    can certify stability; a certificate needs a lower bound on the minimal-energy path between isolated flat
    connections (an Uhlenbeck-type gap constant on L(3,1)). The thin-wall form and the O(1) splitting c are also
    estimates. Hence STABLE-PARAMETRIC, not STABLE.
- **The moduli of K.** The radion and shape moduli of L(3,1) need a stabilisation, which the record declares (TS l.712;
  RS l.2519–2523) [R]. Their stability is therefore an input, not something O5 can compute. The one condition that can
  be stated: the declared stabilisation must dominate the W_B-dependent Casimir term in the radion potential [A].
- **Thermal history** is selection, not stability: above a temperature of order ΔV_b^{1/4} the sectors mix, and which
  sector the universe ends in is DN's class (c), CLOSED (a Haar quench selects against W_B) [R].

## 1. What this does to the state-rule scoping

- The scoping's dichotomy (D) asked for a framework in which D5 is a local minimum (case 2). W_B is one, plausibly
  long-lived. But the minimum is unique in the sector, so the non-energetic rule of case 2 has nothing to do inside it.
  The choice it would have to make is the sector itself.
- Sector selection is door H22†. DN screened seven classes: energy weights, Coleman α-parameters, history, counting and
  entropy, anomalies and integrality filters, anthropics and uniqueness. All are CLOSED or CLOSED-BY-RECORD except (g),
  a Chern–Simons integrality filter with a Haar quench, UNCLEAR because the filter has no reason in the construction
  (DN l.62, l.719–727) [R]. The scoping's open rows (entropy, self-consistency, modular, selection among minima) are DN's
  classes (d), (c) and (a) once the object chosen is a sector [I]; the entropy row is closed there for the D5-holding
  content.
- So the state-rule direction now rests on one item: **DN's follow-up 2, the kill test for (g)**, stated before any
  analysis (DN l.737–746):
  - derive the 4D θ-terms that a seven-dimensional CS term induces on M⁴ × L(3,1) in each sector;
  - (g) survives only if (i) a factor's induced θ is fractional exactly when its CS(ρ) is, and (ii) exact LR parity
    (𝒦3) forbids the fractional values;
  - it dies if either fails, or if the content cannot induce such a term (TS's bulk is bosonic with families on a
    brane, so the term would itself be declared unless bulk families are used).
- Even a surviving (g) is OPEN-GENERIC at best, and would trade input (i) for the sector, K, its stabilisation, brane
  families and the bulk carrier (RS l.2519–2523). Under R5 that is not a reduction unless (g) also supplies the sector.

## 2. Limits

- No computation was run; every number above is an order-of-magnitude estimate [A/I].
- The bounce is estimated in a 4D effective description with one collective coordinate; the true minimal path on
  L(3,1) may involve several modes and other sectors (the cone's 16 classes, TS T6) as intermediate stops.
- The X_L twisted modes and one-loop corrections to the twisted masses are declared or uncomputed, as in TS l.712–714.
- To certify: a lower bound on the energy barrier between isolated flat SU(4) connections on L(3,1) of radius R, in
  units of 1/(g₄² R⁴).
