# A second framework to test: gauge-anchored quartics (10 November 2026)

*Written at the author's request ("Next seed", 10 Nov), after Test IRU. Exploratory and unrefereed. Tags: [R] the
record, with the source; [I] proposed here; [L] literature from memory, unchecked. The test is
`working/QFP_PROTOCOL.txt`, frozen before any engine number was computed; its results go below its marker.
N = `spectral_route_2026-09/notes/`.*

## 0. Why this seed and not the two named on 10 Nov

Both seeds named at the end of Test IRU are closed by the record in the forms it tested, so neither was developed.
- **Top-form flux integration constants.** "D5 as a constant of integration (the internal unimodular analogue):
  framing only; fails axiom 5" [R: `../constraint_sector_2026-10-27/NOTE.md` l.59; `../framework_design_2026-10-26/
  NOTE.md` l.126: "it changes the bit's status (coupling → constant of integration), not the input count"]. A scan
  of η by a relaxion-type field is MODEL-BUILDING [R: `../obstruction_audit_2026-10-28/NOTE.md` l.83].
- **Coupling-space selection.** Coleman's α's give an energy weight that peaks at degenerate vacua, which is the
  multiple-point principle [R: `../door_h22_sector_selection_2026-10/NOTE.md` §2.2]. On the vacuum shape that
  principle is DEAD at the Pati–Salam scale (the charged orbit is deeper) and closed at M̄_Pl for the gauge-loop
  vacuum (NO-SOLUTION or PLANCK-DEEPER) [R: `../majorana_mechanisms_2026-09-27/SYNTHESIS.md` l.11;
  `../gl_mechanisms_2026-11-06/mpp/MPP_REPORT.txt`]. Maximum-entropy principles are DEAD [R: BP l.694; BRIEF §5].

## 1. The premise [I]

FD §9.2 row 7 (reduction of couplings; quasi-fixed points) is "CLOSED (tested) for the top; other relations not
examined", and the safe-Pati–Salam report lists "reduction of couplings beyond the top" among what is left [R:
`../framework_design_2026-10-26/NOTE.md` l.381; `../safe_ps_full_2026-11-02/REPORT.txt` l.356]. Test IRU examined the
strong-coupling half: scalar terms only, no attractor, and the outcome depends on the start.

Related record entries (added after refereeing, S5):
- Total asymptotic freedom fails for this content at the gauge level (NC §2.1), so its fixed flows were never
  examined for the quartics.
- The same positive-combination argument closed the fixed flows of SO(10)'s 54
  (`../soldering_numbers_scoping_2026-10-29/NOTE.md` l.657–664).
- W1 found the D5 quartic negative at m_R for every B1 start (1296 of 1296 points).
- One agent's estimate found no fixed point for Δ_L + Δ_R along one direction
  (`../majorana_mechanisms_2026-09-27/SYNTHESIS.md` l.8).

This framework is the other half. Its premise P-QFP: the quartic couplings are not declared; they sit at the
infrared quasi-fixed point of the one-loop quartic flow at the gauge and Yukawa couplings the theory has. That is
Pendleton–Ross and Hill's mechanism for the top and Higgs, applied to the 37 quartics [L].

- The quartic flow is 16π² dc/dt = ½Gm(c, c) + γ(g, f, y)·c + s(g, f, y) [R: W1's engine]. With the couplings held
  fixed it has zeros c* of order g². A zero is an infrared attractor if the Jacobian Gm(c*, ·) + γ has all
  eigenvalues positive.
- If one exists, every flow in its basin forgets its start, and the whole scalar potential becomes a function of
  the gauge and Yukawa couplings: the vacuum orbit, the scalar spectrum, the bidoublet's quartic.
- With gauge terms alone a zero needs the linear term to beat the scalar loop times the gauge source. In
  Halperin–Lubensky–Ma [L] many scalars achieve that through the gauge coupling's own running; at frozen coupling
  more scalars make it harder. The Majorana and top Yukawa terms enter s with the opposite sign and help. Whether
  128 scalars with this gauge group have a stable zero is not something to guess: a one-direction estimate made
  before the freeze is borderline. *(First bullet corrected after refereeing, N1: the first version had the role
  of the scalar number the wrong way round.)*

## 2. What would count [I]

- **Success.** A zero that is stable within the parity-even couplings, persists from m_R to 10¹⁶ GeV, and gives D5
  from generic nearby starts. Then (i) is an output, and B1 and λ_N leave the gauge-loop line's premises.
- **Count conserved.** An attractor exists but the vacuum is split or the approach is too slow over the running
  available (as the record found for f, GL NOTE l.474).
- **Excluded.** No stable zero. Then, with Test IRU, the reduction-of-couplings row is examined in both regimes at
  one loop for this content, and it fixes no quartic.

## 3. Limits, stated before the run

- One loop; couplings frozen at each reference point, so a zero is a quasi-fixed point that drifts with g.
- The zero search is not exhaustive. A flow search from random starts backs it up: an attractor with a basin
  would be found by flows even if the algebraic search missed it.
- Content B2 with the bidoublet, no (15,2,2). Generic to left–right-symmetric Pati–Salam with this content (S4).
- A stable bounded zero still needs a declared negative mass² to break the symmetry, so (v) stays.

## 4. Result (10 November; refereed the same day, corrections applied)

**Verdict by the frozen rule: QFP-NONE.** At the record's couplings the quartic flow has no infrared quasi-fixed
point, so the premise supplies nothing. Deviations D1–D7 and results R1–R4 are below the marker of
`working/QFP_PROTOCOL.txt` (frozen prefix f27f964a…31b4). The referee's report is `working/referee_qfp.txt` (2
MUST-FIX, 6 SHOULD-FIX, 8 MINOR); what was done with each item is in `working/DISPOSITIONS_QFP.txt`.

- **The search.** At five reference points (4000 algebraic starts per subspace, 2000 flows) and at seven values of
  the Majorana coupling (1000 starts and 500 flows, parity-even subspace only) no real zero was found and every
  flow ran away.
- **The certificate (added after the frozen run; computer-assisted).** Along a field direction φ, the flow of the
  quartic is a convex quadratic in the 37 couplings, because the scalar loop is a sum of squares (a theorem).
  - Its minimum over all couplings is positive at each of the twelve coupling sets: 0.14 to 0.25 for the best
    library direction at each set (four directions in all), 0.07 to 0.25 for the one direction used at P1. The
    source p·s is 0.21 to 0.41.
  - So no real zero exists, at one loop and at these couplings, whatever the quartics are. This is a certificate,
    not a failed search.
  - Refereed: it reproduces from the model without the fitted tensors, and the D5 direction certifies P1 by itself
    (0.29).
- **Fixed ratios (added after the verdict).** The same certificate holds for c = ρh with the reference coupling h
  running (h = g4², gR²; refereed also f², y3²), the other couplings at their values. This is the Pendleton–Ross
  form. Zimmermann's complete reduction does not exist here at one loop, because b_4 and b_R have opposite signs.
- **A control (added after the frozen run).** With the source scaled down a thousandfold the solver finds zeros
  (14 to 101 per subspace), none of them infrared-stable.
- **Reading.**
  - At these couplings the gauge source outweighs what the scalar loop and the anomalous dimensions can balance
    (loosely the Halperin–Lubensky–Ma situation [L]). With the couplings frozen, every bounded quartic potential
    then leaves its cone at a finite scale.
  - The certificate does not say that this happens within the running available; numerically it does (W1; the
    referee's 573 of 576 starts). Given classical scale invariance (B3), a Gildener–Weinberg vacuum is generic in
    that sense.
  - Its direction is not: it depends on the start (Test IRU) unless the start is shape-neutral (B1).
  - With Test IRU, FD §9.2 row 7's "other relations not examined" is examined in both regimes at one loop for this
    content, at the couplings below. It fixes no quartic there. B1 stays a premise and no input moves.
- **What it rests on.** One loop; content B2 with the bidoublet, no (15,2,2) and no added fermions; and the size of
  the Yukawa couplings relative to the gauge couplings.
  - The library's margin falls with the Majorana coupling (0.25 at f = 0.6, 0.14 at f = 1.2) and is lost at
    f ≈ 1.45 (three equal families).
  - Refereed: certificates exist for every f if y3 ≤ 0.54, for every y3 if f ≤ 1.4, and for every ratio g4/gR.
    Beyond that a search finds no zero up to f = 3.5.
  - The absence is not structural. With the gauge couplings off the quartics have an infrared-stable zero; at W1's
    gauge couplings it appears at f ≈ 3.6–4, above √(4π). Its potential is not bounded below, and D5 is among its
    highest directions, so it would not supply (i) either.
  - Added content could change the result, as model building.
