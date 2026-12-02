# P3, basin weight: scoping (4 November 2026)

*Draft. Not pre-registered, not refereed, nothing committed. Aliases as in `NOTE.md`; R1 = DN §3.1; VBL-D =
`../vacuum_bit_loop_2026-10/working/D_record_check_iter01.txt` (Q2).*

## 0. Short answer

- **The candidate.** Weight each flat class ρ of the internal gauge field by its semiclassical measure in the gauge
  theory on K. That is the Gaussian width of its basin, not its energy. The standard form (Freed–Gompf, Jeffrey,
  Rozansky, for an isolated flat connection with H¹ = 0) [L, from memory]:
  w(ρ) = √τ(ρ) / vol(H_ρ) × (g² R)^{dim H_ρ / 2} × (content factors), where τ is the Ray–Singer torsion of the
  twisted complex and H_ρ is the stabiliser (the commutant of the holonomy in G_422).
- **Most of it is already closed in the record** [R].
  - R1 shows that any functional summing a spectral function over field components is linear in the twist counts t_f,
    and R1's "What it covers" lists analytic torsion, ζ-determinants and dim H. Such functionals obey
    F(W_B) = ¼ F(A) + ¾ F(D), so W_B is never their extremum. VBL-D Q2 confirms this for torsion weights.
  - So √τ, the g and R powers, and every content factor give no selection on their own.
- **The one new ingredient is vol(H_ρ).** It is not linear in the twists. R1 itself flags it (DN l.490): A 5127,
  B 124, C 6.3, D 39.5 in units of vol(T) (SU(4) part). B is not its extremum, but R1 also says that non-monotone
  combinations of several functionals "can peak at B on open regions of their parameters".
- **So P3 reduces to one sharp question:** is there any choice of the linear coefficients, i.e. any coupling, radius
  and content, for which
  log w(s) = Σ_f c_f t_f(s) + c_H dim H_s − log vol H_s
  is uniquely maximal at B-I-I among the 16 sectors?
- **A first look** [A, SU(4) adjoint only, done by hand here; not a result]. With only the 15 (t = 0, 6, 8, 10 for
  A, B, D, C):
  - B beats A and D only for 8c in (−4.96, −4.56);
  - B beats C only for c < −0.745.
  - These are disjoint, so there is no window. Matter twist vectors (the 4: 0, 3, 4, 2) and the SU(2) factors add
    directions, so this does not settle it.

## 1. Proposed kill test (to pre-register; about an hour)

- **Data, computed exactly, not from memory.** For each of the 16 sectors:
  - the twist counts t_f for each field type in the record's content: the gauge fields (15,1,1), (1,3,1) and (1,1,3);
    X_R; X_L; (1,2,2); the cone content;
  - dim H and vol H in G_422 with the trace metric, cross-checked against DN's SU(4) numbers.
- **LP.** Look for coefficients (c_f, c_H) with log w(B-I-I) ≥ log w(s) + δ for every other s, δ > 0.
  - Infeasible → **P3 CLOSED** for every coupling, radius and content in the class. This is a structural result, the
    analogue of R1's linear programs.
  - Feasible → **P3 WINDOW**. Then compute the physical coefficients:
    - the torsion of L(3,1) per character, in closed form: |ζ − 1|-type factors;
    - g at the KK scale from the record.
    Check whether they fall inside. Otherwise the result is a tuning, MODEL-BUILDING.
- **Ambiguities to fix before freezing.**
  - The metric on G, which sets vol H. An overall rescaling is absorbed in c_H; relative factor normalisations are
    not, so the trace metric is declared.
  - The quotient G vs G_PS. Haar basins saw it (DN §4); vol H may too. Run both.
  - Whether ghosts and gauge-fixing contribute beyond √τ, which is linear anyway.

## 2. What would still be needed even if a window exists [I]

- **An origin for the weight.** Inside the 4D Euclidean path integral over M⁴ × K, the same determinants appear as
  exp(−Vol₄ V₁), which is the energetic route NG closed. A torsion/vol(H) weight not multiplied by Vol₄ needs a
  setting where K's own partition function is the measure on sectors: a creation of K "from nothing", or K's
  wavefunction. That is DN class (a) or (c) territory, so it would have to escape those closures' reasons.
- So P3 is worth running only because the LP is cheap and structural. A CLOSED verdict would extend R1 to the last
  nonlinear piece of the one-loop measure, and would close the "one-loop measure" family of sector weights in
  general, not only P3.

**Prior:** low. The hand estimate already fails on the gauge part, and the origin problem is unsolved.
