# Can group theory fix the adjoint-exchange data? (29 October 2026)

*Exploratory and unrefereed. Script `kappa_enumeration.py`, output `kappa_enumeration_output.txt`. Nothing here edits a
paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*
- *Origin:* the author's question 1, narrowed to its last open form: is there a group-theoretic reason for the
  su(8)-adjoint exchange to sit in D5's window?
- *Tags:* [R] record; [C] computed here; [A] short algebra; [I] inference.

## 0. Short answer

**No, on what group theory alone can supply [C, I].** Two numbers have to come out right, and group theory decides
neither without a mechanism that says which quantity the couplings follow:
- **κ = c/b** must lie in a narrow band (about 1.01–1.063 at one loop). The record's κ_ref = 1.07 is not derived: it is
  the midpoint of the tree window 1 < κ < 8/7 [R]. Simple ratios fill the band densely (every (n+1)/n with
  16 ≤ n ≤ 99), so a group-theoretic "hit" there carries no weight on its own.
- **η_eff = c₁ + c₃/2 − (3/2)c₁₃** must be positive (the PS currents must couple more strongly than the (15,1,3)
  piece). Its sign flips between natural assignments: proportional to the Casimir gives −1, the inverse Casimir +1;
  proportional to dimension −17/5, the inverse +3.

So the question is not "which number does group theory give" but "which mechanism computes c, b and the three
couplings from one object". The record has no such mechanism [R].

## 1. The data [R]

- `vacuum_bit_loop_2026-10/iterations/ITER_04.md` l.409–440: the exchange of the traceless part of G = HH†, the su(8)
  adjoint 63 = (15,1,1) + (1,1,3) + (15,1,3), at one coupling c gives −c(q − t²/8): a negative single trace and a
  positive double trace, the Li sign automatically. Window b < c < 8b/7 with b = 2c₄; the minimum is then the whole
  rank-one U(8) orbit, with D5 degenerate against entangled rank-one points.
- The degeneracy is lifted by unequal couplings: on the rank-one orbit the exchange is a constant plus η_eff‖S‖², and D5
  wins iff η_eff > 0.
- `vacuum_e2e_2026-10/NOTE.md`: with the full one loop, D5 is the global minimum only for κ ≈ 1.01–1.063 (NLL, one
  family, R); κ_ref = 1.07 lies outside.

## 2. Results [C]

| coupling pattern for (15,1,1), (1,1,3), (15,1,3) | η_eff / c₁ | vacuum |
|---|---|---|
| equal (su(8)-symmetric) | 0 | degenerate |
| proportional to the quadratic Casimir (4, 2, 6) | −1 | entangled, not D5 |
| inverse Casimir | +1 | D5, if κ is in the band |
| proportional to dimension (15, 3, 45) | −17/5 | entangled |
| inverse dimension | +3 | D5, if κ is in the band |
| currents only, (15,1,3) absent | +3/2 | D5 sign, but see below |

- The currents-only pattern is the one with a physical origin: it is exchange of the PS gauge bosons themselves. But
  [R, I]:
  - their one-loop alignment has the wrong sign (Peskin–Preskill, X6);
  - without the (15,1,3) the γ = 0 window closes: Test J's pair costs 5/4 and needs a declared double trace
    γ > c₄/2 (ITER_04 table);
  - their tree exchange is fixed by g, not an independent c, so κ would be set by g² and c₄ together, with no reason
    to land in the band.
- Look-elsewhere [C]: with denominators up to 20 there are 5 rationals in the band; up to 40, 29; up to 64, 76.

## 3. What would count [I]

A single object that produces c, b and the three couplings together: for example a mediator that is itself part of the
finite Dirac operator, so that its exchange and the spectral single trace are traces over one spectrum. The record's
closures cut that off on the strict-K2 linear arena: functionals of spec D_F are U(8)-invariant, so they give η_eff = 0
there (NAS Fact 1; ITL §2), and the fermion-induced sign is the wrong one (`thm:lock`). Outside that arena (the cone,
split regulators) it stays MODEL-BUILDING. So this last form of question 1 is closed in the same place as the rest.

**Verdict: CLOSED-BY-RECORD as a structural origin; the κ band and the η_eff sign stay declared.**
