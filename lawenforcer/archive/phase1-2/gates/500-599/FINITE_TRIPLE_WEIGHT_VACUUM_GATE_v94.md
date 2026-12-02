# Finite-triple trace-weight and vacuum gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 590 — 2026-08-14**  
**Certificate:** `scripts/590_finite_triple_weight_vacuum_adjudication.py`  
**Registered before the certificate was written or run.**

## Question

The canonical finite Pati--Salam triple has two linked failures: its ordinary
spectral trace gives equal gauge normalizations (the already-refuted uniform
coupling boundary condition), and its Majorana composite quartic selects the
rank-two colour/charge-breaking orbit rather than the Standard-Model rank-one
orbit. Can an admissible positive trace weight repair both without inserting
new gauge and scalar coefficients by hand?

The finite module is ordered as `(PL,PR,AL,AR)`, each sector being an
eight-dimensional irreducible algebra--opposite-algebra bimodule (and tensored
with family space). The Dirac graph contains the nonzero edges
`PL--PR`, `AL--AR`, and `PR--AR` from the unified Dirac and Majorana seeds.

Two levels are tested separately:

1. a **strict spectral weight** `Z>0` commuting with the represented algebra,
   opposite algebra, `J`, grading, and the committed finite Dirac operator;
2. a **relaxed gauge-invariant weight** commuting with the two algebra actions,
   `J`, and grading but not necessarily with `D_F`. This is already an added
   trace-functional choice, so any continuous parameters it leaves are to be
   counted as `AX-WEIGHT`, not as a derivation.

## Frozen tests

- **T1 — commutant classification.** By the central idempotents and Schur's
  lemma, an algebra-compatible weight is one positive family matrix per
  sector. `J` pairs `PL` with `AL` and `PR` with `AR`. Commutation with the
  connected `D_F` graph makes the strict weight scalar on all four sectors
  (and on any family blocks connected by the nondegenerate seeds).
- **T2 — all relaxed gauge norms.** If `w_s` is the family trace of the
  sector weight, compute
  
  `N4=3(wPL+wPR+wAL+wAR)`,
  `NL=6(wPL+wAL)`, and `NR=6(wPR+wAR)`.
  
  Therefore every relaxed weight obeys the incidence identity
  `N4=(NL+NR)/2`; with `J`, write
  `(N4,NL,NR)=(6(l+r),12l,12r)`. The strict weight gives equality of all
  three norms.
- **T3 — measured-coupling test.** Since a common spectral moment requires
  `N_i proportional to 1/g_i^2`, test the identity against both the parity
  anchors `(0.664,0.570,0.570)` and the data-forced hypercharge composition
  `(0.664,0.570,0.458)`.
- **T4 — vacuum orientation.** For every positive compatible weight, evaluate
  the pure Majorana-composite quartic. Algebra compatibility leaves its
  orientation dependence proportional to `(r^2-2q)^2`, with a positive
  prefactor. At fixed `r`, compare rank one (`q=0`) and equal-singular-value
  rank two (`q=r^2/4`), and test the derivative at the rank-one boundary.
- **T5 — joint rescue.** Decide whether one weight both matches the couplings
  and supplies a positive rank-one selector. A generator-by-generator gauge
  coefficient or an independent `+kappa_Delta q` is not a trace-weight
  solution; it is the relative-EFT extension already listed by the programme.
- **T6 — source regression.** Confirm that scripts 409--412/the dynamical
  workplan record equal canonical norms, the factor-four anti-selection, and
  the absence of a viable canonical vacuum.

## Pre-registered exits

- **CANONICAL RESCUE:** the strict axioms select a unique positive weight that
  fits the coupling ratios and makes the rank-one orbit stable.
- **PARAMETRIC RESCUE:** a relaxed but independently natural weight does both;
  its new parameters and selection principle must be declared.
- **NO TRACE-WEIGHT RESCUE:** strict weights are uniform; all relaxed weights
  obey an empirically false incidence relation and preserve the rank-two
  preference. Continue only by changing the finite module/calculus or by
  openly adding unequal gauge coefficients and a rank-one scalar operator.
- **MACHINERY FAILURE:** a commutant, normalization, orientation, or source
  regression fails.

No low-energy fit may be used to choose a weight before the admissible weight
space is classified.

*(Everything above this line was written before script 590 was written or
run.)*

---

## Results

**Final execution:** 2026-08-14. **27/27 computed checks passed; 2/2 standard
commutant facts were reported as sourced assertions.** The first execution was
22/23 only because its static source needle searched for `rank two` rather than
the source's hyphenated `rank-two`; the mathematical checks and exit were
unchanged. The final run also regresses the matching-scale issue: neither the
minimal nor `H15` perturbative fork reaches the weighted identity between
`M_KK` and `Lambda`, while the conformal fork moves farther away.

**VERDICT: EXIT NO TRACE-WEIGHT RESCUE.**

There are two nested negative results.

1. A strict spectral weight is uniform. The algebra and opposite algebra make
   each of `PL,PR,AL,AR` an irreducible bimodule; `J` pairs the particle and
   antiparticle blocks; and the nonzero Dirac/Majorana seed graph connects all
   four blocks. Commutation with `D_F` therefore collapses the weight to one
   scalar (apart from disconnected family degeneracies). It cannot change
   `g4=gL=gR`.
2. Even after dropping `[Z,D_F]=0`, every positive algebra-compatible weight
   satisfies
   \[
      N_4={N_L+N_R\over2}.
   \]
   Since `N_i` must be proportional to `1/g_i^2` for one spectral moment, the
   data-forced pair `gL=0.570`, `gR=0.458` predicts `g4=0.504911`, not
   `0.664`. The parity branch predicts `g4=0.570`, also not `0.664`. Running
   the data-forced triple through the programme's registered one-loop PS
   forks does not produce a crossing of the weighted identity below the
   spectral scale.

The vacuum obstruction is independent of that coupling failure. A positive
compatible weight only multiplies the pure Majorana-composite invariant

\[
  (r^2-2q)^2
\]

by a positive number. Its equal-singular-value rank-two value remains one
quarter of its rank-one value, and the rank-one boundary still points downhill
toward rank two. A negative weight would both violate spectral positivity and
make the radial quartic unbounded.

Thus no trace weight repairs either problem, much less both. Unequal
generator-by-generator gauge coefficients and a separate
`+kappa_Delta q` operator remain possible in the relative EFT, but they are
new physical inputs. A genuinely different finite module or fluctuation
calculus would be a new model and should be evaluated as such rather than
described as a normalization of the present one.
