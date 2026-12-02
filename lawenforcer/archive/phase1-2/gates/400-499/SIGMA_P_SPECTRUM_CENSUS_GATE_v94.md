# Sigma_p primordial-spectrum census (v94, script 480)

**Registered 2026-08-04, before evaluation.**  Sections 0-4 were written and
saved before the code ran.  Section 5 records the result.

## 0. Why this gate exists, and what it is a scout for

Gate 479 closed the inflaton census (EXIT A) and, with gates 469/471, left
the framework with **no inflationary mechanism of either type**.  That
yields the prediction $r=0$, but it also creates an explicit structural
debt, recorded in that gate: **the measured $n_s=0.9649$ and
$A_s=2.1\times10^{-9}$ now have no source in the committed content.**

The natural place to look is the boundary, not the bulk --- the framework's
own selection theorems say the bulk is structure-blind and all structure
enters at boundaries, and gates 447-457 made that precise at the cap.  The
past/signature-change boundary $\Sigma_p$ is the cosmological analogue.

**This gate is a scout, not the calculation.**  It asks only whether the
full Hartle--Hawking two-point computation is *well-posed* before anyone
commits to it.  Three outcomes are possible and all three are useful: the
spectrum is determined (do the calculation), a free slot exists (the
spectrum costs a new input, and the ledger must grow), or the framework
lacks the mechanism entirely (the debt is structural and must be stated as
such).

## 1. What is enumerated

**The committed $\Sigma_p$ data**, grep-verified against the record: the
$\sigma$ integration constant / state datum, $\ell_{cc}$, the
Hartle--Hawking no-boundary condition, the topology measure, and the
$\Z_3$ topological superselection rule.

**The mode basis.**  Any $\Sigma_p$ two-point function lives on the exact
$S^3/T^*$ scalar tower, which gate 471 computed from binary-tetrahedral
character theory: the tower starts at $n=6$ with degeneracy $7$ and
$\lambda_6=48/R^2$.  This gate regresses those three values before using
them.

## 2. Tests (declared before evaluation)

- **T1 provenance.**  The committed $\Sigma_p$ data are quoted, not
  invented; verified by grep against the monolith.
- **T2 mode basis.**  Regression on gate 471: tower starts at $n=6$,
  $d_6=7$, $\lambda_6=48/R^2$.
- **T3 symmetry census.**  How many free functions does a
  $T^*$-invariant, deck-invariant scalar two-point function on the tower
  carry?  By Schur it must be diagonal in the harmonic label, so the
  answer is one sequence $P(n)$ --- the question is whether $P(n)$ is fixed
  or free.
- **T4 does HH fix it?**  The no-boundary condition imposes Euclidean
  regularity on the cap.  Per mode the fluctuation equation is second
  order, so it has a two-dimensional solution space; regularity selects
  one ray.  If that argument holds, $P(n)$ is *determined* up to overall
  normalisation, and the normalisation is itself fixed by committed
  geometry.
- **T5 the decisive test --- dynamic range.**  Even a determined $P(n)$ is
  only useful if it can reproduce the *observed* spectrum.  Two sub-tests,
  both quantitative:
  (a) **Observability of the IR cutoff.**  Using the committed relation of
  gate 443, $\chi_*/R=\sqrt{|\Omega_K|}\times3.12$, map the tower's hard
  cutoff $n=6$ onto a multipole and ask whether it falls inside the
  observed range $\ell\gtrsim2$.
  (b) **Scale-invariance over the observed range.**  The CMB spans roughly
  three decades in wavenumber.  Without a stretching mechanism, modes never
  exit a horizon, and the gate must ask explicitly whether the framework
  possesses *any* committed mechanism able to produce near-scale-invariance
  across that range.

T5(b) is the test this gate exists to run.  It is the one that can return
bad news, and it is registered as decisive.

## 3. Exits (declared before evaluation)

- **EXIT A -- WELL-POSED, DO THE CALCULATION.**  $P(n)$ is determined and
  the framework has a mechanism capable of the observed dynamic range.
  Reading: the full HH two-point computation is worth committing to.
- **EXIT B -- FREE SLOT.**  A committed $\Sigma_p$ datum controls $P(n)$
  and is not fixed.  Reading: the primordial spectrum costs a *new
  irreducible input*; the interface ledger grows from four entries to five,
  and that must be stated rather than absorbed.
- **EXIT C -- MECHANISM ABSENT.**  $P(n)$ may be determined in principle,
  but the framework has no mechanism to deliver the observed spectrum over
  the observed range.  Reading: gate 479's debt is **structural**, the HH
  two-point calculation as originally conceived is *not* well-posed as a
  route to $n_s$/$A_s$, and the honest statement is that the framework
  requires an additional ingredient it does not currently have.
- **EXIT D -- UNDECIDABLE** from the committed record; name what is missing.

## 4. Guard

A negative result here is a real finding about the framework and must be
reported as prominently as a positive one.  This gate must not be allowed
to conclude "more work needed" when the honest reading is "the mechanism is
absent".  Nothing here changes $r=0$ (gate 479) or touches the cap sector.

## 5. Result (script 480, 9/9 -- **EXIT C, MECHANISM ABSENT**)

### 5.1 What the boundary route does supply

Two positive findings, both clean:

- **T3/T4 -- the state is not a new input.**  A `T*`-invariant,
  deck-invariant scalar two-point function on the tower commutes with the
  full isometry action, so by Schur it is diagonal in the harmonic label
  and carries exactly one free sequence `P(n)`.  The no-boundary condition
  then determines `P(n)`: per harmonic the fluctuation equation is second
  order, and Euclidean regularity on the cap selects one of its two
  solutions.  **EXIT B does not fire --- the interface ledger does not
  grow.**
- **T2 -- the mode basis is exact**, regressed against gate 471
  (`n=6`, `d_6=7`, `lambda_6=48/R^2`).

### 5.2 What it does not supply --- and the two ways it falls short

**T5(a): the hard IR cutoff is not observable.**  Using the committed
gate-443 relation `chi_*/R = sqrt(|Omega_K|) x 3.12` at the Planck bound
`|Omega_K| < 0.0056`, the tower's `n=6` cutoff maps to `ell ~ 0.14` ---
*below* the observed range, which begins at `ell = 2`.  Observable
multipoles correspond to `n ~ 9` to `~10700`, deep in the tower's
continuum-like regime.  So the one exact structural feature the discrete
tower offers is not a hidden prediction, consistent with gate 443's
independent CMB-silence result.

**T5(b), the decisive test: no accelerating background exists.**  The CMB
spans ~3.1 decades in wavenumber.  Producing a near-scale-invariant
spectrum there needs a mechanism that places modes outside a causal
horizon and returns them.  The committed inventory is empty:

| mechanism | status |
|---|---|
| inflaton | ABSENT (gate 479, EXIT A) |
| induced `R^2` scalaron | ABSENT (gate 469, exact by dimension) |
| anomaly-induced de Sitter | EXCLUDED (gates 469/471) |
| HH state alone | supplies a STATE, not a background evolution |

### 5.3 Verdict, and the instruction it carries

**The missing object is the background evolution, not the boundary state.**
Gate 479's debt is therefore **structural**.  The full Hartle--Hawking
two-point calculation is **not well-posed as a route to `n_s` and `A_s`**
and should not be commissioned on that basis --- which is precisely what
this gate was sent ahead to determine.

`r = 0` (gate 479) is untouched and remains a genuine falsifiable null.
What is now explicit is that it arrives bundled with a real gap rather than
as free profit.

### 5.4 The well-posed successor

The question the framework actually faces is not "where is the spectrum?"
but **"where is the accelerating epoch?"**.  The natural successor is the
direct analogue of gate 479 applied to backgrounds rather than scalars: a
census of every committed candidate for an accelerating epoch --- bounce /
signature change at `Sigma_p`, the geometric `Lambda_geom > 0` from
`R_F = -36`, tower dynamics, and any other --- run against the same style
of declared criteria.  If that census also closes empty, the framework has
a stateable structural limitation in its cosmological sector, which is a
publishable honest result and an exposed surface a referee would find
regardless.

