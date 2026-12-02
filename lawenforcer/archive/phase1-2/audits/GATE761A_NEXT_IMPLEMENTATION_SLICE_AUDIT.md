# Gate 761A next implementation slice audit

**Date:** 2026-09-01  
**Scope:** noncanonical implementation review subordinate to Gate 761A  
**Inputs reviewed:** the preregistered Gate-761A workplan, maximal Card-A
specification and JSON schema, `validate_gate761a_card.py`, and the full
fermion Schur/Nambu derivation  
**Canonical effect:** none; no gate is edited or reopened

## Decision

The coefficient ledger is sufficiently explicit to begin implementing the
fermion response, and the ordinary and neutral finite-matrix reductions are
algebraically defined.  The full Card-A engine is nevertheless not yet an
executable physical problem.  Two items must be frozen before a scan:

1. an action-derived map from every serialized boundary coefficient and
   `boundary_realization` choice to the actual matrices
   `(A_F,B_F,B_J)` in one fixed Green-form, gamma-matrix, outward-normal and
   BRST convention; and
2. a machine-verifiable numerical protocol fixing validation cards, seeds,
   grids, tolerances, cutoffs, quadrature rules and evidence formats before
   any Wilson minimum is examined.

The smallest scientifically valid engine slice after those bookkeeping
repairs is the exact, nonneutral electric-charge `Q=-1` fermion block.  It
contains the high traces `(ell_L,e_R)`, the corresponding two long
`L_m` components, the full Spin(5) Wilson rotation, and both
`lambda_ell` and `lambda_e`, with three-family noncommuting matrices.  It is
colourless and has no Majorana pairing, so it tests the essential coupled
chiral mechanism without pretending that the unresolved neutral eta branch
has been selected.

This slice must compute a momentum-resolved spectral ratio only.  It must not
search Card-A space or report an electroweak minimum.  Passing it advances
the engine but is not `ENGINE PASS` and does not reopen Gate 761.

## 1. What is already sound

- The schema fixes the graph, fields, supports, projectors, Wilson order
  parameter and common family frames rather than allowing an implementation
  to change theories silently.
- It contains all six bulk gauge coefficients, ten tangential and thirty
  normal gauge coefficients, including the cross-edge junction forms.
- It contains seventeen boundary-fermion matrices, including the coupled
  Hermitian `6 x 6` neutral kinetic form, and all five charged bridges plus
  the complex-symmetric neutral `6 x 6` mass form.  In particular,
  `M_ll=0` is not made a default.
- The validator compiles and its printed count contract is
  `6/10/30/12/180/132`.  It checks exact keys and shapes, finite entries,
  Hermiticity/symmetry, contact semidefiniteness, ordered bulk masses,
  regulator conditionals, evidence hashes and the high-level stop logic.
- The fermion derivation correctly identifies the chart-free matching
  determinant and the fixed-source cap.  A Schur determinant by itself is
  not allowed to lose spectral zeros at a Weyl-response chart pole.
- The neutral construction correctly requires a Pfaffian on the whole
  connected electric-neutral sector, including the neutral component of
  `lambda_ell`, rather than a determinant on the six singlets alone.

## 2. Exact remaining blockers

### 2.1 The schema names a domain but does not construct it

Fields such as `prescription_id`, `trace_map_id`, `jump_map_id`,
`fermion_nambu_domain_id` and `brst_domain_id` are identifiers.  The current
code does not turn them and the Card-A coefficients into concrete
`A_F(p), B_F(p)` and junction matrices with fixed signs.  Until that map is
derived from one boundary action or one smooth-thickness limit, the same
serialized card can correspond to inequivalent self-adjoint operators.

This is the primary physics blocker.  It cannot be repaired by choosing a
numerical matrix card.

### 2.2 The fixed-source cap has no executable normalization yet

The derivation gives both the response chart and the unreduced matching
matrix, but the implementation must still prove in its own conventions that

`unreduced determinant = cap x boundary-response determinant`

and that the product reproduces the Gate-761 shifted-tower anchor.  The
principal second-order prototype does not supply this first-order chiral cap.

### 2.3 Component embeddings are not machine objects

The embeddings `E_h,a` and `E_l,a` are specified symbolically.  Their ordered
Spin(5), chirality, electric-charge and family bases must be encoded once and
tested.  Otherwise a misplaced dagger or independent diagonalization can
change the theory while leaving matrix dimensions valid.

### 2.4 Neutral magnitude and neutral phase are separate obligations

The positive Pfaffian magnitude can be implemented after the ordinary
charged blocks.  A full engine pass additionally requires a compatible Real
structure, regulator signs, eta/spectral-flow branch and Chern--Simons
representative.  None is selected by Gates 758--761.  The charged slice does
not solve or bypass this blocker.

### 2.5 Gauge/ghost response remains independent work

The fermion formula cannot stand in for the coupled gauge/ghost kernel,
normal-field-strength contact prescription, canonical hypercharge
normalization or Wilson-angle kinetic normalization.  These remain necessary
for Card-A completion and a physical Higgs curvature.

## 3. No-fit weaknesses in the current machine contract

The structural validator is useful as a ledger validator, but its present
`engine-ready` result is not by itself a scientific certificate.

- `T2_decoupling` and `T3_analytic_anchors` require nonnegative reported
  errors but impose no maximum accepted error.
- `T6_ultraviolet_control` lets the card supply its own positive cutoff
  tolerance, so an arbitrarily loose tolerance can be chosen after seeing a
  result.  Its predicted falloff is only required to be a nonempty string.
- `T7_domain_stability` records positive margins but does not record or check
  the certified momentum/angle domain, sampling enclosure, root isolation
  error or the requirement that numerical error be smaller than the margin.
- `T8_neutral_completeness` checks four asserted booleans but does not verify
  from the serialized `6 x 6` matrix that both diagonal Majorana blocks and a
  relative phase are actually nonzero.
- An evidence hash proves only that a repository file exists unchanged; it
  does not establish that the file has the expected test ID, card hash,
  engine version, numerical inputs or pass thresholds.
- A deterministic noncommuting structural fixture is now checked in as
  `GATE761A_SYNTHETIC_VALIDATION_CARD.json`; it passes the complete
  schema-plus-semantic structural path and deliberately fails `engine-ready`
  because all eight engine records remain `not_run`.  There is still no
  engine-validation fixture with typed numerical evidence.

These are not reasons to discard the schema.  Fixed ceilings have now been
added for `T2`, `T3` and `T6`, and `T8` directly checks necessary nonzero
Majorana-block and complex-data conditions.  The remaining pre-scan hardening
task is a separately hashed execution protocol plus typed evidence and domain
enclosure records.  The original preregistered workplan remains immutable.

## 4. Smallest exact implementation slice

Implement one module that maps a deterministic synthetic Card-A projection
to the chart-free `Q=-1` fermion spectral ratio

\[
 R_{-1}(p,\theta)=
 {\left|\det \mathbb F_{D,-1}(p,\theta)\right|
  \over
  \left|\det \mathbb F_{D,-1}(p,0)\right|}.
\]

The connected source block must contain, in a declared order,

- high `ell_L` in the `Psi_L` family frame;
- high `e_R` in the `Psi_R` family frame;
- the charge-minus-one doublet and singlet components of `L_m` in one common
  `L_m` family frame;
- the relevant high-far, junction and long-far kinetic matrices; and
- both `lambda_ell` and `lambda_e` inserted before the charge projection.

The module must use the exact matrix transfer for the three Hermitian bulk
mass matrices `M_PsiL`, `M_PsiR` and `M_Lm`.  It must expose both calculations:

1. the unreduced matching determinant, used everywhere and especially at
   chart poles; and
2. `cap x Schur determinant`, used away from chart poles as a cross-check.

There is no adjustable overall `fermion_weight`; spin, charge and family
multiplicities are fixed by the declared field content.  The existing
second-order principal-response prototype remains an analytic bridge lemma,
not this slice.

### Acceptance tests for the slice

Before coding, freeze exact numeric tolerances in the execution protocol.
The test content should then be:

1. one-family zero-contact and zero-bridge limits reproduce the high
   same-projector tower and the long opposite-projector shifted roots;
2. `cap x response` agrees with the unreduced determinant away from chart
   poles and the unreduced expression remains continuous through a response
   pole;
3. zero bridges reproduce the Gate-761 long-spinor determinant and its
   `theta=0` sign result;
4. simultaneous independent family-basis changes of `Psi_L`, `Psi_R` and
   `L_m` leave the ratio invariant, while deliberately failing to transform
   one bridge is caught by a negative-control test;
5. the ratio is even and `2 pi` periodic;
6. the subtracted logarithm has exponential, not power-law, high-momentum
   decay; and
7. a deterministic synthetic card has no Euclidean contour zero on the
   preregistered compact test domain.

The card generator must be fixed by seed and construction rule before the
tests run: ordered bulk spectra from a declared interval, positive contact
forms generated as `X^dagger X`, and bridges generated independently of any
Wilson-potential result.  No measured Higgs, flavour, neutrino or precision
quantity may enter.

## 5. No-fit-safe implementation sequence

1. **Freeze protocol v1.**  Record hashes, seeds, tolerances, momentum and
   angle domains, quadrature/cutoff pairs, root enclosures and typed evidence
   schemas.  Add validator self-tests with one valid fixture and adversarial
   fixtures for each pass condition.
2. **Derive one boundary realization.**  Start with the
   `closed_quadratic_form` branch and derive the coefficient-to-domain map
   from the regulated action.  Do not treat the schema's identifier strings
   as a proof of self-adjointness.
3. **Implement the `Q=-1` chart-free block.**  Run only the seven acceptance
   tests above; do not minimize the integrated Wilson potential.
4. **Complete the other nonneutral blocks.**  Add `Q=2/3` with
   `(lambda_q,lambda_u)` and `Q=-1/3` with
   `(lambda_q,lambda_d)`, retaining their shared `lambda_q` orientation.
5. **Implement the full neutral Nambu block.**  Include the neutral
   `lambda_ell` channel, coupled kinetic `6 x 6`, all blocks of the symmetric
   mass `6 x 6`, and the cap.  First validate the magnitude; then fix and test
   the Real/eta/Chern--Simons phase.
6. **Implement gauge and ghost blocks.**  This includes normal cross-edge
   contacts, canonical hypercharge and the Wilson kinetic normalization.
7. **Run all eight engine tests.**  Only a fully typed evidence bundle may
   produce `ENGINE PASS`.
8. **Only then perform the open-region search.**  Use a separately frozen
   search design.  Do not change the validation card, tolerances or coordinate
   norm after seeing the minimum.

RG evolution is not needed to validate the exact boundary-response algebra
at a fixed matching scale.  It remains necessary for a later physical
Gate-761 evaluation.  During engine construction, all synthetic coefficients
should therefore be declared directly at `mu_star=1/L`; RG must not be used
as an extra tuning path for the Wilson potential.

## Status

\[
 \boxed{\text{CARD LEDGER: CLOSED; FERMION ALGEBRA: DERIVED; NEXT SLICE:
 CHARGED }Q=-1\text{; ENGINE PASS: NOT EARNED}.}
\]
