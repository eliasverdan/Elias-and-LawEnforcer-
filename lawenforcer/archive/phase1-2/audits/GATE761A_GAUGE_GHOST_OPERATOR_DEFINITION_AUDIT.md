# Gate 761A gauge/ghost operator-definition audit

**Date:** 2026-09-01  
**Scope:** exact executability of the maximal Gaussian gauge ledger on the
frozen synthetic Card A; no potential integration, minimization or fit  
**Canonical effect:** none

## Decision

The synthetic card contains all **continuous** gauge coefficients counted by
the maximal manifest: two lengths, six positive bulk coefficients, ten
tangential boundary coefficients and thirty normal-field-strength
coefficients.  It does not define the regulated gauge/ghost operator to which
those numbers belong.

The immediate obstruction is not a missing coupling.  It is the nonzero
boundary form

\[
 -{1\over2}\int_J F_{\mu5}^{T}Z_{\perp,J}F^{\mu5},
\]

including cross-edge blocks, together with an unspecified zero-thickness and
BRST prescription.  In the frozen fixture

```text
normal_derivative_reduction_checked = false
profile_id                         = null
thickness_over_L                   = null
zero_thickness_limit_order         = null
brst_domain_id                     = "synthetic-brst-domain-v1"
ghost_domain_id                    = "synthetic"
```

The two IDs are labels, not definitions.  Therefore the exact current stop is

\[
 \boxed{\text{GAUGE/GHOST ENGINE: NOT EVALUABLE / DERIVATIVE-BRST-DOMAIN}.}
\]

Setting the normal blocks to zero would evade this obstruction, but it would
replace the preregistered maximal Card A by a smaller numerical slice.  The
fixture deliberately has nonzero octet, weak-triplet, neutral-singlet and
charged-singlet junction blocks, so that shortcut is unavailable.

## 1. What the ordinary projector already fixes

With no derivative boundary action, Gate 758 supplies a consistent separated
linear domain:

- unbroken vector components are Neumann and their `A_5` partners are
  Dirichlet;
- broken vector components are Dirichlet and their `A_5` partners are
  Neumann;
- the two Standard-Model vector traces are diagonally identified at the
  junction; and
- orthogonal broken gauge parameters vanish there.

This is sufficient for the reduced reflection determinant used by Gate 761.
It is not sufficient after a general `F_{mu5}` boundary form is turned on.
Such a term contains a normal derivative of `A_mu` and a tangential derivative
of `A_5`; its variation changes both the boundary equation and the symplectic
boundary data.

## 2. Why the normal ledger needs more than a matrix

For a second-order bulk gauge operator the ordinary quadratic-form domain is
an `H^1`-type space.  A boundary trace of `A_mu` exists there, but a separate
trace of its normal derivative does not.  Consequently a formal delta-term
`(partial_5 A_mu)^2` is not yet a closed quadratic form.  One must specify one
of two genuinely different constructions:

1. a higher-regularity self-adjoint extension with explicit enlarged
   boundary variables and jump equations; or
2. a smooth boundary layer of named profile and thickness, followed by a
   stated zero-thickness limit.

The cross-edge entries make this a joint star-graph construction.  Two
independent one-sided Robin rules cannot reproduce, for example, the
off-diagonal octet or weak-triplet coefficient.

The problem occurs in four nontrivial junction sectors:

| sector | frozen block | extra operator datum needed |
|---|---:|---|
| colour octet | real symmetric `2 x 2` | joint short/long normal trace and jump map |
| weak triplet | real symmetric `2 x 2` | same, with the diagonal weak connection fixed |
| neutral singlet | real symmetric `4 x 4` | generator metric, hypercharge/orthogonal basis and four-trace jump map |
| charged singlet | Hermitian `2 x 2` | complex-realification convention and conjugate-sector BRST map |

The leptoquark and Higgs-doublet normal coefficients happen to be zero in the
synthetic fixture.  That numerical fact does not define the four nonzero
blocks above and does not close the maximal theory in a neighbourhood.

## 3. BRST and ghost obstruction

The vector determinant cannot be calculated first and repaired by attaching
the usual `3/2` multiplicity afterwards.  A boundary `F_{mu5}` action mixes
the transverse, longitudinal and `A_5` variations before gauge fixing.  In
background-field gauge at `xi=1`, the ghost boundary condition must be the
BRST image of the same regulated vector domain.  The card supplies neither
that map nor a boundary auxiliary-field action.

An admissible implementation must prove, in one convention,

\[
 s\,\mathcal D_{\rm vector}\subseteq\mathcal D_{\rm vector},\qquad
 \mathcal D_{\rm ghost}=s^{-1}\mathcal D_{\rm vector},
\]

and must show cancellation of the unphysical vector, Goldstone and ghost
factors.  Otherwise the determinant may depend on the gauge parameter or
count a boundary ghost as a physical mode.

## 4. Hypercharge is also an operator output

The algebraic statement `Y=T_R3+X` fixes the unnormalized generator.  The
physical junction field is the one-dimensional Neumann direction normalized
by the complete bulk, far-boundary and junction kinetic metric.  The card's
`generator_trace_convention="synthetic"` does not reference an explicit
metric, and the neutral `4 x 4` normal block mixes the two short and two long
neutral normal traces.

Thus the reduced Gate-761 angle cannot simply be inserted.  The engine must
derive the normalized hypercharge column and its three orthogonal broken
columns from the same regulated quadratic form used in the determinant.

## 5. Minimum honest construction

The shortest executable successor is a **joint thin-collar regulator**, not
another coefficient fit:

1. Choose a common collar coordinate of thickness `epsilon` on both edges and
   a normalized profile `f_epsilon`.
2. Replace every junction normal block by an ordinary bulk-like quadratic
   form `f_epsilon F_mu5^T Z_perp F_mu5` on the joined collar.
3. Include the tangential block, background-field gauge fixing, `A_5`, the
   Nakanishi--Lautrup field if used, and ghosts before variation.
4. Derive the complete transfer/jump matrix at finite `epsilon`.
5. Prove self-adjointness and BRST invariance, then take the zero-thickness
   limit in a preregistered order.
6. Test whether the limit depends only on the serialized `Z_perp`.  If it
   retains profile moments or an order-of-limits choice, those are new matched
   data and the present card is not closed.
7. Only then derive canonical hypercharge, assemble chart-free caps and run
   the determinant, pole/residue and positivity tests.

The first decisive gate for this construction is profile independence.  A
universal limit would convert the current opaque IDs into derived operator
data.  Profile dependence would prove that the thirty normal coefficients do
not by themselves specify Card A.

## 6. Consequence for the working-dynamics track

The charged engines and provisional neutral Pfaffian magnitude show that the
fermion coefficient ledger can be made computational.  The gauge/ghost side
has not reached the same point.  Therefore no combined Wilson potential may
yet be integrated or minimized, and the Higgs remains the Wilson-line/metric
section order parameter rather than a new scalar.

This is a useful narrowing of the programme:

\[
 \boxed{\text{missing gauge numbers: no}},\qquad
 \boxed{\text{missing gauge operator/domain: yes}}.
\]

The next no-fit calculation should derive or refute the universal joint-collar
limit.  Gate 761 and Gate 762 remain closed in either case until the full
gauge/ghost response, eta phase, domain stability and matched RG system are
also supplied.
