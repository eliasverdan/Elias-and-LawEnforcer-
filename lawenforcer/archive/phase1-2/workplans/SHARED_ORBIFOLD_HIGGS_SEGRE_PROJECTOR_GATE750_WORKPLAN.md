# Gate 750 shared-orbifold Higgs/Segre-projector workplan (v94)

**Date:** 2026-08-28  
**Dependency:** Gate 749, `sc749-ed0f4b0fe90a315c471e`  
**Mode:** boundary-representation first, no-fit structural test

## Purpose

Gate 749 derives exactly four colourless `Spin(5)/Spin(4)` extra-connection
zero modes and their classical local gauge-shift firewall, but its frozen
same-endpoint construction does not select the rank-one `Delta` orbit.  It
also proves that the ordinary positive one-copy spectral trace cannot supply
the missing purity sign.

This gate tests a distinct structural possibility exposed by that no-go:
extend the programme's already displayed colour/lepton trace parity to the
same physical `Spin(5)` orbifold that carries the Higgs.  The goal is to ask
whether boundary conditions can remove every coloured and left-weak `Delta`
zero mode so that rank one is kinematic, while retaining exactly one Higgs
bidoublet and Gate 748's compensated particle triality.

The gate does not assume that the present fibre-internal `S1/Z2` is already a
physical fifth gauge dimension.  It tests a candidate completion and records
that promotion, the interval scale and the endpoint equivariant structure as
new inputs unless independently derived.

## Frozen construction to test

- Bulk compact gauge group
  `K_(Delta,5)=(Spin(6) x Spin(5))/<(-1,-1)>` on a physical interval.
- On the `Spin(6)=SU(4)` fundamental use the normalizer intertwiner
  `P4=diag(+,+,+,-)`.  It is not literally an `SU(4)` element; only its
  induced automorphism and a globally consistent representation lift may be
  used.
- On the `Spin(5)` spinor use `Omega5=+1` on `(2_L,1)` and `-1` on
  `(1,2_R)`.  Its adjoint fixes `Spin(4)` and reverses the four coset
  generators.
- Endpoint automorphisms are
  `P0=(P4,Omega5)` and `Ppi=(1,Omega5)`.
- The scalar completion is `Delta5=(4,4_5)`, with intrinsic endpoint signs
  `eta0=+1`, `etapi=-1`.
- `A_mu` follows the adjoint parities and `A5` has the opposite parities.
- The Majorana arrow remains the strict composite `H_R=Delta Delta`; no
  independent `X_R` is imported.
- `Z3_PA` retains the Gate-748 charges.  A new assigned fermion number is not
  an allowed substitute.

## Required derivations

1. Prove that the two automorphisms preserve the diagonal central quotient,
   admit parity-square-one intertwiners on `(4,4_5)`, and obey the interval
   consistency relation.  Resolve rather than hide `det(P4)=-1`.
2. Enumerate the gauge zero modes.  Verify one colourless `(1,2,2)` `A5`
   Higgs, no scalar leptoquark zero mode, and the exact boundary/intersection
   gauge algebras.
3. Derive the four `Delta` parity pairs for
   `(3,2_L),(1,2_L),(3,2_R),(1,2_R)` and prove that only `(1,2_R)` is
   `(+,+)`.
4. Prove that the surviving field has
   `Delta_(aI)=d_a delta_(I,l)`, hence every `2x2` minor and the composite
   `(1_R,6)` projection vanish identically.  Distinguish `rank<=1` from the
   still-missing nonzero activation.
5. Verify that the Gate-748 VEV compensator belongs to the boundary-preserved
   colour/B-L subgroup, commutes with both parities and yields the same
   baryon-triality action if `d` acquires a nonzero neutral VEV.
6. Enumerate bulk-fermion zero modes.  Do not erase any doubling forced by
   `P4`, massive towers, boundary-localised anomalies, parity anomalies or
   possible Chern--Simons inflow.
7. Test scale coherence.  A single flat radius may not be assigned both the
   high Pati--Salam/`Delta` scale and the low Wilson-Higgs scale.  Reusing the
   committed trace gap, choosing a few-TeV radius, warping, localisation and
   collective suppression must be separately priced.
8. Determine whether any current spectral or boundary term activates the
   projected `Delta` zero mode without a chosen sign.  Projection alone is
   not activation.
9. Evaluate the zero-mode Hessian induced by the bulk covariant derivative
   `|D5 Delta5|^2` at a putative high-scale right-doublet VEV.  The Higgs
   firewall fails if the `Spin(5)/Spin(4)` generators map that VEV into the
   projected heavy partner and generate an `O(g5^2 w^2)` `A5` mass.

## Preregistered kills

- **K1 -- determinant erasure:** treating `P4` as an `SU(4)` element without
  constructing its normalizer/automorphism lift.
- **K2 -- local/global conflation:** a Lie-algebra parity table is not a
  globally defined quotient-bundle orbifold action.
- **K3 -- boundary derivation erasure:** the successful table does not prove
  that metric data force `P0,Ppi` or a physical interval.
- **K4 -- zero/one conflation:** `rank Delta<=1` includes `Delta=0`; no
  Majorana scale follows without activation.
- **K5 -- double-use of one flat radius:** a radius giving a weak Wilson Higgs
  cannot simultaneously be called the high trace/leptoquark gap without an
  explicit derived separation mechanism.
- **K6 -- matter erasure:** colour/lepton-splitting parities can require
  multiple bulk multiplets; massive mirrors and localised anomalies remain.
- **K7 -- baryon substitution:** boundary gauge breaking or an imported
  fermion number is not the Gate-748 Ward theorem.
- **K8 -- branch mixing:** no fundamental `X_R` or its tuned potential may be
  imported into the strict composite branch.
- **K9 -- fit:** no radius, warp factor, bulk mass, boundary mass, activation
  coefficient, Wilson angle, Higgs mass or proton lifetime may be fitted.
- **K10 -- bulk-VEV sequestering erasure:** higher-dimensional gauge symmetry
  forbids a bare local `A5^2`, but it does not forbid the gauge-invariant
  `Delta5^dagger A5^2 Delta5` term already contained in
  `|D5 Delta5|^2`.  A nonzero high-scale Hessian is a direct failure of the
  shared-bulk construction, not a small threshold to ignore.

## Preregistered exits

- **EXIT D:** global orbifold geometry, scale, Higgs Ward identity, projected
  rank-one nonzero vacuum, complete matter/inflow and baryon triality are all
  derived from metric data without a fit.
- **EXIT P:** the declared endpoint construction exactly gives the Higgs
  firewall and a particle-triality-compatible kinematic Segre projector, but
  its physical interval/scale, activation or quantum completion remains input.
- **EXIT G:** the local parity/projector table works but the global quotient
  lift, matter spectrum, compensated remnant or high-scale Higgs Hessian
  fails.
- **EXIT N:** the endpoint construction cannot simultaneously retain the
  Higgs and the desired `Delta` zero mode.
- **EXIT X:** dependency, source, representation or payload integrity fails.

## Stop rule

Select EXIT P only if the global automorphism lift, exact zero-mode tables,
rank ideal and compensated remnant pass **and** the shared bulk `Delta` does
not generate an `O(w)` `A5` Hessian.  A projected zero field is not a Majorana
vacuum.  If one flat interval still ties the Wilson mass to a high scale,
retain the scale obstruction explicitly and do not choose a radius.
