# Gate 749 minimal SO(6,5) orbifold Higgs-firewall workplan (v94)

**Date:** 2026-08-28  
**Dependency:** Gate 748, `sc748-9322ef0990dcf09e23c1`  
**Mode:** representation-first, no-fit structural redirect

## Purpose

Gate 747 proved that the current `SO(6,4)` carrier contains no colourless weak
four and that `SO(6,5)`, with maximal compact
`Spin(6) x Spin(5)`, is the smallest Lie-algebra enlargement that does.  Gate
748 then closed the particle-triality anomaly but found that current composite
Majorana dynamics miss the required rank-one vacuum.

This gate tests one sharply specified change of course: put the minimal compact
extension

\[
 K_{\Delta,5}=
 \frac{\operatorname{Spin}(6)\times\operatorname{Spin}(5)}
 {\langle(-1,-1)\rangle}
\]

on an orbifold interval and ask whether the four-dimensional Higgs can be the
extra connection component in `Spin(5)/Spin(4)`, rather than an elementary
high-scale scalar.  The test must separate three different claims:

1. existence of exactly one colourless `(1,2,2)` zero-mode carrier;
2. absence of a local high-scale Higgs mass counterterm by the remnant
   higher-dimensional gauge shift; and
3. an actually small Higgs mass relative to the programme's physical scale
   `w`.

It also asks whether orbifold projection removes the Gate-747 mirror-zero-mode
objection and whether Gate-748 particle triality survives the enlarged bulk,
boundary and Majorana sectors.  No radius, warp factor, Wilson angle,
coefficient, threshold, Higgs mass or proton lifetime may be fitted.

## Frozen construction to test

- Write the `Spin(5)` vector as `W_4 + L_1` and use at both interval endpoints
  the involution `P=diag(+,+,+,+,-)`.
- Four-dimensional gauge components have parity `Ad(P)` and the extra
  component has the opposite parity.
- `Spin(6)` is even and untouched.  The intended massless gauge group is
  therefore `Spin(6) x Spin(4)` modulo the inherited diagonal centre.
- The candidate Higgs is the even extra-component zero mode in the four
  generators mixing `W_4` and `L_1`.
- Gate 748's `Z3_PA` is not silently replaced by the centre of `Spin(5)` or by
  an assigned bulk fermion number.  Its action on every bulk/boundary vertex
  must be stated.
- The Gate-748 composite and generic Majorana branches remain distinct.  A
  boundary scalar, projector or Majorana spurion counts as new structure.

## Required derivations

1. Enumerate all ten `so(5)` generators and prove the parity split
   `6 even + 4 odd` for `A_mu`, reversed for `A_5`.
2. Verify that the zero-mode algebra is exactly `so(6)+so(4)` and that the
   four `A_5` zero modes transform as the colourless `(1,2,2)`.
3. Derive the inhomogeneous transformation
   `delta A_5 = partial_5 epsilon + [A_5,epsilon]` and decide exactly which
   local bulk and boundary mass operators it forbids.
4. Distinguish ultraviolet-local protection from the physical Wilson-line
   potential.  Determine its unavoidable scale in terms of `R^{-1}` and test
   whether the present programme derives `R^{-1} << w` or an exponential/
   exact suppression.
5. Decompose the minimal bulk spinor content under
   `Spin(6) x Spin(4)` and show what orbifold parities can and cannot remove
   from the four-dimensional zero modes.  Massive mirror towers must not be
   described as absent.
6. Test every bulk, boundary and Majorana interaction against `Z3_PA`.  A new
   conserved fermion number is not a derivation of Gate-748 triality unless
   their actions are explicitly identified and the Majorana vertex preserves
   the same remnant.
7. Decide whether the construction supplies or forces the rank-one
   Pati--Salam-breaking vacuum.  If it merely adds a brane spinor/Delta VEV or
   an SM boundary projector, record that choice as the remaining input.
8. Price the change of course: extra dimension/topology, boundary
   involution, bulk multiplets, anomaly/inflow data, radion/warp data and
   matching conditions.

## Preregistered kills

- **K1 -- compact/noncompact conflation:** using a compact `SO(11)` model as
  though it were automatically the `SO(6,5)` metric bundle.  Only the compact
  maximal subgroup and shared complex branching may be transported.
- **K2 -- local/physical hierarchy conflation:** calling the Higgs insulated
  merely because cutoff-divergent local masses vanish while
  `m_H^2 = O(R^{-2})` remains.
- **K3 -- boundary-choice erasure:** calling the interval, involution or brane
  content metric-derived without a construction from the v94 bundle.
- **K4 -- mirror erasure:** counting orbifold-odd zero modes as absent from the
  higher-dimensional spectrum.
- **K5 -- baryon substitution:** importing a model's assigned fermion number
  in place of the derived `Z3_PA`, especially if a Majorana term breaks it.
- **K6 -- rank-one assumption:** using an aligned brane-spinor or `Delta` VEV
  without deriving its projector or vacuum.
- **K7 -- scale fit:** choosing `R`, a warp factor or a Wilson angle to obtain
  125 GeV.

## Preregistered exits

- **EXIT D:** the metric-bundle extension, boundary data, Higgs Ward identity,
  low scale, chiral matter, Majorana vacuum and exact baryon triality are all
  derived without a fit.
- **EXIT H:** the minimal extension derives the unique Higgs carrier and its
  local high-scale Ward firewall, but the interval/boundary origin, physical
  low scale or Majorana/rank-one completion remains explicit input.
- **EXIT R:** the representation carrier exists, but the Wilson-line mass is
  still tied to the physical high scale or the required Ward identity fails,
  so this is only a research redirect.
- **EXIT N:** the minimal extension cannot provide even the required
  colourless Higgs zero mode consistently.
- **EXIT X:** dependency, representation, source or payload integrity fails.

## Stop rule

Do not select this branch merely because it resembles a known gauge-Higgs
model.  Select EXIT H only if the parity and Ward calculations work and the
remaining physical-scale/baryon assumptions are displayed.  If the carrier
works but the programme's `w` remains in the Higgs mass, select EXIT R.
