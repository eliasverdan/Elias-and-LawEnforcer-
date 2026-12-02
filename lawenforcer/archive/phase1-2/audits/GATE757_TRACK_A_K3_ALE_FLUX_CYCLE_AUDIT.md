# Gate 757 Track A: K3/ALE flux-cycle audit

**Date:** 2026-08-31  
**Scope:** existing v94 K3/ALE/metric-bundle data only  
**Naturalness rule:** no new manifold, no chosen resolution parameter or FI ray, no fitted cycle area, and no reinterpretation of an auxiliary index space as a physical gauge dimension  
**Verdict:** **FAIL — v94 derives an E₆ vanishing-cycle lattice, but not a noncollapsed physical closed two-cycle with a derived area on which magnetic flux can live.**

## 1. Executive result

The closest programme-native candidate is one of the six exceptional
CP¹s in a smooth resolution of the E₆ ALE cap.  Its topology is
real: the cap is a plumbing of six (−2)-spheres, with intersection form
−C_E₆.  What is not present is exactly what the flux mechanism needs:

1. the committed period condition is the singular point
   Σ ⟂ E₆, so every exceptional period and every exceptional area
   vanishes;
2. a nonzero area requires an off-wall resolution, including a Kähler
   direction, effective marking, signed FI ray and overall blow-up scale;
3. the current action does not stabilize those data;
4. K3/ALE is an auxiliary compact index completion, explicitly distinct from
   the Lorentzian physical base and from the presently licensed physical gauge
   connection; and
5. neither a physical gauge bundle nor a primitive flux embedding on an
   exceptional sphere is derived.

Thus v94 canonically supplies a **root lattice and a collapsed endpoint**, not
a physical finite-area flux carrier.  A generic resolution gives such a
carrier only after adding precisely the continuous geometric data excluded by
the no-fit test.

## 2. Hard test

For a flux carrier C, this audit requires all of the following.

| requirement | pass condition | v94 result |
|---|---|---|
| closed class | a compact C with nonzero two-cycle class | **Conditional pass:** six classes exist on a smooth resolved E₆ cap |
| noncollapse | Area(C) > 0 in the selected geometry | **Fail:** all exceptional periods vanish at the committed wall |
| canonical selection | a particular effective cycle/orbit and orientation follow from invariant data | **Fail:** no Kähler direction, effective marking or signed chamber is selected |
| physical location | C belongs to the physical internal/gauge geometry, not only an index completion | **Fail:** K3/ALE is explicitly an auxiliary index completion |
| derived area | the action fixes a stationary finite area without using w | **Fail:** scale and FI direction remain moduli; no joint stationary point is found |
| flux datum | a physical connection, integral generator and primitive N are derived | **Fail:** the current E₆ role is lattice/ALE/McKay, not physical Yang--Mills |

The conjunction fails even though its first, purely topological, item can be
made true on a chosen resolution.

## 3. What is genuinely derived topologically

The K3 lattice contains

\[
  \Lambda_{K3}=E_8(-1)\oplus E_8(-1)\oplus 3H,
\]

and the primitive complement of the colour A₂ inside an E₈ summand
is E₆.  The monolith derives the boundary link
∂P_E₆ = S³/T* and its order-three discriminant channel at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:6232-6269`.  The ADE
classification gives the exceptional intersection matrix as the negative
Cartan matrix at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:4180-4199`, and the
cap is stated explicitly to be a plumbing of six (−2)-spheres at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:6692-6699`.

Therefore, on a **smooth marked resolution**, there are six compact closed
exceptional sphere classes Cᵢ satisfying

\[
  C_i\cdot C_j=-(C_{E_6})_{ij}.
\]

This proves the existence of a candidate topology after resolution.  It does
not prove that the currently selected geometry contains a finite-area sphere,
nor that one root is physically distinguished.  Indeed, component-level
uniqueness is expressly not uniqueness of the continuous hyper-Kähler
resolution parameters
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:5484-5491`).

## 4. Exact collapse obstruction

For the hyper-Kähler triple (ω₁, ω₂, ω₃), the
Kronheimer period/FI dictionary is

\[
  \zeta_i^\alpha\propto\int_{C_i}\omega_\alpha.
\]

The committed condition is

\[
  \Sigma=\operatorname{span}\{[\omega_1],[\omega_2],[\omega_3]\}
  \perp E_6.
\]

Consequently

\[
  \boxed{\zeta_i^\alpha=0\quad\text{for every }i,\alpha}.
\]

This is not an interpretation added by this audit.  Gate 325 calls it the
point on every root wall and exactly the orbifold limit
(`gates/300-399/Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:5-34`), and
states that full three-plane orthogonality is precisely the collapse
condition for all six compact exceptional cycles
(`gates/300-399/Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:52-76`).  The
monolith likewise says these resolution periods vanish exactly in the
zero-size orbifold limit
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:5863-5883`).

After a complex structure and effective orientation are chosen, an
exceptional holomorphic curve is calibrated by a Kähler form J ∈ Σ,
so

\[
  A_i=\int_{C_i}J.
\]

Since Cᵢ ∈ E₆ ⊂ Σ⊥, the selected endpoint gives
Aᵢ = 0 for every exceptional root.  At that endpoint the spheres are
contracted: their resolution classes remain useful lattice/vanishing-cycle
data, but they are not noncollapsed physical surfaces on which a smooth
magnetic two-form can be supported.

The only route to Aᵢ > 0 is to leave the selected wall.  v94 itself lists
the necessary additions: an effective simple-root marking, Kähler class,
signed resolution ray

\[
  \eta_i=\int_{C_i}J,
\]

and compatible orientation
(`gates/300-399/Y14_PERIOD_AFFINE_E6_FI_CHAMBER_GATE_v94.md:98-116`).
These are absent from the current input ledger.

## 5. No canonical individual sphere

Even if noncollapse were granted, the invariant data do not select one of the
six spheres.  The equal-simple-area Weyl-vector candidate is moved by every
simple reflection and has a 51,840-element Weyl orbit; Gate 467 classifies
it as an optional new datum, not a canonical consequence
(`gates/400-499/GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md:143-160`).
The same gate proves

\[
  \operatorname{Fix}\bigl(WE₆\times SO(3)\bigr)=0
\]

on the FI triplet: the positive three-plane supplies no invariant unit
Kähler vector and the retained tensors supply no nonzero covariant first
derivative away from the wall
(`gates/400-499/GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md:162-186`).

This distinction matters for flux.  “Choose a simple root and put one unit of
flux through its sphere” is a valid model declaration only after choosing an
effective chamber and a marking.  It is not forced by the current symmetry
data.

## 6. The area is not dynamically fixed

A smooth family may be written schematically as

\[
  \boldsymbol\zeta=t^2\eta,
\]

where η fixes the relative exceptional areas/chamber and t² fixes
the overall size.  The monolith explicitly identifies its numerical
ζ = εη as a chosen point, calls ε a pure scale,
and says η is a genuine modulus “not derived anywhere”
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:8363-8390`).

Nor does the committed action secretly choose these data.  Gate 552 finds:

- the gravitational ALE action is BPS-saturated and independent of the
  Kähler class;
- a₂ = 0 by Ricci flatness and a₄ is topological; and
- the matter probes have no joint stationary point.

Its conclusion is that nothing in the committed content lifts the cap Kähler
moduli
(`gates/500-599/CAP_KAHLER_STABILISATION_GATE_v94.md:145-171`,
`gates/500-599/CAP_KAHLER_STABILISATION_GATE_v94.md:182-217`).  Consequently
choosing A to reproduce the Majorana scale would be matching, not a
prediction.  The existing no-fit audit states this explicitly
(`audits/GATE753B_GEOMETRIC_ACTIVATION_NOFIT_DRAFT.md:333-335`).

### 6.1 Later Gates 607 and 675 do not overturn the obstruction

Gate 607 is a valuable constructive existence result, but it freezes one
mathematical polarization rather than deriving a vacuum-selected physical
area.  It takes ε = 1/9 and L = 9H₀ + ηρ, with L² = 10,452 and fixed
intersection numbers, and explicitly calls this “one integral ample
polarization”
(`gates/600-699/PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md:137-156`).
Yau's theorem then fixes a Ricci-flat representative in that declared
Kähler class.  But the regular neighbourhood remains topological only up to
isotopy and its numerical realization still needs normal disk-bundle
metrics, a regular radius and collar data
(`gates/600-699/PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md:292-313`).
Thus L² is the algebraic normalization of a chosen auxiliary K3 model, not
a dimensionful area selected by the physical action.

A tubular radius does not repair this.  Gate 611 states that its raw R = 1/64
benchmark is dimensionless and that compactness supplies some smooth tube
only after auxiliary choices, without computing or canonically selecting a
radius
(`gates/600-699/EMBEDDED_E6_TUBULAR_MATCH_GATE_v94.md:184-200`).
Gate 612 likewise says any r is meaningful only in frozen fibre frames and
does not construct a global Kähler/Ricci-flat metric or HYM connection
(`gates/600-699/QUANTITATIVE_E6_TUBULAR_RADIUS_GATE_v94.md:24-32`).
Even a later embedded-radius certificate would measure a chosen plumbing
neighbourhood; it is not the calibrated cycle area ∫C J and supplies no
physical conversion to GeV⁻².

Gate 675 is the strongest committed dynamical challenge to the earlier flat-
modulus result.  Its Coleman--Weinberg functional is decisively nonflat, but
the preregistered result is EXIT FAMILY: it does not force a unique isolated
Kähler point.  The low configurations form near-wall valleys; the deepest
sample lies essentially on a root wall, and the true infimum may involve
partial collapse of outer-leg exceptional cycles
(`gates/600-699/CW_UNIVERSALITY_FORCING_GATE_v94.md:116-173`).
Gate 677 therefore declines the selector as curation and says this failed
challenge strengthens Gate 552's moduli-irreducibility verdict
(`gates/600-699/CW_UNIVERSALITY_ADJUDICATION_GATE_v94.md:52-66`).
Nonflatness is genuine progress, but it supplies neither a unique interior
cycle area nor a stationary no-fit physical scale.

## 7. Why the K3 cycles are not yet physical carriers

The monolith sharply separates the spaces:

> the physical base is Lorentzian X⁴; it is not identified with a smooth
> closed K3; K3 is a compact spin-c index completion supplying a bulk index,
> while S³/T* supplies the observable boundary/deck sector.

This is stated at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:4014-4033`.  The
topology dependency ledger likewise classifies K3, the A₂ ⊂ E₈
placement and the E₆ cap under **auxiliary index completion**
(`gates/500-599/TOPOLOGY_DEPENDENCY_AUDIT_GATE_v94.md:56-75`).

Boundary torsion cannot bridge this gap by itself.  The spin-c determinant
line on the index completion is independent of the physical colour
determinant, and its bulk square is not fixed by boundary holonomy
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:4050-4060`).  In fact,
infinitely many bulk shifts preserve the same primitive boundary class while
changing c₁²
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:4105-4136`).

The closest scalar-activation audit reaches the same ontology boundary.  A
Δ-like multiplet can occur in an E₆ adjoint branching, but the
present physical connection is Pati--Salam-valued and the present E₆ is
lattice/ALE/McKay data, not a licensed physical E₆ Yang--Mills
connection
(`audits/GATE753B_GEOMETRIC_ACTIVATION_NOFIT_DRAFT.md:337-356`).

Thus even a chosen smooth exceptional sphere would not yet carry the required
physical field strength.  A theorem must place the cap cycle in the physical
internal gauge geometry and derive the gauge line/generator and its flux.

## 8. Quotient and physical-space audit

The obvious presently physical spaces do not supply an alternative free
two-cycle:

- the smooth MacDowell--Mansouri S⁴ has H₂(S⁴) = 0;
- the trace factor is one-dimensional; and
- the spherical space form S³/T* has
  H₁ ≅ ℤ₃, hence H₂ = 0 and
  H²_dR = 0.  Its integral H² ≅ ℤ₃ is torsion and
  supports flat/discrete data, not a nonzero de Rham magnetic flux.

The S⁴ and torsion conclusions are recorded at
`audits/GATE753B_GEOMETRIC_ACTIVATION_NOFIT_DRAFT.md:238-243`; the monolith
derives H₁(S³/T*) ≅ ℤ₃ at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:6232-6248` and later
identifies H²(S³/T*; ℤ) ≅ ℤ₃ at
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:6295-6311`.

There is an internal textual inconsistency worth fixing in future prose:
`paper/sm_from_lorentzian_metrics_standalone_clean.tex:3758` says
H²(S³/T*; ℤ) = 0.  The later equation above is the correct integral
statement.  The intended no-curvature conclusion nevertheless survives
because the class is torsion, H²_dR = 0, and H₂ = 0.

Finally, the monolith warns that the ALE resolution of
ℂ²/T* does not apply directly to the physical spatial
S³/T*, because the latter is a free quotient with no fixed points
(`paper/sm_from_lorentzian_metrics_standalone_clean.tex:29679-29684`).

## 9. What would be minimally sufficient

There are two logically distinct ways to turn the conditional topology into a
physical no-fit construction.

### 9.1 Derive, rather than choose, a resolved physical branch

A successor theorem would have to derive simultaneously:

1. a physical embedding of a compact resolved E₆ two-cycle into the
   internal gauge geometry;
2. a selected Kähler direction and effective root orbit;
3. a nonzero signed FI ray η;
4. a stationary, nonzero overall scale t, independent of the target
   Majorana scale w;
5. a physical gauge algebra and integral cocharacter/line bundle;
6. a primitive flux N, including quotient and anomaly consistency; and
7. the condensed endpoint and backreaction/stability of the flux saddle.

Gate 467 gives the corresponding geometry-selector contract at
`gates/400-499/GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md:207-220`.
Gate 756 independently lists the missing physical connection, noncollapsed
cycle, area and flux embedding at
`gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md:345-365`.

### 9.2 Prove complete chamber/scale independence

For a wall operator, an arbitrary smooth resolution can sometimes be only a
regulator.  That is the limited achievement of the canonical orbifold
compression branch.  It does **not** provide a finite-area magnetic flux
carrier: Gate 467 explicitly says the wall-limit result does not select an
off-wall smooth metric family
(`gates/400-499/GLOBAL_K3_ALE_FAMILY_SELECTION_ADMISSION_GATE_v94.md:55-62`).
Because the proposed activation mass is

\[
  m_\Delta^2=-\frac{2\pi |N|}{A},
\]

it depends explicitly on the area.  Scale independence cannot remove A
without also removing the desired physical mass scale.

## 10. Final adjudication

The exact status is:

\[
\boxed{
\begin{array}{c}
\text{derived: }E_6\text{ root lattice, six vanishing-cycle classes, }
\partial P=S^3/T^*;\\
\text{not derived: noncollapsed physical }C,
\ J,\eta,t,\ A(C),\ \text{gauge lift, or flux }N.
\end{array}}
\]

Accordingly:

- **Topology-only question:** conditional **PASS** on a chosen smooth resolved
  E₆ cap.
- **Current selected geometry:** **FAIL**, because that cap is at the collapsed
  orbifold wall.
- **Physical no-fit flux carrier:** decisive **FAIL**.

The minimal missing object is not merely “a two-cycle.”  It is a theorem that
promotes one exceptional orbit into the physical gauge geometry and selects a
finite stationary area and primitive flux from the existing action.  No such
theorem or datum is present in v94.

## Machine-readable result

```json
{
  "gate": "757A",
  "derived_E6_root_lattice": true,
  "resolved_cap_has_six_compact_exceptional_spheres": true,
  "committed_FI_point": "zeta=0",
  "exceptional_areas_at_committed_point": 0,
  "canonical_effective_cycle_selected": false,
  "kahler_direction_derived": false,
  "resolution_ray_derived": false,
  "finite_area_stationary_minimum_derived": false,
  "K3_ALE_is_physical_gauge_geometry": false,
  "physical_flux_bundle_and_integer_derived": false,
  "hard_naturalness_verdict": "FAIL"
}
```
