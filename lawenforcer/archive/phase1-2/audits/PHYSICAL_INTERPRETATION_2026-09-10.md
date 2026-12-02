# Physical interpretation for the current graph interaction audit

10 September 2026. This note freezes the interpretation and scope of the requested size–photon interaction classification. It audits existing configuration, propagation and canonical action sources; it does not change an old file, construct a new parent or vacuum, or open a numbered gate.

**Interpretation adopted.** Use the existing carrier-only classical graph EFT: one dynamical spacetime metric, independent gauge and matter fields on the specified intervals, and a positive four-dimensional size field controlling their proper lengths. The original metric bundle supplies geometric and topological carrier information. A derivation of this graph and its dynamics from propagation on the original metric fibre is not assumed. This is the branch explicitly selected in [the canonical reference](</<repo>/canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:17>).

## 1. Three interpretations that must not be identified

| Object | Meaning | What does not follow merely from writing it |
|---|---|---|
| A section g:X->Y, where Y=Lor^+(T*X) | At each spacetime point, g selects one Lorentzian inner product. Its component functions are the dynamical spacetime metric. | The ten fibre coordinates are not automatically ten additional physical spacetime directions or ten particle modes. |
| A field Psi(x,q) on Y | A section over the total metric-bundle space, depending on an independent fibre coordinate q as well as x. | This requires its own propagation operator, domain and physical interpretation of fibre dependence. It is not the same object as the metric section g(x). |
| A quantum wavefunctional Psi[g,A,...] | A state functional on an appropriate space of entire field configurations, once a quantum construction is provided. | It is not a field at a single point (x,q) of Y. The finite-dimensional fibre geometry does not define the state space, physical inner product, constraint implementation or measure. |

The configuration source makes this distinction explicitly at [lines 51–53](</<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:51>). The present branch chooses the first interpretation with additional graph fields. Its fermions are odd sections; a finite-Grassmann classical formulation is not itself a quantum state or a probability distribution over metrics.

The internal graph coordinate r is another supplied object. Current matter fields live on X times an interval with specified representations and endpoint domains. No map identifying r with a retained physical coordinate of the original ten-dimensional fibre has been established. The [geometry-to-dynamics audit](</<repo>/audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md:60>) records this separate reduction obligation. The conclusions here do not use the historical universal naturality-bound claim.

## 2. The actual variables, including the status of R

The current canonical inventory is [specified at lines 32–40](</<repo>/canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:32>): g, b and the 312-coordinate coefficient chart c on X; independent short/long connections A_s,A_l; the junction sigma section; three supplied families of graph Dirac fields; and the relative PQ connection B with its charged scalar Q. The short and long gauge algebras have dimensions 21 and 19. This note uses that existing graph, not the later protected-H or branched successor models.

Several counting distinctions are essential. The 312 coefficient coordinates are promoted matrix fields; their target values and coupling constants are still action inputs. Sigma has eighteen local coordinates, which is not an assertion of eighteen physical scalar modes. The Wilson Higgs is connection transport relative to the endpoint reductions and sigma. The axion is relative PQ holonomy. Neither is an additional independent field beside its underlying connection. Boundary fermion Hilbert coordinates are traces, not new families. The original metric-fibre inertia does not count physical ghosts in this graph theory.

R denotes the compact reduction of the vertical frame bundle, not a spacetime Ricci scalar. In the first configuration step it was an even configuration variable whose dynamical role remained undecided. The propagation step then selected an R-free theory: its physical configuration groupoid omits R, and an optional presentation with R uses pair arrows between reductions. An action descends precisely when it is the pullback of an R-independent action. This is not integrating out a heavy R mode, solving an algebraic R equation, or proving that the older R-distinguishing theory already had this gauge redundancy. See [the exact statement](</<repo>/audits/FOUNDATION_PROPAGATION_REDUCTION_2026-09-07.md:9>) and [the change of arrows and action criterion](</<repo>/audits/FOUNDATION_PROPAGATION_REDUCTION_2026-09-07.md:75>).

If R is retained in a presentation, its operators, domains, metrics, observables and eventual determinant phases must descend together. Identical frozen spectra are insufficient; spacetime-dependent frame changes require their derivative connection terms. [The descent criterion](</<repo>/audits/FOUNDATION_PROPAGATION_REDUCTION_2026-09-07.md:139>) states this explicitly. No independent observer field or Bott module belongs to the present physical inventory.

The gauge connection remains independent field data on an admitted carrier. The carrier-only condition can constrain bundle topology without supplying a pointwise metric-to-gauge soldering or selecting the connection. A witness of bundle isomorphism is not an extra dynamical field. This is the precise limit of [the configuration's carrier selection](</<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:69>).

## 3. What physical size means here

Freeze the canonical s=1 reference, with fixed unit-interval coordinates and

\[
\ell_s=L_0b/4,\qquad \ell_l=L_0b,\qquad G_e=g+\ell_e^2dr^2,
\qquad b>0.
\]

Thus b is a dimensionless scalar marking actual graph proper length relative to the fixed L0. It is not another moving-endpoint coordinate and is not identified with the trace coordinate or an overall scale of the original metric fibre. Only g and b are gravitational variables in this selected action. G_e supplies graph matter coefficients; unrestricted five-dimensional Einstein equations are explicitly absent. Physical masses, gauge couplings, source strengths and boundary kinetic lengths are held fixed while b varies. Holding all dimensionless Card entries fixed would generally define a different model. These choices are frozen at [canonical lines 42–48](</<repo>/canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:42>).

The action contains the chosen Jordan term M²b R(g)/2. After the stated Einstein transformation its radius kinetic coefficient is 3M²/(2b²), but the physical scalar eigenmodes also mix with retained fields, notably the full messenger tower. The simple coordinate r_c=sqrt(3/2) M log b is not automatically a complete normalized mass eigenmode. The full quadratic scalar form, norm and natural boundary row are [given at lines 185–203](</<repo>/canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:185>). A solved messenger profile must not be integrated out and also counted as an independently retained fluctuation.

## 4. Minimal premise package for a bounded interaction classification

The following package defines what the next classification can honestly cover. It adds no claim that the frozen symmetries derive the baseline S2 action.

1. **Fix the physical model and marking.** Use the canonical field/bundle inventory, s=1 graph, reference b=1, original endpoint reductions and essential source/projector identifications, charge conventions and physical length marking. Keep the original metric-bundle/carrier premises. Do not import new H fields, branches, dynamical R or a five-dimensional gravitational parent.

2. **Use the actual symmetries.** Require reality, four-dimensional base covariance and the full graph gauge transformations, including independent allowed junction values acting on sigma and the relative PQ structure. The residual electromagnetic group alone is insufficient for admitting a bulk interaction. Do not silently add family universality, physical CP, a larger parent group or five-dimensional isotropy. The actual arrows are recorded in [configuration lines 55–67](</<repo>/audits/FOUNDATION_CONFIGURATION_2026-09-07.md:55>).

3. **Bound the operator sector explicitly.** For the direct leading size–photon question, classify parity-even, local two-base-derivative terms quadratic in tangential gauge curvature, including permitted bulk and endpoint coefficients and their first scalar jets at the reference. Allow smooth coefficient dependence on the existing gauge-invariant scalar data; constants are an extra restriction. A finite tensor basis or a finite set of Taylor jets is not a finite-dimensional classification of all smooth actions. CP-odd terms, higher derivative form factors, loop effects of other interactions and scalar-normalization changes need separately stated sectors.

4. **State support and domain rules.** Graph-local additions form a useful bounded class. They do not exhaust every term allowed by the baseline's locality: the existing Wilson selector is local on X but nonlocal along the interval, as [canonical line 135](</<repo>/canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:135>) states. Freeze essential identifications, and derive natural endpoint equations from each candidate action. Requiring every nonlinear natural row to remain unchanged is a stronger optional witness subclass. Boundary kinetic additions must not be omitted from a broader classification merely because they change a natural row. The existing purely tangential bulk witness satisfies even the stronger unchanged-row requirement.

5. **Fix the comparison data.** For the clean interaction test, retain the reference vacuum, photon calibration and entire quadratic scalar/gauge/domain data; vary only allowed terms whose expansion starts at cubic order about F_mu nu=0. Internal Wilson transport may remain nontrivial. Positivity is checked in the admitted field neighborhood. Operators changing the quadratic action can be considered separately, but then their effects on calibration, mode mixing and stability must be recomputed rather than implicitly held fixed.

6. **Compare physical responses.** Work modulo integration by parts and legitimate field redefinitions with all induced terms and sources transported. Normalize the photon using its calibrated Z_star>0 and use actual normalized scalar modes. If a deformation changes only the b dependence of the photon coefficient, with delta b=v_i phi_i and fixed quadratic data, its vertex shift is

\[
\Delta g_{i\gamma\gamma}=\frac{v_i}{Z_\star}\,
\Delta\!\left(\partial_b Z_\gamma\right)_\star.
\]

For general scalar-dependent coefficients in the fixed physical charge-generator sector, use the full directional derivative along the normalized mixed scalar mode, not just a derivative in an arbitrarily named radius coordinate. If the photon embedding varies, its scalar-derivative vertices and frame transport must also be included. A mode with v_i=0 is not the existing radius witness. The source proof and compact-background interpretation are at [matching-obstruction lines 41–54](</<repo>/audits/MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md:41>).

This package isolates a physical local vertex and the response to marked size. It does not assert asymptotic scattering states on the compact gravitational reference or an observed radion. At a specified perturbative order, an allowed finite matching term must also be included at that order. The allowed-class question must be kept separate from the value obtained after choosing a particular matching prescription.

The canonical action itself confirms why an interaction classification is needed: additional portals, scalar nonminimal terms, boundary gauge kinetic terms and finite higher-curvature coefficients were set to zero as reference selections, not excluded by the geometry. See [the matching ledger, lines 215–216](</<repo>/canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:215>).

## 5. What an actual higher-dimensional interpretation would require

Treating the original Y as a physical total space would be a different theory. It requires an explicit total metric and physical field content, a causal/positive-norm propagation prescription and operator domain for the indefinite fibre, an action and gauge principle, and a construction selecting the retained graph states. It must account for discarded transverse states, threshold terms, normalization and the range where the reduction is reliable. Fourteen-dimensional heat weights cannot be transferred unchanged to a finite one-dimensional graph: the ultraviolet carriers differ. This is the existing [C17-CARRIER limitation](</<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:39>), not a new universal impossibility theorem.

A genuine five-dimensional geometric parent for the current intervals would also be additional input. Its higher-dimensional covariance, boundary resolution, off-ansatz metric fluctuations and consistency of retaining only g,b would have to be specified and checked. The tensor G_e used in the current graph action does not by itself impose that parent symmetry or remove its boundary matching terms. A positive auxiliary metric or Bott confinement operator likewise does not automatically supply the physical reduction of the original indefinite operator.

The present classification therefore has a precise and useful target: determine what interactions the **already selected graph interpretation** permits at the stated order, and which genuinely change a normalized size–photon response. Any principle later proposed to forbid or compute one of those freedoms can then be assessed against an explicit physical interpretation and operator class.
