# Gate 761A existing gauge-engine reuse closure audit

Date: 2026-09-01  
Status: **noncanonical read-only audit**  
Decision code: `761A-GAUGE-ENGINE-NOT-CLOSED`  
Scope: live v94 source-bearing tree plus the archived gate/probe tree; generated publication and verification copies were treated as duplicates, not independent definitions.

## 1. Question and hard answer

Question: does the present v94 repository already contain a gauge/Goldstone/`A_5`/ghost quadratic operator, boundary variation, jump or collar prescription, BRST complex, and determinant prescription that can be assembled into the Gate 761A Card-A gauge engine **without adding a new structural input**?

Answer: **No.** The repository contains all of the following separately:

1. a derivative-free self-adjoint projector domain for the bare two-edge gauge graph;
2. the complete Card-A coefficient ledger, including all 30 normal `F_{\mu5}` coordinates;
3. scalar Robin/delta-jump, collar, transfer-matrix, and relative-determinant exemplars;
4. an exact boundaryless compact/ultrastatic BV/BRST gauge-ghost cancellation;
5. an uncoupled long-edge gauge determinant and a positive principal-response prototype.

It does **not** contain the common closed quadratic form/domain which makes the nonzero normal `F_{\mu5}` matrices act on `A_\mu`, `A_5`, the longitudinal sector, `c,\bar c,B`, and the junction variables while preserving BRST. Nor does it contain a selected smooth collar whose zero-thickness limit produces that form. Consequently the existing determinant formulae do not yet have a licensed full gauge/ghost operator to take the determinant of.

This is a missing structural definition, not a missing fitted number. Choosing one of the admissible boundary polarizations, boundary phase-space enlargements, or smooth profiles would be **new input** even if no new continuous Wilson coefficient were introduced.

## 2. Exact Card-A target

The frozen target is fixed by:

- `workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md:39-55`: two lengths; six bulk gauge coefficients; ten tangential coefficients; all normal `F_{\mu5}` coefficients, including cross-edge entries; fermion blocks; a self-adjoint thin-boundary/gauge-fixing/regularization prescription.
- `workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md:61-88`: a coupled gauge/ghost kernel and the determinant/Pfaffian ratio are required.
- `workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md:90-115`: tests `T1`--`T8`, including the positive Euclidean-domain test `T7`.
- `workplans/GATE761A_MAXIMAL_GAUSSIAN_BOUNDARY_RESPONSE_WORKPLAN.md:139-149`: an undefined block, domain, eta prescription, or determinant makes the result `NOT EVALUABLE`.

Card identifiers and field counts are fixed by:

- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:34-60`:
  - graph: `gate758-two-edge-graph-v94`;
  - fields: `gate759-branch-a-fields-v94`;
  - gauge domain: `gate758-gauge-projectors-v94`;
  - fermion domain: `gate759-branch-a-opposite-long-projectors-v94`.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:128-140`: six bulk gauge coordinates.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:142-182`: ten tangential and 30 normal gauge coordinates.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:159-177`: the normal ledger consists of junction octet `2x2` (3), weak `2x2` (3), neutral `4x4` (10), charged complex-Hermitian `2x2` (4), leptoquark (1), and Higgs (1), with cross-edge entries mandatory.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:336-350`: `closed_quadratic_form` requires named trace, Green form, jump, BRST, and ghost domains; `smooth_thickness` additionally requires thickness, profile, and limiting order. The same realization must define gauge, ghost, charged-fermion, and neutral-Nambu sectors.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD.schema.json:763-779` requires the realization identifiers syntactically but does not supply their mathematical content.

The synthetic fixture illustrates rather than closes this target:

- `audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json:953-965` freezes the graph/field/domain IDs, and lines `1303-1327` name `synthetic-closed-form-v1`, `canonical-darboux-trace-v1`, `dirac-green-form-v1`, `synthetic-local-jump-v1`, `synthetic-brst-domain-v1`, `synthetic-nambu-domain-v1`, and `ghost_domain_id="synthetic"`.
- Those names occur only in the fixture/generator/spec/audits; there is no mathematical definition attached to any of them elsewhere in the repository.
- `normal_derivative_reduction_checked` is `false`; `audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json:1455-1514` marks all `T1`--`T8` `not_run`; and the outcome at lines `1303-1307` is `not_evaluable`.
- `audits/validate_gate761a_card.py:372-388` checks the declaration shape and requires the normal-derivative flag for engine readiness; `audits/validate_gate761a_card.py:564-600` enforces the outcome logic. The validator is a schema/protocol checker, not an operator constructor.

The synthetic normal matrices are not a zero-sector loophole: their junction octet, weak, neutral, and charged blocks contain nonzero cross-edge entries.

## 3. Repository inventory and reuse verdict

| Existing artifact | What is genuinely reusable | Why it does not close Card A |
|---|---|---|
| `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:84-126,134-180` | Two-edge graph, group/support data, minimal Yang--Mills action, tangential terms, and weighted Kirchhoff variation | The gauge parameters agree only in the unbroken junction subgroup. This does not define a cross-edge derivative collar. |
| `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:182-228` | Pure Neumann/Dirichlet projector realization for `A_\mu/A_5` | Lines 227-228 say compatible ghost and gauge-fixing domains **must be assigned**; they are not assigned. The projectors apply to the derivative-free boundary action. |
| `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:312-331` | Premises for the conditional firewall theorem | It assumes exact BRST and common positive self-adjoint domains; it does not construct them. |
| `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:372-415` | Scalar Dirichlet-to-Neumann/reflection determinant | Scalar component result; no coupled `A_\mu/A_5/c/\bar c/B` domain. |
| `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:442-455,653-736` | Complete statement that normal `F_{\mu5}` terms are allowed and independent | The same gate says a finite-thickness realization is absent on the strict graph and the full positive BRST/BV domain remains missing. |
| `gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md:71-134` | Closed positive scalar `H^1` form, Robin spectrum, and scalar delta jump `f'_+-f'_-=Gf` | Lines 123-124 explicitly restrict this to a scalar exemplar, not a gauge/Goldstone/ghost proof. A scalar trace term does not define a normal-derivative gauge trace. |
| `gates/700-799/STRICT_DEFECT_GAP_AND_LENGTH_GATE_v94.md:139-223` | Scalar reflection determinant and warning for energy-dependent/finite-thickness boundary terms | The warning confirms that such terms require the exact coupled spectral problem. |
| `audits/GATE761_CONTINUUM_SPECTRAL_CORE_AUDIT.md:70-127,152-219` | Exact bare long-edge gauge projectors, Wilson rotation, matrix reflection determinant, and principal-angle positivity | Only the uncoupled long edge with the bare involutive reflector is present. |
| `audits/GATE761_CONTINUUM_SPECTRAL_CORE_AUDIT.md:397-416` | Standard aggregate `3/2` physical gauge multiplicity | This is a multiplicity shortcut, not an explicit longitudinal/Goldstone/ghost determinant or a BRST-domain proof. |
| `audits/GATE761_CONTINUUM_SPECTRAL_CORE_AUDIT.md:533-586` | Explicit statement of the missing response | Short-edge gauge response, junction kinetics, hypercharge normalization, and endpoint `F_{\mu5}` are open; the full evaluator is not evaluable. |
| `audits/GATE761_CONTINUUM_SPECTRAL_CORE_PROTOTYPE.py:2-15,174-185,238-256` | Executable bare gauge determinant | Header excludes boundary kinetics/junction dynamics; the code uses an aggregate `1.5` gauge multiplier rather than constructing the quartet. |
| `audits/GATE761A_COUPLED_PRINCIPAL_RESPONSE_PROTOTYPE.py:2-13` | Exact positive two-channel principal block | Explicitly not a full fermion engine, and it retains the old bare gauge determinant rather than creating the normal gauge/ghost realization. |
| `gates/200-299/SEVEN_SEVEN_COLLAR_DETERMINANT_CORRECTION_v94.md:3-58,128-170` and `scripts/219_collar_relative_determinant.py:2-24,57-103` | Exact one-mode scalar DD/RD zeta determinant and conjugation check | Old scalar 13D APS collar; no star-graph junction, cross-edge `F_{\mu5}`, `A_5`, or BRST complex. |
| `gates/200-299/SEVEN_SEVEN_DTN_MISMATCH_v94.md:17-44,76-166` | Scalar/finite-packet DtN formula and warning that the full mismatch needs a renormalized determinant | A useful `T3` regression anchor only; not the Card-A operator. |
| `gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:285-338` | Four-dimensional background-`R_\xi` functions and ghost operator around a scalar-VEV mass matrix | Wrong ontology and dimension: a local 4D matched Pati--Salam EFT, with no `y`, `A_5`, junction, or normal contact form. |
| `gates/300-399/M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md:130-157,294-336` | Aggregate vector-minus-ghost one-loop trace in the matched 4D branch | The gate explicitly leaves Wilson/KK thresholds open and does not repair the original KK problem. |
| `gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md:95-180,504-582,645-718` | Explicit `a,c,\bar c,B` fields, BRST rules, Sobolev domains, longitudinal/ghost cancellation, and a relative cylinder zeta determinant | Boundaryless ultrastatic benchmark with compact spatial section `S^3/T^*`; no graph junction, `A_5`, normal contact term, or cross-edge collar. It is a regression theorem, not the Card-A domain. |
| `gates/600-699/BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md:77-123,326-346,644-651,729-737` | General Lorentzian BV bookkeeping | It assumes no timelike boundary and explicitly says a genuine boundary requires new BV--BFV data; the common Lorentzian spectral calculus is obstructed. |
| `gates/600-699/RETAINED_B_MIXED_BV_BEREZINIAN_GATE_v94.md:18-31,70-121,153-204,535-587,731-754` | A retained-`B` mixed operator and paired Berezinian on the compact benchmark | Again boundaryless 4D benchmark geometry; no two-edge normal gauge form or junction BRST domain. |
| `gates/700-799/ENDPOINT_BV_JUMP_BLOCK_FACTORIZATION_GATE_v94.md:64-125,175-224,540-554` | Finite-rank spectral **jump block** between homogeneous endpoints and a common cutoff | “Jump” here is a background-to-background spectral-rank jump, not a spatial interface condition. Endpointwise factorization does not define an off-shell junction Ward family. |
| `gates/700-799/CAUSAL_CYLINDER_SMOOTHENED_BV_BFV_PILOT_GATE_v94.md:16-22,63-73,97-121,172-221,264-309,411-423,528-546` | Abelian temporal-collar BV--BFV bookkeeping | Temporal Cauchy collars on a different geometry; Abelian pilot; later sharp/quantum bridges and full non-Abelian boundary QME remain unproved. |
| `scripts/752_physical_self_adjoint_domain.py:26-63,178-211` | Conditional parity-domain Green-form certificate and Clifford anticommutation | The physical parity defect is not derived; there is no two-edge gauge/ghost/normal-kinetic construction. |
| `audits/GATE760_FORCED_TRANSMUTATION_HOSOTANI_AUDIT.md:393-454` | Same two-edge/Wilson setting and a formal specification of the duties of each gauge, ghost, and scalar operator | It specifies the required operator interfaces but supplies neither their joint boundary form nor their domain. |
| `gates/600-699/RELATIVE_DETERMINANT_LINE_ETA_PHASE_GATE_v94.md:316-341,423-436,526-550` | Relative determinant-line, eta-phase, and reference bookkeeping | It presupposes an already-defined common operator and boundary symbol; it cannot select a missing junction domain. |

No listed piece has all five required columns at once: `(Card-A fields, normal boundary form, common self-adjoint domain, BRST closure, determinant prescription)`.

For cross-ledger resolution, the principal semantic/certificate IDs inspected were: Gate 752 `S69-PARDOM` / `sc752-32a50b297c9b4cd35eae`; Gate 758 `S75-TWODOM` / `sc758-434605585894b9ab55a5`; Gate 761 `S78-EFTVIAB` / `sc761-85adf8164f38c9bf68ea`; Gate 690 `sc690-08dbf0a0a7026ed33234`; Gate 694 `sc694-46a523e5a84fcfb0a6a7`; Gate 695 `sc695-34d4c2cc5250f2fa24f8`; Gate 702 `sc702-e7f7fcb0fade54e6189f`; Gate 710 `sc710-c3b340eab31bcc4ba465`; and Gate 737 `sc737-d2b7e4ce7b487bb36601`.

## 4. Direct obstruction already proved inside v94

The two most targeted internal audits are mutually consistent:

### 4.1 Normal derivative is not an ordinary `H^1` boundary variable

`audits/GATE761A_GAUGE_GHOST_OPERATOR_DEFINITION_AUDIT.md:46-93` shows that the Gate-758 Neumann/Dirichlet projectors work for the derivative-free action, while a boundary term quadratic in `F_{\mu5}` changes the boundary equation and symplectic data. The normal derivative trace is not continuous on the bare `H^1` form domain. Merely writing

```text
(D_5 A_\mu-D_\mu A_5)|_J^\dagger Z_\perp
(D_5 A^\mu-D^\mu A_5)|_J
```

does not define a closed form there. Higher regularity by itself also does not choose the additional boundary polarization needed when the variation contains both `delta A` and a derivative of `delta A`.

`audits/GATE761A_GAUGE_GHOST_OPERATOR_DEFINITION_AUDIT.md:95-126` then shows that this term mixes transverse, longitudinal, and `A_5` sectors before gauge fixing. The ghost domain must be the BRST image/preimage of the same bosonic domain, not an independently chosen Dirichlet or Neumann label.

### 4.2 The most natural collar does not generate the desired contact operator

`audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:56-152` tests the positive normalized bulk-like collar

```text
C_epsilon(s)=G+(1/epsilon) rho(s/epsilon) Z_perp .
```

For bounded Euclidean momentum its conormal transfer matrix tends to the identity, `T_epsilon=I+O(epsilon)`. Thus the zero-thickness limit erases the transverse normal-derivative response instead of producing a nontrivial jump. A different profile scaling, a retained first jet, or a boundary phase-space variable is an additional structural choice.

`audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:158-238` further shows that finite-width cross-edge mixing is not invariant under the frozen independent edge gauge transformations: the two ghost/gauge parameters are required to agree only at the junction, not pointwise throughout a collar. A link field, unified collar gauge symmetry, Wilson-line dressing, or new point variables can repair this, but each changes the frozen theory/domain.

`audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:259-315` states the remaining exact task: select a maximal-isotropic graph relation

```text
A_Z q+B_Z pi=0,
rank(A_Z,B_Z)=n,
A_Z B_Z^dagger=B_Z A_Z^dagger,
```

together with compatible `A_5,c,\bar c,B` domains and BRST transformations, or supply a fully specified UV-defect smoothing. No present gate selects `A_Z,B_Z` from `Z_perp`.

These are no-go results for **inheritance from the current ledger**, not a theorem that no successor completion can exist.

## 5. Why the determinant fragments cannot cure the domain gap

A determinant prescription can compare two already-defined operators; it cannot determine the operator's domain. In particular:

1. The scalar reflection/zeta formulae can be reused as `T3` limiting checks after a gauge quartet is constructed.
2. The compact BV benchmark fixes useful relative weights and a cancellation regression, but its boundaryless domain cannot be pulled back uniquely to the star graph.
3. The bare Gate-761 long-edge formula is exact only for momentum-independent involutive reflection. Card-A tangential and normal terms make the junction response momentum-dependent and coupled.
4. The labels `synthetic-local-jump-v1` and `synthetic-brst-domain-v1` are placeholders, not implementations.

Therefore no choice among the repository's existing zeta, reflection, transfer, Berezinian, or cutoff formulae upgrades the card from `not_evaluable` to `pass`.

## 6. Card-A field/ID cross-reference

| Card-A object | Existing definition status | Closure status |
|---|---|---|
| `A_\mu` bulk principal operator | Present in the minimal two-edge theory and bare continuum core | Reusable only before the normal boundary action is switched on |
| transverse/longitudinal split | Present in bare component reduction | Boundary normal term remixes it with `A_5`; no common domain |
| `A_5` | Field and complementary bare projector present | No regulated normal-contact variation/domain |
| Goldstone sector | Represented only indirectly through `A_5`/longitudinal pairing or by unrelated 4D Higgs-VEV examples | No Card-A Goldstone operator/domain |
| `c,\bar c,B` | Explicit only in compact boundaryless BV examples; merely required in Gate 758 | No two-edge BRST domain or quartet cancellation |
| normal matrices `Z_perp` | All 30 coordinates present | Coefficient ledger only; no selected closed form |
| cross-edge blocks | Mandatory and nonzero in the fixture | Obstruct independent collar gauge covariance without new transport/link data |
| `gate758-gauge-projectors-v94` | Defined for the bare derivative-free theory | Cannot simply be retained after adding `F_{\mu5}` boundary kinetics |
| synthetic trace/Green/jump/BRST IDs | Serializable strings in the fixture | No source definition; not callable/verifiable |
| determinant/Pfaffian ratio | Protocol specified; partial scalar/bare-gauge formulae exist | Full gauge/ghost determinant undefined until the common operator/domain exists |

## 7. Minimal honest successor choices

Any closure must add and justify at least one of these mutually non-equivalent structures:

1. a named maximal-isotropic boundary relation `(A_Z,B_Z)` plus its exact BRST lift to `A_5,c,\bar c,B`;
2. a smooth collar with thickness scaling, profile class, gauge symmetry/transport law, order of limits, and proof of profile-independent norm-resolvent or determinant convergence;
3. an enlarged junction phase space (for example conormal/first-jet variables, and possibly a link/transporter field) with its symplectic and BRST/BV data.

The 30 ledger entries might parameterize such a construction, so a new **fit coefficient** is not logically forced. But the map from those entries to one of the three structures is absent and is not unique. Selecting that map is new theory input and must not be hidden under an existing Card-A identifier.

## 8. Machine-checkable certificate

```json
{
  "schema": "gate761a-existing-gauge-engine-reuse-audit-v1",
  "decision": "761A-GAUGE-ENGINE-NOT-CLOSED",
  "card_graph_id": "gate758-two-edge-graph-v94",
  "card_field_id": "gate759-branch-a-fields-v94",
  "bare_gauge_domain_id": "gate758-gauge-projectors-v94",
  "normal_coordinate_count": 30,
  "cross_edge_blocks_required": true,
  "quadratic_operator_defined": false,
  "normal_boundary_variation_defined": false,
  "selected_jump_relation_defined": false,
  "selected_collar_limit_defined": false,
  "two_edge_brst_complex_defined": false,
  "full_gauge_ghost_determinant_defined": false,
  "reusable_scalar_determinant_tests_exist": true,
  "reusable_boundaryless_bv_regression_exists": true,
  "new_continuous_fit_coefficient_forced": false,
  "new_structural_input_forced": true,
  "engine_ready": false,
  "permitted_card_outcome": "not_evaluable"
}
```

Suggested automated kill tests for any claimed reuse closure:

1. resolve every declared trace/Green/jump/BRST ID to a mathematical definition, not a fixture string;
2. derive the complete boundary variation including `delta A_5` and derivative traces;
3. verify maximal-isotropy/self-adjointness of the joint star-graph relation;
4. verify the BRST differential maps the full bosonic domain into itself and determines the ghost/`B` domains;
5. verify the four nonzero cross-edge blocks are covariant under the frozen edge gauge group without adding an undeclared transporter;
6. derive the gauge/longitudinal/Goldstone/ghost determinant cancellation from that same domain;
7. pass the positive Euclidean-domain test `T7` and then all `T1`--`T8` under the engine-ready validator.

Failure at any of tests 1--6 retains `not_evaluable`; a syntactically valid JSON card is not evidence of closure.

## 9. Final verdict

**No current v94 artifact closes the Gate-761A gauge engine without new input.** The strongest reusable package is:

```text
bare Gate-758 gauge projectors
+ Gate-761 scalar/reflection determinant checks
+ Gate-690 compact BV cancellation regression
+ the complete Card-A coefficient ledger.
```

That package constrains a successor construction tightly, but it lacks the one object that matters: a single physical, self-adjoint, BRST-invariant realization of the normal boundary action on the full two-edge field complex. Until that object is derived, the only protocol-valid result is `NOT EVALUABLE`, not a fitted pass or a physical fail.
