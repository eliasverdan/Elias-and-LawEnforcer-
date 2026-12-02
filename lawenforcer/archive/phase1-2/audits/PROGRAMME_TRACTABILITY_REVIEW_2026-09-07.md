# Metric-bundle programme: tractability review, 7 September 2026

Status: independent, noncanonical review. This is not a new gate, a change to a frozen Card, or a promotion of a physical prediction.

Scope: targeted review of the foundation contract, predictions ledger, August consolidation, Gate-761 evaluability findings, September 761B successor audits and workplans, and selected supporting Python certificates. The working frontier inspected extends through 4 September, beyond the generated STATUS file's 31 August frontier. This was a source and proof-obligation review; the long numerical runs and the entire monolith were not independently reproduced.

**Assessment:** there are tractable problems here. The best near-term programme is to establish whether one explicitly declared two-edge Wilson-Higgs model has a well-defined, robust symmetry-breaking mechanism. A result about that model would be useful, including a negative result. It would remain conditional on its physical, boundary, normalization and family inputs. The central immediate weakness is that some numerical checks are being promoted into uniform analytic certificates before the needed estimates exist.

## 1. Repair the uniform-bound certificates — highest confidence of useful progress

### Concrete issue found

The lepton UV/IR certificate evaluates four Wilson angles and integer momenta from 1 through 40. It takes the maximum of the sampled scaled responses and then uses that number to bound an integral from 8 to infinity:

- `GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py:286–304`: finite grid and sampled maxima;
- lines 313–317: integration of an envelope using those maxima;
- lines 348 onward: output asserts integrability and a bound for all `q >= 1`.

A maximum on a finite grid is not an upper bound on the full continuous domain. High precision improves pointwise evaluation; it does not fill the gaps between angles or momenta or prove the asymptotic tail. The round-trip propagation argument is promising, but it must control the complete determinant, including inverse response matrices and all angle-dependent cap factors. The quoted numerical tail bound is therefore not established by this script. This is a gap in its certification, not a counterexample to convergence.

The large-W certificate has a related problem. It tests eight values of W, replaces infinity by `W0 * 2**22`, and estimates angular derivatives by finite differences on a grid. The resulting H3/H4 PASS labels exceed that evidence. In addition, its H2 calculation tests the bare high response, whereas the sufficient theorem asks for contractivity of the complete normalized response after the bridges and junction have been eliminated. A documented map and positivity argument are needed for that implication. Separate interval atlases at selected W values remain valid evidence at those values; they do not cover every intermediate W.

### Tractable successor

Derive the complete finite reflection/return representation already envisaged by the decoupling theorem. For example, if a complete block can be written

\[
K(q,\theta)=I-T(q,\theta),\qquad
\|T(q,\theta)\|\le r(q)<1,
\]

then the matrix logarithm series gives the explicit bound

\[
\left|\log|\det K(q,\theta)|-\log|\det K(q,0)|\right|
\le 2n[-\log(1-r(q))].
\]

With a proved `r(q) <= C exp(-2qL)` beyond a fixed threshold, this is an integrable ultraviolet majorant. This elementary bound is a proposed proof tool, not a claim that the present complete Card already satisfies its premise. Derivative estimates follow from the same inverse bound and exact derivatives of the Wilson rotation. Use interval arithmetic on the finite transition band and the native factored Schur block near the origin.

For the W limit, derive the limiting Schur response algebraically from the declared scaling powers, and bound its remainder. A compactified `s=W0/W` formulation may make a uniform interval argument possible after the singular factors at `s=0` are removed.

**Deliverable:** one theorem supplying the actual uniform constants and domains, or a corrected status explicitly distinguishing sampled evidence from proved bounds. This directly improves the reliability of potential, curvature and decoupling conclusions.

## 2. Test whether junction mixing can actually break electroweak symmetry — highest scientific payoff

The canonical `S78-EFTVIAB` row records a decisive fact: the uncoupled constant-diagonal continuum core has its global minimum at the unbroken point. The coupled junction Schur complement is therefore load-bearing. More consistency checks on uncoupled pieces will not establish breaking.

September's gauge correction makes a focused calculation more plausible. The consistent constant-twist quartet reduces its angle-dependent response to the transverse response with the physical `3/2` factor; the old independent coexact C term was an artefact. This reduction must be established on the complete successor Card in the chosen continuum prescription before importing it into the assembler. The existing coupled electroweak transverse template is 47 by 47, so the remaining problem has finite matrix structure.

**First target:** certify the sign of the complete one-loop `V''(0)` on the predeclared fixture, with all fermion weights, cap factors, v2 signs and the corrected gauge response. This requires a derivative-integrability proof, not just differentiating sampled integrals. Negative curvature proves local instability of the unbroken point. Positive curvature does not exclude a lower minimum at finite angle.

**Second target:** if the first test does not decide the branch, bound the full potential on `[0,pi]` and classify its global minima. The physically interesting positive result is a stable interior minimum; a theorem that the coupled passive class still minimizes at an endpoint is equally useful. Freeze the fixture and admissibility rules before inspecting the answer.

**Deliverable:** a conditional breaking result or a scoped no-go for this model. Do not require a derived absolute scale, a two-loop Higgs mass, or a universal Lorentzian trace to answer this narrower parity-even question. Conversely, do not call a determinant-magnitude result a complete globally defined quantum theory while the eta/domain obligations remain open.

General matrix Sturm–Liouville determinant methods are relevant tools, not ready-made proofs for this model's boundary-state extension: [Kirsten and McKane, functional determinants with general boundary conditions](https://arxiv.org/abs/math-ph/0403050).

## 3. Resolve the corrected kinetic residue and its gauge dependence — tractable numerical analysis

The 4 September exact-action audit contains a candid convergence warning which the summary ledger does not adequately reflect. For the example at `theta=0.71, xi=1`, the subtracted gauge residue is about `+0.78`, `+0.20`, or `+0.014`, depending on whether the tail uses mesh 6, mesh 12, or their Richardson extrapolation. The subtraction removes almost all the raw result; the extrapolation shift exceeds the final number. Two meshes cannot establish the assumed convergence order. The audit also used only two angular quadrature nodes.

The defensible finding is that the corrected pilot is compatible with a modest correction to the positive tree coefficient, not that H6 has a certified uniform bound or that the residue is known to the quoted digits. Neither the old `1.72–1.76` total residue nor the newer “within 4%” shorthand should be treated as a settled quantitative result.

**Successor:** retain the corrected action and its Ward checks; use at least a third resolving mesh, restore angular quadrature, and separate the continuum, momentum-cutoff and small-external-momentum errors. Estimate the tail only in a window satisfying both large physical momentum and small lattice `hp`, or derive its continuum coefficient analytically. Fix one matching scheme throughout.

The proposed Nielsen circle-average test is also a useful falsifier. First verify that the required Nielsen generator is globally periodic and regular across the enhancement strata and that the subtraction preserves that identity. Under those premises, the one-loop gauge-parameter difference in the kinetic coefficient has zero circle average. Two angles with the same sign cannot test that statement. Failure of the full-circle test would diagnose the identity, matching, regularity or numerical implementation; it would not justify changing the Card.

**Priority qualification:** on a classically flat Wilson direction, `V''` starts at one loop. Inserting the one-loop residue into the denominator changes the mass squared at the same perturbative order as the uncomputed two-loop potential. It should not delay a leading-order breaking test. A later physical mass calculation must also check the momentum expansion or locate the propagator pole; zero-momentum curvature alone is not automatically a pole mass. Relevant primary sources are [Metaxas and Weinberg on derivative-expansion Nielsen identities](https://arxiv.org/abs/hep-ph/9507381) and [Gambino and Grassi on gauge-independent complex poles](https://arxiv.org/abs/hep-ph/9907254). Their results do not independently establish the graph model's Ward or domain assumptions.

## 4. Upgrade one healthy Card to an open region — useful and bounded

The v2 sign correction and neutral atlas are substantive progress. Repeating the failed v1 search would waste that progress. The next meaningful spectral question is stability under admissible changes of the actual complete Card, including the coloured sectors, which have only grid-level zero-freeness in the reviewed derivative pilot.

On a compact parameter/momentum region away from required zeros, a certified singular-value gap `g` survives perturbations whose matrix-norm change is below `g`. Combine that elementary estimate with interval coefficient boxes, a uniform ultraviolet bound and the factored infrared light block. At the origin, preserve and classify the required light states instead of demanding a nonexistent uniform gap for the unfactored full matrix.

If an interior minimum is found, certify persistence of both its curvature and its global energy advantage on the same coefficient neighbourhood. A pointwise minimum with an unmeasured distance to a spectral or vacuum boundary is insufficient.

Include the relative trace normalization in this exercise. The ledger correctly explains that, with numerical action coefficients held fixed, this is a continuous matching input. Choosing it before looking at data avoids a fit but does not make it parameter-free. Distinguish an actual change of theory from a compensated coordinate change.

**Deliverable:** an explicit admissible open region and its sensitivity directions, or evidence that the apparent success is confined to a thin region. Once an observable map exists, its Jacobian can determine which relations survive independent coefficient variations. Canon already records zero flavour predictive surplus for the directly calibrated reduced construction; that must not be reintroduced as a prediction.

## 5. Narrow the global phase question rather than trying to solve all Lorentzian dynamics at once

The reviewed Pfaffian audit establishes a sign result for the boundary-reduced lepton problem under v2 and explicitly leaves the regulated five-dimensional graph domain, corners and eta/Chern–Simons representative open. An everywhere-positive finite characteristic is useful, but the identification with the full determinant/Pfaffian line, including the closing map, remains a separate construction.

A bounded target is a comparison theorem for the admitted flat/liftable Wilson-loop sector: specify one complete Real graph realization and regulator, and prove that its boundary reduction transports the same line and closing action. Calculate the remaining relative holonomy there. This is more focused than demanding a topology-general result from the outset. Its tractability is lower than the finite-matrix and convergence tasks above; a new boundary-domain obstruction is possible.

The absolute Lorentzian trace should not be the immediate prerequisite for every result. The foundation contract already distinguishes restricted relative functionals from that universal target and records an infinite-time Schatten obstruction. A relative Euclidean/ultrastatic result would not solve `S3-LOR`, but it can answer its own well-defined question.

## 6. Repair the programme's current-state map — inexpensive and consequential

There are contradictory layers in the current record:

- STATUS reports Gate 761 and 31 August, while substantial successor work runs through 4 September.
- The assembly protocol retains the old coexact gauge formula in its main body and the correcting result in later addenda.
- The remaining-dynamics ledger still presents older stop conditions alongside later closures, and repeats an overprecise kinetic-residue summary.
- The August consolidation says “three flat line bundles = three generations”, while the normative contract explicitly requires independent `GEN3-COV` and `GEN3-FAC` premises and distinguishes deck modes from physical matter multiplicity.

The fix is a concise successor manifest identifying the exact operator version, v2 convention, gauge action, normalization choice, domains, regulator prescription and evidence level for every current result. Preserve historical records, but make their replacement unambiguous. Generated assertions should distinguish symbolic proof, interval enclosure, finite-grid check and imported theorem; a PASS total and a file hash establish neither a theorem nor its physical interpretation.

This is scientific maintenance: the earlier constants audit and the current gauge corrections show that stale assumptions can redirect many subsequent calculations.

## Suggested order and work to defer

1. Freeze a reviewable successor manifest and correct the certification scope of the sampled bounds.
2. Prove complete-response UV/IR and derivative estimates; carry the corrected gauge reduction to the full fixture and close the coloured spectral prerequisite.
3. Run the bounded full-model symmetry-breaking decision, first testing local curvature and then global minima where needed.
4. Establish an admissible open neighbourhood and normalization sensitivity; pursue converged residue/phase work at the scope needed for stronger claims.
5. Only after a robust positive result invest in length stabilization, threshold/RG matching and physical mass predictions.

Defer attempts to recover the retired gauge-coupling relation, obtain three physical families from the deck quotient alone, or repeat the ordinary Pati–Salam involution and minimal E6 corner searches already closed in the reviewed classes. Do not treat an arbitrary new parent group or a changed Majorana contact as a routine numerical repair. The resolved-core flavour route is a distinct longer-term project with missing geometric/operator inputs; it is less ready than the present finite-response work.

The near-term success criterion should be modest and decisive: **a complete conditional model with a certified robust breaking mechanism, or a precise reason that this model fails.** Neither outcome requires presenting the metric-bundle framework as a completed derivation of particle physics.
