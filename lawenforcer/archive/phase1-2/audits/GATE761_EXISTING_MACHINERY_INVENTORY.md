# Gate 761 existing-machinery inventory

**Date:** 2026-08-31  
**Scope:** read-only inventory of reusable v94 calculations for a frozen
two-domain EFT feasibility map after Gates 758--760.  This audit does not edit
or reinterpret any canonical ledger.

## Executive result

The repository contains **useful components, not a current two-domain
pipeline**.

There are trustworthy regression tests for the boundary-condition census,
scalar interval determinants, Dirichlet-to-Neumann (DtN) maps, Schur
complements, localized anomaly/triality arithmetic, exact one-loop group
coefficients, four-dimensional flavour RG, seesaw algebra and numerical
sensitivity methods.  These can substantially shorten a new implementation.

There is, however, no executable implementation of the Gate-760 coupled
spectral matrix

\[
  \mathbb M_s(p_E,\theta),\qquad
  \rho_s(-p_E^2;\theta)=\det\mathbb M_s(p_E,\theta),
\]

for the frozen two-edge system.  In particular, no current script combines
massive five-dimensional fermion transfer matrices, the six junction flavour
matrices, short-edge response, the generic Majorana boundary matrix, boundary
kinetics and the kinetic Schur complement.  Consequently the repository
cannot yet calculate the current Wilson-line vacuum, canonical Higgs mass,
top mass or KK spectrum.

The smallest honest calculation available now is therefore a **conditional
four-dimensional IR feasibility evaluator**, preceded by the Gate-758/759
structural checks.  It can evolve supplied matching data from
\(\mu_*=1/L\), perform a generic type-I seesaw with threshold decoupling, and
return masses and mixing invariants.  It cannot be described as a derivation
of \(L\), the Higgs vacuum, the flavour bridge or the Majorana datum.

## 1. Frozen target and the accepted-input gap

### 1.1 What Gates 758--760 actually freeze

Gate 758 defines two genuinely separate five-dimensional gauge domains joined
only by the SM boundary connection.  Its leading bosonic action has six
factor-resolved bulk gauge couplings and three SM junction kinetic
coefficients (`TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:134-176`).  Its
coefficient ledger includes the two lengths, endpoint \(F_{\mu5}\) data,
fermion bulk masses and kinetics, junction matrices, a symmetric Majorana
matrix or twist, eta/Chern--Simons choices, and gravity/radion data
(`...:653-717`).  It also records that the complete 5D EFT has an infinite
higher-operator tower (`...:671`) and that the truncation must therefore be
declared before a finite scan.

Gate 759 supplies six independent complex family bridge matrices,

\[
 \lambda_q,\lambda_u,\lambda_d,\lambda_\ell,\lambda_e,\lambda_N,
\]

and only the schematic factorization

\[
 Y_u=\lambda_qF_Q\lambda_u^\dagger,\quad
 Y_d=\lambda_qF_Q\lambda_d^\dagger,\quad
 Y_\nu=\lambda_\ell F_L\lambda_N^\dagger,\quad
 Y_e=\lambda_\ell F_L\lambda_e^\dagger
\]

(`FERMION_DOMAIN_AND_COMPENSATED_TRIALITY_GATE_v94.md:134-157`).  The response
matrices \(F_Q,F_L\) depend on bulk masses, kinetic terms and the selected
boundary domain.  They are not implemented in the repository.  Gate 759 also
makes the current Majorana datum a **generic complex symmetric \(3\times3\)
matrix**, with six complex entries (`...:255`), and warns that arbitrary bulk
masses can create quasi-zero modes, defeating a uniform gap (`...:125-132,
272-280`).

Gate 760 defines the required spectral determinant and finite subtracted
one-loop functional (`FORCED_TRANSMUTATION_AND_HOSOTANI_GATE_v94.md:296-343`).
It explicitly requires projectors, Hermitian bulk-mass matrices, junction
kinetics/mixings, the short-edge DtN response, the complete neutral
Majorana/charge-conjugating domain and the kinetic Schur complement.  It also
states that nonzero junction mixing prevents factorization of the two-edge
fermion determinant (`...:341-343`).  Physical masses are spectral zeros, and
the Higgs mass requires both the vacuum Hessian and the canonical kinetic
matrix (`...:344-370`).

### 1.2 Why `L + M_R + flavour bridge` is not yet a full Hosotani input card

Accepting \(L\), \(M_R\), and the six \(\lambda\) matrices as matched EFT
inputs is sufficient only if “flavour bridge” is enlarged to include the
bulk-response data that determine \(F_Q,F_L\).  It still does not fix:

- the six bulk gauge coefficients and three junction gauge kinetics;
- the Hermitian fermion bulk-mass and kinetic matrices;
- endpoint \(F_{\mu5}\) kinetic terms and higher-derivative boundary data;
- the exact coupled fermion domain and any admissible boundary kinetic
  mixings;
- the regulator/eta branch and threshold prescription;
- radion/background data if \(L\) is allowed to respond dynamically.

Silently putting these allowed coefficients to zero would select a special
slice, not test an open region.  A full Hosotani calculation therefore needs
either a larger matched input manifest or a successor theory that derives
these quantities.

## 2. Reuse grades

| Grade | Meaning |
|---|---|
| **A** | Directly reusable invariant, arithmetic certificate or regression test under Gates 758--760. |
| **B** | Reusable numerical/algebraic kernel after its old model assumptions are removed and its interface is generalized. |
| **C** | Historical comparison or failure regression only; its physical interpretation is superseded. |
| **X** | Must not be used as present two-domain dynamics or as a source of current predictions. |

## 3. Boundary, determinant and Hosotani machinery

### 3.1 `scripts/758_two_domain_boundary_dynamics.py` — **A/B**

Reusable:

- `has_zero_mode` and `first_mass` (`:165-178`) encode the exact pure
  Neumann/Dirichlet interval census: NN has a zero mode, mixed ND/DN starts at
  \(\pi/(2L)\), and DD starts at \(\pi/L\).
- `dt_neumann`, `dt_dirichlet` and `reflection` (`:181-191`) give the
  zero-bulk-mass scalar DtN responses and reflection coefficient.
- The executable assertions at `:267-298` verify the Gate-758 gauge and
  \(A_5\) zero-mode census, including exactly four colourless
  \(\operatorname{Spin}(5)/\operatorname{Spin}(4)\) scalar zero modes.
- The short-edge positivity/contractivity and scale-obstruction tests are
  suitable as preflight regressions.  The script explicitly checks that a
  nonzero massless one-loop \(C/L^4\) Casimir term has no finite stationary
  point (`:391`).

Limit/conflict:

- These formulas treat pure N/D scalar channels with zero bulk mass.  They are
  not a massive matrix Dirac propagator, do not include junction flavour
  mixing or a Majorana boundary condition, and do not compute the coupled
  Gate-760 determinant.
- Passing this certificate establishes the kinematic firewall on its stated
  domain; it does not select numerical values for the independent Gate-758
  coefficient ledger.

### 3.2 `scripts/219_collar_relative_determinant.py` — **B/C**

Reusable:

- Exact scalar Gelfand--Yaglom/DtN determinant routines `det_dd`, `det_rd` and
  `det_ratio` (`:57-72`), including
  \(\det L_{RD}/\det L_{DD}=a+m\coth(m\ell)\).
- `robin_wavenumbers` (`:83-103`) is a useful root-finding regression for
  Robin interval spectra.
- The resolvent derivative and truncated-tower comparisons (`:75-79,
  136-156`) can validate log-determinant and spectral-root numerics.

Limit/conflict:

- The script is scalar and diagonal.  It predates the two-domain 5D system and
  embeds an older collar/APS interpretation.  Its old dimensional setting and
  scale-anomaly conclusion are **not** current model predictions.
- Reuse only the interval determinant identities and numerical tests after
  generalization to matrix-valued gauge/fermion transfer data.

### 3.3 `scripts/220_dtn_mismatch_fredholm.py` — **B/C**

Reusable:

- `q_dtn`, `dq_dv` and the Poisson-kernel check (`:41-71`) provide a clean
  derivative test for a DtN map.
- `pair_logdet` and the finite-packet calculation (`:88-147`) are useful
  log-determinant tests.
- The explicit complement integration (`:169-181`) verifies the central
  algebraic point that coupled boundary data require a Schur complement, not
  a naive compression.

Limit/conflict:

- Its finite crossing packet and old trace-class thresholds belong to the
  earlier collar problem.  They do not supply the current 5D matter content,
  boundary projectors or spectral matrix.

### 3.4 `scripts/760_forced_transmutation_and_hosotani.py` — **A** for group arithmetic; **not a Hosotani solver**

Reusable:

- `b0_simple`, `b0_u1` and `b1_dirac_same_rep` (`:166-197`) use exact rational
  arithmetic and are good field-content regression helpers.
- The physical SM checks reproduce
  \((b_3,b_2,b_Y)=(7,19/6,-41/6)\) (`:276-287`).
- Formal layer coefficients can be recomputed exactly when testing a proposed
  threshold card.

Limit/conflict:

- The script itself labels the long-layer and Pati--Salam coefficients as
  proxies rather than physical 4D running sectors, and records no numerical
  minimum, Higgs Hessian or physical spectrum (`:359-392`).
- It does not assemble \(\mathbb M_s\), integrate the Euclidean momentum
  determinant or locate KK poles.  Calling it a Hosotani calculation would
  contradict Gate 760.

### 3.5 Historical Wilson-line/tower scripts — **C/X**

The following are useful only as historical numerical regressions or records
of why the previous branch failed:

- `scripts/hosotani_enumeration.py`
- `scripts/115_hosotani_topology_selection.py`
- `scripts/116_full_hosotani_and_consistency_selection.py`
- `scripts/117_geometric_determination_wilson_line.py`
- `scripts/122_dcw_sign_hosotani_threshold.py`
- `scripts/232_hosotani_r_derivation_quotient_selection.py`
- `scripts/269_hosotani_smallp_largep_audit.py`
- `scripts/571_hosotani_transmutation_probe.py`
- `scripts/731_gauge_tower_eigenvalues.py`

They use the old discrete \(S^3/T^*\), Pati--Salam/\(\mathbb Z_3\) flat-
connection setting and old field content.  The current Higgs is a continuous
\(\operatorname{Spin}(5)/\operatorname{Spin}(4)\) \(A_5\) mode on an interval
with three Q and three L mediator towers.  In particular, script 571 records
that the old finite fundamental group supplies no continuous modulus.  No
current potential can be obtained by renaming its phase.

`scripts/731_gauge_tower_eigenvalues.py` computes Hodge/curl towers on
\(S^3/T^*\), not interval KK roots.  Its fixed historical scale is not the
accepted \(1/L\).

## 4. Neutrino, flavour and four-dimensional RG machinery

### 4.1 `scripts/353_seesaw_completion_declared_parameters.py` — **B**

Reusable after extraction into parameter-driven functions:

- `seesaw` (`:248`) evaluates
  \(m_\nu=-(v/\sqrt2)Y_\nu M_R^{-1}Y_\nu^T\) in the script's stated
  normalization.
- The one-loop SM-below-seesaw RG right-hand side and RK4 transport
  (`:257-316`) provide a useful starting skeleton for
  \(Y_u,Y_d,Y_e,\kappa\).
- `diagonalizer` and the singular-value/mixing extraction (`:317-348`) can be
  reused to compute basis-invariant spectra, CKM and PMNS observables.

Limit/conflict:

- The script fixes `M3 = 5.61e9` (`:121`) and identifies it with a historical
  KK scale.  That is incompatible with accepting an independent current
  \(L\).
- Its two-plus-one Majorana texture, weld bands, target data and
  `least_squares` fit (`:460-462`) are not the generic six-complex-entry
  Gate-759 matrix and are incompatible with a no-best-fit gate.
- A current implementation must diagonalize a supplied generic \(M_R\), sort
  its Takagi masses and decouple thresholds sequentially (or explicitly
  justify a degenerate common threshold).  The existing script does not do
  that complete threshold graph.

### 4.2 `scripts/343_constrained_boundary_value_flavour_fit.py` — **B/C**

Reusable:

- The full-matrix one-loop SM plus three singlet-neutrino RG skeleton
  (`:62-106`).
- Matrix diagonalization and CKM/PMNS invariant extraction (`:116-155`).

Limit/conflict:

- It fixes `M3 = 5.61e9` (`:20`), imposes an old low-dimensional texture and
  uses repeated least-squares optimization (`:190,230`).  Its best-fit point
  is neither an open-region result nor evidence for the frozen two-domain
  theory.
- Its RG routines may be refactored, but all old boundary targets, texture
  masks and fitted coordinates must be removed.

### 4.3 Other seesaw scripts — **B diagnostic / X generator**

- `scripts/363_majorana_texture_relaxation.py`: packing/unpacking a symmetric
  complex matrix can be reused, but its target-driven fit is not a no-fit
  prediction.
- `scripts/365_seesaw_inversion_analytic.py`: useful as a numerical identity
  or reconstruction diagnostic only.  It constructs \(M_R\) from observed
  light-neutrino data; using it to generate the input would reverse the
  claimed direction of explanation.
- `scripts/verify_seesaw_low_scale.py`: **X** for current physics.  Its
  hard-coded “orbifold-derived” Majorana scale and Dirac Yukawa are not derived
  by Gates 758--760.

## 5. Higgs vacuum, mass and running

### 5.1 `scripts/388_higgs_two_regime_rg_retrodiction.py` — **B** below `1/L`, **X** above it

Reusable:

- Its one-loop SM evolution for \((g_1,g_2,g_3,y_t,\lambda)\), fixed-step RK4
  machinery and weak-scale Higgs boundary conversion are a reasonable
  low-energy segment after conventions are checked.

Limit/conflict:

- The high-scale stage assumes an ordinary scalar Higgs/quartic in the old
  Pati--Salam EFT, a fixed historical threshold ratio, and incomplete declared
  coefficients.  The script itself finds those missing terms load-bearing.
- In the frozen theory, the Higgs is a Wilson-line \(A_5\) mode.  Its quartic
  and mass follow from the current spectral functional, its Hessian and the
  canonical \(F_{\mu5}\) kinetic matrix.  The old high-scale scalar matching
  cannot replace that computation.

The same exclusion applies to historical scalar-Higgs scripts such as
`scripts/30_higgs_upper_bound.py`, `scripts/37_higgs_threshold_inventory.py`
and `scripts/133_wilsonian_quartic_right_field.py`: their scalar boundary
conditions and fixed scales are not the Gate-758 gauge-Higgs system.

### 5.2 `scripts/402_hom_line_one_loop_effective_potential.py` — **B/C**

Reusable:

- Finite-dimensional Takagi squared-mass algebra, a conventional MS-bar
  Coleman--Weinberg sum and finite-difference Hessian tests can validate small
  supplied matrix blocks.

Limit/conflict:

- It is an old Hom-scalar/\(\Delta\) model and does not sum the present KK
  spectrum or compute the subtracted Wilson-line determinant.  Its hard-cutoff
  and NJL-inspired pieces are not part of the frozen two-domain EFT.

`scripts/411_full_cw_supertrace.py` and
`scripts/412_dynamical_vacuum_test.py` are likewise **C/X**: their generic
matrix/Hessian coding patterns may be read, but their \(\Phi+\Delta\)
spectral-action field content and fixed scales directly conflict with Gate
758, which removes \(\Delta\) and identifies the Higgs with \(A_5\).

## 6. KK and threshold constraints

No current script computes the spectral zeros of the frozen coupled interval
system.  Therefore there is presently no model-derived first vector, fermion
or neutral-Majorana KK mass to compare with experiment.

Reusable pieces are limited to:

- pure N/D first-mode arithmetic in `scripts/758_two_domain_boundary_dynamics.py`;
- scalar Robin root regression in `scripts/219_collar_relative_determinant.py`;
- exact group coefficients in `scripts/760_forced_transmutation_and_hosotani.py`;
- generic numerical root/continuation coding styles in historical scripts.

`scripts/375_mkk_threshold_computation.py` fixes the historical
\(5.61\times10^9\) GeV scale and an old flavour relation.  It cannot constrain
the new \(L\).  `scripts/198_ps_matching_one_loop.py`,
`scripts/260_matching_decoupling_gate.py` and
`scripts/263_ps_matching_physical_audit.py` concern old \(S^3/T^*\) threshold
prescriptions; their unresolved split-threshold issues are warnings, not a
current matching calculation.

## 7. Baryon/triality machinery

### 7.1 `scripts/759_fermion_domain_and_compensated_triality.py` — **A**

Reusable as a mandatory preflight on every proposed input card:

- continuous SM and Pati--Salam endpoint anomaly arithmetic (`:212-234`);
- ordinary and refined compensated-triality congruences (`:237-243`);
- covering-group parity half-level ledger (`:244-255`);
- Majorana/triality charge arithmetic (`:263-284`).

It verifies that the computed localized anomaly vector is `(0,0)` and that no
nonzero Chern--Simons inflow is locally forced.  It also records the remaining
limitations: the non-liftable quotient eta invariant, the selected coupled
domain and the uniform fermion gap are not derived (`:283-284`).  Thus it is a
strong structural filter, not a complete regulated quantum theorem.

Historical triality/scalar scripts including
`scripts/745_no_fit_scalar_naturalness_and_proton.py`,
`scripts/746_higgs_insulation_and_baryon_triality.py` and
`scripts/748_spectral_majorana_fork_and_triality_closure.py` belong to old
\(\Delta/\Phi/X\) completions.  Their former textures must not be imposed on
the generic current \(M_R\).

`scripts/72_proton_decay_normalization_audit.py` can normalize a conventional
dimension-six lifetime only in a model where such an operator is present.
Under the current conditional exact \(\Delta B=1,2\) zero ideal, calculating a
nonzero rate is neither needed nor licensed.  If triality is broken, that is a
different EFT and must be declared as such.

## 8. Independent-coefficient RG and matching

`scripts/741_independent_allowed_coefficient_rg.py` — **A** for the structural
principle, **C/X** for its old coefficient deck.

Its durable lesson is that symmetry-forbidden zero ideals may close under RG,
whereas symmetry-allowed coefficients run independently and cannot be set
equal without a protecting reason.  The script explicitly does not calculate
the required diagrams.  Its old \(\alpha,\beta,a,b,c\) texture is not the
current generic Majorana matrix plus six bridge matrices.

For a current calculation, RG/matching must be split into three layers:

1. exact zero ideals and anomaly/triality constraints, tested by Gate 759;
2. independently allowed 5D bulk and boundary coefficients, whose beta
   functions and threshold maps are presently absent;
3. a supplied 4D matching card at \(1/L\), below which the reusable SM(+N)
   matrix RG kernels may run.

The exact one-loop coefficients in script 760 are valuable checks, but formal
4D Pati--Salam or `Spin(5)` proxy coefficients are not a substitute for the KK
threshold spectral functions.  Gate 760 states this distinction explicitly.

## 9. Search, tuning and sensitivity machinery

Reusable methods, not reusable physical parameterizations:

- `scripts/343_constrained_boundary_value_flavour_fit.py` and
  `scripts/353_seesaw_completion_declared_parameters.py`: finite-difference
  Jacobians, singular values/rank diagnostics and bounded multistart code.
  Remove their target minimization and report open viable sets rather than a
  best point.
- `scripts/394_proxy_free_spectral_sweep.py`: vectorized deterministic grids,
  exact spectrum extraction and dimensionless scale reductions.  Its old
  spectral equations and graded-seesaw acceptance bands are superseded.
- `scripts/361_certified_global_bound.py`: interval arithmetic and
  branch-and-bound patterns.  Its own nonconvergence in the naive seven-
  dimensional run is a caution: it is not a ready-made feasibility
  certificate.
- `scripts/571_hosotani_transmutation_probe.py`: finite-difference gradients,
  Hessians, Newton steps and continuation can inspire generic numerical
  infrastructure only after a current determinant exists.
- `scripts/195_det4_channel_sensitivity.py`: elementary logarithmic error
  propagation, useful as a check but not a coordinate-invariant naturalness
  measure.

For the no-best-fit gate, the appropriate output is a certified viable
neighbourhood (or evidence of no such neighbourhood) in a declared
action/NDA-normalized metric, after quotienting field-redefinition
redundancies.  A prior-dependent fraction of an arbitrary scan box and the
condition number of an old texture do not establish naturalness.  See the
companion Gate-761 open-region/tuning audit for the detailed method.

## 10. Negative implementation findings

Repository searches give the following important negative evidence:

- `F_Q` and `F_L` occur in the Gate-759 definition and audits, but no script
  implements their current bulk-response calculation.
- `rho_s` and “spectral function” occur in the Gate-760 definition/audits, but
  no script assembles the present \(\mathbb M_s\).
- No massive matrix interval-Dirac solver was found for the current projectors
  and boundary Majorana domain.
- No current code performs the finite \(p_E\) log-determinant integral,
  minimizes it in the physical Wilson-line chamber, computes the canonical
  Higgs kinetic matrix, or locates all coupled KK zeros.
- No current code converts those spectral thresholds into a complete
  coefficient-resolved 5D-to-4D matching and RG evolution.

These absences are not evidence that the dynamics fails.  They mean that a
numerical success claimed from the old scripts would not test the theory now
under consideration.

## 11. Minimal executable calculation without inventing dynamics

### 11.1 Calculation available immediately

Given an explicit, versioned matching card at \(\mu_*=1/L\), run:

1. **Structural preflight**
   - Gate-758 zero-mode/boundary-condition and DtN regression tests;
   - Gate-759 spectrum, anomaly and compensated-triality tests;
   - Gate-760 exact group-coefficient checks.
2. **Conditional neutrino/flavour reduction**
   - validate that supplied \(M_R=M_R^T\) is nonsingular or explicitly handle
     its light modes;
   - Takagi-diagonalize \(M_R\), rotate \(Y_\nu\) consistently and order the
     heavy thresholds;
   - integrate out each heavy singlet at its own threshold, updating the
     Weinberg operator;
   - run the complete matrices downward with the SM(+active-N) one-loop RG;
   - extract singular values, CKM/PMNS invariants and light-neutrino masses.
3. **Conditional Higgs/SM running**
   - if the card supplies the 4D Higgs kinetic normalization, quartic/mass
     matching (or explicitly uses measured electroweak data as calibration),
     run the ordinary SM segment below \(1/L\);
   - report perturbativity and vacuum-stability diagnostics over that segment.
4. **No-fit output**
   - evaluate a declared grid/interval family of input cards;
   - report viable connected neighbourhoods and sensitivity singular
     directions, not an optimized best point.

The matching card must supply at least

- \(L\) and the matching/renormalization scheme;
- physical \(g_1,g_2,g_3\) at \(1/L\);
- either the four effective Yukawa matrices, **or** all six \(\lambda\)
  matrices together with explicit \(F_Q,F_L\);
- a generic complex symmetric \(M_R\);
- Higgs-sector 4D matching data if Higgs running is requested;
- threshold uncertainties and the chosen EFT truncation.

This calculation is scientifically useful: it tells whether any open set of
declared boundary data reaches acceptable IR phenomenology and identifies the
load-bearing directions.  Its label must remain **conditional IR feasibility**.

### 11.2 Claims this calculation cannot make

It cannot claim to derive:

- the value of \(L\) or a transmutation clock;
- the Wilson-line vacuum or electroweak scale;
- the Higgs mass or top mass from the 5D spectrum;
- the bulk response matrices \(F_Q,F_L\);
- the first KK masses or collider bounds;
- the nonzero activation, magnitude or texture of \(M_R\);
- a complete quantum proof of baryon triality beyond the sectors audited in
  Gate 759.

## 12. Minimum new engine for the full frozen-theory test

A genuinely current calculation needs one new modular spectral package:

1. matrix transfer/DtN propagators for massive 5D gauge, ghost and fermion
   channels with the frozen endpoint projectors;
2. assembly of \(\mathbb M_s(p_E,\theta)\), including the short-edge response,
   all junction kinetics/mixings, the generic Majorana/charge-conjugating
   block and the kinetic Schur complement;
3. stable determinant ratios (for example pivoted `slogdet`) and a convergent
   dimensionless \(p_E\) integration with UV-cancellation tests;
4. minimization in the physical Wilson-line chamber, residual-group checks,
   Hessian evaluation and canonical \(Z_{\hat a\hat b}\);
5. real/complex spectral-root continuation for all KK poles and quasi-zero
   mode alarms;
6. threshold extraction and a declared 5D-to-4D matching interface;
7. validated open-region search with numerical and EFT-truncation errors.

The best existing unit-test sources for this implementation are scripts 758,
219 and 220.  Script 759 should be a mandatory physics preflight, and script
760 should verify group coefficients.  The 343/353/388 routines can then be
refactored into the downstream 4D evaluator.

## 13. Recommended Gate-761 handoff

Proceed in two explicit stages:

1. **Now:** build the conditional IR evaluator using a versioned matched input
   manifest.  This is the minimal calculation licensed by the currently
   accepted \(L\), Majorana and flavour data.  It gives a fast no-fit test of
   whether the boundary-data region is phenomenologically worth preserving.
2. **In parallel/next:** implement the current coupled spectral package.  Do
   not import the old \(S^3/T^*\), \(\Delta\)-scalar or fixed-\(M_3\) dynamics.
   Only this engine can promote the Higgs/KK part from a matched EFT study to a
   calculation of the frozen two-domain theory.

If the first stage has no open viable region, the present completion can be
rejected cheaply.  If it has a robust open region, the spectral engine has a
clear target: derive or sharply reduce the matched data rather than fit an
isolated point.  This preserves the programme's explanatory standard while
using the repository's real computational assets.
