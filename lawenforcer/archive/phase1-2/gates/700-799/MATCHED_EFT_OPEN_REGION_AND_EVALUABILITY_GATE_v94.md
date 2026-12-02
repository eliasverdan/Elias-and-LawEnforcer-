# Gate 761: matched-EFT open-region feasibility and evaluability (v94)

**Date:** 2026-08-31  
**Certificate:** `scripts/761_matched_eft_open_region_and_evaluability.py`  
**Workplan:** `workplans/MATCHED_EFT_VIABILITY_AND_SUCCESSOR_GEOMETRY_GATES761_762_WORKPLAN.md`  
**Detailed audits:** `audits/GATE761_FINITE_MATCHED_EFT_MANIFEST_AUDIT.md`, `audits/GATE761_EXISTING_MACHINERY_INVENTORY.md`, `audits/GATE761_NO_BEST_FIT_VIABILITY_DESIGN_AUDIT.md`, `audits/GATE761_OPEN_REGION_AND_TUNING_METHOD_AUDIT.md`, and `audits/GATE761_CONTINUUM_SPECTRAL_CORE_AUDIT.md`  
**Dependencies:** Gates 758--760 and their frozen two-domain field card  
**Status:** **EXIT X / 761-NOT-EVALUABLE -- REDUCED MATCHED-EFT CHARTS HAVE OPEN VIABLE BOXES, BUT THE CURRENT TWO-DOMAIN THEORY LACKS A CLOSED FINITE COEFFICIENT CARD AND FULL COUPLED SPECTRAL/RG EVALUATOR; THE CONTROLLED UNCOUPLED DETERMINANT PREFERS `THETA=0`; GATE 762 IS NOT LICENSED**

## 1. Executive result

Gate 761 executes the first step of the preregistered sequence: accept the
long length, Majorana data and flavour bridge as matched EFT inputs, then ask
whether the resulting theory has an open, technically ordinary viable region
rather than one tuned benchmark.  The field content, gauge groups, endpoint
projectors and compensated particle triality of Gates 758--760 were not
changed, and no optimizer or best-fit likelihood was used.

Three logically different results were obtained.

1. The deliberately reduced Wilson chart has strict open boxes satisfying the
   registered loop-size, alignment and KK-floor inequalities.  The free
   mixed-projector fermion problem remains gapped on the registered control
   interval, and direct algebraic flavour and seesaw constructions reproduce
   their calibration targets at machine precision.
2. The exact continuum long-edge determinant can now be evaluated in the
   uncoupled constant-diagonal limit.  It gives a structural sign theorem:
   both the gauge and opposite-projector fermion contributions raise the
   potential away from the unbroken point, so the global minimum is
   `theta=0`.  Electroweak breaking, if it occurs, must therefore come from
   the presently unmatched high/long junction bridge or another omitted
   allowed response, not from scanning diagonal mediator masses.
3. The full test required for a physical Gate-761 pass cannot yet be defined.
   The most general quadratic action contains allowed coefficients absent
   from the frozen card, including cross-edge normal gauge kinetics and a
   symmetric neutral `6 x 6` mass form.  There is also no executable coupled
   spectral determinant, coefficient-resolved threshold/RG evolution, pole
   and residue extraction, or finite phenomenological operator truncation.

The reduced successes are therefore **calibrations and implementation
diagnostics only**.  They do not establish a phenomenologically viable
two-domain EFT, do not determine naturalness, and do not turn the weak scale,
Higgs mass, flavour matrices or Majorana spectrum into predictions.  The
registered full-evaluator rule fixes the result:

\[
 \boxed{\text{EXIT X / 761-NOT-EVALUABLE}.}
\]

The immediate subfailure is `761-FINITE-CARD-NOT-YET-CLOSED`.  Because Gate
761 did not return `EXIT V`, the conditional successor-geometry Gate 762 is
not created or evaluated.

## 2. Frozen question and no-fit rule

The two-domain theory remains exactly the Gate-758--760 card:

- a short Pati--Salam edge carrying three families;
- a separate long `SU(3)c x Spin(5) x U(1)X` edge carrying three
  `Q=(3,4)_(1/6)` and three `L=(1,4)_(-1/2)` five-dimensional Dirac
  mediators;
- opposite long-edge projectors, leaving no long mediator zero mode;
- exactly one four-real-component Wilson-line Higgs zero-mode multiplet;
- no elementary scalar, spectator, mirror, new strong group or field with
  support across both edge interiors; and
- the same compensated particle-triality action and Gate-759 anomaly ledger.

For this feasibility exercise, `L`, positive kinetic normalizations, flavour
bridges, bulk masses, a complex symmetric Majorana datum, gauge couplings,
threshold constants and the finite Wilson functional may be matched inputs.
That permission is deliberately broad, but it does not permit a matched value
to be counted again as a prediction.

The workplan also states that the reduced Wilson chart, free gap problem and
matrix factorizations are necessary subtests only.  `EXIT V` requires a finite
coefficient manifest and the complete Gate-760 coupled determinant with
nonzero bridges, RG evolution, pole/coupling extraction and a declared
truncation error.  If any of these is missing, the mandatory result is
`EXIT X / 761-NOT-EVALUABLE` even when every reduced diagnostic is positive.

## 3. The coefficient manifest does not close

### 3.1 A finite Gaussian card exists, but it is not the frozen card

A narrower exact-in-KK, one-loop Gaussian calculation is finite once one
declares a Wilsonian cutoff, matching scheme and regulated self-adjoint
boundary prescription.  Its maximal symmetry-allowed quadratic card contains
at least:

| sector | required independent data before the physical basis quotient |
|---|---|
| geometry | two interval lengths |
| bulk gauge | six positive gauge coefficients |
| boundary gauge | ten tangential and thirty normal-field-strength coefficients |
| topology/regulator | the complete Chern--Simons, eta and boundary-theta ledger |
| bulk fermions | twelve ordered bulk-mass eigenvalues plus their relative boundary orientations |
| boundary fermion kinetics | eighteen Hermitian family blocks, with the two neutral junction blocks replaced by a full Hermitian `6 x 6` form; 180 raw real coordinates in the displayed basis |
| junction masses | five arbitrary complex charged `3 x 3` bridges and one complex symmetric neutral `6 x 6` form |
| definition/extraction | a thin-boundary regulator/domain, cutoff, subtraction and matching scheme, matching scale and first-omitted-order error |

The boundary gauge count is not cosmetic.  The three endpoints allow
`3+3+4=10` tangential coefficients.  At the shared junction the two edge
normal field strengths occupy common Standard-Model representations, so
local cross-edge quadratic forms are permitted.  The junction contributes
22 real normal coefficients; the two far endpoints contribute three and
five, giving `3+22+5=30`.  The no-spanning-field rule does not forbid these
local junction operators.

### 3.2 The neutral ledger is larger than the advertised Majorana input

Writing the three high singlets and three long neutral boundary values as

\[
 {\cal N}=(N^c_1,N^c_2,N^c_3,N_1,N_2,N_3)^T,
\]

the most general local Lorentz scalar is

\[
 {1\over2}{\cal N}^TC
 \begin{pmatrix}M_{hh}&\lambda_N^T\\
                 \lambda_N&M_{\ell\ell}\end{pmatrix}
 {\cal N}+\mathrm{h.c.}
\]

The full matrix is complex symmetric `6 x 6`, with 42 real coordinates.  Its
off-diagonal 18 are the usual neutral bridge; the allowed long--long block
adds twelve coordinates omitted by a high-side `3 x 3` Majorana matrix plus
bridge description.  This is structural: the long neutral boundary value is
a Standard-Model and compensated-triality singlet, so the symmetry that
allows its bridge also allows its Majorana bilinear.  Setting the long--long
block to zero requires a new selection rule or an arbitrary zero.

Field redefinitions can whiten positive kinetic forms and quotient redundant
coordinates.  They cannot turn an allowed coefficient into zero.  Thus no
symmetry-selected minimal nonzero subset of the Gaussian card has been found.

### 3.3 Two derivatives do not close full phenomenology

Even the maximal Gaussian card is insufficient for all registered holdouts.
Boundary dipoles, Pauli terms, current--field-strength operators and
four-fermion tensors can have at most two derivatives and affect EDM,
flavour and precision observables without entering the Gaussian Wilson
determinant.  A canonical-dimension/loop power counting is required.  Gates
758--760 supply neither a symmetry setting all those coefficients to zero nor
a UV rule matching them.  Hence the full phenomenological coefficient card is
not finite merely because the derivative order was restricted.

## 4. Reduced matched-EFT diagnostics

These calculations use observed values only as calibration targets.  They
demonstrate that the small algebraic charts are not themselves forced onto an
isolated point; they do not evaluate the full theory.

### 4.1 Wilson chart and open boxes

The registered local chart is

\[
 V(\theta)=L^{-4}\{-A\sin^2\theta+B\sin^4\theta
 +C_6\sin^6\theta+C_8\sin^8\theta\},\qquad fL=r_f.
\]

On `C6=C8=0`, matching `v=246.22 GeV` and `m_h=125.11 GeV` gives

\[
 \xi={A\over2B},\qquad v=f\sqrt\xi,\qquad
 m_h^2={8B\xi(1-\xi)\over f^2L^4},\qquad
 m_{\rm KK}^{(0)}={\pi\over2L}.
\]

The deterministic five-TeV witness and its strict rectangle are:

| quantity | witness or certified-corner result |
|---|---:|
| `(r_f, xi)` | `(0.48, 0.020)` |
| `L^-1` | `3627.163159661495 GeV` |
| `m_KK` | `5697.534567882047 GeV` |
| `(A,B)` | `(6.992722152069508e-5, 0.001748180538017377)` |
| `B/eps_loop` | `0.27606160531064106` |
| `A/B` | `0.04000000000000000` |
| dimensionless Hessian | `0.0002741147083611247` |
| open rectangle | `0.46 <= r_f <= 0.50`, `0.018 <= xi <= 0.022` |
| minimum corner `m_KK` | `5215.0906189527195 GeV` |
| corner `B/eps_loop` range | `[0.23237370057440063, 0.3256929049913213]` |
| minimum corner `A/B` | `0.036` |

All four rectangle corners pass the strict registered inequalities.  This
also passes the three-TeV sensitivity floor.  The logarithmic response has
rank three, with singular values

\[
 (1.8551989812961758, 1.4569681285723588,
  0.41890903195475393).
\]

At the four corners `C6/B,C8/B in {-0.05,+0.05}`, every Hessian remains
positive; `B/eps_loop` lies in
`[0.2752029720378829,0.2769256132238997]` and the minimum `A/B` is
`0.039938400000000006`.

The ten-TeV sensitivity witness is:

| quantity | witness or certified-corner result |
|---|---:|
| `(r_f, xi)` | `(0.39, 0.00775)` |
| `L^-1` | `7171.464760426272 GeV` |
| `m_KK` | `11264.910503416631 GeV` |
| `(A,B)` | `(1.1663165168183836e-5, 0.0007524622689150862)` |
| `B/eps_loop` | `0.1188240787350083` |
| `A/B` | `0.0155` |
| dimensionless Hessian | `4.6291102552521645e-5` |
| open rectangle | `0.38 <= r_f <= 0.40`, `0.007 <= xi <= 0.0085` |
| minimum corner `m_KK` | `10487.542887151587 GeV` |
| corner `B/eps_loop` range | `[0.10701687703796335, 0.131587423075126]` |
| minimum corner `A/B` | `0.014` |

Again all corners pass.  These are exact consequences of a polynomial whose
coefficients were solved from the electroweak calibration surface.  Since the
full determinant has not generated `A,B,C6,C8`, neither rectangle is a
physical open-region certificate.

### 4.2 Free mixed-projector gap

For both projector orientations and 2001 grid points per orientation on
`-0.5 <= ML <= 0.5`, the smallest first root is

\[
 \min(m_1L)=1.2682794946152993
\]

at `ML=-0.5` in orientation `-1`, compared with the massless anchor
`pi/2=1.5707963267948966`.  The free control family is therefore strictly
gapped.  This does not establish a gap after the general boundary kinetics,
flavour bridge and neutral `6 x 6` block are included.

### 4.3 Flavour and Majorana algebra

For nonsingular long responses, direct factorization realizes four arbitrary
full-rank complex Yukawa targets with relative residual
`1.2266347333466993e-16`.  A non-diagonal normal-ordering seesaw calibration
gives

\[
 (m_1,m_2,m_3)=
 (0.009999999999999998,
  0.0131946959040366,
  0.05112827006656882)\ {\rm eV},
\]

with reconstruction residual `1.4761544707484236e-16` and heavy Majorana
singular values

\[
 (2.153548789513629\times10^{10},
  4.9530269799994415\times10^{10},
  1.1146963254850613\times10^{11})\ {\rm GeV}.
\]

No optimizer was used.  This proves algebraic reachability, not a derived
Majorana matrix or flavour pattern.  Because the complete Yukawa and
Majorana data were used to construct the matching matrices, the flavour
predictive surplus of this exercise is exactly zero.

## 5. Exact uncoupled continuum spectral core

The long-edge transfer problem was independently solved for constant diagonal
bulk masses, bare separated endpoint projectors, no boundary kinetics and no
high/long source mixing.  For `q=p_E L`, `mu=ML`,
`kappa=sqrt(q^2+mu^2)` and `h_kappa=(1-exp(-2 kappa))/(2 kappa)`, the stable
determinant ratios are

\[
 {\rho_g(q,\theta)\over\rho_g(q,0)}=
 {\det[1-e^{-2q}R_LR_J(\theta)]
  \over\det[1-e^{-2q}R_LR_J(0)]},
\]

and, for one of two identical Spin(5)-spinor principal blocks,

\[
 {\bar\rho_f(q,\theta;\mu)\over\bar\rho_f(q,0;\mu)}=
 {q^2h_\kappa^2+e^{-2\kappa}\cos^2(\theta/2)
  \over q^2h_\kappa^2+e^{-2\kappa}}.
\]

Principal angles between the gauge Neumann subspaces give
`log(rho_g(theta)/rho_g(0)) >= 0`.  The explicit fermion expression gives
`log(rho_f(theta)/rho_f(0)) <= 0`.  Gauge fields enter the one-loop potential
with a positive sign and fermions with a negative sign, so every retained
sector obeys

\[
 \boxed{V(\theta)-V(0)\geq0.}
\]

This is a theorem for all real constant diagonal `Q_i,L_i` masses, not a
numerical accident.  The uncoupled core has no electroweak-breaking Hosotani
vacuum.

The prototype supplies continuum checks without a KK truncation:

| check | result |
|---|---:|
| `L^4 Delta V(1.1)`, `(qmax,order)=(8,80)` | `0.2534245286955` |
| same, `(12,120)` | `0.2534504857394` |
| same, `(16,160)` | `0.2534505135511` |
| last-two difference | `2.78117756047358e-8` |
| gauge piece at `theta=1.1` | `0.04242067597` |
| fermion piece at `theta=1.1` | `0.21102983681` |
| 33-point global minimum | `theta=0`, `L^4 Delta V=0` |
| endpoint value | `L^4 Delta V(pi)=0.83683258394` |
| quasi-zero root at `theta=0`, `abs(mu)=8` | `mL=0.0053674111068` |
| quasi-zero asymptotic relative error | `1.58e-6` |

The generic Wilson angle leaves one electroweak-plus-`X` vector zero mode,
as required for electromagnetism; the count is four at `theta=0`, one at
`theta=0.70`, and four at `theta=pi`.  At `theta=0.70,mu=0`, the first six
spinor roots are

\[
 (1.220796326795,1.920796326795,4.362388980385,
  5.062388980385,7.503981633974,8.203981633974),
\]

exactly matching the analytic shifted towers.

The calculation also exposes another unmatched datum.  The abstract relation
`Y=T_R^3+X` does not select the canonical hypercharge direction until the
independent `Spin(5)` and `U(1)_X` kinetic normalizations are supplied.  The
sign theorem is independent of this angle, but a numerical full gauge
potential is not.

## 6. Why the full theory remains unevaluated

With high-edge chiral sources and nonzero long-edge bridges, the fermion
boundary matrix is schematically

\[
 {\mathbb M}_{\rm full}(p,\theta)=
 \begin{pmatrix}K_h(p)&\Lambda(p)\\
                 \Lambda^\dagger(p)&K_l(p,\theta)\end{pmatrix},
\]

so its determinant contains

\[
 \det K_h\,\det[K_l-\Lambda^\dagger K_h^{-1}\Lambda].
\]

The Schur-complement term can change the sign and harmonic content of the
fermion Wilson response.  It depends on all bridge matrices, high-edge source
propagators, bulk masses and kinetics, the neutral Nambu/Majorana domain and
the eta branch.  It is a load-bearing contribution, not a small correction.
No existing v94 program assembles this matrix for the frozen theory.

The absent pipeline must still:

1. construct massive matrix transfer/Dirichlet-to-Neumann responses for every
   gauge, ghost and fermion channel;
2. add the short-edge response, all junction and endpoint kinetics, the full
   flavour bridge and neutral charge-conjugating block;
3. evaluate stable determinant ratios and the finite Euclidean momentum
   integral with UV-cancellation tests;
4. locate the global Wilson minimum, canonical Higgs kinetic matrix, Hessian,
   all real or complex KK poles and quasi-zero alarms;
5. extract thresholds and evolve every retained independent coefficient to a
   common matching/extraction scale; and
6. compute canonically normalized residues, vertices and the declared
   electroweak, flavour, lepton-number, EFT-control, firewall and triality
   holdouts with numerical and truncation errors.

Useful regression components exist for interval determinants,
Dirichlet-to-Neumann maps, Schur complements, anomaly arithmetic, group
coefficients, four-dimensional flavour RG and seesaw algebra.  They do not
form this coupled pipeline.  Older `S3/T*`, `Delta`-scalar or fixed-scale
dynamics are not the current theory and cannot be imported to fill the gap.

## 7. Calibration and predictive-rank ledger

| item | role in this gate | independent prediction? |
|---|---|---:|
| `v`, `m_h` in the polynomial Wilson chart | solve matched chart coordinates | no |
| four Yukawa matrices and CKM structure | construct bridge factorizations | no |
| neutrino masses and mixing used to construct `M_R` | seesaw calibration | no |
| `L`, gauge/kinetic data and threshold scheme | accepted or still-unspecified matched inputs | no |
| reduced five- and ten-TeV rectangles | algebraic openness diagnostic | no |
| free mixed-projector gap | regression test for a restricted domain | no full-spectrum claim |
| uncoupled `theta=0` minimum | genuine negative statement about the restricted continuum core | yes, within that scope |
| full Wilson vacuum, Higgs mass/couplings, KK poles and precision/flavour holdouts | not computed | none |

The no-best-fit requirement is satisfied: the reduced calculations use direct
algebra and corner checks, not an optimizer, likelihood maximum or preferred
point.  But absence of fitting is not enough to establish naturalness.  A
physical robustness claim requires at least one validated open ball in the
complete quotient parameter space, with the full observable map, error
enclosure and all holdouts.  That map does not yet exist.  The correct
classification is therefore `NOT-EVALUABLE`, not `FEASIBLE-ROBUST`,
`FEASIBLE-FRAGILE` or `NO-REGION-IN-DOMAIN`.

## 8. Decision and kill ledger

| registered condition | result |
|---|---|
| finite full coefficient manifest | **fails:** the Gaussian card omits symmetry-allowed coefficients, while the phenomenology card lacks a canonical-dimension/loop truncation |
| complete coupled spectral determinant | **fails:** only the uncoupled long-edge core has been derived and run |
| coefficient-resolved threshold/RG evolution | **fails:** no current program joins the 5D spectral thresholds to the independent 4D coefficient flow |
| `K761-EFT` | **fires:** the omitted-operator and truncation uncertainty required by the registered holdouts is uncontrolled |
| `K761-VAC`, `K761-HIGGS`, `K761-SPEC`, `K761-EW`, `K761-FLAV` | not adjudicated for the full theory; the restricted uncoupled vacuum is unbroken |
| `K761-W` | not adjudicated for the full coupled response; the uncoupled calculation has no short-edge `w` dependence |
| `K761-Z3` | no new violation found, but Gate 759's conditional zero ideal was not upgraded to a full regulated theorem |
| `K761-TUNE` | not adjudicated; reduced open rectangles are below the full-theory error/control standard |
| anti-fit condition | **passes:** no optimizer, best fit or likelihood selection was performed |
| Gate-762 licence | **fails:** the workplan permits Gate 762 only after a full Gate-761 viability exit |

The manifest and evaluator failures are independently sufficient for `EXIT X`.
In ordinary language, the full coupled theory is not evaluable yet.
The exact uncoupled sign theorem sharpens the interpretation: the missing
junction data are also the only current place from which a breaking Wilson
potential could arise.  Treating them as arbitrary nuisance coefficients and
then choosing those that break electroweak symmetry would not answer the
registered naturalness question.

## 9. Source and provenance notes

The numerical diagnostic and continuum core are reproducible from
`audits/GATE761_REDUCED_MATCHED_EFT_DIAGNOSTIC.py` and
`audits/GATE761_CONTINUUM_SPECTRAL_CORE_PROTOTYPE.py`.  The frozen evidence
hashes used for this report are:

| file | SHA-256 |
|---|---|
| workplan | `c7eccc5fd417e60570b2622fa7c3494d1dd51c2b3738b4ec0717be8403c5650a` |
| finite-manifest audit | `a61bb6b01eb2a44cac0fa76c43d7d088610053727fa6f8ce347da8e2621397d2` |
| no-best-fit design audit | `f598ec8684e46bedb610a22d32aff84124662a17d88bd75e95d405456ff41abb` |
| open-region method audit | `db0ffe0c6675cc18cdf3a41a516d2e2b56c5df5ff922d8efc084dac21c776439` |
| machinery inventory | `dfed56f0855ac9a4188c5e1d4a9274b2518ed627da72d579a1c5c76bdf5f2aad` |
| continuum-core audit | `aaaf0cd0515ed3e6ff57f6985150af0f2f0d9491f13a48d08a64fcb92914d719` |
| reduced diagnostic | `427abc30104eeea06bb67fbd63146e9b5eb0be1c726d44f2b5d258718e002c7e` |
| continuum-core prototype | `163b7a7406d24eeb769ac7ff216e049e9662d4cc241e1e0cd80834eb7625b3c8` |

The Higgs calibration value is taken from the [2025 Particle Data Group Higgs
review](https://pdg.lbl.gov/2025/reviews/rpp2025-rev-higgs-boson.pdf).  The
rounded neutrino calibration card is based on the [Particle Data Group
neutrino-mixing review](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-neutrino-mixing.pdf).
The boundary-effective-action determinant framework is the one developed by
[Panico and Wulzer](https://arxiv.org/abs/hep-th/0703287); the present
determinants and sign result are derived and tested locally rather than copied
from that source.  These empirical inputs are explicitly calibrations, not
claimed outputs of the metric bundle.

## Machine-readable payload

~~~json
{"decision":{"exit":"X","failure_mode":"761-NOT-EVALUABLE","immediate_subfailure":"761-FINITE-CARD-NOT-YET-CLOSED","gate762_licensed":false,"status":"reduced charts pass, but the finite full coefficient card and coupled spectral/RG evaluator are absent"},"frozen":{"fields_changed":false,"best_fit_optimizer_used":false,"observations_used_as_calibrations":true,"gate758_sha256":"dd387713e3316bd37daa8f2ada9da236ca6c5b04b1764f1f259906f15f8d2328","gate759_note_sha256":"225f56deba513460c42139cc4e39da063103213b6c465631d44e8449c6ad1855","gate760_note_sha256":"e7cde16791628a39e52285cd70f5ae31e3661e353287302588b2a11085af5a91"},"manifest":{"closed_full_phenomenology_card":false,"constructible_maximal_gaussian_card":true,"lengths":2,"bulk_gauge_coefficients":6,"boundary_gauge_tangential_coefficients":10,"boundary_gauge_normal_coefficients":30,"bulk_fermion_mass_eigenvalues":12,"boundary_fermion_kinetic_blocks":18,"boundary_fermion_raw_real_coordinates":180,"neutral_junction_mass_form":"complex symmetric 6x6","complete_neutral_mass_real_coordinates":42,"charged_bridge_real_coordinates":90,"dimension_or_loop_power_counting_missing":true},"reduced":{"physical_gate_pass":false,"five_TeV_box":{"rf":[0.46,0.5],"xi":[0.018,0.022],"minimum_mKK_GeV":5215.0906189527195,"B_over_loop":[0.23237370057440063,0.3256929049913213],"minimum_A_over_B":0.036},"ten_TeV_box":{"rf":[0.38,0.4],"xi":[0.007,0.0085],"minimum_mKK_GeV":10487.542887151587,"B_over_loop":[0.10701687703796335,0.131587423075126],"minimum_A_over_B":0.014},"response_rank":3,"response_singular_values":[1.8551989812961758,1.4569681285723588,0.41890903195475393],"minimum_free_gap_m1L":1.2682794946152993,"factorization_relative_residual":1.2266347333466993e-16,"seesaw_relative_residual":1.4761544707484236e-16,"flavour_predictive_surplus":0},"spectral_core":{"derived":true,"full_coupled_evaluator":false,"junction_source_mixing":false,"uncoupled_EWSB":false,"global_minimum_theta":0.0,"sign_theorem":"Delta V(theta)>=0","representative_L4_DeltaV":0.2534505135511,"quasi_zero_mu8":0.0053674111068,"canonical_hypercharge_angle_unfixed":true},"missing":{"full_flavour_bridge_schur_complement":true,"high_edge_source_propagators":true,"junction_and_endpoint_kinetics":true,"majorana_nambu_eta_domain":true,"rg_matched_coefficients":true,"pole_residue_and_holdout_extraction":true,"truncation_error":true},"scope":{"naturalness_conclusion_licensed":false,"physical_masses_predicted":false,"higgs_firewall_full_response_retested":false,"triality_full_regulated_theorem_upgraded":false}}
~~~

**VERDICT: EXIT X / 761-NOT-EVALUABLE.**

**GATE 762 IS NOT LICENSED.**
