# Gate 759: fermion domain and compensated-triality closure (v94)

**Date:** 2026-08-31  
**Certificate:** `scripts/759_fermion_domain_and_compensated_triality.py`  
**Workplan:** `workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md`  
**Detailed audits:** `audits/GATE759_COMPENSATED_TRIALITY_ANOMALY_AUDIT.md`, `audits/GATE759_FERMION_DOMAIN_AUDIT.md`  
**Dependency:** Gate 758  
**Status:** **EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED -- THE FROZEN CARD HAS THREE CHIRAL FAMILIES, ZERO-MODE-FREE WILSON MEDIATORS, LOCALLY VANISHING GAUGE/TRIALITY ANOMALIES AND NO ANOMALY-FORCED CROSS-EDGE FIELD, BUT IT DOES NOT SELECT A NONZERO MAJORANA MATRIX OR TWIST, A FULL REAL/ETA DOMAIN, THE FLAVOUR BRIDGE, OR A UNIFORM FERMION GAP**

## 1. Executive result

The fermion and localized-anomaly problem is soluble as an external
two-domain field theory.  It is not derived by the present metric-bundle
structure.

Use the preregistered card

\[
\begin{array}{c|c|c}
\text{edge}&\text{five-dimensional Dirac fields}&\text{role}\\ \hline
I_w&3[(4,2,1)+(4,1,2)]&\text{three chiral Pati--Salam families}\\
I_H&3[(3,4)_{1/6}+(1,4)_{-1/2}]&\text{massive Wilson-Higgs mediators}.
\end{array}
\]

The high-edge projectors give exactly three all-left

\[
 (4,2,1)_L+(\bar4,1,2)_L
\]

families, or 48 Weyl components including three \(N^c\).  Opposite
Spin(4)-chirality projectors on the long edge give no fermion zero mode and,
at vanishing bulk mass, first momentum \(\pi/(2L)\).  The junction orientation
is chosen opposite to the corresponding high zero-mode chirality, so ordinary
Lorentz-scalar partial-compositeness mixings exist; the far projector is then
reversed.  The two boundary characters are a conjugate Standard-Model family
and a Standard-Model family.  Each is anomaly-free on its own.

This yields a useful positive theorem.  All perturbative continuous anomaly
polynomials vanish separately at every endpoint and on both sides of the
shared junction; every relevant weak factor sees 12 doublets; the refined
three-family compensated-triality class vanishes; and every covering-group
five-dimensional parity-anomaly half-level is integral.  The localized
anomaly vector is therefore `(0,0)`.  No spectator, mirror or nonzero
Chern--Simons inflow is anomaly-forced, so anomaly cancellation does not
require a field spanning the two edges.

The decisive failure is Majorana selection.  The compensated operation

\[
 g_B=PA\,h_B
\]

makes \(N^c\) neutral.  It therefore permits every entry of a complex
symmetric boundary Majorana matrix; it fixes neither a nonzero value nor its
rank, scale, texture or phase.  For a flat high zero mode a dimensionless
boundary matrix \(\mu\) would give

\[
 M_R={\mu\over\ell_w}={2w\over\pi}\mu,
\]

so the architecture can *house* a high Majorana mass, but it does not
generate it.  The existing regular family action has eigencharacters
\(1,\omega,\omega^2\), hence shifts \(\alpha=(0,1/3,2/3)\), with one exact
untwisted channel.  A universal \(\alpha=1/3\), deletion of the invariant
character, or a boundary matrix is a new choice.

A charge-conjugating twist of the complete high multiplet is also not a
fermion-only amendment: the Pati--Salam representations are complex, so it
requires a compatible charge-conjugating gauge automorphism or an explicit
Real/doubled bundle.  Gate 758 contains neither.  An \(N^c\)-only condition at
the Standard-Model junction is gauge-consistent, but its matrix is precisely
the free datum just identified.

The strict conclusion is

\[
 \boxed{\text{coherent anomaly-safe external EFT: yes}},\qquad
 \boxed{\text{derived/no-fit Gate-759 pass: no}}.
\]

## 2. Frozen projectors and spectra

### 2.1 High edge

For every family impose the same four-dimensional chirality at the two high
endpoints:

\[
\begin{array}{c|cc}
&-\ell_w&J\\ \hline
\Psi_L\sim(4,2,1)&L&L\\
\Psi_R\sim(4,1,2)&R&R.
\end{array}
\]

The zero modes are \((4,2,1)_L+(4,1,2)_R\).  Rewriting only the second
four-dimensional zero mode as all-left gives \((\bar4,1,2)_L\); its parent
five-dimensional field remains a fundamental \(4\) for the parity-anomaly
ledger.  With zero bulk mass, nonzero towers start at
\(\pi/\ell_w=2w\).

### 2.2 Long edge

Let \(S_4=+1\) on \((2,1)\) and \(-1\) on \((1,2)\) in

\[
 4\downarrow_{Spin(4)}=(2,1)+(1,2).
\]

At the junction allow \((2,1)_R+(1,2)_L\), the chiralities opposite to the
high physical boundary fields.  At \(y=L\) allow
\((2,1)_L+(1,2)_R\).  Equivalently, the allowed eigenspace of
\(\gamma^5S_4\) changes sign between the endpoints.  Each boundary condition
selects one half of the Dirac data and is maximal isotropic for the Green
boundary form.  A local Hermitian junction quadratic form replaces the direct
sum by its unitary graph and preserves self-adjointness, but depends on the
junction matrices.

Every long component has mixed endpoint conditions.  At zero bulk mass,

\[
 p_{5,n}={(n+1/2)\pi\over L},\qquad n=0,1,\ldots,
\]

and there is no long chiral zero mode.  An allowed bulk mass changes the
transcendental roots.  For large signed \(|ML|\), one orientation can develop
an exponentially light quasi-zero mode.  Because the Hermitian family bulk
mass matrices are independent data, the frozen symmetries do not prove the
uniform gap required by Gate 758.

### 2.3 Junction flavour bridge

The allowed scalar mixings have the schematic form

\[
 \bar q_L\lambda_q Q_R+\bar U_L\lambda_u u_R
 +\bar D_L\lambda_d d_R
 +\bar\ell_L\lambda_\ell L_R
 +\bar E_L\lambda_e e_R+\bar N_L\lambda_N N_R+\mathrm{h.c.}
\]

at \(J\).  The long bulk gauge vertex supplies the Wilson-Higgs insertion,
but the six complex family matrices and the long bulk mass/kinetic matrices
are independent.  Consequently

\[
 Y_u=\lambda_qF_Q\lambda_u^\dagger,\quad
 Y_d=\lambda_qF_Q\lambda_d^\dagger,\quad
 Y_\nu=\lambda_\ell F_L\lambda_N^\dagger,\quad
 Y_e=\lambda_\ell F_L\lambda_e^\dagger
\]

is a factorization, not a prediction.  It can accommodate realistic flavour
only after those coefficients are supplied and run.

## 3. Endpoint anomaly arithmetic

Localized anomalies can survive even if their integral vanishes, including
for zero-mode-free orbifold fermions.  This is why the calculation is made
endpoint by endpoint, as required by
[Scrucca--Serone--Silvestrini--Zwirner](https://arxiv.org/abs/hep-th/0110073)
and
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).

### 3.1 Continuous and global four-dimensional tests

At the Pati--Salam endpoint, per family,

\[
 A_{SU(4)^3}=2A(4)+2A(\bar4)=0.
\]

Both weak factors see four doublets per family.  At the junction, either a
Standard-Model family including \(N^c\), or its conjugate, obeys

\[
 A_{SU(3)^3}=A_{SU(3)^2Y}=A_{SU(2)^2Y}
 =A_{Y^3}=A_{\mathrm{grav}^2Y}=0.
\]

At the far long endpoint the complete
\(SU(3)\times SU(2)_L\times SU(2)_R\times U(1)_X\) family character has zero
\(SU(3)^3\), \(SU(3)^2X\), \(SU(2)_{L,R}^2X\), \(X^3\), and
gravitational--\(X\) anomalies.  Its conjugate is also zero.  With three
families each relevant weak factor has 12 doublets, so every Witten parity is
even.  Multiplication by the usual one-half endpoint localization weight
leaves zero.

### 3.2 Compensated triality

With signed all-left particle charges, the ordinary mixed weak coefficient is
\(\pm4N_f=\pm12=0\pmod3\).  Because \(g_B^3\) is a gauged colour-centre
operation, a refined ninth-root lift is also required.  Coloured particles
have lifted charge \(4\), giving

\[
 A_{SU(2)_L^2r_B}=12N_f=36=0\pmod9,
\]

and the opposite sign for \(SU(2)_R\).  After one-half localization the
coefficient is 18, still zero modulo nine.  Thus three families cancel the
refined class.  The faithful four-dimensional baryon-triality treatment is
consistent with the Dai--Freed analysis of
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009).

### 3.3 Five-dimensional parity levels

Use \(A(\mathbf N)=1\), \(2T(\mathbf N)=1\), and integer \(x=6X\).  The
covering-group half-levels are

\[
 k_{SU(4)}={1\over2}3(2+2)=6,
 \qquad k_{SU(3)}={1\over2}3\cdot4=6,
\]

\[
 k_{x^3}=-144,\qquad
 k_{xSU(3)^2}=6,\qquad
 k_{xSpin(5)^2}=0,\qquad k_{x\mathrm{grav}^2}=0.
\]

All are integral, so no fractional parity obstruction or additional matter
is forced.  Since the localized anomaly vector already vanishes, a nonzero
inflow term would create a boundary variation rather than cancel one.  An
integer eta/Chern--Simons representative remains regulator data.

The likely faithful long group is

\[
 {SU(3)_c\times Spin(5)\times U(1)_x\over\mathbb Z_6},
\]

but its exact embeddings into the shared junction quotient, non-liftable
bundles, charge-conjugating family matrix and regulator signs have not been
frozen.  Therefore the full quotient eta character is not yet defined.

## 4. Majorana and baryon fork

On every admitted high and long representation, \(h_B\) is a gauge-centre
operation up to the physical order-three quotient.  It commutes with the
ordinary chirality/projector domain, and same-representation junction
mixings have matching \(g_B\) phases.  On gauge-invariant operators it acts
as baryon triality, so the Gate-758 \(\Delta B=1,2\) zero ideal survives all
computed local anomaly tests.

For \(N^c\), however,

\[
 g_B(N^c)=1.
\]

The allowed boundary coefficient is therefore a generic complex symmetric
three-by-three matrix, with six complex entries.  The zero matrix is
technically natural if an otherwise exact lepton number is separately
retained; a nonzero matrix is equally allowed by the declared symmetry.
Neither branch is selected.

General particle--antiparticle boundary conditions on complex gauge
representations require a compatible gauge automorphism/Real structure; see
[Grzadkowski--Wudka](https://arxiv.org/abs/hep-ph/0501238).  Moreover, recent
explicit charge-conjugating interval calculations emphasize that the plain
condition produces a Majorana lowest/zero mode rather than automatically a
high nonzero gap
([Abe--Adachi--Fujimoto](https://arxiv.org/abs/2607.11150)).  The desired
nonzero order-three shift is additional data.

## 5. Firewall and computation licence

The anomaly result strengthens Gate 758: no anomaly-canceling field must
span the two domains.  For a fixed gapped self-adjoint junction response,
the exact fermion reflection matrix saturates at large \(wL\), so the
finite Wilson functional does not acquire a positive power of \(w\).

The frozen theory has not proved the hypotheses needed to make that an
unconditional fermion theorem.  The regular \(\alpha=0\) channel has a light
pole; arbitrary long bulk masses can generate quasi-zero modes; and the
coupled graph domain and kinetic Schur complement depend on six junction
matrices.  These data also determine the Hosotani Fourier coefficients.

Therefore Gate 759 is `R`, not `D` or `C`, and it does not license a numerical
neutrino or Hosotani prediction.

## 6. Kill ledger and decision

| kill | result |
|---|---|
| `K759-SPEC` | exact zero-mode counts pass, but the unrestricted bulk-mass ledger does not force a uniform mediator gap |
| `K759-DOM` | fires for a whole-multiplet charge-conjugating twist; an `N^c`-only junction domain exists but has a free matrix |
| `K759-MAJ` | fires: `g_B` permits but does not activate Majorana, and the regular deck retains `alpha=0` |
| `K759-ANOM` | does not fire on continuous, Witten, refined-triality or covering parity tests; the non-liftable quotient eta remains open |
| `K759-Z3` | passes on the ordinary domain and all computed anomaly sectors, conditional on the missing global eta tuple |
| `K759-W` | no growing term is found for a gapped positive response, but the required uniform fermion gap is not derived |

No observed fermion, neutrino, Higgs or proton datum was used.  No spectator,
mirror or inflow coefficient was added to obtain the result.

\[
 \boxed{\text{EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED}.}
\]

## Machine-readable payload

~~~json
{"anomaly":{"continuous_endpoint_polynomials_zero":true,"cover_parity_half_levels":{"long_SU3":6,"long_x3":-144,"long_x_SU3_sq":6,"long_x_Spin5_sq":0,"long_x_grav":0,"short_SU4":6},"full_nonliftable_quotient_eta_derived":false,"localized_CS_inflow_required":false,"localized_anomaly_vector":[0,0],"refined_gB_mod9_three_family":true,"witten_doublets_each_relevant_factor":12},"decision":{"exit":"R","failure_mode":"759-MAJORANA-DOMAIN-NOT-FORCED","hosotani_computation_licensed":false,"status":"coherent locally anomaly-free external fermion EFT; Majorana activation, full Real/eta domain, flavour matrices and uniform fermion gap are not derived"},"domain":{"bulk_charge_conjugating_complex_PS_compatible_with_frozen_gauge_domain":false,"classical_ordinary_projectors_self_adjoint":true,"exact_coupled_junction_domain_selected":false,"high_same_chirality_projectors":true,"junction_Nc_only_charge_conjugation_consistent":true,"long_opposite_projectors":true},"firewall":{"anomaly_forced_cross_edge_field":false,"fixed_gapped_fermion_response_positive_power_w":false,"full_fermion_uniform_gap_derived":false,"regular_alpha0_light_pole":true},"majorana":{"boundary_MR_flat_profile":"(2w/pi) mu","compensated_gB_Nc_neutral":true,"local_symmetric_matrix_allowed":true,"local_symmetric_matrix_complex_entries":6,"nonzero_activation_derived":false,"regular_deck_alphas":["0","1/3","2/3"],"uniform_alpha_1_3_derived":false},"matter":{"high_chiral_families":3,"high_weyl_zero_components":48,"junction_flavour_matrices":6,"long_L_5D_Dirac":3,"long_Q_5D_Dirac":3,"long_first_mass_zero_bulk":"pi/(2L)","long_mediator_chiral_zero_modes":0,"unwanted_charged_zero_modes":0},"scope":{"boundary_mass_fit_performed":false,"extra_matter_added":false,"higgs_mass_used":false,"neutrino_mass_used":false,"proton_lifetime_computed":false},"triality":{"DeltaB_1_2_zero_ideal_preserved_in_computed_sectors":true,"full_regulated_quantum_theorem":false,"ordinary_projectors_normalized_by_gB":true,"three_families_required_by_refined_mod9_class":true}}
~~~

**VERDICT: EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED.**

