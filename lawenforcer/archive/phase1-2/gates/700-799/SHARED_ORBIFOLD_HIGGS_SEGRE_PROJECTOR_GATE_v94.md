# Gate 750: shared orbifold Higgs/Segre projector and bulk-spurion obstruction (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/750_shared_orbifold_higgs_segre_projector.py`  
**Workplan:** `workplans/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE750_WORKPLAN.md`  
**Dependency:** Gate 749, `sc749-ed0f4b0fe90a315c471e`  
**Status:** **EXIT G / 750-SPURION -- THE SHARED AUTOMORPHISM ORBIFOLD EXACTLY PROJECTS THE DELTA ZERO MODE TO RANK ONE, BUT A HIGH-SCALE BULK DELTA VEV GENERATES A NONZERO O(gw) HIGGS MASS AT TREE LEVEL**

## Executive result

The proposed common orbifold does achieve the hoped-for baryon-side geometry.
It extends the programme's existing colour/lepton endpoint parity to the
minimal \(\operatorname{Spin}(5)\) gauge-Higgs branch.  In the declared
automorphism orbifold it leaves

\[
 A_5^{\rm zero}=(1,2,2)
\]

and only

\[
 \Delta^{\rm zero}=(1,1,2_R)
\]

after \(SU(4)\to SU(3)\times U(1)_{B-L}\).  Therefore

\[
 \Delta_{aI}=d_a\delta_{I\ell},
 \qquad \operatorname{rank}\Delta\le1
\]

identically in the zero-mode theory.  All six \(2\times2\) minors vanish, the
composite sextet is absent, and a nonzero doublet is gauge-equivalent to the
neutral Standard-Model-breaking direction.  This is a genuine Segre
projector, not a fitted purity coefficient.

The construction is also compatible with Gate 748's particle triality at the
classical zero-mode level.  Its explicit \(SU(4)\) compensator commutes with
the endpoint parity and fixes the leptonic \(\Delta\) VEV.  Conditional on a
nonzero VEV and an exact boundary/quantum Ward identity, the remnant acts as

\[
 \widehat g:{\cal O}_{\Delta B}\longmapsto
 \omega^{4\Delta B}{\cal O}_{\Delta B},
\]

so every local zero-mode coefficient with \(\Delta B=1\) or \(2\) vanishes at
any operator dimension and loop order.  Orbifold parity by itself does not
forbid the boundary operators; compensated particle triality does.

However, the simplest shared-bulk completion fails the Higgs requirement
before any Coleman--Weinberg calculation.  Completing
\(\Delta_R\) to a bulk \((4,4_5)\) introduces the mandatory kinetic term

\[
 |D_5\Delta|^2\supset
 g_5^2 A_5^{\hat a}A_5^{\hat b}
 \langle\Delta\rangle^\dagger
 T^{\hat a}T^{\hat b}\langle\Delta\rangle .
\]

The four \(\operatorname{Spin}(5)/\operatorname{Spin}(4)\) generators map the
surviving right doublet into its projected left partner.  The certificate's
explicit Clifford calculation gives a positive full-rank four-by-four Gram
matrix.  Thus a bulk VEV of size \(w\) supplies an
\(O(g_5^2w^2)\) entry in the \(A_5\) Hessian.  Higher-dimensional gauge
symmetry forbids a bare \(A_5^2\), but it does not forbid this covariant-
derivative interaction.  The positive-power-\(w\) Higgs projector therefore
does not vanish structurally.

This is the key reassessment.  The same bulk cannot naturally do both jobs.
The high-scale Majorana/\(\Delta\) sector must be sequestered from the
nonlocal Higgs: for example on a derived ultraviolet fixed defect, or on a
factorized high-scale geometry, while the Wilson Higgs lives in a separately
derived infrared/nonlocal sector.  Warping or localization may implement that
separation, but none is currently derived and no profile is chosen here.

Gate 750 selects **EXIT G**, failure mode **750-SPURION**.  It retains the
rank-one projector and conditional zero-mode baryon theorem as useful modules;
it rejects their naive shared-bulk union as Higgs insulation.

## 1. The globally honest meaning of the endpoint parity

Take

\[
 K_{\Delta,5}=
 \frac{\operatorname{Spin}(6)\times\operatorname{Spin}(5)}
 {\langle(-1,-1)\rangle}
\]

on an interval.  On the \(SU(4)\cong\operatorname{Spin}(6)\) fundamental,
write

\[
 P_4=\operatorname{diag}(+1,+1,+1,-1).
\]

Its determinant is \(-1\), so it is not literally an \(SU(4)\) element.  The
element

\[
 \widetilde P_4=e^{i\pi/4}P_4\in SU(4)
\]

induces the same conjugation, but
\(\widetilde P_4^2=iI_4\), not the identity.  The diagonal quotient does not
turn \([(iI_4,1)]\) into the identity.  The endpoint operation must therefore
be described honestly as an order-two **automorphism** with an equivariant
normalizer intertwiner, not as an order-two element of \(K_{\Delta,5}\).

Let \(\Omega_5\) act on the \(\operatorname{Spin}(5)\) spinor as \(+1\) on
\((2_L,1)\) and \(-1\) on \((1,2_R)\).  It reverses the four coset generators
and fixes \(\mathfrak{spin}(4)\).  The endpoint automorphisms are

\[
 P_0=(\operatorname{Ad}P_4,\operatorname{Ad}\Omega_5),
 \qquad P_\pi=(1,\operatorname{Ad}\Omega_5).
\]

On the quotient representation \((4,4_5)\), the intertwiners

\[
 {\cal P}_0=P_4\otimes\Omega_5,
 \qquad {\cal P}_\pi=1\otimes\Omega_5
\]

square to one, commute with the diagonal central identification, and satisfy
the interval reflection/translation consistency relation.  This proves a
globally coherent automorphism-orbifold candidate.  The choice of that
equivariant structure remains new boundary data; it is not derived from the
v94 metric action.

## 2. Exact gauge and scalar zero modes

For \(A_\mu\), the endpoint parities are

\[
\begin{array}{c|c|c}
\text{sector}&(P_0,P_\pi)&\text{zero mode}\cr\hline
SU(4)\text{ }SU(3)\times U(1)\text{ generators}&(+,+)&\text{yes}\cr
SU(4)\text{ leptoquarks}&(-,+)&\text{no}\cr
\operatorname{Spin}(4)\subset\operatorname{Spin}(5)&(+,+)&\text{yes}\cr
\operatorname{Spin}(5)/\operatorname{Spin}(4)\text{ coset}&(-,-)&\text{no}.
\end{array}
\]

The \(A_5\) signs are opposite.  Hence the leptoquark scalars have \((+,-)\)
and no zero mode, while the weak coset has \((+,+)\) and exactly four real
zero modes.  The intersection algebra is

\[
 \mathfrak{su}(3)_C\oplus\mathfrak u(1)_{B-L}
 \oplus\mathfrak{su}(2)_L\oplus\mathfrak{su}(2)_R.
\]

For \(\Delta\in(4,4_5)\), choose scalar intrinsic signs
\(\eta_0=+1\), \(\eta_\pi=-1\).  The complete table is

\[
\begin{array}{c|c|c}
\Delta\text{ component}&(P_0,P_\pi)&\text{zero mode}\cr\hline
(3,2_L)&(+,-)&\text{no}\cr
(1,2_L)&(-,-)&\text{no}\cr
(3,2_R)&(-,+)&\text{no}\cr
(1,2_R)&(+,+)&\text{yes}.
\end{array}
\]

Only one colour column survives.  Consequently

\[
 A_{IJ}=\epsilon^{ab}\Delta_{aI}\Delta_{bJ}=0
\]

for all six pairs \(I<J\).  The strict composite
\(H_R=\Delta\Delta\) keeps its symmetric \((10,3_R)\) Majorana component but
has zero \((6,1_R)\) component.  This deletes the colour-breaking rank-two
orbit and its charged sextet condensate from the zero-mode carrier.

It does not prove \(d_a\ne0\).  Activation and the scale of the VEV remain
separate dynamical questions.  It also does not exclude a tachyonic coloured
KK profile or a \(y\)-dependent condensate; that requires the full bulk
Hessian.

## 3. The price in fermion matter

The same colour/lepton parity splits a bulk family.  One five-dimensional
Dirac \((4,4_5)\) with one set of intrinsic signs cannot retain both quarks
and leptons.

Two bulk Dirac multiplets per family are the minimum zero-mode completion:

- one sign choice retains \((3,2_L)_L\) and \((3,2_R)_R\);
- the opposite first-end sign retains \((1,2_L)_L\) and \((1,2_R)_R\).

In an all-left convention the right modes conjugate to the required
\(R^c\).  Giving each physical five-dimensional Dirac particle uniform
\(q_{PA}=1\) reproduces \(q(L)=1\), \(q(R^c)=2\).  The massive Kaluza--Klein
towers remain, and the two-copy completion enlarges the Yukawa and RG ledger.
The existing three-family deck charges are not automatically uniform on these
bulk fields, so their complete extension is not derived.

Orbifold projections can localize gauge anomalies at separate fixed points
even when the integrated four-dimensional zero-mode spectrum is anomaly free.
The endpoint characters, five-dimensional parity/eta invariant and any
quantized Chern--Simons inflow must therefore be audited before the quantum
Ward identity is claimed.

## 4. Conditional zero-mode baryon theorem

Gate 748's compensator is

\[
 h_B=\operatorname{diag}
 \left(e^{2\pi i/9},e^{2\pi i/9},e^{2\pi i/9},\omega^2\right)
 \in SU(4).
\]

It is diagonal, commutes with \(P_4\), and lies in the endpoint-preserved
colour/\(B-L\) subgroup.  Since \(q_{PA}(\Delta)=1\), the combined action on
the surviving lepton column is

\[
 \omega\,h_{B,\ell}=\omega\omega^2=1.
\]

The gauge-Higgs \(A_5\) is particle-triality neutral and belongs to the
commuting \(\operatorname{Spin}(5)\) factor.  Thus both desired VEVs preserve
the same combined generator if \(\Delta\) is activated.

On low-energy gauge singlets Gate 748 proves that this generator acts as
\(\omega^{4B}\).  Exact Ward covariance then gives

\[
 C_{\cal O}=\omega^{4\Delta B}C_{\cal O}.
\]

For \(\Delta B=1,2\), the phase is nontrivial and \(C_{\cal O}=0\).  This is a
conditional zero-mode theorem for all local operator dimensions, not just a
list of proton-decay diagrams.  \(\Delta B=3\) remains allowed.

The conditions matter.  Standard-Model boundary gauge symmetry by itself
allows \(QQQL\) and \(u^cu^cd^ce^c\).  A fixed Majorana mass, a charged brane
spurion, a boundary Yukawa completion, a bilocal Wilson operator or a coloured
KK condensate can invalidate the premise unless it transforms covariantly.
The four-dimensional Dai--Freed result of Gate 748 does not replace the
fixed-point anomaly and inflow calculation.

## 5. The fatal shared-bulk Higgs Hessian

The gauge-Higgs Ward identity forbids a term written solely as a local
\(m^2A_5^2\).  It allows the gauge-invariant scalar kinetic term

\[
 S_\Delta\supset\int dy\,|D_5\Delta|^2.
\]

At a constant right-doublet VEV,

\[
 D_5\langle\Delta\rangle
 =-ig_5A_5^{\hat a}T^{\hat a}\langle\Delta\rangle.
\]

The coset generators are off-diagonal between the two
\(\operatorname{Spin}(4)\) Weyl spinors:

\[
 T^{\hat a}:(1,2_R)\longrightarrow(2_L,1).
\]

None annihilates a nonzero right-doublet VEV.  In an explicit Clifford basis,
the real Gram matrix

\[
 M_{\hat a\hat b}=
 \operatorname{Re}\left[
 (T^{\hat a}v)^\dagger(T^{\hat b}v)\right]
\]

has four positive eigenvalues and full rank.  Restoring normalization gives
an \(O(g_5^2w^2)\) term in the \(A_5\) Hessian.

A complete gauge-fixed diagonalization also contains odd \(\Delta_L\) modes
and their derivative mixing.  That calculation could redistribute a
Goldstone direction, but it cannot restore the required structural theorem:
the exact symmetry permits a nonzero positive-power-\(w\) invariant, and its
coefficient is already fixed by the covariant derivative.  Any cancellation
or zero-overlap profile would require an additional locality/factorization
lemma.  It cannot be assumed or fitted.

The declared shared **bulk** route therefore fails the Higgs firewall with
failure mode **750-SPURION**.

## 6. The independent one-radius obstruction

Even if the bulk Hessian vanished, one common flat radius would fail the
scale test.

For a loop potential written schematically as

\[
 m_h^2=\frac{C_h}{16\pi^2}R^{-2},
\]

setting \(R^{-1}=w=5.61\times10^9\,\mathrm{GeV}\) would require
\(C_h\simeq7.8\times10^{-14}\).  That is a new small coefficient, not a
prediction.

The committed trace interval is much worse:

\[
 M_X=\frac1{2R}=1.03\times10^{16}\,\mathrm{GeV},
 \qquad R^{-1}=2.06\times10^{16}\,\mathrm{GeV}.
\]

It would require

\[
 C_h\simeq5.8\times10^{-27}.
\]

Lowering \(R^{-1}\) to the TeV range also lowers the \((-,+)\) leptoquark
tower, whose first mass is \(1/(2R)\), to the TeV range.  That abandons the
committed high trace-gap ledger.  A generic warped bulk redshifts both towers;
it does not by itself keep the leptoquarks at \(10^{16}\,\mathrm{GeV}\) while
making only the Wilson Higgs infrared.

No radius, warp factor, localization mass or loop coefficient is selected.
No Higgs mass is predicted.

## 7. Minimal surviving redirects

The calculation leaves three sharply stated possibilities.

1. **Ultraviolet defect Majorana sector.**  Put only the leptonic
   \((1,2_R)\) breaker on a derived UV fixed defect, where there is no local
   \(D_5\) coupling to \(A_5\), while the Wilson Higgs is an IR/nonlocal mode.
   The defect origin, high local cutoff, activation and boundary Majorana
   operator must be derived.
2. **Factorized geometries.**  Keep the programme's high colour/leptoquark
   interval and derive a separate low \(\operatorname{Spin}(5)\) Wilson cycle.
   This sacrifices the single shared radius but cleanly separates the two
   physical tasks.
3. **Boundary-condition Majorana breaking.**  Replace the bulk \(\Delta\) VEV
   by boundary-condition breaking and derive a particle-triality-covariant
   nonlocal Majorana carrier.  Without such a carrier this merely removes the
   neutrino-mass mechanism.

All three are genuine changes of architecture.  The first is the leanest
candidate because the orbifold already supplies fixed defects and the desired
boundary representation, but neither its warp/locality theorem nor its
activation exists in v94.

## 8. Decision

The preregistered result is

\[
 \boxed{\text{EXIT G / 750-SPURION -- exact rank projector, failed shared-bulk
 Higgs insulation}.}
\]

The durable results are:

- an exact automorphism-orbifold Higgs zero-mode table;
- an exact kinematic rank-one \(\Delta\) zero-mode table;
- compatibility of that zero mode with the compensated particle triality;
- a conditional theorem killing every \(\Delta B=1,2\) zero-mode operator;
- a proof that the simplest common bulk reintroduces the high scale through
  \(|D_5\Delta|^2\); and
- an independent proof that one flat radius cannot serve the high and weak
  scales without a tiny input.

Activation, charged/coloured KK stability, the three-family bulk/deck lift,
fixed-point anomalies, Chern--Simons inflow, a physical interval and a derived
sequestering scale remain open.  There is no coefficient fit and no
proton-lifetime prediction.

## 9. Sources and internal anchors

- Gate 749, for the minimal \(\operatorname{Spin}(5)/\operatorname{Spin}(4)\)
  Higgs carrier, remnant shift and local/physical hierarchy distinction.
- Gate 748, for the strict composite Majorana branch, explicit compensator,
  faithful four-dimensional particle-triality anomaly and conditional
  all-operator theorem.
- Gate 746, for the required vanishing positive-power high-scale projector and
  the warning that physical \(O(w)\) breaking VEVs are Higgs spurions.
- `gates/300-399/PLUCKER_SEGRE_PURITY_NORMAL_BUNDLE_GATE_v94.md`, for the
  exterior-square rank carrier.
- `paper/sm_from_lorentzian_metrics_standalone_clean.tex`, lines 1242--1256
  and 1308--1316, for the standing fibre-internal reading of the interval;
  lines 31945--31971 and 31984--31990, for the existing colour/lepton parity
  and committed trace gap.
- [Dynamical symmetry breaking in Gauge-Higgs unification on
  orbifold](https://arxiv.org/abs/hep-ph/0401183), for the opposite
  \(A_\mu/A_5\) parity and Wilson-Higgs mechanism.
- [All-order Finiteness of the Higgs Boson Mass in the Dynamical Gauge-Higgs
  Unification](https://arxiv.org/abs/hep-ph/0607064), including its caveat that
  the non-Abelian orbifold all-order extension is conjectural.
- [Anomalies in orbifold field
  theories](https://arxiv.org/abs/hep-th/0110073), for fixed-point-localized
  anomalies even when integrated zero-mode anomalies cancel.
- [Localized anomalies in orbifold gauge
  theories](https://arxiv.org/abs/hep-th/0305024), for boundary anomaly and
  Green--Schwarz/Chern--Simons inflow constraints.
- [On Anomalies in Orbifold
  Theories](https://arxiv.org/abs/hep-th/0202144), for regulator-induced
  Chern--Simons cancellation in a five-dimensional orbifold example.

## 10. Machine-readable payload

~~~json
{"baryon":{"all_DeltaB_1_2_zero_in_zero_mode_EFT":"conditional on activation and an exact compensated PA Ward identity","compensator_commutes_with_endpoint_parities":true,"full_5d_boundary_inflow_audit_complete":false,"orbifold_parity_alone_forbids_boundary_baryon_operators":false},"decision":{"failure_mode":"750-SPURION","next":"derive a UV-defect or factorized high-scale Majorana sector separated from an IR/nonlocal Wilson Higgs","status":"kinematic rank-one projector works, but a bulk high-scale Delta VEV defeats the Higgs firewall at tree level"},"delta":{"activation_derived":false,"composite_sextet_zero_on_zero_modes":true,"only_zero_mode":"(1,1,2_R) after SU4 to SU3xU1","rank_at_most_one_kinematic":true},"dependency":{"gate749_common_id":"sc749-ed0f4b0fe90a315c471e"},"exit":"G","geometry":{"boundary_intersection_algebra":"su3+u1+su2L+su2R","global_normalizer_intertwiners_pass":true,"higgs_a5_zero_modes":4,"physical_interval_derived_from_v94":false,"scalar_leptoquark_zero_modes":0},"higgs":{"bare_local_A5_mass_forbidden":true,"bulk_Delta_covariant_hessian_zero":false,"bulk_Delta_induced_scale":"O(g5^2 w^2) in the A5 Hessian","positive_power_w_projector_vanishes":false,"shared_bulk_completion_viable":false},"matter":{"bulk_multiplets_per_family_minimum":2,"full_three_family_deck_completion_derived":false,"localized_anomaly_inflow_complete":false,"massive_towers_retained":true},"scale":{"committed_trace_interval_can_be_reused_for_Higgs":false,"common_flat_radius_closes_both_scales":false,"warp_or_localization_derived":false},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"proton_lifetime_computed":false}}
~~~

**VERDICT: EXIT G / 750-SPURION.**
