# Gate 749: minimal SO(6,5) orbifold Higgs firewall and spectral rank no-go (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/749_minimal_so65_orbifold_higgs_firewall.py`  
**Workplan:** `workplans/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE749_WORKPLAN.md`  
**Dependency:** Gate 748, `sc748-9322ef0990dcf09e23c1`  
**Status:** **EXIT R -- EXACT MINIMAL HIGGS CARRIER AND CLASSICAL LOCAL WARD FIREWALL; PHYSICAL WEAK-SCALE SEPARATION, FIVE-DIMENSIONAL QUANTUM COMPLETION AND BARYON-PRESERVING RANK-ONE VACUUM NOT DERIVED**

## Executive result

There is a real structural route to shielding the Higgs, but it is a branch
change rather than a repair of the present four-dimensional scalar potential.

Add the one weak metric direction already identified by Gate 747, so that the
compact internal factor becomes

\[
 K_{\Delta,5}=
 \frac{\operatorname{Spin}(6)\times\operatorname{Spin}(5)}
 {\langle(-1,-1)\rangle},
\]

and place the resulting gauge theory on an orbifold interval.  The endpoint
involution that fixes \(\operatorname{Spin}(4)\subset\operatorname{Spin}(5)\)
then has an exact parity split:

\[
 A_\mu:6\text{ even}+4\text{ odd},\qquad
 A_5:4\text{ even}+6\text{ odd}.
\]

The exactly four even \(A_5\) zero modes are colourless and transform as
\((1,2,2)\) under \(\operatorname{Spin}(6)\times\operatorname{Spin}(4)\).
They are precisely one Pati--Salam Higgs bidoublet.  This is not a chosen
scalar representation: it is the coset
\(\operatorname{Spin}(5)/\operatorname{Spin}(4)\).

The same higher-dimensional gauge symmetry supplies the desired local Ward
firewall.  A broken-direction gauge parameter vanishes at an endpoint, but
its normal derivative does not.  Since

\[
 \delta A_5=\partial_5\epsilon+[A_5,\epsilon],
\]

the boundary value of the candidate Higgs still shifts.  A local bulk or
boundary \(A_5^2\) mass is therefore forbidden.  The Higgs can acquire a
potential only through a nonlocal Wilson line around the compact direction.

This is the first concrete structural answer to the local ultraviolet part of
the hierarchy problem in the present programme.  It does **not** yet solve the
physical hierarchy.  The Wilson-line potential is allowed and generically
gives

\[
 m_H^2=O\!\left(\frac{g_4^2}{16\pi^2R^2}\right).
\]

If the only interval scale is the programme's Pati--Salam scale
\(w=5.61\times10^9\,\mathrm{GeV}\), the dimensionless loop unit is about
\(10^{13}\) above the Gate-745 Higgs target.  Obtaining the observed scale
would require a separately derived low inverse radius, warping or an exact
cancellation.  None is currently produced by the v94 metric data.  Choosing
one would be a fit, so this gate does not do it.

The baryon result is also sharper, but remains incomplete.  Gate 748's
particle triality extends classically to the bulk fermion: in four-component
language the left and right particle fields both have uniform charge one,
while the all-left conjugate \(R^c\) has charge two.  Gauge-Higgs interactions
are neutral.  A dynamical \(H_R\) or \(\Delta_R\Delta_R\) Majorana vertex is
neutral as well; a fixed Majorana mass is not.  Thus no unrelated conserved
fermion number is needed or imported.

However, neither the interval construction nor the orbifold forces the
rank-one, Standard-Model-aligned Pati--Salam-breaking vacuum on which the
compensated baryon triality survives.  In fact there is now a stronger scoped
no-go: the exact ordinary positive spectral trace is Schur-convex in the
composite Majorana eigenvalues and therefore prefers the equal-rank-two orbit
or ties it.  Higher heat terms, the Pfaffian/Pluecker identity, cyclicity and
the anomaly theorem cannot reverse that conclusion.  A genuine solution must
derive either a new rank-one finite-calculus projector or both a radial
activation term and an independent positive exterior-square channel above an
exact threshold.

Gate 749 therefore selects **EXIT R**.  Gauge-Higgs unification is a serious
research redirect with an exact minimal carrier and local firewall, not yet a
derived completion of the metric-bundle dynamics.

## 1. Exact minimal Higgs carrier

### 1.1 The parity census

Write the vector of \(SO(5)\) as

\[
 W_5=W_4\oplus L_1
\]

and use the endpoint involution

\[
 P=\operatorname{diag}(+1,+1,+1,+1,-1).
\]

Although this displayed matrix has determinant \(-1\), the same adjoint
automorphism is induced by \(-P\in SO(5)\), so there is no disconnected-group
shortcut in the calculation.  For the ten antisymmetric generators
\(J_{ij}\),

\[
 \operatorname{Ad}(P)J_{ij}=p_ip_jJ_{ij}.
\]

There are six generators \(J_{ab}\), \(1\le a<b\le4\), with parity \(+1\),
and four generators \(K_a=J_{a5}\) with parity \(-1\).  Four-dimensional
gauge fields obey this parity and the fifth component obeys the opposite one.
Consequently,

\[
 \begin{array}{c|cc}
 &\text{even zero-mode candidates}&\text{odd}\cr\hline
 A_\mu&6&4\cr
 A_5&4&6
 \end{array}.
\]

Keeping \(\operatorname{Spin}(6)\) even gives the exact zero-mode gauge
algebra

\[
 \mathfrak{so}(6)\oplus\mathfrak{so}(4),
 \qquad \dim=15+6=21.
\]

### 1.2 Representation and minimality

The commutators are

\[
 [J_{ab},K_c]=\delta_{bc}K_a-\delta_{ac}K_b,
 \qquad [K_a,K_b]=-J_{ab}
\]

up to the harmless sign convention for antisymmetric generators.  Thus the
four even \(A_5\) fields form the vector \(\mathbf4\) of \(SO(4)\), namely

\[
 \mathbf4=(\mathbf2,\mathbf2)
\]

under \(SU(2)_L\times SU(2)_R\).  They commute with the untouched
\(\operatorname{Spin}(6)\), hence

\[
 \boxed{A_5^{\rm zero}=(1,2,2)}.
\]

This also proves minimality inside the orthogonal series:
\(\dim SO(5)-\dim SO(4)=10-6=4\).  Gate 747 already proved that the old
\(SO(6,4)\) adjoint has no colourless \((1,4)\); the new fifth weak direction
adds exactly the missing four and no extra scalar zero mode.

This algebraic result uses only the compact maximal factor shared by the
candidate \(SO(6,5)\) metric extension.  It does not identify a compact
\(SO(11)\) model with the noncompact metric bundle.

## 2. The local Higgs firewall

### 2.1 Residual shift at the fixed points

The gauge parameter has the same orbifold parity as \(A_\mu\).  A coset
parameter \(\epsilon^{\hat a}\) is odd, so

\[
 \epsilon^{\hat a}(0)=\epsilon^{\hat a}(\pi R)=0.
\]

Its derivative is even and need not vanish.  For example,
\(\epsilon^{\hat a}(y)=c\sin(y/R)K_{\hat a}\) vanishes at both endpoints but
has derivatives \(\pm c/R\).  At a fixed point,

\[
 \delta A_5^{\hat a}=\partial_5\epsilon^{\hat a}+\cdots
\]

therefore contains an arbitrary shift.  A polynomial boundary term such as
\(m_b^2A_5^{\hat a}A_5^{\hat a}\) is not invariant, even though it would be a
singlet of the visibly unbroken \(SO(4)\).  The full five-dimensional gauge
symmetry likewise forbids a local bulk \(A_5^2\) term.

This is stronger than declaring a four-dimensional global shift symmetry.  It
is the inhomogeneous part of a gauge transformation.  It remains a quantum
selection rule only if the regulator, boundary action and anomaly/inflow
completion preserve the five-dimensional gauge symmetry.

### 2.2 What remains allowed

The gauge-invariant order parameter is the nonlocal holonomy

\[
 W=P\exp\!\left(i\int_0^{2\pi R}A_5,dy\right).
\]

Large gauge invariance makes its angle periodic, but it permits a function
such as \(\cos\theta_H\).  Gauge and matter loops therefore generate a finite
Wilson-line potential.  In four dimensions,

\[
 V_{\rm eff}=R^{-4}F(\theta_H),\qquad
 f_H=O((g_4R)^{-1}),
\]

and hence schematically

\[
 m_H^2=O\!\left(\frac{g_4^2}{16\pi^2R^2}\right).
\]

The one-loop finiteness and cutoff independence are standard consequences of
the nonlocal Wilson phase.  The stronger all-order theorem is proved in the
cited work for Abelian theory on \(T^n\); its extension to non-Abelian
\(S^1/Z_2\) theories is stated there as a conjecture.  Gate 749 therefore
claims the exact classical local counterterm obstruction, not a completed
all-order non-Abelian quantum theorem.

## 3. Local protection is not yet the weak scale

Gate 745's comparison target is

\[
 a_{H,\mathrm{crit}}=\frac{m_h^2}{2w^2}
 =2.48235739\times10^{-16},
\]

with \(w=5.61\times10^9\,\mathrm{GeV}\).  For the programme's relevant gauge
range \(g=0.58\)--\(0.709\),

\[
 \frac{g^2}{16\pi^2}=2.13\times10^{-3}
 \text{ to }3.18\times10^{-3}.
\]

If \(R^{-1}=O(w)\), this is \(8.6\times10^{12}\) to
\(1.28\times10^{13}\) times the target coefficient.  Merely removing a
quadratic divergence has therefore not removed the physical high scale.

As a diagnostic rather than a fit, the committed \(g=0.663\) would need

\[
 \frac{R^{-1}}{w}=O(3.0\times10^{-7}),
\]

corresponding to an inverse radius of order a few TeV.  A warped construction
could replace that ratio by a redshift.  But the current metric-bundle axioms
derive neither a fifth base interval, its radius, the endpoint involution, a
radion minimum nor a warp factor.  They also do not derive an exact
cancellation of \(F''(\theta_H)\).

No radius, warp factor, Wilson angle or threshold is chosen in this gate.  No
Higgs mass is predicted.

## 4. Matter: the zero-mode mirror objection can be softened

The complex spinor of \(\operatorname{Spin}(5)\) branches as

\[
 \mathbf4=(\mathbf2,\mathbf1)\oplus(\mathbf1,\mathbf2)
\]

under \(\operatorname{Spin}(4)\).  A five-dimensional Dirac field in
\((4,4)\) of \(\operatorname{Spin}(6)\times\operatorname{Spin}(5)\) is
well-defined on the diagonal quotient because the two central minus signs
multiply to \(+1\).

Use the standard fermion parity

\[
 \Psi(-y)=\eta\gamma^5P_s\Psi(y),\qquad \eta=-1,
\]

where \(P_s\) is \(+1\) on \((2,1)\) and \(-1\) on \((1,2)\).  The even
zero modes are then

\[
 (4,2,1)_L\oplus(4,1,2)_R.
\]

Writing every four-dimensional fermion as left handed turns the second term
into \((\bar4,1,2)_L\), exactly one Pati--Salam family.  The opposite
\((4,2,1)_R\) and \((4,1,2)_L\) zero modes are odd.

This answers Gate 747's zero-mode mirror objection: the orbifold can project
out the unwanted **massless** halves.  It does not erase the completion.
Nonzero Kaluza--Klein levels contain massive mirror towers, and the complete
five-dimensional determinant and anomaly must include them.

The bulk gauge vertex with \(A_5\) connects the two weak chiralities, so a
gauge-origin Dirac Yukawa exists.  One minimal multiplet does not derive the
observed three-family Yukawa matrices, up/down splitting or flavour
hierarchies.  Known gauge-Higgs models introduce bulk masses, extra
representations or boundary/nonlocal mixings for that purpose.  Those would be
new ledgers here, not predictions.

## 5. Particle triality in the enlarged branch

Gate 748 uses all-left charges

\[
 q(L,R^c,\Phi,\Delta,H_R)=(1,2,0,1,2)\pmod3.
\]

The physical right-handed field is \(R=(R^c)^c\), hence \(q(R)=1\).  The two
chiral halves of the bulk Dirac field therefore carry the same uniform charge
one.  Assigning the bulk connection, including \(A_5\), charge zero makes all
bulk gauge vertices neutral.  The orbifold parity commutes with this phase.

The Majorana distinction remains essential:

\[
 q(R^cR^c)=1,
\]

so a fixed Majorana mass breaks particle triality.  In contrast,

\[
 q(R^cR^cH_R)=0,
 \qquad q(R^cR^c\Delta_R\Delta_R)=0.
\]

A transforming dynamical Majorana carrier can preserve it.  Thus the
conserved fermion number sometimes imposed in compact gauge-Higgs GUT models
is neither necessary nor sufficient for this programme; in the cited
\(SO(11)\) construction proton protection is explicitly conditional on the
absence of Majorana neutrino masses.

What is not closed is the five-dimensional quantum theorem.  Projected bulk
fermions can distribute anomalies between the two fixed points, and a
five-dimensional parity anomaly or Chern--Simons inflow term may be required.
Gate 748's four-dimensional faithful Dai--Freed result does not by itself
perform that boundary/inflow audit.

More importantly, a \(q(\Delta)=1\) Pati--Salam-breaking VEV would ordinarily
break the phase.  Gate 748's baryon remnant survives only when a rank-one,
SM-aligned VEV admits the explicit \(SU(4)\) compensator.  The orbifold Higgs
construction neither supplies the Majorana scalar nor derives this vacuum.
Consequently the statement that every \(\Delta B=1,2\) operator vanishes
remains conditional, and there is no proton-lifetime number.

## 6. Exact scoped no-go for the present rank selector

The failure is not simply that a coefficient has not yet been calculated.
Within the committed crossed-square branch and an ordinary positive unweighted
spectral trace, the required sign is structurally unavailable.

### 6.1 Complete one-field invariants

Let \(\Delta\) be the \(2\times4\) matrix and let the two eigenvalues of
\(G=\Delta\Delta^\dagger\) be \(x,y\ge0\).  Define

\[
 r=\operatorname{tr}G=x+y,
 \qquad d=\det G=xy,
 \qquad 0\le d\le\frac{r^2}{4}.
\]

At nonzero norm, \(\Delta\) has rank one exactly when \(d=0\).  Singular-value
decomposition shows that the real polynomial invariant ring of one
\((4,2)\) field is generated by \(r,d\).  Passing from unitary to special
unitary factors adds no holomorphic scalar: with only the two weak rows, the
candidate four-vector wedge repeats rows and vanishes.  Both generators are
particle-triality neutral.

For

\[
 H_{aI,bJ}=\Delta_{aJ}\Delta_{bI},
\]

the nonzero eigenvalues of \(X=H^\dagger H\) are

\[
 x^2,xy,xy,y^2.
\]

Therefore

\[
 T_1=\operatorname{tr}X=r^2,
 \qquad T_2=\operatorname{tr}X^2=(r^2-2d)^2,
\]

and

\[
 Q_X=T_1^2-T_2=4d(r^2-d)\ge0.
\]

Through \(\Delta\)-degree eight, the strict-composite local potential is

\[
 V=c_0+Ar^2+Kd+Br^4+Cr^2d+Dd^2.
\]

Every displayed term is allowed by \(Q_{PA}\).  A Ward identity can forbid a
charged operator, but it cannot fix any of these neutral signs.

### 6.2 Exact thresholds for a genuine repair

Normalize the present spectral potential as

\[
 P_0=-\mu T_1+\frac12T_2.
\]

At fixed \(T_1=s\), add the minimal same-order purity channel

\[
 P_c=P_0+cQ_X.
\]

Then

\[
 \boxed{
 c>\frac12:\text{ rank one};\qquad
 c=\frac12:\text{ rank-flat};\qquad
 c<\frac12:\text{ equal rank two}.}
\]

Equivalently, for
\(V=-\mu u+Bv+C(u^2-v)\), the strict condition is \(C>B\).  An independent
lower-order exterior-square penalty

\[
 P_K=P_0+Kd
\]

selects rank one only for

\[
 \boxed{K>2\mu}
\]

in this normalization.  A merely positive \(K\) is not enough to overcome
the existing negative purity slope.  Equality is degenerate.  In committed
Scheme B, either purity penalty vanishes at \(\Delta=0\) and therefore cannot
activate the field; an independently derived negative radial term is still
necessary.

These conditions define a clean no-fit target.  They are not satisfied by
choosing convenient numbers: the new channel and its normalization must
follow from geometry.

### 6.3 All-orders positive-trace obstruction

For a constant internal squared eigenvalue \(z\) in four dimensions, an
ordinary positive spectral cutoff contributes, up to a common factor,

\[
 g(z)=\int_z^\infty(u-z)f(u)\,du,
 \qquad g''(z)=f(z)\ge0.
\]

Thus \(g\) is convex and the sum over eigenvalues is Schur-convex.  At fixed
\(T_1=s\), the rank-one and equal-rank-two spectra obey

\[
 (s,0,0,0)\succ(s/4,s/4,s/4,s/4),
\]

so

\[
 g(s)+3g(0)\ge4g(s/4).
\]

The full positive spectral trace therefore favours the spread/equal-rank-two
spectrum or ties it; it cannot select rank one.  This resums the finite heat
expansion and explains Gate 410's factor four.  Individually,

\[
 \frac{T_n(\text{rank two})}{T_n(\text{rank one})}=4^{1-n},
\]

giving \(1/4,1/16,1/64\) for the quartic, sixth- and eighth-order trace
terms.  A favourable sign in a truncated higher coefficient cannot override
the exact convexity result for a positive cutoff; where it appears to do so,
the omitted terms are essential.

Single spectral traces also do not independently generate the double-trace
quantity \((\operatorname{tr}X)^2\).  A projected, weighted, auxiliary-square
or multi-trace action would be a genuine new axiom and must be justified as
such.

### 6.4 Why the Pluecker identity is not the selector

Write the rows of \(\Delta\) as \(u,v\) and

\[
 A=u\wedge v,\qquad \|A\|^2=d.
\]

The composite sextet satisfies \(A\wedge A=0\), which is the Pfaffian/
Pluecker identity used by Gate 748 to remove a charged singlet condensate.
But every decomposable two-form satisfies it, including a nonzero one.  For
\(u=e_1,v=e_2\),

\[
 A=e_1\wedge e_2\ne0,
 \qquad A\wedge A=0.
\]

This \(\Delta\) has rank two.  The Pfaffian identity therefore does not impose
rank one.  Rank one requires the stronger six equations
\(u\wedge v=0\), or equivalently \(P_{(1,6)}H=0\).  Imposing those equations
would restrict the current 16-real fluctuation carrier and so must be derived
from a new finite-calculus projector, not relabelled as an existing syzygy.

## 7. What would count as a derivation now?

The Higgs and baryon tracks now have sharply different next lemmas.

For the Higgs, the metric bundle would have to derive all of the following:

1. an actual fifth interval or equivalent nonlocal cycle;
2. the endpoint involution, rather than a selected boundary condition;
3. a radius/radion or warp solution with the required separation from \(w\);
4. a non-anomalous five-dimensional Ward identity including boundaries; and
5. a realistic bulk/boundary fermion and Yukawa completion.

If those are derived, the Higgs is protected for a structural reason: it is a
connection holonomy, not an elementary high-scale scalar.  If the scale still
has to be chosen, the mechanism is only a technically natural effective
model.

For baryon triality, the clean alternatives are:

1. derive a positive auxiliary/curvature square proportional to
   \(\|\wedge^2\Delta\|^2\) with the exact normalization above threshold,
   together with a derived low-scale radial activation; or
2. derive a genuine Segre constraint \(P_{(1,6)}H=0\), making rank one
   kinematic, and then derive only the activation.

Neither option is a coefficient fit.  Both are minimally stated structural
changes.  The current one-copy cyclic spectral action cannot supply the first,
and the current finite fluctuation space does not supply the second.

The price of the gauge-Higgs branch is consequently explicit: one extra
metric-signature direction, a five-dimensional interval/topology, two endpoint
conditions, completed bulk multiplets, possible Chern--Simons/inflow data,
radion or warp dynamics, and new matching conditions.  Its carrier and local
firewall are economical; its full dynamics are not yet derived.

## 8. Decision

The preregistered stop rule gives

\[
 \boxed{\text{EXIT R -- exact carrier and local firewall, but only a research
 redirect until the interval scale and baryon vacuum are derived}.}
\]

This is useful progress rather than closure:

- the Higgs can be insulated from **local** high-scale masses by a genuine
  gauge Ward identity;
- the required representation is exactly the minimal extension already
  selected by the metric algebra;
- the chiral zero-mode family can be obtained without massless mirrors;
- particle triality has a coherent classical bulk interpretation; but
- the physical weak scale, five-dimensional quantum completion and rank-one
  Majorana vacuum remain absent.

There is no coefficient fit, no Higgs-mass prediction and no proton-lifetime
prediction.

## 9. Sources and internal anchors

- Gate 747 and `scripts/747_spectral_particle_grading_and_higgs_birth.py`, for
  the absence of a colourless weak four in \(SO(6,4)\) and the exact minimal
  \(SO(6,5)\) extension.
- Gate 748 and `scripts/748_spectral_majorana_fork_and_triality_closure.py`,
  for the strict composite/fundamental Majorana fork, faithful triality audit,
  Pfaffian identity and current vacuum obstruction.
- `scripts/410_inner_fluctuation_scalar_sector.py` and
  `scripts/412_dynamical_vacuum_test.py`, for factor-four rank-two
  anti-selection and the Scheme-B zero vacuum.
- Gates 320, 413 and 492, for the previous exact purity threshold, boundary
  coefficient audit and two-sign activation/purity theorem.
- [Gauge-Higgs Grand Unification](https://arxiv.org/abs/1504.03817), for the
  independent \(SO(11)\) orbifold construction whose boundary intersection is
  Pati--Salam and whose extra gauge component has four Higgs zero modes.  Only
  this compact branching/parity mechanism is transported here.
- [Dynamical symmetry breaking in Gauge-Higgs unification on
  orbifold](https://arxiv.org/abs/hep-ph/0401183), for opposite
  \(A_\mu/A_5\) parities, Wilson-line Higgs dynamics and the compactification-
  scale character of the generated mass.
- [All-order Finiteness of the Higgs Boson Mass in the Dynamical Gauge-Higgs
  Unification](https://arxiv.org/abs/hep-ph/0607064), for the Abelian all-order
  result and the explicit non-Abelian/orbifold conjecture caveat.
- [The Spectral Action Principle](https://arxiv.org/abs/hep-th/9606001), for
  the positive cutoff trace underlying the convexity audit.
- [Spectral Action for Robertson--Walker
  Metrics](https://arxiv.org/abs/1105.4637), for the derivative-moment signs
  that explain why a finite higher-heat truncation is not a sign theorem for
  the exact trace.

## 10. Machine-readable payload

~~~json
{"baryon":{"all_DeltaB_1_2_operators_derived_zero":false,"classical_bulk_PA_extension_exists":true,"fixed_majorana_mass_preserves_PA":false,"full_5d_boundary_inflow_audit_complete":false,"imported_fermion_number_used":false,"rank_one_compensated_vacuum_derived":false},"decision":{"next":"derive the interval/scale from metric data or abandon this redirect; independently derive a Segre projector or activation plus a positive exterior-square channel","status":"exact Higgs carrier and classical local Ward firewall; physical weak-scale and baryon vacuum not derived"},"dependency":{"gate748_common_id":"sc748-9322ef0990dcf09e23c1"},"exit":"R","geometry":{"a5_even_zero_modes":4,"amu_even_generators":6,"boundary_involution_derived_from_v94":false,"higgs_representation":"(1,2,2) under Spin(6)xSpin(4)","interval_derived_from_v94":false,"minimal_colourless_weak_extension":"Spin(5)/Spin(4)","zero_mode_gauge_algebra_dimension":21},"higgs":{"all_order_nonabelian_orbifold_finiteness_proved":false,"local_boundary_mass_forbidden_by_remnant_shift":true,"local_bulk_mass_forbidden_by_5d_gauge_symmetry":true,"physical_w_insulation_derived":false,"radius_or_warp_fit_performed":false,"uv_local_firewall_exists":true,"wilson_line_mass_scale":"O(g4^2/(16 pi^2 R^2))","wilson_line_potential_allowed":true},"matter":{"desired_chiral_zero_modes_projectable":true,"massive_mirror_towers_remain":true,"observed_yukawa_texture_derived":false,"spin5_spinor_branch":"4=(2,1)+(1,2)"},"rank_selector":{"activation_independently_required":true,"derived_in_v94":false,"lower_order_threshold":"K>2mu in the normalized P0+K d convention","ordinary_positive_spectral_trace_can_select_rank_one":false,"pfaffian_identity_implies_rank_one":false,"reason":"Schur convexity at fixed Tr(HdagH)","same_order_threshold":"c>1/2 for P0+c QX"},"scope":{"coefficient_fit_performed":false,"higgs_mass_predicted":false,"metric_bundle_dynamics_closed":false,"proton_lifetime_computed":false}}
~~~

**VERDICT: EXIT R.**
