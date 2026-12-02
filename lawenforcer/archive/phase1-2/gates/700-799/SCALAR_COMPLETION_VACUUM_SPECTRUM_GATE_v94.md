# Scalar-completion vacuum and spectrum gate (v94)

**Gate:** 743  
**Date:** 2026-08-28  
**Verification:** `scripts/743_scalar_completion_vacuum_spectrum.py`  
**Dependency:** Gate 742 model freeze and Gate 342 rank-one seed

## 0. Executive verdict

**EXIT C -- A GLOBAL TREE-LEVEL WITNESS EXISTS; THE GENERAL PARENT VACUUM,
NATURAL LIGHT-HIGGS HIERARCHY AND NUMERICAL THRESHOLD ORDER REMAIN
CONDITIONAL.**

The proposed minimal-plus-mediator field content is not empty or
tree-level inconsistent.  There is a simple renormalizable positive-square
potential whose unique zero set modulo gauge is the desired rank-one
Pati--Salam-breaking orbit.  For \(k\ne0\), the mediator necessarily acquires
an induced, deck-neutral Standard-Model-singlet VEV.  An analytic rank-one
orbit decomposition shows that all 67 physical
\(\Delta+X\) directions are positive, and exactly nine directions are gauge
Goldstones.  A simultaneous parent-covariant positive portal selects one
light Higgs doublet inside \(\Phi\), gives one 125 GeV scalar and four
positive heavy bidoublet modes, with three electroweak Goldstones.

This is a constructive witness inside the Gate-742 symmetry-allowed field
content, not a classification of the full potential.  Gate 742 deliberately
leaves the exhaustive independent invariant basis open.  The witness's
transparent square
relations are not RG-protected by the frozen symmetry; Gate 742 supplies no
coefficient values, full parent minimisation, or numerical threshold order.
The light eigenvalue is also a severe boundary tuning rather than a geometric
prediction.  Thus the completion is usable as a declared matched-EFT branch,
but EXIT S is not earned.

## 1. Pre-registered exits

- **EXIT S -- closed scalar completion:** the full independent parent
  potential has a proved global desired vacuum, positive complete spectrum,
  derived light eigenvector and numerical threshold order.
- **EXIT C -- conditional constructive completion:** an explicit
  renormalizable stable witness exists, but the general potential,
  naturalness or threshold data remain independent inputs.
- **EXIT O -- vacuum/spectrum obstruction:** no desired stationary orbit can
  be made bounded and tachyon free with the frozen field/operator content.
- **EXIT X -- integrity failure:** a dependency, payload, count or exact
  arithmetic check fails.

The calculations below select EXIT C.

## 2. Assumed Gate-742 model card and dependency pin

Until the parallel Gate 742 seal is inserted, this gate assumes exactly:

\[
G_{\rm PS}=\frac{SU(4)_C\times SU(2)_L\times SU(2)_R}{\mathbb Z_2},
\]

\[
\Phi\sim(1,2,2),\qquad
\Delta_0\sim(4,1,2),\qquad
X\sim(10,1,3).
\]

All three scalars have total diagonal deck charge zero.  The VEV-carrying
\(\Delta_0\) line is the explicitly selected combination
\(q_W=2,q_{\rm fam}=1,q_{\rm diag}=0\).  In the left-Weyl convention
\(R^c\sim(\bar4,1,2)\), both

\[
y_R R^cR^cX,
\qquad
kM_X X^\dagger {\cal P}_{(10,3)}(\Delta_0\Delta_0)+\text{h.c.}
\tag{2.1}
\]

are gauge and deck invariant.  The projector is a nonzero orthogonal
projector in the canonical kinetic norm; its Clebsch normalization is
absorbed into \(k\).  There is one
normalized light Standard-Model doublet direction in \(\Phi\), with the
orthogonal doublet intended heavy.  \(H_{15}\), trace, coset and Wilson modes
are excluded as propagating scalars.

The frozen Gate-742 dependency has common identifier
sc742-dbc965c69c7254ec74f8 and payload SHA-256
dbc965c69c7254ec74f8a9b3d02635d5de88dd2aff6d8716d80b485fcce6d1d9.
Gate 742's EXIT S freezes this declared card only; it does not assert a
complete scalar invariant basis or close the vacuum.  No choice made in this
gate enlarges that model card.

## 3. Renormalizable parent witness

Write \(\Delta\) as a \(2_R\times4\) complex matrix and define the Gate-342
invariants

\[
r=\operatorname{tr}\Delta^\dagger\Delta,
\qquad
q=\frac12\left[r^2-\operatorname{tr}
 (\Delta^\dagger\Delta)^2\right]=s_1^2s_2^2\ge0.
\tag{3.1}
\]

Let \({\cal P}={\cal P}_{(10,3)}\).  The witness is

\[
\boxed{
V_{\Delta X}=\lambda_\Delta(r-w^2)^2+\kappa_\Delta q
+\left\|M_XX+k{\cal P}(\Delta\Delta)\right\|^2
}
\tag{3.2}
\]

with \(\lambda_\Delta,\kappa_\Delta,M_X^2>0\).  Expanding the final square
gives an ordinary mass term, the required dimension-three cubic, and a
quartic:

\[
M_X^2X^\dagger X+
\left[kM_XX^\dagger{\cal P}(\Delta\Delta)+\text{h.c.}\right]
+|k|^2\|{\cal P}(\Delta\Delta)\|^2.
\tag{3.3}
\]

Every term has polynomial degree at most four, so this is a renormalizable
potential, not a hidden higher-dimensional ansatz.

### 3.1 Boundedness and global zero locus

Every term in (3.2) is nonnegative.  Equality holds precisely when

\[
r=w^2,\qquad q=0,\qquad
X_0=-\frac{k}{M_X}{\cal P}(\Delta_0\Delta_0).
\tag{3.4}
\]

The first two equations say that \(\Delta_0\) has norm \(w\) and rank one.
All such matrices form the single Gate-342 gauge orbit with stabilizer
\(SU(3)_C\times SU(2)_L\times U(1)_Y\).  The third equation slaves \(X\)
covariantly to the same orbit.  Because the symmetric square of the
Standard-Model-singlet \(\Delta_0\) direction is itself an SM singlet,
\(X_0\) does not reduce the stabilizer further.

The global minimum of this particular tree potential is therefore proved,
not merely found on the neutral ray.

The simultaneous parent-covariant Higgs terms used below are

\[
V_{\Phi|\Delta}=\lambda_\Phi
 \left(\operatorname{tr}\Phi^\dagger\Phi-\frac{v^2}{2}\right)^2
+\zeta\operatorname{tr}_{R}\!\left[
 (\Phi^\dagger\Phi)(\Delta\Delta^\dagger)\right],
\qquad \lambda_\Phi,\zeta>0.
\tag{3.6}
\]

Both terms are Pati--Salam invariant, renormalizable and nonnegative.  For
rank-one \(\Delta_0\), the portal vanishes exactly when \(\Phi\) has support
on the orthogonal \(SU(2)_R\) line.  The combined zero set of
\(V_{\Delta X}+V_{\Phi|\Delta}\) is one gauge orbit with Standard-Model then
electromagnetic stabilizer.  Thus the witness is simultaneous at the parent
level; no broken-phase potential has been inserted by hand.

### 3.2 Majorana activation and the nonzero-mediator lesson

For \(k\ne0\), \(X_0=0\) is not stationary once \(\Delta_0\ne0\); the cubic
would leave an \(X\) tadpole.  Substitution of (3.4) into (2.1), or tree-level
elimination of \(X\), gives

\[
{\cal L}_{\rm eff}\supset
-\frac{y_Rk}{M_X}(R^cR^c){\cal P}(\Delta\Delta),
\qquad
M_R=\frac{y_Rk}{M_X}w^2
\tag{3.5}
\]

in the unit-Clebsch convention.  The two deck-allowed entries of \(y_R\)
remain independent.  Equation (3.5) supplies the missing gauge-invariant
Majorana carrier; it does not predict either entry.

## 4. Stationarity, Hessian and mass positivity

Stationarity follows immediately because all three square/positive
invariants vanish at (3.4).  Positivity is stronger than a neutral-ray test.
Analytically, the singular-value/orbit decomposition near a rank-one point
splits the 16 real \(\Delta\) directions as

\[
9\ \text{gauge-orbit}+1\ \text{radial}+6\ \text{rank-lifting}.
\tag{4.1}
\]

The differential of \(r-w^2\) controls the radial direction.  The quadratic
part of \(q\) controls the six real components of the complex colour triplet,
with Gate-342 seed mass \(m_{\Delta_3}^2=\kappa_\Delta w^2>0\).  The
linearization of the final norm square contains the invertible block
\(M_X\mathbf 1_{60}\) on all 60 real \(X\) variations.  Completing that
square can therefore slave \(\delta X\) to any \(\delta\Delta\), but cannot
remove the positive radial or rank-lifting terms.  The normal quotient thus
has

\[
1+6+60=67
\tag{4.2}
\]

positive directions.  Its kernel has dimension \(76-67=9\), exactly the
covariant gauge orbit (including the induced motion of \(X_0\) when
\(k\ne0\)), and every physical direction is positive.  This is an analytic
local-orbit argument;
the certificate checks its representation dimensions and arithmetic but
does **not** construct an explicit component tensor for \({\cal P}_{(10,3)}\)
or numerically diagonalize the full \(76\times76\) Hessian.

For an explicit mass check take

\[
\lambda_\Delta=\kappa_\Delta=1,\qquad
k=\frac12,\qquad M_X=5w.
\tag{4.3}
\]

In canonical \((\Delta\hbox{-radial},\operatorname{Re}X_\parallel)\)
coordinates, the Hessian is

\[
\frac{{\cal H}_{\rm rad}}{w^2}
=\begin{pmatrix}5&5\\5&25\end{pmatrix},
\qquad
\det\frac{{\cal H}_{\rm rad}}{w^2}=100,
\tag{4.4}
\]

with eigenvalues

\[
\frac{m_\pm^2}{w^2}=15\pm5\sqrt5
=(3.81966\ldots,26.18034\ldots)>0.
\tag{4.5}
\]

More generally, completion of the \(\delta X\) square leaves precisely the
strictly positive radial and rank-lifting quadratic forms on the seven
normal \(\Delta\) directions.  A tangent variation is null only when it is a
gauge-orbit variation and \(\delta X\) follows the covariant slaving relation
(the induced VEV is nonzero only for \(k\ne0\)).  Thus the analytic
decomposition (4.2), not only the aligned check (4.4), excludes physical
tachyons on the witness.

## 5. Full component and Goldstone count

The frozen complex fields contain

\[
\Phi:8,\qquad\Delta:16,\qquad X:60,\qquad 8+16+60=84
\tag{5.1}
\]

real scalar components.  At the Pati--Salam step,

\[
\dim G_{\rm PS}=21,\qquad \dim G_{\rm SM}=12,
\]

so there are exactly nine Goldstones.  The \(\Delta+X\) sector contains
\(76-9=67\) positive physical scalar directions.  The finite central
quotient does not change this Lie-algebra count.

Electroweak breaking supplies three further Goldstones.  Relative to the
original Pati--Salam group there are then twelve eaten directions and

\[
84-12=72
\tag{5.2}
\]

physical scalars: one intended light Higgs and 71 intended heavy modes.

## 6. Parent-covariant exact-alignment Higgs witness

Equation (3.6) gives the cleanest simultaneous construction.  After
\(\Delta_0\) breaks \(SU(2)_R\), call the doublet in the kernel of
\(\Delta_0\Delta_0^\dagger\) \(H_1\), and the parallel doublet \(H_2\).
Then only \(H_1\) can lie on the zero set.  Its norm is \(v/\sqrt2\), while
\(H_2=0\).  Three angular modes of \(H_1\) are electroweak Goldstones and the
physical masses are

\[
m_h^2=2\lambda_\Phi v^2,
\qquad
m_{H_2}^2=\zeta w^2
\tag{6.1}
\]

for each of the four real components of the orthogonal doublet before small
electroweak splittings.  Taking

\[
\lambda_\Phi=\frac{125^2}{2(246)^2},
\qquad \zeta=1
\tag{6.2}
\]

gives exactly one 125 GeV Higgs and four positive modes of order \(w\).
The portal is an exact-alignment witness.  The general Gate-742 potential can
rotate and split these modes; its independent invariants and coefficients
must be enumerated and matched rather than silently set to (3.6).

## 7. Threshold order and light-heavy cost

For the illustrative point (4.3) and (6.2), the scalar buckets are

\[
h\ll \{H_2,\Delta_{\rm transverse}\}=O(w)
<\{\Delta\hbox{-radial},X\}=O(2w\text{--}5w).
\tag{7.1}
\]

This is only a witness ordering.  The full symmetry-allowed potential
contains additional independent portal and orbit couplings that Gate 742
does not exhaustively enumerate; gauge thresholds depend on \(g_4,g_R\), and the
heavy-neutrino eigenvalues depend on the two independent entries of \(y_R\).
No programme-level total threshold order follows from the field card.
Actual eigenvalues must be used in matching rather than assigning everything
to one nominal \(M_3\).

The hierarchy is numerically severe.  With the committed
\(w=5.61\times10^9\) GeV and \(v=246\) GeV,

\[
\frac{v^2}{w^2}=1.92\times10^{-15}.
\tag{7.2}
\]

Selecting one light eigenvalue from a generic bidoublet mass matrix is tuned
at this order.  A generic heavy-scalar portal gives

\[
\delta m_h^2\sim\frac{\lambda_{\rm portal}}{16\pi^2}w^2.
\tag{7.3}
\]

Keeping this no larger than the electroweak scale without threshold
cancellation requires \(\lambda_{\rm portal}\) of order \(10^{-13}\) or
smaller.  This is a boundary hierarchy/naturalness cost, not a derived light
eigenvalue and not a mathematical inconsistency.

## 8. What the witness proves, and what it does not

### Proved constructively

- the required cubic is compatible with a bounded renormalizable potential;
- the desired rank-one orbit is the exact global zero set of one potential;
- for \(k\ne0\), \(X\) has the required induced neutral VEV and activates
  Majorana masses;
- the parent Hessian has nine Goldstones and 67 positive physical modes;
- the simultaneous parent bidoublet sector has an exact-alignment,
  one-light-Higgs point with four positive heavy modes; and
- there is therefore a nonempty tree-level viable parameter region.

### Not proved

- an exhaustive independent invariant basis or a global-vacuum
  classification of the full Gate-742 field content;
- that the positive-square coefficient relations are selected by metric
  geometry or preserved by RG flow (they are not RG-protected by the stated
  symmetry);
- a derived Higgs rotation or natural explanation of \(v/w\);
- numerical scalar, vector and Majorana boundary values; or
- a unique total threshold order and finite threshold corrections; or
- proton safety for the coloured \(X\) components and their
  Pati--Salam-related fermion couplings.

Small symmetry-allowed perturbations preserve a local tachyon-free vacuum by
continuity, but only an explicit scan or analytic orbit-space treatment of
the full coefficient set can determine its global phase diagram.  Gate 744
must therefore run conditionally on declared boundary coefficients and match
at actual eigenvalue thresholds.

## 9. Reproduction and canonical payload

Run from the v94 repository root:

```text
python scripts/743_scalar_completion_vacuum_spectrum.py
```

The standard-library certificate pins Gates 342 and 742, checks continuous
and deck representation arithmetic, the positive-square zero locus, the
exact aligned radial Hessian, analytic orbit-dimension arithmetic,
component/Goldstone counts, parent-covariant Higgs boundedness and masses,
hierarchy arithmetic and the C/S/O/X exit tree.  It does not claim an
explicit tensor-coordinate projector or full numerical Hessian calculation.

```json
{"active_scalar_real_components":{"Delta_(4,1,2)_complex":16,"Phi_(1,2,2)_complex":8,"X_(10,1,3)_complex":60,"total":84},"assumed_model_card":{"Delta":"(4,1,2), q_W=2, q_fam=1, q_diag=0; one VEV eigenline","Phi":"(1,2,2), q_diag=0","X":"(10,1,3), q_diag=0","excluded_propagating_scalars":["H15","trace mode","coset modes","Wilson moduli"],"fermion_convention":"left-Weyl R^c=(bar4,1,2)","gauge_group":"(SU(4)_C x SU(2)_L x SU(2)_R)/Z2","majorana_vertices":["y_R R^c R^c X","k M_X X^dagger P_(10,3)(Delta Delta)+h.c."]},"boundedness":{"parent_witness_conditions":"lambda_Delta,kappa_Delta,M_X^2,lambda_Phi,zeta>0","tree_level_global_witness":true},"counterterm_statement":{"complete_parent_basis_enumerated_and_certified":false,"full_general_parent_global_minimum_classified":false,"positive_square_coefficient_locus_protected_by_extra_symmetry":false,"rg_stability_of_witness_locus_proved":false},"dependency_gate742":{"common_id":"sc742-dbc965c69c7254ec74f8","payload_sha256":"dbc965c69c7254ec74f8a9b3d02635d5de88dd2aff6d8716d80b485fcce6d1d9"},"exit":"C","gate":743,"goldstone_and_physical_count":{"after_electroweak_breaking":{"goldstones_total":12,"heavy_physical_intended":71,"light_physical":1,"physical_total":72},"pati_salam_breaking":{"Delta_plus_X_real":76,"goldstones":9,"positive_physical":67}},"higgs_hierarchy":{"higgs_mass_GeV":125,"portal_naturalness_bound_order":"lambda_portal <= O(1e-13) absent matching cancellation","status":"boundary tuning, not a derived light eigenvalue","v2_over_w2":"1681/874225000000000000","v_GeV":246,"w_GeV":5610000000},"higgs_parent_witness":{"exact_alignment":true,"heavy_doublet_mass2":"zeta*w^2","light_higgs_mass2":"2*lambda_Phi*v^2","potential":"lambda_Phi(Tr(Phi^dagger Phi)-v^2/2)^2+zeta Tr_R[(Phi^dagger Phi)(Delta Delta^dagger)]"},"majorana_activation":{"X_vev":"-(k/M_X) P_(10,3)(Delta_0 Delta_0)","effective_operator_coefficient":"-y_R k/M_X","k_nonzero_required_for_majorana_activation":true,"mass_scale_unit_CG":"M_R=y_R k w^2/M_X","zero_X_vev_stationary_when_k_nonzero":false},"parent_positive_square_witness":"V=lambda_Delta(r-w^2)^2+kappa_Delta*q+||M_X X+k P_(10,3)(Delta Delta)||^2","spectrum_statement":{"all_physical_tree_modes_positive_on_witness":true,"illustrative_parameters":"lambda_Delta=kappa_Delta=zeta=1, k=1/2, M_X=5w","illustrative_radial_m2_over_w2":["15-5sqrt(5)","15+5sqrt(5)"],"light_higgs_exact_alignment":true,"numeric_total_threshold_order_programme_derived":false,"orthogonal_bidoublet_heavy":true},"strongest_result":"a nonempty tree-level stable completion region exists with the desired orbit, a Majorana carrier induced when k is nonzero, one aligned light Higgs and no physical tachyon; the general parent vacuum and numerical threshold order remain unproved inputs"}
```

`PAYLOAD_SHA256 = 270d852a60b4abb23ce24f49ba6b105e53c8fbe2cd706cecd100227b8b28e657`  
`COMMON_ID = sc743-270d852a60b4abb23ce2`

No canon, global ledger, workplan or STATUS file is edited by this gate.
