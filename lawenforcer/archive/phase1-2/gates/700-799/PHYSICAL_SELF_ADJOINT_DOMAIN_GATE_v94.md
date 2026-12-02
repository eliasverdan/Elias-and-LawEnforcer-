# Gate 752: physical self-adjoint defect/factorized-domain derivation audit (v94)

**Date:** 2026-08-28  
**Certificate:** `scripts/752_physical_self_adjoint_domain.py`  
**Workplan:** `workplans/DOMAIN_ACTIVATION_LOCALITY_RG_GATES752_755_WORKPLAN.md`  
**Dependency:** Gate 751, `sc751-747e8379d52ff78b89c9`  
**Status:** **EXIT O / 752-DOMAIN-NODERIVE -- THE CURRENT METRIC BUNDLE DOES NOT PRODUCE A PHYSICAL FIXED DEFECT OR FACTORIZED LOW CYCLE; A SUPPLIED UNITARY ORBIFOLD DOES HAVE A CANONICAL NO-FIT SELF-ADJOINT PARITY DOMAIN**

## 1. Executive result

Four independent routes to a derived physical domain fail:

1. the trace coordinate is fibre-internal, not a fifth base coordinate;
2. its Morse action has no reflection isometry and cannot generate an orbifold fixed
   point;
3. the DeWitt-cone degeneracy locus is at infinite fibre distance and its conic operator
   is essentially self-adjoint, leaving no boundary-extension datum; and
4. the existing exact factorization is a tensor product with multiplicative heat trace,
   not a sequestering direct sum.

There is nevertheless a clean conditional lemma.  If a genuine physical circle quotient
and its unitary lifts are supplied, restricting the self-adjoint cover-circle operator to
the equivariant subspace gives a canonical Dirichlet/Neumann parity domain.  It has no
continuous Robin angle or coefficient.  Thus self-adjointness need not introduce a fit;
what remains underived is the physical topology, particle-bundle lift, low custodial
`Spin(5)` carrier, interval length and defect field.

## 2. Why the current trace data are not a physical fifth dimension

The foundation contract keeps the metric bundle over a four-dimensional base and records
the physical reduction, global group, bundle, connection, Hilbert majorant and operator
domain as additional or conditional data.  The monolith likewise says that the trace and
traceless directions are internal directions of the symmetric-tensor fibre, that the
`5+9` bookkeeping is not a physical five-dimensional base construction, and that the
trace `S1/Z2` reading is a **structural conjecture**.

These statements already exclude a derived physical fifth-dimensional domain.  The next
three checks close the most plausible reinterpretations.

## 3. Morse-reflection no-go

The trace potential is

\[
 V(u)=Ae^{pu}-qu,\qquad A,p,q>0,qquad p=9,\ q=15.
\]

Every isometry of the one-dimensional flat kinetic line with a fixed point is a reflection
`r_c(u)=2c-u`.  Reflection invariance would make every odd derivative of `V` vanish at
`c`.  Instead

\[
 V'''(u)=Ap^3e^{pu}>0
\]

at every finite point.  At the unique minimum, `Ape^(pu0)=q`, so

\[
 \boxed{V'''(u_0)=p^2q=1215\ne0.}
\]

The Witten potential is asymmetric as well:

\[
 U(u)=(V')^2-V''
 =A^2p^2e^{2pu}-Ap(2q+p)e^{pu}+q^2.
\]

For finite `c`, `U(c+s)` diverges while `U(c-s)` tends to `q^2=225`.  Morse
localization supplies a noncompact confining well with a preferred minimum, not a `Z2`
quotient or endpoints.  The trace-reversal map is an algebraic tangent-fibre involution;
it is not a symmetry of this asymmetric action.

## 4. DeWitt-cone and auxiliary-wall no-go

The metric-degeneracy locus is at infinite DeWitt geodesic distance, so it is not a finite
physical wall on which fibre APS data can be placed.  The conic-domain calculation at the
GR point gives

\[
 b^2=\frac12,qquad (c/2)^2=\frac1{16},qquad
 \frac{b^2}{(c/2)^2}=8>1.
\]

The spectral-Witt gap makes the conic operator essentially self-adjoint.  Its minimal
operator has a unique closure, not a family of extensions that could encode a physical
Majorana boundary.  This use of the spectral-Witt criterion is consistent with
[Hartmann--Lesch--Vertman](https://arxiv.org/abs/1709.01636).

The collapsed partial-`E6` wall does carry a canonical auxiliary index domain, but the
existing gates find no canonical physical particle-bundle/connection lift to it and leave
the physical wall wavefunctions and antilinear Majorana pairing underived.  It is an
index-calculation boundary, not a derived UV particle defect.

## 5. Tensor factorization is not sequestering

At the current vacuum,

\[
 D_Y^2=D_X^2\otimes1+1\otimes D_F^2,
 \qquad
 \operatorname{Tr}e^{-tD_Y^2}
 =\operatorname{Tr}e^{-tD_X^2}\operatorname{Tr}e^{-tD_F^2}.
\]

This is a tensor-product factorization with multiplying heat traces, not the additive
trace of a disjoint/direct-sum operator `D_UV direct-sum D_IR`.  A strict direct sum would
remove cross-local counterterms, but also removes the Dirac/Majorana communication the
phenomenology needs.  Any off-diagonal operator restoring that communication breaks
strict factorization and must re-enter the mixed scalar and RG ledgers.

No hidden low custodial carrier repairs this.  The current branching contains no
colourless `(1,4)`, the centralizer of `so(6)` is `so(4)` of dimension six rather than
`so(5)` of dimension ten, and `b1(S3/T*)=0` supplies no continuous harmonic Wilson
modulus.  Gate 749's `Spin(5)` is therefore a genuine enlargement.

## 6. Conditional no-fit self-adjoint parity domain

Let `E -> X x S1` be a Hermitian physical bulk bundle and let `P0,PL` be **specified**
unitary involutions lifting the two reflections, with translation `U=PL P0`.  Restrict a
self-adjoint cover-circle operator to its closed equivariant subspace.

For a Laplace-type field define

\[
 \Pi_f^\pm=\frac{1\pm P_f}{2},\qquad f=0,L,
\]

and

\[
 \operatorname{Dom}L_P=
 \{\phi\in H^2([0,L],E):
 \Pi_f^-\phi(f)=0,\ \Pi_f^+\nabla_n\phi(f)=0\}.
\]

The Green form

\[
 \langle\phi,\nabla_n\psi\rangle-
 \langle\nabla_n\phi,\psi\rangle
\]

vanishes because boundary values lie in the `+` eigenspace while normal derivatives lie
in the orthogonal `-` eigenspace.  The conditions are maximal and give the full number of
boundary data, hence the realization is self-adjoint.  No Robin coefficient or boundary
angle occurs.

Gauge covariance assigns `A_mu`, ghosts and gauge parameters the `P` parity and `A5` the
opposite parity.  For fermions, one may descend the self-adjoint twisted circle Dirac
operator, or equivalently use a local involution `B=B*=B^-1` with `{B,c(n)}=0`; this
selects a maximal isotropic boundary space.  The variational interval construction and
the wider self-adjoint families that would otherwise be allowed are discussed by
[Csaki et al.](https://arxiv.org/abs/hep-ph/0310355).  The quotient lift—not
self-adjointness alone—selects the pure parity domain.

A `Delta` field can then be genuinely four-dimensional on the UV fixed locus and have no
fifth-dimensional tower.  Its existence, representation, normalization, couplings and
activation remain completion data.

The conditional high trace radius

\[
 R_{\rm UV}=\frac1{2\sqrt{189}\,\Lambda}
\]

avoids an additional UV-radius fit only after accepting the trace-parity conjecture.  It
cannot also provide Gate 750's separately required low Higgs interval.

## 7. Decision

The exact result is

\[
 \boxed{\text{EXIT O / 752-DOMAIN-NODERIVE}.}
\]

A supplied quotient has a parameter-free canonical parity domain, but v94 derives
neither that physical quotient nor the low `Spin(5)` cycle or a sequestering direct sum.
The Morse minimum, DeWitt cone and auxiliary cap wall cannot be relabelled as the desired
defect.  No topology, boundary parameter, radius, activation coefficient or portal was
fitted.

## Machine-readable payload

~~~json
{"conditional_domain":{"continuous_Robin_or_extension_parameter":false,"fermion_domain_requires_equivariant_lift_or_B_anticommuting_with_normal_clifford":true,"green_form_zero":true,"parity_projectors_exact":true,"self_adjoint":true},"decision":{"exit":"O","failure_mode":"752-DOMAIN-NODERIVE","next":"derive a physical quotient/bundle lift or a genuinely separate low cycle rather than reinterpreting fibre data","status":"conditional no-fit parity domain; physical defect/factorized cycle not derived"},"dependency":{"gate751_common_id":"sc751-747e8379d52ff78b89c9"},"geometry":{"auxiliary_cap_wall_is_physical_particle_wall":false,"dewitt_degeneracy_is_finite_boundary":false,"low_spin5_carrier_derived":false,"morse_action_reflection_symmetric":false,"physical_quotient_derived":false,"trace_is_physical_fifth_base_coordinate":false,"uv_ir_direct_sum_derived":false},"obstructions":{"colorless_1_4_multiplicity":0,"cone_spectral_witt_squared_ratio":8,"current_factorization":"tensor product with multiplicative heat trace","morse_third_derivative_at_minimum":1215,"real_b1_binary_tetrahedral_quotient":0,"witten_left_asymptote":225},"scope":{"boundary_parameter_fit_performed":false,"majorana_activation_derived":false,"radius_fit_performed":false,"strict_factorization_survives_offdiagonal_communication":false}}
~~~

**VERDICT: EXIT O / 752-DOMAIN-NODERIVE.**
