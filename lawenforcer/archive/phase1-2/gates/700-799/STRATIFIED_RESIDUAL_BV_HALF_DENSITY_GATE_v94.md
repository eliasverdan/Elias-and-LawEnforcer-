# Gate 700: stratified residual BV half-density and scalar-weight obstruction (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-22  
**Depends on:** Gates 604, 692--695 and 699; `S11-DFTRANSPORT`,
`S13-SPHDYN`, `S14-BVMIX`, `S17-ENDQME`

## 0. Question and collision declaration

Gates 693--695 construct the compact nonzero-mode Dirac--BV functional for
the Wilson endpoint \(A_W\) and the nonflat on-shell endpoint
\(A_\sharp=A_W+\Theta_L/2\).  Gate 699 separately proves an interacting
local QME at both endpoints.  Neither result compares the finite residual
gauge sectors: their stabilizers have dimensions \(13\) and \(10\).

This gate asks the next logically prior question:

> Does the residual BV pushforward canonically turn the two endpoint
> one-loop coefficients into a numerical ratio, or is the intrinsic result
> a section of a relative density line whose scalar evaluation needs
> additional measure data?

The gate is restricted to

\[
 M_\beta=S^1_\beta\times S^3_R/T^*,\qquad
 0<\beta<\sqrt2\pi R,
\]

the Gate-604 faithful group, one Weyl \(\mathbf {16}\), periodic
gauge/ghost/\(B\) fields, antiperiodic fermions, and the Gate-694 outgoing
contour when that contour is mentioned.  It does not attempt a bath, a
real-time rate, a noncompact Fock construction or a gravity QME.

Before this registration there was no Gate 700 heading, no
`gates/700-799/` gate and no `scripts/700_*.py` certificate.  The next
gate number in `STATUS.md` was 700.

## 1. Frozen exits

- **EXIT H -- canonical scalar Haar/BV weight.**  A single residual
  pushforward derived from the programme's already committed data supplies
  compatible measures on both stabilizers and the collective orbit, fixes
  the relative density-line scale, and produces a numerical one-loop ratio.
- **EXIT L -- intrinsic line / scalar obstruction.**  The stabilizer exact
  sequence and residual BV pushforward canonically determine the relative
  half-density and full orbit-density factors, but no committed datum selects
  a nonzero section or compatible physical measure.  Probability Haar is an
  admissible declaration, not a derived continuum measure.  No numerical
  ratio or transition rate follows.
- **EXIT P -- partial line result.**  The endpoint residual lines exist, but
  the claimed stabilizer quotient, relative determinant-line factor or
  scale-rescaling theorem is not established.
- **EXIT O -- residual obstruction.**  Even an endpointwise residual BV
  pushforward or determinant/half-density line cannot be consistently
  defined on the frozen benchmark.
- **EXIT X -- certificate failure.**  A frozen dependency, algebraic,
  source, payload or propagation check fails.

The disclosed scout predicts **EXIT L**.  The certificate may select any
frozen exit.

## 2. Frozen endpoint groups

Put

\[
 \widetilde K=SU(4)\times SU(2)_L\times SU(2)_R,\qquad
 \Delta=\langle(-I_4,-I_2,-I_2)\rangle,
 \qquad K_\Delta=\widetilde K/\Delta .
\]

Let

\[
 C_4=S(U(3)\times U(1))\subset SU(4),\qquad
 T_R=\{\operatorname{diag}(e^{i\theta},e^{-i\theta})\}\subset SU(2)_R .
\]

The frozen stabilizers are

\[
 H_W={C_4\times SU(2)_L\times T_R\over\Delta},
 \qquad
 H_\sharp={C_4\times Z(SU(2)_L)\times T_R\over\Delta}.
\]

The second expression is connected after the faithful quotient.  Indeed an
element represented with \(g_L=-I_2\) is also represented with
\(g_L=I_2\) after multiplication by the generator of \(\Delta\), while the
other two factors remain in \(C_4\) and \(T_R\).  Hence

\[
 H_\sharp\simeq C_4\times T_R,
 \qquad \dim H_\sharp=9+1=10,
\]

whereas \(\dim H_W=9+3+1=13\).

Define

\[
 p:H_W\longrightarrow SO(3)_L,
 \qquad [g_4,g_L,g_R]\longmapsto\operatorname{Ad}(g_L).
\]

It is surjective and its kernel is exactly \(H_\sharp\).  Thus the central
group-theoretic datum to be certified is

\[
 \boxed{1\longrightarrow H_\sharp\longrightarrow H_W
 \overset p\longrightarrow SO(3)_L\longrightarrow1},
\]

and at Lie-algebra level

\[
 0\longrightarrow\mathfrak h_\sharp\longrightarrow\mathfrak h_W
 \longrightarrow\mathfrak{su}(2)_L\longrightarrow0.
\]

Since \(\dim K_\Delta=21\), the two gauge-orbit dimensions are \(8\) and
\(11\).

There is no projective enlargement hidden by the faithful quotient.  At
\(A_W\), a nontrivial \(\Delta\)-commutator would send the identity
\(SU(2)_L\) holonomy to \(-I_2\); at \(A_\sharp\), continuity of the
restricted \(SU(2)_L\) holonomy forces that commutator to be trivial.

## 3. Density and half-density conventions

For a finite-dimensional real vector space \(V\), write

\[
 \operatorname{Dens}(V)=|\Lambda^{\dim V}V^*|,
 \qquad
 \operatorname{Dens}^{1/2}(V)=\operatorname{Dens}(V)^{1/2}.
\]

An exact sequence \(0\to U\to V\to Q\to0\) has the canonical determinant
and density isomorphisms

\[
 \operatorname{Dens}(V)\simeq
 \operatorname{Dens}(U)\otimes\operatorname{Dens}(Q),
\]

and likewise for positive half-powers.  Applied to Section 2, the
**stabilizer half-line factor** is

\[
 \mathscr L^{1/2}_{\sharp|W}:=
 \operatorname{Dens}^{1/2}(\mathfrak h_W)\otimes
 \operatorname{Dens}^{-1/2}(\mathfrak h_\sharp)
 \simeq\operatorname{Dens}^{1/2}(\mathfrak{su}(2)_L),
\]

while the full Faddeev--Popov stabilizer/orbit factor lies in

\[
 \mathscr L_{\sharp|W}:=(\mathscr L^{1/2}_{\sharp|W})^{\otimes2}
 \simeq\operatorname{Dens}(\mathfrak{su}(2)_L).
\]

The direction is chosen for the ratio \(Z_\sharp/Z_W\): each reducible
saddle carries the factor \(1/\operatorname{Vol}H_A\), so the ratio carries
\(\operatorname{Vol}H_W/\operatorname{Vol}H_\sharp\).

For a finite-dimensional graded vector space \(V^\bullet\), write

\[
 \operatorname{Ber}(V^\bullet)=
 \bigotimes_k\operatorname{Det}(V^k)^{(-1)^k},
 \qquad
 \operatorname{Ber}^{1/2}(V^\bullet)
\]

for its graded determinant/Berezinian line and semidensity line.  Ordinary
\(\operatorname{Dens}\) will be used below only for purely even stabilizer
and orbit factors.  This distinction is load-bearing because the complete
BV residual space contains odd ghosts and shifted antifields.

## 4. Frozen residual BV statement

Let \(C_A^\bullet\) denote the compact elliptic linearized BV complex after
the nonzero acyclic complement has been separated as in Gate 695.  In the
standard graded BV semidensity convention, integration over that complement
does not generally return a number.  It returns

\[
 \Psi_A^{(1)}\in\operatorname{Ber}^{1/2}\!\bigl(H^\bullet(C_A)\bigr).
\]

More explicitly, define the retained endpoint residual base and its
shifted BV cotangent by

\[
 \mathcal B_A^{\rm res}=
 (d\tau\otimes\mathfrak h_A)_{a_\tau}
 \oplus\mathfrak h_A[1]_{c_0}
 \oplus\mathfrak h_A[-1]_{\bar c_0}
 \oplus\mathfrak h_A[0]_{B_0},
 \qquad
 \mathcal V_A^{\rm res}=T^*[-1]\mathcal B_A^{\rm res}.
\]

At linear order \(Q\bar c_0=B_0\), while \(c_0\) is stabilizer cohomology
and \(a_\tau\) is the thermal-holonomy/collective coordinate.  The
\((\bar c_0,B_0)\) pair is contractible and adds no \(\xi\)-independent
torsion.  Nonlinearly \(c_0\) supplies the Chevalley--Eilenberg action of
\(H_A\) on the holonomy coordinate.

On the relative quotient \(\mathfrak q\simeq\mathfrak{su}(2)_L\), the
fixed one-form \(d\tau\) identifies the linear pair
\(H^0_{\rm extra}=\mathfrak q\) and
\(H^1_{\rm extra}=d\tau\otimes\mathfrak q\).  Their graded determinant
degrees cancel.  The obstruction below is therefore not an uncancelled
linear analytic-torsion exponent: it is the nonlinear evaluation of the
thermal-holonomy collective coordinate, stabilizer quotient and orbit
Jacobian against an ambient field measure.

The full relative BV state therefore belongs to

\[
 \mathscr R_{\sharp|W}:=
 \operatorname{Ber}^{1/2}(\mathcal V_\sharp^{\rm res})
 \otimes
 \operatorname{Ber}^{-1/2}(\mathcal V_W^{\rm res}).
\]

After a residual polarization and the standard BV-dual pairing are chosen,
its inverse-stabilizer component is the factor
\(\mathscr L^{1/2}_{\sharp|W}\) of Section 3.  This gate does **not** identify
the entire full BV line with that factor merely by dimension counting.

Gate 695's paired nonzero-mode Berezinian, Gate 692's Dai--Freed phase and
Gate 694's chosen thimble may multiply this line element, but none
trivializes its residual factor.  This is endpointwise and algebraic.  It
does not assert that the rank-jumping residual spaces form a vector bundle
along an interpolation.  A Fredholm determinant line may exist through a
kernel jump, but a determinant line is not the same as a preferred nonzero
section or scalar normalization.

## 5. Faddeev--Popov volume factor

For a reducible critical connection, the refined formal Faddeev--Popov
factor is

\[
 {1\over\operatorname{Vol}H_A}
 \det{}'\!\left(d_A^*d_A\right),
\]

where the prime is the restriction to
\((\ker d_A)^\perp\).  Thus the primed determinant and the stabilizer volume
are distinct pieces.  Priming the \(13\) and \(10\) zero modes cannot by
itself define their relative volume.

With compatible Haar densities in the exact sequence of Section 2, Weil
integration gives

\[
 {\operatorname{Vol}H_W\over\operatorname{Vol}H_\sharp}
 =\operatorname{Vol}(SO(3)_L).
\]

The equality is a density-factorization identity, not a numerical answer
until the quotient density is chosen.

## 6. The exact scale obstruction

Choose a positive quotient Haar/stabilizer density
\(\rho_{\mathfrak q}\) on \(\mathfrak q=\mathfrak{su}(2)_L\), independently
of the still-unconstructed thermal-holonomy/collective-coordinate
pushforward.  Rescaling the quotient metric by

\[
 g_{\mathfrak q}\longmapsto\ell^2 g_{\mathfrak q},\qquad\ell>0,
\]

acts by

\[
 \mathscr L^{1/2}_{\sharp|W}\ni\Psi
 \longmapsto\ell^{3/2}\Psi,
 \qquad
 \mathscr L_{\sharp|W}\ni Z
 \longmapsto\ell^3 Z.
\]

This changes the evaluation of the untrivialized stabilizer-density factor
while the separately unconstructed collective-coordinate convention is
held fixed.  It leaves the Gate-695 paired nonzero determinants, the
\(\xi\)-cancellation, the local \(a_4F^2\) coefficient and the Dai--Freed
phase unchanged.  Consequently those results cannot select \(\ell\).  This
is an underdetermination result for the present data; it does not assert
that a future complete residual pushforward could not compensate this scale.

The standard trace convention illustrates, but does not remove, the issue.
For

\[
 T_a=-{i\over2}\sigma_a,\qquad
 \langle X,Y\rangle_0=-2\operatorname{tr}_{\mathbf2}(XY),
\]

the \(T_a\) are orthonormal, \(SU(2)\) is the round three-sphere of radius
\(2\), and

\[
 \operatorname{Vol}_0(SU(2))=16\pi^2,\qquad
 \operatorname{Vol}_0(SO(3))=8\pi^2.
\]

After \(g_{\mathfrak q}\mapsto\ell^2g_{\mathfrak q}\), the latter is
\(8\pi^2\ell^3\).  The value \(8\pi^2\) is therefore a reference
trivialization, not a prediction.

For a constant gauge parameter, an \(L^2\)-induced residual metric has the
form

\[
 \langle X,Y\rangle_{L^2}
 =c_{\rm meas}\,\beta\operatorname{Vol}(\Sigma)
   \langle X,Y\rangle_0,
 \qquad \operatorname{Vol}(\Sigma)={\pi^2R^3\over12},
\]

with a measure/action normalization \(c_{\rm meas}>0\).  Its quotient volume
therefore contains the undetermined factor

\[
 8\pi^2\left(c_{\rm meas}{\beta\pi^2R^3\over12}\right)^{3/2}.
\]

No earlier gate derives \(c_{\rm meas}\) as a residual path-integral measure
normalization.

## 7. Probability Haar is a convention, not the missing derivation

Every compact \(H_A\) has a unique bi-invariant Haar probability measure.
It canonically supplies a nonzero **group-theoretic** probability density
once the compact group is fixed.
Declaring

\[
 \operatorname{Vol}_{\rm prob}H_W=
 \operatorname{Vol}_{\rm prob}H_\sharp=1
\]

is mathematically clean and reproduces the stratum-wise convention used in
Gate 695.  Using this canonical compact-group density as the physical
BV/continuum measure is nevertheless an additional prescription.  It is not
the restriction of a Haar measure on the
infinite-dimensional smooth gauge group, which is not locally compact, and
it is not derived from the \(L^2\) Gaussian/collective-coordinate density.

Thus two admissible conventions coexist:

1. endpointwise probability Haar gives a residual ratio \(1\);
2. the reference trace-metric Haar gives \(8\pi^2\), and its rescaling gives
   \(8\pi^2\ell^3\).

Their disagreement is the certificate's explicit underdetermination
control.  Haar probability is canonical as compact-group mathematics, but
selecting it as the continuum BV/FP/thermal-holonomy measure is allowed only
with a `[DECL]` label.

## 8. Retained \(B\), gauge parameter and residual scale

With Gate 695's measure \(\mu_B\,db/\sqrt{2\pi}\), each retained residual
\(B_0\) Gaussian supplies \(\xi^{-1/2}\); the auxiliary scale \(\mu_B\)
cancels.  Hence

\[
 {Z_{B_0,\sharp}\over Z_{B_0,W}}=\xi^{(13-10)/2}=\xi^{3/2}.
\]

The endpoint compensation

\[
 \mathfrak N_{{\rm res},A}(\xi)=\xi^{h_A/2}
\]

cancels this factor exactly.  That fixes \(\xi\)-dependence; it does not
choose the remaining element of
\(\operatorname{Dens}(\mathfrak{su}(2)_L)\).

## 9. Semiclassical degree and singular-stratum warning

The finite-dimensional Morse--Bott model makes the virtual-degree issue
visible.  If a compact group \(G\) acts on an \(N\)-dimensional field space
and a critical orbit is \(G/H\) of dimension \(r\), its ordinary local
contribution has the schematic factor

\[
 {1\over\operatorname{Vol}G}
 \operatorname{Vol}(G/H)(2\pi\hbar)^{(N-r)/2}
 \det(\operatorname{Hess}_N)^{-1/2}
 = { (2\pi\hbar)^{(N-\dim G+\dim H)/2}
 \over\operatorname{Vol}H}
 \det(\operatorname{Hess}_N)^{-1/2}.
\]

Therefore, before residual completion, the oriented ratio
\(Z_\sharp/Z_W\) has relative semiclassical degree

\[
 (h_\sharp-h_W)/2=-3/2.
\]

This is the same three-direction mismatch seen by the density line.  It must
not be replaced by a bare numerical power without a common residual measure
and renormalization convention.  Moreover the Yang--Mills quotient is
stratified at reducible connections; this finite model is a diagnostic, not
a proof that ordinary smooth Morse--Bott stationary phase applies globally.

## 10. What the line result can and cannot multiply

Under all Gate-694/695 declarations, write

\[
 \mathcal Z^{\rm nz}_{\sharp|W}
\]

for the already constructed primed nonzero-mode determinant, the outgoing
negative-mode factor, the matched \(B\) normalization and the fermionic
Dai--Freed phase \(+1\).  Gate 700 may form the intrinsic line-valued object

\[
 \boxed{\mathcal Z^{\rm line}_{\sharp|W}
 \in\mathscr R_{\sharp|W}},
\]

whose inverse-stabilizer/orbit component has full density factor
\(\operatorname{Dens}(\mathfrak{su}(2)_L)\).  A scalar value requires a
chosen residual polarization, a compatible collective-coordinate density
and a trivialization/evaluation of this factor.

Even after those choices, a thermal or tunnelling **rate** does not follow.
The outgoing thimble is declared contour/Stokes data; no bath, damping or
recrossing coefficient is derived; and Gate 694's one chiral zero mode makes
the massless vacuum-to-vacuum instanton determinant vanish without a
fermion insertion.

The endpoint QME of Gate 699 is compatible with this conclusion.  A local
QME controls compact-support gauge consistency; it does not normalize a
global residual orbit integral.

## 11. Frozen source map

1. **Cattaneo--Mnev--Reshetikhin, arXiv:1507.01221.**  The introduction
   states that closed-manifold partition functions are half-densities on
   residual fields and become numbers only when residual fields reduce to a
   point.  Section 2.2.2, Theorem 2.9, gives BV pushforward on
   half-densities.  Section 2.2.5, equation (2.21), identifies the density
   line of an elliptic complex through \(\operatorname{Det}H^\bullet\).
   Appendix F places the one-loop state in the half-density space of
   residual fields and explains why a cohomology jump obstructs a single
   minimal residual bundle.
2. **Schwarz, arXiv:hep-th/9210115.**  Equations (7)--(11) give the
   determinant-line exact-sequence and torsion maps; a canonical scalar is
   obtained only in the acyclic case.
3. **Adams, arXiv:hep-th/9704159.**  Equations (2), (13) and (15) show that
   quantization around a reducible connection uses a primed ghost
   determinant and the separate factor
   \(\operatorname{Vol}(H_A)^{-1}\); the construction depends on the
   spacetime and invariant Lie-algebra inner products.  Adams assumes the
   critical connection is isolated modulo gauge; it is cited here only for
   the separate Faddeev--Popov factor, not as a construction of this gate's
   thermal residual pushforward.
4. **Gate 604.**  Supplies \(K_\Delta\), the Wilson representative and the
   trace convention, but no residual gauge-orbit measure.
5. **Gates 693--695.**  Supply the on-shell sphaleron, the compact
   determinant/thimble arithmetic and the paired retained-\(B\) theorem.
   Gate 695 expressly withholds a cross-stratum residual density.
6. **Gate 699.**  Supplies endpoint local QME algebras but expressly
   withholds a residual orbit measure and endpoint-to-endpoint amplitude.

These references support the line-level result.  They do not derive a
continuum residual Haar normalization, a slice-independent singular
stationary-phase pushforward or an irreversible rate.

## 12. Frozen certificate obligations

The certificate must:

1. pin Gates 604, 692, 694, 695 and 699 and their scripts;
2. require exactly one Gate 700 heading and one `700_*.py` script;
3. reconstruct \(\dim C_4=9\), \(h_W=13\), \(h_\sharp=10\) and orbit
   dimensions \(8,11\);
4. verify computationally that the quaternion adjoint map is unchanged by
   the diagonal centre and has kernel \(\{\pm1\}\), and source the standard
   surjectivity \(SU(2)\to SO(3)\);
5. verify the exact-sequence determinant/density dimension identity;
6. derive the stabilizer half-density and full-density scaling exponents
   \(3/2,3\), without treating them as an uncancelled full-BV torsion exponent;
7. derive the reference volumes \(16\pi^2,8\pi^2\) from the chosen trace
   metric and verify the \(\ell^3\) rescaling;
8. distinguish probability Haar from the metric-induced measure with a
   non-equal numerical control;
9. reconstruct the named graded residual BRST complex, its shifted BV-dual
   action, Gate 695's \(\xi^{3/2}\) residual-\(B\) factor and its exact
   compensation;
10. reconstruct the Morse--Bott relative \(\hbar\) degree \(-3/2\) for
    \(Z_\sharp/Z_W\);
11. certify that the local \(a_4\), Dai--Freed phase and endpoint QME do not
    supply a residual density scale;
12. keep absolute Lorentzian trace, full BVOPEN, noncompact Fock line,
    scalar ratio, bath and rate false on EXIT L;
13. derive the exit from primitive evidence and exercise every exit with
    coherent synthetic states;
14. separate computed/static checks from sourced/written assertions;
15. use exactly one canonical JSON payload with duplicate-key rejection,
    dependency/payload/exit mutation controls and exact recorded hashes.

Assigned zeros, hard-coded theorem booleans and hard-coded expected exits do
not count as computed evidence.

## 13. Frozen payload schema and propagation

The canonical payload must record at least

```text
gate, exit, exact_sequence, stabilizers, orbit_dimensions,
relative_half_density_factor, relative_fp_density_line, full_residual_BV_line,
canonical_line, canonical_Haar_probability_section,
canonical_physical_BV_section, canonical_scalar_ratio,
probability_Haar_available, probability_Haar_is_physical_derivation,
reference_SO3_volume, stabilizer_half_density_rescaling,
quotient_density_rescaling,
relative_hbar_degree, retained_B_xi_cancelled, endpoint_qme,
dai_freed_phase, outgoing_thimble, cross_stratum_transport,
absolute_trace, noncompact_fock_line, bath_or_rate,
S3_LOR_closed, S5_BVOPEN_closed, new_row
```

On EXIT L, propagate one restricted row `S18-RESLINE [COND]`: the graded
residual Berezinian semidensity line and its ordinary stabilizer-density
subfactor are exact, while a canonical physical scalar weight and rate are
not.  Keep `S3-LOR` and the full `S5-BVOPEN`
verbatim open.  A later declaration of probability Haar may evaluate the
line but may not be relabeled as a derived measure.

## 14. Acceptance criterion

EXIT H requires an actual derived, slice-compatible residual measure from
the already committed continuum theory.  EXIT L requires the exact group
sequence, graded BV Berezinian-line theorem and an independently unpinned
quotient-density family that preserves all upstream scalar results while
changing the stabilizer-factor evaluation.  This does not prejudge possible
compensation in a future complete pushforward.  The existence of normalized
Haar probability alone does not earn H because its identification with the
physical BV/continuum measure is not derived.

## 15. Registration hash record

The prefix through this section is frozen before Script 700 is written.  Its
SHA-256 is recorded by the certificate.

## 16. Evaluation record

### 16.1 Exact group and residual-complex evaluation

**[GROUP EXACT]**  The Gate-604 Wilson element has full
\(SU(2)_L\) centralizer, whereas the curvature of
\(A_\sharp=A_W+\Theta_L/2\) spans \(\mathfrak{su}(2)_L\) and leaves only
its centre.  In the faithful quotient the finite centre is load-bearing:

\[
 H_W={C_4\times SU(2)_L\times T_R\over\Delta},\qquad
 H_\sharp={C_4\times Z(SU(2)_L)\times T_R\over\Delta}
 \simeq C_4\times T_R .
\]

The map \([g_4,g_L,g_R]\mapsto\operatorname{Ad}(g_L)\) is onto and its
kernel is exactly \(H_\sharp\).  Therefore the evaluated exact sequence is

\[
 1\to H_\sharp\to H_W\to SO(3)_L\to1.
\]

The fibre is \(SO(3)_L\), not \(SU(2)_L\).  The dimensions and orbit
dimensions are

\[
 (h_W,h_\sharp)=(13,10),\qquad
 (\dim\mathcal O_W,\dim\mathcal O_\sharp)=(8,11).
\]

The finite residual differential has
\(Q\bar c_0=B_0\), with the nonminimal pair contractible and
\((c_0,a_\tau)\) surviving per stabilizer generator.  On the extra
\(\mathfrak q=\mathfrak h_W/\mathfrak h_\sharp\) sector,
\(X\mapsto d\tau\otimes X\) pairs the linear \(H^0\) and \(H^1\)
determinant degrees.  This cancellation does not integrate thermal
holonomy modulo conjugation and does not supply its orbit Jacobian.

### 16.2 Primary-source and determinant-line adjudication

**[SOURCE CMR-HALF]**  Cattaneo--Mnev--Reshetikhin
(arXiv:1507.01221) formulate the fibre BV integral as a pushforward of
half-densities in Theorem 2.9.  Their equation (2.21) expresses the density
of an elliptic complex through its cohomology determinant line.  Their
closed-manifold partition function remains a half-density on residual
fields and becomes a number only when the residual space is a point or an
additional residual integration is supplied.  Appendix F places the
one-loop state in the residual half-density space and notes the obstruction
to a single minimal residual bundle when cohomology jumps.

Schwarz's determinant-line exact-sequence and torsion construction
(arXiv:hep-th/9210115, equations (7)--(11)) gives the same algebraic
conclusion: the exact complex has a canonical determinant-line map to
cohomology, while an intrinsic scalar is the acyclic special case.

**[SOURCE ADAMS-FP]**  Adams (arXiv:hep-th/9704159) derives the refined
Faddeev--Popov factor around a reducible connection as a primed determinant
on \((\ker d_A)^\perp\) times the inverse stabilizer volume.  Equations
(2), (13) and (15) keep these as separate factors and use the chosen
spacetime and invariant Lie-algebra inner products.  His isolated-modulo-
gauge hypothesis means that this citation supports the separate FP factor,
not a complete pushforward of the thermal \(a_\tau\) residual modes here.

The exact sequence of Section 16.1 gives the canonical stabilizer factors

\[
 \operatorname{Dens}^{1/2}(\mathfrak h_W)
 \operatorname{Dens}^{-1/2}(\mathfrak h_\sharp)
 \simeq\operatorname{Dens}^{1/2}(\mathfrak{su}(2)_L),
\]

and its square
\(\operatorname{Dens}(\mathfrak{su}(2)_L)\) for the full inverse-stabilizer
volume in \(Z_\sharp/Z_W\).

**[FULL-LINE FIREWALL]**  With
\(\mathcal V_A^{\rm res}=T^*[-1]\mathcal B_A^{\rm res}\), the full residual
BV state is an element of the graded Berezinian semidensity line
\[
 \mathscr R_{\sharp|W}=
 \operatorname{Ber}^{1/2}(\mathcal V_\sharp^{\rm res})
 \otimes
 \operatorname{Ber}^{-1/2}(\mathcal V_W^{\rm res}).
\]
Ordinary \(\operatorname{Dens}^{1/2}(\mathfrak q)\) is only its purely even
stabilizer subfactor; it is not identified with the full line.
Obtaining a scalar still requires a residual polarization, the
thermal-holonomy/collective-coordinate measure, its BV-dual pairing and an
equivariant pushforward.  Kernel-dimension bookkeeping by itself does not
construct those data.

### 16.3 Scale, Haar and retained-\(B\) evaluation

**[SCALE NO-GO]**  If the independently unpinned quotient Haar/stabilizer
density is rescaled through
\(g_{\mathfrak q}\mapsto\ell^2g_{\mathfrak q}\), its half-density factor
scales as ell^(3/2) and its full density as ell^3.  The reference metric
\(-2\operatorname{tr}_{\mathbf2}\) gives
\(\operatorname{Vol}(SO(3))=8\pi^2\), written as 8 pi^2 in the certificate.
The equally admissible scaled result is \(8\pi^2\ell^3\).

This family changes the stabilizer-density evaluation while a separately
declared collective-coordinate convention is held fixed.  It changes no
primed eigenvalue and no nonzero-mode determinant, and leaves the local
\(a_4\) coefficient, paired \(\xi\)-cancellation and fermionic phase
unchanged.  Hence the committed data cannot select \(\ell\).  Because no
complete residual pushforward has been constructed, this is not a theorem
that a future compatible collective-coordinate measure cannot compensate
the rescaling.

**[HAAR FIREWALL]**  Every finite compact stabilizer has a unique
normalized Haar probability measure, hence a canonical group-theoretic
nonzero probability density.  Setting both endpoint volumes to one is a
valid convention.  Identifying that density with the physical BV/continuum
measure is not derived from the continuum
\(L^2\) field measure, the exponential/orbit Jacobian or a Haar measure on
the non-locally-compact smooth gauge group.  Probability Haar gives one;
the trace-metric density gives \(8\pi^2\), and rescaling gives a continuum
of further values.  The existence of the probability measure therefore
does not close the physical normalization problem.

**[RETAINED-B FIREWALL]**  The residual \(B_0\) Gaussians give the naive
ratio xi^(3/2).  Gate 695's endpoint compensators contribute
\(\xi^{-3/2}\), so the complete residual convention cancels \(\xi\) and
\(\mu_B\) exactly.  This compensation does not fix the remaining
\(\operatorname{Dens}(\mathfrak{su}(2)_L)\) evaluation.

### 16.4 Semiclassical, QME and dynamics firewalls

**[MORSE FIREWALL]**  The finite Morse--Bott stencil gives
\[
 {h_\sharp-h_W\over2}=-3/2
\]
as the relative semiclassical degree for \(Z_\sharp/Z_W\).  The result
diagnoses the same three changing directions as the density factor.  Since
the Yang--Mills quotient is stratified at these reducible points, it is a
diagnostic virtual-degree statement, not a bare numerical determinant
ratio or a claim that smooth Morse--Bott stationary phase applies across
the singular stratum.

**[ONE-LOOP REUSE]**  Gate 700 preserves the already proved compact
nonzero-mode data: the integrated relative local coefficient is
3 beta/(64 R), the Dai--Freed phase +1 is the separately normalized
fermionic factor, and the outgoing negative-mode contour remains the
Gate-694 declaration.  None is a residual orbit density.

**[QME FIREWALL]**  Gate 699 proves q_W^2=q_sharp^2=0 for the two
compact-support local quantum BV algebras.  That compact-support theorem
does not normalize the global stabilizer or thermal-holonomy integral and
does not supply endpoint-to-endpoint transport.

**[RATE FIREWALL]**  There is no bath, damping law or recrossing
coefficient in the benchmark.  The outgoing thimble is chosen rather than
dynamically selected.  Moreover the one chiral zero mode makes the
massless vacuum instanton determinant vanish without a fermion insertion.
Consequently neither a thermal rate nor a vacuum tunnelling rate is
derived.

**[SCOPE FIREWALL]**  This is a compact thermal benchmark on a fixed metric.
It is a one-loop residual-line theorem, not a noncompact Fock determinant
line, a global in/out construction or a coupled gravity theorem.

**[OPEN-ROW FIREWALL]**  S3-LOR remains OPEN and full S5-BVOPEN remains OPEN.
Gate 700 adds only the restricted row S18-RESLINE.

### 16.5 Verdict

The exact group sequence and graded Berezinian/density functors earn the
line-level theorem.  The explicit \(\ell\)-family changes the unpinned
stabilizer-density evaluation while preserving every upstream determinant,
phase, heat coefficient and local QME.  No already committed datum identifies
one such evaluation with the physical collective-coordinate/BV measure.

\[
 \boxed{\text{EXIT L -- INTRINSIC RESIDUAL LINE /
 CANONICAL-SCALAR OBSTRUCTION}}
\]

The strongest intrinsic output is the full residual graded BV Berezinian
semidensity line \(\mathscr R_{\sharp|W}\), with the exact purely even
inverse-stabilizer component
\[
 \operatorname{Dens}(\mathfrak{su}(2)_L)
\]
in the full Faddeev--Popov ratio.  Haar probability canonically trivializes
this compact-group factor as group theory, but a physical number may be
reported only after a new [DECL] identifies compatible Haar/\(L^2\), holonomy
and collective-coordinate BV measures.  Such a declaration would still not
produce a physical irreversible rate.

### 16.6 Canonical payload

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolute_trace":false,"bath_or_rate":false,"canonical_Haar_probability_section":true,"canonical_line":true,"canonical_physical_BV_section":false,"canonical_scalar_ratio":false,"cross_stratum_transport":false,"dai_freed_phase":"+1 in N0; separate fermionic factor","endpoint_qme":{"A_W":true,"A_sharp":true},"exact_sequence":"1->H_sharp->H_W->SO(3)_L->1","exit":"L","full_residual_BV_line":"Ber^(1/2)(V_sharp^res) tensor Ber^(-1/2)(V_W^res)","gate":700,"new_row":"S18-RESLINE","noncompact_fock_line":false,"orbit_dimensions":{"A_W":8,"A_sharp":11},"outgoing_thimble":"Gate 694 declaration; not selected here","probability_Haar_available":true,"probability_Haar_group_ratio":"1","probability_Haar_is_physical_derivation":false,"quotient_density_rescaling":"rho_q -> ell^3 rho_q","reference_SO3_volume":"8*pi^2 for -2 tr_2 metric","relative_fp_density_line":"Dens(su(2)_L)","relative_half_density_factor":"Dens^(1/2)(su(2)_L)","relative_hbar_degree":"-3/2 for Z_sharp/Z_W","retained_B_xi_cancelled":true,"stabilizer_half_density_rescaling":"ell^(3/2)","stabilizers":{"A_W":13,"A_sharp":10}}
```

### 16.7 Interpretation

Gate 700 converts the old phrase “the residual normalization is declared”
into a precise theorem.  The missing object is the measure on the
three-dimensional \(SO(3)_L\) stabilizer/orbit quotient, together with the
full residual BV polarization and collective-coordinate pushforward.
Probability Haar is the canonical compact-group probability evaluation;
trace-metric Haar and its scaled versions are other legitimate evaluations.
The extra datum is the identification of any one of them with the physical
continuum BV/FP/thermal-holonomy measure.

The next positive milestone is therefore not another determinant
calculation.  It is an equivariant, stratified residual BV pushforward that
derives the \(L^2\)-to-Haar/orbit Jacobian and proves slice/path independence.
Only after that could one ask a separate real-time open-system gate for a
damping/recrossing prefactor and an irreversible rate.

### 16.8 Certificate record

- active corrected registration-prefix SHA-256:
  `2238d60d38ab470d1791b57008f2d7695c0e54d36c7461617e667760187bb227`;
- evaluation-proof SHA-256:
  `1f7df8513a9e9e8613608543df4590d309c1589f1874c442d97075b6d1871e17`;
- script SHA-256:
  `b1be214552cb718fd20252a5bc0ef83d7dc1cd1244c45d4fe147afaaf517e533`;
- payload SHA-256:
  `4918827a808cf07f303e90e61452a7a7f2f0c87b4518feff8cdee5dea6d97483`;
- common semantic ID: `sc700-4918827a808cf07f303e`;
- certificate totals: **24/24 computed/static + 13/13 sourced/written**;
- final registered verdict:
  **EXIT L -- INTRINSIC RESIDUAL LINE / CANONICAL-SCALAR OBSTRUCTION**.

The initial registration draft was hashed before the bootstrap certificate.
The source audits corrected the Gate-695 Haar attribution, added the linear
(H^0/H^1) cancellation and isolated-modulo-gauge caveat, replaced the full
ghost-containing density by its graded Berezinian semidensity, separated the
canonical compact-group Haar section from its unproved physical BV
identification, and narrowed the scale claim to the unpinned stabilizer
subfactor.  The corrected prefix was re-frozen at the active hash above
before this final run.  None of those corrections changed the frozen exit
ladder or target question.
