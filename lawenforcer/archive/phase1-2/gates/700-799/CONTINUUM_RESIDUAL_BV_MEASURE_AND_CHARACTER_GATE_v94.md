# Gate 705: continuum residual BV measure and character-scheme classification (v94)

## 0. Question and status before this gate

Gates 700--704 leave one sharply isolated normalization problem.  Gate 700
proved that the Wilson-to-sphaleron one-loop object is naturally a relative
residual BV semidensity with a purely even factor

\[
 \operatorname{Dens}(\mathfrak q),\qquad
 \mathfrak q=\mathfrak h_W/\mathfrak h_\sharp
 \simeq\mathfrak{su}(2)_L.
\]

Gate 701 evaluated a complete finite homogeneous action groupoid.  Gate 702
proved the endpoint quadratic jump-block factorization.  Gates 703--704 then
constructed the compact faithful Polyakov integrals in endpoint probability
Haar and the declared Dai--Freed scheme \(\mathfrak N_0\).  They did not prove
that those compact measures are induced by one common continuum
\(L^2\)/BV/coarea pushforward across the stabilizer jump.

This gate asks:

> Does the continuum \(L^2\) pairing canonically induce the same Haar/orbit
> density in the inverse-stabilizer factor and the Polyakov integral, and does
> four-dimensional locality remove every residual character ambiguity?

The disclosed audit predicts **EXIT N**: compact common-density Haar scales
cancel exactly, and the ordinary character lattice can be classified, but no
committed datum constructs a flat continuum Radon measure or fixes the
positive comparison map between the finite homogeneous density and the full
residual BV line.

## 1. Frozen scope

The only possible scalar in this gate is the relative compact Euclidean
one-loop scalar for the fixed thermal pair \((A_W,A_\sharp)\).  The theorem
may use perturbative BV pushforwards, determinant lines, finite-dimensional
residual densities and compact Haar integration.  It may not postulate a
translation-invariant measure on the full connection space or a Haar measure
on the smooth gauge group.

The endpoint integrals exist for every \(\beta/R>0\).  Any multiplication by
the Gate-694 outgoing half-thimble remains confined to

\[
 0<\beta/R<\sqrt2\,\pi.
\]

No absolute Lorentzian trace, noncompact Fock determinant, interacting global
QME, bath, damping, recrossing law or irreversible rate is in scope.

## 2. Frozen group and density geometry

Retain the exact sequence

\[
 1\longrightarrow H_\sharp\longrightarrow H_W
 \longrightarrow Q\longrightarrow1,
 \qquad Q=SO(3)_L,
\]

with

\[
 \dim H_W=13,\qquad \dim H_\sharp=10,
 \qquad \dim Q=3.
\]

The orbit dimensions in \(K_\Delta\) are \(8\) and \(11\).  Compatible
positive Haar densities obey Weil factorization.  Write

\[
 d\nu_A=\kappa_A\,d\mu_A^{\rm prob},\qquad
 d\nu_Q=\kappa_Q\,d\mu_Q^{\rm prob}.
\]

Then

\[
 \boxed{\kappa_W=\kappa_\sharp\kappa_Q.}
\]

For a class function \(F_A\), the compact Gauss projector is

\[
 P_A(F_A)={1\over\operatorname{Vol}_{\nu_A}H_A}
 \int_{H_A}F_A\,d\nu_A
 =\int_{H_A}F_A\,d\mu_A^{\rm prob}.
\]

Thus a *common* Haar-density rescaling cancels internally.  In unnormalized
notation, with \(N_A=\int F_A d\nu_A\),

\[
 {\operatorname{Vol}H_W\over\operatorname{Vol}H_\sharp}
 {N_\sharp\over N_W}
 ={I_\sharp^{\rm prob}\over I_W^{\rm prob}}.
\]

This identity is conditional on using the same densities in both factors.  It
does not itself prove that the continuum BV inverse-volume and Polyakov
pushforwards use that common density.

## 3. Frozen \(L^2\) metrics and the beta Jacobian

Let

\[
 V_\Sigma=\operatorname{Vol}(S^3/T^*)={\pi^2R^3\over12},
 \qquad \langle X,Y\rangle_0=-2\operatorname{tr}_{\mathbf2}(XY).
\]

For constant gauge parameters the general action/measure-weighted metric is

\[
 g_{\rm gh}(X,Y)=c_0\,\beta V_\Sigma\langle X,Y\rangle_0.
\]

For a temporal zero mode write the dimensionless holonomy coordinate as
\(\theta=\beta a_{\tau,0}\).  Its field-space metric is

\[
 g_\theta(\delta\theta,\delta\theta')
 =c_1{V_\Sigma\over\beta}
 \langle\delta\theta,\delta\theta'\rangle_0.
\]

Consequently, on the three changing directions,

\[
 \boxed{{\operatorname{Dens}(g_\theta)\over
 \operatorname{Dens}(g_{\rm gh})}
 =\left({c_1\over c_0}\right)^{3/2}\beta^{-3}.}
\]

The change \(a_{\tau,0}\mapsto\theta\) and the nonzero one-dimensional
FP/BV torsion must supply the matching beta powers in a complete theorem.
Assigned equality of the two densities is forbidden.

For the reference trace metric,

\[
 \operatorname{Vol}_0(SU(2))=16\pi^2,\qquad
 \operatorname{Vol}_0(SO(3))=8\pi^2.
\]

Under \(g_{\mathfrak q}\mapsto\ell^2g_{\mathfrak q}\), the relative
half-density scales as \(\ell^{3/2}\) and the full density as \(\ell^3\).

## 4. Exact no-flat-measure theorem and Sobolev scope

An infinite-dimensional separable Hilbert space admits no nonzero locally
finite translation-invariant Borel measure.  Suppose such a measure existed.
Local finiteness supplies a neighborhood \(U\) of zero with finite measure;
choose \(B(0,R)\subset U\).  Separability and nontriviality imply that every
prescribed sufficiently small radius has a translate-ball of positive
measure: otherwise a countable cover by such balls makes the whole space
null.  For an orthonormal sequence \((e_n)\), the balls

\[
 B((R/2)e_n,R/8)
\]

are pairwise disjoint and all lie in \(B(0,R)\).  Translation invariance gives
them the same positive measure, contradicting finiteness of \(\mu(U)\).  If
the small-ball measure is zero instead, separability again makes the entire
space null.  Hence no nonzero measure exists.  The proof uses a finite-measure
neighborhood; it does not make the false assertion that every bounded subset
of an infinite-dimensional space has finite measure.

Trace-class covariance operators do define Radon Gaussians on a Hilbert
space, and abstract Wiener measures exist after an additional weaker Banach
completion is chosen.  Neither is selected by the bare \(L^2\) metric.  For
an elliptic kinetic operator \(K\) of order two in four dimensions, Weyl
asymptotics gives \(\lambda_n(K)\asymp n^{1/2}\), so
\(\sum_n\lambda_n(K)^{-1}\) diverges and \(K^{-1}\) is not trace class on
the \(L^2\) completion.  Uniform rescalings of an infinite-rank Gaussian
covariance are mutually singular unless the rescaling is one.  Thus a
Gaussian regulator and its normalization are extra data, not an \(L^2\)
volume form.

For local analysis one may complete connections in \(H^s\), \(s>2\), and
gauge transformations in \(H^{s+1}\).  The Coulomb condition
\(d_A^*a=0\) gives a local slice at a fixed orbit representative; the slice
itself meets the neighboring orbit types that exhibit the stratification.  The stabilizer is
finite-dimensional and \(d_A^*d_A\) is elliptic on its orthogonal complement.
The reducible orbit types form a stratification.  There is no single global
Coulomb slice or one residual-kernel vector bundle through the
\(13\to10\) jump.  Bismut--Freed finite-dimensional transversals still patch
the Fredholm determinant line across kernel jumps, but they do not provide a
positive residual density, a preferred determinant-line section or a global
homogeneous/nonhomogeneous BV factorization.  These are exactly the missing
data, not defects of the endpoint Fredholm operators.

These facts do not obstruct perturbative relative BV pushforwards.  They do
forbid calling the bare \(L^2\) metric a derived continuum Lebesgue measure or
using it to assign an absolute normalization.

## 5. Projector normalization versus comparison normalization

For an invariant density \(d\nu=\kappa d\mu^{\rm prob}\), unnormalized group
averaging satisfies

\[
 P_\nu^2=\kappa P_\nu.
\]

Thus \(P^2=P\) and \(P1=1\) select probability Haar inside the Gauss
projector.  A continuum residual pushforward can nevertheless be

\[
 \Psi_A=J_A P_{H_A}.
\]

Write \(J_{\sharp|W}=J_\sharp/J_W\).  Idempotence fixes \(P_{H_A}\), not
this comparison between the two residual
BV lines.  Gate 701 fixes its finite homogeneous comparison inside a
nine-dimensional action groupoid, but no gate embeds that density canonically
into the full continuum residual line.  Write the missing positive
comparison-line trivialization as

\[
 T_{\rm match}:\operatorname{Dens}(\mathfrak q)\longrightarrow\mathbb R,
 \qquad T_{\rm match}>0.
\]

Relative to one reference trivialization, another is
\(T_{\rm match}'=s^3T_{\rm match}\), \(s>0\).  This \(s\) is not a common
Haar-metric scale: Section 2 proves that every such common scale cancels.  It
parameterizes formal evaluations of the still-unpaired comparison line.
This proves underdetermination of the committed data, not the existence of
two already-constructed physical continuum measures.  Multiplication of a
residual BV semidensity by a positive constant preserves the endpoint QME,
all primed spectra, the fixed local \(a_4\) coefficient and the Dai--Freed
phase.  Therefore those data cannot select \(T_{\rm match}\).

Gate 702's exact identity

\[
 \left({2\over R^2}\right)^{3/2}
 \left({2\over R^2}\right)^{-3/2}=1
\]

cancels the lifted nonzero \(\mathfrak q\) torsion.  It does not fix
\(T_{\rm match}\), and neither factor may be inserted again.

## 6. Frozen ordinary residual-character lattice

Gate 704's Wilson torus has dual lattice

\[
 \Lambda_W^\vee=\{p\in\mathbb Z^5:\sum_i p_i\ \text{is even}\}.
\]

Weyl invariance under \(S_3\times\mathbb Z_2\) gives

\[
 X^*(H_W)=
 \{(a,a,a,0,b):a,b\in\mathbb Z,\ 3a+b\ \text{even}\}.
\]

At the sharp endpoint,

\[
 X^*(H_\sharp)=\mathbb Z^2,
 \qquad \chi_{a,b}=(\det U_3)^a e^{ibr}.
\]

The restriction-compatible image is

\[
 L_{\rm joint}=\{(a,b)\in\mathbb Z^2:3a+b\ \text{even}\},
\]

with basis \((1,1),(0,2)\) and

\[
 \boxed{\mathbb Z^2/L_{\rm joint}\simeq\mathbb Z_2.}
\]

An odd sharp character changes sign at the active central point and cannot
extend through the Wilson \(SU(2)_L\) factor.

The connected semisimple group \(K_\Delta\) has no nontrivial ordinary
continuous characters.  This fact does **not** classify all equivariant
homogeneous lines: characters of \(H\) define nontrivial
\(K_\Delta\)-equivariant lines over \(K_\Delta/H\).  Nor does it classify all
invertible Spin-bordism theories.  Eliminating every such twist would require
an ambient connection-space extension and gluing theorem not supplied here.

Multiplying an integrand by \(\chi_{a,b}\) is a charged-sector/flat-line
twist, not a positive Haar measure.  It changes the Fourier/Fock projection.

## 7. Four-dimensional locality and \(\mathfrak N_0\)

For an integrable residual temporal mode,

\[
 \mathcal A=A_A+a_\tau d\tau,
 \qquad D_Aa_\tau=0,
 \qquad F_{\mathcal A}=F_{A_A}.
\]

Therefore local gauge-covariant curvature and jet counterterms are independent
of residual holonomy.  On the static product background, \(F\wedge F\), the
gravitational Pontryagin form and the Euler form vanish for dimensional
reasons.  A term such as \(d\tau\wedge CS_3(A)\), an arbitrary Polyakov
potential or a class function of holonomy is nonlocal or uses a preferred
thermal one-form and is outside the four-dimensional local-covariant class.

The real \(\int\operatorname{tr}F\wedge *F\) counterterm is independent of
flat temporal holonomy but differs between the flat Wilson endpoint and the
nonflat sharp endpoint.  It therefore reweights the already separated
fixed-holonomy baseline \(\mathcal R_1\) if the renormalized coupling or
Gate-693 \(a_4\) scheme is changed.  This gate holds that baseline scheme
fixed; it classifies only residual comparison and ordinary-character freedom.

Gate 699's local QME controls local natural counterterms but not the global
residual integral.  Gate 692's \(\mathfrak N_0\) declares the trivial
invertible character and the reference phase and excludes nonlocal holonomy
functionals.  Gate 704 extends that convention by choosing the trivial
ordinary residual character \((a,b)=(0,0)\).  These choices are reproducible
but not metric-derived, and Gate 692 expressly does not claim an exhaustive
classification of every invertible phase theory.

Within the stated residual comparison and ordinary-character sector, the
formal evaluations are therefore parameterized by

\[
 \mathbb R_{>0}^{\rm match}\times L_{\rm joint}.
\]

Gate 704 is the declared point \(T_{\rm match}=1\), \((a,b)=(0,0)\).  The
display is a classification of this stated residual sector, not a claim that
the full local-counterterm or physical scheme torsor has been exhausted.

## 8. Frozen theorem to be adjudicated

The certificate must distinguish three statements:

1. **Compact common-density theorem.**  If inverse stabilizer volume and
   Polyakov integration use the same compatible Haar density, every auxiliary
   Haar scale cancels and Gate 704's probability-Haar ratio is recovered.
2. **Continuum induction theorem.**  A common equivariant BV/coarea
   pushforward must prove that the two factors really inherit that same
   density and must construct \(T_{\rm match}\), including the beta,
   \(\hbar\), orbit and polarization Jacobians.
3. **Scheme theorem.**  Ordinary endpoint characters are exactly as in
   Section 6; \(\mathfrak N_0\) chooses the trivial one by declaration, while
   the full equivariant/invertible-line classification remains open.

The first and third statements can be proved here.  The second is not implied
by the bare \(L^2\) metric, compact Haar uniqueness, local QME or Gate 701.

## 9. Frozen exits

- **EXIT A -- CONTINUUM RESIDUAL BV SCALAR.**  One regulator-independent
  equivariant BV/Kuranishi/coarea pushforward fixes \(J_{\sharp|W}\), proves
  the common-density pairing and supplies an ambient character-extension
  theorem.  `S18-RESLINE` closes only at the compact Euclidean relative
  one-loop scope.
- **EXIT C -- CONDITIONAL COMMON PUSHFORWARD.**  A common continuum residual
  pushforward is constructed, but a named positive comparison or invertible
  character declaration remains necessary.
- **EXIT N -- NORMALIZATION/CHARACTER NO-GO AND CLASSIFICATION.**  Compact
  common-density cancellation and the ordinary character lattice are exact,
  while an explicit positive comparison family preserves all upstream data
  and changes the line evaluation.  No committed datum selects a physical
  member.
- **EXIT O -- DESCENT OR PUSHFORWARD OBSTRUCTION.**  Even the compatible
  line-valued endpoint construction or compact projector fails.
- **EXIT X -- INTEGRITY, SOURCE, ARITHMETIC OR SCOPE FAILURE.**

The expected honest exit is N.

## 10. Hard kills

- **K1:** assign Lebesgue measure to an infinite-dimensional \(L^2\) space or
  Haar measure to the non-locally-compact smooth gauge group.
- **K2:** call probability Haar uniqueness a derivation of
  \(J_\sharp/J_W\).
- **K3:** omit the \(\beta^{-3}\) ghost/holonomy density mismatch.
- **K4:** mix probability Haar with an unchanged \(L^2\) orbit Jacobian, or
  rescale numerator and inverse-volume densities independently while claiming
  cancellation.
- **K5:** graft Gate 701's finite volume into Gate 695 without the missing
  continuum factorization.
- **K6:** double count the Gate-701 orbit Jacobian, Gate-702 temporal inverse,
  Gate-695 retained-\(B\) factor or Haar root determinant.
- **K7:** omit \(3a+b\) even, or admit a sharp-only odd character as a joint
  character.
- **K8:** claim \(X^*(K_\Delta)=0\) exhausts homogeneous equivariant or
  invertible lines.
- **K9:** call \(\chi d\mu\) a positive measure rather than a sector/line
  twist.
- **K10:** call a Polyakov potential or \(d\tau\wedge CS_3\) an admissible
  four-dimensional local-covariant counterterm.
- **K11:** call \(\mathfrak N_0\) metric-derived or exhaustive.
- **K12:** claim the local QME, local \(a_4\) coefficient or Dai--Freed phase
  fixes a positive modulus.
- **K13:** call a conditional compact result an absolute Lorentzian trace,
  full interacting QME, selected vacuum, bath or irreversible rate.

## 11. Frozen certificate obligations

The executable certificate must, without assigned theorem booleans or a
hard-coded desired exit:

1. pin every declared dependency note and script and prove collision freedom;
2. reconstruct both centralizers, the exact sequence, dimensions and quotient
   Lie-algebra rank;
3. derive the determinant/half-density exponents and reference group volumes;
4. derive both \(L^2\) metrics and the exact beta-power mismatch;
5. implement the infinite orthogonal-ball packing and identity-covariance
   trace divergence controls;
6. verify exact Haar convolution/idempotence and show an external comparison
   scalar is not fixed by it;
7. verify compatible Weil-scale cancellation with independent rational
   densities and make the mismatched-density mutation fail;
8. reconstruct Gate 701's finite scale cancellation and Gate 702's torsion
   cancellation without double counting;
9. construct two positive residual evaluations that preserve all upstream
   spectral/QME data while changing the scalar;
10. derive the Wilson and sharp character lattices, restriction image, Smith
    index two and active-center sign;
11. derive the vanishing ordinary character group of connected semisimple
    \(K_\Delta\), while retaining a homogeneous-line negative control;
12. show on an actual truncated Gate-704 Fock polynomial that a nontrivial
    joint character changes the projected coefficient;
13. verify local curvature independence of flat temporal holonomy and use the
    forbidden thermal Chern--Simons term only as a negative control;
14. separate computed/static checks from sourced/written assertions;
15. exercise all exits with coherent synthetic evidence states;
16. protect the prefix, proof, payload, dependency pins, semantic ID, script
    hash and exact EOF tail.

## 12. Dependencies and source boundary

Frozen repository dependencies are Gates 593, 604 and 690--704.  Gates
593, 691--693 and 704 control the determinant line, global anomaly and
Dai--Freed scheme.  Gates 694--695 control the endpoint spectrum, outgoing
contour and paired retained-\(B\) normalization.  Gates 697--699 control the
local-covariant QME and its strict global-measure firewall.  Gates 700--704
control the residual line, finite homogeneous coarea theorem, endpoint split
and compact faithful Haar integrals.

Primary external inputs are: Haar uniqueness, Weil and Weyl integration;
the standard nonexistence of locally finite translation-invariant measure on
an infinite-dimensional separable Banach/Hilbert space; the trace-class
criterion for Radon Gaussian covariance; the Cattaneo--Mnev--Reshetikhin BV
pushforward on residual half-densities; and the refined reducible
Faddeev--Popov factor of Adams.  These support the stated line and no-measure
theorems.  They do not supply the missing comparison map.

## 13. Frozen payload and canon contract

The canonical payload must record at least:

```text
gate, exit, scope, exact_sequence, stabilizers, orbit_dimensions,
relative_density_line, compact_common_density_cancellation,
gauss_projector_probability, l2_ghost_metric, l2_holonomy_metric,
beta_density_mismatch, infinite_dimensional_L2_Lebesgue,
smooth_gauge_group_Haar, comparison_J_canonical, comparison_positive_ray,
sharp_character_lattice, joint_character_lattice, character_index,
ordinary_KDelta_characters, homogeneous_lines_exhausted,
full_invertible_character_classified, N0_character,
continuum_physical_normalization_derived, S18_RESLINE_scalar_closed,
Gate704_benchmark_preserved, gate695_correction, S3_LOR_closed,
S5_BVOPEN_closed, bath_or_rate, new_row
```

On EXIT N add one restricted row `S23-RESMEAS [NO-GO/CLASS]`.  Keep
`S18-RESLINE` physically open, but sharpen it: normalized Haar is canonical
inside each compact Gauss projector; the remaining continuum comparison is a
positive density ray, and ordinary endpoint-compatible characters form the
index-two lattice above.  Preserve Gate 704 as the declared
probability-Haar/trivial-character point.  No Gate-695 correction or rate is
permitted on EXIT N.

## 14. Acceptance criterion

EXIT A requires an actual common continuum equivariant pushforward with a
computed, regulator-independent comparison map and an ambient scheme theorem.
EXIT C requires that pushforward but retains an explicit new declaration.
EXIT N requires both a positive compact common-density cancellation and an
explicit family of unresolved comparison maps, together with the exact
ordinary character hierarchy and all semantic firewalls.  Projector
idempotence alone cannot earn A or C.

## 15. Registration lock

The prefix through this section is frozen before the Gate-705 certificate is
evaluated.  The script records its exact SHA-256.  Evaluation prose, canonical
payload and the exact certificate tail are marker-bounded and independently
pinned.

## 16. Evaluation record

### 16.1 Exact group, density and beta evaluation

**[GROUP]** Gate 604 supplies the faithful \(K_\Delta\) quotient, Wilson
representative and endpoint centralizer data.  Reconstructing the
\(SU(2)_L\) commutator maps gives centralizer dimensions three and zero.
Together with \(\dim C_4=9\) and \(\dim T_R=1\), this gives

\[
 (h_W,h_\sharp)=(13,10),\qquad
 (\dim\mathcal O_W,\dim\mathcal O_\sharp)=(8,11),
\]

and the exact sequence

\[
 1\to H_\sharp\to H_W\to SO(3)_L\to1.
\]

The changing Lie-algebra quotient has rank three.  Its residual half-density
and full inverse-stabilizer factors transform with exponents \(3/2\) and
\(3\).  The trace metric derives

\[
 \operatorname{Vol}(SU(2))=16\pi^2,\qquad
 \operatorname{Vol}(SO(3))=8\pi^2,
\]

while \(|T^*|=24\) gives
\(\operatorname{Vol}(S^3/T^*)=\pi^2R^3/12\).

For constant ghosts and \(\theta=\beta a_{\tau,0}\), the independently
evaluated metric scalars are

\[
 c_0\beta V_\Sigma,\qquad c_1V_\Sigma/\beta.
\]

Their three-dimensional density ratio is

\[
 \left({c_1\over c_0}\right)^{3/2}\beta^{-3}.
\]

Thus a continuum theorem must derive the beta Jacobian; it cannot identify
the densities by notation.

### 16.2 No-Lebesgue, Gaussian and slice adjudication

**[NO FLAT MEASURE]** The certificate realizes arbitrarily large finite
subsets of the orthogonal packing

\[
 B((R/2)e_n,R/8)\subset B(0,R).
\]

The centers are separated by \(R/\sqrt2\), while twice the small radius is
\(R/4\).  A nonzero locally finite translation-invariant measure would give
each ball the same positive measure inside one finite-measure neighborhood,
which is impossible.  If the small-ball measure is zero, separability gives a
countable zero-measure cover.  This is the standard no-Lebesgue theorem; it
does not assume that every bounded set has finite measure.

The Sobolev gauge group is an infinite-dimensional Hilbert/Banach Lie group
locally modelled on \(H^{s+1}\).  Such a model space, and hence the group, is
non-locally compact.  By the standard converse in Haar-measure theory, it has
no nonzero locally finite left-invariant Radon Haar measure.  Thus the
statement `smooth_gauge_group_Haar=false` is a no-Haar conclusion, not merely
the preceding no-Lebesgue calculation in one chart.

Trace-class covariances do define Hilbert-space Radon Gaussians (Bogachev,
*Gaussian Measures*, Theorem 2.3.1), and an abstract Wiener construction
exists after choosing a weaker Banach completion.  The \(L^2\) identity is not
trace class.  In four dimensions an order-two kinetic operator has
\(\lambda_n\asymp n^{1/2}\) by the elliptic Weyl law; a standard source is
Hörmander, *Acta Math.* 121 (1968), 193--218.  Therefore
\(\operatorname{Tr}K^{-1}\) diverges.  The Feldman--Hajek criterion makes
uniform nontrivial rescalings of an infinite-rank covariance mutually
singular; the criterion is used in the form of Bogachev, *Gaussian Measures*,
Theorem 2.7.2.  Therefore no ambient L2/Radon induction has been constructed.

**[STRATIFIED SLICE]** In the Sobolev completions \(H^s\), \(s>2\), and
\(H^{s+1}\), the local Coulomb-slice and orbit-type results of
Kondracki--Rogulski, *Rozprawy Matematyczne* 250 (1986), apply at each
representative.  This local theorem does not supply a global slice.  Singer,
*Commun. Math. Phys.* 60 (1978), 7--12,
doi:10.1007/BF01609471, exhibits the general nonabelian obstruction on
\(S^4\); no benchmark-specific extension is asserted or needed here.
Freed, arXiv:dg-ga/9505002, reviews the Bismut--Freed determinant line bundle
and its natural connection, curvature, and holonomy.  Standard local
finite-dimensional transversals provide line-bundle patches across kernel
jumps; this line construction is not a measure and supplies no positive
residual section or common homogeneous/nonhomogeneous factorization.

### 16.3 Haar cancellation and the positive comparison ray

For \(d\nu_A=\kappa_A d\mu_A^{\rm prob}\), exact convolution gives

\[
 P_\nu^2=\kappa_A P_\nu,
\]

so idempotence and \(P1=1\) select probability Haar inside the compact Gauss
projector.  Compatible Weil densities satisfy
\(\kappa_W=\kappa_\sharp\kappa_Q\), and therefore

\[
 {\operatorname{Vol}H_W\over\operatorname{Vol}H_\sharp}
 {N_\sharp\over N_W}
 ={I_\sharp^{\rm prob}\over I_W^{\rm prob}}.
\]

The certificate verifies this with independent exact rational density scales
and makes an independently rescaled numerator fail.  This is a positive
compact common-density cancellation.

It is not an ambient continuum comparison theorem.  A residual pushforward
can still be \(J_AP_{H_A}\).  Equivalently the relative density line needs

\[
 T_{\rm match}:\operatorname{Dens}(\mathfrak q)\to\mathbb R.
\]

Two formal positive trivializations related by
\(T_{\rm match}'=s^3T_{\rm match}\) preserve the same primed spectra, fixed
\(a_4\), endpoint local QME and Dai--Freed phase while changing the scalar.
They exhibit underdetermination of the current line evaluation; they are not
claimed to be two constructed physical continuum measures.

Gate 701 proves finite homogeneous coarea and auxiliary-scale cancellation
inside its nine-dimensional model; it is not a continuum embedding of that
density into the complete residual line.  Gate 702 proves only the nonzero
\(\mathfrak q\) torsion identity

\[
 (2/R^2)^{3/2}(2/R^2)^{-3/2}=1.
\]

Neither result fixes \(T_{\rm match}\), and neither factor is multiplied
again.

### 16.4 Character and local-scheme evaluation

The Wilson half-lattice has even-total-parity dual.  Imposing
\(S_3\times\mathbb Z_2\) Weyl invariance gives

\[
 X^*(H_W)=\{(a,a,a,0,b):3a+b\ \text{even}\}.
\]

The sharp ordinary character lattice is \(\mathbb Z^2\), and the
restriction-compatible image is

\[
 L_{\rm joint}=\{(a,b):3a+b\ \text{even}\}.
\]

The basis \((1,1),(0,2)\) has Smith invariants \((1,2)\), hence index two.
Odd sharp characters change sign at the active central point.  Exact
commutator spans show that the Lie algebra of connected semisimple
\(K_\Delta\) is perfect, so its ordinary continuous character group is
trivial.

This does not exhaust homogeneous equivariant lines: the Hopf associated line
\(SU(2)\times_{U(1)}\mathbb C_1\to SU(2)/U(1)\) has north/south transition
\(e^{i\phi}\), clutching winding and first Chern class one, despite the absence
of ordinary \(SU(2)\) characters.  Nor does it classify all invertible bordism
phases.  Nonzero elements of \(L_{\rm joint}\) are
restriction-compatible ordinary-character or charged-sector twists, not
positive measures and not ordinary four-dimensional local counterterms.
This evaluation narrows the preregistration shorthand `flat-line`: an
associated character line over a homogeneous quotient need not be flat.

The actual Gate-704 vacuum weight, color-four pair and right-root oscillator
sum to zero and give the invariant coefficient nine.  Twisting the truncated
Fock polynomial by \(\chi_{1,1}\) moves that coefficient away from zero
weight, proving that the scheme changes the projection.

For \(D_Aa_\tau=0\), local curvature jets have
\(F_{A+a_\tau d\tau}=F_A\) and are holonomy-independent.  The certificate
also finds \(F\wedge F=0\) for spatial curvature, while the deliberately
forbidden \(d\tau\wedge CS_3\) control is a nonzero four-form.  The real
\(F^2\) term can distinguish the flat and nonflat endpoints, but its
renormalized coupling and the Gate-693 \(a_4\) baseline are frozen here.

Gates 593 and Gate 692 supply the globally consistent determinant line and
the declared N0 phase/invertible-character convention.  Gates 692 and 704
together choose the residual character \((0,0)\) by declaration, not from the
metric.  Gates 697--699 establish the local QME but expressly supply no
residual measure.  Thus the local counterterm character is trivial in the
frozen four-dimensional local-covariant scheme, while the larger residual
restriction-compatible lattice remains a classification of insertions.

### 16.5 Source and dependency adjudication

Gate 700 places the answer in a residual semidensity whose purely even factor
is \(\operatorname{Dens}(\mathfrak{su}(2)_L)\).  The
Cattaneo--Mnev--Reshetikhin (arXiv:1507.01221, Theorem 2.9 and equation
(2.21)) support finite-dimensional half-density pushforward to residual
fields; Adams (arXiv:hep-th/9704159, equations (2), (13), and (15)) supports
the separate primed FP determinant and inverse-stabilizer volume.  Each source
has this separate, limited role.  Neither source constructs
\(T_{\rm match}\), a continuum Radon measure or a global slice.

Gates 703--704 supply the compact Haar shape and faithful integrals, including
the convergent positive probability-Haar ratio.  Gate 705 preserves that
declared benchmark but does not relabel it as a derived continuum measure.

### 16.6 Firewalls

There is no absolute Lorentzian trace, no noncompact Fock determinant, no
interacting global QME, no selected vacuum, no bath and no irreversible rate.
The compact integrals exist for all \(\beta/R>0\), while the inherited
outgoing half-thimble is restricted to the Gate-694 Morse-one window.  No
Gate-695 correction is made on the classified/no-go exit.  `S3-LOR`, the full
`S5-BVOPEN`, and physical scalar closure of `S18-RESLINE` remain open.

### 16.7 Verdict

The exact compact Haar cancellation, no-flat-measure theorem, beta mismatch,
positive comparison ray and ordinary character hierarchy pass.  No committed
datum constructs the continuum comparison map or exhausts equivariant and
invertible lines.  Therefore the registered result is

\[
 \boxed{\text{EXIT N -- NORMALIZATION/CHARACTER NO-GO AND CLASSIFICATION}.}
\]

### 16.8 Canonical payload

```json
{"Gate704_benchmark_preserved":true,"N0_character":"(0,0), declared by Gates 692 and 704","S18_RESLINE_scalar_closed":false,"S23_RESMEAS_classified":true,"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"ambient_L2_Radon_measure_derived":false,"bath_or_rate":false,"beta_density_mismatch":"(c1/c0)^(3/2)*beta^(-3)","character_index":2,"compact_common_density_cancellation":true,"comparison_J_canonical":false,"comparison_T_match_canonical":false,"comparison_positive_ray":"R_{>0}^match","continuum_common_density_pairing_proved":false,"continuum_physical_normalization_derived":false,"exact_sequence":"1->H_sharp->H_W->SO(3)_L->1","exit":"N","full_invertible_character_classified":false,"gate":705,"gate695_correction":false,"gauss_projector_probability":"canonical internally by idempotence","homogeneous_lines_exhausted":false,"infinite_dimensional_L2_Lebesgue":false,"joint_character_lattice":"{(a,b) in Z^2: 3a+b even}","l2_ghost_metric":"c0*beta*V_Sigma*<-2tr_2>","l2_holonomy_metric":"c1*V_Sigma/beta*<-2tr_2> for theta=beta*a_tau,0","local_counterterm_character":"trivial in frozen 4d local-covariant scheme","new_row":"S23-RESMEAS [NO-GO/CLASS]","orbit_dimensions":{"A_W":8,"A_sharp":11},"ordinary_KDelta_characters":"trivial","reference_SO3_volume":"8*pi^2 for -2 tr_2 metric","relative_density_line":"Dens(su(2)_L)","residual_twists_scope":"restriction-compatible ordinary-character/charged-sector twists, not positive measures","scope":"compact Euclidean relative one-loop residual measure classification","sharp_character_lattice":"Z^2","smooth_gauge_group_Haar":false,"stabilizers":{"A_W":13,"A_sharp":10},"uniform_covariance_rescaling":"mutually singular in infinite rank","vacuum_selected":false}
```

### 16.9 Interpretation

Gate 705 resolves a possible false shortcut.  Probability Haar is canonical
inside the compact Gauss projector, and all auxiliary Haar scales cancel when
the inverse-volume and Polyakov factors use one compatible density.  This does
not construct their common continuum origin or the comparison of the finite
homogeneous density with the complete residual BV line.  The missing positive
object is \(T_{\rm match}\), not another determinant.

The ordinary restriction-compatible character lattice is exact and has
index two in the sharp lattice.  In the frozen local-covariant/N0 convention
the residual character is trivial by declaration.  The classification does
not exhaust homogeneous equivariant lines or invertible phases.  Hence
`S18-RESLINE` is sharpened but not physically closed.

### 16.10 Certificate record

- registration-prefix SHA-256: `bff0d2efbdab655453db4eb5ff47bf68b01c68b01c2d1cf0ff04e5a7892a7c17`;
- evaluation-proof SHA-256: `d1b5920a65743336b6becdb24b99ec00771a97f788e216e9a1f783fa74e9e846`;
- script SHA-256: `7612bb21a695c2a7fcc2129d1e92a7a8231b46b4cc88a44a6835c17f51caaf5d`;
- payload SHA-256: `733869987ab679439377dfd721e32a9f46c28702002e68dfd74e478c48fd14ff`;
- common semantic ID: `sc705-733869987ab679439377`;
- certificate totals: **31/31 computed/static + 13/13 sourced/written assertions**;
- final registered verdict:
  **EXIT N -- NORMALIZATION/CHARACTER NO-GO AND CLASSIFICATION**.
