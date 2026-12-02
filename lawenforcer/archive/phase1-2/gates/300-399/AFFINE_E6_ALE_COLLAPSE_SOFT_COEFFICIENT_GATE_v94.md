# Affine-\(E_6\) ALE-collapse and soft-coefficient gate (v94)

## Executive verdict

The reflection-equivariant determinant/BRST lift of Gate 327 and the direct
normal determinant of Gate 328 admit exactly one scale-compatible finite
branch.  Couple the two external quadratic invariants
\(\rho_S=|\Phi_S|^2\) and \(\rho_6=|\Phi_6|^2\) to the metric of the
hyperkähler moment-map constraint:

\[
 V_{\rm mm}
 =\frac12\left\langle\mu-\zeta,
 \left(1+\rho_ST_S+\rho_6T_6\right)(\mu-\zeta)
 \right\rangle .
\]

Here \(T_S,T_6\) are reflection-covariant endomorphisms of the
318-dimensional real constraint target.  Since
\(\mu(\sqrt\varepsilon x)-\varepsilon\eta
=\varepsilon(\mu(x)-\eta)\), the scalar in this coupling has
\(\varepsilon\)-degree two and its normal Hessian has degree one.  Thus this
is the \(q_R=1\) branch singled out by Gate 328.

On nonzero normal modes its determinant ratio factorizes exactly:

\[
 \frac{\det L_\perp(\varepsilon,\rho_S,\rho_6)}
      {\det L_\perp(\varepsilon,0,0)}
 =\det\left(1+\rho_ST_S+\rho_6T_6\right).
\]

The unpaired bosonic coefficients are therefore

\[
 \boxed{A_R^{\rm mm}=0,\qquad B_R^{\rm mm}=0,
 \qquad C_R^{\rm mm}=\frac12\operatorname{Tr}T_R,\quad R=S,6.}
\]

They are finite, reflection invariant, independent of the spectrum of
\(d\mu d\mu^\dagger\), and positive when \(T_R\succeq0\) is nonzero.

This is a genuine advance, but it is conditional rather than a physical
prediction.  The universal sections
\(\mathscr D=P_{\ker}\iota_W\Delta^T\) and
\(\mathscr A=\wedge^2\mathscr D\) live in the rank-four instanton bundle and
its rank-six exterior square.  They do not canonically induce two
nonproportional endomorphisms \(T_S,T_6\) of the 318-dimensional constraint
target.  Their normalizations are also independent.  Hence the finite branch
provides the exact target formula, while the physical coefficient remains conditional
on deriving \(T_S,T_6\) from the boundary/ALE action.

Other presently allowed lifts have different collapse orders.  A direct
degree-zero mass insertion gives the Gate-328 \(1/\varepsilon\) pole and a
generic coordinate Hessian of a degree-zero projector norm is even more
singular.  The formal tip-to-tip quiver path is not an alternative: it is
identically zero because \(v_2=0\).  Thus equivariance and the on-shell
universal projector do not select the finite branch by themselves.

The exact audit is
`scripts/329_affine_e6_ale_collapse_soft_coefficients.py`.

## 1. Dilation ledger

Let

\[
 \delta_\varepsilon:x\longmapsto\sqrt\varepsilon x,
 \qquad \zeta=\varepsilon\eta.
\]

The doubled-quiver arrows and framing maps have
\(\varepsilon\)-weight \(1/2\).  Since the hyperkähler moment map is
quadratic,

\[
 \mu(\sqrt\varepsilon x)=\varepsilon\mu(x),
 \qquad d\mu_{\sqrt\varepsilon x}=\sqrt\varepsilon,d\mu_x,
\]

and therefore

\[
 K_{\varepsilon\eta}=d\mu d\mu^\dagger
 =\varepsilon K_\eta.
\]

The 24-dimensional quiver metric and volume form scale as

\[
 g_{\varepsilon\eta}=\varepsilon g_\eta,
 \qquad d\operatorname{vol}_{\varepsilon\eta}
 =\varepsilon^{12}d\operatorname{vol}_\eta.
\]

This volume power does not automatically repair a correlator.  For a
normalized connected expectation of an observable of degree \(r\),

\[
 \frac{\int d\operatorname{vol}_{\varepsilon\eta}\,
              \mathcal O_{\varepsilon\eta}}
      {\int d\operatorname{vol}_{\varepsilon\eta}}
 =\varepsilon^r
  \frac{\int d\operatorname{vol}_{\eta}\,\mathcal O_\eta}
       {\int d\operatorname{vol}_{\eta}},
\]

whenever the scaled cycle and integrals are defined.  The common
\(\varepsilon^{12}\) cancels.  On the noncompact space the choice of cycle
or decay prescription is additional physical data, exactly as Gate 319
found.

## 2. The universal projector is scale invariant—but that is not a normal lift

The ADHM operator has weight \(1/2\), so

\[
 P_{\ker}
 =1-\mathbb D(\mathbb D^\dagger\mathbb D)^{-1}\mathbb D^\dagger
\]

has weight

\[
 \frac12-1+\frac12=0.
\]

The external parent field \(\Delta\) does not scale with the FI resolution.
Consequently

\[
 \mathscr D=P_{\ker}\iota_W\Delta^T,
 \qquad \mathscr A=\wedge^2\mathscr D
\]

both have on-shell FI degree zero.

This fact does not fix the field-dependent operator on constraint-normal
modes.  An on-shell section of \(\mathcal E_{\rm inst}\) must be supplemented
by an off-shell extension and an explicit coupling to
\(\mathfrak g_v^*\otimes\mathbb R^3\).  Three inequivalent possibilities
already illustrate the issue:

1. inserting a degree-zero endomorphism directly into the normal mass matrix
   gives \(q=0\) and \(\Pi_R\sim\varepsilon^{-1}\);
2. taking two coordinate derivatives of a degree-zero scalar norm gives
   generically \(q=-1\) and \(\Pi_R\sim\varepsilon^{-2}\);
3. multiplying the moment-map norm square by the external invariant gives
   \(q=1\) and a finite result.

The universal projector fixes none of these off-shell choices.

## 3. General collapse law

Suppose a scalar insertion obeys

\[
 \mathcal O(\sqrt\varepsilon x;\varepsilon\eta)
 =\varepsilon^r\mathcal O(x;\eta).
\]

Two derivatives with respect to quiver coordinates lower the degree by one:

\[
 \operatorname{Hess}\mathcal O(\sqrt\varepsilon x)
 =\varepsilon^{r-1}\operatorname{Hess}\mathcal O(x).
\]

Thus its field-dependent normal Hessian has

\[
 q_R=r-1,
\]

and Gate 328 gives

\[
 \Pi_R^\perp\sim\varepsilon^{q_R-1}
 =\varepsilon^{r-2}.
\]

For a Hessian-generated coupling, a finite nonzero result therefore requires
\(r=2\).  The moment-map norm square has precisely this degree:

\[
 \|\mu(\sqrt\varepsilon x)-\varepsilon\eta\|^2
 =\varepsilon^2\|\mu(x)-\eta\|^2.
\]

At a solution \(\mu(x)=\eta\), its Hessian is
\(2d\mu^\dagger d\mu\), of degree one.  This proves the finite scaling
without choosing eigenvalues or a chamber representative.

## 4. Exact finite determinant

Put \(F=\mu-\zeta\).  A pair of constraint-target tensors gives

\[
 V_{\rm mm}
 =\frac12\langle F,M(\rho)F\rangle,
 \qquad M(\rho)=1+\rho_ST_S+\rho_6T_6.
\]

On the nonzero normal subspace, the Hessian is spectrally equivalent to

\[
 L_\perp(\varepsilon,\rho)
 =\varepsilon K_\eta^{1/2}M(\rho)K_\eta^{1/2}.
\]

Therefore

\[
\begin{aligned}
 \Delta\Gamma_\perp^{(1)}
 &=\frac12\log\frac{\det L_\perp(\varepsilon,\rho)}
                         {\det L_\perp(\varepsilon,0)}\\
 &=\frac12\operatorname{Tr}\log M(\rho).
\end{aligned}
\]

No eigenvalue of \(K_\eta\), factor of \(\varepsilon\), or volume of the
quiver variety remains in this relative determinant.  Differentiation gives

\[
 C_S^{\rm mm}=\frac12\operatorname{Tr}T_S,
 \qquad
 C_6^{\rm mm}=\frac12\operatorname{Tr}T_6,
\]

and

\[
 A_S^{\rm mm}=B_S^{\rm mm}
 =A_6^{\rm mm}=B_6^{\rm mm}=0.
\]

The Gate-324 stability conditions reduce exactly to

\[
 \boxed{\operatorname{Tr}T_S>4\mu,\qquad
        \operatorname{Tr}T_6>4\mu\kappa^2.}
\]

Thus all spectral and chamber dependence has disappeared from this branch;
only the two physical tensor traces remain.

At the next external order,

\[
 \Delta\Gamma_\perp^{(1)}
 =\frac12\rho_R\operatorname{Tr}T_R
 -\frac14\rho_R^2\operatorname{Tr}T_R^2+\cdots,
\]

with mixed coefficient

\[
 -\frac12\rho_S\rho_6\operatorname{Tr}(T_ST_6).
\]

Thus positive \(T_R\) gives the desired positive quadratic response but a
concave determinant contribution at the next order.  The complete scalar
potential still has to include the tree and other shell terms.

## 5. Reflection equivariance

Gate 327 established the trivial determinant-line Weyl character.  If

\[
 T_R(s_i\eta)=U_iT_R(\eta)U_i^{-1},
\]

then

\[
 C_R^{\rm mm}(s_i\eta)
 =\frac12\operatorname{Tr}T_R(s_i\eta)
 =C_R^{\rm mm}(\eta).
\]

For constant covariant \(T_R\), the entire determinant ratio is independent
of the FI ray, not merely its limit.  This is stronger than the general
Gate-326 reflection statement and follows from the exact factorization.

## 6. Why the two tensors are still missing

The constraint target is

\[
 \mathcal N=\mathfrak g_v^*\otimes\mathbb R^3,
 \qquad\dim_{\mathbb R}\mathcal N=318.
\]

The constructed physical carriers are instead

\[
 \mathscr D\in\mathcal E_{\rm inst},
 \qquad
 \mathscr A\in\Lambda^2\mathcal E_{\rm inst},
\]

of complex ranks four and six.  A map

\[
 \mathcal E_{\rm inst}\ \text{or}\
 \Lambda^2\mathcal E_{\rm inst}
 \longrightarrow\operatorname{End}(\mathcal N)
\]

has not been derived.  In particular, the projector image, reflection
character, and positivity do not determine \(T_R\).  Even if a pair is
chosen, independent rescalings

\[
 T_S\mapsto\lambda_ST_S,
 \qquad T_6\mapsto\lambda_6T_6
\]

preserve those properties and independently rescale \(C_S,C_6\).  The two
Gate-324 inequalities therefore remain numerical conditions rather than
predictions.

The moment-map-square coupling is BRST exact in a full Mathai--Quillen
completion: paired bosonic and fermionic soft modes cancel, leaving the
cohomological index of Gate 327 instead of the unpaired trace above.  Since
the current physical field content fails the 318-partner test, one may not
use both answers simultaneously.  The finite unpaired expression is a
candidate physical interaction only if the boundary/ALE action derives the
two tensors without adding the full topological partner sector.

## 7. Zero-node obstruction to the canonical quiver path

Gate 322 identified the unique framed path

\[
 \mathcal K_{24}
 =J_2B_{21}B_{10}B_{03}B_{34}I_4.
\]

The formal expression contains six quiver-coordinate factors, but the
committed dimension vector has \(V_2=0\).  Consequently

\[
 B_{21}:V_1\to V_2=0,
 \qquad J_2:V_2=0\to W_2,
 \qquad \boxed{\mathcal K_{24}=0}.
\]

The earlier counterfactual weight \(q=5\) is therefore superseded by exact
vanishing.  Script 322's arbitrary nonzero \(1\times3\) matrix did not obey
the committed quiver dimensions.  No scaling limit of this path can generate
a threshold; a nonzero connector requires a different quiver sector or a
new boundary morphism.

## 8. ALE Green-kernel warning

Under constant four-dimensional metric scaling \(g\mapsto\varepsilon g\),

\[
 \Delta_{\varepsilon g}=\varepsilon^{-1}\Delta_g,
 \qquad
 (\Delta_{\varepsilon g})^{-1}
 =\varepsilon\Delta_g^{-1}
\]

as operators.  But the integral kernel defined relative to
\(d\operatorname{vol}_{\varepsilon g}=\varepsilon^2d\operatorname{vol}_g\)
scales as \(G_{\varepsilon g}(x,y)=\varepsilon^{-1}G_g(x,y)\).  Consequently
the phrase “one Green kernel” does not fix a collapse power until the source
normalizations, number of integration measures, and boundary restriction are
specified.

Gate 307's 3-by-3 affine-Cartan pseudoinverse is dimensionless discrete
generation data.  It is not the continuum kernel appearing in this scaling
identity and cannot supply the missing power.

## 9. Gate verdict

The requested coefficient calculation now has three logically distinct
answers:

\[
\begin{array}{c|c|c|c}
\text{theory/representative}&A_R&B_R&C_R\\ \hline
\text{full Mathai--Quillen sector}&0&0&
 \operatorname{Ind}_T(\mathcal C_{\rm def}^\bullet\otimes\mathcal O_R)\\
\text{unpaired moment-map-square branch}&0&0&
 \frac12\operatorname{Tr}T_R\\
\text{committed physical theory without }T_R&
 \text{undetermined}&\text{undetermined}&\text{undetermined}
\end{array}
\]

For a finite physical result, the remaining gate is extremely concrete:
construct two reflection-covariant, nonproportional maps

\[
 T_S,T_6:\mathfrak g_v^*\otimes\mathbb R^3
 \longrightarrow\mathfrak g_v^*\otimes\mathbb R^3
\]

from the boundary/ALE vertices, and fix their normalizations at
\(M_\partial\).  If they enter by the moment-map-square coupling, their
traces immediately give the two finite thresholds.  If no such maps exist,
the finite branch is impossible in the present physical theory.

## Primary references

- P. B. Kronheimer, *The construction of ALE spaces as hyper-Kaehler
  quotients*, J. Differential Geom. 29 (1989), 665--683.
- H. Nakajima, *Instantons on ALE spaces, quiver varieties, and Kac--Moody
  algebras*, Duke Math. J. 76 (1994), 365--416.
- M. F. Atiyah and L. Jeffrey, *Topological Lagrangians and cohomology*,
  J. Geom. Phys. 7 (1990), 119--136.
