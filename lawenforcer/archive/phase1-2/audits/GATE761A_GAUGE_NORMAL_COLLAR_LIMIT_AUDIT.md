# Gate 761A normal-gauge thin-collar limit audit

**Date:** 2026-09-01  
**Scope:** independent audit of the nonzero junction
\(F_{\mu5}\)-kinetic blocks in the frozen synthetic Card A  
**Canonical effect:** none

## Decision

The present thirty-number normal-gauge ledger does **not** determine a
nontrivial zero-thickness gauge/ghost operator.

There are two separate reasons.

1. For the literal positive, normalized, bulk-like collar regulator, the
   transverse-vector transfer matrix converges to the identity.  The limit
   is profile independent, but it erases the normal-derivative effect of
   \(Z_\perp\) in that restriction.  An \(A_5\)-trace kinetic contribution
   can survive in broken sectors, so this statement alone is not a no-go for
   the whole \(F_{\mu5}\) operator.
2. Smearing an off-diagonal short--long block through a collar is not
   gauge/BRST invariant in the frozen two-edge theory.  The two edge gauge
   transformations agree only at the point \(J\), not at positive distance
   from it.  Exact finite-width invariance requires a link/parallel
   transporter or identification of the two gauge symmetries through the
   collar.  Either is additional successor-theory data and changes the
   frozen support/domain.

This is **not** a theorem that no UV completion can realize such a contact.
It is a theorem that the naive collar cannot give a nontrivial universal
realization, plus a proof that the present card under-specifies every
nontrivial alternative.

The current honest status is

\[
 \boxed{\text{NONTRIVIAL UNIVERSAL COLLAR FROM }Z_\perp\text{ ALONE: NO}.}
\]

## 1. The obstruction is active on the frozen fixture

The four nonzero junction blocks are positive definite.  Their ordered
eigenvalues are

| block | eigenvalues |
|---|---|
| colour octet | \(0.18394449,\ 0.25605551\) |
| weak triplet | \(0.17,\ 0.22\) |
| neutral singlet | \(0.21885610,\ 0.24247346,\ 0.27752654,\ 0.30114390\) |
| charged singlet | \(0.21,\ 0.27\) |

Their off-diagonal short--long entries are respectively nonzero.  Thus this
is neither a negative-form pathology nor a sector that can be discarded as
zero in the supplied validation point.

## 2. Exact transverse-mode limit of the naive collar

First restrict the gauge Hessian to one physical Euclidean four-dimensional
transverse polarization.  The \(A_5\), longitudinal and ghost fields do not
enter this restriction.  Any full universal operator must reproduce the
limit on this invariant subproblem; in particular, it may not interpret the
normal matrix as a finite transverse-vector jump without an additional
scaling or boundary datum.

Let \(t\in[0,\epsilon]\) measure distance from the junction on the joined
collar, let \(G>0\) be the bulk kinetic matrix and let \(Z\geq0\) be one of
the normal blocks.  The standard normalized thickening is

\[
 C_\epsilon(t)
 =G+{1\over\epsilon}\rho(t/\epsilon)Z,
 \qquad
 \rho\geq0,
 \qquad
 \int_0^1\rho(s)\,ds=1.
\]

At fixed four-momentum \(p\), the transverse equation is

\[
 -\partial_t(C_\epsilon\partial_t u)+p^2Gu=0.
\]

Introduce the conormal momentum \(\pi=C_\epsilon u'\).  The exact first-order
system is

\[
 {d\over dt}
 \begin{pmatrix}u\\ \pi\end{pmatrix}
 =
 \begin{pmatrix}
 0&C_\epsilon^{-1}\\ p^2G&0
 \end{pmatrix}
 \begin{pmatrix}u\\ \pi\end{pmatrix}.
\]

Because \(Z\geq0\),

\[
 0<C_\epsilon^{-1}\leq G^{-1}.
\]

Hence, uniformly for \(p\) in every compact momentum interval,

\[
 \int_0^\epsilon\!\|C_\epsilon^{-1}\|dt=O(\epsilon),
 \qquad
 \int_0^\epsilon\!p^2\|G\|dt=O(\epsilon),
\]

and the collar transfer matrix obeys

\[
 T_\epsilon(p)=I+O(\epsilon).
\]

Therefore

\[
 \boxed{\lim_{\epsilon\downarrow0}T_\epsilon(p)=I}
\]

independently of \(Z\) and of the normalized profile \(\rho\).  A bounded
flat Wilson connection does not change the conclusion: it can be gauged out
locally or included as another bounded coefficient in the same estimate.

This is the profile-independent transverse-vector limit of the proposed
positive bulk-like collar.  It is **trivial in this restriction**.  In
closed-form language the same result is natural: an \(H^1\) field can be
flattened in a shrinking collar at vanishing bulk cost, while a boundary
trace of its normal derivative is not continuous on \(H^1\).

This does **not** say that the complete \(F_{\mu5}\) contact vanishes.  In a
broken sector where \(A_5|_J\) is an allowed trace, the
\(\partial_\mu A_5\) part gives, schematically,

\[
 \int_0^\epsilon {\rho(t/\epsilon)\over\epsilon}
 p^2|A_5(t)|^2dt
 \longrightarrow p^2|A_5(0)|^2.
\]

That ordinary boundary kinetic term may survive.  What is not supplied is
the unique coupled realization of this surviving trace term with the
disappearing/singular \(\partial_5A_\mu\) part, the longitudinal mode and the
ghost.  The off-diagonal short--long blocks face the independent BRST
obstruction in Section 3.

Changing the \(\epsilon\)-scaling, adding a higher-normal-derivative term or
holding an independent boundary jet fixed can produce a different limit.
Those choices are precisely extra regulator or matching data; they do not
follow from the integrated matrix \(Z\).

If \(Z\) has a negative direction, the same naive family instead loses
positivity for sufficiently small \(\epsilon\) wherever \(\rho>0\).  Thus
indefinite blocks do not provide a hidden nontrivial positive limit.

## 3. Why a joint cross-edge collar fails the frozen BRST symmetry

At the exact vertex, a cross term is algebraically gauge invariant because
the two restrictions transform under the common junction group:

\[
 g_w|_J=g_H|_J\in G_{\rm SM}.
\]

At positive collar distance, however, the frozen theory has independent
edge transformations \(g_w(t)\) and \(g_H(t)\).  For a non-Abelian shared
sector, a finite-width term would contain

\[
 S^{wH}_\epsilon
 =\int_0^\epsilon f_\epsilon(t)
   \langle F_{w,\mu5}(t),Z_{wH}F_H^{\mu5}(t)\rangle\,dt.
\]

Its background-gauge or BRST variation contains

\[
 \langle[F_w,c_w],Z_{wH}F_H\rangle
 +\langle F_w,Z_{wH}[F_H,c_H]\rangle .
\]

The invariant-pairing cancellation requires the two ghost/gauge parameters
to be identified at the paired points (with the declared representation
intertwiner).  Gate 758 identifies them only at \(t=0\).  Smooth ghosts with
\(c_w(0)=c_H(0)\) but \(c_w(t)\ne c_H(t)\) are allowed in the two interiors,
so the finite-width cross term is not BRST closed.

There are three standard repairs:

- identify the two edge gauge transformations throughout a finite collar;
- insert a link or parallel transporter between the two edge fields; or
- replace the collar by an enlarged point-boundary phase space carrying
  explicit auxiliary/jet variables.

The first changes the Gate-758 gauge domain.  The second is a spanning
field or a nonlocal collar operator and violates the frozen support rule.
The third may be viable, but its phase space, action, measure and BRST map
are new data.  In particular, the strings
`synthetic-local-jump-v1` and `synthetic-brst-domain-v1` do not supply them.

### 3.1 Can the existing \(A_5\) provide the parallel transporter?

Yes, it can gauge-covariantize the cross term without introducing a new
fundamental link field.  On each edge define

\[
 U_e(0,t)={\cal P}\exp\!\left(-\int_0^t A_{5,e}(s)ds\right),
 \qquad
 \widetilde F_e(t)=U_e(0,t)F_e(t)U_e(t,0).
\]

Then \(\widetilde F_e(t)\) transforms with the endpoint value \(g_e(0)\).
Because \(g_w(0)=g_H(0)\), an explicitly declared
\(G_{\rm SM}\)-equivariant intertwiner can pair
\(\widetilde F_w\) and \(\widetilde F_H\) gauge covariantly.

This is a real candidate, but it is still new input for Card A:

- the frozen action contains local point operators, whereas the dressed
  finite-width term is bilocal across the two edge interiors and nonlocal
  along each collar;
- choosing the full or background connection, orientations, representation
  intertwiner, path ordering and profile is part of the operator definition;
- expansion of the Wilson lines gives an infinite, correlated tower of
  \(A_5\) insertions not serialized by the single matrix \(Z_\perp\); and
- its gauge-fixing and ghost Hessians are nonlocal until an explicit BV/BRST
  prescription is supplied.

The paths on an interval are geometrically unique, and the transporters use
fields already present, so this option is less expansive than adding a new
link multiplet.  It nevertheless changes the **local action category** used
by the Gate-758 Higgs-firewall proof.  Since the long-edge transporter is
built from the Wilson-Higgs connection itself, one must prove--not assume--
that the shrinking dressed collar leaves no regulator-moment or
positive-power-\(w\) remnant.  Thus Wilson transport is a promising
successor regulator, not a derivation from the current ledger.

Restoration of BRST only after \(\epsilon\to0\) is not enough for the stated
programme: the regulator itself is required to preserve the Ward identity,
and orthogonal-derivative brane terms are precisely where products of
singular distributions and counterterms appear.  The five-dimensional
analysis of del Aguila, Perez-Victoria and Santiago finds singular behaviour
for orthogonal-derivative brane terms, including delta-at-zero divergences
beyond first order, and explains why classical renormalization or a
counterterm tower is required
([hep-th/0302023](https://arxiv.org/abs/hep-th/0302023)).  Their discrete
regularization study separately finds that the continuum KK masses and wave
functions are generally nonanalytic in brane coefficients
([hep-ph/0410082](https://arxiv.org/abs/hep-ph/0410082)).

These results support regulator sensitivity and the need for extra data.
They do **not** prove that the particular cross-edge Card-A contact has no
possible completion; the nonexistence statement here is only for a local,
undressed finite-width cross term with the frozen independent edge gauge
symmetries.

## 4. Why the formal point term is not already a closed operator

The ordinary second-order gauge quadratic form has an \(H^1\)-type domain.
The trace \(u|_J\) is continuous on that domain, but \(u'|_J\) is not.  Thus,
on the transverse restriction,

\[
 q[u]=q_{\rm bulk}[u]+(u'|_J)^\dagger Z(u'|_J)
\]

is not a closed quadratic form on the Gate-758 form domain.

Simply declaring an \(H^2\) domain does not fix this: variation of the
normal-derivative boundary functional introduces independent
\(\delta u'|_J\) data, while the original connection-continuity and
Kirchhoff conditions already constrain \(u|_J\) and the conormal flux.
One must say which boundary polarization or extra variable absorbs the new
variation.  Different choices give inequivalent self-adjoint extensions.

This is why a matrix of coefficients and an opaque `jump_map_id` are not an
operator definition.

## 5. Minimally sufficient missing datum

There are two honest completion routes.

### A. Strict-graph boundary-phase-space completion

For every junction representation, serialize an explicit relation

\[
 A_Z q+B_Z\pi=0,
 \qquad
 \operatorname{rank}(A_Z,B_Z)=n,
 \qquad
 A_ZB_Z^\dagger=B_ZA_Z^\dagger,
\]

where \(q\) is the ordered connection trace and \(\pi\) the ordered outward
conormal field strength.  The construction must state whether a boundary
jet/auxiliary field is present, how it is integrated, and why the relation
retains the declared diagonal Standard-Model connection rather than a
sheared replacement.  It must then give the compatible domains for
\(A_5,c,\bar c\) and the Nakanishi--Lautrup field and prove BRST
intertwining and unphysical-mode cancellation.

### B. UV-defect completion

Specify the actual smoothing geometry, a gauge-covariant link or unified
collar group, all profiles and thickness scalings, the higher-derivative or
classical counterterm tower and the order of limits.  This is a successor
theory, not a regulator already forced by the current metric-bundle data.
Because it introduces finite support connecting the two sides, the Higgs
firewall must be re-audited in that UV completion.

Either route can in principle work.  Neither is fixed by the thirty normal
coefficients.

## 6. Shortest decisive calculation

Do **not** build the full nineteen-generator gauge engine next.  First use
one shared charged or non-Abelian two-edge sector with one nonzero
off-diagonal \(Z_{wH}\), and require all of the following at once:

1. the finite regulator is local in its declared theory and exactly BRST
   invariant;
2. its quadratic operator is positive and self-adjoint;
3. its zero-thickness transfer has
   \(\partial T_0/\partial Z_{wH}\ne0\), so the coefficient is not erased;
4. two preregistered smooth profiles give the same \(T_0\); and
5. the limit retains the original diagonal connection trace, adds no light
   boundary mode and gives exact longitudinal--\(A_5\)--ghost cancellation.

The calculation is only a \(2\times2\) edge problem plus its BRST quartet.
The theorem in Section 2 rules out treating the literal positive collar as a
finite transverse-vector jump; it does not by itself decide whether the
whole quartet retains \(Z_{wH}\) through an \(A_5\) trace.  The finite-width
cross-edge construction in the frozen field content fails item 1.  A new
boundary-phase-space or UV-defect proposal must therefore be supplied before
the full test can pass.

## 7. Simple verdict

The normal coefficients are allowed symbols, but they are not yet physical
knobs of a defined operator.  The obvious smoothing erases their
normal-derivative effect on transverse vectors, can retain an \(A_5\)-trace
kinetic term in broken sectors, and asks for an extra bridge when a nonzero
short--long block is included.  The card does not state how these pieces are
assembled into one BRST operator.  This is an under-specification of Card A
and a no-go for the naive **cross-edge** collar, not a no-go for all possible
successor geometries.

Consequently the gauge/ghost engine, the full Wilson potential and Gate 761
re-entry remain unlicensed.
