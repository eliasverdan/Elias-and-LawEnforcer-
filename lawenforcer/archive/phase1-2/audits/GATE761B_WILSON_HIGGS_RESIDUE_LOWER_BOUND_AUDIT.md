# Gate 761B Wilson-Higgs kinetic-residue lower-bound audit

Date: 2026-09-01  
Status: **noncanonical Route-H classical action input to H6 pass; H6 as stated remains open**  
Canonical/frozen files changed: none  
Decision code:
`761B-ROUTEH-CLASSICAL-ACTION-INPUT-TO-H6-PASS__FULL-RENORMALIZED-H6-OPEN`

## 1. Hard result

Conditional on the preregistered large-`W` family and the current point-defect
Route-H action, the Wilson-line Higgs has a strictly positive,
`W`-independent **classical** kinetic lower bound.  In the frozen
vector-cocharacter angle `theta_f`,

\[
 {1\over2}{\zeta_H(W)\over L^2}(\partial_\mu\theta_f)^2,
 \qquad
 \boxed{\zeta_H^{\rm tree}(W)\ge 2k_H=2}
 \quad(W\ge W_0),                                           \tag{1}
\]

where `k_H=L/g_(H5)^2=1` is the Card's integrated long-edge `Spin(5)`
coefficient.  The factor two is not fitted: the frozen cocharacter is
`M45=sqrt(2)e_H` in the unit-Gram component frame.

This supplies the classical action input to H6.  It does **not** close H6 as
registered in the uniform-response theorem, because that hypothesis concerns
the full renormalized physical residue.  In particular, this audit does not
prove a regulator-independent BRST-quotient two-point function or a uniform
lower bound after quantum wave-function renormalization.  It also does not
close H2, H3 or H5.  No Wilson potential or Higgs mass is thereby licensed.

## 2. Why the short high-scale edge cannot erase the residue

Let `H=e_H=M45/sqrt(2)` be the unit-Gram long-edge generator and write the
physical holonomy component as

\[
 \Theta_H=\int_0^L A_5^Hdy=\theta_e=\sqrt2\,\theta_f.       \tag{2}
\]

The current Route-H domain has three exact properties.

1. `Ad(exp(theta_f M45))H=H` for every angle.
2. `H` is orthogonal to the allowed junction algebra and to the long-far
   `Spin(4) x U(1)_X` algebra.  It is a broken `A_mu` direction at both ends.
3. The **full lifted normal action forms** and their conormal shears annihilate
   `H` at both endpoints.  The two named Higgs coefficients are zero, and the
   representation-block lift has no off-diagonal row into `H`.  (A zero
   diagonal entry alone would not be enough without positivity or this
   row/column check.)  Hence `Q=A_mu+ZE` obeys
   `H dot Q=H dot A_mu`, while `H` is orthogonal to the allowed `j eta`; the
   physical-`Q` conditions therefore force
   `A_mu^H(0)=A_mu^H(L)=0`.

The certificate checks the base endpoint planes, both complete normal action
forms, both shears, positivity of the normal action, the generator Gram, and
the commutator `[M45,H]=0`.  The all-angle statement is algebraic:
`R_theta H=H` implies
`j_theta^T H=j_0^T H` and
`Z_theta H=R_theta Z_0 H=0`.  A 33-angle scan is retained only as an
implementation regression, not as the proof for every angle.

At quadratic order about an arbitrary background on the registered Cartan
Wilson path `A5=(theta_f/L)M45`, ad-invariance gives

\[
 \langle H,[H,A_\mu]\rangle=0.
\]

Therefore the `H` projection of the integrated field strength is

\[
 \int_0^L F_{\mu5}^Hdy
 =\partial_\mu\Theta_H-A_\mu^H(L)+A_\mu^H(0)
 =\sqrt2\,\partial_\mu\theta_f.                             \tag{3}
\]

No adjustment of the short-edge fields or of the other **linearized** long-edge
components can change (3).  This statement is about the tangent quadratic
form.  It does not by itself control nonlinear finite excursions away from
the Cartan path or a finite-width defect whose parallel transporter contains
the Wilson field.

## 3. Sharp variational bound

To keep the normalization explicit, define the raw component quadratic form

\[
 Q_H:=\int_0^L B_H|F_{\mu5}^H|^2dy,
 \qquad S_H={1\over2}Q_H,                                    \tag{4}
\]

where the second relation is the Card's Yang--Mills action convention.  With
positive density `B_H=k_H/L`, Cauchy--Schwarz gives

\[
 \begin{aligned}
 Q_H
 &\ge {B_H\over L}\left|\int_0^L F_{\mu5}^Hdy\right|^2\\
 &= {2k_H\over L^2}|\partial_\mu\theta_f|^2,\\
 S_H&\ge {k_H\over L^2}|\partial_\mu\theta_f|^2
 ={1\over2}{2k_H\over L^2}|\partial_\mu\theta_f|^2.       \tag{5}
\end{aligned}
\]

Thus the H6 convention gives `zeta_H^tree >= 2 k_H`; there is no hidden
factor of two.  This survives the **full classical `F_(mu5)` Schur
minimization** over compatible `A_mu` profiles: the fixed integral cannot be
changed, the invariant bulk metric orthogonally splits `H` from the other
generators, and every remaining bulk or boundary quadratic term lies on the
positive health cone.  The other fields can add nonnegative action but cannot
cancel the `H` projection.  In the registered `H` channel the boundary action
vanishes, so the constant field-strength profile saturates the bound.  The
certificate independently checks the sharp raw-form inequality on meshes
from one to 64 cells.

This minimization is performed on the gauge-invariant physical action before
gauge fixing.  BRST-exact modes have zero gauge-invariant field strength and
cannot screen (3); ghosts and the auxiliary `B` field are not negative-energy
classical competitors.  A statement about the renormalized, gauge-independent
two-point residue still requires the missing non-Abelian Ward/Slavnov--Taylor
and common-regulator construction.

The large-`W` sidecar fixes `L` and every integrated bulk gauge coefficient,
including `k_H`.  Thus (5) is uniform when the short edge shrinks.  It does not
rely on the contested scaling of high-edge fermion contacts or Majorana
blocks.

## 4. Meaning for Higgs insulation

At tree level this rules out one dangerous failure mode: leading canonical
normalization cannot turn an `O(L^-2)` Wilson curvature into a
positive-power-`w` Higgs mass merely because the **classical** Higgs residue
collapses.  The long carrier itself provides a fixed amount of kinetic norm.

It does **not** establish that the Wilson curvature is `O(L^-2)`.  That still
requires the complete response-decoupling assumptions:

- H2: passivity of every complete canonically normalized gauge and fermion
  response;
- H3: a quantified uniform large-`W` response limit;
- H5: one coherent residual/cap/Pfaffian prescription; and
- the common relative determinant and non-Abelian Ward theorem.

Nor does (1) exclude a large negative quantum correction to the residue in an
uncontrolled strongly coupled completion.  At leading one-loop order, using
the positive tree residue for canonical normalization is the standard
perturbative organization, but H6 as a nonperturbative or all-orders statement
needs a renormalized physical two-point-function bound.

## 5. Naturalness and scope

The result is structural and no-fit.  It uses only the already-fixed long
action coefficient, the already-fixed Wilson cocharacter and the already-
declared endpoint subspaces.  It adds no scalar, boundary coefficient,
counterterm or observed datum.  The Higgs remains the long-edge `A_5`/metric-
section holonomy.

The result would fail if a successor released the Wilson-generator `A_mu`
trace at an endpoint, inserted a finite Wilson-carrying collar, added an
indefinite or mixing quadratic sector outside the registered positive action,
changed the cocharacter normalization with `W`, made `k_H` vanish, or produced
an uncontrolled renormalized kinetic cancellation.  None occurs in the
current classical point-defect large-`W` family, but the nonlinear/collar and
quantum items are beyond the present free-flat regulator theorem.

Executable check:
`GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_CERTIFICATE.py`.
