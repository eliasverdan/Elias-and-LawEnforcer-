# Gate 761B induced-bundle category and Wilson-closure audit

Date: 2026-09-01  
Status: **noncanonical successor audit**  
Canonical/frozen files changed: none  
Decision code: `761B-INDUCED-SECTOR-NOT-TOPOLOGY-COMPLETE__RETAIN-AS-BACKGROUND-ONLY__MOVE-TO-FAITHFUL-QUOTIENT`

## 1. Question and answer

The preregistered Fork-I test asked whether the vertical-frame bundle

\[
 P=P_\Delta
\]

could be used as the complete gauge-bundle category, rather than merely as
one economical carrier on the physical background.  It cannot.

The induced construction is functorial under geometric spin/time-oriented
gluing with compatible product collars.  Gauge theory, however, must also
allow clutching by gauge transformations which are not derivatives of a
spacetime-frame gluing.  An explicit large-gauge mapping torus produces an
allowed weak-instanton bundle which is not the induced vertical-frame bundle.
The same example shows that the induced-only category omits the unit weak
instanton sector used by the triality anomaly test.

The exact disposition of the three preregistered tests is therefore:

| Fork-I test | result |
|---|---|
| closed under strictly geometric induced-bundle gluing | **PASS** with compatible spin/time/product-collar data |
| closed under the gauge mapping tori required by the quantum theory | **FAIL** |
| contains independent unit `SU(2)_L` instanton sectors | **FAIL** |
| `2 pi` Wilson closing map on the homogeneous liftable computation sector | **CONDITIONAL PASS** |
| `2 pi` Wilson closing map on every topology-general bundle/domain | **NOT DEFINED** |

Thus Fork I remains useful as the least background used for the flat Wilson
potential, but it cannot be promoted to the full nonperturbative bundle sum.
The no-fit decision rule sends the global anomaly problem to Fork II.

## 2. Explicit mapping-torus counterexample

Take

\[
 X=S^3\times S^1.
\]

This spin four-manifold is parallelizable.  With the product time line and
product metric, `TX`, `Sym^2 T^*X`, its DeWitt definite summands and the
chosen induced compact frame bundle are all trivial.  In particular, the
standard induced `SU(2)_L` factor of `P_Delta(X)` has

\[
 c_2\bigl(P_\Delta|_{SU(2)_L}\bigr)=0.                       \tag{1}
\]

Now choose a map

\[
 u_n:S^3\longrightarrow SU(2)_L,
 \qquad \deg u_n=n,
\]

using `pi_3(SU(2))=Z`.  Start with the trivial bundle on
`S^3 x [0,1]` and identify its ends by

\[
 (x,1,h)\sim(x,0,u_n(x)h).                                  \tag{2}
\]

Equation (2) is the ordinary mapping-torus/clutching construction.  The
Chern--Simons transgression formula gives

\[
 \int_{S^3\times S^1}c_2(P_n)=n                              \tag{3}
\]

up to the common orientation sign.  For `n != 0`, `P_n` is not isomorphic to
the induced bundle in (1).  Embedding `SU(2)_L` into the faithful
Pati--Salam or junction group turns `P_n` into a legitimate bundle of the
two-domain gauge theory without changing this conclusion.

This one construction proves two separate points.

1. Cutting `P_n` at one value of the circle gives a trivial bundle on a
   cylinder, but gluing it back by the allowed large gauge map `u_n` leaves
   the induced-only class.  Hence that class is not closed under gauge
   mapping tori.
2. `n=1` is the unit weak-instanton sector.  It is precisely the sector in
   which the mixed `SU(2)_L^2-Z9` phase distinguishes one family from three.
   Removing it would evade the anomaly question by restricting backgrounds,
   rather than solve it.

No observed quantity, coefficient or desired anomaly sign enters this
counterexample.

## 3. What remains valid about vertical-frame reuse

The result does not retract `E4-VFHOME`.  That statement says that, after a
compact reduction is chosen, the metric section supplies one economical
bundle carrier `P_Delta` and a compatible product lift on the live spin
background.  It does not say that every physical gauge bundle is of that
form.

Accordingly, vertical-frame reuse may still do three honest jobs:

1. provide the background carrier for the flat/homogeneous Wilson-potential
   calculation;
2. explain why the Pati--Salam faithful quotient is geometrically available;
   and
3. furnish a reference lift and reference Pfaffian orientation.

It may not remove the other topological sectors from an unconditional gauge
path integral or global-anomaly statement.

## 4. The `2 pi` Wilson closing map

In the fixed spinor convention the long Wilson action is

\[
 U_\theta=\exp[-\theta\Gamma_4\Gamma_5/2],
 \qquad U_{2\pi}=-1.                                         \tag{4}
\]

On the trivial/homogeneous long-edge background, choose a collar coordinate
`y` and a fixed profile `f(J)=0`, `f(L)=1`.  Then

\[
 g_\theta(y)=\exp[-\theta f(y)\Gamma_4\Gamma_5/2]            \tag{5}
\]

is an explicit path of gauge transformations.  At the junction it is the
identity; at the far end, `g_(2 pi)=-1` lies in the preserved `Spin(4)` and
therefore preserves both endpoint projectors.  Equation (5) supplies the
closing automorphism used by the homogeneous liftable determinant.  The
available twelve-fundamental mod-two count has already found no covering
obstruction to it.

For a general nontrivial `G_H` bundle, the intermediate noncentral elements
in (5) are not automatically global sections of `Ad P`.  A global version
requires a reduction/trivialization carrying the selected Higgs direction,
and its action on the doubled graph domain must be specified.  Thus (5) is a
conditional computation-sector pass, not a topology-general Pfaffian
orientation theorem.

This distinction is harmless for computing a potential around the declared
flat background.  It is load-bearing for an unconditional statement about
all bundles.

## 5. Forced next fork

The global completion must now use the topology-general faithful joint group

\[
 \widehat{\mathcal G}_J=
 {H\times\mathbb Z_{9,b}\over
  \langle(c_3^{-1},b^3)\rangle}.                             \tag{6}
\]

This move adds no continuous fit parameter.  It acknowledges the ordinary
topological sectors already present in a nonperturbative gauge theory.  It
does, however, expose discrete UV data which the parent metric bundle has not
derived:

1. the genuine magnetic/dyonic line lattice;
2. the discrete theta/quadratic-refinement representative;
3. the correlated colour-centre/triality obstruction classes admitted in
   the bundle sum;
4. their two-edge junction gluing; and
5. one regulator representation and eta/counterterm convention.

The next no-fit selector is not phenomenology.  Enumerate these finite
choices and require one choice to extend simultaneously through both edge
groups, the central Wilson closing relation, a common local regulator and
the zero local-inflow condition.  If exactly one survives, the global datum
has been derived within the successor.  If several survive, the programme
must report a discrete theory choice rather than disguise it as a prediction.

## 6. Hard stopping line

\[
 \boxed{\text{Fork I fails as a complete bundle category.}}              \tag{7}
\]

\[
 \boxed{\text{Fork I remains valid as the homogeneous reference sector.}} \tag{8}
\]

\[
 \boxed{\text{Unconditional triality/eta closure must proceed through Fork II.}} \tag{9}
\]

This is a structural exclusion, not a bad numerical outcome and not a fit.
It prevents the programme from obtaining proton protection by silently
discarding the very gauge backgrounds on which the global symmetry has to be
tested.
