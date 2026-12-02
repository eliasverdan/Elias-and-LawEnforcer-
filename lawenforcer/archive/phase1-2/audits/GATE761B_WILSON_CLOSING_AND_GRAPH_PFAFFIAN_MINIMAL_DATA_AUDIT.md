# Gate 761B Wilson closing and graph-Pfaffian minimal-data audit

**Date:** 2026-09-01  
**Status:** noncanonical successor audit; no canonical or frozen file changed  
**Rule:** use the inherited two-edge spectrum, faithful bundle category and
Card-A coefficients; add no spectator, fitted coefficient, Chern--Simons
repair or chosen anomaly-cancelling phase  
**Companion certificate:**
`audits/GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_CERTIFICATE.py`

## 1. Hard verdict

One formerly open item can be constructed exactly.  On the trivial/liftable
Wilson slice, the `2 pi` path has a coefficient-free long-edge closing gauge
map.  It is the identity at the junction, is the central element `-1` on a
long Spin(5) spinor at the far end, and is the identity in the vector/adjoint
representation.  Its particle--hole double is compatible with the registered
Real map.  Therefore it closes every **zero-thickness, homogeneous endpoint
relation of the stated form**.

This does not yet orient the physical graph Pfaffian.  The current files do
not serialize a regulated doubled graph operator, its actual trace/jump
domain, a topology-general Wilson closing section, or the face/corner data of
the six-dimensional mapping torus.  They also store regulator signs and zero
eta/CS labels without storing the regulator representation or faithful-
quotient quantization law that would give those labels physical meaning.

The result is therefore

\[
 \boxed{\text{flat/liftable }2\pi\text{ closing map: PASS}}
\]

and

\[
 \boxed{\text{graph Pfaffian holonomy: REDUCED TO A MOD-2 INDEX,
 BUT NOT EVALUABLE FROM THE SERIALIZED DATA}.}
\]

This is a data-sufficiency no-go, not a no-go for the successor theory.  No
new continuous fit parameter is forced.  The missing objects are principally
operator-domain, bundle and quantized regulator data.

| target | verdict |
|---|---|
| all-bundle four-dimensional joint gauge--triality anomaly | **PASS; zero** by the faithful-joint-quotient audit |
| explicit `2 pi` closing map on the trivial/liftable long-edge Wilson slice | **PASS** |
| compatibility with the high edge, junction value, far projectors, Spin(5) Real map and Nambu double | **PASS** |
| closure of the ideal zero-thickness endpoint algebra | **PASS, conditional only on the stated local support rule** |
| closure of an actual finite-contact regulated graph domain | **NOT EVALUABLE; that domain is absent** |
| extension of the displayed closing map to every admitted nontrivial bundle | **NOT EVALUABLE; no global Wilson reduction/section is supplied** |
| reduction of Pfaffian sign holonomy to spectral flow/mod-two index | **PASS formally** |
| numerical or topological value of that six-dimensional relative/cornered index | **NOT EVALUABLE** |
| full complex eta phase and five-dimensional parity representative | **NOT EVALUABLE** |
| additional continuous anomaly-matching coordinate | **NONE REQUIRED** |

## 2. The closing map that is actually forced on the flat Wilson slice

Use the registered Spin(5) matrices and put

\[
 K_{45}=\Gamma_4\Gamma_5,\qquad K_{45}^2=-1.
\]

Let `y in [0,L]` increase from the shared junction to the long far end.  For
the `2 pi` Wilson shift define

\[
 C_H(y)=\exp\!\left[-\pi {y\over L}K_{45}\right],
 \qquad C_w=1.                                                \tag{1}
\]

Then

\[
 C_H(0)=1,\qquad C_H(L)=-1                                  \tag{2}
\]

on a Spin(5) spinor.  The same group path is a rotation through
`2 pi y/L` in the vector `4--5` plane, so its far value is `+1` on the gauge
field and on every adjoint component.  At `y=L`, `-1` lies in the preserved
Spin(4) subgroup.  It is also a legitimate element of the faithful long group

\[
 G_H={SU(3)_c\times Spin(5)\times U(1)_x\over\mathbb Z_6};
\]

the quotient relation merely gives it an equivalent correlated colour--U(1)
representative.  It need not be the identity element to be an allowed far
boundary gauge transformation.

Equation (1) gauges the constant `2 pi` Wilson connection back to the zero
connection on the open interval.  It has three useful endpoint consequences.

1. The high edge is untouched.
2. Every junction kinetic, Dirac-bridge and Majorana contact is untouched
   because the long transformation equals the identity exactly at `J`.
3. Every homogeneous long far projector is unchanged because its spinor
   action there is the scalar `-1`; its vector/adjoint action is already `+1`.

Thus the closing does not depend on the numerical Card matrices and does not
use observed data.

On the particle--hole doubled bundle set

\[
 \widehat C_H(y)=
 \begin{pmatrix}C_H(y)&0\\0&\overline{C_H(y)}\end{pmatrix}.   \tag{3}
\]

For canonical Nambu exchange `X`,

\[
 X\widehat C_H(y)^*X=\widehat C_H(y).                         \tag{4}
\]

After the registered partial particle--hole conversion `S`, the all-left
closing is `S widehat C_H S^{-1}`.  At both endpoints it reduces to the same
scalar values as (2), so no relative phase of `M_hh`, `M_hl`, `M_ll` or
`lambda_ell` is selected.

The companion certificate verifies (1)--(4), both far projectors and the
partial-Nambu endpoint congruence.  Its maximum residual is
`2.6470882081092774e-16`.

## 3. What this does and does not prove about the domain

Let `L_theta` denote a hypothetical local zero-thickness Lagrangian relation
in the doubled Dirac Green trace space, built from the frozen endpoint
projectors and contacts supported exactly at `J`.  Equations (1)--(4) imply

\[
 \widehat C\,L_{2\pi}=L_0.                                   \tag{5}
\]

This is a genuine endpoint-algebra result.  It removes the need to guess a
separate finite matrix at `theta=2 pi`.

It is not the still-missing operator statement

\[
 \widehat C\,\operatorname{Dom}{\mathscr A}_{2\pi}
 =\operatorname{Dom}{\mathscr A}_0,                           \tag{6}
\]

because no `Dom A_theta` has been serialized.  In particular, Card A stores
the strings `synthetic-nambu-domain-v1` and `synthetic-local-jump-v1`, not the
trace operator and graph relation they name.

The distinction becomes load-bearing for a finite-thickness contact.  Away
from `J`, (1) is not the identity.  A regulated high--long bridge spread over
a collar is gauge covariant only if it includes the corresponding parallel
transport/Wilson link.  Two contact smoothings with the same zero-thickness
matrix need not have the same eta representative.  The current Card has
`profile_id=null`, `thickness_over_L=null`, no limit order, and an unchecked
normal-derivative reduction.  Therefore (5) cannot be promoted to (6) by
naming the regulator.

There is a second, independent global qualification.  On a nontrivial
principal `G_H` bundle, a gauge transformation is a section of its adjoint
bundle.  Formula (1) uses a fixed `K_45`.  It is globally defined only after a
compatible Wilson/Higgs direction, equivalently an appropriate reduction or
section of the associated `Spin(5)/Spin(4)` bundle, has been supplied.  The
faithful-joint-quotient audit defines the allowed bundle category, but it does
not supply that section or a closing automorphism on every object of the
category.

## 4. Exact reduction to the missing computation

Suppose the missing construction supplies a Riesz-continuous real Fredholm
family

\[
 \mathscr A_\theta,\qquad
 \operatorname{Dom}\mathscr A_\theta,\qquad 0\leq\theta\leq2\pi,
\]

and an actual closing automorphism satisfying (6) and

\[
 \mathscr A_{2\pi}=\widehat C^{-1}\mathscr A_0\widehat C
\]

in one fixed convention.  Form

\[
 \mathscr B_{\widehat C}=\partial_\theta+\mathscr A_\theta   \tag{7}
\]

with the closing condition

\[
 \Psi(2\pi)=\widehat C^{-1}\Psi(0).                          \tag{8}
\]

For a closed five-dimensional operator this would be the Dirac operator on
its six-dimensional mapping torus.  For the present graph it is a **relative,
cornered** problem because the two interval caps, the common junction and
their products with the Wilson circle remain as faces/corners.

Once (7)--(8) are Fredholm with compatible Real structure, the sign question
is exactly

\[
 w_1(\operatorname{Pf})(S^1_\theta)
 =\operatorname{SF}_{\widehat C}(\mathscr A_\theta)\pmod2
 =\operatorname{ind}_2(\mathscr B_{\widehat C}).              \tag{9}
\]

Thus the target is no longer vague: compute one relative/cornered mod-two
index on generators of the allowed graph configuration space.  The full
complex holonomy additionally needs the exponentiated reduced eta invariant
and the same five-dimensional parity/CS representative used by the regulator.
The determinant-line holonomy and gluing framework is the point of
[Dai--Freed](https://arxiv.org/abs/hep-th/9405012); families with boundaries
require an actual spectral section/taming when the boundary family is not
invertible, as reviewed in
[Spectral Sections](https://arxiv.org/abs/2008.04672), and cornered family
index theory contains further face/corner data
([Bunke](https://arxiv.org/abs/math/0201112)).

Equation (9) is a reduction, not a value.  The facts that `det(-I_4)=+1`, that
there are twelve long Spin(5) fundamentals, and that the cover-level USp(4)
Witten character vanishes are encouraging necessary checks.  None determines
the K-class of the graph boundary condition or the regulator/corner
correction, so none may be substituted for (9).

## 5. The dimensional ledger: what is already closed

| layer | geometric object | present status |
|---|---|---|
| local four-dimensional fixed-point anomaly | endpoint anomaly polynomial | **zero separately** |
| global anomaly of the four-dimensional junction chiral measure | five-dimensional endpoint mapping torus `Y_gamma` | **zero on every `H x Z3` bundle** |
| parity-odd definition of a five-dimensional edge determinant | five-dimensional eta/CS representative fixed by a regulator | **not selected by an actual regulator** |
| sign holonomy of the five-dimensional graph Pfaffian | six-dimensional graph mapping torus `Z_gamma` with faces and corners | **reduced by (9), not evaluated** |
| full complex graph phase | reduced eta plus local/face/corner terms in the same convention | **not evaluated** |

The faithful-joint-quotient result closes the second row.  It does not imply
the fourth row: `Omega_5` of a four-dimensional endpoint theory and the
relative/cornered index of a loop of five-dimensional graph operators are
different problems.

## 6. Why the current serialized data cannot determine (9)

An index is attached to an elliptic/Fredholm operator and its domain, not to a
list of determinant magnitudes.  The present Card contains:

- prose endpoint projectors and a `green_form` label;
- matched kinetic, bridge and Majorana matrices;
- regulator mass **signs**;
- zero branch integers and zero numerical CS entries; and
- opaque strings for the Nambu domain, jump map, orientation, quotient lift
  and CS normalization lattice.

It does not contain:

- the doubled first-order graph differential operator and Hilbert bundle;
- executable trace maps and the signed Green form on both incident edges;
- the Lagrangian/self-adjoint junction relation including all contacts;
- the finite-contact gauge-covariant profile and its zero-thickness limit;
- the regulator fields/representations/multiplicities that induce the eta
  representative;
- a Wilson section and (1) on nontrivial bundles;
- a collar-product metric, induced face operators, corner domains or kernel
  tamings/spectral sections; or
- generators and transition functions for the cornered mapping tori on which
  (9) is to be evaluated.

Consequently there is no mathematical object to which `ind_2` can presently
be applied.  Assigning zero to the stored eta/CS placeholders does not repair
this: different quantized invertible phases or domain Maslov classes can have
the same local anomaly polynomial and the same positive determinant
magnitude.  Choosing among them after inspecting the desired sign would be a
new UV choice forbidden by the no-fit rule.

The neutral magnitude certificates, including any eventual all-`q` no-zero
certificate, solve a different problem.  They test a fixed flat response
matrix.  They neither construct the global graph family nor include the
closing action, background bundles, regulator and corner correction in (9).

Nor can the older `Cl(7,7)`/post-GHP pathwise spectral section be copied into
this slot.  The Real-inheritance audit already shows that its manifold,
bundle, field support, projectors and regulator differ from the two-edge
physical problem.  It supplies a spinor-level Real seed, not the domain class
or corner taming required by (7)--(10).

## 7. Minimal re-entry tuple

No further charge-table calculation is needed.  A minimally sufficient input
is the following tuple, supplied before evaluating its sign:

\[
 \mathfrak P_{\rm graph}=
 (P_w,P_H,P_J,\Phi_w,\Phi_H;
  E^{\rm dbl},\mathscr A_\theta,\mathcal L_\theta;
  \widehat C;\mathcal R;\mathcal T_{\partial,\corner}).        \tag{10}
\]

It must contain:

1. **Bundle/Wilson data.**  Concrete objects in the already admitted
   topology-general bundle category, the associated doubled fermion bundles,
   a global Wilson direction/reduction, and the transition functions of the
   `2 pi` closing mapping torus.
2. **Operator/domain data.**  The first-order high and long Dirac expressions,
   outward-normal Green forms, trace maps, all far projectors, and one explicit
   maximal-isotropic junction relation containing the junction kinetics,
   five charged bridges, full neutral Nambu/Majorana block and the Route-H
   connection `Q_J=q_J+ZE_J`.
3. **Analytic data.**  Strong ellipticity/Fredholmness and Riesz-continuity in
   `theta`.  A uniform physical gap is additionally needed if the Pfaffian is
   to remain a nonzero Wilson-potential integrand; it is not a substitute for
   the index computation.
4. **Regulator data.**  One gauge/Real/triality-covariant finite-contact or
   equivalent UV regulator, including representations, multiplicities, mass
   signs, parallel transport through the contact, limit order and the induced
   faithful-quotient eta/CS quantization class.
5. **Face/corner data.**  Product collars and orientations, induced boundary
   operators on every face, and a regulator-induced spectral section/taming
   or kernel Lagrangian wherever invertibility fails, together with its gluing
   and Maslov correction.
6. **Index generators.**  A generating set of Wilson, gauge and triality loops
   in the graph configuration space and an evaluation of (9), followed by the
   complex eta character in the identical convention.

## 8. Naturalness classification

| missing item | kind | fit status |
|---|---|---|
| global bundle and Wilson reduction/section | topology plus dynamical field configuration | **not a fitted coefficient** |
| exact trace/Green/junction domain | structural UV/operator datum | **not continuous matching if derived before the calculation** |
| regulator representation and multiplicities | discrete field-content choice | **not a fit; must be action-derived** |
| effective CS/eta representative | quantized integer/torsion datum | **not a fit; cannot be chosen to cancel the answer** |
| corner spectral section/taming | auxiliary/domain datum; changes carry discrete index/Maslov information | **not a phenomenological fit; must come from the same regulator/domain** |
| reference Pfaffian orientation at one base point | one sign convention | **not physical fitting** |
| proof of a uniform gap | theorem/health condition | **not an input** |
| finite contact thickness retained physically | continuous UV length | **would be a new parameter and is disallowed here; use a controlled regulator limit** |

So this route remains natural in a limited but important sense: nothing in
the remaining Pfaffian calculation asks for a measured mass, mixing angle or
baryon bound.  What it asks for is a more complete successor theory.  Its
answer may be `+1` or `-1`; the no-fit discipline requires accepting that
answer rather than stacking a compensating phase afterward.

## 9. Machine certificate and provenance

The companion pure-Python certificate exits zero with
`PASS_OBSTRUCTION_CERTIFIED`.  It checks:

- the explicit Spin(5) path (1), including spinor `-1` and vector `+1` at the
  far end;
- far-projector, Spin(5)-Real, Nambu and partial particle--hole covariance;
- the presence of the already stored regulator signs, zero branch integers
  and zero numerical CS entries; and
- the exact opaque/null Card fields that prevent evaluation of (9).

It does not assign an eta phase, manufacture a domain or compute an index.

| file | SHA-256 |
|---|---|
| `audits/GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_CERTIFICATE.py` | `40E806B48AA9DE12522A55DC758AF9BD7F34D353A6F85ED974C66C2FD88D33B4` |
| `audits/GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md` | `1B1E8E4E4EACD71EDBD031D44A028A432B8F64172571AB641B5A98D0D81628D0` |
| `audits/GATE761B_GLOBAL_TRIALITY_MAPPING_TORUS_AND_INFLOW_AUDIT.md` | `F1DC91C47AE4FC6D473C918B03A811A1A412E1060A3729F603278575CAB563C1` |
| `audits/GATE761A_TWO_EDGE_REAL_MAJORANA_AND_PFAFFIAN_LINE_AUDIT.md` | `7E75EA3D6D8E62C5BF15F2DC0062E612BBABAA04CCF03EF8145BA6E1A7B62FF8` |
| `audits/GATE761A_QZERO_NEUTRAL_NAMBU_RESPONSE_DERIVATION.md` | `B89BBF1ACC420CF04210A2C7DB64BB14F0B45BC8B636FC23D8687C2A29F43939` |
| `audits/GATE761A_QMINUS1_CLOSED_QUADRATIC_FORM_DOMAIN_MAP.md` | `FA8CF7EAB9C7FA7CE97E29F401F1757CF217C19B35A02B79D1C216D8120D7359` |
| `audits/GATE761A_FULL_FERMION_SCHUR_DERIVATION.md` | `8CF0AF1ED386A0627773C2F51D4D4ED6A223D3F61ED09505056886052973918A` |
| `audits/GATE761B_FULL_WENTZELL_BFV_OPERATOR_AUDIT.md` | `6B27648F4A574804D0A727B44D594B8CBA71D3D8B3D070CC27D20A2F7497833F` |
| `audits/GATE761A_SYNTHETIC_VALIDATION_CARD.json` | `B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65` |

The audit file's own hash is intentionally not embedded in itself; compute it
after any review edit.
