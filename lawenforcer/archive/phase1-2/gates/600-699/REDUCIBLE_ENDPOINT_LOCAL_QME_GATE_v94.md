# Gate 698: reducible benchmark endpoints -- local generic completion and endpoint BV/QME (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-22  
**Depends on:** Gate 604, Gates 693, 695 and 697; `E1-PHYS`,
`E3-ONE16`, `S4-MICRO`, `S14-BVMIX`, `S16-LCQME`

## 0. Question and disclosed scout

Gate 697 constructed an all-orders formal local BV/QME algebra for the
fixed-metric, dimension-at-most-four Pati--Salam Yang--Mills--matter theory,
but its cited Adler--Bardeen theorem was stated only on the generic regular
on-shell stratum.  The two backgrounds actually used by the benchmark are
not in that stratum:

\[
 A_W,\qquad A_\sharp=A_W+\frac12\Theta_L,
 \qquad h_W=13,\qquad h_\sharp=10.
\]

Both have continuous stabilizers.  This gate asks the narrow next question:

> Does the **endpointwise compact-support local QME** extend to
> \(A_W\) and \(A_\sharp\), even though a canonical relative orbit measure
> and cross-stratum determinant do not?

The disclosed scout proposes a local generic-completion argument.  Around
any sufficiently small causal diamond, alter Yang--Mills initial data only in
a disjoint spatial ball.  Choose the alteration so its holonomy has zero
infinitesimal centralizer.  The Yang--Mills development is then regular and
generic but, by finite propagation, has exactly the same background germ in
the original diamond.  Gate 697 supplies one locally covariant anomaly-free
scheme on that generic completion.  Naturality and diagonal locality would
then force the anomaly germ at the reducible endpoint to vanish too.

This is not a continuity argument through the singular solution stratum.
The completion and locality lemmas must be proved.  A citation to the generic
theorem alone is an automatic failure.  The certificate may refute every
scout claim.

No Gate 698 record or Script 698 existed when this registration was frozen.

## 1. Frozen exits

- **EXIT E -- endpoint local QME.**  A local generic-completion theorem and
  anomaly-naturality proof extend the Gate-697 scheme to both \(A_W\) and
  \(A_\sharp\), endpoint by endpoint.  The local quantum BV differentials
  \(q_W,q_\sharp\) are nilpotent and define \(H^0(q_*)\) local nets.  No
  cross-stratum comparison, determinant, orbit measure or state follows.
- **EXIT W -- flat endpoint only.**  The argument closes at \(A_W\) but a
  curvature, regularity or hyperbolicity obstruction prevents it at
  \(A_\sharp\).
- **EXIT C -- conditional endpoint extension.**  Compact-support
  irreducibility and the one-loop current test hold, but generic completion,
  regularity, locality or the all-orders anomaly transfer remains unproved.
- **EXIT O -- endpoint local obstruction.**  A compactly supported
  stabilizer, loss of causal Green maps, a nonzero local anomaly, or failure
  of the local BV/QME construction obstructs at least one endpoint.
- **EXIT T -- transported cross-stratum quantum theory.**  EXIT E holds and,
  in addition, a canonical \(A_W\leftrightarrow A_\sharp\) algebra transport,
  residual orbit half-density and relative amplitude are constructed.
- **EXIT X -- certificate failure.**  A frozen dependency, geometry,
  completion, source-scope, locality, payload or propagation check fails.

The expected exit is E.  It is deliberately endpointwise and local; it does
not discharge Gate 695's cross-stratum residual-measure obstruction.

## 2. Frozen theory and endpoints

Retain exactly Gate 697's positive scope:

1. \(X=\mathbb R_t\times S^3_R/T^*\) with its external round ultrastatic
   metric and fixed spin structure;
2. the faithful compact semisimple Pati--Salam group \(K_\Delta\) and the
   common principal bundle \(P_\Delta\);
3. a dimension-at-most-four, perturbatively renormalizable local
   Yang--Mills--matter action with one or three chiral \(\mathbf{16}\)'s,
   optional vectorlike Dirac \(\mathbf{45}\), anomaly-inert scalars and every
   required locally covariant counterterm;
4. zero background matter, itself a classical solution with no tadpole;
5. retained \(B,c,\bar c\), antifields and the fixed background Lorenz gauge
   \(\xi=1\); and
6. compactly supported local functionals and the algebraic adiabatic local
   net, as a formal series in \(\hbar\) and couplings.

The two endpoint connections are static and Yang--Mills on shell.  Gate 693
proved this directly for

\[
 A_\sharp=A_W+\frac12\Theta_L,
 \qquad F_{A_\sharp}\ne0,
 \qquad d_{A_\sharp}^{*}F_{A_\sharp}=0,
\]

while \(A_W\) is flat.  Gate 693 also supplies the normally hyperbolic
fixed-\(\xi=1\) gauge/ghost calculus at both endpoints.  The negative
sphaleron mode is a global stability issue; it does not destroy local
hyperbolicity or the algebraic QME.

## 3. Exact stabilizers and what they mean

At \(A_W\), the infinitesimal centralizer is

\[
 \mathfrak h_W=
 \mathfrak{s}(\mathfrak u(3)\oplus\mathfrak u(1))
 \oplus\mathfrak{su}(2)_L\oplus\mathfrak u(1)_R,
 \qquad \dim\mathfrak h_W=9+3+1=13.
\]

At \(A_\sharp\), the curvature spans \(\mathfrak{su}(2)_L\), so its
centralizer inside that simple factor is zero:

\[
 \mathfrak h_\sharp=
 \mathfrak{s}(\mathfrak u(3)\oplus\mathfrak u(1))
 \oplus 0\oplus\mathfrak u(1)_R,
 \qquad \dim\mathfrak h_\sharp=10.
\]

These are spaces of globally smooth covariantly constant adjoint sections.
They cause the compact determinant/orbit-volume jump isolated by Gate 695.
They do **not** automatically make the compact-support local gauge algebra
reducible.

## 4. Compact-support stabilizer lemma

**Lemma 698.1.**  Let \(M\) be connected and noncompact, \(A\) a smooth
connection on a compact-group bundle, and
\(\epsilon\in\Gamma_c(\operatorname{ad}P)\).  Then

\[
 d_A\epsilon=0\quad\Longrightarrow\quad\epsilon=0.
\]

**Proof target.**  An invariant positive inner product makes
\(|\epsilon|^2\) constant under parallel transport.  Since a compactly
supported section vanishes at a point outside its support, connectedness and
parallel transport force it to vanish everywhere.  Thus

\[
 \ker d_{A_*}\cap\Gamma_c(\operatorname{ad}P_\Delta)=0,
 \qquad *=W,\sharp.
\]

This removes any need for local ghosts-for-ghosts.  It does not remove the
global residual groups \(H_W,H_\sharp\) from a thermal or Euclidean
pushforward.

## 5. Local generic-completion lemma

Fix \(*\in\{W,\sharp\}\), a point \(x\in X\), and a causally convex diamond
\(\mathcal O\Subset X\) containing \(x\).  Shrink \(\mathcal O\) so there is
a Cauchy slice \(\Sigma_0\), a proper open set \(U\Subset\Sigma_0\), and a
ball \(B\Subset\Sigma_0\setminus\overline U\) with

\[
 \overline{\mathcal O}\subset D(U).
\]

The endpoint initial data in temporal gauge are \((A_*,E_*=0)\).  Choose an
adjoint-valued one-form \(a\) supported in \(B\) and set

\[
 (A_{*,\varepsilon},E_{*,\varepsilon})
   =(A_*+\varepsilon a,0),\qquad 0<|\varepsilon|\ll1.
\]

The Gauss constraint holds identically:

\[
 d_{A_*+\varepsilon a}^{*}E_{*,\varepsilon}=0.
\]

In a trivialization over \(B\), choose the first jets of \(a\) at finitely
many points so the curvature values span the full semisimple Lie algebra
\(\mathfrak k_\Delta\).  By the Ambrose--Singer holonomy theorem the
restricted holonomy algebra of \(A_*+\varepsilon a\) is then
\(\mathfrak k_\Delta\).  Because \(\mathfrak k_\Delta\) has zero Lie-algebra
centre, the infinitesimal holonomy centralizer, hence the stabilizer, is zero.

Local (indeed global, where desired) well-posedness of four-dimensional
compact Yang--Mills gives an on-shell development
\(\widetilde A_{*,\varepsilon}\) on a globally hyperbolic time strip
containing \(\overline{\mathcal O}\).  Uniqueness and finite propagation give

\[
 \widetilde A_{*,\varepsilon}|_{\mathcal O}
 =A_*|_{\mathcal O}
\]

in the common temporal gauge, because the initial data agree on \(U\).
The full-holonomy slice data have no infinitesimal symmetry, so the
development lies on the generic regular Yang--Mills stratum.  This is the
required **generic completion of the endpoint germ**.

The certificate must distinguish this construction from either of the
following invalid substitutions:

- an affine path \(A_W+s(A_\sharp-A_W)\), which is generally off shell; or
- a bare assertion that regular solutions are dense at the singular
  endpoint, with no common germ or causal construction.

## 6. Local anomaly-transfer theorem

Gate 697 fixed one locally covariant renormalization scheme \(T_r\) in which
the interaction anomaly vanishes to all formal orders on generic regular
on-shell backgrounds.  It is one natural scheme, not a separately tuned
scheme for each completion.

The anomaly map \(\mathcal A\) is a natural local field: its support lies on
the total diagonal and its value depends only on a finite background/field
germ at that diagonal.  Let

\[
 \iota_*:(\mathcal O,g,A_*|_{\mathcal O})\hookrightarrow(X,g,A_*),
 \qquad
 \widetilde\iota_*:(\mathcal O,g,A_*|_{\mathcal O})
 \hookrightarrow(\widetilde X,g,\widetilde A_{*,\varepsilon})
\]

be the two background-preserving embeddings.  Local covariance gives the
commuting naturality square

\[
 \iota_*\,\mathcal A_{\mathcal O}
 =\mathcal A_{A_*}\,\iota_*,
 \qquad
 \widetilde\iota_*\,\mathcal A_{\mathcal O}
 =\mathcal A_{\widetilde A_{*,\varepsilon}}\,\widetilde\iota_*.
\]

The second right-hand side is zero by Gate 697.  The embeddings are faithful
on local functionals, so \(\mathcal A_{\mathcal O}=0\), and then the first
right-hand side is zero.  Since every point has such a diamond and anomaly
insertions are supported on the total diagonal, a partition of unity gives

\[
 \boxed{\mathcal A_{A_W}(e_\otimes^{S_{\rm int}})=0,
 \qquad
 \mathcal A_{A_\sharp}(e_\otimes^{S_{\rm int}})=0}
\]

for compactly supported interactions, endpoint by endpoint.

This proof uses neither a path in the on-shell solution space nor continuity
through its singular stratum.  The genericity restriction in the source
theorem is respected on the auxiliary completion; locality then evaluates
the already chosen natural scheme on the identical endpoint germ.

## 7. Endpoint quantum BV algebras

For each endpoint define, exactly as in Gate 697,

\[
 q_*F=s_*F+\mathcal A_*
       (F\otimes e_\otimes^{S_{{\rm int},*}}),
 \qquad *=W,\sharp.
\]

The anomalous Master Ward identity and the vanishing just proved imply

\[
 q_W^2=0,\qquad q_\sharp^2=0.
\]

For every relatively compact causally convex \(\mathcal O\), the endpoint
physical local algebras are

\[
 \mathfrak A_{\rm phys,*}(\mathcal O)
 =H^0\!\left(q_*,\mathfrak A_*(\mathcal O)\right),
 \qquad *=W,\sharp.
\]

These are formal local nets in the algebraic adiabatic sense.  The result is
a scheme-existence theorem.  QME-preserving finite local counterterms remain
matching data.

The sphaleron negative mode does not obstruct this algebraic conclusion.  It
does obstruct treating \(A_\sharp\) as a stable vacuum and requires a thimble
choice in a global Gaussian amplitude.

## 8. What is still not constructed

The following statements are explicit kills:

1. There is no canonical isomorphism or parallel transport
   \(\mathfrak A_W\to\mathfrak A_\sharp\).  Local covariance at a common germ
   is not cross-background transport.
2. The rank jump \(13\to10\) still requires residual ghosts, Haar/orbit
   half-densities and collective-coordinate normalization for a relative
   pushforward.  Gate 695's obstruction is unchanged.
3. There is no absolute Lorentzian trace, noncompact determinant/Fock line,
   preferred state, global adiabatic S-matrix, or full one-loop transition
   amplitude.
4. The gate supplies no \(\xi\ne1\) Lorentzian QME family, retained-\(B\)
   Lorentzian zeta operator, bath, damping law or irreversible rate.
5. The external metric is not quantized.  Dynamical gravity,
   higher-dimensional metric-bundle EFT vertices and the scalar-backreacted
   system remain outside the theorem.
6. No stable nonflat background or dynamical vacuum selection follows.
7. Wrochna--Zahn phase-space degeneracy at special Yang--Mills backgrounds is
   not silently excluded.  This gate proves the gauge-fixed local BV/QME
   algebra, not a nondegenerate physical symplectic space or a physical
   Hadamard state.

Consequently `S3-LOR` and the full `S5-BVOPEN` remain open.

## 9. Frozen source map

The evaluation must inspect the following primary results and must preserve
their stated scope.

1. Zahn, *Background independence and the Adler--Bardeen theorem*,
   arXiv:2209.02393v2, Theorem 1 and equations (23), (26), (32)--(33): the
   all-orders anomaly-free locally covariant scheme is proved for generic
   regular on-shell backgrounds, not directly for symmetric endpoints.
2. The same paper, footnote 10 and the discussion around its equations
   (48)--(52): symmetric solutions are avoided, while background variations
   and anomalies are compactly supported/local.
3. Arms, *The structure of the solution set for the Yang--Mills equations*:
   for compact Cauchy surface the solution set is smooth away from symmetric
   solutions and singular at symmetric ones.
4. Chrusciel--Shatah, *Global existence of solutions of the Yang--Mills
   equations on globally hyperbolic four dimensional Lorentzian manifolds*:
   smooth compact-group Cauchy data have a smooth development with the usual
   causal uniqueness/domain-of-dependence property.
5. Ambrose--Singer: the holonomy Lie algebra is generated by transported
   curvature values.
6. Hollands--Wald / locally covariant renormalization and the anomalous MWI:
   renormalized time-ordered products and anomalies are natural local fields,
   with anomaly support on the total diagonal.
7. Wrochna--Zahn, arXiv:1407.8079v4: global BRST phase-space degeneracy may
   occur on nontrivial Yang--Mills backgrounds and is separate from the
   gauge-fixed causal local algebra.

These sources do not themselves state the Gate-698 endpoint theorem.  The
new content is Lemmas 698.1 and 698.2 plus the naturality argument in section
6.  Failing any one of those steps forces EXIT C or O.

## 10. Frozen certificate obligations

Script 698 must, with exact arithmetic or finite symbolic models where
appropriate:

1. pin the frozen prefix and every load-bearing Gate 604/693/695/697 note and
   script hash, including Gate 697's semantic ID/payload;
2. prove the stabilizer counts \(13\) and \(10\) from factor centralizers;
3. prove on a connected finite graph that a compact-support parallel section
   vanishing at one vertex vanishes everywhere, with a disconnected negative
   control;
4. construct a compactly supported curvature-spanning perturbation in a
   disjoint cell and verify zero Lie-algebra centralizer for a semisimple
   matrix model, with an abelian-factor negative control;
5. verify that \(E=0\) solves the perturbed Gauss constraint and that causal
   dependence leaves the target diamond germ unchanged;
6. distinguish a genuine on-shell Cauchy development from the off-shell
   affine endpoint path;
7. build a finite category/naturality square in which a zero anomaly on a
   generic completion forces zero on the common germ and endpoint, with a
   nonlocal-background-label negative control;
8. verify diagonal support permits a partition-of-unity globalization;
9. independently repeat the Pati--Salam local anomaly arithmetic rather than
   merely assigning zero;
10. derive endpoint nilpotence and \(H^0(q_*)\) only when both Gate 697 and
    the completion/locality theorem pass;
11. make every frozen exit reachable from coherent synthetic evidence;
12. keep source assertions separate from computed tests and never count a
    target sentence, assigned zero or hard-coded exit as evidence;
13. parse exactly one canonical JSON payload with duplicate-key rejection,
    recompute its SHA/common ID, and run mutation controls; and
14. verify propagation leaves `S3-LOR`, full `S5-BVOPEN`, cross-stratum
    measure, state/Fock line, bath and rate open.

## 11. Frozen payload schema

The canonical payload must record at least:

```text
gate, scope, endpoints, stabilizers, compact_support_kernel,
generic_completion, same_germ, universal_local_scheme,
endpoint_local_anomaly, endpoint_quantum_bv_nilpotent,
physical_local_algebras, cross_stratum_transport,
residual_orbit_measure, absolute_trace, noncompact_fock_line,
preferred_state, global_adiabatic_s_matrix, all_xi_qme,
dynamical_gravity_qme, bath_or_rate, S3_LOR_closed,
S5_BVOPEN_closed, new_row, exit
```

## 12. Frozen propagation rule

On EXIT E, add restricted row `S17-ENDQME [COND]` downstream of
`S16-LCQME`.  Amend `S16-LCQME` only to cite the endpoint extension; do not
weaken its original generic theorem.  `S3-LOR` and full `S5-BVOPEN` remain
verbatim open.  Canon must say explicitly that Gate 698 closes the local QME
at each benchmark endpoint but not the comparison between them.

On EXIT C/W/O/X, propagate only the corresponding limitation.  EXIT T may
close the cross-stratum measure row only if the certificate actually
constructs the residual half-density and transport; no source citation or
dimension count is enough.

## 13. Acceptance criterion

The positive result is accepted only if the same certificate proves all four
links

\[
 \boxed{\text{disjoint Cauchy perturbation}}
 \Longrightarrow
 \boxed{\text{generic on-shell completion with the same germ}}
 \Longrightarrow
 \boxed{\text{local anomaly transfer}}
 \Longrightarrow
 \boxed{q_W^2=q_\sharp^2=0}
\]

and simultaneously refuses every global comparison listed in section 8.

## 14. Frozen evaluation record

The registration above is frozen.  The evaluation, certificate record and
canonical payload are appended below without rewriting the target.

### 14.1 Exact endpoint and compact-support results

The endpoint arithmetic passes.  The Wilson centralizer has dimension
\(9+3+1=13\).  At the sphaleron, curvature spans
\(\mathfrak{su}(2)_L\), deleting that factor's three-dimensional
centralizer, so \(h_\sharp=9+0+1=10\).  Gate 693 proves that both are
Yang--Mills on shell and that their fixed-\(\xi=1\) free BV complexes are
Green hyperbolic.

The compact-support stabilizer kernel is zero at both endpoints.  A section
with \(d_A\epsilon=0\) is parallel and has constant invariant norm.  On the
connected noncompact spacetime it vanishes outside its compact support, hence
everywhere.  Thus the global residual groups do not force local
ghosts-for-ghosts.  They remain present in global/thermal orbit integration.

The representation calculation also survives unchanged.  The one-loop
covariant current obstruction vanishes pointwise at either endpoint:
\(SU(4)^3\) cancels as \(2-2\), both \(SU(2)\) symmetrized cubic traces
vanish, every semisimple linear trace vanishes, the Witten parities are even,
and the Dirac \(\mathbf{45}\) is vectorlike.

### 14.2 Generic completion of an endpoint germ

The geometric completion leg is valid.  On a Cauchy slice, alter \(A_*\)
only in a ball disjoint from the footprint of a small target diamond and keep
\(E=0\).  Gauss is then exact.  Curvature values can be chosen to span all
three simple Lie-algebra factors; by Ambrose--Singer, curvature values
generate the holonomy Lie algebra, whose infinitesimal centralizer is zero.

Chrusciel--Shatah give a unique smooth development of smooth compact-group
Yang--Mills Cauchy data satisfying Gauss.  Causal uniqueness and the domain
of dependence imply that the altered development agrees exactly with the
endpoint on the target diamond.  Arms' solution-space theorem says that, for
compact Cauchy surface, symmetric Yang--Mills solutions are singular and the
nonsymmetric solutions are regular.  The full-holonomy completion is
therefore a generic regular on-shell background with the required common
germ.

This construction is not the homogeneous affine endpoint path.  The latter
obeys the Yang--Mills equation only at \(c=0,1/2,1\) and is off shell in its
interior.

### 14.3 Primary-source scope and the decisive gap

Zahn's Theorem 1 is explicitly a generic-regular theorem: its conclusion is
stated for generic on-shell background gauge fields and does not directly
include either reducible endpoint.  The proof treats the regular on-shell
solution set as a manifold and expressly avoids its symmetric singular
points.

Locally covariant fields and time-ordered products are natural
transformations on their declared background category.  The anomaly is
local/covariant and supported on the total diagonal.  Consequently the
naturality square in section 6 would transfer anomaly zero from the generic
completion to the endpoint **if the same anomaly-removing finite
renormalization were already defined on the reducible common-germ object**.

That last premise is not proved by the cited theorem:

> **SCHEME-DOMAIN/DESCENT LEMMA: OPEN.**  The anomaly-cancelling finite
> renormalization is constructed on regular patches of the on-shell
> background space.  The source gives no theorem extending that chosen
> prescription as one natural transformation to the full background
> category containing reducible restrictions.  Until such an extension is
> constructed, the common reducible diamond cannot be used as an object of
> the anomaly-free regular category.

No density or continuity claim repairs this categorical gap.  The external
generic completion proves that a regular background can have the same local
classical germ; it does not by itself define the anomaly-free quantum scheme
on the reducible restriction object.  Treating the naturality square as
already available would assume the theorem that Gate 698 was meant to prove.

### 14.4 Exact conditional endpoint theorem

The following implication is now isolated without ambiguity.  For
\(*=W,\sharp\), **IF an endpoint-defined AMWI-preserving scheme** extends the
Gate-697 finite renormalization to the reducible background category and has
the stated local naturality, **THEN \(q_*^2=0\)** and

\[
 \mathfrak A_{\mathrm{phys},*}(\mathcal O)
 =H^0(q_*,\mathfrak A_*(\mathcal O)).
\]

Without that extra lemma the all-orders endpoint anomaly is conditional,
not zero.  The fixed-\(\xi=1\) free BV complexes are Green hyperbolic, the
compact-support stabilizer kernel is zero, and the one-loop current is zero;
there is no local obstruction, but there is not yet an interacting endpoint
QME theorem.

Wrochna--Zahn separately warn that a nontrivial Yang--Mills background can
have degenerate global physical phase space.  Nothing here establishes a
nondegenerate physical symplectic space or a preferred Hadamard state.

### 14.5 Cross-stratum and dynamics firewall

Gate 695 is unchanged: the stabilizer jump \(13\) to \(10\) is real and the
residual orbit half-density remains unconstructed.  Endpoint local algebra,
even if the open descent lemma is closed, would not canonically compare the
two endpoints.

There is no absolute Lorentzian trace, no noncompact Fock line, no preferred
state, no global adiabatic S-matrix, no all-xi QME, no dynamical-gravity QME,
and no bath or irreversible rate.  The sphaleron remains unstable; no stable
nonflat vacuum or dynamical selection follows.  `S3-LOR` and the full
`S5-BVOPEN` remain open.

### 14.6 Verdict

**EXIT C -- CONDITIONAL ENDPOINT EXTENSION; SCHEME DESCENT OPEN.**

The exterior generic-completion construction, compact-support irreducibility,
endpoint Green hyperbolicity and one-loop anomaly cancellation all pass.
The all-orders local QME at \(A_W\) and \(A_\sharp\) is not promoted because
the anomaly-free finite renormalization has not been extended from Zahn's
regular background category to reducible restriction objects.  Gate 697
remains the strongest unconditional all-orders theorem.

### 14.7 Canonical payload

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolute_trace":false,"all_xi_qme":false,"bath_or_rate":false,"compact_support_kernel":{"A_W":0,"A_sharp":0},"cross_stratum_transport":false,"dynamical_gravity_qme":false,"endpoint_local_anomaly":{"all_orders":"conditional_on_scheme_descent","one_loop":0},"endpoint_quantum_bv_nilpotent":false,"endpoints":["A_W","A_sharp"],"exit":"C","gate":698,"generic_completion":true,"global_adiabatic_s_matrix":false,"new_row":null,"noncompact_fock_line":false,"physical_local_algebras":"conditional H^0(q_*)","preferred_state":false,"residual_orbit_measure":false,"same_germ":true,"scope":"fixed-metric local-causal dim<=4 xi=1","stabilizers":{"A_W":13,"A_sharp":10},"universal_local_scheme":false}
```

Payload SHA256:
`0a9396036f6342c840a0877bd45b97f626069dfecc90b27560a23791a5b91d0a`.

Common semantic ID: `sc698-0a9396036f6342c840a0`.

### 14.8 Certificate record

Final independent run after canonical propagation:

- **29/29 computed/static + 15/15 sourced/written assertions: PASS**
- **EXIT C -- CONDITIONAL ENDPOINT EXTENSION; SCHEME DESCENT OPEN**
- common semantic ID:
  `sc698-0a9396036f6342c840a0`
- canonical payload SHA256:
  `0a9396036f6342c840a0877bd45b97f626069dfecc90b27560a23791a5b91d0a`
- Script 698 SHA256:
  `94194a5117396d82f25159c54f73abde1b7a5e802e5996cff4c122fb22dde7b0`
- frozen registration-prefix SHA256:
  `462de099dbdc6d210facb3409fcb6d010b6398dcdd9c97ae84cdea4480727a6b`
- frozen evaluation-proof SHA256:
  `d2274eb481033fba4c4fec20e9de13e773f036ff3c1b3d64ad086bf32ac587b6`

The certificate derives EXIT C from the analytic evidence.  It does not
count the registered target, assigned zero, a hard-coded exit or the
canonical payload as proof of the missing scheme-domain/descent lemma.
