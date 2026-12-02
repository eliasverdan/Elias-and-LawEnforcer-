# Gate 699: full-category renormalization descent to the reducible endpoint QME (v94)

**Date:** 2026-08-22  
**Class:** theorem/categorical-locality gate  
**Scope:** fixed metric; dimension-at-most-four internal Yang--Mills--matter
theory; retained nonminimal BV fields; background Lorenz gauge \(\xi=1\);
compact-support/algebraic-adiabatic local observables  
**Immediate dependency:** Gate 698 (`EXIT C`)  
**Status:** frozen registration followed by a separately hashed evaluation

## 0. Question and collision declaration

Gate 698 proved every geometric and local analytic prerequisite for the two
reducible benchmark endpoints \(A_W\) and \(A_\sharp\), but stopped at one
precise issue:

> Is the anomaly-removing finite renormalization produced by the
> locally-covariant Adler--Bardeen theorem a natural prescription on the full
> background category, including reducible restriction objects, or is it only
> a prescription on the generic regular stratum?

This gate adjudicates exactly that domain/descent question.  It does not
recompute the one-loop anomaly arithmetic, the endpoint stabilizers, or the
generic completion.  It also does not attempt a path integral across the two
orbit strata.

At registration there was no Gate-699 note, no `scripts/699_*.py`, and
`STATUS.md` named 699 as the next gate number.

## 1. Frozen exits

- **EXIT E -- endpoint local QME.**  The Adler--Bardeen output is one
  full-category locally covariant renormalization scheme.  The anomaly is a
  natural local field.  Gate 698's regular completion with the identical
  endpoint germ therefore forces the anomaly to vanish at both reducible
  endpoints.  Endpointwise \(q_*^2=0\) and the physical local algebra is
  \(H^0(q_*)\).
- **EXIT W -- flat endpoint only.**  Full-category descent closes for \(A_W\)
  but fails for the nonflat endpoint \(A_\sharp\).
- **EXIT C -- descent remains conditional.**  The available theorem supplies
  only a regular-subcategory scheme, or its finite renormalization lacks the
  locality/naturality needed to evaluate it on the common reducible germ.
- **EXIT O -- local obstruction.**  A stabilizer-dependent local cohomology
  class, a failure of the common-germ morphism, or an explicit incompatible
  pair of regular completions prevents endpoint descent.
- **EXIT X -- integrity/source failure.**  A frozen dependency, source scope,
  payload, hash, or certificate obligation fails.

No exit in this gate means canonical \(A_W\leftrightarrow A_\sharp\)
transport, a residual Haar-volume ratio, a determinant, a state, or a rate.

## 2. Frozen theory and category

Let
\[
 X=\mathbb R_t\times \Sigma,\qquad \Sigma=S^3_R/T^*,
\]
with the fixed round ultrastatic metric, spin structure, common faithful
Pati--Salam bundle \(P_\Delta\), and the two static on-shell connections
\[
 A_W,\qquad A_\sharp=A_W+\tfrac12\Theta_L.
\]

The interacting field content is the Gate-697 internal subsystem only:

1. the \(K_\Delta\) gauge fluctuation;
2. one left Weyl \(\mathbf {16}=(\mathbf4,\mathbf2,\mathbf1)\oplus
   (\bar{\mathbf4},\mathbf1,\mathbf2)\);
3. ghost, antighost, retained \(B\), and antifields;
4. vanishing background matter, required to be a classical solution;
5. all locally covariant counterterms of engineering dimension at most four;
6. background Lorenz gauge \(\xi=1\).

Write \(\mathsf{Bg}\) for the background category whose objects are oriented,
time-oriented globally hyperbolic spin spacetimes with a principal
\(K_\Delta\)-bundle and an arbitrary smooth background connection.  Morphisms
are causality-preserving structure-preserving embeddings which pull back all
background data.  Write \(\mathsf{Bg}_{\rm reg,on}\) for the generic regular
on-shell subcollection used in the background-variation proof.

The critical distinction is frozen:

\[
 \boxed{\text{domain of a locally covariant scheme }\mathsf{Bg}
 \quad\ne\quad
 \text{locus on which anomaly zero was first proved }
 \mathsf{Bg}_{\rm reg,on}.}
\]

## 3. Full-category scheme-domain lemma

Let \(T\) be a locally covariant family of time-ordered products.  For every
background morphism \(\chi:B\to B'\), covariance is the naturality identity
\[
 \alpha_\chi\,T_B(F_1\otimes\cdots\otimes F_n)
 =T_{B'}(\chi_*F_1\otimes\cdots\otimes\chi_*F_n).
\]
The main theorem of renormalization relates two such schemes by
\[
 T'_B\!\left(e_\otimes^{\frac{i}{\hbar}F}\right)
 =T_B\!\left(e_\otimes^{\frac{i}{\hbar}
      (F+D_B(e_\otimes^F))}\right),
\]
where every \(D_{B,n}\) is supported on the total diagonal and inherits
local covariance, field independence, scaling and smooth background
dependence.

**Lemma 699.1 (scheme domain).**  In Zahn's Theorem 1, the output phrase
"there exists a locally covariant renormalization scheme" denotes one such
natural family on \(\mathsf{Bg}\).  The word "generic" qualifies the on-shell
backgrounds on which the proof establishes anomaly zero; it does not replace
\(\mathsf{Bg}\) by \(\mathsf{Bg}_{\rm reg,on}\) as the domain of \(T'\).

The reasons are structural:

- the background category used to formulate local covariance permits an
  arbitrary smooth background connection;
- time-ordered products exist locally covariantly irrespective of the gauge
  group or matter content;
- the finite redefinition \(D\) is a local natural renormalization map, not a
  functional obtained by inverting the on-shell tangent complex;
- the regular solution manifold and its tangent differential are used to
  rule out nontrivial anomaly coefficients, while the counterterms which
  remove the remaining exact anomaly are local covariant fields.

Consequently \(T'_{A_W}\), \(T'_{A_\sharp}\), and \(T'\) on every common
reducible restriction object are defined before any claim of anomaly
vanishing is made.

## 4. Finite-jet and stabilizer firewall

The anomaly and finite renormalization coefficients are supported on the
total diagonal and are determined locally and covariantly by the background
and quantum fields.  Under the standard smoothness, scaling, covariance and
microlocal axioms, they are finite-order differential expressions in the
local jets of the metric, background curvature, fields and antifields, with
universal invariant tensors and numerical coefficients.

They cannot contain any of
\[
 \dim\ker d_A,\quad {\rm Vol}\,H_A,\quad P_{\ker d_A},\quad
 (d_A^*d_A)^{-1},\quad \det'P_0,
\]
because these are nonlocal spectral/orbit data and are not natural finite-jet
fields.  In particular the endpoint values \(h_W=13\) and \(h_\sharp=10\)
do not create a new local anomaly term.

This statement does not erase those stabilizers from a global Euclidean
pushforward.  It only separates the local causal BV algebra from the
cross-stratum measure problem already isolated by Gate 695.

## 5. Same-germ descent theorem

Fix \(*\in\{W,\sharp\}\) and nested relatively compact causally convex
regions \(\mathcal O_0\Subset\mathcal O\Subset X\).  Choose the switching
function and every anomaly argument inside \(\mathcal O\), with the switching
function equal to one on a neighbourhood of \(\overline{\mathcal O_0}\).
Gate 698 constructs a generic regular on-shell
Yang--Mills background \(\widetilde A_*\) on the same spacetime and bundle
such that, on a causally convex neighbourhood \(U\supset\overline{\mathcal O}\),
\[
 \widetilde A_*|_U=A_*|_U.
\]

Let \(B_U\) be this common restriction object.  Since \(T'\) is a natural
scheme on the full category, both embeddings
\[
 (U,B_U)\longrightarrow (X,A_*),\qquad
 (U,B_U)\longrightarrow (X,\widetilde A_*)
\]
are legitimate morphisms for \(T'\) and its anomaly \(\mathcal A'\).
Naturality gives the commuting square
\[
\begin{CD}
 \mathcal A'_{B_U} @>>> \mathcal A'_{\widetilde A_*}|_U\\
 @VVV @VVV\\
 \mathcal A'_{A_*}|_U @>>> \mathcal A'_{B_U}.
\end{CD}
\]
More prosaically, both ambient anomaly fields restrict to the same local
field on the identical background germ.

By Gate 697 and the source Adler--Bardeen theorem,
\(\mathcal A'_{\widetilde A_*}=0\) on the generic regular background.
Apply naturality to the diagonal-supported anomaly density, before quotienting
by the free equations of motion (equivalently, in the naturally restricting
local-functional class modulo \(s\)- and \(d\)-exact terms).  This avoids any
assumption that a global physical quotient functor is faithful.  It gives
\[
 \mathcal A'_{B_U}=0,
 \qquad
 \mathcal A'_{A_*}|_{\mathcal O_0}=0.
\]
As the nested pair was arbitrary, coefficientwise locality in the compactly
supported interaction gives
\[
 \boxed{\mathcal A'_{A_W}=0,\qquad
        \mathcal A'_{A_\sharp}=0}
\]
in the compact-support/algebraic-adiabatic local sense.  This is not a global
constant-coupling identity.

**Lemma 699.2 (completion independence).**  The result is independent of the
remote ball and of the chosen generic completion.  Any two completions have
the same restriction object \(B_U\); a natural local field has one value on
that object.  No path or continuity through the singular solution stratum is
used.

## 6. Endpoint quantum BV theorem

For either endpoint, define
\[
 q_*F=sF+\mathcal A'_*(F\otimes e_\otimes^{S_{\rm int}}).
\]
The anomalous master Ward identity and the just-proved local anomaly
vanishing imply
\[
 q_*^2=0.
\]
For every relatively compact region \(\mathcal O\), the physical interacting
local algebra is therefore
\[
 \boxed{\mathfrak A_{\rm phys,*}(\mathcal O)
 =H^0\!\left(q_*,\mathfrak A_*(\mathcal O)\right),
 \qquad *=W,\sharp .}
\]
This is an all-orders formal perturbative theorem for the frozen internal
renormalizable theory in one gauge on a nondynamical metric.  It is not a
convergence or nonperturbative statement.

## 7. What remains open

Even on EXIT E, Gate 699 does **not** construct:

1. a canonical algebra isomorphism or amplitude between \(A_W\) and
   \(A_\sharp\);
2. the relative residual Haar/orbit measure across \(h_W=13\to h_\sharp=10\);
3. a global adiabatic \(S\)-matrix on infinite time;
4. an absolute Lorentzian spectral trace, determinant, or noncompact Fock
   determinant line;
5. an all-\(\xi\) Hadamard/QME family or nonminimal complex-power calculus;
6. the full metric-bundle EFT with dynamical gravity, scalars and all
   higher-dimensional counterterms;
7. a preferred state, a sphaleron thimble normalization, a bath, damping,
   tunnelling prefactor, or irreversible transition rate.

The negative mode at \(A_\sharp\) is not an obstruction to the local QME.  It
remains an obstruction to interpreting the endpoint as a stable vacuum and
requires separate contour/state data for any transition amplitude.

## 8. Frozen source map

1. **Zahn, arXiv:2209.02393v2, Theorem 1.**  The output is a locally
   covariant renormalization scheme; anomaly absence is stated on generic
   on-shell backgrounds.  Section 2 defines local/covariant time-ordered
   products, the main renormalization map \(D\), the anomalous Ward identity,
   and anomaly coefficients determined locally/covariantly from fields and
   backgrounds.  The regular tangent-space calculus is used in the proof of
   anomaly exclusion.
2. **Zahn, arXiv:1311.7661v2.**  The background category admits arbitrary
   smooth background gauge connections.  Local fields and time-ordered
   products are natural transformations, while finite renormalizations are
   local natural diagonal maps with smooth background dependence.
3. **Taslimi Tehrani--Zahn, arXiv:1804.07640v3.**  Local covariance and the
   perturbative-agreement renormalization maps obey the background-embedding
   law; their coefficients are local curvature/jet expressions.  Its regular
   solution-space restriction is not used as a claim of cross-stratum
   measure transport.
4. **Fredenhagen--Rejzner, arXiv:1110.5232v3.**  The anomalous master Ward
   identity, renormalized QME, nilpotent interacting quantum BV differential,
   and local physical cohomology.
5. **Gate 697.**  Exact Pati--Salam current-anomaly cancellation and the
   generic regular all-orders local QME for the frozen theory.
6. **Gate 698.**  Zero compact-support stabilizer kernel, endpoint one-loop
   current test, remote generic completion, finite propagation and the
   identical endpoint germ.

## 9. Frozen certificate obligations

Script 699 must keep computed/static and sourced/written assertions separate
and must:

1. pin the complete Gate-697 and Gate-698 notes/scripts and their semantic
   payloads;
2. prove collision uniqueness and the frozen-prefix hash;
3. encode the full category and regular subcategory as finite categories,
   show that the common reducible restriction is missing from the regular
   subcategory, and show that adding the full-category natural scheme closes
   both naturality squares;
4. verify that zero on either generic completion forces zero at the common
   germ and both endpoints, with incompatible-completion negative controls;
5. enumerate finite jets and show that changing remote data leaves every jet
   at the common germ unchanged;
6. reject explicitly stabilizer-dependent and spectral/orbit data as local
   natural scalar stencils;
7. verify the \(q^2\) implication from the anomaly consistency identity in a
   finite graded/cochain model, including a nonzero-anomaly negative control;
8. derive every frozen exit from evidence, not from a hard-coded expected
   label;
9. parse exactly one canonical JSON payload, reject duplicate keys, recompute
   its SHA/common ID, pin an evaluation-proof hash and its own script SHA;
10. needle the source theorem's domain/property distinction and every
    remaining firewall only in the evaluated section, never merely in this
    registration.

## 10. Frozen payload schema

The canonical JSON object must contain at least
\[
\begin{gathered}
 \texttt{gate, exit, scope, scheme_domain, anomaly_zero_locus_source,}\\
 \texttt{same_germ_descent, endpoint_qme, physical_local_algebras,}\\
 \texttt{cross_stratum_transport, residual_orbit_measure, all_xi_qme,}\\
 \texttt{dynamical_gravity_qme, absolute_trace, noncompact_fock_line,}\\
 \texttt{global_adiabatic_s_matrix, preferred_state, bath_or_rate,}\\
 \texttt{S3_LOR_closed, S5_BVOPEN_closed, new_row}.
\end{gathered}
\]

## 11. Frozen propagation rule

On EXIT E, add restricted row `S17-ENDQME [COND]` downstream of
`S16-LCQME`.  Rewrite the Gate-698 limitation in `S16-LCQME` as resolved by
Gate 699, but preserve its generic theorem statement.  `S3-LOR` and the full
`S5-BVOPEN` remain `[OPEN]` verbatim.  Propagate the strict local/fixed-gauge/
fixed-metric firewall to the current-state ledger, logical chain and script
ledger.

On EXIT C/W/O/X, propagate only the exact limitation and add no positive row.

## 12. Acceptance criterion

The positive endpoint theorem requires all three arrows in
\[
 \boxed{\text{full-category natural scheme}}
 \Longrightarrow
 \boxed{\text{same-germ anomaly descent}}
 \Longrightarrow
 \boxed{q_W^2=q_\sharp^2=0}
\]
on one and the same renormalization prescription.  Merely observing that the
one-loop anomaly vanishes, or that a regular completion exists, is
insufficient.

## 13. Registration hash record

The prefix above this gate's evaluation marker is frozen before the final
certificate run.  The active prefix SHA256 is recorded by Script 699 and in
the evaluated certificate record.

## 14. Evaluation record

### 14.1 Source-domain adjudication

**DOMAIN/PROPERTY DISTINCTION.**  Zahn's Theorem 1 concludes that there
exists a *locally covariant renormalization scheme*.  In the cited locally
covariant framework this means a natural family on the background category
whose objects carry an arbitrary smooth background connection.  The clause
"generic on-shell background gauge fields" qualifies the proved vanishing
locus of the anomaly.  It does not redefine the scheme's object domain.

This reading is forced by the surrounding construction.  Section 2 starts
with local and covariant time-ordered products on background-gauge objects;
it states that such schemes exist irrespective of gauge group and matter
content and later extends the action and perturbative-agreement comparison to
off-shell background connections.  The theorem's regularity restriction
therefore concerns a property proved for the scheme, not the availability of
the scheme at a reducible connection.

**FINITE-RENORMALIZATION MAP.**  Equation (21) relates the original and
anomaly-adjusted schemes through a finite renormalization \(D\).  By the main
renormalization theorem, \(D_n\) is a natural transformation with support on
the total diagonal, field independence, scaling control, and smooth
background dependence.  Equation (29) gives the induced anomaly
transformation.  At the first nonzero order, equation (56) chooses
\(D(S_1^{\otimes n})/n!=-b^m\).

**UNIVERSAL PRIMITIVE.**  The relevant \(H^1_4(s|d)\) is explicitly the
cohomology of local/covariant forms.  Therefore the exact representative
\(a^m=s b^m+d c^m\) and its primitive \(b^m\) are chosen in that universal
local/covariant finite-jet complex.  The Thomas-replacement/local-covariance
classification then evaluates the same expression on every smooth
background connection.  This closes the only plausible loophole in which
the primitive might have been selected independently on each regular patch.

**NO STABILIZER DENOMINATOR.**  The actual subtraction is algebraic and
local.  It contains no inverse Faddeev--Popov operator, no stabilizer
projector or kernel dimension, and no orbit-volume factor.  Zahn's
background tangent-space differential is used to exclude the nontrivial
anomaly coefficient; it is not inverted to define \(D\).

**LOCAL ANOMALY MAP.**  The anomaly coefficients are local and covariant,
total-diagonal-supported fields.  Consequently the formal exponential in the
interaction is handled coefficientwise in the compactly supported switching
function.  Nothing here transports a Hadamard state or star product from one
completion to another.

**REGULAR-STRATUM ROLE.**  Symmetric Yang--Mills solutions are singular
points of the on-shell solution set, so the source proof uses its
tangent-space calculus only on generic regular backgrounds.  That explains
why Theorem 1 states anomaly zero there.  It does not restrict the evaluation
domain of the resulting natural time-ordered products, finite
renormalization, or anomaly map.

### 14.2 The Gate-698 input and the transfer

**GATE-698 INPUT.**  For each \(*=W,\sharp\), Gate 698 supplies a remote
generic completion \(\widetilde A_*\) which is an on-shell regular Yang--Mills
background and has the identical background germ as \(A_*\) throughout the
chosen causal localization region.  The completion changes only remote
Cauchy data; finite propagation preserves the common germ.

**NESTED-DIAMOND DESCENT.**  Choose
\(O_0\Subset O\Subset X\), support every anomaly argument and the interaction
switching function in \(O\), and take the switching function equal to one
near \(\overline{O_0}\).  The one full-category anomaly map restricts along
both embeddings of the common object \((O,A_*|_O)\).  Its value on the generic
ambient object is zero, so naturality of the pre-on-shell local anomaly
density gives zero on the common object and then on the endpoint throughout
\(O_0\).  Repeating coefficientwise and exhausting nested regions yields the
endpoint algebraic-adiabatic local result.  It is not a global
constant-coupling identity.

This argument does not use continuity through the singular solution stratum.
It also does not infer equality from a possibly nonfaithful physical quotient:
the equality is first established for the local anomaly density (equivalently
its naturally restricting local-functional class modulo the stated local
exact/EOM relations).

**ONE-SCHEME FIREWALL.**  The scheme at the endpoints is not separately tuned
for either completion.  It is the single locally covariant Adler--Bardeen
scheme already defined on all background objects.  The completion only proves
the anomaly value on the identical germ.  Independently chosen completion
schemes would not descend and are expressly forbidden.

### 14.3 Endpoint quantum BV result

**ENDPOINT QME.**  For either endpoint and any compactly localized
interaction region, the anomalous master Ward identity with vanishing local
anomaly gives
\[
 q_*^2=0,
 \qquad
 \mathfrak A_{\mathrm{phys},*}(O_0)=H^0(q_*),
 \qquad *=W,\sharp .
\]
This is an all-orders formal power-series statement in the selected
renormalization scheme.  Finite QME-preserving counterterms remain matching
data; the theorem does not make the scheme unique.

The endpoint stabilizers remain \(h_W=13\) and \(h_\sharp=10\).  They do not
enter a compact-support local anomaly coefficient, but they remain
load-bearing for any global orbit integral or relative amplitude.

### 14.4 Firewalls

**SCOPE FIREWALL.**  The result concerns the dimension-at-most-four internal
chiral Yang--Mills--matter truncation on a fixed nondynamical metric, at
retained-\(B\) background Lorenz gauge xi=1, zero background matter, and a
formal local algebraic-adiabatic net.  It is not the dynamical-gravity or full
higher-dimensional metric-bundle EFT QME and is not an all-gauge theorem.

**GLOBAL FIREWALL.**  Gate 699 supplies no cross-stratum transport, no
residual orbit measure, no global adiabatic \(S\)-matrix, and no absolute
Lorentzian trace or noncompact Fock line.  It supplies no determinant,
preferred state, bath or rate.  The sphaleron negative mode still requires a
separate thimble/state prescription.

**OPEN-ROW FIREWALL.**  `S3-LOR remains OPEN` and the `full S5-BVOPEN remains
OPEN`.  The present theorem is a local-causal solution which avoids the
absolute spectral trace and the \(\xi\ne1\) complex-power obstruction.

### 14.5 Verdict

**EXIT E -- ENDPOINT LOCAL QME.**

The Gate-698 scheme-domain caveat is closed.  A locally covariant
renormalization scheme is already a natural family on the full
arbitrary-background category; genericity limits the source theorem's proved
zero locus rather than the scheme domain.  The universal local/covariant
primitive makes the finite subtraction evaluable on reducible restriction
objects.  Gate 698's exact common-germ generic completions then transfer
anomaly zero to both \(A_W\) and \(A_\sharp\), giving endpointwise nilpotent
quantum BV differentials and local physical cohomologies.

### 14.6 Canonical payload

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolute_trace":false,"all_xi_qme":false,"anomaly_zero_locus_source":"generic regular on-shell backgrounds","bath_or_rate":false,"cross_stratum_transport":false,"dynamical_gravity_qme":false,"endpoint_qme":{"A_W":true,"A_sharp":true},"exit":"E","formal_all_orders":true,"gate":699,"global_adiabatic_s_matrix":false,"global_qme":false,"new_row":"S17-ENDQME","noncompact_fock_line":false,"physical_local_algebras":{"A_W":"H^0(q_W)","A_sharp":"H^0(q_sharp)"},"preferred_state":false,"residual_orbit_measure":false,"same_germ_descent":true,"scheme_domain":"full locally covariant background category","scheme_unique":false,"scope":"fixed-metric local-causal dim<=4 xi=1; compact support","stabilizers":{"A_W":13,"A_sharp":10}}
```

### 14.7 Interpretation

This gate removes a local categorical obstruction, not a dynamical one.  It
shows that reducibility does not spoil the formal local gauge theory at either
benchmark endpoint.  It does not tell the theory how to choose between those
backgrounds or how to assign a probability, decay rate, or thermal history.

### 14.8 Certificate record

- frozen-prefix SHA256: `2b55409abe0b922b6f1597ecc139a08633a7c7151e863a933e5cc77234398230`
- evaluation-proof SHA256: `85b19f18d05aac7c7d9cf02e58b9e109dd5a61c4b832f5e8c9ff6e318e093c25`
- Script-699 SHA256: `6f753b93d9efc1c9c358c86eed59ad0831250f5dc5cad0e0f8c0af4f70854eea`
- payload SHA256: `1c39a6b3d4674b4dbbd04d81ebb309f1858ec8340cceade4fdc449f03900a93b`
- COMMON_ID: `sc699-1c39a6b3d4674b4dbbd0`
- checks: `22/22 computed/static + 13/13 sourced/written`
- **EXIT E -- ENDPOINT LOCAL QME**
