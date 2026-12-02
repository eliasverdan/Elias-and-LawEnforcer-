> # PARTLY STALE — corrected post-run by its own adversarial topology audit
> **Withdrawn:** the pre-run quotient-only cover stop, as recorded in the
> post-run correction below. **Stands:** the classification result — the
> reused/restricted-direct equality class is least in the registered preorder.
> `FOUNDATION_CONTRACT_v94.md` carries this gate at `[THM] F0-X, F0-Y` **as
> corrected**, so the contract and this document agree only after the
> correction is read.

# Minimal physical-extension classification (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 596 — 2026-08-14**  
**Certificate to be written:** `scripts/596_minimal_physical_extension_classification.py`  
**Registration status:** this question, candidate census, order, tests, kills,
stop rules, sources and exits were frozen before the certificate was written or
run.

> **POST-RUN ADVERSARIAL CORRECTION.**  The pre-run quotient-only cover stop
> below correctly identified the embedded maximal compact group but tested only
> the total class \(w_2(V_g)\).  It did not test the two definite summands
> separately.  In the live `F0-X` branch, \(TX\cong\mathbf1\oplus H\) is spin
> and the exact calculation gives
> \(w_2(V_+)=w_2(V_-)=w_2(TX)=0\).  A fixed spacetime spin structure induces a
> compatible product-cover lift.  The quotient-only credit and unique-named-
> candidate verdict are therefore superseded by the corrected equality-class
> verdict evaluated in Section 11.4.  This correction was made after the
> original certificate runs and is not represented as preregistered.

**Pre-run amendment 1 (user-directed, still before certificate creation):**
after the initial four-template registration, the user required an explicit
fifth candidate that reuses the pulled-back vertical DeWitt bundle.  `C-VF`
below, its topology stop and the corresponding exit were added before any
Gate-596 script existed or ran.  The original
`DIRECT LEAST` expectation is retained in the process note; the amended
expectation is `VERTICAL-FRAME REUSE LEAST / RELATIVE ONLY`.

**Pre-run amendment 2 (cross-review, still before certificate creation):** the
initial credit rule was too coarse and an external-bundle surplus axis would
have double-counted the same datum.  Credits are now independent components of
\(q\): `C-VF` earns \(q_P=0\) only, while \(q_A,q_\psi,q_S\) remain one.  The
redundant external-bundle surplus axis was removed before any script existed or
ran.

**Pre-run amendment 3 (user-directed, after certificate drafting but before its
first execution):** the vertical-frame candidate now includes an exact
splitting-principle check of the spin obstruction of
\(\operatorname{Sym}^2E\) for oriented rank-four \(E\).  The certificate file
existed as an unexecuted draft when this check was requested.  No Gate-596
certificate had run, and the candidate vectors, partial order, kills and exits
were not changed by the amendment.

**Pre-run amendment 4 (user-directed, after certificate drafting but before its
first execution):** the global form of the vertical-frame home is now stated
exactly.  The maximal compact subgroup inside \(\operatorname{Spin}(6,4)\) is
the diagonal quotient, not the product cover.  `C-VF` bundle credit is therefore
registered only for that induced quotient sector; the cover needs a further
central bundle lift.  No Gate-596 certificate had run when this correction was
made.

## 1. Question

What is the smallest honest enlargement of the metric-bundle ontology that can
supply the physical data collected in `E1-PHYS`?

The word *smallest* is dangerous.  It may mean fewest fields, fewest primitive
geometric objects, strongest unification, shortest Lagrangian, or fewest
independent choices.  Those orders need not agree.  This gate therefore asks
two separate questions:

1. Which of five named extension classes can carry every required physical
   object without silently identifying a kinematic representation with a
   physical field?
2. Is any candidate minimal in a transparent **partial order**, and exactly
   which axioms make that statement true?

No claim of an absolute or metaphysical minimum is admissible.

## 2. Fixed inputs and scope

The audit consumes, but does not strengthen, the following results.

- `FOUNDATION_CONTRACT_v94.md`, `E1-PHYS`: the physical theory must choose a
  compact reduction/spin lift, connected global form and genuine-line data,
  principal Pati--Salam bundle, independent connection, coefficient bundle,
  propagating chiral multiplet and coupling/dynamical data.
- Gate 538: under its registered hypotheses `(N1)` locality, `(N2)`
  diffeomorphism equivariance and `(N3)` reach of a generic gauge orbit, a
  metric-only natural connection obeys
  \(\dim G\le n(n-1)/2\).  At \(n=4\), the conditional budget is 6, not 21.
- Gate 589: an algebra-compatible APS/Berry connection built from the current
  coefficient-trivial wall has exactly zero projection onto the 21 represented
  Pati--Salam directions.
- Gate 593: the local \(\mathbf{16}\) and the tested anomaly characters leave
  both the product cover and diagonal-\(\mathbb Z_2\) quotient admissible; the
  genuine dyonic-line/discrete-theta theory remains input.

**Gate-538 caution.**  Its result is a function-counting/generic-orbit
obstruction under `(N1)--(N3)`.  This gate will regress that calculation but
will not promote it to an unconditional jet-symbol theorem or a categorical
impossibility.  Independent checks below use exact Lie-algebra dimensions,
ranks and the affine structure of the space of connections.  They are also
necessary tests, not sufficiency theorems.

The census compares five broad templates.  It is exhaustive only relative to
those registered templates; it is not a census of every future ontology.

## 3. Required output tuple

Fix one admissible physical connected group

\[
 K\in\left\{
 SU(4)\times SU(2)_L\times SU(2)_R,
 \frac{SU(4)\times SU(2)_L\times SU(2)_R}{\Delta}
 \right\},
 \qquad
 \Delta=\langle(-I_4,-I_2,-I_2)\rangle .
\]

Let \(\mathscr L\) denote the chosen genuine-line/discrete-theta data and any
specified disconnected lift.  A successful extension must output the tuple

\[
 Q_{\rm phys}=(R,K,\mathscr L,P,A,E_{16},\psi,\mathcal D,S),
\]

with all six obligations below.

| ID | obligation | decisive content |
|---|---|---|
| `R0-GLOBAL` | selected reduction/global form | a compact reduction and spin lift, one admissible \(K\), and \(\mathscr L\); a Lie-algebra type is insufficient |
| `R1-BUNDLE` | principal bundle | a principal \(K\)-bundle \(P\to X\), including its topology/category |
| `R2-CONN` | generic 21-direction connection | \(A\in\mathcal A(P)\), with tangent space \(\Omega^1(X,\operatorname{ad}P)\), not merely a flat, reducible, family or commutant connection |
| `R3-MATTER` | propagating chiral \(\mathbf{16}\) | \(E_{16}=P\times_KV_{16}\) and an independently quantized/propagating chiral field \(\psi\); occurrence of \(V_{16}\) is not field existence |
| `R4-LAW` | transformation law | \(A^u=uAu^{-1}-du\,u^{-1}\) and \(\psi^u=R_{16}(u)\psi\), with the stated convention |
| `R5-DYN` | dynamics | a gauge/matter kinetic operator and action, including the coupling/reality/domain data needed to define the claimed theory |

For fixed \(P\), \(\mathcal A(P)\) is an affine space modelled on
\(\Omega^1(X,\operatorname{ad}P)\).  In a local trivialization a generic
Pati--Salam connection has \(4\times21=84\) coefficient functions before
gauge reduction.  This affine-space fact is the operational meaning of
`generic` used here.

## 4. Candidate ontology enlargements

### `C-PB` — direct independent principal-bundle extension

Declare \((R,K,\mathscr L,P,A,E_{16},\psi,\mathcal D,S)\) directly.  This is
ordinary gauge theory in the Ehresmann/Yang--Mills sense.  It supplies all six
obligations, but it is an **extension**, not a derivation from the metric
bundle.  It is the reference object against which surplus structure is counted.

### `C-VF` — pulled-back vertical-frame reuse

Let \(s_g:X\to Y\) be the physical metric section and set

\[
 V_g=s_g^*VY\cong\operatorname{Sym}^2T^*X .
\]

With the selected DeWitt metric, \(V_g\) has rank 10 and signature \((6,4)\).
Form its full oriented/time-oriented orthonormal-frame bundle, choose a
spin lift, and reduce the spin-frame bundle to its maximal compact subgroup

\[
 K_\Delta=
 \frac{\operatorname{Spin}(6)\times\operatorname{Spin}(4)}
 {\langle(-1,-1)\rangle}
 \cong
 \frac{SU(4)\times SU(2)_L\times SU(2)_R}
 {\langle(-I_4,-I_2,-I_2)\rangle}.
\]

Identify that reduction with the physical quotient bundle \(P_\Delta\).  If
the deliberately retained product cover is selected instead, use the
compatible product lift \(P_{\rm cov}\) constructed below.  In either case add
an **arbitrary** connection \(A\in\mathcal A(P_{\rm VF})\), where
\(P_{\rm VF}\) denotes the selected induced bundle.  The associated positive
half-spin bundle has the kinematic \(\mathbf{16}\) carrier; a propagating
chiral section and its dynamics are still separate inputs.

This candidate reuses an existing rank-ten bundle and can remove the need to
declare a wholly unrelated principal bundle.  It does **not** derive the
maximal-compact reduction, global/line data, connection, field or action.  The
original transition functions of \(V_g\) come from the Lorentz-isotropy image;
passing to the full orthonormal-frame bundle and choosing a \(K\)-reduction
enlarges the admissible frame/gauge transformations.  A generic \(K\)-connection
is therefore honest new physical data, not the old Levi--Civita connection in
disguise.

The topology remains restrictive, but the live global-form conclusion is less
restrictive than the pre-run registration claimed.  The compact subgroup
naturally present in \(\operatorname{Spin}(6,4)\) is \(K_\Delta\), because the
product map from \(\operatorname{Spin}(6)\times\operatorname{Spin}(4)\) has
kernel \(\langle(-1,-1)\rangle\).  The simply connected product cover is not
an embedded compact subgroup; it is a lift of the \(K_\Delta\)-bundle.  For a
general base that lift has separate definite-summand obstructions.  In the live
contract they vanish.

Indeed, time orientation gives

\[
 TX\cong\mathbf1\oplus H,
 \qquad w_1(H)=0,
\]

with \(H\) the oriented rank-three spatial bundle.  The DeWitt definite
subbundles are

\[
 V_-\cong\mathbf1\oplus H,
 \qquad
 V_+\cong\mathbf1\oplus\operatorname{Sym}^2_0H .
\]

Under the splitting principle, if \(x_1,x_2,x_3\) are the roots of \(H\), the
nonzero roots of \(\operatorname{Sym}^2_0H\) are
\(x_1+x_2,x_1+x_3,x_2+x_3\).  Exact expansion gives

\[
 w_2(V_-)=w_2(H)=w_2(TX),
\]

and

\[
 w_2(V_+)=w_1(H)^2+w_2(H)=w_2(H)=w_2(TX).
\]

`F0-X` assumes the spacetime spin structure, hence \(w_2(TX)=0\).  Both
definite summands therefore lift separately, and the fixed spacetime spin
structure together with the fixed time line induces a compatible
\(\operatorname{Spin}(6)\times\operatorname{Spin}(4)\) lift.  Although all
abstract lifts of a central extension can carry torsor ambiguity, this gate has
not shown an additional \(H^1(X;\mathbb Z_2)\) choice independent of the fixed
spacetime spin datum.  It is therefore not priced as a new bundle carrier.
Thus \(q_P=0\) applies to both connected global forms within the induced
compatible-lift class.  If the desired physical bundle lies outside that
class, `C-VF` fails `R1-BUNDLE` and topology-general `C-PB` remains necessary.
The gate does not classify all reductions or characteristic classes on
arbitrary \(X\).

There is nevertheless one exact topology gain.  Let \(E\) be any oriented real
rank-four bundle.  Under the real splitting principle write
\(E=\bigoplus_{i=1}^4L_i\), with \(x_i=w_1(L_i)\).  Then

\[
 \operatorname{Sym}^2E
 =\bigoplus_i L_i^{\otimes2}\oplus
   \bigoplus_{i<j}(L_i\otimes L_j),
\]

so its four diagonal summands have zero Stiefel--Whitney root and its six
nonzero formal roots are \(x_i+x_j\).  Exact expansion over
\(\mathbb F_2\) gives

\[
 w_1(\operatorname{Sym}^2E)=3\sum_i x_i=w_1(E),\qquad
 w_2(\operatorname{Sym}^2E)=\sum_i x_i^2
 =\left(\sum_i x_i\right)^2=w_1(E)^2.
\]

Consequently \(w_1=w_2=0\) for oriented \(E\), and in particular for
\(V_g\cong\operatorname{Sym}^2T^*X\) on oriented \(X\).  Thus, after the
required space/time orientation is admitted, the ordinary \(w_2\) obstruction
to the total \(\operatorname{Spin}(6,4)\) lift vanishes.  This total-class
identity alone does not prove the product lift; the separate \(V_\pm\)
calculation above does so in the spin `F0-X` branch.  Neither calculation
selects the compact reduction, physical global form, genuine-line/theta data,
connection, matter field or action.

### `C-MA` — Cartan or metric-affine enlargement

The native four-dimensional metric-affine template adds a coframe and a
general linear/affine connection.  Its relevant algebras have

\[
 \dim\mathfrak{gl}(4,\mathbb R)=16,
 \qquad
 \dim\mathfrak a(4,\mathbb R)=16+4=20,
\]

so neither contains a 21-dimensional Pati--Salam algebra.  More importantly,
these are spacetime frame/translation symmetries, not the selected internal
global group or its chiral module.  A larger Cartan model can succeed only
after specifying a group containing \(K\), a principal bundle/reduction, a
generic \(K\)-connection or equivalent component, the \(\mathbf{16}\) and an
action.  That completed model is admissible, but its extra Cartan/soldering and
embedding data must be priced rather than called a metric-only derivation.

### `C-KK` — higher-dimensional/geometric connection

A Kaluza--Klein-type construction may encode a lower-dimensional gauge
connection in a higher-dimensional metric or fibration.  A successful instance
must specify at least the total fibration/internal space and group action,
compactification/truncation, the global bundle/line category, and a mechanism
that supplies the chiral \(\mathbf{16}\) and its operator/action.

Two exact controls prevent dimension numerology.  First,
\(\dim\mathfrak{so}(7)=21\), but

\[
 \operatorname{rank}\mathfrak{so}(7)=3
 \ne
 \operatorname{rank}\mathfrak k_{PS}=3+1+1=5,
\]

and one algebra is simple while the other is semisimple.  Second, for an
orthogonal-tangent embedding route, \(\operatorname{rank}\mathfrak{so}(N)
=\lfloor N/2\rfloor\), so rank alone requires \(N\ge10\).  This is **not** a
no-go for general isometry-based compactification; it only kills the claim that
the \(N=7\) dimension equality supplies Pati--Salam.

### `C-NC` — finite/groupoid/noncommutative extension

An almost-commutative or finite/groupoid construction can encode the internal
algebra, its Hilbert module, chirality/reality data, Dirac operator and inner
fluctuations.  A concrete Pati--Salam model may therefore supply all six
obligations.  But the finite algebra/module/operator are new ontology: the
\(\mathbf{16}\), global group and dynamics live in those data.  They are not
created by the four-dimensional metric bundle.

The current coefficient-trivial APS/Berry subcase is already adjudicated by
Gate 589: it is family/commutant-valued and has Pati--Salam span zero.  Leaving
the commutant requires coefficient-space algebra/inner-fluctuation data or an
ambient Pati--Salam connection, which is precisely the extension being priced.

## 5. Two ledgers: capability and cost

### 5.1 Capability ledger

Each candidate has a **native template** and, where needed, a **completed
physical version**.  No template earns a check merely because examples might
exist in the literature.

| candidate | native status | completion needed for all `R0`--`R5` |
|---|---|---|
| `C-PB` | complete by declaration | none |
| `C-VF` | complete in the induced compatible-lift sector: \(P_\Delta\) for the embedded quotient or the product lift induced from the fixed `F0-X` spin structure | arbitrary connection, propagating field and action remain inputs; neither connected global form nor genuine-line data are selected |
| `C-MA` | wrong native algebra and no internal \(\mathbf{16}\) | add chosen \(K\), bundle/reduction, generic \(K\)-connection, matter and action |
| `C-KK` | a construction schema, not a specified compactification | add fibration/internal geometry, group/global form, truncation, chiral background/module and action |
| `C-NC` | an unspecified finite/groupoid schema; the current APS subcase has span zero | add finite algebra, Hilbert module, real/chiral structure, Dirac/fluctuation and global completion |

### 5.2 Independently credited semantic carrier vector

Define

\[
 q=(q_G,q_P,q_A,q_\psi,q_S)\in\{0,1\}^5,
\]

where the entries mean an independently supplied global/line category, bundle
category, generic connection freedom, chiral matter, and dynamics.  Credits are
**axis-by-axis**, not all-or-nothing.  An entry is zero only when the candidate
actually obtains that carrier from data already charged on another axis.

The registered vectors for the completed candidates are

| completion | \(q=(q_G,q_P,q_A,q_\psi,q_S)\) | reason |
|---|---|---|
| `C-VF` | \((1,0,1,1,1)\) | in the induced compatible-lift sector, the chosen compact/spin reduction gives \(P_\Delta\), and fixed `F0-X` spin gives a compatible product lift; no claim that either selects the global/line theory or derives \(A,\psi,S\) |
| `C-PB` | \((1,1,1,1,1)\) | topology-general independent physical package |
| `C-MA+` | \((1,0,1,1,1)\) | a specified \(K\)-reduction can be its bundle, but the internal connection/matter/action are still added |
| `C-KK+` | \((1,1,1,1,1)\) | no concrete registered compactification has yet earned bundle or generic-connection credit |
| `C-NC+` | \((1,1,1,1,1)\) | the finite local model still needs a global bundle/line completion and the registered physical inputs |

Thus `C-VF` receives **bundle credit only**.  This is not full derivation.
`C-PB` restricted by the identification \(P=P_{\rm VF}\) has the same carrier vector
and the same physical output tuple as `C-VF`.  The gate will therefore test two
statements separately:

1. at the output level, `C-VF` is naturally equivalent to the restricted
   direct package `C-PB[P=P_VF]` for either admitted connected form;
2. relative to the topology-general external-bundle package, it removes one
   independent carrier \(q_P\) but introduces no new surplus beyond the
   already required reduction.

### 5.3 Surplus vector and partial order

For successful completions define

\[
 s=(x,c,n,t,b)\in\mathbb N^5,
\]

where

- \(x\): extra-dimensional/fibration geometry;
- \(c\): extra Cartan/coframe/metric-affine structure;
- \(n\): finite, groupoid or noncommutative internal structure;
- \(t\): compactification, truncation, spectral-section or fluctuation
  selection beyond \(Q_{\rm phys}\);
- \(b\): extra embedding/reduction/background data beyond the physical tuple.

The registered vectors are

| completion | \(s=(x,c,n,t,b)\) |
|---|---|
| `C-VF` | \((0,0,0,0,0)\) |
| `C-PB` | \((0,0,0,0,0)\) |
| `C-MA+` | \((0,1,0,0,1)\) |
| `C-KK+` | \((1,0,0,1,1)\) |
| `C-NC+` | \((0,0,1,1,0)\) |

Define \(E\preceq F\) iff \(q(E)\) is componentwise no larger than \(q(F)\),
the same holds for \(s\), and both output maps preserve `R0`--`R5`.  No scalar
weights are introduced.  This is a preorder; after quotienting by natural
equivalence of output tuples it is a partial order.  In particular,
`C-VF` and `C-PB[P=P_VF]` represent the same output-equivalence class even
though `C-VF` records how the bundle carrier was reused.

## 6. Relative-minimality axioms and credit test

The following axioms are part of the result, not background truths.

- **A1 — fixed target.** The desired low-energy theory is the ordinary local
  four-dimensional tuple \(Q_{\rm phys}\) above.
- **A2 — genericity.** `R2-CONN` means an open affine family with all 21 Lie
  directions, not a selected vacuum, flat sector, reducible connection or
  family/commutant transport.
- **A3 — semantic carriers are independent.** Repackaging one output inside a
  larger structure does not erase unrelated carrier costs; deriving \(P\) does
  not derive \(A\), \(\psi\) or \(S\).
- **A4 — no slogan credit.** Each carrier entry has its own exact credit test
  below.  Passing one test changes only that component of \(q\).
- **A5 — nonnegative surplus.** Extra dimensions, Cartan fields, finite
  geometry and truncation/background choices are recorded, with no negative
  reward for aesthetic unification.
- **A6 — componentwise order.** There is no hidden scalar score or preferred
  conversion rate between heterogeneous structures.
- **A7 — reuse is free, restriction is explicit.** Identifying the physical
  bundle with a chosen reduction of the already available \(V_g\) frame bundle
  earns \(q_P=0\).  This earns no credit for the reduction, connection,
  field or action, and it is valid only in the induced compatible-lift
  topological sector.  In the live `F0-X` spin branch the compatible product
  lift is induced from already fixed data and receives the same bundle credit;
  no independent \(H^1\) cost is asserted.

Carrier credits are awarded independently:

1. **`D-GLOBAL`:** the physical \(K\), genuine-line theory and disconnected
   lifts are selected, rather than only the Lie algebra;
2. **`D-BUNDLE`:** an explicit natural construction gives a principal
   \(K\)-bundle with its actual topology and gauge automorphisms from data
   already charged elsewhere;
3. **`D-CONN`:** the construction has image containing a generic open subset
   of \(\mathcal A(P)\) with all 21 Pati--Salam directions and the correct
   inhomogeneous gauge law;
4. **`D-MATTER`:** it gives a propagating chiral \(\mathbf{16}\) and its
   operator/transformation law, rather than representation occurrence, a
   kernel or an index;
5. **`D-DYN`:** it fixes the physical action/couplings/reality/domain data used
   by the claimed theory.

Every credit must also identify which already-priced source datum performs the
work and must not hide an unselected internal geometry, embedding, module,
truncation or domain.  After the adversarial correction, `C-VF` passes
`D-BUNDLE` in the induced compatible-lift sector for either connected form:
\(P_\Delta\) is the selected compact/spin reduction already charged in
`R0-GLOBAL`, and fixed `F0-X` spin induces the compatible product lift.
It fails the other four credit tests by construction.  If any certificate
finding changes one component, only that component is recomputed.  A full
derivation is the special case in which all five entries become zero.

## 7. Exact certificate tests

The certificate will use exact integer/set arithmetic only.

### T1 — contract and prior-gate regression

Verify that the four source documents contain the exact E1 package, the
Gate-538 `(N1)--(N3)` scope, the Gate-589 zero-span verdict, and the Gate-593
two-global-form/genuine-line stop.  This prevents the classifier from silently
solving an older or weaker problem.

### T2 — Lie-algebra and connection-space counterchecks

Compute exactly:

- \(\dim\mathfrak k_{PS}=15+3+3=21\), rank \(3+1+1=5\);
- \(4\dim\mathfrak k_{PS}=84\) local connection coefficients;
- base-metric counts \(10\) before and \(6\) after four diffeomorphism
  functions, reported only under Gate 538's `(N1)--(N3)`;
- \(\dim\mathfrak{gl}(4)=16\), \(\dim\mathfrak a(4)=20\);
- \(\dim\mathfrak{so}(7)=21\), rank 3, and the first \(N\) with
  \(\operatorname{rank}\mathfrak{so}(N)\ge5\) is \(N=10\).
- \(\dim\operatorname{Sym}^2(\mathbb R^4)^*=10\), with the registered
  DeWitt split \(6+4\), so the `C-VF` carrier has exactly the required
  orthogonal algebra type after a separately chosen compact reduction.
- for oriented rank-four \(E\), expand the six roots \(x_i+x_j\) and four
  zero roots of \(\operatorname{Sym}^2E\) to verify exactly that
  \(w_1(\operatorname{Sym}^2E)=w_1(E)=0\) and
  \(w_2(\operatorname{Sym}^2E)=w_1(E)^2=0\); keep the choice of spin
  structure and the space/time-orientation hypothesis explicit.
- in the live time-oriented split \(TX=\mathbf1\oplus H\), compute
  \(V_-=\mathbf1\oplus H\) and
  \(V_+=\mathbf1\oplus\operatorname{Sym}^2_0H\), then verify
  \(w_2(V_-)=w_2(V_+)=w_2(TX)=0\) using the `F0-X` spin axiom.  This is the
  stronger test relevant to the product cover.

### T3 — global-form regression

Enumerate all 16 central elements of
\(\mathbb Z_4\times\mathbb Z_2\times\mathbb Z_2\), solve the two
\(\mathbf{16}\)-descent congruences, and recover exactly the identity and
\((2,1,1)\).  Check that this element is precisely
\((-1,-1)\in\operatorname{Spin}(6)\times\operatorname{Spin}(4)\), so the
maximal compact subgroup in \(\operatorname{Spin}(6,4)\) is the faithful
diagonal quotient.  Record that the product cover is a lift rather than an
embedded subgroup; check that its two obstruction classes equal
\(w_2(TX)=0\) in the live branch and that the fixed spacetime spin structure
supplies a compatible lift.  Genuine-line/theta data remain unselected.

### T4 — capability matrix

Represent `R0`--`R5` as an exact finite set.  Check that `C-PB` and `C-VF`
cover all six at their stated conditional grades, each other native alternative
misses at least one load-bearing requirement, and each registered completion
covers all six only after its named additions.  Check separately that `C-VF`
still marks reduction/global data, arbitrary connection, propagating field and
dynamics as inputs, records its topology restriction, and receives bundle
credit for the induced quotient bundle and its compatible product lift.  Do not
price an independent \(H^1\) ambiguity that has not been separated from the
fixed spacetime spin datum.

### T5 — partial-order laws and relative least element

Exhaustively verify reflexivity, antisymmetry on the registered distinct
vectors, and transitivity.  Under A1--A7 verify that the equivalence class
`{C-VF, C-PB[P=P_VF]}` is a least equality class in the registered preorder in
the induced compatible-lift sector,
that topology-general `C-PB` is its external-bundle fallback, and that each
remaining equivalence class either has a larger carrier vector or strictly
positive surplus.  Do not call either presentation the unique named minimum.
Re-run with bundle reuse credit disabled: unrestricted `C-VF` and `C-PB` must
become cost-equivalent rather than one being physically preferred.

### T6 — anti-weighting control

Construct a counterfactual candidate that earns connection credit
\(q_A=0\) but not bundle credit \(q_P=1\), and compare it with `C-VF`, which
earns \(q_P=0\) but not \(q_A=1\).  The two must be incomparable.  Exhibit two
positive scalar weight choices that pick opposite winners.  This proves that
axis-specific credits cannot be collapsed to an order-independent physical
ranking.

### T7 — stop-rule and language scan

Check that no emitted verdict contains `absolute minimum`, `uniquely forced by
geometry`, or a claim that the Gate-538 bound is sufficient.  Check that the
relative exit names A1--A7 and that an individual carrier-credit event changes
only its own axis and can change the Pareto/least verdict.

### T8 — sourced facts

Record the principal-connection, gauge-natural, metric-affine, Kaluza--Klein,
chirality and noncommutative-geometry facts as sourced assertions, separately
from computed checks.

## 8. Pre-registered kills and mandatory stops

- **K1 — stale target.** Fires if the contract no longer requires any of
  `R0`--`R5`, or if a required physical datum is omitted from the classifier.
- **K2 — Gate-538 overreach.** Fires if the result uses the 6-versus-21 count
  without `(N1)--(N3)`, calls it sufficient, or turns it into a universal
  categorical no-go.
- **K3 — dimension numerology.** Fires if
  \(\dim\mathfrak{so}(7)=21\) is treated as an algebra embedding or a KK model.
- **K4 — wrong-connection pass.** Fires if a \(GL(4)\), affine,
  family/commutant, flat or reducible connection is counted as `R2-CONN`.
- **K5 — global/local conflation.** Fires if the local \(\mathbf{16}\) or
  anomaly cancellation selects cover, quotient, genuine lines or theta data.
- **K6 — representation/field conflation.** Fires if occurrence, branching,
  index or a kernel is counted as a propagating chiral field with dynamics.
- **K7 — hidden scalar score.** Fires if heterogeneous data are summed with
  unregistered weights, or if incomparable vectors are ranked anyway.
- **K8 — unearned or coupled credit.** Fires if a carrier is erased without its
  named axis test, or if bundle credit is used to erase connection, matter or
  dynamics cost.
- **K9 — literature/exhaustiveness overclaim.** Fires if a source is reported
  as proving more than it does, or the five-template census is called universal.
- **K10 — machinery failure.** Fires on a source regression, arithmetic,
  centre, coverage or partial-order failure.
- **K11 — reuse-as-derivation.** Fires if `C-VF` is said to derive its compact
  reduction, global/line data, arbitrary connection, propagating field or
  action, or if its restricted bundle topology is omitted.
- **K12 — spin-existence overreach.** Fires if the splitting computation is
  made without the orientation hypothesis or is said to select a space/time
  orientation, spin structure, compact reduction, global form or line theory.
- **K13 — compact-subgroup/global-form conflation.** Fires if
  \(\operatorname{Spin}(6)\times\operatorname{Spin}(4)\) is called an embedded
  maximal compact subgroup of \(\operatorname{Spin}(6,4)\), if the product
  lift is declared obstructed despite `F0-X`, or if its bundle credit is said to
  select the physical global form or genuine lines.
- **K14 — presentation-as-minimum.** Fires if `C-VF` rather than the equality
  class \(\{\texttt{C-VF},\texttt{C-PB[P=P_VF]}\}\) is called the unique named
  minimum of the registered preorder.

Mandatory stops:

- **STOP D (credit change):** if one candidate passes any additional carrier
  test, stop the frozen least verdict, change only that component and recompute
  the preorder/Pareto set.  If all five pass, report a full derivation.
- **STOP P (partial order):** if there is no least element but several Pareto
  minima, report the Pareto set; do not choose by prose.
- **STOP G (global data):** if \(K\) or \(\mathscr L\) is absent, report the
  candidate incomplete even if its Lie algebra and local anomalies work.
- **STOP M (matter):** if no propagating chiral field/operator is supplied,
  report a kinematic or index construction, not a physical extension.
- **STOP S (scope):** if changing A1--A7 changes the winner, state the
  dependence and make no absolute claim.
- **STOP T (topology):** if the desired physical bundle is not isomorphic to a
  maximal-compact/spin reduction of the pulled-back vertical frame bundle or
  its compatible product lift, `C-VF` is unavailable there; fall back to
  `C-PB` or supply a new topology-changing mechanism.
- **STOP W (orientation):** the computed \(w_2\)-vanishing removes the ordinary
  spin obstruction only after the required orientation and time orientation
  are fixed.  The product-lift result additionally uses the `F0-X` spin axiom.
  If those admitted structures are absent, do not promote the corresponding
  `C-VF` claim.

## 9. Declared exits

- **EXIT REUSED/RESTRICTED-DIRECT EQUALITY CLASS LEAST IN REGISTERED PREORDER /
  RELATIVE ONLY.** The pulled-back vertical
  bundle, full orthonormal frame bundle and chosen compact/spin reduction give a
  valid principal-bundle home for the physical extension.  With an arbitrary
  connection, propagating chiral field and action still declared, the equality
  class `C-VF = C-PB[P=P_VF]` is least in the registered preorder under A1--A7
  in the induced compatible-lift sector.  Neither presentation is a unique
  named minimum.  Its one real credit is
  \(q_P:1\to0\).  It is not a full derivation,
  it does not select the compact reduction or global/line theory, and it applies
  only to the induced topological sector.  `C-PB` remains the topology-general
  fallback.  The exact splitting check proves that oriented
  \(\operatorname{Sym}^2T^*X\) has no \(w_2\) obstruction, not that any of
  those choices or dynamics are derived.  In the live `F0-X` spin branch the
  two definite-summand obstructions also vanish, so the compatible product lift
  receives the same bundle credit without selecting the cover physically.

- **EXIT DIRECT LEAST / RELATIVE ONLY.** All exact regressions pass; no
  candidate earns enough axis-specific credit to dominate, but `C-VF` fails its spin/reduction/topology or
  transformation-law test; `C-PB` is then the unique least completion under
  A1--A7.  Cartan, KK and finite/groupoid versions remain viable larger
  organizations rather than derivations.
- **EXIT PARETO / NO UNIQUE MINIMUM.** The completed candidates are
  incomparable in the registered order or a credit event invalidates the
  zero-surplus baseline.  Report the Pareto front and the missing comparison
  axiom.
- **EXIT GEOMETRIC OR ALGEBRAIC REDUCTION.** A concrete alternative passes all
  all five carrier-credit tests with strictly lower carrier cost.  The direct extension is not
  minimal; name the successful functor and the assumptions that license it.
- **EXIT MACHINERY FAILURE.** Any exact regression, coverage or order check
  fails.  No classification is promoted.

**Disclosed pre-run expectations:** the initial four-template registration
expected `EXIT DIRECT LEAST / RELATIVE ONLY`.  After the user-directed pre-run
addition of `C-VF`, the amended expectation is
`EXIT VERTICAL-FRAME REUSE LEAST / RELATIVE ONLY`.  This is not a forecast that
the reused bundle is aesthetically or physically preferred.  It is the
bookkeeping expectation under A7, conditional on the induced topological
sector, with all actual gauge/matter dynamics still supplied.  The post-run
adversarial audit supersedes the unique-presentation and quotient-only parts of
that expectation with the equality-class exit above.

## 10. Primary and authoritative sources

- C. Ehresmann, [*Les connexions infinitésimales dans un espace fibré
  différentiable*](https://www.numdam.org/item/SB_1948-1951__1__153_0/),
  Séminaire Bourbaki 24 (1952), pp. 153--168.
- C. N. Yang and R. L. Mills, [*Conservation of Isotopic Spin and Isotopic
  Gauge Invariance*](https://doi.org/10.1103/PhysRev.96.191), Phys. Rev. 96
  (1954) 191--195.
- D. J. Eck, [*Gauge-Natural Bundles and Generalized Gauge
  Theories*](https://bookstore.ams.org/MEMO/33/247), Memoirs AMS 247 (1981).
- F. W. Hehl, J. D. McCrea, E. W. Mielke and Y. Ne'eman,
  [*Metric-Affine Gauge Theory of Gravity*](https://arxiv.org/abs/gr-qc/9402012),
  Phys. Rep. 258 (1995) 1--171.
- T. Kaluza, [*On the Unification Problem in
  Physics*](https://arxiv.org/abs/1803.08616), translation of the 1921 paper;
  O. Klein, [*The Atomicity of Electricity as a Quantum Theory
  Law*](https://doi.org/10.1038/118516a0), Nature 118 (1926) 516.
- E. Witten, [*Search for a Realistic Kaluza--Klein
  Theory*](https://doi.org/10.1016/0550-3213(81)90021-3), Nucl. Phys. B 186
  (1981) 412--428.  It is used here as evidence that chiral matter is a
  separate nontrivial compactification problem, not as a universal no-go.
- A. Connes, [*Gravity Coupled with Matter and Foundation of Non-Commutative
  Geometry*](https://arxiv.org/abs/hep-th/9603053), Commun. Math. Phys. 182
  (1996) 155--176; A. H. Chamseddine and A. Connes, [*The Spectral Action
  Principle*](https://arxiv.org/abs/hep-th/9606001), Commun. Math. Phys. 186
  (1997) 731--750.
- J. W. Milnor and J. D. Stasheff, *Characteristic Classes*, Princeton
  University Press (1974), for the splitting principle and the standard
  \(w_2\) spin obstruction.  The specific
  \(w(\operatorname{Sym}^2E)\) expansion used here is computed by the Gate-596
  certificate rather than attributed to the source.
- H. B. Lawson, Jr. and M.-L. Michelsohn, *Spin Geometry*, Princeton
  University Press (1989), for the Clifford-group construction and spin
  lifting framework.  The finite kernel identification
  \((-1,-1)\leftrightarrow(2,1,1)\) is checked directly here.  The standard
  obstruction theory for a central \(\mathbb Z_2\)-bundle lift places the
  obstruction in \(H^2(X;\mathbb Z_2)\) and, when it vanishes, makes lift
  choices an \(H^1(X;\mathbb Z_2)\)-torsor.  The corrected certificate computes
  that the relevant definite-summand obstruction is \(w_2(TX)=0\) under
  `F0-X`; it does not infer that the abstract torsor is an additional physical
  datum independent of the fixed spacetime spin structure.

Computed checks will cover only finite arithmetic, centre characters,
registered capability data and the finite partial order.  Statements about
what geometric frameworks mean and what the cited constructions supply will be
reported separately as sourced assertions.  The literature list is not a proof
that no unlisted ontology exists.

*(The original registration and amendments 1--2 were written before
`scripts/596_minimal_physical_extension_classification.py` was written.
Amendments 3--4 and their matching exact checks were added after the file was
drafted but before its first execution.  Everything above was frozen before
any Gate-596 certificate run.)*

## 11. Evaluation

### 11.1 Execution record

The original preregistered run eventually returned 77/77 computed checks and
13 sourced assertions. Its quotient-only product-cover stop and unique
named-presentation verdict were later challenged by an adversarial topology
audit. That audit identified a missing test: the two definite summands must be
checked separately, not only their rank-ten sum. The correction above was
therefore made transparently after the original run.

The corrected certificate now returns:

    COMPUTED: 90/90 passed, 0 failed
    ASSERTED: 14 (each with a named source)

    EXIT REUSED/RESTRICTED-DIRECT EQUALITY CLASS LEAST IN REGISTERED
    PREORDER / RELATIVE ONLY -- {C-VF, C-PB[P=P_VF]} is a least equality
    class only under A1--A7 in the induced compatible-lift sector; q_P
    alone is reused; the compact reduction, physical global/line theory,
    A, psi and S remain inputs; the embedded compact is the diagonal
    quotient, while fixed F0-X spin supplies a compatible product-cover
    lift without selecting it.

No kill fired.

### 11.2 Exact findings

1. The independent dimension and rank controls pass. They rule out the native
   four-dimensional `GL(4)`/affine carrier and the tempting
   \(\dim\mathfrak{so}(7)=21\) coincidence as solutions of `R2-CONN`. The
   Gate-538 6-versus-21 count is used only under `(N1)--(N3)`.
2. For oriented rank-four \(E\), the exact root expansion gives
   \(w_1(\operatorname{Sym}^2E)=0\) and
   \(w_2(\operatorname{Sym}^2E)=0\). The pulled-back vertical carrier is
   therefore free of the ordinary total spin obstruction after orientation is
   fixed. This total calculation alone does not decide whether both definite
   subbundles lift.
3. The compact-product kernel is exactly
   \(\Delta=\{(0,0,0),(2,1,1)\}\). Hence the compact subgroup inside
   \(\operatorname{Spin}(6,4)\) is the faithful diagonal quotient
   \(K_\Delta\), matching Gate 593. The product cover is a lift of this
   embedded subgroup, not a second embedded maximal compact.
4. In the live time-oriented splitting \(TX\cong\mathbf1\oplus H\),

   \[
   V_-\cong\mathbf1\oplus H,
   \qquad
   V_+\cong\mathbf1\oplus\operatorname{Sym}^2_0H.
   \]

   The exact root computation gives

   \[
   w_2(V_-)=w_2(TX),
   \qquad
   w_2(V_+)=w_1(H)^2+w_2(H)=w_2(TX).
   \]

   `F0-X` fixes a spin spacetime, so both classes vanish. The fixed spacetime
   spin structure and time line induce a compatible product-cover lift. The
   abstract \(H^1(X;\mathbb Z_2)\)-torsor of possible lifts does not by itself
   prove an additional physical choice independent of that fixed datum.
5. In the induced compatible-lift sector, `C-VF` and
   `C-PB[P=P_VF]` have the same physical output tuple and cost vector.
   Relative to the topology-general direct package, vertical reuse removes
   exactly one independently declared carrier, \(q_P:1\to0\). It removes no
   other input, and the same credit applies to the quotient bundle and the
   compatible product lift.
6. Under A1--A7, the two presentations form the least **equality class**
   \(\{\texttt{C-VF},\texttt{C-PB[P=P_VF]}\}\) in the registered preorder and
   the registered Pareto front. Neither is a unique named minimum. With reuse
   credit disabled, topology-unrestricted `C-VF` and `C-PB` are
   cost-equivalent. Different axis credits can be incomparable, and positive
   scalar weights can reverse their ranking, so this is not an order-independent
   or absolute notion of simplicity.

### 11.3 Verdict and research consequence

The smallest registered **carrier package** inside the induced
compatible-lift sector is the equality class represented by the vertical-frame
route and the restricted direct presentation:

\[
 V_g=\operatorname{Sym}^2T^*X
 \longrightarrow \operatorname{Spin}(6,4)
 \longrightarrow
 \begin{cases}
 P_\Delta,\\
 P_{\rm cov}\text{ induced compatibly from fixed spacetime spin}.
 \end{cases}
\]

It must still be followed by an arbitrary physical connection and independently
supplied chiral field and action. This is a useful ontology reduction, not a
physical generation theorem. It reuses the bundle carrier but still leaves the
compact reduction, choice between global forms, genuine lines/theta data, all
21 connection directions, the propagating \(\mathbf{16}\), its operator and the
dynamics as inputs.

Accordingly:

- use the equality class `C-VF = C-PB[P=P_VF]` only when the desired bundle is
  the induced compact reduction or its compatible product lift;
- use topology-general `C-PB` as the honest fallback for sectors outside that
  induced class;
- do not invest in Cartan, higher-dimensional or finite/noncommutative
  machinery merely to repackage `E1-PHYS`: in this registered comparison each
  adds surplus and none earns connection, matter or dynamics credit;
- pursue any larger framework only if a concrete model can pass a new axis
  test, especially `D-CONN`, `D-MATTER` or `D-DYN`; that event triggers
  `STOP D` and a fresh Pareto computation;
- the next sharp question is no longer whether the live product lift is
  obstructed. It is whether the programme can select a physical global/line
  theory or construct \(A\), \(\psi\), or \(S\). A breakthrough would earn one
  of \(q_G,q_A,q_\psi,q_S=0\) without importing an equivalent datum elsewhere.

### 11.4 Corrected propagation semantics

The exact statement safe to propagate is:

> In the live `F0-X` spin branch, the pulled-back vertical-frame construction
> supplies an induced compact bundle \(P_\Delta\), and the exact definite-split
> calculation gives \(w_2(V_+)=w_2(V_-)=w_2(TX)=0\). Fixed spacetime spin
> therefore supplies a compatible product-cover lift. In the registered
> A1--A7 preorder, `C-VF` and `C-PB[P=P_VF]` are two presentations of one least
> equality class. Only the bundle carrier is reused; the compact reduction,
> physical global/line theory, connection, propagating field, operator and
> action remain inputs.

The following stronger readings are excluded:

- the product cover is not the embedded maximal compact; \(K_\Delta\) is;
- vanishing of the live obstruction does not select the cover over the
  quotient, select genuine lines/theta data, or prove that every abstract
  \(K_\Delta\)-bundle lifts;
- the abstract \(H^1\)-torsor does not establish an independent physical input
  once the fixed `F0-X` spin structure is already part of the contract;
- neither `C-VF` nor the vertical-frame mechanism is uniquely minimal outside
  the registered A1--A7 preorder;
- no connection, propagating \(\mathbf{16}\), transformation law, operator or
  dynamics is derived by this bundle reuse result.
