# Finite KO-6 minimal-repair classification gate (v94) — REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 602 — 2026-08-15**

**Certificate to be written only after this registration:**
`scripts/602_finite_ko6_minimal_repair_classification.py`

**Consumes:** the finite KO-6, Poincare/orientability and one-form gates
(scripts 287--291, 300, 303, 332, 337 and 352), the finite Pati--Salam
dynamical gates 409--412, and Gate 590.  This gate does not alter the physical
module, add a fitted coupling, or choose a vacuum before enumeration.

## 1. Question and scope boundary

The inherited finite geometry has two different statuses which must not be
conflated.

1. Its retained one-family particle/CPT carrier contains the Pati--Salam
   \(\mathbf{16}\), carries the KO-dimension-six signs, and obeys order zero.
   The reduced Standard-Model algebra admits the registered Dirac and
   rank-one Majorana block with ordinary first order.
2. The ordinary finite \(K_0\) intersection form has rank two, and the reduced
   three-summand module is not a strong represented Hochschild zero-cycle.
   The four-summand pre-equalizer restores strong zero-cycle orientability but
   remains rank two and a nonzero Majorana block violates ordinary first
   order.  Gates 337/352 separately give a real-dressed **chain-relative**
   duality repair; that is not an ordinary strict finite-triple repair.

Gate 590 also proves that no positive trace weight on the committed module
repairs either its gauge-normalization incidence relation or the rank-two
Majorana-vacuum preference.  A repair must therefore change the finite
module/calculus or remain explicitly relative.

The question is deliberately bounded:

> In the smallest one-central-point Krajewski enlargement of the retained
> three-vertex KO-6 module, can ordinary rational Poincare duality and strong
> orientability be restored while keeping the retained Pati--Salam
> \(\mathbf{16}\), KO-6/order-zero/order-one conditions, the physical gauge
> algebra, anomaly freedom, no additional fermion exotics, the registered
> scalar one-form content, the coupling normalization and the desired
> rank-one vacuum?  In the same finite setting, can a local represented
> family algebra generate noncommuting family coefficients without an extra
> continuous gauge/link sector or external spurions?

This is **not** a classification of every finite real spectral triple.  Every
negative result is restricted to the exact finite class below.

## 2. Frozen base data

Use the inherited 32-state one-family carrier in sector order
\((PL,PR,AL,AR)\), with its fixed \(J_F\) and \(\gamma_F\).  No base state or
base algebra action may be removed.  In particular, deleting the four-state
right-lepton/CPT support is forbidden even though it removes the strict
orientability obstruction.

The reduced algebra is

\[
 A_{\rm SM}=\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C),
\]

and, in the ordered \((M_3,\mathbb H,\mathbb C)\) basis, its exact ordinary
intersection form is

\[
 I_{\rm SM}=
 \begin{pmatrix}
 0&-2& 2\\
 2& 0& 2\\
 -2&-2&0
 \end{pmatrix}.
\]

The parent Pati--Salam algebra is

\[
 A_{\rm PS}=M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R,
\]

with exact pairing, in that order,

\[
 I_{\rm PS}=
 \begin{pmatrix}
 0&-2&2\\
 2&0&0\\
 -2&0&0
 \end{pmatrix}.
\]

Both matrices are antisymmetric, even and rank two.  The four-summand
pre-equalizer

\[
 A_N=M_3(\mathbb C)\oplus\mathbb C_\ell\oplus
 \mathbb H_L\oplus\mathbb C_R
\]

has the already certified rank-two pairing and is the unique inherited
central split tested below.  It adds no carrier state, is strongly
zero-cycle-orientable on the inherited representation, but does not satisfy
ordinary Poincare duality; a nonzero Majorana edge violates its ordinary
first-order condition.

The accepted comparison notions are kept separate:

- **PD-R:** ordinary rational nondegeneracy, \(\det I\ne0\);
- **PD-Z:** integral unimodularity, \(|\det I|=1\), recorded as a stronger
  diagnostic rather than silently required by the usual finite-triple
  nondegeneracy test;
- **OR-0:** strong zero-cycle orientability,
  \(\gamma_F\in\operatorname{span}_{\mathbb R}\pi(A)J\pi(A)J^{-1}\);
- **PD-REL:** the already proved chain-relative, weak-reduced, real-dressed
  duality of Gates 337/352.

PD-REL may survive when PD-R or OR-0 fails.  It cannot be relabelled as an
ordinary Krajewski repair.

## 3. Frozen strict one-point search class

### 3.1 Central-split branch

The no-new-state split branch consists only of the inherited
\(A_N\to A_{\rm SM}\) equalizer pair.  Its exact pairing rank,
orientability, continuous central-unitary count, Majorana first-order defect
and scalar one-form implication are regressed.  No other representation is
silently substituted.

### 3.2 One-added-point branch

For each of \(I_{\rm SM}\) and \(I_{\rm PS}\), adjoin one new complex central
vertex \(x\).  Add at most one multiplicity-one, \(J\)-complete bimodule-arrow
orbit from \(x\) to each old vertex.  KO-6 conjugation/CPT doubling makes the
new intersection entries even, so the complete bounded extension is

\[
 I(v)=
 \begin{pmatrix}
 &&&v_1\\
 &I_0&&v_2\\
 &&&v_3\\
 -v_1&-v_2&-v_3&0
 \end{pmatrix},
 \qquad v_i\in\{-2,0,2\}.
\]

There are exactly \(27\) vectors per base, including the zero vector, hence
\(54\) registered cases.  The arrow cost is

\[
 c(v)=\frac{|v_1|+|v_2|+|v_3|}{2}.
\]

No arrows between old vertices, second new vertex, multiplicity above one,
non-semisimple algebra, nonassociative algebra, leptoquark representation, or
unbounded multiplicity is in this gate.  A result outside this class is a new
model, not a counterexample to this enumeration.

The retained base \(\mathbf{16}\), its \(J,\gamma\), and every existing
Dirac edge are fixed.  On an added arrow orbit there are two declared Dirac
branches:

1. **inactive:** the new Dirac block is zero.  KO-6, order zero and ordinary
   first order then hold by direct sum, but the added fermions are massless;
2. **active:** a generic nonzero edge is switched on.  It must pass a new
   first-order audit and, when it links inequivalent supports, its commutator
   supplies a new scalar one-form channel.  This gate records that obligation;
   it does not assume the new potential selects a vacuum.

An auxiliary point declared nonfluctuated and nonphysical belongs to a
relative/coefficient formulation, not the strict one-point branch.

### 3.3 Physical-cost rules

- Every nonzero \(v_i\) is a new \(J\)-complete fermion bimodule orbit and is
  counted as an exotic relative to the retained field list.
- A new complex summand increases the continuous central-unitary rank by one
  after the same single unimodularity condition, unless an additional
  quotient/equalizer is supplied.  Such a quotient is new data.
- A \(J\)-complete vectorlike orbit passes the elementary local cubic, mixed
  and mod-two anomaly tests, but anomaly freedom does not make it
  non-exotic.
- If its Dirac edge is inactive, Gate 590's scalar potential is unchanged.
  If active, the one-form and scalar-potential problem must be recomputed and
  no rank-one conclusion is inherited.

## 4. Frozen generated-family-algebra subclass

For \(1\le m\le4\), enumerate every block-form unital complex star subalgebra
of \(M_m(\mathbb C)\), up to unitary equivalence, in the standard finite form

\[
 B=\bigoplus_{j=1}^k M_{n_j}(\mathbb C)\otimes1_{r_j},
 \qquad \sum_j n_jr_j=m.
\]

Repeated pairs are allowed and represent distinct central summands.  Record

\[
 \dim B=\sum_jn_j^2,
 \qquad \dim B'=\sum_jr_j^2,
 \qquad \dim\bigl(\mathfrak u(B)/\mathfrak u(1)\bigr)
 =\sum_jn_j^2-1.
\]

Only the following three implementations are admitted:

1. **local/fluctuated:** \(B\) is part of the represented local algebra;
2. **neutral:** the family Dirac coefficients commute with \(B\);
3. **coefficient-only:** \(B\) is outside the fluctuated observable algebra.

The exact trilemma target is:

- if \(B=\mathbb C1_m\), all commutators with \(B\) vanish, so no family
  tensor is generated by inner one-forms;
- if \(B\ne\mathbb C1_m\) is local, its traceless unitary Lie algebra has
  positive dimension, hence an additional continuous family gauge sector;
- if coefficients are neutral, they lie in \(B'\), are block diagonal across
  inequivalent central sectors, and cannot generate connected mixing across
  all \(m\) slots unless the action is scalar; if a Dirac edge violates this
  commutation, it is a charged link/scalar rather than a neutral derived
  Yukawa;
- if \(B\) is coefficient-only, arbitrary matrices may be allowed but their
  microscopic values and origin remain external, as in Gate 595.

This finite block classification does not cover nonassociative, genuinely
quantum-group, or unspecified twisted calculi.

## 5. Preregistered exact tests

### T0 — barrier and source census

Verify that this registration predates the certificate.  Regress the exact
base matrices and the Gate 409--412/590 verdict anchors.  Literature
statements are reported separately from computed results.

### T1 — base and central-split classification

Compute exact ranks, determinants and radicals of \(I_{\rm SM}\),
\(I_{\rm PS}\) and the registered \(I_N\).  Record separately that \(A_N\)
passes OR-0, fails PD-R, and fails ordinary first order for nonzero Majorana
data.  Regress the determinant \(\pm1\) of the chain-relative real-dressed
pairing without calling it an ordinary intersection form.

### T2 — exhaustive one-point pairing enumeration

Enumerate all 54 cases with exact integer arithmetic.  Verify the Pfaffian
identity

\[
 \det I(v)=
 \bigl(I_{12}v_3-I_{13}v_2+v_1I_{23}\bigr)^2.
\]

Classify the PD-R cases, the minimum arrow cost, the factor vertices that can
repair each base, and the absence of PD-Z because all entries are even.

### T3 — KO-6, order conditions, exotics and anomalies

For every minimum-cost PD-R extension, check:

- the inherited \(\mathbf{16}\) is retained;
- the inactive added orbit is a KO-6 \(J\)-complete direct summand and obeys
  order zero/one;
- it is nevertheless a massless exotic;
- its vectorlike charge pair has vanishing linear/cubic/mixed anomaly sums and
  even mod-two doublet parity;
- activating it creates an unproved first-order/one-form/vacuum obligation.

### T4 — gauge, one-form, coupling and vacuum implications

Count the central unitary rank before and after the added complex point.  For
the minimum one-arrow Pati--Salam candidates, show that a positive trace
contribution can shift at most one of the three equal base gauge norms, so at
least two remain equal and the three-distinct data-forced target cannot be
matched.  Record that inactive edges leave Gate 590's factor-four rank-two
preference unchanged; active edges define a new scalar model and cannot inherit
a rank-one vacuum.

### T5 — generated-family-algebra enumeration

Enumerate all block types for \(m\le4\), verify the algebra/commutant/gauge Lie
dimensions, and test the trilemma.  Include explicit \(m=2\) and \(m=3\)
representatives.  No generic external Yukawa matrix is counted as generated.

### T6 — joint candidate and scope audit

A strict success must simultaneously pass the retained-\(\mathbf{16}\), KO-6,
order-zero, order-one, PD-R, declared orientability, physical-gauge,
anomaly, no-exotic, one-form, gauge-normalization and rank-one-vacuum columns.
List every failure column rather than choosing a favourite repair after seeing
the output.

## 6. Success criteria and hard kills

### Strict success

At least one enumerated strict candidate must satisfy all of the following:

1. retained Pati--Salam \(\mathbf{16}\) and CPT carrier;
2. KO-6 reality/grading, order zero and ordinary first order with its required
   nonzero mass/Majorana edges;
3. PD-R and the declared OR-0 test;
4. exactly the registered continuous gauge algebra and anomaly freedom;
5. no additional massless or massive fermion exotic;
6. no scalar one-form beyond the declared desired sector;
7. a canonical gauge-normalization relation not already excluded by Gate 590;
8. a bounded scalar functional with an isolated rank-one Standard-Model
   vacuum; and
9. no fitted trace weight, generator coefficient, or inserted
   \(+\kappa_\Delta q\).

### Kills

- **K0:** create or run the script before this finite class and exits are
  frozen.
- **K1:** promote the bounded result to all finite spectral triples.
- **K2:** call PD-REL an ordinary strict pairing or use the relative cocycles
  as hidden new particles.
- **K3:** delete the right-lepton/CPT support or otherwise fail to retain the
  Pati--Salam \(\mathbf{16}\).
- **K4:** call a zero-Dirac added orbit massive, or omit it from the exotic
  count.
- **K5:** call a new central point gauge-free merely by declaring it
  nonfluctuated; that is a coefficient/relative branch.
- **K6:** use vectorlike anomaly cancellation as proof that an added state is
  absent.
- **K7:** conflate rational nondegeneracy with integral unimodularity.
- **K8:** insert noncommuting family matrices into \(D_F\) and report them as
  generated by the family algebra.
- **K9:** infer the Gate 590 coupling or vacuum rescue without recomputing the
  changed one-form/potential.
- **K10:** count a cited classification theorem or an older numerical gate as
  a new computed check.

## 7. Preregistered exits

- **EXIT STRICT MINIMAL REPAIR:** at least one candidate passes every strict
  success column.  Its exact algebra, module, Dirac graph and physical
  consequences are printed.
- **EXIT RELATIVE-ONLY / NO ZERO-COST STRICT REPAIR:** PD-R extensions exist
  algebraically but every one adds gauge/exotic/one-form costs or loses an
  order/vacuum condition; the only zero-new-particle duality repair in the
  registered record is PD-REL.  The family enumeration yields the stated
  trilemma rather than a generated flavour or amplification selector.
- **EXIT NEW-MODEL CANDIDATE:** a bounded candidate repairs the strict
  kinematics but necessarily changes the gauge or scalar theory.  It is
  reported as a new model requiring a separate dynamics gate, not as a rescue
  of the committed finite triple.
- **EXIT MACHINERY FAILURE:** an exact matrix, Pfaffian, enumeration, source
  boundary or static consistency check fails.

## 8. Primary-source boundary

Primary references are used only for their bounded roles:

1. T. Krajewski, *Classification of Finite Spectral Triples*,
   [arXiv:hep-th/9701081](https://arxiv.org/abs/hep-th/9701081): finite
   matrix/diagram classification and the interpretation of diagram vertices
   and links.
2. A. Connes, *Noncommutative Geometry and the Standard Model with Neutrino
   Mixing*, [arXiv:hep-th/0608226](https://arxiv.org/abs/hep-th/0608226): the
   KO-dimension-six finite Standard-Model construction.
3. C. A. Stephan, *Almost-Commutative Geometry, Massive Neutrinos and the
   Orientability Axiom in KO-Dimension 6*,
   [arXiv:hep-th/0610097](https://arxiv.org/abs/hep-th/0610097): the
   orientability cost of realistic right-handed-neutrino sectors.
4. A. H. Chamseddine, A. Connes and W. D. van Suijlekom, *Beyond the Spectral
   Standard Model: Emergence of Pati--Salam Unification*,
   [arXiv:1304.8050](https://arxiv.org/abs/1304.8050): the Pati--Salam and
   beyond-first-order scalar-calculus boundary.

The exact inherited matrices, Gate 590 incidence relation and scalar-potential
orientation are programme computations, not attributed to these sources.

## 9. Hard stop

No exit derives observed coupling values, a vacuum, a family multiplicity, or
Yukawa matrices outside its exact finite class.  A nondegenerate intersection
matrix is not by itself a physical model.  A family algebra which merely
permits a coefficient is not a microscopic origin for that coefficient.

*(Everything above this line was frozen before
`scripts/602_finite_ko6_minimal_repair_classification.py` was created or
executed.)*

## 10. Evaluation

### 10.1 Execution record

Two preliminary shell launches did not execute the certificate: the first
found no `python` alias, and the second resolved the interpreter but not the
ampersand-containing workspace path.  They produced no mathematical result.
The first executed certificate returned **66/67 computed/static checks** and
**4 separately reported sourced assertions**.  Its only failure was a static
needle which searched across an intentional Markdown line break in the frozen
sentence that no base state or action may be removed.  The check was changed
to search the already-defined whitespace-normalized note.  No matrix, search
class, success criterion, kill, source claim, or verdict logic changed.

The final certificate returned **67/67 computed/static checks**, **0
failures**, and **4 separately reported sourced assertions**.  The sourced
assertions are not included in the computed count.

### 10.2 Exact bounded classification

The certificate enumerates all **54** registered one-point cases: 27 vectors
for each of the frozen Standard-Model and Pati--Salam three-vertex pairings.
It finds:

- **20** PD-R extensions of the Standard-Model pairing and **18** PD-R
  extensions of the Pati--Salam pairing;
- minimum cost one J-complete arrow orbit in both branches;
- minimum Standard-Model repair vertices
  \(\{M_3(\mathbb C),\mathbb H,\mathbb C\}\), with both arrow signs, hence
  six signed minima;
- minimum Pati--Salam repair vertices \(\{\mathbb H_L,\mathbb H_R\}\), with
  both signs, hence four signed minima; and
- **no PD-Z extension**: the even KO-6 incidence entries make every nonzero
  four-by-four determinant a multiple of \(16\).

The determinant result is exact.  For an added vector
\(v=(v_1,v_2,v_3)\),
\[
 \det I(v)=
 \bigl(I_{12}v_3-I_{13}v_2+v_1 I_{23}\bigr)^2.
\]
Thus the bounded search really does contain algebraic rational-PD repairs; it
does not merely fail to find any.  What fails is their simultaneous physical
admissibility.

### 10.3 Why none is a zero-cost strict repair

Every candidate is additive and retains the inherited Pati--Salam
\(\mathbf{16}\), but a nonzero incidence vector is a new J-complete fermion
orbit.  With \(D_{\rm new}=0\), the direct sum retains KO-6, order zero and
order one, but the new states are massless exotics.  With an active Dirac edge,
the candidate opens a new one-form/scalar channel whose first-order condition
and vacuum must be recomputed; it cannot inherit the old scalar result.

The vectorlike J-complete anomaly stencil cancels the local linear, cubic,
mixed and mod-two doublet tests used here.  This is an anomaly check, not a
mechanism that removes the new matter.  The added complex central vertex also
adds one continuous central gauge direction after the same unimodularity
count.  Declaring that direction nonfluctuated would move to a coefficient or
relative branch and is excluded by K5.

The disjoint one-point addition leaves the frozen right-lepton support
unchanged, so the inherited OR-0 failure remains.  Conversely, the inherited
four-summand central split \(A_N\) repairs OR-0 without adding particles, but
its ordinary intersection matrix has rank two and determinant zero, and a
nonzero Majorana edge fails ordinary first order.  Its exact chain-relative
pairing has determinant \(-1\), but this is PD-REL rather than an ordinary
Krajewski intersection form.  The strict and relative repairs are therefore
complementary, not one hidden joint repair.

The minimum Pati--Salam PD-R orbit shifts only the \(H_L\) or \(H_R\) trace
normalization.  It leaves two canonical gauge norms equal while the registered
data-forced target has three distinct inverse-square norms, and it breaks the
left/right equality of the original Pati--Salam normalization.  Inactive
orbits leave Gate 590's rank-two/factor-four vacuum obstruction unchanged;
active orbits define a new scalar model.  Neither branch derives the observed
couplings or an isolated rank-one vacuum.

### 10.4 Generated-family-algebra trilemma

The exact block enumeration finds respectively **1, 3, 5, and 11** unitary
family-algebra types for \(m=1,2,3,4\).  For
\[
 B=\bigoplus_j M_{n_j}(\mathbb C)\otimes 1_{r_j},
 \qquad \sum_j n_jr_j=m,
\]
it verifies
\(\dim B=\sum_jn_j^2\),
\(\dim B'=\sum_jr_j^2\), and
\(\dim(\mathfrak u(B)/\mathfrak u(1))=\dim B-1\).

Already for \(m=2\), the exhaustive types are
\(\mathbb C1_2\), \(\mathbb C\oplus\mathbb C\), and
\(M_2(\mathbb C)\).  The scalar action has no inner family commutator and so
does not generate mixing; every non-scalar local action that can generate a
family tensor has a positive-dimensional relative family gauge/link sector;
and matrices kept gauge-neutral lie in the commutant and are block constrained
unless the algebra action is scalar.  Coefficient-only scalar family action
exists for every tested \(m\), so this classification does **not** select
\(m=1\) or derive three generations.

### 10.5 Verdict and scope

**EXIT RELATIVE-ONLY / NO ZERO-COST STRICT REPAIR.**  In the preregistered
one-central-vertex class, ordinary PD-R repairs exist, but none simultaneously
passes the retained-\(\mathbf{16}\), KO-6/order, OR-0, exact gauge, no-exotic,
one-form, gauge-normalization and rank-one-vacuum requirements.  The only
zero-new-particle nondegenerate pairing in the registered record is the
chain-relative PD-REL comparison, which is not an ordinary strict finite
triple.  The bounded family-algebra classification yields a trilemma, not a
generation-amplification selector.

This is a complete classification of the frozen 54-case incidence search and
the stated \(m\le4\) block-form family subclass.  It is **not** a no-go theorem
for all KO-6 finite spectral triples, larger algebra extensions, Morita or
twisted/relative geometries, noncentral new vertices, or a separately derived
new scalar theory.
