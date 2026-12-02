# Lambda/HDA bridge necessity gate (v94) -- REGISTRATION WRITTEN BEFORE EVALUATION

**Gate 603 -- 2026-08-15**  
**Certificate:** `scripts/603_lambda_hda_bridge_necessity.py`  
**Registration status:** this question, its tests, kills, exits, rails, and
source scope were fixed before the certificate was written or run.  
**Consumes:** Gate 588, `FOUNDATION_CONTRACT_v94.md`, the programme DeWitt
convention, and the primary ADM/HDA literature.  
**Does not edit:** the monolith, foundation contract, shared ledgers, gate
index, publication packages, or any earlier gate.

## 1. Question

Gate 588 established a real but conditional numerical coincidence:

\[
  \lambda_{\mathrm{HKT,momentum}}=-\frac12
  =\lambda_{\mathrm{programme}}
\]

in three spatial plus one spacetime dimension.  It did not establish that the
bare metric-bundle ontology supplies the spatial canonical structures needed
to compare those two forms.  This gate asks the sharper necessity question:

> Can oriented, time-oriented Lorentzian metric data select, in a
> Diff-natural/Lorentz-natural way, the observer, spacelike splitting,
> canonical phase space, and cotangent-to-fibre bridge needed to turn the HDA
> theorem into an unconditional derivation of the programme value
> \(\lambda=-1/2\)?

The allowed positive result must be an actual natural construction, not the
statement that a foliation exists after a choice.  The allowed negative result
is correspondingly scoped: it may rule out a universal local natural
observer/foliation selector, but it may not rule out nonlocal, boundary-driven,
matter-clock, globally chosen, or background-dependent splittings.

## 2. Frozen objects and input boundary

At a point let \((V,q)\) be oriented and time-oriented, with
\(q=\operatorname{diag}(1,-1,-1,-1)\), and let
\(H=\operatorname{SO}_{0}(1,3)\).  The connected isotropy still contains all
spatial rotations and boosts.  Time orientation selects one component of the
timelike cone; it does not select a unit vector in that component.

A **zero-order Lorentz-natural observer** is an equivariant rule assigning a
future unit timelike vector, its timelike line, or equivalently its
\(q\)-orthogonal rank-three spatial projector to \(q\).  A **finite-order local
natural observer** may also use a finite jet of \(q\), but must be defined for
all metrics in the programme's stated domain and commute with local
diffeomorphisms.  Evaluating such a rule on the flat Minkowski germ leaves the
full proper-orthochronous Lorentz isotropy available.

The following data are *not* silently included in `F0-Y`/`F1-G` and remain
named inputs unless independently derived:

1. a future unit normal or timelike line;
2. a spacelike distribution, hypersurface embedding, foliation, or temporal
   function (and global hyperbolicity if used to obtain one globally);
3. the ADM configuration/cotangent phase space \((\gamma_{ij},\pi^{ij})\),
   including density convention, lapse/shift convention, and boundary class;
4. the musical/dedensitizing momentum bridge from \(\pi^{ij}\) to a covariant
   spatial fibre variation;
5. Lorentzian embeddability, hypersurface-deformation/path independence,
   locality/regularity, and the HKT time-reversal hypothesis;
6. any nontrivial self-inverse/trace-reversal principle used to distinguish
   \(-1/2\) from other DeWitt coefficients; and
7. the overall metric normalization if a dimensionful scalar-curvature
   magnitude is used.

## 3. Preregistered exact tests

### T1 -- no isotropy-fixed observer

Use exact rational matrices for the three spatial rotations and three boosts
in \(\mathfrak{so}(1,3)\).  Check

\[
 A^{T}q+qA=0
\]

for every generator and compute the common fixed space in \(V\) and \(V^*\).
The required result for an obstruction is zero-dimensional.  This is stronger
than saying that no preferred coordinate was guessed: equivariance forces the
value of every natural vector/covector rule at the base metric to be fixed by
the isotropy.

### T2 -- no natural timelike line or spatial projector

Solve the exact commutant equations \([P,A]=0\) for all six generators.  If
the commutant of the standard Lorentz module is only \(\mathbb R I\), its only
idempotents are \(0\) and \(I\).  Hence there is no invariant rank-one
timelike projector and no invariant rank-three spatial projector.  Because a
timelike line canonically gives its \(q\)-orthogonal projector, this also rules
out an invariant timelike line.

### T3 -- finite-jet flat-germ hard stop

Check exactly that the affine Lorentz transformations preserve the constant
Minkowski metric and all of its derivative jets.  Any universal finite-order
Diff-natural selector evaluated on that germ would therefore have to survive
T1/T2.  Failure there proves a no-go for a universal local finite-jet
normal/foliation selector on the full Lorentzian-metric domain.

This test does not address a nonlocal selector on a restricted class of
spacetimes.  In particular, the existence of smooth Cauchy temporal functions
on globally hyperbolic spacetimes is recorded as an existence theorem, not a
canonical choice theorem.

### T4 -- restriction and momentum transport preserve every lambda

For

\[
 q=dt^2-\gamma,\qquad h=0\oplus(-s),
\]

compare separately the trace-free and trace-rank-one coefficient matrices and
require the polynomial identity

\[
 G^{(4)}_{\lambda}(0\oplus-s,0\oplus-t)
 =B^{(3)}_{\lambda}(s,t)
\]

for **all** \(\lambda\), not only at \(-1/2\).  Then use a nontrivial exact
positive diagonal \(\gamma\) and the Gate-588 bridge

\[
 s_{ij}=\gamma^{-1/2}\gamma_{ik}\gamma_{jl}\pi^{kl}
\]

to compare the base and trace terms separately.  A supplied normal/splitting
and supplied momentum bridge therefore transport the family; by themselves
they cannot select a point of it.

### T5 -- strongest exact conditional HDA theorem

Under the explicitly named canonical/HDA/HKT package, require in spatial
dimension \(d=3\)

\[
 \lambda_{\rm Ham}=-\frac1{d-1}=-\frac12,
 \qquad
 I_3(-1/2)=-1,
\]

where \(I_d(\lambda)=-\lambda/(1+d\lambda)\) is the inverse-form coefficient.
Transport the Hamiltonian co-metric, not the inverse velocity metric, through
T4.  The conditional bridge theorem is exact only when every datum in Section
2 remains visible in its premise.

### T6 -- three lambda statements kept separate

The certificate must distinguish:

1. **signature ray:** the full Lorentzian four-metric fibre has inertia
   \((6,4)\) for every \(\lambda<-1/4\), is degenerate at \(-1/4\), and has
   inertia \((7,3)\) for \(\lambda>-1/4\);
2. **exact point:** \(\lambda=-1/2\) is the nonzero four-dimensional fixed
   point of \(I_4\), and is the point conditionally matched by HDA/HKT in
   \(3+1\) dimensions; selecting the nonzero fixed point is itself the named
   trace-reversal input if HDA is not supplied; and
3. **normalized curvature:** in the programme's symmetric-space convention,
   the exact calculation gives \(R_F=-n(n-1)(n+2)/2=-36\) at \(n=4\), with
   the trace direction absent from the Ricci contraction.  It is independent
   of \(\lambda\) on the nondegenerate family and therefore cannot select
   \(-1/2\).  Under \(G\mapsto cG\), scalar curvature scales as \(c^{-1}\), so
   the number \(-36\) also presupposes the stated normalization.

The curvature check will be recomputed with exact standard-library arithmetic
from the symmetric-pair formula \(R(X,Y)Z=-[[X,Y],Z]\); no floating-point or
third-party linear algebra is admissible.

### T7 -- dependency and ledger accounting

Read the maintained contract and require that `F1-L` is still `[AX]`
`AX-LAMBDA`, while `F0-Y`/`F1-G` do not contain the observer, foliation,
canonical phase-space, momentum-bridge, path-independence, or trace-reversal
package.  Report both:

- whether a conditional restatement
  `AX-LAMBDA -> AX-HDA-BRIDGE` is available; and
- the exact number of foundational inputs deleted.

A more explanatory input is not a ledger reduction if it introduces the
structures needed to state the HKT theorem.

## 4. Preregistered kills

- **K1 -- natural observer exists:** fires if the Lorentz isotropy has a
  nonzero fixed vector/covector or a nontrivial equivariant projector.
- **K2 -- flat-jet escape:** fires against any claim that finite metric jets
  evade K1 on the full domain; the flat germ retains Lorentz isotropy at every
  finite order.
- **K3 -- foliation selects lambda:** fires if restriction to a supplied
  spacelike subspace or the supplied momentum bridge changes/selects
  \(\lambda\) rather than transporting every coefficient.
- **K4 -- velocity/momentum conflation:** fires if the ADM direct/velocity
  coefficient \(-1\) is used in place of the HKT Hamiltonian momentum
  coefficient \(-1/2\).
- **K5 -- signature pins exact lambda:** fires against any inference
  \((6,4)\Rightarrow\lambda=-1/2\); a second exact point on the open ray must
  exhibit the same inertia.
- **K6 -- curvature pins exact lambda or scale:** fires against using the
  normalized \(-36\) either to choose \(\lambda\) or to erase the overall
  normalization input.
- **K7 -- unconditional deletion:** fires against deleting `AX-LAMBDA` merely
  because the conditional HDA numerical match succeeds while any datum in
  Section 2 remains an input.

## 5. Preregistered exits

- **EXIT D -- NATURAL HDA BRIDGE DERIVED / LEDGER REDUCTION:** admissible only
  if T1--T3 find a Diff/Lorentz-natural construction from the maintained
  ontology, the canonical/HDA hypotheses are independently derived, and T4--T5
  close without a new named input.
- **EXIT N -- NO NATURAL OBSERVER/FOLIATION; EXACT CONDITIONAL HDA MATCH; ZERO
  LEDGER REDUCTION:** T1--T3 prove the local-natural obstruction, T4 proves
  that a chosen bridge transports rather than selects the family, and T5
  confirms the Gate-588 conditional match.  `AX-LAMBDA` may be exchanged for
  the richer `AX-HDA-BRIDGE`, but no foundational input is deleted.
- **EXIT M -- CONDITIONAL MATCH FAILS:** the restriction, momentum transport,
  or HDA coefficient does not match the programme convention exactly.

## 6. Rails and hard stop

- Orientation and time orientation may reduce the isotropy to its identity
  component; they may not be promoted to an observer vector.
- A theorem that globally hyperbolic spacetimes admit temporal functions may
  establish availability, but not natural uniqueness or canonicity.
- Matter clocks, curvature eigenvectors on generic metrics, boundary
  conditions, constant-mean-curvature slicing, harmonic time, and minimization
  prescriptions are legitimate future routes only as named restricted-domain
  inputs.  Degeneracies and the flat germ prevent them from proving a universal
  ontology-only selector without additional hypotheses.
- No spectrum, heat trace, gauge field, matter field, or physical compact
  reduction is inferred at this gate.
- No propagation or publication build is authorized.

## 7. Primary references fixed before evaluation

1. S. A. Hojman, K. Kuchar and C. Teitelboim,
   [*Geometrodynamics regained*](https://doi.org/10.1016/0003-4916(76)90112-3),
   *Annals of Physics* **96** (1976), 88--135.  Its uniqueness theorem is a
   theorem about a time-reversible canonical representation of hypersurface
   deformations with the spatial metric and conjugate momentum as canonical
   variables.
2. C. Teitelboim,
   [*How commutators of constraints reflect the spacetime
   structure*](https://doi.org/10.1016/0003-4916(73)90096-1),
   *Annals of Physics* **79** (1973), 542--557.  This is the primary
   path-independence/embeddability source and exposes spacetime signature in
   the normal-normal bracket.
3. B. S. DeWitt,
   [*Quantum Theory of Gravity. I. The Canonical
   Theory*](https://doi.org/10.1103/PhysRev.160.1113), *Physical Review*
   **160** (1967), 1113--1148.  The supermetric appears as the momentum
   coefficient in the Hamiltonian constraint.
4. A. N. Bernal and M. Sanchez,
   [*Smoothness of time functions and the metric splitting of globally
   hyperbolic spacetimes*](https://doi.org/10.1007/s00220-005-1346-1),
   *Communications in Mathematical Physics* **257** (2005), 43--50;
   [arXiv:gr-qc/0401112](https://arxiv.org/abs/gr-qc/0401112).  This supplies
   the restricted-domain existence result for smooth temporal/Cauchy
   splittings; it is not used as a canonical-selection theorem.

The natural-observer obstruction itself is certified below by the explicit
isotropy and flat-jet calculations, rather than delegated to a secondary
source.

*(Everything above this line was written before script 603 was written or
run.)*

---

## 8. Results

First certificate execution, using the bundled clean-room Python 3.11
interpreter:

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' scripts/603_lambda_hda_bridge_necessity.py
```

returned

```text
COMPUTED: 42/42 passed, 0 failed
ASSERTED: 4 (each with a named source)

K1 natural observer exists: did NOT fire
K2 flat-jet escape overclaim: FIRED
K3 foliation/bridge selects lambda: did NOT fire
K4 velocity/momentum conflation: did NOT fire
K5 signature pins exact lambda overclaim: FIRED
K6 normalized curvature pins lambda/scale overclaim: FIRED
K7 unconditional AX-LAMBDA deletion overclaim: FIRED

EXIT N -- NO NATURAL OBSERVER/FOLIATION; EXACT CONDITIONAL HDA MATCH;
ZERO LEDGER REDUCTION
```

The fired K2/K5/K6/K7 kills fire *against* the corresponding escape or
overclaim.  They are not certificate failures.

**EXIT N -- NO NATURAL OBSERVER/FOLIATION; EXACT CONDITIONAL HDA MATCH; ZERO
LEDGER REDUCTION.**

After Gate 603 was propagated, its monolith regression probe still expected
the superseded phrase ``independent of \(\lambda\) and signature.''  The
maintained text now states the sharper result, \(R_F=-36\) is
\(\lambda\)-independent but scale-dependent.  The interim post-propagation run
therefore reported 41/42 before the static probe was broadened to accept both
wordings; no mathematical check or verdict changed, and the final rerun
returned 42/42 plus four sourced assertions.

## 9. Exact no-natural-observer theorem

For the connected, orientation- and time-orientation-preserving Lorentz
isotropy, the certificate used the exact generators

\[
 J_{12},J_{13},J_{23},K_{01},K_{02},K_{03}
 \in\mathfrak{so}(1,3).
\]

Their common fixed spaces in \(V\) and \(V^*\) both have dimension zero.  The
linear system

\[
 [P,J_{ij}]=[P,K_{0i}]=0
\]

has rank \(15\) in \(16\) unknowns, so its commutant has dimension one and is
spanned by \(I\).  Consequently its only idempotents are \(0\) and \(I\):
there is no invariant rank-one timelike projector and no invariant rank-three
spatial projector.  A natural timelike line would produce the former by
\(q\)-orthogonal projection, so it is excluded as well.

This zero-order result extends to any **universal local finite-order** metric
rule.  On the flat Minkowski germ every positive-order metric jet vanishes and
the full proper-orthochronous Lorentz group fixes the germ.  Naturality would
force the proposed output at that germ to be one of the invariant objects just
ruled out.  Thus neither orientation, time orientation, nor finitely many
metric derivatives canonically produce the normal/foliation needed by ADM.

The scope is important.  This is not a theorem that globally hyperbolic
spacetimes lack foliations.  Bernal--Sanchez proves that they possess smooth
temporal/Cauchy splittings.  Choosing one, choosing a boundary prescription,
using a matter clock, or restricting to metrics with nondegenerate curvature
eigendata can evade the local no-go, but each is extra structure and none is a
universal selector on the maintained ontology.

## 10. What each possible bridge datum actually does

| supplied datum | natural from `F0-Y`/`F1-G`? | exact effect on the DeWitt family |
|---|---|---|
| orientation and time orientation | yes | selects a cone component, not a vector or spatial plane |
| finite local metric jets | yes | cannot select an observer on the flat germ |
| unit normal / spacelike splitting | no | restricts every \(G^{(4)}_\lambda\) to the corresponding \(B^{(3)}_\lambda\) |
| foliation / temporal function | no canonical choice | globalizes the splitting; does not choose \(\lambda\) |
| ADM phase space \((\gamma,\pi)\) | no | supplies the domain on which the HDA theorem is stated |
| musical/dedensitizing momentum map | no | transports every momentum coefficient to the covariant spatial fibre |
| path independence + Lorentzian HDA + HKT scope | no | conditionally selects the momentum coefficient \(-1/2\) in \(d=3\) |
| nontrivial trace-reversal/self-inverse rule | no | independently selects the nonzero four-dimensional fixed point \(-1/2\) |

The central all-\(\lambda\) identities are

\[
 G^{(4)}_\lambda(0\oplus-s,0\oplus-t)
 = B^{(3)}_\lambda(s,t)
\]

and, for
\(s_{ij}=\gamma^{-1/2}\gamma_{ik}\gamma_{jl}\pi^{kl}\),

\[
 \frac1{\sqrt\gamma}
 \left(\pi^{ij}\rho_{ij}+\lambda\pi\rho\right)
 =\sqrt\gamma\,B^{(3)}_\lambda(s,t).
\]

The certificate compared the \(\lambda\)-independent and trace-rank-one
coefficient matrices separately, using
\(\gamma=\operatorname{diag}(2,3,5)\).  The bridge determinant before the
common square-root density factor was \(810000\), so the comparison is an
invertible exact transport, not a degenerate numerical example.  Because both
identities hold coefficient by coefficient, neither an observer nor the
momentum bridge singles out \(-1/2\).

## 11. Strongest exact conditional bridge theorem

Let a future unit normal/foliation and induced positive spatial metric
\(\gamma\) be supplied.  Let the ADM canonical cotangent bundle, density
convention, Lorentzian hypersurface-deformation/path-independence structure,
HKT locality/regularity and time-reversal scope be supplied.  Finally supply
the displayed momentum bridge.  Then in \(d=3\) the HKT momentum co-metric has

\[
 \lambda_{\rm Ham}=-\frac1{d-1}=-\frac12,
\]

and its bridge image satisfies exactly

\[
 \mathcal C_{\rm ADM}(\pi,\rho)
 =\sqrt\gamma\,
 G^{(4)}_{-1/2}\bigl(0\oplus-\Phi_\gamma(\pi),
                      0\oplus-\Phi_\gamma(\rho)\bigr).
\]

This is the strongest successful statement: HDA fixes the correct point and
the explicit map carries it to the programme fibre.  It remains conditional
because the canonical domain and the map do not follow from the metric-bundle
ontology.  Inverting the spatial momentum form gives
\(I_3(-1/2)=-1\), the velocity coefficient in
\(K_{ij}K^{ij}-K^2\); the certificate kept that object separate.

## 12. Signature, exact lambda, and curvature are three different facts

The exact trace/traceless congruence decomposes the ten-dimensional fibre into
a nine-dimensional block of inertia \((6,3)\) and one trace line with norm

\[
 4(1+4\lambda).
\]

Therefore

| condition | fibre inertia | what it fixes |
|---|---:|---|
| \(\lambda<-1/4\) | \((6,4)\) | the Pati--Salam-relevant signature/type only |
| \(\lambda=-1/4\) | \((6,3,1)\) | the degenerate boundary |
| \(\lambda>-1/4\) | \((7,3)\) | the other nondegenerate signature |

Both \(\lambda=-1\) and \(\lambda=-1/2\) were checked to have inertia
\((6,4)\).  Hence the signature does **not** pin \(-1/2\); it pins only the
open ray.  The exact value is instead the HDA/HKT point under the conditional
bridge, and algebraically the nonzero solution of

\[
 I_4(\lambda)=\lambda
 \quad\Longleftrightarrow\quad
 \lambda(2+4\lambda)=0.
\]

Choosing the nonzero solution rather than \(0\) is precisely the named
nontrivial trace-reversal principle when the HDA route is not invoked.

The standard-library symmetric-pair calculation also reproduced the
programme normalized scalar curvature without floating point.  Its Ricci form
annihilates the trace direction, so changing the rank-one trace coefficient
does not change the scalar contraction.  Exact checks at
\(\lambda=-1,-1/2,0\) all gave

\[
 R_F=-36.
\]

This proves the relevant separation: normalized curvature does not select
\(\lambda\).  Doubling the full metric changed the exact scalar curvature to
\(-18\), so the magnitude \(-36\) also retains the standard overall
normalization input.

## 13. Ledger verdict and hard stop

The exact foundational input reduction is

\[
 \boxed{0}.
\]

There is a valid explanatory exchange

\[
 \texttt{AX-LAMBDA}
 \quad\rightsquigarrow\quad
 \texttt{AX-HDA-BRIDGE},
\]

but the right-hand side contains a normal/foliation, ADM phase space,
momentum-density bridge, Lorentzian path-independence/HDA structure, HKT
regularity/time reversal, and convention choices.  It is a dynamical
characterization of the same number, not a deletion of foundational input.

There is one useful dependency weakening: consumers that need only the
\((6,4)\) algebraic signature may work on the weaker branch
\(\lambda<-1/4\).  Consumers that use the exact GR momentum match or
nontrivial trace reversal still require \(-1/2\); consumers that use the
dimensionful curvature magnitude separately require the normalization.  No
claim in one column may be used to manufacture the missing input in another.

The hard stop is therefore now sharper than Gate 588: a universal local
ontology-only HDA bridge is impossible, already at the flat germ.  Future work
can pursue a **declared** nonlocal/restricted selector--for example a matter
clock, CMC or harmonic slicing with boundary data, or a variational temporal
function--but success there would be a physical extension of the ontology,
not an unconditional derivation from it.
