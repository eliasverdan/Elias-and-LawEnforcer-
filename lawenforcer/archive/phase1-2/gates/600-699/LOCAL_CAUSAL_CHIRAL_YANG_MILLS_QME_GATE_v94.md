# Gate 697: local-causal chiral Yang--Mills BV/QME theorem and metric-bundle boundary (v94)

**Status:** REGISTERED / FROZEN BEFORE CERTIFICATE  
**Date:** 2026-08-21  
**Depends on:** SC254--SC258, Gate 593, Gates 600, 604, 692--696;
S1-SA, S4-MICRO, S5-BVOPEN, S11-DFTRANSPORT, S13-SPHDYN,
S14-BVMIX, S15-XILOR

## 0. Scope, question and disclosed scout

Gate 696 proved that the natural observer-positive spacetime operator for the
nonminimal Lorentzian \(\xi\)-family has empty resolvent when \(\xi\ne1\).
That closes one spectral route negatively, but does not obstruct causal
perturbation theory.  This gate asks whether the same benchmark nevertheless
admits a genuine **interacting local quantum gauge theory** in BV language.

The spacetime remains

\[
 X=\mathbb R_t\times\Sigma,
 \qquad \Sigma=S^3_R/T^*,
\]

with the round ultrastatic metric and faithful compact gauge group

\[
 K_{\rm f}=
 {SU(4)\times SU(2)_L\times SU(2)_R\over
  \langle(-\mathbf1_4,-\mathbf1_2,-\mathbf1_2)\rangle}.
\]

The target matter representation is

\[
 R_{\rm f}=N_{16}\big[(\mathbf4,\mathbf2,\mathbf1)
 \oplus(\bar{\mathbf4},\mathbf1,\mathbf2)\big]
 \oplus R_{45}^{\rm Dirac},
 \qquad N_{16}=1\ \hbox{or}\ 3,
\]

plus anomaly-inert scalar matter with a perturbatively renormalizable local
action chosen so that the vanishing matter background is a classical
solution.  Linear singlet sources/tadpoles are excluded.  One generation is
enough for the anomaly calculation; three generations and the vectorlike
adjoint preserve the result.

The disclosed scout predicts a split result.  On a **fixed nondynamical
globally hyperbolic metric**, for the dimension-at-most-four Yang--Mills and
matter action, a background Lorenz gauge and a generic on-shell gauge
background, the locally covariant Adler--Bardeen theorem should remove the
gauge anomaly to all orders.  The anomalous Master Ward identity should then
give a nilpotent interacting quantum BV differential and a local observable
algebra.  This would be a real interacting Lorentzian theorem requiring no
absolute spectral trace.

The same sources do not automatically cover the full metric-bundle EFT:
dynamical tetrad/diffeomorphism/local-Lorentz ghosts, nonrenormalizable
higher-dimensional vertices, exact singular stabilizer strata, arbitrary
\(\xi\), a retained-\(B\) Lorentzian zeta operator, a global adiabatic
S-matrix, a Fock determinant line, or a sphaleron transition rate.  The
certificate may refute every scout prediction.

No Gate 697 file or certificate existed before this registration was frozen.

## 1. Frozen exits

- **EXIT M -- matter-inclusive local QME; metric-EFT boundary.**  The fixed-
  metric, perturbatively renormalizable chiral Yang--Mills--matter sector
  satisfies the locally covariant one-loop current test and therefore admits
  an all-orders anomaly-free renormalization scheme.  Its interacting quantum
  BV differential is nilpotent and defines local physical observables.  The
  full dynamical-gravity/higher-EFT/\(\xi\)-family theory remains open.
- **EXIT P -- pure Yang--Mills only.**  The Hollands pure compact Yang--Mills
  Ward hierarchy applies, but the chiral matter extension is not certified.
- **EXIT C -- cohomological implication only.**  The anomalous Master Ward
  identity and Pati--Salam one-loop cancellation are proved, but no source
  closes the all-orders locally covariant induction for this sector.
- **EXIT A -- full metric-bundle QME.**  In addition to EXIT M, a locally
  covariant interacting QME is proved for the declared dynamical metric,
  complete EFT truncation, scalar/coset interactions, exact endpoint strata,
  retained auxiliary system and a gauge-parameter family.
- **EXIT O -- local construction obstructed.**  Even the fixed-metric pure
  Yang--Mills local interacting algebra or its causal hypotheses fail.
- **EXIT X -- certificate failure.**  A frozen representation, anomaly,
  source-scope, locality, integrity or propagation test fails.

The expected exit is M.  It is stronger than a one-loop determinant theorem
but weaker than the full interacting metric-bundle QME requested by
S5-BVOPEN.

## 2. Frozen local theory

Fix an oriented, time-oriented, spin, globally hyperbolic four-manifold
\((X,g)\).  In this gate \(g\) is external.  Let \(P\to X\) be a principal
\(K_{\rm f}\)-bundle and \(\bar A\) a smooth, generic on-shell background
connection.  Background matter fields vanish and solve their classical
equations; in particular the declared action has no linear matter source.
Write

\[
 A_{\rm total}=\bar A+a.
\]

The action admitted by the positive exit is

\[
 S_{\le4}=S_{\rm YM}[A_{\rm total};g]
 +S_{\rm matter}[A_{\rm total},\Psi,\varphi;g],
\]

where every interaction has canonical dimension at most four and the full
action is perturbatively renormalizable.  All gauge-invariant masses,
Yukawas and scalar quartics allowed by the chosen representations may be
included, together with the locally covariant dimension-at-most-four
curvature counterterms and nonminimal scalar terms such as
\(R\varphi^\dagger\varphi\).  Since the metric is external, pure-background
curvature terms affect renormalization/matching rather than the gauge BV
algebra.  The theorem is formal order by order in \(\hbar\) and the couplings.

The following are **not** silently included in \(S_{\le4}\): a dynamical
tetrad, graviton loops, the higher-dimensional repaired Shiab/T-tensor
vertices, an exact nonlinear sigma-model resummation, the omitted KK tower,
or an infinite metric-bundle EFT action.  Each can be treated only after a
new counterterm/cohomology theorem.

## 3. Frozen BV complex and gauge

The gauge-sector BV fields are

\[
 \Phi=(a_\mu,B,c,\bar c,\Psi,\varphi),
 \qquad
 \operatorname{gh}(a,B,\Psi,\varphi)=0,
 \quad \operatorname{gh}(c)=1,
 \quad \operatorname{gh}(\bar c)=-1,
\]

together with antifields \(\Phi^\ddagger\) of ghost number
\(-1-\operatorname{gh}(\Phi)\).  The BRST differential is

\[
 sa=\bar\nabla c+[a,c],\qquad
 sc=-\frac12[c,c],\qquad
 s\bar c=B,\qquad sB=0,
\]

\[
 s\Psi=-\rho(c)\Psi,\qquad
 s\varphi=-\rho(c)\varphi.
\]

Here the matter symbols include the conjugate fields required by the action.
The compact Lie-algebra Jacobi and representation identities give \(s^2=0\).
With the standard antifield source term, the classical master equation holds.

Freeze the background Lorenz gauge fermion

\[
 \Psi_{\rm gf}=\int_X
 \langle\bar c,\bar\nabla^\mu a_\mu+\tfrac12B\rangle\,d\mu_g.
\]

This is the fixed gauge used in the locally covariant Adler--Bardeen theorem.
Only \(B\) is algebraically eliminated.  The pair \((\bar c,B)\) is a
contractible BRST doublet and can be removed homologically from physical
cohomology.  Neither statement is a retained-\(B\) Lorentzian compact-
resolvent or zeta construction.

## 4. Frozen local-causal construction

Let \(\mathfrak F_{\rm loc,c}(X)\) be compactly supported local BV
functionals and \(\mathfrak F_{\mu c}(X)\) their microcausal enlargement.
Hadamard parametrices for the gauge-fixed free theory define the star product.
Local covariant time-ordered products \(T_r\) are constructed recursively by
causal factorization and extension to the total diagonal.  Define their
connected products \(T_{r,c}\) by

\[
 T_r(e_\otimes^{iF/\hbar})
 =\exp_\star\!\left[{i\over\hbar}T_{r,c}(e_\otimes^F)\right].
\]

For a relatively compact causally convex region \(\mathcal O\), choose a
switching function \(\lambda\in C_c^\infty(X)\) with \(\lambda=1\) near
\(\mathcal O\), and let \(S_{\rm int}(\lambda)\) be the switched interaction.
The algebraic adiabatic limit identifies the local algebra in \(\mathcal O\)
up to the standard relative isomorphism when \(\lambda\) is changed outside
\(\mathcal O\).  It does not take a numerical global limit
\(\lambda\to1\) on all of \(X\).

No absolute heat trace, spacetime zeta determinant or preferred vacuum state
enters this construction.

## 5. Frozen anomalous Master Ward identity

For the free BV differential \(s_0\), the renormalized anomalous Ward identity
has the form

\[
 s_0T_{r,c}(e_\otimes^F)=T_{r,c}\!\left(
 \left[s_0F+\frac12(F,F)+\mathcal A(e_\otimes^F)\right]
 \otimes e_\otimes^F\right).
\]

The anomaly map \(\mathcal A\):

1. is local and covariant;
2. has support contained in that of its arguments;
3. raises ghost number by one;
4. begins at order \(\hbar\); and
5. obeys the Wess--Zumino/BV consistency identity.

For the interacting theory define

\[
 \boxed{qF=sF+\mathcal A(F\otimes e_\otimes^{S_{\rm int}}).}
\]

If the interaction anomaly vanishes on \(\mathcal O\),

\[
 \operatorname{supp}\mathcal A(e_\otimes^{S_{\rm int}})
 \cap\mathcal O=\varnothing,
\]

then \(q^2=0\) on \(\mathcal O\), and the local physical interacting algebra
is

\[
 \boxed{\mathfrak A_{\rm phys}(\mathcal O)=H^0(q,\mathfrak A(\mathcal O)).}
\]

This is the local-causal content of the renormalized QME.  It is not an
ordinary functional integral identity and not a determinant equality.

## 6. Frozen Pati--Salam one-loop current test

The all-orders locally covariant theorem reduces its nontrivial hypothesis to
the free-current divergence.  For chiral fermions the exact conditions are

\[
 \operatorname{Tr}\!\left(\gamma_5T^I\{T^J,T^K\}\right)=0,
 \qquad
 \operatorname{Tr}(\gamma_5T^I)=0.
\]

The evaluation must prove these for one Pati--Salam \(\mathbf{16}\):

- \(SU(4)^3\): \(2A(\mathbf4)-2A(\mathbf4)=0\);
- \(SU(2)_{L,R}^3\): the perturbative cubic tensor vanishes;
- mixed simple-factor triangles: at least one single generator trace
  vanishes;
- mixed gauge--gravity: every generator of the semisimple algebra is
  traceless.

Scalar matter contributes no chiral current anomaly.  A Dirac
\(\mathbf{45}\) is vectorlike.  Direct sums preserve zero, so the result holds
for both \(N_{16}=1\) and \(N_{16}=3\).

The current in the source theorem is the **full** free gauge current, not only
its matter part.  For a compact semisimple algebra, the gauge--ghost--auxiliary
sector has no admissible covariant Lie-algebra-valued dimension-four
divergence; equivalently its candidate adjoint symmetric invariant vanishes.
Together with the matter calculation above, the full free-current divergence
therefore vanishes on shell at zero antifields.

The standard \(SU(2)\) global parity check is separate but compatible: one
\(\mathbf{16}\) contains four doublets of each \(SU(2)\), hence an even
number.  Gate 593 together with Gate 692 supplies the individual-one-
\(\mathbf{16}\) faithful-quotient/global phase; Gate 258 treats the different
complete retained inventory.  None is used as a substitute for the local
current test.

## 7. Frozen all-orders implication

The positive exit may invoke the locally covariant Adler--Bardeen theorem only
after mapping every hypothesis:

1. four-dimensional globally hyperbolic spacetime;
2. compact gauge group which is a discrete quotient of simple factors and
   has at most one \(U(1)\) factor;
3. perturbatively renormalizable Yang--Mills theory with arbitrary matter;
4. generic on-shell background gauge field and vanishing, on-shell background
   matter with no linear source;
5. locally covariant renormalization and perturbative agreement; and
6. vanishing covariant divergence of the full renormalized free current,
   including gauge, ghost, auxiliary and matter sectors.

Here \(K_{\rm f}\) is compact and semisimple, its central quotient is
discrete, and Section 6 supplies item 6.  Therefore, on the registered
fixed-metric regular stratum, there exists a locally covariant renormalization
scheme in which the gauge anomaly is removable inductively to arbitrary
order in \(\hbar\).  In that scheme the Section-5 quantum BV differential is
nilpotent.

The conclusion is an **existence theorem for a scheme**, not a unique
renormalization prescription.  Finite ghost-number-zero invariant
counterterms remain the Stückelberg--Petermann freedom and require matching.
The QME constrains them to the physical cohomology; it does not predict their
coefficients.

## 8. Frozen background-stratum boundary

The source theorem is stated for generic on-shell background gauge fields.
The exact Gate-693 endpoints have different compact stabilizers,

\[
 h_W=13,\qquad h_\sharp=10.
\]

Accordingly, EXIT M proves the local theorem on every regular on-shell
background chart satisfying the hypotheses.  It does not silently promote
the all-orders conclusion to the reducible backgrounds \(A_W\) and
\(A_\sharp\).  A fixed-endpoint promotion needs a direct reducible-background
cohomology/Adler--Bardeen proof or a proved local-covariant continuity
extension; it does **not** by itself require an orbit-volume integral.
Separately, a canonical amplitude comparing the two different stabilizer
strata does require residual ghosts, orbit half-densities and compatible
transition maps.  Gate 695 supplied only a declared compact stratum-wise
normalization.

The sphaleron's physical negative mode does not spoil local hyperbolicity and
would not by itself obstruct a future direct endpoint-QME extension;
reducibility is the unclosed hypothesis.  The negative mode does prevent such
a QME, if constructed, from selecting a stationary positive state or a unique
integration thimble.

## 9. Frozen gauge-parameter boundary

This gate freezes one background Lorenz gauge.  A classical change of gauge
fermion is a BV canonical transformation, and the renormalized QME controls
physical cohomology once compatible schemes exist at both endpoints.
Nevertheless:

- the locally covariant theorem used here does not prove a canonical
  all-\(\xi\) equivalence for the Gate-696 nonminimal operator family;
- Gate 696 proves exact causal Green maps but no common operator
  complex-power calculus for \(\xi\ne1\);
- a renormalized extended \((\xi,\chi)\) master identity with transported
  residual measure and thimble remains a separate theorem.

Therefore EXIT M does not upgrade Gate 694's conditional Nielsen statement
to a full all-orders gauge-parameter-independent determinant or rate.

## 10. Frozen full-programme firewall

EXIT M establishes a genuine interacting Lorentzian local quantum gauge
sector.  It does **not** establish any of the following:

1. a QME for a dynamical metric/tetrad with diffeomorphism and local-Lorentz
   ghosts coupled to the complete chiral metric-bundle matter system;
2. closure of a nonrenormalizable EFT truncation under the same locally
   covariant Adler--Bardeen proof;
3. a unique Wilson ledger, beta function, vacuum, scalar background or
   cosmological state;
4. an absolute Lorentzian spectral trace or \(\xi\ne1\) operator power;
5. a retained-\(B\) Lorentzian compact-resolvent zeta operator;
6. a noncompact Fock determinant line or global numerical S-matrix on
   \(\mathbb R_t\);
7. a cross-stratum orbit measure;
8. a sphaleron half-thimble, bath, damping law or irreversible transition
   rate.

Gate 692's declared determinant-line reference and Gate 693's phase \(+1\)
remain separate global normalization data.  Gate 697 neither changes nor
derives them.

## 11. Frozen certificate requirements

The independent standard-library certificate must:

1. verify the frozen registration, upstream semantic identifiers and pinned
   dependency hashes;
2. verify the field ghost numbers, antifield shift, BRST nilpotence and a
   finite canonical-BV/classical-master stencil on exact test data;
3. derive the Pati--Salam triangle cancellations, mixed-factor zeros,
   vectorlike cancellation and \(SU(2)\) parity;
4. test direct-sum stability for one and three \(\mathbf{16}\)s;
5. test the anomaly-removal recursion with an exact cochain complex and a
   nontrivial-class negative control;
6. distinguish compact support/algebraic adiabatic locality from a global
   numerical adiabatic limit;
7. needle the exact hypotheses and conclusion of the locally covariant
   Adler--Bardeen theorem, including the full gauge--ghost--auxiliary--matter
   current and the on-shell zero-matter condition;
8. needle the anomalous Master Ward identity, locality/support of the anomaly,
   nilpotent quantum differential and physical cohomology conclusion;
9. needle Hollands' pure-Yang--Mills scope and his explicit non-proof of
   equivalence between gauge fixings;
10. needle the renormalizability, fixed-metric, generic-stratum,
    higher-EFT, \(\xi\), retained-\(B\), spectral, Fock, orbit-measure,
    thimble and rate firewalls;
11. derive the exit from theorem booleans rather than hard-code it; and
12. emit one canonical payload SHA-256, semantic common identifier and its
    own file SHA-256.

Computed/static checks and sourced/written assertions must be reported
separately.  No assigned zero, tautological equality, frozen target prose or
hard-coded expected exit counts as a computed check.

## 12. Frozen hard kills

Any one of the following forbids EXIT M:

- treating a one-loop triangle cancellation as an all-orders theorem without
  the locally covariant Adler--Bardeen hypothesis map;
- using the pure-Yang--Mills Hollands theorem as if it already included
  chiral matter;
- claiming the source theorem covers nonrenormalizable metric-bundle EFT
  vertices or dynamical gravity;
- claiming that the generic-background theorem proves a fixed-background QME
  at either reducible endpoint without a direct extension lemma;
- defining a cross-stratum amplitude across the \(13\to10\) stabilizer jump
  without residual BV/orbit-volume data;
- calling the algebraic adiabatic limit a numerical \(g\to1\) S-matrix limit;
- identifying a local anomaly-free BV algebra with an absolute trace,
  determinant, state or Fock representation;
- claiming a canonical all-\(\xi\) equivalence from a fixed Lorenz-gauge
  theorem;
- importing Gate 695's compact retained-\(B\) Berezinian into real time;
- claiming QME nilpotence fixes finite physical counterterms;
- claiming the QME selects the sphaleron thimble, supplies a bath or computes
  a transition rate; or
- closing S3-LOR or the full S5-BVOPEN.

## 13. Frozen primary-source boundary

The evaluation may use the following primary sources only for their stated
roles:

- Fredenhagen--Rejzner, *Batalin--Vilkovisky formalism in perturbative
  algebraic quantum field theory*, arXiv:1110.5232 -- anomalous Master Ward
  identity, renormalized QME, local quantum BV operator, algebraic adiabatic
  limit and renormalization-group covariance;
- Zahn, *Background independence and the Adler--Bardeen theorem*,
  arXiv:2209.02393 -- all-orders locally covariant anomaly removal for
  perturbatively renormalizable Yang--Mills with arbitrary matter under its
  explicit fixed-metric/background/current hypotheses;
- Zahn, *Locally covariant chiral fermions and anomalies*, arXiv:1407.1994 --
  Lorentzian local computation of the chiral current anomalies;
- Hollands, *Renormalized Quantum Yang--Mills Fields in Curved Spacetime*,
  arXiv:0705.3340 -- pure-Yang--Mills Ward hierarchy, local interacting
  algebra and the explicit scope limits on matter and other gauge fixings;
- SC254--SC258 -- the repaired classical field complex, Hadamard/local
  renormalization inputs and representation/global-anomaly ledgers;
- Gates 604, 692--696 -- the faithful benchmark bundle, determinant-line
  phase, off-flat endpoint, stabilizer, retained-\(B\) and Lorentzian
  nonminimal boundaries.

Anselmi's nonrenormalizable Adler--Bardeen theorem may be cited only as a
future route requiring a new compatibility theorem with the locally
covariant causal construction; it cannot upgrade EXIT M to EXIT A here.

## 14. Frozen propagation firewall

EXIT M may add one conditional row, `S16-LCQME`, recording the interacting
fixed-metric renormalizable chiral Yang--Mills local algebra.  S3-LOR remains
open.  S5-BVOPEN must remain open for the full finite-matrix metric-bundle
system, but its evidence should state that the interacting-QME gap is now
closed on this narrower local-causal gauge--matter subtheory.

Earlier broad SC257/SC259 language must be read through this gate: anomaly
arithmetic and pure-Yang--Mills Ward identities did not by themselves prove
the complete metric-bundle QME.  Gate 697 supplies the missing chiral
fixed-metric all-orders bridge and records exactly where it stops.

## 15. Frozen evaluation record

The initial registration was frozen before the first Script-697 run with
prefix SHA-256

`c9f01adf565f5b65c4dd333e519ffa88bc29d251ca1d49214b739deb185318fd`.

The disclosed red-team then found notation, hypothesis-map and certificate-
integrity defects.  After those repairs, the registration above was re-frozen
before the final certificate run with active prefix SHA-256

`f78d8063646e188c884c9da7d81548957833fc8f38b98edf3135f2e9968e418c`.

The final certificate pins the active hash; the initial hash is retained only
as an audit-history record.

### 15.1 Exit

**EXIT M -- MATTER-INCLUSIVE LOCAL QME; METRIC-EFT BOUNDARY.**

There is a genuine interacting result.  On a fixed globally hyperbolic metric,
for the perturbatively renormalizable Pati--Salam Yang--Mills--matter theory,
one fixed background Lorenz gauge, vanishing background matter and a generic
on-shell gauge background, the locally covariant Adler--Bardeen theorem
applies.  The one-generation \(\mathbf{16}\) passes its free-current test, so
there exists a local covariant renormalization scheme in which the interacting
gauge anomaly vanishes to all orders.  The resulting quantum BV differential
is nilpotent, and its ghost-number-zero cohomology is the algebra of local
physical interacting observables.

This result is not the full metric-bundle QME.  The metric is nondynamical,
the action is the dimension-at-most-four renormalizable sector, the source
theorem is restricted to generic on-shell background strata, and no all-
\(\xi\) comparison is proved.  Therefore EXIT A is not earned and S5-BVOPEN
remains open in its full stated scope.

### 15.2 Exact hypothesis map

Theorem 1 of Zahn, arXiv:2209.02393, is the load-bearing all-orders bridge.
Its hypotheses map as follows.

1. The round ultrastatic \(\mathbb R\times S^3/T^*\) benchmark is an
   oriented, time-oriented, spin, four-dimensional globally hyperbolic
   spacetime.  Compactness of the Cauchy surface is allowed.
2. \(K_{\rm f}\) is a compact discrete central quotient of three simple
   groups and has no abelian factor.  It lies strictly inside the theorem's
   ``at most one \(U(1)\)'' boundary.
3. The evaluated theory is the perturbatively renormalizable Yang--Mills
   plus matter action \(S_{\le4}\), not the complete higher-dimensional
   metric-bundle EFT.
4. Matter representations are honest representations of \(K_{\rm f}\).
   In particular the diagonal central element acts on
   \((\mathbf4,\mathbf2,\mathbf1)\) and
   \((\bar{\mathbf4},\mathbf1,\mathbf2)\) as
   \((-1)(-1)=+1\).
5. The background matter value is zero, is a classical solution because no
   linear matter source/tadpole is admitted, and the background gauge
   connection is taken in a generic regular on-shell chart.  Stability is not
   required for the local algebraic theorem.
6. Section 15.3 proves the two chiral-matter trace conditions exactly and
   supplies the semisimple gauge--ghost--auxiliary argument needed for the
   **full** free-current divergence.
7. The locally covariant time-ordered products obey causal factorization and
   perturbative agreement, as required by the source theorem.

Zahn's conclusion is precisely that a locally covariant renormalization
scheme exists in which the gauge anomaly is absent inductively to arbitrarily
high order in \(\hbar\).  This paper supplies the chiral-matter step which
Hollands, arXiv:0705.3340, explicitly left open in Section 6.1.  Hollands'
pure-Yang--Mills construction is supporting input, not the claimed source of
the matter theorem.

The result is perturbative and formal.  It establishes existence of a
renormalization scheme, not convergence and not uniqueness.  The remaining
finite local ghost-number-zero counterterms are physical matching data.

### 15.3 Exact free-current/anomaly calculation

Use left-handed conventions throughout.  One Pati--Salam generation is

\[
 R_{16}=(\mathbf4,\mathbf2,\mathbf1)
 \oplus(\bar{\mathbf4},\mathbf1,\mathbf2).
\]

For the \(SU(4)^3\) symmetric trace, the spectator doublet dimensions give

\[
 \mathcal A_{SU(4)^3}(R_{16})
 =2A(\mathbf4)+2A(\bar{\mathbf4})
 =2-2=0.
\]

Neither \(SU(2)\) has a perturbative cubic invariant.  A triangle containing
generators from two different simple factors factorizes and contains a trace
of one generator on at least one factor; that trace is zero.  The mixed
gauge--gravity trace also vanishes because every generator of a semisimple Lie
algebra is traceless in a finite-dimensional representation.  Hence

\[
 \operatorname{Tr}\!\left(\gamma_5T^I\{T^J,T^K\}\right)=0,
 \qquad
 \operatorname{Tr}(\gamma_5T^I)=0
\]

for every generator triple/index.  This is exactly the free-current
matter condition in the locally covariant theorem.  Bosonic scalar matter has
no chiral triangle.  The two adjoint Weyl fields form a vectorlike Dirac
\(\mathbf{45}\), so their two chiral contributions cancel.  Multiplying the
zero of one \(\mathbf{16}\) by three preserves zero.

The theorem's hypothesis concerns the full free current.  In the compact
semisimple gauge--ghost--auxiliary sector there is no admissible local,
covariant, Lie-algebra-valued dimension-four divergence; the corresponding
adjoint symmetric invariant vanishes.  Combining that source theorem with the
explicit matter traces above proves that the **full free-current divergence
vanishes** on shell at zero antifields.

The independent global \(SU(2)\) parity also passes: the \(SU(4)\)
multiplicity supplies four doublets for each \(SU(2)\) per generation.
Thus \(4N_{16}=0\pmod2\).  Gate 593 together with Gate 692 controls the
individual-one-\(\mathbf{16}\) faithful-quotient/global phase on the benchmark;
Gate 258 concerns the different complete retained representation.  None of
these global results replaces the local trace calculation above.

### 15.4 Renormalized QME and local observables

Define connected renormalized products by

\[
 T_r(e_\otimes^{iF/\hbar})
 =\exp_\star\!\left[{i\over\hbar}T_{r,c}(e_\otimes^F)\right].
\]

The anomalous Master Ward identity of the local BV construction is

\[
 s_0T_{r,c}(e_\otimes^F)=T_{r,c}\!\left(
 \left[s_0F+\frac12(F,F)+\mathcal A(e_\otimes^F)\right]
 \otimes e_\otimes^F\right).
\]

Locality of \(\mathcal A\), its support property and the BV consistency
identity imply that its first nonzero loop coefficient determines a class in
\(H^{1,4}_{\rm loc}(s\mid d)\).  A trivial class is removed by a finite local
redefinition of time-ordered products.  The locally covariant
Adler--Bardeen theorem, after the exact current test above, rules out a
nontrivial gauge-anomaly coefficient at every order for the registered
renormalizable theory.

Choose that anomaly-free scheme.  In every relatively compact causally
convex region \(\mathcal O\),

\[
 qF=sF+\mathcal A(F\otimes e_\otimes^{S_{\rm int}}),
 \qquad q^2=0,
\]

and

\[
 \mathfrak A_{\rm phys}(\mathcal O)
 =H^0(q,\mathfrak A(\mathcal O)).
\]

This is an interacting Lorentzian quantum theory in the precise pAQFT sense:
a covariant net of local algebras as a formal power series.  It is stronger
than a Gaussian one-loop determinant and independent of the absolute
Lorentzian spectral trace that failed in Gate 696.

### 15.5 Infrared and state firewall

For \(\mathcal O\Subset X\), take a compactly supported switching function
\(\lambda\) equal to one near \(\mathcal O\).  If two such functions agree
near \(\mathcal O\), causal factorization gives isomorphic local interacting
algebras.  This is the **algebraic adiabatic limit**.  It removes switching-
function dependence locally; it does not prove convergence of a global
constant-coupling limit, a numerical in/out S-matrix, or a vacuum persistence
amplitude on the infinite time axis.

The construction does not select a state.  On a regular stable background one
may separately seek Hadamard states or scattering representations.  At the
sphaleron, the normally hyperbolic local algebra still exists, but the
physical negative mode prevents a preferred stationary ground state.  The
QME neither chooses the outgoing half-thimble nor supplies the environmental
data needed for an irreversible rate.

### 15.6 Background, gauge and global-phase boundaries

The all-orders source theorem is stated for generic on-shell background gauge
fields.  The exact thermal endpoints used by Gates 693--695 are reducible and
have stabilizer dimensions \(13\) and \(10\).  Their fixed-background local
anomalous Ward identities remain meaningful, but extending the all-orders QME
to either endpoint requires a direct reducible-background cohomology theorem
or a proved continuity/local-covariance lemma.  This gate does not supply it.
A separate cross-endpoint relative amplitude additionally requires residual
ghosts/collective coordinates, orbit half-densities and transition data.

Only the background Lorenz gauge is certified.  Hollands Section 6.2 explicitly states
that canonical equivalence of observable algebras obtained from other gauge
fixings was not investigated.  Fredenhagen--Rejzner show the BV mechanism by
which QME-compatible gauge-fermion changes induce equivalent physical
cohomology, but applying it to the full \(\xi\ne1\) benchmark family requires
renormalized parametrices and transported residual/thimble data that are not
constructed here.  Gate 696's causal Green family survives; its empty-
resolvent theorem is unchanged.

Local gauge-anomaly freedom is compatible with the separate global result:
Gate 593 and Gate 692 give the individual-one-\(\mathbf{16}\) faithful-quotient
character and normalized benchmark transport; Gate 258 treats the different
complete retained representation.  Gate 697 does not recompute or replace
either global statement.

### 15.7 Consequence for the metric-bundle programme

The local-causal route succeeds exactly where the absolute spectral route is
unnecessary: the programme now has an all-orders interacting chiral gauge--
matter algebra on fixed curved backgrounds, within its renormalizable sector.
This validates the use of BRST-invariant local observables and local
renormalization-group/matching questions there.

It does not yet provide an all-orders quantum theory of the metric bundle as
a dynamical gravitational system.  The following remain open:

- diffeomorphism/local-Lorentz QME with chiral matter and graviton loops;
- the complete higher-dimensional EFT counterterm/cohomology induction;
- a direct all-orders QME extension to either reducible endpoint and a
  stratified residual measure for amplitudes across \(A_W\) and \(A_\sharp\);
- canonical equivalence of the full \(\xi\)-family;
- an absolute Lorentzian trace, retained-\(B\) Lorentzian zeta operator or
  noncompact Fock determinant line; and
- a derived bath, thimble selection or irreversible transition rate.

Accordingly, Gate 697 adds `S16-LCQME` as a restricted conditional theorem.
It leaves S3-LOR and the full S5-BVOPEN open.

### 15.8 Certificate record

Script `scripts/697_local_causal_chiral_yang_mills_qme.py` returned
**32/32 computed/static checks and 21/21 sourced/written assertions** after
this record was added, with:

- exit: `M`;
- common semantic ID: `sc697-38223ca8147ce7d9a589`;
- payload SHA-256:
  `38223ca8147ce7d9a589b2068eef061397e49ac45da21706829452777154aab1`;
- script SHA-256:
  `a64d2199c708547848930948e181cfe0a7689aa458923c9012f03714deb0592a`.

The canonical payload is

```json
{"S3_LOR_closed":false,"S5_BVOPEN_closed":false,"absolute_lorentzian_trace":false,"algebraic_adiabatic_local_net":true,"all_orders":"formal hbar/coupling series","all_xi_QME":false,"background_matter":"zero","background_scope":"generic on-shell regular stratum","bath_or_irreversible_rate":false,"dai_freed_phase":"separate Gate 692 normalization","dynamical_gravity_QME":false,"exact_endpoint_cross_stratum_QME":false,"exit":"M","fixed_metric":true,"full_metric_bundle_EFT_QME":false,"gate":697,"gauge":"background Lorenz; fixed","gauge_group":"[SU4 x SU2L x SU2R]/Z2","geometry":"R_t x S3_R/Tstar","global_adiabatic_S_matrix":false,"higher_dimensional_EFT_QME":false,"interacting_local_QME":true,"local_anomaly":"absent in chosen scheme on generic regular stratum","matter":"N16=1 or 3 plus vectorlike Dirac45 and anomaly-inert scalars","noncompact_Fock_determinant_line":false,"physical_local_algebra":"H^0(q)","quantum_BV_nilpotent":true,"renormalizable_dimension_le_4":true,"retained_B_lorentzian_zeta":false,"row":"S16-LCQME","scheme":"locally covariant anomaly-free existence; finite physical counterterms remain","sphaleron_thimble_selected":false}
```
