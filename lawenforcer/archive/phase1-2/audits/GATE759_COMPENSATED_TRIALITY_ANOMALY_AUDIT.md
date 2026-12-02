# Gate 759 compensated-triality and localized-anomaly audit

**Date:** 2026-08-31  
**Dependency:** Gate 758 and
`workplans/FERMION_DOMAIN_AND_FORCED_SCALE_GATES759_760_WORKPLAN.md`  
**Scope:** the frozen two-edge fermion candidate; no spectator, mirror,
boundary fermion or adjustable inflow sector has been added  
**Audit result:** **the perturbative and liftable-sector anomaly arithmetic
closes without exotics or Chern--Simons inflow, and compensated triality
normalizes every ordinary linear projector.  The charge-conjugating Majorana
domain and the faithful quotient eta phase do not close.**

## 1. Executive verdict

The anomaly problem is not what kills the frozen Gate-759 candidate.

There is a minimal, locally anomaly-free fermion card:

\[
\begin{array}{c|c|c}
\text{edge}&\text{five-dimensional Dirac fields}&\text{role}\\ \hline
I_w&3\big[(4,2,1)+(4,1,2)\big]&
  \text{three chiral Pati--Salam/SM zero-mode families}\\
I_H&3\big[(3,4)_{1/6}+(1,4)_{-1/2}\big]&
  \text{massive Wilson-line mediator towers}
\end{array}
\]

On the short edge, the first multiplet has a left-handed zero mode and the
second a right-handed zero mode.  In all-left notation these are

\[
 (4,2,1)_L+(\bar4,1,2)_L.
\]

On the long edge, take opposite Spin(4)-chirality projectors at the two ends.
At the junction the boundary values have the anomaly character conjugate to
one Standard-Model family including \(N^c\); at the far end they have the
family character itself.  This orientation makes each long-edge boundary
value opposite in four-dimensional chirality to the corresponding physical
short-edge zero mode, as a local Lorentz-scalar partial-compositeness bridge
requires.  Every long-edge component then has mixed interval
boundary conditions and **there is no long-edge fermion zero mode**.  This is
the correct use of this projector choice: it supplies massive gauge-Higgs
mediators, not another set of light families.

For this exact card:

- all continuous four-dimensional anomaly polynomials vanish separately at
  the Pati--Salam end, on each side of the junction and at the far
  \(SU(3)\times Spin(4)\times U(1)_X\) end;
- every relevant \(SU(2)\) boundary has 12 doublets and hence no Witten
  anomaly;
- the ordinary particle-phase anomaly sums vanish, while the refined
  colour-centre-compensated baryon-triality class cancels specifically for
  three families;
- all covering-group five-dimensional parity-anomaly half-levels are
  integral; and
- the localized anomaly vector is zero, so no Chern--Simons inflow is
  required.  A nonzero inflow term would create, not cure, a boundary Ward
  defect unless a new boundary invertible theory were also supplied.

The compensated operation

\[
 g_B=PA\,h_B,
 \qquad
 h_B=\operatorname{diag}
 (e^{2\pi i/9},e^{2\pi i/9},e^{2\pi i/9},\omega^2)
\]

commutes with the chirality projectors, normalizes the subgroup projector and
preserves arbitrary same-representation high/long-edge junction mixings.  It
also makes the Standard-Model-singlet \(N_R\) neutral, so a local
\(N_RN_R\) boundary condition or mass is allowed.

That last sentence is permission, not activation.  Since \(g_B\) acts
trivially on \(N_R\), it leaves the entire continuous family of
charge-conjugating boundary matrices invariant and selects neither a nonzero
Majorana term nor an angle \(\alpha=1/3\).  The existing regular family
\(\mathbb Z_3\) has eigenvalues \(1,\omega,\omega^2\), so its invariant
character supplies an \(\alpha=0\) channel rather than a forced full gap.

More seriously, a particle--antiparticle twist on a **complex bulk gauge
representation** is not an extra fermion condition that can be appended to
the frozen ordinary gauge boundary conditions.  It requires the compatible
charge-conjugating gauge automorphism, or an explicitly doubled/Real
completion.  The frozen Gate-758 gauge domain contains neither.  Restricting
the conjugation to the neutral \(N_R\) at the SM junction is consistent, but
then its boundary matrix is independent input.

The strict conclusion for the requested subtrack is therefore

\[
 \boxed{\text{local anomaly track: conditional pass; no exotics or inflow
 forced}},
\]

but for Gate 759 as a whole,

\[
 \boxed{\text{EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED}.}
\]

`K759-MAJ` fires.  `K759-DOM` also fires for the proposed order-three
charge-conjugating tower unless an additional Real/gauge-automorphism domain
is declared.  `K759-ANOM` does not fire on the computed local and liftable
sectors; the full non-liftable quotient eta character remains undefined, so
it cannot yet be promoted to a quantum pass.

## 2. The minimal spectrum and its projectors

### 2.1 Short edge: the actual light families

For each \(i=1,2,3\), use

\[
 \Psi_L^i\sim(4,2,1),\qquad
 \Psi_R^i\sim(4,1,2).
\]

Both are five-dimensional Dirac fields in the **fundamental** \(4\) of
\(SU(4)\).  Choose the same chirality at both short-edge endpoints:

\[
\begin{array}{c|cc}
&-\ell_w&J\\ \hline
\Psi_L:&L\ \mathrm{even}&L\ \mathrm{even}\\
\Psi_R:&R\ \mathrm{even}&R\ \mathrm{even}.
\end{array}
\]

This gives one left zero mode in \((4,2,1)\) and one right zero mode in
\((4,1,2)\).  Charge-conjugating only the latter *four-dimensional zero
mode* gives the all-left \((\bar4,1,2)\); it does not change the representation
used for the five-dimensional parity anomaly.  Confusing these two ledgers
would incorrectly cancel the bulk \(SU(4)\) parity index.

At the junction the representations decompose into

\[
 Q_L,L_L,u_R,d_R,N_R,e_R,
\]

with precisely one Standard-Model family per copy.  No exotic zero mode is
present.

### 2.2 Long edge: the minimal Wilson-line mediators

Normalize the abelian charge by

\[
 x:=6X.
\]

The frozen fields are

\[
 {\cal Q}_i=(3,4)_{x=1},\qquad
 {\cal L}_i=(1,4)_{x=-3},\qquad i=1,2,3.
\]

Under \(Spin(4)=SU(2)_L\times SU(2)_R\),

\[
 4=(2,1)+(1,2).
\]

At \(J\), select the **right** chirality of \((2,1)\) and the **left**
chirality of \((1,2)\).  The all-left boundary character is

\[
\begin{split}
 &(\bar3,2,1)_{-1/6}+(1,2,1)_{1/2}\\
 &\qquad +(3,1,2)_{1/6}+(1,1,2)_{-1/2}.
\end{split}
\]

After the junction reduction this is the conjugate of the character of
\(Q,L,u^c,d^c,N^c,e^c\).  In four-component language, each selected
long-edge boundary value has the same gauge representation but the opposite
chirality to the corresponding high-edge physical zero mode, so an ordinary
local Lorentz-scalar mixing is nonzero.

At \(y=L\), reverse the four-dimensional chirality selected in each
Spin(4) summand.  In all-left notation the boundary character is the
Standard-Model/Pati--Salam-family orientation, the complex conjugate of the
preceding line.  Consequently each component is `ND` or
`DN`, not `NN`.  With vanishing bulk mass the momenta are

\[
 p_{5,n}={\left(n+\tfrac12\right)\pi\over L},
 \qquad n=0,1,\ldots,
\]

and there is no zero mode.  A gauge-invariant bulk mass changes the massive
eigenvalues but does not create a constant chiral mode without crossing a
domain eigenvalue.

This resolves an important ambiguity:

- **opposite projectors:** anomaly-safe massive mediator tower, zero long-edge
  chiral families;
- **aligned projectors:** three additional light Standard-Model families.

The frozen workplan requires the first option because the three physical
families already live on the short edge.  Interchanging both endpoint
orientations is a convention for the isolated mediator tower, but once the
junction mixing is required, the junction end must be opposite to the
short-edge physical chirality.

### 2.3 Minimal junction bridge

At \(J\), only equal Standard-Model representations may mix.  Schematically,

\[
 \delta_J\sum_{s=Q,L,u,d,e,N}
 \left(\bar\psi^{,w}_s\lambda_s\psi^{,H}_s+\mathrm{h.c.}\right),
\]

or the equivalent maximal-isotropic vertex condition, is allowed.  Every
\(\lambda_s\) is a family matrix.  Triality allows these matrices but does not
relate or determine them.  They therefore remain matching data and must be
included in the separate light-pole/Higgs-firewall audit.

No additional mirror is required by the *anomaly arithmetic*.  A mirror or
Real doubling becomes necessary only if one insists on a bulk
particle--antiparticle twist while keeping complex gauge representations and
does not instead extend the gauge bundle by the matching outer automorphism.

## 3. Faithful global groups and the meaning of \(h_B\)

The direct-product notation in Gate 758 is sufficient for Lie-algebra
spectra, but not for an eta invariant.  With integer \(x=6X\), the long-edge
representations have the common kernel generated by

\[
 z_6=(\omega,-1,e^{i\pi/3})
 \in SU(3)\times Spin(5)\times U(1)_x.
\]

Indeed,

\[
 z_6|_{(3,4)_1}=1,
 \qquad
 z_6|_{(1,4)_{-3}}=1.
\]

The maximal faithful candidate is therefore

\[
 K_H={SU(3)_c\times Spin(5)\times U(1)_x\over\mathbb Z_6}.
\]

Likewise the faithful junction group is the usual
\([SU(3)\times SU(2)\times U(1)_y]/\mathbb Z_6\), with \(y=6Y\).
The exact embeddings of this junction quotient into both edge quotients have
not yet been registered.

On the long edge the same compensator is

\[
 h_B=e^{2\pi i x/9}.
\]

Its cube is \(e^{2\pi i x/3}\).  Since
\(z_6^2=(\omega^2,1,e^{2\pi i/3})\) acts trivially, this cube equals the
colour-centre action on all admitted representations.  Thus \(g_B^3\) is
gauged and \(g_B\) has physical order three on gauge-invariant operators.

The action on physical bulk fields is

\[
 g_B({\cal Q})=e^{8\pi i/9}{\cal Q},
 \qquad
 g_B({\cal L})={\cal L}.
\]

The short-edge fundamental gives the same quark and lepton phases.  Hence:

1. \(h_B\) centralizes the junction algebra and normalizes its orthogonal
   complement;
2. it commutes with every chirality and Spin(4)-chirality projector used
   above;
3. high/long junction values carrying the same SM representation have the
   same \(g_B\) phase, so arbitrary ordinary bridge matrices \(\lambda_s\)
   preserve \(g_B\); and
4. \(N_R\) is neutral, so an \(N_R\)-only Majorana boundary form is
   algebraically invariant.

This proves normalization of the **ordinary linear domain**.  It does not
establish the global quotient bundle, determinant line or eta phase.

## 4. Continuous localized anomalies

Bulk fermion anomalies on an orbifold or interval are localized at the fixed
boundaries; cancellation only after integrating the fifth coordinate is not
enough.  This is the central result of
[Scrucca--Serone--Silvestrini--Zwirner](https://arxiv.org/abs/hep-th/0110073)
and the general broken-group calculation of
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).

The present card is stronger than an integrated cancellation: each boundary
character is anomaly-free before it is multiplied by the conventional
one-half localization weight.

### 4.1 Short Pati--Salam endpoint

Per family, treating all four-dimensional fermions as left Weyl,

\[
 (4,2,1)+(\bar4,1,2).
\]

With \(A(4)=1\),

\[
 A_{SU(4)^3}=2A(4)+2A(\bar4)=2-2=0.
\]

There is no perturbative cubic \(SU(2)\) anomaly.  Each weak factor sees four
doublets per family, hence 12 for three families; both Witten parities are
even.

### 4.2 Standard-Model junction

For one family including \(N^c\), use

\[
 Q:(3,2)_{1/6},\quad u^c:(\bar3,1)_{-2/3},\quad
 d^c:(\bar3,1)_{1/3},
\]

\[
 L:(1,2)_{-1/2},\quad e^c:(1,1)_1,\quad N^c:(1,1)_0.
\]

The independent coefficients are

\[
\begin{array}{c|ccccc}
&SU(3)^3&SU(3)^2Y&SU(2)^2Y&Y^3&\mathrm{grav}^2Y\\ \hline
\text{one family}&0&0&0&0&0.
\end{array}
\]

There are four \(SU(2)_L\) doublets per family.  Thus the high-edge boundary
character is locally clean.  The long-edge mediator character at \(J\) is a
conjugate complete family character and is separately clean; it need not cancel
against the high edge.

### 4.3 Far long-edge endpoint

The actual far-end projector supplies one complete
\(K=SU(3)\times SU(2)_L\times SU(2)_R\times U(1)_X\) family character:

\[
 (3,2,1)_{1/6}+(1,2,1)_{-1/2}
 +(\bar3,1,2)_{-1/6}+(1,1,2)_{1/2}.
\]

It obeys

\[
\begin{array}{c|cccccc}
&SU(3)^3&SU(3)^2X&SU(2)_L^2X&SU(2)_R^2X&X^3&\mathrm{grav}^2X\\ \hline
\text{one family}&0&0&0&0&0&0.
\end{array}
\]

Both weak factors again see four doublets per family.  The junction projector
supplies its conjugate, which negates every perturbative coefficient and
leaves zero unchanged.  Hence the localized anomaly is zero at both long-edge
endpoints.

### 4.4 Shared junction

The two incident edges each have zero boundary anomaly, rather than opposite
nonzero anomalies which would have to be transported through the vertex.
Consequently the graph needs neither a junction spectator nor anomaly
transfer from one edge to the other.  This is important for the Higgs
firewall: no anomaly-canceling field is forced to span the two domains.

## 5. Particle triality and its refined anomaly

Use signed all-left particle charges

\[
 q_{PA}(Q,L)=+1,
 \qquad
 q_{PA}(u^c,d^c,e^c,N^c)=-1.
\]

For each complete family,

\[
 \sum q_{PA}=0,
 \qquad
 \sum q_{PA}^3=0.
\]

The mixed cover-group sums are

\[
 A_{SU(4)^2PA}=0,
 \quad
 A_{SU(3)^2PA}=0,
\]

\[
 A_{SU(2)_L^2PA}=4N_f,
 \qquad
 A_{SU(2)_R^2PA}=-4N_f.
\]

For \(N_f=3\), these are \(\pm12=0\pmod3\).  With integer \(y=6Y\),

\[
 A_{y^2PA}=-72N_f,
 \qquad A_{y,PA^2}=0,
\]

and the analogous \(x\)-mixed coefficients at the far endpoint vanish.
All ordinary discrete-polynomial tests therefore pass endpoint by endpoint.

The physical symmetry is subtler than a direct-product \(\mathbb Z_3\),
because \(g_B^3\) is the gauged colour centre.  Lift it temporarily to a
ninth-root charge \(r_B\): coloured particles have \(r_B=4\), coloured
all-left antiparticles have \(r_B=-4\), and leptons have zero.  Then

\[
 \sum r_B=\sum r_B^3=A_{SU(3)^2r_B}=0,
\]

while

\[
 A_{SU(2)_L^2r_B}=12N_f,
 \qquad
 A_{SU(2)_R^2r_B}=-12N_f.
\]

For one family these are \(\pm3\pmod9\); for three they are
\(\pm36=0\pmod9\).  This is the expected refined three-family condition.
The Dai--Freed analysis of baryon triality finds precisely a \(\mathbb Z_9\)
class which cancels only when the generation number is a multiple of three:
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009), section 4.2.
The general \(Spin\times\mathbb Z_n\) eta conditions are derived in
[Hsieh](https://arxiv.org/abs/1808.02881).

The conventional one-half boundary localization does not spoil this result:
for three families the lifted mixed coefficient is \(36/2=18=0\pmod9\),
and the ordinary \(PA\) coefficient is \(12/2=6=0\pmod3\).

Thus three families are not merely phenomenological duplication here.  They
are the minimum positive family number which cancels the refined physical
triality class.  No exotic fermion is needed.

## 6. Five-dimensional parity anomaly and Chern--Simons levels

The following numbers use \(A(\mathbf N)=1\) for the cubic index of an
\(SU(N)\) fundamental and \(2T(\mathbf N)=1\) for mixed indices.

### 6.1 Short edge

Each five-dimensional \((4,2,1)\) or \((4,1,2)\) Dirac field has
\(SU(4)\) cubic index 2 after the spectator-doublet multiplicity.  Therefore

\[
 {1\over2}\sum_{m short}A_{SU(4)}
 ={1\over2}\,3(2+2)=6\in\mathbb Z.
\]

The right-handed four-dimensional zero mode contributes as \(\bar4\) to the
four-dimensional anomaly but its parent five-dimensional Dirac field is still
a \(4\).  Rewriting it as a charge-conjugate five-dimensional field flips the
bulk mass/regulator sign along with the representation, so the parity result
is unchanged.

### 6.2 Long edge

For \({\cal Q}=(3,4)_1\), the Spin(5) multiplicity gives

\[
 {1\over2}\sum_{m long}A_{SU(3)}
 ={1\over2}\,3\cdot4=6\in\mathbb Z.
\]

With \(x=1\) for \({\cal Q}\) and \(x=-3\) for \({\cal L}\), the covering
group abelian half-levels are

\[
 {1\over2}\sum d(R)x^3
 ={1\over2}\,3\,[12-108]=-144,
\]

\[
 {1\over2}\sum x\,[2T_{SU(3)}]
 ={1\over2}\,3\cdot4=6,
\]

\[
 {1\over2}\sum x\,[2T_{Spin(5)}]
 ={1\over2}\,3\,[3(1)-3]=0,
\]

and

\[
 {1\over2}\sum d(R)x=0.
\]

Spin(5) has no ordinary cubic invariant.  Every displayed cover half-level is
integral, so the parity anomaly forces neither a fractional Chern--Simons
level nor extra matter.

The interpretation must be kept precise:

1. **Localized inflow.**  A five-dimensional CS term varies with opposite
   signs at the two ends.  Here the localized anomaly vector is `(0,0)` on
   each edge.  A nonzero net inflow coefficient would therefore introduce a
   boundary gauge variation unless a new boundary invertible theory were
   added.  No inflow is needed.
2. **Parity/eta representative.**  Gauge-invariant regulators can differ by
   allowed integer CS counterterms.  The anomaly arithmetic proves that a
   gauge-invariant representative exists; it does not derive a preferred
   parity-odd integer phase.  Reflection/CP data or the microscopic spectral
   regulator would have to select that representative.
3. **Faithful quotient.**  Covering-group integrality is necessary but not a
   complete quantization test for non-liftable \(K_H\) bundles.  That test
   awaits the exact quotient and gluing data of Section 3.

Five-dimensional CS shifts from charged matter and their quantization are a
standard part of the five-dimensional gauge-theory consistency conditions;
see [Intriligator--Morrison--Seiberg](https://arxiv.org/abs/hep-th/9702198).
The equivalence between globally vanishing five-dimensional orbifold anomaly
inflow and a CS term is described in
[von Gersdorff--Quiros](https://arxiv.org/abs/hep-th/0305024).

## 7. Charge-conjugating Majorana domain

### 7.1 What \(g_B\) genuinely proves

At the junction,

\[
 g_B(N_R)=1.
\]

In a Nambu basis \(\chi=(N^c,N)\), the triality matrix is therefore the
identity.  It commutes with every self-adjoint particle--antiparticle boundary
matrix.  Thus \(g_B\):

- permits a local Majorana boundary form;
- preserves it for an arbitrary complex symmetric family tensor; and
- continues to forbid \(\Delta B=1,2\) junction operators.

It does **not**:

- make the Majorana tensor nonzero;
- determine its eigenvalues or phase;
- determine a boundary angle;
- identify that angle with \(1/3\); or
- remove a light neutral pole.

Because the symmetry acts trivially, the allowed coefficient space is larger,
not smaller.

### 7.2 Why the regular deck does not force \(\alpha=1/3\)

The existing three-family regular representation has eigencharacters

\[
 1,\omega,\omega^2.
\]

Using it as a translation twist gives

\[
 \alpha\in\{0,1/3,2/3\}.
\]

The invariant character \(\alpha=0\) survives.  Therefore the existing deck
does not produce a uniform nonzero Majorana gap.  Removing its invariant
vector, multiplying the deck by a common phase, or selecting only one
character is a new projector/twist choice.  It is exactly what the no-fit
rule forbids us to infer from the desired neutrino result.

### 7.3 Compatibility with the frozen gauge domain

General particle--antiparticle boundary conditions are highly constrained.
In the doubled basis they must preserve the kinetic form, the bulk mass and
the gauge action.  For a complex irreducible gauge representation,
particle--antiparticle mixing is tied to a charge-conjugating gauge-field
twist; it is not compatible with an unchanged ordinary `P1/R1` gauge
boundary condition.  These consistency equations are derived explicitly in
[Grzadkowski--Wudka](https://arxiv.org/abs/hep-ph/0501238), especially their
equations (8), (16), (19)--(20) and the complex-representation result in
section II.6.

This yields a sharp split.

- **Neutral junction condition:** at \(J\), \(N_R\) is an \(H\)-singlet, so
  an \(N_R\)-only charge-conjugating maximal-isotropic condition is compatible
  with the local gauge group and with \(g_B\).  Its family matrix/angle is
  free input.
- **Bulk Scherk--Schwarz/cover twist:** the parent lepton multiplet carries
  nonzero \(X\) and is complex under the far-end group.  A whole-multiplet
  charge-conjugating twist requires a matching charge-conjugating gauge
  automorphism or a declared Real/doubled completion.  Either changes the
  frozen Gate-758 domain.  In such twists the remaining light gauge group is
  generally reduced as part of the same operation.

Therefore the advertised no-\(\Delta\), \(\alpha=1/3\) tower is not a
completion of the frozen card.  It is a candidate new card requiring another
domain gate.

## 8. What remains for a full eta certificate

The exponentiated eta invariant is not determined by anomaly polynomials
alone.  The present record still lacks the complete tuple

\[
 (M_5,\mathrm{Spin},P_{G_w},P_{K_H},P_H,
 \iota_w,\iota_H,{\cal P}_{\partial},
 {\cal B}_{C},\mathcal R_{\rm reg}),
\]

where the \(\iota\)'s are the two faithful junction embeddings,
\({\cal B}_C\) is the actual charge-conjugating family/domain matrix and
\(\mathcal R_{\rm reg}\) includes all regulator mass signs and integer
counterterm representatives.

The Gate-748 faithful Pati--Salam result cannot simply be copied.  The long
edge has a different faithful quotient, pseudoreal Spin(5) representations,
an abelian factor and opposite endpoint projectors.  Non-liftable bundles for
the proposed \(\mathbb Z_6\) quotient must be included.

What is already certified is the following necessary subset:

| test | result |
|---|---|
| endpoint continuous anomaly polynomials | zero separately |
| weak Witten parity | 12 doublets at every relevant weak factor; pass |
| ordinary `PA` mixed sums | pass for three families |
| refined compensated-triality arithmetic | mod-9 class cancels for three families |
| covering-group parity half-levels | integral |
| required localized CS inflow | zero |
| non-liftable faithful-quotient eta | not defined from current data |
| charge-conjugating determinant phase | not defined without the actual domain matrix |

The modern reason for retaining this last distinction is the Dai--Freed
framework: a vanishing local anomaly polynomial need not determine the global
determinant-line character.  See
[Garcia-Etxebarria--Montero](https://arxiv.org/abs/1808.00009) and
[Hsieh](https://arxiv.org/abs/1808.02881).

## 9. Strict kill conditions and disposition

The audit gives the following exact decisions.

### K759-SPEC

**Fires if** opposite long-edge projectors are claimed to provide three light
families.  They provide zero chiral zero modes.  On the frozen card this is
not itself a failure because the short edge supplies the families and the
long fields are mediators.

### K759-DOM

**Fires for the proposed bulk charge-conjugating tower.**  The frozen gauge
boundary conditions have not been extended by the necessary
particle--antiparticle gauge automorphism/Real structure, and the faithful
quotient/gluing domain is not registered.  An \(N_R\)-only junction condition
avoids the representation obstruction but retains a free boundary matrix.

### K759-MAJ

**Fires decisively.**  Compensated triality allows but does not activate a
Majorana term.  The existing deck contains an invariant \(\alpha=0\)
character.  A uniform \(\alpha=1/3\), a boundary mass, or a projector removing
the invariant vector is an independent choice.

### K759-ANOM

**Does not fire on any computed local or liftable sector.**  No spectator,
mirror or arbitrarily tuned inflow is required.  It remains unadjudicated on
non-liftable quotient bundles until the eta tuple is fixed.

### K759-Z3

**Passes algebraically on the ordinary domain and in all computed anomaly
tests.**  Three families are essential.  The regulated global statement is
conditional on the missing eta computation.

## 10. Final audit verdict

The frozen fermions remove an important worry: localized anomaly cancellation
does not force a cross-edge spectator, coloured exotic or adjustable CS
inflow that would threaten the Gate-758 Higgs firewall.  The compensated
particle phase is also compatible with all ordinary boundary and junction
projectors.

But Gate 759 cannot claim a derived Majorana completion.  Its only
representation-compatible option on the frozen gauge card is an \(N_R\)-only
junction Majorana condition whose continuous family matrix is matching data.
The more ambitious charge-conjugating tower changes the gauge/domain card and
still does not obtain \(\alpha=1/3\) from \(g_B\) or the regular deck.

\[
 \boxed{\text{EXIT R / 759-MAJORANA-DOMAIN-NOT-FORCED}.}
\]

This exit should block a claimed downstream numerical neutrino or Hosotani
prediction.  It does not invalidate the two-domain bosonic firewall, and it
does not identify an anomaly no-go.  The honest successor, if pursued, is to
choose one of two explicitly different theories:

1. accept Dirac neutrinos and finish the faithful graph eta audit; or
2. register a new Real/charge-conjugating gauge bundle and derive its twist,
   rather than importing \(\alpha=1/3\).
