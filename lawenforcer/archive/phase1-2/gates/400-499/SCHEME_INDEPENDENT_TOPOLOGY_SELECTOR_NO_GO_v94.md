# Scheme-independent topology-selector no-go

## Outcome

No committed action, determinant, eta, torsion, anomaly or bordism functional
currently forces the \(A_2/C_3\) local sector over \(E_6/T^*\), and none
activates primitive Wilson holonomy.

The exact renormalized comparison has the schematic form

\[
\Gamma_\Gamma^{\rm ren}
=\Gamma_\Gamma^{\rm inv}
-p\log T_\Gamma
+\gamma\mathcal E_\Gamma
+c_\Gamma(\mu),
\]

where the first two terms can contain scheme-independent nonlocal data, while
the last two are allowed local finite data.  The universal ALE energies are

\[
\mathcal E_{A_2}=\frac{64\pi^2}{3},
\qquad
\mathcal E_{E_6}=\frac{167\pi^2}{3}.
\]

Consequently a finite curvature shift \(\gamma\mapsto\gamma+\delta\)
changes the relative action by

\[
\Gamma_{E_6}-\Gamma_{A_2}
\longmapsto
\Gamma_{E_6}-\Gamma_{A_2}
+\delta\frac{103\pi^2}{3},
\]

before even allowing the independent isotropy-point difference
\(c_{T^*}-c_{C_3}\).  The shift preserves both Ricci-flat hyperkähler,
anti-self-dual, Bach-flat saddles and all boundary/Dirac labels.  Therefore
the sign of the full cross-topology ordering is not scheme independent.

The new exact calculation in this gate extends Gate 455's cone character to
the direct lens candidate:

\[
\boxed{C_{\rm gh}(C_3)=\frac{10}{27}\ne0.}
\]

For comparison,

\[
C_{\rm gh}(T^*)=-\frac{1543}{1728}\ne0.
\]

Thus a rule admitting only a quotient with no localized cone counterterm
selects **neither** sector.  Both require finite isotropy-point matching.  The
strongest remaining action-level datum is one real relative normalization

\[
\boxed{
\Delta c_{\rm top}(\mu)=c_{C_3}(\mu)-c_{T^*}(\mu),}
\]

or a UV-derived one-sided bound strong enough to prevent reversal of the bare
\(103\pi^2/3\) advantage of \(A_2\).

Within a **fixed** topology, flat-twist relative determinants do cancel local
counterterms and are genuinely more robust.  Unfortunately their current
sign selects the trivial Wilson stratum on both candidates.  The action route
therefore closes negative twice: it cannot select the topology across
components, and its robust within-component comparison does not activate the
primitive character.

## 1. Exact \(C_3\) graviton--ghost cone coefficient

Use Gate 455's de Donder leading-symbol character

\[
W(g)=\frac12\chi_{\operatorname{Sym}^2T^*}(g)-\chi_{T^*}(g),
\qquad
\chi_{\operatorname{Sym}^2}(g)
=\frac{(\operatorname{tr}A_g)^2+operatorname{tr}(A_g^2)}2.
\]

For the suspended \(C_3\) quotient, each of the two nonidentity elements acts
on the four-real-dimensional tangent space with

\[
\operatorname{tr}A_g=-2,
\qquad
\operatorname{tr}(A_g^2)=-2,
\qquad
\det(1-A_g)=9.
\]

Hence

\[
\chi_{\operatorname{Sym}^2}=1,
\qquad
W=\frac12+2=\frac52.
\]

There are two fixed poles and two nonidentity group elements, so

\[
C_{\rm gh}(C_3)
=\frac{2}{3}\left(2\frac{5/2}{9}\right)
=\frac{10}{27}.
\]

The corresponding scalar and trace-removed values are

\[
C_{\rm scalar}(C_3)=\frac4{27},
\qquad
C_{\rm gh}-\frac12C_{\rm scalar}=\frac8{27}.
\]

Cancellation by an added scalar determinant would require the specifically
tuned exponent

\[
-\frac{C_{\rm gh}}{C_{\rm scalar}}=-\frac52,
\]

not \(0\) or the conventional \(\pm1/2\).  Therefore neither trace removal
nor a standard scalar convention removes the point counterterm.

## 2. Resolved-cap finite-shift theorem for both candidates

For an ADE ALE resolution with rank \(r\), group at infinity \(\Gamma\) and
\(\chi=r+1\), the convention used by Gate 456 gives

\[
\mathcal E_\Gamma
=8\pi^2\left(\chi-\frac1{|\Gamma|}\right).
\]

It reproduces

\[
\begin{array}{c|c|c|c|c}
&r&|\Gamma|&\chi&\mathcal E/\pi^2\\ \hline
A_2&2&3&3&64/3\\
E_6&6&24&7&167/3.
\end{array}
\]

On a Ricci-flat ASD cap the Weyl-squared and Euler densities integrate to the
same normalized curvature number.  Therefore

\[
S_\Gamma^{(4)}=(\gamma_W+\gamma_{\rm GB})\mathcal E_\Gamma.
\]

The Euler coefficient is invisible to the local field equations, and an
Einstein metric is Bach-flat.  A finite shift of either coefficient therefore
preserves the saddle while changing its finite weight.  Even positivity of
the Weyl-squared kinetic coefficient does not fix the sum, because the Euler
coefficient shifts independently.

One possible **conditional** selector remains: if an external UV prescription
fixes the complete common coefficient to be positive and fixes the relative
point constants, then \(A_2\) is the strict minimum.  Likewise, a normalized
sum over the infinite cyclic tower with a suitably controlled measure could
motivate a positive large-rank coefficient.  Neither the UV matching rule nor
the topology measure is present in the committed framework, so neither is a
current forcing theorem.

## 3. Why common-shift cancellation does not help

Gate 436 correctly observes that a topology-independent additive constant
cancels from

\[
\Delta\Gamma_{12}=\Gamma(q_1)-\Gamma(q_2).
\]

The present terms are not common evaluations:

- \(\mathcal E_{A_2}\ne\mathcal E_{E_6}\);
- the isotropy-supported couplings are labelled by different groups;
- the cone logarithmic coefficients are different and nonzero;
- the two determinant problems do not share one principal-plus-APS boundary
  symbol and one determinant-line reference.

Thus common normalization cancellation removes none of the load-bearing
relative ambiguity.

## 4. Audit of the candidate invariant selectors

### Eta and rho invariants

Eta distinguishes the trivial character from the primitive inverse pair but
enters the exponentiated determinant as a unit-modulus phase.  The completed
bulk inflow restores integral APS consistency sector by sector.  It neither
orders \(A_2\) against \(E_6\) nor excludes the trivial character.

### Ray--Singer torsion

For the primitive acyclic line,

\[
T_{L(3,1)}=3,
\qquad
T_{S^3/T^*}=\frac32.
\]

This gives a genuine finite ratio two.  If the measure contains \(T^p\), its
contribution to the relative free energy is only \(p\log2\).  An allowed
local relative constant can reverse any such finite bias.  The trivial line
is nonacyclic, so its torsion additionally depends on harmonic zero-mode
normalization and cannot canonically activate the primitive stratum.

### Relative determinants

Relative determinant scheme independence applies when operators share the
same principal and APS boundary symbols.  Flat twists on one fixed topology
meet that test; different ADE caps do not.  Their determinant-line reference
normalizations remain independent.

### Anomaly and bordism

The retained representation has trivial global anomaly through the committed
Spin(10) embedding.  Trivialization occurs separately on each connected
background component and supplies no relative normalization.  The nonzero
\(BZ_3\)-decorated bordism class protects a primitive character once it is
given, but it does not activate it.  Adding a Dijkgraaf--Witten character
would add a phase with a new discrete coupling.

### Fixed-topology Wilson functional

On \(S^3/T^*\), the exact table has

\[
9V_{\rm trivial}=0,
\qquad
9V_{\rm SM}=527,
\]

and every breaking sector is positive.  On the lens candidate the exact
kernel coefficients give

\[
V_{\rm lens}=\frac{F}{18}+\frac{4G}{9}>0
\]

for every nontrivial sector with charged content.  These within-topology
differences are counterterm-robust—and select the trivial stratum.  Reversing
them needs new nonlocal dynamics or new charged content, not a local finite
subtraction.

## 5. Exact remaining forcing alternatives

The action lane now has only two honest positive completions:

1. derive \(\Delta c_{\rm top}(\mu)\), the common curvature coefficient and
   the topology measure from a UV completion;
2. derive a scheme-independent bound
   \[
   c_{A_2}-c_{E_6}<\gamma\frac{103\pi^2}{3}
   \]
   strong enough to preserve the \(A_2\) ordering.

Minimal subtraction, setting finite point terms to zero, or declaring the
bare spectral coefficient physical are possible conventions, not derivations.

The cleaner non-energetic route remains the SC494 normal-isotropy statement:

\[
(N^{\rm ALE}_0,J)\simeq(R^4_-,J_R)
\quad\text{and}\quad
\Gamma_{\rm ALE}=\langle W_R\rangle=C_3.
\]

It forces the local \(A_2\) type without comparing disconnected topology
weights.  It is still one geometric bridge and still does not determine the
global Cauchy topology.

## 6. Verdict

\[
\boxed{
\begin{array}{l}
\textbf{CROSS-TOPOLOGY ACTION SELECTOR: NO-GO at current framework level},\\
\textbf{NO-CONE-COUNTERTERM RULE: selects neither }C_3\textbf{ nor }T^*,\\
\textbf{FIXED-TOPOLOGY WILSON DYNAMICS: robustly prefer the trivial stratum},\\
\textbf{SMALLEST ACTION DATUM: }\Delta c_{\rm top}(\mu)\textbf{ or a UV bound},\\
\textbf{CLEANEST STRUCTURAL ROUTE: full effective }C_3\textbf{ ALE isotropy},\\
\textbf{GLOBAL TOPOLOGY: still unforced}.
\end{array}}
\]

## Reproducibility

`scripts/495_scheme_independent_topology_selector.py` verifies the new
\(C_3\) graviton--ghost cone coefficient, its scalar/trace variants, the
Gate-455 \(T^*\) regression, both resolved-cap energies and their finite-shift
ambiguity, torsion and Wilson inequalities, and the committed source anchors
that delimit relative determinant and global-topology scope.
