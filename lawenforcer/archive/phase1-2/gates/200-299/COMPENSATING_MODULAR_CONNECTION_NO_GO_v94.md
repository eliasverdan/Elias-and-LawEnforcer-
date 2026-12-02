# Fixed compensating modular-connection theorem (SC273)

## Outcome

There is no **local decomposable** compensating modular connection constructed
solely from the fixed physical density \(H\) that simultaneously:

1. preserves one domain under all six weak channel transformations;
2. retains the full physical unequal Plancherel weight;
3. gives a core Breuer--Fredholm operator;
4. restores the unmodified order-13 spectral asymptotics and SC270 moment.

More precisely, under the no-new-field requirement, both possible classes of
repair are exhausted:

- every additive matrix compensator that cancels the unbounded modular charge
  also removes the noncentral part of \(\log H\) that generates the physical
  channel weights;
- every nonlinear coercive function of the canonical modular generator that
  makes core spectral windows finite fails full weak gauge-domain invariance.

The obstruction is structural:

\[
 \boxed{\text{gauge-domain closure removes the physical modular shift},}
\]

while

\[
 \boxed{\text{retaining the physical modular shift obstructs gauge-domain
 closure}.}
\]

Therefore the exact compensating theorem closes negatively within the current
ontology. Escaping it requires a transforming/dynamical weight, a new
Stueckelberg field, restriction of the weak gauge group, or abandonment of the
exact spectral-action claim.

## 1. Setting

Put

\[
 L(\lambda)=\log H(\lambda)
 =\operatorname{diag}(\ell_1,\ell_2,\ell_3,\ell_4),
 \qquad \ell_a=\log\rho_a.
\]

The exterior-trivialized continuous core has canonical generator

\[
 K_H=P+L.
\]

For a matrix unit,

\[
 [K_H,E_{ab}]=\delta_{ab}E_{ab},
 \qquad
 \delta_{ab}=\ell_a-\ell_b.
\]

For every incident/nonincident Weyl-wall pair,

\[
 \delta_{ab}(u)=-2\log|u|+O(1),
\]

and the reverse transition carries \(-\delta_{ab}\). By continuity, the
available modular shifts contain arbitrarily large intervals in both
directions.

## 2. Additive-compensator classification

Let \(C(\lambda)=C(\lambda)^*\) be any fixed measurable channel-space
connection constructed from the existing data, and set

\[
 T=L+C.
\]

Assume that every commutator

\[
 [T,E_{ab}]
\]

is an essentially bounded multiplication operator. Write \(T=(T_{ij})\).
The entries of the commutator include:

\[
 ([T,E_{ab}])_{ib}=T_{ia}\quad(i\ne a),
\]

\[
 ([T,E_{ab}])_{aj}=-T_{bj}\quad(j\ne b),
\]

and

\[
 ([T,E_{ab}])_{ab}=T_{aa}-T_{bb}.
\]

Requiring boundedness for all \(a,b\) therefore forces every off-diagonal
entry of \(T\) and every diagonal difference to be bounded. Hence

\[
 \boxed{T=c(\lambda)1+B(\lambda),\qquad B\in
 L^\infty(\mathfrak a^*,M_4).}
\]

Equivalently,

\[
 \boxed{C=-L+c1+B.}
\]

This is the complete additive classification. The unbounded noncentral part
of \(L\) must be cancelled; only a scalar unbounded part can remain.

### 2.1 Loss of the physical channel weight

SC272 recovers the physical density because translating
\(p\) by \(\ell_a\) gives

\[
 e^{-p}dp=\rho_a e^{-q}dq.
\]

After the classified compensation, the shifts are eigenvalues of
\(c1+B\). Their pairwise differences are bounded. Consequently their
exponential ratios are bounded above and below by constants determined by
\(\|B\|_\infty\).

The physical ratios are not bounded:

\[
 \frac{\rho_a}{\rho_b}\sim\frac{C}{u^2}.
\]

Thus no compensated trace can reproduce
\(\operatorname{diag}(\rho_1,\ldots,\rho_4)\). In the exact-cancellation case
\(B=0\), all four shifts are identical and only one scalar density remains.

Therefore:

\[
 \boxed{\text{additive gauge closure is incompatible with exact physical
 weight recovery}.}
\]

## 3. Nonlinear modular coercions

Consider the more general derived modular component

\[
 D_g=g(K_H)
\]

for a real Borel function \(g\), finite almost everywhere. On a weak
transition,

\[
 [g(K_H),E_{ab}]
 =\left[g(p+\ell_a)-g(p+\ell_b)\right]E_{ab}.
\]

Since \(p\) ranges over all of \(\mathbb R\), this is

\[
 \left[g(x+\delta_{ab})-g(x)\right]E_{ab}.
\]

### 3.1 Bounded-commutator no-go

The values of \(\delta_{ab}\) and \(-\delta_{ab}\) contain arbitrarily large
continuous intervals. If the above commutators are bounded uniformly for all
six weak directions, then

\[
 |g(x+d)-g(x)|\le C
\]

for all \(x\) and all sufficiently large positive and negative \(d\).
Local boundedness of a Dirac functional calculus then implies that \(g\) has
bounded range.

A bounded \(g\) cannot control the negative-\(p\) end of the core measure
\(e^{-p}dp\). Once a spectral window exceeds \(\|g\|_\infty^2\), it contains
the entire dual direction and has infinite trace. Hence:

\[
 \boxed{\text{bounded full weak commutators}
 \Longrightarrow g\text{ bounded}
 \Longrightarrow\text{not Breuer--Fredholm}.}
\]

### 3.2 Domain-invariance no-go

Bounded commutators are stronger than necessary, so impose only that every
weak matrix unit preserve \(\operatorname{Dom}g(K_H)\). The closed graph
theorem then requires, for each direction, a uniform graph estimate

\[
 |g(x+\delta_{ab}(\lambda))|
 \le C\left(1+|g(x)|\right).
\]

For core-trace-compact windows, \(g(q)\) must become unbounded along the
negative-\(q\) tail; otherwise a sublevel set contains a tail of infinite
\(e^{-q}dq\)-measure. Fix an \(x\) where \(g(x)\) is finite and use the
reverse weak transition with
\(\delta_{ba}(\lambda)\to-\infty\). The left side becomes unbounded while the
right side stays fixed. The graph estimate fails.

Therefore:

\[
 \boxed{\text{core Breuer--Fredholmness}
 +\text{both weak orientations}
 \Longrightarrow\text{no common gauge-invariant domain}.}
\]

This includes linear, polynomial, exponential and super-exponential choices
of \(g\).

### 3.3 General matrix-valued local modular operators

The conclusion is not limited to the two displayed ansätze. Let

\[
 G(p,\lambda)=G(p,\lambda)^*\in M_4(\mathbb C)
\]

be any local decomposable modular operator. Applying the entry calculation of
Section 2 at each \((p,\lambda)\) shows that bounded commutators with all
matrix units force

\[
 \boxed{G(p,\lambda)=g(p,\lambda)1+B(p,\lambda),\qquad
 B\in L^\infty.}
\]

Thus every unbounded coercive part is channel-scalar. A bounded matrix
remainder can change channel weights only by uniformly bounded ratios and
cannot reproduce \(\rho_a/\rho_b\sim C/u^2\).

If bounded commutators are weakened to common graph-domain invariance, the
closed-graph argument gives uniform equivalence of the four channel graph
norms. Exact physical-weight recovery requires their relative modular shifts
to become unbounded at a wall, contradicting that equivalence. Hence the same
no-go holds for the general local matrix-valued class.

A nondecomposable integral kernel in \((p,\lambda)\) is not covered by this
statement. Such an operator moves spectral parameters and is no longer a
local four-dimensional module connection; adopting it would be a new
nonlocal dynamics, analogous to the Weyl-kernel replacement rejected in
SC270.

## 4. Exact order-13 and moment no-go

Let

\[
 V_g(R)=\int_{\{q:g(q)^2\le R\}}e^{-q}dq.
\]

Core-trace-compactness is exactly the requirement that \(V_g(R)<\infty\) for
finite \(R\). Since \(g\) is finite almost everywhere and a self-adjoint
multiplication operator must be densely defined, monotone convergence gives

\[
 \boxed{V_g(R)\longrightarrow\infty\quad(R\to\infty).}
\]

The modular direction therefore always contributes a nonconstant counting
factor. Examples show the possible severity:

\[
 \begin{array}{c|c}
 g(q)&V_g(R)\\ \hline
 q&2\sinh\sqrt R\\
 e^{-q/d}&R^{d/2}\\
 \exp(e^{-q})&\frac12\log R
 \end{array}
\]

The last choice can preserve the numerical power called spectral dimension
13, but introduces a logarithmic factor and does not restore the exact
order-13 heat expansion or coefficient. No densely defined coercion has
\(V_g(R)\) equal to a finite constant at high energy.

The same conclusion follows at the cutoff-functional level. Define

\[
 \Psi_g(z)=\int_{\mathbb R}e^{-q}
 \chi\left(\frac{z+g(q)^2}{\Lambda^2}\right)dq.
\]

For \(\Psi_g(z)\) to equal the original
\(\chi(z/\Lambda^2)\) for every admissible profile, the pushforward of
\(e^{-q}dq\) under \(g^2\) would have to be a unit point mass at zero. That
would force \(g=0\) almost everywhere on the effective measure and destroy
trace-compactness.

Thus:

\[
 \boxed{\mathcal M_{\chi,g}^{\rm core}
 \ne\mathcal M_\chi\quad\text{for a genuine core coercion}.}
\]

Exact recovery by dividing through \(V_g\), choosing a special profile, or
subtracting the modular factor is a normalization prescription, not a
spectral derivation.

## 5. The relative scale cannot be selected internally

Even before the no-go above, every

\[
 \mu g(K_H),\qquad\mu>0,
\]

has the same modular covariance and qualitative compactness properties.
Neither the Tomita data nor the compact-Clifford module distinguishes one
\(\mu\). Choosing it is choosing a metric on the dual modular direction.

The physical Plancherel density fixes the modular flow but not a Dirac length
for that flow. Therefore \(\mu\) cannot be derived from the currently listed
inputs by uniqueness.

## 6. Exact theorem

> **Fixed local modular-compensator no-go.** Let the physical channel weight
> be the SC226 weight \(H=\operatorname{diag}(\rho_a)\), and require the full
> six weak channel transitions in both orientations. Let the modular
> correction be a local decomposable operator constructed from the fixed
> weight and its continuous-core generator, with no additional transforming
> field. Then no such matrix-valued operator--including every additive
> compensator and every densely defined scalar functional calculus of
> \(K_H\)--can simultaneously provide:
>
> 1. a common gauge-invariant self-adjoint domain;
> 2. core Breuer--Fredholmness;
> 3. exact recovery of the unequal physical channel weight;
> 4. the unmodified order-13 spectral asymptotics and SC270 moment.

The proof is the combination of:

\[
 \text{bounded weak derivations}
 \Rightarrow L+C=c1+B_{\rm bounded},
\]

\[
 \text{domain invariance}
 +\text{dual coercivity}
 \Rightarrow\bot,
\]

and

\[
 \text{dual coercivity}\Rightarrow V_g(R)\to\infty.
\]

## 7. Programme consequence

SC272 remains a real positive construction: it supplies a fixed-domain
physical-weight Breuer--Fredholm family with 21 directly added positive-norm
module connections. SC273 proves that its remaining failures cannot be
removed by a fixed compensator derived solely from \(H\).

Only four branches remain:

1. **dynamical weight:** let \(H\) transform and construct its kinetic,
   constraint and BV sectors;
2. **new compensator field:** add a modular Stueckelberg degree of freedom;
3. **restricted gauge group:** keep only the centralizer of \(H\);
4. **relative-vacuum EFT:** retain all 21 local fields and the SC270 positive
   local Hessian without claiming an exact full spectral action.

The first two are new theories, the third loses Pati--Salam weak mixing, and
the fourth is the already selected physical interpretation. No fifth
fixed-weight compensating mechanism remains within the stated class.

## Reproduction

Run: python scripts/273_fixed_modular_compensator_no_go.py
