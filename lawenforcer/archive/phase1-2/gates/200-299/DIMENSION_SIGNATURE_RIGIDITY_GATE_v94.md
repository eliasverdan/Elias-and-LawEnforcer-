# Dimension and signature rigidity gate

## Outcome

Within the family of bundles of Lorentzian metrics on a \(d\)-dimensional
base, the trace-flipped DeWitt branch has fibre signature

\[
 \left(\frac{d(d-1)}2,d\right).
\]

It equals \((6,4)\) if and only if \(d=4\).  In that dimension, and only on
that Lorentzian branch, the factorwise compact even-Clifford algebra is

\[
 \mathrm{Cl}^0(\mathbb R^6)\oplus\mathrm{Cl}^0(\mathbb R^4)
 \cong M_4(\mathbb C)\oplus\mathbb H\oplus\mathbb H.
\]

This is a genuine rigidity statement conditional on the Lorentzian
metric-bundle construction.  It is not an unconditional prediction of four
spacetime dimensions, and it is not unique across every possible base
signature.

## 1. DeWitt signature in arbitrary Lorentzian dimension

Let the base have signature \((1,d-1)\), and use

\[
 G_\lambda(h,h)=h_{\mu\nu}h^{\mu\nu}
 +\lambda(\operatorname{tr}h)^2.
\]

At \(\lambda=0\), the induced form on symmetric tensors has

\[
 N_+=1+\frac{d(d-1)}2,\qquad N_-=d-1.
\]

The trace direction \(h=cg\) has norm

\[
 G_\lambda(cg,cg)=dc^2(1+d\lambda).
\]

It becomes null at \(\lambda=-1/d\) and changes from positive to negative
when \(\lambda<-1/d\).  Therefore

\[
 \operatorname{sig}G_\lambda=
 \begin{cases}
 \left(1+\frac{d(d-1)}2,d-1\right),&\lambda>-1/d,\\[2mm]
 \left(\frac{d(d-1)}2,d\right),&\lambda<-1/d.
 \end{cases}
\]

For \(d=4\), this is

\[
 (7,3)\quad\text{or}\quad(6,4),
\]

separated by the degenerate value \(\lambda=-1/4\).

### Theorem 1.1

On the trace-flipped Lorentzian branch,

\[
 \operatorname{sig}G_\lambda=(6,4)
 \quad\Longleftrightarrow\quad d=4.
\]

### Proof

The negative index is \(d\), so equality with \((6,4)\) immediately gives
\(d=4\).  The positive index is then \(4\cdot3/2=6\).

## 2. Clifford-type rigidity

For an \(n\)-dimensional Euclidean space,

\[
 \dim_{\mathbb R}\mathrm{Cl}^0(\mathbb R^n)=2^{n-1}.
\]

Hence a \(32\)-dimensional even Clifford factor requires \(n=6\), and an
\(8\)-dimensional factor requires \(n=4\).  Real periodicity then fixes their
division-algebra types:

\[
 \mathrm{Cl}^0(\mathbb R^6)\cong M_4(\mathbb C),
 \qquad
 \mathrm{Cl}^0(\mathbb R^4)\cong\mathbb H\oplus\mathbb H.
\]

The unflipped \(d=4\) branch instead has dimensions \(7+3\) and gives

\[
 \mathrm{Cl}^0(\mathbb R^7)\oplus\mathrm{Cl}^0(\mathbb R^3)
 \cong M_8(\mathbb R)\oplus\mathbb H,
\]

not the Pati--Salam algebra.  Thus the DeWitt branch is algebraically
load-bearing.

## 3. Why this is not an absolute uniqueness theorem

For a base of signature \((s,t)\), the unmodified induced form on symmetric
tensors has

\[
 N_+=\frac{s(s+1)}2+\frac{t(t+1)}2,\qquad N_-=st.
\]

A four-dimensional split-signature base \((2,2)\) therefore also gives
\((6,4)\) before the trace direction is flipped.  The result is unique only
after retaining the physically stated Lorentzian \((1,d-1)\) hypothesis.

Likewise,

\[
 \dim\operatorname{Sym}^2(T^*X)=10
\quad\Longleftrightarrow\quad d=4,
\]

and

\[
 d+\frac{d(d+1)}2=14
\quad\Longleftrightarrow\quad d=4.
\]

These equations show consistency and rigidity.  They do not independently
derive four dimensions if the label \(Y^{14}\) was itself obtained by starting
with a four-dimensional base.

## 4. Strongest combined theorem

The strengthening steps support the following statement.

> **Cartan--Clifford--Majorana recovery theorem.**
> Let \(X\) be a four-dimensional Lorentzian spacetime and let the DeWitt
> metric on \(\operatorname{Sym}^2(T^*X)\) lie on its trace-flipped
> \(\lambda<-1/4\) branch.  The ordered compact Cartan factors canonically
> define
> \[
> \mathcal A_{\rm PS}
> =M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R
> \]
> and its faithful real chiral order-zero bimodule.  Given a nonzero
> decomposable rank-one Majorana block in the right chiral sector, its two
> partial support projectors and the finite first-order condition determine
> the unique maximal reduced real star algebra
> \[
> \mathcal A_{\rm SM}
> =\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).
> \]
> The inherited \(32\)-state module carries the KO-dimension-six grading,
> reality, order-zero, and one-family first-order kinematics.

The theorem is independent of Wilson order and the K3/\(E_8\) topology.
SC299 removes the residual orbit-type choice: the decomposable Segre variety
is the unique closed complexified-group orbit in
\(\mathbb P(\bar4\otimes2)\), and all its representatives give conjugate
embeddings. The residual input is only activation of a nonzero Majorana
coefficient. The unpointed \(Y^{14}\) geometry cannot select a representative
or force that coefficient to be nonzero because
\(SU(4)\times SU(2)_R\) acts transitively on the closed orbit and the relevant
representation admits no invariant Majorana scalar.

## 5. Publication-level interpretation

The substantive result is not that the abstract algebra
\(\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)\) has been rediscovered.  Its
content is the explicit geometric chain

\[
 \text{DeWitt signature}
 \longrightarrow
 \text{factorwise even Clifford algebra}
 \longrightarrow
 \text{real chiral bimodule}
 \longrightarrow
 \text{Majorana support and first-order equalizer}.
\]

The claim is strong enough for a focused mathematical-physics paper if it is
presented as a canonical Pati--Salam construction plus a pointed Majorana
reduction theorem and an intrinsic-selection no-go.  It is not yet defensible
to say that bare metric geometry uniquely derives the complete Standard Model
spectral triple.

The exact audit is scripts/288_dimension_signature_uniqueness.py.
