# Charged-pairing construction of the family translation

> **Round-five charge correction.**  The abstract two-pairing theorem in
> this file is unchanged.  Its original physical discussion did not cleanly
> separate total field holonomy from the charge of the induced bilinear on
> the external family coefficient.  If the bare \(\Delta\) line has degree
> \(d\ne0\), the charge-conjugate \(N^c\) line has fixed degree \(-d\).
> The total-neutral dressed Majorana composite therefore induces external
> charge \(s_M=2d\), not zero.  A total-neutral/dressed metric Higgs induces
> \(s_D=d\), whereas its bare Wilson eigencomponent induces \(s_D=0\).
> Both are distinct from \(s_M\).  The monolith pair \((1,2)\) is the first
> case with orientation \(d=2\).  The metric inverse-character descent and
> the nonvanishing of \(Y_\nu\) remain unproved.  See
> `interface_work/proof_round5/metric_higgs_neutrino_map_charge_and_nonvanishing.md`.

## Verdict

The missing \(\mathbb Z _3\) translation need not be postulated as an
abstract operator **if** two perfect deck-equivariant fermion pairings of
different character charges can be constructed on the physical family
coefficient.

For a physical family coefficient

\[
 K=\bigoplus_{a\in\mathbb Z _3}K_a\otimes\chi_a,
 \qquad n_a=\dim_{\mathbb C}K_a,
\]

two perfect pairings

\[
 B_s:K\otimes K\longrightarrow\chi_s,
 \qquad
 B_t:K\otimes K\longrightarrow\chi_t,
 \qquad s\ne t,
\]

construct an isomorphism

\[
 K\cong K\otimes\chi_{s-t}.
\]

Consequently \(n_0=n_1=n_2\).  A primitive nonzero coefficient, or an
actual physical coefficient of dimension three, is therefore

\[
 \boxed{K_{\rm phys}\cong
 \chi_0\oplus\chi_1\oplus\chi_2.}
\]

In the monolith's conditional neutrino convention, **provided the metric
component is given a total-neutral inverse-character descent**, the
Majorana and Dirac selection rules have the two distinct charges needed by
the theorem:

\[
 q_i+q_j=1\pmod3
 \quad\hbox{and}\quad
 q_i+q_j=2\pmod3.
\]

This is a conditional compression of the family-selection problem to two
operator questions.  It is not yet an unconditional closure: the present
\(\Delta\) construction does not prove a perfect generation-space
Majorana form, and the metric--Higgs intertwiner does not force a nonzero,
still less invertible, neutrino Yukawa matrix.  The common left/right
family coefficient and the relevant deck covariance must also survive the
auxiliary-to-physical realization.

---

## 1. Charged perfect forms

Write the character group additively.  A charge-\(s\) bilinear is a
\(\mathbb Z _3\)-equivariant map

\[
 B_s:K\otimes K\longrightarrow\chi_s.
\]

Equivariance gives the support rule

\[
 B_s(K_a,K_b)\ne0
 \quad\Longrightarrow\quad
 a+b=s\pmod3.
\]

Call \(B_s\) perfect when its adjoint map

\[
 \beta_s:K\longrightarrow K^*\otimes\chi_s,
 \qquad
 \beta_s(v)=B_s(v,\,\cdot\,),
\]

is an isomorphism.  Restricting \(\beta_s\) to character blocks shows

\[
 \boxed{n_a=n_{s-a}\quad\text{for every }a.}
\]

Thus one perfect form implements the reflection

\[
 r_s(a)=s-a
\]

on the character labels.  One reflection has two orbits and does not by
itself force the regular representation.

---

## 2. Two-intertwiner regularity theorem

### Theorem

Let \(B_s\) and \(B_t\) be perfect equivariant bilinears on the same
coefficient \(K\), with \(s\ne t\) in \(\mathbb Z _3\).  Then

\[
 K\cong K\otimes\chi_{s-t}
\]

and

\[
 n_0=n_1=n_2.
\]

Hence

\[
 K\cong m\,
 (\chi_0\oplus\chi_1\oplus\chi_2)
\]

for a unique \(m\ge0\).  If \(K\) is nonzero and primitive under this
translation, equivalently it consists of one cyclic orbit, then \(m=1\).
The same conclusion follows if \(\dim_{\mathbb C}K=3\).

### Proof

Tensor \(\beta_t\) by \(\chi_{s-t}\):

\[
 \beta_t\otimes1_{\chi_{s-t}}:
 K\otimes\chi_{s-t}
 \stackrel{\sim}{\longrightarrow}
 K^*\otimes\chi_s.
\]

The composition

\[
 \boxed{
 U_{s,t}
 =
 (\beta_t\otimes1_{\chi_{s-t}})^{-1}\beta_s:
 K\stackrel{\sim}{\longrightarrow}K\otimes\chi_{s-t}}
\]

is therefore an invertible character translation.  At the multiplicity
level the two perfect forms give

\[
 n_a=n_{s-a},
 \qquad
 n_a=n_{t-a}.
\]

Composing the reflections gives

\[
 r_s r_t(a)=a+s-t.
\]

Because every nonzero element of \(\mathbb Z _3\) generates the group,
all three multiplicities agree.  The remaining statements follow.
\(\square\)

Strictly, \(U_{s,t}\) is a charged isomorphism into a character twist, not
an untwisted endomorphism of \(K\).  After a local trivialization of the
flat character line its underlying map cycles the three sectors; its polar
part may be chosen unitary.  For bundles, perfection means that
\(\beta_s\) and \(\beta_t\) are everywhere invertible bundle maps into the
corresponding physical flat lines.

On the regular basis \((\chi_0,\chi_1,\chi_2)\), canonical perfect forms
are

\[
 (P_s)_{ab}=\delta_{a+b,s}.
\]

For the two charges used below,

\[
 P_1=
 \begin{pmatrix}
 0&1&0\\
 1&0&0\\
 0&0&1
 \end{pmatrix},
 \qquad
 P_2=
 \begin{pmatrix}
 0&0&1\\
 0&1&0\\
 1&0&0
 \end{pmatrix}.
\]

Their composition is a three-cycle, up to the choice of generator
orientation.

The theorem cannot determine the common multiplicity \(m\).  If
\((K,B_s,B_t)\) satisfies its hypotheses, then the block-diagonal direct
sum of \(m\) copies satisfies the same hypotheses for every \(m\ge1\).
Thus perfection and deck covariance alone prove \(K=mK_{\rm reg}\), not
\(m=1\).  A rank, cyclicity or primitive-object statement is logically
unavoidable.

---

## 3. A weaker rank-three criterion

For the physical charges appearing in the neutrino texture, full
invertibility of both pairings is more than is needed.

### Proposition

Assume:

1. \(\dim_{\mathbb C}K=3\);
2. a charge-one form \(B_1\) is perfect;
3. a charge-two form \(B_2\) is nonzero.

Then

\[
 K\cong\chi_0\oplus\chi_1\oplus\chi_2.
\]

### Proof

Perfection of \(B_1\) gives

\[
 n_0=n_1.
\]

Together with \(n_0+n_1+n_2=3\), this leaves only

\[
 (n_0,n_1,n_2)=(1,1,1)
 \quad\hbox{or}\quad
 (0,0,3).
\]

On \(3\chi_2\), every tensor pair has charge

\[
 2+2=1\pmod3.
\]

Every charge-two bilinear therefore vanishes.  The hypothesis
\(B_2\ne0\) excludes this last nonregular case. \(\square\)

The charge-inverted statement is identical.  More generally, a
rank-three coefficient admitting perfect forms of two distinct charges is
necessarily regular.

---

## 4. Conditional physical realization by the neutrino operators

This subsection uses the **globally inverted**
\(d=2\) convention and a total-neutral/dressed Dirac scalar:
\[
(s_M,s_D)=(2d,d)=(1,2).
\]
In the source \(d=1\) convention every label \(1\leftrightarrow2\) is
exchanged.  If the bare metric Wilson eigencomponent is used instead, the
Dirac charge is \(s_D=0\).  The abstract theorem requires only
\(s_M\ne s_D\); the hard-coded \(B_1,B_2\) notation below is not
convention independent.

The monolith assigns generation characters \(q_i\in\mathbb Z _3\).  In
its displayed all-left/two-component charge convention, the
right-neutrino Majorana selection rule becomes

\[
 q_i+q_j=1\pmod3,
\]

whereas its neutrino Dirac rule becomes

\[
 q_i+q_j=2\pmod3.
\]

Accordingly, the displayed \(M_R\) and \(m_D\) have the support patterns
of \(B_1\) and \(B_2\):

\[
 M_R\sim
 \begin{pmatrix}
 0&*&0\\
 *&0&0\\
 0&0&*
 \end{pmatrix},
 \qquad
 m_D\sim
 \begin{pmatrix}
 0&0&*\\
 0&*&0\\
 *&0&0
 \end{pmatrix}.
\]

There is an important typing condition.  A Dirac operator naturally pairs
left and right coefficient spaces,

\[
 B_D:K_L\otimes K_R\longrightarrow\chi_2,
\]

whereas \(M_R\) pairs \(K_R\) with itself.  To apply the theorem one must
have a common, deck-equivariant family coefficient

\[
 K_L\cong K_R\cong K
\]

inside each complete \(V_{16}\) atom.  Equality of dimensions is not
enough; the identification must itself intertwine the deck action.

The clean convention is to write every finite fermion as a left-handed
Weyl field.  Let \(N^c\) denote the left-handed charge conjugate occupying
the right-neutrino slot of the \(V_{16}\).  After stripping the fixed gauge
characters, the two vertices are then

\[
 N_i^cN_j^c,
 \qquad
 L_i\widetilde HN_j^c.
\]

With fixed Wilson characters \(1,1\) on the two \(N^c\) legs and trivial
fixed characters on \(L,\widetilde H\), invariance gives respectively

\[
 1+1+q_i+q_j=0,
 \qquad
 0+0+1+q_i+q_j=0,
\]

which are exactly the charge-one and charge-two generation rules above.
The monolith currently writes the second vertex in four-component-looking
notation \(\bar\nu_LH\nu_R\) but adds rather than dualizes the row
character.  Without the explicit all-left-handed rewrite, an ordinary
four-component reading suggests a charge difference and the \(B_2\)
application is not justified.

Under this typing hypothesis:

- perfect \(M_R\) and perfect \(m_D\) construct \(U_{1,2}\) and force
  \(K=mK_{\rm reg}\);
- actual rank three, or one primitive cyclic family orbit, gives \(m=1\);
- at rank three, perfect \(M_R\) plus merely nonzero \(m_D\) already gives
  \(K=K_{\rm reg}\).

This provides a physical interpretation of the abstract translation:
it is the composition of the Majorana and Dirac deck-reflections.
When the family coefficient factors through every component of the
complete atom, the full-module translation is

\[
 1_{V_{16}}\otimes U_{1,2}.
\]

Without that atom-purity/common-\(K\) statement, a translation proved only
on the neutrino subspace does not preserve the complete vertical Clifford
module.

---

## 5. What the present constructions prove

The current results supply the correct operator *types*, but not all the
hypotheses of Section 4.

### Majorana side

The common \(\nu_R\)-closure theorem proves that the same rank-one
\(\Delta\) support gives

\[
 M_R=(k^R)^*w^2
\]

when \(k^R,w\ne0\).  It does not:

1. force \(w\ne0\) in the unmodified transferred potential;
2. determine a three-dimensional generation coefficient;
3. prove that the generation-space Majorana matrix is nondegenerate.

Thus a perfect \(B_1\) is a new, sharply stated generation-operator target,
not a consequence of the rank-one gauge-support theorem.
At rank three, perfection of the displayed Majorana texture requires both
independent coefficients \(M_{\tau\mu}\) and \(M_{ee}\) to be nonzero.

### Dirac side

The metric--Higgs construction gives an explicit gauge-equivariant,
real-graded operator map and places the spectator matrix \(Y_\nu\) in the
correct finite-Dirac block.  It does not fix \(Y_\nu\), its rank, or its
deck covariance.  Even the weaker proposition therefore needs an
independent proof that the physical charge-two neutrino map is nonzero.

### Rank or primitivity

The stable auxiliary-to-physical map supplies one protected net-chiral
\(V_{16}\) atom for each auxiliary index unit that is physically selected.
It does not by itself choose a number of character sectors or exclude
several identical cyclic orbits.  The two-perfect-form theorem gives
equality of multiplicities; obtaining exactly one orbit still requires
one of:

1. a physical rank-three statement;
2. cyclicity/primitivity of the coefficient under \(U_{s,t}\);
3. an independent one-orbit normalization in the realization map.

This is the residual multiplicity question after the translation itself
has been constructed.

---

## 6. Why the SC336 eta/texture argument is not a proof

The later spectral papers claim that APS integrality first leaves only
three rank-three assignments and that the committed Majorana texture then
selects the regular one.  Neither step can derive the regular branch.

### 6.1 The eta-only defect holds the wrong bulk term fixed

For the three actual auxiliary sector operators,

\[
 \eta_0=\frac{167}{144},
 \qquad
 \eta_1=\eta_2=-\frac{25}{144},
\]

and

\[
 1=B_a-\frac{\eta_a}{2}.
\]

Therefore

\[
 B_0=\frac{455}{288},
 \qquad
 B_1=B_2=\frac{263}{288},
\]

so

\[
 B_0-B_1
 =
 \frac23
 =
 \frac{\eta_0-\eta_1}{2}.
\]

For every rank-three multiplicity vector \(n\),

\[
 \sum_a n_a
 \left(B_a-\frac{\eta_a}{2}\right)
 =
 \sum_an_a
 =3.
\]

All ten assignments are integral when their actual bulk operators are
used.  The claimed fractional obstruction changes the boundary eta term
while retaining a different sector's bulk term.  That is not the APS index
of the direct sum under discussion.

This agrees with the monolith's explicit proposition that the fractional
terms cancel within each primitive sector and no cross-sector
cancellation is compulsory.

### 6.2 The texture criterion assumes the result

The monolith introduces its \(M_R\) texture with the hypothesis

\[
 \text{``Assume \(A_{\rm reg}/G_{\rm ind}\)''}.
\]

It also warns that later regular-branch flavour calculations cannot be
used in reverse to prove \(A_{\rm reg}\).  Consequently that texture cannot
serve as a premise deriving the regular family.  The finite-geometry paper
is even explicit that its scope imports “one per deck character,” which is
the desired conclusion.

The charged-pairing theorem above avoids this circularity only if the
pairings are first constructed on an *a priori* arbitrary physical
coefficient \(K\), and their perfection/nonvanishing is proved without
assuming \(K=K_{\rm reg}\).

### 6.3 The two spectral-algebra drafts use a different convention

The separate spectral-algebra papers describe a charge-balanced \(M_R\)
and assign the same charge-balanced support to the singlet-Higgs Dirac
term.  Their statement has two possible readings.  If the displayed labels
are total fermion degrees \(c=r+a\), then charge balance must first be
translated by the affine fixed-Wilson shift and does **not** mean
\(s_M=s_D=0\) on the external coefficient.  If the displayed labels are
the unshifted external family degrees \(a\), then both forms really do have
\(s_M=s_D=0\); two equal-charge forms do not generate a translation.

A standalone paper must therefore define the label being used and rederive
both external operator charges from the fixed Wilson characters and scalar
dressings.  The monolith's \(s_M=1,s_D=2\) display is the globally inverted
\(d=2,t_\Phi=0\) convention.  It cannot be combined with a literal
unshifted \(s_M=s_D=0\) reading of the separate drafts.

---

## 7. Other nonselectors

The following established structures do not replace the two charged
operator hypotheses:

- physical CPT sends \(K\) to a separate antiparticle coefficient
  \(\overline K\) and imposes no equality among the particle
  multiplicities;
- inversion has orbits \(\{0\}\) and \(\{1,2\}\), so it cannot equate all
  three sectors;
- Pati--Salam anomalies cancel generation by generation;
- a linear additive spectral action at fixed rank either leaves all
  assignments degenerate or favours a vertex \(3\chi_a\), not uniquely the
  regular interior point;
- an equivariant family-index ledger makes all three sector objects
  available but does not choose their external direct sum;
- faithfulness of the group action permits one primitive character,
  whereas faithfulness over \(C^*(\mathbb Z _3)\cong\mathbb C^3\) forces
  full support only after that algebra is adopted as physical data.

The clean alternative remains a physical-cover/Haar--GNS pushforward
principle.  That principle gives the regular module directly, but it is a
kinematic axiom unless the physical cover field is independently derived.

---

## 8. Exact remaining target

In convention-independent form, the round-four target was:

\[
\boxed{
\begin{gathered}
\text{construct the dressed-\(\Delta\) Majorana operator as a perfect}\\
\text{charge-\(s_M=2d\) form on the physical family coefficient,}\\
\text{and prove that the metric--Higgs neutrino operator is a nonzero}\\
\text{charge-\(s_D=d-t_\Phi\) form on the same coefficient,}\\
\text{with \(s_M\ne s_D\).}
\end{gathered}}
\]

With physical rank three, this already proves
\(K_{\rm phys}=K_{\rm reg}\).  With both forms perfect, it constructs the
missing translation at arbitrary rank and leaves only the one-orbit
normalization.  Round five proves the charge dictionary but gives exact
countermodels to unconditional Majorana perfection and Dirac
nonvanishing; see `interface_work/proof_round5/FOUR_OBLIGATIONS_SYNTHESIS.md`.

---

## 9. Source anchors

- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 6562--6590:
  the external three-sector index ledger and its explicit nonphysical
  scope without \(A_{\rm reg}\).
- Same source, lines 6622--6645: the APS character family is not compulsory
  from the existing symmetries.
- Same source, lines 26348--26359: regular-branch flavour results cannot be
  used in reverse to derive the regular branch.
- Same source, lines 29641--29661 and 29676--29699: conditional
  right-neutrino charges and charge-one Majorana texture.
- Same source, lines 29729--29750: the displayed charge-two Dirac texture.
- `interface_work/joint_nuR_closure.md`, lines 1153--1200: rank-one
  Majorana activation and explicit absence of generation selection.
- `interface_work/proof_round2/higgs_operator_normalization.md`, lines
  283--341, 392--450 and 809--840: explicit Higgs operator, spectator
  Yukawa matrices, and normalization scope.
- `interface_work/proof_round3/family_selection_endpoint.md`, Sections
  2--6: countermodels, CPT distinction and the earlier abstract
  translation target.
- `spectral_algebra_paper/y14_spectral_algebra.tex`, lines 1612--1650, and
  `spectral_algebra_paper/y14_finite_geometry_extraction.tex`, lines
  981--1009: the SC336 eta/texture claim audited in Section 6.
- Same spectral sources, respectively lines 1450--1460 and 1729--1735:
  the charge-balanced convention in which the two displayed textures do
  not furnish distinct reflections.
