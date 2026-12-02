# Dressed-\(\Delta\) Majorana map: exact rank theorem and perfection no-go

## Verdict

The dressed-\(\Delta\) construction does **not** prove generation-space
perfection.  What it proves is the sharper factorization

\[
\boxed{\beta_\Delta=w^2\beta_{k^R}.}
\]

Here \(w\) belongs to the selected nonzero finite-action branch of the
inverse-character line equation and

\[
\beta_{k^R}:K\longrightarrow K^\vee\otimes\chi_s
\]

is the generation-space Majorana coefficient supplied to the construction.
The notation \(\beta_{k^R}\) includes the source convention's complex
conjugation \((k^R)^*\); complex conjugation does not affect any rank or
nondegeneracy statement below.
Consequently

\[
\ker\beta_\Delta=\ker\beta_{k^R},\qquad
\operatorname{rank}\beta_\Delta=\operatorname{rank}\beta_{k^R},
\qquad
\det\beta_\Delta=w^{2\,\operatorname{rk}K}\det\beta_{k^R}.
\]

The dressing is everywhere invertible when \(w\ne0\), so it preserves rank;
it cannot turn a singular seed matrix into a perfect form.  The desired
theorem closes only after adding the hypothesis that \(k^R\) is everywhere
nondegenerate.

This is an exact no-go, not merely an absence of a proof.

---

## 1. Character decomposition

Fix a generator \(\chi=\chi_1\), let \(s=s_M\in\mathbb Z_3\) be the
external Majorana charge, and write

\[
K=\bigoplus_{a\in\mathbb Z_3}F_a\otimes\chi_a .
\]

After the fixed neutrino Wilson line is stripped, the relevant symmetric
coefficient is a charge-\(s\) bilinear

\[
B_{k^R}:K\otimes K\longrightarrow\chi_s ,
\]

or equivalently its adjoint

\[
\beta_{k^R}:K\longrightarrow K^\vee\otimes\chi_s .
\]

Equivariance imposes only the support condition

\[
B_{k^R}(F_a,F_b)\ne0
\quad\Longrightarrow\quad
a+b=s\pmod3.
\]

Let \(f=2s\) be the unique fixed point of the reflection
\(a\mapsto s-a\), and let \(p,q\) be the other two labels, ordered so that
\(p+q=s\).  In the ordered decomposition \((F_p,F_q,F_f)\), every
symmetric charge-\(s\) form has the block shape

\[
\beta_{k^R}=
\begin{pmatrix}
0&A&0\\
A^t&0&0\\
0&0&C
\end{pmatrix},
\]

where

\[
A:F_p\longrightarrow F_q^\vee,\qquad
C:F_f\longrightarrow F_f^\vee,\qquad C^t=C.
\]

It is perfect exactly when \(A\) and \(C\) are bundle isomorphisms.  In
particular, global perfection requires

\[
F_q\simeq F_p^\vee
\]

and a nowhere-degenerate complex symmetric form on \(F_f\).  These
conclusions do not follow from the character support rule.

In the source orientation the bare \(\Delta\) degree is \(d=1\), so the
all-left external Majorana charge is \(s=2\).  Then
\((p,q,f)=(0,2,1)\).  After global generator inversion, \(d=2\) and
\(s=1\), giving \((p,q,f)=(0,1,2)\).  The two displayed textures are the
same theorem with labels \(1\leftrightarrow2\).

---

## 2. The dressed solution

In the source orientation, the inverse-character construction extends
\(\ell_2\otimes E_\Delta\) over the physical Wilson region.  On the
selected nonzero boundary-condition branch it solves the finite-action
field equation by the covariantly constant dressed section

\[
\widehat\Delta=w\,\operatorname{id}_{L_2},
\qquad |w|>0.
\]

The induced Majorana term contains two insertions of this section.  On the
generation coefficient it is therefore

\[
B_\Delta=w^2B_{k^R},
\qquad
\beta_\Delta=w^2\beta_{k^R}.
\]

Multiplication by the nowhere-zero scalar \(w^2\) is an automorphism of the
target line.  Thus

\[
\ker\beta_\Delta=\ker\beta_{k^R}
\]

fibrewise, and the two maps have the same rank at every point.  Taking the
top exterior power gives

\[
\det\beta_\Delta
=w^{2r}\det\beta_{k^R},
\qquad r=\operatorname{rk}_{\mathbb C}K.
\]

Hence

\[
\boxed{
\beta_\Delta\text{ is perfect}
\iff
w\ne0\text{ and }\beta_{k^R}\text{ is perfect}.}
\]

The constructed nonzero branch supplies the first condition once its
nonzero boundary datum is selected.  The unmodified transferred potential
also admits the zero branch and does not dynamically force \(w\ne0\).
Neither the field equation nor the boundary dressing proves the second
condition.

---

## 3. Two decisive countermodels

### 3.1 Character multiplicities can forbid perfection

Choose the nonfixed pair \(p,q\) above and take

\[
K=2\chi_p\oplus\chi_q.
\]

Let \(e_1,e_2\) span the two \(\chi_p\) copies and let \(u\) span
\(\chi_q\).  The symmetric charge-\(s\) form

\[
B(e_1,u)=B(u,e_1)=1
\]

with all other entries zero is nonzero and obeys the exact deck selection
rule.  It is compatible with \(w\ne0\) and \(k^R\ne0\), but has rank two.
Indeed every charge-\(s\) form on this \(K\) has rank at most two because a
perfect form would require

\[
\dim F_p=\dim F_q.
\]

Thus nonzero dressing and a nonzero allowed Majorana coefficient do not
imply perfection.

### 3.2 Even the regular triple can have a singular allowed form

For

\[
K_{\rm reg}=\chi_0\oplus\chi_1\oplus\chi_2,
\]

the matrix, written in the ordered basis \((p,q,f)\),

\[
\beta_{k^R}=
\begin{pmatrix}
0&1&0\\
1&0&0\\
0&0&0
\end{pmatrix}
\]

is a nonzero symmetric charge-\(s\) map, but it is singular.  Dressing gives
the same matrix multiplied by \(w^2\), so it remains singular.

Writing the general regular charge-\(s\) texture in the same ordered basis
as

\[
M_R=w^2
\begin{pmatrix}
0&M_{\rm cross}&0\\
M_{\rm cross}&0&0\\
0&0&M_{\rm fixed}
\end{pmatrix},
\]

one obtains

\[
\det M_R=-w^6M_{\rm cross}^{\,2}M_{\rm fixed}.
\]

Perfection therefore requires both independent allowed coefficients to be
nonzero.  In the inverted \(s=1\) monolith orientation these are the
displayed \(M_{\tau\mu}\) and \(M_{ee}\).  The support rule proves neither
inequality.

---

## 4. Why \(\Delta\) alone cannot canonically create the seed form

There is a categorical obstruction to replacing \(k^R\) by a canonical
construction from \(\Delta\) and the character decomposition alone.

Consider \(K=\chi_f\), where \(2f=s\).  A charge-\(s\) symmetric bilinear is
allowed on this fixed sector.  Suppose a natural construction assigned such a form
\(B_K\) without any additional generation datum.  Every
\(\mathbb Z_3\)-equivariant automorphism of \(K\) is multiplication by
\(\lambda\in\mathbb C^\times\).  Naturality would require

\[
B_K(\lambda v,\lambda u)=B_K(v,u)
\]

for all \(\lambda\), hence

\[
\lambda^2B_K=B_K
\]

for all \(\lambda\).  Therefore \(B_K=0\).  In particular, no functorial
construction from the bare one-dimensional character sector can select a
nonzero, let alone perfect, bilinear without extra coefficient data.

---

## 5. Charge bookkeeping

Let \(d\) be the degree of the bare \(\Delta\) support.  Charge conjugation
puts the all-left \(N^c\) line in degree

\[
r=-d.
\]

The inverse-character dressed quadratic scalar is total-neutral.  Hence

\[
(r+q_i)+(r+q_j)=0
\quad\Longleftrightarrow\quad
q_i+q_j=-2r=2d.
\]

Therefore

\[
\boxed{s_M=2d.}
\]

The source convention has \(d=1\), inverse line \(\ell_2\), and
\(s_M=2\).  A global generator inversion exchanges labels \(1\) and \(2\),
giving the monolith-oriented convention \(d=2\), inverse line \(\ell_1\),
and \(s_M=1\).  These conventions are equivalent only if every fixed
Wilson, family and coefficient-line label is inverted together.

---

## 6. Minimal closing hypothesis and the strongest current candidate

The minimal sufficient input is

\[
\boxed{
k^R\in
\Gamma\!\left(\operatorname{Sym}^2K^\vee\otimes\chi_s\right)
\text{ is nowhere nondegenerate},
\qquad w\ne0.}
\]

This is weaker and more precise than postulating a particular Majorana
matrix.

Once \(K_{\rm reg}\) has independently been realized, the charged Green
kernel computed in the family ledger supplies the numerical candidate

\[
G_s=
\begin{pmatrix}
0&O&0\\
O&0&0\\
0&0&D
\end{pmatrix},
\qquad
(D,O)=\left(\frac{167}{288},-\frac{25}{288}\right).
\]

Its determinant is

\[
\det G_s=-DO^2\ne0.
\]

Here the matrix is written in the ordered basis \((p,q,f)\); in the source
\(s=2\) convention it is obtained by the corresponding
\(1\leftrightarrow2\) relabelling of the displayed ledger matrix.  This
proves that the ledger admits a perfect charge-\(s\) form.  It does not
prove that the local finite operator equals it.  The missing microscopic
bridge is a theorem of the form

\[
M_\Delta=c\,w^2G_s,\qquad c\ne0,
\]

because the present construction classifies \(G_s\) as a propagator while
the Majorana term requires a local zero-order vertex.

---

## 7. Compatibility with the auxiliary lift

The root-minimizing auxiliary lifts do not support one common
everywhere-perfect \(L_2^2\)-valued Hom map.  Since
\(L_2|_M=\ell_2\), its square has boundary degree \(1\).  This is directly
the physical Majorana target only in the inverted \(s=1\) convention (or
after an explicitly supplied dual-line identification).  In the source
\(d=1,s=2\) convention it is a separate auxiliary warning, not by itself a
no-go for the physical charge-two map.

For that auxiliary \(L_2^2\) problem, the equal-norm conditions in the
negative-definite \(E_8(-1)\) lattice force

\[
u_0=u_1=u_2,
\]

contradicting their distinct discriminant classes.  Therefore it cannot be
silently identified with the physical Majorana coefficient.  One must
either attach the coefficient after physical pushforward, change the bulk
lifts, or first construct the required convention/line-bundle
identification.

---

## 8. Source anchors

- `interface_work/proof_round3/delta_cocharacter_lift.md`, lines
  286--319 and 442--462.
- `interface_work/joint_nuR_closure.md`, lines 849--896 and 1153--1200.
- `CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md`, lines 54--68,
  230--249 and 337--354.
- `interface_work/proof_round3/family_selection_endpoint.md`, lines
  414--482.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines
  29641--29699, 30104--30121 and 31272--31297.
