# Wilson-compatible Pati--Salam lift of the dressed \(\Delta\) line

## Verdict

The previously missing bundle factorization can be constructed from the
already selected bulk inverse-character line.  No extension of the
\(\mathbb Z _3\) cover is required.

Let \(L_2\to W\) be a Hermitian line with connection \(A_2\) whose boundary
holonomy is \(\chi _2\).  There is an explicit colour-preserving cocharacter
of the Pati--Salam Wilson centralizer for which:

\[
 \lambda(\omega^2)=W_\Delta,\qquad
 \eta_\Delta\circ\lambda(z)=z^{-1}.
\]

Extending the unit-frame bundle of \(L_2\) through this cocharacter produces
a bulk Pati--Salam bundle \(P_{\rm PS}^W\), and its
\((\mathbf4,\mathbf1,\mathbf2)\) bundle contains the canonical decomposable
line \(L_2^*\).  The induced connection on that line is \(A_2^*\).
Consequently

\[
 L_2\otimes L_2^*\cong\operatorname{End}(L_2)
\]

has its canonical parallel identity section.  This discharges the earlier
existence obligations \(E_{\rm PS}\) and \(E_{\rm diff}\).

It does not make the construction unique, derive the positive scalar
potential from the unmodified spectral action, or prove that the same
nontrivial Pati--Salam bundle can be inserted into the old spectator
\(V_{16}\) index without changing it.

---

## 1. Input fixed by the preceding proof round

Write

\[
 \widetilde G_{\rm PS}
  =SU(4)\times SU(2)_L\times SU(2)_R
\]

and let

\[
 G_{\rm PS}^{\rm f}
 =\widetilde G_{\rm PS}/
   \langle(-\mathbf1_4,-\mathbf1_2,-\mathbf1_2)\rangle
\]

be the faithful local-field quotient.

The Wilson representative selected by the common-support calculation is

\[
 W_\Delta
 =
 \left(
 \operatorname{diag}(\omega,\omega,\omega,1),
 \mathbf1_2,
 \operatorname{diag}(\omega,\omega^2)
 \right),
 \qquad \omega^3=1.
\]

On

\[
 V_\Delta=V_4\otimes V_R
 \cong(\mathbf4,\mathbf1,\mathbf2)
\]

choose

\[
 \Delta_0=w\,e_\ell\otimes e_{R,+},
\]

where \(e_\ell=e_4\) is the leptonic \(SU(4)\) direction and
\(e_{R,+}\) is the first right-handed direction.  Then

\[
 W_\Delta\Delta_0=\omega\Delta_0.
\]

On the selected root-lift branch, the line-extension theorem supplies a
Hermitian line

\[
 (L_2,A_2)\longrightarrow W,\qquad
 (L_2,A_2)|_M\cong(\ell_2,A_{\chi_2}),
\]

with

\[
 \operatorname{Hol}_{\ell_2}=\chi_2,\qquad
 \chi_2(\text{generator})=\omega^2.
\]

The lift is not canonical, but its existence is already established on the
selected branch.

---

## 2. The phase-character splitting

Define

\[
 \lambda:U(1)\longrightarrow\widetilde G_{\rm PS}
\]

by

\[
 \boxed{
 \lambda(z)=
 \left(
 \operatorname{diag}(z^{-1},z^{-1},z^{-1},z^3),
 \mathbf1_2,
 \operatorname{diag}(z^{-4},z^4)
 \right).}
\]

Both displayed matrices have determinant one, so this is a genuine
cocharacter of the product group.  It lies in the Wilson centralizer and is
central on the colour \(3\)-plane.

At the boundary generator,

\[
 \begin{aligned}
 \lambda(\omega^2)
 &=
 \left(
 \operatorname{diag}(\omega,\omega,\omega,1),
 \mathbf1_2,
 \operatorname{diag}(\omega,\omega^2)
 \right)\\
 &=W_\Delta.
 \end{aligned}
\]

The projective stabilizer phase character is

\[
 \eta_\Delta(A,q,t)=t(\det A)^{-1}.
\]

For the cocharacter above,

\[
 A=z^{-1}\mathbf1_3,\qquad t=z^{-4},
\]

and hence

\[
 \boxed{\eta_\Delta(\lambda(z))=z^{-1}.}
\]

Equivalently, \(\lambda\) splits the phase character with the inverse
orientation appropriate to \(L_2\).  On the chosen vacuum ray the total
weight is

\[
 3+(-4)=-1.
\]

The cocharacter descends to \(G_{\rm PS}^{\rm f}\).  Its projection has no
extra kernel: its \(SU(2)_L\) component is always \(+\mathbf1_2\), whereas
the nontrivial element removed in the faithful quotient has
\(-\mathbf1_2\) in that component.

---

## 3. Explicit associated bundles

The same construction can be written without principal-bundle shorthand.
Set

\[
 \begin{aligned}
 E_4&=(L_2^{-1})^{\oplus3}\oplus L_2^3,\\
 E_L&=\underline{\mathbb C}^{\,2},\\
 E_R&=L_2^{-4}\oplus L_2^4.
 \end{aligned}
\]

Their determinants have canonical trivializations:

\[
 \det E_4=L_2^{-3}\otimes L_2^3\cong\mathbf1,
 \qquad
 \det E_R=L_2^{-4}\otimes L_2^4\cong\mathbf1.
\]

Thus their special-unitary frame bundles define a principal
\(\widetilde G_{\rm PS}\)-bundle.  Quotienting by the diagonal central
\(\mathbb Z _2\) gives \(P_{\rm PS}^W\).

The scalar bundle is

\[
 E_\Delta^W=E_4\otimes E_R.
\]

The leptonic fourth summand of \(E_4\), tensored with the first summand of
\(E_R\), is

\[
 L_2^3\otimes L_2^{-4}=L_2^{-1}=L_2^*.
\]

It therefore gives a canonical embedding

\[
 \boxed{
 j:L_2^*\hookrightarrow E_\Delta^W.}
\]

Every nonzero vector in its image is a scalar multiple of
\(e_\ell\otimes e_{R,+}\), hence is a decomposable rank-one tensor.

On \(M\), the holonomies are

\[
 \begin{aligned}
 E_4|_M &: \operatorname{diag}(\omega,\omega,\omega,1),\\
 E_R|_M &: \operatorname{diag}(\omega,\omega^2).
 \end{aligned}
\]

Therefore the full boundary associated bundle and the embedded ray agree
with the prescribed Wilson data:

\[
 P_{\rm PS}^W|_M\cong P_{\rm PS}^{M,p(W_\Delta)},
\qquad
 j(L_2^*)|_M=\mathbb C\Delta_0.
\]

Here \(W_\Delta\) is the holonomy in the chosen product lift and
\(p(W_\Delta)\) is its image in the faithful quotient.

This proves the missing bundle extension and decomposable embedding.

---

## 4. Connection and the parallel dressed vacuum

Use the direct-sum connections

\[
 A_4=\operatorname{diag}(-A_2,-A_2,-A_2,3A_2),
\]

\[
 A_L=0,\qquad
 A_R=\operatorname{diag}(-4A_2,4A_2).
\]

They are unitary and traceless.  They induce a Pati--Salam connection
\(A_{\rm PS}\) on \(P_{\rm PS}^W\).

On the embedded vacuum line,

\[
 j^*A_{\rm PS}=3A_2-4A_2=-A_2=A_2^*.
\]

Consequently

\[
 \left(L_2\otimes j(L_2^*),
       A_2\otimes1+1\otimes j^*A_{\rm PS}\right)
 \cong
 \left(\operatorname{End}(L_2),d\right).
\]

The evaluation section is therefore global and parallel:

\[
 \boxed{
 \widehat\Delta
 =w\,\operatorname{id}_{L_2}
 \in\Gamma(L_2\otimes E_\Delta^W),
 \qquad D\widehat\Delta=0.}
\]

It has the prescribed boundary value and lies everywhere on the
rank-one, norm-\(w\) orbit.  For the matched positive action

\[
 S_\Delta
 =\int_W\left(
 |D\Delta|^2+
 \lambda_\Delta(r-w^2)^2+
 \kappa_\Delta q
 \right),
\]

it satisfies

\[
 D^*D\widehat\Delta
 +2\lambda_\Delta(r-w^2)\widehat\Delta
 +\kappa_\Delta
   (r\widehat\Delta-\widehat\Delta
    \widehat\Delta^\dagger\widehat\Delta)
 =0
\]

and has zero \(\Delta\)-sector action.

If desired, one may choose \(A_2\) to minimize the Abelian curvature energy
in its fixed topological class and with its fixed boundary connection.  The
induced reducible Pati--Salam connection then satisfies the source-free
Yang--Mills equation because the scalar current vanishes at
\(D\widehat\Delta=0\).  Portal terms and other matched fields must still be
stationary in the \(\Delta\) direction.

---

## 5. Existence is closed; uniqueness is not

The construction proves existence from \(L_2\), but several choices remain:

1. the bulk lift of \(\ell_2\) is only fixed up to the kernel of the boundary
   restriction map;
2. cocharacters differing by suitable stabilizer-valued windings can have
   the same boundary value and vacuum-line weight;
3. the displayed cocharacter is distinguished by preserving the colour
   \(3\)-plane.  If the weights are measured on the dual line
   \(L=L_2^*\), the minimal integer solution is
   \[
    p\equiv1\pmod3,\qquad q\equiv1\pmod3,\qquad -3p+q=1,
   \]
   namely \(p=1,q=4\).  Equivalently, the displayed cocharacter acting on
   \(L_2\) has exponents \((-p,-q)=(-1,-4)\).  No present dynamical theorem
   selects it from all admissible extensions;
4. if an independently predetermined bulk Pati--Salam gauge bundle is part
   of the physical model, an isomorphism with the induced bundle above must
   still be proved.

Thus the old missing datum is no longer an existence hypothesis.  What
remains is selection or identification of one member of a nonempty class.

---

## 6. New compatibility issue with the family index

The same construction cannot silently replace the trivial \(V_{16}\)
spectator in the existing APS family product.

For

\[
 V_{16}=(\mathbf4,\mathbf2,\mathbf1)
 \oplus(\bar{\mathbf4},\mathbf1,\mathbf2),
\]

the \(U(1)\) weights induced by \(\lambda\) are

\[
 \begin{array}{c|c}
 \text{weight}&\text{multiplicity}\\
 \hline
 -1&6\\
 3&2\\
 -3&3\\
 5&3\\
 -7&1\\
 1&1
 \end{array}
\]

and therefore

\[
 \sum q_i=0,\qquad
 \sum q_i^2=176.
\]

Writing \(x=c_1(L_2)\),

\[
 \boxed{
 \operatorname{ch}(E_{16})
 =16+88x^2
 \quad\text{through degree four}.}
\]

On a closed K3 completion, the complex positive-chiral particle block, with
the spin\(^{c}\) structure written as the spin structure twisted by a
coefficient line of Chern class \(u_a\), has index

\[
 \operatorname{ind}D_{u_a,E_{16}}
 =32+8u_a^2+88x^2.
\]

In the coefficient-line/root convention used here,
\(u_a^2=x^2=-2\), and this equals

\[
 -160,
\]

not the spectator value \(16\).  The number \(-160\) is the complex
positive-chiral particle-block index, not the index of the CPT-balanced
selfadjoint completion; the latter has net index zero, and adjoining the
conjugate block does not restore the spectator value \(16\).  If \(L_2\)
instead denotes the spin\(^{c}\) determinant line, then \(x^2=-8\) on this
root branch and the numerical value changes, but the spectator equality
still fails.  On \(W\), the precise relative answer also contains the changed
boundary eta invariant, so it must be recomputed rather than imported from
the closed formula.

Accordingly, one must choose among three logically distinct architectures:

1. keep \(V_{16}\) as an external spectator in the auxiliary APS index and
   use the induced Pati--Salam bundle only for the \(\Delta\) lane;
2. couple the induced bundle to the auxiliary fermion operator and recompute
   the full twisted APS index;
3. add compensating Pati--Salam topology so that the relevant \(V_{16}\)
   K-class and boundary eta correction become spectator-equivalent, and
   prove that equivalence.

The first closes the original \(\Delta\) existence problem.  The second and
third are new joint-compatibility programmes.

---

## 7. Theorem

### Theorem (cocharacter-induced physical \(\Delta\) realization)

Assume the selected inverse-character line
\((L_2,A_2)\to W\) exists and restricts to \((\ell_2,A_{\chi_2})\).
Then the colour-preserving cocharacter \(\lambda\) above constructs:

\[
 (P_{\rm PS}^W,A_{\rm PS}),\qquad
 E_\Delta^W,\qquad
 j:L_2^*\hookrightarrow E_\Delta^W
\]

such that:

1. the boundary holonomy is \(W_\Delta\) in the chosen product lift,
   equivalently \(p(W_\Delta)\) in \(G_{\rm PS}^{\rm f}\);
2. \(j(L_2^*)\) is the prescribed decomposable Wilson ray;
3. \(j^*A_{\rm PS}=A_2^*\);
4. \(L_2\otimes j(L_2^*)\) is canonically parallel-trivial;
5. \(w\,\operatorname{id}_{L_2}\) is a smooth finite-action solution and
   zero-action minimum of the positive matched \(\Delta\) sector.

Therefore the bulk factorization and dual-connection conditions are
consequences of the already-established line extension, not independent
existence assumptions.  Coupling the same nontrivial bundle to the auxiliary
\(V_{16}\) family operator, however, changes its Chern character and requires
a new APS-index theorem.

\(\square\)

---

## 8. Local source anchors

- `interface_work/proof_round2/inverse_character_extension_field.md`,
  Sections 2.2--2.4 and 6--7: existence of \(L_2\), old factorization datum,
  and the dual-connection criterion.
- `interface_work/joint_nuR_closure.md`, Sections 1.4, 2.1--2.2 and 4:
  \(W_\Delta\), the projective phase character and the common rank-one
  support.
- `sm_from_lorentzian_metrics_standalone_clean.tex`, lines 3692--3715 and
  6562--6620: boundary line conventions and selected root lifts.
- `interface_work/family_boundary_bulk_map.md`, lines 108--124 and 581--605:
  coefficient/determinant convention and the old untwisted spectator
  product.
