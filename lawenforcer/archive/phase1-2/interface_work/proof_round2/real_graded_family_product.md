# Real graded relative APS product with \(V_{16}\)

## Verdict

There are two different products in play, and separating them resolves the
apparent ambiguity.

1. The **complex family-counting product**
   \[
     \mathcal D_{\rm fam}^+
       =\bigoplus_{a\in\mathbb Z_3}
          \left(D^+_{W,a}\widehat\otimes 1_{V_{16}}\right)
   \]
   is a well-defined relative APS operator once the three selected
   spin\(^{c}\) problems and the external \(V_{16}\) coefficient are adopted.
   Its equivariant index is
   \[
     [V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
   \]

2. This three-block operator is **not itself a real cycle**.  A chiral
   Pati--Salam \(V_{16}\) is not CPT-complete, and spin\(^{c}\) charge
   conjugation sends \(\mathfrak s_a\) to
   \(\overline{\mathfrak s_a}\), whose determinant class is \(-c_a\).
   In particular, the selected neutral closed-K3 lift
   \(\widetilde c_0=2u_0\) restricts to a non-torsion class
   \(c_0^W\) on \(W\).  Hence
   \(\mathfrak s_0\not\cong\overline{\mathfrak s_0}\).  There is no local,
   Clifford- and Pati--Salam-compatible charge-conjugation real structure on
   exactly the three selected blocks which fixes the sole neutral block.

3. The **minimal real graded product** is obtained by adjoining the CPT
   conjugate of the whole particle product:
   \[
   \begin{split}
     \mathcal H_{\rm rel}^{\mathbb R}
       =\bigoplus_a\Big[
          L^2(W,S_{\mathfrak s_a})\otimes V_{16}
          \ \oplus\
          L^2(W,S_{\overline{\mathfrak s_a}})
             \otimes\overline{V}_{16}\Big].
   \end{split}
   \]
   It has an explicit self-adjoint APS operator, grading and antiunitary
   real structure.  The added half is the CPT half, not three additional
   particle generations.

Thus the requested product can be written exactly, but the phrase “real
product with \(V_{16}\)” must mean the CPT completion
\(V_{16}\oplus\overline V_{16}\), or equivalently the full \(32\)-state
finite module.  A local Clifford- and Pati--Salam-compatible
charge-conjugation real structure on bare \(V_{16}\) and the undoubled
three-root family is disproved.

---

## 1. Input data and domains

For \(a\in\mathbb Z_3\), fix the audited product-type spin\(^{c}\) datum

\[
  \sigma_a=(\mathfrak s_a,S_a^\pm,A_a,g_W)
\]

on the Wilson complement \(W\), with invertible tangential operator \(B_a\)
and

\[
  \operatorname{ind}D^+_{W,a,\rm APS}=1.
\]

Put

\[
  A_a:=D^+_{W,a,\rm APS}:
  \operatorname{Dom}A_a\subset L^2(W,S_a^+)
       \longrightarrow L^2(W,S_a^-),
\]

where

\[
  \operatorname{Dom}A_a
   =\{\psi\in H^1(W,S_a^+):
        P_{\geq0}(B_a)\,r\psi=0\}.
\]

Define the negative-chirality operator by the adjoint domain,

\[
  A_a^*:=
  D^-_{W,a,\rm APS^\perp}.
\]

After the usual collar identification by Clifford multiplication with the
normal, this is the complementary spectral boundary condition.  Defining it
as \(\operatorname{Dom}(A_a^*)\) avoids a convention-dependent reversal of
the signs of \(B_a\).

The full APS operator is

\[
  \mathscr D_a=
  \begin{pmatrix}
     0&A_a^*\\
     A_a&0
  \end{pmatrix},
\qquad
  \operatorname{Dom}\mathscr D_a
   =\operatorname{Dom}A_a\oplus\operatorname{Dom}A_a^*.
\]

For every closed densely defined \(A_a\), this matrix is self-adjoint.  In
the present elliptic APS problem it also has compact resolvent.  With

\[
  \gamma_W=
  \begin{pmatrix}1&0\\0&-1\end{pmatrix},
\]

one has

\[
  \mathscr D_a^*=\mathscr D_a,\qquad
  \{\mathscr D_a,\gamma_W\}=0.
\]

Because \(\ker B_a=0\), no boundary-zero-mode Lagrangian or spectral-section
choice enters this fixed operator.

For a literal relative unbounded cycle, take the dense algebra

\[
  \mathcal A_W^{\rm rel}=C_c^\infty(W^\circ).
\]

It preserves every APS domain, has bounded commutator with
\(\mathscr D_a\), and avoids pretending that an arbitrary boundary function
commutes with the APS projector.  A larger APS-compatible algebra can be
used, but is not needed for the product.

---

## 2. The complex \(V_{16}\)-valued product

Let

\[
 V_{16}\cong(4,2,1)\oplus(\bar4,1,2)
\]

be the intrinsic chiral Pati--Salam module.  Treat it here as a finite
ungraded coefficient space.  Set

\[
  \mathcal H_{\rm P}
    =\bigoplus_{a=0}^2L^2(W,S_a)\otimes V_{16},
\]

\[
  \mathscr D_{\rm P}
    =\bigoplus_{a=0}^2(\mathscr D_a\otimes1_{V_{16}}),
\qquad
  \Gamma_{\rm APS}
    =\bigoplus_{a=0}^2(\gamma_W\otimes1_{V_{16}}).
\]

The domain is the finite direct sum

\[
  \operatorname{Dom}\mathscr D_{\rm P}
    =\bigoplus_a
       \operatorname{Dom}\mathscr D_a\otimes V_{16}.
\]

It follows immediately that

\[
 \mathscr D_{\rm P}^*=\mathscr D_{\rm P},\qquad
 \{\mathscr D_{\rm P},\Gamma_{\rm APS}\}=0.
\]

Pati--Salam acts on \(V_{16}\) only, so

\[
 [\mathscr D_{\rm P},1\otimes\rho_{16}(g)]=0.
\]

Let the external coefficient algebra

\[
 B_{\rm gen}=C^*(\mathbb Z_3)\cong\mathbb C^3
\]

act by its central projector \(e_a\) on the \(a\)-th summand.  It is kept
outside the local observable algebra.  Consequently this construction adds
no local family gauge field and no family scalar.

The positive chiral half is exactly

\[
 \mathcal D_{\rm fam}^+
   =\bigoplus_a(A_a\otimes1_{V_{16}}),
\]

and finite-dimensional tensor exactness gives, without a cokernel
assumption,

\[
 \ker(A_a\otimes1_{V_{16}})
    =\ker A_a\otimes V_{16}.
\]

Index multiplicativity gives

\[
 \operatorname{Ind}_{PS\times\mathbb Z_3}\mathcal D_{\rm fam}^+
   =[V_{16}]\otimes
       \sum_{a=0}^2\operatorname{ind}(A_a)\chi_a
   =[V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
\]

This proves the operator-level projection formula.  It does not select the
external direct sum as physical; that remains the already named
\(P_{\rm cov}/G_{\rm prod}\) premise.

The full self-adjoint kernel is

\[
 \ker\mathscr D_{\rm P}
  =
  \bigoplus_a
   \left[
     (\ker A_a\otimes V_{16})
     \oplus
     (\ker A_a^*\otimes V_{16})
   \right].
\]

Thus \(\operatorname{coker}A_a=\ker A_a^*\) is precisely the possible
opposite-APS-chirality surplus.  It is irrelevant to existence of a
positive-APS-chirality state but essential to exact multiplicity in that
auxiliary grading.  It becomes a physical vectorlike partner only after the
separate APS-to-spacetime grading identification.

---

## 3. Why the undoubled three-block product is not real

### 3.1 Spin\(^{c}\) conjugation

Four-dimensional charge conjugation gives antiunitary bundle maps

\[
 C_a:S^\pm_{\mathfrak s_a}
      \longrightarrow S^\pm_{\overline{\mathfrak s_a}}
\]

which preserve chirality and intertwine the conjugate connections:

\[
 C_aD_{\mathfrak s_a,A_a}
   =D_{\overline{\mathfrak s_a},\overline A_a}C_a.
\]

The determinant line changes by

\[
  \det(\overline{\mathfrak s_a})
     =\det(\mathfrak s_a)^{-1},\qquad
  c_1(\det\overline{\mathfrak s_a})=-c_a.
\]

On the boundary this sends

\[
  \chi_a\longmapsto\chi_{-a},
\]

so it exchanges the charged characters \(1\leftrightarrow2\) and fixes the
neutral character.

### 3.2 Neutral-block obstruction

Suppose a local, Clifford- and Pati--Salam-compatible antiunitary
charge-conjugation real structure existed on exactly the three selected bulk
blocks and implemented boundary character inversion.  It would have to map
the unique neutral block to itself.  Hence

\[
  \mathfrak s_0\cong\overline{\mathfrak s_0}.
\]

Taking determinant lines would imply

\[
  L_0^W\cong (L_0^W)^{-1}
  \quad\Longrightarrow\quad
  2c_0^W=0\quad\text{in }H^2(W;\mathbb Z).
\]

The selected neutral representative in
`thm:regular-z3-k3` is

\[
  \widetilde c_0=2u_0\in H^2(X;\mathbb Z),
\]

where \(X=W\cup_M P\), \(u_0\) is a colour-\(A_2\) root and
\(u_0^2=-2\).  Thus

\[
  \widetilde c_0^{\,2}=-8,
\]

so \(\widetilde c_0\) is nonzero in \(H^2(X;\mathbb R)\).  Now \(M\) is a
rational homology sphere, hence \(H^1(M;\mathbb R)=H^2(M;\mathbb R)=0\).
The Mayer--Vietoris sequence therefore gives

\[
 H^2(X;\mathbb R)
   \xrightarrow{\;\cong\;}
 H^2(W;\mathbb R)\oplus H^2(P;\mathbb R).
\]

The neutral cap is the spin block, so
\(\widetilde c_0|_P=0\).  Consequently

\[
 \widetilde c_0\longmapsto(c_0^W,0)
\]

under this isomorphism.  Since \(\widetilde c_0\ne0\), the restriction
\(c_0^W\) is nonzero over \(\mathbb R\), and therefore is non-torsion over
\(\mathbb Z\).  This contradicts \(2c_0^W=0\).

Therefore:

\[
\boxed{\text{the selected three-root APS family admits no undoubled local
Clifford/PS-compatible charge-conjugation real structure}.}
\]

Even if the charged representatives are chosen as
\(c_2=-c_1\) with conjugate connections, the sole neutral root remains an
obstruction.  Boundary reality alone is weaker: it sees only
\(\chi_0=\overline{\chi_0}\), not the nontrivial neutral bulk extension.

There is a second, independent obstruction: \(V_{16}\) is a complex chiral
Pati--Salam representation.  Its conjugate is

\[
 \overline V_{16}
   \cong(\bar4,2,1)\oplus(4,1,2),
\]

not \(V_{16}\) as a Pati--Salam module.  The real finite structure therefore
acts on \(V_{16}\oplus\overline V_{16}\), not on bare \(V_{16}\).

---

## 4. Minimal CPT-completed real product

First define the coefficient-free geometric particle/CPT double

\[
 \mathcal H_{\rm geom}^{\mathbb R}
  =\mathcal H_{\rm P}^{\rm geom}
     \oplus\overline{\mathcal H}_{\rm P}^{\rm geom},
\qquad
 \mathcal H_{\rm P}^{\rm geom}
  =\bigoplus_aL^2(W,S_{\mathfrak s_a}),
\qquad
 \overline{\mathcal H}_{\rm P}^{\rm geom}
  =\bigoplus_aL^2(W,S_{\overline{\mathfrak s_a}}).
\]

Let

\[
 \mathcal H_F^{(1)}=V_{16}\oplus\overline V_{16},
\]

with particle/CPT projections \(q,\bar q\), and let \(p,\bar p\) denote the
two geometric projections.  The physical carrier is the balanced
restriction

\[
\begin{aligned}
 \mathcal H_{\rm rel}^{\mathbb R}
 &=P_{\rm bal}
    \bigl(\mathcal H_{\rm geom}^{\mathbb R}
          \otimes\mathcal H_F^{(1)}\bigr),\\
 P_{\rm bal}&=p\otimes q+\bar p\otimes\bar q,\\
 \mathcal H_{\rm rel}^{\mathbb R}
 &=
 \bigoplus_a\left[
 L^2(W,S_{\mathfrak s_a})\otimes V_{16}
 \oplus
 L^2(W,S_{\overline{\mathfrak s_a}})
      \otimes\overline V_{16}\right].
\end{aligned}
\]

Thus the finite carrier occurs exactly once.

On the conjugate half use

\[
 \overline{\mathscr D}_{\rm P}
   =\bigoplus_a
      \left(\mathscr D_{\overline{\mathfrak s_a},
      \overline A_a}\otimes1_{\overline V_{16}}\right),
\]

with the conjugate APS domains.  Since charge conjugation intertwines the
tangential operators, it also intertwines their spectral projectors and
therefore the exact APS domains.

Set

\[
 \mathscr D_{\rm rel}^{\mathbb R}
  =\mathscr D_{\rm P}\oplus\overline{\mathscr D}_{\rm P},
\qquad
 \Gamma_{\rm APS}^{\mathbb R}
  =\Gamma_{\rm APS}\oplus\overline{\Gamma}_{\rm APS}.
\]

Let

\[
 j_{16}:V_{16}\longrightarrow\overline V_{16}
\]

be representation conjugation.  Choose the standard four-dimensional
normalization in which the spinorial conjugations obey

\[
 C_{\bar a}C_a=-1.
\]

Define

\[
 J_{\rm rel}(\psi\otimes v,\ \bar\phi\otimes\bar w)
 =
 \left(
   C_{\bar a}(\bar\phi)\otimes j_{16}^{-1}(\bar w),\
   C_a(\psi)\otimes j_{16}(v)
 \right)
\]

blockwise, with the evident direct-sum interpretation.  Then

\[
 J_{\rm rel}^2=-1,\qquad
 J_{\rm rel}\mathscr D_{\rm rel}^{\mathbb R}
   =\mathscr D_{\rm rel}^{\mathbb R}J_{\rm rel},\qquad
 J_{\rm rel}\Gamma_{\rm APS}^{\mathbb R}
   =\Gamma_{\rm APS}^{\mathbb R}J_{\rm rel}.
\]

These are the KO-dimension-four signs for the relative counting cycle.  On
the coefficient algebra,

\[
 J_{\rm rel}\,\pi(e_a)\,J_{\rm rel}^{-1}
   =\pi(e_{-a}).
\]

This is the desired real family action.  It is globally defined even though
the three selected particle extensions are not closed under conjugation,
because their conjugate extensions have now been included explicitly.

The particle polarization is the first summand
\(\mathcal H_{\rm P}\); its positive-chiral index remains

\[
 [V_{16}]\otimes(\chi_0+\chi_1+\chi_2).
\]

The second summand is its forced CPT conjugate and is not counted as another
set of particle families.

---

## 5. Incorporating the finite KO-six grading

The finite real module recovered in the spectral construction is the
already present coefficient

\[
 \mathcal H_F^{(1)}
   =V_{16}\oplus\overline V_{16},
\]

with

\[
 J_F^2=+1,\qquad
 J_FD_F=D_FJ_F,\qquad
 J_F\gamma_F=-\gamma_FJ_F.
\]

Equipping this existing coefficient with \(D_F,\gamma_F,J_F\) promotes the
KO-four counting cycle to the finite-graded spectral product; it does not
introduce another tensor factor.  If the family coefficient is untwisted in
the bulk, the standard formula before balanced restriction is

\[
 \begin{aligned}
 D_{\rm AC}
   &=\mathscr D_W\otimes1+\gamma_W\otimes D_F,\\
 J_{\rm AC}&=J_W\otimes J_F,\\
 \Gamma_{\rm AC}&=\gamma_W\otimes\gamma_F,
 \end{aligned}
\]

and the signs add as \(4+6=2\pmod8\):

\[
 J_{\rm AC}^2=-1,\qquad
 J_{\rm AC}D_{\rm AC}=D_{\rm AC}J_{\rm AC},\qquad
 J_{\rm AC}\Gamma_{\rm AC}=-\Gamma_{\rm AC}J_{\rm AC}.
\]

For the present nontrivial spin\(^{c}\) family coefficients, the exact
three-particle carrier remains the same balanced subspace

\[
 \mathcal H_{\rm bal}
  =
  (\mathcal H_{\rm P}^{\rm geom}\otimes V_{16})
  \oplus
  (\overline{\mathcal H}_{\rm P}^{\rm geom}
       \otimes\overline V_{16}).
\]

Equivalently, with the projections already introduced in Section 4,

\[
 P_{\rm bal}=p\otimes q+\bar p\otimes\bar q.
\]

The family-counting operator
\(\mathscr D_W\otimes1\), the grading and the real structure commute with
\(P_{\rm bal}\), so their restriction is exact.

The Dirac-Yukawa part of \(D_F\), which preserves the particle and CPT
summands separately, also preserves \(\mathcal H_{\rm bal}\).  A Majorana
block does not: it maps \(V_{16}\) to \(\overline V_{16}\) while leaving the
geometric coefficient unchanged.  To put it on the balanced bundle requires
a simultaneous zero-order bundle map

\[
 T_a:S_{\mathfrak s_a}\longrightarrow
     S_{\overline{\mathfrak s_b}}
\]

in the appropriate character channel.  Equivalently, the Majorana
coefficient must be a section of the relevant Hom line, not a bare constant.
This is precisely where the inverse-character \(\Delta\) extension and its
square enter.  Without such an intertwiner, the honest balanced product has
the Majorana block set to zero; putting a constant Majorana matrix into it is
not globally well-defined.

Finally, the APS grading \(\gamma_W\) and the finite grading \(\gamma_F\)
answer different questions.  The family ledger

\[
 [V_{16}]\otimes(\chi_0+\chi_1+\chi_2)
\]

is the index of \(D_W^+\otimes1_{V_{16}}\) using the auxiliary APS
chirality.  The KO-two spectral product uses
\(\gamma_W\otimes\gamma_F\).  Identifying the former with observed
four-dimensional chirality is an additional physical grading
identification, exactly as recorded in the boundary-to-bulk audit.

---

## 6. Theorem

### Theorem (complex product, reality obstruction, and minimal completion)

For the selected Wilson-complement APS data:

1. the operator
   \[
   \bigoplus_a(D^+_{W,a}\otimes1_{V_{16}})
   \]
   is a closed Fredholm relative operator with equivariant index
   \[
   [V_{16}]\otimes(\chi_0+\chi_1+\chi_2);
   \]
2. its self-adjoint graded completion is
   \[
   \bigoplus_a
   \begin{pmatrix}0&(D^+_{W,a})^*\\D^+_{W,a}&0\end{pmatrix}
     \otimes1_{V_{16}};
   \]
3. no local Clifford- and Pati--Salam-compatible charge-conjugation real
   structure exists on exactly those three selected root-norm blocks with
   bare \(V_{16}\), because the neutral determinant class on \(W\) is
   non-torsion and not self-conjugate, and because \(V_{16}\) is not a real
   Pati--Salam module;
4. adjoining
   \[
   \bigoplus_a
     L^2(S_{\overline{\mathfrak s_a}})
       \otimes\overline V_{16}
   \]
   and taking the balanced restriction gives an explicit KO-four real
   graded relative family cycle, whose particle polarization has the same
   \(\gamma_W\)-graded APS index \(3[V_{16}]\);
5. equipping the already present
   \(V_{16}\oplus\overline V_{16}\) coefficient with its finite KO-six
   Dirac/grading data gives the standard KO-two sign triple without a
   second tensoring, but a globally defined Majorana term on the balanced
   three-family carrier additionally requires the appropriate
   bundle/operator Higgs intertwiner.

\(\square\)

---

## 7. Proof-obligation ledger

| Statement | Status after this proof |
|---|---|
| Closed Fredholm \(D^+_{W,a}\otimes1_{V_{16}}\) | proved from fixed APS data and finite tensor exactness |
| Self-adjoint full APS completion | proved as the operator matrix \(A\oplus A^*\) |
| Pati--Salam equivariance | proved; the geometric operator acts as the identity on \(V_{16}\) |
| Projection/index formula | proved |
| No family \(U(1)\) | proved provided \(C^*(\mathbb Z_3)\) remains an external coefficient algebra |
| Real structure on the undoubled three selected roots | disproved |
| Minimal CPT-completed real graded product | explicitly constructed |
| Exactly one particle kernel per sector | equivalent to the still-separate cokernel theorem |
| Full finite Majorana operator on the balanced bundle | requires a Hom-bundle Higgs intertwiner |
| Identification of APS chirality with observed spacetime chirality | physical input, not supplied by the product |

---

## 8. Local source anchors

- `RELATIVE_APS_GENERATION_OPERATOR_GATE_v94.md`, Sections 3--6:
  definition of the three APS blocks, index class, and the kernel/cokernel
  distinction.
- `interface_work/family_boundary_bulk_map.md`, Sections 1.2--1.3,
  4, 8.2--8.3, and Lemma target 6: selected spin\(^{c}\) extensions,
  exact APS hypotheses, chirality/reality distinction, and the requested
  operator product.
- `sm_from_lorentzian_metrics_standalone_clean.tex`,
  `thm:regular-z3-k3` (source lines 6562--6620): the neutral representative
  is a colour-\(A_2\) root and every \(c_a=2u_a\) has square \(-8\).
- `FINITE_KO6_TRIPLE_KINEMATICS_v94.md`, Sections 1--4:
  \(32\)-state CPT-complete module and KO-six signs.
- `PRODUCT_SPECTRAL_ACTION_EQUIVALENCE_v94.md`, Section 1:
  standard \(4+6=2\) product formula and KO-two signs.
- `REGULAR_GENERATION_COEFFICIENT_TRIPLE_v94.md`, Sections 2 and 5:
  character-inverting coefficient reality and the zero-gauge-cost external
  coefficient branch.
