# Proof round 2: consolidated theorem status

## Executive verdict

The four requested problems do not all close in the same sense.

| Problem | Sharp result | Status usable in a standalone paper |
|---|---|---|
| Extend \(\ell_2\otimes E_\Delta\) and solve its field equation | The holonomy-cancelled **vacuum line** extends abstractly as \(W\times\mathbb C\). The matched positive action has the exact Euler--Lagrange equation and a finite-action Dirichlet minimizer after the bulk field bundle is supplied. On a background where the other \(\Delta\)-source derivatives vanish, the rank-one norm-\(w\) vacuum is an exact zero-action solution iff its dressed line is parallel. | Unconditional abstract extension; conditional physical Pati--Salam realization |
| Show \(\operatorname{coker}D^+_{W,a}=0\) | The current data define a class of operators, not one uniquely specified unperturbed operator. Index one, boundary invertibility and cap vanishing do not imply Wilson-side surjectivity. A closed-K3 Dolbeault argument can give closed surjectivity in a smooth polarized chamber, but an additional Calderón/scattering transversality theorem is still needed. | The claimed implication is disproved; cokernel vanishing for a future fixed operator remains open |
| Construct and normalize the Higgs intertwiner | The metric four-vector maps isometrically to the quaternionic real slice by \(x\mapsto x_0 1+i x_j\sigma_j\). On the literal Pati--Salam real slice, however, the finite operator collapses the Yukawas to \(Y_\nu+Y_e\) and \(Y_u+Y_d\). The generic four-Yukawa operator is recovered only after right breaking or with a \(\Delta\)-spurion projector. The post-breaking kinetic and quartic normalizations are exact. | Exact intertwiner plus a parent-level no-go; exact reduced normalization |
| Write the real graded relative product with \(V_{16}\) | The complex product \(\oplus_a(D^+_{W,a}\otimes1_{V_{16}})\) is exact. It is not real on the undoubled three selected roots: the neutral root is not self-conjugate and bare \(V_{16}\) is not CPT-complete. Adding the conjugate spin\(^{c}\) blocks and \(\overline V_{16}\) gives the minimal real graded product. | Exact complex product, exact no-go, and explicit CPT completion |

The main structural conclusion is:

\[
\boxed{
\begin{gathered}
\text{the four interfaces can be written in one coherent paper,}\\
\text{but the full chain is not yet an unconditional derivation from the}\\
\text{unmodified }Y^{14}\text{ spectral action.}
\end{gathered}}
\]

The remaining nonformal inputs are now precise:

1. a bulk faithful \(P_{\rm PS}^W\), its associated \(E_\Delta^W\) with the
   prescribed boundary identification, a chosen inverse-character line
   \((L_2,A_2)\), and a connection-preserved decomposable embedding
   \(L_2^*\hookrightarrow E_\Delta^W\);
2. a definite Wilson metric and determinant connection, followed by an
   adjoint APS gap/transversality proof;
3. a declaration that the Higgs dictionary is imposed after right breaking,
   or a covariant \(\Delta\)-projector construction;
4. the physical selection of the external three-sector product and the
   identification of its APS chirality with physical chirality.

---

## 1. The dressed \(\Delta\) bundle and finite-action equation

On

\[
 M=S^3/T^*=\partial(-W),
\]

the Wilson ray

\[
 L_\Delta^M=\mathbb C\Delta_0,\qquad
 \Delta_0=w\,e_{R,+}\otimes e_\ell
\]

has character \(\chi_1\).  Hence

\[
 \widehat L_M:=\ell_2\otimes L_\Delta^M
\]

has trivial character:

\[
 \chi_2\chi_1=1.
\]

This proves more than boundary invariance.  The parallel boundary frame
\(\widehat\Delta_0/w\) identifies \(\widehat L_M\) with the trivial line, so

\[
 \widehat L^{\rm abs}=W\times\mathbb C
\]

is an unconditional abstract extension.

This does not contradict the no-interior-cover theorem.  The cover obstruction
lies in \(H^1(-;\mathbb Z_3)\), whereas a possibly non-flat line extension is
controlled by \(H^2(-;\mathbb Z)\).  The selected root branch supplies
individual integral extensions of the boundary character lines even though
the principal threefold cover does not extend.

### Physical factorization criterion

Suppose

\[
 L_2|_M=\ell_2,\qquad
 L_\Delta^W|_M=L_\Delta^M.
\]

Then the prescribed dressed line

\[
 \widehat L_W=L_2\otimes L_\Delta^W
\]

extends the specified boundary vacuum frame as a nowhere-zero line exactly
when

\[
 c_1(L_2)+c_1(L_\Delta^W)=0
 \quad\text{in }H^2(W;\mathbb Z).
\]

Here the equivalence between relative and absolute Chern-class cancellation
uses
\[
 H^1(M;\mathbb Z)=0,
\]
which follows from the finiteness of
\(H_1(S^3/T^*;\mathbb Z)\cong\mathbb Z_3\).

For the specified connections it has a global parallel frame exactly when

\[
 F_{A_2}+F_{A_\Delta}|_{L_\Delta^W}=0,
\qquad
 \operatorname{Hol}(A_2\otimes A_\Delta)=1.
\]

The minimal geometric realization, after choosing a bulk faithful
\(P_{\rm PS}^W\), the associated bundle \(E_\Delta^W\) with its boundary
identification, and \((L_2,A_2)\), is therefore

\[
 j:L_2^*\hookrightarrow
 E_\Delta^W=P_{\rm PS}^W\times_{(4,1,2)}\mathbb C^8,
\]

where \(j(L_2^*)\) consists of decomposable rank-one tensors, has boundary
\(\mathbb C\Delta_0\), is preserved by the Pati--Salam connection, and carries
the dual connection \(A_2^*\).

The current framework does not yet supply this bulk Pati--Salam bundle datum
or construct \(j\).  This factorized realization, not the abstract line
extension, is the remaining global bundle theorem.

### Exact scalar equation

For \(w>0\), \(\lambda_\Delta>0\), \(\kappa_\Delta>0\), and

\[
 r=\operatorname{Tr}\Delta^\dagger\Delta,\qquad
 q=\frac12\left[
 r^2-\operatorname{Tr}(\Delta^\dagger\Delta)^2
 \right],
\]

the positive matched action

\[
 S_\Delta=\int_W\left(
 |D_A\Delta|^2+
 \lambda_\Delta(r-w^2)^2+\kappa_\Delta q
 \right)\mathrm{dvol}
\]

has equation

\[
\boxed{
 D_A^*D_A\Delta
+2\lambda_\Delta(r-w^2)\Delta
+\kappa_\Delta
\left(r\Delta-\Delta\Delta^\dagger\Delta\right)=0.}
\]

Dirichlet data fix \(\Delta|_M=\widehat\Delta_0\); free variation instead
gives \(n^\mu D_\mu\Delta=0\).

Once a bulk Hermitian field bundle and connection are supplied, the direct
method gives a finite-action weak Dirichlet minimizer.  A section that remains
rank one with \(r=w^2\) makes both algebraic terms vanish.  Its field equation
then reduces to \(D_A^*D_A\Delta=0\), and constant norm implies

\[
 D_A\Delta=0.
\]

Thus the desired vacuum is not merely a section of a trivial topological
line; it must be parallel for the physical combined connection.

This result belongs to the positive matched \(M_3\) EFT.  The parameters
\(w,\lambda_\Delta,\kappa_\Delta\) are not derived by the unmodified
transferred spectral potential, and the full coupled gauge/scalar equations
still require the stabilizer Yang--Mills equation and vanishing of all portal
and counterterm sources.

Detailed proof:
`inverse_character_extension_field.md`.

---

## 2. Cokernel vanishing: exact endpoint

For each selected sector,

\[
 \operatorname{ind}D^+_{W,a}=1
\]

and therefore

\[
\boxed{
(\dim\ker D^+_{W,a},\dim\operatorname{coker}D^+_{W,a})
=(1+r_a,r_a),\qquad r_a\ge0.}
\]

In particular, index one already proves at least one positive-APS-chirality
zero mode.  Cokernel vanishing is needed only to prove exact multiplicity one
and the absence of an opposite-APS-chirality surplus.  Such a surplus becomes
a physical vectorlike partner only after the separate APS-to-spacetime
grading identification.

### Why the current implication fails

The package fixes:

- the determinant class and boundary character;
- the round tangential operator and its spectral gap;
- the index;
- the cap APS vanishing theorem.

It does not fix a unique interior pair \((g_W,A_a)\) and smooth
resolution/polarization.  Consequently “the unperturbed
\(D^+_{W,a}\)” is not yet the name of one geometric operator.

Even after choosing one, cap invertibility does not imply Wilson
surjectivity.  If \(\Lambda_W^-\) and \(\Lambda_P^-\) are the negative
Calderón spaces, closed gluing controls

\[
 \Lambda_W^-\cap J\Lambda_P^-,
\]

whereas the Wilson adjoint APS kernel is

\[
 \Lambda_W^-\cap L_{\rm APS}^{-,\rm ad}.
\]

The cap Calderón projector and the APS projector have the same principal
symbol but can differ by lower-order/smoothing data.  Therefore

\[
 \Lambda_W^-\cap J\Lambda_P^-=\{0\}
\]

does not imply

\[
 \Lambda_W^-\cap L_{\rm APS}^{-,\rm ad}=\{0\}.
\]

This disproves the proposed inference from closed/cap data.

### What the Dolbeault route does prove conditionally

On a smooth polarized K3, write the determinant line as \(E_a^2\) with

\[
 c_1(E_a)=u_a,\qquad u_a^2=-2.
\]

Then

\[
 D_X^+=\sqrt2(\bar\partial_{E_a}+\bar\partial_{E_a}^*),
\qquad
 \operatorname{coker}D_X^+\cong H^{0,1}(X,E_a),
\]

and Riemann--Roch gives

\[
 \chi(E_a)=2+\frac12u_a^2=1.
\]

If \(u_a\) or \(-u_a\) is a rigid effective ADE root,

\[
 h^0(E_a)+h^0(E_a^{-1})=1
\]

and hence \(h^1(E_a)=0\).  This proves closed-K3 surjectivity in that
additional chamber.  It still does not replace the relative Calderón
transversality statement.

### Minimal closure theorem

After fixing one \((g_W,A_a)\) and both APS domains, the following are
equivalent:

\[
\begin{aligned}
\operatorname{coker}D^+_{W,a}=0
&\Longleftrightarrow
\ker D^-_{W,a,\rm ad}=0\\
&\Longleftrightarrow
\lambda_1(D^+D^-_{\rm ad})>0\\
&\Longleftrightarrow
\|D^-_{\rm ad}\phi\|^2
\ge\varepsilon_a\|\phi\|^2\\
&\Longleftrightarrow
\Lambda_W^-\cap L_{\rm APS}^{-,\rm ad}=\{0\}.
\end{aligned}
\]

This is the precise analytic theorem still to prove.  Finite-rank smoothing
would define a different operator and cannot answer the unperturbed question.

Detailed proof:
`wilson_cokernel_vanishing.md`.

---

## 3. Metric-to-Higgs operator dictionary

At \(\lambda_{\rm DW}=-1/2\), the metric electroweak space

\[
 R_-^4=\langle\hat v,f_{01},f_{02},f_{03}\rangle
\]

has positive norm \(-G_{-1/2}\).  The map

\[
\boxed{
\mathcal I_0(x_0,x_1,x_2,x_3)
=x_0\,1_2+i x_j\sigma_j}
\]

is a \(Spin(4)=SU(2)_L\times SU(2)_R\)-equivariant isometry onto the
quaternionic real form

\[
 \rho(Q)=\sigma_2\bar Q\sigma_2=Q
\]

of the Pati--Salam bidoublet.  It is unique up to a real scale \(\kappa\) and
satisfies

\[
 \frac12\operatorname{tr}_2Q^\dagger Q=\|x\|_-^2.
\]

Writing

\[
 Q(H)=
 \begin{pmatrix}
 H_2&-H_1\\
 \bar H_1&\bar H_2
 \end{pmatrix},
\]

one also has

\[
\frac12\operatorname{tr}_2(DQ)^\dagger DQ=(DH)^\dagger DH,
\qquad
\frac12\operatorname{tr}_2\!\left((Q^\dagger Q)^2\right)
=(H^\dagger H)^2.
\]

### Explicit operator and the parent-level no-go

The parent directed finite block is

\[
 K(\phi,\Sigma_C)=
 (Y_\nu\phi+Y_e\rho(\phi))\Sigma_C
+(Y_u\phi+Y_d\rho(\phi))(1-\Sigma_C),
\]

with tensor factors understood.  Adding \(K^\dagger\) and the CPT blocks
gives an explicit self-adjoint, odd and real finite operator.

On the metric real slice \(\phi=\kappa Q\), however,
\(\rho(\phi)=\phi\), so

\[
 K_{\rm real}
 =\kappa Q\left[
 (Y_\nu+Y_e)\Sigma_C+
 (Y_u+Y_d)(1-\Sigma_C)\right].
\]

Therefore a literal Pati--Salam-equivariant metric identification loses the
four independent Yukawa blocks.  No overall normalization can repair this
operator mismatch.

After right and colour--lepton breaking, the projectors

\[
 P_\pm=\frac{1\pm\sigma_3}{2},\qquad
 P_\ell,\quad P_q=1-P_\ell
\]

give the correct reduced operator:

\[
 K_{\rm SM}(Q)=
 P_\ell(Y_\nu P_+Q+Y_eP_-Q)
+P_q(Y_uP_+Q+Y_dP_-Q).
\]

The same formula is Pati--Salam covariant if the projectors are written as
transforming \(\Delta\)-dependent spurions.  Without such data it is only
equivariant under the selected reduced group.

### Exact normalization

Define

\[
\begin{aligned}
a&=\operatorname{Tr}\left(
Y_\nu^\dagger Y_\nu+Y_e^\dagger Y_e+
3Y_u^\dagger Y_u+3Y_d^\dagger Y_d\right),\\
b&=\operatorname{Tr}\left(
(Y_\nu^\dagger Y_\nu)^2+(Y_e^\dagger Y_e)^2+
3(Y_u^\dagger Y_u)^2+3(Y_d^\dagger Y_d)^2\right).
\end{aligned}
\]

In the archived heat-kernel convention,

\[
 Z_H=\frac{F_0a}{2\pi^2},\qquad
 H_{\rm can}=\sqrt{Z_H}\,H,
\]

and

\[
\boxed{
\mu_H^2=\frac{2F_2\Lambda^2}{F_0},\qquad
\xi_H=\frac16,\qquad
\lambda_H=\frac{2\pi^2b}{F_0a^2}.}
\]

The alternative real-field convention
\(\frac12\sum_A(D\varphi_A)^2\) uses
\(\varphi_A=\sqrt{2Z_H}\,x_A\); its symbol called “the quartic” differs by a
factor of four.

The compact Y14 radial coefficients

\[
 V=-\kappa_{\rm tr}\operatorname{Tr}D_F^2
  +\lambda_{\rm tr}\operatorname{Tr}D_F^4
\]

match the archived heat-kernel convention as

\[
 \kappa_{\rm tr}=\frac{F_2\Lambda^2}{4\pi^2},
\qquad
 \lambda_{\rm tr}=\frac{F_0}{8\pi^2}.
\]

Thus \(\lambda_{\rm tr}\) is not the canonical Higgs quartic:

\[
 \lambda_H=\frac{b}{4a^2\lambda_{\rm tr}}.
\]

Under \(Q=\kappa\mathcal I_0(x)\), \(\kappa\) cancels from the canonically
normalized mass and quartic.  It does not cancel from the relation between
the fixed metric background \(2\hat v\) and the physical electroweak VEV.
That scale relation remains matching data.  Nor does representation
equivalence make the metric section an independent propagating spectral
one-form.

Detailed proof:
`higgs_operator_normalization.md`.

---

## 4. Real graded family product

For each selected sector, let

\[
 A_a=D^+_{W,a,\rm APS}
\]

and form its self-adjoint completion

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

The relative algebra \(C_c^\infty(W^\circ)\) preserves the domains.  The
complex Pati--Salam product is

\[
\mathscr D_{\rm P}
=\bigoplus_a(\mathscr D_a\otimes1_{V_{16}})
\]

and its positive chiral half has index

\[
\boxed{
\operatorname{Ind}_{PS\times\mathbb Z_3}\mathcal D_{\rm fam}^+
=[V_{16}]\otimes(\chi_0+\chi_1+\chi_2).}
\]

The kernel identity

\[
\ker(A_a\otimes1_{V_{16}})
=\ker A_a\otimes V_{16}
\]

is unconditional once this external product is selected.

### Undoubled reality no-go

Spin\(^{c}\) conjugation maps

\[
 (\mathfrak s_a,c_a)\longmapsto
 (\overline{\mathfrak s_a},-c_a)
\]

and sends \(\chi_a\) to \(\chi_{-a}\).  On the closed K3, the neutral
selected class is

\[
 \widetilde c_0=2u_0,\qquad u_0^2=-2,
\]

so \(\widetilde c_0^{\,2}=-8\).  Because \(M\) is a rational homology sphere,
Mayer--Vietoris gives

\[
 H^2(X;\mathbb R)
 \cong H^2(W;\mathbb R)\oplus H^2(P;\mathbb R).
\]

The neutral cap is the spin block, hence
\(\widetilde c_0|_P=0\).  Therefore
\(\widetilde c_0\mapsto(c_0^W,0)\), and \(c_0^W\) is nonzero over
\(\mathbb R\), hence non-torsion.  A local Clifford- and
Pati--Salam-compatible charge-conjugation real structure fixing the sole
neutral block would instead imply \(2c_0^W=0\), a contradiction.

Independently,

\[
\overline V_{16}
\cong(\bar4,2,1)\oplus(4,1,2)
\not\cong V_{16}
\]

as a Pati--Salam module.  Thus neither the selected three-root family nor
bare \(V_{16}\) is a real object.

### Minimal real completion

Define first the coefficient-free geometric double

\[
\mathcal H_{\rm geom}^{\mathbb R}
=\bigoplus_a\left[
L^2(S_{\mathfrak s_a})
\oplus L^2(S_{\overline{\mathfrak s_a}})\right]
\]

and the finite coefficient
\(\mathcal H_F=V_{16}\oplus\overline V_{16}\).  If \(p,\bar p\) and
\(q,\bar q\) are the respective particle/CPT projections, the correct
Hilbert space is the balanced restriction

\[
\mathcal H_{\rm rel}^{\mathbb R}
=P_{\rm bal}
 (\mathcal H_{\rm geom}^{\mathbb R}\otimes\mathcal H_F),
\qquad
P_{\rm bal}=p\otimes q+\bar p\otimes\bar q,
\]

\[
\mathcal H_{\rm rel}^{\mathbb R}
=\bigoplus_a\left[
L^2(S_{\mathfrak s_a})\otimes V_{16}
\oplus
L^2(S_{\overline{\mathfrak s_a}})
 \otimes\overline V_{16}\right].
\]

Charge conjugation on the spinors together with finite representation
conjugation exchanges the two halves and gives

\[
 J_{\rm rel}^2=-1,\qquad
 J_{\rm rel}\mathscr D_{\rm rel}
 =\mathscr D_{\rm rel}J_{\rm rel},\qquad
 J_{\rm rel}\Gamma_{\rm APS}
 =\Gamma_{\rm APS}J_{\rm rel}.
\]

This is the KO-four relative counting cycle.  Equipping the already present
\(V_{16}\oplus\overline V_{16}\) coefficient with its finite KO-six
Dirac/grading data promotes it to the standard KO-two signs, without a
second tensoring:

\[
 J^2=-1,\qquad JD=DJ,\qquad J\Gamma=-\Gamma J.
\]

The conjugate half is the CPT completion, not three additional particle
generations.  The complex particle polarization still carries the displayed
\(\gamma_W\)-graded APS index \(3[V_{16}]\); this is not the
\(\gamma_W\otimes\gamma_F\)-graded KO-two index.

The Dirac-Yukawa blocks preserve this balanced particle/CPT space.  A
Majorana block crosses particle and CPT sectors and therefore additionally
requires a zero-order Hom-bundle map between the corresponding geometric
coefficient lines.  This is where the dressed \(\Delta\) bundle/operator
intertwiner from Section 1 is required.

Detailed proof:
`real_graded_family_product.md`.

---

## 5. Cross-dependencies

The four results fit together as follows.

\[
\begin{array}{ccccc}
\ell_2\otimes E_\Delta
&\xrightarrow{\;j,\ A_\Delta=A_2^*\;}
&\text{parallel }\widehat\Delta
&\longrightarrow&
\text{global Majorana/Higgs Hom map}\\[1mm]
&&\downarrow&&\downarrow\\
&&PS\to SM\text{ projectors}
&\longrightarrow&
\text{generic four-Yukawa Higgs operator}\\[1mm]
&&&&\downarrow\\
\text{selected APS blocks}
&\xrightarrow{\;\widehat\otimes V_{16}\;}
&\text{complex }3[V_{16}]
&\xrightarrow{\;\mathrm{CPT}\;}
&\text{real graded product.}
\end{array}
\]

Two arrows are mathematical constructions once their inputs are adopted:
the Higgs operator after breaking and the CPT-completed relative product.
Two arrows remain substantive physical/geometric inputs:

- the bulk embedding/dual connection for the dressed \(\Delta\) line;
- selection of the external three-sector product as the physical matter
  bundle.

Cokernel vanishing is orthogonal to those selection questions.  It determines
whether each selected block contains exactly one positive-APS-chirality zero
mode with no opposite-APS-chirality surplus.  Calling that surplus a physical
vectorlike partner additionally requires the APS-to-spacetime grading
identification.

---

## 6. What a one-paper theorem can honestly say now

A standalone paper can present the following chain without logical gaps:

1. metric-bundle kinematics selects the Pati--Salam representation architecture
   and \(V_{16}\);
2. the order-three Wilson element and the rank-one \(\Delta_0\) ray have the
   same projective stabilizer, while the inverse character makes the boundary
   vector single-valued;
3. the cancelled boundary vacuum line extends abstractly, and a named
   factorized bundle/connection hypothesis makes it a global parallel
   Pati--Salam-breaking solution of the positive matched action;
4. the metric electroweak four-vector maps canonically to the quaternionic
   bidoublet direction;
5. the \(\Delta\)-selected right and colour--lepton projectors turn that
   direction into the generic reduced finite Higgs operator, with the exact
   spectral normalization above;
6. the three selected relative APS operators have index one, admit an exact
   \(V_{16}\)-valued external product, and acquire a genuine real structure
   after their minimal CPT completion.

The paper must not currently claim:

- that the positive rank-one \(\Delta\) potential is forced by the unmodified
  \(Y^{14}\) spectral action;
- that the prescribed bulk Pati--Salam line embedding and dual connection
  have already been constructed;
- that cap vanishing proves
  \(\operatorname{coker}D^+_{W,a}=0\);
- that the literal unbroken-Pati--Salam metric real slice gives four
  independent Yukawa matrices;
- that bare \(V_{16}\) or the undoubled three-root family already carries the
  real structure;
- that topology alone selects all three APS sectors as simultaneous physical
  generations.

This is enough for a strong conditional theorem paper, but not yet for an
unconditional “kinematics and all dynamics from one spectral principle”
paper.

---

## 7. Ordered closing programme

The shortest path to a stronger paper is:

1. **Bulk \(\Delta\) reduction.** Construct
   \(j:L_2^*\hookrightarrow E_\Delta^W\), prove decomposability and
   \(j^*A_{\rm PS}=A_2^*\), and check the stabilizer Yang--Mills equation.
2. **Fix the Wilson operator.** Choose a smooth resolution/polarization,
   \(g_W\), \(A_a\), normal convention and both APS projectors.
3. **Decide the cokernel.** Prove the adjoint coercive estimate or compute the
   exact Calderón/scattering matching operator for that fixed geometry.
4. **Choose the Higgs theorem level.** Either state the dictionary only after
   right breaking, or construct the covariant \(\Delta\)-projector operator
   before breaking.
5. **Adopt or derive physical family selection.** State
   \(P_{\rm cov}/G_{\rm prod}\) explicitly unless a measure/locality theorem
   selects the external regular product.
6. **Keep the real completion.** Use the CPT-completed relative product, and
   use the dressed Hom-bundle field for any Majorana block.

After steps 1--3, the framework would have a genuine global breaking solution
and exactly one Wilson zero mode per selected sector.  Steps 4--6 would then
put the kinematic, Higgs and family operators into one consistent real graded
spectral architecture.
