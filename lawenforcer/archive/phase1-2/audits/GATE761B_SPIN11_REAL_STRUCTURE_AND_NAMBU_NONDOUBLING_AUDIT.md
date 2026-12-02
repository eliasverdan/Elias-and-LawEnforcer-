# Gate 761B Spin(11) Real-structure and Nambu non-doubling audit

**Date:** 2026-09-01  
**Status:** critical noncanonical addendum; no canonical or frozen file changed  
**Question:** did the mixed Spin(11) reduction erase a physical mod-two
anomaly by replacing (R) with the formal particle/hole display
(R\oplus\bar R)?  
**Rule:** no spectator, counterterm, eta branch, domain twist or fitted input
may be used  
**Companion certificate:**
`audits/GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py`

## 1. Hard verdict

The objection is valid against the **complex branching statement by itself**.
The equality

\[
 32\downarrow G=(R\oplus\bar R)
\tag{1}
\]

would prove nothing about the physical mod-two sign if the (32) were treated
as 32 independent complex fermions.  A formal particle/conjugate double can
turn an odd multiplicity into an even one and can replace a determinant by
its square or absolute square.

That is not, however, what the registered Real operator does.  The compact
(Spin(11)) spinor is **quaternionic**, not real:

\[
 S_{11}\cong\mathbb C^{32},\qquad
 j_{11}^{,2}=-1,qquad
 \dim_{\mathbb H}S_{11}=16,qquad
 \dim_{\mathbb R}(S_{11})_{\mathbb R}=64 .
\tag{2}
\]

After restriction to either edge group, its quaternionic map is the same,
up to an allowed basis congruence, as the internal part of the physical
Nambu Real map.  Tensoring it with the already registered quaternionic
five-dimensional spacetime-spin map (j_{\rm sp}^{2}=-1) gives a genuine
Real map of square (+1).  This **full spacetime--internal Real module** is
isomorphic to the canonical Realification of the undoubled physical particle
module.  It has exactly the physical number of real degrees of freedom.

Consequently the prior absolute closed-bulk conclusion does not need to be
retracted, but it must be stated narrowly:

\[
 \boxed{\text{the absolute closed-bulk }\mathbb Z _2
 \text{ Pfaffian-orientation character vanishes}.}
\tag{3}
\]

It is **not** a theorem that the full complex eta/Chern--Simons holonomy
vanishes, and it still says nothing about the relative graph-domain,
face/corner or Maslov terms.  No counterterm is selected here.

## 2. The three bundles that must not be conflated

For one family on either edge, let (R) be the physical particle
coefficient representation.  Its complex dimension is 16.  The relevant
ranks are:

| object | complex rank | quaternionic rank | underlying/fixed real rank |
|---|---:|---:|---:|
| physical internal particle (R) | 16 | not defined globally when the complex colour/abelian background is active | 32 after forgetting complex scalars |
| internal Nambu display (R\oplus\bar R) | 32 | 16 with (j_{11}^{2}=-1) | 64 as an underlying real space; it has no (j_{11})-fixed real form |
| five-dimensional spacetime spinor (S_{m sp}) | 4 | 2 with (j_{\rm sp}^{2}=-1) | 8 underlying real |
| undoubled physical total (S_{m sp}\otimes R) | 64 | -- | 128 after forgetting complex scalars |
| Nambu total (S_{m sp}\otimes(R\oplus\bar R)) | 128 | -- | **128-dimensional fixed real form** under (j_{\rm sp}\otimes j_{11}) |

The last equality is the non-doubling test:

\[
 \dim_{\mathbb R}
 \operatorname{Fix}(j_{\rm sp}\otimes j_{11})
 =128
 =\dim_{\mathbb R}(S_{\rm sp}\otimes R)_{\mathbb R}.
\tag{4}
\]

Thus the (32) is not itself a 32-real-dimensional Majorana
representation.  Its underlying real dimension is 64.  It becomes the
correct physical Real Pfaffian module only after the quaternionic spacetime
factor and the Nambu reality condition are included.  Saying merely
"(R+\bar R=32)" misses this essential point.

## 3. Explicit restricted quaternionic structures

Retain the registered matrices

\[
 \epsilon=i\sigma _2,\qquad
 U_{\rm sp}=\operatorname{diag}(-\epsilon,+\epsilon),\qquad
 \Omega _5=\epsilon\otimes I_2,
\tag{5}
\]

with

\[
 U_{\rm sp}U_{\rm sp}^{*}=-I_4,qquad
 \Omega _5\Omega _5^{*}=-I_4.
\tag{6}
\]

### Long edge

In the order

\[
 (4,4)\oplus(\bar4,4),
\]

put (C_H=I_4\otimes\Omega _5) and

\[
 B_{11,H}=
 \begin{pmatrix}0&C_H\\ C_H&0\end{pmatrix},
 \qquad j_{11,H}=B_{11,H}K .
\tag{7}
\]

For

\[
 \rho_H(g,h)=
 \operatorname{diag}(g\otimes h,g^{*}\otimes h),
\]

the Spin(5) pseudoreality identity gives

\[
 B_{11,H}\rho_H(g,h)^{*}B_{11,H}^{-1}=\rho_H(g,h),
 \qquad B_{11,H}B_{11,H}^{*}=-I_{32}.
\tag{8}
\]

The same equation holds for the split triality action
(operatorname{diag}(\zeta I_{16},\bar\zeta I_{16})).

### High edge

In all-left order the particle representation is

\[
 R_w=(4,2,1)\oplus(\bar4,1,2).
\]

For

\[
 C_w=\operatorname{diag}(I_4\otimes\epsilon_L,
                          I_4\otimes\epsilon_R),\qquad
 B_{11,w}=\begin{pmatrix}0&C_w\\C_w&0\end{pmatrix},
\tag{9}
\]

one likewise obtains equivariance and
(B_{11,w}B_{11,w}^{*}=-I_{32}).

These are not arbitrary subgroup tricks.  Compact (Spin(11)) has
(11\equiv3\pmod8), so its irreducible complex spinor has quaternionic
Frobenius--Schur type.  Its standard branchings are

\[
 S_{11}\downarrow Spin(10)=16\oplus\bar{16},
\qquad
 S_{11}\downarrow {Spin(6)\times Spin(5)\over\mathbb Z _2}
 =(4,4)\oplus(\bar4,4).
\tag{10}
\]

The inherited anti-linear map must exchange the two inequivalent complex
summands.  By Schur's lemma it is unique up to the phase/basis congruences
already allowed in the Real protocol.  Equations (7)--(9) are equivariant,
exchange those summands and square to (-1); hence they are the restriction
of the (Spin(11)) quaternionic structure, in an adapted basis.  This is the
Real datum absent from the earlier complex-dimension check.

For background on the mod-eight reality classification, see
[Floerchinger, *Real Clifford algebras and their spinors for relativistic
fermions*](https://arxiv.org/abs/1908.02235).  The general Pfaffian/Real
distinction is reviewed in
[Witten, *Fermion Path Integrals And Topological Phases*](https://arxiv.org/abs/1508.04715)
and [Freed, *K-Theory in Quantum Field Theory*](https://arxiv.org/abs/math-ph/0206031).

## 4. Equality with the physical Nambu Real module

Let

\[
 P=S_{\rm sp}\otimes V\otimes W,
\]

where (V=4) is the complex (Spin(6)) factor and (W=4) is the
pseudoreal (Spin(5)) factor.  Before any identifications, the physical
Nambu presentation is

\[
 P\oplus\bar P
\]

with the canonical antiunitary exchange

\[
 \kappa=XK,qquad
 X=\begin{pmatrix}0&I_{64}\\I_{64}&0\end{pmatrix},qquad
 \kappa^2=+1.
\tag{11}
\]

Use the registered equivariant maps

\[
 U_{\rm sp}:\bar S_{\rm sp}\to S_{\rm sp},
 \qquad
 \Omega _5:\bar W\to W
\]

to identify the hole sector with
(S_{\rm sp}\otimes\bar V\otimes W).  On the hole block the change of basis
is

\[
 \Phi_H=U_{\rm sp}\otimes I_4\otimes\Omega _5,
 \qquad \Phi_H\Phi_H^{*}=+I_{64}.
\tag{12}
\]

Transporting (11) gives

\[
 \begin{pmatrix}I&0\\0&\Phi_H\end{pmatrix}
 X
 \begin{pmatrix}I&0\\0&\Phi_H\end{pmatrix}^{*-1}
 =
 \begin{pmatrix}0&\Phi_H\\\Phi_H&0\end{pmatrix}
 =:B_{\rm phys,H},
\tag{13}
\]

and therefore

\[
 \kappa_{\rm transported}=B_{\rm phys,H}K
 =j_{\rm sp}\widehat\otimes j_{11,H}.
\tag{13a}
\]

Here the hat only records that the two anti-linear factor maps use one common
complex conjugation on the tensor product; (13), rather than a formal tensor
product of two copies of (K), is the definition.

The high equation is identical with
(Omega _5) replaced by the appropriate
(epsilon_L\oplus\epsilon_R).  The companion certificate verifies both
equalities at zero residual, including representative (SU(4)), (SU(2)),
(Spin(5)) and triality transformations.

Equation (13), not complex branching (1), is the decisive statement.  It
says that the pulled-back (Spin(11)) quaternionic coefficient, together
with the spin Clifford module, is the **same Real symbol module** used by the
physical Pfaffian.  It is not merely the complexification of some unrelated
doubled determinant.

There is a useful algebraic guardrail.  For a physical complex operator
(D_R), the Nambu antisymmetric matrix obeys

\[
 \operatorname{Pf}
 \begin{pmatrix}0&D_R\\-D_R^{T}&0\end{pmatrix}
 =(-1)^{n(n-1)/2}\det D_R,
\tag{14}
\]

not (det D_R\det\bar D_R=|\det D_R|^2).  The executable certificate
checks (14) on a non-real matrix and obtains

\[
 \operatorname{Pf}=2.1168-0.2149i,qquad
 |\det D_R|^2=4.52702425.
\]

Thus no cancellation is being inferred from multiplying the particle
determinant by its conjugate.

## 5. Comparison with the undoubled custodial count

The physical particle half contains, per family,

\[
 3+1=4
\]

Spin(5) fundamentals.  For three families the physical count is therefore

\[
 N_{4,\rm physical}=3(3+1)=12\equiv0\pmod2.
\tag{15}
\]

The complex Nambu display contains 24 fundamentals.  **That number is not
used in (15).**  The distinction is real: for a hypothetical single
physical fundamental, the undoubled parity is odd although the formal
Nambu complex multiplicity is two and hence even.  The certificate includes
this negative-control test so that it would reject "doubling implies even"
as an argument.

The mixed product-cover check is likewise performed on the undoubled
physical particle representation

\[
 R_H=(3,4)_1\oplus(1,4)_{-3},
\]

and gives, per family,

\[
 (A_{SU3^3},A_{xSU3^2},A_{xSpin5^2},A_{x\,grav^2},A_{x^3})
 =(4,4,0,0,-96),
\tag{16}
\]

all even.  Equations (15)--(16) are independent half-spectrum checks; they
are not consequences of (R\oplus\bar R).

## 6. What the Spin(11) theorem now proves

The faithful high and long quotient groups map to (Spin(11)), and the two
maps agree on the junction group.  Section 4 proves that the physical Real
Pfaffian symbol is the pullback of the quaternionic (Spin(11)) spinor
symbol.  Its closed-family orientation character therefore factors through

\[
 \Omega^{\rm Spin}_6(B(Spin(11)\times\mathbb Z _3))_{(2)}.
\tag{17}
\]

The two rank-one (d_2) maps generated by
(Sq^2w_4=w_6) kill the two total-degree-six AHSS entries, while the
odd-order (B\mathbb Z _3) factor is invisible at the prime two.  Hence
(17) is zero.  This is the reason (3) survives the critical audit.  The AHSS
input is documented in
[Garcia-Etxebarria--Montero, *Dai-Freed anomalies in particle physics*,
section 3.6.3](https://arxiv.org/abs/1808.00009).

The proof has exactly the following scope:

| statement | verdict after critical audit |
|---|---|
| complex branching (32=R\oplus\bar R) alone proves cancellation | **FALSE** |
| restricted (Spin(11)) quaternionic structure matches the internal factor used in the physical Nambu Real map | **TRUE** |
| full spacetime--internal Real module equals the physical Nambu Realification | **TRUE** |
| formal Nambu Pfaffian is a squared/absolute-squared determinant | **FALSE** |
| undoubled 12-fundamental custodial parity | **EVEN independently** |
| undoubled mixed cover coefficients | **EVEN independently** |
| absolute closed-bulk (mathbb Z _2) Pfaffian orientation character on the admitted quotient bundles | **ZERO** |
| complete two-primary component of the complex eta/CS holonomy | **NOT COMPUTED** |
| relative graph-domain, face/corner and Maslov contribution | **NOT COMPUTED** |
| topology-general Wilson closing section | **NOT CONSTRUCTED** |
| regulator-selected eta/CS representative | **NOT SELECTED** |

In particular, the phrase "all doubled mixed two-primary characters vanish"
must not be read as a full complex-eta theorem.  The certified statement is
the absolute **Real Pfaffian orientation sign** only.  The relative graph
problem remains open exactly as before.

## 7. Machine result and no-fit ledger

The companion certificate returns

`PASS_REAL_PFAFFIAN_MODULE_NOT_SQUARED_DETERMINANT`.

It checks:

1. the registered spacetime and internal antiunitary squares;
2. the long and high restricted quaternionic intertwiners and representative
   group equivariance;
3. equivariance under the split (mathbb Z _3) action;
4. exact transport of canonical Nambu conjugation to
   (j_{\rm sp}\otimes j_{11});
5. the complete real/complex/quaternionic dimension ledger;
6. the Pfaffian identity (14), including a negative squared-determinant test;
7. the physical undoubled 12-fundamental parity and a one-fundamental
   negative control; and
8. the undoubled mixed cover coefficients (16).

No continuous parameter was introduced.  No eta branch, Chern--Simons term,
spectral section, corner taming or Pfaffian reference orientation was chosen.

The audit is noncanonical and does not modify Card A or a frozen gate.

## 8. Provenance

| input or companion | SHA-256 |
|---|---|
| `audits/GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py` | `CA00C6A478384569B1F4F3A281220807150384371E309BEE3F10378F65BDF623` |
| `audits/GATE761A_TWO_EDGE_REAL_MAJORANA_AND_PFAFFIAN_LINE_AUDIT.md` | `7E75EA3D6D8E62C5BF15F2DC0062E612BBABAA04CCF03EF8145BA6E1A7B62FF8` |
| `audits/GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_CERTIFICATE.py` | `EC4703C19B0DB09383F54CC3B503351F062B23A27BCA6765656930A7DC4EF70D` |
