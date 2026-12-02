# Gate 761B action-form to conormal-shear audit

Date: 2026-09-01  
Status: **noncanonical successor derivation**  
Canonical/frozen files changed: none  
Decision code: 761B-ACTION-TO-SHEAR-ALGEBRA-PASS__STRICT-CARD-METADATA-OPEN

## 1. Hard result

The Card's normal boundary coefficient and Route H's conormal shear are not
the same coordinate matrix. Their relation is, however, fixed without a new
coupling.

Let \(F\) collect the local-coordinate components of \(F_{\mu5}\) at one
vertex, let \(B=B^\dagger>0\) be the bulk kinetic metric there, and let \(O\)
be the diagonal matrix converting local edge derivatives to outward normals.
The Route-H conormal uses \(F_{5\mu}=-F_{\mu5}\), so

\[
 E=-OBF_{\mu5}=OBF_{5\mu}.                                  \tag{1}
\]

After Euclidean continuation, write the Card boundary action form as

\[
 G_N(F)=\frac12F^\dagger N_\perp F,
 \qquad N_\perp=N_\perp^\dagger.                              \tag{2}
\]

In conormal coordinates it is exactly

\[
 G_N(E)=\frac12E^\dagger Z E,
 \qquad
 \boxed{Z=O B^{-1}N_\perp B^{-1}O}.                           \tag{3}
\]

After realifying a charged block, adding the exact variation of (3) to the
boundary symplectic potential gives

\[
 \operatorname{Re}(E^\dagger\delta q)+\delta G_N
 =\operatorname{Re}\!\left[E^\dagger\delta(q+ZE)\right].
\]

Thus the corresponding canonical polarization is

\[
 \boxed{Q=q+ZE}.                                               \tag{4}
\]

Equations (3)--(4) derive the minimal Route-H action-to-shear map. They add
no continuous parameter and use no observed datum.

This closes the **algebraic conversion**. It does not make the present
synthetic Card numerically complete, because that Card still lacks its
generator-coordinate Gram maps and a charged-realification normalization.
The endpoint orientation is fixed by the graph identifier and is implemented
below.

| question | result |
|---|---|
| action coefficient may be copied numerically into the shear | **NO** |
| exact action-to-shear formula | **PASS**, equation (3) |
| canonical/symplectic shear | **PASS**, equation (4) |
| positivity transfer \(N_\perp\ge0\Rightarrow Z\ge0\) | **PASS** |
| passive coordinate covariance | **PASS** |
| new coefficient required | **NO** |
| strict numerical conversion of the frozen synthetic Card | **NOT EVALUABLE** until its generator-coordinate/charged-realification package is supplied |

## 2. Why the bulk metric appears twice

The normal field strength is a derivative coordinate, while \(E\) is its
kinetically weighted conjugate momentum. From (1),

\[
 F_{\mu5}=-B^{-1}OE.
\]

Substitution into (2) gives

\[
 F^\dagger N_\perp F
 =E^\dagger O B^{-1}N_\perp B^{-1}O E,
\]

which is (3). On the synthetic short edge the density is
\(B_{\rm short}=(\ell_w/g_5^2)/\ell_w=1/g_5^2\); because
\(\ell_w=0.25\) and the stored integrated coefficient is one, the template
density is four. Therefore a short--short normal entry is divided by sixteen
and a short--long entry by four in the conormal shear. Copying the Card matrix
directly into \(Z\) misses this conversion.

At the junction, the signs in \(O\) reverse cross-edge entries.  The frozen
graph has \(I_w=[-\ell_w,0]\) and \(I_H=[0,L]\), hence

\[
 O_J=\operatorname{diag}(+1_{\rm short},-1_{\rm long}).       \tag{3a}
\]

Equivalently, one may orient both edge coordinates from the junction toward
their far ends, so \(O_J=-I\), but then the serialized derivative action form
must also be changed by

\[
 N_{J\to f}=R^\dagger N_{\rm native}R,
 \qquad R=\operatorname{diag}(-1_{\rm short},+1_{\rm long}). \tag{3b}
\]

The certificate checks that the two descriptions give exactly the same
geometric shear.  This orientation is fixed by the graph, not fitted.

## 3. Symplectic proof

On the realified boundary phase space use

\[
 \Omega((q,E),(\widetilde q,\widetilde E))
 =\operatorname{Re}\!\left(q^\dagger\widetilde E
 -E^\dagger\widetilde q\right).
\]

For Hermitian \(Z\), the map

\[
 T_Z(q,E)=(q+ZE,E)
\]

obeys

\[
\begin{split}
 \Omega(T_Zx,T_Z\widetilde x)
 &=\Omega(x,\widetilde x)
   +\operatorname{Re}\!\left(
     E^\dagger Z^\dagger\widetilde E
     -E^\dagger Z\widetilde E\right)\\
 &=\Omega(x,\widetilde x).                                  \tag{5}
\end{split}
\]

It therefore sends maximal-isotropic boundary planes to
maximal-isotropic boundary planes. If \(N_\perp\) is positive semidefinite,
then for every vector \(v\),

\[
 v^\dagger Z v
 =(B^{-1}Ov)^\dagger N_\perp(B^{-1}Ov)\ge0.                  \tag{6}
\]

The Wentzell positivity cone used by the successor follows from the Card
action cone once (3) is used.

This is a canonical-polarization realization of the singular normal
boundary term. It does not claim that the naive derivative-trace form is
continuous on the old \(H^1\) domain; the older thin-brane warning remains in
force.

## 4. Exact coordinate covariance

Let a passive generator-coordinate change obey

\[
 q=S q',\qquad E'=S^\dagger E.
\]

Then

\[
 B'=S^\dagger BS,\qquad
 N_\perp'=S^\dagger N_\perp S.                               \tag{7}
\]

For changes which do not mix endpoint orientation sectors, \(SO=OS\).
Substitution in (3) gives

\[
 Z'=S^{-1}ZS^{-\dagger}.                                    \tag{8}
\]

Consequently \(Q=S Q'\) and the Green pairing is unchanged. For a common
junction coordinate \(\eta=T\eta'\), the rest of the data must transform as

\[
 j'=S^{-1}jT,\qquad K'=T^\dagger KT,\qquad
 R'=S^{-1}RS.                                                \tag{9}
\]

This explains the normalization correction to the first full-Card template:
changing only one bulk density while holding \(j\), \(N/Z\) and \(R\) fixed
is not a passive basis change. Such runs may still be labelled as two
different completions of an opaque fixture, but not as covariance of one
physical Card.

## 5. Conditional synthetic-Card readout

The companion certificate applies (3) under two explicitly labelled
coordinate completions. These are illustrative successor cards, not strict
readings of generator_trace_convention="synthetic".

For the conventional \(\nu_{PS}=2/3\) template, in the graph-fixed native
orientation, the converted junction shears are

\[
 Z_{\rm octet}=
 \begin{pmatrix}0.0125&-0.0075\\-0.0075&0.24\end{pmatrix},
\qquad
 Z_{\rm weak}=
 \begin{pmatrix}0.01125&0.005\\0.005&0.21\end{pmatrix},       \tag{10}
\]

and

\[
 Z_{\rm charged}=
 \begin{pmatrix}
 0.01375&-0.005-0.0025i\\
 -0.005+0.0025i&0.26
 \end{pmatrix}.                                               \tag{11}
\]

The neutral \(4\times4\) matrix is emitted in full by the certificate. Every
nonzero synthetic action block and every converted shear is positive
definite; the two zero action blocks remain zero. These health facts are
conditional on the displayed coordinate completion and are not a full
operator-gap theorem.

## 6. Reproducible certificate

The script GATE761B_ACTION_FORM_TO_CONORMAL_SHEAR_CERTIFICATE.py checks:

- 48 random positive bulk metrics and positive action forms;
- 16 mixed-orientation covariance and native-to-`J`-to-far reorientation
  identities;
- 16 explicitly complex Hermitian charged-sector covariance identities;
- exact reconstruction \(N_\perp=B O Z O B\);
- covariance (8);
- symplecticity of (4);
- asserted Hermiticity and local shear positivity of every synthetic
  junction block; and
- both declared template completions without changing the serialized
  numerals.

The run exits zero. Its largest residuals are

~~~text
coordinate covariance error       4.3740040229378866e-15
action reconstruction error       6.735229979075518e-14
canonical shear symplectic error   3.2501149056614194e-15
mixed-orientation covariance       1.0586823281414755e-15
native/J-to-far equivalence        0
complex charged covariance         4.181491479225034e-15
~~~

Script SHA-256:
76FBF1ADD8FB0B74F1B9CCBFAE5481DF9D28FFE2E8DA425404F84131F2C8D9AF.

## 7. Decision

\[
 \boxed{\text{Card action form to Route-H shear: algebraically derived}.}
\]

\[
 \boxed{\text{No new coefficient; frozen Card generator metadata is opaque}.}
\]

The later no-fit standard-representation-trace sidecar now supplies one
charge-normalized generator/Gram package and charged-realification convention
for a successor fixture, chosen before inspecting any Wilson minimum.  The
47-dimensional transverse template has been rerun with these converted
shears and passes.  This does not change the narrower historical statement:
the frozen Card's own word `synthetic` still does not contain that metadata,
and the cross-factor trace normalization is a successor convention rather
than a parent-derived result.
