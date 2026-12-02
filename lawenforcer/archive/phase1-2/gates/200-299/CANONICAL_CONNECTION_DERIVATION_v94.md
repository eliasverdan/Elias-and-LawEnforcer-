# Canonical connection derivation gate (SC265)

## Outcome

There is a canonical connection determined by the metric bundle, but it is not
the Pati--Salam gauge connection.

The unique first-order, diffeomorphism-natural, metric-compatible connection
on the universal first-jet metric bundle pulls back along every physical metric
section to the ordinary Levi--Civita connection. On
$E=\operatorname{Sym}^2(T^*X)$ its induced representation has

\[
 \dim\rho(\mathfrak{so}(1,3))=6,\qquad
 \dim(\rho(\mathfrak{so}(1,3))\cap\mathfrak k)=3,\qquad
 \dim(\rho(\mathfrak{so}(1,3))\cap\mathfrak m)=3.
\]

Thus it misses 18 of the 21 compact generators of
$\mathfrak k=\mathfrak{so}(6)\oplus\mathfrak{so}(4)$. The canonical
connection is derived successfully; the desired physical connection is not.

## 1. Universal first-jet construction

Let $\mathcal M_X\to X$ be the bundle of Lorentzian metrics and
$J^1\mathcal M_X$ its first jet bundle. In local jet coordinates define

\[
 \theta_{ij}=dg_{ij}-g_{ij,k}\,dx^k,\qquad
 \vartheta^i{}_j=g^{ia}\theta_{aj}.
\]

The universal metric-compatible connection is

\[
 \boxed{\omega_{\rm univ}=\omega_{\rm hor}+\frac12\vartheta}.
\]

Here $\omega_{\rm hor}$ contains the Christoffel expression formed from the
universal metric and its first jet. Ferreiro Perez and Munoz Masque prove the
Riemannian version: it is the unique $\operatorname{Diff}X$-invariant
connection compatible with the universal metric on the pulled-back frame
bundle. The fixed-signature Lorentzian version used here follows by the same
local formula. Signature-$(1,3)$ metrics form an open subbundle; the
construction uses only $g^{-1}$, the contact form and tensor contraction; and
the uniqueness argument replaces $O(4)$ by $O(1,3)$ without changing the
normal-coordinate first-jet step. SC265 independently checks compatibility in
the induced fixed-signature DeWitt representation.

For every metric $g$, its holonomic jet satisfies

\[
 (j^1g)^*\theta_{ij}
 =d g_{ij}-\partial_k g_{ij}\,dx^k=0.
\]

Therefore

\[
 \boxed{(j^1g)^*\omega_{\rm univ}=\omega_{\rm LC}(g)}.
\]

The contact term is necessary for compatibility while moving vertically in the
space of metrics. It vanishes on physical spacetime pullback and is not an
additional gauge potential.

## 2. Induced connection on the DeWitt fibre

At a point choose

\[
 \eta=\operatorname{diag}(-1,1,1,1),\qquad
 \lambda=-\frac12.
\]

The DeWitt form on $E=\operatorname{Sym}^2(V^*)$ is

\[
 G_\lambda(h,k)
 =\operatorname{tr}(\eta^{-1}h\eta^{-1}k)
 +\lambda\operatorname{tr}(\eta^{-1}h)
          \operatorname{tr}(\eta^{-1}k),
\]

with signature $(6,4)$. A base-frame generator
$A\in\mathfrak{gl}(4)$ acts by

\[
 \rho(A)h=-A^Th-hA.
\]

For $A\in\mathfrak{so}(1,3)$, direct computation gives

\[
 \rho(A)^T G_\lambda+G_\lambda\rho(A)=0,
\]

so $\rho(A)\in\mathfrak{so}(6,4)$. The representation is faithful, and hence
its image has dimension six.

In a $G_\lambda$-orthonormal basis, the Cartan involution is
$\Theta(X)=-X^T$. The three spatial rotations satisfy
$\Theta\rho(J_i)=+\rho(J_i)$ and lie in $\mathfrak k$; the three boosts
satisfy $\Theta\rho(K_i)=-\rho(K_i)$ and lie in $\mathfrak m$. The compact
physical image is therefore only $\mathfrak{so}(3)$.

## 3. Why the contact term supplies no missing generators

At fixed $g=\eta$, the vertical contact directions have

\[
 A_{\rm cont}=\frac12\eta^{-1}\delta g,\qquad \delta g=\delta g^T.
\]

These ten matrices form the $\eta$-self-adjoint complement of
$\mathfrak{so}(1,3)$ in $\mathfrak{gl}(4)$. Their induced matrices do not
satisfy the fixed-vacuum gauge condition

\[
 \rho(A_{\rm cont})^TG_\lambda
 +G_\lambda\rho(A_{\rm cont})=0.
\]

They compensate the change of the metric and its orthonormal frames as one
moves through $J^1\mathcal M_X$; they are not elements of the gauge algebra
of a fixed DeWitt vacuum. Algebraically, the fixed-$G_\lambda$-preserving
part of the full induced $\mathfrak{gl}(4)$ has dimension exactly six.

## 4. First-order uniqueness theorem

Suppose $\widetilde\nabla^E$ is another first-order natural connection on
$E$ compatible with $G_\lambda$. The difference

\[
 C=\widetilde\nabla^E-\nabla^E
 \in\Omega^1(X,\mathfrak{so}(E,G_\lambda))
\]

is a tensorial natural operation in the first jet of $g$. In normal
coordinates the first derivatives of $g$ vanish. Diffeomorphism naturality
then leaves no nonzero first-order tensor from which $C$ can be constructed.
Thus $C=0$. This is the induced-bundle version of the universal first-jet
uniqueness theorem.

Hence no alternative first-order canonical choice supplies the other 18
compact generators.

## 5. Higher-jet boundary

The theorem does not prove that every higher-jet
$\mathfrak{so}(6,4)$-valued natural tensor vanishes. Curvature and its
derivatives can produce endomorphism-valued one-forms that are not induced
linear connections on $TX$. The existing framework finds:

- an order-three compact shadow that does not close;
- an order-four compact shadow that does not close;
- an all-odd-order representation-parity obstruction;
- no rigorous order-six completion. The earlier order-six random-momentum
  proxy is explicitly retracted in the monolith.

There are two further physical restrictions:

1. No naturality theorem presently selects one unique linear combination of
   the possible higher-curvature tensors and fixes its dimensionful
   coefficients.
2. Even if some $A[g,\partial g,\ldots]$ spans all of $\mathfrak k$ at a
   generic point, it remains a composite of the spacetime metric. Its
   variations are not 21 independent principal-connection variations and it
   cannot by itself supply 42 independent massless vector polarizations.

Higher-jet algebraic reach and derivation of independent Yang--Mills fields are
therefore different questions.

## 6. Wilson and K3/ADE data

The Wilson representation supplies a discrete flat holonomy after a principal
$K$-connection is available. It can select a commutant and split spectra, but
it cannot manufacture the missing local connection components: a flat Wilson
line has zero local curvature and already presupposes the relevant principal
bundle and connection.

The K3/ADE data similarly constrain global sectors and index bundles. They do
not alter the local holonomic identity
$(j^1g)^*\omega_{\rm univ}=\omega_{\rm LC}$.

## Verdict

\[
 \boxed{\text{canonical metric connection derived}}
 \quad\Longrightarrow\quad
 \boxed{\rho(\mathfrak{so}(1,3)),\ 6=3_{\mathfrak k}+3_{\mathfrak m}}
\]

but

\[
 \boxed{\text{independent Pati--Salam connection not derived}}.
\]

The only remaining non-postulatory candidate is a nonlocal connection on a
gapped family-index/spectral subbundle. Unlike the first-jet connection, such
a Berry/Bismut--Freed connection would not be a finite-jet functional of the
metric. Its next gate is to prove that the required finite-rank spectral
projector exists and that its connection curvature spans all of
$\mathfrak k$.

## References

- [Ferreiro Perez--Munoz Masque, natural connections on the bundle of metrics](https://arxiv.org/abs/math/0507075)
- [Freed, natural determinant-line connection for families of Dirac operators](https://arxiv.org/abs/dg-ga/9505002)

## Reproduction

Run: python scripts/265_canonical_connection_derivation.py
