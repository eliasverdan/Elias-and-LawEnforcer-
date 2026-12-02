# Finite Poincare and orientability audit

## Outcome

For the one-family KO-dimension-six Standard Model module recovered from the
pointed (Y^{14}) construction, the basic real spectral-triple identities hold,
but the strongest finite noncommutative-manifold axioms do not:

\[
 \boxed{\det \cap_F=0,\qquad
 \gamma_F\notin\operatorname{span}_{\mathbb R}
 \{\pi(a)J_F\pi(b)J_F^{-1}:a,b\in\mathcal A_{\rm SM}\}.}
\]

This is a limitation of the recovered finite geometry, not a failure of the
associative-algebra recovery theorem. It also agrees qualitatively with the
known status of the conventional Connes--Chamseddine finite triple: the usual
model is not strongly orientable in the zero-cycle sense once the realistic
right-handed sector is included.

## 1. Ordinary finite intersection form

Using the three minimal (K_0)-classes associated with
(mathbb C,mathbb H,M_3(mathbb C)), the computed intersection matrix is

\[
 \cap_F=
 \begin{pmatrix}
 0&-2&-2\\
 2&0&2\\
 2&-2&0
 \end{pmatrix}.
\]

It is antisymmetric, has rank two, determinant zero, and kernel

\[
 [\mathbb C]+[\mathbb H]-[M_3(\mathbb C)].
\]

Three generations multiply the form by three and therefore do not remove its
kernel. More generally, an odd-dimensional antisymmetric intersection matrix
is necessarily singular. The precise claim here is failure of the ordinary
finite (K_0) pairing; a repair using real (KO)-theory, a relative axiom, or
an enlarged algebra would require a separate construction.

## 2. Strong zero-cycle orientability

The grading cannot be written as a represented Hochschild zero-cycle. The
orthogonal residual has norm (2) and is supported exactly on

\[
 \nu_R, e_R, J\nu_R, Je_R.
\]

Thus the obstruction is the full right-lepton doublet and its CPT partner, not
only the two-dimensional Majorana pair. Removing only
(\nu_R\oplus J\nu_R) does not restore the equality; removing the complete
four-state right-lepton support does.

This identifies the obstruction sharply enough to prevent an overclaim: the
recovered data define a valid finite real-even spectral triple in the basic
sense, but not a finite noncommutative spin manifold satisfying the strongest
orientability and Poincare-duality package.

## 3. Interpretation

The failure is not evidence against the (Y^{14}) algebra-selection result.
It says instead that the construction reproduces both an important success
and a familiar limitation of the classic spectral Standard Model. A stronger
paper would need one of the following:

- an enlarged or modified finite algebra for which the intersection pairing
  is nondegenerate;
- a modified representation on the right-lepton sector;
- a justified weakened, relative, twisted, or Morita-theoretic replacement of
  the strong axioms.

Adding generations alone cannot provide the repair.

## 4. Reproduction

Run

    python scripts/289_poincare_orientability_majorana_gate.py

The exact/numerical matrix audit returns (22) passes with no failures.

