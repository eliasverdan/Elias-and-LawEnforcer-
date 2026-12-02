# Three-generation finite-triple extension

## Outcome

The recovered one-family module extends consistently to

\[
 \mathcal H_F^{(3)}=\mathcal H_F^{(1)}\otimes\mathbb C^3,
 \qquad \dim_{\mathbb C}\mathcal H_F^{(3)}=96,
\]

with the finite algebra acting trivially on the generation factor. The most
general colour-preserving Dirac data consist of four arbitrary complex
\(3\times3\) matrices

\[
 M_u,\quad M_d,\quad M_\nu,\quad M_e,
\]

and the Majorana datum is a complex symmetric \(3\times3\) matrix
\(M_R=M_R^T\).

The complete mixed operator obeys self-adjointness, KO-six reality, oddness,
order zero, and ordinary first order. Noncommuting quark and lepton mass
matrices allow nontrivial CKM and PMNS mixing. The reduced real one-form
calculus still has only four self-adjoint scalar directions: one complex
Higgs doublet.

Thus

\[
 \boxed{\text{three-generation flavour is admitted, but not predicted}.}
\]

## 1. What is established

On the \(96\)-state module,

\[
 J_F^2=1,\qquad J_F\gamma_F=-\gamma_FJ_F,\qquad
 J_FD_F=D_FJ_F,\qquad \{D_F,\gamma_F\}=0.
\]

An exhaustive real-basis calculation also gives

\[
 [\pi(a),\pi^o(b)]=0,\qquad
 [[D_F,\pi(a)],\pi^o(b)]=0.
\]

The symmetry of \(M_R\) is not optional: replacing it by a nonsymmetric
matrix violates \(J_FD_F=D_FJ_F\).

## 2. Flavour and scalar content

The algebra is represented as

\[
 \pi_F^{(3)}(a)=\pi_F^{(1)}(a)\otimes1_3.
\]

Therefore generation endomorphisms commute with the algebra, while the
finite Dirac operator may contain arbitrary matrices on generation space.
For explicit noncommuting choices,

\[
 [M_uM_u^*,M_dM_d^*]\ne0,\qquad
 [M_\nu M_\nu^*,M_eM_e^*]\ne0,
\]

so both quark and lepton mixing are genuinely present.

Despite this mixing, the represented particle one-form space has raw real
rank eight and self-adjoint real rank four. Generation matrices remain fixed
Yukawa coefficients multiplying a common Higgs doublet; they do not produce
additional scalar multiplets.

## 3. What remains external

The construction does not explain:

- why the multiplicity is exactly three;
- the spectra of the four Dirac matrices;
- CKM and PMNS angles or phases;
- the eigenvalues and scale of \(M_R\).

Likewise, the ordinary intersection form is simply multiplied by three and
retains rank two. Generation replication does not repair Poincare duality.

## 4. Reproduction

Run

    python scripts/291_three_generation_finite_triple.py

The audit returns \(24\) passes with no failures.
