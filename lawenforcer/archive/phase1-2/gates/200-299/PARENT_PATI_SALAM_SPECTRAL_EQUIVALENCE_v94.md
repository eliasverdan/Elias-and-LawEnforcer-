# Full parent Pati--Salam spectral equivalence

## Outcome

The complete \(Y^{14}\)-derived parent finite geometry is, up to basis order,
the finite Pati--Salam geometry used in the beyond-first-order spectral
action:

\[
 \mathcal A_{\rm PS}
 =M_4(\mathbb C)\oplus\mathbb H_L\oplus\mathbb H_R,
 \qquad \dim_{\mathbb C}\mathcal H_F=32.
\]

On the block order \(PL,PR,AL,AR\), both constructions use

\[
 \pi(m,q_L,q_R)=
 \operatorname{diag}\left(
 q_L\otimes1_4,\,
 q_R\otimes1_4,\,
 1_2\otimes m,\,
 1_2\otimes m
 \right),
\]

the same particle/CPT real structure, the same KO-six grading, and a seed
Dirac operator that satisfies first order only after restriction to the
Standard Model subalgebra.

Therefore

\[
 \boxed{\text{the generalized Pati--Salam fluctuation and scalar polynomial
 transfer to the \(Y^{14}\)-derived parent}.}
\]

This is an exact kinematical and action-level equivalence.  It must not be
strengthened into a claim that the transferred polynomial dynamically
selects the Standard Model vacuum; the full-field and global analysis in
SC297 shows that it does not on the tested one-generation branch.

## 1. Exact parent identification

The represented real algebra has dimension

\[
 32+4+4=40,
\]

is faithful and unital, and obeys order zero on the inherited \(32\)-state
module. The seed operator \(D_0\) is self-adjoint, real, and odd:

\[
 D_0^*=D_0,\qquad J_FD_0=D_0J_F,\qquad
 \{D_0,\gamma_F\}=0.
\]

For generic parent elements,

\[
 [[D_0,\pi(a)],\pi^o(b)]\ne0,
\]

whereas the same expression vanishes after restricting both arguments to
\(\mathcal A_{\rm SM}\). This is exactly the starting pattern of the spectral
Pati--Salam construction.

## 2. Full Majorana multiplet

On the full parent algebra, the represented self-adjoint Majorana one-forms
have a \(PR\)-to-\(AR\) block of real rank sixteen. Hence the fluctuation is a
complex eight-dimensional multiplet:

\[
 \Delta\in(2_R,1_L,4).
\]

The pointed neutrino direction used in the algebraic reduction is one
decomposable component of this field. Restricting to its two partial supports
leaves the complex singlet found in SC290; allowing the full parent algebra
restores the entire Pati--Salam orbit and makes spontaneous direction
selection possible.

## 3. Transfer of generalized fluctuations

Without first order, a gauge-covariant fluctuation has the form

\[
 D'=D_0+A^{(1)}+\widetilde A^{(1)}+A^{(2)}.
\]

All three fluctuation terms are algebraic expressions in
\((\pi,D_0,J_F)\). Under a unitary equivalence \(U\), each term is conjugated
by \(U\); consequently the spectrum of \(D'\), its spectral action, its scalar
potential, and its Hessian are unchanged.

The parent equivalence therefore transfers the Standard-Model-aligned
stationary configuration analyzed by Chamseddine, Connes, and van Suijlekom in
[Beyond the Spectral Standard Model: Emergence of Pati-Salam
Unification](https://arxiv.org/abs/1304.8050). Their decomposable
\(\Delta\)-configuration is the same orbit whose stabilizer was computed in
SC293.  Their Hessian test is restricted to the \(\Delta\) directions; it is
not a proof of a local minimum in the full \((\phi,\Delta,\Sigma)\) space.

## 4. Strength and limitation of the dynamical claim

What is established on the recovered parent data is:

- the full Pati--Salam scalar multiplet is present;
- a decomposable nonzero configuration has the Standard Model stabilizer;
- the complete generalized scalar polynomial transfers exactly;
- a nonempty parameter domain gives strict stability in the constrained
  aligned/\(\Delta\)-sector problem.

SC297 closes the previously open full-field and global checks negatively:

- the relevant cutoff moments and finite Dirac parameters are inputs;
- the cited illustrative point has an explicit \((\Sigma,\Delta)\) descent
  direction and is a saddle in the full fundamental-field space;
- the compact potential obeys a sum-of-squares bound whose reachable
  one-generation global minimum has \(H=0\) and \(SS^\dagger=\mu I_8\);
- the spectral polynomial and the separate relative-EFT/Wilson-sector
  construction have different configuration spaces and selection logic.

This spectral route is therefore an exact parent/action transfer and a useful
global obstruction, not a completed parallel breaking mechanism.  A viable
Majorana minimum would require an additional constraint or matched EFT term.
See `Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md`.

## 5. Reproduction

Run

    python scripts/294_parent_pati_salam_equivalence.py
    python scripts/297_y14_ps_potential_global_no_go.py

The parent equivalence and Majorana-multiplet audit returns \(25\) passes with
no failures.  The global-potential audit returns \(36\) passes with no
failures.

## 6. Cubic/profile existence refinement

The transferred field \(\Delta\in(2_R,1_L,4)\) is a genuine fundamental
Pati--Salam multiplet, but it is not itself an elementary Majorana cubic
carrier.  For \(R_R=(2_R,1_L,4)\), the triple product with one Delta contains
no singlet.  The allowed symmetric bilinear carrier is

\[
 \operatorname{Sym}^2(2,4)=(3,10)\oplus(1,6),
\]

and on the transferred Standard-Model-first-order seed it occurs as the
composite \(H\sim(k^R)^*\Delta\Delta\).  The corresponding fermion coupling
is therefore effectively quartic in fields, not an elementary boundary
cubic.  Making this carrier fundamental requires the generic-parent finite
Dirac branch and hence additional input.

Moreover, on the gauge-safe three-generation extension all one-forms
factorize with the pre-existing generation tensors.  No charged
generation-space scalar is dynamically generated.  Nonzero Delta stationary
points do exist, but the compact potential gives each a negative
\(S\)-direction Hessian eigenvalue \(-4\mu\); the reachable global minimum
has \(\Delta=0\).  Consequently the current parent calculus does not contain
the combined normalized cubic vertex and stable nonzero charged profile.
See `CUBIC_VERTEX_CHARGED_PROFILE_EXISTENCE_GATE_v94.md` and SC308.
