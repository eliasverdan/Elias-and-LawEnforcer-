# Finite one-forms and the status of non-Wilson breaking

## Outcome

The Majorana datum performs two different jobs on the two sides of the
first-order equalizer:

\[
 \begin{array}{c|c|c|c}
 \text{algebra}&[D_M,\mathcal A]&
 \dim_{\mathbb R}\Omega^1_{D,\mathrm{sa}}&
 \text{ordinary first order}\\ \hline
 \mathcal A_N&\ne0&6&\text{fails}\\
 \mathcal A_{\rm SM}&=0&4&\text{holds}
 \end{array}
\]

For the reduced Standard Model triple, the four real scalar directions are
exactly one complex electroweak Higgs doublet. The Majorana block commutes
with the algebra and contributes no singlet inner fluctuation. For the
pointed pre-equalizer algebra, two further real directions form a complex
Majorana singlet, but a nonzero Majorana block violates the ordinary
first-order condition.

Hence

\[
 \boxed{\text{algebra selection is proved; dynamical PS-to-SM breaking is not.}}
\]

## 1. Reduced Standard Model calculus

Let

\[
 \mathcal A_{\rm SM}=\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C)
\]

act on the inherited (32)-state one-family module, and let
(D_F=D_Y+D_M) contain generic colour-preserving Dirac Yukawa entries and a
right-neutrino Majorana block. Direct calculation gives

\[
 [D_M,\pi(\mathcal A_{\rm SM})]=0.
\]

Consequently (D_M) does not enlarge the represented one-form space. The
self-adjoint part of the real one-form calculus, after real-structure
completion (A+J_FAJ_F^{-1}), has real dimension four and no
particle--antiparticle Majorana channel. These four directions are the usual
complex (SU(2)_L) Higgs doublet.

The word *real* is essential. The finite algebra contains a quaternionic
summand and is a real star algebra. Artificially complexifying its one-form
span doubles the operator count and spuriously produces eight directions.

## 2. Pointed pre-equalizer calculus

Before identifying the two complex actions,

\[
 \mathcal A_N=M_3(\mathbb C)\oplus\mathbb C_\ell
 \oplus\mathbb H_L\oplus\mathbb C_R.
\]

Now

\[
 [D_M,\pi(\mathcal A_N)]\ne0,
\]

and the completed self-adjoint one-form space has real dimension six. Its two
additional directions occupy the right-neutrino Majorana channel and combine
as a complex singlet. However,

\[
 [[D_M,\pi(a)],\pi^o(b)]\ne0
\]

for generic (a,b\in\mathcal A_N). The same noncommutation that creates the
candidate order parameter therefore places this parent theory in a
beyond-first-order, twisted, or otherwise generalized spectral framework.

## 3. Consequence for the two (Y^{14}) reduction routes

The non-Wilson Majorana route does not compete with the earlier Wilson or
relative-EFT construction as an already completed physical breaking
mechanism.

- It gives a sharper algebraic result: the Standard Model spectral algebra is
  the unique maximal first-order equalizer selected by the pointed Majorana
  support.
- It does not by itself give a vacuum solution, scalar potential, or mass
  spectrum that spontaneously breaks Pati--Salam.
- A dynamical realization is possible only before equalization, precisely
  where ordinary first order fails and the generalized Pati--Salam spectral
  calculus must be developed. SC294 transfers that calculus, while SC297
  shows that its unmodified one-generation scalar potential does not select
  the desired Majorana orbit globally and that the published illustrative
  point is a full-field saddle.

The two routes are therefore parallel only at the level of symmetry pattern.
They are not redundant derivations of the same dynamical mechanism.

## 4. Reproduction

Run

    python scripts/290_finite_one_form_majorana_fluctuation.py
    python scripts/297_y14_ps_potential_global_no_go.py

The one-form audit returns (16) passes with no failures; the scalar/global
audit returns (36) passes with no failures.
