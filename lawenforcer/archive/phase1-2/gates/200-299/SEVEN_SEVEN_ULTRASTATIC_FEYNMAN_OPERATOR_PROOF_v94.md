> # PARTLY STALE — conditional on an unsupplied hypothesis (sc224)
> **Withdrawn:** the reading of these formulas as ordinary Hilbert traces.
> Compactifying the conformal line alone does not compactify the remaining
> `SL(4,R)/SO(4)` fibre, so for the unquotiented geometry they are
> Plancherel/semifinite density *targets*. **Stands:** the theorem as stated,
> conditional on the compact-resolvent operator it assumes; 21/21 verified.
> **Successor:** `SEVEN_SEVEN_PLANCHEREL_RESOLVENT_OBSTRUCTION_v94.md`.

# Ultrastatic Feynman operator theorem: compact-resolvent branch

> **sc224 correction (2026-07-14).**  This theorem is conditional on the
> compact-resolvent operator assumed below.  Compactifying the conformal line
> alone does not compactify the remaining `SL(4,R)/SO(4)` fibre.  For the
> unquotiented geometry, its formulas are Plancherel/semifinite density targets,
> not ordinary Hilbert traces.  See
> `SEVEN_SEVEN_PLANCHEREL_RESOLVENT_OBSTRUCTION_v94.md`.

**Date:** 2026-07-13  
**Verification:** `scripts/213_ultrastatic_feynman_operator.py`, 21/21 PASS

## 1. Hypotheses and object

Let `H_sp` be the Hilbert space of an additionally compact or compact-quotient
GHP-rotated spatial bundle.  Let

\[
  A=A_{\mathrm{GHP}}\ge m^2>0
\]

be its smooth elliptic spatial square, with the self-adjoint realization fixed
by the compactification (or a self-adjoint APS realization when a boundary is
present).  Then `A` has compact resolvent.  The corrected full Weyl law is

\[
  N_A(\Lambda^2)=O(\Lambda^{13}).
\]

On

\[
  \mathcal H=L^2(\mathbb R_t)\widehat\otimes H_{\rm sp}
\]

define the ultrastatic Lorentzian square

\[
  P=\partial_t^2\otimes1+1\otimes A.
\]

After Fourier transformation in time, `P` is multiplication by
`A-omega^2`.

## 2. Essential self-adjointness

The operators `partial_t^2 tensor 1` and `1 tensor A` are self-adjoint and
their spectral projections commute because they act on different tensor
factors.  The joint spectral theorem therefore defines the self-adjoint sum

\[
  \overline P
  =\int_{\mathbb R\times\operatorname{spec}A}
     (\lambda-\omega^2)\,dE_t(\omega)dE_A(\lambda)
\]

with domain

\[
  \operatorname{Dom}\overline P
  =\left\{u:\int|\lambda-\omega^2|^2
                 d\langle E_tE_Au,u\rangle<\infty\right\}.
\]

The algebraic tensor product of a core for `partial_t^2` and a core for `A`
is a core for the joint sum.  Thus `P` is essentially self-adjoint on the
smooth compactly supported tensor core.

For every `epsilon>0`, the spectral theorem gives the exact estimate

\[
  \|(\overline P-i\epsilon)^{-1}\|
  =\sup_{x\in\operatorname{spec}\overline P}|x-i\epsilon|^{-1}
  \le\epsilon^{-1}.
\]

This estimate cannot be uniform as `epsilon` tends to zero: at each mass shell
`omega^2=lambda_j` the multiplier has magnitude `1/epsilon`.  The Feynman
inverse is therefore not a bounded inverse on unweighted `L2`.  It is the
distributional/weighted boundary value

\[
  (\overline P-i0)^{-1}
  =\lim_{\epsilon\downarrow0}(\overline P-i\epsilon)^{-1},
\]

as in the static-spacetime limiting-absorption theorem of
Dereziński--Siemssen.  This distinction is load-bearing.

## 3. Complex-power trace density

Let `lambda_j` be the eigenvalues of `A`.  For `Re s>7`, positivity and the
full Weyl law justify Tonelli/Fubini.  The Euclidean density per unit time is

\[
\begin{aligned}
  \zeta_E(s)
  &=\sum_j\int_{\mathbb R}\frac{d\omega}{2\pi}
       (\omega^2+\lambda_j)^{-s}\\
  &=\frac{\Gamma(s-\tfrac12)}{2\sqrt\pi\,\Gamma(s)}
       \operatorname{Tr}A^{1/2-s}.
\end{aligned}
\]

Indeed `lambda_j` grows as `j^(2/13)`, so the last summand behaves as

\[
  j^{(1-2\Re s)/13},
\]

which is summable exactly for `Re s>7`.

For every positive spatial mode the Feynman contour rotation is unobstructed,
and script 199 proves the mode identity.  Absolute summability permits the
sum and contour integral to be interchanged, hence

\[
  \zeta_F(s)=i\,\zeta_E(s),\qquad \Re s>7.
\]

This is an operator-level density statement, not a literal Lorentzian heat
trace of an operator unbounded below.

## 4. Leading residue

If

\[
  \operatorname{Tr}e^{-tA}\sim A_{13}t^{-13/2},
\]

then the Euclidean time density supplies `1/sqrt(4 pi t)`, so

\[
  \operatorname*{Res}_{s=7}\zeta_E(s)
  =\frac{A_{13}}{\sqrt{4\pi}\,\Gamma(7)},
  \qquad
  \operatorname*{Res}_{s=7}\zeta_F(s)
  =i\frac{A_{13}}{\sqrt{4\pi}\,\Gamma(7)}.
\]

Substitution of script 212's circle coefficient gives

\[
  \operatorname*{Res}_{s=7}\zeta_F(s)
  =i\frac{A_0^F L_{\rm conf}}
          {26542080\pi^{7/2}}.
\]

## 5. Perturbations and exact remaining boundary

For a time-independent symmetric spatial form perturbation `B` that is
infinitesimally form-bounded relative to `A`, KLMN/Kato--Rellich gives a
self-adjoint lower-bounded `A+B`; the same joint-spectral proof applies.  The
second resolvent identity is

\[
  R_B(z)-R_0(z)=-R_B(z)BR_0(z).
\]

For a first-order `B`, spatial pseudodifferential bookkeeping gives order
`-2+1-2=-3`, hence a spatial Schatten threshold `S_p` for `p>13/3`.

The general off-vacuum family in scripts 206--208 is more difficult: after
the forced Wick/GHP phases it can be non-self-adjoint and sectorial.  The
self-adjoint spectral theorem above does not apply to that whole family.
Script 214 proves that even a normal conjugate pair with the existing common
Agmon bound requires opposite real-frequency Wick rotations.  Thus the next
theorem needs either a uniform positive symmetrizer reducing the family to the
self-adjoint case, or an explicitly transported Wick polarization with its own
path-independence and trace-ideal proof.

## 6. Status

- **Closed:** operator-level essential self-adjointness and Feynman
  complex-power density for the frozen ultrastatic compactified vacuum,
  conditional on the stated self-adjoint spatial compactification.
- **Not claimed:** a bounded unweighted-`L2` Feynman inverse at `epsilon=0`.
- **Corrected open fork (script 214):** uniform quasi-self-adjointness versus a
  separately defined transported Wick polarization for the off-vacuum family;
  the choice/normalisation of the conformal compactification state; and the
  absolute non-compact physical fibre.
- **Subsequent resolution (scripts 215--216):** the allowed collision block
  obstructs the symmetrizer route, while the fixed-cut transported Wick density
  is constructed abstractly.  Its actual-bundle APS promotion and conformal
  normalization remain open.
