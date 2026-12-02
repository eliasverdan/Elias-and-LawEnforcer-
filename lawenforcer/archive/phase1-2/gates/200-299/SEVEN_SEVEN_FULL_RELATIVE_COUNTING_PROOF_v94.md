# Full versus relative spectral counting in the v94 `(7,7)` programme

**Date:** 2026-07-13  
**Status:** corrected theorem and proof; verified by scripts 210 and 211

## 1. Purpose

Three spectral objects had been conflated:

1. the absolute compactified `Y^14` Plancherel density;
2. the `S^3/T*` tower in the selected MM Schur channel;
3. the relative determinant obtained after cancelling the orthogonal fibre
   complement.

They have different Weyl laws and different convergence half-planes.  This
note separates them and corrects the factor-of-two error in the external
`T*` coefficient.

## 2. Exact `T*` multiplicities and the sign count

Let

\[
  m_0(j)=\frac1{24}\sum_{g\in T^*}\chi_j(g)
\]

be the multiplicity of the trivial `T*` representation in the spin-`j`
representation of `SU(2)`.  For the two signs of the Dirac spectrum on
`S^3/T*`,

\[
  d_k^+=(k+2)m_0(k/2),\qquad
  d_k^-=(k+1)m_0((k+1)/2).
\]

The multiplicity used in the Schur theorem is

\[
  d_k=d_k^++d_k^-
      =(k+2)m_0(k/2)+(k+1)m_0((k+1)/2).
\]

Thus `d_k` already contains both Dirac signs.  Its first values are

\[
  (d_0,\ldots,d_6)=(2,0,0,0,0,6,8).
\]

The Frobenius contribution is

\[
  d_k=\frac{(k+1)(k+2)}{12}+\delta_k,
\]

where the character correction has exact 24-window sum

\[
  \sum_{r=0}^{23}\delta_{24q+r}=-\frac{16}{3}.
\]

Consequently,

\[
  \sum_{k\le K}d_k=\frac{K^3}{36}+O(K^2).
\]

The former expression `sum 2 d_k ~ K^3/18` counted the two Dirac signs twice.

The independent phase-space calculation agrees.  Since

\[
  \operatorname{Vol}(S^3/T^*)=\frac{2\pi^2}{24},\qquad
  \operatorname{rank}S=2,\qquad \omega_3=\frac{4\pi}{3},
\]

the counting function of `|D_{S^3/T*}|` is

\[
  N_{\Sigma}(M)
  \sim
  \frac{\operatorname{rank}S\,\operatorname{Vol}(S^3/T^*)\,\omega_3}
       {(2\pi)^3}M^3
  =\frac1{36}M^3.
\]

The rank-two principal symbol already includes both signs; no further sign
factor is permitted.

## 3. External Schur-channel zeta density

After integrating the continuous ultrastatic time frequency, a positive mass
`M_k` contributes

\[
  \int_{\mathbb R}\frac{d\omega}{2\pi}
  (\omega^2+M_k^2)^{-s}
  =\frac{\sqrt\pi}{2\pi}
   \frac{\Gamma(s-\tfrac12)}{\Gamma(s)}M_k^{1-2s}.
\]

For the Schur block,

\[
  M_k^2=\lambda_k^2+c_k^2,\qquad
  \lambda_k=k+\frac32,\qquad c_k^2=O(k^{-4}).
\]

Because `d_k=O(k^2)`, the unperturbed external summand is

\[
  d_k\lambda_k^{1-2s}=O(k^{3-2\Re s}).
\]

Hence the external zeta density converges absolutely exactly for

\[
  \Re s>2,
\]

and is logarithmically divergent at `s=2`.  Its leading counting constant is
`1/36`; the residue of the time-integrated density is the time prefactor at
`s=2` times `1/24`, because `Res_{s=2} zeta(2s-3)=1/2`.

This is an honest four-dimensional statement about
`R_tau x S^3/T*`.  It is not yet an absolute statement about `Y^14`.

## 4. Relative Schur zeta and determinant

The theorem `thm:y14-schur-heat-kernel` selects a partial isometry from the
external eigenspace into the MM normal zero-mode channel.  It states that the
orthogonal complement cancels in the determinant ratio.  Therefore its
natural object is

\[
  \Delta\zeta_{\rm Schur}(s)
  =C(s)\sum_k d_k
   \left[(\lambda_k^2+c_k^2)^{(1-2s)/2}
               -(\lambda_k^2)^{(1-2s)/2}\right].
\]

Let `a=(1-2s)/2`.  The mean-value expansion gives

\[
  (\lambda_k^2+c_k^2)^a-(\lambda_k^2)^a
  =a\,c_k^2\lambda_k^{2a-2}(1+o(1)).
\]

Multiplying by `d_k=O(k^2)` and `c_k^2=O(k^-4)` yields

\[
  d_k\left[(\lambda_k^2+c_k^2)^a-(\lambda_k^2)^a\right]
  =O(k^{-3-2\Re s}).
\]

Thus

\[
  \Delta\zeta_{\rm Schur}(s)
  \quad\hbox{converges absolutely for}\quad \Re s>-1.
\]

At the determinant point,

\[
  d_k\log\left(1+\frac{c_k^2}{\lambda_k^2}\right)
  =O(k^2k^{-4}k^{-2})=O(k^{-4}),
\]

so the determinant ratio is absolutely convergent.  This is precisely why
the relative determinant can be rigorous even when the absolute fibre trace
requires a separate construction.

## 5. Absolute compactified `Y^14` trace

At the vacuum the manuscript proves

\[
  D_Y^2=D_X^2\otimes 1+1\otimes D_F^2,
\]

and therefore

\[
  \operatorname{Tr}e^{-tD_Y^2}
  =\operatorname{Tr}_X e^{-tD_X^2}\,
   \operatorname{Tr}_F e^{-tD_F^2}.
\]

The compact spatial base has dimension three:

\[
  H_{\Sigma}(t)\sim A_{\Sigma}t^{-3/2}.
\]

The manuscript's Plancherel appendix gives dimension nine for the traceless
Riemannian fibre `SL(4,R)/SO(4)`:

\[
  H_{F,0}(t)\sim A_Ft^{-9/2}.
\]

The separately rotated/compactified conformal fibre direction contributes

\[
  H_{\rm conf}(t)\sim A_{\rm conf}t^{-1/2}.
\]

Therefore the spatial Plancherel heat density has

\[
  H_{\rm spatial}(t)
  \sim A_{\Sigma}A_FA_{\rm conf}\,t^{-13/2},
\]

equivalently, as a continuous counting density,

\[
  N_{\rm spatial}(M)\sim C_{13}M^{13}.
\]

The continuous ultrastatic time density supplies one further `t^-1/2`, so

\[
  H_{Y,\text{per unit time}}(t)\sim A_Yt^{-7}.
\]

Its Mellin transform initially converges for

\[
  \Re s>7,
\]

with leading absolute pole at `s=7`.  This is the full compactified Plancherel
density law required by WP-7.7A.  It is not an ordinary discrete counting law
on the unquotiented noncompact fibre; script 224 supplies that correction.

If the internal spectrum is explicitly truncated to finitely many zero modes,
then the remaining absolute theory is effectively four-dimensional and has
the external pole at `s=2`.  That is a legitimate effective theory, but it is
an additional dimensional-reduction assumption and must not be identified
with the full `Y^14` spectral action.

## 6. Corrected status

- **Closed exactly:** `T*` character multiplicities; external Weyl constant
  `1/36`; external half-plane `Re s>2`; relative Schur half-plane `Re s>-1`;
  determinant summability `O(k^-4)`.
- **Established as a Plancherel density from the manuscript's product
  geometry:** full spatial exponent 13 and full per-unit-time half-plane
  `Re s>7`; not an ordinary compact-resolvent Hilbert trace on the unquotiented
  fibre (script 224).  Script 225 realizes this exactly as a semifinite trace
  for the committed scalar-spherical sector; the full spinor K-type trace
  normalization remains open.
- **Coefficient formula (script 212):** in the committed Plancherel
  normalisation, for a conformal circle,
  `C_13=A0F L_conf/(19459440 pi^(7/2))` and
  `Res_7=A0F L_conf/(26542080 pi^(7/2))`.
- **Closed subsequently on the conditional compact-resolvent branch (script
  213):** essential self-adjointness, the exact
  `1/epsilon` resolvent bound, and the Feynman complex-power density for the
  frozen ultrastatic compactified vacuum operator.
- **Still open:** choosing and normalising the conformal compactification/state
  and fibre-spin multiplicity; promotion of the script-216 transported Wick
  calculus through the script-217 APS domain ledger to the actual full bundle;
  script 218 removes the spectral-section family-index obstruction on each
  Wick path but leaves the missing full tangential blocks, endpoint spectral
  flow and holomorphic trivialization open; script 219 computes the exact
  product-collar bulk correction and its conjugate cancellation, leaving the
  high-energy full-13D Dirichlet-to-Neumann symbol audit open; script 220 proves
  that a finite-packet mismatch is a Fredholm determinant but a generic
  full-boundary mismatch of order `0` or `-1` is not trace class; script 222
  proves that exact complete-collar conjugation would cancel all symbols, but
  that principal-symbol agreement leaves twelve further layers and the
  unwritten conformal/fibre-spin blocks did not yet supply the intertwiner;
  script 223 subsequently constructs the post-GHP Clifford/collar intertwiner
  and closes the formal high-energy branch, leaving the actual compactified
  self-adjoint domain and low-energy crossing packet open;
  and the semifinite promotion of the noncompact Plancherel fibre density
  isolated by script 224.

## 7. Verification

- `scripts/210_actual_counting_law_weyl.py`: corrected external/relative
  Schur-channel calculation, 16/16 PASS.
- `scripts/211_full_relative_counting_proof.py`: independent exact sign-count,
  half-plane, product-heat, and manuscript-scope audit, 22/22 PASS.
- `scripts/213_ultrastatic_feynman_operator.py`: frozen-vacuum operator,
  resolvent, complex-power, residue, and Schatten-target audit, 21/21 PASS.
- `scripts/212_full_leading_coefficient.py`: exact product coefficient and
  `s=7` residue formula in the manuscript's normalization, 18/18 PASS.
- `scripts/224_plancherel_compact_resolvent_obstruction.py`: ordinary
  noncompactness, Plancherel-density interpretation and semifinite fork.
- `scripts/225_semifinite_plancherel_promotion.py`: scalar-spherical
  semifinite trace, `tau`-compact resolvent, beta identity and APS criterion.
