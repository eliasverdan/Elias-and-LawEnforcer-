# Gate 6 Pati--Salam matching recovery (SC263)

## Result

The existing Pati--Salam calculation does **not** close the physical matching
part of Gate 6.  The group embedding is sound, but the claimed numerical
threshold is not yet the coefficient of a named operator in a renormalized
background-field effective action.  Four independent obstructions remain:

1. the loop-corrected matching problem has two independent splittings, not the
   single parameter used in the published rho formula;
2. the instanton number is evaluated with a retired coupling and changes by a
   factor greater than five at the active (M_3) coupling;
3. the object inserted as the instanton determinant is a Wilson-line Casimir
   vacuum energy, while the required instanton fluctuation determinant and
   background-(F^2) projection have not been computed;
4. the perturbative KK threshold is logarithmically divergent under a sharp
   sum, so choosing zeta continuation fixes a prescription rather than a
   physical finite threshold.

This is a negative closure result.  It does not invalidate the Pati--Salam
tree-level matching identities or the discrete Wilson-line construction.

## 1. The correct matching coordinates

Write, at the matching surface,

\[
 a_4=\alpha_4^{-1},\qquad
 \Delta_L=\alpha_{2L}^{-1}-a_4,\qquad
 \Delta_R=\alpha_{2R}^{-1}-a_4.
\]

The exact group-theoretic embedding then gives

\[
 \alpha_3^{-1}=a_4,\qquad
 \alpha_2^{-1}=a_4+\Delta_L,\qquad
 \alpha_1^{-1}=a_4+\frac25\Delta_R.
\]

Consequently the general one-loop ratio is

\[
 \rho=
 \frac{\Delta_L+\frac{b_2-b_3}{2\pi}t}
 {-\Delta_L+\frac25\Delta_R+\frac{b_1-b_2}{2\pi}t}.
\]

The paper's denominator (-3\Delta/5) follows only after imposing
(\Delta_L=\Delta_R=\Delta).

That equality is valid for the unbroken, parity-symmetric parent running.  It
is not protected across the selected Wilson threshold: the selected holonomy
has (W_L=I) and
(W_R=\operatorname{diag}(\omega,\omega^2)).  Any threshold sensitive to the
Wilson background may therefore distinguish (L) from (R).  A physical
matching calculation must produce both coefficients.

## 2. The claimed SU(2) correction is assigned to the wrong support

The selected flat representation is stated to factor through

\[
 T^*/Q_8\simeq\mathbb Z_3,
\]

and the paper explicitly proves that (Q_8) acts trivially on the selected
gauge module.  The later claim that an SU(2) fractional instanton is generated
"from (Q_8) elements" is therefore incompatible with that selected
representation.

Moreover (W_L=I), so there is no selected nontrivial fractional Wilson
sector in (mathrm{SU}(2)_L).  The nontrivial (mathbb Z_3) holonomy is in
(mathrm{SU}(2)_R).  Such a contribution would modify (Delta_R), not the
paper's defined
(Delta=\alpha_{2L}^{-1}-\alpha_4^{-1}).  It cannot be described as merely
"reducing Delta" inside the one-parameter formula.

## 3. Active-scale propagation of the paper's instanton ansatz

The proposition uses

\[
 |\delta\alpha_4^{-1}|=
 4\pi N_{\rm eff}
 \left(\frac{S}{2\pi}\right)^2 e^{-S}D,
 \qquad N_{\rm eff}=16,
 \qquad D=e^{-977/1944}=0.6050.
\]

At the retired value (S=9.63), this gives approximately (0.0189), the
published number.  But the same proposition states that the active threshold
coupling is (g(M_3)=0.663), hence

\[
 S(M_3)=\frac{8\pi^2}{24g^2}=7.486,
 \qquad
 |\delta\alpha_4^{-1}(M_3)|=0.0967.
\]

The enhancement is (5.1\).  Replacing the hard-coded SC198 value
(-0.017) by the active value gives, even within the same ansatz,

\[
 \delta_{\rm split}+\delta_{\rm inst}
 \simeq 0.0174-0.0967=-0.0793,
\]

outside the reported (0.00\pm0.05) band.  This does not establish that
(-0.0967) is physical; it establishes that the old cancellation is not even
self-consistent under the paper's active scale.

## 4. Vacuum energy is not yet a gauge-kinetic matching coefficient

For a gauge threshold one needs the coefficient of the local background
operator

\[
 \Gamma_{\rm match}[\bar A]\supset
 \frac14\,\delta(g^{-2})\int \!\operatorname{tr}\bar F_{\mu\nu}\bar F^{\mu\nu}.
\]

Equivalently, one must compute the properly gauge-fixed instanton fluctuation
determinant in a slowly varying background and project the two-background-field
vertex (or the (F^2) term) after zero-mode, ghost, and collective-coordinate
normalization.  The current proposition instead sets

\[
 \ln D\approx -V_{\rm dim},
\]

where (V_{\rm dim}) is explicitly a Casimir vacuum-energy difference between
flat Wilson sectors.  No background-field two-point function or (F^2)
projection is supplied.

This distinction is also admitted internally by SC197: the true
(T^*)-equivariant relative Casimir is a "DIFFERENT OBJECT" from the committed
shifted-tower proxy, and the proxy's absolute normalization is "anchored, not
derived."  Thus (D=0.6050) is model-exact inside the shifted-tower ansatz,
not a derived instanton fluctuation determinant.

The operator-level criterion is standard: a gauge coupling is read from the
proper background-field effective vertices, not from a zero-background vacuum
number.  See Becchi and Collina's construction of the gauge-invariant
background effective action and Bianchi--Morales--Wen for an explicit example
where instanton effects are derived as coefficients of definite operators in
an effective action.

## 5. Perturbative tower

SC198 finds a logarithmically divergent sharp KK sum, rejects it, and freezes a
zeta-regularized central value by in-framework precedent.  A zeta continuation
can define a spectral quantity, but a divergent gauge-kinetic sum requires a
local (F^2) counterterm and a renormalization condition.  Until the UV theory
or a measured matching datum fixes that finite term, (+0.0174) is not a
scheme-independent Wilson coefficient.

The same applies to the vector fork that SC198 removes through
"PS-symmetric bookkeeping."  Physical matching must use the actual active
heavy spectrum and its gauge-fixed Hessian; beta-function bookkeeping alone
does not replace that spectrum.

## 6. What would close this part of Gate 6

The minimum complete calculation is:

1. define the renormalized background-field 1PI action on both sides of
   (M_3), in one declared scheme and gauge;
2. enumerate the actual heavy scalar, vector, Goldstone, ghost, and fermion
   spectrum in the selected (W_L=I, W_R\ne I) vacuum;
3. compute and match the three gauge two-point vertices, yielding
   (Delta_L) and (Delta_R) separately;
4. if instantons are retained, construct the actual fractional-instanton
   fluctuation operators and collective-coordinate measure in each supported
   gauge factor, then extract their background-(F^2) coefficients;
5. introduce the required local gauge-kinetic counterterms and demonstrate
   renormalization-scale, regulator, and gauge-parameter independence of a
   named low-energy observable.

Without those data, the consistent EFT treatment is to regard
(Delta_L(M_3)) and (Delta_R(M_3)) as independent measured matching
parameters.

## Verdict

**The PS recovery route remains open.**  Its discrete geometry is useful, but
the numerical cancellation (0.00\pm0.05) is not a physical matching result.
The Gate 6 obstruction is now sharper: closing it requires two renormalized
gauge thresholds and an operator-level instanton calculation, not a choice of
sign or a more accurate evaluation of the existing Casimir number.

## References

- [Becchi--Collina, gauge-invariant background effective action](https://arxiv.org/abs/hep-th/9907092)
- [Bianchi--Morales--Wen, instanton corrections to definite effective-action operators](https://arxiv.org/abs/1508.00554)
- [Schaefer--Shuryak, *Instantons in QCD*](https://arxiv.org/abs/hep-ph/9610451)

## Reproduction

```powershell
python scripts/263_ps_matching_physical_audit.py
```
