# Physical Gate-6 boundary matching gate (v94)

**Gate:** 339  
**Date:** 2026-07-20  
**Verification:** scripts/339_physical_gate6_boundary_matching.py

## Executive verdict

The completed boundary EFT sharpens Gate 6 but does not close predictive matching.

What can now be matched exactly is the tree-level two-mediator Schur complement. It supplies a rank-two negative-semidefinite threshold matrix for scalar, ALE and gauge-completed fermion currents, with all cross terms tied to their self-terms. The two mediators are gauge singlets, so they contribute no direct one-loop gauge beta-function coefficient. The nondynamical oriented spurion likewise has no determinant.

What still cannot be computed is the finite threshold from the broken Pati--Salam vectors, their Goldstones and ghosts, the heavy scalar carriers, the Wilson/KK tower and the coupled ALE sector. The workspace does not contain one above-\(M_3\) gauge-fixed action or its complete heavy/light Hessian. Spectral locations, Casimir energies and relative determinants do not determine the background-\(F^2\), four-Higgs or light-fermion 1PI vertices.

The gauge interface has exactly two nonuniversal combinations:

\[
 D_L=\alpha_2^{-1}-\alpha_3^{-1},
 \qquad
 D_R=\frac53\left(\alpha_1^{-1}-\alpha_3^{-1}\right).
\]

Their logarithmic matching-scale slopes are fixed once the actual heavy representations and masses are declared. Their finite constants are not fixed by the present programme. Thus G6-C remains closed as a consistent EFT and G6-P remains open.

## 1. Matching functional

Split the fields into light fields \(\ell\) retained below \(M_3\) and heavy fields \(H\). For a specified UV action, background gauge, domains and renormalization prescription, the matching functional is

\[
 \Gamma_{\rm match}[\ell;\mu]
 =\Gamma_{\rm UV}^{1{\rm PI}}[\ell,H_c(\ell);\mu]
  -\Gamma_{\rm EFT}^{1{\rm PI}}[\ell;\mu].
\]

At one loop,

\[
 \Gamma_{\rm UV}^{1{\rm PI}}
 =S_{\rm UV}[\ell,H_c]
 +\frac12\operatorname{STr}\log\mathcal H_H[\ell]
 +\Gamma_{\rm Jac}+\Gamma_{\rm ct}.
\]

The super-Hessian \(\mathcal H_H\) must include:

- transverse and longitudinal broken Pati--Salam vectors;
- Goldstones, Faddeev--Popov ghosts and any Nielsen--Kallosh/Jacobian factors required by the chosen gauge;
- every heavy scalar carrier and its mixing with light Higgs fields;
- heavy fermion, Wilson and KK blocks;
- ALE/quiver modes retained at the interface;
- the two boundary mediators if they are integrated out at or above \(M_3\);
- the actual APS/relative domains and boundary conditions.

Without this object, one cannot extract finite coefficients by expanding a different determinant.

## 2. Tree Pati--Salam matching

With the standard normalized embedding

\[
 Y=T_{3R}+\frac{B-L}{2},
\]

the tree identities are

\[
 \alpha_3^{-1}=\alpha_4^{-1},
 \qquad
 \alpha_2^{-1}=\alpha_L^{-1},
\]

and

\[
 \alpha_1^{-1}
 =\frac35\alpha_R^{-1}
  +\frac25\alpha_4^{-1}.
\]

Consequently

\[
 D_L=\alpha_L^{-1}-\alpha_4^{-1},
 \qquad
 D_R=\alpha_R^{-1}-\alpha_4^{-1}.
\]

The linear map from \((\alpha_1^{-1},\alpha_2^{-1},\alpha_3^{-1})\) to \((D_L,D_R)\) has rank two and kernel \(\operatorname{span}(1,1,1)\). Thus one universal shift of all inverse couplings is invisible, while two nonuniversal thresholds remain.

The old one-number Pati--Salam cancellation was therefore underdetermined even before its determinant and instanton problems are considered.

## 3. One-loop form and scheme-independent content

For a complete heavy spectrum,

\[
 D_I(\mu)
 =D_I^{\rm tree}
 +\frac{1}{2\pi}\sum_h b_I^{(h)}
   \log\frac{M_h}{\mu}
 +F_I^{\rm match},
 \qquad I=L,R.
\]

Here \(b_I^{(h)}\) is obtained from the background-field \(F^2\) coefficient of the full gauge-completed heavy block. The following content is independent of a universal coupling redefinition:

1. the two-dimensional quotient represented by \((D_L,D_R)\);
2. the logarithmic slopes
   \[
   \frac{dD_I}{d\log\mu}
   =-\frac{1}{2\pi}\Delta b_I;
   \]
3. matching-scale cancellation between thresholds and EFT running at the retained loop order;
4. physical on-shell or otherwise fully specified 1PI amplitudes.

The separate finite constants \(F_I^{\rm match}\) are not scheme independent until the UV and EFT schemes, operator bases and renormalization conditions are fixed. Taking a difference of couplings removes universal shifts, not arbitrary nonuniversal finite counterterms.

## 4. Exact mediator matching

Collect every light scalar, ALE and gauge-completed fermion current into \(J_i\), and write

\[
 J_A=L_{Ai}J_i.
\]

Eliminating the two positive mediators gives

\[
 \Delta C_{ij}^{\rm tree}
 =-\left[L^T(M^2)^{-1}L\right]_{ij}.
\]

Therefore:

- \(-\Delta C^{\rm tree}\) is positive semidefinite;
- its rank is at most two;
- it has rank two exactly when the two source rows of \(L\) are independent;
- every \(2\times2\) minor across currents factorizes accordingly;
- cross and self coefficients cannot be fitted independently.

In the sparse vacuum channels,

\[
 c_S=-\frac{g_{S,z}h_z}{M_z^2},
 \qquad
 c_6=-\frac{g_{6,ss}h_{ss}}{M_{ss}^2},
\]

and the complete quartic threshold is already encoded in

\[
 K_{\rm EFT}=K_0-L^T(M^2)^{-1}L.
\]

For fermions, tree elimination produces current-current and fermion-current operators. A renormalizable Yukawa correction appears only after an allowed scalar/ALE current obtains a declared background expectation value:

\[
 \Delta Y_f
 =-y_{fA}(M^2)^{-1}_{AB}h_B\langle Q_B\rangle.
\]

Neither \(\langle Q_B\rangle\) nor a mediator expectation value is generated by the bare calculation. It must be solved from the completed stable potential or supplied as boundary data.

## 5. Threshold inventory

| Heavy sector | Direct gauge threshold | Scalar/Yukawa threshold | Current status |
|---|---|---|---|
| Broken \(SU(4)/[SU(3)\times U(1)]\) vectors | Yes | Yes through gauge interactions | Spectrum fragments exist; full gauge-completed Hessian absent |
| Broken \(SU(2)_R/U(1)\) vectors, if active at the interface | Yes | Yes | Complete active-field action absent |
| Goldstones and ghosts | Required for gauge-independent vector result | Indirect | Not assembled with vectors |
| \(H_{15},\Delta\) and other heavy scalar carriers | Yes if charged | Yes | Mass/mixing Hessian not fixed |
| Wilson/KK towers | Yes | Yes | Spectral locations are known only in selected blocks; finite 1PI vertices absent |
| ALE/quiver normal modes | No direct Standard Model charge in the retained aggregate channels | Yes through matched portals | Bare portal/QQ kernel zero; mediator portal is new data |
| \(\sigma_z,\sigma_{ss}\) | No direct one-loop contribution: gauge singlets | Exact tree Schur term; loop effects through their couplings | Constructed EFT, parameters free |
| Oriented \(\xi X\) spurion | None | Zero-order Yukawa coefficient | Nondynamical new boundary datum |

## 6. Why the earlier determinant numbers do not close this gate

A vacuum-energy determinant extracts the coefficient of the identity background. A gauge threshold needs the quadratic response to a background field strength; a quartic threshold needs the four-Higgs 1PI vertex; a Yukawa threshold needs a two-fermion/one-scalar vertex with canonical external legs. These are different functional derivatives.

In particular:

- the healthy broken-vector relative determinant value is not itself \(\Delta\alpha^{-1}\);
- the old Casimir cancellation did not distinguish \(D_L\) from \(D_R\);
- the instanton term was evaluated at a retired coupling and was not a background-\(F^2\) coefficient;
- the two boundary mediators add exact tree coefficients but no value for their masses or couplings;
- the Haar trace fixes generation normalization, not finite matching counterterms.

## 7. Minimal data required to close G6-P

Predictive matching now requires:

1. an above-\(M_3\) positive or constrained Pati--Salam action including the mediator sector;
2. the selected vacuum and all heavy mass matrices as functions of light backgrounds;
3. one background-covariant gauge fixing and the full vector/Goldstone/ghost Hessian;
4. a nonredundant EFT operator basis and a common renormalization scheme;
5. the background-\(F^2\), four-scalar and two-fermion/one-scalar 1PI derivatives;
6. threshold plus running checks showing \(\mu\)- and gauge-parameter independence;
7. a declared treatment of the Wilson/ALE relative domains;
8. error estimates in loop order, operator dimension and \(E/M_3\).

These are operator-level inputs, not further spectral moments.

## 8. Strongest theorem

### Theorem (completed-boundary Gate-6 adjudication)

For the Gate-338 boundary EFT:

1. tree-level integration of the two mediators gives an exact rank-at-most-two negative-semidefinite matching matrix and the parent-vacuum thresholds of Gate 334;
2. the two mediators and the oriented spurion give no direct one-loop Standard Model gauge threshold;
3. the Pati--Salam gauge interface contains exactly two independent nonuniversal combinations \(D_L,D_R\);
4. their logarithmic slopes are fixed by heavy beta-function discontinuities once the full heavy representations and masses are supplied;
5. the finite gauge, scalar and Yukawa thresholds cannot be obtained from the committed spectral/Casimir determinants because the complete above-\(M_3\) action and heavy/light 1PI Hessian are absent.

Therefore the boundary completion improves the matching basis and supplies exact tree relations, but predictive Gate 6 remains open. \(\square\)

## 9. Programme consequence

The most useful next matching work is not another determinant evaluation. It is to write the smallest explicit above-\(M_3\) Pati--Salam Lagrangian containing the known light fields, the heavy breaking multiplets and the two mediators. Once that action exists, the vector/Goldstone/ghost contribution to \(D_L,D_R\) is the first genuinely calculable threshold.
