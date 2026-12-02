# Minimal matched \(M_3\) Pati--Salam action gate (v94)

**Gate:** 342  
**Date:** 2026-07-20  
**Verification:** scripts/342_m3_minimal_pati_salam_action.py

## Executive verdict

A smallest explicit positive Euclidean background-field Pati--Salam EFT can now be written at the \(M_3\) interface. Its propagating field inventory is

\[
\begin{aligned}
&A_\mu^4,\ A_\mu^L,\ A_\mu^R,\\
&F_L^i\in(4,2,1),\qquad F_R^i\in(4,1,2),\qquad i=1,2,3,\\
&\Phi\in(1,2,2),\qquad
\Delta\in(4,1,2),\\
&\sigma_z,\sigma_{ss}\in(1,1,1).
\end{aligned}
\]

The parent field \(\Sigma\in(15,1,1)\) and an elementary \(H_{15}\in(15,2,2)\) are not required in the field-minimal branch. Their effects are represented by higher-dimensional \(\Delta\)-projector operators. They may instead be restored as a renormalizable heavy completion.

The decisive new term is a positive rank-one selector for the \(2\times4\) matrix \(\Delta\):

\[
 V_\Delta
 =\lambda_\Delta(r-w^2)^2
  +\kappa_\Delta q,
\]

\[
 r=\operatorname{Tr}\Delta^\dagger\Delta,
\qquad
 q=\frac12\left[
 r^2-\operatorname{Tr}(\Delta^\dagger\Delta)^2
 \right].
\]

For \(\lambda_\Delta,\kappa_\Delta>0\), every global minimum has rank one and norm \(w\). All such minima are gauge equivalent. Choosing

\[
 \Delta_0=w\,e_{R,+}\otimes e_\ell
\]

leaves exactly

\[
 SU(3)_C\times SU(2)_L\times U(1)_Y.
\]

The full real \(\Delta\) Hessian has nine gauge zero modes, one radial eigenvalue and six positive physical eigenvalues. In canonical normalization,

\[
 m_{\rm rad}^2=4\lambda_\Delta w^2,
\qquad
 m_{\Delta_3}^2=\kappa_\Delta w^2
\]

for the complex colour triplet \(\Delta_3\sim(3,1,-1/3)\). The background gauge mass matrix has rank nine and the exact heavy-vector spectrum

\[
\begin{aligned}
m_X^2&=\frac12g_4^2w^2
&&\text{for six real leptoquark-vector directions},\\
m_{W_R}^2&=\frac12g_R^2w^2
&&\text{for two charged right vectors},\\
m_{Z_R}^2&=\frac{w^2}{2}
\left(g_R^2+\frac32g_4^2\right)
&&\text{for one neutral vector}.
\end{aligned}
\]

This action supplies the vector/Goldstone/ghost Hessian which Gate 339 found missing. In the minimal common-threshold branch, \(w\), both mediator masses and the other heavy masses are \(O(M_3)\) and are integrated out at their actual nearby eigenvalue thresholds. Gate 341 then governs the interval below the lightest of them. It does not derive \(w,\lambda_\Delta,\kappa_\Delta\), the mediator data, or the higher-dimensional Yukawa coefficients. It is a minimal matched EFT completion, not the unmodified transferred spectral potential.

## 1. Gauge and matter action

The displayed action is Euclidean, which is the convention needed for the positive heavy Hessian and one-loop matching determinant. Its continuation to the reduced Lorentzian EFT uses the already established relative-EFT prescription.

Use Hermitian generators normalized by

\[
\operatorname{Tr}T^AT^B=\frac12\delta^{AB}.
\]

The gauge and fermion terms are

\[
\begin{aligned}
\mathcal L_{E,\rm gauge+f}
={}&+\frac14F_{\mu\nu}^{4A}F^{4A\mu\nu}
    +\frac14F_{\mu\nu}^{La}F^{La\mu\nu}
    +\frac14F_{\mu\nu}^{Ra}F^{Ra\mu\nu}\\
&+\sum_{i=1}^3
\left(
\bar F_L^i \slashed D_E F_L^i+
\bar F_R^i \slashed D_E F_R^i
\right).
\end{aligned}
\]

The three-family chiral spectrum is locally anomaly free:

- the \(SU(4)^3\) anomaly cancels between two left \(4\)'s and two left-conjugate \(\bar4\)'s per family;
- each \(SU(2)\) factor sees \(4\times3=12\) Weyl doublets, so the Witten anomaly is absent;
- the Pati--Salam group has no independent perturbative cubic anomaly for either \(SU(2)\).

The scalar kinetic terms are

\[
\mathcal L_{E,\rm kin,sc}
=\operatorname{Tr}(D_\mu\Phi)^\dagger D^\mu\Phi
 +(D_\mu\Delta)^\dagger D^\mu\Delta
 +\frac12\partial_\mu\sigma^T\partial^\mu\sigma.
\]

All scalar kinetic terms have positive sign; no indefinite scalar metric is introduced.

## 2. Stable direct breaking at \(M_3\)

Treat \(\Delta\) as a \(2_R\times4\) complex matrix. If its singular values are \(s_1,s_2\), then

\[
 r=s_1^2+s_2^2,
\qquad
 q=s_1^2s_2^2\ge0.
\]

Consequently \(V_\Delta\ge0\), and equality requires

\[
 r=w^2,\qquad q=0.
\]

Thus every minimum has exactly one nonzero singular value. The action selects a rank-one orbit without selecting a gauge-dependent direction inside that orbit.

At \(\Delta_0=w\,e_{R,+}\otimes e_\ell\), the stabilizer condition gives

\[
 Y=T_{3R}+\frac{B-L}{2},
\]

and the tree gauge matching

\[
\frac1{g_Y^2}
=\frac1{g_R^2}+\frac{2}{3g_4^2}.
\]

For the GUT-normalized coupling \(g_1^2=\frac53g_Y^2\),

\[
\alpha_1^{-1}
=\frac35\alpha_R^{-1}+\frac25\alpha_4^{-1}.
\]

This reproduces Gate 339's \(D_R\) matching relation.

## 3. Scalar potential and one-Higgs decoupling surface

The minimal scalar potential is

\[
\begin{aligned}
V_{\rm sc}={}&
\lambda_\Delta(r-w^2)^2+\kappa_\Delta q\\
&+m_\Phi^2\operatorname{Tr}\Phi^\dagger\Phi
+\lambda_{\Phi1}
  (\operatorname{Tr}\Phi^\dagger\Phi)^2
+\lambda_{\Phi2}
  \operatorname{Tr}(\Phi^\dagger\Phi\Phi^\dagger\Phi)\\
&+\lambda_{\Phi\Delta}\,
  r\,\operatorname{Tr}\Phi^\dagger\Phi
+\lambda_R
  \operatorname{Tr}_R(\Phi^\dagger\Phi\,R_\Delta)\\
&+\frac12\sigma^TM^2\sigma+\sigma^TJ
+V_{\rm ct},
\end{aligned}
\]

where

\[
(R_\Delta)_{\dot a}{}^{\dot b}
=\Delta_{\dot aI}\bar\Delta^{\dot bI},
\]

and \(V_{\rm ct}\) contains every local counterterm required by the chosen truncation.

At \(\Delta_0\), the two \(SU(2)_L\) doublets inside \(\Phi\) receive different masses through \(\lambda_RR_\Delta\). Requiring one light Standard Model Higgs combination and one heavy orthogonal doublet defines the matching/decoupling surface. The small light eigenvalue is the electroweak hierarchy input; this action does not derive it.

The mediator source is

\[
J_A
=g_{SA}\rho_S+g_{6A}\rho_6
+h_AQ_A
+\sum_f y_{fA}\mathcal J^D_{f,A}.
\]

The sparse characteristic assignment and exact stability condition remain

\[
g_{6,z}=g_{S,ss}=0,
\qquad
K_{\rm eff}=K_0-L^T(M^2)^{-1}L\succeq0.
\]

The \(Q_A\) are localized ALE composite operators, not newly declared propagating particles. Their loop determinant remains outside the minimal four-dimensional action unless an ALE kinetic completion is separately supplied.

## 4. Covariant lift of all four Yukawa matrices

The Gate-338 matrices \(Y_u,Y_d,Y_e,Y_\nu\) are defined after Pati--Salam breaking. Above \(M_3\), introduce the covariant endomorphisms

\[
R_\Delta=\Delta\Delta^\dagger
\quad\text{on }2_R,
\qquad
C_\Delta=\Delta^\dagger\Delta
\quad\text{on }4.
\]

The field-minimal Yukawa EFT is

\[
\begin{aligned}
\mathcal L_Y
=-\bar F_L\Phi\Big[
&\mathcal Y_0
+\frac{\mathcal Y_R}{\Lambda_*^2}R_\Delta
+\frac{\mathcal Y_4}{\Lambda_*^2}C_\Delta\\
&+\frac{\mathcal Y_{R4}}{\Lambda_*^4}
  R_\Delta C_\Delta
\Big]F_R+\mathrm{h.c.}
\end{aligned}
\]

with the index contractions fixed by the displayed endomorphism spaces. The four \(\mathcal Y\)'s are generation matrices.

After inserting \(\Delta_0\), normalize

\[
P_R=R_\Delta/w^2,
\qquad
P_\ell=C_\Delta/w^2.
\]

Every four-species tuple has the unique projector decomposition

\[
\mathcal Y(P_R,P_\ell)
=A+B P_R+C P_\ell+D P_RP_\ell,
\]

where

\[
\begin{aligned}
A&=Y_d,\\
B&=Y_u-Y_d,\\
C&=Y_e-Y_d,\\
D&=Y_\nu-Y_u-Y_e+Y_d.
\end{aligned}
\]

Therefore the Gate-338 texture lifts covariantly without adding \(H_{15}\):

\[
Y_f=y_{f0}1_3+k_{fz}C_{0L}+k_{f,ss}S_{12}+q_f\xi X.
\]

Gate 341 proves that this four-support form is not preserved by one-loop running below \(M_3\). It is imposed only on the boundary values. The full matrices are then evolved without projection; their RG image still depends on the same 14 real boundary inputs and does not acquire new fit parameters. If a mediator remains dynamical below \(M_3\), its dimension-five gauge-completed current requires a larger operator basis than the dimension-four running system.

The price is explicit power counting. Natural order-one species splittings require the matching scale \(\Lambda_*\) to be of order \(w\sim M_3\), or a renormalizable heavy completion. If \(\Lambda_*\) is identified with the much larger spectral cutoff, the projector terms are too suppressed unless their Wilson coefficients are correspondingly large.

### Renormalizable alternative

A renormalizable completion replaces the \(C_\Delta\)-dependent insertions by an elementary

\[
H_{15}\in(15,2,2)
\]

and may use a second bidoublet or the \(R_\Delta\)-splitting portal for independent up/down structures. This adds many propagating scalar degrees of freedom and new potential coefficients. It is not the field-minimal branch audited here.

## 5. Background \(R_\xi\) gauge fixing and Hessian

Write every scalar as background plus fluctuation,

\[
\Delta=\Delta_0+\eta.
\]

For all broken generators \(T^\alpha\), define the Goldstone map

\[
(\mathcal M_G)^\alpha{}_i
=\left.\frac{\partial(T^\alpha\Delta)_i}
{\partial\eta_i}\right|_{\Delta_0}.
\]

The background gauge-fixing functions are

\[
\mathcal F^\alpha
=\bar D^\mu a_\mu^\alpha
-\zeta(\mathcal M_G)^\alpha{}_i\eta^i,
\]

\[
\mathcal L_{E,\rm gf}
=+\frac1{2\zeta}\mathcal F^\alpha\mathcal F^\alpha,
\]

and

\[
\mathcal L_{E,\rm gh}
=\bar c^\alpha
\left(-\bar D^2+\zeta M_V^2+\mathcal V_{\rm gh}[\ell]\right)_{\alpha\beta}
c^\beta.
\]

At the vacuum the quadratic heavy blocks are:

\[
\begin{array}{c|c|c}
\text{block}&\text{multiplicity}&\text{mass squared}\\ \hline
X_\mu+\text{ghost/Goldstone}&6&m_X^2\\
W_{R\mu}^{\pm}+\text{ghost/Goldstone}&2&m_{W_R}^2\\
Z_{R\mu}+\text{ghost/Goldstone}&1&m_{Z_R}^2\\
\Delta\text{ radial}&1&4\lambda_\Delta w^2\\
\Delta_3\text{ physical real modes}&6&\kappa_\Delta w^2\\
\sigma_A&2&\operatorname{eig}M^2\\
\Phi_{\rm heavy}&4\text{ real}&m_{H_2}^2
\end{array}
\]

with the light Higgs, Standard Model gauge fields and fermions excluded from the heavy determinant. This is the minimal complete vector/Goldstone/ghost block required for the first Gate-339 threshold calculation.

## 6. One-loop gauge-running data above \(M_3\)

For the field-minimal spectrum \(3[(4,2,1)+(4,1,2)]+\Phi+\Delta\), and

\[
\beta(g)=\frac{b}{16\pi^2}g^3,
\]

the one-loop coefficients are

\[
\boxed{
b_4=-\frac{31}{3},
\qquad
b_L=-3,
\qquad
b_R=-\frac73.}
\]

The two mediators are singlets and do not change these numbers. Higher-dimensional Yukawa operators do not alter the leading one-loop gauge coefficients in the mass-independent EFT expansion.

These coefficients define the Pati--Salam side of the common running/matching calculation. Finite thresholds still require evaluating the background Hessian above in a declared scheme.

## 7. Status and parameter cost

### Constructed

- one explicit local Pati--Salam action at the \(M_3\) interface;
- a globally stable rank-one \(\Delta\) orbit with exact Standard Model stabilizer;
- positive physical scalar masses and nine gauge Goldstones;
- the complete minimal broken-vector/Goldstone/ghost mass block;
- a covariant projector lift of all four Gate-338 Yukawa matrices;
- the leading Pati--Salam gauge beta coefficients;
- consistent inclusion of the two mediators and their Schur condition.
- a common-threshold branch which feeds directly into the Gate-341 full-matrix running system.

### New inputs

- \(w,\lambda_\Delta,\kappa_\Delta\);
- the bidoublet potential and electroweak decoupling/tuning coefficients;
- the four covariant Yukawa matrices and \(\Lambda_*\);
- all mediator parameters from Gate 338;
- the renormalization scheme and finite counterterms.

At the matching surface the four Yukawa matrices are restricted to the 14-real-parameter Gate-338 family. “Four covariant matrices” does not mean four arbitrary complex matrices.

### Not included in the field-minimal branch

- propagating \(\Sigma\), \(H_{15}\) or ALE normal particles;
- a dynamical origin for \(\xi\);
- Majorana activation;
- finite one-loop threshold numbers.

## 8. Strongest theorem

### Theorem (minimal positive \(M_3\) Pati--Salam matching action)

There exists a local positive Euclidean Pati--Salam matching EFT using only the derived family carriers, one bidoublet, the derived \((4,1,2)\) breaking field and the two Gate-338 singlet mediators such that:

1. its global scalar minimum is one rank-one gauge orbit with Standard Model stabilizer;
2. its \(\Delta\) Hessian has precisely nine gauge zero modes and seven positive physical directions;
3. its broken gauge mass matrix has rank nine and the spectrum displayed above;
4. background \(R_\xi\) gauge fixing gives the corresponding Goldstone and ghost masses and therefore a complete minimal gauge threshold Hessian;
5. every four-species Gate-338 Yukawa tuple has a unique Pati--Salam-covariant projector lift;
6. its one-loop Pati--Salam gauge coefficients are
   \[
   (-31/3,-3,-7/3);
   \]
7. the action is a matched EFT completion with new Wilson coefficients, not a consequence of the unmodified transferred spectral potential.

Thus the action-existence half of predictive Gate 6 is closed for a minimal declared model. Finite matching now becomes an ordinary background-field calculation rather than an undefined determinant substitution. \(\square\)

## 9. Next calculation

Use this action and the Gate-341 running system in one common \(\overline{\rm MS}\) convention. Evaluate:

1. the finite broken-vector/Goldstone/ghost contribution to \(D_L,D_R\);
2. the physical \(\Delta_3\) and heavy-bidoublet scalar thresholds;
3. continuity of the Gate-338 texture coefficients across the mediator and Pati--Salam thresholds;
4. residual matching-scale dependence as the truncation error.
