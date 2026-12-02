# Physical constants, an electromagnetic holdout and the actual radion photon probe

8 September 2026. Successor to the reviewed [synthetic matching study](RESEARCH_MATCHING_2026-09-08.md). The selected S2 action and frozen coefficients are unchanged. This note introduces explicitly registered empirical data, derives a probe interaction already in the action, and tests rather than assumes an observed calibration.

**Result [COND/NEG].** Conditional gravitational calibration supplies physical units for the old benchmark. Its exact tree electromagnetic holdout fails: alpha(0)^-1 would be 68 pi/3, approximately 71.20943, versus the registered measured 137.035999177(21). Unknown quantum matching prevents promoting this to an all-completions exclusion; instead the measured value fixes a required total inverse-coupling correction of approximately 5.23831. Changing L0 does nothing to this mismatch. Moving b to approximately 1.92441 would fix the tree charge norm but cannot be stationary on the retained target/aligned branch, by the monotonicity proof below. The action itself gives a physical photon/radion vertex and a full-tower four-photon scalar response, replacing the earlier freely specified ideal probe at tree level.

## 1. Registered empirical inputs and approximation order

The [input registration](../benchmarks/classical_reference/physical_calibration_next_input_2026-09-08.json) was saved before numerical calculation. The [current NIST CODATA listing](https://physics.nist.gov/cuu/pdf/all.pdf), page 1, checked on 8 September 2026, supplies G=6.67430(15) times 10^-11 m³ kg^-1 s^-2 and inverse alpha=137.035999177(21). It identifies these as the 2022 adjustment. The exact SI conversion inputs are h=6.62607015 times 10^-34 J s, c=299792458 m/s and elementary charge 1.602176634 times 10^-19 C. Parentheses give reported standard uncertainties.

**[AX calibration]** Identify G with the massless spin-two Newton coefficient, assuming additional massive scalar forces are negligible over the relevant distance or have been separately resolved. On the fixed torus this also presumes the local gravity experiment is well inside the torus periods; those periods are free initial/background data and are not set to 2 pi L0 here. The tensor exchange then gives M²=(8 pi G)^-1 in natural units. If unresolved scalar or finite-volume effects invalidate this identification, the quoted M is conditional, not a measured model parameter. No cosmological fit or fifth-force bound is assumed.

**[DEF holdout]** Use the zero-momentum/Thomson electromagnetic coupling as an independent holdout. First compare with the explicitly tree-level charge normalization of S2. Then expose the correction required in a quantum theory. No alpha_s(MZ)/alpha(0) ratio test is performed: they are different scales/schemes, and the complete thresholds/running have not been calculated.

The action's finite parameters are specified at mu*=L0^-1. A tree calculation has no running, so its Thomson extrapolation is a declared zeroth-order test. The failure does not say that a possibly large accumulated quantum threshold is zero or bounded by a single small loop factor. An exact statistical significance for the theory is inappropriate while its truncation error is unknown.

## 2. Exact photon norm and empirical obstruction

The independently derived [gauge normalization](PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md) uses the actual Card decoder and generator package. The photon generator is Q_em=T_L3+T_R3+X. Its short-edge Gram norm is 1+1+2/3=8/3; its long-edge Gram norm is 1+1+1=3. Integrated length times fixed physical gauge density supplies a factor b on each edge. Thus

\[
 Z_\gamma(b)=e_{\rm tree}^{-2}(b)=\frac{17}{3}b,
 \qquad g_{s,\rm tree}^{-2}(b)=2b.                              \tag{1}
\]

The long photon generator is M12 and commutes with the Wilson M45 rotation. It is a constant parallel mode satisfying all geometric endpoint values; its sigma current and natural Robin contribution vanish on the diagonal kernel. The reference has zero independent tangential gauge kinetic terms. Consequently the photon norm is independent of generic Wilson angle, L0 and coefficient scalars. Canonical charged-fermion normalization gives the same universal electric charge: the bulk and boundary contributions to the norm and to the constant photon vertex carry the same charge. A fermion profile or K(c) adjustment cannot alter it.

At b=1, equation (1) implies alpha_tree^-1=4 pi Z_gamma=68 pi/3. The result is exact for this tree zero mode, including the whole graph; no truncation or gauge-pole interpolation is involved. The measured holdout requires

\[
 \Delta Z_\gamma(0;\mu_*)
 =\frac{\alpha(0)^{-1}}{4\pi}-\frac{17}{3}
 \simeq 5.2383116586,\qquad
 \frac{\Delta Z_\gamma}{17/3}\simeq0.9244079398.                  \tag{2}
\]

Here Delta Z means the *total* renormalized zero-momentum inverse-coupling difference in the fixed charge convention, including running, bulk/endpoint thresholds and finite matching. It is a required matching datum, not a computed quantum correction. With the registered one-standard-uncertainty sensitivity range its interval is [5.23831165694043,5.23831166028269].

**[NEG, restricted theory-error class]** The b=1 target cannot match this holdout in any proposed correction class satisfying |Delta Z_gamma| <= eta (17/3) with eta below 0.9244079394 throughout that empirical sensitivity range. For instance a promised total inverse-coupling correction below ten percent is incompatible. There is no asserted bound of that kind on the actual unconstructed full theory. Relabelling an unknown coefficient as a loop correction does not calculate it, and an allowed finite counterterm may supply it only as an explicit new matching selection.

Within the one-unknown comparison where only a constant photon kinetic coefficient is independently matchable, this measurement determines that one combination. It does not identify its support among short/long bulk and endpoint terms, its dependence on b/c, or the other gauge couplings. No such term is inserted into S2 in this session.

## 3. Why a simple radius shift cannot perform this calibration

Equation (1) would require b_alpha=3 alpha(0)^-1/(68 pi)=1.9244079398 approximately. This is an off-shell number. At fixed c=c*, generic selected w=w*, aligned relative holonomy and the *solved sourced messenger*, the actual Einstein static potential is

\[
 U(b)=\rho_\Lambda+\frac34M^2m_r^2(\log b)^2
       +b^{-2}[E_Q(b)-T_2E_Q(b)]
       +\Lambda_B^4\frac{(b-1)^4}{b^4}.                         \tag{3}
\]

All constants are held fixed and T2 is the already selected Taylor polynomial at b=1. Q_b solves the original inhomogeneous natural row; equation (3) is an on-shell static evaluation, not an added second messenger determinant or energy term. The coefficient and Wilson selectors vanish on this branch. rho_Lambda is zero in the reference; even changing its constant Einstein value does not alter the following radius derivative.

**[THM]** For every allowed positive m,L0,J0,J1,M,mr,Lambda_B, U'(b)>0 for b>1 in this branch.

**Proof.** Put a=mL0. The elementary convergent expansions of coth(ab) and csch(ab) give

\[
 E_Q(b)=-C_0-\sum_{k\in\mathcal K}c_k e^{-kb},\quad c_k>0,
 \quad\mathcal K=\{2na:n\ge1\}\cup\{(2n+1)a:n\ge0\}.           \tag{4}
\]

The even coefficients are 2(J0²+J1²)/m and the odd coefficients are 4J0J1/m. The sums and every fixed number of derivatives converge uniformly on b>=1. For one term and x=b-1>=0 the Taylor-subtracted remainder is c_k e^-k R_k(x), with R_k=1-kx+k²x²/2-e^-kx. The derivative of its b^-2 multiple has numerator F_k=(x+1)R_k'-2R_k. Direct differentiation gives

\[
 F_k(0)=F_k'(0)=0,\qquad F_k''(x)=k^3(x+1)e^{-kx}>0.             \tag{5}
\]

Thus every source remainder contributes positively for b>1. The logarithmic well has derivative (3M²mr²/2) log(b)/b>0, and the barrier derivative is 4 Lambda_B^4(b-1)^3/b^5>0. Sum the convergent positive contributions. QED.

The c and generic Wilson stationarity equations are satisfied throughout this static target branch, but the radius equation is not at b_alpha. Hence changing the physical length by this factor is not a stationary calibration of the declared reference. This is stronger than saying that b=1 was an illustrative choice. It does not exclude stationary points with different coefficient fields, enhancement angles, quantum corrections, or explicitly changed potentials; those are different coupled matching problems. No coordinate-chart argument is used as a global-vacuum theorem.

## 4. The action supplies a physical photon probe

At b=1 define the canonical photon A_c=sqrt(17/3) A_charge. The four-dimensional Maxwell density is Weyl invariant, so reduction of the unchanged graph action gives exactly on the photon mode

\[
 \mathcal L_\gamma=-\frac14 b F_c^{\mu\nu}F_{c,\mu\nu},\qquad
 \mathcal L_{\beta\gamma\gamma}=-\frac14\beta F_c^2.             \tag{6}
\]

This coupling follows from the integrated gauge kinetic term, not an added experimental source. The photon mode's internal profile is constant for all b; its scalar source at quadratic photon order is the variation in (6). With A=3M²/2 and the full mixed radius/amplitude modes normalized by N_i=A/Z_i,

\[
 \mathcal L_{i\gamma\gamma}=-\frac{g_i}{4}\phi_i F_c^2,
 \qquad g_i=N_i^{-1/2}=\sqrt{Z_i/A}.                            \tag{7}
\]

Equation (7) removes the previously arbitrary *tree-level probe definition*: the appropriate photon-pair source is fixed by the action. It does not constitute a detected radion. A resolved pole and two-photon vertex, with independently determined M,m and assumed equal sources, would provide the old inverse inputs via Z_i=A g_i². The existing Card fermion vertices ensure what electric charge is being normalized. This is a compact-space normalized vertex/response; no asymptotic decay width is assumed.

Keeping the entire real messenger tower, the CP-even scalar contribution at four-photon order is the tree exchange kernel

\[
 \Delta\mathcal L_{4\gamma}^{\rm scalar}
   =\frac1{32}F_c^2\,G_{\beta\beta}(s)\,F_c^2,
 \quad G_{\beta\beta}(s)=\frac1{D(s)}
                =\sum_i\frac{g_i^2}{s_i-s}.                    \tag{8}
\]

The causal inverse and crossing momenta must be supplied when evaluating a specific response. For the static local coefficient, D(0)=A mr², hence

\[
 \sum_i g_i^2=1/A,\qquad
 \sum_i\frac{g_i^2}{s_i}=\frac1{A m_r^2},\qquad
 C_{(F^2)^2}^{\rm scalar}=\frac1{32A m_r^2}.                     \tag{9}
\]

These use the old complete spectral measure, including every coupled mode. The factor 1/32 follows by eliminating the source j_beta=-F_c²/4 once, with the usual one-half quadratic-source factor. It is independently checked by the static action. No profile kinetics or repeated field integral is included. The zero-frequency scalar coefficient is independent of J despite the J-dependent distribution of poles and residues; frequency dependence is needed to identify that mixing.

This is the scalar exchange component, not a complete observed photon-scattering prediction. The massless spin-two exchange, parity-odd PQ channel, and charged quantum loops require their separate tensor structures and matching. At this aligned reference, no independent coefficient/Wilson scalar tree F_c² insertion appears because their primitive photon norm is constant. A finite torus permits discrete photon momenta and a retarded response; a laboratory interpretation requires its stated macroscopic-volume regime.

**[OPEN/NEG, quantum matching freedom]** After the electromagnetic calibration, define the full Z_gamma(b). The corresponding classical-form vertex would be Z_gamma'(1)/[Z_gamma(1) sqrt(N_i)], before further quantum momentum and scalar-normalization corrections. The value fixed by alpha(0) does not fix that derivative. Two admissible *comparison* finite matchings Delta Z(b)=delta and Delta Z(b)=delta b have the same value at b=1 and different derivatives: they multiply the old tree vertex respectively by 1/b_alpha and by one. These are illustrative competing matching functions, not terms silently added to S2 or computed thresholds. Thus deriving the tree probe does not complete its quantum calibration.

## 5. Conditional physical units for the old benchmark

The registered G calibration gives M approximately 2.43532 times 10^18 GeV. Imposing the old *supplied* benchmark ML0=1 consequently gives L0 approximately 8.10270 times 10^-35 m, m_light approximately 1.25241 times 10^18 GeV and the tree vertex g_light approximately 2.84733 times 10^-19 GeV^-1. The scalar contribution (9) is approximately 1.64524 times 10^-75 GeV^-4. These follow from physical units plus the old enclosed spectrum; they are not measured new particles or a verified high-energy EFT point.

The scale assignment illustrates why the old dimensionless radion benchmark cannot be identified with a laboratory light scalar. In the general S2 family ML0 is not fixed by gravity alone, so no universal Planck-scale radion prediction follows. At ML0=1 the bare messenger mass is 2M and its higher tower exceeds M; retaining that algebraic classical tower does not establish quantum EFT control at those energies. A microscopic matching or a declared physical EFT cutoff is still necessary.

The [calculator](../benchmarks/classical_reference/physical_calibration_next.py) writes [results](../benchmarks/classical_reference/physical_calibration_next_result_2026-09-08.json), retaining 72-digit directed arithmetic and the old certified pole/weight intervals. Six exact finite identities check (5), the barrier derivative and photon-source factor; six numerical checks verify the declared calibration consequences. Propagating central +/- one reported standard uncertainty is a sensitivity range, not a rigorous experimental enclosure or joint confidence region. The unknown gravitational, threshold and loop modeling errors are not hidden in numerical precision.

## 6. Inputs, progress and next test

**Removed freedom:** the ideal tree radion source is replaced by its derived physical photon vertex. Conditional G matching fixes M; only with the old extra ML0=1 assumption does it also fix L0. **New empirical input:** registered G and alpha(0), with source, units, scale and uncertainty. **New physical coefficients selected:** none.

**Falsifiable result:** the unchanged target fails the zeroth-order electromagnetic holdout and any explicitly small-total-correction class below (2); the tempting b>1 calibration is excluded on the retained stationary target branch by (5). **Required next calculation:** the interacting regulator must support the *complete* photon two-point matching Delta Z_gamma(0;mu*) and, for the radion probe, its radius derivative and momentum dependence with the same boundary fields. This physically fixes a concrete target for the regulator work instead of treating an arbitrary synthetic pole as measured. No full quantum fit or UV completion is claimed.
