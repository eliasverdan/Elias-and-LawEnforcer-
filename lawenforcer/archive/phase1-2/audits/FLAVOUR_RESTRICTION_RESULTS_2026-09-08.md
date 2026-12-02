# Flavour selection, quantum protection and an unused observable

8 September 2026. Research supplement to the metric-bundle programme. These are explicitly proposed successor restrictions within the existing coefficient-field inventory. They are not symmetries derived from metric geometry or properties retroactively attributed to the frozen S2 Card.

**Result:** a target-free potential selects a rank-one bridge on an open coupling region, and a full-action residual family symmetry conditionally protects its two zero masses. This supplies a useful starting limit but not the observed hierarchy. A separate, more predictive localization ansatz fails its unused tau test after two mass inputs are calibrated. Shared alignment also forbids the observed pattern of quark mixing under the stated light-state identification. No candidate in this pass satisfies all three physical requirements.

| Requested requirement | Established in this pass | Still missing |
|---|---|---|
| Restrictive flavour selection | Two target-free invariant potentials; rank-one global minimum and positive transverse stiffness; explicit covariant alignment of all coefficient fields | A physical reason for the new symmetry/potential; selected nonzero light masses and nontrivial relative orientations |
| Quantum protection | Full-graph symmetry assignment, residual Ward selection rule, rank-preserving counterterms; explicit counterexample to protection of geometric masses | Protection of an actual nonzero hierarchy; full regulator and vacuum assumptions; scalar-scale naturalness |
| Unused observable | Electron and muon/electron calibration followed by tau comparison; independent all-parameter aligned-current test | A successful holdout with controlled complete theory error |

## 1. A rank selected without inserting masses

Use one existing complex bridge as a canonical dimension-one matrix Y. Let a new global U(3)_A x U(3)_B act on its two family indices. For q=Tr(Y†Y), r=Tr[(Y†Y)^2], take

    V(Y) = -mu^2 q + lambda q^2 + kappa r,
    mu^2>0, kappa<0, lambda+kappa>0.

The squared singular values x_i are nonnegative and satisfy q^2/3 <= sum x_i^2 <= q^2. At fixed q a negative kappa therefore selects the upper bound, attained precisely at rank one. The radial minimum is

    Y0 ~ diag(0,0,s),  s^2 = mu^2/[2(lambda+kappa)].

There is no electron, muon, tau, mass ratio or CKM entry in this potential. With the canonical real Frobenius metric, the 18-real-direction Hessian has one eigenvalue 8(lambda+kappa)s^2, eight eigenvalues -4kappa s^2 and nine zeros. The zeros are global Goldstone directions. They are physical scalar modes; the existing action has no family gauge field.

Assign family A to short Psi_L, long quarks and long leptons, and B to short Psi_R. Left bridges have singlet values; all three right bridges align with Y. The other 294 real coefficient directions can be retained dynamically with positive covariant norm penalties around universal kinetic maps, aligned bridges and zero neutral forms. Their stiffnesses, singlet values and bridge proportions remain independent model inputs. These are explicit replacements for the old target-dependent potential, not constraints silently imposed on its fluctuations. Full derivation: [selection mechanism](FLAVOUR_SELECTION_MECHANISM_2026-09-08.md).

## 2. What is protected and what is not

At rank one, independent SU(2)_A and SU(2)_B act on the two unoccupied family subspaces. An invariant inter-group mass matrix obeys T_A M=0 and M T_B=0 for every generator; only M_33 is allowed. An actual unreduced graph zero-mode calculation identifies the corresponding chiral carriers at an admitted universal reference. In an invariant vacuum, integrating over covariantly transforming coefficient fluctuations cannot create a forbidden mass bilinear. Covariants YY†Y and Tr(Y†Y)Y preserve rank, as do the allowed positive wavefunction factors.

This is conditional perturbative protection: the action, measure, counterterms and vacuum must preserve the residual symmetry. Its traceless generators have zero mixed dynamical-gauge-squared and mixed gravity anomaly coefficients at zero external flavour connection. This does not establish exact quantum invariance of the full U(3) factors, gaugeability of the family groups, nonperturbative vacuum stability or completion of the interacting gauge/gravity regulator. The possible anomalous U(1) factors are not used to protect the zero masses. Nor is the scalar scale mu protected relative to a UV cutoff by this calculation.

The protected limit gives exactly zero light masses. It cannot fit both nonzero electron and muon masses, and symmetry-respecting loops cannot supply them. A general small 2-by-2 breaking block E would contain two independent singular values: symmetry restoration at E=0 may protect its overall smallness, but does not select their ratio. With several breaking interactions, the whole set must restore the symmetry; setting one visible coefficient to zero is insufficient. Full calculation: [quantum protection](FLAVOUR_QUANTUM_PROTECTION_2026-09-08.md).

This distinction matters in S2. Its bridge graph links the short left and right multiplets through both quark and lepton branches. Removing only the electron bridge does not restore an independent axial family symmetry. Setting its expectation to zero also leaves the fluctuating bridge's chirality-changing vertices. In a local matched real-scalar Yukawa channel, the cancelling wavefunction counterterm contains -Y†Y/(32 pi^2 epsilon_bar); this is a specified channel calculation, not a sum of the full 312-field graph tower. A zero tree mass alone can receive a term proportional to Y M Y. The exact residual Ward identity, when present, constrains the complete sum instead.

## 3. Why the equally spaced alternative does not close the problem

For a traceless Hermitian F, the invariant potential

    V(F) = a[Tr(F^2)-v^2]^2 + b[Tr(F^3)]^2,  a,b>0,

selects eigenvalues (-v/sqrt(2),0,v/sqrt(2)). The second term is dimension six. All even renormalizable invariants depend on Tr(F^2) alone, since Tr(F^4)=[Tr(F^2)]^2/2. The target-free spectrum is an algebraic selection result, not a theorem about physical fermion masses.

Three obstructions remain. First, if F is taken from a logarithmic kinetic field, exp(H) does not respect a bare F -> -F transformation: an even potential alone is not a full-action symmetry. Second, an exact sector-preserving parity combined with a family permutation would instead identify the outer-family spectra. Third, conjugation covariance permits c0 I+c1 F+c2 F^2, which independently controls all three eigenvalues. For example a positive far-boundary coefficient exp(zeta F^2/a^2) changes a leading geometric mass relation to m_e m_tau/m_mu^2=exp(-2 zeta). No zeta is fitted to the tau here. This is the explicit free matching direction that prevents claiming a protected prediction.

## 4. A registered two-input test on the actual graph

The [registration](FLAVOUR_RESTRICTION_REGISTRATION_2026-09-08.json) fixes a specific additional localization ansatz before the new calibration: b=theta=1, short length L0/4, long length L0, all kinetic coefficients K/L0=1, zero long bulk mass, dimensionless bridges epsilon=0.05, x0=6, and M_L ell=x0+f=-M_R ell with f=(a,0,-a). These fixed constants are postulates, not measured calibrations or consequences of the new potential. Only a and L0 are then fitted, using m_e and m_mu/m_e. The tau value was already known and is omitted from the fit; this is an unused-observable test, not a blinded prediction.

The exact one-family characteristic is 8 by 8 because it encodes interval boundary data, not because the graph has been truncated to eight modes. The transfer is

    T_lambda = [[C+MS, lambda S],[-lambda S,C-MS]],
    C=cosh(ell sqrt(M^2-lambda^2)),
    S=sinh(ell sqrt(M^2-lambda^2))/sqrt(M^2-lambda^2).

Actual short/long polarizations, positive boundary terms and junction rows are retained. The complete 24-by-24 assembly independently agrees with the three one-family factors. In units L0=1 the zero-mode norm and leading bridge mass are

    N(x)=1+exp(2x)+(exp(2x)-1)/(8x),
    m(x) L0 = epsilon^2 tan(theta/2)/N(x) + higher bridge terms.

The fit uses the unreduced characteristic, not just this approximation:

| Quantity | Value | Role |
|---|---:|---|
| m_e | 0.51099895069 MeV | Calibration |
| m_mu/m_e | 206.7682827 | Calibration |
| a | 2.668953825856 | Fitted splitting |
| L0^-1 | 1.28535160576 x 10^10 MeV | Fitted common scale |
| m_tau, tracked light branch | 21605.66674 MeV | Unfitted candidate output |
| m_tau, observation | 1776.93 +/- 0.09 MeV | Unused comparison |

The fit and roots agree at 40 and 65 decimal working precision. Halving both bridges and refitting the same two inputs gives 21605.80969 MeV, a relative change below 7 x 10^-6. This is a classical convergence diagnostic across neighboring candidate inputs, not a numerical or quantum error bar or a certified higher-bridge remainder. Separately, the analytic norm correction bound in the fitted localization region is 0.038805. An independent exact two-scalar reduction and directed derivative bounds prove exactly one positive pole per family below m L0=0.001 for all x in the stated +/- 10^-10 parameter boxes, and enclose each root within relative +/- 10^-6 brackets. The nonlinear calibration itself remains a multiprecision diagnostic; membership of an exact fitted solution in those boxes is not interval-certified. No physical coupled vacuum, total self-energy error or electroweak-scale calibration is supplied by the two mass inputs. The conditional count and its limits are recorded in the [independent review result](FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_REVIEW_RESULT.json).

The strict geometric limit gives 21846.80085 MeV. Even after recalibrating its two parameters, reconciling a geometric three-mass texture with observation requires a uniform relative mass-correction allowance of at least 55.6185%. This bound concerns that geometric limit; the older frozen-Card test had a different 98.6178% bound. Neither is a computed full quantum correction. The result rejects the registered classical localization choice as a successful tau prediction, not every finite-localization model or every metric-bundle action.

Empirical sources: [NIST CODATA 2022 table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt), [PDG 2026 tau listing](https://pdglive.lbl.gov/Particle.action?node=S035). Implementation: [graph localization workbench](FLAVOUR_GRAPH_LOCALIZATION_2026-09-08.py), [numerical result](FLAVOUR_GRAPH_LOCALIZATION_2026-09-08_RESULT.json).

## 5. An independent structural holdout

If up and down sectors share one family eigenbasis, positive normalization and exact graph propagation preserve it. With one identified observed light state of each charge type in each family eigenspace, the charged current is a diagonal overlap matrix up to two ordering permutations. Every row has at most one nonzero entry, hence

    |V_ud V_us| = 0,

for every allowed diagonal mass calibration. The measured central product is 0.2184039177, using |V_ud|=0.97367(32), |V_us|=0.22431(85) from the [PDG 2026 CKM review, equations 12.7-12.8](https://pdg.lbl.gov/2026/reviews/rpp2026-rev-ckm-matrix.pdf). This is a comparison under the usual charged-current interpretation; no joint significance or covariance is inferred. Assigning several observed generations to different KK states of the same family block is a different particle identification requiring its own spectrum and current calculation. The theorem explicitly does not cover it.

The current test is independent of whether a successful quark-mass fit exists: conditional on any such fit within the aligned class, the zero remains. This rules out that class under the stated interpretation even if arbitrary diagonal mass functions are admitted. Full proof, all 36 ordering checks and localization review: [holdout audit](FLAVOUR_HOLDOUT_2026-09-08.md).

## 6. What the programme needs next

The useful result is a symmetry-protected rank-one starting point. A viable successor must select the sizes of additional small flavour-breaking structures and at least one independent relative orientation. Generic new matrices merely put the missing masses and mixing angles back into the input list. A restrictive extension must state its full field transformation laws and invariant potential; derive its vacuum and scalar spectrum; show that all interactions and allowed counterterms preserve the claimed smallness; and count the rank of its physical matching map before reserving a genuinely independent observable. Goldstone phenomenology, possible anomalous determinant terms, nonperturbative vacuum effects and scalar-scale stability belong in that assessment.

These calculations advance the flavour-selection and falsifiability part of the metric-bundle programme. They do not construct the full interacting regulator, coupled quantum vacuum or UV completion. No new numbered gate is opened. The old S2 Card and preceding manuscripts retain their historical meaning. The checked report and runnable validation record provide the deliverable for this pass.

## 7. Reproduction and preservation

Run `python audits/FLAVOUR_RESTRICTION_VALIDATION_2026-09-08.py`. The selector has 20 controls, the protection calculation 23, the holdout audit 16, the full-graph calibration 11 and its independent branch review 21: 91 in total. Passing these checks validates the stated calculations, including negative empirical outcomes; it does not mean the model passes the observations. The five-page PDF was rendered and all pages visually inspected.

The preservation audit verifies the old Card, generator, benchmark, calculation code/results and both earlier PDFs against recorded hashes. It separately records one exact, already requested prose completion in the earlier photon note: a paragraph describing a possible low-pole certificate was replaced with references to the completed certificate and a stable-pole caveat. Reversing that single replacement in memory reproduces the previous hash; no historical calculation changed. See [the exact amendment record](FLAVOUR_PRIOR_PROSE_AMENDMENT_2026-09-08.json). The programme-status ledger adds the reviewed flavour results.
