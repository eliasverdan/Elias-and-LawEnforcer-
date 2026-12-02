# A calibrated scale and an unfitted charged-lepton pole-ratio test

8 September 2026. New proposal and calculation for a small reproducible prediction paper. The selected S2, frozen Card, dimensionless coefficients and historical results are unchanged. New artifacts are [the numerical workbench](PREDICTION_CALIBRATION_WINDOW_2026-09-08_CHECKS.py), [its result](PREDICTION_CALIBRATION_WINDOW_2026-09-08_RESULT.json), [the directed root certificate](PREDICTION_ROOT_CERTIFICATE_2026-09-08.py), and [its result](PREDICTION_ROOT_CERTIFICATE_2026-09-08_RESULT.json).

**Recommendation.** Publish a conditional test of the frozen charged-lepton spectrum with one calibrated mass scale and an unfitted second-to-first pole ratio. The selected theta=1,b=1 reference predicts a ratio near 1.438940449, whereas the observed muon/electron ratio is about 206.7682827. The tree ratio and its pole ordering can now be certified, without a KK cutoff. This excludes the stated first-two-generation identification under any uniformly bounded fractional pole corrections below approximately 98.6178%. It does not exclude arbitrary finite mass matching, a different vacuum, reassignment of light states, or all possible S2 realizations.

## 1. Minimal input register

The finite register for this test must distinguish prior model choices from empirical calibration:

| Role | Registered quantity | Status |
|---|---|---|
| Prior model data | Frozen exact Card, physical generator package, accepted charged domain and physical v2 continuation | Held fixed; these many dimensionless parameters are supplied model data, not outputs of the electron calibration |
| Background | theta=1,b=1,c=c*, aligned reference sigma | Conditional previously declared target, not an established quantum vacuum |
| Scale calibration | First charged-lepton pole identified with the electron; m_e=0.51099895069 MeV | One empirical mass input |
| Primary holdout | Second charged-lepton pole identified with the muon; observed m_mu/m_e=206.7682827 | Not used to adjust the Card or overall scale |
| Optional photon normalization | alpha(0)^-1=137.035999177 | Independent empirical input if displaying a normalized photon response |
| Mass-renormalization scope | Tree poles, with corrections bounded symbolically by epsilon | No finite fermion mass/kinetic counterterms silently fitted |
| Gravity, if claimed physically | Measured G fixes the reduced Planck mass | A further empirical calibration; incompatible with retaining the old extra ML0=1 benchmark |

The current primary [NIST 2022 CODATA listing](https://physics.nist.gov/cuu/pdf/all.pdf) gives the electron mass with standard uncertainty 0.00000000016 MeV, inverse alpha with uncertainty 0.000000021, and muon/electron ratio with uncertainty 0.0000046. Those statistical uncertainties are not mathematical absolute bounds. The comparison below uses their registered central values, whose uncertainties are negligible compared with this model discrepancy.

Only m_e is needed for the pole-ratio test; alpha is not a hidden second mass fit. If alpha is included, its required connection-normalized finite photon coefficient is alpha^-1/(4pi)-17/3 approximately 5.238311659. This is a substantial independent matching input, about 92.4% of the tree coefficient. It must not be described as an already calculated small quantum correction.

## 2. Physical poles and a repaired analytic continuation

The complete 24-by-24 boundary characteristic matrix is the physical self-adjoint fermion matrix derived in [the previous photon calculation](PHOTON_FERMION_MATCHING_2026-09-08.md). On its real spectral axis lambda, the transfer uses k²=M_bulk²-lambda² and the entire quotient sinh(k ell)/k. A negative k² is an oscillatory channel and must give sin(sqrt(-k²)ell)/sqrt(-k²), not the zero-k limit.

The earlier NumPy helper was explicitly written for real positive Euclidean p. Its test `k>epsilon` cannot be reused at complex p=-i lambda. The new workbench replaces that runtime branch by `abs(k)>epsilon`; its independent 55-digit implementation uses the entire formula directly. This changes no historical Euclidean result or file. The initial naive continuation was rejected by nonreal determinant phases and nonsingular higher candidate roots. The corrected implementation reproduces the massless cosine/sine transfer exactly and agrees with the original helper on its intended Euclidean axis.

At the selected reference the first three positive dimensionless poles are approximately

    m1 L0 = 0.005757447708705125,
    m2 L0 = 0.008284624391340302,
    m3 L0 = 0.009770543461378240.

The two independent matrix implementations agree. Two logarithmic scans and singular-value residuals are useful diagnostics, but were not taken as a proof of the ordering. The next subsection supplies that missing proof.

## 3. Directed root existence and ordering without a spectral truncation

The root certificate parses the raw JSON decimal tokens exactly, uses only exact 0/±1 geometric polarizations, evaluates sin(theta/2), cos(theta/2) and the hyperbolic/oscillatory transfer with directed mpmath interval arithmetic at 70 decimal digits, and encloses the full complex 24-dimensional determinant. The physical even canonical product established previously makes its constant-phase-normalized characteristic real on the real lambda axis. Strict opposite real determinant signs therefore prove a physical root in each of the disjoint intervals

    I1=[0.005757447708,0.005757447710],
    I2=[0.008284624390,0.008284624393],
    I3=[0.009770543460,0.009770543463].

The imaginary intervals contain zero, as required by that analytic reality theorem. Their containment alone would not prove reality; the self-adjoint canonical-product argument does that. Exact binary endpoints are saved alongside decimal renderings. No cap determinant is divided out and no normal-mode cutoff is used.

The independent [inverse-moment certificate](PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08.py) uses a directed zero-momentum Taylor matrix calculation to establish the full positive mass sum S=sum_n(m_n L0)^-2<55230. For one guaranteed root in each Ij, positivity gives

    sum_(j=1)^3 (m_j L0)^-2
       >=sum_(j=1)^3 (upper Ij)^-2 >55212.57807713.

Every additional positive root, including an additional multiplicity or another root hidden inside one bracket, would therefore contribute to a remainder smaller than 17.422<17.43. Since .239² times 17.43 is less than one, each such root must satisfy m L0>.239. All three brackets lie below .01. Hence they contain exactly the first three simple positive masses and there are no missed low poles. This combines interval root existence with a full-tower sum rule rather than presuming scan completeness.

Directed division now certifies

    1.43894044849258 < m2/m1 < 1.43894044951351.               (1)

The numerical workbench has nine passing controls; the independent directed root-plus-moment combination has sixteen. The mathematical interval certificate concerns the exact selected tree operator, not quantum self-energies or experimental uncertainty.

## 4. Calibrated scale and genuine holdout

Identifying m1 with the registered electron central mass fixes

    L0^-1 approximately 88.75442323 MeV,
    L0 approximately 2.223291789 fm.

The other two tree poles then give

| Quantity | Calibrated tree value |
|---|---:|
| Second charged-lepton mass | 0.735297060 MeV |
| Third charged-lepton mass | 0.867178950 MeV |
| Second/first mass ratio | 1.438940449 |
| Observed muon mass from the registered holdout ratio | 105.6583755 MeV |

No change of overall L0 can repair the ratio. The observed ratio is approximately 143.7 times the predicted ratio. Identifying a higher tower state as the muon instead leaves the two additional low charged modes unexplained and is a different phenomenological hypothesis; it is not a repair within this first-two-generation test.

The charged photon vertex is universal when the bulk-plus-boundary current norm is retained. Thus the lepton-pair threshold ratio 2m2/(2m1) equals the same invariant ratio. A base-local analytic photon counterterm cannot move a nonanalytic pair-production threshold at fixed physical masses. However, local fermion mass/kinetic matching and loop self-energies can move the masses themselves. The threshold version is robust against photon subtraction polynomials, not against arbitrary mass matching. The full electromagnetic current also contains other charged sectors; any tagged leptonic spectral comparison must state how those channels are separated. It is not legitimate to treat the lepton-only cut as the entire measured photon spectral function.

## 5. Exact condition on allowed pole corrections

Write the two corrected poles, before choosing the common mass unit, as m_i^phys=m_i^tree(1+delta_i), with |delta_i|<=epsilon<1. The largest possible ratio is

    R_phys <=R_tree (1+epsilon)/(1-epsilon).

Therefore matching a specified larger R_obs requires

    epsilon >=(R_obs-R_tree)/(R_obs+R_tree).                    (2)

Using the certified tree ratio and the registered empirical central ratio, the right side lies between 0.98617780471064 and 0.98617780472039. In particular, no correction model with epsilon<=0.986 can repair this identification. This is a conditional algebraic exclusion with a certified tree input. No full interacting bound |delta_i|<epsilon has yet been proved, so the result must not be promoted to an unconditional quantum exclusion or a claim that a one-loop uncertainty is already known. Arbitrary finite boundary mass functions would remove the no-fit character unless fixed independently.

## 6. What is and is not a controlled EFT window

The calibrated masses suggest a useful **conditional low-energy measurement window** around 1-2 MeV. The first three lepton-pair onsets are approximately 1.0220,1.4706,1.7344 MeV, while the inverse-moment certificate proves every further lepton mass exceeds .239/L0, approximately 21.21 MeV. At E=2 MeV, EL0 is about .02253 and E/m_next<.095. The electromagnetic expansion parameter from the calibrated alpha is alpha/(4pi) approximately 0.000580705. These are quantitative scale separations for the minimally coupled lepton/photon calculation.

They do not by themselves establish a controlled EFT for the whole S2. The stiffness kappa, other neutral gaps, allowed higher-derivative current coefficients, strong/PQ interactions and finite fermion self-energies still need their own bounds. In particular, the previous scalar-vacuum calculation did not establish that theta=1 is a stationary quantum background. One must either retain the conditional-background label or separately supply and test a physical vacuum/matching prescription. Assuming a cutoff above 2 MeV and bounded omitted operators is an additional EFT hypothesis that must be registered, not inferred solely from a small alpha.

Gravity exposes a separate scale issue. If the old extra benchmark ML0=1 is retained after electron calibration, it gives M approximately 0.08875 GeV. Matching the observed reduced Planck scale near 2.4353e18 GeV instead requires ML0 approximately 2.74386e19. Thus the old Planck-sized radion/messenger benchmark and the new electron calibration cannot both be used unchanged. M was an independent positive input of the general selected action; using measured G is an additional physical calibration. With that calibration, gravitational corrections at MeV energies are parametrically tiny, but the hierarchy ML0 has been supplied rather than derived. The earlier mixed radion benchmark numbers cannot simply be reused at this new value of ML0.

## 7. Actionable paper boundary

The strongest immediate paper is a reproducible **one-scale spectrum holdout and conditional exclusion**: exact frozen input file, directed first-three-pole certificate, one electron scale calibration, unfitted muon/electron ratio, and the exact correction threshold (2). Add the tagged lepton spectral cut as an independently specified observable illustration, with local photon-polynomial freedom and mass-shift freedom kept separate.

Do not advertise it as an experimentally matched unified model, a full interacting vacuum or a UV-complete prediction. The shortest next calculation that could strengthen its physical status is a controlled bound on the first two renormalized fermion pole shifts in an explicitly fixed EFT/matching prescription. Fitting those two masses independently would defeat this particular holdout. A different observed-vacuum solution could be a new hypothesis, but it should be registered before recalculating the holdout rather than selected after seeing its failure.
