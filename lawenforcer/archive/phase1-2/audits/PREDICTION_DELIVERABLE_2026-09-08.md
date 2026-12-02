# A calibrated threshold test of the selected metric-bundle reference

8 September 2026. Immediate deliverable following the photon/regulator/vacuum research passes. This is a new standalone five-page paper and reproducible workbench. Earlier numbered gates, frozen Card and generator data, historical calculations and the 495-page monolith are preserved.

**[COND/NEG] The frozen reference fails the declared electron/muon identification under small relative pole corrections.** At b=1, theta=1, the first two charged-lepton poles have the certified ratio

    1.43894044849258 < m2/m1 < 1.43894044951351.

The empirical muon/electron comparison is 206.7682827(46). After a common length recalibration, accommodating it requires a relative correction allowance of at least approximately **98.6178%** for the two selected poles. The actual full quantum corrections are unbounded in this work. This is a conditional incompatibility of the selected Card and the stated identification, not an unconditional experimental exclusion of S2 or the metric-bundle programme.

## 1. Registration and empirical inputs

The [registration](PREDICTION_TEST_REGISTRATION_2026-09-08.json) was written before the new assembly and photon-contrast calculation. Previous results and rough root diagnostics were already available; no blinded empirical preregistration is claimed. There is no flavour, angle, mass-ratio or higher-coefficient fit in this pass.

| Role | Value or assumption | What it determines |
|---|---|---|
| Selected input | Exact frozen Card, b=1, theta=1, actual S2 domain | Dimensionless classical operator |
| Scale input | Electron mass 0.51099895069(16) MeV | Candidate L0 if the first pole is the electron |
| External-response input | Inverse alpha(0) = 137.035999177(21) | Photon normalization; not a derived coupling |
| Unfitted comparison | Muon/electron ratio 206.7682827(46) | Test of the first-two-pole identification |
| Independent unknowns | Self-energies, finite matching, vacuum displacement, other sectors | Remain explicit theory uncertainties |

The empirical numbers and standard uncertainties come directly from the [NIST CODATA 2022 table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt), verified 8 September 2026. The ratio is used directly, without assuming independent uncertainties for separately quoted masses. The alpha input does not turn the previously required +5.23831166 inverse-coupling matching shift into a calculated small loop correction.

## 2. Computation and directed spectrum certificate

The exact finite transfer matrix represents the full interval operator. It does not truncate the graph to a finite number of modes. The physical entire transfer uses cosh(ell sqrt(M²-lambda²)) and sinh(ell sqrt(M²-lambda²))/sqrt(M²-lambda²), with its continuous zero limit. The new timelike helper has an explicit massless sine/cosine anchor; the historical Euclidean helper and results remain unchanged.

The independent numerical assemblers give

| Quantity | Output |
|---|---:|
| m1 L0 | 0.00575744770870512493 |
| m2 L0 | 0.00828462439134030167 |
| m3 L0 | 0.00977054346137823951 |
| Candidate L0 inverse | 88.7544232 MeV |
| Candidate m2 | 0.735297060 MeV |
| Candidate m3 | 0.867178950 MeV |

Displayed extra digits are diagnostic. The directed existence brackets are [0.005757447708, 0.005757447710], [0.008284624390, 0.008284624393] and [0.009770543460, 0.009770543463]. Their entries are exact decimal interval endpoints.

**[THM/COND]** Write the Euclidean characteristic as M(p)=M0+pM1+p²M2+... . The established positive full-tower product gives

    T = sum_n 1/(m_n L0)^2
      = tr(M0^-1 M2 - (M0^-1 M1)^2/2).

An independent directed interval calculation encloses T inside

    [55219.78896916825284754594138859,
     55219.78896916825284754594138860].

For the deliberately coarse proof use only T<55230. Directed determinant signs establish a root in each of the three disjoint brackets. Reality of the physical characteristic follows from its real symplectic transfers, Hermitian endpoint matrices and Hermitian Weyl/junction reduction; an imaginary interval containing zero is only a consistency check. The guaranteed inverse-square contribution exceeds 55212.57, leaving less than 17.43 for all additional modes. Every additional mass therefore exceeds 1/sqrt(17.43)>0.239 in L0 units. An extra or repeated low root would violate this bound. This certifies the first three simple positive poles and their ordering without a tower cutoff.

Read the [interval moment checker](PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08.py), [root/count checker](PREDICTION_ROOT_CERTIFICATE_2026-09-08.py), their result JSONs, and [independent design/proof review](PREDICTION_DESIGN_REVIEW_2026-09-08.md). These certificates rely on the previously established positive self-adjoint spectral product. They do not construct an interacting quantum spectrum.

## 3. The error threshold is an output, not an assumed loop estimate

If corrected dimensionless masses are mu_i*(1+delta_i), with |delta_i|<=epsilon<1, then after a common length recalibration

    R0*(1-epsilon)/(1+epsilon) <= Rphysical
        <= R0*(1+epsilon)/(1-epsilon).

For the empirical central ratio, the necessary minimum correction allowance is enclosed by

    0.98617780471064 < epsilon_min < 0.98617780472039.

Thus a 10% relative pole-correction bound would make this identification incompatible, as would even a 90% bound. Neither bound is claimed to follow from the present model. The small value alpha/(4 pi) does not alone protect tiny eigenvalues against every scalar/boundary/matching correction. The empirical uncertainty is kept separate, and no sigma significance is assigned without a theory error.

## 4. Why thresholds are the useful photon test

For one minimal unit-charge Dirac channel the positive inverse-response/current spectral density is

    rho_l(s) = [1/(12 pi²)] sum_(4m_n²<s)
               sqrt(1-4m_n²/s)*(1+2m_n²/s).

The logarithm cut and its Feynman-parameter integral give this formula directly. Only finitely many channels are open at finite s. Real local pure-photon polynomials have zero cut, and cannot move thresholds at fixed pole masses. This is the **leptonic contribution**, not the total photon spectral ordering; the selected up/down channels include lighter charged poles.

Once masses and charges are supplied, this is a universal QED result. The bundle-specific content is the linked *unfitted* pole ratio. Local matter-current operators can modify even the cut; independent fermion mass matching can shift the thresholds. Moreover Im(1/Z)=-Im Z/|Z|² depends on real matching, so protection of the inverse-response cut does not automatically protect raw photon-mediated rates.

For comparison, the registered spacelike contrast at q=QL0=.01 is

    D = DeltaZ_l(2q)-4 DeltaZ_l(q) = 0.00904958741123605.

It eliminates c1 q² but changes by 12 c2 q⁴ under an allowed c2 q⁴ local response. Choosing c2=-75413.2284269671 cancels D while retaining zero-momentum calibration. This is a nonidentifiability witness, not an empirical fit. Bounding this contribution alone below 10% requires |c2|<7541.32284270, equivalently a bound on C4/(Lambda L0)^4. That bound and the bounds on higher/current operators have not been derived. The [shape checker](PREDICTION_SHAPE_TEST_2026-09-08.py) records quadrature and high-precision transcription diagnostics separately from these physical uncertainties.

## 5. The controlled-window question and programme placement

After the hypothetical electron calibration, the certified extra-lepton gap exceeds 21.21 MeV. A 1–2 MeV tagged-lepton response calculation lies well below it, while retaining all three light leptons. This is a conditional sector window; unbounded neutral, scalar, boundary and current-vertex effects prevent a certified full-model error budget. Near pair threshold, Coulomb and radiative effects also require treatment. At sqrt(s)/m1=2.5 the diagnostic alpha/beta is about .0122, but this is not a total uncertainty estimate.

The old radion/messenger benchmark at ML0=1 cannot be transported unchanged to this scale while matching Newton's constant: electron calibration with ML0=1 would give M≈.08875 GeV, whereas a Newton-calibrated M gives ML0≈2.74e19. No observed radion is inferred. The independent h'(1) finite scalar-photon coefficient remains invisible to lower reference data, as previously proved in the [matching obstruction](MATCHING_COMPLETION_OBSTRUCTION_2026-09-08.md).

**Inputs removed:** only the common length, conditionally, by replacing it with the electron datum. **Inputs supplied:** measured response normalization and the explicit first-two-pole identification; the Card/angle remain selections. **Now falsifiable:** this fixed identification within an explicitly bounded relative-correction class. **Still missing:** the quantum mass/current matching and stationary-background control needed to promote it to a physical prediction with a complete error bar. The full interacting regulator, coupled quantum vacuum and UV completion remain open.

## 6. Reproduction and artifact ledger

From the repository root:

```text
python audits/PREDICTION_DELIVERABLE_2026-09-08.py --recompute
python audits/PREDICTION_DELIVERABLE_2026-09-08.py --build-pdf
```

The single runner executes the three numerical checks followed by the dependent moment and root certificates and the independent final-review controls. There are 34 numerical controls, 21 interval-certificate controls and 12 independent review controls, all passing. These finite controls remain distinct from the analytic spectral-product and reality proofs. The runner writes the new consolidated JSON, plot and generated LaTeX numbers; the optional PDF build uses cached Tectonic. It requires Python, NumPy, SciPy, SymPy, mpmath and Matplotlib. No network access is required to rerun the calculation.

- [Registration](PREDICTION_TEST_REGISTRATION_2026-09-08.json)
- [Consolidated numerical and certificate result](PREDICTION_DELIVERABLE_2026-09-08_RESULT.json)
- [Photon observable derivation](PREDICTION_PHOTON_OBSERVABLE_2026-09-08.md)
- [Calibration and window derivation](PREDICTION_CALIBRATION_WINDOW_2026-09-08.md)
- [Accepted independent final review](PREDICTION_FINAL_REVIEW_2026-09-08.md)
- [Paper source](../paper/metric_bundle_threshold_test.tex)
- [Standalone paper](../output/pdf/metric_bundle_threshold_test.pdf)
- [Artifact validation](PREDICTION_DELIVERABLE_VALIDATION_2026-09-08.json)

The short paper is a standalone supplement. The preceding 495-page monolith, build records and frozen artifacts retain their prior scope. This pass opens no numbered gate and publishes no release.
