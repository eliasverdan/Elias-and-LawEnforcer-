# A subtraction-independent photon holdout from the actual lepton tower

Date: 2026-09-08. New audit; no frozen action, canon, manuscript, or earlier checker is modified. Companion: `PREDICTION_PHOTON_OBSERVABLE_2026-09-08_CHECKS.py` and `_RESULT.json`.

## 1. Registered scope and outcome

Use the actual accepted S2 lepton characteristic matrix and its augmented bulk/interface/endpoint Hilbert norm, with the existing synthetic validation Card unchanged, `theta*=1`, `b=1`, and the existing dimensionless Card parameters `alpha=s=1`. Here Card `alpha` is not the measured electromagnetic fine-structure constant. Set `L0=1` only as computational units. No observed lepton mass ratio is fitted. The lightest mass may subsequently set the physical length scale through `m1=m_e`; measured `alpha_EM(0)` sets photon response normalization.

The best available observable insensitive to arbitrary real local **pure-photon** subtraction terms is the tagged lepton spectral discontinuity. Its threshold positions encode the unfitted mass spectrum; its single-species shape after mass calibration is universal minimal QED kinematics. The new physical-axis computation gives

| quantity | dimensionless tree result |
|---|---:|
| `m1 L0` | 0.00575744770870512 |
| `m2 L0` | 0.00828462439134030 |
| `m3 L0` | 0.00977054346137824 |
| `m2/m1` | 1.43894044904900 |
| `m3/m1` | 1.69702686949382 |

If the first three states are identified with electron, muon, and tau, the registered tree benchmark fails its first holdout: the measured muon/electron mass ratio is 206.7682827(46). This is a failure of that declared benchmark and identification, not a proof against every metric-bundle action or arbitrary quantum rematching. No complete quantum mass uncertainty is supplied, so no full-theory statistical significance is assigned. [NIST 2022 adjusted constants](https://physics.nist.gov/cuu/pdf/all.pdf).

## 2. Timelike continuation and exact cut normalization

Write the minimally coupled charge-one complex Dirac contribution in the conventions already established in `PHOTON_FERMION_MATCHING_2026-09-08.md`:

\[
 Z_\ell(Q^2)-Z_\ell(0)
 =-\frac1{2\pi^2}\sum_n\int_0^1dx\,x(1-x)
 \log\!\left(1+\frac{Q^2x(1-x)}{m_n^2}\right).
 \tag{1}
\]

Each signed mass pair counts as one physical complex Dirac species. The exact lepton determinant already contains all three families, so no additional family factor is inserted. There is no color factor. The constant unbroken photon acts by unit charge; normalization of a mode uses the same augmented norm in its kinetic term and current. A small bulk profile is therefore not permission to discard a canonically normalized unit-charge state.

Continue `Q²=-s-i0`. For `s>4m_n²`, let `beta_n=sqrt(1-4m_n²/s)`. The logarithm has imaginary part `-pi` between `x_±=(1±beta_n)/2`, and the exact integral is

\[
 \int_{x_-}^{x_+}x(1-x)dx
 =\frac{\beta_n(3-\beta_n^2)}{12}.
\]

Consequently the positive spectral convention is

\[
 \rho_\ell(s):=\frac1\pi\operatorname{Im}Z_\ell(-s-i0)
 =\frac1{12\pi^2}\sum_{4m_n^2<s}
 \beta_n\left(1+\frac{2m_n^2}{s}\right),
 \qquad R_\ell(s):=12\pi^2\rho_\ell(s).
 \tag{2}
\]

Equation (2) is derived directly from (1); no external normalization formula is imported. The spectrum of the compact internal self-adjoint problem is discrete, so only finitely many modes contribute at any fixed finite `s`. Once the low-spectrum count is established, the remaining infinite tower has **exactly zero absorptive contribution** at this one-loop energy, rather than a merely small tail.

This is the tagged lepton current contribution. It is not the full photon propagator, an inclusive cross section with initial-state radiation already unfolded, or a sum over quark, vector, sigma, ghost, gravity, and multiparticle cuts. In particular, a gauge-fixed non-Abelian background-field coefficient should not be relabeled a positive measured inclusive spectrum. In an experimental application one must specify the tagged final state, current normalization, local large-base scattering prescription, and radiative unfolding.

The subtraction protection applies to the discontinuity of the inverse-response coefficient `Z`, equivalently to the specified current correlator. It does not say that the discontinuity of a dressed propagator `1/Z` is unchanged: `Im(1/Z)=-Im(Z)/|Z|²` still depends on the real matching part. Similarly a raw photon-mediated rate contains propagation and possible contact contributions. Extraction of the current spectrum must account for them. Threshold **locations** are the simpler holdout, provided the charged masses themselves are fixed by the registered matching prescription.

## 3. The physical-axis numerical extension

The previous transfer helper was written for real Euclidean momentum. Its test `k>1e-12` does not implement analytic continuation when `k=sqrt(p²+w²)` is imaginary: it selects the zero-limit branch for some massless-bulk channels. The new checker replaces that helper **at runtime only** by an entire extension using `abs(k)>1e-12`, with `sinh(ell*k)/k` and the continuous value `ell` at zero. The previous Euclidean calculation is unchanged; its helper is not claimed valid off its original domain.

Two independent logarithmic scans on `[10^-6,0.1]`, with 1200 and 2400 points, give the three roots in the table. Brent refinement agrees to a maximum `3.02e-16`. Every reported root is also checked using the smallest singular value of the unreduced 24 by 24 matching matrix, and the characteristic phase is checked on the physical axis. The entire extension agrees with the original helper at four Euclidean momenta and gives the exact sine/cosine massless transfer on the physical axis. The old helper fails the latter off-domain negative control.

These author scans are numerical diagnostics, not directed-rounding root enclosures or a certified count: sign scans can miss even-multiplicity roots. The companion result explicitly records that limitation. Independent artifacts now close this counting issue: `PREDICTION_ROOT_CERTIFICATE_2026-09-08.py` and `PREDICTION_INVERSE_MOMENT_CERTIFICATE_2026-09-08.md` combine three directed sign brackets, exact characteristic reality, and a directed positive full-tower inverse-square moment. They establish that these are exactly the first three positive masses, each simple, and every additional mass exceeds `0.239/L0`, under the operator/product hypotheses stated there. Thus the listed low-energy one-loop lepton cuts have no omitted internal spectral contribution. This conclusion comes from that separate certificate, not from promoting the present scans to a proof.

The threshold calculation uses stable poles and the minimal one-loop approximation. It does not resolve the weak instability of the physical muon, resonance definitions, or the complete inclusive interacting spectrum.

## 4. Which finite counterterms cancel, and which do not

For every finite EFT truncation, a real local pure-photon polynomial `a0+a1 Q²+a2 Q⁴+...` has identical upper and lower boundary values and hence zero discontinuity. This removes the constant photon matching ambiguity as well as arbitrary real `F box^k F` terms from (2). Heavy matching contributions analytic below their first physical threshold have the same property.

A spacelike finite difference is less protected. If `S(Q)=Z(Q)-Z(0)`, then `S(2q)-4S(q)` cancels a local `Q²` term, but a local `a2 Q⁴` term contributes `12 a2 q⁴`. One must state an EFT order and the size of the first retained unknown coefficient before assigning a prediction error to such a difference. The checker also verifies the corresponding central second-difference identity.

There is **no independence from all Wilson coefficients**. Local charged-matter/current operators alter the same cut, for example a derivative-current coupling to `partial_nu F^{nu mu}` or a low-energy Pauli coupling. A full unbroken gauge realization can impose further suppression; it cannot be silently assumed. Parametrize the on-shell current by `F1=1+a(s)` and `F2=b(s)`. Angular integration of the spin-half form-factor decomposition gives

\[
 R_n=\beta_n\bigl(|G_M|^2+(2m_n^2/s)|G_E|^2\bigr),\quad
 G_M=F_1+F_2,\quad G_E=F_1+\frac{s}{4m_n^2}F_2.
 \tag{3}
\]

Only the kinematic decomposition, not hadronic dynamics, is used here. [Brodsky, Carlson, Hiller and Hwang, equations (1)–(3)](https://arxiv.org/pdf/hep-ph/0310277).

Writing `u=m_n²/s`, direct expansion of (3) gives

\[
 \frac{\delta R_n}{R_{n,\mathrm{Born}}}
 =2\operatorname{Re}a(s)+\frac3{1+2u}\operatorname{Re}b(s)
 +O(|a|^2,|ab|,|b|^2).
 \tag{4}
\]

For example define matching conventions by `a=c_D s/Lambda²` and `b=c_P m_n/Lambda`; then (4) is an explicit symbolic error contribution. Neither `alpha_EM(0)` nor the charge Ward identity determines `c_D` or `c_P`. Field redefinitions may shift a derivative-current operator into contact interactions; an experimental response must retain that accompanying matching rather than claim the ambiguity disappeared. Mass counterterms also shift threshold locations. Large arbitrary rematching removes the no-fit content rather than rescuing a successful prediction.

## 5. Energy window and error budget

The diagnostic first-channel window is

\[
 0.0115148954174102<E L_0<0.0165692487826806.
\]

An interior range `2.2 m1 <= E <= 2.5 m1` has `beta1` between about 0.4166 and 0.6. This avoids the parametrically singular Coulomb region `beta~alpha_EM`. Some reproducible minimal values are:

| `E/m1` | open scanned lepton channels | `R_ell` |
|---:|---:|---:|
| 2.2 | 1 | 0.588745637744 |
| 2.5 | 1 | 0.792000000000 |
| 3.0 | 2 | 1.323344572657 |
| 3.5 | 3 | 2.075143692562 |
| 4.0 | 3 | 2.568227300006 |

The following errors must remain distinct:

| source | present status |
|---|---|
| Low-root arithmetic | Two scan refinements, full-matrix residual, and independent calculation agree; no rigorous enclosure/count claimed here. |
| Unopened one-loop lepton tower | Exactly zero cut if the claimed low-spectrum count is established. |
| Local pure-photon subtraction | Exactly zero discontinuity at each finite real local EFT order. |
| QED higher loops and soft radiation | Require an inclusive prescription and calculation; `alpha_EM/pi` and threshold-enhanced `alpha_EM/beta` are power-counting guides, not certified numerical bounds. |
| Higher matter-current terms | Explicit unknown contribution (4); coefficients and matching scale are not calibrated by `alpha_EM(0)`. |
| Mass matching and other interactions | Quantum shifts and scalar/gauge/gravity couplings require their own controlled matching/error estimates. |
| Physical interpretation | Finite-base to local scattering conversion and lepton tagging are assumptions to implement. |

A controlled EFT use additionally needs `E<<Lambda_EFT`, `E<<M_grav`, and bounded relevant current and interaction coefficients. Existing S2 data do not yet establish a numerical all-sector cutoff or those coefficient bounds. Thus this note supplies a conditional energy window and an explicit error structure, not an unconditional percent-level prediction band. No old illustrative choice `M L0=1` is retained after physical length and Newton normalization are calibrated independently.

## 6. Identifiability and reproduction

Calibrating `alpha_EM(0)` and `m1=m_e` uses two external inputs with different roles: response normalization and one length scale. Neither changes `m2/m1` at this fixed tree Card. The second threshold ratio is therefore a legitimate holdout of this benchmark. Calibrating every charged mass first would remove that test: the remaining function (2) would mainly test minimal QED, not the metric-bundle origin. Future radion/messenger relations could supply further independent holdouts only after their own calibration map and quantum errors are controlled.

Run from the workspace root:

```text
python audits/PREDICTION_PHOTON_OBSERVABLE_2026-09-08_CHECKS.py
```

Fourteen author controls pass, including exact symbolic checks of (4) and the `12 a2 q^4` residual. The result records hashes of the frozen input Card and original fermion checker, the physical-axis continuation convention, root scans, and spectral rows. The deliverable is a reproducible discriminating benchmark with an unsuccessful first mass-ratio holdout, together with the precise subtraction protection and the remaining matter-matching limitations.
