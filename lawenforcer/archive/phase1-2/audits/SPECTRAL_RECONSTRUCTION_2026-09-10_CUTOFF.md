# Provenance of the spectral determinant cutoff

10 September 2026. Bounded reconstruction of the cutoff side of the Gate-426 gauge calculation. No historical source was modified, imported or executed. The numerical replay below is an independent evaluation of the displayed scalar equations, not a new spectrum, vacuum scan or physical fit.

**Finding:** the frozen `Lambda_det=7.445e14 GeV` is a model-conditional solution using the measured Planck and QCD normalizations, a supplied scale ratio, an isolated two-loop running prescription and a chosen vacuum-weight-to-scale equation. Its determinant prefactor includes an exact rational of a shifted-cover model whose identification with the actual quotient spectral functional already failed. It is not a scale selected by the finite algebra or by the corrected scalar curvature alone.

## 1. The numerical chain actually used

[Script 426, lines 58–66](<<repo>/scripts/426_g6p_coupling_relation.py:58>) freezes `Lambda=7.445e14` and `M_KK=5.61e9`; it does not derive either.

The earlier actual fixed-point implementation is [script 106, lines 201–221](<<repo>/scripts/106_actual_dvac_w4_relative_determinant.py:201>). Define

```text
a = sqrt(135) exp(-57/4),
M3 = a Lambda,
A3(Lambda) = 1/0.1180 + [7/(2 pi)] log(a Lambda/91.1876),
A4iso(Lambda) = sqrt[A3(Lambda)^2
                    + (-477/2)/(4 pi^2) log(1/a)],
Dvac = exp(-V) 189^(-1/11),
Lambda = (2.435e18 GeV) Dvac exp[-pi A4iso(Lambda)/12].
```

Here `A4iso` means an inverse gauge coupling, not a Seeley–DeWitt heat coefficient `a4`. The square-root expression integrates the isolated colour two-loop term with zero one-loop colour coefficient. It is not the full coupled product-group running and threshold system.

The recorded inputs are reduced Planck mass `2.435e18 GeV`, `alpha_s(M_Z)=0.1180`, and `M_Z=91.1876 GeV`. They are empirical normalizations in this calculation, not metric-bundle predictions. The original monolith writes exactly this chain at [lines 19952–20004](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:19952>).

Independent bisection of these equations gives:

| Determinant exponent | Lambda (GeV) | a Lambda (GeV) |
|---|---:|---:|
| V=0.50 | 7.45881811487e14 | 5.61229555799e9 |
| V=977/1944 | 7.44413675390e14 | 5.60124874928e9 |

The specific later `7.445e14` is traceable to [script 197, lines 474–476](<<repo>/scripts/197_vcw_next_digit_equivariant.py:474>), which applies

```text
7.46e14 * [exp(-977/1944)/exp(-0.50)]^0.766
= 7.44531704069e14.
```

This is a sensitivity update of the rounded earlier central value, rather than a new exact fixed-point solve. The frozen `5.61e9` retains the earlier rounded intermediate scale. Their approximately 0.16% ratio inconsistency is minor relative to the unresolved model issues, but the pair is not an exact four-digit common solve.

## 2. What supplies the ingredients

| Ingredient | Actual source and status |
|---|---|
| Planck mass and alpha_s | Measured dimensional and coupling inputs. They supply the absolute unit and most of the exponential suppression. |
| a=sqrt(135) exp(-57/4) | Imported dimensionless radius/Morse relation. The cutoff solve assumes it; it does not independently derive the compactification or stabilize its radius. Its separate provenance belongs to the intermediate-scale audit. |
| Fractional exponent pi A4/12 | Follows algebraically from the selected charge CS=1/24 and S=8 pi^2 CS/g4^2 with A4=4 pi/g4^2. Selecting the physical saddle, lift, sector and its coupling is additional to this algebra. |
| b1=-477/2 and b0=0 | Coefficients of the supplied fermion content 3 Weyl 16s plus 2 Weyl 45s, without coset scalars in those loops; not the minimal three-family scalar branch used in another Gate-426 fork. |
| Morse gap 189 | Gap p(2q-p) of the supplied Witten/Morse operator with p=9,q=15. This conditional spectral calculation is distinct from selecting that operator as a physical fluctuation operator. |
| Trace factor 189^(-1/11) | Also uses the selected projectivized determinant-density normalization and the 9+2 channel list. Raw determinant multiplicativity alone does not imply the 1/11. |
| V=977/1944 | Exact Bernoulli arithmetic for the committed shifted-cover spectrum and counts, with the selected orientation. Its quotient-spectrum identification is not established; Gate 397 records the negative result. |
| Drest=1 | Conditional cancellation of the specified BRST, reference, zero-mode and boundary complement. Applying it physically requires those complete paired operators, domains and measures. |
| Lambda=Mred Dvac exp(-S) | The chosen Planck-normalized, dimension-one cutoff identification. A dimensionless saddle weight by itself does not prove that it is the physical spectral cutoff in precisely this equation. |
| Physical profile f, trace and matching | Additional spectral-action data. No cutoff moment is directly used in the scalar fixed-point implementation above. |

The fractional-saddle formula is recorded at [monolith lines 28815–28836](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:28815>). This audit does not independently prove the global saddle/topological identification.

The two-loop coefficient is derived for a *specified content*: [script 398, lines 140–151](<<repo>/scripts/398_45_sector_yukawa_display.py:140>) computes the SU(4) contribution from twelve fundamental-type copies in total, two adjoints and eight antisymmetric copies. [The monolith, lines 29056–29090](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:29056>) explicitly says Weyl fermions only and no coset scalars. Reusing its resulting cutoff in the different minimal/H15 beta-function forks is a sensitivity exercise unless the cutoff is recomputed consistently for each full physical model.

The underlying transmutation equation and the quotient of collective coordinates are exhibited at [monolith lines 19921–19949](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:19921>) and [20276–20321](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:20276>). They should be retained as named physical identification premises in a reconstruction, rather than inferred solely from dimensional analysis or the existence of a finite determinant.

## 3. The determinant prefactor has a real unresolved physical identification

The chronology matters.

- [Script 104, lines 14–32 and 98–116](<<repo>/scripts/104_lambda_det_reverse_engineering_audit.py:14>) exposed the older exponent 1.03 as back-solved from the target `4.970e14`. That historical calibrated central value is not the later Gate-426 input.
- [Script 106's correction header](<<repo>/scripts/106_actual_dvac_w4_relative_determinant.py:1>) and scripts 129/130 switched the magnitude discussion to a Casimir-energy calculation and the approximate exponent 0.50, giving `7.46e14`.
- [Script 197, lines 92–125](<<repo>/scripts/197_vcw_next_digit_equivariant.py:92>) exactifies the chosen assembly:
  `f_spin=25/972`, `f_vec=53/486`, `Nferm=3*11+2*20=73`,
  `V=(73 f_spin-8 f_vec)/2=977/1944`.
  The eight here are charged gauge weights; they are not the separate `N_g=12` leading gauge-index multiplicity.
- [Gate 397, lines 25–60](<<repo>/gates/300-399/LAYER_B_SHIFTED_TOWER_GATE_v94.md:25>) identifies those towers as round-cover degeneracies with frequencies shifted by plus/minus one third. The actual quotient-equivariant energy has different species-dependent magnitudes and even a different vector sign. Its energy, zeta(0), and tested log-determinant assemblies do not recover the committed rational. The gate explicitly classifies both the normalization and the cutoff precision as model-postulate-conditional within the tested family.

Thus the later exact rational removes arithmetic ambiguity *inside that model*. It does not turn the model into a derived physical quotient determinant. Nor may a Casimir energy be substituted directly for a dimensionless determinant without specifying the spacetime operator, time/volume normalization and subtraction linking them.

There is also a sign premise. The recorded compact thermal/causal grading yields the raw orientation `-977/1944`; the committed positive orientation is its global reciprocal and is attributed to the named stationary principle (S), not obtained from a change of determinant modulus by a Feynman contour. This is stated at [monolith lines 19863–19917](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:19863>). It is part of the retained model input ledger.

Some monolith summaries still describe 0.50 as the value on the “actual S3/T* towers” or the full prefactor as parameter-free ([lines 20425–20435](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:20425>)). That wording must be read subject to the more specific Gate-397 correction, not used to erase it.

## 4. The trace normalization needs more than a channel count

The supplied Morse operator does have the stated gap: [script 106, lines 20–31 and 63–75](<<repo>/scripts/106_actual_dvac_w4_relative_determinant.py:20>). The next step is stronger. [Monolith lines 20024–20058](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:20024>) distributes the raw paired scaling weight two over eleven channels by adopting a projective determinant density.

[Script 195, lines 60–80](<<repo>/scripts/195_det4_channel_sensitivity.py:60>) checks direct-sum multiplicativity and then inserts division by eleven. These are different operations. For example,

```text
Q = diag(I9, Delta, Delta)
det Q = Delta^2,
(det Q)^(-1/2) = Delta^(-1).
```

The desired `Delta^(-1/11)` instead uses `(det Q)^(-1/22)`. Multiplicativity does not itself select this additional eleventh-root prescription. This finite example does not rule out an independently justified physical normalized density; it shows exactly which choice remains to be justified.

The source openly retains separation of the conformal scale channel and inclusion of both Witten parities as inputs ([script 195, lines 151–154](<<repo>/scripts/195_det4_channel_sensitivity.py:151>)). Its “less than five percent” estimate varies the list by one channel within the already adopted normalization. It is not an uncertainty bound covering the physical normalization question, the continuum/reference cancellation or alternative determinant definitions.

Similarly, the `Drest=1` argument uses cancellation of paired eigenvalues and a specified orbit/phase treatment ([monolith lines 20173–20228](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:20173>)). The current foundation separately keeps the full Lorentzian BV spectral trace and domain problem open; a conditional cancellation is not its solution ([foundation, S5–S7](<<repo>/canon/FOUNDATION_CONTRACT_v94.md:142>)).

## 5. A_DET=28.621 is a different, measured normalization

The later `A_DET` constant is easy to misread as a determinant prediction. [Gate 636, lines 27–49](<<repo>/gates/600-699/ADET_PROVENANCE_GATE_v94.md:27>) reconstructs it as

```text
1/alpha_s(MZ) = 8.4746,
one-loop run to fixed M3 = 5.61e9: 28.456,
five-flavour interval correction: +0.068,
two-loop QCD: +0.364,
selected coloured soft scalars: -0.267,
total: 28.621.
```

The code is [script 188, lines 63–86 and 90–151](<<repo>/scripts/188_two_scale_decision_alpha4.py:63>); the value is copied into script 196 and [script 197, line 447](<<repo>/scripts/197_vcw_next_digit_equivariant.py:447>). “DET” labels the endpoint scale, not the origin of the coupling.

This downstream corrected run-up is not inserted back into the displayed script-106 fixed-point calculation, which uses its own one-loop QCD plus isolated PS two-loop formula. A reconstruction must choose one consistent matching/run-up package; the names do not establish that the historical versions already implement one.

## 6. Curvature, cutoff moments and what can actually change

Neither the scalar curvature R_F nor a cutoff moment occurs explicitly in the implemented fixed-point equations. Therefore replacing -36 by -9 does not automatically rescale this historical numerical output. It can affect a reconstructed physical operator, masses, normalized units, determinant and the ratio a, but those effects require an actual recalculation.

The corrected geometry distinguishes the printed variation metric (R_F=-9) from the generator metric G/4 (R_F=-36), and rejects the flat-fibre premise ([foundation, lines 124–125](<<repo>/canon/FOUNDATION_CONTRACT_v94.md:124>)). The historical shifted round-cover proxy is not a computation of the complete curved metric-fibre spectrum.

The physical spectral profile remains an AX-SA input. Its fourteen-dimensional benchmark weights are `fhat7 Lambda^14`, `fhat6 Lambda^12`, and `fhat5 Lambda^10`, with `fhat_k=f_k/Gamma(k)`. The unregularized `p_u/p_0` is not normalized because `p_0` diverges; the repaired gapped benchmark gives a family indexed by a separately specified positive tau. See [monolith lines 16087–16139](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:16087>).

A simple mathematical normalization check reinforces this point: replacing `f(u)` by `f(c u)` and `Lambda` by `sqrt(c) Lambda` leaves `f(P/Lambda^2)` unchanged. A numerical cutoff becomes physical only after its profile/unit convention and its relation to masses or matching scales are fixed. This is not an extra freedom once those data have been fixed; it is why the identification cannot be inferred from the symbol Lambda alone.

At the fixed imported a, changing only Dvac moves Lambda and M3 together. It cannot independently adjust the intermediate/unified ratio. A credible reopening must reconstruct the physical operator and determinant normalization, retain measured inputs explicitly, and either justify a or recompute it together with the cutoff. The exact arithmetic is reusable; the missing physical identifications are the substantive work.

## Scope of this audit

This note verifies provenance and exposes the normalization steps that the literal constants conceal. It does not audit every upstream K3/ADE or fractional-charge theorem, prove an alternative normalization, compute a corrected full determinant or assert that every completion fails. The scalar replay reproduces the selected historical equations; it is not their physical validation.

