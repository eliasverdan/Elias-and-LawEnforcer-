# Spectral action and the failed gauge relation: reassessment after corrections

10 September 2026. Response to the question whether the recovered algebra and corrected fibre curvature justify reopening the spectral-action route. Historical scripts, gates, canonical files and fitted models are unchanged. The accompanying calculation reads old constants as syntax and does not import or execute old scripts.

**Verdict:** reopening a bounded spectral matching calculation is justified. The old fixed-scale gauge inconsistency reproduces, but a later purported no-scale theorem contains a real beta-function substitution error. The curvature and heat-normalization corrections do not change the leading equal-index gauge ratio by themselves. They can matter through a physically derived spectrum, thresholds, potential and scale determination. No corrected physical spectrum or successful matched model is established here.

## 1. What the algebra does establish

The repaired [finite-algebra paper](../spectral_algebra_paper/y14_cartan_spin_finite_algebra.tex), lines 145–200 and 2097–2188, explicitly states a conditional reconstruction. It uses a KO-six reality requirement, Cartan splitting, a specified envelope/support category with carrier nondegeneracy, a maximal-equalizer selection and a nonzero Majorana coupling. These are not all consequences of the Lorentzian metric alone.

Within that category the Pati–Salam algebra and subsequent Standard Model equalizer are real mathematical results. They do not determine a physical cutoff, scalar potential, compactification, renormalization prescription or family count. The repaired theorem also distinguishes the original Cartan carrier from the standard Yukawa-active finite module: they are not unitarily equivalent. The existence and selection of the latter must not be silently identified with a derived physical transport from the former.

Once the standard physical half-spin representation

    16 = (4,2,1) + (4bar,1,2)

is selected, its Pati–Salam Dynkin indices with T(fundamental)=1/2 are exactly

    T_4 = 2(1/2)+2(1/2)=2,
    T_L = 4(1/2)=2,
    T_R = 4(1/2)=2.

Thus an ordinary common trace gives equal leading gauge weights. The historical factor N_g=12 is 3 families times index 2 times real/KO doubling 2; it is a common multiplicity, not a derivation of three families or of a unification scale.

This distinction matters: algebra and representation fix the group weights in a selected trace. To interpret them as equal renormalized physical couplings at a particular energy requires the action prescription and matching. Even if that equality is explicitly adopted as a physical boundary condition, its low-energy success depends on the fields and masses between that energy and the measured regime.

## 2. What actually failed in Gate 426

[Script 426](../scripts/426_g6p_coupling_relation.py) fixes

    mu0 = 172.69 GeV,
    M_KK = 5.61e9 GeV,
    Lambda = 7.445e14 GeV,
    (g1,g2,g3)(mu0) = (0.4632,0.6478,1.1666),

with g1 in the grand-unification normalization. It imposes equal PS gauge couplings at Lambda, then uses its specified running and finite heavy thresholds. It compares the inverse-coupling differences

    D_L = alpha_2^-1 - alpha_3^-1,
    D_R = (5/3)(alpha_1^-1 - alpha_3^-1).

The two scalar logarithms in the selected threshold formula cancel from D_R-D_L. The heavy-vector thresholds and running remain. Reproducing all six declared variants gives

| Quantity at mu0 | Historical-input replay |
|---|---:|
| D_R-D_L from low-energy anchors | 61.5152 |
| Predicted D_R-D_L, all six variants | 38.4136 to 41.3497 |
| Missing contribution to this difference | 20.1655 to 23.1016 |
| Equivalent central alpha_s diagnostic | 0.023990 |
| Historical alpha_s anchor | 0.108301 |

The disagreement is substantial. It is an inconsistency of the stated boundary condition, scales, content and matching. It is not a theorem excluding spectral actions or the recovered algebra.

Two interpretation corrections are necessary:

- The old approximately 460 "sigma-equivalents" was computed from an experimental-error class, without a statistical model for theoretical errors or the six discrete variants. It is not a defensible global statistical significance for excluding the framework.
- The equivalent alpha_s diagnostic uses fixed heavy-vector couplings, including g4=0.664 taken from measured colour running. It is therefore not a completely independent forward prediction of alpha_s. It remains a valid consistency diagnostic of the chosen numerical package; the disagreement is not erased by this qualification.

At the fixed intermediate scale, tree hypercharge matching

    alpha_1^-1 = (3/5)alpha_R^-1 + (2/5)alpha_4^-1

requires gR approximately 0.4584. The frozen parity value was 0.570. With the script-426 anchors, alpha_R^-1-alpha_L^-1 is approximately 21.1409 at M_KK; the perturbative beta difference can supply only 1.2516 over the fixed PS window. Gate 446's slightly different M_Z anchors give its quoted approximately 21.3. This small anchor difference is unrelated to the large mismatch.

## 3. Newly identified error in the later no-rescue argument

[Script 446](../scripts/446_g6p_reinterpretation.py), lines 150–155, uses

    b_L-b_4 = 2/3

and explicitly attributes it to the Gate-426 table. That table actually contains

| Fork | b_4 | b_L | b_R | b_L-b_4 | b_R-b_L |
|---|---:|---:|---:|---:|---:|
| Conformal, as implemented in 426 | 0 | 0 | 0 | 0 | 0 |
| Perturbative minimal | -31/3 | -3 | -7/3 | 22/3 | 2/3 |
| Perturbative H15 | -5 | 2 | 8/3 | 7 | 2/3 |

The 2/3 is the right-minus-left difference, not the left-minus-colour difference. The minimal row also follows directly from the ordinary one-loop coefficient for three Weyl 16s and complex scalars (1,2,2) plus (4bar,1,2); the new checker verifies this independently.

Using the correct left-minus-colour difference and tree matching at the fixed M_KK gives

    log(mu_pair/M_KK) = 2 pi [alpha_L^-1-alpha_4^-1](M_KK)/(b_L-b_4).

| Fork | Correct logarithm | Colour/left pair crossing |
|---|---:|---:|
| Minimal | 8.70454 | 3.38295e13 GeV |
| H15 | 9.11904 | 5.12049e13 GeV |

Thus the claimed e^96 M_KK pair crossing is erroneous. These numbers are the corrected pairwise diagnostic with tree matching, not a full threshold-matched crossing calculation. In particular they do not make the right coupling meet the other two.

There is a second inconsistency: Gate 446's conformal comparison replaces the Gate-426 row (0,0,0) with b4=0 and bL=-22/3. In the actual frozen Gate-426 conformal row the gaps are constant above M_KK, not monotonically growing. A nonzero constant gap still fails to meet, but the claimed proof was not using the same model.

The broad colour/left no-scale arguments must therefore be withdrawn in their stated form. The separate right/left deficit at the fixed scales survives. Complete, degenerate multiplets with a common threshold preserve the relevant one-loop index differences; that fact does not exclude split thresholds, alternative operator weights or other physical content. Nor does it mean coupling ratios are literally invariant under adding a common inverse-coupling constant: it is the inverse-coupling differences that cancel exactly.

## 4. A diagnostic showing why the scale question remains open

As a separate sensitivity calculation, discard finite threshold corrections and allow BOTH M and U to vary. Retain the two perturbative beta rows and the historical low-energy anchors. Set

    t=log(M/mu0), u=log(U/M).

The two unification difference equations are

    D_L = [(b2-b3)t + (bL-b4)u]/(2 pi),
    D_R = [(5/3)(b1-b3)t + (bR-b4)u]/(2 pi).

They have positive, ordered-scale solutions:

| Fork | Fitted intermediate M | Fitted unified U | g_U |
|---|---:|---:|---:|
| Minimal | 3.99914e13 GeV | 2.33469e15 GeV | 0.52800 |
| H15 | 3.96320e13 GeV | 2.82204e15 GeV | 0.54849 |

This is explicitly a threshold-free one-loop fit using all three measured coupling anchors to determine two scales and a common coupling. It has no gauge-coupling predictive surplus by itself. It changes the old intermediate scale by approximately seven thousand and does not derive a corrected scale from metric curvature. Finite thresholds, two-loop effects, the scalar vacuum and other constraints remain untested here.

Its limited logical value is clear: equal trace weights and these running coefficients are not algebraically incompatible with all positive scales. The old fixed-scale failure cannot be promoted to that universal claim. In the broader literature, [Chamseddine, Connes and van Suijlekom](https://arxiv.org/abs/1507.08161) likewise exhibit one-loop unification for specific spectral Pati–Salam scalar/operator scenarios. Their models and fitted scales do not validate this metric-bundle construction.

## 5. Which later corrections can matter

### 5.1 Full twisted-Dirac gauge coefficient

The Omega^2 term alone does not give the full gauge contribution for a twisted spacetime Dirac square. The later [Gate 599](../gates/500-599/LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md), lines 65–98, already includes

    (4 pi)^-2 (1/360) tr(180 E_F^2 + 30 Omega_F^2).

In its conventions the result is -tr_V(F^2)/(24 pi^2), with the same equal PS indices. It is a real improvement over treating the Omega^2 summand in Gate 539 as the complete normalization. It changes the common coefficient, not the relative indices. The actual Gate-599 operator/background restrictions and cutoff comparison remain part of that result.

### 5.2 Correct curvature versus a convention change

The printed metric on actual variations has R_F=-9 and Lichnerowicz scalar R_F/4=-9/4. The value -36 belongs to G/4. Transporting a metric convention consistently is not a physical mechanism for changing measured coupling ratios. Holding other dimensional inputs fixed while changing the metric defines a different comparison and must be stated.

The earlier assumption that the fibre was flat is a distinct and more substantive error. Genuine curvature can change the spectrum, scalar masses and potential, and hence thresholds and dynamically selected scales. But no physical full-fibre Dirac spectrum was supplied by the curvature calculation; replacing a scalar R in a formula does not determine that spectrum. See [the curvature correction](GATE632_NORMALIZATION_CORRECTION_2026-09-07.md) and [the geometry repair handoff](GEOMETRY_SUPPORT_REPAIR_HANDOFF_2026-09-07.md).

At leading local a4 order for an ordinary twisted Dirac operator, the scalar-curvature cross term with gamma^{mu nu}F_mu nu vanishes under the spin trace. Pure scalar curvature therefore does not split the leading three gauge weights. Curvature times F^2 and related terms appear at a6 and higher. Their values require the relevant operator and cutoff moments; the generic order suppression is curvature divided by cutoff squared only within a controlled expansion. The standard formulas are given in [Vassilevich, equations 4.28–4.29](https://arxiv.org/html/hep-th/0306138v3).

If a product heat trace has one common internal factor multiplying every gauge insertion, even resumming that common curved factor preserves the relative weights. A differential correction needs genuinely different inserted traces, symmetry-breaking masses, profiles or matching contributions. In a nonfactorizing internal operator the appropriate gauge two-point response can involve ordered heat insertions, not merely multiplication by a scalar curvature.

The corrected [monolith](../paper/sm_from_lorentzian_metrics_standalone_clean.tex), lines 28668–28725, already makes this restriction explicit in its "Conditional equality of leading gauge trace indices" proposition. The older claim of equality at every polynomial order is no longer licensed: full higher-order endomorphism, curvature and domain data can distinguish PS factors unless an actual common symmetry controls the entire physical prescription. This is a genuine reopening of an overstrong protection argument, not a computed non-universal correction.

### 5.3 Mellin weights and the cutoff prescription

For the stated positive elliptic fourteen-dimensional benchmark and f(P/Lambda^2), raw Mellin moments f_k=integral u^(k-1)f(u)du correspond to heat weights fhat_k=f_k/Gamma(k). The a0,a2,a4 weights are fhat7 Lambda^14, fhat6 Lambda^12 and fhat5 Lambda^10. The exponential-cutoff check makes the normalization unambiguous.

This correction changes relations between different heat orders, potentially affecting gravity/scalar matching and derived scales. It does not change a ratio between gauge sectors all multiplying the same a4 trace. The old singular normalized cutoff and exact truncation also needed repair. The physical Lorentzian realization, effective dimension and actual trace must be selected before borrowing these benchmark weights. The later five-dimensional graph cannot silently inherit fourteen-dimensional weights. See [corrections C4–C6 and C17](../canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md).

### 5.4 Later non-universal tower work

[Gate 634](../gates/600-699/LR_CHANNEL_SPLIT_GATE_v94.md) did examine a non-universal split-tower logarithm. Its combined coefficient A_R-A_L=-31/9 gives approximately 5.10 inverse-coupling units over the selected window, below the required approximately 21.3. The decisive qualification is that split SU(2)_R doublets were treated through the Cartan U(1)_(T3R) response; it equals full SU(2)_R running only in doublet-complete ranges. This does not provide a ready-to-use restored SU(2)_R threshold.

[Gate 635](../gates/600-699/PRESCRIPTION_ABSORBABILITY_GATE_v94.md) initially left A_DET's provenance unresolved. Its successor [Gate 636](../gates/600-699/ADET_PROVENANCE_GATE_v94.md), section 11, resolved that question: A_DET is a measured colour coupling propagated to a determinant-selected scale, not a freely fitted normalization that can absorb arbitrary theory-side shifts. A common additive shift still cancels from inverse-coupling differences; its effect on other comparisons requires their actual input ledger. These later calculations show that matching was already an identified issue, not that curvature has supplied the missing correction.

## 6. What a real rescue calculation must do

At the old fixed scales, the new corrected operator must supply an approximately 20–23-unit correction to D_R-D_L after the existing terms are counted, and must simultaneously match the independent colour/left channel. Correcting a common normalization cannot do this. Schematically the physical comparison has

    alpha_i^-1(mu) = alpha_U^-1 + running_i + threshold_i.

The common alpha_U term cancels from differences. The physical target is a two-component correction in the L-4 and R-L channels, not a larger common heat coefficient.

There are two legitimate routes to retest:

1. Keep the old scales provisionally, derive the actual sector-dependent thresholds of a specified corrected spectral operator, and compare their two-component correction with the required residual.
2. Revisit the derivation of the intermediate scale, cutoff and scalar spectrum using the corrected geometry and action prescription; then redo matching and running with that independently fixed package.

In either route the physical standard module, operator/domain, admissible cutoff and meaning of the high-scale spectral boundary condition must be explicit. Unknown finite matching constants may be fixed by a stated physical postulate, but they cannot be separately adjusted to the target and still count as a derived gauge relation. A fixed boundary condition need not be RG invariant to define a theory; its subsequent running and thresholds must be computed.

The recommended next calculation is therefore a source-and-matching reconstruction of the spectral model, beginning with the provenance of M_KK and Lambda and the corrected scalar/operator spectrum. It should distinguish derived scales from measured/calibrated inputs and fitted values. There is no need to demand a complete ultraviolet theory before a controlled sector-level test, but missing thresholds must be calculated or bounded at the claimed accuracy.

Other spectral-route issues, including the physical propagation problem and selected scalar-potential instabilities, are separate obligations. A coupling fit alone would not establish a viable vacuum or complete action.

## 7. Verification and scope

The [independent checker](SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.py) passes nine grouped checks, with [machine-readable results](SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.json). It reads frozen script-426 constants through a restricted AST literal evaluator, reproduces the six matching variants, independently reconstructs the minimal beta row, corrects the confused beta difference, and solves the separately labelled threshold-free two-scale diagnostic. Source hashes are recorded. No old executable was imported or run.

Independent internal review confirmed the Gate-446 substitution error and the restricted scope of the curvature and trace statements. This is mathematical and numerical quality control, not empirical validation, an updated precision fit or a proof of a physical rescue.

The threshold-free scale diagnostic was separately reviewed for its running signs, hypercharge matching, minimal representation content and explicit fit-versus-prediction distinction; no blocker was found.

**Assessment:** the original fixed numerical spectral model remains inconsistent with its gauge anchors. The stronger claim that the spectral-action route is irretrievably excluded is unsupported and partly based on an erroneous calculation. The curvature correction is a reason to rebuild the physical spectrum and scale matching carefully; it is not itself a change of the leading gauge trace relation.
