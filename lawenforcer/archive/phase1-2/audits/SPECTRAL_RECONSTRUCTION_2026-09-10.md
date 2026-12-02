# Reconstruction of the two spectral scales and heavy spectrum

10 September 2026. Source reconstruction following the spectral gauge reassessment. Historical papers, gates, scripts and outputs are unchanged. This report reconstructs the equations actually used, checks their arithmetic independently and identifies the physical assumptions needed to join them. It does not claim to have computed a new physical spectrum or rescued the gauge relation.

**Result: the two scales and the heavy spectrum were not outputs of one demonstrated physical spectral model.** The historical gauge test combined a determinant-based cutoff prescription, an assumed radius potential and a separately selected local Pati–Salam matching action. Each has useful conditional calculations. Their assembly into one physical theory is the unresolved step.

The detailed source trails are in the [cutoff note](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_CUTOFF.md>), [intermediate-scale note](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_INTERMEDIATE.md>) and [heavy-spectrum note](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_SPECTRUM.md>). They separate explicit historical assumptions from new audit inferences.

## 1. What the historical gauge test actually consumed

[Script 426](<<repo>/scripts/426_g6p_coupling_relation.py:58>) inserted

\[
\Lambda_{\det}=7.445\times10^{14}\ {\rm GeV},\qquad
M_3=M_{\rm KK}=5.61\times10^9\ {\rm GeV}.
\]

It did not solve for these scales. Its heavy thresholds came from a local Pati–Salam (PS) action with a symmetry-breaking field \(\Delta\) and magnitude \(w\). It tested two different identifications, \(w=M_{\rm KK}\) and \(m_X=M_{\rm KK}\). Neither identification is a derived equivalence between the compact radius and a scalar expectation value.

| Quantity | How it was supplied | What is genuinely calculated | Missing physical identification |
|---|---|---|---|
| Absolute cutoff \(\Lambda\) | Planck-normalized determinant/saddle equation, with measured colour coupling | A self-consistent scalar root within that prescription | The physical determinant, normalization, saddle-to-cutoff relation and consistent running inventory |
| Intermediate scale \(M_3\) | \(\sqrt{135}e^{-57/4}\Lambda\) | Stationary point of an adopted one-variable radius potential | The collective deformation, physical kinetic norm, anomaly coefficient and finite potential |
| Breaking magnitude \(w\) | Parameter in a positive selected PS scalar potential | Rank-one vacuum orbit at the supplied magnitude | A derivation of \(w\), or of \(wR_3\), from the same geometry/action |
| Heavy vector masses | Canonical covariant derivative at that vacuum | Mass ratios at fixed \(g_4,g_R,w\) | Absolute scale and consistent measured/high-scale coupling match |
| Heavy scalar masses | Hessian of a selected potential, or a different finite spectral sector | Conditional eigenvalues and some ratios | Coefficients, complete stable vacuum, canonical normalization and transport between sectors |

An algebra can constrain representations and gauge trace indices without fixing these other data. Specifying its physical representation, Dirac operator, domain, spectral profile and reduction is additional work.

## 2. The lower scale: the hierarchy is in an ansatz

The historical chain is

\[
\widehat R_1^{-1}=\sqrt{135}\Lambda,
\qquad
V(R_3)=\frac{A}{R_3^4}
\left[1-\frac1{14}\log\!\left(\frac{R_3}{\widehat R_1}\right)\right],
\]
\[
\log(R_{3*}/\widehat R_1)=14+\tfrac14=\tfrac{57}{4},
\qquad
\frac{M_3}{\Lambda}=\sqrt{135}e^{-57/4}
=7.52437648\times10^{-6}.
\]

The differentiation is correct. With positive \(A\), the supplied potential has a local radial minimum. It is not a stability proof in all scalar/gravitational directions.

The integer 14 enters by assuming

\[
R_3/\widehat R_1=\Omega^{14}.
\]

Fourteen-dimensional volume scales this way under a homothety; a particular radius does not automatically do so. The [corrected manuscript explicitly calls this an ansatz and not a theorem](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:17082>). A physical collective deformation relating these quantities is missing. Replacing 14 by an adjustable number could move the scale, but would not derive it.

There is a second assumption: the reduced logarithmic anomaly coefficient is identified with the chosen compact Casimir coefficient. Scripts 45–46 assign this equality; they do not compute the full fourteen-dimensional heat coefficient from an independently specified physical operator. The [intermediate-scale note](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_INTERMEDIATE.md>) traces the assignments and the lower-dimensional multiplet arithmetic separately.

Most importantly, even a derived anomaly slope would not settle the radius. For

\[
V(R)=\frac{C-D\log(R/R_0)}{R^4},\qquad D>0,
\]
\[
\log(R_*/R_0)=\frac CD+\frac14,
\qquad M_*=R_0^{-1}e^{-C/D-1/4}.
\]

The old choice is \(C=A,D=A/14\). A finite change \(\delta C=0.1A\), with \(D\) fixed, multiplies the inverse radius by \(e^{-1.4}=0.2466\). This is a sensitivity calculation, not a proposed correction: the actual allowed finite terms and their matching conditions must come from the selected theory. The absolute potential matters exponentially.

### The reference scale also needs reconstruction

The number 135 is \(pq\), the second derivative at the minimum of the supplied Morse function

\[
W(u)=A e^{pu}-qu,\qquad p=9,\ q=15.
\]

Identifying \(pq\Lambda^2\) with a spacetime pole mass assumes a physical kinetic normalization. The related Witten operator \(-\partial_u^2+(W')^2-W''\) has a different first gap, \(p(2q-p)=189\), and a continuum beginning at \(q^2=225\). These are distinct conditional operator results, not a complete physical particle spectrum.

The old geometric argument for the powers 9 and 15 is particularly vulnerable to the corrected geometry. For the original DeWitt metric, scaling a metric point \(q\mapsto cq\) is an isometry. In the logarithmic trace coordinate the intrinsic metric and volume density are independent of that coordinate. Consequently the asserted growing shape volume and measure weight do not follow from that intrinsic ray. A separately weighted measure or additional physical action could produce such a potential, but must be specified and justified. See the [exact common-deformation audit](<<repo>/audits/METRIC_BUNDLE_COMMON_DEFORMATION_2026-09-10.md>).

This is a more substantive issue than replacing a printed curvature number. It affects the original geometry-to-potential argument.

## 3. The upper scale: a conditional root with measured inputs

Writing \(\rho=\sqrt{135}e^{-57/4}\), the implemented equation was

\[
\Lambda=M_{\rm Pl}^{\rm red}\,
e^{-V_{\rm CW}}189^{-1/11}\,
\exp[-\pi A_4^{\rm iso}(\Lambda)/12],
\]
\[
A_3(\Lambda)=\frac1{0.1180}+\frac7{2\pi}
\log\!\left(\frac{\rho\Lambda}{91.1876\ {\rm GeV}}\right),
\quad
A_4^{\rm iso}(\Lambda)=
\sqrt{A_3(\Lambda)^2+\frac{-477/2}{4\pi^2}\log(1/\rho)}.
\]

Here \(A_4^{\rm iso}\) denotes an inverse gauge coupling, not a heat coefficient. The equation uses measured \(M_{\rm Pl}^{\rm red}=2.435\times10^{18}\) GeV and \(\alpha_s(M_Z)=0.1180\). Because the colour running uses \(M_3=\rho\Lambda\), the cutoff calculation already presupposes the lower-scale relation. The two scales are not independently predicted and subsequently compared.

The [cutoff audit](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_CUTOFF.md>) finds three substantive qualifications:

1. **The determinant exponent is model-conditional.** The rational \(V_{\rm CW}=977/1944\) is exact in a chosen shifted round-cover tower model. Gate 397 already found that the tested actual quotient spectral functionals do not reproduce it. A Casimir energy also needs an explicit operator/time-volume/subtraction map before becoming the proposed dimensionless determinant exponent.
2. **The eleventh root is an additional normalization prescription.** A gap of 189 and a channel count do not by determinant multiplicativity alone force \(189^{-1/11}\). The source adopts a normalized projective determinant density. Its physical selection requires justification.
3. **The running content must match the spectrum.** The isolated colour coefficient \(-477/2\), with vanishing one-loop coefficient, uses three Weyl 16s plus two Weyl 45s. It is not automatically the running of the minimal PS scalar branch used in the later threshold test. Each proposed complete inventory needs a consistent recalculation.

The chosen saddle-to-cutoff relation, determinant orientation, complement cancellation and physical profile normalization remain explicit premises too. Using measured inputs is legitimate; describing those inputs or the full prescription as derived from the algebra would not be.

Independent re-solving gives:

| Exponent used | \(\Lambda\) (GeV) | \(M_3=\rho\Lambda\) (GeV) |
|---|---:|---:|
| Earlier calibrated \(1.03\) | \(4.9702523\times10^{14}\) | \(3.7398049\times10^9\) |
| Rounded model value \(0.50\) | \(7.4588181\times10^{14}\) | \(5.6122956\times10^9\) |
| Rational model value \(977/1944\) | \(7.4441368\times10^{14}\) | \(5.6012487\times10^9\) |

The later printed \(7.445\times10^{14}\) came from a sensitivity update of a rounded root. The frozen \(5.61\times10^9\) retained the earlier rounding. This small inconsistency is not the gauge-coupling problem.

## 4. The heavy spectrum: derived ratios in a selected local action

[Gate 342](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:395>) expressly introduced a positive matched PS action. It did not derive that action from the unmodified transferred finite spectral potential.

Its breaking potential is

\[
V_\Delta=\lambda_\Delta(r-w^2)^2+
\frac{\kappa_\Delta}{2}
\left[r^2-\operatorname{tr}\!\left[(\Delta^\dagger\Delta)^2\right]\right],
\quad r=\operatorname{tr}(\Delta^\dagger\Delta),
\]

For positive \(\lambda_\Delta,\kappa_\Delta\), its minima are rank one with magnitude \(w\). This is useful: the orbit and breaking pattern follow from the chosen potential. The parameter \(w\) itself remains supplied.

With the displayed canonical kinetic terms, the principal tree masses are

| Physical modes | Mass squared |
|---|---|
| Six broken colour/lepton vector directions \(X\) | \(g_4^2w^2/2\) |
| Two charged right vectors \(W_R\) | \(g_R^2w^2/2\) |
| One neutral vector \(Z_R\) | \(w^2(g_R^2+3g_4^2/2)/2\) |
| One radial scalar | \(4\lambda_\Delta w^2\) |
| Six real components of a coloured scalar \(\Delta_3\) | \(\kappa_\Delta w^2\) |
| Heavy weak doublet \(H_2\) | Approximately \(\lvert\lambda_R\rvert w^2\) on the specified one-light-doublet tuning surface |

These formulas come from covariant derivatives and the canonically normalized Hessian; they are worth retaining. Their absolute values need \(w\), gauge couplings and scalar coefficients. At the illustrative supplied values \(w=5.61\times10^9\) GeV, \(g_4=0.664,g_R=0.570\), the three vector masses are approximately \(2.634,2.261,3.939\times10^9\) GeV.

Three distinctions prevent an apparent spectrum from becoming a false derivation:

- **Inverse radius, VEV, matching point and eigenmass are different quantities.** \(M_3=1/R_3\) does not imply \(w=M_3\) or \(m_X=M_3\). Even the later specified compact gauge tower has a lowest charged eigenvalue \(\sqrt{24}/R_3\).
- **The old high \(M_X\) and the local low \(m_X\) are different constructions.** The Morse assignment \(\sqrt{189}\Lambda\) is about \(10^{16}\) GeV; the local vector formula above is about \(10^9\) GeV. Gate 344 explicitly distinguishes the old above-cutoff orbifold/KK reading from the new local-vector branch. A shared letter does not identify eigenstates.
- **The enlarged spectral scalar calculation is a different inventory.** Gate 423's 128-mode sector yields some mass ratios in units of a composite normalization \(s_w\), with selected family inputs. It does not establish \(s_w=w^2\), and its chosen tree portal leaves 64 real octet directions unlifted. Changing to its H15 beta-function content also requires its additional physical thresholds.

There is a useful limitation on a putative scalar repair: in the minimal Gate-344 one-loop matching formulas, the \(\Delta_3\) and \(H_2\) masses shift the two tested inverse-coupling combinations equally. They cancel from their difference. Adjusting only these masses cannot repair that failed difference within this truncation. The [spectrum note](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_SPECTRUM.md>) displays the formulas and their scope.

## 5. Consequence for reopening the gauge test

The historical fixed package still fails its gauge comparison. This reconstruction does not reverse that result. It explains why the failure is not a universal exclusion of spectral dynamics: neither the absolute scales nor the complete mass inventory were uniquely fixed by the established geometry/algebra.

The [previous threshold-free one-loop diagnostic](<<repo>/audits/SPECTRAL_GAUGE_REASSESSMENT_2026-09-10.md>) illustrates the size of the scale issue:

| Package | Intermediate / upper-scale ratio |
|---|---:|
| Historical radius prescription \(M_3/\Lambda\) | \(7.5244\times10^{-6}\) |
| Minimal PS two-scale fit \(M/U\) | \(0.0171292\) |
| H15 beta-row two-scale fit \(M/U\) | \(0.0140437\) |

The fitted ratios are about 2,276 and 1,866 times the old ratio. These are fits to the historical coupling anchors with thresholds omitted, not corrected predictions or required exact target values. In that diagnostic, changing only the common cutoff while retaining the old ratio cannot satisfy both independent coupling equations. Thus merely improving \(V_{\rm CW}\) cannot address the scale-separation issue.

The curvature correction does not directly occur in the old scalar cutoff solve. A consistent change from the \(G/4\) convention to \(G\) does not itself change physics. A genuinely corrected curved operator can change kinetic normalization, the effective potential, eigenmasses and nonuniversal thresholds, but these effects need calculation. It does not by itself alter the equal leading PS gauge trace indices. Correcting relations between different heat orders can matter for scale selection without changing same-order gauge ratios.

## 6. The next physical calculation is now precise

The first target should be a **specified physical collective mode and its absolute effective potential**, including its coupling to the PS-breaking sector. A bounded sector calculation can do this; a complete ultraviolet theory is not a prerequisite. But its operator, degrees of freedom and normalization must be the same throughout.

1. Choose the actual physical carrier, trace/profile prescription, field inventory and operator family along the proposed size deformation. Establish the physical kinetic norm. Do not infer the deformation from a dimension count.
2. Derive the reference scale and the finite and logarithmic terms of the reduced potential, with a declared matching condition for any allowed finite coefficient. If a Morse or exponent-14 model is retained, identify the independent physical principle selecting it.
3. Calculate the joint potential \(U_{\rm eff}(R,\Delta)\) in a specified four-dimensional frame. Solve its stationary equations and test the complete physical Hessian, including radius–scalar mixing. This is where \(wR\) must be derived if the sectors are to share an origin.
4. Obtain the canonical eigenmasses at that vacuum. Use the same inventory to compute determinant normalization, running and threshold matching; then retest the gauge relation against observations not used to tune those quantities.

The minimum substantive success is an independently fixed observable combination such as \(M_3/\Lambda\), \(wR_3\), or a sector-dependent threshold relation. Computing an anomaly coefficient while leaving its finite companion adjustable would not yet fix the radius. Picking a new exponent or fitting two scales would establish numerical compatibility, not the missing physical principle.

**Research assessment:** there is reason to revisit the spectral route, because the old numerical package contained additional assumptions and mixed constructions. There is not yet evidence of a successful rescue. The useful next step is to rebuild the geometry-to-operator-to-vacuum link and demand one independently fixed scale or mass relation before expanding the model further.

## 7. Verification record

The [independent reconstruction script](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_CHECKS.py>) passes 12 grouped checks, with [JSON results and source hashes](<<repo>/audits/SPECTRAL_RECONSTRUCTION_2026-09-10_CHECKS.json>). It re-solves the cutoff equations, differentiates the general radius potential, separates the two Morse scales and continuum threshold, isolates the determinant-density normalization choice, checks the canonical scalar factors, and checks the fixed-ratio running diagnostic. No historical executable was imported or run.

Independent review found no mathematical blocker in the checker, its running conventions or the representative scalar normalization checks. These checks validate the reconstructed conditional equations and arithmetic. They do not independently certify the complete Hessian or validate the proposed physical action, determinant, vacuum or experimental agreement.

A separate review of this synthesis found no mismatch with the heavy-spectrum source reconstruction. All 86 local source/report links across the four reconstruction notes resolve, with any stated line anchors in range.
