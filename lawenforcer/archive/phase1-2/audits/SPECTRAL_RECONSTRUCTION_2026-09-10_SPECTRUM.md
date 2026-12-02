# Reconstruction of the historical heavy Pati–Salam spectrum

10 September 2026. Bounded source audit following the spectral gauge reassessment. No historical file, action, vacuum, coefficient or spectrum is changed. No historical script is imported or executed. The equations below reconstruct the stated tree and one-loop truncations; they are not a new physical spectrum or a present-data fit.

**Finding.** The gauge-threshold calculation has a definite heavy spectrum after a local matching action is selected. Its vector mass ratios follow from the covariant kinetic term, and its scalar Hessian follows from the chosen potential. The breaking magnitude, gauge couplings, several scalar coefficients and the identification with the historical matching scale are independent inputs. The transferred finite spectral potential and the enlarged 128-mode scalar calculation do not complete those missing identifications. They are different constructions with explicitly limited bridges.

## 1. Keep the three constructions separate

| Construction | Actual field/operator content | What it establishes | Remaining bridge |
|---|---|---|---|
| Transferred finite spectral potential | Finite Dirac/Yukawa/Majorana data, with composite insertions built from phi, Delta and Sigma | A polynomial and constrained-orbit/Hessian statements in that finite calculus | In the audited reachable branch its unmodified action does not globally select the desired rank-one breaking orbit; physical cutoff moments, kinetic realization and matching remain necessary |
| Gate 342 minimal matched Pati–Salam action | Three chiral families, independent PS gauge connections, one complex bidoublet Phi, one complex breaking field Delta, two neutral mediators | A positive selected rank-one vacuum, canonical heavy mass formulas and a complete minimal vector/Goldstone/ghost threshold block | Its coefficients and breaking magnitude are matched inputs; it is expressly not derived from the unmodified transferred spectral potential |
| Gates 419–423 enlarged linear scalar calculation | Phi plus elementary H15, 128 real modes, a finite 96-by-96 Dirac-block assembly, chosen family data and kinetic Gram | A universal linear boundary quadratic form and conditional portal mass ratios | Composite normalization, absolute scale, omitted scalar lifting terms and a consistent reduction to the minimal action are not fixed by those ratios |

The first two distinctions are explicit in [Gate 342, field inventory and scope](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:9>) and [its final theorem](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:395>). The enlarged scalar sector is identified in [Gate 423](<<repo>/gates/400-499/QUADRATIC_DEGENERACY_GATE_v94.md:21>).

None is the later two-edge Wilson graph, protected-parent graph or branched graph. Those successors have different fields, domains and spectra. Their positive operator constructions or heat coefficients cannot be inserted into this historical PS matching calculation without a new matching map.

## 2. The minimal action and the origin of its scale

The Gate-342 propagating fields are independent connections of SU(4) x SU(2)L x SU(2)R, three copies of F_L in (4,2,1) and F_R in (4,1,2), Phi in (1,2,2), Delta in (4,1,2), and neutral sigma_z,sigma_ss. In all-left-handed notation the right fermions are conjugated; this accounts for the familiar (bar4,1,2) notation in beta-function and anomaly calculations. Gauge generators have Tr(T^A T^B)=delta_AB/2 and the displayed scalar kinetic terms are positive and canonical. [Action and conventions](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:75>).

For the 2-by-4 complex matrix Delta, the selected potential is

    r = Tr(Delta† Delta),
    q = [r² - Tr((Delta† Delta)²)]/2,
    V_Delta = lambda_Delta (r-w²)² + kappa_Delta q,
    lambda_Delta > 0, kappa_Delta > 0.

Its global minima have r=w² and q=0, hence rank one. Choosing Delta_0=w e_R,+ tensor e_lepton is a gauge choice within that orbit. It leaves the Standard Model algebra, with Y=T3R+(B-L)/2. This is a genuine conditional minimization result: the term containing w selects the magnitude; minimization does not calculate w. [Potential and minimum](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:23>).

The resulting tree embedding is

    1/gY² = 1/gR² + 2/(3g4²),
    alpha1^-1 = (3/5) alphaR^-1 + (2/5) alpha4^-1,

where g1²=(5/3)gY². It fixes generator normalization, not g4=gL=gR. [Tree matching](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:136>).

## 3. What the actual heavy masses are

The following masses hold about the stated Phi=0, rank-one Delta reference in the displayed canonical minimal truncation. Further portals, scalar mixing or radiative corrections require the corresponding full Hessian.

| Heavy physical block | SM representation / multiplicity | Canonical tree mass squared | Inputs still needed |
|---|---|---|---|
| X and conjugate | (3,1,2/3) plus conjugate; six real vector directions | g4² w²/2 | g4 and w |
| W_R charged vectors | (1,1,+1) and (1,1,-1); two real vector directions | gR² w²/2 | gR and w |
| Z_R | (1,1,0); one vector direction | w²(gR²+3g4²/2)/2 | g4, gR and w |
| Delta radial scalar | one neutral real scalar | 4 lambda_Delta w² | lambda_Delta and w |
| Delta_3 | complex (3,1,-1/3); six real scalars | kappa_Delta w² | kappa_Delta and w |
| H2 | one complex heavy weak doublet; four real scalars | heavy eigenvalue of the Phi quadratic form | bidoublet coefficients and light-doublet tuning |
| Neutral mediators | two real singlets | eigenvalues of their chosen M² before any relevant mixing | mediator mass/source tensors and stability conditions |

The vector factors and the Delta masses are stated in [Gate 342, spectrum](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:51>); the complete quadratic inventory is [its Hessian table](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:323>). The Delta field has 16 real coordinates: nine Goldstone directions and seven physical scalar directions. In R_xi gauge the unphysical Goldstone and ghost masses track xi M_V²; they are not additional physical scalar thresholds.

For the particular bidoublet potential actually displayed in Gate 342, define

    m0² = m_Phi² + lambda_PhiDelta w².

In the basis where R_Delta=diag(w²,0), its two weak-doublet quadratic eigenvalues are m0²+lambda_R w² and m0². Tuning one to be light leaves a heavy squared mass approximately |lambda_R|w². Thus even this minimal formula contains an unfixed portal coefficient. The condition m_H2²=2w² is an extra value/normalization choice, not a consequence of rank-one breaking. Additional allowed bidoublet terms would require re-diagonalization. [Displayed potential and decoupling scope](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:158>).

No heavy fermions occur in the minimal Gate-344 matching determinant. Light SM gauge fields, fermions and the light Higgs remain in the low-energy theory. Elementary Sigma and H15 are absent in the minimal branch; H15 is an optional enlarged renormalizable completion with additional potential coefficients. ALE composite sources are not automatically propagating particles with a loop determinant. Majorana activation is explicitly excluded from this minimal inventory. [Exclusions](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:376>) and [heavy-fermion qualification](<<repo>/gates/300-399/M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md:61>).

## 4. Which pieces enter the gauge-coupling test

In Gate 344's declared background-field MS-bar convention, define D_L=alpha2^-1-alpha3^-1 and D_R=(5/3)(alpha1^-1-alpha3^-1). The local heavy block gives

    delta D_L = [1 - 21 log(m_X/mu)
                  + log(m_Delta3/mu) - log(m_H2/mu)]/(12 pi),
    delta D_R = [-3 + 21 log(m_X/mu) + 42 log(m_WR/mu)
                  + log(m_Delta3/mu) - log(m_H2/mu)]/(12 pi).

Consequently

    delta(D_R-D_L) = [-4 + 42 log(m_X/mu)
                         + 42 log(m_WR/mu)]/(12 pi).

The two charged scalar masses supply one common displacement along (D_L,D_R)=(1,1); they cancel exactly from the tested difference. The radial scalar, neutral Z_R and the singlet mediators have zero direct one-loop gauge threshold in this calculation. Their absence from these formulas is not a claim that they have no other interactions or effects. [Threshold formulas](<<repo>/gates/300-399/M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md:20>) and [scalar-ratio reduction](<<repo>/gates/300-399/M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md:173>).

Finite constants are scheme-specific; the combination of matching and running is the physical comparison. Varying the subtraction point mu with all masses held fixed is not an independent physical correction. The derivative cancellation with the neighboring one-loop beta functions is displayed in [Gate 344](<<repo>/gates/300-399/M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md:218>).

For the minimal propagating content the one-loop coefficients, in beta(g)=b g³/(16 pi²), are (-31/3,-3,-7/3). The neutral mediators do not change them. The H15 fork is a different field inventory; its additional scalar thresholds are not supplied just by changing those beta coefficients. [Minimal beta coefficients](<<repo>/gates/300-399/M3_MINIMAL_PATI_SALAM_ACTION_GATE_v94.md:340>).

## 5. The matching scale and the two meanings of X

The historical numerical gauge test supplies M_KK=5.61e9 GeV and Lambda_det=7.445e14 GeV as literals. It also supplies g4=0.664 and gR=0.570. The relation between w and M_KK is then tested under two separate choices:

    w = M_KK                 -> m_X = (g4/sqrt(2)) M_KK,
    m_X = M_KK               -> w = (sqrt(2)/g4) M_KK.

The second gives w/M_KK about 2.13. These are two physical scale identifications when M_KK is tied to another mechanism; they are not simply two renormalization schemes. Neither follows from the Gate-342 potential. [Actual constants and choices](<<repo>/scripts/426_g6p_coupling_relation.py:58>) and [vector substitutions](<<repo>/scripts/426_g6p_coupling_relation.py:129>).

The earlier determinant/Morse chain also uses the name M_X for a scale around 1e16 GeV, associated with the Witten-gap/absolute-cutoff construction. Script 106 distinguishes the gap 189 from the harmonic scale 135 within that construction. The specific one-dimensional Morse/Witten operator with W=A exp(9u)-15u has bound levels 0 and 189 and continuum beginning at 225; assigning sqrt(189)*Lambda to a physical heavy excitation is a separate dimensional/mode identification, not a complete discrete physical spectrum. That symbol must not be silently identified with the local broken-gauge eigenmass m_X=g4 w/sqrt(2), which lies near the much lower matching scale under the choices above. [Original determinant/Morse usage and operator](<<repo>/scripts/106_actual_dvac_w4_relative_determinant.py:7>).

There is direct documentary evidence that these are different spectral branches: Gate 344 says the original orbifold/KK reading placed the leptoquark and right vectors above the cutoff, whereas Gate 342 introduced local vectors at the breaking scale. It explicitly declines to repair the original KK spectrum or derive the new action from it. No mass-eigenstate identification or common operator realizing both spectra is supplied in that passage. [Branch distinction](<<repo>/gates/300-399/M3_FINITE_GAUGE_THRESHOLD_GATE_v94.md:294>).

## 6. What the upstream finite spectral calculation does and does not supply

The transferred finite calculus uses supplied Dirac Yukawa matrices and a right-neutrino Majorana datum. Its scalar insertions are composite: S is built from phi and Sigma with Yukawa coefficients; H is quadratic in Delta, H=(kR)* Delta Delta with the displayed crossed index contraction. Its potential is a combination of Tr(H†H)², Tr(H†H SS†), Tr(SS†)² and quadratic composite traces, weighted by cutoff moments. [Composite operators and potential](<<repo>/gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:34>).

In the one-generation reachable branch analyzed there, the exact global minimum has Delta=0. A restricted aligned Delta-sector Hessian is therefore not a full-field vacuum theorem. This is a specific obstruction for the unmodified transferred polynomial, not an exclusion of every spectral action or every new completion. [Global result](<<repo>/gates/200-299/Y14_PATI_SALAM_SCALAR_POTENTIAL_GLOBAL_GATE_v94.md:195>).

Script 410 makes the finite-operator dependence explicit: its scalar action is

    V = -(F2 Lambda²/(4 pi²)) Tr(Phi_F²)
        +(F0/(8 pi²)) Tr(Phi_F⁴).

F0 is normalized there using the supplied g4=0.664; the spectral cutoff moments and the seeds are not independently computed particle data. Because the Majorana insertion is quadratic in Delta, the term Tr(M†M) is quartic in the fundamental Delta, not an ordinary canonical Delta mass term. Its composite kinetic metric is field-dependent. [Action/moment normalization](<<repo>/scripts/410_inner_fluctuation_scalar_sector.py:496>) and [explicit composite scaling](<<repo>/scripts/423_quadratic_degeneracy_pattern.py:293>).

Gate 423 then studies the enlarged linear Phi+H15 sector. Its kinetic Gram and quadratic trace are proportional, giving a universal boundary quadratic coefficient; in the real canonical convention V=(1/2)m² y² this is m²=-2(F2/F0)Lambda². This is a boundary coefficient before the stated running, portal addition and light-mode subtraction, not a positive heavy pole mass. [Canonical convention](<<repo>/scripts/423_quadratic_degeneracy_pattern.py:275>).

The portal is directional, proportional to Tr(YY† MM†). The disconnected singlet product Tr(Y†Y)Tr(M†M) is absent from that tree polynomial. Thus 64 real SU(3)-octet H15 directions receive zero tree Delta portal. The chosen one-subtraction calculation leaves them parametrically light. That demonstrates the incompleteness of that candidate spectrum; it does not uniquely derive a particular new portal or rule out every different field inventory. [Portal/orphan result](<<repo>/gates/400-499/QUADRATIC_DEGENERACY_GATE_v94.md:42>).

The same numerical construction has a 16-mode portal-massed block with coefficients near 2 in units s_w; its eigenspace mixes doublet, leptoquark and T15 components. Script 423 explicitly says s_w carries the composite normalization and that ratios are the derived content. It fixes a unit Majorana family texture and a supplied Yukawa reference point. Accordingly sqrt(2)*sqrt(s_w) is a conditional relative mass scale. Transport to a canonically normalized Gate-342 w, and identification of a particular minimal H2 eigenstate, must be supplied before writing an absolute prediction m_H2=sqrt(2) w. [Inputs](<<repo>/scripts/423_quadratic_degeneracy_pattern.py:76>), [Yukawa reference](<<repo>/scripts/423_quadratic_degeneracy_pattern.py:209>) and [s_w scope](<<repo>/scripts/423_quadratic_degeneracy_pattern.py:832>).

## 7. What curvature corrections could change

The corrected original DeWitt scalar curvature is -9 for the printed metric on actual metric variations; -36 belongs to the metric divided by four. This is a normalization correction to fibre geometry, not a derivation of w or a replacement for any eigenmass in the table. [Correction C1](<<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:23>).

A new fully specified curved physical reduction could change scalar kinetic normalization, curvature-dependent quadratic terms, vacuum conditions and heavy thresholds. Such changes must be computed from that action and its complete Hessian. A bare Lichnerowicz R/4 entry is not itself a four-dimensional particle mass. The physical fibre length, operator domain, mode profiles, cutoff weights and canonical normalization are required.

At leading local a4, the full twisted Dirac gauge coefficient includes both E_F² and Omega_F² and retains the equal PS indices. Curvature-dependent F² terms can enter higher heat coefficients and, after reduction, threshold matching. A common correction cannot change relative inverse couplings. A nonuniversal correction needs a calculated sector-dependent operator/weight/threshold. [Full local gauge coefficient and analytic qualification](<<repo>/gates/500-599/LORENTZIAN_DIRAC_A4_YANG_MILLS_GATE_v94.md:65>).

The later physical heat-weight correction also retains explicit cutoff-profile and complete-carrier qualifications. It does not supply the missing normalization of the composite s_w or a corrected heavy spectrum. [Current moment scope](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:4922>). Likewise, the later graph and weighted Bott constructions alter physical carriers/principal symbols; their spectra are additional selections rather than corrections one can silently substitute here. [Corrections C17 and C35](<<repo>/canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md:39>).

## 8. Assumption ledger and the next bounded reconstruction

| Quantity or claim | Status in the historical calculation |
|---|---|
| PS representations and hypercharge embedding | Defined algebraic input with derived branching/normalization consequences |
| Positive canonical local PS action | Explicitly selected matching completion |
| Rank-one Delta orbit | Derived for the chosen positive lambda_Delta,kappa_Delta potential |
| w and lambda_Delta,kappa_Delta | Independent parameters of that potential |
| Vector mass ratios at fixed couplings and w | Derived from the covariant kinetic term |
| Absolute vector masses | Require w and parent gauge couplings |
| Heavy scalar poles | Require canonical full Hessian, coefficients and any mixing; H15 enlargement needs its own spectrum |
| w=M_KK or m_X=M_KK | Alternative imposed identifications |
| F0,F2 and composite s_w normalization | Require physical action/profile normalization and matching; the supplied numerical calculation does not remove these inputs |
| Finite threshold formulas | Derived within the stated minimal field inventory and MS-bar prescription |
| Original high M_X versus local low m_X | Distinct constructions; no demonstrated common eigenstate identification |
| Later graph spectra | Separate successors, not the historical PS spectrum |

A useful next calculation can be bounded without inventing another vacuum. First choose which existing physical inventory is being reconstructed: the minimal local PS action or the enlarged finite spectral sector. List its canonically normalized heavy eigenvalues and the provenance of each coefficient. Then vary the matching scale consistently with the same thresholds and beta coefficients, leaving physical w and masses distinct from the subtraction point. For the spectral branch, the decisive missing work is the operator-to-canonical-mass map and a stable complete scalar spectrum. For the minimal branch, the remaining scale relation is an input unless independently derived. A successful numerical gauge match in either conditional branch would not by itself close the bridge between them.
