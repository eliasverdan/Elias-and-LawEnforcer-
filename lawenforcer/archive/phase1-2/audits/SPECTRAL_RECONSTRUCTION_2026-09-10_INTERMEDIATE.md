# Reconstruction of the intermediate scale M3 = M_KK

10 September 2026. Bounded provenance audit for the spectral reconstruction. Historical papers, scripts, gates, and numerical outputs are unchanged. Old executable scripts were read, not imported or run. The absolute cutoff and full heavy spectrum are addressed in companion reconstruction notes.

**Result:** the historical 5.61e9 GeV is an inverse-radius value obtained by multiplying an assumed/conditional radius-to-cutoff relation by the selected cutoff. It is not an independently computed eigenvalue of the corrected metric-bundle Dirac operator. Its central hierarchy rests on an explicitly underived exponent-14 dilation ansatz, an assumed equality between a reduced anomaly coefficient and a compact Casimir coefficient, and a fixed finite R3^-4 term. The older Morse reference scale also needs a new geometry-to-operator derivation: the original metric ray is an intrinsic isometry, so it does not have the volume growth used in the old argument.

## 1. Exact downstream consumption

[Script 426](<<repo>/scripts/426_g6p_coupling_relation.py:59>), lines 59–68, hard-codes

    Lambda = 7.445e14 GeV, M_KK = 5.61e9 GeV.

It then constructs the two running intervals log(M_KK/mu0) and log(Lambda/M_KK). The selected gauge couplings at the intermediate scale are separate anchors; the scale is not solved from the three-coupling relation in this script. Its lines 124–143 explicitly compare two identifications, w=M_KK and m_X=M_KK, for the VEV-normalized heavy vectors. These are additional threshold identifications, not consequences of the inverse radius alone.

The [monolith](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:306>), lines 306–329 and 20853–20882, provides the upstream intended chain:

    supplied spectral prescription and cutoff Lambda
        -> Morse pole reference Rhat1^-1 = sqrt(135) Lambda
        -> adopted local anomaly potential for R3
        -> R3/Rhat1 = exp(57/4)
        -> M3 := M_KK^(R3) := 1/R3
              = sqrt(135) exp(-57/4) Lambda.

The exact numerical coefficient is

    a3 = 7.5243764783617685e-6.

Consequently Lambda=7.445e14 yields M3=5.601898288e9 GeV, while the manuscript's rounded Lambda=7.46e14 yields M3=5.613184853e9 GeV. The frozen script-426 mass 5.61e9 is 0.1446244% above a3 times its frozen cutoff 7.445e14; this rounding discrepancy is too small to explain the previously reproduced gauge mismatch.

The scale is shared downstream with several more specific proposed masses. Equality to 1/R3 does not identify every mass with 1/R3. For example [Gate 730](<<repo>/gates/700-799/DECK_MODE_SPECTRUM_GATE_v94.md:64>), its declared reading R1 and mediator discussion, distinguishes an inverse curvature radius from an eigenvalue. [Gate 731](<<repo>/gates/700-799/GAUGE_TOWER_EIGENVALUE_GATE_v94.md:82>) gives the actual lowest deck-charged four-dimensional vector mass sqrt(24)/R3 in its specified compact gauge tower. Neither result supplies a dynamically selected value of R3.

## 2. Where sqrt(135) came from

The old trace construction introduces a coordinate u=log(phi), with phi=(absolute determinant of the metric)^(1/4), and a supplied effective function

    V_M(u) = A exp(p u) - q_M u, A>0.

Here q_M is the Morse slope, not a point of the metric fibre. The [monolith](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:16565>), lines 16565–16618, assigns q_M=15 to a GL(4)-to-SL(4)-times-scale Jacobian and assigns p=9 to the leading a0 volume term of the nine-dimensional shape fibre. The a2 and a4 alternatives are p=7 and p=5.

For this function the algebra is exact:

    A exp(p u0) = q_M/p,
    V_M''(u0) = p q_M.

After additionally treating u as a canonically normalized spacetime scalar in the declared units, the manuscript sets

    m_trace,pole^2 = p q_M Lambda^2 = 135 Lambda^2,
    Rhat1^-1 = m_trace,pole.

See the same source, lines 16703–16716 and 16730–16738. With general physical scalar normalization f_u and potential normalization U0, the pole instead involves U0 V_M''/f_u^2; the statement U0/f_u^2=Lambda^2 is part of the physical normalization that must be justified.

The separate Witten operator

    H_W = -d_u^2 + (V_M')^2 - V_M''

has first bound-state gap p(2q_M-p)=189 for p=9,q_M=15. The manuscript uses that different quantity for a trace/leptoquark gap, sqrt(189) Lambda, rather than for the anomaly reference. The ratio sqrt(189/135)=sqrt(7/5) is not a curvature-normalization correction to M3.

**Verification boundary.** [verify_trace_compactification.py](<<repo>/scripts/verify_trace_compactification.py:79>), lines 79–112, assigns p and q_M and checks the resulting arithmetic. Lines 114–127 produce the same algebraic formula on both sides of the eight-case comparison. The executable numerical eigenvalue test at lines 129–137 is only for p=5,q_M=10 with a 10% tolerance. Thus this script is not evidence for deriving p=9 or q_M=15 from the original geometry, nor for the manuscript's stronger five-decimal numerical statement across eight cases.

The supplied Witten potential tends to q_M^2 as u tends to minus infinity. On the whole real line it therefore has a continuum beginning at q_M^2, as well as its finite bound-state tower; for p=9,q_M=15 the bound levels have n=0,1 because n<q_M/p. Its first gap may be a valid property of the selected operator while a claim of an entirely discrete trace spectrum is not. A gap alone also does not establish that this operator is the physical trace operator.

## 3. The intrinsic geometry does not supply the old Morse growth

This is an upstream issue beyond changing the scalar curvature from -36 to -9.

For the frozen DeWitt metric on actual variations,

    G_lambda,q(h,k) = tr(q^-1 h q^-1 k)
                     + lambda tr(q^-1 h) tr(q^-1 k),

write q=e^u qbar with fixed absolute determinant of qbar. Direct substitution gives

    G_lambda = 4(1+4lambda) du^2 + G_shape,
    dvol_|G| = 2 sqrt(|1+4lambda|) du dvol_|G_shape|.

The trace coordinate is a translation direction; the shape metric and intrinsic volume density are independent of u. Equivalently q->c q, h->c h is an isometry. These identities are proved and checked in the [common-deformation audit](<<repo>/audits/METRIC_BUNDLE_COMMON_DEFORMATION_2026-09-10.md:34>), sections 2 and 6. Its sigma coordinate obeys u=2 sigma, explaining the different numerical trace coefficient there.

It follows that the old statements Vol_F proportional to phi^9 and R_F proportional to phi^-2 are not properties of this intrinsic metric ray. They describe a homothety of a shape geometry if one separately introduces such a homothety. Scaling a point q and rescaling the metric G on the space of q's are different operations.

The same point applies to the alleged q_M=15 Jacobian. A coordinate or auxiliary flat-measure Jacobian is not automatically the intrinsic metric-bundle measure or a physical quantum measure. The intrinsic product above has no exp(15u) weight. For a direct scaling check in the ten independent symmetric-matrix coordinates, the coordinate components of G at c q scale as c^-2; the square root of its determinant scales as c^-10 and the coordinate Jacobian scales as c^10. The intrinsic measure is invariant. A nontrivial physical weight can be supplied, but its definition and its conversion into a potential must be stated and justified independently.

This does not forbid a Morse completion. It changes its status: the potential and normalization are additional operator/dynamical data unless a physical reduction derives them. The fibre signature of the trace coefficient also does not by itself decide the sign of an unspecified physical spacetime kinetic term.

Even in a separate true homothety model, retaining several heat orders gives a potential of the schematic form sum_j A_j exp(p_j u) - q_M u. Its stationary curvature is sum_j p_j^2 A_j exp(p_j u0), so the single-exponential amplitude cancellation no longer determines it. The corrected Mellin weights and nonzero curvature may matter here, but only after the actual action and controlled approximation are supplied.

## 4. Where exp(-57/4) came from

[Script 44](<<repo>/scripts/44_y14_anomalous_log_r3.py:105>), lines 105–129, inserts

    A = (1761/640)/(2 pi^2),
    B = A/14,
    V(R3) = [A - B log(R3/Rhat1)]/R3^4.

Ordinary differentiation gives

    log(R3/Rhat1) = A/B + 1/4 = 57/4,
    V''(R3*) = 4 B/R3*^6 > 0.

This is a stable minimum of the declared one-variable potential. It does not test other field directions, gravitational backreaction, or omitted local terms.

Two different supplied statements produce B=A/14:

1. The determinant scale variable obeys R3/Rhat1=Omega^14, so log(Omega)=log(R3/Rhat1)/14.
2. The reduced coefficient of the determinant anomaly is set equal to A/R3^4.

The corrected [monolith](<<repo>/paper/sm_from_lorentzian_metrics_standalone_clean.tex:17082>), lines 17082–17116, explicitly calls the first statement the *isotropic-dilation ansatz*, says it is not a theorem, and identifies it as the sole origin of the integer part 14 in the hierarchy exponent. Lines 17173–17182 additionally require that no independent unsuppressed R3^-4 term enter the potential.

Dimension 14 by itself establishes that an actual fourteen-dimensional volume scales as Omega^14 under a homothety. It does not identify a particular radius ratio with that volume ratio. If both R3 and its reference length undergo the same physical homothety their ratio is unchanged; with the reference held fixed a directly scaled radius instead has exponent one. A collective deformation relating the two by exponent 14 needs a separate derivation.

Replacing the ansatz by R3/Rhat1=Omega^n while retaining its other assumptions gives

    M3/Lambda = sqrt(135) exp[-(n+1/4)].

For illustration only, at Lambda=7.445e14 GeV:

| Supplied exponent n | M3 in GeV |
|---|---:|
| 1 | 2.478354823e15 |
| 4 | 1.233900210e14 |
| 10 | 3.058532832e11 |
| 14 | 5.601898288e9 |

These are sensitivity examples, not proposed physical alternatives or fits. Replacing 14 by another chosen number is not a reconstruction of the theory. The n=1 to n=14 ratio is exp(13)=442413.392, demonstrating how much of the hierarchy resides in the ansatz.

## 5. What the anomaly scripts do and do not establish

The constant-rescaling identity for a suitably defined primed zeta determinant of a positive second-order operator is a legitimate conditional identity:

    (1/2) log det_zeta(Omega^-2 L)
      - (1/2) log det_zeta(L) = -zeta_L(0) log(Omega).

It requires the operator and determinant realization. A physical one-loop functional is the appropriate sum over gauge, scalar, fermion and ghost fluctuations; one bosonic determinant sign is not an automatic sign theorem for that whole sum. A local heat coefficient controls a logarithmic subtraction/scale response, whereas finite matching data remain separate.

[Script 45](<<repo>/scripts/45_y14_zeta_anomaly_derivation.py:83>), lines 83–102, sets ZETA0_DENSITY=A_S3 and computes the scale law. [Script 46](<<repo>/scripts/46_y14_a14_density_audit.py:59>), lines 59–95, inserts the number C_POLY=1761/640, divides both energy and volume by the quotient order 24, and then assigns local_zeta_density=identity_density. This verifies the quotient cancellation and consequent equality of the two assigned expressions. It does not calculate a14 of an independently specified fourteen-dimensional physical operator.

The number 1761/640 itself has an explicit lower-dimensional multiplet origin. [Script 178](<<repo>/scripts/178_deck_twisted_casimir_cc.py:69>), lines 69–79, builds it from selected round-S3 per-degree-of-freedom Casimir energies:

    E_scalar=11/960, E_Weyl=17/1920, E_vector=11/120,
    C_poly=21(E_vector-E_Weyl)
            +(24+48)(2E_scalar-E_Weyl)=1761/640.

That arithmetic is not a derivation of its equality to the integrated a14 coefficient of a full metric-bundle operator after physical reduction. The identification requires precisely the carrier, operator, measure and reduction that are currently at issue.

[Script 47](<<repo>/scripts/47_y14_regulator_selection_closure.py:17>) does establish the relevant asymptotic distinction in its model: nonidentity sectors of a free finite quotient are exponentially small at short proper time. This excludes them from the local logarithmic coefficient. It does not remove their finite radius-dependent contribution to a vacuum potential. Nor does the absence of quotient terms determine the remaining identity-sector coefficient for an unspecified operator. The statement that only the t^0 term survives the regulator interval presumes subtraction of the other ultraviolet powers.

There is also a useful distinction between a bosonic one-loop log determinant and the classical spectral action Tr f(D^2/Lambda^2). They can be part of one specified theory, but their coefficients and signs are not interchangeable without a derivation.

## 6. The finite-potential datum matters exponentially

For the general potential

    V(R) = [C - D log(R/R0)]/R^4, D>0,

the exact stationary relation is

    log(R*/R0) = C/D + 1/4,
    M* = R0^-1 exp[-C/D - 1/4].

The old branch chooses C=A and D=A/14. An extra finite term deltaC/R^4 shifts the scale by

    M*/M_old = exp[-14 deltaC/A].

A 10% shift of C at fixed D changes the scale by exp(-1.4)=0.246596964. Even an exactly computed logarithmic anomaly cannot determine the radius without the finite coefficient and the rest of the absolute potential. This is why the monolith's prohibition of an independent R3^-4 term is a substantive prescription, not an innocuous convention.

If a reconstructed operator changes C and D by the same multiplicative factor, the stationary radius ratio is unchanged. Curvature may change them differently, or add new powers and mixed terms, but that must be calculated. Replacing -36 by -9 in isolation supplies no revised value of M3.

## 7. History, calibration and what is held fixed

The formula is not an instanton transmutation scale. Its exponential is the stationary point of the supplied anomalous-log radius potential. Instanton/flavour data enter a historical comparison: [script 44](<<repo>/scripts/44_y14_anomalous_log_r3.py:91>), lines 91–103, uses the lepton ratio 206.8, down-sector ratio 180, two-instanton shift 2.07, and measured alpha3(MZ)=0.1180 to calculate a common flavour-scale target. Its lines 121–129 compare the candidate radius formula at an already used headline cutoff 4.5e14 GeV with that target. These data are not algebraically inserted into the formula sqrt(135) exp(-57/4), but agreement with them was part of the candidate's historical motivation and acceptance tests. It should not be described as an untouched independent holdout.

The numerical headline later moved with the cutoff. [Script 124](<<repo>/scripts/124_neutrino_scale_denoting.py:42>), lines 42 and 65–82, explicitly calls Lambda=4.970e14 its calibrated central value and obtains M3=3.739615110e9 GeV. The later 7.46e14 headline gives 5.61e9. Thus the change from 3.74e9 to 5.61e9 is a change in the supplied cutoff normalization, not a new radius eigenvalue computation. The absolute-cutoff companion audit must adjudicate the later forward/calibrated ledger.

Gauge couplings and masses are also not interchangeable scale sources. Script 426 runs measured gauge anchors to the already fixed M3, then uses g4=0.664 and gL=0.570; its gR=0.570 is a parity choice rather than the value required by measured hypercharge. These measured/calibrated normalizations do not retrospectively derive R3.

## 8. Consequence for the reconstruction

The reconstruction must supply the following upstream data before treating the intermediate scale as a prediction:

1. A physical trace/shape reduction that explains the relevant collective coordinate, measure, positive physical kinetic norm and pole reference. If a Morse model is retained, derive its exponents and normalizations rather than borrowing the geometry's dimension counts.
2. A physical deformation relating R3 to the determinant scale variable. The exponent 14 must be derived, or retained honestly as an added postulate with its observable consequences.
3. The actual reduced one-loop operator content and anomaly coefficient, including fermionic and ghost signs, domains, zero modes and the regulator prescription.
4. The finite R3-dependent potential and local matching, with any allowed additional terms calculated or fixed by a stated independent physical principle.
5. A stable joint vacuum and its actual thresholds. Identifying a matching scale with a radius, a VEV, or one selected eigenvalue is a separate matching statement.

**Assessment:** the original fixed value is reproducible as conditional arithmetic, but is not presently an independently derived physical intermediate scale. This gives a legitimate reason to reopen the scale calculation; it gives no corrected scale for free. The most direct reconstruction problem is the physical collective-mode/operator map and the finite radius potential, before retesting gauge running.
