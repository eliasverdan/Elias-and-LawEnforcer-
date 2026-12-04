# Quantum-gravity boundary conditions after the gauge characterisation: scoping (10 October 2026)

*At the author's request ("let's try the quantum gravity boundary conditions route first"). Not a frozen protocol. The
only computation is the arithmetic check `mR_one_loop_check.py` (log beside it); everything else is read from the
record or the literature.*

*Answer: the route is closed for the bundle. The record of 30 Sep to 9 Oct covers its standard forms. The one new
reading the literature suggests fails at the scoping level, by five orders of magnitude in the Pati–Salam scale. The
gauge characterisation of the DeWitt metric (restatement Theorem `thm:gauge`) fixes part of the gravitational scheme,
but neither failure mode depends on that part. No frozen test is recommended.*

Tags: **[R]** record (file named), **[C]** computed here, **[I]** inference, **[L]** literature.

## 0. Why this route was raised

On 10 Oct the gauge characterisation identified the fibre metric with the graviton's field-space metric. That
premise is the minimal-gauge, or Vilkovisky, choice. The only dynamics that "sees" the fibre metric is then quantum
gravity's own effective action. The proposal was to take Planck-scale boundary conditions for the Pati–Salam couplings
from quantum gravity, in the scheme that the theorem fixes: Feynman–de Donder gauge and a regulator proportional to
G₋½.

## 1. What the record already covers [R]

Option 1 of the 30 Sep outside-dynamics scoping, "quantum gravity sets the numbers at the Planck scale", was this
route (`../outside_dynamics_2026-09-30/S1_planck_criticality.txt`). Its bottom line read "already disfavoured by the
records", and its three candidate tests were then run.

| test | boundary condition | result |
|---|---|---|
| P (24 Sep) | asymptotic safety: quartics 0 at M̄_Pl, M_t input | INCONCLUSIVE: λ_s(m_R) < 0, M_h = 123.93 |
| Q (24 Sep) | multiple-point principle, n = 1 | DEAD (M_t = 179.4) |
| M (25 Sep) | multiple-point principle at M̄_Pl, n fitted | PASS-SHARP, M_t = 173.53; mostly the SM's own near-criticality |
| T4 (25 Sep) | the same at M_Pl, improved thresholds | FAIL by 0.29 GeV |
| T3A/T3B | asymptotic-safety Yukawa fixed point for n | INCONSISTENT: f halved to 0.41–0.44, λ_s(m_R) < 0 |
| T2 | Planck-zero running for the vacuum structure | misaligned, down-type light doublet |
| (k_tr, n) map | where M and M_h are reproduced | k_tr = 10^16.12–10^17.77 GeV only: both Planck masses and the AS band lie outside |
| M-Σ (C1, 30 Sep) | Test M with the (15,2,2) its n needs | SURVIVES, window 10^15.25–10^17.2, not Planck |
| P′ (C2, 9 Oct) | AS at k_tr = √g* M_Pl with n = 1, zero fitted parameters | INCONCLUSIVE: λ_s < 0 at removal at the central and in 17 of 18 variants (the 18th has no solution) |
| Q-Λ (C3, 9 Oct) | one boundary at the cutoff, in the leptogenesis content | INCONSISTENT: right masses only where λ_s = −0.11 |

**Two failure modes recur.**
1. **The λ_s squeeze (Trap 3).** With quartics starting from zero, the Majorana box is the only positive source for
   λ_s. So one coupling f must both keep λ_s > 0 (f ≳ 1.05) and leave M_t right (f ≈ 0.7) [R: S1 B1, B4; Q-Λ].
2. **The scale.** The (M_t, M_h) window lies at 10^16–10^17.8 GeV, below every Planck-type scale [R: map; T4].

## 2. What the gauge characterisation could add, and why it does not help [I]

- **What it fixes.** The gauge part of the gravitational scheme (Feynman–de Donder) and the field-space metric. That
  narrows the gravitational fixed-point value g*, hence k_tr within T4's band g* ∈ [0.3, 1.5]. It also fixes the
  gauge-dependent sizes of the gravitational anomalous dimensions f_λ and f_y.
- **What it does not fix.** The regulator shape, the truncation and the parametrisation.
- **Why neither failure mode depends on it.** Failure 1 is matter-sector running from a flat boundary, and gravity
  enters only through the boundary. Failure 2 holds for every k_tr ≥ M̄_Pl.

## 3. Literature: can gravity supply a second positive source for the quartics? [L]

- **A flat potential.** In asymptotic safety the gravitational contribution to a scalar quartic is multiplicative,
  an anomalous dimension, so it cannot create λ_s from zero. In part of the gravitational parameter space all scalar
  couplings, masses included, become irrelevant, and the Planck-scale potential is flat. Source: Eichhorn, Hamada,
  Lumma, Yamada, *Quantum gravity fluctuations flatten the Planck-scale Higgs potential*, PRD 97 (2018) 086004,
  arXiv:1712.00319.
- **No additive source of useful size.** An additive source needs a non-minimal coupling ξφ²R, through a ξ² term in
  β_λ. But:
  - the fixed-point ξ is tiny (ξ_∞ ≲ 10⁻³ on the allowed branch; Wetterich, arXiv:1911.06100);
  - ξ is irrelevant at the Gaussian-matter fixed point once fermions are included (Oda, Yamada, arXiv:1510.03734).

  So no gravitational positive source of useful size exists, and the λ_s squeeze stands.
- **Gauge dependence.** The gravitational contribution to the scalar potential is gauge-dependent (Pawlowski,
  Reichert, Wetterich, Yamada, PRD 99 (2019) 086010). The theorem fixes the gauge but not the regulator.

## 4. A new reading, and why it fails: radiative Pati–Salam breaking from a flat Planck potential [R + C + I]

- **The reading.** If the mass terms are irrelevant too (§3), the Planck-scale potential is flat and Pati–Salam
  breaking must be radiative (Coleman–Weinberg / Gildener–Weinberg).
  - Then λ_s turning negative would be the breaking mechanism, not a failure.
  - The scale where it crosses zero would be a zero-parameter prediction of m_R, and the direction that goes flat
    first would select the vacuum.
  - The record has radiative breaking only in two other places: the adjoint direction, where gauge loops from a
    zero start select the right orbit (`../../RESULTS_2026-09-24_adjoint_parity_tests.md` J.1), and Q9's m_R/Λ,
    which needs a declared double-trace quartic. It does not have it for the Majorana sector.
- **Where λ_s crosses zero** [R: `../../results/pq_Pprime_run1.json`, central]. At k_tr = 1.22 × 10¹⁹ GeV the couplings
  are g₄ = 0.462, g_R = 0.519 and f = 0.448, with λ_s = 0. At m_R they are g₄ = 0.568, g_R = 0.541, f = 0.562 and
  λ_s = −0.0139, the minimum over the range.
  - Going down, f⁴ grows by a factor 2.5 and g₄⁴ by 2.3. So the Majorana box is relatively weakest at k_tr, while
    λ_s is already negative on average.
  - At k_tr itself f = 0.45 sits far below the critical f ≳ 1.05 [R: Q-Λ].
  - So β_λs > 0 at the boundary, and λ_s turns negative immediately below k_tr [I]. This agrees with S1 B1: "for small
    f_3 the (10,1,3) gauge boxes drive lambda_s < 0 from a zero boundary".
- **The predicted scale.** The Coleman–Weinberg minimum of V = (β/4) φ⁴ log(φ/k_tr) sits at w = k_tr e^(−1/4)
  ≈ 9.5 × 10¹⁸ GeV [C].
- **The required scale.** With g_L = g_R and α₄ = α₃ at m_R, hypercharge matching fixes m_R from the gauge data alone:
  5.1 × 10¹³ GeV at one loop [C], 4.52 × 10¹³ GeV in the record. The prediction misses by a factor of 1.9 × 10⁵.
- **Escape routes.**
  - Delaying the crossing to m_R needs β_λs(0) ≈ 0 over twelve e-folds, i.e. f tuned to its critical value. That is
    accommodation, not prediction.
  - The asymptotic-safety Yukawa fixed point gives f ≈ 0.41–0.44 [R: T3A], on the gauge-dominated side.
  - The electroweak hierarchy would in any case need a separate tuning.
- **Verdict [I]:** the radiative reading fails.

## 5. Recommendation

- Close the quantum-gravity boundary-condition route for the bundle. No frozen test is proposed: the standard forms
  are already decided (§1), and the new reading fails on recorded numbers and arithmetic (§4).
- The gauge characterisation stays a kinematic result. Its scheme-fixing does not reach either failure mode.
- Open, and not this route: whether some other ingredient supplies a positive quartic source at the Pati–Salam scale.
  It would have to be a new field or a declared principle, which the 7 Oct screen would then judge.

## Files

- `mR_one_loop_check.py` and `mR_one_loop_check_run1_output.txt`: m_R from hypercharge matching at one loop, and the
  Coleman–Weinberg position.
