# Topology and cosmology: what is left to work on (29 September 2026)

*Exploratory scoping review written at the author's request: "we've been focussed on the dynamics question in the
metric bundle framework for so long that we may have neglected some other sectors. around v50 we had done a lot of
work on topology and cosmology, which yielded interesting structure and predictions. we've since had to demote a lot
of these, but i wonder if theres something in the topological or cosmological sector we can work on." Not a frozen
protocol: nothing here counts as a verdict under the programme's rules. Scripts, logs and agent reports are in
`working/`.*

Tags: **[C]** computed in this session (script named), **[A]** from an agent report in `working/` (checked where
stated), **[R]** from the programme's records (file named), **[I]** argument or inference, **[L]** literature,
**[S]** speculative.

## 0. Bottom line

1. **None of v50's topology or cosmology can be revived as it stood** (§1). It rested on six premises that have all
   fallen, and two of its headline numbers were plain errors:
   - the Starobinsky coefficient 125/4 had the wrong Gilkey sign (caught by Gate SC249 on 15 Jul; a Dirac a₄ has no R²
     term at all);
   - the η-invariant −29/432 used a non-Dirac formula (the Dirac value is ±167/144).

   The cosmological constant story was withdrawn twice, and "no monopoles" is now reversed.
2. **The present construction has a small but definite cosmology** (§2), most of it established by DIP on 28 Sep
   without being framed as cosmology:
   - PS must break before the end of inflation;
   - baryon number is exact in perturbation theory (reading N), so leptogenesis is the only route to the baryon
     asymmetry;
   - every spectral scalar is conformally coupled, so there is no inflaton, but the SM's metastable vacuum is safe
     through inflation and reheating;
   - no dark matter; strong CP open.
3. **Two things are worth doing.**
   - **Cosmology: Test BAU** (§3.1), whether the declared construction can make the baryon asymmetry. The natural
     texture T0 fails with a type-I seesaw: the literature says so, and an unvalidated pilot puts it at 0.01–0.17 of
     the observed η_B. But the construction's parity makes its seesaw mixed type I + II, where four of eight dual
     solutions are known to work in SO(10) settings. That case was not piloted, so the answer is open and decisive
     either way.
   - **Topology: the spin–PS global form** (§3.2), largely done here. The construction's fermions fix the global form
     (Spin(1,3) × PS)/Z2, with (−1)^F = exp(3πi(B − L)) a gauge element. The NCG menu respects it; an elementary
     (4̄,1,2) carrier does not. PS → SM then always makes Z2 strings, and fermions can live on non-spin spacetimes
     with a PS 't Hooft flux (a "universal spin structure").
4. **Neither supplies the missing dynamics.** The cosmological sector, like the vacuum, needs declared inputs:
   inflaton, dark matter, cosmological constant. What it can add is a consistent history and possibly one
   data-facing consequence.

## 1. What v50 had, and where each piece ended

Source: `working/agent_C1_cosmology_inventory_and_trail.txt` (44 v50 claims C01–C44 with line numbers, the fate of
each with the record that demoted it, what the 8 Sep monolith says now, portable kernels, and untested items). The
topological half was inventoried on 25 Sep (topology review §1 and its agent reports A1, A2) and is not repeated.

v50's cosmology rested on six premises that have all fallen:
- the spectral action on the 14-dimensional total space Y¹⁴, which is not defined in Lorentzian signature (Gate 690);
  *25 Oct: Gate 690 shows the general obstruction S3-LOR on a four-dimensional example (`../status_report.md` §5).
  For Y¹⁴ the obstruction holds even after Wick-rotating the base: the total space is then (13,1), so its Dirac
  operator is not elliptic and the full spectral trace is not defined (monolith prop:euclidean-sector,
  l.12368–12383).*
- the scale chain built on it (Λ ≈ 4.3 × 10¹⁴ GeV, M_KK ≈ 4 × 10⁹ GeV), later on Λ_det (Gate 529);
- the Z3 Wilson line on S³/T* × S¹/Z2, with the same S³/T* used as the cosmological slice and as a GUT-size internal
  space;
- the "186 = 186" emergent supersymmetry;
- a Euclidean SO(10) phase;
- the metric section as the Higgs (the identified reading).

| v50 claim (agent ids) | what it said | fate | decisive record |
|---|---|---|---|
| Thermal history from three geometric scales (C01) | Λ, M_KK, M_X = 1/(2R₁) ≈ 10¹⁶ GeV; Hartle–Hawking initial state | superseded | scales rest on Λ_det (Gate 529); the modern scales are m_R = 4.52 × 10¹³ and Λ = 1.35 × 10¹⁵ GeV from the LR fit |
| Wilson line is not a phase transition, so no monopoles and no GUT-scale GW background (C02, C34, C43) | PS → SM by a flat Z3 connection on the spatial manifold | dead, and reversed | the holonomy is an input and its SM class is incompatible with a ν_R vev (topology review); PS → SM by the Majorana condensate makes monopoles and Z2 strings, so inflation must follow PS breaking (DIP B9) |
| Conformal desert (C03) | b₀(SU(4)) = 0 for 3 × 16 + 2 × 45 | dead | the 2 × 45 was an input; the modern content runs with b = (4/3, 26/3, 26/3) |
| Starobinsky inflation, n_s = 0.964, r = 0.004 (C04–C13) | a₄ coefficient c(R²) = 125/4 on Y¹⁴; M_S from fibre Plancherel moments | dead | Gate SC249 (15 Jul) found the Gilkey sign error (E = +R/4 for −R/4) and a basis error: the scalaron coefficient of a Dirac a₄ is exactly 0. Gates 469–486 and 535 close the revivals; ledger row 22: no r predicted. The error survived v50–v93 because the v68–v88 check script hard-coded the wrong sign |
| Morse confinement of the trace direction; M_X ≈ √189 Λ; M_X/M_KK ≈ 10⁶ (C16–C20) | the trace direction as a compact interval | dead as physics | Gates 752/756: no reflection isometry, the degenerate end at infinite DeWitt distance |
| Leptogenesis from the Z3 texture; baryon–dark-matter concordance (C21, C22) | resonant leptogenesis at 10⁹–10¹¹ GeV; one T_rh fits η_B and Ω_DM | dead | pseudo-Dirac CP asymmetry zero (v88), singlet channel zero (v94), Gates 725–735 miss by ~205× |
| Superheavy ρ₃ dark matter (C23) | T*-induced singlet stabilised by Z(Q8) | input-dependent (D1-ADE); forward null only | ledger row 20 |
| Neutrino cosmology (C24) | inverted ordering, Σ ≈ 0.04–0.1 eV | superseded | DIP: generic in C0; T0 gives normal-ordering Σ ≥ 0.062 eV |
| Cosmological constant (C25–C33) | geometric term from R_F; Euclidean and Z3 supersymmetry; η-invariants; Casimir energy, "122 → 84 orders" | withdrawn twice | v54: the full Casimir coefficient is −1377 (AdS); v82: the supersymmetry was retracted, baseline back to ~105 orders; only the conditional de Sitter sign of the isolated R_F = −9 term survives |
| η(D, S³/T*) = −29/432, "exact" (C29) | used in the CC cancellations | wrong mathematics | the Dirac η is ±167/144, the value in the monolith's own η ledger (l.9559); v50's "Baer formula" is not the Dirac defect formula. Re-checked here: the Dirac defect sum (1/24)(1/2 + 6 + 16 + 16/3) = 167/144, and v50's formula gives −29/432. Nothing downstream used the number |
| Signature change, Hartle–Hawking derived, pre-Big-Bang SO(10), black holes (C35–C40, C44) | Wick rotation as a physical crossing; Euclidean fibre (10,0) with SO(10); B−L violation in PBH evaporation; no remnants; a CMB TE-sign test | dead, declared or never tested | at λ = −1/2 the Euclidean fibre is (9,1), not (10,0); no-boundary is a declared choice (Test G, CONDITIONAL); the black-hole items were never tested |
| "What time is"; the metric section as the Higgs (C41) | the identified reading | dead | charged graviton; centraliser zero |

*25 Oct (from the audit of old ideas, `../old_ideas_audit_2026-10-25/NOTE.md`; the monolith and the predictions
ledger are left as they are):*
- *ρ₃ row: the named stabiliser is void. The element −1, the centre of Q8 and of T*, acts trivially on the
  three-dimensional irrep ρ₃, which factors through A₄ = T*/{±1}, so ledger row 20's "forward null" has no basis.
  The audit also finds the ρ₃ modes of fields with ℤ₃ holonomy projected out on S³/T* (unrefereed), which would
  remove the candidate from the spectrum altogether.*
- *Cosmological-constant row and "What survives": the conditional de Sitter sign is conditional also on the
  unweighted, GL(4)-invariant fibre metric. The density-weighted form |det g|^{1/2}·G (the weighting of DeWitt's
  supermetric) is a conformal change of G whose scaling field is Killing, with |∇ ln|det g||² = 4/(1 + 4λ). Its
  curvature is (−9 − 18/(1 + 4λ))/√|det g|, which is +9/√|det g| at λ = −1/2: the opposite sign.*

**What survives** (the agent's "portable kernels"): the sphaleron bookkeeping (28/79, Gate 724), leptogenesis as an
idea, the conditional de Sitter sign, and the no-boundary question as a question. None of v50's numbers survives.

**Monolith residues** (the monolith is frozen; recorded, not edited). Four unbannered passages contradict its own
corrections: the η = −29/432 proposition (l.17316, reused five times); the "residual CC" supersymmetry sentence
(l.17397–17403); the MacDowell–Mansouri "metric section = EW order parameter" remark (l.17753–17759); and the
dark-matter subsection's "leptogenesis within a factor ~1" (l.34001–34019). Ledger row 16 still reads "U".

## 2. What the construction says about cosmology today

The v50 cosmology (§1) was built on premises that no longer stand. The present construction (the separated reading,
reading A with the repaired Lorentzian datum, D5 declared, parity) has a small but definite cosmological content.
Most of it was established on 28 Sep by DIP (`RESULTS_2026-09-28_declared_input_predictions.md`, uncommitted), in
items that were not framed as cosmology.

| item | content | status | source |
|---|---|---|---|
| History | PS → SM makes monopoles (1.85 × 10¹⁵ GeV); the (10,1,3) carrier also makes Z2 strings (Gμ = 2.9 × 10⁻¹⁰) and parity makes domain walls not bounded by strings. Monopoles formed after inflation overclose; the strings would exceed the LVK one-loop bound (4 × 10⁻¹⁵) by five orders. [Correction, 18 Oct 2026: 4 × 10⁻¹⁵ is LVK O3's bound for loop model B (Lorenz–Ringeval–Sakellariadou). For model A (Blanco-Pillado–Olum–Shlaer) LVK excludes only Gμ ≳ 9.6 × 10⁻⁹, and the pulsar-timing bound (~10⁻¹⁰) is the strongest; 2.9 × 10⁻¹⁰ exceeds that too. The conclusion is unchanged: the monopoles alone require the history. Source: arXiv:2101.12248 Sec. V; `../bundle_predictions_2026-10/working/referee.txt` S4.] So PS must break before the end of inflation, with T_RH < m_R = 4.52 × 10¹³ GeV and no restoration. | CONSISTENT, HISTORY-DEPENDENT; PS-/LR-generic | [R] DIP D9, B9 |
| Baryon number | In reading N the NCG action keeps the fermion-number U(1) that unimodularity removes from the gauge group; 4B = F + (B−L) survives D5. No nucleon decay in any channel. Electroweak sphalerons still violate B + L. | FORCED, NCG-SHARED (reading N only) | [R] DIP A4p |
| Baryogenesis route | With B exact in perturbation theory, the only source of the baryon asymmetry is B − L violation by the Majorana masses, converted by sphalerons: leptogenesis (or another lepton-number route). GUT baryogenesis is absent. | consequence of the row above | [I] |
| Heavy neutrinos | Free in the declared construction (C0). In the texture T0 (M_νD = M_u) the light data fix them: M_N1 ∈ [2.2 × 10³, 5.9 × 10⁶], M_N2 ∈ [7.8 × 10⁶, 3.6 × 10¹¹], M_N3 ≤ 1.9 × 10¹⁴ GeV. N1 thermal leptogenesis is impossible; N2-dominated leptogenesis was left NOT-ASSESSED. Under declared type-II dominance with parity (T2), M_Ni ∝ m_i. | T0-ALLOWED [D2-TENSION, NO-N1-LEPTOGENESIS] | [R] DIP T0, T2 |
| Light neutrinos | T0: m₁ ≥ 2.9 meV (fragile; 0.13 meV for other left rotations), Σ ≥ 0.062 eV, 2 meV under DESI DR2's reported 0.0642 eV; the admissible bound with the oscillation prior passes by 20 meV. | NOT-EXCLUDED | [R] DIP B6, T0 |
| Electroweak vacuum | Metastable, as in the SM: μ_inst = 3.2 × 10¹⁰ GeV, λ(m_R) = −0.0086. | RECORDED | [R] DIP B8 |
| Strong CP | Not solved (PQ-OPEN with three families); θ̄ is declared. An invisible axion needs a second high-scale PQ-charged field. | NOT FORCED | [R] DIP B5; topology review §6 |
| Gravitational contour | The construction does not decide between the no-boundary and the tunnelling weight. | CONDITIONAL | [R] `RESULTS_2026-09-24_qg_structure_tests.md` (G) |
| Observer field | No deterministic evolution, no regular isotropic limit, and no dust or dark-matter derivation from the observer congruence (the quanta-of-geometry / mimetic route). | negative | [R] `RESULTS_2026-09-18_quanta_on_the_metric.md` and `…_core_and_shear_followup.md` |
| Inflaton | Every scalar of the spectral action is conformally coupled (ξ = 1/6). At ξ = 1/6 a quartic inflaton gives acceptable n_s and r (0.965–0.968, 0.006–0.007) but needs λ ≈ 2 × 10⁻¹¹ at φ* ≈ 15 M̄_Pl, about ten orders below the spectral boundary values (λ ~ g²). So the construction has no inflaton; inflation is a declared sector. | new, [C] | `working/cosmo_quick_checks.py` (b) |
| Higgs during inflation | The conformal coupling gives the Higgs m²_eff = 2H² during inflation. For |λ| ≤ 0.02 the barrier top sits 10–20 H out and Hawking–Moss decay is suppressed by e^{−1300} or more, for any H above μ_inst. | new, [C]; the literature window is in §3.3 | `working/cosmo_quick_checks.py` (d) |
| Dark matter | None. The N_i decay; with the global form of §3.2 the only exact Z2 is (−1)^F, so no new particle is stable; an axion needs an extra field. | absent | [I] |

## 3. Candidate work, screened

Each candidate was put through the 28 Sep brainstorm's six questions (`notes/brainstorm_dynamics_2026-09-28/BRAINSTORM.md`
§3): ghosts from the (6,4) form; a fermion-induced vacuum preference; the relation it implies among measured
quantities; truncation artefacts; the SM calibration; and whether it predicts anything generic PS does not.

| candidate | sector | cost | what it decides | prior | screen |
|---|---|---|---|---|---|
| 3.1 Test BAU: can the declared construction make the baryon asymmetry? | cosmology | 1–2 days, frozen protocol | whether the texture T0, alone or with parity's type-II term, survives exact baryon number plus the baryon asymmetry; if it survives, a narrow set of neutrino predictions | T0 type I only: FAIL ~95 % (literature plus an unvalidated pilot at 0.01–0.17 of η_B); T0 with parity: PASS in part ~50 % (not piloted) | passes: uses no fibre dynamics and no vacuum preference; it confronts a declared texture with data (η_B, oscillations, DESI); exact B makes the mechanism forced, not optional |
| 3.2 Spin–PS global form | topology | hours (mostly done here) | the global form of the gauged group (DIP item 6.13); which carriers are admissible; whether PS → SM makes Z2 strings | the structure is forced for the fermions (certain); the rest follows | passes: kinematic; changes the admissible inputs |
| 3.3 A cosmology section for the restatement | cosmology | half a day after 3.1 | nothing new; states what the declared theory implies and does not | — | consolidation |
| 3.4 Housekeeping | both | an hour or two | monolith errata; DIP B9 wording | — | — |

## 3.1 Test BAU: baryogenesis in the declared construction [A + I]

> **Outcome (29 Sep, frozen protocol, run 1).** `spectral_route_2026-09/RESULTS_2026-09-29_testBAU_baryogenesis.md`:
> **T0-P(real) PASS in both histories** (H1 thermal from T_g, H2 T_RH = 1e12 with zero N), not MARGINAL; RV-HIER10,
> RV-TUNE100 and the sequential-only variant agree. **T0-I (type I only) does not pass**: H2 certified FAIL (best
> 1.3 % of eta_B^obs), H1 THEORY-LIMITED only through the overlap envelope (sequential values <= 15 %). So the
> baryon asymmetry of the natural texture comes from parity's type-II term. Caveats in the results section: most
> strict passes put the producing state at the frozen tail boundary z_start = 3 (interior passes exist with thinner
> margins, R_lo 1.0-3.5); the histories are declared idealisations; the mechanism is PS-generic (6 of 10 Haar V_L
> pass). The protocol below is the scoping-stage proposal; the frozen protocol differs (P-type seesaw with real vt,
> 16 classes; the overlap and heavier-state treatment added in three referee rounds).
> **Edge follow-up (Test BAU-E, 29 Sep):** EDGE-ROBUST and TEMPERATURE-ROBUST in both histories; the pass survives
> a tail rule stricter by a factor 3 in z_start (MARGINAL in H2 at the strictest) and starting temperatures moved
> by x/2 (`spectral_route_2026-09/RESULTS_2026-09-29_testBAU-E_edge_followup.md`).

Sources: `working/agent_C2_leptogenesis_literature.txt` (the SO(10)-inspired leptogenesis literature, formulas,
benchmarks, regimes, alternatives and current data, every reference checked on arXiv) and DIP's T0 and T2 cards.

**Why it is the natural cosmological test.**
- Reading N makes baryon number exact in perturbation theory (DIP A4p). So the baryon asymmetry can only come from
  B − L violation by the Majorana masses, converted by sphalerons. In a generic Pati–Salam model other routes exist
  (heavy scalars with ΔB ≠ 0); here leptogenesis is forced.
- B9 fixes the thermal history: PS broken before the end of inflation, T_RH < m_R. W_R exchange at 4.5 × 10¹³ GeV
  causes no extra washout for M_N ≲ 10¹² GeV [A, C2 §4.5].
- DIP left exactly this open: T0 has no N1 thermal leptogenesis, and N2-dominated leptogenesis was NOT-ASSESSED.
- No leptogenesis calculation exists in any spectral-action model [A, C2 §6]. A result would be the first.

**What the literature already implies for T0** [A].
- The literature normalises α₂ = m_D2/(0.400 GeV). T0 has m_D2(m_R) = 0.260 GeV, so α₂ ≈ 0.65. (The SM running value
  of m_c at 10⁹–10¹² GeV is 0.28–0.33 GeV [A, Xing–Zhang–Zhou], so the literature's 0.4 GeV is itself 20–40 % high.)
- The N2 asymmetries scale as α₂². The lower bound found for normal ordering is α₂ ≳ 3.4 with V_L = 1 and α₂ ≳ 1 with
  V_L = V_CKM (Di Bari–Riotto 1012.2343). T0 sits below both.
- The one study with the Dirac matrix exactly equal to the up-quark matrix, in a Pati–Salam model (Di Bari–King
  1507.06431, "case A"), fails without flavour coupling. With flavour coupling it works only in a compressed, mildly
  tuned spectrum that needs θ₂₃ ≥ 51° and δ ≈ 10°–20°. Di Bari–Hu (2507.06144) report that corner excluded by current
  oscillation data (NuFIT 6.0 excludes δ in [4°, 134°] at 3σ for normal ordering).
- Level crossings do not rescue it in the flavoured N2 picture (Di Bari–Re Fiorentin 1705.01935, footnote 22). Only
  a hugely tuned "compact spectrum" M₁ ~ M₂ ~ M₃ ~ 10¹⁰ GeV remains.
- Abada, Hosteins, Josse-Michaux and Lavignac (0808.2058) conclude that type-I N2 leptogenesis in SO(10) "requires
  large corrections to the mass formula M_D = M_u".
- The full mapping of T0 onto the literature's parameters is α = (0.53, 0.65, 0.80). V_L = V_CKM is one point of their
  class I ≤ V_L ≲ V_CKM; a Haar-random V_L lies outside it, and no literature result covers it.
- So T0 as DIP froze it (type I only) is expected to fail.

**A pilot has already been run, so a T0-I card would not be blind** [A, C2 §7.3; disclosed here before any
freezing]. While preparing its design notes, the literature scout ran a rough, unvalidated scan (scratch code, not
kept):
- exact seesaw inversion, full CP asymmetries with a stable loop function, regime-consistent flavoured Boltzmann
  production, three-flavour N1 washout, no flavour coupling, hierarchy cuts;
- control: it reproduces Di Bari–Hu's τ_A benchmark to about 35 % with the right sign, and gives 1.1–1.2 of the
  observed η_B for the literature's α₂ = 5 with (δ, θ₂₃) free.

Results for T0, as a fraction of the observed η_B:
- 0.01 at NuFIT-central (δ, θ₂₃);
- 0.02–0.03 with (δ, θ₂₃) free within 3σ and zero initial N2 abundance;
- at most 0.09–0.12 in electron-flavour corners, which exist only with a thermal initial N2 abundance;
- 0.0007–0.17 over ten Haar-random V_L.

The maxima scale exactly as α₂²: T0 has 1/59 of the α₂ = 5 asymmetry at the same point. Flavour coupling redistributes
an asymmetry whose size is set by ε₂τ κ(K₂τ) ∝ α₂², so it cannot supply the missing factor of ~30. The literature and
the pilot agree: pure type-I T0 fails, by one to two orders of magnitude.

**Why the answer is not already known.** The construction has left–right parity (Test LR; DIP C0 "with P"), and with
parity the seesaw is mixed type I + II. The type-II coefficient v_L ~ (β/ρ)(v²/w) is a declared nuisance (DIP D8).
- With M_D = M_u the type-I part alone is not small: m_D3²/cap ≈ 34 meV against m₃(m_R) ≈ 65 meV [A, C2 §4.4]. So
  "T0 plus parity" is necessarily a mixed seesaw, with the eight dual solutions of Akhmedov–Frigerio
  (hep-ph/0509299).
- In that setting leptogenesis succeeds for four of the eight solutions: Abada et al. (supersymmetric SO(10), T_RH
  ~ 10⁹–10¹⁰ GeV) and Akhmedov et al. (hep-ph/0612194, non-supersymmetric).
- DIP's T0 card inverted the type-I seesaw only, silently setting v_L = 0. The construction's own seesaw is the mixed
  one.
- So the decisive, unpiloted question is T0-P: does parity's type-II term rescue the natural texture?

**Proposed protocol (to be frozen before any computation of T0-P).**
- *Cards.*
  - T0-P (decisive): M_νD = M_u with parity, the mixed seesaw m_ν = v_L F − M_D (F w)⁻¹ M_Dᵀ, v_L scanned as the
    declared nuisance, all eight dual solutions (Akhmedov–Frigerio reconstruction), under the same cap.
  - T0-I (control-grade, not blind): DIP's T0 as frozen (type I, V_L ∈ {V_CKM primary, 1, Haar}), on the accepted
    set. Its expected label, from the literature and the pilot, is FAIL.
  - T2: type-II dominance (DIP card T2). Its Dirac Yukawa is free, so it is scored as a fit only. The inverted-ordering
    pair with M₁/M₂ = 0.985–0.988 [R, DIP] is recorded as a resonance candidate.
  - C0: an existence check with a free texture (expected trivially PASS, i.e. ACCOMMODATING, as for every seesaw
    model with free textures).
- *Method.* Flavoured Boltzmann equations with N2 production in the regime set by M₂ (two-flavour for 5 × 10⁸ ≲ M₂
  ≲ 5 × 10¹¹ GeV, three-flavour below), three-flavour N1 washout, the Davidson–Nardi–Nir flavour-coupling matrices,
  and both initial N2 abundances.
  - Density-matrix cross-checks at the points nearest a regime boundary. For T0, M₂ typically sits near the lower
    boundary, 5 × 10⁸ GeV, which the SO(10)-inspired literature never had to treat [A, C2 §3.2]. The public code
    ULYSSES (2007.09150, 2301.05722) is available as an independent cross-check.
  - The triplet's own decays in T0-P and T2, and resonant CP asymmetries near level crossings, get the resummed
    (regulated) form and a declared tuning measure.
- *Initial conditions.* Zero initial N2 abundance is the primary. With T_RH < m_R there is no W_R or Z′ production of
  N2, so it is populated only by its own inverse decays. The thermal initial abundance is a variant, and phantom terms
  are reported but may not decide a label alone.
- *Controls* (all before any label counts):
  - reproduce Di Bari–Hu's benchmark points τ_A, τ_B and μ within a declared factor (the η_B(m₁) crossings of their
    Fig. 2; only a figure is available);
  - the κ(K) fit;
  - the α₂² scaling at a hierarchical point;
  - the seesaw round trip, with a Takagi residual below 10⁻¹²;
  - complex conjugation of all inputs must flip the sign of η_B.
- *Known traps* [A, C2 §7.2, §7.5]:
  - Phase conventions. DIP builds m_ν = U* diag(m) U†, while Di Bari et al. use U D Uᵀ. With a complex M_D = V_L† D V_L
    this maps δ and the Majorana phases to their negatives at fixed V_L, up to an overall conjugation that flips the
    sign of η_B. So the δ quadrant of any success, and the sign, hinge on a Lagrangian-level derivation of the
    conventions, frozen before the run.
  - The standard loop function ξ(x) loses all its digits for M₃/M₂ ≳ 10⁶, which happens at small m₁. Use the series
    ξ = 1 + 5/(9x) + 13/(18x²) there. M⁻¹ can have condition number ~10¹²; mpmath is pinned if needed.
  - T0's M₂ is typically 10⁸–10¹⁰ GeV, on the 5 × 10⁸ GeV two-/three-flavour boundary that the SO(10)-inspired
    literature never had to treat. Points within a factor ~3 of a boundary are THEORY-LIMITED unless a density-matrix
    check (ULYSSES) is run.
  - Level crossings inside the accepted set (M_N1 up to 5.9 × 10⁶ against M_N2 from 7.8 × 10⁶ GeV) can fake a pass
    unless the tuning is measured and labelled.
  - The data have drifted: NuFIT's δ and θ₂₃ moved octant between 2020 and 2024. Freeze the data rows with arXiv IDs.
- *Data.* η_B = (6.12 ± 0.04) × 10⁻¹⁰, with the leptogenesis literature's 3σ floor 6.01 × 10⁻¹⁰; NuFIT 6.0; DESI
  DR2 with the oscillation prior (m_lightest < 0.023 eV for NO and < 0.024 eV for IO, the paper's eqs. 22–23) as DIP's
  admissible row, the reported Σ < 0.0642 eV as a flag; the KamLAND-Zen m_ββ bound. DIP's ordering rules apply.
- *Decisive quantity and labels* (the scout's proposal, C2 §7.1). R = η_B^max/η_B^obs, maximised over each card's free
  parameters on its accepted set, with (δ, θ₂₃) at NuFIT-central values as the primary and free within 3σ as the
  variant. Report also the fraction of the accepted set with R ≥ 1 and the tuning of the best point.
  - PASS: R ≥ 1 at a regime-valid, hierarchical point (M_{i+1}/M_i ≥ 10).
  - FINE-TUNED-ONLY: R ≥ 1 only at level crossings, compact spectra or resonances (quote the required splitting).
  - THEORY-LIMITED: 1/3 ≤ R < 1 (declared theory factor 3).
  - FAIL: R < 1/3 everywhere.
  - A PASS carries the implied ranges of m₁, Σ, θ₂₃ octant, δ and m_ββ, set against DESI, JUNO, DUNE/Hyper-K and
    LEGEND/nEXO. The SO(10)-inspired pattern is normal ordering only, θ₂₃ in the first octant for 10 ≲ m₁ ≲ 30 meV,
    and a few-meV lower bound on m_ββ.

**What each outcome would mean.**
- T0-I FAIL (expected), T0-P PASS: the construction's natural texture survives only through parity's type-II term.
  That gives the parity sector (so far a nuisance) a cosmological role and turns the dual-solution choice into
  testable neutrino predictions: the first positive cosmological consequence of the declared theory, PS-generic in
  mechanism but forced by exact B.
- Both FAIL: the only data-fixed heavy spectrum is excluded by cosmology under reading N. The charm entry of the
  Dirac neutrino matrix must then exceed m_c by a factor of about 1.5 (V_L = V_CKM) to 5 (V_L = 1), i.e. a sizeable
  (15,2,2) contribution (native to the menu, DIP S9), and the heavy spectrum stays free. A clear negative, recorded
  as such.
- FINE-TUNED-ONLY or THEORY-LIMITED: recorded, with the tuning or the regime that limits it.

**Screen.** It gives no dynamics to the fibre and uses no vacuum preference. It confronts a declared texture
(M_νD = M_u, alone or with parity's type-II term) with measured quantities (oscillation data, DESI, η_B), with a
κ-fit error of 10–30 % checked against density-matrix points. The SM alone makes no baryon asymmetry, which is the
calibration. It adds no input, and its mechanism is forced rather than chosen.

## 3.2 The global form of the gauge group: spin–Pati–Salam [C + I]

DIP's inventory lists the global form of the gauged group as "OPEN (declared)" (`notes/declared_predictions_2026-09-28/inventory.txt`
l.60–64, item 6.13), and the topology review (§7 item 4(i)) and the 28 Sep brainstorm (§4.3) list the spin-PS
question as a cheap unchecked item. It can be settled by representation theory; `working/spin_ps_check.py` does the
arithmetic (log `…_run1_output.txt`).

**Setting.** One family is the Majorana–Weyl module of Cl(7,7) = Cl(1,3) ⊗̂ Cl(6,4), which under
Spin(1,3) × Spin(6,4) is (2, 16) ⊕ (2̄, 16̄) [R: CM test; START_HERE]. With the majorant, Spin(6) × Spin(4) → Spin(6,4)
has kernel ⟨(−1, −1)⟩, so its image is PS = (SU(4) × SU(2)_L × SU(2)_R)/⟨(−1, −1, −1)⟩.

**Proposition S1 (structure group).** The group acting faithfully on the fermions is
G_F = (Spin(1,3) × PS)/⟨(−1_Lor, c)⟩, with c = [(−1₄, 1, 1)] = [(1, −1_L, −1_R)] ∈ PS.
- *Proof.* −1 ∈ Spin(1,3) and −1 ∈ Spin(6,4) are both the element −1 of Cl(7,7), so (−1, −1) acts trivially.
  Conversely, an element (a, z, s_L, s_R) of Spin(1,3) × SU(4) × SU(2) × SU(2) that acts trivially on (2, 16) ⊕
  (2̄, 16̄) is central on each irreducible factor (Schur). On (2,(4,2,1)) it acts as a z s_L and on (2,(4̄,1,2)) as
  a z̄ s_R. Both equal to 1 forces z² = s_R/s_L, which excludes z = ±i, so z = ±1, s_L = s_R = s and a z s = 1. The
  solutions are {(1,1,1,1), (1,−1,−1,−1), (−1,−1,1,1), (−1,1,−1,−1)}. The second is PS's own Z2; the last two are
  (−1_Lor, c) in its two PS forms.
- c acts as −1 on every fermion, and c = exp(3πi(B − L)) on the 4 of SU(4) (quarks and leptons both get −1). So the
  construction identifies fermion parity with gauged matter parity: (−1)^F = exp(3πi(B − L)).
- In the spectral triple itself the same element is Ad(u) for u = (1, 1, −1₄) ∈ U(A_F), which acts as −1 on all of
  H_F. So (−1)^F is a gauge transformation of the finite geometry, independently of the Clifford argument.

**Proposition S2 (existence; a universal spin structure).** A G_F-structure on spacetime X with a PS bundle P exists
iff w₂(TX) = w₂(P), where w₂(P) ∈ H²(X; Z2) obstructs lifting P to SU(4) × SU(2) × SU(2).
- *Correction (29 Sep, restatement §5.2, Prop. prop:spinps-exist).* Precisely: G_F = (Spin(1,3) × Spin(6) ×
  Spin(4))/K with K = {(a, b, d) ∈ Z2³ : abd = 1}, and a G_F-structure exists iff w₂(TX) = w₂(V₆) + w₂(V₄) for the
  SO(6) and SO(4) bundles V₆, V₄ of the PS bundle; "w₂(P)" above is shorthand for that sum. It is realisable on
  every oriented four-manifold (every one is spin^c).
- So the construction's fermions exist on every orientable four-manifold, spin or not. On a non-spin one (CP², the
  Enriques surface) they need a PS 't Hooft flux with w₂(P) = w₂(TX).
- This is the "universal spin structure" that Hawking–Pope and Back–Freund–Forger looked for in 1978 [L, from memory,
  to be checked], without their problem of neutral fermions: ν^c carries SU(4) charge.
- The SM group alone cannot do this: no element of SU(3) × SU(2) × U(1)_Y acts as −1 on every SM fermion, with or
  without ν^c [C, `spin_ps_check.py` part 4]. Pati–Salam can, because B − L is gauged.
- Globally hyperbolic spacetimes ℝ × Σ³ are always spin (orientable three-manifolds are parallelisable), so the
  statement matters only for topology change and the Euclidean sum over topologies.

**Proposition S3 (admissible fields).** A field lives on a G_F-associated bundle iff (−1_Lor, c) acts trivially on it:
Lorentz tensors need c = +1 (even SU(4) quadrality, equivalently 2I_L + 2I_R even), Lorentz spinors c = −1.
- Every inner fluctuation of D_F lies in End(H_F), bilinear in the 16s, so it has c = +1. The whole menu
  Sym²(16) = (1,2,2) + (15,2,2) + 2(6,1,1) + (10̄,1,3) + (10,3,1), the gauge fields, and the declared extensions
  (15,1,1) and (1,1,3) are admissible [C].
- A Lorentz scalar in (4̄,1,2) or (4,2,1) has c = −1, so it is not a field of the G_F theory [C]. That is DIP's
  carrier V-M3, the X_R and X_L of Tests A and M, CCvS's fundamental (2,1,4) Δ of the composite model [A, C3], and
  the elementary X of the 28 Sep brainstorm's §4.1 package. Adding such a field changes the faithful group to the
  direct product Spin(1,3) × PS, whose structures exist only on spin spacetimes.
  - Gauging the sign X ~ −X does not help. (Spin × PS × Z2^τ)/⟨(−1_Lor, c, τ)⟩ is isomorphic to Spin × PS again,
    via (s, p, τ) ~ (−s, cp, 1).
  - The cone itself is admissible as a constrained (10,1,3) ⊕ (6,1,1) field S of rank one (DIP's V-M1). What is
    excluded is making its square root X the dynamical field.
- Perturbatively nothing changes: the product and quotient theories have the same local physics, so no number
  already computed (Tests M and LD, the Hessian test) moves. The difference is global: which backgrounds exist,
  which fluxes and line operators are allowed, and which defects form (Corollary S4).
- The literature agrees [A, C3]. Wang–Wen–Witten §5.1.3 (1810.00844, read in full) require tensorial bosons for the
  Spin(10) GUT on (Spin(4) × Spin(10))/Z2: the 10, 45, 54, 120, 126 and 210 are allowed, and the 16_H, the 144_H
  and gauge-singlet fermions are forbidden. Wan–Wang (1910.14668) give the Pati–Salam analogue,
  (Spin × Spin(6) × Spin(4))/(Z2 × Z2), i.e. "TM ⊕ V is spin". No paper states the 16_H exclusion outright; it is a
  one-line corollary.

**Corollary S4 (gauged fermion parity and Z2 strings).** In the G_F theory the vacuum keeps c: c fixes the (10,1,3)
vev and the rank-one S. But c is not in G_SM, since it acts as −1 on ν^c, an SM singlet (DIP S8, mismatch 2.000).
So the unbroken group is G_SM × Z2 with Z2 = (−1)^F, and π₁(PS/(G_SM × Z2)) = Z2.
- Z2 strings form in the PS → SM transition for every carrier of the G_F theory. Around them every fermion has
  Aharonov–Bohm phase −1, i.e. the combined spin structure is twisted around the string.
- DIP's "M3: no strings" holds only for the elementary X, i.e. only in the product theory.
- So B9's history requirement (PS broken before the end of inflation) holds for every carrier of the natural global
  form: with monopoles in every case and strings in every G_F case.

**What it changes.**
- DIP inventory item 6.13 (global form OPEN) gets a canonical answer: the construction's own global form is spin–PS
  (G_F), and it is the one the NCG menu respects.
- The 28 Sep brainstorm's §4.1 package (an elementary (4̄,1,2) carrier with a dimension-five operator, plus W_B) and
  Test M's X_R, X_L need the product structure instead. That is a new declared input: a spin structure on spacetime
  independent of the PS bundle. C3 puts it as "the brainstorm's §4.1 and §4.3 items are mutually exclusive". This
  does not change Test S's local question (the twisted gap versus the six tachyons), only the global form in which
  its answer would live.
- No new prediction at low energy: in a non-supersymmetric theory gauged (−1)^F adds no selection rule for local
  operators (Lorentz invariance already conserves (−1)^F).
- An aside [A, C3]: if the PS bundle were literally Sym²T*X (the identified reading, excluded), w₂(Sym²T*X) = w₁² = 0
  would force spacetime to be spin. The non-spin benefit needs the independent PS bundle of the separated reading.

**Still to do (hours).** A written proof in proposition form for the restatement. The non-orientable version (Pin
structures, with spacetime parity acting as L ↔ R; Carlip–DeWitt-Morette's Pin± distinguishability bears on the
J₊/J₋ reading choice [L, topology review A3 item 6.11]). A check of Tong's line-operator charges (1705.01853) for
G_F's SM subgroup, i.e. which monopole and line-operator charges the construction allows.

## 3.3 A cosmology section for the restatement

The restatement has no cosmology. What the declared theory implies fits in one section, most of it already
established. It would carry:
- **History.** PS breaks before the end of inflation (monopoles for every carrier; Z2 strings for every carrier of the
  natural global form, §3.2). "No restoration" constrains the maximum temperature of reheating, not only T_RH: for
  perturbative reheating T_max ~ (T_RH² H_inf M̄_Pl)^{1/4}, so H_inf = 10¹³ GeV gives T_RH ≲ 4 × 10¹¹ GeV
  [A, C1 K2; order of magnitude, g* dropped]. The window above the leptogenesis floor stays open.
  - *Correction, 18 Oct 2026* [C, `../bundle_predictions_2026-10/working/referee_checks/` C4, C5]. The standard
    perturbative-reheating maximum is T_max = c (T_RH² H_inf M̄_Pl)^{1/4}, with c = (3/8)^{2/5} (40/π²)^{1/8} g*^{−1/8}.
    - That gives c = 0.449 at g* = 106.75 (0.415 at g* = 200). The value was checked by integrating the Boltzmann
      equations.
    - With it, H_inf = 10¹³ GeV gives T_RH ≲ 2.1 × 10¹² GeV, a factor of 5 above the line above. So H2's
      T_RH = 10¹² GeV is compatible with H_inf = 10¹³ GeV.
    - The bound scales as T_c², and the restoration temperature T_c is set to m_R here, not computed.
    - As a bound on the Hubble rate, H_end < (T_c/c)⁴/(T_RH² M̄_Pl) is about 4 × 10¹³ GeV for H2. That is the level
      of the CMB bound, and it bears on r only if H_* ~ H_end.
- **PS during inflation** [C + I; the idea is agent C3's, (c) item 6].
  - Every scalar of the spectral action is conformally coupled (ξ = 1/6; CCM hep-th/0610241 eq. 3.41 gives ξ₀ = 1/12
    in their ½|DH|² normalisation), so the Majorana radial mode gets +2H² during inflation. PS stays broken only if
    H_inf < M_s/2, with M_s = √(2λ_s) w its mass.
  - With the spectral boundary values (Test A central: λ_s = 2.26 at Λ, 1.30 at m_R; w = 1.42 × 10¹⁴ GeV) M_s ≈ 2.3 ×
    10¹⁴ GeV. So H_inf < 1.1 × 10¹⁴ GeV, i.e. r < 0.2: weaker than BK18's r < 0.036, so nothing new.
  - It would bite only in a completion where λ_s(m_R) is small, as in the Planck-zero (MPP) completions, where the
    ν_R-line quartic "is too small at m_R" [R, the (k_tr, n) map]. Then r ≲ M_s²/(2π² A_s M̄_Pl²): for M_s = 5 × 10¹³
    GeV this is r ≲ 0.01, inside LiteBIRD and CMB-S4 reach.
  - Recorded as a consistency relation between B-modes and the Majorana radial mass, not as a prediction. The
    relation assumes the declared inflaton couples to the Majorana sector only through gravity.
  - *Caveat, 20 Oct 2026* [I; `../test_qg_i_2026-10/NOTE.md` §4a and §9 U4; its referee m9]. H is the expansion rate
    of the metric the PS sector couples to. For an R² scalaron that is H_J ≈ ΩH_E (Ω² ≈ 4N/3), not H_E. The criterion
    holds as written for an inflaton minimally coupled in the matter frame.
    - For the R6 scalaron (route QG-I, `../qg_bundle_scoping_2026-10/NOTE.md` §8) and M_s = 7.18 × 10¹³ GeV from the
      Gildener–Weinberg vacuum test (`../vacuum_gw_2026-10/`), not the spectral value above, H_J/(M_s/2) = 3.76–3.88
      at the pivot exit, against 0.43–0.46 with H_E: the criterion fails [C, Test QG-I §4a].
- **Baryogenesis.** Exact B makes leptogenesis the only route; the answer of Test BAU.
- **Inflation.** The construction has no inflaton (§2), and the spectral action supplies no Starobinsky term. The
  CMB status [A, C3]: n_s = 0.9743 ± 0.0034 (P-ACT-LB), 0.9709 ± 0.0038 (P-ACT), 0.9682 ± 0.0032 (a 2025 CMB-only
  combination, 2512.10613); r < 0.036 (BK18), < 0.032 (PR4 + BK18). Starobinsky sits at the ~2σ edge and is not
  excluded. PS or SO(10) inflation at a 10¹³–10¹⁴ GeV breaking scale always uses an extra singlet or supersymmetry.
- **The Higgs through inflation and reheating.** ξ = 1/6 lies inside every window found [A, C3 (b)]: the lower bound
  is 0.05–0.07 for single-field inflation (2011.03763) and 0.1 for Starobinsky (2207.00696); the upper bound ~4–5
  for quadratic chaotic inflation (1709.00398) and ~1.6–1.7 for Starobinsky (2206.05926). It is also the point of
  least Higgs production after inflation. So the SM's metastable vacuum survives inflation and reheating at any
  allowed H_inf. This holds at one loop only (β_ξ ∝ ξ − 1/6), and it is NCG-generic.
  - *Note, 20 Oct 2026* [L; `../test_qg_i_2026-10/NOTE.md` §4a, §4d and §9 U6; its referee S2]. The Starobinsky lower
    end, ξ ≳ 0.1 (2207.00696), is computed with the renormalisation scale fixed in Einstein-frame variables (its eqs.
    33–45), not with matter regularised on the fundamental metric as Test QG-I reads the declared theory. The upper
    end's source (2206.05926) works implicitly with the matter-frame field. So the lower end is prescription
    dependent. No label of Test QG-I depends on it.
- **Dark matter.** None in the construction; the options are declared: an axion with an extra high-scale field, or a
  new sector. The observer congruence does not give dust (18 Sep).
- **Strong CP.** Not solved (DIP B5).
- **Cosmological constant.** Only the conditional de Sitter sign of the isolated R_F = −9 term (§1).
- **The gravitational contour.** No-boundary versus tunnelling undecided (Test G).
- **What is new relative to generic PS.** Exact B (reading N), ξ = 1/6 for every scalar, the spin–PS global form and
  its strings.

## 3.4 Housekeeping (cheap)

- A short errata note for the frozen monolith (not an edit): η(S³/T*) = −29/432 should be ±167/144 (six uses); the
  four unbannered residues of §1; ledger row 16 still "U". Also C1's item E9: the monolith's own falsifier "a robust
  Σm_ν < 0.10 eV would falsify the solar-pair branch" looks triggered by DESI DR2 within ΛCDM, and no document
  adjudicates it (a phase-I branch; one paragraph).
- DIP's B9 wording: state the history on T_max, and note that "M3: no strings" belongs to the product global form.
- DIP's open D2'-ORDERING question has an answer [A, C2 §5]: the DESI DR2 neutrino paper (2503.14744) gives, with the
  oscillation prior, m_lightest < 0.023 eV for normal and < 0.024 eV for inverted ordering (its eqs. 22–23), so the
  admissible row applies to both orderings.

## 3.5 Considered here and not recommended

- **Reviving Starobinsky inflation from the spectral action.** For a Dirac operator the a₄ coefficient is
  −18 C² + 11 E₄ with no R² term (conformal invariance) [C, `cosmo_quick_checks.py` (a)]. Gate SC249 found this on
  15 Jul: v50's c(R²) = 125/4 is the value with the wrong sign of Gilkey's endomorphism, on a functional (the spectral
  action on Y¹⁴) that is not defined in Lorentzian signature (§1). A Starobinsky R² term with M_S ≈ 1.3 × 10¹³ GeV
  would need a dimensionless coefficient near 10⁹, far beyond what a spectral action or a loop supplies. And the
  monolith's gates 469–486 and 535 already closed every revival route.
  *25 Oct: two of those closures were withdrawn on 7 Sep (`canon/CONSTRUCTION_CORRECTIONS_2026-09-07.md` C10 and
  C11: a finite c_R can be declared, and R_Y³ contains 3R_F R_X²). The verdict stands on other grounds (audit of
  old ideas, 25 Oct, `../old_ideas_audit_2026-10-25/NOTE.md`; unrefereed): on a product geometry the heat kernel
  factorises, so an R_X² term could only come from the base's a₄, which has none, and the 3R_F R_X² inside R_Y³
  cancels in the full a₆; the anomaly-tower model's own plateau caps A_s at about 8 × 10⁻¹⁰, below the measured
  2.1 × 10⁻⁹. R² stays a declared outer input, as in Test QG-I.*
- **The Majorana condensate as the inflaton** (which would make B9's history automatic). Conformal coupling forbids it
  (§2, inflaton row).
- **Mimetic or observer dust as dark matter.** Tested on 18 Sep (no dust or dark-matter derivation). A declared
  mimetic constraint would be one more input with no prediction.
- **Cosmological constant mechanisms of v50** (Euclidean and Z3 supersymmetry, η-invariants of S³/T*, Casimir energy).
  All rest on the S³/T* sector and the Y¹⁴ functional (§1).
- **Cosmic topology.** Wilson lines on the cosmological spatial slice would give masses of order H₀; the W_B holonomy
  needs an internal space (topology review §3), and the only one the programme built has no stable vacuum (Test FVS).
- **Gravitational waves from the PS transition or its defects.** B9 dilutes the defects, since the transition must
  happen before the end of inflation; and a first-order transition at ~m_R would peak near MHz anyway.
- **Topology as a vacuum selector.** Closed by the topology review (class-weighted lock, Hosotani monotonicity). *(30 Oct, spectral-action audit: the class-weighted lock is for completely monotone cutoffs.)*
- **The cosmological singularity as the fibre's dynamical arena (BKL, E10).** The one place in cosmology where "the
  metric at a point" is the dynamics. It is the brainstorm's §4.2(c): a reading project with low odds and no
  near-term test. It stays there.
- **A topology-dependent inflaton potential** (Marcolli–Pierpaoli–Teh: the non-perturbative spectral action on
  spherical space forms and flat tori [A, C3]). It needs a spectral inflaton, which the construction lacks, and a
  small cosmic topology, which the CMB disfavours.
- **Test S** (the W_B twisted gap against the Hessian test's six tachyons). A topological test, but of the vacuum
  dynamics, and after §3.2 its package needs the product global form. It stays on the dynamics list, where the
  brainstorm put it.

## 4. Recommendation

1. **Freeze and run Test BAU (§3.1), with T0-P as the decisive card.** It is the one cosmological question with a
   decisive answer. It follows directly from DIP (exact B, the history, T0's open N2 item). It has literature
   benchmarks to validate against, and either outcome says something: a positive consequence through parity's type-II
   term, or a clean exclusion of the natural texture. The type-I card is already all but settled (FAIL), and is not
   blind. It would also be the first leptogenesis calculation in any spectral model.
2. **Write up the spin–PS proposition (§3.2)** for the restatement, alongside the class-weighted lock. It answers
   DIP's open item 6.13 with the construction's own global form. It adds a reason why the NCG menu has no spinorial
   scalars. It shows that PS → SM always makes Z2 strings. And it records that the brainstorm's §4.1 package needs a
   different global form.
3. **After 1, add the cosmology section (§3.3) to the restatement**, and do the housekeeping (§3.4).
4. **Leave aside** the items of §3.5. None of v50's cosmological numbers can be revived: they rested on premises
   that are gone, and two of them were plain errors (the a₄ sign, the η-invariant).

What this sector can and cannot do for the programme:
- It can give the declared theory a consistent history and, perhaps, one or two data-facing consequences, all
  conditional on reading N.
- It cannot supply the missing dynamics. The inflaton, the dark matter and the cosmological constant are outside
  the construction, as the vacuum is.

## 5. Files and caveats

- `working/agent_C1_cosmology_inventory_and_trail.txt`: the v50 cosmology inventory (C01–C44), fates with records,
  the monolith's current cosmology, portable kernels, untested items, and the agent's own checks (Gilkey sign; the
  S³/T* η-invariant).
- `working/agent_C2_leptogenesis_literature.txt`: SO(10)-inspired leptogenesis paper by paper, formulas and
  benchmarks, regimes and theory error, alternatives (resonant, ARS, non-thermal, type II / triplet, W_R washout),
  data as of 29 Sep 2026, and design notes for Test BAU.
- `working/agent_C3_ncg_cosmology_global_structure.txt`: spectral-action cosmology (ξ, no R², no inflaton), Higgs
  stability windows, CMB status, PS inflation, global structure (Wang–Wen–Witten, Wan–Wang, Tong), mimetic dark
  matter and preferred-frame bounds, spectral-PS cosmology (none exists).
- `working/cosmo_quick_checks.py` and its log: the Dirac a₄ decomposition, conformal-coupling quartic inflation, the
  Starobinsky reference numbers, the Higgs barrier during inflation.
- `working/spin_ps_check.py` and its log: admissibility of the menu and carriers under G_F; c = exp(3πi(B − L));
  no spin–G_SM structure; vacuum stabilisers.
- **Caveats.**
  - Nothing here is pre-registered. Test BAU's priors are judgements from the literature, plus the scout's
    unvalidated T0-I pilot (scratch code, not kept; its method is in C2 §7.3, enough to redo it). A frozen protocol
    must declare that pilot. The decisive card T0-P has not been computed by anyone here.
  - The spin–PS propositions are short arguments with a representation-theory check, not a refereed proof.
  - The agent reports are line-referenced but unrefereed. Their "[inferred]" items count only where this note says
    it re-checked them: the η-invariant arithmetic, the Gilkey decomposition, the literature summaries used in §3.1.
  - DIP and the 28 Sep brainstorm, on which much of this builds, are themselves uncommitted.

## Rider, 23 Nov 2026 (check VC; appended, the lines above are unchanged)

- The row "Higgs during inflation" of §2 (l.117) was written for an SM-like Higgs. It does not hold at the gauge-loop
  benchmark K1: `../vacuum_caveats_vc_2026-11-23/` (refereed once; `DISPOSITIONS_VC.txt` takes precedence).
  - With xi = 1/6 for every scalar, inflation pushes the D5 vev down. That de-tunes the light Higgs's hierarchy tuning
    by more than its conformal mass: m^2 = -0.44 H^2 at any H.
  - It is then safe only for H_inf below about 1e9 GeV (ESTIMATE). K1's recorded history, with the declared plateau or
    quadratic inflatons, has H_inf >= 6.7e9 GeV.
- The row "History" (l.107) is not affected at K1.
  - Pati-Salam breaking itself survives inflation up to H of about 1e13 GeV.
  - After inflation D5 is kept up to T = 1.5e13 GeV, far above K1's T_max of at most 1.1e12 GeV.

## Rider 2, 24 Nov 2026 (check IH; appended, the lines above are unchanged)

- The ESTIMATE in the rider above ("safe only for H_inf below about 1e9 GeV") is now computed:
  `../inflation_higgs_ih_2026-11-24/` (refereed once; `DISPOSITIONS_IH.txt` takes precedence). Frozen label:
  IH-MARGINAL.
  - At K1's two-loop matching and central SM inputs the light Higgs survives inflation for H <= 3.15e9 GeV, a factor
    2.1 below K1's H_inf >= 6.75e9 GeV. With the measured M_h it holds for M_t <= 172.36 GeV.
  - Its curvature mass is m^2 = -0.50 H^2 (xi_eff = -0.042 at m_R, including a one-loop curvature threshold).
- So l.117's "+2H^2" still does not hold at K1. The history needs, at central inputs, a small-field inflaton with
  m_phi / H >= 4.3, or curvature couplings about 20 % away from 1/6.

## Rider 3, 24 Nov 2026 (check IH-R; appended, the lines above are unchanged)

- At the record's RG-improved matching (`../inflation_ri_ihr_2026-11-24/`, refereed once; IHR-MARGINAL), K1's history
  survives at two of three scale choices. Every verdict turns on the matched Higgs mass against about 125.6 GeV, by
  margins below the matching's own uncertainty. With the measured Higgs mass it fails.
- So the history condition above is undecided at the record's precision, not established.
