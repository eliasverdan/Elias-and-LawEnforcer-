# Why the dynamics come out "close but off", and where the fix must come from (25 September 2026)

*Written at the author's request: "seems that we are still unable to source a proper dynamical framework … our
dynamics are very close, but always a bit off … lets think about what is going wrong and where the fix might come
from." A diagnosis, not a frozen protocol: it reinterprets existing results and adds one calibration
(`working/sm_criticality_baseline.py`). The tests it proposes are set out for a new session in
`spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md`.*

Tags: **[C]** computed here, **[R]** from a committed record (cited), **[L]** literature, **[I]** interpretation.

## 0. Bottom line

1. **The misses are systematic, and there are two kinds.**
   - Magnitudes come out a bit off, always in the same direction: a heavy top and a heavy Higgs whenever the spectral
     action's boundary relations are used.
   - Structure comes out exactly wrong: the vacuum orientation, the light doublet's type and flavour democracy.

   A miss that always points the same way signals a missing ingredient, not a mis-set parameter.
2. **Both kinds have one cause.** The spectral action is the fermion-induced part of the bosonic effective action
   (Andrianov–Lizzi). It carries two built-in biases:
   - its coupling relations are *compositeness conditions*, which typically overshoot;
   - it is *Schur-convex*: Pauli exclusion spreads spectra, while the Standard Model is dominated by one direction in
     every channel.

   Every result that has worked came from outside the fermion-induced class: Planck-scale criticality, heavy
   tree-level exchange, algebraic axioms and topology.
3. **"Close" is mostly the Standard Model's own near-criticality** [C].
   - The SM alone, with λ = 0 at the reduced Planck mass and M_h = 125.20 GeV, needs M_t = 170.95 GeV.
   - Its multiple-point pair is (172.62, 128.66) GeV at 3 loops, or (172.47, 128.58) at 2 loops, the Planck protocol's
     S2.
   - Test M gives 173.53 GeV at M_h = 125.20. That is +2.58 GeV from the SM's λ = 0 line and +0.96 GeV from the
     measurement.
   - So M_t and M_h near the Planck-critical line are weak discriminators of the construction's dynamics.
4. **The fix is a division of labour, not a better functional** (§4). Each principle does the one job it is reliable
   for:
   - geometry and the finite-geometry axioms supply the content and the *shape* of D_F;
   - the spectral action supplies the kinetic normalisations and gauge unification;
   - Planck-scale gravitational boundary conditions (criticality) supply the magnitudes;
   - a bosonic tree-level sector supplies the vacuum structure, if it is to be dynamical at all.
5. **The one open flavour constraint is now read** (§3) [L]. The Dąbrowski–Sitarz Hodge condition is a non-degeneracy
   condition.
   - For Pati–Salam it forbids y_ν = y_t (n = 1). So it forces the 126-type admixture Test M needed.
   - It is an open condition and fixes no value: flavour stays an input.

## 1. How close is "close"? [C]

`working/sm_criticality_baseline.py` imports `pt_engine.py` unchanged (sha256 `726a5fa3…7777`: Buttazzo et al.
matching and SM RGEs). Its log is `working/sm_criticality_baseline_run1_output.txt`.

| model and condition | M_t (GeV) | M_h (GeV) | source |
|---|---|---|---|
| SM, λ = 0 at 2.435 × 10¹⁸ GeV, M_h input (3-loop; 2-loop) | 170.95; 170.84 | 125.20 | [C] |
| SM, λ = β_λ = 0 at 2.435 × 10¹⁸ GeV (3-loop; 2-loop) | 172.62; 172.47 | 128.66; 128.58 | [C]; 2-loop = Planck protocol S2 [R] |
| SM, λ = β_λ = 0 at 1.22 × 10¹⁹ GeV (3-loop; 2-loop) | 174.21; 174.07 | 132.04; 131.97 | [C]; 2-loop = Planck protocol Q.0 [R] |
| Test M: PS + parity + triplets, λ = β_λ = 0 at M̄_Pl, n fitted to M_h | 173.53 | 125.20 (fitted) | `RESULTS_2026-09-25_mpp_parity_top_mass.md` [R] |
| measured | 172.57 ± 0.29 | 125.20 ± 0.11 | PDG 2024 |

- **Where the SM sits.** At the measured top mass, the SM's own λ(M̄_Pl) = −0.0105, and β_λ is already ≈ 7 × 10⁻⁵ where
  λ vanishes. The SM sits on the edge of criticality.
- **What any Planck-critical model inherits.** Any completion that imposes λ ≈ 0 near the Planck scale lands within
  about 2 GeV in M_t. The choice between the reduced and the non-reduced Planck mass alone moves the SM's
  multiple-point pair by 1.6 GeV in M_t and 3.4 GeV in M_h.
- **What Test M's own record credits to the construction** (item 4): the PS content, parity (which fixes m_R), the
  heavy-singlet threshold that lowers M_h, and n. Those shift M_t by +2.6 GeV at fixed M_h, and the fit of n spends the
  Higgs mass.
- **The better discriminators** are therefore quantities the SM's criticality does not already fix: m_R, the heavy
  spectrum, n itself and neutrino observables (§5).

## 2. Two kinds of miss, one cause

### 2.1 Magnitudes "a bit off": compositeness overshoot [R + I]

| result | boundary condition | M_t (GeV) | M_h (GeV) | record |
|---|---|---|---|---|
| step 2 (16 Sep) | spectral relations at Λ | ≈ 186 | ≈ 177 | memory note spectral-step2; `notes/step2_result.md` |
| step 3 (16 Sep) | pure-10 Yukawa | — | 171–178 | `notes/potential_result.md` |
| A (24 Sep) | spectral sum rule 3y_t² + y_ν² = 4g², M_h fitted | 181.7 ± 0.6 | 125.2 (fit) | `RESULTS_2026-09-24_predictive_tests.md` |
| C.1 (24 Sep) | spectral gauge and Yukawa relations at Λ, quartics vanishing at the Planck scale | 176.85 | — | same |
| Q (24 Sep) | multiple-point at M̄_Pl, n = 1 | 179.4 | 140.4 | `RESULTS_2026-09-24_planck_scale_tests.md` |
| sibling (24 Sep, not pre-registered) | multiple-point, n fitted | 173.26 | 125.2 (fit) | same |
| Test M (25 Sep) | multiple-point + parity + triplets, n fitted | 173.53 | 125.2 (fit) | `RESULTS_2026-09-25_mpp_parity_top_mass.md` |

- **Why.** The bosonic spectral action is the action induced by the fermions (Andrianov–Lizzi, arXiv:1001.2036;
  Andrianov–Kurkov–Lizzi 1103.0478). Its relations at Λ, g² = π²/(2f₀), λ = 8g²ρ and 3y_t² + y_ν² = 4g², are therefore
  compositeness conditions. High-scale compositeness conditions characteristically give a heavy top and Higgs, as in
  top condensation (Bardeen–Hill–Lindner, PRD 41 (1990) 1647).
  - The overshoot shrinks as soon as the Higgs-sector relations are replaced by Planck-scale criticality, and the
    measured SM itself sits at that criticality (§1).
  - The programme's own records already say this in pieces:
    - step 2 calls its 40% Higgs excess "the standard noncommutative-geometry overshoot of 2007"
      (`notes/step2_result.md` l.48);
    - the predictive-tests record finds that A and C.1 "fail on the same relation: the spectral Yukawa–gauge sum rule"
      (`RESULTS_2026-09-24_predictive_tests.md` l.427–430).
- **A second reason not to trust the quartic relation.** The exact homogeneous spectral action is monotone along every
  ray, so the a₄ quartic relation is a truncation-level statement (audit stage A).

### 2.2 Structure "exactly wrong": Pauli democracy [R + I]

- **The theorem.**
  - A positive single trace Tr F(D†D) is Schur-convex *(30 Oct, spectral-action audit: in flat space with constant fields; at φ = 0 for the Majorana reading)*. Rank one is its fixed-norm maximum; this is the lock theorem
    (`notes/missing_ingredients_2026-09-22/SYNTHESIS.md` §2.1).
  - Test B extended it to curved and compact backgrounds, the topology review to every flat connection
    (`notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md` §2), and the fifth-dimension wall toys to index-protected zero
    modes (same, §5). *(30 Oct, spectral-action audit: the curved, compact and flat-connection extensions are for completely monotone cutoffs, the last class by class.)*
  - Physically, fermion loops prefer the most evenly spread mass spectrum.
- **The Standard Model is the opposite: one direction dominates in every channel.**
  - One superheavy right-handed state per family (D5).
  - One light Higgs doublet, which must be up-type.
  - One heavy family (m_t ≫ m_c ≫ m_u), and a CKM matrix close to the identity.
- **Where the programme has met this democracy:**
  - the Majorana orientation (the one wall);
  - the doublet wall: with spectral structure the light doublet is down-type, with an exact PQ U(1) (`SYNTHESIS.md`
    §2.3);
  - phase II's flavour:
    - the unfitted lepton ratio m₂/m₁ = 1.4389 against 206.77 (`audits/PREDICTION_DELIVERABLE_2026-09-08.md`);
    - a family-symmetric successor with every charged-family pole triply degenerate (`notes/status_report.md` l.71);
  - gauge alignment (Peskin–Preskill), which also prefers the less broken orientations: entangled (13/2 against 11/2)
    or (6,1,1)/Sp(4).
- **The same functional read two ways** [I]. The "maximum entropy" reading of the same fermionic functional selects the
  SM, because the CCvS entropy is maximised there (`ADDENDUM_2026-09-23_other_side.md` §2). The energetic reading
  selects spread. The split between the two readings is underived.

### 2.3 What has worked, and where it came from [R]

| result | mechanism | fermion-induced? |
|---|---|---|
| Test M: M_t within 0.96 GeV at one fit | Planck-scale criticality. β_λ = 0 at λ = 0 is a boson–fermion balance: 6y_t⁴ + 2y_ν⁴ = (3/8)[2g_L⁴ + 2g_R⁴ + (g_L² + g_R²)²] at k_tr | no (a boundary condition) |
| J: Majorana alignment, sign-free for c_T > β | tree exchange of a heavy (1,1,3) triplet, ΔV = −c_T(q − t²/2) | no (bosonic, tree level) |
| D5 | the order-one axiom plus the photon condition on the background (CCM Def. 2.20, Rem. 2.19) | no (an axiom) |
| W_B projection | a holonomy: the colour-centre Z3 exp(4πiY) removes the competitors on the cone | no (topology) |
| the kinematic core (PS, 16, hypercharges, J, parity, m_R through parity) | geometry | no |

Nothing that worked came from the fermion-induced functional acting on the shape of D_F.

## 3. The Hodge-duality condition, read in full [L]

Dąbrowski–Sitarz, arXiv:1806.07282 (JHEP 02 (2019) 068), building on Dąbrowski–D'Andrea–Sitarz, arXiv:1703.05279.
This was the one untested flavour constraint (`SYNTHESIS.md` §6 item 4; `working/P4_referee.md` M4).

- **The condition.** The commutant of the algebra Cl_D(A) generated by A and [D, A] is anti-unitarily equivalent to it:
  (Cl_D(A))′ = J Cl_D(A) J⁻¹. The fermions are then "quantum de Rham forms" (their eq. 2.6).
- **What it requires** (their §4, for the SM algebra with Dirac neutrinos and no leptoquarks):
  - every Yukawa matrix invertible: no massless fermion, all neutrinos massive;
  - Υ_νΥ_ν* and Υ_eΥ_e* generating the full M_g, and likewise Υ_uΥ_u* and Υ_dΥ_d*. By Burnside this means no common
    eigenvector, i.e. nondegenerate mixing;
  - lepton eigenvalues distinct from quark eigenvalues. Their sufficient condition is that the Υ_ν and Υ_u
    eigenvalues differ, and so do those of Υ_e and Υ_d. For one generation, |Υ_ν| ≠ |Υ_u| and |Υ_e| ≠ |Υ_d| is
    necessary and sufficient.
- **For Pati–Salam** [I]. A pure (1,2,2) Dirac Yukawa gives Υ_ν = Υ_u and Υ_e = Υ_d exactly, which violates the
  condition. So the Hodge condition *requires* the (15,2,2)/126 admixture that splits quarks from leptons, i.e. n ≠ 1,
  as Test M needed. It is an open condition, however: it excludes degenerate points and fixes no value of n.
- **Status.** Flavour (M4) stays an input. The Hodge condition is a consistency filter, not a selector. It is on the
  same side as the other algebraic conditions: it disfavours exactly the degenerate, democratic points that the energy
  functional favours.
- **Not done.** A direct check on the reading-A Pati–Salam D_F *with its Majorana block*: Dąbrowski–Sitarz treat Dirac
  neutrinos only.

## 4. Where the fix must come from: a division of labour [I]

| job | principle that should do it | status | evidence |
|---|---|---|---|
| content and kinematics (PS, 16, hypercharges, J, parity; m_R through parity) | the metric bundle and the finite geometry | established, conditional on declared inputs | `START_HERE.md` |
| the *shape* of D_F: which fermions it connects (D5), non-degeneracy (n ≠ 1, massive ν, generic mixing) | axioms on the background: order one plus the photon condition, Hodge duality | D5 declared (option (a)); Hodge read, not yet applied to reading A | `ADDENDUM_2026-09-23b_D5.md`; §3 |
| kinetic normalisations; gauge unification (g₄ = g_L = g_R at Λ) | the spectral action, a₂/a₄ kinetic terms | reliable | CCvS; step 2 (Λ ≈ 10¹⁵, m_R ≈ 4 × 10¹³ GeV) |
| magnitudes: Higgs-sector quartics, Yukawa ratios at the Planck scale | gravitational boundary conditions at M_Pl (criticality: the multiple-point principle or asymptotic safety) | one pre-registered pass with one fit (Test M). P (asymptotic safety) inconclusive at 123.9 GeV | Test M; Planck protocol |
| vacuum structure as dynamics (only if wanted beyond the axioms) | a bosonic tree-level sector (heavy (1,1,3) exchange) | model building (J); the triplet is not in the fluctuation menu | J |
| not these | fermion-induced functionals for the shape; topology or walls for signs; reality sectors, twists, trace weightings | closed | lock theorem; class-weighted lock (completely monotone cutoffs; 30 Oct, spectral-action audit); two-region FAIL; topology review |

**Reading.**
- D5 becomes "the vacuum is a genuine spectral triple". The ground state satisfies the axioms (order one, photon
  condition, and perhaps Hodge duality) that its fluctuations need not satisfy.
- This is the finite-space analogue of not letting the Einstein–Hilbert action choose the spacetime topology.
- In Pati–Salam, D5 is spontaneous, because the PS fluctuations violate order one. So this is a principle about the
  ground state, with the same content as option (a). What it adds is a stated rationale, and a place for the other
  shape conditions.

**Consequence for the programme's language.**
- "Derive the dynamics" splits into two different questions.
  - (i) Which axioms fix the shape of the background D_F? That is kinematics in the NCG sense.
  - (ii) Which boundary conditions fix the magnitudes? That is gravitational.
- The spectral action answers neither. It supplies the kinetic terms that connect them.

## 5. What would decide it

Each of these is set out, with rules, in `spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md`.

1. **T1. An independent check of the topology review's three general results:** the class-weighted lock, the charge-bit
   no-go and the spectral-triple orbifold lift. They are candidates for the restatement paper.
2. **T2. The orientation under Planck-critical boundary data with Test M's content.**
   - The question: do the radiatively generated couplings give the one-sided ν_R vacuum and the SM orientation?
   - This is Test M's open item and test J's mechanism with no tree-level input.
   - If yes, one boundary principle supplies both magnitudes and orientation.
3. **T3. A zero-parameter Test M.**
   - Find a principle that fixes n before looking at (M_t, M_h). Candidates: an asymptotic-safety Yukawa fixed point
     with the LRT content, a finite-geometry condition on the Dirac block, or a second observable that depends on n.
   - Then run Test M's engine at that n with no refit.
4. **T4. Test M's robustness.**
   - Heavy-threshold matching beyond tree level, where the W3 variants failed.
   - A principled transition scale k_tr, which dominates Δ_th.
5. **T5. The constrained theory.**
   - Impose the shape axioms on the reading-A background and minimise the spectral action on the allowed set.
   - Then run the radial Majorana quartic with the boundary relations to m_R (option (a)'s next step,
     `ADDENDUM_2026-09-23_other_side.md` §5).

## 6. Caveats

- **What kind of document this is.** A diagnosis: an interpretation of committed results plus one calibration. Nothing
  here is pre-registered.
- **The compositeness reading is a pattern, not a theorem.** It is the programme's own runs plus the standard
  literature on compositeness boundary conditions.
- **The Hodge reading applies to the SM algebra with Dirac neutrinos.** Its application to the Pati–Salam reading-A
  D_F is by analogy until checked (§3).
- **Criticality is not derived.** The multiple-point principle and asymptotic safety are external principles, and the
  asymptotic-safety test P was inconclusive.
- **Test M's own caveats stand.** The robustness cap was met exactly, and the electroweak vacuum is metastable
  (λ < 0 from 2.3 × 10⁹ GeV to m_R).

## 7. Files

- `working/sm_criticality_baseline.py`: the SM-only criticality calibration. It imports `pt_engine.py` unchanged and
  reads Test M's central values from `results/mp_run.json`.
- `working/sm_criticality_baseline_run1_output.txt` and `working/sm_criticality_baseline.json`: its log and record.
- `spectral_route_2026-09/FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md`: the prompt for the session that runs
  T1–T5.

## Addendum, 25 September 2026 (evening): status after the pre-registered tests T1–T4

*Appended after the tests of `FOLLOW_ON_PROMPT_2026-09-25_dynamics_tests.md` were run as frozen protocols. The body
above is unchanged. Details and numbers: `spectral_route_2026-09/SUMMARY_2026-09-25_dynamics_tests.md` and the five
`RESULTS_2026-09-25_T*` files it indexes.*

- **§3 and bottom line 5: corrected.**
  - The Dąbrowski–Sitarz condition, computed on the reading-A vacuum algebra (ℂ ⊕ ℍ ⊕ M₃(ℂ)), fails only when a
    Yukawa vanishes or when *both* quark–lepton pairs are degenerate (|Υ_ν| = |Υ_u| *and* |Υ_e| = |Υ_d|). T3A, 242
    grid points, no exception.
  - That is what DS's own §4.1 ansatz gives: their mixing element needs both equalities. The reading "both
    inequalities are required" in §3 is stronger than their computation.
  - So the condition does **not** forbid y_ν = y_t (n = 1) when y_τ ≠ y_b, as at m_R (y_τ/y_b = 1.54). It does not
    force the 126 admixture Test M needed. It requires a quark–lepton splitting in at least one sector.
  - The Majorana block, which DS did not treat, changes nothing.
  - With the full PS algebra the condition holds only at the SU(4)-symmetric point, without the Majorana block.
- **§1 and bottom line 3 ("close" is the SM's near-criticality): confirmed, with the construction's own numbers** (T4).
  - Test M's pass rests on k_tr = M̄_Pl.
  - At the pre-registered principled scale M_Pl, with full-content running and one-loop heavy thresholds, M_t = 174.24
    ± 0.80 GeV at M_h = 125.20. The deviation is 1.67 against a bound of 1.38: **FAIL**.
  - The threshold improvements alone change Test M's number by +0.04 GeV (173.57 at M̄_Pl).
- **§4, magnitudes from criticality: weakened.** No principle tried fixes n (T3).
  - (i) The asymptotic-safety fixed-point ratios halve the Majorana Yukawa. The singlet quartic then runs negative from
    its Planck zero and there is no ν_R vacuum.
  - (ii) The finite geometry is silent.
  - (iii) b–τ under a common admixture gives n = 2.36, M_t = 162.8, M_h = 100.4 GeV.
  - All three stage-B labels are INCONCLUSIVE under the frozen guards; none is close.
- **§4, vacuum structure from a bosonic tree-level sector: confirmed and sharpened** (T2).
  - Planck-zero data give three one-loop sign walls: λ_T < 0 (triplet direction unbounded), ρ < 0 (one-sidedness
    impossible inside the EFT window) and π2R > 0 (down-type light doublet).
  - The last two, and VA's β > 0, come from fermion boxes: the fermion-induced democracy of §2.2 reappears in the
    running.
  - The bosonic sector needs its own boundary data in three places. With λ_T > 0 supplied, orientation alone needs
    only c_T ≈ β_rad ≈ 0.19 at M̄_Pl.
- **H3 (topology review).** The class-weighted lock is **corrected**: it holds for *parallel* D_F; "[A_μ, D_F] = 0" is the
  wrong condition. The charge-bit no-go and the orbifold lift are **confirmed** (T1).
- **Not run:** T5.
- **Next steps** are listed in the summary:
  - fix k_tr without M_t;
  - declare and test the bosonic vacuum data at the k_tr used;
  - move to observables that criticality does not fix.
