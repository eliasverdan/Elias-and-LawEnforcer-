# Test Y-PR: the Spin(10)-factorised Yukawa tensor under the construction's parity -- frozen protocol (29 November 2026)

*Written at the author's request of 29 Nov ("yes", to building Test Y-PR after Scoping Y-P0,
`notes/yp0_parity_flavour_scoping_2026-11-29/NOTE.md`, §4–5). Main session.*
- *Refereed before the freeze (29 Nov; `notes/test_ypr_2026-11-29/referee_prefreeze.txt`, ACCEPT WITH CORRECTIONS,
  3 MUST / 6 SHOULD / 6 MINOR). Section 0.4 lists the changes made in response
  (`notes/test_ypr_2026-11-29/DISPOSITIONS_prefreeze.txt`).*
- *Frozen before any fit of the P-Y-R model to the real data. Everything above the marker line at the end is frozen;
  results are appended below it, with the verdict under the frozen rules reported first and deviations recorded as
  deviations.*
- *Engine: Test Y's frozen `scripts/ty_common.py` (unchanged), patched in memory by `scripts/typr_common.py`;
  drivers `scripts/typr_controls.py` and `scripts/typr_run.py` (edited copies of Test Y's `ty_controls.py` and
  `ty_run.py`). Where this protocol says "as Test Y §x", the text of
  `RESULTS_2026-10-11_testY_declared_yukawa.md` §x (frozen, sha256 prefix 6201d92d…) applies unchanged.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Premises.**
  - **P (the construction's generalised parity).** Φ → Φ†, Σ → Σ†, Δ_R ↔ Δ_L. It is a symmetry iff every Dirac family
    matrix is Hermitian and F_L = F_R* (`notes/theta_bar_scoping_2026-11-11/SCOPING_REPORT.txt` §2.1, computed).
    P = LR parity is part of the construction's selected chain (SHORT, BIG Part I). **P is taken exact above m_R**:
    the reality conditions are imposed at the matching scale μ_m = m_R, where P is broken together with the
    left–right symmetry; below m_R the running is the SM's (Test Y §2.2).
  - **Real VEV ratios.** The benchmark's declared reality of its boundary couplings leaves the light-doublet
    components real (stored E_imag ≈ 1e-14; theta-bar scoping §1.2). One common phase is unphysical.
  - **P-Y (declared, not derived).** One family matrix per Spin(10) label of the three-family menu: Y₁₀ and Y₁₂₆
    symmetric, Y₁₂₀ antisymmetric (Test Y §0.1). This is the one new principle.
- **P-Y-R = P-Y + P + real VEV ratios.** Symmetric and Hermitian is real; antisymmetric and Hermitian is imaginary.
  So Y₁₀ and Y₁₂₆ are real symmetric, Y₁₂₀ is imaginary antisymmetric, every Dirac mass matrix is Hermitian, and the
  only CP source is Y₁₂₀.
- **Why this test.** Test Y fitted P-Y with complex Yukawas (33 parameters) and found PASS-BROAD: it predicts nothing.
  Its variant R (real VEV ratios, complex Yukawas) also fits exactly (χ² ≈ 0). The construction's own P removes the
  Yukawa phases that Test Y left free: 19 effective parameters against 18 observables.
- **The question.** Can P-Y-R fit the 18 flavour observables at the programme's scales? If so, does it predict
  δ_PMNS, the lightest neutrino mass (and Σm_ν), m_ββ and the ordering, and does it keep that power when the
  charged-fermion data are made wrong on purpose?

### 0.2 Rules

As Test Y §0.2, with these substitutions:
- the frozen record is the sha256 of the raw bytes of **this file** up to and including the marker text;
- the scripts are `typr_common.py`, `typr_controls.py`, `typr_run.py` (and Test Y's `ty_common.py`, unchanged);
  `typr_common.EXPECTED_SHA_PR` is set at the freeze; the scripts refuse a real run until it is set;
- outputs: `results/ty_pr_controls_runN*`, `results/ty_pr_run_runN*`; dry runs write to
  `notes/test_ypr_2026-11-29/dry/`;
- **blindness:** before the freeze no fit of P-Y-R to the real data is run, for any cell, variant or control.
  (Scoping Y-P0's sum-rule fit used a different model and is not a P-Y-R fit. The referee kept the rule.)
- the runtime pins of Test Y (Python 3.12.14, numpy 2.5.3, scipy 1.18.1 from `scripts/_deps`, single-threaded BLAS)
  apply.

### 0.3 Inputs

As Test Y §0.3: the M_Z inputs, CKM, NuFIT 6.0 (SK and noSK), floors, m_R, w, f_max, the BAU-S v_t band, the
cosmological bound on m_lightest. The pinned input records and their sha256 are Test Y's.

### 0.4 Pre-freeze changes (referee of 29 Nov)

- M1: the type-II sign s_II = ±1 is physical with real VEV ratios, so both branches are **primary cells** (§4.2);
  FAIL needs every cell POOR; the predicted sets are unions over all allowed cells. Variant SP removed.
- M2: power controls at the primary budget with two seed sets, in the best primary cell; a control counts as POOR
  only if both seed sets are POOR; PW-oct (inside NuFIT's 3σ range) replaced by a CKM control; charged-fermion data
  only, stated (§4.6).
- M3: literature statements restricted to what was read, with locators (§7).
- S1: the 14 flat coordinates are held at 0 in the starts and in the basin-hopping move (§3.2).
- S2: K-3 run at the full budget in a dry run before the freeze. At Test Y's budget it recovered 10 of 12 plants
  (both misses IO fitter-built: χ² 0.21 and 52.5). Two search changes followed, tested on those two plants only:
  a sign-flip move (9627 recovered at 800 starts) and doubled S1 starts (9623 recovered at 1600). The full K-3 was
  then repeated with both (freeze record).
- S3: the pre-freeze consistency check deposited (`notes/test_ypr_2026-11-29/precheck/`).
- S4: P exact above m_R stated (§0.1). S5: §6 wording on Test Y's V1 corrected. S6: K-PR randomises every flat
  coordinate; its seed stated (§5).
- Minor: one scale factor per G entry stated (§3.2); "does not in practice cross a sign" (§3.1); `typr_controls.py`'s
  sha256 recorded and checked (§8); K-2(d) runs on ModelPR (§5).

## 1. Model

### 1.1 P-Y-R

- **V2-PR (primary; the only form run).** Test Y's V2 mass matrices (§1.2) with:
  - **H real diagonal, signed.** Under P the basis freedom that keeps Y₁₀, Y₁₂₆ real and Y₁₂₀ imaginary is O(3)
    (times an overall {1, i}). Y₁₀ diagonalises to real entries of either sign; making them positive would need a
    rephasing that makes F and G complex. So relative signs of the Hᵢᵢ are physical; an overall sign of H, F and G
    together is not (checked numerically by the referee).
  - **F real symmetric** (6), **G = i × real antisymmetric** (3).
  - **r, s, t_u, t_e, t_D real** (Test Y's variant R). The sign of r is unobservable (Test Y §1.2; confirmed).
  - **The type-II sign s_II.** Under P, M_L ∝ F*; with F real this is Test Y's M_L = s_II (v_t/v₁₂₆) F. With real VEV
    ratios s_II = ±1 are physically different (flipping the sign of c_I is equivalent to flipping s_II), and nothing
    in the premises fixes it. **Both branches are primary** (§4.2). (s_II = −1 is the BAU-S sign, assuming BAU-S's
    m_D convention matches Test Y's M_D up to a real factor; not used for any decision.)
  - Everything else (seesaw formula, M_νc = w Y₁₂₆, the v₁₂₆ feasibility window and VEV sum rule, perturbativity) is
    Test Y §1.2–1.3. The window and the sum rule use |Hᵢᵢ|.
- **V1-PR is not run.** With Y₁₂₀ = 0 every mass matrix is real symmetric, so the CKM matrix is real and δ_CKM ∈ {0, π},
  about 23σ from its measured value: POOR analytically (confirmed by the referee).

### 1.2 Conventions

As Test Y §1.2. Hermiticity is convention-independent: M Hermitian ⟺ Mᵀ Hermitian, so it does not matter whether the
mass term is read as ψᵀMχ or χᵀMᵀψ.

### 1.3 Scales

As Test Y §1.3 (programme scales: w fixed; v₁₂₆ in its window; v_t in the BAU-S band) and its scale-free setting
(SF: c_I, |c_II| free).

### 1.4 Counting

- V2-PR: 19 effective real parameters: H 3 (signed), F 6, G 3, r 1, s 1, t_u, t_e, t_D 3, positions of v₁₂₆ and v_t 2,
  plus the discrete s_II. The engine keeps Test Y's 33 coordinates; the 14 masked ones (Im F 6, Re G 3, arg r, Im s,
  Im t_u, Im t_e, Im t_D) are flat and held at 0.
- 18 fitted observables (Test Y §2.3). One spare parameter: a parameter count alone does not imply predictive power
  (Scoping Y-P0 §3). Hence the profiles (§3.3) and the power controls (§4.6).

## 2. Data and running

As Test Y §2 (two-loop SM running to μ_m = m_R; the 18-entry data vector with Test Y's floors).

## 3. Fit

### 3.1 Parameterisation, bounds, local fit

As Test Y §3.1, except:
- **Hᵢᵢ coordinate:** Hᵢᵢ = sign(x)·10⁻¹⁰·(e^|x| − 1) GeV, x ∈ [−X_H, X_H], X_H = ln(1 + 10¹²), so |Hᵢᵢ| ≤ 100 GeV.
  It is continuous through 0 and logarithmic where the physics lies. A Gaussian basin-hopping step does not in
  practice cross a sign; sign patterns are sampled by the starts and by the sign-flip move (§3.2).
- The masked coordinates are set to 0 inside the model (flat directions; zero Jacobian columns).

### 3.2 Global search

As Test Y §3.2 (S1/S2/S3, the job result, seed sets A/B/C, worker rules), except:
- **Budgets:** Test Y's with twice the S1 starts: N_s = 1600 for the primary cells, SF, the power controls and K-3;
  N_s = 800 for the other variants. Everything else in the budgets is Test Y's.
- **Random starts:** Test Y's random start with each Hᵢᵢ given a uniform random sign, and the flat coordinates set to 0.
- **Informed starts (P-Y-R):** Hermitian M_d = W diag(±m_d, ±m_s, ±m_b) W† and M_e = W′ diag(±m_e, ±m_μ, ±m_τ) W′†
  with the data's masses at μ_m, random signs, W Haar and W′ = W Q (Q Haar with probability 1/4, otherwise near one
  with a log-uniform angle scale in [10^-2.5, 10^0.3]). The real parts give H + F = Re M_d and H − 3F = Re M_e;
  H₀ = (3 Re M_d + Re M_e)/4 is O(3)-diagonalised to signed H, F = Oᵀ F₀ O. G = i Oᵀ (Im M_d) O with each of its three
  independent entries multiplied by its own factor u uniform in [0, 1]. s and the t's are real with log-uniform
  magnitude in [10⁻², 10²] and random sign; |r| from m_t; z ~ N(0, 2); flat coordinates 0.
- **Basin-hopping move:** Test Y's, with the flat coordinates reset to 0 after the step, so physically identical fits
  are identical in parameter space for the de-duplication rule; and, with probability 1/4 per move, a **sign flip** of
  one Hᵢᵢ chosen uniformly (magnitude kept), since a Gaussian step does not in practice cross Hᵢᵢ = 0.
- **Seeds (A, B, C):** NO/s_II = −1: 8101, 8201, 8301; IO/s_II = −1: 8102, 8202, 8302; NO/s_II = +1: 8111, 8211, 8311;
  IO/s_II = +1: 8112, 8212, 8312. SF: NO 8401, 8402; IO 8501, 8502. Variants and power controls: §4.4, §4.6.

### 3.3 Profiles

As Test Y §3.3 (δ_PMNS on 36 points; log₁₀ m_lightest and log₁₀ m_ββ on 15 points each; on-target tolerances; starts;
two sweeps; allowed sets at χ² + offset ≤ χ²_ref + 4; verification of candidate SHARP sets; Σm_ν from the allowed
m_lightest values), run per primary cell (§4.2) instead of per ordering.

## 4. Decision rules

### 4.1 Fit labels

As Test Y §4.1 (GOOD χ² ≤ 4; ACCEPTABLE χ² ≤ 9; POOR otherwise).

### 4.2 Verdict (primary: V2-PR, programme scales, primary floors, NuFIT with SK)

As Test Y §4.2, with Test Y's orderings replaced by four **primary cells**: (NO, s_II = −1), (IO, −1), (NO, +1),
(IO, +1). Each cell runs seed sets A and B (and C under Test Y's rule) at the primary budget; its label is that of its
lowest-χ² seed set.
- **FAIL:** every cell POOR (SEARCH-UNSTABLE if a cell that needed seed set C is unresolved; SEARCH-LIMITED if K-3
  failed).
- **Offsets:** each cell carries its ordering's NuFIT offset (SK: NO 0, IO 6.1). χ²_ref is the lowest
  χ²_min + offset over the passing cells (χ²_min includes lower admissible on-target profile points).
- **Allowed cells:** passing cells with χ²_min + offset ≤ χ²_ref + 4. The qualifier names the orderings
  (NO-ONLY / IO-ONLY / BOTH) and the s_II branches of the allowed cells.
- **Predicted sets:** unions over all allowed cells of their (verified) allowed sets. A prediction must therefore hold
  in every allowed branch and ordering.
- **PASS-SHARP / PASS-BROAD / FAIL-EXTERNAL:** Test Y's criteria (a)–(c) and external reading, applied to the union
  sets (the oscillation-only set O is the union over the allowed cells).

### 4.3 No V1

V1-PR is not run (§1.1).

### 4.4 Variants (reported; they cannot change the verdict)

V2-PR, variant budget, one seed set, in the s_II branch of the best primary cell (s_II = −1 if no cell passes).

| id | change | orderings (seed) |
|---|---|---|
| N-noSK | NuFIT without SK | NO (8601), IO (8602) |
| F1 | tight floors | NO (8603), IO (8604) |
| TI | type I only | NO (8605), IO (8606) |
| TW | v_t ∈ [10⁻¹³, 10⁻⁸] GeV | NO (8607) |
| SW | window without the 10/120 terms, v_max × 3 | NO (8608) |
| MS3, MSd3 | relations at 3 m_R and m_R/3 | NO (8611, 8612) |
| L1 | one-loop Yukawa running | NO (8613) |
| SF | scale-free (primary budget, two seed sets; best cell's branch) | NO (8401, 8402), IO (8501, 8502) |

### 4.5 Reading the variants (stated in advance)

As Test Y §4.5, plus: **TI vs primary** bears on Babu–Fong–Saad's statement that type II is not viable in their
CP-based model (§7). The comparison of the two s_II branches is part of the primary record (§4.2).

### 4.6 Power controls (reported; they set a qualifier)

Run only if some cell passes, in the best primary cell (its ordering and s_II), at the **primary budget** with two
seed sets (A, B). Each changes the **charged-fermion data** (masses or CKM); none touches a neutrino input.

| id | change to the data vector (σ scaled with the value) | seeds (A, B) |
|---|---|---|
| PW-ms05 | m_s × 0.5 | 8701, 8711 |
| PW-ms2 | m_s × 2 | 8702, 8712 |
| PW-mmu15 | m_μ × 1.5 | 8703, 8713 |
| PW-me2 | m_e × 2 | 8704, 8714 |
| PW-s13x2 | sin θ₁₃(CKM) × 2 | 8705, 8715 |

- A control counts as **POOR only if both seed sets are POOR** (a search failure in one seed set cannot remove the
  qualifier). Otherwise its label is that of its better seed set.
- **LOW-POWER:** if all five controls are non-POOR, the verdict carries the qualifier [LOW-POWER]: the model fits
  wrong charged-fermion data as readily as right data, so its χ² pass carries no information. A PASS-SHARP
  [LOW-POWER] is reported as such; its predicted sets are then read as properties of the model, not as evidence for it.
- The power controls cannot remove or upgrade the verdict otherwise. Each control's label and χ² are reported.

## 5. Controls (`typr_controls.py`; K-0 to K-2 and K-PR must pass before the run counts)

- **K-0, K-1, K-2:** as Test Y §5 (prefix, runtime, input pins; SM running against Huang–Zhou; extraction and
  conventions). K-2(d), which builds model points, now runs on ModelPR, so it is not byte-identical to Test Y's K-2.
- **K-PR (new, required; seed 97):** at 400 random points with signed H: M_u, M_d, M_e, M_D Hermitian (relative
  anti-Hermitian part < 10⁻¹²); Im F = 0 and Re G = 0 exactly; every flat coordinate (Im F, Re G, arg r, Im s, Im t)
  flat (changing them changes no mass matrix and no light-neutrino matrix).
- **K-3 (search reach, as Test Y):** 12 V2-PR plants recovered by the frozen global search (primary budget, N_s = 1600) with
  χ² < 0.1: informed (NO 9601, 9603; IO 9605), random (NO 9602, 9604), fitter-built (NO 9621, 9622, 9626; IO 9623,
  9627; NO with type-II 9624; NO scale-free 9625). Test Y's 'hier' construction writes its log-H coordinate and is not
  used. K-3 PASS needs all constructed cases recovered and at least 10 constructed. If K-3 fails, a FAIL reads
  SEARCH-LIMITED (Test Y §4.2).
- **Pre-freeze consistency check** (`notes/test_ypr_2026-11-29/precheck/precheck_modelpr.py` and its output): with
  every Hᵢᵢ positive and the masked coordinates zero, ModelPR reproduces Test Y's Model(real_vev=True) to 5 × 10⁻¹⁶
  (relative) on 50 random points; K-PR passes; all 8 H sign patterns are sampled. The referee reproduced the first
  (1.4 × 10⁻¹⁶) and rebuilt every mass matrix, the window and the light-neutrino matrix independently (≤ 1.7 × 10⁻¹⁴).
- **Pre-freeze K-3 at full budget (dry run, synthetic plants):** see the freeze record.

## 6. Stated priors (before running)

- FAIL (every cell POOR): 0.40. Test Y's V1 (21 real parameters, complex Yukawas) was SEARCH-UNSTABLE with all seed
  sets POOR, on θ₂₃ in NO; V2-PR keeps the 120 but has fewer parameters than V1.
- PASS-BROAD: 0.30.
- PASS-SHARP: 0.30, of which about half [LOW-POWER].
- If it passes: NO-ONLY more likely than BOTH (NuFIT's own Δχ²). A synthetic dry run already fitted one NO target at
  two δ values far apart (145° and 14°), a hint that δ may come out broad.

## 7. What the test can and cannot conclude; literature

- **It tests the declared principle P-Y together with P**, which any left–right-symmetric Pati–Salam model with P can
  adopt. What the construction adds is that P is generalised parity (Hermitian Yukawas, not the C-type symmetric
  ones), that P itself is selected, and the programme's scales (w, m_R, the v_t band).
- **R5 reading.** P-Y-R still has 19 fitted numbers for 18 observables; the count goes down only in the sense of R5's
  second clause: a PASS-SHARP without [LOW-POWER] is a prediction generic Pati–Salam does not make. A FAIL (every
  cell, both s_II branches, POOR) closes this parity route to a predictive P-Y at the programme's scales.
- **Literature.** Read at source on 29 Nov by delegated readers (arXiv/ar5iv HTML; locators are the papers' own);
  numbers not re-derived here.
  - Dutta, Mimura, Mohapatra, hep-ph/0406262 (SUSY SO(10), 10 + 126bar + 120). A Z₂ "parity" (Eqs. 22–23) makes
    h, f real symmetric and h′ imaginary antisymmetric (text after Eq. 23), with Hermitian mass matrices (Eqs. 26–29):
    the reality structure of P-Y-R. With the 120 heavy (r₁ = r₃ = r₄, §4; 15 parameters) and type-II dominance it
    predicted |U_e3| ≥ 0.1 (§5, Fig. 6; abstract: θ₁₃ in 0.1–0.26), consistent with the later value ≈ 0.15, and a
    near-maximal Dirac phase at the central solar angle (abstract). P-Y-R is non-SUSY, assumes neither extra
    condition, and keeps type I + II at the programme's scales.
  - Babu, Fong, Saad, arXiv:2508.14969 (non-SUSY SO(10); real 10, real 120, complex 126; §2.1). CP is imposed, so the
    Yukawas are real (Eq. 9), and broken spontaneously through one complex coefficient μ = iμ̂ of a CP-odd 54
    (Eqs. 29–32); in the Yukawa fit this appears as four VEV phases α, β, γ, ρ (Eqs. 41–42), counted among its 19 fit
    parameters (§3.1). Type I only; type II "not viable" (§3.1–3.2); intermediate scale ≈ 10¹⁴ GeV (§2.2).
    Benchmark χ² = 1.57 (Table I); normal ordering only; δ_PMNS ∈ (−38°, +31°) at 2σ and θ₂₃ in the first octant
    (abstract); m_lightest 0.07–0.13 meV, Σm_ν 58.5–59.7 meV, m_ββ 1.2–2.3 meV (Table II). Its Yukawas are real by
    CP, not Hermitian by P: a different reality structure. It shows that a 19-parameter SO(10) flavour sector at
    these scales can be sharply predictive. If Y-PR passes sharp, its sets are compared with these (reported).

## 8. Implementation

- `typr_common.py` patches the ty_common module object (protocol, hash, dry-run folder, Model → ModelPR, start
  generators, basin-hopping move, startup records the sha256 of all three typr scripts) and defines K-PR.
  `ty_common.py` is not edited. ModelPR's cfg carries `pr=True`, so a worker process that rebuilt Test Y's base Model
  from cfg would fail loudly (the referee confirmed that workers build ModelPR and that serial and worker fits agree).
- `typr_controls.py`, `typr_run.py`: Test Y's drivers with the changes of §3.2, §4.2–4.6 and §5; output names
  `ty_pr_*`. `typr_run.py` refuses a controls record written under another prefix, `ty_common.py`,
  `typr_common.py` or `typr_controls.py`.
- Dry-run switches as Test Y (TY_DRY=1 requires TY_DEV_SYN=1; TY_DEV_FAST=1 shrinks budgets; in `typr_controls.py`
  TY_DEV_FAST also reduces K-3 to three cases). Dry runs touch no real data.

(Results follow below; nothing above this line was edited after the run.)


## Freeze record (appended 29 November 2026, at freezing)

- frozen_prefix_sha256 = `51485eb6bd94bf8442c5c21f1f7be02db5259f9b165329644919126ad068a3a7` (raw bytes up to and including the marker text; LF; set as typr_common.EXPECTED_SHA_PR).
- `scripts/ty_common.py` sha256 = `15384072323c5c191047916f08be51f1a3ae8eb245a048e10aabf25faf96bf31`
- `scripts/typr_common.py` sha256 = `f336303a8231103948af65d40ef9ae13168551a4a66804e49c5cd2591c89fa22`
- `scripts/typr_controls.py` sha256 = `75e1db67a11dfdf83732f80619e98b9df58c7b67b444d4fbbbe3763290e44857`
- `scripts/typr_run.py` sha256 = `a146f945c1c00fe833251708f6dc3abaeb89f5743a9862a5a5b7dd758994447c`
- Pre-freeze dry runs (synthetic data only; `notes/test_ypr_2026-11-29/dry/`): end-to-end plumbing at fast budgets
  (run 3, all stages including the four cells, profiles, verification, variants, power controls and verdict);
  K-3 at the full budget: run 4 (Test Y's 800 starts, no sign flip) 10 of 12; run 5 (1600 starts, sign-flip move,
  as frozen) **12 of 12, K-0/K-1/K-2/K-PR PASS**.
- Blindness held: no P-Y-R fit to the real data before this record.


## Results: controls (run 1, 29 November 2026)

`results/ty_pr_controls_run1_output.txt`, `.json` (started 14:56). frozen_prefix_check PASS; runtime pins PASS;
K-0, K-1, K-2, K-PR PASS; **K-3 PASS, 12 of 12** recovered at the frozen budget (the same 12 plants and χ² as the
pre-freeze dry run 5).

## Results: Test Y-PR (run 1, 29 November 2026)

`results/ty_pr_run_run1_output.txt`, `.json`, `_checkpoint.jsonl` (16:06–19:48, 3.7 h; 0 pool restarts, 0 failed
tasks).

### Verdict under the frozen rules: PASS-BROAD (NO-ONLY; s_II both) [LOW-POWER]

- **Primary cells** (best of seed sets A, B; all resolved, no seed set C needed):

  | cell | label | χ² | seed sets |
  |---|---|---|---|
  | NO, s_II = −1 | GOOD | 7e-25 | A 6e-24, B 7e-25 |
  | IO, s_II = −1 | GOOD | 0.0098 | A 107 (POOR), B 0.0098 |
  | NO, s_II = +1 | GOOD | 2e-25 | A 2e-25, B 2e-24 |
  | IO, s_II = +1 | GOOD | 5e-22 | A 0.11, B 5e-22 |

  All four cells fit exactly. With NuFIT's offset (IO +6.1) the allowed cells are the two NO cells (χ²_ref ≈ 0;
  IO at 6.1 > 4): **NO-ONLY comes from NuFIT's own Δχ², not from the model.**
- **Predicted sets** (union over the allowed cells; profiles in the output, lines 152–159):
  - δ_PMNS: all 36 grid values (0°–350°). Criterion (a) not met.
  - log₁₀ m_lightest/eV: {−3.25 … −1.75} (0.56–18 meV), span 1.5 decades. Criterion (b) not met.
  - log₁₀ m_ββ/eV: {−4.0 … −2.0}, 9 values against 10 in the oscillation-only set O. Criterion (c) not met.
  - Σm_ν from the allowed m_lightest: 59–91 meV. External reading: no exclusion (all m_lightest below the
    cosmological bound; 2/3 of δ values inside NuFIT's 3σ range).
- **Power controls (§4.6), best cell NO/s_II = +1, primary budget, two seed sets each: all five fit exactly**
  (PW-ms05, PW-ms2, PW-mmu15, PW-me2, PW-s13x2; χ² 1e-25 – 6e-24 in all ten jobs). Hence **[LOW-POWER]**: the model
  fits charged-fermion data that are wrong by factors of 1.5–2 as exactly as the true data.

### Variants (reported; s_II = +1, the best cell's branch)

All GOOD: N-noSK (NO 7e-25, IO 0.060), F1 (NO 6e-25, IO 0.59), TI (NO 4e-24, IO 0.80), TW 2e-24, SW 4e-24, MS3 9e-24,
MSd3 1e-24, L1 7e-25; SF NO (A 4e-25, B 2e-24), SF IO (A 47.7 POOR, B 3e-22). S2-CAPPED (reported): N-noSK-IO,
F1-IO, TI-IO. Reading (§4.5): nothing differs from the primary. In particular TI (type I only) fits as exactly as
type I + II, so P-Y-R does not reproduce Babu–Fong–Saad's "type II not viable".

### Reading

- **P-Y-R is not predictive at the programme's scales.** Removing Test Y's Yukawa phases with the construction's
  own parity takes the count from 33 to 19 effective parameters, but the 19 still fit every cell exactly and fit
  wrong charged-fermion data exactly. The reality conditions removed phases; the magnitudes do the fitting.
- **R5: no change.** The parity route to a predictive P-Y closes (every cell, both s_II branches, passes without
  power; no set is sharp).
- **Remark (not part of the verdict).** In the cell NO/s_II = −1 alone the allowed m_lightest set is
  {−2.5, −2.25, −2.0} (3.2–10 meV; Σm_ν 63–74 meV), half a decade. The premises do not fix s_II, the union over
  branches is what the frozen rule reads, and the model has no power, so this supports nothing.
- The comparison with Babu–Fong–Saad's sharp sets (§7) does not arise (no PASS-SHARP).

### Results referee (29 Nov) and dispositions

`notes/test_ypr_2026-11-29/referee_results.txt`: **SOUND WITH CORRECTIONS**. Integrity checks pass (prefix and
script hashes; controls record accepted); the verdict re-derives from the run JSON; six job results (two primary,
one IO, three power controls) reproduce from their stored x, are admissible and genuinely P-Y-R (Hermitian, F real,
G imaginary, mixed-sign H); each power control changed exactly one data entry (its fits give χ² 33–1819 against
the true data). Dispositions (`notes/test_ypr_2026-11-29/DISPOSITIONS_results.txt`), all accepted:
- **M1 (deviation from §3.2, disclosed).** The flat coordinates are reset to 0 in the starts and in each move, but
  the local least-squares fit then drives them towards their bounds (635 of 660 stored top points have them
  nonzero; median 20.7). χ² is unaffected; the cost is weaker de-duplication and so less diverse search pools. That
  can only narrow the allowed sets (bias towards SHARP), so the BROAD verdict is conservative against it.
- **S1 (profile anomalies).** NO/s_II = +1 m_lightest has an interior gap (−2.25: 0.00, −2.0: 6.98, −1.75: 0.56), a
  convergence failure masked in the union by the other cell; a smaller dip in m_ββ at −3.25; the NO/−1 δ profile is
  rough; the lower edge of the m_lightest union is fragile (4.38 at −3.5, just outside the cut). All of these can
  only make the true sets broader.
- **S2 (the Remark).** The NO/s_II = −1 half-decade m_lightest set comes from the same under-converged profiles (its
  neighbours sit at 5.35 and 4.90, near the cut of 4); it should not be read as a feature, nor should the apparent
  lower edge near 0.5 meV.
- **S3.** With 19 parameters for 18 observables, exact fits were the generic expectation unless the reality
  conditions blocked them; the informative finding is that they do not, and that wrong data fit as well.
- **S4 (scope).** The closure rests on PASS-BROAD with [LOW-POWER] under §4.6 ("the χ² pass carries no
  information"), not on a FAIL. It covers V2-PR (10 + 126bar + 120, type I + II, real VEV ratios) at the programme's
  scales; it does not cover reductions with extra assumptions (e.g. Dutta–Mimura–Mohapatra's heavy 120 with type-II
  dominance); power was tested on charged-fermion data only.
- **S5 (priors).** Stated: FAIL 0.40, PASS-BROAD 0.30, PASS-SHARP 0.30 (about half LOW-POWER). Outcome: PASS-BROAD
  [LOW-POWER], within the 0.30 band; the LOW-POWER part was foreshadowed by the dry run (§6).
- Minor: the profile locator is output lines 151–159; the m_ββ set also touches the grid floor (−4.0), a second reason
  criterion (c) fails.
