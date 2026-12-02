# NG-V5†: can energetics select the W_B sector once the condensate's tree-level energy is included? (scoping, 15 October 2026)

*Written at the request of the session that ran the door-H22† scoping. This is that note's follow-up 1 (DN §6), and the
energetic part NG-V5† of the dynamics blueprint.*

*This is an exploratory scoping.*
- *The decision rule was written to `working/PLAN.txt` before any sector energy at the carriers' parameters was
  computed (not hashed). Computations added after the first results are labelled post hoc.*
- *One independent referee read the note and the record and recomputed the main numbers in its own code
  (`working/referee.txt`: 1 MUST-FIX, 5 SHOULD-FIX, 8 MINOR). Every finding was checked here before it was applied. This
  version applies them (§5).*
- *No test is frozen, because the scoping shows no window (PLAN §3).*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or an existing note, and nothing is committed.*
- *The wording stays at the record's level: the statements concern the declared setting and its content, not nature.*

Labels:
- **[R]** the record, cited by file and section;
- **[I]** an inference made here;
- **[C]** computed here, in `working/`;
- **[C, referee]** computed by the referee in its own scripts, outside the repo;
- **[L]** literature, from memory.

Aliases (paths from `spectral_route_2026-09/`):
- **DN** = `notes/door_h22_sector_selection_2026-10/NOTE.md`;
- **BP** = `notes/dynamics_blueprint_2026-10/NOTE.md`;
- **TS** = `RESULTS_2026-09-30_testS_superselected_D5.md`;
- **TSN** = `RESULTS_2026-10-13_testS-nu_link_consistent_W_B.md`, with its record `results/tsn_run_run1.json`;
- **TST** = `RESULTS_2026-10-14_testS-nu-T_tail_rule.md`, with its record `results/tst_run_run1.json`;
- **PHH** = `RESULTS_2026-09-27_physical_hierarchy_hessian.md`;
- **TOP** = `notes/topology_2026-09-25/TOPOLOGY_AND_BEYOND.md`;
- **232** = the monolith's `scripts/232_hosotani_r_derivation_quotient_selection.py` (repo root).

## 0. In brief

1. **Verdict: NO WINDOW** [C]. Tree level plus one loop never makes B-I-I the global minimum of the 16 sectors at the
   carriers.
   - **The carriers** are the record's spectra that hold D5 in the W_B sector:
     - Test S-nu's 42 L1-consistent strict entries with σ ≥ σ_hi (σ = 2.14–87.3);
     - Test S-nu-T's 20 at z_tail = 2 (σ = 2.38–35.1, decisive there) and 4 at z_tail = 1 (σ = 4.74–15.1). These
       are the carriers under the record's current tail rule: TSN's own carriers do not stay strict under it (TSN
       addendum of 15 Oct).
   - **The variants**:
     - both orientations: the standard bosonic sign, and its flip, kept as TOP §4 keeps it (a bookkeeping device,
       not a content);
     - the X_L portal κ_L ∈ {1, 2}, with 0 as a limit; 4, 8 and 16 recorded;
     - the cone tip T1 or T2;
     - the bidoublet absent, massless, or with a stand-in mass;
     - the X_L mass scaling with the vev, or fixed.
   - **Primary content** (T1, portal, κ_L ≤ 2, bidoublet off or massless): **0 of 504** cases at TSN's carriers, and
     **0 of 240** at TST's z_tail = 2 carriers. The smallest margins are **+3.69 |V₁|** and **+3.91 |V₁|**.
   - **Every variant run**: 0 of 4788 (TSN), 0 of 2280 and 0 of 456 (TST), and 0 of 6612 over every TSN entry with
     σ > 1.
   - **The minimum:**
     - for κ_L ≤ 2 it is always A-I-I in the standard orientation and C-ω-ω in the flipped one;
     - with heavier X_L (κ_L 4–16) it can also be D-I-I or D-ω-I, or a B-class sector with ω SU(2) holonomies
       (B-ω-I in 21 cases, B-ω-ω in 13). Even there B-I-I stays above, by at least +0.35 |V₁|.
   - **B-I-I's rank** is 4th–10th (standard) and 5th–16th (flipped), and 5th–10th and 11th–14th for κ_L ≤ 2.
   - **NG-V5† therefore reads COMPUTED**, with the condensate, at the carriers.
2. **The closure in two lines** [C + I; referee F3]. It does not depend on the tree potential (at the computed one-loop
   spectra).
   - **Flipped orientation.** B-ω-I lies below B-I-I exactly, for every σ, ρ, κ_L, X_L rule, tip content and tree
     potential.
     - It has B-I-I's arena, vacuum, X_R, SU(4) and SU(2)_R spectra and X_L mass (X_R is an SU(2)_L singlet).
     - It twists two more massless SU(2)_L gauge components, all of the bidoublet if present, and one complex
       X_L component fewer.
     - So E(B-ω-I) − E(B-I-I) = s_or (2σ/3)² [2Δ_V(0) − 2Δ_S(a_L) (+ 8Δ_S(a_Φ))] M_eff⁴, with the Δ's in units of
       R⁻⁴ and a = m²R².
     - Since Δ_V(0) = 0.0248 > Δ_S(0) = 0.0130 ≥ Δ_S(a) > 0 for a ≥ 0, this is negative whenever s_or = −1.
     - Computed: at least +0.112 |V₁| between them in every flipped case.
   - **Standard orientation.** A-I-I's arena contains D5 (DN R2), so for any gauge-invariant tree potential its minimum
     is at least as deep as B-I-I's. Its one loop is lower too: loop(B-I-I) − loop(A-I-I) ≥ +1.35 |V₁| in every
     standard case run.
3. **V₂/V₁ = 4 exactly** [I + C, reproduced by the referee].
   - The Majorana block H = composite(X) ⊗ G_fam has singular values s_i s_j g_f.
   - So V = 2c₄b(Σs⁴)² − 2c₂a(Σs²)². The spread vacuum has four equal singular values of H, each at the one-value
     optimum.
   - V₁ = −2c₄ΣM⁴ = −ΣM⁴/(8g_R²) under the link L1, that is −ρ/g_R² M_eff⁴ with ρ = ΣM²/(8M_eff²).
   - **This closes DN §3.4's windows at the level where it found them.** At V₂/V₁ = 4 the tree level obeys R1:
     E_tree(B-I-I) = ¼E_tree(A-I-I) + ¾E_tree(D-I-I).
     - So for any content in SU(4) representations 1, 4, 4̄ and 15, with any coefficients of either statistics,
       tree level plus any flat one-loop functional puts B-I-I on the segment from A-I-I to D-I-I.
     - It can then at most tie, never be the strict minimum [C, `nge_lp_check.py`; referee F1]. DN's windows existed
       only for V₂/V₁ ≠ 4 (free, 1.5, 2).
4. **The per-weight one-loop coefficients on L(3,1)** [C, reproduced by the referee by two other methods]. These are
   new: the record had none for scalars, and 232's lens kernels belong to a different functional (§1.3).
   - The 4D vacuum energy of a KK tower is E = −ζ′(−2)/(64π²R⁴).
   - For massless towers, twisted minus untwisted:
     - scalar, per real component: **Δ_S = +0.012995 R⁻⁴**;
     - gauge field, per Lie-algebra component: **Δ_V = +0.024827 R⁻⁴**.
   - Both are positive: twisting raises a boson tower's energy (standard sign).
5. **The one loop dominates at the carriers** [C].
   - The flat twisting cost of B-I-I relative to A-I-I is 2.0 |V₁| at σ_hi, 12 |V₁| at σ = 5, 194 |V₁| at σ = 20 and
     3692 |V₁| at σ = 87.3 (ρ = 1/8). It grows as σ², as DN's referee anticipated.
   - The tree-level gap is 3 |V₁|.
6. **What a window would need** [I + C; corrected after referee F1]. Pieces that break R1 and are comparable with
   ¾|E(D-I-I) − E(A-I-I)|, and that also beat the other thirteen sectors, including B-ω-I in the flipped orientation:
   - bulk fields in the 6 or the 10 of SU(4), where W_B is the maximal twist (DN block T), with the sign that makes
     twisting lower the energy. The LP finds windows at V₂/V₁ = 4 with a (6,1,1) or a (10,1,3);
   - a tree potential outside the spectral form, with V₂/V₁ ≠ 4;
   - vev-dependent one-loop terms of that size. None was found at the carriers;
   - a different content at the cone tip. T2 breaks R1 but gives no window.
   Bulk fermions in R1-obeying representations, for example bulk 16s, do not open one (§3).
7. **Robustness** [C, post hoc].
   - **No positive tree depth gives a window**, in any case run. Any spectral sum over H's singular values is
     proportional to rank² at these vacua and only moves the depth: a re-tuned c₂, the brane families'
     Coleman–Weinberg terms, a₆-type terms.
   - **First-order control.** At 30 of TSN's 42 carriers (κ_L = 1) the vev-dependent one-loop terms exceed |V₁|, so
     first order does not control them. There the verdict rests on four things:
     - the exactly computed flat twisting cost;
     - the pairwise dominances of item 2;
     - a resummed radial model (U1): no window, smallest margin +3.25 |V₁|;
     - ±100 % and ±200 % error brackets (U2): no window, +3.13 |V₁|.
   - **The one version that flips**, U3 as first run, stripped every competitor of its condensate, the B-class
     sectors included. That violates the setting's structure (B-ω-I's arena is B-I-I's). Done consistently (U3c) it
     gives no flip.
8. **Recorded observations** [C].
   - **At the carriers, B-class minima occur only with heavy X_L.** In the flipped orientation with κ_L ≥ 4, the
     minimum can be B-ω-I or B-ω-ω, the class of W_B with ω holonomies that break SU(2)_L.
   - **Off the carriers they also occur with κ_L ≤ 2:**
     - the scan at ρ = 3/8, κ_L = 2, σ ≤ 1.5;
     - recorded entries with 1 < σ < σ_hi, for example σ = 1.06 with the massive-bidoublet stand-in, where B-ω-ω is
       0.05 |V₁| below B-I-I.
   - B-I-I is never the minimum there either.
   - **The condensate's depth is loop-dominated at large σ.**
     - For σ ≳ 3.5 the vev-dependent KK loop terms exceed |V₁|. That is a sector-dependent shift growing as σ, so the
       cancellation that c₂'s declared tuning (TS §1.5) must supply in the W_B sector grows with σ.
     - This concerns the depth, not Test S's σ criterion [I]. One-loop corrections to the twisted masses are of order
       g²N/(16π²) times the KK gap, a few per cent, consistent with TSN's 3–10 % [R]. The depth is σ-independent at
       tree level, while the KK-induced terms grow with σ.
9. **For the blueprint** (not edited here).
   - The NG-V5† entry (BP §1.4) would read: "Under H22†, the energies computed never select W_B:
     - Hosotani on a circle;
     - the exact equivariant Casimirs on S³/T* and L(3,1) at X = 0;
     - (15 Oct, `notes/ng_v5_sector_energetics_2026-10-15/`) tree level plus one loop over the 16 sectors at Test
       S-nu's and Test S-nu-T's carriers, condensate included. In the standard orientation the minimum is A-I-I. In
       the flipped one it is C-ω-ω, or with a heavy X_L a D-type or B-ω sector. Never B-I-I: B-ω-I lies below it
       exactly in the flipped orientation, and A-I-I's arena contains D5.
     COMPUTED for those settings; PATTERN beyond them."
   - The blueprint should not point to bulk fermions as the way past it (item 6).
   - DN §0 item 3, §3.4 and §6 ("UNTESTED") would point here.
   - H22† stays as DN left it: MODEL-BUILDING, the sector held only as a declared initial condition.

## 1. Setting and method

### 1.1 Setting and content [R + I]

- **The setting** is Test S's declared one (TS §0.3).
  - M⁴ × L(3,1), round, radius R.
  - Bulk: elementary Pati–Salam gauge fields, the cone carrier X_R, and X_L as its P image.
  - Families sit on a brane and couple to "the untwisted bidoublet zero mode", so the (1,2,2) is a bulk field.
  - The bulk density is c₄[Tr(D_M D_F)² + Tr D_F⁴] − c₂Tr D_F², so the same G is the 4D and the internal kinetic
    metric.
- **The sectors** are DN's 16: A, B (merged with B⁻¹), C, D, each with I or ω in each SU(2).
  - Exponents of ω on the 4: A (0,0,0,0), B (1,1,1,0), C (0,0,1,2), D (1,1,2,2).
  - The characters follow the model's convention, X → D₄XD_Rᵀ (tss_common `gauge_vectors`).
  - The X_R zero-mode counts and the arena ranks reproduce DN block P and §3.4 exactly (control C1(a)).
- **Fields and their one-loop content.**
  - 21 gauge generators.
  - X_R, 16 real: at a condensed vacuum its fluctuations are the generalized eigenvectors of (Hess V, G).
  - X_L, 16 real: free, with the declared portal mass m_L² = κ_L w_d²/2 > 0 (TS §0.3; Test BAU-L §1.3),
    w_d = 2M_WR/g_R.
    - The record bounds κ_L only from below (Test BAU-L), so κ_L ∈ {1, 2} is primary, κ_L = 0 is run as a limit, and
      κ_L ∈ {4, 8, 16} is recorded.
    - Primary ('portal'): the mass scales with |X_R|² (the spread vacuum has twice D5's), and vanishes in rank-zero
      sectors. Recorded ('fixed'): one mass in every condensed sector.
  - The bidoublet (1,2,2), 8 real, is co-primary (referee F6): absent, or massless.
    - In the spectral potential it gets condensate-dependent masses through 8c₄ tr(K·HH†) (PHH §0.2–0.3). Those are
      not computed (§4).
    - A portal-like stand-in, m_Φ² = k · rank · 2ρ/g_R² with k ∈ {0.5, 1, 4}, is recorded.
  - Brane families have no towers. Their Majorana masses are H's singular values (with G_fam's), so their
    Coleman–Weinberg energy is a sum over them. It is proportional to rank² at these vacua and falls under the
    free-depth check (§2.4).
- **The cone tip** (rank-zero sectors, X_R = 0, where G vanishes).
  - Primary T1 is Test S's bookkeeping: X_R a free massless complex scalar (TS §1.4).
  - Recorded T2: no X_R quanta. It changes the number of propagating fields between sectors and breaks R1 by itself.

### 1.2 Tree level [I + C]

- **The potential.** With F = 0 the Majorana block gives HH† = (XX†) ⊗ (XᵀX̄) (PHH §0.3(a)). The singular values of
  H are s_i s_j, and with families s_i s_j g_f.
  - So Tr D² = 2a(Σs²)² and Tr D⁴ = 2b(Σs⁴)², with a = Σg_f² and b = Σg_f⁴.
  - At fixed Σs², V is smallest at equal s, so the arena minimum depends only on the arena's maximal rank r(s).
  - That gives V(s) = −r(s)² |V₁|, with r = 2, 1, 0.
- **Checks** [C, C1(b)–(c); referee, full minimisation with four family hierarchies].
  - V₂/V₁ = 4.000000000000.
  - V₁ = −c₂²a²/(2c₄b).
- **Physical units.** With 2c₄ = 1/(8g_R²) (the link L1, TS §1.3(a)):
  - V₁ = −2c₄ΣM⁴ = −ΣM⁴/(8g_R²) = −(ρ/g_R²)M_eff⁴, with ρ = ΣM²/(8M_eff²) ∈ [1/8, 3/8];
  - at the carriers |V₁| = 0.42–0.48 M_eff⁴.
- **The vacua** [C, C1(d)–(f)].
  - **The B sectors (rank one):** a single point up to the sector's group. At D5 the X block is {−2:6, 0:9, 4:1}
    (units M_eff²), as PHH and TS record.
    - The six shape modes are twisted in all four B sectors.
    - Lifted by the twisted gap, they make D5 stable for σ > 1.
  - **The rank-two sectors:** the spread point, with X block {0:12, 4:4}. Every degenerate point sampled gives the
    same one-loop energy, so each is one orbit (the referee sampled 41 points per sector).
  - All vacua are stationary to 4 × 10⁻¹³, with no moduli.
  - Hess, G and the gauge mass matrix decouple between characters.
- **The gauge masses** are M_a² = ρ(g_a g_b/g_R²) G(T_aX₀, T_bX₀) M_eff².
  - At D5: W_R^± = ρ, the leptoquarks ρ(g₄/g_R)² (TS P2(a)), Z′ = ρ(3(g₄/g_R)² + 2) = 0.656 at ρ = 1/8 and
    g₄/g_R = 0.565/0.543.
  - At the spread point: 12 broken generators.

### 1.3 One loop [I + C]

- **Per real tower** with 4D mass² m², the 4D vacuum energy is E = −ζ′(−2)/(64π²R⁴), with
  ζ(s) = Σ d_ν(k)(λ_ν + m²R²)^(−s).
  - In total dimension 7 the heat expansion of the scalar tower, and of the exact and co-exact A_y towers combined,
    has only half-integer powers. So ζ(−2) = 0: no logarithm and no μ.
  - Separately, the untwisted exact and co-exact towers have ζ(−2) = ∓a²; combining them is necessary [referee].
  - Power divergences are dropped (the ζ, DR-like scheme of TS §1.4).
- **Spectra** (radius 1).
  - Scalars: ν² − 1, ν ≥ 1. Exact 1-forms: ν² − 1, ν ≥ 2. Co-exact 1-forms: ν², ν ≥ 2.
  - The deck generator moves every point of S³ by 2π/3. Its traces are ν·(0, 1, −1) on scalars and (−2, 1 − ν, ν + 1)
    on co-exact forms (by ν mod 3).
  - This gives multiplicities that equal tss_common's Hopf-weight formulas for ν ≤ 60 (C4), and closed image
    (Poisson) forms of the heat traces.
- **Evaluation.** ζ′(−2) = 2J(−2): the local part is continued analytically, the image remainder integrated, and the
  large-t part done with E₃ exponential integrals.
- **Checks** [C, C2; referee, two further methods and an exact anchor at a = 1].
  - t₀-independence to 2 × 10⁻¹³.
  - A binomial–Hurwitz path at s = −2 agrees to 7 × 10⁻¹⁶.
  - The same code at s = 0 reproduces Test S's own ζ′(0) for the twisted towers.
  - The large-mass limit is the 7D bulk value −(a−1)^{7/2}/(2520π).
- **The gauge fields** (background Feynman–'t Hooft gauge, ξ = 1). Each generator of character k and mass² M_a²
  contributes:
  - 2 scalar towers (4 A_μ minus 2 ghosts);
  - the A_y tower (exact plus co-exact), with the A_y spectrum of the Hodge Laplacian;
  - if broken, its Goldstone, one scalar tower at M_a², taken out of X_R's zero modes of that character.
  - This is TS §1.5's level-one spectrum at ξ = 1. The referee checked that the ξ-dependent towers cancel level by
    level, so the energy at the tree vacua is ξ-independent.
- **The other X_R modes** sit at their Hessian eigenvalues: the twisted shape tower at λ − 2M_eff², the radial at
  4M_eff².
- **Orientation.** s_or = +1 is the standard sign for this all-boson content: twisting raises the energy, C2(e).
  s_or = −1 is its flip, reported because TOP §4 reports both. It is not a choice of statistics.
- **Units.** E/M_eff⁴ = (2σ/3)²·Ê(a), with a = 3m²/(2σ) (Test S: σ = (3/R²)/(2M_eff²)).
- **Script 232's lens kernels are not used.**
  - 232 gives e_s = 1/18 and e_v = −4/9 (TOP §4).
  - They are ½Σω of 4D fields on the static R × S³/ℤ₃, a different functional from the KK vacuum energy of
    M⁴ × L(3,1). The referee confirmed this.

### 1.4 Parameters [R + C]

- **TSN** (`results/tsn_run_run1.json`, sha256 febd44a7…).
  - 39 cell-consistent strict passes (their decisive row, at m_WR = M_k) and 77 converged strict fixed points.
  - Decisive: σ ≥ σ_hi, 42 entries. σ 2.142–87.345; ρ 0.1252–0.1405; g_R 0.5428–0.5457; g₄ 0.5562–0.5627.
- **TST** (`results/tst_run_run1.json`, sha256 fab0e2ff…), the same structure.
  - z_tail = 2: 34 L1-consistent entries; 20 with σ ≥ σ_hi (12 cells and 8 fixed points; σ 2.377–35.11).
  - z_tail = 1: 10 fixed points; 4 with σ ≥ σ_hi (σ 4.739–15.07).
- **The fixed points' couplings.** g_R and g₄ = g₃(μ*) are interpolated from the record's primary-chain rows only
  (row and row_L1; referee F11), with μ* = t_K M_eff √(2σ*).
  - v1 also used the tree and one-loop variant rows, which moved g_R by up to 5 × 10⁻⁴ and g₄ by up to 2 × 10⁻³.
  - The verdict and the smallest margin did not move.
- **Skipped:** entries with σ ≤ 1 (74 in all). There the twisted shape tower is tachyonic, so D5 is a vacuum of no B
  sector.

### 1.5 Controls [C]

`working/nge_controls_output.txt`: **16/16 PASS** on the final `nge_common.py` (sha256 b4790c07…). They cover
C1(a)–(g), C2(a)–(e), C3 and C4. C3 is R1 for the flat functional: F(B-I-I) = F(A-I-I)/4 + 3F(D-I-I)/4, defect
6 × 10⁻¹⁷. The run order is in §4.

## 2. Results

### 2.1 Per-weight coefficients [C, block K; referee]

| R = 1, massless | untwisted | twisted | twisted − untwisted |
|---|---|---|---|
| scalar tower, per real component | −0.00863792 | +0.00435680 | **Δ_S = +0.01299472** |
| gauge component (2 scalar + A_y) | −0.01644665 | +0.00838081 | **Δ_V = +0.02482746** |
| of which A_y | +0.00082919 | −0.00033279 | −0.00116198 |

- Δ_V/Δ_S = 1.911. In units of the twisted gap λ₁ = 3/R²: Δ_S = 0.00144 λ₁² and Δ_V = 0.00276 λ₁².
- **The twisting cost falls with the mass:** Δ_S(a) = 0.0130, 0.0080, 0.0028 and 0.00017 at a = m²R² = 0, 1, 4 and 16.
- **The tachyonic shift of the shape tower raises its energy:** E_S(ω, a) = +0.0044 at a = 0, against +0.0127 at
  a = −2.9.

### 2.2 The closest carrier [C; referee]

The carrier is TSN cell k = 3, σ = 2.142, ρ = 0.1265, M = (1.13 × 10⁹, 5.34 × 10¹², 6.91 × 10¹³) GeV,
M_WR = 2.31 × 10¹³ GeV, with κ_L = 1, T1 and no bidoublet. Energies are in |V₁| = 0.429 M_eff⁴.

| rank | standard orientation (+1) | flipped (−1) |
|---|---|---|
| lowest | A-I-I −6.36 | C-ω-ω −4.11 |
| next | A-ω-I −5.56, C-I-I −4.55, D-ω-ω −4.44 | C-ω-I −3.82, C-I-ω −3.73, D-I-ω −3.61 |
| B-I-I | −1.61 (10th) | −0.39 (12th) |
| below B-I-I among the rest | all eight rank-two sectors; A-I-ω (rank zero) −1.73 | all eight rank-two sectors; B-ω-ω, B-ω-I, B-I-ω |

- In the standard orientation even a sector with no condensate, A-I-ω, lies below W_B.
  - A-I-ω's one loop is −1.73 against B-I-I's −0.61. It twists only two gauge components and X_R, and leaves X_L
    untwisted.
  - That 1.12 |V₁| more than offsets B-I-I's tree advantage of 1 |V₁|.

### 2.3 All carriers [C, block C; v2]

| set | cases | B-I-I minimum | minimum sectors | smallest margin (\|V₁\|) |
|---|---|---|---|---|
| TSN, primary (T1, portal, κ_L 0/1/2, bidoublet off or massless) | 504 | **0** | A-I-I 252, C-ω-ω 252 | +3.69 |
| TSN, every variant with κ_L ≤ 2 (v1's 48) | 2016 | **0** | A-I-I 1008, C-ω-ω 1008 | +3.69 |
| TSN, heavy X_L (κ_L 4, 8, 16; recorded) | 2016 | 0 | A-I-I 1008, C-ω-ω 804, D-I-I 89, D-ω-I 81, B-ω-I 21, B-ω-ω 13 | +0.35 |
| TSN, massive bidoublet (k 0.5, 1, 4; recorded) | 756 | 0 | A-I-I 378, C-ω-ω 378 | +3.29 |
| TST z_tail 2, primary | 240 | **0** | A-I-I 120, C-ω-ω 120 | +3.91 |
| TST z_tail 2, every variant | 2280 | 0 | A-I-I 1140, C-ω-ω 1078, D-I-I 28, D-ω-I 23, B-ω-I 8, B-ω-ω 3 | +0.42 |
| TST z_tail 1, primary / every variant | 48 / 456 | 0 / 0 | A-I-I, C-ω-ω (D and B-ω-I with heavy X_L) | +7.10 / +3.72 |
| TSN, every entry with σ > 1, every variant (recorded) | 6612 | 0 | as above, plus C-ω-I | +0.05 (σ = 1.06) |

- **The margin** grows with σ. With κ_L = 1 and no bidoublet it is:
  - standard orientation: +4.75 at σ = 2.14, +17.3 at σ = 5.8, +421 at σ = 29.9, +3684 at σ = 87.3;
  - flipped orientation: +3.72, +9.4, +186 and +1599.
- **B-I-I's rank** (TSN):
  - κ_L ≤ 2: 5th–10th (standard) and 11th–14th (flipped), with 4–9 and 10–13 sectors below it;
  - heavy X_L: 4th–10th and 5th–16th.
- **The smallest margins** of the heavy-X_L rows come from the flipped orientation, where the heavy X_L of the
  rank-two sectors (its portal mass doubled) costs more than their deeper condensate gains. The minimum then moves to a
  D-type or B-ω sector, never to B-I-I (§2.5).

### 2.4 Free tree depth, the interpolation defect, and the A–D segment [C]

- **The free-depth criterion** (corrected after referee F5). Write E(s) = −D r(s)² + L(s). B-I-I is the minimum for
  some D > 0 exactly when two things hold:
  - it is the lowest rank-one sector in L;
  - max(0, max over rank-zero s′ of [L(B) − L(s′)]) < min over rank-two s of [L(s) − L(B)]/3.
- **No positive D works in any case run.**
  - v1's criterion, which omitted D > 0, found 0 for κ_L ≤ 2. With κ_L = 16 it would admit 51 "windows" (187 over
    every TSN entry). All lie at negative depth, where nothing condenses.
  - In the standard orientation the interval is empty because A-I-I (rank two) undercuts B-I-I in L, which makes the
    upper end negative.
  - In the flipped orientation B-I-I is not the lowest rank-one sector (§2.5).
- **The defect** δ = E(B-I-I) − ¼E(A-I-I) − ¾E(D-I-I) (referee F8 corrected v1's range).
  - With T1 the tree and the flat one loop cancel in it.
  - Over all T1 variants with κ_L ≤ 2 at TSN's carriers it runs over [−9.10, +2.02] |V₁| in the standard orientation,
    mirrored in the flipped one. It widens with heavy X_L ([−72.3, +44.0]).
- **The A–D gap** E(D-I-I) − E(A-I-I) is +6.3 |V₁| (standard) and +1.7 |V₁| (flipped) at σ = 2.14, and ±4900 |V₁|
  at σ = 87.3. In the flipped orientation it changes sign in between.
  - Near that change, B-I-I lies below both A-I-I and D-I-I in 18 flipped cases with κ_L ≤ 2, by up to 0.53 |V₁|
    below the lower of the two (σ = 2.624 with κ_L = 0; σ = 2.942 with T2).
  - C-ω-ω remains the global minimum there, and B-ω-I lies below B-I-I.
- **With T2** the content changes between sectors and R1 fails at the flat level (|δ| up to 424 |V₁| at σ = 87.3).
  There is still no window.

### 2.5 Pairwise dominances [C, post hoc after referee F3]

| set | flipped: min E(B-I-I) − E(B-ω-I) | standard: min loop(B-I-I) − loop(A-I-I) |
|---|---|---|
| TSN, κ_L ≤ 2 | +0.112 | +1.630 |
| TSN, heavy X_L | +0.191 | +1.349 |
| TSN, massive bidoublet | +0.292 | +1.575 |
| TST z_tail 2, primary | +0.139 | +2.027 |
| TST z_tail 1, primary | +0.539 | +8.578 |

- **Flipped orientation: exact.** The formula of §0 item 2 reproduces the computed difference: at the closest carrier
  +0.14496 |V₁| against +0.14495 [referee].
  - It holds for any tree potential and c₂ tuning, because both sectors have the same tree level.
  - So in the flipped orientation B-I-I is never the global minimum of Test S's content, whatever the rest of the
    spectrum does.
- **Standard orientation.**
  - A-I-I's arena contains D5, so its tree minimum is at least as deep as B-I-I's for any gauge-invariant potential.
  - Its one loop is lower in every case run.
  - The comparison is at the computed spectra. A different tree potential would move both vacua.

### 2.6 Beyond first order [C, post hoc, `nge_resummed.py` v2]

- **The control ratio.** "ctl" is the largest vev-dependent one loop over the sectors, divided by |V₁|. It is 0.59 at
  σ = 2.14, 2.2 at σ = 5.8, 14 at σ = 29.9 and 44 at σ = 87.3. It exceeds 1 at 30 of TSN's 42 carriers
  (κ_L = 1).
- **U1, the resummed radial model.**
  - The vev-dependent part is taken as linear in u = μ², the leading behaviour for vev masses well below 1/R.
  - c₂ is re-tuned so that B-I-I keeps its tree vacuum. A sector's condensate disappears where x′ ≥ 2.
  - Result: no window. Smallest margins +3.25 (TSN), +3.41 (TST z2) and +6.16 (TST z1) |V₁|.
  - Condensates are lost only at σ ≥ 24.6, where the flat functional decides by orders of magnitude.
- **U2, error brackets.** B-I-I takes its lowest value and every competitor its highest. No window at ±100 % (smallest
  +3.44, +3.66, +6.68) or at ±200 % (+3.13, +3.13, +6.25).
- **U3, stripped competitors.**
  - As first run, U3 stripped every competitor of its condensation energy, the B-class sectors included. It gave 24
    flips at σ = 2.142–2.148 in the flipped orientation, by 0.05 |V₁|.
  - That bookkeeping violates the setting's structure: the B-class arenas are rank one at B-I-I's depth, and B-ω-I's
    arena is B-I-I's [referee F10].
  - U3c keeps the B-class condensates and strips the rest. It gives 0 flips (smallest margins +0.22, +0.28,
    +3.53 |V₁|).

### 2.7 The σ scan [C, block S; recorded]

- **The grid:** 23 values of σ from 1.02 to 200; ρ ∈ {1/8, 1/4, 3/8}; both orientations; κ_L ∈ {0, 1, 2}. That is
  414 cases.
- **B-I-I is the minimum in none**, and no positive-depth window appears.
- **The one off-carrier place a B sector wins:** ρ = 3/8 (a degenerate spectrum), flipped orientation, κ_L = 2,
  σ ≤ 1.5. There the minimum is B-ω-ω, 0.03–0.07 |V₁| below B-I-I.

## 3. Reading

- **For Test S's content the energetic route to W_B is closed at the carriers.** The record's NG-V5† computations (TOP
  §4, flat connections at X = 0) left out the condensate. Including it changes nothing qualitative, for three reasons
  [C + I]:
  - **Two pairwise dominances** settle it for this content.
    - In the flipped orientation B-ω-I lies below B-I-I exactly, for any tree potential.
    - In the standard orientation A-I-I's arena contains D5, and its one loop is lower at every carrier.
  - **V₂/V₁ = 4 explains why the flat functional cannot help.** The tree level then obeys R1. For any content in SU(4)
    1, 4, 4̄ and 15, of either statistics and with any coefficients, tree level plus the flat one loop puts B-I-I on
    the segment from A-I-I to D-I-I.
  - **The vev-dependent terms**, the only R1-breaking pieces with T1, are small against the margins where first order
    controls them. Where it does not, the flat functional dominates by orders of magnitude, and U1 and U2 bracket
    the remainder.
- **DN §3.4's open windows are not realised.**
  - They existed for V₂/V₁ ≠ 4; the cone gives 4.
  - With one coefficient per spin they needed V₂/V₁ < 1.4.
  - With field-dependent coefficients the LP's windows, mixed signs included, close at V₂/V₁ = 4 for every R1-obeying
    content [C, LP; referee F1]. This holds with bulk 16s, the (1,2,2) and the (15,2,2) added.
- **What would reopen it** [I + C, LP]. Pieces that break R1, comparable with ¾|E(D-I-I) − E(A-I-I)|, that also beat
  the other sectors, B-ω-I in the flipped orientation among them:
  - bulk fields in the 6 or 10 of SU(4). The LP finds windows at V₂/V₁ = 4 with a (6,1,1) or a (10,1,3).
    - Under strict K2 these are the linear Majorana arena's fields (DN §2.4).
    - On that arena W_B does not hold D5 by itself (S-lin, TS).
    - Adding them to the cone content is new model-building, with the comparability caution of DN §3.4.
  - a tree potential outside the spectral form, with V₂/V₁ ≠ 4;
  - vev-dependent one-loop terms of that size; none at the carriers;
  - a different content at the cone tip. T2 breaks R1 and gives no window.
- **A side remark, not the reason.** Bulk families would anyway lose their quark zero modes in W_B (TOP §3).
- **For the blueprint.**
  - NG-V5† moves from "COMPUTED at X = 0; UNTESTED with the condensate" (DN §3.4, §6) to COMPUTED with the condensate
    at the carriers. Its pattern ("the energies never select W_B") is confirmed on this content.
  - H22† is unaffected: the energetic version of the door is now computed, and the non-energetic one stays
    MODEL-BUILDING (DN).
- **For the record's reading of W_B.**
  - At the carriers W_B is a false vacuum relative to the trivial sector at tree level (DN R2).
  - With one loop it lies above 4–13 sectors when κ_L ≤ 2, by margins that grow as σ².
  - The W_B sector holds D5 metastably (TSN, TST), but nothing energetic selects it. In the flipped orientation even
    its SU(2)_L-twisted neighbour B-ω-I is always lower.

## 4. Limits

- **One loop, first order.** Sector energies are evaluated at the tree vacua.
  - At 30 of TSN's 42 carriers (κ_L = 1) the vev-dependent terms exceed |V₁|, so first order does not control them.
    There the verdict rests on the flat functional, the pairwise dominances, and the U1 and U2 brackets.
  - A full re-minimisation with field-dependent masses (gauge-dependent off-shell) was not done, and two loops were
    not computed.
- **Scheme and gauge.** The ζ (DR-like) scheme of TS §1.4, with power divergences dropped, and the
  Feynman–'t Hooft gauge. The energies at the tree vacua are ξ-independent [referee].
  - A cutoff scheme would add local terms that are not of the spectral-sum form (Str M², Str M⁴, Tr(X†X)²).
  - The pairwise dominances do not depend on them in the flipped orientation. In the standard orientation they enter
    only through the tree comparison, and that comparison holds for any gauge-invariant potential.
- **Geometry.**
  - The same R and the same bulk couplings in every sector. The radion and moduli of K are declared (TS §6).
  - The sector-dependent Casimir energy would also act on the radion; that is not included.
- **Content.**
  - **X_L and its portal mass** are declared (TS §0.3). The record bounds κ_L only from below; heavy X_L is recorded
    (κ_L ≤ 16).
  - **The cone tip.** Its one-loop content is not defined by the record; T1 and T2 were both run.
  - **The bidoublet's condensate-dependent masses** (the portal 8c₄ tr(K·HH†), with the ν_R-coupled components heavy)
    were not computed. Only the massless case and a portal-like stand-in were run (0 of 756, smallest margin
    +3.29 |V₁|).
    - Those masses break R1.
    - They cannot undo the flipped-orientation dominance [I]. B-I-I and B-ω-I share the vacuum, and the portal does not
      involve SU(2)_L, so the masses are the same in both. The bidoublet's extra twisting in B-ω-I then only lowers
      it further (Δ_S(a) > 0 for a ≥ 0).
  - **Brane–bulk loops** are beyond one loop. The brane families enter only through rank²-proportional terms.
- **Representatives.** Each sector's degenerate vacuum set was sampled (coordinate matchings plus four random points;
  the referee used 41). All points gave the same energy.
- **The flipped orientation** is a bookkeeping device kept for comparison with TOP §4, not a content.
- **Not rerun:** Tests S, S-nu and S-nu-T.
- **Not computed:** bounces between sectors (TS R7), thermal histories, or any sector weight that is not an energy
  (DN).
- **Run history** [referee F13(b)].
  - v1:
    - The first controls run (15/15) preceded a change to `nge_common.py` that added the cached spectrum path
      (`sector_raw`, `assemble_modes`).
    - The first run of `nge_sectors.py` stopped on a recorded entry with σ = 0.23, whose twisted shape tower is
      tachyonic. Its console log was not kept, and σ ≤ 1 entries are now skipped.
    - The second run completed (outputs `*_v1`).
    - The controls were then rerun with C1(g) added (16/16), which checks the cached path against the direct one.
    - U3 in `nge_resummed_v1.py` is the inconsistent version (§2.6).
  - v2, after the referee:
    - `nge_common.py` gained only the bidoublet stand-in argument (`phi_k`, default 0).
    - `nge_sectors.py` and `nge_resummed.py` were rewritten (v1 kept as `*_v1.py`).
    - The v2 runs and a third controls run (16/16, on the final `nge_common.py`) ran concurrently.
    - Every v1 number that v2 recomputes is reproduced.

## 5. Referee and dispositions

One independent referee, a fresh subagent, read the note, the working files and the cited record on 15 Oct. It
recomputed the coefficients (two methods), the tree level, the vacua and spectra, the gauge bookkeeping, the tables,
the grid, U1–U3 and LPs in its own scripts outside the repo, and wrote `working/referee.txt`. Its recommendation: the
verdict stands "on firmer ground than the note claims"; one passage was wrong.

| # | finding | disposition |
|---|---|---|
| F1 (MUST) | "What would reopen it" and "what a window would need" named bulk fermions; at V₂/V₁ = 4, R1 holds at tree level and no R1-obeying content of either statistics can give B-I-I a strict window | **Accepted.** Checked here by a separate LP (`working/nge_lp_check.py` and its output): margin exactly 0 at V₂/V₁ = 4 for the cone content, with the (1,2,2), a bulk 16 and the (15,2,2); +0.5 and +0.7 at 2 and 1.2; +1 with a (6,1,1) or (10,1,3). §0 items 3 and 6 and §3 rewritten; the TOP §3 quote kept as a side remark; the blueprint sentence no longer points to fermions. |
| F2 | the record's current carriers are Test S-nu-T's | **Accepted.** TST z_tail 2 and 1 carriers added (§1.4, §2.3): 0 of 240 primary and 0 of 2280 in all, smallest +3.91 and +0.42; z_tail 1: 0 of 48 and 0 of 456. The referee's +3.913 and +7.101 reproduced. |
| F3 | a simpler, stronger closure: two pairwise dominances | **Accepted** and made the primary reason (§0 item 2, §2.5, §3). The exact flipped formula checked: Δ_S(a) is decreasing and below Δ_V(0), so the sign holds; minimum +0.112 over every flipped case. |
| F4 | κ_L is not bounded above by the record; κ_L = 0 is outside the declaration; B-class minima at the carriers with heavy X_L | **Accepted.** κ_L 4, 8 and 16 recorded (2016 cases at TSN: 0 B-I-I minima; B-ω-I 21, B-ω-ω 13, D-I-I 89, D-ω-I 81; smallest +0.348, as the referee found). "Always A-I-I or C-ω-ω" scoped to κ_L ≤ 2; κ_L = 0 labelled a limit. |
| F5 | the free-depth criterion omitted D > 0 | **Accepted.** D > 0 now required. v1's criterion re-run: 51 negative-depth "windows" at κ_L = 16 with the fixed rule, as found. |
| F6 | the bidoublet should be co-primary; its condensate-dependent masses are a limit | **Accepted.** The primary set includes it (massless). A stand-in mass is recorded (0 of 756, +3.29). The limit is in §4. |
| F7 | B-I-I's rank and the sectors below it were misstated | **Accepted.** 11th–14th flipped for κ_L ≤ 2; 4–13 sectors below for κ_L ≤ 2 (§2.3, §3). |
| F8 | the δ range and "never below both A and D" hold only for κ_L = 1 | **Accepted.** Ranges corrected ([−9.10, +2.02]). The 18 flipped cases with B-I-I below both are reported (§2.4); the flipped orientation is closed by F3 instead. |
| F9 | "any function of H's singular values" is too broad | **Accepted.** Now "any spectral sum over H's singular values"; the §1.1 wording on the Majorana masses corrected; cutoff-scheme local terms named in §4. |
| F10 | U3's flips come from an inconsistent bookkeeping | **Accepted.** U3c (B-class kept) gives 0 flips; U3 as first run is labelled inconsistent (§2.6). |
| F11 | the coupling interpolation mixed four chains | **Accepted.** Primary-chain rows only; the verdict and the smallest margin unchanged (+3.6912). |
| F12 | §0 item 7 refinements | **Accepted:** the sector-dependent shift growing as σ, and the estimate for the σ criterion (§0 item 8). |
| F13 | (a) 30 of 42 carriers are out of first-order control; (b) the controls' run order | **Accepted:** §0 item 7, §2.6 and §4 (run history). |
| F14 | "both statistics orientations"; the flip's status | **Accepted:** "both orientations (the standard bosonic sign and its flip)", and "a bookkeeping device" in §0 item 1. |

## Files

All in `working/`:
- `PLAN.txt` (before the decisive computation);
- `nge_common.py` (machinery; copied code named at each copy);
- `nge_controls.py` with `nge_controls_output.txt` (16/16);
- `nge_sectors.py` (v2) with `nge_sectors_output.txt` and `nge_sectors_record.json`;
- `nge_sectors_v1.py` with `nge_sectors_output_v1.txt` and `nge_sectors_record_v1.json` (before the referee);
- `nge_resummed.py` (v2) with `nge_resummed_output.txt`;
- `nge_resummed_v1.py` with `nge_resummed_output_v1.txt`;
- `nge_lp_check.py` with `nge_lp_check_output.txt` (the F1 check, post-referee);
- `nge_sectors_console_v2.log` and `nge_resummed_console_v2.log`;
- `referee.txt`.

Runtime: Codex CPython 3.12.14, numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0 from `scripts/_deps`.

sha256 of the final files:
- `nge_common.py` b4790c07…;
- `nge_sectors.py` 44016de7…;
- `nge_resummed.py` 83ee25d3…;
- `nge_controls.py` 009a7ab4…;
- `nge_lp_check.py` 61423598….
