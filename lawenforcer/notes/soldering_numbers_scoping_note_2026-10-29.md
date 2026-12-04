# Can the soldering field theory produce numbers? A scoping screen (29 October 2026)

*Exploratory. Written at the author's request: scope how the soldering field theory
(`../soldering_2026-10/NOTE.md`, SOL) could be developed into something that produces masses, couplings or scales.
This is a screen, not a computation. Small checks were run only where they were cheap.*
- *Refereed 29 Oct (`working/referee.txt`: 5 MUST-FIX, 6 SHOULD-FIX, 10 MINOR, all accepted; checks in
  `working/referee_checks/`).*
  - *M1 closes route D, which the first version ranked as the one open route. It was verified independently
    (`working/snc_taf54_check.py`).*
  - *§0, §3 and §4 are rewritten. §§1–2 keep their first text with dated post-referee notes, and corrections are
    applied in place where a stated fact was wrong (M2, M3, M5).*
  - *§5 and §6 are revised, and §7 gives the dispositions.*
  - *Run 1's script and output are kept unchanged. Run 2 (`working/snc_checks_run2.py`) carries the corrected numbers.*
- *Script `working/snc_checks.py`, output `working/snc_checks_output.txt`. Interpreter: the Codex CPython 3.12.14 with
  `scripts/_deps` (numpy 2.5.3). Run time under a minute. The script is not pre-registered. Every number it gives is
  one-loop arithmetic on recorded inputs, or linear algebra on the soldering's own objects.*
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or any existing note, and nothing is committed.*
- *30 Oct: cross-noted from the creative round (§0 item 4 (iii) and item 6, §4 item 2), and committed at the
  author's request. The proposed record lines of §5 are not applied.*
- *Parallel work, not duplicated:*
  - *the proton-decay chain is being audited in `../proton_decay_audit_2026-10-29/`;*
  - *an SO(10) sign check is running in `../so10_sign_check_2026-10-29/`.*
  - *The audit finished while this note was being written. Its §4 (link 3.3, D1) and §7 were read for §2 C1, and its
    numbers are used, not redone.*
  - *The sign check appeared at the end of this work, as the frozen protocol
    `../../RESULTS_2026-10-29_testSO10S_carrier_sign.md`. Only its question was read. It asks whether SO(10) relations
    at the breaking scale fix the sign of η_eff, the vacuum bit. That is not a number route here, except as §2 D, §2 F
    (post-referee, S3) and §5 note.*
- *Standing constraints applied:*
  - *strict K2 is kept, and K2′ is not re-proposed;*
  - *no λ test is proposed;*
  - *no route is offered as a search for the vacuum dynamics, which the author closed on 29 Oct (BP §9).*
- *Tags:*
  - *[C] computed here;*
  - *[A] short algebra, done here;*
  - *[R] the record;*
  - *[I] inference;*
  - *[L] literature, from memory and not re-read for this note, unless marked.*
- *Aliases:*
  - *SOL = the soldering note;*
  - *14D = `../fourteen_directions_2026-10/NOTE.md`;*
  - *FPS = `../../RESULTS_2026-10-29_testFPS_sigma_fierz_pauli_window.md`;*
  - *NNC = `../no_new_constants_2026-10-29/NOTE.md`;*
  - *SPEC = `../dynamics_blueprint_2026-10/SPEC.md`;*
  - *BP = `../dynamics_blueprint_2026-10/NOTE.md`;*
  - *NC = `../necessary_conditions_2026-10-28/NOTE.md`;*
  - *OA = `../obstruction_audit_2026-10-28/NOTE.md`;*
  - *QGB = `../qg_boundary_scoping_2026-10-10/NOTE.md`;*
  - *FD = `../framework_design_2026-10-26/NOTE.md`.*

## 0. Short answer (rewritten after the referee, 29 Oct)

*The first version of this section ranked total asymptotic freedom in the SO(10) phase as the one open route, and
proposed it as the first run. The referee showed that it fails at one loop (M1), and that failure was verified here.
The first version's other claims are corrected as §7 lists.*

**1. No route found produces a number,** for the constructions tested [A, C, R].
- **The soldering supplies no scale.**
  - Its normalisation against the metric is a change of variables (SOL L1(a)).
  - The one normalisation equation that has solutions is "σᵀσ is c times a majorant of G", i.e. Φ² = c²·1. It fixes
    the ratio a/b = 1, not a scale (§2 A).
  - The σ-independent relations are the Gram identities of the Lorentz-invariant forms on V. L6's
    TᵀΦ⁻¹T = 4(1 + 4λ) is the one for g. All are dimensionless and depend on λ.
  - They would become scale relations only through a shared normalisation, which needs σ dynamics. L5, P4(d) and FPS
    close that.
- **So the soldered theory's numbers are those of SO(10) with declared content.** M_U, m_R and α_U follow from the SM
  data, and τ_p from M_U. The positivity theorem (NNC §8) points the same way.
- **The sector constraint makes four X-sector operators dimension 4 and free.**
  - Φ ∝ 1 is excluded, so sign Φ is smooth.
  - The four operators are the audit's c′, the β term (f_X), an X–fermion operator J·(S DS) (κ), and a Stueckelberg X
    mass (§2 C1).
  - With minimal fermion coupling and no S-dependent X mass, proton decay sees only the vev. In general,
    τ_p ∝ (f_X/f̄)²/(1 + κ)⁴ at fixed M_U.

**2. The reading, sharpened** [I].
- **Predictive premises return the excluded τ_p.**
  - The SO(10)-universal gauge kinetic term, with minimal fermion coupling and no S-dependent X mass, is in practice
    the renormalisable premise.
  - It predicts M_U and τ_p. With the bundle-consistent content both are EXCLUDED (14D B2), and more strongly after
    the audit (M_* × 1.14–1.28).
- **The one value the construction itself singles out is c′ = 0** (the lemma of §2 C1).
  - A gauge kinetic form transported through σ from a redundancy-invariant form on gl(V) gives equal so(6) and so(4)
    coefficients, at every λ.
  - That is a number, under a declared premise (P-tr), and it returns the excluded matching.
  - Under P-tr, f_X and κ stay free.
- **Viable versions predict nothing observable.**
  - With c′ ≈ 0.02–0.03, or with f_X or κ, the theory reaches the bound, and predicts neither M_U nor τ_p.
  - Planck anchoring with c′ ≈ 0.13 "predicts" M_X ≈ M̄_Pl and τ_p ≳ 10⁴⁴ yr. That is a Hyper-K null, outside EFT
    control (§2 A′).

**3. Route D is closed at one loop** [C: referee r5, verified independently by `working/snc_taf54_check.py`].
- **The betas.** The 54's two quartics have
  - 16π²β₁ = 124 l₁² + 44.8 l₁l₂ + 3.18 l₂² − 120 g²l₁ + 18 g⁴;
  - 16π²β₂ = 24 l₁l₂ + 25.4 l₂² − 120 g²l₂ + 60 g⁴.
- **No fixed flow.** Real fixed flows exist only for b₀ ≤ −2.187. The soldered content has b₀ = 34/3.
- **Portals do not help.** They add positive-semidefinite terms, and the 54 has no Yukawa coupling. A fixed flow would
  need F₁ + xF₂ ≤ 0 on x ∈ [1/10, 73/90], but the best case is +13.3 at b₀ = 34/3.
- **So no asymptotically free trajectory exists,** and reduction of couplings fails on the same equations.

**4. What remains: model building, or low prior** (§4).
- (i) A Yukawa coupling of the 54 to new fermions. Under strict K2 that needs a 144, and one Weyl 144 gives
  b₀ = −11.3: asymptotic freedom is lost.
- (ii) A declared reduction-of-couplings boundary condition, in a content that is not asymptotically free
  (b₀ ≤ −2.19). It is a declared premise of the P/Q/VA/M type.
- (iii) Gauge–Yukawa asymptotic safety in the SO(10) phase.
  - FD §9.2's survey lists gauge–Yukawa asymptotic safety as the one untested source of rigidity.
  - OA regraded it "closed for the content tested; untested at the full (10,1,3), low prior".
  - Its SO(10)-phase analogue is unscreened. 16 × 16 holds no gauge-singlet Yukawa source, and SPS-0 applies by
    analogy [I].
  - *30 Oct, cross-note (the creative round, `../creative_round_so10_2026-10-29/NOTE.md` §3.1, refereed): screened
    since. At any interacting gauge fixed point β_g = 0, so the 54's ratio equations are r5's b₀ = 0 case, which
    has no real root for any portals (+2.27). Gauge–Yukawa asymptotic safety in the SO(10) phase, with an
    elementary 54 at one loop, therefore needs a 54 Yukawa, i.e. a 144. BP §9.3's PS-level item, with the full
    (10,1,3), is not touched. FD §9.2 has two untested rows, not one: row 6 and row 12 (bootstrap and
    positivity).*

**5. Corrected facts** [C: run 2 and the referee's checks; A].
1. **(Φ, T).**
   - Vacuum: T₊ = 0 and v_T² = 4μb.
   - With the canonical M_X = g(a + b), b ≈ 1.24 × 10¹⁵ GeV, and the W mass needs μ ≤ 1.2 × 10⁻¹¹ GeV (μ/b ≤ 10⁻²⁶).
   - A natural μ gives v_T ≈ 2.5 × 10¹⁵ – 1.1 × 10¹⁷ GeV, with a vector-like SU(2)_V.
   - T has no radial mode of its own, and a real T gives m_u = m_d.
2. **Lorentz-invariant k-forms on V** exist for k = 0, 1, 4, 5 (two), 6, 9 and 10. P and T act identically on V.
   Parities:
   - g: even;
   - ω₄: odd;
   - the 5-forms: one odd, one even;
   - ω₆: even;
   - k = 9 and 10: odd.
3. **The linear trace images** are the 10, the 210 (k = 4, 6) and the 126 ⊕ 126̄ (k = 5). There is no linear 45 or
   120 image.
   - Products of physical composites do give 45s and 120s.
   - T ∧ ΦT supplies no (15,1,1) fluctuation at a PS vacuum.
4. **The sum rule:** m²(20′) + m²(1,3,3) = 4c₄(a + b)² = (4c₄/g²)M_X². With the barrier it becomes
   (a + b)²[4c₄ + β/(ab)²]. The audit's favourable threshold corner needs c₄ ≈ 2.1 and a 1-in-626 placement of the
   middle root.
5. **b₀ above M_U:**

   | content | b₀ |
   |---|---|
   | the soldered content | +11.3 |
   | + a complex 120, or + a real 210 | +2.0 |
   | + a real 120 | +6.7 |
   | + a real 120 and a 210 | −2.7 |
   | + a complex 120 and a 210 | −7.3 |

**6. Shortlist** (§4). No route is open. The residue, ranked:
1. the premise behind the matching: the author's call, with nothing to compute;
2. gauge–Yukawa asymptotic safety in the SO(10) phase: low prior;
   *30 Oct: since screened, and CLOSED for the soldered content at one loop (the cross-note at item 4 (iii)).*
3. a declared reduction-of-couplings boundary condition: MODEL-BUILDING.

**7. What to run first.** Nothing is needed. If the author wants the D no-go on record as a frozen test, the fixed-flow
check reruns in about a minute under a protocol.

## 1. What the record already fixes

**The soldered theory** [R: SOL].
- **Fields and form.**
  - The fields are GR + Spin(10) + three 16s + the 126 and 10 of an ordinary SO(10) model, together with
    σ: Sym²T*M → E.
  - The theory is healthy only if σ enters through Φ = σG₋½⁻¹σᵀ, in 1 + 54 (L1, L5).
  - 45 of σ's 100 components are pure redundancy. They include every spin-2 part, and they form the fibre O(6,4)
    (L1, P8).
- **The inertia (6,4) forces PS × D** (L2, L3).
  - 44 of 44 general minima and 256 of 256 single-trace minima are PS × D.
  - With the barrier −β log|det Φ|: 100 % for single-trace potentials and 89 % for general ones.
- **The spectrum** (L4).
  - The 24 X-type vectors have m² = 2g²(a + b)², in P4(c)'s normalisation.
    *Post-referee (M5): that factor 2 belongs to the unnormalised generators E_ij − E_ji. With T(10) = 1, the
    normalisation in which α_U comes out of the running, M_X = g(a + b). This is SOL L3's and the audit's D1. Every
    number in this note after the referee uses it.*
  - The (20′,1,1) sits at P′(a) and the (1,3,3) at P′(−b), set by the potential.
- **"No numbers come out"** (§0, §4).
- **Check L** (§6).
  - The two extras would have to lie within 1.6–4 × m_R.
  - The (15,1,1) cannot be a quadratic composite of σ.
  - The (20′,1,1) needs a 1-in-90 cancellation, against a one-loop floor of 0.2757 g M_X.
  - Route CLOSED.
- **Do not re-propose** (§5):
  - a kinetic term for σ itself;
  - the GL-invariant kinetic term for Φ;
  - T as a Higgs field without a reason for its scale.

**The kinetic-term closures** [R].
- A G-contracted kinetic term for σ has inertia (60,40) (P4(d)).
- The Fierz–Pauli branch:
  - Part V: no element of o(V, G) survives, Lorentz-invariant σ₀ have rank ≤ 1, and an invertible σ₀ breaks every
    internal generator.
  - Part W: max W = 5.18 < 10.
  - Sub-door CLOSED; residue MODEL-BUILDING (FPS, refereed 0/4/19).

**Positivity** [R: NNC §8, refereed twice]. Under (N1′), (N2), (N3a) and (N3b⁺), the only rival to Sym² with (6,4)
is a Lorentz-trivial bundle with a definite form and no gauge planes, i.e. ordinary SO(10) on ℝ¹⁰. (N0) excludes
it.

**Unification and proton decay** [R: 14D B2; SOL §6].
- **Inputs.** Two-loop SM to m_R = 4.518 × 10¹³ GeV, with 1/α₁,₂,₃ = 41.36, 42.97, 38.94 there.
- **Running above m_R.** Two-loop PS running, with the K2 content b = (4/3, 26/3, 26/3).
- **Result.** M_U = 1.35 × 10¹⁵ GeV against M_* = 4.5–4.9 × 10¹⁵ GeV: EXCLUDED. Only K2 + X6 reaches MARGINAL.

**The number-producing tests on Pati–Salam content** [R: QGB §1; START_HERE].

| test | result |
|---|---|
| P (asymptotic safety) | INCONCLUSIVE: λ_s(m_R) < 0 |
| Q (MPP, n = 1) | DEAD: M_t = 179.4 GeV |
| VA | robustly misaligned |
| M | PASS-SHARP at M̄_Pl: M_t = 173.53 GeV, one parameter fitted |
| T4 | FAIL at M_Pl |
| T3A | the AS Yukawa fixed point halves f to 0.41–0.44, so λ_s(m_R) < 0 |
| P′ | INCONCLUSIVE |
| Q-Λ | INCONSISTENT: M_t = 171.3 and M_h = 125.7 GeV only where λ_s = −0.11 |

- **Two failure modes recur.**
  - The λ_s squeeze: with zero boundary quartics, f must exceed about 1.05 for λ_s > 0, but must be about 0.7 for
    the right M_t.
  - The scale: the (M_t, M_h) window lies at 10^16.12–10^17.77 GeV, below every Planck-type scale.
- **Radiative breaking from a flat Planck potential** happens immediately below the boundary, at k_tr e^(−1/4). For
  the Pati–Salam sector this misses m_R by 1.9 × 10⁵ (QGB §4).

**The entry test** [R: SPEC; BP §9.2].
- K1–K4, J1–J9 and R1–R6, with strict K2.
- N1–N8 as OA corrected them.
- N1–N7 concern the vacuum bit, so they bear on a route here only where it touches the 126's quartics.
- N8: "no supersymmetric or asymptotically free rigidity", with NC §2.1's table, computed for Pati–Salam content.

## 2. The candidates

Each entry gives:
- the number the route could produce;
- what it needs that the record lacks;
- the record results that bear on it;
- its screen (summarised in §3);
- a cheap first kill test, with the outcome where it was run here;
- a prior;
- a grade.

### A. σ's normalisation against the metric

**The number it could produce.** A ratio of scales, for example M_X in units of an internal or a gravitational scale,
fixed because "σ is normalised against g".

**What it needs.** A normalisation equation for σ. None exists [A]:
- **Rescaling is a change of variables.** Any GL(4) change of g is a change of variables, σ → σρ(L) (L1(a)). A
  constant rescaling of g is therefore a rescaling of σ.
- **No isometry condition has a solution.** σᵀδσ = cG would need inertia (6,4) on the left, which has inertia (10,0)
  or (0,10) (Sylvester).
- **σG⁻¹σᵀ = Φ** is the definition of Φ, not a condition.
- **The tetrad-postulate analogue fails.** It would require σ to be covariantly constant under the Levi-Civita
  connection on V and the SO(10) connection on E. That makes the PS part of the SO(10) connection a function of the
  metric, a natural compact connection, which NG-G1 closes (trivial on the maximally symmetric vacua, flat on FRW)
  [R].
- **The one invariant does not help.** TᵀΦ⁻¹T = 4(1 + 4λ) is the only σ-independent relation (L6). It becomes a
  scale relation only through σ dynamics, which L5, P4(d) and FPS close. Its value depends on λ, so reading a number
  from it would be a λ test.

**Record.** SOL L1, L5, L6; FPS; SPEC K4 (λ's value is unobservable); the closed λ line.

**First kill test.** The algebra above [A], done.

**Prior:** about 0. **Grade: CLOSED** [A + R].

*Post-referee (29 Oct; S4, m6).*
- *One normalisation equation does have solutions: "σᵀσ is c times a majorant of G".*
  - *It is equivalent to (G⁻¹σᵀσ)² = c²·1, i.e. Φ² = c²·1, and is Lorentz- and redundancy-covariant.*
  - *It fixes the ratio a/b = 1, not a scale. SOL §4 already notes that the vacuum metric is a majorant only "up to
    a scale on each block".*
  - *Imposed as a constraint, it reduces Φ to the gauged Gr(6,10) sigma model. That removes the 54 remnants (C2's
    × 1.12) and the |Φ| route to c′ (C1).*
  - *No observable number follows. So "no normalisation equation exists" above should read "no normalisation
    equation fixes a scale".*
- *"The one invariant" is too narrow. The σ-independent relations are the Gram identities of all the
  Lorentz-invariant forms on V: ⟨σω, σω⟩ over Λ^kΦ⁻¹ equals ⟨ω, ω⟩ over Λ^kG.*
  - *They hold for k = 1, 4, 5 (a 2 × 2 Gram matrix), 6 and 9, and det Φ = (det σ)²/det G at k = 10.*
  - *L6's identity is the one for g.*
  - *All of them are dimensionless and depend on λ.*

### A′. Planck anchoring, or SO(10) breaking from a flat Planck potential

**The number it could produce.** M_U ≈ M̄_Pl × O(1). There are two versions:
- Declare Φ isometric to the canonically normalised graviton. Its minimal-gauge kinetic form is (M̄_Pl²/4)G₋½ (the
  gauge-metric closure).
- Let a flat Planck-scale potential break SO(10) → PS radiatively. Gauge boxes alone drive the 54's quartic negative
  just below k_tr, with the Coleman–Weinberg minimum at k_tr e^(−1/4). This is QGB §4's reading, with the 54 in place
  of the Majorana sector.

**What it needs.** A reason to tie Φ's scale to the graviton normalisation, or asymptotic safety's flat potential
[L: Eichhorn–Hamada–Lumma–Yamada 2018, as QGB §3 cites it].

**Record.** 14D B2; QGB §4 (the same mechanism, 1.9 × 10⁵ off for m_R); the Planck tests' failure mode 2; the
(k_tr, n) map (10^16.12–10^17.77 GeV).

**First kill test** [C, run].
- At M̄_Pl with the K2 content, 1/α_L − 1/α₄ = −8.69. The couplings crossed at 1.43 × 10¹⁵ GeV (one loop) and have
  separated since.
- Unifying at M̄_Pl needs b_L − b₄ = 2.32 instead of 7.33. That means about five units of extra SU(4)-charged b at
  m_R, more than K2 + X6 supplies (5.33 → still 6.2 × 10¹⁵ GeV). SOL §6 found those extras unsupplied and tuned.

**Prior:** about 0. **Grade: CLOSED (KILLED by the running)** [C + R].

*Post-referee (29 Oct; S1). The kill holds only under c′ = 0 (P-tr).*
- *C1's c′ term absorbs the gap at M̄_Pl: c′ = (1/α₄ − 1/α_L)/(1/α₄ + 1/α_L) = +0.135 at M_X = M̄_Pl [C: run 2],
  inside health.*
- *Planck anchoring then survives the running. It "predicts" M_X ≈ M̄_Pl and τ_p ≳ 10⁴⁴ yr: a Hyper-K null, like
  reading N's.*
- *Planck-suppressed operators are O(1) at Φ ~ M̄_Pl, so this lies outside EFT control.*
- *Grade, corrected: CLOSED. Killed by the running under c′ = 0; with c′ ≈ 0.13 it predicts only an unobservable τ_p,
  outside EFT control.*

### B. The two-composite (Φ, T) theory

**What the theory is** [C, A].
- Φ and T = σ(g) are both dynamical.
- The redundancy drops from O(6,4) (dimension 45) to the stabiliser of g, O(6,3) (dimension 36) [C].
- σ ↦ (Φ, T) has rank 64 = 55 + 10 − 1 [C], so there are 64 physical scalars.
- They are Lorentz scalars, because g is Lorentz-invariant, so ρ(Lorentz) stays inside the redundancy [A].
- Health needs T's kinetic term to use δ. The form (DT)ᵀΦ⁻¹(DT) is indefinite: Trap 1 [A].

**The vacuum** [A].
- At Φ₀ = diag(a 1₆, −b 1₄), L6's identity gives T₋² = b(4 + T₊²/a) ≥ 4b.
- T₊ ∈ (6,1,1) holds colour triplets, so T₊ = 0. That is also where |T₋| is least.
- In canonical fields, T̂ᵀΦ̂⁻¹T̂ = −4μ, with μ = Z_T/√Z_Φ a free mass, the ratio of the two independent kinetic
  normalisations (L5 allows no common one). So v_T² = 4μb.

**Three independent kills** [A, C].
1. **The scale.**
   - T₋ ≠ 0 breaks SU(2)_L × SU(2)_R → SU(2)_V: a nonzero real 4-vector of SO(4) is fixed only by an SO(3).
   - The surviving SU(2) couples vectorially to (4,2,1) and (4̄,1,2). A chiral weak interaction therefore needs
     v_T ≤ 246 GeV.
   - So μ ≤ 1.2 × 10⁻¹¹ GeV for b = 1.24 × 10¹⁵ GeV, i.e. μ/b ≤ 10⁻²⁶ [C: run 2].
   - A natural μ gives v_T = 2.5 × 10¹⁵ GeV (μ = b) or 1.1 × 10¹⁷ GeV (μ = M̄_Pl) [C: run 2].
   - *Post-referee (M5): these use the canonical M_X = g(a + b). Run 1 had b = 8.8 × 10¹⁴ GeV,
     μ ≤ 1.7 × 10⁻¹¹ GeV and v_T = 1.8 × 10¹⁵ – 9.3 × 10¹⁶ GeV.*
2. **No Higgs boson from T.**
   - The constraint removes T's radial fluctuation. In canonical units, δ|T̂₋| ∝ √(μ/b) δΦ̂ along a 54 singlet, so
     it is slaved to a mode of GUT-scale mass [A].
   - Any share of the electroweak vev that T carries is therefore carried without a Higgs boson.
   - With κ_V within about 5 % of 1 [L], v_T²/v² ≲ 0.1, so μ ≲ 1.2 × 10⁻¹² GeV [C: run 2; run 1 had 1.7 × 10⁻¹²].
3. **T is real.**
   - Its (1,2,2) is one real bidoublet, with κ_u = κ_d. A Yukawa coupling to T gives m_u = m_d family by family [A;
     L: Bajc–Melfo–Senjanović–Vissani 2005 on a real 10_H].
   - Test Y's V1 (no 120) is already POOR with a general 10 [R].

**The number it could produce.** v_T² = 4μb, with μ declared. None.

**Record.** SOL L6, P6 and §5 ("T as a Higgs without a reason for its scale"); Test Y; SPEC J3.

**Screen.**
- R1 passes only with a δ-kinetic term.
- R3's relation is v_T² = 4μb with μ free, so there is nothing to check.
- R5 fails: μ is added, and the hierarchy is put into it.
- K4: λ's value enters only through μ and is absorbed.
- S4: specific to the soldering, but it gives nothing.

**First kill test.** Done here.

**Prior:** under 1 %. **Grade: CLOSED** [R + C]. The record's item now has the vector-like-SU(2) bound and the
missing radial mode.

### B′. The other trace images: a 210 and a 126 ⊕ 126̄ from σ

**Which composites exist** [C, A].
- Lorentz-invariant k-forms on V exist for k = 0, 1, 4, 5 (two), 6, 9 and 10, and for no other k [C].
- Their parities. P and T act identically on V: ρ is quadratic in L, and T = −P [C: run 2]. So each form has one
  parity:

  | form | P = T |
  |---|---|
  | g | even |
  | ω₄ | odd |
  | the two 5-forms | one odd (ω₄ ∧ g), one even (ω₅ in Λ⁵V₀) |
  | the 6-form ω₆ = ω₅ ∧ g | even |
  | k = 9, 10 | odd |

  *Post-referee (29 Oct; M2): corrected. The first version read the 5-forms as "P-odd, T-even". For a 2-dimensional
  invariant space, run 1 printed the P eigenvalues and then the T eigenvalues, not one pair per form. Under the full
  O(1,3), only g, ω₆, one 5-form and the constant survive.*

- Under σ they give Lorentz-scalar composites in Λ^kE [A]:
  - 10 (k = 1);
  - 210 (k = 4 and 6, using Λ⁶E ≅ Λ⁴E through the internal Hodge star);
  - 126 ⊕ 126̄ (k = 5).
- These are the **linear** images Λ^kσ(ω). There are none at k = 2 or 3, so there is no linear 45 or 120 image. With
  Φ's 1 + 54, the linear images are the representations of the minimal supersymmetric model and of the 54-based
  variants.
- **Products of physical composites give more** [R: referee r2; A].
  - Once T or a k-form image is physical (the extensions B and B′ themselves), T ∧ ΦT lies in Λ²E = 45.
  - T ∧ ΦT ∧ Φ²T and i_TΩ₄ lie in Λ³E = 120.
  - General Young symmetries give further representations [I].
  - At a PS vacuum with T₊ = 0, T ∧ ΦT = 0, and its first variation has no so(6) component. So this composite supplies
    no (15,1,1) at linear order.
- *Post-referee (29 Oct; M3, m4): corrected. The first version said these were "the only Lorentz-scalar composites",
  "never a 45 or a 120", and "exactly the Higgs representations of the renormalisable minimal SO(10) models". It added
  an [I] rhyme with K3's one-family "no 120" rule, which is dropped. The minimal non-supersymmetric model is usually
  10 + 126 + 45 [L, memory].*

**What each composite does** [A].
- In the minimal theory each one is redundancy: O(6,4) has no invariant k-form for 0 < k < 10.
- Made dynamical, each one:
  - is never zero, since Λ^kσ is invertible;
  - has a Φ-norm fixed by an identity like L6's: ⟨σω, σω⟩ over Λ^kΦ⁻¹ equals ⟨ω, ω⟩ over Λ^kG;
  - breaks PS (argument below);
  - has a scale set by a free normalisation, as T does.

**Why each one breaks PS** [A].
- ω₄, the 5-forms and ω₆ are indecomposable. V has no Lorentz-invariant subspaces except ⟨g⟩ and the traceless V₀,
  so an invariant decomposable k-form needs k = 1 or 9.
- Their images under σ are therefore indecomposable.
- PS's invariant 4-forms and 6-forms on E are the decomposable vol(E₋) and vol(E₊), and PS has no invariant
  5-forms.

**The number it could produce.** None, as for T. Not checked: whether the forced 210 or 126 values can preserve
colour, or land on the SM.

**Bearing on the record.**
- SOL §6 L2's "the soldered theory has no (15,1,1)" holds for the minimal theory and for every polynomial in Φ. In the
  minimal theory everything is a function of Φ, and there is no covariant map Sym²E → 45.
- A 210 linear image would carry a (15,1,1), but only in an extension with reduced redundancy and the scale problem
  above. Check L's L3-type tuning would still apply to its mass.
- The orientation of the 126 composite would bear on the vacuum bit, which is outside this note.
  - *15 Nov (Scoping EMJ, refereed): answered for solderings aligned with an observer u (σ maps V±(u) onto E±, Φ
    PS-symmetric).*
    - *The 126 composite's Majorana-block part, its (10,1,3) + (6,1,1) part on C⁸, is then invariant under the
      observer's rotations SO(3)_u, which act on C⁸ as spin 2 + spin 1.*
    - *The invariants form a 2-dimensional space: the Sp(4) sextet in the (6,1,1) and one (10,1,3) singlet. Its elements
      have rank 8, 5 or 3, never 1. So the composite is never D5.*
    - *An SU(3)_c-invariant Majorana block has rank ≤ 2, so the composite always breaks colour. This answers the colour
      question above (l.413-414) for this case.*
    - *Rank 8 holds for each of the two Lorentz-invariant 5-forms alone, at every φ₋/φ₊. A real mixture of the two
      reaches rank 3 at φ₋/φ₊ = 2 ∓ √3.*
    - *For a soldering aligned with no observer nothing constrains the block. A sampled 24-parameter search found rank 8
      generically and no approach to rank one (not a proof).*

**Grade: CLOSED as a source of numbers** [C + A + R]. A proposed qualification of SOL §6 L2 is in §5.

### C1. The matching couplings: what f(P₊, P₋) allows, and whether the soldering fixes c′

**What the audit found** [R: `../proton_decay_audit_2026-10-29/NOTE.md` §4 link 3.3, §7 option 1; finished while this
note was being written, used here and not redone].
- On the sector, Φ ∝ 1 is excluded, so SO(10) is never restored.
- The term −(1/4g₀²) Tr[F(1 + c′ sign Φ)F] has these properties:
  - it is gauge-invariant, a Lorentz scalar and D-even;
  - it is dimension 4;
  - it is healthy for |c′| < 1.
- c′ = 0.018–0.031 puts K0–K3 at M_*. So M_U is not predicted.
- The Planck-suppressed dimension-5 version needs c ≈ 12 (K2) at M̄_Pl (its D1). The κ ≈ 47 in `snc_checks.py` is the
  same estimate in another normalisation, with the uncorrected M_*, and is superseded.
- The audit's prior that anything in the programme fixes c′: under 5 %. Its proposed cheap test: write the most
  general f(P₊, P₋), and ask whether anything fixes the ratio of the two block scales. This section runs that test.

**The general form** [A, C].
- At a PS vacuum, a D-even, PS-invariant quadratic form on so(10) = (15,1,1) ⊕ (1,3,1) ⊕ (1,1,3) ⊕ (6,2,2) has three
  coefficients:
  - f₆ on so(6);
  - f₄ on so(4);
  - f_X on the 24 X-type generators.
- A basis built from Φ: Tr(FP₊FP₊), Tr(FP₋FP₋) and Tr(FP₊FP₋).
- Block coefficients, relative to tr(FᵀF), at Φ₀ = diag(1.3·1₆, −0.7·1₄) [C]:

  | form | so(6) | so(4) | X |
  |---|---|---|---|
  | tr(FᵀF), SO(10)-universal | 1 | 1 | 1 |
  | tr(FᵀΦ⁻¹FΦ), the transported DeWitt structure | 1 | 1 | −(a/b + b/a)/2 = −1.198 |
  | tr(Fᵀ sign Φ F), the c′ term | 1 | −1 | 0 |
  | tr(Fᵀ sign Φ F sign Φ), the β term | 1 | 1 | −1 |
  | tr(Fᵀ\|Φ\|F) | a | b | (a + b)/2 |

- c′ = (f₆ − f₄)/(f₆ + f₄) moves the matching scale. f_X/f̄, with f̄ = (f₆ + f₄)/2, sets the X couplings.

**Lemma: the DeWitt structure fixes c′ = 0, and only that** [A, C].
- **Invariance.** Take a gauge kinetic term that is the σ-transport of a fixed form on gl(V), with A = σ⁻¹Fσ. It
  must not depend on the redundancy σ → σM, M ∈ O(V, G), so the form on gl(V) must be O(V, G)-invariant.
- **Only three such forms.** Under O(6,4), gl(V) ≅ V ⊗ V (through G) = ℝ ⊕ Sym²₀V ⊕ Λ²V. The three pieces are
  pairwise inequivalent and absolutely irreducible, so the invariant symmetric forms are three:
  - tr(AB);
  - tr A tr B;
  - tr(G⁻¹AᵀGB).

  Transported, they become tr(F²), 0 and tr(FᵀΦ⁻¹FΦ). Independence of σ₀ versus σ₀M was checked [C].
- **Both nonzero ones give f₆ = f₄** at every PS vacuum, whatever λ [C, table]. So c′ = 0 exactly.
- **So c′ = 0 is the one value the construction singles out.**
  - It is a number, but it needs a declared premise, P-tr: the gauge kinetic form is a transported fixed form.
  - It also returns the matching that the audit finds excluded, more strongly than the record did
    (M_* × 1.14–1.28).
- **c′ ≠ 0 needs a form built from the field-dependent pulled-back metric K = σᵀσ** (in the minimal theory, with the
  full O(6,4) redundancy; *post-referee, m9: in the extensions B and B′, forms built with g or with the k-forms also
  split the blocks, and those extensions are closed for other reasons*).
  - sign Φ corresponds on V to sign(G⁻¹K), a majorant involution of G. |Φ| is likewise built from K.
  - The soldered theory allows both, with free coefficients.
  - |Φ| ties c′ to (a − b)/(a + b), which is itself free.
- **σ's normalisation cannot fix c′.** c′ is dimensionless, and sign Φ is invariant under σ → cσ (§2 A).
- **So nothing in the construction yields c′ ≈ 0.02–0.03** [A, I]. The audit's "under 5 %" stands. For a mechanism
  inside the soldering itself, this note would put it at about 1 %.

**A second free lever: the X vectors' coefficient f_X** [A].
- **The audit's family is a special case.** Its one-term family has f_X = f̄, since the X vectors see
  Tr(T_X sign Φ T_X) = 0. The general f frees f_X, through the β term or through tr(FᵀΦ⁻¹FΦ) itself.
- **With minimal fermion coupling and no S-dependent X mass, proton decay sees only the vev.** In canonical fields
  the X coupling to fermions is g_X = g/√f_X and the X mass is M_X = g_X(a + b). So the four-fermion coefficient is
  g_X²/M_X² = 1/(a + b)². *Post-referee (M4, M5): the qualifier is new. The first version used P4(c)'s
  M_X² = 2g_X²(a + b)², for unnormalised generators.*
- **So τ_p scales as (f_X/f̄)²** at fixed M_U = M_X and fixed α_U (which f̄ sets). The form is healthy while f₆, f₄ and
  f_X are all positive.
- **The transport premise does not fix f_X.** For α tr(FᵀF) + γ tr(FᵀΦ⁻¹FΦ), f_X/f̄ = (α − γ(a/b + b/a)/2)/(α + γ),
  which is free.
  - The factor K2 needs is ×170 in τ_p before the audit's correction, and ×(1.14–1.28)⁴ more after it. That means
    f_X/f̄ ≈ 13–21.
  - This is reached at γ < 0 with |γ|/α ≈ 0.86–0.91, inside health.
- **So P-tr restores the prediction of M_U but not of τ_p.** Only the narrower premise, the transport of tr(AB) alone
  (the SO(10)-universal term), restores both, and then the constructions tested are EXCLUDED.
  - *Post-referee (M4): that last sentence needs more. The narrower premise restores τ_p only together with minimal
    fermion coupling and no S-dependent X mass. In practice that is the renormalisable premise (next block).*
- *Post-referee (m2): with the audit's M_*, K2 needs f_X/f̄ = 17.4–20.3, and K1 and K3 need 31–44 [R: referee r3; the
  audit's referee agrees]. The figure |γ|/α ≈ 0.86–0.91 assumes a = b; at a/b = 1.86 it is 0.85–0.90.*
- *Post-referee (m5): such values are inside health only in the positivity sense.*
  - *The X couplings to the PS gauge fields are then far from their Yang–Mills values. The magnetic-moment
    coefficient is f̄/f_X ≈ 0.05–0.06 against 1, and the X⁴ term is scaled by (f̄/f_X)².*
  - *The sign Φ operators are realised non-linearly, with Goldstone couplings of order 1/(a + b). So "dimension 4" is
    formal, and the EFT cutoff is of order 4π(a + b).*

**The other X-sector operators** (post-referee, 29 Oct; M4) [A; R: referee r6].
- S = sign Φ admits four operators of dimension 4 on the sector. They are the gauged Gr(6,10) sigma model's:

  | operator | what it does |
  |---|---|
  | c′ Tr(F S F) | splits f₆ from f₄ |
  | the β term Tr(F S F S) | sets f_X |
  | κ J^μ·(S D_μS), with J the SO(10) current of the 16s | rescales the X–fermion vertex at fixed f_X |
  | v_S² tr((DS)ᵀDS), Stueckelberg-type | moves M_X off g(a + b) at fixed vev |

- What the last two do at the vacuum:
  - S DS is antisymmetric, vanishes on the PS gauge fields, and equals −2X_μ on the X block. The operator is D-even.
  - The Stueckelberg term equals 4 tr(XᵀX) on the vacuum and 0 on the PS fields.
- At fixed M_U and α_U, τ_p ∝ (f_X/f̄)²/(1 + κ)⁴.
- The redefinition A → A + ε S DS trades κ and v_S against f_X and the X mass from Φ's kinetic term. For τ_p at fixed
  M_U they are therefore one more free direction, degenerate with f_X.
- Neither P-tr nor the narrower premise constrains them.

**Summary of the entry.**
- **The number it could produce:** c′ = 0 under P-tr, which returns the excluded matching. Nothing else.
- **Record:**
  - the audit's links 3.2–3.3 and option 1;
  - SOL L5 (health), L7 (the retraction) and §3.3 (the barrier, a non-polynomial term the record already uses);
  - the CM test (row 5 of the gauge-bundle table), where "g4 = gL = gR only with the minimal Tr(FMFM) choice (CCWZ)".
- **Screen:**
  - R5 fails: c′, f_X and κ each add an input (post-referee: κ and the Stueckelberg term added). P-tr removes c′, but
    f_X and κ remain.
  - S4: in an ordinary SO(10) with a 54 these terms have dimension 5 or 6, since Φ = 0 is in field space. Only on the
    soldered sector are they dimension 4. So the soldering is what makes them unsuppressed: it removes predictions
    rather than adding them [I].
- **First kill test:** done here (the lemma and the table).
- **Prior** for a number: about 1 %.
- **Grade: CLOSED as a source of numbers.** Whether to adopt P-tr, or its narrower form, is the author's call (§4).

### C2. The loop-fixed 54 remnants as a threshold, and a tree-level sum rule

**The loop-fixed remnants** [C].
- With SOL L3's one-loop masses, the 20′ sits at 0.158 M_X and the (1,3,3) at 0.194 M_X (g = 0.574).
- M_U rises by a factor 1.12 and τ_p by about 1.6, so M_U/M_* = 0.34.
  - *Post-referee (m1): 0.34 used the superseded M_* = 4.7 × 10¹⁵ GeV. With the audit's M_* for K2 (5.65 and
    6.09 × 10¹⁵ GeV), M_U/M_* is 0.28 and 0.26 on the one-loop base, and 0.27 and 0.25 on the two-loop base
    [C: run 2].*
- This lies inside the audit's threshold band of ±30–40 %. Its favourable corner, × 1.65–1.87, needs the (1,3,3)
  heavier than M_X.

**A sum rule** [A, from L3's cubic].
- At every PS vacuum of every quartic SO(10)-invariant potential of the 1 + 54, write P(φ) = 4c₄(φ − a)(φ − r₂)(φ + b).
  Then:
  - m²(20′,1,1) = P′(a) = 4c₄(a + b)(a − r₂);
  - m²(1,3,3) = P′(−b) = 4c₄(a + b)(b + r₂).
- Their sum is 4c₄(a + b)² = (4c₄/g²) M_X², whatever r₂ is.
- So one of the two remnants has m² ≥ (2c₄/g²) M_X².
- **The audit's favourable corner** puts the 20′ at M_X/5 and the (1,3,3) at 5 M_X. It therefore needs
  c₄ = 25.04 g²/4 ≈ 2.06–2.11, inside the perturbative ceiling (c₄ ≲ π).
- **It also needs the middle root placed at (a − r₂)/(a + b) = 1/626** [C: run 2]. That placement is the corner's real
  cost.
- *Post-referee (M5): corrected to the canonical M_X = g(a + b). The first version used P4(c)'s 2g²(a + b)², and read
  "c₄ ≥ 12.5 g² ≈ 4, near the ceiling".*
- *Post-referee (S5): the scope of the rule.*
  - *With SOL §3.3's barrier, V → V − β log|det Φ|, the rule becomes
    m²(20′) + m²(1,3,3) = (a + b)²[4c₄ + β/(ab)²] [A; R: referee r4, to about 10⁻⁶].*
  - *With the barrier, L3's requirement c₄ > 0 also lapses, since §3.3 finds a vacuum for every potential.*
  - *So "L3 requires c₄ > 0", here and in D, is a statement without the barrier. That is consistent with the
    renormalisable premise, which removes the barrier too.*

**Prior:** about 0. **Grade: CLOSED as a rescue** [C]. The sum rule is a constraint on the threshold corners [A].

### D. Total asymptotic freedom, or reduction of couplings, in the SO(10) phase

**The numbers it could produce.** The dimensionless couplings at M_U, as fixed ratios to g_U along the UV-safe
trajectories:
- the 54's five quartic ratios, which turn C2's sum rule into a number;
- upper bounds y ≤ √r* g from the UV-repulsive Yukawa fixed ratios;
- then M_t, M_h and λ_s through the record's engines.

**What it needs.**
- Trajectories that are asymptotically free in every coupling, for the soldered content: 3 × 16 + (1 + 54) + 126 + 10,
  possibly with a 120 or a 210.
- A premise for the gravity sector.
  - Asymptotic freedom up to infinite energy needs a UV gravity. R6 applies, and the QG scoping's agravity point
    f₀ = f₂ would be a λ test.
  - So the minimal statement is a boundary condition: the couplings lie on the fixed flows at M̄_Pl, with gravity an
    effective theory below it.

**What it costs** [I].
- Total asymptotic freedom is a renormalisable premise. It removes C1's sign Φ terms at tree level, so c′ and f_X
  become calculable thresholds.
- M_U and τ_p are then predicted again, and with the bundle-consistent content they are EXCLUDED (14D B2, more
  strongly after the audit).
- Viability then needs one of:
  - the tuned extras: SOL §6, 1 in 90; the audit, 1 in 400 or no window;
  - the audit's organised spectrum: its option 2, prior about 10 %.

  So the numbers would belong to a theory at the proton-decay edge at best.

**Record.**
- NC §2.1 and OA §2 close total asymptotic freedom for the Pati–Salam phase and along the G_3221 line: the SU(2)s are
  not asymptotically free with the triplet carrier.
- An SO(10) phase above M_U is covered by neither. There b₀ = +11.3 [C], and +2.0 with a complex 120 or a real 210.
  *Post-referee (m3): a real 120 gives +6.7, and a real 120 with a 210 gives −2.7 [C: run 2].*
- FD §9.2: rows 5 and 6 (asymptotic safety, MPP) are closed; row 7 (reduction of couplings) is closed for the top only.
  - *Post-referee (S6): corrected. Row 5 is gravitational asymptotic safety with the MPP: closed (tested) or generic.*
  - *Row 6 is gauge–Yukawa asymptotic safety, which FD lists as "the survivor". OA §0 item 3 regraded it "closed for
    the content tested; untested at the full (10,1,3), low prior", and BP §9.3 lists it among OA §5's untested gaps.*
  - *Its SO(10)-phase analogue is not screened; see F and §4.*
- The Planck tests P/Q/VA, Test M with T4, T3A, P′ and Q-Λ. Boundary-condition numbers have been fragile and mostly
  dead on λ_s or M_t. In T3A the fixed-point Yukawa coupling came out small and λ_s(m_R) < 0.

**Screen.**

| item | verdict |
|---|---|
| K2 | carries it: no new fermions, tensor bosons only |
| K1 | the SO(10) completion gives up the separated reading (J7: Hyper-K) |
| R1 | passes |
| R2 | does not apply |
| R3 | the fixed ratios are the relations to check: that is the test |
| R4 / S4 | compared with an ordinary SO(10) + 54 with total asymptotic freedom, the soldering adds only the (6,4) sector, PS forcing and c₄ > 0, so it is largely generic |
| R5 | clause 1 can pass, if the trajectories are isolated |
| R6 | as stated above |
| N8 | its AF clause is written for Pati–Salam content |
| N1–N7 | the 126's quartics would be fixed too, so this route bears on the vacuum bit. That is outside this note, and the search is closed; flagged for the author. Test SO10S (sibling, frozen 29 Oct) asks whether SO(10) relations at the breaking scale fix η_eff's sign. These fixed flows would add fixed ratios to those relations; the two are not combined here |

*Post-referee (29 Oct; S2). Four screen rows were wrong.*
- *K1 fails as worded, for every route in this note (§3).*
- *R2 applies to the 126 part: its quartic fixed ratios contain fermion boxes in the running, which is Trap 2's named
  case.*
- *R5: both clauses decide (SPEC R5, 28 Oct note), and clause 2 fails by the S4 row. So even before M1 the grade was
  OPEN-GENERIC at best, not OPEN.*
- *R6: under R6 and the closed λ line the route reduces to a boundary condition at M̄_Pl. That is a declared premise of
  the P/Q/VA/M type. So "fix dimensionless couplings without declaring them" (§0, §4 of the first version) is
  withdrawn.*

**First kill test** (not run; a day at most).
- The 54 sector's one-loop fixed flows, over the five quartics p₄, p₁p₃, p₂², p₁²p₂ and p₁⁴. Kill if no UV-safe
  trajectory has c₄(M_U) > 0: L3 then leaves no soldered vacuum.
- Then the 10 and 126 Yukawa fixed ratios. Kill if y_t(M_U) ≈ 0.46 exceeds √r* g_U. *(Post-referee, m10: 0.46 is the
  m_R value. This is moot after M1.)*

**Result** (post-referee, 29 Oct; M1) [C: referee r5; verified independently in `working/snc_taf54_check.py`].
**The card fires before it starts: there is no UV-safe trajectory at all.**
- **The betas.** For the real traceless 54 with V = (l₁/4)(trΦ²)² + (l₂/4)trΦ⁴:
  - 16π²β₁ = 124 l₁² + 44.8 l₁l₂ + 3.18 l₂² − 120 g²l₁ + 18 g⁴;
  - 16π²β₂ = 24 l₁l₂ + 25.4 l₂² − 120 g²l₂ + 60 g⁴.
- **How the check was made.** The betas come from the Landau-gauge form 16π²β_V = ½ Tr V″² + (3/2) Tr M_V⁴ − 12g²C₂V,
  with C₂(54) = 10. The independent fit reproduces every coefficient to 10⁻¹⁵. Its SU(2)-doublet control gives 24, −9
  and 9/8.
- **Fixed flows.** These need F_i = β̂_i + 2b₀r_i = 0, with l_i = r_i g². Real solutions exist only for b₀ ≤ −2.187
  (exact resultant). The soldered content has b₀ = 34/3; with T it is 67/6, and with a complex 120 or a real 210 it is 2.
- **Independence of the rest of the theory.**
  - Portals to any other scalar (the 126, the 10, the singlet, with cubic portals included) add positive-semidefinite
    terms to the β of the 54 directions.
  - The 54 has no Yukawa coupling, and its anomalous dimension is gauge-only.
  - So a fixed flow needs F₁ + xF₂ ≤ 0 for every x = trΦ⁴/(trΦ²)² in [1/10, 73/90].
  - The best case is +13.3 at b₀ = 34/3, +4.3 at b₀ = 2 and +2.3 at b₀ = 0 (both checks agree).
- **So no asymptotically free trajectory exists.** Reduction of couplings in an asymptotically free content uses the
  same one-loop equations and fails too.
- **The singlet's quartics** cannot be asymptotically free unless they vanish: the singlet has no gauge charge and no
  Yukawa coupling.
- **Two loops do not rescue it** [I]. A gap of +2 to +13 in units of g⁴/16π² at the fixed-ratio scale is not closed
  by terms suppressed by a further g²/16π².

**What remains** (model building or low prior).
- (i) A Yukawa coupling of the 54 to new fermions.
  - Strict K2 needs spinorial fermions. The smallest whose bilinears contain a 54 is the 144.
  - One Weyl 144 gives b₀ = −11.3 [C: run 2], so asymptotic freedom is lost.
- (ii) A declared reduction-of-couplings boundary condition, in a content that is not asymptotically free (b₀ ≤ −2.19).
  Examples: −7.3 with a complex 120 and a 210; −2.7 with a real 120 and a 210. It has no UV-safety rationale, and it is
  a declared premise.
- (iii) Gauge–Yukawa asymptotic safety in the SO(10) phase (FD §9.2 row 6; see F and §4). Low prior.

*The priors table of the first version (30 / 10 / 3 / 1 %) is withdrawn.*

**Grade: CLOSED at one loop** (one-loop algebra; referee r5; verified here). Residue (i)–(iii). The residual
reduction-of-couplings premise is MODEL-BUILDING.
*(First version: "OPEN (untested; a gap in N8's scope), with a low prior".)*

### E. The barrier from the measure

**The Jacobian** [A]. dσ = |det Φ|^(−1/2) dΦ dμ_O(6,4). This is the Wishart-type Jacobian. By homogeneity,
n² = n(n + 1) + 2nα, so α = −½.

**What it implies.**
- A flat ultralocal measure for σ adds +½ δ⁴(0) log|det Φ| to V_eff.
- That is an anti-barrier: it favours degeneration.
- It vanishes in dimensional regularisation, and a density weight |det σ|^w in the measure changes it at will.

So SOL §3.3's barrier coefficient takes no fixed value from the soldering.

*Post-referee (m8): homogeneity fixes the exponent only once the Jacobian is known to be a power of |det Φ|. That
follows from GL(E)-equivariance, which acts transitively on each sector.*

**Grade: CLOSED** [A].

### F. Closed by the record (one line each)

| route | why closed |
|---|---|
| SO(10) Yukawa relations | Test Y's P-Y is the Spin(10)-factorised Yukawa tensor: PASS-BROAD, which predicts nothing; the minimal V1 is POOR [R] |
| Composite or induced gauge couplings (a tetrad postulate for σ, or 1/g² ∝ ⟨Φ⟩²/Λ²) | NG-G1 (Lorentzian naturality); Test HLS DEAD; Sakharov induction DEAD (BP §1.4) [R] |
| Gravi-GUT coupling relations ((11,3), MacDowell–Mansouri compensators) | rows 4 and 14 of the gauge-bundle table; the double-copy scoping's A4 is CLOSED-BY-RECORD [R] |
| Φ as inflaton (the barrier, or ξR tr Φ²) | generic GUT-Higgs inflation (J9; COS; Test QG-I), so not a source of numbers [R, I] |
| τ_p itself | the audit's subject [R] |
| Gauge–Yukawa asymptotic safety in the SO(10) phase (post-referee, S6) | FD §9.2 row 6, as OA regraded it (closed for the content tested; untested at the full (10,1,3); low prior). The SO(10)-phase analogue is not screened. 16 × 16 = 10 + 120 + 126 holds no gauge-singlet Yukawa source, and SPS-0's no-gauge-fixed-point result applies by analogy [I]. Low prior; §4 item 2 |

*Post-referee (29 Oct; S3): why the SO(10) Yukawa relations are not predictions of the soldered theory* [A; R: referee
r7].
- S = sign Φ, inserted on the tensor indices of a Higgs field, gives SO(10)-invariant, D-even operators of
  dimension ≤ 4 on the sector.
- Examples:
  - S^A_B H^B on the 10_H splits the doublet Yukawas from the triplet Yukawas.
  - Two insertions on the 126bar, ψᵀCΓ_{A1..A5}ψ S^{A1}_{B1}S^{A2}_{B2} Δ̄^{B1B2A3A4A5}, split its Yukawa between the
    (15,2,2) (Dirac) and the (10,1,3) (Majorana).
  - The same insertions in Δ†Δ and in the quartics split masses and quartics by PS component.
- Projected back onto the 126, the insertions act as follows:

  | insertion | effect |
  |---|---|
  | one index at a time | the identity: it splits nothing |
  | all five indices | H9N's θ-grading: −1 on (15,2,2), +1 on the rest |
  | two indices | +6 on (6,1,1), 0 on (15,2,2), −2 on (10,1,3) + (10̄,3,1) |

- So SO(10) relations at the breaking scale hold in the soldered completion only under a polynomial premise. Under that
  premise τ_p is excluded (C1, D).
- This bears on the frozen premise of Test SO10S. It is flagged for the author (§5); SO10S is not edited.

## 3. Screen against SPEC and N1–N8 (rebuilt after the referee, 29 Oct)

*Rebuilt after the referee. K1 is now a column (S2(a)). D's row follows M1 and S2(b)–(d), and A′'s row follows S1.*

**What holds for every route.**
- **Strict K2 is kept.** The routes add only tensor bosons and no fermions. Residue (i) would add a 144, which is
  spinorial and admissible.
- **K1 fails as worded,** because every route sits inside an SO(10) completion.
  - K1 asks for the PS connection as an elementary connection on a separate bundle: the separated reading.
  - The record admits the soldered SO(10) only with that reading given up: "They give up the separated reading;
    Hyper-K decides them" (SPEC K2) [R].
- **K3 is unchanged.**

| route | K1 | K4 / λ | R1 | R2 | R3 (relations) | R5 (both clauses) | R6 | S4 | N1–N8 | grade |
|---|---|---|---|---|---|---|---|---|---|---|
| A normalisation | FAIL as worded | any number would be a λ test | — | — | — | — | — | — | — | CLOSED [A, R] |
| A′ Planck anchoring | FAIL | — | — | — | killed by the running under c′ = 0; with c′ ≈ 0.13, τ_p ≳ 10⁴⁴ yr | fails | — | generic | — | CLOSED [C] |
| B (Φ, T) | FAIL | absorbed into μ | needs a δ-kinetic term | — | v_T² = 4μb, μ free | fails | — | specific to the soldering | — | CLOSED [R, C] |
| B′ 210 and 126 images | FAIL | absorbed | needs δ-kinetic terms | — | forced values, free scales | fails | — | specific | the 126 image bears on the bit | CLOSED [C, A] |
| C1 c′, f_X, κ, Stueckelberg | FAIL | — | healthy for f₆, f₄, f_X > 0 | — | none: all free | fails | — | dimension 4 only on the soldered sector | — | CLOSED as a number source [A, C] |
| C2 loop-fixed remnants | FAIL | — | — | — | × 1.12 in M_U | — | — | generic | — | CLOSED as a rescue [C] |
| D asymptotic freedom or reduction of couplings, SO(10) phase | FAIL | — | passes | applies to the 126 part (fermion boxes) | no real fixed flow | clause 2 fails | reduces to a declared boundary condition | largely generic | N8's AF clause extends (§5) | CLOSED at one loop [C] |
| E measure barrier | — | — | — | — | — | — | — | — | — | CLOSED [A] |

## 4. Ranked shortlist, and what to run first (rewritten after the referee, 29 Oct)

*The first version ranked route D first and proposed its card 1 as the first run. M1 closes D at one loop.*

**No route in this note is open.** What is left is declared, model building or low prior.

1. **The premise behind the matching (C1).** This is the author's call; there is nothing to compute.

   | premise | what it predicts |
   |---|---|
   | P-tr | c′ = 0, so M_U is predicted and EXCLUDED. f_X and κ stay free, so τ_p is not predicted |
   | P-tr narrowed to tr(AB) alone, with minimal fermion coupling and no S-dependent X mass (in practice the renormalisable premise) | M_U and τ_p, both EXCLUDED: the record's verdict, made stronger by the audit |
   | neither | a viable theory that predicts nothing observable: the audit's ACCOMMODATING |

2. **Gauge–Yukawa asymptotic safety in the SO(10) phase.**
   - FD §9.2 row 6 lists gauge–Yukawa asymptotic safety as the one untested source of rigidity.
   - OA regraded it: closed for the content tested; untested at the full (10,1,3); low prior.
   - It has not been screened in the SO(10) phase. 16 × 16 holds no gauge-singlet Yukawa source, and SPS-0's
     no-gauge-fixed-point result applies by analogy [I].
   - A first look would take a day: literature, plus b-coefficients for vector-like spinorial fermions admissible
     under strict K2.
   - Prior: low (≲ 2 %).
   - *30 Oct, cross-note: screened since, and CLOSED for the soldered content at one loop
     (`../creative_round_so10_2026-10-29/NOTE.md` §3.1; the cross-note at §0 item 4 (iii)).*
3. **A declared reduction-of-couplings boundary condition** in a content that is not asymptotically free
   (b₀ ≤ −2.19). It is MODEL-BUILDING, of the P/Q/VA/M type, and not recommended.

**Not on the list:** a Yukawa coupling of the 54 to new fermions. A 144 loses asymptotic freedom (b₀ = −11.3).

**The reading** [I]. For the constructions tested:
- every premise that makes the soldered theory predictive returns the excluded τ_p;
- every viable version predicts nothing observable.

**What I would run first.** Nothing.
- If the author wants M1 as a frozen record, rerun the fixed-flow check under a protocol (`working/snc_taf54_check.py`,
  or the referee's r5). It takes about a minute.
- Otherwise, record the C1 lemma, the corrected X-sector statement, the corrected B′ list and the D no-go, and stop.

## 5. Limits, and proposed record lines (not applied; revised after the referee, 29 Oct)

**Limits.**
- **Scope of the arithmetic.** One-loop arithmetic only, on the record's two-loop couplings at m_R.
- **Normalisation.** Canonical: M_X = g(a + b), with T(10) = 1. Run 1 used P4(c)'s 2(a + b)², which belongs to
  unnormalised generators. Run 2 corrects the affected numbers (M5).
- **Superseded numbers.** Run 1's dimension-5 κ (the audit's D1 stands), and its M_* = 4.5–4.9 × 10¹⁵ GeV (the audit's
  corrected M_* stands).
- **Literature,** from memory and not re-read:
  - Bajc–Melfo–Senjanović–Vissani 2005 on a real 10_H;
  - κ_V within about 5 %;
  - the minimal SO(10) Higgs contents (10 + 126 + 45 for the non-supersymmetric model).
- **The k-forms.** Counted on the identity component, with P = T read per form (run 2). Not checked: whether the forced
  210 and 126 values can preserve colour.
- **D's no-go is one loop.** Two-loop terms are suppressed by a further g²/16π², and cannot close a gap of +2 to +13
  in units of g⁴/16π² [I].
- **The sign Φ operators are realised non-linearly.** "Dimension 4" is formal, and the EFT cutoff is of order
  4π(a + b) (m5).
- **The f_X lever.** It needs f_X/f̄ ≈ 17–20 for K2 (31–44 for K1 and K3) with the audit's M_*. The X couplings to the
  PS gauge fields are then far from their Yang–Mills values.

**Proposed record lines** (for the author; none applied).
- **SOL §6 L2.** A dated qualification: "holds for the minimal theory and for every polynomial in Φ. The linear images
  of the Lorentz-invariant 4-, 5- and 6-forms on V give σ-composites in the 210 and the 126 ⊕ 126̄. They are
  redundancy in the minimal theory. Made physical, they carry a (15,1,1) or a (10,1,3), with forced values and free
  scales (`../soldering_numbers_scoping_2026-10-29/NOTE.md` §2 B′)."
- **SOL §5, the do-not-re-propose list.** Extend "T as a Higgs without a reason for its scale" to every trace image
  (10, 210, 126 ⊕ 126̄). Add for T: a natural μ breaks SU(2)_L × SU(2)_R → SU(2)_V at 10¹⁵–10¹⁷ GeV.
- **N8** (BP §9.2, NC §2.1), in the referee's wording: "The AF clause extends to an SO(10) phase containing a 54
  without Yukawa couplings. Its quartics have no real one-loop fixed flow for b₀ > −2.19, whatever portals are
  present. The soldered content has b₀ = 34/3."
- **The audit's option 1.** Its cheap test is answered by C1:
  - P-tr gives c′ = 0 and nothing else;
  - f_X and κ are free levers, with τ_p ∝ (f_X/f̄)²/(1 + κ)⁴ at fixed M_U.
- **A flag for the author** (no edit to Test SO10S). sign Φ insertions also split the 126's Yukawa couplings and
  quartics by PS component (§2 F; referee r7). So "SO(10) relations at M₅₄" hold in the soldered completion only under
  a polynomial premise, and under that premise τ_p is excluded.

## 6. Files

- **Run 1** (kept unchanged):
  - `working/snc_checks.py` (sha256 6af4cce9…);
  - `working/snc_checks_output.txt` (sha256 8f396e7d…).
- **Run 2** (post-referee): `working/snc_checks_run2.py` (c95af1d1…) and `working/snc_checks_run2_output.txt`
  (e0a8e887…).
  - New in it: the canonical M_X; one (P, T) pair per form; the S1 c′; the corner numbers; the extra b₀ cases,
    including a Weyl 144.
  - Parts B, C and D otherwise reproduce run 1.
- **The D check** (post-referee, written without reading the referee's r5):
  - `working/snc_taf54_check.py` (097c10b8…);
  - `working/snc_taf54_check_output.txt` (33dee306…).
- **The referee:** `working/referee.txt`, with `working/referee_checks/` (r0–r7 and their outputs).

## 7. Referee and dispositions (29 Oct)

*An independent referee read §§0–6 together with the script (`working/referee.txt`: 5 MUST-FIX, 6 SHOULD-FIX,
10 MINOR; checks r0–r7).*
- *All items are accepted.*
- *M1 was verified independently (§6).*
- *One wording was adjusted. S2(a) cites a "recorded tension" in OA and SPEC, but that word does not occur there, so
  K1 is cited to SPEC K2's line on the soldered SO(10) instead.*

| item | finding | disposition |
|---|---|---|
| M1 | route D has no real one-loop fixed flow for b₀ > −2.19, whatever the portals | accepted and verified: the same coefficients; threshold −2.1874; min–max +13.29, +4.30 and +2.27. D is CLOSED. §0, §3 and §4 rewritten; the N8 line replaced; residue (i)–(iii) recorded |
| M2 | the 5-forms are one odd and one even (P = T on V) | accepted: §0 and the B′ table corrected; run 2 prints a pair per form |
| M3 | the composite list covers only linear images; products give 45s and 120s | accepted: B′ restricted to linear images; the K3 rhyme dropped; the SOL §6 L2 line worded on linear images |
| M4 | the X–fermion operator J·(S DS) and a Stueckelberg X mass | accepted: C1 lists four X-sector operators, with τ_p ∝ (f_X/f̄)²/(1 + κ)⁴; the narrower premise needs minimal fermion coupling |
| M5 | canonical M_X = g(a + b) | accepted: run 2; B, C2 and the sum rule corrected (c₄ ≈ 2.1, placement 1/626) |
| S1 | A′ is killed only under c′ = 0 | accepted: A′ regraded; the reading becomes "predicts nothing observable" |
| S2 | K1, R2, R5 and R6 for D | accepted: a K1 column in §3; D's screen corrected; "without declaring them" withdrawn |
| S3 | sign Φ insertions split the Yukawas and the 126's quartics | accepted: a note in F, and a flag on SO10S's premise (§5) |
| S4 | the majorant normalisation (Φ² = c²·1) | accepted: added to A; the claim becomes "no normalisation equation fixes a scale" |
| S5 | the sum rule with the barrier; c₄ > 0 holds without it | accepted: notes in C2 and D |
| S6 | FD §9.2 row 6 and OA's regrade; the SO(10)-phase analogue | accepted: citation corrected; a row in F; shortlist item 2 |
| m1 | M_U/M_* with the audit's M_* | 0.28 and 0.26 (one-loop base), 0.27 and 0.25 (two-loop base); run 2 |
| m2 | the f_X/f̄ range | 17.4–20.3 for K2 and 31–44 for K1 and K3; \|γ\|/α = 0.85–0.90 at a/b = 1.86 |
| m3 | the reality of the 120 | named; run 2 adds the real cases |
| m4 | the "minimal models" wording | reworded in B′ |
| m5 | f_X far from Yang–Mills; non-linear realisation | a line in C1 and in §5 |
| m6 | the Gram identities | added to §0 and A |
| m7 | the script's parity printing | fixed in run 2 |
| m8 | E's exponent needs GL(E)-equivariance | added to E |
| m9 | the scope of "c′ ≠ 0 needs K" | scoped to the minimal theory |
| m10 | y_t(M_U) is the m_R value | noted; moot after M1 |
