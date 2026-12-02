# New-session prompt: speculative mechanisms for the CC suppression σ (v94)

Copy everything below the line into a new session.

---

The v94 programme (SM from the bundle Y¹⁴→X⁴ of Lorentzian metrics) has been
reduced to **three irreducibles**: one topological input (the I3 "two
geometries" Z₃ identification), one scale (Λ_det ≈ 7.46×10¹⁴ GeV), and **one
unprotected vacuum knob σ** — the cosmological-constant suppression. Everything
*protected* (topology, 3 generations = disc(E₆), anomalies, flavour textures +
θ_u via Kähler-protection, the slaved scales) is derived. Your job is to
genuinely attempt the **speculative, non-symmetry mechanisms** that could
produce σ, having exhausted the symmetry route.

**Read first (don't redo):** `rem:cc-one-knob` (parts a–d), `rem:cc-poly-vs-full`,
`rem:cc-assessment`, `prop:noncompact-strM2`, `thm:cc-determinant-normalisation`
in the monolith
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(374 pp; build with pdflatex×2; inline thebibliography). Scripts in
`v94/scripts/` (next free number 182). Memory files
`project_gravity_renorm`, `project_continuous_sector`, `project_coupling_verdict`
have the full history. Key scripts already done: 156 (non-compact (7,7) trace),
159 (StrM² curvature), 177 (flavour→G5 transfer), 178 (deck-twisted Casimir),
179 (no-crack adversarial), 180 (Reading-A + one-knob), 181 (certify-irreducible).

**The precise target.** The CC is *determined* (ρ_natural ~ M_KK⁴, both readings,
Reading A = +1761/640·M_KK⁴/(2π²), positive/de Sitter) but ~10⁸⁴ too large. The
residual is a single suppression number
  σ = ρ_obs/ρ_natural ≈ 7×10⁻⁸⁵  (vs M_KK⁴; ≈10⁻¹²³ vs M_Pl⁴),
  exponent S_σ = −ln σ ≈ 194 (vs M_KK) / ≈283 (vs M_Pl).
Script 181 **certified** that σ cannot come from {symmetry (no-crack, 179),
geometric exponentials (S_σ is ~14× the largest geometric action S=57/4=14.25
fixing M_3, no stack of ~14 factors), the scale Λ (sets only large scales)}. The
neutrino scale (the only small derived scale) is checked and does NOT source it
(ρ_obs^{1/4}=2.24 meV is a factor ~4 from √Δm²_sol, no clean relation; lightest
m_3≈0). So a genuine **non-symmetry mechanism** is required — that is what you
are hunting.

**Candidate mechanisms, in rough order of promise:**

1. **(MOST PROMISING — framework-aligned) Sequestering / non-gravitating vacuum
   energy via the relative-determinant structure.** The programme's Λ_det is the
   *relative* determinant; the absolute vacuum energy is precisely the piece
   det_rel *subtracts* (see `project_coupling_verdict`: "CC is the absolute
   piece det_rel subtracts away"; `thm:cc-determinant-normalisation`). If gravity
   couples to the *relative* (renormalized) action, the absolute bulk vacuum
   energy does not gravitate — a global sequestering à la Kaloper–Padilla /
   unimodular gravity / Tseytlin. KEY QUESTIONS: (a) Does the relative-determinant
   construction *imply* a sequestering constraint (a global Lagrange multiplier /
   unimodular measure)? (b) If so, what is the *residual* CC after sequestering,
   and is it parametrically the observed ~meV⁴ (e.g. a one-loop / boundary /
   global-mode remainder), or does it just shift the problem? (c) Is this
   consistent with the framework's own Einstein-equation / O'Neill action
   derivation? Engage Weinberg's no-go (a constant shift of V is unobservable
   only if something absorbs it — identify what). This is the avenue most likely
   to be both real and aligned; spend the most effort here.

2. **Dynamical relaxation via the Morse trace/conformal mode** M_X = √189·Λ (the
   confined R⁺ direction of GL(4,R)/O(3,1), `prop:morse-trace-mass`). Could this
   scalar scan/relax the CC (relaxion/quintessence)? Confront the hard no-gos
   honestly: Weinberg's adjustment no-go (a scalar EOM can't set V′=0 and V=0
   simultaneously without fine-tuning) and Abbott's empty-universe problem. Check
   whether the Morse confinement structure evades or just restates them.

3. **Self-consistent Casimir-driven de Sitter** using the deck-twisted Casimir
   (script 178, C_full ≈ −1377, C_poly = +1761/640, TC(χ₁)=TC(χ₂)). The Casimir
   energy curves the space; look for a self-consistent dS fixed point. The naive
   version lands at the Planck scale — check whether the specific deck/η structure
   (e.g. a near-cancellation between identity and twisted sectors at a special
   radius) changes that.

4. **Vacuum-energy seesaw / double-suppression.** The neutrino got m_ν = m_D²/M_R.
   Is there an analogous structure giving ρ_CC ~ (small)ⁿ/(large)ᵐ? Note S_σ≈194:
   is it ~2×97, or a product of the framework's actions? Demand a *structural*
   reason, not a number match.

5. **Geometric origin of the exponent S_σ≈194 (≈84 orders).** Even *finding* a
   geometric/index quantity of this size (E₈ dim 248, de Sitter entropy, Euler
   characteristics, Coxeter/dimension counts) would be suggestive — but flag
   numerology hard: a number alone is worthless without a mechanism that produces
   e^{−S} with that S.

**Guardrails (important):**
- These are long shots. **Rate each honestly** — most will fail. A clean
  understanding of *why* one fails strengthens the certified-irreducible result;
  that is a real deliverable, not a defeat.
- **Do NOT weaken or overturn** the certified-irreducible result (179/181). The
  certification says σ *requires* a non-symmetry mechanism; you are testing
  whether such a mechanism exists, which is consistent with it. If you think you
  have one, the bar is high: a structural derivation, verify-script, and an
  honest check that it doesn't just relocate the fine-tuning.
- **No numerology.** A coefficient/exponent match is not a mechanism; demand the
  structural reason and the suppression *dynamics*.
- Keep **A/B/C layer discipline** (Layer A rigorous / B conditional / C
  exploratory), the honest forward-vs-anchored-vs-no-go labelling, and write a
  verify-script (print "RESULT: n/m PASS") for every quantitative claim. Build
  the monolith (pdflatex×2, check zero undefined refs) only if something real
  lands; otherwise write a report `v94/CC_SPECULATIVE_MECHANISMS_REPORT.md` and
  update memory.
- The honest default outcome is "no mechanism found; here is precisely why each
  fails" — which sharpens, not solves, the CC. Solving the CC magnitude is the
  universal cosmological-constant problem; treat any apparent success with
  maximum skepticism.

Start with mechanism 1 (sequestering via the relative determinant), since it is
the most framework-aligned and the relative-determinant construction is already
load-bearing in the paper. Report findings and a recommendation before moving
down the list.
