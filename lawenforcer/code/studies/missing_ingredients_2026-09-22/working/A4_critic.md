# A4 -- Completeness critic and verifier (2026-09-22)

ROOT = `<repo>`, SR = `ROOT\spectral_route_2026-09`, PA = `SR\paper_reading_A`.
Inputs: A1_implications.md (complete, 273 l.), A2_walls.md (complete, 386 l.), A3_literature.md (complete, 423 l.). None missing.
Labels: [E] established in the corpus or a seen reference; [I] my inference; [S] speculation. Scratch files written by me:
`scratchpad\missing\a4_lorentz_invariants.py` (+`_output.txt`), `scratchpad\missing\a4_khozani.txt` (text extracted from arXiv:1905.04533).

## 1. Headline

1. **Verification.** Of six load-bearing claims, three are CONFIRMED (Gate 538 suspended but still printed GENERAL; the
   majorization common cause; the Gate 603 scope clause). Three are OVERSTATED: A3's CLE "working route", A3's reading of
   Khozani 2019, and A3's aether "non-dynamical" reading. A3's recommended CLE test has already been run in the corpus, with
   a negative result. Three extra checks: A1's Lorentz-invariant counts are confirmed; A1 F7 (Higgs = conformal mode)
   contradicts the corpus's own join result; A1 F8 (the ghost cure) is already in the corpus.
2. **The biggest miss, shared by all three lenses and by the 22 Sep audit, is inside the corpus.** PA\sec9_dynamics.tex
   eq:positive-potential and thm:eft-vacuum (18 Sep) declare a potential that already contains every ingredient the lenses
   call missing:
   - the Li-regime quartic κ(t² − q), i.e. a negative single trace plus a positive double trace;
   - a dimension-two sextet term η‖S‖²;
   - an alignment/doublet-splitting term;
   - a proof that the global minimum is a single SM-preserving orbit.

   The 22 Sep AUDIT, CANDIDATES and SUMMARY never cite it (grep). So the programme is not missing a vacuum functional. It is
   missing a **principle for three signs**, plus the quantum and hierarchy consistency of that EFT.
3. **The walls are one wall, and it is one sign.** A positive single-trace functional is Schur-convex. Rank one majorizes
   every other spectrum of the same norm, so it is the fixed-norm maximum for every positive cutoff. At a₄ the sign is locked
   to f₀ > 0, the same coefficient that makes the gauge kinetic term positive. Khozani 2019 found the same wall in
   fundamental-H spectral PS. The fix it states is 0 < −λ₁ < λ₂ (after Li 1974), not "add double traces" as A3 paraphrases.
4. **The alignment wall is misframed.** It is the doublet-splitting / top-mass wall (A2 F8, confirmed from PA\sec7_spectral.tex
   l.244-248). My inference: with only the spectral mass structure, the light doublet is the down-type one, so the problem is
   m_t, not charge breaking.
5. **The identified reading (PS acting on the metric's own fibre V) is now excluded three independent ways:**
   - the charged graviton;
   - FRW expansion is colour-charged (A1 F10);
   - GW170817, if the observer is the field that orients the Majorana condensate. With c₁ = 6f_R²/M² and f_R ~ m_R, c₁ ~ 2e-9
     against a bound of 1e-15.

   So the observer and the framed observer are gauge labels of the internal condensate. A1's proposal to reopen candidate 4
   as an aether should not be funded, except in compensator form, which carries no physics.
6. **CLE, A3's #1 route, selects nothing in the PS-breaking sector as computed.** The Majorana-induced Σ is a ghost, so the
   Majorana line is frozen by hand. Besnard-Brouder's Lorentzian Connes-Lott B-L singlet has a healthy |D z|² term, however,
   so the corpus's ghost may be a Krein-convention artefact of reading A. That is the one CLE check worth doing before
   anyone builds on CLE. Their viable window 1.35 ≤ ρ ≤ 1.58 contains the corpus's y_ν/y_t ≈ 1.44.
7. **Genuinely independent missing ingredients after de-duplication:**
   - M1: a principle for the scalar-potential signs, with two parts: (a) the Majorana shape, (b) doublet splitting;
   - M2: scale and hierarchy data (f₀, f₂, m_R/Λ);
   - M3: the family number;
   - M4: flavour;
   - M5, conditional: a soldering principle, needed only if the identified reading is kept.

   The observer is **not** an independent missing ingredient.
8. **Angles no lens covered:**
   - the left-right triplet-potential literature (DGKO 1991) as the direct precedent for the purity sign;
   - the polarisation R as the non-compact analogue of SO(10)'s 54, and the ghost problem of gauging SO(6,4);
   - spacetime parity acting on the fibre as left-right parity;
   - the monopole bound on history-based selection at m_R;
   - sextet phenomenology agreeing with the rank-one lever;
   - a conflict between A3's use of van Nuland-van Suijlekom and CANDIDATES l.45.

## 2. C1 -- spot-verification of the six most load-bearing claims

| # | Claim (lens) | Verdict | Evidence and reason |
|---|---|---|---|
| V1 | Gate 538 "naturality bound" was suspended on 9 Sep but is still printed GENERAL (A2 F10.1) | **CONFIRMED** | `audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` l.37 ("not established as written"), four proof problems, and l.54 "suspend reliance on the broad bound". Yet `SR/notes/status_report.md` l.55 prints "GENERAL. Naturality bound ... Closes every 'the gauge fields come from the metric' route". The gate file still reads "RESULT -- EXIT 1" (`gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md` l.115) with no qualification, and the panel BRIEF repeats it. What survives is the holonomy control (audit l.47-52) and the flat-germ isotropy argument (l.56). |
| V2 | Majorization: rank one is the fixed-norm **global maximum** of any positive-cutoff spectral functional on the composite cone (A2 F3) | **CONFIRMED** (tree/boundary level); **OVERSTATED** as an explanation of the loop walls | `SR/VACUUM_PRIORITIES_2026-09-21.md` l.175-181 gives F''(s) = f(s) ≥ 0 and the spectrum (x⁴, x²y², x²y², y⁴) with sum z². (z², 0, 0, 0) majorizes every non-negative vector with that sum, and tensoring with spec(R†R) preserves ≺. So Karamata gives the global statement in one line. The corpus proved only the local slope at q = 0 (l.184-189). Overreach: the one-loop walls (Stages D-F) are not majorization statements. The loop terms have mixed shape signs (vectors -264, scalars -336 λ², fermions +8 w; `SR/CANDIDATES_2026-09-22.md` l.28-31), and the verdict there is quantitative (-4 against 0). A2 F6 concedes this, but headline 1 and F3's "unification" paragraph read as if majorization covers everything. |
| V3 | CLE is "the unconnected working route": its zero set is the gauge orbit of D_F, so no charge-breaking configuration competes, and the vacuum is "a stable input rather than a wrong output" (A3 F2, headline 2; also A2 F10.3) | **OVERSTATED** (partly WRONG) | `SR/RESULTS_2026-09-17_connes_lott_elsner.md` E4 (l.49): the 16 Σ directions have kinetic metric -4·1, so the Majorana line **must be frozen**. The field space is only the 8-dimensional bidoublet, and the PS→SM (Majorana-shape) question is never posed. A3's "cheapest decisive test" (unfreeze the (10,1,3) line) was therefore already done, with a negative result. Also E6 (l.67): third family, no neutral scalar near 125 GeV at tree level; the verdict (l.71-73) is "not an improvement on the spectral action". What survives: a Lorentzian finite bosonic action exists (E2) and its bidoublet vacuum is the input D_F (E5). New tension, not in any lens: Besnard-Brouder, arXiv:2010.04960 (PRD 103 (2021) 035003; HTML v3 seen), have a Lorentzian Connes-Lott B-L singlet z from the Majorana sector with a **positive** \|D_μ z\|² (their eq. 74, as reported by the fetch). So the corpus's Σ ghost may come from reading A's choice β_tot = β_M⊗χ₊. The join shows that this sign flips between χ₊ and χ₋ (`SR/RESULTS_2026-09-18_join.md` l.9, JN1(b)). |
| V4 | Karimi Khozani 2019 found the spectral PS vacuum fails "because double traces are missing" (A3 F1, headline) | **CONFIRMED with a correction** | arXiv:1905.04533, PDF text (`scratchpad\missing\a4_khozani.txt` l.7, 480-485, 1000). The abstract says the potential "does not provide a suitable vacuum". l.485: "lack of terms such as (Tr(H²))² and Tr(H²)Tr(Σ²) is preventing the potential to have a suitable vacuum". But l.480 gives the working condition as a sign window, 0 < −λ₁ < λ₂ or 0 < λ₁ < −λ₂, citing Li, PRD 9 (1974) 1723. That requires a **negative** single-trace coefficient, exactly A2 F5's (independently derived) condition and exactly the corpus's κ(t² − q) (PA\sec9_dynamics.tex l.151-158). A double trace alone leaves η unchanged (A2 F5 table). A3's paraphrase would send a supplier after the wrong term. The remedy the paper suggests is a real singlet on the diagonal of D (l.1000). |
| V5 | The corpus's own Cartan observer is a c₁-only aether, c₁ = 6f_R²/M², c₃ = 0, so GW170817 (\|c₁₃\| ≤ 1e-15) forces f_R/M ≤ 1.3e-8 and "the observer is non-dynamical in practice" (A3 F8) | **CONFIRMED** (numbers); **OVERSTATED** (reading) | `audits/FOUNDATION_PROPAGATION_OBSTRUCTIONS_2026-09-07.md` l.173-176 (eq. 11, prefactor M²/2), l.215 (c₃ = 0), l.225 (c_T² = 1/(1−c₁−c₃)), l.232 ("not an observational" bound). Arithmetic: f_R ≤ M·(1e-15/6)^½ = 3.1e10 GeV for M = 2.435e18 GeV. A small c₁ means weak gravitational back-reaction, not "non-dynamical". The sharper consequence, which A3 did not draw [I]: if the observer is the field that orients the Majorana condensate (A1 F5/F6), its gradient energy is at least w²\|∂R\|², so f_R ~ w. That gives c₁ ≈ 1.8e-9 (w = m_R = 4.2e13 GeV), 2.5e-7 (5e14) or 5.8e-6 (Λ = 2.4e15), six to nine orders above the bound, unless c₃ = −c₁ is enforced by a symmetry. The Oost-Mukohyama-Wang reference (1802.04303) is A3's; I did not re-fetch it. |
| V6 | Gate 603 excludes only a universal, local, finite-jet observer on the flat germ. Curvature eigendata or matter clocks evade it, so "candidate 4 requires a derived action" is a requirement that can never be met (A2 F11, A1 F5c) | **CONFIRMED** (text); consequence OVERSTATED by A2 | `gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md` l.341-345 (flat-germ argument), l.347-352 ("using a matter clock, or restricting to metrics with nondegenerate curvature eigendata can evade the local no-go, but each is extra structure"), l.493-499 ("declared nonlocal/restricted selector"). The bridge audit l.56 agrees. `SR/CANDIDATES_2026-09-22.md` l.12 does say "Requires a derived action / Not calculable now". So A1's logical point stands. A2's "Ricci timelike eigenvector is a natural observer" supplies n only, and only in non-vacuum regions. FRW is conformally flat (Petrov type O) and isotropic, so neither Ricci nor Weyl supplies the axis u. SM data that depend on the local curvature type are physically unacceptable [I]. The scope clause is real; as a supplier it is not. |

Extra checks (not among the six, but they change how the lenses should be read):
- **A1 F4 (Lorentz-invariant condensates): counts CONFIRMED** by an independent character computation
  (`a4_lorentz_invariants_output.txt`). Invariants in Λ^k V under SO(1,3) / SO(3) for k = 1..5: 1/2, 0/1, 0/2, 1/6, 2/8, with
  2 real invariants in Λ⁵ (the complex 126 line). A1's stabiliser dimensions (18, 3) were not rechecked.
- **A1 F7 ("the physical Higgs boson is the conformal mode"): OVERSTATED against the corpus.** `SR/RESULTS_2026-09-18_join.md`
  l.17 and l.41 state that "the Higgs cannot be a component of the metric": the same directions carry opposite healthy signs
  in the two sectors. Only the abstract representation-theoretic statement survives: a bidoublet vev ∝ 1 breaks
  SU(2)×SU(2) → SU(2)_V and eats three.
- **A1 F8 (Q_E cures the 4B ghost): not new.** JN1(b)-(c) (join l.9, l.33) already has Q_E = \|G\| and a twisted χ₊ trace of
  +32δ, positive on all ten directions. A1's "Higgs mass sign from the DeWitt sign" needs an SO(6,4)-invariant potential while
  the kinetic term is only PS-invariant. Loops will then generate independent PS masses for (6,1,1) and (1,2,2), so the
  relation is not radiatively stable [I]. The EW-scale colour-triplet sextet it implies is phenomenologically dead (A1
  flags this).

## 3. C2 -- What we missed (merged, ranked by how much it changes what to do next)

**1. One wall, one sign, and the corpus already flipped it by hand (A2 F3/F4/F5 + A3 F1 + corpus sec9; the lenses missed the last part).**
- The walls:
  - The tree/boundary vacuum walls (10 Sep rank-two preference, Prop. 2's −2c₂, C3, E6, the Krein sector, Stage H's
    C_R ∝ 1) are one fact: positive single-trace spectral functionals are Schur-convex, so the rank-one SM stratum is the
    fixed-norm maximum.
  - Geometry cannot change this (Lorentz-only holonomy adds multiples of 1).
  - At a₄ the sign is locked to f₀ > 0, the coefficient that makes the Yang-Mills kinetic terms positive.
- The literature: the same wall appears in fundamental-H spectral PS (Khozani 2019) and in NCG SU(5) (Sars 2011, cited
  there). The known fix is Li's regime: a negative single trace dominated by a positive double trace.
- The miss: PA\sec9_dynamics.tex l.147-173 (eq:positive-potential, thm:eft-vacuum) already declares
  λ_H(t−w²)² + κ(t²−q) + η‖S‖² + ρ‖P − v²1 − bR_H‖² + λ_d\|det φ − uv\|². The text itself notes "coefficient −κ for q, in
  contrast to the strict spectral potential". It proves a unique SM-preserving global orbit with a positive Hessian on 68
  directions. PA\sec8_status.tex l.32-37 cites it. `SR/DYNAMICAL_REPAIR_2026-09-18.md` adds a decoupling term and records
  that "a viable full quantum theory has not been obtained".
- Not referenced by `SR/AUDIT_2026-09-22_independent.md`, `SR/CANDIDATES_2026-09-22.md` or `SR/SUMMARY_2026-09-22_return.md`
  (grep), nor by any lens. A2 F7's "untested mass-splitting lever" is in fact present as the declared η‖S‖². What is untested
  is only its *generation* by running.
- Consequence: the next step is not another functional hunt. It is to (i) run the declared EFT in the Stage D/E/F engine
  with spectral boundary values for the gauge and Yukawa couplings, and check that its signs survive from Λ to m_R, and (ii)
  look for a principle that produces κ > 0 (in t² − q form), η > 0 and the ρ-term, and nothing else.
- Also correct the paper's pointer "a multi-trace term" (PA\sec7_spectral.tex l.383; PA\sec8_status.tex l.197) to "a
  negative single-trace (purity) coefficient with a dominant double trace", as sec9 already does.
- Label [E] for the pieces, [I] for the synthesis. Confidence: high. Locators as above.

**2. The alignment wall is the doublet-splitting / top-mass wall, not a Majorana-orientation wall (A2 F8, A1 F6 item 6, PA\sec7_spectral.tex l.214-248).**
- Why the joint scan asks the wrong question: the alignment term 2g_U² sin²θ [Tr(MM†Y_e†Y_e) − Tr(MM†Y_ν†Y_ν)] needs the
  bidoublet vev. At the Majorana epoch that vev is zero, and the PS orbit CP³×S² of the line is a gauge orbit. So the
  static joint scan (68/68 charged slot) is not the relevant question.
- What the paper already says: at the ν_R slot the same quartic gives the up-type doublet +4g_U²w² and the down-type 0, and
  "the charged-slot preference and the heaviness of the doublet coupled to ν_R are one fact" (l.244-248).
- [I, my 2×2 lemma]:
  - Take the mass matrix diag(m² + 4g_U²w², m²) (universal mass plus the spectral split).
  - With no up-down mixing (the tree CLE and spectral potentials have an accidental U(1) that forbids Tr Φ̃†Φ; CLE file l.62-64), a
    single tuning can make only the down-type doublet light.
  - Making the up-type light instead forces m² ≈ −4g_U²w², so the down-type becomes tachyonic at ~m_R.
  - With any mixing, a PSD matrix with one zero eigenvalue has \|κ_u/κ_d\|² = m²/(m² + 4g_U²w²) < 1.
  - So the ν_R vacuum plus the spectral mass structure gives a light Higgs that is mostly down-type, and the top mass needs a
    non-spectral up-doublet term. That term is the ρ-term of sec9 and the "tuned mass" of the 16 Sep step 3.
- Changes next: redo IV-1 sequentially (Majorana fixed at m_R, then the EW potential alone), and report m_t, not the
  charged/neutral slot. Confidence: med-high for the reframing; medium for the lemma (it assumes no other tree-level
  up-down splitting from the (15,2,2)/S direction or the twisted Yukawa, which A1 F9 suggests exists).

**3. The two-reading tension resolves against the identified reading. The observer and the framed observer are gauge labels (A2 F11/F12, A1 F4/F10, A3 F3/F5/F8/F9 + V5).**
- The kinematic core (PS = stabiliser of R_n; the framed observer's J gives the SM; "colour = gravitational half") is stated
  in the identified reading. All dynamics since 14 Sep runs in the separated reading.
- The identified reading now fails three independent tests:
  - (a) the charged graviton (`SR/notes/design_report.md` l.29);
  - (b) every expanding or sheared congruence breaks colour, since V₊ = 3 + 3̄ has no colour singlet (A1 F10, computed);
  - (c) if the frame that orients the condensate is a spacetime field, GW170817 excludes it by six to nine orders (V5).
- A locking template (A3 F9) cannot rescue boosts: PS contains the image of the rotations only (A1 F2: rotations in ps,
  boosts not). So at most isotropy survives in a diagonal. The spatial axis u still breaks rotations unless it is purely
  internal [I].
- Hence, in the only consistent reading, n and u are gauge labels of the internal condensate (A2 F11; A3 F5's compensator
  is just the ordinary Higgs mechanism of gauged PS). The kinematic core is a type-matching selection rule, as Fact 2 says.
- Changes next:
  - do not reopen candidate 4 as an Einstein-aether/twisting observer (contra A1 F5: its vorticity axis is additionally
    bounded by cosmic isotropy, UNVERIFIED numbers);
  - rewrite the framed-observer claims as statements about the condensate's stabiliser;
  - A1's bookkeeping (F1-F3, F6) then has no dynamical content, though it tidies the input list.
- Confidence: high for (a)-(b), med-high for (c).

**4. Standing overclaims and process failures (A2 F10, F13; V1).**
- Gate 538 is printed GENERAL after its suspension (V1).
- "Every route inside the construction is exhausted" overlooks the corpus's own sec9 EFT (item 1), a signed or Krein-weighted
  trace (A2 F4 V1), and section-gradient couplings (A2 F10.5).
- The convexity obstruction was proved three times without cross-reference: `audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md`
  l.176-183; VACUUM_PRIORITIES C3; audit E6.
- The 10 Sep warning about heat-kernel truncation vacua was re-violated on 16-21 Sep (E1).
- Pre-registered criteria were all fixed-norm quartic shapes.
- Changes next: correct `SR/notes/status_report.md` l.55, the Gate 538 RESULT and the panel BRIEF; keep a wall registry
  keyed by hypothesis set (A2 F2 is a good template); require an "interpretive or computational?" check before attacking a
  wall. Confidence: high.

**5. Which quantum field space is physical decides whether a sextet mass alone suffices (A2 F7 + my correction).**
- On the composite cone, H = zzᵀ with z ∈ C⁴⊗C². The (6,1) component of z⊗z is the set of 2×2 minors of z, which vanish
  exactly at rank one. So a large positive sextet mass pins the cone at rank one, whatever the quartic shape: this is sec9's
  η‖S‖² [I, consistent with A2's script and with the thm:eft-vacuum proof].
- In the linear arena Sym²(C⁸) the decuplet (10,1,3) has its own spread (rank ≥ 2) directions. Majorization applies to
  Δ†Δ within the decuplet, and Stage D's runaway is along the "maximally spread decuplet"
  (`SR/RESULTS_2026-09-22_coupled_running.md` l.113, l.124).
- So A2's claim that the mass-splitting lever could overturn the "no crossing" verdicts holds for the cone (E/F), not for
  Stage D. The linear decuplet still needs the Li sign. Generating the split by running is small in a mass-independent
  scheme: Δγ ≈ 3.4/16π² per e-fold, about 10% of m² over 5 e-folds, against A2's own balance condition c Δm² ≳ 2\|m²\| [I].
  In a cutoff scheme it is scheme-dependent.
- Changes next: decide composite versus linear before running the EFT. Confidence: medium.

**6. CLE: the relevant miss is a sign discrepancy with Besnard-Brouder, not a ready route (A3 F2, V3).**
- Check whether the Σ ghost survives with the Krein structure that Besnard-Brouder use (their Majorana-type singlet is
  healthy).
- If the ghost is an artefact of β_tot = β_M⊗χ₊, CLE becomes a non-Schur-convex functional (a norm-square of the curvature
  modulo junk) with a dynamical Majorana sector, and its zero set on the full field space becomes the question.
- Besnard-Brouder's window 1.35 ≤ ρ ≤ 1.58 contains the corpus's y_ν3 = 1.44 y_t (PA\sec7_spectral.tex l.232; memory
  step 3, x ≈ 2.07). That is convergence on the known σ-singlet mechanism, not a derivation.
- Confidence: medium (the PS junk structure may differ).

**7. Routes cheaply closed by the literature lens (A3 F6, F11, F12): record them so they are not retried.**
- (a) Asymptotic safety cannot make rank one the minimum. I confirm the arithmetic from CANDIDATES l.28-31: α* > 0 needs
  w > 49.5 g⁴ and η* > 0 needs w < 33 g⁴. It also fails at a Gaussian gauge fixed point g* = 0 (η* = −8w/(32π² f) < 0) [I].
  The result is conditional on f > 0 (the predictive case) and on index-blind gravity.
- (b) The CCvS entropy cutoff h: f₀ = ln 2, so g²(Λ) = π²/(2 ln 2) = 7.1 against 0.28. Arithmetic confirmed; the h formula
  is A3's reading of 1809.02944.
- (c) Out(D₅) = Z₂: no triality on so(6,4) (standard).
- Confidence: med-high.

**8. The Goldstone-coset (CCWZ) framing is a literature anchor, not new content (A3 F3).**
- GL(4)/SO(1,3) as the Isham-Salam-Strathdee / Borisov-Ogievetsky coset explains Fact 1, the holonomy control and Stage H in
  one sentence, and names the only structural escape (enlarge G so that its isotropy contains the internal group: gravi-GUT,
  K(E10)).
- A3's "none of this is in the corpus" is true of the references only. The content is design_report Fact 1 (l.27) and the
  bridge audit l.47-52.
- Changes next: paper framing only. Confidence: high.

**9. A1's frame-data results are correct arithmetic of limited consequence (A1 F2, F3, F6, F9).**
- The isotropy-compatible J′ with tr_C L_u = 0 is simple sign counting. I reproduce it analytically: the helicity signs
  (s₁, s₂, s₃) on the (2, 1, 1) planes give tr = 2s₁ + s₂ + s₃ = 0 only for (+,−,−) or (−,+,+); 32 structures, 8 per class,
  2 traceless.
- A1 reads it as restoring "L_u = −Q_em + colour Cartan". That relies on identifying the U(1) on C³⊕C² with −Y (spinor-level
  check still owed).
- Meaningful only in the identified reading (item 3). Useful for repairing the withdrawn FO4 formula in the paper.
- Confidence: high (arithmetic), low (physics).

## 4. C3 -- What we are missing: independent ingredients and the specification a supplier must meet

De-duplication:
- The observer (n, u), the Wick rotation, λ = −½, J, the Majorana slot and "which doublet is light" are either gauge labels
  in the separated reading (item 3) or parts of M1b.
- S3-LOR / S5-BVOPEN are not blocking: a Lorentzian finite bosonic action exists (CLE E2), D_E = χ₋D_L handles the fermions,
  and the spacetime part is ordinary Euclidean spectral action or EH. They stay open mathematics, not missing physics.

**M1. A principle for the signs of the scalar potential** (the only ingredient that all Phase II-IV walls reduce to). Two
independently testable components:
- (a) Majorana-shape sign: κ > 0 in κ(t² − q), plus a positive sextet mass on the cone.
- (b) Doublet-splitting sign: an up-doublet term that beats +4g_U²w².

*Must produce:*
- (a) On the full 40-coordinate seed and on the linear Sym²(C⁸) arena plus the complex bidoublet, the global minimum at
  m_R is the rank-one ν_R orbit (connected stabiliser SU(3)×U(1)_Q after EW breaking, as in thm:eft-vacuum).
- (b) Below m_R, a light doublet with an O(1) top Yukawa, U(1)_em unbroken, and the other doublet non-tachyonic.

*Hypotheses it must violate or evade:*
- the single-trace theorem and the Schur-convexity behind it, i.e. at least one of: (H1) a single Laplace-type operator,
  (H3) a positive convex weight, (H5) the ordinary positive trace on H_F (A2 F4);
- the f₀ lock: it must not flip the gauge kinetic sign;
- the Lorentz-only holonomy / C_R ∝ 1 result: the sign cannot come from fibre curvature, so any geometric source must use
  section gradients (spacetime curvature, nonmetricity) or a second operator.

Irrelevant to M1: the naturality bound, no-natural-observer, and rank-free families.

*Success:*
- the sec9 signs emerge with fewer free parameters than the declared EFT (λ_H, κ, η, ρ, λ_d, plus the hierarchy);
- at least one of κ/λ_H, η/w², ρ, m_H or m_t becomes a prediction;
- the signs survive one-loop running from Λ to m_R in the existing engine, with no ghost (the CLE lesson) and no
  unboundedness before m_R.

*Failure:* it needs as many signed parameters as the EFT (then it is a re-description of "vacuum = input"), it introduces a
ghost, or its signs flip under running.

*Candidate suppliers, cheapest first:*
- the declared EFT itself with spectral boundary data (this tests quantum consistency, not origin);
- a signed or Krein-weighted trace Tr(ε F(D†D)), or a two-operator functional: read off (α, η, κ) on the cone (A2 F4);
- CLE with a dynamical Majorana line, if V3's convention check removes the ghost;
- non-perturbative or Dirac-ensemble measures: both point the wrong way on first estimates (A2 F6 MAC; A3 F13).

**M2. Scale and hierarchy data.**
- *Must produce:*
  - f₀ giving g²(Λ) ≈ 0.28 (f₀ ≈ 17.6);
  - m_R/Λ of order 1e-2 without tuning;
  - either the EW hierarchy or an honest statement that it is tuned, as in every spectral SM.
- *Must evade:* the CCvS entropy value f₀ = ln 2 (fails by ~25×); the "tuned −(2f₂/f₀)Λ²" assumption (CANDIDATES l.15).
- *Success:* one number predicted.
- *Failure:* all three remain inputs.
- Shared with the whole spectral literature; low marginal value for v94.

**M3. The family number.**
- *Must produce:* N = 3 without an integer input.
- *Must violate:* the hypotheses of the rank-free theorem (standard operator-algebraic and index principles, Gates 584,
  592, 595, 602, 605). It must use structure the fibre lacks: the fibre is simply connected and Out(D₅) = Z₂. Candidates
  are an exceptional or triality structure, or K(E10)'s SU(8) with 48 = 3×16 (A3 F7, F12).
- *Success:* 3 is forced, with the SM group.
- *Failure:* 3 is chosen (for example as a selected deformation).
- Independent of M1 and M2.

**M4. Flavour: Yukawa textures, CKM, m_t/m_b, m_μ/m_e.**
- *Must produce:* non-commuting family matrices from the two Dirac-menu channels (10 and 126) and the (15)/S direction;
  m_t ≠ m_b; m_μ/m_e = 206.77 (phase I gave ~506, phase II 1.44).
- *Must evade:* "a conformal-direction Yukawa alone gives m_u = m_d, no CKM" (memory, step 2).
- Depends on M3. Success: one ratio predicted within errors.

**M5 (conditional). A dynamical soldering principle, needed only if the identified reading is to be kept.**
- *Must produce:* a field whose vev identifies the internal PS bundle with the compact part of Fr(V) only in the broken
  phase (Nesti-Percacci / Lisi-Smolin-Speziale type).
- *Must evade:*
  - the charged-graviton argument and the Boulanger-Damour-Gualtieri-Henneaux no-go (hep-th/0007220, as cited by A3): all
    colour-charged spin-2 modes massive or non-propagating;
  - the naturality/holonomy bound: the connection is fundamental, not induced from g;
  - Gate 603: a declared field;
  - the unitarity problem of gauging non-compact SO(6,4): an indefinite Killing form gives 24 ghost vectors, so either the
    big group has a compact internal part or the non-compact directions are non-propagating (MacDowell-Mansouri-like);
  - GW170817 \|c₁₃\| ≤ 1e-15 and rotation-invariance bounds: the vev must be pure gauge in the broken phase.
- *Success:* one relation the separated theory lacks, e.g. a gauge coupling tied to G_N, or the PS stabiliser at λ = −½
  appearing as a vacuum stabiliser with a computed potential.
- *Failure:* a ghost, a massless charged spin-2, or no new relation. In the last case the theory is equivalent to the
  separated one, and the kinematic core should be restated as a selection rule.

## 5. C4 -- Angles no lens covered, and claims to check before anyone builds on them

Uncovered angles:
1. **The corpus's own declared vacuum (PA\sec9_dynamics.tex thm:eft-vacuum, DYNAMICAL_REPAIR_2026-09-18.md)** (item 1). All
   three lenses reasoned as if no working vacuum functional existed.
2. **Left-right triplet-potential literature.** Deshpande-Gunion-Kayser-Olness, PRD 44 (1991) 837 (bibliographic record
   seen). The following is from memory, UNVERIFIED this session. A neutral Δ_R vev is nilpotent (Tr ΔΔ = 0), and the
   positivity of the \|Tr ΔΔ\|² coefficient that selects it is the SU(2)_R analogue of the corpus's purity sign. Their
   bidoublet-triplet couplings (α-type) are the free-parameter version of the fixed +4g_U²w² split. This is the precedent the
   programme should compare its fixed spectral coefficients against.
3. **The polarisation R as SO(10)'s 54 in non-compact form** [I]:
   - A 54 vev (symmetric traceless, split 6+4) breaks SO(10) → SO(6)×SO(4) = PS: textbook GUT model-building, and the natural
     name for the (6,2,2) "polarisation sigma model" (A1 F11a, A2 F10.2).
   - For SO(6,4), a Yang-Mills term built on the indefinite Killing form makes the 24 non-compact vectors ghosts (massive or
     not).
   - So there is no unitary "SO(6,4) GUT broken to PS". This is a fourth, gauge-theoretic reason that only compact PS can be
     gauged and R can only be a label.
4. **Spacetime parity acts on the fibre as left-right parity** [I; checked by hand, not in code]:
   - x → −x fixes V₊ (spatial shears, h₀₀) and acts on V₋ ≅ ℍ as (−,−,−,+) on (shifts, conformal), i.e. quaternion
     conjugation.
   - Conjugation swaps SU(2)_L ↔ SU(2)_R and commutes with SU(4).
   - det = −1 on V, so the lift exchanges the half-spinors 16 ↔ 16̄, mapping (4,2,1) to (4,1,2): the LR-model parity.
     Time reversal has the same image on V.
   - In the identified reading, parity violation must then be spontaneous (Δ_R ≠ Δ_L). The corpus deliberately omits Δ_L
     (`SR/DYNAMICAL_MODEL_2026-09-18.md` l.21). Grep found no D-parity / LR-parity discussion in SR. It may be implicit in the
     orientation-class results (memory: "chirality = double wrong sign").
   - Cheap check with the SR Clifford basis.
5. **The monopole bound on history-based selection** (A2 F8, first instability during cooling). PS → SM at m_R ~ 1e13-1e14 GeV
   produces stable monopoles. A thermal selection at m_R needs T_reheat > m_R and then overcloses unless there is a later
   inflation or a strongly first-order transition (Preskill, PRL 43 (1979) 1365, record seen). This must be stated as a
   constraint on any cosmological vacuum-selection route.
6. **Sextet phenomenology agrees with the vacuum lever.** Light colour-sextet diquarks and leptoquarks are excluded, and
   Khozani notes the spectral PS potential is proton-decay-free at tree level (l.7). Phenomenology therefore independently
   demands the heavy (6,1,1) that pins the cone at rank one (item 5). This supports the η‖S‖² term as physics, not tuning [I].
7. **Anomaly and cobordism constraints (Dai-Freed/Z₁₆-type) on the Pin/KO-6 structure** were considered by nobody. My
   expectation [S] is that per-family 16s cancel them and they do not fix N. The reference base was not verified this session.
   Low priority.

Claims to check before anyone builds on them:
- **Is the CLE Σ ghost convention-dependent?** Recompute E4 of the CLE file with Besnard-Brouder's Krein structure / χ₋
  instead of χ₊ (V3). This decides whether CLE is a candidate M1 supplier at all.
- **van Nuland-van Suijlekom (arXiv:2107.08485, A3 F13) against CANDIDATES l.45.** A3 infers that one-loop quantisation
  generates no multi-trace terms. CANDIDATES says the other PS quartic invariants are generated at one loop. The two concern
  different objects (divergent counterterms of the fluctuated spectral action versus the finite CW potential on the linear
  field), so A3's inference is OVERSTATED until the scheme is matched [I].
- **My 2×2 doublet lemma (item 2):** check against the step-3 fit (m_t = 176 at x ≈ 2.07, which used a tuned mass) and against
  the (15,2,2)/twisted-Yukawa splitting (A1 F9).
- **The f_R ~ w identification in V5.** It holds only if the observer field and the condensate orientation are one field
  (A1's proposal); it is not a statement about the separated theory.
- **A2 F9 (the bidoublet loop has single-trace shape)**: argued, not run.
- **A2 F7 sign of the generated split**: not run; my magnitude estimate says it is small in a mass-independent scheme.
- **A1 F3's hypercharge identification** (spinor-level ρ(L_u)l′ = 0 and U(1) = −Y): not run.
- **A1 F9**: the published E_up/E_dn coefficients are rounded (PROMOTION_MEMO A.13).
- **A3 F6**: universality and f > 0 were assumed.
- **A3 F11**: the J-doubling and real/complex factors of the entropy normalisation (factor 2-4 at most, so the verdict
  stands).

## 6. Asked to check and could not
- Oost-Mukohyama-Wang 1802.04303 and GW170817 1710.05834: not re-fetched; the bound value is A3's.
- Cosmic vorticity/isotropy bounds and Kostelecky-Russell tables: UNVERIFIED (used only qualitatively against A1 F5).
- DGKO 1991 content: bibliographic record only. The nilpotency/purity mapping is from memory.
- Besnard-Brouder: the WebFetch summary reported \|D_μ z\|² with positive coefficient (eq. 74). The equation itself was not
  inspected; confirm directly.
- A1's stabiliser dimensions (18, 3; the FRW 13/5/4 pattern) and the spin-3/2 embedding: not recomputed; only the invariant
  counts were.
- The Stage E/F and Stage H result files were not re-read. I relied on the lens citations and on CANDIDATES l.24-45.

Sources seen this session:
- https://arxiv.org/abs/1905.04533 and PDF (Karimi Khozani 2019);
- https://arxiv.org/html/2010.04960v3 (Besnard-Brouder, PRD 103 (2021) 035003);
- https://link.aps.org/doi/10.1103/PhysRevD.44.837 (DGKO 1991);
- https://link.aps.org/doi/10.1103/PhysRevLett.43.1365 (Preskill 1979).
