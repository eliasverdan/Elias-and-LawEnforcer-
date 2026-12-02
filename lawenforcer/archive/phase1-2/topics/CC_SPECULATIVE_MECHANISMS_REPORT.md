# Speculative non-symmetry mechanisms for the CC suppression σ — report

**Date:** 2026-06-30
**Scripts:** `182_cc_sequestering_relative_determinant.py` (14/14),
`183_cc_relaxation_casimir_seesaw_exponent.py` (15/15)
**Status:** No mechanism found. This report records *precisely why each fails* —
the honest deliverable. One honesty-upgrade for the monolith is proposed (§7).

## 0. The target

The CC is **determined** in the framework (ρ_natural ~ M_KK⁴, both readings;
Reading A = +1761/640·M_KK⁴/(2π²), de Sitter sign) but ~10⁸⁴ too large. The
residual is a single suppression number

> σ = ρ_obs/ρ_natural ≈ 1.8×10⁻⁸⁵ (vs M_KK⁴), S_σ ≈ 195;
> σ ≈ 1.1×10⁻¹²³ (vs M_Pl⁴), S_σ ≈ 283.

Script 181 already certified σ is unreachable from {symmetry, geometric
exponentials, Λ}. This report attacks the genuine **non-symmetry** mechanisms.

---

## 1. MECHANISM 1 — Sequestering via the relative determinant *(most promising; spent the most effort)*

**Claim attacked:** gravity couples to the *relative* (renormalised) action;
the absolute bulk vacuum energy is precisely the piece det_rel subtracts; so the
bulk vacuum should not gravitate (global sequestering à la Kaloper–Padilla /
unimodular / Tseytlin), with a small residual.

### Finding (script 182): the framework already sits at the sequestering endpoint, and its own machinery names the obstruction.

Script 67 (the CC measure discriminator) **already** tabulated a
`unimodular / global-volume sequester` candidate: it cancels the bulk a₀
(`cancels_bulk_a0=True`) but is `no_fitted_input=False`, verdict **CONDITIONAL**,
reason *"leaves an integration constant unless topology fixes it."* The relative
determinant is a **separate** survivor — a canonical UV subtraction. So
mechanism 1 reduces to one sharp question: *can topology fix the integration
constant?* Four results:

**(A) The relative determinant degravitates only the field-independent UV bulk,
not the finite Casimir.** Two distinct CC objects exist:
- (A) determinant-sector bulk vacuum ∝ Λ¹⁴: D_ref shares principal symbol, rank,
  volume density, Feynman prescription ⇒ **cancels**.
- (B) finite compact Casimir ρ ~ C_poly·M_KK⁴: a **global, R₃-dependent
  finite-size** term. A *local* Hadamard reference D_ref carries only local
  curvature symbols (R₃-independent: ∂ρ_ref/∂R₃ = 0 while ∂ρ_Casimir/∂R₃ ≠ 0)
  ⇒ **cannot be subtracted**.

So the gravitating residual ~ρ_natural — the 10⁸⁴-too-big piece — **survives**
the subtraction. The relative determinant is a UV counterterm, not a finite-piece
sequester.

**(B) Weinberg's no-go, made precise — identifying the absorber.** The absorber
is the q\* vacuum normalisation `Γ_rel[g,q\*,0]` (script 70 "route A"), a
Tseytlin-type rigid global subtraction. Verified shift-covariant: it eats any
constant δV up to M_Pl⁴. **But an absorber that eats every constant cannot
predict the residual constant** — degravitation and prediction are mutually
exclusive (Weinberg). The relative determinant *chose* cancellation; that choice
forfeits the prediction. The physical CC is the integration constant — a
boundary/state datum. This **reclassifies σ: "determined-but-wrong" →
"boundary/integration-constant datum,"** strengthening cor:cc-observed-state-datum
(which already says ρ_Λ is an external state datum).

**(C) Topology cannot fix the integration constant.** Flux quantisation Λ = n·q
would need n ~ 10⁸⁴ (largest framework integer is dim E₈ = 248) or quantum
q/M_KK⁴ ~ 10⁻⁸⁵. S_σ ≈ 195/283 exceeds the **sum of every distinct geometric
action** in the framework (~45). This is 181's certification from the
flux/sequestering angle — robustly negative.

**(D) The strongest semi-prediction gives the wrong scale.** Kaloper–Padilla's
historic-average residual ~ 1/V₄ ~ H₀⁴ undershoots ρ_obs by ~121 orders. The
observed ρ_obs^{1/4} = 2.24 meV is the **holographic geometric mean**
√(H₀M_Pl) = 4.18 meV — it carries one power of M_Pl that a pure inverse-4-volume
residual cannot supply (ρ_obs ~ H₀²M_Pl², not H₀⁴).

**Verdict (1): the right lens, fails for a deep reason.** The relative
determinant is a Weinberg absorber that degravitates the UV vacuum (the *old* CC
problem) — genuine, and already in the framework. It does **not** predict σ (the
*new* CC problem): the residual is a boundary condition the topology cannot fix.
This is an **honesty upgrade**, not a solution (see §7).

---

## 2. MECHANISM 2 — Dynamical relaxation via the Morse trace mode M_X

**Claim attacked:** the confined conformal mode M_X = √189 Λ scans/relaxes the CC
(relaxion/quintessence).

**Finding (script 183):** the Morse trace mode is a **heavy (1.03×10¹⁶ GeV)
confined scalar with a unique minimum** — the structural opposite of a light
rolling field. The Morse potential V(u) = A e^{pu} − qu (p=9, q=15) has its
minimum at V(u₀) = q/p − q·u₀, which is **nonzero for generic amplitude A**
(=0 only on the measure-zero locus A = q/(pe) ≈ 0.61). So **Weinberg's adjustment
no-go is exemplified, not evaded**: the minimum of the potential is not at V=0;
no self-tuning. Worse, the mode contributes its own O(1)·Λ⁴ vacuum energy
(V(u₀) ~ 1.67 Λ⁴) — it *adds* to the CC rather than cancelling. Abbott's
empty-universe problem is moot: the confined mode does not roll at all.
**No-go.**

---

## 3. MECHANISM 3 — Self-consistent Casimir-driven de Sitter

**Claim attacked:** a self-consistent dS fixed point H² ~ ρ_Casimir(R(H)) with
the deck-twisted Casimir (C_poly=+1761/640, C_full≈−1377, TC(χ₁)=TC(χ₂)).

**Finding (script 183):** the self-consistency 3M_Pl²H² = (C/2π²)H⁴ (R=1/H) gives
H = M_Pl√(6π²/C) = **4.6 M_Pl** (C_poly) — super-Planckian, ~61 orders above
observed H. The radius R₃ is **slaved** to Λ (M_KK = √135 e^{−57/4}Λ), so there
is no free radius to tune to a Casimir zero-crossing; C_poly and C_full are both
O(10³) at the physical radius, neither near zero. The deck degeneracy
TC(χ₁)=TC(χ₂) makes the twisted sector real but does **not** zero C_full. Even a
hypothetical zero-crossing would be an 84-digit radius tuning, not a mechanism.
**No-go.**

---

## 4. MECHANISM 4 — Vacuum-energy seesaw ρ_CC ~ small^n/large^m

**Claim attacked:** a structural double-suppression, S_σ ≈ 194 ~ 2×97 or a
product of framework actions.

**Finding (script 183):** S_σ is **no clean integer multiple** of any framework
action (57/4, S_frac=29.4, ln189, 1.03); its factorisations use non-framework
primes (194 = 2×97, 283 prime). The only small derived scale is the neutrino
sector, and ρ_obs^{1/4}/m_ν(atm) ≈ 1/22 (not O(1)); m_ν⁴/ρ_obs ≈ 2.5×10⁵ (no
naïve ν⁴ seesaw). Any numeric match is post-hoc — script 135 already showed
lattice scans over forward invariants find such matches abundantly, so proximity
is no evidence absent a mechanism. **No-go (numerology-bait, flagged).**

---

## 5. MECHANISM 5 — Geometric origin of the exponent S_σ ≈ 283

**Finding (script 183) — the one substantive observation, and why it is not a
mechanism:** S_σ (vs M_Pl) ≈ 283 **equals ln(de Sitter entropy)**:
S_dS = πM_Pl²/H² ≈ 8.4×10¹²³, ln S_dS = 285.3 (vs S_σ = 283.1, agreeing to
within the π and factor-3 of the Friedmann/entropy definitions). So there *is* a
geometric quantity of exactly the right size — the de Sitter entropy ~10¹²³.

**But it is circular.** S_dS = πM_Pl²/H² is defined via H via ρ_obs (Friedmann),
so "S_σ = ln S_dS" is "ρ_obs = ρ_obs" rewritten: the entropy is large *because*
the CC is small, not vice versa. The de Sitter entropy is not an independent
input. No framework **microscopic** quantity is ~10¹²³ — the dof count is O(100)
(93 multiplets, 372 dof). There is no action S~283 to produce e^{−S} (= §1C =
181). The observed CC simply **saturates the holographic / de-Sitter-entropy
relation ρ ~ M_Pl²H²** — geometrically natural, but tautological and carrying no
e^{−S} mechanism. **No-go.**

---

## 6. Synthesis

| Mech | Route | Outcome | Structural reason |
|------|-------|---------|-------------------|
| 1 | Sequestering / relative determinant | **Reclassifies σ; no prediction** | Weinberg absorber removes the UV vacuum but forfeits prediction of the residual; topology too small (O(1)–O(100)) to fix the integration constant |
| 2 | Morse-trace relaxion | No-go | Heavy confined scalar, V(u₀)≠0 (Weinberg exemplified), adds ~Λ⁴ |
| 3 | Self-consistent Casimir dS | No-go | Fixed point at H~M_Pl; radius slaved; C_full≠0 |
| 4 | Vacuum-energy seesaw | No-go | No structural exponent; neutrino scale unrelated (181) |
| 5 | Geometric exponent | No-go | S_σ = ln S_dS, but circular; no microscopic 10¹²³, no action S~283 |

**Three independent angles converge on the same wall:** §1D (meV = √(H₀M_Pl)),
§5 (S_σ = ln S_dS), and the holographic ρ ~ M_Pl²H² are one fact — the observed
CC saturates the de-Sitter/holographic relation. That relation involves M_Pl and
H₀ (a cosmological/boundary datum), neither of which the framework's
**local one-loop** matter-sector action produces. Every mechanism fails at this
boundary: the suppression σ is an **IR/boundary quantity**, structurally outside
a UV theory of the SM spectrum. This is the deepest restatement of the
certified-irreducible result (181) and does not overturn it.

## 6b. Follow-up — the no-boundary / pre-singularity state (script 184, 10/10)

Prompted by the question "if σ is a boundary condition, is it the Hartle–Hawking
no-boundary condition / a pre-singularity state?" — a sharp instinct, because
cor:cc-observed-state-datum explicitly asks for "a Lorentzian state-selection or
initial-condition theorem," and §sec:singularity already identifies
**singularity-resolution = Wick rotation = Hartle–Hawking** as *one phenomenon* at
the signature-change surface Σ_p.

**Mechanism 1 reopens HH for the magnitude.** rem:cc-HH-selection used HH only for
the spatial *topology* and dismissed it for the CC magnitude on the premise
"ρ determined by the Casimir, no landscape." Mechanism 1 supersedes that premise:
the relative determinant leaves an undetermined **integration constant** — exactly
the one variable a no-boundary measure weights. Findings:

- **(a) Smallness, not value.** HH weight |ψ|² ~ e^{+2|S_E|}, with
  |S_E[S⁴]| = 12π²M_Pl⁴/ρ = 4π·S_dS, increases monotonically as ρ→0⁺ ⇒ peaks at
  Λ=0 (the Coleman/Λ=0 catastrophe). Reproduces the paper's |S_E| ≈ 6.6×10¹²⁴.
  The de Sitter sign (R_F=−36) keeps Λ>0, so HH selects the *smallest positive* Λ —
  no scale. And |S_E| = 4π·S_dS ≈ 4π/σ: **"HH selects σ" is circular** (the
  exponent *is* the de Sitter entropy of §5), explaining smallness, not value.
- **(b) Branch selection — a genuine output.** The *physical* signature change
  (the section crosses Σ_p, not a contour i-prescription) selects the HH branch
  e^{−S_E} over the Vilenkin/tunnelling branch e^{+S_E} (which would peak at *large*
  Λ, the wrong direction).
- **(c) The pre-singularity state does not source it.** No-boundary ⇒ no prior
  phase (cap is timeless, π₁(B⁴)=0; a bounce is excluded). In the
  Henneaux–Teitelboim unimodular reading Λ is conjugate to the cosmic 4-volume from
  the cap — but the round-S⁴ saddle is smooth for *every* Λ>0, so regularity does
  not pin Λ, and the concrete 1/V₄ ~ H₀⁴ value undershoots ρ_obs by ~121 orders
  (§1D). The boundary terms the resolved singularity carries (η = −29/432, cap
  action) are O(1) ⇒ M_KK⁴ scale, not meV⁴.
- **(d) A real asset.** The conformal-factor problem (the path-integral
  "singularity", unbounded S_E) is Krein/Morse-regulated — (13,1) has exactly one
  negative mode, the confined trace direction — so the no-boundary *measure* is
  well-posed, though that does not set the magnitude.

**Verdict (6b):** the no-boundary/pre-singularity state supplies the
state-selection principle cor:cc-observed-state-datum calls for, fixes the sign and
a preference for smallness, and selects the HH branch — but does **not** determine
σ, which remains a boundary/anthropic datum. Upgrades σ from "external datum" to
"the value an HH measure + anthropic cutoff selects." Integrated into the monolith
as **rem:cc-HH-magnitude** (after rem:cc-HH-selection), correcting that remark's
now-outdated "no landscape" premise.

## 6c. Exhaustive twelve-angle "outside-the-box" sweep (workflow, 25 agents; script 185, 12/12)

Prompted by "there must be something we aren't looking at," a 25-agent workflow
investigated + adversarially verified **twelve non-symmetry angles** spanning the
remaining candidate space. **Every angle died; each for a DISTINCT structural reason**
— the signature of a genuine no-go. Partition into four failure classes:

| Class | Angles | Killing invariant |
|---|---|---|
| **Wrong direction** | H1 fibre volume, H8 dim-14 index, H11 StrM² seesaw | Vol_eff cancels between ρ_CC & M_Pl²; d_S=128 in *numerator* of a₀; M₃≡M_KK (zero relocation) |
| **No carrier for e^{−S}** | H2 transmutation, H4 Coleman, H7 RG, H12 Krein | no asympt-free spare sector (b₀(SU4)=0, b₀(SU2)<0); no wormhole vertex; **γ_identity=0 exactly**; rank-one Krein recovers Euclidean answer |
| **Numerology** | H3 products, H5 scan, H9 ratios | density test: **100% of integer targets in [150,300] reachable to ±2** (script 185) ⇒ zero information; "189+5=194" is an illegitimate sum (real combo is ratio 189/5) |
| **Circular** | H6 ρ_natural, H10 holographic | meV = √(H₀M_Pl) is the Friedmann identity ρ=3M_Pl²H² rewritten |

**The unifying reason (sharper than the exclusion list, and the real deliverable):**
the CC is the coefficient of ∫√g — the **identity operator** — which has
(i) **anomalous dimension exactly zero** (no multiplicative RG channel, H7),
(ii) **no protecting involution** (the only one would be the absent SUSY, H8/179),
(iii) no graded/subtractable structure; and the residual StrM² = −27/4 R_X is
**deck-uniform**, hence *orthogonal to every suppression apparatus the framework owns*
(Galois-Z₂ η-degeneracy, J-trace, relative determinant, Str η=0). Not a contingent
gap — the structural statement of why the CC is the universally hardest problem.

**Closure verdict: strengthened, no crack.** σ is provably outside not only
{symmetry, geometric exponential, Λ} but also {volume dilution, transmutation, RG,
holography, signature cancellation, soft-seesaw, third-quantization, dim-14 index}.
The diagnostic near-misses (H2 transmutation = the mechanism that *should* work but
has no AF sector; H10 holographic = the Friedmann coincidence) are exactly the
seductive traps, both decisively closed. Workflow output:
`../tasks/w0zlz6cwo.output`. Integrated as **rem:cc-mechanism-sweep**.

## 6d. Beyond-one-loop: the MM/BF constrained conformal mode (script 186, 12/12)

Investigated the user-selected "physics beyond the one-loop spectral action" direction.
The paper names the beyond-one-loop content precisely (rem:krein-scope): the three
Layer-C objects — the non-perturbative remainder Δ(t), the Z₃ instanton term, and the
CC trace — gated on an **open problem in mathematics** (no first-principles
Chamseddine–Connes action in indefinite signature; the absolute (7,7) operator is not
definitizable). The instanton content is O(1), not e^{−S} (perturbative Weitzenböck
coupling), so it supplies no suppression. The one framework-native, paper-endorsed
route is the **Macdowell–Mansouri / BF** reformulation, where the conformal/volume mode
is a *constraint* (|Φ|=ℓ), not a heavy field.

**Findings:**
- **(a) The conformal mode is genuinely constrained.** Resolves a tension from §1:
  script 182 found the framework "not unimodular" because the conformal mode is a heavy
  field (M_X); the MM first-order picture shows the *same* mode is constrained (|Φ|=ℓ,
  non-dynamical). **Dual descriptions** — the MM one makes the sequestering structure
  manifest, confirming the relative-determinant absorber reflects a *genuine* non-dynamical
  conformal direction. Reframes the conformal-factor problem as a constraint (the
  residual Lorentzian path-integral difficulties stay a research direction, per the paper).
- **(b) CC intrinsic, automatic sign.** F^{ab}=R^{ab}+ℓ⁻²e^a∧e^b ⇒ S_MM = Euler + EH +
  cosmological, with **Λ=3/ℓ²** a property of the de Sitter connection (not an additive
  vacuum energy); the sign is fixed by R_F=−36<0 selecting SO(1,4). "Why is there a CC"
  becomes "the gauge group is de Sitter."
- **(c) One-knob welding manifest.** The metric section *is* the MM Higgs (tetrad =
  ∂σ_g along the translations); |Φ| = conformal mode = ℓ sets the CC. The single section
  is at once the EW order parameter and the gravitational Higgs whose norm is the CC
  scale — making rem:cc-one-knob(c) geometric, not coincidental.
- **(d) Magnitude still not predicted.** Degravitating the *measure* ≠ degravitating the
  *magnitude*: Λ=3/ℓ² with ℓ the de Sitter radius = the integration constant. ℓ²=Vol(F)/3,
  but Vol(F) cancels in ρ_CC/M_Pl⁴ (H1), so predicting ℓ = predicting H₀ = the boundary
  datum.

**Verdict:** a genuine structural **upgrade** (CC intrinsic + automatic sign; conformal-
factor problem reframed as a constraint; mechanism-1 heavy-vs-constrained tension resolved
as dual descriptions; one-knob welding manifest) — but **not** a magnitude derivation. The
CC *is* the de Sitter radius, an integration constant. The wall is restated more elegantly
and completely; no crack. Integrated as **rem:cc-mm-constrained**.

## 6e. Can the framework *define* the indefinite (7,7) trace? (workflow 11 agents; script 187, 18/18)

The deepest sub-question: does the framework's specific structure (Krein rank-one,
Morse, MM constraint, neutral (7,7) signature, Shiab) give a handle on *defining* the
absolute (7,7) indefinite trace — the open math problem (Strohmaier 2006, van den Dungen
2016) — and would it help the CC? Five lenses, all converging:

- **Q1 (definability) = NO.** The fibre coset factorizes **GL(4,ℝ)/O(3,1) = R⁺ (1, trace)
  × SL(4,ℝ)/SO(3,1) (9, semisimple)**, and the tools and the obstruction occupy
  **orthogonal factors**. All three tools (Krein rank-one Π₁, Morse gap, MM |Φ|=ℓ) act on
  the R⁺ trace direction, where the index is finite (Langer-automatic). The absolute trace
  lives on the 9-dim semisimple continuum, genuinely **Π_∞** (index ~Λ¹⁰), and
  prop:coupled-nogo *keeps* it infinite (fibre-constant non-decaying potential). The two
  special candidates fail: Shiab ★²=−1 in Lorentzian (a dynamical EOM, not a spectral
  involution); split-signature is an import **and a category error** — the (7,7) is split as
  a *total* space, but the trace diverges on the *fibre*, which is **(6,4)** (not neutral),
  max isotropic dim min(6,4)=4≠5, so no real polarization exists.
- **Q2 (suppression) = NO, settled.** Even the one definition that exists (the relative
  determinant) reduces exactly to **StrM² = −27/4 R_X ≠ 0**; a ±-mode pairing that would
  suppress it is the absent supercharge (no-crack, 179). A defined trace reproduces the
  unsuppressed StrM² ~ M_KK⁴.

**Localization (the deliverable):** both faces — the non-definitizable |λ|⁹ trace AND the
nonzero StrM² — live on the **9-dim semisimple SL(4,ℝ)/SO(3,1) continuum**, welded to the
single forced parameter **ξ=0** that also protects the Higgs. The framework's tools act on
the orthogonal R⁺ factor and provably cannot reach it. The irreducible object a future
mathematics must define is the indefinite-signature spectral trace on SL(4,ℝ)/SO(3,1) — and
even that reproduces the unsuppressed StrM². No crack. Integrated as
**rem:noncompact-definability**. Workflow output: `../tasks/wsi5q9xwk.output`.

**This completes the frontier characterization.** It is no longer "we can't compute it" but:
*(a)* the definition is open mathematics; *(b)* the framework's tools provably can't reach it
(orthogonal factor); *(c)* the two structurally-special definability candidates fail for sharp
reasons; *(d)* even a definition wouldn't suppress (Q2=NO); *(e)* all of it welds to ξ=0.

## 7. Integration into the monolith — APPLIED

Two honesty-upgrade remarks were added (build clean, 375 pp, 0 undefined refs;
backup `*.bak_pre_cc_sequestering`). No core claim changes; 179/181 stand.

1. **rem:cc-sequestering-weinberg** (after rem:cc-one-knob): the relative
   determinant is a Weinberg absorber (Tseytlin/unimodular-type) that
   **degravitates the bulk vacuum** (old CC problem), so the M_KK⁴ value was never
   a gravitating prediction; σ is a **boundary/integration-constant datum** (new CC
   problem), Weinberg-unpredictable; topology (O(1)–O(100)) cannot fix it; the
   exponent S_σ = ln(de Sitter entropy) is tautological. Cites scripts 182–183.

5. **rem:noncompact-definability** (after rem:g5-flavour-orthogonal): the absolute (7,7)
   trace is genuinely Π_∞ on the semisimple SL(4,ℝ)/SO(3,1) continuum, orthogonal to the
   R⁺ direction the framework's tools reach; Shiab and split-signature both fail (★²=−1;
   (6,4) category error); even a definition reproduces StrM². Cites script 187.

4. **rem:cc-mm-constrained** (after rem:cc-sequestering-weinberg): the MM/BF first-order
   refinement — conformal mode genuinely constrained (resolves the heavy-vs-constrained
   tension); CC intrinsic (Λ=3/ℓ²) with automatic de Sitter sign; one-knob welding manifest
   (section = MM Higgs); magnitude still the de Sitter-radius integration constant. Cites
   script 186.

3. **rem:cc-mechanism-sweep** (after rem:cc-one-knob): records the 12-angle adversarial
   sweep, the four-class exclusion partition, and the unifying identity-operator reason
   (γ=0, no involution, no graded structure; StrM² deck-uniform ⇒ orthogonal to all
   apparatus). Strengthens part (d): σ outside the *enlarged* mechanism set. Cites
   script 185.

2. **rem:cc-HH-magnitude** (after rem:cc-HH-selection): corrects that remark's
   now-outdated "no landscape" premise — mechanism 1's integration constant *is* the
   variable the no-boundary measure weights. HH fixes the **sign and a smallness
   preference** (Λ→0⁺) but not the value (Λ=0 catastrophe; selection circular with
   the de Sitter entropy); selects the **HH branch over Vilenkin** via the physical
   signature change; the pre-singularity state does not source σ (timeless cap; 1/V₄
   ~ H₀⁴ undershoots by 121 orders; boundary η/cap terms are M_KK⁴-scale); the
   conformal-factor problem is Krein/Morse-regulated (well-posed measure). Cites
   script 184.

The framework's honest CC position is thereby sharpened from "we predict a CC 10⁸⁴
too big" to: **we degravitate the bulk vacuum exactly as unimodular/no-boundary
gravity does; σ is the integration constant of a sequestered, no-boundary theory —
sign-fixed (de Sitter, R_F=−36) and smallness-preferred (Hartle–Hawking), but
value-undetermined (a boundary/anthropic datum).**
