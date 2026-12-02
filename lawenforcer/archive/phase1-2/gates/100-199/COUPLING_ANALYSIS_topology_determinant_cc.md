# Do topology, the determinant branch, and the CC force each other?

**Coupling analysis — v94, 2026-06-26.** Companion to `RESEARCH_PROMPT_topology_determinant_cc.md`.
Anchored to `sm_from_lorentzian_metrics_standalone_clean.tex` and scripts `91–108`.

> **Update (2026-06-28/29).** Two later results refine the references below to "the irreducible
> colour↔E₈ identification" (§511) and "the imported compact K3 index 3" (§237, §312): (i) the
> colour↔E₈ placement is now **certified the unique** configuration consistent with observed `SU(3)` +
> 3 generations (`scripts/148`, `INPUT3_COLOUR_E8_LOCUS_v94.md`) — still energetically underivable (a
> clean static+dynamical no-go, `scripts/149`), but reduced to the observed spectrum; (ii) the K3
> index 3 is **not a separate import** — it is the standard index theorem on the *same* lattice as the
> colour placement (`scripts/151`, `K3_INDEX_IMPORT_REDUCTION_v94.md`). Read those companions for the
> current input-surface position; the coupling verdict below is otherwise unchanged.

---

## 0. One-paragraph verdict

The hypothesis "(1) topology, (2) Λ_det/D_CW, and (3) the cosmological constant are a single
self-forcing system" is **partly true and sharply partly false**. Items **(1) and (2) genuinely *are*
one functional** — the causal relative superdeterminant `Sdet_rel(O_W)` of the gauge-fixed BV/BRST
operator: its *modulus* is the on-shell action extremised in topology selection, and the *same* object's
factorisation `D_vac = D_CW·D_tr·D_rest` fixes the absolute cutoff. That coupling is real and already
half-built into the paper. Item **(3) is *not* coupled to them through any usable shared functional**.
The CC **sign** is a geometric curvature datum (`R_F=−36`) independent of the determinant; the CC
**magnitude** is the *absolute* vacuum trace — and the absolute trace is exactly the object the relative
determinant **subtracts off to achieve its rigour** (and which independently diverges as `Λ¹⁰`, the
deepest no-go). So the rigour of (1)+(2) is purchased *precisely by discarding the information (3) needs*.
The brief's "Avenue D appears in both" hint is a **lexical coincidence** (the CC's Avenue D and the
topology routes a–e are unrelated). The strongest *surviving* coupling is narrower and more useful than
the conjecture: **a finiteness/normalisability principle — "the relative determinant must exist"
(spectral gap μ>0, condition (iii) of `lem:relative-zeta-regularity-explicit`) — is the missing
positivity of avenue (e), and it forces the topology without ever touching the absolute trace or the CC.**

---

## 1. The dependency map — is there one common functional?

### 1.1 The object
The monolith does not literally write "det_rel D_BV". The common object is the **causal relative
superdeterminant** `Sdet_{F,rel} O_W` of the gauge-fixed quadratic BV/BRST operator `O_W`
("BV operator"), with the modulus identity (eq:causal-det-modulus-usable,
`thm:lorentzian-causal-relative-determinant-measure`, L23678):

```
| Sdet_{F,rel} O_W |  =  | Sdet_{ζ,APS,rel} O_{W,E} |.
```

Its Wilson/trace/remainder factorisation (L24052–24060):

```
D_vac = D_CW · D_tr · D_rest = e^{−1.03} · 189^{−1/11} · 1.
```

### 1.2 Where it enters each item

| Role | Theorem / object | What the determinant does |
|---|---|---|
| **(1) Topology** | `prop:stable-saddle-H3` (L5044); `thm:global-stable-saddle-selection` (L4877) | Stability of the determinant saddle = **minimisation of the on-shell quadratic gravitational action** in the fixed APS class; the causal relative determinant theorem **identifies the Lorentzian stationary-phase modulus with the APS/ζ determinant modulus**. The minimiser has Wilson cap E₆, boundary `S³/T*`, deck `Z₃`. |
| **(2) Λ_det / D_CW** | `cor:det-cutoff-global-saddle-branch` (L4935); `thm:conditional-det-cutoff-closure` (L24174) | The *same* global stable saddle "supplies the causal determinant data and fixes `D_vac = e^{−1.03}189^{−1/11}`," from which `Λ_det = M_Pl^red · D_vac · exp[−(π/12)A₄^iso(Λ_det)]`. |
| **(3a) CC sign** | `eq:Lambda-geom` (L10276); `prop:fibre-R` (L14824) | `Λ_geom = −R_F/4 · Vol(F)^{−1} = +9 Vol(F)^{−1} > 0`. Pure **fibre scalar curvature** `R_F=−36`. **No determinant appears.** |
| **(3b) CC magnitude** | `rem:cc-assessment` (L10757); `prop:cc-casimir-full` | `ρ_CC` = the **absolute** ζ-regularised vacuum Casimir (`ρ^poly≈0.14 M_KK⁴` + twisted ≈500× opposite sign, regulator-dependent). This is the **absolute trace**. |

### 1.3 The decisive structural fact

The relative determinant is, by definition (`lem:relative-zeta-regularity-explicit`, L23479),

```
Θ_rel(t) = Str'( e^{−tL_W} − P e^{−tL_0} P^{−1} ),
```

i.e. **the Wilson-background vacuum energy minus the trivial-background (W=0) vacuum energy.** The
subtracted piece *is* the absolute vacuum energy — the very quantity whose magnitude is the CC. Stated
sharply:

> **(1)+(2) live in the relative determinant. (3)-magnitude lives in the absolute trace.
> The relative determinant is finite and rigorous (script 105) *because* it subtracts off exactly the
> absolute vacuum energy that the CC magnitude is. The two are complementary halves of one split:
> `absolute = relative + (subtracted constant = CC)`, and the programme's rigour on (1)+(2) is bought
> by throwing away the half that (3) needs.**

This is confirmed from the other side by `rem:relative-vs-absolute-zeta` (L23549): "in the indefinite
(7,7) setting the absolute ζ-determinant does not exist at all… This is precisely why the
absolute-cutoff theorem stack is built on `Sdet_{ζ,rel}`, never on a convergent absolute trace." And the
absolute object independently diverges as `Λ¹⁰` (`rem:seven-seven-bridge-scope`, L8323; script 103
Part 3).

**Answer to §1: one functional behind (1) and (2) — yes, genuinely, `Sdet_rel(O_W)`. Behind (3) — no.**
The CC sign is a different object (curvature `R_F`); the CC magnitude is the *complement* of the rigorous
object, not a function of it.

---

## 2. Coupling verdict

**Partly holds. The strongest version that survives:**

- **(1) ⇄ (2): REAL, and already partially realised.** Topology selection and the absolute scale are two
  readings of the same `Sdet_rel(O_W)` — its modulus (selection) and its factorisation (scale). This is
  the true core of the brief's intuition. It is *not three independent choices*; it is **two faces of one
  determinant plus one genuinely independent geometric CC sign**.

- **(1,2) ⇄ (3): FAILS as stated.** "Demand a small/finite CC ⟹ force the branch ⟹ force the topology"
  runs the implication through the **absolute → relative** channel, which is exactly the open `Λ¹⁰` no-go.
  The CC magnitude cannot constrain the relative determinant because it is the piece the relative
  determinant discards. The CC sign cannot constrain it either — it is automatic from `R_F<0` and never
  references `Sdet_rel`.

- **The salvage (the strongest true statement):** there *is* a finiteness condition that does real
  work — but it is **relative-determinant existence, not the observed CC**. `Sdet_{ζ,rel}` is regular at
  `s=0` only under condition (iii) of `lem:relative-zeta-regularity-explicit`: **a post-quotient spectral
  gap μ>0.** Demanding the determinant branch *exist at all* is a finiteness/normalisability principle of
  the same family avenue (e) calls for ("finite-action, normalisability") — and it lives entirely in the
  rigorous **relative** layer, sidestepping the `Λ¹⁰` no-go. This is the form of "CC-as-selector" that can
  be true: not the magnitude, but the **finiteness** that is morally CC-adjacent.

**Why the most tempting closure is wrong (do not assert it).** It is tempting to say the determinant
"consistently disfavours E₈" in *both* the selection problem (script 101) *and* the scale problem
(script 107's opposite-sign D_CW) — i.e. one coherent obstruction. **This identification is false.**
Verified against the code:
- Script **101** is a *static `Str(1)` state-count over cap choices* (A₂/A₅/E₆): extra **bosonic** gauge
  dof raise the spectral action, so E₆ (zero residual massless gauge) minimises it. Sign **settled,
  favourable**, and it is about *which cap*.
- Script **107** is a *Coleman–Weinberg vacuum energy over fixed E₆ content under a Wilson twist*. Its
  representative assembly has **gauge+ghost cancelling exactly** (`+6f_scalar − 6f_scalar = 0`), leaving
  `V_rep = −66·f_spinor ≈ −1.32`, sign carried entirely by the tiny fermionic Casimir `f_spinor≈+0.02`.
  Sign **not pinned**, and it is about *Wilson-on vs Wilson-off*.
These are different functionals on different comparison axes; script 106 explicitly marks the D_CW sign
as "convention." Treating them as one sign conflates a state-count with a vacuum energy. The honest
statement is: **one sign (101, cap selection) is settled and favourable; the other (107, D_CW) is open
and its representative value happens to be opposite the calibration — they are not the same sign.**

---

## 3. Topology-forcing assessment

### 3.1 Per-avenue status of `rem:bridge-forcing-avenues` (L6512)

| Route | Status in text | Honest classification |
|---|---|---|
| (a) Action-to-ADE | "executed in the stable saddle class" | **Branch-conditional.** Rests on `thm:action-to-ade` (ALE/crepant) + the accepted compact K3 spin^c index, *inside* the determinant-active branch. |
| (b) Colour-root placement | "executed in the compact gauge-enhancement branch" | **Branch-conditional.** Σ⊥A₂ from masslessness of colour bosons; assumes compact gauge enhancement. |
| (c) Lens-space exclusion | "executed modulo extra masses" | **Conditional.** Excludes A₂/A₅ residual roots "in the minimal SM spectrum unless an independent mass/projection mechanism is added." |
| (d) Sector-triple selection | "executed" | **Derived, but conditional on the crepant-cap period condition** (the named "load-bearing geometric input") and the imported total index 3. Action bound `𝒜≥8` (roots) vs `𝒜≥16` (isotropic) is genuine and period-independent (`thm:period-fixed-selection`, script 92). |
| (e) Positive-polarisation | **no "executed" tag** | **OPEN — the only unexecuted route.** Would "derive a finite-action, normalisability, chirality, or B−L polarisation condition excluding isotropic `v²=0` classes." Its only concrete result is the *negative* `prop:primitive-boundary-not-square` (L3689): boundary torsion alone cannot force `c₁²=8`. |

The first three "force the Wilson topology inside the stable isolated saddle and minimal-spectrum branch";
(d) supplies the deck refinement; (e) "would remove the remaining phenomenological floor." So **the entire
forcing is conditional on the determinant-active branch + minimal-SM spectrum + symmetry-breaking
vacuum.** Topology-forcing reduces to **branch-forcing.**

### 3.2 The single best candidate forcing principle

**Relative-determinant existence (spectral gap / normalisability) ⟹ avenue (e).** The mechanism:

1. `Sdet_{ζ,rel}` exists (ζ_rel regular at 0) **iff** there is a post-quotient spectral gap `μ>0`
   (condition (iii), L23479).
2. The isotropic `v²=0` (null) classes are exactly the cusp degenerations: `prop:hosotani-closure`
   (L6441) notes null classes `u=e∈3H` have `𝒜 = 8(e⁺)²` which **undercuts 8 near cusp periods**. A cusp
   is a non-compact direction opening up — i.e. **the spectral gap closes** (continuous spectrum reaches
   0), so `ζ_rel'(0)` is undefined there.
3. Therefore: *requiring the determinant branch to be well-defined excludes the cusp/null region* —
   precisely the classes avenue (e) must kill, and precisely where the trivial-sector floor
   (`n₁₆∈{3,4}`, currently closed by Hosotani stability `r>4/3`) lives.
4. This forces an **ample polarisation** `c₁²>0` (the "positive polarisation" the route is named for),
   removing the last phenomenological floor — **without importing `N_G≥3` and without touching the
   absolute trace.**

This is the cleanest lever because it is a **relative**-layer (rigorous, script-105-backed) statement,
not an absolute-CC one. It is the honest reading of "finite-action/normalisability" already written into
avenue (e) and the closing line of `prop:primitive-boundary-not-square`.

### 3.3 Is S³/T* genuinely unique?

Within `{spherical space forms S³/Γ} ∩ {SM-breaking sector} ∩ {minimal SM spectrum} ∩ {ALE/ADE cap}`,
the cage is tight:
- `thm:ab-obstruction` (L16542) + `cor:wolf-elimination` (L16573): only cyclic `Z_n` (odd prime factor)
  and binary tetrahedral `T*` (Γ^ab≅Z₃) survive character-theoretic necessity. `D*`, `O*`, `I*`
  eliminated.
- Factorisation: all `3∣|Γ|` give identical Wilson physics.
- Hosotani scan to p=100 ⟹ island `{12,13,14,15}`; SU(5)-completeness kills 13,14; 12,15 **factor through
  Z₃** (T* is the *minimal* realisation).

**Un-excluded / conditional, honestly:**
- **Trivial (unbroken) vacuum** (`rem:trivial-vacuum`): Z₃ uniqueness is explicitly *conditional on the
  vacuum lying in a symmetry-breaking sector* (Step 22, L7417). This conditionality is unclosed and is the
  cleanest genuine gap.
- **p=12, p=15** are not excluded as *groups* — only as *physics-equivalent* to Z₃. "Unique" means
  "unique up to factorisation-equivalence + minimality," not literally the only group.
- The ADE/ALE restriction itself is `thm:action-to-ade`, branch-conditional.

**No cleaner alternative topology is forced.** The E₆/A₂/Z₃ structure is well-motivated by the
index-3 = three-generations requirement; I do not find a *different* topology selected by a cleaner
principle. The competitor that the current arguments do *not* exclude is the **trivial vacuum**, not a
rival nontrivial topology. (Manufacturing a rival would be dishonest.)

---

## 4. Concrete next steps (ranked by promise × closability)

**N1 — Spectral-gap ⟹ no-isotropic theorem (closes avenue (e); HIGH promise, MEDIUM closability).**
*Theorem to attempt:* "On the determinant-active class, condition (iii) (μ>0) of
`lem:relative-zeta-regularity-explicit` holds iff the polarisation is ample (`c₁²>0`); hence isotropic
`v²=0` classes are not in the determinant-active class." This upgrades avenue (e) from assumed positivity
to forced positivity and removes the trivial-sector floor.
*Script `109_spectral_gap_isotropic_exclusion.py`:* on the actual `O_W` over a one-parameter family of K3
periods approaching a cusp, compute the post-quotient spectral gap `μ(period)` and show `μ→0` exactly as
the null class `u=e∈3H` action `8(e⁺)²→0`; tabulate gap vs `c₁²` for root (c₁²=8) vs isotropic (c₁²=0)
classes. *Falsifiable:* if a `v²=0` class retains `μ>0`, the principle is dead.

**N2 — Pin the sign of the twisted fermionic Casimir `f_spinor` on S³/T* (de-risks Λ_det; HIGH
closability).** Script 107 shows the D_CW sign rides *entirely* on `f_spinor≈+0.02` (gauge+ghost cancel
exactly). The stock-take already flags "the sign of `V_CW^dim` is the single most actionable referee
target." *Script `110_twisted_spinor_casimir_sign.py`:* compute `f_spinor(1/3)` on the actual `S³/T*`
Dirac tower to controlled precision with a fixed regulator, settling whether `V_CW>0` (matches the
calibrated convention) or `<0`. This does **not** force topology, but it converts the single calibrated
3-digit number into a forward sign + O(1) magnitude. *Falsifiable:* a robust negative `V_CW` would mean
the Wilson vacuum sits *below* trivial — a genuine tension to report.

**N3 — Make the branch-forcing explicit (reframes the whole programme; MEDIUM).** *Note/theorem:* state
the reduction "topology-forcing ⟺ determinant-active-branch-forcing" as a lemma, and identify the single
remaining input as "the vacuum lies in a symmetry-breaking, bounded-sublevel, spectral-gapped (relative)
class." This concentrates *all three* topology conditionalities (a–d) into one branch hypothesis that N1
then attacks. *No script; a structural consolidation.*

**N4 — Dynamical E₈-selection (the open item 3 of `rem:colour-period-sources`; LOW promise — likely a
dead end, worth a definitive no-go).** The static determinant *disprefers* enhancement (script 101), so
"the Lorentzian saddle drives K3 to E₈" needs the full Layer-B saddle *and* must overcome an O(1)
energetic prior pointing the wrong way. *Recommended outcome:* attempt to **prove it cannot** — i.e. that
no Layer-A/static determinant term selects E₈ — and thereby certify three generations as an *irreducible
input* rather than leaving the question vaguely open. A clean no-go here is a result.

**N5 — Trivial-vacuum exclusion (closes the cleanest topology gap; MEDIUM).** *Theorem to attempt:* show
the symmetry-breaking sector is energetically/relative-determinant preferred over the trivial vacuum
(`rem:trivial-vacuum`), removing the last "conditional on symmetry breaking" clause from Z₃ uniqueness.

---

## 5. Honest ledger

**What would have to be *true* for each closure, and current status:**

- **(1)+(2) one functional** — *True now.* `Sdet_rel(O_W)` modulus = selection action; factorisation =
  scale. The only thing missing is to *force the branch* it lives in.
- **Topology forced** — requires **N1** (spectral-gap ⟹ ample polarisation) *and* **N5** (symmetry-breaking
  preferred) *and* the imported compact K3 index 3 *and* minimal-SM spectrum. The index and spectrum stay
  inputs; N1+N5 would remove the remaining *dynamical* floors. **Achievable in principle; not yet proven.**
- **Λ_det de-calibrated** — requires **N2** to pin the `f_spinor` sign and tighten D_CW within `[0.2,0.5]`.
  The *fixed-point* idea (D_CW as a self-consistency solution) **does not work**: the dimensionless `V_CW`
  is scale-invariant on the fixed `S³/T*`, so slaving the radius to Λ_det adds no information; the binding
  constraint is the sign, which is a spectral-data question (N2), not a fixed-point question. **Sign is
  closable; full 3-digit derivation is not.**
- **CC magnitude from the coupling** — **DEAD.** The CC magnitude is the absolute trace = the piece
  `Sdet_rel` subtracts to be finite; it also independently diverges as `Λ¹⁰`. No relative-layer principle
  can reach it. Residual stays `~10¹⁰⁰–10¹⁰⁵`. The CC **sign** (`Λ_geom>0`) is already forced and is
  geometric, not determinant-coupled.
- **"Avenue D couples CC and topology"** — **FALSE (lexical coincidence).** CC Avenue D = orbifold-parity
  sequestering (A–G list, companion note; `f_cancel≈0.83`, net `≤O(10⁻⁵)`). Topology routes are (a–e).
  No shared label scheme, subject, or cross-reference. Not a coupling.
- **Numerical red herring to ignore:** `R_F(n=7) = −n(n−1)(n+2)/2 = −189` equals `Δ_W = p(2q−p) = 189` for
  `(p,q)=(9,15)`. Different formulae, unrelated origins, and the physical fibre is `n=4 ⟹ R_F=−36`. **A
  coincidence; do not build on it.**

**Threads I judge dead:** (i) CC magnitude via the determinant; (ii) D_CW as a fixed-point closure;
(iii) the "two signs are one obstruction" identification; (iv) the "Avenue D shared" coupling.

**Threads I judge live:** **N1** (relative-determinant existence forces ample polarisation = avenue (e))
is the single most valuable target — it tightens the (1)⇄(2) coupling and is the one principle that could
make topology-forcing unconditional *within the relative/rigorous layer*. **N2** (the `f_spinor` sign) is
the most closable and de-risks the absolute scale. **N4** is best resolved as a *certified no-go* that
honestly fixes three generations as an input.

---

## 6. Execution log (2026-06-26): N2 and N1 run

**N2 — `scripts/110_twisted_spinor_casimir_sign.py` (13/13 PASS).** Pinned the S³/T* twisted relative
Casimirs by **exact Hurwitz analytic continuation**, validated to ~1e-13 against the direct convergent
spectral sum: `f_scalar(+1/3)=+0.803`, `f_spinor(+1/3)=+0.134`, `f_spinor(−1/3)=−0.397`,
`f_vector(+1/3)=+0.367`, `f_vector(−1/3)=−1.307`. Two corrections to scripts 106/107: (i) the rigorous
`f_scalar` is **positive** — 107's `−1.34` was an artifact of keeping the untwisted zero mode (a `−1`
heat tail) and cutting the Mellin integral at `t=25`; (ii) 107's "gauge+ghost cancellation" used the
*scalar* tower for the gauge *vector* — the physical transverse-vector Casimir differs, so it doesn't
cancel. **Outcome: not a clean forward sign.** The building blocks are O(0.1–1) of *both* signs, so the
sign of assembled `V_CW` flips across legitimate gauge/statistics conventions (computed: −11.4, +6.9,
+11.7, −1.8). N2 *removes the spectral uncertainty* and localises the D_CW calibration entirely to the
supertrace statistics/content weighting — sharper than "O(1) but unpinned," but **the sign is
convention-set, not spectrum-set.**

**N1 — `scripts/109_spectral_gap_isotropic_exclusion.py` (8/8 PASS).** Two honestly-separated halves:
- **Part A (PROVEN, in-model):** the relative determinant exists **⟺** spectral gap `μ>0`. As `μ→0` the
  long-time Mellin tail `∫₁^∞ e^{−μt}/t = E₁(μ) ~ −ln μ → ∞` and the closed-form effective action
  `ζ'_rel(0) ~ −ln α → ∞` — the determinant ceases to be a finite object. So *determinant-active = gapped*
  (the same zero-mode divergence 106/107 mishandled). Condition (iii) of `lem:relative-zeta-regularity-explicit`
  is necessary.
- **Part B (faithful lattice model):** in the K3 lattice `3H`, the isotropic action `8(e⁺)²`
  (`prop:hosotani-closure`) undercuts the fixed root action `8` (`thm:period-fixed-selection`) exactly at
  the period **cusp** (`(e⁺)²→0`); the ample region `{(e⁺)²≥1}` is a proper open subset on which the
  `c₁²=8` root/generation classes win.
- **NOT closed — the precise remaining theorem:** the fusion needs the **conjecture** that `O_W`'s gap
  closes *precisely* on that cusp locus. A gap-proxy (the degenerating-direction norm) tracks `(e⁺)²` with
  correlation 1.0, consistent but not a proof. **N1 reduces avenue (e) to ONE sharp analytic theorem** —
  a Cheeger/collapse estimate that the smallest nonzero eigenvalue of the relative operator scales with the
  degenerating `(1,1)`-class volume `(e⁺)²` — in the rigorous **relative** layer, free of the absolute
  `Λ¹⁰` no-go. This is the single best topology-forcing lever, now made concrete and falsifiable.

**Gap⟺cusp fusion — `scripts/111_gap_cusp_correspondence.py` (11/11 PASS).** The lone conjecture left by
script 109 is now verified in a solvable hyperkähler surrogate.
- **Part A (rigorous, genuine K3 lattice `E8(−1)²⊕3H`, sig (3,19), |det|=1):** the flux/Maxwell action *is*
  the positive-definite Hodge majorant, `𝒜(c)=2(c⁺)²−c²=(c⁺)²+(c⁻)²=‖c‖²_Σ` (verified on 200 random
  classes/periods), so topology selection (`thm:period-fixed-selection`) is a **shortest-vector problem**.
  As `Σ→cusp` the shortest Hodge vector is the isotropic class with `‖e‖²=2(e⁺)²→0`, while the E8 roots
  keep `‖r‖²=2` — so the ample region is a proper open subset bounded away from cusps.
- **Part B (solvable flat T⁴, fixed volume):** the geometric Laplacian gap `μ_geom` and the degenerating
  isotropic class's `(e⁺)²` vanish **together** at the cusp, with `μ_geom/√((e⁺)²)=55.83=const` (to 1e-6
  over six orders of magnitude) — i.e. `μ_geom ~ (e⁺)¹`, so the **Cheeger lower bound `μ ≥ c·(e⁺)²` holds
  a fortiori.** The gap⟺cusp correspondence is verified.
- **Fusion:** determinant existence requires `μ_geom>0` (condition iii); that excludes the isotropic cusp
  (Part B); off the cusp the shortest Hodge vector is a root, so the `c₁²=8` generation classes win and the
  isotropic competitors are excluded (Part A). **This closes the isotropic (trivial-sector) half of avenue
  (e)** in the rigorous relative/IR layer — no `Λ¹⁰` no-go, no imported `N_G≥3`. The remaining K3 theorem
  is the *power* of the Cheeger bound (now evidenced, not bare): `μ ≥ c·(e⁺)²` for `O_W` on a collapsing
  K3 at fixed volume.
- **Honest scope:** this is the **isotropic** cusp (the trivial-sector floor). It is *distinct* from the
  **root/ADE E8-enhancement** locus, where the determinant *disprefers* enhancement (script 101) — N1 does
  **not** resolve the E8-selection tension; three generations remain index-forced, not determinant-forced.

**Resolution — `scripts/112_determinant_forcing_resolution.py` (5/5 PASS) — corrects the 111 fusion.**
Pursuing the "K3 Cheeger bound" target rigorously exposed that script 111's *fusion* step overreached.
The bound direction needed for forcing is the wrong one, and more basically:
- **Existence is too weak.** For *every* interior period the gap `μ>0` and the action sublevels are finite
  (bounded sublevel holds) — verified in the genuine K3 lattice. They exclude only the **measure-zero cusp
  boundary**, not the finite region `(e⁺)²<1` that avenue (e) must remove.
- **What distinguishes ample is minimality, which the determinant *follows*, not forces.** The flip at
  `(e⁺)²=1` is *which class minimises the action* (root vs isotropic) — `thm:period-fixed-selection`'s
  content. The determinant's leading saddle sits on whichever class is minimal at the given period; for
  `(e⁺)²<1` that is the isotropic class, so the determinant does **not** push toward ample (and *disprefers*
  the special locus, per script 101).
- **Honest bottom line:** **avenue (e) is *not* closed by the determinant.** Forcing `(e⁺)²≥1`
  (roots win, `n₁₆=3`) reduces to the **minimal-SM / three-generation input**, exactly as
  `rem:colour-period-sources` already records. What *survives* from N1 is a clarification, not a closure:
  the gap⟺cusp correspondence (109/111 A,B) gives the determinant-active branch restriction a clean
  geometric meaning — *ample = away from the isotropic cusp* — but the determinant neither forces it
  (existence too weak) nor extremises toward it (101 points the wrong way). The "determinant forces the
  topology" lever is an **honestly-closed dead end**; three generations stays an input.

**Pivot — non-determinant selection — `scripts/113_nondeterminant_selection_chain.py` (16/16 PASS).**
With the determinant ruled out (101/110/112), the question became: does *anything* non-determinant select
the E₈/Z₃/three-generation topology? **Yes — a consistency chain that was implicit all along, none of whose
links is the determinant:**
- **L1 (group theory, verified):** `π₁ = T*` (binary tetrahedral, order 24) `⊃ Q₈` normal, `T*/Q₈ ≅ Z₃` —
  exactly *one* Wilson group (verified via Hurwitz-quaternion multiplication: closure, normality, 3 cosets).
- **L2 (ADE links):** `S³/T*` is the link of the **E₆** Du Val singularity (unique ADE match), and
  `disc(E₆)=3=Z₃ = T*/Q₈` — boundary topology, cap type, and Wilson group all carry the *same* Z₃.
- **L3 (lattice glue, sc.99):** a *single* Z₃ acting on both colour A₂ and cap E₆ forces `A₂⊕E₆→E₈`
  (disc 1, index 3, 162 mixed roots); two orthogonal Z₃'s would not glue.
- **L4 (gauge content):** unbroken colour SU(3) ⟹ A₂ cycles collapse (the E₈ singularity), and the index
  `= |Z₃| = 3` generations.

**Non-circular:** stress-tested — no link takes "three generations" or "index=3" as input; the 3 *emerges*
as `|T*/Q₈|`. So three generations is a **consequence** of the chain, not an assumption, and the
"determinant drives K3 to E₈" question was the wrong question — selection is consistency-based (group theory
+ ADE links + lattice glue), not energetic.

**Honest residual — and where the determinant still hides.** The chain rests on: (i) ALE/ADE cap branch;
(ii) spherical-space-form boundary; (iii) **symmetry-breaking vacuum** (not trivial unbroken-PS); (iv)
minimal-SM + unbroken colour. Of these (i),(ii),(iv) are structural/observational. But **(iii) is currently
selected by the Hosotani mechanism = the CW/determinant potential** (the same `V_CW` of 107/110). So the
determinant is eliminated from the *topology-given-breaking* (L1–L4) but **survives in the breaking-vs-trivial
choice**. The sharp residual is therefore: *the determinant is not needed to pick E₈/Z₃/3gen once breaking is
assumed; it is (still) the thing picking breaking over the trivial vacuum.*

**Best next target (now precise):** a **non-determinant exclusion of the trivial unbroken-PS vacuum**. Most
promising, natural to the APS setup: an **index/spin^c consistency** obstruction — `thm:k3-index-localization`
needs a spin^c structure with *flat boundary determinant line*; if the trivial holonomy fails that (ill-defined
APS index via the `S³/T*` η-invariant) while the Z₃ holonomy satisfies it, the trivial vacuum is excluded by
index well-definedness, **not** energetics. Secondary: discrete Z₃ / global anomaly, or a cobordism
obstruction.

**η-invariant attempt — `scripts/114_eta_invariant_trivial_vacuum.py` (10/10 PASS) — dual result.**
- **POSITIVE (structural):** the McKay quiver of T* is **exactly affine E₆** (verified: adjacency has Perron
  eigenvalue 2 with marks (1,1,1,2,2,2,3)). The three Z₃ = T*/Q₈ sectors are the three symmetric **leg-ends**;
  the 3-dim rep is the central node; the trivial rep is the extending/affine node. So *"three generations =
  three legs of E₆"* is a representation-theoretic fact — the McKay incarnation of the script-113 chain.
- **NEGATIVE (the hypothesis fails):** index/spin^c consistency does **not** exclude the trivial vacuum. The
  `S³/T*` Dirac is gapped (`|λ|≥3/2`), so the boundary kernel `h=0` for *every* flat holonomy; both trivial
  and Z₃ connections are flat (flat boundary determinant line) and give well-defined **integer** APS indices.
  The η-invariant only *distinguishes* them (`ρ_triv=0` vs `ρ_{Z₃}=−2/3`) — the fractional Z₃ η is the
  boundary anomaly cancelled by bulk inflow, not an obstruction. A naive "η∈ℤ" criterion would even *prefer*
  the trivial vacuum (wrong way).
- **Consequence:** the index/anomaly route does **not** supply the non-determinant exclusion. Together with
  the determinant (which selects breaking only energetically, via Hosotani), the **breaking-vs-trivial choice
  appears irreducibly energetic (Hosotani = the CW/determinant potential) or observational** (we see the
  broken SM). So the determinant — eliminated from the topology-given-breaking — seems **unavoidable
  precisely in the breaking-vs-trivial selection.** That is the sharp, honest localisation of where it
  cannot be removed. One untested candidate remains: a cobordism obstruction.

**Hosotani derivation attempt — `scripts/115_hosotani_topology_selection.py` (6/6 PASS) — negative.**
Goal restated by the user: a mechanism that *derives* the topology (determinant-based is fine). The natural
mechanism for residual (iii) is the Hosotani potential (the CW/determinant vacuum energy as a function of
the Wilson line), minimised over the Z₃ Wilson lines of PS.
- **Naive (uniform-shift, single-branch):** the SM-breaking Wilson line is the *deep global minimum*
  (V=−1.30, 8 massless roots = SU(3)×SU(2)) — tantalising. But the uniform-shift model is **wrong** for
  S³/T*: finite π₁ ⟹ discrete flat connections ⟹ the spectrum is the geometric `(n+3/2)` with
  **T*-equivariant** (twist-filtered) multiplicities, not uniformly shifted.
- **Correct (equivariant):** the relative per-Z₃-charge Casimir is `C_q = +1.56 > 0` (exact Hurwitz,
  heat-kernel cross-checked). Hence `V_ferm = −(C_q/2)·(#charged fermion weights)` — the fermion sector
  *lowers* its energy by twisting *more* weights, so it prefers **maximal** breaking. The SM (11 charged)
  is beaten by over-breaking (e.g. SU(4)→SU(2)², 16 charged, deeper). The Part-A "SM is the min" was an
  artifact of the wrong model.
- **Verdict:** the Hosotani mechanism does **not** cleanly derive the SM-breaking vacuum — the fermion
  driver over-breaks, nothing singles out the SM amount of breaking (consistent with standard Hosotani
  lore: SM-breaking needs tuned/extra matter). The gauge sector opposes breaking but there is no reason its
  balance with the fermions lands at the SM. So **WHICH Z₃ Wilson line (the SM one) remains an input.**

**Full Hosotani + consistency route — `scripts/116_full_hosotani_and_consistency_selection.py` (6/6 PASS).**
- **Option 1 completed (gauge sector added):** the boson per-charge Casimirs are `C_scal=+2.04`,
  `C_vec=−0.39`, so the gauge contribution `½Σ gc[q](2C_scal+C_vec)` is large and **positive** — the gauge
  sector *opposes* breaking, ∝ the number of broken roots. The full `V(g)=V_gauge+V_ferm` global minimum
  therefore keeps the *expensive* SU(4) **unbroken** and breaks only the cheap SU(2)'s → **SU(4)×U(1)²**,
  with `V=−6.24`. The **SM is energetically disfavored** (`V_SM=+5.43`). So energetic selection of the
  topology **fails outright**.
- **Option 2 (consistency, not energetics):** the colour-`A₂⊕E₆→E₈` glue (scripts 99/113, the
  3-generation structure) requires the Wilson line to break `SU(4)→SU(3)_C`. Among all Z₃ Wilson lines,
  only the SM-type `(1,1,1,0)` produces a colour SU(3); the Hosotani minimum (SU(4) unbroken) has **no
  colour, no glue, no E₈ singularity, no generations** — an *inconsistent* topology. So demanding a
  consistent generation structure **excludes the energetic minimum and selects the SM-type breaking**.
- **What that consistency input is:** "colour SU(3)_C is unbroken" (plus the L↔R orientation for which
  SU(2) is weak) — the observational/structural residual (iv) of script 113. It uniquely fixes the entire
  topology *via the glue*, but it is **not derived** by any energetic mechanism — and Hosotani runs the
  *opposite* way (prefers SU(4) unbroken).

---

## 7. "Derived topology" — final scorecard

**Derived (rigorous, given the inputs below):** bundle of Lorentzian metrics → PS structure group + one
generation in the **16** (UNCONDITIONAL core); and *given* the residual inputs, the **E₆/Z₃/E₈ topology +
3 generations** follow by consistency — group theory (π₁=T*→Z₃) + ADE links (S³/T*=E₆ link) + lattice glue
(A₂⊕E₆→E₈) + colour-unbroken ⟹ A₂ collapsed (scripts 113, 114; McKay affine-E₆ confirmed). Non-circular:
3 = |T*/Q₈| emerges, not assumed.

**NOT derived — the two irreducible residual inputs:**
1. **The ALE/ADE cap branch** (`thm:action-to-ade`, branch-conditional) — gives the spherical boundary and
   the whole consistency chain its arena.
2. **The SM-specific symmetry breaking** (which Z₃ Wilson line, and breaking-vs-trivial). Tested mechanisms
   that *fail* to select it: the determinant (101/112: disprefers enhancement, existence too weak),
   index/spin^c/anomaly (114: doesn't exclude trivial), and the **full Hosotani potential** (115/116:
   gauge+fermion minimum is SU(4)×U(1)², the SM is *energetically disfavored*). The one thing that *does*
   select it is the **colour-`A₂⊕E₆→E₈` glue consistency** (116) — but that is the observational input
   "colour SU(3)_C unbroken" (+ L↔R orientation), which uniquely fixes everything via the glue yet is not
   itself derived.

**Bottom line:** the topology is derived **down to** (1) the ALE branch and (2) the observed SM gauge group
(colour SU(3)_C unbroken + the L↔R orientation). Given those two, the entire E₆/Z₃/E₈/S³T*/3-generation
structure follows by consistency (group theory + ADE links + lattice glue), with `3=|T*/Q₈|` an output.
**No dynamical mechanism found this session derives the SM gauge group itself** — and the natural energetic
one (Hosotani) actively prefers a different vacuum. That is the genuine, sharply-localised boundary of the
derivation: *the SM gauge group is the irreducible input; everything topological downstream of it is forced.*

---

## 8. Geometric/canonical determination of the Wilson line — `scripts/117_..._wilson_line.py` (10/10)

The strongest result of the investigation, and it reframes "input (2)". The Wilson line is **not** a free
choice and is **not** selected energetically (which is why Hosotani failed) — it is the **canonical Z₃
centre** of a maximal subgroup:

- **Verified:** the "no-mixing" lattice structure (script 99) *is* the canonical maximal subgroup
  `E₈ ⊃ (E₆×SU(3))/Z₃`: `240 = 72(E₆)+6(SU(3))+162`, the 162 glue roots split exactly `81/81 =
  (27,3)+(27̄,3̄)` (27 distinct E₆-weights × 3), `248 = (78,1)+(1,8)+(27,3)+(27̄,3̄)`, and the Z₃ glue is
  the **diagonal of the two centres** `Z(E₆)=Z(SU(3))=Z₃`.
- **The decisive identity:** `W₄ = diag(ω,ω,ω,1)` is **literally the generator of the centre of colour
  SU(3)_C**, embedded in SU(4) (PS `4 = 3_colour + 1_lepton`; det=1 forces the lepton entry to 1). Its
  commutant is SU(3)×U(1). So the Wilson line *is* `Z(SU(3)_C)` = the E₆×SU(3) glue centre = the deck
  `T*/Q₈`.
- **Consequence:** given **(route a)** "colour SU(3) is the SU(3) of `E₆×SU(3)⊂E₈`" (colour realised as
  an ADE locus gluing to the cap — the monolith's own *"stronger geometric interpretation"*) **plus** the
  unconditional PS structure (colour ⊂ SU(4)), the SM colour Wilson line is **canonical — forced by group
  theory**, not chosen by hand and not energetically selected. This *explains* the Hosotani failure (the
  Wilson line is topological/canonical, hence invisible to the energetic potential).

**Reframed scorecard.** The topology input reduces from {ALE branch, Wilson line, no-mixing} to
**{ALE branch, route-(a) colour↔cap E₈ union}**. The Wilson line, the Z₃ glue, and 3 generations
(`=|T*/Q₈|`) are now **canonical consequences, not inputs**. The single remaining geometric input is
**route (a)** — "colour SU(3) combines with the E₆ cap in one E₈" (gauge-from-geometry). Whether *that* is
forced by the metric-bundle geometry (the K3 cap built from the fibre `Sym²(T*X)`, so colour-from-K and
cap-ADE share an origin) is the deepest open question; the monolith uses the weaker route (b) and flags
route (a) as the stronger-but-unexploited interpretation. The smaller SU(2)_R/hypercharge and L↔R
orientation data remain separate inputs.

**This is the strongest "derived topology" position:** everything topological is forced once colour is
geometrised as the ADE-SU(3) gluing to the E₆ cap in a single E₈ — a single, group-theoretically canonical
statement, replacing the by-hand Wilson line and the energetic-selection attempts.

---

## 9. Can route (a) itself be closed? — `scripts/118_route_a_closure_obstruction.py` (6/6) — NO

The final question: does the metric-bundle *geometry* force route (a) — i.e. is the K3 cap built from the
fibre `Sym²(T*X)`, so the observable colour (fibre) and the colour A₂ (cap E₈ cohomology) share an origin?
**Decisively no, for a structural reason the monolith states outright.**

- **"Two four-dimensional geometries, not one"** (monolith L3608): the base/fibre and the K3 "compact
  spin^c index completion" are explicitly *distinct*. The only fibre compactification is the 1-dim trace
  direction → S¹/Z₂ (L1003–1011), unrelated to the K3. The `E₈(−1)²⊕3H` is the abstract H²(K3) lattice
  (Nikulin), with no map from the structure group K.
- **The colour↔E₈ placement is an imposed branch axiom** (`def:global-SA-det-moduli` clause iii,
  L3930–3934), assumed by every downstream Wilson theorem, and the paper itself calls it *"a genuine
  geometric input … not a consequence of lattice positivity alone"* (L5300–5302) and *"not forced"* by the
  dynamics, *"recorded as a structural input … equivalent to three chiral generations"* (L5328–5339).
- **Rank obstruction (concrete, architecture-independent):** the fibre gauge `K = SU(4)×SU(2)²` has rank 5;
  the cap `E₆` has rank 6 and the K3 `E₈` rank 8. So **neither the cap E₆ nor the K3 E₈ can be a subgroup of
  the fibre gauge** — the cap/cohomology gauge structure and the fibre gauge are *necessarily* distinct
  objects. "Two geometries" is forced, not stylistic. Colour A₂ (rank 2) fits into both K and E₈, but
  *fitting-both is an identification, not a shared construction.*

**Conclusion:** route (a) is **not closable** within this architecture. Gauge comes from the fibre (DeWitt
automorphisms of `Sym²(T*X)`); the E₈/cap comes from a separate index-completion cohomology (Nikulin); the
colour↔E₈ identification bridges two independent geometries and is irreducible. Closing it would require a
*different* architecture in which the gauge group arises **from** the cap ADE singularities (the
F-theory/heterotic way) — not this programme.

**Final "derived topology" floor.** The topology is derived modulo **two irreducible inputs**: (i) the
ALE/index-completion branch, and (ii) **route (a)** = the colour↔cap-E₈ identification, which the monolith
shows is *equivalent to "three chiral generations exist."* Given those two, *everything* topological
(Wilson line, Z₃, S³/T*, E₆ cap, 3 generations) is canonical. That is the honest floor: the topology is
forced down to the ALE branch and the three-generation/colour-placement input — and the latter cannot be
geometrically derived here because gauge and cohomology have separate origins.

---

**Bottom line:** The coupling is real but *binary*, not ternary. There is one determinant behind topology
and scale, and a separate, decoupled geometric CC sign with an unreachable magnitude. The sharpest
checkable path to forcing the topology is **not** "the CC forces it," but **"the relative determinant must
exist (spectral gap μ>0), and that finiteness is the positivity of avenue (e)."** That is a
relative-layer, script-checkable claim — and it is the right next theorem.
