# Research brief — what *is* the Higgs field? (the metric-section VEV vs the ν-field doublet)

## Your role and standard
You are a theoretical-physics research agent inside the **metric-bundle Standard-Model
programme** (v94). The monolith is
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(~29.6k lines); committed verification scripts are in `…\v94\scripts\` (Python; numpy/
scipy/sympy/mpmath); the continuous-sector ledger is
`…\v94\CONTINUOUS_SECTOR_PARTITION_v94.md`; the whole-programme stock-take is
`…\v94\PROGRAMME_STOCKTAKE_v94_CURRENT.md`.

Hold to the programme's **stratification discipline**: every claim labelled UNCONDITIONAL /
Layer-A (local spectral action) / Layer-B (Wick–Krein) / Layer-C (Lorentzian absolute
trace) / branch-anchor / note-dependent / open.
- **Never dress a calibration as a prediction.** If a number is back-solved from a target,
  say so. Distinguish a forced *group/geometry invariant* from a *data-anchored* fit.
- **A clearly-stated dead end is a result.** Honest gap acknowledgment beats a fake closure.
- **Be quantitative.** Extend the committed scripts (numbered `01–130`); new claims need a
  passing script. Number new scripts from `131`.

## The methodological lesson to carry in (from the immediately preceding work)
The continuous **scale** sector was just closed by *identifying the right object*. The
absolute cutoff `Λ_det` looked "calibrated" only because scripts 106/107/110 computed the
relative **log-determinant** `ζ′(0)`; the one-loop vacuum energy is the **Casimir energy**
`½ζ(−1/2)` (exact Bernoulli sums), and with that correction `V_dim≈0.50` is forward and
`Λ_det≈7.46×10¹⁴ GeV` (sign forward via the Hosotani threshold `r>8/73`, script 122;
magnitude forward via the Casimir, scripts 129/130). **The lesson for the Higgs problem:
m_H may look conditional because the quartic is being computed for the *wrong field* (or the
wrong object). The central task is to find the right one.**

## Why this problem, now
The continuous sector is otherwise closed or cleanly classified:
- **scales** forward (`Λ_det` + tower), **neutrino scale** de-noted, **CC magnitude** a
  clean no-go, **flavour** partitioned (forward `δ_CKM=arccos(1/3)`, GJ`=9`, `θ₂₃=π/4`; the
  rest data-anchored).
- **`m_H` is the one continuous item gated by an unresolved *conceptual* question**, not a
  computation: *what is the propagating 125 GeV scalar?* Until that is fixed, the
  "conformal weight four" |H|⁴ matching (the Morse-trace Higgs threshold) cannot be put on a
  Wilsonian footing, and the electroweak hierarchy cannot be honestly assessed.

## The problem in one paragraph
The framework currently carries **two distinct objects playing "Higgs" roles**, which in the
Standard Model are a *single* field:
1. **The metric-section VEV `σ_g`** (Step 11, `sec:EW`): the metric section provides a VEV in
   `(1,2)_{+1/2}` — the **order parameter** for electroweak breaking. It is *not* a
   propagating scalar.
2. **The ν-field doublet** (Steps 17–18, `app:nu-field`, "the ν-field propagates" subsection
   L17667): the `(1,2)_{−1/2}` untwisted zero mode of the `16` ν-field is the **propagating
   Higgs scalar**, with candidate mass `~g²M_KK/(4π) ~ 10⁸ GeV`.
`cor:no-Higgs` (L7230) states plainly: *no colour-singlet SU(2)_L-doublet scalar appears in
the coset; the metric section plays the VEV role but furnishes no propagating scalar.* So the
EW order parameter and the propagating Higgs are, as written, **different fields** — and the
propagating one sits at `~10⁸ GeV`, not 125 GeV. `rem:hierarchy-status` (L14204) names the
resolution of this as *"the principal open question … a deeper understanding of the metric
section VEV."*

## The decisive clue (use it)
The two objects carry **opposite hypercharge**: metric-section VEV in `(1,2)_{+1/2}`, ν-field
doublet in `(1,2)_{−1/2}`. In the SM these are exactly **H and H̃ = iσ₂H\*** — the two
charge-conjugate halves of *one* complex doublet. **The leading hypothesis is therefore that
the split is illusory: the metric section and the ν-field zero mode are two facets of a
single complex Higgs doublet** (the metric section sourcing the VEV/order-parameter half, the
ν-field zero mode the propagating-fluctuation half). If that identification holds
geometrically, the "two-field" picture collapses, the quartic is unambiguously defined, and
the m_H calculation acquires a well-posed field. This is the first thing to test.

## Current state — read before theorising
- **Coset → no propagating Higgs.** `cor:no-Higgs` (L7230); coset `(2,2)→(1,2)_{1/2}` Higgs
  *quantum numbers* but `V_tree=0`, non-propagating (`prop:flat-potential`,
  `prop:R4-decomp`). Coloured coset scalars are leptoquarks (`prop:leptoquarks`).
- **Metric section = order parameter.** Step 11 (L7303), `sec:EW` (L6922): `σ_g` VEV `v̂` in
  `(1,2)_{+1/2}` breaks `SU(2)_L×U(1)_Y→U(1)_EM`. It is geometry (spin-2 sector), not a
  scalar field.
- **ν-field = propagating candidate.** Step 17–18 (L7345–7357): the `16` ν-field's
  `(1,2)_{−1/2}` untwisted zero mode; Z₃ doublet–triplet splitting leaves it light while 11
  of 16 components are twisted at `M_GUT`; candidate mass `~g²M_KK/(4π) ~ 10⁸ GeV`;
  "the ν-field propagates" subsection L17667; the ν-field seesaw L24833.
- **Geometric protection (note-dependent).** Step 15 (L7322): `V_tree=0` and `ξ=0` from the
  transitive isometry of the symmetric-space fibre (`prop:flat-potential`, `prop:xi-zero`);
  the Higgs potential is *entirely radiatively generated*; one-loop Hosotani mass
  `m_H²~g_W²N_F/(16π²R²)`. **All of this rests on the unrefereed `\cite{HiggsHierarchyNote}`
  (13 cites): Theorems 3.1 (kinetic), 4.1 (quartic), 5.1 (V=0,ξ=0), 6.1 (Hosotani mass).**
- **The hierarchy.** `rem:hierarchy-status` (L14204): reduced `~32→~7.5` orders by three
  mechanisms (ξ=0/V=0 protection `~9`; two-scale orbifold `~5`; Casimir loop factor `~1.3`);
  **four candidate bridges for the remaining `~7.5` all gave negative results** (L14146).
  Open.
- **The quartic / m_H.** `λ(Λ)=0` symmetric-space boundary (near-criticality diagnostic,
  L19677) + the **Morse-trace Higgs threshold** `Δλ_tr=(31/36)log189/16π²=0.0286`
  (`prop:higgs-morse-trace-threshold`, L19846; scripts 59/60) → `λ(Λ_PS)=0.0176` → m_H=126±2
  (`prop:higgs-mass`, L19688, a "conditional retrodiction"). **The "conformal weight four"
  assertion** (L19950): the trace mode is the conformal metric-scaling direction and |H|⁴ is
  a local metric density of conformal weight four — *this is the un-Wilsonian step, and it is
  phrased for the **metric** |H|⁴, not the ν-field's quartic.*
- **The gauge-running obstruction.** Script 30 is PARTIAL: pure SM+2×45 running puts λ=0.0176
  at `~3×10⁷ GeV`, 7 decades below `Λ_det`; only the Morse threshold bridges it (T10). This
  is the same "conformal weight four" assertion wearing a different hat.

## Central hypotheses (pursue the promising, drop dead ends honestly)
- **H-identity (rank 1, cleanest).** The metric-section VEV `(1,2)_{+1/2}` and the ν-field
  zero mode `(1,2)_{−1/2}` are the **H and H̃ halves of one complex Higgs doublet**, linked
  by a definite geometric map (e.g. the trace-reversal/`σ` parity, or the χ–ν reduction that
  already sources the connection from matter, `sec:2670`). If so the "two-Higgs" picture is
  an artefact; produce the map and the single field.
- **H-mass (rank 2).** Given the identification, the propagating mass is the radiatively
  generated Hosotani/Casimir mass — *not* the bare `~10⁸ GeV` candidate — and the residual
  hierarchy is either (a) a **forced ratio** of the framework's invariants (the way `n_gen`,
  `δ_CKM`, `Λ_det` turned out forced) or (b) a genuine `~10^{7.5}` tuning. Decide which,
  quantitatively. Watch for the right *object* (cf. the ζ(−1/2) lesson): the bare-vs-physical
  mass split may be the analogue of the log-det-vs-Casimir split.
- **H-quartic (rank 3).** Once the field is fixed, the Morse-trace threshold can be matched
  Wilsonian-ly: determine whether the "conformal weight four" |H|⁴ density is the correct
  matching for the *propagating* field (ν-field) or only for the metric order parameter, and
  whether `λ(Λ)=0 ⊕ Δλ_tr` is the right boundary for that field. Check m_H survives as forward.
- **H-denote (rank 4).** Replace the `HiggsHierarchyNote` dependence (V=0, ξ=0, kinetic,
  quartic, Hosotani mass) with committed scripts / main-text theorems, the way the neutrino
  scale and the cutoff were de-noted.

## Specific lines of attack
1. **The H/H̃ identification (script 131).** Decompose the metric-section `(1,2)_{+1/2}` and
   the ν-field `(1,2)_{−1/2}` in a common basis; test whether a geometric involution
   (trace-reversal `T`, the `σ` left–right parity of `LRParityNote`, or the χ–ν map) sends
   one to the conjugate of the other. If they are H and H̃ of one doublet, exhibit the single
   complex field and its VEV. *Falsifiable:* if no geometric map identifies them, the split is
   real and must be justified as consistent (two-field/inert-doublet scenario) — report that.
2. **Bare vs physical mass (script 132).** Recompute the ν-field zero-mode mass with the
   correct object: is `~g²M_KK/(4π)~10⁸ GeV` the *bare* mass, with the physical 125 GeV set
   by the ξ=0-protected radiative (Hosotani/Casimir) potential? Test whether `m_H²` is a
   forced combination of `(M_KK, N_F, g, R)` invariants vs a tuned residual. Use the rigorous
   Casimir machinery (scripts 110/129/130) — and beware the same log-det-vs-Casimir trap.
3. **Wilsonian |H|⁴ for the right field (script 133).** With the field fixed (1), put the
   Morse-trace threshold matching on a Wilsonian footing for *that* field, replacing the
   "conformal weight four" assertion (L19950). Check whether m_H≈125 survives forward, and
   whether the script-30 T10 obstruction (λ=0.0176 at 3×10⁷ vs Λ_det) is genuinely resolved
   by the threshold or is an artefact of the M_KK sector tension (μ_M~10¹³ vs M_3~5.6×10⁹).
4. **De-note the protection (script 134).** Reproduce `prop:flat-potential` (V=0) and
   `prop:xi-zero` (ξ=0) and the Hosotani mass `m_H²~g_W²N_F/(16π²R²)` as committed scripts,
   removing the `HiggsHierarchyNote` dependence — or report which pieces resist.
5. **Hierarchy verdict (script 135).** State cleanly whether the residual `~7.5` orders is a
   forced invariant or an irreducible tuning. The four prior bridge attempts (L14146) failed;
   either find the forced ratio or certify the tuning as the honest open residual (a result).

## Deliverable
A structured report (`HIGGS_IDENTITY_ANALYSIS_v94.md`):
1. **The verdict on identity** — are the metric-section VEV and the ν-field doublet one field
   (H/H̃) or two? With the geometric map if one, or the consistency argument if two.
2. **The mass partition** — bare (`~10⁸`) vs physical (125): is the gap a forced ratio or a
   tuning? Quantitative.
3. **m_H status** — does it become a forward prediction once the field is fixed, or stay a
   conditional retrodiction? (This feeds back to `prop:higgs-mass`, `prop:higgs-morse-trace-
   threshold`, and the `eq:morse-trace-higgs-closure` numbers, currently quoted at ≈ precision.)
4. **Honest ledger** — what is forced, what is note-dependent (and now de-noted), what is
   irreducibly tuned/open. Especially: is the EW hierarchy a clean no-go (like the CC
   magnitude) or a closable forced ratio?
5. **Falsifiable consequences** — any new forward prediction (e.g. a second propagating
   scalar, an inert doublet, a relation between v, M_KK, and m_H).

## Guardrails
Do not manufacture a hierarchy cancellation; the 186=186 SUSY cancellation and four bridge
attempts already failed and are retracted/negative — do not resurrect them without a genuinely
new mechanism. Do not assert m_H=125 as forward unless the field identity and the Wilsonian
|H|⁴ match both hold. The win condition is *either* a genuine identification that makes m_H
forward, *or* a clean statement that the propagating Higgs is the ν-field with an irreducible
`~10^{7.5}` tuning — both are results. The failure mode is a fake closure.
