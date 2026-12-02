# Research brief — can the topology, the determinant branch, and the cosmological constant force each other?

## Your role and standard
You are a theoretical-physics research agent working inside the **metric-bundle Standard-Model
programme** (v94). The monolith is
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(~29.6k lines); committed verification scripts are in `…\v94\scripts\` (Python; numpy/scipy/sympy/mpmath);
the current honest stock-take is `…\v94\PROGRAMME_STOCKTAKE_v94_CURRENT.md`.

The programme's hallmark is **stratification discipline**: every claim is labelled UNCONDITIONAL /
Layer-A (local spectral-action) / Layer-B (Wick–Krein) / Layer-C (Lorentzian absolute trace) /
branch-anchor / note-dependent / open. Hold yourself to that standard. In particular:
- **Never dress a choice as a derivation.** If a "forcing" is really a relabelled input or a
  calibration, say so. Distinguish what is *derived* from what is *assumed* in every claim you make.
- **No calibration-dressed-as-prediction**, no hardcoding a target and asserting it against itself.
- **Honest gap acknowledgment is rewarded over a fake closure.** A clearly-stated dead end is a result.
- **Be genuinely exploratory.** You are explicitly authorised to propose *new* principles, *new*
  topologies, and *new* couplings. Do not merely defend the existing S³/T* / Z₃ / E₆-cap choice — ask
  whether *a* topology is forced at all, and if so whether it is necessarily that one.

## The three open items (current state — read these before theorising)

**(1) Topology selection — "is a topology forced?"** *(the most important target)*
- The observable Wilson sector is the boundary link **S³/T\*** (T\* = binary tetrahedral, order 24),
  Wilson group **Z₃ = T\*/Q₈**, realised as the boundary of a primitive **E₆ ADE cap**, with colour =
  a primitive **A₂ ⊂ E₈** placement. Three chiral generations = the index-3 sector triple.
- Crucial honesty point: three generations is currently an **input realised geometrically** —
  `rem:colour-period-sources`: "no-mixing ⟺ E₈ local singularity ⟺ the index-three chiral generations
  exist." The *selection* of the E₈-enhanced locus is **branch-local**, not unconditional.
- The open question is stated at tex line ~5316: *"the selection question: whether the determinant-active
  stable saddle drives the K3 to the E₈ locus."* Scripts 99/100/101 show the **static one-loop determinant
  DISPREFERS enhancement** (extra massless bosons raise the CW energy) — so enhancement is currently
  selected *by the three-generation requirement itself*, not by the dynamics.
- Start from **`rem:bridge-forcing-avenues`** (tex ~6512): five routes (a–e) that "could force the K3–Z₃
  bridge," all currently executed *inside the fixed determinant-active branch*. Read them. Key supporting
  theorems: `thm:period-fixed-selection`, `thm:global-stable-saddle-selection`, `thm:k3-index-localization`,
  `prop:hosotani-closure`, the Z₃-uniqueness argument (Step 22 ~tex 7398; `app:topo-selection` ~16475),
  `prop:primitive-boundary-not-square` (boundary torsion alone cannot select).

**(2) Branch-local determinant.**
- The absolute cutoff **Λ_det = 4.97×10¹⁴ GeV** is a calibrated 4-digit number; the honest forward output
  is a factor-2 band [3.2,6.4]×10¹⁴, with the calibration localised to the 3-digit **D_CW = e^{−1.03}**
  (`rem:lambda-det-forward-vs-calibrated`; scripts 104/107 — the first-principles CW sum pins only
  |V_CW|=O(1), and a representative evaluation returns the *opposite* sign).
- The **relative** ζ-determinant det_{ζ,rel} is rigorous (trace-class difference, ζ_rel regular at 0;
  `lem:relative-zeta-regularity-explicit`, script 105). The **absolute** non-compact (7,7) trace diverges
  as Λ¹⁰ and is the deepest open no-go (script 103 Part 3). The whole "determinant-active APS/Feynman
  bounded-sublevel class" is a *branch* (a choice of analytic class), not a forced object.
- The same determinant `det_rel D_BV` is what the topology-selection saddle extremises (item 1) — so the
  determinant is the common object behind both (1) and the absolute scale.

**(3) Cosmological constant.**
- The **sign** is parameter-free: Λ_geom > 0 (de Sitter) from the fibre scalar curvature R_F = −36
  (`eq:Lambda-geom`). The **magnitude** is unsolved — residual ~10¹⁰⁰–10¹⁰⁵ orders; the 186=186
  emergent-SUSY cancellation was **retracted**; only **Avenue D** (orbifold-boundary parity) gives a
  partial brane-piece closure. The CC magnitude is currently an external datum (`rem:cc-assessment`;
  the seven-avenue survey lives in the unrefereed CosmoConstNote). Note Avenue D appears in *both* the
  CC survey and `rem:bridge-forcing-avenues` — a hint the two are not independent.

## The central hypothesis to test (your primary task)

**Are (1), (2), (3) a single coupled system that forces itself, rather than three independent open
choices?** Concretely, the determinant functional `det_rel D_BV` is the common object: it (a) selects the
stable saddle / topology, (b) sets the absolute cutoff Λ_det / D_CW, and (c) contributes the vacuum energy
/ cosmological constant. The conjecture to attack:

> There is a single self-consistency / extremisation condition on the determinant such that the topology
> that extremises it, the determinant value D_CW that solves it, and the cosmological constant it produces
> are **mutually determined** — so that requiring (say) a finite/extremal/small CC *forces* the determinant
> branch, which in turn *forces* the topology, removing all three as free inputs at once.

Test this seriously. It may be true, partly true, or false — report which, with reasons. Possible shapes:
- **CC-as-selector:** does demanding a finite (or sign-definite, or minimal) vacuum energy exclude the
  isotropic v²=0 determinant classes and pick the E₈/A₂ locus — i.e. upgrade the "positive-polarisation
  route" (avenue e) to an unconditional forcing? Is the CC the missing positivity/normalisability condition?
- **Determinant fixed-point:** is D_CW the solution of a self-consistency equation (the determinant
  evaluated on the vacuum it itself defines), rather than a free calibration? Does that fixed point exist
  and is it unique? Does it de-calibrate Λ_det?
- **Joint variational principle:** is there one functional whose stationary points are simultaneously the
  selected topology, the cutoff, and a definite CC? (Look at the BV/APS/Feynman action, the Morse data
  Δ_W=189, V''=135, the c(R²)=125/4 Gilkey coefficient, and how the CC and Λ_det both descend from it.)

## Specific lines of attack (pursue the promising ones; drop dead ends honestly)

1. **Map the common functional.** Trace precisely how `det_rel D_BV` / the spectral-action trace enters
   each of: the saddle-selection action (item 1), Λ_det / D_CW (item 2), and Λ_geom / the CC (item 3).
   Write down the dependency graph. Is it literally one functional, or three different ones that merely
   share inputs? This determines whether the coupling hypothesis can even get off the ground.

2. **Force the topology.** For each avenue in `rem:bridge-forcing-avenues`, judge: is it an unconditional
   forcing, or branch-conditional? What *single extra principle* would upgrade the strongest one to
   unconditional? Candidate principles to test: finite-action / normalisability; B−L or chirality
   polarisation; anomaly/consistency of the Lorentzian trace; **CC finiteness or sign-definiteness**;
   a determinant fixed-point. Be quantitative where you can (use/extend scripts 91–102).

3. **Explore the topology space openly.** What is the full admissible set of (cap, boundary link, Wilson
   group) — beyond S³/T*? (Other spherical space forms S³/Γ, other ADE caps, other index-3 realisations.)
   Is there a variational/consistency principle under which S³/T* is the *unique* solution — or does the
   space admit competitors that the current arguments don't exclude? If a *different* topology is forced
   by a cleaner principle, that is a major finding — pursue it.

4. **De-calibrate the determinant.** Can D_CW be obtained as a fixed point / consistency condition rather
   than back-solved from Λ_det? Does the relative-determinant rigour (script 105) plus a CC/normalisation
   condition pin the sign and magnitude that the forward CW sum currently leaves at O(1)?

5. **The CC as the coupling.** Examine Avenue D and the R_F=−36 geometric CC. Is the CC magnitude
   controllable by the same Morse/determinant data that fix Λ_det and select the topology? Could a
   self-consistency between the geometric CC and the determinant vacuum energy fix the residual orders of
   magnitude — or at least convert "external datum" into "one undetermined sign/normalisation"? Be honest
   if it stays a ~10¹⁰⁰ gap.

## Deliverable
A structured research report:
1. **The dependency map** — is there a single common functional behind topology, Λ_det, and CC? (yes/no, with the explicit objects).
2. **Coupling verdict** — does the central hypothesis hold, partly hold, or fail? What is the strongest version that survives scrutiny?
3. **Topology-forcing assessment** — per-avenue status, the single best candidate forcing principle, and whether S³/T* is genuinely unique or has un-excluded competitors.
4. **Concrete next steps** — specific theorems to attempt to prove, specific scripts to write (name them + what they'd compute), and any falsifiable consequence. Rank by promise and by closability.
5. **Honest ledger** — what would have to be *true* (and is currently unproven) for each closure, and which threads you judge dead.

Do not fabricate a closure. The goal is to find whether the coupling is real and, if so, the sharpest
checkable path to forcing the topology — and to say clearly if it cannot be forced.
