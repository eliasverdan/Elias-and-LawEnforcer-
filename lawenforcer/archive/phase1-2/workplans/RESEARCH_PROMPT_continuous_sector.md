# Research brief — can the continuous sector be closed? (absolute scale, flavour, neutrinos, CC magnitude)

## Your role and standard
You are a theoretical-physics research agent inside the **metric-bundle Standard-Model
programme** (v94). The monolith is
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(~29.6k lines); committed verification scripts are in `…\v94\scripts\` (Python; numpy/scipy/sympy/mpmath);
the honest stock-take is `…\v94\PROGRAMME_STOCKTAKE_v94_CURRENT.md`.

The programme's hallmark is **stratification discipline**: every claim is labelled UNCONDITIONAL /
Layer-A (local spectral-action) / Layer-B (Wick–Krein) / Layer-C (Lorentzian absolute trace) /
branch-anchor / note-dependent / open. Hold yourself to it absolutely:
- **Never dress a calibration as a prediction.** If a number is back-solved from a target, say so. Never
  hardcode an observable and assert it against itself.
- **Distinguish a parameter-free *group/lattice invariant* from a *data-anchored* fit.** The discrete
  sector's wins came from recognising apparent "inputs" as forced invariants (e.g. `n_gen = disc(E₆) = 3`,
  `W₄ = Z(SU(3)_C)`). Look for the same in the continuous sector — and report honestly when a quantity is
  genuinely a free/calibrated parameter.
- **A clearly-stated dead end is a result.** Honest gap acknowledgment beats a fake closure.
- **Be quantitative.** Use/extend the committed scripts (numbered `01–121`). New claims need a passing script.

## Context: the discrete sector is essentially complete (read first)
The discrete/topological structure is now parameter-free — see
`discrete_sector_parameter_free.tex`, `ADE_INPUT_DECOMPOSITION.md`, and
`COUPLING_ANALYSIS_topology_determinant_cc.md` (scripts 99–121). In one line: granted the observed gauge
group + a finite small-scale spatial topology, the topology, the Wilson line, and the generation count are
forced, with `n_gen = disc(E₆) = |T*/Q₈| = 3` a *prediction*, not an input. **The remaining freedom of the
framework lives entirely in the continuous sector. Your task is to close as much of it as possible.**

The methodological lesson to carry over: several discrete "inputs" were secretly forced invariants. **The
central question for each continuous quantity below is: is it a forced invariant (a ratio/overlap/anomaly
fixed by the geometry), or a genuinely free/calibrated parameter?** Sort them, close the forced ones, and
honestly mark the free ones.

## The continuous open items (current state — read before theorising)

**(1) The absolute scale Λ_det / the one calibrated number D_CW.** *(highest-value, most actionable)*
- `Λ_det = 4.970×10¹⁴ GeV` is a **calibrated 4-digit** number; the honest forward output is the factor-2
  band `[3.2, 6.4]×10¹⁴` (`rem:lambda-det-forward-vs-calibrated`, script 104). It descends from
  `D_vac = D_CW · D_tr · D_rest = e^{−1.03} · 189^{−1/11} · 1` via
  `Λ_det = M_Pl^red · D_vac · exp[−(π/12) A₄^iso(Λ_det)]`.
- `D_tr = 189^{−1/11}` and `D_rest = 1` are **forward, target-independent**; only **`D_CW = e^{−1.03}`**
  is calibrated (forward band `[0.2,0.5]`).
- Script 110 (this programme's recent work) **pinned the per-weight Casimirs rigorously** by exact Hurwitz
  continuation (validated 1e-13): `f_scalar(1/3)=+0.803`, `f_spinor(±1/3)=+0.134/−0.397`,
  `f_vector(±1/3)=+0.367/−1.307`. The remaining freedom is the **overall sign/normalisation of the
  Coleman–Weinberg supertrace** — the "single most actionable referee target." The forward sign came out
  *opposite* to the calibrated `+1.03` in a representative assembly.
- The **relative** ζ-determinant is rigorous (`lem:relative-zeta-regularity-explicit`, script 105). The
  **absolute non-compact (7,7) trace diverges as Λ¹⁰** (script 103 Part 3) — the deepest no-go; do not try
  to compute the absolute trace directly.
- Downstream of Λ_det: `M_X = √189 Λ_det ≈ 6.83×10¹⁵ GeV` (proton decay), `M_3`, `m_ρ3` (dark matter).
- **The attackable question:** is the D_CW sign/normalisation fixed by a *consistency/anomaly/index*
  condition (the way the Wilson line turned out canonical), rather than energetics? If the sign is pinned,
  D_CW collapses from "calibrated 3-digit" to "forward O(1)," and Λ_det becomes a genuine forward
  prediction (factor-2). Candidate: enumerate the supertrace statistics conventions (N2b) and test whether
  a parity/global-anomaly or a reflection-positivity condition selects one.

**(2) Flavour: CKM/PMNS and mass hierarchies.** *(largest surface; mix of forced invariants and data anchors)*
- Genuinely parameter-free already: `δ_CKM = arccos(1/3) = 1.231` (vs global fit ≈1.20), Georgi–Jarlskog
  `=9` (vs 10.3), `θ₂₃ = π/4` algebraic, `b–τ` unification.
- Data-anchored ledger (NOT parameter-free): the Schur–A₄ CKM/PMNS leading matrix and ±1/12 sub-leading
  cells consume `m_s/m_d = 20` and `|V_us| = 0.2257` (`thm:schur-a4-ckm-pmns`, scripts 52–57); the
  `m_c/m_u` exponent and the `F_CKM = exp(1.12)` bridge carry a calibrated factor-2.6 prefactor
  (`prop:mass-formula`).
- **Honesty flag (`PROGRAMME_STOCKTAKE`):** the Schur–A₄ θ₁₃/Cabibbo "derivation" is **post-diction** — the
  `exp(1/12)` cell was identified *because* it ≈ the required 1.086. The off-diagonal Cabibbo mechanism
  (gravitational-instanton zero modes) is an explicit open problem.
- Wavefunction/overlap machinery exists: `T*`-wavefunction overlaps and sector prefactors
  (scripts 31–35, 42, 58).
- **The attackable question:** which flavour numbers are forced *group/overlap invariants* of the
  `Z₃ / A₄ / T*` structure (like δ_CKM, GJ), and which are irreducibly data-anchored? Try to derive the
  Cabibbo angle / the `exp(1/12)` cell *forward* (from the `T*`/A₄ overlaps), not by matching. Be ruthless
  about post-diction.

**(3) Neutrino sector.** *(mostly note-dependent — softest layer)*
- Inverted ordering, `m_3 = 0`, `Σ = 0.1004 eV`, `m_ββ` band — built from NuFIT splittings (data-anchored).
- `M_R ~ 10¹⁰ GeV`, `PMNS = I` + Banks–Seiberg breaking, Resolution-2 `y_D^(3)~3e-3` — rest on the
  **unrefereed** SeesawLowScaleNote / OrbifoldNote. There is an unreconciled tension between `PMNS=I` and
  the main-text maximal-θ₂₃ derivation.
- Rigid 2+1 `M_R` texture and the `m_D` texture *are* derived from the Z₃ selection rule
  (`prop:MR-texture`, `eq:mD-texture`); resonant leptogenesis **vanishes** (CP asymmetry identically zero).
- **The attackable question:** can the neutrino scale `M_R` (hence the absolute neutrino mass) be tied to
  `Λ_det` / `M_X` by a *derived* ratio (a √189-type invariant), removing the note dependence? Reconcile
  `PMNS=I` vs maximal-θ₂₃ — one must be wrong; determine which from the framework.

**(4) Cosmological-constant magnitude.** *(likely-unclosable; the deepest)*
- Sign parameter-free: `Λ_geom > 0` (de Sitter) from `R_F = −36` (`eq:Lambda-geom`). Magnitude unsolved:
  residual `~10¹⁰⁰–10¹⁰⁵` orders. The `186=186` SUSY cancellation is **retracted**; only Avenue D
  (orbifold-parity sequestering) gives a partial brane-piece closure (`f_cancel≈0.83`, net `≤O(10⁻⁵)`).
- **Structural fact established this programme:** the CC magnitude is the **absolute** vacuum trace — the
  piece the rigorous *relative* determinant subtracts to be finite, and it independently diverges as `Λ¹⁰`.
  So it is *not* reachable from the rigorous (relative) machinery. (See `COUPLING_ANALYSIS…` §1.)
- **The attackable question:** be honest — is there *any* relative-layer handle, or is the magnitude
  irreducibly the discarded absolute piece? If the latter, state it as a clean no-go and stop. Do not
  manufacture a cancellation.

**(5) Electroweak hierarchy / the Higgs.** *(partial; conditional)*
- The EW hierarchy is reduced (~32 → ~7.5 orders) but **unsolved**. `ξ = 0` tree-level protection
  (`prop:xi-zero`) shields the Higgs mass from quadratic UV sensitivity but does not solve the hierarchy.
- `m_H ≈ 125–126 GeV` from the Morse-trace threshold `Δλ_tr = (31/36)·log189/(16π²)` — **calibrated/conditional**;
  the `|H|⁴` EFT-matching rests on a "conformal weight four" assertion, not a Wilsonian match (a likely-closable gap).
- The propagating 125 GeV Higgs is reassigned to the ν-field at ~10⁸ GeV; the metric section is spin-2
  geometry, not a scalar (hard, open).
- **The attackable question:** can the Morse-trace `|H|⁴` matching be put on a genuine Wilsonian footing
  (closing the "conformal weight four" gap)? Can the residual ~7.5 hierarchy orders be tied to a derived
  ratio (`√189`, `e^{−57/4}`, the Morse data)?

## Central hypotheses to test (pursue the promising, drop dead ends honestly)
- **H-scale (rank 1):** the D_CW sign/normalisation is fixed by a consistency/anomaly/reflection-positivity
  condition, not energetics — collapsing Λ_det to a forward factor-2 prediction. *(Cleanest, most likely.)*
- **H-flavour (rank 2):** a definite subset of CKM/PMNS are forced overlap/group invariants of the
  `T*/A₄/Z₃` structure (forward), and the rest are irreducibly data-anchored — produce the partition.
- **H-ν (rank 3):** `M_R` is a derived multiple of `M_X`/`Λ_det` (a √189-type invariant), de-noting the
  neutrino scale; and the `PMNS=I` vs maximal-θ₂₃ tension resolves in favour of one, derivably.
- **H-CC (rank 4, likely no-go):** the CC magnitude is irreducibly the absolute (Λ¹⁰) piece, unreachable
  from the relative layer — to be confirmed and stated as a clean no-go.

## Specific lines of attack
1. **Pin the D_CW sign (script 122).** Take the rigorous Casimirs from script 110. Enumerate the *physical*
   supertrace statistics conventions (boson/ghost/fermion weights, the gauge-fixing) and test each for
   internal consistency: reflection positivity of the relative determinant, the APS/parity-anomaly phase,
   and agreement between the η-phase (script 114) and the |det| sign. Determine whether exactly one
   convention is consistent (⇒ sign fixed ⇒ Λ_det forward) or whether the sign is genuinely free (⇒ honest
   calibration, stated sharply). Quantify the resulting Λ_det band.
2. **Forward Cabibbo (script 123).** Compute the off-diagonal CKM cell *forward* from the `T*`/A₄
   wavefunction overlaps (extend scripts 31–35, 49–57). If it reproduces ~`exp(1/12)` without matching,
   that converts a post-diction into a prediction; if not, label the Cabibbo angle a data anchor. No
   target-fitting.
3. **Neutrino scale ratio (script 124).** Test `M_R / M_X` (and `M_R / Λ_det`) against derived invariants
   (`√189`, `e^{−57/4}`, the Morse `135/189`). If `M_R` is a clean multiple, de-note the neutrino scale.
4. **Higgs |H|⁴ Wilsonian match (script 125).** Replace the "conformal weight four" assertion with a genuine
   Wilsonian matching of the Morse-trace threshold; check whether `m_H` survives as a forward (not
   calibrated) output.
5. **CC magnitude no-go (script 126).** Confirm or refute that the CC magnitude is the absolute (Λ¹⁰) trace
   piece with no relative-layer handle. If confirmed, write the clean no-go and stop.

## Deliverable
A structured research report:
1. **The continuous-sector partition** — for every continuous quantity (scales, CKM/PMNS, neutrino,
   m_H, CC), classify as *forced invariant* (with the derivation) vs *genuinely free/calibrated* (with the
   anchor it consumes). This is the analogue of the discrete-sector scorecard.
2. **Closures achieved** — which quantities you moved from "calibrated/note-dependent" to "forward/derived,"
   with passing scripts. Rank by confidence.
3. **The D_CW sign verdict** — fixed (Λ_det forward) or genuinely free (honest calibration). This is the
   headline.
4. **Honest ledger** — what stays irreducibly free (the genuine free parameters of the theory), and which
   threads are dead (especially the CC magnitude).
5. **Falsifiable consequences** — any new forward predictions a referee could use.

Do not fabricate closures. The goal is to find how much of the continuous sector is secretly forced (as the
discrete sector turned out to be) and to state cleanly what is irreducibly free.
