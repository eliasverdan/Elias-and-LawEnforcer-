# v94 Metric-Bundle ToE — Whole-Programme Stock-Take (current: 2026-06-29)

**Supersedes** `PROGRAMME_STOCKTAKE_v94_2026-06-26.md` (archived). That version predated
the generation-count derivation (sc. 121), the continuous-scale closures (sc. 122–130),
the Higgs / strong-CP / PMNS de-noting arc (sc. 131–139), and the **input-surface
minimisation** (sc. 148–151): the colour-`A₂⊂E₈` placement (**I3**) is now certified as
the *unique* placement consistent with observed colour `SU(3)` + 3 chiral generations
(sc. 148), and the formerly "imported" compact K3 spin^c index theorem is reduced to
standard index theory applied to the **same** lattice as I3 (sc. 151); and the
*existence* of the compact spin^c completion is itself a theorem
(`Omega^{spin^c}_3=0` + Kronheimer, sc. 152); and a three-step frontier analysis
(sc. 153–155) reduces the one remaining identification (the I3 bridge) to its sharpest
form and **certifies it irreducible** within the architecture (it is a single `Z₃`
identification — gauge colour-centre with geometric boundary-deck — not forced, since
`Z(SU(3)_C)≠Z(E₆)`; deriving it needs a gauge-from-ADE / F-theory architecture) — neither is a
free input. This refresh folds all of those in. Companions:
`CONTINUOUS_SECTOR_PARTITION_v94.md`, `HIGGS_IDENTITY_ANALYSIS_v94.md`,
`STRONG_CP_DENOTE_v94.md`, `COUPLING_ANALYSIS_topology_determinant_cc.md`,
`ADE_INPUT_DECOMPOSITION.md`, `INPUT3_COLOUR_E8_LOCUS_v94.md`,
`K3_INDEX_IMPORT_REDUCTION_v94.md`, `COMPLETION_EXISTENCE_DERIVATION_v94.md`.

Script surface: the numbered core `01–124, 126–155` is committed and passing in
`v94/scripts/` (125 is intentionally vacant — the Higgs `|H|⁴` slot it was reserved for
became sc. 131–137). Plus the `verify_*` named scripts. **NEW (2026-06-28/29):** the
colour-locus uniqueness + dynamical-determinant + anomaly suite `sc. 148–150` (companion
`INPUT3_COLOUR_E8_LOCUS_v94.md`), the K3-index-import reduction `sc. 151`, and the
completion-existence derivation `sc. 152` (companions `K3_INDEX_IMPORT_REDUCTION_v94.md`,
`COMPLETION_EXISTENCE_DERIVATION_v94.md`), and the **bridge-frontier** push `sc. 153–155`
(Avenue A shared-construction, Avenue B matter-consistency, Phase-2b `Z₃` no-go; companions
`FRONTIER_AVENUE_A_bubble_bridge_v94.md`, `FRONTIER_AVENUE_B_matter_consistency_v94.md`,
`FRONTIER_AVENUE_B_phase2b_nogo_v94.md`) — which certifies the last discrete input irreducible
and surfaces a framing point (the `E₈/E₆` `SU(3)` factor acts as family; colour sits in `E₆`;
`Z(SU(3)_C)≠Z(E₆)`).

---

## 0. One-paragraph state

The **discrete / group-theoretic skeleton is essentially complete and parameter-free**:
from "configuration space = bundle of Lorentzian metrics" plus four structural inputs, the
chain to Pati–Salam → one chiral **16** generation → SM via the unique minimal Z₃ Wilson
line → **generation count 3 = disc(E₆)** is a connected stack of machine-checked theorems,
with no free discrete / topology / generation parameter. The **discrete input surface is now
provably minimal**: the colour-`A₂⊂E₈` placement (I3) is certified the *unique* configuration
consistent with observed `SU(3)` + 3 generations (sc. 148, = the chiral-matter input itself),
and the once-"imported" K3 spin^c index theorem is reduced to standard index theory on the
*same* lattice (sc. 151) — so the discrete sector rests on two postulates + one identification,
not four free inputs. The **continuous sector has
collapsed to one calibrated scale** (Λ_det, now forward in sign and pinned to ~20% in
magnitude), a handful of forward flavour/mixing invariants, and a residue of data anchors.
This session **de-noted the three largest companion notes** (Higgs protection, strong CP,
PMNS) and made **m_H a forward prediction given v**. The honest residuals are now: the
**EW hierarchy** (an open tuning), the **absolute flavour/neutrino spectra** (data-anchored),
the **CC magnitude** (a confirmed no-go), and the **single-functional matter theorem** (open).

---

## 1. The defensible vs unsupported claim

**DEFENSIBLE (what the paper earns).** Given four explicit inputs (I1–I4, §5), the kinematic
chain from the metric bundle to one chiral Pati–Salam generation in the **16**, gauge group
SU(4)×SU(2)_L×SU(2)_R broken to the SM by a unique minimal Z₃ Wilson line, with a
**parameter-free generation count of three** (= disc(E₆), sc. 121), is a chain of
representation-, Lie-, Clifford- and lattice-theory theorems, each verified by a committed
script. On top of this sit a growing set of **forward outputs**: the de Sitter CC **sign**
(R_F=−36); the scale tower `M_X=√189 Λ`, `M_3=√135 e^{−57/4} Λ`, `m_ρ3=(7/2)M_3` with a
**forward Λ_det** (sign + ~20% magnitude); `b₀(SU(4))=0`; `δ_CKM=arccos(1/3)`;
the **Cabibbo texture** (rank-one GST + `A₄ exp(1/12)` + Z₃-triality) and `|V_us|` forward
to ~15% via `tanθ_d=3√(m_e/m_μ)` (sc. 143); `θ₂₃=π/4` maximal + reactor–Cabibbo `θ₁₃`;
**m_H≈125 GeV forward given v**; strong-CP `θ̄_tree=0` with forward `θ̄~9×10⁻²²`; the
Starobinsky (n_s,r) shape. *(The GJ factor `=9` is the SU(4) B−L Clebsch — a parameter-free
relation tested at 15%, 9 vs 10.3 — but its **geometric** derivation is a clean obstruction,
sc. 147: the exact `T*` overlaps give only √2; the magnitude 9 is an import, Tier-3 #11.)*

**UNSUPPORTED (what it must NOT be read as).** A full parameter-free SM. It does **not**
derive: (i) the **absolute scale** — Λ_det is one calibrated number (forward to ~20%, the
3-digit `D_CW` still O(1)-calibrated); (ii) the **absolute flavour spectrum** — light-fermion
masses and the Cabibbo angle are data anchors; (iii) the **absolute neutrino spectrum** —
ordering, m₃=0, splittings, and the `y_D` scale; (iv) the **CC magnitude** — a confirmed
no-go; (v) the **EW hierarchy** — an unsolved ~6.5-order tuning. Each is labelled honestly.

---

## 2. The unconditional core (rep/lattice theory, given I1–I4, script-verified)

**Kinematic spine.** Bundle `Y¹⁴→X⁴`, fibre `Sym²(T*X)=R¹⁰`, DeWitt `G_λ`, signature
`(6,4)` for λ<−1/4 (sc. 01); max compact `K=SO(6)×SO(4)≅SU(4)×SU(2)_L×SU(2)_R`; **16** →
one chiral generation incl. ν_R; exactly one generation from Δ⁺; trace-reversal involution
fixes λ=−1/2 (`lem:Tprops`). `n₄₅=2` by rank-2 Clifford selection (sc. 27/28).

**Gauge-reach skeleton (load-bearing negatives).** Levi-Civita activates only 6 of 21 PS
directions; the permanent 3-dim residual is not closable by any discrete symmetry/anomaly/
topology/parabolic argument (Paths A–D closed); the independent K-connection is required
(scripts 18–26, 61). This is what makes the gauge θ a genuine independent parameter.

**K3/ADE three-generation plumbing.** Primitive A₂-in-E8 ⇒ E6 complement; glue `Z₃` =
Wilson Z₃; Nikulin uniqueness; sector-triple index = 3 (scripts 89–96).

**The generation count is DERIVED (sc. 121, NEW vs 2026-06-26).** `n_gen = disc(E₆) =
|centre E₆| = |T*/Q8| = |Z₃| = 3` — a fixed group invariant (E7→2, E8→1, A_n→n+1), forced
by SM gauge → Z₃ → E6 cap → disc 3. Chirality is unconditional (base Δ⁺). The old stocktake's
"three generations is an input" is **retired**; the residual is route-(a) = the observed
gauge identification, not a separate generation postulate.

**Topology DERIVED modulo two anchors (sc. 117–120, NEW).** Wilson line canonical
(=Z(SU(3)_C), sc. 117); spherical-space-form premise reduced to topology via Perelman/
Hamilton (sc. 119/120); residual = the ALE branch + route-(a) colour↔cap-E8 identification
("two geometries", sc. 118) + 4d-ness + finite Wilson group (benign).

**Flavour no-go stack.** Flavour-blindness `y_ij ∝ δ_ij` to all orders, in PT, under any
T*-invariant potential (A₄-Schur), in the spectral action, and under instantons.

**Cosmology sign.** CC **sign** positive (de Sitter) from `R_F=−36`; conformal desert
`b₀(SU(4))=0`; DM mass `m_ρ3=(7/2)M_3`.

**Higgs quantum numbers.** `(2,2)→(1,2)_{1/2}` Higgs q-numbers; `V_tree=0`; no propagating
Higgs in the coset (`cor:no-Higgs`); coloured coset scalars = leptoquarks.

---

## 3. What closed since 2026-06-26 (the wins, with scripts)

**Continuous scale sector (sc. 122–130).**
- **Λ_det sign → FORWARD** (sc. 122): the D_CW sign is the robust Hosotani threshold
  `r > 8/73` (cleared 2.6×–12×), not a calibration. Was "the single most actionable referee
  target."
- **Λ_det magnitude → forward, pinned ~20%** (sc. 129/130): the one-loop vacuum energy is
  the Casimir `½ζ(−1/2)` (exact Bernoulli), not the log-determinant `ζ′(0)` that scripts
  106/107 used. Forward `V_dim≈0.50`, `Λ_det≈7.46×10¹⁴ GeV`, `D_CW≈0.61`.
- **Scale tower** all `Λ × forward invariant`: `M_X=√189 Λ≈1.03×10¹⁶`, `M_3=√135 e^{−57/4}Λ
  ≈5.61×10⁹`, `m_ρ3≈1.96×10¹⁰`, `M_R~10¹⁰`. Proton lifetime forward `τ_p≈(2–5)×10³⁴ yr`.
- **Neutrino scale de-noted** (sc. 124): `M_R` slaved to Λ (parameter-free `57/4` stationary
  point). Closes the v90 "sole open continuous parameter."
- **CC magnitude → confirmed NO-GO** (sc. 126): the discarded Λ¹⁰ absolute trace; no
  relative-layer handle. Clean dead end.

**Higgs / EW (sc. 131–137, this session).**
- **Identity SETTLED** (sc. 131): the metric-section Higgs (SO(10) **vector 10**) and the
  ν-field Higgs (**spinor 16**) are **two distinct fields**, not the H/H̃ halves of one
  doublet (inequivalent reps; both composite-lock channels forbidden). The propagating
  Higgs is the **ν-doublet**; the metric section is a non-propagating order parameter
  coupled to it by the `16·16·10` Yukawa.
- **m_H ≈ 125 GeV → forward given v** (sc. 133/136/137): the conformal-weight-four |H|⁴
  matching is field-agnostic (Weyl weight 4 is a spacetime property; `V_CW∝e⁻⁴ᵗ` to machine
  precision); non-universal contamination ≤ `2×10⁻⁸` (`δm_H~10⁻⁵ GeV`).
- **Protection de-noted** (sc. 134): `V=0`, `ξ=0`, Hosotani mass from in-repo geometry
  (`R_F=−36` via Ambrose–Singer). HiggsHierarchyNote removed.
- **EW hierarchy classified** (sc. 132/135): a ~6.5-order **open tuning** — not a forced
  ratio (lattice scan: numerical matches abundant, no mechanism; four bridges failed), not
  a clean no-go (the ν mass is computable).

**Strong CP de-noted (sc. 138, this session).** Geometric LR parity = time-reversal
`T:e⁰↦−e⁰` = `r=diag(−1,−1,−1,+1)` on R⁴₋; `det r=−1` flips the Hodge star → swaps
SU(2)_L↔SU(2)_R (a theorem). Parity → `θ_gauge=0` + Hermitian Yukawas → `θ̄_tree=0`, with a
nonzero Jarlskog. Forward `θ̄~9×10⁻²²` (forward M_R). LRParityNote 35→27 cites.

**PMNS de-noted (sc. 139, this session).** PMNS=I superseded by the committed Z3 pseudo-Dirac
texture -> `U_nu=R_23(pi/4)` maximal before charged-row deformation; lower-octant
`sin^2 theta_23=0.475077` and Schur-A4 reactor `sin^2 theta_13=0.0219895`. Absolute spectrum stays anchored.

**|V_us| / Cabibbo-magnitude campaign (sc. 142–147, this session).** Settled the structure of
the off-diagonal Cabibbo magnitude:
- **Zero-mode overlap is Z₃-degenerate, NOT the residual** (sc. 142, APS/η): the deck-twisted
  Dirac η on `S³/T*` is `η(χ₀)=167/144`, `η(χ₁)=η(χ₂)=−25/144` *exactly* (Galois Z₂), so the
  two light-generation overlaps are identical and **cancel** in the inter-generation ratio.
  Rank-one confirmed (one self-dual Killing/MM zero-mode channel → GST texture forward).
- **|V_us| forward to ~15%, calibration-free** (sc. 143): `tan θ_d = √(m_d/m_s) = 3√(m_e/m_μ)
  = 0.209` → `θ_d = 11.8°` (obs down-part 12.1°), independent of `g`/`M_KK`/`Λ_det`. The
  magnitude is `m_s/m_d = e^{S_eff}/9` — instanton exponent (geometric `CS=1/24`) × GJ factor.
- **The GJ factor 9 is a clean obstruction — NOT geometric** (sc. 144–147). The `(15,2,2)`
  source is absent from the derived spectrum (sc. 144); a candidate colour-Wilson route was
  **ruled out** and an error in the intermediate sc. 145 was **corrected** (sc. 146: quark/
  lepton Z₃ gauge charges differ → different textures, disjoint `y_ij` support); and the
  `y_ij` overlaps, **computed exactly** (sc. 147, sc.32 machinery), give a quark–lepton GJ
  double-ratio of **√2**, far below the observed 10.3 / Clebsch 9. So the factor 9's
  *direction* is the SU(4) B−L Clebsch but its *magnitude* is an **irreducible import** — the
  computable `T*` overlap structure delivers only `C_Y=√2`. A testable GJ↔`M_R` link survives
  (both from the `126`/`⟨ν_R⟩` sector).


**Diagonal Y14 bridge promoted (current pass).** The old `F_CKM` ledger is now a
historical notation for the normalized `Y14` heat-kernel determinant:
`F_Y/sqrt(2)=3.084405391469`, giving `m_c/m_u=595.090439835` against the
`588 +/- 40` phenomenological window. This closes the diagonal up-sector
bridge at audit level; it does not close the off-diagonal CKM projector.

**Residual-up inverse-A4 probe (scripts 168-170, current pass).**  The
natural inverse primitive-cell target
`theta_u = theta_d exp(-1/12)/12` predicts
`|V_us| = 0.225522429748` and `|V_ub| = theta_d^2/12 =
0.003719947395`.  This is numerically strong, but the exact-map scan rules
out the existing single-rho3 projector family: the charged-conjugate
profile forms are identical to relative defect `5.9e-16`.  The residual-up
cell is therefore the next theorem target, not a promoted closure.

---

## 4. The OPEN ledger, ranked by closability (the menu for the next session)

> Goal for upcoming sessions: close as many of these "last big open questions" as possible.

### Tier 1 — Genuinely closable (best next targets)

| # | Item | What closing looks like | Difficulty |
|---|---|---|---|
| 1 | ~~**OrbifoldNote de-noting**~~ — **DONE (sc. 141)**: B-L direction forced by ν_R quantum numbers (unique unbroken U(1)=Y); `y_M`-removal (`M_R=y_M⟨ν_R⟩∼1/R`, Yukawa cancels); scale slaved to Λ (sc. 124); Casimir `c_F=3ζ(3)/(2π²)`. Residual = brane-parity table (feeds anchored ν masses only). | done |
| 2 | ~~**Script-surface reconciliation**~~ — **DONE (this session; `SCRIPT_CITATION_AUDIT_v94.md`).** Every inline `scripts/NN_name.py` citation resolves; **all 156 scripts pass** (9 need `PYTHONIOENCODING=utf-8`); strength spot-check finds claims accurately represented (the audit's "~25 missing" and "verify weaker than cited" concerns are both resolved). **R1 resolved this session** — all 17 genuinely-uncited scripts (`104, 109, 111–121, 123, 126–128`) received inline citations; every script `88–130` is now cited (monolith brace-balanced). Only **R2** remains (duplicate numbers `77–85, 88`; older `rho_*` set superseded). | done |
| 3 | **Off-diagonal Cabibbo / residual-up mechanism** -- **SHARPENED, not fully settled**. *Texture* forward (rank-one Schur -> GST `tan theta_d=sqrt(m_d/m_s)`, `A4 exp(1/12)`, Z3-triality `q`). *Overlap* proven Z3-degenerate (sc. 142), so it is not the residual. `|V_us|` is forward to ~15% calibration-free via the GST/GJ route; the exact residual-up inverse-A4 cell is a live closure target. Scripts 168-170 show the candidate `theta_u=theta_d exp(-1/12)/12` would give `|V_us|=0.225522429748`, but the tested single-rho3 projector family is a no-go. | partial / next target |

### Tier 2 — Hard, possibly approachable

| # | Item | Status |
|---|---|---|
| 4 | **Light-fermion mass magnitudes** | now better-resolved: the *within-pair* hierarchy is the instanton exponent `e^{S_eff}` (geometric `CS=1/24`, **forward modulo the coupling `g`**, sc. 143); the quark–lepton GJ split is a clean import (Tier-3 #11); the overlap prefactors are Z₃-degenerate (sc. 142). So the residual collapses to **the one coupling `g`≡`M_KK`** (shared with the whole scale tower; exponentially sensitive, `∂ln/∂g≈−34`) plus the GJ Clebsch. Pinning `g` independently to a few % would forward-predict the entire charged-fermion ladder. The deep flavour problem = the scale problem + the GJ import. |
| 5 | **Dynamical vacuum selection** | ~~open~~ **SETTLED as a no-go + uniqueness-reduction (sc. 148–150, `INPUT3_COLOUR_E8_LOCUS_v94.md`).** The locus is *not* energetically selected: the **full/dynamical** relative determinant confirms (does not reverse) the static dispreference — the moduli-dependent CW energy makes the enhanced point a local **maximum**, minimiser on the smooth side (sc. 149); non-energetic anomaly conditions select the *cap* given the SM family but cannot force enhancement over a smooth K3 (sc. 150). What *is* established (WIN B): `A₂⊂E₈`/`E₆` is the **unique** primitive ADE placement consistent with observed colour `SU(3)` + 3 chiral generations (sc. 148) — equivalently it **is** the chiral-matter input. So I3 is a **provably minimal input** (= the observed spectrum), not a free dial; the only candidate selector of the locus is non-static cosmological moduli-trapping, outside the spectral-action saddle. |
| 6 | **Solar angle θ₁₂ + splittings/ordering** | sub-leading A₄ + pseudo-Dirac pair splitting; currently anchored to NuFIT. A forward θ₁₂ would complete the PMNS. |

### Tier 3 — Likely-unclosable / honest no-gos (results, not targets)

| # | Item | Status |
|---|---|---|
| 7 | **CC magnitude** | confirmed structural no-go (the discarded Λ¹⁰ absolute trace, sc. 126). Sign is forward; magnitude is unreachable. |
| 8 | **Absolute non-compact (7,7) trace** | diverges as Λ¹⁰; no Lorentzian spectral action in indefinite signature (sc. 103 Part 3). |
| 9 | **EW hierarchy as a forced ratio** | classified as an irreducible ~6.5-order tuning (sc. 135) — not forced, but no impossibility proof either. |
| 10 | **Single-functional matter-kinetic theorem** | only the bosonic sector is one functional (a₂); an almost-commutative Dirac operator yields bosons, not the adjoint fermion reps. Foundational. |
| 11 | **GJ factor 9 (quark–lepton splitting)** | **NEW clean obstruction (sc. 147).** The exact `T*` overlaps give a quark–lepton ratio of `√2`, not 9; the factor 9's *direction* is the SU(4) B−L Clebsch but its *magnitude* is an irreducible import — not in the computable overlap structure. Only an undetermined parity-odd insertion could change it. Bounds `|V_us|` closure: forward to ~15% (via the lepton rung), exact value blocked. Testable GJ↔`M_R` correlation survives. |

---

## 5. The structural inputs (the foundation — not "to derive")

- **I1** positive-energy graviton ⇒ λ<−1/4 ⇒ fibre (6,4) *(Hamiltonian constraint delegated
  to GHP1978 — equivalent-to-input)*.
- **I2** spinor-as-matter; the **bundle of Lorentzian metrics** is fundamental; minimal SM
  fermion content.
- **I3** colour = primitive A₂-in-E8 (no-mixing) = three chiral generations exist
  (geometrically the E8 singularity). **Certified the unique placement** consistent with
  observed `SU(3)` + 3 generations (sc. 148) — equivalently it *is* the chiral-matter input,
  not an extra geometric dial; not energetically derived (static + dynamical determinant both
  disprefer it, sc. 101/149 — a clean no-go, the only selector being cosmological trapping).
- **I4** order-three Z₃ caps / Wilson line.
- Plus: selection of the **maximal compact** K; the
  Pati–Salam **vacuum** ε=I; the **ultrastatic frozen-slice**; spacetime **orientation**
  (fixes which SU(2) is weak); and **the one calibrated continuous scale Λ_det** (forward to
  ~20%) plus the **flavour/neutrino data anchors**.
  - *(NB: the formerly-listed "compact spin^c index completion" is no longer a separate input. Its
    **existence** is a theorem — `Ω^{spin^c}_3=0` + Kronheimer's E₆ ALE witness, forced by integer
    generations (sc.152); its K3-type-ness/σ=−16/index 3 are derived (sc.151). The only residual is the
    I3 identification (the completion's index counts the physical generations), which IS I3 above. See
    `COMPLETION_EXISTENCE_DERIVATION_v94.md`, `K3_INDEX_IMPORT_REDUCTION_v94.md`.)*

---

## 6. Falsifiable predictions (a referee can use these to kill the model)

- **Proton decay** `τ_p(p→K⁺ν̄) ≈ (2–5)×10³⁴ yr` (forward Λ_det); Hyper-K pressures it.
- **m₃=0 inverted ordering**; excluded if JUNO/DUNE establish NO or push Σ below the IO floor.
- **m_H ≈ 125 GeV** forward given v (a boson-mass prediction, not a fit).
- **θ̄ ~ 9×10⁻²²** (nEDM); any measured `θ̄ > 10⁻¹²` pushes M_R below the seesaw scale.
- **Maximal theta23 plus Schur-A4 reactor angle**: `sin^2(theta_13)=0.02199`; lower-octant branch remains placement-level.
- **δ_CKM = arccos(1/3) = 1.231 rad**; **GJ = 9**.
- **Starobinsky (n_s,r)≈(0.964,0.004)** — LiteBIRD/CMB-S4.
- **DM mass `m_ρ3 ≈ 1.96×10¹⁰ GeV`**; measuring any one tower scale over-determines Λ_det.

---

## 7. Integrity status

- **Companion-note dependence is now drained — campaign complete.** De-noted this session:
  HiggsHierarchyNote (Higgs protection, sc. 134), LRParityNote (strong CP, sc. 138),
  SeesawLowScaleNote (PMNS=I, sc. 139), **OrbifoldNote (B-L direction + `y_M`-removal +
  scale-slaving + Casimir coeff, sc. 141)**. The only `…Note` still cited is CosmoConstNote
  (the CC-avenue survey — *not load-bearing*, since the CC magnitude is an acknowledged
  no-go). Residual note-fed quantities are now confined to data-anchored items (e.g. the
  OrbifoldNote brane-parity table feeding the absolute `y_D⁽³⁾` neutrino masses).
- **Script surface verified (Tier-1 #2 done; `SCRIPT_CITATION_AUDIT_v94.md`):** `01–147`
  committed; **all 156 scripts pass**; every inline `scripts/…` citation resolves; strength
  spot-check accurate. **R1 done** — all `88–130` now cited inline (17 citations added, monolith
  brace-balanced 23330=23330). Only **R2** (duplicate numbers `77–85, 88`) remains for the
  submission pass.
- **This session's monolith edits (sc. 131–139)** — the Higgs, strong-CP, and PMNS
  rewrites — are author-side and have **not** been through an external rigour audit (cf.
  `INDEPENDENT_AUDIT_REPORT.md` for the kind of pass that should precede submission).
- **Direction of every change** remains toward honesty: forced invariants distinguished from
  fits, no-gos labelled as no-gos, tunings labelled as tunings.

---

## 8. Honest bottom line

A fair referee should conclude the paper establishes a **machine-checked derivation of the
SM's discrete/group-theoretic skeleton + a parameter-free generation count + a forward scale
tower + the de Sitter CC sign + a forward m_H(v) + a geometric strong-CP solution**, from
metric-bundle kinematics given four structural inputs and one calibrated scale. It does
**not** establish a parameter-free SM: the absolute mass scale is a forward ~20%-pinned
estimate, the absolute flavour and neutrino spectra are data-anchored, and the CC magnitude,
the EW hierarchy, and the single-functional matter theorem are openly unsolved (the first a
no-go, the second a tuning, the third foundational). The distinctive virtue remains the
**stratification discipline**. One-line characterisation: *a rigorous, well-instrumented
derivation of the SM's discrete/group skeleton and a substantial set of forward continuous
outputs from metric-bundle kinematics, with the absolute spectra and a short list of
clearly-marked open/no-go items remaining.*
