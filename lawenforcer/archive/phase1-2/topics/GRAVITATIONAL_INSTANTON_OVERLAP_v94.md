# The gravitational-instanton zero-mode overlap and forward |V_us|

**Session report — v94, 2026-06-28** (revised: GJ audit → mechanism → correction → overlap computation)
Scripts: `142_instanton_zeromode_aps_eta.py` (15/15), `143_instanton_overlap_magnitude_partition.py`
(15/15), `144_gj_factor_status_and_candidate.py` (12/12), `145_gj_factor_geometric_origin.py` (11/11,
*partly superseded by 146*), `146_gj_texture_correction_and_yij.py` (11/11),
`147_subleading_yij_overlaps.py` (8/8).
Builds on: sc.32/48/49 (T\* overlaps), sc.38–42 (Y¹⁴ heat-kernel determinant), sc.88 (equivariant η),
sc.121 (disc(E6)=3), sc.140 (Cabibbo texture), `verify_killing_spinors_S3T.py`.

---

## One-line result

The Cabibbo **texture** was already forward (rank-one GST + A₄ exp(1/12) + Z₃-triality, sc.140).
This session attacked the **magnitude** `m_s/m_d` (hence `|V_us|`). Two findings:

1. **The overlap was the wrong object.** The gravitational-instanton zero-mode **overlap is exactly
   Z₃-degenerate between the two light generations** (`η(χ₁)=η(χ₂)=−25/144`, proven by APS/η) and
   therefore **cancels** in the inter-generation ratio — *it is not the residual.* The object that
   carries `m_s/m_d` is the **instanton-number exponent** `e^{S_eff}` (geometric, `CS=1/24`) modulated
   by the **Georgi–Jarlskog factor 9**, giving the calibration-independent relation

   > **`tan θ_d^{12} = √(GJ)·√(m_e/m_μ) = 3 √(m_e/m_μ)` = 0.2086 → `θ_d = 11.8°`** (observed ≈ 12.1°).

2. **The GJ factor 9 is imported, not derived (sc.144).** On audit, the `(15,2,2)` channel that
   sources the standard GJ splitting is **absent from the derived spectrum** (only the metric-section
   **10** → `(1,2,2)`, and the ν-field **16**; `(15,2,2)` needs a 120/126). Without it the bare
   prediction is `m_s/m_d = m_μ/m_e ≈ 207`, wrong by ~10×. So the "3" in the relation above is
   currently an **imported GUT assumption** — the `|V_us|`-specific residual.

**Verdict: partial forward / sharpening.** `|V_us|` is forward = GST texture (forward) × GJ factor 3
× the lepton-rung anchor. The overlap is degenerate (forward, not the residual). Two genuine residuals:
**(A) the universal coupling/scale `g`≡`M_KK`** (shared by all flavour ratios), and **(B) the GJ
factor 3** (`|V_us|`/down-specific). On attacking **(B)** (§7–8, sc.145→147): **(B) is obstructed.** The
`y_ij` overlaps were computed *exactly* (sc.147): they give a quark–lepton GJ double-ratio of `√2`
(= `C_Y`), far below the observed `10.3`/Clebsch `9`, with the within-pair overlaps exactly degenerate.
So the GJ factor is **not geometric in the overlap sense** — it is the imported SU(4) B−L Clebsch
(direction forward, magnitude not delivered by the geometry): a **clean obstruction**, like the
CC-magnitude no-go. The campaign also **corrected** a wrong step in sc.145 (the quark and lepton Z₃
gauge charges *differ*). What survives forward: the within-pair hierarchy (instanton ladder), the `√2`
overlap piece, and the `⟨ν_R⟩/126` seesaw link (a testable GJ↔`M_R` correlation).

---

## 1. Zero-mode count and T\* content (APS / η) — `script 142`

The fibre is `S³/T*`; the gravitational instanton is the self-dual MM/BPST `k=1` `SO(5)` instanton on
`S⁴ ⊃ S³/T*` (`rem:MM-instanton`); its ALE limit is the `E6` McKay cap `C²/T*`. The Dirac η-defect on
the spherical space form is the APS boundary term (APS-II / Gilkey),
`η_α(S³/Γ) = (1/|Γ|) Σ_{g≠1} 2χ_α(g)/(2−tr g)` — the formula verified across all 17 group/twist pairs
in sc.88. Evaluated on the three `Z₃ = T*/Q₈` deck (generation) characters:

| sector | deck char | Dirac η | role |
|---|---|---|---|
| q = 0 | χ₀ | **167/144** ≈ +1.160 | neutral / least-suppressed rung |
| q = 1 | χ₁ | **−25/144** ≈ −0.174 | charged, instanton-mediated |
| q = 2 | χ₂ | **−25/144** ≈ −0.174 | charged, instanton-mediated |

Bookkeeping (all exact, re-derived in sc.142):
- `|T*|=24`, `|Q₈|=8`, `T*/Q₈ = Z₃` → **three deck cosets = three affine-E6 arms = three generations**;
  `disc(E6)=3` (sc.121). The rank of `E6` is 6 (six exceptional ℙ¹ in the resolution).
- Relative defect `ρ = η(χ₁)−η(χ₀) = −4/3`; deck-equivariant `η_g = η₀+ωη₁+ω²η₂ = 4/3`;
  covering identity `Σ_k η(χ_k) = 13/16 = η_Dirac(S³/Q₈)`.
- Absolute spin index on the `E6` cap `(−σ−η_sign)/8 − η_D/2 = 0` (σ=−6, `η_sign=49/36`): the APS
  bookkeeping closes, validating the framework.
- `S³/T*` carries **2 complex Killing spinors of one chirality** (`verify_killing_spinors_S3T`): a
  single self-dual zero-mode channel.

## 2. Rank verdict — **rank-one (GST forward)**

A single self-dual MM/Killing zero-mode profile mediates each charged channel, so the leading
single-instanton correction is the rank-one outer product `ΔM = x x†/M₀` (sc.142 S5). The off-diagonal
is then forced to the geometric mean of the diagonal — the GST relation `tan θ_d = √(m_d/m_s)`
(sc.140). A rank-lifting second channel costs `ε = e^{−S_frac} ≈ 5×10⁻³` and breaks GST by `~6×10⁻⁴`.
**Rank-one is confirmed from the actual zero-mode structure, not just parametrically.**

## 3. Overlap verdict — the overlap is **degenerate**, hence **not** the residual

This is the decisive finding and it overturns the premise that `m_s/m_d` is "the open zero-mode
overlap normalisation."

**(a) The overlap is Z₃-degenerate between the two light generations.** Proven three independent ways:
1. **APS/η** (sc.142): `η(χ₁) = η(χ₂) = −25/144` *exactly*. The two charged sectors have identical
   Dirac spectral asymmetry → identical APS zero-mode index → degenerate overlap. Structurally,
   `χ₂ = χ̄₁` (Galois `Z₂`, `ω↔ω²`) and the defect `2/(2−tr g)` is real, so
   `η(χ₂)=η̄(χ₁)=η(χ₁)` — not a coincidence.
2. **Angular Haar overlaps** (sc.48/49): `charged₁₂ = charged₂₁` exactly (conjugate channels
   degenerate; ratio `= √2 = C_Y`).
3. **Radial MM overlap** (sc.38): the profile `ψ_MM=sin^{3/2}χ cos³χ/2` overlaps each `q≠0` mode
   identically; the `0.71054`/`α₀=4.675`/`ΔS_Y=1.124` determinant is a **q=0 vs q≠0 sector** factor
   (= `F_CKM=exp(1.12)`), not a within-pair quantity.

Consequence: with degenerate overlaps `|x_d|=|x_s|`, the rank-one channel **alone** gives a democratic
(maximal) block — exactly sc.49's "forced Hermitian reading is maximal." **The hierarchy `m_s/m_d ≠ 1`
cannot come from the overlap.** It comes from the instanton-**number** suppression `e^{−q S_frac}`.

**(b) The right object: `m_s/m_d = e^{S_eff}/9`** (sc.143). The Z₃ fractional instanton spaces
*adjacent* generations by a universal factor (it acts on the spatial `T*`-irreps, not the `SU(4)`
rep), and the `SU(4)` Clebsch splits quark from lepton:

- **`S_frac = 8π²·CS(W₄)/g² = π²/(3g²)`**, with `CS = 1/24 = 1/|T*|` a **geometric** Chern–Simons
  invariant (the SM Wilson line on `S³/T*`); `S_eff = S_frac − 2.07`, the `−2.07` a parameter-free
  two-instanton dilute+ξ correction (`prop:two-inst-det`). **Forward** (up to the coupling `g`).
- **GJ factor 9 = 3×3**: the `SU(4)` adjoint Clebsch (eigenvalue `+1/3` on quarks, `−1` on leptons)
  → `(m_μ/m_e)/(m_s/m_d) = 9`. **⚠ Imported, not derived — see §3(d).** Standard SU(4) lore, but the
  `(15,2,2)` field that sources it is *absent* from this programme's spectrum.

**(c) The calibration-free forward result (the prize, partial).** Combining GST (rank-one) with GJ
universality removes `g`, `M_KK`, `Λ_det` entirely:

```
tan θ_d^{12} = √(m_d/m_s) = √(9 m_e/m_μ) = 3 √(m_e/m_μ) = 0.2086
            →  θ_d = 11.79°,  sin θ_d = 0.2042
```

vs observed down-part `0.928·θ_C = 12.10°` (full `|V_us|=0.2257` includes the +7% up-rotation).
Agreement at the ~3% level in the angle / ~15% in `m_s/m_d` — the GJ-universality residual. **No
back-solve from `|V_us|`**: the inputs are the measured lepton ratio `m_μ/m_e` and the pure number
`3 = √9`. This is the brief's guardrail-compliant forward number, and it satisfies the
`rem:yukawa-crosscheck` requirement (a ratio of masses × group number, independent of the
`M_KK`/`Λ_det` calibration).

**Honest limit.** The *absolute* `e^{S_eff}/9 = 21.4` matching 20 to 7% uses `g=0.670`, which is
itself read off the flavour `S_eff` (`rem:consolidated-Seff`) — a consistency loop, not an independent
number; the independent SM-running `g=0.58` overshoots by ~10× because the exponent is exponentially
sensitive to `g` (`∂ln/∂g ≈ −34`). The robust, genuinely-forward statement is therefore the *g-free*
relation in (c), anchored on the lepton mass-ratio rung.

**(d) The GJ factor 9 is imported, not derived (sc.144 — the corrected status).** On audit, the
`(15,2,2)` of Pati–Salam — the field that sources the standard Georgi–Jarlskog splitting — is **absent
from the derived spectrum**. The programme has only the metric-section **10** (→ `(6,1,1)⊕(1,2,2)`;
the `(1,2,2)` gives the *bad* relation `m_d=m_e`, GJ factor 1), the ν-field **16**, and the gauge
**45**; the `(15,2,2)` requires a **120 or 126**, which are not present. Consequences:
- Without a quark–lepton splitting the bare prediction is `m_s/m_d = m_μ/m_e ≈ 207`, **wrong by ~10×**
  (observed 20). The data *require* a ~9 splitting; `prop:GJ-factor` supplies it by importing the
  standard SU(4) adjoint Clebsch — an **unacknowledged internal tension** (it invokes a field not in
  the spectrum).
- So the `3 = √9` in the calibration-free relation (c) is currently **imported**, making `|V_us|`
  forward = GST (forward) × GJ-3 (imported) × lepton rung. *This corrects (b) above and the first
  version of this report, which called GJ-9 "forward".*
- **Group content:** the factor 3 = `|(B−L)_lepton/(B−L)_quark| = |−1/(1/3)|`, the SU(4) B−L Clebsch
  along the geometrically-fixed unbroken `U(1)=Y` direction. (Mechanism settled in §7 below.)

## 4. Labelling verdict — fixed up to the benign Galois Z₂

The `q=(0,1,2)` assignment **is** the mass ladder: `q` = instanton number = rung (`e^{−qS}`), with
`q=0` the least-suppressed. So the arm↔generation map is **fixed by the mass ordering**, not a free
input. The one residual is which of the two complex-conjugate deck characters (`χ₁` vs `χ₂`) is
"generation 1" — but this is exactly the `η(χ₁)=η(χ₂)` degeneracy, i.e. the Galois `Z₂` `ω↔ω²`
(= the `μ↔τ` conjugate assignment of sc.48). It is a **symmetry**: it changes no mass (degenerate at
overlap level) and no observable (`|V_us|` symmetric). Labelling is fixed up to this benign `Z₂`.

## 5. Honest ledger — what moved

| Item | Before (sc.140) | After (sc.142/143/144) |
|---|---|---|
| Cabibbo **texture** | forward | forward (unchanged; rank-one confirmed from zero-mode structure) |
| Zero-mode **overlap** | "the open residual / normalisation" | **proven Z₃-degenerate** (`η(χ₁)=η(χ₂)`), cancels — **not** the residual |
| `m_s/m_d` magnitude | standalone **data anchor** | `e^{S_eff}/9`: exponent forward (geometric `CS=1/24`, up to `g`); **÷9 imported** |
| GJ factor 9 | (assumed) | **imported, not derived** — `(15,2,2)` absent from spectrum; candidate = colour Wilson line (sc.144) |
| `|V_us|` | anchored | **GST (fwd) × GJ-3 (imported) × lepton rung**; `tan θ_d = 3√(m_e/m_μ)` (θ_d=11.8° vs 12.1°) |
| genuine residuals | "the overlap" | **(A)** universal `g`/`M_KK` (shared by all ratios) + **(B)** the GJ factor 3 (`|V_us|`-specific) |

**Net:** the overlap (the object the brief set out to compute) is **degenerate and forward** — *not*
where the residual lives. `|V_us|` is forward up to two clearly-named residuals: **(A)** the universal
coupling/scale `g`≡`M_KK` (shared by every inter-generation ratio; the calibration-free relation
trades it for the lepton rung) and **(B)** the GJ factor 3 (`|V_us|`/down-specific, currently
imported). **This is a sharpening, not a full closure.**

## 6. The path to full closure

`|V_us| = sin θ_C`, `θ_C = θ_d + θ_u` (≈93% down). `tan θ_d = √(m_d/m_s)` [GST, forward];
`m_s/m_d = e^{S_eff}/GJ`. Full closure (pure geometry, only the universal scale as input) requires
resolving **two independent residuals**:

**(A) The coupling `g` ≡ `M_KK` (programme-wide, shared).** The exponent `S_eff = π²/(3g²) − 2.07` is
exponentially sensitive (`∂ln/∂g ≈ −34`); the flavour-fit `g=0.670` works but the independent
SM-running `g=0.58` overshoots by ~10×. This is the **main continuous-sector open item** (the
`M_KK`/scale problem), *not* `|V_us|`-specific — it gates `m_c/m_u`, `m_μ/m_e` equally.
*Removable for `|V_us|*` via the calibration-free relation `tan θ_d = √(GJ)·√(m_e/m_μ)` (trades `g` for
the lepton mass-ratio rung). So `|V_us|` closure **relative to the lepton sector** does not need (A).

**(B) The GJ factor 3 (`|V_us|`/down-specific).** Attacked in §7–8 (sc.145→147): **obstructed.** The
`y_ij` overlaps, computed exactly (sc.147), give a quark–lepton GJ ratio of `√2`, not 9 — the GJ factor
is not geometric in the overlap sense; it is the imported SU(4) B−L Clebsch (a clean obstruction). The
`⟨ν_R⟩/126` link gives a testable GJ↔`M_R` correlation but does not derive the magnitude.

**Two closure targets, re-assessed:**
1. **Closure relative to the lepton sector** (needs only **B**): **obstructed** by sc.147 — the exact
   overlaps give `√2`, not 9. The only remaining route is a *parity-odd* (orientation-odd) `Y¹⁴`/`T*`
   insertion (sc.49's identified missing piece), which is undetermined; or accepting the GJ factor as an
   irreducible SU(4) Clebsch import. Not a near-term closure.
2. **Absolute closure** (needs **A** *and* **B**): now doubly blocked — by (B)'s obstruction *and* the
   programme-wide scale problem (A).

**Cleanest existing parameter-free test (already forward):** `(m_μ/m_e)/(m_s/m_d) = 9` — the pure GJ
prediction, observed `10.3` (15%). Sharpening *this* (the 9→10.3 gap) is the precision frontier once
(B) is fully closed.

## 7. Attacking (B): the GJ factor — `scripts 145, 146`

Attacking (B) directly produced one genuine self-correction and a sharper localization of the
residual. **(B) does not close.** The honest result, after correcting a wrong step:

**The correction (sc.146 supersedes sc.145 B1/B2).** sc.145 argued that any gauge holonomy cancels in
the Dirac mass, so quark and lepton share a texture and `m_d=m_e`. That over-generalized: the colour
*centre* `W₃=ωI₃` does cancel, **but the SU(4)-breaking Wilson line `W₄`/`e₄` does not** — it gives the
quark and lepton **different** Z₃ gauge charges (`prop:z3-texture`: down net `ω`, lepton net `ω²`), and
hence **different instanton selection rules** (`down: q_i+q_j≡1`, `lepton: q_i+q_j≡0`). So `M_d` and
`M_ℓ` have **disjoint support** and use **different overlap coefficients `y_ij`** — they are *not*
`M_ℓ=M_d^T` as matrices.

**What this means.**
- The geometric textures **do** differentiate quark from lepton — a real result. At leading (k=1)
  order both are generalized permutations (diagonal `MM†`), so the quark–lepton *mass* difference lives
  entirely in the difference between the two `y_ij` sets; the small Cabibbo angle is sub-leading (the
  off-diagonal instanton, sc.140).
- With the leading overlaps **Z₃-degenerate** (sc.142: `η(χ₁)=η(χ₂)`, `n_min(χ₁)=n_min(χ₂)`), the
  `y_ij` are equal → both matrices give **equal, degenerate** masses: GJ factor 1 *and no hierarchy*.
  So **both** the within-pair hierarchy (`m_s/m_d`, `m_τ/m_μ`) **and** the GJ splitting require
  non-degenerate `y_ij`.
- **Therefore the GJ mass factor is not an independent residual** — it reduces to the *same* open
  object as the hierarchy and the PMNS column ordering: the `y_ij` wavefunction-overlap coefficients of
  the `q=0,1,2` harmonics in the instanton background on `S³/T*` (`rem:generation-assignment`: "the
  full matrix computation remains open").
- What **survives from sc.145**: the factor 3's group content is the **SU(4) B−L Clebsch** (the
  splitting *direction*), and the `⟨ν_R⟩/126` link (the `(15,2,2)` and `M_R` share the `126`) plus the
  scale coincidence `⟨ν_R⟩~M_KK` remain valid structural observations for *what would set* the `y_ij`
  difference and *how big* it can be.

**Status of (B): open, but localized.** The GJ mass factor 3 is the SU(4) B−L Clebsch in *direction*;
its *magnitude* is the open `y_ij` overlap computation — the programme's central open flavour object,
the same one that controls the hierarchy and the PMNS structure. It is **not** separately derivable and
**not** the imported `(15,2,2)` value. No fake closure; the prior "partial closure" claim is withdrawn.

## 8. Computing the sub-leading `y_ij` overlaps — `script 147` (the answer: clean obstruction)

The `y_ij` overlaps were then computed *exactly* with the sc.32 Peter–Weyl/Haar machinery (no new
inputs). **Outcome: a clean obstruction — the overlaps do not deliver the GJ factor.**

- **Exact values:** neutral `(0,0)` = 2, charged `(1,2)` = `(2,1)` = 2√2; ratio `C_Y = √2`, and
  **`charged₁₂ = charged₂₁` exactly** (Galois Z₂). So the within-pair (q=1,q=2) overlaps are degenerate
  → the within-pair hierarchy (`m_s/m_d`, `m_τ/m_μ`) is the instanton ladder (forward, §3), not the
  overlap.
- **Mass-sets:** lepton texture → **{1, √2, √2}** (it carries the one neutral entry); down texture →
  **{√2, √2, √2}** (all charged — `(0,0)` is forbidden since `0+0≢1`). The down sector is
  overlap-degenerate; its hierarchy is entirely the ladder.
- **The GJ double-ratio from the overlaps is `(m_μ/m_e)/(m_s/m_d) = √2 ≈ 1.41`** — exactly the
  neutral/charged ratio `C_Y`, and **far below** the observed `10.3` (Clebsch `9`). The exact overlaps
  account for at most a factor `√2` of GJ; the bulk (`~7×`) is **not** in the overlap structure.
- **Orientation-even insertions don't help:** the ρ₃ instanton-profile operator (sc.49) preserves
  `charged₁₂=charged₂₁` and `C_Y=√2`, so it cannot generate the factor 3. Only a *parity-odd*
  (orientation-odd) insertion could — and none is derived (sc.49's identified missing piece).

**Verdict on (B): obstructed.** The exact T\* overlap structure delivers a quark–lepton asymmetry of
order `C_Y=√2` (with the within-pair overlaps exactly degenerate), **not** the GJ factor 3/9. The
factor 9 is therefore **not geometric in the overlap sense** — it is the imported SU(4) B−L Clebsch (its
*direction* forward, its *magnitude* not delivered by the geometry). This is a **clean obstruction**,
analogous to the CC-magnitude no-go: the overlap is computable, and it does not close GJ. So **full
closure of `|V_us|` via (B) is obstructed** — the GJ factor is an irreducible import. (A parity-odd
insertion or a texture–ladder mechanism *might* supply it, but neither is derived; in the current
computable structure the answer is √2, not 9.)

---

## Feedback to the monolith — applied + proposed

**Applied this session:**
- **`sec:CKM-structure` status paragraph** — replaced the closing "what remains open … overlap
  computation" with a sharpened *Magnitude* paragraph (overlap Z₃-degenerate via `η(χ₁)=η(χ₂)`;
  `m_s/m_d=e^{S_eff}/9`; calibration-free `tan θ_d=3√(m_e/m_μ)`; **two residuals (A) `g`/`M_KK`,
  (B) imported GJ-3**; labelling fixed up to benign Galois `Z₂`).
- **New `rem:GJ-status`** after `prop:GJ-factor` — records that the `(15,2,2)` source is absent from
  the derived spectrum (factor imported), the `B−L` group content, the **gauge-route obstruction**
  (holonomy cancels → `m_d=m_e`), the **`⟨ν_R⟩/126` mechanism** (GJ↔`M_R` link), and the sharpened
  residual. Resolves the previously-unacknowledged tension.

**Still proposed (not yet applied):**
- **`prop:schur-a4-threshold-reduction`** — after `eq:schur-gst-forced`, note that "diagonal Schur
  entries `= m_d, m_s`" is *not* an overlap statement: the overlaps `|x_d|=|x_s|` are degenerate
  (sc.142), so the diagonal hierarchy is the instanton-number factor and the GST geometric mean is
  what makes the off-diagonal track it.
- **`thm:schur-a4-ckm-pmns`** — note `r_ds=20·exp(1/12)=21.74` is consistent at 1–2% with the
  forward `e^{S_eff}/9≈21.4` and ~7–15% with `(m_μ/m_e)/9`.
- **Stocktake §4 Tier-1 #3** — move from "open: absolute overlap normalisation" to
  "**sharpened/partial-forward**: overlap proven degenerate (not the residual); `|V_us|` = GST(fwd) ×
  GJ-3 × lepton rung. Two residuals: **(A)** universal `g`/`M_KK`; **(B)** GJ-3, now the forward B−L
  Clebsch contingent on the `⟨ν_R⟩/126` insertion (gauge routes ruled out, sc.145) — residual is that
  insertion's magnitude/texture, with a testable GJ↔`M_R` correlation."
