# Research brief — the gravitational-instanton zero-mode overlap (forward |V_us|)

## Your role and standard
You are a theoretical-physics research agent inside the **metric-bundle Standard-Model
programme** (v94). The monolith is
`<repo>\sm_from_lorentzian_metrics_standalone_clean.tex`
(~30k lines); committed verification scripts are in `…\v94\scripts\` (Python; numpy/scipy/
sympy/mpmath), numbered `01–141`; the current whole-programme ledger is
`…\v94\PROGRAMME_STOCKTAKE_v94_CURRENT.md`; the flavour/Cabibbo status is in
`…\v94\CONTINUOUS_SECTOR_PARTITION_v94.md` and script `140_cabibbo_mechanism.py`.

Hold to the programme's **stratification discipline**: every claim labelled UNCONDITIONAL /
Layer-A / Layer-B / Layer-C / branch-anchor / note-dependent / open. **Never dress a
calibration as a prediction.** Distinguish a forced group/geometry invariant from a
data-anchored fit. **A clearly-stated dead end is a result.** Be quantitative; new claims
need a passing script (number new scripts from `142`).

## The methodological lesson to carry in
The continuous **scale** sector and the **Higgs mass** were each closed by *identifying the
right object* (the Casimir `ζ(−1/2)` not the log-determinant `ζ′(0)`; the field-agnostic Weyl
weight for `|H|⁴`). The flavour **texture** was just made forward by recognising that a
rank-one Schur channel *forces* GST. **The likely key here too is the right object: the
"gravitational instanton zero mode" overlap may be a definite index/η-invariant quantity that
looks unknowable only because it has not been set up as the right APS/heat-kernel computation —
the same machinery scripts 89–96 already use for the generation count.**

## The problem in one paragraph
The off-diagonal CKM (the Cabibbo angle `|V_us|`) is the **last genuinely open positive
flavour item**. The all-orders flavour no-go forces `y_ij ∝ δ_ij` perturbatively, so the CKM
is the identity at leading PT order; the off-diagonal entries can only come from a
**gravitational instanton on `Y¹⁴` with `T*` holonomy** (the sole no-go-evading channel). The
**texture** of this correction is now forward (script 140): a rank-one Schur channel forces the
GST relation `tan θ_d¹² = √(m_d/m_s)`, the A₄ second moment supplies `exp(1/12)`, and the
`q=(0,1,2)` generation assignment is the Z₃ triality of affine E₆ — together giving
`θ_d¹²=12.105°`, `sin²θ₁₃=0.0220` as a forward functional form. **What remains anchored is the
absolute magnitude `m_s/m_d≈20` (equivalently `|V_us|`), which is currently a data anchor
standing in for the gravitational-instanton zero-mode *overlap normalisation*.** Computing that
overlap from first principles would convert `|V_us|` from anchor to forward — the win.

## Current state — read before computing
- **Forward texture (script 140, 7/7).** rank-one Schur ⇒ GST (the off-diagonal is the
  geometric mean of the diagonal, not a free fit); rank-one is the leading single-instanton
  result (a rank-lifting second channel costs `ε=e^{−S_frac}∼5×10⁻³`, breaking GST by `∼6×10⁻⁴`);
  `A₄ exp(1/12)` from the orbit-average of the rank-one projector `P_n=nn^T → (1/3)I`;
  `q=(0,1,2)` = Z₃ triality of affine E₆ (`T*/Q₈=Z₃`).
- **Anchored magnitude.** `m_s/m_d=20` (the down-sector ledger). This single anchor feeds
  `θ_d¹²`, `θ₁₃`, and (with GJ) the lepton sector — but it is *consumed from data*, not derived.
- **The monolith's own status** (`sec:CKM-structure`, after `prop:CKM-obstruction`; and the
  paragraph near L22300): the `q=(0,1,2)` assignment is the affine-E₆ triality (forward up to
  the arm↔generation labelling, sc.140), but *"a fully first-principles `Y¹⁴`-path-integral
  derivation of that labelling and of the absolute zero-mode **overlap** normalisation has not
  been performed."*
- **In-repo machinery to build on:**
  - `scripts/32_tstar_wavefunction_integrals.py`, `33`, `49`, `51`, `52` — the explicit `T*`
    group, its irreps, the `ρ₃` four-point maps (verified rank-one), the Schur/GST reduction.
  - `scripts/53_a4_threshold_correction.py`, `54` — the `A₄` second moment and `exp(1/12)`.
  - `scripts/89–96` — the K3/ADE / Nikulin / **APS-η-invariant** machinery and the
    `E₆` boundary problem used for the generation **count** (`ind_{K3}=3`). *This is the same
    index/η technology the overlap computation needs.*
  - `scripts/140_cabibbo_mechanism.py` — the forward texture and the explicit residual.

## What must be computed (the residual, precisely)
The off-diagonal down/lepton mass entry is a gravitational-instanton 't Hooft amplitude
`M_ds ∼ M₀⁻¹ x_d x_s*`, where `x_g` is the **overlap** of the generation-`g` zero-mode
wavefunction with the instanton zero mode(s) on `Y¹⁴` (fibre `S³/T*` / the ALE `C²/T*`). The
open quantities are:

1. **Zero-mode count and `T*` content.** The number and `T*`-irrep content of the
   Dirac/gravitational zero modes of the instanton — via the **APS index theorem** with the
   η-invariant of the boundary `S³/T*` (the same η machinery as the generation count). This
   fixes *how many* channels contribute and *which* `T*` irreps mediate the `(d,s)` block.
2. **Rank confirmation (forward → texture airtight).** Show the leading single instanton gives
   a **rank-one** correction (a single dominant zero-mode product) — confirming GST is the
   forward leading-order texture, with higher-rank corrections `O(ε)`. (Script 140 argued this
   parametrically; the new session should confirm it from the actual zero-mode structure.)
3. **Absolute overlap normalisation (the prize: forward `|V_us|`).** Compute the ratio of the
   off-diagonal overlap to the diagonal — i.e. derive `m_s/m_d` (or directly `tan θ_d¹²`, hence
   `|V_us|`) from the instanton zero-mode wavefunction overlaps on `S³/T*`. *If this is a
   definite geometric ratio, `|V_us|` becomes forward; if it depends on a normalisation that is
   not geometrically fixed, say so precisely (a clean obstruction is a result).*
4. **Arm↔generation labelling.** The residual orientation choice (which affine-E₆ arm is which
   generation). Determine whether spacetime orientation + the `Z₃` triality fixes it, or whether
   it is a genuine discrete input.

## Specific lines of attack
1. **APS/η for `S³/T*` zero modes (script 142).** Set up the Dirac index on the ALE `C²/T*`
   (or the `Y¹⁴` gravitational instanton) with APS boundary conditions; compute the η-invariant
   of `S³/T*` from the `T*` representation data (reuse the sc.89–96 machinery). Read off the
   zero-mode count and `T*`-irrep content. *Falsifiable:* if the count gives a single dominant
   `ρ₃` channel → rank-one confirmed; if multiple comparable channels → GST is only approximate
   and the texture's forward status weakens (report it).
2. **Overlap integrals on `S³/T*` (script 143).** Using the explicit `T*` wavefunctions
   (`scripts/32`), compute the instanton-zero-mode overlaps `x_g` for the three generations and
   the off-diagonal/diagonal ratio. Test whether `m_s/m_d` emerges as a geometric invariant
   (forward) or requires an external normalisation (anchored). Beware the "right object" trap:
   the overlap may need the correct equivariant Haar measure (cf. the `C_Y=√2` normalised-Haar
   branch, scripts 32–34/42).
3. **Rank/leading-order audit (fold into 142/143).** Confirm rank-one at leading instanton
   order and quantify the rank-lifting `O(ε)` correction from the actual second channel.
4. **Labelling (script 144, if reached).** Test whether orientation + Z₃ triality fixes the
   arm↔generation map, or certify it as a discrete input.

## Guardrails
- **Do not manufacture a forward `|V_us|`.** The `exp(1/12)` cell was originally found
  target-first; do not repeat that. If the overlap ratio is computed, it must be a genuine
  geometric quantity, not back-solved from `|V_us|=0.2257` or `m_s/m_d=20`.
- The **win condition** is *either* a genuine forward `|V_us|` (the overlap derived as a
  geometric invariant, with `m_s/m_d` an output) *or* a clean statement of exactly why the
  overlap normalisation is not geometrically fixed (a clean obstruction — itself a result, like
  the CC-magnitude no-go). The **failure mode** is a fake closure.
- Keep the forward texture (sc.140) intact: this work is about the *magnitude*, not the texture.
- Check the result is independent of the `Λ_det`/`M_KK` calibration (the CKM ratio should be a
  pure overlap, as `m_c/m_u` is — see `rem:yukawa-crosscheck`).

## Deliverable
A structured report (`GRAVITATIONAL_INSTANTON_OVERLAP_v94.md`):
1. **Zero-mode count + `T*` content** of the `Y¹⁴`/`S³/T*` gravitational instanton (APS/η).
2. **Rank verdict** — is the leading correction rank-one (GST forward) or higher-rank?
3. **Overlap verdict** — is `m_s/m_d` (hence `|V_us|`) a forward geometric invariant, or is the
   normalisation an irreducible anchor? Quantitative.
4. **Labelling verdict** — is the arm↔generation map fixed, or a discrete input?
5. **Honest ledger** — what is now forward, what stays anchored, and (if open) the precise
   residual. Feed back to `sec:CKM-structure`, `prop:schur-a4-threshold-reduction`,
   `thm:schur-a4-ckm-pmns`, and the stocktake §4 Tier-1 #3.

## One-line framing
*The Cabibbo **texture** is forward (rank-one GST + A₄ `exp(1/12)` + Z₃-triality); this session
attacks the one remaining piece — the gravitational-instanton zero-mode **overlap** that would
make the **magnitude** `|V_us|` forward, or cleanly certify it as an irreducible anchor.*
