# The boundary counterterm census gate (v94) — REGISTRATION WRITTEN BEFORE THE COUNT

**Gate 453 — 2026-08-04 (boundary programme Gate C)**
**Certificate:** `scripts/453_boundary_counterterm_census.py`
**Consumes:** gates 441/444 (covariance-diagonality, U(1)² selection),
445 (the charged Majorana basis), 447–451 (the cap-flux source), 452
(the three-way normalization values), 418/423/428/429 (the derived
quartic layer), 430–433 (the vacuum sector), 397/452 (V_CW status).

## 1. The conjecture under test (from BOUNDARY_PROGRAMME_WORKPLAN §0)

> The irreducible data ledger is exactly the independent-counterterm
> basis of one relative boundary functional at the cap/wall/Σ_p locus —
> no more, no fewer.

Refinement to be tested: slots may be **data-filled** (a ledger entry),
**theorem-filled** (a committed protected zero), or **derived-filled**
(a committed computed value); completeness = no empty data-slot;
minimality = no two data in one slot; and any slots sharing a single
physical source must be flagged as a predicted relation.

## 2. Declared sector decomposition and criteria (fixed before counting)

The census runs over boundary/interface operators of the committed
content at dim ≤ 4, classified by (sector charge class, dimension,
bilinear type), with the following exact machinery:

- **S-I (covariant doublet quadratics):** the U(1)_a×U(1)_ν-covariant
  Hermitian quadratic space on (h_a, h_ν) — dimension computed by
  constraint rank (gate-441 machinery).
- **S-II (charged doublet quadratics):** its complement — the
  sector-phase-breaking quadratics.
- **S-III (Majorana q-basis):** the 3×3 symmetric ν_R bilinear space,
  split by Z₃ deck charge into invariant and charged slots (exact
  arithmetic).
- **S-IV (doublet quartics):** U(1)²-covariant quartic monomials +
  charged quartics; adjudicated against the derived layer (λ_S, λ_M,
  κ_x derived; odd terms w/Λ-suppressed).
- **S-V (Δ-orbit quartic direction):** the q-vs-r² selector slot
  (κ_Δ; the Gate-330/337 classification cited, not re-derived).
- **S-VI (vacuum/gravity):** the dim-0 boundary constant; dim-2
  curvature boundary terms under the committed relative-determinant
  subtraction.
- **S-VII (carrier metric):** the K_ADE metric family (gate-441
  two-parameter result) — one ratio slot, now with three candidate
  values (Haar 1 / η 6.68 / torsion 5.47).
- **S-VIII (spectral normalization):** the wall-determinant (V_CW)
  slot.
- **S-IX (theorem-filled slots):** θ̄ (topological), A^m (Krein), the
  lepton-flat channel (v₂ = 0) — slots that exist and are filled by
  committed protected zeros.
- **Trilinears:** center/ality arithmetic decides which cubic slots
  exist; the μ₃ = m₁₂²/w identification must be verified as ONE slot
  (no double count).

**Completeness criteria:** every ledger entry maps to exactly one slot;
every data-slot maps back to a ledger entry (or is explicitly declared
— the orphan block); the cap-flux-sourced slots are flagged as a
predicted-relation class.

*(Everything above this line was written before the count was run.)*

---

## 3. Results (run of 2026-08-04; script 453, 17/17)

**THE COMPLETENESS/MINIMALITY THEOREM HOLDS, and the conjecture is
verified in refined form.**  The census table:

| ledger entry | slot | status |
|---|---|---|
| σ / ℓ_cc | S-VI (dim-0 boundary constant) | DATA (state/integration constant) |
| δ_EW | S-I (unique covariant quadratic) | DATA |
| m₁₂² (= μ₃w) | S-II/TRI (one slot, verified) | DATA → cap-geometric |
| κ_Δ | S-V (the q-selector direction) | DATA (terminal) |
| solar d₁,d₂,b₁,b₂ | S-III charged (exactly 4 slots) | DATA → cap-geometric |
| V_CW | S-VIII | model-postulate (permanent) |
| carrier-metric ratio | S-VII | discrete 3-way choice (1 / 6.68 / 5.47) |
| orphan-octet block | declared block | declared band |
| I3 | discrete topology | discrete input |

Exact-content highlights:
- **S-I/S-II:** the covariant doublet-quadratic space has dimension
  exactly 2 (constraint rank), so δ_EW is the UNIQUE covariant quadratic
  datum, and the charged complement is ONE complex slot — m₁₂² is
  unique, with no independent m₂₁.
- **S-III:** the symmetric Majorana space splits 6 = 2 + 4 by deck
  charge: the invariant pair IS the committed derived texture, and the
  four charged slots are EXACTLY the gate-445 repair basis — the solar
  repair saturates the sector; no fifth entry exists.
- **S-IV:** all three covariant quartic slots are DERIVED-filled
  (λ_S, λ_M, κ_x) — zero quartic data.
- **TRI:** the single center-allowed interface trilinear (10·16·16) is
  the μ₃ slot = the S-II slot under the committed vev — no double count.
- **S-IX:** the census cleanly separates theorem-filled slots (θ̄, A^m,
  the lepton-flat channel) from data — protected zeros are structure,
  not inputs.

**The three theorems:**
1. **COMPLETENESS:** no empty data-slot exists — the framework does not
   secretly require an input it has not declared.
2. **MINIMALITY:** no two data share a slot — the ledger cannot be
   compressed by relabeling.
3. **THE PREDICTED RELATION CLASS:** the five cap-flux-sourced slots
   (m₁₂² + four solar) share one physical source, so the census predicts
   they reduce to ONE overall cap normalization × a geometric pattern —
   precisely the A-arc's remaining object (magnitude already derived at
   0.51 ± 0.03; pattern BC-favored by two functional classes but not
   formulation-stable).  If that
   reduction completes, the continuous interface ledger drops from 8
   numbers to 4 ({σ, δ_EW, κ_Δ, cap-normalization}).

**Grade (honest):** the sector COUNTS (S-I, S-II, S-III, S-IV-count,
TRI) are exact linear algebra/arithmetic certified here; the FILLINGS
cite the committed record (gates 330/337, 397, 413–418, 423–433, 452)
rather than re-deriving it — the theorem is committed-record-conditional
in the same sense as every census in the programme.

Next free script at the Gate-453 close: 454 (executed; see later gates).

---

## Postscript — Gate 455 orbifold-support refinement (2026-08-04)

Gate 455 computes the leading de Donder graviton–ghost coefficient on the two
B⁴/T* fixed points and finds C_gh=−1543/1728≠0.  The resulting logarithmic
point renormalization distinguishes support that this census did not include.
Accordingly, the completeness/minimality theorem above remains valid for its
declared committed smooth/interface content, but **does not extend unchanged
to the orbifold configuration space**.  In that extension S-VI refines into
the already filled smooth/global constant σ/ℓ_cc and an unfilled
T*-isotropy point coupling c_T*(μ).  A smooth-resolution matching theorem may
derive the latter; absent one, it is a new finite datum.  See
`ORBIFOLD_GRAVITON_GHOST_CONE_GATE_v94.md` and script 455 (22/22).

**Gate 456 terminal update.**  The proposed smooth-resolution escape has now
been tested (29/29).  The negative-(E_6) cap fixes the universal curvature
energy (167\pi^2/3), but its finite coefficient can be shifted without
changing the hyper-Kähler/Bach-flat saddle or any boundary/spectral datum;
the committed record supplies no renormalized map to (c_{T^*}(\mu)).
Therefore S-VI-b remains one independent continuous datum on the orbifold
extension.  This does not alter any smooth-scope count above; it closes Gate D
negative for parameter-free topology selection.

**Gate 458 identifiability update.**  The predicted five-slot relation has now
been tested against every observable actually supplied by gates 448–452.  Even
under the strongest charge-compatible lift, the map from the three arm-pair
magnitudes to `(m12^2,d1,d2,b1,b2)` has rank 3 and nullity 2, with exact
invisible directions `m12^2` and `d1-d2`; relative signs/phases are also
unmeasured.  Thus theorem 3 remains a predicted relation class, not a completed
numerical reduction.  The `8 -> 4` compression is **not executed**.  This does
not alter the exact completeness/minimality counts.

---

## MODULI CAVEAT (gate 550, 2026-08-10)

The aggregate deck-mixing magnitude quoted here (`0.513 ± 0.028`, reported
`0.51 ± 0.03`) is evaluated at a **chosen** point of the Kronheimer–Nakajima
hyper-Kähler moduli (`ε = 0.8` with a fixed `η`), and that choice is derived
nowhere. Gate 550 re-solved at `ε ∈ {0.6, 0.8, 1.0}` and re-ran the **same**
two functionals: core-window means `0.5238 / 0.5406 / 0.5823`, flux-weighted
means `0.4864 / 0.4856 / 0.5071`. The committed values reproduce exactly at
`ε = 0.8`, but the core-window mean **leaves the envelope at `ε = 1.0`**.

**The claim that this fixes the magnitude class "with no adjustable choices
remaining" is WITHDRAWN** — the envelope is conditional on the moduli point.
What survives: **BC is the dominant pair at every `ε` in both functionals**
(the Gram fingerprint is moduli-stable, hardening gate 452's concordance), and
the flux density stays core-concentrated (0.958–0.970). The instability is
concentrated in **AB** (45–49%); **BC moves only 4–5%**.

Named successor: is `ε` fixed by committed physics (it sets the resolved
bubble size, so an `M_KK`-class relation would bound the caveat)?

### CORRECTION to the moduli caveat above (gate 551, same day)

**The caveat was attributed to the wrong parameter.** `ε` is a *pure scale*:
the real moment map is quadratic in the quiver data, so `(B,i,j) → s(B,i,j)`
sends `ζ → s²ζ` while `z → s·z`. Gate 550 compared `q̂(r)` across `ε` on a
**fixed** radial grid, which moves the window relative to the geometry.

Gate 551 (4/5): the scaling law holds to `9.8e-10`; scale-adapted invariance
`q̂(r;ε) = q̂(s·r;s²ε)` holds to **2e-12** (against fixed-grid disagreements of
28.7% and 62.6%); and in scale-adapted windows the aggregates are
**ε-independent to eleven digits — 0.5406 and 0.4856 at every ε**, exactly the
committed values. **Gate 550's ε-caveat is therefore RETRACTED: the envelope
is exactly robust against the overall scale.**

**The caveat survives in corrected form.** The genuine modulus is the
*direction* `η`, which fixes the relative sizes of the exceptional cycles and
is derived nowhere. 10% perturbations (residuals ≤ 2.8e-17) give core means
`0.5295 / 0.5591 / 0.5844` and flux means `0.5038 / 0.4145 / 0.5656`, which
**leave the envelope**. So the envelope is conditional on the **Kähler moduli
direction of the resolved cap**, and "no adjustable choices remaining" remains
withdrawn — for the right reason.

Not tested, not claimed: whether BC-dominance survives `η` deformation.
Open question: what fixes `η` / the resolution's Kähler class.
