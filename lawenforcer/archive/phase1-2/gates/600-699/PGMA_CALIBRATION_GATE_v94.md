# Gate 679: P-GMA calibration — does the declared state pass on the time-future inclusion? (v94)

**Planned certificate:** `scripts/679_pgma_calibration.py`

**Registration frozen on 2026-08-21 before the certificate was created or
run.**  Author authorization: the in-session instruction of 2026-08-21
("write and run the certificate") following the 682 report; Track A is
the A/C package's live forcing track (682: Track C's forcing failed).
Read-only inputs: the 678 freeze (`39f7abe9…`, objects A1/A2), 682's
EXIT N record, the 663 record and `scripts/663_wmod_calibration.py`
(the committed venue: tower levels `l + 3/2`, `l = 0..200`; betas
`{0.5, 1.0, 3.0}`; Fermi symbol `A = (1+e^{βh})⁻¹`; one-particle modular
operator `D₁ = e^{−βh}`; convention `t = −βs`),
`workplans/W_AC_WORKPLAN.md`.

**The 678-frozen mandate (A2).**  CALIBRATION must-pass: the DECLARED
state passes on inclusion (i) — the time-future inclusion `N_t =
A(t>0) ⊆ M` on the committed ultrastatic tower — expected by the 663
theorem, explicitly NON-forcing (the design rule).

**Scout disclosed in full — expected exit CAL-PASS, with the non-forcing
character expected to be EXHIBITABLE, not just declared:**

1. **The compression corollary.**  By 663's theorem the declared state's
   one-particle modular flow is `Δ₁^{is} = e^{−iβsh}` = time translation
   by `a = −βs`.  Translations move supports rigidly, so
   future-supported data stay future-supported exactly for one sign
   (`s ≤ 0`) — the half-sided compression is a one-line corollary of
   the flow identity plus support arithmetic, and fails for the other
   sign (one-sidedness witnessed).  Expected: exact.
2. **The triviality sharpening (disclosed so it cannot pose as a blind
   discovery):** on ANY finite truncation of the committed tower
   (finitely many distinct frequencies `ω_l = l + 3/2`), the
   future-supported one-particle subspace is TOTAL: the localization
   coefficients of `f_j(t) = t^{j+1}e^{−t}·1_{t≥0}` form a scaled
   Vandermonde matrix in `z_l = 1/(1 − iω_l)` (exact in `Q(i)`),
   invertible because the `ω_l` are distinct.  Hence `N_t = M` at
   committed-tower grade: the inclusion is CONTENT-FREE here — stronger
   than the design rule's "non-forcing by design", and the genuine
   half-sided-modular content lives only in a continuum limit the
   record does not commit.
3. **The 680-narrowing consequence (frozen here; narrowing, never
   extending):** because the inclusion is content-free at committed
   grade, the 680 GMA/hsm test on candidate states MUST be posed
   FLOW-GEOMETRICALLY — does the candidate state's one-particle modular
   flow act as a point transformation (a rigid translation) of the time
   line, the property 663 proved for the declared state — and NOT via
   inclusion compression.  The frozen forcing candidates F-A1/F-A2 and
   their kills are unchanged.

Registered blind: the regression residuals, the exact support
arithmetic, the Vandermonde determinant, and whether anything above
fails.

**The frozen protocol.**  (R1) 663-regression by independent code at the
committed venue: the symbol identity `(1−A) = e^{βh}A` and the flow
identity `Δ₁^{is} = e^{−iβsh}` on `l = 0..200`, three betas, residuals
`< 1e-12`.  (R2) the compression corollary as EXACT support arithmetic:
`Δ₁^{is}` = translation by `−βs`; future supports preserved for every
tested `s ≤ 0` and violated for a tested `s > 0` (one-sidedness).
(R3) the totality theorem: the localization matrix computed EXACTLY in
`Q(i)` (Gaussian-rational elimination) at truncation `n = 6` with
nonzero determinant, and the scaled-Vandermonde factorization argument
(pairwise-distinct `z_l ≠ 0`) certifying every truncation `n ≤ 12`.
(R4) the verdict and the 680-narrowing statement.

## Registered exits

1. **EXIT CAL-PASS — the must-pass passes:** the declared state passes
   on inclusion (i); the non-forcing character is EXHIBITED (totality);
   gate 680 is armed with the flow-geometric protocol.
2. **EXIT K-CAL — the kill:** the flow identity or the compression
   fails on the committed structure; Track A dies at calibration.
3. **EXIT H/P — evidence/provenance failure** (incl. the 652 ban).

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-21)

```text
6/6 checks passed -- FIRST RUN, no corrections
EXIT CAL-PASS -- THE MUST-PASS PASSES: declared state passes; triviality
exhibited; 680 armed (flow-geometric)
COMMON_ID=sc679-f4a981763899033839b6
PAYLOAD_SHA256=f4a981763899033839b6cf089c934db7f5a022189db621340251e6bc8191f09a
```

**The declared state passes on the time-future inclusion.**  663
regressed by independent code at the committed venue (residuals 1.1e-16
/ 3.0e-13); the half-sided compression exhibited as exact support
arithmetic (flow multiplier = translation multiplier at `a = −βs`;
future supports preserved for every tested `s ≤ 0`, violated at a
tested `s > 0`).

**The non-forcing character is EXHIBITED, not declared:** the totality
theorem — the future-supported localization matrix `c_{jk} =
(j+1)!·z_k^{j+2}` has nonzero determinant in `Q(i)` at `n = 6`
(computed exactly), and the scaled-Vandermonde factorization certifies
every truncation `n ≤ 12` — so `N_t = M` at committed-tower grade: the
inclusion is CONTENT-FREE here, and the genuine half-sided-modular
content lives only in a continuum limit the record does not commit.

**The 680-narrowing recorded** (narrowing, never extending): the GMA
test on candidate states must be FLOW-GEOMETRIC — does the candidate
state's one-particle modular flow act as a rigid time translation, the
property verified for the declared state — not via inclusion
compression.  F-A1/F-A2 and their kills unchanged.  **Gate 680, the
package's last forcing gate, is ARMED.**
