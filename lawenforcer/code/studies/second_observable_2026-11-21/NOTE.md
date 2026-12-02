# Check SO: a second observable for the boundary number (21 November 2026)

*Author, 21 Nov: "perhaps the state is nothing or no preference? the most promising premise is essentially that."
Offered a record check for a second observable that depends on the same boundary number: "Yes, check".*

- *Files:*
  - *`BRIEF_SO.txt`, frozen 14:36:54Z (witness `working/FREEZE_WITNESS_SO.txt`, prefix sha256 efb0c9e0…d851).*
  - *`working/INVENTORY_SO.txt`, a read-only inventory of the record.*
  - *`working/so_higgs_scan.py`, its outputs and JSON.*
  - *`working/so_analyze.py`, written after the scan's output had been read.*
  - *`working/referee_so/`, the referee's report and its own runs.*
- *Refereed 21 Nov: `working/referee_so/REFEREE_SO.txt`, MAJOR REVISION; the verdict word changed.
  **`DISPOSITIONS_SO.txt` takes precedence.** This note was revised after the referee's read to follow the
  dispositions, and nobody has re-read it since. The first version (15:03Z) said SECOND-CONDITIONAL and rested on a
  formal Higgs-mass reading that double-counts the scalon at these points.*

## 0. Result

**NONE, in substance (refereed).** On the strict no-preference premise, no measured observable other than α_s depends
on the boundary number t0 in a way the record's machinery can compute. NONE's letter is too strict: the doublet
quartic does move with t0, and doublets that are not the Higgs have an M_h.

The Higgs mass is the only measured candidate. At the 12 MP-SC points, for t0 = 0–0.8 e-fold:

- **The fits' own Higgs doublets have no electroweak vacuum.** In the record's form, λ(m_R) = 4(Λ_h − K²/4B) is
  −0.136 to −0.233 at all 60 rows, where M_h = 125 GeV needs about −0.009.
- **The doublets that do have a vacuum are not the Higgs.** They are pure φ_d, φ_u or σ_d. Pure φ_d gives m_t = 0 and
  m_b = m_τ; pure φ_u gives m_b = m_τ = 0.
- **Their M_h barely moves with t0**: 2.5–10 GeV per e-fold, about 3 GeV across the whole range α_s needs. That is
  less than the record's own one-loop spread. So the Higgs mass could not sharpen t0 even if the Higgs sector worked.
- **The quartics rise towards the window as t0 rises** (+0.02 to +0.065 per e-fold), the same direction as α_s. The
  fits' doublets never reach it; they stay 0.12–0.22 below.

The light-doublet obstruction holds at the meeting-point start for every offset scanned. The other candidates fail as
predicted (section 3).

## 1. The question

Scoping NP2 found one number about the start that the low-energy results remember and the premise does not fix: t0,
the offset between the scalar sector's strong-coupling point and the gauge meeting point. α_s puts it at t0* =
0.42–0.75, with a one-loop uncertainty of about ±0.8. A second measured observable that depends on t0 would turn that
fit into a test.

## 2. The Higgs mass

### 2.1 The record (inventory section 1)

- **The strict start gives no electroweak vacuum on the record's grids:** −0.15 (GL-H) and −0.20 to −0.11 (GL-HS)
  against the −0.0086 needed.
- **The record's diagnosis:** the norm portal makes the scalon exchange K²/4B, which is tree-sized, beat the doublet's
  own quartic, while the GW coefficient B is only loop-sized (GLM NOTE l.544-545).
- **Every M_h near 125 GeV rests on added boundary structure:** PQ-charged couplings, mixings, portals or fitted
  couplings. The record calls M_h "accommodated, not predicted"; at GL-JN3 it was "now an input", superseded at GL-JN4
  by "accommodated through §6.6's upstream fit".
- **A Higgs at 125 GeV needs λ(m_R) < 0**, which by the theorem in DISPOSITIONS_GLJN puts the doublet point below D5.
  The record treats this at its own benchmarks as a question of vacuum lifetime, not as an exclusion.

### 2.2 New: the strict start at the MP-SC points, t0 = 0–0.8 [C, refereed]

- **Setup.** MP-SC's twelve one-loop fixed points, with Λ* held fixed and the start coupling λ₀ = 1/(b₁t0). The
  doublets are evaluated with GL-W's `doublet_eval`, both the fit's own doublet and the lowest one. 52 rows use the
  extended convention and 8 are crossing points (every t0 = 0.8 row of cases S and H).
- **Control.** At t0 = 0 the run reproduces MP-SC's ρ′ exactly. This is a same-code check.
- **The record's form is primary.** GL-O's tree matching (λ_match) is kept only as a labelled variant. At the extended
  rows the heavy matrix carries the scalon at 8B + 12λ_D5(μ_m), not at 8B, so the scalon is counted twice
  (DISPOSITIONS R1).

Record form at t0* (λ(m_R) / M_h in GeV; the referee's numbers):

| case | fit | t0* | fit's doublet | lowest doublet (composition) |
|---|---|---|---|---|
| D | F:0.5 | 0.726 | −0.190 / none | −0.130 / none (φ_d) |
| D | F:0.7 | 0.734 | −0.183 / none | −0.021 / 121.3 (φ_d) |
| D | F:0.8 | 0.748 | −0.180 / none | +0.174 / 159.0 (φ_d) |
| D | F′:0.5 | 0.713 | −0.211 / none | −0.171 / none (σ_d) |
| S | F:0.5 | 0.526 | −0.194 / none | −0.131 / none (φ_d) |
| S | F:0.7 | 0.534 | −0.188 / none | −0.022 / 120.8 (φ_d) |
| S | F:0.8 | 0.548 | −0.186 / none | +0.173 / 158.9 (φ_d) |
| S | F′:0.5 | 0.513 | −0.212 / none | −0.179 / none (σ_d) |
| H | F:0.5 | 0.437 | −0.159 / none | −0.138 / none (φ_u) |
| H | F:0.7 | 0.445 | −0.153 / none | −0.036 / 115.9 (φ_u) |
| H | F:0.8 | 0.459 | −0.151 / none | +0.149 / 156.0 (φ_u) |
| H | F′:0.5 | 0.424 | −0.198 / none | −0.182 / none (σ_d) |

- **Lifetime.** All 30 record-form vacua are long-lived by the record's rule. In the formal (double-counted) reading,
  the fits' doublets' vacua are short-lived at every t0 ≥ 0.2.
- **Nearest approach.** F:0.7's lowest doublet sits 1–6 GeV below the window at t0* and approaches it as t0 rises
  (record form 122.5 GeV at (S, t0 = 0.8), 117.5 at (H, 0.6)). It is a pure φ_d or φ_u doublet, so composition
  excludes it.
- **The vacuum direction.** D5 stays the vacuum direction for t0 > 0 (the referee's Hessian and multistart check).

### 2.3 What would restore a light Higgs [R]

On the record, only added boundary structure does: PQ-charged couplings, a mixing above the cap, L1 boundaries or
portals, or a fitted coupling. Each is a preference at the start, so it changes the premise under test.

## 3. The other candidates [R]

- **Neutrino masses and leptogenesis.** The start enters through M_N = f M_WR/g_R and the logarithm in the type-II
  coefficient, and declared or fitted numbers absorb both. Under B1 the type-II boundary sits at Λ_b ~ 30 M_WR, where
  the thermal fits exclude the window; only a declared non-thermal history readmits it. The record treats η_B as an
  admission rule.
- **Proton decay.** The 5.1–6.5 × 10¹⁵ GeV bound concerns the soldered SO(10) cousin. In this benchmark the gauged Z₃
  makes the proton exactly stable.
- **Others.**
  - The scalon and the heavy spectrum are unmeasured.
  - Gravitational waves from the transition were never computed.
  - r needs an identification the record does not supply.
  - θ̄, the electroweak scale and dark matter are declared.
  - M_W belongs to the same gauge relation as α_s.

## 4. Predictions (scored after the referee)

| | Prediction (brief) | Outcome |
|---|---|---|
| S1 | the Higgs mass is the only serious candidate; it depends on the declared composition; the record uses it as an input (70 %) | held; its dependence on t0 is weak |
| S2 | neutrino masses and leptogenesis constrain declared combinations (85 %) | held |
| S3 | nothing else measured depends on t0 (85 %) | held |
| S4 | SECOND-CONDITIONAL 55 %, NONE 35 %, SECOND-FOUND 10 % | **failed**: NONE |

The scan's header predictions mostly failed as written (DISPOSITIONS, PREDICTIONS):

| Header prediction | Outcome |
|---|---|
| Control | held |
| The quartic | named the wrong quantity |
| "Moves by less than 0.08" | holds only for the record's form |
| "No combination in the window" | failed in the formal reading, and for one non-Higgs row in the record's form |
| "The lowest doublet is no better" | failed |
| "D5 is not global wherever λ_local < 0" | held, as a theorem that could not have failed |

## 5. Limits

- The record's same-order doublet terms were not computed here: dK1 (−14 GeV at GL-EB's H*), the scale of B (4.3 GeV
  per e-fold), dl_1loop (2–4 GeV) and the one-loop tuning. The vacuum sits at v = 2–3 μ_m.
- α_s on the SM side was held at 0.1180. At the premise's 0.122–0.125, M_h would fall by 3–10 GeV.
- Only the one-loop points were run, with Λ* held fixed.
- GL-HS's composition chain, the record's self-consistency test, has not been run at these points.

## 6. Record lines applied (after the referee)

- `../no_preference_two_loop_2026-11-21/NOTE.md`: a dated pointer to this check.

## Rider, 21 Nov 2026 (Test HSM; appended, the lines above are unchanged)

- The open item, GL-HS's composition chain at the MP-SC points, was run as Test HSM (`../higgs_meeting_point_2026-11-21/`,
  refereed; `DISPOSITIONS_HSM.txt` takes precedence). It used B1 at t0 = 0 and at t0*.
- The Higgs window is EMPTY within the cap |E| ≤ 0.01 on the declared PQ-breaking mixing, at both start couplings.
  - Where self-consistency closes, the electroweak vacuum fails (λ(μ_m) = −0.224 to −0.129).
  - Near tan β → 1, 125 GeV with a long-lived vacuum needs |E| ≈ 0.04, beyond the cap, which marks the first-order
    regime of the record's model of E.
  - In case H's large-s branch, S1 fails.
- This section's near-window doublets are not self-consistent compositions.
