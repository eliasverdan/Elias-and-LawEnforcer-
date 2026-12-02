# Workstream 5: the scale window (6 November 2026)

- Protocol: `working/W5_PROTOCOL.txt`, frozen prefix sha256 `a16015aa…11be` (witness `working/W5_FREEZE_WITNESS.txt`).
  Deviations D1–D2, results R1–R7 and the referee corrections are below its marker.
- Code and tables: script `w5/w5_window.py`, tables `w5/w5_table_output.txt`.
- Referee: `working/referee_w5.txt`, own code in `working/referee_w5/`. It found 1 MUST-FIX, 2 SHOULD-FIX and 7 MINOR
  points, all accepted; every number was reproduced independently.
- Not yet in `REPORT.md`, which another session is editing.

## The question

Scenario A, the equal-coupling version of the Spin(7,7) theory, needs a strongly coupled completion of the majorant
field at Λ_*. Workstream 1 found that gauge running from a shape-blind start picks the right Majorana vacuum (D5),
but reaches the seesaw scale only if the start sits near 10¹⁶ GeV with a large self-coupling. The hypothesis tested
here: the completion at Λ_* is also where the Majorana sector forms. The test starts W1's running at Λ_* with the
self-coupling at its strong limit, adds the 24 boost vectors above the boost mass M_b, and asks whether M_WR lands in
W1's band [0.6, 1.7] m_R at scenario A's four estimates of (M_b, Λ_*).

## The result

**As frozen: PARTIAL (OVERLAPS, robust).** With the threshold of compact-SO(10) boosts, Δb = (14, 21, 21):

| point | source | M_b (GeV) | Λ_* (GeV) | M_WR / m_R, 27 Majorana cases | in band |
|---|---|---|---|---|---|
| S1 | W3, relation at M_b, cutoff 4πf | 8.63×10¹⁴ | 2.76×10¹⁶ | 2.10–2.58 | 0/27 (above) |
| S2 | W3, NDA cutoff 4πf/√24 | 8.63×10¹⁴ | 5.64×10¹⁵ | no breaking above m_R | 0/27 |
| S3 | W4, relation at the cutoff, 4πf | 5.04×10¹⁴ | 1.61×10¹⁶ | 1.23–1.52 | 27/27 |
| S4 | W4, relation at the cutoff, NDA | 6.45×10¹⁴ | 4.21×10¹⁵ | no breaking above m_R | 0/27 |

**After the referee: undetermined for scenario A, and failing at the best available estimate.**
- The threshold above is the one for boosts that are gauge fields of a compact SO(10). Scenario A's boosts are
  non-compact Spin(6,4) generators made healthy by the majorant.
- For them the Pati–Salam–boost–boost vertex has the opposite sign. At equal couplings their magnetic coupling
  cancels, and the dimension-4 count is Δb = (−2, −3, −3): screening, where SO(10) boosts antiscreen.
- A σ-model operator present only in the non-compact theory enters at the same order, so the net coefficient is not
  yet computed.
- With Δb = c·(4, 6, 6), the in-band result needs c ≥ 3.0–3.25 (compact value 3.5).
- At c = 0 or −0.5 every point misses. S3 lies at 1.8–2.3 m_R, and S3 does not exist at all for c ≲ 0.6, because it
  came from W4's running with the same SO(10) premise.

**A second problem.** With the sign of the induced σ-model operator corrected, scenario A's unitarity scale is about
2.5 f, close to the NDA value. The 4πf points would then be beyond the theory's own cutoff, and at the NDA-type points
the Majorana quartic never turns negative above m_R. This is argued, not yet computed; the main session's unitarity
work is the place to settle it.

**What still stands.**
- D5 is the vacuum direction everywhere it was tested.
- The strong-coupling limit is converged (λ_N = 300 and 1000 agree to 0.1 %).
- Once a crossing exists, M_WR ≈ (3.4–4.3)×10⁻³ Λ_*.
- In W1's setup M_WR cannot fall below about 1.0 m_R, so the band is in effect [1.0, 1.7] m_R.

## What it means

The idea was that the completion scenario A needs is also where the Majorana sector forms. It works only if the
boosts run like the gauge bosons of a compact SO(10). Class N's boosts do not, at tree level, and at the dimension-4
estimate the coincidence fails at every point. The one computation that could still rescue it is the full class-N
threshold coefficient, including the σ-model operator. It would have to come out within about 10 % of the compact
value. Under R5 nothing changes.

The finding also bears on Workstream 4's N3 and `REPORT.md` §10. Their sentence "above the boost mass the gauge fields
and boosts run as in SO(10)" rests on the same premise.

## Not tested

- The class-N threshold coefficient (decisive).
- What the strong sector is, and whether it gives a shape-blind start and only the decuplet.
- The CCWZ portal tr(d_μd^μ)|Δ|².
- A Majorana Yukawa f at its quasi-fixed point.
- The (6,1,1) and other composites.
- One loop within an e-fold of Λ_*.
