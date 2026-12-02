# Workstream 5C: how the majorant-healed boosts run the Pati–Salam couplings (6 November 2026)

- **Protocol:** `working/W5C_PROTOCOL.txt` (frozen prefix sha256 `7378c04c…7d22`). Deviations D1–D3, results R1–R7 and
  the referee corrections are below its marker.
- **Scripts (`w5/`):**
  - `w5c_vacpol.py`: the loop;
  - `w5c_ym_check.py`: the convention check;
  - `w5c_effect.py`: the consequences;
  - `w5c_edge.py`: the window edges.
- **Referee:** `working/referee_w5c.txt`, own code in `working/referee_w5c/`. It raised 1 must-fix, 3 should-fix and
  6 minor points, all applied.
- Not in `REPORT.md`, which the main session is editing.

## The question

Scenario A's 24 boosts are non-compact Spin(6,4) gauge fields made healthy by the majorant. Workstream 5's referee
showed that this flips the sign of their magnetic coupling to the Pati–Salam fields: gyromagnetic ratio 0, where gauge
bosons have 2. That referee estimated a threshold of (−2, −3, −3), with one effect of the same order left uncomputed.
This workstream computes the full one-loop coefficient.

## Method

- In unitary gauge the eaten Goldstones are the boosts' longitudinal modes. The boost sector is then a multiplet of
  charged massive vectors with gyromagnetic ratio g_m, and the uncomputed effect is part of that longitudinal dynamics.
- The Pati–Salam vacuum polarisation is computed exactly at one loop in dimensional regularisation.
- Controls:
  - gauge invariance (transversality) holds exactly;
  - a complex scalar fixes the normalisation;
  - the Yang–Mills point, identified independently from the SU(2) Yang–Mills vertex, gives exactly 7/2;
  - the minimal Proca gives the Nielsen–Hughes value 1/2.

## Results

**The coefficient** (per unit Dynkin index, W1's convention; computed here, confirmed by the referee in a second gauge
and analytically):

  c = 3 g_m − 5/2.

| | g_m | c | Δb for the (6,2,2) |
|---|---|---|---|
| gauge bosons (compact SO(10)) | 2 | +7/2 | (14, 21, 21) |
| minimal Proca | 1 | +1/2 | (2, 3, 3) |
| **class N (majorant-healed)** | **0** | **−5/2** | **(−10, −15, −15)** |

- **The naive count is incomplete.** g_m² − ½ is right only at g_m = 1 and 2; at g_m = 0 it misses −2. The missing
  part is the longitudinal (Goldstone) couplings. In the Stueckelberg form they split into +2 from the Goldstone's own
  couplings to the field strength and −4 from the Goldstone–boost–field vertex.
- **The screening is strong.** Majorant-healed boosts screen the Pati–Salam couplings five times more than the
  leading estimate.
- **Drift.** If the block couplings drift by 20 %, c ranges from −3.1 to −1.9.
- **Higher-dimension terms.** The loop also generates dimension-6 and dimension-8 current–current terms. These do not
  change the gauge-coupling running, but they grow with energy and dominate near the cutoff: about 35× the logarithmic
  part at 2.5 f. They show independently that the boost sector is strongly coupled from about 1.5–2 f, in line with the
  main session's corrected W6.

**W4's equal-coupling relation imposed at the cutoff.**
- At 4πf there is no consistent boost mass, for any drift.
- At the naive-dimensional-analysis cutoff there is only a degenerate solution, with the boosts at m_R itself. It
  disappears if the screening is 3 % stronger.
- Equal couplings survive only as a matching condition at the boost mass (W3's S1).

**W5's mechanism.**
- The class-N screening lowers W5's window edge from about 10¹⁶ to 6.5–7.9×10¹⁵ GeV (3.0–3.6 f).
- By the frozen protocol, which used W6's earlier 3.5 f bound, the word is **REOPENED**.
- W6's corrected bound puts the boost sector's strong coupling at 1.36 f (soft 1.92 f). Against that, every window edge
  is at least 1.5× too high.
- **W5 stays excluded.** The earlier "knife-edge" reading is withdrawn.

## What it means

- The one coefficient both the W5 referee and W4 left open is now computed and independently confirmed: c = −5/2 for
  scenario A's boosts.
- It closes the hope recorded in W4, that the uncomputed term would restore enough antiscreening (about 40 %) to save
  the relation at the cutoff. It does the opposite.
- It does not reopen W5. W5 fails on the boost sector's own strong coupling.
- Nothing changes the count of declared inputs.

The reusable fact: a non-compact gauge field made healthy by a majorant acts on the compact couplings like a charged
vector with gyromagnetic ratio set by the block couplings, contributing c = 3g_m − 5/2 per unit index.
