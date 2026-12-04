# Audit AA-R: the benchmark's hard items with the PQ item stated at m_R (24-25 Nov 2026)

**Status:** desk study with computed rows, refereed once. The referee classified independently before opening the
score. Grade: MAJOR REVISION of the rules, count upheld. `DISPOSITIONS_AAR.txt` takes precedence over this note, over
`CLASSIFICATION_AAR.txt` and over the score. Protocol frozen 2026-11-24T21:46:42Z (sha256 5b605300...18738b).
Asked by the author on 24 Nov ("let's do the 2 open items"), after Check ST-E. The first open item, Check ST-L, is
section 11 of `../sigma_tie_st_2026-11-24/NOTE.md`. Numbers marked [referee] are post hoc; [E] marks an estimate.

## 0. In short

- **The count of hard items stays 7:** λ_N, pF, q, the portals, the mixing E_ud(m_R), real couplings, the choice
  of fit. Counts of 5 and 6 are rejected.
- **The table is now stated at m_R.** The benchmark's own rule already sets the PQ couplings from a target mixing
  at m_R, so the restatement describes the benchmark as it was built. It does not change the count: one PQ number
  is still chosen and one is still closed by the fit.
- **"Inert" now needs three things:** the seven flags, the benchmark's own robustness rows, and, where the rows
  decide by less than 0.3 GeV, an effect on M_h of at most 0.5 GeV. The flags alone are no longer enough.
- **Two earlier grounds were wrong, though the earlier count was right.**
  - The rule's setting (D3) is not inert. Its eight settings are eight values of the mixing, and M_h follows the
    mixing to 10⁻⁵ GeV [referee]. It is the same item as the mixing, not a separate inert one.
  - The partner sign (D2) is inert only with the mixing target held. With the ultraviolet direction held the
    opposite sign has no benchmark at all [referee].
- **λ_N and q stay hard.** Both pass the flags everywhere tested, and both lose the robustness rows at an end of
  their range by 0.7-1.0 GeV.
- **Decided on 25 Nov, under the author's delegation:** the rule's setting is folded into the mixing (count 7, the
  referee's ruling). Kept as a separate item it would make the count 8.
- Nothing lowers the baseline count. The mixing's value 0.0283 is the benchmark's fitted one.

## 1. What was frozen

- **Rule S**, for which low-energy conditions may be held. A boundary number may be stated at m_R if the quantity
  is one the baseline declares there, is a coupling and not a result, maps one-to-one, and leaves the count
  unchanged. It admits E_ud(m_R). It refuses tan β, the fit's (y, s) and M_h.
- **Two readings of class R:** R-FLAGS (the seven flags at every sampled value, Check IC's letter) and R-STANDING
  (also K1's standing: N3R true and the scale row inside the window).
- **Ranges:** λ_N over 0.3-3; pS over 0.7-1.4 at pF = 0.3.
- **A consistency clause:** R-STANDING applied to Check IC's own inert items.
- **My position, frozen:** R-STANDING on the restated list.

The rule was written with Check ST-E's results in view, and the protocol says so. Blind at the freeze: all of
Check ST-L, and the rows at seven of the eleven variants.

## 2. Evidence

M_h with dK1 in GeV. "Row" is the scale row with the one-loop B recomputed at 0.5-2 m_R; the window is 122.2-128.2.

**Mixing held (Check ST-E's solutions; rows from this audit)**

| variant | value | seven flags | M_h | N3R | row | K1's standing |
|---|---|---|---|---|---|---|
| E070 | pS 0.7 | hold | 125.698 | true | 123.31-129.23 | no, by 1.03 |
| E080 | pS 0.8 | hold | 125.140 | not defined | 123.09-128.48 | no, by 0.28 |
| K1 | pS 0.9 | hold | 124.754 | true | 122.97-127.83 | yes |
| E100 | pS 1.0 | hold | 124.667 | true | 122.92-127.25 | yes |
| E110 | pS 1.1 | hold | 124.691 | true | 122.97-126.77 | yes |
| E125 | pS 1.25 | hold | 124.876 | true | 123.20-126.23 | yes |
| E140 | pS 1.4 | hold | 125.178 | true | 123.56-125.86 | yes |
| KE03 | λ_N 0.3 | hold | 127.206 | false, by 0.006 | 125.67-128.27 | at the edge (0.07) |
| KE3 | λ_N 3 | hold | 123.669 | true | 121.53-127.48 | no, by 0.67 |

**Rule re-applied or direction held (Checks ST-L and IC; rows from Check ST-L and this audit)**

| variant | value | seven flags | M_h | row | K1's standing |
|---|---|---|---|---|---|
| L03 | λ_N 0.3 | hold | 126.594 | 124.90-127.76 | yes |
| L055 | λ_N 0.55 | hold | 125.620 | 123.87-127.81 | yes |
| L17 | λ_N 1.7 | hold | 124.177 | 122.209-127.71 | by 0.0095 (not resolved) |
| L3 | λ_N 3 | hold | 123.517 | 121.34-127.38 | no, by 0.86 |
| O1 | other partner sign | hold | 124.917 | 123.20-127.95 | yes |
| T2c | rule setting | hold | 124.037 | 122.08-127.33 | no, by 0.12 |
| T1b | rule setting | hold | 124.850 | 123.09-127.90 | yes |

- The thin margins carry no weight. The 0.5 m_R entry moves by 0.018 GeV per 1 % of the lower scale, and K1's own
  entry there differs by 0.97 GeV between the record's two one-loop matchings [referee].
- The row's width follows M_WR/m_R: 6.0 GeV at λ_N = 3 (wider than the window), 4.9 at K1, 2.3 at pS = 1.4
  [referee]. So losing the rows at λ_N = 3 is as much about M_WR/m_R = 1.05 as about M_h.
- At E080, and at L3 and KE3, the exact-spectra entries of N3R are unusable or 1 GeV off. No class turns on them.
- The referee recomputed the fits at λ_N = 0.3 and 3 by another route (2×10⁻¹³), the two deciding rows (T2c, L17)
  and the vacuum search on 137 starts of its own. Nothing was found wrong in the numbers.

## 3. The count

**The frozen score** printed four cells: 6 and 8 on Audit AA's list, 5 and 7 on the restated list (flags only, then
flags with standing). The referee's own classification, made before opening the score, gave the same four.

**The referee's ruling** (accepted; `DISPOSITIONS_AAR.txt` F1-F4):

| item | class | why |
|---|---|---|
| λ_N | C | loses the rows at 3 by 0.86 GeV (0.67 with the mixing held); moves M_h by 3.1-3.5 GeV over its band |
| pF | C | carried |
| q | C | loses the rows at pS = 0.7 by 1.03 GeV; 0.94 GeV on M_h; a band, not a convention |
| portals | X | carried |
| the mixing E_ud(m_R) | X | the Higgs lever; its value comes from an upstream fit; Scoping MD closed its derivation |
| second PQ number | T | closed by the third-family fit |
| real couplings | D | carried |
| partner sign | R | with the mixing target held: +0.16 GeV, rows hold |
| rule setting | none | it is the mixing's value; M_h = f(E_ud) to 10⁻⁵ GeV over the eight settings [referee] |
| choice of fit | C | carried |
| b85, b93 | R | negligible by size |

T_hard = 7.

- **Why not the flags alone.** λ_N passes them only because K1 sits mid-window. With b84 8 % lower, inside its own
  passing interval, λ_N = 3 would fail [E]. A class should not depend on another item's fitted value. The record's
  frozen definition of the benchmark working (Ranking RK) already requires every computed row inside.
- **Why not the rows alone.** Four variants are decided by 0.006-0.3 GeV. The size test settles those, and the two
  tests agree on every item.
- **Why the table is stated at m_R.** The statement is chosen once for the whole table, on three facts of the
  record: the benchmark's rule holds a target mixing at m_R; the partner sign's accepted class was obtained that
  way and is false otherwise; the rule's settings also move the direction. No class was lowered by the choice.
- **On Audit AA's list** the frozen cells (6 and 8) are not what the evidence supports. With the direction held the
  partner sign is hard, so those cells are 7 and 9.

## 4. What must be derived for the light Higgs

From stored variants unless marked. "Flags" means the seven frozen flags; "standing" means K1's robustness rows.

| item | effect on M_h | range with the flags | range with the standing |
|---|---|---|---|
| the mixing E_ud(m_R) = 0.02826 | 0.21 GeV per 1 % [referee] | −12 % to +16 % [E] | about ±3 % (lost at −3.4 %) |
| pF = 0.3 | 0.05-0.075 GeV per 1 % | 0.2 to about 0.42 (six flags, no vacuum search) | 0.28-0.33 [E] |
| portals = 1 | 4 GeV per 1 % (earlier record) | 0.6-0.9 % [E] | 0.1-0.2 % [E] |
| λ_N = 1 | −2.5 to −3.7 GeV per decade | 0.3 to 3 | 0.3 to about 1.7 |
| q (pS = 0.9) | within 1.03 GeV over 0.7-1.4 | 0.7 to 1.4; ends near 1.43 [E] | about 0.84 [E] to 1.4 |
| choice of fit | rises with f₃ (earlier record) | not varied | not varied |
| real couplings | none | a CP premise | |

- Given the mixing, q is not needed for M_h to 1 GeV. It is still needed to close the top fit (b84/b86 must follow
  it), for the M_WR band and for the standing.
- Not needed once these are given: the partner sign, the rule's setting, b85 and b93.
- The tightest requirement is on the portals, which no check in this line has varied.

## 5. Predictions

P1 TRUE, P2 FALSE (pS = 0.8 loses the rows), P3 TRUE, P4 FALSE (the setting T2c loses them: 122.08 GeV against my
estimate 122.26), P5 TRUE as scored (the cells are superseded), P6 TRUE, P7 TRUE, P8 TRUE. P1, P3 and the first
clause of P5 were not blind.

## 6. Limits

- A desk study on Checks IC, ST, ST-E and ST-L, whose limits carry: K1's f_in, no neutrino side at any variant,
  one-loop matching with dK1 at m_R plus the margin rows, multistart vacuum searches.
- pF, the portals, real couplings and the choice of fit were not tested by Check IC's procedure by anyone.
- The opposite sign with the mixing held exactly has no variant (the 0.04 GeV is an estimate).
- λ_N's interior with the mixing held was not sampled.
- The identities E_ud = −(√3/8) c86(m_R) and M_h = f(E_ud) are numerical.
- Solution branches not connected to K1 were not searched.

## 7. Open, and record lines

- **The decision on the rule's setting** was left to the main session by the author on 25 Nov ("do whatever you
  think is most appropriate"): folded into the mixing, count 7. The author may reverse it.
- **Riders applied on 25 Nov**, each a dated block appended to a note: the GL note, Ranking RK (Rider 8), the
  premise inventory (Rider 15), Check IC's note and Audit AA's note. They also carry the lines Checks ST, ST-R and
  ST-E had left proposed. No frozen protocol, score or dispositions file of another check was edited. The list is at
  the end of `DISPOSITIONS_AAR.txt`.
- **Not done:** START_HERE and the packs; nothing is committed.

Files: `PROTOCOL_AAR.txt`, `FREEZE_WITNESS_AAR.txt`, `DEVIATIONS_AAR.txt`, `CLASSIFICATION_AAR.txt` (auditor,
pre-referee), `DISPOSITIONS_AAR.txt`, `working/aar_run.py`, `working/aar_score.py`, `working/out/`,
`working/referee_aar/REFEREE_AAR.txt`.
