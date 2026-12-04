# Scoping MD: can a principle set the mixing dial? (23 Nov 2026)

**Status: MD-NONE** (frozen label, PROTOCOL_MD s.4). Refereed once (`working/referee_md/REFEREE_MD.txt`: MAJOR REVISION
of the typicality reading and the summary; the label and Q2-Q9 confirmed). Revised here; `DISPOSITIONS_MD.txt` takes
precedence.

**In short.**
- **What the dial is.**
  - At the benchmark (GL-JN4 K1), the light Higgs is cos b Phi_u + sin b (0.028 Phi_d - 0.9996 Sigma_d), with
    tan b = 0.564.
  - On K1's family the top and bottom masses tie three things together: y = y_t / cos b and tan b d_Phi = Y_D / y_t.
    So the common Yukawa y(m_R), tan b and the Phi_d share are one parameter, and the Higgs mass follows it (322.6 GeV
    per unit y).
  - The window is any one of: y(m_R) in [0.519, 0.537]; tan b in [0.529, 0.611]; Phi_d share in [0.0256, 0.0296].
  - Given E's direction, the top mass fixes E's amplitude. On K1's family the dial is the ratio of E's Phi_u-Phi_d
    entry to its Phi_u-Sigma_d entry: -0.79 % at K1 (b84/b86 = 0.0145 at Lambda_b).
  - It is one of the benchmark's two Higgs levers. The other, the neutrino fit's f3, is held at K1's value here.
- **Why minimal mixing cannot set it** (GL-H's earlier finding, confirmed here at the benchmark).
  - At this boundary the Hermitian blocks do not mix Phi and Sigma, and the lightest PQ-exact down state is pure Phi_d.
  - The fermion masses need a light state that is mostly Sigma_d with a small Phi_d share, and only a two-entry E
    supplies that.
  - GL-H's model P (no rank-one E along a PQ-exact down eigenstate works) has no fit. It would need a Sigma coupling of
    17 to 5000 over the (y, s) range, and y comes out negative throughout.
- **No attractor.** The running maps the 28 parity-even, CP-even PQ-breaking directions onto E almost isotropically
  (s1/s2 = 1.08). Its most responsive direction (E_00) admits no third-family fit.
- **No single coupling works.**
  - Each of the four couplings feeds essentially one entry of E. b86's running feeds the Phi_u-Phi_d entry at 2e-6 of
    the Phi_u-Sigma_d entry, about 4000 times short of K1.
  - None gives a proper fit. The one algebraic root (u86) sits at a level crossing with the Phi_d state, outside the y
    window.
- **The vacuum cannot supply it.** E carries PQ charge 2 under any PQ combined with gauge Cartans, and the D5 vacuum
  preserves PQ.
- **Random PQ breaking rarely gets close.**
  - With an isotropic direction in the natural metric, 2.4 % of directions admit a proper third-family fit.
  - 0.18 % (35 of 20000) give a surrogate y in the y window.
  - Off K1's family, y does not fix the Higgs mass. Of four such directions run through the full chain, none has both
    y and M_h in their windows. The Higgs-window fraction itself was not computed.
  - Every proxy gives a few per mille, in one metric that tilts against K1's pattern.
- **A coincidence that misses.** y/g_L(m_R) = 0.974. Setting y = g_L would give about 129.3 GeV, just outside the window.
- **Reading.**
  - Inside the benchmark's declared setting the dial is an input, set with M_h in view. It is reached rarely: a few per
    mille in y, Higgs fraction not computed.
  - Deriving it needs a structure the setting lacks: one that ties the Phi~ Phi channel of PQ breaking to the
    Phi~ Sigma channel at about 1.5 %, or a Phi_d-Sigma_d mixing. The second would give up the norm-only boundary.
- Nothing lowers the input count.

## 1. Question and protocol

- **Why.** Ranking RK found one working light-Higgs mechanism, the benchmark GL-JN4 K1. Check BV found it inside the
  window at fixed two-loop order over 0.5-2 m_R. Its Higgs mass follows the PQ-breaking mixing E(m_R) ("the Higgs flag
  is by construction", GL-JN4 REF-FIX M1). The author, 23 Nov: "let's work on the mixing dial".
- **Protocol.** PROTOCOL_MD.txt, frozen 2026-11-23T09:00:55Z (prefix sha256 8641e430...9ba4; FREEZE_WITNESS_MD.txt).
  - Setting: K1's (GL-HE's 191 model, P134 at Lambda_b = 1.5e15 GeV, K1's Majorana couplings, the tied-sign real
    completion). Higgs mass: the engine's frozen V0 with dK1, cross-checked by V0_own. Window 122.2-128.2 GeV.
  - D1 (desk): can D5 break PQ? D2 (desk): the dial in the light-sector algebra.
  - P1: minimal mixing (GL-H's model P). P2: the attractor of the running in the 28-dimensional parity-even, CP-even,
    |PQ| = 2 space (natural, O(248)-invariant metric). P3-P6: the single tied couplings.
  - T: typicality under isotropic PQ breaking (a surrogate, a reading). A gauge-Yukawa reading.
- **Record survey.** working/RECORD_SURVEY_MD.txt (spot-checked by the referee, all as stated). Its one omission is
  GL-H's R1, the precedent for P1.

## 2. What was built (working/)

- `md_common.py` (the engine and helpers); `md_controls.py` (MD-C1-C3); `md_space.py` (P2, MD-C5); `md_p1.py` (P1) and
  `md_p1_diag.py` (its diagnostic); `md_chains.py` (P2-P6, the K1 check); `md_typ.py` (T); `md_d2.py` (D2,
  gauge-Yukawa); `md_score.py` (labels, bookkeeping).
- The parity and CP maps are the theta-bar scoping's (s1_Pm_Cm.npz), verified against the engine's invariants.
- The drivers' headers were edited after their runs to record results (as in Check BV).

## 3. Controls

| control | what | result |
|---|---|---|
| MD-C1 | K1's V0 reproduced | 124.754140 GeV against the stored value (4.9e-8) |
| MD-C2 | the response code vs GL-JN4's stored J | 2.5e-14 |
| MD-C3 | Pm, Cm against the engine's invariants; 28 dimensions; partner images; tied vectors in the space | P 7.1e-15, CP 7.7e-15; 28; exact; 2.9e-14 (a verification, not a re-derivation: departure (a)) |
| MD-C4 | model P's identities | vacuous: no model-P point exists. At fitP's output the t, b, tau equations hold to 2e-16 (referee R2) |
| MD-C5 | linearity of E(m_R) | 5.8e-7 (one column here; all 28 by the referee, worst 5.8e-7) |
| K1 check | GL-JN4's chain on K1's own direction returns K1 | 6.9e-12 |

**Departures from the protocol** (DISPOSITIONS_MD F2):
- (a) MD-C3 was a verification of the stored maps, not a re-derivation.
- (b) The label was assigned with MD-C4 vacuous. That is harmless: NO-FIT is decided before anything C4 checks.
- (c) MD-C5 was run on one column.
- (d) model_p accepted |s| < 3.5 rather than s in (0, 3.5). Immaterial.
- (e) T's root rule differs slightly from the protocol's wording. The counts are the same.
- (f) T's validation offset was 0.0021, above the 0.002 rule. T is quoted with that offset, as s.2.5 allows.
- (g) P2-P6 started at a = 1 on a direction scaled to |E| = 0.0283, which is equivalent.

## 4. Results (working/md_score_run1_output.txt; out/*.json)

- **D1: the D5 vacuum cannot supply E.**
  - In W1's PQ (Delta_R 0, Delta_L 2, Phi 1, Sigma 1), Delta_R is neutral and n_D5 is exactly invariant under the
    engine's PQ rotation (referee R1).
  - E (the holomorphic z_u z_d) is neutral under B-L, T3L and T3R, so it keeps PQ charge 2 under any PQ combined with
    those gauge Cartans.
  - A vacuum with both triplets non-zero preserves PQ - (2/t_L) T3L, under which E still has charge 2. It could allow
    z_d z_d- or z_u z_u-type terms, not E.
  - The type-II induced vev is zero in the unbroken phase at m_R.
- **D2: the dial in the light-sector algebra** (md_d2.py).
  - At K1 the Hermitian blocks are diagonal:
    - M_u eigenvalues 0.0524 (Phi_u) and 0.0867 (Sigma_u);
    - M_d eigenvalues 0.0508 (Phi_d) and 0.0865 (Sigma_d).
  - The light state is u = (1.0000, 0.0006) and d = (0.0277, -0.9996). d.M_d.d = 0.0865, and |E|/tan b = 0.0501
    cancels 57.9 % of it. That leaves K = lam_h/2 = 0.0182, as GL-HS's formula has it. B = 0.0081.
  - The Phi_d share follows d_Phi / d_Sigma = (E_00/E_01)(lam_h - w_Sigma_d)/(lam_h - w_Phi_d) = (-0.0079)(3.50) =
    -0.0277 (exact: -0.02775, referee R4).
  - On K1's family, y = y_t / cos b and tan b d_Phi = Y_D / y_t, to 1e-6 (referee R4).
- **P1: model P has no fit.** This confirms GL-H's R1 (GLH_REPORT l.33-35) and GL-HS (l.156-157) at the benchmark.
  - With d = d0 = pure Phi_d (Sigma admixture 2.4e-6), the tau equation needs s = 2994 at K1's (y, s).
  - Over a sweep of six (y, s), the needed s runs from 17 to 5213 and y is always negative. Any fixed point would sit
    near s = 4, outside the range (referee R2).
  - Structurally: with M_d diagonal, d is proportional to (lam - M_d)^-1 E^T u. A rank-one E along an M_d eigenvector
    returns that eigenvector, so pure Phi_d needs s -> infinity and pure Sigma_d needs y -> infinity.
- **P2: no attractor** (md_space.py).
  - J28's singular values are 1787, 1649, 1150 and 1132, so s1/s2 = 1.08.
  - The s1 image is almost pure E_00 (-0.9985); its |cos| with K1's E is 0.033. It admits no third-family fit (no
    root, or |s| about 7400).
  - Because each tied coupling feeds essentially one E entry (cross-feed of the running at most 6.4e-3), s1/s2 mainly
    reads the metric's weighting of the four feeders.
- **P3-P6: no single coupling works** (md_chains.py; the referee's algebra R3).
  - u84 has no root.
  - u85 has roots only at |s| 158-1221.
  - u93 gives y = 86, or no root.
  - u86 has one root, y 0.469-0.471, at a level crossing with the Phi_d state (gap 2e-6 to 8e-6, against K1's 0.014),
    outside the y window.
  - GL-JN4's chain closes none of them with either sign.
- **T: typicality** (md_typ.py; a surrogate with the blocks held; DISPOSITIONS_MD F3).
  - Out of 20000 isotropic directions, 640 pass the fit test. 167 of those are a spurious low cluster: y near 0.01,
    |s| 2.4-3.5 just under the cut, and the composition reversed.
  - That leaves 473 proper fits (2.4 %). 35 of them (7.4 %; 0.18 % of all directions) have a surrogate y in the y
    window.
  - Off K1's family, y does not fix M_h, and the surrogate's error there is about 0.01 in y (it was 0.0021 at K1). The
    referee ran four window members through the full chain:
    - 6992: y 0.543, 131.5 GeV;
    - 2100: y 0.530 (inside the y window), 121.1 GeV;
    - 3863: y 0.546 (outside the y window), 125.05 GeV;
    - 238: no closure.
  - So the fraction with M_h in the window was not computed. Every proxy gives a few per mille (20-57 per 20000).
  - The metric is one choice. Phi is 8 of 248 components, which tilts the sample towards E_00, against K1's pattern.
- **Gauge-Yukawa reading** (md_d2.py).
  - At m_R: g_4 = 0.5681 and g_L = g_R = 0.5408, so y/g_L = 0.974. g_L lies above the y window's upper edge (0.5372);
    y = g_L would give about 129.3 GeV.
  - At Lambda_b: y = 0.4935 and g_L = 0.5740.
  - Not a principle on the record.

## 5. Labels (frozen, PROTOCOL_MD s.4)

- MD-DERIVED: no. P1 has no fit.
- MD-ATTRACTED: no. s1/s2 = 1.08 < 3, and the attractor admits no fit.
- **MD-NONE.** The dial stays an input. T says only that random PQ breaking reaches the y window a few times per mille.

## 6. Predictions (PROTOCOL_MD s.5, scored as written)

- Q1, the controls pass after debugging (85 %): **NOT MET AS WRITTEN.** C1-C3 and C5 pass; C4 is vacuous because no
  model-P point exists.
- Q2, D5 cannot break PQ (90 %): **TRUE.**
- Q3, a model-P fit exists (70 %), in the window (15 %): **FALSE.** The 70 % prior ignored GL-H's precedent.
- Q4, s1/s2 < 3 (75 %): **TRUE** (1.08).
- Q5, at least three single couplings give no closed fit (75 %): **TRUE** (four of four).
- Q6, P(y in the window) below 5 % (70 %): **TRUE.** It holds under every proxy.
- Q7, the label (MD-NONE 75 %): **MD-NONE.**
- Q8, g_L(m_R) in the y window (35 %): **FALSE** (0.5408 > 0.5372).
- Q9, nothing lowers the count (95 %): **TRUE.**

## 7. Limits

- The benchmark's setting is taken as given, with GL-JN4's and BV's limits; f3 is held at K1's value.
- P1's failure is structural (M_d diagonal at P134), so it covers every rank-one E along a PQ-exact down eigenstate. It
  does not cover other structures.
- "No closed fit" means GL-JN4's Newton failed from three starts. The referee's light-sector algebra finds nothing
  proper for the chain to miss.
- The attractor is read at linear order in the charged couplings, over Lambda_b -> m_R, in one metric.
- T is a y-proxy in one metric. Its Higgs-window fraction was not computed.
- The frozen V0 read-out is not sign-safe (DISPOSITIONS_MD F13). On the physically identical -E branch, light_fit's h
  is not M4's eigenvector, and V0 is wrong while V0_own is right. No MD number is affected, because nothing closed on
  that branch. It is a flag for the record.

## 8. What it means for the record

- The benchmark's E lever is now pinned down. On K1's family it is one parameter: y(m_R), tan b and the light Higgs's
  Phi_d share move together. The top mass fixes E's amplitude given its direction. The window is narrow: y +-1.8 %,
  tan b 0.53-0.61.
- Inside the declared setting nothing sets it: not the vacuum, the running, a minimal-mixing rule or a single coupling.
  A "no preferred PQ shape" premise reaches the y window only a few times per mille. The record's "accommodated, by
  construction" (GL-JN4 M1) stands.
- A derivation would need a structure outside the setting: one that ties the Phi~ Phi channel of PQ breaking to the
  Phi~ Sigma channel at about 1.5 %. Alternatively, a PQ-neutral Phi-Sigma mixing tied to something already fixed,
  which gives up the norm-only boundary. Door 0 is the nearest open item on the record.
- A record-level flag (F13): any V0 read on a closed fit with the other E-sign pattern is wrong. Compare the plane K
  with lam_h/2 to find such points.
- Nothing lowers the input count. The papers are not edited.

## 9. Record lines applied (after the referee)

- Dated riders:
  - `../gl_mechanisms_2026-11-06/NOTE.md` (the result and the F13 flag);
  - `../higgs_mechanism_ranking_2026-11-22/NOTE.md`;
  - `../premise_inventory_2026-11-16/NOTE.md` (Rider 9).
- Memory.
- Nothing else is edited.
