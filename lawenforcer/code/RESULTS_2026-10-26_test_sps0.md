# Test SPS-0: a Litim–Sannino-type UV fixed point for SU(4) with a 10-plet scalar (frozen protocol, 26 October 2026)

*The author's request (26 Oct): "Freeze and run Test SPS-0: does a perturbative Litim–Sannino-type UV fixed point exist
for SU(4) with odd-quadrality vector-like fermions and a (10,1,3)-type scalar Yukawa-coupled to them, and what sign
pattern do its single- and double-trace quartics take?"*
- *Context: `notes/framework_design_2026-10-26/NOTE.md` §9 (the rigidity survey), §9.5 (the pre-checks).*
- *Prototyping disclosure: the beta-function engine, its controls and the three parts were prototyped in scratch before
  freezing, as the record's rules allow. The expectations stated below are the prototype outcomes.*

## 0. Question, model, rules

### 0.1 Model (the toy, and how it differs from the record)

- **Gauge group:** SU(4) only. The SU(2)_L × SU(2)_R factors are not gauged: this is the first step named in §9.5.
- **Fermions:** N_F vector-like pairs (ψ_i in the 4, ψ̃_i in the 4̄), Weyl, i = 1..N_F. Both have c = −1, so strict K2
  is respected (odd quadrality).
- **Scalar:** one complex S in the 10 (symmetric), so c = +1, a K2-admissible boson. It stands in for the (10,1,3); its
  SU(2)_R and family indices are dropped.
- **Yukawa:** L ⊃ −½ y S*_{ab} ψ_i^a ψ_i^b − ½ ỹ S_{ab} ψ̃_{ia} ψ̃_{ib} + h.c., summed over N_S ≤ N_F flavours.
  The symmetry is O(N_S) flavour, with S's U(1) (S charge 2q, ψ charge q, ψ̃ charge −q).
- **Quartics:** V = u (Tr S†S)² + v Tr(S†S S†S): the double trace u and the single trace v. These are the only
  SU(4) × U(1) invariants at degree (2,2).
- **Orbits.** Write σ_k for the Takagi values of S.
  - At fixed norm, Σσ⁴/(Σσ²)² ∈ [¼, 1]; the maximum 1 is the rank-one orbit (SU(4) → SU(3)), the minimum ¼ the
    spread orbit (SU(4) → SO(4)).
  - Bounded below iff u + v > 0 and u + v/4 > 0.
  - Rank-one is selected iff v < 0: the colour analogue of the D5 side. Spread is selected iff v > 0.
- **Scheme:** "2-1-1" (two-loop gauge, one-loop Yukawa and quartic), Litim–Sannino's leading order. Machacek–Vaughn
  conventions: L = −½ Y^a ψψφ_a + h.c., V = λ_abcd φ⁴/4!, κ = ½ for Weyl fermions.
- **Couplings:** α_g = g²/16π², α_y = y²/16π², α_u = u/16π², α_v = v/16π², with t = ln μ.
  - An eigenvalue θ of ∂β/∂α at a fixed point is relevant (UV-attractive, a free parameter) if θ < 0, and
    irrelevant (predicted) if θ > 0.

### 0.2 Pre-registered parts and expectations

- **Part A (existence, the record-faithful content: one 10, N_S = N_F).** For N_F = 21..40, where asymptotic freedom is
  lost (b0 = (41 − 2N_F)/3 < 0):
  - solve the Yukawa fixed point (branches none, y only, both), then the gauge fixed point
    α_g* = −b0/(b1 + c_y r_y + c_ỹ r_ỹ);
  - **GAUGE FP EXISTS** for an N_F if α_g* > 0 on some branch.
  - Expectation (prototype): the denominator is negative for every N_F, giving **NO GAUGE FP**.
- **Part B (Litim–Sannino scalar multiplicity: a flavour-symmetric matrix of 10s, N_F(N_F+1)/2 copies).**
  - Compute b0(N_F) = 44/3 − 2N_F/3 − N_F(N_F + 1)/2 for N_F = 1..12, and ε := −(11/2)·b0/(44/3), the
    Litim–Sannino ε analogue (for LS, −b0/(11N_C/3) = 2ε/11).
  - **OUTSIDE CONTROL** if every N_F with b0 < 0 has ε > 0.117, Litim–Sannino's NNLO convergence radius.
  - Expectation: first non-AF N_F = 5 with ε ≈ 1.4, so **OUTSIDE CONTROL**.
- **Part C (conditional: the sign question, given a perturbative gauge fixed point α_g* supplied by a separate,
  gauge-singlet Litim–Sannino sector that does not couple to S or to the N_S flavours at one loop).**
  - For N_S ∈ {1..10, 15, 21, 30, 60} and the Yukawa branches (y only; both), solve β_u = β_v = 0 exactly (sympy),
    in units of α_g*. The quartic system is homogeneous in α_g once the Yukawa ratios are fixed.
  - For each real solution report:
    - boundedness;
    - the side (v < 0 rank-one, v > 0 spread);
    - the Yukawa and quartic stability exponents (in units of α_g*);
    - the composition of any relevant quartic eigenvector.
  - **Verdicts:**
    - **C-NONE** if no N_S has a real, bounded quartic fixed point;
    - otherwise **C-D5** if every real bounded fixed point has v* < 0, **C-ANTI** if every one has v* > 0, and
      **C-MIXED** otherwise.
    - Each is qualified **PREDICTED** if some such fixed point has no relevant quartic direction, else **NOT
      PREDICTED**.
  - Expectation: real bounded fixed points only for N_S ≤ 3, all with v* < 0, each with at least one relevant quartic
    direction: **C-D5, NOT PREDICTED**.

### 0.3 Controls (all must pass before a verdict counts)

- **K1, the SU(2) toy.** A top-like Yukawa (3 colour copies as flavour), a complex doublet, SU(2) gauged:
  - 16π²β_yt = y_t(9/2 y_t² − 9/4 g²);
  - 16π²β_λ = 24λ² + 12λy_t² − 6y_t⁴ − 9λg² + 9/8 g⁴;
  - b0 = 37/6 and b1 = 371/12;
  - the gauge two-loop Yukawa coefficient 3/2.
  - All to 10⁻¹⁰ relative.
- **K2, the SU(3) toy.** Colour gauged:
  - 16π²β_yt = y_t(9/2 y_t² − 8g²);
  - 16π²β_λ = 24λ² + 12λy_t² − 6y_t⁴;
  - b0 = 10 and b1 = 83 (cross-check: SM b₃₃ = −26 for six Dirac quarks);
  - the gauge Yukawa coefficient 2.
- **K3, the flavour multiplier.** The SU(2) toy with one colour copy and multiplier 3 equals three copies, for every β,
  to 10⁻¹².
- **K4, the SU(4) toy.**
  - The beta tensors close on the two Yukawa and two quartic structures (residual < 10⁻¹²).
  - b0 = (41 − 2N_F)/3, and b1(N_F = 22) = −256.5 (hand value).
  - The quartic gauge-scalar coefficient is −3·4·C₂(10) = −54.
- **K5.** The polynomial quartic coefficients extracted once reproduce a direct beta_L evaluation at a random point,
  to 10⁻¹⁰.
- **K6, the known no-fixed-point case.** For the SU(2) doublet with gauge only, β_λ = 24λ² − 9λg² + 9/8 g⁴ has no real
  zero in λ/g², since the discriminant 81 − 108 < 0. The engine must reproduce this.

### 0.4 Rules

1. **Freezing.** Nothing above the marker changes after freezing. `scripts/sps0_common.py` checks the prefix's sha256.
2. **Files:**
   - `scripts/sps0_common.py`, `sps0_mv.py` (the beta engine), `sps0_toys.py` (the toys), `sps0_run.py`;
   - logs `results/sps0_run_runN_output.txt`, with each run's JSON copied to `results/sps0_run_runN.json`.
3. **Runtime:** PHH's Codex CPython 3.12 with `scripts/_deps` (numpy 2.5.3, sympy 1.14.0), and
   PYTHONIOENCODING=utf-8.
4. **Crash protection** as PHH: a crash makes only that part INCONCLUSIVE.
5. **Not committed before the run.** Freezing rests on the prefix hash and file times. This is disclosed, as the
   partner-slope referee asked.

### 0.5 Limits, stated before running

- **Toy group and field.** SU(4) only; one 10, not the (10,1,3) with SU(2)_R and family indices. The record's D5 /
  product-orbit question involves the SU(2)_R and family structure. This toy tests only the colour half: rank one
  against spread in colour.
- **Part C's gauge fixed point is assumed,** and the singlet Litim–Sannino sector is not built. Portal couplings
  between it and S are set to zero, which is consistent at one loop because β_portal ∝ portal when no fermion couples
  to both.
- **Leading order** (2-1-1). The fixed points scale with α_g*, and higher loops are not computed.

(Results follow below; nothing above this line was edited after the run.)

## 1. Results (runs 1–2, 26 October 2026)

- **Logs:** `results/sps0_run_run1_output.txt`, `sps0_run_run2_output.txt`. **Records:** `sps0_run_run1.json`,
  `sps0_run_run2.json`.
- **Prefix check:** PASS in both (e4bf098c…).
- **Script hashes:** sps0_run.py 29f1508b… (run 1), 1ef343e7… (run 2); sps0_common.py 66865f8c… (both).

| part | run 1 | run 2 |
|---|---|---|
| K1–K3, K5, K6 | PASS | PASS |
| K4 | FAIL: the gauge-scalar check printed 2, not −54 (script bug, D1) | PASS (−54) |
| A | NO GAUGE FP (denominators −214 to −564, every N_F and branch) | identical |
| B | OUTSIDE CONTROL (first non-AF N_F = 5, ε = 1.375) | identical |
| C | C-D5, NOT PREDICTED (bounded FPs only for N_S = 1, 2, 3) | identical |

- **Verdicts (run 2, controls PASS):** A NO GAUGE FP; B OUTSIDE CONTROL; **C C-D5, NOT PREDICTED**.

**Part C in detail.** In units of α_g*: U = α_u/α_g, V = α_v/α_g. Exponents θ in units of α_g*; θ < 0 is relevant.

| N_S, branch | y² / g² | real bounded FPs (U, V) | quartic exponents | relevant quartic direction (U, V) |
|---|---|---|---|---|
| 1, y only | 3.75 | (0.476, −0.057) / (0.404, −0.054) | (−37.4, +4.0) / (−39.1, −4.0) | (−0.40, 0.92) / two |
| 1, both = 2, y only | 3.21 | (0.586, −0.257) / (0.360, −0.226) | (−38.0, +11.8) / (−42.3, −11.8) | (−0.36, 0.93) / two |
| 3, y only | 2.81 | (0.552, −0.355) / (0.405, −0.327) | (−39.3, +7.5) / (−41.8, −7.5) | (−0.34, 0.94) / two |
| 2 both, 3 both, N_S ≥ 4 | — | no real quartic FP | — | — |

- Every real bounded fixed point has V < 0: the rank-one (colour-D5) side.
- Each has at least one relevant quartic direction, and that direction points mostly along V (|V-component| ≈ 0.92–0.95).
- So the single-trace coupling is a free parameter along UV-complete trajectories. Its IR sign is trajectory-dependent:
  NOT PREDICTED.

**Yukawa exponents (from the run-2 log; added after REF3 item 2).**
- The y-only rows for N_S = 2 and 3 carry a relevant ỹ direction (θ = −16.1 and −14.1). There the fixed point needs
  ỹ = 0, a tuning.
- On the conjugation-symmetric "both" branch (y = ỹ, both irrelevant: θ = +16.1, +22.5), a real bounded fixed point
  exists only for N_S = 1. That row coincides with N_S = 2's y-only row.
- The N_S = 1 y-only row also has ỹ relevant (θ = −18.75).

### 1.1 Referee and dispositions (REF3 = `notes/framework_design_2026-10-26/working/referee_sps0.txt`)

*REF3's checks are `working/referee_sps0_checks/c1–c3`. It raised no MUST-FIX, five SHOULD-FIX and four MINOR items,
all accepted.*

- **What REF3 verified.**
  - The one-loop quartic betas, recomputed directly from S, agree to 10⁻¹².
  - The Yukawa beta is y[5/2 y² + N_S(y² + ỹ²)/2 − 45/4 g²], exactly.
  - The engine reproduces O(N), cubic anisotropy and scalar QED.
  - The 10's generators, normalisation, quartic invariants (complete) and orbit statements are right.
  - The flavour multiplier is applied to the right traces.
  - Part A: the denominator is ≤ −214 for every N_F up to 10⁵, falling like −(205/12)N_F.
  - Part C: every fixed point, exponent and eigenvector reproduces, and N_S ≥ 4 has no real fixed point.
  - The prefix hash recomputes, and D1 was a genuine check bug.
- **SHOULD-FIX.**
  1. **Part C's premise fails Part B's own criterion** (accepted, disclosed here).
     - For SU(4) with fundamentals plus the S-sector, the smallest available ε is 1/8 = 0.125 > 0.117.
     - Pure SU(4) with Dirac fundamentals gives at best 0.25, and Litim–Sannino's control is a large-N_C statement.
     - So the external gauge fixed point that Part C assumes is itself not inside a controlled SU(4) window. Part C is
       conditional on a premise this toy cannot supply.
  2. **The window effectively shrinks to N_S = 1** once ỹ is not tuned away (accepted: the Yukawa-exponent paragraph
     above).
  3. **The NOTE overclaims** (accepted: NOTE §9.6 revised).
  4. **The three-families caution** (accepted: NOTE §9.6 now gives the direct reason, item 2).
  5. **The "NOT PREDICTED" argument** (accepted; the verdict stands, the reason changes).
     - "Mostly along v" depends on how u and v are normalised.
     - The structural reason: at v = 0, β_v = 12 − N_S(a² + b²) in units of α_g², which is negative at every bounded
       fixed point. So once v turns positive in the infrared it never returns.
     - REF3 integrated flows from all six fixed points, 24 directions each: 12 end in the spread instability and 12 in
       the rank-one one. With ỹ running, the split is 10–11 against 13–14. The IR side is trajectory-dependent.
- **MINOR.**
  - (a) **Part B fails more strongly.** The explicit two-loop denominator is about −808 at N_F = 5 and falls like N_F².
    Tuning b0 small with spectator pairs leaves −230 to −555. So there is no gauge fixed point at all, not only none
    in control.
  - (b) **Unhashed engine files.** The logs do not hash sps0_mv.py (367910d4…) or sps0_toys.py (2aaac08e…), and do not
    print the sympy version. Their file times predate run 1. Disclosed here.
  - (c) **Control coverage.** The controls do not cover the u–v mixing, the g⁴ term on two invariants, or the
    Majorana-type Yukawa terms. REF3's c1 covers them, with no error.
  - (d) **"Exact (sympy)" is loose.** The coefficients come from least-squares fits rationalised by nsimplify; REF3
    finds them exact. The wording in §0.2 is frozen and left as is.

**Deviation D1 (run 2).** K4's last check computed β(g = 1, u = 1) − β(g = 1, u = 0), which keeps the u² term (+56).
Run 2 also subtracts β(g = 0, u = 1). The control as stated in §0.3 is unchanged. Only the check's implementation was
fixed, and parts A–C are byte-identical between the runs.
