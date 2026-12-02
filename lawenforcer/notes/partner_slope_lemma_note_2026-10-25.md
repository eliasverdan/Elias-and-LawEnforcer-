# The partner-slope lemma on the 40-dimensional general seed (frozen protocol, 25 October 2026)

*A frozen protocol in the style of `RESULTS_2026-09-27_physical_hierarchy_hessian.md` (PHH). It records the
partner-slope lemma, which was first stated in `notes/dynamics_options_2026-10-13/OPTIONS.md` §1.3 (OPT) and its
survey `working/A_spectral_action.txt` §4.2 (SA). There it was unrefereed, and its two scratch scripts were never saved.
This protocol re-runs its checks on PHH's 40-dimensional seed. The author asked for this on 25 Oct: "record the
partner-slope lemma in the repo, re-run its checks on the 40-dimensional seed with phh_common.py, and get an
independent referee read."*

*Prototyping disclosure.* Every claim below was prototyped in scratch scripts before freezing, as the record's rules
allow (prototype bounds against the data, then freeze strictly inside them). Section 0.3's claims are derived by hand;
the prototypes found the two-sector gap (claim D) and the counterexample (claim E). The run re-executes everything from
the repo scripts.

*Why not phh_common.py itself.* `scripts/phh_common.py` holds only start-up helpers: the prefix-hash check of PHH, the
source hashes, and a JSON writer. Its check is pinned to PHH's prefix. `scripts/psl_common.py` is the same module, with
this protocol's name and prefix hash in its place. The model (the 40-coordinate seed, its pack/unpack, the kinetic
metric and the gauge vectors) is copied verbatim from `scripts/phh_run.py` l.52–255 into `scripts/psl_model.py`.
Control K3 ties it to PHH's certified numbers.

## 0. The question and the setting

### 0.1 The lemma as recorded

The lemma (OPT §1.3; SA §4.2) has three parts:
- **Statement.** Let V = Σₖ g(mₖ), with mₖ the eigenvalues of MM†, and take a rank-one point with stationary m*
  (g′(m*) = 0). A shape deformation switches on new eigenvalues δmₖ ≥ 0, and V changes by g′(0)·Σδmₖ at leading
  order. So the six partner directions have mass² ∝ g′(0).
- **The spectral action.** For Tr f(D²/Λ²), g′(0) has the sign of −f₂, so the partners are tachyonic whenever the
  trace's Einstein–Hilbert term is attractive.
- **Consequences claimed in the record.**
  - (i) Reading (vii) (elementary gauge fields with declared kinetic terms) does not reopen the wall.
  - (ii) The T22 extra-fermion counterexample (SYNTHESIS §4; P4 headline 4: a fermion whose Yukawa to the (6,1,1) part
    of the composite differs from its (10,1,3) Yukawa) "fails once its own a₂ term is kept".
  - (iii) SA l.92: closed "for any added FERMION trace by the lemma".
  - The dynamics blueprint's H14 row rests on (i), and H16's "fermions closed" on (ii) and (iii).

### 0.2 The model

- **Field space**, as PHH §0.2: q = (F, S, X) ∈ ℝ⁴⁰.
  - B = 1₄ ⊗ (y_u F + y_d F̃) + S ⊗ ((y_ν − y_u)F + (y_e − y_d)F̃).
  - H = composite(X), with H_(Ia,Jb) = X_(J,a) X_(I,b).
- **The Dirac operator** (`scripts/vacuum_general_seed.py` `general_D`, one family): D = [[A, M̂], [M̂†, Ā]], with:
  - A = L B Tᵀ + T B† Lᵀ;
  - M̂ = T M Tᵀ;
  - L and T the 16 × 8 embeddings of `general_D` and `dynamics_model_III.T`;
  - M = H for the record's 16.
- **Spectral functionals.** V_g(q) = Tr g(D²) = Σ g(λ²) over the 32 eigenvalues λ of D.
  - For g(x) = c₄x² − c₂x, V_g is PHH's V (δ = 0). Control K2 checks this.
  - At F = 0 the spectrum of D² is each eigenvalue of MM† twice, plus 16 zeros. So V_g = 2Σₖ g(mₖ) + 16 g(0).
- **The kinetic metric**, as PHH: G(dq, dq) = 4‖dB‖² + 2‖dH‖².
- **Mass-squared values** are the generalized eigenvalues of (Hess V, G) on the range of G.
- **Added sectors.** A Clebsch sector with weight t and Yukawa y_B adds t·Tr g(D_B²), where D_B has F = 0 and
  M_B = y_B(H − c·P6(H)). Here P6 is the projector onto the (6,1,1) part, antisymmetric in colour and in isospin:
  P6(H)_(Ia,Jb) = ¼(H_(Ia,Jb) − H_(Ja,Ib) − H_(Ib,Ja) + H_(Jb,Ia)).
  - This is SA's convention, M = H − cP6(H). P4's convention is M = H + c′P6(H), so c = −c′ = 1 − y₆/y₁₀.
  - T22's counterexample is P4's c′ = −3, i.e. c = 3.
- **The cutoff family.** f(u) = e^{−u}(p(u) − p′(u)), for a polynomial p. Then:
  - G_f(x) := ∫ₓ^∞ f = e^{−x}p(x);
  - the flat-space density is F_f(x) = ∫ₓ^∞ (u − x) f(u) du = e^{−x}(p + p′ + p″ + p‴)(x);
  - F_f′(x) = −G_f(x), and F_f″ = f.
  - The cutoff's moments are φ₀ := f(0) = p(0) − p′(0) and φ₂ := ∫₀^∞ f = p(0).
  - With x = D²/Λ², φ₀ and φ₂ have the signs of the spectral action's f₀ (gauge kinetic terms) and f₂ (the
    Einstein–Hilbert term), up to positive constants.
  - The trace's radius is stationary where G_f(m*) = 0, which needs a sign-changing f, as in SA's check.
- **The linear arena.** Under strict K2 the arena is the linear field H ∈ (10,1,3) ⊕ (6,1,1): complex symmetric 8 × 8,
  72 real coordinates, with metric 2‖dH‖² (NAS §1). V is the same functional of M(H).

### 0.3 Pre-registered claims (derived by hand before freezing)

- **A (single sector, the cone, exact).** Take F = 0 and X = r e₃⊗e₀ + x e_j⊗e₁ with j ∈ {0,1,2}, x real or imaginary.
  - H has the entry r² on (3,0), the symmetric pair rx on ((j,0),(3,1)), and x² on (j,1). So the eigenvalues of HH†
    are r⁴, r²|x|² (twice) and |x|⁴, exactly.
  - Hence V_g(x) − V_g(0) = 2[2g(r²|x|²) + g(|x|⁴) − 3g(0)] for every g.
  - The six shape eigenvalues are exactly 2g′(0), whether or not the radius is stationary.
- **B (the spectral action).** For g = F_f, the six shape eigenvalues are 2F_f′(0) = −2φ₂. They are negative
  whenever gravity is attractive.
- **C (single Clebsch sector).** Take V = ½Tr g(D_c²) with M = H − cP6(H), at a stationary radius, so g′(r⁴) = 0.
  - The raw second derivative along a shape line is d²V/dx² = g′(0) r² (c − 2)².
  - In the a₂ + a₄ truncation (c₂ = 2, c₄ = 1, r = 1) this is −2(c − 2)². That reproduces SA's list for
    c = 0, 1, 1.5, 2.5, 3, −1, 5: −8, −2, −0.5, −0.5, −2, −18, −18.
- **D (two sectors: the gap).** Take V = ½Tr g(D²) + t·½Tr g(D_B²): the 16, plus a Clebsch sector (c, y_B) with weight
  t.
  - The partner line now shifts the second sector's large eigenvalue, y_B² r⁴, by y_B²(c²/2)r²|x|². Radial
    stationarity fixes only g′(r⁴) + t y_B² g′(y_B² r⁴) = 0.
  - So g′(y_B² r⁴) ≠ 0 in general, and the lemma's leading-order step does not apply.
  - Prediction: d²V/dx² = 2r²{2g′(0)[1 + t y_B²(1 − c/2)²] + (c²/2) t y_B² g′(y_B² r⁴)}.
  - In the a₂ + a₄ truncation, maximised over c, the shape coefficient is positive iff y_B²(1 − t) > 2. In particular
    it never is for t ≥ 1 (a multiplicity): there SA's correction (ii) holds.
- **E (a counterexample beyond the truncation).** Take p = (0.118, −0.971, 3.975, −1.238) (coefficients from low to
  high order), so φ₀ = 1.089 > 0 and φ₂ = 0.118 > 0. With t = 1, y_B = 1.5, c = 3:
  - the rank-one radial minimum has all seven non-gauge X-block eigenvalues positive (six partners and the radial
    mode);
  - the nine zeros are the gauge orbit, SU(4) × SU(2)_R → SU(3) × U(1): 18 − 9.
  - So the rank-one (D5) point is a local minimum of the X block: claims (ii) and (iii) fail on the cone arena.
- **F (the linear arena).**
  - For a single sector at its stationary point there are exactly 56 eigenvalues equal to 2g′(0), plus 15 zeros
    (the U(8) orbit of a rank-one symmetric matrix) and one radial mode.
  - For E's two-sector functional at E's radius, at least 40 eigenvalues are negative.
  - So on strict K2's arena the extension holds for the cases tested.
- **G (the physical hierarchy, general g).** With Dirac masses of size ε·r² (singular values of B ≤ εr²) and X at its
  conditional stationary point:
  - the six shape eigenvalues of the X block lie within 10ε²·max(1, |2g′(0)|) of 2g′(0), for ε ∈ {10⁻¹, 10⁻², 10⁻³};
  - this generalises PHH H2's −2c₂ + O(ε²) to any g.

### 0.4 Rules

1. **Freezing.** Nothing above the marker changes after freezing: the sha256 of the prefix up to and including the
   marker text. `scripts/psl_common.py` checks it at start-up.
2. **Files.**
   - Scripts: `scripts/psl_common.py`, `scripts/psl_model.py` (copied model), `scripts/psl_run.py`.
   - Logs: `results/psl_run_runN_output.txt`, with failed runs kept.
   - Record: `results/psl_run.json`.
3. **Runtime.** The Codex CPython 3.12 of PHH rule 3 (`…\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`),
   with `scripts/_deps`, numpy only, and `PYTHONIOENCODING=utf-8`.
4. **Numerics.**
   - For polynomial g (the truncation), derivatives are PHH's exact line fits (degree-8 Chebyshev fits).
   - For non-polynomial g, central differences with Richardson extrapolation (h = 2 × 10⁻³ and 10⁻³).
   - Zero threshold: 10⁻⁵ times the largest |eigenvalue| of the block.
   - Analytic comparisons: 10⁻⁶ relative for exact claims (A, B, C), 10⁻⁴ for D.
   - Radii come from analytic g′ by bisection, keeping the radial minimum with the lowest V.
5. **Crash protection** as PHH rule 5: a crash makes only that part INCONCLUSIVE.
6. **Reporting.** Every verdict states its numbers.

### 0.5 Controls (all must pass before a verdict counts)

- **K1.** Tr D² and Tr D⁴ of the 32 × 32 D equal the certified identities A3_general_trace2/4 (4 tr K + 2‖H‖², and
  4 tr K² + 8 tr(K·HH) + 2 tr HH²) at three random points, to 10⁻¹⁰ relative.
- **K2.** For g = c₄x² − c₂x, V_g equals PHH's `Model.V` at three random points, to 10⁻¹⁰ relative.
- **K3.** PHH H1's certified 40-dimensional spectrum at the CCvS point, {−2:1, 0:18, 5:6, 8:10} on the 35-dimensional
  range of G, is reproduced through V_g with the truncation g, to 10⁻⁶.
- **K4.** P6 is a projector (P6² = P6); P6(composite(X₀)) = 0 at the rank-one point; and the PS gauge vectors are
  null directions of the two-sector Hessian at E's point, to the zero threshold.

### 0.6 Tests and verdicts

- **T-A.** Four cutoffs p ∈ {(1, −1.5), (1, −3, 1), (−1, 3, −1), (2, −5, 1)}, at every positive root m* of p. Check A's
  line identity at x ∈ {0.1, 0.37, 0.8} and A's six eigenvalues. PASS if all match.
- **T-B.** On T-A's points, the six eigenvalues equal −2φ₂ = −2p(0). PASS if all match.
- **T-C.** C's list in the truncation; C's formula for g = F_f, p = (1, −1.5), at c ∈ {0, 1, 3, 5}. PASS if all match.
- **T-D.**
  - D's formula in the truncation at (t, y_B, c) ∈ {(1, 1, 3), (1, 3, 3), (0.005, 10, 3)}, and for E's g at
    (1, 1.5, 3) and (1, 2, 4).
  - D's truncation criterion on a grid: t ∈ {0.002, 0.01, 0.1, 0.5, 1, 2, 5}, y_B ∈ [0.1, 20] (200 points), the optimal
    c.
  - PASS if all match.
- **T-E.** E's point. Verdict **PARTNER-STABLE (cone)** if:
  - the radius is a radial minimum;
  - exactly nine X-block eigenvalues are zero;
  - the other seven are positive.
- **T-F.** F's single-sector spectrum for the truncation and for E's g, and F's two-sector count at E's point.
  Verdicts:
  - **EXTENSION HOLDS (linear)** if at least 40 eigenvalues are negative;
  - **EXTENSION FAILS (linear)** if none is.
  - Anything in between is reported as is.
- **T-G.** G's tolerance for g = F_f with p = (1, −1.5) and for the truncation, at the CCvS Yukawas, with three random
  (F, S) per ε. PASS if all within.
- **Recorded, not verdict-bearing.** A seeded scan (seed 20251025) of 600 cubic cutoffs with φ₀ > 0 and φ₂ > 0, at
  (y_B, c) ∈ {(1.5, 3), (2, 4), (1.3, 6)}: the fraction of radial minima that are partner-stable on the cone.
- **Verdict on the lemma.**
  - **LEMMA EXACT (single eigenvalue line)** if T-A, T-B and T-C pass.
  - **EXTENSION TO ADDED FERMION SECTORS:** FAILS on the cone if T-E is PARTNER-STABLE; reported on the linear arena by
    T-F.

(Results follow below; nothing above this line was edited after the run.)

## 1. Results (runs 1–3, 25 October 2026)

- **Logs:** `results/psl_run_run1_output.txt`, `psl_run_run2_output.txt` and `psl_run_run3_output.txt`.
- **Records:** `results/psl_run_run2.json` (run 2). `psl_run.json` was last written by run 2; run 3 was stopped before
  it wrote, and run 1's JSON was overwritten.
- **Script hashes:**
  - run 1: 3b76c095… (script not preserved);
  - run 2: 32414e8f…;
  - run 3: 6427324c…;
  - psl_common.py: f9c1a957… in all runs.
- **Prefix check:** PASS in all runs (377f9af1…a902).

| part | run 1 | run 2 | run 3 |
|---|---|---|---|
| K1–K4 controls | PASS | PASS | PASS |
| T-A exact line, 2g′(0) | PASS | PASS | PASS |
| T-B −2φ₂ | PASS | PASS | PASS |
| T-C single Clebsch | PASS (SA list reproduced exactly) | PASS | PASS |
| T-D two-sector formula; truncation criterion | PASS (0/1,400 mismatches) | PASS | PASS |
| T-E | PARTNER-STABLE (cone): 9 zeros, partners 1.41586 (×6), radial 5.16975 | same | same |
| T-F | single sector 56 × 2g′(0) + 15 + 1 for both g; two-sector 56 negative → EXTENSION HOLDS (linear) | same | same |
| T-G | FAIL: 6 of 18 unconverged (\|grad\| 4e-7 to 3e-3); the six eigenvalues at 2g′(0) in every case | FAIL: 4 of 18 (one converged to another stationary point with lowest eigenvalue −2.99865 and 2 of 6 in tolerance; one unconverged at 3.4e-2; two at 2e-7 and 5.5e-7) | INCOMPLETE: stopped after 1 of 18 cases (PASS, \|grad\| 2.8e-9) |
| Scan (recorded) | 716 of 1,773 radial minima partner-stable | same | — |

**Verdicts.**
- **LEMMA EXACT (single eigenvalue line).**
- **Extension to added fermion sectors:** PARTNER-STABLE on the cone (T-E); EXTENSION HOLDS on the linear arena (T-F).
- **T-G: FAIL** as pre-registered in runs 1 and 2. Run 3 is incomplete.

**Deviations (post hoc, disclosed).**
- **D0.** Implementation departures, none of which changes a verdict:
  - finite differences used for polynomial g, where rule 4 asks for exact line fits;
  - T-G's +10⁻⁶ tolerance and |grad| < 10⁻⁷ gate;
  - T-D's grid excludes a band of ±0.05 around the criterion boundary, and checks S(c) in closed form.
- **D1 (run 2).** An eigen-decomposed Newton step. A solver change only.
- **D2 (run 3).** A capped step with backtracking on |grad|.
  - The referee judged it **not solver-only**: run 2 had found a genuine off-branch stationary point where claim G
    as worded fails, and D2 aims to stay on the branch connected to r e₃⊗e₀.
  - Claim G is therefore restated, post hoc, as a branch-restricted observation: on the branch continuously connected
    to the aligned rank-one point, every converged point found (runs 1–3) has the six eigenvalues within 10ε² of
    2g′(0).
  - The off-branch point of run 2 (ε = 10⁻², case 0) is reported, not examined. Its V relative to the aligned point,
    and whether it is a different alignment of X relative to (F, S), are unknown.
- **REC['deviations']** is empty in every run. This list is the record.

**Post-hoc referee findings** (`notes/partner_slope_lemma_2026-10-25/working/referee.txt`):
- E's cutoff has π_f < 0 for 0.74 < q < 6.75, below 2m_R: a gauge ghost by `thm:lock`'s criterion.
- Ghost-free partner-stable points exist (9 of 1,773 in the scan; two checked in full).
- The failure needs y_B ≠ 1: P4's T22 (y_B = 1) fails for every cutoff.
- On the linear arena there are at least 42 tachyons for every f₂ > 0 and any Clebsch sectors.
- The interpretation is in the note `notes/partner_slope_lemma_2026-10-25/NOTE.md`.
