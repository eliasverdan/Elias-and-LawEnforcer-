# Test LD: Test M with a covariant Majorana carrier — frozen protocol (27 September 2026)

*Written at the author's request ("freeze both and run them, then commit"), after the Majorana-mechanism brainstorm
(`notes/majorana_mechanisms_2026-09-27/SYNTHESIS.md`, "Gate 0") and the KK repair search
(`notes/kk_repair_2026-09-27/SYNTHESIS.md`). Frozen before any computation of its decisive quantity. Everything above
the marker line at the end is frozen. Results are appended below it; deviations are recorded there, and the verdict
under the frozen rules is reported first.*

## 0. Purpose, rules and inputs

### 0.1 The question

- **Test M** (`RESULTS_2026-09-25_mpp_parity_top_mass.md`, ALIVE, PASS-SHARP) predicts M_t = 173.53 GeV. Its
  ingredients:
  - multiple-point criticality at k_tr = M̄_Pl;
  - Pati–Salam content LRT;
  - n = y_ν²/y_t² fitted to M_h.
- **Its engine uses a reduced field set.** `pt_engine.py` carries the Majorana coupling as −f s N N/2, with s one real
  field (⟨s⟩ = w, M_N = f w).
  - A renormalisable, PS-covariant carrier is the (10,1,3) Δ_R, with Yukawa −½ f_Δ Δ_R F^c F^c. It gives every
    component of F^c = (4̄,1,2) the same wave-function term, u^c = t_R included (Schur's lemma).
  - The engine has no such term in β_yt (checked 27 Sep).
  - In the KK + finite hybrid the carrier must be the (10,1,3). The (4,1,2) X_R has no renormalisable Majorana
    coupling and is neither in End(H_F) nor a KK mode (Majorana synthesis, finding 1).
- **Q.** Does Test M's top-mass prediction survive when the Majorana carrier is the covariant Δ_R (and, in variant P,
  its parity partner Δ_L)?
- **Blindness.** The coefficients below come from a derivation stage: two independent derivations and a reconciler,
  in `notes/ld_fvs_derivations_2026-09-27/` (`LD_A_*`, `LD_B_*`, `LD_reconcile.txt`,
  `LD_reconcile_check.py` 33/33 PASS). By their records, no Test-M refit with the new terms was run and no M_t with
  the legs was computed. The decisive number is unknown at freezing.
- **Pre-freeze review.** An independent referee reviewed this protocol and its script before freezing
  (`notes/ld_fvs_derivations_2026-09-27/LD_referee_prefreeze.txt`), without running any fit with the legs. Its two
  blockers and eight further items were applied:
  - the fit rule with every failure caught;
  - a "no fit" FAIL that cannot rest on solver failure;
  - a consistent root preferred over an inconsistent one;
  - validation from the rule's own state;
  - K-LD7 on the wrapper's output;
  - identity checks of the restored objects;
  - the frozen-hash requirement;
  - the W13 record at m_R;
  - K-LD5 in the M_N ≤ μ_m case;
  - an explicit cap.

### 0.2 Rules

1. **Freezing.** Nothing above the marker changes after freezing. The sha256 of the prefix up to and including the
   marker line is checked by the script at start-up.
2. **Files.** Script `scripts/ld_run.py`; logs `results/ld_run_runN_output.txt`, one per run, failed runs kept;
   record `results/ld_run.json`, with a per-run copy `results/ld_run_runN.json`.
3. **Imported code, unchanged and hash-checked:**
   - `scripts/pt_engine.py` sha256 `726a5fa397143a33dd67e8701df8e6a50235774a1324f6a061db5ca9b9e37777`;
   - `scripts/pl_common.py` `d3e794ce46bf3b920f6d3d2dbb8b891ccca57f5fdb1ef1b2c3b527a592e27c3e`;
   - `scripts/jl_common.py` `125ebbf0065c57283b935c1b1613e6a5cdab6dbb6f788fd99631cb7404654a69`;
   - `scripts/mp_common.py` `9b357228fe8521b7fd066431e2d898de19f60b84f6a6e32d402fcdead0acc5f0`;
   - `notes/ld_fvs_derivations_2026-09-27/LD_reconcile_check.py`
     `8582ceea38cb89cbffa9f5cd3fe9c8e6018cee3e2943c7129d3b1547288aea38`, run as a subprocess (control K-LD3).
   None of their `startup()` functions is called. pl_common's own rebinding `E.upper_start = pl_upper_start` stays in
   force, as in Test M.
4. **Run-time rebindings (disclosed).** They are installed and removed by one context manager `ld_mode`, which
   restores every original object on exit (identity-checked):
   - `E.CONTENTS['composite']` is replaced by the LD entry of §1.1. The name 'composite' is kept, because
     `default_cfg` and the v7 branch key on it.
   - `E.ps_rhs` is replaced by the wrapper of §1.2.
   - `E.heavy_spectrum` is replaced by a call of the original with content name 'general' (§1.4).
   - `E.diagnostics` is replaced by a wrapper, only in variant P (§1.3) and in W13 (§3).
   - `E.upper_start` is replaced by an LD copy of `pl_upper_start` that appends the class state, only in W13.
   - `mp_common.CONTENTS` gains the entries LD, LD0 and LD15 (the scalar lists of §1.1).
   - Test M's fit rule is re-implemented with an explicit continuation state (§1.6), as in the (k_tr, n) map
     (`pbm_common._fallback_fit`), so that every failure is caught and validation starts from the rule's own solution.
     `mp_common.fit` itself is used only in control K-LD1.
5. **Variants.** A variant that is not in §3 may be reported, but it cannot change a verdict.
6. **Reporting.** Every verdict states the numbers it rests on.

### 0.3 Inputs

As Test M §0.3:
- the Standard-Model inputs;
- M̄_Pl = 2.435 × 10¹⁸ GeV;
- the neutrino target m₃ = 0.050 eV, varied to 0.058 eV in W8.

## 1. Model LD

### 1.1 Content and carrier

- **Scalars in the PS phase**, in the engine's complex-multiplet bookkeeping:

  ```
  LD = [('1','2','2',1), ('10','1','3',1), ('10','3','1',1), ('1','1','3',0.5), ('1','3','1',0.5)]
  ```

  - These are the bidoublet Φ, Δ_R (the carrier, with the declared ν_R-line vacuum), Δ_L (its parity partner, no
    vacuum value) and Test M's real triplets T_R and T_L.
  - So the content is Test M's LRT with X_R and X_L replaced by Δ_R and Δ_L.
  - LD0 is the first three entries; LD15 is LD plus ('15','1','1',0.5).
- **Carrier data** in the swapped entry:
  - s_rep = (10,1,3), cW = 1/√2;
  - c4s = 9/2, cRs = 2;
  - gauge boxes a44 = 45/2, a4R = 18, aRR = 9, and hRR = 3;
  - b, bab = `E.ps_gauge_coeffs(E.FERMIONS_PS, scalars)`.

  These are `CONTENTS['general']`'s values, re-derived from explicit generators in the derivation stage.
- **Units.** Every coefficient below is in engine units.
  - The engine's f is defined by M_N = f w, with s = √2 Re δ⁰ canonical, ⟨s⟩ = w and δ⁰ the ν^cν^c component of
    Δ_R. So f = f_Δ/√2 exactly, with f_Δ in the orthonormal-Clebsch normalisation −½ f_Δ Δ_B (C_B)_ij ψ_iψ_j.
  - F ≡ f².
  - The brainstorm's Y2 = (30/8) f_Δ² and c_Y = 4.25 are in f_Δ units. In engine units they are 15/2 F and 17/2.

### 1.2 The covariant legs (the ps_rhs wrapper)

- **Construction.** out = original ps_rhs(t, y, P). Then, only if P['has_s'] and P['has_N'] (the engine's own f
  gating), with K1 = 1/16π²:
  - **Variant R** (Δ_R couples; Δ_L is Yukawa-free, and f_L = 0 is RG-stable):
    - out[3] += K1 y_t (15/4) F;
    - out[4] += K1 y_ν (13/4) F;
    - out[5] += K1 f (9/2) F.
  - **Variant P** (Δ_L couples to F F with f_L = f, one coupling):
    - out[3] += K1 y_t (15/2) F;
    - out[4] += K1 y_ν 7 F;
    - out[5] += K1 f (9/2) F.
- **The resulting one-loop Yukawa system** (16π² ×):
  - R: β_yt = y_t[9/2 y_t² + y_ν² + 15/4 F − g_q], β_yν = y_ν[3y_t² + 5/2 y_ν² + 15/4 F − g_q],
    β_f = f[17/2 F + 2y_ν² − G_R];
  - P: the same, with a further 15/4 F added to β_yt and to β_yν.
- **Unchanged.** The gauge rows and every quartic row are untouched, including ls·4F, lhs·2F, −4F² and −4F y_ν². The
  derivation stage showed that these involve only Y^s, which is the engine's.
- **A continuation factor ε** multiplies the increments. ε = 1 in every decisive result. ε < 1 appears only on the
  guess path (§1.6) and in the record S1 (ε = 0).

### 1.3 The Weinberg operator in variant P

- **Why.** In P, the lepton doublet L carries Y2(L) = 15/2 F from Δ_L, which is light down to m_R. So on the PS
  segment [m_R, M_N] the operator's anomalous dimension gains +(15/2) K1 F.
- **The correction.** The diagnostics wrapper multiplies m_ν3^min, η_W and η_W's PS part by exp(−I_extra), with
  I_extra = ∫_{t_m}^{t_N} K1 (15/2) f(t)² dt.
  - It applies only if t_N > t_m, with the engine's quad settings (limit 200, epsabs 10⁻¹³, epsrel 10⁻¹¹).
  - In R, and under W4 (where N is already removed on that segment), I_extra = 0.
- The Q solve's m_ν = 0.050 eV condition sees the correction, because `pl_common._finish` reads m_ν from
  `E.diagnostics`.

### 1.4 Heavy spectrum and settings

- **heavy_spectrum** is rebound to the original with content name 'general'. This gives:
  - w = √2 m_R/g_R, M_WR = m_R;
  - M_X = g₄ w/√2, M_Z′ = w √(g_R² + 3/2 g₄²);
  - M_s = √(2λ_s) w, M_N = f w.

  These are records only. `diagnostics` and `down_run` read cW from the swapped entry.
- **Settings kept at Test M's values:** v7 = False, yuk2_f = False, scalar_loops = 'reduced', and the quartics frozen
  on the up-run.
- **Consistency (a)–(d)** is Test M's §1.1, unchanged. So (a) is in engine units, f ∈ (0, √(4π)) at k_tr and at m_R.
  f_Δ = √2 f is recorded at both scales; f_Δ ≥ √(4π) is flagged in the records but is not a consistency condition.

### 1.5 Declared truncations

1. **Reduced scalar set.**
   - The other 59 real components of Δ_R (9 of which are eaten at m_R), all of Δ_L and the triplets enter the gauge
     running only.
   - Their portals are not tracked: the Δ_R–Δ_L gauge box (generated from zero) and the s–Δ portals generated by the
     f⁴ box.
2. **Schur truncation of the 30 Δ_R (and 30 Δ_L) couplings.**
   - The primary keeps every entry equal to f.
   - The reduced Dirac sector (h_u only) makes the entries drift apart. The rates at the covariant point are:
     - 16π² d ln[Y2(u^c)/Y2(ν^c)]/dt = (34/15)(y_t² − y_ν²);
     - for Δ_L, the rate of Q relative to L is (6/5)(y_t² − y_ν²).
   - W13 lifts the truncation.
3. **The covariant two-loop f trace** in the gauge betas is off in the primary. W12 turns it on.
4. **W4 gating.** The engine sets f = 0 once s or N is removed. That removes every Δ leg as well.
5. **Variant P: no type II.** The quartic tr(Δ_L Φ Δ_R† Φ†) vanishes at k_tr, and its regeneration is not tracked.
   f_L = f is one coupling. The h_u-only split 16π² d ln(f_L/f_R)/dt = −y_ν² is a truncation artefact (it vanishes
   with the full bidoublet), and W13-P tracks f_L separately.

### 1.6 Unknowns, conditions and the fit

- **Unknowns and conditions.** As Test M (`pl_common.solve_Q`): the six unknowns u = (ln m_R, ln(Λ/m_R), α_U⁻¹, and
  y_t, y_ν, f at Λ), the six conditions, and the M_t self-consistency.
- **The fit.** Test M's rule (`mp_common.fit`), re-implemented with an explicit continuation state:
  - the bracket [1.30, 1.65], widened by 0.15 on each side up to six times;
  - otherwise the grid 0.25, 0.5, …, 4.0;
  - brentq with xtol 10⁻⁶;
  - n* ∈ [0.25, 4.0].
  - Every exception (a failed Q solve inside the rule, or in its brentq) is caught and treated as "the rule found no
    root".
- **Guess path** (it cannot change a solution; it only supplies starting points).
  1. Start from the composite n = 1.5 point of the frozen Q run (`results/pl_Q_run.json`, via
     `mp_common.sibling_guess`), with f(Λ) multiplied by √2.
  2. Take the gauge part from `E.gauge_fit(1.5, E.default_cfg())` inside ld_mode at ε = 0.
  3. Central fits: solve Q at n = 1.5 for ε = 0, 0.25, 0.5, 0.75 and 1, each solution seeding the next. The largest ε
     reached is recorded. If ε = 1 is not reached, the fit is attempted from the last solution anyway.
  4. Variants start from their variant's central solution. If that fit fails, the ε path from it supplies a second
     start.
- **Validation** (the 27 Sep (k_tr, n) map's lesson: Test M's rule can converge to the pole of the tree Schur
  complement).
  - A root counts as genuine only if |M_h(n*) − 125.20| < 10⁻³ GeV and |M_h(n* ± 10⁻⁴) − 125.20| < 0.1 GeV. Both are
    evaluated from the rule's own continuation state. The continuity test is stricter than the map's.
  - If the rule's root is not genuine, or is genuine but not CONSISTENT, or the rule finds no root, a grid scan runs:
    - n = 0.25 … 4.0 in steps of 0.05 (76 points), outward from 1.5 in both directions, with continuation;
    - a direction stops after 3 consecutive failed solves;
    - a genuine bracket has a sign change of M_h − 125.20 with the same sign of λ_s at the removal scale;
    - each bracket is followed by brentq (xtol 10⁻⁷) and the same validation.
  - Among all genuine roots (the rule's included), a consistent one is preferred, and then the one nearest 1.5.
- **"f pole below k_tr"** holds iff either:
  - f(k_tr) ≥ √(4π) at a solved point; or
  - no fit exists, and the Λ → k_tr up-run, re-run alone with the full legs (ε = 1) from the last iterate of the ε
    path, has f (or, in W13, any class coupling) exceed √(4π) below k_tr.
- **The prediction.** M_t^pole(n*), for each variant X ∈ {R, P}.

## 2. Controls (all must pass before a verdict counts)

- **K-LD0. Hashes.** This protocol's frozen prefix (the script's EXPECTED_SHA must be set and equal) and the five
  files of §0.2 rule 3. The script aborts outside the Codex CPython 3.12 runtime.
- **K-LD1. Test M reproduction.** Content LRT, ld_mode not installed, Test M's fit rule gives n* = 1.55834 ± 10⁻⁴
  and M_t = 173.528 ± 0.01 GeV.
- **K-LD1b. Transparency.** At K-LD1's n*, a fresh solve_Q from the same start, once without ld_mode and once with
  ld_mode in pass-through, gives the same M_t to 10⁻⁸ GeV.
  - Pass-through means LRT content, the composite carrier data, ε = 0, the P correction off, and the original
    heavy_spectrum.
  - Leaving ld_mode restores E.ps_rhs, E.heavy_spectrum, E.diagnostics, E.upper_start, E.CONTENTS['composite'],
    mp_common.CONTENTS and the mode state. All are checked by identity (`is`) against the objects recorded at import.
- **K-LD2. The rhs.**
  - With ε = 0 the wrapper equals the original ps_rhs exactly (difference 0.0), on 200 random states × 4 (has_s,
    has_N) gatings.
  - The increments 16π²(dy_t, dy_ν, df)/(y_t F, y_ν F, f F) are (3.75, 3.25, 4.5) in R and (7.5, 7.0, 4.5) in P, to
    10⁻¹⁰.
  - The gauge and quartic rows are unchanged, exactly.
- **K-LD3. The tensor derivation.** `LD_reconcile_check.py` (hash-pinned) runs as a subprocess and prints "SUMMARY:
  33/33 checks PASS". It covers:
  - Y2(u^c) = Y2(ν^c) = 15/2 F;
  - the singlet decomposition 4F and the covariant 17/2 F;
  - the β_yt and β_yν increments;
  - the two-loop traces;
  - the vector spectrum (cW = 1/√2);
  - M_N = f w;
  - the class-resolved formula against explicit LWX tensors;
  - the drift rates;
  - the b coefficients.
- **K-LD4. Content.**
  - b(LD) = (−14/3, 4, 4) and b(LD0) = (−14/3, 11/3, 11/3), to 10⁻¹².
  - bab(LD) is left–right symmetric, exactly.
  - Inside ld_mode, and inside a content swap within it, the carrier data equal `E.CONTENTS['general']`'s.
  - `jl_common.swap_content` alone keeps cW = 1/2 (the defect the swap repairs).
- **K-LD5. At each central point.**
  - M_WR/m_R = 1 and M_N/(f(m_R) w) = 1, to 10⁻¹², with w = √2 m_R/g_R(m_R).
  - In P the diagnostics wrapper is installed. If M_N > μ_m, I_extra > 0 and it agrees with an independent 2000-point
    trapezoid to 10⁻⁶ relative. If M_N ≤ μ_m, I_extra = 0 is recorded as a flag, not a failure.
  - In R the diagnostics are the engine's own (identity check), so I_extra = 0.
- **K-LD6. MPP identity and parity.**
  - At k_tr, 6y_t⁴ + 2y_ν⁴ = (3/8)[2g_L⁴ + 2g_R⁴ + (g_L² + g_R²)²] to 10⁻⁸ relative.
  - |g_L − g_R| < 10⁻¹² at k_tr and at the matching scale, in the primary R and P (not applied in W12-R).
- **K-LD7. W13, on the wrapper's own output.**
  - At a covariant state the rows 0–8 equal the primary rhs to 10⁻¹⁴ relative.
  - With y_t = y_ν = 0 every class log-derivative is equal (up to G_L − G_R for the Δ_L classes), to 10⁻¹⁴.
  - At 6 random non-covariant class states (R and P), every class row and the y_t and y_ν rows equal the explicit LWX
    betas of the reconciler's tensors (imported from the pinned `LD_reconcile_check.py`), to 10⁻¹¹.
  - The drift rates at a covariant state are:
    - (34/15)(y_t² − y_ν²) for u^c against ν^c;
    - (46y_t² − 56y_ν²)/15 and (12y_t² − 22y_ν²)/15 for u^c and ν^c against 15/2 F;
    - (6/5)(y_t² − y_ν²) for Q against L.

    All to 10⁻¹² relative.

## 3. Variation set (defines Δ_th, per variant X ∈ {R, P})

Each variant re-fits n* to M_h = 125.20 GeV.

| variant | change |
|---|---|
| W1a, W1b | k_tr = M̄_Pl/10 and 10 M̄_Pl |
| W2 | PS gauge running at one loop |
| W3a, W3b | matching at m_R/3 and 3 m_R |
| W4 | s and N removed at their computed masses (with the gating of §1.5 item 4) |
| W5 | SM running at three loops |
| W6a, W6b | α_s = 0.1171 and 0.1189 |
| W7a, W7b | the ± Buttazzo theory terms, as Test M |
| W8 | m₃ = 0.058 eV |
| W10 | content LD0 (no triplets) |
| W11 | content LD15 (LD plus the (15,1,1)) |
| W12 | the covariant two-loop f trace on |
| W13 | class-resolved Δ Yukawas (below) |

- **W12.** Add −ε g_a³ K1² Yc[a] to out[a], for a = 0, 1, 2, with Yc = (15/2 F, 0, 15 F) in R and (15 F, 15 F, 15 F)
  in P.
- **W13, the class-resolved system.** Exact at one loop within the Yukawa sector; `LD_reconcile.txt` S11.
  - **Couplings.** Each entry of Δ_R carries the coupling of its fermion-pair class, in engine units: uu, ud, dd, un,
    ue, dn, de, nn, ne, ee (u = u^c, d = d^c, n = ν^c, e = e^c).
    - f_nn is the engine's f = y[5]. The other nine classes are y[9:18], in the order uu, ud, dd, un, ue, dn, de, ne,
      ee.
    - W13-P adds the Δ_L classes qq, ql, ll as y[18:21], with f_L = f_ll.
    - Every class equals f(Λ) at Λ.
  - **Leg sums.** Y2_R(x) = 2 Σ_c W_R[x][c] F_c and Y2_L(x) = 2 Σ_c W_L[x][c] F_c, with:
    - W_R[n] = {nn 1, ne ½, un 3/2, dn 3/4};
    - W_R[e] = {ee 1, ne ½, de 3/2, ue 3/4};
    - W_R[u] = {uu 2, ud 1, un ½, ue ¼};
    - W_R[d] = {dd 2, ud 1, de ½, dn ¼};
    - W_L[q] = {qq 3, ql 3/4};
    - W_L[l] = {ll 3/2, ql 9/4}.
  - **Dirac parts.** D_R = {u 2y_t², d 0, n 2y_ν², e 0} and D_L = {q y_t², l y_ν²}.
  - **Scalar wave function.** wf_c = F_c, except wf_ue = wf_dn = (F_ue + F_dn)/2.
  - **Class betas.** 16π² d ln f_c/dt = ½[Y2_X(a) + Y2_X(b)] + wf_c + ½[D_X(a) + D_X(b)] − G_X, for class c = (a, b),
    with G_R = 45/4 g₄² + 9/2 g_R² and G_L = 45/4 g₄² + 9/2 g_L².
  - **Engine-row increments.**
    - out[3] += K1 y_t [½Y2_R(u) + ½Y2_L(q)];
    - out[4] += K1 y_ν [½Y2_R(n) + ½Y2_L(l) − ½F];
    - out[5] += K1 f [Y2_R(n) − 3F].
  - All of these apply only when has_s and has_N. Otherwise the increments and the class derivatives are 0.
  - In W13-P the Weinberg correction uses Y2_L(l).
  - Perturbativity (consistency (b)) is extended to the classes.
- **Δ_th(X)** = max |M_t,W − M_t,central| over the CONSISTENT variants of X.
- **Robustness cap (per X).** At most 4 of the 16 variants may be inconsistent or lack a genuine fit.
  - This is Test M's 3 of 14 scaled to 16 variants (3.4, rounded up). Test M met its own cap exactly (W3a, W3b and W4
    failed), and LD adds two truncation variants, W12 and W13, that can fail too.

## 4. Decision rules

For each variant X ∈ {R, P}, with dev = |M_t(X) − 172.57 GeV|:
- **X PASSES** iff all of the following hold:
  - the central fit exists and is CONSISTENT;
  - the cap is met;
  - Δ_th(X) ≤ 1 GeV;
  - dev ≤ 0.58 GeV + Δ_th(X).
- **X FAILS** iff any of the following holds:
  - there is an f pole below k_tr (§1.6);
  - there is no genuine n* in [0.25, 4.0], and the scan solved at least 38 of its 76 points (so the absence of a root
    is not a solver failure);
  - the central fit violates consistency (a) or (b) (non-perturbative);
  - the central fit is consistent, the cap is met, Δ_th(X) ≤ 5 GeV, and dev > 0.58 GeV + Δ_th(X).
- **X is INCONCLUSIVE** otherwise, for example:
  - no fit, with fewer than 38 of the 76 scan points solved and no f pole (solver failure);
  - the central fit violates only (c) or (d);
  - the cap is exceeded;
  - Δ_th(X) > 5 GeV;
  - 1 < Δ_th(X) ≤ 5 GeV with dev inside the band.
- **Variants.** They are computed for X only if X's central fit exists and is consistent. When X FAILS at the central
  point, its variants cannot change the label.
- **The LD verdict:**
  - **SURVIVES** iff R or P PASSES;
  - **BROKEN** iff both FAIL;
  - **INCONCLUSIVE** otherwise, or if any control fails.

## 5. Secondary records (not decisive)

- **S1. The decomposition,** as in Test M's S3:
  - the LD content with the legs off (variant R's wrapper at ε = 0, n* refitted): the content shift alone;
  - the central R and P fits.
- **S2.** At each central point:
  - f and f_Δ at k_tr and at m_R;
  - M_N, m_R, Λ and r = √2 f/g_R;
  - I_extra;
  - the rebound heavy spectrum;
  - y_t at k_tr and at m_R, against Test M's.
- **S3.** In W13: the spread of the classes at m_R. In W12-R: |g_L − g_R| at the matching scale.
- **S4. The k_tr window.** For a variant whose central fit is consistent, the fit at log₁₀ k_tr ∈ {16.12, 16.5, 17.0,
  17.5, 17.77}.
- **S5. Where f leaves the perturbative region** (if it does), on the solved or last-iterate trajectory.

## 6. Stated priors (before any computation)

- **The drafting estimate** (by hand; not computed).
  - At Test M's central point f(m_R) = 0.90 with cW = 1/2. With cW = 1/√2 the same M_N needs f ≈ 1.28 (engine),
    i.e. f_Δ ≈ 1.8.
  - The u^c leg (15/4)F ≈ 6 then exceeds the whole PS gauge term (about 5) in β_yt.
  - Its sign lowers y_t below k_tr, at fixed y_t(k_tr), so M_t is pushed down.
  - The f self term 17/2 F ≈ 14 gives f a Landau pole within a few e-folds above m_R, unless the refit lowers n (and
    with it f ∝ n).
  - The content shift alone (b_L from −2 to +4) pushes M_t up by about 2 GeV after the refit (the brainstorm's
    estimate).
- **Priors:**

  | outcome | prior |
  |---|---|
  | controls pass | 85 % |
  | R: FAIL (pole or no fit) | 55 %; FAIL by band 20 %; PASS 10 % |
  | P: FAIL | 85 % |
  | verdict BROKEN | 65 % |
  | SURVIVES | 12 % |
  | INCONCLUSIVE | 23 % (about 10 % from the cap or a solver failure) |

## 7. What the outcomes mean

- **BROKEN.** Test M's top mass depends on the singlet stand-in for the Majorana coupling. With the carrier the
  hybrid requires, the multiple-point prediction is lost.
  - Test M's ALIVE label then holds only for the (4,1,2) composite reading, with a non-renormalisable Majorana term.
  - On the KK line (N), nothing quantitative is then left: no top-mass prediction, and the doublet–triplet ordering
    stays open.
  - The remaining options:
    - a smaller f (textures, or a type-I/type-II cancellation);
    - breaking SU(4) near M_KK (the N3 quotient), which removes the u^c leg but also Test M's PS running;
    - dropping the MPP.
- **SURVIVES.** Test M's prediction is robust against the carrier's covariant completion, in the named variant. The
  leg-drag threat is closed.
- **INCONCLUSIVE.** The model is too sensitive to its truncations or thresholds for this test to decide. W13's size
  then says whether the Schur truncation is the problem.

(Results follow below; nothing above this line was edited after the run.)


## Results (27–28 September 2026)

**Verdict under the frozen rules (run 1): BROKEN.** Both variants FAIL by the "f pole below k_tr" clause of §1.6.
**That verdict does not stand as a physics result.** It rests on a failure of the guess path:
- run 1's ε path failed at its first step (ε = 0, with the legs off);
- its scans solved 0 of 76 points;
- the "pole" was diagnosed on the unsolved starting guess.

This is the solver failure the pre-freeze review meant to exclude. The pole clause's "last iterate" wording let it
through.

**After the declared numerical deviations (runs 3 and 4): INCONCLUSIVE.**
- **Variant R: FAIL.** The scan solved all 76 points and found no genuine root. On the physical branch (λ_s > 0) M_h
  never exceeds 113.4 GeV. M_h = 125.20 GeV is crossed only across the Schur-complement pole.
- **Variant P: INCONCLUSIVE.** A solver failure: 34 of 76 points solved, over n ∈ [1.35, 3.0], and no f pole. Every
  solved point has λ(M_t) < 0, i.e. no electroweak minimum, and M_t = 128–148 GeV.
- **The content shift alone** (the record S1, legs off) fits M_h at n* = 1.491 with M_t = 178.84 GeV. It is
  non-perturbative, with f(k_tr) = 8.8 > √(4π).

In none of these forms does Test M's top-mass prediction survive the covariant carrier.

### Files, hashes, runs

- **Protocol prefix** `8b782890fd394d2b08430418638b872be4e433ec366559dd800e858e07d1189c`, checked at start-up in
  every run (PASS). The pinned engine files and `LD_reconcile_check.py` match in every run (PASS).
- **Logs** `results/ld_run_runN_output.txt` and **records** `results/ld_run_runN.json`, for N = 1–4. The file
  `results/ld_run.json` holds run 4's partial record; run 3's full record is `results/ld_run_run3.json`.
- **Script versions.** Runs 1–3 used earlier versions of `scripts/ld_run.py`, kept in `results/ld_run_scripts/` as
  archival copies (they import from `scripts/` and are not meant to run from there).

  | run | script sha256 | what it ran |
  |---|---|---|
  | 1 | `f4f59ba2…8067` (`ld_run_run1.py`) | the frozen procedure, complete (266 s) |
  | 2 | `4ae05cca…4be9` (`ld_run_run2.py`) | deviation D1; stopped during central R (bug in D1's fallback) |
  | 3 | `bba482eb…2afa` (`ld_run_run3.py`) | D1 corrected (D2); complete (4641 s) |
  | 4 | `0c10bc35…af70` (`scripts/ld_run.py`) | D3, variant P only (2147 s) |

### Controls (every run: all PASS)

| control | result |
|---|---|
| K-LD0 | prefix and pinned hashes |
| K-LD1 | Test M reproduced: n* = 1.5583385837, M_t = 173.5276569 GeV |
| K-LD1b | pass-through changes M_t by 0.0 GeV; every original object restored (identity) |
| K-LD2 | ε = 0 wrapper identical (difference 0.0); increments (3.75, 3.25, 4.5) and (7.5, 7.0, 4.5) to 7 × 10⁻¹⁴; gauge and quartic rows unchanged |
| K-LD3 | `LD_reconcile_check.py`: 33/33 |
| K-LD4 | b(LD) = (−14/3, 4, 4), b(LD0) = (−14/3, 11/3, 11/3); carrier data = CONTENTS['general']; swap_content alone keeps cW = 1/2 |
| K-LD7 | covariant rows 3.8 × 10⁻¹⁵; Schur 2.1 × 10⁻¹⁵; explicit LWX at 6 non-covariant states 5.3 × 10⁻¹⁵; drift rates 1.2 × 10⁻¹⁴ |
| K-LD5, K-LD6 | not evaluated: no central fit exists in any run |

### Run 1: the frozen procedure

- **Variant R.** The ε path failed at ε = 0: "no Q solution at n = 1.5", hybr not making progress.
  - The rule found no root, and the scan solved 0 of 76 points: both directions stopped after 3 failures.
  - The pole diagnosis on the starting guess (f(Λ) = 1.405) had f exceed √(4π) at 8.1 × 10¹⁶ GeV.
  - So the label is FAIL (pole clause).
- **Variant P.** The same, with the pole at 7.8 × 10¹⁶ GeV: FAIL.
- **S1 (legs off).** No fit either: 0 of 76 points solved.
- **Verdict:** BROKEN.

### Deviations

- **The diagnosis that motivated them.** Two scripts, not decisive, legs off (`notes/ld_fvs_derivations_2026-09-27/LD_run1_diag_*.py`
  with logs).
  - A homotopy from Test M's solved point, with the content entry (b, bab and the carrier data) interpolated linearly
    to LD/(10,1,3) at n = n*_M, solves up to τ = 0.7. At τ = 0.8 it fails with "M_t self-consistency not reached".
  - With a damped M_t iteration, Mt_in ← (Mt_in + Mt_new)/2, it solves all the way to τ = 1: f(Λ) = 1.706 and
    M_t = 177.55 GeV at n = 1.558 (not fitted).
  - So run 1's failure was numerical: an undamped fixed-point oscillation plus a distant guess.
- **D1 (run 2).** Three changes:
  - Test M's `pl_common.solve_Q` is tried first, with a damped M_t fallback. A fixed point of the damped map is a
    fixed point of the original.
  - The guess path is the homotopy H1–H5:
    - H1: Test M's solved point;
    - H2: τ = 0 → 1 in steps of 0.05;
    - H3: ε = 0 → 1 in steps of 0.05, halved down to 0.0125 on failure;
    - H4: if ε = 1 is not reached, n is lowered in steps of 0.05, raising ε again at each n;
    - H5: the fit starts from the first ε = 1 point.
  - The scan starts from the path's end point.
  - Run 2 stopped at τ = 0.9: D1's fallback fired only on the "self-consistency" message, but the undamped
    iteration had failed with a different message. The log is kept.
- **D2 (run 3).** The fallback runs on any failure, from the original guess, and the τ step halves on failure.
- **D3 (run 4).** Variant P only (`LD_ONLY=P`). The scan approaches a failed grid point from the last solved one in
  2, 4 or 8 sub-steps before counting a failure.
- **Scope.** None of the deviations changes the model, the conditions or the decision rules.

### Run 3 (D1 + D2)

- **Variant R.**
  - The homotopy reached τ = 1 (f(Λ) = 1.706, legs off) and then ε = 1 at n = 1.558 (f(Λ) = 0.993; with the legs on,
    the fitted f at Λ is smaller).
  - The rule returned n = 1.000001, which is not a genuine fit.
  - The scan solved **76 of 76** points and found no genuine bracket.

  | n | M_h (GeV) | M_t (GeV) | λ_s at removal |
  |---|---|---|---|
  | 0.25 | 185.2 | 196.6 | −1.41 |
  | 0.40 | 173.7 | 192.1 | −1.11 |
  | 0.45 | (λ < 0) | — | +0.0006 |
  | 0.85 | 50.0 | 176.0 | +0.016 |
  | 1.00 | 107.9 | 174.0 | +0.058 |
  | **1.10** | **113.4 (maximum on the λ_s > 0 branch)** | 172.1 | +0.12 |
  | 1.45 | 102.1 | 165.2 | +0.30 |
  | 2.50 | 64.8 | 150.3 | +0.38 |
  | 4.00 | 2.9 | 136.2 | +0.23 |

  - M_h exceeds 125.20 GeV only for n ≤ 0.40, where λ_s < 0: the declared ν_R vacuum does not exist there
    (consistency (d)). λ_s changes sign between 0.40 and 0.45, the Schur-complement pole, which is not a genuine
    bracket.
  - The pole diagnosis at the path end finds no pole: f(k_tr) = 1.43.
  - **Label: FAIL** (no genuine n*; 76 ≥ 38 points solved).
- **Variant P.**
  - The homotopy reached ε = 1 at n = 1.558 (f(Λ) = 0.937).
  - The rule found no root, and the scan solved 33 of 76 points (n = 1.40–2.95); both directions stopped after 3
    failures.
  - Every solved point has λ(M_t) < 0 (the engine reports M_h ≈ −2800 to −3700) and M_t = 128–147 GeV.
  - No pole: f(k_tr) = 1.19 at the path end.
  - **Label: INCONCLUSIVE** (solver failure).
- **S1** (legs off, n* refitted):
  - n* = 1.4906, M_t = **178.84 GeV**, M_h = 125.20 GeV;
  - but inconsistent (a, b and c fail): f(k_tr) = 8.82, i.e. f_Δ = 12.5, and min λ_h on the PS segment = −0.003.
  - The content shift and the (10,1,3) normalisation alone push M_t up by 5.3 GeV and f past perturbativity by k_tr.
- **Run 3's labels:** R FAIL, P INCONCLUSIVE, so INCONCLUSIVE.

### Run 4 (D3, variant P only)

- The homotopy is identical to run 3 (ε = 1 at n = 1.558).
- The scan solved 34 of 76 points (n = 1.35–3.0). The sub-step refinement gained one point; below n = 1.35 and above
  3.0 every sub-step failed.
- Every solved point again has λ(M_t) < 0 and M_t = 128–148 GeV. No pole.
- **Label: INCONCLUSIVE** (solver failure).

### Verdict and what it means

- **Under the frozen rules:** BROKEN (run 1), disqualified as a solver artefact.
- **After the declared deviations:** INCONCLUSIVE. R FAILS with a complete scan; P is undecided.
- **The physics.**
  1. **Variant R has no Higgs-mass fit at all.** With the covariant u^c leg and the (10,1,3) normalisation, the
     multiple-point boundary data at M̄_Pl give at most M_h = 113.4 GeV on the physical branch, with M_t there near
     172 GeV. Test M's success came from fitting n to M_h; that fit no longer exists.
  2. **Variant P, where it solves, has no electroweak minimum**, with λ(M_t) < 0 and M_t of 128–148 GeV. The
     Δ_L leg on Q drags y_t further. Its label stays open only because the scan could not continue below n = 1.35.
  3. **Even without the legs**, the covariant carrier (cW = 1/√2, the (10,1,3) data) drives f non-perturbative by
     k_tr (f = 8.8), and it moves M_t to 178.8 GeV.
  4. **Test M's ALIVE label therefore holds only** for its own declared content, the (4,1,2) composite reading with
     the singlet Majorana stand-in.
     - In the KK + finite hybrid, where the Majorana carrier must be the renormalisable (10,1,3), no consistent
       top-mass prediction was found. The one decided variant has no fit.
     - The Majorana synthesis's "leg drag" is confirmed in direction and exceeded in size: it removes the M_h fit
       rather than shifting M_t.
- **What would decide P:** a continuation in (n, ε) jointly, or a different parametrisation of the unknowns. A P
  PASS would need M_h to rise from λ(M_t) < 0 to 125 GeV and M_t from about 148 GeV to 172.6 GeV below n = 1.35.
  M_t does rise toward low n, but M_h's solved trend runs the other way: λ(M_t) becomes more negative from n = 1.75
  down to 1.35.

### Addendum (28 September 2026): variant P decided

- `RESULTS_2026-09-28_testLD_P_joint_continuation.md` (Test LD-P) decided variant P by pseudo-arclength continuation,
  with a sheet guard at the Schur pole.
  - Its frozen run 1 was INCONCLUSIVE, from landing failures at ε = 1.
  - After one declared numerical deviation (run 2), **P is FAIL**:
    - the M_h = 125.20 GeV curve connected to the legs-off fits turns back at 36 % of the leg strength (R: 86 %);
    - the full model's solutions (n = 1.35–3.00) all have λ(M_t) ≈ −6 to −8;
    - 39 of 76 grid points were decided, with no genuine bracket.
- **Test LD's verdict after both addenda is therefore BROKEN.** It was reached through declared numerical deviations
  only; the model and the decision rules are unchanged.
