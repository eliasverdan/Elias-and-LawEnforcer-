# Einstein block-diagonal metrics on hairy saddles: the corner lens

*15–16 October 2026. Follow-up to `../matter_window_hairy_2026-10-15/NOTE.md` (its §3.8, §3.9, §5 and next step 1).
Exploratory and not refereed. Nothing outside this folder was changed. Nothing is committed.*

## Files and verification

| file | contents |
|---|---|
| `einstein_block_diagonal_checks.py` | one script, sections A (exact structure), B (the (t, p) system on every saddle), C (explicit-slice engine), D (the lens), E (global scan), F (coupling switches), G (new potentials), H (J-weights): `python einstein_block_diagonal_checks.py [A ... H]`. It imports `../matter_window_hairy_2026-10-15/matter_window_hairy_checks.py` (engine, saddles, reduced action) and runs on all cores. |
| `einstein_block_diagonal_checks_log.txt` | full run: **25/25 checks pass** (A 5, B 5, C 1, D 8, E 1, F 2, G 1, H 2), 952 s on 11 worker processes |

Method tags as in the hairy note:
- `[symbolic]`: sympy identities on a general static background, modulo the background equations (the hairy note's
  machinery), or exact algebra.
- `[numerical]`: Chebyshev collocation and Gauss quadrature (the hairy note's engine), N = 40 unless stated, with
  N = 56 and 72 checks.
- `[numerical, sampled]`: the same on grids, or random matrices.

## Summary

Notation: s = −(1+nλ)/n ∈ (0, ¾) is the size of the conformal mode's (negative) norm, ρ = C/s. The **corner** is
(s, C) → (0, 0), i.e. λ → −¼ with C → 0.

| question | answer | where |
|---|---|---|
| Do the β_E = 0, C > 0 metrics always reproduce the canonical count? | **No.** For ω ≡ 1 they fail in a **lens attached to the corner**: below a curve C\*(s) that leaves the corner with slope ρ\* and reaches the s axis at s\*. At finite C it overhangs s\* slightly, with its tip between 1.005 s\* and 1.15 s\*. Inside the lens the rule over-counts by exactly 2; outside it agrees. For J-weights ω = e^{2Jφ̄} with J > 0 a second, gauge-block failure appears below λ_W(J). | D, E, H |
| When does the lens exist? | **Iff θ₁ < 0.** θ₁ is the lowest conformal level with the scalar's static response integrated out. Equivalently n₋(S_p) < n₋(A_pp): the conformal factor's response lifts a Dirichlet negative level of the bare scalar operator A_pp = −□ + V″(φ̄). The "if" direction is a theorem in the corner. The "only if" direction is numerical (49 saddles × 700 metrics). The criterion does not depend on ω. | §2.4, B, D1, E1, H1 |
| A necessary condition, and a theorem | A_pp must have a negative level. **If A_pp > 0, no failure can occur near the corner, for any ω** (definite-block lemma on the (t, p) pencil). The supercritical branch (g₄ = 1) and the second potential (g₄ = 2) have A_pp > 0, and no point on them fails. For the quartic potential, **g₄ < 0 forces a negative level of A_pp on every saddle** (the profile is a test function), whatever the backreaction or the thermodynamics. | A4, A5, B1, B4, E1 |
| The corner slope ρ\* | Exact at leading order. It is the crossing ratio of the corner pencil of the closed (t, p) system, which contains no traceless component. The engine's C\*(s)/s extrapolates to it to five digits on all 20 lens saddles. Values: ρ\* = 0.77 → 1.38 along g₄ = −3 (φ_h = 1.05 → 2.0); 0.011 → 0.35 on g₄ = −1; 0.0013 → 0.099 on g₄ = −½. | B4, D2 |
| The far end s\* | Set by the C → 0 reduced pencil: gravity with the scalar's static response integrated out, a problem in s alone. Along g₄ = −3, s\* = 0.0052 → 0.283, i.e. λ\* = −0.2552 → −0.533. On g₄ = −1, s\* = 0.58–0.65 (λ\* = −0.83 to −0.90), and the lens spans the whole window at φ_h = 1.5. On g₄ = −½ it spans the whole window on every saddle. | D1 |
| The lens's height and tip | On g₄ = −3 the corner line bounds the lens: C\*(s) < ρ\*s, and C\* peaks near 0.8 s\* (0.028 at φ_h = 1.3, 0.23 at φ_h = 2.0). On g₄ = −1 and −½ the lens **widens beyond the corner line** away from the corner, with C\*(s)/(ρ\*s) up to 1.4 and 1.9. At C → 0 it ends at s\*, but at finite C the tip lies just beyond, between 1.005 s\* and 1.15 s\*. | D3, D3b, D3c, E1 |
| The hair threshold | On g₄ = −3 the lens is born at the corner at φ_h,c = 1.0075 (θ₁ = 0) and grows with the hair. Near the bifurcation θ₁(0⁺) < 0 for g₄ > g₄\* ≈ −2.78, so there the lens exists from the bifurcation on. | B2, B3 |
| Stable saddles | **They fail too.** For −0.84 ≲ g₄ < 0 the hairy branch is thermodynamically stable (canonical count 0), yet θ₁ < 0. On g₄ = −½, C = 10⁻⁷ over-counts by 2 at every tested λ from −0.251 to −0.99. | B3, D1, G1, E1 |
| Route 1: homotopy | For ω ≡ 1, n_W = 0 at every point and both zero modes are read forwards. So counts change only through complex pairs crossing the imaginary axis. Both lens boundaries are such crossings (\|Im μ\| ≈ 27 and 8.7). In the corner, A_pp > 0 excludes any crossing. | A1, A4, D4, D5, E1 |
| Route 2: the branch collision | Right in the corner, in a refined form. The bad pair comes from the **tachyonic** scalar level ν₁/C (Re μ < 0, positive norm) and the **dressed** conformal level θ₁/s (Re μ < 0, negative norm). It crosses Re μ = 0 at ρ\*. The positive branches g\|κ − (1+λ)L\|/\|1+nλ\| and K₀ν/C (ν > 0) play no part. The naive two-level collision \|ν₁\|/C = m_t1/s overestimates ρ\* by 19–63%, and on g₄ = −3 the two-level model misses the onset altogether. | B4, B5, D4 |
| Route 3: local criterion and h^ab∇_a∇_bφ̄ | In the corner, h^ab∇∇φ̄ drops out exactly: it vanishes on pure trace, and the traceless components are O(s, C) there. The radial (t, p) system decides existence and ρ\*; its two-level (per-level) reduction does not. The far end needs the traceless–scalar coupling (the one carrying h^ab∇∇φ̄), and it is **stabilising**: switched off, the failure extends to λ = −0.85. Switching off the trace–scalar coupling removes the lens. | A3, B5, F1, F2 |
| J-weights ω = e^{2Jφ̄} | The lens criterion is the same, and ρ\*(ω) is again the (t, p) pencil's. **New for J > 0:** the ω-weighted gravity gauge block degenerates at λ_W(J, saddle), for example −0.94, −0.80, −0.60 for J = ¼, ½, 1 at φ_h = 1.3. Below λ_W the excess equals n_W, and just above it complex pairs or negative-norm modes already appear. J = −2 shows none of this. | H1, H2 |

---

## 1. Setup

- **Theory and cavity.** As in the hairy note: Einstein frame, V = 2Λ + m²φ²/2 + g₄φ⁴/4, F₀ = 2, Z = 1, Λ = −3, LMS's
  cavity r₀ = 3√(3/11), static l = 0 sector (a, b, c, p), Dirichlet data and LMS's wall condition. The canonical count
  is the hairy note's reduced-action benchmark.
- **Saddles.** 49 saddles on five branches:

| branch | (m², g₄) | r_b | saddles | canonical count |
|---|---|---|---|---|
| super | (−10, 1) | 0.800703 | the hairy note's 12 (φ_h 0.1 … 1.3, r₊ 0.3, 0.2, 0.1) | 0 up to the T_w minimum, then 1 |
| second | (−15, 2) | 1.064984 | the hairy note's 9 | 0, then 1 |
| sub | (−10, −3) | 0.800703 | 21: φ_h = 0.1 … 2.0 (the hairy note's 7 included) | 1 (subcritical) |
| g4m1 | (−10, −1) | 0.800703 | 4: φ_h = 0.2, 0.5, 1.0, 1.5 | 1 (subcritical) |
| g4m05 | (−10, −½) | 0.800703 | 3: φ_h = 0.1, 0.5, 1.0 | **0 (stable)** |

- **The family.** G = ω(r)[G_λ(h, h) + C p²] with β_E = 0, C > 0, −1 < λ < −¼. ω ≡ 1 except in §3.6, which uses
  ω = e^{2Jφ̄}, the J family's weight with K₀ = 1.
- **The (t, p) system.**
  - A is the Hessian restricted to pure trace h = t g/n plus the scalar p, with Dirichlet data t(r₀) = p(r₀) = 0.
  - T = ∫ω t² and P = ∫ω p² are the masses, in the measure σr² dr.
  - Blocks: A_tt is the conformal factor; A_pp = −□ + V″(φ̄) is the bare scalar operator; A_tp is the hair coupling,
    proportional to φ̄′ and V′(φ̄).
  - S_t = A_tt − A_tp A_pp⁻¹ A_pt and S_p = A_pp + A_pt(−A_tt)⁻¹ A_tp.
  - θ₁ = lowest eigenvalue of (−S_t, T): the lowest conformal level with the scalar's static response integrated out.
  - σ₁ = lowest eigenvalue of (S_p, P): the scalar's lowest level dressed by the conformal response.
  - ν₁ = lowest eigenvalue of (A_pp, P): the bare scalar level. m_t1 = lowest eigenvalue of (−A_tt, T).
  - The **corner pencil** is (A, diag(−T, ρP)).
- **Engines.**
  - Counts come from the hairy note's w-penalty engine (`run`, `analyze`), except where stated.
  - A second engine restricts the physical pencil to an **explicit slice**: the LMS condition (P†v)_r = 0 is
    collocated at every node, plus the wall data, giving dim S = 3N with no gauge penalty. It reproduces the first
    engine (C1).
  - It is used for the coupling switches (F), which have no gauge-invariant w-penalty version, and for the bulk of the
    global scan (E). In E every excess it reports is recomputed by the w-penalty engine at two resolutions, and 400 of
    its agreeing points are spot-checked.
  - Its slice equation has the coefficient 1 + λ on b′, so it degenerates as λ → −1. The scan therefore uses the
    w-penalty engine at λ = −0.99.

## 2. Exact structure

### 2.1 The gauge block and the homotopy (A1)

- For β_E = 0, **G(L_ξg, ξ·∇φ̄) = ω[|L_ξg|² + λ(tr L_ξg)²] + Cω(ξ·∇φ̄)²**. This is symbolic, from the hairy engine's
  gauge form.
- The matter term is non-negative, so n_W(C) ≤ n_W(0): the gauge block is positive whenever the ω-weighted gravity
  block is.
- For ω ≡ 1 the gravity block is positive at every point scanned (lowest eigenvalue 6.05, E1). So n_W = 0, and by
  Haynsworth N|slice is nondegenerate for the whole ω ≡ 1 family.
- **Homotopy.** On any path in (λ, C, saddle) with n_W = 0, the LMS count changes only through:
  1. a zero mode. It is metric-independent and changes the canonical count with it. The excess stays put iff its norm
     is positive.
  2. a complex pair crossing Re μ = 0 at ±iω, ω ≠ 0.
- **Base point.** On Schwarzschild–AdS a β_E = 0 metric decouples gravity from the scalar exactly. The count is then
  the canonical one (IR note B4).
- **Zero modes.** Both are read forwards (D5): the turning-point zero mode has positive norm on a 7 × 6 grid in (s, C),
  and the hair zero mode has norm C∫u² > 0.
- **Every failure of the ω ≡ 1 family is therefore a complex pair that has crossed the imaginary axis** (D4 tracks
  both boundaries of the lens).

### 2.2 The pointwise split and the (t, p) system (A2, A3)

- **The split.** With h = t g/n + h^TL the norm is ω[|h^TL|² − s t² + C p²]. It has no cross terms, for any ω.
  - Pure trace is the only negative-norm direction.
  - In the corner, trace and scalar become nearly null together.
- **The (t, p) system** (symbolic, modulo the background equations). For h = t g/n:

  g^ab δE_ab = ((n−2)F₀/4)[((n−1)/n)□t + κ(r)t] + ((n−2)/2) Z ∇φ̄·∇p + (n/2) V′(φ̄) p,
  δE_φ = −Z□p + V″p + Z((2−n)/(2n)) ∇t·∇φ̄ + (t/n) V′(φ̄).

- **No traceless component enters**, so h^ab∇_a∇_bφ̄ drops out on pure trace. (The hairy note's A4 shows it is what
  spoils the closure of the scalar equation.)
- Consequences:
  - A_tt = ((n−2)F₀/(4n))∫[−((n−1)/n)|∇t|² + κt²] < 0 wherever κ = 2V(φ̄)/((n−2)F₀) < 0. That holds on every saddle
    here.
  - A_pp is the bare scalar operator.

### 2.3 A lemma: definite blocks (A4)

**Lemma.** Let V = V₋ ⊕ V₊ be N-orthogonal with N₋ < 0 < N₊. If H₋₋ < 0 and H₊₊ > 0, every eigenvalue of (H, N) has
Re μ > 0, whatever the off-diagonal block.

*Proof.*
1. Suppose (H − μN)v = 0 with Re μ ≤ 0.
2. The Hermitian part of H₋₋ − μN₋ is H₋₋ − (Re μ)N₋ ≤ H₋₋ < 0. So it is invertible, and v₋ = −(H₋₋ − μN₋)⁻¹H₋₊v₊.
3. Then 0 = v₊\*(H₊₊ − μN₊)v₊ + v₊\*H₊₋v₋, and v₊\*H₊₋v₋ = −v₋\*(H₋₋ − μ̄N₋)v₋.
4. The real part is v₊\*H₊₊v₊ + |Re μ| v₊\*N₊v₊ − v₋\*H₋₋v₋ + |Re μ| |v₋\*N₋v₋| = 0.
5. Every term is ≥ 0, and the first and third vanish only for v₊ = 0 and v₋ = 0. ∎

Remarks:
- This is the saddle-level form of the per-wave split criterion of `../matter_window_2026-10-15/NOTE.md`, which uses an
  R-orthogonal split with both forms negative on the rotated part and positive on the rest.
- 3000 random pencils obey it.
- With a single negative direction in H₊₊, pencils with an excess are common (620 of the cases). So the hypothesis is
  needed, and it is exactly what fails when A_pp has a negative level.

### 2.4 The corner theorem

**Statement.** Let (s, C) → 0 along C = ρs. The physical spectrum separates into two parts:
- **An O(1/s) part.** Times s, it converges to the spectrum of the corner pencil (A, diag(−T, ρP)). The traceless
  parts of these modes are O(s), forced by the slice condition div(ωh^TL) = s∇(ωt) + (C/2)ωp∇φ̄.
- **An O(1) part.** This is the problem on transverse traceless h^TL with (t, p) slaved. Its norm ω|h^TL|² is positive
  definite, so its spectrum is real and its count equals its own mode index.

So the excess of the full problem tends to the excess of the corner pencil.

*Sketch.* This is the standard singular perturbation of a pencil whose norm degenerates on a subspace (trace and
scalar), with the two groups separated by a factor 1/s. The O(1) count follows from Haynsworth:
n₋(H|S) = N + canonical and n₋(A) = N + n₋(S_p). D2 confirms it quantitatively: the engine's C\*(s)/s extrapolates to
ρ\* to five digits.

Consequences:
- **(a)** If A_pp > 0, the lemma applies to the corner pencil with V₋ = trace and V₊ = scalar. So there is **no failure
  near the corner, for any ω**.
- **(b)** The corner pencil's mode index is n₋(S_p) = n₋(A_pp) − n₊(S_t), by Haynsworth twice, using A_tt < 0.
  - As ρ → 0 the scalar is integrated out. The positive directions of S_t carry the negative norm −T and give real
    negative eigenvalues θ/s of negative norm. So the excess is 2n₊(S_t).
  - **If θ₁ < 0 the corner fails for ρ < ρ\*.**
  - As ρ → ∞ the trace is integrated out, the remaining norm ρP is definite, and the excess is 0.
- **(c)** The corner pencil depends on ω only through T and P. So **the sign of θ₁, and with it the existence of the
  corner failure, does not depend on ω** (H1).

### 2.5 When does A_pp have a negative level? (A5, B1, B3)

- **The bound.** On shell (□φ̄ = V′(φ̄)) the profile itself gives

  ⟨φ̄, A_pp φ̄⟩ = ∫ φ̄²[V″(φ̄) − V′(φ̄)/φ̄],

  which equals 2g₄∫φ̄⁴ for the quartic.
- **Consequence.** φ̄(r₀) = 0, so φ̄ is a Dirichlet test function. **For g₄ < 0, A_pp has a negative level on every
  hairy saddle.** More generally this happens whenever V′/φ decreases along the profile, i.e. the potential is softer
  than quadratic.
- **Near the bifurcation**, ν₁ = 2g₄φ_h²⟨u⁴⟩/⟨u²⟩ + O(φ_h⁴). The gravitational backreaction drops out at this order, and
  B3 finds ν₁/(g₄φ_h²) = 0.9326 for every g₄.
- **This is not the thermodynamic stability.** For −0.84 ≲ g₄ < 0 the branch is thermodynamically stable (canonical
  count 0), yet A_pp has a negative level. The constraint-dressed scalar operator of the canonical benchmark is
  positive there; the bare one is not.

### 2.6 The two edges of the corner

- **C → 0 at fixed s.**
  - The scalar tower leaves (μ ≈ ν_j/C). Its n₋(A_pp) tachyonic levels go to −∞ with positive norm and are part of the
    canonical count.
  - The rest converges to the **reduced pencil**: gravity with the scalar's static response integrated out, with norm
    N_λ. It depends on s alone, and its first imaginary-axis crossing defines s\*.
  - It contains the traceless sector and with it the h^ab∇∇φ̄ coupling. It is not a (t, p) object: the corner pencil
    at ρ → 0 fails for every s, while the reduced pencil stops failing at s\*.
- **s → 0 at fixed C.** This is the ρ → ∞ end of the corner pencil. The trace is integrated out, the norm is definite,
  and the excess is 0. The lens closes on the C axis: C\*(s) → 0 as s → 0.

## 3. Results

### 3.1 The (t, p) system on all 49 saddles (B1–B5)

- A_tt is negative definite everywhere.
- A_pp > 0 on super and second, with min ν₁ = 0.0093 and min θ₁ = 4.77.
- A_pp has exactly one negative level on every g₄ < 0 saddle, below the Rayleigh bound.
- n₊(S_t) = n₋(A_pp) − n₋(S_p) holds everywhere, and θ₁ and σ₁ change sign together.

| g₄ = −3, φ_h | 0.1 | 0.5 | 0.9 | 1.00 | 1.05 | 1.1 | 1.2 | 1.3 | 1.5 | 1.6 | 1.8 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ν₁ (bare) | −0.028 | −0.691 | −2.185 | −2.675 | −2.937 | −3.208 | −3.781 | −4.392 | −5.715 | −6.421 | −7.909 | −9.476 |
| θ₁ | +0.232 | +0.185 | +0.055 | +0.004 | −0.024 | −0.055 | −0.124 | −0.203 | −0.397 | −0.512 | −0.784 | −1.112 |
| σ₁ (dressed) | −0.002 | −0.041 | −0.034 | −0.003 | +0.019 | +0.045 | +0.114 | +0.206 | +0.467 | +0.639 | +1.062 | +1.582 |
| ρ\* | – | – | – | – | 0.772 | 0.823 | 0.920 | 1.012 | 1.170 | 1.234 | 1.331 | 1.385 |
| two-level \|ν₁\|/m_t1 | | | | | 0.922 | 0.992 | 1.133 | 1.275 | 1.560 | 1.702 | 1.982 | 2.260 |

- φ_h,c = 1.0075 (interpolated). N = 40 and 56 agree to 5·10⁻¹¹.
- On g₄ = −1: θ₁ = −5.49 … −6.64, ρ\* = 0.0111, 0.0655, 0.2145, 0.3535 (φ_h = 0.2, 0.5, 1.0, 1.5).
- On g₄ = −½: θ₁ ≈ −14.6 … −15.1, ρ\* = 0.0013, 0.0296, 0.0990 (φ_h = 0.1, 0.5, 1.0).
- **The corner pencil (B4).**
  - On A_pp > 0 saddles every eigenvalue has Re > 0 at every ρ ∈ [10⁻⁴, 10³]: the lemma at work.
  - With A_pp indefinite and θ₁ > 0, the count is 1 (its mode index) at every ρ.
  - With θ₁ < 0 it is 2 below ρ\* and 0 above.
- **The two-level model (B5).** This is the lowest conformal level and the lowest scalar level only, i.e. the IR note's
  per-level pencil fed with the hair coupling.
  - On g₄ = −3 its Schur complement stays negative at every saddle (−1.79 … −0.56), so it misses the onset.
  - On g₄ = −1 and −½, where |ν₁| is small, it gets the sign right (+2.5 … +9.8).
  - Its collision ratio \|ν₁\|/m_t1 overestimates ρ\* at every lens saddle, by a factor 1.19–1.63.
  - The soft scalar mode's boost is spread over many conformal levels.

### 3.2 The lens (D1–D4)

| φ_h (g₄ = −3) | 1.05 | 1.1 | 1.15 | 1.2 | 1.25 | 1.3 | 1.35 | 1.4 | 1.5 | 1.6 | 1.7 | 1.8 | 2.0 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| s\* | 0.0052 | 0.0130 | 0.0223 | 0.0329 | 0.0444 | 0.0567 | 0.0697 | 0.0833 | 0.1124 | 0.1435 | 0.1765 | 0.2110 | 0.2833 |
| λ\* | −0.2552 | −0.2630 | −0.2723 | −0.2829 | −0.2944 | −0.3067 | −0.3197 | −0.3333 | −0.3624 | −0.3935 | −0.4265 | −0.4610 | −0.5333 |
| ρ\* (tp) | 0.7719 | 0.8227 | 0.8723 | 0.9205 | 0.9671 | 1.0119 | 1.0547 | 1.0954 | 1.1698 | 1.2342 | 1.2881 | 1.3312 | 1.3849 |

- **Other branches.**
  - g₄ = −1: s\* = 0.579, 0.595, 0.650 at φ_h = 0.2, 0.5, 1.0. At φ_h = 1.5 the lens spans the window.
  - g₄ = −½: the lens spans the window on all three saddles.
- **Corner theorem (D2).** Linear extrapolation of the engine's C\*(s)/s from s = min(s\*, 0.1)/100 and twice that
  reproduces ρ\* to five digits on all 20 lens saddles. For example, at φ_h = 1.3 it gives 1.01189 against 1.01189.
- **Shape at φ_h = 1.3 (D3).** (s/s\*, C\*) = (0.05, 0.0028), (0.2, 0.0106), (0.4, 0.0193), (0.6, 0.0255), (0.8, 0.0279),
  (0.9, 0.0260), (0.97, 0.0214).
  - C\*(s)/(ρ\*s) decreases from 1.
  - N = 40, 56 and 72 agree.
- **Width (D3b).**
  - On g₄ = −3 the lens stays below the corner line: C\*(s)/(ρ\*s) = 0.92–0.95, 0.79–0.87 and 0.60–0.73 at
    s/s\* = 0.2, 0.5 and 0.8 on every saddle. Its height C\*(0.8 s\*) is 0.0023 (φ_h = 1.05), 0.028 (1.3) and 0.23 (2.0).
  - On g₄ = −1 and −½ it does not:
    - g₄ = −1: C\*(s)/(ρ\*s) = 1.05–1.08, 1.16–1.25 and 1.27–1.44 at s/s\*_eff = 0.2, 0.5 and 0.8;
    - g₄ = −½: 1.12–1.13, 1.37–1.41 and 1.74–1.94.
    - There C > ρ\*s is necessary for safety but not sufficient. The largest C\* sampled is 0.30, on g₄ = −1 at
      φ_h = 1.5, s = 0.59.
- **The tip (D3c).**
  - At C → 0 the lens ends exactly at s\* (D1).
  - At finite C it overhangs. At s = 1.005 s\* the rule fails for an interval of C away from 0, never at the smallest C.
    At 1.15 s\* it fails nowhere.
  - At 1.02 s\* it still fails on the smallest lenses (φ_h = 1.05, 1.1, 1.15) and on g₄ = −1.
  - So the lens is bounded by a closed curve that meets the s axis at s\* and has its tip between 1.005 s\* and
    1.15 s\* on every saddle. A finer scan outside the script puts the φ_h = 1.05 tip at 1.08–1.10 s\*.
- **Mechanism (D4).** Both boundaries are imaginary-axis crossings of one complex pair. Across C\*(s) at s = 0.03 the
  pair moves from −1.22 + 25.3i to 0 + 26.8i. Across s\* at C = 0 it moves from −0.03 + 8.81i to 0 + 8.71i.
- **Bookkeeping (D4b).** Inside the lens the excess 2 is either one negative-norm unstable real mode with its partner, or
  one unstable complex pair: excess = 2·#(negative-norm unstable) + #(complex), as in the hairy note.
  - Near s → 0 and on the stable g₄ = −½ saddles it is mostly the real negative-norm mode.
  - At moderate s on g₄ = −3 it is the pair.

### 3.3 The global scan (E1)

- **The grid.** 34300 points: 49 saddles × 25 values of s from 5·10⁻⁴ to 0.74 (λ = −0.2505 … −0.99) × 28 values of C
  from 10⁻⁶ to 10³.
  - The explicit-slice engine is used for s ≤ 0.69, the w-penalty engine at s = 0.74.
  - Every nonzero point is recomputed by the w-penalty engine at N = 40 and at N = 56 (N = 72 at λ = −0.99).
- **Confirmed failures.** 3536 points are nonzero in the scan, and 3483 are confirmed at both resolutions. All of them:
  - have excess exactly 2;
  - lie on saddles with θ₁ < 0;
  - lie below 1.15 s\*, or anywhere in s where the lens spans the window;
  - at fixed s < s\*, the failing C form an initial segment of the grid; in the overhang they form an interval away
    from C = 0;
  - in the corner column s = 5·10⁻⁴, the boundary is ρ\*s.
- **No failure** anywhere on the supercritical branch, the second potential, or the g₄ = −3 saddles with φ_h ≤ 1.0.
- **Unconfirmed points.** The 53 unconfirmed points all lie at λ = −0.99, C = 10³, with excess −1 at N = 40 and 0 at
  N = 72.
  - An under-count is excluded by the index theorem (the rule never under-counts).
  - These are artifacts of the fragile discrete inertia there (the hairy note's §3.4). The explicit-slice engine's own
    artifacts at λ = −0.99 do not arise, because it is not used there.
- **Gauge block and spot checks.** n_W = 0 at every point, with lowest gauge eigenvalue 6.05. Of 400 randomly sampled
  agreeing points, rechecked by the w-penalty engine, 400 agree.
- **Failing grid points per saddle.**

| saddle | failing points | largest s | largest C/s (ρ\*) | largest C |
|---|---|---|---|---|
| g₄ = −3, φ_h = 1.05 | 57 | 0.005 | 0.59 (0.77) | 0.0022 |
| g₄ = −3, φ_h = 1.3 | 127 | 0.05 | 0.93 (1.01) | 0.022 |
| g₄ = −3, φ_h = 2.0 | 212 | 0.277 | 1.26 (1.38) | 0.22 |
| g₄ = −1, φ_h = 0.2 | 176 | 0.587 | 0.012 (0.011) | 0.0046 |
| g₄ = −1, φ_h = 1.5 | 336 | 0.74 | 0.45 (0.35) | 0.22 |
| g₄ = −½, φ_h = 0.1 | 158 | 0.74 | 0.0063 (0.0013) | 0.0046 |
| g₄ = −½, φ_h = 1.0 | 299 | 0.74 | 0.17 (0.099) | 0.10 |

### 3.4 Which coupling does what (F1, F2)

On the exact slice at φ_h = 1.3, the Hessian's traceless–scalar cross block is scaled by θ_TL and its trace–scalar block
by θ_t. The block θ_TL scales contains Z h^ab∇_a∇_bφ̄ together with div h^TL·∇φ̄; as a quadratic form it is
−2∫ω h^TL(∇p, ∇φ̄).

| θ_TL | corner slope, extrapolated to s = 0 | C\*(s)/s at s = 0.002 | far end s\* (C = 10⁻⁶) |
|---|---|---|---|
| 0 | 1.01189 | 1.0128 | none below 0.6: **the failure extends to λ = −0.85** |
| 0.5 | 1.01188 | 1.0091 | none below 0.6 |
| 1 (true) | 1.01189 | 0.9981 | 0.0567 (= D1) |
| 1.5 | 1.01201 | 0.9791 | 0.0208 |

- The corner is the (t, p) system's: every θ_TL extrapolates to ρ\* = 1.0119. θ_TL changes only the O(s) correction.
- **The traceless–scalar coupling, which carries h^ab∇∇φ̄, is what closes the lens**, and it is stabilising: the
  stronger it is, the smaller s\*.
- θ_t = 0 or ½ removes the lens altogether: no excess at s ≤ 0.35.

### 3.5 New potentials (B3, G1)

- **Small amplitude (B3, φ_h = 0.02, m² = −10).**

| g₄ | −0.25 | −0.5 | −1 | −1.5 | −2 | −2.5 | −3 | −5 |
|---|---|---|---|---|---|---|---|---|
| canonical count | 0 | 0 | 1 | 1 | 1 | 1 | 1 | 1 |
| θ₁(0.02) | −33.09 | −14.56 | −5.47 | −2.54 | −1.12 | −0.30 | +0.23 | +1.26 |

  - The tricritical point (count 0 → 1) lies between g₄ = −0.5 and −1. θ₁(0⁺) = 0 at g₄\* ≈ −2.78.
  - So weakly subcritical branches fail from the bifurcation on, and **the stable branches with −0.84 ≲ g₄ < 0 fail
    too**.
- **Predictions confirmed (G1).** These two branches were not used to build the criterion.
  - g₄ = −1: excess 2 at C = 0.3ρ\*s and 0 at C = 3ρ\*s (s = 10⁻³) on all four saddles.
  - g₄ = −½ (stable saddles): C = 10⁻⁷ over-counts by 2 at every s from 10⁻³ to 0.74, while C = 1 agrees.
  - N = 40 and 56 agree.

### 3.6 J-weights (H1, H2)

- **H1. The lens criterion is universal.** For J = ½, 1, −2 at φ_h = 0.9, 1.1, 1.3 and 1.6, θ₁(ω) has the sign of
  θ₁(1). Only T and P change.
  - The engine's corner slope at s = 5·10⁻⁵ equals ρ\*(ω) to 1%. Examples: at φ_h = 1.3, ρ\*(ω) = 1.144 (J = ½), 1.254
    (J = 1), 0.460 (J = −2), against 1.012 for ω ≡ 1.
- **H2. A second failure for J > 0.** ω = e^{2Jφ̄} grows toward the horizon. The ω-weighted gravity gauge block, the
  lower bound of A1, degenerates at λ_W(J, saddle):

| saddle | J = ¼ | J = ½ | J = 1 | J = −2 |
|---|---|---|---|---|
| super φ_h = 0.7 | none | −0.972 | −0.812 | none (block ≥ 5.5) |
| super r₊ = 0.1 | none | −0.867 | −0.639 | none (≥ 1.1) |
| sub φ_h = 1.3 | −0.942 | −0.799 | −0.597 | none (≥ 1.3) |
| second r₊ = 0.2 | −0.907 | −0.725 | −0.477 | none (≥ 0.11) |

  - Below λ_W the excess equals n_W, and odd values occur.
  - Just above λ_W, while the block is positive but small, complex pairs or negative-norm modes already appear. For
    example, super φ_h = 0.7, J = 1: excess 2 with n_W = 0 at λ = −0.75 (C = 10⁻³) and −0.80 (C = 10⁻³ and 0.3). This
    is the hairy note's C4 mechanism.
  - So "Einstein block-diagonal with the ω of J > 0" is safe only above λ_W(J) and outside the lens. The hairy note's
    E4 sampled λ = −½, above λ_W for the saddles it used.

### 3.7 Zero modes (D5)

- **Turning point.** The supercritical turning-point zero mode (φ_h = 1.14216) is exact, |μ| ≤ 10⁻⁸, for every metric
  on a 7 × 6 (s, C) grid: λ from −0.251 to −0.95, C from 10⁻⁵ to 10³. Its norm is always positive.
- **Bifurcation.** The hair zero mode has positive norm for C from 10⁻⁴ to 10². Its eigenvalue is a scalar level
  divided by C; C|μ| ≤ 4·10⁻¹¹.
- So the ω ≡ 1 family reads both transitions forwards, and its only failures are imaginary-axis crossings.

## 4. The three routes of the brief

1. **Homotopy in the hair amplitude.** It works, and fixes the logic.
   - For ω ≡ 1, n_W = 0 and the zero modes are read forwards. A failure therefore needs a complex pair crossing
     Re μ = 0 (§2.1).
   - The bound asked for exists, but not in the form "C and |1+nλ| above a bound".
     - Near the corner the relevant variable is the ratio C/s against ρ\*. For example, s = 10⁻³ with C = 2·10⁻³
       agrees at φ_h = 1.3.
     - Away from the corner the bound is s > s_tip (< 1.15 s\*) or C > C\*(s).
   - In the corner the crossing is excluded altogether when A_pp > 0, by the lemma.
   - On g₄ = −3 the lens is born at the corner at φ_h,c = 1.0075 and grows with the hair: s\* rises from 0 to 0.28. On
     g₄ > −2.78 it is present from the bifurcation on.
2. **Collision of the branches.** In the corner, yes, but of the negative branches.
   - The pair forms when the tachyonic scalar level ν₁/C meets the dressed conformal level θ₁/s on the negative real
     axis. It crosses into Re μ > 0 at ρ\*.
   - Existence requires θ₁ < 0. On g₄ = −3 the undressed two-level model cannot see this.
   - Its collision ratio \|ν₁\|/m_t1 overestimates ρ\* by 19–63%.
3. **A local criterion with h^ab∇∇φ̄.**
   - The criterion that exists is radial, not local: the closed (t, p) system on the saddle. It needs no h^ab∇∇φ̄,
     because that term vanishes on pure trace and the traceless components are O(s, C) in the corner.
   - It decides existence (θ₁ < 0) and the corner slope ρ\* exactly. Its per-level reduction does not.
   - The far end s\* does need the traceless sector. There h^ab∇∇φ̄ is decisive (F1), and it is stabilising.
   - The model pencil that keeps it is the C → 0 reduced pencil. Switching it off pushes s\* past 0.6.

## 5. Verdict

- **The Einstein block-diagonal family does not always reproduce the canonical count on Einstein–scalar saddles.**
- **Where it fails (ω ≡ 1).** Exactly in the corner lens: below C\*(s) = ρ\*s + O(s²), which reaches the s axis at s\*,
  with a tip just beyond s\* at finite C. The excess is 2.
  - The lens exists iff θ₁ < 0, i.e. iff the conformal factor's response cures a Dirichlet negative level of the bare
    scalar operator. This is a theorem in the corner; numerically it is the only failure on 49 saddles.
  - In the window variables it is λ ∈ (−¼ − s_tip, −¼) and C < C\*(s), with s\* < s_tip < 1.15 s\*.
  - On the hairy note's deepest subcritical saddle (φ_h = 1.3) that is λ > −0.308 and C < 0.028. The note's "corner
    exception" (λ = −0.3, C ≤ 0.02; λ = −0.26, C = 0.005) is a slice through this lens.
- **Where it is safe.**
  - If A_pp = −□ + V″(φ̄) is positive on the saddle (here every g₄ > 0 saddle), there is no failure near the corner for
    any ω (theorem), and none anywhere for ω ≡ 1 (numerical: 21 saddles × 700 metrics).
  - For the quartic, g₄ < 0 always gives A_pp a negative level. Whether the lens then exists is decided by θ₁, and it
    does exist on stable saddles (−0.84 ≲ g₄ < 0).
- **The J-weights.** They add an ω-specific failure below λ_W(J) for J > 0.
- **The structural statement that survives.** The hairy note's "the metric's negative direction is the Einstein-frame
  conformal mode, with no admixture of the scalar" (β_E = 0) is not enough on its own. The scalar's norm C must also
  not be small against the conformal mode's s once the conformal factor can absorb the scalar's tachyonic level: in
  the corner, C/s > ρ\*.
- **Practical safe regions** on the branches computed here:
  - g₄ = −3 up to φ_h = 2: C > 1.39 s, or C > 0.23, or λ < −0.54 (beyond the tip; s_tip < 1.02 s\* at φ_h = 2.0).
  - g₄ = −1 and −½: the lens is wider than ρ\*s away from the corner, and spans the window on four saddles. So only
    C > C\*(s) is safe. On the sampled points C\* reaches 0.30 (D3b, E1).

## 6. What this changes in the earlier notes

Nothing there was edited.
- **Hairy note §3.9 and §5 ("safe except a corner").**
  - The corner is a lens whose existence θ₁ decides. It can span the whole window (g₄ = −½), and it occurs on
    thermodynamically stable saddles.
  - The family is safe where A_pp > 0.
- **Hairy note §4.1 ("no local criterion").**
  - For β_E = 0 a radial criterion exists: the (t, p) system. h^ab∇∇φ̄, which breaks the closure of the scalar
    equation, drops out of it exactly.
  - The note's conclusion stands for local (pointwise or per-level) criteria, and for β_E ≠ 0.
- **Hairy note E4 ("with or without the J-weight ω").** This holds at λ = −½. For J > 0 there is λ_W(J), which moves
  toward −¼ with J and with the hair.
- **IR note.** On constant-scalar saddles A_tp = 0, so θ₁ = m_t1 > 0 and there is no lens. This is consistent with its
  finding that the Einstein block-diagonal metrics are IR-safe.

## 7. Limits

- **Sector and cavity.** l = 0 and static, one cavity, quartic potentials (five branches). l ≥ 1 is not computed.
- **The "only if" direction** (θ₁ > 0 ⟹ no failure), and the claim that the lens is the only failure region, are
  numerical. The global scan (E1) is a grid of 25 × 28 per saddle. The lens boundaries are resolved separately by
  bisection (D).
- **The corner theorem** is a singular-perturbation sketch, not a full functional-analytic proof. Its prediction is
  confirmed to five digits.
- **λ = −0.99.** The discrete inertia is fragile there, as in the hairy note §3.4. The explicit slice degenerates, and
  the w-penalty engine at N = 40 gives spurious counts at C = 10³, which N = 72 removes (E1).
- **J-weights** are only the exponential family's ω = e^{2Jφ̄}. λ_W was located on four saddles.
- **The thermodynamic benchmark** is the hairy note's reduced canonical action, with the same caveats.

## 8. Next steps

1. **A proof that A_pp > 0 implies agreement everywhere** for ω ≡ 1, not only in the corner. The lemma needs a split of
   the slice with definite blocks. The traceless sector's indefinite Hessian (longitudinal traceless directions) is
   the obstacle.
2. **The (t, p) criterion for β_E ≠ 0.** With β_E ≠ 0 the norm couples t and p. The corner pencil generalises to
   (A, [[−s, β_E], [β_E, C]]) and might explain the hairy note's falling β_E threshold.
3. **l = 1**, designer-gravity hair and RN–AdS, as in the hairy note.
4. **Optional, for the paper (not done here).** If the hairy note's Einstein block-diagonal remark is used, it should
   carry the condition A_pp > 0, or C/s > ρ\*.
