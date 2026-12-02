# The trace–scalar mixing threshold β_E\* on hairy saddles: the (t, p) system with β_E ≠ 0

*16 October 2026. Follow-up to `../einstein_block_diagonal_2026-10-15/NOTE.md` (its next step 2) and
`../matter_window_hairy_2026-10-15/NOTE.md` (its §3.8 and check E3). Exploratory and not refereed. Nothing outside this
folder was changed. Nothing is committed.*

## Files and verification

| file | contents |
|---|---|
| `mixing_threshold_checks.py` | one script, sections A (exact structure), B (the engine's threshold), C (the pure-trace pencil M1), D (the bifurcation end), E (the physical (t, p) system M2), F (coupling switches): `python mixing_threshold_checks.py [A ... F]`. It imports `../matter_window_hairy_2026-10-15/matter_window_hairy_checks.py` (engine, saddles, reduced action) and `../einstein_block_diagonal_2026-10-15/einstein_block_diagonal_checks.py` (`tp_blocks`, `slice_pencil`, `rho_star`) and runs on all cores but one. |
| `mixing_threshold_checks_log.txt` | full run: **16/16 checks pass** (A 2, B 2, C 2, D 3, E 5, F 2), 498 s on 11 worker processes |

Method tags as in the two earlier notes:
- `[symbolic]`: sympy identities or exact algebra.
- `[numerical]`: Chebyshev collocation and Gauss quadrature (the hairy note's engine), N = 40, with N = 56 checks.
  Thresholds are bisected to 2·10⁻⁴ in β_E after a 41-point scan up to 0.98 × the W2 edge.
- `[numerical, sampled]`: the same, on grids.

## Summary

Notation: s = −(1+nλ)/n, β = β_E. The metrics are G = G_λ(h, h) + 2β p tr h + C p² (Einstein frame, ω ≡ 1, K₀ = 1).
β\* is the smallest β with an LMS excess on a given saddle. A is the Hessian on pure trace plus scalar (h = t g/n, p),
the object of the Einstein block-diagonal note.

| question | answer | where |
|---|---|---|
| Does the pure-trace (t, p) pencil M1 = (A, [[−sT, βX], [βX^T, CP]]) predict β\*? | **No. A clear negative result.** Its first imaginary-axis crossing misses the threshold altogether at small hair: there is no crossing at φ_h = 0.1, 0.3 for any metric, while at φ_h = 0.1 the engine fails from β = 1.06 (λ = −½) and 0.83 (λ = −¾) on. Where it exists it lies 12–100 % above the engine's, i.e. it is non-conservative. It crosses with the right pair, but couples it too weakly. | C1, C2 |
| What does M1 lack? | **The gauge dressing of the (t, p) norm.** A scalar perturbation is not in the LMS slice when β ≠ 0: the slice condition contains −2β∇p, so p drags a longitudinal metric part L_ξg. Its physical norm is C∫p² minus a positive Rayleigh quotient over the gauge block. For a short scalar wave it is (C − β²/(1+λ))p², so **the hairy note's line (1+λ)C = β² is where a short scalar wave's physical norm vanishes.** | A2, D1 |
| What sets β\* at the bifurcation? | **Exactly: the hair zero mode's slice norm C∫u² − β²K(λ) vanishes.** K(λ) = sup_ξ (∫u tr L_ξg)²/(∫u² G_λ(ξ)) is the gauge-block Rayleigh quotient of the zero mode u. So β\* → β₀ = √(C/K(λ)) as φ_h → 0: 1.1841 (λ = −½), 0.9331 (λ = −¾), with C = 1. The engine's thresholds at φ_h = 0.02 and 0.05 extrapolate to β₀ to 0.14 %, and the crossing frequency vanishes like φ_h. Equivalently: **the rule reads the hair transition forwards iff β < β₀**, which extends the hairy note's C5 (β = 0: iff C > 0). The hairy note's per-level threshold there (0.91) is the same condition with too large a dressing. | D1–D3 |
| Why no threshold near the bifurcation for (λ, C) = (−0.3, 1), (−½, 4)? | β₀ lies beyond the W2 edge there (1.35 > 0.95, 2.37 > 1.73). For C = 1 the bifurcation end exists only for λ ≲ −0.48. | D2 |
| A model that works | **M2, the (t, p) system on the physical slice**: the explicit slice restricted to pure trace plus scalar modulo gauge (York TT part zero). Its Hessian is the same A, and its norm is N_tp − D, with D = B G⁻¹ B^T the gauge dressing. Its first crossing lies at most 11.2 % below the engine's β\* and never more than 0.3 % above it. It is within 4 % at the bifurcation end (φ_h = 0.1) and deep in the branch (r₊ ≤ 0.3). This holds on all 12 saddles × 4 metrics and on 3 metrics used to build nothing. Its one false alarm is conservative: for (−½, 4) at φ_h = 1.0–1.2 it crosses at 0.96–0.97 × the W2 edge, where the engine has no excess inside the window. At equal β its lowest pair lies within 0.35 of the engine's, and the next two pairs agree to 1 %. | E1–E4 |
| Which coupling sets β\*? | **Two ingredients.** (i) The scalar's gauge dressing sets the bifurcation end: without it (only the trace dressed) there is no threshold at small hair. (ii) The trace–scalar hair coupling A_tp (∝ φ̄′, V′(φ̄)) makes β\* fall along the branch: without it only the bifurcation end survives, and it does not fall. On the explicit slice, switching the trace–scalar block of the Hessian off removes the threshold. **The traceless–scalar coupling (carrying h^ab∇_a∇_bφ̄) is stabilising.** The York TT part raises β\* by 0–11 % (engine against M2), and θ_TL = 0 lowers β\* by 9–42 %. | E3, F1, F2 |
| The shape of β\*(saddle) | This refines the hairy note's E3. For λ = −½ the threshold falls from 1.061 (φ_h = 0.1) to a shallow minimum 0.5590 at r₊ = 0.3, then rises to 0.566 at r₊ = 0.1. For λ = −0.3 the minimum is 0.5608, also at r₊ = 0.3. For λ = −¾ it keeps falling, to 0.516. The coarse E3 values (step 0.07–0.12) are all consistent. | B1, B2 |
| The C → 0-type reduced pencil | It has no β analogue (§2.5). At fixed β the (t, p) norm keeps det = −β² as C → 0. The static-response reduction does not see the norm at all, so it cannot carry a β threshold. | A1, §2.5 |
| β = 0 cross-check | On the Einstein block-diagonal note's lens saddle, M2 has the corner slope ρ\* = 1.0119 (to 0.02 %), but its lens does not close: it over-counts up to s = 0.6, where the engine stops at s\* = 0.0567. The York TT part closes the β = 0 lens; for the β threshold it is only an 11 % correction. | E5 |

---

## 1. Setup

- **Theory, cavity and saddles.** As in the hairy note: Einstein frame, V = 2Λ + m²φ²/2 + g₄φ⁴/4 with m² = −10, g₄ = 1,
  F₀ = 2, Z = 1, Λ = −3, LMS's cavity r₀ = 3√(3/11), static l = 0 sector (a, b, c, p), Dirichlet data and LMS's wall
  condition. The 12 supercritical saddles are φ_h = 0.1 … 1.3 and then r₊ = 0.3, 0.2, 0.1 (φ_h = 1.361, 1.386, 1.256).
  Their canonical count is 0 up to the T_w minimum and 1 beyond it.
  Added here:
  - two saddles near the bifurcation (φ_h = 0.02, 0.05);
  - Schwarzschild–AdS at r_b = 0.800703394;
  - the Einstein block-diagonal note's lens saddle (g₄ = −3, φ_h = 1.3).
- **Metrics.** G = G_λ + 2β p tr h + C p², with the four (λ, C) of the hairy note's E3 ((−½, 1), (−0.3, 1), (−¾, 1),
  (−½, 4)). Three more, used to build nothing: (−0.4, 1), (−0.6, 1), (−½, ¼). The window edge is W2 = 0, at
  β = √((1+λ)C − (1+4λ)).
- **The excess.** LMS count minus canonical count, computed by the hairy note's w-penalty engine (`HW.run`). β\* is
  bisected to 2·10⁻⁴ after a 41-point scan to 0.98 × the edge.
- **Model M1 (the brief's).** The pencil (A, N_tp), where:
  - A is `EB.tp_blocks`' Hessian on h = t g/n plus p, with t = p = 0 at the wall;
  - N_tp = [[−sT, βX], [βX^T, CP]], with T = ∫t², P = ∫p², X = ∫tp (measure σr²dr).
- **Model M2.** The explicit slice S of `EB.slice_pencil` (the LMS condition (P†v)_r = 0 at every node, plus the wall
  data), restricted to S ∩ span{pure trace, p, L_ξg}:
  - S ∩ span{…} is the set of physical perturbations gauge-equivalent to a conformal factor plus a scalar, i.e. York TT
    part zero;
  - dim = 2N;
  - in the (t, p) coordinates of `tp_blocks` its Hessian is A and its norm is N_tp − D (§2.4).

## 2. Exact structure

### 2.1 The (t, p) norm (A1)

- With h = t g/n + h^TL the norm is |h^TL|² + (t, p)[[−s, β], [β, C]](t, p)^T.
- The traceless part stays block-diagonal, and β couples only trace and scalar.
- det = −(sC + β²), negative whenever β ≠ 0 or sC > 0. So the (t, p) norm has exactly one negative direction per point.
  Consequences:
  - n₋(N_tp) = N, and with A_tt < 0 < A_pp on the supercritical branch, M1's mode index is n₋(A) − N = 0 (C1).
  - For β ≠ 0 there is no corner in which trace and scalar become null together. The Einstein block-diagonal note's
    corner theorem has no analogue; the (t, p) pencil is a model, not a limit.

### 2.2 The physical norm of a scalar perturbation (A2, D1)

**Claim.** Let v = (0, p) be a pure scalar perturbation and v_S = v − g_ξ its representative in the slice, where g_ξ is
the gauge direction (L_ξg, ξ·∇φ̄) and ξ is fixed by N(v_S, g_η) = 0 for all η. If the gauge block G(η) = N(g_η, g_η)
is positive (n_W = 0), then

  N(v_S) = C∫p² − sup_η b(η)²/G(η),   b(η) = N(v, g_η) = β∫p tr L_ηg + C∫p η·∇φ̄.

*Proof.* N(v_S) = N(v) − 2N(v, g_ξ) + N(g_ξ, g_ξ), and the orthogonality condition gives G ξ = b. So
N(v_S) = N(v) − b^T G⁻¹ b, which is the sup. ∎

- **Constant-scalar backgrounds.** ξ·∇φ̄ = 0, G = G_λ is the pure-gravity gauge block, and b = β b₀. So
  N(v_S) = C∫p² − β² sup_η (∫p tr L_ηg)²/G_λ(η).
- **A short wave (A2, flat space).** The slice fixes ψ = βp/(2(1+λ)k²) for ξ = ∇ψ, and N(v_S) = (C − β²/(1+λ))p².
  The longitudinal gauge-block line (1+λ)C = β² of the hairy note's §2.1 is therefore the zero of a short scalar wave's
  physical norm.
- **The hair zero mode (D1).** On Schwarzschild–AdS at r_b, u is the Dirichlet mode with −□u = 10u. It is a zero mode
  of the Hessian, so μ = 0 is an eigenvalue for every metric, and its slice norm is C∫u² − β²K(λ) with
  K(λ) = sup_ξ (∫u tr L_ξg)²/(∫u² G_λ(ξ)).

| λ | −0.26 | −0.3 | −0.4 | −0.5 | −0.6 | −0.75 | −0.9 |
|---|---|---|---|---|---|---|---|
| K(λ) | 0.5232 | 0.5475 | 0.6194 | 0.7132 | 0.8404 | 1.1485 | 1.8226 |
| 1/(1+λ) (short wave) | 1.351 | 1.429 | 1.667 | 2 | 2.5 | 4 | 10 |
| β₀ = √(C/K) at C = 1 | 1.3825 | 1.3515 | 1.2706 | 1.1841 | 1.0908 | 0.9331 | 0.7407 |
| W2 edge at C = 1 | 0.8832 | 0.9487 | 1.0954 | 1.2247 | 1.3416 | 1.5 | 1.6432 |

- The law is exactly quadratic in β: K from β = 0.5 and 1 agree to 10⁻⁶, and K does not depend on C.
- K(λ) < 1/(1+λ) everywhere. The cavity's zero mode is less dressed than a short wave, so β₀ > √((1+λ)C).
- Empirically 1/K is nearly linear in λ: d(1/K)/dλ = 2.12 … 2.15. A short wave has slope 1.

### 2.3 The bifurcation end is a Jordan pair at μ = 0 (D2)

- Since u is a Hessian zero mode for every metric, d/dμ det(H − μN)|₀ ∝ N(u_S, u_S). At β = β₀ the eigenvalue 0
  becomes a Jordan block.
- On the hairy side the zero mode is lifted (ν₁ ∝ φ_h²) and the hair couples to the trace at O(φ_h). The Jordan block
  unfolds into a complex pair near μ = 0, which crosses Re μ = 0 at β\*(φ_h) = β₀ − c φ_h + O(φ_h²) with frequency
  ∝ φ_h.
- **Hair-transition reading.** For β > β₀ the hair zero mode has negative norm. The rule then reads the hair
  transition backwards; on the supercritical side this is the excess 2 the engine finds. So the hairy note's C5
  generalises: **forwards iff β < β₀** (iff C > 0 when β = 0).
- **The hairy note's per-level threshold at the bifurcation** (0.91 at λ = −½, 0.75 at λ = −¾, none at λ = −0.3 and
  C = 4) is the same zero-mode condition in the IR note's per-level pencil (D3).
  - At the hair level, A_1 = [[g(κ₁ − (1+λ)L₁), −gβL₁], [0, ν₁]] and R = [[1+nλ, nβ], [β, C]] have roots of one sign.
    Both turn negative at β² = C(1 + λ − κ₁/L₁) + nsν₁/L₁; for ν₁ → 0 this is a double zero.
  - The φ_h = 0.1 hair level has L₁ = 9.9953, κ₁ = −3.0116, ν₁ = 0.0093. This gives 0.8957 (λ = −½), 0.7438 (λ = −¾),
    1.0007 (λ = −0.3) and 1.7906 (C = 4). E3's 99-point scan finds 0.906 and 0.750, and the other two lie beyond the
    W2 edge.
  - Its zero-mode dressing K_pl = 1/(1 + λ − κ₁/L₁) is 1.248 at λ = −½ and 1.814 at λ = −¾. Both exceed the cavity's
    K(λ) (0.713, 1.148): the per-level model over-dresses the hair mode, which is why it was conservative at the
    bifurcation.

### 2.4 M2: the (t, p) system on the physical slice (E1, E2)

- **The space.** W = span{pure trace, p, gauge}, and M2 is the slice pencil on S ∩ W.
- **Hessian.** S ∩ W is the set of slice representatives of (t g/n, p) + gauge. The Hessian vanishes on gauge
  directions, so on S ∩ W it equals A in the (t, p) coordinates. Numerically |Hy − A|/|A| < 10⁻³, from the
  discretisation of the gauge directions.
- **Norm.** By §2.2 applied to (t, p) instead of (0, p), the norm is N_tp − D with D = B G⁻¹ B^T ≥ 0, of rank ≤ N.
  B = (B_t; B_p) are the norms between (t, p) and the gauge directions:
  - B_t = −s∫t tr L_ξg + β∫t ξ·∇φ̄;
  - B_p = β∫p tr L_ξg + C∫p ξ·∇φ̄.
- **Hence.** M1 is M2 with D = 0. In the corner (s, β, C) → 0, D is second order and both reduce to the Einstein
  block-diagonal note's corner pencil (E5).
- **Mode index.** M2's mode index is 0 on every saddle, n₋(A) = n₋(N_tp − D) = N. The thermodynamic negative mode of
  the canonical-count-1 saddles lies in the York TT part, which M2 drops.

### 2.5 No C → 0-type reduced pencil for β ≠ 0

The Einstein block-diagonal note's reduced pencil (its §2.6) is the C → 0 limit at β = 0. There the scalar tower leaves
(μ ≈ ν_j/C) and gravity is left with the scalar's static response integrated out. For β ≠ 0:
- **No such limit.** At fixed β the (t, p) norm tends to [[−s, β], [β, 0]], which is nondegenerate (A1), so nothing
  leaves.
- **The static reduction cannot carry β.** Gravity with the scalar's static response integrated out does not involve the
  norm, hence not β.
- **What carries the threshold** is the scalar's dressed norm (§2.2), which a static reduction discards. So the brief's
  third step was done with the coupling switches (F1, F2) and with M2, which keeps exactly the dressing.

## 3. Results

### 3.1 The engine's threshold (B1, B2)

β\* along the branch (columns: φ_h = 0.1, 0.3, 0.5, 0.7, 0.9, 1.0, 1.1, 1.2, 1.3, then r₊ = 0.3, 0.2, 0.1):

| (λ, C) | edge | β\* |
|---|---|---|
| (−½, 1) | 1.2247 | 1.0611, 0.8917, 0.7748, 0.6800, 0.6148, 0.5932, 0.5777, 0.5672, 0.5612, 0.5590, 0.5595, 0.5664 |
| (−0.3, 1) | 0.9487 | –, –, 0.8724, 0.7368, 0.6444, 0.6131, 0.5897, 0.5732, 0.5632, 0.5608, 0.5670, 0.5886 |
| (−¾, 1) | 1.5 | 0.8258, 0.6837, 0.6077, 0.5667, 0.5457, 0.5411, 0.5393, 0.5394, 0.5391, 0.5370, 0.5294, 0.5157 |
| (−½, 4) | 1.7321 | – (×9), 1.6836, 1.6735, 1.6746 |

- **Convergence.** N = 56 confirms every bracket: excess 0 at β\* − 0.002, 2 at β\* + 0.002.
- **What the excess is.** Just above β\* the excess is one complex pair: n_cplx = 2, n_negnorm = 0, n_W = 0,
  Re μ → 0⁻.
- **Agreement with E3.** Every value lies in the grid cell E3 reported: the first E3 grid point above β\* is E3's
  threshold.
- **Frequency.** The crossing frequency |Im μ| (λ = −½) is 0.168, 0.605, 1.21, 1.92, 2.61, 2.92, 3.20, 3.43, 3.61,
  3.67, 3.58, 3.23. It is born at μ = 0 (§2.3).
- **Shape.** "Only falls" (E3) holds up to a shallow minimum at r₊ = 0.3 for λ = −½ and −0.3. For λ = −¾ the threshold
  falls to a plateau 0.539 ± 0.0003 (φ_h = 1.1–1.3) and on to 0.516 at r₊ = 0.1.
- **Against the line (1+λ)C = β².** The deep thresholds lie below the line for λ = −½ (0.707) and −0.3 (0.837) and
  above it for −¾ (0.5), as E3 said. For C = 1 they are all near 0.52–0.59, although the line moves from 0.5 to 0.84.

### 3.2 The pure-trace pencil M1 (C1, C2)

| (λ, C) | M1's first crossing | M1 / engine |
|---|---|---|
| (−½, 1) | –, –, 1.1848, 0.9121, 0.7805, 0.7421, 0.7159, 0.6995, 0.6920, 0.6929, 0.7050, 0.7367 | –, –, 1.53, 1.34, 1.27, 1.25, 1.24, 1.23, 1.23, 1.24, 1.26, 1.30 |
| (−0.3, 1) | –, –, –, 0.8778, 0.7367, 0.6936, 0.6629, 0.6424, 0.6313, 0.6306, 0.6441, 0.6831 | –, –, –, 1.19, 1.14, 1.13, 1.12, 1.12, 1.12, 1.12, 1.14, 1.16 |
| (−¾, 1) | –, –, 1.2154, 0.9547, 0.8349, 0.8022, 0.7814, 0.7701, 0.7671, 0.7698, 0.7802, 0.8032 | –, –, 2.00, 1.68, 1.53, 1.48, 1.45, 1.43, 1.42, 1.43, 1.47, 1.56 |
| (−½, 4) | none | – |

- **Index and convergence.** M1's mode index is 0 everywhere (§2.1). Its crossing is N-converged: N = 40 and 56 agree
  to 10⁻⁴.
- **Not a criterion.**
  - It misses the threshold altogether at small hair. In M1 the hair zero mode is the pure scalar (0, u), with norm
    C∫u² for every β (D1), so it can never read the hair transition backwards.
  - Where it exists it is 12–100 % too high, i.e. non-conservative.
- **The same pair (C2).** Each at its own threshold, M1's crossing frequency matches the engine's within 7 % for
  λ = −½ and −0.3, and within 30 % for λ = −¾. The engine's next pair has |Im μ| > 10, so the identification is
  unambiguous. M1 couples the right pair too weakly.

### 3.3 The bifurcation end (D1, D2)

| (λ, C) | β₀ | engine β\* at φ_h = 0.02, 0.05, 0.1 | linear extrapolation to φ_h = 0 | crossing \|Im μ\| at 0.02, 0.05 |
|---|---|---|---|---|
| (−½, 1) | 1.18414 | 1.1571, 1.1188, 1.0611 | 1.1825 (−0.14 %) | 0.031, 0.080 |
| (−¾, 1) | 0.93312 | 0.9095, 0.8760, 0.8258 | 0.9318 (−0.14 %) | 0.029, 0.075 |
| (−0.3, 1) | 1.35147 > edge 0.9487 | none | – | – |
| (−½, 4) | 2.36829 > edge 1.7321 | none up to φ_h = 0.9 | – | – |

### 3.4 M2 against the engine (E3, E4)

M2's first crossing (same columns as §3.1), and M2/engine − 1:

| (λ, C) | M2 | M2/engine − 1 |
|---|---|---|
| (−½, 1) | 1.0462, 0.8372, 0.7025, 0.6215, 0.5769, 0.5643, 0.5567, 0.5534, 0.5537, 0.5554, 0.5586, 0.5643 | −1.4, −6.1, −9.3, −8.6, −6.2, −4.9, −3.6, −2.4, −1.3, −0.6, −0.2, −0.4 % |
| (−0.3, 1) | –, –, 0.7880, 0.6803, 0.6129, 0.5906, 0.5743, 0.5635, 0.5581, 0.5581, 0.5654, 0.5850 | –, –, −9.7, −7.7, −4.9, −3.7, −2.6, −1.7, −0.9, −0.5, −0.3, −0.6 % |
| (−¾, 1) | 0.8180, 0.6554, 0.5644, 0.5212, 0.5080, 0.5090, 0.5134, 0.5202, 0.5279, 0.5321, 0.5299, 0.5174 | −0.9, −4.1, −7.1, −8.0, −6.9, −5.9, −4.8, −3.6, −2.1, −0.9, +0.1, +0.3 % |
| (−½, 4) | – (×5), 1.6822, 1.6716, 1.6678, 1.6695, 1.6720, 1.6725, 1.6731 | −0.7, −0.06, −0.09 % at r₊ ≤ 0.3; at φ_h = 1.0–1.3 see below |
| (−0.4, 1), new | –, 0.8977, 0.7475, 0.6530, 0.5969, 0.5794, 0.5674, 0.5603, 0.5577, 0.5586, 0.5639, 0.5766 | –, −6.6, −9.6, −8.2, −5.6, −4.3, −3.1, −2.1, −1.1, −0.6, −0.2, −0.5 % |
| (−0.6, 1), new | 0.9619, 0.7705, 0.6522, 0.5854, 0.5526, 0.5452, 0.5423, 0.5428, 0.5459, 0.5485, 0.5496, 0.5483 | −1.2, −5.5, −8.8, −8.7, −6.7, −5.4, −4.1, −2.8, −1.6, −0.8, −0.1, −0.1 % |
| (−½, ¼), new | 0.4604, 0.3057, 0.2367, 0.2065, 0.1952, 0.1936, 0.1938, 0.1955, 0.1979, 0.1996, 0.1998, 0.1973 | −3.8, −11.2, −8.9, −6.1, −3.8, −2.9, −2.1, −1.3, −0.7, −0.4, −0.2, −0.4 % |

- **Accuracy.** M2 is never more than 0.3 % above the engine (two deepest λ = −¾ saddles) and at most 11.2 % below it.
  The largest gap is at intermediate hair (φ_h ≈ 0.3–0.7). The ends are within 4 %.
- **One conservative false alarm.** For (−½, 4) at φ_h = 1.0–1.3, M2 crosses at 0.96–0.97 × the W2 edge. The engine
  has no excess there before 0.98 × the edge. At φ_h = 1.3 it fails between 0.98 and 0.999 × the edge; at
  φ_h = 1.0–1.2 it has no excess even at 0.999 × the edge. So M2's error stays on the safe side, but there it flags a
  failure the engine does not have inside the window.
- **Scaling with C.** β₀ ∝ √C exactly, but the threshold does not scale like √C away from the bifurcation: at
  r₊ = 0.3, β\* = 0.2003, 0.5590, 1.6836 for C = ¼, 1, 4 (√C scaling from C = 1 would give 0.28 and 1.12).
- **The same pair (E4).** At β = 0.9, 1.0 and 1.1 × β\* (φ_h = 0.5, 1.0, r₊ = 0.3; λ = −½), M2's lowest pair lies
  within 0.35 of the engine's and to its left, and the next two pairs agree to 1 %. M2 is the (t, p) part of the
  engine's spectrum. The York TT part it drops pushes the crossing pair right, i.e. it is stabilising.

### 3.5 Which coupling (F1, F2)

**Partial dressings of M2 (F1).** D = B G⁻¹ B^T with either row block of B removed is again a Schur complement, so each
variant is a consistent model.

| variant | λ = −½ | λ = −¾ | reading |
|---|---|---|---|
| A_tp = 0 (no hair coupling) | 1.19 at φ_h = 0.1 (β₀ = 1.18), none beyond | 0.94 at φ_h = 0.1 (β₀ = 0.93), rising to 1.10 | only the bifurcation end survives, and it does not fall: **A_tp drives the fall** |
| only the trace dressed (B_p = 0) | none at φ_h = 0.1, 0.3 | none at φ_h = 0.1, 0.3 | the zero mode is undressed: **the scalar's dressing carries the bifurcation end** |
| only the scalar dressed (B_t = 0) | within 12 % of the engine (7 % at λ = −0.3) | up to 17 % off, at both ends (0.688 against 0.826 at φ_h = 0.1; 0.621 against 0.529 at r₊ = 0.2) | the trace's dressing −s∫t tr L_ξg matters at larger s: the full dressing is needed quantitatively |

**Explicit-slice switches (F2)**, the brief's `slice_pencil` switches, on φ_h = 0.3, 0.7, 1.0, r₊ = 0.3:

| (θ_TL, θ_t) | λ = −½: β\* | λ = −¾: β\* |
|---|---|---|
| (1, 1), true | 0.8915, 0.6801, 0.5933, 0.5591 | 0.6838, 0.5666, 0.5411, 0.5370 |
| (0, 1) | 0.8113, 0.5554, 0.4747, 0.4470 | 0.6045, 0.3909, 0.3266, 0.3108 |
| (½, 1) | 0.8338, 0.5929, 0.5183, 0.4953 | 0.6329, 0.4509, 0.4050, 0.4012 |
| (1, 0) | none | none |
| (1, ½) | none | 1.4351, 1.4429, none, none |
| (1, 1.5) | 0.7194, 0.4635, 0.3973, 0.3819 | 0.5422, 0.3613, 0.3249, 0.3274 |
| (1.5, 1) | excluded: the mode index changes (the switched Hessian is no longer gauge invariant) | excluded |

- **θ_t, the trace–scalar block of the Hessian.** It drives the instability: without it there is no threshold.
- **θ_TL, the traceless–scalar block that carries Z h^ab∇_a∇_bφ̄ and div h^TL·∇φ̄.** It is stabilising, as at β = 0 (the
  Einstein block-diagonal note's F1): switched off, β\* drops by 9–20 % (λ = −½) and 12–42 % (λ = −¾).
- **Both readings agree.** M2 drops only the York-TT part of the traceless sector and is 0–11 % low. The switch removes
  the traceless–scalar coupling in the slice's own gauge and is 9–42 % low.

### 3.6 β = 0 on the lens saddle (E5)

- **The corner.** On the Einstein block-diagonal note's lens saddle (g₄ = −3, φ_h = 1.3), M2's C\*(s)/s at s = 2·10⁻⁴
  and 5·10⁻⁴ is 1.01199 and 1.01214, against ρ\* = 1.01189. In the corner D is second order, so M2 = M1 = that note's
  corner pencil.
- **The far end.** At C = 10⁻⁶ M2 over-counts by 2 at every s up to 0.6, while the engine stops at s\* = 0.0567: its
  excess is 0 for s ≥ 0.07.
- **Reading.** The York TT part (with h^ab∇∇φ̄) closes the β = 0 lens, as the Einstein block-diagonal note's F1 found
  with θ_TL. For the β threshold the same part is an 11 % correction.

## 4. The brief's three steps

1. **The corner pencil generalised to β ≠ 0.** The pencil (A, N_tp(s, β, C)) was built exactly as in `tp_blocks`, plus
   the cross mass X. Its mode index is 0, and its excess is a single imaginary-axis crossing (C1).
2. **Does it predict β\*? No.** It misses the threshold at small hair, because it has no dressing of the hair zero mode.
   Where it exists it lies 12–100 % too high. The β ≠ 0 problem is not a corner limit (A1), and the pure-trace pencil is
   not a good model of it either.
3. **What sets β\*.**
   - The C → 0-type reduced pencil has no β analogue (§2.5).
   - The explicit-slice switches (F2) and the partial dressings of M2 (F1) identify two ingredients:
     - **the gauge dressing of the scalar's norm**, which sets the bifurcation end exactly
       (β₀ = √(C/K(λ)), D1–D2);
     - **the trace–scalar hair coupling A_tp**, which makes the threshold fall with the hair.
   - The traceless–scalar coupling with h^ab∇∇φ̄ is a stabilising correction.
   - The quantitative criterion is M2's first crossing: never more than 0.3 % above β\*, at most 11.2 % below it, and
     within 4 % at both ends.

## 5. Verdict

- **Negative, for the brief's model.** The pure-trace (t, p) pencil does not explain the mixing threshold. It lacks the
  one coupling that β ≠ 0 introduces: the scalar drags a longitudinal metric part through the slice condition, and its
  physical norm is reduced by β²K.
- **Positive, for the physical (t, p) system.** Pure trace plus scalar modulo gauge, i.e. the same Hessian A with the
  gauge-dressed norm, explains it.
  - **At the bifurcation, exactly.** β\* → β₀ = √(C/K(λ)), the root of the hair zero mode's slice norm; the rule reads
    the hair transition forwards iff β < β₀.
  - **Along the branch, as a model.** M2's first crossing is at most 11.2 % below β\* (never more than 0.3 % above). It
    is within 4 % at both ends, on 7 metrics × 12 saddles, 3 of the metrics used to build nothing. Its one false alarm
    ((−½, 4), φ_h = 1.0–1.2, at 0.96–0.97 × the W2 edge) is on the safe side.
- **The mechanism.** The hair zero mode's Jordan pair, formed when its dressed norm vanishes, is pulled across
  Re μ = 0 earlier and earlier by the trace–scalar hair coupling A_tp ∝ φ̄′, V′(φ̄).
- **The role of h^ab∇∇φ̄.** It is a stabilising correction (York TT part, 0–11 %). The hairy note's "no local criterion"
  stands, but a radial one exists: the (t, p) system on the slice, as for β = 0 in the corner. Here it needs the
  dressed norm, not the pure-trace norm.

## 6. What this changes in the earlier notes

Nothing there was edited.
- **Hairy note §3.8 and E3.**
  - The thresholds are refined (§3.1).
  - "Only falls" holds up to a shallow minimum at r₊ = 0.3 for λ = −½ and −0.3.
  - "No local explanation": the threshold has a radial explanation (M2), and its bifurcation end is exact.
  - The line (1+λ)C = β² is the zero of a short scalar wave's physical norm, not of the hair mode's, so it does not mark
    the threshold.
  - The per-level threshold near the bifurcation (0.91) is the per-level version of β₀ (1.184), with too large a
    dressing (§2.3).
- **Hairy note §3.5 (C5).** For β ≠ 0 the hair transition is read forwards iff β < β₀ = √(C/K(λ)).
- **Hairy note §4.1.** For β ≠ 0 the scalar equation's h^ab∇∇φ̄ term is not what sets the threshold; it corrects it by
  ≤ 11 %, stabilising.
- **Einstein block-diagonal note, next step 2.** Answered:
  - the corner pencil (A, [[−s, β], [β, C]]) does not explain the falling threshold;
  - the slice-dressed (t, p) pencil does;
  - there is no β ≠ 0 corner theorem (A1);
  - its reduced pencil has no β analogue (§2.5).

## 7. Limits

- **Sector and saddles.** l = 0, static, one cavity, the supercritical branch (g₄ = 1) only. The subcritical and
  second-potential branches were not scanned in β; E5 uses one subcritical saddle at β = 0.
- **Metrics.** ω ≡ 1 and K₀ = 1 (no J-weights), λ = −0.3 … −0.75, C = ¼, 1, 4.
- **M2 is a model.** Its accuracy is measured, not proved. It is not a strict bound either: it is 0.3 % above the engine
  at two saddles.
- **β₀ is exact** (§2.2–2.3, verified to 10⁻⁶), but only at the bifurcation. The slope c of β\*(φ_h) = β₀ − cφ_h is
  measured (≈ 1.3 at λ = −½), not derived.
- **The explicit-slice switches** modify a gauge-invariant Hessian into a non-invariant one. θ_TL = 1.5 changes the
  mode index and is excluded.
- **Discretisation.** N = 40 with N = 56 brackets. The dressing D has discretisation noise of relative size 10⁻⁴ that
  shrinks with N.

## 8. Next steps

1. **The York TT correction.** Explain why the TT part is stabilising and why it matters most at intermediate hair
   (φ_h ≈ 0.3–0.7); a bound of M2 by the full problem would turn M2 into a sufficient criterion.
2. **The subcritical branch with β ≠ 0.** There the β = 0 lens exists. How do the lens and the β threshold combine?
3. **J-weights with β ≠ 0.** ω = e^{2Jφ̄} changes T, P, X and the gauge block, hence K and β₀.
4. **The slope c.** First-order perturbation of the Jordan block in φ_h would give β\*(φ_h) analytically near the
   bifurcation.
5. **Optional, for the paper (not done here).** If the hairy note's β-threshold remark is used, the bifurcation formula
   β₀ = √(C/K(λ)) and the statement "the line (1+λ)C = β² is the zero of a short scalar wave's physical norm" could
   replace "no local analogue".
