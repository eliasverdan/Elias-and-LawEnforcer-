# Theorem B with matter: the per-wave window for Einstein–scalar and Einstein–Maxwell

*15 October 2026. This note extends Theorem B of `extension_2026-10-15/REPORT.md` (§B) from pure gravity to gravity
coupled to matter. Theorem B is Theorem 6.3 (`thm:schur`) of the paper's fourth version. Everything here is at the
level of the principal symbol, in Euclidean signature. It is exploratory and not refereed. Nothing in the paper, in
`restatement_paper/` or in the canon files has been changed.*

## Files and verification

| file | contents |
|---|---|
| `matter_window_checks.py` | one script with sections M0–M3: `python matter_window_checks.py [M0 M1 M2 M3]` |
| `matter_window_checks_log.txt` | full run: **73/73 checks pass** (M0 9, M1 40, M2 18, M3 6), 427 s |
| `literature_report.txt` | delegated literature search, 282 lines. I spot-checked its two load-bearing claims against the arXiv HTML (§5); items it marks [NV], [ABSTRACT-ONLY] or [NOT READ] are second-hand |

Each check carries a method tag:
- `[symbolic]`: sympy identities in symbolic variables.
- `[exact]`: exact rational arithmetic.
- `[exact, sampled]`: the exact verdict of the LMS rule at rational grid points. It is obtained from the characteristic polynomial of the full operator L, gauge modes included, by the Routh–Hurwitz test, and compared with the analytic window.
- `[numerical]`: floating point, with the tolerance stated.

Every algebraic claim is checked in n = 3, 4 and 5, at generic wave covectors. The covariant symbols are checked from
the covariant actions by plane-wave averaging. For n = 5 this is done at rational points, not symbolically.

## Summary

| question | answer | status |
|---|---|---|
| Does Theorem B extend to matter? | **Yes, wave by wave.** The LMS rule converges at k iff (a) the metric is positive on the pure-gauge plane, and (b) every generalised eigenvalue of the pencil (gauge-invariant action S_k, Schur complement R_k of the full field-space metric over the gauge plane) has positive real part. (b) is equivalent to a **G-orthogonal split** of the slice on which S and R are both negative on one part and both positive on the other. | proved; checked (M0) |
| Einstein + scalar, ξRφ², metric G_λ + 2β φ tr h + c φ² | Explicit window: λ > −1 together with **W1** (exactly one negative direction) and **W2** (an alignment inequality). The pure-gravity window (−1, −1/n) is recovered when the metric's trace–scalar mixing is close to the action's. Strong misalignment both cuts into (−1, −1/n) and opens λ > −1/n. **The lower end −1 is matter-independent; the upper end is not fixed at all.** | proved; checked (M1) |
| Is ξ = 1/6 special? | **No**, with an Einstein term: no degeneracy and no window boundary at ξ_c. ξ enters only through F₀, K₀ and the misalignment. At ξ_c, F₀K₀ = M² for every φ₀. **ξ_c is special only without an Einstein term** (Weyl-compensator gravity). There Weyl invariance removes one direction, the LMS conjecture becomes exact, and the window moves to λ > −1/n: the rule rotates the compensator. | proved; checked (M1.11, M1.13) |
| Einstein–Maxwell | No ultralocal U(1)-invariant metric mixes h and A, and background fields mix them only below principal order. **Window = (−1, −1/n) × {e > 0} = the LMS premise.** | proved; checked (M2) |
| Programme scalars (1,2,2), (10,1,3), (6,1,1) | Only the h₀-fixed scalar directions can mix with the conformal mode: 2 of the 80 at the PS → SM stage, 6 with the electroweak VEV. With no trace–scalar mixing, the window is the pure-gravity one for any positive matter metric and any VEVs. The spectral action's ξ = 1/6 and the VEVs shift nothing measurably: K₀ − 1 ≤ 3·10⁻⁶. | checked (M3) |
| LMS's matter conjecture (2310.08555, §5) | **True for Einstein–Maxwell. For Einstein–scalar it is necessary but not sufficient.** It needs the alignment condition, which holds automatically for metrics block-diagonal in the Jordan or Einstein frame with positive scalar norm. Correct form: "one negative direction, positive gauge block, and the negative direction is gravitational", made precise by the split in (b). | verdict, symbol level (§6) |
| Literature | The per-wave/Schur-complement criterion, the scalar window and any test of the conjecture are **not found**. The LMS rule has been applied with matter only twice, both times with block-diagonal metrics. Trace–scalar metric blocks exist only in one-loop and frame-covariance work. | §5 |

---

## 1. The per-wave rule with arbitrary gauge directions

**Setting.** At a point of a Euclidean saddle and a real wave covector k:
- the field-space fibre is V_tot = Sym²T* ⊕ M, with M the matter fibre;
- G is an ultralocal, nondegenerate field-space metric on V_tot;
- 𝒩_k ⊂ V_tot is the leading-order gauge plane. For diffeomorphisms it is {(k⊙ξ, 0)}; a U(1) adds (0, kθ);
- S_k is the principal symbol of the second variation of the Euclidean action. It is gauge invariant: S_k(𝒩_k, ·) = 0.

The LMS operator is L = G⁻¹(S_k + K), with K(x, x) = |W^{1/2}·G(𝒩_k, x)|² for a positive weight W on the gauge
parameters. The rule calls the wave stable iff every eigenvalue of L has Re > 0 (LMS §2.2: "regardless of the sign of
their norm").

**Theorem M.** Assume G|𝒩_k is nondegenerate, and let R_k be the Schur complement of G over 𝒩_k. R_k is the restriction
of G to the G-orthogonal slice 𝒲_k = 𝒩_k^⊥, carried to V_tot/𝒩_k.
1. **(a) Block structure.** L preserves 𝒩_k and 𝒲_k. On 𝒩_k its spectrum is that of W·(G|𝒩_k); on 𝒲_k it is that of
   R_k⁻¹S_k. So charpoly(L) = charpoly(W G|𝒩_k) · charpoly(R_k⁻¹S_k) (M0.1).
2. **(b) The rule.** The wave is stable iff G|𝒩_k > 0 and spec(R_k⁻¹S_k) ⊂ {Re > 0}. By Sylvester, the gauge eigenvalues
   have the signs of the inertia of G|𝒩_k for any W > 0.
3. **(c) Inertia.** inertia(G) = inertia(G|𝒩_k) + inertia(R_k) (M0.2). So LMS's §5 premise ("precisely one negative
   eigenvalue" of G, plus a positive metric on the pure-gauge directions) is equivalent to: G|𝒩_k > 0 and R_k has
   exactly one negative direction.
4. **(d) The split.** Suppose 𝒲_k = V₋ ⊕ V₊ with V₋ ⟂_R V₊, R < 0 on V₋ and R > 0 on V₊. If S < 0 on V₋ and S > 0 on V₊,
   then spec(R⁻¹S) ⊂ {Re > 0}, whatever the cross terms of S between V₋ and V₊ (M0.3). Conversely, a diagonalisable
   pencil with spectrum in {Re > 0} has such a split, built from its eigenvectors (M0.3′). LMS assume diagonalisability.
5. **(e) Consequences.**
   - Convergence forces inertia(R_k) = inertia(S_k|𝒲). For healthy matter S has exactly one negative direction on the
     slice, the gauge-invariant conformal mode. So **the LMS premise is necessary**.
   - **Multiplicity one.** If every k-isotypic block (under the O(n−1) fixing k) occurs once, then S and R are
     proportional on each block (Schur). The rule then holds iff S and R have the same sign on every block.
     - R is positive on every block other than the k-singlet: the DeWitt traceless part, any positive matter block such
       as the photon.
     - So the rule is exactly the premise in that case. This covers pure gravity, Einstein–Maxwell and the Weyl
       compensator.
   - The k-singlet occurs once for pure gravity and for Einstein–Maxwell, and twice, (τ, φ), for Einstein–scalar. M0.4
     counts the invariant forms: 2, 3 and 4. For scalars the premise is not enough, and the split condition in (d) is
     what must be added.

*Proof.*
- (a) S kills 𝒩_k and K kills 𝒲_k. For x ∈ 𝒲_k, G(G⁻¹Sx, n) = S(x, n) = 0. On 𝒩_k, L(Pξ) = P(W B ξ) with B = PᵀGP.
- (c) Haynsworth additivity.
- (d) Take an R-orthonormal basis adapted to V₋ ⊕ V₊, so that R = diag(−1, 1). Then R⁻¹S = diag(−S₋₋, S₊₊) + [[0, −S₋₊],[S₋₊ᵀ, 0]],
  a positive-definite part plus an antisymmetric part. For R⁻¹Sv = ωv, Re ω |v|² = v* diag(−S₋₋, S₊₊) v > 0.
- (d), converse. Real eigenvectors are sorted by the sign of their norm. A complex pair a ± ib spans a plane; in the
  real basis of that plane that diagonalises R, S(x, x) = a R(x, x) and S(y, y) = a R(y, y).
- Distinct eigenblocks are R- and S-orthogonal. ∎

**Remark (slice dependence).** Rotating a whole matter field, x = iy, flips the signs of both S and G on that block.
- R⁻¹S, and with it the verdict of (b), is unchanged.
- LMS's counts change.
- Example: Kolanowski–Marolf–Rakic–Rangamani–Turiaci (2409.16248, §2.3.1, eqs. 85–88) put all Maxwell fluctuations on
  a = iā because the electric background is imaginary. In ā their norm h̃h − ā·ā has 1 + n negative directions and
  negative-norm U(1) gauge modes, so LMS's counts fail. But R⁻¹S is the same as in the variables a, so criterion (b)
  gives the same verdict in both.
- So the §5 premise presumes that the matter action is positive on the chosen real slice. Criterion (b) needs no such
  presumption.

---

## 2. Einstein + scalar with non-minimal coupling

**2.1 Symbol.**
- The Euclidean action is S_E = ∫√g [−½F(φ)R + ½Z(∂φ)² + U(φ)], at (g, φ₀), with F₀ = F(φ₀) and J = −½F′(φ₀). For
  F = M² − ξφ², J = ξφ₀. Healthy matter means F₀ > 0 and Z > 0.
- Plane-wave averaging of the covariant action gives (M1.1)

  S_k(h, p) = −(F₀/4) Q_k(h) + J p (⟨k,k⟩ tr h − h(k,k)) + (Z/2)⟨k,k⟩ p².

  Here Q_k is the paper's Fierz–Pauli symbol. F₀ = 2 is the paper's normalisation S = −½Q_k.
- ⟨k,k⟩t − h(k,k) = ⟨k,k⟩τ is the symbol of the linearised scalar curvature, with τ = tr(γ⁻¹s) the k-transverse
  trace, i.e. the gauge-invariant conformal mode. **The scalar couples at principal order only to the conformal mode,
  and only through ξRφ².**
- Background gradients and curvature (∂φ̄, R̄) mix h and φ with at most one derivative, so below principal order.
  Hence the principal symbol at a point depends only on the values φ̄(x), and **the window is a pointwise condition
  along the saddle**, with β(φ̄), c(φ̄), F(φ̄), J(φ̄) evaluated there.

**2.2 Metric.** G(h, p) = G_λ(h, h) + 2β p tr h + c p².
- This is the most general ultralocal O(n)-invariant form, up to a positive overall factor: Sym² = trace ⊕ traceless,
  so p can only pair with tr h.
- The overall factor must be positive, otherwise the gravitons are rotated. β and c may depend on φ̄.

**2.3 Schur complement and pencil** (M1.2–M1.4).
- The gauge block is G_λ(k⊙ξ, k⊙η). It is **matter-free** and positive iff λ > −1.
- The Schur complement is

  R_k(s, p) = tr(γ⁻¹sγ⁻¹s) + (λ/(1+λ)) τ² + (2β/(1+λ)) p τ + (c − β²/(1+λ)) p².

- **k-traceless block:** generalised eigenvalue F₀⟨k,k⟩/8, with multiplicity n(n−1)/2 − 1. It is unchanged by matter.
- **Singlet block** in (τ, p), with s = τγ/(n−1):

  S = ⟨k,k⟩ [[−(F₀/8)(n−2)/(n−1), J/2], [J/2, Z/2]],  R = [[(1+nλ)/((n−1)(1+λ)), β/(1+λ)], [β/(1+λ), c − β²/(1+λ)]].

- det S = −(n−2)F₀K₀⟨k,k⟩²/(16(n−1)), with **K₀ = Z + 4(n−1)J²/((n−2)F₀)**, the Einstein-frame kinetic coefficient of
  the scalar. det S < 0 for healthy matter: the conformal-factor problem survives the coupling.

**2.4 The window** (M1.5). For healthy matter the per-wave rule converges iff
- λ > −1;
- **W1:** (1+nλ) c < n β². This is det R < 0, i.e. G has exactly one negative direction;
- **W2:** 4Z(1+nλ) + (n−2)F₀(β² − (1+λ)c) < 8(n−1) β J. This is tr(R⁻¹S) > 0.

In the variables of the brief, J = ξφ₀ and F₀ = M² − ξφ₀² (with ξφ₀² < M²), so W2 reads
4Z(1+nλ) + (n−2)(M² − ξφ₀²)(β² − (1+λ)c) < 8(n−1)ξφ₀β.

**At the paper's value λ = −½** (directly from W1 and W2, sympy-verified):

c > max( −2nβ²/(n−2),  2β² − 4Z/F₀ − 16(n−1)βJ/((n−2)F₀) ).

- With no mixing this is c > 0.
- With J = 0 a positive scalar norm is not enough: the second bound fails once β² > c/2 + 2Z/F₀. Counterexample (a) of
  §2.8 has c = 1, F₀ = 2, β = 2.
- The isotropic point of §2.6 clears the second bound by exactly 8K₀/F₀.

**Checks.**
- The exact rule on the full operator L, gauge modes included, agrees with λ > −1 ∧ W1 ∧ W2 at all 525 grid points
  (λ × β × c × J), in each of n = 3, 4, 5 (M1.8).
- With β = J = 0 the singlet eigenvalues are (F₀/8)ρ⟨k,k⟩ and Z⟨k,k⟩/(2c), where ρ = (2−n)(1+λ)/(1+nλ) is Theorem
  B's ratio (M1.7).

**2.5 Invariant form and the regions** (M1.6).
- Change variables by the linearised Einstein-frame map h_E = h + a_S p g, a_S = −4J/((n−2)F₀). This map fixes the
  gauge plane, removes the action's (τ, p) cross term, and gives the scalar the coefficient K₀/2.
- Define:
  - δ = β/(1+nλ) − a_S, the misalignment between the metric's trace–scalar mixing and the action's;
  - c_E = c − nβ²/(1+nλ), the norm of the scalar once G is block-diagonalised. It is frame-invariant, because
    det G_{(t,p)} is.
- Normalise: ĉ = F₀c_E/(4K₀) and d̂ = (n−1)(n−2)F₀δ²/(4K₀). Then

  **W1 ⟺ (1+nλ) ĉ < 0,  W2 ⟺ (1+nλ)(1 − d̂) < (n−2)(1+λ) ĉ.**

- **Region I, −1 < λ < −1/n:** ĉ > max(0, |1+nλ|(d̂ − 1)/((n−2)(1+λ))). For small misalignment (d̂ ≤ 1) this is just
  ĉ > 0. For d̂ > 1 the window closes as λ → −1.
- **Region II, λ > −1/n:** d̂ > 1 and −(1+nλ)(d̂ − 1)/((n−2)(1+λ)) < ĉ < 0. G_λ is positive here, and G's single
  negative direction is a trace–scalar mixture that the rule rotates.
- **λ = −1/n:** allowed when β ≠ 0.
- **Consequences** (M1.10d):
  - With matter, the rule can be made to converge at every λ > −1. An explicit metric is shown up to λ = 10.
  - For λ < −1 nothing helps, because the gauge block is matter-free.
  - **The window's lower end is universal. Its upper end −1/n holds only for d̂ ≤ 1.**

**2.6 Natural metrics.**
- **Jordan block-diagonal** (β = 0): the per-wave window is (−1, −1/n) × {c > 0}, for every ξ and φ₀ (M1.11a). Here
  d̂ = 1 − Z/K₀ < 1 identically. This is the structure LMS use in 2510.01325 App. C (minimal coupling, λ = −½, c = 1).
  *This is a symbol-level statement only.* On constant-scalar AdS cavities, the follow-up
  `../matter_window_ir_2026-10-15/NOTE.md` finds that this family over-counts once the Einstein-frame scalar norm
  C = c − n|1+nλ|a_S² is negative and a cavity level lies low enough. That is the infrared condition K_IR ≤ 0 there.
- **Einstein block-diagonal** (δ = 0, i.e. the pull-back of G_λ ⊕ c_E dφ²): the window is (−1, −1/n) × {c_E > 0}.
- **The isotropic (closure) point** (M1.12). The pencil is isotropic, all slice eigenvalues equal to F₀⟨k,k⟩/8, iff

  (λ, β, c) = (−½, 2J/F₀, 4Z/F₀ + 8J²/F₀²).

  At this point:
  - the G-orthogonal gauge is ∇^μh_μν − ½∂_ν h − (F′/F)∂_ν δφ = 0, with minimal ghost 2⟨k,k⟩;
  - S + (F₀/16)|F|² = (F₀⟨k,k⟩/8) G;
  - G is the pull-back of the Einstein-frame G_{−1/2} ⊕ (4K₀/F₀) dφ², i.e. the frame-covariant kinetic metric of
    scalar–tensor theory. It has ĉ = 1 and d̂ = 0.

  This is the matter form of "ρ = 1 ⟺ λ = −½". The gauge has the F′/F structure of Steinwachs–Kamenshchik's
  generalised de Donder gauge (1101.5047, eq. 20, per the literature report). The isotropy statement is new.
- **Frame covariance.** The per-wave verdict is invariant under any ultralocal field redefinition that maps gauge
  directions to gauge directions, provided G transforms as a tensor (S does at a stationary point). Jordan and Einstein
  frames give the same window when the metric is carried along.

**2.7 Conformal coupling.**
- With an Einstein term (M² > 0), **ξ_c = (n−2)/(4(n−1)) is not special.**
  - ξ enters only through F₀, K₀ and δ, all smooth at ξ_c.
  - For both block-diagonal families the window does not involve ξ at all.
  - For general (β, c) the W2 boundary in ξ is at ξ* = [4Z(1+nλ) + (n−2)M²(β² − (1+λ)c)] / [(n−2)φ₀²(β² − (1+λ)c) + 8(n−1)φ₀β],
    generically ≠ ξ_c. In the samples the verdict is the same on both sides of ξ_c (M1.11b).
  - What does hold: F₀K₀ = M² − ξ(1 − ξ/ξ_c)φ₀², which equals M² at ξ_c for every φ₀. So the determinant of the
    gauge-invariant (τ, p) action does not depend on the background scalar, and does not vanish even where F₀ ≤ 0.
    There, though, the gravitons have negative action and the traceless block fails.
- Without an Einstein term (M = 0), **ξ_c is the unique coupling at which the (τ, p) action degenerates for every φ₀.**
  - The reason is Weyl invariance. The Weyl direction W = (2g, −(n−2)χ₀/2) is a null direction of S (M1.13).
  - With a positive Planck mass this is the compensator form of GR, S_E = −∫√g[½ξ_cχ²R + ½(∂χ)²] (Z = −1; 't Hooft
    1009.0669).
  - Taking diffeomorphisms + Weyl as gauge directions, the physical k-singlet sector is one-dimensional. **The LMS
    premise is then equivalent to convergence:** 125–128 sampled points per n, all agreeing.
  - Closed form, with u = βp_W, v = cp_W² and p_W = −(n−2)χ₀/2 (M1.13b):

    λ > −1,  u² < 4(n−1)(1 + nλ + u) + (1+λ)v,  (1+nλ)v < nu².

  - With no mixing and the compensator's own negative norm, −4(n−1)(1+nλ)/(1+λ) < v < 0, **the window is λ > −1/n**.
    The rule then rotates the compensator, not the conformal factor of g, as in 't Hooft's ω = 1 + iα.
  - So the λ-window is a property of the variables: in this formulation of the same theory it is the complement of
    (−1, −1/n).

**2.8 Counterexamples to the conjecture as stated** (M1.9, M1.10, exact, n = 3, 4, 5, F₀ = 2, Z = 1).
- **(a)** λ = −½, β = 2, c = 1, J = 0, inside the pure-gravity window with a positive scalar norm. The premise holds
  (one negative direction, positive gauge block) but the rule diverges: W2 fails, because β² = 4 > 3/2. With W1
  holding and W2 failing, det(R⁻¹S) > 0 and tr(R⁻¹S) < 0, so both singlet eigenvalues have negative real part. No
  G-orthogonal split puts the action's negative direction on the rotated side.
- **(b)** λ = 0, β = 0, c = −1, J = ½. The premise holds with the negative direction in the scalar; the conformal mode
  is not rotated and the rule diverges.
- **(c)** λ = 0 (n = 4: β = 1, c = 3), outside the pure-gravity window. The rule converges.
- **On the grid:**
  - "stable without the premise" never occurs;
  - "premise without stability" occurs at 206, 218 and 224 of the 525 points (n = 3, 4, 5);
  - of those, 48, 52 and 55 have c > 0 and −1 < λ < −1/n, i.e. they fail through mixing alone.

---

## 3. Einstein–Maxwell

- **The metric is fixed.**
  - There is no so(n)-invariant pairing Sym²T* × T* → ℝ for n = 3, 4, 5 (M2.1, exact).
  - An ultralocal U(1)-invariant metric cannot depend on A, since a gauge transformation shifts A(x) arbitrarily. So it
    cannot depend on F̄ either.
  - The family is therefore G_λ ⊕ e g⁻¹, up to scale (M2.1: 2 + 1 invariant forms).
  - Even an F̄-dependent metric cannot mix h and a in even n: h and a carry three indices, each F̄ adds two and ε adds
    n, so a full contraction needs n odd. In odd n only ε-terms could mix them. (This is an index count, not checked.)
- **The symbol.**
  - It is −(F₀/4)Q_k + (e_M/2)(⟨k,k⟩|a|² − ⟨k,a⟩²) (M2.2).
  - A constant background F̄ ≠ 0 mixes h and a only at first order in k (M2.6). This is the FFh coupling of
    Monteiro–Santos (0812.1767): real, but infrared.
  - So the principal symbol is block diagonal on every background.
- **The pencil** (M2.3, M2.4). The gauge plane {(k⊙ξ, 0), (0, kθ)} has dimension n + 1. The Schur complement is
  R_k ⊕ e|a_⊥|², with eigenvalues F₀⟨k,k⟩/8 (traceless), ρF₀⟨k,k⟩/8 (trace) and e_M⟨k,k⟩/(2e) (photon, multiplicity
  n − 1). The photon slice is the vector representation of O(n−1), which Sym²(ker k) does not contain. So nothing can
  mix with the conformal mode.
- **Window = (−1, −1/n) × {e > 0} = the LMS premise = the exact rule** on a (λ, e) grid, n = 3, 4, 5 (M2.5).
- **The conjecture holds for Einstein–Maxwell at the symbol level**, trivially: it reduces to pure gravity.
- What makes charged saddles harder lies elsewhere: electric versus magnetic backgrounds, ensembles, and the FFh mixing
  in the s-wave. All of it is infrared, and the slice remark of §1 applies to electric backgrounds.

---

## 4. The programme's scalars as a field-space-metric question (n = 4)

**Content.**
- The scalar fibre of the record's Pati–Salam model is (10,1,3)_ℂ ⊕ (1,2,2)_ℂ ⊕ (6,1,1)_ℂ, 60 + 8 + 12 = 80 real
  (`spectral_route_2026-09/notes/fst_result.md`, `spectral_route_2026-09/DYNAMICAL_MODEL_2026-09-18.md`).
- The spectral action gives conformal coupling, ξ = 1/6, at the relevant heat order
  (`audits/FIVE_TASK_CONSTRUCTION_RESULTS_2026-09-07.md`).

**Results** (M3, exact):
- **Invariant metrics.** (10,1,3)_ℂ is of complex type and carries one invariant metric. (1,2,2)_ℂ and (6,1,1)_ℂ are
  each two copies of a real irreducible, so each carries a 2 × 2 symmetric matrix of norms: 3 parameters (M3.3).
  Different irreducibles cannot mix.
- **Which directions can touch the conformal mode.** At a vacuum Φ₀ with stabiliser h₀, equivariance puts the
  coupling J = ξΦ₀ and any equivariant trace–scalar mixing B(Φ₀) in the fixed subspace W^{h₀}. Every other direction
  decouples from τ and needs only a positive norm.
  - PS → SM stage (Δ₀ = ν_Rν_R only): dim h₀ = 12 (su(3) ⊕ su(2)_L ⊕ u(1)), dim W^{h₀} = **2**, the radial and phase
    directions of Δ₀.
  - With the electroweak VEV, diag(v₁, v₂) in (1,2,2), for both v₁ ≠ v₂ and v₁ = v₂: dim h₀ = 9, dim W^{h₀} = **6**,
    adding the four neutral bidoublet directions.
- **No trace–scalar mixing (B = 0).** The rule converges exactly for −1 < λ < −1/4, for any positive matter metric
  and any VEVs. This follows from the split of §1(d), with τ the only R-negative direction, and was checked with both
  VEVs at sizeable values (M3.4a).
- **Mixing along the (10,1,3) VEV.** The exact rule equals the single-field window with (β, c, J) = (B_R, c_R, ξv_R),
  together with c_R > 0 for the phase direction: 123/123 grid points (M3.4b). Premise-without-convergence points occur
  here as well.
- **Hierarchy.** For v_R = 10¹³–10¹⁶ GeV:
  - K₀ − 1 = 3·10⁻¹² to 3·10⁻⁶;
  - |a_S| M̄ = 1.4·10⁻⁶ to 1.4·10⁻³, against the threshold 2/√6 ≈ 0.82 at which misalignment can move the window (M3.5).
  - **So the programme's conformal coupling and VEVs cannot move the window.** Only a Planck-size metric mixing,
    |β| M̄ ≳ 0.8 |1 + 4λ|, or a negative matter norm can.
- **The "fibre-tangent" design.** In the design of `spectral_route_2026-09/notes/design_report.md` (l. 61), the
  bidoublet would inherit negative norm from G_λ. The §5 premise then fails: 1 + 4 negative directions. By §1(b) the
  rule could still converge, but only if the bidoublet's action were negative on the same slice, i.e. a ghost Higgs
  that is Wick-rotated. That is the record's "way out (i)", which the report itself expected to be unacceptable for a
  charged propagating scalar.

---

## 5. Literature status

Source: `literature_report.txt`. I re-read the two load-bearing claims myself in the arXiv HTML.
- **Liu–Marolf–Santos 2510.01325, App. C (eq. C.2):** the rule with the DeWitt-1 metric plus a plain scalar block
  ψ·ψ. There is no tr h–scalar term, P†P is "manifestly positive" (C.10), and they find a single negative mode,
  agreeing with their §5. Minimal coupling only. **Confirmed.**
- **Kolanowski–Marolf–Rakic–Rangamani–Turiaci 2409.16248, §2.3.1, eqs. 85–88:** norm h̃h + a·a, block diagonal. With
  a = iā (because the electric background is imaginary) the norm becomes h̃h − ā·ā; the h–a mixing appears in the
  action only. **Confirmed.**

The other findings come from the report (marked there):
- **Not found anywhere:**
  - a per-wave or Schur-complement contour criterion;
  - any test of the LMS §5 conjecture: none of the 18 INSPIRE citers of LMS, nor of the 23 of 2202.11786;
  - any scan of α with matter;
  - any claim that ξ = 1/6 is special for a rule-of-thumb window.
- **Same operator, block-diagonal metric:** De Biasio–Freigang–Lüst–Wiseman 2210.14705 (Einstein–Maxwell gradient
  flow, α = −1 ⊕ (4/τ)g).
- **Trace–scalar metric blocks:** in one-loop and frame-covariance work, never for contours.
  - Finn–Karamitsos–Pilaftsis 1910.06661, grand metric VIII.6;
  - Steinwachs–Kamenshchik 1101.5047, eqs. 20–21;
  - Falls–Herrero-Valea 1812.08187, eq. 47;
  - Karamitsos–Muntz 2512.07929, eq. 33, the only one that calls the (ω, φ) metric "Lorentzian" and links it to the
    conformal factor problem.
- **Conformal factor with matter by reduction**, with no field-space metric:
  - Kol hep-th/0608001: pure gravity;
  - Monteiro–Santos 0812.1767: Einstein–Maxwell, Kol's method via a KK lift, magnetic RN, s-wave;
  - Marolf–Santos 2101.08875 §3: "it is no longer obvious that the conformal factor is the right variable to Wick rotate".
- **CDL and wormhole literature** (Khvedelidze–Lavrelashvili–Tanaka gr-qc/0001041, Gratton–Turok hep-th/0008235,
  Lee–Weinberg 1408.6547, and others): once the constraints are imposed, the wrong-sign kinetic term survives only in
  the O(4)-symmetric (l = 0) sector. It is an infrared effect, invisible to the per-wave symbol and consistent with it.
- **Ivo 2509.18651:** metric and scalar decouple at high energy for minimal coupling. The ξRφ² case is not treated.
- **'t Hooft 1009.0669 and 1011.0061:** the conformal factor as a wrong-sign conformally coupled scalar, rotated;
  conformal matter does not participate. This is the closest antecedent of §2.7's compensator statement.

**What is new here.**
1. Theorem M with the split criterion. This is the per-wave form of the rule for any matter and gauge content.
2. The explicit Einstein–scalar window for the general ultralocal metric (λ, β, c) with non-minimal coupling, and its
   invariant form (ĉ, d̂).
3. Counterexamples to LMS's §5 conjecture, its corrected form, and the multiplicity-one explanation of when it is
   exact: pure gravity, Maxwell, the compensator form.
4. ξ_c is not special with an Einstein term. In the compensator form the conjecture becomes exact and the window moves
   to λ > −1/n.
5. The isotropic point with matter is the frame-covariant kinetic metric. The metric is known (Steinwachs–Kamenshchik,
   Falls–Herrero-Valea, Finn–Karamitsos–Pilaftsis); its role as the unique isotropic point of the LMS pencil is new.
6. The programme's fixed-subspace reduction.

**Known, or implicit before:** the principal-order decoupling for minimal coupling and for Maxwell; the block-diagonal
applications; the frame-covariant metrics; the infrared nature of the CDL l = 0 problem.

---

## 6. Verdict on the LMS matter conjecture

At the level of the principal symbol, which is the ultraviolet and necessary half (Corollary 6.4 of the paper with
matter added):
- **Einstein–Maxwell: true.** The ultralocal U(1)-invariant metrics are exactly G_λ ⊕ e g⁻¹. Rule ⟺ premise ⟺
  (−1 < λ < −1/n, e > 0).
- **Einstein–scalar: false as stated.**
  - The premise (one negative direction, positive gauge block) is necessary but not sufficient.
  - Failures fill open regions of the metric family:
    - inside the pure-gravity window, once the trace–scalar mixing passes the threshold (d̂ > 1) and the scalar norm ĉ
      is positive but below |1+nλ|(d̂ − 1)/((n−2)(1+λ));
    - for λ > −1/n, where the premise means ĉ < 0, whenever d̂ ≤ 1 or ĉ ≤ −(1+nλ)(d̂ − 1)/((n−2)(1+λ)).
  - Conversely, with mixing the rule converges at λ outside (−1, −1/n), indeed at any λ > −1.
- **Corrected conjecture** (exact per wave, Theorem M(b, d)): the metric has one negative direction, it is positive
  on the pure-gauge directions, and **the negative direction is gravitational**. That is, it can be chosen
  action-negative, with an action-positive G-orthogonal complement in the slice.
  - For Einstein–scalar this is W2.
  - It holds automatically for metrics block-diagonal in the Jordan or Einstein frame with positive scalar norm, and at
    the isotropic point.
  - It is exactly the premise when every k-isotypic block occurs once and R is positive off the k-singlet: pure
    gravity, Maxwell and the compensator form.
- **Not tested here:** the infrared half, i.e. agreement with thermodynamics on actual saddles throughout the corrected
  window. As in pure gravity, it needs mode computations (hairy or charged AdS black holes, boson stars). The Λ > 0
  caveat of REPORT E5 (conformal-Killing gauge modes) applies with matter too.
  - Follow-up: `../matter_window_ir_2026-10-15/` (constant-scalar SAdS₄ cavities, 26/26 checks). Inside the window,
    agreement with thermodynamics also needs an infrared condition,
    K_IR = (n−2)F₀Cκ + 4(1+nλ)K₀m_E² ≤ 0. With it, every sampled in-window point agreed (548/548).
  - Hairy saddles, `../matter_window_hairy_2026-10-15/` (28/28 checks):
    - Outside the per-wave window the rule is unbounded at every saddle (1775/1775), counterexamples (a) and (b) of
      §2.8 included. This is the prediction above.
    - Inside the window only 77% of grid points agree, and no local form of K_IR decides which.
    - Metrics block-diagonal in the Einstein frame with C > 0 agree at all 19 saddles, apart from a corner near C ≈ 0.
- **Prediction.** The counterexample metrics of §2.8 should disagree with thermodynamics on every saddle. Their failure
  is in the principal symbol at every point. Turning that into unstable modes on a given saddle is the same
  semiclassical step as in Corollary 6.4, which is not carried out here.

## 7. Limits

- Principal symbol only. Infrared effects are not captured: the CDL l = 0 sector, Monteiro–Santos's FFh mixing,
  ensemble and boundary terms.
- Euclidean, real backgrounds. For complex (electric) backgrounds, the choice of real slice decides which counts LMS's
  premise refers to (§1 remark).
- Ultralocal metrics. Healthy matter (Z > 0), except in the compensator case.
- LMS's gauge-breaking term with any positive weight. The verdict does not depend on the weight.

## 8. Next steps

1. **Infrared test of the corrected conjecture.** Run an LMS-type ℓ = 0 computation for Einstein–scalar in AdS (a
   hairy black hole or boson star) over the metric family (λ, β, c), including the §2.8 counterexample metrics. The
   gauge sector is solvable as in LMS §3.2, since the gauge block is matter-free.
2. **RN-AdS, grand canonical.** Include e and the electric-slice question.
3. For the paper, optional and not done: one sentence in Remark 6.5 that the window is a statement about the variables
   (g alone). Add that with matter it becomes Theorem M, with the lower end universal, and cite the compensator flip.
