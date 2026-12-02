# Microcanonical de Sitter caps: the 15 Oct cap mismatch is an ensemble effect

*15 October 2026. Follow-up to `../lms_positive_lambda_2026-10-15/NOTE.md` §4.3. Exploratory and not refereed.
Nothing outside this folder was changed, and nothing was committed.*

> **Update, later on 15 Oct.** A follow-up, `../lms_microcanonical_constraint_2026-10-15/` (27/27 checks), revises §1.4
> and the by-product below.
> - **Only the tip mode is a constraint mode, and it is physical.** It survives smearing the area constraint,
>   Marolf–Santos's regulator, and a construction in which the period is carried by their conical T-direction alone.
>   Its closed form is μ(1+2λ) → −(n−2)f′(r_t)/r_t.
> - **The wall mode is a mode of the free-period space V**, not of the constraint.
> - **With the period carried by T alone**, black holes are LMS-stable for every α ≤ −1, so α = −1 is the upper edge
>   of a stability window rather than a special point. The "α = −1 only" statement below holds for the setup used here:
>   period free on smooth metrics, which is Marolf–Santos's smooth representative.
> - **In that T-only construction, caps and black holes agree only at α = −1**, where both have Δ_I = 0. Small caps
>   (R ≤ 0.3) keep the canonical index-neutral pair there (LMS count 2).
>
> So the robust form of this note's verdict is the index statement at α = −1: caps have Δ_I = 0 in every construction,
> against 1 in the canonical ensemble. "No LMS-negative mode at α = −1" and "caps = black holes at every α" hold in the
> setup used here.

> **Second update, later on 15 Oct.** A further follow-up, `../lms_microcanonical_representative_2026-10-15/` (18/18
> checks), revises the verdict and the update above.
> - **The tip mode's index is the DeWitt signature of the area covector**, (1+2λ)/((n−2)(1+nλ)): timelike for α > −1,
>   null at −1. It is there only when T is integrated before LMS's rotation, with MS's conical T (T-first).
> - **Laplace-last**, the inverse Laplace transform of LMS's canonical Z(β), needs no representative. In it black holes
>   have index 0 at every α in the window, and caps −1 against 0 from thermodynamics: the canonical cap mismatch
>   (0 against 1) is inherited. So this note's "ensemble effect" does not survive, and the update's α = −1 statement
>   (Δ_I = 0 in every construction) holds for T-first only.
> - **The representative is canA**, equal to Laplace-last for α < −1. This note's setup (mic) is not a representative
>   but the unreduced cone + period space, with the period counted twice. Its caps = black holes agreement rests on the
>   sign of an area response that vanishes in the continuum.

## Files

| file | contents |
|---|---|
| `lms_microcanonical_caps.py` | one script, sections D (derivation), V (black-hole validation), C (caps); `python lms_microcanonical_caps.py [D V C]`. It imports `../lms_positive_lambda_2026-10-15/lms_lambda_positive_checks.py` unchanged (its symbolic `Reduction`/`spherical_forms`, `Domain`, `Sector`, `background`, `analyze`, ...) and adds the microcanonical boundary data |
| `lms_microcanonical_caps_log.txt` | full run: **all checks pass, 18/18, in 529 s** |
| `window_scan.json` | the C4 table: counts, indices and negative modes for every (α, geometry) |

Methods are tagged in the log: `[symbolic]` (sympy), `[numerical]` (mpmath at 40 digits for the action checks;
Chebyshev collocation for the spectra, as on 15 Oct).

Sources, read from the arXiv HTML: Marolf–Santos **2202.12360** (MS; in full; eq. (4.3) also from its LaTeX source),
Marolf–Santos 2202.11786 (their canonical paper, as a cross-reference), Banihashemi–Jacobson 2204.05324 (BJ; §2, §4,
§5).

## Verdict

**Yes. The cosmological-cap mismatch of 15 Oct is an ensemble effect.** With MS's microcanonical boundary data
(horizon area fixed, wall period free), a cosmological cap behaves exactly like a black hole.

- **At α = −1.** This is MS's DeWitt-(−1) value, and the only value at which their black-hole result holds. Here
  every pure de Sitter cap has **no LMS-negative mode and Δ_I = 0**: d = 4 with R = 0.02…0.9, plus d = 5 spot checks.
  - This matches the thermodynamic expectation of 0, and it is what MS find for black holes.
  - One direction is set aside. It is DeWitt-null at this α, so its eigenvalue is infinite and LMS's rule does not
    apply to it. The corresponding black-hole direction is null there too (§1.4).
  - In the canonical ensemble the same caps have Δ_I = 0 against one thermodynamic negative mode (15 Oct; C1 here).
- **At every other α in (−7/5, −1/2).** Every cap and every black hole has **the same index, Δ_I = sign(1 + 2λ)**.
  The LMS counts also agree, up to pairs that leave the index unchanged. So once the area is fixed, no α leaves a
  mismatch specific to caps.

The 15 Oct parity mismatch therefore lives in the one direction the microcanonical ensemble freezes: the
cosmological-horizon area. For the cap this is the remnant of the Sⁿ volume mode. That fits the 15 Oct reading (§4.3)
that the reduced Brown–York action and Ivo–Maldacena–Sun's procedure I treat that mode differently.

**The price: the microcanonical rule has a defect of its own, shared by black holes and caps.** Fixing the area is a
point condition at the tip of the Euclidean cigar. In LMS's indefinite metric it brings in one extra *constraint
mode*, whose eigenvalue diverges at λ = −½.
- For α ≠ −1 the constraint mode is an ordinary LMS-negative mode, for black holes and caps alike, with
  index sign(1 + 2λ).
- At α = −1 it is DeWitt-null (μ = ±∞), and LMS's rule says nothing about it.

So **MS's microcanonical stability holds only at α = −1, and only with that null direction set aside.** MS worked
only at α = −1, and LMS (2310.08555) varied α only in the canonical ensemble. Neither reports this mode.

**The "fixed Brown–York energy density" version of the brief is not a separate problem.** Its boundary condition is
the natural boundary condition of the free-period problem. With it, black holes have exactly one negative mode in
every cavity: Allen's 1984 claim, and the reason MS fix their off-shell energy H instead.

## 0. Corrections to the brief

1. **The microcanonical MS paper is arXiv:2202.12360** ("Stability of the microcanonical ensemble in Euclidean
   quantum gravity"). 2202.11786 is their canonical companion, "The canonical ensemble reloaded". The 15 Oct engine
   already reproduces its results (V2 there).
2. **MS do not fix the Brown–York energy density.** They fix an off-shell Hamiltonian H: the bulk constraints times
   the lapse, plus the boundary term.
   - At first order, fixing H is fixing the horizon area, because δA/4G = β δH.
   - Their boundary data: c(r₊) = 0 and smoothness at the horizon; at the wall, c(r₀) = 0, the period free, and the
     de Donder condition (and its derivative).
   - Fixing the energy density is the Brown–York 1993 / BJ microcanonical action. It is treated below too (V2–V3).
3. **BJ do not say that microcanonical caps are stable.** In §2 they say the symmetry-reduced method "is not
   applicable" in the microcanonical ensemble, because each (E, R) admits only one solution of the constraints. They
   "leave unassessed" the accuracy of the saddle point. What they do show (§4.1.1) is that caps have a positive
   microcanonical temperature.
   - So the benchmark "0 negative modes" is the natural thermodynamic expectation, not a claim of theirs.
   - The reduced microcanonical action has no negative direction, and exactly one degenerate one (§1.4).
4. **MS's eq. (4.3) as printed has a wall term that is linear in the fields**, `2(d−2) r₀^{d−3}[a(r₀) + b(r₀) − r₀c′(r₀)]`
   (checked in the arXiv LaTeX), so a factor is missing. Its bracket is the one of the plain second variation B of §1.3.

## 1. The microcanonical problem

Setup as on 15 Oct (§4 there):
- the static spherical sector, h = a f dτ² + b dr²/f + c r²dΩ², in units 32πG = 1;
- LMS's gauge term; physical modes are the eigenvalues that do not move with the gauge parameter β;
- LMS count = the number of physical eigenvalues with Re μ < 0;
- index Δ_I = #(μ<0, N>0) − #(μ<0, N<0) − n₋(W).

### 1.1 One quadratic form, four ensembles

Let V be the space of smooth perturbations with:
- a = b at the horizon (no conical defect);
- c = 0 at the wall (the wall sphere is fixed);
- P†h = 0 at the wall (LMS);
- the wall period a(R) and the horizon area c(r_h) **free**.

On V take

> Q_V = Hess_bulk + W,   W = s_n (n−2) R^{n−3} f(R) a(R) [b(R) − R c′(R)].

Here Hess_bulk = 2∫√g h·E(h) is the 15 Oct form, and s_n = +1 for a wall above the region (black hole), −1 below it
(cap). Each ensemble is a codimension-one restriction of (V, Q_V):

| ensemble | extra condition | meaning |
|---|---|---|
| canonical | a(R) = 0 | period fixed (Dirichlet); W drops out, and the 15 Oct problem is reproduced exactly (V1, C1) |
| **MS microcanonical** | **c(r_h) = 0** | horizon area fixed = off-shell energy H fixed at first order; Q_V restricted is MS's β δ²H |
| Brown–York microcanonical | b(R) = R c′(R) | quasilocal energy density fixed (δk = 0); this is V's natural condition, so the spectrum is V's (V2) |
| V | none | period and area both free; Q_V is the Hessian of J = I − Eβ |

### 1.2 The wall term (D1–D3)

- **D1.** The exact second variation of EH + GHY on V is Hess_bulk + B, with B = s_n(n−2)R^{n−3} f a(a + b − Rc′).
  This is verified to 40 digits on three backgrounds: a d = 4 cap, d = 4 Schwarzschild, and a d = 5 cap.
- **D2.** The exact first variation is E_BY δβ, whatever c(r_h). The area variation drops out: this is the off-shell
  first law.
  - So J = I − Eβ is stationary on V, and its Hessian is Hess_bulk + B − E δ²β = Hess_bulk + W.
  - Here δ²β = −β a²/4, because the period goes as √g_ττ.
- **D3.** After integrating by parts, the wall form has no derivatives: it is s_n(n−2)R^{n−3} f a b. The natural
  condition for a free period is b = Rc′, i.e. δk = 0 = δE_BY. Verified symbolically for n = 4, 5 and both
  orientations.

### 1.3 W or B

On the fixed-area space the action is not stationary (δI = E δβ ≠ 0), so the plain second variation depends on the
field-space chart.
- **W** is the chart-independent constrained Hessian. It is what MS's own eq. (2.21) gives in a chart where β is
  linear.
- **B** is the plain second variation in the chart linear in g_ττ. MS's printed bracket suggests they used this.

Both were run.
- At α = −1 they agree on every count.
- Across the window they agree on every index, once the marginal mode below is counted by its sign at finite N.
- They differ only by pairs that leave the index unchanged.

### 1.4 Two special modes

**The marginal spike (W only).** With W, the lowest microcanonical mode is a boundary layer at the horizon tip. It
has μ ∝ 1/N² → 0 (V5c; for example, μ ≈ 0.58/N² for flat space with y0 = 3).
- It is the smooth shadow of an exact zero mode, "change β at fixed g̃": a conical metric, and the direction MS
  integrate out first.
- The reduced microcanonical action is degenerate along exactly this direction (its bordered Hessian has
  H⁻¹(δE, δE) = 0).
- B lifts the branch to a finite value. For black holes this is MS's "lowest mode, real and positive with positive
  norm" (V5b). For caps at α > −1 it is negative.
- Away from α = −1 it can carry the sign of the index. So it is counted by its sign (equivalently, one uses B), and it
  is also reported set aside (W′ in C4).

**The constraint mode.** In an indefinite pencil, a point constraint creates an eigenvalue whose position is set by
the DeWitt norm of the constrained direction. Here that norm is ∝ (1 + 2λ). Hence exactly one extra mode, which
diverges at α = −1:

| | α > −1 | α < −1 |
|---|---|---|
| black hole | tip mode, positive norm, μ(1+2λ)/f′(r_h) → −2 | wall mode, negative norm, μ ∝ (1+2λ)⁻² |
| cap | wall mode, positive norm, μ ∝ (1+2λ)⁻² | tip mode, negative norm, μ(1+2λ)/f′(r_c) → −2 |

Both kinds are LMS-negative, so each count is 1 and Δ_I = sign(1 + 2λ). The tip mode does not depend on the wall
position. The tip of a black hole and the tip of a cosmological horizon have f′ of opposite signs, which is why the
roles swap.

At α = −1 both directions are DeWitt-null. The discretisation shows the cap's wall direction as one negative,
positive-norm eigenvalue that grows like N⁶: −1.4·10¹² and −8.1·10¹² at N = 120 and 160 (C2b). It shows nothing for
black holes, so it sits on the α → −1⁺ side of a degenerate point. C2 sets these infinite eigenvalues aside, as MS
evidently do for black holes.

### 1.5 Numerics

- Chebyshev collocation as on 15 Oct, with N = 120. Near α = −1 and for R ≤ 0.05 the script uses N = 160–220.
- Three gauge parameters, and a match tolerance of 10⁻³. In the fixed-area space the split into slice and gauge
  converges like N⁻³ (relative β-mismatch 3·10⁻⁵, 3·10⁻⁶, 7·10⁻⁷ at N = 48, 96, 160). At the 15 Oct tolerance of
  10⁻⁶, almost no microcanonical mode passes for N ≲ 100.
- Eigenvalues with |μ| > 10⁹ are set aside and listed. Away from α = −1 they are the UV top of the spectrum: all have
  Re μ > 0, their number grows with N, and they appear in every ensemble.

A check on the point constraint. For a scalar Laplacian, a point condition at the cigar tip is invisible in H¹: in a
scalar model the constrained eigenvalues drift back to the unconstrained ones like 1/log N. Gravity is different.
- Its quadratic form has first-order terms at the tip, with coefficients ∝ f′(r_h).
- The constrained spectrum converges algebraically. For flat space at y0 = 3, the lowest pair after the spike is
  1.6722, 1.6687, 1.6678, 1.6676 (± 0.915i) at N = 24, 48, 96, 160, and the V spectrum differs from it.

## 2. Validation on Λ ≤ 0 black holes (V)

- **V1.** The canonical ensemble with the new code reproduces the 15 Oct engine (relative difference ≤ 10⁻⁸).
- **V2–V3. Brown–York ensemble.** Imposing b(R) = Rc′(R) leaves V's spectrum unchanged. Black holes then have exactly
  one negative mode, real with positive norm, in every cavity: d = 4, 5, flat and AdS, y0 = 1.2…12, at α = −1.
- **V4. Bordered-Hessian relation.** For every black hole, Δ_I(V) − Δ_I(canonical) = [C > 0]. The extremal for the
  period is the on-shell family, so Q_V⁻¹(δβ, δβ) = dβ/dE.
- **V5. MS microcanonical, at α = −1: no LMS-negative mode and Δ_I = 0.** This holds for d = 4 and 5, flat and AdS
  (y₊ = 1 and 0.3), and y0 = 1.2…12, with W and with B. **MS's result is reproduced.**
  - With B the lowest mode is real, positive and of positive norm, as in MS's Figs. 2–3 (e.g. 0.533 for flat space
    at y0 = 3).
  - With W it is the marginal spike.
- **V6. Away from α = −1, every microcanonical black hole has exactly one LMS-negative mode**, the constraint mode,
  with index sign(1 + 2λ). This holds for α = −0.6, −0.8, −0.9, −0.97, −1.03, −1.1, −1.3, in flat cavities
  (y0 = 3, 6) and AdS cavities (y0 = 4, 6).
  - For α > −1 it is the tip mode, with μ(1+2λ)/f′(r_h) = −2.02 (flat) and −2.05 (AdS) at α = −0.9.
  - Further from −1 the fit drifts (−1.89 for flat space at α = −0.6).

## 3. Caps (C), d = 4, pure de Sitter (r_c = 1)

### 3.1 Canonical (C1)

The 15 Oct table is reproduced: LMS count 2 for R ≤ 0.5 and 0 beyond, with Δ_I = 0 everywhere, against 1 from
thermodynamics.

### 3.2 Microcanonical at α = −1 (C2, C2b)

| R | 0.02 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 | 0.6 | 0.7 | 0.8 | 0.9 |
|---|---|---|---|---|---|---|---|---|---|---|
| canonical: LMS count / Δ_I | 2/0 | 2/0 | 2/0 | 2/0 | 2/0 | 2/0 | 0/0 | 0/0 | 0/0 | 0/0 |
| canonical thermodynamics | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| **microcanonical (W and B): LMS count / Δ_I** | **0/0** | **0/0** | **0/0** | **0/0** | **0/0** | **0/0** | **0/0** | **0/0** | **0/0** | **0/0** |
| microcanonical thermodynamics | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

- The lowest microcanonical modes are complex with positive real part. Examples: 13.47 ± 7.66i (W) and
  1.78 ± 4.22i (B) at R = 0.1.
- With W there is also the marginal spike. At α = −1 its μ is positive (0.0008–0.003), with negative norm.
- The DeWitt-null wall direction is set aside (C2b). It grows like N⁶: the ratio between N = 160 and N = 120 is 5.61
  at R = 0.3 and 5.56 at R = 0.9, against (4/3)⁶ = 5.62. No such eigenvalue appears for the black holes.

### 3.3 Next to α = −1 (C3)

At α = −1 ± 0.01 and ± 0.03, caps (R = 0.05, 0.3, 0.6, 0.9) and black holes (flat and AdS, y0 = 3) each have exactly
one LMS-negative mode. Its kind (tip or wall) and side follow the table of §1.4.
- **Cap tip mode:** μ = −398.3 at α = −1.01 and −131.7 at α = −1.03, the same at every R. So
  μ(1+2λ)/f′(r_c) = −1.99 and −1.97.
- **Black-hole tip modes:** μ(1+2λ)/f′(r_h) = −2.00 to −2.02.
- **Wall modes:** they grow like (1+2λ)⁻². Examples: μ(1+2λ)² ≈ −40 for the cap at R = 0.3, and ≈ −0.30 for the
  flat black hole at y0 = 3.

### 3.4 The window (C4)

The scan covers α = −1.38 … −0.52 (12 values), caps at R = 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, flat black holes at
y0 = 1.2, 2, 3, 6, and AdS (y₊ = 1) black holes at y0 = 1.5, 2, 4.
- With B, and with W when the spike is counted by its sign, **Δ_I = sign(1 + 2λ) for every cap and every black hole**,
  with 0/0 everywhere at α = −1.
- The LMS count exceeds |Δ_I| only by pairs that leave the index unchanged (count 3 instead of 1): a complex pair with
  Re μ < 0, or a pair of opposite-norm modes. They occur:
  - in caps at α ≥ −0.8 with R ≤ 0.7 (with W), or at α ≥ −0.7 with R ≤ 0.5 (with B);
  - in two small black-hole cavities with W only: flat space at y0 = 2 for α = −1.38, and at y0 = 1.2 for α = −1.1.
- With the spike set aside (W′), the same pattern holds for |α + 1| ≤ 0.05. Further out W′ gives 0/0 or 2/0 where W and
  B give 1/±1 or 3/±1, in two places:
  - caps for α ≥ −0.9: R = 0.9 at α = −0.9, R ≥ 0.7 at −0.8, R ≥ 0.5 at −0.7, and every R at −0.6 and −0.52;
  - the smallest black-hole cavities for α ≤ −1.1.

  There the marginal spike is what carries the sign. The full table is in the log and in `window_scan.json`.

### 3.5 d = 5 (C5)

At α = −1, caps (R = 0.05…0.9) and black holes (flat and AdS) have no LMS-negative mode and Δ_I = 0.

## 4. Reading

The 15 Oct mismatch is confined to the canonical ensemble.
- In the canonical ensemble, the field theory (procedure I) gives the cap Δ_I = 0. The reduced Brown–York action gives
  one negative mode, from the negative heat capacity.
- Fixing the cosmological-horizon area removes exactly that disagreement. In the microcanonical ensemble, caps and
  black holes are indistinguishable at every α. At α = −1 both agree with thermodynamics.

This supports the 15 Oct reading. The canonical disagreement is about how the cap's volume mode is treated, and the
microcanonical ensemble freezes that mode, because it changes the horizon area.

**One structural point.** Thermodynamically the change of ensemble is a Legendre transform. In the field theory it is
a codimension-one restriction of the single form Q_V, and the bordered-Hessian relation (V4) controls the step from
canonical to V. The step from V to the microcanonical ensemble is *not* fixed by thermodynamics: in the reduced model,
Q⁻¹(δA, δA) = 0 exactly. That is where the marginal spike and the constraint mode come from.

## 5. Status

**New:**
- The microcanonical LMS analysis of cosmological caps.
- The unified treatment: one form Q_V and four ensembles. It includes the derived wall term W, the off-shell first law
  as a check (D2), and the identification of the Brown–York condition as V's natural boundary condition (D3, V2).
- The constraint mode. It shows that MS's microcanonical stability is special to α = −1, where the mode is DeWitt-null.
- The marginal spike as the field-theory form of the degenerate β direction of the reduced microcanonical action.

**Known:**
- MS's α = −1 black-hole result, reproduced here (V5).
- The instability of the Brown–York microcanonical ensemble for black holes (Allen 1984, as cited by MS).
- The canonical cap results of 15 Oct.

**Caveats:**
- **The l = 1 sector is unchanged by the ensemble.** MS: modes with angular momentum keep the canonical boundary data,
  and δA = 0 holds automatically for l ≥ 1. So the 15 Oct results A1–A4 still apply.
  - The obstruction from the conformal Killing vectors gives LMS-negative l = 1 modes on small caps: at α = −1, a
    count of 1–2 for R ≲ 0.45.
  - Their index is 0.
  - So the total microcanonical *LMS count* still fails on small caps through l = 1. The total *index* does not.
- **α = −1 is a degenerate point**, where the two constraint directions are DeWitt-null. The clean statement there
  requires setting them aside. The robust statement, valid at every α, is that caps and black holes agree.
- Away from α = −1, the count depends on how the marginal spike is treated (W against W′). The index does not, once
  the spike is counted by its sign or B is used.
- Most results are for d = 4; d = 5 was checked only at α = −1. Only τ-independent sectors were studied.
- The thermodynamic benchmark is the reduced microcanonical action. BJ themselves leave microcanonical stability
  unassessed.
- MS's construction depends on their choice of what "fixed rest of the metric" means when β varies (their map Ψ_β).
  They flag this choice themselves.

**Possible next steps:**
1. Treat the area constraint at the tip from first principles, for example in the Hamiltonian form with the conical
   direction kept. This would decide whether the α = −1 specificity is physical, or an artefact of imposing δA = 0 as
   a sharp point condition.
2. Schwarzschild–de Sitter cavities in the microcanonical ensemble (two tips), at the 15 Oct transitions R₁ and R₂.
3. The τ-dependent m = ±1 sector.
