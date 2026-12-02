# The LMS rule of thumb for Λ > 0: the sphere mode by mode, and de Sitter cavities

*15 October 2026. Follow-up to `../extension_2026-10-15/REPORT.md` (sections B and E5). Exploratory and not refereed.
Nothing outside this folder was changed.*

## Files

| file | contents |
|---|---|
| `lms_lambda_positive_checks.py` | one script, sections S (sphere, exact), V (validation), C (cavities), A (l = 1 sector); `python lms_lambda_positive_checks.py [S V C A]` |
| `lms_lambda_positive_checks_log.txt` | full run: **all checks pass** (count and run time at the end of the log) |

Methods are tagged in the log: `[symbolic]` (sympy identities), `[exact]` (rational arithmetic), `[numerical]`
(Chebyshev collocation with Gauss–Legendre quadrature; stated tolerances; results identical to the quoted digits for
N = 20–60).

Sources read in full or in the relevant sections, from the arXiv TeX: Liu–Marolf–Santos 2310.08555 (LMS; §2–4 and the
appendix), Ivo–Maldacena–Sun 2504.00920 (IMS; §4 and App. C–D), Anninos–Denef–Law–Sun 2009.12464 (ADLS; phase
discussion), Shi–Turiaci 2504.00900 (§3.3–3.4 and footnotes), Banihashemi–Jacobson 2204.05324 (BJ; §3–4 and §6).
Polchinski 1989 is cited through IMS and ADLS (not on arXiv).

## Verdict

**The LMS window does not survive for Λ > 0 as a statement about the rule of thumb.** What survives:

1. **The UV statement.** Theorem B of the extension study is a principal-symbol statement; Λ does not enter.
2. **On Sⁿ, in a reduced form.** The rule as LMS state it converges for *no* α: the volume (l = 0) mode always has
   negative DeWitt norm and positive action, so the rule rotates it into a divergent direction. With that one mode put
   on its real contour and the conformal Killing vectors (CKVs) treated as gauge, the contour converges exactly for
   **α ∈ (α₂, −2/n), with α₂ = −(n+3)/(n+1)**: (−3/2, −2/3), (−7/5, −1/2), (−4/3, −2/5) for n = 3, 4, 5. This interval
   lies strictly inside LMS's (−2, −2/n) and always contains α = −1. The phase is **i^(n+2)** (Polchinski's), the same
   at every α.
3. **In cavities whose thermodynamics is controlled by a black-hole horizon.** For a de Sitter black hole in a cavity,
   the rule reproduces the black-hole (York) stability transition for every α tested in the window, as LMS found for
   Λ ≤ 0.

What fails, for **every** α in (−2, −2/d):

4. **Cavities whose thermodynamics involves the cosmological horizon.**
   - *Cosmological caps* (the region between a wall and the cosmological horizon) are thermodynamically unstable at
     every wall radius, with one negative mode. For α ∈ (α₂, −2/n) the rule finds 0 or 2 negative modes, never 1
     (n = 3, 4, 5). Below α₂ it finds more at small R.
   - *De Sitter black holes with the wall near the cosmological horizon* are stable beyond a second transition R₂.
     The rule finds one or two negative modes there.
5. **The CKV obstruction (extension study, E5) appears in cavities.** In the l = 1 sector of small caps the gauge block
   has a negative direction for R < R\*(α). At R\*(α) a physical mode is forced through zero, which changes the count
   at an α-dependent radius with no thermodynamic counterpart.

So **for Λ > 0 no choice of the DeWitt parameter rescues the rule**. The de Donder value α = −1 fails in the cavities
like every other value.

**What does work is α-independent.** Define the index

> Δ_I = #(μ < 0, norm > 0) − #(μ < 0, norm < 0) − n₋(W),

where μ runs over the real physical eigenvalues of LMS's fluctuation operator, complex pairs contribute 0, and n₋(W)
counts the negative-norm gauge directions. Δ_I counts the negative directions of the gauge-invariant real Hessian,
relative to the ultralocal rotation of the trace: it is IMS's *procedure I* in invariant form. It is independent of α
and of the gauge.
- It gives Polchinski's phase on Sⁿ.
- It reproduces both de Sitter black-hole transitions R₁ and R₂.
- It still disagrees with the cosmological caps: there Δ_I = 0 against one thermodynamic negative mode. This is a
  **parity** mismatch, so no rearrangement of finitely many rotations removes it. It is the one genuinely open point.

*Addendum (same day, two follow-up sessions):* the cap mismatch is an ensemble effect. With Marolf–Santos's
microcanonical data (arXiv:2202.12360; horizon area fixed), the robust result is the index at α = −1: caps have
Δ_I = 0 in every construction tried, against one thermodynamic negative mode in the canonical ensemble. That is now in
line with the thermodynamic expectation.

The stronger statements hold only when the wall period is left free on smooth metrics:
- no LMS-negative mode at all at α = −1;
- caps and black holes sharing one index at every α;
- Marolf–Santos stability only at α = −1.

With the period carried by Marolf–Santos's conical direction alone, black holes are LMS-stable for every α ≤ −1, and
small caps keep an index-neutral pair at α = −1.

See `../lms_microcanonical_caps_2026-10-15/NOTE.md` (18/18 checks) and its update box, and
`../lms_microcanonical_constraint_2026-10-15/` (27/27 checks).

## 1. Conventions

- G_λ(h,h′) = tr(hh′) + λ tr h tr h′. LMS's α = 2λ and d = n (checked in the extension study, B4). Units 32πG = 1.
- Norm: N(h) = ∫√g G_λ(h,h).
- Hessian: Hess(h) is the second variation of I_E = −(1/16πG)∫√g(R − 2Λ) − (1/8πG)∮K. With Dirichlet data the GHY term
  leaves no boundary term, so Hess(h) = (1/16πG)∫ h·E(h) with E = δ(G_ab + Λg_ab).
- LMS's fluctuation operator L is defined by Hess = (h, L h)_λ. This is their normalisation: in AdS, d = 4, their
  "λ̃ = 2y₊² at α = −2" is reproduced (V4).
- Gauge term: K(h) = ∫|P†h|², with P†h = −2(∇·h + λ∇tr h). The slice is W^⊥ = {P†h = 0} (LMS §3.2).
- Gauge operator: G = P†P, so (ξ, Gξ) = N(L_ξ g).
- Physical modes are the eigenvalues of the pencil (Hess + βK, N) that do not move when β is changed.
- Rule (LMS §2.2): rotate the negative-norm modes (and the imaginary parts of complex ones). A mode is unstable iff
  Re μ < 0.
- Phases use IMS's continuation 1/G → (1 − iε)/|G|, which fixes the direction of every rotation. The reference is
  that rotating the whole trace field gives no phase (IMS; equivalently, the measure is normalised by the G_λ Gaussian,
  IMS eq. (mesnorm)). ADLS write i^(−P) with the opposite convention.

## 2. Formulation for Λ > 0 (task 1)

On a closed Einstein manifold with Λ > 0 two finite sets of modes are exceptional.

- **The volume mode (l = 0).** It is physical: there is no l = 0 vector field, so it has no gauge partner.
  - It is pure trace, with norm n(1 + nλ)·Vol, which is negative in the window.
  - Its action is positive: at fixed Λ the de Sitter radius is a local minimum of I_E among round spheres.
  - In (λ₂, −1/n) it is the only physical mode whose norm sign and action sign disagree.
- **The CKV modes (l = 1 trace).** h = L_ξ g with ξ = ∇Y₁ is −2gY₁: pure gauge, with zero action. Its norm is
  proportional to 1 + nλ, so these n + 1 gauge directions have negative norm throughout the window (E5).

**Rule R1** (the LMS rule with the exceptional modes treated separately):
- (a) *Gauge directions* are integrated over the real gauge orbit with the Faddeev–Popov Jacobian |det G|^½.
  - In the measure normalised by the G_λ Gaussian, a real negative-norm direction carries a factor +i.
  - So the CKVs are no obstruction to convergence. They supply a phase i^(n+1).
  - The alternative is to rotate these directions along with the rest of the trace and continue the (then divergent)
    gauge-fixing Gaussian back. It gives the opposite phase, as in IMS's procedure II, which they show is gauge
    dependent.
- (b) *Physical modes with sign(norm) = sign(action)* follow LMS: rotate if the norm is negative.
- (c) *Physical modes with negative norm and positive action* (N < 0, μ < 0) stay on the real contour. This is IMS's
  procedure I. On Sⁿ in (λ₂, −1/n) the only such mode is l = 0.

R0 denotes LMS verbatim; its divergent directions are defined by the same continuation. In the LMS gauge, R1 *is*
IMS's procedure I: their gauge-fixing coefficient and parameter are (α_IMS, η) = (4β, −λ). So the gauge independence
they prove applies to it.

This gauge is not in IMS's App. D.2 family. That family ties the gauge parameters to the norm parameter c; its member
with η = −c has a *negative* gauge-fixing term inside the window.

**Index and phase.** In this bookkeeping:
- R1 gives Z ∝ (−i)^Δ_I |Z|.
- R0, continued, gives (−i)^(Δ_I + 2·#(N<0, μ<0)) |Z|.
- Δ_I does not depend on α. In the eigenbasis of L_λ the Hessian and the norm are simultaneously diagonal. Signature
  additivity over W^⊥ ⊕ W then gives Δ_I = n₋(Hess on H/W) − n₋(N on H), regularised.
  - The first term is gauge invariant and contains no λ.
  - The second is the ultralocal trace count, constant for α < −2/n.
  - Across a degeneration of G a gauge mode and its physical partner exchange norm signs, and their phases cancel.
- Caveat: LMS's wall condition P†h = 0 makes the function space slightly α-dependent in cavities. Numerically Δ_I was
  α-independent in every case computed.

## 3. Sⁿ mode by mode (task 2)

Radius 1. L_l = l(l+n−1). Exact on every harmonic (S1–S3):

| sector | eigenvalue μ (LMS normalisation) | norm sign |
|---|---|---|
| TT, l ≥ 2 | l(l+n−1) | + |
| physical scalar, l ≥ 2 | −(n−2)[(1+λ)L_l − (n−1)]/(1+nλ) | sign of (1+nλ)[(1+λ)L_l − (n−1)] |
| l = 0 (volume) | μ₀ = (n−1)(n−2)/(1+nλ) | sign of 1+nλ |
| l = 1 trace | pure gauge (CKV), G-eigenvalue 4(1+nλ) | sign of 1+nλ |
| gradient gauge, l ≥ 2 | G-eigenvalue 4[(1+λ)L_l − (n−1)] | sign of that |
| transverse gauge, l ≥ 2 | 2[l(l+n−1) − n] | + |

At λ = −½ the scalar row is the de Donder trace operator −∇² − 2(n−1), as it should be. At large l the ratio of the
scalar and TT rows is ρ = (2−n)(1+λ)/(1+nλ), Theorem B's pencil ratio.

**Thresholds.** The degree-l gradient gauge modes change norm sign at λ_l = (n−1)/L_l − 1. These values decrease to −1:
λ₁ = −1/n and λ₂ = −(n+3)/(2(n+1)). At λ_l the degree-l physical scalar passes through μ = 0 with null norm. This is
LMS's own α < −2 mechanism, moved into the window by the positive curvature.

**Results, n = 3, 4, 5 (S4, exact on a grid of 21 values of α):**

| | R0 (LMS verbatim) | R1 (l = 0 on its real contour) |
|---|---|---|
| α ∈ (α₂, −2/n) | diverges along l = 0 only | **converges**; n₋(W) = n + 1 (the CKVs) |
| α ∈ (−2, α₂) | diverges | diverges along the low-l scalars (14 directions just below α₂ for n = 4, unboundedly many as α → −2) |
| α > −2/n or α < −2 | infinitely many divergent directions | same |
| phase | i^n for α < −2/n | **i^(n+2) for every α** |

Here α₂ = 2λ₂ = −(n+3)/(n+1).

- The phase i^(n+2) is i, −1, −i for n = 3, 4, 5. It agrees with Polchinski, IMS procedure I and Shi–Turiaci, and with
  ADLS's i^(−(D+2)) once the convention is flipped.
- For α > −2/n it is IMS's App. D.2 result for positive norms, (−i)^(N_TT − N_CKV − 1).
- **Where the phase lives.** In the LMS language, i^(n+1) of it is the negative G_λ-norm of the CKV gauge directions,
  and the last i is the volume mode left on its real contour.

**A general lemma (S5, V3).** Take any Einstein background (R_ab = κ g_ab) with any boundary conditions, and h on the
LMS slice with L_λ h = μh. Then

> (1+λ)(−∇² t) = [κ − μ(1+nλ)/(n−2)] t,   where t = tr h.

*Proof.* tr E = ((n−2)/2)[∇²t − ∇·∇·h + κt]. On the slice ∇·∇·h = −λ∇²t. Finally tr(L h) = 2 tr E/(1+nλ). ∎

- Every trace-carrying physical mode is therefore a scalar Laplace mode, with μ = (n−2)[κ − (1+λ)L]/(1+nλ). On Sⁿ this
  gives the whole scalar column of the table in one line.
- **At α = −2 every trace-carrying physical mode sits at μ = −2Λ/(d−1).** This proves LMS's numerical observation,
  "all negative-norm physical modes have eigenvalues 2y₊² at α = −2, though we have not found an analytic proof" (their
  §4.2). In AdS, d = 4, −2Λ/3 = 2/ℓ² = 2y₊²/r₊².
- For Λ > 0 the spherical gauge block is negative definite at α = −2. These modes then have positive norm and are all
  unstable (V4).

**A remark on IMS App. D.2 (S6).** Their l = 0 eigenvalue is (D−1)(D−2)/p with p = 1 + cD, which equals μ₀ above. It
is negative for every indefinite norm. Their count for p < 0 and a negative gauge-fixing term ("phase (−i)^N_TT, no
sphere phase") lists S − 1 negative scalar modes and so appears to omit it; including it gives (−i)^(N_TT+1). The point
does not affect their conclusion, which rejects that prescription anyway.

## 4. De Sitter static-patch cavities (task 3)

**Setup.**
- Euclidean Schwarzschild–de Sitter, f = 1 − r² − μ/r^(n−3) (ℓ = 1), restricted to static spherically symmetric
  perturbations h = a f dτ² + b dr²/f + c r²dΩ², as LMS do.
- Boundary conditions: Dirichlet at the wall (a = c = 0), LMS's gauge condition P†h = 0 at the wall, and regularity at
  the horizon (a = b).
- The l = 1 sector (§4.4) has four functions and two gauge functions.
- The quadratic forms come from a direct first-order linearisation of the Einstein tensor (no reduction formulas used).

**Validation.**
- V1: on the whole Sⁿ in static coordinates (pole and horizon, no wall) the engine reproduces the exact
  U(1)×SO(n−1)-invariant spectrum to 10⁻¹². This covers the scalar tower, the TT tower and the gauge tower.
- V2: LMS's Λ ≤ 0 transitions are reproduced, at y₀ = 3/2 (flat space) and y₀ = 3 (y₊ = √(3/11)), for
  α = −0.6, −1, −1.5, −1.9.

**Thermodynamics (C1).** We use the York/Brown–York reduced action I = βE_BY − A/4 (BJ's eq. (Igen), generalised to n
dimensions).
- Its stationary points are exactly the regular saddles.
- Cosmological caps are local maxima for every mass parameter, including M < 0 (n = 3, 4, 5). Their heat capacity is
  negative, giving one thermodynamic negative mode. This is BJ's d = 4 statement, extended.
- A de Sitter black hole in a cavity at fixed r_b is stable for R < R₁, unstable for R₁ < R < R₂, and stable again for
  R₂ < R < r_c:

| n | r_b | R₁ | R₂ | r_c |
|---|---|---|---|---|
| 4 | 0.1 | 0.14791 | 0.91781 | 0.9462 |
| 4 | 0.3 | 0.39989 | 0.73818 | 0.8157 |
| 4 | 0.45 | 0.52582 | 0.62739 | 0.6959 |
| 5 | 0.2 | 0.27466 | 0.96154 | 0.9798 |
| 5 | 0.4 | 0.50593 | 0.86257 | 0.9165 |

### 4.1 The black-hole transition R₁: agreement (C2)

For n = 4 (α = −0.6, −1, −1.4, −1.8) and n = 5 (α = −0.5, −1, −1.3), across R₁(1 ± 0.5%):
- the count goes 0 → 1;
- the new negative mode is real with positive norm;
- the spherical gauge block is positive;
- the index agrees.

LMS's Λ ≤ 0 picture carries over unchanged.

### 4.2 The cosmological-side transition R₂: disagreement for every α (C3)

- **There is an exact zero mode at R₂ for every α (C3a).** Zero modes do not depend on α.
- **For α = −0.7 … −1.3, where the spherical gauge block is positive, its norm is negative (C3b).** The rule therefore
  reads the transition backwards: the count rises 1 → 2 where thermodynamics says the instability disappears.
- **Down to α = −1.7 the norm flips each time a spherical gauge mode flips, sign = −(−1)^n₋(W).** In that range a
  positive-norm zero mode always comes with a negative gauge direction.
- **A Gross–Perry–Yaffe-type mode remains unstable beyond R₂ for every α (C3c).** It has positive norm, and its
  eigenvalue is nearly α-independent and does not move with R: −79.3 for r_b = 0.1, close to the flat-space value
  −0.77/r_b². So the count is ≥ 1 where thermodynamics says stable.
- **At the top of the window (α = −0.55, C3e)** the zero mode has positive norm and the count does fall by one, but from
  3 to 2: negative-norm negative modes pollute it.
- **The index Δ_I goes 1 → 0 at R₂ for every α (C3d)**, exactly like thermodynamics.

### 4.3 Cosmological caps: disagreement for every α, even for the index (C4)

Thermodynamics gives one negative mode at every R. The LMS count at R = 0.02, 0.1, 0.2, …, 0.9 (pure de Sitter caps,
r_c = 1):

| n | α | LMS count | Δ_I |
|---|---|---|---|
| 3 | −0.75 | 2 2 2 2 0 0 0 0 0 0 | 0 |
| 3 | −1.0 | 0 at every R | 0 |
| 3 | −1.25 | 2 2 0 0 0 0 0 0 0 0 | 0 |
| 3 | −1.6 (below α₂) | 3 3 3 1 0 0 0 0 0 0 | 0 |
| 4 | −0.6, −1.0, −1.3 | 2 for R ≤ 0.5, then 0 | 0 |
| 4 | −1.6 (below α₂) | 3 for R ≤ 0.5, then 0 | 0 |
| 4 | −1.9 (below α₂) | 5 5 5 4 4 4 4 1 1 0 | 0 |
| 5 | −0.5, −1.0, −1.25 | 2 for R ≤ 0.6, then 0 | 0 |
| 5 | −1.6 (below α₂) | 3 for R ≤ 0.6, then 0 | 0 |

The few 1's below α₂ are passing coincidences, not agreement. At α = −1.9 and R = 0.02 the wall mode has R²μ ≈ −47 and
needs N = 60 to resolve; with N = 36 it is missed and Δ_I reads −1.

**What the two small-R negative modes are (C4c, d = 4):**
- a positive-norm wall mode: its eigenvalue scales as 1/R², with R²μ → −1.185, −2.618, −4.614 for α = −0.6, −1, −1.3;
- a negative-norm mode that converges to the sphere's l = 0 mode, for example −30.04 → −30 and −6.008 → −6.

The cap thus inherits the Sⁿ defect of §3. In the index the two cancel.

**How the count drops from 2 to 0 (C4d).** The two modes collide in a complex bubble. The real part of the complex
pair then crosses zero, at R ≈ 0.58, 0.52 and 0.52 for α = −0.6, −1 and −1.3. The count changes by 2 *without a zero
mode*. This is outside LMS's marginal-stability argument, which assumes that stability changes only through zero
eigenvalues.

**The parity mismatch.** (−1)^Δ_I = +1 for every cap: the regularised gauge-fixed determinant, relative to the norm,
is positive. A single thermodynamic negative mode needs −1. Changing α leaves Δ_I fixed, and moving finitely many modes
between their two contours changes it by even numbers. So nothing of that kind can reconcile the two.

Our reading, which is unproved: the reduced action is built on constrained configurations with a lapse contour. That
construction effectively rotates the cosmological region's volume mode — the cavity remnant of the Sⁿ l = 0 mode — as
in IMS's procedure II, whereas procedure I does not. Which notion of stability is the physical one for cosmological
horizons is open. The minus sign in the first law of cosmological horizons (Banihashemi–Jacobson–Svesko–Visser
2208.11706, abstract only) may be related: they resolve it with exactly this kind of system boundary.

### 4.4 The l = 1 sector: the CKV obstruction in a cavity (section A)

This sector contains n − 1 of the n + 1 CKVs of Sⁿ, the gradients of X_i = r ω_i. The other two (X₀ ± iX₁) are
τ-dependent and were not computed.
- **A1.** On small caps the lowest gauge eigenvalue tends to the CKV value 4(1+nλ): extrapolated −0.800, −4.001, −7.201
  against −0.8, −4, −7.2 for α = −0.6, −1, −1.4. It is negative for R < R\*(α), with R\* = 0.094, 0.374, 0.544.
- **A2.** Across R\*(α) (bracket ±0.3%) a physical mode passes through zero while its norm flips:
  +0.0001(+) → −0.0001(−), +0.0042(+) → −0.0043(−) and −0.099(+) → +0.088(−). The count changes 1 → 2, 1 → 2 and
  1 → 0 at an α-dependent radius.
- **A4.** The index is 0 throughout, for every α and R.
- **A3, controls.**
  - Flat black-hole cavities have no negative l = 1 mode.
  - A de Sitter black hole in a large cavity has one positive-norm l = 1 negative mode. This is a dipole instability:
    the centre of the static patch is a maximum of the potential. It is a real dynamical effect, not a thermodynamic
    one.
  - LMS's footnote leaving the "lowest vector and tensor harmonics" unchecked therefore matters for Λ > 0.

## 5. Status

**New:**
- The Λ > 0 formulation (R1, the index), and the exact Sⁿ results as functions of α: the interval
  (−(n+3)/(n+1), −2/n), the α-independent phase, and where the CKV and l = 0 phases sit in the DeWitt-metric language.
- The trace lemma and its α = −2 corollary, which proves LMS's §4.2 observation.
- All cavity results of §4. Neither the 15 Oct literature search nor two follow-up searches today found an LMS-type
  (indefinite-metric) cavity analysis with Λ > 0. The closest are LMS and Marolf–Santos 2202.11786 (Λ ≤ 0),
  Prestidge hep-th/9907163 (AdS), Gregory–Ross hep-th/0106220 (flat cavities), Hirayama 1012.0441 (an off-shell
  negative mode with Λ, abstract only) and BJ (thermodynamics only).
- The S6 remark on IMS's App. D.2.

**Known:**
- The phase i^(D+2) and its mode origin (Polchinski; ADLS; IMS; Shi–Turiaci).
- The instability of cosmological caps in the canonical ensemble (BJ, d = 4).
- LMS's Λ ≤ 0 results, reproduced here as validation.

**Caveats:**
- Most cavity results are for d = 4. There are n = 3, 5 checks for the caps and n = 5 checks for R₁.
- Only τ-independent sectors were studied: spherical, and l = 1 τ-even.
- The thermodynamic benchmark is the reduced Brown–York action. For cosmological horizons that benchmark is itself
  contour-laden.
- The phase bookkeeping counts modes formally, with the ultralocal trace rotation dropped, as in IMS.

**Possible next steps:**
1. A microcanonical cosmological cap. *Done the same day* in `../lms_microcanonical_caps_2026-10-15/`: the mismatch is
   an ensemble effect (see the addendum under the verdict).
2. The τ-dependent m = ±1 sector, which contains the remaining two CKVs.
3. A first-principles derivation of which rotation of the cap's volume mode the reduced phase-space path integral
   performs.
