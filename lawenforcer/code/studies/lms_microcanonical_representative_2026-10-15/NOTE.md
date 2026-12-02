# After the T-integral: the fixed-period representative, because below α = −1 it is the Laplace transform

*15 October 2026. Follow-up to `../lms_microcanonical_constraint_2026-10-15/NOTE.md` (§§1, 3, 5) and
`../lms_microcanonical_caps_2026-10-15/NOTE.md`. Exploratory and not refereed. Nothing outside this folder was changed,
and nothing was committed.*

## Files

| file | contents |
|---|---|
| `lms_microcanonical_representative.py` | one script, sections K (kinematics), H (inertia identities on the grid), P (period carried by a smooth lapse), R (Marolf–Santos's regulator), U (mic as the unreduced space); `python lms_microcanonical_representative.py [K H P R U]`. It imports `../lms_microcanonical_constraint_2026-10-15/lms_microcanonical_constraint.py` and, through it, the caps script and the 15 Oct engine, all unchanged |
| `lms_microcanonical_representative_log.txt` | full run: **all checks pass, 18/18, in 13 min** |
| `grid.json` | every grid entry: counts and indices of can, canA, V, mic and the two smooth-lapse constructions, and the responses and dual norms of the area and period covectors |

Methods are tagged in the log: `[symbolic]` (sympy), `[exact]` (exact linear algebra), `[numerical]` (mpmath at 40 digits
for the action checks; Chebyshev collocation for the spectra as on 15 Oct, N = 120 unless stated).

Sources: Carlip–Teitelboim, "The off-shell black hole", gr-qc/9312002 (CQG 12 (1995) 1699), read in full (4 pages).
Marolf–Santos 2202.12360 (MS) and Liu–Marolf–Santos 2310.08555 (LMS) as summarised in the two earlier notes; not re-read.

## Verdict

**The fixed-period representative, (b) canA. Marolf–Santos's black-hole stability holds for α < −1.** But the
representative is not the primary choice, and the phase-space route does not select it.

1. **The unambiguous object is the Laplace transform.** The microcanonical density of states is the inverse Laplace
   transform of the canonical partition function. Let LMS's rule define Z(β) (smooth metrics at fixed period, where the
   rule was formulated and where it reproduces York's thermodynamics for black holes). Then ρ(E) is fixed: no
   representative of g̃ and no choice of how the period is carried enters. Call this **Laplace-last**.
   - Its one-loop index is Δ_P = Δ_can − [C < 0].
   - It is **0 for every black hole at every α in the window** (d = 4 and 5, flat and AdS, every cavity sampled; H6,
     H7), and −1 for every de Sitter cap.
2. **T-first differs from it by one DeWitt sign.** Integrate T first, then apply LMS's rule to the constrained Gaussian.
   By an exact inertia lemma (Haynsworth; K3), and checked entry by entry (H3–H6, P4, R1):

   > Δ(T-first) = Δ_P + [the covector that the T-integral imposes is DeWitt-timelike].

   - For MS's conical T that covector is the horizon area. Its DeWitt dual norm is (1+2λ)/((n−2)(1+nλ)) (K1, H2). Inside
     the window it is timelike exactly for α > −1 and null at α = −1.
   - **The tip mode is this one unit.** Δ_canA = Δ_P + [α > −1].
   - Contour reading: T-first needs the area direction to stay real, and LMS's rotation can leave it real iff a maximal
     DeWitt-negative subspace fits inside the constraint surface, i.e. iff the area covector is spacelike.
3. **Representative.**
   - canA restricts the same DeWitt metric that defines Z(β). It equals Laplace-last exactly when T-first can, α < −1.
   - mic is not a representative at all. It is the unreduced space with the cone angle and the period both free (U1:
     same spectrum to 10⁻⁸). There the period is integrated a second time: its area response vanishes like N⁻² (H5),
     a zero mode. Relative to canA its index carries two further terms: the DeWitt sign of the period covector, which
     is timelike for α < −1 (the wall mode, H4), and the sign of the vanishing response (H5, H6).
4. **MS's black-hole stability for α < −1: yes.**
   - In canA no LMS-negative mode and Δ = 0, as on 15 Oct.
   - canA = Laplace-last there.
   - Marolf–Santos's own regulated T-integral, with every mode kept, agrees (R1).
5. **The phase-space path integral (Carlip–Teitelboim) selects neither norm.**
   - There the period T_E and the opening angle Θ_E are boundary values of the lapse, a multiplier. They carry no DeWitt
     norm, have imaginary contours, and act through exact transforms between ensembles (CT eqs. 7–9).
   - The static action is exactly linear in the lapse (K2), so every lapse direction is a multiplier direction. LMS's
     α-family has no canonical analogue.
   - What CT does fix is the order: exact transforms act on amplitudes that are already defined. That is Laplace-last.
   - CT also show what MS's T is. It moves T_E and Θ_E together, which is why its δ-function fixes the area. CT's T_E at
     fixed Θ_E = 2π is a smooth lapse. Its δ-function fixes a smeared constraint, not the area (P3), and T-first along
     it gives answers that depend on the lapse profile (P5).
6. **Consequences beyond the brief.**
   - The constraint note's "black holes are microcanonically unstable for every α > −1, in every construction" holds for
     T-first with MS's conical T only. In Laplace-last black holes are stable at every α in the window.
   - De Sitter caps: Δ_P = −1 at every α. The canonical cap mismatch (field theory 0, thermodynamics 1) carries over to
     the microcanonical ensemble (−1 against 0). The caps note's "ensemble effect" rests on T-first; in mic, on the
     sign of a response that vanishes in the continuum.
   - At α = −1 the area covector is DeWitt-null and the lemma degenerates. Every construction gives 0 for black holes
     there; MS's own value sits exactly on the degenerate point.

## 0. Corrections to the brief

1. **Only canA is a representative.** The fixed-period space is a section of the T-orbit. mic, the smooth
   representative, is the whole unreduced space: cone angle and period both free, area fixed (U1). T's smooth shadow is
   its zero mode (H5), and on the rest it carries the DeWitt-orthogonal (quotient) metric.
2. **The choice is larger than the representative.**
   - The order of the T-integral and LMS's rotation.
   - The direction that carries the period. Every lapse direction with a(R) ≠ 0 is Q-null (K2), so each gives an exact
     δ-function. MS's κ_c = (2, 0, 0) is the uniform one, the only one whose δ-function is the area alone, and it needs
     a cone.
   - T-first depends on both. Laplace-last depends on neither (P2).
3. **"The tip mode survives MS's regulator" needs the regulator's runaway set aside.** With it kept, the regulated index
   is Δ_P (R1).

## 1. The inertia lemma

Let Q be a nondegenerate real quadratic form and G an indefinite metric on a space X. The LMS index is
Δ(X) = n₋(Q|X) − n₋(G|X) (Sylvester: it equals #(μ<0, N>0) − #(μ<0, N<0) for the pencil Q v = μ G v; the gauge term
n₋(W) is common to everything below). For a covector ℓ with q = ℓ·Q⁻¹·ℓ ≠ 0 and g = ℓ·G⁻¹·ℓ ≠ 0:

> Δ(X ∩ ker ℓ) = Δ(X) − [q < 0] + [g < 0].

Both terms are Haynsworth's inertia additivity for the bordered matrix. K3 checks the lemma, and Sylvester's form of the
pencil index, on 400 random pencils.

Applied to the static spherical sector (all on the physical slice; V = smooth, free period; V₀ = V with the period
fixed; ℓ_A = the area at the bolt; σ = a(R), the period):

| construction | integration space after T | metric | index |
|---|---|---|---|
| canonical | V₀ | G restricted | Δ_can |
| **Laplace-last** | V₀, then T exactly | G restricted to V₀ | Δ_P = Δ_can − [q_A < 0] |
| canA (T-first, MS's T, fixed period) | V₀ ∩ ker ℓ_A | G restricted | Δ_P + [g_A < 0] |
| T1(p) (T-first, smooth lapse p) | V₀ ∩ ker c_p, c_p = Q(p, ·) | G restricted | Δ_P + [g_p < 0] |
| mic (T-first, MS's T, smooth representative) | V ∩ ker ℓ_A | G restricted | Δ_V − [q_AV < 0] + [g_AV < 0] |
| MS's regulator, every mode kept | V₀, penalty k ℓ_A⊗ℓ_A | G restricted to V₀ | Δ_P (k > 1/\|q_A\|) |

The q-terms are responses to a source, i.e. classical thermodynamics. The g-terms are DeWitt kinematics: whether
imposing the constraint removes a direction that LMS's rule would have rotated.

## 2. The covectors (K1, H1, H1b, H2, H4)

**Responses (thermodynamics).**
- q_A = ℓ_A·Q⁻¹·ℓ_A on V₀ is independent of the gauge parameter and of α, and has the sign of C (H1). For flat d = 4
  cavities it is York's heat capacity exactly: 8(1 − x)/(3x − 2), x = r_h/R, which is C/(Ω₂ Δτ) in engine units
  (H1b: 2.66659, −8.0004, −5.33414, −4.44651 against 8/3, −8, −16/3, −40/9 for y₀ = 1.2, 2, 3, 6).
- q_σ = σ·Q_V⁻¹·σ has the sign of −C (H4), and q_A q_σ = −4 for every geometry, α and dimension (n = 4: −4.002 …
  −3.993; n = 5: −4.0006 … −3.9995; H1b). The reason is exact. By Schur, q_A = q_AV − m²/q_σ (to 2·10⁻⁹), with
  m = σ·Q_V⁻¹·ℓ_A. And Q_V⁻¹ℓ_A is MS's T-direction κ_c (the constraint note's X2b), whose period is a(R) = 2, so
  m = 2 (to 10⁻⁹) and q_A q_σ = −4 + q_AV q_σ → −4. The area source on the free-period space excites
  exactly T: this is the Legendre reciprocity of the two responses, and it is also why q_AV vanishes.

**Dual norms (DeWitt kinematics).**
- The area covector is ultralocal (K1). Its dual norm is (1+2λ)/((n−2)(1+nλ)), the sign is confirmed for every entry,
  and it grows like N², a δ(0) (H2: g_A(140)/g_A(100) = 0.999 × 1.4² and 0.989 × 1.4²).
- The period covector, with LMS's wall row, has the sign of 1 + 2λ for black holes and caps alike, and is also a point
  covector (g_σ(140)/g_σ(100) = 1.944, 1.959 against 1.96; H4). Its sign is the opposite of the area covector's, and
  it is not the bare ultralocal value (1+(n−1)λ)/(1+nλ): LMS's wall condition ties the period to the wall's conformal
  mode (the 15 Oct W4 anatomy).
- The smoothness (cone) covector a − b has norm 2 and is DeWitt-orthogonal to the area covector (K1).

| covector | α > −1 | α < −1 |
|---|---|---|
| area ℓ_A (bolt) | timelike: removes a rotated direction | spacelike |
| period σ (wall), on V | spacelike | timelike: removes a rotated direction |
| response q_A, q_σ | sign C, −sign C | sign C, −sign C |

## 3. The grid (H3–H7)

d = 4: flat cavities y₀ = 1.2, 2, 3, 6; AdS (y₊ = 1) y₀ = 1.5, 2, 4; pure de Sitter caps R = 0.1, 0.3, 0.5, 0.7, 0.9;
α = −0.6, −0.9, −1.1, −1.3. d = 5: flat y₀ = 1.2, 3; AdS y₀ = 2; cap R = 0.5; α = −0.9, −1.1.

**Every entry obeys the three identities of §1** (H3 canA, H4 period, H5 mic). With the signs of §2 they collapse to:

| | Δ_can | Δ_P (Laplace-last) | Δ_canA | Δ_mic |
|---|---|---|---|---|
| black holes | [C < 0] | **0** | [α > −1] | sign(1 + 2λ) |
| caps | 0 | **−1** | −[α < −1] | sign(1 + 2λ) |

- Δ_mic = Δ_P + [α > −1] − [α < −1] + [q_AV > 0]. For black holes q_AV < 0; for caps q_AV > 0, which supplies the +1
  that makes caps look like black holes (H6).
- H7: over the whole 15 Oct window (α = −1.38 … −0.52), the canonical LMS index of every black hole is [C < 0]
  (d = 4 flat and AdS; d = 5 flat and AdS). So Δ_P = 0 for every black hole at every α.

## 4. mic is the unreduced space (U1, H5)

The unreduced pencil keeps the cone angle and the period both free, fixes the area, and uses the exact bordered action of
the constraint note's X2b, Q_U(u) = 2t(u)ℓ_A(u) + Q_V(u − t(u)κ_c), with the ultralocal norm. Its physical spectrum is
mic's:

| entry | lowest 12 eigenvalues, max rel. deviation | counts, U = mic | near-zero eigenvalue |
|---|---|---|---|
| flat y₀ = 3, α = −0.9 | 2.5·10⁻⁸ | 1/+1 | 3.2·10⁻⁵ |
| flat y₀ = 3, α = −1.1 | 8.7·10⁻⁹ | 1/−1 | 5.3·10⁻⁵ |
| AdS y₀ = 4, α = −1.1 | 2.4·10⁻⁸ | 1/−1 | 1.5·10⁻⁴ |
| cap R = 0.3, α = −0.9 | 5.2·10⁻⁹ | 1/+1 | 1.3·10⁻³ |
| cap R = 0.9, α = −1.1 | 4.0·10⁻⁹ | 1/−1 | 1.0·10⁻³ |

- The near-zero eigenvalue is the 15 Oct marginal spike. It is κ_c's slice projection, a log-conformal-factor cone that
  collocation can only approximate.
- So mic does not choose a section of the T-orbit. It integrates over the whole cone + period space, in which T appears
  a second time.
- In the continuum the area constraint on V is degenerate: q_AV = ℓ_A·Q_V⁻¹·ℓ_A → 0 like N⁻² (H5:
  q_AV(140)/q_AV(100) × 1.4² = 0.996, 0.990, 1.005; |q_AV/q_A| ≤ 1.8·10⁻³ at N = 120). By the lemma one unit of mic's
  index is the sign of this vanishing number.
- On the quotient by the zero mode, mic's metric is the DeWitt-orthogonal (quotient) one. The algebra: in a pencil
  with an exact Q-null direction κ, every eigenvector with μ ≠ 0 is G-orthogonal to κ.

## 5. The period on a smooth lapse (P)

The period can be carried by any lapse direction. Take p_k: a = x^k(2 + γ(x − 1)), b = c = 0, with x = 0 at the tip and
1 at the wall, and γ fixed by LMS's wall row (k = 1, 2).

- **P1.** p_k lies in V, changes the period (a(R) = 2), and is Q-null (|Q(p,p)| ≤ 5·10⁻¹⁸ |Qp||p|). So V = V₀ ⊕ ⟨p⟩
  exactly, and T ↦ Tp + g̃ is a chart of the smooth integration space with no cone and no closure argument. This is
  Carlip–Teitelboim's T_E at fixed opening angle.
- **P2.** Its response q_p equals q_A in the continuum: max |q_p/q_A − 1| = 1.4·10⁻⁴ → 7.0·10⁻⁵ for flat y₀ = 3, and
  1.8·10⁻⁴ → 9.2·10⁻⁵ for AdS y₀ = 4 and the R = 0.3 cap, from N = 100 to 140. The Laplace-last index does not depend
  on how the period is carried.
- **P3.** c_p = Q(p, ·) is a smooth covector, unlike the area's: its dual norm converges with N. From N = 100 to 140,
  g_p₁ = −3.63717 → −3.63778 for flat y₀ = 3 at α = −0.9, −0.016699 → −0.016794 at α = −1.1, and −1.86409 → −1.86403
  for the R = 0.3 cap. Fixing T_E at fixed Θ_E fixes the off-shell energy with lapse profile p, not the area.
- **P4.** Every entry obeys Δ_T1(p) = Δ_P + [g_p < 0].
- **P5.** g_p's sign depends on the profile:

| entry | T1(p₁) | T1(p₂) |
|---|---|---|
| cap R = 0.1, α = −0.9 | 2/+0 (g_p = −0.48) | 3/−1 (g_p = +0.18) |
| flat y₀ = 3, α = −1.1 | 1/+1 (−0.017) | 2/+0 (+1.46) |
| flat y₀ = 6, α = −1.1 | 1/+1 (−0.035) | 2/+0 (+0.59) |
| AdS y₀ = 2, α = −1.1 | 1/+1 (−40) | 2/+0 (+267) |
| AdS y₀ = 4, α = −1.1 | 1/+1 (−891) | 2/+0 (+51) |
| d = 5 flat y₀ = 3, α = −1.1 | 1/+1 (−0.29) | 2/+0 (+7.1) |
| d = 5 AdS y₀ = 2, α = −1.1 | 1/+1 (−341) | 2/+0 (+347) |

  - Below α = −1 some black holes acquire an LMS-negative mode with p₁ but not with p₂ (α = −1.1; at −1.3 the profiles
    agree).
  - Above α = −1 every black hole has index +1 with p₁ and with p₂, as with MS's T. Only Laplace-last gives 0 there.
  - T-first is therefore not a property of the ensemble.

## 6. Marolf–Santos's regulator (R1)

f_E(T) = e^{−iET − σ²T²/2G} makes the T-integral Gaussian: a penalty k ℓ_A⊗ℓ_A on V₀, k = G/σ² (constraint note T3).
By the lemma the regulated index is n₋(Q|ker ℓ_A) − n₋(G|V₀) = Δ_P at large k. The penalty's direction is the DeWitt
dual of ℓ_A, with eigenvalue ≈ k g_A ∝ kN².

- For α > −1 that direction is timelike: one runaway eigenvalue, negative with negative norm. LMS's rule rotates the
  regulated area direction and makes the penalty grow.
- Setting the runaway aside, as T3 did, turns Δ_P into Δ_canA = Δ_P + 1. The tip mode is that bookkeeping.
- For α < −1 there is no runaway, and Δ_P = Δ_canA.

| entry | regulated index (= Δ_P) | runaway at k = 10², 10³ (norm sign) | index without it (= Δ_canA) |
|---|---|---|---|
| flat y₀ = 3, α = −0.9 | 0 | −1.72·10⁵, −1.80·10⁶ (−) | +1 |
| flat y₀ = 3, α = −1.1 | 0 | none | 0 |
| AdS y₀ = 4, α = −0.9 | 0 | −1.89·10⁶, −1.92·10⁷ (−) | +1 |
| AdS y₀ = 4, α = −1.1 | 0 | none | 0 |
| cap R = 0.3, α = −0.9 | −1 | −1.20·10⁶, −1.23·10⁷ (−) | 0 |
| cap R = 0.3, α = −1.1 | −1 | none | −1 |
| cap R = 0.9, α = −0.9 | −1 | −1.36·10⁷, −1.39·10⁸ (−) | 0 |
| cap R = 0.9, α = −1.1 | −1 | none | −1 |

The runaway scales like k g_A (for flat y₀ = 3, g_A ≈ −1.8·10³ at N = 120). k = 10⁴ pushes it past the engine's 10⁹
set-aside threshold for the largest caps, so k stops at 10³. Both values are far above the k* = 1/|q_A| ≈ 0.1–1 at
which the index settles.

## 7. The phase-space path integral (Carlip–Teitelboim)

What the paper does:
- Off-shell metrics N²dτ² + N⁻²dr² + γ near the bolt, with (τ₂ − τ₁)N² = 2Θ_E(r − r₊) + O((r − r₊)²). "No a priori
  relation between Θ_E and N(∞) is assumed": the opening angle and the period are independent.
- Both are rotated, T_E = iT and Θ_E = iΘ.
- The action is I = 2πA + I_can − T_E M, with δI = (2π − Θ_E)δA − δT_E M + …: Θ_E is conjugate to A as T_E is to M.
- Amplitudes at fixed (A, M) are diagonal, K = δ(A₂ − A₁)δ(M₂ − M₁)K[A; M]. Summing over A is a Laplace transform
  evaluated at Θ_E = 2π: ∫dA K[A; M] = K̃[Θ_E = 2π; M] (their eqs. 7–9).

What follows for the question:
- **No DeWitt norm on the period or the angle.** T_E and Θ_E are boundary values of the lapse, which is a multiplier
  with a flat measure and an imaginary contour. In the static sector the action is exactly linear in the lapse (K2:
  the Hessian's lapse–lapse coefficient is the background field equation; J′ = J″ = 0 along smooth and conical
  non-uniform lapses to 40 digits). The only DeWitt metric in the canonical form is the supermetric in the Hamiltonian,
  which the Einstein–Hilbert action fixes. **LMS's α-rule has no canonical analogue**, and the canonical form selects
  neither (a) nor (b).
- **Treating T alone as a multiplier is a hybrid.** canA gives T no norm but gives the rest of the lapse its DeWitt
  norm. The phase-space form would treat the whole lapse alike, imposing the Hamiltonian constraint at every radius.
  In the spherical sector the only remaining degree of freedom is then the mass and its conjugate time (Birkhoff;
  Kuchař's spherical reduction), so at fixed E nothing is left to be unstable and no α enters. This was not computed
  here.
- **The order.** In CT every change of ensemble is an exact transform of an amplitude that is already defined. LMS's
  rule defines one amplitude, the canonical Z(β). So the microcanonical amplitude is its inverse Laplace transform:
  Laplace-last.
- **MS's T in CT's variables.** κ_c rescales the lapse uniformly, δT_E/T_E = δΘ_E/Θ_E. It moves the angle conjugate to
  A as well as the time conjugate to E, which is why its δ-function is δ(ℓ_A). CT's smooth-horizon microcanonical
  amplitude holds Θ_E = 2π and integrates T_E alone: a smooth lapse direction (§5).

## 8. Reading

**The representative question has a principled answer only where Laplace-last already settles the result.**
After the T-integral the remaining Gaussian lives on a constraint surface. LMS's rule then needs a DeWitt metric there,
and the field-space metric does not supply one canonically: the restriction to a section (canA) and the quotient
metric (mic, effectively) differ. The first-principles object, Laplace-last, needs neither.
- Where T-first can reproduce Laplace-last with MS's T, the area covector is spacelike, α < −1. There the restriction to
  the fixed-period section reproduces it exactly, and the quotient metric does not: it adds the timelike period
  covector, the wall mode.
- **So the representative is (b).** The reason is not that the phase space prefers it, but that it is the one for which
  integrating T first is a rearrangement of the Laplace transform.

**What this does to the 15 Oct picture.**
- MS's black-hole stability is not tied to α = −1, nor to α ≤ −1: Laplace-last gives Δ = 0 at every α in the window.
  The α = −1 edge in canA is where the area covector changes signature.
- The tip mode is real in the sense the constraint note proved. It survives smearing, and MS's regulator once the
  runaway is set aside, and μ(1+2λ) tends to −∇²A/A at the bolt. But its index is the area covector's DeWitt signature,
  not a dynamical instability of the ensemble.
- The caps note's verdict does not survive Laplace-last. The canonical cap mismatch is inherited by the microcanonical
  ensemble: −1 against 0.

## 9. Status

**New:**
- The inertia lemma as the bookkeeping of LMS's rule under constraints. Every microcanonical construction is the
  Laplace-last index plus the DeWitt signatures of the covectors it imposes; checked on every entry.
- The DeWitt signature of the area covector, (1+2λ)/((n−2)(1+nλ)), as the origin of the tip mode's index, and of the
  period covector, sign(1+2λ), as the origin of the wall mode's.
- Laplace-last as the representative-free definition, with Δ_P = 0 for every black hole in the window and −1 for every
  cap.
- mic identified as the unreduced cone + period space (the period counted twice), with its vanishing area response.
- Smooth-lapse period directions (Carlip–Teitelboim's T_E at fixed Θ_E): exact, area-free, and profile-dependent under
  T-first.
- MS's regulator with every mode kept has the Laplace-last index.
- The exact thermodynamic content of the responses: York's heat capacity, and q_A q_σ = −4, because the area source on
  the free-period space excites exactly MS's T-direction.

**Known:**
- Carlip–Teitelboim's conjugacy of the opening angle and the area, and their Laplace-transform relation between ensembles.
- Haynsworth's inertia additivity; Sylvester's law.
- The linearity of the static Euclidean action in the lapse.
- York's heat capacity; MS's α = −1 result; the 15 Oct canA and mic tables, reproduced here (all 192 common (entry,
  ensemble) pairs of the constraint note's grid.json have identical counts and indices).

**Caveats:**
- The lemma is about the index (the phase). The LMS count is a T-first notion. In Laplace-last the canonical GPY mode is
  still LMS-negative, and the rotation of the T-contour compensates it.
- Laplace-last uses the canonical LMS rule as the definition of Z(β). Where that rule fails (caps), Laplace-last
  inherits the failure.
- The phase-space part is structural. No phase-space path integral was computed; "selects neither" means that the
  canonical form has no metric on multipliers.
- Only the spherical, τ-independent sector; d = 4 grid, d = 5 spot checks; α sampled at −0.6, −0.9, −1.1, −1.3, plus
  the black-hole scan of H7. Two lapse profiles.
- At α = −1 the lemma degenerates (g_A = 0).

**Possible next steps:**
1. Re-read LMS 2310.08555 for whether their rule is meant for a fixed-period ensemble only. If so, Laplace-last is what
   their rule implies for the microcanonical ensemble, and the 15 Oct microcanonical tables should be quoted with that
   label.

   *Addendum, 16 Oct.* LMS read in full (v1, the only version; arXiv HTML).
   - **Stated generally, established only at fixed period.** The rule is defined for any quadratic action and any
     non-degenerate metric (§§2.1–2.2, eq. 2.3). Its window (−2, −2/d) is a canonical result. The benchmark is the
     sign of the specific heat, from Z(β) = Tr e^{−βH} (§2.3, eq. 2.16). The boundary conditions fix the whole induced
     wall metric, period included (§3.3, eq. 3.31), and the tip is smooth (eq. 3.38). Only the failure above −2/d is
     claimed for every boundary condition (§4, footnote 3). §5 extends the window to general Λ ≤ 0 saddles as a
     hypothesis, and lists other boundary conditions, MS's microcanonical ones among them, as future work.
   - **Microcanonical: nothing new.** The word occurs twice, both times for MS 2202.12360 at α = −1: §1 recalls that
     the microcanonical quadratic action has no negative mode, and §5 lists it as future work. Eq. 2.16 writes Z(β) as
     the Laplace transform of the density of states, but only to derive the canonical benchmark. α ≠ −1, the
     T-integral, its δ-function and the inverse transform do not appear.
   - **Constraints before the rotation: only boundary and gauge conditions.** The wall and horizon conditions are
     solved and substituted into both the action and the norm before the eigenproblem (eqs. 3.44–3.47), so the DeWitt
     metric is restricted, as in canA. The gauge condition is DeWitt-orthogonality to pure-gauge modes, complete iff
     G = P†P is invertible (eqs. 3.6–3.7, 3.12). Their only penalty, K = PP† (eq. 3.22; made large at the wall in
     §3.2's alternative), acts on pure-gauge directions, which are DeWitt-positive for α > −2, so its eigenvalues are
     positive with positive norm (eqs. 3.23–3.25): no analogue of R1's runaway. Nothing is integrated out first.
   - **So the condition of this step holds in practice.** Laplace-last applies LMS's rule only where they tested it,
     and the 15 Oct microcanonical tables (canA, mic) should be quoted as T-first. MS's own microcanonical computation
     sits at α = −1, where the lemma degenerates.

2. Schwarzschild–de Sitter cavities: two bolts, and the area covector becomes a combination of two point covectors.
3. The τ-dependent m = ±1 sector, where δA = 0 holds automatically and the lemma's g-term vanishes.
