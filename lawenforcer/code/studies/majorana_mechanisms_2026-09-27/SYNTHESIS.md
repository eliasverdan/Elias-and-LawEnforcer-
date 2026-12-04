## 1. All mechanisms, ranked

| Rank | Mechanism (angle) | Critic | One-line reason |
|---|---|---|---|
| 1 | Coleman-Weinberg (CW) cascade through a Yukawa-free (15,1,1) adjoint, with a leptoquark row split (dynamical M1) | MARGINAL | The algebra checks out: lepton:quark box 3:1, and B_A > 0 automatically. But it aligns X, and X has no Yukawa coupling. The lock sits on the (10,1,3), which the mechanism never touches. Classical scale invariance (CSI) still leaves at least a 1/500 tuning, and there are five windowed UV inputs. |
| 2 | Heavy-triplet exchange induced by the adjoint (dynamical M2) | MARGINAL | Correct and sign-free, c_T = 3κ²/(16κ_AT). It is redundant for a Yukawa-free X. Its real use is on the (10,1,3), where it selects the charge-conserving δ⁰ once κ²/κ_AT ≳ 0.2. |
| 3 | B−L adjoint with lepton-row-only condensation (finite M3) | MARGINAL | Same engine as rank 1. From a neutral UV the box gives κ_L = 3κ_Q < 0, so the quark rows go tachyonic (radiative PASS ≤ 5%). Only a model-building window survives (about 45%). |
| 4 | CW breaking of a massless apex 126 (geometric M1) | MARGINAL (its lock-escape claim is DEAD) | The orbit ratio S(pure)/S(T3R=0) = 2 beats the gauge-box ratio 1.44. With the λ² terms included there is no fixed point: T_max is about 6.9 for the full 126 and 10.75 for Δ_L+Δ_R, against 9.3 to 10.9 needed. m² = 0 is not derived. |
| 5 | Majorana-direction criticality at w (finite M1) | MARGINAL | CSI is unprotected (about 1e-5). B < 0 for Test M's content. The strict MPP point may be a maximum. Σm_ν ≥ 0.084 eV. On the only legal carrier, the (10,1,3) rather than X, it becomes the PS-scale MPP, which is dead. Critic's PASS prior: 3%. |
| – | Tadpole-induced (10,1,3) vev (dynamical M3) | DEAD | Linear response is impossible: ⟨H⟩/m_H ≥ 1/√λ_X ≥ 1. The lock outweighs the tadpole by R ≥ 0.14/λ_X ≈ 3 to 13. Type II is misstated. |
| – | PS-scale multiple-point principle (phenomenology M3) | DEAD | At λ = β = 0 on the SM orbit, the charged and colour orbits have β = +1.94 and +1.31. They form a deeper, charge-breaking Gildener-Weinberg (GW) vacuum. |
| – | GW breaking in the 126 channel (phenomenology M2) | DEAD | B > 0 needs r < 2.74, but the seesaw needs r ≥ 2.88. CSI is unprotected. Triplet alignment conflicts with scale invariance. EW stability needs \|λ_hs\| < 7e-3. |
| – | Compositeness quasi-fixed-point seesaw (phenomenology M1) | DEAD | The PS-universal leg term drags y_t (M_t about 67 to 137 GeV, one loop). The binding mode sits at 1.93e18 GeV, outside the (k_tr, n) window. The (6,1,1) channel goes critical first. |
| – | Purity term from the C3 tower (finite M2) | DEAD | The Fierz identity bounds the purity-to-blind ratio at R ≤ 1/8 (realistically 1/24), against the ≥ 0.68 needed. Its dominant double trace is negative, so it anti-aligns. |
| – | Krein-signature Casimir masses (geometric M3) | DEAD | The finite menu has no Casimir mass, because a₂ is U(8)-universal. The Krein sign is the SU(2) gauge ghost. The DeWitt class forces a = b. It gives r = 2/3 against the data's 0.852. |
| – | Warped throat along the null cone (geometric M2) | DEAD | Control is worse than in 12D (M13·b ≈ 0.45 to 0.51). The fibre's cone is flat, so there is no warp to use. |

Tally: 0 viable, 5 marginal, 7 dead. Every marginal survivor is standard classically-scale-invariant Pati-Salam model building. None derives the vev from the construction.

**Cross-cutting findings (these set the ranking)**

1. **The carrier is forced.**
   - The Majorana mass needs a renormalisable, light (10,1,3)+(10,3,1) near w_Δ ≈ 1.16e14 GeV (the triplet radial normalisation).
   - The KK (10,1,3) is never the lightest odd mode (L-Majorana FAIL).
   - Heavy KK mediators give M_N ≲ 1e10 to 1e11 GeV, i.e. m_ν3 of order keV.
   - Test M's X (4,1,2) has no Yukawa channel. It is not in End(H_F) and is not a KK mode.
2. **Leg drag: the most consequential finding, and a threat to Test M itself.**
   - PS covariance (Schur's lemma) forces Y2(u^c) = Y2(ν^c) = (30/8)f². So 16π²β_yt gains +(15/8)f² for each Δ that couples: Δ_R through u^c, and Δ_L through Q if f_L = f_R.
   - At seesaw-sized f (f_Δ ≈ 1.6, r = f/g_R ≈ 2.9 to 3.3) each leg is about +4.8. That is comparable to the entire PS gauge term, about −4.5.
   - I checked the engine: `<repo>/spectral_route_2026-09/scripts/pt_engine.py` has β_yt = y_t[9/2 y_t² + y_ν² − gauge] with no f² term. Its Majorana term is `f s N N/2` with s a real singlet. Test M's 173.53 GeV therefore rests on a non-covariant stand-in.
   - Covariant running also puts f's Landau pole below M̄_Pl for Test M's r = 3.34, since r_QFP(M̄) = 2.74.
   - Caveat: the critic's bounds (M_t ≈ 67 to 170 GeV) hold n or f fixed. At fixed m_ν3, f ∝ n (y_ν² = n y_t² in the engine), so a joint refit could partly correct itself. This is open, and Gate 0 below decides it.
3. **Content shift.**
   - A light Δ_L+Δ_R moves the PS b-coefficients from (−10, −2, −2) to about (−4.7, +4, +4).
   - Estimates of the M_t shift after refit are +1.8 to +2 GeV (+9 to 13 GeV at fixed n). This has the opposite sign to the drag.
   - a/b moves to about 1.38 to 1.41: further from √(5/3), so the bidoublet ordering gets worse.
4. **The lock lives only on the Yukawa carrier.**
   - Yukawa-free fields have β_shape ≈ 8e-4.
   - Alignment therefore needs bosonic tree selectors outside the spectral action.
   - The (1,1,3) triplet fixes charge but is colour-blind: ν^cν^c and ν^cu^c have the same T3R. Colour needs an adjoint row split or D5.
5. **No small numbers.**
   - Instanton actions are 0.1 to 1 and flux quanta are O(1), so any hierarchy is at best logarithmic.
   - CSI at the uncontrolled 12D scale leaves a residual tuning of 1e-3 (gravity) to 1e-5 (KK vectors). A bare mass needs 1e-7.
6. **The seesaw r sits above the GW edge.**
   - r_x = 2.74 < 2.88.
   - For r > 2.41 the fermion box puts the first flat direction on the charged ν^c e^c orbit.
   - So GW or MPP directly on the carrier is incompatible with the type-I seesaw at Test M's y_ν.
7. **By-products to spin off.**
   - Test M's Yukawa-free T_L and T_R have quartics that run negative from zero, so the PS vacuum may be metastable toward T_L condensation. This needs checking.
   - Exchange in the 10 channel anti-aligns, so a bulk 10 scalar makes the shape problem worse.
   - The fields {g, C2, C3, C4} contain no physical (1,1,3) scalar.
   - m_R ≈ (1/a)³/(16π²M̄²), which holds to 4%, is numerology.

## 2. Top candidates

### Gate 0 (run before any mechanism test): Test LD, the Majorana carrier made renormalisable

- **Quantity.** M_t (pole) from a joint fit:
  - MPP at k_tr (λ_h = β_λh = 0);
  - n fitted to M_h = 125.20 GeV;
  - f(m_R) solved from m_ν3^min = 0.050 eV, so f moves with n;
  - f perturbative up to k_tr.
- **Method.** Test M's code path, with exactly two changes:
  1. Replace X_R, X_L by Δ_R + Δ_L in the PS b-coefficients (at two loops, as the engine does).
  2. Add the covariant legs: 16π²β_yt += ½[Y2(Q) + Y2(u^c)] and the same for y_ν, with Y2 = (30/8)f² from explicit Clebsches, and β_f with c_Y = 4.25.
  - Variants: one leg (f_L = 0) and parity legs (f_L = f_R).
  - Central k_tr = M̄_Pl. Window scan [10^16.12, 10^17.77] recorded but not decisive.
- **Controls.**
  - Legs off plus X content reproduces 173.53 ± 0.02 GeV.
  - Y2(u^c) = Y2(ν^c) to 1e-12.
  - c_Y = 4.25.
- **Labels.**
  - SURVIVES iff |M_t − 172.57| ≤ 0.58 + Δ_th (Δ_th ≤ 1 GeV) with Test M's consistency conditions (a) to (d), in either variant.
  - BROKEN iff both variants fail: no n* in [0.25, 4], an f pole below k_tr, or M_t outside the band.
  - My prior: BROKEN 65%.
- **Meaning of BROKEN.** Test M's top mass depends on the singlet stand-in. Every candidate below is then non-viable as a completion of Test M.

### Candidate 1: an adjoint cascade on the (10,1,3) carrier (dynamical M1 + M2 retargeted; finite M3 is the same engine)

- **Idea.**
  - The finite scalar sector is classically scale-free at M_KK. The Einstein-Hilbert term comes from 12D, so no f₂Λ² term is needed.
  - A Yukawa-free (15,1,1) A is added.
  - Gauge boxes select A's (3,1) orbit and drive its quartic through zero. That gives GW breaking SU(4) → SU(3)×U(1)_{B−L} at v_A.
  - In that vacuum, the mixed leptoquark box gives the carrier H = (10,1,3) a row-weighted negative mass², ℓℓ : qℓ : qq = 3 : 2 : 1. Only the colour-singlet component goes tachyonic.
  - A's vev turns κ_ATH tr(T[H†, A·H]) into an effective cubic. Heavy-triplet exchange then selects δ⁰.
  - X is dropped, since it has no origin in the hybrid.
- **Scale.**
  - ln(M_KK/v_A) = (π²/3g₄²) ln[λ*/(λ* − λ₀)], with λ* = g₄²/3 ≈ 0.087.
  - With g₄² = 0.26 and λ₀ = 0.036 this is 6.9 e-folds, so v_A ≈ 5e14 GeV from M_KK = 5e17 GeV.
  - Then w_Δ = v_A √(|κ_ℓℓ|/λ_H) ≈ (0.2 to 0.3) v_A ≈ 1.2e14 GeV, so m_R ≈ 4.4e13 GeV.
  - For X the box part of κ is about −0.039. The coefficient for H is the test's first control.
  - Honest limits: v_A/M_KK is 6e-5, 1e-3 and 5e-3 for g₄² = 0.223, 0.26 and 0.29. The scale is logarithmic but fitted through λ₀, not predicted. The residual tuning is 1e-3 to 1e-5.
- **Alignment.**
  - Colour: group theory (leptoquark Casimirs). It needs λ_H(w) ≳ 3β_H ≈ 0.4 and a blind-portal window κ₀ that is only a factor 1.5 to 3 wide.
  - Charge: c_T ≈ 3κ²_ATH/(4κ_AT) > β_H, i.e. κ²/κ_AT ≳ 0.2, which is perturbative.
  - One-sidedness: needs ρ₀ > 0, because Planck-zero running gives ρ < 0.
  - A Z2 on (A, T) is needed to forbid cubics generated at the KK scale.
  - This evades the lock legitimately, because the selectors are bosonic terms outside the spectral action.
- **Predicts.**
  - Two-step breaking with M_LQ = (2/√3)g₄v_A ≈ 3e14 GeV, about 7 m_R, and a short SU(3)×SU(2)²×U(1)_{B−L} phase.
  - A B−L scalon at about 0.12 v_A ≈ 6e13 GeV, a colour octet at √|λ₂| v_A, and triplets at 1 to 2.5e14 GeV.
  - Type-II consistency κ_Φ ≲ 0.02, and monopoles at about 1e16 GeV that must be inflated away.
  - No neutrino relation, since f is fitted. Nothing is directly observable; it is tested only through the Test M refit and Σm_ν.
- **Main risk.**
  - Gate 0. The drag acts from v_A to k_tr, about 7 of the 9.3 e-folds. Raising v_A toward M_KK shrinks the drag but loses the portal-generated scale.
  - It needs about eight windowed UV inputs.
  - If κ² > 4λ_Aλ_H, the mixed A-H flat direction arrives first and w/v_A = O(1). That is the regime where J.2(c) found spread at every point.
- **Frozen test CC-H.**
  - Arena:
    - one-loop RGEs of the scale-free PS × P potential for A, H_R, H_L, T_R, T_L, Φ;
    - two-step gauge running tied to the SM-data (m_R, M_LQ) line;
    - H quartics running from zero at M_KK with their own f⁴ boxes (β_H computed, not borrowed);
    - all masses zero at M_KK = 3.41e17 GeV, with 4.8e17 GeV as a variant.
  - Grid:
    - λ₁⁰ ∈ {0.02, 0.03, 0.04, 0.05};
    - λ₂⁰ ∈ {−0.02, 0, 0.02, 0.04};
    - κ₀ ∈ {0, 0.01, …, 0.05};
    - λ_H⁰ ∈ {0.2, 0.4, 0.6};
    - ρ₀ ∈ {0, 0.1, 0.2, 0.4};
    - κ_AT ∈ {0.05, 0.1, 0.3};
    - κ²/κ_AT ∈ {0, 0.1, 0.2, 0.4, 0.8}.
  - Method:
    - GW on the true mixed A-H direction;
    - match out the leptoquarks;
    - RG-improved one-loop V_eff at w, with at least 64 starts;
    - classify with jl_common (SM = colour-singlet δ⁰, one-sided, d = 12).
  - Controls:
    - J.1's 16g₄⁴ and the (9, 12) orbit boxes to 1e-10;
    - 3:2:1 from explicit generators;
    - a row-blind box must give ≤ 10% SM;
    - κ_ATH = 0 must give non-SM at ≥ 80%, or the test is void.
  - PASS iff:
    - SM is the global minimum at ≥ 50% of breaking points with v_A ∈ [1e14, 1e16] GeV, m_R within ±30% of 4.43e13 GeV, and M_N = f⟨H⟩ ∈ [1.0, 2.2]e14 GeV;
    - κ_ATH ≤ 1.5 at the edge;
    - the κ₀ window is ≥ ×1.5 in every λ₁⁰ row with ρ₀ ≤ 0.2.
  - FAIL iff any of:
    - SM < 25%;
    - the null control is within 10 points of the mechanism;
    - SM needs ρ₀ ≥ 0.4, κ_ATH > 2, or w/v_A > 0.5.
  - VIABLE only if Gate 0 SURVIVES and a frozen Test-M refit on this content gives M_t in the band with Σm_ν^min < 0.12 eV (also recorded against 0.064 eV).
  - Priors: alignment PASS 40%, VIABLE ≤ 5%.

### Candidate 2: the same selectors with ordinary masses (tuned scale; the minimal alignment model)

- **Idea.**
  - Drop CSI, which the critics show is unprotected anyway.
  - Keep the renormalisable carrier with a tuned m_H² < 0, Test J's triplet with a dimensionful μ_T (the established J.2 window, no upper edge), and a heavy (15,1,1) exchange or D5 for colour.
  - This isolates the question the whole round circles: once the lock sits on H rather than X, can the vacuum shape be SM without D5?
- **Scale.** None is generated. w_Δ ≈ 1.16e14 GeV follows from parity plus SM data, at a tuning (w_Δ/M_KK)² ≈ 1e-7, the same class as the electroweak one.
- **Alignment.**
  - Charge: c_T = μ_T²/(4m_T²) > β_H.
  - Colour: adjoint exchange c_A, or D5 imposed.
  - One-sidedness: ρ > 2(α + β) − c_T (LR.2).
- **Predicts.** Triplets and an adjoint at a few m_R; otherwise nothing new.
- **Main risk.** Gate 0. Also, the triplet is colour-blind, so colour may still need the D5 bit.
- **Frozen test CJ-H (cheap, at w).**
  - H quartic tensor from its own f⁴ running from zero at k_tr (primary), with the spectral single trace recorded.
  - Scan M_T²/|m_H²| ∈ {4, 16, 64}, c_T/β_H ∈ [0, 3], c_A/λ₀ ∈ {0, 0.25, 0.5, 1}; at least 64 starts; jl_common classification.
  - Controls: μ_T = c_A = 0 must be non-SM at ≥ 80%; the heavy limit reproduces the (α, β) shifts to 1e-6.
  - Labels:
    - TRIPLET-SUFFICIENT: SM ≥ 80% for c_T ≥ 1.2β_H at c_A = 0, and ≤ 20% for c_T ≤ 0.8β_H.
    - ADJOINT-NEEDED: SM ≥ 80% only with c_A > 0 and c_A ≤ λ₀.
    - COLOUR-INPUT: colour-breaking minima persist for every scanned c_A.
    - FAIL: SM < 50% above the charge edge.
  - Priors: 20 / 35 / 30 / 15%.

### Candidate 3: CW directly on Δ_L + Δ_R (geometric M1, reduced content); kill-check only

- **Idea.** m² = 0 at 1/a. The Schur-convex gauge box ΣM_V⁴ prefers the pure orbit. This is the only claim of a radiative escape from the lock.
- **Scale.**
  - A λ₀ ≈ 0.1 is needed for T ≈ 9.3 from 1/a (N = 60 cap: 10.75).
  - v = √2 m_R/g_R ≈ 1.16e14 GeV; scalon about 0.4 m_R.
  - M_N/m_R = f/g_R, which gives Σm_ν ≈ 0.2 eV without type II.
- **Alignment.** Claimed from the box ratio 1.44, but it is outweighed by the orbit ratio S = 2.
- **Main risk.** It is already predicted dead.
- **Frozen test CW-126 stage 1 (analytic, minutes).**
  - At k_tr under the spectral shape, compute S(n) and B(n) (gauge + ν^c + scalar boxes) on the pure, T3R = 0, colour rank-2 and rank-8 orbits, with f at r ∈ [2.88, 3.34].
  - PASS iff the pure orbit minimises S/B and B(pure) > 0; FAIL otherwise.
  - Prior: FAIL > 90%. A FAIL closes the claims "CW escapes the lock" and "GW at the seesaw r" for good.

## 3. Dead (one line each)

- **Warped null-cone throat.** The fibre's cone is flat. The added warp makes control worse (M13·b ≈ 0.45 to 0.51) and still needs alignment as an input.
- **Krein Casimir.** The inner fluctuations have no Casimir mass (a₂ is U(8)-universal). The Krein sign is the gauge ghost. The DeWitt class forces a = b, where the 126 is degenerate.
- **C3-tower purity term.** The purity term is at most 1/8 (realistically 1/24) of the negative blind term it comes with, so the net anti-aligns. Its sign depends on the completion.
- **Tadpole-induced H.** The seesaw together with parity forces ⟨H⟩ ≥ m_H/√λ_X, so H's own lock enters at O(1) and wins.
- **Compositeness QFP.** A PS-covariant f pole drags y_t (M_t about 67 to 137 GeV). The binding mode lies outside the k_tr window. The (6,1,1) goes supercritical first. Σm_ν ≈ 0.096 eV at 1/a.
- **GW in the 126 channel.** B > 0 fails at the seesaw r. CSI is unprotected. The triplet cubic conflicts with scale invariance. The scalon destabilises the EW vacuum.
- **PS-scale MPP.** Its own conditions make the charged orbit the deeper vacuum.
- **Majorana criticality on the legal carrier.** This is the PS-scale MPP, and dead for the same reason.
- **Dead in passing:**
  - KK (10,1,3) as the light mode: L-Majorana FAIL.
  - Dimension-5 couplings through KK mediators: m_ν3 of order keV.
  - NJL ν^cν^c condensation from KK exchange: the lock gives Pauli democracy, plus a 2e-6 criticality and y_c ≈ 2π to 3π, outside control.
  - Pseudo-Goldstone of an accidental Spin(10) or U(16): the 126 has no PS singlet.
  - Hypercolour condensate: unitarity gives equal singular values, i.e. spread.
  - Membrane instantons: action 0.1 to 1, so no suppression.
  - Direct GW on the Majorana carrier: B < 0 at f = 0.903.
  - A geometric (1,1,3) scalar: none exists in {g, C2, C3, C4}.

## 4. What this means for the programme

Nothing survives cleanly. The hybrid settled the force fields and the chiral matter, and this round shows why the Higgs sector does not come out of the geometry in the same way:

- The Majorana field cannot be a KK mode, because it is never the lightest one.
- It cannot be induced by a heavy mediator, because the seesaw comes out ten thousand times too weak.
- The geometry has no small number to make its scale.
- Every attempt to get the vacuum direction from loops runs into the lock, which lives on whatever field carries the Majorana Yukawa.

What remains is ordinary Pati-Salam model building. A light (10,1,3) pair near 1e14 GeV is put in by hand. Extra bosons (the triplets, possibly a colour adjoint) select the SM vacuum by tree-level exchange. At best the scale becomes a logarithm through a Yukawa-free adjoint, with a residual 1e-3 to 1e-5 tuning at a scale where the 12D theory is out of control.

The minimal input that works on paper is:
- a tuned light (10,1,3) + (10,3,1);
- one vacuum-shape bit: D5 as a hard constraint, or triplets for charge plus an adjoint or D5 for colour;
- ρ > 0 for one-sidedness.

The sharpest new result is a threat to the one success. Making the Majorana coupling renormalisable and PS-covariant puts the same coupling on the top quark's partner u^c. The fixed-n estimates put M_t tens of GeV low, and put f's Landau pole below M̄_Pl. Test M used a singlet stand-in that the hybrid does not allow; I confirmed this in the engine. Gate 0 should run first. If it breaks, the options are:

- make f smaller (a smaller n, textures, or a type-I/type-II cancellation);
- break SU(4) near M_KK, for example with the canonical Wilson line W_B = exp(4πiY) imposed as an input, so that only the colour-singlet ν^cν^c triplet stays light. This removes both the u^c drag and the colour-alignment problem, but gives up the PS running that Test M's m_R fit uses. This is my inference and is untested.
- drop the MPP at k_tr.

In any of these cases Test M should be restated as conditional on the stand-in.