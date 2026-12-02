# Two-region boundary calculation: report of agent `xcheck` (23 September 2026)

Role: an independent second engine (for control C4) and the physical interpretation.
Protocol: `RESULTS_2026-09-23_two_region_boundary.md` (read in full; not edited).
Labels: [C] computed, [P] proved (derivation given here), [I] inference, [S] speculation.
Conventions: fixed norm tr(H H^dag) = 1 (Tr D_in^2 = 2); Lambda = 1/sqrt t; W = interface part of Tr f(D^2/Lambda^2)
per unit area, W = (4 pi t)^(-3/2) x 2 x I(t), where I is the 1D interface trace over all 64 = 2 x 32 components.
The vacuum minimises W.

## 0. Bottom line

1. **Decision (protocol rule, applied literally): FAIL.** No physical P passes T2. For every P in the protocol's
   list the 1D two-region problem has an exact symmetry group that is larger than PS and maps the product line
   nu_R nu_R to entangled rank-one lines with identical W (section 3.4) [P, confirmed to 12 digits, C].
   T3 also fails for P_a, P_c (both cutoffs) and for P_b with the smooth step; T1 fails for P_a and P_c.
2. **Controls.** C1, C2, C3 pass in this engine. C4 passes: this engine agrees with the galerkin agent on the
   protocol's non-commuting configurations to the printed precision of the galerkin logs (relative differences
   ≤ 1.5e-5, heat kernel and the galerkin smooth step), and with the modes agent (Fermi smooth step, T3).
3. **What the physical outside does** [P + C]:
   - For large M the outside becomes the chiral bag with chi_F = sign P (Γ-odd), not the stage-3 chi_F = 1
     (Γ-even) bag.
   - The stage-3 Γ-even bag is exactly the average of an aligned (0-junction) and an anti-aligned (π-junction)
     physical interface.
   - The physical interface is a Josephson/Andreev functional of the relative phase of the inside Majorana
     condensate and P. Its leading term is a linear surface field −(2/sqrt pi) sqrt t · Re tr(S̄ H), where
     P_a(U) = DE(0, S) and S = U U^T. That term transfers the outside's orientation and rank to the inside.
4. **The one surviving piece is P_b** (custodial bidoublet outside, a "superconductor–insulator" interface).
   - It keeps the stage-3 Li shape: rank one is the minimum on the whole composite cone and on the linear arena
     at M ≥ 10 and M = ∞, for all t and both cutoffs [C].
   - But it is exactly U(8)-invariant. It sees only the Takagi values of H, so it cannot tell a product (SM) line
     from an entangled one. It depends on no relative phase.
   - Its wall gauge term is healthy with the heat kernel and negative with either smooth step.
5. **Scale.** Where wall and bulk disagree (P_b), the wall wins only for Vol/Area ≲ 0.5/Λ [C]. It cannot select the
   vacuum of a macroscopic region, as the literature leads one to expect (section 6).

## 1. Engine (method differs from p-Galerkin: exact full-line resolvent, no box, no basis)

Scripts: `scripts/two_region_xcheck_engine.py` (reference), `scripts/two_region_xcheck_fast.py` (the same formulas
vectorised over contour nodes; agreement 1e-15, `results/two_region_xcheck_smoothscan_run1_output.txt` S0).

**Reduction [P].**
- D = −iσ_x ∂_x ⊗ 1_32 + σ_y ⊗ D_F(x), so D^2 = −∂^2 + D_F^2 + σ_z D_F′. This is H_+ ⊕ H_−, with
  H_s = −∂^2 + V_−θ(−x) + V_+θ(x) + sΔδ(x), V_− = D_in^2, V_+ = D_out^2 and Δ = D_out − D_in.
- The 4-spinor is ℂ²(tangential 3D spinor) ⊗ ℂ²(1D module). Constant tangential fields therefore give the
  multiplicity 2 and the factor (4πt)^(−3/2).

**Closed-form Green's function [P].**
- K_± = sqrt(V_± − z) (principal branch), W_s(z) = K_+ + K_− + sΔ; bound states are the zeros of det W_s.
- For x, y < 0: G(x,y) = (2K_−)^(−1) e^(−K_−|x−y|) + e^(K_− x) R_− e^(K_− y), with R_± = W_s^(−1) − (2K_±)^(−1).
- The full-line interface trace with a finite weight Ω (the L → ∞ limit of the protocol's
  Tr_step − ½Tr_in − ½Tr_out) is T_Ω(z) = tr[Y_− R_−] + tr[Y_+ R_+], where K Y + Y K = Ω.
- For Ω = 1: T(z) = −∂_z log[ det W_s / sqrt(det 2K_+ · det 2K_−) ].
- The heat kernel is evaluated as I(t) = (1/2πi) ∮ e^(−tz) T(z) dz on the clockwise parabola
  z = −β² + u² + 2iβu, with β = b/√t.
  - Every singularity of T (real z ≥ 0: cuts, threshold poles, bound states, half-bound states) maps to Im u = −β.
  - So the trapezoid rule converges like e^(−2π n_b); about 130 nodes suffice, taking ~0.2 s for 32 × 32.
- Smooth step f = 1/(1 + e^((x−1)/0.1)) (the stage-3 b3 choice; the modes agent uses the same):
  Φ_f(y) = −ε^(3/2) Li_{3/2}(−e^((1−y)/ε)).
  - It is evaluated on a strip contour |Im y| ≤ 0.15, inside the analyticity strip |Im y| < 0.1π.
- The galerkin agent's step Q(4, 4x) has an entire Φ_Q (`two_region_xcheck_c4q.py`).

**M → ∞ limit (analytic; used as the protocol's "analytic limit") [P, numerically confirmed].**
- In block s, W_s = M(|P| + sP) + K_− + X + O(1/M), where |P|X + X|P| = {P, D_in}.
- A Schur complement leaves Π_∓(K_− ∓ D_in)Π_∓ on the spectral subspaces of sign P. Hence
  T_∞(z) = Σ_{s=±} tr[(Π_s(K + sD_in)Π_s)^(−1) Π_s(2K)^(−1)Π_s] − ½ tr K^(−2), with K = sqrt(D_in² − z).
- This is the half-line trace with the chiral-bag condition σ_z sign(P) ψ(0) = −ψ(0), i.e. the stage-3 bag with
  χ_F → sign P.
- O1 and O2 have the same limit. Convergence is O(1/M) (V1, V5).
- This is the finite-dimensional analogue of the MIT-bag infinite-mass limit (section 6).

**Per-channel closed forms at M = ∞ [P].**
- For a joint eigenchannel (λ, p) of commuting D_in and P: I = ½ erfc(pλ√t) − ½ e^(−tλ²).
- For a Γ-odd P, γ_F pairs (λ, p) with (−λ, −p), so both members carry the same relative sign s. A pair gives
  erfc(s|λ|√t) − e^(−tλ²):
  - negative if aligned;
  - 2 − erfc − e^(−tλ²) > 0 if anti-aligned (this includes the two Jackiw–Rebbi zero modes).
- For the Γ-even χ_F = 1, the pair has opposite signs and gives 1 − e^(−tλ²): exactly the average of the two.
- **Josephson curve.** One Majorana mode of mass μ against P_a, with relative phase φ:
  I(φ) = e^(−tμ² sin²φ) erfc(√t μ cos φ) − e^(−tμ²).
  - It is minimal at φ = 0.
  - An Andreev-type bound state exists only for cos φ < 0, at E = μ|sin φ|, and reaches E = 0 at φ = π.
  - Checked against the 32 × 32 engine to 6 digits, for 1 and 8 modes (smoothscan S6).

## 2. Controls

| control | result | evidence (script → log) |
|---|---|---|
| **C1** chiral bag χ_F = 1: 1 − e^(−tλ²) per active pair | **PASS**. The M = ∞ bag formula equals 1 − e^(−tλ²) to 2e-15 (λ = 0.7: 0.136706022584, 0.387373605816, 0.770074514813 at t = 0.3, 1, 3). Finite M converges as O(1/M): 0.1367949 at M = 1e4. Inert channel → 0. 32 × 32 ν_R with χ_F = 1 gives 1 − e^(−t) exactly | `two_region_xcheck_validate.py` → `results/two_region_xcheck_validate_run1_output.txt` V1 |
| **C2** commuting 2 × 2 steps vs exact | **PASS**. Contour vs exact bound-state + real-axis scattering evaluation (v2): worst relative 2.0e-14 over 9 steps × 3 t. These include two Jackiw–Rebbi steps, m₁m₂ < 0, and three half-bound-state steps with a massless side. Finite differences (Richardson): ≤ 8e-8 | `two_region_xcheck_scalar.py` → `..._scalar_run1_output.txt`; FD in validate run1 V2 |
| **C3** M = 0 gives I = 0; L-independence | **PASS**. max \|I\| = 8e-16 over 9 configurations × 3 t. The engine is L = ∞ by construction; FD boxes with L = 6, 9, 12 agree with it to 1e-8 (L = 6 at t = 3: 3e-7) | validate run1 V3 |
| **C4** two engines, ≥ 3 non-commuting configurations, 1e-3 | **PASS** (table below) | `two_region_xcheck_c4.py`, `_c4q.py` → `..._c4_run1_output.txt`, `..._c4q_run1_output.txt` |
| extra: non-commuting matrix formula vs brute force | FD (Richardson, 4 × 4, including a random complex Hermitian pair): relative ≤ 4.3e-7 for all 12 unweighted cases; log-det route identical | `two_region_xcheck_validate2.py` → `..._validate2_run1_output.txt` V4 |

Failed or interrupted runs, all kept:
- validate run1 stopped at V4 on a print-format bug; V4–V7 were re-run in validate2.
- The v1 scalar comparator mis-counted half-bound states, because its regulator picked up part of the pole
  (5e-6 at m = 0 → 1). It was replaced by v2 in `two_region_xcheck_scalar.py`. The engine itself was unaffected.
- phys2 run1: NameError (TS undefined); re-run through `two_region_xcheck_phys2b.py`.
- phys1 B and C run1 were stopped during the slow unvectorised smooth-step loops. Their heat-kernel parts are
  complete; the smooth-step parts were redone in `two_region_xcheck_smoothscan.py`. Where they overlap, the two
  agree to all printed digits.
- validate2 V7 used a wrong polylog reference for Ψ_f (Li_{1/2} instead of Li_{−1/2}). The correct check is in
  `two_region_xcheck_psicheck.py` (agreement 1e-14).

**C4 table.** M = 10, t = 1, fixed norm. I is the 64-component 1D trace. Exact inputs are in the docstring of
`two_region_xcheck_c4.py`, with no random numbers:
- P_a = DE(0, 1_8), P_b = DE(1_2, 0);
- cone point cone_X(x, y) with X[3,0] = x, X[0,1] = y;
- w = (e6 + e1)/√2.

| configuration | [D_in, D_out] | xcheck heat | galerkin heat | xcheck Q(4,4x) step | galerkin Q step | xcheck Fermi step | modes Fermi step |
|---|---|---|---|---|---|---|---|
| (a) cone rank one, P_a, O1 | 0 (commuting; exact channel sum 0.2052037169915) | 0.205203716991 | 0.205204 | 0.1646843306 | 0.164684 | 0.184809136996 | 0.184809 |
| (b) cone x = y, P_a, O1 | 0 (commuting; exact sum 0.2442410327031) | 0.244241032703 | 0.244244 (= 0.205204 + 0.03904) | 0.2063167787 | 0.206314 | 0.197163668387 | 0.197164 |
| (c) linear w wᵀ, P_b, O2 | 20.0 | 1.182141855637 | 1.182142 | 0.8600408816 | 0.860041 | 0.778035919227 | – |
| (d) cone δ = 0, P_b, O1 | 20.0 | 1.147270842717 | 1.147271 | 0.8300945481 | 0.830095 | 0.750311313355 | – |
| (d) cone δ = 0.25, P_b, O1 | 20.0 | 1.283932413526 | 1.283931 | 1.0091557251 | 1.009155 | 0.932152827864 | – |
| (d) cone δ = 0.1, 0.2, P_b, O1 | 20.0 | 1.209534793052, 1.261442553787 | not on galerkin's grid; galerkin's grid δ = sin²(kπ/16)/4 is reproduced to all 5 printed decimals (c4q log) | – | idem | 0.847066796991, 0.910768432109 | – |
| P_c rank one, O1 | ≠ 0 | 1.010673466917 | 1.010673 | 0.6973437275 | 0.697344 | – | – |
| P_c rank one, M = ∞ | – | 0.011643085296 | 0.011643 | 0.0769779342 | 0.076978 | – | – |
| (e) cone x = 1/√2, y = e^(iπ/4)/√2, P_a, O1 | 20.0 | 0.309537142566 | – | – | – | 0.180901707442 | – |
| (f) ν_R ν_R, P_a(U), U = expm(iA), A_jk = sin(1+j+k), O1 | 14.7 | 0.324062155570 | – | – | – | 0.254092706951 | – |
| (g) 1_8/√8, P_c, O2 | 20.0 | 0.220370063467 | – | – | – | −0.176148557521 | – |

- Each xcheck number was obtained at two resolutions: parabola (b = 1, n = 10) vs (b = 0.6, n = 20) vs strip; for
  the smooth step, strip h = 0.15 vs 0.10. The resolutions agree to ≤ 2e-14.
- The largest xcheck–galerkin difference is 1.5e-5 relative, at (b), and is set by galerkin's five printed decimals.
- T3 cross-check with the modes agent (same weights). The minimal eigenvalues agree to the printed 4 digits:
  - P_a ν_R, M = ∞, heat, t = 1: −0.1316 (both);
  - the same with the Fermi step: −0.5854 (both);
  - P_b, M = 10, O1, Fermi step, t = 1: −0.0725 (both).

## 3. Structural results

**3.1 Bag limit and the Γ-even control** [P]. See section 1. The physical outside gives the bag with χ_F = sign P.
The stage-3 Li-sign bag (χ_F = 1) is the aligned/anti-aligned average. It is realised only by a Γ-even outside
mass, which is not a legitimate finite Dirac operator.

**3.2 Surface-field (Josephson) term** [P for the coefficient in the commuting case; the invariant form by symmetry].
- Small-mass expansion of an aligned pair: erfc(μ√t) − e^(−tμ²) = −(2/√π)√t μ + tμ² + O(μ³).
- Summed over modes, the linear term is −(2/√π)√t Re tr(S̄H) for P_a(U), S = UUᵀ. This is the only real linear
  invariant of the symmetry group.
- At fixed norm it is minimised by H ∝ S, i.e. by the outside's own full-rank condensate.
- P_b has no such term: the Majorana and Dirac blocks are orthogonal (tr(P_b D_in) = 0), and U(8) has no invariant
  linear form.

**3.3 Josephson / Andreev closed form** [P + C]. See section 1. The P_a curves I(φ) (smoothscan S6) are:

| outside | inside | I(φ = 0, π/2, π) | shape |
|---|---|---|---|
| P_a, M = ∞, heat, t = 1 | ν_R | −0.210580, 0, 1.474821 | monotone in φ |
| P_a, M = ∞, heat, t = 1 | 1_8/√8 | −2.123375, 0, 4.003424 | monotone in φ |
| P_a, M = 10, O1 | ν_R | 0.205204 → 1.892732 | monotone, minimum at φ = 0 |
| P_b, any M | ν_R or 1_8/√8 | flat (1.147271 for ν_R at M = 10) | phase-blind |

- Physical reading of the P_a rows: 0-junction lowest, π-junction (Jackiw–Rebbi pair) highest.

**3.4 Symmetry theorem: why T2 fails for every P** [P; C to 12 digits].
- Let G_P be the group of unitaries diag(U_16, Ū_16) with U_16 = U ⊗ 1_{L/R} (U ∈ U(8) acting on colour ⊗ weak
  index) that commute with P.
- Every such element maps DE(0, H) to DE(0, U H Uᵀ) and preserves the kinetic term, so W(U H Uᵀ) = W(H):
  - G_{P_b} = U(8), because P_b = 1_8 ⊗ σ_x(L/R). By Takagi, W depends only on the singular values of H.
  - G_{P_a} = G_{P_c} = O(8).
  - G_{P_a(U)} = U O(8) U^dag.
- Each group contains elements that map the product vector e6 = c₃ ⊗ r₀ to entangled vectors: real ones such as
  (e6 + e1)/√2 for O(8), and any unit vector for U(8).
- So the product line never strictly beats the entangled lines, and the "minimum is a Segre square" part of T1 and
  all of T2 fail for every P.
- Numerically (phys1A, M = 10 and ∞, O1 and O2, heat and smooth; C4 (c)–(c″)): I(e6e6ᵀ) = I((e6+e1)/√2 sq) for all
  P, and for P_b also I((e6 + i e1)/√2 sq) = I(random w sq), to 12 digits.
- The modes agent reports the same orientation blindness for P_b.
- The same holds for the bulk: any functional of the spectrum of D_F alone is blind to the Segre structure.
  Distinguishing product from entangled needs something that sees the colour ⊗ weak tensor split, for example the
  KO-6 paper's equaliser (commutant) premise D5 [I].

**3.5 P_b per-mode reduction and an exact identity** [P + C].
- W(P_b) = Σ_{i=1..8} w_b(σ_i) with the 4 × 4 block nu(0, σ) → nu(M, σ) (O1) or nu(M, 0) (O2) (phys1A block checks,
  3e-14).
- In O2 the shape part is exactly M-independent: w_b(σ; M) − w_b(0; M) = I_{0→σ}, the interface trace of a scalar
  massless-to-massive junction, to 13 digits for M = 0.5 … ∞ [C, not derived].
- I_{0→σ} is concave in σ², so rank one is preferred.
- The composite cone's Takagi values are (σ₁², σ₂², σ₁σ₂, σ₁σ₂) for the singular values σ of X [C, 3 random X]. For
  P_b the δ-family is therefore the entire cone.

## 4. Criteria (M ≥ 10 and M = ∞; t ∈ {0.3, 1, 3}; heat kernel and smooth step)

**T1 on the cone.**
- P_a, real δ-family (phys1B, smoothscan S1): δ = 0.25 wins at t = 0.3 for every M, both cutoffs; rank one wins
  at t = 1, 3.
- **P_a with the phases of X included** (the overall phase is the B−L rotation, physical relative to P_a):
  - δ = 0.25 wins at every t, for M = 10 (O1, O2) and M = ∞ (heat; smoothscan S7, conephase).
  - Example, M = ∞, t = 1: I = −0.26691 at (a, b) = (2.689, 2.689) vs rank one −0.21058. The 32 × 32 engine agrees
    with the closed form to 8 digits.
  - M = 10, O1, t = 1: 0.13991 (δ = .25) vs 0.20520.
  - Note for the referee: the galerkin cone minimisation as printed returns rank one at M = 10 and M = ∞, t = 1. The
    global-phase direction seems to be missing from that scan.
- P_b: rank one is the exact minimum on the whole cone. W(δ) − W(0) > 0 for every M ≥ 10 and M = ∞, all t, heat and
  Fermi step, and also for galerkin's Q step.
- P_c: δ = 0.25 wins at t = 0.3, both cutoffs.

**T1 on the linear arena.**
- P_a: the minimum is the P-aligned maximally spread H = S/√8 (k = 8) for every M, t and cutoff.
  - W_8 − W_1 = −0.0869 at t = 1, heat, M = 10.
  - The block function is convex; the simplex minimum is m = 1/8 each.
  - Aligned real beats complex for 6 of 6 random H (S4).
- P_b: rank one is preferred (block function strictly concave, all second differences < 0, both cutoffs). But the
  minimum is the whole U(8) orbit of rank-one lines, so it is not selected to be a Segre square.
- P_c: aligned spread wins (k = 8).

| P | T1 (cone) | T1 (linear) | T2 | T3 | overall |
|---|---|---|---|---|---|
| P_a | **FAIL** (δ = 0.25 wins at every t once phases are included; at t = 0.3 even on the real family) | **FAIL** (minimum = P's own condensate S/√8) | **FAIL** (O(8) tie product = real entangled; winner determined by P; vacuum transfer) | **FAIL** (see below) | FAIL |
| P_a(U) (5 U: expm(iA), Haar seeds 11–13, 1) | as P_a (conjugate) | **FAIL** | **FAIL**: for every U the U-aligned configurations beat the SM line (M = 10: aligned spread −1.7309 for all U; SM line 0.3241, 0.4428, 0.3485, 0.4894 at the best of 24 phases) | as P_a | FAIL |
| P_b | **PASS** (M ≥ 10, ∞, all t, both cutoffs) | **FAIL** in the Segre sense (rank-one minimum degenerate over entangled lines) | **FAIL**: product = entangled at equal spectrum, exactly (U(8)) | heat **PASS** (Q ≥ 0; min eig 0.113 at M = 10, 0.038 at M = 30, 0 at M = ∞, t = 1); Fermi step **FAIL** (broken min eig −0.073 O1 / −0.053 O2 at M = 10, t = 1; −0.167 at M = ∞); Q(4,4x) step **FAIL** at M = ∞, t = 0.3 (−0.073) | FAIL |
| P_c | **FAIL** (t = 0.3) | **FAIL** (aligned spread) | **FAIL** (O(8)) | **FAIL** (heat: M = ∞, t = 0.3, rank one −0.056; spread negative at M = 10–∞) | FAIL |

**T3 details** (`two_region_xcheck_phys2.py` via `_phys2b.py` → `results/two_region_xcheck_phys2bD_run1_output.txt`;
`_t3q.py` → `..._t3q_run1_output.txt`).
- Prescription: Q_AB is the interface part of Tr[½{T_A, T_B} Ψ_f(tD²)], with Ψ_f = Φ_f″ (heat kernel: e^(−y)). The
  3D 2-spinor a₂ coefficient (1/12)trΩ² + ½trE² = +F²/3 > 0 multiplies it.
- Unbroken = the commutant of D_in and D_out in PS; broken = the orthogonal complement. Sanity check: the commutant
  of D_in(ν_R) has dimension 12.
- **P_a, ν_R aligned (the W-preferred phase).** Broken min eig:
  - heat, t = 1: −0.080 (M = 10), −0.113 (M = 30), −0.132 (M = ∞);
  - Fermi step: −0.526 (M = 10), −0.585 (M = ∞).
- **At P_a's actual minimiser, the aligned 1_8/√8,** even the unbroken generators are negative: −0.433 at
  M = 10, heat, t = 1.
- **Anti-aligned (π) phase.** Heat Q ≥ 0 (Jackiw–Rebbi modes), but W is higher there.
- **Inert (π/2) phase.** Q → 0 at M = ∞.
- [I] The phase that the potential prefers is exactly the phase with the wall ghost: aligned channels have a
  negative interface trace, and every generator acting on them inherits it.

**Cutoff dependence of the wall F² sign** [C, `two_region_xcheck_psicheck.py`].
- Ψ_f is positive but not monotone for both smooth steps. It rises towards the cutoff edge, like the sharp-cutoff
  density of tangential states: Fermi Ψ(0) = 0.572, Ψ(0.9) = 1.41; Q step Ψ(0.5) = 0.92 > Ψ(0) = 0.625.
- Consequently even the stage-3 Γ-even bag has a negative wall F² weight, Ψ(0) − Ψ(tλ²) < 0, for tλ² ≲ 1.2
  (Fermi: −0.097 at λ = 0.5). For the heat kernel the same weight is +(1 − e^(−tλ²)).
- The referee's "boundary F² term has the bulk's sign" therefore holds for completely monotone f, not in general.

## 5. Informative items

- **Γ-even control.** The Li sign is confirmed: W(δ) − W(0) > 0 at every t, both cutoffs (phys1B / smoothscan S1
  control lines).
- **Magnitude** (`_phys2b.py E`, heat).
  - Bulk V = (4πt)^(−2)·4·Σ e^(−tλ²): V(spread) − V(rank one) = −1.56e-2 Λ⁴ at t = 1.
  - P_b wall: ΔW = +0.0083 Λ³ (M = 10 O2 and M = ∞) and +0.0075 (M = 10 O1). The wall prefers rank one, the bulk
    prefers spread.
  - Ratio ℓ* = |ΔW/ΔV| ≈ 0.53/Λ at t = 1 (0.55/Λ at t = 0.3, 0.50/Λ at t = 3). Only a region with Vol/Area ≲ 0.5/Λ
    would follow the wall.
  - For P_a and P_c, wall and bulk agree: both prefer spread.
- **O1 vs O2.** The same M = ∞ limit [P]. At M ≥ 10 the differences are typically ≤ 3% in I, and larger only
  where I itself is small (for example 0.399 vs 0.500 for P_a, 1_8/√8, at φ = π/2). No argmin and no criterion
  verdict changes. For P_b in O2 the shape part is exactly M-independent (3.5).
- **Finite-M massless-mode term.** Channels that are massless inside and gapped outside add I_{0→M} > 0 per
  channel (0.0566 per channel at M = 10, t = 1; → 0 as 1/M). At M = 10 this dominates the absolute size of W
  (P_b ν_R: I = 1.147 at M = 10 vs 0.277 at M = ∞). It changes no conclusion.

## 6. Physical interpretation: what the literature leads one to expect, and the comparison

Order of work, stated honestly:
- The expectations below were formed from the literature and from the analytic M = ∞ reduction (sections 1, 3).
- Both were in hand before the T1/T2/T3 scans were run.
- The C4 values (a), (b) had already been computed.

**Andreev / Josephson (SNS and SIS junctions).**
- In a short Josephson junction the Andreev levels are E = ±Δ sqrt(1 − τ sin²(φ/2)) per channel of transmission τ
  (Beenakker, PRL 67, 3836 (1991)). The junction energy −Σ E_A(φ) is minimal at zero phase difference.
- A zero-energy Andreev state is the π-junction's signature (compare the 4π-periodic Majorana case, Fu & Kane,
  PRL 100, 096407 (2008)). The multichannel Josephson energy is additive over channels.
- Expectation for two pairing condensates (P_a):
  - (i) an interface term linear in the overlap of the order parameters, i.e. a Josephson coupling that locks the
    inside phase and orientation to the outside;
  - (ii) since every channel paired on both sides contributes, a full-rank outside favours a full-rank inside.
- Expectation for a pairing condensate against a Dirac-massive insulator (SIS-type, P_b): no phase to lock, so no
  Josephson term; only gap magnitudes enter.
- Comparison [C]:
  - (i) holds: the linear surface field −(2/√π)√t Re tr(S̄H); I(φ) minimal at φ = 0; the bound state
    E = μ|sin φ| reaches zero at φ = π (Jackiw–Rebbi pair).
  - (ii) holds: the P_a minimum is S/√8.
  - For P_b, W is phase-blind and U(8)-invariant, exactly as the SIS reading suggests.
  - Two differences from BCS junctions are inessential [I]: the functional is Tr f(D²) rather than the Dirac-sea
    energy (both decrease with |E|, so both penalise midgap states); and the gap outside is infinite.

**Domain-wall fermions** (Jackiw & Rebbi, PRD 13, 3398 (1976); Rubakov & Shaposhnikov, PLB 125, 136 (1983);
Kaplan, PLB 288, 342 (1992), hep-lat/9206013; Callan & Harvey, NPB 250, 427 (1985)).
- A mass that changes sign across a wall binds chiral zero modes. They are what the wall carries, and their anomaly
  is balanced by the bulk (Callan–Harvey). Their existence needs the sign change to be imposed.
- Expectation: a spectral action with decreasing f counts zero modes at full weight f(0). A dynamical inside
  vacuum will therefore relax to avoid them (align), unless topology forces them. The wall does not choose the
  inside vacuum's shape.
- Comparison [C]: zero modes appear exactly in the anti-aligned channels and raise W (I(π) − I(0) = 1.685 per ν_R
  mode at M = ∞). The minimiser is aligned.

**Area vs volume** [I].
- W scales as Λ³·Area, the bulk as Λ⁴·Vol. In Landau theory a surface field orders only a layer of the order of
  the correlation length and cannot overturn the bulk minimum.
- It can only choose within a bulk-flat manifold, such as the Goldstone and orientation directions. That is
  vacuum transfer, not selection.
- Comparison: ℓ* ≈ 0.5/Λ for P_b, whose wall disagrees with the bulk. For P_a the wall agrees with the bulk.

**MIT bag as the infinite-mass limit** (Arrizabalaga, Le Treust, Mas & Raymond, J. Éc. polytech. Math. 6 (2019)
329–365, arXiv:1808.09746).
- The Dirac operator with mass m outside a domain converges to the MIT-bag operator as m → ∞ (spectral error
  o(1/√m)).
- Here, in the flat, constant-field reduction, the analogous statement is exact and matrix-valued: M·P outside gives
  the bag with χ_F = sign P, with O(1/M) convergence of the heat trace [P + C].
- Because P must be Γ-odd, the physical bag is not the stage-3 Γ-even bag. This confirms the stage-3 caveat
  quantitatively.

**Expectations for T1 and T2 stated before the scans, and the outcome.**
- T2: FAIL for every P. For P_a, P_c by Josephson transfer; for P_b by exact degeneracy (symmetry). **Confirmed.**
- T1: FAIL for P_a on the linear arena (a full-rank outside favours a full-rank inside). **Confirmed.**
- T1: possible pass on the cone. This was expected because every real spread cone point carries an anti-aligned
  (π) channel. **Only at t ≥ 1 and only without the global phase**; with the phase it fails.
- T1 for P_b: open before the scans. **PASS** (Li shape survives).
- Heat-trace interface energies for heterojunctions: Gilkey, Kirsten & Vassilevich, NPB 601, 125 (2001),
  hep-th/0101105 (transmittal conditions). The small-t form checked here (no √t term after the σ_z sum; the
  modes agent found I = (t/4)(m₂ − m₁)² + …) is consistent with that framework [I; not re-derived from the paper].

## 7. Files

Scripts (all new, `scripts/`):
- `two_region_xcheck_engine.py` (engine);
- `_fast.py` (vectorised);
- `_blocks.py` (block reductions, PS generators, Ψ_f);
- `_validate.py`, `_validate2.py`, `_scalar.py`, `_psicheck.py`, `_t3check.py` (controls);
- `_c4.py`, `_c4q.py` (C4);
- `_phys1.py`, `_smoothscan.py`, `_conephase.py` (T1, T2, Josephson);
- `_phys2.py`, `_phys2b.py`, `_t3q.py` (T3, magnitude).

Logs (`results/two_region_xcheck_*_run1_output.txt`):
- validate, validate2, scalar, psicheck, t3check, c4, c4q;
- phys1A, phys1B (heat complete, smooth part interrupted), phys1C (interrupted);
- smoothscan, conephase;
- phys2D (failed, NameError), phys2bD, phys2bE, t3q.

## 8. Not done / caveats

- T3 uses the protocol's tangential-factorisation prescription. The [T, D_F] cross terms (mass mixing) and the
  normal components F_{an} were not computed.
- Linear-arena minimisation is exact within the real-aligned sector (block functions plus concavity or
  convexity). The claim that aligned-real is optimal for P_a was checked on 6 random complex H, not proved.
- Phases on the cone: 8 × 8 grid plus local optimisation (conephase), heat kernel only.
- P_a(U): 5 orientations.
- The FD brute-force check of the Ψ-weighted trace (`t3check`) uses a box of L = 6. The modes agent reports that
  smooth-step box traces need L ≳ 60. That check is therefore not probative; the engine's weighted formula is
  validated instead against the modes agent's independent engine (same minimal eigenvalues).
- The exact M-independence identity of 3.5 is observed, not derived.
- One family; flat wall; φ_in = 0; Euclidean; t ∈ {0.3, 1, 3}.
