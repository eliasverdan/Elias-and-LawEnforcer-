# Phase 0 results (5 November 2026)

Protocol: `../working/P0_PROTOCOL.txt` (written before the computations). Scripts and logs in this folder. Runtime:
Python 3.11.9, NumPy 2.3.3, SciPy 1.16.2, SymPy 1.14.0. Normalisations as in the protocol (Frobenius norm,
tr T_A T_B = δ/2, M²_AB = 2 Re⟨δ_A H, δ_B H⟩). Below, x = g₄², y = g_R².

Refereed independently on 5–6 November (`../working/referee_p0_w2.txt`, own code): every number and theorem below was
reproduced. The referee's corrections to this file (S2, m1, m2, m6) are applied in place.

## P0.1 Gauge-loop quartic — REPRODUCED (COMPUTER-ASSISTED)

Two implementations (complex-matrix formula; real representation with explicit antisymmetric generators) agree to
all printed digits (`p01_run4_output.txt`).

| point (unit norm, g₄ = g_R = 1) | tr M² | tr M⁴ |
|---|---|---|
| D5 | 13 | 33 |
| S-invertible decuplet | 13 | 23 |
| rank-two colour point | 13 | 21 |
| S8 | 13 | 17 |
| E | 11 | 15 |

Multi-start maximisation (204–205 starts, L-BFGS on the sphere) on the decuplet and on all of Sym²(C⁸) gives
33, 38.420354, 44.721600 and 54.384000 at (g₄, g_R) = (1,1), (1.06,1), (1,1.2), (1.2,1); 201 of the starts reach
the maximum, and the maximiser has Takagi rank 1 and zero sextet, which identifies the D5 orbit by P0.3. These are
exactly tr M⁴(D5) = 15x² + 12xy + 6y² (THEOREM, by hand: six leptoquarks of mass² x, two W_R of mass² y, and Z′ with
mass² 3x + 2y). The stabiliser dimension does not identify the orbit: D5 and the S-invertible decuplet both have
9-dimensional stabilisers (su(3) + u(1)), and the stabiliser column of `p02_scan_run1_output.txt` is numerically
unreliable (values 2–8 where 9 is right).

Deviation: run 3 used a wrong unit conversion (factor 16 instead of 4; tr M⁴ is quartic in H); corrected in run 4.

## P0.2 The lemma — STATED FORM FALSE; corrected form THEOREM for g_R²/g₄² ≤ √3 − 1 and on pure tensors, NUMERICAL otherwise

*Rider, 25 Nov 2026 (status update; the text below is left as written on 5 Nov).* The NUMERICAL range is closed.
The corrected statement is now a THEOREM for general H and all 0 < g_R²/g₄² < 6, on the decuplet and, by Theorem B,
on Sym²(C⁸): `N/vacuum_selection_audit_2026-11-24/PROOF_trM4_maximum.md` (24 Nov; proof by hand, refereed once by a
separate instance with its own code, `working/referee_proof.txt` there: sound, no must-fix). With H = (A₁, A₂, A₃),
G_ik = tr A_i†A_k, ρ = Σ A_iA_i† and t = g_R²/g₄²:
tr M⁴(D5) − tr M⁴(H) ≥ 4x² [(1 − t + t²/2)(1 − tr G²) + 2(1 − tr ρ²) + (t/2)(6 − t)‖Σ A_i⊗A_i‖²].
The step that uses decomposability, which "What is not proved" below says was missing, is the inequality
p_(20′,1) ≤ ½ p_(20′,5) + ⅓ p_(45,3) (Cauchy–Binet). The bound 6 is sharp, as the counterexample below already shows.

**Theorem A (exact decomposition).** On the decuplet W = (10,1,3),
tr M(H)⁴ = Σ_R k_R ‖P_R(H⊗H)‖², summed over the five irreducible components of Sym²W, with
k_R = 4(x ω₄ + y ω₂)² + 4x²ω₄ + 2y²ω₂, ω = ½(C₂(R) − 2C₂(W)) per factor:

| R | k_R |
|---|---|
| (35,5) (top) | 15x² + 12xy + 6y² |
| (35,1) | 15x² − 24xy + 12y² |
| (20′,5) | 3x² − 12xy + 6y² |
| (20′,1) | 3x² + 24xy + 12y² |
| (45,3) | −x² + 4xy + 2y² |

Proof: tr M⁴ = ⟨H⊗H, K(H⊗H)⟩ with K = Σ_AB g_A²g_B² {ρ_A,ρ_B}⊗{ρ_A,ρ_B}. The Lie-algebra identity
Σ_AB ρ_Aρ_B⊗ρ_Bρ_A = Ω² + ½C_adj Ω, with Ω = Σ_A ρ_A⊗ρ_A, gives K = 4Ω_g² + Σ_f g_f⁴ C_adj(f) Ω_f, with Ω_g = Σ_f g_f² Ω_f. Ω_f acts
on R by ω_f(R), and Sym²W is multiplicity-free. The numerical check is 1.6×10⁻¹⁴ on 20 random H at three couplings (`p02_part1_run2_output.txt`).
On all of Sym²(C⁸) = W₁₀ ⊕ W₆: tr M⁴(H₁₀ + H₆) = Q₁₀(H₁₀) + 6x²‖H₁₀‖²‖H₆‖² + Q₆(H₆), with
Q₆ = 3x²‖P_{20′}(H₆⊗H₆)‖² + 15x²‖P₁(H₆⊗H₆)‖² (numerical check 1.2×10⁻¹⁴).

**Counterexample (THEOREM).** For the S-invertible decuplet cc^T ⊗ S with S of equal Takagi values, tr M⁴ = 15x² + 8y²,
so tr M⁴(D5) − tr M⁴(S-inv) = 2y(6x − y). The stated lemma ("for all g₄, g_R > 0") fails for g_R² > 6g₄². The two
tie at g_R² = 6g₄². At g_R = 0 the whole family cc^T ⊗ S ties D5.

**Theorem B (reduction to the decuplet).** If tr M⁴ ≤ k_top ‖H‖⁴ on the decuplet at given couplings, the same bound
holds on Sym²(C⁸), with equality only for H₆ = 0. The reason is that 6x² < 2k_top and Q₆ ≤ 5x²‖H₆‖⁴ < k_top‖H₆‖⁴, since the singlet
fraction of H₆⊗H₆ is at most 1/6.

**Theorem C (pure tensors).** For H = A ⊗ s with A ∈ Sym²C⁴ and s ∈ Sym²C², tr M⁴ ≤ tr M⁴(D5) at fixed norm if and only if
g_R² ≤ 6g₄². For g_R² < 6g₄², equality holds exactly on the D5 orbit. Proof: p₄(35) = ⅓(1 + 2Σσ_A⁴) ∈ [½, 1] and
p₂(5) = ⅓(1 + 2Σσ_s⁴) ∈ [⅔, 1], with σ the Takagi values of the unit-normalised factors. tr M⁴ is bilinear in (p₄(20′), p₂(1)), and the
four corners give k_top, 15x² + 8y², 9x² + 6y² and 9x² + 8y².

**Equality characterisation (THEOREM).** H⊗H ∈ (35,5) if and only if H = λ(c⊗r)(c⊗r)^T. The (45,3) component vanishes
iff H is a pure tensor A⊗s. The SU(2)-singlet part of s⊗s vanishes iff det s = 0. The 20′ part of A⊗A, the 2×2 minors,
vanishes iff rank A ≤ 1. For a pure tensor the chain uses the two positivity facts of Theorem C: p₄(35) ≥ ½, so a zero
(35,1) component forces p₂(1) = 0, and p₂(5) ≥ ⅔, so a zero (20′,5) component forces p₄(20′) = 0. Both factors then have
rank one, and a rank-one complex symmetric matrix is vv^T, so H = λ(c⊗r)(c⊗r)^T. The converse is immediate.

**Where the spectral bound proves the lemma.** For 0 < g_R²/g₄² ≤ √3 − 1, k_top is the largest k_R: the differences
k_top − k_R are 6y(6x − y), 12x² + 24xy, 16x² + 8xy + 4y² and 6(2x² − 2xy − y²), all positive below √3 − 1. At
√3 − 1 the tie with (20′,1) cannot be realised, because a zero (45,3) component forces a pure tensor, and then p₄(35) ≥ ½
forces p₂(1) = 0. With the equality characterisation and Theorem B, the lemma is a THEOREM on all of Sym²(C⁸) in this
sub-range.

**What is not proved.** Above √3 − 1 the spectral (Gram) bound fails: k_{(20′,1)} > k_top (39 against 33 at
g = 1). A proof for general H must therefore use that H⊗H is decomposable. None was found, so the general decuplet case
stays NUMERICAL for √3 − 1 < g_R²/g₄² < 6. Multi-start (120 starts) on the decuplet and on Sym²(C⁸) at g_R²/g₄² ∈ {0.02, 0.1, 0.3, 0.5, 0.7, 0.732, 0.8,
1, 1.3, 2, 3, 4, 5, 5.5, 5.9}: every start ends at D5's value. At 6.1, 7 and 10 the maximum is the S-invertible
decuplet (`p02_scan_run1_output.txt`). Between m_R and M̄_Pl the physical ratio runs from 0.90 to 1.28.

Corrected statement: for 0 < g_R²/g₄² < 6, D5 is the strict maximiser of tr M⁴ at fixed norm on Sym²(C⁸), unique up
to its orbit. This is THEOREM on all of Sym²(C⁸) for 0 < g_R²/g₄² ≤ √3 − 1, THEOREM on pure tensors for
0 < g_R²/g₄² < 6, and NUMERICAL for general H with √3 − 1 < g_R²/g₄² < 6. The physical ratio, 0.90–1.28, lies in the
NUMERICAL range.

*25 Nov 2026:* superseded by the rider at the head of this section: THEOREM for general H on the whole range
0 < g_R²/g₄² < 6, which contains the physical ratio.

## P0.3 One sign on the minimal carrier — THEOREM

A rank-one element of Sym²(C⁸) is zz^T (Takagi). By the proof of Proposition 8.5,
P₆(zz^T) = ½ × (the 2×2 minors of the 4×2 matrix of z). If zz^T lies in the decuplet, P₆(zz^T) = 0, so every minor vanishes, the 4×2 matrix has
rank one, and z = c⊗r. On a decuplet-only carrier, rank one therefore means D5, and the vacuum question reduces to rank
one against rank above one. ∎

## P0.4 The matching scale — REPRODUCED (two methods, two integrators)

Own SM RGE (two-loop gauge with the top Yukawa at one loop; `p04_run1_output.txt`):
- MS-bar inputs at M_Z (1/α = 127.951, sin²θ = 0.23122, α_s = 0.1180): **5.078×10¹³ GeV** at one loop and
  **4.401×10¹³ GeV** at two loops. The record's i9 gives 4.4014×10¹³.
- The record's couplings at M_t (Buttazzo fits, PDG 2024): 5.171×10¹³ (one loop) and **4.5180×10¹³** (two loops),
  against the record's 4.517990×10¹³.
- DOP853 and fixed-step RK4 agree to all printed digits.

## P0.5 Kinematics for Workstream 2 (`p05_run1_output.txt`)

(a) THEOREM (enumeration). Of all totals base ⊕ (±fibre) over the choices of the task, only (7,7) has p − q ≡ 0 mod 8.
It arises from a Lorentzian base with λ < −¼, in one configuration up to the overall sign: (1,3) + (6,4) and its
negative (3,1) + (4,6). (`p05_kinematics.py` counts each twice, because its flags conf and rel both flip the fibre
sign.) Euclidean bases give (13,1), (5,9), (9,5),
(1,13) (≡ 4) and (14,0), (4,10), (10,4), (0,14).

(b) COMPUTER-ASSISTED. With the Lorentz algebra acting on V through h ↦ aᵀha, a half-spinor of so(V,G₋½) ≅ so(6,4)
is (3/2,½) ⊕ (½,3/2) (8 + 8), from explicit so(10,C) Clifford matrices.

(c) THEOREM. The frame part of P has block determinants (+1,+1) on W₊ = base time ⊕ V₊ and W₋ = base space ⊕ V₋
(base time +1, V₊ +1; base space −1, V₋ −1), so it lies in the identity component of SO(7,7). The frame parts of T and
PT have (−1,−1): they lie in SO(7,7) but not in its identity component.
