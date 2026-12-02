# Test FVS: stability of the two-flux vacuum of S⁵ × S³ against inhomogeneous modes — frozen protocol (27 September 2026)

*Written at the author's request ("freeze both and run them, then commit"). This is Protocol K3 of the KK repair
search (`notes/kk_repair_2026-09-27/SYNTHESIS.md` §3.4). Everything above the marker line at the end is frozen.
Results are appended below it; deviations are recorded there, and the verdict under the frozen rules is reported
first.*

**Not blind (disclosed before freezing).**
- At the derivation stage, Method B and the reconciler found by hand that det M_(k,0) =
  ν₅[ν₅(ν₅ − 112/5) + ρ²(28ν₅/5 − 512/5)], with ν₅ = k(k+4). No scan was run, and no eigenvalue was evaluated at the
  physical ratio.
- A real 3 × 3 matrix with a negative determinant has a negative real eigenvalue. So:
  - the (2,0) harmonic (the S⁵ "lumpy" mode, constant on S³) is tachyonic for every ρ;
  - (3,0) is tachyonic for ρ² < 147/76 (ρ < 1.391).
- The covering-space verdict below therefore confirms rather than predicts. The questions still open at freezing are:
  - the full list of unstable (k, l) at ρ*;
  - which unstable levels survive the quotients N and N3.
- **Pre-freeze review.** An independent referee reviewed this protocol and its script before freezing
  (`notes/ld_fvs_derivations_2026-09-27/FVS_referee_prefreeze.txt`), without running the scored grid. Its items were
  applied:
  - a MARGINAL label for exact zero roots;
  - root counts with multiplicity;
  - C7 and C8 on the script's own sector lists;
  - an in-script symbolic check against Method A's matrix (C2b);
  - the other sectors at every ratio;
  - the frozen-hash requirement;
  - the declarations in §1.3 and §1.4.

## 0. Purpose, rules and inputs

### 0.1 The question

- **The only stable vacuum of the KK line** is option (i) of the flux test (`RESULTS_2026-09-27_flux_stabilisation.md`):
  - M⁴ (flat) × S⁵(a) × S³(b), with F₅ = q₅ vol(S⁵) and F₃ = q₃ vol(S³);
  - a² = 8/q₅², b² = 4/q₃² and Λ = q₅² + q₃²/2;
  - ρ = a/b is free.

  Its stability was checked for the homogeneous moduli only.
- **Q.** Is this vacuum linearly stable against every inhomogeneous perturbation (harmonic k on S⁵, l on S³)?
  - At the KK line's fitted ratio ρ* = 1.327.
  - On the covering space S⁵ × S³, on the null-direction space N = (S⁵ × S³)/ℤ₂, and on the W_B quotient
    N3 = (S⁵/ℤ₃ × S³)/ℤ₂.
- **Why it matters.** An instability that survives the quotient removes the last stable vacuum of the KK line, for N
  and for N3 alike (KK repair synthesis §3.4).

### 0.2 Rules

1. **Freezing.** The sha256 of the prefix up to and including the marker line is checked by `scripts/fvs_run.py` at
   start-up.
2. **Files.** Script `scripts/fvs_run.py`; logs `results/fvs_run_runN_output.txt`, one per run, failed runs kept;
   record `results/fvs_run.json`, with a per-run copy `results/fvs_run_runN.json`. The script checks its frozen hash
   (it must be set) and aborts outside the Codex CPython 3.12 runtime. A crash before the labels are written means
   INVALID.
3. **Derivation inputs, hash-pinned and run as subprocesses (controls C3–C6).** All in
   `notes/ld_fvs_derivations_2026-09-27/`:
   - `FVS_reconcile_check.py` sha256 `da557fc82820942567c6db2a9f8317ec64ef75967e79ac6d672b490d1696b057`: R1, the
     symbolic identity of the two derivations; R2, the 12D verification of the non-scalar sectors;
   - `FVS_A_scalar.py` sha256 `b1ecef570ce351d8861fa622d812b82471732811b8b753a715cfa6aa8d630dce`: gauge invariance,
     the generalised Brown–Dahlen matrix, the literature controls and the other controls.

   The specification is `FVS_reconcile.txt` §3.
4. **Runtime.** Codex CPython 3.12; sympy from `scripts/_deps` for exact arithmetic; numpy.

### 0.3 Model and units

- **Action.** S = (1/2κ²) ∫ √−G [R − 2Λ − F₅²/(2·5!) − F₃²/(2·3!)], with D = 12, F₅ = dC₄ and F₃ = dC₂, and no
  Chern–Simons term.
- **Units.** a = 1 and ρ = a/b, so c₅² = 8, c₃² = 4ρ² and Λ = 8 + 2ρ².
- **Eigenvalues.** ν₅ = k(k+4) and ν₃ = l(l+2)ρ² are the scalar-Laplacian eigenvalues. m2 ≡ m²a², with □φ = m2 φ.
- **Stability** means m2 ≥ 0 for every 4D field.
- All arithmetic in the scalar sector is exact over the rationals. ρ* = 1327/1000.

## 1. The spectrum

### 1.1 The scalar × scalar sector (the only sector that can be tachyonic)

- **Basis.** x = (h̄₅, c̄₅, h̄₃, c̄₃, θ̄₅₃): the trace modes, the form modes and the mixed mode. The mass operator
  satisfies m2 x = M x, with

  ```
  M = [ [ nu3 + 13 nu5/5 + 16,  -2 nu5 (nu5 - 5)/5,  -4 rho^2,                     0,                               0         ],
        [ 32/5,                  nu3 - 3 nu5/5,       0,                            0,                               0         ],
        [ -48/5,                 0,                   nu5 + 7 nu3/3 + 28 rho^2/5,   -2 nu3 (nu3 - 3 rho^2)/(3 rho^2), 0         ],
        [ 0,                     0,                   8 rho^2/3,                    nu5 - nu3/3,                     0         ],
        [ -4/5,                  (nu5 - 5)/5,         -2/3,                         (nu3 - 3 rho^2)/(3 rho^2),       nu5 + nu3 ] ]
  ```

- **Special harmonics.**
  - Drop c̄_s when that sphere's level is 0 or 1.
  - Keep θ̄₅₃ iff k ≥ 1 and l ≥ 1.
  - The number of 4D scalars per (k, l) is 2 + [k ≥ 2] + [l ≥ 2] + [k ≥ 1 and l ≥ 1].
- **Evaluation, per (k, l) and per exact ρ:**
  - the restricted matrix and its exact characteristic polynomial p(x) = det(xI − M_restricted);
  - the root counts, all with multiplicity. They come from the square-free decomposition of p and Sturm counts on
    each factor (sympy's `count_roots` counts distinct roots on a closed interval):
    - the real roots (if fewer than the degree, the level is UNSTABLE-COMPLEX);
    - the roots with x < 0, not counting a root at 0;
    - the multiplicity of the root 0;
    - whether p is square-free;
  - all eigenvalues to 30 digits (`Poly.nroots`, with a numpy fallback that is recorded);
  - the negative and complex root values, and the lowest real part.
- **Zero.** An exact scalar-sector root at 0 makes the level MARGINAL(k, l). det M_(0,0) = 51.2ρ² > 0.
- **Verification in 12D.** The reconciler's gauge-free 12D check verified the scalar sector at (2,0), (1,1) and (2,3).
  The other special harmonics rest on the agreement of Methods A and B and on the sealing rule.

### 1.2 The other sectors (formula level; each is m2 ≥ 0 for every ρ by hand, and verified in 12D by R2)

- **Notation.** μ₅ᵥ = (j+1)(j+3) and μ₃ᵥ = (j+1)²ρ² are the co-exact vector eigenvalues, j ≥ 1, with j = 1 the
  Killing vectors.
- **4D vectors, V-T** (vector_j × scalar_i): m2 = μ_jv + ν_i ∓ c_j √μ_jv. Both branches exist for every j ≥ 1.
- **4D scalars, S-TL** (vector_j × scalar_i with ν_i > 0): m2 = μ_jv + ν_i ∓ c_j √μ_jv for j ≥ 2. For j = 1 only the
  upper branch exists, m2 = ν_i + 2c_j².
- **4D scalars, S-TT′** (vector₅ × vector₃): m2 = μ₅ᵥ + μ₃ᵥ, and μ₅ᵥ + μ₃ᵥ ∓ √(8μ₅ᵥ + 4ρ²μ₃ᵥ).
- **4D scalars, S-TT:** m2 = k(k+4) + l(l+2)ρ² for a TT harmonic of level ≥ 2 on either sphere. The Hopf squashing of
  S⁵ is TT level 2 on S⁵, with m2 = 12 + l(l+2)ρ².
- **Massive spin 2, T2, and 4D vectors, V-L:** m2 = ν₅ + ν₃.
- **Decoupled forms:** the internal Hodge eigenvalues, which are ≥ 0.

- **Ranges.** V-L has k ≥ 1 and l ≥ 1; T2 has (k, l) ≠ (0, 0).
- **Evaluation.** The script evaluates every sector except the decoupled forms, for j and levels up to 20, at ρ*, at
  every robustness ratio and at every band ratio. Any value below −10⁻¹² (float tolerance) means INVALID (a bug), not
  UNSTABLE.

### 1.3 Grid, ratio and quotients

- **Scored.** 0 ≤ k, l ≤ 6 (K3's cutoff), at ρ* = 1327/1000.
- **Recorded, not scored:**
  - every level with max(k, l) ≥ 7 and k, l ≤ 20, at ρ* (exact, with the lowest eigenvalue kept per level);
  - the robustness set ρ ∈ {124/100, 128/100, 13/10, 131/100, 132/100, fsk's 1.3219063098794765 as its exact binary
    rational, 133/100, 135/100}. It covers N's fitted ratios (1.31–1.33) and N3's (1.24–1.28);
  - the band ρ ∈ [0.50, 2.64] in steps of 0.01, in floating point. Its "complex" flag (|Im| > 10⁻⁹ from numpy)
    can give false positives near level crossings; it is a record only.
- **N3's ratio.** N3 is scored at ρ* by convention. Its unstable lists at 124/100 and 128/100 (N3's own fitted range)
  are reported next to its label.
- **Admissible harmonics on the quotients.** These are computed in the script, not taken from K1, which is not run.
  - **Declarations.**
    - The ℤ₃ commutes with the ℤ₂: the group is ℤ₆, and it acts freely.
    - The ℤ₃ is trivial on S³: W_B has no SU(2) part.
    - N's twist acts only on spinors.
    - The form potentials C₄ and C₂ transform by plain pullback.
  - **The ℤ₂ of N** is the simultaneous antipodal map. It preserves orientation on both odd spheres, so the metric,
    the volume forms and the fluxes are invariant. Every scalar-sector field of harmonic (k, l) therefore transforms
    as Y_k Y_l, i.e. by (−1)^{k+l}.
    - So N keeps exactly the (k, l) with k + l even.
  - **The ℤ₃ of N3** is W_B's Hopf action z → ωz on S⁵ ⊂ ℂ³. It is holomorphic, hence orientation-preserving, and it
    commutes with the background. It acts on the bidegree harmonics H^{p,q} (p + q = k) by ω^{p−q}.
    - Level k survives iff Σ_{p−q ≡ 0 (3)} dim H^{p,q} > 0, with dim H^{p,q}(ℂ³) = (p+1)(q+1)(p+q+2)/2.
    - Check: Σ_{p+q=k} dim H^{p,q} = (k+1)(k+2)²(k+3)/12.
    - So N3 keeps the (k, l) with k + l even whose level k has a ℤ₃-invariant harmonic. The invariant dimension is
      recorded per k.
  - A level contributes its full scalar-sector spectrum whenever it has one invariant harmonic, because M depends
    only on (k, l).
  - **Deviations from the specification** (FVS_reconcile.txt §3.4–3.5), declared:
    - The admissible lists are derived here, since K1 is not run.
    - The robustness set is enlarged by 124/100 and 128/100.
    - The specification's optional C10 (rerunning FVS_A_modecheck.py) is dropped, and the number C10 is reused.
    - The specification's §3.4 calls the covering space "N" in one place. Here N is the ℤ₂ quotient.

## 2. Controls (all must pass before the labels count)

- **C0.** The prefix hash; the two pinned derivation scripts.
- **C1.** (0,0) at fsk's ratio gives m2 = 4.13176511110088 and 21.653878124654508, to 10⁻⁸. Also, p_(0,0)(x) equals
  the characteristic polynomial of fsk's K̃⁻¹ diag(320, 48ρ²)/2 identically in ρ, with K̃ = diag(5,3) + ½nnᵀ and
  n = (5,3).
- **C2.** The comparison points at ρ = 77/100, to 10⁻⁷:
  - (0,0): 1.72529559, 17.59494441;
  - (2,0): −2.78708842, 14.32536146, 43.78196696;
  - (0,2): 0.35421419, 10.10838878, 23.08723703;
  - (1,1): 6.77870000, 11.30160975, 31.94763025;
  - (2,3): 6.01692138, 14.47559515, 20.89350000, 29.32933244, 53.07239103;
  - (3,1): 1.45195671, 22.77870000, 27.45643602, 61.11954727;
  - (4,4): 18.36050202, 37.85677694, 46.22960000, 56.75131582, 91.27004522.
- **C2b.** The script's matrix equals Method A's closed-form Sb (FVS_A_report §3.4, the general-n formulas with
  n = (5,3), D = 12, K = 0), symbolically in ν₅, ν₃ and ρ, on the (h̄, c̄) 4 × 4 block. The θ̄₅₃ row is Method B's; it
  is triangular, with eigenvalue ν₅ + ν₃.
- **C3.** `FVS_reconcile_check.py` prints "RECONCILE CHECK overall: PASS". This covers the symbolic A = B identity
  and the 12D verification of the non-scalar formulas.
- **C4–C6.** `FVS_A_scalar.py` prints a SUMMARY line with S1–S4 all PASS. This covers:
  - DFGHM hep-th/0105047 eq. 4.7, exactly;
  - the flat limit of BDM hep-th/0205080 eq. 4.8;
  - Brown–Dahlen 1310.6360 eqs. 109 and 118–119.
- **C7.** The script's own V-T lists (at ρ = 77/100 and at ρ*) contain the Killing × const values 0 (the 21 gauge
  bosons), 2c₅² = 16 and 2c₃² = 8ρ².
- **C8.** The script's own S-TT lists contain the Hopf mode at l = 0, m2 = 12.
- **C9.** A transcription check at formula level: the Freund–Rubin relative mode −2(p−1)²/(q−1) = −18/7 for p = 4,
  q = 8. This is fsk F2; it is not a check of the two-flux system.
- **C10.** The quotient counting check Σ_{p+q=k} dim H^{p,q} = (k+1)(k+2)²(k+3)/12 for k ≤ 20, and the invariant
  dimensions 0, 8 and 20 at k = 1, 2 and 3 (the triality-0 dimensions of the 6, 20′ and 50).

## 3. Labels

- **For each space X ∈ {S⁵ × S³, N, N3}**, over the admissible (k, l) of the scored grid at ρ*:
  - **UNSTABLE(list)** if any level has a negative or a complex root. The list gives each such (k, l), tagged UNSTABLE
    or UNSTABLE-COMPLEX, with its negative and complex root values;
  - otherwise **MARGINAL(list)**, if any level has an exact root at 0;
  - otherwise **STABLE**.
- **INVALID** if any control fails, or if any non-scalar-sector value falls below −10⁻¹² at any evaluated ratio.
- **The FVS verdict** is the triple (label on S⁵ × S³, label on N, label on N3).
  - "The KK line has no stable flux vacuum" is stated iff the verdict is not INVALID and N and N3 are both UNSTABLE.
  - MARGINAL does not count as unstable.

## 4. Stated priors (after the disclosure above)

| outcome | prior |
|---|---|
| controls pass | 95 % |
| S⁵ × S³ UNSTABLE (at least (2,0)) | 99 % |
| N UNSTABLE ((2,0) has k + l even) | 99 % |
| N3 UNSTABLE (level 2 has the invariant U(3) octet) | 97 % |
| the non-scalar sectors all non-negative | 97 % |

## 5. What the outcomes mean

- **N and N3 UNSTABLE.** The two-flux vacuum is a saddle: the S⁵ lumpy mode rolls.
  - This is the known instability of flux compactifications on S^q with q ≥ 5 in de Sitter and in the flat limit
    (Bousso–DeWolfe–Myers hep-th/0205080; the flat limit gives −2.138 at k = 2, control C5). In AdS (DeWolfe et al.)
    the k = 2 mode lies above the BF bound. Here it appears in the product with S³, and the S³ factor does not cure
    it.
  - The KK line then has no stable vacuum at all:
    - the only ratio-fixing flux (Freund–Rubin) is unstable in its relative mode;
    - the only ratio-free flux vacuum is unstable in its lumpy mode;
    - the KK repair search closed the other stabilisers (curvature-squared terms, Casimir energy, the full spectral
      action).
  - Any further use of N or N3 needs a stabilisation mechanism from outside the construction.
- **N3 STABLE while N is UNSTABLE.** The ℤ₃ removes every unstable level. N3 would then be the one stable geometry on
  the line.
- **STABLE on N.** It contradicts the disclosure, and would indicate an error in the derivation or in this script.

(Results follow below; nothing above this line was edited after the run.)


## Results (27 September 2026)

**Verdict under the frozen rules: (UNSTABLE, UNSTABLE, UNSTABLE)**, on S⁵ × S³, on N and on N3. Every control passes,
and every non-scalar sector is non-negative at every evaluated ratio. So **the KK line has no stable flux vacuum**.
As disclosed before freezing, this confirms rather than predicts on the covering space. The two open items came out
as follows:
- **The full unstable list at ρ\*.** Only (2,0) and (3,0). No other level with k, l ≤ 20 has a negative or complex
  root.
- **Quotient survival.** (2,0) survives both quotients; (3,0) is removed by the ℤ₂ (k + l odd).

### Files, hashes, run

- **Protocol prefix** `0bb9ac3664e15df100e96a0fddb3efe4e507186ba8bbe7ffbbced8268fc53da8`, checked at start-up (PASS).
- **Script** `scripts/fvs_run.py` (`3479e365…a498a`, the same at the start and the end of the run).
- **Pinned derivation scripts:** `FVS_reconcile_check.py` and `FVS_A_scalar.py` (PASS).
- **Log** `results/fvs_run_run1_output.txt`; **record** `results/fvs_run.json`, with the per-run copy
  `results/fvs_run_run1.json`.
- Run 1 (187 s) is the only run. There are no deviations.

### Controls (all PASS)

| control | result |
|---|---|
| C1 | (0,0) at fsk's ratio: 4.13176511110087 and 21.65387812465451; the characteristic polynomial equals fsk's K̃⁻¹Hess/2 identically in ρ |
| C2 | the seven comparison points at ρ = 77/100, max deviation 4.6 × 10⁻⁹ |
| C2b | the (h̄, c̄) block equals Method A's closed-form Sb, symbolically in ν₅, ν₃ and ρ |
| C3 | `FVS_reconcile_check.py`: RECONCILE CHECK overall PASS (155 s) |
| C4–C6 | `FVS_A_scalar.py`: S1–S4 PASS (DFGHM, BDM flat limit, Brown–Dahlen) |
| C7, C8 | the Killing × const values 0, 16 and 8ρ², and the Hopf mode 12, found in the script's own sector lists |
| C9 | −18/7 (transcription) |
| C10 | the harmonic dimensions check; ℤ₃-invariant dimensions for k = 0…6 are 1, 0, 8, 20, 27, 70, 120 |

### The scored grid at ρ* = 1327/1000 (0 ≤ k, l ≤ 6)

- **Negative eigenvalues** (exact characteristic polynomials; square-free; every other root real and positive):

  | level | admissible on | negative eigenvalue m²a² | other eigenvalues |
  |---|---|---|---|
  | (2,0) | S⁵ × S³, N, N3 | **−2.63155839296204881063670365307** | 18.532, 45.961 |
  | (3,0) | S⁵ × S³ only (k + l odd) | **−0.0326161710861539723826519767674** | 27.723, 61.171 |

- **Every other level** has all roots real and positive. The smallest are:
  - (0,2): 0.8817 (the S³ lumpy mode);
  - (2,1): 2.5855;
  - (0,0): 4.1533 (the homogeneous moduli);
  - (4,0): 4.6524.
- There are no zero roots (no MARGINAL levels).
- **The other sectors** have minimum m² at ρ* (levels ≤ 20):
  - V-T 0 (the massless gauge bosons);
  - S-TL 9.33, S-TT′ 4.38, S-TT 12.0 (the Hopf mode);
  - T2 5.0, V-L 10.28.

### Labels

| space | admissible levels (k, l ≤ 6) | label | unstable |
|---|---|---|---|
| S⁵ × S³ | 49 | UNSTABLE | (2,0) at −2.6316, (3,0) at −0.0326 |
| N = (S⁵ × S³)/ℤ₂ | 25 | UNSTABLE | (2,0) |
| N3 = (S⁵/ℤ₃ × S³)/ℤ₂ | 22 | UNSTABLE | (2,0) |

### Records (not scored)

- **Tail.** No level with max(k, l) ≥ 7 and k, l ≤ 20 has a negative or complex root at ρ*.
- **Robustness set.** At every ratio in {1.24, 1.28, 1.30, 1.31, 1.32, 1.3219, 1.33, 1.35} the labels are the same:
  S⁵ × S³ unstable at (2,0) and (3,0), and N and N3 unstable at (2,0).
  - So N3 at its own fitted ratios (1.24, 1.28) is unstable at (2,0).
- **The band ρ ∈ [0.50, 2.64]:**
  - (2,0) is unstable at every ratio;
  - (3,0) is unstable for ρ ≤ 1.39, which matches the disclosed ρ² < 147/76;
  - (2,1) is unstable for ρ ≤ 0.95, and (2,2) for ρ ≤ 0.59.
  - Nothing else is unstable anywhere in the band.

### What it means

1. **The two-flux vacuum is a saddle, for every radius ratio.** The S⁵ "lumpy" mode (2,0), a quadrupolar deformation
   of S⁵ that is constant on S³, has m² = −2.63/a².
   - With the fitted 1/a = 4.8 × 10¹⁷ GeV, the tachyon has |m| ≈ 1.6/a ≈ 8 × 10¹⁷ GeV. The vacuum decays at the KK
     scale.
   - This is the flat-space version of the known instability of flux compactifications on S^q with q ≥ 5
     (Bousso–DeWolfe–Myers). The S³ factor does not cure it.
2. **The quotients do not remove it.** The mode has k + l = 2, so it is even under N's antipodal ℤ₂. Its U(3) octet
   component z_i z̄_j is invariant under W_B's ℤ₃, so it survives N3.
   - The ℤ₂ does remove (3,0). On N and N3 the only unstable level is (2,0).
3. **The KK line has no stable vacuum left.**
   - The ratio-fixing Freund–Rubin flux is unstable in its relative mode (the flux test).
   - The ratio-free two-flux vacuum is unstable in its lumpy mode (this test).
   - The KK repair search closed the other stabilisers: curvature-squared terms, Casimir energy and the full spectral
     action.
   - Any further use of N or N3 as a Kaluza–Klein space needs a stabilisation mechanism from outside the
     construction, for example branes or an explicit potential for the lumpy mode.
   - The kinematic results (PS gauge fields from the isometries, universal couplings on the finite family) do not
     depend on a vacuum and stand. What falls is the claim that the geometry supports them dynamically.
