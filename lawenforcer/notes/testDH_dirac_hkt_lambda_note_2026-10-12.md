# Test DH: does the Dirac/HKT reduction force λ = −½ in every dimension, for every observer? -- frozen protocol (12 October 2026)

*Written at the author's request of 12 Oct 2026 ("do the literature check first, then freeze the gate"), from the
exploratory finding of the same day (memory note lambda-dirac-hkt-2026-10-12; scratch script `lam_dirac.py`, not in
the repo).*
- *The author's instruction is taken as the approval to freeze and run.*
- *Refereed before the freeze (12 Oct; `notes/test_dh_2026-10-12/referee_2026-10-12.txt`). Must-fix M1–M3 and should-fix
  S1–S7 were adopted in the text marked "referee".*
- *Everything above the marker line at the end is frozen. Results are appended below it. Deviations are recorded
  there as deviations, and the verdict under the frozen rules is always reported first.*

## 0. Purpose, rules and inputs

### 0.1 The question

The programme's fibre metric on Sym²T*ₓX at a Lorentzian metric q of dimension n is

  G_λ(h, k) = tr(q⁻¹h q⁻¹k) + λ tr(q⁻¹h) tr(q⁻¹k).

AX-LAMBDA fixes λ = −½. The 10 Oct gauge characterisation (`notes/lambda_from_geometry_2026-10-10/NOTE.md`;
`gauge_metric_paper/`) exchanges it for a gauge premise. Gate 588 (HKT) and Gate 603 (bridge necessity) found:
- the restriction bridge transports every λ, so it selects nothing;
- the HKT momentum match is a d = 3 coincidence (588 K4 fired);
- no Lorentz-natural observer exists, so no universal local bridge can be built from the ontology alone (603 EXIT N).

The 10 Oct cosmology brainstorm (B3) found that the Schur complement over the lapse gives λ₃ = λ/(1+λ). It called
this "a choice of bridge" whose cost is "a gauge choice (harmonic time)".

**The claim under test (claim DH).** Fix any unit timelike u for q (q(u,u) = −1). Let N_u = {u♭⊙ξ} be the normal
velocities (lapse and shift directions), and let W_u = {p ∈ Sym²TₓX : p(u♭, ·) = 0} be its annihilator in the
momenta, the surface of Dirac's primary constraints π^{0μ} = 0. Then:
- **(i) bridge identity.** The inverse of the co-metric G_λ⁻¹ restricted to W_u equals the Schur complement of G_λ over
  N_u, as forms on Sym²/N_u. In other words, "reduce over lapse and shift" is the restriction to the primary-constraint
  surface. This is the standard block-inverse lemma, valid for any nondegenerate form (referee M1).
  - Restricting to π^{0μ} = 0 is equivalent to fixing the normal velocities at their stationary values. At λ = −½ these
    are ḣ₀₀ = −tr ḣ_S and ḣ₀ᵢ = 0, the ultralocal time part of de Donder gauge.
  - So B3's choice is not removed: it moves into AX-KIN (referee M2).
- **(ii) dimension-free coefficient.** In the orthonormal spatial frame of u, that reduced velocity form is
  tr(st) + μ tr s tr t with μ(λ) = λ/(1+λ), for every n. The restricted momentum form is
  tr(st) + I_n(λ) tr s tr t, with I_n(λ) = −λ/(1+nλ) = I_d(μ(λ)), where d = n − 1.
- **(iii) selection.** The GR/HKT velocity coefficient −1 (K_ijK^ij − K²; equivalently the momentum coefficient
  −1/(d−1)) is reached exactly when λ = −½, uniquely and in every n.
- **(iv) observer-uniform.** By Lorentz covariance, (i)–(iii) hold for every u. So the condition "for every observer,
  the constrained co-metric is the HKT co-metric" is Lorentz-covariant and selects no observer. Each instance still uses
  u's foliation, and P2 presupposes one (referee S3).

**What claim DH would and would not establish.**
- If it holds, AX-LAMBDA is exchanged for **AX-KIN**: "the fibre co-metric, restricted to the primary-constraint
  surface, is gravity's kinetic co-metric". AX-KIN is used together with the sourced theorems HKT (with
  Teitelboim) and Dirac's primary constraints (premises P2, P3 below).
- The exchange is dimension-free and observer-uniform.
  - It bypasses Gate 588's d = 3 coincidence with a different bridge (velocity to velocity, or momentum to momentum).
  - It sidesteps Gate 603's obstruction by quantifying over all u: no observer is selected, but each instance uses u's
    foliation.
- It is still an exchange, not a deletion. Under Gates 588/603 the ledger reduction count stays 0 unless AX-KIN is
  derived from F0-Y/F1-G, and this test does not attempt that.

### 0.2 Premises (declared; not tested here)

- **P1 = AX-KIN** (declared): as above.
- **P2** [L, sourced]. Hojman–Kuchař–Teitelboim, Ann. Phys. 96 (1976) 88; Teitelboim, Ann. Phys. 79 (1973) 542. For a
  time-reversible canonical representation of the hypersurface-deformation algebra with (γ_ij, π^ij) as the only
  canonical variables, the ultralocal kinetic co-metric is ∝ π·π − π²/(d−1). In d = 3 this is the theorem. For
  general d it is the standard ADM form; it is used only as the GR value. Inverse (velocity) form: K·K − K².
- **P3** [L, standard]. The momenta of lapse and shift vanish (primary constraints), because a generally covariant
  action contains no time derivatives of g_{0μ}. Equivalently, the physical momentum space at an observer u is W_u.
  - In GR this holds because the Lagrangian is degenerate on N_u. G_λ is not degenerate there, so identifying W_u with
    the physical momenta of the fibre co-metric is part of AX-KIN, not a consequence of P3 (referee M2).
  - Only the ultralocal trace/traceless ratio is compared. The class of ġ modulo N_u is γ̇ᵢⱼ, not
    Kᵢⱼ = (γ̇ − £_Nγ)/2N, but shift derivatives and the 1/N and √γ factors do not change the ratio (Gate 588 rails;
    referee S4).

### 0.3 Literature check (12 Oct 2026, before freezing)

Searches (web, extended mode): the 4D DeWitt supermetric versus the ADM supermetric via the lapse; the DeWitt metric
on spaces of Lorentzian metrics; the DeWitt parameter fixed by canonical analysis or the primary constraints;
Giulini's superspace papers; Dasgupta–Loll; Kuchař's Lagrangian HKT.

| source | what it has | bearing on claim DH |
|---|---|---|
| HKT 1976; Teitelboim 1973; Kuchař, J. Math. Phys. 15 (1974) 708 | the 3D supermetric is fixed by path independence | P2 (3D side only) |
| Giulini, "The superspace of geometrodynamics", GRG 41 (2009) 785, arXiv:0902.3923, §1 and §4.4 | the WDW velocity parameter at its GR value 1 is "the only value compatible with 4-dimensional diffeomorphism invariance"; §4.4 cautions that the uniqueness needs extra assumptions | the 3D statement, known; nothing on a 4D fibre metric |
| Giulini, PRD 51 (1995) 5630, gr-qc/9311017; Giulini–Kiefer, PLA 193 (1994) 21 | signature of the superspace metric; attractivity versus the WDW parameter | already in the record (B2) |
| Vilkovisky, NPB 234 (1984) 125; Giacchini–de Paula Netto–Shapiro, PRD 102 (2020) 106006 | −½ from the highest-derivative term (minimal gauge) | already in the record (paper (b)) |
| **Knopki–Kuntz, arXiv:2511.15466 (v1, Nov 2025)** [NEW to the record] | field-space metric ½(gg + gg + λ_KK gg) (eq. 1.3, read from the arXiv text), so λ_KK = 2λ. A measure-sector RG in the DeWitt truncation has a UV-attractive fixed point at λ_KK = −1 (**λ = −½**) and a singular point at λ_KK = −½ (λ = −¼). Unitarity requires λ_KK < −½, i.e. **λ < −¼: exactly the (6,4) ray**. The whole unitary domain flows to −½ in the UV | an independent, quantum route to the same point and the same ray. It is a one-loop measure-only truncation; journal publication was not verified |
| **Liu–Marolf–Santos, JHEP 05 (2024) 087, arXiv:2310.08555** [NEW to the record] | in Euclidean saddles, path-integral stability agrees with thermodynamic stability exactly for the DeWitt parameter α ∈ (−2, −2/d). It fails for α > −2/d (definite) and dramatically for α < −2 | with α = 2λ this is λ ∈ (−1, −1/n). The scale is inferred from the definiteness threshold −2/d, assuming the form ½(gg + gg + α gg) with d the spacetime dimension; GR then sits at α = −1, as the abstract's "prior rule" says. The normalisation still has to be checked in the body. That is the window on which the Schur-reduced form is indefinite (B3, and C6 below) |
| Dasgupta–Loll, NPB 606 (2001) 357 | conformal divergence cancelled for a DeWitt constant C < −2/d | the same indefinite ray, from the measure |
| Perlov, PLB 743 (2015) | a "4D supermetric" for 4D slices of a 5D split | not this object |

**Not found:** any statement that the n-dimensional fibre co-metric restricted to π^{0μ} = 0 (equivalently, the Schur
complement over lapse and shift) gives λ/(1+λ), and so λ = −½ in every dimension and for every observer.
- The result is an elementary two-line computation: "elementary; no source located". No novelty is claimed.
- The search was limited. Not read in full: DeWitt 1967 (II, III); Kuchař 1974; Kuchař, "Kinematics of tensor fields
  in hyperspace" I–II, J. Math. Phys. 17 (1976) 777, 792; Mazur–Mottola, NPB 341 (1990) 187; Hořava–Melby-Thompson.

### 0.4 Pre-freeze inventory (no blindness claimed)

- The scratch script evaluated (i) and μ(λ) = λ/(1+λ) symbolically for n = 3–6 with the rest observer. The outcome
  of C1–C2 is therefore expected. This is a confirmatory certification, not a blind test.
- Its momentum-coefficient extraction was wrong (the dual-basis factor of 2), and it is superseded by C3 here.
- The certificate itself was dry-run only at n = 3 with the rest observer, for plumbing (section 0.5, rule 3; dry
  records run1–run3, the last after the referee fixes).
- The referee ran a scratch copy on O3/O4 at n = 4 and 5. It passed C1–C5.

### 0.5 Rules

1. **Freezing.** Nothing above the marker changes after freezing.
   - The frozen record is the sha256 of the raw bytes up to and including the marker text (not its newline). The
     marker occurs exactly once.
   - The file is LF and is never re-saved after the freeze. Results are appended in binary mode.
2. **Script.** `scripts/dh_check.py`, standard library only: `fractions.Fraction` and exact Gaussian elimination. No
   floating point enters any check.
   - At start-up it checks the frozen-prefix hash, and it refuses a real run until EXPECTED_SHA is set.
   - Interpreter: the Codex 3.12 runtime.
3. **Records.**
   - Log: `results/dh_check_runN_output.txt`. Record: `results/dh_check_runN.json`.
   - A dry run (DH_DRY=1) restricts to n = 3 with the rest observer, and writes only to `notes/test_dh_2026-10-12/dry/`.
   - Failed runs are kept.

## 1. Objects and conventions

- **Dimensions:** n ∈ {3, 4, 5, 6, 7}, with d = n − 1.
- **Basis of Sym²T*:** E_ii, and E_ij + E_ji for i < j. Velocities h are matrices. Momenta p act by p(h) = Σ p^{μν}h_{μν}.
  - Gram matrix: 𝔊_ab = G_λ(E_a, E_b).
  - The co-metric of a functional f, with f_a = f(E_a), is fᵀ𝔊⁻¹f.
- **Frames.** Each case is a pair (q, L).
  - q = AᵀηA, with η = diag(−1, 1, …, 1).
  - L is a rational Lorentz matrix (Lᵀ η L = η), and the q-orthonormal frame is e_μ = A⁻¹L ε_μ.
  - The observer is u = e_0.
  - Normal velocities: N_u = span{e_0♭⊙e_μ♭}, with e♭ = q e.
  - Spatial complement: S_u = span{e_i♭⊙e_j♭ : 1 ≤ i ≤ j ≤ d}.
  - Constrained momenta: W_u = span{e_i⊙e_j : 1 ≤ i ≤ j ≤ d}. Each such p satisfies p(u♭, ·) = 0.
- **Observer cases** (per n):
  - O1: A = 1, L = 1 (rest).
  - O2: A = 1, L = a rational boost along x¹ (γ = 5/3, γβ = 4/3).
  - O3: A = 1, L = O2's boost composed with a rational rotation in the (x¹, x²) plane (cos = 3/5, sin = 4/5), then a
    boost along x² (γ = 13/12, γβ = 5/12).
  - O4: A = a fixed upper-triangular rational matrix with unit diagonal and entries 1/2, −1/3, 2/5, … above it
    (generic coordinates), L as in O3.
- **λ samples (per n).** The 21 values −3, −2, −3/2, −5/4, −4/5, −3/4, −2/3, −3/5, −1/2, −2/5, −1/3, −1/4, −1/5,
  −1/6, −1/8, 0, 1/7, 1/2, 1, 2, 5. A value is dropped for that n when λ = −1/n (G degenerate) or when λ = −1 (the
  normal block is degenerate; no sample equals −1). This leaves 20 values for n = 3–6 and 21 for n = 7.
- **Exactness of "every λ".**
  - The Schur complement S(λ) = A − B C(λ)⁻¹Bᵀ has entries P(λ)/det C(λ), with deg det C ≤ n and deg P ≤ n + 1.
  - The claimed form T(λ) = A₀ + (λ/(1+λ)) B₀ gives a difference (S − T)·det C·(1+λ), a polynomial of degree ≤ n + 2.
  - Its vanishing at ≥ n + 3 admissible samples therefore proves the identity for all λ off the singular set.
  - Max n + 3 = 10 ≤ 20, and the script asserts the count. A shortfall makes the run INVALID.
  - C3 for every λ follows from the C1 lemma, C2 and the identity I_d∘μ = I_n (referee S1).
  - Uniqueness in C4 for every λ: μ and I_n are Möbius maps, so injective.

## 2. Checks (exact)

| check | content | pass condition |
|---|---|---|
| C0 | integrity: prefix hash, interpreter, every case's L satisfies LᵀηL = η, q(u,u) = −1, and the frame is q-orthonormal | all hold |
| C1 | implementation check of the standard block-inverse lemma (i); it cannot fail if the code is correct: with D_ab = p_a(h_b) (p_a ∈ W_u basis, h_b ∈ S_u basis) and M_W the co-metric Gram on W_u, require Schur_S(𝔊) = D M_W⁻¹ Dᵀ | exact equality for every n, case and admissible λ |
| C2 | velocity coefficient (ii): Schur_S(𝔊)(h(s), h(t)) = tr(st) + μ tr s tr t with μ = λ/(1+λ), on the symmetric unit basis of s, t ∈ Sym²(ℝ^d) | exact, every n, case and λ; admissible count ≥ n + 3 |
| C3 | momentum coefficient (ii): M_W(p(s), p(t)) = tr(st) + I_n(λ) tr s tr t, and I_d(λ/(1+λ)) = I_n(λ) evaluated at every admissible λ (both sides are degree-(1,1) rational, so 3 samples prove it) | exact, every n, case and λ |
| C4 | selection (iii), computed: the set of admissible samples at which the computed Schur form equals tr(st) − tr s tr t is exactly {−½}, and so is the set at which M_W equals tr(st) − tr s tr t/(d−1); for every n and case. Every λ: the Möbius argument of section 1 | both sets equal {−½} everywhere |
| C5 | controls (must reproduce the record) | (a) the plain restriction of G_λ to S_u is tr(st) + λ tr s tr t (Gate 603 T4: it transports λ); (b) Gate 588's velocity-to-momentum match λ = −1/(n−2) equals −½ only at n = 4; (c) the nonzero fixed point of I_n is −2/n, which equals −½ only at n = 4 |
| C6 | context (cannot change the verdict): the inertia of the Schur-reduced form at the λ samples; record the interval on which it is indefinite, and compare with (−1, −1/n) | reported |

## 3. Decision rules

- **INVALID** if C0 or C5 fails. The certificate does not reproduce the record, so no verdict.
- **EXIT F: FORCED UNDER AX-KIN, DIMENSION-FREE, OBSERVER-UNIFORM** if C1, C2, C3 and C4 pass for every n ∈ {3,…,7} and
  every case O1–O4.
- **EXIT D: DIMENSION- OR OBSERVER-SPECIFIC** if C1 passes everywhere but C2, C3 or C4 holds only for some n or some
  cases. Report where.
- **EXIT X: BRIDGE FAILS** if C1 fails anywhere, if C4 fails anywhere, or if C2 or C3 fails in every n and case.
- A sample shortfall makes the run INVALID (referee S2).
- **Rails** (apply to any exit):
  - Never write "derived from the ontology" or "λ is forced" without naming AX-KIN, P2 and P3.
  - The ledger reduction count under Gates 588/603 stays 0.
  - The Knopki–Kuntz and Liu–Marolf–Santos results are outside support, not part of the verdict.
  - P2 is a theorem only for d = 3. Statements for other d use the ADM GR form.

## 4. Stated priors (before running)

- EXIT F about 97 %; EXIT X, from an implementation error in the frames, about 3 %.

## 5. What the test can and cannot conclude

- **EXIT F.** "For every observer, Dirac's constrained co-metric equals HKT's" holds exactly when λ = −½, in every
  dimension.
  - B3's choice is relocated into AX-KIN, not retired.
  - Gate 588's d = 3 coincidence is bypassed by a like-with-like bridge.
  - It supports a short proposition for the gauge-metric paper.
- **Not concluded:** that AX-KIN follows from the ontology; anything about the quantum measure; anything about matter.

## 6. Implementation

- **`scripts/dh_check.py`** (the guard runs before any log file is opened; referee S6):
  - guard and records;
  - exact linear algebra (inverse, Schur complement, symmetric inertia by congruence);
  - frames O1–O4;
  - C0–C6 in order;
  - decision.
- It writes `results/dh_check_runN.json` and its log.

(Results follow below; nothing above this line was edited after the run.)



## Freeze record (appended 12 October 2026, at freezing)

- **Prefix sha256** (up to and including the marker text): `341e8f68c60635337fa09d7f889012df663ffb8ec0919b76f1d10f79e793b09a`.
- **Approval.** Frozen on the author's instruction ("do the literature check first, then freeze the gate", 12 Oct).
  Refereed before the freeze; the report and its disposition are in `notes/test_dh_2026-10-12/referee_2026-10-12.txt`.
- **Start-up check.** `scripts/dh_check.py` (EXPECTED_SHA) checks the prefix at start-up and refuses a real run otherwise.
- **Dry-run records (pre-freeze; section 0.4):** `notes/test_dh_2026-10-12/dry/dh_check_run1`–`run3` (n = 3, O1 only).
- **Interpreter:** the Codex 3.12 runtime (`<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe`), standard library only.


## Results: Test DH (run 1, 12 October 2026)

- **Script:** `scripts/dh_check.py` (sha256 a73f1bc2...7485). Prefix check passed (341e8f68... = EXPECTED_SHA); Codex 3.12.14,
  standard library only; 8 min 47 s.
- **Records:** `results/dh_check_run1.json` (sha256 6e362c8e...3aec), `results/dh_check_run1_output.txt` (df379d0c...364b).
- **Checks:** C0 PASS, C1 PASS, C2 PASS, C3 PASS, C4 PASS, C5 PASS; no failure line in the log.
  - n = 3, 4, 5, 6, 7, cases O1–O4, 20 admissible λ (21 at n = 7):
    - the Schur-reduced velocity form is tr(st) + (λ/(1+λ)) tr s tr t exactly;
    - the constrained momentum form is tr(st) + I_n(λ) tr s tr t exactly.
  - The GR form K·K − K² and the HKT form π·π − π²/(d−1) are hit at exactly {−½} in every n and every case.
  - C5 reproduces the record:
    - Gate 588's match λ = −1/(n−2) gives −1, −½, −⅓, −¼, −⅕;
    - the trace-reversal point −2/n gives −⅔, −½, −⅖, −⅓, −2/7.
    - Both equal −½ only at n = 4.
  - C6 (context): the reduced form is indefinite at exactly the samples in (−1, −1/n), for every n. That is
    Liu–Marolf–Santos's α ∈ (−2, −2/d) under α = 2λ.

**VERDICT: EXIT F — FORCED UNDER AX-KIN, DIMENSION-FREE, OBSERVER-UNIFORM.**

Reading, under the frozen rails:
- λ = −½ is the unique DeWitt parameter for which, for every observer and in every dimension, the fibre co-metric
  restricted to the primary-constraint surface π^{0μ} = 0 is the GR/HKT kinetic co-metric.
- This is an exchange, AX-LAMBDA ⇝ AX-KIN (+ P2 HKT, + P3 Dirac), with ledger reduction 0 under Gates 588/603.
- Per referee M2, the content of AX-KIN includes that restricting the non-degenerate G_λ to π^{0μ} = 0 is physical.
  At λ = −½ that is the ultralocal time part of de Donder gauge.
- Relative to the 10 Oct paper's premise (null gauge modes, minimal gauge), it is a second, canonical
  characterisation. It does not bypass the premise.
- It does give three things:
  - a dimension-free replacement for Gate 588's d = 3 coincidence;
  - an observer-uniform statement;
  - a reason why GR's hypersurface-deformation algebra and the programme's −½ are the same number.
- Outside support (not part of the verdict): Knopki–Kuntz's measure RG (UV fixed point at −½, unitarity ⟺ λ < −¼)
  and Liu–Marolf–Santos's stability window (−1, −1/n).
