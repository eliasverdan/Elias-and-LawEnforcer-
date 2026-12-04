# Two checks on the family number: a lower bound of three, and the H8 tight index (13 November 2026)

*The author's request (13 Nov): revisit the family number, in the spirit of the retracted ℤ₃ Wilson-line result; then
"do both the three family lower bound and h8 check".*
- *Exploratory, not pre-registered, **unrefereed**. Forked side session. No record file was edited; nothing committed.*
- *Reports (agents): `nmin/REPORT_NMIN.txt`, `h8t/REPORT_H8T.txt`, with their scripts and outputs. This note is the
  main session's summary; I read the decisive output lines of both and checked the items marked "by hand".*
- *Tags: [R] record, [C] computed, [A] argued, [I] my inference.*

## 0. Result

Neither check derives or singles out three families.

| check | verdict | one line |
|---|---|---|
| NMIN: "three is the least family number for which the benchmark's 38 zeros can be gauge-protected" | **NMIN-CONDITIONAL** | the arithmetic holds; as a bound it needs a principle the record does not contain |
| H8T: "the tower bound ⌈5N_f/3⌉ is tight only when 3 divides N_f" | **H8T-NO-TIGHT** | the bound is never tight at N_f = 3; the true minimum is 2·N_f for every N_f |

## 1. Why these two

Record check first [R]: every route of the Wilson-line kind is closed (`../counting_route_2026-10-27/NOTE.md`;
`../old_ideas_audit_2026-10-25/working/A_phase1_2_ideas.txt` G1–G9; `../topology_2026-09-25/`). The structural reason
[I]: with identical 16s every anomaly or consistency condition is additive in N, so it can give "k divides N" at best.
Exactly three needs N to be a dimension, an index, or squeezed between bounds. Two items were not closed:
- the gauged ℤ₃ adopted on 11 Nov (`../fermion_number_fix_2026-11-11/`), whose table shows no protecting subgroup at
  N = 1, 2, never stated as a bound;
- the tight-index observation of the 25 Oct audit (`B_recent_record.txt` l.146–153), never run.

## 2. Check NMIN

- **Arithmetic** [C: `nmin/nmin_a1_run1_output.txt`; N = 2, 3 lines checked by hand]. Family-universal abelian
  symmetries form the torus of X and PQ. An operator of charge (A, B) is neutral under every anomaly-free element iff
  A ≡ 0 mod 2N and A + B ≡ 0 mod 4N.
  - N = 1: none of the 38 can be forbidden.
  - N = 2: 32 can; the six with X = ±8 (R⁴, R²L², L⁴ and conjugates) cannot, with any PQ or centre admixture.
  - N ≥ 3: all 38 can; at N = 3 the ℤ₃ of X is the unique cyclic choice modulo the centres.
- **Instantons** [C for the selection rules; coefficients not computed]: they regenerate all 38 at N = 1, the six at
  N = 2, none at N = 3. This is the same fact as the anomaly result, not independent evidence.
- **Exactness is not needed numerically** [A]. exp(−2π/α₂) at the boundary is 10⁻¹³⁹ to 10⁻¹⁰⁴; the record's
  tolerance anchors (B1T 2.9e-3, B3 about 1e-4) are more than 100 orders above. The benchmark's own tolerance to the
  charged quartics was estimated, not computed.
- **The missing principle** (GP): every declared zero must be enforced by an exact gauge symmetry. It is not in SPEC;
  the benchmark does not apply it uniformly at N = 3 either (PQ-charged zeros; parity not gauged).
- **Also** [R, A]: the bound is empirically empty (N = 1, 2 already fail on neutrino data) and generic to the content.
- **Not done:** the engine was not loaded; quantum-gravity literature not read at source; family-non-universal and
  non-abelian symmetries argued only.

## 3. Check H8T

- **Reproduced** [C]: the 20 signed K-types of I(16); 255 proper θ-stable q; three reach |W(l,t)¹| = 12.
- **Obstruction** [C exhaustive; A for the reason, checked by hand]. In the good range λ has all coordinates ±½, so it
  cannot be orthogonal to both e_i − e_j and e_i + e_j. The three q with 12 (and the three with 8) have Levi factors
  containing such a pair, so they carry no tower with the 16's infinitesimal character. The largest index-carrying
  towers have 10 index K-types, and there are two.
- **Minimum** [C, exact integers, brute force confirms N_f ≤ 3]: T_min(N_f) = 2·N_f for N_f = 1..6, unique solution
  N_f·(T_a + T_b), closed under parity composed with conjugation. T_min/N_f = 2 for every N_f.
- **Consequence for the record** (proposed, not applied): H8 NOTE Proposition 4 item 3 can be sharpened to "at most 10
  index K-types; at least 2·N_f index-carrying towers; attained for every N_f". The verdict OPEN-GENERIC is unchanged.
- **Limits:** index condition only (necessary). The full K-character condition fails for the index towers alone and
  needs index-zero towers, not constructed; Remark 5 stays argued. Sign rule derived and checked against the Blattner
  formula on all 304 × 20 coefficients; theorems taken from the record's secondary notes.

## 4. Two side computations from the same day [I, by hand, unverified]

- Colour–family locking: the Pati–Salam colour centre is ℤ₄ and the adopted ℤ₃ is a direct factor beside it; nothing
  locks family number to colour.
- The gamma-traceless vector-spinor of the fibre (the 144) carries a net three of the quark-doublet index, but as three
  anti-doublets plus chiral colour sextets and octets: not three families.

## 4a. Is the gauge-protection principle forced? (13 Nov, second request; unrefereed)

*The author: "if we can show that this is in fact a real requirement, and somehow the framework forces it, it would at
least give a strong basis for the 3 generations." Reports: `gp/REPORT_GP_LIT.txt` (literature, about 33 papers
downloaded to `gp/lit/`), `gp/REPORT_GP_FRAMEWORK.txt` (record and small computations). Main-session check:
`gp/gp_quintics.py`. I read the decisive sections of both and checked the theory.txt quotation at source.*

**Answer: not forced, from outside or from inside. Overall GP-CONSISTENT-NOT-FORCED.**

- **From general physics** [L, text read unless said]. "No global symmetries" is proved in AdS/CFT only, and its
  authors say approximate symmetries are not excluded. An anomalous U(1) broken by instantons is not an exact symmetry,
  so nothing is forbidden at N = 1, 2. Every quantitative result is a lower bound on the breaking (10⁻²⁵⁰ to
  10⁻³·⁵ᵉ⁸ at 1.5e15–1e17 GeV). The accidental-symmetry principle is stated as a model-building guide. Krauss–Wilczek
  and Ibáñez–Ross were not read at source.
- **Precedents** [L]: Evans–Ibe–Kehayias–Yanagida 1111.2481 (a discrete R-symmetry needs n_g ≥ 3, premise stated);
  Mohapatra–Ratz 0707.4070 (SUSY left–right, "the smallest viable N_g we found is 3"). Both supersymmetric, both
  conditional. No non-supersymmetric quartic version was found (shallow search).
- **Planck-suppressed operators** [C, main session]: no gauge-invariant scalar operator of degree 3 or 5 exists with
  this content (controls 43/37 and 229/191 reproduced). Breaking by gravity starts at dimension six.
- **From the framework** [R, C, A]:
  - F1 specification: no item implies it. Literal K2 read as "no symmetry beyond G_F" is met unaided only at N = 1.
  - F2 fibre algebra: does not force. The boosts are dynamical only in class N (not adopted); with exact parity
    nothing breaks X and a global X forbids the X = ±2 couplings as well as a gauged ℤ₃; where the algebra acts
    linearly on charged matter no anomaly-free element normalises it at any N, so the principle is unsatisfiable for
    every N. Charge counting confirms the eight Δ–Σ–boost vertices have X = ±2.
  - F3 readings: **cuts against.** Reading N protects the 38 by the global unimodularity U(1), "independent ... of the
    number of families" (`../declared_predictions_2026-09-28/theory.txt` l.383–384, checked).
  - F4 uniform application: "every declared zero" is inconsistent with the benchmark at every N (point A's four
    PQ-charged couplings and the 104 PQ-charged zeros share charge classes). Narrowed to "selection rules the flow
    keeps" it covers only the 38 and parity, and is consistent at N = 3. The narrowing is fitted to the benchmark.
  - F5: no observable separates gauged from global; ΔB = 1, 2 would refute the gauged ℤ₃ and reading N alike.
- **The form that can be adopted** (a choice): selection rules kept by the flow at all scales are gauge symmetries.
  Cost at N = 3: parity gauged, a parity-complete boundary mandatory, count of inputs unchanged, one principle added.
  Even then the statement is "N ≥ 3 or the X-charged quartics are free couplings", not N = 3.
- **By-product, not settled** [A]: on the 16, class N's Γ_(4) is proportional to X, so its X-violating boost couplings
  are its parity-odd ones; "gauged boosts are excluded at the benchmark" may be too strong for class N with exact
  parity.
- **Not done:** loop coefficients of boost-induced quartics; the benchmark's tolerance to the 38; the mod-9 condition
  for the ℤ₃ was not rechecked here (the 11 Nov report has it, argued); non-abelian discrete symmetries at N < 3.

## 4b. Going upstream (13 Nov, third request; main session, argued by hand, unrefereed)

*The author: "lets think a bit more then to decircularize the argument ... there might be a way to go upstream."*

- **What is needed** [A]. A ℤ₃ on the fermions whose existence does not mention N. Family-blind ℤ₃'s commuting with
  Pati–Salam are labelled by phases (a, b) mod 3 on ((4,2,1), (4̄,1,2)). Mixed anomalies 4aN, 4bN, 2(a+b)N mod 3 and
  the pure condition (net charged Weyl count ≡ 0 mod 9, García-Etxebarria–Montero (4.10)) give: the fermion-number
  class (1, −1) needs 3 | N; every other non-trivial class needs 9 | N.
- **No source inside the bundle** [A; extends the 11 Nov C-4 and `gp/REPORT_GP_FRAMEWORK.txt` 2.0]. The boosts are
  off-diagonal between the two halves of the 16, so diag(e^{iα}, e^{iβ}) normalises so(6,4) only if α − β ∈ πℤ. The
  only ℤ₃ of that kind is the uniform one (1, 1), which needs nine families. "Natural to the fibre algebra" and
  "compatible with three families" exclude each other.
- **Observation** [A]. The instanton-exact remnant ℤ_{4N} of U(1)_X is the centre of SU(4N) acting on (4N,2,1) ⊕
  (4N-bar,1,2); at N = 3 the adopted ℤ₁₂ = ℤ₃ × ℤ₄ is the centre of a colour–family SU(12). A restatement, not a
  derivation.
- **Half-instantons do not sharpen the bound: CLOSED** [A]. I had proposed that the ℤ₂ quotient of the global form
  might halve the remnant and exclude N = 4. It cannot. exp(2πiX/4) is the SU(4) centre element on every field
  (11 Nov report s.3), so it is a gauge transformation; Pati–Salam with one 16 is anomaly-free on every background
  of the declared global form (record: B7.1, Wang–Wen–Witten); hence the X-charge of any background is a multiple of
  4 per family, 4N in all, and ℤ_{4N} survives every background. On spin manifolds the direct count agrees: flux w
  with P(w) = 2k gives n_L ≡ n_R ≡ k/2, n_4 ≡ 0 mod 1, and the extra condition 2N(α+β) ∈ ℤ is already the SU(4) one.
  N = 4 keeps its ℤ₁₆.
- **Scoping MG: MG-ADMISSIBLE** (`mg/REPORT_MG.txt`; unrefereed; the CCM line and `mg_check_run1_output.txt` read by
  the main session).
  - The finite group is in the literature: Chamseddine–Connes–Marcolli hep-th/0610241 Prop. 2.16, eq. (2.29),
    1 → μ₃ → U(1)×SU(2)×SU(3) → SU(A_F) → μ₁₂ → 1, with 12 = 4 × the family number [L, text]. Every source read then
    drops it ("up to a finite abelian group"). `../counting_route_2026-10-27/NOTE.md` l.296–298 ("no source found
    fixes a discrete remnant") stands as worded, but its basis missed this.
  - [C, the agent's arithmetic] The component group of SU(A_F) is μ_{4N} in both the Standard Model and the
    Pati–Salam triples; its instanton-exact part has order N. At N = 3 that part is the adopted ℤ₃.
  - So the ℤ₃ is the output of a rule that does not mention N: "the gauge group is the anomaly-free part of the
    unimodular group SU(A_F), components included". The 11 Nov circularity (the group chosen as what N = 3 leaves
    exact) is removed. The rule must be declared: the literal definition (det = 1) includes anomalous components, the
    practised one (identity component) none of them.
  - It gives ℤ_N for every N, so no selection of three; and no lower bound without the premise that unprotected
    couplings are not negligible, which reading N's perturbative zeros undercut.
  - Wording point for the papers (not applied): crux.tex l.3348–3350 and restatement.tex l.2607–2610 call Ad(u) an
    inner automorphism; u is central, and what acts is the gauge-group element uJuJ⁻¹.
- **Check XV: XV-AGAINST-D5, with a high threshold** (`xv/REPORT_XV.txt`; unrefereed; one benchmark point; control
  μ* = 7.0256e13 GeV against the record's 7.03e13 reproduced first; threshold lines read by the main session).
  - All 38 charged invariants vanish at D5 with gradient and Hessian, in all 248 fields [C].
  - After the free phase of the condensate aligns, every non-blind direction is lowered by |ε||I| and D5 never is: the
    sign is fixed [C]. The X = ±8 terms see only full-rank directions (R⁴ ∝ det M · det q² on product directions);
    the record's near competitors (bidoublet, D5+Φ, D5_R+D5_L, colour rank 2) are blind.
  - D5 loses ORDER above |ε| ≈ 0.056 (R⁴) and 0.073 (R²L²) of λ_N at Λ_b (0.094, 0.119 at μ*), to S8_R; confirmed by
    direct minimisation at 0.8× and 1.25×. Rough to a factor 1.5; first order in ε; W1 content at Λ_b = 1e16,
    λ_N = 1. A new face that B1T could not test.
  - Not done: a threshold for the 32 with X = ±4 (needs the Σ engine); other points.
  - Reading: the unprotected terms act against the declared vacuum, but only at the per-cent level, about 120 orders
    above what instantons regenerate. A tolerance, not a bound on N.

## 5. Where the family number stands

Input (vi) stays declared. The nearest statement to the old result is conditional: *if* declared zeros must be
gauge-protected, three is the least family number at which the benchmark's X-neutral boundary can be.
