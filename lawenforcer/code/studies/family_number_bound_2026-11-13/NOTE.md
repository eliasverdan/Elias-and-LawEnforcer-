# Two checks on the family number: a lower bound of three, and the H8 tight index (13 November 2026)

*The author's request (13 Nov): revisit the family number, in the spirit of the retracted ℤ₃ Wilson-line result; then
"do both the three family lower bound and h8 check".*
- *Exploratory, not pre-registered. Forked side session. No record file was edited; nothing committed.*
- ***Refereed once on 13 Nov** (three independent reads; `referee/referee_A.txt`, `referee_B.txt`,
  `referee_C.txt`). `DISPOSITIONS_FN.txt` **takes precedence over this note and over the reports**. The text below
  is as corrected; before: `working/NOTE_before_referee_fixes.md`. The reports themselves are unedited.* *14 Nov (record update): five referee reads in all: A–C, then `referee_D.txt` and `referee_E.txt` on §4c and §4d (`DISPOSITIONS_FN.txt`, second part, l.79–83; applied as §4e); committed in stages on 13 Nov: §4a–§4b in 503fa39, §4c–§4d in b117ba9, the D/E reads, §4e and §4f in 7c81044.*
- *Reports (agents): `nmin/REPORT_NMIN.txt`, `h8t/REPORT_H8T.txt`, with their scripts and outputs. This note is the
  main session's summary; I read the decisive output lines of both and checked the items marked "by hand".*
- *Tags: [R] record, [C] computed, [A] argued, [I] my inference.*

## 0. Result

Neither check derives or singles out three families.

| check | verdict | one line |
|---|---|---|
| NMIN: "three is the least family number for which the benchmark's 38 zeros can be gauge-protected" | **NMIN-CONDITIONAL** | the arithmetic holds; as a bound it needs a principle the record does not contain |
| H8T: "the tower bound ⌈5N_f/3⌉ is tight only when 3 divides N_f" | **H8T-NO-TIGHT** | ⌈5N_f/3⌉ is not attained at N_f = 3; the true minimum is 2·N_f for every N_f |

## 1. Why these two

Record check first [R]: every route of the Wilson-line kind is closed (`../counting_route_2026-10-27/NOTE.md`;
`../old_ideas_audit_2026-10-25/working/A_phase1_2_ideas.txt` G1–G9; `../topology_2026-09-25/`). The structural reason
[I]: with identical 16s every anomaly or consistency condition is additive in N, so an anomaly can give "k divides N" at best (a bound such as NMIN's is not an anomaly condition on N: it asks
which symmetries exist at each N).
Exactly three needs N to be a dimension, an index, or squeezed between bounds. Two items were not closed:
- the gauged ℤ₃ adopted on 11 Nov (`../fermion_number_fix_2026-11-11/`), whose table shows no protecting subgroup at
  N = 1, 2, never stated as a bound;
- the tight-index observation of the 25 Oct audit (`B_recent_record.txt` l.146–153), never run.

## 2. Check NMIN

- **Arithmetic** [C: `nmin/nmin_a1_run1_output.txt`; N = 2, 3 lines checked by hand; recomputed by referee A with
  a different method]. *"Anomaly-free" in `nmin/` and `gp/` means the three mixed conditions only: enough for "not
  forbiddable", not for "forbiddable". With the pure mod-9 condition added, at N = 3 only the X-type elements survive
  (24 of the 72): the ℤ₃ of X is the only anomaly-free family-universal abelian symmetry there, cyclic or not, and
  nmin s.2.4's "a non-cyclic ℤ₃×ℤ₃ with a discrete PQ also does" is wrong. Sufficiency for the ℤ₃ at N = 3 is argued
  through the SU(12) embedding (referee A, S1); the 2-primary conditions for ℤ₈ (N = 2) and ℤ₁₆ (N = 4) on the
  quotient form are not established.* Family-universal abelian
  symmetries form the torus of X and PQ. An operator of charge (A, B) is neutral under every anomaly-free element iff
  A ≡ 0 mod 2N and A + B ≡ 0 mod 4N.
  - N = 1: none of the 38 can be forbidden.
  - N = 2: 32 can; the six with X = ±8 (R⁴, R²L², L⁴ and conjugates) cannot, with any PQ or centre admixture.
  - N ≥ 3: all 38 can; at N = 3 the ℤ₃ of X is the unique cyclic choice modulo the centres.
- **Instantons** [C for the selection rules; coefficients not computed]: they regenerate all 38 at N = 1, the six at
  N = 2, none at N = 3. This is the same fact as the anomaly result, not independent evidence.
- **Exactness is not needed numerically** [A]. exp(−2π/α₂) at the boundary is 10⁻¹³⁹ to 10⁻¹⁰⁴. These are
  boundary-scale weights: SU(2) is not asymptotically free above m_R, small instantons dominate, and at Planck size
  the weights are about 10⁻¹²⁰, 10⁻⁹⁸, 10⁻⁷⁶ for N = 1, 2, 3 (referee A, S2). Still negligible: the record's
  tolerance anchors (B1T 2.9e-3, B3 about 1e-4) are more than 100 orders above. The benchmark's own tolerance to the
  charged quartics was estimated, not computed.
- **The missing principle.** As first worded (GP: every declared zero must be enforced by an exact gauge symmetry)
  it is not in SPEC and the benchmark does not meet it at N = 3 (PQ-charged zeros; parity not gauged). The minimal
  principle the bound needs is narrower (referee A, S8): the X-charged zeros are exact selection rules, enforced by
  a gauged internal symmetry of the declared content, with both Majorana matrices non-degenerate.
- **Also** [R, A]: the bound is empirically empty (N = 1, 2 already fail on neutrino data) and generic to the content.
- **Not done:** the engine was not loaded; quantum-gravity literature not read at source; family-non-universal and
  non-abelian symmetries argued only.

## 3. Check H8T

- **Reproduced** [C]: the 20 signed K-types of I(16); 255 proper θ-stable q; three reach |W(l,t)¹| = 12.
- **Obstruction** [C exhaustive, reproduced by referee B with its own code; A for the reason]. In the good range λ
  has all coordinates ±½, so it cannot be orthogonal to both e_i − e_j and e_i + e_j. (Referee B: stronger, the 12s
  and 8s admit no λ in any range; outside the good range 60 further q admit a λ but none is weakly fair.) The three q with 12 (and the three with 8) have Levi factors
  containing such a pair, so they carry no tower with the 16's infinitesimal character. The largest index-carrying
  towers have 10 index K-types, and there are two.
- **Minimum** [C, exact integers; referee B: a one-line certificate, weight 1/10 on each chamber, proves it for every
  N_f, both signs, multiplicities and class mixing]: T_min(N_f) = 2·N_f, unique solution N_f·(T_a + T_b), closed
  under parity composed with conjugation. T_min/N_f = 2 for every N_f.
- **Consequence for the record** (proposed, not applied): H8 NOTE Proposition 4 item 3 can be sharpened to "at most 10
  index K-types; at least 2·N_f index-carrying towers; the index condition is met with 2·N_f for every N_f" (a full
  realisation still rests on Remark 5, argued only). The verdict OPEN-GENERIC is unchanged.
- **Limits:** index condition only (necessary). The full K-character condition fails for the index towers alone and
  needs index-zero towers, not constructed; Remark 5 stays argued. Sign rule derived and checked against the Blattner
  formula on all 304 × 20 coefficients; theorems taken from the record's secondary notes.

## 4. Two side computations from the same day [I, by hand, unverified]

- Colour–family locking: the Pati–Salam colour centre is ℤ₄ and the adopted ℤ₃ is a direct factor beside it; nothing
  locks family number to colour.
- The gamma-traceless vector-spinor of the fibre (the 144): *corrected by referee A.* Its doublets are one triplet,
  five anti-triplets, one sextet and one octet, so net four anti-triplet doublets, not three; the "three" I quoted
  is the cubic-anomaly-weighted count. Not three families either way.

## 4a. Is the gauge-protection principle forced? (13 Nov, second request; unrefereed)

*The author: "if we can show that this is in fact a real requirement, and somehow the framework forces it, it would at
least give a strong basis for the 3 generations." Reports: `gp/REPORT_GP_LIT.txt` (literature, about 33 papers
downloaded to `gp/lit/`), `gp/REPORT_GP_FRAMEWORK.txt` (record and small computations). Main-session check:
`gp/gp_quintics.py`. I read the decisive sections of both and checked the theory.txt quotation at source.*

**Answer: not forced, from outside or from inside. Overall GP-CONSISTENT-NOT-FORCED.**

- **From general physics** [L, text read unless said]. "No global symmetries" is proved in AdS/CFT only, and its
  authors say approximate symmetries are not excluded. An anomalous U(1) broken by instantons is not an exact symmetry,
  so nothing is forbidden at N = 1, 2. *Corrected (referee C, M3):* two results are lower bounds on the breaking
  (Fichet–Saraswat, Daus et al.; 10⁻²⁵⁰ to 10⁻³·⁵ᵉ⁸ at 1.5e15–1e17 GeV, and not specific to marginal operators);
  the wormhole figures are estimates, and Kallosh–Linde–Linde–Susskind allow order-one couplings for Planck-size
  throats; Holman et al.'s first scenario is unsuppressed renormalisable breaking; Daus et al. also say a non-gauge,
  non-accidental approximate symmetry needs tuning against ultraviolet corrections. "Not forced" is unaffected. The accidental-symmetry principle is stated as a model-building guide. Krauss–Wilczek
  and Ibáñez–Ross were not read at source.
- **Precedents** [L]: Evans–Ibe–Kehayias–Yanagida 1111.2481 (a discrete R-symmetry needs n_g ≥ 3, premise stated);
  Mohapatra–Ratz 0707.4070 (SUSY left–right, "the smallest viable N_g we found is 3"). Both supersymmetric, both
  conditional; Mohapatra–Ratz's triplet variant gives N_g = 2. *Added (referee C):* Babu–Gogoladze–Wang
  hep-ph/0306003, non-supersymmetric: a Standard Model baryon-number ℤ₆, anomaly-free at N_g = 3. No
  non-supersymmetric quartic version was found.
- **Planck-suppressed operators** [C, main session]: no gauge-invariant scalar operator of degree 3 or 5 exists with
  this content (controls 43/37 and 229/191 reproduced; referee A: a centre element acts as −1 on every scalar and −i
  on every fermion, so every operator has even dimension, fermions and derivatives included). Beyond the 38
  themselves, which are marginal, breaking by gravity starts at dimension six.
- **From the framework** [R, C, A]:
  - F1 specification: no item implies it. Literal K2 read as "no symmetry beyond G_F" is met by the remnant of X
    unaided only at N = 1 (the benchmark's exact parity lies outside G_F at every N).
  - F2 fibre algebra: does not force. The boosts are dynamical only in class N (not adopted); with exact parity
    nothing breaks X and a global X forbids the X = ±2 couplings as well as a gauged ℤ₃; where the algebra acts
    linearly on charged matter no anomaly-free element *of U(1)_X outside the centre* normalises it at any N.
    *Corrected (referee A, M2):* uniform phases do normalise it, but 14 of the 38 (A + B = 0, R²L² among them) are
    neutral under every uniform phase, so the principle is still unsatisfiable there for every N. Charge counting confirms the eight Δ–Σ–boost vertices have X = ±2.
  - F3 readings: **cuts against.** Reading N protects the 38 by the global unimodularity U(1), "independent ... of the
    number of families" (`../declared_predictions_2026-09-28/theory.txt` l.383–384, checked).
  - F4 uniform application: "every declared zero" is inconsistent with the benchmark at every N (point A's four
    PQ-charged couplings and the 104 PQ-charged zeros share charge classes; and, with the pure condition, no
    anomaly-free element forbids any of the 108 at N = 3 even with point A's couplings off, so with exact PQ the
    narrowed form could not be met at N = 3 either: referee A, M1). Narrowed to "selection rules the flow
    keeps" it covers only the 38 and parity, and is consistent at N = 3. The narrowing is fitted to the benchmark.
  - F5: no observable separates gauged from global; ΔB = 1, 2 would refute the gauged ℤ₃ and reading N alike.
- **The form that can be adopted** (a choice): selection rules kept by the flow at all scales are gauge symmetries.
  Cost at N = 3: parity gauged, a parity-complete boundary mandatory, count of inputs unchanged, one principle added.
  Even then the statement is "N ≥ 3 or the X-charged quartics are free couplings", not N = 3.
- **By-product, not settled** [A; shown on the internal 16 only, not on the record's real 64]: class N's Γ_(4) is
  proportional to X, so its X-violating boost couplings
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
  only ℤ₃ of that kind is the uniform one (1, 1), which needs nine families (confirmed in Cl(10) by referee A:
  residual |sin(α − β)|). *My closing sentence here was an overstatement and is withdrawn (referee A, S5):* a
  uniform phase is a scalar on the 16, so the criterion is empty; and under K1 only the compact algebra is gauged,
  which every phase normalises. What stands: no ℤ₃ compatible with three families is an automorphism of so(6,4).
- **Observation** [A]. The instanton-exact remnant ℤ_{4N} of U(1)_X is the centre of SU(4N) acting on (4N,2,1) ⊕
  (4N-bar,1,2); at N = 3 the adopted ℤ₁₂ = ℤ₃ × ℤ₄ is the centre of a colour–family SU(12). A restatement, not a
  derivation; it does supply the sufficiency argument for the ℤ₃ (referee A, S1).
- **Half-instantons do not sharpen the bound: CLOSED** [A]. I had proposed that the ℤ₂ quotient of the global form
  might halve the remnant and exclude N = 4. It cannot. exp(2πiX/4) is the SU(4) centre element on every field
  (11 Nov report s.3), so it is a gauge transformation; Pati–Salam with one 16 is anomaly-free on every background
  of the declared global form (record: B7.1, Wang–Wen–Witten); hence the X-charge of any background is a multiple of
  4 per family, 4N in all, and ℤ_{4N} survives every background. On spin manifolds the direct count agrees: flux w
  with P(w) = 2k gives n_L ≡ n_R ≡ k/2, n_4 ≡ 0 mod 1, and the extra condition 2N(α+β) ∈ ℤ is already the SU(4) one.
  N = 4 keeps its ℤ₁₆ as a selection rule. (Referee A checked every admissible Cartan flux background of S²×S², CP²
  and CP²#CP²-bar: ΔX per family is a multiple of 4. Non-Cartan and non-orientable backgrounds not checked.)
- **Scoping MG: MG-ADMISSIBLE** (`mg/REPORT_MG.txt`; unrefereed; *14 Nov (record update): referee C read MG, see `DISPOSITIONS_FN.txt` l.5 and l.8: MG-ADMISSIBLE stands;* the CCM line and `mg_check_run1_output.txt` read by
  the main session).
  - The finite group is in the literature (verdict word unchanged; reading corrected by referee C): Chamseddine–Connes–Marcolli hep-th/0610241 Prop. 2.16, eq. (2.29),
    1 → μ₃ → U(1)×SU(2)×SU(3) → SU(A_F) → μ₁₂ → 1, with 12 = 4 × the family number [L, text]. *Corrected (referee C, M2):*
    Bochniak–Sitarz–Zalecki 2106.10890 names the finite factor and treats it as a convention, and van den Dungen
    1505.01939 repeats the μ₁₂ statement; no source relates it to baryon number or an anomaly. `../counting_route_2026-10-27/NOTE.md` l.296–298 ("no source found
    fixes a discrete remnant") stands as worded, but its basis missed this.
  - [C, the agent's arithmetic] The component group of SU(A_F) is μ_{4N} in both the Standard Model and the
    Pati–Salam triples; its instanton-exact part has order N. At N = 3 that part is the adopted ℤ₃.
  - **The circularity is rephrased, not removed** (referee C, M1; my earlier sentence does not stand). CCM's own
    Remark 2.17 says the μ₁₂ "depends upon the presence of three generations" (checked at source). The order is 4N
    only because the determinant runs over all families; imposed per component, unimodularity leaves no finite
    group (2106.10890). With the full determinant unimodularity does no work: the instanton-exact ℤ_{4N} lies in
    μ_{16N} for every N, so "the anomaly-free part of SU(A_F)" is "what the instantons leave exact", the 11 Nov
    choice stated for all N. Defensible wording: a prescription uniform in N, at equal count of inputs, whose output
    depends on N through the multiplicity of H_F. It must be declared; there are four rules in the literature and
    practice, not three.
  - It gives ℤ_N for every N, so no selection of three; and no lower bound without the premise that unprotected
    couplings are not negligible, which reading N's perturbative zeros undercut.
  - Wording point for the papers (not applied; objection confirmed by referee C): crux.tex l.3348–3350 and l.1448,
    restatement.tex l.2607–2610 and l.1519, big.tex l.1698 and l.3600 call Ad(u) an inner automorphism; u is central, and what acts is the gauge-group element uJuJ⁻¹.
- **Check XV: XV-AGAINST-D5, with a high threshold** (`xv/REPORT_XV.txt`; refereed, stands with changes; one
  benchmark point; control
  μ* = 7.0256e13 GeV against the record's 7.03e13 reproduced first; threshold lines read by the main session).
  - All 38 charged invariants vanish at D5 with gradient and Hessian, in all 248 fields [C].
  - After the free phase of the condensate aligns, every non-blind direction is lowered by |ε||I| and D5 never is: the
    sign is fixed [A: a kinematic fact, zero average over the X orbit]. With X = 8 and X = 4 terms together one phase
    cannot align both; only half the larger modulus is guaranteed. *Corrected (referee B, MUST):* the X = ±8 terms
    vanish when the condensate spans fewer than four colours; they do not need full rank (a rank-4 direction has
    |I|/N = 0.667). R⁴ ∝ det M · det q² holds on product directions. The record's near competitors (bidoublet, D5+Φ,
    D5_R+D5_L, colour rank 2) are blind.
  - D5 loses ORDER above |ε| ≈ 0.056 (R⁴) and 0.073 (R²L²) of λ_N at Λ_b (0.094, 0.119 at μ*), to S8_R, at first
    order in ε (reproduced by referee B). Solved exactly in ε for R⁴ + L⁴ the threshold is **0.048** (−15 %), S8
    still first; not done for R²L². W1 content at Λ_b = 1e16, λ_N = 1. A face that B1T could not test; comparable
    with B1T's 7.3 % only in its "relative change of the potential" unit, not with the 2.9e-3 of B1T-NARROW.
  - Not done: a threshold for the 32 with X = ±4 (needs the Σ engine); other points.
  - Reading: the six X = ±8 terms (the N = 2 set) act against the declared vacuum only at the per-cent level, far
    above what instantons regenerate. A tolerance, not a bound on N. At N = 1 the 32 X = ±4 terms reach a class next
    to the near competitor D5_R + D5_L, and no threshold exists for them.

## 4c. A general form of the lower bound (13 Nov, later; main session, by hand, NOT refereed)

*Written after the referee reads; not covered by `DISPOSITIONS_FN.txt`. Checked the same day by an independent
adversarial agent: `prop/REPORT_PROP.txt`, **PROP-HOLDS-WITH-CHANGES** (itself unrefereed; I read
`prop/prop_group_run1_output.txt`). The proposition with all hypotheses and its proof are in that report, s.1; the
changes it requires are listed at the end of this section and override the bullets where they differ.*
*14 Nov (record update): §4c and `prop/REPORT_PROP.txt` were refereed since (`referee_D.txt`, `referee_E.txt`): `DISPOSITIONS_FN.txt` second part (l.79) and §4e below override this section; PROP-HOLDS-WITH-CHANGES stands.*

- **Claim** [A]. Let g be any unitary internal symmetry commuting with Pati–Salam, acting on the N copies of
  (4̄,1,2) by U ∈ U(N) (any family action, abelian or not) and on Δ_R by a phase χ. Suppose the Majorana matrix f is
  non-degenerate. Then
  - invariance of ψᶜ f ψᶜ Δ_R gives Uᵀ f U · χ = f, so det(U)² χ^N = 1;
  - freedom from the SU(2)_R anomaly gives det(U)⁴ = 1 (four doublets per family);
  - hence χ^{2N} = 1, and R⁴, which carries χ⁴, can be forbidden iff 2N does not divide 4, i.e. iff N ≥ 3.
  The same holds for L⁴ with f_L, and R²L² carries χ_R² χ_L².
- **Checks against the computed cases.** N = 1, 2: χ⁴ = 1 forced, the six X = ±8 terms unforbiddable (agrees with
  `nmin/`, which had argued the non-abelian case only). N = 3: χ a primitive cube or sixth root. N = 4: χ a primitive
  eighth root, the ℤ₁₆ of X.
- **Where the three comes from** [I]. With SU(n) colour in place of SU(4) the anomaly gives det(U)ⁿ = 1 and the
  dangerous operator is det Δ, of degree n and phase χⁿ; the condition is again "N does not divide 2". So the bound
  does not depend on the number of colours. The 2 is the fermion number of the Majorana pair. Three is the least
  family number that does not divide two.
- **Observation on the global form** [I]. ℤ_{4N} ≅ ℤ₄ × ℤ_N only for odd N. At N = 3 the group of K2's literal
  sentence is the product G_F × ℤ₃ (SPEC l.111–114). At N = 4 the protecting element has order 16 and is a fourth
  root of the SU(4) centre generator: the group is then an extension that is not a product with G_F. Under the
  literal K2 this would exclude N = 4 and 8 (N = 6 can use its ℤ₃). Under the state form, which the author made the
  operative one on 9 Nov, it excludes nothing.

- **Changes required by the check** (`prop/REPORT_PROP.txt`) [C for the numerics, A otherwise]:
  1. Confirmed: with det f ≠ 0 the allowed phases are exactly the 2N-th roots of unity (N = 1..5, random f, all roots
     found, none other); Schur forces the phase; det(U)⁴ = 1 holds for a non-abelian family action and is needed for
     an exact global symmetry as well as a gauged one. R⁴ and L⁴ cannot be forced to zero at N = 1, 2 by any symmetry,
     linear or anti-linear.
  2. R²L² also needs the SU(4) condition (χ_L/χ_R)^N = 1, which the bullet above omits.
  3. **New, by hand, not checked further:** at N = 2 a generalised parity P′ = P·exp(iπX/4N), whose square is the ℤ₈
     generator, forces R²L² to zero when θ_L + θ_R = π. So "exactly six unforbiddable at N = 2" holds only for
     symmetries commuting with the gauge group; with P′ it is four (R⁴, L⁴ and conjugates). `nmin` s.2.5's "keeps its
     even combination" is wrong for R²L². The bound N ≥ 3 is untouched.
  4. Degenerate f frees χ: e.g. N = 2, f = diag(f₁, 0), where the anomaly-free U(1) X₁ − X₂ forbids all 38. The bound
     is restored with only f ≠ 0 if the Dirac Yukawas force U to be a scalar. The cost of rank f < N is a
     right-handed neutrino without a Majorana mass and Yukawa textures aligned with the family charge. If f_L = 0,
     L⁴ and R²L² are protected only if some Δ_L-number-violating coupling ties χ_L (not enumerated).
  5. "All 38 unforbiddable at N = 1" needs one more hypothesis: the Σ phase tied by a Σ Yukawa, and no Σ ↔ Σ̃
     reflection ((15,2,2) is real).
  6. The colour remark is right for even n only. For even n there is one invariant of degree n (a polarised
     determinant contracted over SO(3); on product directions 24 det M (q·q)², so "det q²" above and in `xv/` should
     read "(q·q)²"). For odd n the first invariants are at degree 2n and the Witten anomaly forces N even, so the
     least N is 4. The one-line summary is fair with the qualifiers "any N ≥ 3", "det f ≠ 0", "even n".
  7. Sufficiency: the SU(4N) embedding gives anomaly freedom on spin manifolds (simply connected form) for every N;
     the quotient form and non-spin backgrounds at even N remain open.
  8. Novelty: not found in this form (Mohapatra–Ratz is a scan over abelian family-blind ℤ_N in supersymmetric
     models; Babu–Gogoladze–Wang a divisibility statement for one ℤ₆). Two searches, not a survey.
- **Global-form observation, corrected** (`ex/REPORT_EX.txt` C2). The algebra is confirmed: a product G_PS × ℤ_m
  exists exactly when N has an odd prime factor. But "under the literal K2 this would exclude N = 4 and 8" is too
  strong and is withdrawn: K2 has no direct-factor clause, the record reads the literal sentence as the global form
  of the gauge group (the benchmark's ungauged parity already sits outside G_F), and no use of K2 breaks at N = 4.

## 4d. Does the framework require exactness? (13 Nov; `ex/REPORT_EX.txt`, unrefereed) EX-ADOPTED, narrowly
*14 Nov (record update): refereed since (`referee_E.txt`, `referee_D.txt`): §4e and `DISPOSITIONS_FN.txt` second part override this section; EX-ADOPTED (narrow) stands, EX-REQUIRED nowhere.*

- **Two premises, not one.** E-inst: at the benchmark with three families the 38 zeros are exact and gauge-enforced;
  a declared input since 11 Nov (QGE "As a declared input we gauge the ℤ₃"; GL NOTE l.57; SPEC l.111–114).
  E-princ: for any family number such zeros must be gauge-enforced; this is what "N ≥ 3" needs, and it is stated
  nowhere, adopted nowhere and required by no statement of the framework.
- **Baryon number.** The papers claim exactness to all orders in perturbation theory, as a global symmetry, for every
  family number, with instantons and (conditionally) Planck-suppressed operators as stated exceptions. That does not
  require gauge enforcement.
- **K2.** Literal: read in the record as the global form of the gauge group; gives no bound. State form: silent.
- **No axiom** of the form "no declared global symmetries" exists; the one sentence of that kind in the gravity
  statement was withdrawn as false. After adoption the benchmark still relies on one exact global symmetry, parity.
- **With the ℤ₃ declared**, "3 divides N" is a consistency condition of declared inputs, and generic perturbativity
  leaves N = 3 or 6. The record itself calls this circular (FNF REPORT l.165–166, l.238–239). R5 count unchanged.
  No double count as the record stands; one would arise if a paper listed N = 3, declared the ℤ₃, and presented
  "3 | N" or "N ≥ 3" as a result.
- **Reverse direction.** No contradiction in what is adopted. Two items not propagated: (i) the gauged ℤ₃ excludes
  SO(10)-type completions outright at the benchmark, while SPEC J7 (l.382–385) and l.566–567 still list them as
  marginal survivors; (ii) the Spin(7,7) notes.
- **Correction of something I told the author on 13 Nov.** The 5.1–6.5e15 GeV figure is a Super-K lower bound on the
  unification scale of SO(10)-type completions (`../proton_decay_audit_2026-10-29/NOTE.md` l.1–6, read). It is not a
  predicted decay window and not a consequence of K1–K4. What the record supports: any observed ΔB = 1 or 2 process
  excludes reading N and the gauged ℤ₃, and does not count against the kinematics.
- The most accurate one-paragraph statement about the family number, with each premise tagged, is `ex/REPORT_EX.txt`
  s.5.

## 4e. Referee reads of 4c and 4d (13 Nov; `referee/referee_D.txt`, `referee/referee_E.txt`)

*Both verdict words stand with changes (PROP-HOLDS-WITH-CHANGES; EX-ADOPTED narrowly, EX-REQUIRED nowhere).
`DISPOSITIONS_FN.txt`, second part, takes precedence. The bullets below OVERRIDE 4c and 4d where they differ; 4c and
4d are left as written. Checked by me: Koren 2204.01741 abstract ("This disallows proton decay for N_g > 1") in
`gp/lit/`; the rest read in the referees' reports.*

**On 4c (the proposition).**
- The core stands, re-derived by a different method: det f ≠ 0 alone gives χ^{2N} = 1 (no genericity); the instanton
  factor is det(U)⁴ and nothing else; no forced zero of R⁴ or L⁴ at N = 1, 2 in any admissible group. Hypotheses to
  write in: four dimensions, a linear invertible action, a hermitian (CPT) Lagrangian for the "any symmetry" form.
- **What the operator is** (referee D, M2; from memory and search summaries, not read at source). R⁴ is the
  Mohapatra–Marshak (1980) εεΔ⁴ coupling that drives neutron–antineutron oscillation. So the proposition says: an
  exact symmetry can forbid the Mohapatra–Marshak coupling only for three or more families.
- **Closest precedent of the logic:** Koren 2204.01741, for the Standard Model: the instanton-exact remnant of B + L
  forbids proton decay for N_g > 1. The present statement is the ΔB = 2 analogue in a left–right model, with the
  Majorana determinant supplying the tie. Not found elsewhere; a search, not a survey.
- **The colour remark is withdrawn except for four colours** (referee D, M1). At n = 2 there are a cubic and two
  quartic invariants and N ≥ 5 would be needed; for odd n the least N is 6 for family-universal symmetries (4 only
  with a family reflection); for n ≥ 6 the operator is non-renormalisable. "Three is the least family number that
  does not divide two" is accurate for four colours only, and is a threshold conditional on the protection premise.
- **The generalised parity holds** (selection-rule argument; no instanton amplitude computed). A parity-type symmetry
  exists iff θ_L + θ_R ∈ {0, π}; the sum is invariant under X rotations and physical. At N = 2: R⁴, L⁴ and
  conjugates can never be forbidden (four terms); R²L² is forbidden only in the parity-symmetric theory with sum π,
  and by no internal symmetry. Six at sum 0, four at sum π: one discrete declared input.
- **Degenerate f.** The exact rescue condition is that f†f and the Y_a†Y_a act irreducibly on the ψᶜ family space.
  The counter-example is wider than 4c says: with Σ neutral and Φ charged the Dirac matrices are general and all 38
  stay forbidden at N = 2 with rank-one f.
- **N = 1 counts of unforbiddable terms:** 38 (internal symmetries, Σ phase tied, no reflection); 36 with the Σ ↔ Σ̃
  reflection; 18 with the Σ phase free; 16 with both; 34 with a generalised parity at sum π. Any X-neutral coupling
  of non-zero Σ-number ties the phase, not only a Yukawa.
- **Sufficiency** stands as in 4c item 7; also not covered: gauged reflections.

**On 4d (exactness).**
- **"Baryon number" bullet corrected** (referee E, M1). "To all orders in perturbation theory", "for every family
  number" and the Planck-suppressed exception are in `theory.txt` C6 only. The crux paper and the restatement say
  baryon number is conserved "in units of three" and carry neither phrase.
- **"Nothing numerical requires the premise" is withdrawn** (referee E, M3). The 10⁻⁷⁶ is the N = 3 weight, where
  instantons regenerate none of the 38; the relevant weights are 10⁻¹²⁰ (N = 1) and 10⁻⁹⁸ (N = 2). And the statement
  covered gauge instantons only: the 38 are marginal, and what gravity or the Λ_b sector would supply is not bounded
  anywhere in the record. That open question is what motivated the 11 Nov adoption. The 5 % tolerance is at point W
  (Λ_b = 1e16 GeV), not at the gauge-loop benchmark; nothing exists for the 32 with X = ±4.
- **Products at N = 4** (referee E, M2). "A product exists exactly when N has an odd prime factor" holds for
  family-universal abelian elements only. A family-dependent ℤ₈ with textured non-degenerate f, f_L gives a genuine
  product G_PS × ℤ₈ forbidding all 38 at N = 4 (its pure anomaly not computed). The withdrawal in 4c is strengthened.
- **"N = 3 or 6"** should read: N = 3, with N = 6 outside perturbative control at this Λ_b (neither viable nor
  excluded).
- **Scope of the adoption.** Gauge-loop benchmark only. The crux paper has carried the ℤ₃ since d1bffc9 (12 Nov), in
  the gauge-loop remark (l.2804–2810), not in the input tables. Not propagated there: l.3358 "the one consequence
  the generic model does not share" (at the benchmark it holds in reading G too, by the ℤ₃); and the paper declares
  the strict global-form reading while gauging a ℤ₃, without SPEC's reconciling note. Near miss for a double count:
  l.3216–3219 ("three would need a ℤ₃ structure") beside the declared ℤ₃.
- **K2.** For global symmetries the reading is fair. For gauged ones the record treats the literal sentence as
  changed and needing the author's adoption. No place forbids an extra exact discrete symmetry unless it admits
  wrong-character states. "The one sentence of that kind" was wrong: `counting_route` l.232–233, l.291 also state
  "must be broken or gauged", tagged unchecked and answered there by "broken is enough".
- **Proton decay.** The 5.1–6.5e15 GeV figure is at audit l.54–55 (not l.1–6): a Super-K lower bound on M_U for the
  unified-coupling SO(10) (the (11,3) cousin with a soldered 54). The record's only predicted lifetime is that
  cousin's, 2.7e34 yr. "SO(10) excluded outright" holds for a linearly realised SO(10) with fermions in 16s (argued,
  not computed); SPEC J7 is a separate branch, so not an inconsistency, though it still carries 5e34 yr without the
  audit's correction.
- Not done by anyone: a completion screen rerun with the ℤ₃; a referee read of the 11 Nov K2 amendment.

## 4f. The operator at source, and the proposition in physical terms (13 Nov; main session; unrefereed)

- **Source read** [L, text]. R. N. Mohapatra, "Neutron-Anti-Neutron Oscillation: Theory and Phenomenology",
  arXiv:0902.0834, s.5.1 (text in `mm/lit/0902.0834_utf8.txt`). Content: fermions (2,1,4) ⊕ (1,2,4̄), scalars (2,2,1),
  (2,2,15), and (1,3,10) with its left partner; eq. (13)–(14):
  V_m = λ_m ε^{μνσρ} ε^{μ′ν′σ′ρ′} Δ_{R,μμ′} Δ_{νν′} Δ_{σσ′} Δ_{ρρ′} + (R ↔ L) + h.c.,
  SU(4) indices shown, SU(2)_R indices suppressed; "the same term is responsible for the ΔB = 2 n − n̄ oscillation",
  attributed to its ref. [10] = Mohapatra and Marshak, Phys. Rev. Lett. 44, 1316 (1980). The review adds that after
  symmetry breaking the model keeps a ℤ₂ given by (−1)^B.
  **Not read:** the 1980 letter itself (not on arXiv; publisher page not opened). The identification rests on the
  1980 paper's first author quoting it in 2009.
- **Match to the record** [A on C]. The record's content is the same model (Δ_R (10,1,3), Δ_L (10,3,1), Φ, Σ). Its
  count has exactly one holomorphic quartic invariant of Δ_R, with X = +8 (`nmin/`, `prop/prop_invariants`, referee
  D), the polarised determinant, equal to 24 det M (q·q)² on product directions. A unique invariant of that form
  can only be eq. (14)'s first term. So: R⁴ = the Mohapatra–Marshak term, L⁴ = its (R ↔ L) partner, their
  conjugates = "h.c.". The mixed R²L² (X = ±8) is a third, different term and is not in eq. (14).
- **The proposition in physical terms** [A]. After the Majorana condensate breaks B − L, the fermion-number remnant
  that instantons leave exact acts as baryon number modulo the family number (4B = X + (B − L); ℤ_{4N}/ℤ₄ ≅ ℤ_N).
  So the exact selection rule is ΔB ≡ 0 mod N:
  - ΔB = 1 (proton decay) is forbidden for N ≥ 2: Koren's statement for the Standard Model;
  - ΔB = 2 (neutron–antineutron oscillation, the Mohapatra–Marshak term) is forbidden for N ≥ 3.
  "N does not divide 2" is "ΔB = 2 is not a multiple of N". What 4c adds to this known selection rule is the
  converse, for any symmetry and any family action: with det f ≠ 0 nothing else can forbid the term at N = 1, 2.
  The review's (−1)^B is the N-independent part of the same statement.
- **Statement a paper could carry** (four colours; hypotheses as in 4e):
  *In the left–right Pati–Salam model with N identical families and non-degenerate Majorana couplings, an exact
  symmetry of the quantum theory forbids the Mohapatra–Marshak quartic, and with it neutron–antineutron
  oscillation at the renormalisable level, if and only if N ≥ 3. For N = 3 the symmetry is unique among
  family-universal abelian ones: the ℤ₃ of fermion number, baryon triality after symmetry breaking.*
- **Consequences for the record** [R + A].
  - At the benchmark the gauged ℤ₃ sets λ_m = 0 exactly: no neutron–antineutron oscillation and no proton decay
    (already in the 11 Nov report as "ΔB = 1, 2 forbidden"; now tied to a named, searched-for process).
  - Falsifier, sharper than before: an observed n − n̄ signal excludes the gauged ℤ₃ and reading N. It does not
    count against the kinematics (reading G allows λ_m).
  - The review says the term is needed for that model's baryogenesis (post-sphaleron). The record's baryogenesis is
    leptogenesis, which uses ΔL = 2 and sphalerons (ΔB = 3 allowed), so nothing is lost; not rechecked here.
- **Novelty, revised** [I]. The selection rule "B mod N_g" is known; the operator is known since 1980. What is not
  found in the two searches is the if-and-only-if for the renormalisable term with general family actions.

## 5. Where the family number stands

Input (vi) stays declared. The nearest statement to the old result is conditional: *if* the X-charged zeros are
exact selection rules that a gauged internal symmetry of the declared content must enforce, the benchmark's X-neutral
boundary is possible for any N ≥ 3 and for no N below (wording after referee A, S8). The ℤ₃ at N = 3 has a home in the
spectral literature's finite group μ₁₂, but that group depends on the family number by its authors' own remark, so
the argument is not de-circularised.
