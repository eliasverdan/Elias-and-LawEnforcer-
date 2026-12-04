# Applies the accepted referee corrections (DISPOSITIONS_FN.txt) to NOTE.md by exact unique anchors.
# Refuses to write unless every anchor is found exactly once. Before: working/NOTE_before_referee_fixes.md.
import io, sys
p = 'NOTE.md'
s = io.open(p, encoding='utf-8').read()
bad = []

def rep(old, new):
    global s
    if s.count(old) != 1:
        bad.append((s.count(old), old[:80]))
        return
    s = s.replace(old, new)

rep("- *Exploratory, not pre-registered, **unrefereed**. Forked side session. No record file was edited; nothing committed.*",
    "- *Exploratory, not pre-registered. Forked side session. No record file was edited; nothing committed.*\n"
    "- ***Refereed once on 13 Nov** (three independent reads; `referee/referee_A.txt`, `referee_B.txt`,\n"
    "  `referee_C.txt`). `DISPOSITIONS_FN.txt` **takes precedence over this note and over the reports**. The text below\n"
    "  is as corrected; before: `working/NOTE_before_referee_fixes.md`. The reports themselves are unedited.*")

rep("the bound is never tight at N_f = 3; the true minimum is 2·N_f for every N_f",
    "⌈5N_f/3⌉ is not attained at N_f = 3; the true minimum is 2·N_f for every N_f")

rep("so it can give \"k divides N\" at best.",
    "so an anomaly can give \"k divides N\" at best (a bound such as NMIN's is not an anomaly condition on N: it asks\n"
    "which symmetries exist at each N).")

rep("- **Arithmetic** [C: `nmin/nmin_a1_run1_output.txt`; N = 2, 3 lines checked by hand].",
    "- **Arithmetic** [C: `nmin/nmin_a1_run1_output.txt`; N = 2, 3 lines checked by hand; recomputed by referee A with\n"
    "  a different method]. *\"Anomaly-free\" in `nmin/` and `gp/` means the three mixed conditions only: enough for \"not\n"
    "  forbiddable\", not for \"forbiddable\". With the pure mod-9 condition added, at N = 3 only the X-type elements survive\n"
    "  (24 of the 72): the ℤ₃ of X is the only anomaly-free family-universal abelian symmetry there, cyclic or not, and\n"
    "  nmin s.2.4's \"a non-cyclic ℤ₃×ℤ₃ with a discrete PQ also does\" is wrong. Sufficiency for the ℤ₃ at N = 3 is argued\n"
    "  through the SU(12) embedding (referee A, S1); the 2-primary conditions for ℤ₈ (N = 2) and ℤ₁₆ (N = 4) on the\n"
    "  quotient form are not established.*")

rep("- **Exactness is not needed numerically** [A]. exp(−2π/α₂) at the boundary is 10⁻¹³⁹ to 10⁻¹⁰⁴; the record's",
    "- **Exactness is not needed numerically** [A]. exp(−2π/α₂) at the boundary is 10⁻¹³⁹ to 10⁻¹⁰⁴. These are\n"
    "  boundary-scale weights: SU(2) is not asymptotically free above m_R, small instantons dominate, and at Planck size\n"
    "  the weights are about 10⁻¹²⁰, 10⁻⁹⁸, 10⁻⁷⁶ for N = 1, 2, 3 (referee A, S2). Still negligible: the record's")

rep("- **The missing principle** (GP): every declared zero must be enforced by an exact gauge symmetry. It is not in SPEC;\n"
    "  the benchmark does not apply it uniformly at N = 3 either (PQ-charged zeros; parity not gauged).",
    "- **The missing principle.** As first worded (GP: every declared zero must be enforced by an exact gauge symmetry)\n"
    "  it is not in SPEC and the benchmark does not meet it at N = 3 (PQ-charged zeros; parity not gauged). The minimal\n"
    "  principle the bound needs is narrower (referee A, S8): the X-charged zeros are exact selection rules, enforced by\n"
    "  a gauged internal symmetry of the declared content, with both Majorana matrices non-degenerate.")

rep("- **Obstruction** [C exhaustive; A for the reason, checked by hand]. In the good range λ has all coordinates ±½, so it\n"
    "  cannot be orthogonal to both e_i − e_j and e_i + e_j.",
    "- **Obstruction** [C exhaustive, reproduced by referee B with its own code; A for the reason]. In the good range λ\n"
    "  has all coordinates ±½, so it cannot be orthogonal to both e_i − e_j and e_i + e_j. (Referee B: stronger, the 12s\n"
    "  and 8s admit no λ in any range; outside the good range 60 further q admit a λ but none is weakly fair.)")

rep("- **Minimum** [C, exact integers, brute force confirms N_f ≤ 3]: T_min(N_f) = 2·N_f for N_f = 1..6, unique solution\n"
    "  N_f·(T_a + T_b), closed under parity composed with conjugation. T_min/N_f = 2 for every N_f.",
    "- **Minimum** [C, exact integers; referee B: a one-line certificate, weight 1/10 on each chamber, proves it for every\n"
    "  N_f, both signs, multiplicities and class mixing]: T_min(N_f) = 2·N_f, unique solution N_f·(T_a + T_b), closed\n"
    "  under parity composed with conjugation. T_min/N_f = 2 for every N_f.")

rep("index K-types; at least 2·N_f index-carrying towers; attained for every N_f\". The verdict OPEN-GENERIC is unchanged.",
    "index K-types; at least 2·N_f index-carrying towers; the index condition is met with 2·N_f for every N_f\" (a full\n"
    "  realisation still rests on Remark 5, argued only). The verdict OPEN-GENERIC is unchanged.")

rep("- The gamma-traceless vector-spinor of the fibre (the 144) carries a net three of the quark-doublet index, but as three\n"
    "  anti-doublets plus chiral colour sextets and octets: not three families.",
    "- The gamma-traceless vector-spinor of the fibre (the 144): *corrected by referee A.* Its doublets are one triplet,\n"
    "  five anti-triplets, one sextet and one octet, so net four anti-triplet doublets, not three; the \"three\" I quoted\n"
    "  is the cubic-anomaly-weighted count. Not three families either way.")

rep("so nothing is forbidden at N = 1, 2. Every quantitative result is a lower bound on the breaking (10⁻²⁵⁰ to\n"
    "  10⁻³·⁵ᵉ⁸ at 1.5e15–1e17 GeV).",
    "so nothing is forbidden at N = 1, 2. *Corrected (referee C, M3):* two results are lower bounds on the breaking\n"
    "  (Fichet–Saraswat, Daus et al.; 10⁻²⁵⁰ to 10⁻³·⁵ᵉ⁸ at 1.5e15–1e17 GeV, and not specific to marginal operators);\n"
    "  the wormhole figures are estimates, and Kallosh–Linde–Linde–Susskind allow order-one couplings for Planck-size\n"
    "  throats; Holman et al.'s first scenario is unsuppressed renormalisable breaking; Daus et al. also say a non-gauge,\n"
    "  non-accidental approximate symmetry needs tuning against ultraviolet corrections. \"Not forced\" is unaffected.")

rep("Both supersymmetric, both\n  conditional. No non-supersymmetric quartic version was found (shallow search).",
    "Both supersymmetric, both\n  conditional; Mohapatra–Ratz's triplet variant gives N_g = 2. *Added (referee C):* Babu–Gogoladze–Wang\n"
    "  hep-ph/0306003, non-supersymmetric: a Standard Model baryon-number ℤ₆, anomaly-free at N_g = 3. No\n"
    "  non-supersymmetric quartic version was found.")

rep("this content (controls 43/37 and 229/191 reproduced). Breaking by gravity starts at dimension six.",
    "this content (controls 43/37 and 229/191 reproduced; referee A: a centre element acts as −1 on every scalar and −i\n"
    "  on every fermion, so every operator has even dimension, fermions and derivatives included). Beyond the 38\n"
    "  themselves, which are marginal, breaking by gravity starts at dimension six.")

rep("  - F1 specification: no item implies it. Literal K2 read as \"no symmetry beyond G_F\" is met unaided only at N = 1.",
    "  - F1 specification: no item implies it. Literal K2 read as \"no symmetry beyond G_F\" is met by the remnant of X\n"
    "    unaided only at N = 1 (the benchmark's exact parity lies outside G_F at every N).")

rep("where the algebra acts\n    linearly on charged matter no anomaly-free element normalises it at any N, so the principle is unsatisfiable for\n"
    "    every N.",
    "where the algebra acts\n    linearly on charged matter no anomaly-free element *of U(1)_X outside the centre* normalises it at any N.\n"
    "    *Corrected (referee A, M2):* uniform phases do normalise it, but 14 of the 38 (A + B = 0, R²L² among them) are\n"
    "    neutral under every uniform phase, so the principle is still unsatisfiable there for every N.")

rep("PQ-charged couplings and the 104 PQ-charged zeros share charge classes). Narrowed to",
    "PQ-charged couplings and the 104 PQ-charged zeros share charge classes; and, with the pure condition, no\n"
    "    anomaly-free element forbids any of the 108 at N = 3 even with point A's couplings off, so with exact PQ the\n"
    "    narrowed form could not be met at N = 3 either: referee A, M1). Narrowed to")

rep("- **By-product, not settled** [A]: on the 16, class N's Γ_(4) is proportional to X,",
    "- **By-product, not settled** [A; shown on the internal 16 only, not on the record's real 64]: class N's Γ_(4) is\n"
    "  proportional to X,")

rep("  only ℤ₃ of that kind is the uniform one (1, 1), which needs nine families. \"Natural to the fibre algebra\" and\n"
    "  \"compatible with three families\" exclude each other.",
    "  only ℤ₃ of that kind is the uniform one (1, 1), which needs nine families (confirmed in Cl(10) by referee A:\n"
    "  residual |sin(α − β)|). *My closing sentence here was an overstatement and is withdrawn (referee A, S5):* a\n"
    "  uniform phase is a scalar on the 16, so the criterion is empty; and under K1 only the compact algebra is gauged,\n"
    "  which every phase normalises. What stands: no ℤ₃ compatible with three families is an automorphism of so(6,4).")

rep("is the centre of a colour–family SU(12). A restatement, not a\n  derivation.",
    "is the centre of a colour–family SU(12). A restatement, not a\n  derivation; it does supply the sufficiency argument for the ℤ₃ (referee A, S1).")

rep("N = 4 keeps its ℤ₁₆.",
    "N = 4 keeps its ℤ₁₆ as a selection rule. (Referee A checked every admissible Cartan flux background of S²×S², CP²\n"
    "  and CP²#CP²-bar: ΔX per family is a multiple of 4. Non-Cartan and non-orientable backgrounds not checked.)")

rep("  - The finite group is in the literature:",
    "  - The finite group is in the literature (verdict word unchanged; reading corrected by referee C):")

rep("Every source read then\n    drops it (\"up to a finite abelian group\").",
    "*Corrected (referee C, M2):*\n    Bochniak–Sitarz–Zalecki 2106.10890 names the finite factor and treats it as a convention, and van den Dungen\n"
    "    1505.01939 repeats the μ₁₂ statement; no source relates it to baryon number or an anomaly.")

rep("  - So the ℤ₃ is the output of a rule that does not mention N: \"the gauge group is the anomaly-free part of the\n"
    "    unimodular group SU(A_F), components included\". The 11 Nov circularity (the group chosen as what N = 3 leaves\n"
    "    exact) is removed. The rule must be declared: the literal definition (det = 1) includes anomalous components, the\n"
    "    practised one (identity component) none of them.",
    "  - **The circularity is rephrased, not removed** (referee C, M1; my earlier sentence does not stand). CCM's own\n"
    "    Remark 2.17 says the μ₁₂ \"depends upon the presence of three generations\" (checked at source). The order is 4N\n"
    "    only because the determinant runs over all families; imposed per component, unimodularity leaves no finite\n"
    "    group (2106.10890). With the full determinant unimodularity does no work: the instanton-exact ℤ_{4N} lies in\n"
    "    μ_{16N} for every N, so \"the anomaly-free part of SU(A_F)\" is \"what the instantons leave exact\", the 11 Nov\n"
    "    choice stated for all N. Defensible wording: a prescription uniform in N, at equal count of inputs, whose output\n"
    "    depends on N through the multiplicity of H_F. It must be declared; there are four rules in the literature and\n"
    "    practice, not three.")

rep("  - Wording point for the papers (not applied): crux.tex l.3348–3350 and restatement.tex l.2607–2610 call Ad(u) an\n"
    "    inner automorphism;",
    "  - Wording point for the papers (not applied; objection confirmed by referee C): crux.tex l.3348–3350 and l.1448,\n"
    "    restatement.tex l.2607–2610 and l.1519, big.tex l.1698 and l.3600 call Ad(u) an inner automorphism;")

rep("- **Check XV: XV-AGAINST-D5, with a high threshold** (`xv/REPORT_XV.txt`; unrefereed; one benchmark point; control",
    "- **Check XV: XV-AGAINST-D5, with a high threshold** (`xv/REPORT_XV.txt`; refereed, stands with changes; one\n"
    "  benchmark point; control")

rep("  - After the free phase of the condensate aligns, every non-blind direction is lowered by |ε||I| and D5 never is: the\n"
    "    sign is fixed [C]. The X = ±8 terms see only full-rank directions (R⁴ ∝ det M · det q² on product directions);\n"
    "    the record's near competitors (bidoublet, D5+Φ, D5_R+D5_L, colour rank 2) are blind.",
    "  - After the free phase of the condensate aligns, every non-blind direction is lowered by |ε||I| and D5 never is: the\n"
    "    sign is fixed [A: a kinematic fact, zero average over the X orbit]. With X = 8 and X = 4 terms together one phase\n"
    "    cannot align both; only half the larger modulus is guaranteed. *Corrected (referee B, MUST):* the X = ±8 terms\n"
    "    vanish when the condensate spans fewer than four colours; they do not need full rank (a rank-4 direction has\n"
    "    |I|/N = 0.667). R⁴ ∝ det M · det q² holds on product directions. The record's near competitors (bidoublet, D5+Φ,\n"
    "    D5_R+D5_L, colour rank 2) are blind.")

rep("  - D5 loses ORDER above |ε| ≈ 0.056 (R⁴) and 0.073 (R²L²) of λ_N at Λ_b (0.094, 0.119 at μ*), to S8_R; confirmed by\n"
    "    direct minimisation at 0.8× and 1.25×. Rough to a factor 1.5; first order in ε; W1 content at Λ_b = 1e16,\n"
    "    λ_N = 1. A new face that B1T could not test.",
    "  - D5 loses ORDER above |ε| ≈ 0.056 (R⁴) and 0.073 (R²L²) of λ_N at Λ_b (0.094, 0.119 at μ*), to S8_R, at first\n"
    "    order in ε (reproduced by referee B). Solved exactly in ε for R⁴ + L⁴ the threshold is **0.048** (−15 %), S8\n"
    "    still first; not done for R²L². W1 content at Λ_b = 1e16, λ_N = 1. A face that B1T could not test; comparable\n"
    "    with B1T's 7.3 % only in its \"relative change of the potential\" unit, not with the 2.9e-3 of B1T-NARROW.")

rep("  - Reading: the unprotected terms act against the declared vacuum, but only at the per-cent level, about 120 orders\n"
    "    above what instantons regenerate. A tolerance, not a bound on N.",
    "  - Reading: the six X = ±8 terms (the N = 2 set) act against the declared vacuum only at the per-cent level, far\n"
    "    above what instantons regenerate. A tolerance, not a bound on N. At N = 1 the 32 X = ±4 terms reach a class next\n"
    "    to the near competitor D5_R + D5_L, and no threshold exists for them.")

if bad:
    for c, o in bad:
        print('ANCHOR COUNT', c, '::', o)
    sys.exit(1)
io.open(p, 'w', encoding='utf-8', newline='\n').write(s)
print('all anchors found once; NOTE.md written')
