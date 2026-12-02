# R4: adversarial referee of E_equivalences.md and P_principles.md (BRIEF4, 2026-09-23)

**Status: COMPLETE.** Both lens reports were read in full; both are marked COMPLETE by their authors (not partial).

**Scripts** (all mine, in `scratchpad\missing\stage4\referee\`, each with `_output.txt`):
- `rr_common.py`: an independent re-implementation of the one-family CCvS/KO-6 Pati-Salam finite triple. It is NOT copied
  from `r4_order_one.py` / `e_common.py`: weak (x) colour ordering, blocks (P_L, P_R, A_L, A_R), my own J, pi, D.
- `rr1_commutant.py`: the Majorana-block commutant results (E1-2, E1-3, E2-3; the Michel contrast).
- `rr2_fullseed.py`: order one w.r.t. A_SM, plus C_F; the maximal commutant with both blocks on (E4-1, E4-2).
- `rr3_naturalness.py`, `rr3b_nearU8_clean.py`: P-F1 (Casimir dressing, Michel fixed spaces, protection counts) and a
  near-U(8) test.
- `rr4_boyle_farnsworth.py`, `rr4b_bf_dirac.py`: the Boyle-Farnsworth second-order (associativity) constraint.
- `lit\bf_1401.5083.txt`: the Boyle-Farnsworth text (arXiv:1401.5083v3, fetched and extracted this session).

**Interpreter:** Codex Python 3.12 with `SR\scripts\_deps`. Nothing was written to the repository.

**Labels:**

| label | meaning |
|---|---|
| [E] | established in the corpus, or a reference I saw this session |
| [C] | computed here |
| [I] | inference |
| [S] | speculation |

**Verdict vocabulary (BRIEF4):**

| verdict | meaning |
|---|---|
| DERIVES | derives D5 from a premise not itself equivalent to the observed vacuum |
| EQUIVALENT | a restatement of D5 |
| CIRCULAR | presupposes an unbroken U(1)_em or SU(3) |
| INSUFFICIENT | needs extra input |
| DEAD | works only in the excluded identified reading |

**Reproduction first** [C, rr1]. Before trusting any new number I reproduced the known ones:
- KO-6 equalizer: 24 at nu_R nu_R; 13 on Schmidt-rank-two lines, both at angle 0.3 and at pi/4.
- Stage-3 r4 cone commutants: 24 (rank-one X), 14 (generic), 16 (maximally spread).

---

## 1. Headline

1. **"Is identification 1 new?" No, not as mathematics or as physics** [E, high]. ADDENDUM §1.2 says "the strongest connection is new: the vacuum-shape input is the kinematic core's own maximality premise". The same identification is already in the literature and in the programme's own paper:
   - CCvS 2013 (arXiv:1304.8050, JHEP 1311 (2013) 132; local text `stage4\lit\ccvs_1304.8050.txt` l.2070-2090, l.2856-2859) state it outright. They say that the order-one condition "arises as a vacuum solution of the spectral action", that the nu_R-direction Delta vev selects the SM subalgebra, and that the order-one condition "arises as a spontaneously broken phase".
   - CCM 2006 Prop. 2.11 gives the maximal subalgebra.
   - The programme's own Reading-A paper (`SR\paper_reading_A\sec7_spectral.tex` l.198-205) already identifies the nu_R direction with the order-one vacuum and the rank-one condition with purity. It even claims that this choice is "not" an input.
   - What is new is only programme bookkeeping: the dynamical "Majorana-shape sign" and the KO-6 D5 premise are one datum, and the spectral dynamics answers it the wrong way (the lock theorem).
   - Also not new, and missed by both lenses and by the corpus: Boyle-Farnsworth (arXiv:1401.5083, New J. Phys. 16 (2014) 123027) derive CCM's "massless photon" condition on the Majorana block from the associativity of an extended algebra. They start from the SM algebra (item 6).
2. **R1: the three load-bearing results.**

   | result | verdict | what I checked |
   |---|---|---|
   | (a) E's linear-arena commutant theorem (≤ 24, equality only on Segre squares) and "C_F alone gives nu_R nu_R only" | CONFIRMED | independent code plus an analytic re-proof |
   | (b) E's full-seed results (order one w.r.t. A_SM = 32, + C_F = 10 = CCM Def. 2.20; maximal commutant 20 iff CCM form up to a common SU(2)_L) | CONFIRMED | independent code plus my own proof |
   | (c) P's naturalness result (F1) | mathematics CONFIRMED; verdict "DERIVES" OVERSTATED | see item 3 |
3. **P-F1 is a restatement, not a derivation** [C + I, high].
   - F1's premise, "exact rank one, stable under PS-equivariant corrections", is itself equivalent to D5 under the same genericity F1 uses.
   - In the programme's own dynamics, genericity fails at leading order: the finite spectral potential is U(8)-invariant on the Majorana block, so every line is degenerate.
   - In that near-U(8) regime the choice is the sign of the (6,1,1)-(10,1,3) split kappa (rr3b):
     - kappa > 0 gives D5 (commutant 24);
     - kappa < 0 gives the maximally entangled line plus three states at kappa/4 m_R (commutant 13).
   - So "one superheavy Weyl state per family" is the wall bit, the one the lock theorem says fermion-induced dynamics answers the wrong way.
   - P's F1 (labelled DERIVES) and F9 (labelled EQUIVALENT) are the same argument with inconsistent labels.
   - Correct verdict for both: EQUIVALENT, an SM-free restatement. It does not presuppose U(1)_em or SU(3), and it usefully makes D5 redundant in the KO-6 hypothesis list once hyp:activation-global is read as "rank one, naturally".
4. **R2: hidden presuppositions** [C + I, high]. Every candidate called derives-D5 or promising has one:

   | candidate | hidden presupposition | verdict |
   |---|---|---|
   | naturalness (P-F1, F7-iii) | the exact rank-one activation; genericity (absent at leading order); the linear arena (on the cone arena F1 is an identity) | EQUIVALENT |
   | survival (P-F9) | the observed light right-handed count, or the seesaw count | EQUIVALENT |
   | one-body alignment (P-F5) | an external background that is either colour-breaking (excluded) or SU(3)-invariant | CIRCULAR / DEAD |
   | purity / Fock / (3,2) complex structure (E3) | no U(1)_em, SU(3) or J is smuggled in (the condensate defines J), but it presupposes that the internal carrier is a Cl(6,4)/Spin(10) spinor module and that the condensate should be pure (an SU(5)-singlet), and it has no source | EQUIVALENT |
   | photon / C_F and colour (E1, E2) | the photon's embedding | CIRCULAR, as E says |
   | Boyle-Farnsworth associativity | the SM algebra and a nonzero nu_R Dirac Yukawa; blind with the vacuum's own algebra E_Z and blind to Dirac-block misalignment | CIRCULAR for D5 |

5. **R3 verdict** [I, high]. D5 cannot be derived as a physical requirement from anything examined here. The cleanest physical statement to adopt (section 5) is: "the right-handed Majorana mass is carried by one state per family, and is technically natural". It is equivalent to D5, SM-free, and CCM's photon condition once the charges are named. It leaves open:
   - the doublet splitting;
   - the Dirac-block alignment;
   - the Yukawas, the scales and N_gen;
   - the energetic tension. The constraint must be imposed hard, and the SM Majorana vacuum is then not a stationary point of the unconstrained spectral action.
6. **Flag: unresolved tension with CCvS** [E + I, med]. CCvS assert that the SM vev is a local minimum, with the Hessian in the Delta directions nonnegative (`stage4/lit/ccvs_1304.8050.txt` l.2067-2069 and the Fig. 1 caption, l.2108-2115). They do so at hand-picked Yukawas (k_nu = k_e = 1, k_nuR = k_u = k_d = 2), with the Dirac vev comparable to the Majorana vev. The lock theorem (P4_referee R1-12) is a fixed-norm, U(8)-invariant statement.
   - The two are probably compatible: the Dirac block breaks U(8) at full strength only when v ~ w.
   - But the programme should say so explicitly. As written, a reader could take CCvS as a counterexample to "the spectral action prefers the spread vacuum".

---

## 2. R1: independent re-derivations

### R1-a. The linear-arena commutant theorem and "C_F alone" (E1-2, E1-3, E2-3, E3 Michel contrast): CONFIRMED [C + P, high]

**Numbers** [C, `rr1_commutant_output.txt`], all independent of E's code:

| test | result | E's value |
|---|---|---|
| J-compatibility, self-adjointness | both residuals 0 | |
| colour-support-one vacua H = c c^T (x) S, S rank one (nu nu, e e, random r r^T) | 24 | 24 |
| same, S rank two (nu e + e nu, 1_2, generic) | 23 | 23 |
| PS Lie stabiliser of the S rank-one and S rank-two vacua | 9 (+3 su(2)_L = 12) in both cases | ties at 12, as E says |
| random H by colour support w = 1, 2, 3, 4 | 23 / 13 / 7 / 5 | exactly E's |
| 20 random PS conjugates of the Segre square | all 24 | |
| exhaustive sparse scan (7806 H with 1-3 entries) | {5: 1656, 6: 624, 7: 3540, 8: 784, 13: 942, 14: 232, 23: 20, 24: 8}; the 8 maximisers all have rank 1 and P6 = 0 | E's 666-matrix scan is a subset; same conclusion |
| real sextet eps (x) omega | Lie stabiliser 13 + 3 = 16, commutant 5 | 16 / 5 |
| null sextet | 12 / 13 | |
| lepton (x) 1_2 | 12 / 23 | |
| C_F alone on the general D (72 Majorana + 128 Dirac real unknowns) | solution space 42 real; Majorana part = nu_R nu_R only (rank 2); Dirac: 20 complex entries, 12 colour-off-diagonal, 0 leptoquark, 0 weak-flip | exactly E's |

So "Michel's maximal little group anti-selects D5; the associative commutant selects it" is confirmed.

**Analytic re-proof** [P]. I re-derived E's proof independently. It is correct.
- Write the commutation conditions as H(q_R (x) 1) = (1 (x) m) H and H^dag (1 (x) m) = (q_R (x) 1) H^dag. H_L is always free (4).
- If m = 0, invertibility of nonzero quaternions forces q_R = 0. So the kernel of B -> M4(C) is trivial.
- If q_R = 0, m kills the colour support W and its adjoint does too, so m lies in M_(4-w)(C) on W-perp. That gives dim ≤ 2(4-w)^2 + 4 and a commutant ≤ 16 for w ≥ 2.
- For w = 1, H = c c^T (x) S. A product-tensor comparison forces m c = t c and c^dag m = t c^dag, so m = t (+) M3 (20 real). It also forces S q_R = t S.
  - Rank-one S: q_R is in the C fixing r, locked to t. B = 20, commutant 24.
  - Rank-two S: q_R = t 1 with t real. B = 19, commutant 23.

**Why it matters.** This is the backbone of the claim that D5 equals "the Majorana vacuum is the square of a Segre vector" on the whole ambient field. With C_F it also equals "only nu_R gets a Majorana mass".

### R1-b. The full seed (E4-1, E4-2): CONFIRMED [C + P, high]

**Numbers** [C, `rr2_fullseed_output.txt`]:
- **Order one w.r.t. A_SM:** 32 real.
  - Majorana (16): support pairs (u^c nu, u^c e, nu nu, nu e). This is exactly r4's list, and exactly Boyle-Farnsworth's 8 complex parameters {a, b, c, d} (their eq. 11).
  - Dirac (16): colour-universal to 2e-16, 0 octet entries, arbitrary 2x2 weak structure.
- **Adding C_F:** 10 real, i.e. nu nu plus the four diagonal Yukawas (k_u, k_d, k_nu, k_e). This is CCM Def. 2.20.
- **Control:** order one w.r.t. A_PS gives 8 real, with no Majorana block. This is CCvS's reason for dropping order one.
- **Commutant in A_PS with H = nu nu and Phi ≠ 0:**

  | Dirac block | commutant | order-one defect | C_F residual |
  |---|---|---|---|
  | CCM (four variants) | 20 | 0 | 0 |
  | CCM rotated by a common SU(2)_L | 20 | 0 | nonzero for the fixed C_F; a conjugate C_F works |
  | quark block rotated against the leptons | 19 | 0 | |
  | u_R->u_L with e_R->nu_L | 19 | | |
  | e_R->nu_L alone (CCM k_e up to SU(2)_L) | 20 | | |
  | lepton B = u v^T with v generic | 19 | | |
  | leptoquark | 10 | | |
  | octet | 6 | | |
  | colour-dependent Yukawas, all three colours distinct | 8 | | |
  | random | 1 | | |

  - Colour-universal family, random search: common u_L gives 20 (100/100); generic or independent u_L gives 19 (200/200).
- **Minor.** E reports 12 for "quark Yukawas colour-dependent". That value depends on the test point: two equal colours give M2(C) + C + C + C = 12. It is not a discrepancy.

**Analytic proof (mine)** [P].
1. The commutant lies inside E_H = A_SM.
2. The antiparticle Dirac condition forces Phi = A (x) P_q + B (x) P_l. This is colour-universal; otherwise the M3(C) part shrinks.
3. The particle condition then asks for pairs (lambda, q_L) with A D_lambda = q_L A and B D_lambda = q_L B.
4. For (A, B) ≠ 0 that space has real dimension ≤ 2. It equals 2 iff one quaternion frame u_L makes A and B both "diagonal".
5. So the commutant is ≤ 18 + 2 = 20, with equality iff Phi is CCM form up to a common SU(2)_L.

**Why it matters.** "Maximal commutant with both blocks active" reproduces CCM's order one plus photon up to gauge. That makes it the right NCG statement of D5 on the full D_F. Order one alone is blind to charge misalignment (defect 0 at 19), and so is Boyle-Farnsworth associativity (R2-f).

### R1-c. P-F1, naturalness: mathematics CONFIRMED, verdict OVERSTATED [C + I, high]

**Confirmed** [C, `rr3_naturalness_output.txt`]:
- **Dressing eigenvalues** equal the formula (C2(R) - 2 C2(fund))/2 exactly:

  | generators | on (10,1,3) | on (6,1,1) |
  |---|---|---|
  | su(4) | +3/8 | -5/8 |
  | su(2)_R | +1/4 | -3/4 |

  The singular values of M + 0.01 C(M) are [1.0063] for D5 and rank 4 for entangled lines.
- **Michel test.** I used the stab(H)-fixed subspace F(H) and its part normal to the orbit.

  | vacuum | dim_R F | normal part | invariant-matrix rank | protected RH states (gauge only) | protected with U(1)_F |
  |---|---|---|---|---|---|
  | D5 | 2 | 1 (critical for EVERY invariant potential) | 1 | 7 | 7 |
  | line t = 0.15 / 0.40 | 10 | 8 | 8 | 0 | 4 |
  | maximally entangled line | 6 | 5 | 8 | 0 | 4 |
  | lepton (x) 1_2 and lepton (x) (nu e) (rank 2) | 2 | 1 | 2 | 6 | 6 |

  So among rank-one vacua, D5 is the unique universally critical, maximally protected one. P's s9d and s10 numbers are reproduced.

**Overstated.** Three independent reasons.
1. **The premise is D5 in disguise** [I, high].
   - Under the genericity F1 uses, a rank-one vacuum is critical only if it is D5. So "rank one + genericity" is logically equivalent to D5.
   - The logical content of the premise is therefore the set of D5 vacua. BRIEF4's DERIVES requires a premise not equivalent to the vacuum. This fails, so the verdict is EQUIVALENT.
   - P concedes the substance: "D5 is either implied by naturalness plus the rank-one hypothesis, or identical to the wall sign" (P_principles §2 F1, "Why it matters").
   - But P ranks it first as DERIVES, while F9 (survival, the same argument with "7 light right-handed states" as premise) is ranked EQUIVALENT. The two labels are inconsistent.
2. **Genericity is absent where the programme lives** [C + E, high].
   - The finite spectral potential Tr F(D_F^2) depends only on the singular values of H. It is invariant under H -> U-bar H U^dag, a J-commuting unitary. So it is U(8)-invariant, and every line is degenerate. P's own s10 shows this: "with U(8)-invariant terms only, every line is critical".
   - U(8) breaking comes only from gauge loops (O(g^2/16 pi^2)) and from the Dirac block (O(v^2/m_R^2)).
   - In that near-U(8) regime I minimised V = -|H|^2 + |H|^4 - 0.5 tr((HH^+)^2) + kappa |P6 H|^2. The U(8) part prefers rank one [C, `rr3b_nearU8_clean_output.txt`]:
     - kappa = +0.05: the vacuum is D5 exactly (commutant 24, gradient 1e-13).
     - kappa = -0.01 / -0.05: the leading vector is maximally entangled (Schmidt values 0.7071, 0.7071), plus three singular values 0.0025 / 0.0127 ≈ |kappa|/4. The commutant is 13.
   - On the exact line manifold, both endpoints t = 0 and t = pi/4 are critical for every invariant function, and the sign of kappa picks one.
   - So the "one superheavy state" premise fails only by O(kappa). Whether it holds is the sign of kappa, which is the wall.
   - The lock theorem (P4_referee R1-12, a fixed-norm, U(8)-invariant statement) says fermion-induced dynamics never prefers rank one unless the gauge form factor turns negative below about 2 m_R.
3. **On the programme's actual special-seed field space (the cone) the argument is empty** [C, rr1].
   - rank H(X) is 1 or 4, and rank 1 iff rank X = 1 iff D5. So "one heavy state" is D5 identically there.
   - F1 has content only on the ambient linear arena Sym^2(C^8).

**What F1 does achieve** [I, high], and it is worth recording. KO-6's hyp:activation-global
(`spectral_algebra_paper\y14_cartan_spin_finite_algebra.tex` l.1150-1155: "the J-real rank-one block D_{z,m}", with "no origin,
magnitude, or dynamics for m") plus technical naturalness in the ambient field space implies D5. So the paper's
"independent" D5 (l.83-84, l.1221-1222) is redundant IF the activation hypothesis is strengthened to "rank one, naturally".
The input count does not fall: the single remaining bit is the locked one.

**Cheap refutation test.** Compute the sign of the U(8)-breaking (6,1,1)-(10,1,3) split from the corpus's own one-loop gauge potential (P2_qft) on the linear field. kappa > 0 would make "one heavy state" consistent with the gauge dynamics; kappa < 0 would make it locked. P's own s4 says the gauge CW term prefers entangled (Sum m^4: 8.25 vs 3.75), which suggests kappa < 0 [I, med].

---

## 3. R2: hidden presuppositions, candidate by candidate

### R2-a. Naturalness / Michel isolation + line (P-F1, F7-iii) [C + I, high]

Hidden presuppositions:
- (i) The exact rank-one activation. This is the wall bit, and it is equivalent to D5 under genericity.
- (ii) Genericity of the PS-invariant, U(8)-breaking terms. This is false at leading order in the spectral dynamics.
- (iii) The linear arena. On the cone the statement is an identity.

No U(1)_em, SU(3) or complex structure is smuggled in. **Verdict: EQUIVALENT (SM-free).**

### R2-b. Survival / light chiral spectrum (P-F9) [C + I, high]

- The premise is either "at least 7 light right-handed Weyl states per family" (observed) plus a nonzero Majorana block (the KO-6 hypothesis), or "exactly one superheavy state" (the seesaw count, not observed).
- With 't Hooft/Georgi survival, either premise gives D5. D5 protects 7; every competitor protects at most 6 (rr3).
- It does not presuppose which group is unbroken, so it is not CIRCULAR.
- But its premise is an observed property of the SM vacuum and, under survival, equivalent to D5. **Verdict: EQUIVALENT to an observation.** It is the best-motivated SM-free form (section 5).

### R2-c. One-body alignment (P-F5) [I, high]

- The extremal eigenvector of A (x) 1 + 1 (x) B is a product, i.e. D5 with any orientation. But the background (A, B) is an external PS-breaking field, and there are only two options:
  - A has a nondegenerate top with a generic rest. That breaks colour explicitly in every other sector (excluded).
  - A is SU(3)-invariant (a B-L-type chemical potential), with B along T3R. That presupposes the colour-lepton split and the T3R Cartan, i.e. the SM embedding (CIRCULAR).
- P already found there is no source (Schur; Gauss-law neutrality), and the only geometric source is the framed observer. **Verdict: CIRCULAR / DEAD.**

### R2-d. Purity / Fock vacuum / G-compatible complex structure (E3; P-F3b, F8) [E + C + I, high]

- **No complex structure is smuggled in.** The condensate defines J_L itself, and its type (3,2) is forced by the (6,4) inertia (`SR\paper_reading_A\sec5_sm.tex` prop:32). No U(1)_em or SU(3) is presupposed.
- **But purity presupposes structure beyond PS.** Purity is defined relative to Cl(10) or Cl(6,4) acting on the whole 16. It uses the maps between (4,2,1) and (4bar,1,2) that PS alone does not supply. E's own equivalence "SU(5)-singlet for some SU(5) ⊂ Spin(10)" shows that adopting purity is adopting Michel maximal isotropy for Spin(10) on the spinor (stabiliser 24 against 15; E3-1 table).
  - In the separated reading, the charged-graviton argument puts PS in a bundle separate from the vertical frame bundle. There the fibre's Cl(V, G) acts on the internal carrier only by kinematic identification, and no dynamics refers to it.
  - The framed observer is the one corpus source of purity, and it lives in the identified reading (DEAD).
- **Verdict: EQUIVALENT** (an SM-free restatement, with a GUT-type presupposition and no source).

### R2-e. Unbroken colour, massless photon, C_F (E1, E2) [C, high]

Confirmed as CIRCULAR:
- CCM's C_F = {(lambda, lambda, 0)} names the lepton colour line and the T3R/T3L Cartan directions, i.e. the photon's embedding.
- "Some conjugate of C_F" removes the orientation but not the type.
- Colour is INSUFFICIENT on the linear arena (23, rank-two S; rr1).

### R2-f. Boyle-Farnsworth associativity (NOT examined by either lens; not in the corpus per BRIEF) [E + C, high]

**Reference** [E]. Boyle & Farnsworth, arXiv:1401.5083, New J. Phys. 16 (2014) 123027. Text extracted to
`stage4\referee\lit\bf_1401.5083.txt`, l.160-216.
- Associativity of B = A (+) H implies order zero, order one and a new constraint [[D, L_a], [D, R_b]] = 0.
- It has four solution branches. Branch (i) sets "the 7 unwanted parameters (b, c, d) to zero, without the additional ad hoc assumption". In CCM that assumption is the massless-photon condition.
- They start from A_F = C + H + M3(C).

**My check** [C, `rr4_boyle_farnsworth_output.txt`, `rr4b_bf_dirac_output.txt`]:
- **With A_SM and CCM Yukawas:**
  - nu nu passes (0).
  - nu nu + nu e fails (second-order residual 8.1); so does nu nu + u^1 nu (8.7).
  - With the nu_R Dirac column zero (BF branch iii) or with no Dirac block, nu e passes again (0).
- **With the entangled line's own E_Z (dim 13):** the second-order residual is 0. The constraint is blind to D5.
- **With the charge-misaligned Dirac block:** order one and second order are both 0 (commutant 19). It is blind to Dirac alignment.

**Verdict for D5: CIRCULAR.** It presupposes the SM algebra, which is the output of D5, plus a nonzero nu_R Dirac Yukawa.
- It is still the best literature derivation of the Majorana-block photon condition from a geometric axiom.
- It weakens E's remark that "CCM need C_F as a separate axiom" (E4-2). On the Majorana block, associativity supplies C_F once the algebra is given.

### R2-g. The orchestrator's other kinematic candidates

- **Charge superselection:** INSUFFICIENT, or CIRCULAR if sharpened (P-F2). Confirmed by reasoning: every line leaves a massless u(1).
- **Genuine spectral triple / all axioms:** order one is automatic for the vacuum's own E_Z (trivially, since [D_M, a] = 0 on E_Z), and Boyle-Farnsworth second order too (rr4). Maximality is the whole content (CCM Prop. 2.11). **EQUIVALENT.**
- **The (6,4)-forced complex structure:** fixes the TYPE (3,2) once a compatible J exists. It does not force the condensate to define one. **INSUFFICIENT.**

---

## 4. The novelty question ("is identification 1 new?") [E, high]

| claim | status | source seen |
|---|---|---|
| SM vacuum = the vacuum in which order one is restored; "the first order condition arises as a spontaneously broken phase of higher symmetry and is not imposed from outside" | NOT NEW | CCvS arXiv:1304.8050, local text l.2070-2090, l.2856-2859 |
| maximal subalgebra admitting off-diagonal (Majorana) D is C + H + M3(C), unique up to automorphism | NOT NEW | CCM hep-th/0610241 Prop. 2.11 (local text l.380-386) |
| [D, C_F] = 0 "is to ensure that the photon will remain massless" | NOT NEW | CCM Remark 2.19 (l.567-569) |
| photon condition (the 7 parameters) derivable from associativity, given A_F | NOT NEW | Boyle-Farnsworth 1401.5083 (l.191-216) |
| nu_R direction = order-one vacuum = purity of l | NOT NEW to the programme | Reading-A `sec7_spectral.tex` l.198-205 |
| the KO-6 D5 maximiser is 24 vs 13 | programme result | y14 thm:variational l.1205-1225 |
| the Majorana-shape SIGN of the dynamical wall and D5 are one datum; the spectral action answers it the wrong way | NEW, programme-internal bookkeeping | ADDENDUM §1.2, lock theorem |
| arena-by-arena equivalences: linear-arena commutant theorem; C_F-alone; maximal commutant with both blocks = CCM up to SU(2)_L; naturalness redundancy of D5 given a natural rank-one activation | new to the programme | elementary; novelty against the wider literature UNVERIFIED |

- Recommended wording for the ADDENDUM: replace "the strongest connection is new" with "the dynamical Majorana-shape input coincides with the KO-6 D5 premise, which is the Pati-Salam form of CCM Prop. 2.11 and of CCvS's order-one-restoring vacuum; what is new here is that the programme's dynamics answers it the wrong way."
- Note also: Reading-A sec7 l.198-205 says the nu_R direction "is not" an input, being "selected by the order-one axiom". After the lock theorem that sentence is too strong. "Selected by" should read "selected by imposing".

---

## 5. R3 verdict (at most eight sentences)

1. No: nothing examined by the lenses or by me derives D5 from a physical premise that is not itself, under the stated genericity, equivalent to the SM Majorana vacuum; every candidate is EQUIVALENT, CIRCULAR, INSUFFICIENT or DEAD.
2. It cannot be derived energetically inside fermion-induced dynamics (lock theorem), and naturalness only trades D5 for the equally underived and energetically disfavoured statement "exactly one superheavy right-handed Weyl state per family" (rr3b: the sign of kappa decides).
3. The cleanest physical statement to adopt is: **"the right-handed Majorana mass is carried by a single state per family and is technically natural, i.e. the other seven right-handed states are protected by the unbroken symmetry."** It presupposes neither U(1)_em nor SU(3), and it is equivalent to D5.
4. That statement is equivalent, once the observed charges are named, to CCM's photon condition ("the Majorana mass conserves electric charge", [D, C_F] = 0). In NCG form it is "maximal first-order algebra" (CCM Prop. 2.11 plus Def. 2.20 up to SU(2)_L). Its kinematic twin is "the condensate is the square of a pure spinor (Fock vacuum) of Cl(6,4)".
5. The cost: it must be a HARD kinematic constraint, restricting the Majorana field to the PS orbit of nu_R nu_R, which removes the six d_R-type tachyons. The SM vacuum is then a constrained stationary point, not a minimum of the unconstrained spectral action. This energetic tension with the spectral action stays open, and the programme should say whether CCvS's hand-picked local minimum is compatible with the lock theorem.
6. It leaves open:
   - the doublet splitting (the A_SM truncation removes the second doublet by fiat, and the light mass remains CCM's e-term tuning);
   - the Dirac-block alignment (C_F on the Dirac block; order one and Boyle-Farnsworth associativity are blind to it);
   - the Yukawas, the scales and N_gen.
7. The one remaining energetic route in the corpus is the two-region boundary calculation (ADDENDUM §5, prior about 10%). A success there would be the first genuine DERIVES; until then D5 should be declared as an axiom of the vacuum.

---

## 6. Findings (dense list)

- **F-R1a** Linear-arena commutant theorem and C_F-alone. CONFIRMED independently: all E numbers, plus an exhaustive 7806-matrix sparse scan and an analytic proof [C + P; high]. Verdict: EQUIVALENT.
- **F-R1b** Full seed. Order one w.r.t. A_SM gives 32, + C_F gives 10 = CCM. The maximal commutant with both blocks active is 20 iff CCM form up to a common SU(2)_L. CONFIRMED [C + P; high]. EQUIVALENT.
- **F-R1c** P-F1 mathematics CONFIRMED (Casimirs; D5 the unique universally critical rank-one vacuum; protection 7/0/6). The "DERIVES" verdict is OVERSTATED and should be EQUIVALENT (SM-free) [C + I; high].
- **F-R1d** Near-U(8) test. The kappa sign decides: kappa > 0 gives D5 (24); kappa < 0 gives max-entangled plus three states at kappa/4 (13). "One heavy state" is the wall bit [C; high].
- **F-R2a** The naturalness premise is equivalent to D5 under genericity. Genericity is absent at leading order (the spectral potential is U(8)-invariant). The argument is empty on the cone [C + I; high].
- **F-R2b** Survival (P-F9) is the same argument as F1, and the labels are inconsistent. It is EQUIVALENT to an observation, not circular [I; high].
- **F-R2c** One-body alignment needs a colour-breaking or SU(3)-invariant external background: CIRCULAR / DEAD [I; high].
- **F-R2d** Purity presupposes the Cl(6,4)/Spin(10) spinor structure (the SU(5)-singlet form) and has no source in the separated reading. It smuggles in no J and no SM group. EQUIVALENT [E + I; high].
- **F-R2e** Photon, C_F and colour: CIRCULAR, confirmed [C; high].
- **F-R2f** Boyle-Farnsworth associativity (1401.5083) derives the Majorana-block photon condition given A_SM and a nonzero nu_R Dirac Yukawa. It is blind with E_Z and blind to Dirac misalignment: CIRCULAR for D5. It is missing from the corpus and relevant to Q1 [E + C; high].
- **F-Q1** The identification in ADDENDUM §1.2 is not new. CCvS 2013 state it; CCM 2006 Prop. 2.11 is its algebra; the programme's own Reading-A sec7 made it. Only the "same bit as the wall sign" bookkeeping is new [E; high].
- **F-T** Tension: CCvS's claim that the SM vev is a local minimum (at hand-picked Yukawas, with v ~ w) against the lock theorem. Probably a regime difference (U(8) broken by the Dirac block at full strength). Unresolved and should be stated [E + I; med].
- **F-R3** Verdict: D5 is not derivable from anything examined. Adopt "single-state, technically natural Majorana mass" (SM-free, equivalent to D5 and to CCM's photon condition) as a hard constraint. Open items: the doublet splitting, the Dirac alignment, the Yukawas, the scales, N_gen, and the energetic tension [I; high].

---

## 7. Asked or relevant, but not done

- **The sign of kappa from the corpus's own one-loop gauge potential** on the linear field. Not computed; it is the cheap test that would settle whether the naturalness form is locked by the gauge sector too. P's s4 suggests kappa < 0 [I, med].
- **CCvS's Delta-Hessian at the physical hierarchy v/w ~ 1e-12, with the boundary relations.** Not recomputed. Needed to close F-T.
- **The Boyle-Farnsworth follow-up** (Farnsworth-Boyle, arXiv:1408.5367, New J. Phys. 17 (2015) 023021; abstract seen: a U(1)_{B-L} and a singlet sigma of B-L charge 2). Not read in full. Whether its "symmetries of a NCG" reformulation selects the algebra, and hence D5, is UNVERIFIED.
- **Chamseddine-Connes, arXiv:0706.3688 ("Why the Standard Model")**: abstract seen via search. Its classification singles out the SM geometry "under an additional hypothesis of quaternion linearity". Whether it gives a physical reason for the maximal subalgebra was not checked (UNVERIFIED).
- **Michel maximal isotropy for the non-compact frame group Spin(6,4) on the 16.** Not computed. E did only compact so(10).
- **Three families** (per-family D5 with different (c, r)). Not tested by anyone.
