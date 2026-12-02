# Scoping SQ: where could a positive, weighted perfect square come from? (27 Nov 2026)

*Brief: BRIEF_SQ.txt. Predictions: PREDICTIONS_SQ.txt (frozen before computing, with a disclosure of two weight sets
worked out in my head while reading). Scripts and outputs: working/sq_clebsch.py (+ _output.txt), working/sq_weights.py
(+ _output.txt), py -3.11, one thread. Unrefereed, one agent. Labels: [R] record file:line, [C] computed here,
[A] short algebra here, [L-mem] literature from memory (never decisive), [E] estimate, [I] inference.
N = spectral_route_2026-09/notes.*

## Short answer

- **No mechanism examined gives the benchmark's square with weights fixed by structure.** Every route either
  leaves the weights as free couplings (a swap), or fixes them at values the light Higgs cannot use, or gets the sign
  wrong.
- The one symmetry-type source, U(1) charges (C1 D-terms, C3 vector loops), can only give (1,1,1) or (1,0,0). The
  record's Yukawas force q_Phi = q_Sigma, but the benchmark needs w_S/w_F ~ 1.7 [A, C].
- Negative-norm exchange (C2) is C1 under another name: B3 pushes it to the auxiliary limit. Weighting by the (8,8)
  form gives (1,-1,-1): portals -1, -1, +1 and |w_F| = 1, so both the sign and the size are wrong [C]. The rotated
  form gives the featureless norm, which is already recorded as failing.
- C3, C4 and C5 are closed by the record's concavity theorem, by the gauge-Higgs closure, and by "QFP none / no
  stable ray". In C6 the scalaron (rank one, weights xi_i, light scalaron needed) and fermion loops stay
  MODEL-BUILDING, both already in the record.
- Weight-set scan: 4 HIT and 1 NEAR in 76 sets. The background is 1.3 % (pool shuffle) and 0.6 % (log-uniform). The
  hits are p_i proportional to the Casimir (PS: w = 0.48, 0.92; SO(10): 0.60, 1.00) and a Fierz convention factor
  of 1/2. **None counts.** No structure gives sqrt(C2) couplings with the portals at exactly 1; natural Casimir
  weights are linear in C2 and miss (w_F = 0.23 or 0.36). The Fierz 1/2 goes away under canonical normalisation.
- R5: nothing lowers the count; 7 hard items stay. Prior that some mechanism of this kind delivers the square:
  about 2 %.

## 0. Record check (what is already closed; DISPOSITIONS take precedence)

| item | record | bearing |
|---|---|---|
| boundary and band | status_summary NOTE l.48, l.94-97; glhr_lib.py l.8-11: V = (1/4)(sqrt(lN) A + sqrt(pF) F + sqrt(pS) S)^2, with A, F, S the squared norms of the real components (A = abs(Delta_R)^2 + abs(Delta_L)^2) | w_F = sqrt(pF/lN), w_S = sqrt(pS/lN) [R] |
| coordinator correction (27 Nov) | the band is K1's one-at-a-time flag band; pS's top end (1.43) is an extrapolation; GL-SQ has a passing perfect square at (pF, q) = (0.169, 5.33), i.e. w_F = 0.41, pS = 0.90 (gl_mechanisms NOTE l.708); portals never varied (status l.97) | I grade "slightly outside" as NEAR (needs a re-fit), not a miss; the robust feature is pS ~ 0.9 |
| concavity theorem | b1_origin SCOPING_REPORT l.221-238: a sector coupled to the norm with a positive measure gives a concave V (wrong sign). Ways out: counterterm, auxiliary (D-term), fermions | closes C3 loops, C4 and every healthy-boson mediator [R] |
| one-charge D-term | same, l.240-250 (row 8, l.429): CLOSED. SUSY excluded by strict K2 (k2_uv_screen NOTE l.49 via l.243-245); the equal-charge U(1) is W1's PQ, which is anomalous | C1 equal-weight case closed; the weighted case is new |
| PS-valued auxiliary | auxiliary_moment_map_screen NOTE l.17-30: a non-compact mu_p vanishes on the carrier; the compact D-term prefers anti-D5. CLOSED | non-abelian D-terms are shape terms, not norms [R] |
| fermion loops; constraint | b1_origin l.292-309 (MB, net >= +1); l.311-317 (pointwise constraint MB, declares v, uncontrolled) | C6 [R] |
| gauge-Higgs | b1_origin l.325-327: CLOSED, commutator squared | C4 [R] |
| RF / TD | DISPOSITIONS_RF_TD l.6-33: Spin(6,4) cone a Q10^2 + b P10^2 + lambda Q126^2 + c Q10 Q126; "square of one form" = a swap (SF-RF-2); Z_3 collapses RF-a to (Tr X)^2 unless the sextet convention of Test BS (SF-RF-3); b84, b86 forbidden (SF-RF-1). TD l.38-42: the pole washes nothing out | C2 comparison [R] |
| XI, LG | DISPOSITIONS_XI l.29-32; DISPOSITIONS_LG l.20-22 (S1: with the scalaron, the rank-one square (3/4)(m_s^2/M^2)(sum xi_i phi_i^2)^2, light scalaron needed, MB), l.39-45 | C6 scalaron [R] |
| SS | DISPOSITIONS_SS l.11-15, l.29-31: hyperquark loop = positive single trace preferring maximal rank; class (d) Krein CLOSED | C2 / C6 [R] |
| Krein readings | dynamics_options working/A_spectral_action.txt l.55 (T29: Krein-negative Sigma gives 9 tachyonic vectors; Lee-Wick dead); boson_channel_tests depth/REPORT l.107 (ghost LR blocks flip the exchange sign) | C2 [R] |
| RG | quartic_qfp DISPOSITIONS_QFP l.5 (QFP-NONE); ir_universality DISPOSITIONS_IRU l.6 (no stable ray); gl_mechanisms NOTE l.466 (B1 is an unstable ray) | C5 [R] |
| swap rule | DISPOSITIONS_ST l.50-53, l.90: a number replaced by a condition counts as a swap; T_hard stays 7. Sigma tie pS = lN passes (TIE-HOLDS) | any w_S = 1 structure is already a recorded swap |
| Casimir norms | classicality_screen NOTE l.121: sum_a abs(T_a H)^2 = sum C2 abs(H_irrep)^2, the natural Casimir-weighted norm (linear in C2) | checked in s.7 [R] |
| U(1)_X, Z_3 | fermion_number_fix REPORT l.7-8, l.121, l.128: Delta_R and Delta_L have X = +2, Phi and Sigma X = 0; gauged Z_3 = exp(2 pi i X/3) | C1 charges [R] |

Grep over N for "Hubbard", "mimetic", "Lee-Wick", "fakeon", "BF" found no test of a *weighted* square: only the
equal-weight D-term (above), the PS-valued auxiliary, and Krein/ghost readings of the scalars themselves. So the
weighted forms are new; everything else is cited, not re-graded.

## 1. C1 auxiliary / constraint fields

Algebra [A]. L = D^2/2 + D(sum q_i N_i - v^2) gives V = +(1/2)(sum q_i N_i - v^2)^2, with D of mass dimension 2 and
q_i dimensionless. With v = 0 this is B3-safe; v != 0 is a Fayet-Iliopoulos mass term and breaks B3.
- **Which frameworks give such a D?** Supersymmetry: K2 excludes it [R]. That closes only the SUSY D-terms; nothing
  else makes D non-propagating *and* fixes q. Hubbard-Stratonovich is an identity that rewrites a positive square
  someone has already declared (in Euclidean signature the D contour is rotated). Lagrange multipliers turn the
  square into a constraint (record 3.7, MB). The constraint form with Krein signs, A = F + S at v = 0, puts D5
  (F = S = 0) off the constraint [A]. BF and first-order formulations make connections, not norm-valued scalars,
  auxiliary; the record's version is H9 s.5(b), "block deleted" (auxiliary screen l.27). Mimetic constraints are on
  derivatives, not on norms. So the q_i are free couplings: declared.
- **U(1) charges (the only structural q's).** By Schur, a U(1) whose D-term is PS-invariant must commute with PS. It
  then acts by one phase on each irreducible multiplet. B-L, T3R, hypercharge and Cartan generators do not commute
  with PS, so they give shape terms, not norm weights. Write a, b for the fermion phases on psi and psi^c. The
  record's Yukawas (f on Delta_R and its parity image; y and s both non-zero at K1, status l.118) then force
  abs(q_R) = 2 abs(b), abs(q_L) = 2 abs(a) and abs(q_Phi) = abs(q_Sigma) = abs(a+b) [A]. A common triplet weight
  needs abs(a) = abs(b). That leaves (1,1,1) (PQ / 16-number type) or (1,0,0) (X: Delta +2, Phi and Sigma 0 [R]).
  **Theorem: every such U(1) has w_S/w_F = 1, whether the weights are q or q^2 [A, C: sq_weights s.1].** The band
  needs 1.29-2.67. A U(1) acting only on scalars is broken by the Yukawas back to this family; Z_3 is discrete and
  has no D-term.

| C1 | |
|---|---|
| sign / rank | + / one (when D exists) |
| weights | q_i: free couplings, or {(1,1,1), (1,0,0)} if they are U(1) charges |
| structural? | only as U(1) charges, which miss the band; otherwise declared |
| portals | exactly 1 (square) |
| PQ items | not supplied (D is PQ-neutral) |
| B3 / K2 / Z_3 / parity | B3 ok iff v = 0; K2 kills the SUSY source, a non-SUSY D has no source; Z_3 ok; parity ok |
| record | equal-charge D-term CLOSED (b1_origin l.240-250); multiplier MB (l.311-317) |
| R5 | 0 (q_i swap for lN, pF, pS) or worse |
| grade | **CLOSED** for structural weights (theorem); a free auxiliary is B1 restated (declared) |

## 2. C2 negative-norm (Krein, Lee-Wick, fakeon) scalar exchange

- **Reduction to C1 [A].** A propagating singlet sigma of dimension 1 couples to N_i through a *dimensionful*
  trilinear mu sigma N, which breaks B3, and it has a mass M. If it is a ghost or a fakeon (the same real tree-level
  contact term), V = +(mu^2/2M^2)(sum c_i N_i)^2 for p << M. That is C1 with D = mu sigma/M, the infinitely heavy
  ghost being the auxiliary limit. A ghost with a dimensionless coupling, sigma^2 N, contributes only at loop level.
  The weights c_i are couplings again.
- **Which ghost does the record allow?** The only negative-norm singlet is the conformal (trace) mode of the metric
  fluctuation (SCAN l.31, "trace negative"). It couples to matter through T^mu_mu: with xi = 1/6 and B3 that is zero
  classically, and with xi != 1/6 it couples through box(phi^2), which gives no potential at zero momentum [A]. That
  leaves gravity, i.e. LG's verdict [R]. The Krein-negative fields of the record are the scalars themselves (Phi and
  Sigma under the (8,8) form, the LR blocks), and reading them as ghosts is closed: T29 (9 tachyonic vectors) and
  SS class (d) [R].
- **Form-sign weighting [C: sq_clebsch].** The script builds Sym^2(16) explicitly (rank 10 + 126 = 136). The
  induced form Tr(S h S^dag h) is +1 on (10,3,1), (10,1,3) and both (6,1,1), and -1 on (1,2,2) (in the 10) and
  (15,2,2) (in the 126); signatures (6,4) and (66,60), as in the record. In canonical normalisation every component
  has U(16) weight 1 and Krein weight +-1. (The output's SU(4) Casimir column is twice the T(4) = 1/2
  normalisation, because so(6) is normalised with Sigma_ij = [g_i, g_j]/4: 9, 8, 5 means 4.5, 4, 2.5.) A ghost coupled to Tr X = Q10 + Q126 gives, in the benchmark's
  positive-norm variables, **(A - F - S)^2: w = (1, -1, -1), portals sAF = sAS = -1, sFS = +1.** The benchmark needs
  (+,+,+) and abs(w_F) ~ 0.55. That boundary also has a tree-level flat cone A = F + S, which mixes Delta with Phi
  and Sigma at one scale and threatens v << m_R [I, not computed]. With RF's diag(1, i) rotation it becomes the
  featureless (1,1,1), already recorded as failing (pF = 1).
- **Against RF-a's cone [A].** At its rank-one edge c = +-2 sqrt(a lambda), (sqrt(lambda) Q126 +- sqrt(a) Q10)^2 =
  (sqrt(lambda) A -+ sqrt(a) F - sqrt(lambda) S)^2. So w_S = -1 always (Delta and Sigma sit in one irrep with
  opposite form signs), i.e. sAS = -1. Only the rotated form gives w_S = +1, which is the record's RF-a with
  pS = lN and pF = a/lambda free: a swap, with the Z_3 and PQ problems (SF-RF-1..3) [R].

| C2 | |
|---|---|
| sign / rank | + / one |
| weights | c_i (couplings); structural options (1,1,1), (1,-1,-1), or (1, free, +-1) per Spin(6,4) irrep |
| structural? | the options are structural but miss the band (sign or size); in-band needs a free a/lambda |
| portals | (1,-1,-1) gives -1, -1, +1 (wrong); the rotated version gives +1 at the cost of a condition (swap) |
| PQ items | not supplied (b84, b86 forbidden by the forms, SF-RF-1) |
| B3 / K2 / Z_3 / parity | propagating ghost breaks B3 (mu, M); K2: a ghost singlet is not in the record's admissible content [I]; Z_3: only (Tr X)^2 survives (SF-RF-3); parity ok |
| record | Krein scalars CLOSED (T29; SS (d)); RF-a = swap (SF-RF-2) |
| R5 | 0 at best (RF-a), else worse |
| grade | **CLOSED** (form-sign version: wrong portal signs and wrong abs(w_F)); RF-a stays as recorded (FILTER / swap) |

## 3. C3 vector / tensor exchange

- A massive vector exchanged between currents gives J_mu J^mu / M^2 [A]. J_mu = sum q_i phi_i^dag i d_mu phi_i
  contains derivatives, so at zero momentum there is no potential. A massive spin 2 couples to T_mu nu: the
  potential part of T gives V^2/M^2 (dimension 8), and the trace part brings back the xi terms (LG) [A].
- A loop of a U(1) vector whose mass comes from the scalars, M_V^2 = 2 g^2 sum q_i^2 N_i, is a rank-one norm with
  weights q_i^2. Its Coleman-Weinberg term +3 M_V^4 ln(M_V^2/mu^2)/(64 pi^2) is negative below the cutoff:
  concave, theorem 3.0 [R l.227]. And q_i^2 lies in {(1,1,1), (1,0,0)} by s.1. U(1)_X and PQ are anomalous
  (fermion_number_fix l.91; b1_origin l.249).
- Grade **CLOSED**. R5 0.

## 4. C4 extra-dimensional origins

- Gauge-Higgs: commutator squared, CLOSED [R l.325-327].
- Orbifold-odd bulk scalar chi coupled on the brane as (d_5 chi) O delta(y) [A]. The mode sum gives
  <d5 chi d5 chi>(0,0) = delta(0) - p^2 G_even. Integrating out the (healthy) chi therefore gives
  -(1/2) delta(0) O^2 at contact level: wrong sign, divergent, theorem 3.0 again. In 5D SUSY the auxiliary D
  cancels exactly this delta(0) term (Mirabelli-Peskin [L-mem]), so the "positive D-term" needs SUSY, which K2
  excludes. A_5 has no gauge-invariant brane coupling to a norm without derivatives [A].
- Grade **CLOSED** (non-SUSY: wrong sign; SUSY: K2). R5 0.

## 5. C5 RG

The record contains no attractive or invariant rank-one surface of the 191-quartic flow: QFP-NONE with a
certificate [R DISPOSITIONS_QFP l.5]; no angle-stable ray [R DISPOSITIONS_IRU l.6]; B1 is an unstable ray
[R gl_mechanisms NOTE l.466]; the pole washes nothing out [R DISPOSITIONS_RF_TD l.38-42]. The only invariant square
on record is v = 0 of the U(16) two-coupling flow (DISPOSITIONS_SS l.17-19): featureless, and broken by the gauge
loops. Grade: **CLOSED as far as the record goes** (no new computation).

## 6. C6 other mechanisms

| mechanism | sign / rank / weights | status | grade |
|---|---|---|---|
| scalaron (R + R^2/6m^2 + xi_i phi_i^2 R) | Einstein frame (3/4) m^2 M^2 [1 - Omega^-2 (1 + sum xi_i phi_i^2/M^2)]^2: a positive rank-one square with weights xi_i. At p << m_s the scalaron's own shift cancels it (theorem 3.0) [A; L-mem: Ema 2017, Gorbunov-Tokareva 2018], so it needs a light scalaron. lN ~ 1 needs m_s xi ~ M/sqrt3 [E] | DISPOSITIONS_LG l.20-22; QG-I MB | **MODEL-BUILDING** (weights xi_i: a swap; b84/b86 not supplied) |
| tachyonic singlet integrated out | +O^2/(2 mu^2) at an unstable point; its condensate gives <chi> O, a mass term | breaks B3 [A] | **CLOSED** |
| fermion loop with a common partner | right sign; weights Y_i^2 (declared); >= ~2000 Weyl fermions; singlet partner excluded by K2 | b1_origin l.292-309 | **MODEL-BUILDING** (as recorded; weighted version: weights = Yukawas, swap) |
| hyperquark condensate | positive single trace, prefers maximal rank | DISPOSITIONS_SS l.11-15 | **CLOSED** |
| sigma-model / large-N constraint | constraint, not a square; declares v | b1_origin l.311-317 | **MODEL-BUILDING, uncontrolled** |
| Casimir norm squared (Tr M_V^2)^2 | weights linear in C2: (0.23, 0.85) PS, (0.36, 1) SO(10); not generated with the + sign by any loop (concave) | classicality NOTE l.121 [R]; s.7 [C] | **CLOSED** (misses w_F) |
| featureless square at M_* run down to Lambda_b | wave-function factors in the weights | TD: CLOSED [R] | **CLOSED** |

## 7. Weight sets and look-elsewhere [C: working/sq_weights_output.txt]

Rule: w_i = (Q_i/Q_A)^k with k in {1, 1/2, -1/2, -1} (U(1) charges: q and q^2), 76 sets. HIT means both inside
the band; NEAR means both within a factor 1.15 of it (GL-SQ's w_F = 0.41 point is NEAR) = needs a re-fit.

| set (k) | w_F | w_S | grade | fixes portals at 1 and the sign? |
|---|---|---|---|---|
| K1 summed PS Casimir (1/2), i.e. p ~ C2 | 0.480 | 0.920 | HIT (disclosed beforehand) | no: needs couplings ~ sqrt(C2); group theory supplies C2^1 (sum_a T_a^2), whose k = 1 set gives (0.231, 0.846), a miss |
| S3 SO(10) Casimir, 10 vs 126 (1/2), p ~ C2 | 0.600 | 1.000 | HIT (disclosed) | no: same objection; w_S = 1 is just "Delta and Sigma in one 126" (Check ST's tie, a swap) |
| F2 Fierz conv. A (1), 10:126 = 1:2 | 0.500 | 1.000 | HIT (suspected beforehand) | no: a normalisation convention for the self-dual 5-form; with canonical kinetic normalisation the weight is exactly 1 [C] |
| F3 Fierz conv. B (1/2) | 0.500 | 1.000 | HIT (duplicate of F2) | no (as F2) |
| F2 (1/2) | 0.707 | 1.000 | NEAR | no |
| all U(1) sets | 0 or 1 or -1 | 0 or 1 or -1 | MISS | (theorem s.1) |
| dimensions, Dynkin, beta coefficients, SU(4)-only, SU(2)-only, SO(10) dim/index | - | - | MISS (w_S in band in 38 of 76 sets; w_F alone in band in none outside the HITs) | - |
| control: inverse Yukawa^2 at K1 (declared) | 0.59 | 4393 | MISS | - |

- Rates: 4 HIT + 1 NEAR out of 76. Backgrounds: log-uniform positive weights on [0.1, 10]^2 give P(HIT) = 0.0062
  (0.019 with NEAR); a shuffle over the pool of the 23 per-multiplet numbers used gives 0.013 (0.038 with NEAR).
  Expected about 1 HIT; observed 4: P(>= 4 | 0.013) = 0.017, P(>= 4 | 0.0062) = 0.001. Correlations remove most of
  this: F3 duplicates F2, so there are 3 distinct hits; and 28 sets force w_S = 1 by grouping Delta with Sigma, for
  which the background for w_F alone is 0.094 [C]. Three w_S = 1 hits in 28 sets (0.11) is chance level. The one
  genuine two-coordinate coincidence is p ~ C2 (PS, and the same idea in SO(10)). By the coincidence scan's
  yardstick (0.37-0.42 chance hits per 1 % target, 0.17-0.58 depending on the list; DISPOSITIONS_SCAN l.32-33)
  and with a band about 37 % wide, it carries almost no weight.
- **Verdict on hits:** none counts (the brief's rule): no structure that produces p ~ C2 also fixes the cross terms
  at sqrt(C2_i C2_j) with a + sign.

## 8. R5, prior, not checked

- **R5:** no candidate lowers the count. Structural options miss the band. In-band options declare their weights
  (q_i, c_i, xi_i, Y_i^2, a/lambda) or swap a number for a condition (Check ST rule). T_hard stays 7; the
  premises grow by >= 1 for every MB route.
- **Prior** (after this scoping) that any non-SUSY mechanism gives a positive rank-one square with structural,
  in-band weights, portals exactly 1 and B3, K2, Z_3 and parity intact: about 2 % (fair). The residue is the
  scalaron route if some completion fixed the xi_i, and an unknown structure giving sqrt(C2).
- **Biggest uncertainty:** the band. It is a one-at-a-time flag band (coordinator correction), so "w_S/w_F = 1 is
  outside" rests on w_F <= 0.65 together with w_S >= 0.84. A joint re-fit at w_F = w_S (e.g. w = 0.9) was never
  tried. The record's points (K1, GL-SQ at w_F = 0.41, the tie at pS = lN) all sit at pF ~ 0.17-0.36, which makes
  w_F = 1 implausible but not excluded by any computation here.
- **Not checked:** the flat-cone consequence of (A - F - S)^2 in the engine; any joint re-fit of the band; the
  scalaron regime (m_s < Lambda_b with xi ~ 1e3) against LG's inflation constraints; loop effects of a
  contour-rotated auxiliary; family-dependent U(1)s beyond the third family (the theorem uses only y_33 and
  s_33 != 0); Mirabelli-Peskin and the scalaron literature were not re-read (L-mem); the Fierz conventions beyond the
  two computed.
