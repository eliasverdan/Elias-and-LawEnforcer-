# rows_c: arenas and readings, topology, criticality and Higgs Parity, scales (Agent S, 14 Nov 2026)
ROWS = []
def R(id, name, src, arena, sup, costs, confl, scale, status, stags, ctags):
    ROWS.append(dict(id=id, name=name, record_source=src, arena_content=arena, supplies=sup, costs=costs,
                     conflicts=confl, scale=scale, status=status, supply_tags=stags, cost_tags=ctags))

# ---------------------------------------------------------------- arenas, readings, premises
R("AR-01", "Strict K2 (state form of the global-form reading)",
  "[R] KL B26 (SPEC l.105-139, l.182-184; NC l.148-161); RC l.432-434 (E7), l.501-502 (E24); GLN l.55, l.76-78; SPEC l.293-294",
  "every state at every mass has (-1)^{2s} c = +1; an elementary field whose discrete Z2 confines is allowed (the declared cone)",
  "carrier FORCED: the (10,1,3) or larger (Martin's criterion, G2); the triplet content that fits the type-II leptogenesis passes FORCED (E24); B2 as the strict reading's MINIMAL ELEMENTARY carrier ((10,1,3) with its parity partner and a bidoublet, no sextet), CONDITIONAL on the elementary-carrier reading + minimality; one step menu-minimal (only the (10,1,3) breaks SU(4) -> SU(3) within Sym^2(16)); odd heterotic levels; no R-odd dark matter",
  "reading (strict-K2); falsifier: any R-odd state (restates a declared input)",
  "kills N = 1 SUSY with PS-neutral supercharges, type II/I, IKKT's emergent metric, CFS's neutral nu_R, Higgs Parity's c = +1 mediators, TAF and fixed-order AS (via the triplet carrier: b_SU(2) = -11/3), any PS-neutral fermion (sterile nu, gravitino, modulino) at any mass; decides alone for 5-6 of 23 frameworks",
  "all scales",
  "premise/reading kept by the author (9 Nov state form; 12 Nov 'keep K2'; 14 Nov BNL brief); relaxing it costed twice and RAISES the count (+2 to +5; HP 0 to +4) [R: RC l.354-359]",
  "carrier-(10,1,3):FORCED; type-II-content:FORCED; B2:COND(elementary minimal reading); one-step:COND(menu-minimal)", "strict-K2; elementary-carrier-reading")

R("AR-02", "Exact left-right parity (reading)",
  "[R] BIG l.4658-4662, l.4666-4667; SPEC l.413-418 (J8); RC l.503-505 (E25); RA-D l.31-33 (B2-b); KL A14.08 (Test LR CONSISTENT)",
  "spacetime parity on the fibre = LR parity; a condition on the declared couplings; parity-complete package (both Majorana blocks)",
  "theta-bar piece: theta_QCD = 0 and Hermitian Dirac Yukawas (theta-bar still O(1) at tree level); a type-II term FORCED (the left-handed partner Delta_L); g_L = g_R above m_R (used in every m_R value); with B1, the parity-odd couplings that induce the left triplet's vev vanish at Lambda_b",
  "reading (exact parity); Delta_L partner content",
  "{D5, mirror} degenerate (domain walls unless selected before or during inflation; GL-JN3/4); kills the DeWitt spurion's ordering half (parity tie); the GL benchmark boundary broke it (PP-BREAK) and the repair costs a declared partner sign",
  "above m_R",
  "declared reading; Test LR CONSISTENT; gaugeable (AR-03)",
  "theta-bar:PIECE(theta_QCD=0); type-II-term:FORCED; gL=gR:FORCED", "exact-parity")

R("AR-03", "Gauged LR parity with the Z3 of fermion number (structure group Z3 x Z2)",
  "[R] RC l.205-207 (E8); KL A3.26; N/parity_gauging_scoping_2026-11-11/REPORT (sec.0, l.229 via RC)",
  "LR parity promoted to a discrete gauge symmetry together with the gauged Z3 of X",
  "exact parity as a gauge symmetry (anomaly-free for any N), replacing a declared exact global parity by a declared gauge choice",
  "one declared item (the structure group H_min)",
  "generic; changes no entry of the ledger table [R: BIG l.2622]",
  "all scales",
  "WORKS-WITH-CHANGES; no input moves",
  "exact-parity:COND(as gauge symmetry)", "Z3-of-X; declared-structure-group")

R("AR-04", "The composite cone as arena (C1 composite, C2 = {x x^T}, C3 = D5's Segre cone; confining Z2)",
  "[R] CK2 l.11-25, l.44-61 (arena table l.47-54); RC l.421-424 (E4); KL A2.05, C13; SPEC l.327-329",
  "rank-one cone with its tip as a hard constraint inside the linear field; equivalently X with a confining Z2 (admissible under strict K2 since 9 Nov)",
  "C2: N1 kinematic at tree level (rank one automatic), so eta (N2) carries all of (i); C3: everything (the constraint itself); C1: the Li sign on C1 (declared; spectral action wrong); the W_B results reach strict K2 only through the cone",
  "arena-cone (declared constraint or confining Z2); on C2 eta is then set by the reading (RO, induced metric), the cone's kinetic metric, or where the boundary is declared",
  "nothing confines S to a cone without declaring it (CIRCULAR); every U(8)-invariant term is blind to eta on C2 (THEOREM); count conserved across five arenas",
  "PS scale",
  "ADMISSIBLE-NOT-REALISED; count conserved [R: CK2 l.37-40]",
  "N1:FORCED(on C2, by the arena); (i):REFORM(on C3)", "arena-cone")

R("AR-05", "Product form: elementary X (4bar,1,2) with a flat or deconfined Z2 (strict K2 relaxed)",
  "[R] CK2 l.26-36, l.54, l.93-96, l.137-148; RC l.112-116 (B1 TAF); KL B42",
  "X = (4bar,1,2) and X_L = (4,2,1) elementary; S = X X^T",
  "N1 automatic at tree level; the bit becomes the sign of one X quartic beta_X (N2-type); under B1 + B3 the X gauge box ~ g4^2(g4^2 - g_R^2) sets it right for start scales below ~4e16 GeV (WINDOW, margin |beta_X(m_R)| <= 2e-4; edge ~3e17 GeV with the threshold estimate); TAF lever reopens (b = 7/3)",
  "breaks-strict-K2; new-field:X(4bar,1,2); new-field:X_L(4,2,1); a Majorana completion near the PS scale with unmixed singlets N_L, N_R; a parity for the type-II sign; a U(1) in reading N; under B3 a further field for the Majorana scale; B1; B3",
  "loses the falsifier, the SUSY exclusion, the forced triplet, the Z2 strings and W1's start-scale independence; its content is S4's generic comparator",
  "Lambda_b < ~4e16 GeV",
  "RAISES-COUNT net +2 to +5; NET-ZERO on (i) alone (refereed)",
  "N1:FORCED(tree, by content); N2:WINDOW(beta_X, start scale < 4e16)", "breaks-strict-K2; new-field:X(4bar,1,2); new-field:X_L(4,2,1); B1; B3; arena-product-form")

R("AR-06", "Decuplet-only carrier (premise B2) as the arena for the orientation",
  "[R] KL B38; ODB l.359-360 ('eta is settled for free only on the decuplet carrier, which is premise B2. There a rank-one block is a product, and the Lambda^2 terms cannot tell decuplet directions apart'); BIG l.3859-3863 (via RC l.418-420); RC l.634-635 (clue 14 CLOSED); BNL-D l.24-29 (S2)",
  "elementary carrier without the sextet (6,1,1) (the spectral linear field carries Phi, Delta_R and the sextet)",
  "N2 FORCED given N1 on this carrier: a rank-one block is a product, and the Lambda^2 terms cannot tell decuplet directions apart, so the orientation does not depend on the reading (a MERGE N1 => N2 on B2); removes the sextet competitor; with the (10,1,3) alone the H loop is T3R-odd with the sign (ii) needs (top vs its SU(2)_R image 15.04 vs 8.14), though it favours R-down lepton rows",
  "B2 (elementary-carrier reading; the spectral D_F's sextet dropped)",
  "count conserved (clue 14); the T3R-odd loop favours lepton rows (8.03) over R-up quark rows (5.73), so (ii) still fails in F; scalar universality and the sandwich lemma need the full Sym^2(C^8)",
  "m_R",
  "CLOSED as a count route; used as premise by GL-01",
  "N2:FORCED(given N1, on B2); (ii):SIGN-HINT(T3R-odd loop, lepton-row biased)", "B2; elementary-carrier-reading")

R("AR-07", "State-condition reformulations: purity P_U, real-Clifford reading of Test S2, first-order condition in the vacuum",
  "[R] KL A4.05, A4.19, A4.14 (S2R l.10-29), A13.01-A13.03, A13.08, B34; GLN l.727-745 (Test S2)",
  "finite spectral triple with a state or algebra condition imposed on the vacuum",
  "N1 + N2 as a REFORMULATION: P_U forces D5 but needs a complex structure J that nothing in the separated reading supplies; S2's real Clifford algebra passes D5 alone (= 'rank one in SU(2)_R', input (i) restated); the first-order condition in the vacuum is the one declared condition; unbroken colour is EQUIVALENT to D5 on the cone and INSUFFICIENT on the linear field (commutant 23); unbroken U(1)_em with the observed charges is EQUIVALENT but CIRCULAR (KL A13.01-A13.02; B34)",
  "J-complex-structure (P_U); real (not complexified) Clifford algebra (S2); declared condition",
  "frozen S2 reading BLIND (every orbit fails, D5 included); P_U holds as a choice of state only through W_B superselection (itself declared); Fock vacuum of the framed observer's J derives only in the identified reading (DEAD)",
  "kinematic",
  "REFORMULATION; R5 net 0",
  "N1:REFORM; N2:REFORM", "J-complex-structure; declared-condition")

R("AR-08", "Framed observer / time direction (Test TT)",
  "[R] KL A14.02, A8.09 (TD:19-27, 140, 171); KL A14.03",
  "a framed observer (time direction + axis) on the bundle",
  "J supplied kinematically (labels only); Test TT selects the PS TYPE only (EXIT N: never biases the L/R bit, cannot choose between D5's shapes)",
  "a frame/observer datum (identified reading for dynamics)",
  "tree potential prefers the reversed axis; frame field / dynamical soldering excluded (zero Lorentz centraliser; charged graviton)",
  "kinematic",
  "kinematic only; EXIT N",
  "J:COND(kinematic labels); PS-type:FORCED", "frame-datum")

# ---------------------------------------------------------------- topology
R("TP-01", "W_B holonomy sector (Tests S, S-nu, S-nu-T; door H22-dagger)",
  "[R] RC l.251-253 (G1); KL A3.04-A3.07, A2.01, A2.03, A3.13-A3.14; SPEC l.327-329; O5N l.17-35 (via KL A3.05)",
  "internal space with pi_1 = Z3 (L(3,1)) and Wilson line W_B = exp(4 pi i Y); computed with elementary bulk X_R, X_L (strict K2 only via the cone)",
  "D5 held metastably (lifts the six shape tachyons: N1 + N2 as a metastable minimum, OVERLAP); P_U SUPERSELECTED (purity through the declared sector); projects the carrier to leptons ((i) charge half) - the colour half needs J and enters by hand",
  "declared-sector-WB (declaring it costs 4-11 items); internal-space L(3,1); arena-cone (for strict K2); moduli of K declared",
  "no principle screened selects it: energetics NO WINDOW (0 of 2016), 1/4-3/4 identity F(W_B) = F(A)/4 + 3F(D)/4 for SU(4) content 1, 4, 4bar, 15, 20s; on the linear (10,1,3) arena CONE-NECESSARY; O5 STABLE-PARAMETRIC only for kappa/g4^2 >> c, else UNDECIDED; a basin of the Yang-Mills energy, not a superselection sector",
  "compactification scale",
  "MODEL-BUILDING",
  "N1:COND(metastable, declared sector); N2:COND(metastable, declared sector); (i)-charge-half:COND", "declared-sector-WB; internal-space; arena-cone")

R("TP-02", "N3 = (S5/Z3 x S3)/Z2 lens quotient (KK repair; CSDR over N3; RR3)",
  "[R] RC l.168-174 (D4, D5); KL A3.07, A10.04",
  "KK / coset reduction over the Z3 quotient of the null-direction space",
  "(i) colour half as topology, CONDITIONAL on a declared twist (the Z3 needs J on R^6, so D5's colour half enters as topology: halves D5, does not remove it); charge by a declared embedding",
  "declared-twist; declared embedding; internal-space N3; control identity (M_D l_K)^2 V_P f = 2/g^2 forces M_D R ~ 1",
  "RR3: N3's natural presentation BLIND untwisted, UNIQUE only with the declared twist; (10,1,1) x R^3 DEGENERATE and BLIND",
  "compactification scale ~ 1/R",
  "MODEL-BUILDING (relocated input)",
  "(i)-colour-half:COND(declared twist)", "declared-twist; internal-space")

R("TP-03", "Free intrinsic orbifold parities S1/(Z2 x Z2') (door H19)",
  "[R] KL A3.03 (BCR:167-168; BP:880)",
  "orbifold with free parities on an extra interval",
  "projections that do the vacuum's job, as inputs",
  "declared parities",
  "canonical parities U = uJuJ^-1 kill every Higgs zero mode (THEOREM)",
  "compactification scale",
  "MODEL-BUILDING",
  "(i):COND(declared parities)", "declared-twist; internal-space")

R("TP-04", "Stueckelberg B-L mass + stringy-instanton nu_R nu_R (bypassing the condensate)",
  "[R] KL A11.14 (BCR:401-402; TOP:332)",
  "string-type completion with a Stueckelberg U(1)_{B-L} and instanton-induced Majorana masses",
  "the Majorana mass without a condensate: (i) as integer data",
  "integer/instanton data (declared); string completion",
  "relocates the datum ('the D5 datum in integer form')",
  "string scale",
  "relocation",
  "(i):REFORM(integer form)", "string-completion; declared-integer")

# ---------------------------------------------------------------- criticality, Higgs Parity
R("MP-01", "Multiple-point principle at Mbar_Pl with parity (Test M)",
  "[R] SR/RESULTS_2026-09-25_mpp_parity_top_mass.md l.216-244 (verdict M-T PASS-SHARP, M_t = 173.528 GeV), l.328 (SM alone: 172.47 / 128.58 GeV); RC l.267-269 (G6); KL A4.15; SPEC l.374-376",
  "PS with the LRT content: bidoublet, X_R, X_L, T_R, T_L (a (4bar,1,2)-type carrier); g_L = g_R; MPP at k_tr = Mbar_Pl (lambda = 0, beta_lambda = 0); type I with m3 = 0.05 eV; n = y_nu^2/y_t^2 fitted to M_h",
  "M_t NUMBER: 173.53 GeV vs 172.57 +- 0.29 (PASS-SHARP: deviation 0.96 against 1.30), largely the SM's own near-criticality (SM alone under MPP: 172.47 with M_h 128.6); m_R = 4.43e13, Lambda = 9.8e14 GeV",
  "MPP-boundary at Mbar_Pl (one condition); n fitted to M_h (fit-to-M_h); new-field:X(4bar,1,2) carrier content",
  "strict K2 (Test M's (4bar,1,2) carrier is excluded as a deconfined elementary field; with the (10,1,3) the case is Test Q-Lambda, INCONSISTENT; untested under the cone reading); robustness cap met exactly (lambda_s < 0 at m_R/3, no fit at 3 m_R); EW vacuum metastable; T4 FAIL at k_tr = M_Pl; MPP on the shape DEAD",
  "Mbar_Pl; m_R",
  "PASS-SHARP but NOT ROBUST; door H23 MODEL-BUILDING; 'one condition, not the vacuum'",
  "M_t:NUMBER(173.53, conditional)", "MPP-boundary; fit-to-M_h; new-field:X(4bar,1,2); breaks-strict-K2; scale:M_Pl")

R("MP-02", "MPP fits in the doublet content: Test M-Sigma and the joint Test M-J (with BAU-L)",
  "[R] SPEC l.366, l.374-376; GLN l.142-146; N/test_mj_2026-10-01/DISPOSITIONS_MJ_RUN2.txt l.8 (JOINT-PASS (conditional) unchanged) and N/test_mj_fold_windows_2026-11-12/DISPOSITIONS_MJ_FW.txt l.8 (PARITY-WINDOW-KEPT stands); window numbers via the memory index",
  "doublet content with an X_L light-Higgs share (Test M's carrier); MPP boundary at k_tr; BAU-L's leptogenesis",
  "M_t/M_h WINDOW: the Higgs's critical scale 10^15.25-10^16.53 GeV (M-Sigma), overlapping Lambda_b; JOINT-PASS (conditional) of the MPP fit with BAU-L; parity-consistent fold windows kappa_H 3, 7.9, 15.8, narrow at fixed target (9, 1.4, 3 % in k_tr)",
  "MPP-boundary; new-field:X(4bar,1,2) (X_L light-Higgs share); kappa_H; narrow fold windows",
  "strict K2 (both windows need Test M's (4bar,1,2) carrier; untested under the cone reading); with the (10,1,3) carrier the Planck-scale version had no M_h fit (Test LD BROKEN)",
  "10^15.25-10^17.2 GeV",
  "JOINT-PASS (conditional), refereed; PARITY-WINDOW-KEPT; a consistency check of a generic LR PS model, no input removed",
  "M_t:WINDOW(conditional); Lambda_crit:WINDOW(10^15.25-10^16.53)", "MPP-boundary; new-field:X(4bar,1,2); breaks-strict-K2")

R("MP-03", "MPP fixing the boundary scale (state principle S1, Test MPP)",
  "[R] KL A1.17 (SPS:22-28); GLN l.745 (unrefereed); B3 scoping table row 7 (MPP would select m^2 = +B v^2, not B3)",
  "MPP at Mbar_Pl imposed on the gauge-loop line to fix Lambda_b",
  "(attempted) Lambda_b from criticality",
  "MPP-boundary",
  "NO-SOLUTION / PLANCK-DEEPER; for the GW potential MPP selects m^2 = +B v^2 (first-order transition), not B3",
  "Mbar_Pl",
  "CLOSED (Test MPP unrefereed)",
  "Lambda_b:FAIL", "MPP-boundary")

R("MP-04", "Higgs Parity (Hall-Harigaya) on the two-step line (HP scoping, Test HPN)",
  "[R] HP l.17-44 (verdict), l.216-262 (count table), l.264-275 (genericity); RC l.199-204 (E7), l.332-336 (near miss 2); SPEC l.303-312",
  "PS with Higgs doublets in X_L, X_R (not in a bidoublet), SU(4) broken by a (15,1,1), c-even fermion mass mediators, two steps",
  "(ii) and (iv) lose their object (no bidoublet Higgs): -1, -1; theta-bar zero at tree level and one loop (two loops contested); M_t NUMBER 172.55-172.79 GeV predicted against 172.57 +- 0.29 (HPN-AGREE, no fitted parameter; generic); m_R at the lambda_SM = 0 scale (three-coupling value 1.39e10 GeV); (i) charge half automatic (a doublet has one orbit)",
  "breaks-strict-K2 (K2f: every mass mediator has c = +1); new-field:X(4bar,1,2); new-field:X_L(4,2,1); new-field:(15,1,1) breaker and potential; new-field:c-even-mediators (three families, >= 2 types); three-coupling-unification premise; breaks-one-step; gauged Z2 on X; gauged parity",
  "strict K2 (the author kept K2 on 12 Nov); loses the falsifier, the forced triplet, every m_R-dependent pass, the gauge-loop line, T0; the colour half moves to the SU(4) breaker; leptogenesis not at the relation's scale",
  "v_R ~ 1e10 GeV; M_C",
  "HP-CLOSED; had K2f been relaxed HP-RAISES-COUNT net 0 to +4, generic (unrefereed)",
  "(ii):OBJECT-REMOVED; (iv):OBJECT-REMOVED; theta-bar:COND(tree+1 loop); M_t:NUMBER(172.55-172.79, generic); (i)-charge-half:FORCED", "breaks-strict-K2; new-field:X(4bar,1,2); new-field:X_L(4,2,1); new-field:(15,1,1); new-field:c-even-mediators; three-coupling-unification; breaks-one-step")

# ---------------------------------------------------------------- scales
R("SC-01", "One-step breaking with the measured couplings (the m_R value)",
  "[R] SPEC l.284-296 (OA 28 Oct note); BIG l.4658-4660, l.4734-4735; RC l.497-500 (E23); N/proton_decay_audit_2026-10-29/NOTE.md (m_R = 4.518e13 from Buttazzo inputs, via memory; 4.40e13 with PDG inputs)",
  "strict-K2 minimal G_3221 content (bidoublet + Delta_L + Delta_R); g_L = g_R; SM data; two loops",
  "m_R NUMBER (a fit): 4.5e13 GeV at M_C = m_R, sliding to 1.7e6 GeV at M_C = 5e17 GeV along the data line; the one-step point is menu-minimal",
  "one-step (premise, listed open); exact-parity (g_L = g_R); strict-K2 content",
  "'a fit, generic to such models broken in one step, and not directly testable' [R: BIG l.4734-4735]; (v-a) remains a tuning against g Mbar_Pl",
  "m_R ~ 4.5e13 GeV",
  "fit; (v) unchanged",
  "m_R-value:NUMBER(fit, given one step)", "one-step; exact-parity; strict-K2")

R("SC-02", "Three-coupling unification value of m_R (contents with 3b_L - 2b_3 - b_(B-L) = 0)",
  "[R] SPEC l.303-312; RC l.497-500 (E23), l.639-640 (clue 16); HP l.240-242 (via RC)",
  "any content with the invariant 3b_L - 2b_3 - b_(B-L) = 0 (the strict-K2 content has it) and the three couplings meeting at M_C",
  "m_R NUMBER: 1.39e10 GeV at one loop (3.2-3.5e10 at two loops) whatever M_C is; within errors where lambda_SM vanishes (3.2e10 at two loops) - the coincidence Higgs Parity predicts",
  "three-coupling-unification premise (in place of one step)",
  "off the record's m_R-dependent passes (4.5e13); in the strict-K2 content nothing makes lambda_SM(m_R) vanish",
  "1.4e10-3.5e10 GeV",
  "not an input of the table; counted 0 to +1 by HP; CLOSED for the count",
  "m_R-value:NUMBER(1.39e10, given three-coupling unification)", "three-coupling-unification; breaks-one-step")

R("SC-03", "PS gauge-coupling meeting scale as the spectral cutoff (W2; B1-scoping coincidence)",
  "[R] GLN l.152, l.775-778; B1S sec.4.2 (via GLN)",
  "PS running with the (15,2,2); spectral relation g4 = gL = gR at Lambda",
  "Lambda NUMBER: 1.08e15 GeV (one loop), 1.00e15 GeV (two loops); NEAR the GL window (factor 1.41 below) at one loop, MISSES (1.515) at two",
  "spectral-reading (the relation at the cutoff); (15,2,2) in the running",
  "'even a match would tie only Lambda_b to the spectral cutoff, not supply B1'",
  "1.0-1.08e15 GeV",
  "NEAR / MISSES (rule fixed before the computation)",
  "Lambda:NUMBER(1.0-1.08e15); Lambda_b:COND(coincidence, misses)", "spectral-reading")

R("SC-04", "Gravitational positivity bounds: the upper scale (by-product of the positivity scoping)",
  "[R] RC l.264-266 (G5); KL A9.07, B37; N/positivity_bounds_scoping_2026-11-11/NOTE.md l.16, l.44, l.52 (unrefereed)",
  "weakly coupled Reggeised gravity; SM content (not evaluated for the PS content)",
  "upper-scale WINDOW: ~1e16 GeV as the scale by which the SM needs new physics (1e13 without QCD; contested); the GL window's Lambda_b and the proton-decay M_* lie below it; as a vacuum selector: CLOSED (filter)",
  "assumption: weakly coupled Reggeised gravity",
  "acts on the theory, not its vacua; bounds derivative couplings, not a quartic separating orbits",
  "~1e16 GeV",
  "CLOSED (filter); by-product unevaluated for PS",
  "upper-scale:WINDOW(~1e16)", "gravity-UV-assumption")

R("SC-05", "Proton-decay bound on an SO(10)-type unification scale (proton-decay audit)",
  "[R] N/proton_decay_audit_2026-10-29/NOTE.md l.46-58; SPEC l.402-410 (J7)",
  "SO(10)-type completions (soldered SO(10), (11,3) cousin) with g4 = gL = gR at M_U; Super-K bound",
  "WINDOW: M_U >= M_* = 5.1-6.0e15 GeV (2022 W0) or 5.5-6.5e15 (2017), after the Fierz factor 2; the record's healthy completions survive only with light (15,1,1) and (20',1,1) at tau(p -> e+ pi0) ~ 5e34 yr (MARGINAL)",
  "g4 = gL = gR at M_U; SO(10)-type X bosons",
  "with the full non-linear sign(Phi) operator set the rate is MODEL-BUILDING (no tau_p prediction); any Lambda_b-sector with SO(10)-type vectors below M_* would be excluded [I]",
  "M_* 5.1-6.5e15 GeV",
  "exclusion stands for the constructions tested; route CLOSED",
  "M_U-lower-bound:WINDOW(5.1-6.5e15)", "SO(10)-type-vectors")

R("SC-06", "Reading N: declared Majorana masses with exact baryon number (Test DIP's qualifying prediction)",
  "[R] SPEC l.402-410 (J7); BIG l.4732-4735",
  "reading N of the construction (declared masses, no SO(10)-type vectors)",
  "proton NUMBER-type prediction: no proton decay in any channel (exact B) - shared with the spectral PS model; Hyper-K decides between reading N and the SO(10)-type completions",
  "reading N",
  "'rests on a threshold fixed after its margin was seen' [R: BIG l.4734]",
  "all scales",
  "DIP: PREDICTIVE-NULL [N] / ACCOMMODATING [G]; not bundle-specific",
  "proton:NUMBER(stable, shared)", "reading-N")
