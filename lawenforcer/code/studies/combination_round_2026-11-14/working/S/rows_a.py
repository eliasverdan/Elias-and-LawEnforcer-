# rows_a: the spectral action / finite spectral triple, and the gauge-loop line (Agent S, 14 Nov 2026)
ROWS = []
def R(id, name, src, arena, sup, costs, confl, scale, status, stags, ctags):
    ROWS.append(dict(id=id, name=name, record_source=src, arena_content=arena, supplies=sup, costs=costs,
                     conflicts=confl, scale=scale, status=status, supply_tags=stags, cost_tags=ctags))

# ---------------------------------------------------------------- spectral action / finite triple
R("SA-01", "Spectral action, Yukawa structure: (vi) implies (iii)",
  "[R] BIG l.4604-4608 and Table led:tab:inputs row (iii) l.4625-4627; RC l.405-412 (edge E1, 'the one merge that holds', DIP S1(i) residuals 0.76-0.92)",
  "linear arena F; generic initial D_F with first-order inner fluctuations; three families with linearly independent Y_u+Y_d, Y_u-Y_d",
  "(iii) FORCED given (vi) at three families on the linear field: the Yukawa structure breaks the Peccei-Quinn phase at order one (numerical check); scope on the composite cone not stated",
  "(vi-Y) independent up and down Yukawa matrices (already declared; nothing new); arena-linear-F",
  "covers the Yukawa sector only: on the gauge-loop line the light doublet needs PQ-breaking QUARTICS at Lambda_b, declared there and not derived from (vi) [R: BIG l.4643-4646; RC l.409-412]; excludes a DFSZ axion on the bidoublet phase [R: RC l.494-496]",
  "all scales (Dirac block at m_R)",
  "in the ledger: '(vi) implies (iii) on the linear field' [R: BIG l.4626-4627]; the one merge that holds [R: RC l.405, l.538-541]",
  "(iii):FORCED", "(vi-Y); arena-linear-F")

R("SA-02", "Spectral action numbers: Yukawa-gauge relations and the top-mass sum rule",
  "[R] BIG l.4736-4738 ('the spectral Yukawa-gauge relations are excluded by the top-quark mass'); SPEC l.364 (sum rule 3y_t^2 + y_nu^2 = 4g^2 excluded three times); GLN l.775-778 (g4 = gL = gR meeting scale)",
  "spectral action at the cutoff Lambda in the induced (spectral) reading; content of the spectral PS model",
  "NUMBER: M_t from the sum rule 3y_t^2 + y_nu^2 = 4g^2 at Lambda - EXCLUDED by the measured top mass (three times); gauge relation g4 = gL = gR at Lambda (FORCED in the spectral reading), which puts Lambda at about 1.0-1.08e15 GeV with the (15,2,2) in the running",
  "spectral-reading (relations hold only if the gauge kinetic terms are induced; the ledger's reading (vii) declares them); scale:Lambda",
  "data (M_t); f0 lock ties the induced gauge kinetic terms to the spread-preferring quartic [R: KL B07]",
  "Lambda ~ 1e15 GeV",
  "EXCLUDED (data) [R: BIG l.4736-4738; SPEC l.364]",
  "M_t:NUMBER(excluded); gauge-relation-at-Lambda:FORCED(spectral reading)", "spectral-reading; scale:Lambda")

R("SA-03", "Spectral action lock (Schur convexity, thm:lock, Majorana-kinetic and partner locks, f0 lock)",
  "[R] KL B01, B03, B04, B05, B07 (BIG l.3534-3637, l.3642-3664, l.3666-3726); BIG l.4572-4581 (sign of (ii)); RC l.301-304 (LK = deepest common failure)",
  "additive trace functionals of the finite Dirac operator, admissible cutoffs, one family, phi = 0, flat space, quadratic order in the gauge background",
  "N1 WRONG SIGN, FORCED for admissible cutoffs: the spread is preferred; a rank-one preference forces a gauge ghost (pi_f < 0 below 2 m_R); partner lock: 56 partners tachyonic at a stationary rank-one point unless an extra H-dependent term is declared (H2 essential); (ii) WRONG SIGN, FORCED for one family: c_up - c_down = (Lambda^2/pi^2) int_0^{w^2/Lambda^2} f >= 0 (up-type doublet heavier by order m_R^2); f0 lock: eta/alpha = -4 for gauge-invariant sector weights",
  "none new (the construction's own functional); spectral-reading",
  "any supplier of N1 must beat it: the fermion functional's size b = 1/(8 g^2) is the yardstick (T2) [R: RC l.329-331]; escapes: non-additive or non-spectral functionals (then Fact 1 / Theorem T), per-sector cutoffs (only the SU(2)_R form factor forced negative), one declared -l tr(HH^dag)^2 (H13), three families in the weak sense (open, RA-D l.55-56)",
  "Lambda; m_R",
  "THEOREM (anti-supply)",
  "N1:WRONG(FORCED); (ii):WRONG(FORCED, one family)", "spectral-reading")

R("SA-04", "f2 Lambda^2 fixed by Newton's constant: the common natural scalar scale",
  "[R] RA-D l.17-28 (C-M1; B1-a,b,c); BIG l.4633-4636; SPEC l.370-376",
  "spectral action with G_N taken from f2 Lambda^2 = pi^2 Mbar_Pl^2/8; reading N declares the scalar masses",
  "NUMBER: every scalar's natural mass is g Mbar_Pl = 1.3e18 GeV whatever Lambda is; m_R and v are tunings of 1.2e-9 and 3.6e-32 in mass^2 against it; no spectral term cancels it at the construction's scales",
  "G_N (data); spectral-reading",
  "a CCM-type cancellation needs M_N ~ 1e18 GeV; 'one node tuned twice' survives only as a naturalness statement",
  "g Mbar_Pl = 1.3e18 GeV",
  "(v) stays two tunings; 'nothing merges through it' [R: RA-D l.17-19]",
  "natural-scalar-scale:NUMBER(1.3e18 GeV)", "spectral-reading; scale:M_Pl")

R("SA-05", "Kinematic removals (finite Krein form, J_-, module and grading, carrier nondegeneracy, KO-6)",
  "[R] BIG l.4693-4714 (led:sub:removed); RC l.382-385",
  "almost-commutative framework with condition (P), premise K1, the quark masses of (vi), the right-handed Majorana mass that (i) carries",
  "FORCED structural choices (not ledger inputs): finite Krein form from real mass shells; J_- from the Majorana mass; module and grading from massive quarks; carrier nondegeneracy from K1 + one colour group; KO-dimension six from condition (P) via lambda < -1/4",
  "uses (vi) and (i), already counted; premise D1; K1; condition (P)",
  "none in the ledger: 'shorten the list of open structural choices, not that of Table led:tab:inputs' [R: BIG l.4709-4711]",
  "kinematic (no scale)",
  "THEOREM-level removals, ledger count unchanged",
  "Krein-form:FORCED; J_-:FORCED; module:FORCED; KO-6:FORCED", "(vi-Y); (i); K1; condition-P")

R("SA-06", "(ii) at three families with PQ broken by the Yukawas (tree level; requirements audit II-3F, referee M1)",
  "[R] RA-D l.66-82 (M1: per-arena results in F); BIG l.4583-4602; BNL l.33-60 and BNL-D l.8-12 (one loop)",
  "declared content F: one bidoublet + one (15,2,2) with independent family matrices; nu_R vacuum; tree level",
  "(ii) SIGN only, CONDITIONAL on the neutrino texture: with Y_nu = r Y_u (r < 1) or Y_nu = 0 a unique top-coupled box-null doublet is lowest (the SM direction at Y_nu = 0), bottom doublet 4.6-4.8e-9 s_max above, surviving (iv) lifts up to 3e-8 to 1e-7 s_max; with T0 the down-type doublet is lowest (1.4e-3 s_max); generic Y_nu: bottom lowest by 2.6-5.6e-5",
  "declared-texture-Ynu (Y_nu = 0 or r Y_u, r < 1); (iv) lift kept below ~1e-7 s_max (against BIG's 'at least 1e-6 s_max makes a b-tau doublet lightest')",
  "one loop: BNL-WRONG - the top doublet is sandwiched (f15 = 1, 1/4, 0) and never lightest, 18/18 cases, seven schemes [R: BNL l.33-60]; (iv) restores the wrong sign; splits far below one-loop size (frozen label DEGENERATE)",
  "m_R (box scale s_max)",
  "II-DEGENERATE (tree, refereed); clue 1 CLOSED for F at one loop (BNL-D l.8-12)",
  "(ii):SIGN(tree, texture-conditional, dead at one loop)", "declared-texture-Ynu; arena-linear-F")

R("SA-07", "Arena V (inner-fluctuation span) for (ii)",
  "[R] BNL l.75-81, l.196-204; BNL-D l.22-23; RA-D l.70-74; KL B18",
  "arena V: the inner-fluctuation span, a second colour-singlet bidoublet sharing its family matrices with the (15,2,2); exact SU(2)_R degeneracy at tree level",
  "(ii) CONDITIONAL on arena V at one loop: the box lifts every direction except the quark-only bidoublet, so the top doublet is lowest; but y_tautau = 0",
  "arena-V (second bidoublet with the (15,2,2)'s family matrices)",
  "fails the SM test (c): no charged-lepton masses; V is the control arena, not the decisive one [R: BNL l.204]",
  "m_R",
  "control arena; fails data",
  "(ii):COND(arena V, fails y_tau)", "arena-V")

# ---------------------------------------------------------------- gauge-loop line
R("GL-01", "Gauge loops from a shape-neutral start (Workstream 1, Gildener-Weinberg reading)",
  "[R] RC l.229-239 (F5); GLN l.24-84 (needs table l.52-64); BIG l.4617-4620, l.4678-4686; W1 = N/gauge_loop_so77_2026-11-05/REPORT.md sec.4 (via GLN)",
  "linear arena with the strict reading's minimal elementary carrier: content B2 = (10,1,3)+(10,3,1)+(1,2,2), no sextet; 128 real scalars; one loop; classically scale invariant",
  "N1 + N2 CONDITIONAL on B1, B2, B3 (D5 the first flat direction at every grid point, either reading, no ghost, no declared sign: 'No other dynamics in the record does this'); (v-a) relocated: M_WR ~ Lambda_b/(160-200) (B2), so m_R follows from Lambda_b, reached only at lambda_N's one-loop Landau pole",
  "B1 shape-neutral start (a region; nearest face 0.3 % from B1, B1T); B2; B3 (about 1e-4 of natural size; the m_R/Lambda tuning reappears here, B3 scoping S6); lambda_N (0.6-1, within an e-fold of the pole); Lambda_b declared (0.4-1.5e16 GeV for B2); fermion-number symmetry (38 X-charged quartics zero; since 11 Nov the gauged Z3 of X); PQ-charged zeros declared; Majorana couplings >= 0.4",
  "scale and control (vacuum at m_R only at the Landau pole; s-wave 0.44-0.51; two-loop gauge running with a factor-two scale rise moves every in-band point out, W1 S1); light doublet (the B1 norm portal makes it heavy; tuning it light destabilises D5: DOUBLET-DEEPER, GL-O); (ii) wrong at first order (GL-S THEOREM); (iv) wrong at leading log; J6 thermal fails (GL-NR); generic to any LR-symmetric PS with this content (W1 R11)",
  "Lambda_b 0.4-1.5e16 GeV (B2) -> M_WR ~ m_R",
  "MODEL-BUILDING (H13); refereed; R5 not met [R: RC l.236; BIG l.4678-4686]",
  "N1:COND; N2:COND; (v-a):COND(relocated to Lambda_b)", "B1; B2; B3; lambda_N; Lambda_b; Z3-of-X; PQ-charged-zeros")

R("GL-02", "Gauge loops with the (15,2,2) inside the norm (GL-S, GL-W): the window",
  "[R] GLN l.320-345 (GL-S), l.379-406 (GL-W table and 6.1), l.423-447; RC l.233-235",
  "B2 + Sigma = (15,2,2) (the gauge-loop content (10,1,3)+(10,3,1)+(1,2,2)+(15,2,2)); strong limit lambda_N -> infinity; one loop",
  "N1 + N2 CONDITIONAL (D5 flat first at 90/90 GL-S pairs and 60/60 GL-W window points); WINDOW: Lambda_b = 1.52-2.52e15 GeV with Lambda_b/M_WR = 29-34, M_WR = 1.11-1.14 m_R at the lower edge; inflation compatible (GW well survives the Hubble mass, r = 5e-6 to 4e-5)",
  "as GL-01 (B1 with Sigma in the norm; B3; Lambda_b) plus the strong boundary (lambda_N as a limit)",
  "(ii) unchanged (the Majorana-Dirac box is the only up/down-asymmetric term, THEOREM); (iv) wrong at every frozen fit ((3bar,2)_{-1/6} leptoquark below the light doublet), right only at F(0.8), which is not a self-consistent light Higgs; light doublet 2-7 times deeper than D5 except F(0.8) (pure phi_d: m_t = 0); higher orders ~25 % in M_WR",
  "Lambda_b 1.52-2.52e15 GeV",
  "SURVIVES only through F(0.8), which is not a self-consistent light Higgs; R5 not met [R: GLN l.381, l.400-404]",
  "N1:COND; N2:COND; Lambda_b:WINDOW(1.52-2.52e15); r:WINDOW(5e-6..4e-5)", "B1; B2; B3; lambda_N; Lambda_b")

R("GL-03", "Strong (compositeness) boundary for the gauge loops: GL-C, GL-Z, Check LN",
  "[R] GLN l.307-319 (GL-C), l.473-491 (GL-Z), l.357-358, l.1218 (Check LN, UF DISPOSITIONS)",
  "content B2 (GL-C) and B2 + Sigma; the decuplet itself as a composite (GL-Z); large-n O(248) flow (Check LN)",
  "lambda_N removed as a parameter (ASYMPTOTE: M_WR converges as lambda_N -> infinity), CONDITIONAL on an unnamed strongly coupled boundary; Lambda_b becomes the one-loop pole; the ratio Lambda_b/M_WR = 163-201 (B2) or 29-34 (with Sigma) is fixed by the content",
  "new-field: a shape-blind strong sector at Lambda_b with a scalar-only pole and perturbative Yukawas (unnamed); Lambda_b",
  "BR-UNCONTROLLED (two- and four-loop O(128) flows have UV fixed points; pole vs compositeness scale uncertain by ~1.4-1.5); GL-Z: a composite decuplet brings back the fermion lock (f(m_R) = 1.9-2.9 > 0.95; D5 flat first nowhere); Check LN REACH-UNCERTAIN (the 1/n piece unbounded at the window's limit)",
  "Lambda_b (one-loop pole)",
  "GL-C: lambda_N removed, count unchanged; GL-Z NO-COINCIDENCE (closed at one loop); Check LN REACH-UNCERTAIN",
  "lambda_N:COND(limit); Lambda_b/M_WR:NUMBER(content-fixed)", "new-field:hidden-strong-sector; Lambda_b")

R("GL-04", "Light Higgs with the PQ mixing computed (Test GL-HE; requirement list of GL-HR)",
  "[R] GLN l.549-574 (GL-HR), l.576-602 (GL-HE, with the 11 Nov cautions)",
  "B2 + Sigma at the X1 band setting (Lambda_b = 1.5e15 GeV, lambda_N = 1); 191 X-neutral quartics at one loop; PQ-charged boundary couplings",
  "m_H WINDOW, accommodated: 126.2 GeV (125.10 with dK1), 109-138 GeV over nearby points; (iv) SIGN right (+0.033) CONDITIONAL on the L1 boundary; (iii) computed from PQ-charged boundary couplings (|E(m_R)| = 0.0283); ORDER D5, M_WR 1.12 m_R, long-lived vacuum",
  "portal-numbers (5 L1 boundary numbers: separate Phi and Sigma norms, A-Sigma and A-Phi portals, tuned to 1.5-2.3 %); PQ-charged-quartics (b84 tuned, window ~20 %; 4 under the frozen count, 2 effective)",
  "PP-BREAK: the PQ couplings are set for Delta_R only and break LR parity (6.2e-5); with parity partners 115.89 / 135.34 GeV; tuned tree potential has the DOUBLET-DEEPER point below D5; no bounce; two-loop terms ~2-3 GeV",
  "Lambda_b 1.5e15 GeV; m_R",
  "SURVIVES-TUNED; count rises (R5) [R: GLN l.580-587]",
  "m_H:ACCOM(126.2); (iv):SIGN(COND); (iii):COND(PQ quartics)", "B1; B2; B3; Lambda_b; portal-numbers; PQ-charged-quartics; breaks-exact-parity")

R("GL-05", "Fix 1: no classical scale invariance (Test GL-T, mass-term reading P1)",
  "[R] GLN l.614-647; l.684-694",
  "B1 at lambda_N = 1e4, B2 + Sigma, Lambda_b below the GW window (2.6-3.75e14 GeV); one common shape-neutral mass + declared doublet tuning",
  "m_H WINDOW 122.3-127.4 GeV at Lambda_b = 5.7-8.3 m_R with |E| <= 0.007; (iv) RIGHT at the window; B3 removed (replaced by the P1 mass term)",
  "B1; common shape-neutral mass term (declared); (v-b) doublet tuning; Lambda_b",
  "UNCONTROLLED: a0 = 0.81-0.97 (tree unitarity); the window exists only through a one-loop cubic correction 4-6 window widths in size; ORDER marginal (pure-Phi direction within 0.2-0.5 % of D5); scale a factor 9-24 below the boost sector's strong range",
  "Lambda_b 2.6-3.75e14 GeV",
  "UNCONTROLLED; R5 not met",
  "m_H:WINDOW(uncontrolled); (iv):SIGN(COND); B3:replaced", "B1; B2; Lambda_b; declared-coupling")

R("GL-06", "Fix 2: (iii) computed at the strong limit (Test GL-EB)",
  "[R] GLN l.649-682",
  "B1 at lambda_N = 1e4, GW reading, four PQ-charged boundary couplings, 191 couplings at one loop",
  "m_H: with the corrected matching (dK1) one record at the window's lower edge, 122.6-123.1 GeV at |E(m_R)| ~ 0.039; (iv) RIGHT (+0.003 with the holomorphic block)",
  "B1; B3; PQ-charged-quartics (four, b84 and b85 < 1e-3 of the largest, both required)",
  "dK1 lowers M_h by 4-19 GeV; computed without parity partners (the one record at risk); the strong limit rescales every PQ-charged direction alike (selects none)",
  "Lambda_b; m_R",
  "SURVIVES-TUNED (accommodation); R5 not met",
  "m_H:ACCOM(lower edge); (iv):SIGN(COND)", "B1; B2; B3; Lambda_b; PQ-charged-quartics")

R("GL-07", "Perfect-square boundary (Test GL-SQ)",
  "[R] GLN l.1205-1211",
  "GL content with a perfect-square scalar boundary (three portals tied)",
  "three portals become one premise (lS = q pF = 0.90); m_H WINDOW 118-132 GeV (accommodates through b86)",
  "perfect-square premise; PQ-charged-quartics (b86 free: dM_h/dln b86 = 19.5 GeV)",
  "a tree-level heavy singlet gives the square with the WRONG sign (a positive square needs a D-term-like auxiliary field or strong coupling); one-loop running does not preserve the square",
  "Lambda_b",
  "OUTPUT-WIDE-ACCOMMODATES; control INDETERMINATE",
  "portal-numbers:MERGED(3->1); m_H:ACCOM", "B1; B2; B3; Lambda_b; PQ-charged-quartics")

R("GL-08", "Joint benchmark on the gauge-loop line (Tests GL-JN, GL-JN2, Check PP, GL-JN3, GL-JN4)",
  "[R] GLN l.958-1013 (GL-JN), l.1015-1072 (GL-JN2), l.1074-1138 (Check PP, GL-JN3), l.1140-1203 (GL-JN4); their working/DISPOSITIONS_GLJN*.txt (as cited there)",
  "B2 + Sigma + bidoublet on point A's boundary family; exact parity with partners (JN3, JN4); declared non-thermal leptogenesis (GL-NT); T0-based neutrino fits",
  "one benchmark with all six: D5 first and a strict local minimum of the scale-invariant quartic; m_H 124.75 GeV (JN4; accommodated through the upstream fit of b84/b86 - 'by construction'); (iv) SIGN +0.033; admitted neutrino fit and BAU through non-thermal N2 (BR 2.18e-2, T_RH 5.6e8 GeV); M_WR = 1.144 m_R; side result: the couplings inducing the left-triplet vev vanish at Lambda_b and the Yukawa box generates them at 0.63 of the needed coefficient",
  "portal-numbers; PQ-charged-quartics (amplitude re-tuned; b84/b86 ratio from the upstream target); partner-sign (tied vs opposite: declared); real couplings; rule setting; choice of admitted fit; nonthermal-history; declared-texture-T0",
  "{D5, mirror} degenerate under exact parity: domain walls unless one is selected before or during inflation; DOUBLET-DEEPER point 2.3 times deeper (no bounce computed; Fubini estimate 2787 vs 511); two-loop B not done; GL-NT's limits carried",
  "Lambda_b ~ 1.5-2.5e15 GeV; m_R; T_RH 5.6e8 GeV",
  "GLJN4-JOINT (re-tuned 1); nothing predicted; R5 not met [R: GLN l.1151, l.1196-1199]",
  "m_H:ACCOM(124.75); (iv):SIGN(COND); BAU:COND(nonthermal); M_WR:NUMBER(1.144 m_R, conditional)", "B1; B2; B3; Lambda_b; portal-numbers; PQ-charged-quartics; partner-sign; nonthermal-history; declared-texture-T0; exact-parity")

R("GL-09", "B1 fixes the type-II boundary (Test GL-NR, thermal leptogenesis at the window)",
  "[R] GLN l.782-831 (esp. l.795-800: THEOREM given B1); GLN l.986-988 (re-checked at point A)",
  "gauge-loop window with type I + type II seesaw, T0 texture, thermal histories H1/H2",
  "type-II boundary FORCED given B1 (THEOREM): the parity-odd couplings that induce the triplet vev are charged under a separate rephasing and vanish at Lambda_b, so the type-II coefficient's boundary sits at Lambda_b ~ 30 M_WR; the window's own spectrum puts every heavy scalar except the scalon at >= 0.635 M_WR",
  "B1; declared-texture-T0; thermal history",
  "read with the window's own scales the thermal fits EXCLUDE the window (margins 0.35-0.60; readmission needs the boundary 12-22 times higher)",
  "Lambda_b ~ 30 M_WR",
  "ADMITTED-BEST-FIT under the frozen absolute band; EXCLUDED with the window's own scales (thermal)",
  "type-II-boundary:FORCED(given B1)", "B1; B2; declared-texture-T0")

R("GL-10", "Declared non-thermal leptogenesis history (Test GL-NT; reheating-field scoping)",
  "[R] GLN l.833-884 (incl. RHF DISPOSITIONS_RHF via l.875-884)",
  "gauge-loop window, type-I fits under X1 + X2; an inflaton outside B1's norm and B3's sector decaying to N2 pairs",
  "(vi-nu)/BAU: READMITTED-BEST-FIT - tuned type-I fits inside the window (M_3 = 2.4-15e12 GeV) with BR ~ 1.4-2.3e-3 into N2, T_RH 3-9e9 GeV",
  "nonthermal-history (four declared parameters where H2 had one); new-field:singlet-inflaton (outside gauge singlet: mass between 2M_2 and 2M_3, one dimension-five coupling) + declared flavour alignment + every renormalisable portal declared zero (scalon mixing < 7e-7 to 4e-8) + declared domination; tuned type-I (N2 and N3 cancel to ~0.05 eV)",
  "D5 surviving inflation not computed; no model scalar can be the field (the scalon decays too fast by >= 1.1e3); the R^2 scalaron gives BR <= 4e-3 against >= 0.25 needed and breaks GL-W's inflation bound",
  "T_RH 3-9e9 GeV; m_phi ~ 1e11 GeV",
  "READMITTED-BEST-FIT; count-neutral (removes an exclusion, not an input)",
  "BAU:COND(nonthermal); (vi-nu):ACCOM", "nonthermal-history; new-field:singlet-inflaton; B1; B2; B3; declared-texture-T0")

R("GL-11", "One boundary for Higgs criticality and the shape-neutral start (GL-O) - a combination already tried",
  "[R] GLN l.142-148 (proposal), l.282 (FRAGILE/FAIL), l.328-332",
  "W1's content (B2) with the multiple-point / criticality condition imposed at the same Lambda_b as B1",
  "(attempted) one scale carrying m_R and M_t or M_h; outside B1, M_h becomes an input (128-191 GeV, set by the bidoublet's own quartic)",
  "B1; B3; Lambda_b; MPP-boundary",
  "tuning the light up-type doublet with a declared mass destabilises W1's GW vacuum (DOUBLET-DEEPER), through B1's norm portal",
  "Lambda_b",
  "FRAGILE as frozen; FAIL within the model",
  "M_t:FAIL; m_H:FAIL", "B1; B2; B3; Lambda_b; MPP-boundary")

R("GL-12", "Inflation energy scale as the boundary scale (GL-I) - a coincidence",
  "[R] GLN l.128-140, l.281, l.333-334, l.406, l.427-428",
  "W1/GL content with an inflaton sector setting V^{1/4} = Lambda_b; curvature coupling xi",
  "Lambda_b = V^{1/4} would predict r ~ 2e-4 to 0.036 for the B2 window (testable by LiteBIRD/CMB-S4); with Sigma the window moves to 1.5-2.5e15 GeV and r ~ 1e-5 (unobservable)",
  "new-field: one sector setting both scales (not named); xi",
  "B2: CONFLICT at xi = 1/6 (the GW well survives the Hubble mass only for Lambda_b <~ 0.4-0.6e16 GeV, r <~ 1e-3); axion DM with f_a ~ v_R needs r <~ 1e-12; the R^2 route is NEEDS-D5-EXTENSION and in tension with ACT",
  "Lambda_b ~ V^{1/4}",
  "coincidence, not a mechanism; CONFLICT (B2), gone with Sigma but r unobservable",
  "Lambda_b:COND(coincidence); r:NUMBER-if-tied", "new-field:singlet-inflaton; Lambda_b")

R("GL-13", "Gauge loops on the two-step line (Tests TS-N1, TS-N2)",
  "[R] N/gl_two_step_scoping_2026-11-12/NOTE.md l.18-32 (verdict table); DISPOSITIONS_TS l.5-9 (via RC l.237-238); GLN l.1214",
  "Phi + Delta_L + Delta_R (20 real scalars) below a separate SU(4) breaking at M_C; declared premise B1' (norm-only quartic) and B3",
  "(i) charge half FORCED-like in this content: the neutral, charge-conserving triplet vacuum is the first flat direction at 864/864 points and the deepest one-loop minimum for lam_N >= 0.03; scale CONTROL restored: M_WR = m_R at weak coupling (456/720 controlled points with Lambda_b <= M_C), losing W1's Landau-pole failure",
  "B1' (norm-only start); B3; breaks-one-step (SU(4) breaker separate: the colour half moves there); Lambda_b and M_C",
  "no light Higgs doublet (0.06-1.2 M_WR, the norm portal); (ii) wrong or tied; every repair declared; uses nothing beyond PS, parity, g_L = g_R and the content",
  "Lambda_b ~ 3 to 4e6 M_WR; M_C",
  "TS-RAISES-COUNT, net >= +3 (author kept the 'as in W1' reading, 13 Nov)",
  "(i)-charge-half:COND(B1'); (v-a):COND(controlled)", "B1; B3; breaks-one-step; Lambda_b")

R("GL-14", "Gauged Z3 of fermion number X = 3B + L (protects the benchmark's zeros; family-number bound)",
  "[R] GLN l.57 (adopted by the author 11 Nov); RC l.472-477 (E16: FN NOTE l.17-25, l.165-198; DISPOSITIONS_FN l.8-11)",
  "gauge-loop content with three families; the 229 allowed quartics, 38 of them X-charged",
  "forbids the 38 X-charged quartics (which act against D5 above |eps| ~ 0.05 lambda_N, XV-AGAINST-D5) and every operator with X not a multiple of 12; proton exactly stable (baryon triality, no walls); (vi-N): N >= 3 is the least N at which the zeros can be protected by a gauged family-universal abelian symmetry - CONDITIONAL on a principle the record does not contain",
  "Z3-of-X (one declared discrete gauge choice in place of one declared global symmetry); anomaly freedom with PS for three families (argued)",
  "excludes gauged Spin(7,7) boosts; the PQ-charged zeros are not covered; with exact PQ the narrowed principle cannot be met at N = 3",
  "all scales",
  "adopted for the benchmark; count does not fall; NMIN-CONDITIONAL (refereed); circularity 'rephrased, not removed'",
  "fermion-number-zeros:FORCED(given Z3); proton:FORCED(stable); (vi-N):COND(N>=3)", "Z3-of-X")
