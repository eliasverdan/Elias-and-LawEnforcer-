# rows_d: sources of the gauge-loop premises, UV frameworks, higher dimensions, enlarged gauge structure,
# neutrinos/cosmology, flavour and theta-bar (Agent S, 14 Nov 2026)
ROWS = []
def R(id, name, src, arena, sup, costs, confl, scale, status, stags, ctags):
    ROWS.append(dict(id=id, name=name, record_source=src, arena_content=arena, supplies=sup, costs=costs,
                     conflicts=confl, scale=scale, status=status, supply_tags=stags, cost_tags=ctags))

# ---------------------------------------------------------------- sources of B1, B3, Lambda_b
R("BS-01", "Norm-only coupled sector / the double trace (tr D_F^2)^2 as the source of B1 (B1 scoping)",
  "[R] GLN l.751-778 (B1 scoping: norm observation THEOREM l.757-763; induced squares THEOREM l.764-767)",
  "scalars that are inner fluctuations of D_F (one Gram matrix for kinetic, mass and curvature terms); a sector coupled to them only through the total norm",
  "B1's FORM: in canonical normalisation tr D_F^2 is a universal multiple of the total norm, so (tr D_F^2)^2 has exactly B1's equal-weight form (THEOREM); but every induced square from a norm-only sector with a positive measure has the WRONG sign (concave: heavy singlet, dilaton -B^2/4A, fuzzy induced action -N^2/48)",
  "a double-trace term (the spectral action has none); content completion (the record's D_F carries only Phi, Delta_R and the sextet: a nu_L line adds Delta_L and a second sextet, a 126-type Dirac seed adds the (15,2,2)); fermions for the right sign",
  "the right sign needs PS-neutral fermions, which strict K2 excludes; put in by hand, or by a maximal-symmetry principle, it restates B1; the spectral quartic depends on shape 5-240 times GL-HS's tolerance",
  "Lambda_b",
  "nothing survives (B1 stays declared); unrefereed scoping, main-session spot check",
  "B1:FORM(wrong sign when induced)", "double-trace; breaks-strict-K2; content-completion")

R("BS-02", "Maximally symmetric charged strong sector at Lambda_b (boundary-sector scoping)",
  "[R] N/boundary_sector_scoping_2026-11-11/REPORT.txt l.18-40 (verdict, shape estimate); working/DISPOSITIONS_BS.txt l.5-18 (M1, M2, S1); KL A1.16",
  "a PS-charged strong sector replacing the benchmark at Lambda_b, with O(248) symmetry on the scalars (O(120) x O(120) x O(8) + perfect square at point A) and gauging as a weak perturbation",
  "B1 MARGINAL/CONDITIONAL: gauge-fed shape of order g^2 C_X/16 pi^2 = 0.3-1.3 % against a 1.5 % tolerance at the nearest ORDER face (S1: not an obstruction to ORDER); Lambda_b as the sector's scale",
  "new-field:hidden-strong-sector with O(248) symmetry (a fermion-loop sector needs 1488-2852 hypercolour fermions); perfect-square premise; B3 (masses unnatural by 50-200 times the tolerance: the hierarchy tuning B3 already counts)",
  "a generic charged sector has 191 quartics (shape-blindness = 190 ratios); Yukawa boxes and dimension-six terms of the same order as the tolerance; the fermion-loop sector's gauge poles at 1.5-1.6 Lambda_b",
  "Lambda_b",
  "NOTHING SURVIVES; CLOSED or MODEL-BUILDING; refereed with changes",
  "B1:COND(marginal, O(248) sector); Lambda_b:COND", "new-field:hidden-strong-sector; B3; portal-numbers")

R("BS-03", "Zeta spectral action (KLSW) as the source of B3",
  "[R] N/b3_origin_scoping_2026-11-11/SCOPING_REPORT.txt l.49-53 (T3), l.299 (table row 2); its working/DISPOSITIONS_B3.txt",
  "S = zeta_{D^2}(0) = a4: no a0, no a2 terms; the Majorana entry a field",
  "B3 EXACT at the classical level (no scalar mass, no Einstein-Hilbert or cosmological term): FORCED by the choice of functional",
  "choice of functional (declared); induced-gravity sector (the Planck mass must be induced: a dilaton with added fermions, or closed); B1 LOST: it is one a4 trace, so its quartic is the spectral, shape-dependent one (5-240 times the tolerance) and locked to the gauge kinetic terms",
  "B1 (the gauge-loop line exists only by dropping the spectral quartic); keeps g4 = gL = gR at 1.0e15 GeV (NEAR/MISSES); classical only, no protection; the a4 closures (gauge lock, f0 lock, G4, partner slope) stay",
  "Lambda",
  "DECLARED (B3 restated) and it removes B1; R5 net >= 0",
  "B3:FORCED(by functional choice)", "spectral-reading; induced-gravity-sector; conflicts-B1")

R("BS-04", "Agravity / softly broken conformal symmetry; scale-invariant (dilaton) spectral action (B3 protection)",
  "[R] N/b3_origin_scoping_2026-11-11/SCOPING_REPORT.txt l.300 (row 3), l.303 (row 6); GLN l.215-223 (dilaton portal <~ 8e-11 xi_s)",
  "gravity sector with small agravity couplings; a PS-singlet dilaton admissible under strict K2",
  "B3 protection on the gravity side only (harmless for f <~ 1e-3 to 1e-2; tolerance m < 2.2e13 GeV close to the window's); a dilaton that could double as quintessence",
  "new-field:dilaton with c = -1 fermions, xi_s, a portal <~ 8e-11 xi_s (declared); small agravity couplings",
  "protects against gravity, not against the Lambda_b sector; Meissner-Nicolai criteria fail (Landau pole at Lambda_b far below M_Pl; intermediate scale); integrating the dilaton out gives a square of the wrong sign (Jordan frame) or nothing",
  "M_Pl to Lambda_b",
  "agravity MODEL-BUILDING (QG-S: prior 0.2, best outcome MB); dilaton spectral action CLOSED",
  "B3:COND(gravity side only)", "new-field:dilaton; declared-coupling")

R("BS-05", "Gravity- or asymptotic-safety-induced O(n) couplings; Planck-scale boundary data (Tests P, Q, VA, P', Q-Lambda)",
  "[R] RC l.125-129 (B4); GLN l.88-99 (verdict: right property, scale wrong by 10-100); KL A1.15; GLN l.771-772 (species count)",
  "graviton loops, a universal xi R phi^2, AS-gravity fixed-point quartics: all O(n)-symmetric (shape-blind) at Mbar_Pl or the species scale",
  "B1's PROPERTY (a shape-blind start) FORCED by gravity's universality, but at the wrong scale (Mbar_Pl or 10^17.1-17.3 GeV vs Lambda_b 1e15-1e16)",
  "scale:M_Pl; bringing gravity's cutoff to Lambda_b needs ~6e4 (GLN est.) or 0.9-2.6e6 species (B1 scoping) against 144-412",
  "lambda_s squeeze (P INCONCLUSIVE, Q n = 1 DEAD; P', Q-Lambda die on lambda_s); no GW scale in the band above 3e16 GeV; a flat Planck-scale potential breaks near 1e19 GeV (X23); VA's misalignment is on the (4,1,2) carrier strict K2 excludes",
  "Mbar_Pl",
  "CLOSED for this content",
  "B1:FORCED-property(wrong scale)", "scale:M_Pl; new-field:many-species")

R("BS-06", "Generic strongly coupled scalar flow (Test IRU) and quartic quasi-fixed points (Test QFP)",
  "[R] GLN l.886-915; their working/DISPOSITIONS_IRU.txt, DISPOSITIONS_QFP.txt (via GLN)",
  "W1's engine, content B2 with the bidoublet, 37 quartics; B1 dropped",
  "N1 + N2 only rarely: D5 first in 1 of 48 starts (pooled 95 % limit ~10 %), up to 3 of 12 close to B1; QFP: no real zero of the one-loop quartic beta function at twelve coupling sets; by-product: the quartic along D5 falls toward the IR at >= 0.28/(16 pi^2) per e-fold whatever the quartics are",
  "a start near B1 (the basin is B1's region)",
  "no stable IR-free fixed ray (gradient flow, runaway rays); a Yukawa-dominated zero exists only at f ~ 3.6-4 with an unbounded potential and D5 among its highest directions",
  "Lambda_b to m_R",
  "IRU-SPLIT (kill condition fires by one start); QFP-NONE; B1 stays a premise; R5 not met",
  "N1:WEAK(1/48 starts); N2:WEAK(1/48 starts)", "B1")

# ---------------------------------------------------------------- UV frameworks
R("UV-01", "Type 0' (tachyon-free) intersecting D6 Pati-Salam (candidate #460)",
  "[R] RC l.81-87 (A5: type0prime NOTE l.297-313, l.456-462); N/type0prime_ps_2026-10/NOTE.md l.395 (#460 RUNAWAY)",
  "type 0' orientifold with intersecting D6 branes; (-1)^F = c.h with a hidden h",
  "3-family PS ((vi-N) = 3 from the brane construction, CONDITIONAL); tachyon-free same-type sectors; a massless h = -1 (4bar,1,2) breaker; g4 = gL = gR reachable",
  "K2prime-hidden-h (strict K2 fails on the h = -1 breaker and exotics); mirror-like hidden sector; extra U(1)s; moduli",
  "no static vacuum (dilaton tadpole): 869 runaway, 609 closed tachyons, 522 open tachyons at disc level; strict K2",
  "string scale",
  "PASS-CANDIDATE content only; CLOSED as a stable numbers layer",
  "(vi-N):COND(=3, string content); carrier:COND((4bar,1,2), K2'); gauge-relation:COND", "K2prime-hidden-h; breaks-strict-K2; moduli; string-completion")

R("UV-02", "Heterotic odd levels: (-1)^F c orbifolds at (5;5,5) (the first gate; Test HG-1)",
  "[R] RC l.91-98 (A7: HG NOTE l.28-80, refereed twice; BP l.1390); KL A12.04; N/heterotic_level4_count_2026-10/NOTE.md l.30 (FEASIBLE, narrowly, only through diagonal breaking); N/residue_rundown_2026-11-12/NOTE.md l.27, l.194, l.226-230 (HG1-PARTIAL; 'never first' false at x = 0.05)",
  "non-SUSY heterotic at odd levels compatible with strict K2 (no sfermions or gauginos); tree potential D + F; reduced arena for HG-1",
  "N1 + N2: HG1-PARTIAL - a D5-first window at strong Delta-Deltabar mixing on a reduced arena, at the wrong scale (MODEL-BUILDING; RR4); strict K2 carried",
  "string-completion at odd levels; Kostant channels (20',1,5), (35,1,1), (45,1,3) massless (need k4 >= 9), or at one loop a 1e-6 tuning, or string-scale Delta-Deltabar mixing with F-terms; inherited accidental R-symmetry",
  "tree: D-terms put D5 at the fixed-norm MAXIMUM, allowed F-terms never put D5 below SO(4)-type colour breaking; one loop anti-D5 in the generic case (argued)",
  "string scale",
  "tree CLOSED; class MODEL-BUILDING",
  "N1:COND(strong mixing); N2:COND(strong mixing)", "string-completion; new-field:Kostant-channels; tuning")

R("UV-03", "Heterotic higher levels k4 >= 9 (Test HG-L) and the twisted G_3221 variant (gap 5)",
  "[R] RC l.99-110 (A8, A9); SPEC l.297-302",
  "heterotic levels with the Kostant channels at tree level (HG-L); SU(4) broken by a twist at M_s with triplets in twisted sectors (gap 5)",
  "HG-L: N1 + N2 through tree-level Kostant channels, CONDITIONAL on g_s above the cap; gap 5: J2 at the string scale, with m_R 1.25e4-1.38e6 GeV and y_nu 4.5e-6-4.8e-5 (without condition (R))",
  "string-g_s >= 1.518 (any content), >= 1.767 (gate content); c <= 22 fails in every free-field realisation; gap 5: r-violating fractionally charged colour-singlet states, g_s 1.41-1.43; breaks-one-step",
  "the cap g_s <= 1.5 (a test condition); strict K2 with condition (R) for gap 5",
  "string scale",
  "HGL-DEAD; GAP5-DEAD (MB at best by its frozen grade)",
  "N1:COND(g_s>cap); N2:COND(g_s>cap); m_R-value:COND(gap5)", "string-completion; string-g_s; breaks-one-step")

R("UV-04", "N = 1 supersymmetry with PS-neutral supercharges (incl. the Babu-Mohapatra radiative route)",
  "[R] RC l.66-72 (A1); KL A12.01 (OS:92, 167-188)",
  "field theory, SUSY heterotic, F-theory, G2, type II/I",
  "N1 + N2 via F-terms CONDITIONAL on declared (20',1,5), (35,1,1), (45,1,3) coupling to Delta Delta; radiative route CONDITIONAL on a declared negative soft slepton mass^2",
  "SUSY (gravitino, gauginos, sfermions); new-field:Kostant-channels; declared soft-mass sign",
  "strict K2 (neutral gravitino and gauginos; superpartners are c-odd); D-terms put D5 at the fixed-norm maximum (anti-D5)",
  "SUSY-breaking scale",
  "CLOSED by K2; without K2 still SG/MB",
  "N1:COND(declared fields); N2:COND(declared fields)", "SUSY; breaks-strict-K2; new-field:Kostant-channels; declared-sign-H13")

R("UV-05", "IKKT emergent metric",
  "[R] RC l.134-137 (C2); UF-D l.8-10 (via RC)",
  "IKKT matrix model with maximal SUSY; brane multiplicities",
  "(vii)-type supply: an induced Einstein-Hilbert term (finite and local only with maximal SUSY) - induced gravity and gauge (J1)",
  "SUSY (maximal); the internal K declared (gauge group from brane multiplicities); no full Diff",
  "strict K2 (neutral spin-1/2 gauginos)",
  "matrix-model scale",
  "CLOSED under strict K2; MODEL-BUILDING without it",
  "(vii):COND(induced gravity, SUSY)", "SUSY; breaks-strict-K2; declared-internal-K")

R("UV-06", "Causal fermion systems (door 0's named candidate)",
  "[R] RC l.141-143 (C4); KL A12.07",
  "worked chiral CFS vacua",
  "a numbers layer from CFS's own (declared) rule, which gives exact LR symmetry",
  "breaks-strict-K2 (gauge-neutral nu_R in every worked chiral vacuum)",
  "data: W_R as light as W without the asymmetry; generic (S4)",
  "-",
  "CLOSED (tested)",
  "numbers:FAIL", "breaks-strict-K2")

R("UV-07", "Large-N_F asymptotically safe Pati-Salam",
  "[R] RC l.122-124 (B3); KL A6.20",
  "PS with many vectorlike fermions at a large-N_F UV fixed point (MSW)",
  "quartic ratios / shape at a UV fixed point, CONDITIONAL on the fixed point existing (not established)",
  "new-field:N_F-fermions (N, representations), a scale, the choice of fixed point",
  "fixed point not established (literature); MSW as published fails strict K2 five times; 'mass terms are relevant at any such fixed point'",
  "UV",
  "CLOSED (literature); MODEL-BUILDING if granted",
  "N1:COND(fixed point); N2:COND(fixed point)", "new-field:N_F-fermions; breaks-strict-K2")

R("UV-08", "Fixed-order asymptotic safety (SPS-0, SPS-F)",
  "[R] RC l.117-121 (B2)",
  "fixed-order gauge-Yukawa fixed point with the record content (SPS-0) and the full (10,1,3) (SPS-F)",
  "SPS-0: rank one (N1) at the fixed point, but the infrared sign not predicted; SPS-F: three mixtures UNDECIDED",
  "a gauge fixed point (absent with the record's content)",
  "strict K2's triplet carrier makes both SU(2) factors non-asymptotically-free",
  "UV",
  "SPS-F-DEAD with residue; CLOSED (fixed-order branch)",
  "N1:COND(at fixed point, IR sign free)", "breaks-strict-K2; gauge-fixed-point")

R("UV-09", "Total asymptotic freedom in the product form (Test PF-TAF, drafted)",
  "[R] RC l.112-116 (B1); CK2 l.93-96; KL B42 (rig:prop:taf)",
  "product form (4bar,1,2) + (4,2,1) with b = (10, 7/3, 7/3)",
  "quartic ratios from UV-fixed flows (rigidity), CONDITIONAL on the product form",
  "arena-product-form (breaks strict K2); the TAF boundary as a premise",
  "the type-II sign is not a fixed-flow quantity; with strict K2's carrier b_SU(2) = -11/3 (not AF)",
  "UV",
  "CLOSED as a count route ('even a pass would not lower the count'; not run, prior ~3 %)",
  "N1:COND(product form); N2:COND(product form)", "arena-product-form; breaks-strict-K2")

# ---------------------------------------------------------------- higher dimensions
R("KK-01", "Kaluza-Klein on the null-direction space N = S5 x S3",
  "[R] RC l.159-162 (D1: RESULTS_2026-09-27_null_direction_kk.md l.161-167)",
  "12D: base x N with a twisted quotient",
  "(vii) from geometry: PS gauge fields, one chiral 16, universal couplings, and the bidoublet from the internal metric, CONDITIONAL on a free radius ratio",
  "free-radius-ratio (R5/R3 = 1.32 for the observed couplings); internal-space N",
  "equal radii FAIL; the (10,1,3) cannot come from the metric",
  "compactification scale",
  "WEAKENED",
  "(vii):COND(free radius ratio)", "free-radius-ratio; internal-space")

R("KK-02", "Flux stabilisation of S5 x S3",
  "[R] RC l.163-164 (D2)",
  "fluxes on N",
  "the radius ratio as a flux ratio; Freund-Rubin fixes it",
  "flux integers",
  "no chiral zero modes; the Freund-Rubin option lies below the BF bound",
  "compactification scale",
  "NO CHIRAL MATTER",
  "free-radius-ratio:COND(flux ratio)", "declared-integer; internal-space")

R("KK-03", "Hybrid KK gauge fields + finite-spectral-triple Higgs (hybrid KK + finite, finite-Higgs hybrid, KK thresholds) - a combination already tried",
  "[R] RC l.165-167 (D3)",
  "KK gauge fields from N with matter and Higgs from the finite triple",
  "(vii) from KK plus the finite Higgs sector (a two-sector combination)",
  "internal-space; radii",
  "GEOMETRIC HIGGS OBSTRUCTED; finite-Higgs hybrid DEAD (H-T FAIL); doublet-triplet splitting OUTSIDE CONTROL (radii below the 12D Planck length; power-law terms O(1))",
  "compactification scale",
  "DEAD / OUTSIDE CONTROL",
  "(vii):FAIL", "internal-space")

R("KK-04", "Coset-space dimensional reduction (O14) over N",
  "[R] RC l.171-174 (D5); KL A10.04",
  "CSDR over S5 x S3",
  "PS gauge and scalar content from the reduction; the vacuum NOT supplied (degenerate and blind to the bit); the family's twist removes the carrier",
  "internal-space",
  "blindness",
  "compactification scale",
  "CLOSED-NEW on N (N3 in TP-02)",
  "(vii):PARTIAL; N1:NONE; N2:NONE", "internal-space")

# ---------------------------------------------------------------- enlarged gauge structure
R("EN-01", "Soldered SO(10) and its 54 (and Test SO10S)",
  "[R] RC l.188-192 (E4); QSA l.30-35, l.102-103 (SO10S FREE)",
  "SO(10) soldered to the fibre with a real 54",
  "PS x D FORCED as the only vacuum (HEALTHY-AND-SELECTIVE): the PS breaking pattern; the SO(10) relations at M_54 fix the FORM of eta_eff, not its sign (FREE)",
  "new-field:(15,1,1) light (UNSUPPLIED); new-field:(20',1,1) (TUNED); soldered reading",
  "proton decay at M_U (SC-05); with sign(Phi) dressings nothing beyond PS x D",
  "M_54; M_U >= 5.1e15 GeV",
  "route CLOSED as a source of derived dynamics; SO(10) line 'record only' (author, 30 Oct)",
  "PS-breaking-pattern:FORCED; N2:FORM-only(sign free)", "new-field:(15,1,1); new-field:(20',1,1); soldered-reading")

R("EN-02", "The (11,3) SO(10) cousin",
  "[R] RC l.193-195 (E5); SPEC l.407-410 (J7)",
  "SO(10) completion of the (11,3) signature cousin",
  "proton NUMBER: tau(p -> e+ pi0) ~ 5e34 yr (MARGINAL), decided by Hyper-K; SURVIVES-WITH-EXTRAS",
  "new-field:(15,1,1) and new-field:(20',1,1) light at m_R (declared; no reason for them light); gives up the separated reading",
  "count up",
  "m_R; M_U",
  "SURVIVES-WITH-EXTRAS",
  "proton:NUMBER(5e34 yr, marginal)", "new-field:(15,1,1); new-field:(20',1,1)")

R("EN-03", "Majorant reduction and the Spin(7,7) boost sector (W5, W6; Test GL-M)",
  "[R] RC l.184-187 (E3); GLN l.408-421 (GL-M), l.150, l.646-647; GLN l.57 (the Z3 of X excludes gauged Spin(7,7) boosts)",
  "coset sigma model / soldering field with an auxiliary gravitational connection; heavy boost vectors",
  "a healthy EFT with an auxiliary connection; a scale: the boost sector becomes strongly coupled at R = 3.34-6.17e15 GeV (with Sigma) - a candidate Lambda_b, met only for Majorana couplings f ~ 0.77-0.95",
  "declared block coefficients or a fitted majorant scale; f tuned (a declared input)",
  "heavy vectors at their tree-unitarity limit by ~3e15 GeV (W6); COINCIDENCE-FAILS on W1's grid (window below R by 1.37-1.52); a compositeness start leaves f(m_R) at 1.9-2.9 (D5 lost); excluded by the gauged Z3 of X",
  "R ~ 3-6e15 GeV",
  "MODEL-BUILDING; W5 PARTIAL, excluded by W6",
  "Lambda_b:COND(tuned f)", "declared-coupling; tuning; conflicts-Z3-of-X")

R("EN-04", "Gauged U(8) and larger groups acting on the condensate (SU(16), Sp(16)/U(8))",
  "[R] RC l.196-198 (E6); KL A10.02",
  "gauge groups beyond PS acting on the Majorana condensate",
  "N2 trivialised: a gauged U(8) makes eta pure gauge; Sp(16)/U(8) blind",
  "new gauge group U(8) (declared) and its breaking",
  "the U(8)'s own breaking relocates the bit",
  "U(8) breaking scale",
  "CLOSED, or relocates",
  "N2:REFORM(pure gauge, relocated to U(8) breaking)", "new-gauge-group")

R("EN-05", "Composite PS gauge fields (hidden local symmetry of the majorant)",
  "[R] RC l.178-180 (E1)",
  "majorant's composite connection with induced kinetic terms",
  "(vii) attempted: composite PS vectors",
  "induced kinetic terms need >= 13 vectorlike 16 + 16bar pairs or 7 extra (10,1,3) + (10,3,1) pairs",
  "any a != 0 removes Q, or su(3) as well",
  "-",
  "DEAD",
  "(vii):FAIL", "new-field:vectorlike-16s")

# ---------------------------------------------------------------- neutrinos, cosmology
R("NU-01", "Thermal leptogenesis with the type-II term in the triplet content, texture T0 (Tests BAU, BAU-S, BAU-E, BAU-D)",
  "[R] SR/RESULTS_2026-09-29_testBAU_baryogenesis.md l.597 (T0-P(real) PASS); SR/RESULTS_2026-09-30_testBAU-S_typeII_sign.md l.391-397 (P_F PASS both histories); SPEC l.386-400 (J6); RC l.501-502 (E24)",
  "P-type LR seesaw with the strict-K2 triplet content (Delta_L, Delta_R), exact parity, T0 (M_nuD = M_u at m_R), triplet parities P_F at Lambda_beta in [1.35e15, Mbar_Pl]",
  "BAU WINDOW: T0-P PASS (only through parity's type-II term; T0-I FAIL); P_F fixes the sign of vt (every strict pass has vt > 0; the sign does the work); Sigma m_nu floor 64.1 meV at best-fit angles (DESI-compatible by 0.1 meV), no robust floor with delta, theta23 free (BAU-D: H2 DELTA-DEPENDENT); IO THEORY-LIMITED",
  "declared-texture-T0; type-II-term (from strict K2 + exact parity); P_F triplet parities (technically natural, declared); thermal history",
  "the gauge-loop window excludes these passes with its own scales (GL-09); with F free, thermal N1 leptogenesis (M_1 1e9-1e12 GeV) is a fit and untested (RA-D B2-b)",
  "m_R ~ 4.5e13 GeV; M_3 ~ 1e14 GeV",
  "PASS (conditional); EDGE-ROBUST; delta-dependent floor; J6 is a condition the declared construction meets, not an input it removes",
  "BAU:WINDOW(conditional); Sigma-m_nu:WINDOW(>= 60 meV, delta-dependent)", "declared-texture-T0; type-II-term; exact-parity; strict-K2")

R("NU-02", "Doublet-content leptogenesis (Test BAU-L)",
  "[R] SR/RESULTS_2026-09-30_testBAU-L_doublet_leptogenesis.md l.842-848 (PASS under both X-parity declarations); SPEC l.388-389, l.392-393",
  "doublet content on the cone with X-parities (P or P o Z2^L)",
  "BAU WINDOW: PASS in both histories under both X-parity declarations",
  "doublet content (the X_L light-Higgs share; X (4bar,1,2) - admissible only as the confining-Z2 cone); X-parity declaration",
  "the best cosmological result and both remaining dynamics routes used incompatible field contents on 30 Sep (ODS)",
  "m_R",
  "PASS",
  "BAU:WINDOW(conditional)", "new-field:X(4bar,1,2); arena-cone; declared-parity-X")

R("CO-01", "Starobinsky R^2 / outer R6 scalaron as the inflaton (Test QG-I)",
  "[R] SPEC l.447-456; GLN l.131, l.863-865",
  "a declared R + R^2 + C^2 sector with a fundamental Einstein-Hilbert term and a fakeon spin two",
  "inflaton (J9) with r = 8/N^2, n_T = -1/N^2; V^{1/4} ~ 7.5e15 GeV, inside the B2 window (a coincidence with Lambda_b)",
  "new-field:R2-sector (declared); a PS curvature coupling away from the spectral conformal value (declared); a leptogenesis history below 5e10 GeV",
  "NEEDS-D5-EXTENSION: at the conformal value D5 does not survive inflation (conformal mass 76-82 times the GW tolerance); ACT tension; as GL-NT's producer the scalaron gives BR <= 4e-3 against >= 0.25",
  "V^{1/4} ~ 7.5e15 GeV; H_inf",
  "NEEDS-D5-EXTENSION (frozen, refereed)",
  "inflaton:COND; Lambda_b:COINCIDENCE(B2 window)", "new-field:R2-sector; declared-coupling")

R("CO-02", "Relaxation of eta (relaxion scan with a stopping term)",
  "[R] KL A8.05 (EU:41-59; AS-D:26-30)",
  "a relaxion-type field scanning eta, with a stop",
  "N2 CONDITIONAL on the declared convexity of the stop (every convex function of the bidoublet masses is larger at D5, every concave one smaller)",
  "new-field:relaxion; declared convexity; >= 3 new inputs",
  "nothing observable",
  "early universe",
  "MODEL-BUILDING",
  "N2:COND(declared stop)", "new-field:relaxion; declared-sign-H13")

R("CO-03", "Inert-scalar dark matter (DM job scoping)",
  "[R] N/dm_job_scoping_2026-11-11/NOTE.md l.18 (DMJ-NO-MERGE), l.121-130, l.793; RC l.280-283 (G10)",
  "inert multiplets on the decuplet carrier with moment-map portals",
  "DM CONDITIONAL; dark matter fixes a cone of portal directions given D5, not presence or sizes",
  "new-field:inert-multiplet; strong portals; strongly coupled lambda_S; declared gamma or m_X ~ w",
  "no R-odd candidate under strict K2 (nothing stable)",
  "m_R",
  "DMJ-NO-MERGE; RAISES-COUNT net +3 to +5",
  "DM:COND", "new-field:inert-multiplet; portal-numbers")

# ---------------------------------------------------------------- flavour, family number, theta-bar
R("FL-01", "Texture T0: neutrino Dirac masses equal to the up-type masses at m_R",
  "[R] SPEC l.394-399; RA-D l.29-35 (B2-b, B2-c), l.75-77; BIG l.4586-4588",
  "PS relation with the Dirac masses from the (1,2,2) alone (M_nuD = M_u)",
  "(vi-nu) MERGED with (vi-Y): Y_nu = Y_u at m_R (a merge inside (vi)); with it the type-II term is needed for leptogenesis; in (ii)'s tree computation T0 makes a down-type doublet lowest (the record's reason stands)",
  "declared-texture-T0 (the (15,2,2) contributes nothing to the Dirac neutrino block)",
  "b/tau, s/mu, d/e need the (15,2,2) with its own Yukawas; a free Y_nu on the GL line needs an up-column (15,2,2) Yukawa the engine lacks",
  "m_R",
  "declared texture used by BAU, GL-NR, GL-NT, GL-JN",
  "(vi-nu):MERGED(=Y_u)", "declared-texture-T0")

R("FL-02", "Family-number bounds from the gauge sector (family-number scan) and gauge protection (NMIN)",
  "[R] N/family_number_scan_2026-11-11/REPORT.txt l.14, l.40, l.105-129; RC l.472-477 (E16)",
  "the GL benchmark's gauge running with N families",
  "(vi-N) WINDOW: N <= 8 at one loop, N <= 7 at two loops (Landau poles below the window; SU(4) asymptotically free only for N <= 2); N >= 3 only under the gauged Z3 of X protection principle (GL-14)",
  "the GL benchmark content and scales; Z3-of-X for the lower bound",
  "the benchmark does not select N_gen; a bound leaves the family number declared",
  "Lambda_b to m_R",
  "N-BOUNDED; NMIN-CONDITIONAL; R5 not met",
  "(vi-N):WINDOW(N<=7-8, >=3 conditional)", "Lambda_b; Z3-of-X")

R("FL-03", "Theta-bar as a condition on declared phases (theta-bar scoping)",
  "[R] RC l.466-471 (E15), l.616-618 (clue 6); SPEC l.412-418 (J8); BIG l.4642",
  "GL benchmark with exact parity; 13 parity-even CP-odd quartics, 10 of them PQ-charged",
  "theta-bar CONDITIONAL: zero at tree level only through 13 declared CP-odd zeros (10 PQ-charged declared real); one-loop Yukawa running regenerates them by exact trace identities: theta-bar(m_R) = 1.2e-5 to 8.2e-5",
  "CP-odd-zeros (declared); exact-parity",
  "TB-TENSION (regenerated value far above the bound); the parity partners' phase adds one more declared CP-odd zero",
  "m_R",
  "TB-TENSION (estimate, unrefereed); 'theta-bar stays a declared input. What changes is its reading'",
  "theta-bar:COND(declared zeros, tension)", "CP-odd-zeros; exact-parity; PQ-charged-quartics")

R("FL-04", "PS axion (PQ on a (15,1,1), f_a ~ v_S/6)",
  "[R] RC l.494-496 (E22), l.619 (clue 7); GLN l.139, l.227",
  "a PQ symmetry carried by a (15,1,1)",
  "theta-bar + dark matter MERGED at the record's scale (a merge of theta-bar with DM, not with an input)",
  "new-field:(15,1,1) with PQ charge; relocates (i)",
  "a DFSZ axion on the bidoublet's phase is excluded by (vi) => (iii); axion DM with f_a ~ v_R needs r <~ 1e-12 (conflicts with GL-I)",
  "f_a ~ v_S/6",
  "CLOSED: 'Net >= 0, and generic'",
  "theta-bar:COND(axion); DM:COND(axion)", "new-field:(15,1,1); PQ-symmetry")

R("FL-05", "Carrier-mediated (1,2,2)-(15,2,2) operators as one origin of (ii), (iv) and theta-bar (clue 2)",
  "[R] RC l.459-463 (E13), l.568-580 (clue 2), l.523-526; BIG l.4507-4516 (via RC); RA-D l.47-50 (C-S3)",
  "declared potential with exact parity; parity-allowed operators joining the bidoublet to the (15,2,2) through the carrier",
  "(ii) composition of the light doublet, an O(1) (15,2,2) admixture and theta-bar = O(1) at tree level from one family of operators; a possible correlation of the (ii) and (iv) signs if one operator splits the doublets by T3R and the (15,2,2) by B-L (D5's T3R = -(B-L)/2) [I there]; per C-S3 the operators O_1, O_2 are linear in Sigma and split only the colour-singlet doublets (a possible bound on the (15,2,2)'s internal splitting)",
  "declared-coupling (complex operator coefficients); exact-parity",
  "P4: the spectral density leaves a colour-triplet leptoquark degenerate with the Higgs and 112 exact zero modes on the (15,2,2) light-doublet route; even a tie leaves the coupling declared (net -1 at most), with theta-bar a phase of the same operators",
  "m_R",
  "PARTIAL / never examined as one origin (prior 5-10 %)",
  "(ii):OPEN; (iv):OPEN(colour-singlet part); theta-bar:OPEN", "declared-coupling; exact-parity")

R("FL-06", "Three-family PQ-breaking Yukawas generating the gauge-loop line's PQ-charged quartics by running (clue 5)",
  "[R] RC l.601-613 (clue 5); BIG l.4643-4646 (via RC); RC l.466-471 (E15: the same trace identities regenerate CP-odd quartics)",
  "gauge-loop running with Phi~ / Sigma~ Yukawas (PQ broken by the Yukawas), the 191-element basis",
  "(iii)-on-the-GL-line CONDITIONAL: the PQ-breaking quartics that the light doublet needs (b84, b86, ...) might be generated from zero at Lambda_b by (vi) instead of declared; theta-bar regenerated with them (1e-5 to 1e-4)",
  "(vi-Y) (already declared); one GL-engine run (not done)",
  "lowers the GL line's own count at most, not the ledger's (where (iii) is already implied by (vi)); TB-TENSION comes with it",
  "Lambda_b to m_R",
  "OPEN (one GL-engine run); prior ~1 % for the ledger",
  "PQ-charged-quartics:COND(from running); (iii):COND(GL line)", "(vi-Y)")
