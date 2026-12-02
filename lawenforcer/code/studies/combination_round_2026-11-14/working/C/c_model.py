# c_model.py - Stage C row model (Agent C, 14 Nov 2026).
# Adds to S_TABLE.csv what the combination search needs and the table does not give in machine form:
# compatibility attributes (arena, readings, content), record-checked downgrades of supplies, a few cost fixes read
# from the row's own COSTS/CONFLICTS cells, and Lambda_b scale bands. Every override carries its reason.
# Labels: [R] record pointer (as in S_TABLE; N = spectral_route_2026-09/notes); [T] read from the row's own cells in
# S_TABLE; [I] Agent C inference. Nothing here adds a supply or a cost the table does not state, except where marked
# [T] (a cost written in the row's COSTS cell but missing from its cost_tags).

# ---------------------------------------------------------------- ledger baseline
# BIG Table led:tab:inputs (big.tex l.4612-4645) and Remark led:rem:kinds (l.4664-4691).
LEDGER_KEYS = ["(i)", "(ii)", "(iv)", "(v-a)", "(v-b)", "theta-bar", "(vi-N)", "(vii)"]   # (iii) implied by (vi)
PREMISE_KEYS = ["exact-parity", "strict-K2", "one-step"]                                  # beside the table (l.4658-4662)
# (i) = N1 + N2, one condition on the linear field (cor:onebit, big.tex l.3144-3148; Table br:tab:arenas l.2401-2402).

# cost tags that are already in the ledger or its premises, or are not declared items
BASELINE = {"strict-K2", "exact-parity", "one-step", "(vi-Y)", "(i)", "K1", "condition-P", "arena-linear-F"}
NONCOUNT = {"scale:Lambda", "scale:M_Pl", "G_N", "size-T2"}
CONFLICT_MARKERS = {"breaks-strict-K2", "breaks-exact-parity", "breaks-one-step", "conflicts-B1",
                    "conflicts-Z3-of-X", "K2prime-hidden-h"}
# generic tags: each row's instance is its own declared item (two rows' "declared-coupling" are two couplings)
GENERIC = {"declared-coupling", "declared-sign-H13", "tuning", "declared-window", "declared-twist", "declared-integer",
           "declared-condition", "declared-54-coupling", "declared-mediator-coupling"}
WEIGHT = {"declared-sector-WB": 4}   # [R] TP-01 cell: "declaring it costs 4-11 items"; lower end used

# sector / scale of each declared item (for criterion (b): remaining items in ONE sector or at ONE scale)
SECTOR = {
    # boundary data of the gauge-loop line at Lambda_b
    "B1": "Lambda_b", "B3": "Lambda_b", "lambda_N": "Lambda_b", "Lambda_b": "Lambda_b", "portal-numbers": "Lambda_b",
    "PQ-charged-quartics": "Lambda_b", "PQ-charged-zeros": "Lambda_b", "perfect-square": "Lambda_b",
    "partner-sign": "Lambda_b", "fit-to-M_h": "Lambda_b", "new-field:hidden-strong-sector": "Lambda_b",
    "new-field:hyperquarks": "Lambda_b",
    # PS / m_R scale (finite scalars, exchanges, textures)
    "declared-texture-T0": "m_R", "declared-texture-Ynu": "m_R", "CP-odd-zeros": "m_R", "new-field:(1,1,3)": "m_R",
    "new-field:(15,1,1)": "m_R", "new-field:(20',1,1)": "m_R", "new-field:su(8)-mediator": "m_R",
    "double-trace": "m_R", "declared-sign-H13": "m_R", "declared-coupling": "m_R", "declared-window": "m_R",
    "declared-54-coupling": "m_R", "new-field:X(4bar,1,2)": "m_R", "new-field:X_L(4,2,1)": "m_R",
    "new-field:c-even-mediators": "m_R", "new-field:mediator": "m_R", "new-field:Majorana-completion": "m_R",
    "compact-LR-sign": "m_R", "menu-minimality": "content", "declared-parity-X": "m_R", "PQ-symmetry": "m_R",
    "new-field:inert-multiplet": "m_R", "new-field:vectorlike-16s": "m_R", "tuning": "m_R",
    # content, arenas and readings (no scale)
    "B2": "content", "elementary-carrier-reading": "content", "arena-cone": "content", "arena-V": "content",
    "arena-product-form": "content", "reading-mass-independent": "content", "reading-cutoff": "content",
    "reading-N": "content", "spectral-reading": "content", "soldered-reading": "content", "Z3-of-X": "content",
    "declared-structure-group": "content", "J-complex-structure": "content", "frame-datum": "content",
    "declared-condition": "content", "content-completion": "content", "declared-boundary-sign-pattern": "content",
    # Planck scale and gravity
    "MPP-boundary": "M_Pl", "new-field:many-species": "M_Pl", "gravity-UV-assumption": "M_Pl",
    "new-field:dilaton": "M_Pl", "induced-gravity-sector": "M_Pl", "new-field:R2-sector": "M_Pl",
    # cosmology
    "nonthermal-history": "cosmo", "new-field:singlet-inflaton": "cosmo", "new-field:relaxion": "cosmo",
    # compactification / topology
    "internal-space": "compact", "declared-twist": "compact", "declared-sector-WB": "compact",
    "free-radius-ratio": "compact", "declared-integer": "compact", "moduli": "compact", "declared-internal-K": "compact",
    # string / SUSY
    "string-completion": "string", "string-g_s": "string", "SUSY": "string", "new-field:Kostant-channels": "string",
    # other UV
    "gauge-fixed-point": "UV", "three-coupling-unification": "M_C", "SO(10)-type-vectors": "M_U",
    "new-field:N_F-fermions": "UV", "new-gauge-group": "UV", "Z2-on-X": "content",
}

# Data-checkable premises (criterion L3(a) and the brief's item (c)): the premise itself predicts a number data test.
CHECKABLE = {
    "MPP-boundary": "M_t / M_h (MPP)",
    "three-coupling-unification": "m_R = 1.39e10 (1 loop) - 3.5e10 GeV and lambda_SM(m_R) = 0 (SC-02)",
    "reading-N": "no proton decay in any channel (Hyper-K; SC-06)",
    "SO(10)-type-vectors": "tau(p -> e+ pi0) (Hyper-K; SC-05, EN-02)",
    "declared-texture-T0": "Sigma m_nu floor 64 meV at best-fit angles, delta-dependent (DESI; NU-01)",
    "new-field:R2-sector": "r = 8/N^2, n_T = -1/N^2 (CMB; CO-01)",
}
# Lambda_b becomes data-checkable only through a tie supplied by a member (GL-12: r; SC-03: coupling meeting;
# MP-02: Higgs critical scale).
LAMBDA_TIES = {"GL-12": "r ~ 2e-4 - 0.036 (B2 window) or ~1e-5 (with Sigma)",
               "SC-03": "PS coupling meeting 1.0-1.08e15 GeV", "MP-02": "Higgs critical scale 10^15.25-10^16.53 GeV"}

# ---------------------------------------------------------------- supply quality classes
REMOVING = {"FORCED", "COND", "WINDOW", "SIGN", "NUMBER", "OBJECT-REMOVED", "FORCED-property"}
NONREMOVING = {"WRONG", "FAIL", "NONE", "WEAK", "PARTIAL", "REFORM", "ACCOM", "ANTI-CORRELATED", "OPEN", "FORM",
               "FORM-only", "COINCIDENCE", "MERGED", "SIGN-HINT", "PIECE", "CONSISTENT", "replaced"}

# chain matching: a cost tag is satisfied by these supply keys
SATISFIES = {
    "B1": ["B1"], "B2": ["B2"], "B3": ["B3"], "lambda_N": ["lambda_N"], "Lambda_b": ["Lambda_b", "Lambda_crit"],
    "PQ-charged-quartics": ["PQ-charged-quartics"], "portal-numbers": ["portal-numbers"],
    "type-II-term": ["type-II-term"], "type-II-content": ["type-II-content"], "exact-parity": ["exact-parity"],
    "one-step": ["one-step"], "declared-sector-WB": ["declared-sector-WB"], "free-radius-ratio": ["free-radius-ratio"],
    "(i)": ["(i)"], "new-field:singlet-inflaton": ["inflaton"], "PQ-charged-zeros": [],
}

# ---------------------------------------------------------------- per-row model
# Keys: arena (set; 'any' = no constraint), k2 ('strict'|'breaks'), parity ('exact'|'breaks'),
# steps ('one'|'two'), loop ('GW'|'cutoff'|'MI'|'P1'|'notcutoff'), read ('spectral'|'N'|'SO10'),
# higgs ('BD' bidoublet light Higgs | 'noBD'), carrier ('T' = elementary (10,1,3) | 'X' = elementary (4bar,1,2) |
# 'Xc' = confined X), sigma (True/False: (15,2,2) in the content), grade ('ok'|'dead'|'internal'|'filter'|'weak'),
# why, add_cost, drop_cost, down (supply key -> reason: downgraded to non-removing), supply_cost (key -> extra costs),
# need_band / give_band (Lambda_b in GeV), conflicts (list of (row id, reason)).
# Arena labels: F = linear field with the full Sym^2(C^8) incl. the sextet (the ledger's arena); B2 = decuplet-only
# carrier (no sextet); V = inner-fluctuation span; C2 = composite cone; C1 = composite cone C1; PF = product form
# (elementary X); DX = doublet content with an X(4bar,1,2) carrier; HP = Higgs-Parity content; TS = two-step content.
M = {}
def m(i, **k):
    M[i] = k

# --- spectral action / finite triple
m("SA-01", grade="internal", arena={"F"}, why="already in the ledger: (vi) implies (iii) [R: BIG l.4626-4627]")
m("SA-02", grade="dead", read="spectral", why="M_t sum rule EXCLUDED by data [R: BIG l.4736-4738; SPEC l.364]")
m("SA-03", grade="dead", read="spectral", arena={"F"},
  why="anti-supply (N1, (ii) WRONG, THEOREM); an obstacle every N1 supplier must beat [R: KL B01-B07]")
m("SA-04", grade="internal", read="spectral", why="the reason (v) is two tunings [R: RA-D l.17-19]")
m("SA-05", grade="internal", why="kinematic removals already made; ledger count unchanged [R: BIG l.4709-4711]")
m("SA-06", grade="dead", arena={"F"}, higgs="BD",
  why="(ii) sign at tree level only; one loop BNL-WRONG, sandwich lemma [R: BNL l.33-60; BNL-D l.8-12]")
m("SA-07", grade="dead", arena={"V"}, why="fails data: y_tau = 0 on arena V [R: BNL l.204]")
m("SA-08", grade="internal", arena={"F"},
  why="cor:onebit IS the reason (i) is one condition (big.tex l.3144-3148, l.2401-2402); no new merge (sec. 5)")
# --- gauge-loop line
_GLwhy = "[R: GLN]"
m("GL-01", arena={"B2"}, k2="strict", loop="GW", sigma=False, higgs="BD", carrier="T", need_band=(4.0e15, 1.5e16),
  down={"(v-a)": "relocated, but the m_R/Lambda tuning reappears in B3 [R: b3 DISPOSITIONS_B3 l.24 (S6); GLN l.56]"},
  why="W1; MODEL-BUILDING; R5 not met [R: RC l.236; BIG l.4678-4686]")
m("GL-02", arena={"B2"}, k2="strict", loop="GW", sigma=True, higgs="BD", carrier="T", need_band=(1.52e15, 2.52e15),
  down={"Lambda_b": "the window is a requirement on Lambda_b, not a supply of it [T]",
        "r": "r = 5e-6..4e-5, unobservable [R: GLN l.428]"},
  why="SURVIVES only through F(0.8), not a self-consistent light Higgs [R: GLN l.381-404]")
m("GL-03", arena={"B2"}, k2="strict", loop="GW", carrier="T",
  why="lambda_N removed as a parameter, count unchanged; GL-Z NO-COINCIDENCE; Check LN REACH-UNCERTAIN [T]")
m("GL-04", arena={"B2"}, k2="strict", loop="GW", sigma=True, higgs="BD", carrier="T", parity="breaks",
  need_band=(1.5e15, 1.5e15), why="SURVIVES-TUNED; PP-BREAK 6.2e-5 [R: GLN l.580-587]")
m("GL-05", arena={"B2"}, k2="strict", loop="P1", sigma=True, higgs="BD", carrier="T", need_band=(2.6e14, 3.75e14),
  grade="weak", why="UNCONTROLLED: a0 = 0.81-0.97, no P1 solution with a0 < 0.53 [R: GLN l.614-627]")
m("GL-06", arena={"B2"}, k2="strict", loop="GW", sigma=True, higgs="BD", carrier="T", need_band=(1.52e15, 2.52e15),
  why="SURVIVES-TUNED (accommodation) [T]")
m("GL-07", arena={"B2"}, k2="strict", loop="GW", sigma=True, higgs="BD", carrier="T", need_band=(1.52e15, 2.52e15),
  add_cost=["perfect-square"], why="perfect-square premise is in the COSTS cell, missing from cost_tags [T]")
m("GL-08", arena={"B2"}, k2="strict", loop="GW", sigma=True, higgs="BD", carrier="T", parity="exact",
  need_band=(1.5e15, 2.5e15), why="GLJN4-JOINT (re-tuned 1); nothing predicted [R: GLN l.1151, l.1196-1199]")
m("GL-09", arena={"B2"}, k2="strict", loop="GW", sigma=True, carrier="T", parity="exact",
  need_band=(1.52e15, 2.52e15), why="thermal fits EXCLUDE the window with its own scales [T; GLN sec. 7.6]")
m("GL-10", arena={"B2"}, k2="strict", loop="GW", sigma=True, carrier="T", need_band=(1.52e15, 2.52e15),
  why="READMITTED-BEST-FIT; count-neutral [T]")
m("GL-11", grade="dead", arena={"B2"}, why="GL-O: FAIL within the model (DOUBLET-DEEPER) [R: GLN l.282, l.328-332]")
m("GL-12", give_band=None, why="coincidence, not a mechanism; CONFLICT at xi = 1/6 for B2 above 0.4-0.6e16 GeV "
  "[R: GLN l.333-334]; with Sigma r ~ 1e-5 [R: GLN l.428]")
m("GL-13", arena={"TS"}, steps="two", k2="strict", parity="exact", loop="GW",
  down={"(v-a)": "controlled but B3 is still declared, so the tuning reappears there [I, from b3 S6]"},
  why="TS-RAISES-COUNT, net >= +3 (author kept 'as in W1', 13 Nov) [T]")
m("GL-14", why="adopted for the benchmark; count does not fall [T]",
  down={"(vi-N)": "N >= 3 rests on a principle the record does not contain (NMIN-CONDITIONAL) [T]"},
  conflicts=[("EN-03", "the gauged Z3 of X excludes gauged Spin(7,7) boosts [R: GLN l.55]")])
# --- exchanges and the vacuum line
m("VL-01", arena={"F"}, loop="GW", why="'J3's two halves are two declared inputs' [R: SPEC l.341-342]")
m("VL-02", arena={"F"}, higgs="BD", drop_cost=["ghost"], add_cost=["compact-LR-sign"],
  why="DOUBLET-DEEPER (theorem for the Q9 family); with SO(6,4) kinetic terms the L-R block ghosts, with the "
      "declared compact sign it does not [T: COSTS 'compact sign for the theta-odd L-R block']")
m("VL-03", arena={"F"}, grade="weak", loop="GW", add_cost=["compact-LR-sign", "B3"],
  down={"(v-a)": "relocates the hierarchy to the sign's size a [R: RC l.592-600]"},
  why="run 1 INCOMPLETE, no NOTE, no referee; prior ~3 % [T]. Costs added [I]: the Q9 family's (ii) flip is carried "
      "by the L-R block, which needs VL-02's declared compact sign (else a ghost) [T: VL-02 cells]; 'no tree mass' is "
      "the classical-scale-invariance premise B3 with its ~1e-4 tuning [R: b3 SCOPING_REPORT l.18-31]")
m("VL-04", arena={"F"}, add_cost=["declared-sign-orientation"],
  why="MODEL-BUILDING (H13); on the linear field the orientation needs a second sign (COSTS cell lists two "
      "declared signs; cost_tags one) [R: BIG l.3662-3664 (prop:shapes); KL B07; T]")
m("CM-01", down={"N1|SIGN": "magnitudes fail; the principled sign is too small [T]"}, why="declared / MB [T]")
m("VL-05", arena={"F", "C2"}, why="THEOREM (windows); MODEL-BUILDING as a source; depth (B16) [T]")
m("VL-06", arena={"F"}, why="CLOSED-BY-RECORD (H13; depth) [T]")
m("VL-07", arena={"F"}, k2="breaks", add_cost=["W1-type-premise", "relative-sign"],
  why="acts on the precursor X ~ (4,1,2), which strict K2 excludes; the adjoint's own orbit (a W1-type premise) and "
      "one relative sign are in the COSTS cell [T]")
m("VL-08", arena={"C2"}, drop_cost=["breaks-exact-parity"], add_cost=["declared-window"],
  why="COSTS cell: breaks parity in the heavy sector OR a declared double trace; the double trace is kept so that "
      "exact parity holds [T]; the c3 window (2b, 4b), with c3 < y(s) and s > 1/2 under parity, is a separate "
      "declared item [R: oa_gap_sweep REPORT l.143-146, l.166-172: 'at least three items in, plus the premise']")
m("VL-09", loop="notcutoff", why="Lemma FU: needs one unprincipled coefficient; in the cutoff reading it loses to the "
  "one-loop tilt (0.86 b) [T]")
m("VL-10", why="MODEL-BUILDING; sextet channel wins if gauge forces decide [T]")
# --- loop signs, orderings, functionals
m("LP-01", arena={"F"}, higgs="BD",
  down={"N2": "size 1-7 % of b, fails T2 [R: RC l.329-331]"}, why="nearest miss 1 [T]")
m("LP-02", arena={"F", "B2", "C2"}, loop="MI", drop_cost=["B2"],
  why="N2 sign in the mass-independent reading; on B2 reading-independent (then the reading is not needed) "
      "[R: BIG l.3806-3819, l.2429-2431]; cost tags list 'reading-mass-independent; B2' as alternatives [T]")
m("LP-03", arena={"F", "B2", "C2"}, loop="cutoff", drop_cost=["B2"],
  why="(iv) sign in the cutoff reading; B2 only removes the ordering it would cost [T; R: GLN l.155-161]")
m("LP-04", arena={"F", "B2"}, loop="MI", add_cost=["declared-boundary-sign-pattern"],
  down={"(iv)": "the (15,2,2)-carrier portal (+0.44) exceeds the Casimir split (0.17): portals decide (iv) "
                "[R: BIG l.4654-4656; RA-D l.53-54]"},
  why="PARTIAL; prior ~5 %, lowered [T]")
m("LP-05", parity="breaks", why="RELOCATES; ordering half dies under exact parity [R: state_structures NOTE sec. 0, "
  "H6]")
m("LP-06", arena={"F"}, read="spectral", drop_cost=["ghost"],
  why="N2 sign for w > 0 is healthy; only N1's side (w < -7/54) is a ghost [T]")
m("LP-07", arena={"F", "B2"}, loop="cutoff", drop_cost=["B2"],
  down={"N1": "size ~1e-14 of b with the record's normalisation [T]"},
  why="CLOSED on the record's arena; MB on B2 (unrefereed) [T]")
m("LP-08", grade="dead", why="ghosts [R: RC l.387-388]")
m("LP-09", arena={"F"}, read="spectral", why="MODEL-BUILDING (UC) [T]")
m("LP-10", arena={"F"}, read="spectral", loop="MI", why="ordering sign only, 12x short [T]")
m("LP-11", grade="filter", why="a filter for candidates, not a source: weights free [T]")
# --- arenas, readings, premises
m("AR-01", k2="strict", carrier="T",
  supply_cost={"B2": ["elementary-carrier-reading"], "one-step": ["menu-minimality"]},
  drop_cost=["elementary-carrier-reading"],
  why="strict K2 (premise); B2 COND on the elementary-carrier reading + minimality; one step COND on menu "
      "minimality [T]")
m("AR-02", parity="exact", supply_cost={"type-II-term": ["type-II-content"]},
  why="exact parity (premise); its type-II term needs the triplet content (edge E24) [T]")
m("AR-03", parity="exact", why="replaces a declared global parity by a declared gauge choice; no ledger entry moves "
  "[R: BIG l.2622]")
m("AR-04", arena={"C2"}, k2="strict", why="ADMISSIBLE-NOT-REALISED; count conserved [R: CK2 l.37-40]")
m("AR-05", arena={"PF"}, k2="breaks", carrier="X", add_cost=["new-field:Majorana-completion"],
  why="RAISES-COUNT +2 to +5 [T]; Majorana completion near the PS scale is in the COSTS cell [T]")
m("AR-06", arena={"B2"}, k2="strict", carrier="T", drop_cost=["elementary-carrier-reading"],
  why="on B2 rank one is a product kinematically (no sextet: P6 H = 0); (i) is then one condition, N1 [I, from "
      "prop:dressing big.tex l.3120-3142]; B2 already means the elementary minimal carrier [T]")
m("AR-07", why="REFORMULATION; R5 net 0 [T]")
m("AR-08", why="kinematic only; EXIT N [T]")
# --- topology
m("TP-01", arena={"C2"}, k2="strict", why="MODEL-BUILDING; no principle selects W_B [T]")
m("TP-02", add_cost=["declared-embedding"], why="relocated input; RR3 UNIQUE only with the declared twist [T]")
m("TP-03", why="canonical parities kill every Higgs zero mode (THEOREM); free parities are inputs [T]")
m("TP-04", why="relocation: 'the D5 datum in integer form' [T]")
m("TP-05", grade="dead", why="selection needs g2/g4 >= 1.54 against 0.95 (data) [T]")
# --- criticality and Higgs Parity
m("MP-01", k2="breaks", carrier="X", parity="exact", why="PASS-SHARP but NOT ROBUST; carrier excluded by strict K2 "
  "[T]")
m("MP-02", k2="breaks", carrier="X", give_band=(1.78e15, 3.39e16),
  why="JOINT-PASS (conditional); needs Test M's (4bar,1,2) carrier; untested under the cone reading [T]")
m("MP-03", grade="dead", why="NO-SOLUTION / PLANCK-DEEPER; MPP selects m^2 = +B v^2, not B3 [T]")
m("MP-04", k2="breaks", steps="two", higgs="noBD", carrier="X", add_cost=["Z2-on-X"],
  why="HP-CLOSED (author kept K2, 12 Nov); gauged Z2 on X is in the COSTS cell [T]")
# --- scales and proton
m("SC-01", k2="strict", parity="exact", steps="one", why="fit; (v) unchanged [R: BIG l.4734-4735]")
m("SC-02", steps="two", why="not an input of the table; CLOSED for the count [T]")
m("SC-03", read="spectral", give_band=(1.0e15, 1.08e15),
  why="NEAR (1 loop, factor 1.41) / MISSES (2 loops, 1.515) [R: b1 SCOPING_REPORT l.39-41]")
m("SC-04", grade="filter", why="CLOSED (filter); upper scale ~1e16 GeV, unevaluated for PS [T]")
m("SC-05", grade="filter", read="SO10", why="M_* = 5.1-6.0e15 (2022) / 5.5-6.5e15 GeV (2017) [R: proton_decay_audit "
  "NOTE l.54, l.140]")
m("SC-06", read="N", why="PREDICTIVE-NULL [N]; not bundle-specific [T]")
# --- sources of the gauge-loop premises
m("BS-01", k2="breaks", why="right sign needs PS-neutral fermions (strict K2); B1 FORM only [R: b1 SCOPING_REPORT "
  "l.27-35]")
m("BS-02", add_cost=["perfect-square"], why="NOTHING SURVIVES; perfect-square premise is in the COSTS cell [T]")
m("BS-03", read="spectral", why="gives B3 and takes away B1 [R: b3 SCOPING_REPORT l.49-52, table 4.1 row 2]")
m("BS-04", down={"B3": "protects against gravity, not against the Lambda_b sector [R: b3 SCOPING_REPORT table 4.1 "
                 "row 6]"}, why="agravity MODEL-BUILDING [T]")
m("BS-05", down={"B1": "right property at the wrong scale (Mbar_Pl, x10-100) [T]"}, why="CLOSED for this content [T]")
m("BS-06", arena={"B2"}, why="IRU-SPLIT; QFP-NONE [T]")
# --- UV frameworks
m("UV-01", grade="dead", k2="breaks", why="no static vacuum (dilaton tadpole) [T]")
m("UV-02", k2="strict", why="tree CLOSED; class MODEL-BUILDING; D5 window at the wrong scale [T]")
m("UV-03", grade="dead", why="HGL-DEAD; GAP5-DEAD [T]")
m("UV-04", k2="breaks", why="CLOSED by K2 [T]")
m("UV-05", k2="breaks", why="CLOSED under strict K2 [T]")
m("UV-06", grade="dead", k2="breaks", why="CLOSED (tested) [T]")
m("UV-07", k2="breaks", add_cost=["choice-of-fixed-point"],
  why="CLOSED (literature); fixed point not established; 'the choice of fixed point' is in the COSTS cell [T]")
m("UV-08", grade="dead", k2="breaks", why="SPS-F-DEAD with residue; IR sign not predicted [T]")
m("UV-09", k2="breaks", arena={"PF"}, carrier="X",
  add_cost=["new-field:X(4bar,1,2)", "new-field:X_L(4,2,1)", "TAF-boundary"],
  why="CLOSED as a count route; not run, prior ~3 %; the product form's fields (arena cell) and 'the TAF boundary as "
      "a premise' (COSTS cell) are missing from cost_tags [T]")
# --- Kaluza-Klein
m("KK-01", grade="weak", why="WEAKENED: equal radii FAIL; the (10,1,3) cannot come from the metric, so any carrier "
  "comes from the finite triple = KK-03's hybrid (DEAD) [T]", conflicts=[("*carrierT", "hybrid KK + finite Higgs is "
  "DEAD (KK-03): GEOMETRIC HIGGS OBSTRUCTED, doublet-triplet OUTSIDE CONTROL")])
m("KK-02", grade="dead", why="NO CHIRAL MATTER [T]")
m("KK-03", grade="dead", why="DEAD / OUTSIDE CONTROL [T]")
m("KK-04", grade="dead", why="blind; supplies no vacuum [T]")
# --- enlarged gauge structure
m("EN-01", read="SO10", why="route CLOSED; proton decay at M_U [T]")
m("EN-02", read="SO10", why="SURVIVES-WITH-EXTRAS; count up [T]")
m("EN-03", give_band=(3.34e15, 6.17e15),
  why="COINCIDENCE-FAILS on W1's grid (GL-M); excluded by the gauged Z3 of X [R: GLN l.385]")
m("EN-04", why="CLOSED, or relocates [T]")
m("EN-05", grade="dead", why="DEAD [T]")
# --- neutrinos and cosmology
m("NU-01", k2="strict", parity="exact", steps="one", arena={"F", "B2"},
  why="PASS (conditional); EDGE-ROBUST [T]",
  conflicts=[("*GLwindow", "the window's own scales EXCLUDE the thermal fits (GL-NR) [R: S_TABLE GL-09; GLN "
              "sec. 7.6]")])
m("NU-02", arena={"C2"}, carrier="Xc", why="PASS; contents incompatible with the GL line (ODS) [T]",
  conflicts=[("*carrierT", "incompatible field contents with the triplet-carrier routes (ODS, 30 Sep) [T]")])
m("CO-01", give_band=None, down={"Lambda_b": "coincidence [T]"},
  why="NEEDS-D5-EXTENSION; as GL-NT's producer BR <= 4e-3 against >= 0.25 [T]",
  conflicts=[("GL-10", "as GL-NT's producer the scalaron gives BR <= 4e-3 against >= 0.25 [T]")])
m("CO-02", why="MODEL-BUILDING (>= 3 new inputs) [T]")
m("CO-03", why="DMJ-NO-MERGE; RAISES-COUNT +3 to +5 [T]")
m("CO-04", grade="dead", why="WRONG by history on the linear field; on B2 'consistent, no new number' [T]")
# --- flavour, family number, theta-bar
m("FL-01", why="declared texture; a merge inside (vi) [T]")
m("FL-02", down={"(vi-N)": "a bound (N <= 7-8; >= 3 only under the Z3 principle) leaves N declared [T]"},
  why="N-BOUNDED; a bound leaves N declared [T]")
m("FL-03", parity="exact", down={"theta-bar": "TB-TENSION: one-loop running regenerates 1.2e-5 - 8.2e-5 [T]"},
  why="theta-bar stays declared [T]")
m("FL-04", why="CLOSED: 'Net >= 0, and generic'; it relocates (i) into the (15,1,1)'s alignment (no new count) [T]")
m("FL-05", parity="exact",
  why="STALE in S_TABLE: tested 14 Nov as clue 2 (Test BNL, B sec. 4): BOUND-ONLY; (iv)'s colour part becomes a "
      "condition on free Sigma-Sigma-carrier quartics [R: BNL NOTE l.87-91, l.207-214; RA NOTE l.431-440]")
m("FL-06", why="OPEN (one GL-engine run); lowers the GL line's own count at most [T]")
# --- the rest (CM-01 is defined after VL-04; LP-09 above)

# rows whose model is the default (arena any, no attributes) are filled in by the search script.

# internal spaces are different items unless they are the same space [I]
SPACE = {"KK-01": "N=S5xS3", "KK-02": "N=S5xS3", "KK-03": "N=S5xS3", "KK-04": "N=S5xS3", "TP-02": "N=S5xS3 (Z3 quotient N3)",
         "TP-01": "L(3,1)", "TP-03": "S1/(Z2xZ2')", "TP-05": "L(3,1)"}

# rows whose m_R scale is generated from a boundary or by dimensional transmutation: when B3 is in a combination the
# m_R/Lambda tuning of (v-a) "reappears" in B3 [R: b3 DISPOSITIONS_B3 l.24 (S6); GLN l.56; P4_referee l.272-275 for Q9],
# so (v-a) is counted as traded for B3 (a swap, net 0), not as a second tuning. Caveat [R: b3 SCOPING_REPORT l.25-27]:
# on the GL line B3 is three conditions (one norm mass, two traceless masses at 1e-2 - 1e-3 each), so the swap is the
# favourable count.
VA_RELOC = {"GL-01", "GL-02", "GL-13", "VL-01", "VL-03", "AR-05"}   # rows that themselves generate the vacuum scale

# named pairwise conflicts beyond the attribute rules (row, row, reason)
EXTRA_CONFLICTS = [
    ("BS-03", "*B1", "the zeta action's quartic is the spectral, shape-dependent one (5-240 x tolerance): it gives B3 "
                     "and takes away B1 [R: b3 SCOPING_REPORT table 4.1 row 2; b1 SCOPING_REPORT l.29-32]"),
    ("SC-03", "*B1", "the spectral reading's a4 quartic is 5-240 x GL-HS's tolerance and f0-locked to the induced "
                     "gauge kinetic terms [R: b1 SCOPING_REPORT l.29-32, table 5.1 row 2]"),
    ("LP-06", "*B1", "spectral functional at the boundary brings the spectral quartic [R: b1 table 5.1 row 2]"),
    ("LP-09", "*B1", "spectral functional at the boundary brings the spectral quartic [R: b1 table 5.1 row 2]"),
    ("LP-10", "*B1", "spectral boundary values bring the spectral quartic [R: b1 table 5.1 row 2]"),
    ("EN-03", "*Z3", "excluded by the gauged Z3 of X [R: GLN l.55]"),
    ("BS-03", "VL-02", "Q9's flipped finite single trace needs the finite quartic decoupled from the a4 trace that gives "
                       "the Yang-Mills term (H3/H5 against the f0 lock); the zeta action is that a4 trace "
                       "[R: missing_ingredients_2026-09-22/working/P2_qft.md Q9 row]"),
    ("BS-03", "VL-03", "as for VL-02: the zeta action's a4 single trace has the spectral sign that Q9 flips "
                       "[R: P2_qft.md Q9 row; b3 SCOPING_REPORT table 4.1 row 2]"),
]
