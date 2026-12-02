# rows_e: additions after the first pass (Agent S, 14 Nov 2026)
ROWS = []
def R(id, name, src, arena, sup, costs, confl, scale, status, stags, ctags):
    ROWS.append(dict(id=id, name=name, record_source=src, arena_content=arena, supplies=sup, costs=costs,
                     conflicts=confl, scale=scale, status=status, supply_tags=stags, cost_tags=ctags))

R("SA-08", "cor:onebit: one-loop gauge corrections turn 'rank one held at one loop' into the product line",
  "[R] CK2 l.49, l.56-61; RS l.2201-2219 (cor:onebit, via CK2 l.116); KL B34 (BIG l.3073-3155: thm:commutant, cor:onebit)",
  "linear arena (full Sym^2(C^8) with the elementary gauge fields); one loop",
  "N2 FORCED given N1 held at one loop on the linear arena: an entangled rank-one vacuum has its rank raised to four by one-loop gauge corrections, so only the product line keeps rank one ('kappa, with eta following from cor:onebit'); this is why (i) is one condition on the linear field - a MERGE N1 => N2",
  "arena-linear-F (none new)",
  "fails where rank one is kinematic (C2, elementary X): there the argument no longer selects and eta carries the whole datum; the one-loop dressing still gives the entangled fermion block three more massive states [R: CK2 l.59-61]",
  "m_R",
  "THEOREM (cor:onebit); in BIG and RS",
  "N2:FORCED(given N1 at one loop, linear arena)", "arena-linear-F")

R("TP-05", "Sector-selection rules for W_B (Chern-Simons integrality filter, fewest massless states, one-loop basin weight)",
  "[R] KL A3.15 (BCR:267-274; DN:60-62), A5.06 (BCR:241-242; VLL:19), A6.15 (BIG l.4229-4231), A6.13-A6.14",
  "the 16 Z3 holonomy sectors on L(3,1)",
  "partial supply of TP-01's declared sector: the CS filter keeps {A-I-I, B-I-I} (a filter, FORCED); fewest massless states picks B-I-I, but only on the linear arena where W_B does not hold D5; the one-loop basin weight (twisted Ray-Singer torsion, group volume, coupling powers) selects W_B only if g2/g4 >= 1.54",
  "internal-space; a coupling ratio g2/g4 >= 1.54 (data give about 0.95); linear arena for the fewest-states rule",
  "data (g2/g4 ~ 0.95); fewest-states fails S-nu (cone needed to hold D5); sub-case (g) Haar quench CLOSED for L(3,1) (parity flips every CS term); per-factor theta filters select against; 'vacuum uniqueness' is a REFORMULATION",
  "compactification scale",
  "CLOSED-BY-RECORD / fails data",
  "declared-sector-WB:PARTIAL(filter to 2 of 16); declared-sector-WB:COND(g2/g4>=1.54, excluded)", "internal-space; arena-linear-F; declared-coupling")

R("LP-09", "Generator-insertion spectral functionals (the PSG class, sum_a Tr(T_a D T_a D))",
  "[R] KL B08 (escape list: 'functionals built from the PS generators'), B09 (PSG-1), B10; QSA l.89-90; UC l.93-116 (via KL)",
  "spectral functionals with PS-generator insertions (the one class that escapes Fact 1 within spectral functionals)",
  "N2 only in declared combinations (MODEL-BUILDING); at quadratic order every PS-invariant functional is c10||P10 H||^2 + c6||P6 H||^2, so D5 and S8 tie (no N1 at quadratic order); the natural one, tr M_V^2, has positive weights (c10, c6) = (4.875, 1.875) and the wrong orientation",
  "declared-coupling (the combination of generator insertions)",
  "Theorem T's uncovered second-moment class ranks (10,1,3) vs (6,1,1) by Casimir and is extremised by the sextet",
  "Lambda",
  "MODEL-BUILDING (UC)",
  "N2:COND(declared combination); N1:NONE(quadratic order)", "declared-coupling; spectral-reading")

R("LP-10", "One-loop running from spectral boundary values (P2): the sextet-decuplet split",
  "[R] RC l.582-583 (P2 l.332 via RC: 'favourable in sign but 12 times short at m_R'); RC l.418-420 (E3); KL B14",
  "spectral boundary values at Lambda (equal masses), MS-bar running to m_R on the linear field with the sextet",
  "ordering(10,1,3)<sextet SIGN-ONLY: the MS-bar split from equal boundary masses has the right sign, but is 12 times short at m_R",
  "spectral-reading (boundary values at Lambda); reading-mass-independent",
  "size (12 times short); P2's decuplet-sextet mass split and the gauge legs are one field rescaling and cancel at a stationary point (rank-one orientation test)",
  "Lambda to m_R",
  "computed in P2; too small",
  "ordering(10,1,3)<sextet:SIGN(12x short)", "spectral-reading; reading-mass-independent")

R("CM-01", "Ferromagnetic and competitive-exclusion analogues (He-3 A phase, Stoner, spin-1 condensates, Hund, single-mode laser; near-critical feedback)",
  "[R] KL A6.09, A6.10 (CP:46-47; NC:89), A11.13 (VLL:38; SV:676)",
  "condensed-matter mechanisms read onto the Majorana condensate",
  "N1 (kappa) from competitive exclusion at U(8) level (declared; gives kappa not eta); a principled SIGN from He-3-A-type and Stoner-type exchange with the mediator declared; near-critical particle-hole feedback untested",
  "declared mediator; declared-coupling",
  "magnitudes fail; Li's regime at the U(8) level does not give eta (N2)",
  "PS scale",
  "declared / MODEL-BUILDING (near-critical part untested)",
  "N1:COND(declared mediator); N1:SIGN(principled, too small)", "declared-coupling; new-field:mediator")

R("CO-04", "Thermal history of the PS -> SM transition (and its decuplet-only variant)",
  "[R] KL A4.08 (BCR:215-216; BIG l.3797-3803), C14; GLN l.118-124",
  "finite-temperature PS breaking on the linear field (with the sextet) or on the decuplet-only carrier (B2)",
  "ordering(10,1,3)<sextet WRONG by history on the linear field (thermal masses: decuplet C2 13/2 > sextet 5/2, so the sextet goes tachyonic first; not settled: needs the decuplet's zero-T mass^2 more negative by ~7.5 %); on B2 the objection does not apply: shape-blind Hubble masses during inflation, then the gauge-loop potential takes the fields to D5 - consistent, no new number",
  "B2 (for the consistent history); PS broken before the end of inflation (monopoles, Z2 strings)",
  "no barrier on the cone; monopoles; history picks only among minima (N6); free energy is energetic",
  "T ~ m_R; H_inf",
  "dead as a selector; history consistent on B2",
  "ordering(10,1,3)<sextet:WRONG(history, linear field); history:CONSISTENT(B2)", "B2")

R("LP-11", "Reflection positivity / Kallen-Lehmann: the principled boson sign (route (b)'s T1)",
  "[R] ODB l.321-338 (sec.8.1, T1-T4); KL A9.08 (FS:203-211; OS:62-70), A9.09; KL B11 (corrected exceptions: every right-signed case is boson-signed)",
  "a unitary (positive-norm, propagating) sector coupled to the condensate's colour/weak marginals (first moment) or through a mass matrix (second moment, as the gauge fields)",
  "a SIGN for N1 and N2 (D5 preferred) from any healthy boson exchange: W(J) = -log Z concave, chi_r >= 0, so the contribution is concave in a quantity D5 maximises; first moment via Kallen-Lehmann (up to a counterterm of scheme-dependent sign for portal operators of dimension >= 2), second moment via -tr M_V^4 log (W1's mechanism); the content is in the weights lambda_r^2 chi_r, not supplied",
  "a sector that is present for its own job (T3) and beats the fermion trace b (T2); the channel weights (declared unless fixed by the sector)",
  "an auxiliary or negative-norm mediator gives the D-term sign instead; the record's two principled route-(b) sectors fall short (gauge fields: light doublet and GL-NR; bidoublet: 1-7 % of b); not a selector by itself; Lemma FU limits Casimir-monotone weights; the (6,4) form gives the exchange channels no relative sign (A9.09)",
  "any",
  "the only principled sign in the record; a filter for candidates, not a source",
  "N1:SIGN(boson-exchange, weights free); N2:SIGN(boson-exchange, weights free)", "declared-coupling; size-T2")
