# rows_b: exchanges and the vacuum line (18-22 Oct), loop signs, declared EFT (Agent S, 14 Nov 2026)
ROWS = []
def R(id, name, src, arena, sup, costs, confl, scale, status, stags, ctags):
    ROWS.append(dict(id=id, name=name, record_source=src, arena_content=arena, supplies=sup, costs=costs,
                     conflicts=confl, scale=scale, status=status, supply_tags=stags, cost_tags=ctags))

# ---------------------------------------------------------------- vacuum line: exchanges
R("VL-01", "Declared su(8)-current exchange (end-to-end and Gildener-Weinberg vacuum tests, 18-21 Oct)",
  "[R] RC l.209-212 (F1); SPEC l.331-342; N/vacuum_e2e_2026-10/NOTE.md l.29 (FAIL (b)); N/vacuum_e2e_3fam_2026-10/NOTE.md l.32 (P-H OUTSIDE); N/vacuum_gw_2026-10/NOTE.md l.32 (INSIDE at phi = 0); N/vacuum_gw_bidoublet_2026-10/NOTE.md l.47 (PHI0-NOWHERE); N/vacuum_gw_fulldensity_2026-10/NOTE.md l.49 (FLIP-ABOVE-WINDOW), sec.6 (verdict lines read; numbers via the memory index)",
  "linear 72-dim Majorana arena H with a U(8)-symmetric rank-one sector (su(8)-adjoint exchange at one coupling kappa); full one loop; mass-tuned (e2e) or scale-free (GW) reading; bidoublet held at zero or included",
  "N1 WINDOW in a band of kappa: GW reading INSIDE on the phi = 0 arena (T2 band [1.0075, 1.1019], kappa_ref 1.07 inside; M_N(kappa_ref) = 2.05e14 GeV); e2e (mass reading) FAIL (b) at kappa_ref, NLL band ~[1.01, 1.063] one family; N2 from the mass-independent one-loop total (see LP-02)",
  "new-field:su(8)-mediator (declared exchange, coupling kappa); B3-type scale-free reading or a tuned m0^2; phi = 0 or a declared bidoublet mass m_phi ~ 0.3-0.65 mu1; three families: a declared Majorana texture misaligned with the top family (T0/P-H OUTSIDE)",
  "with the bidoublet scale-free: PHI0-NOWHERE (D5 + light doublet breaks EW at the PS scale); RESCUED only with a declared bidoublet mass, which then sets the PS scale; (ii): the up-type doublet stays the heavier one in the whole window; a declared mass making it light destabilises D5 (tree, any phi quartic, and GW); full-density version FLIP-ABOVE-WINDOW (flip at kappa = 2)",
  "mu0 ~ PS scale; M_N 2.05e14 GeV",
  "'J3's two halves are two declared inputs'; exchange route closed in the record update of 21 Oct [R: SPEC l.341-342]",
  "N1:WINDOW(kappa band); M_N:NUMBER(2.05e14, conditional)", "new-field:su(8)-mediator; declared-coupling; B3; declared-texture-Ynu")

R("VL-02", "su(16) exchange on the whole Weyl density (the Q9 family: Li regime on Tr(M^dag M)^2)",
  "[R] RC l.213-220 (F2), l.435-441 (E8); SPEC l.338-341; N/vacuum_su16_exchange_2026-10/NOTE.md l.326-366 (via RC)",
  "linear 80-field arena (Majorana + bidoublet), tree level; one flipped finite single trace (declared sign); compact sign for the L-R block",
  "N1 (rank one, whole orbit; eta_eff = 0, so not N2) + (ii) (up doublet lighter for kappa > 1) + a rank-one bidoublet, from ONE declared sign: a conditional MERGE of N1 and (ii) at tree level (the only computation that ever claimed one sign does two construction inputs)",
  "declared-sign-H13 (one flipped single trace); compact sign for the theta-odd L-R block (against the bundle's SO(6,4) sign)",
  "depth: DOUBLET-DEEPER - with the up doublet mass-tuned light its vacuum is deeper than D5 on the whole bounded region (theorem for the Q9 family); to pass needs one more declared L-R coupling 9-80 % above the rest; the ordering flip is carried by the L-R block, which ghosts with SO(6,4) kinetic terms (R1 qualifier); (iv) not supplied (a colour-triplet leptoquark degenerate with the Higgs unless one more mass sign)",
  "PS scale",
  "DOUBLET-DEEPER; class MODEL-BUILDING (refereed)",
  "N1:COND(declared sign); (ii):COND(declared sign, kappa>1); merge:N1+(ii)(tree, fails depth)", "declared-sign-H13; ghost")

R("VL-03", "Radiative Q9 compression (the su(16) Gildener-Weinberg race)",
  "[R] RC l.219-220, l.592-600 (clue 4); BP l.1397 (via RC); KL C19",
  "the Q9 family's declared sign with no tree mass, run radiatively",
  "(v-a) hierarchy as the breaking scale Lambda e^(-0.65/|a|) (relocates the hierarchy to the sign's size a); N1 + (ii) radiatively, as claimed for the tree version; UNTESTED",
  "declared-sign-H13 (a); scale:Lambda",
  "tree-level depth fails for the whole Q9 family; on the linear arena the orientation (N2) stays declared; only on C1 could it be net -1",
  "Lambda e^(-0.65/|a|)",
  "run 1 INCOMPLETE, no NOTE, no referee; prior ~3 % [R: RC l.592-600]",
  "(v-a):COND(relocated); N1:COND; (ii):COND", "declared-sign-H13; scale:Lambda")

R("VL-04", "Li's regime as a declared EFT term (door H13)",
  "[R] RC l.221-225 (F3); KL B07 (BIG l.3642-3664)",
  "linear arena; -l1 tr G^2 + l2 (tr G)^2 with l2 > l1 > 0 (sec9 kappa(t^2 - q) + eta ||S||^2 + rho-term; Q9's -c1 Tr D^4 + c2 (Tr D^2)^2)",
  "N1 FORCED given the declared sign (Li's regime reverses the shape); N2 needs a second declared sign on the linear field (Li's sign is U(8)-invariant); D5 the strict fixed-norm minimum inside the window",
  "declared-sign-H13 (Li's sign); declared-sign-H13 (orientation sign) on the linear field; breaking scale Lambda e^(-0.65/|a|)",
  "'predicts nothing' (P4); on the (1+15,2,2) arena a colour-triplet leptoquark is exactly degenerate with the Higgs unless one more mass sign is imposed; f0 lock",
  "PS scale",
  "MODEL-BUILDING (SG: right sign only as a declared coefficient)",
  "N1:COND(declared); N2:COND(second declared sign)", "declared-sign-H13; double-trace")

R("VL-05", "Exchange windows: heavy bosons coupled linearly to components of G = H H^dag",
  "[R] KL B15 (BIG l.3209-3282); KL A15.04; KL B16 (depth, BIG l.4125-4158)",
  "one family, linear field, tree level; heavy bosons coupled to G_R in (1,1), (15,1), (1,3), (15,3)",
  "N1 + N2 WINDOW: D5 strict global minimum iff (i) 2c1 + c3 > 3c13 (eta_eff > 0, N2), (ii) c3 + 3c13 > 4b, (iii) c1 + c13 > 2b (rank one, N1); bounded iff (iv); at gamma = 0 all three exchanges needed and the window is <= 1/7 wide; on the cone b < c < 8b/7",
  "new-field:heavy-vectors-or-scalars in (1,1), (15,1), (1,3), (15,3) (declared) with couplings c1, c3, c13; declared-window",
  "depth (B16): in the uniform exchange class, with the up doublet tuned massless at D5 the doublet-only vacuum is deeper; outside the class one more declared coupling lifts it",
  "PS scale",
  "THEOREM (windows); MODEL-BUILDING as a source",
  "N1:WINDOW; N2:WINDOW", "declared-coupling; declared-window; new-field:(15,1,1); new-field:(1,1,3)")

R("VL-06", "Attractive adjoint exchange / anti-D-term -c|mu_G|^2 (Theorem T's concave side)",
  "[R] KL B11, B12 (AS l.14-37; BIG l.3772-3795); QSA l.144-153 (H1); KL A6.07",
  "linear arena; a term -c|mu_PS(H)|^2 from a declared attractive exchange or ferromagnetic coupling",
  "N1 + N2 FORCED given the declared sign: D5 is the unique preimage of the extreme coadjoint orbit; 'first-moment u(8)-channel couplings give both the Li sign and eta' (AS-D)",
  "declared-sign-H13 (c > 0); new-field: a heavy real adjoint ((15,1,1) or (1,1,3)), not in the declared content",
  "depth (B16; SPEC J3: 'J3's two halves are two declared inputs'); cuts against (iv); as a non-energetic rule (max |mu|^2) it is circular",
  "PS scale",
  "CLOSED-BY-RECORD (H13 MODEL-BUILDING; depth)",
  "N1:COND(declared sign); N2:COND(declared sign)", "declared-sign-H13; new-field:(15,1,1); new-field:(1,1,3)")

R("VL-07", "Heavy (1,1,3) / adjoint exchange (Test J; CC-H)",
  "[R] RC l.226-228 (F4); KL A11.10; SR/RESULTS_2026-09-24_adjoint_parity_tests.md (headline via the memory index); CK2 l.71-72 ('The count does not drop, but the input is no longer a sign')",
  "linear arena (Test J) with a heavy (1,1,3) triplet and/or (15,1,1); integrated out at tree level",
  "N1 + N2 sign-free: the condensate gets the Li sign automatically, and the SM vacuum is the global minimum whenever c_A + c_T > beta (the (1,1,3) does the work; the (15,1,1) alone never aligns); a relocation of the sign into a field",
  "new-field:(1,1,3) (outside the 272-dim menu); the adjoint's own orbit (SU(3) x U(1) over 92 % of its tree box: a W1-type premise); one relative sign; CC-H: ~8 windowed UV inputs and a Z2",
  "Test J's alignment acts on the precursor X ~ (4,1,2), which strict K2 excludes; on the cone no SM point without a double trace (gamma = 0.1 b opens c_T >~ 2b)",
  "m_R; PS scale",
  "MODEL-BUILDING (relocation) [R: RC l.226-228]",
  "N1:COND(new field); N2:COND(new field)", "new-field:(1,1,3); declared-coupling; breaks-strict-K2")

R("VL-08", "(1,1,3) exchange on the cone for (ii) (obstruction-audit gap sweep)",
  "[R] RC l.442-445 (E9), l.630-631 (clue 12), l.490-491 (E20); oa_gap_sweep REPORT l.150-178 (via RC)",
  "composite cone C2 with a declared heavy (1,1,3) exchange, c3 in (2b, 4b)",
  "(ii) CONDITIONAL: the exchange reverses prop:doublet (Kd - Ku = (c3 - 2)/4 > 0); plus at most a share of (i) on C2 (where (i) = eta, N2)",
  "new-field:(1,1,3) (declared c3); breaks-exact-parity in the heavy sector ((1,3,1) partner absent) or a declared double trace; arena-cone",
  "'at least three items in'",
  "PS scale",
  "MODEL-BUILDING",
  "(ii):COND; N2:COND(share, on C2)", "new-field:(1,1,3); breaks-exact-parity; double-trace; arena-cone")

R("VL-09", "Frontier survey's best candidate: flavour-universal attractive adjoint exchange (hyperquarks in the 16, SU(16)_V)",
  "[R] RC l.243-247 (F7), l.337-340 (near miss 3); KL A11.09, B17 (FS l.42-78, l.152-186)",
  "hidden hypercolour sector with hyperquarks in the 16; adjoint exchange universal over flavour; chi_minus channel suppressed",
  "N1 + N2 + the doublet ordering + depth, CONDITIONAL on one unprincipled coefficient (chi_minus weight sigma <= sigma_max, or a (10,2,2) excess delta); eta_eff <= 0.51 b",
  "new-field:hidden-strong-sector (N_h, Lambda_h, portal); new-field:hyperquarks; declared-coupling (sigma or delta) in a 5-10 % band",
  "Lemma FU: for Casimir-monotone channel weights the window, the ordering and depth cannot all hold; C2(10,2,2) = C2(15,1,3) = 6 and no monotone filtration strengthens the (10,2,2) alone; in the cutoff reading it loses to the one-loop tilt (0.86 b)",
  "Lambda_h",
  "fails R2 only (one coefficient), plus R6 and genericity; count rises",
  "N1:COND; N2:COND; (ii):COND", "new-field:hidden-strong-sector; new-field:hyperquarks; declared-coupling")

R("VL-10", "Hidden unitary (CFT or strong) sector through a PS-adjoint scalar portal",
  "[R] KL A11.08 (OS:101)",
  "hidden sector coupled through a declared PS-adjoint scalar portal",
  "N1 + N2 CONDITIONAL on the declared portal; if PS gauge forces decide the channel its condensates follow the sextet",
  "new-field:hidden-strong-sector; new-field:(15,1,1) portal scalar; declared-coupling",
  "sextet channel wins if gauge forces decide",
  "hidden scale",
  "MODEL-BUILDING",
  "N1:COND; N2:COND", "new-field:hidden-strong-sector; new-field:(15,1,1); declared-coupling")

# ---------------------------------------------------------------- loop signs and orderings
R("LP-01", "Bidoublet one-loop tilt (concavity theorem)",
  "[R] RC l.240-242 (F6), l.329-331 (near miss 1); KL B13 (BIG l.3822-3851); N/bidoublet_tilt_2026-10/NOTE.md (decision rule l.131; numbers via the memory index)",
  "colour-universal complex bidoublet (1,2,2), one family, the rank-one orbit at fixed norm; any positive regulator (Pauli-Villars included)",
  "N2 SIGN-ONLY: D5 is the orbit minimum for every positive regulator (fluctuation operator affine in rho_B; ln concave) - regulator-independent; size 1-7 % of b",
  "declared bidoublet mass (the spectral one is tachyonic); complex bidoublet (a quaternionic one gives zero)",
  "too small (T2): below b the fermion trace wins; under a cutoff the gauge Lambda^2 tilt is 31-1300 times larger with the wrong sign; a declared (15,2,2) cancels the log (same-sign finite tilt 6-400 times smaller); the loop tightens (iv) by L/8 pi^2",
  "m_R",
  "REGULATOR-INDEPENDENT sign; fails T2 (size) - nearest miss 1 [R: RC l.329-331]",
  "N2:SIGN(1-7 % of b)", "declared-coupling")

R("LP-02", "One-loop orientation total in the mass-independent reading (gauge sector tr m_V^4)",
  "[R] KL B14 (BIG l.3806-3819); RC l.418-420 (E3); CK2 l.68-70; N/rankone_orientation_2026-10/NOTE.md l.30 (verdict POSITIVE)",
  "declared rank-one sector at its U(8) point with heavy mediators; linear arena with the sextet; one loop",
  "N2 SIGN CONDITIONAL on the reading: eta_eff = +0.06 to +0.17 b in the mass-independent reading (tr m_V^4 = 33/64 at D5 vs 15/64 at E); on the decuplet-only carrier (B2) the direction does not depend on the reading",
  "reading-mass-independent, or B2",
  "positive momentum cutoff: -0.95 b (w = M_N), -10.6 b (w = m_R) - 'the sign is a choice of reading'; N1 still declared",
  "m_R",
  "COMPUTED, refereed",
  "N2:SIGN(reading-conditional)", "reading-mass-independent; B2")

R("LP-03", "Casimir shift of the scalar masses (positive momentum cutoff) and the Casimir anti-correlation",
  "[R] BIG l.4647-4656; KL B20 (RA l.298-307; RA-D l.36-38); QSA l.155-182 (channel-weighted extension, unrefereed); GLN l.156-161",
  "gauge loops shifting each multiplet by its quadratic Casimir from a common boundary mass^2",
  "(iv) SIGN-ONLY under a positive momentum cutoff ((15,2,2) at 11/2 above (1,2,2) at 3/2); from a common boundary sign every Casimir-monotone mechanism gets exactly one of (iv) and ordering(10,1,3)<sextet right; on the decuplet-only carrier (B2) there is no sextet to order, so (iv) is not paid for by the ordering",
  "reading-cutoff (mass terms present); common sign of the boundary mass^2",
  "the GW vacuum needs B3 (no mass terms): tension with the cutoff reading on the gauge-loop line [R: GLN l.161]; MS-bar from a common tachyonic mass makes the (15,2,2) lighter; the channel-weighted version extends the anti-correlation to any same-sign channel weights incl. (6,2,2) [C there]",
  "boundary scale; m_R",
  "THEOREM-level anti-correlation with scope (common boundary sign)",
  "(iv):SIGN(reading-cutoff); ordering(10,1,3)<sextet:ANTI-CORRELATED", "reading-cutoff; B2")

R("LP-04", "Opposite-sign boundary masses (carrier tachyonic, Dirac-type multiplets not) - clue 3",
  "[R] RC l.581-591 (clue 3); BIG l.4654-4656; RA-D l.36-38 (B4-a); KL B20",
  "boundary with the (10,1,3) carrier tachyonic and the (1,2,2), (15,2,2) non-tachyonic; mass-independent running",
  "(iv) and ordering(10,1,3)<sextet both right from the gauge (Casimir) part; but the (15,2,2)-carrier portal shift (+0.44) exceeds the Casimir split (0.17), so the portals decide (iv)",
  "declared boundary sign pattern; portal-numbers ((15,2,2)-carrier portals, in no record flow)",
  "P2 Q1: the MS-bar sextet-decuplet split from equal masses is favourable but 12 times short at m_R; the light doublet must still be tuned; the only realisation in the record is the ghost-ridden Krein square",
  "boundary scale",
  "PARTIAL; prior ~5 %, lowered [R: RA-D l.53-54]",
  "(iv):SIGN(COND, portal-decided); ordering(10,1,3)<sextet:SIGN(COND)", "portal-numbers; declared-coupling")

R("LP-05", "DeWitt '54 spurion' mass rule (T = 8C6 - 12C4 - 2Cp, kappa = 3/2) on R-only content",
  "[R] QSA l.19-36, l.51-116 (sec.1.1), l.319-324 (sec.5) [unrefereed; script q_h6_parity.py]",
  "a first-order coupling of the finite scalars to the majorant's traceless part (a 54 of the fibre's SO(6,4)); the 10 + 126 menu; R-only (or one parity-even) sextet content vs the declared parity-complete package",
  "(iv) SIGN-ONLY = sign(a): (1,2,2) below (15,2,2) by 48a (symmetric menu) or 80a (120-type Dirac embedding); with R-only sextet content ONE sign also gives ordering(10,1,3)<sextet (a CORRELATION of (iv) and the ordering, L4 type); N1 and N2 untouched (T = 0 on the whole 126)",
  "declared-sign (a: SO10S FREE); a term linear in the 54 acting on the finite scalars (none found in the construction); U(8)-degenerate bare masses per block; R-only sextet content",
  "exact parity: on the parity-complete package (both Majorana blocks, needed for the type-II term) the 126 sextet is exactly degenerate with the decuplets at first order (eigenvalues 0 and 32a), so the ordering half dies; first-order form unprotected (H8 Prop. 1); count-neutral at best",
  "m_R",
  "RELOCATES (orientation half KILLED-QUICK on the declared content; (iv) half relocated to sign(a))",
  "(iv):SIGN(declared a); ordering(10,1,3)<sextet:SIGN(R-only content)", "declared-sign-H13; breaks-exact-parity; declared-54-coupling")

R("LP-06", "Vector-supertrace weight S_F + w S_V (PSG-3)",
  "[R] KL B10 (BIG l.3744-3755; UC l.108-116); RC l.416-417 (E2b)",
  "spectral action with a vector supertrace of weight w; cutoffs e^-u, (1+u)^-3, smooth compact step; M from 1e-6 to 0.3",
  "N2 SIGN for w > 0 (eta > 0 iff w > 0); N1 (D5 below the spread S8) only for w < -7/54: the two halves need OPPOSITE weights (anti-correlated)",
  "declared weight w; generator-insertion quartics (declared combinations)",
  "gauge health needs w > -1/22, so N1's side is a ghost; at the boson statistics weight w = -1/2 every gauge kinetic coefficient is negative and the minimum is the sextet",
  "Lambda",
  "CLOSED (tested), not a theorem",
  "N2:SIGN(w>0); N1:ANTI-CORRELATED(ghost side)", "declared-coupling; ghost")

R("LP-07", "Sitarz fermionic spectral action as a kappa source",
  "[R] RC l.257-260 (G3), l.413-416 (E2a); KL A11.15, B38 (ODB l.350-360)",
  "four-fermion (Hartree/Fock) spectral action; exists only with a momentum cutoff",
  "N1 (kappa) CONDITIONAL on the momentum-cutoff reading; MODEL-BUILDING on the decuplet carrier (B2) with tuned cutoff moments",
  "reading-cutoff; tuned cutoff moments; B2 (to escape the eta problem)",
  "N1 ANTI N2: in the cutoff reading the gauge Lambda^2 term sends eta to E on the strict-K2 arena with the sextet (-0.95 b at M_N, -10.6 b at m_R); size ~1e-14 of b with the record's normalisation; U(8)-invariant (ties D5 and E)",
  "Lambda",
  "CLOSED as a source of (i) on the record's arena; MB only on the decuplet (unrefereed)",
  "N1:COND(cutoff reading, tiny); N2:WRONG(cutoff reading, with sextet)", "reading-cutoff; B2; tuning")

R("LP-08", "Krein square D_L^2 (the opposite-sign pattern)",
  "[R] RA-D l.53-54 (C-S5); KL B20 ('the record's only realisation of the opposite pattern is the ghost-ridden Krein square'); RC l.386-388 (23 Sep edges: N1 and (ii) separable, (ii) = k_d = 0 under the Krein square); KL A9.04",
  "Krein-indefinite square of the Lorentzian Dirac operator as the functional",
  "the opposite-sign boundary pattern, so (iv) and ordering(10,1,3)<sextet both right; 23 Sep: N1 and (ii) separable, (ii) as k_d = 0",
  "Krein-square functional (D_L^2 not positive); ghost",
  "ghosts (Krein-negative sector); Lorentzian spectral action: lock holds (0 of 90 000)",
  "Lambda",
  "DEAD (ghosts); its edges moot [R: RC l.387-388]",
  "(iv):SIGN(ghost); ordering(10,1,3)<sextet:SIGN(ghost)", "ghost")
