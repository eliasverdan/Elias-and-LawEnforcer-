# Brief 3: are the inputs connected, and what is on the other side of the wall? (2026-09-23)

Read BRIEF.md (rules) and BRIEF2.md (stage-1 synthesis), then this. The stage-2 results are in
P1_ncg.md, P2_qft.md, P3_structure.md, P4_referee.md (all in this folder; scripts in stage2\). The
consolidated write-up is
`<repo>\spectral_route_2026-09\notes\missing_ingredients_2026-09-22\SYNTHESIS.md`.

## The author's challenge (verbatim intent)
"I'm surprised there is nothing we can find. I suspect there are connections between some of the inputs we
need to supply, rather than treating them as isolated problems. Same with the one wall. Perhaps we need to
think about what's on the other side of the wall. Are the boundary terms we identified in the monolith
related? Maybe the wall and the boundary are the same thing, and we need to think about what's on the other
side?"

Take this seriously. The previous stages tested candidates one at a time against a fixed Euclidean,
bulk, positive-trace, energy-minimisation framing. This stage asks whether the inputs share one origin, and
whether the wall is an artefact of which side of a boundary (in field space, in scale, in signature, or in
spacetime) the functional was evaluated on. Negative results are fine, but they must be about the connected
picture, not a re-run of stage 2.

## Facts to build on (with sources)
1. THE WALL. Positive single-trace Tr F(D^dag D) is Schur-convex; on the composite cone the SM-preserving
   rank-one spectrum is the fixed-norm MAXIMUM. Lock theorem (P4_referee.md R1-12; flat, constant fields,
   one Dirac-type sector, Euclidean): rank one minus spread = int mu(s) pi(4s) ds with mu >= 0 and pi the
   gauge vacuum-polarisation form factor, so SM preference forces pi < 0 below p ~ 2 m_R. At a4 the same f0
   gives gauge kinetic terms and the Majorana quartic.
2. THE SM VACUUM IS A BOUNDARY STRATUM. Rank one = pure spinor / product state / highest-weight (coherent)
   orbit: the extreme point of the majorization order, the most singular stratum of the orbit space, the
   maximal-stabiliser orbit (SM 12-dim vs spread ~5-9). The paper's thm:sm says the SM is the stabiliser of a
   PURE spinor (paper_reading_A sec5_sm.tex, prop:pure in sec7_spectral.tex). On the cone the sextet part of
   H is the 2x2 minors of X (vanishing exactly on the rank-one stratum).
3. SECTOR SIGNS (P1_ncg.md Finding 1, confirmed by the referee R1-4). The commutant of PS on H_F is four
   sectors (pL, pR, aL, aR) with arbitrary real weights. The Majorana cone quartic is (w_pR + w_aR)(1,-4,4);
   the SU(2)_R kinetic coefficient and the Majorana (Sigma) kinetic coefficient are proportional to the SAME
   (w_pR + w_aR); the up-type doublet portal is (k_L + 3k_R)/8 and the down-type 0. Tr(chi_- F) with reading
   A's Krein form gives the Li sign, an SU(2)_R "ghost" and no gluon kinetic term. The CLE Sigma ghost
   (RESULTS_2026-09-17_connes_lott_elsner.md E4) is the effective finite trace form beta_eff = gamma_F eta_F:
   reading A (eta_F = chi_-) gives chi_+ and a Sigma ghost; Besnard-Brouder (eta_F = gamma_F) gives 1.
   So in reading A the Majorana sector is Krein-negative.
4. KINETIC-SIGN COMPLEMENTARITY (SR\RESULTS_2026-09-18_join.md): gravity +G on V+, matter/CLE -G on V-;
   the healthy kinetic form is the majorant Q_E = |G| = G(R_n.,.). V- = conformal mode + 3 shifts = GR's
   constraint/multiplier sector; V- = H with the conformal mode as Re H. D_E = chi_- D_L with chi_- the Pin
   lift of the observer reflection R_n (the finite Wick rotation). Q2 (qg tests): matter Krein form "West
   coast", DeWitt canonical time "East coast" (a relative sign between matter and gravity time orientation).
5. MONOLITH BOUNDARIES (ROOT\paper\sm_from_lorentzian_metrics_standalone_clean.tex):
   - l.12359-12420 "The Wick rotation as signature change": the continuation is the signature change of the
     section at the cone boundary Sigma_p; the Euclidean sector has fibre signature (9,1) and structure group
     SO(9,1), not (6,4)/PS; the Hartle-Hawking no-boundary state as a section interpolating Euclidean and
     Lorentzian signature.
   - l.17307-17340 and l.17895-17930: the APS eta-invariant boundary correction at the signature-change
     surface; the degenerate-metric locus is at infinite DeWitt distance in the fibre, but the spacetime
     boundary (the S^3 between the Euclidean cap and the Lorentzian universe) is at finite distance and carries
     an APS correction; l.18150-18200: the signature-change surface is placed at the GUT scale Sigma_GUT.
   - l.21327-21400: dynamical signature change at singularities; "gauge group depends on base signature".
   (Much of phase I's cosmology was later classed as decoration; use the STRUCTURAL content only.)
6. INTERVAL / JUNCTION BOUNDARIES (phase I/II, ROOT\audits\):
   - GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md: "For a right-handed source the bulk-induced junction
     response is negative (W_R = -1/W_L < 0)"; the repair rule "every kinetic-type boundary term of a Weyl
     source ... carries the chirality sign of that source". The negative R response was treated as a
     convention to be removed.
   - GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md (the junction boundary term).
7. RG BOUNDARY: the spectral relations are boundary conditions at Lambda (g^2 = pi^2/(2 f0), lambda = 8 g^2 rho,
   y_M^2 = 8 g^2, eta = -4 alpha). Q9 (P2, referee): a flipped finite single trace breaks PS radiatively along
   the SM direction at mu* ~ Lambda exp(-0.65/|a|), i.e. the flip magnitude and m_R/Lambda are one datum.
8. FAMILY KREIN WINDOW (P1 C2): a family-graded trace with signs (+,+,-) and the heaviest Majorana eigenvalue
   in the negative family gives the Li sign with healthy gauge kinetic terms for 2^(1/4) < r3/r < sqrt 2
   (unbounded as it stands). Note: 3 is the smallest family number for which sum eps_f > 0 with one negative
   family (2 families give sum 0).
9. ENTROPY: CCvS (arXiv:1809.02944) identify the spectral action with the von Neumann entropy of the
   second-quantised fermion state, Tr h(D/Lambda), h(x) = x/(1+e^x) + log(1+e^-x) = log 2 - x^2/8 + x^4/192 ...
   A Schur-convex entropy is MAXIMISED at the most concentrated spectrum, i.e. at the SM (rank one).

## The questions for this stage
Q1. The input dependency graph: which of the inputs (Majorana-shape sign; doublet sign; PQ breaking;
    (15,2,2)-over-(1,2,2) sign; sextet orientation; the finite Krein form; the hierarchy m_R/Lambda and v;
    N_gen; the Wick rotation / observer; lambda = -1/2) are the same datum, and through which structure?
Q2. What is on the other side of the wall: which variational principle, sign structure or contour makes a
    boundary-stratum critical orbit (always critical by Michel's theorem) the physical vacuum, and is any of
    them principled here (Krein negative sector, GHP contour rotation, constraint/multiplier, maximum entropy
    / Legendre duality, boundary conditions)?
Q3. Are the monolith's boundary terms (signature change, APS eta, interval junction W_R < 0) and the spectral
    action's boundary heat-kernel terms (half-integer a_k/2 with a chirality involution chi) the same sign
    structure as the Krein R-sector flip, and can a boundary term escape the lock theorem (bulk gauge kinetic
    untouched)?
