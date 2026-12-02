# Shared brief: "what did we miss, what are we missing, what could supply it" (2026-09-22)

You are one agent in a small research panel reviewing the v94 programme. Repository root:
`<repo>` (below: ROOT). The active line of work is
`ROOT\spectral_route_2026-09\` (below: SR).

## Rules for this task
- READ-ONLY on the repository. Do not edit, create or move anything under ROOT. Write your
  output only to the scratchpad path you are given.
- Do not read `ROOT\archive\`, `ROOT\tmp\`. Do not read the monolith `ROOT\paper\*.tex` wholesale
  (2 MB): grep it for specific labels only if you must.
- Budget your reading. Prefer the summaries and the specific files named in your task. The
  account's usage window is limited; an agent that reads everything returns nothing.
- Write your report to disk EARLY and update it as you go (a partial report on disk is worth
  more than a perfect one lost to a usage cut-off).
- Every claim about the corpus must carry a file locator (path, and section/line if you can).
  Every literature claim must carry an arXiv ID or journal reference that you have actually
  seen (via WebSearch/WebFetch, loaded with ToolSearch "select:WebSearch,WebFetch"), or be
  explicitly marked UNVERIFIED. Never invent references.
- Distinguish: (a) established in the corpus, (b) your inference, (c) speculation. Label each.
- Python 3.12 with numpy/sympy is available at
  `<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`
  (vendored packages: prepend `SR\scripts\_deps` to sys.path). Use it only for small checks
  (group theory, a sign, a branching rule) and run scripts from the scratchpad.

## The programme in one page
The v94 programme asks how much Standard-Model structure follows from the bundle of pointwise
Lorentzian metrics Y = Lor+(T*X) over spacetime. Fibre at a point: GL+(4)/SO0(1,3), tangent
V = Sym^2(T*X) (10-dim), with the DeWitt family G_lambda(h,k) = tr(g^-1 h g^-1 k) + lambda tr(g^-1 h) tr(g^-1 k).

Established kinematic core (theorems, with stated inputs):
- DeWitt uniqueness; inertia (6,4) for lambda < -1/4 (negative block = 3 shift modes h_0i + conformal mode);
  fibre curvature R_F = -9; the fibre is simply connected (homotopy S^3).
- The maximal compact of the FRAME algebra so(6,4) of the fibre tangent is so(6)+so(4) = su(4)+su(2)+su(2)
  (Pati-Salam type). A half-spin module of Spin(6,4) is (4,2,1)+(4bar,1,2) = one PS generation (the 16).
  Cl(7,7) Majorana-Weyl on the total space gives (2,16)+(2bar,16bar). Hypercharge Y = (B-L)/2 + T3R with
  B-L on R^6_+ and T3R on R^4_-.
- Compact reduction: the 24 non-compact generators are Goldstone directions (symmetric pair).
- Observer polarisation R_n (an observer n splits V into 6+4) Euclideanises the fibre; its stabiliser is
  Pati-Salam ONLY at lambda = -1/2 (local uniqueness theorem). lambda = -1/2 is also the GR/HKT value.
- Reading A (J+, chi-), KO-dim (6,6): the fibre's Clifford data reconstruct the Chamseddine-Connes-van
  Suijlekom (CCvS) Pati-Salam finite geometry A_F = M4(C)+H_L+H_R (bimodule is an input), keep the nu_R
  Majorana mass and the Sym^2(16) = 10+126 Dirac menu (120 excluded by KO-6).
- A FRAMED observer (n plus a spatial axis) supplies the complex structure (positive-helicity J of the
  rotation about the axis) whose stabiliser is the SM group; the axis is the Majorana slot. Unique in the
  nu_R sector. (Charge formula claims were later corrected; see the promotion memos.)
- Fibre supplies CCM's "quanta of geometry" Clifford data C- = M4(C), C+ = M2(H); two spheres = colour/weak blocks.
- "The join": kinetic-sign complementarity (gravity +G on V+, matter/CLE -G on V-); colour = gravitational
  half, weak = Higgs half; DeWitt curvature is Lorentz holonomy (boosts only from mixed-half loops);
  congruence dictionary: shear -> colour quantum, acceleration -> shifts, expansion -> 1/4 lapse + 3/4 conformal.
- D_E = chi- D_L with chi- the Pin lift of R_n: the finite Wick rotation is fixed by the observer, not chosen.

General negative theorems (phase I):
- Naturality bound (Gate 538): any natural G-connection built locally/equivariantly from a metric on X^n
  has dim G <= dim so(n), saturated by Levi-Civita. The metric generates no PS connection (E2-NOREACH).
- No natural observer (Gate 603): Lorentzian metric data with any finite jet supply no natural timelike
  line, spatial projector or foliation. So lambda = -1/2 is an axiom (AX-LAMBDA).
- No canonical positive majorant on the fibre without an observer polarisation (S0-KREIN, Gates 591/603).
- Rank-free family theorem (Gate 584 + 592/595/602/605): no standard operator-algebraic or index principle
  fixes the number of families. The fibre has no Z3 (simply connected), so 3 is not from the fibre.
- S3-LOR and S5-BVOPEN: no absolute Lorentzian spectral trace / BV complex-power calculus exists (OPEN,
  "mathematics problems").

The 14 Sep design critique (SR\notes\design_report.md, SR\notes\status_report.md):
- Fact 1: the fibre's FRAME group is not its ISOMETRY group (isometries: GL+(4) by congruence).
- Fact 2 (charged graviton): if PS acts on V, the graviton (spatial shear modes, the 6 of SO(6) = 3+3bar of
  colour) is colour-charged; so the PS bundle must be separate from the vertical frame bundle; "PS = compact
  of Fr(V)" is a selection rule, not a mechanism.
- Fact 3: the fibre is simply connected (no discrete holonomy but Z2).
- Fact 4: no DeWitt member gives definite fibre inertia => "Pati-Salam, not SO(10)" from Lorentzian signature.
- Recommended honest theory: pointwise superspace fixes kinematics; separate gauge bundle; ordinary 4D action;
  Higgs and N_gen inputs. Alternative 4B: a second metric-valued field q in the 10 = (6,1,1)+(1,2,2) as the
  10-plet Higgs, whose bidoublet has a wrong-sign (ghost) kinetic term.

The dynamical walls:
- Phase I (Jun-Aug): spectral action on the indefinite (7,7) total space undefined (S3-LOR); K3/ADE family
  sector an axiom (coercivity fails, Gate 529); trivial Z3 holonomy vacuum preferred; gauge-coupling relation
  refuted at fixed scales; m_mu/m_e off by 2.5x.
- Phase II (7-10 Sep): a classical interval-graph model S2 was SELECTED not derived (bridge audit
  ROOT\audits\GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md: no derivation from premises to the action);
  it fails Thomson (alpha^-1 = 71.2), lepton ratio 1.44 vs 206.77, flavour; every restricted parent selects
  the EW-symmetric endpoint (chord theorem); a direct positive spectral action has no stable finite-radius
  vacuum (ROOT\audits\SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md).
- Phase IV (16-22 Sep), spectral route: the special-seed exact fluctuation image is a 20-coordinate composite
  cone H_(Ia,Jb) = X_(Ja) X_(Ib), X in M_(4x2)(C) (colour x SU(2)_R), plus a quaternionic Higgs phi.
  General seed: 40 coordinates (F bidoublet 2x2, S_c Hermitian 4x4, X). The independent audit of 22 Sep
  (SR\AUDIT_2026-09-22_independent.md, SR\CANDIDATES_2026-09-22.md, SR\SUMMARY_2026-09-22_return.md):
  A. the exact flat homogeneous spectral action is monotone along every ray; tree a2/a4 "vacua" sit at the
     cutoff (E1: all tree-level vacuum verdicts are truncation artefacts).
  Boundary relations: g4 = gL = gR, g^2 = pi^2/(2 f0), lambda = 8 g^2 rho, y_M^2 = 8 g^2, y^2 = g^2/2;
     the composite's quartic shape eta = -4 alpha at Lambda (rank one = SM-preserving needs eta > 0).
  D. coupled one-loop running on the linear Sym^2(C^8) field: unbounded maximally spread decuplet after ~2 e-folds.
  E/F. on the constrained cone (pullback metric, covariant Hessian, RG-improved): stable longer, but the
     charge-breaking spread shape is preferred at every scale; no crossing.
  G. Krein (rho-adjoint) twisted sector exists, kinetically healthy, same eta/alpha = -4. Structural theorem:
     a4 of any Laplace-type D^dagger D is a single trace over the finite space.
  H. a6 fibre-curvature coupling is exactly shape-blind: Clifford-contracted curvature C_R = -(27/16) 1
     (Lorentz-holonomy Casimir); E7: the fibre talks to the finite space through Lorentz holonomy only.
  Conclusion recorded: every route inside the construction is exhausted; the vacuum is an input (as in
  CCvS) or a new bosonic functional (multi-trace, or Wilson-line/holonomy Higgs rebuild) must be declared.
- Also recorded: the observer field (as a dynamical congruence in the "quanta on the metric" branch) has no
  deterministic evolution and its isotropic limit is singular; "coupled observer/pure-spinor dynamics" was
  listed as a candidate but "requires a derived action - not calculable now" (CANDIDATES section 1, rank 4).
- Nothing is a prediction; Higgs mass, family number and Yukawas are inputs.

Literature already known to the corpus (do not present as new): CCvS (1304.7583, 1304.8050, 2015 grand
unification), Chamseddine-Connes-Mukhanov quanta of geometry and mimetic gravity, Bizi-Brouder-Besnard
Lorentzian NCG (BBB, 1611.xxxxx), Devastato-Farnsworth-Lizzi-Martinetti twisted fluctuations, Martinetti's
critical survey 2301.08346, van den Dungen Krein triples, Austermann PLB 2026 (Pati-Salam from DeWitt),
Nesti-Percacci gravi-GUT, Hehl et al. metric-affine gauge theory, MacDowell-Mansouri, Dang/Wrochna/Vasy/
Derezinski-Siemssen (Lorentzian spectral zeta, cited in phase I), Hosotani/Wilson lines, Coleman-Weinberg.
NOT found anywhere in the corpus (grep, 22 Sep): Kac-Moody/E10/K(E10) and cosmological billiards
(Damour-Henneaux-Nicolai, Kleinschmidt-Nicolai), nonlinear realisations of gravity (Borisov-Ogievetsky,
Isham-Salam-Strathdee), Einstein-aether/khronon/spontaneous Lorentz violation, Isham's ultralocal
(strong-coupling) gravity, asymptotic safety of gravity-matter (Shaposhnikov-Wetterich Higgs mass,
Eichhorn-Held), Plebanski/Krasnov chiral formulations, Lisi-Smolin-Speziale, Besnard's U(1)_{B-L}
extension of the Lorentzian NCG SM, Boyle-Farnsworth, Dubois-Violette-Todorov exceptional Jordan
algebra, Furey division-algebra generations, Vilkovisky-DeWitt field-space metric.

## Output format (for every agent)
Markdown at your given path. Sections: 1. Headline (5-10 bullets). 2. Findings, each with:
title; statement; label (established / inference / speculation); evidence (locators, references);
why it matters for the walls; what would confirm or refute it cheaply; confidence (low/med/high).
3. Anything you were asked to check and could not (say why). Keep it dense; no padding.
