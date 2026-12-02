# A2 -- Anatomy of the walls: common cause, shared premises, interpretive errors still standing

Agent A2 (structural lens), 2026-09-22. Read-only on the repo. ROOT = `<repo>`,
SR = `ROOT\spectral_route_2026-09`. Labels: [E] established in the corpus, [I] my inference, [S] speculation.
One small numerical check was run from the scratchpad (`missing\a2\cone_invariants.py`, output quoted in F5).

## 1. Headline

1. **The walls have a common cause, and it is sharper than "naturality".** Every vacuum-selection attempt in phases I, II and IV
   minimised a *sign-definite* functional (positive cutoff profile, positive Hilbert trace, positive one-loop profile) on
   *homogeneous, fixed* backgrounds. For spectral functionals the value depends only on the spectrum of D_F^dag D_F. Such a
   functional is Schur-convex, so at fixed norm it prefers the *most spread* spectrum. The SM-preserving composite (rank one)
   has the *most concentrated* spectrum, so it is the fixed-norm **global maximum for every positive cutoff function**, not
   only a saddle. This single fact accounts for the 10 Sep rank-two result, VACUUM_PRIORITIES Prop. 2 and C3, the -2c_2 shape
   mass, E6 (eta = -4 alpha in every reality sector) and the Krein result. The same convexity (Jensen / chord) also explains
   the phase I/II "symmetric endpoint" walls. [I, high]
2. **The prompt's candidate "no-natural-vacuum" thesis confuses two selections.** Nothing needs to pick a point inside a PS
   orbit: spontaneous breaking does that for free. What the walls are about is picking an orbit *type* (a stratum), and a
   PS-invariant functional can do that. The spectral action does pick one, the wrong one. Naturality (Lorentz-only holonomy,
   C_R proportional to 1) is the *second* half of the cause: it guarantees that geometry adds only multiples of 1 on H_F, which
   cannot change the majorization order. The single-trace theorem is an **independent** cause (pure linear algebra, no
   geometry). Naturality explains why nothing inside the construction can cancel it. [I, high]
3. **"A multi-trace term is needed" (E6, CANDIDATES sec. 8, Krein G4) is imprecise.** Adding the double trace (tr H^dag H)^2
   leaves the shape coefficient eta unchanged: my check gives (alpha, eta, kappa) = (1, 0, 0) on the cone. The partial traces
   over colour or over SU(2)_R also give eta < 0. Preferring rank one needs a **negative coefficient on a purity-type
   invariant, stabilised by a positive double trace**. This is Li's (1974) regime for minimal breaking. At the a_4 level this
   sign is tied to f_0 > 0, the same coefficient that makes the gauge kinetic terms positive (g^2 = pi^2/(2 f_0)). [I, high]
4. **An omitted relevant operator.** The Stage C-F flows follow only the homogeneous quartic, V = z^4 v(delta). The mass terms
   are treated as tuned and shape-blind. But on the cone a mass splitting between the (10,1,3) and (6,1,1) parts is itself a
   shape term, proportional to d. At the condensate scale it competes at the same order as the quartic shape term. The corpus
   computes very different anomalous dimensions for the two parts (gamma_10 = -4.34, gamma_6 = -0.98, in units of
   1/16 pi^2) but never runs the mass splitting. The "no crossing" verdicts are therefore verdicts about the quartic, not
   about the vacuum. The sign of the effect is undetermined: two naive estimates disagree. [I, med]
5. **Perturbative control (W3a).** The one-loop verdicts are robust where the margin is large: eta/alpha = -4 against a target
   above 0, and a spread/rank-one ratio of at most 0.32 against a crossing value of 1. They are *not* robust in their fine
   print. Stage D's "eta/alpha moves the wrong way" rests on a one-loop coefficient of +48 left over after cancelling terms of
   about 384 (13%). The fractional one-loop rate is about 0.5 per e-fold, so two-loop terms of that relative size are
   plausible. The unboundedness scales are truncation-dependent. The numbers (g^2 = 0.28, lambda = 2.24, no Landau pole) do
   not force a compositeness or gap-equation description. A most-attractive-channel estimate for H ~ psi_R psi_R points to the
   colour-breaking (6,1,1) channel, not the nu_R (10,1,3) one. [I, med]
6. **Standing overclaims (W3d).** (i) Gate 538's "naturality bound" was suspended by the 9 Sep bridge audit, yet it is listed
   as GENERAL in `notes/status_report.md` sec. 4 and in the panel brief. (ii) "Every route inside the construction is
   exhausted" was established for one functional form, one fibre-curvature structure and two field spaces. Untested routes
   inside the construction are listed in F10. (iii) The Connes-Lott-Elsner functional already realises "the vacuum is the
   seed" as a genuine minimum on the bidoublet, but it is missing from the "remaining options" list. [E for the facts, I for
   the reading]
7. **Result-about-one-ansatz read as result-about-a-class (W3e).** Gate 603 excludes a *universal, local, finite-jet*
   observer that works on the flat germ. Downstream, this became "the observer must be an external axiom". The gate itself
   says that curvature eigendata, matter clocks or restricted backgrounds evade it. On any non-vacuum background, such as the
   actual cosmology, the timelike eigenvector of the Ricci tensor is a natural observer. [E for the gate text, I for the
   consequence]
8. **An unresolved two-reading tension.** The kinematic core (observer polarisation stabiliser = PS; framed observer gives the
   SM group) is stated in the frame-identified reading. The dynamics is run in the separated-bundle reading forced by the
   charged-graviton argument. Stage H itself says the identification is "literal in the programme's own construction" and
   "what the charged-graviton argument excludes". Every Phase IV coupling test that failed did so partly *because* the
   bundles were separated. [E for the quotes, I for the diagnosis]
9. **Premises never varied** in any vacuum-selection attempt: static energetic selection; homogeneous backgrounds; flat or
   fixed spacetime (no cosmological or history input); the observer as a fixed datum; the fibre used ultralocally (only its
   intrinsic homogeneous curvature, never the gradients of the metric section); a positive trace weight; and nothing beyond
   one loop. [E, from the matrix in F2]

## 2. Findings

### F1. Wall inventory with the hypothesis set of each failed attempt (W1)  [E]

| # | Phase | Wall | Hypothesis set of the failed attempt | Locator |
|---|---|---|---|---|
| I-1 | I | S3-LOR: no absolute Lorentzian spectral trace on Y^14 | Y^14 as physical total space (the fibre as extra dimensions); absolute, not relative, trace; time-translation-invariant heat operator; Schatten class required; observer-positive multiplier tried | `notes/status_report.md` sec. 5 l.77; `topics/INDEFINITE_TRACE_PROBLEM_v94.md` |
| I-2 | I | Gate 529 coercivity failure of the a_4 gravitational form | Committed a_4 spectral gravitational form; definite-form (Euclidean) criterion; global-saddle energetics | status l.61, l.79 |
| I-3 | I | Non-trivial Z_3 holonomy not reached: "energetics prefer the trivial vacuum" | Flat homogeneous holonomy; one-loop / thermal free-energy minimisation; positive determinants | `canon/LOGICAL_CHAIN_v94.md` l.1730; `canon/CURRENT_STATE_LEDGER.md` l.1738, l.1785 |
| I-4 | I | Gauge-coupling relation refuted at the fixed scales | Committed fixed scales; one-loop running; no thresholds | status l.67 |
| I-5 | I | m_mu/m_e about 506 against 206.77 | Mandated matching | status l.68 |
| I-6 | I | Family number not fixed (rank-free) | Operator-algebraic and index principles only | status l.62, l.80 |
| II-1 | II | S2 interval model selected, not derived | Graph, parent action and profile supplied; no reduction from Y^14 | `audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` sec. 2, sec. 4, sec. 8 |
| II-2 | II | Thomson alpha^-1 = 71.2; lepton pole ratio 1.44; flavour | Frozen S2 card, tree-level classical graph EFT | status l.69-71 |
| II-3 | II | Chord / transparent-parent theorem: EW-symmetric endpoint, "unique global minimum for every regular positive profile" | Homogeneous minimal parent; one-loop Wilson-line potential; positive profile; independent graph connections; static minimisation | status l.64 |
| II-4 | II | Exact-row non-uniqueness (epsilon tanh log b) | Fixed geometry, vacuum and quadratic data; independent gauge action | bridge audit sec. 5; status l.65 |
| II-5 | II | Positive spectral action: no finite radius; metric ray isospectral; finite Majorana sector prefers the equal rank-two configuration "by convexity of the exponential" | Euclidean product; one operator; Tr f with f non-increasing and positive; constant fields; uniform homothety | `audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md` sec. 2-3, sec. 5 l.163-183 |
| IV-0 | III/IV | Connes-Lott-Elsner: Sigma (Majorana-induced scalar) is a ghost in Lorentzian signature; vacuum = input D_F | Krein (Lorentzian) CLE functional; Majorana line frozen; one family; tree level | `SR/RESULTS_2026-09-17_connes_lott_elsner.md` Verdict (l.69-75) |
| IV-1 | III/IV | Three-family alignment: tree minimum at the charged slot in 68/68 cases | Tree a_4 potential; both vevs present simultaneously (static joint minimum); observer-fixed nu_R line | `SR/paper_reading_A/sec7_spectral.tex` l.212-248 |
| IV-2 | IV | E1: tree "vacua" sit at the cutoff; the exact homogeneous action is monotone | Flat Euclidean, constant D_F, positive f, static | `SR/AUDIT_2026-09-22_independent.md` l.22, l.38 |
| IV-3 | IV | General-seed obstruction: six shape directions with m^2 = -2 c_2; exact positive-cutoff shape theorem C3 | c_2, c_4 > 0; B = 0 slice; any nonzero family R; positive f; fixed z | `SR/VACUUM_PRIORITIES_2026-09-21.md` sec. 2 l.95-117, sec. 4 l.169-197 |
| IV-4 | IV | Twist: Hermitian-slice kinetic sign (P1); Krein sector has the same eta/alpha = -4 (G3) | Action Tr f(D^dag D) with positive trace; full-grading twist; composite slice | AUDIT item 9; `SR/RESULTS_2026-09-22_krein_sector.md` l.99-114 |
| IV-5 | IV | Stage D: linear H unbounded along the maximally spread decuplet at g_0^2 t = -0.61 | Linear Sym^2(C^8) + quaternionic phi (76 fields); spectral boundary values; one loop; one Yukawa family (rho = 1); quartic-only homogeneous flow | `SR/RESULTS_2026-09-22_coupled_running.md` l.7-19, l.105-126 |
| IV-6 | IV | Stages E/F: cone flow never crosses; spread preferred at every scale | 20-coordinate cone; pullback metric; covariant Hessian; bidoublet frozen; Galerkin P = 4; one loop; quartic only | `SR/RESULTS_2026-09-22_cone_rg_flow.md` l.6-31, l.82-131 |
| IV-7 | IV | Stage H: C_R = -(27/16) 1, so no a_6 shape splitting | Fibre-spinor identification granted; intrinsic homogeneous fibre curvature at lambda = -1/2; a single a_6 structure tr(E Omega^2) | `SR/RESULTS_2026-09-22_a6_curvature_splitting.md` l.7-25, l.85-127 |
| IV-8 | IV | Observer / pure-spinor dynamics "requires a derived action - not calculable now"; observer congruence has no deterministic evolution | Observer as a fibre-derived field only | `SR/CANDIDATES_2026-09-22.md` l.12; brief |

### F2. Premise x wall matrix (W1)  [E for the entries, I for the classification]

Legend: X = assumed; o = varied or not assumed; - = not applicable. Columns: **St** static energetic selection; **Pos**
sign-definite functional (positive profile, positive Hilbert trace or positive one-loop profile); **1Tr** single-trace spectral
bosonic principle (or boundary data from it); **Hom** homogeneous backgrounds; **Flat** flat or fixed spacetime, no
cosmological or thermal-history input; **Pert** tree or one-loop only; **UL** fibre used ultralocally (no gradient data of the
metric section); **Obs** observer fixed external datum; **GA** gauge connection independent; **Seed** 20-coordinate or
Majorana-only field content.

| Wall | St | Pos | 1Tr | Hom | Flat | Pert | UL | Obs | GA | Seed |
|---|---|---|---|---|---|---|---|---|---|---|
| I-1 S3-LOR | - | o (failure is the absence of positivity) | X | X | X | - | o (fibre as dimensions) | X | - | - |
| I-2 coercivity | X | X | X | X | X | X | - | - | - | - |
| I-3 Z_3 trivial | X | X | o | X | o (thermal) | X | - | - | X | - |
| II-3 chord | X | X | o | X | X | X | - | - | X | - |
| II-5 positive SA | X | X | X | X | o | o (exact) | - | - | - | X |
| IV-0 CLE | X | o (Krein) | o | X | X | X | - | X | X | X |
| IV-1 alignment | X | X | X | X | X | X | X | X | X | o |
| IV-2 E1 | X | X | X | X | X | o (exact) | X | X | X | X |
| IV-3 general seed | X | X | X | X | X | X | X | X | X | o (40 coordinates, but B = 0) |
| IV-4 twist/Krein | X | X (trace weight) / o (pairing) | X | X | X | X | X | X | X | X |
| IV-5 Stage D | X | X | X | X | X | X | X | X | X | X (+phi) |
| IV-6 Stages E/F | X | X | X | X | X | X | X | X | X | X |
| IV-7 Stage H | - | X | X | X | X | X | X | X | o (identification granted) | X |

Shared by every vacuum-selection attempt (I-3, II-3, II-5, IV-0 to IV-6): **St, Hom, Flat** (apart from the thermal
free-energy of I-3, which is still static minimisation), **Pos** (varied only in the Krein *pairing*, never in the trace
weight; CLE is the single exception and it produced a ghost), and **Pert** beyond one loop never. **Never varied at all:**
history or boundary-condition selection; inhomogeneous or curved backgrounds; the observer as a dynamical field (09-17 route
(i) was never computed; see F10); section-gradient couplings of the fibre; any non-perturbative treatment (gap equation,
lattice, functional RG). **Varied:** the single-trace principle (phase II Wilson-line potentials, CLE); the truncation order
(tree to exact to RG-improved one loop); the field space (linear and cone); the seed (40-coordinate at tree only); the
reality pairing (Krein).

Note: the 40-coordinate general seed never entered a quantum run. Stage D's 76 fields are the linear H plus a *quaternionic*
bidoublet; the non-quaternionic F and the colour matrix S are absent. F9 argues that this omission is harmless at one loop.

### F3. The common cause: majorization (Schur-convexity) of sign-definite spectral functionals (W2)
Statement (the tree/boundary level; exact, no truncation). Let S(phi) = Tr_{H_F} F(D(phi)^dag D(phi)) with F convex. Examples:
the exact flat homogeneous density, F(s) = int_s^inf (v - s) f(v) dv with F'' = f >= 0 (VACUUM_PRIORITIES l.171-176); or the
a_4 truncation F(s) = c_4 s^2 - c_2 s with c_4 > 0. Take two configurations with equal Tr D^dag D whose spectra satisfy
mu_1 majorized by mu_2 (mu_1 ≺ mu_2). Then S(phi_1) <= S(phi_2) (Hardy-Littlewood-Polya / Karamata; majorization is
preserved under tensoring with the fixed family spectrum spec(R^dag R)). On the composite Majorana cone the nonzero spectrum of
H^dag H is (x^4, x^2y^2, x^2y^2, y^4) with sum z^2 (VACUUM_PRIORITIES l.178-181). Rank one, (z^2, 0, 0, 0), majorizes every
other point, so **rank one is the fixed-norm global maximum of S for every positive cutoff f**. The equal-singular-value point
is the minimum. My check confirms the partial-sum dominance numerically.

- Label: [I] (the majorization framing and the global statement are mine). Every ingredient is [E]: VACUUM_PRIORITIES C3
  proves only the local derivative at q = 0 (l.184-189); the 10 Sep audit proved the rank-two/rank-one inequality for the heat
  profile (`audits/SPECTRAL_DYNAMICS_REBUILD_2026-09-10.md` l.176-183).
- Corollary (a_4 level) [I]: the tree shape sign is fixed by c_4 ∝ f_0 > 0. The same f_0 gives the gauge kinetic normalisation
  g^2 = pi^2/(2 f_0) (`SR/CANDIDATES_2026-09-22.md` l.21). **No cutoff function can reverse the tree shape preference without
  making the Yang-Mills kinetic terms negative.** The positivity that makes the theory healthy is the positivity that chooses
  the spread vacuum.
- Unification [I]: II-5 (rank-two preferred), IV-3 (-2 c_2 and C3), IV-4 (E6 and Krein G3: Tr f(D^dag D) keeps the positive
  trace, so the same majorization holds in every pairing or twist), IV-7 (C_R ∝ 1 shifts every eigenvalue equally, and a
  uniform shift at fixed trace does not change the majorization order). The phase I/II walls I-3 and II-3 are the vector-space
  version. A convex G-invariant function has a G-fixed point in its minimum set (average over the compact group), and a
  potential lying above its chord is minimised at an endpoint. Both land at the symmetric configuration. [I]
- Why it matters: the walls are one wall seen from several ansätze. Escalating along the truncation axis (tree, exact,
  one-loop, cone, Krein, a_6) cannot pass it, because majorization holds exactly at tree level in every version tried.
- Cheap test: prove the global statement in three lines (Karamata) for the composite cone, and check it numerically for the
  full 96 x 96 D_F at random fixed-trace points on the B = 0 slice.
- Confidence: high.

### F4. Testing and restating the candidate "no-natural-vacuum" thesis (W2)
- What is right [E]: fibre isometries are GL+(4) with isotropy SO_0(1,3) (design report Fact 1, `notes/design_report.md` l.27).
  The commutant of so(1,3) on V is spanned by 1 (Gate 603, `gates/600-699/LAMBDA_HDA_BRIDGE_NECESSITY_GATE_v94.md` l.327-338).
  C_R ∝ 1 because the holonomy is Lorentz (Stage H l.85-92). There is no canonical positive majorant (S0-KREIN). PS is the
  stabiliser of a non-natural polarisation.
- What is wrong [I]: (a) "nothing natural can distinguish directions inside a PS multiplet, hence selection needs non-natural
  data". Choosing a point in an orbit never requires data. Choosing the stratum does not require non-PS-invariant data
  either: any PS-invariant potential with the right invariant signs selects rank one. That is standard PS model-building, and
  CLE does it with the seed. (b) The support "Gate 538" is suspended (F10). The correct supporting fact is the holonomy
  statement from the bridge audit's own control: induced natural connections can have any structure group, but their holonomy
  is the Lorentz image (bridge audit l.48-52).
- Restated no-go ("no natural alignment", NNA) [I]. Hypotheses: (H1) the bosonic functional is Tr_H f(P) with P Laplace type,
  P = nabla^* nabla + E; (H2) the geometric parts of E and Omega act on H_F as multiples of 1 or through the Lorentz spin lift
  with uniform Casimirs (Stage H); (H3) f >= 0, or at the a_4 level only f_0 > 0; (H4) static comparison on homogeneous
  backgrounds (flat for the exact version, small fields for the truncated one); (H5) the ordinary positive Hilbert trace on H_F.
  Conclusion: at the cutoff the preferred stratum is the most spread admissible one. For the composite Majorana image it
  breaks colour and charge, and the SM-preserving rank-one stratum is the fixed-norm maximum.
- What a supplier must violate (exhaustive by construction): (V1) H5 or H1: a second operator in the functional (observer
  fundamental symmetry, projector, tensor-factor partial trace, or the seed as in Connes-Lott), or a signed or Krein-weighted
  trace Sum eps_i F(lambda_i), which is not Schur-convex; (V2) H3: a non-convex F, but at a_4 this conflicts with gauge
  positivity unless the sectors carry different profiles; (V3) quantum effects strong enough to flip an O(1) tree preference,
  which is non-perturbative in practice (F6); (V4) H4: inhomogeneous, curved or time-dependent backgrounds, BCs or history
  (F8); (V5) H2: couplings to gradients of the metric section, which the fibre's intrinsic curvature does not see (F11).
- The single-trace theorem is **independent**, not a special case: it is linear algebra on H_F with no geometry. Naturality is
  the reason geometry cannot supply V1 or V5 *naturally*. The wall is the conjunction. Each half alone is escapable: a generic
  PS potential escapes the first half, and a spectral functional with an observer-weighted trace escapes the second.
- Why it matters: it turns "exhausted" into a checklist of five explicit violations, several of them untested (F10).
- Cheap test: V1 in its cheapest form. Evaluate S = Tr(eta_n F(D_F^dag D_F)) on the B = 0 slice, with eta_n the observer's
  fundamental symmetry restricted to H_F (if it acts there nontrivially), or with a colour/weak grading. Report its (alpha,
  eta, kappa) on the cone.
- Confidence: high for the restatement; medium that V1 is realisable inside the construction.

### F5. What an invariant must look like to prefer rank one (numerical check)  [I, high]
Restrictions of quartic invariants of H in Sym^2(C^4 x C^2) to the cone, fitted to alpha z^4 + eta z^2 d + kappa d^2
(script `missing/a2/cone_invariants.py`, residuals below 4e-14):

| invariant | alpha | eta | kappa |
|---|---|---|---|
| single trace tr[(H^dag H)^2] | 1 | -4 | 4 |
| double trace (tr H^dag H)^2 | 1 | 0 | 0 |
| colour partial trace tr(A^2), A = tr_{SU(2)} H^dag H | 1 | -2 | 0 |
| weak partial trace tr(B^2), B = tr_colour H^dag H | 1 | -2 | 0 |
| colour-contracted (sum_I H_(Ia)(Ib)) norm^2 squared | 1 | -4 | 4 |

The single-trace row reproduces the corpus value (Stage C / sec7_spectral eq. eta-boundary). No positive combination of these
invariants gives eta > 0. Rank-one preference needs a negative coefficient on a purity-type invariant plus a positive double
trace for boundedness, for example -gamma tr(A^2) + beta (tr H^dag H)^2 with beta > gamma > 0, giving eta = 2 gamma > 0. This
is the analogue of Li's classic regime: for the SU(n) adjoint, a positive tr Phi^4 coefficient gives the maximally spread
SU(n/2) x SU(n/2) x U(1), and minimal breaking SU(n-1) x U(1) needs a negative one. That follows because tr Phi^4 at fixed tr
Phi^2 is minimised by equal-magnitude eigenvalues. Reference: L.-F. Li, Phys. Rev. D 9 (1974) 1723 (bibliographic record
seen); the sign statement is my derivation, consistent with it. Consequence: the corpus's "multi-trace" pointer (CANDIDATES
l.118; Krein l.112; `SR/paper_reading_A/sec7_spectral.tex` l.383; sec8_status l.197) should read "a negative purity-type
term". Otherwise a future supplier could add a double trace and find nothing. Additional finding: the (6,1,1) norm on the cone
is proportional to d, so **any sextet-decuplet mass splitting is a shape term at quadratic order** (see F7).

### F6. Perturbative control at the cutoff and the compositeness question (W3a)
- Numbers [E]: lambda(Lambda) = 8 g^2 rho = 2.24 at g^2 = 0.28; 72 canonical components; the per-log one-loop shape term 5.1
  against the tree 8.9 (CANDIDATES l.44); fractional one-loop rate r = 0.536 per e-fold at t = 0 on the linear field
  (coupled_running l.98) and 0.494 on the cone (cone_rg_flow l.88).
- Reading [I]: the loop expansion parameter is about r ~ 0.5 per e-fold, or lambda N/(16 pi^2) ~ 0.1 per loop with 't Hooft
  counting at N = 8. Two-loop corrections of 10-50% of the one-loop beta functions are plausible. Hence:
  (i) **robust**: no flip of the shape preference. The tree preference is O(1) (eta/alpha = -4 against a threshold at 0), the
  best one-loop improvement of the ratio is 0.25 to 0.32 against 1 (cone_rg_flow l.119-121), and no perturbative correction
  covers that gap.
  (ii) **not robust**: Stage D's first finding, "eta/alpha moves the wrong way". Its sign is set by (-336 + 4 x 96) lambda^2 =
  +48 lambda^2, a 13% remainder of cancelling terms (coupled_running l.121-123). Also not robust: the unboundedness scales
  (P = 3 bounded to t = -14, P = 4 unbounded at -6.6; cone_rg_flow l.101-107) and the linear-field sphere minimum of
  -0.0009 (l.113).
- Compositeness [I/S]: the data do not *force* an NJL/BHL description. BHL compositeness means Yukawa and quartic run to a
  Landau pole with Z_H -> 0 at Lambda (Bardeen-Hill-Lindner, Phys. Rev. D 41 (1990) 1647, record seen). Spectral data give
  finite, moderate couplings. But the structure invites one. The precursor X lies in M_{4x2}(C) = colour x SU(2)_R, the same
  representation as psi_R, and H = Sym^2 of it = (10,1,3) + (6,1,1) is exactly the Majorana bilinear psi_R psi_R. The spectral
  action can itself be read as fermion-induced (Andrianov-Lizzi, arXiv:1001.2036, JHEP 05 (2010) 057, seen). A gap-equation
  treatment is therefore a legitimate, never-tried premise change. Its first estimate is unfavourable. Gauge exchange in the
  channel psi psi -> R_c has strength C_2(r_1) + C_2(r_2) - C_2(R_c): SU(4) 6: +1.25 g_4^2, 10: -0.75 g_4^2; SU(2)_R
  singlet: +1.5 g_R^2, triplet: -0.5 g_R^2 (computed). The most attractive channel (Raby-Dimopoulos-Susskind, Nucl. Phys.
  B169 (1980) 373, record seen) is the colour-breaking (6,1,1), and the nu_R channel (10,1,3) is repulsive. A nu_R condensate
  therefore needs a non-gauge (Yukawa or four-fermion) channel to dominate. [I, med]
- Why it matters: the qualitative verdict survives perturbation theory; only a non-perturbative, O(1) effect could flip it. In
  the obvious non-perturbative candidate the gauge forces point the wrong way too.
- Cheap test: add the known two-loop quartic beta-function terms (Machacek-Vaughn) to the Stage D tensor engine and check the
  sign of d(eta/alpha)/dt at t = 0.
- Confidence: medium.

### F7. The omitted relevant operator: running sextet-decuplet mass splitting (W3a/e)  [I, med]
Stage F's state is "V(X; t) = z^4 v(delta; t) ... the complete state of the potential in this sector" (cone_rg_flow l.15-17).
The mass term is a tuned boundary input and shape-blind (CANDIDATES l.15, assumption (iii)). On the cone tr H^dag H = z^2 is
shape-blind, but ||P_6 H||^2 is proportional to d (F5). A PS-invariant mass term m_10^2 ||P_10 H||^2 + m_6^2 ||P_6 H||^2
therefore restricts to m_10^2 z^2 + c (m_6^2 - m_10^2) d. That is a shape term of quadratic order, and near the minimum it
competes with the quartic shape term (rough balance: rank one wins if c Delta m^2 ≳ 2|m^2|). The corpus's own boundary
anomalous dimensions differ by a factor of 4.4 (16 pi^2 gamma_10 = -4.34, 16 pi^2 gamma_6 = -0.98; cone_rg_flow l.77), and
Z_10 falls to 0.67 while Z_6 falls to 0.89 by t = -6.6 (l.95). Under a single hierarchy tuning only one irrep can be light; the
other sits at a loop fraction of Lambda^2. So the relative mass of the two parts is decided by running and tuning, not by the
tree data. The sign is undetermined. Canonical-mass running (Z_10 < Z_6) makes the decuplet more tachyonic, which favours
rank one. Cutoff-scheme quadratic gauge corrections (proportional to C_2, larger for (10,1,3)) favour the sextet. Why it
matters: it is the only first-order (relevant-operator) shape lever inside the spectral boundary data, and it was not in any
protocol. Cheap test: add the mass tensor m^2_AB, with its one-loop beta lambda_ABCD m^2_CD plus leg terms, to the Stage D
engine; run from equal masses at Lambda under the hierarchy tuning of the decuplet; read the sign of m_6^2 - m_10^2 at m_R.

### F8. Static energetics versus history, tunnelling and boundary conditions (W3b)  [I, med]
- Rank one is a *saddle*, not a metastable point, in every computed model: tree m^2 = -2 c_2 (VACUUM_PRIORITIES l.113-115);
  eta < 0 throughout Stages D-F. History or tunnelling cannot park the universe on a saddle, so (b) does not rescue the tested
  models. The lever exists only if something makes rank one at least locally stable at the epoch of condensation.
- A genuinely different criterion does exist: first instability during cooling. The irrep whose thermal or running mass
  crosses zero first condenses first. That criterion is decided by quadratic terms (F7), not by the quartic shape. It is
  untested. The corpus records that no tunnelling lifetime was computed (`SR/RESULTS_2026-09-21_canonical_higgs.md` l.89).
- sec:align (IV-1) is misframed as a vacuum-selection failure of the Majorana line. Its alignment term is
  2 g_U^2 sin^2 theta [Tr(M M^dag Y_e^dag Y_e) - Tr(M M^dag Y_nu^dag Y_nu)] (sec7_spectral.tex l.219-223), which needs the
  bidoublet vev. At the epoch of the Majorana condensate (m_R) that vev is zero, so there is no alignment force and the
  orientation that forms defines U(1)_em. The later question is whether the *electroweak* potential then has a
  charge-preserving minimum with a light doublet that couples to the top. The paper itself says the charged-slot preference
  and the heaviness of the nu_R-coupled doublet "are one fact" (l.246-248). So this is the doublet-splitting problem, a real
  wall but a different one. The magnitude (a trace ratio of 6e3) makes it robust against running.
- Cheap test: redo IV-1 as a sequential problem: Majorana orientation fixed at m_R, then minimise the EW potential over the
  bidoublet only, and check U(1)_em and m_t != 0.

### F9. Omitted fields in the running: bidoublet, S_c, (15) (W3c)  [I, med]
- At the SM-preserving high-scale point B = 0 is forced (VACUUM_PRIORITIES Prop. 2 proof, l.97), and S is not a coordinate
  at F = 0 (l.73). In the linear quantum arena the consistent Dirac-block field is the whole B: the second (non-quaternionic)
  bidoublet plus S ⊗ F ~ (15,2,2). Stage D keeps only the 4 real quaternionic phi (coupled_running l.7-10).
- Their one-loop effect on the H shape runs through the spectral portal 8 tr(K Hcal Hcal^dag) (VACUUM_PRIORITIES l.82). The
  B-fluctuation mass matrix is proportional to Hcal Hcal^dag on the right index, so Sum m^4 ∝ tr[(Hcal^dag Hcal)^2]. That
  contribution has exactly the single-trace shape (1, -4, 4), which leaves eta/alpha = -4 invariant: (-4 alpha + 4 eps)/(alpha
  - eps) = -4. It can only speed up the running of the quartic towards zero. **The omission does not change the alignment
  verdict at one loop.** This rests on my reading of the portal structure, not on a run.
- Caveat: this holds for a colour-universal Dirac block (y_nu = y_u, the boundary choice of Stage D, coupled_running l.12).
  Once S != 0 or Y_nu != Y_u, the portal weights the lepton colour direction differently from the quarks. The B-loop then
  gives a *colour-weighted* trace, which is not of single-trace shape. If the lepton weight dominates (y_nu >> y_u), the loop
  lowers the rank-one (lepton-concentrated) quartic faster towards the IR, which would favour rank one. This makes quark-lepton
  Yukawa splitting (the (15) direction S) a possible shape lever. [S, low; untested]
- Family structure: Stages D-F use rho = 1 only. A smaller rho weakens the helpful scalar loop (proportional to lambda^2 =
  64 g^4 rho^2) relative to the fermion loop (proportional to rho) (CANDIDATES l.33), so it is worse, not better.
- Cheap test: add 8 real non-quaternionic bidoublet components to the Stage D engine and fit the shape of their loop.

### F10. Overclaims still standing (W3d)  [E for the facts]
1. **Gate 538.** The bridge audit (`audits/GEOMETRY_DYNAMICS_BRIDGE_AUDIT_2026-09-09.md` l.37-54) finds four proof problems
   and gives the disposition "suspend reliance on the broad bound, saturation and novelty claims". It also exhibits a natural
   SO(10) / SO(6,4) connection on Sym^2 T*X as a control (l.48-52). Nevertheless `notes/status_report.md` l.55 (14 Sep) lists
   it as "GENERAL ... Closes every 'the gauge fields come from the metric' route", `notes/design_report.md` l.27 cites it, the
   gate file carries no qualification (`gates/500-599/NATURALITY_BOUND_GENERAL_GATE_v94.md`, RESULT section), and the panel
   brief lists it under established theorems. What survives: the holonomy statement and the flat-germ isotropy argument.
2. **"Every route inside the construction is exhausted"** (CANDIDATES l.132-134; AUDIT l.93-94; MEMORY). The claim rests on
   one functional form (positive-trace Tr f(D^dag D)), one fibre-curvature structure (the intrinsic homogeneous curvature at
   a_6, Stage H), two field spaces, and one loop. Untested inside the construction:
   - the polarisation R(x) as a (6,2,2) sigma-model field with a fermion Coleman-Weinberg potential (`SR/NOTE_2026-09-17_dynamical_routes.md`
     l.21), which is calculable and is not the uncalculable "observer/pure-spinor action";
   - the J-field coset CP^3 x S^2 at one loop (l.23; only the tree alignment was done);
   - the mass-splitting lever (F7);
   - a signed or observer-weighted trace (F4 V1);
   - section-gradient couplings (F11);
   - the 40-coordinate seed at quantum level;
   - two-loop and non-perturbative treatments.
3. **CLE as an existing supplier.** Connes-Lott-Elsner is non-spectral and has the seed as a second structure. It makes "the
   vacuum is the input D_F" a genuine non-negative minimum on the bidoublet (RESULTS_2026-09-17_connes_lott_elsner l.73). Its
   failure is the Lorentzian Sigma ghost, not alignment. It is absent from the "remaining options" of CANDIDATES sec. 8-9.
4. **E6 "the obstruction is not removable within the spectral action principle"** (AUDIT l.83-85): true for positive-trace
   Tr f(D^dag D). "Pairing or twist" was tested; the trace weight was not.
5. **E7 "no derivable geometric coupling is shape-sensitive"** (AUDIT l.93): tested only on the fibre's intrinsic curvature
   (homogeneous, identical at every point). Couplings built from the jets of the metric *section* (spacetime curvature,
   nonmetricity in the metric-affine reading, NOTE 09-17 route (iii)) were not tested. By construction they are not uniform
   in the Lorentz frame.

### F11. One ansatz read as a class (W3e)  [E for the texts, I for the readings]
- **Gate 603 to "observer = axiom".** The theorem covers a "universal local finite-order metric rule" evaluated on the flat
  germ (gate l.340-345). Its scope paragraph states that "restricting to metrics with nondegenerate curvature eigendata can
  evade the local no-go" (l.347-352), and the hard stop invites a declared matter clock or CMC selector (l.493-497). Physically
  the vacuum forms in a hot, matter-filled FRW universe. There the timelike eigenvector of the Ricci or stress tensor
  (Hawking-Ellis type I; textbook, UNVERIFIED here) is a natural observer from the 2-jet. Treating n as an external datum
  everywhere downstream (brief; CANDIDATES rank 4) generalises a flat-germ result to backgrounds where it does not apply. [I,
  med]
- **The framed observer's axis versus isotropy.** In the framed-observer construction the SM complex structure comes from a
  *spatial* rotation axis (the brief; MEMORY 4th batch). An isotropic FRW background supplies n but no axis. So after the
  charged-graviton separation the axis must be a section of the internal bundle, which is the Majorana-condensate direction
  itself. The framed observer is therefore a *relabelling* of the vacuum input, not an independent supplier of it. [I, med]
- **Stage H.** One a_6 structure on the homogeneous fibre was read as covering "no derivable fibre coupling" (F10.5).
- **Two field spaces read as "the field-space choice decides stability but not the shape"** (E5, AUDIT l.71-72). The claim is
  plausible given F3 (the shape is fixed by boundary majorization in both), but it was established on two instances, and the
  40-coordinate and X-precursor-as-fundamental spaces were not run.
- **Properly scoped, no error:** the 10 Sep spectral rebuild (l.5, l.80, l.183), the sec:align finite-scan caveat (l.231),
  and Stage F's truncation statements.

### F12. The two-reading tension beneath the kinematic core (W3)  [E for the quotes, I for the diagnosis, med-high]
Fact 2 (`notes/design_report.md` l.29) says PS on the vertical frame bundle charges the graviton, so the PS bundle must be
separate and "PS = compact of Fr(V)" is "a coincidence of Lie-algebra types used as a selection rule". Stage H confirms that
the programme's PS algebra lies inside spin(6) x spin(4) of the fibre gammas to 6e-16, "the frame-bundle identification is
literal in the programme's own construction" (a6 l.76-78), and then invokes Fact 2 to exclude it (l.121-127). The kinematic
results (the polarisation stabiliser, the framed-observer SM group, the join dictionary "colour = gravitational half") are
statements in the identified reading. All dynamics since 14 Sep runs in the separated reading (independent gauge connection,
column GA in F2), where by construction the fibre reaches H_F only through the Lorentz holonomy (E7). **Part of "the fibre
cannot talk to the vacuum" is simply the separation.** The unexplored middle is a *dynamical soldering*: a field whose vev
identifies the internal bundle with part of Fr(V) only in the broken phase, as in gravi-GUT symmetry breaking (Nesti-Percacci,
already known to the corpus). There the observer, frame and complex structure become components of one field with a
potential. That field would be the natural carrier of V1 and V4. [S]

### F13. Process-level misses (W4)  [E for the examples]
1. **Rediscovery without cross-reference.** The convexity obstruction was proved on 10 Sep (SPECTRAL_DYNAMICS_REBUILD
   l.176-183), re-proved on 21 Sep (VACUUM_PRIORITIES C3) and generalised on 22 Sep (E6). No SR file cites the 10 Sep audit
   (grep: zero hits for `SPECTRAL_DYNAMICS_REBUILD` in SR). Each rediscovery was logged as a new wall instead of naming the
   common cause.
2. **Lessons lost across phase boundaries.** The 10 Sep audit warned that "keeping only the first heat terms can create a
   radius or scalar minimum that the full trace does not possess" (l.7, l.105, l.161). Phase IV then made exactly this error
   (E1) on 16-21 Sep.
3. **Downgrades not propagated.** Gate 538 was suspended on 9 Sep and printed as GENERAL on 14 Sep and 22 Sep (F10.1).
4. **Frozen criteria that are too narrow.** Pre-registration is good practice, but every Phase IV criterion was the fixed-norm
   quartic shape (C5/D5/E4/F5/G3/H7). None covered the relevant operators (F7) or sequence (F8), so each FAIL was a quartic
   FAIL that was then read at class level.
5. **Escalation along one axis.** Stages A-H in one day (AUDIT sec. 5-8) all varied truncation, field space or pairing. The
   stronger each failure looked, the stronger the "exhausted" wording became (E5 -> E6 -> E7), while the untouched axes of F2
   stayed untouched.
6. **Interpretive walls.** S3-LOR (I-1) came from reading Y^14 as a physical total space, one of the three objects the 10 Sep
   interpretation note says must not be identified (`audits/PHYSICAL_INTERPRETATION_2026-09-10.md` sec. 1). It dissolved once
   reading A treated the fibre as finite (NOTE 09-17 l.9). E1 was the same kind of error. Walls should be checked for being
   interpretive before they are attacked computationally.
7. **Mixed readings.** The kinematic core in the identified reading and the dynamics in the separated reading (F12) were never
   placed side by side as a choice.

## 3. Asked to check but not done
- Two-loop sign of d(eta/alpha)/dt (F6), the mass-splitting run (F7) and the extra bidoublet loop (F9): proposed as cheap tests
  with the Stage D engine, not run (read-only rule on the repo; budget).
- `topics/INDEFINITE_TRACE_PROBLEM_v94.md` and the Gate 603 registration sections 1-7 were only skimmed via the status report
  and the gate's results; the S3-LOR row rests on status l.77.
- Stage E (`RESULTS_2026-09-22_cone_sigma_model.md`) was not read directly; it is used only through CANDIDATES sec. 6 and
  Stage F.
- Hawking-Ellis type I / Ricci-eigenvector observer: textbook fact, reference not fetched (UNVERIFIED).
- Li (1974), Raby-Dimopoulos-Susskind (1980) and BHL (1990): bibliographic records seen via search, texts not read. The
  statements attributed to them are standard, and the specific signs used here were derived by me (F5, F6).
- Whether the observer's fundamental symmetry eta_n acts nontrivially on H_F in reading A (needed for the cheapest V1 test,
  F4) was not checked.

Sources seen (web): https://journals.aps.org/prd/abstract/10.1103/PhysRevD.9.1723 (Li 1974);
https://link.aps.org/doi/10.1103/PhysRevD.41.1647 (BHL 1990); https://arxiv.org/pdf/1001.2036 (Andrianov-Lizzi);
Raby-Dimopoulos-Susskind Nucl. Phys. B169 (1980) 373 (citation record via search).
