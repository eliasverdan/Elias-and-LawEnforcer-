# Gate 761B remaining-dynamics ledger

**Current correction, 2026-09-07:** the lepton UV/IR and large-W scripts
provide finite-sample diagnostics. Their analytical status is
`NOT_CERTIFIED`. The earlier no-regulator, H1--H5-PASS, exact O(1/W)
convergence, and fermion-half-closed assertions below are superseded at
that scope. Continuous response bounds, endpoint control, the actual W
limit, and integration-error estimates remain open. The full relative
Pfaffian domain and complex eta/CS phase also remain separate obligations.
See the corrected [regulator contract](GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md)
and [large-W audit](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_AUDIT.md).
Pre-correction history is preserved under
`tmp/whole_construction_repair_2026-09-07/algebra_certificates/`.

Date: 2026-09-01; neutral, H6 and Maslov addenda 2026-09-02  
Status: **noncanonical successor status ledger; Gate 761B remains closed**  
Canonical/frozen files changed: none  
Decision code:
`761B-STRUCTURAL-PROGRESS__FULL-DYNAMICS-AND-GATE-REENTRY-NOT-LICENSED`  
Neutral addendum code (2026-09-02):
`761B-NEUTRAL-WILSON-ENDPOINT-DOUBLE-ZEROS-UNCONDITIONAL__CLASSIFIED-TACHYONIC-LEPTON-RESPONSE-CROSSINGS__CHARGED-ZEROS-CERTIFIED__SYNTHETIC-CARD-FAILS-DOMAIN-STABILITY`  
Sign-anchor addendum (2026-09-02):
`761B-LEPTON-WENTZELL-SIGN-IS-THE-DECISIVE-CONVENTION__UNIFORM-SIGN-FORCES-TACHYONS-FOR-EVERY-POSITIVE-CARD__CHIRALITY-RULE-CLEARS-CHARGED-AND-THETA0__DOMAIN-MAP-DECISION-PENDING`  
Sign-convention v2 addendum (2026-09-02):
`761B-LEPTON-BOUNDARY-SIGN-V2__KINETIC-TERMS-CARRY-THE-CHIRALITY-SIGN__ONE-RULE-TWO-FRAME-REALIZATIONS__SYNTHETIC-CARD-ZERO-FREE-IN-BOTH-SECTORS__ASSEMBLY-STILL-BLOCKED-BY-REGULATOR-AND-PFAFFIAN-ITEMS`  
v2 atlas and origin addendum (2026-09-02):
`761B-NEUTRAL-V2-ATLAS-COMPLETE__ONLY-ZERO-ON-Q-GE-0-IS-THE-ORIGIN__ORIGIN-IS-REQUIRED-ACTIVE-PHYSICS-THREE-LIGHT-SEESAW-MAJORANA-NEUTRINOS__SPECTRAL-GATE-CLOSED-FOR-THE-SYNTHETIC-CARD-UNDER-V2`  
Superseded stop-line addendum (2026-09-03; historical decision code):
`761B-STOP-LINE-FERMION-HALF-CLOSED__PFAFFIAN-PHYSICAL-SPECTRAL-FLOW-ZERO__LEPTON-SECTORS-NEED-NO-REGULATOR__LEPTON-H1-H5-PASS-ON-PREDECLARED-LARGE-W-FAMILY__GAUGE-HALF-OPEN-CONTINUUM-FIRST-DECLARED-H6-AND-NON-ABELIAN-WARD-REMAIN`  
Gauge addendum (2026-09-03):
`761B-GAUGE-ENHANCEMENT-ANGLES-HANDLED__DERIVATIVE-BACKGROUND-PILOT-RUN-WITH-EXACT-FINITE-CUTOFF-COVARIANCE-EQUIVALENCE-PAIRING__ZETA1-LINEAR-UV-TERM-IS-THE-THETA-BLIND-BULK-COUPLING-RENORMALIZATION__SUBTRACTED-RESIDUE-SMALL-POSITIVE__ZETA-H-POSITIVE-AT-PILOT-LEVEL__NIELSEN-FULL-CARD-AND-SECTOR-MATCHING-REMAIN`  
Fermion addendum (2026-09-03):
`761B-ZERO-FIBRE-DROPS-OUT-OF-THE-DENSITY__FERMION-SECTORS-RUN-IN-THE-SAME-DERIVATIVE-BACKGROUND-CONSTRUCTION__COLOURED-SECTORS-ZERO-FREE-UNDER-V2__SHIFT-INVARIANT-CONNECTED-FORM-REQUIRED-FOR-THE-K2-COEFFICIENT__FERMION-ZETA1-SMALL-NEGATIVE-W-INDEPENDENT__NIELSEN-AND-FULL-CARD-REMAIN`  
Gauge re-read addendum (2026-09-03, evening):
`761B-GAUGE-PILOT-RE-READ-IN-THE-CONNECTED-FORM-ON-FOUR-MESHES__ROUTING-ARTEFACT-SHIFTS-THE-TAIL-COEFFICIENT-FROM-MINUS-1.54-TO-MINUS-1.11__ZETA1-G-AT-MU-STAR-MINUS-0.26__ZETA-H-1.72-1.76-POSITIVE-W-INDEPENDENT__BULK-QUARTET-WARD-XI-INDEPENDENCE-EXACT__COEXACT-WENTZELL-TERM-BREAKS-THE-XI-FAMILY__NIELSEN-NOT-ESTABLISHED__OBLIGATION-1-SHARPENED`  
Junction boundary derivation addendum (2026-09-04):
`761B-JUNCTION-BOUNDARY-TERM-DERIVED__A5-TERM-IS-INDUCED-NOT-INDEPENDENT__CONSISTENT-QUARTET-EXACTLY-WARD-INTERTWINED-WITH-THE-FROZEN-GHOST__XI-INDEPENDENCE-EXACT__NIELSEN-ESTABLISHED-FOR-THE-CONSTANT-TWIST-QUARTET__GAUGE-WILSON-RESPONSE-IS-THE-TRANSVERSE-RESPONSE__FROZEN-C-TERM-IS-A-GAUGE-FIXING-ARTEFACT-OF-2-TO-24-PERCENT__CONSISTENT-DERIVATIVE-BACKGROUND-RUN-REMAINS`  
Exact-action addendum (2026-09-04):
`761B-EXACT-LATTICE-QUADRATIC-ACTION-DERIVED-FROM-ONE-GAUGE-INVARIANT-ACTION__POSITION-SPACE-GAUGE-INVARIANCE-EXACT-AT-FINITE-AMPLITUDE__OFF-SHELL-WARD-IDENTITY-IS-S2-PLUS-S1-DELTA2-NOT-S2-D-ZERO__T1-GAMMA2-AT-K0-EQUALS-VPP-OVER-4-AND-EXACTLY-XI-INDEPENDENT__ZETA1-G-SMALL-AND-CONSISTENT-WITH-ZERO-WITHIN-ITS-NIELSEN-AMBIGUITY__ZETA-H-WITHIN-4-PERCENT-OF-TREE__PILOT-VALUES-MINUS-0.26-AND-ZETA-H-1.72-SUPERSEDED__LEADING-ORDER-HIGGS-MASS-DOES-NOT-INVOLVE-ZETA1`
Exact-action correction addendum (2026-09-07):
`761B-EXACT-ACTION-V2__MODE-SPACE-BLOCKS-EQUAL-THE-POSITION-SPACE-ACTION-ORDER-BY-ORDER__FIRST-CERTIFICATE-HESSIAN-NOT-HERMITIAN-AT-O-EPS-K__C1-C3-COMPLETED-ACROSS-THE-BLOCK-PAIR__FOUR-MESH-CONTINUUM-FIRST-RESIDUE-CONVERGED-LIKE-H2__RAW-ZETA1-G-NEGATIVE-AND-NEARLY-GAUGE-INDEPENDENT-AT-THE-CUTOFF__SUBTRACTED-RESIDUE-CARRIES-A-THETA-BLIND-GAUGE-OFFSET-FROM-THE-SHARP-CUTOFF-DIVERGENCE__ZETA-H-1.83-TO-2.00-ACROSS-THE-SAMPLED-GAUGES__NIELSEN-SUM-RULE-UNDECIDABLE-UNDER-A-SHARP-CUTOFF__FIRST-EXACT-ACTION-AND-NIELSEN-RESULTS-SUPERSEDED`

## 1. Hard verdict

The dynamics programme is materially better defined than it was at the start
of Gate 761B.  Several former ambiguities are now exact algebraic or
topological results, and the high-scale Higgs firewall has a precise
sufficient theorem.  Those advances do **not** yet constitute a working
quantum dynamics.

In particular, the present files do not license:

- a complete one-loop Wilson potential;
- an electroweak-breaking minimum;
- a physical or canonically normalized Higgs mass;
- a derived long length/compositeness scale;
- a numerical independent-coefficient RG trajectory; or
- unconditional particle triality for the complete regulated two-edge graph; or
- a compact neutral zero-exclusion theorem for the frozen synthetic Card: the
  nine residual `q`-strips contain genuine double zeros of the neutral
  characteristic on the `theta=pi` boundary (strips 7--9 also on `theta=0`),
  classified as spacelike poles driven by eigenvalue crossings of the
  long-edge lepton junction response; the charged characteristic has
  certified real zeros as well, so the frozen synthetic Card fails the
  no-unexpected-zero spectral gate in both sectors **under the v1 domain-map
  sign**; under the v2 convention (kinetic boundary terms carry the
  chirality sign) every one of these zeros is removed without changing a
  coefficient, and the same Card is zero-free in both sectors at real
  momentum; the v2 interval atlas now certifies the complete punctured
  domain `q >= 0` (compact band, bridge, ultraviolet tail and low-`q`
  strip), and the single remaining zero, the origin, is classified as
  required active physics (three light Majorana neutrinos with `theta^2`
  seesaw masses).  The neutral spectral gate is therefore closed for the
  synthetic Card under v2. The other stop-line items retain open proof
  obligations. In particular, the 2026-09-07 review reopens the lepton
  integrability and all-family H1--H5 assertions: finite-sample maxima and
  finite-cutoff quadratures do not establish them. The conditional
  physical-spectral-flow result does not construct the full relative
  Pfaffian domain or complex eta/CS phase. Gauge pilot results retain
  their finite-cutoff and sampled scope; a uniform renormalized H6 bound
  and consistent full-sector assembly remain necessary.

The correct programme-level statement is therefore

\[
 \boxed{\text{Gate 761B remains closed.}}
\]

The remaining problem is no longer a vague request to “make the dynamics
work.”  It is a finite list of operator, measure, global-phase and uniform-
limit constructions which can fail without any coefficient being fitted.

## 2. Results closed at their stated scope

The word **closed** in this table is deliberately local to the stated scope.
It does not promote a successor theorem into a derivation from the parent
metric bundle and does not imply Gate re-entry.

| item | exact result | scope boundary | primary artifact |
|---|---|---|---|
| generator coordinates and charged realification | the declared standard-trace frames, full coordinate covariance, charged real lift and Wilson-angle conversion pass | this makes a successor fixture executable; the frozen Card's `synthetic` normalization remains opaque | [no-fit coordinate audit](GATE761B_NOFIT_GENERATOR_COORDINATE_AUDIT.md), [sidecar](GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json), [certificate](GATE761B_NOFIT_GENERATOR_COORDINATE_CERTIFICATE.py) |
| Route-H `q=0` rank ledger | generically `(h0,h1)=(9,1)`; at `theta in pi Z`, `(12,4)`; the index is always eight | the scalar residual BV/Haar/collective-coordinate pushforward is not supplied | [q=0 audit](GATE761B_ROUTEH_Q0_RESIDUAL_AND_STABILIZER_AUDIT.md), [certificate](GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py) |
| zero-mode orbit shape | the regular-stratum Jacobian has the invariant shape `C |sin(theta)|^3` and the nonzero exact/ghost spectra pair in the declared finite cochain regulator | the absolute `C`, faithful stabilizer volume and continuous determinant-line pushforward remain open | [q=0 audit](GATE761B_ROUTEH_Q0_RESIDUAL_AND_STABILIZER_AUDIT.md) |
| faithful junction group | the proposed joint quotient splits exactly as `H x Z3`, and the inherited representation descends | admitting the complete topology-general bundle category is a successor choice | [faithful quotient audit](GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md), [certificate](GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_CERTIFICATE.py) |
| four-dimensional endpoint anomaly | the joint gauge--triality Dai--Freed character vanishes on every bundle in that declared `H x Z3` endpoint category | this is an endpoint theorem, not the Pfaffian orientation of the five-dimensional graph | [faithful quotient audit](GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md) |
| flat/liftable Wilson closing | `C_H(y)=exp[-pi(y/L) Gamma_4 Gamma_5]` closes the homogeneous zero-thickness endpoint algebra; it is `1` at the junction and `-1` on far Spin(5) spinors | an actual regulated graph domain and topology-general closing section are absent | [Wilson closing audit](GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_MINIMAL_DATA_AUDIT.md), [certificate](GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_CERTIFICATE.py) |
| Pfaffian bulk parity and conditional pairing reduction | the physical Nambu Real module is the restriction of the quaternionic `Spin(11)` spinor paired with the quaternionic 5D spacetime spinor, not a squared complex determinant; `Omega_6^Spin(BSpin(11))=0` and odd-order `Z3` is two-primary-invisible, so every constructed absolute closed-bulk pure and mixed Real-orientation sign vanishes; abstractly, a completely equivariant Real crossing problem has even complex-type/nontrivial-real-`Z3` crossings and fourfold quaternionic crossings | the pairing lemma requires equivariance of the operator, domain, closing, faces/corners and regulator; the neutral census mixes split-`Z3` charges, so no physical isotypic excision follows.  The exact surviving statement is `w1(Pf)=ind2(B_relative)`; that relative index and the complex eta/CS phase remain uncomputed, and a separate `mu+kappa+r` split is only conditional; an abstract Darboux control exhibits two Lagrangian loops with identical closing/`Z3` control data and opposite Maslov parity, so coarse endpoint and charge data alone do not force the parity (a control statement, not a physical graph-domain ambiguity; [Maslov control audit](GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_AUDIT.md)) | [equivariant pairing audit](GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_AUDIT.md), [mixed Spin(11) audit](GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_AUDIT.md), [Real non-doubling addendum](GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_AUDIT.md), [pure-factor audit](GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_AUDIT.md) |
| neutral bridge and ultraviolet region | the corrected neutral characteristic is now certified zero-free throughout `8<=q<=11` and uniformly for every `q>=11`, for all `theta in [0,pi]` | this is a Euclidean magnitude theorem; Pfaffian phase and Minkowski interpretation remain separate, and nine compact-band strips below `q=8` remain unresolved | [compact-continuation audit](GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_AUDIT.md), [UV certificate result](GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json) |
| neutral origin nullity | the native `24 x 24` bipartite block has rank 18 and nullity six at `(q,theta)=(0,0)`; the doubled `48 x 48` block has rank 36 and nullity twelve | classified under v2 (and identically under v1) as **required active physics**: the theta -> 0 limit of three light active Majorana neutrinos, massless at the unbroken Wilson point, masses `theta^2 |lambda_j|` at leading order (`|lambda_j| = 0.00206, 0.00266, 0.00279` in synthetic units; seesaw scaling forced by Wilson-reflection evenness), poles at `q = i kappa` (Minkowski timelike `p^2 = kappa^2`, real parts certified `<= 2.3e-14`), support on the `nu_L,h` doublet slot completed through the heavy solve by `L_R^0,l` only, normalizable on the compact edges, uniform residue sign on the positive-mass sheet; not a redundancy (light block lifts linearly in `q` with invertible `A_0`), not an unwanted state (no real-`q` zero for `theta != 0`) (v2 origin classification row below) | [neutral IR result](GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_RESULT.json), [certificate](GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_CERTIFICATE.py) |
| neutral low-momentum strip | the origin is the unique zero throughout `0<=q<=0.03`, `0<=theta<=pi`; `det X24(q,0)=q^6 F(q)` with `F` nonzero, while the `q=0` Wilson axis has exact `theta^12` order; the proof uses the exact `S=qA+theta^2 B` factorization plus 448/448 outward-certified Schur boxes | only `0.5990028381347573%` of the compact `0.03<=q<=8` rectangle remains unresolved in 30,246 cells, confined to nine narrow q-components; failed interval cells are unknown rather than zero evidence, and the Pfaffian phase/Minkowski classification remain open | [compact-continuation audit](GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_AUDIT.md), [native third-chart audit](GATE761B_NEUTRAL_NATIVE_THIRD_CHART_AUDIT.md), [two-variable IR audit](GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_AUDIT.md), [punctured-zero audit](GATE761B_NEUTRAL_PUNCTURED_ZERO_STATUS_AUDIT.md) |
| neutral projective determinant pilot | an exact bounded homogeneous `48 x 48` matrix `Khat` has no response denominator and satisfies `det(Khat)=det(E)^(-4) det(X_native)`; among 18 selected whole cells one passed unsplit, and bounded q-subdivision passed the one selected closest-to-ceiling parent in each of strips 1--5; the scalar `det Khat` descends exactly to a polynomial of structural degree at most six in `cos(theta)` (Wilson rank twelve plus the `+1` reflection and `2 pi` multipliers), and the analytic first and second `q` jets propagate through all sixteen midpoint solves of the eight frozen depth-one leaves in strips 6--9 | this selected-cell pilot changes no atlas or coverage.  Deterministic `46+2` and `44+4` Schur blocks fail ordinary matrix-valued `u=sin^2(theta/2)` descent because of signed transitions and `u=0` chart regularity; the scalar depth-one pilot certifies no parent because no whole-leaf pivot is verified, and a quadratic Taylor leaf theorem would need a uniform third-`q`-derivative bound that the reviewed ledger does not contain; the frozen jets instead carry the double-root signature `f f''/f'^2=1/2` with positive values on both sides of a common root, which is touching-zero behaviour rather than dependency loss (next row) | [projective pilot audit](GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_AUDIT.md), [ordinary-`u` obstruction audit](GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_AUDIT.md), [scalar-characteristic pilot audit](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_AUDIT.md), [correlated-`q` jet audit](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_AUDIT.md) |
| neutral residual-strip double zeros | at the exact Wilson endpoint `theta=pi` the native `24 x 24` block is exactly block diagonal and its twin `6 x 6` summand determinant `det A` is enclosed with opposite certified real signs at the frozen `q`-endpoints of every one of the nine residual strips (strips 7--9 also at `theta=0`); with `det B=-+det A` the native determinant carries `det(A)^2`, so each such zero is a double zero with a two-dimensional kernel | the realness lemma is now proved (next row), so the twelve endpoint zeros are unconditional; the Pfaffian orientation remains open | [double-zero audit](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_AUDIT.md), [certificate](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_CERTIFICATE.py), [result](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json) |
| neutral twin-block realness lemma | at both Wilson endpoints the twin block factorizes exactly as `A^T = diag(D_nu, D_ch) x (signed Hermitian pencil)`; the Dirichlet blocks are `Hermitian x real`, the edge responses `W = -D^-1 N` are Hermitian by per-family unimodularity and the second factor is `diag(I,-I)` or the half swap times a Hermitian matrix, so `det A` is real for every `q`; verified as binary64 drift guards at 41 points per strip and 160 global points (worst defects `2e-10`, `8e-13`, `3e-12`) | endpoint angles only; it says nothing about interior Wilson angles | [realness-lemma audit](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_AUDIT.md), [certificate](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_CERTIFICATE.py), [result](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json) |
| Wilson-endpoint zero classification and charged-sector zeros | `det A = -det D_nu det D_ch det(W_nu+K_nu) det S` with `W_nu+K_nu>0` on the whole band, so every endpoint zero is a zero eigenvalue of the Hermitian effective junction response `S(q)` of the long-edge lepton multiplet (one per family per crossing type: Yukawa-dressed low `q`, pole-adjacent mid `q`, bare high `q`); the bare channel response is negative definite up to `q~6.26`; each zero is a spacelike pole `p^2=-q*^2` of the boundary two-point function with a two-dimensional kernel, normalizable on the compact edges; the charged matching determinant is real by the same factorization and has 9 certified sign-change zeros at `theta=pi` and 8 at `theta=0` in `0.03<=q<=8` | classification `unwanted state`: the frozen synthetic Card fails `T7`-type domain stability in both sectors; whether the long-edge polarization sign convention or the Card data are at fault cannot be decided from frozen data; the Pfaffian orientation remains open | [classification audit](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_AUDIT.md), [certificate](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_CERTIFICATE.py), [result](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json) |
| lepton Wentzell sign anchor | the one-family junction response is `W_R=-(q^2Zs+c-ms)/(qZ(c+ms)+qs)` for a right-handed junction source and `W_L=-1/W_R>0` for a left-handed one (verified against both engines to `1e-4`): the sign of the bulk response is the chirality of the junction source; under the frozen uniform relation `y+pRx=0` the pencil `qZ_J+W_R` is negative at small `q` and tends to `qZ_J-1`, so every Dirac-type channel with a right-handed junction source has a real zero near `q=1/Z_J` for **every positive Card**; the chirality-signed rule (negate the Wentzell coefficient at every right-handed source slot) removes all 44 charged sign changes at five Wilson angles and all three neutral `theta=0` zeros, leaving three `theta=pi` crossings near `q=0.08-0.12` of Yukawa-dressed Dirac type (roots near `lambda_ii/0.78`) | counterfactual diagnostics only: the frozen domain map states that its variational sign is a fixed realization not selected by earlier gates, so adopting the chirality rule is a canon-level decision on the domain map; the three residual `theta=pi` crossings point at the relative sign between the `nu`--`L` Dirac pairing and the kinetic terms in the all-left Nambu frame | [sign-anchor audit](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_AUDIT.md), [certificate](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_CERTIFICATE.py), [result](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_RESULT.json) |
| lepton boundary sign convention v2 | one rule, kinetic-type boundary terms carry the chirality sign of the source in its frame, with two realizations of the same boundary conditions: charged `L/R` frame negates the Wentzell coefficient of every right-handed slot (`y_b+chi_b pR_b x_b=0`); neutral all-left Nambu frame takes the right-handed Darboux pair with `y_b=+epsilon_b psi_L` so every response is positive (`12 x 12` response minimum eigenvalue `0.00702` at three angles); all 21 one-family Card pencils zero- and pole-free; charged kernel pencil has inertia `(6,6)` and gap `>=0.01145` at nine angles, so `det=(-1)^6 det P det(N+X^dagger P^-1 X)` cannot vanish, no sign change on the band or on `0.005<=q<=0.4`; neutral twin pencils `G_nu`, `G_ch`, `S` positive definite along the band at both Wilson endpoints (minima `0.0113/0.0267/0.208` at `pi`, `0.0113/0.967/0.979` at `0`), no direct-summand sign change, Majorana block `det>=0.2006`; interior smallest relative singular margin `6.07e-7` at the band edge `q=7.9` at every one of nine angles, no dips; the response-flipped alternative for the charged frame is rejected (six bridge-dominated `theta=pi` zeros in `0.088<=q<=0.119`) | the frozen synthetic Card is zero-free in both sectors under v2 at real momentum; the neutral interior exclusion and the origin classification were completed the same day (next two rows); not established: Pfaffian orientation and regulator items; v2 is a noncanonical successor convention until adopted at canon level | [v2 convention](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md), [module](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py), [certificate](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_CERTIFICATE.py), [result](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json) |
| neutral v2 zero-exclusion atlas | with v2 installed on the frozen interval machinery (files unedited, loaded by hash), the compact band `[0.03,8] x [0,pi]` is certified zero-free by the frozen Rump test in 48 s (5,872 boxes, 4,984 certified leaves, maximum depth 6 below `64 x 64` seeds, worst `rho 0.97986`), the bridge `[8,11]` in 3 s (1,536 seeds at depth 0), the ultraviolet tail `q >= 8` uniformly by the frozen compactified certificate (1,024 cells, worst `rho 0.091`), and the punctured strip `0 <= q <= 0.03` by the frozen two-variable factorization (cones and 448-cell Schur atlas complete); the v1 fractions were not reused | theorem under v2: the only zero of the neutral characteristic on `q >= 0` is the origin; the v1 atlas's unresolved strips were convention zeros; not established: Pfaffian orientation, regulator, large-`W`; synthetic Card only | [v2 atlas audit](GATE761B_NEUTRAL_V2_ZERO_EXCLUSION_ATLAS_AUDIT.md), [atlas certificate](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_CERTIFICATE.py), [compact](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json), [bridge](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json), [UV](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json), [low-q](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json) |
| neutral origin null-space classification | the origin nullity six (`nu_L,h` rows and columns exactly zero at `q=0` because `N_nu`, `K` and the right-handed `d`-channel denominator all carry a factor `q`; heavy block invertible, `rho 1.84e-12`; light Schur contained in zero) has light pencil `S = qA_0 + theta^2 B_0` with `A_0` complex antisymmetric kinetic-type (pairs the Nambu copies, invertible) and `B_0` complex symmetric Majorana-type (Hermitian part positive definite, eigenvalues `0.00081 .. 0.00182`, identical in v1 and v2); classified under v2 (and identically under v1) as **required active physics**: the theta -> 0 limit of three light active Majorana neutrinos, massless at the unbroken Wilson point, masses `theta^2 |lambda_j|` at leading order (`|lambda_j| = 0.00206, 0.00266, 0.00279` in synthetic units; seesaw scaling forced by Wilson-reflection evenness), poles at `q = i kappa` (Minkowski timelike `p^2 = kappa^2`, real parts certified `<= 2.3e-14`), support on the `nu_L,h` doublet slot completed through the heavy solve by `L_R^0,l` only, normalizable on the compact edges, uniform residue sign on the positive-mass sheet; not a redundancy (light block lifts linearly in `q` with invertible `A_0`), not an unwanted state (no real-`q` zero for `theta != 0`) | leading order only; the Wilson angle as electroweak order parameter is the programme's identification; synthetic Card, no physical neutrino mass claimed | [origin audit](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md), [certificate](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_CERTIFICATE.py), [result](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_RESULT.json) |
| fermion Pfaffian line over the Wilson loop | `Pf Khat = det X24` exactly (`Khat=[[0,X],[-X^T,0]]`, `n=24`); under v2 `det X24(q,theta)` is real (`3.4e-16`), `2 pi`-periodic under the Wilson rotation itself (`5.7e-14`; `U(theta+2pi)=-U(theta)` on the far spinors realizes the closing map's `-1`), positive on `q>0` at every angle (grid plus certified zero-freeness and continuity) and vanishes on `q=0` only at `theta in 2piZ` with even order `12`; hence the mod-2 spectral flow of the physical neutral family around the loop is zero and the physical neutral Pfaffian line is trivial; the charged matching determinant is real, `2pi`-periodic, positive for `q>0`, kernel inertia `(6,6)` with gap `>=0.019`, origin order `6` even; a common Pauli--Villars-type mass shift `0.5..5` keeps all v2 responses and both Wilson-endpoint twin pencils positive | closes the physical spectral-flow term of the reduction `w1(Pf)=SF_C mod 2`; not constructed: the regulated graph domain, face/corner data and eta/CS representative (the regulator term); coloured sectors not run | [Pfaffian-line audit](GATE761B_V2_FERMION_PFAFFIAN_LINE_AUDIT.md), [certificate](GATE761B_V2_FERMION_PFAFFIAN_LINE_CERTIFICATE.py), [result](GATE761B_V2_FERMION_PFAFFIAN_LINE_RESULT.json) |
| common regulator contract, lepton diagnostics (corrected 2026-09-07) | common theta=0 reference and continuum-first prescription remain declared. The independent transcription evaluates 40 integer q values and four angles in the UV and four positive q values at two IR angles. Reported C values and slopes are finite-sample diagnostics; the former 0.0149 tail number is only a sample-envelope extrapolation. Pinned zero-set certificates retain their actual domains. | **NOT_CERTIFIED:** bound the complete response and relevant inverses on continuous domains, derive UV and IR remainder estimates, and compose zero-set domains before asserting absolute integrability or regulator independence. Coloured sectors not evaluated here; gauge obligations retain their own pilot scope. | [regulator contract](GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md), [lepton diagnostic script](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py), [result](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_RESULT.json) |
| large-W lepton response diagnostics (corrected 2026-09-07) | eight finite W points use the predeclared trajectory. H1 is structural in the response formula; H2 samples bare-response positivity; H3 compares sampled Schur responses to a finite W proxy; H4 uses finite differences; H5 samples charged theta=0 inertia and near-origin numerical rank. Separate neutral atlases keep their box domains at selected W. Quadrature covers q<24 at orders 8 and 16, and observed finite-W differences are recorded. | **NOT_CERTIFIED:** complete canonically normalized response passivity, continuous q/theta/W estimates, the actual W limit, derivative remainders, exact all-family zero-mode control, quadrature error and the omitted tail remain open. Non-nested Gauss orders do not supply a rigorous error bound. H6 is not evaluated by these constant-background determinants. The family is a regularity choice, not action-derived; coloured sectors not evaluated here. | [large-W audit](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_AUDIT.md), [diagnostic script](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_CERTIFICATE.py), [result](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_RESULT.json), [family atlas](GATE761B_V2_LARGE_W_FAMILY_NEUTRAL_ATLAS_RESULT.json) |
| gauge enhancement angles under continuum-first | on the frozen continuum endpoint forms `B_s(q,theta)=E_s^T D(q) E_s + P_s` of the free-flat quartet: positive definite for every `q>0` at generic and enhanced angles (no prime at `q>0`); kernel dimension `9 -> 12` in each sector at `theta in piZ`; the three extra eigenvalues obey `(2/3)q^2 <= lambda <= 1.62((2/3)q^2 + (1/6)sin^2 theta)` on `q in [1e-3,0.1]`, `pi-theta in [1e-3,0.3]` (constants measured, `c_q=2/3`, `kappa=1/6` in all sectors); small-`q` slopes of `W_s(q;theta,0)` are `-6.00002` per sector (net `-9.00003`, the `+-9 log q` of the low-`q` audit, from the enhanced reference); the integrated response `(1/8pi^2) int q^3 R_G dq` on nested quadratures (`1.1e-10`) is continuous through `pi Z` (jump `4.7e-8`), even about `pi` (`4e-11`), quadratic near `0` (log-slope `1.9997`), a positive bump peaking at `theta~1.5` | closes obligation 3 of the regulator contract for the free-flat quartet: the joint `q -> 0`, `theta -> piZ` limit is controlled and the stratified residual scalar affects only the measure-zero `q=0` fibre; the integrated response is a continuity test of the declared prescription, not a potential; the non-Abelian Ward identity (obligation 1) remains | [enhancement audit](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_AUDIT.md), [certificate](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_CERTIFICATE.py), [result](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_RESULT.json) |
| gauge derivative-background pilot (`theta(x)=theta_0+eps cos kx`, electroweak block) | the frozen quartet (same mesh, densities, `j`, `z`, Kirchhoff/transverse/one-form maps, compressed `C`) made lattice-gauge covariant with link transporters `U=exp(h ad A5)` for the derivative and the consistent-mass neighbour couplings: bulk covariance exact (`3.7e-16`), flat mass recovered exactly, blocks reassemble the frozen spectra (`5.6e-15`), bulk-carried `theta_0` with untwisted junction spectrally identical to the frozen junction twist in all sectors (`3.6e-15`), Hodge pairing exact on the covariant background (`3.7e-15`); background Feynman gauge Hessian `-D_N D_N - 2 ad F_MN` with `F_mu5 = d_mu A5`, ghosts on the Kirchhoff domain; exact second order in `eps`, continuum-first (pointwise `h^2` extrapolation over `nl in {6,12,18}`, then `d^4p`); `gamma_2(0)` reproduces `V''/4` (`7.9e-03`); raw `zeta_1` at the grid cutoff `p_max=10.7/L`: `theta_0=0.71`: `-0.748`, `theta_0=1.37`: `-0.713`, `W=4W_0`: `-0.747`; the `k`-dependent coefficient decays as `c k^2/p^3` with `c` = `-1.540`, `-1.540` (theta-blind to `1.4e-04`), so the raw value shifts by `-0.078` per unit four-momentum cutoff: the five-dimensional renormalization of the bulk coupling `k_long` through the local `F_mu5^2` term; the `theta`-dependence of `zeta_1` is finite (`+0.035`); subtracting the measured asymptote above the Card's matching scale `mu*=1/L` gives `zeta_1` = `+0.009`, `+0.043` and `zeta_H = zeta_tree + zeta_1` = `2.009`, `2.043` (raw at the grid cutoff: `1.25`, `1.29`) -- **superseded by the connected-form re-read below (`-0.265`, `-0.230`; `zeta_H` `1.72`, `1.76`)** | exact operator-level Slavnov--Taylor content at finite cutoff verified; the only off-shell term is the Yang--Mills insertion `d^2 A5 ~ eps k^2`; integrate-first values drift with the mesh (`0.71`: `-0.701`/`-0.735`/`-0.742`; `1.37`: `-0.660`/`-0.698`/`-0.706`) toward the continuum-first value, confirming clause B for the derivative background; H6 holds at pilot level in either reading (positive, `W`-independent to `0.1%`, finite `theta`-dependence `0.035`); the matching-scale subtraction is a declared scheme and must be applied identically in every sector; not done: Nielsen control beyond `xi=1`, coloured/fermion blocks, Haar normalization of the zero fibre, any Higgs mass or minimum | [pilot audit](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md), [certificate](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py), [result](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_RESULT.json) |
| exact zero fibre `q = 0` and the stratified residual scalar | for the intensive density `V(theta)-V(0) = (1/8pi^2) int q^3 R_G dq` under continuum-first, the ball `|p| <= delta` contributes `O(delta^4 log(1/delta))` uniformly in `theta` (joint-limit theorem: near-kernel eigenvalues `>= (2/3) q^2`); measured on the frozen quartet at `theta in {0.71, 1.37, pi-0.01, 0.01}`: excised contribution `1.9e-13` at `delta = 1e-3`, small-`delta` log-slopes `3.3` to `3.8`; exact-fibre ranks `(9,1) -> (12,4)` recorded, not primed | obligation 2 of the regulator contract is discharged for the potential density: the Haar/collective-coordinate normalization of the rank-changing zero modes is a `theta`-independent constant, `(1/Vol) log(const) -> 0`; it remains a finite-volume partition-function normalization only, which the protocol does not use | [zero-fibre audit](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_AUDIT.md), [certificate](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_CERTIFICATE.py), [result](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_RESULT.json) |
| fermion derivative-background pilot (`theta(x)=theta_0+eps cos kx`, neutral, charged, up, down under v2) | `A_5 = theta(x)/L` on the `(d,s)` doublet of the long edge carried in the bulk, far end untwisted: transcription of the frozen engines at `eps=0` to `7.7e-15`, bulk/far-rotation equivalence `1.2e-15` in every sector; exact second order (Frechet Taylor coefficients of the transfer, exact polynomial extraction of `A_1, A_2`); continuum four-momentum integral, `|p| <= 10.7/L`; curvature check `gamma_2(0) = V''/4` to `2.4e-4`, `3.1e-3`; **shift invariance:** the `|p|`-growing far-end Wentzell pieces give the naive routing a `theta`-blind `O(Lambda^3 k^2)` surface artefact (tail `0.4154 p^2 + 0.02`), removed identically by the connected form `(1/2) sum_n [F(q0,qn)+F(qn,q0)-F(q0,q0)-F(qn,qn)]`, after which the integrand is exactly real (`1.9e-17`) and decays faster than `1/p^3`; raw `zeta_1^F` = `-0.0139` (`theta_0=0.71`), `-0.0093` (`1.37`), per sector `-0.0013/-0.0017/-0.0055/-0.0054`, `W = 4W_0`: `-0.0138`; no fermion linear cutoff term (`a_lin = 2e-5`), subtracted at `mu*`: `-0.0141`, `-0.0095`; combined with the gauge pilot (`xi = 1`, connected re-read): `zeta_H = 2 + zeta_1^G + zeta_1^F` = `1.721`, `1.761` (with the naive gauge values: `1.995`, `2.034`); coloured matching determinants real and positive on `5 x 55` grid points with kernel inertia `(6,6)` and gap `3.6e-3` | the fermion and coloured blocks now run in the same construction and scheme (clause B') as the gauge block; the fermion loops lower the residue by `1e-2`, `W`-independently, with no bulk-coupling renormalization; `zeta_H` positive within `2%` of tree at pilot level; the connected (shift-invariant) form is a scheme requirement for every sector (measured on the gauge pilot at `nl=6`: naive tail `-1.42` vs connected `-0.98` to `-0.75`, raw value shift `-7e-3` but a material change of the subtraction coefficient, so the gauge pilot is re-read in the connected form); coloured sectors zero-free under v2 at grid level (their interval atlas remains); not done: Nielsen control (gauge-sector notion), higher orders in `eps`, `k`, any Higgs mass or minimum | [fermion pilot audit](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md), [certificate](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py), [result](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_RESULT.json) |
| gauge derivative-background pilot re-read: connected form, four meshes, gauge-parameter family | the same frozen-quartet construction with the `k^2` coefficient in the connected form `(1/2) sum_n [F(p0,pn)+F(pn,p0)-F(p0,p0)-F(pn,pn)]`, `nl in {6,12,18,24}`, `xi = 1`: raw `zeta_1^G` = `-0.811` (`theta_0=0.71`), `-0.776` (`1.37`) (naive routing in the same run: `-0.749`, `-0.714`); the `theta`-blind tail is `c k^2/p^3` with `c = -1.112` (`9.6e-5` blind; naive `-1.541`), plateau spread `0.02`; subtracted at `mu* = 1/L`: `-0.265`, `-0.230`; `W = 4W_0`: `-0.8107` vs `-0.8112`; integrate-first `18 -> 24` moves by `0.7%` toward the continuum-first value; curvature check `1.3e-2`, `3.3e-3`; colour block inert (`0`); imaginary part `0`; **gauge-parameter family:** with `H_xi = H_1 + (1/xi-1) G^dag G` and the frozen ghost, the `theta`-dependence of the constant-angle functional is `xi`-independent to `1e-13` for the quartet without the coexact Wentzell term and `xi`-dependent at order one with it (`P^T C P != 0`, rank `10`, `V''` differs `54%` between `xi=1,3` at `nl=24`) | supersedes the naive-routing values `+0.009`, `+0.043`: the sharp-cutoff routing artefact sits in the tail that fixes the clause-B' subtraction; with the fermion pilot `zeta_H = 2 + zeta_1^G + zeta_1^F` = `1.721`, `1.761` -- **superseded on 2026-09-04 by the exact-action row below (`zeta_H` within `4%` of `2`); this Hessian violates the lattice Ward identity at `O(eps k)`** --, positive, `W`-independent, finite `theta`-dependence `0.035`; Nielsen control is **not established**: the bulk quartet plus ghosts is exactly BRST/Ward intertwined on the lattice, the frozen coexact Wentzell term is not, so obligation 1 of the regulator contract is sharpened to that term (a consistent `xi`-family needs the BFV boundary-state sector); the frozen Feynman gauge is the declared prescription; naive two-`xi` run kept as a record | [gauge pilot audit](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md), [certificate](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py), [result](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_RESULT.json), [naive record](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_NAIVE_ROUTING_XI_RESULT.json) |
| gauge-consistent junction boundary structure (derivation of the coexact Wentzell term) | the Card's junction data (normal `F_mu5` action form -> Wentzell shear `z` -> junction boundary states `s` with penalty `1/2 s^T z^-1 s`) act on the connection `A_mu` for every polarization, so the longitudinal `sigma` carries the same boundary states as the transverse polarizations; `a5` has no `F_55` and hence no independent junction term: its coupling is induced through the covariant flux `P sigma - i p a5`; gauge fixing `G = i p Pi sigma - m0^-1 P0^T m1 a5` reproduces the frozen ghost exactly (`G D = -m0^-1 K_gh`, `1.7e-16`); on the frozen electroweak lattice (`nl in {6,12,18}`, four twists, six momenta): `S_inv'' D = 0` to `5e-17`, `xi`-spread of `Gamma(theta)-Gamma(0)` for `xi in {1,3,1/2}` at most `4.8e-12`, physical content of the `(sigma, a5, ghost)` sector = the `14` junction boundary states exactly; the consistent constant-angle response equals the frozen quartet *without* its `C` term to seven digits everywhere, so `R_G = 3/2 W_T + const` (the coexact/ghost bracket is `theta`-independent by the exact Hodge pairing); frozen/consistent response ratio `1.005, 1.024, 1.073, 1.139, 1.19, 1.24` at `p = 0.25 ... 8` (nearly `theta`-independent), indicative integrated response `11%` lower; the `a5` form induced by eliminating the boundary states is negative semidefinite with overlap `-0.69, -0.37, -0.25` on the frozen `+p^2 C` at `nl = 6, 12, 18`; the frozen transverse map is rank deficient by four (Wentzell directions inside the junction algebra) | the last boundary term of the gauge sector is derived, not chosen: it is induced and the frozen `+p^2 C` is a gauge-fixing artefact; Nielsen control is established for the constant-twist quartet and obligation 1 of the regulator contract is closed at that level (exact lattice Ward intertwining with the frozen ghost); the gauge Wilson response is purely transverse; constant-angle gauge results that used `W_C` with `C` carry a `0.5`--`24%` normalization artefact in that piece (structural conclusions unaffected); the kinetic residue `zeta_1^G` must be re-read with the coupled `(sigma, a5)` block on the derivative background; **the attempt (2026-09-04, work in progress) found that the frozen pilot's mode coupling violates the lattice Ward identity at `O(eps k)` (relative residual `5e-2` at `k = 0.1`, linear in `k`; exact at orders `eps^0`, `eps^2`): polarization-diagonal blocks between `p` and `p +- k` and an averaged curvature term; every gauge `zeta_1^G` so far carries this error; the exact lattice quadratic action from `F_l = (d_mu V) V^-1 - a^L + V a^R V^-1` is being built** | [derivation audit](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md), [certificate](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py), [result](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_RESULT.json) |
| exact lattice quadratic action for the gauge sector, and the corrected kinetic residue | the assembled Hessian is replaced by the exact quadratic form of ONE gauge-invariant lattice action built from `h F_{mu5} = (d_mu V)V^-1 + Ad(V)a_mu^R - a_mu^L` with `V = exp(h a5) Vbar` (fluctuation at the left end, as the frozen covariant derivative implies): `F^bg = (d_mu theta/L) M45` exactly, `F^(1) = d_mu a5 + h[a5,F^bg] + P a_mu`, `F^(2) = (h/2)[a5,d_mu a5] + (h^2/2)[a5,[a5,F^bg]] + [a5, U a_mu^R]`; four terms the assembly missed, the `h[a5,F^bg]` piece being required for adjoint covariance of `F^(1)`; **verification:** position-space gauge invariance EXACT at finite amplitude on an x-circle times a y-circle (`S^(1)(delta_1 phi) = 0` to `1.2e-16`; `S^(2)(a,delta_1 phi) + S^(1)(delta_2(a,phi)) = 0` to `2.4e-9` worst over `eps in [0.05,0.6]`, `k in [0.1,1.0]`, perpendicular momentum `0..2.5`), `eps=0` equals the derived consistent quartet to `1.9e-12` and is `xi`-independent to `1.5e-12`, and **T1** (`gamma_2(0) = V''/4` pointwise, forced because a constant angle IS a solution) holds with `xi`-spread `2.0e-13` and `8.1e-7` against `V''/4`; **results** (meshes `{6,12}`, `5x2` quadrature, connected form, continuum-first): raw `zeta_1` `0.757/2.152` (`theta_0=0.71`, `xi=1/3`) and `0.740/2.119` (`1.37`); tail `c` `theta`-blind to five digits (`1.5115`) but `xi`-dependent by a factor `2.95`; subtracted at `mu*`: `+0.014, -0.042` and `-0.003, -0.076` on the two-mesh Richardson tail, but `+0.18` to `+0.21` on the mesh-`12` tail alone -- **the subtraction removes `98%` of the raw value and neither the raw residue (`0.31 -> 0.65 -> 0.76`) nor the tail is converged on two meshes**, so the honest range is `zeta_1^G ~ 0` to `+0.2` and `zeta_H ~ 2.0` to `2.2`; family `W=4W_0` `W`-independent to `0.6%` | **supersedes the pilot's `zeta_1^G = -0.265, -0.230` and `zeta_H = 1.72, 1.76`**, which came from a Hessian violating the lattice Ward identity at `O(eps k)` -- the order that feeds the `O(k^2)` coefficient; the raw residue even changes sign (`+0.76` against `-0.81`). The divergent part is a `theta`-blind, gauge-dependent local counterterm (the 5D `F_mu5^2` coupling); the subtracted residue is under `4%` of tree and is the same size as its own `xi`-spread (`0.057`, `0.073`), so `zeta_1` is consistent with zero within its Nielsen ambiguity. **Physics:** the direction is classically flat, so `V(theta)` is exactly `xi`-independent at EVERY angle (hence T1 is a Ward test, not a physics question) while `zeta_1` is necessarily `xi`-dependent, with `xi d(zeta_1)/dxi` a total `theta`-derivative; since `V''` is itself one-loop, `zeta_1` shifts `m_H^2` only at relative one-loop order, alongside the uncomputed two-loop potential, and the leading-order mass `L^2 V''(theta*)/zeta_tree` is exactly `xi`-independent and does not involve `zeta_1`. Weakest link, quantified: the tail is measured at `h p` between `0.65` and `2.2`, i.e. at or beyond the momentum where the lattice resolves the fifth direction, so `a_lin` drifts strongly with the mesh and no digit of `zeta_1` is quotable without a third mesh and a tail window at smaller `h p`; the validation checks are exact at fixed mesh and unaffected | [exact-action audit](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md), [certificate](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py), [result](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_RESULT.json) |
| exact lattice quadratic action, second certificate (2026-09-07): mode blocks checked against the action, Hermitisation corrected, four-mesh residue | the first certificate's mode-space Hessian completed the curvature bilinears `C1 = (h/2)<phi_F ad a5, d_x a5>` and `C3 = <phi_F ad a5, U R a_x>` within each mode block (`X + X^dag`) instead of across the block pair (`(X^{(n,m)} + X^{(m,n)}^dag)/2`); with `phi_F` odd in the mode shift the `(0, +-1)` blocks were wrong in sign and weight, the Hessian was not Hermitian and missed the action at `O(eps k)` (mode-space against position-space action: `1e-3` to `7e-2` at orders `eps^1, eps^2`; corrected blocks `1e-7`, exactly Hermitian); T1, the `eps = 0` check and the position-space Ward identity were blind to it by construction; the fast sub-block assembly reproduces the first certificate's blocks to `6e-11` in legacy mode and runs `10` to `40` times faster, which is what made the check and the four-mesh run affordable; **results** (80-point quadrature, connected form, continuum-first on the two finest meshes): raw `zeta_1^G` = `-0.365, -0.341` (`theta_0 = 0.71`, `xi = 1, 3`) and `-0.350, -0.332` (`1.37`); tail `c` = `-0.431, -0.695`; subtracted at `mu* = 1/L`: `-0.154, +0.001` and `-0.138, +0.010`; `zeta_H = 2 + zeta_1^G + zeta_1^F` = `+1.832, +1.987` and `+1.853, +2.000`; family point `W = 4 W_0` `W`-independent to `0.1%`; meshes `{6, 12, 18, 24}`, `80`-point quadrature; integrate-first raw values by mesh (`theta_0 = 0.71`, `xi = 1`, `k = 0.1`): `-0.480`, `-0.410`, `-0.388`, `-0.378` | **supersedes the first certificate's `zeta_1^G` tables, tail, subtracted values and the `zeta_H`-within-`4%` statement, and the first Nielsen sum-rule FAIL** (all computed on the non-Hermitian blocks); the action, Ward identity, T1 and the gauge-independence analysis of 2026-09-04 stand; the raw coefficient returns to the sign of the derivative-background pilot; the Nielsen test: the `4 x 2` momentum rule the first-round protocol used is not converged (off by `0.18` in raw `zeta_1^G` at `nl = 6`, reversing the sign of the `xi`-difference; the `5 x 4` rule is within `0.014` of `8 x 8`), so on the `80`-node rule the raw `xi`-difference `zeta_1(xi=3) - zeta_1(xi=1)` is `+0.036` (`nl = 6`), `+0.029` (`nl = 12`) with a `theta`-spread of `0.031`, and the subtracted `xi`-difference is a `theta`-blind constant `+0.182` -> `+0.167` -> `+0.155`/`+0.148` (continuum-first at `theta_0 = 0.71`/`1.37`, raw difference only `+0.025`/`+0.018`): the gauge dependence of the subtracted residue is the gauge dependence of the sharp-cutoff power divergence that the scheme subtracts. Under a sharp four-momentum cutoff the identity acquires a `theta`-blind gauge-dependent constant, so the circle-average criterion is undecidable and its FAIL at every rule and mesh is not evidence against the identity; clause B' must be supplemented by a finite renormalisation condition on the kinetic term before `zeta_1^G` can be quoted across gauges. Weakest links: the continuum extrapolation of the tail (still measured at `h p` of order one on the coarse meshes) and the finite scheme constant of the sharp cutoff | [exact-action v2 audit](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md), [certificate](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py), [result](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_RESULT.json), [Nielsen v2 certificate](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_CERTIFICATE.py), [Nielsen `nl=6`](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_RESULT.json), [Nielsen `nl=12`](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_MESH12_RESULT.json) |
| residual-strip interior at 40 digits | a validated 40-digit transcription of the native block finds every interior minimum of `det X24` over the nine strips strictly positive at seven (strips 7--9) or three (strips 1--6) interior angles; the smallest singular value at the dip scales as `sin^2(theta)` (minimum over angles strip 7: `2.7e-11`, strip 8: `8.7e-13`, strip 9: `3.3e-13`); `det X24` is real to `1e-25` or better | resolved arithmetic, not an interval theorem: interior cells stay uncertified, but strips 7--9 are not zero curves and the complete zero set of the compact band is the twelve Wilson-endpoint points | [interior audit](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_AUDIT.md), [certificate](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_CERTIFICATE.py), [result](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_RESULT.json) |
| flat free common gauge regulator | one representation-resolved finite-element/de Rham regulator contains all gauge directions and the full free quartet; for the displayed generic-stratum pair an exact endpoint Schur/Forman reduction gives the transverse, reduced-coexact and ghost relative-determinant limits at every fixed `q>0` (with pairwise extension while ranks/residual treatment stay fixed), and the resulting continuum determinant has an integrable polynomial-times-`exp(-2qL_H)` ultraviolet tail | the certified meshes `N=1,2,4,8` all retain a nonzero `a_(1,h)/q^2` tail and have divergent integrate-first momentum integrals; no all-finite-`N` theorem is claimed, so the programme must explicitly construct/promote the continuum-first ultraviolet prescription or a common 4D+5D covariant regulator/subtraction, and still prove the non-Abelian Ward identity and stratified residual scalar | [boundary-transfer/UV-order audit](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md), [flat BFV lattice audit](GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_AUDIT.md), [continuum-limit audit](GATE761B_FLAT_BFV_CONTINUUM_LIMIT_AUDIT.md) |
| flat free low-momentum determinant | for every fixed same-nullity pair the continuum Gaussian logarithm is `C+O(q^2)`; an enhanced-over-generic comparison is `9 log(q)+C+O(q^2)` (and the reverse has the opposite sign), so `q^3 |W|` is integrable at the origin; the scalar-dual correction cancels because `h0-h1=8` on both rank types | this is pointwise in fixed Wilson angles and proves neither joint `(q,theta)` uniformity nor Wilson differentiation; the faithful stabilizer/Haar/collective-coordinate BV scalar and determinant-line trivialization remain open | [low-q determinant audit](GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_AUDIT.md), [certificate](GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_CERTIFICATE.py) |
| same-junction Majorana selection | for one high/long pair of bare direct bilinears with neutral coefficients, allowing `M_hh` and the same-pair high--long bridge in any additive charge group also allows `M_ll`; the registered Card has nonzero blocks of all three types | setting the primitive long block to zero gives the exact auxiliary Schur scaling `O(1/(WL))`, but this is not a locality theorem: the current `ell_w~1/W` wall separation collapses in cutoff units, and the required Pati--Salam-compatible Real datum, transfer and triality check have not been constructed | [Majorana support audit](GATE761B_MAJORANA_SUPPORT_SEPARATION_AND_LONG_BLOCK_NO_GO_AUDIT.md), [certificate](GATE761B_MAJORANA_SUPPORT_SEPARATION_CERTIFICATE.py) |
| scalar-free high-wall Majorana boundary | no single order-two Pati--Salam automorphism both preserves the full Standard-Model algebra and admits `N^cN^c`: colour-preserving inner parities leave an extra charged `U(1)`, while charge-conjugating outer parities have `SO(4)` or `USp(4)` fixed algebra and lose colour; a declared SM boundary permits `N^cN^c` and locally preserves triality | the SM boundary is new domain data, and the regular family `Z3` leaves a two-complex-dimensional symmetric tensor space (or two continuous unitary phases), so it does not activate or determine Majorana mass; the following multi-involution theorem also excludes the naive several-parity repair | [boundary-automorphism audit](GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_AUDIT.md), [certificate](GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_CERTIFICATE.py) |
| ordinary multi-parity Pati--Salam corner | for any number of ordinary involutive fixed loci whose literal intersection retains the programme's original `SU(3)_c` and chiral `SU(2)_L`, colour forces `U(1)_(B-L)` to survive and fixed hypercharge then forces `U(1)_R` to survive separately; a bare localized `N^cN^c` remains forbidden wherever `N^c` has a trace and no charged spurion is supplied | more Pati--Salam parities do not derive the SM wall; the scalar-free fork must use an explicitly derived cross-factor diagonal gluing or an enlarged parent with a nonfactorwise fixed locus, and must still select a nonzero discrete Real family datum | [multi-involution audit](GATE761B_PS_MULTI_INVOLUTION_SM_INTERSECTION_NO_GO_AUDIT.md), [certificate](GATE761B_PS_MULTI_INVOLUTION_SM_INTERSECTION_NO_GO_CERTIFICATE.py) |
| enlarged-parent involution screen | no single involution or classified commuting pair in `Spin(10)`, `E6` or `E8` simultaneously gives the exact registered SM algebra, a chiral `N^c` family and scalar-free `N^cN^c`; the embedding-specific `Spin(10)` class retains `U(1)_X`, all-inner physical-embedding `E6` families retain a charged `U(1)_V`, and an outer `E6` action sends `27` to `27bar` | higher-rank exceptional parity families are not classified; the minimal outer/Real `E6` follow-up is now separately falsified below, so it is no longer an outstanding focused completion target | [enlarged-parent screen](GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_AUDIT.md), [certificate](GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_CERTIFICATE.py) |
| minimal `E6` outer/Real corner | the involution-only `Z2` corner misses the SM; the nearest order-four twist gives the faithful SM quotient but one `27` is self-conjugate, contains a mirror quark doublet and lacks `u^c`, `L` and `e^c`; the canonical Nambu carrier is a valid non-doubled Real carrier and its raw family phases are basis-removable | the route supplies neither the registered chiral family nor nonzero Majorana activation or a scale; particle triality is imported and only locally compatible.  Pursuing `E6` now requires a different exact-SM embedding or genuinely index-generating geometry, not a repair of this minimal corner | [minimal `E6` falsification audit](GATE761B_E6_REAL_CORNER_MINIMAL_FALSIFICATION_AUDIT.md), [certificate](GATE761B_E6_REAL_CORNER_MINIMAL_FALSIFICATION_CERTIFICATE.py) |
| Wilson-Higgs kinetic residue | the frozen cocharacter has unit-frame norm squared two, is excluded from both endpoint `A_mu` algebras and lies in the kernels of the full relevant normal action forms/shears; the positive long bulk action gives the uniform classical Route-H bound `zeta_H^tree(W)>=2 k_H=2` for the entire preregistered large-`W` family | this supplies the classical action input to H6, not H6 itself; the fully renormalized BRST-invariant two-point residue and the interacting non-Abelian BFV continuum remain open, and the H6 obstruction audit shows that constant-holonomy determinant data cannot identify the renormalized `p^2` coefficient at all (a uniform floor `2` and a collapsing total residue `2W_0/W` agree on every constant background) while a naive `d -> D_A` promotion of the free Hodge/Ward intertwiner fails off shell; see [H6 obstruction audit](GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_AUDIT.md) | [Higgs-residue audit](GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_AUDIT.md), [certificate](GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_CERTIFICATE.py) |

## 3. Conditional theorems whose hypotheses the current Card does not supply

| theorem | what it would establish | missing model-level hypothesis |
|---|---|---|
| graph-Hodge uniqueness | Route H is the unique coefficient-free local Kirchhoff/anti-Kirchhoff domain up to basis equivalence | the parent metric bundle has not derived the two-edge local graph/de Rham premise; see [graph-Hodge audit](GATE761B_GRAPH_HODGE_UNIQUENESS_AUDIT.md) |
| local Ward/heat theorem | every local heat coefficient is Wilson-angle blind, so no divergent local `w^n A5^2` or `w^2 H^dagger H` counterterm occurs | the free-flat continuum-first Gaussian logarithm now has controlled ultraviolet and low-momentum radial tails for fixed tested pairs, while the four certified finite meshes fail in the integrate-first order; joint angle uniformity, a physical residual scalar, explicit regulator promotion (or a common covariant regulator), the background-covariant non-Abelian Ward identity, fermion domains and coherent global transport remain absent; see [common-regulator audit](GATE761B_COMMON_RELATIVE_HEAT_REGULATOR_AND_HIGGS_UV_AUDIT.md), [boundary-transfer/UV-order audit](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md) and [low-q determinant audit](GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_AUDIT.md) |
| uniform high-scale response theorem | `sup_theta |V_W-V_infinity| -> 0`; with differentiated bounds and a positive Higgs residue, the canonical curvature is `O(L^-2)` with no positive power of `w`; the required classical Route-H residue now has the exact uniform bound `zeta_H>=2` | a no-fit candidate coefficient trajectory exists but is not action-derived and still supplies no complete passive responses, convergence estimates or coherent priming; quantum residue control is separate and is now known to be absent from every constant-holonomy determinant (H6 is not derivable from the present data; see [H6 obstruction audit](GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_AUDIT.md)); see [uniform-decoupling audit](GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_AUDIT.md), [candidate-family audit](GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_AUDIT.md), [Higgs-residue audit](GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_AUDIT.md) and [certificate](GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_CERTIFICATE.py) |
| IR priming theorem | a classified finite-order origin zero gives only an integrable logarithmic contribution | the analytic magnitude hypotheses are now supplied by the exact `q^6`, `theta^12` and two-variable factored-strip theorem; the Minkowski pole/residue interpretation is now settled under v2 (origin = three light Majorana neutrinos with `theta^2` seesaw masses, timelike poles; see the origin classification row) and the global neutral complements are closed by the v2 atlas; see [IR priming audit](GATE761B_IR_ZERO_PRIMING_AND_INTENSIVE_POTENTIAL_AUDIT.md) and [two-variable IR audit](GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_AUDIT.md) |
| intensive residual normalization | a finite subexponential residual factor drops pointwise from the infinite-volume potential density | the stratified BV pushforward must be performed first, and the convergence is nonuniform near enhancement points | [IR priming audit](GATE761B_IR_ZERO_PRIMING_AND_INTENSIVE_POTENTIAL_AUDIT.md) |
| exact particle-triality zero ideal | `Delta B=1,2` operators remain absent under RG and thresholds | endpoint and computed local continuous anomalies vanish, as do every constructed absolute closed-bulk pure or mixed Real-orientation class, but the neutral census has both trivial and nontrivial split-`Z3` charges and supplies no physical isotypic excision.  Complete operator/domain/regulator equivariance, the exact relative graph index `w1(Pf)=ind2(B_relative)`, the full complex eta/CS branch and the equivariant threshold map remain uncomputed; a separate `mu+kappa+r` evaluation is only conditional on one non-overcounting gluing theorem, and the abstract Darboux control of the [Maslov control audit](GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_AUDIT.md) shows that closing signs plus a minimal `Z3` action do not force the parity | [equivariant pairing audit](GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_AUDIT.md), [faithful quotient audit](GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md), [mixed Spin(11) audit](GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_AUDIT.md) |

The uniform-response theorem deserves particular care.  It is a genuine
mathematical theorem.  The new
`GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json` extends the one-point Card by one
predeclared, regularity-motivated path and exactly recovers its base point, so
the coefficient-trajectory ledger is no longer absent.  But the path is not
derived from one microscopic action, has not passed H2, H3 or H5 on the
complete responses, and eventually
takes `w` above the Card's fixed `cutoff_times_L`.  Selecting a replacement
trajectory after seeing which one gives the desired Higgs output would still
be matching-by-outcome and would violate the no-fit discipline.

## 4. Neutral zero-exclusion status

The neutral calculation is a live partial atlas, not a global proof.

| region | certified result | unresolved result |
|---|---|---|
| `[0,0.03] x [0,pi]` | **complete punctured-strip theorem**: the only zero is the classified origin; `det X24(q,0)=q^6F(q)` with `F` nonzero | no magnitude zero remains; phase and Minkowski interpretation are separate |
| `[0.03,8] x [0,pi]` | the response-chart continuation certified `0.9933422803878783`; the pole-free native third-chart pass certified 3,520 more cells and added `0.0006676912307739013`, for combined fraction `0.9940099716186522` (`99.40099716186522%`) | fraction `0.005990028381347573` (`0.5990028381347573%`), stored in 30,246 unresolved cells and confined to nine narrow q-components: three near `0.12--0.174` and six near `4.60--7.03`; strip 4 now begins at `q=4.6026318359375`, its q-projection is narrow and its theta-projection is full.  **Addendum 2026-09-02:** all nine strips carry a certified endpoint sign change of the twin-block determinant at `theta=pi` (strips 7--9 also at `theta=0`), i.e. genuine double zeros of the neutral characteristic (realness lemma proved); at 40 digits the interior of every strip is strictly positive, so the complete zero set of the compact band is twelve Wilson-endpoint points |
| `[8,11] x [0,pi]` | **complete zero-exclusion theorem**: all 37,874 former bridge rectangles close under the continuation | none |
| `[11,infinity) x [0,pi]` | **complete uniform zero-exclusion theorem** | none |
| `q=0`, away from the origin | **complete**: the earlier atlas plus the factored small-angle theorem excludes every zero for `0<theta<=pi`; `theta=pi` is separately nonsingular | none on the punctured Wilson line |
| origin | exact nullity six in `X_24`, hence twelve after bipartite doubling; the light Schur block has the certified two-variable form `S=qA+theta^2B`; `det X24` has exact `q^6` order on `theta=0` and `theta^12` order on `q=0`; its source support is algebraically electroweak-doublet rather than pure sterile | classified 2026-09-02 under v2 and v1: required active physics, three light Majorana neutrinos with `theta^2` seesaw masses and timelike poles (see the origin classification row of section 2) |

No certified box contains a zero.  The unresolved boxes are no longer merely
"unknown": the residual-strip double-zero certificate shows that each of the
nine strips contains, at `theta=pi`, a certified sign change of a
direct-summand determinant whose square the native determinant carries, so
each strip contains a genuine double zero on the `theta=pi` boundary, and
strips 7--9 also on `theta=0` (the realness lemma is now proved).  Earlier
sign-change scans could not see these zeros because the native determinant
touches zero without changing sign.  Neither an area percentage nor a sampled
minimum may be substituted for zero exclusion, and a sampled dip may not be
substituted for zero existence: only the endpoint sign changes are certified.
At 40 significant digits every interior minimum of `det X24` over the strips
is strictly positive with the smallest singular value scaling as
`sin^2(theta)`, so the strips are not zero curves; that resolution is
arithmetic, not an interval theorem, and interior cells remain uncertified.

**Sign-convention v2 addendum (2026-09-02).**  Every entry of this table
describes the v1 domain-map sign.  Under the v2 convention the twelve
endpoint zeros are absent: the twin pencils `G_nu`, `G_ch` and `S` are
positive definite along the band at both Wilson endpoints, no direct summand
of the native block changes sign, and the interior smallest singular margin
at nine angles is the band-edge conditioning floor `6.07e-7` at `q=7.9`
with no strip dip.  The v1 atlas fractions are not transferable to v2.  **The
v2 atlas rerun is done** ([v2 atlas audit](GATE761B_NEUTRAL_V2_ZERO_EXCLUSION_ATLAS_AUDIT.md)):
under v2 every region of this table is interval-certified zero-free, the
compact band `[0.03,8] x [0,pi]` completely in 48 s by the frozen core
enclosure, the bridge and ultraviolet tail uniformly, and the low-`q` strip
by the frozen two-variable proof, so the only zero on `q >= 0` is the origin,
now classified as required active physics.

The persisted compact, bridge and infrared results include:

- [two-chart N-pilot result](GATE761A_NEUTRAL_TWO_CHART_N_PILOT_RESULT.json);
- [compact-complement continuation result](GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json);
- [native third-chart result](GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json);
- [projective BFV/Forman pilot result](GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json);
- [ordinary-`u` Schur-descent obstruction result](GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_RESULT.json);
- [finite UV-bridge union result](GATE761A_NEUTRAL_UV_BRIDGE_UNION_RESULT.json);
- [uniform `q>=11` result](GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json); and
- [neutral origin/nullity result](GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_RESULT.json); and
- [neutral `q=0` factored-Schur result](GATE761B_NEUTRAL_IR_FACTORED_SCHUR_RESULT.json); and
- [full low-`q` two-variable result](GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_RESULT.json);
- [scalar-characteristic pilot result](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_RESULT.json);
- [correlated-`q` jet result](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_RESULT.json); and
- [residual-strip double-zero result](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json);
- [twin-block realness lemma result](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json);
- [Wilson-endpoint zero classification result](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json); and
- [residual-strip 40-digit interior result](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_RESULT.json).

## 5. Truly missing constructions

### 5.1 One complete graph operator

The central missing object is a single representation-resolved,
background-covariant operator and domain containing:

- transverse and longitudinal `A_mu`;
- the physical `A5`/Wilson-Higgs and Goldstone directions;
- ghosts, antighosts and the retained `B` field;
- all Wentzell boundary-state components;
- charged, coloured and doubled neutral fermions;
- the Dirac bridges and Majorana contact; and
- the common cap, trace, conormal and junction relations.

The present [full Wentzell/BFV audit](GATE761B_FULL_WENTZELL_BFV_OPERATOR_AUDIT.md),
[flat BFV lattice audit](GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_AUDIT.md),
[continuum-limit audit](GATE761B_FLAT_BFV_CONTINUUM_LIMIT_AUDIT.md) and
[boundary-transfer/UV-order audit](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md)
now give a representation-resolved free/background-flat finite-regulator pass,
the `K=0` physical-`Q` transverse and reduced-coexact continuum limit, and for
the displayed generic pair the relative determinant limit at every fixed
`q>0` (with pairwise extension at fixed ranks/residual treatment).  The
resulting continuum boundary determinant has an integrable large-`q` tail.
They do not yet give
the continuum non-Abelian operator, and the charged/coloured/neutral fermions
still have to share its first-order domain and regulator.

### 5.2 One common regulator and residual measure

The same construction now provides a common finite action regulator, a
mesh-independent **fixed-positive-proper-time** heat limit and an exact
endpoint Schur/Forman route to the free-flat continuum relative determinant
at fixed `q>0`.  Its continuum large-`q` tail is integrable.  However the
four certified meshes leave a nonzero `a_(1,h)/q^2` Wilson-dependent term, so
their unbounded four-momentum integrals fail.  No all-finite-mesh theorem has
been claimed.
At the other radial endpoint, the exact q=0 rank ledger now gives a complete
fixed-angle Gaussian integrability theorem: same-nullity comparisons are
bounded, while an enhanced/generic comparison has only a `+/-9 log q`
threshold.  The remaining q=0 obstruction is therefore the stratified
residual BV/Haar/collective-coordinate scalar, not divergence of
`q^3 W(q)`.
The successor must declare and prove the continuum-first order for the
background-covariant non-Abelian/residual BV problem, or replace it by a
genuinely common four- and five-dimensional covariant regulator/subtraction.
It must also carry the stratified residual BV/Haar/collective-coordinate
pushforward through `theta in pi Z`.  A prime on selected zero eigenvalues is
not that pushforward.

### 5.3 Complete neutral punctured and infrared theorem

Every stored unresolved compact box must be certified or shown to contain a
genuine zero.  The entire `0<=q<=0.03` strip, the two-variable
`S=qA+theta^2B` factorization, the exact `q^6` axis theorem, the complete
`8<=q<=11` bridge and the uniform `q>=11` tail are now closed.  The compact
band is `99.40099716186522%` certified after the pole-free native third chart
closed 3,520 additional cells.  Its exact remainder has area fraction
`0.005990028381347573` and consists of 30,246 cells in nine narrow
q-components; only strip 4's lower endpoint moved, to `4.6026318359375`.
A failed enclosure is not zero evidence.  The first six strips are chiefly
limited by interval dependency, while the last three show native-coordinate
ill-conditioning.  The exact projective construction now supplies a bounded
homogeneous `48 x 48` characteristic `Khat`, with no response denominator and
`det(Khat)=det(E)^(-4)det(X_native)`.  Its bounded pilot tested 18 selected
whole cells: one passed unsplit, and q-subdivision certified the one selected
closest-to-ceiling parent in each of strips 1--5 only.  No atlas or coverage
changed.  The attempted deterministic `46+2`/`44+4` ordinary matrix descent
to `u=sin^2(theta/2)` then failed on signed reflection/`2*pi` transitions and
`u=0` chart regularity.  This is a chart obstruction, not zero evidence; the
determinant transitions have multiplier `+1`.  The exact scalar
descent has now been proved (structural degree-six cap in `cos(theta)`), but
its depth-one pilot certified no parent, and the correlated-`q` second jet
showed the missing datum to be a uniform third-derivative bound.  More
decisively, the frozen jets carry the double-root signature and the
residual-strip double-zero certificate finds certified endpoint sign changes
at `theta=pi` in all nine strips (and at `theta=0` in strips 7--9): the strips
are touching zeros of the characteristic, not dependency losses, so no
refinement of the atlas can close them.  All three follow-ups are
now done: the realness lemma is proved by an exact `D x Hermitian pencil`
factorization, the twelve endpoint zeros are eigenvalue crossings of the
Hermitian junction response of the long-edge lepton multiplet (spacelike
poles, normalizable, `unwanted state`), and 40-digit arithmetic shows strips
7--9 are not zero curves.  The charged matching determinant has certified real
zeros as well.  The synthetic Card therefore fails domain stability in both
sectors.  The sign-anchor audit then shows that the fault is the frozen
uniform Wentzell sign for right-handed junction sources, not the Card's
values: no positive Card can pass under that sign, whereas the
chirality-signed rule clears the charged sector at five angles and the
neutral `theta=0` line, leaving three Yukawa-dressed `theta=pi` crossings that
implicate the `nu`--`L` pairing sign.  The domain-map convention must be
decided before any successor Card is judged.  It is now decided at
successor level: the v2 convention (kinetic boundary terms carry the
chirality sign; charged frame negates right-handed Wentzell coefficients,
neutral all-left frame takes the right-handed Darboux sign `+epsilon`)
settles the `nu`--`L` pairing sign as well, because in the all-left frame
the antisymmetric Yukawa bridge is healthy exactly with same-sign kinetic
blocks; the `theta=pi` line is then zero-free and the frozen synthetic Card
is zero-free in both sectors.  The v2 interval atlas then certifies the
complete punctured domain `q >= 0`, so the neutral spectral gate is closed
for the synthetic Card under v2.
Separately, the origin null space must be identified as required active
physics, a redundancy, or an unwanted state.  This is now done: it is
required active physics, three light active Majorana neutrinos, massless at
the unbroken Wilson point with `theta^2` seesaw masses and timelike poles
([origin audit](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md)).  An unwanted state is a hard
failure; a genuine positive-momentum zero of the neutral characteristic is
the "unexpected zero" the spectral gate forbids, and the classification is done:
spacelike, normalizable, unwanted; the frozen synthetic Card fails that gate
in both the neutral and the charged sector.

### 5.4 Topology-general graph Pfaffian/eta transport

The physical compact Spin(11) Nambu module is now known not to introduce an
independent determinant-squaring copy: its internal and spacetime
quaternionic structures combine to a Real module of the undoubled physical
rank.  On that module `Omega_6^Spin(BSpin(11))=0`, every inherited pure and
mixed degree-six mod-two coefficient is even, and `Z3` cannot contribute a
two-primary sign.  Hence every constructed **absolute closed-bulk** Real
orientation character vanishes, including the non-liftable quotient sectors.
An abstract even-crossing lemma is also certified: a complete equivariant
Real Fredholm problem has even crossings on complex-type and preserved
nontrivial real-`Z3` summands and fourfold crossings on quaternionic summands.
The physical neutral census, however, mixes `s(L)=1` with `s(N^c)=0`, and the
operator, domain, closing, face/corner data and regulator have not been shown
jointly equivariant.  No physical isotypic sector may therefore be excised.
The exact orientation statement remains
`w1(Pf)=ind2(B_relative)`; the frequently proposed split into
`mu_neutral+kappa_neutral+r_neutral` is conditional on a single gluing theorem
that defines the terms and prevents double counting.
The successor still needs the first-order Real/Nambu graph domain on all
admitted bundles, a global Wilson reduction/section, an actual closing
automorphism of that domain, regulator representations and multiplicities,
the faithful-quotient eta/CS quantization class, face/corner tamings and the
six-dimensional **relative** mod-two and complex eta calculations.  Equal
endpoint data do not remove this obligation: under explicitly assumed
control realizations of the closing signs and a minimal `Z3` action, two
abstract Lagrangian loops with identical control data have opposite Maslov
parity.  This is an abstract control statement; it does not exhibit a
physical graph-domain ambiguity, and neither loop may be declared physical
after inspecting the desired sign.
The computed fixed-face continuous anomaly terms vanish, so no continuous
anomaly-cancelling inflow is required at that scope.  This does not select the
parity-odd regulator representative; quantized eta/CS terms and the complete
mapping-torus character remain open.

### 5.5 Candidate large-`W` family, action derivation and Higgs residue

The no-fit successor sidecar now states what is held fixed as `ell_w/L -> 0`
and certifies the induced action-level scaling ledger.  It predeclares
`K_h~s`, `K_hl~sqrt(s)`, cross bridges `~sqrt(s)`, fixed dimensionless
`M_hh`, and fixed `M_ll`; these are regularity choices through continuous
coefficient space, not consequences of support alone.  The model must still
derive or reject this trajectory from the common microscopic action and
verify the complete response hypotheses H1--H5.  The classical action
prerequisite used by H6 now passes: the double-Dirichlet Wilson generator,
full normal-action kernel and fixed positive long bulk coefficient give
`zeta_H^tree(W)>=2`
independently of the short-edge collapse.  H6 itself remains open until the
renormalized BRST-invariant residue has the corresponding uniform lower
bound.  The H6 obstruction audit sharpens this: constant-holonomy
determinant data cannot identify the renormalized derivative coefficient at
all (a uniform floor and a collapsing total residue agree on every constant
background), and the free-flat Hodge/Ward intertwiner does not survive a
naive non-Abelian promotion off shell; the minimum next pilot is a
derivative-background `theta(x)=theta_0+epsilon cos(kx)` calculation with the
full Slavnov--Taylor identities checked at finite cutoff.  The fixed nonzero `M_ll` also leaves an `O(1/L)`
source of lepton-number violation, so the registered family is not a purely
high-defect Majorana story.  For the specific high/long pair whose `M_hh` and
`M_hl` entries are both present, the same-junction no-go proves that no
ordinary neutral additive charge can forbid the bare direct `M_ll` bilinear.
It does not classify charged-spurion insertions, non-Abelian tensors,
holomorphic rules or other family networks.  If a microscopic rule removes
the primitive long block, the auxiliary zero-mode Schur complement scales
exactly as `O(1/(WL))` under the preregistered block powers.  Genuine support
separation is still only a candidate route: because `ell_w~1/W`, the
wall-to-junction distance is not yet shown to grow in cutoff units.  A
fixed-separation locality theorem, the wall transfer and a Pati--Salam-
compatible Real/outer-automorphism or scalar boundary completion with
compensated triality all remain underived.

The boundary-condition-first subtest is now sharper.  A single ordinary
Pati--Salam orbifold involution cannot supply that completion: the inner
colour-preserving cases retain an Abelian charge carried by `N^cN^c`, whereas
the two charge-conjugating `SU(4)` outer involutions have `SO(4)` or `USp(4)`
fixed algebra and do not retain colour `SU(3)`.  Declaring an exactly
Standard-Model high boundary would permit an `N^c` Majorana condition and is
locally compatible with particle triality, but it is not selected by one
Pati--Salam involution.  Moreover the existing regular family `Z3` leaves two
continuous Majorana phases and therefore still does not derive nonzero
activation.  The multi-involution extension has also now failed: intersecting
any number of ordinary Pati--Salam fixed loci while retaining the original
colour and chiral weak factors preserves `B-L` and `T3R` separately.  A
scalar-free target must consequently derive either a cross-factor diagonal
gluing that keeps only hypercharge, or an enlarged parent group with a
nonfactorwise fixed locus; in either case its geometry must also select the
Real family condition.

The enlarged-parent search now has two negative layers.  First, `Spin(10)`,
`E6` and `E8` have no successful single-involution or classified
commuting-pair completion.  Second, the minimal outer/Real `E6` corner has
been explicitly falsified.  Its involution-only version misses the SM; the
nearest `Z4` twist recovers the faithful SM quotient but the restricted `27`
is mirror/self-conjugate and lacks `u^c`, `L` and `e^c`.  A canonical
non-doubled Nambu Real carrier exists, but its raw family phases are removable
by a deck-commuting basis change, while zero and nonzero contacts remain
equally allowed and no scale is selected.  Particle triality is imported and
only locally compatible.  This minimal `E6` route is therefore no longer a
live focused completion target.  Pursuing `E6` would require a different
exact-SM embedding or genuinely index-generating non-involutive geometry
before anomaly/inflow or activation work is warranted.  Higher-rank
exceptional parity families, flux/K3 indices and other non-involutive
constructions were not ruled out.

### 5.6 Potential, scale and RG

Only after the preceding work may the complete Wilson potential be
integrated and its untuned minimum tested.  If it breaks electroweak symmetry
in a healthy open region, the programme must then derive or stabilize `L`,
construct the full spectral threshold Jacobian, match to the independent
light coefficients and run them through every threshold.  The current
[independent-coefficient RG audit](GATE761A_INDEPENDENT_COEFFICIENT_RG_SUCCESSOR_AUDIT.md)
therefore remains `761A-RG-NOT-EVALUABLE`.

## 6. Parent-derived, successor-derived and successor-chosen

These three categories must not be conflated.

| category | present contents |
|---|---|
| parent/inherited kinematics | the Wilson/metric-section interpretation of the electroweak Higgs, the registered gauge representations and embeddings, inherited charge assignments and the frozen numerical Card data |
| derived after choosing the successor | the quotient splitting, residual triality charges, endpoint anomaly cancellation, Route-H `q=0` ranks, flat closing map, coordinate-covariance identities, the uniform classical Wilson-Higgs residue floor and the conditional heat/decoupling theorems |
| still successor-chosen | the two-edge graph premise, Route-H as the physical domain, the cross-factor trace scale, the topology-general bundle category, a cross-factor SM gluing or enlarged parent, Real/Majorana contact data, numerical Majorana and flavour bridges, the now-explicit support-homogeneous large-`W` trajectory, regulator representation and eta/CS class, corner prescription and stabilization of `L` |

The parent metric bundle has not yet forced the complete successor geometry or
these dynamical data.  A result derived inside the declared successor is not
thereby derived from the parent programme.

### 6.1 Cross-factor trace-scale wording correction

The no-fit coordinate sidecar is internally consistent, and choosing its
standard representation traces before examining a Higgs minimum is not a
phenomenological fit.  Nevertheless, its relative normalization between
independent simple factors must **not** be called a discrete choice.
Invariant forms on each simple factor are unique only up to a positive real
scale, so the possible relative scales form a continuous family.

There are only two consistent readings:

1. it is a pure coordinate convention, in which case every action coefficient
   must transform contragrediently and no physical prediction changes; or
2. the frozen numerical coefficients are held fixed, in which case the
   relative trace scale is a continuous UV matching assumption of the
   successor.

The present sidecar takes the second theory-defining role because the frozen
Card did not serialize the compensating normalization data.  It is a natural,
data-free convention, but it is not parent-derived and its no-fit status does
not make it discrete.

## 7. Least-contrived next sequence

1. **Apply the neutral kill test's verdict.**  The entire punctured low-`q`
   strip, the finite bridge and the ultraviolet tail pass, and the compact
   band is `99.40099716186522%` certified, but the residual nine strips
   contain genuine double zeros of the neutral characteristic at
   `theta=pi` (strips 7--9 also at `theta=0`), now proved unconditional,
   classified as spacelike lepton-response crossings, and shown at 40 digits
   not to extend into the interior.  The charged characteristic has
   certified real zeros too.  The stop clause therefore applies to the
   frozen synthetic Card: do not refine the atlas, do not assemble a
   potential on it.  The sign-anchor audit locates the fault in the domain
   map's uniform Wentzell sign for right-handed sources, under which every
   positive Card has tachyonic zeros near `q=1/Z_J`.  Decide the domain-map
   convention (the chirality-signed rule is the free-anchor candidate), then
   settle the `nu`--`L` pairing sign behind the three residual `theta=pi`
   crossings, and only then certify a Card zero-free in both sectors at
   both Wilson endpoints and classify the origin null space.
   **Done at successor level (2026-09-02):** the v2 convention fixes the
   sign by the one-family anchors, settles the `nu`--`L` pairing sign in the
   all-left frame, and the frozen synthetic Card is certified zero-free in
   both sectors at real momentum (analytic inertia argument for the charged
   kernel, twin-pencil positivity at both Wilson endpoints).  Both remaining
   items are done: the v2 interval atlas certifies the complete punctured
   domain `q >= 0` and the origin is classified as required active physics
   (three light Majorana neutrinos, `theta^2` seesaw masses).  Step 1 is
   complete for the synthetic Card under v2. **Stop-line correction
   (2026-09-07):** the former fermion-half-closed assertion of 2026-09-03
   is superseded. Lepton absolute integrability and all-family H1--H5 are
   not certified by the finite-sample scripts. Boundary spectral-flow
   information does not settle the full relative Pfaffian phase. Potential
   assembly remains blocked by regulator, phase and uniform large-W proof
   obligations in addition to the full physical-sector construction.
2. **Promote the common action-derived graph operator/domain.**  The free flat
   gauge/BFV sector now has one representation-resolved finite regulator and
   a continuum-first Gaussian logarithm with integrable fixed-angle low- and
   high-`q` tails.  The four certified meshes fail in the integrate-first
   order.  Explicitly adopt and prove the continuum-first prescription,
   including its joint-angle and residual treatment, or supply a common
   covariant 4D+5D
   regulator/subtraction, then extend that same source of truth to the
   continuum non-Abelian operator and
   the Real/Majorana fermions, contact regulator, measures and large-`W`
   scaling.  For a pure high-defect Majorana interpretation, test the
   separated-support high wall rather than imposing an unprotected
   shared-junction `M_ll=0`.  Do not create independent repair prescriptions
   for each determinant.  For a scalar-free wall, do not search through more
   ordinary Pati--Salam parities: the multi-involution no-go leaves only a
   derived cross-factor diagonal gluing or a genuinely beyond-class enlarged-
   parent fixed locus.  The minimal reconstructed `E6` Real corner has now
   failed both the chiral-family and activation gates.  Do not repair it by
   fitting a contact: pursue `E6` only if a different exact-SM embedding or
   genuinely index-generating geometry is supplied; otherwise retain the
   Majorana datum as an EFT input or take the Dirac branch.
3. **Close the common Ward regulator and residual pushforward.**  Prove the
   background Ward identity and mixed-order estimates, then transport the
   complete residual determinant line through the stabilizer jump.
4. **Verify H1--H6 on the resulting complete responses.**  Start with the
   predeclared no-fit candidate trajectory and reject it if passivity,
   convergence or the Higgs residue fails; do not alter its powers after
   seeing the result.  This is the model-level high-scale insulation test;
   the abstract theorem has already been proved.  H6 cannot be read from
   constant-holonomy data; it needs the derivative-background pilot of the H6
   obstruction audit.
5. **Complete the global closing and eta calculation.**  Extend the flat
   closing map to every admitted bundle/domain and evaluate the relative
   mod-two and complex eta holonomies in the identical regulator convention.
6. **Assemble the Wilson potential without retuning.**  Test periodicity,
   finiteness, cap/regulator independence and whether its global minimum
   actually breaks the electroweak group.
7. **Only after a pass, derive the scale and RG flow.**  Stabilize `L`, perform
   the threshold match and evolve the genuinely independent light
   coefficients.

This order is deliberately front-loaded with inexpensive falsifiers and
forces several present sidecars to descend from one action.  It avoids the
most serious contrivance risk: choosing a new structural completion only
after learning which choice repairs the previous calculation.

## 8. Naturalness assessment

The present course is not ordinary curve fitting.  The new rank, quotient,
anomaly, closing-map and ultraviolet results are coefficient-free once their
premises are fixed, and no observed Higgs datum or baryon bound was used to
obtain them.

The remaining naturalness risk is architectural rather than numerical.  The
programme currently combines several separately declared successor inputs.
If one local microscopic action or successor geometry forces the graph
domain, invariant forms, bundle category, Real/Majorana datum, regulator and
large-`W` trajectory together, the construction will be substantially less
contrived.  If each gate requires an independently selected sidecar, the
programme will remain a consistent engineered EFT rather than a derivation
from metric-bundle kinematics.

## 9. Exact artifact identifiers

| artifact | SHA-256 |
|---|---|
| [coordinate package](GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json) | `453616DA00700DC44B10BE256D4A9E73B8CEFB906DC27D699E65B9449B6C6A85` |
| [coordinate certificate](GATE761B_NOFIT_GENERATOR_COORDINATE_CERTIFICATE.py) | `A6772EAEE6F9F0FBF4348B4D158301CFCF5D57DC549BA6165D56657C7ABFECB4` |
| [`q=0` ledger certificate](GATE761B_ROUTEH_Q0_RESIDUAL_LEDGER_CERTIFICATE.py) | `0DF4634E198A578DFC86547A85BF3CF9B275F383BDAD86ADBBDCA36A522F48DC` |
| [faithful quotient certificate](GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_CERTIFICATE.py) | `8E891825674C1D0B574B1E6DE794876911BAB6DABBEECCE4728E78775C470F08` |
| [Wilson closing certificate](GATE761B_WILSON_CLOSING_AND_GRAPH_PFAFFIAN_CERTIFICATE.py) | `40E806B48AA9DE12522A55DC758AF9BD7F34D353A6F85ED974C66C2FD88D33B4` |
| [uniform-decoupling certificate](GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_CERTIFICATE.py) | `3EAD0B3ACDBB758350260DD23F9C3ACEA530A5C66E02A787E02B764BC01428A6` |
| [large-`W` candidate sidecar](GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json) | `23FC9EC3EFDFFB0E4B4C2197DFC5A1E497FC40E7515DFC9F0EA9846B27D7A1DC` |
| [large-`W` candidate certificate](GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_CERTIFICATE.py) | `45130490F2A3FC5958B90FEE9FE6B1EB6CE9635081A560741C1236AA0FB7FF1A` |
| [large-`W` candidate audit](GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_AUDIT.md) | `DAA140E5A766E1BCAEA0B6EE406139219D488A619D809A38E9D59B0E72DEBBC6` |
| [IR priming certificate](GATE761B_IR_ZERO_PRIMING_AND_INTENSIVE_POTENTIAL_CERTIFICATE.py) | `0A3E3B5EC483F3CDD64704003747C1A42ABD654F518E83131A99742CD03C34B7` |
| [compact neutral N-pilot result](GATE761A_NEUTRAL_TWO_CHART_N_PILOT_RESULT.json) | `9EA69BF9535D7C0A6AE337ED70E9131EDA35F6DA1C22D9484561065FD7458154` |
| [neutral bridge-union result](GATE761A_NEUTRAL_UV_BRIDGE_UNION_RESULT.json) | `0D45C55CC3EE28DBAB4D336B66E81E01FB24A8DD565166652347E1FD1B003A2F` |
| [neutral `q>=11` result](GATE761A_NEUTRAL_UV_COMPACTIFIED_Q11_CERTIFICATE_RESULT.json) | `7A5C6E9716C406007A168D1E95A70AFF97A55824849A847ECEA55EA3E76997BB` |
| [neutral IR nullity/order result](GATE761B_NEUTRAL_IR_NULLITY_AND_ORDER_RESULT.json) | `6FF55D98225571765D25171015ADF3F135E47BC31EDA262C4436908AEF6463D5` |
| [neutral factored-Schur certificate](GATE761B_NEUTRAL_IR_FACTORED_SCHUR_CERTIFICATE.py) | `A4C555D80FAB978859B3C329CFAA36976B5DBCE9A09C2B9CABDA3E05E4A15E71` |
| [neutral factored-Schur result](GATE761B_NEUTRAL_IR_FACTORED_SCHUR_RESULT.json) | `4A98262B485F5CF42DF72D4ADB63BB8A2631380D45E2CD2A37C44292B1FAFBE2` |
| [neutral punctured-zero status audit](GATE761B_NEUTRAL_PUNCTURED_ZERO_STATUS_AUDIT.md) | `459584F29096E2CE58C1FC3C0D1DC88DD5BC4E17EACB5B5233B40A91545BD405` |
| [neutral two-variable IR certificate](GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_CERTIFICATE.py) | `C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF` |
| [neutral two-variable IR result](GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_RESULT.json) | `552B6C7EBD1911E103C0852665A5E9C71384CAE93837F045B481F1E61EB9CB24` |
| [neutral two-variable IR audit](GATE761B_NEUTRAL_IR_TWO_VARIABLE_FACTORIZATION_AUDIT.md) | `96E880F57A859DFC82369010B946E8AD57B18E201230E231334116825ACAC787` |
| [neutral compact-complement continuation certificate](GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_CERTIFICATE.py) | `0E27CC031886190069C7B17E59827C81AFECCBCD8CC6885978787278F439280A` |
| [neutral compact-complement continuation result](GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json) | `2779B4455DC6FE491BB7913855FE5D11A32646D702215443FA588B5803B011D9` |
| [neutral compact-complement continuation audit](GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_AUDIT.md) | `72D2519E1148D89A8DE3240ED130A58914B74D136C1987F5962079468D902B1D` |
| [neutral native third-chart certificate](GATE761B_NEUTRAL_NATIVE_THIRD_CHART_CERTIFICATE.py) | `919F147D7FF1CD9E5EE066E4A80F88CD03F10E0C1B3D272700E465E0ABFB935A` |
| [neutral native third-chart result](GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json) | `26AFB708AD67E9C5B7FDBD735ADDEF59547CC83F69141487BECE098C8722D30E` |
| [neutral native third-chart audit](GATE761B_NEUTRAL_NATIVE_THIRD_CHART_AUDIT.md) | `625565903A464BC7AEBEFC421647B4D3A189125731A0F102F74992B4C6793434` |
| [neutral projective BFV/Forman pilot certificate](GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_CERTIFICATE.py) | `D6ABBC8E93935502C299A7CB06CB74E5E8D4DF5A7098E6A6E2CA9168B7F0AF38` |
| [neutral projective BFV/Forman pilot result](GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json) | `BC84192576AB8DA4341C24766424884F6F4A2BE2CF417B9B79F8512C09E28DDF` |
| [neutral projective BFV/Forman pilot audit](GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_AUDIT.md) | `B430400A7E73D11A1164B278644654D880156E07276D95231A3AE86216C22019` |
| [neutral projective ordinary-`u` obstruction certificate](GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_CERTIFICATE.py) | `A1707C9F4A07580F0D111370C9302D6E3D4AE1D0308EF917771AE06D6782BE30` |
| [neutral projective ordinary-`u` obstruction result](GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_RESULT.json) | `CC1E2025E8A6F47B4B9F2765B808792D3B932D7B57540B9BFBB7B8858927BBD8` |
| [neutral projective ordinary-`u` obstruction audit](GATE761B_NEUTRAL_PROJECTIVE_SCHUR_U_DESCENT_OBSTRUCTION_AUDIT.md) | `571CD12CD9A332ECDB73299E1B158122BDE07F00D063B91773037681A6778166` |
| [flat BFV lattice certificate](GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_CERTIFICATE.py) | `EAD5B09A745FDC747E034B90615E9E7A296AA3C98EC6416E2BEEA0A30DF0AB1D` |
| [flat BFV lattice audit](GATE761B_REPRESENTATION_RESOLVED_FLAT_BFV_LATTICE_AUDIT.md) | `1EC8888AEA42BC09325AA62963256D29CBFC8CA0D8ECD246E268D1230AF39196` |
| [flat BFV continuum-limit certificate](GATE761B_FLAT_BFV_CONTINUUM_LIMIT_CERTIFICATE.py) | `5D72F9ECFDD1018402EF1120E0354D11CF0FF5BCB7901E10833700497C4D15D0` |
| [flat BFV continuum-limit audit](GATE761B_FLAT_BFV_CONTINUUM_LIMIT_AUDIT.md) | `A70C6EF1F17B45A8CF441CEA312204E599AE50F2F0B2293B379C84F482E9D8C4` |
| [flat BFV boundary-transfer/UV-order certificate](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER_CERTIFICATE.py) | `116ECEF2217DB2BD0C781DBF66FA324CAA429251D04398F452C02506D7FC4D4F` |
| [flat BFV boundary-transfer/UV-order result](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_UV_ORDER_RESULT.json) | `D270BBBC85C1D2C0BBE694B1AC42B64891EF83D40BE899D10537D18647E9D6F1` |
| [flat BFV boundary-transfer/UV-order audit](GATE761B_FLAT_BFV_BOUNDARY_TRANSFER_AND_UV_ORDER_AUDIT.md) | `FD35D49D466E347642B70EC3F800C5F6672D621DCDE07C9A982ED30A90E2DA11` |
| [flat BFV low-q determinant certificate](GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_CERTIFICATE.py) | `890721FC8686FB4AA46C4C3F9D78A81BD29ABDA54FD9E90FC7364FB9472FB206` |
| [flat BFV low-q determinant audit](GATE761B_FLAT_BFV_LOW_Q_RELATIVE_DETERMINANT_AUDIT.md) | `BF003065E5B28B6C13A11F1DE62600902C4D941FE03CF44B899D43F1B315925C` |
| [graph bulk-parity/domain-obstruction certificate](GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_CERTIFICATE.py) | `70FE7B12B53DAA54C4CECF5682BBE588F3A6E9262FE84FD50833C1C6F7EB5446` |
| [graph bulk-parity/domain-obstruction audit](GATE761B_GRAPH_PFAFFIAN_BULK_PARITY_AND_DOMAIN_OBSTRUCTION_AUDIT.md) | `F6DF0CA60AA6EEEE1843D2D2DBDA0CCE49EBB051F0F4F07CF1C7E2C6F567D41F` |
| [mixed degree-six Spin(11) bulk certificate](GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_CERTIFICATE.py) | `EC4703C19B0DB09383F54CC3B503351F062B23A27BCA6765656930A7DC4EF70D` |
| [mixed degree-six Spin(11) bulk audit](GATE761B_MIXED_DEGREE6_SPIN11_BULK_REDUCTION_AUDIT.md) | `20413114754B613312AFFB6EF871FC0DBE5C8EA64F82040473CF70E8F24F430B` |
| [Spin(11) Real/Nambu non-doubling certificate](GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_CERTIFICATE.py) | `CA00C6A478384569B1F4F3A281220807150384371E309BEE3F10378F65BDF623` |
| [Spin(11) Real/Nambu non-doubling audit](GATE761B_SPIN11_REAL_STRUCTURE_AND_NAMBU_NONDOUBLING_AUDIT.md) | `859120CFD7E7CFFCE4AC5C236F5BB2CFAA53E2EE2F450A125FE6FA0A497F1442` |
| [equivariant Real-type Pfaffian input ledger](GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_INPUT_LEDGER.json) | `0AA4B119AD52B0824AD9D880C1FF05E6B980C082D57E1B1590A3FFF3A29B004F` |
| [equivariant Real-type Pfaffian certificate](GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_CERTIFICATE.py) | `8DB8EF254390327080CE3985F0B323A13B6206FDE84A27DF2C13433EFA80A556` |
| [equivariant Real-type Pfaffian audit](GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_AUDIT.md) | `44092F747188A5D2577A7E91D5F5A44A0881891AB8D7F62BB85DDEA40E3A0581` |
| [Majorana support-separation certificate](GATE761B_MAJORANA_SUPPORT_SEPARATION_CERTIFICATE.py) | `323C12292BB87EAC2CEEA552D237F6E2EDC9E540EA3C3AE6884EE70555F72D64` |
| [Majorana support-separation audit](GATE761B_MAJORANA_SUPPORT_SEPARATION_AND_LONG_BLOCK_NO_GO_AUDIT.md) | `9519809C806F298C78C0D38BC750259CC61FC60E77FAA899B78A10FBB6C3CCA9` |
| [Pati--Salam Majorana boundary-automorphism certificate](GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_CERTIFICATE.py) | `F0F2C478302C814B5B38C6175A3E7F6B70F77C71038970FC3539AE7727433D4D` |
| [Pati--Salam Majorana boundary-automorphism audit](GATE761B_PS_MAJORANA_BOUNDARY_AUTOMORPHISM_AUDIT.md) | `8A84555797DF48AEF8C6A9514B5568221599110E57D1A673D3EB1DA0BA23670C` |
| [Pati--Salam multi-involution intersection certificate](GATE761B_PS_MULTI_INVOLUTION_SM_INTERSECTION_NO_GO_CERTIFICATE.py) | `436F8351A7F121A24F5BB6370526D7953F685EAF7A83821286134680C2A5FE64` |
| [Pati--Salam multi-involution intersection audit](GATE761B_PS_MULTI_INVOLUTION_SM_INTERSECTION_NO_GO_AUDIT.md) | `510D51E5814CCE46025E8A76DB40AAA35F15A3E536C9790B64D7F9B92087DC89` |
| [enlarged-parent involution-screen certificate](GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_CERTIFICATE.py) | `7471CBF693A1B474DC67DD95FEBF6B920D432D2AD04D085B2EB2D58EC0B81D3F` |
| [enlarged-parent involution-screen audit](GATE761B_ENLARGED_PARENT_INVOLUTION_SCREEN_AUDIT.md) | `FD4C4674E5619C3AA2462050D74E1F457F1CAF4399D09133E816EC1992CD0BE3` |
| [minimal `E6` Real-corner falsification certificate](GATE761B_E6_REAL_CORNER_MINIMAL_FALSIFICATION_CERTIFICATE.py) | `843E0F364BA47A1E16D077D7EBE13A0180BCE6B4EE5F823B3FEE160F133B2841` |
| [minimal `E6` Real-corner falsification audit](GATE761B_E6_REAL_CORNER_MINIMAL_FALSIFICATION_AUDIT.md) | `CB7380A9CDCD4063B0FD771CF56A28F94CC5F5EC9FA3A48F26E79A186E3BE6AF` |
| [Wilson-Higgs residue lower-bound certificate](GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_CERTIFICATE.py) | `8D2D7C24718EBC1187549CFC6720315F157B342F2487D8FCCFE30478447E4F1F` |
| [Wilson-Higgs residue lower-bound audit](GATE761B_WILSON_HIGGS_RESIDUE_LOWER_BOUND_AUDIT.md) | `C4901B0FC92A0B01DE10566D4B2311495EE3297F86BA87D881EBE2512AAC092A` |
| [H6 off-shell Ward/information obstruction certificate](GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_CERTIFICATE.py) | `118FC9A7C5E746B8F933F57BA87BA09C93C3243F1CFD2FE11AA6DFEE4BAA0D67` |
| [H6 off-shell Ward/information obstruction result](GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_RESULT.json) | `08ED0E3B1D05419574EF37C8EE866AF4935E6CF7D4C499CEB4F65D897C133983` |
| [H6 off-shell Ward/information obstruction audit](GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_AUDIT.md) | `B964144BF7E50E824F4947F3A4AA29DB86E30A4153522F7F84523B3133AE0001` |
| [Maslov abstract-control certificate](GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_CERTIFICATE.py) | `2298752AD28F461961780C8C219A5894900F780CD343BDCF839FBBDB95D26BBF` |
| [Maslov abstract-control result](GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_RESULT.json) | `100BA69985C4CFD5D9BCF118255759215FAD556B9BD0CBCF331A4A1FD42AB7C0` |
| [Maslov abstract-control audit](GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_AUDIT.md) | `91BB04619E5A0F101BDFE8AB049B9EC58E22AC87942F4E09EE764BB2728DAC0E` |
| [neutral scalar-characteristic pilot certificate](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_CERTIFICATE.py) | `2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A` |
| [neutral scalar-characteristic pilot result](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_RESULT.json) | `A3ECBF02CAB328A902646FB731EE92538F24BC9365657B0A2ED5CEDBF7AC8164` |
| [neutral scalar-characteristic pilot audit](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_CHARACTERISTIC_PILOT_AUDIT.md) | `E06A837EF092CA2DFC47C7D58E24E215054608B26D5FD683188710539DB8D448` |
| [neutral correlated-`q` jet certificate](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_CERTIFICATE.py) | `65E25A4FD9A0C0505A10151433A7ACA14447FC2C202D1ADF697CE1E265A7652B` |
| [neutral correlated-`q` jet result](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_RESULT.json) | `6F5AB2375538C75CE8E9BE68720781425AE3C4F527C3B9B26EC18F77056D3DE0` |
| [neutral correlated-`q` jet audit](GATE761B_NEUTRAL_PROJECTIVE_SCALAR_Q_JET_OBSTRUCTION_AUDIT.md) | `90B62B200269E8B1E1A7799D1F70CDDEC861FE306966D9F5234F7025C233506A` |
| [neutral residual-strip double-zero certificate](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_CERTIFICATE.py) | `474F8BECFFA4B3FFD4DDD6F18A2BD112A2E592F5882DD629EF889ADBEBF62763` |
| [neutral residual-strip double-zero result](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_RESULT.json) | `3AE51DAAF287E56EBD57481F04D3549AA910D520C89BB3F8EE831F77DADBA64E` |
| [neutral residual-strip double-zero audit](GATE761B_NEUTRAL_RESIDUAL_STRIP_DOUBLE_ZERO_AUDIT.md) | `B3CD654A9DA3D0DCD2536C6E4DD311E59316B2C5C6DE84ED55E829A617D13499` |
| [neutral twin-block realness lemma certificate](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_CERTIFICATE.py) | `E25A254C979C09807C21A90DDFFF74D91DF20D5E55091A705ED1E7E5E6F06040` |
| [neutral twin-block realness lemma result](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_RESULT.json) | `3552E8AF84041B83D21849E29B0CA324E37020A4F8A625A886314626A67AF601` |
| [neutral twin-block realness lemma audit](GATE761B_NEUTRAL_TWIN_BLOCK_REALNESS_LEMMA_AUDIT.md) | `7280D82D4C5FD7050216655CEA97A0D1B7EA49513B1EAFA786D50A645C7F6220` |
| [Wilson-endpoint zero classification certificate](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_CERTIFICATE.py) | `12768FFF8690CD6DFB1AF968902736371BE54362BB53B65737531F08FB943E4A` |
| [Wilson-endpoint zero classification result](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_RESULT.json) | `6CBC9251F68ACE0A00C6518D06DDFD574DB39E481A314CD99A26CE0F9E462F5F` |
| [Wilson-endpoint zero classification audit](GATE761B_NEUTRAL_WILSON_ENDPOINT_ZERO_CLASSIFICATION_AUDIT.md) | `83957DB5FDE4705ED24D2DE4B5487E667B0F51247276E7CB22C908A743A71EA7` |
| [residual-strip 40-digit interior certificate](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_CERTIFICATE.py) | `294B0985F40A5088369102E88798D7FA07D00C7BC34CEED814D6E41AB64ACE2B` |
| [residual-strip 40-digit interior result](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_RESULT.json) | `CDEA3789FAAC2F99AEC55890340C56C0BB7751357822E93981A51B6E129A816D` |
| [residual-strip 40-digit interior audit](GATE761B_NEUTRAL_RESIDUAL_STRIP_INTERIOR_40DIGIT_AUDIT.md) | `0E397FCF5DB36FD2F0A2C94F52D2F215DDD59BBE217A27F7E45F9540C47119C2` |
| [lepton Wentzell sign-anchor certificate](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_CERTIFICATE.py) | `D6152D8F34D553B14E8C9882D17BF5BF9DBFC974CAEDD8616DDB00964175AF3F` |
| [lepton Wentzell sign-anchor result](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_RESULT.json) | `600AED0C411C5809E3CE28B9D434BDC2ED140B1BF740E1BE210671B937FDD938` |
| [lepton Wentzell sign-anchor audit](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_AUDIT.md) | `B12D947A486B280722451C0B7FCCABE26EF02FDFF4A25828C40C3992AA4129D4` |
| [lepton boundary sign convention v2](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md) | `ED4F9E07E010F71D6BF4B0DC2B8B4FAEFFEB5B7FB325973F9E6D60339506D3C0` |
| [lepton boundary sign convention v2 module](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py) | `4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07` |
| [lepton boundary sign convention v2 certificate](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_CERTIFICATE.py) | `F705BBF1FF71BD38933C3698FA40501DE4BBB21D8FAEB9E34BABEE5B5F87DE7C` |
| [lepton boundary sign convention v2 result](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2_RESULT.json) | `433A3D8D7A39F8B0B79EB022A7CA404967E27638BF7F3FD9344433AF6457D5FE` |
| [v2 neutral interval atlas certificate](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_CERTIFICATE.py) | `31A3BEF1E782B6462A4B03200AFBB9A50ACD9502D5FB014BAE008EE6445A7560` |
| [v2 neutral atlas compact result](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json) | `FD4DDB8C9E6FB410CA69E942FC7C0A0ADA1A7C051FE4370D6F0CCB025319DCF6` |
| [v2 neutral atlas bridge result](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json) | `7DD23417D42B6EF97DD39B91F06975240949C612643943836D00C6ABD58A438A` |
| [v2 neutral UV compactified certificate](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_CERTIFICATE.py) | `5222698B36E6A4D6E363FCCE21B8FCE8A059EF929511C314A27442F3EC712AC6` |
| [v2 neutral UV result](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json) | `A346EAC30270186F894ED607CFD248FA0322AEF91079D68A1399CF50312C3A3E` |
| [v2 neutral low-q two-variable certificate](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_CERTIFICATE.py) | `512B40BB06896D828B98401A86A2FF4BFCBC28CAA530CA1B177DF61F6ECE395C` |
| [v2 neutral low-q result](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json) | `797B1A182770F52A26E29D4C1D0AE2E9A157D0FEBAA4E4F4DA68CF867C5A4EE8` |
| [v2 neutral zero-exclusion atlas audit](GATE761B_NEUTRAL_V2_ZERO_EXCLUSION_ATLAS_AUDIT.md) | `9F5944237CA05F9964F3F49C1673475038F9738AEF5C179AF5251DB848DDEEB1` |
| [neutral origin null-space classification certificate](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_CERTIFICATE.py) | `8719097AEA55AE8DEEB91632C3DCBD09ACE0820C4A5706DC1FB99FB53B82CAE5` |
| [neutral origin null-space classification result](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_RESULT.json) | `F17F3ED11D8A8328354EE466603AEB904855B7B60473AA6CEBDA38F6778A6429` |
| [fermion Pfaffian-line certificate](GATE761B_V2_FERMION_PFAFFIAN_LINE_CERTIFICATE.py) | `17BF1A2937F6E2AFECCBD6201FB266ADD019D5C098B91410950DE853231754C3` |
| [fermion Pfaffian-line result](GATE761B_V2_FERMION_PFAFFIAN_LINE_RESULT.json) | `8BD56745B1ECC14E3329182618505FE2C49084C6F79C8E7C5B52C21146B4A274` |
| [fermion Pfaffian-line audit](GATE761B_V2_FERMION_PFAFFIAN_LINE_AUDIT.md) | `8F53202F3F6B49C07930D519F7DE19DDDC648EBC9F9D210081A90CBD491658E7` |
| [lepton relative-determinant UV/IR contract certificate](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py) | `DA3BB555F38896EAF17BD5E9A4C248E4689CFD707A825C48F925B997FC837529` |
| [lepton relative-determinant UV/IR contract result](GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_RESULT.json) | `C133D740762E3EA0308FC877745320F208EC62C03124358355B136155118E736` |
| [common regulator contract v1](GATE761B_COMMON_REGULATOR_CONTRACT_v1_NONCANONICAL.md) | `010F8C6777B1D91F6137F033ED012A705004B3FBE928BEB4528F54BB010D15B7` |
| [large-W lepton hypotheses certificate](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_CERTIFICATE.py) | `AB0B8885088363BC149B02AE5ABEC299A5450AC0FC327C74FE0EBB83AE77409E` |
| [large-W lepton hypotheses result](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_RESULT.json) | `0E8C5058FA6928CCE68AEA9657605BF9EC0EA127DC2EA487DF78E241A8E4BB60` |
| [large-W lepton hypotheses audit](GATE761B_V2_LARGE_W_FERMION_RESPONSE_HYPOTHESES_AUDIT.md) | `A16F5D8230C58A9CBD3F43EADD7D4455687A74F0E5D7078DA5B2F86B37180DB4` |
| [large-W family neutral atlas certificate](GATE761B_V2_LARGE_W_FAMILY_NEUTRAL_ATLAS_CERTIFICATE.py) | `FA69B9684891779C1B1BC114A965C7AE876618A3745CE8F6C95EB5AEB7FBCFAA` |
| [gauge enhancement-angle joint-limit certificate](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_CERTIFICATE.py) | `79B19C5996B8F230E54C6F54DD862AD41A710A9EA7802DE0F6BB0E5116296FEC` |
| [gauge enhancement-angle joint-limit result](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_RESULT.json) | `F12B2FAFC5653EA3F23097A125DC6ABED922FA520EDC06C420849E7B18FB50E4` |
| [gauge derivative-background pilot certificate](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py) | `4FF82A98C3314C2EEDE8246AB952941A39DB456C22A8A95F60B463EDC8F165B0` (connected form; naive three-mesh version `9A986B5E...`, naive two-`xi` version `5120AD1A...`) |
| [gauge derivative-background pilot result](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_RESULT.json) | `0EE694CA76EF192213E2B855402215C29FBF584C8803BFD2100573F16390A5E7` (connected form; naive three-mesh result `0EC51E6B...`) |
| [gauge derivative-background pilot naive-routing two-`xi` record](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_NAIVE_ROUTING_XI_RESULT.json) | `C8742CF0B1A6F8810C9241BE2B9E265C44ACCE0709F0944E417AF8DA6751415E` |
| [gauge derivative-background pilot audit](GATE761B_GAUGE_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md) | `9A0383066E8C4F0DC98C0F17492CD988E23F3282D5EF0DB3B309AE1D3FB107CF` |
| [gauge enhancement-angle joint-limit audit](GATE761B_GAUGE_ENHANCEMENT_ANGLE_JOINT_LIMIT_AUDIT.md) | `8BE2B49BE2C52191A18A22BCDA406B9024E7D527696E9EE7B1B9407687876B2F` |
| [gauge zero-fibre excision certificate](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_CERTIFICATE.py) | `0D4245E32986840BE305BFDF4D4441C84C1E1DE1078F10D44F375CFD0C23716F` |
| [gauge zero-fibre excision result](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_RESULT.json) | `210C18F3C4D11E8B33E171F8CC0999853AF4916A40A9B1D17A911B72D2A22B20` |
| [gauge zero-fibre excision audit](GATE761B_GAUGE_ZERO_FIBRE_EXCISION_AUDIT.md) | `7AB2BAAC4CCE64E779D4654EAF9B066D08191C73CCA0310773B1B7557B27AA4D` |
| [fermion derivative-background pilot certificate](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py) | `965B3C8995E3E2CB5E2A923ED3EAB058919E0452205B6064A7CDF7E71F8A591D` |
| [fermion derivative-background pilot result](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_RESULT.json) | `A4A911D81D5900D7276478D0CFEE8D838DBE3D8B0767692C21AA9A2E9A75258B` (combined block re-read against the connected gauge result) |
| [fermion derivative-background pilot audit](GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_AUDIT.md) | `619302C753A4470AB2555F9A622E83978550979A4DEE243978F0185F6892A0F8` |
| [gauge-consistent junction boundary derivation certificate](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_CERTIFICATE.py) | `98631CFA658CCEB18978917A1F2B4ADBC9D572767987E258628472646B9FB061` |
| [gauge-consistent junction boundary derivation result](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_RESULT.json) | `DF7CCA9F61C3D4206CE2457C632A4A680528B56E83836460C479312474C058AE` |
| [gauge-consistent junction boundary derivation audit](GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md) | `51C102913309CB437A819D9118BE2F86E238B617618C23F9C17C5582CFCA7C89` |
| [exact lattice quadratic action certificate](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_CERTIFICATE.py) | `1DDC22123E407D9A362468D62C949326C2218AF08FC3B9C10AE28EE02C905D25` |
| [exact lattice quadratic action result](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_RESULT.json) | `9959DB2087EC9AD93F8BC5FA4EB23C73E828768F1E12874E5653A5CA70AC4B5C` |
| [exact lattice quadratic action audit](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_AUDIT.md) | `B0CF31B9DD6AAB2F878E9397867C2073B14A4E9AFF22D837722E5C97D4C46DC2` |
| [exact lattice quadratic action v2 certificate](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_CERTIFICATE.py) | `584B394B05FCC9E0E1D20DEAD7477827701E64594B9D91EB9DF9BFB1E754999E` |
| [exact lattice quadratic action v2 result](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_RESULT.json) | `11C3E6930C37290A09A14FDBBCAA1010D9BF82F36E4CBB26D063BD3AC705E373` |
| [exact lattice quadratic action v2 audit](GATE761B_GAUGE_EXACT_LATTICE_QUADRATIC_ACTION_V2_AUDIT.md) | `6667CFADCC602200B7E97D1B51A58C8E2A3CB80D4FA674AB06A78C7694E629FD` |
| [Nielsen circle sum rule v2 certificate](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_CERTIFICATE.py) | `96E007F3A7162E8222DA51628141B8551ABB4C84435BDA3E4F7C4C458ADEF363` |
| [Nielsen circle sum rule v2 result, `nl=6`](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_RESULT.json) | `143C5B2CE5FBF0B4B4A9D42E091BC1AF51F0E6886D8DCE0CCC97D288FD523C70` |
| [Nielsen circle sum rule v2 result, `nl=12`](GATE761B_GAUGE_NIELSEN_CIRCLE_SUM_RULE_V2_MESH12_RESULT.json) | `D0EC43D0403847120CB54D0006F150F48D16AEDE40EA5BB7BBD192D7F85D49D3` |
| [large-W family neutral atlas result](GATE761B_V2_LARGE_W_FAMILY_NEUTRAL_ATLAS_RESULT.json) | `C691537F29D3EE6B139E360130E96F5244BFC90255D47FF44A58D498BA365B65` |
| [neutral origin null-space classification audit](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md) | `680A4FF4C06E2195E9BDDB04001D71420269F4A28F8BA3C022E06CCF61C759BA` |

This ledger records theorem scope and decision status only.  It changes no
Card coefficient, threshold, physical domain or canonical claim.
