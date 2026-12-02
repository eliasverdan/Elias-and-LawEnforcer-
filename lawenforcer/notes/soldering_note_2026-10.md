# The soldering mechanism as a field theory (9 Oct 2026)

*Exploratory.*
- *Written at the user's request ("try writing the soldering mechanism as a field theory").*
- *It follows the 14-direction note (`../fourteen_directions_2026-10/NOTE.md`, sections A and B3), which left this as
  the open theoretical step.*
- *Sections 0-2 were written before any computation; only the plain-words outcome in section 0 was added after.*
- *Section 3 records the checks.*
  - *Script `soldering_checks.py`, log `soldering_checks_run1_output.txt`.*
  - *A replay diagnostic, `soldering_p7d_diagnostic.py`.*
  - *A post-hoc barrier check, `soldering_logbarrier_posthoc.py`. It is not pre-registered; its question was written
    before it ran.*
  - *Each script has a `*_run1_output.txt` log.*
- *Section 6 (check L, on the two light extras) was added later the same day. Its rule (6.0) was written before
  `light_extras_check.py` ran.*
- *Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*

## 0. In plain words

**The idea.**
- Gravity measures changes of the metric with the DeWitt form.
- At GR's value of its parameter (lambda = -1/2) the form has six plus-type and four minus-type directions.
- Suppose a grand-unified SO(10) is tied to that form by a field (a "soldering"). Then SO(10) might be forced to break
  into exactly the Pati-Salam pieces SO(6) x SO(4): six plus, four minus.

**What this note does.** It writes that down as an actual theory (fields, symmetries, energy) and checks three things:
1. the theory has no ghosts, no charged graviton, and no locking of the internal symmetry to spacetime directions;
2. its ground state is Pati-Salam without tuning;
3. it predicts something an ordinary SO(10) model does not.

**Outcome (added after the run).**
- **It works and is healthy, but only one way:** the soldering may enter only through one combined field.
  - Everything else in it is bookkeeping.
  - Every richer version has ghosts, charged spin-2 fields or tachyons.
- **Gravity contributes one fact, and that fact does real work.**
  - The fact is the six-plus/four-minus split. Three of the minus directions come from time; the fourth is GR's
    wrong-sign conformal mode.
  - It makes the breaking Pati-Salam in every vacuum found: 44 of 44 general, 256 of 256 single-trace.
  - With a barrier term that stops the soldering from degenerating, it is 100 % single-trace and 89 % general.
  - Without gravity's input the figure is 4-10 %.
- **The catch.** Without that barrier, most potentials have no vacuum at all inside gravity's sector.
- **No numbers come out.** Scales and masses stay free, and the proton-decay problem of the 14-direction note is
  unchanged.
- **Check L (section 6): the two extra particles have no reason to be light.**
  - They are heavy colour-charged scalars, not X/Y bosons, and they would rescue proton decay.
  - One of them cannot exist in the soldered theory at all.
  - The other would need a 1-in-90 cancellation.
  - So the route is closed as a source of derived dynamics.

## 1. Question, criteria and expectation (written before computing)

**Question.**
- Is there a ghost-free, Lorentz-invariant field theory in which soldering the SO(10) vector bundle to the bundle of
  metric fluctuations fixes the breaking SO(10) -> Pati-Salam x D-parity?
- What does it predict beyond an ordinary SO(10) model with a 54?

**Criteria.**
- **H (health).**
  - All kinetic terms are positive.
  - There is no charged spin-2 field, and the graviton is SO(10)-neutral.
  - Lorentz symmetry is not broken spontaneously: the internal group is not locked to Lorentz.
- **S (selection).** At lambda = -1/2 the vacua are Pati-Salam x D-symmetric without tuning the breaking pattern.
  Check P7 grades this:

  | grade | interior sector minima that are PS-symmetric |
  |---|---|
  | FORCED | all of them |
  | GENERIC | at least 90 %, and the exceptions are of the single-eigenvalue type that Lemma L3 allows |
  | WINDOW | below 90 % |

  S holds for FORCED or GENERIC.
- **P (prediction).** Consequences that differ from an ordinary SO(10) model with a 54.

**Verdict labels.**

| label | condition |
|---|---|
| HEALTHY-AND-SELECTIVE | H and S |
| HEALTHY-NOT-SELECTIVE | H, not S |
| UNHEALTHY | no version satisfies H |

**Checks** (`soldering_checks.py`, numpy, with scipy from `scripts/_deps` for P7).
- **P1 absorption.** G_{L g L^T} = rho(L)^-T G_g rho(L)^-1, for random Lorentzian g and random L in GL(4).
- **P2 inertia.** The inertia of Phi = sigma G^-1 sigma^T for random sigma, at seven values of lambda.
- **P3 reference potential.** V = k1/4 (tr Phi^2 - 10 a^2)^2 + k2/4 tr(Phi^2 - a^2)^2.
  - Its value at the minima of three sectors.
  - The Hessian spectrum by Pati-Salam block at the (6,4) vacuum.
  - Expected: 24 zero modes; (20',1,1) and (1,3,3) at 2 k2 a^2; singlets at 2 k2 a^2 and 2 k2 a^2 + 20 k1 a^2.
    With k2 = 0 the pattern is not selected.
- **P4 kinetic terms.**
  - The flat metric tr(dPhi dPhi) against the geometric one, tr(Phi^-1 dPhi Phi^-1 dPhi), on the 55 components.
    Expected inertia: (55,0) and (31,24), with the negative space equal to the (6,2,2).
  - The X-type vector mass matrices under each. Expected: 24 positive, and 24 negative.
  - A G-contracted kinetic term for sigma itself. Expected inertia: (60,40).
- **P5 parity dictionary.** Spacetime parity, transported by a vacuum soldering.
- **P6 trace image.**
  - T^T Phi^-1 T = 4(1 + 4 lambda) for random sigma, where T = sigma(g).
  - The joint stabiliser of (Phi0, T0) in so(10). Expected: dimension 18 = so(6) + so(3).
- **P7 random-potential scan.**
  - Potentials: quartic SO(10)-invariant potentials of Phi = 1 + 54.
    - Eleven couplings, each standard normal: p1, p2, p1^2, p3, p1 p2, p1^3, p4, p1 p3, p2^2, p1^2 p2, p1^4, with
      p_k = tr Phi^k.
    - A draw is kept if its quartic part is positive on the unit sphere.
    - 3000 draws, seed 20261009.
  - For each kept potential:
    - (i) all interior local minima in the (6,4) sector and their eigenvalue patterns. 40 starts, L-BFGS-B with sign
      bounds, and an eigenvalue-Hessian check. Also whether the closed-sector infimum is interior.
    - (ii) the pattern of the unconstrained global minimum (40 starts).
  - Single-trace control: the same with the seven multi-trace couplings set to zero. Expected: FORCED, exactly.
  - Baseline, an ordinary traceless 54:
    - couplings of p2, p3, p4, p2^2, standard normal;
    - kept if bounded below on the traceless sphere;
    - 3000 draws, and the pattern of the global minimum.
  - Reliability control: the first 100 kept potentials rerun with 200 starts, with classification disagreements
    reported.
- **P8 redundancy.**
  - The rank of dPhi/dsigma at random sigma. Expected: 55, so the fibre has dimension 45.
  - A Lorentz boost acting on sigma should change Phi by zero.

**Expectation.**

| outcome | probability |
|---|---|
| HEALTHY-AND-SELECTIVE, with the soldering's content reduced to one integer pair, the sector (6,4) | about 65 % |
| HEALTHY-NOT-SELECTIVE | about 25 % |
| UNHEALTHY | about 10 % |

- Predictions expected beyond an ordinary 54:
  - Pati-Salam x D is forced;
  - the first breaking step makes no topological defects;
  - nothing new for proton decay, so the minimal content stays EXCLUDED (section B of the 14-direction note).
- P7 expectations:
  - GENERIC or FORCED, with rare exceptions;
  - the traceless-54 baseline gives PS in 10-40 % of broken cases;
  - the unconstrained 1 + 54 gives PS in under 10 %.

## 2. The field theory (derivation, written before computing)

### 2.1 Fields and symmetries

**Fields.**

| field | what it is |
|---|---|
| g_{mu nu} | Lorentzian metric (with a tetrad for the fermions); SO(10)-neutral |
| A_mu | Spin(10) gauge field |
| psi | three families of left-handed 16 |
| sigma^{A mu nu} = sigma^{A nu mu}, A = 1..10 | the soldering, see below |
| Delta (126, or its (10,1,3) + (10,3,1)) and H (10) | the PS -> SM and electroweak Higgs fields, as in an ordinary SO(10) model; untouched by the soldering |

- The soldering is a linear map from V = Sym^2(T*M) to E, the rank-10 real vector bundle of Spin(10), which carries
  the metric delta.
- It is nondegenerate (det sigma != 0). This is the same postulate as for a tetrad.

**The composite.**
- Phi^{AB} = sigma^{A mu nu} (G_lambda^-1)_{mu nu, kappa tau} sigma^{B kappa tau}, at lambda = -1/2.
- G_lambda(h,k) = g^{mu kappa} g^{nu tau} h_{mu nu} k_{kappa tau} + lambda (g^{mu nu} h_{mu nu}) (g^{kappa tau} k_{kappa tau})
  is the DeWitt form.
- Its inverse is (G_lambda^-1)_{mu nu, kappa tau} = g_{mu(kappa} g_{tau)nu} + lambda' g_{mu nu} g_{kappa tau}, with
  lambda' = -lambda/(1 + 4 lambda). At lambda = -1/2 this gives lambda' = -1/2.
- Phi is a spacetime scalar and an SO(10) tensor in Sym^2(10) = 1 + 54.

**Symmetries.**
- Diffeomorphisms, local Lorentz and Spin(10) gauge transformations.
- The local redundancy sigma -> sigma M(x), with M(x) in O(G_lambda(x)) ~ O(6,4). It leaves Phi unchanged.

### 2.2 Action

- S = integral d^4x sqrt|g| [ (Mbar_Pl^2/2) R - (1/4) F^a F^a + (kinetic terms of the three 16s)
  + (1/2) tr(D_mu Phi D^mu Phi) - V(Phi) + L(Delta, H, Yukawas, Phi-couplings) ].
- Here D_mu Phi = d_mu Phi + [A_mu, Phi], with A_mu an antisymmetric 10 x 10 matrix.
- V is SO(10)-invariant. sigma enters only through Phi. Lemmas L5 and L6 explain why nothing else is allowed.

### 2.3 Lemmas

**L1 Reduction.**
- (a) A change of metric is a change of variables. Since G_{L g L^T} = rho(L)^-T G_g rho(L)^-1, we have
  Phi(L g L^T, sigma) = Phi(g, sigma rho(L)). Checked in P1.
- (b) sigma -> Phi is a submersion from invertible matrices onto the nondegenerate forms of inertia(G).
  - Given dPhi = X, take dsigma = X sigma^-T G / 2.
  - The fibres are orbits of the local group O(G) ~ O(6,4), of dimension 45. Checked in P8.
- (c) Consequences:
  - The sigma field equations are E_sigma = 2 E_Phi sigma G^-1, so they are equivalent to the Phi field equations.
  - The other 45 components carry no dynamics.
  - The stress tensor at fixed sigma equals the one at fixed Phi on shell.
  - So the theory is GR + SO(10) gauge theory + matter + a scalar Phi in 1 + 54, confined to the open sector
    inertia(Phi) = inertia(G).
- (d) Lorentz transformations act on sigma through rho(L), which lies inside the redundancy.
  - So Phi is a Lorentz scalar, and nothing locks SO(10) to Lorentz.
  - The spin-2 parts of sigma are pure redundancy: there is no charged spin-2 field, and the graviton (in g) is
    SO(10)-neutral.

**L2 Inertia (Sylvester).**
- inertia(Phi) = inertia(G_lambda):
  - (6,4) for lambda < -1/4;
  - (7,3) for lambda > -1/4;
  - degenerate at lambda = -1/4, where the theory is undefined.
- The four minus signs are the three shifts h_0i, from the Lorentzian signature, and the conformal mode, whose sign is
  that of 1 + 4 lambda.
- So GR's conformal-factor problem is what gives SO(4) = SU(2)_L x SU(2)_R rather than SO(3). Checked in P2.

**L3 Sector vacua.**
- Set-up:
  - Let V be any SO(10)-invariant polynomial of degree <= 4 that is bounded below: a polynomial in
    p_k = tr Phi^k (k <= 4).
  - In the eigenvalues, dV/dphi_i = P(phi_i), with one cubic P for all i. Its leading coefficient is 4 c4, where c4
    is the coefficient of tr Phi^4.
  - At a local minimum, any eigenvalue value r that occurs at least twice has P'(r) >= 0. To see this, vary
    e_i - e_j inside its eigenspace: every power-sum variation vanishes.
- Consequences in the (6,4) sector:
  - **c4 < 0:** no interior local minimum. Every value occurring twice sits at the middle root, so at most two
    eigenvalues have the other sign. The soldering would degenerate.
  - **c4 > 0:** every repeated value sits at an outer root, r1 < 0 < r3. The interior minima are then
    (6 at r3 | 4 at r1), which is PS, or one of two exceptional patterns with a single eigenvalue at the middle root:
    (5+1 | 4) or (6 | 3+1).
  - **Single-trace potentials (V = tr v(Phi)):** the exceptions are unstable, since P'(r2) < 0 and there is no
    multi-trace term to compensate. So every interior minimum is PS x D.
    - An interior minimum exists exactly when v has wells on both sides of zero.
    - The stabiliser is S(O(6) x O(4)) in SO(10), that is (SU(4) x SU(2)_L x SU(2)_R)/Z2 x D in Spin(10).
- Checked by P3 for the reference potential and P7 for random potentials.

**L4 Spectrum at the PS vacuum Phi0 = diag(a 1_6, -b 1_4).**
- 24 Goldstones (6,2,2), eaten by the X-type vectors, whose mass^2 is proportional to g^2 (a+b)^2.
- (20',1,1) at m^2 = P'(a); (1,3,3) at m^2 = P'(-b); and two singlets.
- The potential's parameters set these masses independently. Checked in P3 and P4.

**L5 Kinetic term.**
- The kinetic term must be built from the internal metric delta: 1/2 tr(D Phi D Phi), which is positive on all 55
  components.
- The soldering's own geometry does not work:
  - The GL(10)-invariant metric tr(Phi^-1 dPhi Phi^-1 dPhi) of GL(10)/O(6,4) is negative on exactly the 24 (6,2,2)
    directions. It would make the X-type vectors tachyonic.
  - A kinetic term for sigma itself has to contract its V-index with a Lorentz-covariant form on V. Every such form
    (the DeWitt family G_lambda) is indefinite. That gives ghosts or, with a Fierz-Pauli structure, charged spin-2
    fields.
- This is Trap 1 again, now localised: gravity's indefinite form may set the sector, but it may not enter a kinetic
  term. Checked in P4.

**L6 Trace image.**
- The metric g is itself an element of V. It is Lorentz-invariant, with G(g,g) = 4(1 + 4 lambda), which is -4 at
  lambda = -1/2.
- Its image T = sigma(g) is a Lorentz-scalar SO(10) vector with T^T Phi^-1 T = 4(1 + 4 lambda) for every sigma.
- In the minimal theory T is pure redundancy: O(6,4) acts transitively on {v : G(v,v) = -4}, which is connected,
  being R^6 x S^3.
- If T were given dynamics of its own:
  - Every PS vacuum would carry |T_-|^2 = b (4 + |T_+|^2 / a) >= 4b, a nonzero (1,2,2) value.
  - That breaks SU(2)_L x SU(2)_R -> SU(2)_V in the same vacuum that breaks SO(10) -> PS. Only a free normalisation
    fixes the ratio of the two scales.
- So the soldering does give a "geometric Higgs", the image of the conformal mode, but it is tied to the PS-breaking
  vev. Checked in P6.

**L7 Defects.**
- Phi -> sign(Phi) = Phi |Phi|^-1 retracts the sector onto the vacuum manifold
  Gr(6,10) = SO(10)/S(O(6) x O(4)). That manifold has pi_1 = Z2 (D-parity strings) and pi_2 = Z2 (monopoles).
- A smooth configuration with nondegenerate soldering maps all of space into the sector, so every winding at infinity
  is trivial.
- So the first breaking step makes no strings and no monopoles: their cores would need det sigma = 0.
- The later step PS -> SM, done by other fields, is unaffected.

**L8 Parity, as a dictionary only.**
- Use the vacuum soldering as a dictionary: V+ -> E+ and V- -> E-.
- Spacetime parity x^i -> -x^i then acts on E as an element of O(6) x O(4) with det +1 on E+ and det -1 on E-.
- That keeps SU(4) and swaps SU(2)_L <-> SU(2)_R: the left-right (P-type) parity.
- In the reduced theory, rho(P) lies inside the redundancy O(6,4). So this is a dictionary, not a consequence.
  Checked in P5.

## 3. Results (run 1, 9 Oct 2026; `soldering_checks.py`, log `soldering_checks_run1_output.txt`, 2230 s)

**Verdict: HEALTHY-AND-SELECTIVE, with selection grade FORCED.**
- The P7d diagnostic (3.2) confirms the grade.
- The post-hoc barrier check (3.3) gives every potential a vacuum. Doing so weakens the selection for general
  potentials to 89 % PS.

### 3.1 Structure checks (P1-P6, P8): all as expected

| check | result |
|---|---|
| P1 absorption | residual 5.4e-13 over 15 cases |
| P2 inertia | (6,4) at lambda = -1, -1/2, -0.3; (7,3) at -0.2, 0, +1/2; at -1/4, G is degenerate, (6,3,1) |
| P3 reference potential | (a) the (6,4), (7,3) and (10,0) minima all have V = 0, so without the soldering nothing chooses between sectors |
| | (b) at the (6,4) vacuum (k1 = 1, k2 = 1/2): 24 zero modes = (6,2,2); (20',1,1) and (1,3,3) at m^2 = 1 = 2 k2 a^2; singlets at 1 and 21 |
| | (c) with k2 = 0: 54 flat directions |
| P4 kinetic terms | (a) the flat metric is (55,0) |
| | (b) the geometric metric is (31,24), and its negative space is exactly the (6,2,2) (overlap 1.000000) |
| | (c) X-type vectors: 24 at +2(a+b)^2 = 12.5 with the flat term; 24 at -2(a+b)^2/(ab) = -8.33 with the geometric term, i.e. tachyonic |
| | (d) a G-contracted sigma kinetic term is (60,40) |
| P5 parity | rho(P) has det +1 on V+ and -1 on V-; transported, it lies in O(6) x O(4) with det -1 on E-, and it swaps su(2)_L and su(2)_R |
| P6 trace image | (a) T^T Phi^-1 T = 4(1 + 4 lambda) to 1e-10, for every sigma, at lambda = -1/2, -0.3, +0.2 |
| | (b) g is Lorentz-invariant in V (all six generators) |
| | (c) the joint stabiliser of (Phi0, T0) has dimension 18 = so(6) + so(3), against 21 for Phi0 alone |
| P8 redundancy | rank 55, so the fibre has dimension 45; the six Lorentz generators change Phi by at most 5e-15 |

### 3.2 The random-potential scan (P7)

**How often the breaking is Pati-Salam:**

| theory | potentials | with a vacuum | PS |
|---|---|---|---|
| soldered, general quartic (P7a) | 488 kept of 3000 draws | 41 have an interior (6,4) minimum | 41 of 41 potentials; 44 of 44 distinct minima |
| soldered, single-trace (P7b) | 1000 | 256 | 256 of 256 |
| same 488 potentials, no soldering (P7a) | 488 | 488 | 21 (4.3 %) |
| ordinary traceless 54 (P7c) | 1189 bounded below of 3000; 727 broken | 1189 | 70 (9.6 % of broken) |

**The other patterns without the soldering.**
- Unconstrained 1 + 54: SO(10)-symmetric (Phi = c 1) 211, {9,1} 195, {8,2} 29, {7,3} 20, {5,5} 12.
- Traceless 54: unbroken 462, {9,1} 506, {8,2} 69, {7,3} 48, {5,5} 34.

**Lemma L3 against the scan.**
- All 153 kept potentials with c4 < 0 have no interior minimum, as L3 says.
- c4 > 0 is necessary but not sufficient: 294 of the 335 with c4 > 0 have no interior minimum either.
- No exceptional pattern, (5+1|4) or (6|3+1), was found in either scan.
- Starts rejected as unconverged or saddles: 14 of 19,520 (P7a).

**Grade FORCED** (pre-registered rule): every interior minimum found is PS.

**Expectation against result.**
- FORCED was expected (GENERIC or FORCED).
- The unconstrained 1 + 54 gives PS in 4.3 %, as expected (under 10 %).
- The traceless 54 gives 9.6 %, just under the expected 10-40 %.
- Not anticipated in section 1: **a vacuum is rare.**
  - Only 41 of 488 general potentials (8 %) and 256 of 1000 single-trace ones (26 %) have one.
  - Of the 41, 22 have a lower energy at the boundary of the sector: their PS vacuum is metastable against
    degenerating the soldering.
  - So for most potentials the field would drive the soldering to degenerate. Section 3.3 follows this up.

**P7d reliability.**
- First 100 kept potentials, rerun with 200 starts.
- The unconstrained global pattern differs in 0.
- The interior-minimum type list differs in 1. The log does not say how, so `soldering_p7d_diagnostic.py` replays the
  same random streams and prints the case.
- **Diagnostic** (log `soldering_p7d_diagnostic_run1_output.txt`).
  - It reproduces the difference exactly: 1 of 100, kept potential #81, c4 = +1.454.
  - The 200-start run finds an interior minimum the 40-start run missed, and it is **PS**:
    values 0.237 (x6) and -0.416 (x4).
  - It is metastable: interior V = -0.8064, boundary V = -0.8195.
  - **The FORCED grade stands.**
  - The vacuum counts are slight undercounts, by about 1 in 100. So of the 488 there may be about five more
    potentials with a (metastable) interior vacuum.

### 3.3 Post-hoc check: a logarithmic barrier (not pre-registered; question written before running)

**Why.**
- Nondegeneracy of sigma acts as a hard wall at det Phi = 0. Its smooth version is a barrier term
  -beta log|det Phi| in V.
- It is a spacetime scalar, because Phi is, and it is SO(10)-invariant. In soldering language it is
  2 log|det sigma| - log|det G|.
- With it the sector always has a vacuum, since V -> +infinity at the boundary and at infinity.

**Question.** With V = (quartic) - log|det Phi| (beta = 1), is the global minimum in the (6,4) sector PS-symmetric?

**Sample (a): single-trace potentials, 1000 draws.**
- Each eigenvalue minimises u = v - log|phi| on its own half-line.
- So the global minimum is PS whenever u has one global minimum on each half-line, which is generic.
- Expectation: 100 %.

**Sample (b): general quartic potentials, 3000 draws with the P7a filter.**
- L3's cubic argument no longer applies: phi P(phi) is now a quartic, so up to four distinct values are possible.
- Expectation: at least 90 % PS.

**Files.** Script `soldering_logbarrier_posthoc.py`, log `soldering_logbarrier_posthoc_run1_output.txt`.

**Results** (run 1, 828 s).

**(a) Single-trace + barrier.**
- All 1000 potentials have a vacuum in the sector, and the global minimum is PS in all 1000. That is 100 %, as
  expected.
- 24 of the 1031 local minima are metastable non-PS splittings: 5+1|4 and 6|3+1 (6 each), 4+2|4 (6), 6|2+2 and
  3+3|4 (3 each).

**(b) General quartic + barrier.**
- All 450 kept potentials have a vacuum.
- The global minimum is PS in 400. That is 88.9 %, just under the expected 90 %.
- The other 50 split one block further:

  | pattern | count | what it breaks |
  |---|---|---|
  | 6\|3+1 | 25 | SU(2)_L x SU(2)_R -> SU(2)_V at the 54 scale |
  | 5+1\|4 | 16 | SU(4) -> Sp(4), losing colour |
  | 4+2\|4 | 4 | loses colour |
  | 6\|2+2 | 4 | both SU(2)s -> U(1)s |
  | 3+3\|4 | 1 | loses colour |

  None of these is viable.
- By the P7 grading this would be WINDOW: below 90 %, and with splittings outside L3's list, which no longer applies
  with the barrier.

**Starts rejected** as unconverged or saddles: 428 of 40,000 in (a), 355 of 18,000 in (b).

**So.**
- The barrier solves the existence problem: every potential now has a vacuum.
- It costs the strict selection for multi-trace potentials: PS in 89 %, not 100 %.
- That is still far above the 4 % without the soldering and the 10 % of an ordinary 54.

## 4. What it means

**The soldering works as a field theory, in one form only.**
- sigma may enter only through the Lorentz-scalar composite Phi.
  - Then 45 of its 100 components, including every spin-2 part, are pure redundancy (P8).
  - The theory is GR + SO(10) + a 1 + 54 scalar confined to the sector of inertia (6,4) (L1).
- Every way of giving the soldering more life fails:
  - a kinetic term for sigma is indefinite, (60,40), or else describes charged spin-2 fields (P4, L5);
  - the soldering's own geometry, the GL(10)/O(6,4) metric, makes the 24 X-type vectors tachyonic (P4);
  - a dynamical trace image T forces a (1,2,2) value tied to the PS-breaking vev (P6, L6).
- This is Trap 1, localised: gravity's indefinite form may fix the sector, but it may not appear in a kinetic term.

**What gravity supplies: one discrete datum, and it selects.**
- The datum is the sector (6,4): three shifts and the conformal mode (L2).
  - For lambda > -1/4 the same construction gives (7,3), i.e. SO(7) x SO(3).
  - So SU(4) and the left-right SU(2) x SU(2) rest on GR's conformal-factor problem.
- Every vacuum found inside the sector is PS x D:
  - 44 of 44 for general potentials, 256 of 256 single-trace (P7a, P7b);
  - with the barrier, 100 % single-trace and 89 % general (3.3);
  - for comparison, the same potentials without the soldering break to PS in 4 %, and an ordinary 54 in 10 % of its
    broken cases (P7a, P7c).
- **A reading.**
  - SO(10) (internal) and SO(6,4) (gravity's DeWitt symmetry) can share at most S(O(6) x O(4)) = PS x D, and the
    vacuum realises that maximal overlap.
  - In the vacuum the internal metric is, up to a scale on each block, a majorant of the transported DeWitt form.
  - The observer that a majorant needed in the earlier work is here pure redundancy.
- **The cost: the soldering needs the right kind of potential.**
  - Without a barrier, only 8 % of general potentials and 26 % of single-trace ones have a vacuum inside the sector.
  - About half of those vacua are metastable against degenerating the soldering.
  - A barrier term -log|det Phi|, the smooth version of "sigma is nondegenerate", gives every potential a vacuum
    (3.3).

**What it predicts beyond an ordinary SO(10) model with a 54.**
1. PS x D is the only vacuum. Without a barrier, other patterns are absent, not merely disfavoured. With a barrier
   and multi-trace couplings, it is the vacuum in 89 % of cases.
2. No strings or monopoles from the first breaking step (L7). Not observable on its own: the PS -> SM step makes
   monopoles anyway, so inflation must follow the m_R transition in either theory.
3. The pairing of the conformal mode with SU(2)_L x SU(2)_R (L2). This is an interpretation, not an observable.
4. Nothing new for proton decay.
   - The 54's remnants sit at the 54 scale with free masses.
   - So the minimal content stays EXCLUDED, and only the X6 extras reach MARGINAL (14-direction note, B2).

**So:** this is the first healthy piece of bundle-specific dynamics in this search. It fixes the breaking pattern
and nothing else: no number comes out of it.

## 5. Bearing on the search

- **The trilemma holds.**
  - This keeps dynamics and a bundle-specific input, and gives up the separated reading.
  - It is an SO(10) GUT with X/Y vectors, so reading N's exact baryon number is lost. Hyper-K decides between the
    two.
- **Not to re-propose:**
  - a kinetic term for sigma itself;
  - the GL(10)-invariant kinetic term for Phi;
  - T = sigma(g) as a dynamical Higgs without a reason for its scale.
- **Open directions** (none started when this section was written):
  1. a reason for light (15,1,1) and (20',1,1). This is the only route to proton-decay viability, and Hyper-K could
     then test it. Checked in section 6: there is no reason, and the route is CLOSED;
  2. the two-composite theory (Phi, T): electroweak breaking compulsory, scale free;
  3. the standing recommendation, the triplet-content magnitude test Q-Lambda.

## 6. Check L: can the two extras be light? (9 Oct, at the user's request; 6.0 written before computing)

### 6.0 Question, set-up and rule

**Question.**
- The 14-direction check (B2) found the soldered SO(10) viable against proton decay only with two extra scalars near
  m_R: a real (15,1,1) and the 54's real (20',1,1).
- Is there a reason, inside the soldered theory, for both to be that light?

**What the two particles are.**
- Both have spin 0 and carry SU(4) charge only (colour and B-L), with no weak charge:
  - (15,1,1) = a colour octet + colour triplets (leptoquark-type) + a singlet;
  - (20',1,1) = a colour octet + colour sextets (diquark-type).
- They are not the X/Y bosons, and they mediate nothing.
- They only slow the running of the SU(4) coupling. That raises the scale where it meets the SU(2) couplings, and so
  the X/Y masses.

**L1 Requirement.**
- Engine: the B-check engine. `../fourteen_directions_2026-10/so10_unification_check.py` is executed for its
  definitions only.
- Running: two loops. Each extra enters as a step function at its mass, with no threshold corrections.
- Computed: M_U / M_* against the extras' mass,
  - (a) with both extras at a common mass r m_R;
  - (b) with one at m_R and the other varied.
- Output: r_max, where M_U = M_* (the MARGINAL edge).
- Controls: r = 1 reproduces B2 for K2, K2 + X3 and K2 + X6.

**L2 Supply.** Can each be an elementary field of the soldered theory?
- The (20',1,1) is part of Phi.
- A (15,1,1) would need a Lorentz-scalar antisymmetric composite of sigma.
  - Compute the Lorentz-invariant bilinear forms on V. Expected: symmetric 2, antisymmetric 0.
  - So only a field added from outside (a 45 or a 210) can supply it.

**L3 The natural size of the 20' mass.**
- What: the one-loop gauge contribution, when the tree potential is flat along the 20' and the (1,3,3).
  - Coleman-Weinberg, Landau gauge, MS-bar, at mu = M_X.
  - Computed numerically and compared with the analytic values: m^2 = 12 g^2 M_X^2 / (16 pi^2) for the 20', and
    18 g^2 M_X^2 / (16 pi^2) for the (1,3,3).
- Why it is a floor: the log-divergent part of this correction has the form of the ordinary SO(10) quartics. So no
  accidental symmetry can keep the 20' below this size without a cancellation.

**L4 Mechanisms (argument only).**
- an accidental symmetry (pseudo-Goldstone);
- a mass from the PS-breaking vev only;
- supersymmetry;
- the observation that 15 + 20' is the adjoint of SU(6) restricted to SO(6).

**Labels.**

| label | condition |
|---|---|
| NATURAL | both are elementary in the soldered theory, and both are <= r_max m_R with tuning no worse than 1/10 in mass^2 |
| TUNED | both are possible, but at least one needs tuning worse than 1/10 |
| UNSUPPLIED | at least one cannot be elementary in the soldered theory |

- Route: OPEN if NATURAL; otherwise CLOSED as a source of derived dynamics.

**Expectation.**
- (15,1,1) UNSUPPLIED and (20',1,1) TUNED, so the route is CLOSED (about 85 %).
- r_max is about 1-2: both extras must sit essentially at m_R.

### 6.1 Results (run 1; `light_extras_check.py`, log `light_extras_check_run1_output.txt`)

**Verdict: (15,1,1) UNSUPPLIED, (20',1,1) TUNED. Overall UNSUPPLIED; route CLOSED.** This is as expected.

**Controls.**
- r = 1 reproduces B2 exactly: K2 1.3527e15, K2 + X3 3.3181e15, K2 + X5 1.6849e15, K2 + X6 6.1951e15 GeV, with
  relative difference 0.
- Engine hashes: so10_unification_check.py 8a558e39..., pt_engine.py 726a5fa3...

**L1 Requirement.**

| case | r_max | heaviest allowed extra | below M_U by |
|---|---|---|---|
| (a) both at r m_R | 1.57 | 7.1e13 GeV | 71x |
| (b1) 20' at m_R, 15 varied | 4.04 | 1.8e14 GeV (the 15) | 28x |
| (b2) 15 at m_R, 20' varied | 1.95 | 8.8e13 GeV (the 20') | 57x |

- At each edge M_U = 5.06e15 GeV, and tau_p sits at the bound, 2.4e34 yr. With both extras at m_R, tau_p = 5.3e34 yr.
- So both extras must lie within a factor 2-4 of m_R: 30-70 times below the unification scale.

**L2 Supply.**
- The Lorentz-invariant bilinear forms on V are 2 symmetric ones (tr(hk) and tr h tr k) and 0 antisymmetric ones.
- So every quadratic Lorentz-scalar composite of sigma is symmetric (1 + 54). Polynomials in Phi are symmetric too.
- So the soldered theory has no (15,1,1). It must be added from outside, as a 45 or a 210 Higgs.

**L3 Natural size.**
- One-loop gauge masses with a flat tree potential:
  - m_20' = 0.2757 g M_X;
  - m_(1,3,3) = 0.3376 g M_X.
  - Numerical and analytic values agree to 5e-7, and both components of each multiplet agree.
- At the edge (g_U = 0.599, M_U = 5.06e15 GeV): m_20' >= 8.4e14 GeV, against a required value of <= 8.8e13 GeV.
- That is a cancellation of 1 in 90 in mass^2: TUNED.

### 6.2 What it means

**The two particles** are heavy colour-charged scalars, not X/Y bosons. They matter only through the running.

**Neither has a reason to be light in the soldered theory.**
- **The (15,1,1)** cannot exist in it at all (L2). Adding a 45 or a 210 to supply it is an outside choice, and its mass
  is then free.
- **The (20',1,1)** exists, but its natural mass from gauge loops alone is about M_X/6.
  - Bringing it to within 2x of m_R needs a 1-in-90 cancellation.
  - No symmetry can protect it, because the loop correction has the form of the ordinary quartic couplings.
- **The soldered theory's own best case** (the 20' at m_R, nothing added) gives 0.66 M_*, which is excluded.

**L4 Mechanisms (argument).**
- **Pseudo-Goldstone:** the gauge loops break any accidental symmetry, at the size L3 computes.
- **Mass from the PS-breaking vev only:** both would have to be massless above m_R, and the same loops forbid that.
- **Supersymmetry:** it would cancel the loop divergence, but it changes the running and the content, and it is not
  part of this programme.
- **A curiosity.**
  - 15 + 20' is exactly a traceless 6 x 6 real matrix, so(6) + the symmetric part: the shape changes of the
    soldering's positive block.
  - In the healthy theory the 15 part of that block is pure redundancy (L1).
  - Making it physical needs the positive block singled out. That is an observer, and it breaks Lorentz invariance.
  - So the two extras are what an observer-dependent soldering would supply, and that reading is excluded.

**Route verdict (pre-registered): CLOSED.**
- The soldered SO(10) is a healthy theory in which gravity chooses the breaking pattern.
- But its only way of agreeing with proton decay needs a spectrum the bundle does not explain.
- As a source of derived dynamics with predictions, it ends here.
