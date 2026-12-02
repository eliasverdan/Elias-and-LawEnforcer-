# Options for the dynamics after the spectral action: synthesis (13 October 2026)

*Written at the author's request of 13 Oct 2026:*
- *"lets look at what the options are for the dynamics... the spectral action hasn't worked but maybe we have missed
  something to making it work correctly, potentially even on the full y^14 structure. else we will have to think
  about what the gauge bundle could come from.."*

*Sources: three read-only surveys of the record, run in parallel; this note is their synthesis and my assessment. It
is exploratory and not pre-registered.*
- *`working/A_spectral_action.txt`: every spectral-action variant tried, the shared assumptions, the NCG literature,
  and a new lemma.*
- *`working/B_y14.txt`: the Y¹⁴ spectral action, its history, obstructions and untried formulations.*
- *`working/C_gauge_bundle.txt`: the origins of the gauge bundle and the outer-theory screen.*

*Labels follow the surveys: [R] record, [L] literature, [I] inference, [C] computed.*

## 0. Short answer

1. **Nothing was missed in the spectral action.** The failure is overdetermined, by four independent closures:
   - the gauge-kinetic lock (restatement thm:lock, with rem:lockscope);
   - the f₀ lock for any gauge-invariant trace weighting;
   - G4: the a₄ of any Laplace-type operator is one single trace;
   - new: the partner-slope lemma (§1.3).

   The root cause in one line: the spectral action is a single additive trace over the eigenvalues of D. An additive
   functional rewards filling every eigenvalue slot, so it cannot prefer one heavy right-handed neutrino per family
   (the rank-one vacuum). Its two relevant signs are locked to the sign of gravity's Einstein–Hilbert term (f₂) and
   to the gauge kinetic term (f₀).
2. **The full Y¹⁴ structure is not open.**
   - The programme's "Y¹⁴ spectral action" was Tr f(D_Y²/Λ²) for the 14-dimensional (7,7) submersion Dirac
     operator. Every claim made for it fell, each on a recorded date (§2).
   - Every reformulation fails on a record theorem: an adiabatic limit, a compact quotient of the fibre (none exists:
     Morita), a Euclidean (14,0) version, a Krein trace with a majorant, Geometric Unity's independent Spin(7,7)
     connection, and pulling back along the section.
3. **The gauge bundle cannot come from the metric.** Three theorems close every local, natural route, so the bundle
   is either an input (the separated reading) or supplied by a UV theory.
   - The record's UV screen has one internal question to settle first: strict K2 versus K2′ (§3.2).
   - The supersymmetry exclusion holds only under strict K2. The record's own string candidates satisfy only K2′,
     and supersymmetric theories with gauged R-parity satisfy K2′ too.
4. **What works on the record is input.** Any one of these removes the six colour-triplet tachyons that make the
   rank-one vacuum a saddle:
   - D5 as a hard constraint, i.e. the Chamseddine–Connes–Marcolli axiom;
   - a declared double-trace (Li-sign) term;
   - heavy (1,1,3) exchange (Test J, an extension);
   - the W_B holonomy sector (Test S, MARGINAL: the only undecided one).

   Planck-scale boundary data then fix the magnitudes. This is the record's division of labour (dynamics diagnosis
   §4).

## 1. The spectral action (survey A)

### 1.1 What was tried

The survey lists 45 variants (T1–T45) with verdicts and files. Each ends on one of these:
- the lock theorem and its scope (flat; curved and compact for completely monotone cutoffs; flat connections; the
  Lorentzian one-sided class);
- the f₀ lock;
- G4 with prop:shapes;
- the Hessian saddle at the physical hierarchy (six colour-triplet tachyons at −2c₂);
- perturbative no-crossing (the shape coefficient η cannot cross zero through U(8)-invariant dynamics at any order;
  only gauge loops break U(8)); *(30 Oct, spectral-action audit: "at any order" is overstated, as the 28 Oct obstruction audit found (its §0 item 1 and §3 item 5). What holds is that η cannot cross zero towards the Li sign at one loop, given the spectral boundary data; see the blueprint NOTE l.317.)*
- the D5 non-derivation (ADDENDUM_2026-09-23b_D5.md).

### 1.2 The shared assumptions, and whether any is open

Thirteen assumptions were checked (A1–A13): a positive f; a single trace; the asymptotic expansion; Euclidean
signature; the classical action; the fixed CCvS algebra; constant fields; the physical hierarchy; order one not
imposed; three families; static comparison; one f for the kinetic terms; the magnitude ratios.

Each was relaxed by some test and closed, with three exceptions:
- non-perturbative (random-NCG) quantisation is untested, but eigenvalue repulsion favours the spread vacuum, so the
  expected sign is wrong;
- bosonic sectors stay open, but only as model building;
- non-flat backgrounds in broken directions are open, but physically empty for a homogeneous Lorentz-invariant vacuum.

The NCG literature on the brief is all in the record at least at abstract level, and none evades the wall:
- the dilaton action (Chamseddine–Connes 2006);
- entropy and second quantisation (CCvS 2018);
- the one-loop quantised spectral action (van Nuland–van Suijlekom 2022: its counterterms are single traces);
- the action beyond the asymptotic expansion;
- the σ field (Chamseddine–Connes 2012: integrating out σ gives a negative double trace);
- the grand symmetry and twisted triples;
- Boyle–Farnsworth (not a functional);
- Lorentzian and Krein triples;
- the action induced from the anomaly (Andrianov–Lizzi: a completely monotone f, where the lock is a theorem on every
  background); *(30 Oct, spectral-action audit: "every background" means every Riemannian background with gravity and SU(2)_L fields (Test B), and every flat connection class by class, with constant finite fields and the bidoublet off.)*
- a₆ (shape-blind);
- multi-trace functionals;
- Hosotani symmetry breaking.

### 1.3 New: the partner-slope lemma [I/C, unrefereed]

Statement and check:
- **Setting.** Let V = Σₖ g(mₖ), with mₖ the eigenvalues of MM†, and take a rank-one point with stationary m*
  (g′(m*) = 0).
- **Leading order.** A shape deformation switches on new eigenvalues δmₖ ≥ 0, and V changes by g′(0)·Σδmₖ. So the
  six partner directions have mass² ∝ g′(0), the symmetric-phase Majorana mass term.
- **Spectral action.** The coefficient of Tr D_F² is −f₂Λ², so g′(0) < 0 whenever f₂ > 0. That is exactly the sign
  that makes the trace's Einstein–Hilbert term attractive.
- **Truncation check.** In the a₂ + a₄ truncation with any Clebsch weighting c, the shape slope is −(c₂/2)(c−2)² ≤ 0.
- **Exact flat density.** At a trace-stationary radius the shape curvature is −4z·f₂ (checked numerically for four
  sign-changing cutoffs).
- **My check.** I reproduced the leading-order step by hand. Even where g′(0) > 0, an additive functional rewards
  filling more slots at the same m*, so rank one is never the global minimum.
- **Consequences.**
  - The restatement's reading (vii) (elementary gauge fields with declared kinetic terms) does not reopen the wall:
    the lemma uses no kinetic term.
  - The "extra fermion with y₆/y₁₀ < −1" counterexample (SYNTHESIS §4; P4 headline 4) is quartic-only. It fails once
    its own a₂ term is kept.
  - The lemma lives in two scratch scripts; the formulas are in the survey. It still needs a record entry and a
    referee (§4, step 2).

## 2. The full Y¹⁴ structure (survey B)

**History** [R].
- **The operator.** The spin Dirac operator of the O'Neill submersion metric on Met(X), with signature (7,7) and
  Majorana–Weyl content (2,16)+(2̄,16̄). It acted on commutative spinors over Y, with no finite triple (monolith
  l.399–405, l.26774–26872).
- **Signature handling.**
  - v50 (11 Apr 2026) took a Euclidean base with λ > 0, giving (14,0), elliptic and compact SO(10).
  - v66 corrected this to (13,1).
  - v94 used a compactified, Wick- and GHP-rotated vacuum sector, with a Plancherel trace per unit fibre volume.
- **Claims.** Gauge terms, a Higgs equal to the metric section, the scales Λ_det, M₃ and M_X, Starobinsky inflation,
  and UV finiteness.
- **When each fell.**
  - SC249, 15 Jul (the R² coefficient).
  - SC280–282, 16 Jul (no Yang–Mills coefficient from the geometric generators).
  - Gate 529, 9 Aug (the positivity lemma behind Λ_det refuted).
  - Corrections C5 and C7, 7 Sep.
  - The bridge audit, 9 Sep.
  - The spectral rebuild, 10 Sep.
  - The design report, 14 Sep: "decoration; remove".

**Obstructions**, all in the record unless marked:
- O1, non-ellipticity: the (7,7) operator is ultrahyperbolic, and no absolute Lorentzian trace is defined (S3-LOR,
  still open as mathematics, but even a solution reproduces Str M² = −(27/4)R_X).
- O2, the non-compact fibre: infinite heat trace, no discrete spectrum. New [L]: SL(4,ℝ)/SO(1,3) admits no compact
  Clifford–Klein form (Morita, JDG 100 (2015), arXiv:1310.7096).
- O3, Kaluza–Klein isometries: these form gl(4), which gives metric-affine gravity, not Pati–Salam.
- O4, holonomy: the fibre's holonomy is the Lorentz image, so fibre curvature is PS-blind.
- O5, Trap 1: gauging SO(6,4) or Spin(7,7) gives Yang–Mills ghosts, and a (7,7) Majorana–Weyl field has no invariant
  kinetic term.
- O6, new [I/C]: the naturality theorem extends to the 14-dimensional metric. There are 0 isotropy-invariant two-forms
  on T_yY, for the product metric and for Geometric Unity's chimeric metric alike.
- O7, homogeneity: invariant functionals are constant, and the ray q → cq is an isometry, so there is no restoring
  potential and no scale.
- O8, the lock: the Karamata step does not depend on dimension, so any positive trace on Y prefers the spread vacuum. *(30 Oct, spectral-action audit: in flat space with constant fields. On a compact background a positive non-monotone cutoff breaks convexity (a circle at LΛ = 2–4); completely monotone cutoffs prefer the spread on every Riemannian background.)*

**Untried by name, and how each is decided:**
- **Bismut superconnection / adiabatic limit.** Its connection part is the gravitational GL(4) connection; record
  results already show this route circular, abelian, or commutant-only (SC267, Gate 589).
- **Compact quotient or region of the fibre.** None exists (Morita); a lattice quotient needs a teleparallel frame
  structure; and an invariant region needs a majorant.
- **Euclidean (14,0).** Loses Pati–Salam.
- **Krein trace with a majorant.** The majorant is an observer, which supplies unitarity but no dynamics.
- **Geometric Unity's Spin(7,7) connection.** Ghosts, as in the Chamseddine–Mukhanov test.
- **Pulling back along the section.** Gives gravity only.

**Verdict:** not open. The only thing that would reopen it is new structure outside Met(X): a physical majorant with
its own scale, or a non-positive or multi-trace functional. Neither is "the full Y¹⁴ structure".

## 3. Where the gauge bundle could come from (survey C)

### 3.1 Closed

The survey tabulates 28 routes:
- the identified reading;
- metric-natural compact connections;
- the so(4) soldering;
- gauged SO(6,4) and SO(7,7);
- the 54′ and (6,2,2) sigma models;
- the soldered SO(10);
- the O(6,4) minimal representation;
- observer and time-direction routes;
- Austermann's Gauss-equation gauge fields;
- Kaluza–Klein on the null-direction space and its 23 repairs;
- the fourteen-direction theories;
- gravi-GUTs;
- K(E10);
- IKKT;
- HLS and other composite fields;
- Fermi-point emergence;
- asymptotic safety;
- the supersymmetric, type II/I and type 0B strings.

Three theorems close every local, natural metric origin: the Lorentz centraliser in so(6,4) is zero; the naturality
theorem; and the K(E10) level parity.

### 3.2 The outer-theory screen, and strict K2 versus K2′

Facts [R]:
- **The spec.** Only K2, K2′ and J2 are written in the repo (K2 screen note §0). K1, K3, K4, J1, J3–J9 and R1–R5
  exist only in chat and in the session memory. START_HERE l.281 says they are "recorded in the screen note's §0";
  they are not (§5).
- **Strict K2.** Every state at every mass obeys (−1)^{2s}·c = +1, with c = exp(3πi(B−L)). The programme's own
  content satisfies it.
- **K2′.** (−1)^F = c·h, with h central in the rest of the gauge group. The non-supersymmetric heterotic and type 0′
  candidates carry only this.

The algebra [I, checked by hand by the survey and by me]:
- In any supersymmetric theory, R-parity R_p = (−1)^F·P_M, and matter parity P_M = (−1)^{3(B−L)} = c. So
  (−1)^F = c·R_p identically.
- K2′ therefore holds whenever R_p is a central gauge element. That happens:
  - as the square of a gauged Z₄^R ([L] Lee et al., arXiv:1009.0905, abstract level);
  - or as the Kaluza–Klein element of a Scherk–Schwarz twist by R-parity.
- The Z₄ extension does not split: no central z in Spin(1,3) × G_PS has z² = (−1, c), since the centre of Spin(1,3)
  is {±1}. So the record's "a discrete Z₂ is no escape" does not cover it.

Consequence:
- **Under strict K2.** The global form predicts no superpartners, no gravitino and no gauge-neutral fermion (for
  example a Pati–Salam-singlet sterile neutrino) at any mass. That is sharp and falsifiable. But no known string class
  carries it; only 4D field theory does, and that supplies no numbers.
- **Under K2′.** The supersymmetric exclusions become conditional. The filter reduces to gauged matter parity on the
  h-even sector: Martin 1992 (hep-ph/9207218) in supersymmetric language, which must then be cited as prior art.

### 3.3 Ranked options

1. **The separated reading as the final answer.** The Pati–Salam bundle is input; its only link to the frame bundle
   is the spin–Pati–Salam Z₂ gluing.
   - It explains: the type, the global form, one 16 per family, the forced (10,1,3) triplet content, Z₂ strings, and
     under strict K2 no superpartners.
   - It does not explain: the couplings, the scales, the vacuum (D5), the number of families, flavour, θ̄.
   - No model building is needed.
2. **Non-supersymmetric heterotic strings** (the SO(16)×SO(16) family, including Scherk–Schwarz and super-no-scale
   Pati–Salam). This is the only framework where the global form is derived (as K2′).
   - Missing: a 4D Pati–Salam phase. Level 1 breaks Pati–Salam at the string scale, and level ≥ 4 has never been
     built.
     - *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §0, §7): under strict K2
       level 4 is excluded in every construction, and a massless (10,1,3) needs odd total levels and diagonal
       breaking (h ≥ 23/24 at (5; 5, 5)); under K2′, recorded there only as secondary information, equal level 4
       reaches 23/24. Nothing is built either way.
   - Missing: the vacuum (a one-loop dilaton tadpole, milder than type 0′'s disc-level one).
   - A lead not in the record: Florakis–Rizos–Violaris-Gountonis, arXiv:2110.06752.
3. **Type 0′ intersecting branes.** The only explicit 4D Pati–Salam candidate (#460). Its vacuum fails on a disc-level
   dilaton tadpole and a complex-structure runaway. Another session is working on this line now.
- **Fallback, only if the separated reading is given up:** the soldered SO(10) and the (11,3) cousin. They are
  healthy, but derive nothing; Hyper-K decides between them (τ_p ≈ 5×10³⁴ yr in the cousin, against no
  gauge-mediated decay in reading N).

## 4. The decision, and the cheap decisive steps

**The decision is the author's:**
- (a) Take the separated reading as the programme's final answer: the kinematics is derived, the dynamics is declared,
  and the papers say so.
- (b) Fund a UV completion as the numbers layer.

Strict K2 versus K2′ should be settled before (b), because it decides which UV classes are admissible.

**Ranked steps** (none is a route by which the spectral action itself works):
1. **Strict K2 or K2′.** Hours of algebra and a day of reading, including the novelty check against Martin 1992 and
   the record's G2. This decides whether the global form excludes supersymmetry or only gauges matter parity.
2. **Record and referee the partner-slope lemma.** Hours. Re-run it on the 40-dimensional seed with `phh_common.py`.
   It closes the spectral action independently of who supplies the gauge kinetic term, and corrects T22.
3. **Test S, the uncomputed margin items.** One to two days, low prior (σ 1.01–1.11 against a margin of 2.04). These
   are the one-loop twisted masses and the vev-shifted towers (`RESULTS_2026-09-30_testS_superselected_D5.md`
   l.699, l.714). This is the one undecided mechanism that lifts the six tachyons. It is topology, and it excludes
   Test M's 4D Pati–Salam running.
4. **Heterotic.**
   - C1: the level couplings with `pt_engine.py`. A day; expected THRESHOLD-LIMITED.
   - C2: the K2′ algebra on a published S-model or super-no-scale Pati–Salam model. One to two days.
5. **Type 0′, D1:** the dilaton-stabilisation literature, one day. Coordinate with the session working on type 0′.
6. **Optional: a Y¹⁴ closure paragraph.** Half a day; under 2 % chance it changes the verdict.

## 5. Errata found (not yet applied)

- **START_HERE l.281.** The outer-theory requirements are not "recorded in the screen note's §0"; only K2, K2′ and J2
  are. Either record the K/J/R specification in a repo file (reconstructed from the session memory, and marked as
  such), or correct the line.
- **Monolith residues.** Four unbannered passages contradict later corrections. The monolith is hash-pinned, so these
  should become START_HERE trust-rule errata:
  - l.26889–26898 treats the fibre as flat;
  - l.15511–15525 calls the full trace "well-defined";
  - l.432–455 says the Y¹⁴ action "supplies the action principle that GU lacked";
  - l.26932–26935 says Λ ~ M_Pl.
- **design_report Fact 4.** "No DeWitt member is (10,0)" holds for a Lorentzian base only. A Euclidean base with
  λ > −1/4 gives (10,0).
- **Missing-ingredients SYNTHESIS §4 and P4 headline 4.** The extra-fermion counterexample fails as a spectral sector
  (§1.3).
- **Dating.** v50's file is dated 11 Apr 2026. The July–August work is v94.

## Addendum (15 Oct): what the 14–15 Oct work settled

*Added 15 Oct. Sources: `../gauge_bundle_mechanisms_2026-10-14/NOTE.md` (GBM), `../dynamics_blueprint_2026-10/NOTE.md`
§8 (BP) and the notes it lists.*
- **§4 step 1, strict K2 or K2′.** The algebra of §3.2 is correct (GBM §3, checked by script), but in a supersymmetric
  theory K2′ with h = R_p is exactly Martin's 1992 gauged matter parity (hep-ph/9207218), which generic supersymmetric
  GUTs satisfy. Strict K2 is the only version with content specific to the bundle. `../dynamics_blueprint_2026-10/SPEC.md`
  adopts it provisionally; on 15 Oct the author left the choice open.
- **Prior art.** The record's G2 (the forced triplet content) is Martin's criterion; the restatement and the K2 screen
  note cite it (15 Oct).
- **§4 step 3, Test S's margin items.** Superseded: Test S-nu (OVERLAP) and Test S-nu-T (EDGE-ROBUST) decided the W_B
  sector under the spectral link. The sector holds D5 but is selected by nothing, energetic or not (BP §8).
- **§4 step 4, C2 (a K2′ breaking Higgs in a super-no-scale or S-model):** CLOSED. A GF(2) certificate on
  Florakis–Rizos–Violaris-Gountonis's Model 2 shows no central hidden element satisfies K2′ (GBM §3). C1 and C3 (the
  levels) remain, as the higher-level (k ≥ 4) heterotic feasibility count.
  - *16 Oct result, propagated 20 Oct* (`../heterotic_level4_count_2026-10/NOTE.md` §0, §4, §8 item 3; refereed):
    the count is done: FEASIBLE, narrowly. C3 closes, since strict K2 excludes level 4 in every construction and
    no orbifold or Higgsing realises SU(4)₄ ⊂ SO(15)₁. Of the level pairs `working/C_gauge_bundle.txt` C1 names,
    only (5,3) is allowed. The class stays OPEN only through diagonal breaking at odd total levels, and EMPTY. The
    next step, if anyone wants it, is that note's §6, a model-building programme.
- **§4 step 5, D1 (the type 0′ dilaton):** CLOSED as a numbers layer; the literature has no 4D Minkowski or de Sitter
  stabilisation (GBM §3). Do not start D2: the Dudas–Mourad rebuild fixes the closed tachyon, not the dilaton.
- **§4 step 2 (record and referee the partner-slope lemma)** has not been done; the blueprint still counts H14 as closed
  through the unrefereed lemma.
