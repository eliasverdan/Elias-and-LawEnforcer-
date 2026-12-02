# Brief: what a dynamics from outside the bundle must supply (8 November 2026)

*Draft for the author, written at the author's request ("No, draft a brief", 8 Nov), after Test GL-NR. A synthesis
only: nothing is computed and nothing here is refereed. It builds on the outer-theory specification
(`../dynamics_blueprint_2026-10/SPEC.md`: K1–K4, J1–J9, R1–R6) and on the closure of 29 Oct
(`../dynamics_blueprint_2026-10/NOTE.md` §9, "BP"), and adds what changed after them: the frontier survey and the
untested corners (31 Oct), Tests SPS-F, HG-L and gap 5 and the doors H4/H7 note (2–3 Nov), and the gauge-loop line
(5–8 Nov, `../gl_mechanisms_2026-11-06/NOTE.md` §§5–7, "GL"). Tags: [R] the record, with the source named;
[I] sharpened or added here.

**Updated 9 Nov** in a fork session, after the author asked to "keep thinking and creating the new framework".
- New: §8 gives the route-(b) target, three structural facts and five more closures.
- Updated: §0, §3, §5, §6 and the checklist (§7, items 10–13).
- The 9 Nov notes it cites are listed in §8.6. Four are refereed; the Sitarz κ scoping is not.*

***Updated 10 Nov** with Tests IRU and QFP (§4 "B1 itself", §5 "Closed on 10 Nov", §6). Both are refereed.
Later on 10 Nov: Test B1T (§4 "B1 itself", §6) and the large-N_F scoping (§4 item 3, §5, §6), both refereed.*

## 0. In one paragraph

The kinematics are derived: the Pati–Salam type, left–right parity, one 16 per family with its hypercharges, KO
dimension six, λ = −½, the Lorentzian composition and the spin–Pati–Salam global form (the kinematic layer 𝒦). The
dynamics are declared: inputs (i)–(vii) and θ̄ (crux paper, Table `led:tab:inputs`). No dynamics from the bundle, or
from a known framework added to it, sets them; the author closed that search on 29 Oct (BP §9). The one partial
exception, gauge loops from a shape-blind start, sets the vacuum's direction but fails as a vacuum on every other
count (§4). So the dynamics has to come from outside the bundle, and it has to be new (door 0). This brief lists what
it must keep (§1), what it must supply (§2), why the known routes failed (§3), what the gauge-loop line adds (§4),
what is closed (§5) and what is still open (§6), and ends with a screening checklist (§7).

*9 Nov* [I, §8]. The target is now sharp. A new framework must supply a boson sector concave in a quantity that D5
maximises, present for a job of its own, with enough strength, in a reading where η also comes out right.
- Aligning fields only move the bit.
- Larger symmetries acting on the 16 are blind to it.
- Min–max principles need ghosts.
- A cutoff-only κ source lands on E.

What survives is new gauge structure acting on the condensate, or a bidoublet-like sector strong enough. In both cases
the content below the boundary has to change.

## 1. What it must keep (SPEC §1, K1–K4)

- **K1.** The Pati–Salam type and left–right parity, as an elementary compact connection on a separate bundle [R:
  RS `mt:type`, `prop:centraliser`, `rem:elementary`]. The sign of the conformal direction that gives the second
  su(2) needs full diffeomorphism invariance: unimodular (TDiff) or Weyl-transverse (WTDiff) gravity leaves a
  (6,3)-type metric and must declare the sign [R: SPEC K1, 16 Oct].
- **K2, strict** (kept by the author on 16 Oct; SPEC §0): every state, at every mass, obeys (−1)^{2s} c = +1 with
  c = exp(3πi(B−L)). Its consequences [R: SPEC K2]:
  - no N = 1 supersymmetry, no gravitino, modulino, dilatino or Pati–Salam-singlet fermion, massive ones included;
  - no type II/I brane construction;
  - no elementary (4̄,1,2) or (4,1,2) boson, so every elementary PS → SM Higgs is the (10,1,3) or larger (Martin
    1992 is prior art). *9 Nov: the exception is a field whose discrete ℤ₂ confines. It has no such states, and its
    order parameter is the declared cone (SPEC K2′, 9 Nov);*
  - in heterotic strings, with left–right parity, every level is odd.
- **K3.** One 16 per family and the menu (1,2,2), (15,2,2), (10,1,3), (10̄,3,1), (6,1,1), with (15,1,1) and (1,1,3)
  as declared extensions [R: SPEC K3].
- **K4.** λ = −½. Any outer theory whose low-energy gravity is GR in the minimal gauge has it automatically, and no
  on-shell quantity depends on it. Rule R6 constrains genuine ultraviolet curvature-squared terms [R: SPEC K4, R6].

## 2. What it must supply (SPEC §2, J1–J9)

Success is rule R5: the net count of declared inputs falls, or the theory predicts something a generic
left–right-symmetric Pati–Salam model does not. A parameter fixed by observation is still an input [R:
`input-routes` check, 1 Nov; SPEC R5].

| input (crux Table `led:tab:inputs`) | job | where it stands [R] |
|---|---|---|
| (i) the Majorana vacuum D5, one condition | J3 | no dynamics tested sets it; gauge loops set its direction only from a declared shape-blind start (§4) |
| (ii) the doublet splitting: a light up-type doublet | J3 | the spectral potential gives the wrong sign, by a term of order m_R²; in the gauge-loop running the seesaw's own Majorana–Dirac box sets it at first order, also wrong (GL-S, theorem) |
| (iii) Peccei–Quinn breaking for one family | — | implied by (vi) at three families |
| (iv) the (15,2,2) above the (1,2,2) | J3 | no sign at tree level, a scheme-dependent one at one loop; anti-correlated with the sextet's sign under every Casimir-monotone mechanism |
| (v) the two tunings of f₂Λ² (m_R/Λ and v/Λ) | J4 | one coefficient, two tunings |
| (vi) the number of families and the Yukawa matrices | J5 | no global datum counts the families; declared Yukawas fit everything and predict nothing (Test Y) |
| (vii) the reading: separate bundle, elementary gauge fields, declared kinetic terms | J1 | no geometric origin tested supplies the gauge fields |
| θ̄ | J8 | exact parity fails at tree level: θ̄ = O(1) |

The other jobs [R: SPEC]:
- **J2.** An admissible SU(2)_R × U(1)_{B−L} → U(1)_Y breaking at m_R, by a carrier of isospin 1 or more (within
  the menu, the (10,1,3)), with g_L = g_R above m_R and SU(4) broken at some M_C ≥ m_R. The menu-minimal one-step
  point is M_C = m_R ≈ 4.5×10¹³ GeV.
- **J6.** The type-II term and the baryon asymmetry: leptogenesis passes in the record only with a type-II term
  (Tests BAU, BAU-S, BAU-D, BAU-L). §4 sharpens this job.
- **J7.** Baryon number: reading N has none of the proton decay that the SO(10)-type completions predict; Hyper-K
  decides.
- **J9.** Cosmology: no spectral scalar is the inflaton, dark matter is declared, Λ is outside the construction, and
  Pati–Salam must break before the end of inflation.

## 3. Why the known routes failed: three obstructions (BP §9.1, with later updates)

1. **Blindness.** The bit is the sign of one Pati–Salam-invariant coupling, η_eff. Whatever is invariant under the
   accidental U(8), which maps D5 to its rank-one rivals, cannot see it [R: BP §9.1 item 1]:
   - functionals of spec D_F, and any Y¹⁴ trace over a separate factor, at tree level on the strict-K2 linear arena;
   - |Ψ|² bulk terms on N, the Sp(16) moment map, de Sitter and gravitational effects (they see the norm only);
   - frames, observers and relational observables, which act within orbits;
   - invariant measures, which weight orbits by volume and so anti-select D5.
2. **Sign, where the dynamics does see the orbit** [R: BP §9.1 item 2; untested corners, 31 Oct]:
   - fermion-induced functionals with a ghost-free cutoff prefer the spread vacuum (`thm:lock`). By the partner lock,
     the 56 partners at a stationary D5 have a negative kernel below 2m_R for every admissible cutoff, however the
     radius is held, when the trace that induces the Majorana kinetic term carries all its other H-dependence;
   - D-terms and moment maps prefer the polystable orbit, and thermal masses the colour-breaking one;
   - bosonic loops give a small tilt whose sign depends on the reading. *9 Nov:* on the decuplet carrier (premise B2)
     the gauge-loop direction does not depend on the reading (W1 Step 10). A source of κ that acts only through power
     divergences lands on E, because under a cutoff the gauge Λ² term sends η there (§8.3).
   - *9 Nov:* the only principled sign in the record is boson-signed: a term concave in a quantity D5 maximises. It
     can be first-moment (the colour and weak marginals) or second-moment (the vectors' −tr M_V⁴). The audit's
     first-moment-only "exceptions lemma" is retracted (`../anti_selection_audit_2026-10-31/DISPOSITIONS.txt`, M1).
3. **Rigidity and depth** [R: BP §9.1 item 3; SPS-F, HG-L, gap 5, 2–3 Nov]:
   - the right sign has come only from declared structure: attractive adjoint exchange, or Li's double trace;
   - under strict K2 there is no rigidity left in known physics: no supersymmetry (of the Pati–Salam-charged kinds
     only the non-chiral N = 8), no total asymptotic freedom, and no fixed-order asymptotic safety (SPS-F-DEAD). The
     large-N_F branch is closed on the literature (10 Nov, refereed): its fixed point is a leading-order zero that is
     not established, nothing controlled can be computed on it, and if granted it would be model building
     (`../large_nf_scoping_2026-11-10/`);
   - odd-level heterotic strings: in the subclass the first gate covers, closed at tree level and anti-D5 at one loop
     in the generic case (argued), with the ways out model building; the higher levels dead at weak coupling
     (HGL-DEAD); the twisted G_3221 variant GAP5-DEAD;
   - depth: in the uniform exchange class a mass-tuned light top doublet has a vacuum at least as deep as D5.

The 31 Oct frontier survey screened 19 candidates against its brief's requirements for the Majorana vacuum and found
none that passes on paper. The two levers it left (suppressing the χ₋ exchange, or a (10,2,2) excess over its Casimir
partner) have no principle behind them [R: `../boson_channel_tests_2026-10-31/frontier_survey/REPORT.txt`].

## 4. What the gauge-loop line adds (5–8 Nov)

**What works** [R: `../gauge_loop_so77_2026-11-05/REPORT.md` §4 (W1); GL §6.1]. Gauge loops run from a shape-blind
start (premise B1: the quartic is λ_N times the squared total norm at Λ_b) make D5 the first flat direction, on the
decuplet carrier and with the (15,2,2) inside the norm: at every W1 point, and at all 60 window points GL-W checked.
It is the only mechanism in the record that sets the direction without a declared sign. It needs premises B1–B3, and
it holds for any left–right-symmetric Pati–Salam model with this content.

**What fails, as a vacuum** [R]:
- **The scale.** The vacuum reaches m_R only near the one-loop Landau pole of λ_N. With the (15,2,2) the window is
  Λ_b = 1.52–2.52×10¹⁵ GeV ≈ 30 M_WR (GL-W), and Λ_b's relation to a compositeness scale is uncertain by about
  1.4–1.5 (GL-C).
- **The light Higgs.** B1's norm couples the doublet to the scalon. Tuned light, the doublet direction lies deeper
  than D5 (GL-O, GL-W). GL-H's grid has no self-consistent light Higgs, and at the strong limit none has a long-lived
  electroweak vacuum within the first-order cap on (iii) (GL-HS). 125 GeV is reached only with added couplings, and
  fitted: separate norms and portals plus
  PQ couplings, with the portals tuned to about 2 % (GL-HE); or the PQ corner, at the window's lower edge once the
  one-loop scalon–doublet coupling is included (GL-EB). Dropping B3 gives 125 GeV only at the edge of tree
  unitarity: UNCONTROLLED (GL-T).
- **The signs.** (ii) is wrong at first order (GL-S). (iv) is right only in fits whose assumed light Higgs is not the
  computed one, or where declared couplings accommodate the Higgs mass (GL-S, GL-W, GL-EB).
- **Neutrinos and leptogenesis** (GL-NR, refereed). B1 sets the parity-odd couplings that induce the triplet's vev to
  zero at Λ_b, and B3 puts every heavy scalar, the left triplet included, at 0.635 M_WR or above (an estimate, at tree
  level). [Corrected 11 Nov: read "B3 with exact parity and B1's running". Parity fixes the left triplet's mass in
  units of the vev whatever the other masses are (a tree-level theorem); without B3 the figure is about 0.53 M_WR
  at GL-T's points, and GL-NR's exclusion would weaken from a factor 4.5 to about 3.2 (inferred, not rerun).
  `../b3_origin_scoping_2026-11-11/working/DISPOSITIONS_B3.txt`.] Under either premise the record's fits admit no pass with M_3 in the window's range (at most
  5.4–8.1×10¹³ GeV; search-based). Readmission would need the parity boundary 12–22 times higher, or a triplet at
  0.2–0.3 M_WR.
- **B1 itself.** Nothing in the framework supplies it (B1 scoping, 8 Nov). The spectral action has no double trace;
  a sector coupled through the norm with a positive measure induces a square of the wrong sign (theorem);
  supersymmetric D-terms are excluded by K2; scalars alone have no O(N) ultraviolet fixed point; gravity would need
  about 10⁶ species. B1 is also an unstable ray of the quartic flow, which must hold to about 10⁻⁶ (GL-HS).
  *10 Nov:* nor does the flow supply it. A generic strongly coupled start has no attractor and does not reach D5
  (Test IRU), and the quartics have no fixed point anchored to the gauge couplings (Test QFP); see §5.
  *10 Nov, later (Test B1T, refereed; `../b1_tolerance_2026-11-10/`, GL §7.9):* the "10⁻⁶" is an estimate for the portal
  coupling at the strong limit λ_N = 10⁴, in the content with the (15,2,2). At the window (λ_N = 1, content B2)
  the D5-first starts form a region. B1 is 2.9×10⁻³ |c_N|_M from its nearest face, where the bidoublet's quartic
  is 7 % low, and the region reaches distances 0.1–0.3 in other directions (the perfect squares with λ_P/λ_N from
  0.1 to 2). So what an outside theory must supply is a start in that region, of which B1 is one point. The count
  is unchanged: a declared region is one declared item.
- **State principles tried on it**: the multiple-point principle (S1) and the spectral Hodge and second-order
  conditions (S2, refereed) are closed; S2's post-hoc real reading restates input (i).

**Lessons for an outside theory** [I]:
- **L1. Supplying B1 is not enough.** Even with B1 given, the window fails on data: the light Higgs and the neutrinos.
  An outside theory has to set the vacuum itself, or supply B1 together with the scale, the signs, a light doublet
  and a working type-II term. That is more inputs than it removes.
  *14 Nov (`../requirements_audit_2026-11-13/NOTE.md` §3.2, refereed; applied at the author's instruction): "a
  working type-II term" holds under texture T0, which GL-NR, GL-NT and GL-JN use (Dirac neutrino masses equal to the
  up-type quark masses at m_R). It is not shown to be a T0 artefact: a type-I thermal fit with a free Y_ν there needs
  an up-column (15,2,2) Yukawa that the GL engine lacks, so the check is a GL-engine run.*
- **L2. A shape-blind boundary switches off the parity-odd couplings at that scale.** A theory that relies on type-II
  leptogenesis needs its parity boundary far above its shape-blind scale, or a light left triplet, or another source
  of the baryon asymmetry.
- **L3. Classical scale invariance ties every scalar mass to the breaking vev** (0.63 M_WR or more in the window). A
  light doublet or a light triplet then needs a declared mass, and a declared doublet mass destabilises D5 through
  any norm-type portal. [Corrected 11 Nov: for the triplet read "a declared parity-odd mass". B3 itself is declared
  and costs a tuning of about 10⁻⁴ (vacuum) to 10⁻⁵ (Higgs matching not re-tuned) [later on 11 Nov, after a unit
  slip was corrected: a few parts in 10⁴ and about 4×10⁻⁵]; B1's strong limit does not
  supply it (B3 scoping, refereed, `../b3_origin_scoping_2026-11-11/`).]
- **L4. Dimensional transmutation of the scalar quartic in this content puts the boundary at about 30 M_WR and at
  strong coupling.** A controlled scale has to come from somewhere else, with a computable relation to the theory's
  own scale.
- **L5. The doublet-splitting sign must beat the seesaw's own Majorana–Dirac box**, which sets it, wrong, at first
  order.
- **L6. The direction is no longer the bottleneck.** Given a shape-blind start, gauge loops supply it. What no route
  has supplied is the rest of J3, with J4 and J6, at the same time.

## 5. What is closed (one line each; details in BP §3.1, §9 and the notes cited)

**From the bundle and its geometry** [R]:
- the spectral action, closed four ways, and 19 reformulations: the missing principle is a state, not an action
  (spectral-action audit and reformulations, 30 Oct);
- Y¹⁴ and indefinite traces (ITL); the charged graviton (H6, H7a); Kaluza–Klein and other extra structure (H3);
  coset reduction over N (O14; its N3 quotient is model building, §6); the soldering field theory (it forces PS × D);
- topology, which projects and never selects; signature change (H1); the constraint sector (H9); infinite scalar
  towers (H8, on a naturalness criterion that is the author's call);
- the counting route (N_f = 3 underivable), the flavour route (DIP inventory), the quantum-gravity boundary and
  superspace routes.

**Known frameworks added to the bundle** [R]:
- N = 1 supersymmetry and type II/I branes (K2 screen, 11 Oct);
- type 0′: it carries only K2′, and although the content passes, none of 2000 candidates has stable moduli at disc
  level (12 Oct);
- heterotic strings: see §3 item 3;
- the IKKT matrix model (content match closed; its brane route is generic), K(E10) (level parity), causal fermion
  systems (a gauge-neutral ν_R), generalised geometry, the double copy;
- total asymptotic freedom and fixed-order asymptotic safety;
- composite Pati–Salam gauge fields (HLS) and a composite decuplet (GL-Z);
- four-dimensional field theory (non-supersymmetric Pati–Salam or SO(10) with tensor Higgs fields) carries K2 and
  survives, but supplies no numbers (the SO(10) line is recorded only).

**Outside principles** [R]:
- the multiple-point principle: one condition; at the reduced Planck mass it gives the top mass (Test M) but not the
  vacuum;
- the topological W_B vacuum (Test S, MARGINAL) and purity (P_U, a reformulation);
- dark energy, dark matter and the cosmological constant (no vacuum dynamics);
- early-universe history: a saddle cannot be rescued with fixed couplings, and relaxing η is model building.

**Closed on 9 Nov** [R: the notes of §8.6]:
- **Eight principles that looked new are all in the record.** Maximum entropy, including CCvS's entropy and Jacobson's
  entanglement equilibrium; purity; coherent states; competitive exclusion; the He-3, Stoner and spin-1 analogues;
  comass and Hitchin; double-duty multiplets; fibre-group Michel isotropy.
- **Ten min–max (saddle) principles.** The fermion functional ties D5 and E, so maximising can fix κ only, through
  ghost or constrained modes.
- **Kac–Moody hidden symmetries in the (6,4) frame (door H10).** CLOSED (theorem) for the vacuum bit η (§8.4).
- **Sitarz's fermionic spectral action.** CLOSED as a source of (i) (§8.3).
- **The supersymmetric left–right radiative route** (Babu–Mohapatra 2008). It needs a declared negative soft slepton
  mass², and its sleptons are excluded by strict K2.
- **A 19-row screen of outside frameworks against route (b).** Nothing passes T1–T4 together (§8.1).

**Closed on 10 Nov** [R: `../ir_universality_2026-11-09/FRAMEWORK.md` §5; `../quartic_qfp_2026-11-10/FRAMEWORK.md` §4;
both frozen, run and refereed; GL §7.8]:
- **Quartics fixed by the flow, in place of declared quartics or B1** (FD §9.2 row 7 beyond the top).
  - *From a generic strongly coupled start (Test IRU): IRU-SPLIT.* No infrared-free fixed ray of the 37-coupling
    flow is stable, the outcome depends on the start, and D5 is the first flat direction in 1 of 48 starts.
  - *At a quasi-fixed point of the gauge and Yukawa couplings (Test QFP): QFP-NONE.* At the record's couplings the
    one-loop quartic beta function has no real zero, by certificate, and no fixed ratio to a running coupling.
  - Both are for content B2 with the bidoublet, at one loop. The second is a statement about coupling ratios: a
    stable zero exists when the Yukawa couplings dominate, beyond perturbative values at W1's gauge couplings, and
    its vacuum is not D5.
- **Two seeds checked against the record and not developed:** vacuum data as top-form integration constants
  (framing only; COS §10.2) and selection in coupling space (Coleman's α's and the multiple-point principle; DN (b),
  S1).
- **The large-N_F branch of gauge–Yukawa asymptotic safety** (FD §9.2 row 6). CLOSED (literature): the fixed point
  is disfavoured, not refuted. Granted, it would fix most quartics at a chosen fixed point, but it is model
  building: it adds N, the representations, a scale and the choice of fixed point. No input moves
  (`../large_nf_scoping_2026-11-10/`, refereed).

## 6. What is still open (BP §9.3, with the updates since)

- **Door 0**: a framework not yet named. OPEN-GENERIC; SPEC, BP §9.2's N1–N8 and this brief are its entry test.
- **Door H10**: Kac–Moody hidden symmetries beyond E10. *9 Nov: scoped and refereed.*
  - CLOSED (theorem) for the vacuum bit η: any symmetry acting on the chiral 16 through more than so(6,4) + gl(1) is
    blind to it (§8.4). As dynamics it reduces to door 0.
  - BP's row now reads "CLOSED (theorem), for the vacuum bit η", applied on 9 Nov at the author's request. BP's door
    table has no UNTESTED row left: closed 20, MODEL-BUILDING 9, OPEN-GENERIC 4.
- *9 Nov:* also open is seam O17 (it can only characterise). *10 Nov: the large-N_F branch of gauge–Yukawa asymptotic
  safety, listed here as untested until then, is CLOSED (literature), refereed. It reopens only if its fixed point
  is established.* A strong sector binding the decuplet is open as model building (GL §2.1(b)).
- *10 Nov:* the size of the D5 basin around B1 is not known. Test IRU's referee found D5 first in up to 3 of 12
  starts close to B1 in the flow's own metric, at moderate and at strong coupling (small samples, beyond the
  protocol). Sizing it would say whether B1 is a ray or a region; a declared region is still one declared item.
  *10 Nov, later:* sized by Test B1T (refereed): a region. Its nearest face is 0.3 % from B1 in the flow's metric
  at λ_N = 1, and the absolute distance is 2.3–5.6×10⁻³ |c_N|_M for λ_N from 0.1 to 10⁴. Not sized with the
  (15,2,2), where the window sits (see §4).
- **Open only as model building or generically**:
  - H3's independent connection, H8's fermion towers, H12† (composites, holography);
  - the nine MODEL-BUILDING doors: H7b, H8's majorant reduction, H11†, H13 (where the gauge loops sit), H16, H19,
    H21, H22†, H23;
  - the heterotic gate's two ways out and its uncovered constructions (Test HG-1: any window it finds is model
    building); O14's N3 lens quotient.
- **The author's questions**, which change what counts rather than what is computed:
  - (a) is the rank-one cone an admissible arena under strict K2? *9 Nov: answered by the cone and K2 scopings and the
    author's decision that the state form of K2 is operative. It is admissible as a field whose discrete ℤ₂ confines,
    and it changes no count.*
  - (b) J2's one-step form;
  - (c) is naturalness a screen? It decides H8 for scalars;
  - and is option (a) for the vacuum final?

## 7. Screening checklist for a candidate

Answer these on paper before computing anything [R: SPEC §3 and companion screens; BP §9.2; §4 above]:
1. **Door.** Which hypothesis of BP §1.3 does it drop, for each target? A new framework is door 0.
2. **K1–K4.** Does it keep them, with strict K2 on every state at every mass and fully diffeomorphism-invariant
   gravity? If it has ultraviolet curvature-squared terms, does it meet R6?
3. **Blindness.** Are its data or its principle invariant under the accidental U(8), or do they act through symmetry
   transformations or invariant measures? Then it cannot see the bit.
4. **Sign.** Is its vacuum preference induced by fermions (a trace of a positive function of D, a fermion loop or
   box)? Then expect the spread vacuum unless there is a ghost (R2). D-terms favour the polystable orbit.
5. **Rigidity.** Are the couplings that decide the vacuum computed, not declared? Under strict K2, what replaces
   supersymmetry, asymptotic freedom and fixed-order asymptotic safety?
6. **The gauge-loop jobs together.** Does it give D5 with a light up-type doublet at a stable D5, the signs (ii)
   and (iv), a controlled scale, and a working type-II term (needed under texture T0) or another source of the
   baryon asymmetry (L1–L6)?
7. **Relations and calibration (R3, R4).** Which relation among measured quantities does it imply, and what does
   the SM alone give under the same condition?
8. **Genericity (S4).** Would a generic left–right-symmetric Pati–Salam model with the same declared inputs give the
   same answer? The record's comparator in practice is the product-form (doublet) content.
9. **The count (R5).** Which of (i)–(vii) and θ̄ does it remove, which inputs does it add, and what does it predict
   that generic Pati–Salam does not?
10. **Concavity** (9 Nov). Is its D5 preference concave in a quantity D5 maximises, first-moment (the colour and weak
    marginals) or second-moment (the vector mass matrix)? That is the only principled sign in the record (§3 item 2).
11. **Reading** (9 Nov). Does its sign survive in a reading where η also comes out right? A source of κ that acts only
    through power divergences lands on E on the strict-K2 arena (§8.3).
12. **Relocation** (9 Nov). Does it align the condensate with a second field? Then either that field's coupling is
    declared, or its own orientation becomes the datum (§8.2).
13. **Hidden symmetry** (9 Nov). Does a symmetry beyond PS act on the chiral 16? If its image there is larger than
    so(6,4) + gl(1), it is blind to η (§8.4).

Kill conditions any candidate inherits [R: SPEC §6]: a superpartner, a gravitino or a gauge-neutral fermion at any
mass (strict K2); proton decay at Hyper-K's reach, which would exclude reading N, or its absence, which would exclude
the SO(10)-type completions; and every relation among measured quantities it implies.

## 8. What the 9 November round adds [I, from the notes of §8.6]

### 8.1 The target for the vacuum bit

A candidate sector B is a route-(b) candidate if it meets four conditions.
- **T1, sign.** B is unitary (positive norm, propagating) and contributes a term concave in a quantity that D5
  maximises.
  - First-moment: a Lorentz scalar coupled linearly to the colour or weak marginals. The sign comes from Källén–Lehmann
    positivity, up to a counterterm of scheme-dependent sign when the portal operator has dimension 2 or more.
  - Second-moment: through a mass matrix, as for the gauge fields. The vectors' −tr M_V⁴ log has D5 at its minimum,
    and this is W1's mechanism.
  - An auxiliary or negative-norm mediator gives the D-term sign instead.
- **T2, size.** It beats the fermion trace b, with a sign that does not depend on the regulator.
- **T3, its own job.** It is present and coupled for a reason other than selecting the vacuum.
- **T4.** It respects strict K2 in its state form, K1–K4, and the kill conditions.

Route (a), maximising over the internal state while minimising over the fields, is closed. Every maximisation that
physics uses acts on negative-norm, auxiliary or constrained directions, and the fermion functional is flat along η.

The record has two principled route-(b) sectors, and both fall short:
- the gauge fields, through W1, which fail on the light doublet and on GL-NR;
- the bidoublet, which has the right sign but only 1–7 % of b.

### 8.2 Relocation

- **The rule.** Take a second field that aligns the condensate. If it does not condense, its coupling or mass is
  declared. If it does condense, the bit moves into its own orientation.
- **The exceptions.** The orientation may be unique, as for a real (1,1,3). Or gauge loops may set it, as for the
  adjoint, which they send to SU(3) × U(1) over 92 % of its tree-level box (TJ l.798–799). That is a W1-type premise
  again.
- **The upshot.** Aligning fields relocate the input; they do not remove it. This extends the cone and K2 synthesis's
  "the count is conserved" from arenas to mechanisms. That statement is an inference from the cases, not a theorem.

### 8.3 The reading trap

- A κ source that acts only through power divergences exists only with a momentum cutoff. Sitarz's four-fermion
  exchange is the example.
- Under that cutoff, on the strict-K2 arena with the sextet, the gauge Λ² term (∝ tr m_V²) sends η to E: by 0.95 b at
  w = M_N and by 10.6 b at w = m_R (crux rem:sign:loops; RO).
- So the reading that gives κ the right sign gives η the wrong one.
- With the record's normalisation (f₂Λ² from Newton's constant, Λ = 1.2×10¹⁵ GeV), Sitarz's term is also about 10⁻¹⁴
  of b. It reaches b only at Λ ≈ 1.4–1.9 M̄_Pl, and then only in a window 3–19 % wide in Λ.
- η is settled for free only on the decuplet carrier, which is premise B2. There a rank-one block is a product, and
  the Λ² terms cannot tell decuplet directions apart.

### 8.4 Hidden symmetries on the 16 (the H10 lemma)

- **The algebra.** A generator that keeps the chiral 16 lies in 1 ⊕ 45 ⊕ 210.
  - so(6,4) plus any one 4-form generates su(8,8): 255 dimensions, whose only invariant Hermitian form is the (8,8)
    form A.
  - With a 6-form of the other phase it generates sl(16,C).
  - With a 2-form it generates so(10,C), which has an open dense orbit on the 16.
- **Why that blinds it.** Each of these contains su(8) on each chiral half, or has an open orbit. So every invariant
  functional of the condensate ties D5 and E.
- **The lemma.** A symmetry acting on the 16 through more than so(6,4) + gl(1) is blind to η. Only breaking it helps,
  and the breaking relocates the bit (§8.2).

### 8.5 The gauge-loop window cannot be rescued from above

- The GL window already starts at λ_N's one-loop Landau pole. That gives the largest hierarchy this content allows:
  Λ_b/M_WR ≈ 29–34 (GL-W).
- Readmitting type II needs the parity boundary 12–22 times higher at the same M_WR, a hierarchy of about 350–740.
- So a UV completion that only supplies B1 higher up cannot help. Either the content below the boundary changes, or
  the type-II boundary is untied from Λ_b. *12 Nov: the first branch was run on the two-step line's 20 light scalars (`../gl_two_step_scoping_2026-11-12/NOTE.md`; refereed once): TS-RAISES-COUNT. The scale failure is lost inside Λ_b ≤ M_C; there is no light doublet under B1 and B3, sign (ii) stays, and the count rises by at least 3.*

### 8.6 The 9 November notes

| note | verdict | refereed |
|---|---|---|
| `../creative_pass_2026-11-09/NOTE.md` | eight principles, all already in the record; the job description | yes; 1 MUST-FIX, applied |
| `../minmax_scoping_2026-11-09/NOTE.md` | min–max principles CLOSED | yes; 1 MUST-FIX, applied |
| `../outside_search_2026-11-09/NOTE.md` | no outside framework passes route (b) | yes; 5 MUST-FIX, applied |
| `../h10_scoping_2026-11-09/NOTE.md` | H10 CLOSED (theorem) for η | yes; no MUST-FIX |
| `../sitarz_kappa_scoping_2026-11-09/NOTE.md` | Sitarz's action CLOSED as a source of (i) | no |

The same day's background notes are `../order_parameter_check_2026-11-09/NOTE.md` and
`../cone_k2_scoping_2026-11-09/SYNTHESIS.md`.

## Sources

- `../dynamics_blueprint_2026-10/SPEC.md` (K1–K4, J1–J9, R1–R6, §6) and `NOTE.md` (§1.3, §3.1 and §9).
- `crux_paper/crux.tex`, Table `led:tab:inputs` and Remark `sign:neutral`.
- `../gl_mechanisms_2026-11-06/NOTE.md` §§5–7, with the reports and referee reads it cites (GL-C, GL-S, GL-O, GL-W,
  GL-M, GL-N, GL-H, GL-HS, GL-Z, GL-HR, GL-HE, GL-SQ, GL-T, GL-EB, GL-NR); `../gauge_loop_so77_2026-11-05/REPORT.md`.
- `../b1_origin_scoping_2026-11-08/SCOPING_REPORT.txt`; `../spectral_conditions_s2_2026-11-08/REPORT.txt`.
- `../boson_channel_tests_2026-10-31/frontier_survey/REPORT.txt`; `../untested_corners_2026-10-31/NOTE.md`.
- `../safe_ps_full_2026-11-02/REPORT.txt`; `../heterotic_higher_levels_2026-11-03/REPORT.txt`;
  `../gap5_twisted_g3221_2026-11-03/REPORT.txt`; `../doors_h4_h7_scoping_2026-11-03/NOTE.md`.
- `../k2_uv_screen_2026-10-11/NOTE.md`; `../type0prime_ps_2026-10/NOTE.md`; `../heterotic_gate_2026-10-28/NOTE.md`.
- `../outside_dynamics_2026-09-30/SCOPING.md`; `../cosmology_2026-10-10/BRAINSTORM.md`.
- 9 Nov: the five notes of §8.6, with their referee reports
  (`../outside_search_2026-11-09/working/referee_cp_os.txt`, `../h10_scoping_2026-11-09/working/referee_mm_h10.txt`);
  `../anti_selection_audit_2026-10-31/REPORT.txt` with its `DISPOSITIONS.txt`; `../dynamics_last_round_2026-10-27/NOTE.md`
  §2.2; `../e_series_2026-10/NOTE.md` §4; crux rem:sign:loops, num:rem:tunings and Prop. num:prop:spectral.
