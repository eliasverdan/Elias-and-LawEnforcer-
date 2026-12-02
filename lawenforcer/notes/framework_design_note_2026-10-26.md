# A new dynamics framework: design axioms and two seeds (26 October 2026)

*Exploratory design note, not pre-registered and unrefereed. Nothing here edits a paper, canon/, START_HERE.md or
PAPERS.md. Committed 9586362 (26 Oct).*

*The author's request (26 Oct): "write the design note with the axioms and seeds A and B, then check both against the
cosmology brainstorm, the H22 sector-selection note and the vacuum loop's CLOSED list before developing either."*

*Background: the author's 14 Oct goal of a new dynamics framework; the premise audit
(`../premise_audit_2026-10-25/NOTE.md`); the partner-slope lemma (`../partner_slope_lemma_2026-10-25/NOTE.md`).*

*Aliases:*
- *BP = `../dynamics_blueprint_2026-10/NOTE.md`; SPEC = `../dynamics_blueprint_2026-10/SPEC.md`;*
- *COS = `../cosmology_2026-10-10/BRAINSTORM.md`; DN = `../door_h22_sector_selection_2026-10/NOTE.md`;*
- *VBL = `../vacuum_bit_loop_2026-10/CLOSED.md`; BS = `../brainstorm_dynamics_2026-09-28/BRAINSTORM.md`;*
- *TCS = `../topology_cosmology_2026-09-29/SCOPING.md`;*
- *REF2 = `working/referee.txt`, the 26 Oct referee of §7–§8. §0–§6 are unrefereed.*

*Tags: [R] the record (file and section); [I] inference here.*

## 0. In brief

- **Both seeds are CLOSED-BY-RECORD, and neither is developed** (§5).
  - Seed A (the conformal mode as the clock) has both its premise and its endpoint in the record already:
    - the premise is in COS §2.3 and §2.5;
    - the endpoint is COS §10.2's "D5 as a constant of integration", which changes the bit's status but not the input
      count;
    - the step between them is DN (c2), (c3), (c6) and COS §7.
  - Seed B (weighing sectors by accessibility) is DN (c5), Kibble domains.
    - Its one new element, ℤ₂ strings, acts on the wrong object: those are spacetime defects inside one sector.
    - And no network of them survives inflation.
- **What survives is the five axioms (§1) and the two-layer shape (§2).** They make precise the record's open seam O4,
  the one item it names as missing. Any seed for the new law has to meet four conditions (§6).
- **One pointer is left, not yet a seed** (§6). V₊, where W_B acts freely, is where both physical graviton
  polarisations live. So a weight that "sees V₊" sees how a sector acts on gravity's own propagating field space.

- *Later the same day:*
  - §7 (the graviton-polarisation pointer) and §8 (door H7) were refereed. Both are CLOSED or unchanged, and §8's data
    closure was withdrawn.
  - §9 sets a rigidity-first target. Of fourteen known sources of rigidity, the only untested one is gauge–Yukawa
    asymptotic safety ("Safe PS"). Its kill test, Test SPS, is named and not run.
  - *3 Nov: Test SPS-F (`../safe_ps_full_2026-11-02/`; frozen, run, refereed) tests strict K2's full content:
    SPS-F-DEAD with residue, for the fixed-order branch (§9.7).*

## 1. Why axioms first

- The record has searched for a *mechanism* many times, and each search came back empty:
  - the vacuum-bit loop: six refereed iterations, about 40 cards;
  - the 19 Oct thinking track: six ideas dropped;
  - the old-ideas audit of 25 Oct: about 60 ideas re-checked [R: VBL; `../old_ideas_audit_2026-10-25/NOTE.md`].
- A new *framework* has to change the kind of law being looked for. So this note writes down first what the record's
  failures require of any law, and only then proposes seeds.

## 2. Design axioms and the shape

Each axiom is read off a record result. A framework that breaks one must say why the result does not apply.

1. **Keep the kinematics, with strict K2** [R: SPEC K1–K4; SPEC §0, the author's 16 Oct decision]. That means:
   - the PS type from the (6,4) fibre, with LR parity;
   - one 16 per family, and λ = −½;
   - no superpartner, gravitino or gauge-neutral fermion at any mass.
2. **Do not derive the local dynamics** [R: BP §3.1, where every local, continuous, Lorentzian door is closed or model
   building; `../partner_slope_lemma_2026-10-25/NOTE.md`].
   - Gauge fields, Yukawas and kinetic terms are ordinary declared QFT.
   - The framework adds a layer beside that one and does not replace it.
3. **The new law acts on global data** [R: BP §4]. What bears on the dynamics is global, discrete, signature-specific
   or at a boundary: the ℤ₂ gluing, W_B, the soldering's sector, Planck-scale boundary data.
4. **It selects by removing vacua, by fixing couplings rigidly, or through history** [R: the 19 Oct meta-lesson].
   - Not by minimising an energy: energies over sectors sit on the A–D segment, by DN (R1).
   - Not by consistency, which holds in every vacuum of a consistent theory (VBL item 6).
5. **It lowers the input count** [R: SPEC R5; the 7 Oct genericity screen]. At least one number or relation must come
   out that the declared theory leaves free, beyond the K2 falsifier.

*28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md` §4 items 2 and 4, §3 item 4; refereed):*
- *Axioms 2 and 3 are design choices motivated by BP §4, which BP calls a pattern among the routes tested (BP
  l.961–963). They are not read off a theorem.*
- *Axiom 2's citation is also inaccurate: BP §3.1 has local OPEN-GENERIC and UNTESTED doors.*
- *Axiom 4's energy clause is broader than DN (R1). The identity covers one-loop functionals of content in the SU(4)
  representations 1, 4, 4̄ and 15 (and 20, 20̄, 20″). It does not cover two loops, condensate dependence, or content in
  the 6, the 10 or the (10,1,3).*
- *With strict K2's bulk (10,1,3) and (6,1,1) the LP has energetic windows (DN §3.4; P3 in §7 below), which are
  MODEL-BUILDING. So axiom 4 excludes energetic selection by choice, not by R1.*

**The shape: a two-layer theory** [I].
- Layer one is ordinary QFT for the local dynamics (axiom 2).
- Layer two is a new law that puts a measure on the global data: holonomy sectors, central quotients, boundary
  conditions (axiom 3).
- This is the blueprint's own missing item: "a principle that selects a global sector without minimising an energy"
  [R: BP §5 item 4].
- The record has the ingredients but no principle that weights them [R: BP §4, "What it suggests"]:
  - W_B holds D5 metastably (Test S-nu, OVERLAP; S-nu-T, EDGE-ROBUST);
  - the soldering's (6,4) sector forces PS × D.

## 3. Seed A: the conformal mode as the clock

- **The idea.** Two record facts suggest that the sign which makes the gauge group compact is also the sign that gives
  quantum gravity its clock:
  - Trap 1 ties the PS type to the sign of GR's conformal direction [R: BS §0; `cor:conformalsign`];
  - in canonical gravity that negative direction of the DeWitt metric makes the Wheeler–DeWitt equation hyperbolic, so
    the volume is intrinsic time.

  The global sector would then be chosen not by energy but as an attractor of evolution in that intrinsic time,
  through the universe's history in superspace (axiom 4, "through history").
- **First checks, as proposed:**
  - the cosmology brainstorm (Wheeler–DeWitt, BKL billiards, the no-boundary state);
  - H0b: a cosmic clock is allowed, a local preferred frame is not.

## 4. Seed B: weigh sectors by accessibility

- **The idea.** Ask which global sectors a cosmological history can actually reach. Strict K2 forces ℤ₂ strings at the
  PS breaking [R: `cor:spinps-strings`], so defect dynamics might make some sectors unreachable. That would remove vacua
  (axiom 4, "removing vacua") without weighting them by energy.
- **First checks, as proposed:** DN's seven classes, and the cosmology verdicts on monopoles (X83/X84).

## 5. Record checks

### 5.1 Seed A

| step of the seed | what the record already has | source |
|---|---|---|
| the shared sign (PS type ⇔ an indefinite WDW metric) | already recorded as kinematics. Under the Schur bridge, on −1 < λ, "the fibre is Pati–Salam type exactly when the reduced Wheeler–DeWitt metric is indefinite"; read as a gloss on Trap 1, "a choice of bridge, not a derivation" | COS §2.3 B3, "What it means" |
| the clock is a PS singlet | the volume's gradient is the conformal direction η ∈ V₋; its level sets are the unimodular slices with frame group O(6,3). An evolution parameter along η is Pati–Salam-invariant | COS §0 item 2, §2.2 |
| cosmological evolution as the selector | "Every cosmological effect on the internal fields is shape-blind": Hubble masses are 2H² on every direction; de Sitter and thermal effects see the norm | COS §7, Trap 2 |
| the one regime where the fibre is the dynamics (BKL) | Kasner is a null geodesic of the fibre at λ = −½, but the billiard "sees no Pati–Salam structure"; its distinguished Kasner axis would be the framed observer, which is the identified reading (excluded) | COS §2.4 C1, §5.1 S1; VBL item 9 (X134–X148) |
| selection over sectors through history | thermal history is a free energy, so CLOSED; fluctuations during inflation are energetic (Hawking–Moss) or frozen (an initial condition); the sector as an initial condition is DECLARED | DN (c2), (c3), (c6); VBL item 4 (X80–X93) |
| the natural endpoint, "the bit is set by the state" | already recorded: D5 as a constant of integration, by analogy with Henneaux–Teitelboim Λ. "It changes the bit's status (coupling → constant of integration), not the input count" | COS §10.2; VBL item 4 ("framing only") |

- **Why the seed cannot get past this** [I].
  - **Sectors.** The sectors are discrete. In intrinsic time the universe can move between them only by tunnelling,
    which is class (a): an energy weight.
  - **The orbit within a sector.** An attractor of a cosmological evolution needs a Lyapunov function. In every case
    the record has met, that function is a free energy (c2), or the evolution is shape-blind (COS §7).
  - **A non-gradient flow** would be a new local law for the condensate, which breaks axiom 2. And its clock is a PS
    singlet, so it cannot tell the orbits apart unless it is handed one.
    *28 Oct (obstruction audit §6): a PS-invariant law can select an orbit type through the signs of its invariant
    couplings (SPEC J3; A2W F4, BP l.318–320). The conclusion stands because that sign would be a declared coefficient
    of the new law, which fails axiom 5.*
- **Verdict: CLOSED-BY-RECORD.** Both the premise and the endpoint are in the record. The residue is the record's own
  framing: the bit as a constant of integration, which fails axiom 5.

### 5.2 Seed B

| step of the seed | what the record already has | source |
|---|---|---|
| defect domains choose the sector | "(c5) Kibble-type domain formation: domains form at random with the basin weights of (c4), and an energetic bias then drives the walls. CLOSED." The basin weights are the Haar quench, which selects *against* W_B (12th of 16) | DN (c4), (c5), §4.3; VBL item 4 ("Kibble domains") |
| a quench or maximum entropy instead | CLOSED: it selects against W_B | DN (c4); VBL items 4–5 |
| counting the reachable states | "R1 applies" to zero-mode and light-state counts; the fewest-massless-states count picks B-I-I only on the linear arena, where W_B does not hold D5 | DN (d); VBL item 5 (X94–X95) |
| any defect network after the PS breaking | PS breaks before the end of inflation; monopoles force the transition before inflation | TCS (via COS §1); VBL item 4 (X83/X84) |

- **The ℤ₂-string angle** was the seed's one new element. It fails on two counts [I]:
  - **The wrong object.** ℤ₂ strings are spacetime defects of the PS → SM breaking, classified by π₁ of the vacuum
    manifold. W_B is a holonomy on the internal space (π₁(K) = ℤ₃, DN §1.1). A string network cannot change the
    internal holonomy sector: it forms after the orbit is chosen, inside one sector.
  - **No network survives.** With PS broken before inflation ends, any network is inflated away. Before inflation the
    question is (c3): energetic, or frozen and so declared.
- **Verdict: CLOSED-BY-RECORD**, (c5) together with the two reasons above.

## 6. Verdicts and what to develop

- **Neither seed is developed.** A and B are both CLOSED-BY-RECORD. Each restates a class that DN or the cosmology
  brainstorm screened on 10–15 Oct.
- **What survives is the axioms and the two-layer shape.**
  - Together they make precise the one item the record lists as known to be missing: seam O4, "a non-energetic, SM-free
    sector weight on the cone content that 'sees V₊ or the 10'", of which "nothing of that kind is known" [R: VBL
    seams; DN §3.3].
  - So a seed for the new law must meet four conditions:
    - (i) it is not monotone in any one-loop functional of the sector (DN R1);
    - (ii) it sees V₊ or the 10, where W_B is the maximal twist (DN §3.3: W_B acts freely on the 6 = V₊);
    - (iii) it does not use the SM's existence;
    - (iv) it is not the smooth ℤ₃ quotient of S(V₊), which is the record's N3, a relocated input (VBL X68–X69).
- **A pointer, not a seed** [I]. V₊ is where both physical graviton polarisations live (BS §0, l.36: "both physical
  polarisations lie in V₊"). So a weight that "sees V₊" is a weight that sees how a sector acts on gravity's own
  propagating field space.
  - The record's only use of that so far is the free-action quotient N3, which is excluded as a relocated input.
  - Whether a weight exists that is tied to gravity's polarisation space, is not a quotient condition, and is not an
    energy is the open design question. This note does not answer it.
- **Next step, the author's choice:**
  - look for (i)–(iv) candidates directly, starting from the graviton-polarisation pointer, with the record checks done
    first, as here;
  - or record the axioms as the interface the outer theory must meet, beside SPEC, and pause the seeding.

## 7. Scoping the graviton-polarisation pointer (26 Oct, second request)

*The author's request: "Scope the graviton-polarisation pointer: look for a sector weight tied to V₊ that meets
conditions (i)–(iv), with the record checks done first."*

**The pointer rests on an identification.** "W_B acts freely on the 6, and the 6 is V₊" uses two different 6s.
- The internal one is the (6,1,1) of SU(4) on the separate Pati–Salam bundle.
- The gravitational one is V₊ ⊂ Sym²T*, the fibre's positive subspace, which holds the graviton's two polarisations.

Under the separated reading the two are related by type only (BP §1.1, K1: the bundle is separate from the fibre). So
a weight "tied to V₊" has three possible readings, according to what links the internal 6 to the graviton's field
space. The record closes all three.

| reading | what the weight would use | record check | verdict |
|---|---|---|---|
| **P1, literal**: the sector acts on the graviton's own polarisation space | a Pati–Salam action on V | NG-G2: the centraliser of the Lorentz image in so(V, G_λ) is zero. A PS action on the fibre colours the graviton; the identified reading is EXCLUDED; graviweak gravi-GUTs predict charged spin two [R: BP §2.2; `prop:centraliser`, `cor:separate`] | **CLOSED, given H7.** The one way past it is H7 (massive, higher-derivative or non-local PS-charged spin two): UNTESTED, of low value, since the observed graviton is massless and neutral [R: BP §2.2]. The nearest record datum: on N's natural (5,3) class the PS-charged Kaluza–Klein spin-2 tower is tachyonic, unbounded below (Test KS, EXIT S) [R: `../../RESULTS_2026-10-16_testKS_null_direction_signature.md`; REF2 12]. *3 Nov: also excluded given 𝒦 (Lemma G) or given H0b and H2 (Lemma F), without H7 (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).* |
| **P2, via the soldering**: the one healthy field that maps V₊ onto an internal 6 (V₊ → E₊) | the soldering Φ; in its vacuum "the internal metric is … a majorant of the transported DeWitt form" | Every spin-2 part of σ is pure redundancy, so the graviton stays neutral. A kinetic term for σ gives charged spin two. The route is CLOSED on Check L, and it gives up the separated reading (an SO(10) GUT with X/Y bosons). What it selects is SO(10) → PS × D, not PS → SM [R: SOL §0, §4, §6; VBL item 12] | **CLOSED-BY-RECORD.** Through Φ, a weight sees only the internal E₊, which brings it back to P3 |
| **P3, type dictionary**: a weight on the internal (6,1,1) (or the 10), where W_B is the maximal twist | counts or energies of twisted 6s and 10s | Counts linear in the twists obey R1 on the cone. The fewest-massless-states count picks B-I-I only on the linear arena, where W_B does not hold D5 (S-lin, CONE-NECESSARY), and "nothing in the record motivates 'the fewest states'". Energetic weights with a bulk (6,1,1) or (10,1,3) have LP windows: NGE's "new model-building" (seam O2), and energetic [R: DN §2.4, §3.4; NGE l.97, l.411; VBL O2] | **CLOSED** as a principle. Counts fail (i)/S-v; energies are seam O2, MODEL-BUILDING, and break axiom 4. A rule "count only the 6" would be chosen after the fact, and its only motivation is P1 |

**Verdict: CLOSED-BY-RECORD, all three readings.**
*28 Oct (obstruction audit §4 item 3): P1's "of low value, since the observed graviton is massless and neutral" gives
the wrong reason for the grade, since it does not bear on massive or higher-derivative charged multiplets. The grade
stands on §8.4's refereed sub-door grades, and on Coleman–Mandula, which excludes a PS action that mixes with Lorentz at
any mass.*
- The pointer's appeal came from the type dictionary 6 ≅ V₊.
- In the separated reading the graviton is Pati–Salam-neutral by construction. The zero-centraliser theorem
  (`prop:centraliser`) shows that no Lorentz-commuting action exists. A non-commuting one is excluded physically only
  with BDGH, Weinberg–Witten and Coleman–Mandula (`cor:separate`), i.e. given H7 (REF2 9). *3 Nov: also excluded given 𝒦 (Lemma G) or given H0b and H2 (Lemma F), without H7 (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`).*
- So no weight can see "how a sector acts on gravity's propagating field space": in the separated reading, sectors do
  not act there.

**What this adds to seam O4** [I]. O4 asked for a non-energetic, SM-free sector weight on the cone content that "sees V₊
or the 10". This scoping says why nothing of that kind is known. A weight that sees the 6 must do one of three things:
- act on the graviton, which is closed given H7;
- go through the soldering, which is a closed route that also leaves the separated reading;
- or count or weigh declared bulk content, which is R1 on the cone, or seam O2's energetic model building.

A weight that sees the 10 is a weight on the Majorana carrier's own content, which DN §2.4 (E1–E4) already counts.

**Status of the framework search after this note.**
- All three seeds (A, B and the pointer) are CLOSED-BY-RECORD.
- The axioms (§2) stand, and they are the durable product.
- Within the two-layer shape, every route to a law for the global sector that the record can see is closed or model
  building. What stays untested is:
  - the H7 door (PS-charged spin-two physics beyond the BDGH, Weinberg–Witten and Coleman–Mandula premises). It is the
    only door through which Pati–Salam could act on a spin-two field space, so it is the literal home of the pointer.
    Its value is low;
  - frameworks not yet named (door 0).

## 8. Scoping door H7: Pati–Salam-charged massive, higher-derivative or non-local spin two (26 Oct, third request)

*The author's request: "Scope the H7 door: Pati–Salam-charged massive or higher-derivative spin-two, with the record
checks first."*

*Refereed: `working/referee.txt` (REF2), with checks in `working/referee_checks/` (fibre_colour_checks.py and its
output). It raised 3 MUST-FIX, 7 SHOULD-FIX and 4 MINOR items, all accepted. The first draft's data closure (§8.3) and
its proposed record change are withdrawn; §8.5 lists the dispositions.*

### 8.1 What H7 is, and what it is used for [R]

- **The hypothesis** (BP §1.3, H7). It bundles the three spin-two no-go theorems used in `cor:separate`:
  - BDGH: local, Poincaré-invariant, at most two derivatives, with a ghost-free Pauli–Fierz limit;
  - Weinberg–Witten;
  - Coleman–Mandula.
- **Its one use** (BP §2.2, NG-G2). It is the physical step behind "a Pati–Salam action on the fibre would colour the
  graviton". It turns H6's second way (PS on V, not commuting with Lorentz) from a structural statement into a
  physical exclusion: "CLOSED, given H7".
- **Its status:** UNTESTED, "of low value: the observed graviton is massless and neutral" (BP §2.2). The
  signature-transition referee noted that "an auxiliary massive spin-2 (ghost) formulation is not covered"
  (`../signature_transition_2026-10-13/working/referee_report.txt` l.284; REF2 14).

### 8.2 Record checks

| sub-door | what the record has | source |
|---|---|---|
| PS-charged spin two from the soldering field σ | "A kinetic term for sigma … Every such form (the DeWitt family G_λ) is indefinite. That gives ghosts or, with a Fierz–Pauli structure, charged spin-2 fields": Trap 1, localised | SOL L5, P4, §4 |
| massive PS-charged spin-two towers (Kaluza–Klein) | the KK spin-two modes on N carry PS quantum numbers (REF2 12). On N's natural (5,3) class "the spin-2 operator is ultrahyperbolic, with a tower unbounded below" (on-shell by Bachas–Estes, referee (d)). Health needs "a Riemannian Pati–Salam-invariant metric on N, which is neither in G's class nor Lorentz-invariant", i.e. declared | Test KS (RESULTS_2026-10-16, EXIT S; referee l.150–156, l.191); KK line: H11† MODEL-BUILDING (BP §3.1) |
| higher-derivative spin two | H0a's dead list (Lee–Wick, fakeons, Krein-negative sectors) concerns the gauge-sector lock, not spin two. Stelle's massive spin two is a ghost and PS-neutral. A PS-charged higher-derivative spin two was never tested (REF2 7) | BP §2.9; HLS loopholes l.193 |
| gravi-GUTs (PS on the fibre) | graviweak gravi-GUTs predict charged spin two; the identified reading is EXCLUDED | BP §2.2 (CGB rows 1, 14) |
| the charged-graviton fact | "the colour generators [sit] on the spatial shear and stretch modes f_ij, t_i (the 6 of SO(6), which is 3 ⊕ 3̄ of colour)", and gauge invariance of the gravitational action forces the bundle to be separate | design report, Fact 2 |
| an observer route | a non-Lorentz-commuting PS action on V needs a pointwise majorant, i.e. a frame field. That is H0b, with `rem:observers`'s c₁ ≈ 2 × 10⁻⁹–6 × 10⁻⁶ against \|c₁ + c₃\| ≲ 10⁻¹⁵ (REF2 5) | BP §2.2, §2.9 |
| charged massive spin-two consistency literature | not in the record. The referee confirmed by web search that Porrati–Rahman find an intrinsic cutoff tied to Velo–Zwanziger acausality (arXiv:0801.2581, 0809.2807, 0812.4254; abstracts only, and for abelian charge). The scaling Λ ~ m e^{−1/3} and Argyres–Nappi are not checked (REF2 8) | — |

### 8.3 A data closure? It needs a Coleman–Mandula-type premise [I, after the referee]

The first draft argued:
1. so(6) ≅ su(4) acts on V₊ as the 6, with no colour singlet;
2. the tensor modes lie in V₊;
3. so they would be colour triplets, which cannot couple linearly to the colour-singlet T_μν of matter;
4. observed sources are colour-neutral;
5. so H6's second way is CLOSED (data), "independent of H7, whatever the dynamics".

Steps 1–2 hold. The referee verified them numerically: the inertia is (6,4); V₊ is the five traceless spatial modes
plus the lapse-like mode diag(1, ⅓, ⅓, ⅓); su(3) ⊂ so(V₊) has no singlet in V₊; and h₁₁ − h₂₂ and h₁₂ lie in the
standard majorant's V₊. One qualification (REF2 11): that holds in the majorant's own frame. A boost gives the tensor
modes a V₋ component, but their V₊ component never vanishes, so the colour step is unaffected.

**Two steps fail (REF2 1, 2).**
- **Step 3's premise is false under the action assumed.** If PS acts on V it acts dually on Sym²T, where T^μν lives.
  The referee found dust at rest, moving dust and radiation all non-singlet under the fibre su(3). Only η^μν, the
  vacuum-energy source, is a singlet.
  - Structurally: uu has G-norm 1 + λ = ½ > 0, so it has a V₊ component for every majorant.
  - A contradiction with data needs an extra premise **(P)**: the PS that acts on V acts on matter only through
    internal indices, commuting with Lorentz.
  - (P) is Coleman–Mandula's content for the matter sector, read off QCD. So the argument is not independent of H7. It
    is design-report Fact 2(a), with the matter coupling in place of the Einstein–Hilbert kinetic term.
- **"The tensor modes would be colour triplets" is not well defined.**
  - su(3) maps the two TT modes onto all of V₊, and a rank-4 part of that image lies outside the six-dimensional
    on-shell space (TT plus gauge).
  - So PS on V does not act on the graviton's physical states. For GR-like dynamics this is Fact 2(a) again.
  - In the massive case the rest-frame V₊ (5 + 1 polarisations) makes PS a Gürsey–Radicati-type spin-flavour
    symmetry, which is exactly what Coleman–Mandula forbids. "Whatever the dynamics" is unsupported.

**Scope (REF2 4).** BP's H6 also covers gl(V) actions. The 8 ⊕ 1 ⊕ 1 embedding has SU(3) singlets. A weak-only action
(so(4) on V₋) escapes the triplet argument entirely: the TT modes are so(4)-neutral, and the static Newtonian field can
be gauged fully into V₊.

**What survives** [I]. A conditional statement:
- given (P), PS on the observed graviton's fibre conflicts with colour-neutral gravitational sources, for the 6-embedding
  of su(4);
- this restates Fact 2 with a data-facing premise. It does not replace H7.

The record's own data route for this door is already there: the observer (H0b) and `rem:observers` bound in BP §2.2
(REF2 5).

### 8.4 What dropping H7 can add, and its grade

| sub-door | grade | reason |
|---|---|---|
| PS on the observed graviton's fibre (H6's second way) | **CLOSED, given H7**, as the record has it | §8.3. A "CLOSED (data, given (P))" version is possible, with (P) in place of H7's Coleman–Mandula clause, but it is not independent of H7 (REF2 3). The observer route H0b is the record's data closure for the frame-field part |
| massive PS-charged spin-two towers (KK, strings) | **MODEL-BUILDING** | H11† or the UV screens (strict K2 plus J2). The record's natural KK class is unhealthy (Test KS EXIT S); healthy towers need a declared metric. A charged massive spin two has an intrinsic cutoff near its mass (Porrati–Rahman, abelian case, abstracts checked), so it comes with a tower, i.e. a UV completion. *29 Oct (Test FPS, `../h7_sigma_fp_2026-10-29/NOTE.md`): the premise is now computed for the PS charges, with the Porrati–Rahman, Deser–Waldron and Argyres–Nappi texts read. At tree level, with the best dipole, a PS-charged massive spin two reaches the unitarity bound at √s ≤ 5.2 m, E_U ≈ (3.7–4.3) m g^{−1/3}. The grade is unchanged* |
| PS-charged spin two from the soldering's σ | **CLOSED (tested; Part V exact)**, 29 Oct (Test FPS). Before: **part of the H7 door itself** (UNTESTED), not CLOSED-BY-RECORD (REF2 6) | SOL L5's ghost branch is Trap 1. Its Fierz–Pauli branch ("charged spin-2") is excluded only by H7, so with H7 dropped it is the door. *29 Oct (Test FPS, `../h7_sigma_fp_2026-10-29/NOTE.md`; frozen, run, refereed). For constant classical vevs and the positive internal metric δ_AB (condensate vacua not covered), the FP branch has no Lorentz-invariant soldered vacuum. An invertible σ₀ leaves no internal generator unbroken (at most an so(3) locked to spatial rotations survives), and the Lorentz-invariant vacua have rank ≤ 1. Its content is a 10-plet of massive spin two with fixed PS charges, with PS broken by declared fields. At tree level in the class tested (FP plus minimal coupling plus one optimised dipole per gauge factor) it has no window: tree unitarity of h h̄ → VV fails at √s ≤ 5.2 m, for 1 TeV ≤ m ≤ 10¹⁷ GeV. It joins the towers row (MODEL-BUILDING)* |
| higher-derivative PS-charged spin two | **UNTESTED** (REF2 7) | expected ghosts (Stelle-type), but H0a's record tests concern the gauge-sector lock, not spin two. *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md` §3.5, refereed twice): CLOSED, given H0a, with Feynman's prescription; its fakeon branch is untested and bounded at MODEL-BUILDING, in H7b.* |
| non-local PS-charged spin two | **UNTESTED, with no candidate** | — *3 Nov: the creative round's Konstein–Vasiliev candidate, MODEL-BUILDING / CLOSED as a source of numbers (`../creative_round_so10_2026-10-29/NOTE.md` §3.10; doors H4/H7 note §3.5).* |

**Bearing on the pointer and on the framework search.** Unchanged in substance.
- Whatever H7's door contains, a sector weight that "sees V₊" through it would be a Casimir energy or a count of
  declared PS-charged spin-two content.
- That is energetic or counting (§7, P3), so the pointer stays closed.
- H7 stays UNTESTED, and there are still four untested doors (H4, H7, H10, H17).
  *29 Oct (Test FPS): still true. H7 stays UNTESTED through its higher-derivative and non-local rows, after σ's row
  above was closed.* *3 Nov (`../doors_h4_h7_scoping_2026-11-03/NOTE.md`, refereed twice): H7 is now split: H7a, the record's uses, CLOSED (theorem), given 𝒦; H7b, PS-charged spin-two content, MODEL-BUILDING. H4 is CLOSED (data), given 𝒦, so the one untested door left is H10.*
- **No record change is proposed.**

### 8.5 Referee dispositions

| REF2 | grade | disposition |
|---|---|---|
| 1, 2 | MUST | accepted: §8.3 rewritten; the "independent of H7" claim withdrawn |
| 3 | MUST | accepted: the proposed record change is withdrawn; H7 stays UNTESTED |
| 4 | SHOULD | accepted: the scope paragraph in §8.3 (gl(V) embeddings, weak-only action) |
| 5 | SHOULD | accepted: the observer route row in §8.2 and the §8.3 last line |
| 6 | SHOULD | accepted: σ row regraded |
| 7 | SHOULD | accepted: higher-derivative row regraded UNTESTED |
| 8 | SHOULD | accepted: the literature row and the §8.4 towers row |
| 9 | SHOULD | accepted: §7 verdict wording on `prop:centraliser` |
| 10 | SHOULD | accepted: §7's "CLOSED, given H7" stands. §0 and §6 needed no change (they do not mention §8); this note's earlier §8 claim is withdrawn |
| 11 | MINOR | accepted: the boost remark in §8.3 |
| 12 | MINOR | accepted: §7's Test KS citation now cites the RESULTS file |
| 13 | MINOR | moot: step 4 of the old argument is withdrawn |
| 14 | MINOR | accepted: §8.1 citation |

## 9. A rigidity-first framework: the target, a survey, and the first kill test (26 Oct, fourth request)

*The author's request: "Start a rigidity-first framework design: add a section to the design note stating the rigidity
target, survey known sources of rigidity against strict K2 and the axioms (record checks first), and name the first
kill test." Unrefereed. Literature marked [L, memory] is not checked here.*

### 9.1 Why rigidity, and the target

- **The fork** [R: the 19 Oct meta-lesson; §2 axiom 4]. A vacuum-selecting law can do one of three things: remove
  vacua, act through history, or fix couplings rigidly.
  - The first two are heavily mined: DN classes (c), (d) and (e); the cosmology brainstorm; seeds A and B (§5).
  - Rigidity was met only through specific candidates, which are rows 3–5 and 7 below. It was never pursued as a
    design goal.
  - Rigidity is also the only one of the three that meets axiom 5 by construction. The other two at best change the
    *kind* of input (COS §10.2; ODS §0).
- **The rigidity target.** A layer-two structure 𝓡 such that:
  - (T1) 𝓡 has no continuous free parameter beyond one dimensionful scale (dimensional transmutation is allowed);
  - (T2) the consistency of 𝓡 fixes at least one dimensionless quantity of the layer-one theory that generic LR-PS
    leaves free. Examples: a gauge-coupling relation at m_R, a Yukawa (M_t), or the sign that selects the vacuum orbit
    (the bit);
  - (T3) 𝓡 carries strict K2: no superpartner, gravitino or gauge-neutral fermion at any mass. Extra fermions must sit
    in odd-quadrality PS representations (c = −1), so adjoint fermions are excluded;
  - (T4) 𝓡 meets axioms 1–5. In particular "rigid" must mean *fixes a value*, not *filters* (consistency filters, VBL
    item 6).
- **A weaker target, worth stating.** The bit is a single sign. A structure that fixes only that sign, and no
  magnitude, would already meet T2.

### 9.2 Survey of known sources of rigidity

| # | source | how it fixes parameters | strict K2 | record status | verdict |
|---|---|---|---|---|---|
| 1 | supersymmetry (N ≥ 1; maximal supergravity's rigid E7(7)/SU(8)) | multiplet structure and holomorphy; N = 8 fixes all couplings | **fails**: superpartners and the gravitino; K2′ readmits only generic gauged matter parity | K2N §8; GBM-C C1; SPEC K2 | **CLOSED (K2)** |
| 2 | string vacua without moduli (heterotic, type 0′, asymmetric orbifolds) | couplings are moduli vevs; freezing them fixes couplings | level 1: the breaker is a (4̄,1,2) → fails; type 0′ carries only K2′ | level 1 and SUSY strings closed; type 0′ vacuum runaway; DFP 2026 asymmetric orbifolds freeze moduli, but only at level 1; heterotic odd levels FEASIBLE, narrowly ((5;5,5)), nothing built | K2N; GBM-C C3–C4; HLC; VBL O20 | **OPEN but EMPTY** (months) |
| 3 | the spectral action (one trace fixes unification and the sum rule) | one function f; relations among gauge, Yukawa and Higgs couplings | ✓ | the sum rule excluded three times; Test A DEAD (M_t 181.7); the lock; four closures plus the partner-slope lemma | BP NG-V1; DIP; `../partner_slope_lemma_2026-10-25/` | **CLOSED (tested)** |
| 4 | hidden Kac–Moody symmetry (E10, E11) | the algebra fixes forms | ✓ | E11 fixes λ = −½, but its 4D internal group is SU(8), not PS; K(E10) CLOSED by level parity | BS E-series addendum; VBL item 11 | **CLOSED** |
| 5 | gravitational asymptotic safety; Planck-scale criticality (MPP) | boundary data at a fixed point fix the quartic and the top | ✓ | Test M PASS-SHARP at M̄_Pl but generic; T4 FAIL; the λ_s squeeze; AS flattens the potential; the CW scale is ×1.9 × 10⁵ off | QGB scoping; BP H24† CLOSED (tested) | **CLOSED (tested) / generic** |
| 6 | **gauge–Yukawa asymptotic safety** (Litim–Sannino; "Safe Pati–Salam", Molinaro–Sannino–Wang, PRD 98 (2018) 115007) | an interacting UV fixed point of gauge, Yukawa and quartic couplings; UV-safe trajectories fix coupling *ratios*, and the IR keeps only the relevant directions | ✓ if the added vector-like fermions are in odd-quadrality reps (e.g. 4, 4̄); adjoint fermions are excluded | **examined only as a compositeness rescue** ("not a source of the force fields", HLSL f4). Never examined as a source of rigidity [R: grep] | HLSL l.226–232 | **CLOSED: fixed order (tested, with residue); large N_F (literature: not established)** (until 10 Nov: "UNTESTED as rigidity: the survivor") *3 Nov: at two-loop gauge, one-loop Yukawa order, the fixed-order branch is CLOSED for strict K2's content in the tested class K, the bases plus odd-quadrality vector-like (4, j_L, j_R) with j ≤ 1. It is certified for B0 and B0 + V1–V5, tested for the rest (no N_UV fixed point found), and three all-class mixtures are UNDECIDED (Test SPS-F, §9.7). The large-N_F branch is untested.* *10 Nov: the large-N_F branch was scoped on the literature and refereed (`../large_nf_scoping_2026-11-10/`): CLOSED (literature). Its fixed point is a zero of the leading-order 1/N_F beta function at K\* = 3, where the 1/N_F term equals the leading term. Existence is not established: disfavoured, not refuted. Nothing beyond leading order is computed for a non-abelian group, the partial 1/N_F² information has a pole below K = 3, the one lattice study did not reach the coupling, and the proposers' 2025 papers call it undecided and scheme-fragile. Nothing controlled can be computed on it. If it were granted, a strict-K2 model (B0 plus at least 10 parity pairs of Dirac (4,2,1) + (4,1,2)) would fix most quartics at a chosen fixed point but is MODEL-BUILDING: it adds N, the representations, M_V and the choice of fixed point, loses the record's numbers above m_R, and uses nothing of the bundle. No declared input moves. It reopens on a non-abelian 1/N_F² beta function with a surviving zero, or a lattice zero.* |
| 7 | reduction of couplings; quasi-fixed points (Zimmermann; Pendleton–Ross) | RG-invariant relations among couplings | ✓ | the compositeness quasi-fixed-point seesaw is DEAD (M_t ≈ 67–137 GeV); the minimal-rep ladder 1.7: "expect an undershoot" | majorana_mechanisms SYNTHESIS M1; minimal_rep §1.7 | **CLOSED (tested)** for the top; other relations not examined. *10 Nov: the 37 quartics examined at one loop for strict K2's content with the bidoublet, in both regimes, refereed. Strong coupling (Test IRU, `../ir_universality_2026-11-09/FRAMEWORK.md` §5): no stable infrared-free fixed ray, and the outcome depends on the start (IRU-SPLIT; D5 first in 1 of 48). Gauge-anchored (Test QFP, `../quartic_qfp_2026-11-10/FRAMEWORK.md` §4): no real zero of the quartic beta function at the record's couplings, by certificate, and no fixed ratio c = ρh (QFP-NONE). A coupling-ratio statement: an infrared-stable zero exists only when the Yukawa couplings dominate (f above about 3.6 at W1's gauge couplings), and its potential is unbounded with D5 high. No input moves. **CLOSED (tested)** for the quartics at the record's couplings; not examined: two loops, other content.* |
| 8 | finiteness (finite unified theories) | all β-functions vanish, so couplings are fixed | **fails**: the realistic finite theories are N = 1 SUSY [L, memory]; no non-SUSY 4D finite theory with scalars is known [L, memory] | QGB scoping l.109, l.291 (finiteness only as a condition for a = c) | **CLOSED (K2) / no candidate** |
| 9 | exceptional or division-algebra structures (octonions, Jordan algebras) | the algebra fixes representations; claims of mass ratios exist | ✓ | kinematic; Boyle–Farnsworth builds no action; the CFS–octonion bridge folds into door 0's CFS; Singh's mass-ratio claims are outside scope [L, memory] | GBM A7a; ASA L7 | **CLOSED-BY-RECORD (kinematic)** |
| 10 | anomaly cancellation (gauge, mixed, Dai–Freed) | fixes charges and content | ✓ | "a filter, not a selector"; fixes no coupling | VBL item 6; TOP §6.4 | **CLOSED (filter)** |
| 11 | topological and discrete gauge theories, TQFT | no continuous parameters | ✓ | topology projects and never selects; Levin–Wen emergence is OPEN-GENERIC | VBL items 3, 10 | **CLOSED** as a source of numbers |
| 12 | bootstrap: conformal islands, S-matrix, positivity bounds | consistency fixes CFT data, or bounds Wilson coefficients | ✓ | not in the record (grep: no "positivity bound"). [I] Positivity bounds constrain derivative operators, but the bit is the sign of a non-derivative quartic. No isolated 4D gravitating massive theory is known | — | **UNTESTED, low** *14 Nov (record update): now CLOSED (filter; literature, unrefereed): `../positivity_bounds_scoping_2026-11-11/NOTE.md` §0 (b61de89), after `../positivity_vacuum_scoping_2026-10-29/NOTE.md` §3, CLOSED on paper as a vacuum selector (unrefereed; 11c6035). Positivity bounds do not see the renormalisable quartic.* |
| 13 | integrability | infinitely many conserved charges fix the S-matrix | — | 2D only | — | **N/A** |
| 14 | swampland, weak gravity | inequalities | ✓ | "Swampland: CLOSED-NEW as a selector" | VBL item 6 | **CLOSED (filter)** |

### 9.3 Reading [I]

- **The gap is specific.** Of fourteen sources, the ones that fix values (not filters) in four dimensions with
  gravity split three ways:
  - they need supersymmetry, so strict K2 excludes them (1, 8);
  - they are strings, unbuilt under strict K2 (2);
  - or they are fixed points of the RG.
- **Of the fixed points:**
  - the gravity and criticality side (5) and the quasi-fixed-point top (7) are tested and closed, or generic;
  - the spectral action (3) is closed;
  - the gauge–Yukawa side (6) has not been tested as rigidity.
- **So within known physics the rigidity route reduces to one question**: does a gauge–Yukawa UV fixed point, with
  strict K2's content, fix anything the declared theory leaves free?
- **If not**, the statement "the missing framework is a non-supersymmetric source of rigidity, which known physics
  does not supply" becomes a sharp, recordable result. It would sharpen SPEC's outer-theory specification.
- **Genericity caveat.** Safe PS is generic PS model building (S4). A pass would meet axiom 5 (fewer inputs). It would
  count as specific to the bundle only if strict K2's forced content changes the fixed point's predictions:
  - the triplet-only breaking Higgs (10,1,3) (K2N-G2);
  - no gauge-neutral fermions;
  - odd-quadrality vector-like fermions.

### 9.4 The first kill test: Test SPS (safe Pati–Salam as a source of rigidity), named, not run

- **Question.** In the gauge–Yukawa asymptotic-safety class with strict K2's content, does the UV fixed point leave
  fewer free IR parameters than generic LR-PS? And does it fix any of the following?
  - (a) the gauge relation at m_R: α₃/α₂ = 1.12 at m_R = 4.52 × 10¹³ GeV [R: minimal_rep §1.6, Test LR];
  - (b) the top Yukawa: M_t = 172.57 GeV within the record's theory tolerance;
  - (c) the sign of the orbit-selecting quartic, i.e. whether the fixed point's quartic sector lies on the D5 (Li)
    side. This is the bit itself.
- **Content.** One 16 per family. The breaking Higgs (10,1,3) (+ (10̄,3,1) with LR parity) and the (1,2,2); the
  (15,2,2) optional. N_F vector-like fermions in odd-quadrality reps only.
- **Kill conditions** (any one):
  - K-a: no interacting UV fixed point with strict K2's content (for example, it exists only with adjoint or
    gauge-neutral fermions);
  - K-b: the number of relevant directions at the fixed point is at least the number of layer-one couplings it is
    meant to fix, so there is no reduction;
  - K-c: the predictions (a) or (b) fall outside their tolerances, or the fixed point's quartic sector lies on the
    anti-Li side for (c);
  - K-d (genericity): the same predictions hold with the product form, i.e. with a (4̄,1,2) breaker and no K2 content
    restriction. Then the result is generic LR-PS, not the bundle's.
- **Record checks to do before any computation:**
  - read Molinaro–Sannino–Wang 2018 and the Litim–Sannino line in full (HLSL cites only the title);
  - check whether their vector-like content is odd-quadrality;
  - check whether any relevant direction count is reported;
  - grep the record for any later use of "Safe PS".
- **Cost and prior.** About a day of reading, then a one- or two-loop fixed-point computation (a few days). Prior:
  low, about 10 %.
  - Large-N_f fixed points typically leave the quartics and some Yukawas relevant, which would trip K-b [L, memory].
    *10 Nov: not so in MSW's samples. Its Table 5 has one or two of six active quartics relevant and every Yukawa
    coupling irrelevant; K-b would not trip on the set (`../large_nf_scoping_2026-11-10/`, refereed).*
  - Most conditions would also be generic (K-d).
- **What either outcome buys:**
  - a pass on (c) would be the first non-energetic, non-declared source of the bit the record has seen;
  - a kill closes the last known source of rigidity, and turns §9.3's gap into a result.

### 9.5 Test SPS: the pre-computation checks (26 Oct, fifth request)

*The author's request: "Do Test SPS's pre-computation checks: read Molinaro–Sannino–Wang 2018 and the Litim–Sannino
line, check odd-quadrality content and relevant-direction counts, grep the record for Safe PS, then report before any
computation."*

*Sources:*
- *[L, ar5iv full text via WebFetch] MSW = Molinaro–Sannino–Wang, "Safe Pati–Salam", arXiv:1807.03669, PRD 98 (2018)
  115007.*
- *[L, ar5iv full text, first 100k characters] LS = Litim–Sannino, "Asymptotic safety guaranteed", arXiv:1406.2337.*
- *[L, abstract only] ADSTW = Antipin–Dondi–Sannino–Thomsen–Wang, arXiv:1803.09770, PRD 98 (2018) 016003; PV =
  Pinoy–Vatani, "Probing Large N_f Through Schemes", arXiv:2507.16504 (July 2025).*

*The extractions were made by a summarising fetch tool. The table numbers are as it reported them, and MSW's Table 5
extraction was garbled, so the relevant-direction counts below should be checked against the PDF before any use.*

**1. The record.** "Safe Pati–Salam" appears once, in HLSL l.226–232 (f4), judged only as a compositeness rescue: "not
a source of the force fields". The other two grep hits are bibliography lines inside saved literature
(`missing_ingredients_2026-09-22/working/stage4/lit/`). **Confirmed: never examined as a source of rigidity.**

**2. MSW's content against strict K2.** c = exp(3πi(B−L)); strict K2 needs c = −1 on every fermion and c = +1 on every
boson.

| MSW field | PS rep | B − L | c | spin | strict K2 |
|---|---|---|---|---|---|
| PS-breaking scalar φ_R | (4,1,2) | 1/3 | −1 | 0 | **violates** (K2N-G1: no elementary (4̄,1,2)/(4,1,2) at any mass) |
| bidoublet Φ | (1,2,2) | 0 | +1 | 0 | ✓ |
| seesaw singlet N_L | (1,1,1) | 0 | +1 | ½ | **violates** (gauge-neutral fermion) |
| vector-like fermions | (4,1,1) | 1/3 | −1 | ½ | ✓ |
| vector-like fermions | (1,3,1) | 0 | +1 | ½ | **violates** |
| vector-like fermions | (1,1,2) | 0 | +1 | ½ | **violates** |
| vector-like F | (10,1,1) | 2/3 | +1 | ½ | **violates** |

- **The published model fails strict K2 five times** (kill condition K-a for MSW as published).
- A strict-K2 version would need all of the following, and none of it is built:
  - the (10,1,3) breaker;
  - no singlet fermion (ν_R is already in the 16);
  - every SU(2)-charged vector-like fermion in odd-quadrality reps, such as extra (4,2,1) and (4,1,2) vector-like
    families.

**3. Relevant directions and what is predicted.**
- **MSW.**
  - The gauge fixed point is universal at large N_F ("always occurs at A_i = 3").
  - Table 5 reports one relevant quartic in its fullest scenario and two in the next, of six active quartics; three
    are set to zero by hand; every Yukawa coupling is irrelevant. *10 Nov: verified against the ar5iv full text
    (until then: "one or two relevant scalar directions per scenario (garbled; to verify)").*
  - IR values are matched by choosing trajectories and the three integers (N_F2L, N_F2R, N_F4), e.g. (40, 150, 200)
    or (32, 108, 56).
  - The top Yukawa comes out at y = 0.614 against the required ≈ 0.66: "close", not a sharp prediction.
  - Both CP-even Higgs masses are "phenomenologically too light" unless a free m₁₂ is added.
  - The bottom needs a free M_F ≈ 239 TeV, and v_R is chosen (2000 TeV, ~10⁴ TeV).
  - Of 30 fixed-point candidates, 5 survive vacuum stability. **In practice MSW accommodates; it does not fix values.**
- **LS** (the controlled perturbative case): SU(N_C) with N_F fundamental fermions and a gauge-singlet N_F × N_F matrix
  scalar, in the Veneziano limit, with ε = N_F/N_C − 11/2 small (convergence radius ε ≈ 0.117).
  - The physical fixed point FP1 has **one relevant direction** (gauge) and three irrelevant ones. So the Yukawa and
    both quartics are fixed functions of the gauge coupling along the UV-safe trajectory.
  - **The quartic signs are fixed: single trace α_h* > 0, double trace α_v* < 0, with α_h* + α_v* > 0.**
  - This is genuine rigidity: one free parameter (c₁) for the whole gauge–Yukawa–scalar system.
- **The robustness of large-N_F fixed points.**
  - ADSTW (leading 1/N_f) report a semisimple gauge-fermion fixed point "repulsive in all couplings". In their
    usage, for flow towards the infrared, repulsive means relevant: every gauge coupling is a free infrared
    parameter, and they give the point a two-dimensional critical surface for two gauge factors. So the gauge
    sector fixes no relation. Rigidity could come only from quartic and Yukawa couplings that are irrelevant there
    (MSW Table 5). *10 Nov: corrected. The earlier reading, "no relevant direction, which would be maximal
    rigidity", was the wrong way round (`../large_nf_scoping_2026-11-10/`, refereed).*
  - PV (2025): "at most one renormalization scheme can preserve the dominance of the leading contribution". Their
    conclusion is that leading-order large-N_F fixed points (MSW's technique) are not robust without resummation or
    non-perturbative control.

**4. Reading [I].**
- **Rigidity exists in this class, but only in the controlled LS-type regime, and it is real there.** One relevant
  direction, with Yukawas and quartic signs fixed. That is the T1–T2 property §9.1 asks for, and it includes fixed
  quartic signs, which is the bit's type of datum (target (c)).
- **Three obstacles for the bundle**, all visible before computing:
  - (O-i) **Content.** LS's scalar is a gauge-singlet flavour matrix. The bundle's bit lives in the PS-charged
    (10,1,3) Majorana condensate. A PS analogue needs the (10,1,3) Yukawa-coupled to odd-quadrality vector-like
    fermions, in a Veneziano-type window for SU(4) × SU(2)² at once. Nothing like that is built, and whether a
    controlled window exists for a semisimple group with this matter is the first question.
  - (O-ii) **The record's own fits would be lost.** Tens to hundreds of extra vector-like fermions change all the
    running. Test LR's m_R = 4.52 × 10¹³ GeV, α₃/α₂ = 1.12 at m_R, Test M and the BAU tests all assume the minimal
    content. Targets (a) and (b) would have to be recomputed in the new content and would no longer be the record's
    numbers.
  - (O-iii) **The input count.** The vector-like multiplicities are free integers, chosen to fit in MSW. Continuous
    couplings trade for integers. That is fewer *continuous* inputs, but they are still chosen, and they are not
    supplied by the bundle (K-d genericity).
- **On target (c) specifically.** LS's sign pattern (single trace positive, double trace negative) is the opposite of
  what the record's window theorem needs on the linear arena (a net negative single trace and a positive double
  trace; NAS §1). This is suggestive only: the field and the traces are different objects.

**5. Status of Test SPS.**

| kill condition | pre-check result |
|---|---|
| K-a (no fixed point with strict-K2 content) | **MSW as published: fails strict K2** (5 fields). For a strict-K2 version, unknown: it has to be built |
| K-b (relevant directions ≥ couplings to fix) | LS-type: no (1 relevant). MSW: no on the set (1–2 of 6 quartics relevant; verified 10 Nov), yes for the orbit-deciding quartic in one scenario; in practice it accommodates |
| K-c (predictions miss) | not testable without the build; (a) and (b) are moved targets (O-ii) |
| K-d (genericity) | likely to trip: the content is declared, and the fixed point uses nothing from the bundle except PS and K2's restrictions |

- **Recommendation** [I]. Do not run Test SPS as named. MSW is not a strict-K2 model, so "Safe PS" as published is
  closed under the record's global form.
- The one computation with a clear question is a narrower **Test SPS-0** (about 1–2 days, prior about 5–10 %). It asks
  whether a perturbative, LS-controlled fixed point exists for SU(4) (alone, as a first step) with:
  - N_F odd-quadrality vector-like fermions;
  - a (10,1,3)-type scalar Yukawa-coupled to them.

  If it exists, which sign pattern do its single-trace and double-trace quartics take?
  - If no controlled fixed point exists, rigidity without supersymmetry has no known source compatible with strict K2.
    §9.3's gap is then a result.
  - If one exists with the D5-side sign pattern, that is the first non-energetic, non-declared lead on the bit, at
    the cost of O-ii and O-iii.

Sources: [arXiv:1807.03669](https://arxiv.org/abs/1807.03669), [ar5iv 1807.03669](https://ar5iv.labs.arxiv.org/html/1807.03669),
[arXiv:1406.2337](https://ar5iv.labs.arxiv.org/html/1406.2337), [arXiv:1803.09770](https://arxiv.org/abs/1803.09770),
[arXiv:2507.16504](https://arxiv.org/abs/2507.16504).

### 9.6 Test SPS-0: result (26 Oct, sixth request; frozen, run, refereed)

*Protocol and results: `../../RESULTS_2026-10-26_test_sps0.md` (its §1, with the referee dispositions in §1.1).
Scripts: `../../scripts/sps0_{common,mv,toys,run}.py`.*
- *Run 1's K4 had a check bug (D1). Run 2 passes every control.*
- *Refereed: `working/referee_sps0.txt` (REF3), with checks in `working/referee_sps0_checks/`. No MUST-FIX, five
  SHOULD-FIX and four MINOR items, all accepted. REF3 confirmed the engine independently (agreement to 10⁻¹², plus O(N),
  cubic anisotropy and scalar QED) and every fixed point.*

- **A, existence with the record-faithful content** (SU(4), one 10, N_F = 21–40 vector-like pairs, with asymptotic
  freedom lost): **NO GAUGE FP.**
  - The 10's Yukawa adds about +25 against two-loop gauge coefficients of −240 to −560.
  - REF3: the denominator is ≤ −214 for every N_F up to 10⁵, falling like −(205/12)N_F.
- **B, Litim–Sannino scalar multiplicity with gauge-charged scalars** (a flavour-symmetric matrix of 10s):
  **OUTSIDE CONTROL** (N_F = 5, ε = 1.375 against 0.117).
  - REF3 finds it fails more strongly: the two-loop denominator is about −808 and falls like N_F², so there is no gauge
    fixed point at all.
  - [I] The mechanism cannot use a (10,1,3)-type field as its Yukawa source. Litim–Sannino's scalars are gauge
    singlets for exactly this reason.
- **C, the sign question, given a gauge fixed point from a separate gauge-singlet sector: C-D5, NOT PREDICTED.**
  - **The premise is itself outside control for SU(4)** (REF3 1). The smallest ε available with fundamentals plus the
    S-sector is 0.125 > 0.117, and Litim–Sannino's control is a large-N_C statement. So Part C is conditional on a
    gauge fixed point this toy cannot supply.
  - Real, bounded quartic fixed points exist for N_S ≤ 3 coupled flavours. Every one sits on the rank-one side
    (v < 0).
  - **With ỹ not tuned away, only N_S = 1 remains** (REF3 2). For N_S = 2 and 3 the bounded fixed points need ỹ = 0,
    and ỹ is relevant there.
  - **Why the infrared sign is not predicted** (REF3 5):
    - at v = 0, β_v = 12 − N_S(a² + b²) (units of α_g²), which is negative at every bounded fixed point, so once v turns
      positive in the infrared it never returns;
    - flows from the fixed points end in the spread instability about as often as in the rank-one one (REF3: 12 against
      12; with ỹ running, 10–11 against 13–14).
- **Reading** [I, revised after REF3 3–4].
  - **Where the D5-side location comes from.** It is the fermion box (−N_S y⁴ in β_v) beating the gauge term (+12 g⁴)
    at the fixed point.
  - **What it rests on**, all of it declared or assumed:
    - declared content: one coupled flavour, a vector-like sector;
    - an assumed external gauge fixed point that SU(4) cannot itself supply in control;
    - for N_S = 2 and 3, a ỹ = 0 tuning.
  - It has no infrared consequence. It is **not** the "first non-energetic, non-declared lead on the bit" that §9.4
    reserved for a pass on (c), and this is not such a pass.
  - **Three families.** The window is not "N_S ≤ 3" in any robust sense: once ỹ is not tuned away it is N_S = 1. No
    family reading is suggested.
- **Status of the rigidity route.**
  - Within known non-SUSY rigidity sources compatible with strict K2, the gauge–Yukawa fixed-point route:
    - has no gauge fixed point of its own with the bundle's charged scalar (A, B);
    - given an external one that SU(4) cannot supply in control, places the quartic fixed points on the D5 side without
      predicting the infrared sign (C).
  - **§9.3's gap stands: no known non-supersymmetric source compatible with strict K2 makes the bit an output.** That is
    the recordable result of the rigidity-first survey.
  - What would change it: a fixed point with no relevant quartic direction on the D5 side (a "PREDICTED" C-D5), in a
    model that supplies its own controlled gauge fixed point. The full (10,1,3) with SU(2)_R and family indices, or
    two-loop quartic terms, are the remaining model-building options, with low priors.
    *3 Nov: the full (10,1,3), with SU(2)_R and family indices, is Test SPS-F (§9.7). At fixed order no fixed point
    found satisfies the UV condition, and three all-class mixtures are UNDECIDED.*

### 9.7 Test SPS-F: result (2–3 Nov; frozen, run, refereed twice)

*Protocol, code and report: `../safe_ps_full_2026-11-02/`. PROTOCOL.txt was frozen 2 Nov 05:48 (sha256
af2905e7…30da). REPORT.txt is refereed twice (referee.txt, all items accepted).*

- **Question.** At two-loop gauge, one-loop Yukawa order (the Litim–Sannino-type branch), does strict K2's full
  Pati–Salam content have a gauge–Yukawa fixed point that is the UV limit of a theory with nonzero infrared gauge
  couplings?
  - Bases: B0 = (10,1,3) + (10̄,3,1) + (1,2,2) with three families; BSr and BSc = B0 plus a real or complex (15,2,2).
  - Extensions: odd-quadrality vector-like (4, j_L, j_R) with j ≤ 1, up to 64 copies. 225 contents in all (class K).
- **Key fact.** b_L = b_R ≤ −11/3 for every content (NC §2.1). So each SU(2) needs its Yukawa shift to outweigh its
  two-loop gauge terms. So does SU(4) wherever it, too, is not asymptotically free (BSc and many extensions). These
  conditions together are N_UV.
- **Result: SPS-F-DEAD with residue.**
  - Certified, for every Yukawa tensor, by an LP bound with exact rational certificates: B0 (z* = −3557/42, as
    predicted by hand) and B0 + any single class V1–V5, 61 contents.
  - Tested: the (15,2,2) bases (also with general 3 × 3 flavour matrices), V6 and every other extension, in a
    democratic flavour ansatz with one multiplicity ρ.
    - No fixed point found satisfies N_UV.
    - The closest tested content is BSr, with best min L −115.47. B0, certified at −84.69, has best min L −89.0
      among the fixed points found.
  - UNDECIDED: the three all-six-class mixtures at N = 2, where the ansatz does not close.
  - In V6 contents one SU(2) condition can hold alone, at a corner of the coupling simplex. The other then fails by
    more than 500. No solution found satisfies both.
- **Mechanism** [I].
  - The triplet carrier removes the SU(2)s' asymptotic freedom and supplies most of their two-loop terms.
  - Its Yukawa shift is capped by Lemma P's wave-function terms: at most 14 % of the two-loop terms at B0's optimum.
  - At the V6 corners a single SU(2)'s shift can exceed its two-loop terms (ratio up to 1.151). The factor whose
    coupling is nonzero then fails.
  - SPS-0's [I] ("the mechanism cannot use a (10,1,3)-type field as its Yukawa source") now holds for the full group
    and content.
- **Reading.**
  - K-a trips for every content outside the residue. No declared input moves.
  - §9.3's one question is answered for the fixed-order branch. Within weakly coupled, fixed-order 4D gauge–Yukawa
    theory with strict K2's content, both perturbative kinds of UV fixed point are closed, for class K and with the
    residue: the Gaussian one (TAF, NC §2.1) and the interacting one (here).
  - Elsewhere in §9.2:
    - row 5 is closed as tested, otherwise generic;
    - still not closed are row 2 (open but empty), row 7 beyond the top ("other relations not examined") and row 12
      (untested, low). *10 Nov: row 7 is now tested for the quartics at the record's couplings (Tests IRU and QFP;
      see the row). Row 12 was closed as a selector on 9 Nov (`../outside_search_2026-11-09/NOTE.md`, row 15).*
  - Not tested:
    - the large-N_F branch (MSW; set aside in §9.5). *10 Nov: CLOSED (literature), refereed; see row 6.*
    - strong coupling, and orders beyond two-loop gauge, one-loop Yukawa;
    - new scalars;
    - vector-like representations beyond 4 and 4̄, and mixtures other than the registered ones;
    - flavour structures beyond the single-ρ ansatz, except on the bases;
    - spins above 1. The registered estimate does not exclude SU(2)_R spin ≥ 5/2.
  - K-d: the obstruction belongs to triplet breaking, which strict K2 forces. B0 is the classic minimal left–right
    model, and the product form is asymptotically free (NC §2.1).
