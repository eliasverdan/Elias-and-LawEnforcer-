# Scoping: the superspace idea (27 October 2026)

*The author's request (27 Oct): "lets check the superspace idea thoroughly". The idea was offered the same day as
unrestricted speculation, in answer to "what do you think the dynamical theory or structure come from?".*
- *Not a frozen protocol. The computations in `working/superspace_checks.py` (output alongside) are scoping checks.*
- *Literature pass: `working/B_literature.txt`, by a subagent, with each claim tagged.*
- *Refereed: an independent referee re-derived every numerical claim with its own code (`working/referee.txt`, checks
  in `working/referee_checks/`). It found 4 MUST-FIX, 9 SHOULD-FIX and 10 MINOR items, all accepted and applied in
  this version (§7). The verdict stands.*
- *Aliases:*
  - *DR = `../design_report.md`; RD = `../../NOTE_2026-09-17_dynamical_routes.md`;*
  - *SMJ = `../../NOTE_2026-09-16_sm_from_complex_structure.md`; QG = `../../RESULTS_2026-09-18_qg_tests.md`;*
  - *CC = `../covariant_contours_2026-10-15/NOTE.md`; ST = `../signature_transition_2026-10-13/NOTE.md`;*
  - *A1 = `../missing_ingredients_2026-09-22/working/A1_implications.md`;*
  - *P3 = `../missing_ingredients_2026-09-22/working/P3_structure.md`;*
  - *COS = `../cosmology_2026-10-10/BRAINSTORM.md`; FD = `../framework_design_2026-10-26/NOTE.md`;*
  - *DN = `../door_h22_sector_selection_2026-10/NOTE.md`; TD = `../time_direction_scoping_2026-10-12/NOTE.md`;*
  - *BP = `../dynamics_blueprint_2026-10/NOTE.md`; H9N = `../door_h9_redundancy_2026-10-15/NOTE.md`;*
  - *NDK = `../../RESULTS_2026-09-27_null_direction_kk.md`; KKT = `../../RESULTS_2026-09-27_kk_thresholds.md`;*
  - *LR = `../dynamics_last_round_2026-10-27/NOTE.md`.*
- *Tags: [R] record; [C] computed here; [C, ref] computed by the referee; [A] short argument here; [L] literature
  (see B_literature.txt for its own tags); [I] inference.*

## 0. The idea, as claims that can be checked

The idea as offered in chat: the dynamics lives on superspace, not on spacetime. The fundamental object is a
wavefunction on the bundle's total space (superspace with internal structure). Four claims follow from it, and the
chat named a first computation:
- **S1.** Trap 1 dissolves. The fibre's four negative directions V₋ are clocks of a Wheeler–DeWitt-type equation, not
  wrong-sign matter.
- **S2.** The big bang is a WKB branching. The wavefunction goes semiclassical along one clock, and the other negative
  directions freeze into conserved charges with the electroweak bidoublet's quantum numbers.
- **S3.** The vacuum bit is a branch label, set by the wavefunction's boundary condition (no-boundary, tunnelling), not
  by an energy.
- **S4.** Parity violation is the arrow of time seen from the fibre, since Test TT found that time reflection acts on
  the fibre as left–right parity.
- **S5 (the computation).** Take a Wheeler–DeWitt equation with the DeWitt Laplacian on GL(4)/SO(3,1), and ask whether
  its semiclassical branches separate into one clock plus frozen charges, with the PS × D stabiliser.

The pre-big-bang realisations the idea points to were also checked (§4):
- the BKL billiard;
- quantum billiards with fermions;
- the no-boundary state;
- signature change;
- third quantisation;
- the ultralocal (Carroll) limit.

## 1. Bottom line

**CLOSED.** Every claim lands on a closed door, or fails on the structure of the fibre's tangent space.
- **S1** is true only for gravity's own V₋, and there it is one clock, not four: in GR lapse and shifts are Lagrange
  multipliers (§2, §6). For matter it is one of three closed routes:
  - door H9 (theorem);
  - door H8;
  - the excluded identified reading.
- **S2** fails twice.
  - **In the adopted separated reading it fails trivially.** PS acts trivially on V, so superspace data are gauge
    singlets [R: BP NG-G2; START_HERE].
  - **Granting the identification anyway** (the identified reading, or a soldering), it still fails, for three
    reasons:
    - SU(3) × SU(2)_L is transitive on the unit spheres of V₊ and V₋, so every SU(3) × SU(2)_L-invariant *function*
      on the tangent superspace V is invariant under all of PS × D (L-B).
    - No superspace direction is SM-invariant, and the stabilisers of momenta and of single-trajectory angular momenta
      are never the SM group (L-C).
    - GR's own Wheeler–DeWitt potential at a point is invariant only under Lorentz, whose intersection with PS is
      the rotations so(3) (§3, S5).
  - The literature has no construction that freezes extra times into conserved charges. Charges along compact times
    enter as tachyonic masses (§6).
- **S3** is Seed A (CLOSED-BY-RECORD, 26 Oct) together with DN (a)–(b) (energetic weights). A branch label is a state
  datum; the bit is the sign of a coupling (LR §2.3).
- **S4** is Test TT's EXIT N [R]. The arrow of time can bias only a P-even, T-odd charge such as the B−L density. It
  never biases the left–right bit.
- **S5** is answered without a run. The curved fibre's isometry algebra is gl(4) (dimension 16, recomputed by the
  referee from the curvature), whose maximal compact subalgebra is so(4). It contains no su(4) and no su(3).

**What this check adds, and what was already in the record.** The referee's novelty audit is applied throughout.
- **Already in the record:**
  - the 13-dimensional algebra so(5) ⊕ so(3) with "colour broken": the 22 Sep FRW-comoving stabiliser (A1 l.226) and
    the 13 Oct geometric-slice stabiliser (ST l.195–200);
  - the vector-stabiliser cases (A1 F10, l.223–228; COS A5–A6);
  - the J bivector's u(3) (SMJ §3);
  - "V₊ = 6 = 3 + 3̄ has no colour singlet" (A1 l.28);
  - the ℤ₂-odd bidoublet and the absent (10,1,3) (KKT l.24; NDK l.75–81, l.229–237).
- **New here:**
  1. **L-A, the identification.** That algebra is exactly the stabiliser of GR's canonical split (3-metrics against
     lapse and shifts). So canonical Wheeler–DeWitt dynamics has no colour and no chiral weak group at a point [C].
  2. **L-B, stated as a lemma (transitivity form).** SM-invariant functions on the tangent superspace V are
     PS × D-invariant. The SM data are antisymmetric tensors, J = J₊ ⊕ J₋ ∈ Λ²V, or spinor bilinears,
     (10,1,3) ⊂ Λ⁵V ⊗ ℂ. They are not symmetric tensors [A; C; C, ref]. Precedents: A1 l.28; the 28 Sep brainstorm's
     "Homogeneity"; BP NG-V4.
  3. **The bivector-pattern table, and the V₋ result.** One trajectory's angular momentum on V₋ always breaks
     SU(2)_L (§3, L-C) [C; C, ref].
  4. **GR's own ultralocal potential breaks PS to so(3) on the flat tangent superspace** [C, ref].
  5. **The multi-time and quantum-cosmology literature link (§6).** It also answers the open provenance question of the
     constraint-sector note: the Zenodo series is Austermann's.

**The reason, in one line.** The SM breaking needs J = J₊ ⊕ J₋ and a Majorana line ℓ. These are antisymmetric-tensor
or spinor-bilinear data. Superspace supplies symmetric data (metrics, momenta, functions of them), on which the SM
group is already transitive.

## 2. Record checks

### 2.1 The record already reads the fibre as superspace

| item | what the record has | source |
|---|---|---|
| fibre = superspace at a point | the adopted interpretation: "keep; but read as pointwise superspace"; it fixes kinematics; separate gauge bundle; ordinary 4D action | DR row 1, §4A; RD (iv) "interpretation, not a route … Not recommended"; START_HERE adopts the separated reading |
| ADM split | (5,1) 3-metric superspace + lapse (1,0) + shifts (0,3) = (6,4); the Schur complement over the lapse gives the WDW velocity metric, λ₃ = −1 | COS §2.3 B1; QG Q2 setting; confirmed here (K1) and by the referee (the Schur complement equals tr(hk) − tr h tr k exactly) |
| GR's clock | the 3-volume, the one negative direction of (5,1); lapse and shift are multipliers; ultralocal (strong-coupling, Carroll) gravity moves on the 3-metric supermetric, so it "does not realise the programme's fibre" | P3 (Carroll item, l.315–331); A3 F10 |
| PS type ⇔ indefinite WDW metric | under the Schur bridge, the fibre is PS type exactly when the reduced WDW metric is indefinite (Giulini–Kiefer's attractive side): "a choice of bridge, not a derivation" | COS §2.3 B2–B3 |
| PS as the symmetry of the Euclidean contour | 18 Sep: at quadratic order the physical Euclideanisation (Wick + Gibbons–Hawking–Perry) is a polarisation with stabiliser PS, R_phys = R_n. 15 Oct: the identity stands, but its physical reading ("the Cartan datum is forced by convergence") does not survive gauge covariance: the per-k Euclideanisation is never an observer polarisation (Theorem CC05.e), though in averaged-gauge Feynman–de Donder V₊ ⊕ iV₋ remains a convergent end | QG Q1; CC item (3), l.94–119, l.401–408 |
| the WDW–Dirac clock against matter's Krein form | the Dirac square root of the WDW operator with the conformal mode as time is East-coast (χ₊); matter's Krein form (reading A) is West-coast (χ₋). "The fermion sector will not accept the conformal mode as its time" | QG Q2 (l.30, l.70–72) |
| Kasner and BKL | Kasner is a null geodesic of the fibre at λ = −½ (harmonic time). The billiard sees only the ADM 3D sector; the fibre's holonomy is Lorentz; transporting the 16 rotates only spacetime spin. The distinguished Kasner axis would be the identified reading (excluded) | COS §2.4 C1, §5.1 S1 |
| the conformal mode as the clock, the bit set by the state | Seed A, CLOSED-BY-RECORD; "D5 as a constant of integration" changes the bit's status, not the input count | FD §3, §5.1; COS §10.2 |
| no-boundary, tunnelling, Coleman α's | CLOSED: energy weights; the α's tune local couplings, not a global discrete datum (DN concerns the W_B sector; its (a) also covers the condensate) | DN (a), (b) |
| Euclidean pre-big-bang, signature change | the Euclidean fibre is (9,1) and loses the second SU(2); the geometric slice is never a limit | COS §5.1; ST; VBL X143–X144 |
| BST passage through the singularity | Weyl-lifting makes the conformal mode a ghost dilaton (antigravity): Trap 1 in a new place | COS §5.1 S2 |
| arrow of time | Test TT EXIT N: P and T have one image on the fibre (LR parity); the arrow of time biases only a P-even, T-odd charge (B−L density), never the LR bit, and cannot choose D5's shapes | TD §4 (l.145–174); VBL X147 |
| WdW on the total space Y¹⁴ | the (7,7) operator is ultrahyperbolic with no absolute trace (S3-LOR); the old monolith's "unique WdW ground state on Y¹⁴" is unrecoverable | BP §2.6; dynamics options O1; TCS |
| matter copying GR's constraints | H9 CLOSED (theorem): θ central in gauged PS; deletion is the separated reading | H9N; constraint sector (27 Oct) |
| KK on the null cone of V | (S⁵ × S³)/ℤ₂ gives PS gauge fields; (10,1,3) from the internal metric: NO; on the natural (5,3) class one sphere's gauge fields are ghosts and the spin-2 operator is ultrahyperbolic | NDK; KKT; Test KS (l.390–394) |
| hidden algebras of the billiard | K(E10) CLOSED (level parity); T₂,₄,₆ PASS-EMPTY and not hyperbolic | e-series; LR §2.2 |
| fibre-geometry functionals | constant (transitivity); they supply no majorant, J or Majorana line; SM = stab(R, J, ℓ) | BP NG-V4 (l.312–320); SMJ §3 (primary source) |

**Reading.** The record has used superspace as the fibre's meaning since September. It has tested its quantum
consequences at three places: the contour (QG Q1, then CC), the WDW–Dirac inner product (QG Q2) and BKL (COS). It has
the underlying facts as well: A1 l.28, "V₊ = 6 = 3 + 3̄ has no colour singlet". What it lacked was the transitivity
form of that fact and its application to wavefunctions, which is L-B.

### 2.2 The four claims against the record

- **S1.** For gravity's V₋ the "dissolution" is GR's own constraint mechanism, which the record never doubted. For
  matter, S1 needs one of four things, each already closed or blocked:
  - a GR-type constraint (H9, theorem);
  - infinitely many fields (H8: scalars closed by theorem, fermions generic);
  - the identified reading (NG-G2; DR Fact 2: colour rotates the graviton's shear modes);
  - multi-time gauging (Bars: only balanced blocks).
- **S2.** Trivial in the separated reading; §3 (L-A, L-B, L-C, S5) for the identified reading. The record's closest
  relative is the null-cone KK (S⁵ × S³)/ℤ₂, whose harmonics carry PS quantum numbers but which fails on health
  (Test KS).
- **S3.** Seed A and DN (a)–(b). The orbit-blindness lemma of LR §2.3 applies too.
- **S4.** TD §4, Test TT.

## 3. Structural lemmas (computed in `working/superspace_checks.py`; re-derived in `working/referee_checks/`)

**L-A. GR's canonical split keeps only so(5) ⊕ so(3) [C; C, ref].**
- **Setting.** V = Sym²(ℝ^{1,3}) at η, with G = tr(η⁻¹hη⁻¹k) − ½ tr(η⁻¹h) tr(η⁻¹k), signature (6,4) (K1).
  - The canonical configuration space is V₃ = {h_ij}, with signature (5,1). The multipliers are V_ls = {h₀₀, h₀ᵢ},
    with signature (1,3).
  - The two are not G-orthogonal: the cross block has rank one, s ↔ h₀₀. The Schur complement on V₃ is the λ₃ = −1
    WDW form exactly.
  - The record's observer polarisation θ (V₋ = shifts ⊕ the negative direction of the (h₀₀, s) block) gives PS = the
    commutant of θ in so(G), of dimension 21 (K2).
  - θ equals the record's R = τ∘T (COS l.590; TD l.57). Its negative (h₀₀, s) direction is exactly η, the 4D
    conformal mode, and its positive one is ∝ diag(3,1,1,1) [C, ref].
- **Result.** The subalgebra of so(G) preserving both V₃ and V_ls has dimension 13. It is compact (Killing form
  negative-definite), semisimple and centre-free, and it lies inside PS.
  - Its fixed set is the whole (h₀₀, s) plane: one direction in V₊ (∝ diag(3,1,1,1)) and one in V₋ (η).
  - It acts as so(5) on the five traceless shears and as so(3) on the shifts.
  - The so(3) is the diagonal su(2)_V: every element has equal self-dual and anti-self-dual parts on V₋ [C, ref].
- **The premise, weakened [C, ref].** "A symmetry cannot turn multipliers into configuration variables" justifies only
  X(V_ls) ⊂ V_ls. Mapping configuration directions partly into multipliers is a legitimate canonical redefinition (the
  densitised lapse Ñ = N/√h mixes δs into δN).
  - But stab(V_ls) alone and stab(V₃) alone are each so(1,3) ⊕ so(5,1) (dimension 21, non-compact), and their maximal
    compact part, their intersection with PS, is exactly the same 13-dimensional algebra. So the conclusion does not
    depend on the stronger premise.
  - The canonical wavefunction lives on V₃ alone, whose compact symmetry is at most so(5).
- **No colour, no chiral SU(2) [A].**
  - An su(3) inside the algebra would act on V₊ either faithfully, as [3]_ℝ, which fixes no vector, against the fixed
    direction ∝ diag(3,1,1,1); or trivially. In the second case it would act faithfully on V₋ (dimension 4) or on the
    five shears, which is impossible, since su(3)'s smallest non-trivial real representation has dimension 6.
  - The so(3) is the vector su(2), not su(2)_L.
- **Polarisation scope [C, ref].** The inclusion in PS holds for the one-parameter family of polarisations adapted to
  the same observer: boosts of the (h₀₀, s) plane, a family that includes the record's θ, which is singled out by
  η ∈ V₋. For a boosted observer's polarisation the intersection drops to 2 dimensions, and for a random one to 0. The
  no-colour conclusion is polarisation-independent, since every intersection lies in so(5) ⊕ so(3).
- **Record overlap.** The same 13-dimensional algebra is:
  - the 13 Oct geometric-slice stabiliser (ST l.195–200: "the stabiliser of a form with three distinct phase blocks");
  - the 22 Sep FRW-comoving stabiliser (A1 l.226: "SU(3) → SU(2): colour broken").

  The referee verified both equal to stab(V₃, V_ls). The frozen QG Q1.3 had already named "the ADM-split group".
  **What is new is the identification with GR's canonical split and its reading.** Colour needs generators that rotate
  the lapse-like direction ∝ diag(3,1,1,1) into the traceless shears (A1 l.28: "shear and the lapse-like part of
  expansion break colour"). No symmetry that respects the canonical split does that.

**L-B. SM transitivity [A; C; C, ref].**
- **The representations, built.** The referee built V₊ as the real form of Λ²ℂ⁴ and V₋ as the real form of ℂ² ⊗ ℂ²,
  rather than assuming them (K4 used an abstract J₆ and left-quaternion multiplication).
  - The colour commutant on V₊ is ℝ ⊕ ℝJ₊, with J₊ ∝ B−L, so V₊ = [3]_ℝ.
  - The su(2)_L commutant on V₋ is right multiplication by ℍ.
  - Every su(3) ⊂ so(6) is conjugate to this one, so there is no alternative embedding.
- **Statement.** SU(3) is transitive on S⁵ ⊂ V₊, and SU(2)_L on S³ ⊂ V₋. So every SU(3) × SU(2)_L-invariant function on
  V is a function of (|x₊|, |x₋|) alone, hence O(6) × O(4)-invariant.
  - Numerically: orbit dimensions 5 and 3 everywhere sampled (20,000 points).
  - The invariant polynomials agree with PS's in every degree checked: on V₊ alone, su(3) and so(6) both give 1, 0,
    1, 0, 1 in degrees 2–6; the same for su(2)_L and so(4) on V₋; and mixed monomials on V up to degree 4.
- **Corollaries.**
  - (i) An invariant scalar *function* on the tangent superspace V at a point (a wavefunction, a potential, a WKB
    phase, a measure density) that preserves SU(3) × SU(2)_L preserves all of PS × D. Such data cannot distinguish
    the SM vacuum from the PS-symmetric point.
  - (ii) No nonzero vector of V is fixed by SU(3) × SU(2)_L. Every semiclassical branch with a direction breaks SU(3)
    or SU(2)_L.
  - (iii) The SM data appear only with antisymmetric structure.
    - On pairs (x, p) ∈ V₊, SU(3) has one more invariant bilinear than SO(6): x·J₊·p.
    - On V₋, su(2)_L alone has three more (the su(2)_R triplet), and SU(2)_L × U(1)_Y keeps one: x·J₋·p, with
      J₋ ∝ T3R.
    - The joint PS-stabiliser of (J₊, J₋) is u(3) ⊕ u(2), of dimension 13: the record's stab(R, J) (SMJ §3).
      J₊ alone gives u(3) ⊕ so(4), of dimension 15, with SU(2)_R unbroken [C, ref].
- **What L-B does not say [C, ref].** It is about invariant functions. SU(3)-invariant scalar *operators* on L²(V₊)
  need not be SO(6)-invariant.
  - Example: the degree-2 harmonics 20′ split under colour as 8 + 12, and the projector on the octet has so(6)
    stabiliser exactly u(3).
  - The same holds for density matrices, Hamiltonians with a colour-Casimir or magnetic term x·J·∇, and field
    wavefunctionals with gradients (h, ∂h).
  - Every such object is built from J: choosing SU(3) inside SO(6) is equivalent to choosing ±J₊. So the conclusion
    that J must be supplied survives.
- **Parallel results.** L-B runs parallel to the record's "no spacetime datum gives J" (Test 3, RESULTS_2026-09-16;
  SMJ §4), whose reasons are Casimir and commutant obstructions. It is not their reason.
  - Supporting check [C, ref]: the Lorentz-invariant 2-forms on V are zero. The rotation-invariant ones are only
    h₀₀ ∧ s, which lies in the non-compact part (it anticommutes with θ). So no observer-natural J₊ exists.
- **Scope.** L-B does not touch the following versions; each is treated in §4 item 7 and in §5:
  - spinor-valued wavefunctions;
  - form-valued and bundle-valued (magnetic, Berry) wavefunctions;
  - operators and gradient functionals;
  - wavefunctions over the structure data themselves, SO(6,4)/PS or CP³ × S². On m = (6,2,2) the SM is not
    transitive, and selection there is RD (ii)'s vacuum alignment with declared potentials, which CCWZ leaves generic
    [R: dynamics sources map, 7 Oct].

**L-C. Stabilisers of superspace data in PS [C; C, ref].**
- **Momenta.**
  - k in V₋: so(6) ⊕ so(3) = su(4) ⊕ su(2)_V (dimension 18). SU(4) and B−L stay unbroken, so the leptoquarks stay
    massless; this is not the SM.
  - k in V₊: so(5) ⊕ so(4) = sp(2) ⊕ su(2) ⊕ su(2) (dimension 16). SU(4) → Sp(2), confirmed by the referee through
    su(4) on Λ²ℂ⁴.
  - Generic k: so(5) ⊕ so(3) (dimension 13), the algebra of L-A.
  - These vector cases are in the record: A1 F10 l.223–228 (16/18/13 with "colour broken"); COS A5–A6 (the k ∈ V₋
    case).
- **Bivectors in so(6), i.e. angular momenta on V₊**, by plane magnitudes:

  | bivector | stabiliser | dim |
  |---|---|---|
  | (1,0,0): simple, one trajectory's x∧p | s(u(2) ⊕ u(2)) | 7 |
  | (1,1,1) = J₊, either orientation | u(3) | 9 |
  | (1,1,0) or (1,1,½) | | 5 |
  | (1,0.7,0) | | 3 |
  | generic, e.g. (1,0.7,0.3) | the maximal torus u(1)³ | 3 |

  - In Landau–Michel terms, the J₊ orbit and the simple orbit are the two maximal little groups of the adjoint 15.
    Each is selected on an open set of quartic couplings by a sign (Li 1974), exactly as D5 is against E.
  - So colour is not "tuned" for a field with a potential. It is tuned for *frozen charges* fixed by initial data,
    which is S2's setting.
- **Angular momenta on V₋ [C, ref].**
  - One trajectory's x∧p on V₋ is simple, with equal self-dual and anti-self-dual parts. Its so(4) stabiliser is
    u(1)_L ⊕ u(1)_R (dimension 2), so it always breaks SU(2)_L.
  - The SM-compatible J₋ is anti-self-dual (stabiliser su(2)_L ⊕ u(1)_R, dimension 4) and never simple.
  - **So S2's "frozen charges" give the wrong breaking in both blocks.**
- **Spinor data, and where the bit lives [R; C, ref].**
  - A nonzero vector in the 4 of SU(4) always has stabiliser su(3).
  - In the record's carrier (4,1,2), with stabilisers in su(4) ⊕ su(2)_R (su(2)_L acts trivially):
    - a product (Schmidt rank one, D5) vector leaves su(3) ⊕ u(1), giving the SM together with su(2)_L;
    - a generic (Schmidt rank two) vector leaves su(2) ⊕ u(1), with no su(3);
    - the maximally entangled point E leaves su(2) ⊕ su(2).
  - **In the record the SM is the little group of a special orbit, selected against E by the sign of η_eff**
    [R: VBL ITER_05 l.68; A_target (c) "pure spinor"]. That is the open bit, not a generic property of spinors.
- **The tensor dichotomy [A; C, ref].**
  - Functions on V (symmetric tensors) contain only [0,ℓ,0] ⊗ (ℓ₋/2, ℓ₋/2): on V₊ the [0,ℓ,0] of SU(4), on V₋ the
    (j,j) of SU(2)², verified by highest-weight counting for ℓ ≤ 4 and ℓ ≤ 6. On these, SM invariance implies PS
    invariance.
  - The SM data live in antisymmetric tensors: J₊ ⊕ J₋ ∈ Λ²V, and (10,1,3) ⊕ (10̄,1,3) ⊂ Λ⁵V ⊗ ℂ (Λ⁵V ⊗ ℂ = 12 + 120 +
    60 + 60). Equivalently, they live in spinor bilinears, since Sym²(16) = 10 ⊕ 126 = Λ¹V ⊕ Λ⁵₊V.
- **Harmonics on S⁵ × S³.**
  - The SU(4) 10 (so(6) Casimir 9, never of the form ℓ(ℓ+4)) and the SU(2)_R triplet never occur as scalar harmonics.
  - The (0,1) bidoublet harmonic exists on S⁵ × S³ (NDK l.236: "bidoublet from the internal metric: YES, via the S⁵
    breathing mode on the first S³ harmonic"). It is odd under the antipodal ℤ₂, so it does not descend to the quotient
    N as an even scalar harmonic (KKT l.24: "a scalar-channel field (odd under the antipodal Z2)").

**S5, answered [A; C, ref].**
- On the curved fibre GL(4)/O(3,1) every natural operator, the DeWitt Laplacian included, has symmetry GL(4).
  - The referee recomputed the isometry algebra from the curvature as T_η ⊕ stab(R), of dimension 10 + 6 = 16, for
    λ = −½, −0.3 and −1. Its intersection with PS is so(3).
  - The Killing form of sl(4,ℝ) has inertia (9,6,0), so a compactly embedded subalgebra has dimension at most 6. There
    is no su(4) and no su(3).
  - The compact part so(4) is the isotropy of a Riemannian point: the Euclidean case, where the record's natural
    connection is the self-dual su(2)₊ (BP H1, l.408–415; lorentzian_naturality l.101–105).
- On the flat tangent superspace ℝ^{6,4}, so(6,4) is a symmetry of the *free* DeWitt operator only.
  - **GR's own ultralocal potential**, the volume density √(−det(η + h)), has a cubic Taylor term tr((η⁻¹h)³) whose
    stabiliser in so(G) is exactly ρ(so(1,3)) (dimension 6), and in PS is so(3), the rotations [C, ref].
  - So GR's own Wheeler–DeWitt dynamics at a point is neither PS- nor SM-invariant, even on the flat tangent.
  - L-B and L-C bear only on hypothetical PS- or SM-invariant scalar dynamics. This strengthens S2's failure.
- On the flat tangent, the PS-invariant states are the s-waves Ψ(r₊, r₋), with all PS charges zero. Any state with
  charges breaks PS in the patterns of L-C. And the operator is ultrahyperbolic (four times).

## 4. The pre-big-bang realisations

1. **BKL billiard.** The one regime where the fibre is the literal configuration space [R: COS §2.4]. It runs on
   3-metric superspace (harmonic gauge freezes the lapse), so L-A applies: so(5) ⊕ so(3) at most, no colour.
   - Walls depend on form degrees and dilaton couplings; Yang–Mills only repeats the 1-form walls dim G times [L, §6].
   - The billiard's hidden algebras: K(E10) closed; T₂,₄,₆ not hyperbolic (LR §2.2).
2. **Quantum billiards with fermions.**
   - The fermions' wall interactions act on spacetime spinor and vector indices only [L, §6], consistent with COS's
     "transporting the 16 rotates only spacetime spin".
   - Dirac fermions remove BKL chaos [L, §6].
3. **No-boundary / tunnelling.**
   - The weights are energetic (DN (a)).
   - The contour's physical reading does not survive gauge covariance (CC item (3)).
   - L-B adds that no invariant scalar no-boundary state at a point can prefer an SM orbit over its PS-conjugates.
4. **Signature change (Euclidean → Lorentzian).** The fibre goes from (9,1) to (6,4), and three shift directions flip.
   The record closed the transition (the geometric slice is never a limit), and the Euclidean side loses the second
   SU(2).
5. **Third quantisation and baby universes.** Coleman's α's are fixed by an energy weight. Modern arguments
   (Marolf–Maxfield; McNamara–Vafa) leave α superselected or absent [L, §6; R: DN (b)].
6. **Ultralocal / Carroll gravity.** It realises 3-metric superspace, not the programme's fibre (P3), so L-A applies.
7. **Versions that L-B does not cover, each a relocation of J (and ℓ).** This is the referee's rescue screen
   [C, ref; I].
   - **Spinor-valued wavefunctions** (a superspace Dirac equation, wavefunction in the 32 of Cl(6,4)).
     - Their bilinears can carry J and ℓ, but then the vacuum datum is the orientation of a spinor bilinear: the
       record's D5/E bit, relocated.
     - The Dirac–WDW operator is PS-invariant, so solutions come in PS-conjugate families.
     - QG Q2's coast mismatch applies: with matter's Krein form, the time directions would be the six V₊ directions.
     - The literature's spinor-valued WDW (supersymmetric quantum cosmology) needs gravitini, which strict K2
       excludes.
   - **Form-valued wavefunctions** (Λ•V ≅ S ⊗ S*). They contain J ∈ Λ²V and (10,1,3) ⊂ Λ⁵V ⊗ ℂ: the spinor-bilinear
     case again.
   - **Bundle-valued (magnetic, Berry) wavefunctions.** The symmetry is the stabiliser of the curvature F. No natural F
     gives colour: there are no Lorentz-invariant 2-forms on V, the only rotation-invariant one is h₀₀ ∧ s (non-compact
     part), and the fibre has no Aharonov–Bohm sectors. F = J₊ ⊕ J₋ is J declared as a curvature.
   - **Operators, mixed states, gradient functionals.** These can be SU(3)- but not SO(6)-invariant, but only through J
     (§3, L-B).
   - **Wavefunctions on majorant or complex-structure space.** RD (ii)'s vacuum alignment with declared potentials.
8. **Multi-time quantisation of the covariant fibre** (lapse and shifts as configuration variables).
   - It is ultrahyperbolic with four times.
   - Well-posedness needs nonlocal constraints that bound the extra-time modes, not freeze them [L, Craig–Weinstein].
   - Its KK version is the record's Test KS (ghost KK fields, a tachyonic spin-2). Compact timelike directions give
     wrong-sign kinetic terms (Hull) and tachyonic charges (Dvali–Gabadadze–Senjanović) [L].
   - Bars' gauging removes only balanced blocks [R: constraint sector].
9. **Superspace proper, after the Diff quotient.** It has infinitely many negative directions near Ricci-negative
   metrics (Giulini 2009) [L]. That is not the fibre, PS is not its symmetry, and the multi-time results apply.

## 5. Verdict

- **The superspace idea is CLOSED as a source of the dynamics.** It stays the record's adopted *interpretation* of the
  fibre (DR §4A), with its kinematic facts:
  - Kasner null geodesics;
  - the Giulini–Kiefer alignment of attraction with the PS type (a bridge, not a derivation);
  - the quadratic-order Euclideanisation with stabiliser PS (18 Sep), whose physical reading does not survive gauge
    covariance (CC).
- **The reason.** The SM breaking needs J = J₊ ⊕ J₋ and a Majorana line ℓ: antisymmetric-tensor or spinor-bilinear
  data.
  - Superspace supplies symmetric data, on which the SM group is already transitive (L-B).
  - GR's canonical structure keeps no colour (L-A), and GR's own potential at a point keeps only the rotations (S5).
  - Momenta and frozen angular momenta break PS in the wrong patterns in both blocks (L-C).
  - Every rescue (§4 item 7) relocates J and ℓ into a curvature, a state, a form component or a declared potential.
- **Where this leaves the map.** A fifth item for LR §3's list of "not from" statements: not from superspace, because
  symmetric data cannot encode the SM. It is close kin to NG-V4 (transitivity makes fibre-invariant functions
  constant), to A1 l.28 and to "no spacetime datum gives J". It covers the quantum-cosmology versions those statements
  did not name.
- **What could change it.**
  - A canonical, non-declared source of J = J₊ ⊕ J₋ on superspace. The record says no spacetime datum gives J, and the
    referee's check finds no observer-natural J₊.
  - Or a Dirac–WDW construction that gets past QG Q2's coast mismatch and selects the product (D5) orbit of its
    bilinear. That is the open bit by another name.

## 6. Literature (summary of `working/B_literature.txt`; tags are the subagent's)

**Prior art for the kinematics** (neutral for this note; it matters for the papers):
- **The (6,4) count is established mathematics.** Gil-Medrano–Michor–Neuwirther (1992, Lemma 3.4, after Schmidt 1989):
  on symmetric forms at a metric with q negative eigenvalues in dimension n, the DeWitt-type family has q(n−q)
  negative directions, plus one more when the trace coefficient is negative. GR's covariant value gives (6,4)
  [L-checked].
  - The record cites Gil-Medrano–Michor in canon, the naturality gate and the overview.
  - **The restatement submission draft cites neither** (grep: no "Michor" or "Medrano"; its "Schmidt" hits are
    "Schmidt rank"; confirmed by the referee). That is a citation gap to consider.
- **"(6,4) → Spin(6) × Spin(4) = Pati–Salam" is in Weinstein's Geometric Unity draft** (2013 lectures, 2021 draft
  §§3.1, 3.5, 4.1–4.2; local copy). There the trace sign is chosen by hand, "anthropically" [L-checked].
  - Austermann, PLB 877 (2026) 140447, makes the same identification [L-abstract]. The restatement cites Austermann.
- **The Zenodo series "Metric Bundle Programme" is Sloan Austermann's** (OmniSciences LLC, 2026; e.g.
  DOI 10.5281/zenodo.18883457) [L-checked record page]. This answers the open provenance question of the
  constraint-sector note (§3, last bullet): it is not the programme's deposit. *Propagation to that note and to
  memory: a separate step.*

**Bearing on the claims:**
- **S1, clocks.**
  - The canonical DeWitt metric is (5,1) at GR, and its one negative direction is the scale (Giulini–Kiefer 1994;
    Giulini 2009 §3) [L-checked].
  - Lapse and shift are Lagrange multipliers (Isham §3.3) [L-checked]. That Ψ does not depend on them is the standard
    Dirac-quantisation consequence [L-memory].
- **S2, freezing extra times into charges.** No such construction exists in the literature found.
  - Craig–Weinstein's well-posedness needs nonlocal constraints that *bound* the extra-time Fourier modes or remove the
    growing mode [L-checked].
  - Tegmark: ill-posed for more than one time [L-checked].
  - Hull: fields from compact timelike directions have wrong-sign kinetic terms [L-checked].
  - Dvali–Gabadadze–Senjanović: KK momentum along a compact time is a conserved charge, but each nonzero charge enters
    as a tachyonic mass² [L-abstract + ANALYSIS].
  - Canonical GR freezes the multiplier momenta to zero, not to free charges.
- **S3, branches and the vacuum.**
  - The Banks / Kiefer–Singh Born–Oppenheimer expansion supplies time plus Planck-suppressed corrections. Matter
    couplings, potential signs and the matter vacuum are inputs (Kiefer gr-qc/9312015 §2.3, eq. (2.25)) [L-checked].
  - Its leading order needs positive matter kinetic terms (eq. (2.28)). An SO(6,4)-type internal target would not
    separate cleanly as matter [L-checked + ANALYSIS].
  - The Hartle–Hawking, Vilenkin and Coleman weights are energetic [L-checked via Hebecker–Mikhail–Soler].
  - α-labels are superselected with path-integral weights (Marolf–Maxfield) [L-checked], or absent (McNamara–Vafa)
    [L-abstract].
  - The only non-energetic discrete selection found is Giulini–Louko's no-boundary θ-sectors: gravitational, and only
    on nonorientable spatial topologies [L-abstract].
- **The pre-big-bang billiard.**
  - Yang–Mills walls repeat the 1-form walls dim G times, and the structure constants enter only the Gauss law
    (Damour–Henneaux–Nicolai §6.5) [L-checked]. No internal gauge group enters a 4D billiard algebra.
  - The compact part of a non-split scalar coset gives no walls (Henneaux–Julia) [L-memory].
  - Quantum-billiard fermions carry K(AE3)/K(E10) on spinor and vector indices only [L-abstract + ANALYSIS].
  - Dirac fermions remove BKL chaos (de Buyl–Henneaux–Paulot, after Belinskii–Khalatnikov) [L-abstract]. With the SM's
    fermions the generic singularity is classically non-oscillatory, which undercuts the billiard as a pre-big-bang
    structure.
- **2023–2026:** nothing beyond Austermann linking superspace or DeWitt geometry to internal symmetry (web search only).

## 7. Referee dispositions and files

| item | disposition |
|---|---|
| M1, generic bivector | Accepted. Table in L-C: simple → s(u(2) ⊕ u(2)) (7); generic → the maximal torus (3) |
| M2, "colour is the generic little group of spinor data" | Accepted. Withdrawn. In the carrier (4,1,2) only the rank-one D5 orbit leaves su(3); generic su(2) ⊕ u(1); E su(2) ⊕ su(2). Recast as the symmetric/antisymmetric dichotomy (L-C) |
| M3, "had not been computed" | Accepted. The same algebra is ST's geometric slice (13 Oct) and A1's FRW-comoving stabiliser (22 Sep); the new content is the identification with the canonical split |
| M4, credit the record | Accepted (§1, L-A, L-C): A1 F10 and l.28; COS A5–A6; SMJ §3; KKT l.24; NDK, with the S⁵ × S³ vs N reconciliation |
| S1, J₋ | Accepted. L-B (iii), the reason line |
| S2, functions vs operators | Accepted. L-B (i) restricted to invariant functions; operators etc. are built from J |
| S3, separated reading | Accepted (§1, §2.2) |
| S4, the L-A premise | Accepted. stab(V₃) and stab(V_ls) alone have the same maximal compact |
| S5, GR's own potential | Accepted (§3, S5) |
| S6, CC wording | Accepted (§2.1, §5) |
| S7, V₋ angular momentum | Accepted (L-C) |
| S8, polarisation scope | Accepted (L-A) |
| S9, rescue list | Accepted (§4 item 7) |
| m1–m10 | Accepted: tags; η and diag(3,1,1,1); "on the tangent superspace V"; "parallel to"; SMJ as primary source; the BPST citation; "a fifth item for LR §3's list"; the built representations; softened novelty; this table |

Files:
- `NOTE.md` (this file).
- `working/superspace_checks.py`, `working/superspace_checks_output.txt`: K1–K5.
- `working/B_literature.txt`: the literature pass.
- `working/referee.txt` and `working/referee_checks/` (ref_common, ref_LA, ref_LB, ref_LC, ref_S5, with outputs).
- Committed 28d1672 (28 Oct).
