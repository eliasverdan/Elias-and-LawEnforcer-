# Last round: where the dynamics could be sourced from (27 October 2026)

*The author's request (27 Oct): "lets do 1 last round of thinking and creation regarding where the dynamics could be
sourced from".*
- *Exploratory, not pre-registered, unrefereed; committed 28d1672 (28 Oct). Two prototype computations are in `working/`. They are
  scoping prototypes, not frozen tests.* *13 Nov: §2.1 refereed (`../upstream_frameworks_check_2026-11-13/NOTE.md` §4): 2 MUST on the prose, annotated in place; CLOSED stands for the families read.*
- *Aliases:*
  - *BP = `../dynamics_blueprint_2026-10/NOTE.md`; FD = `../framework_design_2026-10-26/NOTE.md`;*
  - *H9N = `../door_h9_redundancy_2026-10-15/NOTE.md`; ES = `../e_series_2026-10/NOTE.md`;*
  - *NAS = `../nonadditive_spectral_2026-10/NOTE.md`; DN = `../door_h22_sector_selection_2026-10/NOTE.md`;*
  - *GBM = `../gauge_bundle_mechanisms_2026-10-14/NOTE.md`; CS = `../constraint_sector_2026-10-27/NOTE.md`.*
- *Tags: [R] record; [C] computed here; [A] short argument here; [I] inference.*

## 0. Bottom line

- **Nothing in this round sources the dynamics.** Every candidate lands on a closed door, on a declared input, or on
  generic physics. The two upstream theorems stand:
  - the centre fact: θ is central in gauged PS (Trap 1, H9N, NG-G3);
  - homogeneity and naturality (NG-G1).
- **The round adds four things to the record.**
  1. **Door H10 has a concrete candidate, and it is empty (§2.2) [C].**
     - ES's level-parity obstruction is specific to E10. The rank-10 Kac–Moody algebra T₂,₄,₆ has an A9 gravity line
       and a 4-form node. Its (6,4)-twisted compact subalgebra acts on the chiral 16 alone, in all 210 placements.
     - But its image is all of su(8,8). The invariant form is positive on (4,2,1) and negative on (4̄,1,2), which is
       Trap 1 in fermion form.
     - T₂,₄,₆ is not hyperbolic, and no dilaton-free gravity-plus-form theory has it as its billiard algebra.
  2. **Discrete quantum gravity is not in the record. It is now screened, and it closes (§2.1) [C, A].**
     - The 4-simplex's ten squared edge lengths are linear coordinates on the fibre.
     - But the DeWitt (6,4) split does not follow edge type (computed).
     - CDT's cure for the conformal mode acts on gravity's own V₋, through a foliation (door H0b). It does not reach
       matter's V₋ (H9N).
  3. **An orbit-blindness lemma (§2.3) [A].** A principle built from symmetry transformations cannot set the vacuum
     bit. This covers quantum reference frames, relational observables and frame averaging. The bit is the sign of a
     U(8)-breaking invariant coefficient, η_eff, and frame changes never leave an orbit.
  4. **Bookkeeping (§2.4) [R].** BP's door H17 (non-perturbative spectral quantisation) is still listed as UNTESTED,
     but NAS Fact 1 already reduces it to H13 on the strict-K2 linear arena. The row should say so.
- **The final map (§3).** Within known physics a dynamics that keeps 𝒦 and lowers the input count needs a
  non-supersymmetric source of rigidity that carries strict K2.
  - The record has found none (FD §9.6, SPS-0).
  - The one class not excluded is heterotic strings at odd level with diagonal breaking, (5;5,5). It is unbuilt.
  - Everything else works only as declared input, which is the separated reading.

## 1. Method

All the record's closures trace to two theorems. Each has a short list of hypotheses, so a new source has to negate
one of them. This round generated candidates against those hypotheses and kept only the ones a grep of `notes/` did
not already find (the record checks are in §2).
*28 Oct (obstruction audit, `../obstruction_audit_2026-10-28/NOTE.md` §4 item 2, refereed): "all the record's closures
trace to two theorems" is too strong. Many closures are COMPUTED or PATTERN parts, premise kills (strict K2, J2) or
screen verdicts (R5, S4).*

| theorem | hypotheses | negations already in the record |
|---|---|---|
| **centre fact** (θ = image of a central element of gauged PS; H9N Thm 3; NG-G3) | finite multiplet; θ ∈ gauge group (q = 4 even); matter carries a rep of the gauged group | p, q odd (not the fibre); identified reading (NG-G2, EXCLUDED); infinite towers (H8: scalars CLOSED, fermions OPEN-GENERIC); declared deletion (= the separated reading) |
| **naturality / homogeneity** (NG-G1) | Lorentzian; local, natural, regular rule; open-embedding functoriality | Euclidean (H1, BPST, loses PS); non-local (H3, CLOSED data); extra structure (H3, closed); non-regular (H4, untested; 3 Nov: CLOSED (data), given 𝒦, doors H4/H7 note) |

The **vacuum bit** sits beside both theorems. It is the sign of η_eff, a U(8)-breaking quartic coefficient on the
linear arena [R: NAS §1–2]. Its known carriers are three [R: NAS §4]:
- the gauge connection (the sign depends on the regulator);
- the bidoublet loop (the right sign, but 1–7 % of what is needed; end-to-end FAIL);
- fixed Yukawas (declared).

## 2. Candidates this round

### 2.1 Discrete quantum gravity: Regge, CDT, group field theory, causal sets

**Record check.** "Regge", "spin foam", "group field", "causal set", "CDT" and "dynamical triangulation" have zero hits
in `spectral_route_2026-09/` [R: grep]. The family was never screened.

**The kinematic fact [A].** A flat 4-simplex's metric g_ab (in a vertex frame) and its ten squared edge lengths are
related linearly and invertibly. So the edge space *is* the fibre Sym²(ℝ⁴), and a Regge geometry is a section of the
metric bundle sampled on simplices.

**The coincidence, tested [C].** A CDT (4,1) simplex has 6 spacelike and 4 timelike edges, which matches (6,4). Does
the DeWitt form at λ = −½ split along edge type? `working/proto_simplex.py` (output alongside) answers this:
- **No.** On generic (4,1) simplices the spacelike-edge axes carry signature (5,1) and the timelike-edge axes (1,3),
  with a non-zero cross block. *13 Nov (referee read, `../upstream_frameworks_check_2026-11-13/NOTE.md` §4): this sentence is contradicted by the saved output. Of the nine (4,1) rows, two give (4,2) on the spacelike-edge axes and one is not a (4,1) simplex (8 + 2 edges); the (3,2) block also has one mislabelled row. The exact equilateral CDT (4,1) simplex gives (5,1) and (1,3), and the timelike class is (1,3) always. The conclusion below stands: none of the 210 partitions 6 + 4 of the exact simplex gives (6,0) + (0,4).*
- The (3,2) simplex (4 spacelike, 6 timelike) gives (3,1) and (3,3).
- So "6 + 4 edges" is numerology. The DeWitt split is not the causal type of the edges.

**Dynamics [A].**
- **CDT's well-known fix for the conformal-factor problem** works through causality and a foliation of gravity's *own*
  variables:
  - for gravity it is a continuum foliation, which is door H0b (CLOSED by data: aether, GW170817); *13 Nov (same read): conditional. The CDT literature describes the layering as a lattice artefact (Loll, arXiv:1905.08669 §5: "several reasons to believe"), with a foliation-free variant in 2+1 dimensions. On that branch CDT regularises GR's own path integral and still supplies nothing for matter; the verdict is unaffected.*
  - for matter it does nothing. Matter's V₋ copy is a separate field, and θ is still central (H9N), so the centre fact
    is untouched.
- **Group field theory and spin foams** take their domain group as input (SU(2), SL(2,ℂ)). Putting PS there is a
  declared gauge group, which is the separated reading.
- **Causal sets** are Lorentz-invariant but non-local. Gauge fields on them are added by hand, and they derive no
  internal group [I].

**Verdict: CLOSED (argument + computation); generic where it works.**

### 2.2 Door H10: other Kac–Moody hidden symmetries, and the even-form escape from level parity

**Record check.**
- ES closed K(E10) by level parity: a level-ℓ root has Σm_a = 3ℓ, so Ad(−1) = (−1)^level, and every odd generator
  flips γ_F [R: ES §4].
- BP lists H10 as UNTESTED, with "build K(DE10) … in the (6,4) frame" [R: BP §3.2 item 4].
- ES notes that K(DE10) has chiral 16s [R: ES §4, citing KN06 §3.3].

**DE10 does not give the (6,4) frame [A].**
- The longest A-chain in D₈⁺⁺ has 8 nodes, so its gravity line is gl(9) ⊕ ℝ (10D type I).
- Its level zero has no so(10), and so no so(6,4). It escapes level parity in the same way K(E9) does, by losing the
  fibre.

**The even-form family [A].**
- Take a rank-10 tree with an A9 chain. The extra node, attached k-th from the end, is a k-form, and the diagram is
  T₂,ₖ,₁₀₋ₖ.
- Then Σm_a = kℓ, so level parity is absent exactly when k is even.
- k = 2 (or 8) gives D10, which is finite: O(10,10), the double-field-theory group.
- **k = 4 (or 6) gives T₂,₄,₆**, the only infinite-dimensional case.
  - Cartan determinant −4, Lorentzian signature (1 negative eigenvalue).
  - **Not hyperbolic**: removing node 0 leaves the indefinite T₂,₄,₅.
  - Its Cartan metric has G^{ab} = δ^{ab} − 1/8 (E10 has 1/9). A dilaton-free p-form wall with (α,α) = 2 in D
    dimensions needs p − p²/(D−2) = 2, which p = 4 meets only in D = 10, where the gravity line is gl(9). So no
    dilaton-free gravity-plus-form theory realises T₂,₄,₆ with a gl(10) level zero.

**The prototype** [C: `working/proto_t246.py` with the programme's gammas from `scripts/fst_check2.py`, through ES's
`ke10_common.py`; output alongside]:
- **Relations:** all twisted defining relations hold on the 32, in all 210 placements of the four V₋ directions, with
  x₉ = (i/2)Γ⁶Γ⁷Γ⁸Γ⁹. Residuals are 0.
- **Chirality:** max |[γ_F, x_i]| = 0. So the 16 = {γ_F = +1} alone is a K₍₆,₄₎(T₂,₄,₆)-module, and so is the 16̄.
  **This passes ES's kill criterion, which K(E10) failed.**
- **Image on the 16:** the real Lie algebra generated has dimension 255 (level zero alone gives 45). The commutant is
  the scalars.
- **Invariant form:** the one invariant sesquilinear form has signature (8,8). It is positive on (4,2,1) and negative
  on (4̄,1,2). So the image is su(8,8).

**Reading [I].**
- **ES's closure is algebra-specific.** "Chirality-blind by construction" holds for E10, not for every hidden
  symmetry whose level zero is gl(10).
- **The pass is empty.**
  - The image is the whole of su(8,8), so beyond level zero the algebra imposes no structure on the 16 that every
    16 does not already carry.
  - The level-one generator lies in the 210 ⊂ 16 ⊗ 16̄ = 1 ⊕ 45 ⊕ 210, a current channel. It is not in the
    Sym²(16) = 10 ⊕ 126 menu that carries the Higgs and Majorana couplings. So it supplies no Yukawa or vacuum
    structure.
  - The (8,8) form is Trap 1 for fermions: the twisted K-action does not preserve a positive norm on the family. This
    matches the record's su(16) finding that "ordering flips only via the L–R block (ghosts with SO(6,4))".
- **No dynamics stands behind it.** T₂,₄,₆ is not hyperbolic, so there is no chaotic billiard and no known
  supergravity. The coset sigma model would be a definition, not a derivation.

**Verdict: H10 chirality PASS-EMPTY [C].** Door H10 stays UNTESTED as dynamics. It now has one concrete candidate,
which supplies nothing beyond the 16 and su(16), and the record already has that.

### 2.3 Relational principles: quantum reference frames, relational observables, frame averaging

**Record check.**
- GBM B_holding mentions quantum reference frames in one line, as "relativise" [R].
- The framed observer supplies J (FO3 PASS) [R].

**The orbit-blindness lemma [A].**
- Such principles act through the symmetry group: a change of frame g ∈ G, or an average over G.
- The vacuum bit chooses between orbits (D5 against the spread or entangled point; both rank one, separated by the sign
  of η_eff) [R: NAS §1–2; rankone_orientation]. It is a value of a G-invariant function, so no frame change connects
  the alternatives.
- Hence a relational reformulation can at most make J's *orientation* frame-relative, which it already is (the
  framed observer). It cannot set *which orbit* the vacuum is on.
- The same argument covers the J datum as a quantum reference frame state, and Haar or twirl measures. A G-invariant
  measure weights orbits by their volume, which is Michel's "maximal stabiliser" question, already answered against D5
  [R: missing_ingredients ADDENDUM_2026-09-23b, Michel anti-selects D5].

**Verdict: CLOSED (lemma).** It also covers any future "observer-relative vacuum" idea: the bit is a coupling sign,
not a frame choice.

### 2.4 Door H17, non-perturbative spectral quantisation: bookkeeping

- BP §3.1 still lists H17 as UNTESTED, with "expected wrong sign".
- NAS Fact 1 already settles its U(8)-invariant part on the strict-K2 linear arena. A Dirac ensemble with a unitarily
  invariant weight is U(8)-invariant, even integrated over the full LR menu, so it cannot produce η_eff [R: NAS §2.1,
  §4].
- What is left needs PS-specific U(8) breaking, which is door H13 [R: NAS §4].
- Gauge-sector non-perturbative effects at the PS scale are exponentially small at weak coupling [I].

**Proposed row change:** "H17: reduces to H13 by NAS Fact 1 (strict-K2 linear arena); its U(8)-invariant part is
CLOSED (theorem)". This is not applied here; propagation is a separate turn.

### 2.5 Screened and dropped quickly (already in the record)

| idea | where the record has it | status |
|---|---|---|
| thermodynamic / entanglement derivations (Jacobson-type) of the gauge sector | none by name; [I] they reproduce the field equations of the content posited and say nothing about a quartic sign | OPEN-GENERIC |
| one sign for two (the vacuum bit = the H9 multiplet signs (σ₁₀, σ₁₂₆)) | VBL ITER_02: the multiplet signs act on the RR sextet, not on the decuplet | CLOSED |
| Michel critical orbits | ADDENDUM 09-23b; VBL X120 | anti-selects D5 / INSUFFICIENT |
| non-invertible symmetries, 2-groups | GBM B6 | CLOSED-NEW |
| crossed-product type II observer algebras | old-ideas audit C5, C11 | closed |
| anthropic selection | DN (f1) | CLOSED (circular) |
| cobordism conjecture | GBM B1; DN | filter, not selector |

## 3. The final map: where dynamics can come from

| layer | what it could supply | status | closing result |
|---|---|---|---|
| the bundle's local geometry (metric → connection, fibre group as gauge group, spectral functionals) | gauge fields, vacuum, magnitudes | CLOSED | NG-G1 naturality; centre fact (H9N, NG-G3); NG-V1 + partner-slope lemma; Test A (M_t 181.7) |
| redundancies (GR's constraint copied to matter) | removal of matter's V₋ | CLOSED (theorem) | H9N; CS (27 Oct) |
| the bundle's global data (gluing, W_B, sectors, boundaries) | projections, filters, one-bit sectors | projects, never selects | TOP; DN (seven classes); NGE (no window) |
| hidden algebras (E10, E11, other KM) | rigid couplings, family | E10 CLOSED (parity); E11 gives SU(8); T₂,₄,₆ PASS-EMPTY (this note); others UNTESTED, low | ES; §2.2 |
| discrete / non-perturbative gravity | conformal-mode control | gravity only; H0b for anything more | §2.1 |
| non-perturbative spectral ensembles | the bit | reduces to H13 | NAS Fact 1; §2.4 |
| relational / observer principles | the bit as frame data | CLOSED (lemma) | §2.3 |
| fixed-point rigidity (gauge–Yukawa AS, criticality) | M_t, gauge ratio, the bit | CLOSED / generic | SPS-0; Test M generic; H24† |
| supersymmetric rigidity, finiteness | everything | excluded by strict K2 | SPEC K2 |
| strings | everything, in principle | heterotic odd level (5;5,5) diagonal breaking: FEASIBLE, unbuilt; the rest closed | HLC; K2 UV screen; type 0′ runaway |
| declared QFT (the separated reading) | everything, as input | always works; lowers nothing | BP §3.2 "open only as declared input" |

*28 Oct (obstruction audit §0 items 3 and 5, §4 item 2):*
- *Row 1 ("the bundle's local geometry") is right on the strict-K2 linear arena. Its BP doors H13, H14′ and H16 are
  MODEL-BUILDING, since they add declared structure. On the cone, if it is an admissible arena, added fermions are
  MODEL-BUILDING too (the partner-slope lemma, refereed 25 Oct).* *31 Oct: H14′ is now CLOSED (theorem), by the partner lock (`../untested_corners_2026-10-31/NOTE.md` §0 item 1); H13 and H16 stay MODEL-BUILDING.*
- *Row "fixed-point rigidity" is closed for the content tested. SPS-0 is an SU(4)-only toy with one 10, and gauge–Yukawa
  asymptotic safety with the full (10,1,3) is untested (FD l.581–583: a remaining low-prior option). Test M is generic
  and outside the experimental window.*
- *Row "strings": the audit's twisted-sector variant (SU(4) broken by an orbifold twist at M_s, with only the G_3221
  triplets massless) is outside HLC's premises and uncounted. It is unbuilt, with m_R ≈ 2 × 10⁶–10⁷ GeV.* *3 Nov: now counted: GAP5-DEAD under strict K2 (`../gap5_twisted_g3221_2026-11-03/REPORT.txt`).*

**The statement the record now supports [I].** The metric bundle fixes the kinematics: the PS type, one 16 per family,
LR parity and the global form. Its dynamics cannot come from the bundle:
- not from its local geometry, by naturality;
- not by copying gravity's constraints, by the centre fact;
- not from its global data, which project but never select;
- not from the hidden algebras tested, by level parity, or by an image too large to constrain anything.

A dynamics that lowers the input count must come from a non-supersymmetric source of rigidity compatible with strict
K2. Known physics offers one unbuilt class, odd-level heterotic strings with diagonal breaking; everything else is
declared input. That is the shape of the no-go paper the record can now support.

## 4. What would change the map

- **A theorem against the centre fact's premises.** For example, a physically meaningful matter multiplet on which θ
  acts as a non-central element. That needs either odd q, which is not the fibre, or the identified reading, which is
  EXCLUDED.
- **A built odd-level heterotic model** with a (10,1,3)-type breaker at h ≤ 1 and a stable vacuum: the one class still
  alive (HLC).
- **Data:**
  - an R-odd state falsifies strict K2;
  - proton decay at Hyper-K reach separates the readings;
  - Σm_ν, m_R and the type II leptogenesis window [R: bundle predictions; Test BAU].
- **H8 fermion towers** (OPEN-GENERIC). They would need a reason that the index between towers is 3, and the counting
  route found none (2-primary).

## 5. Files

- `NOTE.md` (this file).
- `working/proto_t246.py`, `working/proto_t246_output.txt`: the T₂,₄,₆ prototype (§2.2). It imports
  `../e_series_2026-10/ke10_common.py`.
- `working/proto_simplex.py`, `working/proto_simplex_output.txt`: the simplex edge-space prototype (§2.1).
- Unrefereed; committed 28d1672 (28 Oct).
