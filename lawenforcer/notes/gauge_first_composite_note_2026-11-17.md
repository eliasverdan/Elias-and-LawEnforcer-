# Scoping GF: gauge fields first, the metric composite (17 Nov 2026)

Author, 17 Nov: "let's also keep looking for the gauge fields", then "do 1" (1 = "state precisely whether a
spin-two field built from a Pati–Salam gauge sector with no metric can have the right inner product. It is the one
form of joint emergence where the gauge fields come first").

**Status: scoping, REFEREED TWICE on 18 Nov (`working/REFEREE_GF.txt`, MAJOR; `working/REFEREE2_GF.txt`, MAJOR on
the revision and on §6.7). `DISPOSITIONS_GF.txt` takes precedence over this note.** The body was revised after each
report; the second revision has not been re-read. §6 (18 Nov) follows the fermion question and corrects two
statements of §3 and §5. One small computation (`working/gf_urbantke.py`, output
`gf_urbantke_output.txt`, exploratory, not registered) and one paper read in full text. Tags: [C] computed here;
[L-read] read at source for this note; [L] literature from memory; [R] the record; [I] my inference.

## 0. Result

- **My expectation was wrong.** I told the author the expected answer was no, citing Weinberg–Witten. The precise
  answer is: **yes as kinematics, for the complex linear theory** (the reality conditions are not under control,
  Krasnov–Percacci 1712.03061). There is a known class of theories in which a gauge connection is the only
  field, there is no metric, and the metric is a composite of the curvature with full diffeomorphism invariance and
  two propagating modes. Its composite metric fills the whole fibre, so the internal space of S8 arises unchanged.
  Enlarging the gauge group gives Yang–Mills fields for the centraliser of the gravitational SU(2).
- **It does not supply what the record needs.** The gauge coupling and every mass are free parameters of the
  function that defines the theory (the authors choose them Planckian; that is not forced). No route was found
  for fermions inside the connection, and it is not shown that they can be added as separate fields to the
  enlarged-group theory (§6.7). The scalar content
  lacks the triplet in every version; the simple group SO(13) also brings the colour sextet, while SO(7) × SO(6)
  gives Pati–Salam with the bidoublet and no sextet. Grade: **MODEL-BUILDING** (kinematic existence; no declared input fixed).
- **What is new for the record:** the timing half of condition E4 of the Planck-line scoping (the gauge fields are
  present no later than the metric) can be met, and this is the framework that meets it. The glued global form is
  not tested. The record's row for it (GBM A4, "BF / Cartan
  / MacDowell–Mansouri / Smolin: CLOSED-BY-RECORD") did not name the pure-connection form with a centraliser.

## 1. The question, by cases

"Can a spin-two field built from a gauge sector be a graviton whose symbols carry the Feynman-gauge inner product?"

| case | answer | basis |
|---|---|---|
| (a) Gauge theory on a fixed Minkowski metric, composite h ~ tr(F F) or the stress tensor | no massless spin two | Weinberg–Witten: needs a Lorentz-covariant conserved stress tensor, which such a theory has [L; cited in the record, e.g. doors H4/H7 l.438]. A massive tensor glueball is not a graviton. |
| (b) Einstein–Hilbert term induced by gauge-sector loops on an auxiliary metric | not supported | the record has no species count for induced gravity; its count (about 2.6 × 10⁶ states) is for lowering gravity's cutoff to Λ_b [R: b1 scoping; DISPOSITIONS_PL P3]. Induced vectors and gravity are MODEL-BUILDING / EXTENSION-ONLY in the record (Test HLS) |
| (c) No metric at all: a diffeomorphism-invariant gauge theory, metric built from the curvature | **yes** | §2 |

Case (c) evades Weinberg–Witten because there is no background metric and the theory is diffeomorphism invariant,
so there is no Lorentz-covariant conserved stress tensor [I, standard].

## 2. Case (c): what exists

**Source read:** A. Torres-Gomez and K. Krasnov, "Gravity–Yang–Mills–Higgs unification by enlarging the gauge
group", arXiv:0911.3793, Phys. Rev. D 81 (2010) 085003 [L-read: introduction, §7.6, §7.8, §10, by text extraction;
equations partly garbled by the extraction]. Abstract only: Krasnov–Percacci, "Gravity and unification: a review",
arXiv:1712.03061. From memory, not re-read [L]: Capovilla–Dell–Jacobson 1991; Peldán 1992; Chakraborty–Peldán 1994;
Krasnov, Phys. Rev. Lett. 106 (2011) 251103 (pure connection action); Urbantke 1984.

What the paper states [L-read]:
- The paper works in a BF-type formulation, with a two-form field and a connection for a complex semisimple
  group G; there is no metric. The connection-only analysis is Krasnov, arXiv:1112.5097, on de Sitter space
  (read by the referee, not by me).
  A Minkowski solution breaks G to a complexified SU(2) times its centraliser.
- The linearised spectrum is the graviton with two modes, gauge bosons of the centraliser, and scalar fields from
  the part of the algebra that does not commute with SU(2). Worked example: G = SU(3), centraliser U(1).
- "Parameters such as the Yang-Mills coupling constant and Higgs mass arise from" the potential function
  defining the theory. Eq. (211) of arXiv v2: g² = 4πGκ, with κ a parameter of that function (which derivative it is was not verified at source); the authors
  take κ of order the Planck mass squared so that g is of order one. "Mp is the only scale in our problem." That
  is their naturalness choice: Krasnov, arXiv:1112.5097, says masses far below the Planck mass are obtainable
  (referee).
- The theory is complex. Reality conditions are imposed sector by sector, read off from the Hamiltonian.
  Krasnov–Percacci, arXiv:1712.03061, call them "not under control" (referee).
- Fermions: "it is not at all clear how and if fermions can be added. At the moment, this is probably the most
  serious objection against our scenario."

**Check that the composite metric is a full metric** [C]. Urbantke's formula
g̃_{μν} = ε^{ijk} ε^{αβγδ} B^i_{μα} B^j_{βγ} B^k_{δν}, Euclidean signature, self-dual background:
- U1: g̃ is proportional to δ at the background.
- U2: the linearised map from the 18 components of δB to δg̃ has rank 10. The composite metric's variations fill
  all of Sym².
- U3: at fixed momentum, with δB = k ∧ a, the map from the 12 components of a has rank 9 (three are gauge). The
  connection perturbation a = ι_ξ Σ gives exactly the diffeomorphism symbol, δg̃ = 12 [k⊙ξ + (k·ξ) δ], which is
  k⊙ξ for the densitised metric (residual 10⁻¹⁰).

So the fibre of the composite metric is the fibre of a metric, with the same DeWitt family and the same
pure-gauge symbols. Premises (A3)–(A5) of S8 are statements about that fibre and its diffeomorphism symbols, so
they apply unchanged; the signature (6,4) and the group type follow as before [I]. The check is Euclidean and at
the linear level; the Lorentzian case is the complex one of the paper.

## 3. Screen against the record

Using E1–E7 of `../planck_line_scoping_2026-11-17/NOTE.md` §4.

| condition | verdict | reason |
|---|---|---|
| E1 weakly coupled graviton with full Diff | passes for the complex linear theory only | GR in a limit of the defining function; modified near the Planck scale [L-read]; reality conditions open |
| E4 gauge fields no later than the metric | **passes in its timing half** | the connection is the only field. The glued global form is not tested: with adjoint fields only, the global form of G is undetermined |
| E2 no gauge-neutral fermion (strict K2) | cannot be asked | no fermions in the framework [L-read]. The gravitational SU(2) is the self-dual half of the Lorentz group, whose −1 is not fermion parity (it is −1 on vectors), so the K2 gluing has no direct expression there [I] *Corrected 18 Nov, §6.4: true in Euclidean signature only; in the Lorentzian theory the −1 of the complexified SU(2) is fermion parity.* |
| P4 the 16 as matter | not reachable | same |
| E3 couples to the vacuum direction undeclared | fails | the symmetry-breaking scalars are components of the two-form multiplet; their potential is the declared function |
| E7 fixes an input, at Λ_b | fails | the coupling and the masses are free parameters of the function (the authors choose them Planckian). With a simple G the centraliser's couplings are equal at the scale where the theory is defined (Planckian in the authors' choice, not forced), while the record's couplings meet at 1.0–1.08 × 10¹⁵ GeV [R] |
| reality | declared | complex theory with reality conditions by hand; compare GBM A6, "the self-dual split needs complexification" [R] |

**Content for a Pati–Salam centraliser** [the counting rule is published, 1112.5097 eq. (123), read by the
referee; the SO(13) analysis is by hand and was confirmed by the referee].
- For the centraliser of the gravitational SO(3) to contain Pati–Salam with matching vector representations, the
  smallest simple G is SO(13): so(13) = so(3) ⊕ so(10) ⊕ (3, 10). The centraliser is SO(10), not Pati–Salam.
  A product such as SO(7) × SO(6) or SO(9) × SO(4) gives Pati–Salam exactly, with off-diagonal parts (3; 2,2) or
  (3; 6).
- The off-diagonal part (3, V) gives fields in (spin 1 ⊗ spin 1) minus the gauge spin 1, that is spin 0 and spin 2
  of the gravitational SU(2), each in V. So: scalars in the 10 of SO(10), which is the bidoublet (1,2,2) **and the
  colour sextet (6,1,1)**, plus a multiplet in the (2,0) Lorentz representation carrying the same charges.
- Against the record: the bidoublet is wanted; the sextet is what B2 declares absent, and "Every origin that
  says anything brings the sextet" [R: gauge-origin re-screen l.25] holds for SO(13) and SO(9) × SO(4) but not for
  SO(7) × SO(6), which has the bidoublet alone. The triplet is absent in every version; "Strict K2 forces every
  *elementary* PS → SM Higgs to be the (10,1,3) or larger" [R: door H22 note l.548]. These fields are massive and
  none takes a vacuum value in the published version ("There is no Higgs field in our version", per the referee); a charged (2,0) multiplet is the kind of state door H7b and Test FPS concern.
  Whether that multiplet propagates healthily was not checked.

**Grade: MODEL-BUILDING.** The framework exists, meets E1 for the complex linear theory only and E4 in its timing
half only. It fixes none of the record's inputs, moves the declarations into one function, and has no fermions
inside the connection. It has not been shown to work even with declared matter (§6.7).

## 4. What this changes

- The sentence "below the Planck mass neither sector makes the other" (Planck-line scoping §3) stands, but the
  stronger reading "the gauge fields cannot come first" is false as kinematics. The Planck-line note's §5 item 4
  should point here.
- For the search: the open obstacle in this framework is the fermions, and that is a published open problem, not
  one the record's structure obviously helps with. One point of contact is worth stating [I]: S8's matter is a
  spinor of the fibre of the *composite* metric. If fermions enter a connection-only theory as spinors of the
  two-form multiplet's own quadratic space, that is the same kind of object. Nothing in the literature read does
  this, and the record's ghost reading (gauge-sector note §4.4) is the known danger.

## 5. Limits

- One paper was read, by text extraction; equations (202)–(203) came through garbled and the coupling formula is
  quoted from the surrounding sentences. Later work by the same author (general G, fermions, reality conditions)
  was not read; the fermion statement is as of 2010 and may be out of date.
- Later fermion work, from one web search (17 Nov), search summary only, not read: Torres-Gomez and Krasnov,
  "Fermions via spinor-valued one-forms", arXiv:1212.3452, which enlarges the connection so that components along
  anticommuting generators carry half-integer spin; the authors call it a preliminary step with no guarantee. A
  spinor-valued one-form is a gravitino-type field, which strict K2 forbids if it is gauge-neutral [I]. *Wrong on both counts
  (18 Nov, §6.1): the paper does not enlarge a connection, and the propagating field is spin ½.* The search
  found no complete theory of pure-connection gravity with fermions.
- The content rule in §3 is published (1112.5097 eq. (123)); its application to SO(13) is by hand.
- The computation is Euclidean and linear.

## 6. Added 18 Nov: the fermion question

Author, 18 Nov: "do 1" (1 = follow the fermions: read the later connection-only papers and ask whether fermions can
enter as spinors of the two-form multiplet's own quadratic space). Script `working/gf_fermion.py`, output
`gf_fermion_output.txt`; exploratory, not registered; refereed twice (18 Nov). Tags as above; [H] hand argument.

### 6.0 Result

**No route found.** Fermions are not spinors of the two-form multiplet's own quadratic space in any of the three
readings tried, and the papers read supply no chiral fermions inside an enlarged connection.

- The metric-free quadratic form of the two-form multiplet is neutral, signature (3n, 3n), on the real slice with
  real two-forms, so its spinors are not complex there (§6.2).
- On the composite metric it induces the DeWitt form at λ = −1 (symmetric tetrad gauge, variable δg), not S8's
  λ = −½ (§6.2).
- The background-dependent alternative is the free limit's field space, which contains the gauge bosons. That is
  the closure check: the module is self-conjugate by the natural-closure statement (§6.3).
- The fermion construction of 1212.3452 is a massive, uncharged spin-½ model on flat space; the paper describes no
  massless case (§6.1). Other constructions exist with fermions as separate fields (§6.7).
- Within the scope of §6.4 (one gravitational sl(2), fermions in a representation with an invariant pairing), a
  family comes with its mirror.

Grade (as corrected by the referee): **NO ROUTE FOUND for fermions as part of the enlarged connection.** "Closed"
was too strong: fermions as separate fields exist for the SL(2,C) theory (§6.7), where they are declared matter. The gauge-first framework stays
what §0 said: kinematic existence, MODEL-BUILDING.

### 6.1 What the later paper does [L-read, through a page-to-text tool; quotes are the tool's]

A. Torres-Gomez and K. Krasnov, "Fermions via spinor-valued one-forms", arXiv:1212.3452.
- It is a free theory on Minkowski space. A super-connection holding fermions with the gauge fields is the
  motivation and "has not been realized in the present paper". Extending it to gauge couplings "would require
  introducing a rather heavy machinery of Lie super-algebras". No superalgebra is named.
- The field is a Grassmann, spinor-valued one-form ρ_μ^A with eight components. Only its spin-½ part
  propagates; the spin-3/2 part is auxiliary. So it is not a gravitino. My line in §5 was wrong.
- The Lagrangian is second order and uses the metric. The result is "a single massive uncharged spin 1/2 particle".
  A Dirac fermion is two such fields "charged in the opposite way", with a global U(1) only.
- "the β-term is essential for a non-trivial dynamics"; at β = 0 the Lagrangian "is in fact a topological theory
  with no propagating degrees of freedom". No massless or Weyl case is described. The mass formula, eq. (72),
  m² = (2β−3α)(2β+α)/(6β), vanishes at 2β = 3α and 2β = −α; the paper does not discuss those points (second
  referee), so "no massless limit" is not a statement of the paper.
- Open, by the authors: reality conditions on ρ, and every coupling (gravity, Yang–Mills, electromagnetism).

Reading [I]. A second-order description pairs the field with its conjugate representation: χ with ξ of opposite
charge, or a real field with itself. For a chiral representation R (the 16: no invariant in 16 ⊗ 16) the pairing
has to go through a Higgs field, and the mass matrix appears inverted in the kinetic term. That exists only in a
phase where every fermion is massive, and in this framework every mass is a parameter of the one function
(Planckian in the authors' choice). Chirality as the record uses it (Test MM: a complex representation, no mass term) is the case this
formalism does not describe. This is my inference, not a statement of the paper. *Referee: overstated. The paper
says the second-order form is not essential. What stands is that the paper describes no massless case of the
one-form model; its mass formula has zeros it does not discuss.*

### 6.2 The two-form multiplet's own quadratic form [C, H]

The only quadratic form a connection-only theory has before a background is chosen is the wedge pairing,
Q(B) = κ_{ij} ε^{αβγδ} B^i_{αβ} B^j_{γδ}, with κ an invariant form on the algebra.

- **F1.** For su(2) the signature is (9,9) [C]. In general it is (3n, 3n), n = dim g, for any κ and with no metric
  [H: the wedge pairing on two-forms in four dimensions is (3,3)]. A complex half-spin module needs p and q even
  with exactly one of them 2 mod 4 (Test MM). p = q never qualifies. **On this real slice the spinors of the two-form multiplet are
  real or quaternionic for every gauge group.** The theory itself is complex, and another real slice of the su(2)
  multiplet has signature (18,0) (referee), so this is not a statement about every reality condition.
- **F2.** Restricted to the variations of the self-dual two-forms induced by a metric variation h,
  Q(h) = −2 [tr(h²) − (tr h)²] in Euclidean signature and −2i times the same in Lorentzian [C, residual 10⁻¹⁵;
  by hand first]. That is the DeWitt family at **λ = −1**, the Wheeler–DeWitt value. The signature on Sym² is the
  same as at −½, so the group type is unchanged, but pure-gauge symbols of null momentum are not null (S8's (P)
  fails) [C]. The value −1 is for the symmetric tetrad gauge and the variable δg; in the densitised variable it is
  −1/3. The two-form theory's own gauge symbol k ∧ ι_ξΣ is Q-null for every k (referee), so the failure of (P)
  belongs to the projection onto metric variations.
- **F3.** Internal rotations of the two-forms are Q-orthogonal to the metric variations [C].

So the composite-metric fibre inherits a quadratic form from the two-form space, and it is the wrong member of the
family for S8. S8's form is the Feynman-gauge form of the free theory, which needs the background.

### 6.3 The background-dependent form [R, C]

The fair analogue of S8's internal space is the polarisation space of the free limit. In the gauge-first theory
the free limit is one graviton, the centraliser's vector fields and the scalars, all from the one connection, so
the vector fields cannot be left out. Signature (6 + 3b + c, 4 + b) (the formula is by hand; the script prints
it and does not compute it; it omits the charged (2,0) multiplet of §3):
- Pati–Salam, b = 21, and SO(10), b = 45: q is odd for every number of scalars. No complex module [C: F5;
  gauge-sector note §5]. This parity count is superseded by the natural-closure statement (gauge-sector note §6),
  which does not depend on the count of fields: a field space containing the gauge bosons or the graviton has a
  self-conjugate half-spin module.
- By-product [C]: b = 24 (SU(5)) and b = 12 (the Standard Model) do admit a complex module at c ≡ 0 mod 4. The
  spinor has dimension 2⁵² and 2²⁸. The natural-closure statement (gauge-sector note §6) closes it: with the group
  acting as it does on its own fields the module is self-conjugate.

The remaining reading is S8's own: spinors of the composite metric's fibre alone. That is S8 unchanged. The
centraliser H then has to be identified with the compact group K of the fibre. H commutes with the gravitational
SU(2) and does not act on the composite metric; K acts on the metric's variations. Identifying them is the
soldering row or the isomorphism-only row of the gauge-sector note §1 (rows 2 and 3, CLOSED and NO CONTENT).

One coincidence, not a mechanism [I]: in the SO(13) model the scalars are in the 10 of SO(10), their field space
is (10,0) with H acting on it natively, and its half-spin module is the 16. This is Test MM's (10,0) realisation,
and it is the ordinary statement that SO(10)'s 16 is the spinor of its vector Higgs. The SO(10) line is closed in
the record, and the sextet comes with it.

### 6.4 Fermion parity and the mirror family [H, C]

Correction to §3, row E2. In Euclidean signature the −1 of the self-dual SU(2) is −1 on vectors and is not
fermion parity. In the Lorentzian theory the complexified SU(2) is SL(2,ℂ), its −1 is the rotation by 2π, and
that is fermion parity when the bosons carry only integer spin of the gravitational SU(2), as for so(13). For
embeddings with half-integer spin (the SU(3) example, whose extra fields are spin-3/2 multiplets) it is −1 on
some bosons. So strict K2 can be asked for so(13).

- In a simple G containing SL(2,ℂ) × Spin(10), that −1 is central in the centraliser. In Spin(13) it equals the
  −1 of Spin(10), which is the record's element c. The gluing of K2 is then automatic for every representation.
  The record has this already for the (11,3) cousin (SPEC l.180: "carry K2 automatically").
- **The matter is not chiral.** The spinor of so(13) is (2,16) ⊕ (2,16-bar) under sl(2) ⊕ so(10) [C: F4]: a family
  and a mirror family on the same doublet. Every representation of so(13) is self-conjugate.
- A chiral 64 needs so(14), where the half-spinor is (16; 2,1) ⊕ (16-bar; 1,2) [C: F4]. With one gravitational
  sl(2), the second sl(2) is an internal gauge group and the (16-bar; 1,2) states are anticommuting fields of spin
  zero. With both as the two halves of the Lorentz group this is the Spin(11,3) cousin, which is a metric-and-frame
  construction, not a connection-only one, and is closed in the record (creative round row 2; doors H4/H7).
- Super-connection route [checked by the referee against Frappat–Sciarrino–Sorba, hep-th/9607161, Table III]. The simple Lie superalgebras whose
  even part is sl(2) ⊕ h with odd part (2, R) are osp(m|2) (R the vector of so(m)), sl(m|2) (R = m ⊕ m-bar),
  D(2,1;α), osp(4|2n) for n ≥ 2, G(3) and F(4). In each R is self-conjugate; where an invariant form exists that is forced, since the
  form pairs the odd part with itself. For h = so(10) this is osp(10|2), with fermions in the 10, not the 16; with h only containing so(10), sl(16|2)
  has R = 16 ⊕ 16-bar. Prior art for the mirror-family argument: Distler–Garibaldi, arXiv:0905.2658 (search
  summary by the referee; not read). A
  non-simple superalgebra with an abelian odd part escapes the argument and has no invariant pairing for a kinetic
  term (§6.1 reading).

### 6.5 Against the record

| item | where it lands |
|---|---|
| spinors of the two-form space | new negative, [H]: not complex on the real slice with real two-forms |
| λ = −1 on the composite metric | new, [C]; consistent with S8 ((P) only at −½) |
| free-limit field space | the closure check (gauge-sector note §5), CLOSED |
| H identified with K | soldering / isomorphism-only rows, CLOSED / NO CONTENT |
| K2 automatic in a simple group | already SPEC l.180 |
| supersymmetric partners | Scoping KS2 (15 Nov): no input drops |

### 6.6 Limits

- 1212.3452 was read through a tool that summarises the page; the quotes are its. The referee read the paper, confirmed the quotations, recovered the last section and
  found the mass statements consistent (eq. (72)). Not read: Delfino–Krasnov–Scarinci (JHEP 03 (2015) 118), Krasnov's Spin(11,3) paper
  (arXiv:2104.01786, abstract only), and anything after 2021.
- The superalgebra list was from memory and has been checked and completed by the referee.
- "Own quadratic space" was read in three ways (§6.2, §6.3 twice). A fourth reading was not found, which is not
  a proof there is none.
- The reading in §6.1 about second-order fermions and chirality is an inference.

### 6.7 Added after refereeing: fermions as separate fields

- Capovilla–Jacobson, gr-qc/9207002, treats pure gravity. Its introduction reports, in one sentence, that massless
  spinors can be coupled as separate fields in the pure spin-connection formulation, citing Capovilla–Dell–Jacobson
  (1989, 1991), which nobody here has read. That is for G = SL(2,C), and polynomial only without a cosmological
  constant (second referee).
- For the enlarged-group theories this is not known to extend: Krasnov–Percacci, 1712.03061 §VI.1, say the
  Capovilla et al. coupling "is only known to work for the case of Plebanski, and is unlikely to work for the
  generalised models" (quoted by the second referee through a page-to-text tool).
- Espin–Krasnov, "Second Order Standard Model", arXiv:1308.1278 [L-read through a summarising tool, 18 Nov]. The
  fermionic Standard Model is rewritten with unprimed spinors only, by integrating out the primed ones. Gravity is
  not included. The gauge group and the matter are assumed. The Higgs enters "non-polynomially, here as a factor of
  1/ρ in front of the kinetic term"; the Lagrangian "is not manifestly renormalizable"; with Majorana masses "no
  elegant second order Lagrangian is possible". An SU(2) × SU(4) form is written down; it has no SU(2)_R and is
  "different from the Pati-Salam model". The paper does not mention connection-only gravity.
- Reading [I]. Fermions as separate, declared fields are available for the SL(2,C) theory of gravity alone. For a
  gauge-first theory with an enlarged group no construction was found, and the one opinion in print is that the
  known coupling is unlikely to extend. So the framework has not been shown to hold the observed matter even as
  declared fields. ρ in 1308.1278 is the Higgs modulus; inverse mass matrices appear there only in the Majorana
  case, so the 1/ρ factor is related to, not identical with, the inverted mass that §6.1 inferred.
