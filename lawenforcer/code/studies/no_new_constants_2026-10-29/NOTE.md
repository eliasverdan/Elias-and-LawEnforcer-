# Replacing irreducibility in the naturality characterisation: uniqueness, positivity and the trivial bundle (29 October 2026)

*Exploratory. Written at the author's request ("Check the no-new-constants version: classify the rank-10 natural bundles,
including non-split ones, and confirm that each one other than the symmetric tensors carries a free constant in its form
that (N3) can't fix. Referee it, and commit nothing."). Refereed the same day (`working/referee.txt`: 1 MUST-FIX,
6 SHOULD-FIX, 8 MINOR, all accepted; §7).*
- *The referee's findings.*
  - The first version proposed (R), "no new constants". The referee showed that (R) is a uniqueness premise, not a
    principle with content (M1).
  - The referee pointed instead to positivity (S4, S6). §8 checks that route, and §0 is rewritten to match.
  - §§1–6 are kept as first written, with dated post-referee notes.
- *Nothing here edits a paper, canon/, START_HERE.md, PAPERS.md or the specialness audit, and nothing is committed.*
- *Committed 29 Oct at the author's request ("commit it"), on its own. START_HERE does not enter it, and the proposed
  record lines (§6) are not applied.*
- *30 Oct: §9 added at the author's request ("Yes, do it here"). It extends Theorem 2 to reading (ii) at every order,
  with dated notes in §§0, 5, 6 and 8. It was refereed the same day: third pass, 1 MUST-FIX, 2 SHOULD-FIX and
  6 MINOR, all accepted, with the dispositions at §9's end. Not committed.* *14 Nov (record update): §9 was committed on 30 Oct (14a4063).*
- *Origin:* the author asked for a deeper or more defensible reason for the three premises of the specialness audit's
  §8 (`../specialness_audit_2026-10-25/NOTE.md` l.587–629). The weak one is (N1)'s "irreducible". The proposal tested
  here replaces it by (R), "no new constants".
- *Scripts and outputs (in `working/`):*
  - `nnc_common.py`, the module construction and the linear algebra;
  - `nnc_first_order.py` → `nnc_first_order_output.txt` (C1–C4; 0 FAIL);
  - `nnc_higher_order.py` → `nnc_higher_order_output.txt` (H1–H3, L2; 0 FAIL);
  - post-referee: `nnc_positivity.py` → `nnc_positivity_output.txt` (P1, A, B, B0; 0 FAIL);
  - 30 Oct: `nnc_reading2.py` → `nnc_reading2_output.txt` (R0–R2, reading (ii); revised after the third pass,
    31 PASS, 0 FAIL);
  - the referee's third-pass checks, `working/referee_checks/r7a_types.py`, `r7b_modules.py` and
    `r7c_note_checks.py` (29 PASS);
  - the referee's independent checks, in `working/referee_checks/` (r1–r5; 0 FAIL).
- *Tags:* [C] computed here; [A] short algebra; [R] the record; [I] inference; [L] literature.

## 0. Short answer (post-referee)

- **(R) does not give a deeper reason** [referee M1; C: r3].
  - As defined, (R) counts forms on the bundle as given. Count them modulo the bundle's natural automorphisms (the
    GL(4)-equivariant relabellings of the fibre), and most of the rivals' "constants" disappear:
    - the de Sitter carrier T ⊕ Λ²T keeps only a sign;
    - the trivial bundle ℝ¹⁰, ten scalars, has no constant at all. It is the internal space of ordinary SO(10)
      unification, and it passes (N1′), (N2) and (N3).
  - So (R) is uniqueness of the admissible form. At rank 10, under reading (i), it says the same as "irreducible and
    non-unimodular".
  - Lemmas 1 and 2 (§2) are correct, but they restate irreducibility rather than explain it.
- **Positivity does the real work** [A; C: `nnc_positivity.py`; referee S4, S6].
  - Read (N3b) as "(N3b⁺): the form is positive definite on every physical quotient P_k^⊥/P_k, with P_k = 0 when
    there is no metric section". Then the negative index equals the number of gauge directions, the Gupta–Bleuler
    pattern.
  - Lemma A: at a section fixed by B₁, on every rank-10 natural vector bundle other than Sym², the gauge planes P_k
    have dimension ≤ 1.
  - Lemma B: under positivity, the form's negative index equals dim P_k.
  - The signatures (N2) allows have negative index 0, 4, 6 or 10. So two cases remain:
    - Sym². Its four-dimensional gauge planes absorb all four negative directions, which gives (6,4) and nothing else.
    - Lorentz-trivial bundles with a definite form and no gauge planes. That is ordinary SO(10) on ℝ¹⁰.
- **So irreducibility can be replaced by (N0) together with (N3b⁺)** [A; §8].
  - (N0): the Lorentz group at a point (the isotropy group of the metric, not the tetrad frame group) acts
    nontrivially on the internal space.
  - (N1′) (natural vector bundle, any order, reading (i)) + (N0) + (N2) + (N3a) + (N3b⁺) ⟹ Sym²T* or Sym²T up to a
    density weight and the orientation character, with the DeWitt form G_{λ(s)}, (6,4) and P-type parity.
    - *30 Oct: under reading (ii) too (§9, Theorem 2′).*
  - **The de Sitter carrier.** (N3b⁺)'s rule for bundles without a metric section (P_k = 0) is what excludes T ⊕ Λ²T.
    So it is still excluded for having no section, the issue the audit's referee raised (S3). But the reason is now
    unitarity, not a presupposition: with no gauge directions, every negative-norm mode is a ghost.
  - **The other rivals.** (N0) excludes the rest: Lorentz-trivial bundles with a definite form and no gauge planes,
    such as ordinary SO(10) on ℝ¹⁰. Which of them survive without (N0) depends on the section at which (N3) is imposed
    (§8).
  - **What (N0) is.** It is not a simplicity assumption, but it is new. The record's premise is naturality, which ℝ¹⁰
    also satisfies. (N0) makes explicit what the programme means by a geometric internal space. It was found as the
    weakest premise that removes the last survivor.
  - (N3b⁺) is (N3)'s positivity clause, defined for every bundle.
- **What it does not do.**
  - (N0), and the premise that the internal space is a natural bundle at all, are the programme's premises. They are not
    derived.
  - (N2) is still input, and λ is still "characterised, not derived". The result is kinematic only.
  - Reading (ii) is not covered for bundles of order ≥ 2 (§5).
    - *30 Oct: now covered (§9, refereed). Theorem 2 holds under reading (ii) at every order, for every section
      convention and gauge-plane definition tried. Off Sym², dim P_k ≤ 2 (≤ 1 for the principal symbol). Whether
      (N2) is used for more than the rank depends on the section convention. At every natural section it is not;
      at one chosen or generic section it removes (8,2) and (9,1) rivals.*

## 1. The premise (R)

*Post-referee notes on §§1–5 (29 Oct).*
- *M1: (R) as defined below is uniqueness of the admissible form on E as given. Its "physical reading" is withdrawn.*
  - *Modulo the natural automorphisms of E, the de Sitter carrier's ratio is a relabelling,
    (ω, v) ↦ (ω, √t v), leaving only a sign. The trivial ℝ¹⁰ and the equal-weight density bundles carry no constant
    at all (referee r3).*
  - *Corrected in the second pass (P2-M1): most rivals keep genuine constants modulo Aut(E). For example, the
    distinct-weight density bundles keep 8, 19, 53 and 2, and H1 keeps 1. Only two kinds lose theirs: the de Sitter
    carrier, where a sign remains, and the trivial and equal-weight bundles, where none does. 24 of C3's 168 modules
    have none.*
- *S1: "even the internal group depends on its sign" (below and §5) is false. Both signs give O(6,4) up to overall sign,
  with the same compact subgroup and the same (N2) content. The sign becomes de Sitter versus anti-de Sitter only if
  T + Λ²T is given its bracket, which is not natural (§8.3 of the audit).*
- *S5: reading (i) extends §8's wording to higher order; for first-order bundles the two readings coincide.*
  - *Sections may use the orientation (SO⁺-fixed), but forms are O(1,3)-invariant, because P must act as an isometry
    for the parity result.*
  - *Under SO⁺ forms the de Sitter carrier gains one genuine constant: the ε/⟨,⟩ ratio on Λ², an Immirzi-type
    parameter.*
- *m4: with several natural sections, the lemmas hold at every one; the scripts use a generic one.*

- **Admissible forms.** Let E be a natural vector bundle. A natural form is built pointwise from g, as in §8's (N1).
  - If E has a natural metric section (a section built pointwise from g), L(E) is the space of natural symmetric forms
    that satisfy (N3a) there.
  - Otherwise L(E) is the space of all natural symmetric forms.
  - (N3) is split in two:
    - (N3a): the form vanishes on the gauge planes P_k at every null k. This is linear in the form.
    - (N3b): the graviton polarisations have positive norm. This is an inequality. It can empty L's nondegenerate set,
      but cannot lower its dimension.
- **(R), no new constants:** L(E) is one-dimensional and contains a nondegenerate form.
  - A **free constant** means dim L(E) ≥ 2 with a nondegenerate member.
  - The nondegenerate members are then a nonempty open subset of L(E), not a single ray.
- **At the base metric η** [A]:
  - Natural forms are the forms invariant under the stabiliser of η in the jet group G^r_4. That stabiliser is
    O(1,3) ⋉ B₁, since the metric's value at a point sees only the first jet.
  - Natural metric sections are the vectors fixed by O(1,3) ⋉ B₁. SO⁺ is enough when the orientation character is
    allowed, as in §8.1 item 4.
  - For a section s fixed by B₁, the gauge planes come from the first-order action:
    P_k = {ρ₁(ξ kᵀ) s : ξ ∈ ℝ⁴}.
- **Physical reading** [I; *withdrawn post-referee, M1*]: the internal geometry adds no constant of nature beyond an
  overall normalisation.
  - With a free constant, the internal metric depends on a number nothing fixes.
  - *(Struck, S1: "In the de Sitter case, even the internal group depends on its sign.")*
  - This is unrelated to the rigidity of the framework design note's §9, which concerns couplings in the dynamics.

## 2. The statement and its proof

**Theorem (reading (i)).** Let E be a natural vector bundle of a four-manifold (of finite order, not necessarily
irreducible) that satisfies (N2) and (N3). If (R) holds, then E = Sym²T* ⊗ |Λ⁴T*|^{2s} ⊗ o^ε or
Sym²T ⊗ |Λ⁴T*|^{2s} ⊗ o^ε, with s away from the unimodular weight, and the form is G_{λ(s)}.

*Proof.*
- **The rank is 10.** §8's net-chirality lemma uses only the quadratic space, not the bundle structure.
- **The irreducible case.** Irreducible rank-10 natural bundles are first order and are the Sym² types (§8.2). On them
  (R) holds exactly away from the unimodular weights (§8.1 item 3; C1, C2).
- **The reducible case.** Lemmas 1 and 2 exclude every rank-10 bundle that is not irreducible. ∎

**Lemma 1 (first order).** Let E be a first-order natural bundle of rank 10 that is not irreducible. Then L(E) has no
nondegenerate member, or dim L(E) ≥ 2.

*Proof* [A].
- **The decomposition.** As a GL(4)-module, E = ⊕_λ V_λ ⊗ W_λ.
  - The V_λ are irreducible SL^±(4)-modules.
  - The W_λ are modules of the centre ℝ₊. They may be complex weights or Jordan blocks: this is where a first-order
    module can fail to be completely reducible.
  - O(1,3) ⊂ SL^±(4) acts trivially on every W_λ.
  - The scalings ℝ₊ are not in the stabiliser of η, so every symmetric form on W_λ is allowed.
- **Where a section can sit.** Of the V_λ of dimension ≤ 10, only the trivial module and Sym² have Lorentz-invariant
  vectors, and Sym² cannot occur in a reducible module of rank 10. So a metric section lies in the Lorentz-trivial block
  D = V_triv ⊗ W_triv.
- **D and the rest R are orthogonal.** No invariant form pairs D with R, since R contains no Lorentz-trivial
  vectors.
- **(N3a) sees only D.** On D, ρ(ξkᵀ) = (k·ξ)M, with M the weight generator. So P_k ⊂ span(Ms), and (N3a) is the one
  condition B(Ms, Ms) = 0 on B_D.
- **Case D ≠ 0 and R ≠ 0.** If some B ∈ L(E) is nondegenerate, then B_D ≠ 0 and B_R ≠ 0, and B_D ⊕ tB_R lies in L(E)
  for every t. That gives dim ≥ 2.
- **Case D = 0.** There is no section, so L(E) is all invariant forms. E has at least two blocks, or one block with
  dim W ≥ 2, so the forms η_V ⊗ C_W already span at least two dimensions.
- **Case R = 0.** E is Lorentz-trivial of rank 10. The forms number at least 30, even after the orientation character
  splits D. (N3a) removes at most one. ∎

**Lemma 2 (order ≥ 2).** Let E be a natural bundle of rank 10 on which B₁ acts nontrivially (reading (i)). Then L(E) has
no nondegenerate member, or dim L(E) ≥ 2.

*Proof* [A].
- **The top quotient.** I = b₁E is nonzero, and not all of E, since b₁ acts nilpotently. The top quotient Q = E/I is a
  first-order module, of dimension ≤ 9.
- **Pulled-back forms are B₁-invariant.** Pull back any O(1,3)-invariant symmetric form C_Q on Q to
  C(x, y) = C_Q(πx, πy). It is B₁-invariant, because βx ∈ I and so C(βx, y) = 0.
- **(N3a) for C.** A section s is B₁-fixed, so π(P_k) are the gauge planes of π(s) in Q.
  - (a) If π(s) = 0, C is unconstrained.
  - (b) Otherwise π(s) is Lorentz-invariant, so it lies in the trivial block Q_D (dim Q ≤ 9 rules out Sym²).
    - If Q has a non-trivial block Q_R, take C on Q_R.
    - If Q = Q_D has dimension ≥ 2, (N3a) is one condition on at least two dimensions of forms.
    - If Q = Q_D is one-dimensional, then E = I ⊕ ℝs with b₁s = 0. So I = b₁E = b₁I, which is impossible for a
      nonzero I on which b₁ acts nilpotently.
- **The second form.** So a nonzero admissible C exists. It vanishes on I ≠ 0, so it is degenerate and not a multiple
  of any nondegenerate B ∈ L(E). Then B + tC lies in L(E). ∎

**Remark (isotropy)** [A].
- For x ∈ E and y fixed by B₁, invariance gives B(βx, y) = −B(x, βy) = 0. So B(b₁E, E^{B₁}) = 0, and b₁E ∩ E^{B₁} is
  totally isotropic for every admissible form.
- **For (6,4) or (4,6),** the Witt index is 4, so that intersection has dimension at most 4.
- **No definite form occurs** whenever B₁ acts.
- **H1 (§3) shows the bound at work.** Its isotropic bottom has dimension 5, and every nondegenerate admissible form on
  it has signature (5,5).

## 3. Computations [C: `working/nnc_first_order_output.txt`, `working/nnc_higher_order_output.txt`]

Method:
- Forms are computed at η, as invariants of so(1,3) together with the two reflections P and T.
- Sections are computed from so(1,3) alone (SO⁺-fixed), so the orientation character is allowed (corrected
  post-referee, m7).
- (N3a) is imposed at a generic section, on eight random null covectors. One generic null k would do, since the (N3a)
  expression is an O(1,3)-invariant quadratic in k (m7).
- Signatures are read from 200 random members of L.

| check | what | result |
|---|---|---|
| C1 | Sym²T* and Sym²T at s ∈ {0, ±0.1, 0.5, −0.3}, with and without the orientation twist | d_O = 2, one section, dim L = 1, signature (6,4)/(4,6). λ agrees with §8's closed forms −1/4 − 1/(4(1 ± 4s)²) to 10⁻¹⁰ (−0.5 at s = 0) |
| C2 | the unimodular weights (s = −1/4 covariant, +1/4 contravariant) | dim L = 1, no nondegenerate member (§8.1 item 3) |
| C3 | 168 reducible first-order modules: every V-content of rank 10, though not every twist or W type (m7) (Λ²+T, Λ²+T*, Λ²+4 densities, 2T or T+T* or 2T* with 2 densities, T or T* with 6 densities, 10 densities), with real, equal, zero, Jordan-block and complex weights and an orientation twist | all FREE, none RIGID. For a generic section, 72 of them have a member of signature (6,4), (4,6) or definite, so (N2) alone would not exclude them |
| C4 | Λ²T ⊕ T, the de Sitter carrier | d_O = 2 (d_SO⁺ = 3), no section; signatures (6,4) and (4,6) both occur, one per sign of the ratio |
| H1 | J¹(L_w) ⊕ (T⊗L_w′ → L_w′), a second-order module that pairs hyperbolically | dim L = 3; every nondegenerate member is (5,5) |
| H2 | Λ²T⊗L_w → T⊗L_w (link ω ↦ τ_b ω^{bc}) | no nondegenerate admissible form |
| H3 | T*⊗L_w → Λ²T*⊗L_w (link α ↦ τ ∧ α) | no nondegenerate admissible form |
| L2 | Lemma 2's mechanism on H1 | the forms pulled back from E/b₁E are admissible, and adding them keeps a nondegenerate form nondegenerate |

- **What the computations are for.** The lemmas are general; the computations check them on every first-order shape
  and on three second-order modules.
- **The second-order modules.** Their links factor through the trace b₁ → T*. They are G²-modules, because the links
  are gl(4)-equivariant and compose to zero.
- **Not done.** No search was made for every module of order ≥ 2. Lemma 2 does not need one.

## 4. Where each rival's constant sits [I, on §2]

*Post-referee (M1, S1): superseded by §8's table.*
- *Corrected in the second pass (P2-M1):*
  - *the de Sitter carrier's ratio is a relabelling, leaving only a sign;*
  - *the trivial and equal-weight density bundles carry no genuine constant;*
  - *the other constants below are genuine modulo Aut(E).*
- *"Its sign separates so(1,4) from so(2,3)" holds only for the bracket, which is not natural.*

- **T ⊕ Λ²T and its mixed versions:**
  - the ratio of the two blocks;
  - nothing natural can fix it, since there is no Lorentz-equivariant map between the blocks and no metric section;
  - its sign separates so(1,4) from so(2,3), and as an algebra its size is the de Sitter scale.
- **Bundles with density summands:** the coefficients of the density block. (N3a) sees one combination of them.
- **Bundles of order ≥ 2:** the forms on the top quotient E/b₁E.
- **Sym²:** its one constant, λ, is the one (N3) fixes. That is the only place where (N3) does real work.

## 5. What this does and does not do

*Post-referee (M1, S2); §8 gives the route that replaces (R).*
- *The first bullet's "premise with content" is withdrawn: (R) is uniqueness.*
- *T + Λ²T is not excluded for lacking a section. But Sym² also has two natural forms, and passes only because its
  section lets (N3a) fix λ. So the section still separates the two, through (R) rather than as a presupposition (S2).
  Second pass: in §8 the separation runs through (N3b⁺)'s rule for bundles without a section, that is, through
  unitarity.*

- **It replaces a simplicity assumption by a premise with content.** §8's "irreducible" becomes (R): the internal
  geometry carries no constant beyond its normalisation.
  - Under reading (i), (N1′) + (N2) + (N3) + (R) characterise the space of metrics, at every order and with no
    irreducibility.
  - Against the de Sitter carrier the exclusion does not rest on the metric-section presupposition that §8's referee
    warned about (`referee_naturality.txt` S3). That bundle fails (R) whether or not (N3) applies.
- **It does not derive (R).** (R) is a premise.
  - Its case: a kinematic premise with a free constant is a fit, not an identification.
  - For the de Sitter carrier, even the internal group depends on the constant's sign.
- **Not covered: reading (ii) for bundles of order ≥ 2.** If forms may use jets of g, the Levi-Civita connection
  splits the jet structure.
  - The form space is then that of a first-order module.
  - But a section need not be fixed by B₁, so higher-order symbols of L_ξ enter (N3a), and Lemma 2's argument does not
    apply as stated.
  - First-order bundles are the same under both readings.
  - *30 Oct: covered in §9. The section and the higher symbols are handled by Lorentz types rather than by Lemma 2.*
- **Unchanged:**
  - (N2) is the observed family, as in §8.
  - (N3) is `thm:gauge`'s condition, so λ stays "characterised, not derived".
  - It is kinematic only. The separated gauge bundle (`mt:separate`) and the dynamics closure are unchanged.
- **Novelty.** Not searched. The ingredients are elementary.

## 6. Proposed record lines (not applied; revised post-referee)

- **The specialness audit, §8.4.** A dated pointer under "It does not derive (N1)":
  > 29 Oct: under reading (i) (form and section built pointwise from g), irreducibility can be replaced by two things:
  > (N0), the Lorentz group at a point acts nontrivially on the fibre; and (N3)'s positivity clause, read on every
  > bundle as positivity on each P_k^⊥/P_k, with P_k = 0 where there is no metric section. The rivals (N0) removes are
  > the Lorentz-trivial bundles with a definite form, such as ordinary SO(10) on ℝ¹⁰
  > (`../no_new_constants_2026-10-29/NOTE.md` §8). Reading (ii) is open for bundles of order ≥ 2.

  *30 Oct: the last sentence would now read "Under reading (ii), where forms and sections may use jets of g, the same
  holds at every order (§9)". This is a proposal; it is not applied.*
- **The restatement.** Any wording is the author's call. The audit's §8.5 sentence would need three changes:
  - replace "irreducible" by "on which the Lorentz group at a point acts nontrivially";
  - say that the form and the section are built pointwise from the metric (S3);
  - state (N3)'s positivity clause for general bundles.

## 7. Referee and dispositions (29 Oct)

*An independent referee read §§0–6 with the scripts, and §8 of the specialness audit with its referee report. Its
report is `working/referee.txt`: 1 MUST-FIX, 6 SHOULD-FIX, 8 MINOR. Its checks are in `working/referee_checks/`:
five scripts that do not import this note's code, plus reruns of both note scripts, which were identical. All items
are accepted.*

| item | finding | disposition |
|---|---|---|
| M1 | (R) counts forms before quotienting by Aut(E). The de Sitter ratio is a relabelling, and the trivial ℝ¹⁰ (ordinary SO(10)) has no constant yet fails (R). So (R) is uniqueness, equal at rank 10 under reading (i) to "irreducible and non-unimodular" | accepted. §0 rewritten; dated notes in §§1, 4, 5. §8 replaces (R) by (N0) + (N3b⁺), close to the referee's route (b), and names ℝ¹⁰ as the one rival (N0) removes |
| S1 | "the internal group depends on its sign" is false | struck in §1 and §5; note in §4 |
| S2 | the S3 claim is half right | the referee's wording, §5 note |
| S3 | §0 dropped "reading (i)"; the restatement wording needs the pointwise clause | §0 rewritten; §6 revised |
| S4 | (N3b) is undefined off Sym²; read as positivity on P_k^⊥/P_k, it does most of the excluding | adopted as (N3b⁺), §8 |
| S5 | "reading (i) is §8's own" overstates; the section/form asymmetry | §1 note |
| S6 | dim P_k ≤ 1 on every rival (no (1,1) component); at order 2, rank 10, Lemma 2 is probably idle | (b) is Lemma A in §8. (a) is kept as a remark (§8), with Lemma 2 as the safety net |
| m1–m3 | why End(V_λ) = ℝ; complex weights are irreducible, and only Jordan blocks break complete reducibility; D includes the sgn-twisted trivial part | accepted. They sharpen Lemma 1's wording without changing it |
| m4, m6 | several sections; (N2) and (N3) are properties of the form | §1 note; the Theorem is read so |
| m5 | Lemma 2 case (a) needs a nonzero form on Q | accepted: every first-order module carries η_V ⊗ C_W on each block |
| m7 | re-seeded generators in `nnc_higher_order.py`; C3's gaps; the §3 Method line; "72" depends on the section | Method line and C3 row corrected. The re-seeding is harmless with H1's single section. `nnc_positivity.py` uses one generator and adds zero, equal and all-zero weights and twists on the last block |
| m8 | "gl(4)-" should be "GL(4)-equivariant" | accepted (the referee's r4 checks the modules at group level) |

*Second pass (29 Oct), on §0 and §8.*
- *The report is appended to `working/referee.txt` under "SECOND PASS", with a new check,
  `working/referee_checks/r6_second_pass.py` (7 PASS).*
- *Counts: 1 MUST-FIX, 4 SHOULD-FIX and 6 MINOR, all accepted.*
- *Lemmas A and B and Theorem 2 are confirmed, at every order under reading (i).*

| item | finding | disposition |
|---|---|---|
| P2-M1 | "only λ on Sym² is a genuine constant" is false | corrected in the §1 and §4 notes |
| P2-S1 | the replacement for irreducibility is (N0) and (N3b⁺)'s no-section rule; that rule is what excludes T ⊕ Λ²T, so S3 is answered by unitarity, not avoided | §0, the §5 note and the §6 record line |
| P2-S2 | "(6,4) forced" holds only given (N3a) and (N3b⁺); "only the space of metrics" needs rank 10 (Sym²T* ⊕ L₀ is a rank-11 counterexample) | §8, "What it means" |
| P2-S3 | (N0) is new, not "the programme's own premise"; "local Lorentz" reads as the tetrad group | §0, §6 and §8 reworded |
| P2-S4 | the survivors without (N0) depend on the section convention | §0 and §8, computations |
| P2-m | table rows; script counts and coverage; §0 wording | applied |

## 8. The positivity route (post-referee) [A; C: `working/nnc_positivity_output.txt`; referee S4, S6, r5]

**Premises, beyond (N1′) (reading (i)), (N2) and (N3a):**
- **(N3b⁺):** at every null k, the form is positive definite on P_k^⊥/P_k. If there is no metric section, P_k = 0.
  - On Sym² this is (N3)'s own clause: the two graviton polarisations have positive norm.
  - In words: the negative index equals the number of gauge directions (Lemma B), as for the timelike photon in
    Gupta–Bleuler quantisation.
- **(N0):** the identity component of the Lorentz group at a point acts nontrivially on the fibre. This is the
  isotropy group of the metric, not the tetrad frame group.

**Lemma A (gauge planes).** Let E be a rank-10 natural vector bundle other than a Sym² type, with a section s fixed by
SO⁺ (and by B₁, under reading (i)). Then dim P_k ≤ 1 for every k.
- *Proof.* The map φ(X) = ρ₁(X)s is Lorentz-equivariant and vanishes on so(1,3). So it factors through
  gl(4)/so(1,3) ≅ (1,1) ⊕ (0,0).
- The composition factors of a rank-10 natural vector bundle have Lorentz contents (0,0), (½,½), (1,0)+(0,1), 2(0,0)
  and 2(½,½), plus (1,1)+(0,0) for Sym² (audit §8.3). So outside the Sym² types there is no (1,1) component.
- Hence φ kills the (1,1) part, and P_k ⊂ im φ has dimension ≤ 1. ∎

**Lemma B (positivity fixes the negative index).** Let B be nondegenerate on ℝⁿ, with P ⊂ ℝⁿ B-null of dimension d,
and B positive definite on P^⊥/P. Then B has signature (n − d, d).
- *Proof.* Choose P′ so that B pairs P with P′ nondegenerately. That hyperbolic block has signature (d, d). Its
  B-orthogonal complement is isometric to P^⊥/P, which is positive definite of dimension n − 2d. ∎

**Theorem 2.** Under (N1′) (reading (i)), (N0), (N2), (N3a) and (N3b⁺), E is (Sym²T* or Sym²T) ⊗ |Λ⁴T*|^{2s} ⊗ o^ε with
s non-unimodular, and the form is G_{λ(s)}, of signature (6,4) and P-type parity. Without (N0), the only other case is a
Lorentz-trivial bundle with a positive definite form and P_k = 0: ordinary SO(10).

*Proof.*
- The rank is 10 by §8's lemma.
- **If E is not a Sym² type,** Lemma A gives dim P_k ≤ 1, and Lemma B then makes the negative index 0 or 1.
  - (N2) allows only 0, 4, 6 or 10, so B is positive definite and P_k = 0.
  - SO⁺(1,3) is connected, simple and non-compact, so a positive definite invariant form forces it to act trivially.
    E is then Lorentz-trivial, which (N0) excludes.
- **If E is a Sym² type,** (N3a) fixes the form, up to scale, to G_{λ(s)}, and it has no nondegenerate solution at the
  unimodular weights (§8.1 item 3; C1, C2).
  - P_k is four-dimensional and null, so by Lemma B the negative index is 4. That gives (6,4), with the sign set by
    (N3b⁺).
  - Parity is as in §8. ∎
- *Second pass:*
  - *(N2) is needed only for the rank. On the non-Sym² branch, (N3b⁺) already fails whatever the signature: a null
    vector in a T or Λ² block is isotropic for every admissible form and lies in every P_k^⊥ (r6).*
  - *The converse of Lemma B gives the existence half of the Sym² case: a null P of dimension 4 in (6,4) leaves a
    positive quotient of signature (2,0).*

**Which premise excludes which rival** [A; C]:

| rival | excluded by |
|---|---|
| rank ≠ 10 | (N2) (the lemma) |
| Sym² at the unimodular weight | (N3a): no nondegenerate solution |
| T ⊕ Λ²T and its mixed and twisted versions | (N3b⁺). There are no gauge planes, and its negative directions (4 or 6) cannot all be gauge |
| reducible bundles with a T or Λ² block | (N3b⁺). Such a block contains vectors that are null for every admissible form and orthogonal to P_k, so P_k^⊥/P_k is never positive |
| Lorentz-trivial bundles with dim P_k = 1 | (N3b⁺) + (N2): (9,1) |
| Lorentz-trivial, indefinite form, P_k = 0 | (N3b⁺) |
| Lorentz-trivial, definite, P_k = 0 (ordinary SO(10) on ℝ¹⁰) | (N0) only |
| order ≥ 2, B₁ acting (reading (i)) | (N3b⁺), as above. B(b₁E, E^{B₁}) = 0 also rules out a definite form. At order 2 and rank 10, nondegeneracy and (N2) probably suffice: the referee's sketch (S6(a)) and ten modules (r4) give degenerate forms or (5,5) |

**Computations** (`nnc_positivity.py`, 0 FAIL):
- **P1.** On Sym²T* (s = 0, 0.1, −0.3) and Sym²T (s = 0), dim P_k = 4, and the only form passing (N3b⁺) has signature
  (6,4).
- **A.** On 318 rival-module runs, the largest gauge plane has dimension 1. They are 314 distinct modules, since the
  single-block shape is counted three times per W choice. For n ≥ 3 the W menu differs from C3's, so this is not a
  superset of C3. Definite candidates enter only through the identity, so "no other survivor" rests on Lemmas A and B,
  not on the sampling. They cover C3's shapes with the referee's
  extra W data (zero, equal and all-zero weights, nilpotent blocks) and twists on the first or last block.
- **B, B0.** The only survivors of (N2) + (N3a) + (N3b⁺) are the trivial ℝ¹⁰, with all weights zero, in its two twist
  versions, each with a definite form (the list prints one of them twice). The referee's r5 agrees on its own samples.
  - *Second pass (P2-S4): which bundles survive depends on the section convention.*
    - *At a generic section, the survivors are ℝ^a ⊕ (ℝ⊗o)^b, eleven parity versions.*
    - *At a chosen section, any Lorentz-trivial bundle with a weight-0 direction survives, for example L₀ ⊕ nine
      weight-0.3 densities.*
    - *Theorem 2's statement covers all of these.*

**What it means** [I]:
- **Why the signature is (6,4).** Given (N3a) and (N3b⁺), the negative index equals dim P_k. The diffeomorphisms
  supply exactly four gauge directions at each null k, one for each component of ξ.
  - The audit's §8 already had (6,4) on Sym²; what is new is this reason.
  - λ's status is unchanged.
- **Why only the space of metrics.** At rank 10, among natural internal spaces on which the Lorentz group acts, it is
  the only one with gauge planes large enough to absorb its negative directions.
  - The rank matters. Sym²T* ⊕ L₀, of rank 11, has signature (7,4) and passes (N3a), (N3b⁺) and (N0) (r6).
  - (N2)'s rank lemma excludes it.
- **What remains as a rival.** Only an internal space that spacetime does not act on at all.

**Limits.**
- (N0) and naturality are the programme's premises, not derived.
- (N3b⁺) is a positivity premise. Its physics case is unitarity of the physical modes.
- Reading (ii) at order ≥ 2 is not covered. At order 2 every rank-10 link factors through the trace b₁ → T* (referee
  S6(a)), which suggests dim P_k ≤ 1 there too, but it is not checked.
  - *30 Oct: covered in §9. Under reading (ii) the lumped bound is 2, and it is attained; with the principal symbol
    it is 1. Theorem 2 still holds. What (N2) is used for depends on the section convention (§9).*
- Order ≥ 3 under reading (i) needs no enumeration, since Lemma A and Lemma B hold at every order.
- Novelty: not searched.

## 9. Reading (ii) at every order (30 Oct; revised after the third referee pass) [A; C: `working/nnc_reading2_output.txt`]

*Added 30 Oct at the author's request ("Yes, do it here"), to close the gap that §0, §5 and §8 name.*
- *Refereed the same day in `working/referee.txt`, THIRD PASS: 1 MUST-FIX, 2 SHOULD-FIX and 6 MINOR, all accepted.*
- *The referee's checks are `working/referee_checks/r7a_types.py`, `r7b_modules.py` and `r7c_note_checks.py`, 29 PASS
  in all.*
- *The text below is the revised one. The dispositions are at the end. Nothing above is changed except by dated notes,
  plus one notation fix in Theorem 2 (m5).*

**Reading (ii) at η.** Forms and sections may use jets of g, up to order r − 1 for a bundle of order r.
- In normal coordinates at η every jet of η above the zeroth vanishes. The stabiliser of the (r − 1)-jet of η in G^r_4
  is the linear O(1,3). So at the base point:
  - a natural form is an O(1,3)-invariant symmetric form on E, with E restricted to GL(4) ⊂ G^r_4 by the linear jets
    (the splitting that normal coordinates give);
  - a natural section is an SO⁺-fixed vector of E. For a GL(4)-module such a vector is SO(1,3)-fixed, so only an
    orientation is used, not a time orientation.
- **The converse holds too.** Normal coordinates reduce the r-frame bundle to O(1,3) using the (r − 1)-jet of g. So
  every O(1,3)-invariant form and every SO(1,3)-fixed vector at η is the value of a natural form or section. The
  constructions below rely on this.
- **B₁-invariance is not imposed.** A section of J¹(L_w) built by differentiating a metric density, for example, is
  natural under reading (ii) but not B₁-fixed. For first-order bundles nothing changes.

**Two conventions that first-order bundles did not need.**
- **The gauge plane.** For a gauge wave ξ = ε f(k·x) the section moves by
  L_ξ s = −Σ_{j=1}^{r} c_j f^{(j)} ψ_j(ε ⊗ k^{⊗j}). Here ψ_j(b) = ρ_*(b)s on g_j = T ⊗ Sym^j T* (with g₁ = gl(4)),
  and the c_j are nonzero constants. Three definitions are natural:
  - **lumped:** P_k = Σ_{j ≥ 1} ψ_j(ℝ⁴ ⊗ k^{⊗j}), the values at a point of all gauge waves along k. The f^{(j)} at a
    point are independent, so every symbol order counts as a separate direction;
  - **principal:** the image of the top-order symbol alone;
  - **plane wave:** the modes ξ = ε e^{ik·x} at fixed k.
    - They form one complex line, with the first- and second-order parts locked together, 90° out of phase.
    - With the hermitian extension of B, this is the Gupta–Bleuler count at fixed momentum that §8 cites for (N3b⁺).
  - Under reading (i) the section is B₁-fixed, and all three are §1's first-order plane. The principal and plane-wave
    planes are subspaces of the lumped one.
- **The section.** A rival has many natural sections: all of its (0,0) part. (N3) can be imposed in three ways:
  - (a) at one section, with the form allowed to depend on it (as the scripts do, at a random section);
  - (b) with one form at an open dense set of sections;
  - (c) at every nonzero natural section (the second pass's first recommendation, P2-S4).

**Lemma A′ (gauge planes, reading (ii), every order).** Let E be a rank-10 natural vector bundle other than a Sym²
type, s an SO⁺-fixed vector and k null.
- The lumped P_k lies in span{ρ₁(1)s, A(k)}, for a Lorentz-equivariant linear map A: T* → E. So dim P_k ≤ 2.
- The principal and plane-wave planes have dimension at most 1.
- *Proof.* Each ψ_j is Lorentz-equivariant, since s is SO⁺-fixed and ρ_* is GL(4)-equivariant on each graded piece
  g_j.
  - By Lemma A's list, E's Lorentz types are among (0,0), (½,½), (1,0) and (0,1). Complex weights only double
    multiplicities, and twists are invisible to SO⁺.
  - For null k, k^{⊗j} is traceless, so ε ⊗ k^{⊗j} lies in the submodule (½,½) ⊗ (j/2, j/2) of g_j.
- **j = 1:** Lemma A's argument. ψ₁ = φ vanishes on so(1,3) and on the (1,1) part, so φ(εkᵀ) = ¼(k·ε) ρ₁(1)s.
- **j = 2:** (½,½) ⊗ (1,1) = (½,½) ⊕ (3/2,½) ⊕ (½,3/2) ⊕ (3/2,3/2).
  - Only (½,½) occurs in E, and it occurs once here. Its projection is the contraction ε^a k_a k_b.
  - So ψ₂(ε ⊗ k ⊗ k) = (k·ε) A(k).
- **j ≥ 3:** every type in (½,½) ⊗ (j/2, j/2) has both spins ≥ (j − 1)/2 ≥ 1. None occurs in E, so
  ψ_j(ε ⊗ k^{⊗j}) = 0.
- **The two smaller planes.**
  - The principal plane is span A(k) where A(k) ≠ 0, and span ρ₁(1)s otherwise.
  - The plane-wave plane is the complex line spanned by A(k) − (i/4)ρ₁(1)s, up to constants. ∎
- *Remarks.*
  - **(N3a) still imposes at most one condition,** B(ρ₁(1)s, ρ₁(1)s) = 0.
    - A(k) lies in the (½,½) part. There an invariant form is η⁻¹ ⊗ M on covector-type blocks and η ⊗ M on
      vector-type ones, for SO⁺- and O(1,3)-invariance alike. A(k) = k ⊗ a is null.
    - A(k) is also orthogonal to the (0,0) part.
  - **A(k) ≠ 0 needs a trace link** from the (0,0) part into a covector block, since Hom_GL(4)(g₂ ⊗ L, T ⊗ L′) = 0. So
    the second-order gauge direction sits in a covector block, at the bottom of a trace link.
  - **For the lumped plane the bound 2 is attained,** for example on J¹(L_w) ⊕ J¹(L_w′) at the section built from the
    1-jets of two metric densities. The bound 1 suggested in §8's Limits holds under reading (i), and for the
    principal and plane-wave planes.
  - **The proof does not need the referee's observation** that every rank-10 link at order 2 factors through the trace
    (§8 Limits).
    - The other (½,½) channel of g₂, the η-trace σ(b)^a = η^{bc} b^a_{bc}, vanishes on ε ⊗ k ⊗ k because k is null.
    - That remark rests on R0.2 and the referee's r7a, not on R1, whose modules all have trace links.

**Theorem 2′.** Theorem 2 holds under reading (ii), at every order. It holds for each of the three gauge planes and
each of the three section conventions.
- Assume (N1′) (reading (ii)), (N0), (N2), (N3a) and (N3b⁺). Then E is (Sym²T* or Sym²T) ⊗ |Λ⁴T*|^{2s} ⊗ o^ε with s
  non-unimodular, and the form is G_{λ(s)}, of signature (6,4) and P-type parity.
- Without (N0), the only other case is a Lorentz-trivial bundle with a positive definite form and P_k = 0: ordinary
  SO(10).
- *Proof.*
  - The rank is 10 by §8's lemma.
  - **Not a Sym² type.** By Lemmas A′ and B, the negative index is dim P_k ≤ 2 (≤ 1 for the smaller planes). (N2)
    allows 0, 4, 6 or 10, so it is 0. Then B is positive definite and P_k = 0. As in §8, SO⁺ then acts trivially,
    which (N0) excludes.
  - **Lorentz-trivial bundles are first order.**
    - SL(4) then acts trivially on E, since a normal subgroup of SL(4) that contains SO⁺(1,3) is all of SL(4).
    - g_j for j ≥ 2 has no SL(4)-invariant part, so Hom_{GL(4)}(g_j, End E) = 0, and B₁ acts trivially.
    - So the survivors without (N0) are Theorem 2's.
  - **Sym² types** are first order, where the two readings agree (§8). ∎

**What (N2) is used for** [A; C: R2; referee T3-M1, T3-S1, m4].
- **At every nonzero natural section (c), (N2) is used only for the rank, as under reading (i).** No rival passes (N3a)
  and (N3b⁺) under (N0), whatever its signature [A: the referee's argument; C: referee r7c V4a on the twelve R1
  rivals, r7b B8].
  - **Split B by isotypic part.**
    - On the (½,½) part, T* ⊗ ℝ^m, B = η⁻¹ ⊗ M has negative index at least m.
    - A Λ² block has negative index 3.
    - Lemmas A′ and B give negative index = dim P_k ≤ 2 at each section. So there is no Λ² block, and m ≤ 2.
  - **m = 2.** The negative index is 2, so B is positive on the (0,0) part F. (N3a) then forces ρ₁(1)s = 0, so
    dim P_k ≤ 1, a contradiction.
  - **m = 1.** A_s(k) = a(s)k, with a: F → ℝ linear and dim F = 6. So some nonzero s′ has a(s′) = 0, and then
    P_k(s′) = span ρ₁(1)s′.
    - If ρ₁(1)s′ = 0, (N3b⁺) at s′ needs a definite B, which the vector block forbids.
    - Otherwise the negative index is 1, so B is positive on F, and (N3a) at s′ forces ρ₁(1)s′ = 0, a contradiction.
  - **m = 0** with no Λ² block is Lorentz-trivial, which (N0) excludes.
  - With the principal or plane-wave plane the same argument applies, with dim P_k ≤ 1 [A].
- **At one section (a), or with one form on an open dense set (b), (N2) does more.** Here rivals pass (N3a), (N3b⁺) and
  (N0), and only (N2)'s signature rule removes them. By Lemmas A′ and B their signatures are exactly
  (10 − dim P_k, dim P_k).
  - **Lumped plane: (8,2) or (9,1)** [C: R2].
    - Under (b): J¹(L_w) ⊕ five weight-0 densities gives (8,2). The weight-0 extension L₀ → T* ⊗ L₀ ⊕ five weight-0
      densities gives (9,1).
    - Under (a) only: J¹(L_w) ⊕ five densities of distinct weights gives (8,2), with a form that fits one section.
  - **Principal or plane-wave plane: (9,1) only.** On the plane-wave count this holds only where ρ₁(1)s = 0 [referee
    r7b B9, B10].
  - **Which rivals need (N2) at all.** Those with Lorentz content 6(0,0) + (½,½), with a trace link from the (0,0) part
    into the covector block (m4). Of R1's twelve, only J¹(L_w) ⊕ five densities is of this kind [referee r7c V4b].
- **The second-order gauge direction is a new kind of gauge mode.** It sits in a covector block, it is null for every
  invariant form, and it exists only when the section is not B₁-fixed.

**Computations** (`nnc_reading2.py`, 31 PASS, 0 FAIL; each check can fail).
- **R0: the type facts,** on T ⊗ (T*)^{⊗j} for j = 1–4, from the Casimirs of so(1,3).
  - The calibrated nodes satisfy the Casimirs' minimal polynomials, and a wrong node fails.
  - j = 1: the trace part, in four trials.
  - j = 2: a rank-1 (½,½) channel, which vanishes at k·ε = 0.
  - j = 3, 4: no allowed type at null k, with timelike-k controls where those types do occur.
- **R1: twelve second-order rank-10 modules and three controls,** under reading (ii), at one random section.
  - The G²-module relations hold for every module.
  - The lumped dim P_k ≤ 2, with 2 attained; the principal dim P_k ≤ 1.
  - Some rivals gain a section that is not B₁-fixed.
  - (N3a) imposes at most one condition.
  - Lemma B's count, which is deterministic, allows no (N2) signature on any rival.
  - The controls give (6,4) on Sym² and the definite form on ℝ¹⁰.
  - The sampled column is reported, but used only on the controls.
- **R2: the three rivals above.**
  - Each form passes at its chosen section, with signature (10 − dim P_k, dim P_k).
  - The same form passes at 10/10 further sections for the two (b) rivals, and at 0/10 for the distinct-weight one.
  - Each fails at a nonzero natural section in the kernel of the second-order link.
- **The referee's independent checks** pass 29/29:
  - r7a: the type facts for j ≤ 5, as spaces of intertwiners;
  - r7b: modules built from the chain rule, the full g₂, the three conventions and the three planes;
  - r7c: the note's checks, and the every-section argument on the twelve R1 rivals.

**Limits.**
- The two conventions are part of the premise. Theorem 2′ holds for all nine combinations. What (N2) is used for
  depends on them, as above.
- Lemma A′ rests on Lemma A's list of the Lorentz types of rank-10 composition factors (§8; audit §8.3).
- It is kinematic only, at the base metric η, as before. (N0), (N2) and naturality stay premises.
- No module of order ≥ 3 is computed. Lemma A′ does not need one, since for j ≥ 3 the symbol vanishes by types. The
  referee sketches why no rank-10 bundle of order ≥ 3 may exist at all; that is not claimed here.
- Novelty: not searched.

**Referee (third pass) and dispositions (30 Oct).**

| item | finding | disposition |
|---|---|---|
| T3-M1 | "(N2) now does real work" depends on an unstated section convention, and at every nonzero natural section it is false | Accepted. The two conventions are stated, and "What (N2) is used for" gives the result for each, with the referee's every-section argument. R2 tests the three section conventions. The §0, §6 and §8 notes are reworded |
| T3-S1 | The (8,2) class and the attained bound 2 come from the lumped plane, so "Everything below holds for it too" is false | Accepted. Three gauge planes are defined, Lemma A′ gives the bound for each, and R1 checks the principal bound |
| T3-S2 | Six PASS lines could not fail, and the sampled column misleads | Accepted. R0.sum is replaced by the minimal-polynomial test with a wrong-node control, and R0.2a is dropped (empty at j = 2). R1.B and the weighted-density control use Lemma B's deterministic count, and the column is relabelled. There are now 31 checks, each able to fail |
| m1 | Jets up to order r − 1; state the converse; the docstring's "above the first" | Accepted (the reading (ii) paragraph; the docstring) |
| m2 | η⁻¹ ⊗ M on covector blocks, η ⊗ M on vector ones | Accepted (Lemma A′ remark) |
| m3 | The second-order direction sits in a covector block | Accepted (remark; "What (N2) is used for") |
| m4 | The rival signatures are exactly (9,1) and (8,2); which bundles need (N2) | Accepted ("What (N2) is used for") |
| m5 | The bracketing (Sym²T* or Sym²T) ⊗ …, accepted in the second pass (P2-m5) but not applied | Applied in Theorem 2′, and in place in Theorem 2 |
| m6 | R1's modules all have trace links, so the remark that the trace observation is not needed rests on R0.2 and r7a | Accepted (remark; Computations) |
