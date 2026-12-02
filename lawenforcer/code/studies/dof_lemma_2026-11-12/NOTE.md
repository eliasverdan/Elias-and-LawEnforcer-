# The spin content of a metric-only theory (the "counting lemma")

12 November 2026. Written at the author's request, after the question "do we need to construct the dynamics on the
whole Y^14 bundle, rather than just in 4D?". Status: **refereed once** (12 Nov; 3 MUST-FIX, 7 SHOULD-FIX, 7 MINOR; all MUST and SHOULD items applied, §6). The
first draft is kept as `NOTE_before_referee_fixes.md`.
The lemma is textbook material; it is recorded here for the record's use and is not claimed as a result.

Grades: [T] proved here and checked by the script; [L] taken from the literature; [A] argued; [I] inference.

## 0. Summary

- **What was asked for.** On 16 October I said in chat that "anything determined by the 4D metric has at most
  gravity's 2 polarisations, and Pati–Salam needs 42", and offered to write that up as a lemma. It was never written.
- **That claim is wrong as stated.** A theory of the metric alone can have more than two degrees of freedom. Quadratic
  gravity has eight: the graviton's two, five of a massive spin-two field and one scalar [L, Stelle 1978]. With more
  derivatives, or non-local form factors, the number is not bounded.
- **The correct statement is about spin, not number (Lemma S).** Around Minkowski space, a diffeomorphism-invariant
  theory of the metric alone has massive quanta of spin two and spin zero only, whatever its derivative order and
  whether or not it is local. With an Einstein term its massless quanta are the graviton's two helicities. Without
  one, as in conformal gravity, the massless sector also has one pair of helicities ±1 [L, Riegert 1984]. In no case
  is there a multiplet with an internal index, so no non-abelian gauge bosons.
  [Qualified 13 Nov 2026 after the S5 referee read (standalone_papers/S5_naturality/REFEREE_S5_2026-11-13.txt, S5):
  "in no case" is shown for k² ≠ 0 and for the massless sector with an Einstein term or as in conformal gravity; for
  kernels with higher-order zeros at k² = 0 the massless content is not analysed here.]
- **The first draft of this note overreached here too.** It said "no vector particles, so no gauge bosons". The
  referee's counterexample is conformal gravity (§6).
- **Part of this was already in the record.** The door H3 note (20 Oct) says that a functional of the metric "has no
  Cauchy data of its own", so its condition C2 ("own quanta") "fails by definition"
  (`../door_h3_nonlocal_2026-10/NOTE.md` l.75, l.233–236). The obstruction audit remarked that the decision then
  rests in practice on C1 and C3. Lemma S gives the non-definitional form of C2: it says which quanta the metric's own
  dynamics can have.
- **Effect on the record.** No grade changes and no input is lowered. The lemma answers the Y^14 question in its first
  reading (§3) with one argument that does not depend on the action.

## 1. Setting

Let S[g] be a functional of a Lorentzian metric g on R^4 and of nothing else, with:

- (S1) S is invariant under diffeomorphisms;
- (S2) Minkowski space is a stationary point;
- (S3) the second variation at η exists as a bilinear form whose kernel is a function of k, not only a
  distribution, for k² ≠ 0: for h = g − η it is ½ ∫ d⁴k/(2π)⁴ B_k(h(−k), h(k)), with B_k a bilinear form on
  V = Sym²(R⁴)*.

Nothing is assumed about the derivative order, locality or parity; invariance under orientation-preserving
diffeomorphisms is enough. Translation invariance and covariance under the connected Lorentz group,
B_{Λk}(Λh, Λh') = B_k(h, h'), follow from (S1), since Poincaré transformations are diffeomorphisms that fix η. (S3)
is the real assumption: a functional with no quadratic expansion at η is outside the lemma (§4(e)).

By (S1) and (S2), B_k is invariant under linearised diffeomorphisms: B_k(k⊙ξ, h) = 0 for all ξ and h, and likewise
in the other argument. The pure-gauge plane is N_k = {k⊙ξ}, of dimension four (the gauge-metric paper's N_k, there
for null k). So N_k lies in the radical of B_k, which is stronger than N_k being totally null (the gauge-metric
paper's condition (P)).

Symmetry of B_k at fixed k is not automatic: the second variation gives a kernel with K(k)ᵀ = K(−k). The little group
admits one antisymmetric invariant form besides the five symmetric ones. With N_k in the radical on both sides the six
reduce to the same two, both symmetric, and K(k)ᵀ = K(−k) then makes a and c even, so they are functions of k²
(referee's check, §6).

## 2. Lemma S

**Lemma S [T].** Let k² ≠ 0, and let B be a symmetric bilinear form on V that is invariant under the little group of
k in SO₀(1,3) and has N_k in its radical: B(n, h) = 0 for all n in N_k and h in V. Then B = a P² + c P⁰ˢ, where P² and P⁰ˢ are the forms of the transverse traceless
part and the transverse trace part of h (the Barnes–Rivers projectors with the Minkowski pairing). Without the gauge
condition the invariant symmetric forms are five-dimensional.

*Proof.* Take k timelike; the little group is SO(3) and k^⊥ = W is Euclidean of dimension three. Then
V = Sym²₀(W) ⊕ R·tr_W ⊕ k⊙W ⊕ R·k⊙k, of dimensions 5 + 1 + 3 + 1: spins 2, 0, 1, 0. The spin-two and spin-one
summands are absolutely irreducible and inequivalent, so by Schur's lemma an invariant symmetric form is a multiple
of the invariant form on each, plus a symmetric 2 × 2 form on the two scalars: 1 + 1 + 3 = 5 parameters. The gauge
plane is N_k = k⊙W ⊕ R·k⊙k: the whole spin-one part, and one scalar line. Having N_k in the radical removes the spin-one
coefficient and leaves a 2 × 2 scalar form with k⊙k in its radical, which has rank at most one: one parameter. So
two parameters remain, supported on Sym²₀(W) and on the scalar line complementary to k⊙k, which is the transverse
trace. For k spacelike the little group is SO₀(1,2), W is Lorentzian of dimension three, and the same decomposition
and count hold, the summands of dimensions 5 and 3 being irreducible and inequivalent; the decomposition is explicit,
so complete reducibility is not needed. The invariant form on Sym²₀(W) is then indefinite, of inertia (3,2). Parity
is not used. ∎

**Corollary S1 (no spin one at k² ≠ 0) [T for k² ≠ 0; L for k² = 0].** Under (S1)–(S3) the quadratic action is
a(k²) P² + c(k²) P⁰ˢ. The propagating modes are solutions of B_k h = 0 modulo N_k, which exist only where a or c
vanishes, and they lie in the transverse traceless part (five components at a zero with k² ≠ 0) or in the transverse
trace (one component). No mode at k² ≠ 0 has spin one.

At k² = 0 the projectors are singular and the lemma does not apply. In a local theory a and c both vanish there, with
c = −2a + O(k⁴). If the zero of a is simple (an Einstein term), the massless modes are helicity ±2 only
[L, van Nieuwenhuizen 1973; Stelle 1978]. If it is of higher order, as in conformal gravity (a ∝ k⁴, c = 0), the
massless sector has helicities ±2, ±1 and a second ±2: six degrees of freedom [L, Riegert 1984]. The ±1 pair is the
remnant of the spin-two multiplet. At null k the direction n̄⊙e is not pure gauge; in Einstein gravity the field
equation removes it, not gauge invariance.

- Away from k² = 0 there is one spin-two multiplet for each zero of a and one scalar for each zero of c. The number
  is not bounded. At k² = 0 the zeros of a and c are tied and carry the graviton together: quadratic gravity has
  four zeros between a and c and three sets of quanta (2 + 5 + 1 = 8).
- The modes carry no internal index. Distinct zeros have distinct masses; a multiple zero is a higher-order pole, not
  a multiplet [A] (conformal gravity's zero at k² = 0 is one). So there is nothing for a non-abelian algebra to act
  on beyond the little group itself.
- Health is a separate matter. Extra real, simple zeros of a polynomial a or c come with residues of alternating
  sign (partial fractions); quadratic gravity is the example, with a massive spin-two field of negative energy
  [L, Stelle 1978]. Non-local form factors with no extra zeros have only the graviton
  [L, Biswas–Gerwick–Koivisto–Mazumdar 2012].

**Corollary S2 (an action on Y evaluated on the section) [I].** Let 𝒮 be any functional on the total space Y of the
bundle of metrics that is covariant under the lifts of diffeomorphisms of the base, and let S[g] be its value on the
section g. If no field other than g enters, S is a diffeomorphism-invariant functional of the metric alone. If it
also satisfies (S2) and (S3), Corollary S1 applies: it has no massive vector, and no multiplet of vectors, whatever
𝒮 is; with an Einstein term it has no massless vector either. None of the hypotheses is established for any actual
trace on Y: the record's own operator D_Y carries a supplied so(6,4) connection
(`../dynamics_options_2026-10-13/working/B_y14.txt` §1.1), which is a field besides g.

**Corollary S3 (composite connections) [A].** A connection ω[g] built from the metric by any rule has no quanta
beyond the metric's own. Under (S1)–(S3) those have spin two or zero at k² ≠ 0, and Corollary S1 gives the massless
case. This is the non-definitional form of the door
H3 note's condition C2, and it is independent of the naturality theorem's statement that the linear field strength
of a regular or frame-associated rule vanishes.

## 3. The Y^14 question

The question has two readings.

1. *An action on Y, evaluated on the metric as a section.* Corollary S2: gravity plus, at most, further quanta of
   spin two and zero (massive; for the massless sector see Corollary S1). This holds whatever the action, when
   nothing but g enters. It is independent of, and consistent with, the record's Y^14 closures
   (`../dynamics_options_2026-10-13/working/B_y14.txt`), which rest on other theorems (naturality, homogeneity, Schur
   convexity, indefiniteness).
2. *Fields on Y that depend on the fibre's coordinates.* These are not functionals of the metric alone, and Lemma S
   does not apply. They are the Kaluza–Klein reductions the record has tested: the null-direction space, Test KS
   (EXIT S: ghost gauge fields and a tachyonic spin-two tower in the natural (5,3) class; a healthy metric is
   declared), the flux tests (no chiral matter, by index zero) and the repair search.

## 4. What the lemma does not cover

- (a) *Other backgrounds.* The proof uses the Poincaré symmetry of Minkowski space. The analogue on de Sitter and
  anti-de Sitter space is expected but not checked here. On a Friedmann–Robertson–Walker background "spin one" is
  not defined by Lorentz representations.
- (b) *Bound states.* The lemma is about the linearised theory. Composite vectors are a separate route, which the
  record tested as hidden local symmetry (Test HLS: dead for the contents considered; door H12† OPEN-GENERIC).
- (c) *Vacua that are not Lorentz invariant*, such as an aether or a foliation (door H0b, CLOSED (data)).
- (d) *Any field besides the metric*, including fields on Y that depend on the fibre (§3, reading 2), and an
  independent connection or torsion in a metric-affine or first-order formulation.
- (e) *Functionals with no quadratic expansion at η.* These are in the region of door H4.
- (f) *Zeros of a or c at spacelike k²* are tachyons; the lemma counts them as modes and says nothing more.
- (g) *Massless modes when a has a multiple zero at k² = 0* (no Einstein term): conformal gravity has a helicity ±1
  pair. Covered by Corollary S1 as corrected, not by Lemma S.
- (h) *Degenerate kernels*, a ≡ 0 or c ≡ 0 (pure R² has a ≡ 0; conformal gravity has c ≡ 0): there is extra linear
  gauge invariance, and the linear count can differ from the non-linear one. The lemma is silent on quanta that are
  invisible at quadratic order around Minkowski space.
- (i) *Singularities other than poles.* For non-local a, c with branch cuts a cut is a continuum, still of spin two
  or zero by the lemma. For a non-local theory in which c does not follow −2a at k² = 0, a massless scalar can
  appear.
- (j) *Dimension and reduced invariance.* The lemma is stated for R⁴; the argument for n ≥ 3 is not checked. Under
  TDiff there is one more scalar and, for k² ≠ 0, still no vector; not checked here.

## 5. The check

`spin_content_check.py` (numpy only; log `spin_content_check_run1.log`). For six random timelike and six random
spacelike momenta it computes, by singular-value decomposition:

- the little group of k in so(1,3): dimension 3;
- the symmetric bilinear forms on V invariant under it: dimension 5;
- those that also vanish on N_k: dimension 2;
- their joint radical: dimension 4, equal to N_k;
- the rank of a generic member: 6 = 10 − 4; and the two degenerate members of the pencil, of ranks 5 and 1, with
  multiplicities 5 and 1;
- for timelike k, that {k⊙ξ : ξ(k) = 0}, of dimension 3, lies in N_k. This is true by construction and cannot
  fail (referee S7); so are the little-group dimension and the dimension of N_k.

All twelve cases pass. The referee's scripts (`crux_paper/working/referee_spin_2026-11-12/`) compute what this
script stipulates or leaves out: the spin-one isotypic part from the little-group Casimir (multiplicities 5, 3, 2 at
j = 2, 1, 0; the j = 1 space lies in N_k), the explicit Barnes–Rivers forms (their span is the two-dimensional
solution space), the antisymmetric invariant form, and the plane-wave count at null k (Einstein kernel: helicities
±2; the kernel k⁴P²: helicities ±2 and ±1). The script does not assume parity (the little group is connected), and it does not assume the
five covariant tensor structures: it solves for the invariant forms.

Neither set of scripts checks Corollary S2's hypotheses for any particular action on Y, §4(a), the second ±2 pair
of conformal gravity, or the full texts of the references (only Stelle's abstract and INSPIRE's records were seen).

## 6. Record

- Proposed, **not applied**: a dated line in the blueprint's H3 rows and in START_HERE pointing here.
- Applied to the crux paper on 12 Nov: Remark `gauge:rem:spin` in Section "What a Lorentzian metric can build", a
  clause in "What stays open", a source-table entry, and four references checked against INSPIRE
  (`crux_paper/tools/refs_spin.tsv`, `refs_riegert.tsv`).
- My 16 October chat claim ("at most 2 polarisations") is withdrawn in favour of Lemma S.
- **Referee read, 12 Nov** (`crux_paper/working/referee_spin_remark_2026-11-12.txt`, with independent scripts).
  Lemma S and its counts were confirmed. Three MUST-FIX items:
  - M1: "no spin one at any mass" was false at k² = 0 (conformal gravity);
  - M2: "one set of quanta for each zero of a and of c" miscounts at k² = 0;
  - M3: the paper's clause on a trace over the total space had to be conditional.
  All three, the seven SHOULD-FIX items and the minor ones bearing on this note were applied here; in the paper,
  pairs P1–P5 and P7, with Riegert's entry taken from INSPIRE.

## References

- P. van Nieuwenhuizen, Nucl. Phys. B 60 (1973) 478.
- K. S. Stelle, Gen. Rel. Grav. 9 (1978) 353.
- T. Biswas, E. Gerwick, T. Koivisto, A. Mazumdar, Phys. Rev. Lett. 108 (2012) 031101, arXiv:1110.5249. (Their a and
  c are different functions from this note's.)
- R. J. Riegert, Phys. Lett. A 105 (1984) 110.
