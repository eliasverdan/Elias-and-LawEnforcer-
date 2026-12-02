# Test WN: widening the naturality premise (17 Nov 2026)

Author, 17 Nov: "Widen naturality". Protocol: `PROTOCOL_WN.txt`, frozen in `working/FREEZE_WITNESS_WN.txt` before any
run. Script: `working/wn_check.py`, output `working/wn_check_output.txt`. Status: **unrefereed** until §7 is filled.

## 0. Result in one paragraph

*Revised after the referee (§7); the corrections are in `DISPOSITIONS_WN.txt`, which takes precedence.*

**Widening naturality costs little, and it shows which premise carries the characterisation.** Six rank-10 internal
spaces pass (N0), (N2), (N3a) and (N3b⁺) if the gauge planes may come from anywhere (stage A, as predicted): the
Sym² type, Λ¹⊕Λ² (the de Sitter/anti-de Sitter module), Λ²⊕4 scalars, two vectors ⊕ 2 scalars, a vector ⊕ 6
scalars, and two Majorana spinors ⊕ 2 scalars. Now take the gauge planes to be the symbols of the diffeomorphism
action at the **natural section built from g (or from its jets)**, at a flat point, at any order and in any of the
record's conventions. Then only the Sym² type survives (stage B: **WN-HOLDS**). The orbit map identifies the
internal space with the space of metric variations, (N3a) gives G_{−1/2}, and positivity gives (6,4). The clause
"built from g" is needed. If the section is merely Lorentz-fixed at the point, the zeroth-order term ξ^μ∂_μs of the
Lie derivative survives, and the referee's counterexample (T*M ⊕ T*M ⊕ R², with sections linear in coordinates)
passes with two vectors ⊕ 2 scalars (DISPOSITIONS M1). The result covers natural vector bundles (the record's case),
nonlinear natural bundles and spin gauge-natural bundles with the Kosmann lift. So (N1′) is **replaced by a weaker
naturality premise**: diffeomorphisms act on the internal space, at a section built from g, and they are the only
gauge redundancy that acts on it. It is not removed. Stage A alone shows that positivity without this premise
admits six spaces. Stage C, at symbol level only, exhibits other local symmetries that produce the five rivals; it
does not show that viable rival gauge theories exist. Parity (det rule) removes only Λ¹⊕Λ². The premise is a
premise, not derived. Refereed once (MINOR REVISION, 1 MUST / 5 SHOULD / 7 MINOR, all accepted).

## 1. Question

BIG's positivity theorem (Thm why:thm:positivity; `notes/no_new_constants_2026-10-29/NOTE.md` §8–9) assumes (N1′):
the internal space is the fibre of a natural *vector* bundle. Its referee (l.253) noted that nonlinear natural
bundles and gauge-natural bundles (spinors) were excluded by fiat. Does the characterisation survive without (N1′),
and if not, which premise carries it?

## 2. Setting

At a point with flat metric η, the internal space is a real 10-dimensional module T of L = Spin⁺(1,3) (the isotropy
of a section built from g; this covers natural, nonlinear natural and spin gauge-natural bundles at any order, with
T the tangent space of the fibre at the section in the nonlinear case), with a nondegenerate invariant symmetric
form B, and for each null k a subspace P_k, equivariant in k, with P_{ck} = P_k. Premises: (N0), (N3a), (N3b⁺) as
in the record; the rank 10 and the allowed signatures (6,4), (4,6), definite come from (N2) through Lemma
why:lem:net and Prop why:prop:fact, which use only the quadratic space.

Notation: H is the boost along k (H k = k), J the rotation about k, p the 4-dimensional stabiliser of the ray Rk
(H, J and two null rotations N), T_a the H-weight spaces, T_{>0} = ⊕_{a>0} T_a.

## 3. Stage A: the abstract classification [A; C]

**Lemma A1 (weight structure).** Let P ⊂ T be p-invariant, B-null, with B positive definite on Q = P^⊥/P. Then
(i) H and the null rotations act trivially on Q, so Q ⊂ (weight 0) and Q is a sum of helicity sectors;
(ii) for a ≠ 0, P_a is the annihilator of P_{−a} in T_a, so dim P = (dim T − dim T_0)/2 + dim P_0;
(iii) P_0 is a J-invariant null subspace of T_0 with P_0^⊥ ∩ T_0 / P_0 ≅ Q.

*Proof.* (i) On Q, p acts preserving a positive definite form. H acts semisimply with real eigenvalues on T, hence
on Q, and skew-adjointly: so H = 0 on Q. [H, N] = N makes ρ(N) nilpotent, and skew plus nilpotent is zero. (ii) B
pairs T_a with T_{−a} only (H-invariance), P and P^⊥ are H-graded, and (P^⊥)_a = ann_{T_a}(P_{−a}); Q_a = 0 for
a ≠ 0 gives (P^⊥)_a = P_a. (iii) is the weight-0 part. ∎

*p-invariance of P_{k₀} is equivalent to an equivariant family k ↦ P_k with P_{ck} = P_k: L acts transitively on
null rays, and the ray stabiliser is connected (referee m4).*

*The criterion below assumes dim Q = 2, equivalently dim P = 4. That follows from the premises: (N2) allows the
signatures (6,4), (4,6) or definite; Lemma why:lem:index makes the negative index equal to dim P; (4,6) would need
n − 2d < 0; and d = 0 means a positive definite form, which forces L to act trivially and is excluded by (N0).
Without this the "iff" fails: V+6·1 with scalars (4,2) has dim P = 3 and signature (7,3) (referee S1).*

**Criterion.** Such a P with dim Q = 2 exists iff exactly one helicity sector of (T_0, B) has real signature (q+2, q) and every
other sector is split (q, q). Necessity: Lemma A1 (iii), with J-invariant null subspaces of a sector of helicity
m ≠ 0 being complex for the complex structure J/m, so of even real dimension. Sufficiency: P = T_{>0} ⊕ P_0, with
P_0 a maximal J-invariant null subspace of T_0. It is p-invariant, because N maps T_0 into T_1 ⊂ T_{>0} and
preserves T_{>0}; it is null, because B(T_{>0}, T_{≥0}) = 0. Then dim P = 4 and B has signature (6,4) (Lemma why:lem:index).

**Modules.** Real irreducible L-modules of dimension ≤ 10: 1, V = (½,½), M = Majorana (½,0)⊕(0,½) (4),
L2 = (1,0)⊕(0,1) (6), S3 = (3/2,0)⊕(0,3/2) (8), Y = (1,1) (9), W = (2,0)⊕(0,2) (10). On M and S3 the invariant
bilinear forms are antisymmetric. A real symmetric form on the realification of a complex module U is the real part
of either an invariant complex-bilinear form on U or an invariant Hermitian form. On (j,0) the bilinear form is
antisymmetric for half-integer j, and an invariant Hermitian form would need U ≅ Ū*, but the conjugate dual of
(j,0) is (0,j). So M and S3 need even multiplicity for a nondegenerate symmetric
form. Eleven rank-10 modules (10×1 excluded by N0).

Run (`working/wn_check_output.txt`; random forms seed 20261117, 400 per module plus basis directions; for each
passing form P was built and checked: dim 4, p-invariant to 1e-15, null to 1e-15, P^⊥/P of signature (2,0), B of
signature (6,4)):

| module | invariant symmetric forms | result |
|---|---|---|
| W | 2 | OUT: T_0 is one helicity-0 plane of signature (1,1) for every form |
| Y + 1 | 2 | SURVIVES (97/402 forms): exactly when B is positive on the helicity-2 gravitons and negative on the scalar, i.e. G_λ with λ < −¼; Q = the gravitons |
| S3 + 2·1 | 3 | OUT: no nondegenerate symmetric form |
| L2 + V | 3 | SURVIVES (225/404): every form with B positive on spacelike V; Q = helicity ±1 of V |
| L2 + M | 2 | OUT: no nondegenerate symmetric form |
| L2 + 4·1 | 12 | SURVIVES (75/400): scalars of signature (3,1); Q = two scalars |
| V + V + 2·1 | 6 | SURVIVES (40/402): the 2×2 form on the V copies split, scalars positive; Q = the scalars |
| V + M + 2·1 | 4 | OUT: no nondegenerate symmetric form |
| V + 6·1 | 22 | SURVIVES (136/400): scalars split (3,3); Q = helicity ±1 of V |
| M + M + 2·1 | 5 | SURVIVES (64/404): scalars positive; Q = the scalars |
| M + 6·1 | 21 | OUT: no nondegenerate symmetric form |

Word: **A-AS-PREDICTED** (six survivors, as registered). So, without a premise on where the gauge planes come from,
the space of metrics is one of six rank-10 internal spaces that pass (N0), (N2), (N3a) and (N3b⁺). Positivity
alone does not single it out.

## 4. Stage B: diffeomorphism symbols [A; C]

**Standing hypothesis (DISPOSITIONS M1).** The section s is the natural section built from g, or from its jets
(reading (ii)), and x is a flat point. In affine coordinates at η, s is then translation-invariant, so the
zeroth-order term ξ ↦ ξ^μ∂_μ s(x) of the Lie derivative vanishes. Its symbol would carry no k and would escape the
sum over j ≥ 0 below. A section that is only Lorentz-fixed at x does not suffice: the referee's T*M ⊕ T*M ⊕ R²
with s = (a x_ν, a′ x_ν, φ₁, φ₂) has a k-independent 4-dimensional diffeomorphism image V⊗w, and passes with two
vectors ⊕ 2 scalars (`working/referee/ref_wn_checks.py`). For spin gauge-natural bundles, the diffeomorphisms act
through the Kosmann lift. Its first-order part is antisymmetric, so it lies in so(1,3) and kills an L-fixed s.
Vertical gauge automorphisms are excluded by hypothesis: including them is stage C.

**Lemma B1 (reach).** Let φ_j : V ⊗ Sym^{j+1}V → T be L-equivariant (φ_0 vanishing on Λ²V, since L fixes the
section). At null k, k^{j+1} lies in the harmonic part ((j+1)/2, (j+1)/2), so φ_j(ξ ⊗ k^{j+1}) lies in types
(a, b) with a, b ≥ j/2 and |a − b| ≤ 1. Among the types of a rank-10 module this leaves: the scalar at j = 0 (image
spanned by k·ξ, dimension ≤ 1); Y at j = 0 (traceless part of k⊙ξ, dimension 4) and j = 2 ((k·ξ)k⊗k, dimension 1,
inside the former); V at j = 1 ((k·ξ)k, dimension 1). L2 is excluded at j = 0 by the vanishing on Λ²V; W, M and S3
are never reached. ∎

**Corollary B2.** dim P_k ≤ 1 + 1 + (4 if T ⊃ Y). So every module without a Y summand has dim P_k ≤ 2 < 4, and
fails. The only rank-10 module with a Y summand is Y + 1. There P_k = φ_0(k⊙V), 4-dimensional if φ_0 is nonzero on
both summands (if it kills the trace, (N3a) forces the Y-part of B to vanish, so B is degenerate; if it kills Y,
dim P_k ≤ 2). φ_0 is then an isomorphism Sym²V → T, and (N3a) pulled back is GM's condition (P): B = c·G_{−1/2},
and (N3b⁺) gives c > 0 and signature (6,4). ∎

Run: intertwiner spaces for j = 0..4 (largest domain V ⊗ Sym⁵V, dimension 224). Reached at null k: scalar at
j = 0 (dim 1), Y at j = 0 (dim 4), V at j = 1 (dim 1), Y at j = 2 (dim 1); nothing at j ≥ 3; L2, W, M and S3 never.
This matches Lemma B1 exactly. Loose upper bounds on dim P_k for a fixed realisation (min(multiplicity, intertwiner
dimension) × image dimension, summed; not R_k itself, referee m2): Y+1: 6 (the j = 2 image lies inside the
j = 0 one, so the actual dimension is 4); L2+V 1; L2+4·1 1; V+V+2·1 3; V+6·1 2; M+M+2·1 1. On Y+1, for 20 random
(φ_0, B) pairs, the form making φ_0(k⊙V) null pulls back to G_{−1/2} exactly (λ = −0.5 to 1e-9), with P^⊥/P of
signature (2,0) and B of signature (6,4).

Word: **WN-HOLDS** (with the standing hypothesis above, which the protocol's SETTING states, l.22, but its WORDS
l.69–71 omit). BIG's positivity theorem holds with (N1′) replaced by: the internal space at a flat point is a
finite-dimensional real module of the (spin) Lorentz isotropy of the natural section built from g (or its jets),
with a nondegenerate invariant symmetric form, and its gauge planes are the symbols of the diffeomorphism action at
that section (any order, any of the three conventions). This is a weaker naturality premise, not none (referee S4). The conclusion is also slightly stronger than before. The orbit map φ_0 identifies the
internal space with the space of metric variations Sym²V; it is not assumed to be Sym²T*.

## 5. Stage C: other local symmetries (exploratory, symbol level)

All five rivals are REALISED at symbol level (run 3) by equivariant first-order symbols of local symmetries that
are not diffeomorphisms: L2+V by a 0-form and a 1-form gauge parameter (δA = dθ, δB = d Λ up to a duality rotation
fixed by B); L2+4·1 by δB = dΛ plus a scalar shift δφ = c ∂·ε along a null scalar direction; V+V+2·1 by δA_{w'} = dθ
and δA_w = *(dΩ) (2-form parameter); V+6·1 by δA = dθ and three scalar shifts along a null 3-plane; M+M+2·1 by
δψ_i = ∂̸ ε_i. Symbol level only. Several of these make whole fields pure gauge or are not the gauge symmetries of
any healthy local action we know of; none was checked for one. Run 2 reported M+M+2·1 NOT REALISED because of a
tolerance bug (FREEZE_WITNESS run history), not a real obstruction.

Reading fixed in the protocol: since WN-HOLDS and the rivals are realised, **what carries the characterisation is
that the gauge redundancy acting on the internal space is the diffeomorphism group, at a section built from g**,
together with positivity, (N0) and (N2). It is not naturality of a vector bundle. Stages A and B already give this
reading; stage C only illustrates it. It shows symbols, not viable rival gauge theories (referee S5).

## 6. Parity

Determinant of P = diag(1,−1,−1,−1), over the invariant choices (orientation twists of scalar and Y summands,
the two-parameter parity solutions on L2, W, M, S3): Y+1 can have det −1 (it does, as Sym²: (det A)⁵); L2+V has
det +1 always, so neither P nor T is compatible with one chiral family (as BIG Prop why:prop:reflect says for the
competitors); the other four can reach det −1 through a pseudoscalar or a twist. So parity removes one rival of six,
L2+V (the de Sitter/anti-de Sitter module), and not the others. Reported only; P-type versus C-type was not
classified for the rivals.

**Registered parity checks (run 4, referee S3).** For each survivor and 6 passing forms, the script searched the
maps that satisfy the parity relations on T for one that is an isometry of B and maps P_k to P_{Pk} (P_{Pk} = g P_k,
with g the rotation by π about x). It used 40 least-squares starts per form.

| module | result over 6 passing forms |
|---|---|
| Y + 1 | 6/6: an isometric, P_k-compatible parity exists, **always with det −1** (forced, not just possible) |
| L2 + V | 6/6: P_k-compatible maps exist, none isometric for these (generic) forms; det is +1 for every parity anyway |
| L2 + 4·1 | 3/6 isometric and compatible (det ±1 both found); 3/6 none isometric |
| V + V + 2·1 | 6/6 compatible, det ±1 both found |
| V + 6·1 | 6/6 compatible, det −1 |
| M + M + 2·1 | 6/6 compatible, det ±1 both found |

This confirms the referee's hand results: on the space of metrics parity compatibility forces the one-family sign
det −1, and Λ¹⊕Λ² is never compatible. The other four rivals admit a compatible parity with det −1. Forms were
sampled, not exhausted.

## 7. Referee

Referee read 17 Nov by a separate instance: `working/REFEREE_WN.txt`, own checks `working/referee/ref_wn_checks.py`
(13 PASS, 0 FAIL). Verdict: MINOR REVISION, 1 MUST-FIX, 5 SHOULD-FIX, 7 MINOR, all accepted (`DISPOSITIONS_WN.txt`).
Confirmed: Lemma A1, the sufficiency half of the criterion, the module list and the absence of symmetric forms on M
and S3 at odd multiplicity, all eleven partitions and form counts, the six survivors (rebuilt from independently
constructed modules, 600 forms each), Lemma B1's type restriction, Corollary B2, the pull-back to G_{−1/2}, and
the parity determinant sets. Scope (referee m6): flat points only. Grassmann-odd fibres would change stage A (the
spinor survivors would read differently) but not stage B, which never reaches spinor types. Novelty: the
ingredients are folklore (little group, Gupta–Bleuler, Clebsch–Gordan, the standard gauge-natural machinery). No
statement of the combined rank-10 result was found in a light check from memory; no literature search was done.

## 8. Novelty (literature search, 17 Nov; `working/LITERATURE_WN.txt`)

A web search was run by a separate instance from primary sources. It lists the full texts it could not access:
Eck 1981, Terng 1978, Fatibene–Francaviglia 2003, Dixon 1994, and the body of Austermann's PLB paper.
- **Stage A (the six-type classification): NOT FOUND.** The ingredients are standard: Gupta 1952, Strocchi
  1967–70, Weinberg 1964 (PR 134 B882), Bekaert–Boulanger hep-th/0611263. Present it as a classification under
  stated premises, not as a new technique.
- **Stage B: PARTLY KNOWN.**
  - λ = −½ is known (Giacchini–de Paula Netto–Shapiro 2020; Vilkovisky). It is also implicit in the de Donder
    propagator.
  - The closest prior art is van Nieuwenhuizen 1973 (NPB 60, 478): ghost-freedom makes linearised Einstein unique
    among Lagrangians for a symmetric tensor, which fixes the same trace coefficient. It classifies Lagrangians for
    a given field, not internal spaces.
  - The signature (6,4) is known (Schmidt; Gil-Medrano–Michor–Neuwirther; Austermann).
  - Not found: the orbit-map step forcing T = Sym² across natural, nonlinear natural and spin gauge-natural
    bundles.
- **Naturality theorem (BIG why:thm:natural): PARTLY KNOWN.**
  - Its first step (an irreducible natural vector bundle is a GL(4) irrep) is Kolář–Michor–Slovák 13.12–13.13 and
    14.8, crediting Terng 1978. Cite it there.
  - The selection of Sym²T* by one family's chirality was not found. The nearest analogue is choosing a signature
    by spinor content for 14-dimensional groups (Maraner 2004 hep-th/0310240; Nesti–Percacci 2010).
- Kosmann-lift setting: Fatibene–Ferraris–Francaviglia–Godina, GRG 30 (1998) 1371, gr-qc/9608003. KMS 34.22 notes
  that spinor representations cause problems in the natural-bundle setting.
- **Record item:** Austermann is now published, Phys. Lett. B 877 (2026) 140447, doi 10.1016/j.physletb.2026.140447
  (13 Apr 2026): (6,4), Pati–Salam, sin²θ_W = 3/8, one 16, three generations via K3. It gives no uniqueness or
  naturality argument and no account of λ. (Checked 17 Nov: BIG, SHORT, S4 and GM already cite the PLB version as
  `Austermann`, beside the Zenodo items; nothing to change.)
