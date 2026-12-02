# Test RV: replacing the diffeomorphism premise by a consistency premise (17 Nov 2026)

Author, 17 Nov: "lets keep working on the diffeomorphism premise. if we can turn this into a significantly stronger
result, it would significantly strengthen the paper". Protocol `PROTOCOL_RV.txt`, frozen in
`working/FREEZE_WITNESS_RV.txt` before the script existed. Script `working/rv_check.py`, output
`working/rv_check_output.txt`. Post-hoc checks (outside the protocol): `working/rv_posthoc.py`.
Status: refereed once, 17 Nov (§7).

> **Corrected after the referee (17 Nov). `DISPOSITIONS_RV.txt` takes precedence over this note.** Theorem RV is
> correct, but three claims below are withdrawn or changed: (1) the theorem needs an *irreducible* structure (rank
> at null k = generic rank) to conclude that the theory is linearised gravity; without it k² − Π_dD also passes;
> (2) "(N3a)/(A3) is derived" is withdrawn: nullness of the on-shell gauge plane is *equivalent* to irreducibility
> (referee's Lemma L); (3) "consistency premise" and "the rivals are excluded whether or not the symmetry is
> reducible" are withdrawn: Maxwell plus a two-form is a healthy theory on Λ²⊕V with signature (6,4), excluded
> only by irreducibility. The corrected statement is in S8, Theorem wn:thm:feynman and Remark wn:rem:feynman.


## 0. Result in one paragraph

**The diffeomorphism premise can be replaced by a consistency premise, and the nullness premise is then derived
(RV-UNIQUE, as registered).** Call a Feynman structure on (T, B) a Lorentz-covariant symbol Π(k), homogeneous of
degree two, with Π² = k²Π and BΠ symmetric. It is what a free, local, second-order gauge theory on T has when a
gauge-fixing term that fixes only the gauge brings its kinetic operator to k²B; then K = k²B − BΠ is the
gauge-invariant operator. Two lemmas do the work. (R1) im Π(k) is totally null at null k, so (N3a) is not a
premise. (R2) At null k, Π(k) raises the boost weight by 2, so its rank is at most Σ_a min(dim T_a, dim T_{a+2}):
4 on the Sym² type and 3, 2, 2, 1, 0 on the five rivals of Test WN. Since (N2) and positivity need rank 4, only the
Sym² type remains, and there the plane is k⊙V and B = c·G_{−1/2}, c > 0, signature (6,4). The script confirms it:
on Y+1 all 108 structures found are the de Donder one, with λ = −0.5; on every rival the largest null rank found
equals the bound. Post-hoc, the rivals also fail when gauge directions may disappear on shell (Proposition R3, by
hand, and numerically after one tolerance artefact was removed). Unrefereed until §7.

## 1. Question

S8's Main Theorem assumes (A5): the gauge planes of the internal space are those of the diffeomorphisms. Test WN
showed that without it five rivals pass, and that each rival can be given gauge planes by some other local
symmetry, at symbol level. The reviewer of S8 asked whether consistency conditions exclude those rivals. Here the
condition tested is that the gauge planes come from a free local gauge theory whose covariant inner product is the
internal form B.

## 2. Setting

T is a real 10-dimensional module of L = Spin⁺(1,3), B a nondegenerate invariant symmetric form. A **Feynman
structure** is an End(T)-valued polynomial Π(k), homogeneous of degree 2, with

- (F1) covariance: Π(Λk) = ρ(Λ)Π(k)ρ(Λ)⁻¹;
- (F2) Π(k)² = k²Π(k);
- (F3) BΠ(k) symmetric.

**Where it comes from.** Let K(k) be the symbol of a local, second-order, Lorentz-covariant quadratic action on T,
with gauge symmetry δφ = σ(k)ε, so K(k)σ(k) = 0. Suppose a gauge-fixing term N(k), symmetric and polynomial,
brings it to the Feynman form K + N = k²B, and that N fixes only the gauge: rank N(k) = dim ker K(k) for generic k.
Then N restricted to the gauge directions G_k = ker K(k) is k²B, a symmetric N of that rank is
k²B·Proj, with Proj the B-orthogonal projector onto G_k, and Π = B⁻¹N satisfies (F1)–(F3). Conversely (F1)–(F3)
give the local gauge-invariant operator K = k²B − BΠ. For Maxwell, Π = kkᵀη. For gravity, Π is the de Donder
structure and K is Fierz–Pauli.

The gauge plane at a null k is taken to be P_k = im Π(k). That is right when no gauge direction disappears on
shell, which is (F4) of the protocol. For a reducible symmetry (the two-form) the true gauge plane is larger than
im Π(k); such theories need ghosts for ghosts, and are outside the theorem (§4).

## 3. The theorem and its proof [A]

**Lemma R1 (null gauge planes are derived).** (F2) and (F3) imply that im Π(k) is totally B-null at every null k.

*Proof.* B(Πx, Πy) = xᵀΠᵀBΠy = xᵀBΠ²y = k²·xᵀBΠy = 0. ∎

**Lemma R2 (weight two).** Let k be null and H the boost with Hk = k. Then [H, Π(k)] = 2Π(k). So Π(k) maps the
weight space T_a into T_{a+2}, im Π(k) is invariant under the stabiliser p of the ray, and

  rank Π(k) ≤ Σ_a min(dim T_a, dim T_{a+2}).

*Proof.* By (F1), Π(eᵗk) = e^{tH}Π(k)e^{−tH}; by homogeneity, Π(eᵗk) = e^{2t}Π(k). Differentiate at t = 0. The
rotation J and the null rotations fix k, so they commute with Π(k). ∎

**Weight bounds** (boost weights from (j₁, j₂): m₁ − m₂; computed in `rv_posthoc.py`):

| module | boost weights (multiplicities) | bound | largest null rank found (run 1) |
|---|---|---|---|
| W | ±2, ±1, 0 (2 each) | 6 | no generic-rank-4 structure found |
| Y + 1 | ±2 (1), ±1 (2), 0 (4) | 4 | 4 |
| S3 + 2·1 | ±3/2, ±1/2, 0 (2 each) | 4 | (no nondegenerate form) |
| L2 + V | ±1 (3), 0 (4) | 3 | 3 |
| L2 + M | ±1, ±1/2, 0 (2 each) | 2 | (no nondegenerate form) |
| L2 + 4·1 | ±1 (2), 0 (6) | 2 | 2 |
| V + V + 2·1 | ±1 (2), 0 (6) | 2 | 2 |
| V + M + 2·1 | ±1 (1), ±1/2 (2), 0 (4) | 1 | (no nondegenerate form) |
| V + 6·1 | ±1 (1), 0 (8) | 1 | 1 |
| M + M + 2·1 | ±1/2 (4), 0 (2) | 0 | 0 |
| M + 6·1 | ±1/2 (2), 0 (6) | 0 | (no nondegenerate form) |

The bound is attained in every module where the search found structures.

**Theorem RV.** Let (T, B) be as above, with (N0) and (N2). Let Π be a Feynman structure, let the gauge plane at
null k be P_k = im Π(k), and let B be positive definite on P_k^⊥/P_k (N3b⁺). Then T ≅ Y ⊕ 1 ≅ Sym²V, there is a
Lorentz-equivariant isomorphism E: Sym²V → T with E(k⊙V) = P_k, and B∘E = c·G_{−1/2} with c > 0, of signature
(6,4).

*Proof.* By Lemma R1, P_k is null, so by (N2) and Lemma why:lem:index (as in Test WN, DISPOSITIONS S1)
dim P_k = 4. By Lemma R2 the bound must be at least 4, which leaves W, Y+1 and S3+1+1. S3+1+1 carries no
nondegenerate symmetric form. On W the weight-0 part is one helicity-0 plane of signature (1,1) for every form, so
(N3b⁺) fails (Test WN, Theorem A). So T = Y ⊕ 1.

There, im Π(k) ⊂ T_{≥0}, since the lowest weight is −2. So P_a = 0 for a < 0, and by Lemma A1 of Test WN (P_a is
the annihilator of P_{−a}) P_a = T_a for a > 0. P_0 = Π(k)T_{−2} is a null line in the helicity-0 plane of T_0,
spanned by the weight-0 vector u of Y and the scalar s. It is not u or s, which are not null. The equivariant
isomorphisms Sym²V → T are E_{a,b} = (a·traceless part, b·trace), with a, b ≠ 0. E_{a,b}(k⊙k) spans T_2 and
E_{a,b}(k⊙x), E_{a,b}(k⊙y) span T_1 for every a, b. E_{a,b}(k⊙l) lies in the helicity-0 plane with both components
nonzero, and its direction runs over all lines other than u and s as b/a varies, so one ratio b/a gives
E(k⊙V) = P_k. By Schur's lemma B∘E = a′·tr(h h′) + b′·tr h·tr h′, and nullness on k⊙V gives b′ = −a′/2 by the
identity (fib:star) of the gauge-metric paper. Positivity gives a′ > 0 and (6,4). ∎

What the proof uses of Π: covariance, homogeneity of degree two, (F2)–(F3) for nullness, and P_k = im Π(k). It does
not use the diffeomorphisms. Why the rivals fail: each needs a null gauge direction of boost weight 0 (WN: the
plane is T_{>0} ⊕ P_0), and a second-order structure can only produce a weight-0 gauge direction from a weight −2
vector, which only spin-two content has. The first-order symbols of WN's stage C have no such constraint. That
is why they could realise the rivals.

## 4. Run [C]

**Run 1 (registered).** Controls: the Maxwell structure Π = kkᵀη is found on V (rank 1 at generic and at null k);
on the two-forms every structure of generic rank 3 has rank 2 at null k, so reducibility is seen and there is no
constant-rank-3 structure. Then, per module, 400 random starts with generic rank 4 imposed:

| module | exact solutions | (generic rank, null rank) | verdict |
|---|---|---|---|
| Y + 1 | 108 | all (4, 4); the 40 examined all satisfy (F5), with B = c·G_{−1/2}, c > 0, λ = −0.5 to 1e-8, and gauge plane k⊙V | PASSES |
| W | 0 | none | FAILS |
| L2 + V | 124 | (4, 0) × 70, (4, 3) × 54 | FAILS (F4) |
| L2 + 4·1 | 166 | (4, 0) × 2, (4, 2) × 164 | FAILS (F4) |
| V + V + 2·1 | 169 | (4, 1) × 80, (4, 2) × 89 | FAILS (F4) |
| V + 6·1 | 148 | (4, 0) × 65, (4, 1) × 83 | FAILS (F4) |
| M + M + 2·1 | 130 | all (4, 0) | FAILS (F4) |

Word: **RV-UNIQUE**, as predicted (the prior was about 60 %). 0 FAIL. The search is a numerical statement; the
theorem rests on the proof of §3, whose weight bounds the run reproduces exactly.

**Post-hoc: the reducible loophole (outside the protocol).** (F4) excludes structures whose rank drops at null k.
For those, the gauge plane is the limit of the generic gauge directions, which is larger than im Π(k). Does a rival
pass with that plane?

*Numerically:* no. Of 60 rank-dropping structures examined per rival, none has a 4-dimensional limit plane that is
null with a positive quotient for a compatible nondegenerate B. (A first version reported 17 passes; they were
nearly degenerate forms passing an absolute tolerance. The test was made scale-invariant; see the run history.)

**Proposition R3 (the rivals fail without (F4)) [A].** On each of the five rivals, no Feynman structure of generic
rank 4 has a limit plane P_k^lim = lim_{k′→k} im Π(k′) that is totally B-null.

*Proof.* For k² ≠ 0, Π(k)/k² is a B-self-adjoint projector, so its image G_k is B-nondegenerate, and it commutes
with the stabiliser of k. Covariant polynomials of degree two are k²·A plus the traceless (1,1) channel.
- *Scalars.* On scalars only k²·γ occurs, γ a constant B-self-adjoint projector. Its image is constant and
  B-nondegenerate, so it is not null unless it is zero.
- *M ⊕ M ⊕ 2·1.* (1,1) ⊗ (½,0) contains neither (½,0) nor (0,½), so Π = k²A with A a constant projector of
  rank 4; its image is constant and nondegenerate, not null.
- *V ⊕ 6·1.* On V, Π is 0, kkᵀη, k² − kkᵀη or k² (images 0, Rk, k^⊥, V). Rank 4 needs a scalar part (not null), or
  k^⊥, whose limit contains non-null transverse vectors, or V.
- *V ⊕ V ⊕ 2·1.* On V ⊗ R², Π = kkᵀη ⊗ p_L + (k² − kkᵀη) ⊗ p_T with p_L, p_T projectors on R², self-adjoint for the
  2×2 form M. Rank 4 without a scalar part needs rank p_L = rank p_T = 1. A self-adjoint projector onto a line Rw
  has M(w,w) ≠ 0, and the limit plane contains k^⊥ ⊗ w, on which B = η ⊗ M(w,w) is not zero. With a scalar part the
  plane contains a non-null scalar direction.
- *L2 ⊕ 4·1 and L2 ⊕ V.* There is no covariant map between L2 and V or scalars in degree two, so Π is block
  diagonal. On L2, for timelike k, the invariant subspaces are 0, the whole space, and the three-planes R_θ(k∧V),
  with R_θ the duality rotation. Every invariant form on L2 is ρ⟨·, R_φ ·⟩. On G_k = R_θ(k∧V) it equals
  ρ cos(φ+2θ)·(k² ξ·ξ′ − (k·ξ)(k·ξ′)). The limit plane contains R_θ(k∧l), of norm −ρ cos(φ+2θ)(k·l)². Nullness
  needs cos(φ+2θ) = 0, and then B vanishes on G_k for every k, so G_k is degenerate. With a scalar part or a V part
  of rank 3 or 4 the plane is not null, as above; the remaining case, rank 1 on V and 3 on L2, is the one just
  excluded. ∎

So the rivals are excluded whether or not the gauge symmetry is reducible. Incidentally, up to the duality
rotation every form on the two-forms is the metric form. So WN's rival L2 + V is Maxwell plus a two-form whose
gauge symmetry is duality-rotated relative to its kinetic form, and no second-order local action has that.

**On Y + 1 without (F4).** All 108 generic-rank-4 structures found have constant rank 4. A hand proof that no
rank-dropping structure exists on Y + 1 is not written; it is not needed for Theorem RV, which takes
P_k = im Π(k), but it would be needed to state the theorem with limit planes.

## 5. What this does for S8

If the referee confirms it, S8's Main Theorem gains a second form, in which the diffeomorphisms are a conclusion:

> Let (T, B) satisfy (A1), (A2) and (A4). Suppose the gauge planes of T are those of a free local gauge theory in
> a Feynman gauge whose kinetic form is B (a Feynman structure, with P_k = im Π(k)). Then (A3) holds, T is the
> space of metric variations with B = c·G_{−1/2}, of signature (6,4), and the gauge symmetry is that of
> linearised gravity.

Premise (A3), nullness, becomes Lemma R1. Premise (A5), "diffeomorphisms only", is replaced by "the gauge planes
come from a second-order free gauge theory with a Feynman gauge". The five rivals are excluded by Lemma R2 for a
reason that can be said in one sentence: a null gauge direction of boost weight zero needs a partner of weight −2,
and only a spin-two field has one. The new premise is still a premise: it contains the identification of the
internal form with the covariant inner product (S8 §2.3). It is a consistency condition on the internal space as a
space of field values, which is what the reviewer asked for, and it does not mention the metric or
diffeomorphisms. Both forms of the theorem can stand side by side: the diffeomorphism form (WN) assumes nullness
and the origin of the gauge planes, and needs no action; the Feynman form (RV) assumes a free action and derives
both.

## 6. Limits

- Free theories at a flat point; second-order actions; bosonic T.
- The Feynman structure is a premise. It contains the identification of the internal form with the covariant inner
  product (S8 §2.3), now stated for any gauge theory, and the requirement that the gauge fixing fix only the gauge.
- P_k = im Π(k) excludes gauge directions that disappear on shell: reducible symmetries, and fields absent from the
  action. §4 reports a post-hoc look at that case.
- Close classical results: the uniqueness of the free massless spin-two Lagrangian (van Nieuwenhuizen 1973). What
  is different here is the question: which internal space, among Lorentz modules of rank 10 with one generation's
  spinor. Novelty not searched.

## 7. Referee

Referee read 17 Nov by a separate instance: `working/REFEREE_RV.txt`, with exact (sympy) and numerical checks in
`working/referee/` (47 PASS, 0 FAIL). Verdict: Theorem RV correct as stated, no counterexample within its premises;
major revision of the statement and of the claims built on it (3 MUST / 6 SHOULD / 7 MINOR, all accepted:
`DISPOSITIONS_RV.txt`). Confirmed: §2's derivation (with one missing step supplied), Lemmas R1 and R2, all eleven
weight bounds (also by an exhaustive rank test over the whole space of covariant quadratics, independent of the
search), every step of Theorem RV, and all five cases of Proposition R3. Added by the referee: result U (the
generic-rank-4 structures on Y+1 are exactly the conjugates of de Donder), Lemma L (null on-shell gauge plane iff
irreducible), and the healthy theories outside the premise (Maxwell + two-form; WTDiff gravity; first-order
Maxwell). Novelty: on Y+1 the result is van Nieuwenhuizen 1973; the classification over modules and Lemma L were
not found in a check from memory; no literature search was done.
