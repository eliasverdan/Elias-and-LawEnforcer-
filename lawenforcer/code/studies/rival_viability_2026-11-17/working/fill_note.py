"""One-off: fill the placeholders of ../NOTE.md and append the run history to FREEZE_WITNESS_RV.txt (17 Nov)."""
import pathlib
H = pathlib.Path(__file__).resolve().parent
note = H.parent / 'NOTE.md'
s = note.read_text(encoding='utf-8')
W = """| module | boost weights (multiplicities) | bound | largest null rank found (run 1) |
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

The bound is attained in every module where the search found structures."""
RUN = """**Run 1 (registered).** Controls: the Maxwell structure Π = kkᵀη is found on V (rank 1 at generic and at null k);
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
P_k = im Π(k), but it would be needed to state the theorem with limit planes."""
S8 = """If the referee confirms it, S8's Main Theorem gains a second form, in which the diffeomorphisms are a conclusion:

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
both."""
R = """**The diffeomorphism premise can be replaced by a consistency premise, and the nullness premise is then derived
(RV-UNIQUE, as registered).** Call a Feynman structure on (T, B) a Lorentz-covariant symbol Π(k), homogeneous of
degree two, with Π² = k²Π and BΠ symmetric. It is what a free, local, second-order gauge theory on T has when a
gauge-fixing term that fixes only the gauge brings its kinetic operator to k²B; then K = k²B − BΠ is the
gauge-invariant operator. Two lemmas do the work. (R1) im Π(k) is totally null at null k, so (N3a) is not a
premise. (R2) At null k, Π(k) raises the boost weight by 2, so its rank is at most Σ_a min(dim T_a, dim T_{a+2}):
4 on the Sym² type and 3, 2, 2, 1, 0 on the five rivals of Test WN. Since (N2) and positivity need rank 4, only the
Sym² type remains, and there the plane is k⊙V and B = c·G_{−1/2}, c > 0, signature (6,4). The script confirms it:
on Y+1 all 108 structures found are the de Donder one, with λ = −0.5; on every rival the largest null rank found
equals the bound. Post-hoc, the rivals also fail when gauge directions may disappear on shell (Proposition R3, by
hand, and numerically after one tolerance artefact was removed). Unrefereed until §7."""
for a, b in [("WEIGHT_TABLE_PLACEHOLDER", W), ("RUN_PLACEHOLDER", RUN), ("S8_PLACEHOLDER", S8), ("RESULT_PLACEHOLDER", R)]:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
note.write_text(s, encoding='utf-8', newline='\n')
wit = H / 'FREEZE_WITNESS_RV.txt'
t = wit.read_text(encoding='utf-8')
if 'RUN HISTORY' not in t:
    t += """
RUN HISTORY (17 Nov)
run 1 rv_check.py sha256 99ba7f716861f80ef08922bf3fe90198b7636bae94ceeaebea4a7afbc004dde2, output
  working/rv_check_output.txt: controls pass; RV-UNIQUE; 0 FAIL. The script ran once, unmodified after a smoke
  test of the controls section (60 and 120 starts, same code).
post-hoc 1 (outside the protocol) rv_posthoc.py, output kept as working/rv_posthoc_run1_output.txt: weight bounds as
  in the hand proof; the limit-plane test reported 10 (L2+V) and 7 (V+V+1+1) passes. Inspection of one showed a
  nearly degenerate form B (vector block ~1e-3 of the scalar block) passing an absolute nullness tolerance: artefact.
post-hoc 2 rv_posthoc.py sha256 4ed0552bb023da5f6b8cc5d557a62cdacb8f999102469a5aa540a1c2accb8f76 (B normalised to
  smallest |eigenvalue| 1, forms with condition number > 1e6 rejected), output working/rv_posthoc_output.txt:
  no rival passes with limit planes.
"""
    wit.write_text(t, encoding='utf-8', newline='\n')
print('filled; placeholders left:', s.count('PLACEHOLDER'))
