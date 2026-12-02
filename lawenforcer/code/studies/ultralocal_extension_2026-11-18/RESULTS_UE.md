# Test UE: uniqueness of the ultralocal extension as a selection principle (18 Nov 2026)

Status: computed once, unrefereed. Protocol `PROTOCOL_UE.txt` was frozen before any span was computed
(sha256 `7d841f9cb2c5a56f14af178c23a460747ba2498a0abb82b5a15f108980b7e5be`, first line of
`working/ue_test_output.txt`). Script `working/ue_test.py`, output `working/ue_test_output.txt` (1750 lines, 71 s).

## Verdict (frozen words)

**UE-PARTIAL.** (UE) holds for the space of metrics (all six Class A families, s = 100) and fails for every
family on every rival in Class A and for B1 and B3. It holds for one rival: **B2, the Maxwell field with six
physical scalars, P_k = R k** (s = 100). B2 fails (N2) (signature (9,1)) and its gauge plane has dimension one.

Pre-declared annotation: **among the cases that satisfy (N2)** (all of Class A, B1, B3) the outcome is the one the
word UE-SELECTS describes. It already holds at the weakest level: in every failing case a nonzero
Lorentz-invariant symmetric form vanishes on all C_k x C_k, and on the space of metrics none does.

All 30 frozen numerical predictions (s, s_sym, intersection) were met; see "Misses".

## What (UE) is, restated

A bilinear form on T* is an element Q of T (x) T, and Q vanishes on C_k x C_k iff Q lies in
P_k (x) T + T (x) P_k. So the forms that vanish on every C_k x C_k are the largest L-invariant subspace K of
T (x) T inside P (x) T + T (x) P, and s = 100 - dim K. Consequences used throughout:

- s depends on the pair (T, k -> P_k) only. It does not see B.
- s is unchanged when the family is moved by an L-automorphism of T.
- With a nondegenerate B, C_k = B(P_k^perp), so (UE) reads: no nonzero linear map A of T has
  A(P_k^perp) inside P_k for every null k; (UE-inv, symmetric) reads: no nonzero B-self-adjoint A in End_L(T) does.

## Table

s of 100; s_sym of 55; "inv" = (invariant bilinear forms on T*, those vanishing on all C_k x C_k); "cap" = dim of
the intersection of all P_k; "sum" = dim of the sum of all C_k. All numbers exact.

| case | module, plane | s | s_sym | inv | inv sym | cap | sum | kernel K |
|---|---|---|---|---|---|---|---|---|
| A1 | Sym^2 V_1, E_beta(k (.) V_1), beta = 1, -1, 2, -2, 1/3, -1/3 (lambda = -1/2, -5/16, -5/2) | 100 | 55 | (2,0) | (2,0) | 0 | 10 | none |
| A2 | Lambda^2 + V_1, T_{>0} + R(a k^l + b e1^e2), (a,b) = (1,1), (1,-1), (1,0), (0,1), (2,1) | 99 | 54 | (3,1) | (3,1) | 0 | 10 | one invariant symmetric form on (Lambda^2)*: metric for (1,+-1), Hodge for (1,0), (0,1), 4/3 metric + Hodge for (2,1) |
| A3a | Lambda^2 + 4.1, P_0 = R(k^l+e1^e2) + R(s3+s4) (paper) | 80 | 44 | (18,8) | (12,5) | 1 | 9 | 19 forms with a leg on the scalar s3+s4 (7 invariant, 12 = two copies of Lambda^2) + the metric pairing on (Lambda^2)* |
| A3b, A3b' | Lambda^2 + 4.1, P_0 a graph over Lambda^2_0 (generic) | 92 | 53 | (18,2) | (12,2) | 0 | 10 | 2 invariant symmetric (Lambda^2 pairing minus its transport to two scalars) + one copy of Lambda^2, antisymmetric |
| A3c, A3c' | Lambda^2 + 4.1, P_0 = R(w+u1) + R u2 | 81 | 45 | (18,7) | (12,4) | 1 | 9 | the 19 forms with a leg on u2 |
| A4a, A4a' | V_1+V_1+2.1, R^2 (x) k + n (x) span(e1,e2), n real (paper) | 91 | 53 | (8,3) | (6,2) | 0 | 10 | eta on (n,n), eta on (n,n') + transpose, eta on (n,n') - transpose, and the two-forms on (n,n) (weights -1,0,1) |
| A4b, A4b' | V_1+V_1+2.1, R^2 (x) k + {(z, +-i z)} | 92 | 53 | (8,2) | (6,2) | 0 | 10 | Re and Im of the complex metric on V_1 (x) C (invariant symmetric) + one copy of Lambda^2, antisymmetric |
| A4c | V_1+V_1+2.1, P = n (x) V_1 (k-independent) | 36 | 21 | (8,3) | (6,2) | 4 | 6 | all 64 forms with a leg on the copy n (x) V_1 |
| A5 | V_1 + 6.1, R k + null three-plane U of scalars | 49 | 28 | (37,27) | (22,15) | 3 | 7 | the 51 forms with a leg on U |
| A6a | M+M+2.1, P = T_{1/2} (paper) | 92 | 53 | (12,8) | (5,2) | 0 | 10 | all 8 invariant bilinear forms Re(c_ij eps(psi_i, chi_j)) of the spinor sector (2 symmetric, 6 antisymmetric) |
| A6b, A6b' | M+M+2.1, P = M_d (k-independent) | 36 | 21 | (12,6) | (5,2) | 4 | 6 | all 64 forms with a leg on M_d |
| B1 | Maxwell + two-form, (k ^ V_1) + R k (= A2 (1,0)) | 99 | 54 | (3,1) | (3,1) | 0 | 10 | the Hodge (parity-odd) pairing on two-form sources, nothing else |
| B2 | Maxwell + 6 scalars, R k (dim 1; (9,1)) | 100 | 55 | (37,0) | (22,0) | 0 | 10 | none |
| B3 | TDiff + Weyl on Sym^2 V_1 | 81 | 45 | (2,1) | (2,1) | 1 | 9 | the 19 forms with a leg on g (those containing a trace); invariant one: tr(g tau) tr(g tau') |

For every case the two exact methods agree, the floating-point rank equals s (gap: sigma_s/sigma_1 >= 0.07,
sigma_{s+1}/sigma_1 <= 4e-14), and sum = 10 - cap. Every Class A plane was verified p-invariant (exact) and
admissible: an invariant form was exhibited with P null (exact), signature (6,4) and positive quotient (floating
point). Bases of K, its H-weights, block support and parity grading are in the output file.

Parity (natural tensor parity, scalars even): B1 = A2 (1,0) and A2 (0,1) are parity covariant and K is odd. The
families A2 (1,+-1), (2,1) and A3a are not parity covariant for any signs on the summands, so K has no grading
there; their invariant kernel forms are even or mixed. No parity was assigned on M.

## Misses against the frozen predictions

None in s, s_sym, the intersection, s_inv or the structure of K (dimensions, symmetric / antisymmetric split,
invariant part), for Class A, B and the two numerical Class C predictions.

Against the principal investigator's prior:

- "Sym^2 passes": yes.
- "modules with a k-independent pure-gauge scalar direction fail": yes (A3a, A3c, A5, B3). It is not the only
  reason: A2, A3b, A4a, A4b, A6a have no k-independent pure-gauge direction (cap = 0) and still fail.
- "Maxwell plus two-form fails only through the parity-odd form": yes, exactly one form, s = 99.
- "M + M + 2.1 is uncertain and may pass": it fails. For P = T_{1/2}, s = 92; all eight invariant bilinear forms
  of the spinor sector vanish on the conserved sources. For P = M_d, s = 36.

## Findings that were not asked for

1. Class A is larger than "T_{>0} + P_0". Lemma wn:lem:weights(ii) allows P_{<0} nonzero, and two modules have
   admissible families of that kind, both k-independent: n (x) V_1 on V_1+V_1+2.1 (n a null line of S), and the
   diagonal copies M_d on M+M+2.1. They satisfy (N3a) and (N3b+) (verified). Theorem wn:thm:six is not affected;
   Proposition wn:prop:criterion says "one such family", which is correct. On the other four modules a nonzero
   P_{<0} generates a p-module of dimension 6, 8 or 9, or one that is null only for degenerate forms (spot checks,
   section 2 of the output).
2. B1 is not outside Class A as a pair (T, P_k). The plane (k ^ V_1) + R k is not null for the metric form of the
   healthy theory, but it is null for the Hodge form on Lambda^2 (signature (6,4), positive quotient). All the
   A2 planes are one orbit under the automorphisms exp(theta *) of Lambda^2.
3. The reason the rivals fail, in one sentence: in every Class A rival the form B itself has a modulus that the
   on-shell exchange cannot see. Either a direction is pure gauge for every k, or an L-invariant B-orthogonal
   summand carries no physical mode, and then its block of B^{-1} vanishes on every C_k (A2, A3a, A3b, A4a, A4b,
   A6a). On the space of metrics the trace part carries no physical mode either, but P_k is not split between
   Y and the trace, and nothing vanishes.

## Class C (exploratory)

Planes of dimension four, p-invariant, with a nondegenerate invariant B positive semidefinite on P^perp
(equivalently B^{-1} positive semidefinite on C, of rank 10 - 4 - dim(P cap P^perp)), nullness not assumed. Twenty
planes were listed (P = T_{>0} + P_0 and L-invariant planes, up to automorphisms). The existence of forms was
decided by a floating-point search over 4000 invariant forms per plane.

| plane | nullable | PSD form found (signatures) | non-null with (6,4) | s |
|---|---|---|---|---|
| Sym^2: E_beta(k (.) V_1), beta != 0 | yes | (6,4) rank 2 null; (6,4) rank 3; (7,3) rank 3 | yes | 100 |
| Sym^2: traceless part of k (.) V_1 ("beta = 0") | no | (7,3) rank 3 only | no | 100 |
| Sym^2: T_{>0} + R g (= B3) | no | (6,4), (7,3) rank 3 | yes | 81 |
| Lambda^2+V_1: line of Lambda^2_0 (= A2 = B1) | yes | (6,4) rank 2 null; (6,4) rank 3 | yes | 99 |
| Lambda^2+V_1: P = V_1 | no | none found | - | 36 |
| Lambda^2+4.1: P_0 = Lambda^2_0 | no | (7,3) rank 4 | no | 92 |
| Lambda^2+4.1: two scalars | yes | none found | - | 64 |
| Lambda^2+4.1: w + u; w+u1, u2; graph (= A3a, A3c, A3b) | yes | (6,4), (7,3) | yes | 80, 81, 92 |
| Lambda^2+4.1: R w1 + R(w2+u) | no | (6,4), (7,3) | yes | 92 |
| V+V+2.1: real line; complex line (= A4a, A4b) | yes | (6,4), (8,2) | yes | 91, 92 |
| V+V+2.1: two scalars | no | (6,4), (7,3), (8,2) | yes | 64 |
| V+V+2.1: n (x) V_1 (= A4c) | yes | (6,4) null only | no | 36 |
| V+6.1: R k + e1, e2 + s1 | no | (6,4) ... (9,1) | yes | 74 |
| V+6.1: R k + three scalars (= A5) | yes | (6,4) ... (9,1) | yes | 49 |
| V+6.1: P = V_1 | no | (7,3), (9,1) | no | 36 |
| M+M+2.1: T_{1/2}; M_d (= A6a, A6b) | yes | (6,4) null only | no | 92, 36 |

Result. Among the listed planes, s = 100 only on Sym^2 V_1, for P_k = E_beta(k (.) V_1) with beta real, beta = 0
included. So (UE) with positivity of the exchange and dim P_k = 4 still selects the module and the planes.

**It does not make nullness a conclusion.** Counterexample: T = Sym^2 V_1, P_k = k (.) V_1, B = G_lambda with
lambda < -1/2 (in the search: Ga - 2 Gb, lambda = -2). Signature (6,4), (UE) holds (s = 100), B^{-1} is positive
semidefinite on every C_k, of rank 3, and P_k is not null. This is the scalar exchange of S8 section 2.3 ("positivity
without the rank is not enough"). (UE) cannot exclude it, because (UE) does not see B. Under reading 1 of the
protocol (planes null for no nondegenerate form) the only s = 100 plane is the traceless one, with signature (7,3)
only; under reading 2 the planes E_beta(k (.) V_1) with a form for which they are not null are counted, and they
exist with signature (6,4).

## What a theorem would say

Supported by the computation, with the hand classification of the families:

> **Candidate.** Let (T, B) satisfy (N0) and (N2), and let k -> P_k be an equivariant family with (N3a) and
> (N3b+). Suppose the conserved on-shell sources determine the ultralocal form: no nonzero bilinear form on T*
> vanishes on C_k x C_k for every null k (UE). Then there is a Lorentz-equivariant isomorphism E from Sym^2 V_1
> onto T with P_k = E(k (.) V_1) and B o E = c G_{-1/2}, c > 0.
> The same holds with (UE) weakened to: no nonzero Lorentz-invariant symmetric form on T* vanishes on every
> C_k x C_k. Equivalently: no nonzero B-self-adjoint A in End_L(T) maps P_k^perp into P_k; or: B^{-1} is the only
> invariant symmetric form on T* with its on-shell restrictions.

What it would replace, and what not:

- In Theorem A (wn:thm:diffeo) it replaces (iii) and (iv), the diffeomorphism origin of the gauge planes, the
  natural section and the flat point. It keeps (i), (ii) and (v).
- In Theorem B (wn:thm:feynman) it replaces the Feynman structure and its irreducibility **only if (N3a) is put
  back as a premise**. Theorem B obtains (N3a) from irreducibility (Lemma wn:lem:L); (UE) does not give (N3a)
  (Class C counterexample above). So (UE) does not answer the journal referee's question as posed, "without
  invoking irreducibility", unless nullness is assumed separately. Without (N3a), and with dim P_k = 4 and a
  positive-semidefinite exchange assumed, the conclusion is only T = Sym^2 V_1 and P_k = E_beta(k (.) V_1), beta
  real, with B any a G_lambda that is positive semidefinite on P_k^perp.
- It does not replace (N2). Without (N2) the Maxwell field with six scalars passes (UE).
- It does not replace (N3b+), which fixes the sign c > 0.
- It must not be combined with a restriction to parity-even forms. The Maxwell field with a two-form, in its
  parity-covariant plane (k ^ V_1) + R k, fails only through the parity-odd Hodge pairing; with parity-even forms
  only it would pass. A restriction to symmetric forms, or to invariant symmetric forms, is harmless: every
  failing case of Class A and B fails already there.
- No statement about irreducible Feynman structures on the rivals is involved, and none is claimed.

What the proof would need beyond this note: the classification of all admissible families on the six modules
(section 5 of the protocol; a short weight argument per module, here checked case by case but not enumerated by
machine), and for each rival one explicit invariant form in the kernel (listed above; each is a one-line check).
For Sym^2 the statement is fib:thm:exchange(b) transported by E_beta.

How strong the premise is. (UE) is a condition on the pair (T, P_k). Like the source form of Remark
wn:rem:source it is close to the conclusion: it says that B^{-1} can be read off the residues, which is false as
soon as B has an on-shell-invisible modulus. It is a characterisation under premises and says nothing about nature.

## What is proved, computed, floating point, not covered

- Proved (in S8): s = 100 for Sym^2 with k (.) V_1; hence for E_beta(k (.) V_1) by the automorphism E_beta.
- Computed exactly (rational arithmetic, two independent methods: accumulation over random null k with exact
  group elements exp(cN1+dN2)exp(aNbar1+bNbar2), stopped after 20 covectors that add nothing; and the closure of
  C (x) C under the six generators): every s, s_sym, kernel, invariant count, intersection, sum.
- Hand arguments, not machine-checked: the equivalence K = largest invariant subspace of P (x) T + T (x) P; the
  completeness of the Class A list and its reduction to orbits under automorphisms (second representatives A3b',
  A3c', A4a', A4b', A6b' agree); the reduction of Class C to T_{>0} + P_0 and L-invariant planes. The hand
  predictions made from these arguments were all met, which supports them but does not prove completeness.
- Floating point: the singular-value cross-check; signatures and positivity in the form searches. A plane for
  which the search found no positive-semidefinite form (Lambda^2+V_1 with P = V_1; Lambda^2+4.1 with two scalars)
  is not proved to have none.
- Not covered: gauge planes of dimension other than four in Class C (with signature (6,4) and a positive-
  semidefinite exchange, dim P_k >= 4 is forced, but dim P_k >= 5 was not examined); p-invariant four-planes
  that are neither T_{>0} + P_0 nor L-invariant (excluded by the hand argument only); the four modules without a
  nondegenerate form and W; other dimensions n; Grassmann-odd coordinates; parity on M.
- Ambiguities (protocol section 2). a: one null cone was used; with P_{-k} = P_k the span is the same. b:
  Class A was widened to the k-independent admissible planes. c: both readings of "not null" are reported above.
  d: parity labels refer to the natural tensor parity with even scalars. e: B3 is counted as a rival family.
- Run history: one run of `ue_test.py --selftest` (the two self-tests with known answers and the form finder on
  Sym^2; no test case), one cosmetic edit (an int() cast in a print), then the single full run reported here.
