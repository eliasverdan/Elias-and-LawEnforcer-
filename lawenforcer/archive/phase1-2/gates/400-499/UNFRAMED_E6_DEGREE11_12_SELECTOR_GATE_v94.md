# Unframed E6 degree-11/12 selector-capability gate (v94)

**Registration fixed on 2026-08-05 before the first Script-474 certificate
evaluation.** The work was initially proposed as Script 471; live claims for
471 and 472 appeared before implementation, and a completed 473 appeared
before evaluation, so the ledger records this gate as Script 474.

**Planned certificate:**
`scripts/474_unframed_e6_degree11_12_selector.py`

## 1. Decisive question and scope

Script 468 proved that the full unframed FI triplet

\[
 Z\in V_{E_6}\otimes\mathbb R^3_{\rm HK}
\]

has invariant dimensions two and 39 in degrees eleven and twelve. This gate
must make those spaces explicit and answer the next sharply scoped question:

> Can the complete intrinsic degree-11/12 invariant sector furnish a
> coercive, phase-sensitive strict local minimum at a generic smooth
> root-complement orbit, modulo \(W(E_6)\times SO(3)_{\rm HK}\)?

A strict local quotient minimum is a selector-*capability* theorem, not a
global-vacuum theorem. A global selection claim requires a separate sharp
angular bound or exhaustive certified global optimization. None of the
conditional coefficients constructed here is a physical completed-wall
coefficient unless independently matched.

In the unframed triplet the discriminant is the union of codimension-three
sets \(\alpha^T Z=0\in\mathbb R^3\). The phrase `generic smooth orbit` below
means rank \(Z=3\), all 72 root triplets nonzero, and trivial stabilizer in the
mixed Weyl--rotation action. `Weyl chamber interior` is reserved for a framed
Kahler slice.

No measured mass, mixing angle, ordering, cosmological target or other
empirical datum may enter.

## 2. Parent data and source boundary

The certificate consumes and hash-verifies:

1. Script 467's exact Cartan matrix and 51,840 lexicographically stored Weyl
   matrices;
2. Script 468's exact roots, outer involution and Molien--Haar dimensions
   \((d_{11},d_{12})=(2,39)\); and
3. Script 468's coefficient-provenance record.

The inherited source boundary remains unchanged: there is no matched
degree-11 coefficient pair, no matched degree-12 stabilizer vector, no
admitted Gate-465 physical family, and no proof that the E6 diagram
involution is or is not part of the physical FI quotient. The gate may prove
what the algebra permits, but it may not promote its basis-dependent witness
coefficients to action data.

## 3. SO(3) generators and complete Reynolds construction

Write the six rows of \(Z\) as \(Z_i\in\mathbb R^3\), and define

\[
 q_{ij}=Z_i\cdot Z_j,\qquad
 t_{ijk}=\det(Z_i,Z_j,Z_k),
\]

with pairs \(0\le i\le j<6\) and triples \(0\le i<j<k<6\) in lexicographic
order. For a seed \(f\), use the unnormalised Weyl Reynolds sum

\[
 {\cal R}[f](Z)=\sum_{g\in W(E_6)}f(gZ).
\]

The first fundamental theorem for \(SO(3)\), together with the
epsilon--epsilon identity expressing a product of two triples as a Gram
determinant, reduces the complete spanning families to

\[
 d=11:\quad {\cal R}[tq^4],
 \qquad
 d=12:\quad {\cal R}[q^6].
\]

This reduction must explicitly account for the unreduced degree solutions
\((\#q,\#t)=(4,1),(1,3)\) at degree eleven and
\((6,0),(3,2),(0,4)\) at degree twelve. Degree eleven is
\(SO(3)\)-invariant but \(O(3)\)-odd.

The registered degree-11 seeds, using lexicographic pair/triple IDs, are

```text
(3;  0, 7,14,16)   = t_015 q_00 q_12 q_25 q_34
(11; 4, 5,11,16)   = t_124 q_04 q_05 q_22 q_34
```

The certificate stores the registered 39 degree-12 six-pair seeds in its
artifact and source. They are frozen before evaluation by the SHA-256 digest
of the little-endian `int64` seed array

```text
degree 11: 20ce01f3a3bf77b166070cbd7c783f1fa64a201e49e256b9730b2dfe5c901a85
degree 12: 4a9396332661317215a84ed71961d59170e0423e917e97d9a40e07b7c49c5f08
```

The script must print and serialize these digests and refuse a mismatch. No
claim is made that all 39 basis vectors are primitive ring generators: they
form the entire homogeneous degree-12 space.

## 4. Exact independence and completeness targets

Fixtures are generated without optimization from SHA-256 blocks. For fixture
\(s\), concatenate little-endian 32-bit words from
`sha256("sc471-fixture-{s}:{counter}")`, map each word to
`word mod 7 - 3`, and reshape the first 18 values to \(6\times3\).
The `sc471` fixture label is deliberately retained from the gate's initial
number before the two live renumberings; changing that label would change the
preregistered determinant fingerprints.

Evaluate the two degree-11 seeds on fixtures 0--1 and the 39 degree-12 seeds
on fixtures 0--38 modulo both primes

\[
 p_1=1,000,000,007,\qquad p_2=1,000,000,009.
\]

Neither prime divides 51,840. The registered determinant fingerprints for
the unnormalised Reynolds sums are

| space | modulo \(p_1\) | modulo \(p_2\) |
|---|---:|---:|
| degree 11 | 625987159 | 723097163 |
| degree 12 | 232473921 | 776181668 |

A nonzero modular determinant proves independence over \(\mathbb Q\); the
parent Molien upper dimensions then prove completeness. The script must also
verify invariance under the six simple reflections and orientation-preserving
signed-permutation generators of \(SO(3)\), plus odd/even parity under
\(Z\mapsto-Z\).

## 5. Rank strata and framed restriction

Every degree-11 basis element contains one surviving scalar triple. The
determinant identity proves, and finite regressions must verify, that:

1. both vanish identically on every rank-at-most-two FI tensor;
2. their value and first jet vanish identically on the rank-one stratum; and
3. a nonzero intrinsic odd selector is necessarily triaxial and
   orientation-sensitive.

The degree-12 basis must be restricted to deterministic rank-one tensors
\(Z=x\otimes e\). Its exact evaluation rank target is six, matching the six
framed degree-12 classes

\[
 I_2^6, I_2^3I_6, I_6^2, I_2^2I_8, I_2I_5^2, I_{12}.
\]

Thus the intrinsic odd route cannot repair Script 468's collinear framed
branch. The rank-one conclusion is exact but is not a no-go for triaxial
generic configurations.

## 6. Outer-involution audit

Let \(\tau=(0\ 4)(1\ 3)\) be Script 468's E6 diagram involution. Test the
registered exact identity

\[
 -\tau=g_{25865}\in W(E_6).
\]

It follows for every homogeneous Weyl invariant that

\[
 F(\tau Z)=(-1)^{\deg F}F(Z).
\]

The registered split is therefore degree 11: \((+, -)=(0,2)\), and degree
12: \((39,0)\). If the physical quotient is
\(W(E_6)\rtimes\langle\tau\rangle\), the entire odd selector is forbidden.
That conditional statement must remain separate from the unresolved claim
about which quotient is physical.

## 7. Registered generic local-selector test

Candidate integer tensors are generated from
`sha256("sc474-selector-target-{s}:{counter}")`, mapped by
`word mod 7 - 3`, for \(s=0,\ldots,31\). The script takes candidates in this
fixed order and retains only those satisfying the exact genericity tests in
Section 1. This is a capability search, not a fit.

At each retained target \(Z_*\), put

\[
 q(Z)=\operatorname{tr}(Z^TAZ).
\]

Remove the radial direction and the three \(SO(3)\) orbit directions. The
registered quotient-sphere tangent dimension is

\[
 18-1-3=14.
\]

For the complete conditional ansatz

\[
 F= u_1J_1+u_2J_2+\sum_{r=1}^{39}v_rK_r,
\]

the candidate odd directions are tested in the fixed order
\((u_1,u_2)=(1,0),(0,1),(1,1),(1,-1)\). The degree-12 coefficients must solve
the 14 projected stationarity equations. Normalize each basis two-jet by

\[
 s_i=\max(1,|F_i|,\|D_TF_i\|_2,\|D_T^2F_i\|_F).
\]

Use an SVD rank cutoff of \(10^{-11}\) relative to the largest singular
value to obtain the minimum-norm degree-12 particular solution and its
stationary nullspace. For each target and odd direction, test
\(\mu=10^{-2},10^{-3},10^{-4},10^{-5}\), with 32 starts generated from
SHA-256 blocks labelled
`sc474-local-{target}-{odd}-{mu_index}-{start}` and mapped uniformly to
\([-1,1]\) before unit normalization. Maximize

\[
 \lambda_{\min}(H(y))-\frac\mu2\|y\|_2^2
\]

by the minimum-eigenvector subgradient for at most 300 iterations. The
initial step is 0.25; use Armijo constant \(10^{-4}\), at most 12 step
halvings, and stop at subgradient norm below \(10^{-10}\) or when no Armijo
step exists. Ties are resolved by target, odd direction, \(\mu\), start and
iteration order. The reported witness must then be re-solved against the
unscaled jet matrix and independently re-evaluated. Failure of this fixed
search is evidence only and fires Exit 5, never Exit 3.

**2026-08-05 orchestration amendment, before the first artifact-writing
canonical run.** Read-only profiling of the already frozen cases exposed one
numerical-conditioning guard at target 16: the exact quotient complement was
unchanged, but the first floating whitening left a \(3.28\times10^{-9}\) Gram
residual. One symmetric tangent-only re-whitening pass reduces the worst
residual over all 32 frames to \(4.68\times10^{-15}\); the original
\(2\times10^{-10}\) guard is not relaxed. Profiling also established that the
independent target cases dominate wall time. The canonical evaluator may
therefore execute the half-open target-index partitions
\([0,8),[8,16),[16,24),[24,32)\) in four spawned processes. Every partition
must finish. Reduction is scheduling-independent: choose the lowest target
index carrying a passing witness (whose internal odd-direction, \(\mu\), start
and iteration order is unchanged), or report a sampled negative only when all
retained targets in all four partitions completed. Coverage, per-partition
completion, witness indices and ascent counts are serialized and independently
checked by the main certificate. Targets, starts, thresholds, normalization,
acceptance predicates, exits and tie order are unchanged. Source hashes are
captured before the parallel search and must be identical afterward. This
amendment changes orchestration only and is disclosed after profiling rather
than represented as part of the original preregistration.

At a passing point require:

- rank three and nonzero norm for every root triplet;
- trivial mixed stabilizer;
- nonzero odd value and nonzero odd coefficient pair;
- projected stationarity residual at most \(10^{-9}\) after scale
  normalization;
- all 14 constrained angular Hessian eigenvalues positive, with the smallest
  at least \(10^{-7}\) relative to the Hessian spectral norm; and
- an independent two-refinement derivative or modular/rational jet check.

The registered derivative check uses the first quotient-tangent direction,
central steps \(2^{-6}\) and \(2^{-7}\), and independently reevaluated
Reynolds values. The fine relative first/second-derivative error must be at
most \(2\times10^{-3}\) and no larger than the maximum of 1.25 times the
coarse error and \(2\times10^{-6}\). After assembling the coercive potential,
require the full-gradient residual (normalized by the separate cancelling
term norms) at most \(10^{-9}\), the full-normal recomputation residual at
most \(10^{-8}\), the orbit-gradient residual at most \(10^{-9}\), and the
orbit-Hessian residual at most \(10^{-8}\). Classify the three symmetry-zero
modes with tolerance

\[
 \max(10^{-12},10^{-6}\lambda_{\min}^{(15)}),
\]

where \(\lambda_{\min}^{(15)}>0\) is the smallest certified normal-mode
eigenvalue, and require the other fifteen full-Hessian eigenvalues to match
the normal spectrum to relative \(10^{-6}\).

To make the full potential coercive, use

\[
 V=a q+F+cq^6.
\]

An explicit coefficientwise Cauchy bound on every Reynolds seed must choose
\(c\) so that the degree-12 leading form is positive on every nonzero ray.
Choose \(a\) from exact radial stationarity at \(Z_*\). The final physical
normal space is 15 dimensional; its full Hessian, including radial--angular
mixing, must be positive definite. The remaining three zero modes must agree
with the \(SO(3)\) orbit tangents. Checking angular and radial curvatures
separately is insufficient.

A numerical multistart can establish neither global optimality nor an
exhaustive cone obstruction. If no certified witness is found, the gate must
say `inconclusive`, not `no-go`.

## 8. Serialized package

Script 474 writes only under

`invariant_potential_data/sc474_unframed_e6_selector/`.

The seven common-ID artifacts are:

1. `manifest.json`;
2. `degree11_reynolds_basis.npz`;
3. `degree12_reynolds_basis.npz`;
4. `basis_rank_certificate.npz`;
5. `conditional_selector_witness.npz`;
6. `coefficient_provenance.json`; and
7. `hashes.json`.

Every artifact is deterministic, timestamp-free and hashed. The manifest
must keep

```text
physical_selector_derived=false
degree11_unframed_coefficients_derived=false
degree12_stabilizing_coefficients_derived=false
new_model_datum_admitted=false
family_data_written=false
empirical_targets_used=[]
```

and keep `outer_automorphism_is_physical_quotient=null`. Conditional basis,
rank-stratum and local-capability flags are separate fields.

## 9. Certificate tiers

- **S -- source and parent provenance**
- **R -- Reynolds generators and exact spanning reduction**
- **B -- double-prime basis independence and completeness**
- **K -- rank-stratum and framed-restriction results**
- **O -- outer-involution action**
- **L -- generic quotient local-selector capability**
- **C -- coercivity and full 15-mode normal Hessian**
- **A -- artifacts, hashes, admission and byte stability**
- **V -- scoped verdict**

## 10. Predeclared exits

1. **Exit 1 -- matched physical generic selector.** The committed wall action
   supplies the coefficient vector and the Gate-465 family, and a generic
   isolated quotient minimum is globally certified.
2. **Exit 2 -- conditional strict local generic selector capability.** The
   complete algebra supplies a coercive phase-sensitive potential with a
   strict local generic quotient minimum, but coefficients and physical
   family are unmatched; global vacuum selection is unresolved.
3. **Exit 3 -- exact complete-cone obstruction.** An exhaustive theorem rules
   out generic strict minima for every coefficient vector in the complete
   registered cone. Sampled or numerical failure cannot fire this exit.
4. **Exit 4 -- parent or invariant-algebra inconsistency.** Parent hashes,
   dimensions, the spanning reduction or registered exact fingerprints fail.
5. **Exit 5 -- exact basis/structural result, generic capability unresolved.**
   The complete bases and rank/outer results close, but no exact or
   error-controlled generic witness or exhaustive obstruction is obtained.

The likely physical provenance grade is `P0`: even Exit 2 would disprove only
a symmetry-level local no-go. It would not fill Gate 465, derive a neutrino
five-vector, or upgrade a prediction.

## 11. Certified result

The first complete artifact-writing canonical run on 2026-08-05 passed all
124 checks and fired **Exit 5: exact basis and structural result; generic
capability unresolved**. The subsequent runs prescribed here are
source-frozen reproducibility runs; they may not change the registered cases,
criteria, scope or verdict.

The exact results are:

- the full unframed degree-11 and degree-12 invariant spaces have dimensions
  (2) and (39), with the registered Reynolds bases complete over
  (mathbb Q);
- every degree-11 invariant vanishes identically on triplets of rank at most
  two, and its first jet vanishes on rank one, so the intrinsic odd sector
  cannot activate the current collinear completed-wall branch;
- the rank-one restriction of the degree-12 space has dimension exactly six;
  and
- the outer-involution splits are (d_{11}=(0,2)) and (d_{12}=(39,0)).
  Thus a physical quotient containing the diagram involution would remove the
  entire odd sector, but whether that is the physical quotient remains open.

All 32 frozen candidate tensors passed the exact genericity and trivial mixed-
stabilizer tests. All four partitions completed, and all (32\times4\times
4\times32=16{,}384) registered ascent attempts were audited. No
error-controlled strict local generic quotient selector was found. The best
sampled stationary candidates retained a negative angular mode. This is a
finite-search negative only: it proves neither a complete-cone obstruction nor
the impossibility of generic selection at higher degree or for a matched
effective functional.

No Gate-465 family file, wall coefficient, physical outer quotient, global
vacuum or prediction is supplied or promoted. The physical family remains
0/8, and `family_data/` is byte-for-byte unchanged.
