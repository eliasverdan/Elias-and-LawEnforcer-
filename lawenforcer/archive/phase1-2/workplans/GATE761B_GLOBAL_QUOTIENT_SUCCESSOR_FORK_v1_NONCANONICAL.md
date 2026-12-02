# Gate 761B global-quotient successor fork v1

Date: 2026-09-01  
Status: **noncanonical no-fit decision fork**  
Canonical files changed: none

## 1. Why a fork is unavoidable

The metric-bundle kinematics determine the local Pati--Salam algebra, the
spinor representation and the kernel of that representation.  They do not,
by themselves, determine the physical principal-bundle category, genuine
Wilson/'t Hooft lines or discrete theta sector.  This is already the canonical
content of `G1-KER`, `G2-LINES` and `E1-PHYS` in
`canon/FOUNDATION_CONTRACT_v94.md`.

The new mapping-torus audit therefore cannot finish the joint
gauge--triality eta character by doing another charge sum.  It needs one of
the following two geometric commitments.

## 2. Fork I: induced vertical-frame sector only

Use the conditional `E4-VFHOME` construction and identify the physical gauge
bundle with the chosen compact reduction of the pulled-back vertical
spin-frame bundle,

\[
 P=P_\Delta,
\]

or with its compatible product-cover lift induced by the already fixed
spacetime spin structure.  Sum only over this induced liftable topological
sector.

### Advantages

- reuses an existing geometric carrier;
- adds no continuous coefficient and no new particle;
- is the least carrier class in the programme's registered relative
  preorder; and
- removes the presently undefined generic non-liftable joint bundles from
  the path integral instead of assigning them a guessed eta phase.

### Cost

This is a restriction of the physical bundle sum, not a theorem forced by the
local representation.  It still leaves the compact reduction, choice of
cover versus quotient, genuine-line/theta theory, connection and operator as
physical data.  It must also be shown that the restricted category is closed
under the gluing/cobordisms used by the quantum theory and does not discard a
required gauge sector.

### Remaining eta problem

Even on this fork one must construct the actual `2 pi` Wilson closing gauge
map, transport the doubled graph domain, prove the uniform neutral gap, and
compute the six-dimensional eta/mod-two character of that graph operator.
The endpoint and liftable anomaly arithmetic already passes, but it is not
the graph eta computation.

## 3. Fork II: topology-general faithful quotient

Admit every physical bundle of the candidate action group

\[
 \widehat{\mathcal G}_J=
 {H\times\mathbb Z_{9,b}\over
  \langle(c_3^{-1},b^3)\rangle}.
\]

Then explicitly specify:

1. the genuine electric, magnetic and dyonic line lattice;
2. the discrete theta sector;
3. the allowed correlated colour-centre/triality obstruction classes;
4. their gluing through both edges and the junction; and
5. the regulator representation and allowed quotient counterterm lattice.

The eta character must then be evaluated on generators of the resulting
joint bordism group.  A nonzero invertible phase may be added only if this
calculation forces it; choosing one because it saves triality would violate
the no-fit rule.

### Advantages

- gives a topology-general gauge theory and a genuine unconditional anomaly
  question; and
- keeps all non-liftable sectors rather than excluding them by definition.

### Cost

It adds discrete global UV data which the parent metric bundle has not
derived.  This is a larger successor theory.

## 4. No-fit decision gate

Test Fork I first because it is the smaller geometric enlargement, but accept
it only if all three statements are proved independently of the desired
baryon result:

1. the induced bundle category is closed under the required mapping-torus and
   cutting/gluing operations;
2. it contains the instanton/topological sectors required by the two-domain
   gauge theory; and
3. the `2 pi` Wilson closing map is an automorphism of that same induced
   bundle and graph domain.

If any statement fails, move to Fork II.  Do not decide between the forks by
which one makes the triality phase vanish.

## 5. Current disposition

`audits/GATE761B_INDUCED_BUNDLE_CATEGORY_AND_WILSON_CLOSURE_AUDIT.md`
now decides the fork.  On the parallelizable spin background
`S^3 x S^1`, the induced vertical-frame bundle is trivial, while clutching by
a degree-one map `S^3 -> SU(2)_L` gives a legitimate mapping-torus bundle with
unit second Chern class.  It is therefore outside the induced class.  The
same example proves that the induced-only category is not closed under gauge
mapping tori and omits the unit weak-instanton sector used by the mixed
triality test.

Fork I consequently **fails as the complete nonperturbative bundle
category**.  It is retained only as the economical homogeneous/reference
sector in which the Wilson potential is evaluated.  Its explicit `2 pi`
closing path passes on that trivial/liftable sector, but has not been extended
to every nontrivial bundle and doubled graph domain.

The unconditional anomaly/Pfaffian problem therefore moves to Fork II.  This
does not add a continuous coefficient; it exposes the discrete line,
theta/refinement, obstruction-class, gluing and regulator data that a
topology-general gauge theory actually needs.  Those finite choices must be
selected by simultaneous extension through both edge groups, the Wilson
central relation, one regulator and zero local inflow--not by whichever
choice preserves triality.

### Later Fork-II result

`audits/GATE761B_FAITHFUL_JOINT_QUOTIENT_SPLITTING_AND_ETA_REDUCTION_AUDIT.md`
now proves that

\[
 \widehat{\mathcal G}_J\cong H\times\mathbb Z_3.
\]

Thus the finite bundle is independent of an arbitrary, possibly non-liftable,
`H` bundle; the anticipated correlated colour/triality obstruction class is
absent.  The inherited representations have compatible homomorphisms through
both edges, and the full four-dimensional endpoint gauge--triality anomaly
vanishes on every admitted bundle.  This decides the endpoint part of Fork II
without a spectator, counterterm or fitted phase.

Fork II is not yet a completed graph quantum theory.  Genuine-line/discrete-
theta weights and the regulator representative are still unselected, and the
`2 pi` closing map has not been proved to preserve the complete doubled
five-dimensional graph domain.  The remaining calculation is the resulting
five-dimensional parity/eta and six-dimensional relative/cornered Pfaffian
holonomy, not another junction bundle classification.
