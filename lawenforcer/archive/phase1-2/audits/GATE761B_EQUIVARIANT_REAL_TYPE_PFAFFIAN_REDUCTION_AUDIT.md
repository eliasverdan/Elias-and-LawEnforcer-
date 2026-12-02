# Gate 761B conditional equivariant real-type Pfaffian-reduction audit

**Date:** 2026-09-01  
**Status:** abstract pairing lemma certified; physical equivariant reduction,
relative sign and complex eta/CS character not evaluable  
**Rule:** no spectator, fitted sign, eta branch, Chern--Simons repair, domain
twist or chosen corner taming  
**Companions:**
`audits/GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_CERTIFICATE.py`
and
`audits/GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_INPUT_LEDGER.json`

## 1. Corrected hard verdict

There is a sound representation-theoretic simplification, but the frozen
records do not yet prove that it applies to the physical Wilson graph.

For a **Real operator family together with its domain, closing, face/corner
data and regulator** that all preserve the relevant symmetry:

- a crossing kernel carrying a commuting complex structure has even real
  dimension;
- a quaternionic crossing kernel has real dimension divisible by four; and
- the nontrivial real `Z3` isotypic summand has a canonical complex structure
  and therefore also has even real crossing parity.

These are conditional statements about a complete equivariant Fredholm
problem.  A representation table by itself is insufficient.  The frozen
faithful-quotient audit explicitly says that its lift is only
representation-level and leaves the cap maps, flavour bridges, Majorana
contact, regulator and common self-adjoint graph domain unchecked.

The earlier stronger claim that the complete neutral block is one
particle-triality-trivial real sector was false.  The frozen split-charge table
has

\[
 s(L)=1,\qquad s(N^c)=0.                                      \tag{1}
\]

Thus the neutral census already contains both nontrivial and trivial split-
`Z3` field slots.  Until an operator-level action and its isotypic projectors
along the Wilson family are supplied, no physical `Z3` excision is licensed.

The exact statement that survives is

\[
 \boxed{\langle w_1(\operatorname{Pf}),[S^1]\rangle
 =\operatorname{ind}_2(\mathscr B_{\rm relative}).}           \tag{2}
\]

The absolute closed-bulk contribution is already zero.  The physical
relative index in (2), however, remains uncomputed, so no Pfaffian-sign or
particle-triality closure is promoted here.

## 2. What the pairing lemma proves

Let `K` be a real crossing kernel.  If a linear map `J` preserves `K`, commutes
with the complete crossing problem and satisfies `J^2=-1`, then `K` is a
complex vector space.  Hence `dim_R K` is even.  If two such structures obey
the quaternion relations, `K` is quaternionic and `dim_R K` is a multiple of
four.  In an equivariant regular-crossing description, these multiplicities
give zero contribution modulo two; the invariant statement extends under an
equivariant perturbation.

For a real order-three action `T`, first restrict to the summand with no
invariant vectors.  Only on that nontrivial summand does

\[
 T^2+T+1=0,
 \qquad J_T={2T+1\over\sqrt3},
 \qquad J_T^2=-1                                             \tag{3}
\]

hold.  Therefore a **preserved nontrivial real `Z3` isotypic summand** has even
real crossings.  Equation (3) must not be applied to the trivial summand, and
it cannot be used before the physical operator and domain are shown to
commute with `T`.

The analogous complex-type statement for charged or non-self-conjugate colour
representations also requires the Real family to include the conjugate partner
and preserve the resulting complex structure.  Gauge equivariance makes this
the expected reduction, but the certificate deliberately records it as a
hypothesis of the physical application rather than inferring it from labels.

The finite-dimensional examples in the certificate are controls, not a model
of the physical kernel.  One real symplectic trace plane has odd Maslov parity;
two identical planes, representing one complex copy, have even parity; and
four planes, representing one quaternionic copy, also have even parity.

## 3. The conservative neutral coverage target

The frozen neutral basis is

\[
 \chi=(\nu_h,N_h^c;(L_l^0)^c,N_l),                            \tag{4}
\]

with three families in each slot.  Its census is:

| quantity | count |
|---|---:|
| family/species source slots | 12 |
| two-component Weyl components | 24 |
| formal finite boundary-Nambu ambient dimension | 48 |

The six channels `(N_h^c,N_l)` form only the local Majorana subblock.  The
allowed neutral `lambda_ell` bridge and Wilson/cap structure involve the
remaining neutral slots.  Without a factorization theorem, a physical finite
reduction must therefore cover the full twelve-source neutral coupling graph;
it may not be replaced by the six Majorana slots merely because those are the
entries of the stored `6 x 6` mass matrix.

This is a **conservative unresolved core**, not a newly derived physical
kernel.  The frozen neutral audit calls `48 x 48` the finite boundary-Nambu
size, but it also records the missing Real/charge-conjugation map, neutral
Wilson matrix and phases, all-left `lambda_ell` convention, and Pfaffian
orientation.  Accordingly, `48` is presently an ambient census and coverage
requirement.  It neither constructs a unique `48 x 48` operator nor proves
that the whole block has real representation type.

## 4. Exact index versus conditional three-term bookkeeping

Equation (2) is exact.  A frozen predecessor gives only the schematic gluing
form

\[
 \operatorname{ind}_2
 =\operatorname{ind}_{2,\rm bulk}
  +\mu_2(\mathcal L_\theta,\widehat C)
  +\kappa_{\partial,\corner,\mathcal R}
 \pmod2,                                                       \tag{5}
\]

where the terms depend on common collars, boundary operators and tamings.
The known absolute bulk term is zero.  Splitting the last two relative pieces
further into

\[
 \langle w_1(\operatorname{Pf}),[S^1]\rangle
 \stackrel{\rm conditional}{=}
 \mu_{\rm neutral}+\kappa_{\rm neutral}+r_{\rm neutral}
 \pmod2                                                       \tag{6}
\]

is only a bookkeeping proposal until one gluing theorem in one fixed
trivialization and regulator convention:

1. defines all three terms;
2. proves that they exhaust the complete relative index; and
3. proves that `kappa_neutral` and `r_neutral` do not count the same
   regulator-induced corner/taming contribution twice.

Without that theorem, the regulator effect may simply be part of the combined
`kappa_{boundary,corner,R}` in (5).  The certificate therefore refuses to
evaluate (6) from three freely chosen bits.

## 5. Required re-entry data

Every physical field in the companion ledger remains null.  Re-entry requires
at least:

1. the complete first-order Real/Nambu graph operator, Green trace form and
   common self-adjoint domain;
2. the topology-general Wilson reduction and closing automorphism;
3. a finite reduction that covers the complete conservative neutral census,
   together with its Green-form-to-Darboux map and closed Lagrangian frames;
4. maximal-isotropy/Fredholm evidence and a certified phase mesh;
5. product collars, induced face operators, spectral sections or tamings;
6. the actual regulator representations, multiplicities, mass signs,
   parallel transport and zero-thickness limit;
7. a gluing proof defining non-overlapping `mu`, `kappa` and `r` terms;
8. operator/domain/closing/face/regulator equivariance and, before any
   internal neutral `Z3` reduction, the Wilson-path isotypic projectors; and
9. mapping-torus generators and explicit regulator-derived complex phases.

A 64-character string is not accepted as evidence by itself.  The ledger now
requires a manifest whose relative paths exist in the workspace and whose
SHA-256 values the certificate recomputes.  A later declared Maslov index must
equal the index recomputed from the supplied frames.  Likewise, complex phases
must be supplied as numerical real/imaginary pairs and are checked directly;
the certificate does not trust an `all phases equal one` Boolean.

## 6. Localized anomaly and inflow scope

At the scope already computed in the frozen sources:

- the continuous local anomaly polynomial vanishes separately at every fixed
  face;
- the four-dimensional `H x Z3` endpoint character is trivial on the declared
  bundles; and
- consequently, a **continuous fixed-face anomaly-cancelling** Chern--Simons
  inflow is not required.

This does not select a five-dimensional parity-odd regulator representative.
Gauge-invariant regulators can differ by allowed quantized eta/CS terms, and
the full complex mapping-torus character remains open.  A nontrivial `Z3`
summand cannot contribute a mod-two crossing only after the missing full
equivariance hypothesis is proved; even then, the even-crossing lemma does not
exclude odd-primary complex eta phases.

Thus the localized continuous anomaly calculation passes at its stated scope,
while regulator eta/CS data, the relative orientation and the full
particle-triality Ward identity remain uncomputed.  This audit neither
generates nor proves the absence of any new baryon operator beyond the frozen
selection-rule result.

## 7. Machine result and no-fit status

The corrected certificate exits zero with

`PASS_CONDITIONAL_PAIRING_LEDGER__PHYSICAL_SIGN_NOT_EVALUABLE`.

It checks:

- every frozen source hash;
- the strict six-channel Majorana subblock inside the twelve-source census;
- the mixed split-`Z3` charges `s(L)=1` and `s(N^c)=0`;
- the frozen warning that operator-level equivariance is not established;
- the abstract real/complex/quaternionic Maslov controls;
- the zero absolute-bulk and localized continuous-anomaly terms at their
  stated scope; and
- that every physical re-entry field is still null.

No continuous coordinate, counterterm, eta branch, domain, taming, regulator
or sign has been fitted.  In particular, a zero in a local anomaly ledger is
not promoted into a physical Pfaffian sign.

## 8. Provenance

| file | SHA-256 |
|---|---|
| `audits/GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_REDUCTION_CERTIFICATE.py` | `8DB8EF254390327080CE3985F0B323A13B6206FDE84A27DF2C13433EFA80A556` |
| `audits/GATE761B_EQUIVARIANT_REAL_TYPE_PFAFFIAN_INPUT_LEDGER.json` | `0AA4B119AD52B0824AD9D880C1FF05E6B980C082D57E1B1590A3FFF3A29B004F` |

The audit's own hash is intentionally not embedded in itself.
