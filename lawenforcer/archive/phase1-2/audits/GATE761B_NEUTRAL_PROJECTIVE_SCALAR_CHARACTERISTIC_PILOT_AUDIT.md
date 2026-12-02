# Gate 761B neutral projective scalar-characteristic pilot audit

Status: **NONCANONICAL, PARTIAL**  
Scope: the preregistered closest parent in each of residual strips 6--9;
one centered `q` bisection; no full atlas, coefficient change, threshold
change, fit, or physical-zero claim.

## Decision

The invariant scalar descent succeeds.  The reviewed bounded 48 by 48
Forman characteristic has

\[
 F_q(\theta)=\det \widehat K(q,\theta)
             =P_q(c),\qquad c=\cos\theta=1-2u,
\]

where the certificate may use the exact structural degree cap
`deg(P_q) <= 6`.  This conclusion does **not** require either selected Schur
residual to be an ordinary matrix-valued function of `u`.

The depth-one outward pilot does not certify any of the four complete parent
cells.  Its result is therefore
`PARTIAL_INVARIANT_SCALAR_CHARACTERISTIC_PILOT`, not a compact neutral
no-zero theorem.  No failed enclosure is interpreted as a determinant zero.

## Exact scalar descent and degree ledger

Put `z=exp(i theta/2)`.  The long Wilson rotation has the exact Laurent form

\[
 U(\theta)=zP_+ + z^{-1}P_-,
\]

where each `P_+` and `P_-` has rank three per flavour copy.  The bounded
characteristic is affine in this Wilson rotation:

\[
 \widehat K(q,\theta)=K_0(q)+zK_+(q)+z^{-1}K_-(q).
\]

The rank bound needed by the determinant is visible directly in the frozen
48-component ordering.  All upper angular occurrences
`[Nhat^T; Dhat^T]` share the same six long-sector columns.  All lower angular
occurrences `[Nhat, Dhat]` share the same six long-sector rows.  Hence

\[
 \operatorname{rank}K_\pm\le 6+6=12.
\]

Multilinearity of the determinant therefore permits Laurent powers only from
`z^-12` through `z^12`.  The reviewed exact Wilson transitions have
determinant multiplier `+1`:

- reflection gives `F_q(-theta)=F_q(theta)`, or `z <-> z^-1`;
- a `2 pi` shift gives `F_q(theta+2 pi)=F_q(theta)`, or `z -> -z`.

The second identity removes odd Laurent powers and the first pairs the
remaining positive and negative powers.  Thus

\[
 F_q(\theta)=a_0(q)+\sum_{k=1}^{6}a_k(q)
       \bigl(z^{2k}+z^{-2k}\bigr),
\]

which is a polynomial of degree at most six in `c=(z^2+z^-2)/2` by the
Chebyshev identities.  The certificate freezes six as the exact structural
degree cap; it does not infer a lower degree from sampled values and does not
need to assume that the top coefficient is nonzero at every `q`.  A point
diagnostic at `q=6` finds ranks 12 and 12 for `K_+` and `K_-` at tolerance
`1e-11`, consistent with saturation, but that diagnostic is not used as the
proof.

The already reviewed determinant identity

\[
 \det\widehat K=\det(E)^{-4}\det X
\]

has a strictly positive multiplier.  Removing or retaining it cannot create,
remove, or change the sign/phase transition of a zero.

## Exact interpolation and chart use

For each strip the certificate chooses seven rational values of
`t=tan(theta/4)` from the source-cell angle alone.  At every node,

\[
 x=\frac{1-t^2}{1+t^2},\quad
 y=\frac{2t}{1+t^2},\quad
 c=x^2-y^2
\]

are rational and satisfy `x^2+y^2=1` exactly.  No node has `t=0`.  In
particular, the strip-9 target is allowed to include `u=0`, but no 46+2 or
44+4 pivot is required to pass through its known `u=0` pole.

Seven values determine every degree-six polynomial exactly.  The code builds
the Vandermonde inverse with Python `Fraction` arithmetic and evaluates the
same identity in local Lagrange form to avoid monomial-basis cancellation.
This is exact interpolation under the proved degree cap, not a coefficient
fit.

At an interpolation node the 46+2, 44+4, and full 48 charts are attempted as
alternative factorizations of the single invariant scalar.  A regular large
pivot determinant is enclosed along the shared one-dimensional `q` path by
the Jacobi/log-determinant identity; the residual 2 by 2 or 4 by 4 determinant
is enclosed by outward complex-disc elimination.  Valid chart balls must
overlap.  The chart itself is never treated as a global coordinate in `u`.

## Frozen pilot outcome

The four parents were copied verbatim from the reviewed projective result:

| strip | parent `q` interval | parent `theta` interval | boxes evaluated | certified leaves | unresolved leaves | parent certified |
|---:|---:|---:|---:|---:|---:|:---:|
| 6 | `[5.256420898437501, 5.2603125]` | `[0.37122335066832524, 0.37275733145621087]` | 3 | 0 | 2 | no |
| 7 | `[6.240996093750001, 6.2448876953125]` | `[0.10737865515199489, 0.10891263593988054]` | 3 | 0 | 2 | no |
| 8 | `[6.902568359375, 6.90451416015625]` | `[0.004601942363656924, 0.0061359231515425655]` | 3 | 0 | 2 | no |
| 9 | `[7.0232080078125, 7.027099609375]` | `[0, 0.0015339807878856414]` | 3 | 0 | 2 | no |

The obstruction appears before scalar interpolation can be completed.  On
the first nonzero-`u` node of each depth-one leaf, the frozen verified pivot
test remains above `0.90`:

- strip 6: best 44+4 pivot bounds `1.1743` and `1.5788`;
- strip 7: best 44+4 pivot bounds `8.7056` and `8.7368`;
- strip 8: best 44+4 pivot bounds `14.4834` and `14.5095`;
- strip 9: best 44+4 pivot bounds `36.2807` and `36.4120`.

The full-48 log-path alternatives also remain nonregular on these boxes.  No
valid determinant ball exists at every required interpolation node, so no
leaf and therefore no parent is certified.  Pairwise-overlap hygiene passes
vacuously/for every available valid comparison; it does not change the
failed parent decision.

## What this proves, and what it does not

It proves:

1. the scalar determinant descends exactly from `theta` to `c=1-2u`;
2. degree six is a structurally justified exact cap, not a fitted ansatz;
3. the prior ordinary-Schur-matrix obstruction does not obstruct the scalar;
4. rational nonzero-`u` interpolation can include a target endpoint at
   `u=0` without asking a pivot chart to cross its pole.

It does not prove:

- that any of the four tested parents is zero-free;
- that a failed interval box contains a physical zero;
- the full neutral compact theorem;
- Minkowski residues, the eta/Pfaffian phase, or Gate 761B re-entry.

## Smallest worthwhile successor computation

Do not launch a deeper one-dimensional tree yet.  The remaining loss is the
independent-entry `q` enclosure of the small 2 by 2 or 4 by 4 Schur factor,
not angular multivaluedness.  The smallest next computation is:

1. retain the same fixed midpoint pivot sets and the same seven rational
   nonzero-`u` nodes;
2. propagate an analytic first/second `q` jet through the verified solve
   (`(H^{-1})'=-H^{-1}H'H^{-1}`) to the small Schur matrix;
3. form the scalar `det(S(q))` jet explicitly and bound only its Taylor
   remainder on the two frozen depth-one leaves;
4. multiply that correlated small-Schur scalar by the already implemented
   pivot log-determinant enclosure and rerun these eight leaves only.

That directly targets the lost shared-`q` correlation.  Blind depth-six or
depth-seven subdivision would be a much larger computation and is not
licensed by this pilot.

## Hardening addendum (2026-09-02)

After the correlated-`q` jet pilot had been frozen against this certificate,
the certificate was hardened without changing any node, pivot, threshold,
source cell or verdict:

1. the reviewed projective base artifacts are hash-pinned
   (`projective_base_hash_pinned`);
2. the six-column/six-row support ledger, the affine Wilson dependence, the
   integer transition multipliers and the point ranks behind the degree-six
   cap are executable assertions (`executable_structural_assertions`) that
   fail loudly on source drift; and
3. the pairwise-overlap hygiene records `overlap_comparison_count` and
   `overlap_statement_vacuous`, so a vacuous overlap statement is never
   displayed as a positive check.

The eight frozen depth-one leaves and every pilot number are unchanged; the
payload differs only by the added hygiene fields and the runtime block.  The
result was regenerated under the same interpreter as the rest of the Gate
761B chain (Python 3.12.13, numpy 2.3.5, vendored mpmath 1.3.0); a run under
Python 3.11.9/numpy 2.3.3 gave an identical payload apart from the runtime
block.  The jet pilot's frozen-scalar pins were refreshed to the hashes below
and it was rerun; its verdict is unchanged.

## Artifact hashes (SHA-256)

- scalar certificate: `2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A`
- scalar result: `A3ECBF02CAB328A902646FB731EE92538F24BC9365657B0A2ED5CEDBF7AC8164`
- reviewed projective certificate: `D6ABBC8E93935502C299A7CB06CB74E5E8D4DF5A7098E6A6E2CA9168B7F0AF38`
- reviewed projective result: `BC84192576AB8DA4341C24766424884F6F4A2BE2CF417B9B79F8512C09E28DDF`
- reviewed `u`-obstruction certificate: `A1707C9F4A07580F0D111370C9302D6E3D4AE1D0308EF917771AE06D6782BE30`
- reviewed `u`-obstruction result: `CC1E2025E8A6F47B4B9F2765B808792D3B932D7B57540B9BFBB7B8858927BBD8`
- reviewed `u`-obstruction audit: `571CD12CD9A332ECDB73299E1B158122BDE07F00D063B91773037681A6778166`
