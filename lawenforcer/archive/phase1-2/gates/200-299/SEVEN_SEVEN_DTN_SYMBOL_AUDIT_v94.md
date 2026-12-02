# Complete DtN-symbol conjugation audit

## 1. Decision reached in sc.222

The high-energy cancellation needed after sc.220 does not follow from the
results currently proved in v94.  Two existing statements are weaker:

- script 209 proves Majorana/charge-conjugation reality of the fermionic
  action and its bilinear channels;
- the primitive `E6` theorem pairs determinant-line crossings and cancels
  their oriented spectral-flow signs.

Neither statement identifies the complete elliptic collar boundary problems.
The surviving finite-packet route therefore remains conditional on a new,
operator-level collar intertwiner.

## 2. Frozen high-energy hierarchy

In a commuting product-collar model, freeze a tangential covector and write

```text
L(r) = r^2 + r c + e,
Q(r) = sqrt(L(r)).
```

Here `r` is the high-frequency scale, `c` represents first-order/subprincipal
collar data and `e` represents an endomorphism or potential.  When `c=0`,

```text
Q(r) = r + e/(2r) - e^2/(8r^3) + e^3/(16r^5)
         - 5e^4/(128r^7) + O(r^-9).
```

Consequently:

- a defect in `c` produces `Delta Q = Delta c/2 + O(r^-1)`, of order zero;
- with `c` matched, a defect in `e` produces
  `Delta Q = Delta e/(2r) + O(r^-2)`, of order minus one;
- a Robin endomorphism defect is directly of order zero.

For noncommuting matrix symbols the coefficients solve Sylvester/Riccati
recursions rather than the scalar binomial formula, but their orders and the
conclusion are unchanged.  Principal-symbol agreement removes only `q_1`.

## 3. The exact identity that would close the route

Let `C` denote the antiunitary charge-conjugation transport between the minus
and plus collar bundles.  The sufficient statement is not merely a relation
between crossing eigenspaces.  It is the complete boundary-problem identity

```text
C L_-(rho) C^(-1) = L_+(rho),
C gamma_- C^(-1) = gamma_+,
C partial_(nu_-) C^(-1) = partial_(nu_+),
C S_- C^(-1) = S_+,
```

with the chosen normal-orientation convention included.  Uniqueness of the
Dirichlet solution then gives

```text
C P_-(rho) C^(-1) = P_+(rho),
C Q_-(rho) C^(-1) = Q_+(rho),
C K_-(rho) C^(-1) = K_+(rho).
```

This is exact, so functional calculus and the full pseudodifferential Riccati
recursion cancel every high-energy coefficient, including noncommuting
connection, curvature and fibre-spin terms.  Any residual can then be
confined to the explicitly modified finite crossing packet and treated by the
Schur/Fredholm determinant of sc.220.

## 4. Why twelve further cancellations are required

The boundary dimension is `d=12`.  If the transported DtN mismatch `T` has
order `t`, then

```text
ord(K_-^(-1) T) = t-1.
```

Ordinary trace class requires `t-1<-12`, hence `t<-11`.  Since the common
elliptic principal symbol already matches `q_1`, the additional coefficients

```text
q_0, q_-1, q_-2, ..., q_-11
```

must all cancel.  The first allowed classical mismatch is order `-12`, which
becomes order `-13` after multiplication by `K_-^(-1)`.  Thus matching a few
heat coefficients, or only the principal and subprincipal symbols, is not
enough.

## 5. Audit against the actual v94 claims

The current manuscript says explicitly that the full thirteen-dimensional
tangential family, including conformal and fibre-spin sectors, has not yet
been written and that charge conjugation has not been checked on those missing
blocks.  This is decisive.  No full symbols for those blocks exist in v94 from
which the twelve cancellations could be calculated.

Accordingly sc.222 proves the following conditional result:

> Exact charge-conjugation equivalence of the complete collar boundary
> problems implies exact equality of their transported DtN operators and
> validates the finite-packet determinant route.

It also proves the negative scope statement:

> Action-level Majorana reality, primitive-`E6` spectral-flow pairing and
> principal APS-symbol agreement do not by themselves imply the required
> high-energy DtN cancellation.

At the sc.222 stage the global full-bundle route was therefore not closed.
Sc.223 subsequently performs the missing post-GHP Clifford/collar test and
proves exact formal intertwining for every collar induced from the five-term
charge-conjugate geometry.  Thus the high-energy alternative is now resolved
in favour of the finite-packet route.  The remaining qualification is the
construction of the global compactified tangential domain and its low-energy
crossing packet, not a surviving order-zero through order-minus-eleven symbol.

## 6. Next calculation (resolved formally by sc.223)

The next constructive calculation is to write the missing full tangential
operator in collar normal form, block by block:

```text
L_+/- = -partial_u^2 + A_2,+/-(u,D_y)
        + A_1,+/-(u,D_y) + A_0,+/-(u),
```

including conformal scalar, fibre-spin, connection, curvature, ghost and Robin
blocks.  For each block one must exhibit the charge-conjugation transport and
check the differential-operator, boundary-trace and normal-orientation
identities above.  If exact intertwining fails, the Riccati recursion should
be run only until the first nonzero coefficient; its order immediately decides
whether the ordinary Fredholm route survives.

Sc.223 supplies this formal blockwise transport without requiring twelve
separate Riccati recursions.  See
`SEVEN_SEVEN_POST_GHP_COLLAR_CONJUGATION_v94.md`.  What remains is the actual
self-adjoint compact-resolvent realization and low-energy domain ledger.

## 7. Verification

`scripts/222_dtn_symbol_conjugation_audit.py` checks the scalar hierarchy,
order-zero and order-minus-one defects, exact and broken noncommuting matrix
intertwiners, the twelve-layer trace-class threshold, and the precise scope of
the existing v94 claims.

Primary analytic context: G. Grubb, arXiv:math/0406145, for elliptic spectral
boundary calculus; A. Girouard, M. Karpukhin, M. Levitin and I. Polterovich,
arXiv:2102.06594, for the DtN/boundary-square-root relation; and K. Kirsten and
Y. Lee, arXiv:2306.17572, for the Robin BFK determinant comparison used in
sc.219--220.
