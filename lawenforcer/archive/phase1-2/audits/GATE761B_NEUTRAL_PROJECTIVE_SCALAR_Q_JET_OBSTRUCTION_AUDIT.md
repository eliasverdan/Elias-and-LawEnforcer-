# Gate 761B neutral scalar correlated-`q` jet obstruction audit

Status: **NONCANONICAL, DECISIVE OBSTRUCTION**  
Result: `PASS_SECOND_Q_JET_POINT_PROPAGATION__RIGOROUS_REMAINDER_OBSTRUCTED`

This audit uses exactly the eight unresolved depth-one leaves frozen by the
preceding scalar-characteristic pilot.  It changes no coefficients, cells,
pivots, interpolation nodes, or verified-solve threshold, and does not run a
full atlas.

## Outcome

The analytic first and second `q` derivatives propagate successfully through
all sixteen selected midpoint solves: 46+2 and 44+4 on each of eight leaves.
The point solve bounds range from approximately `3.35e-9` to `1.98e-7`, well
below the unchanged `0.90` ceiling.  The new value and first-derivative
implementation agrees with the reviewed `Dual` implementation to

- maximum value relative error: `1.2765954102012953e-16`;
- maximum first-derivative relative error: `7.812642481003085e-17`.

The second-order Taylor leaf theorem is nevertheless not licensed.  Neither
the 46-dimensional nor 44-dimensional fixed pivot is verified over any of
the eight complete leaves.  A moving quadratic pivot expansion would need a
uniform third-`q`-derivative remainder, while the reviewed derivative ledger
ends at first order and this pilot establishes second order only at the
midpoint.

No leaf is certified, and no failed enclosure is treated as a zero.

## Analytic jet propagated

For the fixed block decomposition

\[
 K=\begin{pmatrix}H&A\\B&C\end{pmatrix},\qquad
 X=H^{-1}A,\qquad S=C-BX,
\]

the certificate uses the exact identities

\[
 X'=H^{-1}(A'-H'X),
\]

\[
 X''=H^{-1}(A''-H''X-2H'X'),
\]

and therefore

\[
 S'=C'-B'X-BX',
\]

\[
 S''=C''-B''X-2B'X'-BX''.
\]

The bounded hatted transfer is differentiated analytically.  With
`kappa=sqrt(q^2+m^2)`, `a=L kappa`, and `r=exp(-2a)`, the second derivative
ledger includes

\[
 \kappa'=q/\kappa,\qquad \kappa''=m^2/\kappa^3,
\]

\[
 r'=-2a'r,\qquad r''=(4(a')^2-2a'')r,
\]

together with analytic product rules for the rescaled hyperbolic entries,
the far `qZ` factor, and `exp(-a)`.  There are no finite differences.

For the large pivot determinant the Jacobi identities give

\[
 (\det H)'=\det H\,\mathrm{tr}(H^{-1}H'),
\]

\[
 (\det H)''=\det H\left[
  \mathrm{tr}(H^{-1}H')^2+
  \mathrm{tr}\bigl(H^{-1}H''-(H^{-1}H')^2\bigr)
 \right].
\]

The 2 by 2 and 4 by 4 Schur determinants and their two derivatives are
formed by exact product-rule permutation expansion.  Multiplication by the
outward point enclosure of `det(H)` produces the total scalar characteristic
jet at each midpoint.

## Frozen leaf diagnostics

The table shows the better 44+4 whole-leaf pivot bound and the magnitudes of
the linear and quadratic midpoint Taylor terms relative to the outward lower
modulus of the midpoint characteristic.  These ratios are diagnostics, not
root claims.

| strip/leaf | `q` interval | whole-leaf 44-pivot bound | normalized linear term | normalized quadratic term |
|---|---:|---:|---:|---:|
| 6 left | `[5.256420898437501, 5.258366699218751]` | `1.174265` | `1.938903` | `0.958418` |
| 6 right | `[5.258366699218751, 5.2603125]` | `1.578787` | `2.024620` | `1.025217` |
| 7 left | `[6.240996093750001, 6.242941894531251]` | `8.705615` | `37.849786` | `358.432586` |
| 7 right | `[6.242941894531251, 6.2448876953125]` | `8.736808` | `1.012204` | `0.248512` |
| 8 left | `[6.902568359375, 6.903541259765625]` | `14.483402` | `0.775208` | `0.154894` |
| 8 right | `[6.903541259765625, 6.90451416015625]` | `14.509549` | `3.232420` | `2.631809` |
| 9 left | `[7.0232080078125, 7.02515380859375]` | `36.280737` | `0.868537` | `0.185481` |
| 9 right | `[7.02515380859375, 7.027099609375]` | `36.412020` | `7.024980` | `12.313819` |

Every displayed whole-leaf pivot bound exceeds `0.90`.  Consequently the
fixed-pivot interval solve cannot supply a whole-leaf `S''` enclosure.  The
large Taylor terms on several leaves also show why an unbounded or silently
dropped remainder would be unacceptable.

The pilot stops at the first required rational interpolation node on each
leaf.  Since the degree-six reconstruction needs every node, failure to
license the remainder at this node already blocks the leaf; running the
remaining 48 node/leaf combinations would not alter that decision.

## Exact missing bound

Let `q_m=(q0+q1)/2`, `h=(q1-q0)/2`, and let

\[
 f(q)=\det\widehat K(q,c_j)
\]

at a required rational Wilson node.  The available point jet gives
`f(q_m)`, `f'(q_m)`, and `f''(q_m)`.  A rigorous quadratic enclosure requires

\[
 M_3\ge \sup_{q\in[q_0,q_1]}|f'''(q)|.
\]

Then the missing Taylor disc has radius

\[
 \frac{M_3h^3}{6}
 =\frac{M_3(q_1-q_0)^3}{48}.
\]

This scalar `M3` is the minimal sufficient missing datum.  An equivalent
constructive input is an outward `Jet3` ledger for the rescaled transfer,
inverse exponential grading, and the moving verified solve.  Such a ledger
would also have to certify that its chosen moving pivot remains regular over
the leaf.  Neither input exists in the reviewed sources, so inserting a zero
remainder or estimating it by finite differences would violate the no-fit
and proof-hygiene rules.

## Interpretation

This result is useful even though it is negative:

1. the correlated-`q` idea is algebraically sound through second order;
2. the implementation reproduces the reviewed value/first derivative;
3. ordinary interval dependency has been isolated from missing analytic
   remainder data;
4. the next step is no longer “subdivide more”, but “derive and bound the
   third scalar derivative or a full moving-pivot `Jet3`”.

It does not establish a physical zero, a zero-free leaf, a parent
certification, or the full compact neutral theorem.

## Artifact hashes (SHA-256)

- q-jet certificate: `65E25A4FD9A0C0505A10151433A7ACA14447FC2C202D1ADF697CE1E265A7652B`
- q-jet result: `6F5AB2375538C75CE8E9BE68720781425AE3C4F527C3B9B26EC18F77056D3DE0`
- frozen scalar certificate: `2C7ED717ED8FB635EC378B6D5091D9E7FB1625FB3ED0C77B4C6068556BD0B40A`
- frozen scalar result: `A3ECBF02CAB328A902646FB731EE92538F24BC9365657B0A2ED5CEDBF7AC8164`
- frozen scalar audit: `E06A837EF092CA2DFC47C7D58E24E215054608B26D5FD683188710539DB8D448`

Pins refreshed 2026-09-02 after the scalar pilot's hardening addendum; the
rerun under Python 3.12.13/numpy 2.3.5 reproduced the same verdict, the same
sixteen point jets and the same eight unresolved whole-leaf pivots.
