# Gate 610: cutoff Kähler-candidate and Chern-connection evaluator (v94)

**Planned script:** `scripts/610_benchmark_kahler_connection_evaluator.py`

**Registration frozen on 2026-08-15 before the evaluator script existed.**
This gate may modify only this note and its planned script.  It creates no
data directory and writes no numerical artifact.  Python bytecode emission is
disabled; the runtime product is a deterministic console certificate.

## 1. Question and deliberately limited claim

Gate 607 fixed one compact Weierstrass K3, its eight-stage crepant resolution,
the partial-E6 Wilson topology, and three divisor lines.  Gate 608 then
flattened the final cover to 28 evaluator pieces and 756 dense rational
transitions.  Neither gate supplied a pointwise metric or connection.

Can the frozen atlas support one explicit **auxiliary cutoff-blowup metric
candidate**, together with exact divisor cocycles and pointwise Chern
connection data, and do those data pass exact gluing checks and two nested
floating-point probes?

An Exit A certifies the evaluator and the registered probes only.  It is not
an analytic global-positivity theorem.  The construction is not the incomplete
graph--Fubini--Study template, not the Yau metric, not Ricci-flat or
hyperkähler, and not selected by an action.  No HYM correction, conforming
four-dimensional mesh, APS operator, kernel, charged profile, or overlap is
constructed or inferred.

## 2. Frozen dependencies and read-only scope

The evaluator consumes:

- `TERMINAL_K3_ATLAS_EVALUATOR_GATE_v94.md`, whose frozen SHA-256 is
  `0f62d67ff6cdbc0d6e54499b670bb10516b1d31cbd6028ec245f1d6c4f5fdb53`;
- `scripts/608_terminal_k3_atlas_evaluator.py`, whose frozen SHA-256 is
  `0ed5a22dd0f65da9466bbefb38f135ab6bff1eb2b842a992392c2dcc2596e3cc`;
- the live, hash-verified Gate-607 manifest, hashes, resolved atlas,
  transition certificate, coefficient lines, and numerical-status archive.

The Gate-607 common ID is acquired rather than hard-coded.  Gate 608 must say
`18/18 checks passed` and `EXIT A`.  All Gate-607 source and payload hashes
must verify.  Its numerical-status archive must still say that no sampled
metric, connection, mesh, HYM field, APS matrix, modes, spectrum, or overlaps
exist.

The script has no file-writing helper.  A syntax-tree mutation guard and a
before/after inventory of the Gate-607 directory enforce the registered
read-only scope.

## 3. Exact base feature map

The base metric block is the pullback of Fubini--Study from the registered
scroll map to projective 13-space.  On the central `Us:Z` chart its ordered
holomorphic feature vector is

\[
 \Phi_0(u,x,y)=
 (1,u,\ldots,u^7;\ x,xu,xu^2,xu^3;\ y,yu).
\]

The evaluator also records the three directly homogenized feature lists for
`Uz:Z`, `Uz:Y`, and `Us:Y`.  If `V` is an ordered feature vector and `J=dV`,
the Hermitian block is evaluated without finite differencing as

\[
 g_{\rm FS}=\frac{J^\dagger J}{V^\dagger V}
 -\frac{(J^\dagger V)(V^\dagger J)}{(V^\dagger V)^2}.
\]

For every resolution piece, the `Us:Z` list is composed with Gate 608's exact
map to the central coordinates.

## 4. Eight cutoff blow-up blocks

At each registered point blow-up let \(z=(z_1,z_2,z_3)\) be the centred
parent coordinates, \(s=\sum|z_i|^2\), and let \(e\) be the exceptional
coordinate in the chosen child chart.  Freeze

\[
 a=\frac18,\qquad b=\frac14,
 \qquad \epsilon_j=2^{-(8+j)},\quad j=1,\ldots,8.
\]

With

\[
 \rho(t)=\begin{cases}0&t\le0,\\e^{-1/t}&t>0,\end{cases}
 \qquad S(t)=\frac{\rho(t)}{\rho(t)+\rho(1-t)},
\]

put \(\chi(s)=S((b^2-s)/(b^2-a^2))\) and

\[
 f(s)=\chi(s)\log s.
\]

Near the exceptional divisor, write \(z=eQ\).  Although `f` is singular as a
scalar parent potential, its mixed Hessian extends and equals the FS block of
the projective direction \([Q]\):

\[
 i\partial\bar\partial f
 =i\partial\bar\partial\log\|Q\|^2
 \quad(s\le a^2).
\]

In the transition annulus it is evaluated as

\[
 H_f=f'(s)I+f''(s)zz^\dagger,
 \qquad J_z^\dagger H_fJ_z,
\]
and it is zero for \(s\ge b^2\).  The candidate metric on a resolution piece
is the base FS block plus \(\epsilon_j\) times every ancestor block on its
exact Gate-608 path.

Matrices use rows indexed antiholomorphically and columns indexed
holomorphically.  With that convention the radial term is
\(zz^\dagger=\operatorname{outer}(z,\bar z)\), and pullback is
\(J^\dagger gJ\).

For evaluator coverage, a retained parent piece is shrunk by the closed
support ball of every later centre; the corresponding child pieces cover its
preimage.  This avoids pretending that the rational central inverse evaluates
an exceptional point.  The construction records a canonical digest of the
base features, parent-centre maps, projective direction features, cutoffs, and
weights.  It is a global formula DAG on this shrunk cover, not a new algebraic
Rees embedding.

## 5. Divisor lines and elementary Chern fields

The component introduced by each blow-up is fixed as

| blow-up | local component | published curve |
|---|---|---|
| `B1` | `E1` | `C7` |
| `B2` | `E2` | `C3` |
| `B3` | `E3` | `C2` |
| `B4A` | `A` | `C8` |
| `B4D` | `D0` | `C1` |
| `Bu` | `Bu` | `C5` |
| `Bd` | `Bd` | `C4` |
| `Bv` | `Bv` | `C6` |

Local equations of older components are pulled through every exact child map
and divided by the new exceptional factor precisely when that factor divides
the pullback.  This produces final strict-transform equations.  The Gate-607
coefficient vectors then give local canonical sections for \(D_0,D_1,D_2\).
All 48 registered sibling maps must preserve those sections up to a nonzero
rational transition, and inverse and triple cocycles are checked exactly.

The elementary exceptional line has local Hermitian weight

\[
 \log h_{E_j}=f(s)-\log|e|^2.
\]

For \(s\le a^2\) this extends as \(\log\|Q\|^2\); outside the support its
curvature is zero and its local connection is pure gauge.  Strict-transform
line metrics are propagated using the same exact exceptional-factor
divisions.  Therefore each coefficient line has an explicit local Chern field

\[
 A_a^{1,0}=\partial\log h_a,
 \qquad F_a=\bar\partial\partial\log h_a.
\]

These are auxiliary Chern connections.  They are **not** called HYM: the HYM
correction would require a scalar Poisson solve on a later discretization.

## 6. Frozen deterministic probes and thresholds

Use one nested deterministic sequence.  The refinements are the first 4 and
first 16 accepted samples for each of the 24 resolution metric pieces and for
each of the 48 sibling transitions.  Each resolution set contains inner,
transition-annulus, and outer points whenever its current exceptional block
permits them.  Global projective-patch probes use the same two refinements.

The following thresholds are frozen:

- Hermitian defect at most `2e-12`;
- every sampled metric finite and strictly positive, with
  \(\lambda_{\min}/\max(1,\operatorname{tr}g)\ge10^{-10}\);
- normalized metric tensor transition defect at most `5e-8`;
- normalized Chern-curvature transition defect at most `5e-8`;
- normalized Chern-connection gauge-transform defect at most `2e-7`;
- exact divisor inverse/triple cocycle residual exactly zero;
- refinement nesting and registered sample counts exact.

No Monte-Carlo volume, surface quadrature, mesh-quality, HYM residual, or APS
spectrum threshold is admitted into this gate.

## 7. Registered exits

1. **EXIT A:** provenance, exact feature/potential DAG, strict-transform
   divisor cocycles, local Chern specification, and both numerical probe
   levels pass.  This is sampled auxiliary-benchmark evidence only.
2. **EXIT B:** the exact DAG/cocycles exist, but a required pointwise metric or
   Chern evaluator cannot be completed from the frozen inputs.  The first
   missing datum must be named.
3. **EXIT C:** an exact path, projective-direction, strict-transform, or
   divisor-cocycle identity fails.
4. **EXIT N:** exact data pass but positivity, gluing, finiteness, nesting, or
   sample acquisition fails.
5. **EXIT P:** dependency hash, Gate-607 provenance/status, preregistration, or
   read-only scope fails.

Every exit hard-stops before HYM, a conforming Wilson mesh, an APS operator,
kernel/cokernel claims, profiles, or overlap integrals.

## 8. Evaluation result

**Final result on 2026-08-15: EXIT C (24/29 checks passed).**

The local algebraic ingredients were constructed deterministically:

- 28 candidate-formula pieces and all eight ancestor factorizations;
- 48 exact sibling projective-direction identities;
- eight propagated final component equations;
- 144 formal rational section ratios for the three coefficient divisors;
- three formal total-exceptional Chern combinations.

Their frozen console digests are:

| object | SHA-256 digest |
|---|---|
| feature/potential ingredients | `294ff509302a5823d4fa7488bf2dd358952e99c84d8527bf6056dc48823d169e` |
| Gate-608 dense transition table | `b8c7c76c0745f2f62c7b23fa92f0b1c3aa6a5f1dc4757db0236f2a75c781c7e1` |
| strict-transform divisors | `632e24e65c8919c6cc91a57765a7c2cd272166374a3c222a3b36e8c2efe56f86` |
| formal divisor ratios | `2d2f7315943ed3bdd90bbee402470db2baed29f8c47bdbbbf2dab5698832245c` |

The total-exceptional coefficient vectors are

\[
 D_0=(1,-1,-1,-1,0,0,0,0),\qquad
 D_1=(1,-1,-1,0,0,0,0,0),
\]

\[
 D_2=(1,-1,1,-1,0,-1,-1,-2).
\]

The registered global construction nevertheless fails at five prior
obligations:

1. There are `0/28` executable shrunk-cover domain predicates.  In particular,
   retained parent pieces are not programmatically excluded from later support
   balls.
2. There are `0/756` exact metric-potential descent certificates.  The 48
   sibling direction identities do not establish descent across
   global/resolution or parent/child overlaps and do not prove that they
   generate the full Gate-608 cover.
3. There are `0/144` regular-unit certificates for the formal divisor ratios.
   The inverse and triple equalities follow in the generic rational function
   field, but regularity and nonvanishing on declared overlap domains were not
   established.
4. There are `0/3` certificates identifying the total-exceptional Chern frames
   with the propagated strict-transform divisor sections.
5. There are `0/1` valid surface samplers.  The exploratory sampler used
   arbitrary ambient \(\mathbb C^3\) points rather than solutions of the chart
   hypersurface equation, and its eigentest used the ambient \(3\times3\)
   matrix rather than \(T^\dagger gT\) for a certified \(3\times2\) tangent
   basis \(T\).

Consequently the earlier exploratory `EXIT N` and its negative ambient
eigenvalue are withdrawn: they are not evidence about positivity on the K3.
No valid registered two-refinement K3 positivity, metric-gluing,
curvature-gluing, or connection-gluing verdict was run.

There is nevertheless a useful **secondary diagnostic, not a Gate-610 exit**.
An independent audit projected all 384 earlier resolution probes onto their
chart hypersurfaces and restricted each ambient form with an SVD-derived
\(3\times2\) tangent basis.  Its minimum normalized tangent eigenvalue was
`-0.9722` on `B4A:x1`.  Thus the ambient/off-surface mistake does not appear to
be the only cause of indefiniteness: the frozen cutoff candidate itself still
has a concrete on-surface negative witness.  This diagnostic is not promoted
to Exit N because it is not the preregistered native sampler and the global
cover/descent obligations already fail first.

The executable gate now hard-stops before the numerical layer, before HYM,
and before any mesh, APS, kernel, profile, or overlap claim.  The Gate-607
input inventory was byte-for-byte unchanged.
