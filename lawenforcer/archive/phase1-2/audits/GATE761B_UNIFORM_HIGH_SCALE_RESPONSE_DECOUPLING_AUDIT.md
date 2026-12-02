# Gate 761B uniform high-scale response-decoupling audit

Date: 2026-09-01  
Status: **noncanonical conditional theorem; present synthetic Card does not
serialize its hypotheses**  
Canonical/frozen files changed: none  
Decision code:
`761B-UNIFORM-W-DECOUPLING-THEOREM-PASS__SYNTHETIC-CARD-NOT-EVALUABLE`

## 1. Hard verdict

There is a clean no-fit theorem that closes the *mathematical form* of the
missing high-scale firewall.  It is stronger and more precise than the old
statement that a positive short-edge Dirichlet-to-Neumann map is
contractive.

For each complete determinant block, it is sufficient that:

1. all dependence on the short scale can be placed in a Wilson-angle-blind
   finite reflection/response matrix `R_W(q)`;
2. `R_W(q)` is contractive and converges to a limiting passive response on a
   logarithmically growing low-momentum window;
3. the Wilson-sensitive return through the long edge carries the propagation
   factor `exp(-2q)`;
4. the complete cap, residual-mode and BFV factors are assembled before the
   relative determinant is taken; and
5. the canonically normalized Wilson-Higgs kinetic residue has a positive
   lower bound independent of `W=wL`.

Under the quantitative hypotheses in Section 3,

\[
 \sup_\theta |V_W(\theta)-V_\infty(\theta)|\longrightarrow0,
 \qquad V_\infty=O(L^{-4}).                                  \tag{1}
\]

Under the differentiated version of the same hypotheses, the Wilson-angle
curvature also converges uniformly.  If the dimensionless Higgs residue
`zeta_H(W)` stays bounded below, the physical canonical curvature is
`O(L^-2)` and contains no positive power of `w`.

This theorem uses no observed datum, no fitted counterterm and no additional
scalar.  The Higgs remains the long-edge `A_5` holonomy.

The hypotheses do not assume the conclusion in disguise.  Contractivity is
only a pointwise flux/positivity statement and by itself gives no `W` limit.
The new input is the checkable finite-matrix estimate (7), which concerns the
short response before any momentum integral is done.  Section 6 derives it
directly from lower and upper bounds on a scaled DtN matrix in the two basic
stub classes.  The conclusion (1) then follows from the independently fixed
long propagation distance and the explicit integral majorants (15)--(18).

The theorem does **not** yet prove the claim for the current synthetic Card.
That JSON is one point with `L=1` and `ell_w=0.25`, not a one-parameter family
as `ell_w -> 0`.  It does not say which dimensionful quantities or which
serialized dimensionless coordinates are held fixed, and its decoupling,
ultraviolet and domain-stability tests are all `not_run`.  The full BFV
response and the uniform canonical Higgs residue are also absent.  Thus the
correct present status is:

| statement | verdict |
|---|---|
| exact theorem under response hypotheses | **PASS** |
| massless Neumann/Dirichlet short-stub criterion | **PASS, exact** |
| local `w^n A_5^2` counterterm | **ABSENT under the separate Ward theorem** |
| uniform full-Card potential decoupling | **NOT EVALUABLE** |
| uniform full-Card Wilson curvature | **NOT EVALUABLE** |
| no positive-power canonical Higgs curvature | **CONDITIONAL on a uniform residue bound** |
| finite collar, Wilson transporter or dynamical radion | **OUTSIDE THE THEOREM** |

## 2. Dimensionless determinant form

Set

\[
 W=wL={\pi L\over2\ell_w},\qquad q=p_E L.                    \tag{2}
\]

After the fixed-source cap and junction response have been combined, suppose
the `W`-dependent part of one complete real determinant-magnitude block can
be written

\[
 K_W(q,\theta)=I-R_W(q)P(q,\theta),                           \tag{3}
\]

where `R_W` contains the complete angle-blind short-edge plus point-junction
response and `P` is the Wilson-sensitive return through the long carrier.
Any cap which depends on `theta` but not on `W` is included identically in
`V_W` and `V_infinity`; every purely high cap is angle blind and cancels in
the relative functional.  Equation (3) is not permission to drop either cap
before that cancellation has been shown.

Define

\[
 f_W(q,\theta)=\log|\det K_W(q,\theta)|
              -\log|\det K_W(q,0)|.                          \tag{4}
\]

For a finite set of complete blocks with frozen statistical/multiplicity
weights `sigma_s`, the parity-even potential is

\[
 V_W(\theta)-V_W(0)
 ={L^{-4}\over8\pi^2}\sum_s\sigma_s
  \int_0^\infty q^3 f_{s,W}(q,\theta)\,dq.                   \tag{5}
\]

The theorem applies to determinant magnitudes.  A neutral Nambu block must
first use its declared Pfaffian power; the eta phase remains a separate
global problem.  A gauge contribution must first be the complete
Ward-related BFV combination.  Applying (3) to a transverse subblock and
then inferring the full superdeterminant is not licensed.

## 3. Exact sufficient hypotheses

For each sector `s`, let its matrix rank be the fixed integer `n_s`.  The
following conditions are sufficient.

### H1. Strict support and Wilson blindness

`R_(s,W)(q)` is independent of `theta`.  Thus the high edge, its local
boundary masses and its point-junction contacts contain no long Wilson
transporter.  All `theta` dependence lies in `P_s(q,theta)`.

### H2. Passivity

For every `W>=W_0` and `q>0`,

\[
 \|R_{s,W}(q)\|_2\le1,
 \qquad \|R_{s,\infty}(q)\|_2\le1.                           \tag{6}
\]

This is imposed on the *complete canonically normalized response*, after all
short fields and junction bridges have been Schur reduced.  Positivity of an
isolated bare stub is not enough.

### H3. Quantified low-momentum response limit

There are constants `C_s>0`, integer `a_s>=0` and `alpha_s>0`, independent of
`W`, such that

\[
 \|R_{s,W}(q)-R_{s,\infty}(q)\|_2
 \le {C_s(1+q)^{a_s}\over W^{\alpha_s}}                     \tag{7}
\]

on

\[
 0\le q\le Q_{s,W}:={\alpha_s\over2}\log W.                 \tag{8}
\]

Convergence on each fixed compact set without a quantitative envelope also
gives (1) by dominated convergence.  Equations (7)--(8) are the stronger
form which produces an explicit error bound.

H3 is a response-level condition, not a restatement of potential
decoupling: it is an operator-norm estimate on a finite matrix at each `q`
and can be tested without computing `V`.  For simple stubs it follows from
the scaled DtN inequalities in Section 6.  For the coupled Card it must be
proved after the bridge and kinetic Schur complements have been included.

### H4. Nonzero propagation length

The long return and its first two Wilson derivatives obey

\[
 \|\partial_\theta^jP_s(q,\theta)\|_2
 \le c_{s,j}e^{-2q},\qquad j=0,1,2,\qquad c_{s,0}=1,          \tag{9}
\]

uniformly in `theta`.  A different positive carrier length merely replaces
`2q` by `2d_s q/L`; what matters is a `W`-independent positive distance.

### H5. Coherent zero-mode prescription

The same priming/residual-BV prescription is used at every angle and every
`W`.  At `q>0`, (6) and (9) imply

\[
 \|K_W^{-1}\|_2\le {1\over1-e^{-2q}}.                        \tag{10}
\]

The possible `1/q` behaviour as `q -> 0` is harmless after the four-momentum
measure.  Rank-changing zero modes at exactly `q=0` must be handled by the
separate stratified measure; they may not be deleted at only one angle.

### H6. Canonical residue

Write the Wilson-angle kinetic term as

\[
 {1\over2}{\zeta_H(W)\over L^2}(\partial_\mu\theta)^2.
                                                                    \tag{11}
\]

For the canonical-mass conclusion require

\[
 0<\zeta_-\le\zeta_H(W)                                     \tag{12}
\]

for all sufficiently large `W`.  Uniform convergence to a finite positive
`zeta_H(infinity)` is enough.  The lower bound must be proved for the full
`F_(mu5)` kinetic Schur complement; it cannot be inferred from the local
absence of an `A_5` potential.

## 4. Uniform potential proof and explicit bound

For `X=R P`, (6) and (9) give `||X||<=exp(-2q)<1`.  Along the straight segment
between `R_W` and `R_infinity`,

\[
 |\log|\det(I-X_W)|-\log|\det(I-X_\infty)||
 \le {n_s\|R_W-R_\infty\|e^{-2q}\over1-e^{-2q}}.            \tag{13}
\]

There are two such terms in (4), at `theta` and zero.  Since

\[
 {1\over e^{2q}-1}\le{1\over2q},                            \tag{14}
\]

the contribution from `0<q<Q` is bounded by

\[
 {n_sC_s\over W^{\alpha_s}}J_{a_s}(Q),\qquad
 J_a(Q)=\int_0^Qq^2(1+q)^a dq
 =\sum_{k=0}^a{\binom akQ^{k+3}\over k+3}.                  \tag{15}
\]

For `q>=Q`, contractivity alone gives

\[
 |f_W-f_\infty|
 \le {4n_se^{-2q}\over1-e^{-2q}}.                           \tag{16}
\]

With

\[
 I_3(\lambda,Q)=\int_Q^\infty q^3e^{-\lambda q}dq
 =e^{-\lambda Q}\left({Q^3\over\lambda}
 +{3Q^2\over\lambda^2}+{6Q\over\lambda^3}
 +{6\over\lambda^4}\right),                               \tag{17}
\]

the full sector bound is

\[
 \boxed{
 \int_0^\infty q^3|f_W-f_\infty|dq
 \le {n_sC_s\over W^{\alpha_s}}J_{a_s}(Q)
 +{4n_s I_3(2,Q)\over1-e^{-2Q}}.}                           \tag{18}
\]

Choose `Q=Q_(s,W)` from (8).  Both terms are a power of `W^-alpha_s`
times a polynomial in `log W`, so they vanish.  The finite sector sum and
the absolute weights in (5) preserve the bound.  This proves (1), uniformly
in the Wilson angle.

The low/high split has a clear physical meaning.  At low momentum the short
edge is replaced by its limiting boundary condition.  Momentum of order `W`
or above can resolve the short edge, but it must still traverse the fixed
long carrier to measure the holonomy, and therefore pays `exp(-2q)`.

## 5. Curvature theorem

Uniform convergence of a potential does **not** by itself imply convergence
of its second derivative.  This is why a separate differentiated estimate is
required before speaking about a Higgs mass.

Let

\[
 h(q)={1\over e^{2q}-1}.
\]

Using

\[
 \partial_\theta^2\log\det K
 =\operatorname{tr}\left(K^{-1}K''
 -K^{-1}K'K^{-1}K'\right)                                  \tag{19}
\]

and the resolvent identity, (6)--(10) give

\[
 |\partial_\theta^2(g_W-g_\infty)|
 \le n_s\delta_s(q,W)
 \left[c_{s,2}(h+h^2)+2c_{s,1}^2(h^2+h^3)\right],           \tag{20}
\]

where `g=log|det K|` and
`delta_s=||R_(s,W)-R_(s,infinity)||`.  Since `h<=1/(2q)`, multiplication by
`q^3` makes the right side finite at `q=0`.  On the low window its integral is
bounded by

\[
 {n_sC_s\over W^{\alpha_s}}
 \int_0^Q(1+q)^{a_s}
 \left[c_{s,2}\left({q\over4}+{q^2\over2}\right)
 +2c_{s,1}^2\left({1\over8}+{q\over4}\right)\right]dq.     \tag{21}
\]

For the tail, the difference is bounded by

\[
 2n_s\left[c_{s,2}h+c_{s,1}^2h^2\right],                    \tag{22}
\]

whose `q^3` integral is at most

\[
 2n_s\left[
 {c_{s,2}I_3(2,Q)\over1-e^{-2Q}}
 +{c_{s,1}^2I_3(4,Q)\over(1-e^{-2Q})^2}
 \right].                                                    \tag{23}
\]

Equations (21)--(23) vanish for the logarithmic split (8), proving uniform
curvature convergence.  With (11)--(12),

\[
 m_{H,\mathrm{can}}^2(W)
 ={1\over L^2}{\widehat V_W''(\theta_*)\over\zeta_H(W)}
 =O(L^{-2}),                                                  \tag{24}
\]

and no positive power of `w` is possible at fixed `L`.  If the minimum
`theta_*` itself is used, its continuous large-`W` branch and nondegenerate
curvature must also be certified; the theorem does not assert that an
interior breaking minimum exists.

## 6. Direct short-edge criteria

For a self-adjoint positive boundary response `M_W(q)`, define its Cayley
reflection

\[
 R_W=(qI-M_W)(qI+M_W)^{-1}.                                  \tag{25}
\]

Then

\[
 I-R_W^\dagger R_W
 =4q(qI+M_W)^{-1}M_W(qI+M_W)^{-1}\ge0,                       \tag{26}
\]

so H2 follows exactly.

A fixed orthogonal channel splitting gives two especially simple sufficient
tests:

- **hard/Dirichlet sector:** if `M_W >= m_D W I`, then
  `||R_W+I|| <= 2q/(m_D W)`;
- **soft/Neumann sector:** if `0 <= M_W <= m_N q^2 I/W`, then
  `||R_W-I|| <= 2m_N q/W`.

Thus H3 holds with `alpha=1` and polynomial `a=1`.  More general passive
channels may converge to a finite nontrivial `R_infinity(q)`; H3, not the
labels “Neumann” or “Dirichlet”, is the invariant condition.

For the massless scalar interval used in Gate 758, the statement is exact.
With `ell_w/L=pi/(2W)`,

\[
 M_N=q\tanh{\pi q\over2W},\qquad
 M_D=q\coth{\pi q\over2W},                                  \tag{27}
\]

and therefore

\[
 R_N=+e^{-\pi q/W},\qquad R_D=-e^{-\pi q/W}.                 \tag{28}
\]

They converge respectively to `+I` and `-I`, with
`1-exp(-pi q/W)<=pi q/W`.  This is the exact content behind the phrase
“Neumann stub decouples, Dirichlet stub saturates”.

## 7. Bridges, Majorana response and kinetic dressing

The theorem is deliberately stated for the *total* response because bare
stub positivity can be spoiled or qualitatively changed by normalization and
Schur reduction.

If a hard high block obeys `K_h^-1=O(W^-1)` and a canonically normalized
junction bridge is `Lambda_W`, then

\[
 \Sigma_W=\Lambda_W^\dagger K_h^{-1}\Lambda_W.               \tag{29}
\]

The scaling ledger is:

| bridge scaling | induced response | consequence |
|---|---:|---|
| `Lambda_W=O(1)` | `Sigma_W=O(W^-1)` | ordinary decoupling |
| `Lambda_W=O(W^(1/2))` | `Sigma_W=O(1)` | finite matched boundary condition; allowed if H2--H3 are proved |
| `Lambda_W=O(W)` | `Sigma_W=O(W)` | hard-wall saturation may occur, but it must be proved after the full cap/response assembly |
| angle-dependent `Lambda_W` | potentially high-scale Wilson dependence | violates H1; a collar/transporter reopens the firewall |

The same table applies to the Nambu/Majorana Schur block after the complete
connected neutral sector is doubled.  A growing kernel is not automatically
a growing Wilson potential: its Cayley reflection may simply saturate.  It is
also not automatically safe: a moving light pole, a rank change, an
indefinite residue or nonuniform inverse invalidates H2--H3.

In particular, a bridge scaling as `W^(1/2)` or `W` does **not** inherit the
bare-stub estimate.  It can rotate the limiting hard/soft subspaces, leave a
finite nonzero self-energy, or drive a pole toward zero.  Only the Cayley
reflection of the fully Schur-reduced kernel is relevant.  If its distance
from a limiting contraction is `O(1)` on the window (8), H3 fails even though
the isolated interval response remains positive.  If the complete quadratic
form becomes indefinite, H2 fails.

Kinetic dressing is the independent danger.  Even after (1) and curvature
convergence, `zeta_H(W)~W^-beta` would turn (24) into a positive-power
canonical mass.  The allowed boundary `F_(mu5)^2` terms and their
action-to-shear conversion must therefore be included in one positive
kinetic Schur complement and shown to satisfy (12).

There is a second kinetic failure mode before canonical normalization: a
`W`-dependent boundary kinetic matrix can make the inverse high block grow
instead of fall, so that (29) has a moving low pole and `R_W` has no uniform
limit.  Positivity at each isolated `W` is not enough; both the response
convergence (7) and the residue lower bound (12) are required.

## 8. Why the present Card does not verify the theorem

`GATE761A_SYNTHETIC_VALIDATION_CARD.json` contains:

- one geometry point, `long_length=1` and `short_length=0.25`;
- bulk gauge coordinates stored as `ell_e/g_(e5)^2`;
- bulk masses stored as `c=M ell_e`;
- dimensionless boundary bridges and Majorana entries;
- an opaque thin-boundary/BRST/eta realization; and
- `T2_decoupling`, `T6_ultraviolet_control` and `T7_domain_stability` all
  marked `not_run`.

Those conventions do not choose a unique large-`W` path.  For example,
holding `ell_w/g_(w5)^2` fixed while shrinking `ell_w` is different from
holding the dimensionful `g_(w5)` fixed.  Through

\[
 Z=O B^{-1}N_\perp B^{-1}O,                                  \tag{30}
\]

the two choices give different `W` scaling to the short--short and
short--long shears.  Similarly, holding the serialized dimensionless bridge
fixed does not by itself state the scaling of the bridge between canonically
normalized boundary wavefunctions.

The current transverse gauge assembly checks one point and observes a small
determinant ratio at one large momentum.  That is compatible with H4, but it
does not prove H2--H3 for a `W` family and does not include the full BFV
quartet.  The fermion Schur audit gives the correct algebraic location of the
high response, but its physical thin-boundary domain, neutral Real structure,
uniform gap and matched coefficient trajectory remain inputs.  In
particular, the high-edge chiral family zero modes must survive in the
limiting boundary theory; they cannot be silently treated as a uniformly
massive tower.

Therefore Gate 758's earlier positive-power firewall is now sharpened as:

\[
 \boxed{\text{local counterterm theorem: available}}
 \quad+\quad
 \boxed{\text{finite uniform-decoupling theorem: available}}
 \quad\ne\quad
 \boxed{\text{full synthetic Card hypotheses: verified}}.   \tag{31}
\]

## 9. Exact obstructions and falsifiers

Any one of the following prevents use of the theorem:

1. a finite collar, a primitive bilocal or a bridge containing the long
   Wilson transporter, so that `R_W` itself depends on `theta`;
2. a short-sector pole approaching the Euclidean contour, a rank-changing
   Schur complement or loss of passivity;
3. absence of the low-window convergence estimate (7), including an
   unspecified rescaling of bridge or kinetic coefficients as `ell_w` moves;
4. a dropped fixed-source cap or an angle-dependent zero-mode deletion;
5. failure of the complete BFV Ward grouping even if the transverse response
   is positive;
6. collapse of `zeta_H(W)` or a `W`-dependent redefinition of the Wilson
   angle;
7. an infinite number of active response channels below fixed `q`, rather
   than the fixed-rank limiting boundary description; or
8. a dynamical relation `L=L(w)` from radion/gravity backreaction.

Logarithmic running of allowed dimensionless coefficients deserves a precise
qualification.  If the RG trajectory has no limit, the strict convergence
in (1) need not exist.  Slow logarithms still do not constitute a local
positive power of `w`, but they must be carried explicitly in a weaker
asymptotic statement.  The theorem above is at fixed renormalized long-edge
and junction coordinates, or along a trajectory which itself has a limit.

## 10. What must be serialized next

The smallest honest successor to the present one-point Card is a
`large_W_family` sidecar which declares, without using observed data:

1. which renormalized bulk, tangential, normal-action, bridge and Majorana
   coordinates are held fixed as `ell_w/L -> 0`;
2. the induced canonical scaling of every short-edge trace and junction
   bridge;
3. the complete BFV/fermion response matrices `R_(s,W)(q)` and limiting
   matrices `R_(s,infinity)(q)`;
4. certified constants in H2--H4 for every complete determinant block;
5. a uniform positive lower bound for the Higgs kinetic Schur complement;
   and
6. the common cap, zero-mode and eta conventions.

This is a structural scaling choice, not a fit.  Several choices may be
technically natural, but they are different successor theories and must not
be conflated.

## 11. Reproducible certificate

`GATE761B_UNIFORM_HIGH_SCALE_RESPONSE_DECOUPLING_CERTIFICATE.py` is
dependency free.  It checks:

- the Cayley contraction identity (26) exactly with rational arithmetic for
  three non-diagonal positive Gram matrices;
- the exact hard- and soft-sector Cayley identities;
- the polynomial low-momentum antiderivatives in (15) and (21);
- the exponential tail antiderivative (17) against independent Simpson
  quadrature; and
- an illustrative two-channel exact Neumann/Dirichlet stub, whose integrated
  difference decreases with `W` and lies below (18).

The run reports

```text
GATE761B UNIFORM HIGH-SCALE RESPONSE DECOUPLING CERTIFICATE: PASS
exact rational Cayley/Gram trials: 3
tail antiderivative regression error: 6.298e-13
illustrative two-channel stub (integral lacks the common 1/(8*pi^2) factor):
  W=    100  Q_W=2.302585  sup-grid actual=4.538351e-02  theorem-bound=1.681674e+00
  W=   1000  Q_W=3.453878  sup-grid actual=4.699492e-03  theorem-bound=5.701981e-01
  W=  10000  Q_W=4.605170  sup-grid actual=4.716109e-04  theorem-bound=1.459622e-01
scope: theorem algebra/majorants only; the synthetic Card has no serialized W-family
```

Certificate SHA-256:
`3EAD0B3ACDBB758350260DD23F9C3ACEA530A5C66E02A787E02B764BC01428A6`.

## 12. Decision

The missing mathematical step can be done without inventing a scalar or
fitting the Higgs:

\[
 \boxed{\text{uniform high-scale response-decoupling theorem: PASS under H1--H6}.}
\]

But the current programme has not supplied the data which make H1--H6 facts
of its full dynamics:

\[
 \boxed{\text{current synthetic Card: NOT EVALUABLE for uniform }w\text{ decoupling}.}
\]

The next decisive implementation target is therefore the no-fit
`large_W_family` sidecar plus the complete BFV/fermion response and Higgs
residue certificate.  Until those exist, Gate 761B remains closed and no
physical Higgs mass or electroweak-breaking claim is licensed.
