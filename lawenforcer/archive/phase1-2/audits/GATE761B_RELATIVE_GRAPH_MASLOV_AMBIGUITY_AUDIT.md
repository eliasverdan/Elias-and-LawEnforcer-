# Gate 761B abstract Maslov-ambiguity control audit

**Date:** 2026-09-01  
**Status:** noncanonical abstract-control pass; the physical relative graph
index remains not evaluable  
**Rule:** no domain winding, corner bit, eta branch, Chern--Simons phase or
regulator multiplet may be selected after inspecting the desired answer  
**Companions:**
`GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_CERTIFICATE.py` and
`GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_RESULT.json`

## 1. Corrected hard verdict

The robust result is deliberately narrower than a physical graph-index
calculation.

The pinned records establish a formal neutral boundary-Nambu census of
dimension `48`, a field-level flat/liftable `2 pi` closing sign pattern, the
existence of both trivial and nontrivial split-`Z3` slots, and a zero absolute
closed-bulk mod-two term.  They do **not** establish:

- a physical real `48`-dimensional Green trace space;
- its Lagrangian rank or Green-form-to-Darboux map;
- the closing or full `Z3` action in such a Darboux basis;
- the complete gauge action and Card contact/domain relation; or
- a regulator-derived face/corner operator and gluing theorem.

The certificate therefore uses the number `48` only to size an **abstract
control**.  Under explicitly assumed control realizations of the closing signs
and a minimal mixed real `Z3` action, it constructs two Lagrangian loops with
the same control inputs and opposite Maslov parities:

\[
 \mu(F_0)=0,
 \qquad
 \mu(F_1)=1\pmod 2.                                      \tag{1}
\]

This proves that those coarse control assumptions alone do not force a
parity.  It does not prove that both loops arise from the fixed Card, that
either is a physical graph domain, or that the physical graph index can take
both values.

The exact physical statement remains

\[
 \langle w_1(\operatorname{Pf}),[S^1]\rangle
 =\operatorname{ind}_2(\mathscr B_{\rm relative}).         \tag{2}
\]

The right-hand side of (2) is still uncomputed.

## 2. Source facts versus control assumptions

The distinction is load-bearing.

| pinned source statement | control realization | physical promotion |
|---|---|---|
| formal boundary-Nambu census has dimension `48` | model it by `R^48` with a standard Darboux form and rank-`24` Lagrangians | **not made**; the ledger leaves the physical rank and Green-to-Darboux map null |
| flat closing is `+1` at the high/junction end and `-1` on long-far Spin(5) spinors | assume `diag(+I_12,-I_12)` on one control half and repeat it on the other | **not made**; no trace-basis matrix has been derived |
| the neutral census contains trivial `N^c` and nontrivial `L` split-`Z3` slots | use one trivial coordinate and one real order-three rotation plane | **not made**; this is not the full registered `48`-dimensional action |
| an `N^c` slot is gauge and triality neutral | model the rotating coordinate on such a slot | **not made**; no gauge representation or physical trace embedding is instantiated |
| absolute closed-bulk mod-two term is zero | record that source value beside the control | it is not added to (1) to manufacture a graph index |
| physical face/corner term is missing | attach the same invertible `diag(1,-2)` auxiliary block to both controls | no physical corner or eta correction is inferred |

Accordingly, phrases such as “physical `48`-dimensional trace space,”
“recorded closing matrix in Darboux coordinates,” “full triality-compatible
graph domain,” and “complete relative-index control” are not licensed by this
calculation.

## 3. The abstract Darboux witness

Let

\[
 V_c=\mathbb R^{24}_x\oplus\mathbb R^{24}_y,
 \qquad
 \Omega_c=\begin{pmatrix}0&-I_{24}\\ I_{24}&0\end{pmatrix}. \tag{3}
\]

The constant control frame is

\[
 F_0(t)=\binom{I_{24}}{0}.                                  \tag{4}
\]

The generator control rotates only the first abstract real line:

\[
 F_1(t)e_1
 =\cos(\pi t)x_1+\sin(\pi t)y_1,\qquad 0\leq t\leq1,       \tag{5}
\]

and keeps the other twenty-three columns fixed.  Both controls satisfy

\[
 F_a^T F_a=I_{24},
 \qquad
 F_a^T\Omega_cF_a=0,                                       \tag{6}
\]

and their endpoint projectors agree.  Equation (5) ends at `-x_1`, which is
the same line as `x_1`.

For a frame `F=(X,Y)^T`, the declared Maslov convention is

\[
 z(F)=\det(X+iY)^2,
 \qquad
 \mu(F)=\operatorname{wind}z(F).                            \tag{7}
\]

The square makes (7) independent of an orthogonal change of Lagrangian frame.
With the symplectic convention (3), the displayed positive rotation has
`z(F_1)=exp(2 pi i t)` and hence signed winding `+1`.  Reversing the
Green-form or orientation convention can reverse the signed integer.  Its
mod-two parity, which is the only conclusion used here, is unchanged.

The sampled calculation uses 4,097 nodes.  Its largest non-mesh geometric
residual is `2.220446049250313e-16`, and its largest unwrapped phase increment
is `0.0015339807878866907`, safely below `pi`.  An elementary quasi-periodic
operator control has zero crossings for the constant loop and one positive
crossing for the generator.  This corroborates the chosen control convention;
it is not the programme's graph operator.

## 4. Closing, `Z3` and gauge scope

The closing control is symplectic, squares to one and has the assumed
`+12/-12` source-sign pattern.  The triality control places a real rotation by
`2 pi/3` on one separate two-plane and acts trivially on the rotating
coordinate.  It is symplectic, has order three and commutes with the closing
control.  Both Lagrangian loops use these identical matrices and are covariant
under this **minimal control action**.

These checks do not reconstruct the physical closing in a Green trace basis.
They also do not instantiate the full split-`Z3` multiplicity or any gauge
representation.  Calling the rotating coordinate “modeled on an `N^c` slot”
records why a trivial real control line is not excluded by the charge table;
it is not a Card-to-domain embedding theorem.

Thus the two loops genuinely share every declared control assumption.  They
have not been shown to share every constraint of a complete physical graph
operator, because the operator, its trace map and its equivariant domain are
precisely the missing inputs.

## 5. Why the auxiliary face block is not a graph index

Both controls carry the same auxiliary matrix

\[
 A_{\rm aux}=\operatorname{diag}(1,-2).                      \tag{8}
\]

It is invertible and has empty kernel.  That fact does not determine a
physical corner correction, eta invariant or regulator phase.  The
certificate therefore draws no such inference and does not label either
Maslov parity as `ind_2(B_control)`.

The role of (8) is only logical: attaching identical auxiliary data to two
abstract loops does not erase their opposite Maslov parities.  A physical use
of a decomposition such as

\[
 \operatorname{ind}_2
 \stackrel{\rm conditional}{=}
 \operatorname{ind}_{2,\rm bulk}+\mu+\kappa_{\partial,\corner,\mathcal R}
 \pmod2                                                       \tag{9}
\]

still requires one relative/cornered Fredholm construction and one proved
gluing convention.  The input ledger explicitly records that construction as
missing.

## 6. The order-12 observation remains only a hint

The pinned neutral magnitude audit proves, for its provisional flat response
characteristic at `q=0`, that the full-`48` Pfaffian magnitude has order
`theta^12` at the Wilson origin and is nonzero for `0<theta<=pi`.  Arithmetically,

\[
 12\bmod2=0.                                                  \tag{10}
\]

The certificate only verifies that this statement is present in the pinned
source and records (10) as a conditional hint.  It sets both
`physical_crossing_parity_claimed` and `physical_relative_index_claimed` to
false.

To turn the hint into physics one must identify that magnitude characteristic
with an oriented analytic finite symplectic reduction of the complete
self-adjoint graph family, relate its zero order to the actual crossing
multiplicity, prove the Wilson closing transition, and derive the
regulator-induced face/corner term in the same gluing convention.  Magnitude
order alone supplies none of those data.

## 7. Consequence and re-entry target

The abstract witness explains why a parity cannot be selected from endpoint
signs and a charge census alone.  It does not add a physical ambiguity that
may be chosen at will.  Under the no-fit rule, neither the constant control,
the generator control nor a compensating corner/eta datum may be declared
physical after inspecting the desired sign.

Physical re-entry still requires:

1. the action-derived Real/Nambu graph operator, signed Green trace and common
   self-adjoint domain;
2. its physical Green-to-Darboux map and closed Lagrangian frames;
3. full gauge/triality equivariance and the topology-general Wilson closing;
4. regulator-derived face operators, collars, tamings and eta/CS data; and
5. a relative/cornered gluing theorem in one convention.

Only those inputs can evaluate (2) and determine whether the complete quantum
measure preserves particle triality.

## 8. Machine result and deterministic provenance

The corrected certificate exits zero with

`PASS_ABSTRACT_CONTROL_MASLOV_AMBIGUITY__PHYSICAL_GRAPH_INDEX_NOT_EVALUABLE`.

It serializes the complete result with sorted JSON keys, two-space indentation,
UTF-8 encoding and LF newlines.  It writes those bytes directly to the
companion result, rereads them and requires byte-for-byte equality before
returning success.  It then prints the identical serialized bytes.  There is
no separately curated result schema.

| file | SHA-256 |
|---|---|
| `audits/GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_CERTIFICATE.py` | `2298752AD28F461961780C8C219A5894900F780CD343BDCF839FBBDB95D26BBF` |
| `audits/GATE761B_RELATIVE_GRAPH_MASLOV_AMBIGUITY_RESULT.json` | `100BA69985C4CFD5D9BCF118255759215FAD556B9BD0CBCF331A4A1FD42AB7C0` |

The audit's own hash is intentionally not embedded in itself.  No canonical
file, master ledger or Gate-761B status is changed.
