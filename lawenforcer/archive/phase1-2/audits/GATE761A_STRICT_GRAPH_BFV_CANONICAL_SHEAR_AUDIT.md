# Gate 761A strict-graph BFV canonical-shear audit

Date: 2026-09-01  
Status: **noncanonical decisive audit**  
Canonical files changed: none  
Decision code: `761A-BFV-SHEAR-PARTIAL-PASS-FULL-ENGINE-OPEN`

## 1. Decision

The proposed momentum shear is a real mathematical advance, but not yet a
complete Gate-761A gauge engine.

Let the boundary data for one fixed four-dimensional momentum and one
Standard-Model representation block be

\[
 (q,E)\in V_q\oplus V_E,
 \qquad
 \Omega((q,E),(\widetilde q,\widetilde E))
 =\langle q,\widetilde E\rangle-\langle E,\widetilde q\rangle ,
\]

where `E=F_{5\mu}` includes the bulk kinetic weight and outward-normal sign,
so that it is the actual conormal momentum.  For a Hermitian Card-A matrix
`Z`, define

\[
 G_Z(E)={1\over2}\langle E,ZE\rangle,
 \qquad
 T_Z(q,E)=(Q,P)=(q+ZE,E).                                      \tag{1}
\]

Then:

1. **Symplectic/self-adjoint relation: conditional pass.** `T_Z` is a
   symplectic shear, so the inverse image of every bare Gate-758 Lagrangian
   boundary plane is again a maximal-isotropic, hence self-adjoint, operator
   domain.  This gives an explicit candidate `jump_map_id` without adding a
   continuous parameter.
2. **Old-`H^1` obstruction: bypassed, not erased.** The naive functional
   `E^dagger Z E` is still not a continuous form on the old `H^1` domain.
   The shear instead changes the domain.  For a positive compressed `Z`, the
   transformed extension has a closed `H^1` form written with the ordinary
   trace `q` and the Moore--Penrose inverse of that compression.  It is not
   the old form plus a normal-derivative trace term.
3. **Coefficient quotient: only 15 of the 30 Card-A normal coordinates are
   distinguishable on the momentum-zero bare projector/gluing plane.** If
   the raw Gate-758 connection-continuity and Dirichlet declarations are
   required to remain literally unchanged, none of those 15 deformations is
   allowed; the other 15 already act trivially.
4. **Point-junction BRST: pass under the common group.** At the exact vertex,
   every Card-A block is an `H=G_SM` intertwiner, and the two edge ghosts agree
   there.  Hence `sG_Z=0`, including for cross-edge entries.  This is sharply
   different from a finite collar, where the two edge ghosts need not agree
   away from the vertex.
5. **Full quartet: open.** The shear acts on `(A_mu,E)` only.  It neither
   supplies the independent `A_5` conormal domain nor the domains of
   `c,bar c,B`, a gauge-fixing fermion, the unphysical-mode cancellation, or
   the determinant prescription.  A BRST-closed generator would transport a
   *previously defined* full BFV Lagrangian, but Gate 758 never defines one.

Therefore the candidate licenses a strong **transverse strict-graph
completion lemma**, not an engine-ready Card A.  It also shows exactly what a
minimal successor card would have to quotient or reinterpret.

## 2. Frozen-source anchors

- `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:164-180`
  identifies the two Standard-Model connection traces and gives the weighted
  Kirchhoff equation; the edge gauge transformations agree on `H` at the
  junction.
- `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:182-228` gives the
  complementary `A_mu/A_5` Neumann/Dirichlet projectors and explicitly says
  that compatible ghost and gauge-fixing domains still must be assigned.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:159-182` defines the 30 normal
  coordinates and the six junction blocks, including all cross-edge entries.
- `audits/GATE761A_MAXIMAL_GAUSSIAN_CARD_SPEC.md:336-350` requires one named
  self-adjoint realization for gauge, ghost, charged-fermion and neutral
  Nambu kernels.
- `audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:158-201` already proves
  the important distinction used here: the point cross term is invariant
  under the common junction group, whereas the finite-width cross term is
  not invariant under independent edge transformations.
- `audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:259-315` identifies an
  explicit maximal-isotropic boundary relation and a full BRST lift as the
  missing strict-graph datum.
- `audits/GATE761A_MINIMAL_RENORMALIZED_GRAPH_BASIS_AUDIT.md:52-118` gives the
  two-edge Lagrangian-plane classification and its one-parameter relative
  channel after the diagonal zero-mode quotient.  Equation (1) now supplies
  a definite candidate map from `Z` to that relative parameter; it does not
  preserve the full 30-coordinate ledger.

The standard finite-graph self-adjointness theorem used by the repository is
Kostrykin and Schrader, [*Kirchhoff's Rule for Quantum Wires*](https://arxiv.org/abs/math-ph/9806013).
The warning that orthogonal brane-derivative terms are singular in the naive
thin description remains consistent with del Aguila, Perez-Victoria and
Santiago, [*Bulk fields with general brane kinetic terms*](https://arxiv.org/abs/hep-th/0302023).

## 3. Exact symplectic and self-adjointness proof

For `Z=Z^dagger`,

\[
\begin{split}
 \Omega(T_Zx,T_Z\widetilde x)
 &=\Omega(x,\widetilde x)
   +\langle ZE,\widetilde E\rangle
   -\langle E,Z\widetilde E\rangle\\
 &=\Omega(x,\widetilde x).
\end{split}                                                     \tag{2}
\]

Also the boundary symplectic potential changes by an exact term,

\[
 \langle E,\delta Q\rangle
 =\langle E,\delta q\rangle+\delta G_Z.                         \tag{3}
\]

Write the bare relation as

\[
 A Q+B P=0,
 \qquad \operatorname{rank}(A,B)=n,
 \qquad AB^\dagger=BA^\dagger .                                \tag{4}
\]

In the original `(q,E)` variables its pullback is

\[
 A q+(B+AZ)E=0.                                                  \tag{5}
\]

Its rank is unchanged because `T_Z` is invertible, and

\[
 A(B+AZ)^\dagger
 =AB^\dagger+AZA^\dagger
 =(B+AZ)A^\dagger .                                             \tag{6}
\]

Thus (5) is a legitimate self-adjoint relation on the maximal operator
domain where `(q,E)` traces exist.  Choosing the push-forward rather than the
pullback reverses `Z` in (5); none of the rank, counting, or BRST conclusions
depends on that sign.  Positivity does depend on the sign, so the convention
must be frozen in an engine.

### 3.1 Closed form without a derivative trace

For the momentum-zero projector plane, let

\[
 W=\operatorname{pr}_E L_0,
 \qquad L_0\cap(V_q\oplus0)=W^\perp\oplus0,
 \qquad C=P_WZP_W .                                             \tag{7}
\]

The transformed relation is

\[
 E\in W,
 \qquad P_Wq=-CE .                                              \tag{8}
\]

If `C` is positive semidefinite, (8) has the ordinary trace-form realization

\[
 \mathfrak q_Z[u]
 =\mathfrak q_{\rm bulk}[u]
  +\langle P_Wq,C^+P_Wq\rangle,
 \qquad P_{\ker C}P_Wq=0,                                      \tag{9}
\]

with the bare free `W^perp` trace retained.  Here `C^+` is the
Moore--Penrose inverse.  Equation (9) is closed on an `H^1` graph domain
because it uses `q`, not `E`, as its boundary trace, and it is nonnegative
when the bulk form and `C` are nonnegative.

This is the precise resolution of the derivative-trace problem: the shear
defines a delta-prime/Robin-type **new extension** whose form contains
`C^+`; it does not make `E^dagger Z E` continuous on the old form domain.
The dependence is nonanalytic at a zero eigenvalue, although the relation
(8) itself has the well-defined Dirichlet limit.  Canonicity alone also does
not prove Card-A test `T7` for indefinite `Z`, for the opposite sign
convention, or after the gauge-fixing/longitudinal blocks are restored.

## 4. Quotient theorem and the 30-coordinate count

Two Hermitian matrices `Z` and `Z+D` give the same transformed plane exactly
when

\[
 D W\subset W^\perp,
 \quad\hbox{equivalently}\quad P_WDP_W=0.                       \tag{10}
\]

Proof: for `(q,E)` in `L_0`, the two shears differ by `(DE,0)`.  This is a
tangent vector of `L_0` for every `E in W` precisely when `DE` lies in
`L_0 cap V_q=W^perp`.  Thus the physical shear datum is the compression
`C=P_WZP_W`.  If `dim W=r`, its real coordinate count is

\[
 {r(r+1)\over2}\quad\hbox{for a real-symmetric block},
 \qquad r^2\quad\hbox{for a complex-Hermitian block}.            \tag{11}
\]

Applying (11) to the Gate-758 momentum-zero projector/gluing plane gives:

| Card-A normal block | Bare `E` subspace `W` | Serialized count | Distinct shear count |
|---|---|---:|---:|
| `b_w.SU4`, `b_w.SU2L`, `b_w.SU2R` | degree-one Neumann, `r=0` | 3 | 0 |
| `J.octet_8_1_0` | relative conormal, real `r=1` | 3 | 1 |
| `J.weak_triplet_1_3_0` | relative conormal, real `r=1` | 3 | 1 |
| `J.neutral_singlet_1_1_0` | orthogonal complement of the one common hypercharge direction, real `r=3` | 10 | 6 |
| `J.charged_singlet_1_1_1` | two broken Dirichlet copies, complex `r=2` | 4 | 4 |
| `J.leptoquark_3_1_2over3` | one broken Dirichlet copy, `r=1` | 1 | 1 |
| `J.higgs_doublet_1_2_1over2` | one broken Dirichlet copy, `r=1` | 1 | 1 |
| `b_H.SU3c`, `b_H.SU2L`, `b_H.SU2R`, `b_H.U1X` | degree-one Neumann, `r=0` | 4 | 0 |
| `b_H.Spin5_over_Spin4_coset4` | degree-one Dirichlet, `r=1` | 1 | 1 |
| **total** |  | **30** | **15** |

For the shared `2x2` blocks this can be seen directly.  In diagonal/relative
variables the bare plane is

\[
 q_-=0,\qquad E_+=0,
\]

and (5) becomes

\[
 E_+=0,
 \qquad q_-+Z_{--}E_-=0.                                      \tag{12}
\]

`Z_{++}` is never sampled and `Z_{+-}E_-` only shifts the already-free
`q_+`; only the relative compression `Z_{--}` survives.  For the neutral
block the same argument leaves the symmetric `3x3` compression orthogonal
to normalized hypercharge, hence six coordinates.  Computing that
compression numerically still requires the canonically whitened hypercharge
vector and conormal normalization.

For a real short/long matrix in the unweighted `(+,-)` convention,

\[
 Z_{--}={Z_{ww}+Z_{HH}-2Z_{wH}\over2}.                          \tag{12a}
\]

With the pullback sign used in (5), the delta-prime parameter in
`q_-=beta E_-` is `beta=-Z_{--}`; the push-forward convention reverses this
sign.  Bulk kinetic weights replace the simple `(1,-1)/sqrt2` vector by its
conormally whitened version but do not alter the one-coordinate count.

### 4.1 Exact Gate-758 gluing versus a successor gluing

Every nonzero compression in (8) replaces a bare Dirichlet/continuity
condition by a Robin/delta-prime condition.  In particular, (12) permits the
two raw connection traces to differ.  Therefore:

\[
 \boxed{\text{distinct shear data}=15,
 \qquad\text{nonzero data preserving the literal bare plane}=0.} \tag{13}
\]

One may call `Q=q+ZE`, rather than `q`, the physical common connection.  It
does transform as a connection under the common group, but then the junction
matter, tangential action, source coupling and gauge-fixing fermion must all
couple to `Q`.  Gate 758 couples them to the identified raw trace `q`.
Replacing it by `Q` is a coherent successor prescription, not an inherited
identity.

### 4.2 Momentum-dependent Wentzell caveat

The count 15 is the quotient of the bare projector/gluing plane at zero
four-momentum.  If the Gate-758 junction tangential kinetic term is retained
at nonzero momentum, its common-flux equation is

\[
 E_++K(p)q_+=0 .                                                \tag{14}
\]

For nonzero `K(p)`, `pr_E L_0` becomes the full multiplicity space in the
octet, weak and neutral blocks.  All `3+3+10` junction coordinates are then
distinguishable; with the broken blocks and the one far-end coset this gives
23 rather than 15.  If the seven Card-A endpoint tangential terms are also
activated, all 30 can be distinguishable at generic momentum.

This does not produce a universal 30-parameter point domain.  The quotient
rank changes at `p=0`, and the shear generates higher-derivative/rational
boundary response.  A full operator must specify the dynamical boundary
Hilbert-space weight, zero-mode treatment and gauge-fixing domain.  The
synthetic Card-A fixture has its tangential entries set to zero, so the
15-coordinate table applies directly to that fixture.

## 5. Exact point-BRST calculation

At the junction the two edge transformations restrict to one
`c_J in Lie(H)`.  In each Card-A representation block,

\[
 sE_e=\rho(c_J)E_e,
\]

and `Z` acts only in the edge/multiplicity space.  With the invariant real or
Hermitian representation pairing,

\[
\begin{split}
 sG_Z
 ={1\over2}\big(
 \langle\rho(c_J)E,ZE\rangle
 +\langle E,Z\rho(c_J)E\rangle\big)=0,                          \tag{15}
\end{split}
\]

because `rho(c_J)^dagger=-rho(c_J)` and `[Z,rho(c_J)]=0`.  The cross-edge
entries cause no exception: at the exact point both edge factors see the
same `c_J`.  Neutral singlets are immediate, and the charged block uses its
Hermitian pairing.

Moreover, in an unbroken connection block,

\[
 sQ_\mu=D_\mu(q)c_J+Z[E_\mu,c_J]
       =\partial_\mu c_J+[Q_\mu,c_J],                            \tag{16}
\]

so the shifted coordinate transforms as a connection.  Equations (15)-(16)
are a genuine advantage over the smooth cross-edge collar rejected in
`audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:167-201`.

The statement is conditional on using the actual conormal normalization and
on `Z` being an `H`-intertwiner.  An arbitrary matrix mixing inequivalent
representations would fail (15); the Card-A block decomposition was designed
to exclude that.

There are three distinct levels of this statement:

- in the free Abelian theory, `sE=0`, so closure is immediate;
- for a background-covariant Gaussian Hessian, the fluctuation conormal is
  homogeneous on the flat Wilson background used by Card A, while a
  background with nonzero conormal curvature requires retaining the complete
  expansion of `G_Z(bar E+e)`, not merely its quadratic fluctuation term; and
- for the full classical non-Abelian field, `sE=[E,c_J]`, so (15) is exact.

This calculation narrows a claim in
`audits/GATE761A_MINIMAL_RENORMALIZED_GRAPH_BASIS_AUDIT.md:133-153,275-278`.
That audit's nonlinear obstruction assigns the **same delta-prime condition
to the ghost** as to the bosonic trace.  The canonical-shear construction
does not force that ansatz: the ordinary common ghost can remain common while
continuity is imposed on the shifted connection `Q`.  Non-Abelian BRST
therefore does not by itself set the shear compression to zero.  Zero is
forced only if continuity is required for the unshifted raw connection, or
under the same-delta-prime ghost ansatz.

## 6. Why BRST closure of the generator is not a quartet domain

If a complete boundary BFV charge `Omega_BFV` and a complete BRST-invariant
bare Lagrangian plane `L_0^full` had already been supplied, (15) would imply

\[
 \{\Omega_{\rm BFV},G_Z\}=0,
 \qquad T_Z^{-1}L_0^{\rm full}\ \hbox{is BRST invariant}.        \tag{17}
\]

But current v94 supplies only the bosonic projector part.  Equation (1) does
not determine:

1. the independent trace/conormal pair and boundary condition of `A_5` after
   background-`R_xi` gauge fixing;
2. the ghost domain which is the BRST preimage of (5), including zero modes;
3. compatible antighost and Nakanishi--Lautrup `B` domains or a gauge-fixing
   fermion;
4. the longitudinal/`A_5`/ghost cancellation and determinant weights;
5. the common realization of the charged-fermion and neutral-Nambu kernels
   demanded by Card A.

Although `E=F_{5mu}` contains `A_5`, it is only the conormal paired with
`A_mu` in the ungauge-fixed Yang--Mills variation.  It is not the independent
`A_5` conormal datum of the gauge-fixed second-order Hessian.  Thus `A_5` is
not silently completed by (1).

The Abelian pilot makes the missing size of the lift concrete:
`gates/700-799/CAUSAL_CYLINDER_SMOOTHENED_BV_BFV_PILOT_GATE_v94.md:252-307`
has boundary canonical pairs for `(A,E)`, ghosts/antifields, the auxiliary
sector and antighost sources.  `G_Z(E)` acts only on the first pair.  The
general warning at
`gates/600-699/BV_BRST_LORENTZIAN_SUPERTRACE_GATE_v94.md:254-299,477-497`
also forbids upgrading algebraic doublet closure or a classical canonical
map directly into a quantum determinant/Ward theorem.

Gate 690's boundaryless BV quartet can supply cancellation weights as a
regression test, but it cannot select these graph domains.  Gate 758 itself
says at `:227-228` that they still must be assigned.

## 7. Machine-checkable result payload

```json
{
  "schema": "gate761a-strict-graph-bfv-canonical-shear-audit-v1",
  "decision": "761A-BFV-SHEAR-PARTIAL-PASS-FULL-ENGINE-OPEN",
  "shear": "T_Z(q,E)=(q+ZE,E)",
  "symplectic_if": "Z=Z^dagger",
  "pulled_back_relation": "A q + (B + A Z) E = 0",
  "operator_domain_self_adjoint": true,
  "old_H1_derivative_form_repaired": false,
  "new_trace_form_available_if": "compression(P_W Z P_W) is positive-semidefinite",
  "point_BRST_closed_if": "Z is an H-intertwiner and edge ghosts agree at J",
  "cross_edge_point_blocks_BRST_closed": true,
  "zero_momentum_distinct_counts": {
    "short_far": 0,
    "junction_octet": 1,
    "junction_weak": 1,
    "junction_neutral": 6,
    "junction_charged": 4,
    "junction_leptoquark": 1,
    "junction_higgs": 1,
    "long_far_preserved": 0,
    "long_far_coset": 1,
    "total": 15
  },
  "serialized_normal_count": 30,
  "raw_stabilizer_dimension_at_zero_momentum": 15,
  "nontrivial_distinct_deformations_preserving_literal_gate758_plane": 0,
  "A5_domain_supplied": false,
  "ghost_antighost_B_domains_supplied": false,
  "quartet_determinant_supplied": false,
  "new_continuous_coefficient_required": false,
  "new_structural_BFV_lift_required": true,
  "gate761a_engine_ready": false
}
```

## 8. Final verdict

The canonical shear is the strongest strict-graph candidate found so far.
It gives an exact Hermitian-`Z` to self-adjoint-domain map, has a positive
trace-form realization for positive compressed `Z`, and makes the pointlike
cross-edge terms exactly invariant under the common junction group.  Those
are three real successes.

It still cannot be called a derivation of frozen Card A:

- the momentum-zero bare-plane quotient retains only 15 of 30 normal
  coordinates;
- every retained compression changes the literal Gate-758 raw-trace gluing;
- the momentum-dependent count requires the still-undefined Wentzell/BFV
  operator; and
- the shear does not create the `A_5,c,bar c,B` domains or their determinant.

The honest next gate is therefore not another coefficient fit.  It is a
single full-BFV lift test: construct the bare quartet Lagrangian plane, prove
that (17) holds sector by sector, and compute the resulting relative
determinant.  Until that is done, the full Gate-761A outcome remains
`NOT EVALUABLE` even though the transverse self-adjointness subproblem has a
credible no-new-number solution.
