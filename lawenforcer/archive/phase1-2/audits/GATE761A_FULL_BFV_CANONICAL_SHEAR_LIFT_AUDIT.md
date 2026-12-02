# Gate 761A full-BFV canonical-shear lift audit

Date: 2026-09-01  
Status: **noncanonical decisive audit**  
Canonical files changed: none  
Decision code: `761A-LITERAL-GATE758-BFV-LIFT-NO-GRAPH-HODGE-SUCCESSOR-CONDITIONAL`

## 1. Hard result

A complete free/background-flat BFV quartet can be written with no new
continuous coefficient, and the Hermitian-`Z` shear extends to it.  It does
**not** retain the literal Gate-758 shared-generator `A_5` projector.

The result separates sharply by sector:

| test | unbroken generator shared by the two edges | broken degree-one generator |
|---|---|---|
| literal Gate-758 `A_mu/A_5` projector | **FAIL** as a maximal BRST ghost domain | **PASS** |
| coefficient-free graph-Hodge repair | **PASS** at the free/classical BFV level | not needed |
| Hermitian-`Z` shear | **PASS** on the repaired BFV plane | **PASS** |
| self-adjointness | **PASS** for the repaired bare Hodge operators and formal sheared boundary plane | **PASS** |
| nonzero BRST-exact/ghost pairing | **PASS** formally; the shear is identity on exact gauge modes | **PASS** formally |
| full `A_5`/longitudinal/ghost/`B` determinant | **NOT EVALUATED**: the coexact `Z`-dependent block, ellipticity and zero-mode/cap prescription remain uncomputed | same |

Thus there is a precise no-go and a precise minimal repair:

\[
 \boxed{\begin{array}{l}
 \text{literal shared Gate-758 projector: no full BFV lift;}\\
 \text{replace double }A_5\text{ Dirichlet by the graph-Hodge dual plane,}\\
 \text{or add a junction ghost/BFV reduction sector.}
 \end{array}}                                                   \tag{1}
\]

The choice between those repairs is a new **structural** datum, not a fit
coefficient.  Until it is selected and the remaining determinant is run,
Gate 761A remains `NOT EVALUABLE`.

## 2. Source anchors and permitted inheritance

1. `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:164-180`
   identifies the two Standard-Model connection traces and says the two edge
   gauge transformations agree on `H=G_SM` at the junction.
2. `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:182-228`
   assigns `A_mu:N, A_5:D` to an unbroken junction generator and
   `A_mu:D, A_5:N` to a broken one, but lines 227-228 explicitly leave the
   ghost and gauge-fixing domains unassigned.
3. `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:289-304`
   proves only that the bosonic Neumann/Dirichlet split cancels the
   Yang--Mills boundary form and is closed under the residual algebra.
4. `gates/700-799/CAUSAL_CYLINDER_SMOOTHENED_BV_BFV_PILOT_GATE_v94.md:252-309`
   supplies the four Abelian boundary canonical pairs and the classical BFV
   charge used below.  It is a temporal-cylinder pilot, not already a
   two-edge junction domain.
5. `gates/600-699/ULTRASTATIC_RELATIVE_DIRAC_BV_GATE_v94.md:95-147`
   fixes the free BRST differential, `xi=1` gauge-fixing fermion, `B` Schur
   reduction and Gaussian weights.  Its lines 522-552 give the boundaryless
   nonzero longitudinal/ghost cancellation.
6. `audits/GATE761A_STRICT_GRAPH_BFV_CANONICAL_SHEAR_AUDIT.md` proves that
   `T_Z(q,E)=(q+ZE,E)` is symplectic for `Z=Z^dagger`, gives a self-adjoint
   pulled-back gauge relation, and is BRST closed at the exact common-group
   vertex.

For the graph-Hodge repair, the relevant independent mathematical check is
Kurasov and Rohleder,
[*Laplacians on bipartite metric graphs*](https://arxiv.org/abs/1907.00791):
the positive spectra of the standard/Kirchhoff and
anti-standard/anti-Kirchhoff graph Laplacians coincide on a bipartite graph.
The two-edge Gate-758 graph is a tree and hence bipartite.

## 3. Boundary BFV phase space for two copies

Absorb the outward orientations and the positive bulk kinetic weights into
the conormal variables.  For one unbroken generator define the normalized
diagonal and relative multiplicity spaces

\[
 U=\operatorname{span}(u_+) ,\qquad
 W=U^\perp=\operatorname{span}(u_-) .                            \tag{2}
\]

The Gate-737 boundary coordinates adapt to the two-edge junction as

\[
 (q_\mu,E^\mu),\quad(A^\dagger,c),\quad(B,a_5),
 \quad(J_c,\bar c),                                             \tag{3}
\]

where:

- `q_mu` is the tangential connection trace;
- `E_mu` is the outward conormal `F_{5mu}`;
- `a_5` is the oriented normal-component trace;
- `c,bar c,B` are the ghost, antighost and Nakanishi--Lautrup fields;
- `A^dagger,J_c` are their BFV-conjugate boundary momenta/sources.

The boundary symplectic form is the two-edge version of

\[
 \Omega_J=\langle\delta q,\delta E\rangle
 +\langle\delta A^\dagger,\delta c\rangle
 +\langle\delta B,\delta a_5\rangle
 +\langle\delta J_c,\delta\bar c\rangle .                       \tag{4}
\]

At the free/background-flat principal level the BFV differential is

\[
 Qq_\mu=D_\mu c,\qquad Qa_5=J_c,\qquad
 Q\bar c=B,\qquad QA^\dagger=D_\mu E,                           \tag{5}
\]

with `E,c,B,J_c` closed.  Non-Abelian commutators can be restored under the
common junction group because all subspaces in (2) are multiplicity spaces,
not Lie-algebra projectors.

## 4. Minimal full quartet plane

### 4.1 Unbroken shared generator: graph-Hodge plane

The unique minimal split which uses only `U,W`, is half-dimensional in every
canonical pair, and is closed under (5) is

\[
 \boxed{
 q_\mu,c,\bar c,B\in U,
 \qquad
 E_\mu,A^\dagger,a_5,J_c\in W .}                               \tag{6}
\]

Equivalently,

\[
 q_{\mu,-}=0,\ E_{\mu,+}=0;
 \quad c_-=0,\ (J_c)_+=0;
 \quad\bar c_-=0,\ B_-=0;
 \quad(a_5)_+=0,\ (A^\dagger)_+=0 .                            \tag{7}
\]

Each term in (4) vanishes on (6) because `U` and `W` are orthogonal; each
pair contributes exactly half its boundary dimension.  Thus (6) is a
Lagrangian plane.  Equation (5) maps every displayed subspace to itself, so
the plane is BRST invariant.

After the exact `B` Schur reduction, this is the graph de Rham/Hodge domain:

- `q_mu,c,bar c` have continuous traces and Kirchhoff conormal flux;
- `E_mu` has vanishing diagonal conormal component;
- `a_5` obeys the weighted **anti-Kirchhoff** trace condition;
- its gauge-fixing conormal/codifferential has the complementary continuity
  condition.

The last two bullets are the degree-one Hodge dual of the standard scalar
Kirchhoff domain.  They are not two separate conditions `A_{5,w}=0` and
`A_{5,H}=0`.

### 4.2 Broken degree-one generator: relative plane

For a generator which is Dirichlet at one edge endpoint, the minimal plane is

\[
 \boxed{
 q_\mu=c=\bar c=B=0,
 \qquad E_\mu,A^\dagger,a_5,J_c\ \hbox{free}.}                  \tag{8}
\]

It is Lagrangian and invariant under (5).  Eliminating `B` turns `B=0` into
the gauge-fixing/codifferential Neumann condition on `A_5`.  Thus (8) is the
standard relative complex:

\[
 A_\mu:D,\qquad A_5:N,\qquad c,\bar c:D,                       \tag{9}
\]

with the usual operator-domain qualification on the Neumann label.  This is
the sector in which the literal Gate-758 projector already has a full
coefficient-free lift.

## 5. Literal shared Gate-758 no-go

For the shared unbroken generator, Gate 758 requires

\[
 q_w=q_H,\qquad E_w+E_H=0,\qquad
 a_{5,w}=a_{5,H}=0.                                             \tag{10}
\]

Connection continuity requires the ghost trace to be common,

\[
 c_w=c_H .                                                      \tag{11}
\]

But `Qa_5=J_c`, with `J_{c,e}` the oriented normal derivative/conormal of
the edge ghost.  Preserving both last conditions in (10) requires

\[
 J_{c,w}=0,\qquad J_{c,H}=0.                                  \tag{12}
\]

Equations (11)-(12) are three independent linear conditions on the four
scalar boundary data

\[
 (c_w,c_H,J_{c,w},J_{c,H}).                                    \tag{13}
\]

A self-adjoint second-order scalar operator on two incident edges requires a
two-dimensional Lagrangian plane, hence exactly two independent conditions.
The plane (11)-(12) has dimension one: it is symmetric but non-maximal and
does not define a self-adjoint ghost Laplacian.

Replacing (12) by the single Kirchhoff condition

\[
 J_{c,w}+J_{c,H}=0                                             \tag{14}
\]

restores maximality, but then `Qa_5=J_c` forces `a_5` to admit the relative
`W` direction.  This is precisely the anti-Kirchhoff condition in (6), not
literal double Dirichlet.

Therefore no assignment of only the existing bulk ghost can simultaneously
retain all of:

1. a common junction gauge parameter;
2. two separate `A_5=0` conditions;
3. BRST invariance; and
4. a maximal self-adjoint ghost domain.

The alternative is an enlarged junction BFV sector with a boundary ghost,
constraint multipliers and a gauge-fixing fermion implementing diagonal
coisotropic reduction.  Gate 737 displays the kinds of canonical pairs but
does not construct this two-edge reduction.

## 6. Extending the Hermitian-`Z` shear

Let

\[
 G_Z={1\over2}\langle E,ZE\rangle,
 \qquad T_Z(q,E)=(q+ZE,E),                                     \tag{15}
\]

and let `T_Z` act trivially on the other three canonical pairs.  For
`Z=Z^dagger` it is symplectic.  If `Z` is an intertwiner of the common
junction group,

\[
 QG_Z=0                                                        \tag{16}
\]

both at the Abelian principal level and for the full classical covariant
transformation `QE=[E,c_J]`.  Hence it commutes with `Q` and maps the repaired
full Lagrangian plane to

\[
 P_W(q+ZE)=0,\quad P_UE=0,
\quad c,\bar c,B\in U,
\quad A^\dagger,a_5,J_c\in W .                                \tag{17}
\]

For the broken sector, (8) becomes

\[
 q+ZE=0,\qquad c=\bar c=B=0,                                 \tag{18}
\]

with the conjugate coordinates free.  Equations (17)-(18) are
maximal-isotropic and BRST invariant.  No new continuous parameter has been
introduced: the shear uses the already serialized `Z`.

This is an **active** change of the raw connection/`A_5` domain.  If `Q=q+ZE`
is called the junction connection, every junction matter and gauge-fixing
coupling must use `Q`.  That replacement is not present in Gate 758.

## 7. Determinant and cancellation test

### 7.1 What does cancel

On the flat Wilson background, a BRST-exact gauge fluctuation is

\[
 a=Dc,\qquad F(a)=D^2c=[\bar F,c]=0 .                          \tag{19}
\]

Therefore `G_Z` and `T_Z` act trivially on every exact mode.  On the repaired
Hodge domains,

\[
 \Delta_1D=D\Delta_0,                                         \tag{20}
\]

and `D` maps the scalar ghost domain into the exact one-form domain.  The
nonzero Kirchhoff scalar and anti-Kirchhoff one-form spectra agree on this
two-edge tree; the analogous Dirichlet/Neumann derivative pairing holds for
the broken interval.

Consequently the shear does not disturb the formal nonzero BRST-exact mode
pairing.  With the Gate-690 `xi=1` weights and exact `B` Schur normalization,
the same longitudinal/ghost cancellation step can be performed on the
spectral core.  The constant unbroken ghost is retained as the residual
four-dimensional gauge-group volume; a genuine Wilson-`A_5` zero mode in a
broken `NN` sector is physical and is not cancelled.

### 7.2 What does not cancel or follow automatically

The complete `A_5` plus four-dimensional-longitudinal block is larger than
the BRST-exact image.  It also contains a coexact, gauge-invariant combination
whose boundary value enters `E=F_{5mu}`.  The shear changes that combination,
so it must remain in the physical gauge response.  Algebraic BRST closure
does not justify deleting it or retaining Gate 761's bare universal `3/2`
multiplier without recomputation.

A one-edge broken-sector subtest makes the gap explicit.  Keep the old
`A_5`, ghost and `B` choices, shear only `(q,E)`, and set `A_5=0` inside the
longitudinal bosonic block.  With a far Neumann endpoint, a mode on an edge of
length `ell` obeys, up to the fixed outward-sign convention,

\[
 \sigma(J)+z\,\partial_n\sigma(J)=0,
 \qquad \partial_n\sigma(\ell)=0,
\]

and hence

\[
 \rho_{\sigma,z}(k)=\cos(k\ell)+zk\sin(k\ell).                 \tag{21}
\]

The unchanged Dirichlet/Neumann ghost has

\[
 \rho_c(k)=\cos(k\ell).                                       \tag{22}
\]

They disagree for `z!=0`.  The `B` Schur factor inherited from Gate 690 is
ultralocal and cannot cancel the `k`-dependent difference.  This does not
contradict the exact-mode result: the pure gauge combination has `E=0` and
still pairs, while (21) detects an additional coexact/gauge-fixing channel.
For a complete cancellation claim one must derive, rather than assume, an
identity of the form

\[
 \rho_{\sigma,A_5,B;Z}=C_Z\,\rho_{c;Z}^{\,2}                  \tag{23}
\]

on the nonzero unphysical sector, while retaining the physical coexact
response separately.

The existing gates do not yet provide:

1. the coupled coexact scalar transfer/DtN determinant for (17)-(18);
2. a strong-ellipticity and positivity proof for the full momentum-dependent
   oblique boundary symbol;
3. the retained-`B` boundary Schur calculation on the graph rather than the
   boundaryless Gate-690 benchmark;
4. zero-mode quotient, fixed-source cap, common `theta/0` regulator and
   subtraction for this new domain; or
5. a non-Abelian quantum-master/Ward proof including localized anomalies.

Thus the **BRST-exact cancellation passes conditionally**, while the complete
quartet determinant remains not evaluated.

## 8. Microscopic locality and the Higgs firewall

The strict point shear stays inside Gate 758's microscopic-local support
category.  It couples only the two traces evaluated at the same point `J`:

\[
 G_Z={1\over2}\langle E(J),ZE(J)\rangle .                      \tag{24}
\]

It introduces no finite collar, no path-ordered transporter, no field with
support on both edge interiors and no primitive operator joining the two far
endpoints.  The graph-Hodge repair is likewise a point-domain choice.  Thus
neither construction reopens the locality channel which the Wilson-transport
collar reopens in
`audits/GATE761A_GAUGE_NORMAL_COLLAR_LIMIT_AUDIT.md:203-238`.

Accordingly, the shear does **not by itself** invalidate the Gate-758
positive-power-`w` Higgs firewall.  The precise status is conditional:

- `gates/700-799/TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:336-370`
  shows that local high-edge loops may generate powers of `w` in vacuum
  energy or local gauge/kinetic coefficients, but those terms are blind to
  the flat long-edge holonomy and cancel in the `theta-0` subtraction;
- the normal `Z` coefficients are allowed local coefficients and may run or
  receive short-edge matching corrections.  Such running is not itself a
  Wilson-Higgs mass and logarithmic `w` dependence is allowed;
- after solving the short edge, the relevant object is its DtN/reflection
  response, not the raw coefficient.  Under positivity and a uniform gap,
  `TWO_DOMAIN_BOUNDARY_DYNAMICS_GATE_v94.md:372-428` shows that a short
  Neumann stub decouples while a large Dirichlet-like response saturates to a
  wall, giving inverse-`wL` or exponential corrections rather than a mass
  proportional to `w`.

This distinguishes two statements which must not be conflated:

\[
 \begin{array}{ll}
 \textbf{local RG/matching:}& Z(\mu)\text{ and other local coefficients may run;}\\
 \textbf{matched spectral response:}& R_J(p,w)\text{ must remain contractive,
 pole-free and saturating.}
 \end{array}                                                    \tag{25}
\]

The point shear preserves the first two locality premises of the firewall,
whereas the finite Wilson-transport collar changes them.  But the present
audit has not proved the remaining premises: the full BFV domain,
strong ellipticity, positive kinetic Schur complement and absence of a
`w`-dependent light pole are still open.  Therefore the correct verdict is

\[
 \boxed{\text{no new positive-power-}w\text{ channel from support;}
 \quad\text{firewall remains conditional, not upgraded to proved}.} \tag{26}
\]

## 9. Precise missing datum

The first missing datum is now discrete and exact.  Register one of:

### Route H: graph-Hodge successor

Replace the two shared-junction `A_5=D,D` entries by the weighted
anti-Kirchhoff/co-continuity plane (6), declare the full gauge-fixing fermion,
and couple junction fields to the shifted connection `Q=q+ZE`.

### Route J: literal-projector junction BFV extension

Keep `A_{5,w}=A_{5,H}=0`, but add the boundary ghost/antighost/auxiliary
canonical pairs and constraint action which implement the diagonal junction
gauge group as a BFV coisotropic reduction.  Prove that the resulting
extended plane is maximal and integrate the extra quartet.

Neither route introduces a fitted Wilson coefficient.  They are
inequivalent structural completions, and current metric-bundle data select
neither one.

Only after that choice should the coexact `2x2` scalar transfer problem and
its determinant be computed.

## 10. Machine-readable certificate

```json
{
  "schema": "gate761a-full-bfv-canonical-shear-lift-audit-v1",
  "decision": "761A-LITERAL-GATE758-BFV-LIFT-NO-GRAPH-HODGE-SUCCESSOR-CONDITIONAL",
  "representative_unbroken_shared": {
    "literal_gate758_projector_BRST_maximal": false,
    "failure": "c_w=c_H plus Jc_w=Jc_H=0 gives three conditions on two-edge scalar boundary data",
    "graph_hodge_successor_lagrangian": true,
    "required_A5_trace_plane": "anti-Kirchhoff"
  },
  "representative_broken_degree_one": {
    "literal_gate758_relative_complex": true,
    "conditions": "q=c=cbar=B=0; conjugates free"
  },
  "canonical_shear": {
    "formula": "T_Z(q,E)=(q+ZE,E)",
    "symplectic": true,
    "BRST_closed_if": "Z=Z^dagger and Z intertwines the common H action",
    "adds_continuous_coefficient": false
  },
  "self_adjoint_successor_plane": true,
  "exact_nonzero_BRST_pairing_preserved": true,
  "whole_longitudinal_A5_ghost_B_cancellation_proved": false,
  "full_coexact_quartet_determinant_computed": false,
  "strong_ellipticity_proved": false,
  "strict_point_support_category_preserved": true,
  "finite_collar_or_Wilson_transporter_added": false,
  "new_positive_power_w_channel_from_support": false,
  "higgs_firewall_status": "conditional on positivity, gap, full BFV Ward identity and no w-dependent light pole",
  "local_Z_coefficients_may_run": true,
  "short_edge_response_saturation_proved_for_this_full_operator": false,
  "literal_gate758_full_lift": false,
  "successor_full_engine_ready": false,
  "precise_missing_choice": [
    "replace shared A5 double-Dirichlet by graph-Hodge anti-Kirchhoff plane",
    "or add an explicit junction BFV coisotropic-reduction sector"
  ],
  "gate761a_outcome": "not_evaluable"
}
```

## 11. Final verdict

The full-BFV attempt has located the obstruction more precisely than
“ghost domain missing.”  The literal shared Gate-758 projector is incompatible
with a maximal common-ghost domain before any `Z` coefficient is considered.
The broken sector is sound, and a unique minimal graph-Hodge shared-sector
repair exists without fitting a number.  The `Z` shear then extends
canonically and leaves all BRST-exact modes unsheared.

This is not yet a pass for Card A because adopting that repair changes the
frozen `A_5` junction domain, while retaining the frozen domain requires a new
junction BFV sector.  Either way, the remaining coexact scalar determinant
and ellipticity test must be done explicitly.  The present hard outcome is
therefore:

\[
 \boxed{\text{literal lift NO; coefficient-free successor CONDITIONAL;
 full engine NOT EVALUABLE}.}
\]
