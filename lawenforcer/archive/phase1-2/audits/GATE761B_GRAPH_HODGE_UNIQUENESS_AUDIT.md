# Gate 761B graph-Hodge uniqueness audit

Date: 2026-09-01  
Status: **conditional PASS inside the two-edge successor**  
Canonical files changed: none  
Decision code: `761B-B1-CONDITIONAL-PASS-GRAPH-ASSUMPTION-NOT-DERIVED`

## 1. Verdict

Once the successor is assumed to have a local two-edge graph junction, a
single common junction gauge transformation, no new local dimensionful
boundary coefficient, and a de Rham/BRST complex, the scalar ghost domain is
the Kirchhoff domain and its one-form partner is the anti-Kirchhoff domain,
up to a fixed change of edge basis.  The Card boundary-normal matrix then acts
by the already derived canonical shear; it does not create another choice of
bare graph domain.

This is a uniqueness result **within those assumptions**.  It does not show
that the original metric bundle forces a graph factorization or a Wentzell
realization.

## 2. Boundary-data classification

Work in the conormal-normalized two-edge boundary space.  Let `U` be the
one-dimensional line selected by the common junction gauge embedding and let
`W=U^perp`.  For a scalar ghost `c`, common gauge continuity requires

\[
 P_W\gamma c=0.                                                \tag{1}
\]

The Green form for the graph Laplacian is

\[
 \omega((c,n),(\widetilde c,\widetilde n))
 =\langle n,\widetilde c\rangle-
  \langle c,\widetilde n\rangle,
 \qquad n=\partial_\nu c.                                     \tag{2}
\]

Every local self-adjoint completion of (1) has the form

\[
 P_Un=S\,P_U\gamma c,\qquad S=S^\dagger\text{ on }U.          \tag{3}
\]

Equation (3) is the standard Lagrangian-plane classification: after the value
line has been fixed to `U`, the only remaining freedom is a self-adjoint Robin
map on that same line.  Gauge covariance makes `S` an intertwiner.  For each
simple gauge factor it is therefore a real scalar (with the analogous
Hermitian block on repeated Abelian factors).

Any nonzero finite `S` is a new local inverse-length coefficient.  It cannot
be manufactured from the remote edge lengths without violating the declared
locality of the junction rule, and it is absent from the frozen Card ledger.
The no-new-coefficient condition therefore sets

\[
 S=0,\qquad \gamma c\in U,\quad \partial_\nu c\in W,           \tag{4}
\]

which is precisely the weighted Kirchhoff domain.  The Dirichlet endpoint of
the Robin family is excluded because it removes the common junction gauge
parameter rather than realizing it.

Thus no inequivalent coefficient-free scalar domain survives the stated
requirements.

## 3. Hodge/BRST partner

For a scalar eigenmode in (4), its exact one-form has normal component
`a=dc`.  At the junction,

\[
 \gamma a=\partial_\nu c\in W,
 \qquad
 \partial_\nu a\propto\gamma c\in U,                           \tag{5}
\]

where the second relation follows from the bulk eigenvalue equation.  Hence
the unique local one-form domain compatible with `d`, its adjoint and the
nonzero spectral pairing is

\[
 \gamma a\in W,\qquad \partial_\nu a\in U,                    \tag{6}
\]

the anti-Kirchhoff domain.  Equations (4) and (6) give the exact
ghost/exact-one-form pairing used in the Route-H principal audit.  The
constant `q=0` ghost is not included in that determinant pairing; it is the
residual four-dimensional gauge volume and must be quotiented separately.

## 4. Existing Card shear

The Hermitian Card matrix `Z` acts through the symplectic transformation

\[
 Q=q+ZE.                                                       \tag{7}
\]

Pulling (4)-(6) through this fixed shear preserves maximal isotropy and BRST
closure.  Its compression `C=P_W ZP_W|_W` produces the physical coexact
Wentzell factor found previously.  Because `Z` is already in the boundary
ledger, this step introduces no Robin parameter `S` and no second scalar.

## 5. What would falsify the result

The uniqueness claim fails, or becomes a larger classification problem, if
any of the following is admitted:

1. independent gauge transformations on the two edge endpoints;
2. a new local Robin matrix `S`;
3. a nonlocal junction rule allowed to use the full edge lengths;
4. extra boundary fields; or
5. a boundary complex not related to the graph de Rham differential.

Those are possible successor theories, but selecting among them from the
Higgs minimum would be fitting the domain.  They are not part of Route H.

## 6. Scope decision

Decision step B1 is therefore closed conditionally:

```text
two-edge graph + common junction gauge group + locality
+ no new coefficient + de Rham/BRST compatibility
    => Kirchhoff/anti-Kirchhoff, uniquely up to edge basis.
```

The parent metric-bundle programme has not yet derived the premise “the UV
completion is this two-edge graph.”  That derivational gap remains explicit.

## References

- V. Kostrykin and R. Schrader, [*Kirchhoff's Rule for Quantum
  Wires*](https://arxiv.org/abs/math-ph/9806013), for the Hermitian-symplectic
  classification of self-adjoint metric-graph Laplacians.
- P. Kurasov and J. Rohleder, [*Laplacians on bipartite metric
  graphs*](https://arxiv.org/abs/1907.00791), for the standard/Kirchhoff and
  anti-standard/anti-Kirchhoff positive-spectrum relation used by the
  two-edge tree pairing.
