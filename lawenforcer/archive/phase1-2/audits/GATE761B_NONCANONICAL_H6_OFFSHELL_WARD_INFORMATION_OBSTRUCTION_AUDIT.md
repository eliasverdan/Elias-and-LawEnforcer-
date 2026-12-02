# Gate 761B renormalized-H6 off-shell Ward and information obstruction audit

Date: 2026-09-01  
Status: **noncanonical executable obstruction; classical residue floor retained; renormalized H6 not derivable from the current data**  
Canonical/frozen files changed: none  
Decision code: `761B-H6-PROMOTION-NOT-LICENSED__CONSTANT-HOLONOMY-DATA-NONIDENTIFYING__NAIVE-NONABELIAN-HODGE-PROMOTION-FAILS-OFF-SHELL`

## 1. Hard result

The present Route-H data do **not** suffice to promote

\[
 \zeta_H^{\rm tree}(W)\ge 2
\]

to the renormalized BRST/Ward hypothesis H6.  The classical lower bound is
unchanged and remains valid.  The obstruction is that the quantum quantity
required by H6 has not yet been defined or sampled by the current determinant
engine.

H6 is the coefficient of the external four-momentum term in the physical
Wilson-Higgs two-point function.  Schematically,

\[
 \Gamma^{(2)}_{HH}(p;\theta,W)
 =\Gamma^{(2)}_{HH}(0;\theta,W)
  +{\zeta_H(W)\over L^2}p^2+O(p^4).                         \tag{1}
\]

The existing free-flat certificates use a constant Wilson angle and a
diagonal loop momentum `q`.  They control the constant-background determinant
and its ultraviolet and infrared radial ends.  They do not insert an external
momentum into the Higgs two-point function and do not define the operator on a
slowly varying `theta(x)` background.  Consequently they contain no data from
which the slope in (1) can be reconstructed.

The executable certificate supplies two independent checks:

1. the exact free-flat Hodge/Ward intertwining does not survive a naive
   `d -> D_A` promotion on a generic off-shell non-Abelian background; and
2. constant-holonomy data are mathematically unable to distinguish a uniform
   positive residue from a positive residue which tends to zero with `W`.

This is a precise missing-data result, not evidence that the physical residue
actually collapses.  No collapsing completion is adopted, no coefficient is
fitted, and no observed electroweak datum is used.

| target | verdict |
|---|---|
| classical physical-`F_(mu5)` lower bound | **PASS**, `zeta_H^tree>=2` |
| local Wilson-mass counterterm exclusion | **RETAINED only as the conditional common-transport heat theorem; its complete operator/domain hypotheses remain open** |
| free-flat finite-cutoff Hodge/Ward pairing | **PASS and retained** |
| naive non-Abelian covariantization of that pairing | **FAIL off shell** |
| external-momentum Higgs two-point slope | **ABSENT from the current operator data** |
| full renormalized H6 | **NOT DERIVABLE / OPEN** |
| Gate 761B re-entry | **NOT LICENSED** |

## 2. Why the free Ward identity is not the missing quantum theorem

In Euclidean background Feynman gauge, use the standard quadratic operators

\[
 \Delta_0=-D_\rho D_\rho,
 \qquad
 (\Delta_1)_{\mu\nu}
 =-D_\rho D_\rho\,\delta_{\mu\nu}-2\,\operatorname{ad}F_{\mu\nu}. \tag{2}
\]

Their exact intertwining is

\[
 (\Delta_1D-D\Delta_0)_\mu
 =\operatorname{ad}(D_\nu F_{\mu\nu}).                       \tag{3}
\]

Thus the **bulk differential intertwiner** used by the free-flat regulator is
recovered on a flat background and its bulk residual vanishes on a
Yang--Mills on-shell background.  A positive-spectrum pairing additionally
requires compatible graph and boundary domains, even on shell.  Equation
(3) is not the full off-shell Slavnov--Taylor identity for a background
effective action, and the certificate neither tests nor falsifies that
functional identity.  A varying Wilson field used to measure (1) is off shell
during the derivative expansion; the right-hand side of (3) is of the same
derivative order as the desired `p^2` coefficient and therefore prevents the
free-flat intertwiner from being promoted by relabelling alone.

The certificate realizes (2)--(3) with exact finite adjoint `SU(2)` matrices.
For a commuting flat background it obtains

```text
||Delta_1 D - D Delta_0||_F = 0
```

while the preregistered noncommuting off-shell witness gives

```text
||Delta_1 D - D Delta_0||_F = 2
||ad(D_nu F_mu_nu)||_F      = 2
identity error              = 0
```

Including the curvature term in `Delta_1` is therefore necessary but not
sufficient.  The successor calculation needs the curvature-complete vector
operator, ghosts, antighosts and retained `B` field at the same cutoff, inside
a BRST-complete construction in which the full Slavnov--Taylor/Nielsen
functional identities are explicitly verified.  Equation (3) by itself does
not prescribe a source insertion into the physical Hessian.  The old flat
Hodge pairing cannot simply be relabelled as the full identity.

The `SU(2)` witness is a generic bulk algebra counterexample to a universal
naive covariantization.  It is not a calculation of the actual Route-H
Wilson graph, its boundary conditions or its regulator.

This does not invalidate any earlier free-flat result.  It specifies exactly
where its scope ends.

## 3. Constant holonomy cannot determine a kinetic coefficient

The information obstruction can be seen without assuming any loop model.
On an eight-site periodic four-dimensional test cycle define

\[
 S_\zeta[\theta]
 =\zeta(W)\sum_x\left[1-
 \cos(\theta_{x+1}-\theta_x)\right].                         \tag{4}
\]

This functional is positive for `zeta(W)>0`, invariant under every integer
`2 pi` shift, and has the small-gradient Hessian `zeta` times the cycle
Laplacian.  It vanishes identically on every constant holonomy, for every
value of `zeta`.  Therefore a determinant evaluated only on constant
`theta` cannot see it.

The certificate compares two logical extensions of exactly the same
constant-background data:

\[
 \zeta_{\rm floor}(W)=2,
 \qquad
 \zeta_{\rm collapse}(W)=2{W_0\over W},
 \qquad W_0=2\pi .                                           \tag{5}
\]

Both are positive at every finite `W`, both equal the certified classical
value at the base point, both obey the same large-shift symmetry, and both
give exactly zero for (4) on every constant background.  Here they are
hypothetical **total renormalized** residues, not alternative tree actions.
Relative to the retained tree value two, the collapsing witness corresponds
to the finite correction

\[
 \delta\zeta(W)=2{W_0\over W}-2.                            \tag{6}
\]

The first satisfies H6; the second has infimum zero and does not.  The
numerical checks find zero constant-background discrepancy and zero
`2 pi`-shift discrepancy.  On the fixed sequence through `W=256 W_0`, the
second total residue reaches `0.0078125`.

Equation (5) is a **non-identifiability witness only**.  It is deliberately
not proposed as a natural or realizable UV loop completion.  Its role is to
prove that the constant-background spectrum and periodicity do not logically
select the renormalized derivative coefficient, even when the tree floor is
retained and the separate local mass firewall is granted under its
common-transport hypotheses.  A claim that large quantum corrections cannot
cancel the tree floor requires a new theorem or a controlled expansion; it
cannot be read out of the current constant-Wilson determinant.

The witness may be understood as a hypothetical finite nonlocal holonomy
kinetic correction added to the unchanged local bulk coordinate `k_H=1`.
The resulting total derivative functional vanishes on every background used
by the present potential certificates.  The current data neither require nor
exclude such a correction; the certificate does not show that a physical UV
completion generates it.

## 4. What the residual ledger does and does not close

The q=0 residual certificate already establishes the hard algebraic part:

- `(h0,h1)=(9,1)` on generic strata and `(12,4)` on enhancement strata;
- exact/ghost positive spectra are paired on one finite cochain regulator;
- the retained-`B`, `xi` and `mu_B` factors cancel as registered; and
- the rank-changing triplet has orbit-Jacobian shape
  `C |sin(theta)|^3`.

Those facts prevent an inconsistent angle-by-angle deletion of zero modes.
They do not produce the scalar residual pushforward.  The absolute relation
between continuum field measure, the faithful stabilizer Haar measure and
the Wilson-Higgs collective-coordinate measure is still unspecified.  This
missing scalar blocks a complete common determinant prescription through the
enhancement strata.  It is a separate obstruction from the missing `p^2`
slope, and solving it alone would not establish H6.

## 5. Minimum next executable pilot

The smallest useful successor is not another constant-angle determinant.  It
is one derivative-background calculation in a single electroweak
representation:

1. put `theta(x)=theta_0+epsilon cos(k x)` on a finite four-dimensional cycle
   while retaining the existing fifth-direction graph regulator;
2. assemble the curvature-complete background-field vector Hessian together
   with ghost, antighost and retained `B` from one action and one cutoff;
3. formulate the BRST-complete source/antifield sector needed to state the
   full off-shell Slavnov--Taylor/Nielsen identities, and verify those
   identities and finite-cutoff gauge-parameter control through order
   `epsilon^2 k^2`;
4. extract
   `2[Gamma(epsilon,k)-Gamma(0)]/(epsilon^2 k^2)` and take the four-dimensional
   momentum and fifth-direction refinement limits in the declared order;
5. attach the already-known residual ranks using one explicit
   Haar/collective-coordinate pushforward; and
6. only then test a lower bound uniform in the registered `W` family.

This pilot introduces no new physical coefficient.  It computes the one
quantity absent from all present constant-background data.  If the finite
cutoff Slavnov check fails, the regulator is rejected before any Higgs number
is extracted.  If it passes, the result is still only a one-representation
pilot until every gauge and fermion block and the continuum subtraction share
the same construction.

## 6. Scope and reproducibility

Executable files:

- `GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_CERTIFICATE.py`
- `GATE761B_NONCANONICAL_H6_OFFSHELL_WARD_INFORMATION_OBSTRUCTION_RESULT.json`

The certificate binds itself to the current Card, large-`W` family, common
heat-regulator audit, tree-residue certificate, free-flat BFV lattice and
continuum certificates, q=0 residual ledger and H1--H6 theorem.  It also
checks their explicit scope markers, so it fails if those upstream artifacts
are later promoted without updating this audit.

No canonical or frozen file is changed.  No full loop correction, Wilson
minimum, Higgs mass or electroweak scale is computed.  Gate 761B remains
closed.
