# APS-domain trivialization for the transported Wick promotion

## 1. Promotion question

Theorem 22.16 assumes that the off-vacuum family `A_tau` has a fixed APS graph
domain.  The existing analytic atlas proves that the tangential APS operator
has a fixed **principal symbol** and allows finite-window spectral-flow
crossings.  These statements do not imply a fixed APS spectral projector.

For a tangential self-adjoint operator `B_tau`, the exact APS projector is

```text
Pi_tau = 1_[0,infinity)(B_tau).
```

The domain is determined by `Pi_tau`, not merely by the principal symbol of
`B_tau`.

## 2. Crossing obstruction

The finite model

```text
B_tau = diag(-2,tau,3/2)
```

changes only a lower-order eigenvalue channel.  Nevertheless, as `tau` crosses
zero, the APS rank changes from one to two and

```text
||Pi_(0+) - Pi_(0-)|| = 1.
```

No invertible operator can intertwine projections of different rank.  Thus an
exact APS family through such a crossing is not a fixed-domain type-(A) family.
Pairing the spectral flow in a determinant ledger does not by itself remove
this analytic domain jump.

## 3. Kato trivialization on a gapped patch

Suppose `0` stays uniformly outside `spec(B_tau)` on a parameter patch.  Then
`Pi_tau` varies continuously (holomorphically for a holomorphic family), and
after shrinking the patch one has

```text
||Pi_tau-Pi_0|| < 1.
```

Set

```text
W_tau = Pi_tau Pi_0 + (1-Pi_tau)(1-Pi_0),
U_tau = W_tau (W_tau^* W_tau)^(-1/2).
```

For orthogonal APS projections, `U_tau` is unitary and

```text
U_tau Pi_0 U_tau^* = Pi_tau.
```

It transports both the forbidden and allowed boundary subspaces.  Locally one
can write `U_tau=exp(K_tau)` and extend it through a product collar by
`V_tau=exp(chi(r)K_tau)`, with `chi=1` at the boundary and `chi=0` in the
interior.  Then

```text
Atilde_tau = V_tau^(-1) A_tau V_tau
```

acts on the fixed reference APS domain.  Order-zero conjugation preserves the
order-two principal symbol; collar commutators are lower order.  Uniform
parameter-ellipticity and the common cut therefore transfer with constants
multiplied by the condition numbers of `V_tau`.

The transported density is unchanged:

```text
Tr Atilde_tau^(1/2-z) = Tr A_tau^(1/2-z).
```

Hence Theorem 22.16 applies patchwise wherever a uniform tangential gap exists.

## 4. Crossing resolution

There are two honest ways to pass a boundary zero crossing.

### 4.1 Isolate the crossing packet

Enclose the finitely many crossing modes in a Riesz projection `E_cross` and
apply the Kato trivialization to its complement.  The complementary APS
projection has constant rank and a uniform gap.  The finite packet is carried
separately in the determinant line and in the transported complex-power trace.
If the bulk spatial operator retains its mass gap, this finite contribution is
analytic even though the exact APS assignment jumps.

### 4.2 Choose a spectral section

Replace the exact sign projector by a continuous spectral section that assigns
the crossing packet consistently.  It differs from exact APS by finite rank.
For a global family, existence of a spectral section is controlled by the
family analytic index; the programme's paired spectral-flow ledger is relevant
but must be promoted to this index statement rather than used as a synonym for
it.

Either choice changes the exact analytic object and must be stated explicitly.

## 5. Full-bundle hypothesis ledger

| Theorem 22.16 input | Current evidence | Status |
|---|---|---|
| A concrete compact thirteen-dimensional spatial Hilbert bundle and `A_tau` | Vacuum product/counting law; conformal compactification and spin multiplicity not fixed | **Open** |
| Order-two scalar principal symbol and lower-order `Q_1,Q_0` | Manuscript atlas; scripts 202/206 | **Established locally/conditionally** |
| Fixed APS graph domain | Only fixed principal boundary symbol; crossings explicitly allowed | **Not established; script 217 supplies patchwise repair** |
| Common cut and invertibility over the full tower | Script 207 finite/model atlas; abstract Theorem 22.16 | **Not yet promoted** |
| Uniform APS trace-norm complex-power calculus | General sectorial APS theory plus abstract proof | **Conditional on the preceding geometric inputs** |
| Thirteen-dimensional Weyl summability | Scripts 210--212 | **Established symbolically; coefficient normalization open** |

The existing four-dimensional determinant-active BV atlas and the
thirteen-dimensional compactified spatial GHP family are related, but they are
not the same operator family.  The former cannot be cited by itself as a proof
of every full-bundle input in the table.

## 6. Corrected promotion theorem

The transported Wick theorem promotes to the actual full bundle if:

1. the compactified spatial Hilbert bundle and conformal realization are fixed;
2. the full `A_tau` family has the displayed product/APS realization;
3. its boundary family is covered by uniformly gapped Kato patches, with every
   crossing treated by a declared finite packet or spectral section;
4. the collar intertwiners are uniformly bounded on the required Sobolev graph
   spaces;
5. the quotient spatial operator has a uniform positive gap and common cut;
6. the parameter-dependent APS resolvent expansion is uniform in trace norm.

Under these conditions, domain conjugation reduces the family to Theorem
22.16 without changing the transported trace or residues.

## 7. Pathwise calculation completed by sc.218

Script 218 proves that the spectral-section family-index obstruction vanishes
on every individual Wick path because its base is `[0,1]` and
`K^1([0,1])=0`.  For invertible endpoints the exact defect is

```text
sf(B_tau) = ind(P_0,Pi_0) - ind(P_1,Pi_1).
```

Thus exact APS can be matched at both endpoints iff the spectral flow is zero.
The primitive E6 determinant-active family passes this test by its established
charge-conjugation pairing.  The immediate remaining full-bundle calculation
is narrower:

- identify the missing conformal/fibre-spin blocks of `B_tau`;
- compute their crossing forms and residual spectral flow;
- compare the spectral-section and exact-APS bulk problems by relative
  boundary calculus;
- construct the collar extension and bound its Sobolev condition numbers.

This cannot be completed numerically until the conformal compactification and
actual boundary operator have been specified.

## 8. Verification

`scripts/217_aps_domain_trivialization.py` checks the projector jump, Kato polar
unitary, boundary-subspace transport, similarity invariance of complex powers,
and the two crossing resolutions.
`scripts/218_pathwise_spectral_section.py` checks the path obstruction,
endpoint-defect identity, charge-conjugate cancellation, and explicit
trivializing perturbations.

Script 219 subsequently computes the bulk normal tower carried by one boundary
flip.  Its exact product-collar quotient is `a+m coth(m ell)` and has relative
heat constant `1/2`.  Opposite conjugation-matched flips cancel this full
correction; unmatched blocks require a normalized relative
Dirichlet-to-Neumann determinant.  See
`SEVEN_SEVEN_COLLAR_DETERMINANT_CORRECTION_v94.md`.
