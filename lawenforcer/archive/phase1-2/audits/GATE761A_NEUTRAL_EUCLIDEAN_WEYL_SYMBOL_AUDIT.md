# Gate 761A neutral Euclidean Weyl-symbol audit

**Status:** `761A-NEUTRAL-FROZEN-SYMBOL-REJECTED`

**Scope:** no-fit audit of the spin/Real convention used by the provisional
neutral Nambu response.  This audit does not change the frozen protocol or
engine, and it does not select or retune any Card-A coefficient.

## 1. Verdict

The frozen neutral magnitude engine is algebraically consistent with its own
declared convention, but that convention fails the smallest free massive
Euclidean Majorana anchor.

The failure is a missing **relative Spin/Real phase**.  The protocol replaces
the signed, complex Euclidean Weyl symbol by two identical positive
singular-value sheets,

\[
 K_{\rm spin}=\mathbf 1_2\otimes K(|p|).
\]

but leaves both Majorana pairing blocks with the same displayed sign.  A
singular-value change of spin frame must also be applied by congruence to the
pairing blocks.  Keeping the transformed kinetic sheet while leaving the
pairing convention untransformed forgets the relative phase/sign that
distinguishes a gapped Euclidean denominator from a spurious real-axis zero.

Therefore the off-grid zeros found in the frozen synthetic Card A cannot be
used to reject its Majorana coefficients.  They are, first of all, diagnostics
of an underived relation between the Weyl, hole and Majorana conventions.

Gate 761 remains closed: the correct full-spin neutral response has not yet
been constructed or tested.

## 2. Frozen provenance

The audited inputs are:

| Input | SHA-256 |
|---|---|
| `workplans/GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_PROTOCOL_v1.md` | `a7a3e974f4276d39dac8bcb9133b8a75ea5865d0815ebcc168cfa46553b356f2` |
| `audits/GATE761A_NEUTRAL_REAL_MAP_MAGNITUDE_ENGINE.py` | `c72769098c2fb79df2f0f80863675145b3e726af036c640910cd5eef649b05ab` |
| `audits/GATE761A_QZERO_NEUTRAL_NAMBU_RESPONSE_DERIVATION.md` | `b89bbf1acc420cf04210a2c7db64bb14f0b45bc8b636fc23d8687c2a29f43939` |
| `audits/GATE761A_FULL_FERMION_SCHUR_DERIVATION.md` | `8cf0af1ed386a0627773c2f51d4d4ed6a223d3f61ed09505056886052973918a` |

The independent executable check is
`audits/GATE761A_NEUTRAL_EUCLIDEAN_WEYL_SYMBOL_PROBE.py`.

## 3. The decisive one-channel identity

For one left-handed Weyl channel with complex Majorana mass `m`, use the fixed
Nambu order `(particle spin 1, particle spin 2, hole spin 1, hole spin 2)` and

\[
 \epsilon=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\qquad
 \mathcal A_s(K,m)=
 \begin{pmatrix}
   m\epsilon&-K^T\\
   K&s\,m^*\epsilon^*
 \end{pmatrix}.
\]

Here `s=+1` is the frozen lower-pairing convention and `s=-1` is the sign
obtained in the native fixed Grassmann order when conjugation reverses the two
odd factors.  Direct evaluation gives

\[
 \boxed{\operatorname{Pf}\mathcal A_s=s|m|^2-\det K.}
\tag{1}
\]

The frozen positive singular-value duplication uses `K=p I_2`, so

\[
 \operatorname{Pf}\mathcal A_{\rm sv}=|m|^2-p^2.
\tag{2}
\]

It has a zero at the positive Euclidean momentum `p=|m|`.

There are two equivalent ways to retain the missing relative phase.  In the
repository's native `p=(0,0,0,p)` Weyl frame,
`i bar-sigma_E dot p=p I_2`; the conjugate pairing has `s=-1`, and

\[
 \operatorname{Pf}\mathcal A_{\rm native}=-(|m|^2+p^2).
\tag{3}
\]

Equivalently, the hole-spin congruence
`R=diag(I_2,i I_2)` sends the native matrix to a canonical frame with
`K=i p I_2` and `s=+1`.  Its Pfaffian is `|m|^2+p^2`; the overall sign changes
by `det R=-1`, as it must.  The executable probe verifies this congruence
exactly.

The invariant statement is therefore not that `K` alone must carry a
particular phase.  The kinetic and pairing blocks must be transported in one
common Spin/Real basis, and their relative phase must give the gapped factor
`p^2+|m|^2`.

## 4. Executable result

With `m=1`, the independent probe returns:

| `p` | frozen: `K=p I_2,s=+1` | native Weyl: `K=p I_2,s=-1` | congruent canonical: `K=i p I_2,s=+1` |
|---:|---:|---:|---:|
| 0.0 | 1.00 | -1.00 | 1.00 |
| 0.5 | 0.75 | -1.25 | 1.25 |
| 1.0 | **0.00** | -2.00 | 2.00 |
| 2.0 | -3.00 | -5.00 | 5.00 |

It also finds:

- `Pf(A)^2=det(A)` to numerical precision in all three representations;
- the native and canonical gapped matrices are exactly congruent;
- the canonical representative obeys `K(p)^dagger=K(-p)` exactly.

Thus antisymmetry, the Pfaffian identity and congruence covariance are not
enough to validate a physical Euclidean spin convention.  They can all pass
while the massive propagator has the wrong sign.

## 5. Where the relative phase was lost

The general fermion derivation starts from

\[
 \gamma_n\partial_n+i\slashed p_E+\mathsf M
\]

and states that local kinetic contacts contain the Euclidean Weyl symbol
schematically as `i slash(p) tensor Z`.  The charged domain map fixes the
explicit sigma basis and says that its positive singular-value/helicity frame
is only an evaluation frame for number-conserving determinant magnitudes.

The neutral derivation itself warns that the contact must not be replaced
blindly by `p R_J` before the two spin sheets and charge-conjugation map are
fixed, and explicitly notes that distinct `p` and `-p` blocks may be required.

The frozen magnitude protocol nevertheless declares two identical response
sheets while retaining `+epsilon* tensor M*` in the lower pairing block.  The
implementation uses

```text
kinetic_spin = kron(I_2, kinetic),   kinetic = p Z,
mixed_spin   = kron(I_2, mixed_response).
```

Thus the kinetic block is put in the positive evaluation frame but the
Majorana block is not transported through the matching Nambu congruence.  The
displayed `+epsilon* tensor M^dagger` in the earlier general Schur derivation
has the same unresolved issue: it is valid only if the kinetic/hole frame
carries the compensating phase.  The free anchor shows that the present pair
of choices cannot both be used at once.

This also explains why the previous bare and massless checks did not expose
the problem: without a Majorana mass, or after taking only a determinant
magnitude in a number-conserving sector, the lost sign can be squared away.

## 6. Interpretation of the observed Card-A zeros

The independent contour diagnostic found three high-momentum roots that are
essentially independent of the Wilson angle and supported entirely on the
high-edge conjugate singlet.  Removing the complete local Majorana matrix
removes those roots; removing the high--long bridge does not.

That pattern is exactly where the free anchor predicts relative-phase
artifacts: a same-channel Majorana mass is combined with positive real kinetic
sheets and an untransported conjugate pairing.  It is not evidence that the
Wilson-line electroweak mechanism fails, and it is not yet evidence that the
chosen Majorana eigenvalues are physically inadmissible.

## 7. Required no-fit repair

No coefficient may be adjusted in response to this audit.  The next neutral
protocol must instead be derived in this order:

1. start from the explicit Euclidean sigma basis and outward-normal signs
   already fixed by the charged domain map, and fix the corresponding
   five-dimensional charge-conjugation/Real lift;
2. fix the Grassmann order and derive the sign of the conjugate Majorana
   pairing before any helicity transformation;
3. derive the full-spin edge transfer and junction trace symbols at `p` and
   `-p`, transporting the kinetic and pairing blocks through the same
   congruence;
4. verify antisymmetry and the complete Real/reflection identity in that one
   basis;
5. require the free massive Dirac and Majorana anchors, including
   `p^2+|m|^2`, before loading Card-A matrices;
6. only then repeat chart-free congruence, family covariance, contour stability
   and eta/Pfaffian-orientation tests.

The frozen version-1 protocol remains useful as an algebraic unit test for the
all-left ledger and chart-free congruence.  It is not a physical neutral
spectral evaluator.

## 8. Programme consequence

This is a constructive no-fit result.  The neutral dynamics has not failed;
the attempted evaluator asked the wrong spin-resolved question.  Correcting
that question is a derivational task and introduces no new observable fit
parameter.

The broader two-domain programme therefore remains in its intended order:
derive a BRST-consistent minimal gauge boundary domain, derive the physical
neutral Spin/Real response, and only then integrate the Wilson-line potential.
The Wilson-line/metric-section origin of electroweak breaking is unchanged.

## 9. External consistency note

Euclidean Majorana reality is known to involve a nontrivial complex structure
and Euclidean-time reflection; it is not ordinary componentwise reality.  See
C. Wetterich, *Spinors in euclidean field theory, complex structures and
discrete symmetries*, <https://arxiv.org/abs/1002.3556>.  The present verdict,
however, follows directly from (1) and the repository's own declared
reflection identity.
