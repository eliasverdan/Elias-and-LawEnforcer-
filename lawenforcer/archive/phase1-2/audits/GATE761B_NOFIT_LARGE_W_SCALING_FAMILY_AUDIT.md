# Gate 761B no-fit large-`W` scaling-family audit

Date: 2026-09-01  
Status: **noncanonical successor coefficient trajectory; complete response,
regulator and Higgs residue not evaluated**  
Canonical/frozen files changed: none  
Decision code:
`761B-LARGE-W-COEFFICIENT-FAMILY-PASS__FULL-RESPONSE-AND-HIGGS-RESIDUE-NOT-EVALUABLE`

## 1. Hard result

The one-point synthetic Card now has one explicit no-fit continuation as the
short edge shrinks.  It is recorded in
`GATE761B_NOFIT_LARGE_W_SCALING_FAMILY.json`.

The continuation is deliberately minimal:

1. it recovers every serialized Card entry exactly at the base point;
2. it adds no numerical value or tunable knob and uses no observed datum,
   Wilson minimum or Higgs mass;
3. every power of the shrinking ratio is fixed in advance by a stated
   regularity principle: high-localized kinetic lengths follow `ell_w`, while
   canonically normalized cross-domain fermion couplings remain finite;
4. the high--high Majorana block is kept dimensionless relative to the short
   scale, so its canonical mass tracks the high scale; and
5. no finite collar, fitted counterterm or second scalar is introduced.

This closes the previously missing **coefficient-trajectory ledger**.  It
does not close the high-scale firewall for the complete Card.  The full
BFV/fermion response, common regulator, coherent zero-mode prescription and
positive Wilson-Higgs kinetic residue are still absent.  Consequently H2,
H3, H5 and H6 remain `NOT EVALUABLE`, Gate 761B remains closed, and no Higgs
mass or electroweak minimum is licensed.

## 2. Family and selection rule

Let

\[
 r={\ell_w\over L},\qquad
 W=wL={\pi L\over2\ell_w},\qquad
 r_0={1\over4},\qquad W_0=2\pi,
\]

and define

\[
 s(W)={r(W)\over r_0}={W_0\over W}.                         \tag{1}
\]

The long length `L`, matching scale `mu_star=1/L`, graph projectors, Wilson
cocharacter and generator/Gram convention are fixed.  Only
`ell_w=s ell_w,0` changes.

The selection rule is called **support-homogeneous short-edge collapse**.
Rewrite the high edge with the fixed coordinate `t=x/ell_w`.  Hold fixed its
dimensionless bulk couplings and mass profiles.  As an additional predeclared
regularity assumption, scale a high--high fermion kinetic contact with
`ell_w`, a high--long kinetic contact with `sqrt(ell_w L)`, and a long--long
contact with `L`.  Scale a raw high--long mass bridge so that its coefficient
between canonically normalized surviving boundary fields has a finite limit.
Keep the high--high dimensionless Majorana coefficient fixed so that its
canonical scale is `1/ell_w`.

Boundary support and engineering dimension do **not** by themselves force
the `s` and `sqrt(s)` prescriptions.  They specify which coefficients may be
related, but the relation is a path through a continuous coefficient space.
Its justification is regularity of the rescaled high action and finite
canonical cross coupling, not a theorem of the parent geometry.

This rule was fixed without examining a determinant or choosing among
families by their Higgs output.  It is a successor theory choice, not a
deduction from the metric-bundle parent.

## 3. Gauge consequences of the candidate trajectory

Write the stored bulk gauge coordinate as

\[
 k_e={\ell_e\over g_{e5}^2}.
\]

All six `k_e` are held fixed.  Hence

\[
 g_{w5}^2(W)=s\,g_{w5}^2(W_0),\qquad
 B_w(W)={1\over g_{w5}^2(W)}=s^{-1}B_w(W_0),                 \tag{2}
\]

while the long density `B_H` is fixed.  The integrated high gauge-zero-mode
kinetic coefficient remains finite; the high massive tower scales as
`1/ell_w`.

All tangential boundary gauge forms and all **normal action forms**
`N_perp` are held fixed.  The normal action form is not the conormal shear.
Using the already-derived conversion

\[
 Z=O B^{-1}N_\perp B^{-1}O,                                  \tag{3}
\]

gives the exact block powers

\[
 Z_{ww}(W)=s^2 Z_{ww}(W_0),\qquad
 Z_{wH}(W)=s Z_{wH}(W_0),\qquad
 Z_{HH}(W)=Z_{HH}(W_0).                                     \tag{4}
\]

This applies to the octet, weak, neutral and charged junction blocks with
their graph-fixed orientation signs.  It also applies to the corresponding
far-end diagonal entries.  Conditional on the predeclared choice that the
integrated bulk coordinates and normal action forms are fixed, equation (4)
is derived bookkeeping; the action-to-shear map itself does not select that
choice.

## 4. Fermion action forms

The twelve serialized bulk masses `c=M ell_e` remain fixed.  Therefore

\[
 M_{\Psi_L,\Psi_R}(W)=s^{-1}M_{\Psi_L,\Psi_R}(W_0),
 \qquad M_{Q,L_m}(W)=M_{Q,L_m}(W_0).                         \tag{5}
\]

The Card serializes each physical boundary fermion kinetic length after
division by `L`.  The family therefore uses

\[
 K_h(W)=sK_h(W_0),\qquad
 K_{h\ell}(W)=\sqrt{s}\,K_{h\ell}(W_0),\qquad
 K_{\ell\ell}(W)=K_{\ell\ell}(W_0).                        \tag{6}
\]

For the neutral `6 x 6` form this is the positivity-preserving congruence

\[
 K_N(W)=D_f(s)K_N(W_0)D_f(s),\qquad
 D_f(s)=\operatorname{diag}(\sqrt{s}\,1_3,1_3).             \tag{7}
\]

The same `s` rule is applied to the two short-far matrices and the five
junction high-nonneutral matrices.  Long-only matrices remain fixed.

The five charged bridges use

\[
 \lambda_a(W)=\sqrt{s}\,\lambda_a(W_0),
 \qquad a=q,u,d,\ell,e.                                     \tag{8}
\]

In the neutral symmetric mass form,

\[
 {cal M}_N(W)=
 \begin{pmatrix}
  M_{hh}(W_0)&\sqrt{s}\,M_{h\ell}(W_0)\\
  \sqrt{s}\,M_{h\ell}(W_0)^T&M_{\ell\ell}(W_0)
 \end{pmatrix}.                                             \tag{9}
\]

Thus the base Card is recovered at `s=1`, complex symmetry is preserved, and
no matrix entry or family orientation is refitted.

## 5. Canonically normalized high zero modes and bridges

With `c=M ell_w` fixed, a high zero-mode profile is a fixed function of
`t=x/ell_w`.  Its bulk four-dimensional kinetic integral scales as
`ell_w`.  Equation (6) makes all high boundary kinetic contributions scale
the same way.  On any surviving high zero-mode subspace for which the common
boundary domain exists and its kinetic Gram is positive,

\[
 G_h(W)=sG_h(W_0),\qquad
 T_h(W)=s^{-1/2}T_h(W_0),                                   \tag{10}
\]

where `T_h` maps a canonically normalized four-dimensional field to its raw
junction trace.  Long trace normalization is `O(1)`.

Equations (8)--(10) then imply the action-level scaling ledger

| quantity | raw Card scaling | canonical scaling |
|---|---:|---:|
| high--long charged bridge | `s^(1/2)` | `O(1/L)` |
| high--long neutral Majorana/Dirac block | `s^(1/2)` | `O(1/L)` |
| high--high Majorana block | `1` | `O(1/ell_w)=O(w)` |
| long--long Majorana block | `1` | `O(1/L)` |
| canonical high trace | -- | `s^(-1/2)` |

The short-edge charged chiral families are retained as four-dimensional
boundary fields in the limit; they are not silently counted as a uniformly
massive tower.  A nonzero, nonsingular high--high neutral Majorana block can
instead lift the high neutral mode at the short scale.  These statements fix
scaling powers, not pole masses or residues.  The latter still require the
complete first-order domain and differentiated Schur response.

## 6. Relation to the uniform response theorem

| theorem item | status for this family |
|---|---|
| H1, short support is Wilson blind | **action-level candidate pass**; a topology-general domain/regulator transporter is still missing |
| H2, complete canonically normalized response is passive | **NOT EVALUABLE** |
| H3, complete response converges with a uniform envelope | **NOT EVALUABLE** |
| H4, a nonzero long propagation distance remains | **structural candidate pass**, because `L` is fixed; complete sector constants are not certified |
| H5, cap and zero-mode prescription is coherent for every `W,theta` | **NOT EVALUABLE** |
| H6, full Wilson-Higgs kinetic Schur complement has a uniform positive lower bound | **NOT EVALUABLE** |

The family supplies the input trajectory which H2--H6 previously lacked.
It does not supply the responses or prove their bounds.  In particular, the
positive Card boundary forms and the `Z` scaling in (4) are not substitutes
for the full non-Abelian BFV quartet or for the `F_(mu5)` Higgs residue.

There is also a physical EFT limitation.  The one-point Card gives only
`cutoff_times_L=1`.  Holding that cutoff fixed while taking `W` arbitrarily
large eventually places `w` above the declared EFT cutoff.  This audit does
not invent edge-dependent cutoffs.  A common heat regulator/renormalized
continuum family or an actual UV completion is still required before the
formal `W -> infinity` response limit is interpreted physically.

## 7. Naturalness and the exact price of the choice

This family is **no-fit**.  It adds no numeral, changes no base coefficient,
uses no measured mass or coupling, and was chosen before evaluating a Wilson
minimum.  Its powers have a coherent action-level rationale:

- high bulk profiles remain self-similar in `x/ell_w`;
- high, cross and long kinetic forms follow a predeclared localization and
  finite-canonical-coupling regularity rule, not support alone;
- raw cross bridges vanish only because the high trace normalization grows;
  the corresponding canonical bridge stays finite; and
- `M_hh` is order one in high-scale units.

That makes the trajectory technically plausible, but not yet technically
natural in the quantum sense.  The coefficient-resolved beta functions and
threshold flow have not been computed, so it is not known whether this
submanifold of coefficient space is RG invariant or requires logarithmic
readjustment as `W` changes.

Two structural choices remain material:

1. this is one selected path through continuous boundary-coefficient space;
   the metric-bundle parent does not force support-homogeneous collapse or
   the distinction between high--high and cross-block Majorana scaling; and
2. the Card's allowed nonzero `M_ll` remains an `O(1/L)` source of
   lepton-number violation.  A story in which *all* lepton-number violation
   lives only at the high defect needs an additional symmetry or geometric
   derivation.  Setting `M_ll=0` by hand is not licensed.

The honest description is therefore:

\[
 \boxed{\text{no-fit, regularity-motivated candidate; not action-derived,
 parent-forced or RG-certified}.}                            \tag{11}
\]

## 8. Reproducible certificate

`GATE761B_NOFIT_LARGE_W_SCALING_FAMILY_CERTIFICATE.py` verifies:

- all six source hashes and the no-fit provenance fields;
- exact recovery of the base Card at `W0=2*pi`;
- the action-to-conormal shear powers in (4) on every mixed junction block;
- Hermiticity, complex symmetry and positivity preservation under (7)--(9);
- canonical restoration of the neutral and high-only boundary kinetic forms;
- finite canonical charged bridges under (8); and
- the `s^-1` high--high Majorana versus finite high--long and long--long
  canonical block scaling.

The dependency is NumPy only.  The run reports

```text
GATE761B NO-FIT LARGE-W SCALING FAMILY CERTIFICATE: PASS
source hashes verified: 6/6
base W0: 6.28318530717959
base-card recovery maximum numeric error: 0.000e+00
maximum normal-shear scaling error: 2.775e-20
maximum fermion kinetic congruence error: 2.776e-17
maximum canonical bridge scaling error: 1.388e-17
maximum neutral mass block-scaling error: 0.000e+00
maximum neutral kinetic Hermiticity error: 0.000e+00
maximum neutral mass symmetry error: 0.000e+00
minimum eigenvalue among sampled canonically restored boundary kinetic blocks: 0.0914559962547
scope: coefficient/support bookkeeping only; H2-H3, H5-H6, common regulator, full graph Pfaffian and Gate 761B remain open
```

Sidecar SHA-256:  
`23FC9EC3EFDFFB0E4B4C2197DFC5A1E497FC40E7515DFC9F0EA9846B27D7A1DC`

Certificate SHA-256:  
`45130490F2A3FC5958B90FEE9FE6B1EB6CE9635081A560741C1236AA0FB7FF1A`

## 9. Decision and next executable target

\[
 \boxed{\text{large-}W\text{ coefficient family: explicit no-fit candidate}.}
\]

\[
 \boxed{\text{full-Card high-scale firewall: still NOT EVALUABLE}.}
\]

The next calculation should instantiate the complete gauge-BFV and fermion
responses on this exact trajectory at several `W`, retain the charged chiral
zero-mode boundary fields, and test the Cayley-response passivity and
convergence bounds before integrating any potential.  In parallel, the full
`F_(mu5)` kinetic Schur complement must be differentiated to establish a
uniform positive lower bound for the Wilson-Higgs residue.  Failure of either
test rejects this candidate trajectory; it must not be repaired by changing
its scaling powers after seeing the Higgs result.
