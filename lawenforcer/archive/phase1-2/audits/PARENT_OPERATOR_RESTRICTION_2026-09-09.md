# Common parent operator: construction and boundary obstruction

9 September 2026. Unnumbered continuation of the [family-symmetry vacuum/spectrum test](SYMMETRY_RESTRICTED_WILSON_2026-09-09.md), under the frozen [registration](PARENT_OPERATOR_RESTRICTION_2026-09-09_REGISTRATION.md). Historical actions, Cards and results are preserved. No Gate 762.

**Result.** A concrete common internal parent exists: H=(SU(4) x Spin(5))/diag Z2, acting irreducibly on R=(4,4), of complex dimension sixteen. Its invariant bridge ties all six physical Dirac supports. However, the actual junction source projections and sigma stabilizer do not preserve H. Six separate local bridge operators remain allowed, including an explicit up-sector deformation already known to change a spectral ratio at the same locally stable vacuum. Furthermore, internal H invariance alone does not relate kinetic coefficients to bridge coefficients. This construction does not by itself establish a protected observable relation for the existing boundary problem.

This identifies a concrete next construction: a junction at which H is an actual symmetry of the fields and domains, with its breaking placed a positive graph distance away. That would protect internal universality locally, subject to the quantum Ward identities. A separate mechanism would still be needed to fix the relation between derivative orders and the two edge copies. Neither completion is silently included here.

## 1. The common core is a valid representation construction

Write R=C4 tensor C4, with SU(4) acting on the first factor and the Spin(5) spinor on the second. The only central pairs acting trivially are (I4,I4) and (-I4,-I4), giving the faithful quotient above. Its restrictions reproduce the existing physical internal edge inventories exactly:

| Group imposed on the internal carrier | Branching | Complex dimension of the bridge space |
|---|---|---:|
| H | (4,4), irreducible | 1 |
| Short edge group | (4,2,1) + (4,1,2) | — |
| Long edge group | (3,4)_1 + (1,4)_(-3) | — |
| Common K | (3,2,1)_1 + (1,2,1)_(-3) + (3,1,2)_1 + (1,1,2)_(-3) | 4 |
| Actual sigma stabilizer G | q + ell + u + d + e + N | 6 |

The counts refer to maps between the two physical internal carriers, or the corresponding bilinear pairings after charge conjugation. They are not direct maps between the all-left source carriers. With the previously imposed common family U(3), each block is tensored with the family identity and these counts remain unchanged.

Let T0:R_l -> R_s be the canonical unitary regrouping. In the long ordering, a basis index is 4a+2c+b; in the short ordering it is 8c+2a+b, where a=0,...,3, c=0,1 and b=0,1. This supplies an explicit permutation matrix, including the neutral support. The preprojection internal core has coefficient matrices

\[
 \mathcal K_{\rm core}=\begin{pmatrix}k_s I_{16}&0\\0&k_l I_{16}\end{pmatrix},
 \qquad
 \mathcal B_{\rm core}=\begin{pmatrix}0&\lambda T_0\\
                  \bar\lambda T_0^\dagger&0\end{pmatrix},
 \quad k_s,k_l>0.
\]

Both commute with the corresponding two-copy H representation for **independent** k_s, k_l and complex lambda. Schur's lemma fixes the internal tensor, not the coefficient of every operator. The two-copy commutant is M2(C); kinetic and mass terms also have different derivative order. Equality of k_s and k_l, or a specified relation between them and lambda, needs additional structure.

Projection gives the six existing physical Dirac bridges. In the inherited all-left convention, the q and ell pairing entries are lambda-conjugate, whereas u,d,e,N carry lambda. Thus the sterile symmetric block is [[0,lambda I3],[lambda I3,0]], with no Majorana entry. This is consistent with the corrected neutral decoder. The physical internal R must not be identified with a single all-left chiral sixteen.

The [representation audit](PARENT_OPERATOR_RESTRICTION_2026-09-09_REPRESENTATIONS.md) gives the faithful group embeddings, all-left pairings and copy-space counts.

## 2. The current boundary does not have the protecting symmetry

Let P+ and P- denote the two Spin(4) summands of the Spin(5) spinor, and p_L,p_R the Lorentz chirality projectors. The opposite source polarizations are

\[
 \Pi_s=p_L\otimes P_+ +p_R\otimes P_-,\qquad
 \Pi_l=p_L\otimes P_- +p_R\otimes P_+.
\]

They commute with the actual K action. A broken Spin(5)/Spin(4) generator moves an admitted source into the complementary trace space. The exact matrix check finds a nonzero commutator; on the chirality-label times internal space it has rank32. Consequently H is an organizing symmetry of the chosen core before projection, not a Ward symmetry of the current full boundary domain.

Independently, the actual sigma is U=(u_s,u_l) in (K_s x K_l)/G_diag. It dresses **any** G intertwiner T by

\[
 T_\Sigma(U)=\rho_s(u_s)T\rho_l(u_l)^\dagger.
\]

The G-intertwining identity makes this independent of the representative U~Uh; the left K_s x K_l action gives the required full gauge covariance. Hence the six-dimensional bridge space is compatible with the full moving sigma, not just with a gauge-fixed description.

For the special K-intertwiner T0 this dressing factors through relative K and is blind to the three-dimensional K/G fibre. The remaining sigma and gauge sectors still contain those directions. Choosing T0 does not restore a larger stabilizer of the whole theory.

## 3. An explicit local operator reopens the spectral freedom

On R restricted to G, define the normalized colour and weak Casimirs

\[
 C=\frac34\sum_a T_{c,a}^2,\qquad
 W=\frac43\sum_i T_{L,i}^2,
\]

and ordinary hypercharge Y, with Q=T_L^3+Y. The existing local reduction constructs

\[
\begin{aligned}
 P_q&=CW,&P_\ell&=(I-C)W,\\
 P_u&=C(I-W)(3Y^2-I/3),&P_d&=C(I-W)(4I/3-3Y^2),\\
 P_e&=(I-C)(I-W)Y^2,&P_N&=(I-C)(I-W)(I-Y^2).
\end{aligned}
\]

These are mutually orthogonal Hermitian projectors, sum to I16 and have ranks 6,2,3,3,1,1. Their construction uses local gauge reduction data; no Wilson transport or distant flavour tensor is required. In particular,

\[
 \Delta T_{\rm ref}=\epsilon T_0P_u\otimes I_3
\]

is independent of the universal core. Its sigma dressing is a local junction bridge respecting every retained gauge symmetry and the common family symmetry. It changes only the up bridge. It would violate a separately imposed full boundary H symmetry, but that symmetry is absent in the current domain. Independent kinetic terms follow from the same support projectors: the present family-invariant junction has twelve real kinetic singlets and six complex bridge singlets, in addition to the six far kinetic singlets.

The deformation is outside an action class that separately postulates the common core as its only bare bridge. It tests whether that postulate follows from, or is protected by, the actual graph symmetry. It does not invalidate using the postulate as an additional finite-scale matching condition.

The separately registered, preserved [residual spectrum experiment](SYMMETRY_RESTRICTED_WILSON_2026-09-09_RESIDUAL_RESULT.json) already supplies the physical witness. At the illustrative common kinetic value kappa=.1 and common bridge lambda=1, set epsilon=lambda_u-1:

| epsilon | lambda_u | Angular curvature at pi, in L0^-4 | First up/lepton positive graph-pole ratio |
|---:|---:|---:|---:|
| -0.25 | 0.75 | 0.1469241803 | 0.8400326849 |
| 0 | 1 | 0.1591370113 | 1 |
| +0.25 | 1.25 | 0.1680974477 | 1 |

All three retain the same locally stable pi endpoint, also the lowest of the previously prescribed seventeen angular samples. The mass ratio changes between the first two rows. Its saturation in the third row follows from the unchanged first channel becoming the lower pole; it does not eliminate the deformation. The prior cap-preserving factorization establishes channel ordering.

These are tree graph spectra and a real one-loop static angular diagnostic. The pi endpoint preserves electroweak symmetry. No observed particle identification, directed enclosure of these digits, global-vacuum certificate or full quantum pole is asserted. This audit reuses that result without rerunning or fitting it. The point is that the core plus the actual local boundary symmetries permit different spectral ratios even with the same locally stable endpoint.

## 4. Counterterm closure: the conclusion and its limit

Gauge contractions already provide non-universal tensor structures:

\[
 C_3=\frac43(P_q+P_u+P_d),\quad
 C_2=\frac34(P_q+P_\ell),\quad
 Y^2=\frac{P_q}{36}+\frac{4P_u}{9}+\frac{P_d}{9}+\frac{P_\ell}{4}+P_e.
\]

Thus the actual gauge algebra does not leave the scalar identity span closed under these contractions; hypercharge even distinguishes u from d. This establishes allowed structures and absence of the proposed symmetry protection. It does **not** calculate a nonzero divergence, a graph beta function or a physical ratio's running. Those require the actual propagators, all relevant diagrams, a regulator and a subtraction prescription.

Bulk loops generating localized kinetic counterterms have been calculated in other theories, for example Georgi, Grant and Hailu's five-dimensional Yukawa orbifold, equations (3.6)-(3.7). That is a precedent for the mechanism, not a coefficient for this graph. [Brane Couplings from Bulk Loops](https://arxiv.org/abs/hep-ph/0012379).

Nor does an allowed effective operator prove that every specified ultraviolet completion leaves its coefficient free. A complete parent matching calculation could fix the six coefficients. Here the common core by itself supplies neither that calculation nor the missing boundary Ward identity. Universality at a declared matching scale remains an extra assumption until such a mechanism is supplied. The [boundary closure audit](PARENT_OPERATOR_RESTRICTION_2026-09-09_CLOSURE.md) details this distinction.

## 5. The next target is an actual protected junction

Simply enlarging the sigma to (H_s x H_l)/G_diag would fail the same test: its stabilizer is still G, so all six intertwiners can still be dressed. Adding parent gauge components alone cannot remove this freedom.

A specific protection route is to make H_diag the actual unbroken junction group, with a link target (H_s x H_l)/H_diag, compatible source domains, and every H-breaking projector, reduction or spurion a positive graph distance away. Its junction-local internal bridge space would then be Hom_H=C, conditional on a local regulator and the corresponding Ward identities. Propagation to distant breaking data can still generate finite nonlocal spectral splittings. This is the desired place to calculate relations, once the complete model is specified.

This route has a real input cost. A full-edge H extension adds four gauge directions to the short edge (21 to25) and six to the long edge (19 to25). The current reductions to K, non-H-covariant source projectors and G sigma stabilizer must be consistently replaced or relocated. Restricting the H extension to junction neighborhoods is another possibility, but requires explicit interfaces and domains. The old classical/domain results do not automatically prove the changed model consistent.

The next construction should therefore specify the junction neighborhood and its complete variational domain first, count every allowed local coefficient, and verify that its protecting symmetry is genuine. It must also supply a reason for any proposed relation between k_s,k_l and lambda; H alone supplies none. Only after those tests pass is a new vacuum/spectrum scan informative. Realistic family splitting and mixing remain separate unresolved requirements.

## 6. Reproducible evidence

The [exact checker](PARENT_OPERATOR_RESTRICTION_2026-09-09_CHECKS.py) and [result](PARENT_OPERATOR_RESTRICTION_2026-09-09_RESULT.json) contain **33 passing controls**: 26 finite algebraic transcription controls, one check against the preserved physical witness, and six input-preservation checks. They cover Clifford matrices, faithful central kernels, branching blocks, exact H/K/G commutants, source projection, local support projectors, sigma covariance, Casimir structures and independent core parameters. The written representation arguments establish the general statements; the finite controls verify their chosen transcription. Input and source SHA-256 hashes are recorded.

Run with the available SymPy environment:

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' '<repo>\audits\PARENT_OPERATOR_RESTRICTION_2026-09-09_CHECKS.py' --deps '<repo>\tmp\restriction_runtime_2026-09-09'
```

An [independent review](PARENT_OPERATOR_RESTRICTION_2026-09-09_REVIEW.md) assesses the derivation and scope. No changed-parent vacuum scan, empirical fit or new full quantum theory is claimed.
