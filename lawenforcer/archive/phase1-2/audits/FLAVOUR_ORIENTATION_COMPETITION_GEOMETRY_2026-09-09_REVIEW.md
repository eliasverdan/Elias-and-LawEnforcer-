# Independent review: competing rank-two far orientations

9 September 2026. This reviews the proposed common-family-symmetry successor, not the previously registered minimal rank-one far candidate. It preserves all earlier files. The determinant contribution is the exact function derived in `FLAVOUR_ORIENTATION_DETERMINANT_2026-09-09.md`.

## Accepted conditional statement

Fix a rank-one nilpotent seed \(Y=s\,a b^\dagger\), with unit vectors \(a\perp b\), and rank-two far backgrounds

\[
 \Phi_A=h_A(I-u u^\dagger),\qquad
 \Phi_B=h_B(I-v v^\dagger),\qquad \|u\|=\|v\|=1.
\]

The fermionic orientation energy is the previously derived strictly increasing function \(V_F(x,z)\), where

\[
 x=1-|a^\dagger u|^2,\qquad z=1-|b^\dagger v|^2.
\]

Changing the multiplicity of the enhanced kinetic eigenvalue does not change the rank-one bridge determinant lemma. Spectator factors in the bridge-off determinant are independent of the relative orientations and cancel. A common family conjugation, unlike the earlier separate family groups, permits a local far-end commutator invariant. For

\[
 V_{\rm local}=-\gamma\|[\Phi_A,\Phi_B]\|_F^2,
 \qquad \gamma>0,
\]

one obtains exactly

\[
 V_{\rm local}=-2\gamma h_A^2h_B^2t(1-t),\qquad
 t=|u^\dagger v|^2.
\]

The following existence argument is sound on these fixed-rank, fixed-radius orbits.

## Full complex geometry reduces to a planar frontier

Define Fubini–Study angles

\[
 r=\arccos|a^\dagger u|,\quad
 s=\arccos|b^\dagger v|,\quad
 \delta=\arcsin\sqrt t.
\]

All lie in \([0,\pi/2]\). The projective triangle inequality gives

\[
 \frac\pi2=d(a,b)\le r+d(u,v)+s
 =r+\frac\pi2-\delta+s,
\]

so \(r+s\ge\delta\). For any such pair, one can choose \(r'\le r,s'\le s\) with \(r'+s'=\delta\). The real coplanar vectors

\[
 u'=\cos r'\,a+\sin r'\,b,\qquad
 v'=\sin s'\,a+\cos s'\,b
\]

have \(|u'^\dagger v'|^2=\sin^2\delta=t\) and no larger \(x,z\). Strict monotonicity of \(V_F\) therefore reduces the global fixed-\(t\) minimization, including complex out-of-plane directions, to

\[
 x=\sin^2r,\quad z=\sin^2s,\quad r+s=\delta.
\]

Thus the planar restriction is derived, not an unverified numerical ansatz.

For \(0<\delta<\pi/2\), differentiate
\(F_\delta(r)=V_F(\sin^2r,\sin^2(\delta-r))\). At the two endpoints,

\[
 F'_\delta(0)=-V_z\sin2\delta<0,\qquad
 F'_\delta(\delta)=V_x\sin2\delta>0.
\]

Every global minimum on this frontier therefore has \(r,s>0\), and consequently \(0<x,z<1\).

## An explicit sufficient condition for an interior global minimum

Let

\[
 \alpha=V_x(0,0)>0,\qquad \beta=V_z(0,0)>0.
\]

Near \(\delta=0\), the minimized fermion cost is

\[
 \min_{r+s=\delta}\{\alpha r^2+\beta s^2\}
 =\frac{\alpha\beta}{\alpha+\beta}\delta^2,
\]

with corrections \(O(\delta^4)\). The local term contributes
\(-2\gamma h_A^2h_B^2\delta^2+O(\delta^4)\). Hence

\[
 \boxed{2\gamma h_A^2h_B^2>
 \frac{\alpha\beta}{\alpha+\beta}}
\]

guarantees a negative-energy interior trial relative to the orthogonal fermion minimum. At \(t=0\) and \(t=1\), the local term vanishes and \(V_F\ge0\). Compactness then implies that every global minimum has \(0<t<1\). The frontier argument implies \(x,z>0\) there.

For the preceding fixed graph inputs, direct integration gives

\[
 \alpha\simeq1.8661783367111\times10^{-11},\qquad
 \beta\simeq9.4771005015397\times10^{-7}
\]

in \(L_0^{-4}\) units. These numbers are diagnostic quadratures; strict positivity and conservative uniform bounds are independently established in the determinant audit. The inequality is a sufficient condition, not a necessary threshold or a computation of the selected angle.

## Rank lift and outstanding checks

For \(0<x,z<1\), the tree-null projections satisfy

\[
 \|(I-aa^\dagger)(I-uu^\dagger)a\|^2=x(1-x)>0,
\]

and similarly \(z(1-z)>0\) on the right. A mixed loop carrying these two matrices and the seed therefore has a nonzero null-to-null family direction if its scalar covariance and graph coefficient are nonzero. This is the orientation property needed by the earlier mechanism.

The argument does not prove uniqueness, a nondegenerate full angular Hessian, stability in the radial or rank-changing directions, or consistency of the proposed common family symmetry and relative chiral phase with every original graph interaction. Those are separate checks. The new rank-two radial fields have \(\operatorname{Tr}C^2=2\), so their canonical radial normalization and mixed Hessian differ from the previous rank-one witness. The earlier numerical mass coefficient cannot be copied unchanged. The commutator interaction also contributes to scalar fluctuations and must be included when computing the selected-vacuum loop.

Subject to these explicit restrictions, the geometry and interior-existence proof are accepted. This is a constructive way to defeat the minimal determinant's endpoint preference using existing far fields and a newly declared common-family invariant, rather than pretending the earlier rank-one candidate already selected its mass-generating orientation.

## Review of the actual source transcription and eight-dimensional Hessian

The completed one-sector `FLAVOUR_ORIENTATION_SELECTION_2026-09-09_RESULT.json` reports 20 passing checks. Its source transcription now respects the declared direction \(Y:A\leftarrow B\): the high-right junction row belongs to \(\Psi_R\), hence the high-right/long-right block contains \(Y^\dagger\); its conjugate block contains \(Y\). The initially reversed assignment was identified during independent review and corrected before the passing result. This matters for a nilpotent seed: swapping \(Y\) and \(Y^\dagger\) exchanges which far matrix sees each seed vector, and is not harmless when their orientations differ.

The corrected unreduced 24-source determinant agrees with the rank-one Schur formula to about \(1.7\times10^{-18}\) in the numerical comparison. This is a transcription diagnostic using float-derived orientation entries, not a directed determinant certificate.

The eight real variables used in the Hessian cover both \(\mathbb{CP}^2\) factors: a complex in-plane tangent and a complex out-of-plane tangent for each normalized kernel vector. The implemented invariant Hessians use the normalization denominators \(1+\|\delta u\|^2\), \(1+\|\delta v\|^2\), so the quadratic normalization terms are retained. The chain rule adds both the invariant gradients times their Hessians and the outer products of invariant first derivatives. This includes complex and out-of-plane fluctuations that a two-angle Hessian alone would miss.

At the one-sector stationary point the reported coordinate Hessian has one numerical zero and seven positive eigenvalues, with smallest positive value approximately \(3.73236\times10^{-11}\). The zero is consistent with a residual common phase orbit. This is a fixed-seed orbit Hessian; it does not count all common-family rotations of the seed together with both far matrices, or all scalar Goldstone modes of the complete action. These coordinate eigenvalues are also not canonically normalized physical scalar masses. The small stationary gradient and positive eigenvalues are numerical checks, not interval-certified full-vacuum stability.

## Registered extension to all charged fermion components

The first numerical orientation witness includes one charged lepton sector. Because the short-far coefficient fields act on whole PS multiplets, that result must not be described as the full fermion angular vacuum of a generic Card. A simple extension is available, but it is a **new registered choice** of all charged bridge values and of the neutral sector:

- \(\lambda_q=\lambda_\ell=0.1I\).
- The actual high-right/long-right source rows have \(\lambda_u=\lambda_d=\lambda_e=0.1Y^\dagger\), with the same normalized nilpotent family matrix \(Y=a b^\dagger\).
- All bulk fermion masses vanish, all other kinetic weights are one, and \(\theta=1\), with the same short and long lengths.
- The neutral 6-by-6 **mass/bridge** matrix is zero, including the sterile Dirac bridge and both Majorana forms. Its kinetic matrix remains the positive identity; setting the kinetic matrix to zero is not intended.

For those values, every charged up, down, and lepton block has precisely the same orientation-dependent graph determinant. There are three colours in each quark block and one charged lepton block. Thus

\[
 V_F^{\rm charged}=3V_u+3V_d+V_e=7V_F^{\rm one\ charged\ sector}.
\]

These are colour multiplicities, not the electric-charge-squared weights used for a photon threshold. The active short and long representations have no additional charged component outside these blocks: the long spinor decomposes into the matching weak doublet and two singlets, and the short PS representations supply the corresponding quark and lepton source charges.

With the neutral mass/bridge matrix zero, the neutral quadratic fermion operator has no rank-one family seed linking its two family spaces. Its left bridge is universal. Separate constant rotations can diagonalize the far A and B kinetic projectors in that quadratic block, so its determinant depends on their eigenvalues and not their relative orientations. The full neutral conjugate realization and its determinant/Pfaffian weight therefore multiply an orientation-independent factor. This is a symmetry argument for zero angular dependence, not deletion of the neutral fields or replacement by an unrelated neutral spectrum.

Under this explicitly registered extension, the complete fermionic Gaussian **angular** contribution is seven times the one-sector result. The instability threshold and both fermionic gradients must be multiplied by seven before resolving the competing angular minimum; the local scalar commutator potential is not multiplied by seven. Keeping only the old one-sector numerical angles would be inconsistent with this extension.

The extension does not include scalar, gauge, graviton, or mixed interacting vacuum diagrams. It does not establish the full 312-field stationary vacuum, the full quantum symmetry, or observed quark masses and mixing. Equal up and down input blocks are an existence-test choice; they are not an empirical flavour fit. Independent bridge-field fluctuations, even when their background values are aligned, remain part of the omitted interacting problem.
