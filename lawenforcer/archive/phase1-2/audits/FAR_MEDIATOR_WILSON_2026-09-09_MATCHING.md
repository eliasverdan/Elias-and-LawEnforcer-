# Far-boundary mediator: representations and honest matching restrictions

9 September 2026. Analytic construction audit for a new long-far mediator attached to the transparent common-origin core. No numerical vacuum scan. Earlier actions and results are preserved.

**Conclusion.** A complete vectorlike R=(4,4) mediator can be coupled locally to every selected long-far source, including the sterile channel, without adding a gauge anomaly. Uniform mass M and uniform mixing magnitude are a precise two-parameter matching ansatz. They are not consequences of the actual far symmetry G, which admits six distinct mass and mixing channels. An abstract H parent fixes internal identity tensors, but still allows two independent Lorentz-chiral mixing operators; projecting a specified pure scalar parent operator gives the proposed common magnitude. Its independent mixing residue is not determined by the common representation trace or by the induced gauge threshold. Nearest-neighbor deconstruction is a possible future construction, but the standard one-direction Wilson hopping does not already supply the proposed two-chirality endpoint coupling.

## 1. Actual representations and local source couplings

The core has H=(SU(4) x Spin(5))/diag Z2, R=(4,4), and three common-family copies. At the actual long far endpoint the gauge group is G=[SU(3) x SU(2)L x U(1)6Y]/Z6. The physical source is L on the Spin(4) plus summand and R on its minus summand. Restriction of R gives the following inequivalent physical representations, with ordinary hypercharge Y:

| Channel a | G representation | Internal dimension d_a | Existing source | Mediator component in scalar mixing |
|---|---|---:|---|---|
| q | (3,2,1/6) | 6 | chi_qL | Q_qR |
| ell | (1,2,-1/2) | 2 | chi_ellL | Q_ellR |
| u | (3,1,2/3) | 3 | chi_uR | Q_uL |
| d | (3,1,-1/3) | 3 | chi_dR | Q_dL |
| e | (1,1,-1) | 1 | chi_eR | Q_eL |
| N | (1,1,0) | 1 | chi_NR | Q_NL |

Both Lorentz chiralities of each Q_a transform in the listed physical G representation and the same family fundamental. These are ordinary vectorlike Dirac fields. In all-left notation the right components must be conjugated; the table does not assign conjugate charges to the physical u,d,e source.

After canonical normalization of Q, the proposed minimal quadratic additions are

\[
\begin{aligned}
\mathcal L_Q={}&\sum_a\bar Q_a i\!\not\!D_G Q_a
 -\sum_a[M_a\bar Q_{aL}Q_{aR}+\mathrm{h.c.}]\\
&-\sum_{a=q,\ell}[\mu_a\bar\chi_{aL}Q_{aR}+\mathrm{h.c.}]
 -\sum_{a=u,d,e,N}[\mu_a\bar Q_{aL}\chi_{aR}+\mathrm{h.c.}].
\end{aligned}
\tag{1}
\]

Signs can be fixed by the physical conormal convention without changing the induced positive kinetic kernel. There is no short-far mediator in (1). Common U(3) fixes the family matrix in each displayed channel to an identity; it does not identify coefficients of inequivalent G representations.

Thus the canonical minimal mass/mixing module has six complex masses and six complex mixings before passive rephasings. In its CP-even real angular determinant these reduce to twelve nonnegative magnitudes, with all six masses strictly positive for the proposed massive mediator. Independent heavy-field rephasings can remove the mixing phases and make the masses positive; axial mass rephasings can shift topological matching data, which are not being predicted. The uniform ansatz reduces these twelve magnitudes to M>0 and |mu|. This is the count of the specified minimal module, not the whole boundary action.

Indeed the actual symmetry also permits six source kinetic terms, independent left/right mediator kinetic normalizations before canonical rescaling, and same-chirality derivative mixing such as bar chi_aL i slash D Q_aL, with its conjugate (and the corresponding right-handed term). Their omission is part of the minimal matching prescription. Positivity of an augmented boundary norm restricts such derivative mixing; it does not make it follow from (1). Higher operators, local gauge terms and scalar-dependent coefficient functions are additional allowed data.

## 2. Exact Schur kernel, spectrum and anomaly count

The opposite chiral projectors of the scalar mixing kill the mass numerator in the selected-source Schur block. At Euclidean p>0,

\[
K_a(p^2)=\frac{|\mu_a|^2}{p^2+|M_a|^2}>0,
\qquad \delta D_{\chi_a}=i\!\not\!p\,K_a(p^2).
\tag{2}
\]

There is no induced local source mass: a given a has only one selected source chirality, and the doublet and singlet representations are inequivalent. Uniform M and |mu| give the same K in all six channels. The full determinant identity remains

\[
\det D_{\rm full}=\det D_Q\,
 \det(D_{\rm core}-A D_Q^{-1}B).
\tag{3}
\]

The pure far-local heavy factor is theta independent at the flat Wilson background when the far G frame is held fixed. Rotating the full local data covariantly with the far frame does not change that factor. It must nevertheless be retained for absolute spectra, pole cancellations and physical mode counting. A constant approximation K(0)=|mu|^2/M^2 is not exact throughout the Wilson momentum integral.

There are sixteen added ordinary four-dimensional Dirac internal components per family, hence **48 Dirac components** for the common triplet. Each Q_L anomaly is canceled by its Q_R partner in the same G representation. This includes the mixed gauge-gravitational traces and the even-doublet requirement; no added local gauge anomaly or compensating inflow is required for this vectorlike addition. The retained family U(3) forbids sterile Majorana masses, since the product of two family fundamentals has no invariant singlet. The quantum status of the full pre-existing family Ward identity is not settled by adding vectorlike matter.

For equal M, the ordinary four-component pure-Q determinant at fixed Euclidean momentum is proportional to (p^2+M^2)^96 for all three families: two spin determinant powers for each of 48 Dirac components. A reduced pair convention may distribute this cap differently, but must reproduce the same full count without an extra Nambu copy or Majorana half.

Since (2) vanishes as a Dirac operator at p=0 when M is finite and nonzero, it does not generate a mass for the aligned chiral core zero modes. Their wavefunctions can acquire Q components and changed norms. The added vectorlike fields do not change the chiral index. This does not prove that every nonzero physical mixed-system pole lies near the bare M; any heavy-gap claim needs the full determinant (3).

The dimensionless response is

\[
z_a(p)=\frac{p|\mu_a|^2}{p^2+M_a^2},\qquad
\max_{p>0}z_a(p)=\frac{|\mu_a|^2}{2M_a},
\tag{4}
\]

attained at p=M_a. Thus z can exceed one precisely when |mu_a|^2>2M_a. This supplies a possible sign-changing response band outside a massless geometric collar's z=tanh(pd)<1. Equation (4) is an algebraic criterion, not a vacuum or gap proof.

## 3. What a complete parent representation does and does not force

The [earlier exact carrier audit](PARENT_OPERATOR_RESTRICTION_2026-09-09_REPRESENTATIONS.md) gives End_H(R)=C, while End_G(R) has six scalar blocks. Consequently a genuinely H-invariant mediator mass has one internal complex coefficient. At an actual G endpoint the six projectors P_a instead permit sum_a M_a P_a and independent kinetic counterterms. Merely listing a complete H representation at that endpoint does not make H an actual local symmetry.

There is a further Lorentz qualification even before the endpoint projection. Two Dirac carriers admit independently

\[
\mu_L\bar\Psi_LQ_R+\mu_R\bar Q_L\Psi_R+\mathrm{h.c.}
\tag{5}
\]

with identity maps on R. Internal H covariance does not tie mu_L to mu_R. After projection, H-parent coefficients would give a common doublet mixing and a common singlet mixing, which can still differ. The fixed normal/chiral structure of a boundary makes it particularly inappropriate to infer their equality from bulk Lorentz invariance.

An explicitly selected **pure scalar** parent operator

\[
\mu\bar\Psi Q+\mathrm{h.c.}
\tag{6}
\]

does produce the desired equal magnitudes after the physical projection. In the convention of (5) it gives mu_L=mu and mu_R=mu*, not two unexplained equal complex numbers. A suitable actual parity or exchange symmetry could constrain the two structures only after its action on every field and endpoint domain is supplied. Ordinary parity does not preserve the present chiral far source domain. Neither calling the coefficients real nor appealing to CP alone identifies the two generally independent chiral mixings.

The strongest presently explicit economical ansatz is therefore: canonical complete-R mediator, one parent scalar mass, the single pure scalar mixing operator (6), projection by the fixed physical far domain, and no additional microscopic boundary bilinears at the matching scale. This precisely defines a two-magnitude test family. It should be preregistered as a **projected parent matching restriction**, not as a consequence of the actual far G symmetry or an all-order protected family.

The projection is already an H-breaking spurion. Once all actual G-breaking data are admitted, G-covariant operators built with the six P_a are available. A single involution P_plus-P_minus alone would distinguish two internal summands; it would not explain why all insertions are absent, nor account by itself for the full SU(4) and right-isospin reductions to G. Keeping only zeroth-order spurion insertions is a matching/truncation rule that must be stated. Dressing maps with a parent link does not reduce the number of allowed reference G intertwiners.

## 4. Common gauge threshold: a real relation with an independent residue

For one complete Dirac R, the indices under the actual G factors are

| Channel | T_SU3 | T_SU2 | d_a Y_a^2 |
|---|---:|---:|---:|
| q | 1 | 3/2 | 1/6 |
| ell | 0 | 1/2 | 1/2 |
| u | 1/2 | 0 | 4/3 |
| d | 1/2 | 0 | 1/3 |
| e | 0 | 0 | 1 |
| N | 0 | 0 | 0 |
| Total | 2 | 2 | 10/3 |

With the gauge action z_i F_i^2/4, physical hypercharge Y, degenerate M, and N_f=3 family copies, the pure heavy determinant's leading logarithm gives

\[
\delta z_3=\delta z_2=
 \frac{N_f}{6\pi^2}\log\frac{\Lambda^2}{M^2},\qquad
\delta z_Y=\frac53\delta z_2,
\tag{7}
\]

plus scheme-dependent finite matching. In the inherited normalized hypercharge direction all three contributions have the same index. These are **long-far localized** gauge terms. Different channel masses give weighted logarithms instead of (7). The mixing residue |mu|^2 is absent from this pure-Q determinant; varying it changes K while holding (7) fixed. Thus (7) and (2) do not predict the leading source kinetic coefficient from the gauge threshold.

The full form factor does relate its pole scale to the threshold scale. With t=p^2,

\[
M^2=-\frac{K(0)}{K'(0)},\qquad
\delta z_2=\frac{N_f}{6\pi^2}
 \log\!\left[-\Lambda^2\frac{K'(0)}{K(0)}\right]
 +\hbox{finite matching}.
\tag{8}
\]

This conditional relation among induced terms still contains the matching scale and scheme, leaves the residue free, and allows independent bare source and gauge terms. Covariant matching must include higher operators and the gauge vertices accompanying K; the general heavy-fermion functional framework is described by [Ellis et al., The Fermionic Universal One-Loop Effective Action](https://arxiv.org/abs/2006.16260). Pure heavy and mixed-system thresholds must not be conflated when mixing is substantial.

With a pre-existing tree gauge action, the heavy threshold is a one-loop correction. Its insertion into the gauge one-loop Wilson energy first contributes at two-loop order in that full-theory expansion. Promoting it to a leading boundary gauge kernel requires a declared matching/resummation prescription and a new gauge domain. The limitations from independent boundary gauge terms are standard in extra-dimensional matching; see [Contino et al., Running and Matching from 5 to 4 Dimensions](https://arxiv.org/abs/hep-ph/0108102).

## 5. Scalar-vev and deconstruction origins

A common singlet expectation value v can give M=yv and mu=eta v through two local operators. For a four-dimensional boundary singlet, [v]=1, [y]=0, while [eta]=-1/2 because [chi]=2 and [Q]=3/2. The coefficients are distinct and cannot be equated dimensionlessly. Writing eta=hat_eta/sqrt(Lambda) gives

\[
\frac{|\mu|^2}{2M}
=\frac{|\hat\eta|^2}{2|y|}\frac{v}{\Lambda}.
\tag{9}
\]

A weak-coupling hierarchy v much smaller than Lambda with order-one y and hat_eta does not yield the z>1 band. This is a conditional scale observation, not a prohibition of strong mixing or a selected hierarchy. The singlet dynamics, both couplings, possible additional mass terms and boundary counterterms remain inputs. A common vev alone does not select them.

Nearest-neighbor deconstruction can supply genuine correlated hopping operators if the entire discretized parent action, boundary domain and gauge links are specified. It does not follow from completeness of R. A concrete standard Wilson discretization has two chiral hopping coefficients proportional to (eta+eta')/(2a) and (eta-eta')/(2a); choosing eta'=eta removes one hopping orientation to avoid doubling. In the massless continuum-matched example, |eta|=1. These statements follow explicitly from section 4 of [Anomalous Higgs interactions in dimensional deconstruction](https://academic.oup.com/ptep/article/2014/12/123B04/2929789).

That one-direction operator, for example bar Q_L Psi_R, does not couple both selected chi_qL/chi_ellL and chi_uR/chi_dR/chi_eR/chi_NR at this same far endpoint. The opposite source chirality needs another specified hopping or boundary interaction. Oppositely oriented internal sectors would use the existing internal projector as an extra spurion; retaining both naive hopping directions requires addressing their extra modes. None is silently present in (1).

For its admitted channel, a terminal massless Wilson block with canonical site fields has onsite magnitude M=1/a and hopping 1/a. Converting a neighboring site field to the five-dimensional trace, psi_site=sqrt(a)chi, gives |mu|=1/sqrt(a). Consequently |mu|^2/(2M)=1/2. This declared terminal-block scaling lies below the z>1 band; it is not a derivation of the proposed universal six-channel module. Endpoint discretization choices and nonzero onsite masses can change that ratio and must be registered explicitly. A complete finite lattice model also has site gauge kinetic terms, links and all its physical modes, so it cannot be evaluated by adding only its favorable fermion coefficient to the old continuum determinant.

Deconstruction is therefore a concrete way to seek a stronger origin, but no unique successful hopping restriction has yet been constructed here. A supersymmetric or larger gauge parent might add further relations at the price of additional fields and Ward identities; it would require its own action and Gaussian inventory.

## 6. Recommended scope for the next registered test

Use the transparent common-origin core and exactly one complete family-triplet vectorlike R restricted to long-far G. Select canonical mediator kinetics, uniform M>0 and |mu|, the projected pure scalar mixing operator (6), and no additional bare endpoint bilinears at the declared matching scale. Preserve the existing chiral source projectors and count every heavy factor. This is a compact local test of a new response, not an observed fit or a claimed protected ultraviolet theory.

Determine the full angular determinant, physical gap and stable-vacuum behavior before interpreting the two parameters. If a broken vacuum is possible, it establishes a conditional mechanism. A subsequent common-origin claim still needs a microscopic relation fixing the mediator scale/residue and the relevant gauge data, together with counterterm and domain control. The complete representation, a common scalar vev or the word deconstruction does not supply that relation on its own.
