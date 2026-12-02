# Protected parent junction: a constructed domain and its remaining freedom

9 September 2026. New unnumbered successor module, under the frozen [registration](PROTECTED_PARENT_JUNCTION_2026-09-09_REGISTRATION.md). This continues the [common-parent obstruction](PARENT_OPERATOR_RESTRICTION_2026-09-09.md). The historical model, Cards and calculations are preserved; no Gate 762.

**Result.** An actual H-symmetric junction can be constructed, with H=(SU(4) x Spin(5))/diag Z2, while retaining a Wilson Higgs doublet and one Standard Model plus sterile chiral fermion package per supplied family at the aligned background. Its local bridge is forced to be an internal scalar by the actual junction symmetry and domain. Five separate bridge-splitting directions that were previously allowed are now forbidden there.

The construction reduces the fixed-background quadratic boundary-fermion coefficient count from thirty to **twelve real coordinates**, before passive phase quotients. It does not eliminate the two junction kinetic weights, the common complex bridge or the eight far kinetic weights. An exact response bound shows how distant breaking becomes exponentially invisible at high Euclidean momentum. A separate spectral-variation identity shows that those far coefficients still move massive poles. The desired implication from a stable vacuum to a new observable relation is therefore not established by this step; the new module's vacuum has not been calculated.

## 1. A specific change of boundary problem

Both edges now carry the full H gauge group and the same physical Dirac internal representation R=(4,4), of complex dimension sixteen. Their lengths ell_s,ell_l are positive. The field is present in three copies only because the existing common family U(3) premise and family number are retained as inputs.

At J identify the two H bundles and their tangential connections. Gauge transformations have one common H value there. This **gauge weld** is an actual boundary condition, with the corresponding flux-sum equation obtained by variation. It is not an infinite-coupling limit assumed without proof. There is no physical junction sigma in this version, and the fermion traces remain independent variables.

| Location | Allowed gauge value | Fermion source chirality | Local fermion data |
|---|---|---|---|
| Short far | G_s, the Pati-Salam group | L on P+, R on P- | Two positive kinetic weights |
| Junction, short trace | The common H | L on all of R | Positive k_s |
| Junction, long trace | The same H | R on all of R | Positive k_l; one complex bridge lambda |
| Long far | G, the faithful Standard Model group | L on P+, R on P- | Six positive kinetic weights |

P+ and P- are the two internal Spin(4) summands, each of rank eight. The uniform junction choices commute with H. Their nonuniform far counterparts are permitted by the reduced far groups and are a positive graph distance away from J.

The long-far G reduction is an explicit change: the old junction Standard Model reduction is relocated there, further reducing the old long-far K. Keeping K would leave an extra gauge symmetry; keeping the full long bulk group would remove the Wilson Higgs. The selected G far reduction avoids both problems.

The gauge extension adds four short and six long bulk gauge directions. The old eighteen-coordinate sigma is removed. The internal fermion inventory on each edge remains sixteen per family, but its interactions and source domain change. Old split bulk masses, the 312-coefficient scalar action and the colour-specific PQ interaction cannot simply be retained in the H region. This deliverable specifies a gauge/fermion module with fixed coefficients; a complete scalar, gravitational and PQ successor remains to be constructed.

## 2. The variational and operator domains are explicit

Use edge coordinates increasing away from J. At the junction the source/complement pairs are

\[
 x_s=L_s(0),\quad y_s=-R_s(0),\qquad
 x_l=R_l(0),\quad y_l=L_l(0).
\]

At either far endpoint,

\[
 x_F=P_+L_F+P_-R_F,\qquad
 y_F=P_+R_F-P_-L_F.
\]

These stand for direct sums of the appropriate Lorentz source spaces. They do not identify left and right Weyl fields. The junction maps, in identified internal frames, are

\[
 K_J=\operatorname{diag}(k_s I,k_l I),\qquad
 B_J=\begin{pmatrix}0&\lambda I\\\bar\lambda I&0\end{pmatrix}.
\]

The symmetrized bulk Dirac action, its fixed polarization term and the boundary kinetic/bridge action give the natural row

\[
 y+Bx=iK s^\mu D_\mu x
\]

for constant coefficients. Varying coefficients require the usual extra covariant divergence term; they are not introduced as dynamical fields in this module.

The exact integrated Dirac Green form is

\[
 \langle\psi,D\phi\rangle-\langle D\psi,\phi\rangle
 =-\langle x_\psi,y_\phi\rangle+\langle y_\psi,x_\phi\rangle.
\]

It cancels against the positive boundary-state contribution in

\[
 \mathcal D_K(\psi,v)=\left(D\psi,K^{-1}(Bx+y)\right),
 \qquad \operatorname{Dom}\mathcal D_K={\psi\text{ edgewise }H^1,\ v=x(\psi)\}.
\]

The domain is independent of the eigenvalue. Surjectivity of both source and complementary traces gives the full adjoint-domain equality, hence self-adjointness. The compact intervals and finite boundary state space give compact resolvent. Positive K and positive lengths are hypotheses. Gauge welding does not add fermion continuity to this proof.

For the gauge field, the essential junction condition is A_s,mu(0)=A_l,mu(0). The natural condition is E_s+E_l=j_J, with E the outward gauge flux including its positive bulk density. The zero-fermion quadratic body has j_J=0. At the far ends, tangential values lie in g_s or g and projected fluxes vanish. A closed covariant derivative with these value conditions supplies the paired tangential/ghost and normal operators, with all their derivative and flux conditions fixed by its adjoint.

The [domain construction](PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md) gives the action, adjoint argument, gauge form and full paired domains. These establish the constant-background classical quadratic problem, not a nonlinear gravitational theorem or interacting quantum regulator.

## 3. The Higgs and chiral spectrum survive the change

Flat transport is classified by G_s\\H/G. Its unbroken algebra is g_s intersect Ad_W(g). The exact gauge-complex index is

\[
 h_0-h_1=50-25-4-13=8.
\]

The terms subtract the junction gauge-value equalities and the two far essential trace restrictions from the two unrestricted derivative maps.

| Background | Massless gauge generators h0 | Physical scalar tangent modes h1 |
|---|---:|---:|
| Aligned transport | 12: Standard Model algebra | 4: one complex Higgs doublet |
| Generic point on the Higgs ray | 9: colour and electromagnetism | 1: remaining scalar direction |

Exact matrices verify the intersections and show that the four aligned scalar directions have weak Casimir 3/4 and squared hypercharge 1/4. The three-mode change is the usual transfer of scalar directions into massive gauge multiplets. These are kinematic counts; no preferred angle or scalar mass has been obtained.

At aligned transport, set the four-dimensional spectral parameter to zero. For real scalar bulk masses M_s,M_l, all solutions are

\[
\begin{array}{ll}
 P_+:&L_s(y)=e^{M_s y}a,\quad L_l(y)=-\bar\lambda e^{M_l y}a,\quad R_s=R_l=0,\\
 P_-:&R_s(y)=\lambda e^{-M_s y}b,\quad R_l(y)=e^{-M_l y}b,\quad L_s=L_l=0.
\end{array}
\]

There is one free a in the rank-eight plus space and one free b in the rank-eight minus space per family. This holds for every finite lambda, including zero. Kinetic coefficients change the positive normalization, not these zero equations. The surviving fields are q_L,ell_L and u_R,d_R,e_R,N_R: one chiral Standard Model plus sterile package after charge conjugation. They are not a vectorlike duplicate under G, despite the unweighted count eight left minus eight right being zero.

The common family U(3) still forces triplicity. The aligned point is electroweak symmetric, and these zero modes are not observed masses. Misaligned spectra and vacuum selection require a new calculation; no old determinant or vacuum witness is reused.

## 4. What is now fixed, and what is still free

In the declared boundary-fermion truncation, the independent terms contain fixed scalar coefficients, at most one tangential covariant derivative and no independent normal jets or added boundary matter. Field strengths count as two covariant derivatives. Schur's lemma now applies at the actual H junction, so the local bridge and each local kinetic tensor are proportional to the internal identity.

| Boundary data | Prior family-symmetric model | Protected junction module |
|---|---:|---:|
| Junction kinetic coefficients, real | 12 | 2 |
| Junction bridges, complex | 6 | 1 |
| Far kinetic coefficients, real | 6 | 8 |
| Total real coefficient coordinates | 30 | **12** |

The five eliminated complex bridge directions are not merely set to zero at an H-breaking junction: inserting them as fixed local tensors now violates its actual H action. The far count increases because long far has been further reduced from K to G. This is a comparison between specified successor modules, not an eighteen-parameter fit of the old action.

The common phase of lambda can be moved by rephasing in the purely Dirac quadratic problem. The table counts coefficient coordinates before this quotient and does not assume an unproved quantum/topological phase convention.

H still supplies no equation relating k_s, k_l and lambda. The full action also has two scalar bulk masses, four independent bulk gauge densities and positive lengths. Localized gauge kinetic terms, topological terms, higher-derivative and four-fermion operators are allowed. Letting scalar coefficients fluctuate introduces independent invariant functions and additional interactions. Twelve is therefore not a complete-action parameter count.

The [coefficient classification](PROTECTED_PARENT_JUNCTION_2026-09-09_COEFFICIENTS.md) establishes completeness within the stated fermion truncation and lists these additional freedoms. A soft dynamical H link would introduce two link-metric weights and four extra fermion-current coefficients at first covariant derivative order; it is a different action from the selected gauge weld.

## 5. Remote freedom is suppressed at high momentum but remains physical

For a massless edge with p>0, length L and far kinetic length k_F>=0, put z=p k_F. The exact far contribution to the Euclidean junction response is

\[
 r_+(p)=\frac{\tanh(pL)+z}{1+z\tanh(pL)},\qquad r_-(p)=r_+(p)^{-1},
\]

for the same or opposite source chirality at J and far. Both are positive. For any two nonnegative far loads,

\[
 |r_\pm(z_1)-r_\pm(z_2)|\le\frac{2}{\sinh(2pL)}.
\]

Thus distant symmetry breaking cannot recreate an arbitrary momentum-independent local junction splitting in this response: its contribution is exponentially small at high p. This follows from the analytic transfer identity, with independent direct-transfer node checks as verification.

At finite p the dependence is nonzero. For example, the allowed long-far up kinetic coefficient satisfies

\[
 \frac{\partial r_{l,+}}{\partial k_{F,u}}
 =\frac{p\operatorname{sech}^2(p\ell_l)}{[1+p k_{F,u}\tanh(p\ell_l)]^2}>0.
\]

There is also a direct pole statement. In fixed trace-domain variables the normal spectral problem is a Hermitian generalized eigenproblem with positive weight. On a differentiable isolated eigenvalue branch,

\[
 \frac{d m_n}{d k_F}
 =-\frac{m_n\|x_{F,n}\|^2}{\|\psi_n\|_{\rm augmented}^2}.
\]

For a positive pole with nonzero far trace this is strictly negative. At alignment and nonzero bridge, a zero far trace in the coupled channel would, through its natural row and the first-order bulk equation, force the whole eigenfunction to vanish. The positive channel poles therefore move with their permitted far kinetic weights. Degenerate symmetry copies are handled by the corresponding variation form on their eigenspace; zero modes remain zero.

This is an analytic sensitivity result in the new domain. It does not infer a physical pole change solely from a changed propagator residue, and it does not assume the new vacuum stays fixed under those variations.

Full interval characteristic functions retain their far cap factors, including the chiral zero factors. The exponential response bound does not make arbitrary far-coefficient vacuum-energy differences ultraviolet finite: their caps contain far-local terms. The [propagation analysis](PROTECTED_PARENT_JUNCTION_2026-09-09_PROPAGATION.md) provides the transfer signs, caps, matrix bound and spectral-variation proof.

## 6. The quantum protection question is narrower and better posed

At the hard weld, opposite junction source chiralities contribute opposite H anomaly tensors under the same actual gauge value. The far Pati-Salam and Standard Model plus sterile chiral packages have vanishing local anomaly polynomials. These are the relevant local representation checks; they do not construct the full regulator or determine global quotient and parity-anomaly data.

A soft independently gauged H_s x H_l link would have separate nonzero junction anomaly polynomials even though their diagonal restriction cancels. It needs its own inflow or Wess-Zumino analysis. The distinction is why the primary construction specifies a genuine diagonal gauge boundary condition. Boundary-local anomaly issues cannot generally be settled from integrated four-dimensional cancellation alone; explicit orbifold examples show the limitation. [Scrucca, Serone, Silvestrini and Zwirner, Anomalies in orbifold field theories](https://arxiv.org/abs/hep-th/0110073).

The achieved statement is exact classical symmetry exclusion of non-universal local junction tensors in the declared class. A local quantum regulator obeying the corresponding Ward identities could protect this exclusion. Global anomalies, an interacting regulator, the scalar/PQ/gravity completion and all remaining matching coefficients are separate obligations.

## 7. Evidence and the next decision

The [checker](PROTECTED_PARENT_JUNCTION_2026-09-09_CHECKS.py) and [result](PROTECTED_PARENT_JUNCTION_2026-09-09_RESULT.json) record **41 passing controls**: thirty-five algebraic, transcription and response controls, plus six preservation checks. The response controls include twenty-four direct two-by-two transfer comparisons at the registered nodes, with maximum numerical discrepancy about 7.25 x 10^-71 at seventy-digit precision. These comparisons are not directed enclosures; the continuum response bound and domain results have separate analytic arguments. Source and input SHA-256 hashes are recorded. The [independent review](PROTECTED_PARENT_JUNCTION_2026-09-09_REVIEW.md) assesses the proof and scope.

The immediate scientific decision is now whether this specified module can select a stable electroweak-broken Wilson background without a prescribed angular selector. A new registered full gauge/fermion one-loop angular calculation could answer that limited question after fixing the remaining inputs. It must use the new domains and retain every cap and gauge partner. Any candidate observable relation would then need to survive allowed changes of the remote coefficients; a successful single parameter choice would not establish inevitability.

If the goal is instead to eliminate the remaining junction coefficients first, the concrete stronger hypothesis is that J is an artificial seam inside one smooth parent region. A derived transparent fermion matching law would then replace the physical defect action. Gauge welding alone has not made that stronger assumption and does not remove the far coefficients. This is an identified possible successor, not a second construction silently added to the present result.
