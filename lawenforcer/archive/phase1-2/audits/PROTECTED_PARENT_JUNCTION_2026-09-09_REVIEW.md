# Independent review of the protected parent junction

9 September 2026. Read-only scientific review of the [main report](PROTECTED_PARENT_JUNCTION_2026-09-09.md), the frozen [registration](PROTECTED_PARENT_JUNCTION_2026-09-09_REGISTRATION.md), [domain construction](PROTECTED_PARENT_JUNCTION_2026-09-09_DOMAIN.md), [coefficient audit](PROTECTED_PARENT_JUNCTION_2026-09-09_COEFFICIENTS.md), [checker](PROTECTED_PARENT_JUNCTION_2026-09-09_CHECKS.py), [recorded result](PROTECTED_PARENT_JUNCTION_2026-09-09_RESULT.json), and [propagation derivation](PROTECTED_PARENT_JUNCTION_2026-09-09_PROPAGATION.md). No scientific calculation was rerun and no vacuum search was added. Current input/source hashes were independently compared with the recorded result.

**Disposition: no blocking error found within the declared classical quadratic scope.** The construction genuinely changes the junction domain so that H acts on every admitted local source. It therefore removes the five independent internal bridge splittings at J. It still permits independent operator strengths and remote boundary data. It does not establish a complete quantum theory, a stable Wilson vacuum or an observed relation.

## 1. The protected domain is the actual selected domain

The primary model is a hard diagonal H gauge weld with no physical junction sigma. Its gauge values and tangential connections agree at J; the variational fluxes add there. The short and long fermion traces remain independent and uniformly left/right sourced. Both uniform source projectors commute with all of H. The checker correctly distinguishes this from the far mixed projectors, which commute only with their admitted far reductions.

The old junction G reduction is explicitly moved to long far. Keeping the old long-far K instead would give a larger residual gauge group; the notes do not hide that change. The optional finite-stiffness sigma and the optional finite connector are explicitly different constructions. Neither is included in the primary field or determinant count.

The internal scalar commutant check is valid: distinct joint Cartan weights force a commuting matrix to be diagonal, and the connected generator graph makes all its diagonal entries equal. The six support-projector coefficient constraints have rank five, leaving their common scalar sum. This applies at the new H weld because its sources themselves are H modules. It did not apply at the old mixed junction.

## 2. Green forms and selfadjointness are supported by an analytic proof

The signs in the source maps agree with the physical first-order transfer: at J they are \((x_s,y_s)=(L_s,-R_s)\) and \((x_l,y_l)=(R_l,L_l)\); at far they are \((P_+L+P_-R,P_+R-P_-L)\). Their finite Green matrices have the required opposite outward signs.

For the Dirac operator, the boundary-state pairing cancels the complete bulk boundary form when \(B=B^\dagger\). More importantly, the written adjoint argument uses independently variable source and complementary traces to obtain the full adjoint domain. That establishes maximality, rather than inferring selfadjointness from formal Hermiticity alone. Positive K, a regular compact graph and bounded fixed background coefficients are explicit premises. The graph norm controls edgewise \(H^1\), giving compact resolvent after the finite-dimensional boundary sector is included.

The gauge form and the closed differential have the stated weighted value/flux domains. In particular, rho belongs inside the conormal flux, including the mixed hypercharge direction. The degree-one adjoint domain and the condition \(d^\dagger v\in\operatorname{Dom}d\) recover the normal/ghost pairing without an extra gauge-invariant zero-normal-value constraint at J.

These are constant/fixed-background quadratic operator statements. They do not transplant the previous nonlinear scalar/gravity/PQ existence theorem. The finite Green controls are transcriptions of the written proof, not substitutes for its domain and compactness arguments.

## 3. Gauge intersections, zero modes and anomaly scope

The index \(50-25-4-13=8\) follows from two unrestricted derivative maps and their independent linear trace constraints. The exact intersections give \((h_0,h_1)=(12,4)\) at aligned and opposite endpoints, and \((9,1)\) at the specified generic rotation. The continuum generic statement is supported by the written double-coset/orbit argument, rather than by one numerical angle. The four aligned tangent directions have the weak-doublet Casimir and squared hypercharge \(1/4\). Coincidence of these counts with older counts does not identify their metrics or determinants.

The complete zero-mode equations are correct, including \(\lambda=0\). The analytic exponential profiles extend the massless finite checks to the real scalar bulk masses admitted by the registration. They give one left mode on each plus direction and one right mode on each minus direction, hence eight of each per family. Positive kinetic coefficients affect their norms, not these aligned zero equations. No aligned vacuum stability is inferred.

The local anomaly checks correctly distinguish an opposite pair tested against one welded H gauge value from two separately gauged H values in the optional soft link. Individual finite cubic trace checks alone would not prove every anomaly tensor; the written representation-wise cancellations supply the relevant local polynomial argument. Global quotient anomalies, odd-dimensional parity/inflow data, and a compatible interacting regulator remain explicitly open.

## 4. The twelve-real count has the required truncation

The junction contributes two positive kinetic weights and one complex Dirac bridge: four real coefficients before passive phase quotients. The short far end contributes two positive kinetic singlets and long far contributes six, giving twelve boundary-fermion inputs.

This count assumes the stated common physical family symmetry, constant coefficient data, no additional boundary matter or spurions, no independent normal jets, and at most one covariant derivative in a bilinear. Opposite source chiralities exclude a cross vector kinetic term. Inequivalent far representations exclude cross Dirac masses; the retained family symmetry excludes the otherwise gauge-allowed sterile Majorana term. Field strengths count as two covariant derivatives, so Pauli terms have not been silently included or excluded using an ambiguous ordinary-derivative count.

The main report compares the old thirty and new twelve as coefficient coordinates before passive phase quotients. That is consistent: the old family-symmetric chart has eighteen real kinetic coordinates and six complex bridges; the new one has ten real kinetic coordinates and one complex bridge. The comparison is between explicitly changed successor modules, not an eighteen-parameter constraint imposed within an unchanged action. It does not mistake raw coefficient coordinates for independently measurable parameters after every field redefinition.

The audit correctly keeps bulk masses, lengths, factorwise gauge densities, boundary gauge/topological terms, higher operators and scalar-dependent functions outside the twelve. It also identifies the extra invariant currents present for a soft link but absent at the hard weld. H does not equate the two kinetic weights or relate them to a coefficient at another derivative order.

## 5. Transfer responses retain the caps

Both responses agree with the physical polarized transfer:
\[
 r_+=(\tanh(pL)+z)/(1+z\tanh(pL)),\qquad r_-=r_+^{-1}.
\]
Their denominators are positive for \(p>0,z\ge0\). The symbolic difference identities and positivity imply the continuum bound \(2/\sinh(2pL)\); the 24 multiprecision transfer comparisons check the transcription at the registered nodes. They do not prove a continuum bound independently.

The complete aligned plus-channel characteristic used by the checker has the correct cap factors, up to an irrelevant overall sign. Its linear zero coefficient is
\[
 L_s+k_{Fs}+k_{Js}+|\lambda|^2(L_l+k_{Fl})>0.
\]
This agrees with the aligned chiral kernel. A finite reduced J determinant without its opposite-chirality cap would miss that zero.

The response bound concerns distant data entering the junction response. Arbitrarily changing a far kinetic coefficient also changes far-local cap terms, so the note correctly declines to infer an ultraviolet-finite vacuum-energy difference from the response estimate alone.

## 6. Spectral sensitivity and what its sign check establishes

The written sensitivity proof uses a fixed trace-domain selfadjoint pencil \(A\psi=m\mathbb W(k_F)\psi\), with only the positive boundary weight varied. It gives
\[
 \frac{dm}{dk_F}
 =-m\frac{\|x_F\|^2}{\|\psi\|_{\mathbb W}^2}
\]
on a differentiable isolated eigenbranch. Degenerate blocks require their boundary-overlap matrix. The finite symbolic check confirms the sign after assuming a positive eigenvalue and a nonzero boundary trace; it does not prove the general variation formula.

For an isolated aligned channel with a nonzero bridge, the natural far row and first-order uniqueness show that a vanishing far trace would force both edges to vanish. Strict sensitivity therefore holds in that stated case. Other channels with no overlap with the varied support can remain unchanged; exact zero modes remain zero. The response derivative and this spectral theorem are new-domain statements. No old massive-pole or stable-vacuum witness is reused.

## 7. Evidence accounting

The result records 41 passing controls: 35 scientific/transcription/numerical controls and six input-preservation controls. The 35 are not 35 independent continuum or quantum theorems. The direct-transfer maximum discrepancy is approximately \(7.25\times10^{-71}\) at 70-digit working precision; it is a transcription residual, not a directed error enclosure.

The review's current read-only hash comparison found the checker source and all six recorded protected inputs unchanged. The scientific checker was not rerun during this review and no historical output was overwritten.

The module therefore passes its bounded construction target: an actual H-symmetric junction, explicit free variational domains, a reduced local coefficient algebra, and a demonstration that remote and derivative-order freedom remain. A fresh complete action and quantum/domain treatment would be needed before a vacuum/observable claim.

## 8. Final main-report read

The main report accurately states the 41-control accounting and separates local classical H protection from a demonstrated quantum Ward identity. Its pole sensitivity claim includes the necessary nonzero-overlap/isolated-channel qualifications and explicitly does not assume that a vacuum stays fixed as remote inputs change. The proposed next one-loop calculation is identified as a new calculation for this module after fixing its remaining inputs; it does not reuse old domains or assert a complete coupled vacuum. The stronger transparent-seam hypothesis is retained as a separate unimplemented alternative. No additional blocking scope issue was found in the final report.
