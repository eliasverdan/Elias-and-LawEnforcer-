# Independent review of the charged-fermion photon continuation and matching

8 September 2026. Reviewer: the separate vacuum-matching research agent. Reviewed [the new fermion note](PHOTON_FERMION_MATCHING_2026-09-08.md), its checker and result, the preserved historical response engine, and independently the bulk and natural source equations (11),(16) in [the actual graph action](FOUNDATION_ACTION_GRAPH_2026-09-07.md).

**Disposition: accepted within the explicitly stated matter-loop, local large-base, and finite matching prescription.** The initial 21 author controls and the final expanded **26-control** checker were independently rerun and passed. Additional direct action-ODE and radius controls are described below. A consequential dependency audit then confirmed that the physical continuation agrees with the already adopted **v2-installed** historical engine: the mismatch applies only to raw, untransformed v1. This is an independent physical rederivation of v2, not a newly discovered defect in the adopted v2 theory. No full interacting photon calibration, finite-torus observable, quantum vacuum, or UV result is inferred from this acceptance.

## 1. Boundary signs derived independently from the action

The actual spatial Dirac equation is

    -R'-MR=lambda L,    L'-ML=lambda R.

Thus at lambda=ip the transfer generator is G=[[M,ip],[-ip,-M]], and G²=M²+p². Exponentiating gives precisely the successor's C+MS, +ipS, -ipS, C-MS blocks. The action's source equation is y+Bx=lambda Kx. The far cap therefore uses y-ipKx=0, and the junction uses y+Bx-ipKx=0. These are the successor rows, with unchanged geometric polarizations. Independent finite differences in physical interval length at p=.1,.4,1.3 verified dT/dell=GT to tolerance 1e-8; this tests the differential equation rather than comparing two copies of the same closed expression.

There is a simple analytic explanation for why the historical real transfer cannot retain one uniform pK sign in its old rows. Rephase the raw right component by R_old=iR. This changes the correct off-diagonal pair +ipS,-ipS into the historical real pair +pS,+pS. But it acts differently on left and right source polarizations:

    left source:  x_old=x,  y_old=iy;
    right source: x_old=ix, y_old=y.

The physically transformed far equations consequently become

    left:  y_old+pKx_old=0;
    right: y_old-pKx_old=0.

The historical implementation uses the plus sign for both. Junction bridges must also transform with their source/complement maps. Rephasing the transfer alone cannot be a change of presentation of the current action.

An explicit one-interval counterexample strengthens the full-Card numerical negative control. Take a massless interval of length ell=1 with right sources at both ends, K_junction=0 and K_far=1/2. Then the initial complementary row sets L(0)=0. In the real-transfer variables, the historical far equation is

    -sinh(p)+(p/2)cosh(p)=0.

It has a positive root p=1.91500804815453748..., equivalently p/2=tanh(p). This would be a nonreal eigenvalue lambda=ip of the positive-norm self-adjoint physical operator. The correctly transformed row instead has magnitude sinh(p)+(p/2)cosh(p)>0 for all p>0; at the false historical root it is 6.63965277279029687.... Existence and uniqueness of the positive false root follow from concavity of tanh(p)-p/2, its positive derivative at zero and negative large-p limit. This is a comparison negative control, not a new selected field configuration.

The raw v1 historical files are preserved, appropriately. Their bare-contact checks and finite-p diagnostics cannot be promoted to physical Euclidean vacuum polarization without the chirality transformation. Crucially, [the existing v2 convention](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py) already supplies it: `wentzell_signed` negates the charged right-source slots `Z_short_PsiR`, `Z_long_Lm_1_2`, `Z_junction_long_ell`, and `Z_junction_high_e`. Those are precisely the slots required by the independent rephasing argument above. The apparent negative K entries are source-frame signs, not a change to the underlying positive physical augmented norm.

Independently compared the action-derived log determinant against the raw engine after installing this actual v2 function, for all three sectors, p=.01,.1,1,10 and theta=.7,1,1.8: **36 comparisons passed with zero binary64 difference**. The transform also accesses an unused neutral slot, supplied as an identity placeholder only in this charged comparison; that slot never enters either charged determinant. Dependency inspection confirms explicit v2 installation in the existing boundary-sign certificate, fermion derivative-background pilot, and v2 Pfaffian/relative-determinant consumers. These adopted v2 consumers are not invalidated by the raw-v1 counterexample. Claims about other individual historical outputs require checking their own import/installation path. The new matter-loop calculation and canonical-product derivation remain substantive even though the boundary-sign repair itself was already present in v2.

## 2. Complete product, spin multiplicity and charge factors

The current positive-K augmented operator is self-adjoint on its actual source domain. The chirality grading preserves K and anticommutes with its opposite-chirality bridge part, pairing nonzero signed masses. One pair supplies one four-dimensional charged Dirac species. The characteristic determinant is entire in the spectral parameter, of order at most one, with exactly the physical eigenvalue zeros; no cap divisor is taken. Its paired product normalized at p=0 therefore has log sum log(1+p²/m_n²). The order-one entire ambiguity is removed by evenness and the normalization; a hidden exp(cp²) factor is inadmissible.

The bare anchor's p^6 short-sector zero is three physical Dirac zero pairs, rather than six extra Dirac species. The three family copies are already included in the 24 by 24 determinant. The weights 1,4/3,1/3 correctly add q² and quark colour only. The direct current is diagonal in the full bulk-plus-boundary K norm; dropping the boundary current would break the ordinary Dirac-loop reduction.

The momentum subtraction coefficient -1/(2pi²), the Feynman weight x(1-x), and the low-momentum coefficient -1/(60pi²) agree: the latter uses integral_0^1 x²(1-x)² dx=1/30. The negative sign is the inverse-coupling screening sign. The finite tower interchange is controlled by sum m_n^-2<infinity; the characteristic evaluation itself omits no spectral tail. The numerical quadrature and binary64 input qualifications in the note are necessary and sufficient for the stated approximate output, not directed precision certification.

## 3. Relative angular normalization and frame factors

At zero spectral parameter the K rows vanish. Short-edge zero transfer is diagonal with invertible mass exponentials; eliminating its complementary variables with the invertible bridges leaves the six long angular source factors. Thus the ratio sin(theta/2)^6 is consistent with the exact boundary reduction, not a fit to selected angles. Independently evaluated all three sectors at b=.7,1,1.9 (nine controls) give this ratio to tolerance 1e-11. Since bulk and endpoint local data are fixed and flat Wilson transport only joins separated endpoints, their high-p relative normalization is angle-independent; the remaining transfer dependence is exponentially suppressed. This fixes the determinant component's relative normalization.

Combining six sine factors and charge sum 8/3 with the Dirac threshold -log(m²)/(12pi²) gives exactly -4/(3pi²) log[sin(theta/2)/sin(theta_ref/2)]. Its theta derivative and vanishing **relative** b derivative follow. The latter is not the absolute radion-photon insertion. Constant-frame Weyl conversion p_J=sqrt(b)p_E correctly appears both in the momentum loop and inverse-square sum. The note properly holds physical bulk masses and boundary K fixed while changing b.

The action already admits selected graph-nonlocal potential data; additional finite scalar/holonomy-dependent F² matching can alter the full angular comparison. Accordingly this result is accepted as the explicitly normalized charged determinant contribution. It does not determine the absolute +5.2383 correction required by empirical calibration.

The revised note's 256/512-node momentum table and radius finite differences also passed on independent rerun. The nonzero derivative approximately -0.1334216 at Q_E L0=.1 correctly changes both the graph lengths and the Einstein momentum while holding dimensional masses, K and bridges fixed. It is a derivative of the finite momentum-subtracted charged contribution, consistent with (and distinct from) the vanishing radius derivative of the angular relative Thomson threshold. The two-step finite difference is appropriately reported as a convergence diagnostic without a certified error enclosure.

## 4. Limits retained by this review

The external photon matter correlator uses a continuous four-dimensional momentum prescription and a positive charged gap. The finite compact-space stress equations from the vacuum study do not follow from this local large-base calculation. Neutral Real phases, other bosonic/ghost loops, nonlinear regulator restoration, gravitational contour, complete stationary-profile variations, and finite matching choices remain separate. The demonstrated physical rederivation and adopted-v2 equivalence support the new continuum matter-loop result. They neither validate raw-v1 finite-p outputs nor invalidate correctly installed v2 consumers, and they do not complete the quantum definition.
