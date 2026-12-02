# Physical charged-fermion photon matching on the complete graph spectrum

8 September 2026. Successor to the physical calibration and common regulator work. This note changes no selected action, Card, historical engine or old output. Its new implementation is [the checker](PHOTON_FERMION_MATCHING_2026-09-08_CHECKS.py), with [results](PHOTON_FERMION_MATCHING_2026-09-08_RESULT.json).

**Result.** The physical self-adjoint charged operator gives a complete tower photon vacuum polarization after one momentum subtraction. A chart-free transfer determinant computes it without a KK cutoff. For the newly declared conditional point theta=1, b=1, Q_E L0=0.1, all charged leptons and accepted up/down quarks contribute Delta Z_gamma=-0.2391826810 relative to Q_E=0. Their finite relative zero-momentum threshold between theta=1 and pi/2 is exactly +0.05249694994 in the specified relative prescription. Neither number determines the absolute Thomson coupling. Deriving this calculation independently verifies the existing chirality-corrected v2 continuation and reproduces the uncorrected historical v1 engine's failure as a physical Euclidean product. The successor uses the action-derived continuation below; it does not discover a new defect in the already corrected v2 theory.

## 1. Actual inputs and the local infrared prescription

Use [the compact action](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md), its accepted target equations (2),(4), [the physical evolution operator](FOUNDATION_EVOLUTION_FERMION_2026-09-07.md), and [the tree photon normalization](PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08.md). In L0 units, lengths are b/4,b; fixed physical bulk masses are diag(-1.2,0,1.2), diag(-1,.2,1.4), and the common long diag(-.15,.15,.45). Boundary K is fixed as b varies. The accepted quark target copies lepton kinetics, long masses and lambda_ell, but uses lambda_u=.05 diag(1,2,3) and lambda_d=.02[[3,1,i],[1,4,1],[-i,1,5]]. Three families are already inside each 24 by 24 characteristic matrix. Colour is the additional multiplicity three for each quark sector. Neutral Real/Pfaffian modes carry zero electric charge and are not inserted into this photon loop.

The photon is the actual constant graph generator Q. Its coupling to normalized modes is diagonal and universal because its current includes the entire bulk-plus-endpoint K norm. Consequently no overlap form factor or extra endpoint species enters this calculation. Deleting the endpoint current would invalidate the reduction to independent ordinary charged Dirac loops.

This is the flat, zero-temperature **local large-base prescription**: use continuous Euclidean four-momentum for a constant smooth background. It can be read as the limit of base torus periods and Euclidean time period tending to infinity with the physical charged gap fixed. No finite-volume identification with observed experiments is asserted. At theta in (0,pi), all selected bridges are invertible and the zero characteristic determinant below is nonzero, so this charged gap exists by compact resolvent. The singular theta=0 limit is excluded. The result is a perturbative matter contribution with nondynamical external photon; it does not define the gravitational contour or complete the interacting quantum theory.

The new numerical point theta=1 is an explicit additional conditional input, not a value selected by the old free w_* parameter. The comparison theta_ref=pi/2 is also declared here. The coefficient target and sigma are held fixed. Fermion Hessians are unaffected by the bosonic selector potential, so their relative determinant exists off shell; claims about a full off-shell bosonic effective action require all its selector Hessians as well.

At constant b the Jordan and Einstein momenta satisfy p_J=sqrt(b) p_E. Accordingly m_E=m_J/sqrt(b). Physical bulk mass parameters and K are held fixed in Jordan action units; replacing them by parameters divided by b would calculate a different family.

## 2. Derivation of the physical spectral continuation

The internal self-adjoint operator in the current source frame is

    D = -i tau_2 d/dx - tau_1 M
      = [[0,-d/dx-M],[d/dx-M,0]].                         (1)

Its eigenvalue equations at parameter lambda give the transfer

    T_lambda = [[C+MS, lambda S],[-lambda S,C-MS]],
    C=cosh(ell sqrt(M^2-lambda^2)),
    S=sinh(ell sqrt(M^2-lambda^2))/sqrt(M^2-lambda^2).     (2)

The quotient has its entire value ell when its argument is zero. This is matrix functional calculus; the selected masses happen to be diagonal. The physical Euclidean axis is lambda=i p, p real. The transfer then has off-diagonal entries +i p S and -i p S. Geometric left/right source polarizations and the actual theta/2 Spin(5) far rotation are copied from the historical source-map implementation. They are not changed by a phase convention affecting only one block.

At a far endpoint B=0, the current augmented spectral equation is y_F=lambda K_F x_F. If the polarized transfer is [[T11,T12],[T21,T22]], define

    N=T21-lambda K_F T11,   Dcap=T22-lambda K_F T12.       (3)

At the junction y=(lambda K-B)x, where B has the allowed Hermitian bridge blocks. Thus the complete characteristic matrix, in (x_h,x_l,y_h,y_l) order, is

    M(lambda) = [[N_h,0,D_h,0],
                 [0,N_l,0,D_l],
                 [-lambda K_h,Lambda,I,0],
                 [Lambda^dagger,-lambda K_l,0,I]].       (4)

No cap is divided out. A cap chart zero does not delete a mode. The complete action's first-order trace domain is used; no additional inter-edge continuity is introduced. Equations (1)-(4) follow from the actual spatial action and its positive augmented norm, so they are the physical continuation, not an arbitrary numerical stabilization.

**Historical counterexample.** For the unchanged lepton Card at theta=pi/2, the older `GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` gives

    log|det M_old(.1)|-log|det M_old(0)| = -0.33197125738425015.

A gapped self-adjoint mass product sum log(1+p^2/m_n^2) is strictly positive at p>0. Thus this older positive-real-p expression cannot be that physical product. Its simultaneous positive off-diagonal transfer entries, pK endpoint terms, and unmodified real bridge slots cannot simply be read as the current Euclidean continuation. A consistent variable transformation would have to transform the source, complementary and bridge rows together. The old bare/contact-free anchor did not test this issue. Its historical outputs remain preserved; no claim that their accepted diagnostics proved physical vacuum polarization is imported here. The new checker reproduces the counterexample and checks the corrected matrix against a full bare-spectrum counting anchor.

**Existing repair and precise dependency scope.** This is the same sign problem diagnosed in [the Wentzell anchor](GATE761B_LEPTON_WENTZELL_SIGN_ANCHOR_AUDIT.md). The existing [v2 convention](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py) already repairs the charged L/R implementation by negating the four right-handed Wentzell slots `Z_short_PsiR`, `Z_long_Lm_1_2`, `Z_junction_long_ell`, and `Z_junction_high_e` in the raw engine's API. These signed API entries are not negative physical Hilbert metrics. Rephasing the physical raw right component as R_old=i R takes (2) to its real-transfer convention; left and right source/complement pairs acquire different phases, producing exactly these chirality signs. The bridge blocks transform consistently between their opposite source chiralities. The new checker verifies equality of log determinants between (4) and the v2-installed engine at eight momentum/angle points in each of the three actual charged configurations.

The precise restriction is therefore on the **uncorrected** `GATE761A_QMINUS1_BOUNDARY_RESPONSE_ENGINE.py` when fed its unsigned loaded configuration, and the untransformed `GATE761A_COLOURED_BOUNDARY_RESPONSE_ENGINE.py` diagnostics, which call those rows. Their old numerical ratios, zero sets and cap bounds are not physical outputs of the current S2 by themselves. The charged bare weight anchor remains a valid multiplicity check on its declared zero-contact subproblem. Conversely `GATE761B_FERMION_DERIVATIVE_BACKGROUND_PILOT_CERTIFICATE.py` explicitly installs the v2 signs for charged and coloured configurations, and `GATE761B_V2_FERMION_RELATIVE_DETERMINANT_UV_IR_CONTRACT_CERTIFICATE.py` explicitly uses that v2 convention: this counterexample does **not** invalidate those corrected calculations within their own documented scopes. Their old raw quark target still differs from the accepted present override, and their limited diagnostics do not become complete physical photon matching without the new calculation. Neutral all-left/Nambu consumers use different frame corrections and need their own complete-carrier checks; their neutral results are not adjudicated by this charged test. The action-derived self-adjointness, local evolution, positive physical K, and existing current regulator construction are unaffected.

## 3. Exact complete spectrum reduction and convergence

Let F_s(p;theta,b)=det M_s(i p) for a single charge sector and one colour. Constant phase can be removed by F_s(0). The actual grading anticommutes with the self-adjoint D and preserves its source domain: K commutes with the grading and bridges connect opposite chiralities. Nonzero eigenvalues therefore pair as +/-m_n. Each pair supplies **one physical four-dimensional complex Dirac species**, not two. The two physical spin states give the ordinary Dirac loop weight; they do not double this mass product.

The finite graph with positive finite-dimensional endpoint augmentation has compact resolvent and first-order eigenvalue growth N_D(R)=O(R). In particular sum_n m_n^-2 converges. This follows equivalently from the interval H1 graph-norm estimate and finite endpoint augmentation; the endpoint dimension changes a finite counting offset, not the linear high-energy growth. The characteristic matrix is entire in lambda, of exponential type with polynomial endpoint factors. Its zeros with multiplicity are precisely the physical eigenvalues, since (4) is the unreduced eigenvalue boundary problem. Its evenness in p, nonzero value at p=0 and order at most one imply the canonical product

    L_s(p;theta,b) := log |F_s(p)/F_s(0)|
                    = sum_n log(1+p^2/m_J,s,n^2).         (5)

For clarity, the order-one Hadamard ambiguity is exp(a+c p); evenness removes c and normalization removes a. There is no permissible exp(c p^2) term. Thus the formula is an absolute momentum ratio, not a Wilson-ratio-only assertion. The zeros at theta=0 are excluded from (5).

The implementation evaluates the finite characteristic determinant directly, so **no spectral tail is omitted**. Convergence of the infinite representation is controlled by

    0 <= sum_{n>N} log(1+p^2/m_n^2)
       <= p^2 sum_{n>N} m_n^-2,                           (6)

and the inverse-square tail tends to zero. This is the analytic tail control for exchanging the complete spectrum and the Feynman integral, not a claim to have numerically certified individual KK roots. The asymptotic counting estimate supplies an O(1/N) bound after an ordered high-frequency comparison, but no numerical constant for that comparison is used by the determinant algorithm.

There is an independent count anchor. Set K and bridges to zero and bulk masses to zero, keeping the same graph and source polarizations. For nonzero p,p0 the code checks

    log|F(p)/F(p0)|
      = 6 log[sinh(p ell_s)/sinh(p0 ell_s)]
        +3 log[(sinh^2(p ell_l)+cos^2(theta/2))
                 /(sinh^2(p0 ell_l)+cos^2(theta/2))].      (7)

The first term includes three paired short chiral zero-mode Dirac species and their massive towers; the second includes the two long component towers in each family. This test uses an auxiliary limiting case only to validate multiplicity. All reported matching values use the actual nonzero K and accepted bridges.

## 4. Photon loop, finite subtraction and numerical result

Write the connection-normalized effective photon action as -Z_gamma(Q_E) f^2/4, with D=d+i q a and tree Z_gamma=17b/3. The ordinary Dirac loop kernel follows, for example, from [John McGreevy's QFT lecture notes, equations (1.64)-(1.65), PDF pages 60-61](https://mcgreevy.physics.ucsd.edu/w22/2022-215B-lectures.pdf). Translating its canonically normalized photon polarization to this inverse-coupling convention gives

    Delta Z_f(Q_E)-Delta Z_f(0)
       = -1/(2 pi^2) sum_s w_s integral_0^1 dx x(1-x)
           L_s(sqrt[b x(1-x)] Q_E;theta,b),               (8)
    (w_lepton,w_up,w_down)=(1,4/3,1/3).

These weights are q^2 times colour only; the three families and paired signed masses already appear in L_s. The sign is physical screening: the inverse electromagnetic coupling decreases at positive Euclidean momentum. Equation (6) and x(1-x)<=1/4 justify dominated interchange with the full tower. The finite subtracted matter graph is a transverse conserved-current correlator. Removing its regulator after subtraction does not claim nonlinear BRST restoration for every sector.

Differentiation at zero gives a new exact spectral sum rule,

    d Delta Z_f/d Q_E^2|_0
       = -1/(60 pi^2) sum_s w_s sum_n 1/m_E,s,n^2.        (9)

At theta=1, b=1 the computed sector sums, in L0^2 units, are approximately

| Sector | sum_n 1/m_E,n^2 / L0^2 | Unweighted Delta Z at Q_E L0=.1 |
|---|---:|---:|
| Charged lepton | 55219.78896917 | -0.0884069623183 |
| Up, one colour | 87179.66897096 | -0.0883586988009 |
| Down, one colour | 129309.09303684 | -0.0988923608651 |

Therefore

    sum_s w_s sum_n 1/m_E,s,n^2 = 214562.3786094 L0^2,
    d Delta Z_f/d Q_E^2|_0 = -362.3285694303 L0^2,
    Delta Z_f(.1/L0)-Delta Z_f(0) = -0.2391826810.         (10)

The last value cannot be approximated by the first Taylor term: the benchmark has much lighter charged poles than .1/L0. No measured lepton or quark mass is being identified here. No conversion using ML0=1 turns this into a controlled Planck-scale EFT prediction.

For combination with the gauge calculation, the same charged determinant gives the following momentum table; every entry is relative to the same theta=1,b=1 zero-momentum value.

| Q_E L0 | All charged fermions: Delta Z(Q_E)-Delta Z(0) |
|---:|---:|
| .01 | -.02531224487731 |
| .1 | -.23918268100787 |
| .5 | -.46117133616646 |
| 1 | -.57585536047700 |

The 256/512-node differences are below 6.6e-12. Varying b with the physical masses, K and bridges fixed and retaining the sqrt(b) Einstein-momentum conversion gives

    partial_b [Delta Z_f(.1/L0;b)-Delta Z_f(0;b)]|_b=1
        approximately -0.133421598.                     (10a)

Symmetric steps .001 and .0001 give -.1334216174474 and -.1334215975523. This is a finite-difference convergence check, not a certified derivative enclosure. It supplies a nonzero momentum-dependent radion insertion despite the zero radius derivative of the angular relative Thomson threshold below.

The inverse-square sum uses 35- and 55-digit mpmath differentiation of the exact determinant representation; transcription and precision controls agree. The matrices are loaded through the existing binary64 Card loader, so high internal precision is not a certificate of exact-decimal input rounding. The Feynman integral uses 64 and 128 Gauss-Legendre nodes. Their sector differences are 4.2e-13,2.1e-11,6.7e-11. These are convergence diagnostics, not directed enclosures. All reported digits above are numerical approximations. The exact product/tail result (5)-(6) is independent of this numerical qualification.

## 5. Closed-form relative Thomson threshold and radius derivative

At p=0, the endpoint K rows drop out, high transfer caps are invertible exponentials, and the invertible junction bridges force x_l=0 when eliminating the high boundary rows. The remaining long zero-transfer source block supplies one sin(theta/2) for each of six family/component source directions. Direct block elimination yields

    |F_s(0;theta,b)/F_s(0;theta_ref,b)|
       = [sin(theta/2)/sin(theta_ref/2)]^6.                (11)

All fixed mass exponentials, nonzero bridge determinants and b dependence cancel between the two angles. This explains why the raw engine happens to agree at zero even though its finite-p continuation fails. The angular relative determinant is normalized by its high-Euclidean-p limit one: local endpoint and bulk UV data are independent of the flat Wilson transport, and the remaining angle dependence has exponential long-interval suppression. Consequently the relative spectral logarithm in this prescription equals (11), without an unspecified angle-dependent polynomial normalization.

The Dirac threshold in the inverse-coupling convention is -(q^2/12 pi^2) sum log m_n^2. With the same declared local matching prescription at the two angles,

    Delta Z_f(0;theta)-Delta Z_f(0;theta_ref)
       = -4/(3 pi^2) log[sin(theta/2)/sin(theta_ref/2)],   (12)
    partial_theta Delta Z_f,relative
       = -2/(3 pi^2) cot(theta/2),
    partial_b Delta Z_f,relative = 0.                    (13)

At theta=1, theta_ref=pi/2, these are +0.05249694993685 and -0.1236447884044. The radius derivative is of the **relative angular threshold**, with the same b at both angles. It is not a statement that the individual renormalized threshold, massive spectra, finite-momentum response, or radion-photon quantum vertex is independent of b. The common Einstein rescaling also cancels in this angular relative quantity; its high-frequency relative normalization is one.

## 6. What this closes and what it does not

This computes all actual charged fermion towers in a finite one-loop photon momentum difference, their exact local slope, and a relative angular zero-momentum threshold with its derivative. It retains endpoint currents, physical spin counting, accepted unfitted quark overrides, all caps, and the fixed-physical-mass radius convention. Twenty-six controls pass, including a consequential historical-engine negative control and equivalence to the existing v2 repair.

It does not compute an absolute Thomson correction of +5.2383 required by the earlier physical calibration. That quantity includes a local F^2 matching constant and all other sectors. A local finite function of the admitted background coordinates multiplying F^2 can alter an angular comparison if the microscopic prescription allows/selects it; equations (12)-(13) are the minimal charged determinant contribution with the common relative prescription explicitly held fixed. Its gauge covariance does not select all such finite coefficients. The current action's Wilson selector is already nonlocal along the interval, so graph locality alone must not be silently invoked to ban every possible Wilson-dependent matching term in the final theory.

Finally, a photon two-point graph on zero field strength does not solve the vacuum equations. To calibrate a stationary quantum vacuum one still needs the complete effective potential/tadpoles, its finite potential matching data, and the full photon coefficient at that vacuum. The computations here give actual contributions to that problem, not its completion.
