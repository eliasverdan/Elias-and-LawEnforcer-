# Directed inverse-moment certificate and complete low-lepton count

8 September 2026. This new proof supplements the frozen Card and physical charged-domain derivation. No action or historical input is changed. The companion checker and result use this filename prefix. Root-existence brackets are independently implemented in `PREDICTION_ROOT_CERTIFICATE_2026-09-08.py` and its result.

## 1. Operator hypotheses and exact inputs

Use the actual positive augmented bulk/interface/endpoint Hilbert norm, adopted physical chirality convention, frozen decimal Card, and reference theta=b=1. The self-adjoint compact-graph Dirac operator has compact resolvent, linear counting growth, a gap at this reference, and a domain-preserving grading pairing its nonzero eigenvalues as plus/minus mu_n. Each pair is one physical complex Dirac species. The unreduced characteristic matrix has exactly those zeros with their spectral multiplicities. These are operator hypotheses already derived in `PHOTON_FERMION_MATCHING_2026-09-08.md`, sections 2--3; interval arithmetic does not independently prove them.

Writing M_E(p)=M_phys(i p), the normalized entire characteristic has order at most one and is even. Its Hadamard product is therefore

    det M_E(p) / det M_E(0) = product_n (1+p^2/mu_n^2).

Evenness removes the possible linear exponential; order one forbids a quadratic exponential. In particular, the positive full-tower moment S=sum_n mu_n^(-2) is finite. A determinant coefficient computed below is consequently a sum over all physical masses, rather than a finite graph-mode approximation or an arbitrarily subtracted response coefficient.

The new checker parses every JSON numeric token as a decimal string, divides the dimensionless bulk mass by its stated edge length, uses the declared long-length normalization for all boundary K matrices, and preserves the complex Hermitian bridge blocks. Source polarizations use exact integers 0 and +/-1; the Spin(5) angle uses directed interval sin/cos(1/2). The frozen Card SHA256 is recorded. Input decimal precision is treated as a definition of this selected Card, not as empirical parameter accuracy.

## 2. Interval Taylor construction

For diagonal bulk mass w and edge length l, define C0=cosh(w l), S0=sinh(w l)/w, with S0=l at w=0. The coefficient of p^2 in C=sqrt-functional cosh and S=sinh/k is

    C2 = l S0 / 2,
    S2 = (l C0 - S0)/(2 w^2),   or l^3/6 at w=0.

The Euclidean transfer coefficients are

    T0 = diag(C0+w S0, C0-w S0),
    T1 = [[0, i S0],[-i S0,0]],
    T2 = diag(C2+w S2, C2-w S2).

These are coefficients, not derivatives containing hidden factorials. Applying the actual source rotations, endpoint rows N=T21-i p K T11 and D=T22-i p K T12, and full junction rows yields M_E=M0+p M1+p^2 M2+.... No cap determinant is divided out. Expanding the log determinant gives the exact identity

    S = tr(M0^(-1) M2 - (M0^(-1) M1)^2/2).

At 65 decimal working digits, directed complex interval matrix inversion and multiplication certify the outward decimal enclosure

    55219.78896916825284754594138859
      <= S <=
    55219.78896916825284754594138860.

Both printed endpoints are explicitly checked to enclose the interval result by directed comparisons. Exact dyadic endpoint tuples are also recorded. Higher precision rounded diagnostics are marked as such and are not used as outward bounds. In particular the coarse exact inequality 0<S<55230 is certified. The imaginary interval contains zero, which is a consistency control; exact reality follows from the positive operator product, not from that numerical containment alone.

## 3. Why real determinant signs really imply roots

The independent root checker uses the entire physical transfer, replacing hyperbolic functions by sine/cosine where w^2-lambda^2<0. Its Card K matrices are Hermitian and can be complex. One must therefore justify exact reality before applying the intermediate value theorem; an interval imaginary part containing zero is insufficient.

Let J=[[0,I],[-I,0]]. The raw real edge transfer obeys T^t J T=J. The actual short left/right and long endpoint polarizations turn it into a real anti-symplectic transfer, T^t J T=-J, between junction and far source/complement coordinates. The long Spin rotation is symplectic and real. The sign of this identity does not affect preservation of Lagrangian subspaces.

On a regular source chart write T=[[A,B],[C,E]] and impose the far row y_f=lambda K x_f. Set N=C-lambda K A and D=E-lambda K B. The far graph is Hermitian Lagrangian because lambda is real and K=K*. Its pullback is y_j=-W x_j, W=D^(-1)N. Thus W=W*. Also, when B is invertible, E B^(-1) is real symmetric, since B^t E=E^t B. Therefore

    det D = det(E B^(-1)-lambda K) det B

is real. These chart conditions hold on an open set near small nonzero lambda for the actual Card: the short B blocks are nonzero multiples of lambda S, and the long B block is invertible at lambda=0 since cos(1/2) is nonzero. Any isolated chart singularities are removable in the entire unreduced determinant.

Eliminating the two complementary junction variables factors the full determinant, up to a constant real permutation sign, into det D_h det D_l times the determinant of

    [[-lambda K_h-W_h, bridge],
     [bridge*, -lambda K_l-W_l]].

This last matrix is Hermitian. The full characteristic is exactly real on the regular real patch, and real analyticity extends that identity across every singular chart and throughout the real axis. Consequently strict opposite real determinant signs in an interval do prove a physical root. Complex Card entries do not invalidate the sign argument.

## 4. Three brackets imply completeness, including multiplicity

The separate 70-digit directed determinant calculation gives strict sign changes in these disjoint decimal brackets:

| n | lower mu | upper mu |
|---|---:|---:|
| 1 | .005757447708 | .005757447710 |
| 2 | .008284624390 | .008284624393 |
| 3 | .009770543460 | .009770543463 |

There is at least one eigenvalue in each. Selecting one occurrence from each bracket consumes at least sum_n upper_n^(-2)>55212.57 of S. Thus every remaining occurrence, including a repeated eigenvalue in one of these brackets, contributes less than 17.43. Every such mass must exceed 1/sqrt(17.43)>.239. The conservative checker records the weaker exact consequences remainder<18 and any additional mass>.23.

The final checker explicitly verifies both the original weaker consequences and the sharper remainder<17.43 and gap>.239 bounds. The three bracketed eigenvalues are therefore the first three positive masses, each simple in the physical mass multiplicity used by the product. There is no omitted light even-multiplicity root. This is a full-tower completeness argument, not a sign scan elevated to a count. The first two brackets imply 1.43894044849<R0<1.43894044952. Their interval ratio is retained in the root result with exact dyadic endpoints.

For a specified observed central ratio R_obs and tracked relative pole corrections bounded by epsilon<1, common scale recalibration cancels in the ratio. The necessary condition is epsilon >= (R_obs-R0)/(R_obs+R0). With the registered central ratio 206.7682827, the certified R0 interval implies epsilon>.986. The experimental standard uncertainty is separate; it is not a deterministic data enclosure. Neither this inequality nor the spectral certificate supplies an all-sector quantum correction estimate.

## 5. Reproduction and scope

Run the inverse-moment checker first and the root checker second, because the latter records the exact result hash of the former. Five inverse-moment controls and sixteen combined root/count controls pass. They rely on directed mpmath interval arithmetic and the stated operator/product proof; no claim of a formally verified arithmetic library is made. The certificate resolves the numerical ordering issue for this selected classical operator. Finite matching, altered references, quantum self-energies, unstable-particle definitions and full interacting scattering remain outside it.
