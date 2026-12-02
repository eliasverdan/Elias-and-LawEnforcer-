# Angular derivatives of the current lepton magnitude functional

7 September 2026. This unnumbered proof concerns the same pinned v2 charged
and neutral Card, exact large-W trajectory, and action multiplicities as
`CONTINUOUS_DETERMINANT_PROOF_2026-09-07.md`. Frozen evaluators and earlier
notes are unchanged. The new checker validates rational constants and exact
matrix transcriptions; finite samples do not choose any bound.

## 1. Result and scope

Put
\[
 U_s(\theta)={1\over8\pi^2}\int_0^\infty q^3\Xi_s(q,\theta)dq,
 \qquad\Xi_s=-2R_{e,s}-R_{N,s}.
\]
Here \(0<s=W_0/W\le1\), and \(U_0\) uses the actual limiting matrices of
`LARGE_W_ACTUAL_LIMIT_2026-09-07.md`, not a large finite-W proxy.

**Theorem.** Every \(U_s\), including \(U_0\), is globally \(C^3\) in the real
angle. Angular differentiation through the radial integral is valid through
order three. These derivatives converge uniformly as \(s\downarrow0\).
For \(j=1,2,3\) and \(q\ge24\), uniformly in s and theta,
\[
 |\partial_\theta^j\Xi_s(q,\theta)|\le C_j e^{-2q},
 \qquad (C_1,C_2,C_3)=(952,1120,1456).                 \tag{1}
\]
For \(0<q\le1\),
\[
 \begin{split}
 |\Xi_s'|&\le1944/q,\\
 |\Xi_s''|&\le972/q+25920/q^2,\\
 |\Xi_s'''|&\le486/q+39366/q^2+708588/q^3.             \tag{2}
 \end{split}
\]
These are integrable after multiplication by \(q^3\), even at angles with
massless q=0 modes. No positive uniform mass gap is assumed.

Let \(E(s)\) be the explicit uniform function-value error in equation (26)
of the actual-limit proof, and let \(M\) be the explicit common upper bound
on \(\|U_s'''\|_\infty\) in section 7 below. Then
\[
 \begin{split}
 \|U_s'-U_0'\|_\infty&\le{4\over3}M^{1/3}E(s)^{2/3},\\
 \|U_s''-U_0''\|_\infty&\le{14\over3}M^{2/3}E(s)^{1/3}.             \tag{3}
 \end{split}
\]
In particular their respective rates are
\(O(s^{2/3}\log^{10/3}(1/s))\) and
\(O(s^{1/3}\log^{5/3}(1/s))\). The constants are conservative; these bounds
are not practical certified evaluations of a curvature or a minimum.

This proves differentiability and derivative convergence for the current
**lepton magnitude functional**. It does not select a phase/Pfaffian branch,
include other sectors, prove C4, derive a physical Card, or establish a
vacuum or scalar mass.

## 2. Why a different infrared representation is needed

The earlier proof gives \(\|F_s^{-1}\|\le8/q\) for the appropriately
normalized complete junction matrix, but its mixed-polarization long Weyl
response can grow at small q. Bounding derivatives of that response and
inverses separately loses cancellations between its poles and the cap
determinant. We instead keep additional endpoint variables. The resulting
finite matrix has a positive Hermitian part proportional to q and bounded
angular vertices. All added determinant factors are angle-independent.

The earlier proof supplies exactly the needed Card inequalities:
\(K_0\ge I/8\), far kinetics \(Z\ge I/12\), long masses \(|m|\le1/2\),
long length 1, complex symmetry of the neutral mass, and the charged bridge
sign anticommutation. The high response is positive at every q and s. Its
angle independence is preserved throughout the following construction.

## 3. An exact positive extension of the long edge

Use common-left values at both long endpoints, with
\(u=(L_J,L_F^{\rm rot})\) and conjugate boundary values
\(y=(-R_J,R_F^{\rm rot})\). The fixed-mass transfer is
\(\left(\begin{smallmatrix}A&B\\B&D\end{smallmatrix}\right)\), with positive
commuting diagonal A,B,D and \(AD-B^2=I\). With the actual Wilson rotation U,

\[
 H_\theta=\begin{pmatrix}AB^{-1}&-B^{-1}U^\dagger\\
                         -UB^{-1}&DB^{-1}\end{pmatrix},
 \qquad y=H_\theta u.                               \tag{4}
\]

The long doublet and singlet masses coincide, so U commutes with A,B,D.
Thus \(H_\theta=V_\theta H_0V_\theta^\dagger\),
\(V_\theta=\operatorname{diag}(I_6,U)\). On each family component H0 has
determinant 1 and trace \(2\kappa\coth\kappa/q\), where
\(\kappa=\sqrt{q^2+m^2}\). Since
\(x\coth x\le x+1\) and \(\kappa\le q+|m|\),

\[
 {q\over2(q+3/2)}I\le H_\theta\le{2(q+3/2)\over q}I.               \tag{5}
\]

Consequently \(qI/5\le H_\theta\le5I/q\) for q<=1, and
\(qI/51\le H_\theta\le51I/q\) for q<=24.
Choose a=1/10 in the first window, or a=1/102 in the second, and define

\[
 R_0=(qH_0-q^2aI)^{1/2},\qquad R_\theta=R_0V_\theta^\dagger,
 \qquad
 E_\theta=\begin{pmatrix}qaI&R_\theta^\dagger\\
                         -R_\theta&qI\end{pmatrix}.              \tag{6}
\]

The square root is the positive one; it depends on q but not theta. The
Schur complement of the last twelve variables is exactly Htheta. Moreover
\(\operatorname{Re}_H E_\theta=\operatorname{diag}(qaI,qI)\).
Because \(\|U^{(j)}\|=2^{-j}\),

\[
 \|E_\theta^{(j)}\|=\|R_\theta^{(j)}\|
 \le \begin{cases}\sqrt5/2^j,&q\le1,\\
                   \sqrt{51}/2^j,&q\le24,
       \end{cases}\qquad j\ge1.                    \tag{7}
\]

The equality of the two norms follows because the differentiated block has
off-diagonal entries R' and minus its adjoint. No derivative of a numerical
eigendecomposition enters the proof.

## 4. Attach the actual boundary action and recover the frozen determinants

For clarity an explicit charged variable ordering is:

* the twelve original physical junction variables, high first and long
  \((R_{Jd},L_{Js})\) second;
* three supplementary \(L_{Jd}\), six far left values \((L_{Fd},L_{Fs})\),
  and three physical \(R_{Fs}\);
* the twelve auxiliary variables in (6).

This gives a 36 by 36 matrix \(\mathcal F_{e,s}\). The twelve common-left
variables in (6) are \((L_{Jd},L_{Js},L_{Fd},L_{Fs})\), of which LJs was
already present among the physical junction variables. Attach the far terms
\(qZ_d\) to LFd and \(qZ_s\) to RFs. The canonical skew couplings are

\[
 F_{L_{Jd},R_{Jd}}=I,\quad F_{R_{Jd},L_{Jd}}=-I,
 \qquad F_{L_{Fs},R_{Fs}}=-I,\quad F_{R_{Fs},L_{Fs}}=I.             \tag{8}
\]

Their equations say, respectively, that the common-left bulk normal is
-RJd and that LFs+qZs RFs=0. The LF d equation is RFd+qZd LFd=0. These are
the actual v2 far and junction polarizations. Add the positive high response,
the positive junction kinetic form, and the charged bridge after the same
chirality row multiplication used in the continuous determinant proof. That
bridge is skew-Hermitian. Eliminating the added variables gives exactly
\(\chi K_c\), including the original mixed long W response.

For the neutral matrix first take the edge-only 36-dimensional extension
and its transpose. Reorder the 24 physical junction variables first, apply
the existing S2 transformation on those physical variables, and leave the
48 added variables alone. Finally add the original physical block
\(\left(\begin{smallmatrix}qK&\bar M\\-M&qK^T\end{smallmatrix}\right)\).
The resulting 72 by 72 matrix \(\mathcal F_{N,s}\) has Schur complement
exactly the neutral accretive matrix of the earlier proof. Complex symmetry
of M is precisely what makes its contribution skew-Hermitian.

These Schur operations also retain the cap. To see the determinant
bookkeeping without assuming cancellation, (4) is obtained by changing
the long transfer variables from (LJ,RJ) to (LJ,LF), whose Jacobian is B.
This B is independent of theta. The far rotations have determinant 1;
the added R variables are attached by identity couplings (8); the
auxiliary determinant in (6) is q^12; and the eliminated high denominator
is angle-independent. Thus all factors between the enlarged charged
determinant and the original matching determinant are theta-independent.
The neutral construction duplicates this factor. Equivalently, subsequent
elimination to the junction produces one long cap factor in the charged
sector and two in the neutral sector, just as in the earlier exact
factorizations. In particular

\[
 R_{e,s}=\Delta_\theta\log|\det\mathcal F_{e,s}|,
 \qquad R_{N,s}=\Delta_\theta\log|\det\mathcal F_{N,s}|.            \tag{9}
\]

The executable independently reconstructs these Schur complements and
compares the full ratios to both frozen determinants. Those comparisons
check the transcription; the elimination just given is the identity.

Rescale only the six original high physical junction variables by s^-1/2,
and do the same in both neutral copies. The junction kinetic form then
becomes its base Card form. No other added variable is rescaled. The
positive high response and skew high masses cause no loss. Every
supplementary variable has either the qa kinetic in (6), the q auxiliary
kinetic, or a far kinetic at least q/12. It follows that

\[
 \|\widehat{\mathcal F}_{e,s}^{-1}\|,
 \|\widehat{\mathcal F}_{N,s}^{-1}\|
 \le \begin{cases}12/q,&q\le1,\\102/q,&q\le24.\end{cases}         \tag{10}
\]

The angular vertices (7) are unaffected by this rescaling. Equations
(7),(9),(10) are uniform in the exact family, even when a normalized high
Majorana coefficient diverges as s^-1.

## 5. Derivative representations and infrared bounds

For any of the invertible enlarged matrices A define Bj=A^-1 A^(j).
The derivatives of log magnitude are the real parts of

\[
 \operatorname{tr}B_1,\qquad
 \operatorname{tr}(B_2-B_1^2),\qquad
 \operatorname{tr}(B_3-3B_1B_2+2B_1^3).             \tag{11}
\]

The reference determinant at theta=0 is constant during differentiation.
The action-weighted dimension is \(2(36)+72=144\). Insert (7),(10) into
(11), using \(\sqrt5<9/4\). For the squared first vertex in the second
derivative one may use its sharper exact bound \(5/4\). This gives precisely
(2). In particular no inverse cap was differentiated separately.

For 0<delta<=1 the omitted normalized infrared derivative tails are bounded by

\[
 \begin{array}{ll}
 j=1:&648\delta^3/(8\pi^2),\\
 j=2:&(324\delta^3+12960\delta^2)/(8\pi^2),\\
 j=3:&(162\delta^3+19683\delta^2+708588\delta)/(8\pi^2).
 \end{array}                                                     \tag{12}
\]

The estimates allow zero modes at the endpoint q=0. They apply to ordinary
improper radial integrals; assigning a value to an unprimed log determinant
at the single endpoint is unnecessary.

## 6. Ultraviolet angular tails

Use the earlier exact growing/decaying long-transfer factorization
\(D_\theta=L_\theta(I+E_\theta)\),
\(N_\theta=L_\theta(T_0+F_\theta)\), where det Ltheta is angle-independent.
In this section E,F mean the small return matrices, not extension (6).
All their angular dependence is a conjugation by U between fixed matrices.
Since its generator has norm 1/2, the commutator estimate gives

\[
 \|E_\theta^{(j)}\|,\|F_\theta^{(j)}\|
 \le\epsilon=14e^{-2q},\quad j=0,1,2,3,\quad q\ge24.
\]

The previous proof gives epsilon<=1/18 and ||W||<=5/4. Differentiate
\((I+E)W=-(T_0+F)\) successively. The inverse norm is <=18/17, so

\[
 \|W'\|\le(5/2)\epsilon,\quad
 \|W''\|\le3\epsilon,\quad
 \|W'''\|\le4\epsilon.                             \tag{13}
\]

For example the second recursion is
\(W''=-(I+E)^{-1}(F''+E''W+2E'W')\). The third has the corresponding
three-plus-three middle terms. The exact rational inequalities are checked
in the executable.

Applying (11) to I+E in dimension six bounds the first, second, and third
derivatives of log|det Dl| by respectively 7epsilon, 7epsilon, 8epsilon.
For the original full normalized junction matrices use their inverse norm
8/q<=1/3, their dimensions 12 and 24, and the vertices (13). Combining the
one charged/two neutral cap factors with the action weights yields (1).

Consequently the omitted UV tail of derivative j is at most

\[
 {C_j e^{-2Q}\over8\pi^2}
 \left({Q^3\over2}+{3Q^2\over4}+{3Q\over4}+{3\over8}\right),
 \qquad Q\ge24.                                    \tag{14}
\]

These are continuous half-line estimates, not finite-difference samples or
fits of a derivative envelope.

## 7. Global regularity and derivative convergence

For q<=24, use a=1/102 and the bounds
\(\sqrt{51}/2<4\), \(\sqrt{51}/4<2\), \(\sqrt{51}/8<1\). The third
derivative version of (11) gives the convenient common majorant

\[
 |\Xi_s'''|\le14688/q+35956224/q^2+19560185856/q^3.
\]

Thus a completely explicit common third-derivative norm bound is

\[
 M={1\over8\pi^2}\left[
 {14688(24)^3\over3}+{35956224(24)^2\over2}+19560185856(24)
 +1456e^{-48}\left({24^3\over2}+{3(24)^2\over4}+{3(24)\over4}+{3\over8}\right)
 \right].                                                       \tag{15}
\]

Any larger value, including the exact rational outward bound reported by
the checker using pi>3, can be substituted in (3). This coarse M is chosen
to make the theorem checkable, not to approximate the true third derivative.

For each positive q the actual limiting long Schur matrix and its inverse
exist. Its s-dependent correction is theta-independent; all angular
derivatives of the long response remain fixed. The explicit convergence of
the high Schur term therefore implies convergence of (11) through order
three, uniformly in theta on its compact period for fixed q. The common
integrable estimates above justify differentiation under the integral and
uniform convergence of the integrated derivatives by dominated convergence.
They also give continuity in theta, including at massless angles. This
establishes the C3 assertion and qualitative C3 convergence.

For the quantitative first/second derivative rates, let f=Us-U0. We have
||f||<=E(s) and ||f'''||<=2M. Centered finite differences and Taylor's
integral remainder give, for every h>0,

\[
 |f'|\le E/h+Mh^2/3,\qquad
 |f''|\le4E/h^2+2Mh/3.
\]

Choose h=(E/M)^(1/3) to obtain (3). The angle is globally defined and
periodic, so there is no interval-boundary restriction on h. This is a
proof using exact finite-difference inequalities, not a numerical derivative
estimate. The already proved E(s)=O(s log^5(1/s)) gives the displayed rates.
No rate for the third derivative is asserted.

One fully explicit choice is s=e^-N, epsilon=e^(-N/2), Q=N with N>=24 in
the actual-limit proof. Its equation (26) becomes

\[
 E\le {s^2(303+54N)\over8\pi^2}
 +{1\over\pi^2}\left[{27\over4}s^2N^4
 +s\left({144\over125}N^3+{18\over125}N^4+{3\over625}N^5\right)\right]
 +{1120s^2\over\pi^2}
 \left({N^3\over2}+{3N^2\over4}+{3N\over4}+{3\over8}\right).       \tag{16}
\]
The required smallness hypotheses follow for N>=24 from monotonicity of
N e^-N and the positive exponential-series lower bounds. The checker
records outward rational E bounds at several exact s=e^-N. It does not
quadrature-evaluate Us.

## 8. Actual zero modes and the limit of this regularity claim

The current charged bridges lambda_ell and lambda_e are invertible: exact
loaded-entry strict row diagonal dominance proves this without numerical
singular values. At q=0 the high response vanishes. Its junction equation
then forces the long physical sources (RJd,LJs) to vanish. At zero momentum
the long solutions obey LF=e^m LJ and RF=e^-m RJ, and the rotated far
projectors set RFd^rot=0 and LFs^rot=0. Therefore, if sin(theta/2) is nonzero,
the remaining long complementary components also vanish and bridge
invertibility forces the high sources to vanish.

At theta=0 modulo 2pi those far conditions place no restriction on LJd and
RJs. Their six amplitudes determine, through the invertible bridge equations,
six high source amplitudes. The physical charged q=0 kernel has dimension
six there. The same reasoning applies to the normalized exact limiting
equations. This agrees with the explicit q=theta=0 kernel in the
actual-limit construction. A positive uniform gap would therefore be an
incorrect premise for differentiating the functional.

The present proof covers these branches without choosing eigenvalue labels
or dividing by a q=0 determinant. Its fourth-order analogue has a possible
q^-4 majorant, whose q^3 radial integral is logarithmically divergent. Thus
this argument proves C3 and does not prove C4. To decide the exact Card's
C4 status requires the projected angular couplings and dispersion of its
zero-mode branches, including the neutral block; no C4 failure for this Card
is inferred just from a separate bare Wilson example. For instance, a
nonzero linear mass branch can generate theta^4 log|theta|, while a quadratic
mass branch behaves differently. The global C2 result and its convergence
rates do not depend on resolving that higher-order question.

## 9. Reproducibility and unresolved work

The checker verifies the complete hash chain of the continuous determinant
proof, pins the actual-limit note, validates all displayed rational constants,
checks bridge invertibility exactly, and implements the enlarged matrices and
their analytic vertices. Full determinant ratios and long Schur complements
are cross-checked at high precision. Diagnostic trace derivative values are
reported only after their defining matrices and exact bounds have been fixed.

Resolved: angular derivatives through order three, continuous IR/UV derivative
tails, global C2 including massless angles, and the first/second derivative
large-W convergence rates for the actual lepton magnitude functional.
Still separate: certified finite-band numerical integration, exact higher
zero-mode dispersions/C4 status, phases, other particle sectors, physical
coefficient selection, and conclusions about a complete potential minimum.
