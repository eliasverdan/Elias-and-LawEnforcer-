# Gauge-completed equivariant instanton gate

## Executive result

The proposed binary-tetrahedral BPST computation cannot produce the required
Wilson-charged generation vertex.  This is a representation-theoretic
obstruction, not a missing normalization:

\[
 W_\infty=\mathbf 1_0\oplus3\mathbf 1_1,
 \qquad
 \operatorname{tr}_{W_\infty}(g)=1+3\omega
 \quad(gQ_8\neq Q_8),
 \qquad \omega=e^{2\pi i/3}.
\]

The character is nonreal and the representation kills $Q_8$.  By contrast,
the character of every finite-dimensional $SU(2)$ representation is real,
and the defining BPST inclusion is nontrivial on $Q_8\subset T^*\subset
SU(2)$.  Therefore no embedded $SU(2)\to SU(4)$ BPST instanton has the
required asymptotic framing.

There is, however, a genuine affine-$E_6$ Kronheimer--Nakajima replacement.
Its generic-stability quiver variety is nonempty, but it has real dimension
$24$; it is neither the old BPST saddle nor a canonically isolated point.
Consequently the earlier $S^3/\mathbb Z_3$ orientation volume cannot be its
collective-coordinate Jacobian.  The normalized microscopic boundary vertex
is still not computed.

## 1. Exact framing obstruction

Let the three one-dimensional quotient characters of
$T^*/Q_8\cong\mathbb Z_3$ be $\mathbf1_0,\mathbf1_1,\mathbf1_2$.  The
Wilson background needed for the charged generation arm is

\[
 \rho_W=\mathbf1_0\oplus3\mathbf1_1
 \quad\text{or its conjugate}\quad
 \bar\rho_W=\mathbf1_0\oplus3\mathbf1_2.
\]

For an $SU(2)$ element with eigenvalues $e^{\pm i\theta}$, every irreducible
character is

\[
 \chi_{\mathrm{Sym}^n}(\theta)
 =\frac{\sin((n+1)\theta)}{\sin\theta}\in\mathbb R.
\]

Sums of such characters remain real.  But on a generator of the quotient,
$\chi_W=1+3\omega\notin\mathbb R$.  This proves:

**Proposition 1.**  There is no homomorphism obtained from an embedded BPST
$SU(2)$ representation whose restriction to $T^*$ is $\rho_W$ or
$\bar\rho_W$.

This closes the saddle used in the provisional boundary-vertex calculation.
The finite-group Schur average for the defining BPST doublet is valid in its
own sector,

\[
 \frac1{24}\sum_{g\in T^*}g_{ai}\bar g_{bj}
   =\frac12\delta_{ab}\delta_{ij},
 \qquad
 \frac1{24}\sum_{g\in T^*}g_{ai}g_{bj}
   =\frac12\epsilon_{ab}\epsilon_{ij},
\]

but it normalizes the wrong asymptotic framing.

## 2. Correct affine-$E_6$ instanton data

Use the affine-$E_6$ node convention with central node $0$ and arms
$0-1-2$, $0-3-4$, $0-5-6$.  Its null root is

\[
 \delta=(3,2,1,2,1,2,1).
\]

Choose node $2$ as the trivial one-dimensional representation and node $4$
as the charged character $\mathbf1_1$.  The framing and $SU(4)$ Chern
vectors are

\[
 w=(0,0,1,0,3,0,0),\qquad
 u=(0,0,4,0,0,0,0).
\]

The affine Cartan equation $Cv=w-u$ has the integer family

\[
 v=(0,-1,-2,1,2,0,0)+n\delta.
\]

The least componentwise nonnegative member is

\[
 \boxed{v_{\min}=(6,3,0,5,4,4,2)}.
\]

Its formal quaternionic dimension is

\[
 d_{\mathbb H}=w\cdot v-\frac12v^TCv=6,
 \qquad d_{\mathbb R}=24.
\]

### Constructive non-emptiness

Starting from highest Dynkin labels $w$, application of $f_i$ changes the
labels by $-C_{\bullet i}$.  Gate 316 finds a sequence of $24$ lowerings,
using node $i$ exactly $v_i$ times, such that the current $i$-label is
positive at every step and the final labels are $u$.  Integrability of each
$sl_2$ string makes every lowering nonzero.  Thus the weight $w-Cv=u$
occurs in the integrable highest-weight module.

One explicit sequence is

\[
 4,3,0,1,4,3,0,4,3,5,0,1,5,0,3,4,6,5,0,1,3,0,5,6.
\]

By Nakajima's quiver-variety realization of that module, the corresponding
Lagrangian variety, and hence the ambient generic-stability quiver variety, is
nonempty.  This proves existence in the mathematical quiver problem; it does
not yet prove that the $Y^{14}$ boundary conditions select the same stability
chamber.

The conjugate Wilson branch is obtained by interchanging the two charged tips.
It has the same dimension and conjugate discrete data.

## 3. Collective-coordinate consequence

The stabilizer of $\rho_W$ in $SU(4)$ is

\[
 S(U(3)\times U(1)),
\]

so the elementary gauge-orientation orbit is

\[
 \frac{SU(4)}{S(U(3)\times U(1))}\cong\mathbb{CP}^3,
 \qquad \dim_{\mathbb R}=6.
\]

This already disagrees with the three-dimensional $S^3/\mathbb Z_3$ BPST
orientation used provisionally.  More importantly, the complete quiver moduli
space has formal dimension $24$, leaving eighteen further real collective
directions before any boundary lifting.  A complete coefficient requires:

1. matching the $Y^{14}$ boundary/ALE data to a definite FI/stability chamber;
2. specifying the boundary functional that selects or lifts a saddle locus;
3. deriving the quadratic fluctuation operator and its zero-mode exclusions;
4. computing the induced measure and determinant on the selected locus.

None of those data is fixed by the existing bare construction.

## 4. APS phase: nontrivial but not a CKM/PMNS phase

The exact eta values are

\[
 \eta_0=\frac{167}{144},\qquad
 \eta_1=\eta_2=-\frac{25}{144},\qquad
 \rho_{1,2}=\eta_{1,2}-\eta_0=-\frac43.
\]

With the determinant convention
$\exp[-i\pi\rho/2]$, each charged arm acquires

\[
 e^{-i\pi\rho_1/2}=e^{-i\pi\rho_2/2}=\omega.
\]

Changing orientation or determinant convention conjugates this root of unity,
but cannot split the two charged arms.  The conjugate saddle supplies
$\bar\omega$, and an instanton/anti-instanton pair is real at zero theta
angle.  Within a Yukawa sector the common phase cancels from $YY^\dagger$.
It therefore supplies neither a relative Galois-odd coefficient nor a
Jarlskog invariant.

This corrects the earlier broad statement that the normalization is simply
real: the determinant may carry a discrete phase, but the phase is common and
phenomenologically inert for mixing.

## 5. Gauge carriers and species coefficients

The gauge-completed Dirac vertex can use the multiplicity-one carriers

\[
 H_1\sim(\mathbf1,\mathbf2,\mathbf2),\qquad
 H_{15}\sim(\mathbf{15},\mathbf2,\mathbf2),
\]

because

\[
 \bar{\mathbf4}\otimes\mathbf4=\mathbf1\oplus\mathbf{15}.
\]

For the $B-L$ adjoint direction
$\operatorname{diag}(1,1,1,-3)$, the real Clebsch coefficients are

\[
 y_q=y_1+y_{15},\qquad y_\ell=y_1-3y_{15}.
\]

This is a genuine mechanism for separating quark and lepton channels, but it
does not predict the ratio: $y_1/y_{15}$, the two bidoublet profiles, and the
existence of the $15$-carrier in the chosen microscopic branch must still be
matched.

For the present residue assignment

\[
 (r_u,r_d,r_e,r_\nu)=(0,1,0,2),
\]

the canonical radial generation projections are

\[
 \Pi_0=0,\qquad
 \Pi_1=\sqrt{\frac{39}{334}}S_{01},\qquad
 \Pi_2=\sqrt{\frac{39}{334}}S_{02}.
\]

Thus the single charged field supports the down and neutrino arms, with equal
norm, while the up and charged-lepton supports vanish.  It cannot populate all
four Yukawa operators by itself.

## 6. Final decision

The completed gate establishes three positive results:

1. the correct Wilson-framed affine-$E_6$ quiver variety is constructively
   nonempty at generic stability;
2. its minimal dimension vector and real dimension are fixed exactly;
3. the APS phase and singlet/adjoint species Clebsches are fixed exactly.

It also establishes three obstructions:

1. the embedded BPST saddle used in the provisional coefficient is impossible;
2. the genuine moduli space is $24$-dimensional and not canonically isolated;
3. neither the determinant phase nor the single charged generation field gives
   the missing four-species complex Yukawa structure.

Accordingly, the boundary-EFT route remains mathematically real but does not
yet yield a microscopic Yukawa coefficient.  In the strict bare theory the
coefficient is still zero.  A positive completion now requires new
$Y^{14}$-intrinsic data selecting the physical stability chamber and lifting
the $24$-dimensional moduli space.  Without that new input, continuing to
evaluate the old BPST integral would be computing the wrong object.

## Reproducibility and source

The executable audit is
`scripts/316_gauge_completed_equivariant_instanton_gate.py`; it passes
$67/67$ checks.

The ALE-instanton/quiver correspondence and highest-weight realization used
here are standard results of the Kronheimer--Nakajima/Nakajima framework; a
direct modern primary reference for the ALE instanton framing and affine-McKay
quiver data is H. Nakajima, *Instantons on ALE spaces for classical groups*,
arXiv:1801.06286, <https://arxiv.org/abs/1801.06286>.  The highest-weight
geometry is developed in H. Nakajima, *Quiver varieties and tensor products*,
arXiv:math/0103008, <https://arxiv.org/abs/math/0103008>.
