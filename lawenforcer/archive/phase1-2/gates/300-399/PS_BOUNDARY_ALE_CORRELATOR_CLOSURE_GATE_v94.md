# Minimal Pati--Salam boundary/ALE correlator closure gate (v94)

## Executive result

The requested closure cannot be performed by one fixed-leg 1PI correlator.
The two vacuum operators have different source degree:

\[
 \operatorname{tr}Y=\operatorname{tr}(SS^\dagger)
 \quad\hbox{is quadratic in }S,
\]

whereas

\[
 Q(X):=(\operatorname{tr}X)^2-\operatorname{tr}X^2,
 \qquad X=H^\dagger H,\qquad H\sim\Delta\Delta,
\]

is quartic in the composite \(H\) and eighth order in the fundamental
\(\Delta\). Functional differentiation preserves external-leg number.
Consequently no homogeneous two-point, four-point, or eight-point vertex can
independently supply both coefficients.

There is, however, a canonical minimal **master correlator package** on one
affine-\(E_6\) localization problem:

\[
 \boxed{
 \left\{
 \Gamma^{(2)}_{S\bar S},\quad
 \mathsf P_-\Gamma^{(4)}_{H\bar H H\bar H},\quad
 \Gamma^{(4)}_{\Phi H_A\bar\eta_L\eta_R},\quad
 \Gamma^{(5)}_{\Phi\Phi H_A\bar\eta_L\eta_R}
 \right\},\quad A=1,15.}
\]

The new structural ingredient is the swap antisymmetrizer on
\(W\otimes W\), where \(W=(2_R,4)\):

\[
 \mathsf P_-=\frac{1-\tau}{2},\qquad
 Q(X)=2\operatorname{Tr}_{W\otimes W}
       [\mathsf P_-(X\otimes X)].
\]

This is Pati--Salam invariant, positive for \(X\succeq0\), and vanishes
exactly on the rank-at-most-one cone. It is therefore the smallest
gauge-canonical insertion that extracts the purity coefficient \(c\).
It also shows why a one-loop/single-trace calculation cannot close the
vacuum gate: the required term contains an independent double trace.

The same pointed field can produce two nonproportional generation supports
at successive insertion order. With

\[
 T=\sqrt{\frac{39}{334}}\,C_{0L},
\]

the one-field Dirac vertex carries \(T\), while the two-field vertex on the
same fermion line carries \(T^2\). The second tensor contains neutral and
both charged deck sectors, so the pair \(\{T,T^2\}\) passes the minimal
two-support/four-species support gate. But \(T\) and \(T^2\) commute and
share a kernel line. They cannot generate physical mixing or CP by
themselves. The oriented-deck coefficient remains a separate third gate.

Thus one **localization setup** could evaluate the complete package, but one
fixed-leg correlator cannot. The algebraic insertion target is now
constructively specified; its equivariant representative, the FI chamber,
torus lift, integration cycle, orientation, and the numerical reduced
amplitudes remain unmatched.

The exact audit is
scripts/321_ps_boundary_ale_correlator_closure.py.

## 1. Parent representations and source degrees

The transferred parent scalar fields are

\[
 \phi\in(2_R,\bar2_L,1),\qquad
 \Delta\in(2_R,1_L,4),\qquad
 \Sigma\in(1,1,1\oplus15).
\]

The generalized second-order Majorana carrier is

\[
 H_{\dot aI\dot bJ}
  =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}
 \in\operatorname{Sym}^2(2_R\otimes4)
 =(3_R,10)\oplus(1_R,6).
\]

The Dirac composite \(S\) is the gauge-covariant combination of
\(\phi,\widetilde\phi,\Sigma\) already entering the parent spectral
potential. Both

\[
 \operatorname{tr}(SS^\dagger)
 \quad\hbox{and}\quad
 Q(H^\dagger H)
\]

are Pati--Salam singlets, but they belong to different homogeneous pieces of
the 1PI source expansion:

| target | composite-field legs | fundamental charged-field order |
|---|---:|---:|
| \(\operatorname{tr}Y\) | \(S,\bar S\) | 2 |
| \(\operatorname{tr}X\) | \(H,\bar H\) | 4 in \(\Delta\) |
| \(Q(X)\) | \(H,\bar H,H,\bar H\) | 8 in \(\Delta\) |

This grading proves the fixed-leg single-correlator no-go. A mixed vertex
\(\operatorname{tr}Y\,Q(X)\) would have still higher order and does not
produce the two independent terms without assuming a further condensate.

The field content agrees with the beyond-first-order spectral Pati--Salam
classification, in which \((2,2,1)\), \((2,1,4)\), and
\((1,1,1+15)\) occur as fundamental scalar representations and the
additional Majorana carrier may be composite
(<https://arxiv.org/abs/1304.8050>).

## 2. Exact exterior-square construction of the purity insertion

Let \(W=\mathbb C^8\cong2_R\otimes4\), and let
\(\tau(u\otimes v)=v\otimes u\). For every endomorphism \(X\) of \(W\),

\[
 \operatorname{Tr}_{W\otimes W}(X\otimes X)
   =(\operatorname{tr}X)^2,
\]

and the swap identity gives

\[
 \operatorname{Tr}_{W\otimes W}[\tau(X\otimes X)]
   =\operatorname{tr}X^2.
\]

Hence

\[
 \boxed{
 Q(X)=
 \operatorname{Tr}_{W\otimes W}[(1-\tau)(X\otimes X)]
 =2\operatorname{Tr}_{\wedge^2W}(X\otimes X).}
\]

Because \(\tau\) commutes with \(g\otimes g\) for every
\(g\in SU(2)_R\times SU(4)\), this is a canonical Pati--Salam invariant;
no basis or arm orientation is selected. If the eigenvalues of \(X\succeq0\)
are \(\lambda_i\), then

\[
 Q(X)=2\sum_{i<j}\lambda_i\lambda_j\ge0,
\]

with equality precisely when \(\operatorname{rank}X\le1\).

The corresponding boundary/ALE coefficient is the antisymmetric-channel
projection of the connected four-\(H\) vertex:

\[
 c_\partial:=
 \operatorname{Coeff}_{\mathsf P_-}
 \left[
 \left.
 \frac{\delta^4\Gamma_\partial}
 {\delta H^\dagger\,\delta H\,
  \delta H^\dagger\,\delta H}
 \right|_0
 \right].
\]

Equivalently it is an eight-\(\Delta\) coefficient. This formula supplies a
well-defined insertion for equivariant localization without pretending that
its numerical value has already been evaluated.

### Why the single-loop shortcut fails

A connected cyclic loop with four \(H\)-vertices produces a single-trace
contraction proportional to \(\operatorname{tr}X^2\). The functions
\(\operatorname{tr}X^2\) and \((\operatorname{tr}X)^2\) are linearly
independent already on rank-one and equal-rank-two matrices. The desired
\(Q\) therefore requires a two-particle/two-copy contraction, a non-planar
or exchanged channel, or an explicitly matched multi-trace interaction.
It cannot be inferred from the existing one-copy spectral trace.

A single healthy Gaussian singlet mediator coupled linearly to
\(\operatorname{tr}X\) also does not solve the problem. Eliminating it
produces a square of \(\operatorname{tr}X\), not the independently normalized
\(-\operatorname{tr}X^2\) term, and it produces no linear
\(\operatorname{tr}Y\) without an assumed source or condensate. Multi-trace
interactions generally require additional singlet/auxiliary data rather than
following from the single-trace functional; an auxiliary-field
linearization is discussed, in a different field-theory setting, in
<https://arxiv.org/abs/hep-th/0212082>.

## 3. Minimal \(S\)-mass correlator

The stabilizing coefficient is the zero-momentum singlet projection

\[
 a_\partial:=
 \operatorname{Coeff}_{\mathbf1}
 \left[
 \left.
 \frac{\delta^2\Gamma_\partial}
 {\delta S^\dagger\,\delta S}
 \right|_0
 \right],
\]

giving

\[
 \Delta\Gamma_\partial
 =a_\partial\operatorname{tr}(SS^\dagger)+\cdots.
\]

This is separately Pati--Salam invariant and is the lowest possible
correlator for the \(S\)-mass shift. No symmetry relates it to
\(c_\partial\), because the two coefficients occur at different source
degree and in inequivalent contraction channels.

Combining this result with Gate 320, the exact vacuum conditions are

\[
 \boxed{a_\partial>2\mu},\qquad
 \boxed{c_\partial>\frac12}.
\]

At equality in the first condition the \(S\) Hessian is only semidefinite.
Strict inequality is required for a mass gap.

## 4. One affine-\(E_6\) master functional, not one correlator

Introduce the source-dependent relative functional

\[
 \Gamma_\partial[
 S,H,\Phi,\eta_L,\eta_R;\,
 \zeta,T_{\rm eq},\widetilde{\det},
 \Gamma_{\rm int},\mathrm{or}].
\]

Once the physical affine-\(E_6\) stability chamber, effective torus,
determinant lift, cycle, and orientation are supplied, the four required
projections are derivatives of this single master functional:

\[
 \begin{aligned}
 \mathcal C_S&=\Gamma^{(2)}_{S\bar S},\\
 \mathcal C_Q&=\mathsf P_-\Gamma^{(4)}_{H\bar H H\bar H},\\
 \mathcal C_{D,1}^{f,A}
 &=\Gamma^{(4)}_{\Phi H_A\bar\eta_{L,f}\eta_{R,f}},\\
 \mathcal C_{D,2}^{f,A}
 &=\Gamma^{(5)}_{\Phi\Phi H_A\bar\eta_{L,f}\eta_{R,f}},
 \qquad A=1,15.
 \end{aligned}
\]

The affine-\(E_6\) quiver variety is the correct instanton arena for such a
functional; its ADHM-type description is the appropriate geometric
framework (<https://arxiv.org/abs/1801.06286>). The present result fills the
algebraic specification of the previously open **operator insertion** slot
with \(\mathcal C_S,\mathcal C_Q,\mathcal C_{D,1},\mathcal C_{D,2}\).
It does not construct their equivariant cohomology/K-theory representatives
or select the remaining localization data.

## 5. Successive pointed insertions and two species tensors

Let

\[
 C=C_{0L}
 =E_{01}+E_{10}+E_{02}+E_{20},
 \qquad
 T=tC,\qquad t=\sqrt{\frac{39}{334}}.
\]

The first gauge-completed Dirac correlator gives the support \(T\):

\[
 \Phi\,H_A\,\bar\eta_L\eta_R
 \quad\leadsto\quad T.
\]

Two ordered insertions on the same fermion line give

\[
 \Phi^2H_A\,\bar\eta_L\eta_R
 \quad\leadsto\quad T^2,
\]

where

\[
 C^2=
 \begin{pmatrix}
 2&0&0\\
 0&1&1\\
 0&1&1
 \end{pmatrix}.
\]

Thus \(T\) and \(T^2\) are linearly independent. Under the deck action
\(U=\operatorname{diag}(1,\omega,\omega^2)\):

- \(T\) has only charge-\(1\) and charge-\(2\) components;
- \(T^2\) has nonzero charge-\(0\), charge-\(1\), and charge-\(2\)
  components.

With the singlet and adjoint-\(15\) bidoublet carriers, the pair therefore
has support in every Wilson/deck sector needed to attempt all four species.
Its coefficients

\[
 y^{(1)}_{f,A},\qquad y^{(2)}_{f,A},
 \qquad f=u,d,e,\nu,\quad A=1,15,
\]

are independent reduced amplitudes to be computed from
\(\mathcal C_{D,1}\) and \(\mathcal C_{D,2}\). Symmetry does not fix them or
ensure that they are nonzero.

### Exact limitation

Since

\[
 [T,T^2]=0,
\]

all masses constructed only from \(I,T,T^2\) are simultaneously
diagonalizable. Moreover \(T\) and \(T^2\) share the Galois-odd kernel line
\((0,1,-1)\). The two-insertion mechanism can lift the repeated nonzero
singular value and supplies more species support, but without an independent
neutral term it retains a zero eigenvalue, and without an oriented
noncommuting insertion it gives no CKM/PMNS mixing or physical CP phase.

The previous oriented-deck result therefore remains necessary:

\[
 \text{two insertion orders close rank/support,}
 \qquad
 \text{an oriented third channel closes mixing/CP.}
\]

## 6. Minimality theorem

### Theorem

Within the recovered parent field content and the gauge-safe pointed
coefficient branch:

1. no single fixed-leg Pati--Salam-invariant 1PI correlator independently
   induces both \(\operatorname{tr}Y\) and \(Q(X)\);
2. the smallest \(S\)-mass insertion is
   \(\Gamma^{(2)}_{S\bar S}\);
3. the smallest purity insertion is the antisymmetrized
   \(\mathsf P_-\Gamma^{(4)}_{H\bar H H\bar H}\), equivalently an
   eight-\(\Delta\) correlator;
4. a one-copy connected trace cannot generate the required double-trace
   invariant;
5. the one- and two-\(\Phi\) gauge-completed Dirac vertices produce the
   nonproportional supports \(T\) and \(T^2\);
6. those two supports cover all three deck charges but remain commuting and
   CP even;
7. one affine-\(E_6\) master functional can evaluate the entire graded
   package once its localization tuple is matched.

This is both a construction and a no-go. It constructs the canonical
two-copy swap purity projector and the smallest two-support Yukawa extension,
while proving that the hoped-for “one correlator does everything” mechanism
does not exist.

## 7. Matching verdict

The remaining numerical target is now

\[
 \mathcal M_{321}=
 (a_\partial,c_\partial,
  y^{(1)}_{f,A},y^{(2)}_{f,A};
  \zeta,T_{\rm eq},\widetilde{\det},
  \Gamma_{\rm int},\mathrm{or}).
\]

Strict current data give no evaluated values for these reduced amplitudes.
In particular the earlier bare source audit remains zero, so the existence
of the allowed correlators does not imply

\[
 a_\partial>2\mu,\qquad c_\partial>\frac12.
\]

The immediate next calculation is the physical-chamber construction for
the affine-\(E_6\) master functional followed by the two projections
\(\mathcal C_S\) and \(\mathcal C_Q\). If their signs fail, the parent-vacuum
route closes negatively. If they pass, the same localization setup should
evaluate \(\mathcal C_{D,1}\) and \(\mathcal C_{D,2}\), after which only the
oriented CP channel and the total physical index-to-matter correspondence
remain as independent bridges.
