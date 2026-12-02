# Trace-constrained fermions: the actual kinetic inverse

7 September 2026. Companion to [foundation step 4](FOUNDATION_EVOLUTION_2026-09-07.md). This note derives an exact finite-dimensional reduction and the corresponding continuum weak symplectic statement. A finite matrix identity is not a continuum regulator, a gauge-invariant spectral truncation, or a proof of existence for the nonlinear boundary evolution.

## 1. Pull back the action before inverting it

At a fixed base point and in a fixed temporal spin frame, let u be finitely many smooth bulk amplitudes, M=M†>0 their bulk kinetic matrix, and T the actual source-trace map from those amplitudes to the allowed endpoint components. Let K=K†>0 be the physical endpoint kinetic matrix. Both M and T can depend on even fields q: the metric/radius, coefficient coordinates and source/sigma presentation. They include the actual physical lengths and volume densities before any normalization.

The endpoint coordinate is v=Tu. Pull back the symmetrized bulk and endpoint kinetic one-form to this constraint:

\[
 \Theta_F=\frac i2(u^\dagger W\,du-du^\dagger W u)
                 +i u^\dagger C_Iu\,dq^I,\qquad
 W=M+T^\dagger KT,
 \quad C_I=\frac12(T^\dagger K\partial_I T
                         -(\partial_I T^\dagger)KT).             \tag{1}
\]

Here C_I is anti-Hermitian. Compatible spin/source connections add their pulled-back terms to C_I. Formula (1) is obtained directly by expanding d(Tu), including the derivative of T; no derivative of K belongs inside C_I merely from that expansion. Derivatives of K and M reappear in dTheta and in normalization. Graded exterior calculus is understood for the odd u variables. It gives the conventional reduced bracket {u,u†}=-iW^-1 when q is held fixed.

This W is positive because u†Wu=u†Mu+(Tu)†K(Tu)>0 for nonzero u. A boundary kinetic term is an additional positive contribution to the kinetic form of the same constrained amplitudes.

## 2. The second-class calculation agrees

One may temporarily use independent u,v with the already reduced first-order brackets -iM^-1 and -iK^-1, then impose the odd holonomic constraints v-Tu=0 and their conjugates. At fixed q their constraint matrix is

\[
 \{v-Tu,(v-Tu)^\dagger\}=-i(K^{-1}+TM^{-1}T^\dagger).
                                                               \tag{2}
\]

It is invertible. The resulting brackets are precisely

\[
 \{u,u^\dagger\}_D=-iW^{-1},\quad
 \{v,v^\dagger\}_D=-iTW^{-1}T^\dagger,\quad
 \{u,v^\dagger\}_D=-iW^{-1}T^\dagger,
                                                               \tag{3}
\]
\[
 W^{-1}=M^{-1}-M^{-1}T^\dagger
           (K^{-1}+TM^{-1}T^\dagger)^{-1}TM^{-1}.                \tag{4}
\]

Equation (4) follows by multiplying its right-hand side by W; it is also the Woodbury identity. Applying independent bulk and endpoint CAR *after* imposing v=Tu generally contradicts (3).

For example M=diag(2,3), K=5 and T=(1,2) give

\[
 W=\begin{pmatrix}7&10\\10&23\end{pmatrix},\qquad
 W^{-1}=\frac1{61}\begin{pmatrix}23&-10\\-10&7\end{pmatrix},
 \qquad TW^{-1}T^\dagger=\frac{11}{61}\ne\frac15.                \tag{5}
\]

The example has no extra field and tests the actual constrained inverse. If T moves, the mixed q,u brackets must also be reduced; (1) supplies them without treating T as constant during variation.

## 3. Normalization produces a connection on all even variables

Choose the positive square root R=W^(1/2) and z=Ru. Substitution in (1) gives

\[
 \Theta_F=\frac i2(z^\dagger dz-dz^\dagger z)
                    +i z^\dagger\Omega_I z\,dq^I,
 \quad
 \Omega_I=\frac12(R^{-1}\partial_I R
                          -(\partial_I R)R^{-1})
                            +R^{-1}C_I R^{-1}.                  \tag{6}
\]

Every Omega_I is anti-Hermitian. If p_I^kin is the even kinetic momentum prior to this fermionic contribution, the canonical momentum is P_I=p_I^kin+J_I, J_I=i z†Omega_I z. Consequently

\[
 \Pi_I=P_I-J_I,\qquad
 \{\Pi_I,z\}_D=\Omega_Iz,\qquad
 \{\Pi_I,\Pi_J\}_D=i z^\dagger
       (\partial_I\Omega_J-\partial_J\Omega_I+
                         [\Omega_I,\Omega_J])z .                \tag{7}
\]

Thus the action-pass coefficient connection extends to the complete trace-constrained kinetic form. Applying W^-1 to the bulk kinetic part but retaining only the endpoint-normalization connection generally misses the T and bulk-density terms. A base tetrad choice also changes the spin-frame contribution; eliminating local Lorentz constraints requires the complete tetrad action, not just (6).

These formulas hold for matrices of any size. For fields on a base slice replace the products by density pairings, with spatial delta distributions only for ordinary local base variables. For a gauge-covariant finite truncation the trace, metric and frame maps must all transform together. An arbitrary spectral cutoff need not preserve the nonlinear gauge group; no such regularization property follows from (1)-(7).

## 4. Why the continuum requires a different statement

Let Y be the actual strong first-order trace domain from the graph propagation notes: bulk mixed H1 regularity, endpoint H1 regularity in the base directions, and v=X gamma psi. Let

\[
 \mathscr H=L^2(\Sigma\times\Gamma,\ell\,d\Sigma\,dr)
              \oplus L^2(\Sigma\times\partial\Gamma,K\,d\Sigma).
                                                               \tag{8}
\]

The trace-compatible smooth graph j(psi)=(psi,X gamma psi) is dense in H. To see the endpoint part, choose smooth prescribed endpoint source data, extend it in collars of width epsilon with its fixed boundary value, and let epsilon tend to zero. Its bulk L2 norm tends to zero while its endpoint coordinate stays fixed. Bulk compactly supported smooth data approximate the other summand. The two types of approximation prove density. The collar sequence is unbounded in the strong graph norm; this argument does not decouple the traces on Y.

The L2 completion therefore has independent *coordinates* in its two summands, whereas the generator domain imposes the trace equality. This is exactly how the augmented operator works. It is not legitimate to infer that an arbitrary Hilbert datum has an ordinary bulk trace or satisfies v=X gamma psi pointwise.

At fixed even background the kinetic form restricted to Y is weakly nondegenerate:

\[
 \omega_F(\delta_1,\delta_2)
       =i\langle\delta_1,j^*G j\,\delta_2\rangle_{\rm graded}.
                                                               \tag{9}
\]

Nondegeneracy follows from positivity and the dense injection into H. It is a **weak** symplectic form on the stronger Sobolev space: it does not assert that every continuous functional on Y has a Hamiltonian vector lying in Y. A derivative functional or trace distribution may fail that range condition. On a stationary background with Y=D(H_op), the quadratic Hamiltonian gives an H-valued vector -iH_op u for u in Y. That vector is tangent to Y only for u in D(H_op^2). Invariance of Y under the unitary group gives continuity in Y and differentiability in H; it does not give differentiability in Y. For a moving generator A(t), the corresponding tangent-vector condition is A(t)u in Y. This distinction is required before calling the strong Sobolev space a Hamiltonian phase space for every such functional.

There is no bounded endpoint-evaluation operator on bare bulk L2. Thus substituting a continuum T into (4), writing T M^-1 T† as a finite matrix, and informally cancelling delta(0) is invalid. The continuum bracket on H can be defined for bounded linear observables; it is not an automatic extension to all pointwise traces and differentiated constraint distributions.

This resolves an apparent contradiction: the augmented Hilbert bracket can have a K^-1 endpoint block while the exact finite trace-constrained bracket is (3). The completions and their strong domains are different. Neither statement allows two independently propagating copies of the physical endpoint fermion.

For illustration take M=I_N and T_N=(1,...,1), with fixed scalar K=k>0. Then

\[
 T_N(I_N+kT_N^\dagger T_N)^{-1}T_N^\dagger
                         =\frac{N}{1+kN}\longrightarrow k^{-1}.
                                                               \tag{10}
\]

This is an exact rank-one limit; it shows how a trace concentrated in increasingly many bulk modes can approach the augmented endpoint bracket. It is not a convergence theorem for the physical graph spectrum or its nonlinear constraints.

## 5. Neutral reality, local gauge transformations and scope

On the completed neutral carrier use its compatible involution, restrict to the independent real odd variables, and pull back the half-weighted Nambu kinetic form once. In real coordinates xi the resulting form is i xi^T W_R dxi/2 with the conventional symmetric real kinetic matrix, and the reduced Majorana bracket is -iW_R^-1. A separate full Dirac copy and a second half factor must not be inserted. The positive real restriction is what makes the inversion possible; it does not choose a quantum Pfaffian orientation.

For an actual gauge arrow, equivariance requires that the transformed bulk/source maps satisfy T(q')U_bulk=U_boundary T(q), with the corresponding transformations of M,K. Then the pulled-back kinetic form transforms covariantly, and its moment map is computed from this same form. The boundary charge is included once. In a moving presentation the C term is essential for this covariance.

The finite algebraic reduction and continuum weak-form distinction close a specific canonical ambiguity. A full continuum Dirac bracket for all moving boundary constraints, including the tetrad and every differentiated compatibility constraint, still requires a specified Sobolev phase space, range estimates for its symplectic map, and the interacting evolution theorem. No finite determinant or local current identity can replace those analytic obligations.
