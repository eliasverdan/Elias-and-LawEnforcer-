# Mixed instanton--boundary vertex gate

**Date:** 2026-07-18
**Verification:** `scripts/315_mixed_instanton_boundary_vertex_gate.py`
(64/64 PASS)

## 1. Result

SC314 proposed testing the zero-mode-saturated coefficient

\[
 y_f^{(X)}=
 \left\langle\psi^{(0)}_{L,f},
 \frac{\delta B}{\delta\Phi_X}\psi^{(0)}_{R,f}\right\rangle .
\]

The present audit finds that this expression is not yet a genuine
Pati--Salam observable.  The derived SC309 generation field \(\Phi_X\) is a
gauge-neutral coefficient field, whereas the Dirac fermion bilinear is not a
gauge singlet.  The missing gauge carrier cannot be suppressed in the
definition of the microscopic vertex.

The corrected result is:

> **Gauge-completion theorem.** The first Pati--Salam-invariant Dirac object is
> the four-field vertex
> \[
> \Phi_X H\,\overline\psi_L\psi_R,
> \qquad H\in(1,2,2)\ \text{or}\ (15,2,2).
> \]
> The first available right-Majorana object is
> \[
> \Phi_X\Delta\Delta\,\psi_R\psi_R,
> \]
> because \(\operatorname{Sym}^2(2_R,4)=(3_R,10)+(1_R,6)\).  The proposed
> uncompleted three-point coefficient vanishes at the Pati--Salam vacuum.

> **Strict MM result.** The actual MacDowell--Mansouri/BPST deformation is the
> Pauli operator \(M=n_a\sigma_a\) tensored with the identity in generation
> space.  It commutes with the deck operator and has zero \(X\) projection.
> Hence it is not \(\delta B/\delta\Phi_X\).

> **Conditional factorization result.** If the gauge-completed SC309
> coefficient vertex is granted a microscopic coupling \(y_f\), its radial
> and generation factors are computable.  Their product is
> \[
> \mathcal A_0
> =\left|\langle u_0,\psi_{\rm MM}\rangle\right|
>  \sqrt{\frac{39}{334}}
> =0.288041305519.
> \]
> The full coefficient is still \(y_f\mathcal A_0\) times the gauge-carrier,
> determinant and collective-coordinate factors.  The strict SC310 matching
> gives \(y_f^{\rm bare}=0\).

Thus the proposed object does not provide a positive microscopic completion.
It yields a useful factorization theorem and identifies the correct next
correlator, while proving that the presently available MM deformation is
generation-blind.

## 2. Why the bare three-point function is not gauge invariant

For the ordinary Pati--Salam Dirac channel,

\[
 \overline4\otimes4=1\oplus15.
\]

The left and right weak indices lie in distinct \(SU(2)_L\) and \(SU(2)_R\)
doublets.  Consequently \(\overline\psi_L\psi_R\) transforms in

\[
 (1\oplus15,2_L,2_R).
\]

The generation field \(\Phi_X\) lives only in the regular coefficient module
and is a Pati--Salam singlet.  Multiplying the bilinear by \(\Phi_X\) therefore
does not make a singlet.  A bidoublet is required:

\[
 H_1\in(1,2,2),
 \qquad
 H_{15}\in(15,2,2).
\]

The functional derivative that can be nonzero at the symmetric point is
accordingly

\[
 \Gamma^{(4)}_{f,X;A}
 =
 \left.
 \frac{\delta^4\Gamma_{\rm rel}}
 {\delta\Phi_X\,\delta H_A\,
  \delta\overline\eta_{L,f}\,\delta\eta_{R,f}}
 \right|_0,
 \qquad A=1,15.
\]

Only after \(H_A\) acquires a vacuum expectation value does this reduce to an
effective three-point coupling of \(\Phi_X\) to a fermion bilinear.

For the Majorana channel, SC308 already proved that two right fermions and one
fundamental \(\Delta\in(2_R,4)\) contain no singlet.  The first carrier is

\[
 \operatorname{Sym}^2(2_R\otimes4)
 =(3_R,10)\oplus(1_R,6),
\]

and hence the first coefficient-field interaction has the schematic form

\[
 \Phi_X\Delta\Delta\psi_R\psi_R.
\]

It is a five-field interaction, not the elementary Majorana cubic that would
be required for a bare finite-triple activation theorem.

## 3. The actual MM operator is generation-blind

The MM deformation used in the determinant calculation is

\[
 M_{\rm MM}=n_a\sigma_a,
 \qquad |n|=1,
 \qquad M_{\rm MM}^\dagger M_{\rm MM}=1_2.
\]

On the generation coefficient module it acts as

\[
 \mathcal M_{\rm MM}=M_{\rm MM}\otimes1_3.
\]

Therefore

\[
 [\mathcal M_{\rm MM},1_2\otimes U]=0,
 \qquad
 \operatorname{tr}_{K_{\rm reg}}(X)=0.
\]

The \(SU(2)_+\) orientation vector \(n_a\) and the deck orientation
\(X=\operatorname{diag}(0,1,-1)\) are indices in different spaces.  The
former cannot be relabelled as the latter.

Likewise, the partial isometry \(U_k\) in the SC41 block

\[
 D_k=
 \begin{pmatrix}
 \lambda_k&c_kU_k^\dagger\\
 c_kU_k&-\lambda_k
 \end{pmatrix}
\]

maps the external KK channel into the MM normal channel.  It is not a
generation intertwiner.  The fact that \(D_k^2\) produces the positive shift
\(c_k^2\) proves a determinant effect, but not a Yukawa vertex.

## 4. What zero-mode saturation actually computes

The normalized radial functions used in SC38--SC41 give

\[
 \begin{aligned}
 u_0(\chi)&=\sin^2\chi,\\
 \psi_{\rm MM}(\chi)&=\sin^{3/2}\chi\cos^3(\chi/2),\\
 \left|\langle u_0,\psi_{\rm MM}\rangle\right|^2
 &=0.710544694639.
 \end{aligned}
\]

Hence

\[
 \left|\langle u_0,\psi_{\rm MM}\rangle\right|
 =0.842938132154.
\]

The normalized generation vertex derived in SC309 is

\[
 T_X=\sqrt{\frac{39}{334}}\,C_{0L},
 \qquad
 \sqrt{\frac{39}{334}}=0.341711087128.
\]

Their product is the conditional arm coefficient

\[
 \mathcal A_0=0.842938132154\times0.341711087128
 =0.288041305519.
\]

This number is derived without using a fermion mass or mixing angle.  Its
scope is nevertheless limited:

\[
 \Gamma^{(4)}_{f,X;A}
 =y_{f,A}^{\rm micro}\,
   \mathcal A_0\,
   \mathcal J_{\rm coll}\,
   \mathcal D_{\rm inst}\,
   \mathcal I_{f,A}.
\]

The existing computations fix \(\mathcal A_0\) and the rank-one character of
the leading self-dual channel.  They do not compute:

- the microscopic coefficient \(y_{f,A}^{\rm micro}\);
- the full equivariant spin/gauge tensor \(\mathcal I_{f,A}\);
- the collective-coordinate Jacobian \(\mathcal J_{\rm coll}\);
- the phase of the zero-mode determinant \(\mathcal D_{\rm inst}\).

SC196 explicitly has the same limitation: its determinant factor is forced
within the committed amplitude ledger, not derived from an ab-initio
collective-coordinate path integral.

## 5. Wilson projection and the four species

The normalized generation tensor is

\[
 T_X=t(S_{01}+S_{02}),
 \qquad t=\sqrt{39/334}.
\]

Its bilinear Wilson projections are

\[
 \Pi_0^{\rm bil}(T_X)=0,
 \qquad
 \Pi_1^{\rm bil}(T_X)=tS_{01},
 \qquad
 \Pi_2^{\rm bil}(T_X)=tS_{02}.
\]

The two nonzero arms have equal norm and are exchanged by Galois conjugation.
Using the latest no-new-input single-sector convention

\[
 (r_u,r_d,r_e,r_\nu)=(0,1,0,2),
\]

one obtains conditionally

\[
 \begin{array}{c|c}
 \text{species}&\text{generation support from }T_X\\ \hline
 u&0\\
 d&tS_{01}\\
 e&0\\
 \nu_D&tS_{02}.
 \end{array}
\]

Thus one \(C_{0L}\) coefficient field cannot derive all four Dirac operators.
It supplies at most a conjugate pair of down/neutrino arms.  Separate gauge
carriers and reduced coefficients remain necessary for the up and charged
lepton sectors.

## 6. Reality, CP and dynamics

Every computed factor in the conditional vertex is real:

- the radial MM profile;
- the normalized \(C_{0L}\) tensor;
- the \(\theta=0\) instanton action;
- the positive determinant normalization;
- the Galois-paired Wilson projections.

Consequently the conditional construction preserves a common generalized-CP
operation.  Unequal real Wilson weights can change magnitudes, but they do not
create a physical relative phase.  Both CKM- and PMNS-type Jarlskog invariants
remain zero in the single-field construction.

The strict microscopic result is stronger.  SC310 gives

\[
 y_{f,A}^{\rm bare}=0,
 \qquad
 G_4^{\rm bare}=0.
\]

Therefore

\[
 \Gamma^{(4),\rm bare}_{f,X;A}=0.
\]

The supercritical threshold remains

\[
 G_4\Lambda^2>
 \frac{4\pi^2}{39/167}
 =169.048608716095.
\]

Universal Planck exchange at \(M_X\) misses this threshold by more than six
orders of magnitude.  The positive MM determinant shift cannot be substituted
for \(G_4\): it is a different operator with different mass dimension and
field content.

## 7. Correct next object

The remaining microscopic gate is now precisely

\[
 \boxed{
 \Gamma^{(4)}_{f,X;A}
 =
 \frac{\delta^4\Gamma_{\rm rel}}
 {\delta\Phi_X\,\delta H_A\,
  \delta\overline\eta_{L,f}\,\delta\eta_{R,f}},
 \quad A=1,15,quad f=u,d,e,\nu .}
\]

A genuine evaluation requires:

1. an explicit \(T^*\)-equivariant MM zero-mode spinor, including its
   \(SU(2)_+\) collective-coordinate action;
2. the insertion of the singlet and adjoint-15 bidoublet carriers;
3. zero-mode saturation with the correct fermionic Jacobian;
4. the relative determinant phase, not only its absolute value;
5. comparison of all eight reduced coefficients \((f,A)\).

For the Majorana channel, the corresponding computation must instead use the
composite \(\Delta\Delta\) carrier.

## 8. Status

\[
 \boxed{
 \begin{array}{c}
 \text{bare three-point coefficient: gauge-forbidden/zero},\\
 \text{actual MM generation action: identity},\\
 \text{conditional radial-generation factor: }0.288041305519,\\
 \text{conditional species support: down/neutrino conjugate pair only},\\
 \text{physical CP phase and supercritical source: absent},\\
 \text{gauge-completed four-point function: open}.
 \end{array}}
\]

This is a substantive narrowing.  The problem is no longer an unspecified
``zero-mode overlap'': that overlap has been computed.  The missing data are
the gauge-completed equivariant vertex, its collective-coordinate measure,
and its phase.

