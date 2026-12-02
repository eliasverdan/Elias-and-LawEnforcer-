# Derivation of the pointed boundary-EFT generation field

## Executive result

There is a genuine and minimal boundary-EFT generation field associated with
the existing pointed coefficient datum. It is not a scalar inner fluctuation
of the finite spectral algebra and it is not an isolated eigenmode of the
full unquotiented \(Y^{14}\) tangential operator. It is the local collective
field that Hubbard--Stratonovich localizes the ALE-mediated boundary
current--current operator.

The derivation fixes:

1. its field space and reality condition;
2. its unique pointed/Galois charged direction;
3. its quadratic metric from the affine-(E_6)/APS Green tensor;
4. its normalized (C_{0L}) Majorana vertex;
5. a nonempty analytic domain in which its effective potential has a stable
   nonzero global minimum.

It does not yet prove that the bare \(Y^{14}\) matching lies in that domain.
The overall exchange coefficient, matched mass and quartic remain Wilsonian
matching data. Thus this is a positive field-existence and conditional-vacuum
theorem, not yet a parameter-free vacuum prediction.

The exact audit is
`scripts/309_boundary_eft_generation_field.py` (48/48 PASS).

## 1. The boundary coefficient bundle

Let

\[
 B_{\rm gen}=C^*(\mathbb Z_3)
 =\mathbb C e_0\oplus\mathbb C e_1\oplus\mathbb C e_2,
 \qquad
 K_{\rm reg}=\mathbb C|0\rangle\oplus\mathbb C|1\rangle
 \oplus\mathbb C|2\rangle .
\]

The tensor unit is (e_0). The intrinsic nontrivial ideal is

\[
 I_{\rm nt}=(1-e_0)B_{\rm gen}
 =\mathbb C e_1\oplus\mathbb C e_2.
\]

Character conjugation is the real structure

\[
 J_K(z_0,z_1,z_2)=(\bar z_0,\bar z_2,\bar z_1).
\]

Every unital automorphism of the pointed fusion ring fixes (e_0); the only
nontrivial one exchanges (e_1\leftrightarrow e_2). Consequently the
Galois-real fixed subspace of the nontrivial ideal is one-dimensional:

\[
 \mathcal L_{\rm nt}
 =I_{\rm nt}^{J_K}
 =\mathbb R v_{\rm nt},
 \qquad v_{\rm nt}=(0,1,1).
\]

Over the four-dimensional matching boundary, the generation field is a local
section

\[
 \Phi_{\rm gen}(x)=\phi(x)v_{\rm nt}
 \in\Gamma(\mathcal L_{\rm nt}).
\]

Because (B_{\rm gen}) is a coefficient algebra in the commutant and is not
part of the locally fluctuated observable algebra, (Phi_{\rm gen}) carries
no extra Standard Model gauge charge. It is a boundary generation field at
zero gauge cost. This construction is valid in the low-energy theory after
the independent Pati--Salam-to-Standard-Model equalizer. Above that threshold
it would have to be tensored with an admissible Pati--Salam Majorana carrier.

## 2. The unique generation-bilinear intertwiner

Define

\[
 \begin{aligned}
 B_0&=E_{12}+E_{21},\\
 B_1&=E_{02}+E_{20},\\
 B_2&=E_{01}+E_{10},
 \end{aligned}
\]

and

\[
 F(v)=v_0B_0+v_1B_1+v_2B_2.
\]

This is the unique (A_4)-equivariant map from the coefficient triplet to
the symmetric off-diagonal triplet, up to scale. For the Euclidean metric on
the coefficient coordinates and the Frobenius metric on symmetric matrices,

\[
 F^*F=2I_3.
\]

The normalized intertwiner is therefore

\[
 \mathfrak F=\frac{F}{\sqrt2}.
\]

On the pointed line,

\[
 F(v_{\rm nt})
 =E_{01}+E_{10}+E_{02}+E_{20}
 =C_{0L}.
\]

Thus the field line produces exactly the previously derived Majorana bridge,
not a freely chosen symmetric matrix.

## 3. Affine-\(E_6\)/APS normalization

The three-tip restriction of the affine Cartan pseudoinverse is

\[
 G_{\rm tip}
 =\begin{pmatrix}D&O&O\\O&D&O\\O&O&D\end{pmatrix},
 \qquad
 D=\frac{167}{288},\quad O=-\frac{25}{288}.
\]

Its eigenvalues are

\[
 \left\{\frac{13}{32},\frac23,\frac23\right\},
\]

so it is positive. The boundary quadratic Hessian is its inverse,

\[
 K_{\rm tip}=G_{\rm tip}^{-1},
 \qquad
 (K_{\rm tip})_{ii}=\frac{71}{39},
 \qquad
 (K_{\rm tip})_{i\ne j}=\frac{25}{78}.
\]

The exact norm of the pointed line is

\[
 v_{\rm nt}^{T}K_{\rm tip}v_{\rm nt}=\frac{167}{39}.
\]

Hence its canonically normalized vector and vertex are

\[
 \widehat v_{\rm nt}=\sqrt{\frac{39}{167}}v_{\rm nt},
\]

\[
 T_{0L}
 =\mathfrak F(\widehat v_{\rm nt})
 =\sqrt{\frac{39}{334}}C_{0L},
 \qquad
 \operatorname{tr}(T_{0L}^{\dagger}T_{0L})=\frac{78}{167}.
\]

This is the intrinsic relative normalization that was missing from the purely
support-level pointed-McKay result. It fixes the coefficient of (C_{0L})
relative to a canonically normalized boundary field. It does not fix the
field expectation value or the overall Yukawa coupling.

## 4. Exact Hubbard--Stratonovich origin

Let (j=(j_0,j_1,j_2)) be the three boundary bilinear currents in the
orthonormal basis (B_a/\sqrt2). Suppose matching through an ALE exchange
channel produces

\[
 S_{4\psi}
 =-\frac{g_\partial^2}{2M_\partial^2}
 \int j^TG_{\rm tip}j.
\]

It has the exact local representation

\[
 S_{\rm HS}
 =\int\left[
 \frac{M_\partial^2}{2}\Phi^TK_{\rm tip}\Phi
 -g_\partial\Phi^Tj
 \right].
\]

The field equation is

\[
 \Phi_\star
 =\frac{g_\partial}{M_\partial^2}G_{\rm tip}j,
\]

and substitution recovers (S_{4\psi}) exactly. Thus
(Phi_{\rm gen}) is not a decorative flavon: it is the collective boundary
field locally equivalent to a definite ALE-exchange operator.

At the matching scale it may be auxiliary. The fermion derivative expansion
generates

\[
 \frac{Z_\Phi}{2}(\partial\rho)^2,
 \qquad
 Z_\Phi\propto
 g_\partial^2\operatorname{tr}(T_{0L}^{\dagger}T_{0L})
 \log\frac{M_\partial^2}{\mu^2}>0,
\]

so below matching it is a propagating composite EFT field after wavefunction
renormalization.

The remaining ultraviolet gate is important: the current \(Y^{14}\) analysis
has not yet derived the linear ALE source \(g_\partial j\), and therefore has
not computed \(g_\partial/M_\partial\). The Green tensor fixes the exchange
shape and relative normalization, not this Wilson coefficient.

## 5. Majorana vertex

For a canonically normalized real coordinate \(\rho\), the low-energy cubic is

\[
 \mathcal L_{\rho\nu\nu}
 =\frac{y_R}{2}\rho\,
 \nu_R^TC\,T_{0L}\nu_R+\text{h.c.}
\]

If \(\rho\) condenses, it generates

\[
 M_R^{\rm bridge}
 =y_R\sqrt{\frac{39}{334}}
 \langle\rho\rangle C_{0L}.
\]

This is an ordinary cubic Majorana vertex in the Standard Model boundary EFT.
It does not contradict the SC308 Pati--Salam obstruction: SC308 ruled out a
Pati--Salam-invariant elementary cubic using one
(Δ\in(2_R,1_L,4)). The present field is a low-energy gauge-singlet
collective mode defined after the independent equalizer.

## 6. Dynamically nonzero profile

For a source-free HS completion with no pre-existing Majorana mass, the
Gaussian action and fermion determinant are even in \(\rho\). In the Wilsonian
quartic truncation write

\[
 V_{\rm eff}(\rho)
 =\frac12m_{\rm eff}^2\rho^2
 +\frac{\lambda_R}{4}\rho^4+O(\rho^6/\Lambda^2).
\]

For one right-handed Majorana generation triplet, in the sharp-cutoff
convention used in SC309,

\[
 m_{\rm eff}^2
 =m_0^2
 -\frac{y_R^2\Lambda^2}{8\pi^2}
 \operatorname{tr}(T_{0L}^{\dagger}T_{0L})
 =m_0^2
 -\frac{y_R^2\Lambda^2}{8\pi^2}\frac{78}{167}.
\]

Therefore the analytic domain

\[
 \boxed{
 \lambda_R>0,
 \qquad
 \frac{m_0^2}{\Lambda^2}
 <\frac{y_R^2}{8\pi^2}\frac{78}{167}
 }
\]

is open and nonempty. In this domain,

\[
 \rho_\star^2=-\frac{m_{\rm eff}^2}{\lambda_R},
 \qquad
 V(\rho_\star)=-\frac{m_{\rm eff}^4}{4\lambda_R}<0,
 \qquad
 V''(\rho_\star)=-2m_{\rm eff}^2>0.
\]

Within the stable quartic truncation these are global minima and provide a
dynamically nonzero charged profile. SC309 gives the explicit point

\[
 y_R=1,
 \quad m_0^2/\Lambda^2=0.002,
 \quad \lambda_R=0.2,
 \quad \rho_\star/\Lambda=0.139918875\ldots.
\]

If the matched mass is instead subcritical, the unique minimum is
\(\rho=0\). Geometry currently permits both cases.

## 7. What is now derived and what remains open

### Derived

- a genuine local boundary-EFT generation field;
- its unique minimal pointed/Galois-real field line;
- zero Standard Model gauge cost;
- the exact affine-\(E_6\)/APS quadratic normalization \(167/39\);
- the normalized cubic tensor
  \(T_{0L}=\sqrt{39/334}\,C_{0L}\);
- exact Hubbard--Stratonovich equivalence to the ALE exchange operator;
- a positive loop kinetic term;
- a nonempty stable domain with \(\langle\rho\rangle\ne0\).

### Not yet derived

- the ultraviolet linear source that fixes \(g_\partial/M_\partial\);
- the matched values of \(m_0^2,\lambda_R,y_R\);
- proof that the \(Y^{14}\) matching is supercritical;
- the neutral diagonal Majorana field/coupling needed to predict
  \(\beta/\alpha\), rather than only the charged bridge coefficient;
- the species-dependent Dirac intertwiners needed to lift the SC307
  charged-lepton and Dirac-neutrino degeneracies.

## 8. Theorem

### Conditional boundary-generation-field theorem

Assume the regular pointed coefficient datum
\((C^*(\mathbb Z_3),K_{\rm reg},J_K)\) and the affine-\(E_6\)/APS tip Green
form already derived in the \(Y^{14}\) boundary problem. Then:

1. the Galois-real part of the nontrivial pointed ideal is a unique real line
   \(\mathbb R(0,1,1)\);
2. it defines a gauge-neutral local boundary-EFT field;
3. its canonical Hessian normalization is \(167/39\);
4. its normalized symmetric Majorana vertex is
   \(\sqrt{39/334}\,C_{0L}\);
5. whenever the corresponding attractive ALE-exchange four-fermion operator
   is present, Hubbard--Stratonovich localization produces this field exactly;
6. the supercritical domain displayed above is nonempty and has stable
   nonzero global minima in the quartic EFT.

The current bare \(Y^{14}\) data do not fix the exchange coefficient or prove
that the matching is supercritical. They derive the field and its normalized
tensor geometry, but not yet its physical vacuum amplitude.

## 9. Microscopic matching follow-up

SC310 evaluates the missing matching data in the strict minimal channel. For
a nonzero exchange operator, canonical localization gives

\[
 m_{0,\mathrm{tree}}^2=M_\partial^2,
 \qquad y_R=g_\partial,
 \qquad \lambda_{R,\mathrm{tree}}=0,
\]

and the fermion determinant computes

\[
 \lambda_R(\mu)
 =
 \frac{g_\partial^4}{2\pi^2}
 \left(\frac{39}{167}\right)^2
 \log\frac{\Lambda}{\mu}.
\]

The exact critical strength is

\[
 G_4\Lambda^2
 >
 4\pi^2\frac{167}{39}
 =
 169.048608716095\ldots .
\]

However, exact collar conjugation and the absence of a bare source vertex
give \(G_4^{\rm bare}=0\) in the currently audited channel. A universal
Planck-exchange benchmark at \(M_X\) is also \(9.45\times10^6\) too weak in
strength. Thus the conditional theorem above remains valid, but the minimal
bare construction does not instantiate its premise.

SC310 also proves that the two-dimensional neutral sector leaves its reduced
coefficients independent, so it does not predict \(\beta/\alpha\), and that
Dirac degeneracy lifting requires at least two tensor supports with
nonproportional species coefficients. See
BOUNDARY_EFT_MICROSCOPIC_MATCHING_NO_GO_v94.md.
