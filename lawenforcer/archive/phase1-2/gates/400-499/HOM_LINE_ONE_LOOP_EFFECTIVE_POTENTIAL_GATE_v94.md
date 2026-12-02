# Hom-line one-loop effective-potential gate (v94)

## Result

The one-loop activation test can be completed far enough to decide the
minimal mechanisms presently on the table.

1. The fermionic determinant of a direct Majorana Hom-line profile is exact.
   At the natural spectral matching scale it gives a **positive** curvature
   at the zero profile.
2. In the transferred Pati--Salam calculus,
   \(H=(k^R)^*\Delta\Delta\).  Consequently the one-loop Hessian in the
   fundamental carrier \(\Delta\) vanishes at \(\Delta=0\); the determinant
   starts at order \(\Delta^4\).  At the natural matching scale its leading
   coefficient is again positive.
3. A Wilsonian hard-cutoff boundary determinant does produce a stable
   nonzero profile, but only when
   \[
     G_4\Lambda^2>
     \gamma_c=4\pi^2\frac{167}{39}
     =169.048608716095\ldots .
   \]
   The strict microscopic matching already gives \(G_4^{\rm bare}=0\), so
   this branch is absent from the current bundle.
4. A genuinely full boson--fermion one-loop supertrace is not yet a
   parameter-free object in the present construction.  Its finite answer
   requires the canonically normalized Hom-line kinetic term, the full
   field-dependent scalar/gauge/ghost operators, and a renormalized matching
   condition for the allowed local Hom-line quadratic and quartic terms.

Thus the one-loop calculation does **not** derive the missing nonzero
Majorana vacuum.  It gives a stronger diagnostic: the computable natural
matching contribution stabilizes zero, whereas the only explicit radiative
breaking branch requires the new supercritical boundary interaction already
shown to be absent.

The executable certificate is
scripts/402_hom_line_one_loop_effective_potential.py (40/40 PASS).

## 1. Canonical charged profile

The affine-\(E_6\)/APS normalization supplies

\[
 T_{0L}=\sqrt{\frac{39}{334}}\,C_{0L},
 \qquad
 C_{0L}=
 \begin{pmatrix}
 0&1&1\\
 1&0&0\\
 1&0&0
 \end{pmatrix}.
\]

Its Takagi singular values and norm are

\[
 \operatorname{sv}(T_{0L})
 =\left(\sqrt{\frac{39}{167}},
         \sqrt{\frac{39}{167}},0\right),
 \qquad
 \operatorname{tr}(T_{0L}^{\dagger}T_{0L})
 =\frac{78}{167}.
\]

In particular, this tensor has rank two.  A direct Hom-line amplitude is

\[
 H(\rho)=y_R\rho\,T_{0L}.
\]

This finite matrix normalization is intrinsic.  It does not by itself make
\(\rho\) a dynamical field or supply a potential for it.

## 2. Exact massive-neutrino determinant

First take one degenerate Dirac channel with mass \(d>0\) and a real
Majorana amplitude \(h\).  The symmetric mass matrix and its squared Takagi
masses are

\[
 {\cal M}(h)=
 \begin{pmatrix}0&d\\ d&h\end{pmatrix},
 \qquad
 m_\pm^2
 =d^2+\frac{h^2}{2}
 \pm\frac{|h|}{2}\sqrt{h^2+4d^2}.
\]

They obey

\[
 m_+^2+m_-^2=2d^2+h^2,
 \qquad
 m_+^2m_-^2=d^4.
\]

Counting two real spin degrees of freedom for each Majorana eigenstate, the
fermionic \(\overline{\rm MS}\) potential is

\[
 V_1^f(h;Q)
 =-\frac1{32\pi^2}\sum_{\sigma=\pm}
 (m_\sigma^2)^2
 \left[
 \log\frac{m_\sigma^2}{Q^2}-\frac32
 \right].
\]

Expansion at \(h=0\) gives

\[
 V_1^f(h;Q)-V_1^f(0;Q)
 =c_f(d,Q)|h|^2+O(|h|^4),
\]

\[
 \boxed{
 c_f(d,Q)
 =-\frac{d^2}{16\pi^2}
 \left(2\log\frac{d^2}{Q^2}-1\right).}
\]

At the natural threshold \(Q=d\),

\[
 c_f(d,d)=\frac{d^2}{16\pi^2}>0.
\]

For a degenerate three-family Dirac background, Takagi factorization reduces
an arbitrary symmetric \(H\) to three copies of the preceding result.
Therefore

\[
 V_1^f(H;Q)-V_1^f(0;Q)
 =c_f(d,Q)\operatorname{tr}(H^\dagger H)+O(\|H\|^4).
\]

The quadratic determinant is consequently isotropic on the space of
symmetric family tensors: it sees the Hom-line norm, not the charged versus
neutral support.  It cannot select \(T_{0L}\) from the other allowed profiles.
The exact higher-order determinant sees their Takagi singular values, but its
competition with the tree quartics is controlled by \(F_0\) and finite
quartic matching, not by the Hom-line topology.

On the canonical profile,

\[
 \left.\frac{d^2V_1^f}{d\rho^2}\right|_{\rho=0,Q=d}
 =\frac{d^2y_R^2}{8\pi^2}\frac{78}{167}>0.
\]

The isolated finite coefficient changes sign at
\(Q=d\,e^{-1/4}\).  This is not a physical scale-dependent instability:
the allowed local coefficient of \(\operatorname{tr}(H^\dagger H)\) runs
and can be shifted by a finite matching counterterm.  Only the sum of the
matched tree coefficient and the loop contribution is meaningful.

## 3. Comparison with the transferred tree action

At the exact zero-Majorana global tree vacuum,

\[
 H=0,\qquad SS^\dagger=\mu I_8,\qquad d^2=\mu,
\]

the transferred spectral potential has the Hom-line expansion

\[
 V_{\rm tree}(H)-V_{\rm tree}(0)
 =\frac{F_0}{2\pi^2}
 \left[
 \mu\,\operatorname{tr}(H^\dagger H)
 +\frac12\operatorname{tr}(H^\dagger H)^2
 \right].
\]

Consequently, at \(Q=\sqrt{\mu}\),

\[
 V_{\rm tree}+V_1^f
 =
 \frac{\mu}{16\pi^2}(8F_0+1)
 \operatorname{tr}(H^\dagger H)
 +O(\|H\|^4).
\]

Since \(F_0>0\), the direct Hom-line origin remains strictly stable.  The
fermion loop is \(1/(8F_0)\) of the tree curvature and has the same sign.

## 4. The composite Pati--Salam carrier

In the generalized Pati--Salam fluctuation,

\[
 H_{\dot aI\dot bJ}
 =(k^R)^*\Delta_{\dot aJ}\Delta_{\dot bI}.
\]

Along a fixed normalized carrier direction, write schematically

\[
 H(w)=y_Rw^2T.
\]

Substitution into the exact result proves

\[
 \left.\frac{d^2 V_1^f(H(w))}{dw^2}\right|_{w=0}=0,
\]

and, at \(Q=\sqrt{\mu}\),

\[
 V_{\rm tree}(w)+V_1^f(w)-V(0)
 =
 \frac{\mu y_R^2}{16\pi^2}(8F_0+1)
 \operatorname{tr}(T^\dagger T)\,w^4
O(w^8).
\]

For \(T=T_{0L}\), the trace is \(78/167\).  Thus the natural fermion
determinant raises rather than lowers the leading composite-carrier quartic.

Gauge, scalar, and ghost determinants can add terms of the Coleman--Weinberg
form \(w^4\log(w^2/Q^2)\).  They could in principle generate a finite
dimensional-transmutation scale even though the Hessian is zero.  Whether
they do is a question about the complete running quartic and the global
effective action, not about the fermion determinant alone.

## 5. Exact Wilsonian boundary determinant

For a massless boundary Majorana mode with squared mass \(s\), define

\[
 I_\Lambda(s)
 =\int_{|p|<\Lambda}\frac{d^4p}{(2\pi)^4}
   \log\left(1+\frac{s}{p^2}\right).
\]

The integral is

\[
 I_\Lambda(s)
 =\frac1{32\pi^2}
 \left[
 \Lambda^4\log\left(1+\frac{s}{\Lambda^2}\right)
 +\Lambda^2s
 -s^2\log\left(1+\frac{\Lambda^2}{s}\right)
 \right],
\]

\[
 I_\Lambda'(s)
 =\frac1{16\pi^2}
 \left[
 \Lambda^2-s\log\left(1+\frac{\Lambda^2}{s}\right)
 \right].
\]

For a Hubbard--Stratonovich field with tree mass \(M_\partial\), coupling
\(g_\partial\), and profile singular values \(t_i\),

\[
 V_\Lambda(\rho)
 =\frac12M_\partial^2\rho^2
   -\sum_i I_\Lambda(g_\partial^2t_i^2\rho^2).
\]

Its origin has Hessian

\[
 V_\Lambda''(0)
 =M_\partial^2
 -\frac{g_\partial^2\Lambda^2}{8\pi^2}
  \sum_i t_i^2.
\]

For the two nonzero canonical values
\(t_1^2=t_2^2=39/167\), the exact instability condition is

\[
 G_4\Lambda^2
 =\frac{g_\partial^2\Lambda^2}{M_\partial^2}
 >\frac{8\pi^2}{78/167}
 =4\pi^2\frac{167}{39}
 =\gamma_c.
\]

The full cutoff potential then has a nonzero stable solution of its gap
equation.  For example, at \(G_4\Lambda^2=2\gamma_c\), in the normalization
\(\Lambda=g_\partial=1\), the certificate finds

\[
 \rho_\star=1.305393892826871,
 \qquad
 V_\Lambda(\rho_\star)<V_\Lambda(0),
 \qquad
 V_\Lambda''(\rho_\star)>0.
\]

This is a real radiative activation mechanism.  It is conditional on a
supercritical exchange operator.  The strict collar/boundary matching gives

\[
 G_4^{\rm bare}=0,\qquad y_R^{\rm bare}=0,
\]

so the current microscopic bundle is on the opposite side of the threshold.

In dimensional regularization with massless boundary fermions, the
determinant starts at \(\rho^4\log\rho^2\) and has no quadratic divergence.
The difference from the hard-cutoff expression is precisely why a
renormalized Hom-line mass matching condition is indispensable.

## 6. Why the bosonic supertrace is not yet determined

The formal one-loop expression is

\[
 V_1(\Psi;Q)
 =\frac1{64\pi^2}\operatorname{STr}
 \left[
 {\cal M}^4(\Psi)
 \left(\log\frac{{\cal M}^2(\Psi)}{Q^2}-C\right)
 \right]
 +\delta V_{\rm ct}(\Psi).
\]

Evaluating it around the actual Hom-line profiles requires all of:

1. a declaration that the Hom-line amplitude is integrated over as a
   dynamical field, rather than merely being an allowed coefficient of the
   compressed Dirac operator;
2. its canonical kinetic normalization and the internal profile overlaps;
3. the full field-dependent Hessian of the \((\phi,\Delta,\Sigma)\) scalar
   system, including every direction omitted by an aligned slice;
4. the broken and unbroken Pati--Salam gauge, Goldstone, and ghost spectra in
   a fixed gauge;
5. the complete Dirac and Majorana Yukawa matrices, not only the
   \(78/167\) profile norm;
6. renormalization conditions for every allowed local quadratic and quartic
   Hom-line invariant.

The tree polynomial alone does not determine items 1, 2, 4, or 6.  Changing
the finite coefficient of the allowed
\(\operatorname{tr}(H^\dagger H)\) counterterm reverses the sign of the
loop-only Hessian without changing the bundle or its Hom-line topology.
Accordingly, there is no regulator-independent one-loop activation theorem
until a microscopic matching prescription fixes that coefficient.

## 7. Family-rank qualification

The selected charged tensor \(T_{0L}\) has rank two.  With

\[
 E_{00}=
 \begin{pmatrix}1&0&0\\0&0&0\\0&0&0\end{pmatrix},
 \qquad
 B_0=
 \begin{pmatrix}0&0&0\\0&0&1\\0&1&0\end{pmatrix},
\]

the general three-support texture

\[
 M=aE_{00}+bB_0+cC_{0L}
\]

has

\[
 \det M=b(2c^2-ab).
\]

Thus full family rank is possible only after suitable neutral support is
activated together with the charged bridge.  The canonical charged
one-loop profile by itself cannot produce a full-rank Majorana matrix.

## 8. Closed statement

The one-loop work sharpens the activation ledger as follows:

\[
\boxed{
\begin{array}{ll}
\text{natural direct Hom-line determinant} & \text{stabilizes }H=0,\\
\text{transferred }H\sim\Delta^2 & \text{has zero }\Delta\text{-Hessian and
positive leading quartic},\\
\text{hard-cutoff boundary determinant} & \text{activates only for }
G_4\Lambda^2>\gamma_c,\\
\text{strict microscopic matching} & G_4^{\rm bare}=0.
\end{array}}
\]

The stable nonzero Majorana vacuum therefore remains an additional physical
input unless the bundle is enlarged by a mechanism that fixes a
supercritical interaction or an equivalent renormalized negative Hom-line
quadratic/running-quartic boundary condition.

## References

- S. Coleman and E. Weinberg, *Radiative Corrections as the Origin of
  Spontaneous Symmetry Breaking*, Phys. Rev. D 7 (1973) 1888,
  https://doi.org/10.1103/PhysRevD.7.1888.
- A. H. Chamseddine, A. Connes, and W. D. van Suijlekom, *Beyond the
  Spectral Standard Model: Emergence of Pati--Salam Unification*,
  https://arxiv.org/abs/1304.8050.
