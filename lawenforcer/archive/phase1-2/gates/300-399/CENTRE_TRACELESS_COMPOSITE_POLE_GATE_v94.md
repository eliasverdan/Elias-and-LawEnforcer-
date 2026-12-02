# Centre/traceless composite-pole gate (v94)

## Executive verdict

The decisive composite-pole test closes negatively for the committed
unpaired affine-\(E_6\) normal theory.

Let

\[
 Q_z(n)=\frac12\langle n,P_zn\rangle,
 \qquad
 Q_{ss}(n)=\frac12\langle n,P_{ss}n\rangle
\]

be the two aggregate quadratic currents constructed in Gate 334.  The
projectors have ranks

\[
 d_z=18,
 \qquad d_{ss}=300.
\]

The committed unpaired branch supplies a finite-dimensional positive normal
operator

\[
 L_\varepsilon=\varepsilon K_\eta
\]

on the 318-dimensional constraint target.  It does **not** supply a boundary
kinetic operator for these modes.  Therefore its exact connected two-point
matrix is a static Gaussian susceptibility, not a momentum-space
propagator:

\[
 \boxed{
 \chi^{\rm stat}_{AB}(\varepsilon)
 =\langle Q_AQ_B\rangle_c
 =\frac12\operatorname{Tr}
 \left(P_A C_\varepsilon P_B C_\varepsilon\right),
 \qquad C_\varepsilon=(\varepsilon K_\eta)^{-1}.}
\]

When \(K_\eta\) preserves the characteristic centre/commutator split, the
off-diagonal entry vanishes.  In the canonical block-scalar case

\[
 K_\eta=k_zP_z+k_{ss}P_{ss},
\]

one obtains

\[
 \boxed{
 \chi^{\rm stat}(\varepsilon)
 =\frac1{2\varepsilon^2}
 \begin{pmatrix}
 18/k_z^2&0\\
 0&300/k_{ss}^2
 \end{pmatrix}.}
\]

Thus the two composite directions are distinguishable and the matrix has
rank two, but its divergence is \(\varepsilon^{-2}\).  There is no variable
\(p^2\), no denominator \((p^2+M^2)^{-1}\), and hence no pole from which a
mediator mass or residue can be read.

The strongest non-circular continuation is to add only a positive canonical
boundary kinetic term and ask what analytic structure free normal modes
produce.  For masses \(m_j^2>0\), Wick's theorem gives

\[
 \boxed{
 \chi_{AA}(p^2)
 =\frac12\sum_{j\in A}B(p^2;m_j^2),
 \qquad \chi_{z,ss}=0,}
\]

where \(B\) is the ordinary two-particle bubble.  Its Källén--Lehmann
spectral density is

\[
 \boxed{
 \rho_A(s)
 =\frac1{32\pi^2}
 \sum_{j\in A}
 \sqrt{1-\frac{4m_j^2}{s}}\,
 \theta(s-4m_j^2).}
\]

This is positive continuum support beginning at the two-normal-mode
threshold.  It contains no delta function and no isolated pole.  In the
equal-mass canonical approximation,

\[
 \chi(p^2)
 =B(p^2;m^2)
 \begin{pmatrix}9&0\\0&150\end{pmatrix}.
\]

After unit normalization of the two composite currents, both channels have
the same spectral shape.  Their only intrinsic distinction is the
multiplicity ratio \(300/18=50/3\).  This is a rank-two matrix multiplying a
common continuum kernel, not two mediator particles.

At the affine wall, \(m_j^2=\varepsilon k_j\) sends all continuum thresholds
to zero.  For fixed \(s>0\),

\[
 \rho_A(s;\varepsilon)
 \longrightarrow\frac{d_A}{32\pi^2}.
\]

No finite-mass delta function emerges; the modes become a gapless continuum
and must remain in the wall EFT.

Physical boundary-current insertions do not change this conclusion.  If
\(V\) is the matrix of current-to-composite vertices, the induced current
kernel is

\[
 \Gamma_{JJ}(p)=V\chi(p)V^T.
\]

At strict bare matching the relevant vertex is zero by Gates 310 and 315, so
\(V_{\rm bare}=0\) and the physical response vanishes.  Granting the Gate-334
rank-two mediator vertices makes \(V\chi V^T\) nonzero and potentially rank
two, but it inherits the same branch cuts and creates no pole.

An isolated composite pole requires a new attractive interaction in the
quadratic-current channel.  For a matched kernel \(\Lambda\), bubble/RPA
resummation gives

\[
 \boxed{
 \chi_\Lambda(p)
 =\left[\chi_0(p)^{-1}-\Lambda\right]^{-1}.}
\]

A bound state below threshold satisfies

\[
 \det\left[1-\Lambda\chi_0(s)\right]=0,
 \qquad 0<s<4m_{\min}^2.
\]

No such \(Q_AQ_B\) attraction is present in the committed unpaired Gaussian
action.  Its finite value and subtraction are new Wilson data.  Two mediator
poles require a rank-two attractive kernel; a single isolated pole has
generically rank-one residue, while a rank-two residue at one mass requires
an additional degeneracy/tuning.

The strongest honest result is therefore

\[
 \boxed{
 \begin{gathered}
 \text{two independent static susceptibilities: derived},\\
 \text{positive two-particle continuum: derived after a kinetic completion},\\
 \text{isolated composite mediator pole: absent},\\
 \text{rank-two physical current residue: absent at bare matching}.
 \end{gathered}}
\]

The two-channel mediator of Gate 334 remains a consistent and minimal EFT
completion, but it is not generated as a composite pole by the presently
committed \(Y^{14}\) normal sector.

The exact audit is
`scripts/335_centre_traceless_composite_pole.py`.

## 1. What the committed theory actually defines

Gate 328 defines the ordinary real-boson determinant

\[
 \Gamma_\perp^{(1)}
 =\frac12\log\det(\varepsilon K_\eta),
 \qquad \dim K_\eta=318.
\]

This is a finite Hessian on the constraint-normal target at a fixed stable
quiver point.  It determines Gaussian moments and determinant responses.  It
does not specify:

1. a four-dimensional wave-function coefficient for the normal modes;
2. a causal or Euclidean boundary propagator;
3. their physical masses away from the FI Hessian eigenvalues;
4. a renormalized composite-operator subtraction;
5. a \(Q_AQ_B\) interaction kernel.

Consequently a literal pole search cannot be performed inside the committed
finite block.  A pole is a statement about the analytic continuation of a
momentum-dependent correlator.  The first part of this gate therefore
computes the exact object that **is** defined: the static connected
susceptibility.

## 2. Exact finite Gaussian correlator

Let \(n\) be a centred real Gaussian with covariance \(C\), and set

\[
 Q_A=\frac12n^TP_An.
\]

Wick's theorem gives

\[
 \langle Q_A\rangle=\frac12\operatorname{Tr}(P_AC),
\]

and

\[
 \boxed{
 \langle Q_AQ_B\rangle_c
 =\frac12\operatorname{Tr}(P_ACP_BC).}
\]

For \(C_\varepsilon=\varepsilon^{-1}K_\eta^{-1}\), every entry scales as
\(\varepsilon^{-2}\).  If \(K_\eta\) preserves \(\mathcal N_z\) and
\(\mathcal N_{ss}\), then

\[
 P_zC_\varepsilon P_{ss}=0
\]

and the mixed correlator vanishes.

In the block-scalar specialization,

\[
 \begin{aligned}
 \langle Q_z\rangle&=\frac{9}{\varepsilon k_z},&
 \langle Q_z^2\rangle_c&=\frac{9}{\varepsilon^2k_z^2},\\
 \langle Q_{ss}\rangle&=\frac{150}{\varepsilon k_{ss}},&
 \langle Q_{ss}^2\rangle_c&=\frac{150}{\varepsilon^2k_{ss}^2}.
 \end{aligned}
\]

The normalized currents

\[
 \widehat Q_A=Q_A/\sqrt{d_A}
\]

have

\[
 \langle\widehat Q_A^2\rangle_c
 =\frac1{2\varepsilon^2k_A^2}.
\]

Thus when \(k_z=k_{ss}\), even the static normalized susceptibilities are
identical.  The two-dimensionality comes from orthogonal multiplicity
spaces, not two different dynamical form factors.

### Theorem 2.1 (static composite susceptibility)

The committed unpaired normal determinant defines a positive diagonal
rank-two covariance for \((Q_z,Q_{ss})\) whenever both characteristic
subspaces are retained.  It diverges as \(\varepsilon^{-2}\) at the wall and
contains no information about an isolated mediator mass or pole residue.
\(\square\)

## 3. Minimal propagating completion

To ask the pole question without inserting a mediator, give each real normal
mode the minimal positive boundary operator

\[
 -\partial^2+m_j^2.
\]

No interaction is added.  In four Euclidean dimensions,

\[
 B_E(p^2;m^2)
 =\int\frac{d^4k}{(2\pi)^4}
 \frac1{(k^2+m^2)((k+p)^2+m^2)}.
\]

The logarithmic contact divergence is removed by one declared subtraction.
For example,

\[
 B_E^{\rm sub}(p^2;m^2)
 =-\frac1{16\pi^2}\int_0^1dx\,
 \log\left(1+\frac{x(1-x)p^2}{m^2}\right).
\]

Changing the subtraction adds a local constant.  It cannot create a
nonlocal pole.

Analytic continuation gives the positive spectral density

\[
 \rho_B(s;m^2)
 =\frac1{16\pi^2}
 \sqrt{1-\frac{4m^2}{s}}\,
 \theta(s-4m^2).
\]

The factor \(d_A/2\) from Wick contraction gives the density stated in the
executive result.

### Theorem 3.1 (free composite-spectrum no-go)

For any positive free normal spectrum, the connected correlator of a
quadratic current is a positive sum of two-particle spectral continua.  Its
spectral measure is absolutely continuous away from thresholds and contains
no isolated delta function.  Therefore the free unpaired normal sector has
no composite mediator pole. \(\square\)

This remains true if the 18 centre modes or 300 traceless modes have unequal
masses: the result is a sum of continua with several thresholds, not a pole.

## 4. Affine-wall limit

The FI collapse gives

\[
 m_j^2(\varepsilon)=\varepsilon k_j.
\]

Every two-particle threshold satisfies

\[
 s_{\rm th,j}=4\varepsilon k_j\longrightarrow0.
\]

At fixed timelike \(s>0\), each spectral-density summand tends to its massless
constant.  Thus

\[
 \rho_z(s;\varepsilon)\to\frac{18}{32\pi^2},
 \qquad
 \rho_{ss}(s;\varepsilon)\to\frac{300}{32\pi^2}.
\]

The static finite-dimensional susceptibility diverges as
\(\varepsilon^{-2}\); the four-dimensional subtracted bubble has the usual
infrared logarithm.  These are two shadows of the same loss of decoupling.
Neither is a finite Wilsonian mediator threshold.

## 5. Physical boundary-current insertions

Let \(J_f\) denote gauge-completed physical currents and write an interaction

\[
 \mathcal L_{JQ}=\sum_{f,A}V_{fA}J_fQ_A.
\]

At quadratic order in the physical currents, integrating the normal sector
gives

\[
 \Gamma_{fg}^{(2)}(p)
 =\left[V\chi_0(p)V^T\right]_{fg}.
\]

Three facts follow immediately:

1. \(\operatorname{rank}\Gamma^{(2)}\le\operatorname{rank}V\);
2. multiplying by \(V\) changes residues and species directions but not the
   pole/cut locations already present in \(\chi_0\);
3. the strict bare vertex is zero, so the current response is zero in the
   presently audited channel.

Gate 334 supplies a consistent rank-two \(V\) as an EFT extension.  With it,
the induced kernel is nonzero and can be species nonproportional.  Because
\(\chi_0\) has only continuum cuts, this does not retroactively derive the
mediator fields as composite particles.

## 6. Exact condition for a bound-state pole

Introduce an attractive matched interaction

\[
 \Delta\mathcal L_{QQ}
 =-\frac12Q^T\Lambda Q.
\]

Summing the bubble chain gives, up to the declared sign convention,

\[
 \chi_\Lambda
 =\chi_0+\chi_0\Lambda\chi_0+cdots
 =\left(\chi_0^{-1}-\Lambda\right)^{-1}.
\]

The pole equation is

\[
 \det(1-\Lambda\chi_0(s))=0.
\]

For one equal-mass diagonal channel, use the subtraction

\[
 B_M(s;m^2)
 =\frac1{16\pi^2}\int_0^1dx\,
 \log\frac{m^2}{m^2-sx(1-x)},
 \qquad0<s<4m^2.
\]

It increases from zero to

\[
 B_M(4m^2-;m^2)=\frac1{8\pi^2}.
\]

Since \(\chi_A=(d_A/2)B_M\), a sub-threshold solution in this subtraction
requires

\[
 \lambda_A>\lambda_{A,c}=\frac{16\pi^2}{d_A}.
\]

Hence

\[
 \lambda_{z,c}=\frac{8\pi^2}{9},
 \qquad
 \lambda_{ss,c}=\frac{4\pi^2}{75}.
\]

The numerical values are subtraction-dependent because a local \(Q_A^2\)
counterterm shifts \(B_M\).  Their role is diagnostic: a pole appears only
after specifying precisely the new matched interaction which Gate 6 says is
absent.

Two independent mediator poles require two attractive eigenchannels of
\(\Lambda\).  A single bound-state eigenvector gives a residue

\[
 R=rr^T
\]

of rank one.  A rank-two residue at one common mass requires two degenerate
solutions and therefore an extra symmetry or tuning.  The minimal generic
realization of Gate 334 is two separate simple poles, one in each
characteristic channel.

## 7. Why the existing interactions do not bind these composites

The committed unpaired action is Gaussian in the normal modes.  The
moment-map-square coupling of Gate 329 is

\[
 \rho_RQ_A,
\]

with an external physical background \(\rho_R\).  It changes the normal
Hessian and produces the finite trace \(C_R=\frac12\operatorname{Tr}T_R\).
It is not an attractive \(Q_AQ_B\) interaction and does not resum the
two-normal-particle bubble into a bound state.

The next determinant order is concave in the external \(\rho_R\), but that
also does not supply a normal-sector \(Q^2\) binding kernel.  The full
Mathai--Quillen branch cancels the acyclic normal contribution instead of
binding it, and it is an alternative theory which cannot be added to the
unpaired branch.

Introducing the Gate-334 mediator and then observing its pole would be
circular: the pole would be the elementary mediator propagator that was put
in.  A derivation requires a pole of the normal-sector correlator before
those fields are added.

## 8. Rank and normalization information that does survive

Although the pole test is negative, it yields two useful pieces of structure.

First, the centre and traceless composites have orthogonal Gaussian
covariance.  Thus the two-channel split of Gate 334 is dynamically admissible
and not collapsed back to a single algebraic direction.

Second, in the canonical equal-spectrum limit their unnormalized spectral
weights obey

\[
 \frac{\rho_{ss}}{\rho_z}
 =\frac{300}{18}=\frac{50}{3}.
\]

This ratio is fixed by mode counting.  It does not determine the physical
coupling ratio because canonically normalized currents divide by
\(\sqrt{d_A}\), after which the two free spectral functions are identical.
Any use of \(50/3\) as a Yukawa or mediator-coupling prediction would confuse
multiplicity with a normalized vertex.

## 9. Strongest theorem

### Theorem 9.1 (composite-mediator pole no-go)

In the committed unpaired affine-\(E_6\) constraint-normal theory:

1. the exact finite Gaussian connected correlator of
   \((Q_z,Q_{ss})\) is positive and block diagonal;
2. it has two static directions but diverges as \(\varepsilon^{-2}\) and has
   no momentum-dependent pole notion;
3. the minimal positive propagating completion gives a sum of two-particle
   bubble continua with no isolated spectral delta function;
4. the affine-wall limit moves the continuum thresholds to zero rather than
   producing finite-mass bound states;
5. strict physical current insertions vanish, while added rank-two vertices
   inherit the continuum analytic structure;
6. isolated poles require a new attractive \(Q_AQ_B\) kernel and matched
   subtraction; two generic mediator particles require two attractive
   eigenchannels.

Therefore the two massive boundary mediators of Gate 334 are not composite
poles of the current bare normal theory.  They remain irreducible new EFT
content unless an additional microscopic interaction supplies the required
rank-two attractive kernel. \(\square\)

## 10. Programme consequence

This closes the most conservative attempt to derive the mediator without new
fields.  The physical pushforward programme now has a clean partition:

- the finite-cover Haar correspondence canonically supplies the generation
  carrier and metric;
- the centre/traceless split canonically supplies two available ALE composite
  channels;
- the free unpaired dynamics does not turn those channels into particles;
- a rank-two boundary vertex or attractive kernel is genuine new matching
  data.

The next viable route is therefore not another free determinant.  It is to
classify whether an already committed non-Gaussian sector—most plausibly an
instanton collective-coordinate interaction or a gauge-completed
four-fermion boundary operator—induces a negative \(Q_AQ_B\) kernel with two
attractive eigenchannels.  If none does, the mediator sector should be
declared explicitly as part of the EFT rather than described as emergent.
