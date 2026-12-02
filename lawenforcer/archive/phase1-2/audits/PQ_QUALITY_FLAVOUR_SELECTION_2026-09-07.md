# PQ quality, quotient anomalies, and finite flavour selection

7 September 2026. New unnumbered construction; the earlier programme and frozen
evaluators are unchanged. This note proves an obstruction for the old PQ spectrum,
constructs an explicitly enlarged anomaly-free gauge EFT, and gives stable finite
CP-invariant flavour selectors. It does **not** derive the new fields or selector
coefficients from the metric bundle, establish an observed viable axion model, or
supply a quantum-gravity completion. The combined quality/running constraint below
is essential to that distinction.

The starting modules are [protected phase matching](PROTECTED_PHASE_MATCHING_2026-09-07.md)
and [physical parity/flavour completion](PHYSICAL_CP_FLAVOUR_COMPLETION_2026-09-07.md).
Their elementary parity parent and frozen Wilson-Higgs graph are different
carriers; this note does not identify their actions or domains silently.

## 1. The existing PQ spectrum has no nontrivial gauge subgroup

For the previously supplied three down-type Dirac triplets, one charged Dirac
singlet and eight neutral Dirac singlets, the mass-phase index on a faithful
SM-quotient bundle is

\[
 I_{\rm PQ}=3I(E)-I(\det E)-8I(1)
 =\int_X[c_1(E)^2-3c_2(E)]=3Q_3.                 \tag{1}
\]

Here \(E\) is the rank-three bundle seen by \((3,1,-1/3)\). Its determinant is
the representation \((1,1,-1)\). The rank, gravitational and Abelian contributions
cancel in the displayed index combination. A rotation by \(2\pi/n\) can be a
gauge symmetry only if \(n\) divides every value of (1).

Two explicit closed spin backgrounds suffice to obstruct every \(n>1\).
On \(S^4\), an ordinary SU(3) instanton with \(c_2(E)=1\), \(c_1(E)=0\) gives
\(I_{\rm PQ}=-3\). On \(S^2\times S^2\), take integral generators \(a,b\),
\(a^2=b^2=0\), \(\int ab=1\), and a line bundle \(L\) with \(c_1(L)=a+b\).
Set \(E=L\oplus1\oplus1\), \(F=L^{-1}\oplus1\). Then
\(\det E\det F=1\), so these define a bundle for
\(S(U(3)\times U(2))\), the faithful SM group. The base is spin and (1) equals
2. Consequently \(\gcd(3,2)=1\): **even the apparent Z3 protection fails on the
allowed quotient bundles**. This necessary-condition obstruction needs no
assumption about uncomputed torsion anomalies. Added anomaly-cancelling matter,
inflow, or restrictions on allowed backgrounds change the question.

The distinction between an ordinary-instanton check and a genuine discrete gauge
anomaly test is also explained in [Hsieh, Discrete gauge anomalies revisited](https://arxiv.org/abs/1808.02881).

## 2. A declared enlarged gauge EFT

Choose an even integer \(N\ge6\). Supply the gauge group

\[
 G_{\rm SM}\times U(1)_X\times U(1)_V,              \tag{2}
\]

on oriented spin spacetime. Existing light SM and flavour fields have \(X=V=0\).
Two complex scalars, distinct from the Hermitian flavour matrices below, have
charges \(S_{\rm PQ}:(2,0)\), \(T_{\rm PQ}:(2N,0)\), and expectation values
\(f e^{it}/\sqrt2\), \(F e^{iu}/\sqrt2\).

A pack with integer parameter \(a\) has these **physical** left/right charges:

| Dirac field | SM representation | multiplicity | \(X_L,X_R\) | \(V_L=V_R\) |
|---|---|---:|---|---|
| \(D_1,D_2\) | \((3,1,-1/3)\) | 2 | \((a,-a)\) | +1 |
| \(D_3\) | \((3,1,-1/3)\) | 1 | \((a,-a)\) | -1 |
| \(E\) | \((1,1,-1)\) | 1 | \((-a,a)\) | +1 |
| \(N_j\) | \((1,1,0)\) | 8 | \((-a,a)\) | +1 |

Take \(N\) ordinary packs with \(a=1\), and one mirror pack with \(a=-N\).
Ordinary D masses use \(S_{\rm PQ}\), E/N masses use \(S_{\rm PQ}^*\); mirror D
masses use \(T_{\rm PQ}^*\), mirror E/N masses use \(T_{\rm PQ}\). Yukawa
coefficients, including any matrices among identical-charge species, are supplied.
For positive eigenvalues their thresholds are \(y_i f/\sqrt2\) and
\(\widetilde y_i F/\sqrt2\). A simple illustrative witness takes them positive
and diagonal. No representation, multiplicity, hierarchy or coupling in (2) is
claimed to follow from the finite algebra.

There is a renormalizable accidental PQ symmetry with \(S_{\rm PQ}\mapsto
e^{i\beta}S_{\rm PQ}\), \(T_{\rm PQ}\) neutral, ordinary fermion charges
\(X_{L,R}/2\), and mirror fermions PQ-neutral. All heavy V charges are odd and
nonzero. Thus V forbids light-heavy bilinear mixing and sterile Majorana masses.
For even N, ordinary X charges are odd and mirror charges even, whereas scalar X
charges are even: no polynomial scalar insertion permits an ordinary/mirror
bilinear. Allowed same-charge renormalizable Yukawas preserve this accidental PQ.
The stronger all-operator statement is proved in section 4.

The V choice \((+1,+1,-1)\) for the three D fields is intentional. Giving all
three V=+1 would leave an unwanted PQ mixed bundle term \(2c_1(E)c_1(V)\).

## 3. Local and global gauge anomalies of the new sector

Use left-minus-right anomaly sums. Within each pack the X-gravitational,
X-cubed, XY-squared and XV-squared anomalies vanish by the weighted cancellation
\(9-1-8=0\) (with the indicated hypercharge weights for XY-squared). X-squared-Y
and X-squared-V vanish within each symmetric chiral pair. The XYV anomaly is
\(-2a\sum v_D+2av_E=0\). With \(2T(3)=1\), SU(3)-squared-X is \(6a\);
the N ordinary packs and one mirror cancel it. There are no added weak
doublets. All pure SM/V anomalies are vectorlike. These statements include every
cubic combination of Y,X,V, not only the more familiar two-factor tests. The
companion script checks them with rational arithmetic.

Local cancellation alone would be insufficient. The **new representation**
factors through

\[
 U(3)\times U(1)_X\times U(1)_V.                 \tag{3}
\]

The U(3) factors are E, det E and the trivial representation, and the weak
factor acts trivially. For this actual target we can compute the relevant spin
bordism group explicitly. Write its integral cohomology as
\(\mathbb Z[a,b,c,C_2,C_3]\), where a,b,c have degree 2, \(C_2\) degree 4,
and \(C_3\) degree 6. It is torsion-free and concentrated in even degrees.
In total degree five of the spin AHSS, the only potentially nonzero entry is
\(E^2_{4,1}=H_4(-;\mathbb Z_2)\), of dimension seven, with dual basis

\[
 a^2,b^2,c^2,ab,ac,bc,C_2.
\]

The outgoing \(d_2\), dual to \(Sq^2:H^2\to H^4\), has rank three since
\(Sq^2a=a^2\), etc. Its kernel has dimension four. The incoming differential
from \(H_6(-;\mathbb Z)\), with reduction mod 2, is dual to

\[
 Sq^2(ab)=a^2b+ab^2,\quad Sq^2(ac)=a^2c+ac^2,\quad
 Sq^2(bc)=b^2c+bc^2,\quad Sq^2(C_2)=aC_2+C_3.       \tag{4}
\]

These four images are independent; squares map to zero. Thus incoming rank four
exhausts the outgoing kernel, and \(E^3_{4,1}=0\). All other total-degree-five
entries were zero, so there is no remaining extension:

\[
 \Omega_5^{\rm Spin}(BU(3)\times BU(1)^2)=0.       \tag{5}
\]

The spin-AHSS differential convention and the Chern-class Steenrod formula are
given in [Davighi, Gripaios and Lohitsiri, Global anomalies in the Standard Model(s) and beyond](https://arxiv.org/html/1910.11277v3),
especially their equation (4.32); (4)–(5) compute our particular representation
target. Combining (5) with the identically cancelled local anomaly polynomial
trivializes the new-sector gauge anomaly. Pulling this trivial anomaly back
through the faithful SM group preserves that conclusion. This is not an inference
from \(\pi_4(U(3))\) alone. The existing light-sector measure remains a separate
premise; nonspin, Pin, boundary, defect and quantum-gravity extensions are not
proved here. The relation between local anomalies, bordism and determinant-line
phases is described in [García-Etxebarria and Montero, Dai-Freed anomalies in particle physics](https://arxiv.org/abs/1808.00009).

The physical mass phase is also globally controlled. Let v denote \(c_1(V)\).
Per pack, the phase-index combination is

\[
 \sum_{r=1}^3 I(E\otimes V^{v_{D_r}})
 -I(\det E\otimes V)-8I(V).
\]

Its \(c_1(E)v\) coefficient is \(\sum v_D-1=0\), its \(v^2\) coefficient is
\((3\sum v_D^2-1-8)/2=0\), and its rank is zero. The result is exactly (1).
PQ anomalies involving X also vanish by the symmetric-charge sums. Consequently
the N ordinary scalar phases minus the mirror phase give the anomalous
topological character in the matched Higgs EFT,

\[
 \exp\{i\psi(3Q_3)\},\qquad \psi=Nt-u.           \tag{6}
\]

Equation (6) is not the entire fermion determinant on arbitrary X bundles.
Nonvanishing charged S/T fields restrict the Higgs bundle stratum; zeros and
defects require patching and additional matching. Derivative couplings and other
interactions remain in the effective action. In particular, the previous
vectorlike-Dirac nonzero-mode-pair argument cannot be reused field by field in
the presence of these chiral X couplings. The full closed-spin UV gauge-anomaly
proof (3)–(5) and the Higgs-stratum topological character are separate statements.

The primitive angle psi has period \(2\pi\); X acts by
\((t,u)\mapsto(t+2\alpha,u+2N\alpha)\). A \(2\pi\) accidental PQ rotation
of the ordinary fermions equals the residual X transformation \(\alpha=\pi\)
when N is even. If T condenses first, X leaves Z_(2N); after S condenses the
unbroken subgroup is Z2. This is a Higgs subgroup of the complete anomaly-free
theory, not the anomalous subgroup of the old spectrum in section 1. Integrating
out anomalous subsets requires their matched Wess-Zumino terms.

## 4. A bound on every polynomial PQ-breaking operator

Consider any gauge-invariant local polynomial, allowing light fields, derivatives,
field strengths, conjugates and arbitrarily many heavy fermions. Let \(r_o\)
be its net ordinary-fermion X charge, \(Nr_m\) its net mirror-fermion X charge,
and \(p_s,p_t\) the signed numbers of scalar S,T factors. Every heavy fermion's
V charge is odd; hence its net V charges obey \(v_o=r_o\pmod2\),
\(v_m=r_m\pmod2\). V invariance implies \(r_o+r_m\) even. X invariance gives

\[
 r_o+Nr_m+2p_s+2Np_t=0.
\]

For even N, \(r_o\) is even; V invariance then makes \(r_m\) even. The
accidental PQ charge therefore satisfies the exact selection rule

\[
 Q=p_s+r_o/2=-N(p_t+r_m/2)\in N\mathbb Z.          \tag{7}
\]

If the polynomial contains \(n_o,n_m\) ordinary/mirror fermion factors, its
canonical dimension obeys

\[
 d\ge |p_s|+\tfrac32n_o+|p_t|+\tfrac32n_m
 \ge |Q|+n_o+|p_t|+\tfrac32n_m.                  \tag{8}
\]

For nonzero Q, \(|Q|\ge N\), and its cancellation in (7) requires either a
T factor or nonzero mirror charge. The last compensating cost in (8) is at least
one. Thus **all polynomial PQ breaking has dimension at least N+1**. Equality
requires only scalars and is realized by \(S_{\rm PQ}^N T_{\rm PQ}^*\) or its
conjugate. Light neutral fields and derivatives only increase the dimension.
This proves the claim for fermionic operators too; it is not just a scan of
scalar monomials.

The statement assumes a local UV polynomial/analytic expansion at S=T=0. It does
not bound nonpolynomial defect or quantum-gravity effects. Threshold-generated
coefficients and contributions from all higher operators must still be matched.
Gauging X protects a high leading dimension, not an exact global PQ symmetry.

The first allowed term and its amplitude are

\[
 \frac{cS_{\rm PQ}^N T_{\rm PQ}^*}{M^{N-3}}+\mathrm{h.c.},\qquad
 \Lambda_b^4=2|c|M^4\left(\frac{f}{\sqrt2M}\right)^N
                       \frac{F}{\sqrt2M}.        \tag{9}
\]

With \(\Theta=\theta_{\rm matched}+3\psi\), the small-displacement stationarity
equation is \(3\chi\sin\Theta+\Lambda_b^4\sin(\psi+\delta)=0\) for a
single-cosine QCD approximation. More generally the same leading expansion uses
the positive susceptibility \(\chi=V_{\rm QCD}''(0)\). Near a CP-conserving QCD
minimum, the first-order displacement satisfies

\[
 |\delta\Theta|\le\Lambda_b^4/(3\chi)+|\kappa_{\rm CP}|/\chi
 +O((\Lambda_b^4/\chi)^2,\kappa_{\rm CP}^2/\chi^2). \tag{10}
\]

Thus the previous exact change-of-variable identity becomes approximate. Even
this leading quality statement needs supplied bounds on c, higher coefficients
and the weak-CP tadpole; it is not guaranteed by the gauge charge table alone.

## 5. Physical costs and the joint quality/running window

Take positive radial potentials
\(\lambda_S(|S|^2-f^2/2)^2+\lambda_T(|T|^2-F^2/2)^2\), with allowed portals
either supplied or matched to zero for this witness. Their radial masses are
\(m_{\rho S}^2=2\lambda_S f^2\), \(m_{\rho T}^2=2\lambda_TF^2\) absent portals.
At tree level, without kinetic mixing involving X,

\[
 m_X^2=4g_X^2(f^2+N^2F^2),\qquad
 f_\psi^2=\frac{f^2F^2}{f^2+N^2F^2},\qquad
 m_a^2=9\chi/f_\psi^2.                            \tag{11}
\]

The middle expression follows by minimizing the scalar phase kinetic energy over
the X connection; the phase term is \(\frac12 f_\psi^2(\partial\psi)^2\).
Small (9) relative to \(\chi,\lambda_Sf^4,\lambda_TF^4\) gives stable local
radial/axion branches by the implicit-function theorem. A negative high-degree
term cannot be extrapolated to arbitrarily large fields without a UV potential;
this is a finite-cutoff EFT. Positive higher invariants may stabilize a chosen
extension but are further coefficients.

V remains a **new massless gauge boson**. Hypercharge/V kinetic mixing is allowed
and generated. In charge-normalized connections use
\(-\frac14 K_{ab}F_aF_b\), \(dK/d\log\mu=-B/(8\pi^2)\). Above all new
thresholds, the new-field one-loop coefficients are

\[
 \Delta B_{YY}=\frac83(N+1),\quad B_{VV}=24(N+1),\quad
 B_{YV}=-\frac83(N+1),\quad B_{XY}=B_{XV}=0,
\]
\[
 B_{XX}=24N(N+1)+\frac43(1+N^2).                 \tag{12}
\]

The last scalar contribution includes S and T. Each pack has
\(\sum_{\rm Dirac}d\,YV=-2\), with two Weyl chiralities in the beta function.
The old all-positive-V assignment would give -4 and different physics. Vanishing
one-loop X mixing is not a claim of protection from every higher-order or
threshold term; (11) is the explicitly unmixed tree witness. A general positive
K requires ordinary kinetic diagonalization followed by diagonalization of the
rank-one Higgs mass matrix. In charge-normalized notation that mass matrix has
only \(M_{XX}^2=4(f^2+N^2F^2)\); its one massive eigenvalue after kinetic
normalization is \(4(f^2+N^2F^2)(K^{-1})_{XX}\). There remain two massless
Abelian directions before electroweak breaking.

There are 3N extra ordinary coloured Dirac thresholds and three mirror thresholds.
With all six SM quarks active, QCD has \(b_0=7-2N\) between ordinary and mirror
thresholds and \(b_0=5-2N\) above both. Thus increasing N loses asymptotic freedom
and reduces the available cutoff hierarchy. In a sharp one-loop threshold
approximation, for \(\mu_D\le\mu_*\le M\),

\[
 g_s^{-2}(M)=g_s^{-2}(\mu_D)+\frac{7-2N}{8\pi^2}\log\frac{\mu_*}{\mu_D}
                  +\frac{5-2N}{8\pi^2}\log\frac M{\mu_*}.          \tag{13}
\]

Other mass orderings must be integrated in their actual order. In particular,
small Yukawas do not justify starting the running only at f when the coloured
threshold is \(y_Df/\sqrt2<f\).

For the simple slice F=f, c of known size, and all coloured fields active by f,
put \(L=\log(M/f)\). To guarantee the leading quality bound
\(|\delta\Theta|\lesssim\epsilon\) for arbitrary phases of (9) requires

\[
 (N-3)L\ge A_N:=\log\frac{|c|f^4}{3\epsilon\chi}
                         -\frac{N-1}{2}\log2.                    \tag{14}
\]

A simultaneously controlled coupling \(g_s(M)\le g_{\max}\) requires

\[
 L\le\frac{8\pi^2[g_s^{-2}(f)-g_{\max}^{-2}]}{2N-5}.             \tag{15}
\]

Equations (14) and (15), with positive right side and threshold corrections, must
hold **together** for this phase-independent quality guarantee. A specially
aligned breaking phase can evade (14), but then its alignment is additional
strong-CP input rather than a symmetry protection. Sending \(g_{\max}\) to
infinity gives only an optimistic
one-loop no-Landau necessary test, not perturbative control. Neglecting the
normalization term in \(A_N\), the available exponent \((N-3)L\) saturates at
\(4\pi^2/g_s^2(f)\) at large N; it does not grow indefinitely. The normalization
factor \(2^{-(N-1)/2}\) also cannot justify arbitrary N: the multiplicity loop
parameter \(3(N+1)g_s^2/(16\pi^2)\), the X/V beta functions, Yukawas and the
thresholds have to remain controlled.

For illustration only, supply \(g_s^2(f)=0.4\), \(\chi/f^4=10^{-40}\),
\(\epsilon=10^{-10}\), c=1 and F=f. These dimensionless inputs are not a
claim of a fitted physical QCD benchmark. For N=6,8,10,12, (14) exceeds even the
optimistic no-Landau upper bound; the checker supplies the table. More generally
one may not choose a very small gauge coupling and independently borrow a large
physical susceptibility: dimensional transmutation, quark masses and matching
link them. No observed viable PQ-quality point is established here.

| N | Required log(M/f) for the phase-independent quality bound | Optimistic one-loop no-Landau upper bound |
|---:|---:|---:|
| 6 | 37.4326 | 28.1989 |
| 8 | 22.3209 | 17.9447 |
| 10 | 15.8445 | 13.1595 |
| 12 | 12.2465 | 10.3891 |

There is nevertheless a simple internally perturbative **gauge-EFT** witness,
which deliberately fails the phase-independent quality test. Set N=6, F=f, M=2f,
\(|c|=10^{-6}\), all heavy Yukawas
0.02, \(\lambda_S=\lambda_T=0.001\), and at \(\mu_0=f/100\) take
\(g_s^2=0.4\), \(g_Y^2=0.1\), \(g_X^2=10^{-6}\), \(g_V^2=10^{-4}\),
with zero initial Abelian mixing. The heavy fermion, radial and X masses are
between \(\mu_0\) and M; the massless V field and light axion are excluded from
that statement. Overestimating heavy-field running by making them active already at
\(\mu_0\), use \(\log200<6\), \(8\pi^2>72\). Then
\(g_s^{-2}(M)>5/2-7/12=23/12\) and the colour multiplicity loop parameter is
less than \(21(12/23)/144<0.077\). Including the light SM value \(B_{YY}=41/6\),
the YV kinetic block has \(K_{YY}>7.875\), \(K_{VV}>9986\), and
\(|K_{YV}|<14/9\); it stays positive. X starts with \(K_{XX}=10^6\) and loses
less than 89; all Abelian loop parameters are small. Heavy Yukawa multiplicity
corrections are below 0.001 under the conservative 126-field count. Here
\(\Lambda_b^4/f^4=10^{-6}2^{-5/2}/8\simeq2.21\times10^{-8}\), small relative
to the radial potential and its N-enhanced derivatives. It nevertheless fails
the phase-independent \(\epsilon=10^{-10}\) quality test whenever
\(\chi\le f^4\). A specially aligned phase would be an additional input.
This separates
an anomaly-free perturbative cutoff theory from a claimed solution of physical
axion quality. Stable heavy coloured species, the massless V boson and their
cosmology are additional physical costs, not hidden predictions.

If exact f,F rather than their negligible perturbative shifts are desired in
this witness, radial quadratic coefficients can be matched explicitly. At a
minimum of the breaking cosine let A denote its positive amplitude at f,F. Set
\(v_S^2=f^2-NA/(\lambda_Sf^2)\),
\(v_T^2=F^2-A/(\lambda_TF^2)\) in the two radial wells. Their Hessian at f,F is
\[
 \begin{pmatrix}
 2\lambda_Sf^2-N(N-2)A/f^2&-NA/(fF)\\
 -NA/(fF)&2\lambda_TF^2+A/F^2
 \end{pmatrix}.                                             \tag{16a}
\]
For the displayed witness both diagonal entries exceed 0.001999 f² and the
off-diagonal magnitude is below \(1.33\times10^{-7}f^2\), so it is positive.
This optional matching makes the heavy-threshold example exact in the isolated
radial/breaking sector; additional QCD terms are separately matched. It does
not turn its failed phase-independent quality bound into a physical prediction.

## 6. A finite CP-invariant flavour selector

Return to the elementary parity/flavour module. Write its Hermitian flavons as
\(A=S/M_F\), \(B=T/M_F\), and \(D=\operatorname{diag}(1,\omega,\omega^2)\).
Deck acts by simultaneous D conjugation; CP acts by complex conjugation. These
generate a six-element group. For any target pair with six distinct orbit points
\((A_g,B_g)\), define

\[
 V_F=\lambda M_F^4\prod_{g=1}^6
       (\|A-A_g\|_F^2+\|B-B_g\|_F^2),\qquad\lambda>0.           \tag{16}
\]

This is an actual local degree-twelve polynomial in the real flavon components,
with highest coefficient proportional to \(M_F^{-8}\). Deck and CP permute its
factors. Its coefficients are real in real component coordinates; the action is
CP invariant even when a selected vacuum is not. It is nonnegative and coercive,
and its zero set is exactly the finite orbit. At an isolated orbit point, its
Hessian in orthonormal real Hermitian coordinates is

\[
 2\lambda M_F^2\prod_{h\ne g}
 (\|A_g-A_h\|_F^2+\|B_g-B_h\|_F^2)\ I_{18}>0.                  \tag{17}
\]

Thus (16) supplies isolated stable CP-conjugate vacua, rather than postulating a
complex target without including its CP image. It is a declared finite selector;
the target and coefficients are new inputs, not metric predictions.

A fully rational target is

\[
 A_0=\frac1{10}\begin{pmatrix}10&1&1\\1&20&1\\1&1&30\end{pmatrix},\qquad
 B_0=\frac1{10}\begin{pmatrix}40&i&3\\-i&50&2\\3&2&60\end{pmatrix}. \tag{18}
\]

Both are positive definite by strict Gershgorin bounds. The permitted low-degree
deck invariant and a full-family CP invariant are, exactly,

\[
 I_{2,12}=\operatorname{Im}\operatorname{Tr}(P_1AP_2B)=-1/100,
 \qquad \frac{\operatorname{Tr}[A,B]^3}{6i}=89/20000.              \tag{19}
\]

The projectors \(P_i\) are the deck eigenspace projectors; these tensors are
transported with a passive family-basis change. A nonzero I2 changes sign under
CP and is deck invariant, so the CP image cannot belong to the same deck orbit.
Distinct deck transforms already separate the A12 entry. Every pair of orbit
points has squared distance at least \(3/50\): different deck powers contribute
\(2(1/10)^2|1-\omega|^2=3/50\) through A12; equal powers and opposite CP
contribute \(2(2/10)^2=2/25\) through B12. Hence (17) is bounded below by
\(2\lambda M_F^2(3/50)^5\). With a real \(\Phi=\operatorname{diag}(2,1)\),
\(M_u=2A+B\), \(M_d=A+2B\) are positive, and the checker verifies a nonzero
exact \(\det[M_uM_u^\dagger,M_dM_d^\dagger]\). This is physical weak CP, not
just an off-diagonal phase removable by basis choice.

## 7. Include the degree-two phase source in a stable vacuum

The earlier source \(I_2 K_\Phi\), with
\(K_\Phi=i(\det\Phi-\det\Phi^*)(r_R-r_L)\), is allowed. It need not be
matched away. Keep the earlier nonnegative \(V_\Delta,V_X,V_{\rm align}\),
and replace its two Phi squares as follows. Let \(r=r_R-r_L\),
\(d=k_uk_d\), \(k_u>0\), real \(\eta\), and

\[
 C(A,B,r)=d+i\eta I_{2,12}(A,B)r,
\]
\[
 V_\Phi=\lambda_\Phi
  [\operatorname{Tr}\Phi^\dagger\Phi-k_u^2-|C|^2/k_u^2]^2
           +\rho|\det\Phi-C|^2,\qquad\lambda_\Phi,\rho>0.       \tag{20}
\]

This is a finite polynomial EFT with supplied inverse powers of \(k_u\) and
\(M_F\), not a claimed renormalizable potential. Under CP, I2 changes sign;
under parity, r changes sign and \(\Phi\mapsto\Phi^\dagger\). In both cases
C is conjugated. Thus (20) preserves both action symmetries. Its determinant
square expands as

\[
 \rho|\det\Phi-d|^2+\rho\eta I_2 K_\Phi
                         +\rho\eta^2 I_2^2r^2.                 \tag{21}
\]

The lower-degree CP source is present with its stabilizing positive completion.
At each flavon-orbit vacuum, take

\[
 \Delta_R=w e_4e_1^T,\quad\Delta_L=0,\quad
 \Phi=\operatorname{diag}(k_u,C/k_u),\quad X_A=c_XQ_A.           \tag{22}
\]

All terms in the full displayed scalar potential vanish. In particular the first
Phi column still has squared norm \(k_u^2\), so the retained alignment square
vanishes exactly. Every term is nonnegative: (22) is a global classical minimum.
The strict flavon Hessian (17) and the positive squares exclude negative coupled
flavon/Phi modes. For C nonzero and \(k_u^4\ne |C|^2\), the trace/determinant
Jacobian has full rank in the two radial directions, giving positive radial
curvature after gauge directions are removed. Along the relative phase path
\(\Phi_{22}\mapsto e^{i\varphi}\Phi_{22}\), the second variation is
\(2\rho|C|^2>0\). This proves classical stability; it does not claim a radiative
minimum without running/matching the new coefficients.

For the target (18), take w=1, \(k_u=2,k_d=1,\eta=1\) in a chosen mass unit.
Then \(C=2-i/100\), \(|C|^2=40001/10000<16\), and the stable Phi phase is
nonzero. The actual quark matrices in this phase are
\(M_u=2A+(1+i/200)B\), \(M_d=(1-i/200)A+2B\). The companion checker also
evaluates their physical Hermitian commutator exactly. The phase does not vanish
because Hermitian flavons were chosen. A matched axion can relax the resulting
constant strong angle subject to (10); that does not erase weak CP or select
the flavour matrices.

## 8. Rigorous nonuniqueness with the same masses

The selector has enough free data to produce inequivalent physical answers even
when CP is imposed on the action. For a direct witness use \(\eta=0\),
\(k_u=2,k_d=1\) and the same positive quark spectra in each model:

\[
 M_u=\tfrac1{20}\operatorname{diag}(1,2,3),\qquad
 M_d=\tfrac1{20}V\operatorname{diag}(4,5,6)V^\dagger,
\quad A=(2M_u-M_d)/3,\quad B=(2M_d-M_u)/3.                       \tag{23}
\]

For either target use its six-point CP/deck selector (16). Let \(F_3\) be the
unitary three-point Fourier matrix and
\(R=\begin{psmallmatrix}3/5&4/5&0\\-4/5&3/5&0\\0&0&1\end{psmallmatrix}\).
Choose \(V_A=F_3\), \(V_B=RF_3\). Both have the identical supplied spectra,
kinetic and gauge data, but

\[
 J_A^2=1/108,\quad J_B^2=49/67500,\qquad
 |V_{ud,A}|=1/\sqrt3,\quad |V_{ud,B}|=7/(5\sqrt3).              \tag{24}
\]

CP can reverse J but cannot change its square or these moduli. Passive family
basis changes cannot do so either. Thus these are inequivalent CP-invariant
actions and their CP-conjugate vacua, not two notations for the same prediction.
Varying the real rotation gives a continuum of such actions. These exact
counterexamples prove that the present symmetry/metric/positive-mass premises
do not uniquely predict the CKM matrix. Finite classical flavour selection is
constructible; a derived selector, matching its allowed lower-degree coefficients,
and its quantum stability are additional tasks.

## 9. Verification and scope of the new result

The companion Python checker uses exact rational charge sums, explicit mod-two
AHSS differential matrices and exact Gaussian-rational CP invariants. Floating
point orbit/CKM evaluations are transcription diagnostics only: the invariance,
dimension bound, anomaly trivialization and nonnegative-vacuum arguments are the
analytic proofs above. Its JSON records source hashes, local sums, the two old
index witnesses, the global computation, beta functions, a joint quality/running
table, the deliberately non-quality perturbative witness and the exact flavour
checks. It never promotes a sampled bound to a universal certificate.

What is achieved is an old-spectrum obstruction, a specified anomaly-free
finite-cutoff gauge protection with a proved operator-dimension bound, and a
stable CP-symmetric selector plus a no-unique-prediction theorem. A physical
PQ-quality solution still requires a jointly viable threshold/RG/susceptibility
window, Wilson-coefficient bounds, the weak-CP contribution and phenomenology of
the added matter and V boson. A full UV completion, determinant-line result on
nonspin or reflected backgrounds, and derivation of the selector from the metric
programme remain outside this construction.
