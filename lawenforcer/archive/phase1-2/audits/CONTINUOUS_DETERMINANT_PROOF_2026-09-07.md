# Continuous bounds for the current v2 lepton determinant magnitudes

Date: 2026-09-07. This is an unnumbered research proof for the pinned synthetic
Card and its declared large-W scaling family. It does not change a frozen
evaluator, promote a physical Card, establish determinant phases, or certify a
quadrature on a finite interval. The accompanying Python file checks exact
rational inequalities on the actual loaded matrices and checks transcription
identities at high precision. The finite samples are not the proof.

## 1. Objects, conventions, and theorem

The input sources are pinned in `CONTINUOUS_DETERMINANT_PROOF_2026-09-07.py`:
`GATE761A_SYNTHETIC_VALIDATION_CARD.json`, the neutral 24 by 24 engine, the
neutral real-map engine, the boundary-response engine, and
`GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py`. All statements below concern
their constant-background **v2** neutral and charged determinant magnitudes.
Write

\[
 R_N(q,\theta)=\log|\det X_{24}(q,\theta)/\det X_{24}(q,0)|,
 \quad R_e(q,\theta)=\log|\det M_{24}(q,\theta)/\det M_{24}(q,0)|,
 \quad \Xi=-2R_e-R_N.
\]

The family is its exact mathematical trajectory: \(s=W_0/W\in(0,1]\), short
length \(s/4\), short masses divided by \(s\), short far and high junction
kinetics multiplied by \(s\), bridges multiplied by \(\sqrt{s}\), long data
fixed, high Majorana mass fixed, and neutral cross kinetic/mass blocks scaled
as declared by the family. In particular its complete local kinetic matrix
has the congruence \(K(s)=D_s K_0 D_s\), where
\(D_s=\operatorname{diag}(\sqrt{s}I_6,I_6)\). Independently rounded floating
point family instantiations are diagnostic approximations to this trajectory.

**Theorem.** On this exact family, for every real \(\theta\), every \(s\in(0,1]\),
and every \(q>0\), both determinants above are nonzero. For \(q\ge24\),

\[
 |R_e|\le1120e^{-2q},\qquad |R_N|\le2240e^{-2q},
 \qquad |\Xi|\le4480e^{-2q}.                       \tag{1}
\]

For \(0<q\le1\),

\[
 |R_e|\le138+54\log(1/q),\quad
 |R_N|\le276+108\log(1/q),\quad
 |\Xi|\le552+216\log(1/q).                        \tag{2}
\]

Consequently, the normalized omitted tails obey

\[
 {1\over8\pi^2}\int_Q^\infty q^3|\Xi|\,dq
 \le {4480e^{-2Q}\over8\pi^2}
 \left({Q^3\over2}+{3Q^2\over4}+{3Q\over4}+{3\over8}\right),\quad Q\ge24,
                                                               \tag{3}
\]
\[
 {1\over8\pi^2}\int_0^\delta q^3|\Xi|\,dq
 \le {\delta^4\over8\pi^2}
 \left({303\over2}+54\log(1/\delta)\right),\quad0<\delta\le1.       \tag{4}
\]

Every constant is independent of \(s\) and \(\theta\). These bounds also apply
to the fixed pinned Card at \(s=1\). They provide uniform integrable tails;
identifying the actual pointwise large-W limit is the separate construction
owned by the large-W proof. No assertion here substitutes a bare-response
sample for a complete-block estimate.

## 2. Exact Card inequalities

Use the Euclidean operator norm. Exact rational arithmetic on the loaded
binary matrix entries verifies:

* Each of the four far kinetic matrices satisfies
  \(I/12\le Z\le I/4\).
* Each of the four junction kinetic matrices, and the full neutral \(K_0\),
  satisfies \(I/8\le K\le I/4\).
* The local neutral mass is **complex symmetric**, \(M_0^T=M_0\), with
  \(\|M_0\|\le1\). Both bridge norms are at most \(1/8\).
* The long length is 1, the short base length is \(1/4\), all base masses
  have magnitude at most \(3/2\), and the long masses have magnitude at most
  \(1/2\). Bulk mass matrices are real diagonal. Long doublet/singlet masses
  coincide, so the Wilson rotation commutes with the bulk transfer.

The checker uses \(|\Re z|+|\Im z|\) to bound each entry modulus, the larger
of the maximum row and column sums to bound the operator norm, and Hermitian
Gershgorin lower bounds. It first checks Hermiticity/symmetry exactly. Thus no
numerical eigenvalue approximation is used to establish these inequalities.

## 3. Exact determinant factorizations

For either edge let \(N,D\) be its all-left v2 boundary matrices, and set
\(W=-D^{-1}N\). Let \(D_{12}=\operatorname{diag}(D_h,D_l)\) and similarly
\(W_{12}\). In the neutral sector put

\[
 X_j=\begin{pmatrix}M&-qK^T\\qK&\overline M\end{pmatrix},\quad
 P=\operatorname{diag}(0_3,I_6,0_3),\quad Q=I-P,
\]
\[
 S_1=\begin{pmatrix}Q&P\\P&Q\end{pmatrix},\quad
 S_2=\begin{pmatrix}Q&-P\\-P&Q\end{pmatrix},\quad
 B(W)=\begin{pmatrix}0&-W^T\\W&0\end{pmatrix},\quad
 J=S_1X_jS_2+B(W_{12}).
\]

Factoring the denominator blocks on the two sides of the chart-free neutral
matrix gives exactly
\(\det X_{24}=\det(D_{12})^2\det J\). For the charged matching matrix,
block elimination gives

\[
 \det M_{24}=\det(D_{12}^{LR})\det K_c,
 \quad K_c=\begin{pmatrix}qZ_h^{\rm signed}&\Lambda\\
 \Lambda^\dagger&qZ_l^{\rm signed}\end{pmatrix}+W_{12}^{LR}.
\]

The charged signed L/R convention and all-left v2 convention satisfy
\(N^{LR}=\chi_fN\), \(D^{LR}=\chi_fD\chi_j\), hence
\(W^{LR}=\chi_jW\). On the long edge,
\(\chi_j=\operatorname{diag}(-I_3,I_3)\),
\(\chi_f=\operatorname{diag}(I_3,-I_3)\); on the high edge,
\(\chi_j=\operatorname{diag}(I_3,-I_3)\). Constant determinant signs drop
out of magnitudes. High-edge determinants are angle-independent and cancel.
Thus, writing \(R_D=\Delta_\theta\log|\det D_l|\),

\[
 R_N=2R_D+\Delta_\theta\log|\det J|,
 \qquad R_e=R_D+\Delta_\theta\log|\det K_c|.          \tag{5}
\]

## 4. Response positivity and complete-block accretivity

The common L/R transfer of an edge has the form
\(\left(\begin{smallmatrix}A&B\\B&D\end{smallmatrix}\right)\), with commuting
real diagonal matrices, positive \(A,B,D\) for \(q>0\), and \(AD-B^2=I\).
For any positive definite Hermitian cap \(H\),

\[
 V=(D+HB)^{-1}(HA+B)
  =BD^{-1}+D^{-1}(H^{-1}+BD^{-1})^{-1}D^{-1}>0.      \tag{6}
\]

This identity does not assume that the cap commutes with the transfer.
Also \(D+HB=(H+DB^{-1})B\) is invertible. Formula (6) proves the high-edge
all-left responses are positive; the right-chirality high edge swaps
\(A,D\). It remains valid under every positive family rescaling, regardless
of the size of the short masses or of \(sq\).

For the long edge the Wilson rotation is
\(U=\left(\begin{smallmatrix}\cos(\theta/2)I&\sin(\theta/2)I\\
-\sin(\theta/2)I&\cos(\theta/2)I\end{smallmatrix}\right)\). The far equations
give the positive common-left cap
\(H=U^\dagger\operatorname{diag}(qZ_d,(qZ_s)^{-1})U\).
Writing \(V\) from (6) in doublet/singlet blocks, the actual all-left
coordinates are \(x=(R_d,L_s)\), \(y=(-L_d,-R_s)\), and direct elimination
gives

\[
 W_l=\begin{pmatrix}
 V_{dd}^{-1}&V_{dd}^{-1}V_{ds}\\
 -V_{sd}V_{dd}^{-1}&V_{ss}-V_{sd}V_{dd}^{-1}V_{ds}
 \end{pmatrix}.                                    \tag{7}
\]

Its Hermitian part is the positive block diagonal matrix with entries
\(V_{dd}^{-1}\) and the Schur complement of \(V_{dd}\). Hence
\(\operatorname{Re}_H W_l>0\), for all real angles and all \(q>0\).
The same elimination proves \(D_l\) invertible: explicitly,

\[
 D_l=-S_fU(D+HB)\begin{pmatrix}V_{dd}&0\\V_{sd}&I\end{pmatrix},
 \qquad S_f=\operatorname{diag}(I,qZ_s).             \tag{8}
\]

There is an important frame distinction in applying accretivity. For **the
J defined in section 3**, let \(T=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)\).
Then the exact identity is

\[
 F_N=T S_1J S_2
 =\begin{pmatrix}qK&\overline M\\-M&qK^T\end{pmatrix}
   +S_2\operatorname{diag}(W_{12},W_{12}^T)S_2.     \tag{9}
\]

If instead a bulk engine defines \(J_{\rm bulk}=S_1JS_2\), its identical
formula reads \(F_N=TJ_{\rm bulk}\). The factors are not interchangeable
without stating the definition of J. Since M is complex symmetric, the mass
part of (9) is skew-Hermitian; since K is Hermitian, its transpose is also
positive. Therefore
\(\operatorname{Re}_H F_N\ge q\operatorname{diag}(K,K^T)\).

In the charged sector multiply \(K_c\) on the left by the full
\(\chi=\operatorname{diag}(I_3,-I_3,-I_3,I_3)\). The signed diagonal kinetic
blocks become positive and the response becomes \(W_{12}\). The bridge
matrix anticommutes with \(\chi\), because each nonzero bridge connects
opposite signs; its product with \(\chi\) is skew-Hermitian. Hence
\(\operatorname{Re}_H(\chi K_c)\ge qZ_j\).

Now apply the real positive congruence \(D_s^{-1}\) to the charged matrix and
\(\operatorname{diag}(D_s^{-1},D_s^{-1})\) to (9). The local kinetic lower
bound becomes \(q/8\), uniformly in s. The response Hermitian parts remain
positive. Possible \(1/s\) high Majorana entries remain skew-Hermitian and
do not enter this bound. The singular-value inequality
\(\|Ax\|\|x\|\ge\Re\langle x,Ax\rangle\) therefore proves

\[
 \|\widehat F_N^{-1}\|\le8/q,\qquad
 \|\widehat F_e^{-1}\|\le8/q.                      \tag{10}
\]

All transformations and high denominators have angle-independent
determinants. The angle-dependent long response is unchanged by the
congruence. This proves global q>0 zero-freeness, and it is the reason the
following estimates are uniform along the family. A triangle inequality on
the unscaled high mass/kinetic entries would lose this property.

## 5. Continuous ultraviolet estimates for the long edge

For each mass set \(\kappa=\sqrt{q^2+m^2}\),
\(a=\sqrt{(\kappa+m)/(2\kappa)}\),
\(b=\sqrt{(\kappa-m)/(2\kappa)}\). The transfer has the exact factorization

\[
 \begin{pmatrix}A&B\\B&D\end{pmatrix}
 =\binom a b e^{\kappa\ell}(a,b)
  +\binom{-b}a e^{-\kappa\ell}(-b,a).
\]

Apply this diagonally, with two equal copies for the long edge. In raw order
\((L_d,L_s,R_d,R_s)\), denote the growing/decaying isometries by \(V_+,V_-\).
The far map is \([qZ_f,I]P_f\) and the junction map is \(P_j\). Set
\(B_\pm=[qZ_f,I]P_fV_\pm\),
\(C_{\pm,x/y}=V_\pm^TP_j^TE_{x/y}\). Direct multiplication gives

\[
 B_+=\operatorname{diag}(qZ_da+b,qZ_sb+a),\quad
 B_-=\operatorname{diag}(-qZ_db+a,qZ_sa-b),
\]
\[
 C_{+,y}=-\operatorname{diag}(a,b),\quad
 C_{-,y}=\operatorname{diag}(b,-a),\quad
 C_{+,x}=\operatorname{diag}(b,a),\quad
 C_{-,x}=\operatorname{diag}(a,-b).
\]

The exact transfer and Wilson commutation now yield

\[
 D_\theta=B_+E_+UC_{+,y}+B_-E_-UC_{-,y},\qquad
 N_\theta=B_+E_+UC_{+,x}+B_-E_-UC_{-,x}.
\]

For \(q\ge24\), using the conservative mass bound \(|m|\le3/2\),
\(a,b\ge1/2\) and \(\max(a/b,b/a)\le9/8\). The Card bounds give

\[
 \|B_+^{-1}B_-\|\le2(\|Z\|/\lambda_{\min}Z)+1\le7=:b_0.
\]

For example, factor the left block of \(B_+\) as
\((qZ_d+ba^{-1})a\); positivity gives inverse norm at most
\(1/(qz_{\min})\), and \(qz_{\min}\ge2\). The right block is identical
with a,b exchanged. This bound does not assume Z commutes with masses.

With \(L_\theta=B_+E_+UC_{+,y}\), write
\(D_\theta=L_\theta(I+E_\theta)\),
\(N_\theta=L_\theta(T_0+F_\theta)\), where
\(T_0=C_{+,y}^{-1}C_{+,x}\) is angle-independent. As \(\kappa\ge q\),

\[
 \|E_\theta\|,\|F_\theta\|\le\epsilon=2b_0e^{-2q\ell},\quad
 \|T_0\|\le9/8.
\]

At the base shortest edge \(\ell=1/4\) and q=24, \(\epsilon\le1/18\):
the positive Taylor partial sum through degree 3 gives \(e^{12}>373>252\).
Thus \(\|W-W_\infty\|\le(17/8)\epsilon/(1-\epsilon)\le(9/4)\epsilon\),
and \(\|W\|\le5/4\). The short-edge estimate just stated is only a base-Card
fact; uniform-family bounds (10) do not use it.

For the fixed long edge, \(\det L_\theta\) is angle-independent since
\(\det U=1\). The elementary determinant estimate
\(|\log|\det(I+E)||\le n\|E\|/(1-\|E\|)\) for \(\|E\|<1\)
therefore gives, conservatively,

\[
 |R_D|\le32b_0e^{-2q}=224e^{-2q},\qquad
 \|W_l(q,\theta)-W_l(q,0)\|\le16b_0e^{-2q}.        \tag{11}
\]

These are all-angle inequalities on the full continuous half-line, not a
fit to a log-log plot. If \(r=\|A_0^{-1}(A_\theta-A_0)\|\le1/2\), then
\(|\Delta\log|\det A||\le2nr\). Equations (10)-(11) give
\(r\le128b_0e^{-2q}/q<1/2\). The neutral dimension is 24 and the charged
dimension 12. Substituting q>=24 into (5) yields respectively
\(64b_0+256b_0=2240\) and \(32b_0+128b_0=1120\), proving (1).
Integrating \(q^3e^{-2q}\) exactly proves (3).

## 6. Continuous infrared estimates

For \(0<q\le1\), the inequality
\(x\coth x\le x+1\), together with \(\kappa\le q+|m|\), gives
\(A/B,D/B\le(q+3)/q\le4/q\) when \(|m|\le1\). Formula (6), with
the Loewner inequality \((H^{-1}+BD^{-1})^{-1}\le(BD^{-1})^{-1}\), then
gives the cap-independent bounds

\[
 (q/4)I\le BD^{-1}\le V\le AB^{-1}\le(4/q)I.
\]

Equation (7) implies \(\|W_l\|\le8/q+32/q^2\le40/q^2\), uniformly in
the Wilson angle. Therefore its angle difference has norm at most
\(80/q^2\). Together with (10), and the determinant bound in **both**
directions, this gives for an n by n reduced full matrix

\[
 |\Delta\log|\det A||\le n\log(1+640/q^3)
 \le n\bigl(7+3\log(1/q)\bigr).                  \tag{12}
\]

The last inequality uses \(e^7>1008>641\), checkable by a positive Taylor
partial sum. Smallness of the perturbation is not required here: use
\(\|A_0^{-1}A_\theta\|\le1+\|A_0^{-1}\|\|\Delta A\|\), then interchange
the two angles for the lower determinant bound.

For completeness the denominator contribution is also uniformly bounded.
The actual stronger Card bound \(|m_l|\le1/2\) and
\(x\coth x\ge1\) give \(D/B\ge1/(2q)\), while \(B\ge qI\). Thus

\[
 \|(D+HB)^{-1}\|
 =\|B^{-1}(H+DB^{-1})^{-1}\|\le2.
\]

The inverse of the last factor of (8) has norm at most
\(4/q+16/q^2+1\le21/q^2\). Since \(\|S_f^{-1}\|\le12/q\),
\(\|D_l^{-1}\|\le504/q^3\). Directly from its transfer definition,
\(\|D_l\|\le(q/4+1)e^{q+1/2}\le2e^2\). Hence

\[
 |R_D|\le6\log(1008e^2)+18\log(1/q)
 \le54+18\log(1/q).                              \tag{13}
\]

Use n=24 and n=12 in (12) and combine with (5) and (13) to obtain (2).
The identity
\(\int_0^\delta q^3\log(1/q)dq
=\delta^4[\log(1/\delta)/4+1/16]\) proves (4).

On every compact positive-q interval the same formulas bound W, D, their
inverses, and the ratios continuously and uniformly in s and theta. Theta
can be restricted to its compact period. Together with (1)-(2), this gives
an integrable majorant for the radial relative lepton magnitude. It supplies
the domination step for an independently proved pointwise large-W limit;
it does not by itself determine that limit or a convergence rate.

## 7. Independent fixed-Card Jensen check (weaker result)

The initial checker also retains a separate proof that uses no accretivity.
It applies only to the pinned s=1 Card and gives the weaker UV constants
\(C_N=7616,C_e=2016,C_\Xi=11648\). Here one uses
\(\sigma_{\min}J\ge q/8-1-5/4\ge q/32\),
\(\sigma_{\min}K_c\ge q/8-5/4-1/8\ge q/16\) for q>=24, followed by
(11). Its Q=24 normalized UV tail is at most
\(1.69746828381146858912978226976582406832275439\times10^{-15}\), with
outward rational rounding, pi>3, and a 256-term lower bound on exp(48).

Each full determinant f_theta(q) is entire in complex q: the transfer uses
the entire power series of cosh(ell sqrt(q^2+m^2)) and
sinh(ell sqrt(q^2+m^2))/sqrt(q^2+m^2). Only fixed coefficients are conjugated;
q is not conjugated by the engine. On |q-24|<=96, |q|<=120 and each edge
transfer has norm <=e^122. Each N,D has norm <=31e^122. The neutral chart-free
matrix consequently has norm <=30752e^244<=e^259 and the charged matching
matrix norm <=1054e^122<=e^133. Both determinant moduli are <=M=e^7000.

At q=24 the minimum singular value of each edge D exceeds
(17/36)e^6>1, while the neutral J and charged K bounds above give
|f_theta(24)|>=(3/4)^24=:m. Thus H=log(M/m)<=7008. Jensen's formula at
radius 96 bounds the number of zeros in the disk of radius 48, with
multiplicity, by H/log2<=14016=:N. This is the standard Jensen zero-count
argument; see Theorem 3.10 and Corollary 3.12 of
[McMullen's Harvard complex analysis notes](https://people.math.harvard.edu/~ctm/home/text/class/harvard/213a/25/html/home/course/course.pdf).

Factor those zeros using the radius-48 finite Blaschke product and write
f=B g. On that disk |g|<=M, g is zero-free, and |g(0)|>=m (the disk is
centered at q=24). The positive harmonic function log(M/|g|) satisfies
the Poisson-kernel Harnack estimate <=3H on radius 24. Each Blaschke factor
there has modulus at least |z-alpha|/72. Consequently, for 0<=q<=24,

\[
 |\log|f_\theta(q)||\le98104+
 \sum_{j=1}^{N}\log^-|q-\beta_j|,
 \qquad98104=7000+3(7008)+5(14016),
\]

where log72<5. If a zero lies on the radius-48 boundary it may be included
in the finite product by taking a limit from nearby radii; equivalently
choose radii approaching 48 from above. It does not affect the interior
estimate. The layer-cake bound
\(\int_0^\delta\log^-|q-a|dq\le\delta[1+\log(2/\delta)]\), valid for
0<delta<=1, applies also to complex a after taking its real part. Multiplying
by q^3<=delta^3, taking two angles, and accounting for two charged plus one
neutral determinant gives

\[
 {1\over8\pi^2}\int_0^\delta q^3|\Xi|dq
 \le {6\delta^4\over8\pi^2}
 [98104/4+14016(1+\log(2/\delta))].
\]

This independent but much weaker fixed-Card infrared argument permits
isolated determinant zeros; the accretivity proof above rules them out for
q>0 and gives the sharper family-uniform bound (4).

## 8. Scope still requiring separate work

These theorems close continuous magnitude-tail and positive-q invertibility
obligations for the pinned v2 lepton blocks and their exact scaling family.
They do not certify finite-band quadrature error, select a Pfaffian/phase
branch, prove a derivative expansion or regulator interchange for spacetime
dependent fields, derive the Card from geometry, cover gauge/coloured blocks,
or turn numerical potential values into a physical minimum. In particular
the long-W limit must retain any finite Schur term generated by a vanishing
high kinetic block and a square-root bridge; simply deleting the high slots
is not justified by the bounds here.
