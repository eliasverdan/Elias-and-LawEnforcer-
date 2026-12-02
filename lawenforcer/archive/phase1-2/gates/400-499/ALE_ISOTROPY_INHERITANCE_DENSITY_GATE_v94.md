# ALE-isotropy inheritance and sharp density gate

## Outcome

The proposed bridge

\[
\mathsf G_{\rm ALE}:\qquad
(N^{\rm ALE}_0,J)\simeq(R^4_-,J_R)
\quad\text{equivariantly},\qquad
\Gamma_{\rm ALE}=\langle W_R\rangle=C_3
\]

is **not** a theorem of the present metric reconstruction or stable-bubble
analysis. The two four-planes belong to different geometric sectors, and
Euclidean continuation does not retain the Lorentzian DeWitt-negative
four-plane as a negative four-plane.

There are, however, two strictly weaker ways to force the local topology once
a primitive geometric character

\[
\rho:\Gamma_{\rm ALE}\twoheadrightarrow C_3
\]

has been obtained.

1. **Sharp density bridge**

   \[
   \operatorname{AVR}(P_\Gamma)>\frac16.
   \]

2. **Degree-one character-cover bridge**

   \[
   f:S(R_-^4)\simeq S^3\longrightarrow
   L_\rho:=S^3/\ker\rho,
   \qquad
   \deg f=\pm1,
   \]

   with \(f\) equivariant for the internal and deck \(C_3\) actions.

Either condition forces

\[
\ker\rho=1,\qquad
\Gamma_{\rm ALE}=C_3,
\]

and hence the \(A_2\) ALE resolution with lens link \(L(3,1)\), up to
orientation. Neither condition is currently derived.

## 1. The pointwise soldering that does exist

Choose a future unit timelike vector \(u\) and write

\[
v=a u+x,\qquad x\perp u.
\]

There is an explicit pointwise map

\[
\mathcal S_u:T_xX\longrightarrow\operatorname{Sym}^2T_x^*X,
\]

\[
\mathcal S_u(a u+x)
=
\frac a2g+
\frac1{\sqrt2}
\left(u^\flat\otimes x^\flat+x^\flat\otimes u^\flat\right).
\]

For the general-relativity DeWitt parameter \(\lambda=-1/2\), define

\[
g_E=2u^\flat\otimes u^\flat-g.
\]

Direct contraction gives

\[
G_{-1/2}\bigl(\mathcal S_u(v),\mathcal S_u(w)\bigr)
=-g_E(v,w).
\]

Thus \(\mathcal S_u\) is an anti-isometry from the Euclideanized tangent
four-plane onto

\[
R_-^4=
\left\langle
\frac g2,h_{01},h_{02},h_{03}
\right\rangle.
\]

After choosing \(u\), the SC492 matrix \(W_R\) can therefore be transported
to a faithful fixed-point-free order-three linear action on a tangent
four-plane.

This construction is only \(SO(3)_u\)-equivariant. Complexifying the Lorentz
representations gives

\[
T_xX_{\mathbb C}\cong
\left(\frac12,\frac12\right),\qquad
\operatorname{Sym}^2T_x^*X_{\mathbb C}
\cong(1,1)\oplus(0,0),
\]

and hence

\[
\operatorname{Hom}_{\operatorname{Spin}(1,3)}
\left(T_xX,\operatorname{Sym}^2T_x^*X\right)=0.
\]

A boost moves \(u\) and carries a shift tensor \(h_{0i}\) into positive
DeWitt modes. The \(1\oplus3\) match is therefore noncanonical and exists
only after reducing the covariance group with a time normal.

There is also a bundle-level separation:

\[
\sigma_g^*TY\cong TX\oplus\operatorname{Sym}^2T^*X.
\]

The Levi--Civita splitting is metric compatible, so

\[
\nabla g=0.
\]

Consequently the vertical component of the canonical horizontal differential
of \(\sigma_g\) is zero. The base tangent and vertical DeWitt carrier are
separate summands; the induced connection does not identify them.

Relevant monolith anchors are prop:splitting, prop:compat, and
prop:holonomy-obstruction.

## 2. Wick rotation obstructs the literal negative-plane bridge

The ALE bubble is Euclidean. Under base Wick rotation the DeWitt fibre
signature changes as

\[
(6,4)\longrightarrow(9,1).
\]

The three Lorentzian shift modes \(h_{0i}\) become positive, while only the
conformal trace remains negative. On the continued trace-plus-shift carrier,

\[
G^{E}_{-1/2}\big|_{\rm carrier}
=\operatorname{diag}(-1,+1,+1,+1),
\]

not \(-I_4\). The Euclidean fibre structure group is \(SO(9,1)\), whose
maximal compact \(SO(9)\) does not retain the Lorentzian
\(SO(6)\times SO(4)\) Pati--Salam splitting.

This is explicit in prop:euclidean-sector, the signature-reduction clause of
the \(J\)-trace construction, and prop:gauge-signature.

Thus \(R_-^4\) can cross the Wick rotation only if it is separately declared
to be an analytically transported quaternionic module. That prescription is
permitted, but it is not the Euclidean negative eigenspace of the derived
DeWitt form.

## 3. A transported linear action is not geometric isotropy

Conjugating \(W_R\) by \(\mathcal S_u\) produces

\[
C_3\longrightarrow SO(T_xX,g_E).
\]

This gives a possible tangent representation. It does not prove:

1. that the action integrates to local isometries of the base metric;
2. that the concentrating metric sequence is \(C_3\)-equivariant;
3. that the limiting action is the ALE deck action;
4. that no additional isotropy appears in the limit.

An equivariant-convergence theorem would require base isometries
\(\phi_j\) fixing the concentration points, with

\[
d\phi_j\simeq\mathcal S_u^{-1}W_R\mathcal S_u,
\]

and convergence on the lifted character covers. The present \(W_R\) is a
fibre/gauge action, not a base isometry, so these \(\phi_j\) are absent.

Even a limiting \(C_3\) action proves only an inclusion in the limiting
isometry group. Symmetry can enhance under convergence. A degree, fundamental
group, or normalized-density statement is still required to identify the
full deck group.

## 4. Exact stable countermodels

| bubble | full ALE group | primitive map | AVR | \(\int|\mathrm{Rm}|^2\) |
|---|---:|---|---:|---:|
| \(A_2\) Kronheimer | \(C_3\) | \(C_3\xrightarrow{\rm id}C_3\) | \(1/3\) | \(64\pi^2/3\) |
| \(E_6\) Kronheimer | \(T^*\) | \(T^*\twoheadrightarrow T^*/Q_8=C_3\) | \(1/24\) | \(167\pi^2/3\) |

Both are complete Ricci-flat hyper-Kähler ALE four-manifolds with finite
\(L^2\) curvature and maximal volume growth. Both saturate the anti-self-dual
BPS bound in their own fixed end and relative topology class. Rescaling puts
either below the cutoff without changing its four-dimensional quadratic
curvature action. Both carry the same primitive \(C_3\) Wilson image.

They differ in exactly the datum the proposed bridge was meant to determine:

\[
\ker(C_3\to C_3)=1,\qquad
\ker(T^*\to C_3)=Q_8.
\]

The committed canonical wall construction already contains the second model:

\[
X_0=W\cup_{S^3/T^*}[B^4/T^*],
\]

with coefficient characters factoring through \(T^*/Q_8=C_3\). Replacing
that cap by \([B^4/C_3]\) leaves the internal order-three image unchanged
while changing the full isotropy. Therefore the internal reconstruction
cannot distinguish the two models.

## 5. Why stability does not select between them

The stable-bubble theorem stack proves an ADE conclusion, not an ADE label:

- (H1) gives sub-cutoff scale separation;
- (H2) gives an unspecified positive noncollapse constant;
- (H3) minimizes with the ALE end and relative topology fixed;
- Bando--Kasue--Nakajima supplies some finite \(\Gamma\subset O(4)\);
- every ADE class has a BPS-saturating Kronheimer representative;
- APS/Feynman convergence fixes the boundary symbol;
- the quotient Hessian treats tangent variations in that fixed component.

A discrete change of \(\Gamma\) has no Hessian tangent. Hence Hessian
positivity and local isolation cannot compare \(A_2\) with \(E_6\), or
\(C_3\) with \(C_6\). Stability preserves each component after its end has
been supplied.

The relevant anchors are def:bubble-analytic-inputs,
prop:isolation-noncollapsing-H2, thm:bubble-ale, and
thm:bubble-bps-hyperkahler.

## 6. Sharp asymptotic-density theorem

Let \(P_\Gamma\) be ALE with \(\Gamma\subset SU(2)\) finite and suppose

\[
\rho:\Gamma\twoheadrightarrow C_3.
\]

For an ALE end,

\[
\operatorname{AVR}(P_\Gamma)
:=
\lim_{r\to\infty}
\frac{\operatorname{Vol}B_r}{\omega_4r^4}
=\frac1{|\Gamma|}.
\]

If

\[
\operatorname{AVR}(P_\Gamma)>\frac16,
\]

then \(|\Gamma|<6\). Surjectivity gives \(3\mid|\Gamma|\), so
\(|\Gamma|=3\). Therefore

\[
\Gamma=C_3,\qquad\ker\rho=1.
\]

The unique faithful determinant-one complex normal representation is

\[
\operatorname{diag}(\omega,\omega^{-1})
\]

up to conjugacy and inversion. Its invariant ring is

\[
\mathbb C[x,y]^{C_3}
=\mathbb C[x^3,y^3,xy]
\cong\mathbb C[u,v,w]/(uv-w^3),
\]

so the singularity is \(A_2\).

The bound is sharp. At equality, \(C_6\twoheadrightarrow C_3\) is allowed,
with kernel \(C_2\), AVR \(1/6\), and resolution \(A_5\). Thus
\(\operatorname{AVR}\ge1/6\) is insufficient.

The stronger multiplicity-one statement

\[
\operatorname{AVR}(P_\Gamma)
=\operatorname{AVR}(\mathbb R_-^4/C_3)
=\frac13
\]

may be more natural, but exact matching is unnecessary: retaining more than
half the model quotient density already forces \(C_3\).

A sufficient growing-annulus estimate would be, for some \(\varepsilon>0\),

\[
\frac{\operatorname{Vol}_{r_j^{-2}g_j}B_R(p_j)}
{\omega_4R^4}
\ge\frac16+\varepsilon
\qquad
(1\ll R\le R_j,\ R_j\to\infty).
\]

Current pointed convergence controls each fixed ball, not the second
\(R\to\infty\) limit, and current (H2) supplies only an unspecified \(c>0\).

## 7. Degree-one character-cover theorem

Let

\[
K=\ker\rho,\qquad L_\rho=S^3/K.
\]

Suppose there is a \(C_3\)-equivariant map

\[
f:S(R_-^4)\simeq S^3\longrightarrow L_\rho
\]

whose pullback preserves the boundary orientation/Thom generator up to sign:

\[
\deg f=\pm1.
\]

Since \(S^3\) is simply connected, \(f\) lifts through the universal cover

\[
p_K:S^3\longrightarrow S^3/K.
\]

Thus \(f=p_K\circ\widetilde f\), and

\[
\deg f=|K|\deg\widetilde f.
\]

Degree \(\pm1\) forces \(|K|=1\). Hence \(\rho\) is faithful,
\(\Gamma=C_3\), and the ALE type is \(A_2\). Conversely, when
\(\Gamma=C_3\), the character cover is \(S^3\) and the identity map supplies
the bridge.

For \(E_6/T^*\), \(K=Q_8\). Every map

\[
S^3\longrightarrow S^3/Q_8
\]

has degree divisible by eight, so this branch fails the Thom-normalized
condition exactly.

The family version is a natural \(C_3\)-equivariant map from the unit sphere
bundle of the transported DeWitt carrier to the Wilson-character-cover sphere
bundle, preserving the fibre Thom class. Quotient/blow-up functoriality would
produce such a map. Existing character and cover-pushforward theorems construct
the local systems and covers but not this degree-one natural transformation.

## 8. Alternative curvature-energy threshold

For the cyclic \(A_{n-1}\) Kronheimer space,

\[
\frac1{\pi^2}\int|\mathrm{Rm}|^2
=8\left(n-\frac1n\right).
\]

The first two cyclic values are

\[
E_{A_2}=\frac{64\pi^2}{3},\qquad
E_{A_5}=\frac{140\pi^2}{3},
\]

while

\[
E_{E_6}=\frac{167\pi^2}{3}.
\]

Using the SC493 finite-\(SU(2)\) primitive-character classification, every
competitor after \(A_2/C_3\) has energy at least \(E_{A_5}\). Therefore

\[
\int_{P_\Gamma}|\mathrm{Rm}|^2
<\frac{140\pi^2}{3}
\]

also forces \(A_2\) within that candidate class.

This is a geometric curvature bound, not a comparison of renormalized
topology weights, so it avoids the SC495 finite-counterterm ambiguity.
No current bounded-sublevel theorem supplies this numerical threshold.

## 9. Reduced hierarchy of remaining gaps

1. **Activation:** derive the nonzero SC492 rank-one branch.

2. **Internal action:** conditional on activation, retain the closed result

   \[
   C_3\curvearrowright R_-^4,\qquad
   (x,y)\mapsto(\omega x,\omega^{-1}y).
   \]

3. **Spatialization:** construct a primitive geometric character

   \[
   \rho:\Gamma_{\rm ALE}\twoheadrightarrow C_3
   \]

   and identify its deck action with \(W_R\). This is assumed in the old APS
   branch, not derived from the internal projector.

4. **No hidden sheets:** prove at least one of

   \[
   \deg f=\pm1,\qquad
   \pi_1(L_\rho)=1,\qquad
   \operatorname{AVR}>\frac16,\qquad
   \int|\mathrm{Rm}|^2<\frac{140\pi^2}{3}.
   \]

5. **ALE classification:** apply the stable-bubble/Kronheimer theorem stack.

6. **Physical Wilson activation:** topology may be \(A_2\) while the gauge
   connection remains trivial; nontrivial Wilson holonomy is separate.

7. **Local-to-global transport and radius:** neither follows from the local
   ALE result.

Steps 3 and 4 are strictly weaker than the original full normal-plane
isomorphism \(\mathsf G_{\rm ALE}\). They do not identify gauge roots with
exceptional cycles.

## 10. Decisive next target

The next proof attempt should construct the commuting quotient square

\[
\begin{array}{ccc}
S(R_-^4) & \xrightarrow{\ f\ } & L_\rho\\
\downarrow{/C_3} && \downarrow{/C_3}\\
S(R_-^4)/C_3 & \xrightarrow{\ \bar f\ } & S^3/\Gamma
\end{array}
\]

and verify at least one of

\[
\deg f=\pm1,\qquad
\pi_1(L_\rho)=0,\qquad
\operatorname{AVR}(P_\Gamma)>\frac16.
\]

Analytically, the most economical route is a \(C_3\)-equivariant
concentration theorem on expanding annuli with normalized density above
\(1/6\). Topologically, it is a Thom-preserving natural map between the
transported internal sphere and the character cover.

Without spatialization, the \(C_3\) remains internal. Without degree or
density control, the limit may acquire \(C_6\), \(C_9\), \(T^*\), or another
hidden-kernel deck group.

## 11. Executable certificate

Run

    python scripts/496_ale_isotropy_inheritance_density.py

The certificate checks:

- Lorentzian \((6,4)\) and Euclidean \((9,1)\) DeWitt signatures;
- the \(SO(3)_u\)-equivariant soldering and its failure under boosts;
- the Lorentz-intertwiner obstruction;
- the continued carrier Gram matrix
  \(\operatorname{diag}(-1,1,1,1)\);
- the faithful crepant \(C_3\) action;
- exact Hurwitz-unit arithmetic
  \([T^*,T^*]=Q_8\), \(T^*/Q_8=C_3\);
- the \(A_2/E_6\) same-image countermodel;
- exact asymptotic densities and curvature energies;
- the sharp \(1/6\) and \(140\pi^2/3\) thresholds;
- the character-cover degree-factorization obstruction.

Result:

\[
\boxed{72/72\ \mathrm{PASS}.}
\]

No topology or prediction is promoted by this gate. It proves conditional
forcing theorems and isolates the exact geometric statements still missing
from the current reconstruction/stability architecture.
