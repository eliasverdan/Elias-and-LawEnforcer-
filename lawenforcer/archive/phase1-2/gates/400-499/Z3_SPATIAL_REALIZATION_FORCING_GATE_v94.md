# Spatial-realization forcing gate for the derived \(\mathbb Z_3\)

## Outcome

SC492 changes the topology problem substantially.  A nonzero intrinsic
rank-one support now determines the Pati--Salam projectors and hence an
order-three **internal representative** without using a Wilson line:

\[
W_4=\omega(1-P_\ell)+P_\ell,
\qquad
W_L=1,
\qquad
W_R=\omega P_R+\omega^2(1-P_R).
\]

This closes the old unpointed-Wilson obstruction conditional on activation.
It does **not** turn \(W\) into spatial holonomy.  The missing bridge is a
nontrivial class

\[
a\in H^1(\Sigma;\mu_3)
\cong\operatorname{Hom}(\pi_1(\Sigma),\mu_3).
\]

Even \(a\ne0\) forces only a quotient
\(\pi_1(\Sigma)\twoheadrightarrow\mathbb Z_3\), not
\(\pi_1(\Sigma)=\mathbb Z_3\) and not a unique manifold.

There are then two exact local-topology closures:

1. **Direct/same-root realization.**  If the exceptional-cycle lattice is
   required to be the root lattice of the derived \(SU(3)\), it is \(A_2\).
   ADE/McKay then forces \(\Gamma=C_3\) and the link is the lens space
   \(S^3/C_3\), i.e. \(L(3,1)\) up to orientation.
2. **Complement realization.**  If the derived \(A_2\) is instead embedded
   in an independently supplied \(E_8\) lattice and the cap is its saturated
   orthogonal complement, the cap is \(E_6\), \(\Gamma=T^*\), and the link is
   \(S^3/T^*\).  This is the old route and requires the K3/\(E_8\)
   completion plus the colour--cap geometrisation bridge.

Thus the internal \(\mathbb Z_3\) does not choose between the lens and
binary-tetrahedral sectors.  After removing output-conditioned assumptions,
the direct \(A_2\) lens is the **minimal** geometric realization.  The old
\(E_6/T^*\) sector is the more structured complement realization, not a
consequence of \(\mathbb Z_3\) alone.

The two-scale claim remains separate: neither local link forces the global
cosmological Cauchy topology.  Gates 454--456 leave the relative topology sum
dependent on one unmatched topology-selective cone coefficient.

## 1. What SC492 now supplies

Let \(L_N=\mathbb C(u\otimes v)\subset\bar4\otimes2\) be a nonzero point of
the intrinsic rank-one orbit and let

\[
P_\ell=|u\rangle\langle u|,
\qquad
P_R=|v\rangle\langle v|.
\]

The matrices displayed above satisfy \(W_i^3=1\).  Their fixed associative
algebra is

\[
M_3(\mathbb C)\oplus\mathbb C_\ell
\oplus\mathbb H_L\oplus\mathbb C_R,
\]

and the nonzero Majorana first-order equalizer reduces it to

\[
\mathcal A_{\rm SM}
\cong\mathbb C\oplus\mathbb H\oplus M_3(\mathbb C).
\]

Accordingly, the former missing colour/lepton and right-doublet projectors in
`WILSON_INTRINSIC_FORCING_GATE_v94.md` are now supplied conditional on the
SC492 activation bit.  The primitive cube root merely presents the same
projectors as an order-three unitary.

This is an internal statement.  It is valid in the product geometry

\[
C^\infty(\Sigma)\otimes\mathcal A_F
\]

for every admissible spin three-manifold \(\Sigma\), including simply
connected \(S^3\).  The same finite projectors and the same abstract
\(\mu_3\) therefore coexist with mutually different spatial topologies.
That supplies a constructive no-go to any implication

\[
\mu_3\subset\mathcal A_F
\quad\Longrightarrow\quad
\pi_1(\Sigma)\ne1.
\]

## 2. Exact holonomy bridge theorem

Let \(\Sigma\) be connected and let

\[
\rho:\pi_1(\Sigma)\longrightarrow\mu_3
\]

be the holonomy of a flat order-three line.  Because \(3\) is prime, every
nontrivial \(\rho\) is surjective.  Its associated connected three-fold
cover \(\Sigma_\rho\to\Sigma\) obeys

\[
\pi_1(\Sigma_\rho)=\ker\rho.
\]

Consequently,

\[
\boxed{
\pi_1(\Sigma)\cong\mathbb Z_3
\iff \ker\rho=1
\iff \Sigma_\rho\text{ is simply connected}.}
\]

This identifies the precise extra condition: the holonomy must be
**faithful**, or equivalently its three-fold character cover must be the
universal cover.  Merely saying “there is a \(\mathbb Z_3\) Wilson line” does
not supply this.

A related correction is important.  A finite character is a map *to* a
finite group; it does not imply that \(\pi_1(\Sigma)\) itself is finite.
Thus the “finite character \(=\) finite fundamental group” step in the old
spherical-spaceform reduction cannot be used.

## 3. Faithful abelian route: the lens space

Assume \(\Sigma\) is closed and oriented and that \(\rho\) is faithful and
nontrivial.  Then \(\pi_1(\Sigma)=C_3\).  Its universal cover is a simply
connected closed three-manifold and hence \(S^3\); equivalently,
elliptization gives a spherical structure.  The quotient is

\[
\Sigma\cong L(3,q),\qquad q=1,2.
\]

The two values are orientation reverses.  There is one unoriented
diffeomorphism type, conventionally denoted \(L(3,1)\).  The negative
\(A_2\) plumbing supplies the opposite linking-form sign, commonly labelled
\(L(3,2)=-L(3,1)\) in the standard complex boundary orientation.

Because

\[
H^1(L(3,q);\mathbb Z_2)
=\operatorname{Hom}(C_3,\mathbb Z_2)=0,
\]

the spin structure is unique once the oriented topology is fixed.

The topology only guarantees that a spherical metric exists.  It does not
make an arbitrary supplied physical metric round.  An exact Ricci-flat cone
\(dr^2+r^2h\) forces \(\operatorname{Ric}(h)=2h\), hence a round link in
three dimensions; a general ALE cap is only asymptotically round.  In either
case the radius remains continuous data.

## 4. The ADE fork hidden by the common discriminant

For a hyperkahler ALE link, \(\Sigma=S^3/\Gamma\) with
\(\Gamma\subset SU(2)\).  The complete finite-subgroup census first gives a
slightly larger and useful theorem.  A surjection

\[
\rho:\Gamma\twoheadrightarrow\mu_3
\]

exists precisely for

\[
\boxed{\Gamma=C_{3m}\ (m\geq1)\quad\hbox{or}\quad\Gamma=T^*.}
\]

The binary-dihedral, binary-octahedral and binary-icosahedral families have
abelianizations of exponent two or four and admit no such quotient.  The
kernels in the surviving cases are

\[
\ker\rho=C_m\quad(\Gamma=C_{3m}),
\qquad
\ker\rho=Q_8\quad(\Gamma=T^*).
\]

It follows immediately that the faithful branch contains exactly
\(\Gamma=C_3\).  No committed spectral or reconstruction axiom currently
forces this kernel to vanish.  Thus **faithful versus hidden kernel** is the
sharp remaining local-topology datum before any action comparison.

If one strengthens the boundary datum from merely possessing a primitive
character to having discriminant group exactly \(\mathbb Z_3\), the cyclic
tower collapses to \(C_3\), but the nonabelian case remains.  There are then
two irreducible ADE possibilities:

| realization | root lattice | discriminant | full group at infinity | link |
|---|---:|---:|---:|---|
| direct | \(A_2\) | \(\mathbb Z_3\) | \(C_3\) | \(L(3,1)\) up to orientation |
| complement | \(E_6\) | \(\mathbb Z_3\) | \(T^*\) | \(S^3/T^*\) |

The distinction is the nonabelian kernel:

\[
1\longrightarrow Q_8\longrightarrow T^*
\longrightarrow\mathbb Z_3\longrightarrow1.
\]

Thus \(S^3/T^*\) is an explicit counterexample to each of the implications

\[
H_1(\Sigma)=\mathbb Z_3
\Longrightarrow\pi_1(\Sigma)=\mathbb Z_3,
\]

and

\[
\text{connected three-fold character cover}
\Longrightarrow\text{universal cover}.
\]

Within the finite-subgroup-of-\(SU(2)\) classification, adding
“\(\Gamma\) is nonabelian” makes \(T^*\) the unique group whose
abelianization is \(\mathbb Z_3\).  But nonabelianity is then a new premise.

The two geometric bridges are therefore:

\[
\boxed{
\begin{aligned}
Q(SU(3))=A_2=\Lambda_{\rm exc}
&\Longrightarrow A_2\text{ cap and }L(3,1),\\
A_2\subset E_8,\quad A_2^\perp=E_6
&\Longrightarrow E_6\text{ cap and }S^3/T^*.
\end{aligned}}
\]

The first is the new **same-root geometrisation** target.  The second is the
old K3/\(E_8\) complement target.  SC118 proves that fibre gauge and K3
cohomology are separate geometries in the present architecture, so the second
bridge is not generated internally.  SC155 further proves that the colour
centre and the \(E_6\) deck centre are abstractly isomorphic but act as
different subgroups; identifying them physically remains extra data.

## 5. A bare cap-action attempt

There is a useful output-independent comparison once the ADE candidate class
has been admitted.  For a Ricci-flat ALE resolution,

\[
\mathcal E_\Gamma
=\int|\operatorname{Rm}|^2
=8\pi^2\left(\chi-\frac1{|\Gamma|}\right).
\]

For the two discriminant-three candidates,

\[
\mathcal E_{A_2}=\frac{64\pi^2}{3},
\qquad
\mathcal E_{E_6}=\frac{167\pi^2}{3},
\qquad
\mathcal E_{E_6}-\mathcal E_{A_2}=\frac{103\pi^2}{3}.
\]

More generally the cyclic \(A_{3m-1}\) candidates carrying a primitive
\(\mathbb Z_3\) quotient have

\[
\frac{\mathcal E_{A_{3m-1}}}{8\pi^2}
=3m-\frac1{3m},
\]

which grows strictly with \(m\).  Therefore a universal positive
curvature-square coefficient, together with no topology-dependent finite
shift, selects \(A_2\) uniquely.  Under that restricted bare-action reading,
the lens topology is the strict minimum and \(E_6/T^*\) is disfavoured by the
factor \(167/64\).

This does not yet force the topology.  Gate 456 constructs an allowed finite
topology-selective cone counterterm without changing the link, Ricci-flat
ASD saddle or Dirac data.  If

\[
S_\Gamma=c_R\mathcal E_\Gamma+c_\Gamma,
\qquad c_R>0,
\]

then \(A_2\) wins only when

\[
c_{A_2}-c_{E_6}
<c_R\frac{103\pi^2}{3}.
\]

The remaining action-level forcing object is therefore sharply localized:
a UV matching rule for the relative cone coefficient
\(c_{A_2}-c_{E_6}\).  Positivity of the bare spectral coefficient alone is
not a renormalized topology-selection theorem.

## 6. Wilson-sector consequence

If \(\pi_1(\Sigma)=C_3\), then

\[
\operatorname{Hom}(C_3,\mu_3)=\{\rho_0,\rho_1,\rho_2\},
\qquad \rho_k(\gamma)=\omega^k.
\]

Conjugation does nothing because \(\mu_3\) is abelian.  Orientation reversal,
CPT or generator inversion exchanges \(\rho_1\leftrightarrow\rho_2\) and
leaves \(\rho_0\) fixed.  Hence Wilson selection is again a binary stratum:

\[
\boxed{\{\rho_0\}\quad\text{versus}\quad\{\rho_1,\rho_2\}.}
\]

No current condition relates the trivial stratum to the primitive pair.  On
the exact \(S^3/T^*\) one-loop table the trivial sector has relative energy
zero and every breaking sector has positive energy; the Standard Model class
is only the strict minimum **among nontrivial sectors**.  On the lens proxy,
the desired Standard Model Wilson class is not even the lowest nontrivial
class.  The present spectral dynamics therefore do not force primitive
holonomy.

This negative is now less damaging to algebra recovery than before: SC492
recovers the reduced algebra from internal projector data, so a spatial
Wilson line is redundant for that purpose.  It also means the Standard Model
algebra can no longer be used as a necessity argument for nontrivial spatial
topology.  Topology requires an independent gravitational/geometric
principle.

## 7. Local link versus global cosmological topology

The ALE link and the cosmological Cauchy slice are different objects.  A local
cap boundary \(S^3/\Gamma\) does not imply

\[
\Sigma_{\rm cosm}\cong S^3/\Gamma.
\]

Gate 438 supplies a topology-independent external-product realization of the
local family data under its stated physical-index clauses, so the family
construction itself cannot force the global identification.

A genuine global selection would require a normalized sum

\[
\mathcal P(q_{\rm top}\mid\ell)
\propto\mu(q_{\rm top})
\exp[-2\operatorname{Re}\Gamma_{\rm top}(q_{\rm top};\ell)].
\]

Gate 452 supplies Ray--Singer torsion weights, but Gates 454--456 show that
the orbifold fixed-point/cone contribution contains an unmatched finite
topology-selective coefficient.  The parameter-free topology sum therefore
closes negative at the current framework level.  Topology also cannot fix the
continuous radius \(\ell\).

## 8. Exact remaining gap ledger

### Minimal local lens route

1. Activate the intrinsic rank-one support (SC492's remaining binary datum).
2. Derive the same-root bridge
   \(Q(SU(3))=\Lambda_{\rm exc}=A_2\), or equivalently derive a faithful
   spatial \(\mu_3\) holonomy whose character cover is universal.
3. If the topology is selected by an action rather than made a realization
   principle, match the relative cone coefficient so the exact
   \(103\pi^2/3\) bare gap cannot be reversed.
4. Supply orientation/filling data if \(L(3,1)\) versus \(L(3,2)\) matters.

### Nonabelian \(E_6/T^*\) route

1. Supply or derive the nonabelian ADE/K3 arena.
2. Derive the colour-\(A_2\)-to-cap-\(E_8\) complement identification.
3. Physically identify the distinct colour-centre and deck-centre actions.
4. Force the nontrivial Wilson stratum despite the trivial-sector energy
   minimum.

### Global two-scale route

1. Derive a link-to-Cauchy topology transport principle, or a complete
   topology measure/action.
2. Match the topology-selective fixed-point/cone coefficient.
3. Determine the continuous global radius independently.

## 9. Verdict

\[
\boxed{
\begin{array}{l}
\textbf{INTERNAL }\mathbb Z_3:\ \text{derived conditionally by SC492},\\
\textbf{SPATIAL CHARACTER}:\ \text{not derived; requires }a\ne0,\\
\textbf{MINIMAL LOCAL REALIZATION}:\ A_2\Longrightarrow L(3,1)
\text{ up to orientation},\\
\textbf{OLD NONABELIAN REALIZATION}:\ E_6\Longrightarrow S^3/T^*
\text{ only with extra complement data},\\
\textbf{GLOBAL TWO-SCALE IDENTIFICATION}:\ \text{not forced}.
\end{array}}
\]

The cleanest next forcing target is therefore not another Hosotani scan.  It
is the **same-root geometrisation theorem**

\[
Q(SU(3))=A_2\stackrel{?}{=}\Lambda_{\rm exc}.
\]

If that bridge is derived, the local lens topology follows without using
observed outputs or first assuming a Wilson sector.  If it cannot be derived
inside the metric-bundle architecture, it should be recorded as the single
new realization principle for the minimal topology, while \(E_6/T^*\) is
retired from “forced” status.

## Reproducibility

`scripts/493_z3_spatial_realization_forcing.py` verifies the internal Wilson
representative, character/cover logic, lens and ADE candidate arithmetic,
finite-subgroup abelianizations, unique-spin statement, bare ALE curvature
energies and the topology-selective counterterm threshold, and freezes the
local/global no-go anchors from the existing gates.

## Postscript — SC494/495 execution of the named successor

SC494 replaces the abstract same-root target by a more concrete carrier test.
The existing negative DeWitt four-plane is a real \((\mathbf2,\mathbf2)\) of
\(SU(2)_L\times SU(2)_R\), and the projector representative restricts to the
unique crepant faithful action

\[
(x,y)\mapsto(\omega x,\omega^2y).
\]

Its invariant ring is \(\mathbb C[u,v,w]/(uv-w^3)\), so full effective
isotropy on that carrier forces a field-space \(A_2\) orbifold and lens link.
Making it the programme's physical ALE cap still requires the single
equivariant normal identification

\[
(N^{\rm ALE}_0,J)\simeq(R^4_-,J_R),
\qquad
\Gamma_{\rm ALE}=\langle W_R\rangle=C_3.
\]

This is smaller than the old \(E_8/E_6\) completion, but it is not implied by
a frame action or the finite first-order algebra.  The current K3/ALE cap and
the metric fibre remain separate geometric objects.

SC495 then closes the action workaround negative.  Extending Gate 455 gives

\[
C_{\rm gh}(C_3)=\frac{10}{27}\ne0,
\qquad
C_{\rm gh}(T^*)=-\frac{1543}{1728}\ne0.
\]

Both candidates need finite point/isotropy matching, while allowed resolved-cap
shifts change their relative action by the exact \(103\pi^2/3\) energy gap.
Eta and torsion give only phase or finite biases, and the genuinely robust
fixed-topology Wilson determinant prefers the trivial character.  Therefore
the clean remaining local forcing object is the SC494 full-effective-isotropy
bridge, not another determinant scan.  The global Cauchy topology remains a
separate open datum.
