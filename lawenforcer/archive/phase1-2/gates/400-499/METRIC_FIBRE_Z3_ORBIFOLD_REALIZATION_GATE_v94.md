# Metric-fibre \(\mathbb Z_3\) orbifold-realization gate

## Outcome

There is a shorter positive route from the SC492 projector data to an
\(A_2\) local link than the old \(A_2\subset E_8\),
\(A_2^\perp=E_6\) construction.

The metric bundle already contains the negative DeWitt four-plane

\[
R^4_-\cong(\mathbf2,\mathbf2)
\quad\text{under}\quad
\operatorname{Spin}(4)=SU(2)_L\times SU(2)_R.
\]

The SC492 partial supports provide \(P_\ell\) and \(P_R\).  After choosing a
primitive cube root only to display their conjugacy class, they give

\[
W_4=\omega(1-P_\ell)+P_\ell,
\qquad
W_L=1,
\qquad
W_R=\omega P_R+\omega^2(1-P_R).
\]

On a compatible complex structure \(R^4_-\simeq\mathbb C^2\), the right
factor acts as

\[
(x,y)\longmapsto(\omega x,\omega^2y).
\]

This is the unique faithful, determinant-one, fixed-point-free-on-
\(S^3\) complex two-dimensional representation of \(C_3\), up to conjugacy
and generator inversion.  Its invariant ring is

\[
\mathbb C[x,y]^{C_3}
\cong
\mathbb C[u,v,w]/(uv-w^3),
\qquad
u=x^3,\ v=y^3,\ w=xy.
\]

Thus, **if** this already-present action is required to be the full effective
orbifold isotropy of the metric-fibre four-plane, then

\[
\boxed{
R^4_-/C_3\simeq\mathbb C^2/C_3
\text{ is the }A_2\text{ Du Val singularity},
\quad
\partial=L(3,1)\text{ up to orientation}.}
\]

This route uses neither \(E_8\), \(E_6\), \(T^*\), a three-generation count,
nor an observed Standard Model output.  It also removes the kernel choice:
the action on \(R^4_-\) is faithful, so its full isotropy group is exactly
\(C_3\), not a group mapping onto \(C_3\).

The remaining gap is now one precise geometric statement:

\[
\boxed{\mathsf G_-:\quad
\langle(W_4,1,W_R)\rangle
\text{ acts as the full effective local deck group on }R^4_-.}
\]

This statement by itself constructs a **metric-fibre/field-space orbifold**.
The ALE bubble used by the current index-completion branch is a different
geometric object.  To make the result the programme's physical local ADE link,
one needs the slightly stronger but still sharply localized clause

\[
\boxed{\mathsf G_{\rm ALE}:\quad
(N^{\rm ALE}_0,J)\simeq(R^4_-,J_R)
\text{ equivariantly, and }
\Gamma_{\rm ALE}=\langle W_R\rangle.}
\]

Here \(N^{\rm ALE}_0\) is the complex normal two-plane of the stable bubble.
Under \(\mathsf G_{\rm ALE}\), the metric-fibre action is not merely analogous
to the ALE isotropy: it **is** the full effective normal isotropy, so the
physical cap and link are forced to \(A_2/L(3,1)\).

The current architecture permits \(\mathsf G_-\) and
\(\mathsf G_{\rm ALE}\) but forces neither.  A
structure/frame-group action on a tangent carrier does not by itself quotient
the carrier.  The smooth metric fibre and the orbifolded metric fibre have the
same pointwise \(K\)-representation, the same SC492 projectors and the same
finite first-order algebra.  They differ only by whether gauge/frame-related
points are declared to be geometric deck images.  Therefore
\(\mathsf G_-\) is a sharply reduced new field-space realization principle;
\(\mathsf G_{\rm ALE}\) is the additional diagonal fibre/bubble
identification needed for the physical local topology.  Neither is a theorem
of the current local algebra.

## 1. Why the carrier is already present

The programme does not introduce \(R^4_-\) as an unrelated auxiliary vector
space.  It is the negative-definite part of

\[
T(Y_p)\cong\operatorname{Sym}^2(T_p^*X)
=R^6_+\oplus R^4_-
\]

for the Kaluza--Klein-type metric fibre \(Y^{14}\to X^4\).  The maximal
compact group acts as

\[
SO(6)\times SO(4),
\]

and the spin cover of the second factor is
\(SU(2)_L\times SU(2)_R\).  The four-plane is its real vector
representation \((\mathbf2,\mathbf2)\), equivalently one complex doublet's
worth of real degrees of freedom.

With \(W_L=1\), restricting the vector representation to the displayed
order-three subgroup leaves precisely the realification of the fundamental
\(SU(2)_R\) matrix \(W_R\).  Its eigencharacters are \(\chi\) and
\(\chi^{-1}\).  Hence the action preserves the Euclideanized four-plane,
its orientation, a compatible complex structure and a holomorphic symplectic
form.

This is more economical than adding a new transverse \(\mathbb C^2\)
carrier.  What is new is only the **orbifold/deck interpretation** of the
action.

## 2. Uniqueness of the crepant \(C_3\) action

Every complex representation of \(C_3\) splits into characters.  A
two-dimensional representation has weights \((a,b)\in(\mathbb Z/3)^2\).
The conditions needed for an isolated crepant surface quotient are:

1. determinant one: \(a+b=0\pmod3\);
2. faithfulness: at least one weight is primitive;
3. no nonzero fixed direction for a nonidentity element: \(a,b\ne0\).

These conditions leave only

\[
\{a,b\}=\{1,2\}.
\]

The two orderings are exchanged by basis swap, while generator inversion
also exchanges \(1\leftrightarrow2\).  There is therefore no remaining
marked choice relevant to the unoriented quotient.

The action is free on the unit sphere \(S^3\subset\mathbb C^2\): neither
nonidentity element has eigenvalue one.  Its link is the lens space
\(L(3,2)\) in the standard quotient convention, which is the orientation
reverse of \(L(3,1)\).  The radius is not fixed.

## 3. Direct algebraic and McKay derivation of \(A_2\)

A monomial \(x^ay^b\) is invariant exactly when

\[
a+2b\equiv a-b\equiv0\pmod3.
\]

Subtracting \(\min(a,b)\) copies of \((1,1)\) leaves either
\((3r,0)\) or \((0,3r)\).  Thus all invariant monomials are generated by

\[
x^3,\qquad y^3,\qquad xy.
\]

The unique primitive relation is

\[
(x^3)(y^3)=(xy)^3,
\]

giving the hypersurface \(uv=w^3\).  Its gradient
\((v,u,-3w^2)\) vanishes only at the origin, and this is the standard
\(A_2\) rational double point.

The McKay calculation gives the same result.  For irreducible characters
\(\chi_0,\chi_1,\chi_2\) and
\(Q=\chi_1\oplus\chi_2\),

\[
Q\otimes\chi_k=\chi_{k+1}\oplus\chi_{k-1}.
\]

The affine adjacency graph is \(\widetilde A_2\).  Removing the trivial
node gives

\[
C_{\rm exc}=
\begin{pmatrix}2&-1\\-1&2\end{pmatrix},
\qquad \det C_{\rm exc}=3.
\]

This is exactly the Cartan matrix of the independently derived \(SU(3)\)
root system.  The equality here is an equality of type and integral form,
canonical up to the same inversion/Weyl ambiguity; it is not yet a claim
that colour gauge bosons are exceptional-cycle modes.

That last distinction is unavoidable.  The centre acts trivially on the
colour adjoint, so \(\mu_3\) contains no label distinguishing the two simple
colour roots.  Literal gauge-root/exceptional-cycle equality would require a
further primitive anti-isometry

\[
G_{\rm dir}:Q(SU(3)_C)\longrightarrow H_2(P_{A_2};\mathbb Z),
\qquad
G_{\rm dir}(\alpha)\cdot G_{\rm dir}(\beta)
=-\langle\alpha,\beta\rangle,
\]

or coefficient lines with
\(c_1(L_{\alpha_i})=\operatorname{PD}[E_i]\).  Constant finite projectors
have zero degree-two Chern character and cannot supply these classes.  This
carrier is unnecessary if the only target is the local ADE **type**, but it is
necessary for a literal gauge-from-cycles interpretation.

## 4. What the full-isotropy clause removes

SC493 classified all finite \(SU(2)\) groups admitting a primitive
\(C_3\) character:

\[
(\Gamma,\ker\rho)=(C_{3m},C_m)
\quad\text{or}\quad
(T^*,Q_8).
\]

Those extra kernels occur only when a larger spatial/ALE group is supplied
first and the internal character is allowed to forget part of it.  In the
present construction the order is reversed: the derived group acts directly
and faithfully on the already-present four-plane.  Requiring it to be the
**full** isotropy group gives

\[
\Gamma=\operatorname{im}(C_3\to SU(2)_R)=C_3,
\qquad \ker=1.
\]

Consequently:

- \(C_{3m}\), \(m>1\), would add an unsupported cyclic kernel \(C_m\);
- \(T^*\) would add the unsupported nonabelian transformations \(Q_8\);
- \(E_6/T^*\) becomes an optional completion sector rather than the minimal
  realization of the derived internal group.

This is a no-extra-isotropy/minimal-realization statement.  It is stronger
than merely asking for a primitive character but weaker than assuming an
\(E_8\) lattice, an \(E_6\) cap and their colour-complement identification.

## 5. Why \(\mathsf G_-\) is not already a theorem

Three distinctions prevent an unconditional promotion.

### 5.1 Frame action is not automatically a deck action

The group \(K\) is obtained as the compact structure group acting on the
definite splitting of the metric-fibre tangent.  Such an action supplies
representations, connections and gauge transformations.  It does not imply
that the fibre coordinate neighbourhood is the orbit space by any chosen
finite subgroup.  Otherwise every chosen finite subgroup of a frame group
would manufacture a spacetime or internal orbifold, which is false.

An exact countermodel pair is therefore available:

\[
Y_{\rm sm}:\ R^4_-\text{ retained smoothly},
\qquad
Y_{\rm orb}:\ R^4_-\text{ replaced locally by }R^4_-/C_3.
\]

Both carry the same \(C_3\)-module before quotienting and the same internal
projectors.  Only the second has the lens link.

### 5.2 Projector recovery is not holonomy activation

The matrices \(W_4,W_R\) are spectral presentations of \(P_\ell,P_R\).
The finite first-order algebra depends on the projectors, not on a primitive
root or a loop.  Thus neither the SC492 algebra nor its first-order equalizer
turns this presentation into geometric isotropy.

### 5.3 A metric-fibre link is not automatically the physical ALE link

The negative four-plane is tangent to the internal configuration space of
metrics.  The current ALE cap belongs to the separate Euclidean
spin\(^c\)/index-completion geometry.  The record explicitly withdraws the
old \(G_{\rm geom}\) colour-cycle carrier and states that the fibre/Wilson
action cannot change the geometric Chern class on the cap complement.

Therefore \(\mathsf G_-\) alone proves the topology of a new field-space
orbifold.  Calling that lens its **physical small-scale ADE boundary** consumes
\(\mathsf G_{\rm ALE}\).  This is still much smaller than an \(E_8/E_6\)
completion, but it must be counted.

### 5.4 Neither local link is the global Cauchy topology

Even after \(\mathsf G_-\), the conclusion is a local link in the internal
metric-fibre geometry.  It does not imply

\[
\Sigma_{\rm cosm}\cong L(3,1),
\]

fix a cosmological radius, or require the local group to persist unchanged at
large scale.  Gate 438's topology-independent external product remains a
countermodel to that transport.

## 6. Relation to the two older closures

There are now four sharply separated routes:

| route | added statement | local result | extra kernel |
|---|---|---|---|
| character faithfulness | the character cover is universal | \(L(3,1)\) | none |
| metric-fibre full isotropy \(\mathsf G_-\) | derived \(C_3\) acts as the full deck group on \(R^4_-\) | field-space \(A_2\), lens link | none |
| physical ALE normal realization \(\mathsf G_{\rm ALE}\) | identify the bubble normal plane equivariantly with \(R^4_-\) and take the image as full isotropy | physical \(A_2\), \(L(3,1)\) | none |
| \(E_8\)-complement | colour \(A_2\subset E_8\), cap \(A_2^\perp=E_6\) | \(E_6\), \(S^3/T^*\) | \(Q_8\) |

The second route is the most native to \(Y^{14}\): its carrier is already in
the metric fibre and its representation is already fixed by the two partial
supports.  It is nevertheless still one new field-space interpretation.  The
third route is the smallest principle that transfers that result to the
existing physical ALE programme.

The first and second routes are equivalent at the level of the resulting
local group.  The second explains *where* the faithful \(C_3\) action could
live; the first merely postulates injectivity of a spatial character.

## 7. Action and Wilson consequences

Once \(\mathsf G_-\) is imposed, the local group and primitive geometric
action are fixed before a Hosotani comparison.  The one-loop result that
trivial gauge holonomy is energetically preferred no longer selects or
destroys the local orbifold type; it only says that a separate flat gauge
bundle is not dynamically driven into its primitive sector.

Likewise the bare ALE curvature energy

\[
\mathcal E_{A_2}=\frac{64\pi^2}{3}
\]

is a consistency value, not the origin of the quotient.  Gate 456's finite
matching ambiguity therefore does not obstruct the conditional geometric
derivation—although it still prevents using the renormalized action alone to
choose this route over a separately admitted \(E_6\) route.

## 8. Remaining gap ledger after this gate

1. **Activation:** derive \(\mathsf a=1\), i.e. nonzero intrinsic rank-one
   support, from the topology-free dynamics.
2. **Field-space realization:** derive \(\mathsf G_-\) from a
   quotient/reconstruction principle, or count it explicitly.
3. **Physical ALE realization:** derive the equivariant normal identification
   \(\mathsf G_{\rm ALE}\), or instead state directly that the SC492
   \(\mu_3\) is the full effective isotropy of the stable ALE bubble.
4. **Wilson activation:** only if a physical flat gauge bundle is still
   required, derive holonomy saturation rather than merely its projectors.
5. **Global topology:** leave \(\Sigma_{\rm cosm}\) free unless a normalized,
   UV-matched topology state sum or a link-to-Cauchy transport theorem is
   supplied.
6. **Scale:** determine the ALE/FI resolution scale and the cosmological
   radius independently; topology fixes neither.

## 9. Verdict

\[
\boxed{
\begin{array}{l}
\textbf{FIELD-SPACE CONDITIONAL POSITIVE:}\quad
\mathsf a=1+\mathsf G_-
\Longrightarrow \mathbb C^2/C_3
\Longrightarrow A_2
\Longrightarrow L(3,1)\text{ up to orientation},\\
\textbf{PHYSICAL ALE CONDITIONAL POSITIVE:}\quad
\mathsf a=1+\mathsf G_{\rm ALE}
\Longrightarrow P_{A_2}\text{ and its lens link},\\
\textbf{NO }E_8/E_6/T^*\textbf{ INPUT REQUIRED},\\
\textbf{UNCONDITIONAL STATUS:}\quad
\mathsf G_-,\mathsf G_{\rm ALE}
\text{ are permitted but not forced by the current architecture},\\
\textbf{GLOBAL STATUS:}\quad
\Sigma_{\rm cosm}\text{ and its radius remain unforced}.
\end{array}}
\]

The topology problem has therefore been reduced from choosing an ADE/K3
completion to deciding one geometric question about an already-derived action
on an already-present four-plane.  If the programme adopts the principle that
its internal finite symmetry must be realized as the full effective isotropy
of the stable ALE normal plane, equivariantly identified with the metric-fibre
block on which it already acts, the minimal physical local topology is forced
to the lens/\(A_2\) sector.  If it does not adopt that principle, the smooth
and orbifold fibres—and the \(C_3\) and \(T^*\) cap countermodels—remain
compatible with the same internal data, so no physical local topology is
forced.

## Reproducibility

`scripts/494_metric_fibre_z3_orbifold_realization.py` verifies the unique
crepant two-dimensional \(C_3\) action, its real \(SO(4)\) form, freeness on
\(S^3\), the invariant-ring generators and relation, the affine/finite McKay
matrices, the \(SU(3)\) Cartan match, the lens/spin arithmetic, the exclusion
of hidden-kernel enlargements under full isotropy, and the frozen architecture
anchors used in the scope statement.
