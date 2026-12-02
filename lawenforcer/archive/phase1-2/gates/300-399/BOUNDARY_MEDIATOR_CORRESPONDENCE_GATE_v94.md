# Minimal boundary mediator correspondence gate (v94)

## Executive verdict

A smallest symmetry-preserving boundary mediator can be constructed, but it
is necessarily a **two-channel massive correspondence** and it is new
relative-EFT field content.

The construction begins with an exact lower bound.  The affine-\(E_6\)
constraint target is

\[
 \mathcal N=
 \bigoplus_{i:v_i>0}\mathfrak u(V_i)^*\otimes\mathbb R^3_{\rm HK},
 \qquad \dim_{\mathbb R}\mathcal N=318.
\]

Because the hyperkähler triplet has no fixed vector,

\[
 (\mathcal N)^{G_v\times SO(3)_{\rm HK}}=0.
\]

Therefore a gauge-singlet boundary mediator cannot source one quiver normal
mode linearly.  The first symmetry-preserving ALE source is quadratic in the
normal field.  This agrees with the finite \(q_R=1\) scaling class isolated
in Gate 329.

There is, however, a canonical two-piece decomposition that does not select
a quiver node or an FI chamber.  At every active node,

\[
 \mathfrak u(V_i)=\mathbb R1_i\oplus\mathfrak{su}(V_i).
\]

Let

\[
 \mathcal N_z=
 \bigoplus_i\mathbb R1_i\otimes\mathbb R^3_{\rm HK},
 \qquad
 \mathcal N_{ss}=
 \bigoplus_i\mathfrak{su}(V_i)^*\otimes\mathbb R^3_{\rm HK}.
\]

For the committed dimension vector,

\[
 \boxed{
 \dim\mathcal N_z=18,
 \qquad
 \dim\mathcal N_{ss}=300.}
\]

Write their orthogonal projectors as \(P_z,P_{ss}\).  They are positive,
orthogonal, sum to the identity, are invariant under the quiver gauge group
and hyperkähler rotations, and are preserved by every reflection lift acting
as a Lie-algebra isomorphism on the fixed-dimension constraint complex.  The
split is characteristic: centre and commutator ideal are preserved by every
Lie-algebra automorphism.

Define the two invariant ALE currents

\[
 Q_z(F)=\frac12\langle F,P_zF\rangle,
 \qquad
 Q_{ss}(F)=\frac12\langle F,P_{ss}F\rangle,
 \qquad F=\mu-\zeta.
\]

The mediator coefficient space is the real plane

\[
 \mathcal M=\mathbb Rm_z\oplus\mathbb Rm_{ss},
\]

represented by two massive real boundary scalars
\(\sigma=(\sigma_z,\sigma_{ss})\).  They are Pati--Salam and quiver gauge
singlets and are not added to a local family algebra.  Two channel maps make
this plane a correspondence:

\[
 \begin{aligned}
 \Theta:\mathcal M&\longrightarrow\operatorname{Herm}(K_{\rm reg}),
 &\Theta(m_z)&=C_{0L},&\Theta(m_{ss})&=S_{12},\\
 \mathcal Q:\mathcal M&\longrightarrow
 (\operatorname{Sym}^2\mathcal N^*)^{G_v\times SO(3)},
 &\mathcal Q(m_z)&=P_z,&\mathcal Q(m_{ss})&=P_{ss}.
 \end{aligned}
\]

Both generation tensors are already present and Galois even.  The two ALE
projectors are canonical aggregate projectors; no node, root direction or
resolution ray is chosen.

The mediator action can be written

\[
 \boxed{
 \mathcal L_{\rm med}
 =\frac12(\partial\sigma)^T(\partial\sigma)
 +\frac12\sigma^TM^2\sigma
 +\sigma^T\bigl(J_\rho+J_\psi+H_QQ(F)\bigr),}
\]

where \(M^2>0\), \(Q(F)=(Q_z,Q_{ss})^T\), and every fermionic component of
\(J_\psi\) is completed by the required Pati--Salam scalar carrier.  For
example,

\[
 \mathcal J^D_{f,A}
 =\overline\psi_{L,f}\,H_f\,\Theta_A\psi_{R,f}+\mathrm{h.c.},
 \qquad H_f\in(1,2,2)\ \text{or}\ (15,2,2),
\]

and a right-Majorana source uses the allowed
\((3_R,10)\oplus(1_R,6)\) carrier, fundamental on the generic-parent branch
or composite as \(\Delta\Delta\) on the transferred branch.

Eliminating the massive mediators produces a nonzero matched boundary/ALE
vertex whenever the displayed source couplings are nonzero.  For diagonal
\(M^2=\operatorname{diag}(M_z^2,M_{ss}^2)\), the scalar source gives

\[
 T_R=c_{Rz}P_z+c_{R,ss}P_{ss},
 \qquad
 c_{RA}=-\frac{g_{RA}h_A}{M_A^2}.
\]

The sparse rank-two assignment

\[
 g_{S,ss}=g_{6,z}=0,
 \qquad
 c_S=-\frac{g_{S,z}h_z}{M_z^2}>0,
 \qquad
 c_6=-\frac{g_{6,ss}h_{ss}}{M_{ss}^2}>0
\]

gives

\[
 \boxed{T_S=c_SP_z,\qquad T_6=c_6P_{ss}.}
\]

These tensors are positive and nonproportional.  In the unpaired normal-mode
branch their finite coefficients are

\[
 \boxed{
 A_S=B_S=A_6=B_6=0,
 \qquad C_S=9c_S,
 \qquad C_6=150c_6.}
\]

Hence the parent-vacuum inequalities become

\[
 \boxed{
 c_S>\frac{2\mu}{9},
 \qquad
 c_6>\frac{\mu\kappa^2}{75}.}
\]

This is the first explicit rank-two, reflection-compatible mediator
completion found in the programme.  It reduces the arbitrary 54-coefficient
Gate-332 cone to two channel strengths in its sparse minimal form.

The construction is a consistent EFT completion, not yet a parameter-free
derivation.  The masses and source couplings are new matching data, and the
healthy scalar Schur complement also generates negative self-interactions
that must remain inside the positive cone of the complete scalar/ALE
potential.  The current bare \(Y^{14}\) field inventory does not contain
these two singlet mediator modes or force their couplings to be nonzero.

The exact audit is
`scripts/334_boundary_mediator_correspondence.py`.

## 1. Why one mediator cannot work

Let \(m\) massive mediator channels have positive mass matrix \(M^2\).  Let
\(G\) couple the physical species sources to the mediators and \(H\) couple
the mediators to invariant ALE currents.  Tree elimination gives the cross
coefficient matrix

\[
 C=-G^T(M^2)^{-1}H.
\]

Therefore

\[
 \operatorname{rank}C\le m.
\]

Two nonproportional physical tensors require \(\operatorname{rank}C\ge2\),
so

\[
 \boxed{m\ge2.}
\]

With one mediator, every species tensor is a scalar multiple of the same ALE
form.  This is precisely the common-kernel obstruction of Gates 307 and 332,
now expressed as a mediator-rank theorem.

### Theorem 1.1 (minimal mediator rank)

For any Gaussian massive boundary mediator sector coupled linearly to
physical invariant sources and invariant quadratic ALE currents, one
mediator channel produces tensor-map rank at most one.  Two channels are
necessary and sufficient algebraically for two nonproportional species
tensors. \(\square\)

## 2. Why the source must be quadratic in the ALE normal

A gauge-neutral mediator \(\sigma\) could couple linearly to \(F\in\mathcal N\)
only through an invariant covector in \(\mathcal N^*\).  But

\[
 (\mathcal N^*)^{G_v\times SO(3)_{\rm HK}}=0
\]

because \(\mathbb R^3_{\rm HK}\) has no fixed vector.  Thus a term

\[
 \sigma\,\ell(F)
\]

is zero unless \(\ell\) is a new hyperkähler polarization/spurion.

At quadratic order the invariant space is 27-dimensional.  The minimal
mediator should not choose a node or an arbitrary point in that space.  The
centre/commutator decomposition supplies two characteristic aggregate
subspaces.  Their norms are the smallest nonproportional pair that can be
named without selecting an individual node or central root direction.

This gives a precise answer to the “nonzero ALE source” requirement:

\[
 \boxed{
 \text{a symmetry-preserving singlet mediator cannot source }F\text{ itself;
 it sources }Q_z(F),Q_{ss}(F).}
\]

A genuinely linear source would require a non-singlet locking field carrying
a hyperkähler-triplet index.  That is a larger ontology and is not needed for
the finite \(q_R=1\) threshold.

## 3. Canonical centre/traceless pair

The active quiver dimensions are

\[
 (v_0,v_1,v_3,v_4,v_5,v_6)=(6,3,5,4,4,2).
\]

The quiver gauge dimension is

\[
 \sum_i v_i^2=106.
\]

There are six centre directions and

\[
 \sum_i(v_i^2-1)=100
\]

traceless directions.  Tensoring with the hyperkähler triplet gives

\[
 3\cdot6=18,
 \qquad
 3\cdot100=300.
\]

In nodewise notation,

\[
 P_zF_i^a=\frac{\operatorname{tr}F_i^a}{v_i}1_i,
 \qquad
 P_{ss}F_i^a=F_i^a-P_zF_i^a.
\]

They obey

\[
 P_z^2=P_z,
 \quad P_{ss}^2=P_{ss},
 \quad P_zP_{ss}=0,
 \quad P_z+P_{ss}=1.
\]

Unlike a node projector such as \(P_4\), this split is defined at every node
by the characteristic centre and commutator ideals.  It therefore does not
select one finite-\(E_6\) root direction.  The full Weyl action still reduces
the **internal** central bilinear to its scalar metric; \(P_z\) uses exactly
that scalar metric on the whole central sector.

## 4. The two-channel correspondence

Use the existing Galois-even generation supports

\[
 C_{0L}=E_{01}+E_{10}+E_{02}+E_{20},
 \qquad
 S_{12}=E_{12}+E_{21}.
\]

The mediator correspondence is the span of the two pairs

\[
 (C_{0L},P_z),
 \qquad
 (S_{12},P_{ss}).
\]

This assignment is minimal but not forced.  Swapping the two ALE channels or
rotating the mediator plane by a general \(O(2)\) matrix gives an equally
consistent theory unless the mass matrix or a future microscopic
construction selects the displayed basis.  Taking \(M^2\) diagonal in the
characteristic centre/traceless basis is the minimal no-mixing choice.

Both generation supports are real and invariant under the pointed Galois
swap \(1\leftrightarrow2\).  Thus the mediator can be chosen Galois even and
does not require the still-open oriented pseudoscalar \(X\).

## 5. Gauge-completed physical currents

The mediator is a gauge singlet, so a bare fermion bilinear is not sufficient.
Every source must use a gauge-completed current.

For Dirac species,

\[
 R_L=(1_R,2_L,4),
 \qquad R_R=(2_R,1_L,4),
\]

and the allowed scalar carriers are

\[
 H_1\in(2_R,2_L,1),
 \qquad H_{15}\in(2_R,2_L,15).
\]

The channel currents are

\[
 \mathcal J^D_{f,A}
 =\overline R_{L,f}H_f\Theta_A R_{R,f}+\mathrm{h.c.}
\]

with \(\Theta_z=C_{0L}\), \(\Theta_{ss}=S_{12}\).

For a right-Majorana source, one uses

\[
 \operatorname{Sym}^2(2_R,4)
 =(3_R,10)\oplus(1_R,6).
\]

On the transferred seed this carrier is composite in \(\Delta\Delta\), so
the resulting interaction contains two fermions, two \(\Delta\)'s and one
mediator.  An elementary cubic in one fundamental \(\Delta\) remains
forbidden.

Thus the mediator repairs the missing species/ALE correspondence without
undoing the earlier Pati--Salam gauge-completion theorem.

## 6. Exact tree matching

Write

\[
 J_A=\sum_Rg_{RA}\rho_R
 +\sum_f y_{fA}\mathcal J_{f,A}
 +h_AQ_A(F),
\]

and, for clarity, take \(M^2\) diagonal.  The mediator equation is

\[
 \sigma_A=-\frac{J_A}{M_A^2}+O(\partial^2/M_A^4).
\]

Substitution gives the negative Schur complement

\[
 \Delta\mathcal L_{\rm eff}
 =-\frac12\sum_A\frac{J_A^2}{M_A^2}
 +O(\partial^2/M_A^4).
\]

The scalar/ALE cross term is

\[
 -\sum_{R,A}\frac{g_{RA}h_A}{M_A^2}\rho_RQ_A(F),
\]

and the fermion/ALE vertex is

\[
 -\sum_{f,A}\frac{y_{fA}h_A}{M_A^2}
 \mathcal J_{f,A}Q_A(F).
\]

These coefficients are nonzero whenever the corresponding microscopic
couplings are nonzero.  This explicitly converts the invariant ALE quadratic
forms into physical vertices; the Green/Hessian object is no longer being
mistaken for a vertex.

For a general positive \(M^2\), the formulas become matrix products with
\((M^2)^{-1}\).  The rank bound remains unchanged.

## 7. Vacuum thresholds and sign conditions

In the sparse assignment,

\[
 T_S=c_SP_z,
 \qquad T_6=c_6P_{ss}.
\]

Because

\[
 \operatorname{Tr}P_z=18,
 \qquad
 \operatorname{Tr}P_{ss}=300,
\]

Gate 329 gives

\[
 C_S=\frac12\operatorname{Tr}T_S=9c_S,
 \qquad
 C_6=\frac12\operatorname{Tr}T_6=150c_6.
\]

Positive repair requires opposite signs for the scalar and ALE source
couplings in each channel:

\[
 g_{S,z}h_z<0,
 \qquad
 g_{6,ss}h_{ss}<0.
\]

The mediator exchange also generates

\[
 -\frac{g_{RA}^2}{2M_A^2}\rho_R^2,
 \qquad
 -\frac{h_A^2}{2M_A^2}Q_A^2.
\]

These are the unavoidable Schur-complement self-terms of healthy scalar
exchange.  Let \(K_0\) denote the pre-existing quartic matrix for all scalar
and ALE invariants and \(L\) the source-coupling matrix.  The exact stability
condition is

\[
 \boxed{K_0-L^T(M^2)^{-1}L\succeq0.}
\]

Thus the cross sign can close the parent mass inequalities, but a complete
stable EFT must satisfy this additional positive-cone condition.  A
wrong-sign mediator is neither needed nor allowed.

## 8. Flavour yield

The two mediator currents allow species-dependent combinations

\[
 Y_f^{\rm med}=y_{f,z}C_{0L}+y_{f,ss}S_{12}.
\]

For nonproportional coefficient pairs, the Hermitian Gram matrices are
generically noncommuting.  Therefore the mediator removes the strict
common-kernel/proportional-species obstruction.

It does not yet give full flavour.  Both supports are real and share the
Galois-odd eigenline \(|1\rangle-|2\rangle\).  Hence mixing remains reducible,
one structural zero survives, and every CP-odd invariant vanishes.  Full
three-angle/CP closure still needs the oriented support

\[
 X=\operatorname{diag}(0,1,-1)
\]

or an inequivalent species-dependent generalized-CP embedding.  Moreover the
numbers \(y_{f,A}\) are matching coefficients, not predictions.

The mediator therefore advances flavour from “no physical vertex and tensor
rank one” to “a nonzero rank-two physical vertex with reducible real mixing.”

## 9. Gauge, reality and BV audit

The fields \(\sigma_z,\sigma_{ss}\) are real singlets under the local
Pati--Salam/Standard Model and quiver gauge groups.  They do not enlarge the
observable algebra and produce no continuous family gauge connection.

Under internal BRST,

\[
 s\sigma_A=0.
\]

Under diffeomorphisms they transform as ordinary scalars.  Adding
\(\sigma_A^*\mathcal L_c\sigma_A\) to the BV action preserves off-shell
closure and introduces no new ghost.  The mass matrix is positive and the
finite two-channel kinetic metric is positive.

The generation tensors and ALE currents are Galois even, so ordinary reality
is preserved.  Fermion sources are explicitly completed by their
Pati--Salam scalar carriers.

## 10. Status: construction versus derivation

### Constructed

- the exact minimum mediator dimension, two;
- a positive massive gauge-singlet mediator plane;
- two canonical aggregate ALE channels with dimensions 18 and 300;
- a rank-two correspondence using existing generation supports;
- nonzero gauge-completed physical/ALE vertices;
- positive nonproportional vacuum tensors;
- exact soft coefficients and stability inequalities;
- zero additional gauge bosons and a closed BV extension;
- noncommuting but still reducible real flavour Grams.

### Not derived from bare \(Y^{14}\)

- the existence of the two mediator particles or composite poles;
- their masses and source couplings;
- the sparse assignment of physical sources to centre versus traceless ALE
  channels;
- supercritical activation or mediator expectation values;
- the oriented \(X\) channel required for full mixing and CP;
- a bulk APS extension of the boundary correspondence.

This is therefore the **minimal consistent ontology extension** that closes
the rank-two boundary vertex problem.  It is not a claim that the original
bare field inventory secretly contained the mediator.

## 11. Strongest theorem

### Theorem 11.1 (minimal rank-two boundary mediator)

Assume the physical Haar pushforward module of Gate 333 and require a local
boundary mediator sector that:

1. preserves Pati--Salam, quiver, hyperkähler and pointed-Galois symmetry;
2. introduces no new local gauge algebra;
3. is positive and massive;
4. couples to the ALE normal sector at the first allowed finite scaling order;
5. produces two nonproportional physical species tensors.

Then no one-channel Gaussian mediator can succeed.  A two-channel real
singlet mediator is sufficient.  Using the characteristic centre and
commutator projectors \(P_z,P_{ss}\), it produces

\[
 T_R=c_{Rz}P_z+c_{R,ss}P_{ss},
\]

with tensor-map rank two exactly when the coefficient matrix
\((c_{RA})\) has rank two.  The sparse assignment gives the positive pair
\(T_S=c_SP_z,T_6=c_6P_{ss}\), finite coefficients
\(C_S=9c_S,C_6=150c_6\), and the threshold inequalities stated above.

The same mediator plane supplies two gauge-completed generation vertices and
can make species Gram matrices noncommuting.  It cannot by itself generate
the Galois-odd orientation needed for full three-angle mixing or CP, and its
couplings remain new matching data. \(\square\)

## 12. Next decisive gate

The next calculation should test whether either mediator channel can be
realized as a composite pole of an already existing boundary operator.
Concretely, compute the connected two-point matrix of

\[
 Q_z(F),\qquad Q_{ss}(F)
\]

in the unpaired normal-mode branch, including the physical boundary current
insertions.  A positive isolated pole with rank-two residue would derive the
mediator masses and some coupling ratios.  If the correlator has only the
continuum/common-metric residue, then the two-channel mediator is irreducible
new EFT field content.
