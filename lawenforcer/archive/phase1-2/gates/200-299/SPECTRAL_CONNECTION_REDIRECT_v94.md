# Spectral connection redirect (SC267)

## Outcome

The spectral redirect does not currently derive the Pati--Salam connection.
It fails at the first prerequisite on the actual vertical geometry: there is
no canonical nonzero finite-rank, uniformly isolated vertical spectral
subbundle.

The three available spectral objects have different, insufficient outputs:

| object | spectral output | connection it can support | obstruction |
|---|---|---|---|
| physical/Wick-rotated metric fibre | continuous Plancherel band | at most a semifinite Hilbert-module connection | every nontrivial bounded window has infinite ordinary rank |
| fixed Wilson link `S^3/T*` | discrete spectrum, but zero twisted kernels | flat/discrete holonomy | no base-varying eigenbundle and no local curvature |
| K3/APS sector triple | three virtual index units in distinct sectors | determinant lines, optimistically a rank-three flavour bundle | external ledger, not a physical family; algebra at most `u(3)`, not Pati--Salam |

Moreover, the total Dirac operator used in the framework already contains the
unknown connection `A` through its horizontal part. Constructing a spectral
projector from that operator and returning its Berry connection therefore
recovers input `A`; it does not derive `A`.

## 1. What the redirect would have to construct

Let `D_x` be a smooth family of self-adjoint vertical operators over physical
spacetime `X`. If a compact interval `I` is separated from the rest of the
spectrum by a uniform gap, one may define

\[
 P_x=\mathbf 1_I(D_x),\qquad E_x=P_x\mathcal H_x.
\]

For a finite-rank bundle `E` and a specified ambient Hilbert-bundle connection
`nabla^H`, the projected or Berry connection is

\[
 \nabla^E=P\nabla^{\mathcal H}P,
 \qquad
 F^E=P F^{\mathcal H}P+P(\nabla^{\mathcal H}P)^2P.
\]

This route is non-postulatory only if all of the following are derived before
the desired gauge connection is used:

1. the operator family and its self-adjoint domains;
2. a nonzero finite-rank projector of locally constant rank;
3. a uniform separating gap;
4. the ambient connection needed to differentiate `P`;
5. a canonical reduction of the eigenbundle's generic `U(r)` structure group
   to `K = SU(4) x SU(2)_L x SU(2)_R`;
6. curvature whose Ambrose--Singer span is all 21 dimensions of `k`;
7. independent dynamical vector modes, not only a composite connection of the
   background metric.

The present construction does not pass items 2, 4, 5, 6, or 7.

## 2. Actual vertical fibre: the projector does not exist

There are two descriptions of the vertical operator in the current
framework, and neither supplies the required bundle.

### 2.1 Physical split-signature operator

The physical fibre Dirac operator on `GL(4,R)/O(3,1)` is explicitly admitted
not to possess an ordinary self-adjoint spectral resolution. Elsewhere the
vertical term is modelled locally as the flat Dirac operator on an open subset
of `R^10`. On a noncompact flat fibre its spectrum is continuous; constant
solutions are not square-integrable and therefore are not a finite-dimensional
`L^2` kernel. Thus the stated constant "zero modes" do not define an
eigenbundle on the physical Hilbert space.

### 2.2 Wick-rotated operator

After Wick rotation the traceless fibre is

\[
 F_0=SL(4,\mathbb R)/SO(4),
\]

and the spin Dirac square has principal-series parameter
`lambda in R^3` with

\[
 D_F^2\big|_{\pi_{\chi_a,\lambda}}
   =\left(|\lambda|^2+\tfrac12\right)\mathbf 1.
\]

The positive number `1/2` is the bottom of a continuous band, not an isolated
eigenvalue. The point `lambda=0` is a measure-zero generalized spectral value,
not an `L^2` eigenspace. For every bounded interval `I` meeting a
positive-Plancherel-measure part of the band,

\[
 \operatorname{rank}\mathbf1_I(D_F^2)=\infty.
\]

An interval below `1/2` gives the zero projector. Hence there is no nonzero
finite-rank band to carry the proposed Berry connection. Compactifying only
the conformal direction or tensoring a finite spin multiplicity does not alter
this conclusion.

## 3. Why the semifinite repair does not create the gauge connection

The existing semifinite construction correctly replaces ordinary compactness
by finite Plancherel trace:

\[
 \mathcal N_F=L^\infty(\Omega,d\mu_{\rm Pl}),\qquad
 \tau_F(M_h)=\int_\Omega h\,d\mu_{\rm Pl}.
\]

This makes bounded windows finite in `tau`-dimension, not finite in ordinary
Hilbert-space rank. In the realized vacuum algebra the vertical operator and
its spectral projections are multiplication operators. With the vacuum fixed
over `X`, `dP=0`, so the projected Berry curvature is zero (apart from whatever
ambient connection is separately supplied). The construction also states that
its compact-spin multiplicity is declared and that it is only the minimal
scalar-spherical realization, not a derived full fibre-spinor family.

A noncommutative, full-spin Breuer--Fredholm family could in principle define a
Hilbert-module connection. It would be new work, but it would not by itself
solve the derivation problem. One must still prove a canonical `K` reduction,
full curvature span, and physical independent vector modes. Finite
`tau`-dimension is not a substitute for those theorems.

## 4. Wilson-link spectrum: useful breaking data, no local connection

The compact link `S^3/T*` does have an ordinary discrete Dirac spectrum.
However:

- all three deck-character twisted boundary kernels are stated to vanish;
- the physical Wilson representation is flat and factors through
  `T*/Q8 = Z3`;
- the flat deformation is rigid (`H^1(T*, k_Ad rho)=0`);
- the link and Wilson character are fixed, not a smooth family over `X`.

Consequently the kernel bundle has rank zero. Higher eigenspaces are finite,
but their projectors are constant over physical spacetime unless an
`x`-dependent connection or metric is inserted. The `Z3` image has zero Lie
algebra and the flat connection has zero local curvature. It can select the
commutant of an already existing Pati--Salam connection, but cannot generate
21 local gauge directions.

## 5. K3/APS index: determinant or flavour connection, not gauge connection

The compact K3 completion is an auxiliary index geometry, not the Lorentzian
physical base. Its current result is

\[
 \operatorname{ind}_{APS}(D_k^+)=1,\qquad k=0,1,2,
\]

across three distinct deck-isotypic sectors. The text correctly says that
their sum is the index of an external direct-sum operator and becomes a
physical three-generation multiplet only under `A_reg/G_ind`.

An index is a virtual difference `dim ker D^+ - dim ker D^-`; it does not by
itself prove that kernels form a rank-one bundle. Even granting a smooth
family with constant kernels, each determinant line has structure algebra
`u(1)`. Keeping the three characters distinct gives at most `u(1)^3`.
Forgetting the distinction and optimistically allowing arbitrary mixing gives
`u(3)`, of real dimension 9. Neither is

\[
 \mathfrak k=\mathfrak{su}(4)\oplus\mathfrak{su}(2)_L
              \oplus\mathfrak{su}(2)_R,
 \qquad \dim\mathfrak k=15+3+3=21.
\]

Tensoring this multiplicity space with the algebraically available spinor
`16` does not change the conclusion. The index-bundle connection acts on
generation/flavour multiplicity. The Pati--Salam action on the `16` is the
separate compact spin action, and covariantly differentiating it requires the
missing `K` connection.

The Bismut--Freed construction naturally gives a connection on a determinant
line of a genuine family of Dirac operators. That is exactly the right object
for determinant phases and anomalies; its Lie algebra is abelian and it is not
a nonabelian Pati--Salam gauge field.

## 6. Circularity of using the total Dirac operator

The total submersion operator is written as

\[
 D_Y=(\gamma^\mu\otimes1)D_\mu^{\rm gauge}
     +\gamma_5\otimes D_{\rm fibre}+\cdots,
\]

with

\[
 D_\mu^{\rm gauge}=\partial_\mu+\tfrac14\omega^X_\mu
                    +A_\mu^{ab}\Sigma^F_{ab}.
\]

The manuscript states explicitly that `A` encodes the horizontal distribution
and that all 21 compact directions enter independently. A family connection
on vertical `L^2` spinors also requires a horizontal distribution in order to
compare different fibres. Therefore:

\[
 D_Y[A]\longrightarrow P(D_Y[A])
       \longrightarrow \nabla^{P(D_Y[A])}
\]

is a reconstruction of data already contained in `A`. It is not a derivation
of `A` from the metric bundle.

Using only the vertical vacuum multiplier avoids this circularity, but then
the projector is base-independent and its Berry curvature vanishes. These are
the two sides of the obstruction.

## 7. Physical independence gate

Even if a future operator produced a finite-rank projector `P[g]`, its Berry
connection would be a functional of the background metric:

\[
 A_{\rm Berry}=P[g],dP[g].
\]

Its curvature and fluctuations would be fixed by variations of `g`; changes
of eigenbasis are gauge redundancy, not 21 independent vector fields. To
obtain physical Yang--Mills bosons, the programme would additionally have to
derive a slow spectral/moduli sector with 21 independent transverse vector
polarizations and an induced positive kinetic term. Promoting `P` or its
frame to an independent field without such a derivation simply reintroduces
the postulate in spectral language.

## Verdict

\[
 \boxed{\text{actual vertical spectral projector: no nonzero finite-rank band}}
\]

\[
 \boxed{\text{Wilson/K3 spectral objects: topology, determinant, or flavour only}}
\]

\[
 \boxed{\text{Pati--Salam connection: not derived}}
\]

The redirect is nevertheless useful because it removes a broad ambiguity.
The next non-postulatory target is now precise: construct, from data not
containing `A`, a self-adjoint (or fully specified Breuer--Fredholm) vertical
family with a canonical finitely generated spectral module; prove its
canonical tensor stabilizer is exactly `K`; prove its curvature spans all of
`k`; and derive independent positive-norm vector dynamics. None of the current
fibre, Wilson, or K3 operators satisfies that target.

## Primary references

- [Freed, determinant-line connections for families of Dirac operators](https://arxiv.org/abs/dg-ga/9505002)
- [Ivanov, the Melrose--Piazza spectral-section criterion](https://arxiv.org/abs/2112.04673)
- [Paycha--Rosenberg, curvature of determinant bundles](https://arxiv.org/abs/math/0009172)

## Reproduction

Run: `python scripts/267_spectral_connection_redirect.py`
