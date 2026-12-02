# Gate 758 workplan: minimal two-domain boundary-breaking dynamics

**Date:** 2026-08-31  
**Dependencies:** Gates 749--757  
**Mode:** explicit external successor, fixed architecture, no fit

## Question

Can the strongest surviving Higgs module be turned into a minimally complete
working-dynamics theory by separating the high Pati--Salam-breaking carrier
from the low Wilson-Higgs carrier?

The proposed successor has two physical intervals meeting only at a common
four-dimensional Standard-Model junction.

1. A short **breaking interval** `I_w` carries the Pati--Salam gauge theory.
   Pati--Salam is preserved at its far endpoint and only the Standard-Model
   subgroup is preserved at the junction.  Broken gauge fields acquire their
   first Kaluza--Klein mass from `I_w`; no fundamental `Delta` is present.
2. A long **Higgs interval** `I_H` carries
   `SU(3)_c x Spin(5) x U(1)_X`.  Its junction endpoint preserves the
   Standard Model and its far endpoint preserves
   `SU(3)_c x Spin(4) x U(1)_X`.  The four `Spin(5)/Spin(4)` components of
   `A_5` are the only scalar zero modes and form one Higgs bidoublet/doublet.
3. The two intervals share only the boundary values of the unbroken
   Standard-Model connection.  No field propagates on both intervals, and no
   primitive bilocal operator joining them is admitted in the microscopic
   action.

The gate asks whether this architecture can simultaneously:

- break Pati--Salam without a fitted scalar mass or a `Delta` vacuum;
- preserve the Gate-748 particle grading and its baryon zero ideal;
- make every unsuppressed positive-power-`w` contribution to
  `H^dagger H` vanish, including junction, threshold and nonlocal channels;
- select the low length `L` or a dual compositeness scale without inserting
  the observed Higgs scale; and
- define the minimum anomaly, domain and coefficient ledger needed for a
  quantum theory.

## Frozen architecture

### A. High breaking domain

Let

\[
 {cal M}_w=X^4\times I_w,
 \qquad
 G_w=\frac{\operatorname{Spin}(6)\times\operatorname{Spin}(4)}
 {\langle(-1,-1)\rangle}.
\]

At the far endpoint the full Pati--Salam algebra is Neumann.  At the common
junction only

\[
 \mathfrak g_{\rm SM}=\mathfrak{su}(3)_c\oplus\mathfrak{su}(2)_L
 \oplus\mathfrak u(1)_Y,
 \qquad Y=T_R^3+\frac{B-L}{2},
\]

is Neumann; the orthogonal Pati--Salam generators are Dirichlet.  This is a
declared subgroup boundary condition, not yet a derived orbifold involution.
Define the high gauge-boson scale by the first broken eigenvalue; do not set a
numerical interval length from an observed datum.

There is no elementary or composite `Delta` field in this gate.  Three chiral
Pati--Salam families may be carried as in the already declared physical
matter sector, but a realistic Yukawa/flavour completion is not presumed.

### B. Low Higgs domain

Let

\[
 {cal M}_H=X^4\times I_H,
 \qquad
 G_H=SU(3)_c\times\operatorname{Spin}(5)\times U(1)_X,
 \qquad X=\frac{B-L}{2}.
\]

At the junction preserve `G_SM`; at the far endpoint preserve
`SU(3)_c x Spin(4) x U(1)_X`.  Use the canonical parity/self-adjoint domain
of Gate 752.  The `Spin(5)/Spin(4)` gauge parameters vanish at both endpoints
while their normal derivatives are arbitrary.  Their four even `A_5` modes
are the Wilson Higgs.

The Standard-Model boundary connection is identified diagonally between the
two domains.  The two bulk gauge couplings and every permitted boundary
kinetic coefficient remain independent until a separate derivation relates
them.

### C. Locality and factorization

The microscopic action is the sum of local actions on `M_w`, `M_H` and their
common junction.  A field has support on at most one interval.  Primitive
open-Wilson-line or bilocal kernels connecting the two far endpoints are not
allowed.  Such a kernel may be generated only by integrating out a declared
field whose support connects the relevant points; the frozen spectrum has no
such field.

The first firewall test is on a fixed four-dimensional gravitational
background.  Gravitational/radion backreaction is then audited separately and
must not be silently included in the fixed-background theorem.

### D. Particle triality and neutrinos

Retain the Gate-747/748 all-left particle charges

\[
 q(L,R^c,H)=(1,2,0)\pmod3.
\]

All gauge fields and boundary projectors are neutral.  A fixed Majorana mass
`R^c R^c` is therefore forbidden.  The minimal boundary-breaking theory has
Dirac neutrinos unless it derives a nonlocal or dynamical charge-two
Majorana carrier.  No such carrier may be inserted merely to recover the old
seesaw result.

## Registered tests

### 1. Boundary-condition spectrum

- Verify that the high interval has exactly the Standard-Model gauge zero
  algebra, no scalar zero mode in a broken Pati--Salam direction, and a gap of
  order `I_w^{-1}` for every leptoquark/right-breaking gauge boson.
- Verify that the low interval has exactly four coset `A_5` zero modes and no
  coloured scalar zero mode.
- Record whether the declared Pati--Salam-to-SM boundary condition is induced
  by an actual involutive automorphism or is only a consistent self-adjoint
  subgroup boundary condition.  Rank reduction may not be hidden.

### 2. Complete high-scale leakage ledger

Audit separately:

1. local bulk and junction potentials;
2. covariant-derivative and kinetic terms;
3. tree-level mediator exchange;
4. heavy threshold loops and boundary vacuum polarizations;
5. finite Wilson-line determinants;
6. primitive or generated bilocal Wilson portals;
7. finite-thickness/profile overlap;
8. radion, warp and gravitational backreaction;
9. Chern--Simons/anomaly inflow terms; and
10. canonical normalization after every allowed kinetic dressing.

A local Ward identity is not by itself an all-channel theorem.  For the
finite Wilson functional, test the large-`wL` reflection/transfer operator:
the answer must saturate to an `L`-controlled boundary condition with only
inverse-power or exponentially decaying high-scale corrections.  Any
unsuppressed term proportional to `w^p H^dagger H`, `p>0`, fires the leakage
kill.

### 3. Low-scale selection

Test, without inserting the measured weak scale:

- pure massless Casimir stabilization;
- the existing metric-bundle radius/warp candidates;
- dimensional transmutation using only a gauge sector and ultraviolet
  coupling already present in the frozen architecture; and
- a dual composite interpretation of the low `Spin(5)/Spin(4)` sector.

Count every independent bulk mass, brane tension, cosmological term,
stabilizer potential, strong coupling and beta-function-changing matter
multiplet.  A stationary point chosen by one newly adjustable dimensional
coefficient is not a derivation.

### 4. Neutrino and baryon fork

- Determine the minimal neutrino theory compatible with exact particle
  triality after removing `Delta`.
- Check whether boundary-condition breaking alone produces lepton-number
  violation.  If not, record Dirac neutrinos as a prediction of the minimal
  branch rather than adding a Majorana spurion.
- Recompute the endpoint/localized anomaly and Chern--Simons obligations for
  the actual two-domain spectrum.  Do not inherit the Gate-751 cancellation
  after changing the boundary content without an explicit match.

### 5. Independent coefficient ledger

At minimum count the two bulk gauge couplings, all junction kinetic terms,
interval lengths or radion coordinates, permitted bulk fermion masses,
boundary mixings, Wilson-potential Fourier data after the spectrum is fixed,
and any gravity/stabilization coefficients.  Protected zero ideals must be
distinguished from allowed coefficients that run independently.

## Frozen no-fit rules

- Do not use `m_h`, the electroweak VEV, a proton lifetime, a neutrino mass or
  a desired hierarchy to select either interval, a warp factor, a bulk mass,
  a beta coefficient or a boundary projector.
- Do not call the absence of a written portal a theorem.  It must follow from
  gauge symmetry, microscopic locality and the declared support category.
- Do not call a high boundary mass `w` an independent high gauge-boson mass
  after the spectrum has saturated at `O(L^{-1})`.
- Do not equate the two bulk gauge couplings or boundary kinetic coefficients
  without a symmetry acting on the complete two-domain action.
- Do not treat fixed-background decoupling as a proof against radion or
  gravitational backreaction.
- Do not restore a Majorana mass with a fixed charged spurion.

## Registered kills and exits

- **K-SPECTRUM:** wrong gauge/Higgs zero modes or low leptoquark gauge bosons.
- **K-RANK:** Pati--Salam rank reduction requires an undeclared scalar,
  continuous boundary mass or inconsistent gauge domain.
- **K-SHARED:** a mandatory field propagates on both intervals and couples the
  high breaking background directly to the Wilson generator.
- **K-W2:** any unsuppressed positive-power-`w` Higgs mass survives after
  canonical normalization.
- **K-L:** no low length/compositeness scale is selected without new fitted
  dimensional data.
- **K-PA:** particle triality or its localized anomaly/inflow closure fails.
- **K-GRAV:** universal radion/gravity backreaction invalidates the claimed
  all-channel firewall.

**EXIT D -- DERIVED WORKING DYNAMICS:** the spectrum, all-channel firewall,
low scale, neutrino branch, anomaly closure and finite coefficient ledger all
follow from the frozen architecture with no new fitted datum.

**EXIT C -- CONDITIONAL TWO-DOMAIN THEORY:** the local quantum theory and
fixed-background all-channel firewall close, while a named geometric or
scale-selection premise remains external.

**EXIT R -- TECHNICALLY NATURAL REDIRECT:** the two-domain model removes the
`O(w^2)` Higgs threshold and is a coherent EFT, but the low scale, gravity or
neutrino completion remains underived.

**EXIT O -- NO CLOSURE:** a mandatory leakage, spectrum, rank or anomaly kill
fires.

**EXIT X -- INTEGRITY:** a dependency or certificate fails.

## Disclosed scout

Gates 749--755 already make two outcomes likely.  First, a strict local
gauge-Higgs domain can forbid local `A_5` masses and a positive boundary
response saturates at large `w` instead of producing a positive power of
`w`.  Second, v94 has no action selecting an independent long interval, and
gravity/bilocal channels were not included in that theorem.  Removing
`Delta` also removes the activation-sign problem but makes a fixed Majorana
mass incompatible with exact particle triality.  The expected useful outcome
is therefore a coherent technically natural Dirac-neutrino EFT with a
conditional low scale, unless the scale and gravity tests find a new exact
mechanism.
