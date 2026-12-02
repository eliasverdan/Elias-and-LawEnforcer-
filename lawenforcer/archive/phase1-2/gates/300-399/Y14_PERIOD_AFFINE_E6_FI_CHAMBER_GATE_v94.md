# (Y^{14}) period to affine-(E_6) FI-chamber gate (v94)

## Executive result

The existing K3/ALE period data do have a canonical interpretation in the
affine-(E_6) quiver, but they select the **singular wall**, not a smooth FI
chamber.

For exceptional curves \(C_i\) and a hyperkahler triple
\((\omega_1,\omega_2,\omega_3)\), the Kronheimer period/FI dictionary is

\[
 \zeta_i^\alpha\ \propto\ \int_{C_i}\omega_\alpha,
 \qquad \alpha=1,2,3.
\]

The load-bearing crepant-cap condition used by the programme is

\[
 \Sigma\perp E_6,
 \qquad \Sigma=\operatorname{span}
 \{[\omega_1],[\omega_2],[\omega_3]\}.
\]

It follows immediately that

\[
 \boxed{\zeta_i^\alpha=0\quad\text{for every (E_6) exceptional cycle}},
\]

so the induced affine-(E_6) FI datum is \(\zeta=0\).  This is the point on
every root wall, exactly the orbifold limit.  It does not satisfy the generic
stability assumption used to obtain the smooth 24-dimensional quiver
variety.

The small-tilt estimate of Script 94 bounds the distance from this wall but is
even under \(\zeta\mapsto-\zeta\); it selects neither a ray nor a Weyl
chamber.  Moreover, the oriented positive three-plane \(\Sigma\) does not by
itself choose which member of the hyperkahler sphere is the real Kahler form.
Therefore the present periods do not fix the localization orientation or the
signs of \(\Pi_S\) and \(\Pi_6\).

Gate 325 is thus a sharp negative result with a useful redirect: the physical
calculation must be formulated either as a chamber-independent
\(\zeta\to0\) limit, with wall-crossing independence proved, or with one new
polarization/resolution ray supplied explicitly.

The exact audit is `scripts/325_y14_period_affine_e6_fi_chamber.py`.

## 1. Period/FI dictionary

For the affine-(E_6) quiver, with null root

\[
 \delta=(3,2,1,2,1,2,1),
\]

the real FI parameter satisfies

\[
 \zeta\cdot\delta=0.
\]

Thus the real parameter space has dimension six; after positive rescaling it
still has five directional parameters.  Root hyperplanes divide it into
chambers.  The origin lies on all of them.

On a marked ALE resolution, periods of the three self-dual two-forms over the
six compact exceptional cycles give the three FI components.  The
intersection form identifies those cycles with \(-C_{E_6}\).  This dictionary
is canonical once the marking and hyperkahler frame are specified.

The programme's period condition is stronger than the vanishing of one
complex period: orthogonality of the full positive three-plane makes all
three components vanish.  It is precisely the collapse condition for the
ADE configuration.

## 2. Why the previous period results do not choose a chamber

Scripts 92--94 prove strong statements about action ordering near the
collapsed locus:

1. root representatives have action (8);
2. isotropic competitors have action at least (16);
3. the ordering survives period tilts
   \(\epsilon<(\sqrt5-2)^2\).

None of these statements provides a signed six-vector \(\eta\in\delta^\perp\).
The stability bound depends on squared projections and is invariant under
\(\eta\mapsto-\eta\).  The lattice theorem therefore controls the magnitude
of a deformation but not its chamber.

The full condition \(\Sigma\perp E_8\), when assumed, does not help: it also
sets the (E_6) subperiods to zero.  The still-open dynamical selection of the
(E_8)-enhanced locus is a selection of which cycles collapse, not a
selection of how to resolve them.

## 3. Kahler orientation and effectivity

A positive three-plane determines a hyperkahler metric, while a choice of
complex structure selects a unit vector in its (S^2) of Kahler forms.
Rotating that unit vector changes the real FI component without changing the
underlying three-plane.  At the collapsed point every exceptional area is
zero, so positivity of areas cannot orient the chamber there.

To obtain a chamber one must additionally specify:

1. a marking of simple exceptional curves as effective;
2. a polarization/Kahler class (J);
3. a resolution ray
   \(\eta_i=\int_{C_i}J\) with \(\eta\cdot\delta=0\);
4. a compatible determinant-line and integration orientation.

Choosing \(\eta_i>0\) relative to a marked effective basis would select a
positive chamber, but that marking and polarization are not present in the
current (Y^{14}) input ledger.

## 4. Two legitimate continuations

### A. Chamber-independent wall limit

Set

\[
 \zeta=\varepsilon\eta,
 \qquad \varepsilon>0,
 \qquad \eta\in\delta^\perp
\]

with generic \(\eta\), compute the two projected Hessians of Gate 324, and
prove

\[
 \lim_{\varepsilon\downarrow0}\Pi_R(\varepsilon\eta)
\]

exists and is independent of the chamber of \(\eta\), for \(R=S,6\).  If
this succeeds, the existing period condition is sufficient: it selects the
wall endpoint while chamber dependence cancels.

### B. Dynamically selected resolution ray

Extend the Lorentzian spectral-action saddle calculation to first order away
from the (E_8/E_6)-enhanced locus and derive the linear term in the six FI
directions.  A nonzero minimizer would supply both a chamber and an
orientation.  This is stronger, but it is tied to the already-open dynamical
selection of the enhanced K3 locus.

## 5. Gate verdict

The three-gate chain now reads

\[
 Q(H^\dagger H)
 \longrightarrow
 \|\wedge^2\Delta\|^2
 \longrightarrow
 \Gamma^{(2)}_6(0)
 \longrightarrow
 \Pi_6(\zeta).
\]

The first two arrows are closed.  The final localization datum is not absent
without structure: the geometry fixes its endpoint \(\zeta=0\), but not the
direction from which that endpoint is approached.  The highest-leverage next
test is therefore **wall-crossing independence of the (S) and six-channel
Hessians**.  If it holds, no new chamber parameter is needed.  If it fails, a
physical polarization/resolution ray is an irreducible new input.

