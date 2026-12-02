# Classical BV closure gate for the relative-vacuum EFT (SC254)

> **Status refinement (SC259):** the algebraic master-equation calculation
> below was performed on an enlarged complex containing the trace variable
> \(u\).  Physical positivity forbids quantizing that wrong-sign BRST singlet,
> and \(M_u/\Lambda=\sqrt{189}>1\).  The physical below-cutoff EFT therefore
> uses the BRST-stable subcomplex with \(u\) removed.  Restricting the BV
> differential and master action to that direct summand preserves the
> classical master equation; the table below is retained as the historical
> enlarged-complex calculation, not as the Gate-5 asymptotic field list.

## Outcome

The classical BV gate has two different answers.

1. **The literal assembled action does not close.**  It is not even a valid
   bosonic classical functional as written, and its field list is inconsistent
   with later field-content theorems.
2. **A unique minimal repair suggested by the already-derived Dirac operator
   does close algebraically.**  With that repair, the local gauge algebra is the
   off-shell closed, irreducible algebra
   \[
   \mathrm{Diff}(X)\ltimes
   \bigl(\mathrm{Spin}(1,3)_{\rm loc}\times K_{\rm loc}\bigr),
   \qquad K=\mathrm{Spin}(6)\times\mathrm{Spin}(4),
   \]
   and the usual antifield-linear BV action satisfies the classical master
   equation.

This is a closure of the **selected local EFT definition**, not a retroactive
proof of every formula in the monolith.  The monolith remains untouched.

## Defects in the literal action

### 1. Grassmann parity obstruction

Equation `eq:full-action` contains

\[
y_2\,\bar\chi\,\varepsilon\,\psi\,\chi .
\]

Both \(\chi\) and \(\psi\) are declared fermions.  The monomial therefore
contains three Grassmann-odd factors and is Grassmann odd.  A classical action
must be even and have ghost number zero.  No choice of index contraction or
coupling coefficient changes this parity.  Consequently the literal action
cannot be the degree-zero component of a BV master action.

The actual O'Neill \(T\)-tensor reduction written later in the manuscript gives
instead the bilinear

\[
\bar\chi\,\gamma_5\gamma^\mu
(D_\mu\varepsilon_A)T_F^A\chi ,
\]

which is Grassmann even and has an explicit gauge-covariant operator origin.
This is the minimal, non-arbitrary replacement.

### 2. Undefined Shiab shorthand

The term

\[
\bar\psi\,\mathrm{cl}(F)[T,\psi]
\]

does not define the object \(T\).  The component Dirac equation elsewhere in
the manuscript does define the intended invariant contraction through the
structure constants.  The EFT therefore uses

\[
I_{\rm Shiab}
=\kappa\!\left(\bar\psi,
 [\mathrm{cl}(F),\psi]\right)
=\bar\psi_A\,\mathrm{cl}(F^B)f^A{}_{BC}\psi^C,
\]

where \(\kappa\) is the invariant compact-algebra pairing.  SC254 verifies its
finite gauge invariance directly.

### 3. Incomplete and inconsistent field inventory

The displayed action lists one adjoint fermion but the later multiplicity
theorem requires two Weyl \(\mathbf{45}\) fields (one vectorlike Dirac
\(\mathbf{45}\)).  It omits the subsequently declared propagating scalar
\(\nu\in\mathbf{16}\) and the heavy conformal/trace scalar used by the Morse
sector.  A BV complex built only from the displayed action therefore cannot be
the complex whose determinants and thresholds are used later.

### 4. Composite-versus-independent adjoint ambiguity

The manuscript also writes

\[
\psi=B(\chi,\nu)+\eta_N,
\qquad \eta_N\in N_{\chi,\nu}.
\]

But \(N_{\chi,\nu}\) has field-dependent rank strata: the quoted generic
normal rank is 10, while special backgrounds used for Higgs physics have a
different rank.  It is therefore not a single smooth off-shell vector bundle
on the full field space.  Treating the relation as a fundamental constraint
would require a separate reducible constraint-BV complex, transition data
between rank strata, and the variation of the moving projector
\(P_N(\chi,\nu)\).  Those objects are absent.

For the local EFT, \(\psi\) is therefore retained as the independent Dirac
\(\mathbf{45}\) field already used in the displayed action.  The bilinear
\(B(\chi,\nu)\) may be used as a matching relation or composite operator, not
as an off-shell field constraint.  This is forced by smooth off-shell field
space, not chosen to improve counting.

## Closed field complex

The local dynamical fields are:

| Field | Statistics | Representation/role |
|---|---:|---|
| tetrad \(e^a{}_{\mu}\) | even | gravity; metric \(g=e e\eta\) |
| \(A_\mu\) | even | connection in \(\mathfrak k=\mathfrak{spin}(6)\oplus\mathfrak{spin}(4)\) |
| \(\phi\) | even | 24 coset scalars in \(\mathfrak m\) |
| \(u\) | even | heavy trace/conformal scalar, a \(K\)-singlet |
| \(\nu_i\), \(i=1,2,3\) | even | scalar \(\mathbf{16}\) multiplets |
| \(\chi_i\), \(i=1,2,3\) | odd | matter Weyl \(\mathbf{16}\) multiplets |
| \(\psi\) | odd | two Weyl \(\mathbf{45}\), equivalently one Dirac \(\mathbf{45}\) |

The Wilson line, ADE cap and stationary vacuum label are background/matching
data in this EFT, not additional local propagating fields.

The ghosts are the diffeomorphism ghost \(\xi^\mu\), local Lorentz ghost
\(\ell^{ab}\), and compact gauge ghost \(c\in\mathfrak k\).  There is no
\(\mathfrak m\)-valued gauge ghost: SC98/SC193 and SC254 verify

\[
[\mathfrak k,\mathfrak k]\subset\mathfrak k,
\quad [\mathfrak k,\mathfrak m]\subset\mathfrak m,
\quad [\mathfrak m,\mathfrak m]\subset\mathfrak k.
\]

In particular, BRST transformations generated by \(c\) remain tangent to the
coset/metric-bundle constraint \(\phi\in\mathfrak m\).

## BRST differential

Using a tetrad formulation so that the spinor action is unambiguous, let
\(\rho_L\) and \(\rho_K\) denote the Lorentz and compact-gauge
representations.  Up to a simultaneous sign convention for \(s\), take

\[
\begin{aligned}
s\xi&=\tfrac12[\xi,\xi],\\
s\ell&=\mathcal L_\xi\ell-\tfrac12[\ell,\ell],\\
sc&=\mathcal L_\xi c-\tfrac12[c,c],\\
se&=\mathcal L_\xi e+\rho_L(\ell)e,\\
sA&=\mathcal L_\xi A-D_Ac,\\
s\phi&=\mathcal L_\xi\phi-\rho_K(c)\phi,\\
su&=\mathcal L_\xi u,\\
s\nu&=\mathcal L_\xi\nu-\rho_K(c)\nu,\\
s\chi&=\mathcal L_\xi\chi-\rho_L(\ell)\chi-\rho_K(c)\chi,\\
s\psi&=\mathcal L_\xi\psi-\rho_L(\ell)\psi-\rho_K(c)\psi.
\end{aligned}
\]

The Lie-algebra Jacobi identities and representation identities give
\(s^2=0\) off shell.  No equations of motion or trace functional are used.

## Minimal master action

Let \(S_0^{\rm EFT}\) be any even local action built from the preceding fields
and invariant under the stated transformations.  It includes the
Einstein/EFT gravitational terms, compact Yang--Mills action, coset and trace
kinetic/potential terms, \(|D\nu|^2\), fermion kinetic terms, and the two
repaired invariant interactions above.  At a declared EFT order only finitely
many additional invariant operators occur.

For every field or ghost \(\Phi^I\), introduce an antifield \(\Phi_I^*\) with

\[
\operatorname{gh}(\Phi_I^*)=-1-\operatorname{gh}(\Phi^I),
\qquad
|\Phi_I^*|=1-|\Phi^I|\pmod2.
\]

The minimal BV action is

\[
S_{\rm BV}^{\rm min}
=S_0^{\rm EFT}+\int_X\Phi_I^*s\Phi^I.
\]

Because the algebra is irreducible and closes off shell, the action is
antifield-linear.  The antibracket decomposes as

\[
\frac12(S_{\rm BV}^{\rm min},S_{\rm BV}^{\rm min})
=sS_0^{\rm EFT}
+\int_X\Phi_I^*s^2\Phi^I=0.
\]

Add one nonminimal pair \((\bar C,B)\) for each of the three local gauge
sectors, with \(s\bar C=B\), \(sB=0\), and
\(S_{\rm nm}=\int\bar C^*B\).  Gauge fixing by a fermion is then a canonical
BV transformation and preserves the master equation.

This is the standard construction for a closed gauge algebra; rigorous BV
constructions for perturbative gravity and general classical master-equation
existence provide useful external checks, while the particular field and
representation audit here is programme-specific.

## Status of gate 1

**Closed for the minimally repaired relative-vacuum EFT; failed for the
literal assembled action.**  Downstream work must use the repaired even
bilinears, independent \(\psi\), complete field inventory, and the explicit
Diff/Lorentz/\(K\) ghost complex above.  Any return to the composite constraint
requires a new reducible BV construction and is not part of the selected EFT.

Primary background references:

- [Felder–Kazhdan, *The classical master equation*](https://arxiv.org/abs/1212.1631)
- [Upadhyay, *Perturbative quantum gravity in Batalin–Vilkovisky formalism*](https://arxiv.org/abs/1305.4709)
- [Šimunić, *Dirac sigma models … and its BV action*](https://arxiv.org/abs/2208.01530)

## Reproduction

```powershell
python scripts/254_classical_bv_closure_gate.py
```
