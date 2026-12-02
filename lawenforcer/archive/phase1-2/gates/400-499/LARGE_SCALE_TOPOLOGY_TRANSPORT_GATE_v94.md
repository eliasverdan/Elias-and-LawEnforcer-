# Large-scale topology transport gate (v94)

**Date:** 2026-08-04  
**Scope:** relation between the committed GUT-scale link
\(M=S^3/T^*\) and the unfixed cosmological spatial topology
\(\Sigma_{\rm cosm}\)  
**Certificates:**

- `scripts/434_large_scale_topology_transport.py` — **23/23**;
- `scripts/435_tstar_injectivity_expansion.py` — **30/30**;
- `scripts/436_relative_topology_selection.py` — **18/18**;
- `scripts/437_z3_decorated_bordism_hh_orbifold.py` — **16/16**.

All four are deterministic proof/consistency certificates.  None is a
parameter scan.  Cosmological numbers are evaluated only after the structural
identities are proved and are labelled conditional comparisons.

---

## 1. Executive verdict

The current W0 statement — that \(\Sigma_{\rm GUT}=S^3/T^*\) and
\(\Sigma_{\rm cosm}\) may be different topological characterisations of the
same smooth three-manifold at different resolutions — is not a defined
topological construction.  A smooth manifold's fundamental group, homology
and prime decomposition do not change with observational resolution.

Exactly three coherent readings exist:

| Reading | Verdict | Result |
|---|---|---|
| \(S^3/T^*\) is the **global Cauchy topology** | **CONDITIONAL** | Mathematically consistent with global hyperbolicity, but topology then persists at all times and its physical radius expands.  The committed product-cover family theorem lives on this branch.  A literal expanding-Hosotani reading redshifts the KK gap and requires new stabilization/decoupling. |
| \(S^3/T^*\) is a **proper local three-dimensional microstructure** inside another connected spatial three-manifold | **NO-GO** | A compact boundaryless 3-manifold cannot embed as a proper same-dimensional submanifold of a connected 3-manifold.  A connected sum is global topology, not scale-local topology. |
| \(S^3/T^*\) is the **four-dimensional ADE boundary link** of the negative \(E_6\) cap | **RECLASSIFIED** | This is the mathematically natural committed construction.  It does not determine \(\Sigma_{\rm cosm}\), and it requires a new local-link-to-physical-spacetime operator map if the gate-396 product-cover interpretation is to survive. |
| Early and late Cauchy slices have genuinely different topology | **NO-GO** in the committed EFT | Smooth globally hyperbolic evolution has diffeomorphic Cauchy surfaces.  A change requires a singular/degenerate slice, chronology violation, or a Euclidean/complex/orbifold saddle outside the proved Lorentzian EFT. |
| The primitive flat \(\mathbb Z_3\) cover disappears during a smooth topology change | **NO-GO** | Its \(B\mathbb Z_3\)-decorated bordism invariant is nonzero.  It must persist to another boundary, terminate on a defect/orbifold locus, become non-flat flux, or be broken. |
| Hartle–Hawking selects \(S^3\) over \(S^3/T^*\) through the displayed smooth \(S^4/T^*\) quotient | **NO-GO** as written | No free \(T^*\)-action on \(S^4\) exists.  The lifted quotient has fixed points and is an orbifold; its fixed-point/resolution determinant terms have not been computed. |
| The committed \(N=55\) expansion hides a global \(S^3/T^*\) topology | **NO-GO** | The inflationary premise is retracted and the visibility inequality is reversed.  The manuscript's own fiducial global quotient lies far inside the last-scattering sphere and is geometrically capable of producing large matched circles. |
| A relative sum over topologies selects \(\Sigma_{\rm cosm}\) | **OPEN** | Common additive vacuum shifts cancel, so this is not blocked by the absolute CC normalization.  But no committed topology measure, cap determinant or real weighting functional exists. |
| Topology fixes the de Sitter radius \(\ell\) | **NO-GO** | Topology fixes dimensionless group, torsion, linking and eta data; continuous metric rescaling leaves all of them unchanged. |

**Overall:** the programme has not derived \(\Sigma_{\rm cosm}\).  The most
coherent present interpretation is to reclassify \(S^3/T^*\) as the local
four-dimensional ADE link and carry \(\Sigma_{\rm cosm}\) as an independent
global datum until a topology-state sum is derived.  That reclassification is
not free: it exposes a new operator-interface obligation for the family
pushforward, which presently assumes
\(X\simeq\mathbb R\times S^3/T^*\).

---

## 2. The committed facts that control the gate

The current manuscript makes four statements that must be adjudicated
together.

1. The negative \(E_6\) cap has link
   \(M=S^3/T^*\), with
   \(H_1(M;\mathbb Z)=\mathbb Z_3\).
2. W0 calls this the GUT-scale spatial topology and leaves
   \(\Sigma_{\rm cosm}\) unfixed.
3. The selected Lorentzian EFT permits only oriented, spin, globally
   hyperbolic backgrounds without timelike boundary; ADE caps are background
   matching labels, not Lorentzian boundaries.
4. The physical family cover-pushforward is moved away from the Wilson
   complement precisely because the cover does not extend there.  It is then
   constructed on the **homogeneous physical branch**
   \[
   X\simeq\mathbb R\times M,
   \qquad
   \widetilde X\simeq\mathbb R\times(S^3/Q_8).
   \]

Thus large-scale topology is load-bearing for the operator interpretation,
even though the cap and Wilson calculations themselves are local boundary
calculations.

---

## 3. The smallest topology/state datum

The correct global label is not just a group name.  At minimum it is

\[
q_{\rm top}
=
\bigl([Σ],\,s,\,a\bigr),
\]

where

- \([\Sigma]\) is the diffeomorphism class of the spatial slice;
- \(s\) is its spin or spin\(^c\) structure;
- \(a\in H^1(\Sigma;\mathbb Z_3)\) is the primitive flat deck/Wilson
  character when one exists.

The physical size is separate metric data:

\[
R(t),\qquad r_{\rm inj}(t),\qquad
\ell_{\rm cc}.

\]

Topology does not determine these scales.  On a spherical quotient,

\[
\operatorname{Vol}(S^3/\Gamma,R)
=\frac{2\pi^2R^3}{|\Gamma|},

\]

so \(|\Gamma|\) is discrete while \(R>0\) remains continuous.

---

## 4. Dependency diagram

```mermaid
flowchart TD
    A["Committed E6 datum: boundary link M = S3/T*"]
    A --> G["Global Cauchy quotient"]
    A --> L["Local four-dimensional ADE link"]
    A --> C["Topology-changing history"]

    G --> G1["Global hyperbolicity: topology persists"]
    G --> G2["Gate 396 product cover exists"]
    G --> G3["Radius expands; KK/Hosotani gap redshifts"]
    G --> G4["Exact cosmic-topology likelihood required"]

    L --> L1["Cap and APS construction remain valid"]
    L --> L2["Sigma_cosm remains independent"]
    L --> L3["New link-to-spacetime operator map required"]

    C --> C1["Outside globally hyperbolic EFT"]
    C --> C2["Primitive flat Z3 decorated-bordism obstruction"]
    C --> C3["Needs defect, nonflat flux, singularity, or orbifold saddle"]
```

---

## 5. Branch G — global \(S^3/T^*\) Cauchy topology

### 5.1 Causal consistency

For

\[
X=I\times M,
\qquad
g=-N^2dt^2+h_t,
\qquad M=S^3/T^*,

\]

global hyperbolicity is possible.  The Geroch/Bernal–Sánchez splitting
theorem then makes every Cauchy surface diffeomorphic to \(M\).  In an
FLRW-like homothetic family

\[
h_t=a(t)^2g_M,

\]

the metric scale changes, but

\[
\pi_1(M)=T^*,
\qquad H_1(M;\mathbb Z)=\mathbb Z_3

\]

do not.

This branch makes the physical product cover used by gate 396 canonical:

\[
\widetilde X=I\times S^3/Q_8
\longrightarrow
X=I\times S^3/T^*.

\]

### 5.2 The scale conflict

The same homothety transports the quotient's injectivity radius and spectral
gaps as

\[
r_{\rm inj}(t)\propto a(t),
\qquad
M_{\rm KK}(t)\propto a(t)^{-1}.

\]

Therefore the literal identification of the expanding cosmological spatial
radius with the radius controlling the GUT Hosotani/KK gap cannot retain a
fixed GUT threshold.  Using the manuscript's obsolete fiducial stretch gives

\[
M_{\rm KK,0}\sim 3.5\times10^{-32}\ {m eV}.

\]

This number is only a diagnostic because the expansion history is not
derived.  Structurally, however, any large expansion produces the same
problem.  The branch needs an additional theorem that freezes the broken
sector, decouples its mass from the later global radius, or reclassifies the
relevant radius as local/internal.  The last option is branch L.

### 5.3 Expansion and visibility

For the shortest deck displacement and injectivity radius,

\[
d_{\min}=\frac{\pi R}{3},
\qquad
r_{\rm inj}=\frac{\pi R}{6}.

\]

The model-independent transport equation is

\[
r_{{\rm inj},0}
=r_{{\rm inj},i}\,
e^{N_{\rm inf}}\,
\frac{a_0}{a_{\rm end}}.

\]

Equivalently,

\[
N_{\rm crit}
=log\frac{\chi_*}{r_{{\rm inj},i}}
-\log\frac{a_0}{a_{\rm end}},

\]

where \(\chi_*\) is the last-scattering radius.  In the elementary
matched-circle geometry,

\[
r_{{\rm inj},0}<\chi_*

\]

is the potentially visible regime; hiding the nearest copy requires the
opposite inequality.  The manuscript reverses this relation when it calls a
sub-horizon quotient unobservable.

The old numerical chain is doubly conditional:

- the \(N=55\), \(T_{\rm end}=M_S\) premise is retracted with the
  \(a_4\) Starobinsky sector;
- the post-inflation factor omits reheating and entropy-history data.

It also uses the stale conversion
\(1/M_{\rm KK}\sim10^{-30}\,\mathrm{cm}\).  The live value is

\[
M_{\rm KK}=5.61\times10^9\ {m GeV},
\qquad
R_i=\frac{\hbar c}{M_{\rm KK}}
=3.52\times10^{-24}\ {m cm}.

\]

Keeping the obsolete expansion assumptions only as a comparison gives

\[
R_0\simeq184.2\ {m Mpc},
\qquad
r_{{\rm inj},0}\simeq96.4\ {m Mpc},
\qquad
\frac{r_{{\rm inj},0}}{\chi_*}simeq6.89\times10^{-3}.

\]

In the manuscript's flat matched-circle approximation this corresponds to
\(\alpha\simeq89.61^\circ\), not to absence of circles.  The conditional
hide threshold is

\[
N_{\rm crit}\simeq59.98

\]

with the manuscript's post-expansion factor, or \(58.88\) after an
illustrative entropy factor three.  Neither is a prediction.

These geometric intersection statements do **not** replace an exact
\(T^*\) CMB likelihood.  The manuscript's quoted Planck exclusion is not a
universal theorem for every quotient, and a binary-tetrahedral template is
not the same as a dodecahedral \(I^*\) template.  What is certified here is
that the global branch is in the potentially visible regime and that the
claimed null inference is false.

### 5.4 Verdict on branch G

**CONDITIONAL.**  It is the only branch on which the current gate-396 physical
product cover exists without a new transport construction.  It is not selected
by the framework, does not permit a later topology change, does not preserve a
fixed GUT gap without new dynamics, and makes the old null-CMB conclusion
invalid.

---

## 6. Branch L — local ADE link

### 6.1 A proper local three-manifold is impossible

Suppose a compact boundaryless connected three-manifold \(M\) embeds smoothly
in a connected three-manifold \(\Sigma\):

\[
i:M\hookrightarrow\Sigma.

\]

Invariance of domain makes \(i(M)\) open.  Compactness makes it closed.  Since
\(\Sigma\) is connected, \(i(M)=\Sigma\).  Thus a closed
\(S^3/T^*\) cannot be a proper same-dimensional microstructure inside a
different spatial three-manifold.

A connected-sum replacement,

\[
\Sigma\#(S^3/T^*),

\]

does not localize the topology in the relevant sense:

\[
\pi_1\bigl(\Sigma\#(S^3/T^*)\bigr)
\cong \pi_1(\Sigma)*T^*.

\]

The \(T^*\) factor is global prime-decomposition data, and the neck generally
destroys the homogeneous constant-curvature geometry assumed by the
cosmological calculation.

### 6.2 The coherent local reading

The committed construction already supplies the correct dimensional object:

\[
S^3/T^*=\partial P_{-E_6},

\]

the three-dimensional link of a four-dimensional ADE cap or quotient
singularity.  This preserves the local K3/ALE, APS and Wilson calculations.
It is not the topology of a cosmological Cauchy slice.

Under this reading:

- \(\Sigma_{\rm cosm}\) is an independent global topological datum;
- the ALE radius need not follow the cosmological scale factor;
- no matched-circle prediction follows from the local link alone;
- the family-sector algebra on the boundary remains intact;
- the interpretation of that algebra as the pushforward of a cover of
  physical spacetime must be replaced.

### 6.3 Flat versus non-flat extension

For the negative \(E_6\) plumbing \(P\), the integral exact sequence contains

\[
0\longrightarrow H^2(P,M;\mathbb Z)
\xrightarrow{Q_{E_6}}
H^2(P;\mathbb Z)
\longrightarrow H^2(M;\mathbb Z)
\longrightarrow0,

\]

with

\[
\operatorname{SNF}(Q_{E_6})
=\operatorname{diag}(1,1,1,1,1,3).

\]

Consequently every primitive boundary torsion line extends as an ordinary
complex line.  But \(P\) is simply connected, so

\[
H^1(P;U(1))=H^1(P;\mathbb Z_3)=0.

\]

It cannot extend **flatly**, and the threefold cover does not extend.  In the
negative-plumbing convention a generator has

\[
v^2=-\frac43,
\qquad
(2v)^2=-\frac{16}{3}.

\]

The spin\(^c\) determinant line therefore extends with curvature/exceptional
flux.  This is a reclassification of the flat deck datum, not flat topology
transport.

### 6.4 Verdict on branch L

**RECLASSIFIED.**  It is the cleanest geometric reading and avoids the global
KK-redshift problem.  It leaves \(\Sigma_{\rm cosm}\) free and makes one
new question unavoidable:

> Can the local relative APS family space be coupled to the physical
> four-dimensional matter operator without assuming the global product cover
> \(\mathbb R\times(S^3/Q_8)\to\mathbb R\times(S^3/T^*)\)?

Until that is proved, the algebraic family result survives but its present
physical product-cover identification is conditional on branch G.

---

## 7. Branch C — genuine topology change

### 7.1 Causal obstruction

The selected Lorentzian EFT is globally hyperbolic.  Therefore

\[
X\cong\mathbb R\times\Sigma

\]

and all Cauchy hypersurfaces are diffeomorphic.  A transition

\[
S^3/T^*\longrightarrow \Sigma_{\rm cosm}
\not\cong S^3/T^*

\]

cannot occur inside the proved EFT class.

Ordinary bordism does not solve this.  The bare low-dimensional bordism groups
vanish,

\[
\Omega^{SO}_3=\Omega^{\rm Spin}_3=\Omega^{\rm Spin^c}_3=0,

\]

so closed oriented three-manifolds admit abstract fillings.  Such a filling is
not automatically a causal Lorentzian history.  Non-diffeomorphic compact
spacelike boundaries require chronology violation or failure of the standard
smooth Lorentzian hypotheses.

### 7.2 The decorated \(\mathbb Z_3\) obstruction

Let

\[
a\in H^1(S^3/T^*;\mathbb Z_3)

\]

be the primitive class of the cover
\(S^3/Q_8\to S^3/T^*\).  Low-degree bordism/AHSS gives

\[
\Omega^{SO}_3(B\mathbb Z_3)
\cong
\Omega^{\rm Spin}_3(B\mathbb Z_3)
\cong\mathbb Z_3.

\]

A detecting invariant is

\[
\nu(M,a)
=
\left\langle
a\smile \overline{\beta(a)},[M]
\right\rangle
\in\mathbb Z_3,

\]

where \(\beta\) is the integral Bockstein.  For \(S^3/T^*\), \(\beta\)
maps the primitive character to the nonzero torsion class and the
\(E_6\) linking form gives

\[
\nu(S^3/T^*,a)=1\ \text{or}\ 2\pmod3,

\]

depending on orientation.  It is nonzero in either convention.

By contrast,

\[
\nu(S^3,0)=0,

\]

and every \(\mathbb Z_3\) character on \(T^3\) lifts integrally, so its
Bockstein and \(\nu\) vanish.  Therefore the primitive decorated boundary
cannot be smoothly transported to either target while remaining an honest
flat \(B\mathbb Z_3\) datum.

Three copies cancel this **necessary** order-three invariant.  That does not
construct a specified cobordism or a causal evolution; it only records the
decorated bordism order.

The obstruction is evaded only if at least one new event occurs:

1. the same decorated charge exits on another boundary;
2. the cover terminates on a defect or branch locus;
3. the flat character becomes a non-flat bulk line/spin\(^c\) flux;
4. the \(\mathbb Z_3\) structure is broken;
5. a singular, degenerate, Euclidean or orbifold history replaces the smooth
   globally hyperbolic one.

Each is a new physical postulate or sector.

### 7.3 Verdict on branch C

**NO-GO** under the committed Lorentzian assumptions.  **CONDITIONAL** only
after adding and defining one of the preceding non-Lorentzian or defect
mechanisms.

---

## 8. Hartle–Hawking topology selection is reopened

The manuscript asserts that a free \(\Gamma\subset SU(2)\) action on the
equatorial \(S^3\) lifts to \(S^4\), and then uses

\[
S_E[S^4/\Gamma]=\frac{S_E[S^4]}{|\Gamma|}

\]

to derive overwhelming preference for \(S^3\) over every spherical quotient.

For \(\Gamma=T^*\), no free action on \(S^4\) exists.  If it did, Euler
characteristic multiplicativity would require

\[
\chi(S^4)=|T^*|\,\chi(S^4/T^*),

\]

or

\[
2=24\,\chi(S^4/T^*),

\]

which is impossible.  The natural suspension of the free equatorial action
fixes the north and south poles.  Its quotient is an orbifold with local
\(B^4/T^*\) singularities, not a smooth free quotient saddle.

The bulk volume term may still inherit a factor \(1/24\), but a quantum
topology comparison must include fixed-point, resolution, boundary, zero-mode
and determinant terms.  None has been computed for this topology sum.

Therefore:

- the displayed smooth-saddle derivation is **NO-GO**;
- the claim that workstream WA has selected \(S^3\) is withdrawn at gate
  level;
- an orbifold/ALE-resolved relative cap amplitude is **OPEN**.

This finding is independent of the earlier Hartle–Hawking failure to fix the
finite nonzero CC magnitude.

---

## 9. Relative topology selection

A discrete topology sum at fixed de Sitter radius could be formulated as

\[
\mathcal P(q_{\rm top}\mid\ell)
\propto
\mu(q_{\rm top})
\exp\!\left[-2\operatorname{Re}
\Gamma_{\rm top}(q_{\rm top};\ell)\right].

\]

For two topologies, a common additive vacuum normalization cancels:

\[
\Delta\Gamma_{12}
=\Gamma_{\rm top}(q_1;\ell)
-\Gamma_{\rm top}(q_2;\ell).

\]

Thus topology selection is not automatically killed by the absolute-CC
normalization obstruction.

The committed boundary eta values are

\[
\eta_0=\frac{167}{144},
\qquad
\eta_1=\eta_2=-\frac{25}{144},
\qquad
\rho_{1,2;0}=-\frac43.

\]

They distinguish the trivial character from the primitive pair, but not
\(\chi_1\) from \(\chi_2\).  Eta contributes a phase of unit modulus, not a
real probability weight.  Moreover the complete committed \(E_6\) filling is
fractionally APS-transparent:

\[
\frac{(2v)^2}{8}-\frac{\rho}{2}
=-\frac23+\frac23=0.

\]

Therefore eta alone does not select a topology.  A real determinant magnitude,
Ray–Singer torsion, cap action and topology measure must be derived.  Gate 258
only trivializes the determinant line within a fixed ADE/Wilson sector; it
explicitly does not define a sum over sectors.

Even a successful discrete selection leaves \(\ell\) free because continuous
metric rescaling preserves \(T^*\), \(H_1=\mathbb Z_3\), the linking form and
eta data.

**Verdict:** **OPEN** for \(\Sigma_{\rm cosm}\); **NO-GO** for fixing
\(\ell\) from topology alone.

---

## 10. Input-count ledger

| Reading/mechanism | Discrete inputs after | Continuous inputs after | Net predictive change |
|---|---|---|---|
| Current W0 prose | Ambiguous relation between \(S^3/T^*\) and \(\Sigma_{\rm cosm}\) | \(\ell_{\rm cc}\), expansion/reheating history | None; relation is undefined |
| Global branch G | Identification \(\Sigma_{\rm cosm}=S^3/T^*\) is an additional global commitment | Integrated expansion history; \(\ell_{\rm cc}\); stabilization/decoupling coefficient if the GUT gap is retained | Removes a free topology only by adding the global-identification postulate; no net derivation |
| Local branch L | \(S^3/T^*\) link derived; \([\Sigma_{\rm cosm}]\) remains free | Its metric/injectivity scale; \(\ell_{\rm cc}\); cosmological history | Honest reclassification; no scale derived |
| Topology-change branch C | Target topology plus defect/singularity/cobordism sector | Transition action/measure plus \(\ell_{\rm cc}\) | Adds inputs |
| Posited but unmatched topology prior | Candidate topology list and prior | Prior coefficients plus \(\ell_{\rm cc}\) | Adds inputs |
| Hypothetical derived relative topology amplitude | None for \([\Sigma_{\rm cosm}]\) if the amplitude has a unique winner | \(\ell_{\rm cc}\) remains | Would remove one discrete input, not the CC input |

No current mechanism reduces the committed continuous-input count.  The
large-scale sector additionally contains one unresolved discrete topology
label unless branch G is imposed.

---

## 11. Quantitative correction table

These are comparison diagnostics, not mechanism inputs.

| Quantity | Old prose | Certified status |
|---|---:|---:|
| \(1/M_{\rm KK}\) for \(M_{\rm KK}=5.61\times10^9\) GeV | \(10^{-30}\) cm | \(3.52\times10^{-24}\) cm |
| Legacy \(10^{-30}\) cm scale after the obsolete stretch | \(\sim50\) pc | \(R_0=52.4\) pc, \(r_{\rm inj}=27.4\) pc; visible/intersection regime, not hidden |
| Live global radius after the same obsolete stretch | not computed | \(R_0=184.2\) Mpc, \(r_{\rm inj}=96.4\) Mpc |
| \(r_{\rm inj}/\chi_*\) on that live comparison | not computed | \(6.89\times10^{-3}\) |
| Flat-approximation circle radius | no circles | \(89.61^\circ\), conditional on the global branch |
| E-folds needed to put \(r_{\rm inj}\) beyond \(\chi_*\) | \(55\) hides it | \(59.98\) with the old post-factor; \(58.88\) with illustrative entropy factor 3 |
| \(10^{-22}\) cm | called electroweak | \(1.97\times10^8\) GeV, not electroweak |
| \(10^{-22}/10^{-30}\) | nine decades | eight decades |

The full CMB likelihood remains open because it also requires the present
curvature radius, primordial spectrum, scalar transfer functions,
recombination/reionization history, and experiment-specific mask/noise
treatment.

---

## 12. Robustness and scheme dependence

### Exact/scheme-independent results

- \(|T^*|=24\), \([T^*,T^*]=Q_8\), and
  \(T^*_{\rm ab}=\mathbb Z_3\);
- \(d_{\min}/R=\pi/3\) and \(r_{\rm inj}/R=\pi/6\) for the round quotient;
- \(\operatorname{SNF}(E_6)=(1,1,1,1,1,3)\);
- flat-cover non-extension over a simply connected cap;
- ordinary non-flat line extension;
- the nonzero decorated-bordism invariant;
- Cauchy-topology conservation under global hyperbolicity;
- impossibility of a free \(T^*\)-action on \(S^4\);
- common-additive-shift cancellation in a relative topology probability.

These statements are unaffected by radiative corrections or cutoff-function
choice.

### Conditional results

- every present-day length quoted from \(N=55\) and the old thermal factor;
- the numerical \(N_{\rm crit}\), which depends on reheating and entropy
  history;
- any CMB exclusion, which needs an exact \(T^*\) transfer/likelihood analysis;
- the decorated obstruction if the order-three datum ceases to be a genuine
  flat \(B\mathbb Z_3\) class;
- any orbifold Hartle–Hawking probability before fixed-point determinants and
  its contour prescription are specified.

---

## 13. What has and has not been derived

### Derived

1. The current scale-dependent-topology prose is not a literal topology.
2. Global \(S^3/T^*\) persistence is compatible with global hyperbolicity but
   forbids later topology change.
3. A proper same-dimensional local \(S^3/T^*\) submanifold is impossible.
4. The coherent local object is the four-dimensional ADE boundary link.
5. The primitive boundary line extends non-flatly but its flat cover does not.
6. The primitive \(\mathbb Z_3\)-decorated boundary cannot disappear through a
   smooth decorated spin/oriented bordism.
7. The displayed \(S^4/T^*\) smooth no-boundary saddle does not exist.
8. The current topology-washout inference is reversed and its inflation premise
   is absent.
9. Topology alone cannot fix the cosmological radius or CC magnitude.

### Not derived

1. The diffeomorphism class of \(\Sigma_{\rm cosm}\).
2. A topology-state-sum measure or unique preferred cap.
3. A local-ADE-link-to-physical-spacetime family-operator map.
4. A stabilization law allowing a global expanding quotient to retain a fixed
   GUT/KK gap.
5. The early-universe expansion and reheating history.
6. An exact binary-tetrahedral CMB likelihood.
7. An orbifold-corrected Hartle–Hawking relative amplitude.
8. The de Sitter radius \(\ell\) or observed CC magnitude.

---

## 14. Next highest-leverage calculation

The immediate next gate should attack the dependency exposed here:

> **LOCAL ADE FAMILY-OPERATOR TRANSPORT:** construct, or prove impossible, a
> functorial map from the three local relative APS kernels on
> \(\partial P_{-E_6}=S^3/T^*\) into the physical four-dimensional matter
> operator without assuming that the entire cosmological Cauchy surface is
> \(S^3/T^*\).

The minimal candidate is a defect/boundary Feshbach map

\[
\bigoplus_{a=0}^2\ker D^+_{P,a,\rm APS}
\longrightarrow
\mathcal H_{\rm matter}(X),

\]

with locality, Pati–Salam covariance, reality, generation nondegeneracy and
normalization proved rather than postulated.  A no-go would show that the
family derivation genuinely requires the global quotient.  A positive theorem
would free the small-scale particle construction from cosmological topology.

If the global branch is retained instead, the next calculation changes: use
the existing exact \(T^*\) character/projector data to construct the true
binary-tetrahedral scalar covariance kernel and confront it with a declared
cosmological transfer function.  Generic “dodecahedral-style” templates are
not sufficient.

---

## 15. Proposed propagation list — not applied

No monolith, stocktake, prediction ledger or current-state ledger has been
edited in this gate.  After author authorization, propagate to:

1. manuscript W0, `sec:geom-base-spatial`, especially the claim of different
   topology at different resolutions;
2. workstream WE, `rem:Sigma-GUT-homogeneity`;
3. the family product-cover theorem and gate 396 dependency statement;
4. Hartle–Hawking workstream WA, replacing the smooth \(S^4/\Gamma\) quotient
   by an orbifold-open status;
5. the cosmological-topology section and table, reversing the visibility
   inequality and removing the unconditional null prediction;
6. the stale \(10^{-30}\) cm conversion and the \(10^{-22}\) cm
   “electroweak” label;
7. README/Zenodo statements claiming no observable spatial CMB topology;
8. the programme audit and predictions ledger, recording
   \(\Sigma_{\rm cosm}\) as open and the old null prediction as withdrawn.


---

## Postscript (2026-08-04, gates 438-440; propagation executed)

1. The SS14 named next gate is EXECUTED: `LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md` (script 438, 30/30).  The open local-map question is replaced by a CONDITIONAL theorem: the literal negative-cap APS kernel source proposed in SS14 is ZERO (cap kernels vanish); the three family lines live on the canonical completed-wall/transmission operator, and a topology-independent external-product construction exists over any globally hyperbolic spin spacetime under the local ADE physical-index principle P_ADE^mat (two structural clauses, zero new continuous kinematic inputs).  The "necessity of global S^3/T*" reading is a NO-GO; branch L no longer costs the family result.
2. The "exact binary-tetrahedral kernel" item is EXECUTED: `TSTAR_EXACT_GLOBAL_CMB_KERNEL_GATE_v94.md` (scripts 439/440, 26/26 + 25/25).  The 89.61-degree figure quoted in SS5.3/SS11 of this document is hereby downgraded to an inconsistent flat diagnostic (the exact spherical matched-circle formula supersedes it); the scalar tower starts at n=6, d=7, NOT at the script-210 Dirac/Schur tower.
3. The SS15 propagation list was applied to the monolith on 2026-08-04 (backup `.bak_20260804_pre_topology_propagation.tex`): rem:GUT-cosm-relation restated (three readings + gate-438 transport); rem:cc-HH-selection corrected (no free T* action on S^4; S^3 selection withdrawn); WC null prediction withdrawn section-wide; visibility inequality reversed; stale 1e-30 cm conversions bracketed; PBCE S^3-domination withdrawn; WE/WF workstream remarks re-scoped; new rem:cover-pushforward-branch-scope after thm:cover-pushforward-identification; PREDICTIONS_LEDGER row 12 added.
