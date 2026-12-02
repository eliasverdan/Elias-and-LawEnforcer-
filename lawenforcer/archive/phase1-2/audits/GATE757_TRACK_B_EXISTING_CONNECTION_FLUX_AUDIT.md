# Gate 757 Track B: existing-connection and flux-carrier audit

**Date:** 2026-08-31  
**Scope:** connections and carrier algebras already present in v94; no promotion of an auxiliary K3/ALE connection into a particle connection  
**Question:** can an existing connection already be read as a higher-dimensional particle gauge connection on a physical closed two-cycle, with \(\Delta\) an internal component \(A_m\) and quantized flux fixing a negative Hessian?  
**Hard verdict:** **FAIL IN CURRENT v94.**

There is no object in the current architecture that simultaneously is:

1. a particle gauge connection on \(X^4\times C_2\);
2. defined on a physical, noncollapsed closed two-cycle \(C_2\);
3. valued in an algebra whose adjoint contains \(\Delta=(4,1,2)\);
4. protected by the inhomogeneous higher-dimensional Ward identity;
5. equipped with a derived integral flux embedding;
6. projected to exactly the intended \(\Delta\) zero mode without unwanted partners; and
7. matched to a controlled condensed endpoint.

The closest existing objects split the needed properties between mutually
different sectors:

- Gate 604 supplies a genuine particle Pati--Salam connection, but only on the
  four-dimensional base and in the wrong adjoint representation.
- Gate 749 supplies a genuine five-dimensional gauge-Higgs Ward identity, but
  only on a declared interval and only for the Higgs \((1,2,2)\), not for
  \(\Delta\).
- Gates 607/609 supply quantized line-bundle curvature on K3/plumbing
  two-cycles, but those are auxiliary coefficient/spin-c connections and not
  the particle connection.
- The MacDowell--Mansouri and Levi--Civita/spin connections are gravitational.
- The \(E_6/E_8\) data are lattice, glue and index data, not a licensed
  particle \(E_6\) or \(E_8\) Yang--Mills connection.

Combining one item from each row is therefore a new six-dimensional gauge
architecture, not an interpretation of one connection already in v94.

## 1. The strict test

Let \({\cal A}\) be a candidate. It passes only if the following conjunction
is proved.

| test | required fact |
|---|---|
| particle ontology | \({\cal A}\) is a connection on a physical internal-gauge principal bundle, rather than a tangent/spin/Cartan-gravity or coefficient-line bundle |
| physical dimension | the bundle is over \(X^4\times C_2\), not merely \(X^4\), a one-dimensional interval, or an auxiliary index completion |
| cycle | \(C_2\) is closed, noncollapsed and has a derived finite area \(A\) |
| representation | the broken part of \({\rm ad}\,G\) contains \((4,1,2)\) and its reality partner |
| Ward identity | \(\delta A_m=\partial_m\epsilon+[A_m,\epsilon]\) is an exact microscopic symmetry of the action, regulator and quotient |
| flux | \(g(2\pi)^{-1}\int_{C_2}\bar F=N H\) is defined for a cocharacter \(H\) of the actual global gauge group, with nonzero root charge \(q=\alpha(H)\) |
| zero-mode theorem | flux plus quotient/domain leaves exactly the desired \(\Delta\) multiplet and removes the other charged adjoint modes |
| endpoint | the negative mode condenses into a derived stable endpoint, with backreaction, anomaly/inflow and particle triality audited |

Passing only representation theory, or only the topology of a two-cycle, is
not enough.

## 2. Connection inventory

| v94 object | bundle/algebra and dimension | particle connection? | physical \(C_2\)? | \(\Delta\subset{\rm ad}\,G\)? | verdict |
|---|---:|---:|---:|---:|---|
| Levi--Civita/spin connection | \(\mathfrak{so}(1,3)\), dimension 6, on tangent/spin frames | no; gravitational | no | no | **FAIL** |
| metric-bundle Cartan reframing | \(\mathfrak{so}(6,4)\), dimension 45, over the 14-dimensional metric bundle | not a derived particle connection; its horizontal distribution is equivalent to supplying the missing compact connection | no derived compact physical \(C_2\) | no; \(45=(15,1)+(1,6)+(6,4)\) | **FAIL** |
| MacDowell--Mansouri connection | \(\mathfrak{so}(5)=\mathfrak{so}(4)\oplus{\bf4}\), dimension 10 | no; spin connection plus tetrad | the suspended \(S^4/T^*\) is gravitational orbit geometry and \(H_2(S^4)=0\) | no | **FAIL** |
| Gate-604 Pati--Salam \(A\) | \(\mathfrak{su}(4)\oplus\mathfrak{su}(2)_L\oplus\mathfrak{su}(2)_R\), dimension 21 | yes, but declared | no; it is a one-form on \(X_{604}=\mathbb R_t\times S^3/T^*\) | no | **FAIL** |
| Gate-731 internal gauge towers | internal components of the same PS adjoint on \(S^3/T^*\) | yes, conditionally in the KK reading | no closed free two-cycle and no magnetic de Rham flux | no; the charged modes are six SU(4) leptoquarks | **FAIL** |
| finite inner fluctuation \(\Delta_{\rm spec}\) | finite/discrete-calculus scalar \((4,1,2)\) | connection-like in finite geometry, but already a local 4D scalar | no continuous internal coordinate or physical two-cycle | representation yes, adjoint-of-smooth-gauge-group no | **FAIL** |
| Gate-749 \(K_{\Delta,5}\) connection | \(\mathfrak{spin}(6)\oplus\mathfrak{spin}(5)\), dimension 25, on a declared 5D interval | yes, on that declared branch | no; one internal dimension is not a two-cycle | no; the connection zero mode is \((1,2,2)\) | **CONDITIONAL PASS FOR HIGGS ONLY; FAIL FOR \(\Delta\)-FLUX** |
| Gate-607/609 line, spin-c and HYM connections | \(U(1)\) coefficient lines on auxiliary K3/plumbing | no particle-gauge identification | mathematical cycles exist only on the chosen resolved auxiliary target; current wall cycles collapse | no; \(U(1)\) adjoint is a singlet | **FAIL** |
| \(E_6/E_8\) lattice and McKay data | root lattices, discriminant glue and coefficient modules | no physical exceptional-gauge connection | auxiliary/collapsed in the current branch | algebraically possible only after promotion | **NEW ARCHITECTURE** |

The ontology distinctions are explicit in the repository:

- the metric bundle introduces no gauge connection or matter
  (canon/FOUNDATION_CONTRACT_v94.md:93), and a principal bundle plus
  independent connection are physical extension data
  (canon/FOUNDATION_CONTRACT_v94.md:105-106);
- Gate 604 declares \(A\) on the four-dimensional base and says it is neither
  Levi--Civita nor metric-generated
  (gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md:23-57,98-108);
- its ALE spin-c connections are explicitly not restrictions of the physical
  Pati--Salam connection, and no extension of \((P_\Delta,A)\) across the wall
  exists
  (same file:157-184,217-229);
- fibre gauge and K3 index completion are different geometric objects, and
  lattice glue does not turn four-dimensional gauge bosons into cycles
  (gates/200-299/I3_BOUNDARY_CHARACTER_GLUE_v94.md:10-15,125-138,204-227).

## 3. Decisive representation algebra

### 3.1 Current Pati--Salam and ambient connections

The physical Pati--Salam adjoint is

\[
 {\rm ad}\,K_\Delta
 =(15,1,1)\oplus(1,3,1)\oplus(1,1,3),
 \qquad 15+3+3=21 .
\]

It contains neither \(\Delta=(4,1,2)\) nor the Higgs
\(\Phi=(1,2,2)\). The repository records the same obstruction for the Higgs
at gates/700-799/HIGGS_INSULATION_AND_BARYON_TRIALITY_GATE_v94.md:133-152.
Changing the spacetime index \(\mu\) to a hypothetical internal index \(m\)
does not change the gauge representation: every component of this connection
remains adjoint-valued.

The larger ambient Cartan algebra fares no better:

\[
 \mathfrak{so}(10,\mathbb C)
 = (15,1)\oplus(1,6)\oplus(6,4),
 \qquad 15+6+24=45 .
\]

There is no spinorial \(4\) or \(\bar4\), hence no \(\Delta\), and there is no
colourless \((1,4)=(1,2,2)\). Choosing a direction in \((6,4)\) breaks colour
(gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md:418-444).
The monolith also states that the \(\mathfrak{so}(6,4)\) Cartan reframing
requires a horizontal distribution equivalent to supplying the missing
compact connection; it relabels rather than removes the input
(paper/sm_from_lorentzian_metrics_standalone_clean.tex:2845-2867).

### 3.2 Gate 749: a real Ward identity, but the wrong carrier and dimension

For

\[
 K_{\Delta,5}=\operatorname{Spin}(6)\times\operatorname{Spin}(5)/\mathbb Z_2,
\]

\[
 {\rm ad}\,K_{\Delta,5}=(15,1)\oplus(1,10).
\]

Under \(\operatorname{Spin}(5)\to\operatorname{Spin}(4)\),
\(10=6\oplus4\), so the broken connection directions give exactly

\[
 A_5^{\rm zero}=(1,4)=(1,2,2).
\]

This is the genuine gauge-Higgs success of Gate 749. Its inhomogeneous
transformation forbids a local mass
(gates/700-799/MINIMAL_SO65_ORBIFOLD_HIGGS_FIREWALL_GATE_v94.md:11-48,163-194).
But the construction is explicitly a branch change, its interval is declared,
and it has only one internal dimension
(same file:11-24,59-64).

Gate 750 confirms that \(\Delta\) is instead independent bulk matter in
\((4,4_5)\). Its exact leptonic rank-one projector is useful, but the
equivariant boundary structure is new data and the kinetic term
\(|D_5\Delta|^2\) produces a positive \(O(g_5^2w^2)\) Higgs Hessian
(gates/700-799/SHARED_ORBIFOLD_HIGGS_SEGRE_PROJECTOR_GATE_v94.md:52-70,100-168,251-290).
Thus \(\Delta\) cannot be relabelled as Gate 749's \(A_5\).

### 3.3 Carrier ladder: \(E_6\) can carry \(\Delta\); \(E_8\) can carry both

The first useful algebraic enlargement for \(\Delta\) is a physical \(E_6\)
connection:

\[
 {\bf78}\downarrow SO(10)\times U(1)_\psi
 ={\bf45}_0\oplus{\bf1}_0\oplus{\bf16}_{-3}
  \oplus\overline{\bf16}_{+3}.
\]

Since

\[
 {\bf16}\downarrow K_\Delta
 =(4,2,1)\oplus(\bar4,1,2),
\]

and the conjugate supplies the opposite orientation, the adjoint \(78\)
contains a \(\Delta\)-like \((4,1,2)\). This is a genuine algebraic opening.
It still contains no Pati--Salam bidoublet \((1,2,2)\): the \(45\) branches as

\[
 (15,1,1)\oplus(1,3,1)\oplus(1,1,3)\oplus(6,2,2),
\]

while the remaining pieces are a singlet and spinors.

Both desired carriers first coexist naturally in an \(E_8\) adjoint:

\[
 {\bf248}\downarrow E_6\times SU(3)
 =({\bf78},{\bf1})\oplus({\bf1},{\bf8})
  \oplus({\bf27},{\bf3})
  \oplus(\overline{\bf27},\overline{\bf3}),
\]

\[
 {\bf27}\downarrow SO(10)
 ={\bf16}\oplus{\bf10}\oplus{\bf1},\qquad
 {\bf10}\downarrow K_\Delta=(6,1,1)\oplus(1,2,2).
\]

The dimension checks are \(78+8+81+81=248\) and \(16+10+1=27\).
The v94 files record these two branchings at
gates/100-199/COUPLING_ANALYSIS_topology_determinant_cc.md:469-472 and
gates/100-199/INPUT3_COLOUR_E8_LOCUS_v94.md:158-164.

This does not close the gate:

1. v94 has an \(E_8\) lattice/glue construction, not a physical \(E_8\)
   principal bundle and Yang--Mills connection;
2. a full \((27,3)\) also brings the colour sextet, singlet, conjugate sector
   and family-triplet multiplicity;
3. a flux in the centralizer of the retained group charges a whole irreducible
   multiplet, not only \(\Delta\) or only the Higgs; and
4. Gate 672 found that no single flat-character datum separates all
   \(10+1\) states from the committed \(16\): every character sector mixes
   required \(16\) states with unwanted partners
   (gates/600-699/R1_SEARCH_GATE_v94.md:26-55,222-268).

Gate 672 tested removal of the complete \(10+1\), whereas a future gauge-Higgs
model would deliberately retain one \((1,2,2)\). It is therefore not a no-go
for every altered \(E_8\) model. It does prove that the required
keep-\(\Delta\), keep-one-Higgs, remove-sextet/singlet projector is not an
already derived one-character consequence. That changed target needs a new
position-dependent bundle/orbifold/index theorem.

## 4. Why the finite and K3 connections cannot be promoted by terminology

The finite inner fluctuation already realizes
\(\Delta_{\rm spec}\) as a complex \(2\times4\) local scalar
(gates/700-799/SCALAR_HIGGS_SPURION_LEDGER_GATE_v94.md:94-103). It has no
continuous coordinate \(m\), no closed two-cycle and no magnetic Chern number
whose value fixes its radial Hessian. Indeed the spectral action explicitly
contains local quadratic terms
(gates/700-799/SPECTRAL_PARTICLE_GRADING_AND_HIGGS_BIRTH_GATE_v94.md:360-380).
Calling it a generalized connection does not supply the residual
\(\partial_m\epsilon\) shift needed to remove the independent four-dimensional
\(\Delta^\dagger\Delta\) counterterm.

Conversely, the K3 line data do have honest integral curvature:

\[
 F_{A_m}=2\pi i\,m\,\omega_{\rm FS}
\]

on the abstract plumbing sphere
(gates/600-699/PLUMBING_COLLAR_BENCHMARK_GATE_v94.md:46-60).
But here the subscript \(m\) denotes line degree, not an internal coordinate
component. The benchmark itself says these are coefficient-line classes and
do not provide a global HYM or matched Wilson-side particle gauge connection
(same file:177-190,253-270). Gate 607's HYM target is a unitary Chern
connection on coefficient lines \(E_a={\cal O}_X(D_a)\), with numerical
representatives and physical overlaps still absent
(gates/600-699/PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md:197-235,290-325).

There is also a representation obstruction independent of ontology:
the adjoint of \(U(1)\) is neutral. An internal component of the same line
connection has \(q=0\), so the gyromagnetic flux term vanishes. A charged
\(\Delta\) mode requires an off-diagonal root of a larger non-Abelian
particle gauge algebra. Supplying that embedding is exactly the missing
\(E_6/E_8\) promotion.

## 5. Ward identity and flux Hessian

For a true connection on \(X^4\times C_2\),

\[
 \delta A_m=\partial_m\epsilon+[A_m,\epsilon].
\]

This is why a standalone microscopic \(A_m^\dagger A_m\) counterterm is not
allowed. Expanding the leading Yang--Mills action around
\(\bar F_{12}=fH\), an off-diagonal root mode of charge
\(q=\alpha(H)\) has the vector Landau spectrum

\[
 m^2_{\ell,\pm}=(2\ell+1)|qgf|\pm2qgf .
\]

The lowest polarization therefore has

\[
 m_{\rm min}^2=-|qgf|.
\]

With the global-group cocharacter condition

\[
 \frac{qg}{2\pi}\int_{C_2}\bar F=qN,\qquad N\in\mathbb Z,
\]

the constant-flux result becomes

\[
 \boxed{m_\Delta^2=-\frac{2\pi|qN|}{A}} .
\]

This is the structural sign mechanism identified conditionally in
gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md:345-365. It works only
because \(A_m\) is a vector polarization; an ordinary charged scalar in a
magnetic field has a positive Landau contribution.

No existing v94 connection supplies the tuple

\[
 (G_{\rm phys},\,P_G\to X^4\times C_2,\,H,\,N,\,A,\,{\cal D}_{\rm quotient}).
\]

In particular, the Pati--Salam connection has no \(C_2\), while the K3 line
connection has no map into the particle cocharacter lattice. The latter
non-identification is not cosmetic: v94 explicitly proves only equality of
ADE type/integral form, not equality of colour roots and exceptional cycles
(gates/400-499/METRIC_FIBRE_Z3_ORBIFOLD_REALIZATION_GATE_v94.md:195-221).

## 6. BPS and stability sign audit

The existing BPS structures do not provide the desired negative sign.

1. The committed ALE gravitational action saturates a topological
   hyper-Kähler bound and is exactly degenerate along the Kähler moduli; it
   does not create a particle-\(\Delta\) Hessian
   (gates/500-599/CAP_KAHLER_STABILISATION_GATE_v94.md:35-49,145-171,209-217).
2. A unitary line-bundle HYM connection is Abelian and minimizes the gauge
   action in its fixed topological class. Its own adjoint fluctuation is
   uncharged and has no \(-2qF\) term.
3. More generally, a stable HYM/BPS particle bundle has nonnegative
   gauge-fixed Hessian modulo zero modes. A negative Landau mode means the
   chosen noncentral flux is an unstable saddle, not a BPS vacuum.

Thus one cannot use the existing BPS label both to claim stability and to
claim a forced tachyon. The conditional flux route instead deliberately uses
an unstable noncentral flux saddle; \(\Delta\) is the instability. Gate 756
states this explicitly and requires the condensed endpoint and higher
invariants to be checked
(gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md:360-365).

The MM route has the opposite sign:

\[
 (D+\Gamma M)^\dagger(D+\Gamma M)=D^\dagger D+M^\dagger M,
\]

so its Pauli block raises every squared eigenvalue and has no intertwiner to
\(\Delta=(4,1,2)\)
(same file:172-233). It cannot be recycled as the particle flux instability.

## 7. Dimension, scale and zero-mode consistency

The flux mechanism requires at least a six-dimensional physical gauge theory.
Gate 604 is four-dimensional; Gate 749 is five-dimensional. The auxiliary K3
has enough mathematical dimensions but is not part of the physical particle
base. The suspended \(S^4/T^*\) is explicitly gravitational orbit bookkeeping,
not an extra physical gauge dimension
(gates/700-799/UNIFIED_GEOMETRIC_COMPLETION_GATE_v94.md:172-205).

The present physical spatial quotient also cannot hide the needed cycle.
Gate 604 fixes \(X_{604}=\mathbb R_t\times S^3/T^*\)
(gates/600-699/BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md:23-35).
Since \(H_1(S^3/T^*;\mathbb Z)=\mathbb Z_3\)
(gates/600-699/PARTIAL_E6_K3_WILSON_CONSTRUCTION_GATE_v94.md:173-180),
Poincare duality and the universal coefficient theorem give
\(H_2=0\) and \(H^2_{\rm dR}=0\). Its torsion class supports flat/discrete
holonomy, not a smooth magnetic two-form with nonzero integral.

If the target is \(|m_\Delta|=w\), the leading formula fixes

\[
 A=\frac{2\pi|qN|}{w^2}.
\]

For the v94 comparison value \(w=5.61\times10^9\,{\rm GeV}\) and
\(|qN|=1\),

\[
 A\simeq1.996\times10^{-19}\,{\rm GeV}^{-2},\qquad
 A^{-1/2}\simeq2.24\times10^9\,{\rm GeV}.
\]

Therefore the activation mode is generically at the compactification/KK
scale, not parametrically isolated from the tower. This is not an
inconsistency, but it means a four-dimensional one-field potential is not
licensed without a full spectral gap and mode census. Choosing \(A\) from the
desired \(w\) would also merely relocate the fit unless the geometry
dynamically fixes \(A\).

For primitive flux one might hope for one copy, but the actual multiplicity
depends on the genus, cocharacter, root orbit and quotient/index problem.
An \(E_6\) centralizer flux charges the whole \(16\), so it activates both PS
pieces, not only \(\Delta\). An \(E_8\) centralizer flux charges whole
\(27\)-sectors, including \(16+10+1\). No existing projector proves:

\[
 \ker {\cal O}_{\rm flux}=(4,1,2)
\]

with all \((4,2,1)\), sextet, singlet, conjugate and higher Landau/KK partners
gapped. Gate 750's rank-one matter projector cannot be imported without a new
two-dimensional bundle lift and boundary/quotient theorem.

## 8. Counterterm and anomaly consequence

For the current local scalar, the neutral invariant
\(r=\Delta^\dagger\Delta\) is allowed, so the finite renormalized mass remains
independent data; this is the canonical Gate-753 conclusion
(canon/FOUNDATION_CONTRACT_v94.md:194). A genuine smooth higher-dimensional
connection would remove that standalone counterterm, but only inside the full
higher-dimensional Ward-preserving theory. It is not enough to rename
\(\Delta_{\rm EFT}\) as \(A_m\).

Promoting \(E_6\) or \(E_8\) also changes the quotient, cocharacter lattice,
bulk matter, endpoint spectra and possible Chern--Simons/inflow terms.
Gate-750/755 particle-triality and localized-anomaly results were proved for a
different five-dimensional spectrum and domain. They do not certify the new
six-dimensional flux model. A new equivariant anomaly/eta and triality audit
is mandatory after the flux and zero-mode projector are fixed.

## 9. Final adjudication

\[
\boxed{\text{No connection already present in v94 passes the }\Delta
\text{-as-}A_m\text{ flux test.}}
\]

More finely:

- **Current Pati--Salam connection:** genuine particle connection, hard
  **FAIL** by dimension, topology and adjoint representation.
- **Gate-749 connection:** genuine higher-dimensional Ward identity,
  **CONDITIONAL PASS for the Higgs only**, hard **FAIL** for the two-cycle
  \(\Delta\)-flux target.
- **K3/ALE HYM and spin-c connections:** mathematical flux templates,
  hard **FAIL** by ontology, representation and BPS sign.
- **MM/Levi--Civita/spin connections:** hard **FAIL** because they are
  gravitational; MM additionally has the wrong positive square.
- **Physical \(E_6\) enlargement:** **conditional \(\Delta\)-carrier pass**,
  but no Higgs bidoublet, no physical bundle/cycle/flux/projector, and hence
  new architecture.
- **Physical \(E_8\) enlargement:** **conditional joint carrier pass** through
  a full \((27,3)\), but it is a still larger new architecture with unresolved
  sextet/singlet/conjugate projection and anomaly/endpoint obligations.

The smallest honest successor certificate must exhibit, in one construction:

1. a physical \(E_6\) or \(E_8\) principal bundle over a derived
   \(X^4\times C_2\);
2. a noncollapsed, action-stabilized \(C_2\) and its area;
3. an integral cocharacter \(H\) and primitive flux \(N\);
4. the exact adjoint branching and a mode/index calculation yielding exactly
   the desired \(\Delta\) sector;
5. the higher-dimensional Ward identity with regulator and quotient;
6. the full Hessian, including curvature and higher-derivative corrections;
7. a stable condensed PS-to-SM endpoint; and
8. the new localized anomaly, eta/inflow and particle-triality certificate.

Until those are supplied, the flux mechanism is a principled successor idea,
not a result already latent in an existing v94 connection.

## Machine-readable result

    {
      "gate": "757B",
      "current_v94_pass": false,
      "physical_PS_connection_exists": true,
      "physical_PS_connection_higher_dimensional": false,
      "PS_adjoint_contains_Delta": false,
      "gate749_has_exact_A5_shift_Ward_identity": true,
      "gate749_internal_dimension": 1,
      "gate749_A5_representation": "(1,2,2)",
      "gate749_Delta_is_connection_component": false,
      "K3_line_flux_is_particle_gauge_flux": false,
      "MM_connection_is_particle_internal_gauge": false,
      "MM_activation_sign": "positive_square",
      "E6_adjoint_contains_Delta_like_16": true,
      "E6_adjoint_contains_PS_bidoublet": false,
      "E8_adjoint_contains_joint_27_carrier": true,
      "E6_or_E8_physical_connection_present_in_v94": false,
      "exact_flux_zero_mode_projector_present": false,
      "BPS_existing_route_has_negative_particle_Hessian": false,
      "verdict": "FAIL_CURRENT; CONDITIONAL_ONLY_AFTER_NEW_6D_PARTICLE_GAUGE_ARCHITECTURE"
    }
