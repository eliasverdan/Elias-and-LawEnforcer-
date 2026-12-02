# Physical tree photon and colour normalization in the fixed selected S2

8 September 2026. New bounded derivation for the next physical-calibration pass. No Card, generator package, action parameter, domain, old artifact, canon or monolith is changed. No experimental input is used in this note.

**Result [THM, selected tree action and generic stationary symmetry pattern].** For constant positive b, the massless photon and diagonal colour zero modes have

\[
 \boxed{e^{-2}=\frac{17}{3}b,\qquad g_s^{-2}=2b,\qquad
        \frac{\alpha_s}{\alpha_{\rm em}}=\frac{17}{6}.} \tag{1}
\]

Here D=d+i q e A_can for a field of physical electric charge q, and the colour generators have the conventional 2 tr_3(t_a t_b)=delta_ab normalization. The result is independent of L0, of the generic Wilson angle w=cos(theta), and of the 312 fermionic coefficient coordinates c. It is a zero-momentum tree coupling normalization. Full running, finite loop matching and comparison with observed couplings at a common scale remain separate work.

## 1. Immutable normalization and source map

The operational inputs are the [compact model](../canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md), [frozen Card](GATE761A_SYNTHETIC_VALIDATION_CARD.json), [frozen generator package](GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json) and [actual gauge assembly](GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py). The checker verifies both immutable hashes against the compact reference.

The following anchors specify the actual calculation rather than a group-theory guess:

| Source | Content used |
|---|---|
| `canon/CLASSICAL_REFERENCE_MODEL_2026-09-08.md:34,58,63,91` | s=1; lengths L0 b/4,L0 b; decoded physical gauge densities; sigma B_g; Lorentzian action -<F,F>/(4g5²) |
| `audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json:18` | SU2 form 2 tr_2, SU4 form 2 tr_4, X_PS=diag(1,1,1,-3)/6, exact norm 2/3; Spin5 form -tr_5 |
| `audits/GATE761B_NOFIT_GENERATOR_COORDINATE_PACKAGE.json:40` | Common weak embedding (1,1); Y=T_R3+X; fractional physical charges distinct from integer quotient labels 6X,6Y |
| `audits/GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py:62,121,203` | Explicit SO5 matrices; actual common junction columns; actual short and long density arrays |
| `audits/GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py:390` | Octet transfer uses density_s=SU4/ell_s and density_l=SU3c/ell_l in the same common octet coordinate; diagonal column is (1,1) |
| `audits/GATE761B_FULL_CARD_WILSON_GAUGE_ASSEMBLY.py:504` | Direct hypercharge readout from all four bulk contributions and zero tangential terms |
| `audits/INTERACTING_DOMAIN_RESIDUE_2026-09-07.py:102` | Physical colour sigma form from the actual normal Card block; its kernel is the common diagonal |

The package does not print a separate SU3 trace row. Its normalization in the selected construction is fixed by the assembled octet identity in the same common coordinates as the short SU4 generators, with identity embedding. For t_a embedded as diag(t_a,0), 2 tr_4(t_a t_b)=2 tr_3(t_a t_b); the embedding index is one. Introducing a different independent long SU3 Gram would change this selected octet assembly and hence be new physical matching data, not a passive relabeling.

All six serialized edge gauge coefficients are one. Their coordinate means ell_reference/g5², so g5,s^-2=4/L0 and g5,l^-2=1/L0. For each factor,

\[
 \ell_s g_{5,s}^{-2}=b,\qquad\ell_l g_{5,l}^{-2}=b. \tag{2}
\]

Every independent tangential endpoint/junction gauge kinetic coefficient is zero. The old normal blocks have been converted to the current physical sigma metric. They cannot be appended as extra photon boundary kinetics. The physical sigma is retained in every kernel statement below.

## 2. Photon generator and its exact norm

In the physical fractional charge convention,

\[
 Q=T_L^3+Y=T_L^3+T_R^3+X. \tag{3}
\]

This gives ordinary electric charges on the specified short and long quark/lepton representations; integer 6X and 6Y label the faithful quotient and do not multiply the physical photon generator by six.

The short factors are orthogonal. Their Gram contributions are 1 from SU2L, 1 from SU2R, and 2/3 from X_PS inside SU4. Thus

\[
 \langle Q_s,Q_s\rangle_s=8/3. \tag{4}
\]

For the actual unit-Gram long matrices, using M_ab=E_ab-E_ba,

\[
 e_{L3}=(M_{12}+M_{34})/2,\quad
 e_{R3}=(M_{12}-M_{34})/2,\quad
 e_{L3}+e_{R3}=M_{12}. \tag{5}
\]

Each e_L3,e_R3 has norm one under -tr_5; they are orthogonal. Their sum has norm two. The long fractional X direction has the independently supplied unit coefficient in the actual array, so

\[
 \langle Q_l,Q_l\rangle_l=2+1=3. \tag{6}
\]

Crucially [M12,M45]=0. The frozen Wilson transport exp(theta M45) therefore leaves Q_l exactly invariant at every theta. In the native 18-vector array this is the equality

\[
 j(\theta)(0,0,1,1)^T=j(0)(0,0,1,1)^T. \tag{7}
\]

This proves the angle independence; it is not an approximate small-angle mixing formula. The actual matrix check samples (7) as a transcription control in addition to the exact commutator proof.

For the connection A_mu=a_mu Q, covariant internal derivative and all internal conormal curvatures vanish. At the sigma junction, the paired Q lies in the diagonal kernel B_g jQ=0. All geometric endpoint values permit Q. Thus this is a true zero-stiffness physical gauge mode, with no sigma mass/kinetic contribution to its transverse photon component. Integrating (2), (4), (6) gives

\[
 S_\gamma=-\frac14\int\sqrt{-g}\,\frac{17b}{3} f_{\mu\nu}f^{\mu\nu}.
 \tag{8}
\]

Set a_mu=e A_mu,can to normalize the coefficient to one. Equation (1) follows. The four-dimensional Yang–Mills kinetic contraction is Weyl-invariant, so switching between constant-b Jordan and Einstein base metrics does not change this dimensionless result.

For comparison only, the enhanced/unbroken kinetic reference has

\[
 g_2^{-2}=2b,\qquad g_Y^{-2}=b(1+2/3+1+1)=11b/3,
 \qquad e^{-2}=g_2^{-2}+g_Y^{-2}. \tag{9}
\]

At generic Wilson angle, the massive W/Z wavefunctions need not be constant. Equation (9) does not itself supply their measured pole residues, Fermi coupling or precision electroweak mixing angle. The exact photon norm (8) does not depend on making that identification. At enhancement, the generator Q still has this norm but extra massless electroweak modes appear; identifying a unique isolated low-energy photon requires the generic broken symmetry pattern.

## 3. Diagonal colour norm and natural row

Take the same physical colour connection a_mu=a_mu^a t_a on both edges, constant in the graph coordinate. The existing Wilson holonomy lies in the commuting weak factor. The faithful junction identifies the colour generators without a Dynkin-index rescaling. The actual density and common-column calculation therefore gives

\[
 S_c=-\frac14\int\sqrt{-g}\,2b\,F_{\mu\nu}^a(a)F^{a\mu\nu}(a).
 \tag{10}
\]

The physical sigma form computed from the loaded colour normal matrix is

\[
 B_{g,c}=\frac{400}{107}
 \begin{pmatrix}1&-1\\-1&1\end{pmatrix}\otimes I_8,
 \quad B_{g,c}(1,1)^T=0. \tag{11}
\]

Hence the internal conormal and sigma natural row really vanish on the zero mode. No artificial hard continuity replaces sigma for the massive modes. Canonical normalization a=g_s A_can gives g_s^-2=2b. The non-Abelian cubic and quartic terms in F(a) then carry the same g_s and g_s², as required by the original connection action. There is no factor of two left over from using tr(F²) instead of the package's <F,F>=2 tr(F²).

## 4. Why c and profiles cannot retune these tree charges

The c fields change the positive boundary fermion matrices K_v, bridge maps and mass eigenstates. They do not occur in the supplied bulk gauge densities. They are gauge singlets in their support frame; their dressed insertions preserve the actual electromagnetic/colour covariance. They therefore cannot alter (8) or (10) at tree level.

This conclusion also holds for the coupling extracted from a normalized fermion vertex. If a graph mass eigenmode has electric charge q, the constant photon generator acts on the whole mode as q. Its coupling to a_mu is q a_mu times the same bulk-plus-boundary norm that multiplies its four-dimensional kinetic term,

\[
 \|\psi\|_{\rm phys}^2
 =\sum_e\ell_e\int|\psi_e|^2dr
       +\sum_v x_v^\dagger K_v x_v. \tag{12}
\]

Canonical normalization sets (12) to one, leaving vertex qe, independently of profile localization and K_v. In a colour multiplet the analogous generator factors out of the invariant norm and yields g_s t_a. Deleting boundary currents would spoil this equality; retaining them proves it. Heavy mode exchange can produce higher-momentum contact/form-factor corrections but does not change this massless tree pole normalization.

A constant b can rescale both couplings together. A base-dependent b introduces radion interactions and a spacetime-dependent gauge coefficient; it is not a single observed vacuum coupling. An arbitrary proposed b value must separately satisfy the full stationary radius/field equations. The selected reference itself has b=1. Changing L0 cancels out of (2); it changes massive thresholds and physical length units, but not the bare tree values.

## 5. Calibration consequence and exact scope

At the actual b=1 reference, numerical evaluations of the exact formulas are

\[
 e=\sqrt{3/17}=0.4200840252084,\quad
 g_s=1/\sqrt2=0.7071067811865,
\]
\[
 \alpha_{\rm em}^{-1}=68\pi/3=71.20943348137,\qquad
 \alpha_s=1/(8\pi)=0.03978873577297. \tag{13}
\]

These are selected tree model outputs, not an empirical fit. If one conditionally calibrates an arbitrary constant b to a same-definition electromagnetic input alpha_E, the required value and holdout are

\[
 b_E=\frac{3}{68\pi\alpha_E},\qquad
 \alpha_{s,\rm tree}=\frac{17}{6}\alpha_E. \tag{14}
\]

Colour calibration instead requires b_s=1/(8 pi alpha_s). Simultaneous tree calibration is possible only if the two data satisfy the ratio 17/6. No value of L0, generic w, or c removes a mismatch at that approximation. A common rescaling alpha of all gauge terms, if explicitly newly selected, would merely replace b by alpha b and also leave the ratio unchanged.

[COND] A physical comparison must register units, scale and renormalization convention. An electromagnetic Thomson-limit value and an MSbar alpha_s(MZ) are not a same-scale pair; using their ratio without a running/matching map is not a full quantum exclusion. The local action does not yet provide the required all-sector renormalization and finite thresholds. Tree disagreement demonstrates failure of the specified tree-identification approximation. Quantum corrections could change it, but their size and finite matching data must be calculated or supplied, not described as an automatic repair.

A falsifiable quantum-matching target follows without pretending to compute it. Write inverse-coupling shifts in a common convention as

\[
 e_{obs}^{-2}=17b/3+\Delta_E,\qquad
 g_{s,obs}^{-2}=2b+\Delta_s.
\]

Eliminating b fixes the required nonuniversal correction combination

\[
 \boxed{\Delta_s-\frac{6}{17}\Delta_E
   =g_{s,obs}^{-2}-\frac{6}{17}e_{obs}^{-2}.} \tag{15}
\]

This quantity cannot be tuned by the common tree normalization. It is a quantitative target for a future full common-domain threshold calculation, not a claim that an allowed microscopic completion supplies it.

## 6. Evidence and reproducibility

[Checker](PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08_CHECKS.py); [result](PHYSICAL_GAUGE_NORMALIZATION_NEXT_2026-09-08_RESULT.json). Eighteen controls pass: fourteen exact/serialized normalization and kernel checks, three floating-point actual-Wilson-column checks, and one floating-point actual hypercharge readout. The exact matrix commutator is the all-angle proof; sampled angles only verify transcription. The script reads the frozen Card and generator package and imports the actual assembly without running its historical main or changing its outputs.

Successful runtime: Python 3.11 at `<home>/AppData/Local/Microsoft/WindowsApps/PythonSoftwareFoundation.Python.3.11_qbz5n2kfra8p0/python.exe`, with SymPy 1.14.0 and installed NumPy. No current experimental data or numerical fitting is included. All independent field/action inputs are preserved. The new calculable quantity is the exact physical tree charge normalization and its parameter-independent holdout relation; the next obstruction is common-convention quantum matching and a stationary physical vacuum.
