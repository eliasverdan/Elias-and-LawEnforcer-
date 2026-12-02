# B -- boundary lens (BRIEF3 Q3): is the wall a boundary, and what is on the other side? (2026-09-23)

STATUS: COMPLETE (robustness re-run of the chi_- doublet number in the Appendix: stable to 3 digits).
Scripts and outputs: `scratchpad\missing\stage3\` (b1_J_compat, b2_halfspace_exact, b3_cone_boundary, b4_fem_mixed,
b4b_fem_chiminus_recheck, b5_cell_vacuum, b6_lorentz_aps_junction, b7_separability_lock; each has `_output.txt`).
Literature texts extracted to `stage3\lit\` (CC 1008.3980, Iochum-Levy 1001.3927). Nothing written to the repository.
Labels: [E] established in the corpus or a verified reference; [C] computed here (script named); [I] inference; [S] speculation.

## 1. Headline

1. **The author's hunch is right in one precise sense, and it is computable.** The bulk spectral action is Schur-convex
   in the finite spectrum, so the interior (spread) wins. The spacetime-boundary part of the same spectral action is
   Schur-CONCAVE, so the extreme point (rank one, the SM) wins.
   - Per active eigenvalue pair (+-lam) the exact half-space boundary heat trace is (4 pi t)^{-3/2} * 2 (1 - e^{-t lam^2}).
   - For the heat-kernel cutoff this is literally a constant minus the bulk-type term: "the other side of the wall is
     1 minus the wall".
   - The constant is an edge (Jackiw-Rebbi / domain-wall) zero mode, one per heavy pair. So the boundary action counts
     the RANK of the active mass matrix. [C: b2 (checked against first-order shooting to 1e-6), b3]
2. **Which finite fields feel the boundary is fixed by the real structure J, not chosen.** The boundary chirality
   chi = chi_M (x) chi_F must commute with J (KO-dim 6) for J to preserve dom D. That happens exactly when the Majorana
   block of D_F enters the Robin endomorphism S (is "active").
   - In the gamma5 frame the allowed chi_F are 1 and chi_-, where chi_- is reading A's Krein form, i.e. the finite Wick
     rotation.
   - Chamseddine-Connes' published boundary condition (arXiv:1008.3980) has no Higgs or Majorana field in S. With the
     explicit J it ANTIcommutes with J. Their paper, as read, contains no discussion of J-compatibility. [E for CC's
     formulas; C for the J statement: b1]
3. **With chi_F = chi_- (J-compatible) the boundary supplies both missing signs from one structure.** This is the Q1
   connection the author suspected: in the boundary picture the Majorana-shape sign, the doublet-splitting sign and the
   finite Krein form are one datum.
   - Majorana shape: the boundary quartic is -(1/2) Tr D_F^4 * t^{1/2}, cone shape (-1, 4, -4), the Li sign. The exact
     boundary functional prefers rank one at fixed norm for every decreasing cutoff: 3 cutoffs, 12 comparisons.
   - Doublets at the nu_R vacuum: the up-type doublet mass^2 contribution is -0.11, -0.87, -3.2 at t M^2 = 0.3, 1, 3.
     The down-type doublet gets exactly 0.
   - The bulk gauge kinetic term (bulk a4) is untouched.
   [C: b3, b4 (FEM of ||D psi||^2, validated to 1e-4)]
4. **But it does not select the vacuum, for two independent reasons.**
   - (i) Area versus volume. The boundary beats the bulk only in regions with Vol/Area < ~0.9/Lambda (heat kernel;
     a slab of width < sqrt(pi)/Lambda).
   - (ii) A separability lock, NEW. On the composite cone the Majorana spectrum is {s1^2, s1 s2, s1 s2, s2^2}
     (s = singular values of X). So ANY single trace sum_j v(lam_j^2) breaks the symmetry only with its global minimum
     on the maximally spread ray, 4.000 times deeper than on the rank-one ray. This holds for bulk or boundary, either
     sign structure, any cutoff and any uniform Majorana-sector weight.
   - A scan confirms it: in boundary-dominated cells the vacuum is symmetric (M = 0); in bulk-dominated cells it is
     spread.
   - So the boundary flips the SIGN of the purity term but cannot supply the positive double trace (norm constraint)
     that Li's regime needs. The missing ingredient is non-separability, not a sign. [C: b5, b7]
5. **The junction sign W_R = -1/W_L is a Darboux-chart identity. It is not the Krein R-sector flip.**
   - I reproduced the audit's closed form W_L from a first-order edge system. -1/W_L is the same Lagrangian line in the
     swapped chart (psi_R, -psi_L).
   - Its sector pattern is the 4D chirality of the written slot, gamma_F = (+,-,-,+), not chi_- = (+,-,+,-).
     gamma_F is odd on the Majorana block (w_pR + w_aR = 0), so it cannot sign a Majorana potential.
   - The boundary trace of any +-pair is invariant under chi -> -chi. The induced boundary potential of an R-sector
     Majorana mass is therefore chirality-blind: the concave 2B(M^2).
   - The v1 zeros were tachyons from mixing charts and were rightly removed. Active-bag edge modes are massless
     (D^2 >= 0), never tachyonic. [C: b6; E: GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md]
6. **The signature side does not hide the Majorana wall.**
   - The Majorana block commutes with chi_-, so D_L^2 = D_E^2 exactly on the pure-Majorana cone. The wall is
     signature-blind.
   - The Krein square D_L^2 flips only the Dirac sector: both doublets' quadratic term (+16 -> -16) and the portal
     (+8 -> -8: up lighter). But D_L^2 is not positive (complex eigenvalues, min Re -5.3), so there is no positive
     Lorentzian trace (S3-LOR stands).
   - The base Wick rotation (6,4) -> (9,1) reflects the 3 shifts: an odd Pin element. chi_- is the Pin lift of R_n,
     which reflects 4 directions (shifts + conformal mode): an even element. The finite Wick rotation is not the
     signature jump.
   - The monolith's (9,1)/SO(9,1) Euclidean side contains no PS at all. The corpus's spectral action lives on the
     observer-polarised (10,0) side. [C: b6; E: monolith l.12366-12400, l.21373-21395]
7. **APS eta/h are shape-blind where it matters.**
   - eta(A+) = eta(D_3) * tr gamma_F. This is independent of the finite shape, and 0 for PS because tr gamma_F = 0.
   - h = dim ker D_3 x dim ker D_F. This is rank-dependent, but vanishes on positive-curvature boundaries (S^3, S^3/T*).
   - Both enter the index or phase, not the potential. Dead as a vacuum selector. [C: b6]
8. **The four senses of "the wall and the boundary are the same thing":**
   - Field space: TRUE. Rank one is the boundary stratum, and boundary traces are Schur-concave.
   - Spacetime: TRUE as a mechanism, but area-suppressed.
   - Signature: FALSE for the Majorana wall.
   - Scale: no precise identification found. The only quantitative overlap is that boundary effects are O(1) only in
     cutoff-size regions.
9. **Most promising boundary mechanism.** A J-compatible chiral (chi_M (x) chi_-) boundary on an INTERNAL interval of
   width ~1/Lambda: a fifth-dimension / orbifold / domain-wall setting. There the edge-mode counting is O(1) against the
   bulk.
   - The corpus has had exactly such a setting: the Gate 761B interval-graph model, with a5, junction boundary states
     and Wilson lines.
   - Decisive calculation: the exact spectral action of M4 x [0, L] x F with chi_M (x) chi_- ends, with the gauge sector
     included. Test:
     - (a) the boundary gauge form factor (no boundary ghost);
     - (b) whether the interval/Wilson-line modulus supplies the missing non-separable term;
     - (c) a rank-one global minimum.
   - The cheap first step is the second point of section 3.

## 2. Findings

### B1. Literature: the NCG boundary condition, its involution chi, and which finite traces appear

**B1-1 [E, high] Chamseddine-Connes boundary spectral action.** References:
- A. H. Chamseddine and A. Connes, "Quantum gravity boundary terms from spectral action of noncommutative space", PRL 99
  (2007) 071302, arXiv:0705.1786 (abstract seen).
- A. H. Chamseddine and A. Connes, "Noncommutative geometric spaces with boundary: spectral action", J. Geom. Phys. 61
  (2011) 317-332, arXiv:1008.3980. Full text extracted, `stage3\lit\cc_1008.3980.txt`.

What the 2011 paper does:
- **Boundary condition.** Pi_- psi|dM = 0 with Pi_- = (1 - chi)/2, "consistent with the hermiticity of the Dirac
  operator" (eqs. 19-21).
- **chi.** chi = -(sqrt h/3!) eps^{abc} gamma_a gamma_b gamma_c, with gamma5 = chi gamma_n, chi^2 = 1, {chi, gamma_n} = 0,
  [chi, gamma_a] = 0, {chi, gamma5} = 0 (eqs. 13-15). This is the tangential volume element, i.e. i gamma_n gamma5 up to
  sign.
- **Second-order condition.** Pi_+ (grad_n + S) Pi_+ psi = 0 with S = Pi_+ (gamma_n Phi - (1/2) gamma_n gamma_a
  grad_a chi) Pi_+, where D = gamma^mu grad_mu - Phi (eqs. 33-34).
- **Frame.** For the product with F they insist on D = D_M (x) gamma_F + 1 (x) D_F: "only the latter choice has
  conceptual meaning since gamma5 no longer anticommutes with D_M when dM != 0", with J = J_M gamma5 (x) J_F (sec. 5).
- **Finite part of chi.** chi acts trivially on the finite space. This is visible from "S = Pi_+(-K/2)": "the reason for
  the vanishing of all Higgs and vector terms from the S is the relation Pi_+ gamma_n Pi_+ = 0" (eq. 84).

Boundary terms as printed:
- Their a_1 (t^{-3/2}) = 0.
- Their a_3 (t^{-1/2}) contains only K^2 - 2 K_ab K^ab. The term Tr(96 chi E) = 0, so there is no finite field.
- a_2 carries the boundary -K Tr 1.
- a_4 carries 120 K Tr(H^dag H)/360, i.e. (1/3) K (a|phi|^2 + c/2) with c = tr|k_nuR|^2 (eqs. 94, 106-107).

**Extract for this stage:** the finite fields enter the CC boundary only through the extrinsic curvature times a
quadratic single trace. This is shape-blind: on the cone Tr D_F^2 is the norm. No half-integer coefficient beyond a_3
is computed there.

**B1-2 [E, high] Heat-kernel and chiral-bag references.**
- T. Branson and P. Gilkey, Comm. PDE 15 (1990) 245. Seen as ref. [7] of Iochum-Levy; the source of CC's a_k.
- Branson, Gilkey, Kirsten, Vassilevich, "Heat kernel asymptotics with mixed boundary conditions", Nucl. Phys. B 563
  (1999) 603, hep-th/9906144 (abstract: they compute a_5 for mixed boundary conditions).
- Beneventano, Gilkey, Kirsten, Santangelo, "Strong ellipticity and spectral properties of chiral bag boundary
  conditions", J. Phys. A 36 (2003) no. 45, hep-th/0306156 (abstract: chiral bag conditions are strongly elliptic in
  even dimension).
- Gilkey and Kirsten, "Stability theorems for chiral bag boundary conditions", Lett. Math. Phys. 73 (2005) 147,
  math/0510152 (theta-independent pieces of the heat traces).
- B. Iochum and C. Levy, "Spectral triples and manifolds with boundary", J. Funct. Anal. (2011), arXiv:1001.3927. Text
  extracted. Sec. 4.2 defines the chiral boundary operator. Sec. 5.2: J chi = eps' chi J with eps' = +1 when d/2 is even,
  "if d/2 is even then JS = SJ", so for the commutative 4D triple J preserves the chiral-bag domain.
- B. Iochum, C. Levy and D. Vassilevich, "Spectral action for torsion with and without boundaries", CMP 310 (2012) 367,
  arXiv:1008.3630 (abstract: chiral bag with parameter theta; theta = 0 is a critical point of the action at all orders).

**Not found:** any NCG paper treating the J-compatibility of the boundary condition for an almost-commutative product,
or a chiral bag whose finite part is gamma_F or a Krein operator. Searched: CC 2007/2011, IL, ILV. [UNVERIFIED that none
exists]

**B1-3 [C, high] The J-compatibility table (b1_J_compat.py).**
- Setting: explicit Hermitian Euclidean gammas; J_M = C o K with J_M^2 = -1 and J_M gamma^mu = -gamma^mu J_M; the
  finite space of stage 2 (P1's 32-dim CCvS PS D_E, J_F = particle-antiparticle swap o K); chi = chi_M (x) chi_F with
  chi_M = i gamma^n gamma5.
- Checks: J_M^2 = -1; J_M chi_M = chi_M J_M (matches IL sec 5.2); J_F D_F = D_F J_F; J_F gamma_F = -gamma_F J_F;
  D_F odd.

| finite part chi_F (gamma5 frame) | same BC in CC frame | J | active part of D_F (mass term anticommutes with chi, enters S) |
|---|---|---|---|
| 1 | gamma_F | commutes | Dirac AND Majorana |
| chi_- (reading A's Krein form) | chi_+ | commutes | Majorana only |
| gamma_F | 1 (CC's published choice) | ANTIcommutes | none |
| chi_+ | chi_- | ANTIcommutes | Dirac only |

- The frame map U = P_+ (x) 1 + P_- (x) gamma_F sends one column to the other; this is verified.
- Every chi_M (x) chi_F anticommutes with the boundary symbol, which gives hermiticity. All four commute with the PS
  gauge action (they are sector projections).
- **Frame-free statement: J preserves dom D if and only if the Majorana block is active.**

Consequences:
- CC's condition breaks the real structure at the boundary: J maps Pi_- onto Pi_+.
- [I] Real-structure-preserving boundaries are forced to feel the Majorana condensate. Among them, chi_- is the one that
  leaves the Dirac/Higgs block inert.
- [C, b1] Every allowed chi anticommutes with the total grading Gamma, which is unavoidable. The physical H^+ of KO-6 has
  no local elliptic boundary condition of its own; this is the standard Weyl-fermion boundary problem that the corpus's
  Gate 761B Darboux pairs address.

### B2. The finite traces in the boundary coefficients; the lock

**B2-1 [C, high] Exact boundary heat trace for constant fields and a flat boundary (b2_halfspace_exact.py).**
- For an active eigenvalue pair (+-lam) the per-area boundary trace is (4 pi t)^{-3/2} * 2 (1 - e^{-t lam^2}); for an
  inert pair it is 0 at all orders.
- Derivation: the second-order condition is Dirichlet on Pi_- and Robin psi' = S psi on Pi_+, with S = the active part
  of D_F (CC eq. 34). Then use the textbook half-line Robin trace.
- Independent check: shooting on the FIRST-ORDER operator i sigma_x d_x + lam sigma_y on [0, 14], with only
  Pi_- psi = 0 at each end imposed. Agreement to 6 digits for lam = +-0.8, +-1.5, 0, t = 0.25 ... 1.2, and for pairs.
- The t-expansion is (4 pi t)^{-3/2} [ t Tr D_F^2 - (t^2/2) Tr D_F^4 + ... ]:
  - a positive boundary mass (it reproduces CC's a_3 192 S^2 term when S contains D_F);
  - a NEGATIVE boundary quartic.
- Physical content: for lam < 0 the Pi_+ Robin parameter is negative, giving an edge zero mode (found: 2 zero eigenvalues
  on [0, 20]). So each active heavy pair binds one massless boundary fermion. This is the Jackiw-Rebbi/Kaplan
  domain-wall mechanism: D. B. Kaplan, PLB 288 (1992) 342, hep-lat/9206013 (abstract seen: "massless states arise as
  zero modes bound to the mass defect").
- The "1" is the edge-mode count; the "-e^{-t lam^2}" is a mirror image of the bulk term.

**B2-2 [C, high] Boundary shapes on the cone and at the portal (b3_cone_boundary.py).** Consistency checks first
reproduce:
- the single-trace cone shape Tr D_F^4 = 2(1,-4,4);
- P1's portal: up 8, down 0.

Then:
- **Cone.** The boundary quartic (t^{1/2}) is -(1/2) Tr D_F^4, shape (-1, 4, -4): eta > 0, the Li sign.
- **Exact functionals.** Per eigenvalue m = lam^2/Lambda^2:

  | term | per-eigenvalue function | curvature |
  |---|---|---|
  | bulk | G(m) = int u F(u+m) du | G'' = F >= 0: convex |
  | boundary | B(m) = Gamma(3/2)^{-1} int u^{1/2} [F(u) - F(u+m)] du | B'' = (1/sqrt pi) int u^{-1/2} F'(u+m) du <= 0 for every DECREASING F: concave |

  Rank one minus spread at equal Tr D_F^2, for heat, Gaussian and smooth-step cutoffs, with M_tot = 0.05, 0.5, 2 and 4
  spread comparisons each:
  - bulk Delta > 0 always (the wall reproduced);
  - boundary Delta < 0 always (rank one preferred).
- **Portal, all-active (chi_F = 1).** At the nu_R vacuum the boundary gives both doublets POSITIVE mass^2, with the
  up-type LIGHTER:
  - up - down = -0.040, -0.885, -3.58 (heat kernel, Majorana scale 0.1, 0.5, 1.5);
  - the same signs for the other cutoffs;
  - the bulk gives the opposite: up heavier by the same magnitudes for the heat kernel. That is the f0 lock.
- **Bulk gauge kinetic term untouched.** Boundary terms are integrals over dM. At a4 the boundary has no F^2 (dimension 3
  integrand; CC eq. 107). Boundary F_ab^2 first appears at a_5 (1/Lambda). [E + I]

**B2-3 [C, high] Mixed chirality chi_F = chi_- (Majorana active, Dirac inert): the doublet split (b4_fem_mixed.py).**
- Method: P1 finite elements of the FORM ||D psi||^2 on {Pi_- psi(0) = 0, Pi'_- psi(L) = 0}. No second-order boundary
  condition is used. Boundary trace per end = Tr(L) - Tr(2L)/2.
- Validation:
  - an active pair reproduces 1 - e^{-t lam^2} to 1e-4;
  - an inert pair gives 0;
  - all-active nu block: up coefficient 0.444, 0.736, 0.303 against analytic 2t e^{-t} = 0.445, 0.736, 0.299; down 2t
    (0.6, 2.0, 5.98).
- **Result at the nu_R vacuum (M = 1).** Boundary doublet mass^2 coefficient (per end, reduced spinor), at
  t = 0.3, 1, 3:

  | chi_F | up-type | down-type |
  |---|---|---|
  | chi_- | -0.114, -0.867, -3.21 | exactly 0 |
  | gamma_F (CC-type) | 0 | 0 |

- So the J-compatible Krein chirality gives:
  - a Li-sign Majorana shape: on the pure-Majorana cone chi_- is all-active;
  - a boundary term that makes the up-type (nu_R-coupled) doublet lighter, indeed destabilising it, while leaving the
    down-type doublet alone;
  - a U(1)_em-neutral direction phi_u^0.
- This is M1(b)'s sign, together with M1(a)'s, from one boundary structure. The robustness re-run is in B2-4 below.

**B2-4 [C, high] Does the boundary escape the lock? Yes at fixed norm; no at the vacuum.**

(a) **R1-12 escape.**
- R1-12 ties rank-one preference to a negative bulk gauge form factor. The boundary's rank-one preference needs only
  F' <= 0 (any ordinary cutoff), and the bulk form factor is unchanged. So the boundary is outside R1-12.
- Whether a boundary analogue of the lock exists (a negative tangential gauge form factor on dM) was NOT computed.
  [I, med] I expect it to be positive: the concavity comes from massless edge fermions, whose 3D vacuum polarisation is
  positive by unitarity. This is the first open check.

(b) **Area/volume (b5, analytic for the heat kernel).**
- Bulk plus boundary equals (c_V Vol - c_A Area) sum_j e^{-m_j} + const, with c_V = 4(4 pi)^{-2} Lambda^4 and
  c_A = (4 pi)^{-3/2} Lambda^3.
- So the boundary wins iff Vol/Area < sqrt(4 pi)/4 /Lambda = 0.886/Lambda (a slab of width < 1.77/Lambda).
- For a homogeneous bulk vacuum in any macroscopic region the boundary is suppressed by 1/(Lambda * size). A boundary
  potential then produces at most a surface phase that heals into the bulk vacuum over the shape-mode correlation
  length. [I, high: standard surface critical behaviour]

(c) **Separability lock (NEW; b7).**
- The nonzero |eig D_F| on the cone are {s1^2, s1 s2, s1 s2, s2^2} (x2), with s the singular values of X. Verified on
  random X.
- So for ANY V = sum_j v(lam_j^2): min(spread ray) - V(0) = 4 x [min(rank-one ray) - V(0)]. Verified: ratio 4.000 for
  three different v.
- A single trace, bulk or boundary, of either sign, whatever the cutoff or uniform Majorana-sector weight, therefore has
  a symmetry-breaking global minimum only on the maximally spread (charge-breaking) ray, or none (symmetric vacuum).
- The fixed-norm majorization order matters only when a NON-separable term (a double trace, a D-term, a norm
  constraint) fixes the norm. That is exactly Li's positive double trace, BRIEF2 item 2.

(d) **Cell scan (b5).** Smooth-step cutoff; r = Lambda Vol/Area = 0.3 ... 4:
- r <= 0.9 (boundary-dominated): the global minimum is the SYMMETRIC point M = 0;
- r >= 1.2: symmetry breaks, but spread wins (e.g. r = 1.2: rank one -1.6e-3 at M = 0.63, spread -6.3e-3 at M = 2.5);
- heat kernel: either symmetric or runaway to the table edge (the E1 artefact).

Verdict [C]: the boundary supplies principled SIGNS but not a vacuum. It is the negative purity coefficient (-c1 of P2's
Q9) with its magnitude set by geometry, not the positive double trace c2.

(e) **Finite Euclidean cap / Hartle-Hawking / cutoff surface.**
- [I] A cap of radius R >> 1/Lambda: the boundary is suppressed by 1/(Lambda R).
- A cap of radius ~1/Lambda: the boundary is O(1), but (d) and (c) still give symmetric or spread, and the heat-kernel
  expansion is invalid there.
- An initial condition cannot hold the rank-one orbit, because it is a fixed-norm MAXIMUM of the bulk: its shape modes
  are tachyonic ([E] BRIEF2 item 1, "-2c_2 shape mass").
- "The cutoff surface as the boundary" has no spacetime locus in the spectral action. I found no computation that turns
  the spectral cutoff into a chiral-bag boundary. [S]

**B2-4 robustness re-run** (b4b_fem_chiminus_recheck.py; finer mesh h = 0.02 at L = 10, coarser h = 0.04 at L = 16,
different m-stencil): see the bottom of this file (appended when the background run finished).

### B3. The monolith's boundaries

**B3-a [C + I, high] Junction W_R = -1/W_L versus the Krein R-flip: NOT the same sign.**
- The audit's closed form (GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.md sec. 2, item 1) is reproduced by a
  first-order edge system psi' = [[m, q],[q, -m]] psi, with far condition psi_R(L) = -qZ psi_L(L) and
  W_L = -psi_R(0)/psi_L(0). This is my model; the three test points agree to 8 digits.
- The boundary form psi_L^* psi_R - psi_R^* psi_L is antisymmetric, so the momentum conjugate to psi_R is -psi_L. The
  same Lagrangian line in the swapped chart has slope -1/W_L. So W_R < 0 is a chart identity, not a physical negative
  norm. The audit's v2 repair (write every boundary kinetic term in the chart of its source) is correct. The v1
  "certified zeros" were real-q zeros of qZ_J + W_R, i.e. tachyons from mixing charts, and were rightly removed.
- Sector pattern: the sign is + for pL and - for pR in the L/R frame, and + for pL and aR in the all-left Nambu frame.
  That is gamma_F = (+,-,-,+), the 4D chirality of the written slot. It is not chi_- = (+,-,+,-).
  - On the Majorana block (pR-aR) gamma_F has weight w_pR + w_aR = 0: it can never sign a Majorana potential. P1's
    table: Tr(gamma_F F) has no gauge or Majorana dynamics at all.
  - chi_- has weight -2.
- The boundary trace of a +-pair is invariant under chi -> -chi. At lam = 0.6 and 1.4, t = 0.3 and 1, identical to 6
  digits. The chirality-odd single-channel part (an eta-like spectral asymmetry) cancels in pairs.
- **The induced boundary potential for a Majorana-type R-sector mass is therefore chirality-blind:** 2B(M^2), positive,
  increasing and concave.
- The chiral-bag edge modes are massless, since D^2 >= 0 with D self-adjoint. They are never tachyonic.

**B3-b [C + I, high] Signature change is not the finite Wick rotation, and the wall is signature-blind.**
- The base Wick rotation changes the DeWitt sign of the 3 shift modes h_0i only; the conformal mode stays negative
  (monolith prop:euclidean-sector, l.12366-12380; prop:gauge-signature, l.21373-21395): (6,4) -> (9,1).
- chi_- is the Pin lift of the observer reflection R_n, which is -1 on all of V_- = 3 shifts + conformal (4 reflections,
  an even element). The signature jump is 3 reflections (odd).
- [I] They differ by the conformal-mode reflection: the Wick rotation of the finite space is not the jump across
  Sigma_p.
- The monolith's Euclidean sector has structure group SO(9,1), whose maximal compact is SO(9), with no PS
  (l.12383-12388). The corpus's spectral action is instead built on the observer-polarised (10,0) side, whose stabiliser
  is PS (18 Sep Q1, MEMORY). "The Schur-convex wall is a property of the (9,1) side only" is therefore false: the PS
  cone does not exist on the (9,1) side.
- Computed (b6):
  - [chi_-, D_Maj] = 0 on the cone, so D_L^2 = D_E^2 there exactly. Tr D^2 and Tr D^4 are equal at 3 random cone points.
  - The Lorentzian side's formal finite functional (the Krein square D_L^2 = chi_- D_E chi_- D_E) flips the Dirac
    sector only: both doublets' Tr D^2 from +16 to -16, and the portal from +8 to -8 (up lighter), down 0.
  - D_L^2 is not positive (at a generic point, complex eigenvalues with |Im| 1.19 and min Re -5.3). So there is no
    positive Lorentzian trace; this is S3-LOR, not a supplier.
  - The constant-field effective potential is signature-independent anyway (V = -L for static homogeneous fields).
    [I, high]

**B3-c [C, high] APS eta and h with the finite space.**
- The chiral boundary operator is A+ = [[D_3, D_F^{+-}], [D_F^{-+}, -D_3]]: the gamma5-frame boundary operator
  A_d (x) 1 + chi_M (x) D_F restricted to H^+.
- eta(A+) = eta(D_3) (dim H_F^+ - dim H_F^-) = eta(D_3) tr gamma_F. Checked: 0 when balanced, +10 = eta(D_3) x 2 when
  unbalanced, independent of the rank of D_F.
- For PS tr gamma_F = 0, so eta = 0 for every finite shape.
- h(A+) = dim ker D_3 x dim ker D_F (checked: 8 = 1 x (12 - 4)). It is rank-dependent, with rank one having the largest
  kernel. But ker D_3 = 0 on the round S^3 and on S^3/T*, where positive scalar curvature forbids harmonic spinors. [I]
- Both enter the index and the phase of the Pfaffian, not the real potential. The monolith's
  eta(S^3/T*) = -29/432 (l.17314-17340) is shape-independent. Dead as a vacuum selector.

**B3-d [I/S] RG boundary at Lambda versus the Sigma_GUT signature surface.**
- There is no precise identity. The spectral relations are UV boundary conditions in scale. The monolith places the
  signature surface at the GUT scale by assertion (l.18160-18175, "Sigma_p = Sigma_GUT").
- Two quantitative overlaps:
  - (i) A spacetime boundary term competes with the bulk only for regions of size ~1/Lambda. A cap bounded by Sigma_p of
    radius ~1/Lambda is the only place where boundary and cutoff are "the same scale", and there the expansion fails.
  - (ii) [S] Near the crossover (B2-4 b) the net single-trace quartic is small. A Q9-type radiative breaking at
    mu* ~ Lambda exp(-0.65/|a|) (P4) would then tie m_R/Lambda to the geometric ratio Lambda Vol/Area: "flip magnitude
    and hierarchy are one datum" would become "cell size and hierarchy are one datum". Not computed.

### B4. Verdict

**B4-1 In which senses is "the wall and the boundary are the same thing" true, and what is on the other side?**

| sense | true? | what is on the other side | status |
|---|---|---|---|
| field space | YES. Rank one = extreme point, the boundary stratum. Bulk traces are Schur-convex (interior wins); boundary traces are Schur-concave (extreme wins) | the edge-mode (boundary heat-trace) functional B: for the heat kernel exactly const minus the bulk | computed. The separability lock remains: no single trace gives a rank-one global vacuum |
| spacetime | YES as a mechanism, with a J-forced chirality | massless edge fermions, one per heavy active pair; the boundary action counts rank | computed; area-suppressed except in cutoff-size cells or on an internal interval |
| signature | NO for the Majorana wall; formal YES for the doublet sector | D_L^2 = D_E^2 on the cone. The Krein square flips the portal and the Higgs quadratic term, but is not a positive functional | computed |
| scale | not found | spectral relations = UV boundary conditions; a boundary-generated purity term would make m_R/Lambda geometric | speculation |

**B4-2 [I, med] Connected inputs (Q1) through the boundary.** In the boundary picture the Majorana-shape sign, the
doublet-splitting sign and the finite Krein form eta_F = chi_- are ONE datum: the finite part of the boundary chirality.
It is restricted by J to {1, chi_-}; chi_- is the one that gives the up-type sign and spares the down doublet.
- The reading decision P4 left open (chi_- versus Besnard-Brouder gamma_F) reappears here. With chi_F = gamma_F (the
  BB-type/CC choice) the boundary is inert: nothing is supplied.
- NOT connected by the boundary:
  - the double trace (norm constraint);
  - the scale m_R/Lambda;
  - N_gen;
  - lambda = -1/2.
- The observer does not become dynamical here: the boundary normal plays the observer's role only formally, through
  gamma^n in chi_M. [S]

**B4-3 The single most promising boundary mechanism and the decisive calculation.**
- Mechanism: a J-compatible chiral boundary chi_M (x) chi_- on an internal interval (or cutoff-size cell structure) of
  width L ~ 1/Lambda, where edge-mode counting is O(1) against the bulk.
- This is the orbifold-GUT / domain-wall setting:
  - Y. Kawamura, Prog. Theor. Phys. 105 (2001) 999, hep-ph/0012125 (abstract seen: symmetry breaking by
    boundary conditions on S^1/(Z_2 x Z_2')).
  - Kaplan, cited above.
  - The corpus's own Gate 761B interval-graph model with a5, junction boundary states and Wilson lines
    (GATE761B_GAUGE_CONSISTENT_JUNCTION_BOUNDARY_DERIVATION_AUDIT.md).
- It is also where P4's last open item (Wilson-line/Hosotani backgrounds) lives.
- Decisive calculation (about 2-3 days): the exact spectral action of M4 x [0, L] x F_PS with chi_M (x) chi_- ends,
  constant finite fields plus an A_5 Wilson line, as a function of (L, X, phi, A_5). Three tests:
  - (i) the tangential gauge form factor on the boundary: no boundary ghost;
  - (ii) whether the L or A_5 modulus produces a non-separable term of the right sign (Li's positive double trace);
  - (iii) whether the global minimum is rank one and SM-oriented with a light up-type doublet.
- If (ii) fails, the boundary supplies signs only, and the sec9/Q9 double trace stays a declared input.
- [C, trivial algebra, discouraging] The simplest stabilised modulus, W(L) = sigma L^2/2 with the bulk trace A < 0, gives
  min_L [L A + W] = -A^2/(2 sigma): a NEGATIVE double trace, the wrong sign for Li's regime. So (ii) is not automatic.

## 3. Asked for and not done

- **The a_5 (t^{1/2}) boundary coefficient in BGKV form.** I computed the exact constant-field boundary trace instead,
  which contains a_5 and all higher orders. Curvature (K) and gradient terms at a_5 were not evaluated, and the BGKV a_5
  formula itself was not re-read (abstract only).
- **The boundary gauge form factor** (the boundary analogue of R1-12). This is the first check to do: if it is negative,
  the boundary route closes exactly like the bulk.
- **The thin-slab regime with the exact interval spectrum.** b5 uses the asymptotic L*bulk + 2*boundary form;
  end-to-end images are e^{-L^2/t}, about 4% at the heat-kernel crossover. The exact interval spectrum machinery exists
  (b2 shooting, b4 FEM) but the full cone scan was not run with it.
- **Three families; the (1+15, 2, 2) arena and the leptoquark hazard (R2-Q9.1) under the boundary.** Not run. The chi_-
  boundary acts on the colour-singlet nu_R-coupled doublet; its effect on the (15,2,2) is untested.
- **Literature on J-compatible boundary conditions for almost-commutative products.** Not found, and not exhaustively
  searched. So "CC's condition is J-incompatible" rests on my computation with the stated conventions (J = J_M gamma5 (x)
  J_F, J_M gamma^mu = -gamma^mu J_M for Hermitian gammas). CC may intend a different J at the boundary; UNVERIFIED.
- **Mapping the Gate 761B v2 junction convention onto the (active/inert) chiral-bag table.** Not done. It needs the
  frozen engines (path-pinned; not run here).

## Appendix: B2-4 robustness re-run of the chi_- doublet number (b4b_fem_chiminus_recheck_output.txt)

Up-type boundary mass^2 coefficient c(t) at t = 0.3, 1, 3 (M = 1, per end, reduced spinor):

| run | chi_- | chi_F = 1 (analytic 0.445, 0.736, 0.299) |
|---|---|---|
| b4, L = 12, h = 0.03 | -0.1137, -0.8667, -3.2124 | 0.4444, 0.7355, 0.3034 |
| L = 10, h = 0.02, m-stencil 0.1/0.2 | -0.1137, -0.8670, -3.2184 | 0.4444, 0.7356, 0.2995 |
| L = 16, h = 0.04, m-stencil 0.15/0.3 | -0.1136, -0.8666, -3.2120 | 0.4443, 0.7353, 0.3027 |

The sign and magnitude are stable to 3 digits. The chi_- down-type coefficient is 0 by construction: with no Majorana
entry the e-block is entirely inert. It was also computed as 0 in b4. [C, high]
