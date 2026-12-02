# P3 -- Gravitational / structural lens (stage 2, 2026-09-22)

ROOT = `<repo>`, SR = `ROOT\spectral_route_2026-09`, S2 = `scratchpad\missing\stage2`.
Labels: [E] established in the corpus or in a reference I fetched this session; [C] computed by me this session (script + output
in S2); [I] my inference; [S] speculation. Repository untouched; all scripts are standalone (no repo imports) and write only to S2.

Scripts and outputs (all in S2):
- `p3_fibre_algebra.py` / `_output.txt` -- so(6,4) at lambda = -1/2 in the observer-adapted basis; Killing form; invariant forms
  with and without a compensator; Lorentz image, its intersection with PS, generated algebra, centraliser; CCWZ check for
  GL(4)/SO(1,3); the 54' kinetic form; the five equal-energy vacuum orbits.
- `p3_54_potential.py` / `_output.txt` -- global minima of the renormalisable 54 potential (compact SO(10)) and the boundedness
  scan for the non-compact 54' of SO(6,4).
- `p3_54_unbounded.py` / `_output.txt` -- explicit eta-selfadjoint directions along which every renormalisable SO(6,4)-invariant
  potential of the 54' is unbounded below (or flat).
- `p3_622_vacua.py` / `_output.txt` -- vacua of a (6,2,2) field under PS alone.
- `p3_parity_lr.py` / `_output.txt` -- Clifford computation: spacetime parity on V and its Pin lift in Cl(6,4) and Cl(7,7).
- `p3_family_structure.py` / `_output.txt` -- commutant of PS on the fibre spinor module; A1+++ level-1 data; Clifford-enlargement
  family multiplicities.

Consistency checks that were run before trusting any number:
- DeWitt Gram at lambda = -1/2 has inertia (6,4) and the (h00, s) block has eigenvalues exactly +-1. This reproduces
  SR\RESULTS_2026-09-18_qg_tests.md l.60.
- Killing form computed from ad matrices equals 8 tr(XY) = (N-2) tr(XY) entrywise (ratio 8.000 to 1e-15).
- Symmetric-pair brackets: [k,p] ⊂ p and [p,p] ⊂ k to 3e-17.
- The dimension of invariant forms equals the number of simple/irreducible blocks (1 for so(6,4); 4 for k-invariant).
- The Pin lift reproduces P through the twisted adjoint to 0.0.
- SU(4) Cartan weights distinguish 4 from 4bar.
- The general (BFGS) minimisation of the 54 potential reproduces the closed-form two-eigenvalue minima to 1e-6.
- The compact-SO(10) scan reproduces the textbook fact that a 54 can break SO(10) to PS.

A general caveat on the vacuum statements: all of them are tree-level classical potentials, used only as structure tests.
None of them is a spectral-action computation.

## 1. Headline

1. **The identified reading cannot be kept. There is no consistent soldering principle (M5 dead).** [C+I, high]
   - The Lorentz image in so(6,4) meets Pati-Salam k = so(6)+so(4) only in the rotations: dim 3; the boosts have zero k-part.
   - Lorentz image + k generate all of so(6,4) (dim 45).
   - The centraliser of the Lorentz image in so(6,4) is 0.
   - So no internal group can act on V commuting with Lorentz. This is the charged graviton in Coleman-Mandula form.
   - A soldering vacuum sigma_0: E ≅ V leaves two options, both fatal:
     - with a majorant (PS vacuum), sigma_0 breaks Lorentz to SO(3);
     - without one, it breaks SO(6,4) to the diagonal SO(1,3), destroying PS and leaving 39 massive vectors with an
       indefinite Killing kinetic form.
   - Parity adds a cost (item 5): in the identified reading, geometric parity is LR parity.
2. **Gauged SO(6,4) with a Stelle-West compensator on a separate rank-10 bundle is consistent but empty.** [C, high]
   - The Killing form has signature (24+, 21-). It is the unique ad-invariant form (the invariant space is 1-dim), so an
     SO(6,4) Yang-Mills term gives the 24 non-compact vectors the opposite kinetic sign to PS.
   - With healthy Goldstones they are tachyonic ghosts (a FAIL). Flipping signs moves the ghost elsewhere.
   - The compensator allows 4 independent k-invariant forms (computed). tr(F theta F theta) is negative-definite on all 45,
     so healthy kinetic terms exist, with free couplings (g4, gL, gR, g_p).
   - A MacDowell-Mansouri-like action (F_k only) makes the 24 vectors auxiliary (no dA_p term at all). A_p = 0 on-shell.
   - No soldering vev exists: (6,2,2) ⊗ T*X has no PS singlet.
   - Unitary gauge = PS Yang-Mills + optional massive (6,2,2) Proca. Nothing is predicted.
3. **The observer-polarisation uniqueness (PS stabiliser only at lambda = -1/2) does NOT become a vacuum-stabiliser statement.** [C, high]
   - (a) On a separate bundle, SO(6,4) acts transitively on the majorant coset. Any invariant potential for R is constant,
     every point has stabiliser ≅ PS, and lambda does not exist.
   - (b) The linear non-compact 54' (eta-selfadjoint traceless S) fails three ways:
     - kinetic form signature (30,24), with the (6,2,2) block a ghost;
     - every renormalisable SO(6,4)-invariant potential is unbounded below unless c = l2 = 0. Explicit directions:
       t2 = t3 = 0 with t4 = -16 kills l2 > 0; t4 = +4 kills l2 < 0; t3 = 6 at t2 = 0 kills c != 0. In the case
       c = l2 = 0 the vacuum set is a 53-dim hypersurface;
     - even granting a potential, the five orbits with spectrum (a^6, b^4) and eigenspace signatures (p, 6-p), p = 2..6, are
       exactly degenerate. Only p = 6 has a compact stabiliser: Killing on the stabiliser (0,21), against (8,13), (12,9),
       (12,9), (8,13).
   - By contrast, in compact SO(10) the 54 does have a PS global minimum in a window, e.g. (l1, l2, c) = (1, 0.5, -0.1).
     But that window needs l2 > 0, exactly the sign that makes the 54' unbounded.
   - General reason (standard): a non-compact simple group has no invariant positive-definite polynomial on any non-trivial
     representation.
4. **What selects PS among equal-energy vacua is unitarity of the massless gauge sector, not lambda.** [C+I]
   - "Unbroken gauge group compact" picks p = 6 uniquely among the degenerate orbits.
   - The type-matching needs only the (6,4) inertia, i.e. any lambda < -1/4.
   - lambda = -1/2 enters only through the physical Euclideanisation of the gravitational contour. That is a statement about
     gravity, which in the separated reading says nothing about the internal bundle.
5. **Spacetime parity acts on the fibre as left-right parity. A4 C4.4 is confirmed by explicit Clifford computation.** [C, high]
   - On V, P = +1 on V+ and (-,-,-,+) on V- (shifts, conformal), so (det+, det-) = (+1, -1).
   - The Pin lift g6 g7 g8 anticommutes with the chirality (16 <-> 16bar), commutes with spin(6), and maps su(2)_A to su(2)_B
     exactly.
   - It sends the (4,2,1) of the 16 onto the (4,1,2) of the 16bar with identical SU(4) weights.
   - On the total space Cl(7,7), P_total commutes with the total chirality and maps (2,16) to (2bar,16bar): q_L <-> q_R.
   - T acts on V exactly as P does; PT acts trivially on V.
   - Consequence for the identified reading: omitting Delta_L = (10,3,1) (SR\DYNAMICAL_MODEL_2026-09-18.md l.21) breaks a
     symmetry of the total-space geometry explicitly. It can be kept only if D_F is declared input, or if parity violation
     is spontaneous, which needs Delta_L with <Delta_L> << <Delta_R>.
6. **Goldstone-coset view (ISS 1971).** [C+E]
   - The CCWZ Maurer-Cartan form of GL(4)/SO(1,3) splits into an so(1,3)-valued connection and a covariant p-part. This was
     verified numerically, including the transformation law omega' = h omega h^-1 - dh h^-1 (to 1e-6, finite differences).
   - Matter sees only SO(1,3).
   - "Enlarge G so that H ⊃ Lorentz x G_int" requires [G_int, Lorentz] = 0 and G_int acting trivially on the 10 metric
     Goldstones. Inside so(6,4) that centraliser is 0, so G_int can act only on extra Goldstones or on matter.
   - The known enlargements show exactly this pattern:
     - Krasnov Spin(11,3): the commutant of two complex structures is Spin(6)xSpin(4)xSpin(1,3), one generation, with a
       definite internal R^10 (not the (6,4) fibre);
     - Nesti-Percacci SO(3,11): one family;
     - K(E10): SU(8) acts on 7 internal dimensions, and the 4D graviton is neutral.
   - None has the programme's fibre as its level-0 part with PS acting on it.
7. **M3: no structural route in or near the fibre.** [C+E]
   - The commutant of spin(6)+spin(4) on the 32-dim fibre spinor module is 4-dim abelian (four inequivalent irreducibles),
     so there is no family group.
   - Clifford enlargements Spin(10+2m) give (16, 2^(m-1)) + (16bar, 2^(m-1)): powers of 2, vectorlike.
   - Out(D5) = Z2 (A4).
   - K(A1+++), the 4D coset: at levels 0 and ±1, K = so(1,3) + 10, with a 1-dim abelian Lorentz centraliser; no PS, no
     family factor.
   - K(E10): 48 = 56 - 8 = 3x16 is fixed SU(8) arithmetic once the SU(3)xU(1) embedding is chosen. In 1412.1715 the
     residual SU(3) is identified with the diagonal of SU(3)_c and SU(3)_f.
   - The abstracts of 1804.09606 and 2503.13155 identify three families with supergravity fermions; they do not derive 3.
   - So 3 is chosen (from a finite list of stationary points), not forced, and adopting it replaces the programme.
8. **Recommendation.**
   - Adopt the separated reading explicitly.
   - Restate the kinematic core as a type-matching selection rule with lambda < -1/4.
   - Report the lambda = -1/2 Euclideanisation result as gravitational, not internal.
   - Record the LR-parity fact.
   - Do not fund another week on a structural M3 route; at most one day of reading on K(E10) for a PS intermediate
     (open, low prior).

## 2. Candidates and findings

### C1. Stelle-West / Percacci compensator: gauged SO(6,4) on a SEPARATE rank-10 bundle, R in SO(6,4)/(SO(6)xSO(4)) (M5, reading decision)
- **Mechanism.** Gauge SO(6,4) on an abstract rank-10 bundle E with a fibre metric of signature (6,4). Introduce a majorant
  (compensator) field M(x), i.e. theta = eta^-1 M, an involution in the symmetric space. Unitary gauge M = 1 breaks
  SO(6,4) to SO(6)xSO(4) = PS, and the 24 p-directions are eaten.
- **Supplies.** M5 in its harmless (separated) form. It would supply M1 if a computed potential for R existed.
- **Test run (`p3_fibre_algebra.py`).**
  - Killing form: equals 8 tr(XY); signature (24+, 21-, 0). It is negative on k and positive on p.
  - ad(so(6,4))-invariant symmetric forms: dimension 1. So any SO(6,4) Yang-Mills term (linear in the field strength, no
    compensator) is a multiple of the Killing form, and the k- and p-vectors get opposite kinetic signs.
  - Unitary-gauge quadratic Lagrangian [C+I]:
    - L_YM = (1/8g^2) tr F^2 gives -(1/4g^2)F_k^2 (healthy) and +(1/4g^2)F_p^2 (ghost).
    - The compensator term -(f^2/8) tr(M^-1 DM)^2 gives -f^2 ∂π∂π (healthy Goldstones) and a mass term -f^2 A_p^2.
    - The p-vector equation of motion is ∂F = -m^2 A: a tachyonic ghost. This check passes, and it verifies a tachyon: a
      physical FAIL.
    - The other sign choices give either massless PS ghosts or massive non-tachyonic ghosts.
  - With the compensator, the k-invariant forms have dimension 4 (su(4), su(2)_L, su(2)_R, p).
    - tr(XY) is (-2 on k, +2 on p); tr(X theta Y theta) is (-2 on k, -2 on p). So a tr(FF) + b tr(F theta F theta) with
      b < -|a| is healthy on all 45.
    - Couplings: g_k^-2 ∝ -(a+b) and g_p^-2 ∝ (a-b), independently per simple factor.
  - A MacDowell-Mansouri-like action S = Σ_i g_i^-2 ∫ tr_i(F_k ∧ *F_k) has F_k = F(A_k) + A_p∧A_p and never contains dA_p.
    - The p-vectors are auxiliary; with the compensator mass term, A_p = 0 on-shell up to O(F_k/(g^2 f^2)).
    - In MM gravity, physics comes from the vev A_p = vierbein. Here any vev of A_p ∈ (6,2,2)⊗T*X breaks SU(4), since the
      (6,2,2) has no colour singlet (`p3_622_vacua.py`). So no soldering vev exists.
  - A potential for R alone is constant, because the coset is homogeneous. So there is no computed vacuum-stabiliser
    statement.
- **No-go hypotheses violated.** It evades the charged graviton (E is separate from V) and the naturality/holonomy bound
  (the connection is fundamental). Both evasions are legitimate.
- **New inputs.** The extra bundle E, f, g_p, and the choice of MM-like versus dressed kinetic terms.
- **Literature [E].** Stelle-West, PRD 21 (1980) 1466 (SO(3,2) broken to Lorentz; the Goldstone field is a point of an
  internal AdS space; DOI seen). MacDowell-Mansouri, PRL 38 (1977) 739 (APS record seen). Percacci, J. Phys. A 41 (2008)
  335403, arXiv:0803.0303: if the gauge-field vev is flat, the symmetry group is always a product of internal and spacetime
  symmetries (abstract seen).
- **Verdict: DEAD as a supplier (consistent but empty).** In unitary gauge it is exactly "PS Yang-Mills + (optionally) a
  massive (6,2,2) vector". It gives the separated reading a literature name (the Stueckelberg form of "PS = compact of
  SO(6,4)") and nothing else. Confidence high.

### C2. The linear 54' of SO(6,4) as a Higgs whose vacuum stabiliser is PS (the "computed potential for R")
- **Mechanism.** The non-compact analogue of SO(10)'s 54: S eta-selfadjoint and traceless, 54 real components. Under PS it
  decomposes as (1,1,1)+(20',1,1)+(1,3,3)+(6,2,2). The majorant theta sits on its PS-singlet line.
- **Supplies.** M5 / reading decision: the vacuum-stabiliser version of the uniqueness theorem.
- **Test run (`p3_fibre_algebra.py`, `p3_54_potential.py`, `p3_54_unbounded.py`).**
  - Invariant kinetic form on the 54': unique (dim 1), signature (30,24). The negative block is the (6,2,2) (tr S_B^2 = -2),
    so the Goldstones are ghosts.
  - Potential V = -(m/2)t2 + (c/3)t3 + (l1/4)t2^2 + (l2/4)t4. Explicit eta-selfadjoint directions:
    - A: two complex pairs a(1±i), -a(1∓i): t2 = t3 = 0, t4 = -16a^4. V → -∞ for l2 > 0.
    - B: ±1 real plus ±i: t2 = t3 = 0, t4 = +4. V → -∞ for l2 < 0.
    - C: (2,-1,-1) plus two imaginary pairs: t2 = 0, t3 = 6. V → -∞ (for one sign of S) whenever c ≠ 0.
    - Numbers are in `p3_54_unbounded_output.txt`, e.g. V(10 S_A) = -12000 at l2 = 0.3.
  - With c = l2 = 0, V = V(t2). Its minimum set {t2 = m/l1} is 53-dim and contains points with stabiliser dimension 21 (PS),
    36 (so(6,3)), 20 (so(5)+so(1,4)) and 6.
  - Degenerate orbits: for any function of S alone, the five orbits with spectrum (a^6, b^4) have identical invariants
    (t2, t3, t4) = (60, -60, 420).
    | p | 6-eigenspace | 4-eigenspace | stabiliser dim | Killing signature on stabiliser |
    |---|---|---|---|---|
    | 2 | (2,4) | (4,0) | 21 | (8,13) |
    | 3 | (3,3) | (3,1) | 21 | (12,9) |
    | 4 | (4,2) | (2,2) | 21 | (12,9) |
    | 5 | (5,1) | (1,3) | 21 | (8,13) |
    | 6 | (6,0) | (0,4) | 21 | (0,21), compact = PS |
    The p = 5 orbit is SO(5,1)xSO(1,3), the gravi-GUT-like vacuum.
  - Compact SO(10) comparison: PS (6,4)-type global minima exist, e.g. (l1, l2, c) = (1, 0.5, -0.1) and (1, 4, -0.6),
    confirmed by general minimisation (spectrum 6 × -0.2526, 4 × +0.3788).
    - They need l2 > 0. For l2 < 0 the minimum is always SO(9)-type (n = 1 or 9): |tau3| and tau4 are both maximal there.
      The decisive scan over l1 ∈ {0.5,1,2,5}, l2 ∈ [-0.6,-0.01], c ∈ [-5,5] found no (6,4) minimum.
    - The window that gives PS in SO(10) is exactly the sign that makes the 54' unbounded.
- **No-go hypotheses violated.** None; it tests whether an SO(6,4) principle exists at all.
- **New inputs.** A 54-component scalar and 4 couplings.
- **Literature.** L.-F. Li, PRD 9 (1974) 1723 (vacua of symmetric-tensor potentials; seen by A4 via Khozani). The general
  theorem (no invariant positive-definite polynomial on non-trivial representations of a non-compact simple group, since the
  level set would be a compact invariant set on which the image of G acts, forcing the image to be bounded) is standard
  [I]; no citation fetched.
- **Verdict: DEAD. Confidence high.** A renormalisable SO(6,4)-covariant potential cannot select PS, and no SO(6,4)-invariant
  potential can distinguish PS from four non-compact orbits of equal energy. The selection comes only from requiring a
  compact (unitary) unbroken gauge group, which is the definition of "maximal compact".

### C3. The (6,2,2) polarisation sigma model / Goldstones as a declared Higgs of PS (A1 F11a, A2 F10.2)
- **Mechanism.** Treat the 24 Goldstones B (a real 6x4 matrix) as a physical PS multiplet with a PS-invariant potential.
- **Supplies.** M1 (as a Higgs for PS → SM).
- **Test run (`p3_622_vacua.py`).**
  - Quartic PS invariants are (tr BB^T)^2 and tr(BB^T)^2. Epsilon invariants vanish at quartic order (antisymmetry).
  - b > 0: equal singular values, stabiliser dim 7 (SO(4)_diag x SO(2)), pure-colour part dim 1.
  - b < 0: rank one, stabiliser SO(5)xSO(3), dim 13. so(5) ≅ sp(4) contains no su(3).
  - The (6,2,2) has no colour singlet (6 → 3 + 3bar under SU(3)xU(1)_{B-L}), so every B ≠ 0 breaks colour.
  - As SO(6,4) Goldstones they must be eaten or be ghosts (C1, C2).
- **Verdict: DEAD. Confidence high.** The (6,2,2) can only be the compensator of SO(6,4) → PS, never a PS → SM Higgs.

### C4. The identified reading with a dynamical soldering sigma: E → V = Sym^2 T*X (M5 proper; Nesti-Percacci / Lisi-Smolin-Speziale type)
- **Mechanism.** A field sigma whose vev identifies an internal rank-10 bundle with the metric fibre, so that PS acts on
  metric components only in the broken phase.
- **Supplies.** M5, and with it the "colour = gravitational half" and "framed observer supplies J" statements as physics.
- **Test run (`p3_fibre_algebra.py`).**
  - dim(Lorentz image ∩ k) = 3 (boost generators: k-part 0, p-part 2.449; rotations the reverse).
  - The Lie algebra generated by (Lorentz image ∪ k) has dimension 45.
  - The centraliser of the Lorentz image in so(6,4) has dimension 0. The centraliser of the rotations alone is 1: the
    non-compact boost of the two scalar directions.
  - Hence the stabiliser of (sigma_0, M_0) in PS x SO(1,3) is the diagonal SO(3). Without M_0 it is the diagonal SO(1,3)
    inside SO(6,4), which retains no PS at all.
- **No-go hypotheses violated.** It must violate Lorentz invariance of the vacuum or give up PS and unitarity. Neither
  violation is legitimate.
  - The Lorentz violation sits at the soldering scale. GW170817-type bounds apply: A4 V5 gives |c13| ≤ 1e-15 against
    c1 ~ 1e-9 to 6e-6 if the orienting frame sits at m_R to Lambda.
  - Boulanger-Damour-Gualtieri-Henneaux, NPB 597 (2001) 127, hep-th/0007220 (abstract seen): "no Yang-Mills-like spin-2
    theories" and no consistent cross-coupled multi-graviton theory. This is the charged-graviton obstruction in the
    literature.
  - Nesti, arXiv:0706.3304 (abstract seen) explicitly predicts isospin-triplet spin-2 particles: the charged graviton
    appears as a prediction in that line of work.
- **Verdict: DEAD. Confidence high.** The computation is exact linear algebra; the physical reading is [I].

### C5. The Krein sign principle for a 10' (kinetic |G|, potential G) as a doublet-sign supplier (A1 F8 variant; M1b)
- **Mechanism.** A 10-plet q = (6,1,1)+(1,2,2) with kinetic term Q_E = |G| (healthy; SR\RESULTS_2026-09-18_join.md JN1)
  and mass term m^2 G(q,q). This gives m^2_(6) = +m^2 and m^2_(1,2,2) = -m^2: heavy sextet, tachyonic bidoublet. The sign
  pattern looks exactly like doublet-triplet splitting.
- **Test.** Analytic [I]; not scripted.
  - The magnitudes are equal, so the bidoublet vev is at the sextet scale: no hierarchy, off by about 13 orders.
  - The quartic G(q,q)^2 has non-compact level sets, including colour-breaking points at equal energy (the C2 mechanism).
  - The kinetic term is only PS-invariant, so PS loops generate independent masses (A4, extra check on A1 F8).
  - A single real bidoublet gives y_u = y_d (m_t = m_b).
- **Verdict: DEAD. Confidence med-high.**

### C6. Structural enlargements of the fibre for M3 (and M1)
- **Test run (`p3_family_structure.py`).**
  - The commutant of spin(6)+spin(4) on the 32 has complex dimension 4 (abelian): the fibre spinor module carries no family
    symmetry.
  - Spin(10+2m) half-spinors contain the 16 with multiplicity 2^(m-1), plus as many 16bar (vectorlike, powers of 2).
  - A1+++ Cartan matrix [[2,-1,0,0],[-1,2,-1,0],[0,-1,2,-2],[0,0,-2,2]] (det -4, one negative eigenvalue: Lorentzian).
    - Its level-1 sl(4) representation has Dynkin labels [0,0,2], dim 10: the symmetric dual graviton.
    - K(A1+++) at levels 0 and ±1 is so(1,3) plus 10 generators, with exactly one Lorentz singlet (the trace).
    - The centraliser of Lorentz there is 1-dim abelian: no PS, no family factor. Levels ≥ 2 not computed.
  - The programme's so(6,4) is not a subalgebra acting on the level-0 fields of any of these cosets: its only piece that acts
    there is the 6-dim Lorentz image. Higher-level K generators map the metric to the dual graviton.
- **Literature [E, abstracts fetched].**
  - Glennon-West arXiv:2004.03363: A1+++ nonlinear realisation; its lowest level is Einstein gravity.
  - Meissner-Nicolai PRD 91 (2015) 065029, arXiv:1412.1715: 56 - 8 goldstinos = 48 SM fermions; residual SU(3) = diagonal
    of SU(3)_c and SU(3)_f; a U(1) fix.
  - Kleinschmidt-Nicolai arXiv:1504.01586 (PLB): the deformation is in K(E10), not SU(8).
  - Meissner-Nicolai PRL 121 (2018) 091601, arXiv:1804.09606: SU(3)_c x SU(2)_w x U(1)_Y with SU(3)_f; predicts fractionally
    charged massive gravitinos.
  - Meissner-Nicolai arXiv:2503.13155: SM group in a quotient of K(E10), with room for U(1)_{B-L}.
  - Nesti-Percacci PRD 81 (2010) 025010, arXiv:0909.4537: one chiral SO(10) family from Majorana-Weyl SO(3,11).
  - Krasnov arXiv:2104.01786: one generation in the real 64 semi-spinor of Spin(11,3); commutant of J, J' =
    Spin(6)xSpin(4)xSpin(1,3); a 3-form Higgs.
  - Nesti-Percacci "Graviweak unification", arXiv:0706.3307 (search record seen).
- **Is 3 forced in K(E10)?** No [E+I]. The arithmetic 56 - 8 = 48 = 3x16 is forced by SU(8) once the SU(3)xU(1) ⊂ SU(8)
  embedding is fixed. The embedding (and the charge-fixing deformation) is chosen, and the abstracts "identify" rather than
  derive the families.
- **Cost of adopting it.** 11D supergravity, E10, abandoning the 4D fibre and KO-6 reading A, and PS plays no role. The 4D
  graviton is SU(8)-neutral, consistent with Fact 2.
- **Verdict.**
  - M3 via the fibre, Clifford enlargement, triality or gravi-GUT: DEAD.
  - M3 via K(E10): OPEN but out of programme. It would replace v94's fibre, not extend it.
  - One cheap reading check remains: does the 2503.13155 embedding pass through Pati-Salam? Not done.

### F7. Spacetime parity = LR parity on the fibre (A4 C4.4 check; reading decision)
- **Computation (`p3_parity_lr.py`).** Exact.
  - P on V is diag(+1^6; -1,-1,-1 (shifts), +1 (negative scalar)).
  - Lift: P̂ = g6 g7 g8, with P̂ g_a P̂^-1 = -g(P e_a) (deviation 0.0).
  - P̂ anticommutes with the Cl(6,4) chirality, commutes with spin(6), and satisfies P̂ J_A P̂^-1 = J_B.
  - The su2_A-doublet part of the 16 (dim 8, SU(4) weights {-2,-2,-1,-1,0,0,3,3} = 4) maps into the su2_B-doublet part of
    the 16bar with the same weights. So (4,2,1) → (4,1,2); the 4bar sector of the 16 has weights {-3,-3,0,0,1,1,2,2}.
  - Cl(7,7): P_total = g1 g2 g3 (base) · g6 g7 g8 (fibre) commutes with the total chirality and anticommutes with base and
    fibre chiralities separately. It therefore maps (2,16) → (2bar,16bar): LR-model parity.
  - T_total also commutes with the total chirality.
- **Consequence [I].**
  - Identified reading:
    - any total-space-natural construction that uses only the total orientation is P_total-symmetric;
    - so the observed P violation needs either explicit input (D_F with only Delta_R: SR\DYNAMICAL_MODEL_2026-09-18.md l.21,
      "we do not impose a left/right parity symmetry and do not include a left-handed Majorana scalar"), or spontaneous
      breaking with Delta_L = (10,3,1), which the Dirac menu allows (SR\notes\step2_result.md l.62-64);
    - the spontaneous option brings the standard LR costs: the <Delta_L> << <Delta_R> vacuum problem, D-parity, and domain
      walls if P breaks after inflation (literature not fetched; UNVERIFIED specifics).
  - Separated reading: there is no constraint.
  - This is one more item on the identified reading's bill.
- Confidence high (computation), med-high (consequence).

### F8. The CCWZ / Goldstone-coset diagnosis and what the programme should claim
- **Computation (`p3_fibre_algebra.py`).** For L = exp(phi) with phi eta-selfadjoint:
  - L^-1 dL = omega + p, with omega ∈ so(1,3) exactly (0.0);
  - under g ∈ GL(4), gL = L'h with h ∈ SO(1,3) (5.8e-15);
  - omega' = h omega h^-1 - dh h^-1 (9e-7) and p' = h p h^-1 (6e-7), at finite-difference accuracy.
  - So the induced connection is so(1,3)-valued, and only the isotropy acts on matter.
  - This is ISS (Ann. Phys. 62 (1971) 98; ADS/ScienceDirect record seen: "reinterprets the standard Vierbein formalism ... in
    terms of nonlinear realizations of GL(4,R)").
- **What enlargement would require [I].**
  - G ⊃ GL(4) with isotropy H ⊃ SO(1,3) x G_int, [G_int, so(1,3)] = 0, and G_int acting trivially on the 10 metric
    Goldstones (else a charged graviton).
  - G_int may act only on additional Goldstones (extra-dimensional metric components or forms, as in E11/K(E10)) or on
    matter.
  - Inside the programme's own structure this is impossible: the centraliser of Lorentz in so(6,4) is 0.
- **What the kinematic core should claim [I].** A type-matching selection rule:
  - suppose the internal gauge bundle is required to be a real rank-10 bundle whose fibre metric has the inertia of the
    gravitational Goldstone tangent space (DeWitt, any lambda < -1/4) and a compact structure group;
  - then its maximal structure group is SO(6)xSO(4) = PS;
  - its half-spin bundle carries one PS family (16);
  - its KO-6 Clifford data give the 10+126 Yukawa menu, with 120 excluded.
  - The lambda = -1/2 Euclideanisation theorem stays a statement about the gravitational contour. The framed-observer J
    becomes a statement about the stabiliser of the internal condensate.

### F9. Ultralocal / Carroll (A3 F10) and the Ricci eigenvector (A2 F11) at T ~ m_R: quick verdict
- **Ricci [I].** In FRW with a perfect fluid, the timelike Ricci eigenvector is the comoving fluid velocity. So an n exists at
  T ~ m_R, but it is the matter rest frame (by the Einstein equations), not new geometry. FRW is isotropic, so no axis u
  exists (A4 V6).
- **Carroll [E+I].** Henneaux-Salgado-Rebolledo, JHEP 11 (2021) 180, arXiv:2109.06708 (abstract seen: electric and magnetic
  Carroll contractions, including gravity). The BKL/strong-coupling reading is A3's, from its section 8, and was not
  re-verified.
  - The Carroll vector is the normal of the slicing used in the contraction (an input). On super-horizon scales at T ~ m_R
    it coincides with the cosmic frame.
  - The ultralocal kinetic metric is the Wheeler-DeWitt supermetric on 3-metrics, lambda_3 = -1, inertia (5,1). Lapse and
    shift are multipliers.
  - The programme's fibre is 10-dim with (6,4) inertia at lambda = -1/2. Restricted to spatial h it gives lambda_3 = -1/2
    (hand calculation: tr over the spatial block minus (1/2)(tr)^2).
  - So strong-coupling gravity does not realise the programme's fibre.
- **Verdict: DEAD as suppliers.** Neither gives more than the matter frame n, neither gives u, and in the identified reading
  any physical n that orients the condensate is excluded by A4 V5. Confidence med-high.

## 3. Conclusion (task item 5)

- **Reading.** Adopt the SEPARATED reading explicitly. The identified reading now fails six independent ways:
  - charged graviton (Fact 2);
  - FRW colour breaking (A1 F10);
  - GW170817 (A4 V5);
  - the soldering trilemma (C4);
  - the absence of any consistent SO(6,4) vacuum principle (C1, C2);
  - geometric parity = LR parity, which forces Delta_L or explicit breaking (F7).
- **Costs of the separated reading.** The physical content of these statements is lost:
  - "colour = gravitational half";
  - "the framed observer supplies J";
  - "the observer fixes the finite Wick rotation (as a statement about matter)";
  - "lambda = -1/2 selects PS".

  The programme becomes GR + a PS gauge theory on a separate bundle, type-matched to the DeWitt inertia, + the CCvS finite
  geometry (reading A). M1 (signs), M2 (scales), M3 (N = 3) and M4 (flavour) remain inputs exactly as in CCvS. The Delta_L
  omission becomes a legitimate model choice.
- **What the kinematic core honestly claims.** See F8.
  - One nontrivial, correct and citable piece of mathematics: of the equal-energy SO(6,4) orbits, only the compact one has a
    unitary massless gauge sector.
  - The (6,4) type-matching needs only lambda < -1/4.
- **One more week on a structural M3 route?** No. Every in-fibre route (commutant, Clifford powers of 2, triality, gravi-GUT
  one-family, K(A1+++) low levels) is closed. K(E10) gets 3 by choosing an embedding and would replace the fibre. At most
  one reading day to check whether 2503.13155's embedding contains PS. That affects only framing, not M3.

## 4. Not done / could not check
- K(A1+++) at levels ≥ 2 was not computed: root multiplicities need a Peterson/Kac recursion. The statement "no PS or family
  factor" holds at levels ≤ 1 only.
- The full texts of 2503.13155, 1412.1715 and 2004.03363 were not read, only abstracts. "3 not derived" rests on the abstracts
  plus the SU(8) arithmetic.
- Borisov-Ogievetsky TMP 21 (1974) 1179 was not re-fetched (A3's record). Coleman-Wess-Zumino / CCWZ 1969 was not fetched
  (standard).
- No numeric check of the C5 hierarchy claim beyond the analytic equal-magnitude statement.
- Stage H / a6 files were not re-read. C_R ∝ 1 is taken from BRIEF.md.
- The LR-model costs (domain walls, D-parity) are UNVERIFIED specifics.
