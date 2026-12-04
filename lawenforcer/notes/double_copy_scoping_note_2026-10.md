# Colour–kinematics duality and the copy problem: a scoping read (14 October 2026)

*Exploratory, not pre-registered. Started from the session that wrote the 14 Oct gauge-bundle assessment. That
assessment named colour–kinematics duality (the BCJ double copy) as the one framework in which colour structure and
gravitational kinematics are interchangeable by theorem, and noted that it is absent from the record. Done inline (no
sub-agents). Nothing outside this folder was edited and nothing is committed.*

*Labels: [R] record (file and line or section); [L] literature, with how each source was read listed in §8 (full
text, abstract, or search snippet); [I] my inference; [C] computed in `working/dc_checks.py`, output in
`working/dc_checks_output.txt` (Codex 3.12 runtime, numpy).*

## 0. Short answer

**Verdict: CLOSED (new).** Colour–kinematics duality gives no mechanism by which a gauge group could inherit the
shape of the graviton's field-space metric. There are four reasons, each checked.

1. **The double copy is agnostic to the colour group by construction.**
   - Yang–Mills' homotopy algebra factorises as (colour Lie algebra) ⊗ (kinematic algebra), and the double copy
     replaces the colour factor wholesale by a second kinematic factor [L: 2102.11390 §1, §6.2].
   - Any Lie algebra works, so nothing is inherited by the colour factor or constrains it.
   - "Interchangeable by theorem" means only this: colour factors and kinematic numerators obey the same algebraic
     relations, so one can stand in for the other. The theorem relates the two roles (structure constants), not the
     two groups.
   - The kinematic algebras that fill the colour slot are infinite-dimensional and labelled by momenta.
2. **The double copy's own field-space metric is not the fibre's.**
   - The product of two Feynman-gauge gluon metrics, η⊗η, has inertia (10,6) on the fat graviton (g, B, φ). On Sym²
     it is exactly the DeWitt form at λ = 0, with inertia (7,3), whose compact form so(7)⊕so(3) is not Pati–Salam [C].
   - It differs from the de Donder metric G₋½, inertia (6,4), by exactly the dilaton: the rank-one term ½ tr⊗tr,
     which flips the sign of the conformal direction [C].
   - So the PS-type form belongs to the dilaton-free graviton. The double copy reaches that graviton only by
     projecting the dilaton out: through the choice of external polarisations at tree level, and through ghost
     fundamental matter in loops [L: 1611.07508; Johansson–Ochirov].
3. **Wherever a field-space symmetry meets a gauge group in the double copy, it is a global symmetry of one parent
   theory, of arbitrary size.**
   - The double copy's global symmetry contains the product of the parents' global symmetries, and only the maximal
     compact part of a U-duality group is visible [L].
   - A gauge group on the gravity side is a compact subgroup of a parent's flavour group, with dimension at most the
     number of vectors [L].
   - The closest hit is exact but empty. The record's majorant coset SO(6,4)/(SO(6)×SO(4)) is the scalar manifold of
     the double copy N=4 SYM ⊗ (pure Yang–Mills reduced from 8 to 4 dimensions). Its PS-type compact part is
     SU(4)_R × SO(4)_flavour (§4.3b).
   - That is the record's A2 restated in double-copy language: PS composite, at most 10 vectors against dimension 21.
     The 4 is a free choice.
4. **The variants that do constrain a gauge group never involve the graviton's field space.**
   - The twistor uplift of the self-dual sector selects (gauge group, matter) by a quartic trace identity [L: Costello].
   - [C] For Pati–Salam with 16s, that identity cancels the SU(4) quartic only at two families, never three.
   - The double-copy rule that a product colour group must have equal couplings applies to a parent theory whose
     colour is stripped.
   - What colour–kinematics duality does constrain is matter. Adjoint fermions force supersymmetry, hence gravitini.
     Yukawa matrices must generate a Euclidean Clifford algebra, which is definite and never (6,4) [L].

**Screens.**
- **S1.** It passes only because the double copy never relates colour to the graviton's field space. The zero
  centraliser extends to the fat graviton's field space, so(10,6), and to so(1,3)_L ⊕ so(1,3)_R [C].
- **S2 (strict K2).** EXCLUDED wherever adjoint fermions appear, because colour–kinematics duality then forces
  supersymmetry and so gravitini. The bosonic double copies are compatible but empty.
- **S3.** Reading the (6,4) form as a colour metric runs into Trap 1: an so(6,4) colour algebra has 24 wrong-sign gluon
  directions [C]. It also runs into Trap 3, since it is the identified reading.
- **S4.** Fails everywhere.

**Cheapest decisive check:** none recommended. §6 says what would reopen the route.

## 1. The question

The setting, all [R]:
- **The fibre.** The fibre V = Sym²T*ₓ carries the DeWitt forms G_λ. At λ = −½ the inertia is (6,4), and the compact
  stabiliser S(O(6)×O(4)) gives Pati–Salam with left–right parity.
- **The graviton's kinetic form.** G₋½ is the graviton's kinetic form in Feynman–de Donder gauge:
  T_k = −½⟨k,k⟩G₋½ (gauge_metric.tex prop:kinetic, l.409–437). V splits into a hyperbolic (4,4) block (the gauge plane
  N_k and a complementary null plane) plus the positive (2,0) graviton space (prop:structure, l.364–392).
- **The propagator.** In D = 4, G₋½ is its own inverse, so it is also the propagator numerator [C, §4.2].
- **Separation.** The Pati–Salam bundle is separate from the frame bundle, because the Lorentz centraliser in
  so(V, G_λ) is zero (restatement.tex prop:centraliser l.1179, cor:separate l.1197).
- **The copy problem.** Why does that separate bundle have the fibre's shape?

To count as a mechanism, the double copy would have to supply a statement in which O(6,4), the field-space group of
the de Donder graviton, or O(p,q) of the fat graviton, appears as a colour group or constrains one. For the copy
problem it would also have to pick out the compact form.

## 2. Record check (task 1)

**The grep.** The whole repository (spectral_route_2026-09/, restatement_paper/, gauge_metric_paper/, papers, gates,
tmp) was grepped for:
- double copy, BCJ, colour/color–kinematics, kinematic algebra, bi-adjoint, zeroth copy, fat graviton,
  Bern–Carrasco, Kawai–Lewellen, KLT;
- then, outside tmp/, Monteiro, O'Connell, Johansson, Carrasco, Mangan, Hopf algebra, area-preserving,
  self-dual Yang–Mills/gravity, Kerr–Schild, classical double copy.

**Result: no relevant hit.** The false positives were:
- a variable `KLt` in scripts/hfh_run.py and kkt_run.py;
- the monolith's own phrase "Kinematic algebra type" for the PS-type algebra (publication/monolith, l.18942);
- Lizzi–Mangano citations;
- Carrasco–Chemissany–Kallosh on inflation (cosmology_2026-10-10/BRAINSTORM.md l.363);
- a Z₃ Hopf algebra in spectral_algebra_paper/.

The double copy is new to the record.

The nearest items in the record, all [R]:
- **14 Oct A2: generalised geometry, DFT, the N=4 coset.** CLOSED-NEW
  (gauge_bundle_mechanisms_2026-10-14/working/A_intrinsic.txt l.168–229). Its item (e) found that the O(d,d) coset
  metric restricted to g is the λ = 0 DeWitt form, (7,3), and (10,6) with B. It added: "The programme's (6,4) needs
  lambda = -1/2, which in string frame arises only after mixing in the dilaton (Einstein frame) [I]". §4.2 below turns
  that inference into an exact statement.
- **14 Oct A4: BF, Cartan, MacDowell–Mansouri.** CLOSED-BY-RECORD.
- **13 Oct routes** (dynamics_options_2026-10-13/working/C_gauge_bundle.txt):
  - row 4, gauged SO(6,4): the Killing form gives ghosts;
  - row 17, HLS: the composite connection is DEAD.
- **BRAINSTORM 28 Sep §2.1 (Trap 1), "a check from the other side"** (l.127–132). Genuine scalar metric moduli have
  λ = +1/(d−2) > −¼. So "The PS type belongs to gravity's configuration space, never to a space of physical scalars."

## 3. The double copy, in the form needed here [L]

**BCJ.**
- Tree amplitudes are A = Σ_i c_i n_i / D_i, summed over cubic graphs. The colour factors c_i are built from f^{abc}.
- Colour–kinematics (CK) duality: the numerators n_i can be chosen to obey the same Jacobi relations as the c_i.
- Double copy: c_i → ñ_i gives gravity.
- Zeroth copy: n_i → c̃_i gives the bi-adjoint scalar, with U(N)×U(Ñ) symmetry. Its amplitude matrix is the inverse
  KLT kernel (0805.3993; 1309.0885).

**The homotopy form** (2102.11390 §1, §6.2).
- The factorisation: colour-stripping is a factorisation of Yang–Mills' L∞-algebra into a colour (gauge) Lie
  algebra factor tensored with a kinematic C∞-algebra, and it holds at the level of actions.
- The double copy: the colour factor g is swapped for a second copy of the kinematic factor, with a twisted tensor
  product.
- g is the ordinary colour Lie algebra, with nothing assumed about it. The only condition, in a footnote, is that the
  interactions involve nothing but f^{abc}: non-abelian DBI, with its d^{abc}, fails.

**Kinematic algebras.**
- In the self-dual sector, a diffeomorphism Lie algebra: the area-preserving diffeomorphisms (1105.2565; 2008.09603).
- Covariant colour–kinematics duality (2108.02276).
- A quasi-shuffle Hopf algebra generating all BCJ numerators (2111.15649).
- All of them are infinite-dimensional and labelled by momenta.

**The fat graviton.**
- H_μν, built from two gauge fields, contains the skinny graviton h, the dilaton φ (the trace of H) and B (the
  antisymmetric part).
- Separating them uses an auxiliary null vector q (1611.07508 §3).
- At the BRST level, ghosts are what separate the graviton from the dilaton (1807.02486).
- The gravitational symmetries follow from those of the two Yang–Mills factors plus a spectator bi-adjoint scalar
  (1408.4434).

## 4. Findings

### 4.1 The obstacle: agnosticism to the colour group is structural [L]

- **The colour group is a free tensor factor** (§3, 2102.11390), and it is replaced, not mapped. The graviton
  polarisation ε^μ ε̃^ν carries no colour index.
- **No group-specific input.** The numerators are required to carry only the generic algebraic properties of colour
  factors, never properties special to a particular group (BCCJR l.1184; SAGEX ch. 2 l.276). The duality is stated
  for theories with any continuous internal symmetry algebra (SAGEX l.64).
- **Compactness is never used.** The second copy's kinematic "colour" is non-compact and infinite-dimensional. A
  physical colour group is compact because of unitarity, not because of CK duality. So the double copy carries no
  information that could pick out the compact form of anything.
- **No inverse direction is known.** Five targeted searches (§8) found no paper that derives a colour group from
  gravitational kinematics, none that links the double copy to Pati–Salam, SO(10) or gauge-group selection, and none
  that connects the DeWitt metric or a field-space metric to the double copy. The
  nearest statements are infinite-N ones: U(N) at N → ∞ corresponds to w_{1+∞} (2209.00696), and self-dual gravity is
  self-dual Yang–Mills with an area-preserving-diffeomorphism algebra in place of colour (§4.3f).

### 4.2 The double copy's field-space metric against the fibre's [C, L, R]

All at a Minkowski point with mostly-plus η (`dc_checks.py` C1–C3).

| form | space | inertia | maximal compact | note |
|---|---|---|---|---|
| η (gluon, Feynman gauge) | ℝ^{1,3} | (3,1) | | p − q = 2 gluon states |
| η⊗η (fat graviton = product of two gluon metrics) | gl(4), dim 16 | (10,6) | SO(10)×SO(6) | p − q = 4 = graviton 2 + B 1 + dilaton 1 |
| η⊗η on Sym² | dim 10 | (7,3) | SO(7)×SO(3) | equals the DeWitt form G₀ exactly |
| η⊗η on Λ² | dim 6 | (3,3) | SO(3)×SO(3) | the B-field |
| G₋½ (de Donder graviton) | Sym², dim 10 | (6,4) | SO(6)×SO(4), Pati–Salam type | p − q = 2 polarisations; q = 4 = gauge parameters |

The Sym² and Λ² rows give p − q = 4 and 0, not 3 and 1, because the B-field's gauge symmetry is reducible. Only the
total, 4, is the physical count.

**The dilaton is the whole difference.**
- G₀ − G₋½ = ½ tr⊗tr: rank one, along the conformal direction, i.e. the dilaton. The conformal direction h = η has
  norm +4 under G₀ and −4 under G₋½ [C].

**Inverses** [C].
- inverse(G_λ) is the DeWitt form on upper-index tensors with λ' = −λ/(1+Dλ) (checked for D = 3 to 6).
- So G_λ is self-inverse iff λ = 0 or λ = −2/D. The fat form is self-inverse in every D; the de Donder form only in
  D = 4.
- The de Donder propagator numerator is co-G_{−1/(D−2)}. The fat numerator minus it is (1/(D−2)) tr⊗tr, the dilaton
  exchange (checked in D = 4 and 5).
- So in propagator language the double copy produces the PS-type numerator only after the dilaton exchange is
  subtracted. For external states at tree level this is a choice of polarisations, made with an auxiliary null vector
  (1611.07508 §3). In loops, Johansson–Ochirov do it with fundamental matter of ghost statistics (1407.4772) [L+C].

**How this fits the record** [R+I].
- This is A2(e) seen from the amplitude side.
- It is also exactly Trap 1's "check from the other side": adding one physical scalar along the trace direction moves
  the form from Pati–Salam type (6,4) to (7,3).
- So the double copy's natural object sits on the wrong side of λ = −¼.

**Symmetry** [C].
- The double copy's manifest group O(1,3)_L × O(1,3)_R rotates the two indices of the fat graviton separately. Only
  its diagonal preserves Sym²: dimension 6 out of 12.
- So the double-copy symmetry meets O(6,4) only in the diagonal Lorentz group, whose centraliser in so(6,4) is zero
  [C; R: prop:centraliser].
- The same holds on the fat graviton's field space. The centraliser of Lorentz in so(gl(4), η⊗η) = so(10,6) is zero,
  and so is that of so(1,3)_L ⊕ so(1,3)_R.
- For comparison, in gl the centralisers have dimensions 2, 4 and 1: the scalars on each irreducible piece, plus the
  Hodge star on Λ².
- So neither SO(6)×SO(4) nor SO(10)×SO(6) could act as colour on its field space without charging the graviton.

### 4.3 Where field-space symmetries meet gauge groups in the double copy [L]

**(a) Global symmetries are inherited** (BCCJR).
- At tree level the global symmetry group of a double copy contains the product of the parents' global symmetry
  groups, G ⊃ G₁ ⊗ G₂ (eq. (4.4)).
- U-duality groups have a linearised version only for their maximal compact subgroup, which is isomorphic to the
  on-shell R-symmetry (l.3733).
- Even for N=4 supergravity, extending the manifest compact group to the full non-compact U-duality group is stated to
  be open (l.4043).
- In the 3D magic square (1301.4176) the left and right SYM multiplets are labelled by the four division algebras.
  Tensoring them gives a 10-entry grid of 3D supergravities, again organised by the parents' algebras.
- So in the double copy the non-compact field-space group is the hard, non-manifest part. Its compact part is the
  product of the parents' global symmetries.

**(b) The record's majorant coset is a double-copy scalar manifold.**
- The construction (1511.01740 §6.2): the superamplitudes of N=4 Maxwell–Einstein supergravity with n_V vector
  multiplets are the double copy of N=4 SYM with pure Yang–Mills dimensionally reduced from D = 4 + n_V.
- The 4D scalar manifold is SO(6,n_V)/(SO(6)×SO(n_V)) × SU(1,1)/U(1). Eq. (6.19) writes it for n_V = n + 1 vector
  multiplets descending from five dimensions. For n_V = 4 this is the record's majorant coset [R: A2 (a)].
- Read through the paper's state map (Table 4):
  - The Pati–Salam-type compact part is SU(4)_R of N=4 SYM times the SO(4) flavour group of the four scalars of
    8-dimensional Yang–Mills reduced to 4D. It is the product of the two parents' global symmetries.
  - The 24 coset scalars are (6 N=4 scalars) ⊗ (4 reduced-YM scalars), the (6,4) bifundamental.
  - The ten vectors in the 10 of SO(6,4) are 6 graviphotons (N=4 scalars ⊗ gluon) and 4 matter photons
    (gluon ⊗ reduced-YM scalars). The (6,4) split records which parent supplied the scalar [I].
- Why it does not help:
  - SU(4)_R × SO(4) is a global symmetry, made local only as a composite connection [R: A2(b); row 17, HLS DEAD].
  - Pati–Salam (dimension 21) cannot be gauged with 10 vectors [R: A2(d); and (c) below].
  - SU(4) as an R-symmetry colours the gravitini [R: A2 S1, S3].
  - n_V = 4 is a choice: the same construction gives SO(6,n) for any n (S4).
  - The match with the fibre is numerology tied to D = 4 [I]. In n spacetime dimensions the fibre's inertia is
    (n(n−1)/2, n); the N=4 coset's is (10 − 4, n_V). They coincide only for n = 4 = n_V.

**(c) Gauge groups on the gravity side: Yang–Mills–Einstein double copies.**
- BCCJR l.3212: double-copying a gauge theory with a theory that has a global symmetry is expected to promote that
  global symmetry to a local one.
- In Yang–Mills–Einstein supergravities:
  - the gauge group is a compact subgroup of the Maxwell–Einstein isometry group, introduced through cubic scalar
    couplings of the bosonic parent (1408.0764);
  - in N=4 it is a compact K ⊂ SO(n) whose adjoint sits among the vectors (1511.01740 §6.1).
- This is a real case of a field-space symmetry constraining a gauge group, but it is the supergravity embedding
  rule:
  - In the n_V = 4, SO(6,4) theory it excludes Pati–Salam, since 21 > 10.
  - For n_V ≥ 21 Pati–Salam can be gauged, but the field-space group is then SO(6, n_V) and the link to (6,4) is gone.
  - Any compact group of small enough dimension works (S4). Verdict: OPEN-GENERIC.

**(d) Flavour–kinematics duality.**
- In the nonlinear sigma model, the target-space (flavour) group's structure constants play the colour role
  (1911.08490 for SU(N)×SU(N)/SU(N); 2102.11390 l.671). So a field-space symmetry can sit in the colour slot, but as
  a global symmetry of a sigma model.
- [I] A sigma model on the DeWitt fibre GL(4)/O(1,3) would have its field-space curvature in the Lorentz holonomy
  [R: restatement prop:holonomy l.1225], not in Pati–Salam.
- Only the majorant coset has Pati–Salam holonomy, and there Pati–Salam is the composite connection [R: HLS DEAD;
  BRAINSTORM §2.3, the EGMZ precedent].
- [I] Also, the graviton is not a sigma model on its fibre. Only the free de Donder term has that form.

**(e) The 2+1-dimensional "doppelgänger"** (2509.22350, §3.4 and §4).
- With gravity written as Chern–Simons theory of ISO(2,1), the double copy becomes a relabelling: colour indices are
  replaced by internal indices of the gauged Poincaré group.
- Solutions map only when they can be gauged into a Cartan subalgebra. The authors note that for some solutions no
  gauge puts them in a closed Poincaré subalgebra that maps to a subalgebra of a compact gauge group, so the
  equations map but the solutions need not.
- This is the most literal finite-dimensional "colour = gravity group" statement. The gravity group in it is the
  frame (Poincaré or Lorentz) group, not the fibre's O(6,4).
- In 4D the corresponding formulations are the record's A4 (BF, Cartan, MacDowell–Mansouri: CLOSED-BY-RECORD) [R].
- The map to a compact colour group runs only through commuting generators. That is rank data, which every gauge group
  of the right rank shares [I].

**(f) Where colour and kinematics really are the same algebra.**
- In the self-dual sector: SU(N) at N → ∞ corresponds to the area-preserving diffeomorphisms or w_{1+∞} (2209.00696;
  2008.09603).
- These algebras are infinite-dimensional, and no finite field-space group appears.

### 4.4 Variants that break the agnosticism [L, C]

**(a) The twistor uplift of the self-dual sector.**
- The condition (Costello 2111.08879 §1.2): the one-loop anomaly of the twistor theory cancels, with an axion, iff
  Tr_adj(X⁴) − tr_R(X⁴) = λ²(tr X²)². Here Tr is the adjoint trace, tr the fundamental trace, and R the matter
  representation.
- It holds for:
  - sl₂ (λ² = 8), sl₃ (9), so(8) (3/2) and all the exceptional algebras;
  - with matter, sl(N_c) with N_f = N_c and so(N_c) with N_f = N_c − 8.
- Related work:
  - Costello–Paquette (2201.02595) use such theories to compute 4D amplitudes from chiral algebras.
  - Bittleston–Sharma–Skinner (2208.12701) find the corresponding anomaly for self-dual gravity, cancelled by an axion.
  - Burns-space holography uses SO(8) (Costello–Paquette–Sharma, from search snippets).
- This is the one known setting in which the kinematic-algebra programme constrains the gauge group.

[C] The check against Pati–Salam:
- **Calibration.** On sl₂, sl₃ and so(8), and on SU(4) with N_f = 4. Counting each Weyl fermion once (w = 1)
  reproduces λ² = 6 there.
- **SU(4) × SU(2)_L × SU(2)_R with n_g families of 16:**
  - Tr_adj X⁴ = 8 tr A⁴ + 6 (tr A²)² + 8 (tr B²)² + 8 (tr C²)²;
  - tr₁₆ X⁴ = 4 tr A⁴ + 6 tr A²(tr B² + tr C²) + 2 (tr B²)² + 2 (tr C²)².
- **The single-trace term cancels only at two families.** The term in tr A⁴ cancels iff w·n_g = 2: two families
  (w = 1), never three.
- **One axion is not enough.** At two families the remaining double-trace form has rank 3 and is indefinite
  (eigenvalues −3.54, 4, 13.54).

Through the screens:
- It depends only on the gauge group and matter, so S4 fails.
- It never touches the graviton's field space.
- It concerns the integrability of a non-unitary self-dual truncation, not a consistency condition of the physical
  theory.
- Taken as a selection principle, it would disfavour Pati–Salam: SU(3) and SU(2) have no independent quartic Casimir
  [C], and SU(4) does.

**(b) Equal couplings for product groups** (BCCJR §5, Working Rule 2).
- To obtain a single graviton, all gluons must form one adjoint, so a parent gauge group with several semisimple
  factors must have all its couplings equal. The authors call this "the double-copy incarnation of the Equivalence
  Principle".
- This looks like g₄ = g_L = g_R, but it constrains a parent theory whose colour group is stripped.
- A gauge group on the gravity side, as in (c) of §4.3, gets its couplings from the bosonic parent's cubic couplings.
  [I: I did not check whether these may differ between simple factors.]
- Generic in any case.

**(c) Colour–kinematics duality constrains matter, not colour** (BCCJR).
- **Adjoint fermions force supersymmetry.** CK duality imposes the Fierz identity (2.78), which can be satisfied only
  in D = 3, 4, 6, 10, the dimensions where the theory is supersymmetric. Double-copied with gluons, such fermions give
  spin-3/2 fields, which need local supersymmetry (§2).
- **Yukawas must be Euclidean gamma matrices.** In a non-supersymmetric parent with adjoint scalars and fermions, CK
  duality forces {Γ^a, Γ^b} = −2δ^{ab} (eq. (5.42)): the Yukawa matrices generate a Euclidean Clifford algebra in
  D − 4 dimensions. The internal Clifford structure the double copy allows is therefore definite, with compact
  SO(D−4) flavour. It is never the (6,4) form that makes the fibre Pati–Salam.
- **The D = 14 case is numerology.** The magical N=2 double copies use D = 7, 8, 10, 14 with one fermion (1512.09130).
  The D = 14 = 4 + 10 case, with Spin(10) spinors, echoes the record's Y¹⁴ and its 16. But [I]:
  - its internal Clifford algebra is Cl(10,0), not the fibre's (6,4) or Y¹⁴'s (7,7);
  - its Spin(10) is a global flavour group;
  - D = 14 is one of four division-algebra cases.

**(d) The "universal double copy"** with d^{abc} colour structures (2601.09815) states no constraint on the gauge
group.

## 5. Screens

| screen | outcome |
|---|---|
| S1 graviton neutrality | Passes, but only because the double copy never relates colour to the graviton's field space: the graviton is colour-stripped. Any reading that did relate them would be the identified reading. The zero centraliser holds on the fibre (so(6,4)) and on the fat graviton's field space (so(10,6)), also for so(1,3)_L ⊕ so(1,3)_R [C] |
| S2 global form (strict K2) | EXCLUDED wherever the construction has adjoint fermions: CK duality forces supersymmetry, so gravitini (gauge-neutral fermions) appear [L]. Bosonic double copies (YM ⊗ YM, Johansson–Ochirov ghosts) are compatible but empty. Gravity-side fermions are colour-stripped, so gauge-neutral unless a Yang–Mills–Einstein gauging charges them through a flavour index; nothing ties (−1)^F to a central element [I] |
| S3 Trap 1 | The double copy's characteristic move fills the colour slot (a definite Killing form: p − q = dim g, no gauge directions) with a kinematic slot (indefinite, with its negative directions paired off by gauge modes: p − q = physical count) [C]. Reversing the move, i.e. putting the (6,4) form in a colour slot, gives non-compact so(6,4) colour with 24 wrong-sign gluon directions and no gauge redundancy to remove them [C; R: row 4]. A compact form needs a majorant, and the double copy has no means of choosing one. CK duality itself forces definite internal Clifford algebras (§4.4c) |
| S3 Trap 2 | Not engaged: there is no functional induced by fermions |
| S3 Trap 3 | Taking colour to be the graviton's field-space group is the identified reading (charged graviton). The composite routes (the N=4 coset; flavour–kinematics on the majorant coset) are the HLS/EGMZ path [R] |
| S4 genericity | Fails throughout. Any gauge group double-copies; any n_V gives SO(6, n_V); any compact group of dimension ≤ n_V can be the Yang–Mills–Einstein group; the twistor criterion depends only on gauge group and matter. Nothing distinguishes the metric bundle from a generic left–right-symmetric PS model |
| S5 supply and cost | Supplies nothing for the PS bundle: no existence or topology, no connection dynamics beyond ordinary Yang–Mills in a parent theory, no couplings for a gauge group on the gravity side, no D5, no scales |

## 6. Verdict

**CLOSED (new)** as a mechanism for the copy problem.

| strand | verdict | decisive reason |
|---|---|---|
| CK duality and kinematic algebras as the source of a colour group | CLOSED-NEW | the colour Lie algebra is a free tensor factor, which the double copy replaces (2102.11390); kinematic algebras are infinite-dimensional |
| fat-graviton field space (g, B, φ) | CLOSED-NEW; sharpens A2(e) | its form is λ = 0, (7,3) on Sym² and (10,6) with B; the PS-type (6,4) form needs the dilaton removed; zero Lorentz centraliser in so(10,6) |
| inherited global symmetries; N=4 SYM ⊗ (YM reduced from 8D) | CLOSED-BY-RECORD (A2), plus a dictionary entry | the PS-type compact part is SU(4)_R × SO(4)_flavour, global and composite; n_V is free; at most 10 vectors |
| Yang–Mills–Einstein double copies (gauge group from a field-space isometry) | OPEN-GENERIC | any compact group with dimension ≤ n_V; Pati–Salam needs n_V ≥ 21, which loses (6,4) |
| flavour–kinematics duality | CLOSED-BY-RECORD (HLS, A3) | the fibre's holonomy is Lorentz; Pati–Salam appears only as the majorant coset's composite connection |
| 2+1D doppelgänger | CLOSED-BY-RECORD (A4) | the gravity group is the frame group; compact colour is reached only through Cartan data |
| twistor-anomaly selection | OPEN-GENERIC, and Pati–Salam fails it | depends only on gauge group and matter; three-family Pati–Salam does not cancel the SU(4) quartic [C] |
| CK constraints on matter (supersymmetry for adjoint fermions; Euclidean Clifford Yukawas) | CLOSED-NEW | the internal Clifford algebra is definite; gravitini violate strict K2 |

**Cheapest decisive check: none recommended.**
- What would reopen the route: a theorem that, in some double copy L ⊗ R, the colour algebra of one parent must equal
  a field-space symmetry of the other parent's kinematic sector, or its compact form.
- No such theorem appears in the two reviews read in full (BCCJR 1909.01358; SAGEX ch. 2, 2203.13013) or in the
  targeted searches (§8).
- It would also contradict the factorisation L_YM = g ⊗ Kin with g free.
- If an exhaustive literature claim is wanted, a two-hour INSPIRE sweep would settle it: search the citations of
  2102.11390 and 2509.22350 for gauge-group constraints. The prior is very low.

## 7. Side results worth a line in the record (none applied)

1. **The double copy's field-space form is the λ = 0 DeWitt form:** (7,3) on Sym², (10,6) with B. The PS-type (6,4)
   form belongs to the dilaton-free graviton. In D = 4 both are self-inverse, and they differ by the dilaton exchange
   ½ tr⊗tr [C]. This turns A2(e)'s "only after mixing in the dilaton" into an exact statement.
2. **The zero-centraliser obstruction extends to the double copy's field space.** No internal symmetry of the fat
   graviton's covariant field space commutes with Lorentz (in so(10,6)), nor with so(1,3)_L ⊕ so(1,3)_R [C].
3. **The record's majorant coset is a double-copy scalar manifold.** It is the scalar manifold of N=4 SYM ⊗ (pure
   Yang–Mills reduced from 8 to 4 dimensions). Its PS-type compact part SU(4)_R × SO(4)_flavour is the product of the
   two parents' global symmetries [L: 1511.01740 §6.2 and Table 4, with I]. This is a dictionary entry to put beside
   A2's N=4 remark, if that remark is written up.
4. **A curiosity, not physics.** Costello's twistor criterion rejects three-family Pati–Salam, because SU(4) has an
   independent quartic Casimir [C].

## 8. How each source was read; what is not verified

**Full text** (pdftotext; grepped, and read at the passages cited):
- Bern, Carrasco, Chiodaroli, Johansson, Roiban, *The duality between color and kinematics and its applications*,
  1909.01358, read at:
  - l.1184: numerators carry only generic colour-factor properties;
  - §2: the Fierz identity (2.78) and D = 3, 4, 6, 10; spin-3/2 fields;
  - l.3212: global symmetry becomes local;
  - §4.1–4.3: eq. (4.4); the U-duality compact part (l.3733); l.4043;
  - §5: Working Rule 2 (equal couplings); eq. (5.42) (Euclidean Clifford algebra).
- Chiodaroli, Günaydin, Johansson, Roiban, 1511.01740:
  - §6.1: compact K ⊂ SO(n) gaugings;
  - §6.2 and Table 4: N=4 Maxwell–Einstein supergravity = N=4 SYM ⊗ (YM reduced from D = 4 + n_V); eq. (6.19).
- Luna, Monteiro, Nicholson, Ochirov, O'Connell, Westerberg, White, 1611.07508 §3: the fat graviton; the dilaton as its
  trace; the null vector q.
- Borsten, Jurčo, Kim, Macrelli, Saemann, Wolf, 2102.11390 §1 and §6.2: the factorisation g ⊗ Kin; the double copy
  replaces g; the f^{abc} footnote; l.671 on flavour–kinematics.
- Moynihan, Reichenberg Ashby, White, 2509.22350: introduction, §2.2, §3.4, §4.
- SAGEX review ch. 2, 2203.13013: grepped, read at l.64 and l.276 (generic algebraic relations only) and l.866–869
  (the two gauge groups are identified; matter constraints).

**Partial full text:**
- Costello, 2111.08879: the ar5iv HTML, first ~100k characters (§1.2, footnotes 3–4, §2.2, §2.4).

**Abstract only:**
- 0805.3993 (BCJ)
- 1105.2565 (Monteiro–O'Connell)
- 2108.02276 (Cheung–Mangan)
- 2111.15649 (kinematic Hopf algebra)
- 1408.4434 (Yang–Mills origin of gravitational symmetries)
- 1301.4176 (magic square)
- 1407.4772 (Johansson–Ochirov)
- 1408.0764 (N=2 MESG/YMESG double copies)
- 1212.1146 (N ≤ 4 supergravity one loop)
- 1512.09130 (magical and homogeneous N=2)
- 1309.0885 (CHY, bi-adjoint scalar)
- 1807.02486 (BRST ghost story)
- 1911.08490 (Low–Yin)
- 2008.09603 (heavenly double copies)
- 2201.02595 (Costello–Paquette)
- 2202.06972 (geometry–kinematics duality)
- 2208.12701 (Bittleston–Sharma–Skinner)
- 2209.00696 (Guevara)
- 2601.09815 (universal double copy)
- 2608.26242 (review of quantum self-dual theories)
- 1912.03110 (Reiterer)
- 2211.16405 (homotopy proceedings)

**Search snippets only:**
- the Costello–Paquette group list as relayed in 2302.14292 (Fernández), and the "N_f = N_c, λ² = 6" case, which
  agrees with my [C] calibration;
- Burns-space holography with SO(8) (2208.14233, 2306.00940);
- the negative results, from five searches: no paper linking the double copy to Pati–Salam, SO(10), gauge-group
  selection, an inverse double copy, chiral Standard Model matter, or the DeWitt or any field-space metric.

**Not verified, or from memory:**
- whether the simple factors of a Yang–Mills–Einstein gauge group may carry different couplings;
- flavour–kinematics duality for general symmetric cosets: Low–Yin's abstract covers only SU(N)×SU(N)/SU(N) and
  SO(N+1)/SO(N), so §4.3(d) on the fibre and the majorant coset is my inference.
