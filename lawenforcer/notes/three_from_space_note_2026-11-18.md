# Scoping TFS: three families from the three spatial directions? (18 Nov 2026, side session)

Author, 18 Nov: "i like the 3 spatial dimensions angle - its this kind of simple connection that might yield results.
3 spatial dimensions has been structurally insightful in the past, such as how the 3 colors relate to 3 spatial
dimensions."

**REFEREED 19 Nov (`working/REFEREE_TFS.txt`; Parts 2 and 3 MAJOR). `DISPOSITIONS_TFS.txt` takes precedence over
this note. Withdrawn there: "three copies of one chirality" (the net chiral count is the signature, one); "the
connection gives Euler-type counts" (it contributes nothing: the cohomology bundle is trivial); the weight put on the
count of three (it is the record's "colour is half of six"). The body, sections 0-9, is as refereed and not
corrected.** Originally: scoping, exploratory, not registered, unrefereed. One computation (`working/tfs_check.py`, output
`tfs_check_output.txt`). Tags: [C] computed here; [H] hand argument; [R] the record. My hand arguments were corrected
by referees many times this week; the grade below is a prediction until it is refereed. Internal note.

## 0. Result (prediction: CLOSED in the direct form, for one structural reason)

A family index has to commute with the Pati-Salam group and with the Lorentz group. Anything built from the three
spatial directions fails one of the two. Colour could be tied to space because colour acts INSIDE the internal space;
a family index has to act in the commutant, and the commutant is empty.

## 1. What was computed [C]

- Under an observer's rotations, V = 1 + 1 + 3 + 5: the spin-2 part is positive (5,0), the spin-1 part (the shift
  components) is negative (0,3), the two scalars have signature (1,1). So the positive six is 5 + 1 and the negative
  four is 3 + 1.
- The half-spin 16 under the same rotations is 2 x (spin 2 + spin 1), as in the record [R: vertical spinor bundle,
  17 Nov]. The multiplicity that the rotations leave free is TWO (commutant of dimension 8 = 2^2 + 2^2), not three.
- Commutant of so(6,4) on the 16: scalars only. Commutant of so(6) + so(4): one scalar on each of (4,2,1) and
  (4-bar,1,2). Centraliser of the rotations in so(6,4): one generator (the boost-like mixing of the two scalars).
  There is no room for a family index inside the Clifford module of V.
- Colour and the rotations: no complex structure on the positive six commutes with all three rotations. So the
  rotation algebra lies in NO colour su(3): the colour triplet is not a triplet of the rotation group. Rotations
  about ONE axis commute with three independent antisymmetric maps of the six, which is the record's statement that
  the complex structure of D5 fixes a spatial axis [R: Scoping EMJ, 15 Nov].

## 2. Why the direct forms fail [H]

1. *A three with a spatial index* (spatial vectors, self-dual two-forms, the shift components): the field
   (Weyl spinor) x (three) has spins 3/2 + 1/2 under the physical rotations. It is one spin-1/2 field and one
   spin-3/2 field, not three spin-1/2 fields. Three Lorentz-identical families need a multiplicity space on which the
   Lorentz group acts trivially.
2. *A three inside the internal space* (the shift components 3 of the negative four): it is not stable under K; the
   K-stable completion is the four, and 16 x 4 gives triplets of the weak groups, exotics [R: the 144, 13 Nov].
3. *A three from a Clifford extension* (add the three spatial directions to V): spinor multiplicities are powers of
   two. Adding R^3 gives multiplicity two (Pauli spinors); adding TX gives the 64 with multiplicity two
   [R: worldline note, 18 Nov]. Three is never the dimension of a spinor module.
4. *An internal copy of the rotation group acting on families*, SO(3)_F, identified with space only at a point or an
   initial moment: this is a declared horizontal symmetry plus a soldering. The soldering is closed in the record
   [R: 9 Oct, 12 Oct, 29 Oct]; a horizontal SO(3)_F with a flavon to split the masses adds inputs
   [R: flavour scoping 10 Oct; Test Y].

## 3. The contrast with colour [H, C]

The record's link between colour and space is a count: the positive six of V are six metric components, and colour's
three is half of six once a complex structure is chosen. It is not that colour is the rotation triplet (computed
above: it cannot be). And it works because so(6) acts ON V. Families are different in kind: they must commute with
everything that acts on V.

## 4. What this leaves [I]

- The three of space cannot be a family index as a representation. It could still enter as a COUNT: an index or a
  number of solutions (for example a number of zero modes on a background that the three directions fix). The
  record's 13 Nov structural point already says three must be a dimension, an index, or squeezed between bounds;
  this note removes "a dimension of a module of the rotation group".
- Not examined: any index-type count; non-identical families (three different modules, such as the
  spin content 2 x (2 + 1) of the 16 itself, which has no threefold structure either); families from three
  different observers or three null directions.

## 5. Limits

Section 2 is by hand. The record was checked by search and from the memory notes, not by re-reading the closures
named. Nothing is added to any paper.

## 6. Part 2: three as a count (author, 18 Nov: "Yes, scope it"). UNREFEREED.

Computation: `working/tfs_index.py`, output `tfs_index_output.txt` [C]. Arguments by hand [H]. Prediction of the
grade: NO MECHANISM, with one narrowing and one observation.

**Record first [R].** The counting route (27 Oct) closed anomaly-type counts: additive, so at best "k divides N".
The topology review (25 Sep) found that topology projects and never selects. Neither examined Euler-type counts.

**The narrowing [H].** A count that is to serve as a family number must be blind to rotations and to K.
- An index of a Dirac or Dolbeault operator on a space on which a connected group acts is a representation of that
  group. On the spaces fixed by the spatial directions it returns spin modules: k+1 on the sphere, the symmetric
  powers of the triplet on CP^2. Three occurs once, and it is the triplet itself: Part 1 again.
- The Euler number is different: a connected group acts trivially on harmonic forms. So Euler-type counts
  (harmonic forms, or supersymmetric ground states) are the only counts of this kind that give identical copies.
- Odd-dimensional spaces give zero. Zero modes on defects in space (walls, strings, monopoles) count a winding
  number, which is declared, and are localised on the defect.

**The table [C].** Euler numbers of the compact spaces that the three directions or the internal structure fix:
sphere of spatial axes 2; frames 0; CP^2 3; flags of three-space 6; CP^3 (the complex structures on the positive
six, i.e. the choices of colour su(3)) 4; complex structures on the negative four 2; pure spinors 16; K-reductions
(compact dual) 20; the orbit of the D5 vacuum 0.

**The observation [C, I].** Three occurs once, for CP^2, and CP^2 is two things at once: the complex directions of
three-space (equivalently unordered pairs of null directions), and the lines in colour space. Its Euler number is
three because the Euler number of the projective space of C^N is N. So the only count of this kind that gives three
says "the family number equals the number of colours, equals the number of spatial directions". Under
baryon-minus-lepton number CP^3 splits into a point and a CP^2, 4 = 1 + 3.

**Why it is not a mechanism [H, R].**
1. It needs the fermions to be differential forms on a compact four-dimensional CP^2 (three harmonic forms, all of
   even degree, so three copies of one chirality), or the ground states of a supersymmetric particle on it. The first
   is a Kaluza-Klein space, which the record has closed in every form tried [R: 27 Sep]; the second needs
   supersymmetry [R: K2 screen 11 Oct; field-space supersymmetry 18 Nov].
2. Nothing in the framework makes CP^2 a space that fields live on. Colour is unbroken, so CP^2 is not a vacuum
   orbit. The space that IS a vacuum orbit of the D5 type has Euler number zero.
3. The table contains 2, 3, 4, 6, 16 and 20. A choice among them is a declaration. This is the numerology risk.

**Outside the framework, from memory, not checked [L].** Models with SU(3)_L x U(1) ("331") cancel anomalies only
when the family number is a multiple of the number of colours, with non-identical families. That is the one known
mechanism of the type "family number = colour number". SU(3)_L is not a subgroup of the Pati-Salam group.

**Left open.** Whether a count of Euler type can arise without a compact space or supersymmetry (for example as the
Euler number of an orbit that the metric section itself traces out); whether "non-identical families" has any form
inside so(6,4). Neither examined.

## 7. Part 3: does the connection give Euler-type counts? (author, 19 Nov). UNREFEREED.

Author: "if we assume the connection, wouldnt it give euler type counts?" Computation: `working/tfs_grass.py` [C].

**Yes, in this form [H].** Given the principal K-bundle, every compact space F on which K acts gives an associated
bundle over spacetime with fibre F. The cohomology of the fibres is a bundle of rank equal to the number of harmonic
forms on F, and because K is connected it acts trivially on it: the bundle is canonically trivial and K-neutral. So
"matter valued in the fibre cohomology of F" gives chi(F) identical copies (when all classes have even degree),
blind to K and to the Lorentz group, without the fields depending on extra coordinates. Strictly this needs only the
structure group; the connection enters when the copies are to be told apart (below).

**CORRECTION to section 6.** "Three occurs once" was wrong. It holds for the spaces listed there. Allowing
unoriented planes there is a second, and it is K-homogeneous:
- the two-planes in the positive six, Gr_2(R^6) = SO(6)/S(O(2) x O(4)): Euler number 3, harmonic forms in degrees
  0, 4, 8, one each [C for the Euler number; Betti numbers quoted from the standard result].
- Other real Grassmannians tied to the structure: two-planes in three-space 1; in the negative four 2; in the spin-2
  five 2; in all ten (compact form) 5; four-planes in ten 10.
- For K-homogeneous spaces with connected stabiliser three is impossible (the values are 96 divided by a Weyl-group
  order). CP^2 needs the structure group already reduced to colour.

**What the second space is [I].** A two-plane in the positive six. One natural source: for a graviton moving along a
given direction, its two polarisations span a two-plane in the spin-2 five, inside the positive six. Not examined
further; this identification is mine and untested.

**A structure that comes with it [H, I].** The cohomology of either space is a truncated polynomial ring, 1, p, p^2
with p^3 = 0. Multiplication by p is a nilpotent map on the three copies that raises the degree. With a connection,
p is represented by a curvature four-form. So the three copies are not interchangeable: they carry a grading 0, 1, 2
and a raising map tied to the curvature. Whether that gives anything like a mass hierarchy is not examined.

**What is still declared [H].**
1. That matter is valued in the fibre cohomology at all. This multiplies the 16 by three; it does not derive the 16.
2. Which space: the table offers 1, 2, 3, 5, 10 among Grassmannians alone.
3. The record's coset-space reduction (O14, 28 Oct) is the neighbouring construction; it lets fields depend on the
   coset and landed on model-building. The cohomology form is not the same thing and was not examined there (by the
   memory note; the note itself was not re-read).

## 8. Part 4: test of the two-planes candidate (author, 19 Nov: "Yes, test it"). UNREFEREED.

Computation: `working/tfs_planes.py`, output `tfs_planes_output.txt` [C]. The prediction in the script header was
written before the first run: A holds, B fails the quark mixing. Outcome: as predicted, with one surprise (V_us).

**A. What the two-planes are [C].**
- Every maximal null subspace N of V has a positive two-plane as its physical plane, N-perp meet V_+, and every
  two-plane of the positive six arises (N is the graph of an isometry from the negative four onto a four-plane of
  the positive six; the physical plane is the complement). So Gr_2(V_+) is the space of physical planes of all
  maximal null subspaces. This uses only structure S8 already has. Checked on 50 random null subspaces.
- For the gauge planes of actual covectors k the physical plane is the plane of the two transverse traceless
  polarisations, the same for k and its spatial reverse. These planes form a two-parameter family, a projective
  plane, inside the eight-dimensional Grassmannian. Its Euler number is ONE, not three.
- So my reading of section 7 is half right. The three counts the physical planes of all maximal null subspaces,
  most of which are not gauge planes of any covector. The gravitons alone give one. The step from the projective
  plane to the whole Grassmannian is the step from the rotations to an independent K: the same step as assuming the
  connection.
- Found in passing: u (.) covectors is not the negative four (its signature is (1,3)), and an observer's rotations
  fix the K-reduction only up to one parameter, a mixing of the two scalars. The tests above do not depend on it.

**B. What the ring does [C, H].** Premise (declared, mine): Yukawa couplings are Y(u,v) = integral of u v a over the
fibre, with a = y0 + y1 p + y2 p^2 in the ring. Then in the basis 1, p, p^2
    Y = [[y2, y1, y0], [y1, y0, 0], [y0, 0, 0]],
three parameters per sector, fixed by the three masses up to signs, so the mixing is predicted.
- The form survives normalising the kinetic terms by the Hodge norms (Vol, 1, 1/Vol): y2 -> y2/Vol,
  y1 -> y1/sqrt(Vol). A generic a with a small volume gives masses 1 : Vol : Vol^2, a geometric hierarchy.
  The data are roughly of that shape, (y1/y2)^2/(y0/y2) = 0.2, 1.7, 1.4 for up, down, leptons, but the "volume"
  differs by ten between up (0.003) and down and leptons (0.03).
- Quark mixing with real parameters, best sign choice: |V_us| 0.226 (observed 0.225), |V_cb| 0.13 (observed 0.04),
  |V_ub| 0.015 (observed 0.004). The same at M_Z and at 2e16 GeV. V_us comes out; V_cb and V_ub are too large by
  three to four. The real texture FAILS.
- Not tested: complex parameters (then about nine real parameters for ten observables); the lepton mixing.

**Limits.** The quark and lepton masses are quoted from memory of standard tables, not re-read; only ratios enter.
The Yukawa premise is mine. In the Pati-Salam setting one bidoublet gives equal up and down textures and no mixing,
so two channels are needed, as the record already knows. The Betti numbers and the ring structure of the
Grassmannian are quoted, not derived.

**Grade (prediction).** The count is real and K-natural. The physical reading gives three only with an independent K.
The simplest use of the ring structure gets the shape of the hierarchy and V_us and fails V_cb and V_ub. No mechanism;
one structure worth a referee's read.

## 9. Part 5: the ring texture with complex parameters (author, 19 Nov: "Try complex texture"). UNREFEREED.

Computation: `working/tfs_complex_quick.py` (40 starts per mass set), output `tfs_complex_quick_output.txt` [C]. The
full run (`tfs_complex.py`, 400 starts) had not finished when this was written; its output, if present, supersedes.
Prediction in the script header before the run: chi^2 > 10.

- Quark sector, 9 physical parameters (6 magnitudes, 3 phases) for 10 observables (6 masses, three mixing moduli, J).
- Best chi^2: 115 with inputs at M_Z, 150 with inputs at 2e16 GeV.
- The fit reaches the mixing (|V_us| 0.224, |V_cb| 0.043, |V_ub| 0.0038, J of the right size) only by making the up
  quark 17 to 24 times too heavy and the strange and down quarks 25 to 35 per cent too light.
- With J left out (9 observables, 9 parameters) chi^2 is still 110 to 149. So the tension is between the masses and
  the mixing moduli, not the CP phase: the texture cannot hold the observed mixing with the observed up-quark mass.
- **The complex ring texture FAILS for the quarks**, with the caveats: 40 starts only; inputs from memory; tolerances
  mine (up quark 30 per cent); one texture per sector with a common family basis and nothing else.

What this closes: "Yukawa couplings are an element of the fibre cohomology ring, one per sector" as the reading of
the three copies. What it does not close: the count itself; other uses of the grading (for example two channels per
sector, as the Pati-Salam setting needs anyway, which doubles the parameters and predicts little).

## 10. Part 6: the ring texture in the lepton sector (author, 19 Nov: "we can run the lepton-mixing test"). UNREFEREED.

**REFEREED 19 Nov (`working/REFEREE_LEP.txt`, MINOR). `DISPOSITIONS_LEP.txt` takes precedence over this section: the
fit reproduces; delta = 0 is disfavoured at 2.3 to 2.9 sigma and is not a sharp prediction; against 75 comparable
textures this is the only one that fits (about 1 per cent); A1-like, novelty not established; not evidence. The body
below is as refereed and not corrected.**

Main session. Scripts `working/tfs_leptons.py`, `tfs_leptons_enum.py`, `tfs_leptons_point.py`, each with its output.
Not covered by `DISPOSITIONS_TFS.txt`, which predates this section. Inputs FROM MEMORY, not re-read (charged-lepton
masses at M_Z; oscillation values of the size of NuFIT 5); tolerances mine; no running of the neutrino parameters.

**Premise (declared).** Charged leptons M_e = T(a) and light neutrinos m_nu = T(c), both the ring texture of
section 8B in one family basis. Lemma [C, and by hand]: T(a) = P L(a) with the L's commuting, so a seesaw of ring
textures is the ring texture of d^2/R; the premise therefore covers type I with ring Dirac and Majorana matrices.

**Prediction before the run (in the script header): the real texture FAILS. OUTCOME: THE PREDICTION WAS WRONG.**
- Real parameters: 4 (two ratios per sector) for 6 observables (two charged mass ratios, r = dm21/dm31, three
  angles). Normal ordering: chi^2 = 0.57. Inverted ordering: no fit at all (real or complex).
- Enumeration [C], independent diagonalisation: the charged masses fix a up to 2 inequivalent sign branches; r and
  s12^2 then fix c up to 3 solutions each. Six inequivalent solutions, each predicting s13^2 and s23^2. Five miss
  (s13^2 0.018 to 0.165, s23^2 0.06 to 0.57). ONE gives s13^2 = 0.0217 (observed 0.0222 +- 0.0007) and
  s23^2 = 0.454 (observed about 0.45 to 0.57): a = (-0.0263, 0.1905, 1), c = (0.3245, -0.7279, 1).
- At that solution everything else is fixed: normal ordering; masses 2.7, 9.0, 50.2 meV, sum 62 meV;
  m_bb = 0.27 meV; CP conserved with cos(delta) = +1, i.e. delta = 0; lower octant.
- Rough chance of one hit among six by accident, with my windows and a uniform spread: about 6 per cent at three
  sigma on s13^2, about 2 per cent at one sigma. A grid over the direction of c gives 0.5 per cent of the r-band
  for this branch and none for the other.

**Against it.**
1. The same texture FAILS for the quarks (section 9, refereed), and in a Pati-Salam setting the sectors are not
   independent. A reading in which leptons obey it and quarks do not needs a reason.
2. delta = 0 is, from memory, disfavoured by current fits for normal ordering (best fits near 180 to 230 degrees);
   how strongly is NOT checked. This may already exclude the one solution.
3. The texture in the basis p^2, p, 1 has vanishing (1,1) and (1,2) entries, close to a known class of two-zero
   neutrino textures (from memory: Frampton-Glashow-Marfatia class A1, which also gives normal ordering and a small
   m_bb). Novelty not checked.
4. The foundation (three copies from the fibre cohomology) is a declaration, per T3 and T1 of the dispositions.
5. Six solutions, windows and inputs of my choosing: the look-elsewhere estimate is crude.

**Added after the referee's read (19 Nov, UNREFEREED, not covered by `DISPOSITIONS_LEP.txt`): the complex texture
with delta.** Script `working/tfs_leptons_delta.py`; NuFIT 6.0 inputs as read by the referee. Prediction in the script
header before the run: with complex parameters delta and the octant are free. OUTCOME: WRONG AGAIN. With delta and
s23^2 pinned on a grid and the other five observables fitted (40 starts per point):
- chi^2_min = 0 only for |delta| up to about 40 degrees with s23^2 <= 0.47 (at s23^2 = 0.50: up to about 20 degrees);
- it rises steeply beyond: 16 to 134 at 60 degrees, hundreds at 80, thousands at 120 to 180;
- s23^2 = 0.56 (upper octant) is excluded at every delta (chi^2 above 300).
So the complex texture still predicts: delta within about 40 degrees of ZERO (either sign; the sign convention is not
fixed by the texture), the lower octant, m_1 between 1.9 and 2.9 meV and m_bb about 0.3 meV. delta = 180 degrees, the
CP-conserving value the fits prefer, is impossible for it. This sharpens L3 of the dispositions: delta = 0 exactly is
a declaration, but |delta| <~ 40 degrees is a consequence. Limits: numerical search, not a proof; the steep rise is
smooth in delta, which argues against optimiser failure; charged masses from memory. The comparison with the data
needs the NuFIT 6.1 chi^2 tables (evaluated next).

**Against the NuFIT 6.1 tables (19 Nov, UNREFEREED).** Script `working/tfs_nufit61.py`, output
`tfs_nufit61_output.txt`; the two normal-ordering table files (www.nu-fit.org, v6.1) are in `working/nufit61_data/`,
downloaded with the author's approval. "With" / "without" = with / without the tabulated atmospheric chi^2.
- NuFIT 6.1 best fits: s12^2 0.308, s13^2 0.0225, s23^2 0.47, delta about -150 degrees (delta = 180: 0.8 to 1.0).
- The angle relation passes: at the best-fit s12^2 the real texture gives s13^2 = 0.0222 (measured 0.0225,
  one-sigma range 0.0219 to 0.0230); Delta chi^2 in the (s13, s12) projection 0.03 to 0.11.
- REAL texture (delta = 0, s23^2 = 0.457): Delta chi^2 = 10.2 with, 6.9 without, in the joint (s23^2, delta)
  projection. For two parameters that is about 2.7 and 2.1 sigma. Disfavoured, not excluded.
- COMPLEX texture (region |delta| <= 40 degrees, lower octant): the best point of the region is delta = -35 to -40
  degrees, s23^2 = 0.465, with Delta chi^2 = 3.7 with and 3.2 without, about 1.4 sigma for two parameters. That point
  is at the EDGE of the texture's region (texture chi^2 about 1 there), so the combined figure is about 4 to 5.
  The data prefer delta near -150 to 180 degrees, which the texture cannot reach.
- So: the texture is in mild tension with the present data through delta alone, and a measurement of delta near 180
  degrees or of the upper octant would exclude it. Approximations: two-dimensional projections, nearest grid point,
  sums of projections ignore correlations; the label reading (TByes = with atmospheric tables) is mine.

**Grade (prediction, mine were wrong twice in this note): an unexpected fit, a few-per-cent coincidence, with sharp
predictions (ordering, delta, octant, m_bb, sum of masses). Not evidence until refereed.**

> REFEREED 19 Nov (MINOR): DISPOSITIONS_Q.txt TAKES PRECEDENCE over everything in sections 11-13 and the last two blocks of section 10 (four statements below are wrong as written).

## 11. What the texture is, in invariant terms (main session, 19 Nov; author: "check whether they point to anything"). UNREFEREED.

Script `working/tfs_texture_form.py` [C]. No physics claim; a description of the object that fitted.
- The pairing P of the ring (the anti-diagonal form) is a real symmetric form of signature (2,1) on the family space.
  This is the same 2 + 1 as T1 of DISPOSITIONS_TFS (the signature of the intersection form).
- In that three-dimensional Lorentzian space, with l a NULL covector and m a unit covector orthogonal to l,
      T(a) = a0 g + a1 (l m + m l) + a2 l l .
  So the texture is: the metric, plus the "gauge directions" l (.) xi with xi orthogonal to l. The third gauge
  direction, l (.) n with n the conjugate null covector, is absent; it is the one with non-zero trace.
- Equivalently g^-1 T(a) is a single Jordan block with one eigenvalue a0: an operator that is self-adjoint for the
  indefinite form, commuting for all sectors, and maximally non-diagonalisable. With respect to the indefinite form
  the three families are degenerate; the hierarchy and the mixing come only from the nilpotent part, measured with
  the positive norm of the kinetic terms.
- Resemblances inside the programme [I, not results]: a null covector and the planes k (.) xi are S8's central
  objects; operators self-adjoint for an indefinite form with a separate positive norm are S4's setting. Here they
  appear on a three-dimensional FAMILY space of signature (2,1), which the programme does not contain. Nothing in the
  record supplies such a space (searched: so(2,1), Jordan block, Kerr-Schild, Segre, horizontal).
- Not checked: whether this form is known in the flavour literature (a horizontal SO(2,1) or a null-vector spurion);
  whether the quark failure has a reading in these terms.


## 12. Three follow-up checks on the texture (19 Nov 2026; UNREFEREED, one agent each)

Author, 19 Nov: "lets do all 3." Reports: `working/q1_family_space/REPORT_Q1.txt`, `working/q2_literature/REPORT_Q2.txt`,
`working/q3_quarks/REPORT_Q3.txt`. None of the three has had a second read. Nothing here is to be cited in any paper.

**Q1. Is there a natural three-dimensional space with a form of signature (2,1) and a null direction in the programme?
FOUND-BUT-CHARGED.** Several exist (Sym² of span{k, n}; Λ²₊; Y = span{kk, η, nn} with the canonical nilpotent map
X_k: h → h(k,k)η − tr(h)kk, X³ = 0, self-adjoint at λ = −½; and others), but every one carries a Lorentz action, a K
action, or both, so none can be a family space (section 2 and DISPOSITIONS_TFS: a family index must commute with both).
Only cohomology rings are blind, and those are the closed route of sections 3 to 5. The ring R[p]/(p³) and the pair
(g, [l]) of section 11 are the same datum. The resemblance to the gauge planes of S8 is loose. Using any of these
spaces would need five declarations.

**Q2. Is the texture in the literature? CLOSE VARIANTS ONLY.** The exact texture in both sectors was not found. The
neutrino half alone, with diagonal charged leptons, is texture A1^II of Dev and Raj (arXiv:2006.12019), which is not
viable at three sigma. The nearest class is the "parallel hybrid textures" of Dev, Gupta and Gautam (arXiv:1009.5501).
Inoue and Yamashita (hep-ph/0005178, SU(1,1)) obtain a dependence on i + j without the zeros. A literature search by
one agent does not establish novelty; the must-cite list is in the report.

**Q3. Does the quark failure have a natural reading in the terms of section 11? ABSORBS.** Twenty-one families fitted
at M_Z and at 2×10¹⁶ GeV, with the inputs and tolerances of the TFS referee; the engine reproduces the refereed base
values (114.70 and 149.91).

- Moving the down sector's null direction fails in every form: real (41.3 on nine observables), complex angle (49.7),
  SO(3,C) with eleven parameters (47.9), Hermitian with U(2,1) (48.6). The stabiliser of l (null rotation, boost) is
  absorbed into the ring parameters, so only the position of the null direction on the conic is new. With the masses
  held exactly the floor on |V_ub| survives: 0.0168 against 0.0037 observed.
- Two channels in one flag are the base texture (T is linear in a). The Kerr–Schild double a₀g + a₂ll + c₂nn decouples
  one family and fails by structure.
- The one thing that fits is the missing gauge direction l⊙n, the trace-carrying one, added in BOTH sectors:
  T + a₃(ln + nl) = [[a₂, a₁, a₀+a₃], [a₁, a₀, 0], [a₀+a₃, 0, 0]], det = −a₀(a₀+a₃)². Invariantly: T − a₀g is any
  pure-gauge direction l⊙ξ of the null covector; the base texture is the sub-case ξ ⊥ l. It unties the (1,3) entry
  from the determinant, which is what the base texture could not do. Given to the down sector only it fails (61 to 72).
- In its general complex form this has 12 parameters for 10 observables: no prediction (and at 2×10¹⁶ GeV still
  χ² = 3.2). With real coefficients and one relative phase (9 parameters, Jacobian rank 9) it leaves one relation, and
  the relation is met at M_Z (χ² = 0.0094; 3.50 at 2×10¹⁶ GeV). This is NOT counted as a passed prediction:
  (i) null test: of 42 random fake data sets 36 per cent fit with χ² < 1 and 10 per cent as well as the data;
  (ii) the relation predicts any one observable from the other nine only to 9 to 45 per cent, on 5 to 31 branches
  (J = 3.2×10⁻⁵, range 2.1 to 3.4, observed 3.1; the upper end is the unitarity ceiling);
  (iii) "real with one phase" is a declaration; (iv) the agent mis-counted the family as 10 parameters and noticed the
  relation only afterwards.
- **Cost to the leptons.** With a₃ in both lepton matrices, as the quarks need, θ₁₃ is free at fixed θ₁₂, the upper
  octant is reached and δ = 180° is reached: every prediction of section 10 is lost. With a₃ in the charged-lepton
  matrix only, the θ₁₃–θ₁₂ relation is lost. Keeping the lepton predictions therefore needs a fourth declaration
  (trace direction present for quarks, absent for leptons) on top of the three of DISPOSITIONS_LEP L6.
- Aside from the same script: for the COMPLEX base texture with s₂₃² left free, s₁₃² = 0.030 and 0.040 are reached
  exactly at the observed s₁₂². So the θ₁₃–θ₁₂ relation belongs to the real texture, or to the complex one with s₂₃²
  also given.
- Pre-registration: 17 of 22 held; three wrong in the same direction (families with 10 or 11 parameters predicted to
  fit, all fail: the parameter count does not decide).
- Not verified: no minimum is shown global (the two optimisers disagree; quoted values are upper bounds); the null
  test depends on the fake-data ranges; whether the extended texture is known in the literature (very likely).

**Where the line stands.** The lepton fit stands alone as the refereed one-per-cent coincidence. The quark failure has
a clean description (the trace gauge direction is needed) but no prediction, and the repair removes the lepton
relations unless declared away. One computation is left that could change this: a joint Pati–Salam fit with the lepton
matrices TIED to the quark ones through the (1,2,2) and (15,2,2) Clebsch factors, null-tested before the result is
read (REPORT_Q3 section 9). Not run.


## 13. The joint Pati–Salam fit with the leptons tied to the quarks (19 Nov 2026; UNREFEREED, one agent)

Author, 19 Nov: "let's do 1 first and then see where we stand". Report: `working/q4_joint_ps/REPORT_Q4.txt`.
**Verdict: TIED-FIT-FAILS.** Not to be cited in any paper.

Form: two Yukawa channels A, B (a (1,2,2) and a (15,2,2)), each in the extended span of ONE null flag, with
M_u = A + B, M_d = r(A + ρB), M_e = r(A − 3ρB), M_νD = A − 3B. With one Yukawa matrix per channel this is the general
form (|r|, |ρ|, arg ρ free). Thirteen observables before any neutrino input (six quark masses, three charged-lepton
masses, three CKM moduli, J), at 2×10¹⁶ GeV and at M_Z. Parameter counts by Jacobian rank agree with the hand counts.

| sub-case | par / obs | χ² 2×10¹⁶ | χ² M_Z | null test (2×10¹⁶) |
|---|---|---|---|---|
| A, B complex | 16 / 13 | 13.7 | 5.9 | not run |
| real, both vev phases | 12 / 13 | 38.6 | 19.9 | real data rank 17 of 25 |
| real, phase in up vevs | 11 / 13 | 38.6 | 19.9 | real data rank 26 of 49 |
| real, phase in down vevs | 11 / 13 | 123.9 | 169.0 | real data rank 38 of 49 |
| all real, CP-even only | 10 / 12 | 12.6 | 39.6 | not run (J = 0) |
| base ring, complex | 13 / 13 | 197.4 | 175.7 | not run |
| base ring, real | 10 / 13 | 200.2 | 187.0 | not run |

- The null test was run before the real-data fit. The tied family is NOT a generic absorber (0 to 13 per cent of fake
  data sets below χ² = 4, against 36 per cent below 1 for the untied quark fit of section 12). So the tie makes the
  texture checkable; it is checked, and the real data are fitted no better than typical fake data.
- Where it fails: m_u about 2.5 times too large and m_d about half its value, the pattern of the failing variants of
  section 12. Charged-lepton masses are always fitted.
- Leptons: M_e inherits the trace term at full size (a₃/a₀ ≈ −1.1 to −1.3), so the refereed lepton solution of
  section 10 is not inside the tied family at its best point. The seesaw keeps the two zeros of the extended texture
  (symbolic). With M_R in the full extended span, m_ν is an arbitrary extended matrix and every lepton prediction is
  gone; with M_R in the ring, the neutrino data are not fitted at the stage-1 point (χ² 31 and above).
- Not verified: no minimum is shown global (the solvers failed part of their closure tests; all χ² are upper bounds,
  the complex 16-parameter case most of all); charged-lepton masses at 2×10¹⁶ GeV are from memory (3 per cent
  tolerance); the neutrino stage is thin (one point per sub-case, no null test); the four-Yukawa form with conjugate
  bidoublet couplings (no tie at all) was argued, not run.

**Where the line stands after sections 12 and 13.** As a texture for quarks, alone or tied to the leptons in
Pati–Salam, the ring texture and its one natural extension are closed. The real lepton fit of section 10 stands alone
as a refereed coincidence at about one per cent, with no origin in the programme (section 12, Q1) and no consistent
extension to the quarks. DO NOT RE-OFFER the tied Pati–Salam fit.
