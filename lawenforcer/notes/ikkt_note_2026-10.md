# The IKKT kill test (9 Oct 2026)

*Structural kill test, time-boxed to one day. Run on the user's 9 October decision ("lets test for 1 - the ikkt"), after
the deeper-theory discussion of 9 Oct (`../minimal_rep_2026-10/NOTE.md` is the previous note in this line). Sections 0
and 1 were written before any computation. Scripts and their `*_run1_output.txt` logs sit next to this note. Nothing here
edits a paper, canon/, START_HERE.md or PAPERS.md, and nothing is committed.*

## 0. The question

**KILL TEST.** Can the IKKT (type IIB) matrix model be the deeper theory of the metric bundle? That is: can its
symmetry breaking leave Pati-Salam as an internal symmetry acting on one chiral family (4,2,1) + (4bar,1,2), alongside a
separate four-dimensional spacetime, so that its one fixed action would supply the dynamics the fibre cannot?

**Why the question arises.**
- The fibre's tangent space V = R^{6,4} with the DeWitt form, and its Clifford module, match IKKT's content: ten bosonic
  matrices and a sixteen-component fermion.
- As complex algebra both are so(10,C) with its 16, and SO(10) ⊃ SO(6) x SO(4) sends 16 -> (4,2,1) + (4bar,1,2) and
  10 -> (6,1,1) + (1,2,2).
- IKKT's central dynamical question is which of its ten directions extend into an emergent spacetime, i.e. how SO(10),
  or SO(9,1), breaks.

**Two ways IKKT could produce Pati-Salam.**
- **M1, rotation.** The dominant matrix configuration separates four of the ten directions as spacetime. The rotations
  of the other directions act internally on the fermions. This is the mechanism that uses the content match.
- **M2, branes.** Stacks of 4, 2 and 2 branes give U(4) x U(2) x U(2) through their multiplicities, with chiral
  bifundamentals where the stacks intersect. This does not use the content match.

**What counts.**
- **PASS (M1)** needs a real form of the ten directions (signature (p,q), p + q = 10, including (9,1), (10,0) and the
  fibre's (6,4)) and a choice of four directions forming a spacetime of Lorentzian signature such that:
  1. the residual internal symmetry acting on the four-dimensional fermions contains su(4) + su(2) + su(2), acting
     trivially on spacetime;
  2. the four-dimensional fermions include sixteen Weyl fermions in (4,2,1) + (4bar,1,2) of it;
  3. the internal group is compact (no ghosts);
  4. no published IKKT dynamics excludes the needed breaking pattern.
- **CLOSED (M1)** if items 1-3 fail for every real form and every choice of four directions, or item 4 fails.
- **M2** is judged separately:
  - OPEN-GENERIC if brane-stack Pati-Salam realisations exist in the matrix-model literature but use none of the
    fibre's structure, so that the bundle can only filter them;
  - a derivation would need the fibre to fix the stacks.
- **A variant beyond IKKT** is recorded but not tested: fourteen directions, i.e. four spacetime directions plus the
  ten fibre directions, as in the metric bundle's total space of signature (7,7) with a 64-component Majorana-Weyl
  fermion.

**Expectation, written before computing.** CLOSED for M1, at 90 %. The rotations that commute with the rotations of a
four-plane in so(10) form so(6) (dimension 15), while Pati-Salam has dimension 21.

## 1. Method

- **C1, algebra (exact, explicit gamma matrices).**
  - Build Cl(p,q) for every signature with p + q = 10 by multiplying q of ten Euclidean gamma matrices by i.
  - For each choice of four spacetime directions (k of positive sign, 4 - k negative), compute three things:
    - the centraliser of the spacetime spin algebra inside spin(p,q): its dimension and its compact part;
    - whether the spacetime signature is Lorentzian;
    - the decomposition of the chiral 16 under spin(spacetime) x centraliser, with multiplicities.
  - Check, for each split, whether the centraliser can contain a Pati-Salam algebra, and record the four-dimensional
    fermion content.
  - Cross-check on the programme's own Cl(6,4) gamma matrices (`scripts/fst_check2.py`, read as
    `../e_series_2026-10/ke10_common.py` reads them).
- **C2, dynamics (literature, recorded).** Which breaking patterns the published IKKT studies find, in Euclidean and
  Lorentzian signature, and whether any study finds four extended directions with SO(6) left.
- **C3, branes (literature, recorded).** Matrix-model Pati-Salam realisations: do they use the rotation group, or brane
  multiplicities? Does anything in them depend on the fibre?
- **Verdict** per section 0. Results are appended below, verdict first.

## 2. Results (9 Oct 2026)

### Verdict

**M1 (rotation): CLOSED.**
- **The internal symmetry.** C1 covers every signature (p,q) with p + q = 10 and every choice of four spacetime
  directions: 35 cases. In each one the symmetry left acting on the fermions is a real form of so(6), of dimension
  15. It is never the 21 of Pati-Salam.
- **The fermions.** On each spacetime chirality the chiral 16 becomes one irreducible block, 2-dimensional on
  spacetime and 4-dimensional internally. That is four Weyl fermions in a 4 of the so(6)-type algebra, never sixteen
  in (4,2,1) + (4bar,1,2).
- **The fibre's own form.** With (6,4), no Lorentzian choice leaves a compact internal group: k = 1 gives so(5,1) and
  k = 3 gives so(3,3).
- **The published dynamics** lands in the same place. The Lorentzian studies, 2011 to April 2026, find three expanding
  spatial directions plus time, six compact directions, and at most SO(6) left over. *13 Nov (`../upstream_frameworks_check_2026-11-13/NOTE.md` §2, checked by its referee): in the deformed runs of 2026 (arXiv:2604.19836, 2604.25564) the added fermion and boson mass terms themselves break SO(9) to SO(6) × SO(3) and suppress most of the six small directions; the spontaneous step is only SO(5) → SO(3). So the six compact directions there are largely imposed. M1's closure rests on the algebra and is untouched.*
- **In one line:** the two su(2) factors of Pati-Salam are used up as the rotation group of the emergent spacetime.

**M2 (branes): OPEN-GENERIC.**
- Matrix-model constructions with Pati-Salam-type groups exist. Orbifold matrix models list SU(4) x SU(2) x SU(2)
  among their endpoints, and intersecting fuzzy branes give Standard-Model-like chiral spectra.
- In all of them the gauge group comes from brane multiplicities, chosen as a vacuum, not from the rotation group.
  Nothing depends on the fibre, so the bundle could only filter them.

**Consequence.** IKKT is not the deeper theory of the metric bundle in the sense of the content match.
- A Pati-Salam family with a separate spacetime needs all ten fibre directions internal plus four spacetime
  directions. That is fourteen directions: the bundle's own total space.
- No supersymmetric matrix model exists there; IKKT's supersymmetry needs exactly ten directions.
- A (7,7) version keeps the fibre's non-compact internal so(6,4), which is Trap 1. A compact version, signature
  (3,11) or (13,1), gives up the fibre's signature. Neither was tested.

### C1 in detail (`ikkt_split_algebra.py`, run 1)

**Checks on the setup.**
- The Clifford relations hold to 1e-12 in all eleven signatures.
- The programme's own Cl(6,4) gamma matrices (`scripts/fst_check2.py`) give the same five (6,4) rows, and gamma_F
  equals their ten-gamma chirality up to sign.

**A Lorentzian spacetime with a compact internal group** occurs only in four cases:
- (9,1) with k = 3, and its mirror (1,9) with k = 1: standard IKKT;
- (7,3) with k = 1, and its mirror (3,7) with k = 3.

In all four the internal algebra is so(6).

**For the fibre's (6,4):**

| k | spacetime signature | internal algebra |
|---|---|---|
| 0 | (0,4), Euclidean | so(6,0), compact |
| 1 | (1,3), Lorentzian | so(5,1) |
| 2 | (2,2) | so(4,2) |
| 3 | (3,1), Lorentzian | so(3,3) |
| 4 | (4,0), Euclidean | so(2,4) |

**Every half of the 16, in every case,** has internal irrep dimension 4 with multiplicity 2 and spacetime irrep
dimension 2 with multiplicity 4, with joint commutant 1.

**With all ten directions internal** (no spacetime among them), the 16 under so(6) + so(4) is (4,2,1) + (4bar,1,2).
The commutant is 2, and the 8 + 8 states have equal so(6) and so(4) chiralities, i.e. gamma_F = +1. The family exists
only when none of the ten directions is spacetime.

### C2: dynamics (literature, from abstracts and proceedings)

**Euclidean IKKT** breaks SO(10) to SO(3).
- Found first by the Gaussian expansion method (arXiv:1007.0883, 1108.1293).
- Confirmed by complex Langevin (arXiv:2002.07410, JHEP 06 (2020) 069).

**Lorentzian IKKT**, in order:
- Kim-Nishimura-Tsuchiya (arXiv:1108.1540, PRL 108 (2012) 011601): SO(9) breaks to SO(3).
- The Pauli-matrix structure of the expanding space was traced to an approximation (arXiv:1904.05914).
- With a Lorentz-invariant mass term or gauge fixing (arXiv:2404.14045, 2407.03491), and then with a
  supersymmetry-motivated deformation at N up to 128 (arXiv:2604.19836, April 2026): smooth (3+1)-dimensional
  expanding spacetime with six compact directions. *13 Nov: largely imposed by the deformation; see the 13 Nov note at the summary above.*
- Brandenberger-Pasiecznik (arXiv:2409.00254) discuss the origin of SO(9) -> SO(3) x SO(6).

No study found here uses the (6,4) real form or ends with Pati-Salam.

### C3: branes (literature)

- **Orbifold matrix models** list SU(4) x SU(2) x SU(2), SU(4)^3 and SU(3)^3 as endpoints (arXiv:1002.2606; review
  arXiv:1008.2049; arXiv:1204.6498).
- **Intersecting branes in IKKT:**
  - Standard-Model-like chiral content (arXiv:1107.0265);
  - an extended Standard Model with nu_R and a Majorana singlet (arXiv:1401.2020);
  - squashed CP^2 branes with Higgs and Yukawa couplings (arXiv:1803.07323).
- In all of them the gauge group is fixed by brane multiplicities chosen as a vacuum. The fibre plays no role.

### Against the expectation

CLOSED for M1, as expected at 90 %. The decisive facts are the centraliser dimension (15 against 21) and the spinor
count (four Weyl fermions, not sixteen).

### What it means

- **The content match was a coincidence of the complexified algebra.**
  - IKKT's 16 is the spinor of the whole ten-dimensional space it lives in.
  - The metric bundle's 16 is an internal index, carried in addition to a four-dimensional spinor index.
- **Options 1 and 2 of 9 Oct merge.** Matrix models can host Pati-Salam only as string theory does, through branes, and
  the bundle is then at most a filter.
- **Not tested:** the fourteen-direction (7,7) model, for the reasons given above. *13 Nov: tested (Test M14, `../upstream_frameworks_check_2026-11-13/NOTE.md` §7; refereed once): CLOSED (computed), by wrong-sign internal scalars under a non-compact global so(6,4); the single-spinor Yang–Mills fermion term vanishes identically. Only (7,7) was tested; (13,1) has no Majorana spinor.*
