# Scoping PSH: the vacuum as a fossil of the primordial shear (16 November 2026)

> **Status after Test LSB, 16 Nov (read this first).** §5 below supersedes §0, §2 and §4 where they differ.
> - The kinematic result of §1 was already in the record: `RESULTS_2026-09-18_framed_observer.md` (an observer with an
>   axis supplies the complex structure; the rotation about the axis is Q_em + ½(B−L) plus a colour Cartan). The record
>   also had a shear hypothesis in September, stopped in `RESULTS_2026-09-18_core_and_shear_followup.md`. My statement
>   that the idea was "not in the record" was wrong: I had searched the notes and not the route's RESULTS files.
> - The hand-over mechanism of §2 FAILS at tree level (Test LSB, stage 0), and its sign claim is REFUTED.

*Author, 16 Nov: "my personal belief is that the different kind of idea will come from whatever structure existed at
the big bang", then "i like the shear idea - lets take a more detailed look at it." Files: `working/shear_check.py`
and its output. No brief was frozen: this is an exploratory scoping. Not refereed. Nothing outside this folder was
edited. Tags: [R] record, [C] computed here, [A] short argument here, [I] inference, [S] speculation.*

## 0. Short answer

- **The idea in one line.** Scoping EMJ found that the vacuum datum, read in spacetime terms, is an oriented spatial
  axis and a shear, and filed that as an obstruction because space has no preferred axis. A generic big bang does have
  one: near the singularity the geometry is anisotropic, with principal axes and a dominant shear.
- **What the shear determines** [C, A]. Take an axis n and an axisymmetric shear about it, the data of a Kasner epoch
  with two equal exponents. The orthogonal complex structures on the fibre that commute with the observer's majorant
  and respect the datum's symmetry are finitely many: 32, eight in each of the four classes of EMJ's table. Up to the
  symmetries of the datum, and with the sign of the shear given, two per class remain. Every one of them is the
  complex structure of a D5 vacuum or of its parity mirror. There is no E-type or spread-type member.
- **So EMJ's conditions K1 and K2 are met by an anisotropic beginning** [I]. K1 asked for a canonical complex
  structure and found none among rotation-invariant structures. K2 objected that every candidate picks a direction.
  A primordial shear is not rotation-invariant, and it picks the direction physically and only for a while. EMJ noted
  this branch in general terms (l.56-57, l.112-113) and did not test it.
- **The hand-over, K3, still stands, and I can now say why more sharply** [A]. In the separated reading the metric is
  a Pati–Salam singlet whatever its shape. The U(8) of BIG's Lemma `dat:lem:U8` acts on internal indices only, so it
  commutes with the Dirac operator on any spacetime background with the gauge fields off. Fermion loops in an
  anisotropic universe therefore still cannot tell D5 from E. Gravity alone carries no hand-over.
- **A candidate hand-over** [S; the record lists the template and never tested it]. A gauge-field background locked to
  space, A^a_i = φ δ^a_i for SU(2)_R, as in gauge-flation, identifies isospin axes with spatial axes while keeping
  space isotropic. In that background the shear enters the triplet's mass matrix directly (§2), as a term of
  quadrupole form whose sign is the sign of the shear. For one sign it favours the rank-one triplet, the charge half
  of D5; for the other, the charge-breaking competitor. No coupling is added: the term comes from the gauge kinetic
  term.
- **What it does not do.** It covers the isospin half only; the colour half needs an analogue for SU(4) (§3). It is
  transient: the term vanishes when the shear decays, so persistence is unsolved. The locked background is itself a
  declared item. **On the count this is RELOCATES at best.**
- **Why it may still be worth a real test** [I]. It is the first candidate in the record where the sign that selects
  the vacuum is tied to a property of the early universe (which axis contracts) and not to a coupling.

## 1. What a shear determines

Setting as in EMJ and S7 §5.4: g Lorentzian, u a unit timelike vector, the DeWitt form at λ = −½, and the observer's
majorant θ_u with negative space span{ĝ, h₀ᵢ} and positive space span{ℓ̂, five spatial shears}. An orthonormal basis
adapted to an axis n = e₃:

| Rotation charge about n | In V₋ | In V₊ |
|---|---|---|
| 0 | ĝ, h₀₃ | ℓ̂, β₊ (the axisymmetric shear) |
| ±1 | h₀₁, h₀₂ | σ₃₁, σ₂₃ |
| ±2 | — | β₋, σ₁₂ |

- A complex structure that commutes with θ_u and with rotations about n preserves each of the five planes and is a
  quarter turn on each. That gives 2⁵ = 32 [C: all verified orthogonal, θ_u-commuting, rotation-invariant; the
  invariant subalgebra has dimension 5].
- On each, J ĝ = ±h₀₃ and J ℓ̂ = ±β₊: EMJ's axis and shear are the Kasner axis and the Kasner shear.
- Classes [C]: the Pfaffian signs on V₋ and V₊ split the 32 into four classes of eight, EMJ's four. A rotation by π
  about a perpendicular axis, n → −n, permutes the list within each class. A spatial reflection exchanges the two V₋
  classes, left and right.
- Up to n → −n there are four per class; with the sign of the shear given, two per class.
- Every θ_u-commuting J is the complex structure of a pure spinor in one of the four Pati–Salam blocks, so of D5 or
  its mirror [R, EMJ l.41-42, l.66].
- A single shear, as a vector of V₊, has stabiliser so(5) in so(6), not su(3) ⊕ u(1) [C]. The shear alone does not
  break colour to the Standard Model; the complex structure does, and it uses the axis and the pairing of all five
  planes.
- For a generic Kasner epoch, with three distinct exponents, the datum's symmetry group is finite and the same
  counting gives finitely many candidates built on the three principal axes [A, not enumerated].

**Parity.** The datum does not choose between left and right. That is a spontaneous choice or needs a chiral
ingredient. The record's tests with exact parity already find the pair {D5, mirror} degenerate.

**Rotation as a charge.** On the pure spinor the rotation about n has charge q = ½(ε₁ + ε₂ + 2ε₃), with the three
signs of the charged planes; q = 0 for 8 of the 32 [C]. For those the vacuum is invariant under rotations about n
with no compensating gauge rotation; for the rest the unbroken rotation is a diagonal of a spatial rotation and an
internal charge. This is the "locking" signature that the record's literature note F9 of 22 Sep describes, and it
matches the framed-observer result of 18 Sep [R, not re-read here].

## 2. A hand-over through a locked gauge background [S, A]

- **Template** [R]: `missing_ingredients_2026-09-22/working/A3_literature.md` F9 lists Jackiw–Rebbi, Hasenfratz–'t
  Hooft, colour–flavour locking and gauge-flation, and says "no locking mechanism was found" in the record.
- **Mechanism.** Let the SU(2)_R gauge field have the background A^a_i = φ δ^a_i. It breaks spatial rotations times
  SU(2)_R to the diagonal, so space stays isotropic. For a scalar Δ in a representation of SU(2)_R with generators
  T_a, the kinetic term gives the mass term

      g_R² φ² g^{ij} Δ† T_i T_j Δ .

  With an anisotropic spatial metric, g^{ij} = δ^{ij} − 2σ^{ij} to first order in the shear, this is

      g_R² φ² [ j(j+1) |Δ|² − 2 σ^{ij} Δ† T_i T_j Δ ] .

- **On the triplet** (j = 1), for a shear axisymmetric about n, σ^{ij} T_i T_j is proportional to T_n² − ⅔. So the
  components with T_n = ±1 and T_n = 0 are split, with a sign set by the sign of the shear. In the record's language
  the Majorana triplet is S ∈ Sym²(C²): S of rank one is the T_n = ±1 state for some n, and S invertible, the
  charge-breaking competitor, is the T_n = 0 state. So one sign of the shear favours rank one along the Kasner axis.
- **What supplies the sign.** Which Kasner axis is the odd one, and whether it contracts or expands. No coupling.
- **Not checked.** The normalisation and sign conventions above; whether the uniform term j(j+1)|Δ|² destabilises the
  triplet; the back-reaction of the shear on the locked background; the same computation on the full decuplet.

## 3. What is missing

1. **The colour half.** D5 against E is a statement about colour and isospin together. The analogue would need a
   background that ties the five spatial shears to SU(4), through the six-dimensional V₊, where the complex structure
   pairs ℓ̂ with the shear. I have no candidate. Without it the mechanism gives the left–right-model form of the
   datum, the charge half, which is the form Li's sign takes there [R, BIG `sup:sub:transfer`].
2. **Persistence.** The term is proportional to the shear, which decays as the universe isotropises. Afterwards the
   lock applies again: a healthy fermion-induced action spreads the Majorana mass. A fossil needs the choice to be
   frozen by something else, and the record's dichotomy says a non-energetic rule only selects among local minima.
3. **The locked background is declared.** Gauge-flation needs its own potential and initial condition. On the count
   it replaces one discrete datum by a background and a sign of the shear.
4. **The separated reading.** The background A^a_i = φ δ^a_i is a dynamical soldering: it ties an internal index to a
   spatial one by a field value, not by identification. The record closes soldering as an identification (9 and 12
   Oct). Whether those closures cover a soldering by a vacuum value was not checked.
5. **Observation.** A background of this kind sources chiral gravitational waves in the published models [I, from
   memory of the literature; not checked]. If the scale is m_R this is far beyond reach.

## 4. What a real test would be

One frozen question, about a day:

> In the declared content, with an SU(2)_R background A^a_i = φ δ^a_i and a Bianchi I metric, does the one-loop
> potential for the Majorana field have D5 as its minimum for one sign of the shear, against the S-invertible
> decuplet, E and the sextet? And what is left when the shear is switched off?

Pass conditions to fix in advance: the sign is set by the shear alone; E is not degenerate with D5; and something
survives at zero shear, or the test is recorded as "transient only".

Before that: check the two soldering closures against a vacuum-value soldering, and re-read the framed-observer result.

## 5. Test LSB, stage 0 (16 Nov; frozen brief, unrefereed)

*Author: "Yes, set it up". Files: `BRIEF_LSB.txt` (sha256 6f29dc61…dbddb, hashed before the run;
`working/FREEZE_WITNESS_LSB.txt`), `working/lsb_stage0.py` and its output. The brief states that its expectation was
derived while it was being written, so the test was not blind.*

**Verdict: LSB-FAIL-SEXTET. LSB-DECUPLET is not met either. The sign claim of §2 is REFUTED.** Stage 1 (loops) is not
run.

Setting: SU(2)_R background A^a_i = φ δ^a_i, spatial inverse metric diag(a, a, b) with axis n, mass operator
g_R² φ² g^{ij} t_i t_j on the whole of Sym²(C⁸), energies in units of g_R² φ².

| b/a | sextet | E | D5 along n | D5 transverse | S-invertible (T_n = 0) |
|---|---|---|---|---|---|
| 1/100 | 0 | 1.005 | 1.01 | 1.505 | 2 |
| 1/4 | 0 | 1.125 | 1.25 | 1.625 | 2 |
| 1 | 0 | 1.5 | 2 | 2 | 2 |
| 4 | 0 | 3 | 5 | 3.5 | 2 |
| 100 | 0 | 51 | 101 | 51.5 | 2 |

1. **The sextet is always lowest** [C]. It is an SU(2)_R singlet, so the background gives it no mass, and every
   decuplet state is raised. This is theorem T3 (A) at work: a positive mass proportional to a Casimir puts the
   decuplet above the sextet.
2. **E is below D5 at every b/a** [C]. E has a quarter of its norm in the sextet.
3. **Even on the decuplet alone the shear does not select rank one** [C, A]. For b < a the lowest space is the
   twenty-dimensional T_n = ±1 space times all of colour. It contains D5 along n, and also S = diag(α, β), which is
   invertible. For a generic Kasner metric the lowest state is a single "Cartesian" spin state, an invertible S: the
   charge-breaking competitor.
4. **Why** [A]. A shear is a quadrupole: even under reversal of the axis and under time reversal. The rank-one
   triplet state has a non-zero expectation of T_n: it is a dipole. A quadrupole term can split T_n² but can never
   favour T_n = +1 over −1 or over their mixtures. My §2 identified "T_n = ±1" with "rank one" and "T_n = 0" with
   "invertible"; that was wrong, since invertible S occurs in both.

**What the failure says about the idea** [I].
- The vacuum datum needs an arrow, not only an axis. EMJ's own wording is "an oriented spatial axis", and the
  framed-observer construction uses the helicity of the rotation about the axis. A shear supplies an axis without an
  arrow. §1's count is right, but its 32 structures differ exactly by such sign choices, which the shear cannot make.
- The cosmological object with an arrow is vorticity, a rotation of the early universe, not shear. In a background
  locked to space a rotation would act as a term linear in T_n, of the right kind [S, not computed]. Vorticity decays
  and is tightly bounded today; whether a primordial one is admissible was not examined.
- The sextet problem is separate and would remain: any spatial gauge background raises charged scalars by a Casimir.
  A temporal background has the opposite sign and is the record's charge-rewarding background, closed there on
  Gauss's law.
- So the shear idea, in the form tested, is CLOSED at tree level. What survives is the kinematic dictionary (already
  the record's) and one sharpened requirement: the big-bang structure must carry a handed, directed datum.

## 6. Correction to §5, and the Wick rotation (16 Nov, later; unrefereed)

*Author: "is it possibly related to the wick rotation? we could otherwise test the idea and see if it holds up".*

**Correction.** §5 item 4 and its reading say the datum "needs an arrow" and that a shear "can never" select the
vacuum. That is too strong.
- The two states with T_n = +1 and T_n = −1 are both D5 vacua, related by n → −n. Choosing between them is a
  spontaneous choice and needs no arrow.
- What the quadrupole term does not do is separate those two from their mixtures diag(α, β), which are invertible S.
  That separation is quartic: it is Li's sign in its triplet form.
- So the correct statement is: for b < a the shear narrows the decuplet to the T_n = ±1 space, and Li's sign is still
  needed inside it. No input is removed. The sextet result and LSB-FAIL-SEXTET are unaffected.

**The Wick rotation: what the record already has** [R].
- `RESULTS_2026-09-18_finite_wick_rotation.md`: the Euclideanisation of the finite Dirac operator is the Clifford lift
  of the observer's polarisation, χ₋ = Γ₆Γ₇Γ₈Γ₉. Rotating V₋ by i instead destroys J-reality.
- `RESULTS_2026-09-18_euclideanisation_uniqueness.md` (with its 16 Oct banner): the polarisations of the DeWitt form
  that are Euclideanisations are exactly the observer ones, a local theorem for ultralocal data. So the Wick rotation
  is the majorant, and Pati–Salam is its stabiliser.
- EMJ, table E2: a complex structure I on Euclidean spacetime, with the time direction u, gives the axis n = Iu and
  hence a D5-class structure up to signs; but the twistor sphere of such I has no section, and nothing canonical picks
  one. Woit's proposal (the imaginary-time direction as the Higgs) is the closest in the literature and is closed in
  the record because it needs the identified reading.

**So** [A, I]. The Wick rotation is defined by the time direction alone. It is invariant under every spatial rotation,
so it supplies the first step, Pati–Salam, and cannot supply an axis. One further remark, not in the record as far as
I found: on the fibre, time reversal and space reflection act identically, since a symmetric tensor is invariant under
x → −x. So the sense of the Wick rotation, like parity, exchanges the left and right classes. A fixed time orientation
could therefore be tied to the choice of the right-handed class against its mirror [I, not checked against BIG's
parity proposition]. It does nothing for D5 against E or the sextet.

## 7. Check of §6's remark against BIG (16 Nov, later)

*Author: "lets do this check now".*

**The remark is not new, and it does not give a selection.** No line for the specification follows.
- *Not new* [R]. BIG, Proposition `prop:parity` (big.tex l.1270-1287): "Time reversal T = diag(−1,1,1,1) acts on V as P
  does, so PT acts trivially." That is §6's observation, with a proof and a numerical check in the record.
- *No selection* [R]. BIG, Proposition `type:time` (l.1313-1326), from the pre-registered Test TT:
  - on the fermions the geometric time reversal is antiunitary and charge-conjugating; it maps the (4,2,1) to the
    (4̄,1,2) of the same base chirality;
  - 𝒫𝒯 = Θ, the CPT operator. So, given the CPT theorem, a local Lagrangian is invariant under 𝒯 exactly when it is
    invariant under 𝒫.
  - BIG's own conclusion (l.1336-1338): imposing the geometric time reversal "is imposing left–right parity. It adds no
    internal symmetry, acts on the vacuum datum … as P does".
- *Why §6's inference fails* [A]. I suggested that a fixed time orientation could select the right-handed class
  against its mirror. The right-handed vacuum is invariant under CPT, which reverses the time orientation. So both
  time orientations are compatible with the same vacuum, and the orientation of time does not correlate with
  handedness. Breaking 𝒯 and breaking 𝒫 are the same act up to CPT; neither is supplied by choosing which way time
  runs.

So the Wick rotation supplies the time direction and Pati–Salam, and nothing about left against right, D5 against E,
or the sextet. The last paragraph of §6 is withdrawn.
