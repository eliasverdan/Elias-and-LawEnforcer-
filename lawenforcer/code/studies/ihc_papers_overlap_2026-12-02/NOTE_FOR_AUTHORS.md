# Elliptic de Sitter space and the bundle of Lorentzian metrics: notes on overlap

*Comments on four papers of the Inverted Hypersphere Cosmology series, from a separate research programme. December 2026.*

We read four papers of your series:

1. *Elliptic de Sitter space as the dominant non-orientable no-boundary geometry*
2. *Gauged scale invariance and the induced Planck mass on elliptic de Sitter space*
3. *Inflation from the twisted sector of gauged scale-invariant gravity on elliptic de Sitter space*
4. *The vacuum energy of elliptic de Sitter space and the framework against cosmological data*

We have since also read *Fermions and CP on elliptic de Sitter space*; Section 2.5 compares it with our setting. Our programme overlaps with yours in several places. One result
seems worth passing on, because it bears on the requirement in your papers that matter carry a reflection symmetry.

Throughout, each claim is marked by how far it has been checked:

- **[computed]**: an explicit calculation, reproducible from the short script described in Appendix A;
- **[established]**: done and cross-checked in our programme before this note;
- **[argued]**: an argument we believe but have not written out in full or had checked independently.

None of this note has been independently refereed.

---

## 1. Our programme in brief

We study the **bundle of Lorentzian metrics** over spacetime. Over each point *x* of a four-manifold *X*, take the
space of all Lorentzian metrics on the tangent space at *x*. This space is 10-dimensional: it is the symmetric
2-tensors of Lorentzian signature, and it is homogeneous under GL(4). Collecting these spaces over all of *X* gives a
14-dimensional manifold *Y*. A spacetime metric is then a section of *Y* → *X*.

The fibre carries a natural one-parameter family of metrics, the DeWitt metrics,

  G(h, k) = tr(g⁻¹h g⁻¹k) + λ tr(g⁻¹h) tr(g⁻¹k).

At λ = −1/2 the fibre metric has signature (6, 4). The four negative directions are the three time–space components
h₀ᵢ plus one trace (conformal) direction. The maximal compact symmetry of the fibre is then
so(6) ⊕ so(4) ≅ su(4) ⊕ su(2) ⊕ su(2), which is the Lie algebra of the Pati–Salam group
SU(4) × SU(2)_L × SU(2)_R. A chiral spinor of Spin(6, 4) has 16 components and decomposes as (4, 2, 1) ⊕ (4̄, 1, 2):
exactly one Standard Model generation including a right-handed neutrino.

Our working hypothesis is that matter fields are built from spinors on the total space *Y*. How the
four-dimensional Dirac fields and their dynamics arise is still an open part of the programme. Below the
Pati–Salam scale we work with a left–right symmetric model of conventional type:

- a Higgs bidoublet;
- a right-handed SU(2)_R triplet whose expectation value breaks SU(2)_R × U(1)_{B−L}, around 10¹³–10¹⁴ GeV, and gives
  the right-handed neutrinos Majorana masses;
- a light electroweak Higgs, obtained after matching at that scale.

We call this our *benchmark model*.

---

## 2. Main point: on RP⁴ the metric bundle supplies its own reflection

### 2.1 The total space over RP⁴ is orientable and spin [computed]

The tangent bundle of *Y* splits, using any connection, into horizontal and vertical parts:

  TY ≅ π*TX ⊕ π*Sym²T*X.

Its Stiefel–Whitney classes are therefore pulled back from *X*. For a rank-4 bundle *E*, the splitting principle gives

  w₁(Sym²E) = w₁(E),  w₂(Sym²E) = w₁(E)².

The Whitney sum formula then gives, for **any** base *X*,

  w₁(TY) = 0,  w₂(TY) = w₂(TX).

So *Y* is always orientable, and it is spin **if and only if w₂(TX) = 0, that is, if and only if X admits a Pin⁺
structure**. Your Pin⁺ condition on the base is exactly the condition for the metric bundle's total space to be spin.

For RP⁴, with *a* the generator of H¹(RP⁴; ℤ₂):

| Bundle | Total Stiefel–Whitney class | Admits |
|---|---|---|
| T RP⁴ | 1 + a + a⁴ | Pin⁺ only |
| Sym²T RP⁴ (the vertical directions) | 1 + a + a² + a³ | Pin⁻ only |
| TY = TX ⊕ Sym²TX | 1 | a spin structure: Y is orientable and spin |

A shortcut confirms the last line: TX ⊕ ℝ = 5L, so TX ⊕ Sym²TX ⊕ ℝ = Sym²(5L) = 15 L⊗L, which is trivial.

**Consequence.** Spinor fields on *Y* exist over RP⁴ with an ordinary spin structure. The orientation of the base
fails around the non-contractible loop, and the orientation of the fibre fails along with it, so the total
orientation survives.

### 2.2 The reflection acts internally as left–right parity [argued; the internal action is established]

Take an orientation-reversing element of GL(4) acting on the fibre: time reversal diag(−1, 1, 1, 1) or a spatial
reflection. Its action on symmetric 2-tensors is a reflection in an odd number of the four negative DeWitt
directions, and a proper rotation on the six positive ones.

- **Time reversal** flips the three h₀ᵢ.
- **A spatial reflection in x¹** flips h₀₁, which is negative, together with h₁₂ and h₁₃, which are positive.

In either case the element lies in O(6) × O(4) with determinant +1 on the positive block and −1 on the negative block.
An improper element of O(4) exchanges the two su(2) factors of so(4) ≅ su(2) ⊕ su(2). A proper element of O(6) is an
inner automorphism of su(4). The induced internal transformation is therefore:

> **the left–right exchange SU(2)_L ↔ SU(2)_R, with SU(4) unchanged**.

On spinors it exchanges the two chiralities of Spin(6, 4), mapping (4, 2, 1) to (4, 1, 2). Combined with the flip of
four-dimensional chirality, it is the standard parity of left–right symmetric models.

In our programme we had already established three facts about this parity:

- it arises from spacetime reflections in this way;
- it can be gauged without an anomaly for any number of generations;
- together with fermion number it generates ℤ₂ × ℤ₃ (with a gauged ℤ₃ we use for other reasons), not a larger group.

**What this means for your papers.** Your papers require any matter theory on RP⁴ to have a reflection symmetry.
For the Standard Model you take CP, so the action must be CP-invariant and the observed CP violation must arise
spontaneously. In the metric bundle the needed reflection is **built in, and it is P (left–right exchange), not CP**.
It is a symmetry of the higher-dimensional structure. It is broken spontaneously at low energy by the same
right-handed triplet that gives neutrinos their Majorana masses. The geometry supplies the matter theory's
compatibility with elliptic de Sitter space; it need not be imposed.

We mention this partly because the CP route is costly in our setting. In our benchmark model we found that if the
starting couplings are CP-symmetric, the vacuum preserves CP, so no CP violation is produced. Spontaneous CP
violation would need extra fields. The left–right parity route does not have this problem.

**Open caveat on our side.** If every coupling of our benchmark is made exactly left–right symmetric, some couplings
need partner terms, and these shift the Higgs mass. We have not resolved this yet.

### 2.3 Further consequences [argued]

1. **Whether a field is twisted follows from its parity.** In the bundle framework, a field is odd under the antipodal
   identification exactly when it is odd under P (up to the choice of lift; see 2.4).
   - Your third paper uses a Chern–Simons coupling f(φ)RR̃ to tie the inflaton's sign to the orientation. Here that
     assignment would come from representation theory.
   - A P-odd scalar is automatically a section of the orientation bundle.
2. **The universe would start left–right symmetric.** P-odd order parameters must vanish on the throat RP³. This is
   the symmetric starting state we assume on other grounds.
3. **A hilltop start for a P-odd inflaton.** Your argument that a twisted scalar must begin at its hilltop applies to
   any P-odd scalar when |V''(0)| < 4H². This is of interest to us: our benchmark's Higgs sector needs a low-scale,
   small-field (hilltop) inflaton (Section 4), and your mechanism would supply its initial condition. It does not
   supply the inflaton itself.
4. **"No orientation" cannot be applied to the total space.** *Y* is orientable over every base, so it always carries an
   orientation that its geometry does not fix. In this setting your Principle O must be read as a statement about
   spacetime, the base. Applied there, it would turn left–right parity from an assumption into a requirement: one
   adopted principle exchanged for another.
5. **Wick rotation.** In our work, the continuation of the fibre metric to Euclidean signature is fixed by an
   observer's time **axis**, a line field. It does not need a time **orientation**, so it should be compatible with a
   spacetime that is not time-orientable. We have not checked this in detail.

### 2.4 What we have not done

- **Spin structures and the lift.** We have not counted the spin structures on *Y* over RP⁴ (via H¹(Y; ℤ₂)). We have
  not fixed how the deck transformation lifts to the spinor bundle: as P, as P(−1)^F, or as P combined with an SU(4)
  element. In our earlier work the square of the lift had no invariant answer: it is (−1)^F or +1 depending on an
  SU(4) rotation.
- **The ℤ₁₆ phase.** Your weighting of RP⁴ over its two Pin⁺ structures uses the ℤ₁₆ classification. Since our
  fermions would be spinors on *Y*, that computation would have to be redone on the total space.

### 2.5 Against your fermion and CP paper [argued]

Your fermion and CP paper (Proposition 7) shows that under Principle O a matter theory with Standard Model content needs
a CP-type reflection. Its proof starts: the Standard Model is chiral, so a reflection mapping it to itself must exchange
left-handed fields with the conjugates of left-handed fields. That holds for Standard Model content. It does not hold
once the content is left–right symmetric: with SU(2)_R gauged and right-handed neutrinos present, the left–right exchange
maps the theory to itself. In the metric bundle that exchange is the one the geometry induces (Section 2.2), and the
consequences differ from yours:

| | CP as the reflection (your paper) | P as the reflection (metric bundle) |
|---|---|---|
| Yukawa couplings | Real in some basis; the Jarlskog invariant of the couplings vanishes | Hermitian; complex off-diagonal phases allowed |
| Observed CKM phase | Must arise spontaneously (Nelson–Barr type) | Can sit in the couplings; no spontaneous CP breaking needed |
| QCD angle θ | 0 or π | 0 or π (θ is P-odd as well) |
| Tree-level θ̄ | 0 or π if the Nelson–Barr structure holds | 0 with Hermitian Yukawas and real bidoublet vevs; the real vevs come from declared real couplings, not from parity |
| Loop-level θ̄ | Reduced to a bound on one coupling | Generated at loop level; our estimates can exceed the bound, so not solved either |
| Domain walls | CP must break during inflation, above about 5 × 10¹⁴ GeV | P must break during inflation; our P-breaking scale (10¹³–10¹⁴ GeV) is far above our Hubble rate (below about 10¹⁰ GeV) |
| Gauge bundle round the loop | Twisted by charge conjugation | Twisted by the exchange of the two SU(2) factors, an outer automorphism of the Pati–Salam group |
| Fermion phase of the RP⁴ weight | Each Weyl fermion counted as one Majorana: ν = 45 + ℓ | Left- and right-handed multiplets are exchanged in pairs; not yet computed |

Three remarks:

- **Walls.** A P-odd order parameter vanishes on the throat and, with a tachyonic mass of order the breaking scale, rolls
  off at once, long before the observable e-folds. This is the analogue of your Proposition 8, and in our case it looks
  satisfied without a separate field. We have not computed it.
- **Light right-handed neutrinos.** In our model the Majorana masses come from the right-handed triplet. Whether they
  count as light on the saddle in your Proposition 5 depends on how the triplet pair splits into twisted (P-odd) and
  untwisted (P-even) parts. That is open.
- **The lift.** Your two Pin⁺ structures differ by the twist, and their lifts square to +1. In our earlier work the
  square of the parity lift is (−1)^F or +1 depending on an SU(4) rotation. These look like the same freedom seen from
  two sides; the computation in Section 2.4 would settle it.

---

## 3. Where your constructions and ours coincide

- **The perfect-square potential.** In your second and third papers the Einstein-gauge potential is
  (M² − Σ ξᵢ φᵢ²)²/(16α): a square of one weighted quadratic form, with weights set by the curvature couplings ξᵢ. Our
  model's high-scale starting potential is also, to good approximation, the square of a single weighted quadratic
  form in the scalar fields.
  - We have tried to explain that shape. A curvature (scalaron) mediator gives it in the same way as your construction,
    but the weights are then free parameters (the ξᵢ), so the shape is moved rather than explained.
  - A single common ξ (for example the conformal value) gives equal weights. That fails for us: our fit needs unequal
    weights.
  - In your construction the zero of the square lies at ξφ² = M_Pl², a Planckian expectation value. The quartic is
    ξ²/(16α), about 10⁻¹⁰ ξ² if the same α drives inflation. Our starting potential sits near 10¹⁶ GeV with quartic
    couplings of order one, so the two cannot be the same object.
- **No dimensionful constants.** Your Principle S matches a "no preferred scale" premise we also use.
  - We had also noted Weyl-gauged gravity as a way to generate the Planck mass. As in your papers, it moves the
    hierarchy into a dimensionless coupling rather than explaining it.
  - On your Proposition 6 (the renormalisation scale must be a field): we hit a related problem. Statements such as
    "couplings are equal at one scale" depend on the scheme, by up to one or two e-folds in scale. Making μ a field leaves the
    constants z, c₁, c₂ free, so as far as we can see it does not remove that ambiguity.
- **θ terms.** On a non-orientable spacetime a constant θ term is allowed only at θ = 0 or π. Exact parity also fixes
  the bare QCD angle to 0 or π, so on this point the two settings agree. It does not fix θ̄, which also contains the
  phase of the quark masses: in our framework that phase is generically of order one at tree level even with exact
  parity, and our benchmark has θ̄ = 0 at tree level only because its couplings are declared real. Loop corrections are the same in both settings: in our estimate,
  of order 10⁻⁵ in our model.
- **Λ as an integration constant.** We use the same Henneaux–Teitelboim idea, without your measure argument.

---

## 4. Where they differ, so far

The programmes are largely complementary. Your papers treat the ground state, the origin of the Planck scale and
inflation; ours treats the Pati–Salam phase and its breaking to the Standard Model. Most apparent conflicts are with our
*benchmark model*, a parameter fit with many free choices made to produce numbers, not a fixed part of the framework.
We sort them accordingly.

**Parameter-level: differences with our current benchmark, which a different fit could remove**

- **The Higgs during inflation.** In our benchmark the light Higgs mixes with the right-handed triplet, and at our
  fitted couplings this gives it a negative mass during inflation (m² ≈ −0.4 to −0.5 H²) instead of the +2H² of a
  conformally coupled Higgs. As a result the benchmark tolerates only H_inf below roughly 10⁹–10¹⁰ GeV, against your
  1.6 × 10¹³ GeV. Your conclusion that the conformal coupling protects the Higgs assumes the Higgs mixes with no
  heavier field; whether a Pati–Salam breaking chain can respect that is a question about the fit, not the framework.
- **Reheating and leptogenesis.** Our benchmark ties the inflaton mass to its own leptogenesis history (about
  10¹⁰ GeV). Your route, reheating through a right-handed neutrino with M₁ ~ 10¹² GeV, is a different choice of the
  same kind.

**Structural: differences that would survive any fit**

- **The Weyl vector.** In the metric bundle, gauging scale invariance removes, in the unbroken phase, the fourth
  negative fibre direction (the trace direction) on which our Pati–Salam structure rests. Separately, with a
  DeWitt-type quadratic action at λ = −1/2, the trace of non-metricity, which plays the role of a Weyl vector, has a
  negative mass-squared whenever it propagates; that part is conditional on the form of the action, and your Weyl
  vector gets its mass differently. Whether Weyl gauging can coexist with the Pati–Salam structure, for instance by
  acting only before it forms, is open.
- **Starobinsky-class spectra against data.** This concerns your inflation sector, not ours. We independently tested
  R² inflation against ACT DR6 with Planck lensing, BAO and BICEP/Keck 2018, using the public chains and the exact
  spectrum: about 3.2–3.4σ, consistent once SPT is included. This agrees with your 2.6–4.1σ.
- **Strong CP.** Neither route solves it at loop level (Section 2.5).

**The joint question this suggests.** Rather than fitting your cosmology to our benchmark, take your ground state and
inflationary history as given (P broken early, a conformally coupled Higgs, reheating through a right-handed neutrino)
and ask whether some point of our Pati–Salam breaking chain is compatible with it.

---

## 5. Possible joint questions

1. Count the spin structures on the metric bundle over RP⁴ and fix the lift of the antipodal map to its spinors.
   Then show that the reflection a matter theory needs on elliptic de Sitter space is left–right parity.
2. Decide whether "no orientation" on spacetime, together with the metric bundle, forces exact left–right symmetry
   of the action.
3. Redo the RP⁴ fermion phase (your ℤ₁₆ weighting) with fermions taken as spinors on the 14-dimensional total space.
4. Check whether the twisted-hilltop start works for a left–right-odd, low-scale inflaton.
5. Place left–right symmetric content on RP⁴ with gauge bundles twisted by the exchange of the two SU(2) factors, and
   compute the gauge-invariant weight as in your Proposition 5.

We would be glad to compare notes.

---

## Appendix A. Check of Section 2.1

The cohomology ring is H*(RP⁴; ℤ₂) = 𝔽₂[a]/(a⁵), with w(T RP⁴) = (1 + a)⁵ = 1 + a + a⁴.

From TX ⊕ ℝ = 5L and Sym²(5L) = 15 (L⊗L) = trivial:

  w(Sym²T) = w(T)⁻¹ = 1 + a + a² + a³.

Then w(TY) = π*(w(T) · w(Sym²T)) = 1.

This agrees with the general rank-4 identities w₁(Sym²E) = w₁(E) and w₂(Sym²E) = w₁(E)², which we derived separately
by the splitting principle over 𝔽₂. A twenty-line script doing this arithmetic is available on request.
