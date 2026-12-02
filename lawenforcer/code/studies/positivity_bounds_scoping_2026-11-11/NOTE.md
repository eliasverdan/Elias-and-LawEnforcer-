# Positivity bounds and the bootstrap as a source of the vacuum bit: a literature look (11 November 2026)

*Exploratory and unrefereed. Literature only: web searches and summarised reads of two papers, not line by line.
Nothing computed. Nothing here edits a paper, canon/, START_HERE.md or another note, and nothing is committed.* *14 Nov (record update): committed since, in b61de89 (11 Nov).*

- *The author's question:* whether the outside theory sits upstream of X⁴ and the metric; then "lets do the literature
  check, we may find something useful".
- *Where it sits:* framework design §9.2, row 12 ("bootstrap: conformal islands, S-matrix, positivity bounds":
  UNTESTED, low). The other upstream rows are closed or filters there.
- *Tags:* [L] literature as read today; [I] inference; [R] the record.

## 0. Verdict: CLOSED (filter)

No bound found reaches the sign of a renormalisable, non-derivative quartic that separates two orbits of the same
norm. The kill condition below applies. One by-product is worth keeping: gravitational positivity bounds give an
upper scale for new physics, and for the Standard Model that scale is quoted as about 10¹⁶ GeV (§3).

## 1. Kill condition (fixed before the searches)

- **CLOSED** if no bound in the literature constrains the sign or relative size of a non-derivative quartic between
  field directions.
- **FILTER** if a bound limits magnitudes or scales and leaves both signs allowed.
- **OPEN-SPECIFIC** only if a bound excludes one ordering of the orbits.

## 2. What the literature gives

| line | what is bounded | reaches the bit? |
|---|---|---|
| Standard positivity bounds (de Rham–Melville–Tolley–Zhou, arXiv:1702.06134, and the multi-field convex-cone work) | signs and ratios of the s² and higher coefficients, i.e. derivative operators of dimension 8 and up | no [L, I]: the renormalisable quartic drops out of the twice-subtracted dispersion relation |
| S-matrix bootstrap in 4D (Guerrieri–Sever, arXiv:2106.10257; later primal/dual work) | two-sided bounds on the quartic of one gapped scalar, defined at the crossing-symmetric point | no [L]: one field, a magnitude, both signs allowed. No 4D multi-field or O(N) quartic region was found; the flavoured bootstrap (arXiv:1805.11143) is in 1+1 dimensions |
| Gravitational positivity on scalar potentials (Noumi–Tokuda, arXiv:2105.01436) | a relation between the mass, the cubic and quartic couplings and the cutoff | no [L]: for pure λφ⁴ the λ² factors cancel and the bound is m ≳ Λ_th²/M_Pl. One real scalar at φ = 0; multi-field potentials and broken vacua are not treated |
| Gravitational positivity on gauge theories (Alberte–de Rham–Jaitly–Tolley, arXiv:2012.05798; Aoki–Loc–Noumi–Tokuda, arXiv:2104.09682; an electroweak study, arXiv:2312.09132) | the scale by which new physics must enter, in terms of gauge couplings and charged masses | no: a scale, not an orbit |

- [I] The structural reason is the one row 12 guessed: a dispersion relation with two subtractions is blind to the
  contact quartic. The gravitational versions bring the renormalisable couplings back in through loops, but as
  squares and through the mass, so they bound sizes and scales.
- [I] The S-matrix bootstrap is the only line that bounds a quartic directly. A 4D version with a non-abelian
  global symmetry would bound the *region* of quartics; nothing suggests it would exclude one orbit ordering at
  weak coupling, where every point of the perturbative region is realised by a Lagrangian.

## 3. The by-product: an upper scale

- [L] Aoki–Loc–Noumi–Tokuda: with a weakly coupled completion of gravity, light-by-light scattering in the Standard
  Model needs new physics by about 10¹⁶ GeV, and by about 10¹³ GeV for the electroweak theory without QCD. The
  number depends on Pomeron physics that the authors call not precisely determined.
- [L] Noumi–Tokuda quote 3.4 × 10¹⁰ GeV for the Higgs alone and say it should not be taken seriously, because the
  other particles are left out.
- [L] The bounds are contested at the root. Alberte–de Rham–Jaitly–Tolley (arXiv:2007.12667) argue that the
  graviton's t-channel pole cannot simply be discarded, and present the low cutoff as a consequence of that
  assumption, not as a result.
- [I, R] For the record's numbers: the gauge-loop window's Λ_b (1.5–2.5 × 10¹⁵ GeV) and the proton-decay scale
  (5.1–6.5 × 10¹⁵ GeV) lie below 10¹⁶ GeV. So if the bound is right, it is met, and it says the boundary scale
  cannot be pushed much higher. It was not evaluated for the Pati–Salam content above m_R; that would be a
  computation, and its premise (weakly coupled, Reggeised gravity) is a string-type assumption that the record's
  K2 screen treats with care.

## 4. Limits

- Summarised reads only; the tail of arXiv:2105.01436 and the full text of arXiv:2104.09682 were not read.
- "No 4D multi-field quartic bootstrap found" is a search result from a handful of queries, not a proof of absence.
- Conformal-bootstrap islands were not searched: they concern scale-invariant theories, and the record's vacuum
  problem is in a massive, gauged theory.

## 5. Proposed record line (not applied)

Framework design §9.2 row 12: "UNTESTED, low" → "CLOSED (filter; literature, 11 Nov): positivity bounds do not see
the renormalisable quartic; the 4D S-matrix bootstrap bounds one scalar's quartic in size; gravitational positivity
gives scales. See `../positivity_bounds_scoping_2026-11-11/NOTE.md`."

## Sources

- arXiv:1702.06134, arXiv:2106.10257, arXiv:1805.11143, arXiv:2105.01436, arXiv:2104.09682, arXiv:2012.05798,
  arXiv:2007.12667, arXiv:2312.09132, arXiv:2111.09226.
