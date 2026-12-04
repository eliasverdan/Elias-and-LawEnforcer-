# Can positivity or unitarity select the vacuum orbit? A paper screen (29 October 2026)

*Exploratory and unrefereed; nothing computed. Nothing here edits a paper, canon/, START_HERE.md or PAPERS.md, and
nothing is committed.*
- *Origin:* the author's question 1 ("what property must any dynamics have to set the vacuum bit?"), turned into the
  search for a sign theorem for η_eff. Of the known sources of sign theorems, positivity and unitarity were the one not
  yet tried for the vacuum orbit.
- *Tags:* [R] record; [L] literature, general knowledge, not re-read; [I] inference.

## 0. Record check

- [R] `framework_design_2026-10-26/NOTE.md` §9.2, row 12: "bootstrap: conformal islands, S-matrix, positivity bounds" is
  **UNTESTED, low**, with the reason that positivity bounds constrain derivative operators while the bit is the sign of
  a non-derivative quartic.
- [R] Consistency selectors are otherwise closed as filters: anomalies and Dai–Freed (X104), cobordism (X105),
  swampland (X106), Chern–Simons integrality (X107–X110).
- [R] Tree-level unitarity appears only as a scale bound (`h7_sigma_fp_2026-10-29`), not as a vacuum selector.

## 1. The idea screened

The candidate vacua (D5 and its rank-one and spread competitors) leave different unbroken groups and different light
spectra. If the low-energy theory around a competitor violated a positivity bound (forward 2→2 amplitudes of the light
modes, from analyticity and unitarity [L: Adams et al. 2006]) or tree-level unitarity, consistency would select the
orbit with no coupling chosen.

## 2. Why it fails on paper [I]

- **Positivity holds in every vacuum of a healthy theory.** Positivity bounds are theorems about any low-energy theory
  obtained from a unitary, causal, Lorentz-invariant UV completion. The D5 vacuum and its competitors are vacua of the
  *same* UV theory. If that theory is healthy, every vacuum's low-energy theory passes; if it is not, none is
  guaranteed to. So positivity can restrict the UV couplings, but it cannot prefer one vacuum of a given theory.
- **The bit is a potential sign.** Positivity bounds constrain the s² (derivative) coefficients of forward amplitudes,
  not the non-derivative quartic. Tree-level unitarity bounds the size of quartic couplings (|λ| of order 8π), not their
  sign. Boundedness from below constrains the double-trace combination, but both orbits are allowed inside it.
- **What survives, narrowly.** If η_eff is generated at one loop from derivative (sigma-model or higher-derivative)
  couplings of the UV theory, positivity could fix the sign of those couplings and so, through the loop, the sign of
  η_eff. That is a statement about a specific UV sector. It is rated low because:
  - the record's bosonic-loop tilt is already POSITIVE (toward D5) in the mass-independent reading and only
    0.06–0.17 b (blueprint §9.1 item 2), so any such contribution would have to be large to matter;
  - the UV sector would have to be declared, so the genericity screen applies.

## 3. Verdict

**CLOSED on paper as a vacuum selector [I]:** positivity and unitarity act on the theory, not on its vacua. The one
surviving form, a positivity-fixed sign of the derivative couplings that feed η_eff at one loop, is MODEL-BUILDING at
best and low-prior. Row 12 of the framework design moves from UNTESTED to this verdict if the author accepts it.

## 4. What this says about question 1 [I]

The search for a sign theorem has now covered statistics (fermions lose, bosons win weakly), topology (projects,
never selects), convexity (against D5) and consistency (filters only; positivity acts on theories, not vacua). The one
structure in the record that gives the right sign is attractive adjoint exchange, which has been declared in every
instance. So the most specific remaining form of question 1 is: *is there a structural reason for an attractive
adjoint exchange* (a heavy vector or scalar in the adjoint with a sign fixed by group theory or by a gauge origin)?
That would be the next thing to check against the record before any new test.
