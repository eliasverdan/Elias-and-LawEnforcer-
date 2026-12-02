# A9 executed: the cover-pushforward identification is a theorem — the family sector's last open item closes (v94)

**Gate 396 - 2026-07-31**
**Certificate:** `scripts/396_cover_pushforward_identification.py` (9/9; numpy + exact fractions)
**Addresses:** audit avenue **A9** — "the family sector's sole open item" (gate 387), "the honest place to attack next" (FAMILY_COEFFICIENT_REORGANISATION.md §8), the last Layer-A premise
**Monolith:** theorem added (`thm:cover-pushforward-identification`), three consumer sites updated, rebuilt **432 pp / 0 undefined**; backup `.bak_20260731_pre_a9.tex`

---

## The theorem

Assume the committed cap enumeration (𝔰_v = 𝔰_0 ⊗ L_v over the
geometric spin^c torsor H²(S³/T*;ℤ) ≅ ℤ₃) and the family-sector
nondegeneracy axioms; the ungauged-family clause is the scope
consequence of `rem:family-not-gauged-status` (gate 387). Let D_phys be
any self-adjoint, J-real, deck-covariant matter operator on the atom
E_P ≅ V₁₆ ⊗ K whose one-form fluctuation sector is that of the
commutative Y¹⁴ geometry and whose character-sector boundary
restrictions are the committed cap problems. Then

**D_phys = p_{X*}(p_X* D_X) = D_X ⊗ 1_{E_p}**,

uniquely up to relabelings of the character set — all of which are
affine a ↦ ±a + c on ℤ₃, i.e. exactly the Pic(X) = ℤ₃ torsor and the
deck-generator orientation, both fixed once
(`rem:family-charge-conventions`).

## The verified proof layers

1. **No family-acting fluctuations** (S1): a[D⊗1_K, b] = (a[D,b])⊗1_K
   identically — the commutative fluctuation calculus supplies no
   family component (gate 387 clause (i)), so the only K-freedom is a
   flat structure; thm:cover-family then gives K ≅ χ₀⊕χ₁⊕χ₂.
2. **Sector decomposition** (S2): the deck-covariant commutant is the
   circulant algebra = ⊕_a χ_a exactly — D_phys splits over the three
   character sectors, and the committed cap enumeration pins sector a
   to D_{𝔰₀⊗L_a}.
3. **The pushforward has exactly those sectors** (S3): Frobenius/Mackey
   Ind_{Q₈}^{T*}1 = χ₀+χ₁+χ₂ pointwise on all 24 exact quaternions,
   and level-by-level on SU(2) harmonics n ≤ 60 (every multiplicity an
   exact non-negative integer).
4. **Identical boundary data, as exact fractions** (S4): with gate
   383's per-class defect F(γ) = 2/(2−tr γ),
   **η(S³/Q₈) = 13/16 = 167/144 − 25/144 − 25/144 = Σ_a η(S³/T*, χ_a)**
   — reproducing both gate-383 anchors (167/144, −25/144)
   independently, plus the discriminator Δη = 1 (S4b).
5. **Uniqueness** (S5): all six permutations of the character set are
   affine (S₃ = ℤ₃ ⋊ ℤ₂ exhaustively) — the relabeling freedom is the
   torsor + the J/orientation flip, both already conventions. No
   physical freedom remains.

## Grade

Derived, **conditional on**: the committed cap enumeration
(𝔰_v = 𝔰₀ ⊗ L_v) and the two declared nondegeneracy axioms
(rank M_R = 3; κY_ν ≠ 0). The ungauged-family clause costs nothing (a
scope consequence, not an axiom). This is the same conditionality
grade the committed boundary apparatus itself carries.

## The three closures

1. **`rem:cover-route-scope`'s residual is discharged** — "the one
   cover-side premise beyond thm:cover-family" is now a theorem. Edited
   in place.
2. **The A4-triplet exclusion becomes non-circular** — the A9 route of
   `rem:three-dim-irrep-residual` is executed: the physical operator's
   character sectors ARE the committed cap problems, so the
   family-twisted boundary spectrum (gate 383's Δη = 1) is spectral
   flow of the physical operator itself, not of a bookkeeping device.
   The exclusion no longer routes through the character-branch
   commitment (remains committed-apparatus-conditional). Status
   bracket updated in place.
3. **The family-sector input ledger closes** — no open item remains
   beyond the two declared nondegeneracy axioms; the reader-guide
   ledger site ("Two residuals attach…") updated to "both discharged
   at conditional grade."

## Files touched

- `scripts/396_cover_pushforward_identification.py` (new, 9/9)
- monolith: new `thm:cover-pushforward-identification` + proof
  (inserted in `sec:cover-family` before `rem:cover-route-scope`);
  `rem:cover-route-scope` final sentence; `rem:three-dim-irrep-residual`
  status bracket; the input-ledger site. Rebuilt ×2: 432 pp, 0
  undefined references.

---

## Postscript (2026-08-04, gates 434/438: branch scope)

The physical product-cover reading of this gate (X = R x S^3/T*, Xtilde = R x S^3/Q8) presupposes the GLOBAL branch of `LARGE_SCALE_TOPOLOGY_TRANSPORT_GATE_v94.md`: it assumes the entire cosmological Cauchy surface is S^3/T*.  On the local (ADE-link) branch the theorem's content survives via gate 438 (`LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md`): the same rank-three carrier and family-blind calculus are obtained topology-independently from the canonical completed-wall kernels under the local ADE physical-index principle (two structural clauses).  The monolith now carries this as rem:cover-pushforward-branch-scope.  Note the source correction: the literal negative-cap APS kernels vanish; family lines = wall/transmission kernels.
