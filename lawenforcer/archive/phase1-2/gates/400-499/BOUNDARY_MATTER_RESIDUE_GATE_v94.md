# Boundary-to-matter residue gate (v94)

**Gate 441 — 2026-08-04**
**Certificate:** `scripts/441_boundary_matter_residue_gate.py` — **27/27 PASS**
**Consumes:** `LOCAL_ADE_FAMILY_OPERATOR_TRANSPORT_GATE_v94.md` (§11 fork),
gate 418 (lepton-flatness theorem), lem:exact-eta-ledger.
**Type:** deterministic proof/consistency certificate; no scans, no fits.

## 1. Executive verdict

Gate 438 §11 asked whether a microscopic boundary-to-matter two-point
function / relative-determinant Hessian exists whose residue is
simultaneously (1) rank three on the canonical wall index, (2)
regular-object-selecting, (3) Haar-normalization-fixing, and (4)
species-sensitive noncommuting — a full-rank normalized residue would have
DERIVED the local ADE physical-index principle `P_ADE^mat`.

**The fork resolves to the second branch, structurally and permanently:**

| Criterion | Verdict | Mechanism |
|---|---|---|
| (1) rank three | **PASS** (committed-data level) | exact eta ledger nonzero in every sector (167/144, −25/144, −25/144); B_a = 1 + η_a/2 = 455/288, 263/288 nonzero |
| (2) regular selection | **PASS** (committed-data level) | no committed functional consistently truncates to one character sector; covering identity Ση_a = 13/16 |
| (3) normalization fixed | **FORK, not fixed** | the committed residue metric is η-weighted, `|h0|/|h1| = 167/25 ≠ 1`; Haar matching is a genuine discrete clause.  Both branches are zero-continuous-input |
| (4) species-sensitive noncommuting | **IMPOSSIBLE** | covariance-diagonality theorem (T1): the entire deck-covariant Hermitian J-real residue class is the abelian two-parameter family h₀P₀ + h₁(P₁+P₂) |

**`P_ADE^mat` is certified IRREDUCIBLE at the committed level.**  No
committed microscopic functional can derive it, because criterion (4)
fails for the whole deck-covariant class — not merely for the candidates
tried.  Species-sensitive structure (Yukawa normalisation, mixing) is
constructively EQUIVALENT to deck breaking (T2), i.e. §11's "family
spurion" is not an avoidable artifact of construction but the precise
content of species sensitivity.  This is the fourth appearance of the
rank-degeneracy pattern (after the Morse bubble, shared-gauge loop, and
massed portal block of gates 423–429): the derivable interface is
uniformly structure-blind.

## 2. The covariance-diagonality theorem (T1)

Let `K_ADE = C³` carry the regular deck action `U = diag(1, ω, ω²)`
(character basis) and the antilinear reality `J: e_a ↦ e_{−a}` (which
COMMUTES with U — antilinearity compensates the label flip).  A residue is
a sesquilinear form `M` on `K_ADE`.  Imposing

1. deck covariance `U M U† = M`,
2. Hermiticity `M = M†`,
3. J-reality `J M J⁻¹ = M`,

the solution space is EXACTLY the real two-dimensional family

    M = h₀ P₀ + h₁ (P₁ + P₂),   h₀, h₁ ∈ R,

verified as a rank computation on the joint 18-real-dimensional linear
system (nullity 2).  Every member is character-diagonal; the family is
abelian and commutes with the full circulant algebra.  Any
character-off-diagonal entry violates covariance outright; unequal
primitive weights (h₁ ≠ h₂) violate J-reality.  Hence a noncommuting
`PΦP` cannot arise from any deck-covariant microscopic functional.

## 3. Exhaustion and the spurion equivalence (T2)

The deck acts as a symmetry of every committed microscopic structure that
could feed such a residue: the completed-wall operator, its Green
operator, the determinant line (gate 414's J-pairing), and the ALE
pushforward (gate 417's covariant lift class).  So T1 covers the entire
committed class.  Constructively: for any species-sensitive candidate
`M`, the deck-orbit average `⟨M⟩` lies in the T1 family and the deviation
`M − ⟨M⟩ ≠ 0` IS its deck-breaking component.  Species sensitivity and
deck breaking are the same datum.  The committed flavour chain is
consistent with this: its mixing and hierarchy structures enter through
declared deck-breaking spurions (Δ, instanton profiles, Wilson data),
exactly where this theorem says they must.

## 4. The normalization fork (T4)

Two zero-continuous-input normalizations of the family carrier exist and
disagree:

- **Haar/isometric** (principle-based): `g₀/g₁ = 1`, from the unique
  normalized deck-invariant conditional expectation (gate 438 §7);
- **residue/η-weighted** (committed-data-based): `g₀/g₁ = 167/25`,
  exact, from the per-character eta ledger.

Neither introduces a continuous input; the choice between them is a
discrete clause.  Physically the difference is invisible until
family-breaking interactions are admitted (gate 438 §8's counterterm
remark), at which point the ratio returns as a matching coefficient
whose two candidate values are now both exactly specified.

## 5. Lepton-flatness regression (T5)

Gate 418's exact lepton-flatness theorem (v₂ = 0 ⟹ identically-unit
lepton kernel) is consumed, and its response-level consequence verified:
an identically-unit channel kernel has zero connected second variation.
The committed ALE pushforward therefore cannot supply the
species-sensitive part either — an independent confirmation of the T1/T2
verdict from the microscopic side.

## 6. What has and has not been derived

**Derived:**
- the covariance-diagonality theorem and its abelian corollary;
- the constructive species-sensitivity ⟺ deck-breaking equivalence;
- rank-three and regular-object selection at the committed-data level
  (conditional on identifying the residue weight with a nonvanishing
  function of the per-character boundary data — any such function works);
- the exact non-Haar residue ratio 167/25 and the two-branch
  normalization fork;
- the zero connected response of the flat lepton channel.

**Not derived (and now certified undeliverable from the committed record):**
- `P_ADE^mat` as a theorem — its physical-index identification clause
  remains a postulate;
- the Haar-vs-η normalization choice;
- any species-sensitive `Φ` (Yukawa scale, mixing) without declared
  deck-breaking data.

## 7. Consequences and redirect

1. **Do not reopen** the derivation of `P_ADE^mat` from deck-covariant
   functionals; the closure is structural (T1), like gates 414/418.
2. The productive frontier for family structure is exactly the
   **controlled deck-breaking / mediator sector** — where the committed
   flavour chain already operates.  Any future "derived mixing" claim
   must name its deck-breaking datum first.
3. The normalization fork (T4) is a small, sharp, NEW discrete item; it
   only becomes physical through family-breaking radiative corrections.
   If a committed Ward identity ever fixes the counterterm ratio, it
   will select between 1 and 167/25 — a clean future test.

## 8. Proposed propagation list — not executed

After author approval: (i) gate-438 doc §11 (fork resolved, branch 2);
(ii) monolith rem:cover-pushforward-branch-scope (append the
irreducibility sentence); (iii) predictions ledger cross-cutting notes
(none of the rows change).  Next free script: 442.
