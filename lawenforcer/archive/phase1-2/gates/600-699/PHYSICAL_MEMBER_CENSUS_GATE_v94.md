# Gate 651: the complete deviation census — computing the physical member of the prescription family (v94)

**Planned certificate:** `scripts/651_physical_member_census.py`

**Registration frozen on 2026-08-20 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  Script
198, Gates 633--638 and 650, their notes, the monolith and the predictions
ledger are read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2,
including expected values and the expected exit.**  Registered blind: the
verified inventory citations, every exact coefficient (including the
one-sided ζ-count, whose scout value is hand-grade and may be wrong), the
gap/σ arithmetic, and the illustrative `m_mu/m_e` factors.

## 1. Question

Gate 633 §10.6 closed with:

> the alternative to the committed prescription is not a single number but a
> family whose sign depends on which sectors are included, and the programme
> cannot presently compute the physical member.

Since then: Gate 636 proved nothing on the determinant side absorbs
`Lambda`-dependence; Gate 637 proved the logarithm is regulator-independent;
Gate 638 proved the spectral action mandates the `Lambda`-carrying reading;
Gate 650 proved the coefficient per tower sector is an exact rational (the
spectral-edge value) with no IR freedom.  **The obstruction Gate 633 named no
longer exists.**  This gate computes the physical member:

> Summed over the **complete committed tower content** at the matching scale
> `M_3`, what is the exact `ln Lambda` coefficient of the matching
> correction, and what two-scale gap does the physical member imply?

## 2. Disclosed scout

**(a) The rank-one reduction.**  In Script 198's machinery `N_1(l) = N_2(l)`
identically (the projector uses only `Re omega^{+-q}`), so with
`delta(l) := N_0(l) - N_1(l)` every deck-split multiplet's
deviation-from-baseline is `K * delta(l)` for a rational `K`, and
`delta = p`, the period-12 pattern of Gates 633--650.  Hence every periodic
sector's `ln Lambda` coefficient is `A* = (2/3) K`, and **the entire census
is a table of exact rationals `K`, one per sector**, with every regulator
endpoint value scaling linearly from Gate 650's certified fermion values.

**(b) The committed inventory** (Script 198's frozen excavation block,
2026-07-08, and the monolith's scale ledger):

| sector | committed content | expected K | expected A* |
|---|---|---|---|
| fermions | `3 x 16 + 2 x 45`, complete Z3-split towers | `+25/9` | `+50/27` (= Gate 633) |
| vectors, R1 | committed bookkeeping: contribution 0 (absorbed by definition) | `0` | `0` |
| vectors, full-15 | Gate 633's blind diagnostic — PS-symmetric spectrum with coset riding | `-55/9` | `-110/27` (= Gate 633) |
| vectors, physical | `M_X = sqrt(189) Lambda > Lambda_det`: X-partners ABSENT below the cutoff; the physical tower is the octet(+singlet) `chi_0` tower against the `b_4`-consistent baseline | periodic part `-22/3` | `-44/9` |
| vectors, one-sided | the same physical reading also has a NON-periodic mismatch `+(11/3) avg(l)`, `avg = (1/3) N^{Q8}`, a degree-1 quasi-polynomial; its `ln Lambda` coefficient is the ζ-regularized state count — the localized (fixed-point) beta coefficient of the orbifold-GUT literature — computable exactly by the same Lerch/Bernoulli machinery | — | scout (hand-grade): `+(11/3)(79/576) = 869/1728 ≈ +0.503` |
| scalars | **no committed scalar tower** in the matching content (198's excavation lists (i) fermion and (ii) vector towers only; the coloured soft scalars enter Script 188's running BELOW `M_3`) | 0 | 0 |
| gluino | colour-octet Weyl at `~1.6e7`: **committed decision EXCLUDES it** (198 item (v), `prop:soft-spectrum`) | 0 | 0 |
| SU(2)/U(1) | colour-blind (Gate 633 verified) | 0 | 0 |

**(c) The absorption criterion** (the fork resolution).  Gate 636: the
`alpha_s` side is measured input propagated by known running, with no
freedom.  The committed R1 absorption is a *definition* of the
determinant-anchored normalisation; a definition can absorb
`Lambda`-**independent** and power-law content, but a `ln Lambda` term is
scale-crossing physics that Gates 637/638/650 mandate keeping.  So the
physical member includes **every** `ln Lambda` coefficient of the actual
spectrum against the committed baseline; whether the one-sided smooth piece's
log is inside or outside the determinant definition is the residual
bookkeeping fork, and the census must present **both** readings.

**(d) Expected numbers** (hand-grade, to be machine-verified):
`A*_phys = 50/27 - 44/9 = -82/27 ≈ -3.04` (one-sided absorbed) or
`≈ -2.53` (one-sided included); gaps `≈ -5.5` and `≈ -4.5`; **all family
members lie 11--16 σ from zero on the same side**; `m_mu/m_e` collapses to
`~45--70` (factor 3--4.5 LOW) in every physical reading vs `x2.49` HIGH in
the fermion-only mandated reading.  **No cancellation anywhere.  Expected
exit: Q.**

## 3. Obligations

**O1 — anchors.**  Rebuild the machinery; reproduce Gate 633's three rows
(`+0.283 / 0.8σ`, `+3.760 / 10.9σ`, `-3.927 / -11.4σ`) from Script 198's own
frozen constants (`GAP_197 = 0.283`, `delta_inst = -0.017`, the band
composition, `E = exp((A_DET + delta)/TO_A - 2.1588)`), and Gate 650's
`A*_ferm = +50/27` with its endpoint values.  Failure is `EXIT C`.

**O2 — the rank-one theorem.**  Verify `N_1(l) = N_2(l)` identically over at
least 10 periods and state the structural reason; verify every periodic
sector below is an exact rational multiple of `delta`; verify
`delta(l) = p_l`.

**O3 — the inventory, cited.**  Each row of §2(b) verified against its
frozen source: the fermion table (198), `M_X = sqrt(189) Lambda` above
`Lambda_det` (198 header + monolith scale ledger), the octet-rides-`chi_0`
structure (198's own `r2_partial`), the gluino exclusion and
scalar-tower absence (198's excavation items (ii)/(v)), colour-blindness of
`SU(2)/U(1)` adjoints.  Anything the committed record does not pin is
recorded as an inventory gap (`EXIT I`), not filled by judgment.

**O4 — the exact coefficients.**  For each periodic sector, `K` and
`A* = (2/3)K` as exact rationals (field arithmetic where needed).  For the
one-sided piece: derive the exact quasi-polynomial decomposition of
`avg(l)` (solved from two periods, verified on four), compute its
`ln Lambda` coefficient exactly via Hurwitz/Apostol--Bernoulli values at
`0` and `-1`, and **verify it numerically** by per-state summation with the
exact `N^2` and `N^1` power terms subtracted (their coefficients derived
from the regulator's Mellin moments, `L(2) = 1/4`, `L(1) = sqrt(pi)/2` for
the heat kernel), fitting only `ln N + const` on the remainder.

**O5 — the physical member and the gap.**  Endpoint values at
`N* = 132709` by linear scaling from Gate 650's certified fermion values
(cross-checked by direct per-state summation for at least one non-fermion
reading); the two-scale gap and σ for every family member: committed-ζ,
fermion-only mandated, full-15 diagnostic, physical (one-sided absorbed),
physical (one-sided included); bands per 198's composition plus the
constant-class spread of Gates 637/650.

**O6 — the cancellation question.**  Is the physical `A* = 0`?  Exact
rational test.  Also state what content WOULD cancel (the K-sum a completion
would need), so the criterion is portable.

**O7 — verdict discipline.**  Colour channel only.  The inventory is
completeness-relative-to-the-committed-record, not a derivation that no
future completion adds states.  The `m_mu/m_e` factors are illustrative
applications of 198's own closure formula, not a re-derivation of the
flavour chain.  This gate supersedes Gate 633's "cannot presently compute
the physical member" sentence; it does NOT supersede 633's non-cancellation
result, which it must reproduce.  No ledger row and no monolith text is
edited; acting on the verdict is an author decision.

## 4. Registered exits

1. **EXIT Q — PHYSICAL MEMBER QUANTIFIED:** inventory verified; all exact
   coefficients computed; the physical member's gap lies beyond `3x` band on
   the same side for BOTH one-sided readings; no cancellation.  The
   two-scale concordance is then a prescription artifact at every physical
   reading, and row 7 is dead in every member of the family.
2. **EXIT Z — CANCELLATION:** the physical `A*` is exactly zero: the
   complete committed content cancels the logarithm, the ζ constant is
   vindicated for the complete matching, and the concordance (and
   potentially row 7) is reinstated on stronger grounds.  Author decision.
3. **EXIT M — NOT ROBUST:** the family straddles the band (some physical
   reading within `1.5x` band of zero) — the verdict then depends on the
   residual bookkeeping fork and must be reported as unresolved.
4. **EXIT I — INVENTORY BLOCKED:** a required content row is not pinned by
   the committed record.
5. **EXIT H — NOT ESTABLISHED:** an identity, decomposition or fit fails.
6. **EXIT C — ANCHOR FAILURE.**
7. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 5. Audited evaluation record (2026-08-20)

```text
42/42 checks passed -- FIRST RUN, no corrections
EXIT Q -- PHYSICAL MEMBER QUANTIFIED
COMMON_ID=sc651-e1ed46bf6ad94a22fca0
PAYLOAD_SHA256=e1ed46bf6ad94a22fca0f9060719262887ca583127b606f0803f627fec43338d
```

(The payload embeds this note's hash; appending this record moves the
reproduced ID, physics bit-identical — the Gate 633 caveat.)

### 5.1 The census

Rank-one reduction proved (`N_1 = N_2` identically); every sector an exact
rational multiple of the one pattern; the inventory verified against the
frozen sources (no heavy PS vector at `M_3`; `M_X = sqrt(189) Lambda` above
the cutoff; octet rides the `chi_0` tower; `b_4`-consistent baseline; gluino
excluded; **no committed scalar tower**; `SU(2)/U(1)` colour-blind).

The one-sided smooth vector mismatch — the localized (fixed-point) beta
coefficient — is **exactly** `(11/3) x 79/576 = 869/1728 ≈ +0.503`: the
ζ-regularized state count came out rational in `Q(zeta_12)` as required, the
scout's hand value was confirmed, and the per-state numerical fit (exact
`N^2`/`N^1` power terms subtracted) matches to `1e-7`
(`+0.1371528` fit vs `79/576 = +0.1371528` exact).

### 5.2 The family — the physical member is a double-digit-σ negative

| reading | `delta_split` | gap | σ | `m_mu/m_e` |
|---|---:|---:|---:|---:|
| committed ζ | `+0.0174` | `+0.283` | `+0.8` | `207.3` (+0.3%) |
| mandated, fermion-only | `+3.4941` | `+3.760` | `+10.9` | `515` (×2.49) |
| full-15 diagnostic (G633) | `-4.1929` | `-3.927` | `-11.4` | `69` |
| **physical, one-sided absorbed** | `-5.7303` | `-5.464` | **`-15.2`** | `46` |
| **physical, one-sided included** | `-4.7862` | `-4.520` | **`-11.6`** | `59` |

`K_phys = -41/9`; `A*(absorbed) = -82/27`; `A*(included) = -4379/1728`.
**No cancellation** (exact rationals, both nonzero); a future completion
would need added periodic `K = +41/9` (absorbed) or `+4379/1152` (included).

### 5.3 The verdict

**Gate 633's "the programme cannot presently compute the physical member" is
superseded: it is computed, and it is a robust double-digit-σ negative under
both defensible one-sided bookkeepings.**  The 0.8σ two-scale concordance
exists only in the committed ζ row — a prescription artifact by Gates
637/638/650.  Row 7 is dead in every family member: ×2.49 high
(fermion-only) or a factor 3.5–4.5 LOW (physical readings, `m_mu/m_e`
46–69 vs 206.77).

Scope: colour channel; inventory completeness-relative-to-the-committed-
record; `m_mu/m_e` figures are illustrative applications of 198's own
closure formula.  No row or monolith text edited here; **acting on this —
including how the two-scale remark and row 7 should read — is an author
decision.**
