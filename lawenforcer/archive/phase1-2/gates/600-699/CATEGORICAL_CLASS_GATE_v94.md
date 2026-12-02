# Gate 685: the categorical class — is the committed deck Z₃ anomalous? (v94)

**Planned certificate:** `scripts/685_categorical_class.py`

**Registration frozen on 2026-08-21 before the certificate was created or
run.**  Author authorization: the W-REC commissioning instruction
(2026-08-21).  Read-only inputs: the 626/628 records (the linking table
and η anchors), the 681 record (the independent reproduction),
`canon/FOUNDATION_CONTRACT_v94.md` (the `c = 1/3` clause in D1-ADE),
`workplans/W_REC_WORKPLAN.md`.

**The question.**  H³(Z₃, U(1)) ≅ Z₃ classifies the possible anomaly
classes of a Z₃ symmetry; classes correspond to quadratic refinements
`q_k(n) = k n²/3 (mod 1)`, `k ∈ {0, 1, 2}`.  Which class do the
committed boundary data select — and is it nontrivial?

**Scout disclosed in full — the expected arithmetic, so nothing poses as
blind:**

1. **Route one (the linking table):** g.626's committed per-class
   fractional parts `{0: 0, 1: 1/3, 2: 1/3}` fit `q_k(n) = k n²/3`
   uniquely at `k = 1` (`q_1 = (0, 1/3, 4/3 ≡ 1/3)` ✓; `k = 2` gives
   `(0, 2/3, 2/3)` ✗; `k = 0` gives zeros ✗).  The fit is exact and
   exclusive.
2. **Route two (the η-ledger, independent summands):**
   `η(χ₁) − η(χ₀) = −25/144 − 167/144 = −4/3 ≡ 2/3 (mod 1)`, halved
   from the APS boundary term: `(η(χ₀) − η(χ₁))/2 = 2/3 (mod 1)` — the
   INVERSE nontrivial class element; g.628's integrality coincidence
   is exactly the statement that the two routes cancel to integers
   (`1/3 + 2/3 ≡ 0`), so they land in the SAME nontrivial Z₃ class up
   to the orientation convention.
3. **Expected verdict: `k = ±1 ≠ 0` — NONTRIVIAL**, sign
   convention-covariant, with the contract's committed `c = 1/3`
   clause the same datum one level up.
4. **The consequence, judgment-tagged (external-standard,
   Dijkgraaf–Witten / anomaly inflow):** a finite-group symmetry
   carrying a nontrivial H³ class admits no symmetric, trivially
   gapped realization — conditional on reading the deck Z₃ as a global
   symmetry of the boundary sectors with this inflow class, the
   boundary theory must be gapless, symmetry-broken, or topologically
   ordered.  A census-grade "reason light deck-charged matter must
   exist", claimed at exactly that conditional grade and no higher.

Registered blind: the arithmetic (both fits), the exclusivity, and
whether the routes are consistent.  **Kill: `k = 0`, or inconsistent
classes beyond orientation — the idea dies and is recorded dead.**

## Registered exits

1. **EXIT NT — NONTRIVIAL CLASS** (`k = ±1`, both routes, orientation
   covariant; the conditional consequence recorded).
2. **EXIT T — TRIVIAL** (`k = 0`: the idea dies).
3. **EXIT X — INCONSISTENT** (the routes disagree beyond orientation —
   a finding about the committed record, reported as such).
4. **EXIT H/P — evidence/provenance failure.**

Everything above this line was frozen before the certificate was created or
run.

## Audited evaluation record (2026-08-21)

```text
6/6 checks passed -- FIRST RUN (one pre-run correction, disclosed: a
drafted provenance check contained a vacuous "or True" clause -- the
"check that couldn't fail" anti-pattern -- and was removed before the
first execution)
EXIT NT -- NONTRIVIAL CLASS (k = +-1; two routes; orientation covariant)
COMMON_ID=sc685-9b176d0ea049b069efd3
PAYLOAD_SHA256=9b176d0ea049b069efd3f9beb1a67e39053224bfa659fccb2027338f22a615d7
```

**The committed boundary data select the NONTRIVIAL class of
H³(Z₃, U(1)).**  Route one: the g.626 linking table `{0, 1/3, 1/3}`
fits the quadratic refinement `q_k(n) = k n²/3` uniquely at `k = 1`
(`k = 0` and `k = 2` excluded exactly).  Route two: the η-ledger gives
`(η(χ₀) − η(χ₁))/2 ≡ 2/3 (mod 1)` — the inverse nontrivial element —
and g.628's integrality coincidence is precisely the cancellation
`1/3 + 2/3 ≡ 0`: the two independent routes land in the same
nontrivial class up to orientation.  The contract's committed
`c = 1/3` is the same datum one level up.

**The consequence, at exactly conditional census grade
(judgment-tagged, Dijkgraaf–Witten/inflow):** conditional on reading
the deck Z₃ as a global symmetry of the boundary sectors carrying this
inflow class, no symmetric trivially-gapped realization exists — the
boundary theory must be gapless, symmetry-broken, or topologically
ordered.  **The record contains a candidate reason why light
deck-charged matter must exist.**  Whether to promote this reading to
a registered principle is a successor decision, not made here.
