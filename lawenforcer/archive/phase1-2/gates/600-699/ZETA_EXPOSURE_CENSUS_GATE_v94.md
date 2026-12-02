# Gate 652: the ζ-exposure census — how far does the Gate-638/650 mandate reach? (v94)

**Planned certificate:** `scripts/652_zeta_exposure_census.py`

**Registration frozen on 2026-08-20 before the certificate existed.**  This
gate may create or modify only this note and the planned certificate.  All
committed scripts, gate notes, the monolith and the predictions ledger are
read-only inputs.

**A hand scout preceded this registration and is disclosed in full in §2,
including the expected dichotomy theorem and the expected exit.**
Registered blind: the census table's verified evidence, the exact
energy-weight constant, the numerical agreement values.

## 1. Question

Gates 637/638/650 established: for the `Z_3`-split tower, ζ-continuation of
a **coupling-matching** (log-weighted) trace discards a physical
`ln Lambda` term.  Script 198 cited in-framework ζ precedent (sc.129/130);
sc.110's Casimirs, `V_CW = 977/1944`, and the `Lambda_det` determinant
chain all use ζ/Hurwitz continuations.  Honesty requires a containment
census:

> Which committed ζ/Hurwitz-regularized quantities are exposed to the
> mandate, and which are provably safe — and is the damage contained to the
> matching lineage already adjudicated by Gates 633–651?

## 2. Disclosed scout

**(a) The dichotomy, expected as a theorem.**  The exposure is set by the
order of the regulator's Mellin pole at `s = 0`, i.e. by the per-state
weight's infrared behaviour:

- **log-weighted sums** (`L(x) = -ln x + c + ...`, coupling matching):
  double pole ⟹ the holonomy-charged sectors carry `ln Lambda` with the
  edge coefficient — ζ discards physics.  This is Gates 633/637/638/650.
- **power-weighted sums with a smooth profile** (`sum c_l (l+a)^m f((l+a)/N)`,
  `f(0)=1` — the Casimir/vacuum-energy class, `zeta(-1/2)`-type): simple
  pole ⟹ the charged sectors contribute a `Lambda`-INDEPENDENT constant
  equal to `sum_k chat_k Phi(omega^k, -m, a)` — **exactly the ζ value, for
  every admissible `f`**.  For this class ζ and cutoff agree on the charged
  content; scheme sensitivity is confined to `Lambda`-power terms from the
  smooth (holonomy-neutral) parts, which are standard vacuum counterterms.

Expected numerical exhibit: for the pattern `p` with weight `(l+a)^1`,
several smooth profiles agree with each other and with the exact
Apostol value `sum_k phat_k Phi(omega^k, -1, 3/2)` (to be computed exactly,
blind), with fitted `ln N` slope consistent with zero — the mirror image of
Gate 637's log-universality table.

**(b) The committed record's own structure** (expected evidence):

- The load-bearing `D_CW`/`V_CW` magnitude rests on the **Casimir energy
  `(1/2) zeta_rel(-1/2)`** (sc.129/130, exact Bernoulli), NOT on the 3D
  log-determinant `zeta'(0)`: sc.110's own banner records the
  `zeta'(0) -> zeta(-1/2)` correction, and sc.129 states the ultrastatic 4D
  log-det reduces per unit time to exactly this Casimir energy.  The sign
  rests on sc.122's character threshold — characters, not regularized sums.
  `V_CW = 977/1944` is an exact Bernoulli/Hurwitz assembly (sc.197 layer A).
  **All in the safe class.**
- The η-ledger scripts are fixed-geometry spectral invariants with no
  cutoff variable — safe by type.
- Many `lgamma` hits are combinatorial (factorials), not regularization.
- The exposed class is therefore expected to be exactly the **matching
  lineage** (196/197-consumption/198/263), already adjudicated by 633–651.

**Expected exit: K — CONTAINED**, with named residue: (i) smooth-part
vacuum `Lambda`-powers in relative Casimirs (standard counterterm
absorption, common to both compared vacua where the Weyl parts agree);
(ii) any *future* log-weighted relative object must be cutoff-read;
(iii) the superseded `zeta'(0)` audit-history scripts remain superseded.

## 3. Obligations

**O1 — mechanical census.**  Enumerate every committed script matching the
regularization pattern (`hurwitz|zeta_H|lgamma|lerch`); record each with its
matched marker.  For the NINE load-bearing named files — 105, 106, 110, 122,
129, 130, 196, 197, 198 — verify a typed classification with quoted evidence
from the file itself.  The remaining hits are listed with markers and a
class column explicitly labelled JUDGMENT.

**O2 — the dichotomy theorem, exhibited.**  (i) Log weight: anchor on Gate
650's certified nonzero slope.  (ii) Energy weight `(l+a)^1`: compute the
exact Apostol constant in `Q(zeta_12)`; verify numerically that at least
three distinct smooth profiles converge to it with `ln N` slope consistent
with zero; state the pole-order mechanism.  Failure of the zero-slope or
agreement tests is `EXIT X` evidence, not a tuning target.

**O3 — suspect adjudication.**  With quoted evidence: sc.110's internal
supersession; sc.129/130's Casimir class and the 4D-reduction sentence;
sc.122 sign-via-characters; `V_CW = 977/1944` exact-rational assembly;
the matching lineage's exposure already adjudicated (633–651 exits
retained).

**O4 — containment statement and residue.**  State what is contained, what
is residue, and that any reopening requires exhibiting a LIVE committed
quantity in the log-weight class outside the matching lineage.

## 4. Registered exits

1. **EXIT K — CONTAINED:** the dichotomy holds; every load-bearing
   non-matching ζ-site is in a safe class; the exposed class is exactly the
   matching lineage.
2. **EXIT X — NEW EXPOSURE:** a live committed quantity outside the
   matching lineage sits in the log-weight class, or the energy-weight
   class fails its `Lambda`-independence test.
3. **EXIT J — CLASSIFICATION BLOCKED:** a load-bearing site cannot be
   classified from committed evidence.
4. **EXIT H — NOT ESTABLISHED.**  5. **EXIT C — ANCHOR FAILURE.**
6. **EXIT P — PROVENANCE/SCOPE FAILURE.**

Everything above this line was frozen before the certificate was created or
run.

## 5. Audited evaluation record (2026-08-20)

```text
18/18 checks passed
EXIT K -- CONTAINED
COMMON_ID=sc652-a305f151c71aef54b7d6
PAYLOAD_SHA256=a305f151c71aef54b7d6e58cd26e64c7a7a8ba28985c7005dacf2af849a83d03
```

- **The dichotomy, exhibited:** the energy-weight (Casimir-class) charged sum
  is `Lambda`-INDEPENDENT and equals the exact ζ/Apostol value — which comes
  out **`1/3` exactly** (`sum_k chat_k Phi(omega^k,-1,3/2) = 1/3`, field
  identity; three smooth profiles agree to `3.9e-10`, slopes `< 3.4e-7`).
  The log-weight class carries Gate 650's certified nonzero slope.  Mechanism:
  Mellin pole order at `s = 0` (double for log-singular per-state weights,
  simple for smooth-profile power weights).
- **Census:** 44 sites; the nine load-bearing named files carry verified
  quoted classifications; 35 remaining hits coarse-classified, labelled
  JUDGMENT.  **Exposed class = exactly `198_ps_matching_one_loop.py`** — the
  matching lineage adjudicated by Gates 633–651.
- **Suspects:** `D_CW`/`V_CW` magnitude rests on the `zeta(-1/2)` Casimir
  class (SAFE); sign on sc.122's character threshold; the `zeta'(0)` log-det
  is the record's own recorded supersession; `V_CW = 977/1944` exact
  Bernoulli assembly (SAFE).
- **Disclosed run history:** first run 16/18, EXIT H — two evaluator
  defects: a census clause requiring the named files among the four-marker
  hits (my own registration never required it) and a `sech^2` truncation at
  `x = 9` whose tail is `~5e-2` (range extended to `x = 22`).  No tolerance
  or exit altered; the registered tolerances were then met with four orders
  of margin.
- Containment residue as registered.  No row or monolith edit; author
  decisions.
