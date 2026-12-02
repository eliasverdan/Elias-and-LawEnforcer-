> # PARTLY STALE — the kernel-equality reading is SUPERSEDED
> **Withdrawn:** any reading of this gate as establishing *actual kernel
> equality*. The proof-round6 descent audit shows a common principal symbol
> and index do **not** identify the APS and completed-wall kernels.
> **Stands:** the 20/20 domain-equivalence certificate as an exact-spectrum
> and collar-model result. **Successor:**
> `BENCHMARK_FAITHFUL_QUOTIENT_EFT_OPERATOR_GATE_v94.md` (gate 604).

# APS/transmission domain-equivalence gate (v94)

**Gate 442 — 2026-08-04**
**Certificate:** `scripts/442_aps_transmission_domain_equivalence.py` — **20/20 PASS**
**Consumes:** gate 438 §2 (the OPEN domain-equality caveat), gate 383
(flat-twist harmonic ledger `h = 0`), the committed wall/coercivity gates.
**Type:** deterministic proof/consistency certificate (exact spectra +
solvable collar model); no scans, no fits.

## 1. Executive verdict

**The gate-438 OPEN caveat is DISCHARGED, conditionally on the
product-collar reduction of the committed wall setup.**

THEOREM (domain equivalence).  In the product-collar reduction, the
outward-APS and completed-wall/transmission realizations of the sector-a
chiral operator on the Wilson complement have equal kernels and cokernels
whenever the sector boundary operator `A_a` is invertible.  The
discrepancy space between the two domains has dimension exactly
`dim ker A_a` (the bounded extended-solution / limiting-value space), so
the honest general bookkeeping `(1 + r_a, r_a)` carries
`r_a ≤ dim ker A_a`, and:

- the committed record forces `ker A_a = 0` in every character sector —
  two independent routes: (i) the flat-twist harmonic ledger `h_a = 0`
  (gate 383), re-derived here from spectral positivity (the round-cover
  Dirac spectrum `±(3/2 + k)` has no zero eigenvalue and every
  quotient-sector spectrum is a sub-multiset; Friedrich bound `9/4`
  attained; Lichnerowicz `R = 6 > 0` independently agrees); (ii) the
  committed wall coercivity gap for the completed-wall reading;
- hence `r_a = 0` and both realizations give `(dim ker, dim coker) =
  (1, 0)` per sector;
- the analytic index is realization-independent for EVERY `r_a`
  (`(1+r) − r = 1`), so gate 438's index-level statements never depended
  on the caveat; what the equivalence adds is that the **actual-bundle**
  (non-virtual) representation of `K_ADE` is also realization-independent.

## 2. Conditionality — stated precisely

The one hypothesis not proved here is the identification of the
outward-APS boundary operator with the committed sector operator whose
invertibility the record certifies.  Two committed readings both satisfy
it: the round twisted Dirac operator on `S³/T*` (flat-twist ledger,
`|λ|_min ≥ 3/2`), and the completed-wall operator with its certified
coercivity gap.  A hypothetical third reading in which the collar
boundary operator acquires an exact zero mode from uncommitted wall data
would reopen `r_a ≠ 0`; no such datum exists in the record.  Grade:
**derived, conditional on the product-collar reduction** (the same
conditionality class as the committed wall gates themselves).

## 3. The mechanism, exactly

The solvable collar model (`D = d/dx + A` on the half-line) verifies:

- `A` invertible ⟹ bounded = decaying = L² solutions; APS, L²-maximal
  and transmission kernels coincide (S3);
- one zero eigenvalue of `A` admits exactly one bounded extended solution
  (constant along the collar) — admitted by transmission-type matching,
  not counted by strict L²/APS — so the discrepancy is EXACTLY
  `dim ker A`, and scales linearly (S4);
- the index is blind to all of this (S5).

This is the standard APS extended-solution mechanism; the certificate
pins it as exact bookkeeping rather than citing it.

## 4. Consequences

1. Gate 438 §2's "not silently assumed" item is now a theorem with a
   named hypothesis; the transport construction's carrier
   `K_X = X × K_ADE` is well-defined on either realization.
2. No committed number changes (the index was already
   realization-independent).
3. Combined with gate 441: the local family package now has exactly TWO
   open structural clauses (the `P_ADE^mat` identification, certified
   irreducible) and ONE discrete normalization fork (Haar 1 vs η-weighted
   167/25) — nothing else.

## 5. Propagation — not executed

After author approval: append the discharge note to gate-438 §2 and to
`BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md`'s postscript.  Next free
script: 443.
