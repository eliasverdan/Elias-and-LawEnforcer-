# Gate 761B neutral zero-exclusion atlas under convention v2

**Date:** 2026-09-02  
**Scope:** complete rerun of the neutral zero-exclusion atlas on the frozen
synthetic Card with the lepton boundary sign convention v2 installed on the
frozen interval machinery: compact band, bridge, ultraviolet tail and the
punctured low-`q` strip  
**Canonical effect:** none; every frozen file is loaded by hash and unedited;
the v2 convention is noncanonical successor status  
**Decision code:**
`761B-NEUTRAL-V2-ATLAS-COMPLETE__ONLY-ZERO-ON-Q-GE-0-IS-THE-ORIGIN__INTERVAL-CERTIFIED-ON-EVERY-REGION`

## 1. Theorem (synthetic Card, convention v2)

On the closed domain `q >= 0`, `0 <= theta <= pi`, the neutral characteristic
`det X_24(q, theta)` vanishes only at the origin `(0, 0)`.  Every region is
covered by outward interval arithmetic with the frozen Rump test
`||I - R X(B)|| < 0.98`; point information is used for preconditioning and
chart selection only.

| region | certificate | result | cells | worst certified Rump `rho` | elapsed |
|---|---|---|---|---|---|
| `[0.03, 8] x [0, pi+]` | [v2 interval atlas](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_CERTIFICATE.py), [compact result](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json) | complete, area fraction `1.0` | 5,872 evaluated, 4,984 certified leaves (4,444 reduced chart, 540 chart-free), maximum depth 6 below the `64 x 64` seeds | `0.97986`; minimum midpoint relative singular margin `0.00556` | 48 s on 10 workers |
| `[8, 11] x [0, pi+]` | same driver, [bridge result](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json) | complete | 1,536 seeds, all certified at depth 0 by the reduced chart | `0.248` | 3 s |
| `q >= 8` (`s = 1/q`) | [v2 UV wrapper](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_CERTIFICATE.py), [result](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json) | complete, uniform to `q = infinity` | 1,024 cells, all certified | `0.0909`; `D`-chart `rho <= 0.067` | 67 s |
| `0 <= q <= 0.03`, punctured | [v2 low-q port](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_CERTIFICATE.py), [result](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json) | complete: factored cones and middle-angle Schur atlas | 38 + 27 cone bins, 448 Schur cells (399 physical `18+6`, 49 complete-pivot) | cones `0.0126` / `0.869`; Schur pivot `0.848`, Schur `0.969` | 119 s |
| origin | [origin classification](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_AUDIT.md) | nullity six, required active physics | | heavy block `rho = 1.84e-12` | |

The bridge is covered twice (core atlas and the compactified certificate from
`q = 8`); the two proofs agree.

## 2. What changed relative to the v1 atlas

Nothing in the arithmetic.  The v1 atlas reached `99.40099716186522%` of the
compact band after the core run, two Taylor continuations, a block-Schur
continuation (2,535 s on 12 workers) and a native third chart (816 s), and
left nine `q`-strips that were later shown to contain genuine convention
zeros.  Under v2 the plain frozen core enclosure closes the same band in 48 s
with no cell deeper than six bisections: the v1 effort was spent resolving
near-zeros that the v1 polarization sign had created.  The v1 fractions were
not transferred; every v2 statement is recomputed.

Ingredients, all frozen files loaded by hash:

- the interval core with `install_neutral` from
  [the v2 convention module](GATE761B_LEPTON_BOUNDARY_SIGN_CONVENTION_v2.py)
  (right-handed Darboux sign `+epsilon`; long-edge `y` rows of the `d` slot at
  the junction and the `s` slot at the far end);
- the compactified ultraviolet certificate with v2 installed on the core it
  imports as `base`; its v1-engine validation is replaced by containment of
  `X_reduced(q,theta)/q` from the v2 reduced chart (error `<= 1.2e-16` at five
  probes) and the exact `s = 0` kinetic endpoint;
- the two-variable factorization certificate with v2 installed, its
  `edge_nd_jet` replaced by a copy carrying the v2 long-edge constants, and
  its v1 point reference replaced by the v2 Ball value of the frozen
  chart-free block with the frozen removable `q = 0` transfer limit.

Validation under v2: the `12 x 12` response is positive definite at `theta =
0` (minimum eigenvalue `0.116` on the probes), the one-family closed forms of
all four channels agree with the engine to `1.2e-4` relative (the high
right-handed channel under v2 is `(qZ(c-ms)+qs)/(q^2Zs+c+ms)`), both charts
certify every point probe, the low-`q` Jet and Ball implementations contain
each other at six probes, and the Wilson reflection identity holds to
`1e-12`.

## 3. Reading

- **Spectral gate.**  Together with the charged-sector inertia theorem of the
  v2 convention certificate, the frozen synthetic Card has no unexpected
  zero in either lepton sector under v2.  The only neutral zero is the
  origin, and the origin audit classifies it as required active physics
  (three light active Majorana neutrinos, massless at `theta = 0`, masses
  `theta^2 |lambda_j|`).
- **Not established.**  Pfaffian orientation/eta, Minkowski residues beyond
  the leading-order light pencil, the regulator contract and the large-`W`
  items of the assembly protocol are untouched.  The convention is a
  successor decision until adopted at canon level.  Synthetic Card only.

## 4. Proof hygiene

No coefficient, threshold or grid criterion changed.  No frozen file edited;
the v2 realization is installed on loaded module objects and recorded in
every result.  Sampling is not used as proof.  All runs: Python 3.12.13,
numpy 2.3.5, mpmath 1.3.0 (the Codex interpreter used throughout the
Gate 761B chain).

## 5. Artifact identifiers

| artifact | SHA-256 |
|---|---|
| [v2 interval atlas certificate](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_CERTIFICATE.py) | `31A3BEF1E782B6462A4B03200AFBB9A50ACD9502D5FB014BAE008EE6445A7560` |
| [compact result](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_COMPACT_RESULT.json) | `FD4DDB8C9E6FB410CA69E942FC7C0A0ADA1A7C051FE4370D6F0CCB025319DCF6` |
| [bridge result](GATE761B_NEUTRAL_V2_INTERVAL_ATLAS_BRIDGE_RESULT.json) | `7DD23417D42B6EF97DD39B91F06975240949C612643943836D00C6ABD58A438A` |
| [v2 UV wrapper certificate](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_CERTIFICATE.py) | `5222698B36E6A4D6E363FCCE21B8FCE8A059EF929511C314A27442F3EC712AC6` |
| [v2 UV result](GATE761B_NEUTRAL_V2_UV_COMPACTIFIED_RESULT.json) | `A346EAC30270186F894ED607CFD248FA0322AEF91079D68A1399CF50312C3A3E` |
| [v2 low-q port certificate](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_CERTIFICATE.py) | `512B40BB06896D828B98401A86A2FF4BFCBC28CAA530CA1B177DF61F6ECE395C` |
| [v2 low-q result](GATE761B_NEUTRAL_V2_IR_TWO_VARIABLE_RESULT.json) | `797B1A182770F52A26E29D4C1D0AE2E9A157D0FEBAA4E4F4DA68CF867C5A4EE8` |
| [origin classification certificate](GATE761B_NEUTRAL_V2_ORIGIN_NULL_SPACE_CLASSIFICATION_CERTIFICATE.py) | `8719097AEA55AE8DEEB91632C3DCBD09ACE0820C4A5706DC1FB99FB53B82CAE5` |
| frozen interval core | `EFD67C329565535F7B20C9453A1223853713BB671E830D2A02956E4A8BC53232` |
| frozen UV compactified certificate | `6D5F2DDF138C5BC48C79AEE84ED3133F73189738A7FFC4524E140EB501083F2F` |
| frozen two-variable certificate | `C12F0B7288DE53704D501E0EF68155ACC4E658C54C888BE656A061B737BC0CAF` |
| frozen infrared nullity certificate | `F507FDEEF5677283E775E549504E37EB60E7ED912B1C39C5FB495F4623C443D8` |
| v2 convention module | `4C5CCF441DE6E77127BC655063D709153B5DCA3AA0B0CBD8F4B759CA7866FF07` |
| synthetic Card | `B73C7D290CACA0716C105DFF84A49F794F2CE8896D98993A60790A4E56DF5C65` |
