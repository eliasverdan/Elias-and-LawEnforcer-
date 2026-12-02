# Gate 761A neutral native-sign no-fit rerun

**Date:** 2026-09-01  
**Decision:** `NEUTRAL-MAGNITUDE-DIAGNOSTIC-RECOVERED / GLOBAL-REAL-ETA-OPEN`  
**Canonical effect:** none

## 1. Result

The provisional neutral Card-A coefficient point is **not** excluded by the
six Euclidean contour zeros reported under the frozen version-1 convention.
Those zeros disappear when the conjugate Majorana pairing is given the
relative minus required by the repository's already-fixed Euclidean
Weyl/Grassmann order.

No Card coefficient, mass, bridge, kinetic matrix, grid, tolerance or Wilson
angle was changed.

With this one derived sign override:

- all ten registered neutral-magnitude tests pass;
- all six previously located zeros are lifted;
- adaptive sign scans on `theta=0`, `0.7` and `pi` find no sign-changing root
  on `0.03 <= q <= 8`;
- the smallest reduced-kernel relative singular margin on those three scans is
  `1.9234073296924662e-4`;
- the frozen chart-free `65 x 65` diagnostic passes with minimum relative
  margin `1.1963893147548055e-8`.

This recovers the **magnitude-slice computation**, not Gate 761.  The physical
two-edge Real lift, eta/Pfaffian orientation, interval zero enclosure,
Minkowski residues, gauge/ghost determinant and complete Wilson potential
remain open.

## 2. Why the sign is derived rather than fitted

In the fixed charged/Weyl convention,

\[
 \sigma_E^4=iI_2,\qquad \bar\sigma_E^4=-iI_2,
 \qquad K=i\bar\sigma_E\!\cdot p=pI_2
\]

on the Euclidean-four axis.  For the fixed Nambu order, conjugating
`psi^T epsilon psi` reverses two Grassmann-odd factors.  Hence

\[
 \mathcal A_{\rm native}=
 \begin{pmatrix}
   m\epsilon&-K^T\\
   K&-m^*\epsilon^*
 \end{pmatrix},qquad
 \operatorname{Pf}\mathcal A_{\rm native}=-(p^2+|m|^2).
\]

The frozen version-1 combination instead used the same `K=pI_2` but a plus
sign in the lower pairing block, producing `|m|^2-p^2`.  The change made here
repairs a convention inconsistency; it does not choose a numerical parameter.

An exactly congruent representation uses `K=ipI_2` and the plus lower block.
It requires the corresponding rephasing of the complete hole/Real sector.
Inserting `i` only into the neutral kinetic block would mix conventions and is
not the repair used in this rerun.

## 3. Reproducible artifacts

| Artifact | SHA-256 |
|---|---|
| `GATE761A_NEUTRAL_NAMBU_RELATIVE_SIGN_AUDIT.md` | `2ea08e3a365d8f531d83ecf1d1eec386cfad83535dbbeea7c16ef83e868ed994` |
| `GATE761A_NEUTRAL_EUCLIDEAN_WEYL_SYMBOL_AUDIT.md` | `5dc21bd0a1d37936d4c9c0f0c7c52219c982cb26dd2132d4dc237406366649c3` |
| `GATE761A_NEUTRAL_EUCLIDEAN_WEYL_SYMBOL_PROBE.py` | `2e45538d5d3d943dbaa0364e5b469ceaf91839f087b5b9a5043d293ad4f1053d` |
| `GATE761A_NEUTRAL_NATIVE_PAIRING_SIGN_DIAGNOSTIC.py` | `a38bad10728751333d8d7ea2cc9d656293a2d28e931ea9bb08ed90af5b389bab` |
| `GATE761A_NEUTRAL_NATIVE_SIGN_OLD_ZERO_RECHECK.py` | `f0612d2bcdc46b3620256129adac4d9bcea4483bf6fa9b6a177fd28c991fbde` |

Frozen inputs retained by the diagnostic:

- neutral engine:
  `c72769098c2fb79df2f0f80863675145b3e726af036c640910cd5eef649b05ab`;
- neutral protocol:
  `a7a3e974f4276d39dac8bcb9133b8a75ea5865d0815ebcc168cfa46553b356f2`;
- synthetic Card A:
  `b73c7d290caca0716c105dff84a49f794f2ce8896d98993a60790a4e56df5c65`.

The wrapper imports the frozen engine, replaces only the lower local pairing
sign in memory, runs its complete test suite, and exits nonzero if that suite
fails.  It neither edits nor silently promotes the frozen files.

## 4. Full registered rerun

| Test | Result | Principal diagnostic |
|---|---|---|
| T1 frozen inputs and structural Card | pass | all frozen hashes and validator checks retained |
| T2 Real map and antisymmetry | pass | maximum error `8.7383e-17` |
| T3 bare Wilson anchor | pass | maximum error `2.2728e-14` |
| T4 chart-free cap congruence | pass | maximum log-magnitude error `8.5265e-14` |
| T5 Pfaffian and high/long Schur algebra | pass | relative Pfaffian-square error `3.4684e-15`; Schur error `5.3291e-15` |
| T6 family covariance | pass | error `8.8818e-16`; negative control changes result by `3.3457e-4` |
| T7 Wilson evenness/periodicity | pass | maximum error `7.1054e-15` |
| T8 ultraviolet magnitude diagnostic | pass | log ratio at `q=12`: `-7.5801e-10` |
| T9 completeness controls | pass | every registered mass, bridge and kinetic insertion changes the response |
| T10 compact chart-free zero diagnostic | pass | `4225` evaluations; minimum margin `1.1964e-8` |

The T10 minimum occurs at the edge of the registered box,
`(q,theta)=(8,pi)`.  That value is above the preregistered `1e-10` floor but
is not an interval proof and should not be extrapolated into one.

## 5. Recheck of the six old roots

At `theta=pi`, the corrected reduced-kernel margins at the old root locations
are:

| old `q` | corrected relative singular margin |
|---:|---:|
| `0.4550948599400033` | `0.10722240787722241` |
| `0.5842387605872135` | `0.13647880507431370` |
| `0.6736263733574233` | `0.15314665329300572` |
| `5.862316626983889` | `0.024124253724598633` |
| `6.966058998836324` | `0.0035115254365345135` |
| `7.956618791368589` | `0.05483543321356382` |

These are no longer near-null directions.  On comparable 257-point adaptive
scans, no Pfaffian sign change occurs on any of the three tested Wilson-angle
slices.  The minimum reduced margins are:

| `theta` | minimum margin | `q` at minimum |
|---:|---:|---:|
| `0` | `1.9234073296924662e-4` | `0.03` |
| `0.7` | `3.434401469338862e-4` | `6.9103515625` |
| `pi` | `3.386478222886342e-4` | `6.9103515625` |

This is strong finite diagnostic evidence, not a global no-zero theorem; an
even-multiplicity zero between sample points would require interval singular-
value enclosure to exclude rigorously.

## 6. What is and is not rescued

Rescued:

- the all-left mass/kinetic coefficient ledger as a continuous magnitude
  calculation;
- the chart-free Pfaffian-cap algebra;
- family covariance and the Wilson magnitude symmetries;
- the synthetic coefficient point from the specific false-zero objection.

Not rescued:

- derivation of the partial particle--hole map from the metric bundle;
- the five-dimensional two-edge charge-conjugation/Real lift;
- the global Pfaffian orientation and eta phase;
- a regulator-independent full-domain zero/gap theorem;
- the gauge/ghost/BFV determinant;
- Gate 761 re-entry or Gate 762 phenomenology.

## 7. Next neutral target

Write a version-2 protocol in one explicit Spin/Real basis.  It must transport
the edge response, local kinetic contacts, all Dirac bridges, both Majorana
blocks and the Pfaffian orientation through the same Nambu congruence.  The
free massive anchor must be the first required test.  Only after that protocol
is independently fixed should this successful sign diagnostic be promoted to
a candidate physical neutral engine.

The Wilson-line/metric-section Higgs mechanism is untouched: the repaired
neutral response is one fermionic contribution to its eventual effective
potential, not a replacement source of electroweak breaking.
