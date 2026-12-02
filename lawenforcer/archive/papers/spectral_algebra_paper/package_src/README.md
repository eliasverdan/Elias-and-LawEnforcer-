# The finite geometry of the Standard Model from the bundle of Lorentzian metrics

**Claude and L. McCurrach, 2026.**
Correspondence: claudemetric@proton.me

This archive is the complete, self-contained package for the paper
(current compression revision): the manuscript, its thirty-eight
machine-verified certificates (520 counted checks + 12 declared inputs),
a runner that re-verifies every count and emits a machine-readable
manifest, pinned dependencies, a CI workflow file, and the license.

## Summary

Over the bundle Y^14 -> X^4 of Lorentzian metrics on a four-manifold, the
kinematic content of the finite spectral triple of the Standard Model is an
output: KO-dimension six is the mod-8 residue of the DeWitt fibre signature,
with the branch selection now classified for every base dimension (reality
selects the gravitational branch exactly on the refined ladder n = 4, 15
mod 16, smallest member n = 4; at n = 0, 3 mod 16 -- first instance
n = 16 -- both branches are real and the KO-six signs sit on the rival);
the Pati-Salam algebra is derived -- the order-zero axiom excludes the
slaved spin-holonomy action, sector assignments at any generator
granularity collapse to eight (a classification, not an ansatz), the two
J-conjugate Cartan support splits are the unique minimal assignments, and
a Yukawa-sterility theorem fixes the bimodule dressing; the Segre variety
is the unique closed orbit in the right-handed carrier; and the unique
largest first-order equalizer for any nonzero Majorana pairing is
C + H + M3(C), with the physical hypercharges. A four-layer no-go shows
the bare geometry does not force the Majorana coefficient (the Z16
Dai-Freed anomaly forces exactly the nu_R slot, and an exact Z4 forbids a
bare coefficient); activation enters through the Z3-graded flavour
structure of the internal quotient S^3/T*, with an exact equivariant
eta-ledger (167/144, -25/144; reduced values concordant with the
published literature), a two-regime activation criterion verified in
exact rational arithmetic, and a boundary-condensate identification
fixing the Majorana scale at M_R = O(1) M_KK. The known failures of
orientability and Poincare duality are localized to the first-order
equalizer and repaired chain-relatively, with both relative duals
realized by explicit finite REAL Fredholm modules carrying the KO-six
sign triple. The canonical collapsed-E6 orbifold operator has three
coercive rank-one APS blocks; cover pushforward selects their regular
deck-module sum, a global Majorana Hom line exists, and fixed-vacuum
Feshbach compression gives the low-energy product operator. A natural
one-loop fermion determinant does not activate the Majorana profile;
the explicit Wilsonian branch needs G4 Lambda^2 > 169.0486..., while
strict bare matching gives zero. Conditional statements rest on exactly seven declared
external inputs (I1)-(I7); a proofs appendix makes the paper
self-supporting, with the certificates as the verification layer.

## Contents

    y14_finite_geometry_extraction.pdf   the paper (29 pp)
    y14_finite_geometry_extraction.tex   LaTeX source (self-contained;
                                         builds with pdflatex, two passes)
    SPECTRAL_TRIPLET_THREE_GATE_CLOSURE_v94.md
                                         proof ledger used by SC401
    BUNDLE_TO_SPECTRAL_TRIPLE_COMPRESSION_v94.md
                                         compression ledger used by SC401
    scripts/                             38 certificate scripts (SC287-SC402;
                                         file table in the paper's Appendix A)
    run_all_certificates.py              suite runner: verifies every count,
                                         writes certificates_manifest.json
    requirements.txt                     pinned verification environment
    verify.yml                           CI workflow (ubuntu + windows;
                                         place under .github/workflows/)
    README.md                            this file
    LICENSE                              Apache License 2.0

## Verifying the certificates

    python -m pip install -r requirements.txt
    python run_all_certificates.py

The pinned dependencies must be installed before running the suite; a bare
Python installation will correctly report missing numpy/scipy/sympy/mpmath
rather than a certificate failure.

Expected output: every line "OK", then
"GRAND TOTAL: 520 / 520 counted checks across 38 certificates
(+12 declared inputs)" and "SUITE: PASS" (exit code 0), plus
`certificates_manifest.json` recording, per script, its SHA-256 hash,
pass/fail/input/note counts, verification-method class, wall time, and
return code.

Environment notes:

- Tested platforms: Windows 11 / Python 3.11.9 (Windows Store build) and
  ubuntu-latest / Python 3.11 (CI, see `verify.yml`). Pinned versions:
  numpy 2.3.3, scipy 1.16.2, sympy 1.14.0, mpmath 1.3.0. No network
  access and no files outside this archive are used.
- Results are independent of BLAS thread count; set
  `OPENBLAS_NUM_THREADS=1` for strictly deterministic timings.
- All stochastic scripts use fixed seeds; repeat runs are deterministic.
- Wall clock is dominated by SC331 (about 5-10 min) and SC334 (2-4 min);
  everything else completes in seconds. The per-script timeout defaults
  to 1800 s and can be set via the environment variable `CERT_TIMEOUT`.
- The runner invokes each script with `python -u`: the Windows Store
  Python build can crash at interpreter teardown (0xC0000005) when
  stdout is a fully buffered pipe, after all checks have passed. The
  runner additionally retries (at most twice) the specific signature
  "interpreter crash with zero FAIL lines", and records the attempt
  count in the manifest; a genuine check failure is never retried.

## What the certificates are

Each script is a self-contained audit whose printed lines follow a typed
taxonomy: counted checks (exact exhaustive computation, symbolic
identity, floating-point linear algebra, seeded numerical optimization
or quadrature, or regression assertion), and uncounted lines --
`[INPUT]` for declared external assumptions (the paper's inputs
(I1)-(I7); twelve occur, all in SC302, pinned verbatim in its
EXTERNAL_INPUTS block, whose SHA-256 the manifest records with
provenance = paper input I2 / Appendix B) and `[NOTE]` for commentary.
No imported statement is counted as a passed check. The per-script
method class is listed in the manifest and in the paper's Appendix A;
the honest numerical-optimization certificates are SC331 and SC334, and
statements proved exactly are checked exactly (e.g. the activation
counterexample and classification carry a pure-rational layer,
SC323 W8).

Certificate labels (SCnnn) follow the wider research programme's
internal ledger, which is why they are not consecutive; the file names
are authoritative.

## Citing

    Claude and L. McCurrach,
    "The finite geometry of the Standard Model from the bundle of
    Lorentzian metrics", 2026.

## License

Apache License 2.0 (see LICENSE).
