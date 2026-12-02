# Validation and handoff: PQ quality and flavour selector

7 September 2026. All owned work is in new artifacts with prefix
`PQ_QUALITY_FLAVOUR_SELECTION_2026-09-07`. Earlier research notes, frozen Card and
engines, canon and monolith were not edited by this task.

Run completed successfully using:

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' '<repo>\audits\PQ_QUALITY_FLAVOUR_SELECTION_2026-09-07.py'
```

The checker returned exit code 0 after final scope corrections. It verifies all
Abelian cubic and gravitational sums, SU3-squared-X, PQ mixed-Abelian sums and
one-loop charge coefficients with exact fractions for N=6,10,12. The analytic
charge identities establish the full even-N family. The mod-two AHSS matrices
have incoming/outgoing ranks 4/3 and zero remaining total-degree-five entry.
The old-spectrum obstruction has exact witnesses -3 and 2. The all-polynomial
dimension proof is an analytic counting inequality; its 735 finite charge
identity checks are transcription diagnostics, not a substitute for that proof.

Exact flavour checks give I2=-1/100, I6=89/20000, a strictly positive lower bound
243/156250000 on the flavon Hessian in units lambda MF², and phase curvature
40001/5000 in units rho. Both the real-Phi and stable complex-Phi physical
commutator determinants are nonzero. At the complex-Phi vacuum, detMu detMd has
nonzero imaginary part, exposing the matched strong-phase input rather than
assuming it vanishes. The two same-mass selectors have exact J²=1/108 and
49/67500. Floating-point orbit invariance checks supplement the exact group
permutation and positive-square proof only.

The joint quality/running example has an empty phase-independent quality window
for the supplied inputs at N=6,8,10,12, already using the optimistic one-loop
no-Landau upper bound. The separate gauge-EFT point has small multiplicity and
Abelian loop bounds, positive kinetic matrix and matched radial Hessian. It uses
c=10^-6 and intentionally fails the phase-independent quality test; specially
aligned breaking phases are additional input. No physical susceptibility is
inferred from the illustrative gauge coupling, and no observed axion benchmark
is claimed.

Root independently reviewed the anomaly/AHSS, polynomial dimension bound, gauge
mass and beta formulas, flavour orbit/Hessian and phase-source squares. Its two
scope corrections were incorporated: equation (6) is a Higgs-EFT anomalous
topological character, not the whole determinant on arbitrary chiral-X bundles;
the heavy threshold statement excludes the massless V and light axion.

Consumers should retain these distinctions:

- The old-content discrete obstruction is on all allowed closed spin faithful-SM
  quotient backgrounds. A standalone Z3 is already obstructed by the index-2
  bundle; ordinary instantons alone are insufficient.
- The enlarged X/V theory has an anomaly-free new gauge sector on that category.
  It adds N+1 packs, two charged scalars, one massive X gauge field and one
  massless V gauge field. It is a supplied finite-cutoff EFT, not a derived
  metric-bundle carrier or quantum-gravity completion.
- The anomaly proof uses the actual representation-factoring target BU3 x BU1².
  Higgs phases/defects and nonspin/Pin extensions require their own matching.
- V charges for the three D fields are (+1,+1,-1). Thus per-pack Dirac sum dYV
  is -2, B_YV=-8(N+1)/3, and the axion character remains pure colour. The rejected
  all-positive-V version would have different kinetic mixing and an extra PQ
  mixed bundle term.
- The first polynomial PQ-breaking operator has dimension N+1, but coefficients,
  thresholds, QCD susceptibility, weak-CP tadpole and running must fit jointly.
  Increasing N also increases coloured and Abelian running costs.
- A classical finite CP-symmetric selector and a stable degree-two CP phase source
  now exist explicitly. Inequivalent selectors with the same masses prove that
  no unique mixing prediction follows from the present premises. Deriving their
  coefficients and checking their radiative stability remain separate tasks.

Final SHA256 values:

| Artifact | SHA256 |
|---|---|
| proof .md | 806652E985566B6072B7C5E39737A76B3EB1488FE4D4C8740FFD0AFFB61D4328 |
| checker .py | CA1B3CFB9A3CB2BECD08A7A41C62DF058FA4D3789B30FD776B8C1FA1E97D7281 |
| result .json | 5931147C5DDEC347E4367B6A9D70D47905F8FDDD8D85B8F3E16EFAEE2180B245 |

The result additionally pins both prior source notes and the completed
registration. This validation note is descriptive and is not a new mathematical
certificate beyond the companion proof.
