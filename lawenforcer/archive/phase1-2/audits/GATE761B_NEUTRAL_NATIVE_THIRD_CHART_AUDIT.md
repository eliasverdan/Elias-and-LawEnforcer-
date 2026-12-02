# Gate 761B neutral native third-chart audit

Status: **rigorous partial certificate; the compact neutral complement is not
closed.**  This is a noncanonical no-fit audit.  It changes no Card entry,
coefficient, physical threshold, proof threshold, or canonical file.

## Question tested

Can the exact residual atlas left by the two response-chart continuation be
closed by a genuinely pole-free third chart built from the native
`core.chart_free_x_ball` 24 by 24 block?

The input atlas has 33,766 cells, compact-domain area fraction
`0.006657719612121505`, and exactly nine connected momentum strips.  The
already closed bridge and the low- and high-momentum theorems were not
recomputed.

## Construction

The certificate uses the native homogeneous block itself, not either of the
`D^{-1}N` or `N^{-1}D` response charts.  It therefore has no response-chart
denominator.

For each exact input cell it:

1. constructs analytic outward interval derivatives of the unrescaled native
   transfers in both `q` and `theta`;
2. mean-value tightens the native `N,D` blocks about the cell midpoint before
   their quadratic use in the local cap;
3. forms a second midpoint/first-derivative mean-value enclosure of the final
   native 24 by 24 block;
4. tests the full block with the frozen Rump ceiling `0.98`; and
5. if needed, tests deterministic complete-pivot `18+6`, `12+12`, and `6+18`
   Schur splits, with the frozen pivot ceiling `0.90` and the same Rump ceiling
   on the residual block.

Two pole-free versions of the same determinant class are tried.  The first is
the unscaled native block.  The second uses the positive analytic transfer
grading exposed by

`N = N_hat E`, `D = D_hat E`,

and by the exact real-map factorization

`R = diag(Q + P E, P + Q E) R_hat`.

Congruence by the inverse exposed grading cannot create or remove a zero.
Writing the positive diagonal congruence as `S`, the exact identity is
`det(S X S) = det(S)^2 det(X)`, and every diagonal entry of `S` is a
strictly positive exponential.  It is a conditioning transformation, not a
fitted physical coefficient.

Midpoint inverses and complete pivots select preconditioners/charts only.
They do not prove a cell.  Every accepted cell passes an outward interval
test on the whole cell.  Point probes validate the formula but are not used
as proof.

## Exhaustive bounded result

The final run used `--max-depth 0 --max-boxes 33766`: every original residual
cell was tested exactly once and no cell was silently dropped or replaced by
a sample.

- Accepted cells: **3,520**.
- Newly certified compact-domain area fraction:
  **0.0006676912307739013**.
- Remaining exact residual cells: **30,246**.
- Remaining compact-domain area fraction:
  **0.005990028381347573**.
- Combined compact coverage: **0.9940099716186522**.
- Full compact and input-atlas balance residuals are respectively
  `2.22e-16` and `3.04e-17`.

Accepted cells by rigorous route:

| Route | Cells | Largest accepted pivot rho | Largest accepted Schur/full rho |
|---|---:|---:|---:|
| native full 24 by 24 | 5 | n/a | 0.9361858296 |
| native complete-pivot 18+6 | 1,987 | 0.8997865431 | 0.9732993625 |
| native complete-pivot 12+12 | 1,163 | 0.5151338359 | 0.9786308054 |
| transfer-graded complete-pivot 18+6 | 365 | 0.0130226790 | 0.9781979999 |

All accepted values remain strictly below the unchanged ceilings.

## Exact residual diagnosis by momentum strip

The table separates a representation/dependency obstruction from a native
small-singular-value obstruction.  `sigma_min/sigma_max` is a midpoint
diagnostic only; the Rump score is the best rigorous normalized obstruction,
where a value below one would have certified the cell.

| strip | residual q envelope | input | accepted | residual | median native `sigma_min/sigma_max` | median Rump score |
|---:|---|---:|---:|---:|---:|---:|
| 1 | 0.1233984375--0.1311816406 | 147 | 18 | 129 | 5.83e-4 | 2.63 |
| 2 | 0.1545312500--0.1584228516 | 99 | 0 | 99 | 4.36e-4 | 3.11 |
| 3 | 0.1662060547--0.1739892578 | 161 | 0 | 161 | 9.22e-4 | 1.49 |
| 4 | 4.6026318359--4.6143066406 | 8,286 | 2,388 | 5,898 | 1.32e-6 | 2.69 |
| 5 | 4.8439111328--4.8594775391 | 8,612 | 558 | 8,054 | 1.64e-6 | 2.07 |
| 6 | 5.2486376953--5.2680957031 | 9,282 | 556 | 8,726 | 7.34e-7 | 3.42 |
| 7 | 6.2409960938--6.2448876953 | 2,048 | 0 | 2,048 | 4.26e-8 | 10.55 |
| 8 | 6.9025683594--6.9064599609 | 3,083 | 0 | 3,083 | 1.88e-8 | 6.98 |
| 9 | 7.0232080078--7.0270996094 | 2,048 | 0 | 2,048 | 3.03e-8 | 5.10 |

The first six bands contain many cells whose best score is only just above
one (the global minimum is `1.0000687753`).  Their median midpoint singular
margins run from `10^-3` through `10^-6`; this is consistent with remaining
interval dependency, so further local refinement is a plausible way to
certify additional pieces.  This bounded run does not prove how many such
pieces refinement would close.

The last three bands are diagnostically different in their medians: their
native relative singular margins are `10^-8`, and the eighth band contains a
cell at `8.98e-10`.  There is also an isolated still smaller value,
`5.89e-10`, in the fifth band, so this is not a rigorous partition of the
residual set.  The transfer grading substantially improves point
conditioning but does not make the full-cell derivative enclosure small
enough.  The aggregate evidence says that the native homogeneous block is a
poor global proof coordinate in the last three bands; it is **not evidence
of a physical zero**.

The remaining residual set still has nine connected q components.  The new
chart completely removed the former lower part of the fourth component,
moving its lower endpoint from `4.598740234375001` to
`4.6026318359375`; it did not eliminate any entire component.

## Decision

**Do not use brute-force native-chart subdivision as the next global closure
route.**  The third chart is mathematically valid and independently certifies
3,520 cells, but the high-q native condition numbers make full closure by
more of the same refinement disproportionately expensive.

A worthwhile successor must keep the pole-free homogeneous character while
also removing the exposed transfer grading *before* the ill-conditioned
native quadratic cap is assembled.  Concretely, the next candidate should be
an analytically factorized/projective boundary block or a homogeneous
Forman/BFV determinant whose bounded factors are primary objects.  It must
come with an exact determinant identity and retain the same outward ceilings.

Until such a chart is constructed, the neutral Euclidean magnitude theorem
remains partial, Minkowski residues/normalizability and the eta/Pfaffian phase
remain open, and Gate 761B re-entry is not licensed.

## Reproduction and hashes

Run:

```powershell
$py = '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
& $py 'audits\GATE761B_NEUTRAL_NATIVE_THIRD_CHART_CERTIFICATE.py' --summary-only --workers 8 --batch-factor 4 --max-boxes 33766 --max-depth 0 --progress-every 5000
```

Because the result is deliberately partial, the certificate writes the
complete residual artifact and then exits with status `2`; that exit status
does not denote a failed integrity check.

- `GATE761B_NEUTRAL_NATIVE_THIRD_CHART_CERTIFICATE.py`:
  `919F147D7FF1CD9E5EE066E4A80F88CD03F10E0C1B3D272700E465E0ABFB935A`
- `GATE761B_NEUTRAL_NATIVE_THIRD_CHART_RESULT.json`:
  `26AFB708AD67E9C5B7FDBD735ADDEF59547CC83F69141487BECE098C8722D30E`
