# Gate 761B neutral projective BFV/Forman pilot audit

Status: **exact bounded determinant construction passed; bounded pilot only;
the compact neutral complement remains open.**  This is noncanonical and
no-fit.  It changes no Card entry, physical coefficient, threshold, or
canonical claim.

## Target

The native 24 by 24 neutral block is pole-free, but its local cap is
quadratic in exponentially graded boundary transfers.  The previous native
third chart therefore became poorly conditioned in the last residual
momentum bands even after a valid post-assembly scaling.

The target here was stricter: remove the common positive transfer grading
**before** the cap is assembled, give an exact determinant multiplier, and
test the resulting bounded object without any `D^{-1}N` or `N^{-1}D`
response denominator.

## Exact 48 by 48 characteristic

Write the bounded junction block in the raw polarization basis as

`Jraw = S1 J S2 = [[J11,J12],[J21,J22]]`,

and retain the native 12 by 12 endpoint matrices `N,D`.  The homogeneous
characteristic is

```text
K = [[ J11,  J12,  N^T,  0 ],
     [ J21,  J22,   0,    I ],
     [  0,   -I,   D^T,   0 ],
     [  N,    0,    0,    D ]].
```

This formula contains no inverse.  To check its determinant, one may use the
inverse only in the proof: Schur reduction on `diag(D^T,D)` gives

`det K = det(D)^2 det Y`,

where

`Y = Jraw + [[0,-W^T],[W,0]]` and `W=-D^{-1}N`.

The native cleared-denominator identity is

`det X_native = det(D)^2 det Y`.

Therefore `det K = det X_native`.  Schur reduction proves this first when
`D` is invertible.  Both sides are polynomial determinants in the entries of
`N`, `D`, and `J`, so the identity extends through `det(D)=0`; a response pole
is not excluded from the new chart.  The certified matrix itself never forms
the response.

For every edge mode let

`a_i = L_i sqrt(q^2+m_i^2)`, `E=diag(exp(a_i))`.

The exact hatted transfer gives `N=Nhat E` and `D=Dhat E`.  With

```text
A = diag(E^-1, I, E^-1, I),
C = diag(E^-1, I, I, E^-1),
```

the primary proof object is `Khat=A K C`, explicitly

```text
Khat = [[ E^-1 J11 E^-1, E^-1 J12, Nhat^T, 0     ],
        [ J21 E^-1,       J22,        0,      E^-1 ],
        [ 0,             -E^-1,      Dhat^T, 0     ],
        [ Nhat,           0,          0,      Dhat  ]].
```

Since every entry of `E` is strictly positive,

`det Khat = det(E)^(-4) det X_native`.

Thus `Khat` and the native block have exactly the same zero set.  The
multiplier is fixed by geometry and positive; it is not a fitted coefficient
or a physical normalization.

## Why the factors are bounded

For one diagonal real bulk-mass mode, the rescaled transfer
`That=exp(-a)T` has eigenvalues `1` and `exp(-2a)`.  Hence its operator norm
is at most one.  On the frozen compact domain `0.03 <= q <= 8`:

- `||Nhat||` and `||Dhat||` are bounded by `2.7312249939`;
- `||E^-1|| <= 1`;
- the junction block is bounded by `2.2336656315`; and
- all displayed analytic derivatives are finite because `q` stays strictly
  positive.

Across all point probes used in this pilot, the largest absolute entry of
`Khat` was only `1.2464007422`.  The former exponential entry growth has
therefore genuinely been removed before assembly.

## Certification method

The script consumes the exact 30,246-cell residual atlas from the native
third-chart result.  It does not run the atlas.  In each of its nine connected
momentum strips it deterministically selects:

1. the cell closest to the prior proof ceiling; and
2. the cell with the smallest native midpoint singular margin.

This gives 18 distinct whole-cell tests.  Each `Khat` enclosure uses the
midpoint plus analytic interval derivatives in `q` and `theta`.  In addition
to the established Rump norm, the pilot uses a positive diagonal weighted
Rump test.  The numerical Perron vector merely chooses a proof coordinate;
acceptance uses an outward Collatz row bound on the full nonnegative residual
majorant and the unchanged `0.98` ceiling.

As a bounded continuation diagnostic, the closest-to-ceiling cell in each
strip is then bisected only in `q`, to maximum depth four.  Children cover the
parent exactly; a parent is called certified only when every leaf passes.

## Results

The algebraic diagnostics pass:

- maximum `N=Nhat E` reconstruction relative error: `5.94e-16`;
- maximum `D=Dhat E` reconstruction relative error: `5.89e-16`;
- maximum direct-versus-scaled 48 by 48 matrix relative error: `4.34e-16`;
- maximum log-absolute-determinant identity error: `3.40e-10`;
- maximum determinant-phase diagnostic error: below `2e-10`.

One of the 18 unsplit whole cells is newly certified by the weighted Rump
route.  The bounded depth-four `q` pilot on one closest cell per strip gives:

| strip | parent certified | accepted leaves | unresolved leaves | depth reached |
|---:|:---:|---:|---:|---:|
| 1 | yes | 1 | 0 | 0 |
| 2 | yes | 2 | 0 | 1 |
| 3 | yes | 3 | 0 | 2 |
| 4 | yes | 5 | 0 | 3 |
| 5 | yes | 2 | 0 | 1 |
| 6 | no | 4 | 4 | 4 |
| 7 | no | 3 | 13 | 4 |
| 8 | no | 6 | 10 | 4 |
| 9 | no | 6 | 10 | 4 |

This is useful but deliberately modest.  It shows that the new coordinate is
a practical proof chart in the first five residual bands.  It does not show
that every cell in those bands will close at the same depth.

At the selected closest-to-ceiling probes in the last three strips, the
projective matrix has a numerically paired near-kernel.  The singular-value
gap above the smallest pair in strips 7, 8 and 9 is respectively about
`53.2`, `36.9` and `19.5`; the two smallest values in each case agree to
numerical precision.  This pointwise diagnostic neither proves exact
degeneracy across a strip nor supplies evidence for a physical zero.

## Decision and smallest next computation

The 48 by 48 characteristic is worth keeping as an additional exact chart.
It solves the exponential-grading problem cleanly, and limited `q`
subdivision succeeded on the one selected closest-to-ceiling cell in each of
strips 1--5.  This does not yet justify the same claim for every cell in those
strips, and a broad full-atlas run is not justified because the selected
cells in strips 6--9 do not respond uniformly.

The smallest decisive successor is to construct a deterministic certified
`46+2` (and, if required, `44+4`) Schur reduction of `Khat` on one probe from
each of strips 6--9.  The large block and the constant left/right coordinate
changes must themselves be interval-certified.  Before replacing theta by
`u=sin^2(theta/2)`, one must also prove that the selected residual block is
covariant under the registered reflection/large-gauge symmetry and is
regular in `u`; the raw matrix contains both `sin(theta/2)` and
`cos(theta/2)`, so this is not automatic.  If that check passes, the residual
two-mode block can be studied in `u` and a centered momentum variable while
leaving `Nhat`, `Dhat`, and `E^-1` as bounded primary objects.  Only then
should the pilot be extended to the exact residual cells.

Until then, the compact magnitude theorem, Minkowski residues and
normalizability, the eta/Pfaffian phase, and Gate 761B re-entry remain open.
Failure of any interval cell remains an unknown, never a zero claim.

## Reproduction and hashes

Run:

```powershell
$py = '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
& $py 'audits\GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_CERTIFICATE.py'
```

- `GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_CERTIFICATE.py`:
  `D6ABBC8E93935502C299A7CB06CB74E5E8D4DF5A7098E6A6E2CA9168B7F0AF38`
- `GATE761B_NEUTRAL_PROJECTIVE_BFV_FORMAN_PILOT_RESULT.json`:
  `BC84192576AB8DA4341C24766424884F6F4A2BE2CF417B9B79F8512C09E28DDF`
- residual input:
  `26AFB708AD67E9C5B7FDBD735ADDEF59547CC83F69141487BECE098C8722D30E`

The result also embeds the hashes of the certificate, interval core,
rescaled-transfer source, neutral engine, parent engine, Card, and residual
input, plus the Python/NumPy/mpmath runtime versions used for this rerun.
