# Gate 761B neutral compact-complement Schur continuation audit

## Status

**Rigorous partial result.**  The continuation closes the complete finite UV
bridge `8 <= q <= 11` and raises the certified fraction of the compact band
`0.03 <= q <= 8` from `0.977959632873535` to
`0.9933422803878783`.  It does not close the remaining compact complement and
does not license Gate 761B re-entry.

No Card coefficient, physical threshold, Rump threshold, or canonical file
was changed.  No sampling result is used as proof.

## Executable certificate

- Certificate:
  `GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_CERTIFICATE.py`
- Result and exact residual ledger:
  `GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_RESULT.json`
- Rerun command:

```powershell
python audits/GATE761B_NEUTRAL_COMPACT_COMPLEMENT_SCHUR_CONTINUATION_CERTIFICATE.py `
  --max-depth 10 --max-boxes 150000 --progress-every 5000 `
  --workers 12 --batch-factor 4 --summary-only
```

The partial result exits with status 2 by design after writing the complete
residual ledger.

## Proof mechanism

Each input residual cell is rebuilt with the frozen exact neutral engines.
The certificate tries the established rescaled `D` and `N` response charts.
Their response solves are outward-certified, and the frozen determinant
identities link either nonsingular chart to the native `24 x 24` block.

Within each response chart the certificate tries, in order,

1. the physical-index `18+6` heavy/light Schur split;
2. a deterministic complete-pivot `18+6` split;
3. a deterministic complete-pivot `12+12` split; and
4. a deterministic complete-pivot `6+18` split.

Midpoint arithmetic chooses indices only.  A cell is accepted only when the
full outward interval response solve, block pivot, and residual Schur block
all pass the unchanged Rump ceilings on the whole cell.  Failed cells are
bisected by largest normalized coordinate width.  The budget rule permits a
split only if both children can still be evaluated, so every final residual
cell has its own measured limiting margin.

The independent coverage check reconstructed all `68,858` input roots.  With
`150,000` evaluated nodes, binary subdivision gives `40,571` internal nodes
and hence `109,429` final leaves.  This agrees exactly with `75,663` accepted
leaves plus `33,766` persisted residual leaves.  Direct geometric sweeps also
found no positive-area overlap and no residual cell outside its inherited
compact input cell.

## Certified gain

| Domain | Prior certified fraction | New certified fraction | Combined | Residual |
|---|---:|---:|---:|---:|
| `0.03 <= q <= 8` | `0.977959632873535` | `0.01538264751434326` | `0.9933422803878783` | `0.006657719612121505` |
| `8 <= q <= 11` | `0.8391441345214843` | `0.16085586547862446` | `1.0000000000001088` | `0` |

The bridge area-balance residual is `1.0880185641326534e-13`; the value just
above one is floating-point accumulation, not overlapping claimed area.
An independent sweep of the persisted rectangles found maximum positive-area
multiplicity one in both input complements and in the final residual union.
Together with the input theorems, the neutral magnitude is therefore
rigorously zero-free on the punctured low-q strip `0 < q <= 0.03`, on the
complete bridge `8 <= q <= 11`, and uniformly for `q >= 11`.

The continuation accepted `75,663` leaf cells:

- `37,874` bridge leaves, closing the bridge exactly;
- `37,789` compact leaves;
- `51,208` in the rescaled `D` enclosure and `24,455` in the rescaled `N`
  enclosure;
- `62,672` by the physical `18+6` split, `10,273` by complete-pivot `18+6`,
  and `2,718` by complete-pivot `12+12`.

No accepted leaf required the complete-pivot `6+18` fallback.

The largest accepted response-pivot rhos were `0.5892546543203935` in the
`D` chart and `0.4014887526575904` in the `N` chart, below the frozen `0.90`
solve ceiling.  The largest accepted block-pivot rho was
`0.8999569883766857`.  The largest accepted Schur rho was
`0.9799887270714915`, below the frozen `0.98` ceiling.

## Exact residual geometry

All `33,766` residual cells lie in the compact band.  All stopped because the
fixed evaluation budget no longer allowed a safe split; none reached the
depth ceiling.  Their continuation depths are:

- depth 1: `5,993` cells;
- depth 2: `27,773` cells.

Their total normalized compact area is exactly the persisted sum
`0.006657719612121505`.  The q-projection of their support has nine connected
components:

```text
[0.12339843750000001, 0.131181640625]
[0.15453125,          0.15842285156250002]
[0.1662060546875,     0.17398925781250002]
[4.598740234375001,   4.614306640625]
[4.8439111328125,     4.8594775390625]
[5.2486376953125005,  5.268095703125001]
[6.240996093750001,   6.2448876953125]
[6.902568359375,      6.9064599609375]
[7.0232080078125,     7.027099609375]
```

The theta-projection of the union reaches the full Wilson-angle interval
`0 <= theta <= pi`; this does not mean that every listed q interval contains
residual cells at every theta.

Comparing each stored pivot score with its stored Schur score gives the
following actual limiting stages:

| Limiting stage/chart | Cells |
|---|---:|
| complete-pivot `18+6` Schur test | `15,476` |
| `D` response pivot | `5,921` |
| `N` response pivot | `5,214` |
| complete-pivot `6+18` block pivot | `2,752` |
| complete-pivot `12+12` block pivot | `2,655` |
| complete-pivot `18+6` block pivot | `976` |
| complete-pivot `12+12` Schur test | `249` |
| physical-index `18+6` Schur test | `219` |
| complete-pivot `6+18` Schur test | `213` |
| physical-index `18+6` block pivot | `91` |

The best normalized failed score ranges from `1.0000779153647732` to
`316.6027101980091`; a value below one is required to pass both frozen
ceilings.  The exact
per-cell response-pivot, block-pivot, and Schur margins are in the JSON
ledger.  This is a stronger report than a percentage alone and identifies
which coordinate stage blocks each remaining cell.

## Interpretation and next target

This computation proves zero-exclusion on every accepted cell, but it does
not rule out a positive-q zero inside the nine residual components.  A failed
Rump enclosure is not evidence of a zero.  The narrow q-localization and the
large population of response-pivot failures show that blind global
subdivision is no longer the clean next move.

The exact native `chart_free_x_ball` is the natural genuinely pole-free third
coordinate: it is the primary polynomial matching block and uses neither a
`D` nor an `N` response inverse.  Its useful successor should combine an
analytic first-derivative mean-value enclosure with the same physical and
complete-pivot Schur tests.  Because the unscaled native block becomes badly
conditioned in part of these strips, the fallback target is a bounded,
determinant-equivalent rescaling of that polynomial block, or an analytic
factorization of the `D`/`N` response poles.  Either route would separate
genuine native small singular values from removable response-chart
conditioning.  Threshold relaxation or coefficient adjustment would not be
a legitimate substitute.

The independent review used Python `3.12.13`, NumPy `2.3.5`, and the vendored
mpmath `1.3.0`.  Every dependency hash embedded in the result matched the
current frozen input byte-for-byte.

This audit concerns Euclidean Pfaffian magnitude only.  It does not establish
Pfaffian orientation/eta data, Minkowski poles or residues, the Wilson
potential, electroweak breaking, the Higgs mass, the scale relation, or RG
evolution.

## SHA-256

- Certificate:
  `0E27CC031886190069C7B17E59827C81AFECCBCD8CC6885978787278F439280A`
- Result ledger:
  `2779B4455DC6FE491BB7913855FE5D11A32646D702215443FA588B5803B011D9`
