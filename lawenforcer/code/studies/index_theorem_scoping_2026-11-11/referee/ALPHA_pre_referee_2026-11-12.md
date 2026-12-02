# Why the comparison fails below α = −1

*12 November 2026, after `CONE.md`. Written by the main session; **not refereed**. Four dimensions, static
spherical sector, Λ ≤ 0. Nothing outside this folder was changed.*

## Result

`CONE.md` left one thing unexplained. With the cone angle free, the LMS count was off by one for α below a value
that crept toward −1 as the gauge directions were resolved more finely.

**It is not an artefact. The threshold is α = −1, and the cause is one direction: the cone angle.**

A lapse perturbation that does not match g_rr at the bolt opens the cone angle θ. Its DeWitt norm, minimised over
coordinate changes, is positive for α > −1 and negative for α < −1. The minimising coordinate change is
logarithmic at the bolt, which is why polynomial gauge sets find it slowly. The action is unchanged by all this,
so for α < −1 the DeWitt metric has one more negative direction than the action, and the LMS rule must produce an
eigenvalue with Re μ ≤ 0 on every saddle, stable or not.

So:

- **For α in (−1, −1/2)** the LMS contour and the canonical contour can both be set up with the cone angle free,
  and agree (`CONE.md` §3).
- **For α in (−2, −1)** the LMS rule fails on the cone-inclusive space. It still works on smooth fields, where the
  theorems of `PROOF.md`, `ADS2.md` and `UNSTABLE.md` hold for the whole window. But on smooth fields the canonical
  contour cannot be set up in a truncation (the earlier referee's finding). So below −1 the two contours cannot
  be compared this way.

The local argument is a short calculation and is confirmed to a part in a thousand. That the threshold of the
*index* is exactly −1 is numerical: it tends to −1 in every geometry as the resolution grows.

| step | status |
|---|---|
| Local form of G on gauge directions at the bolt, and the minimiser | derived (§1) |
| Logarithmic slope of the dressed lapse, θ/(4(1 + λ)) | confirmed: ratio 1.000 ± 0.002, six geometries, seven α (one case 0.986) |
| G positive on all gauge directions, logarithmic ones included | checked across the window |
| Extra G-negative direction appears at α → −1 | numerical: −1.005 at n = 20 in four geometries; single modes → −1.0025 |
| Absent when the lapse is tied | checked: 0 exceptions in 450 cases |
| Exactly one such direction | seen in every run; argued, not proved |

`cone_alpha.py`: 4 of 4 checks pass. `cone_alpha2.py`: the limits.

## 1. The local calculation

Near the bolt write x = r − r_h, so f′/f ≈ 1/x, and a gauge parameter as ξ = x g(x). The gauge direction is

> (a, b, c) = (g, g + u, O(x)),  u = 2x g′.

With λ = α/2, the DeWitt density on it is 2(1 + 2λ)g² + (2 + 4λ)g u + (1 + λ)u². The middle term integrates by
parts against the first, and

> G(gauge) = (1 + λ) ∫ (2x g′)² dx  ≥ 0.

This form is degenerate at the bolt: g may grow like a logarithm at no great cost.

Now pair a gauge direction with smooth data (a₀, φ₀, φ₀) at the bolt (lapse a₀, and b = c = φ₀). The same
integration by parts gives

> G(data, gauge) = (a₀ − φ₀) ∫ g dx = θ ∫ g dx.

Only the cone angle θ = a − b at the bolt sources the gauge direction there. Minimising over g,

> g = −θ ln x / (4(1 + λ)),

and the lapse of the dressed perturbation diverges like θ ln x/(4(1 + λ)). For a pure lapse a₀ supported within
ℓ of the bolt the minimised norm is

> a₀² ℓ [ (1 + λ) − 1/(4(1 + λ)) ],

which is negative exactly when 1 + λ < 1/2, that is **α < −1**.

Two remarks.

- At the minimiser, a − b at the bolt is θ(1 − 1/(2(1 + λ))). It vanishes only at α = −1. For every other α the
  dressed direction has a genuine cone angle, so it is not in the smooth space. That is why the tied truncations
  never see it.
- The logarithmic gauge direction is not a smooth vector field, but it has finite DeWitt norm. The index is
  decided in the closure, which is why finer and finer polynomial gauge sets approach it.

The "per unit length" form is only a local statement. Lapse profiles with the same θ differ by one that vanishes
at the bolt and has no logarithmic dressing, so I expect one extra direction in all, which is what every run
shows. I have not proved that.

## 2. Checks

`cone_alpha.py` computes only the DeWitt metric, on the low-resolution fields of `CONE.md` §3 (n = 6), reduced
over gauge sets of two kinds: polynomial, and polynomial plus directions with ln x and ln² x.

- **A1** G is positive on every gauge set used, for α from −0.52 to −1.98.
- **A2** The α below which the negative index exceeds n + 1:

  | gauge set | flat R = 1.2 | flat R = 2 | AdS (1, 4) | AdS (0.3, 1) |
  |---|---|---|---|---|
  | polynomial, M = 6 | none | none | none | none |
  | polynomial, M = 12 | −1.38 | −1.41 | −1.51 | −1.47 |
  | polynomial, M = 24 | −1.11 | −1.12 | −1.16 | −1.14 |
  | polynomial, M = 48 | −1.03 | −1.05 | −1.08 | −1.07 |
  | M = 6 with 4 logarithmic | −1.01 | −1.02 | −1.06 | −1.05 |

  Four logarithmic directions do what forty polynomial ones cannot.
- **A3** Tied, smooth gauge only: the index is n + 1 at every α, 0 exceptions in 450 cases.
- **A4** The lapse (R − r)/L dressed by a well-resolved gauge set: its lapse has logarithmic slope
  θ/(4(1 + λ)) times 1.000 (range 0.996 to 1.001, one case 0.986 at α = −1.9).

`cone_alpha2.py`, with a larger gauge set (40 polynomial, 30 logarithmic):

- **B1** The index threshold as the fields are refined, n = 3, 6, 12, 20: flat R = 1.2: −1.010, −1.005, −1.005,
  −1.005; flat R = 2: −1.050, −1.020, −1.010, −1.005; AdS (1, 4): −1.165, −1.060, −1.020, −1.010; AdS (0.3, 1):
  −1.125, −1.045, −1.015, −1.005. The grid step is 0.005.
- **B2** The α at which one lapse a = (R − r)/L · exp(−x/εL) changes sign of its reduced norm, for ε = ∞, 1/3,
  1/10, 1/30, 1/100: flat R = 1.2: −1.082, −1.049, −1.021, −1.008, −1.0025; AdS (1, 4): −1.493, −1.357, −1.198,
  −1.092, −1.033. It tends to −1 as the lapse concentrates at the bolt, as §1 says.

## 3. What it means

- The agreement of LMS with the canonical cycle, at the level reached in `CONE.md`, covers α in (−1, −1/2) and not
  the rest of the window. This is a property of the DeWitt metric on fields with a cone angle, not of the
  approximation.
- α = −1 is λ = −1/2, the value at which G(h, h) pairs h with its trace reverse, h·h − ½(tr h)². I note the
  coincidence and have not looked into whether it is more than that.
- It suggests the cone angle should not be treated as an ordinary field direction under the DeWitt metric for
  α < −1. Whether a different treatment of that one direction (for instance integrating it separately, as the
  Lorentzian derivations do) restores the comparison below −1 is open.

## 4. Not done

1. Not refereed. §1 is short but should be re-derived, in particular the two integrations by parts and their
   boundary terms.
2. No proof that the index threshold is exactly −1, or that the extra direction is unique.
3. The action was not recomputed here; that neg(Q) is unchanged below −1 is taken from `cone_iso.py` and the
   referee's runs.
4. Other dimensions: the threshold should be recomputed with the D-dimensional form of §1 before anything is said.
