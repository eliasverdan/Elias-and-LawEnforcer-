> # RETRACTED — the conclusion is OVERTURNED by gate 365
> **Withdrawn:** this gate's conclusion, that the two-dimensional span
> `{H0, F}` is the obstruction. Gate 365 proves the seesaw inverts and the
> span is **not** the obstruction — the real violation is a scale. The
> conclusion rested on three consistent nulls and a convergence pattern, and
> was flagged here as "not a proof"; the proof went the other way.
> **Stands:** the relaxation analysis and its 8/8 certificate as a record.
> **Successor:** `SEESAW_INVERSION_GATE_v94.md`.

# Relaxing the T15 Clebsch: the two-spurion span is the last suspect standing (v94)

**Gate 364 - 2026-07-29**
**Certificate:** `scripts/364_clebsch_relaxation.py` (8/8)
**Follows:** `MAJORANA_TEXTURE_RELAXATION_GATE_v94.md` (Gate 363)

---

## What was relaxed

The `-3` in `Y_nu = H0 - 3F`, `Y_e = r_h H0 - 3 r_f F` is the SU(4)_C Clebsch:
`T15 ~ diag(1,1,1,-3)`, lepton number as the fourth colour. Replacing it by a free
`c` breaks SU(4)_C -- quark and lepton Yukawas no longer descend from one
Pati-Salam multiplet -- so every variant here is **counterfactual**.

The constraint is two-sided: the same `c` multiplies the F-part of `Y_nu` **and**
`Y_e`, so the charged-lepton masses constrain it independently of the neutrinos.
`c` is not a free knob for the neutrino sector alone.

Pencil positions become `t_u = 1`, `t_d = rho`, `t_nu = c`, `t_e = c*rho`.

---

## The chi^2(c) profile (12 mass residuals, weld enforced, 70 starts/point)

| c | chi^2 | | c | chi^2 |
|---:|---:|---|---:|---:|
| -10 | 5905.8 | | 0.5 | 1102.4 |
| -8 | 6139.5 | | 1 | 2344.8 |
| -6 | 4205.6 | | 1.5 | 1947.6 |
| -5 | 4802.3 | | 2 | 1940.6 |
| -4 | 4606.3 | | 3 | 3163.6 |
| -3.5 | 3374.1 | | 4 | 3330.0 |
| **-3 (committed)** | **2617.7** | | 6 | 4205.4 |
| -2.5 | 2273.7 | | 8 | 4854.2 |
| -2 | 1918.0 | | 10 | 6529.8 |
| -1.5 | 1528.6 | | | |
| **-0.5 (best)** | **1066.3** | | | |

**Harness cross-check.** The `c = -3` point returns 2617.72 against Gate 363's V0
at 2607.68 -- two independent implementations of the committed model agreeing to
0.4%.

**Under-convergence.** At 70 starts the profile is visibly noisy (`c = -1` at 1989
sits above both neighbours). Individual points are upper bounds; no local
structure should be read into it.

---

## The variants

| variant | chi^2 | note |
|---|---:|---|
| committed `c = -3`, weld on (Gate 363 V0) | 2607.68 | |
| best grid point `c = -0.5`, weld on | **1066.31** | |
| W1 `c` free real, weld on | <= 1066.31 | measured 1334.83, under-converged |
| W2 `c` free complex, weld on | <= 1066.31 | measured 1333.76 |
| W3 `c` free complex, weld FREE | **271.53** | |
| W4 `c_nu != c_e` complex, weld FREE | **231.28** | also breaks SU(2)_R |
| *charged-mass floor* | *8.80* | |

Full 20 residuals on W4 (RGE-free at M3): chi^2 = 971.30, RMS-equivalent 6.9688,
against Gate 363 V1's 1702.55 / 9.2264 and Gate 362's committed 5371.78 / 16.39.
All counterfactual; **Gate 360's full-RGE 14.4890 remains the standing bound for
the committed model.**

---

## Findings

**1. The Clebsch is not the binding constraint.** The profile spans only 6.12x
across twenty units of `c`, and its minimum still sits **121x** above the
charged-mass floor. Relaxing it buys 2.45x over the committed value.

**2. A complex Clebsch buys nothing.** W1 1334.83 vs W2 1333.76 -- 0.08% apart.
The phase is inert; `c` is effectively real, and even as a real parameter it is
nearly flat.

**3. Combined with the weld release, still 26x short.** W3 271.53, W4 231.28.
Breaking SU(4)_C, SU(2)_R and thm:weld simultaneously leaves the mass sector an
order of magnitude and a half from the charged floor.

**4. Diminishing returns point at a structural floor.** With the weld released:
343.21 (committed Clebsch) -> 271.53 (`c` complex) -> 231.28 (`c_nu != c_e`).
Each further symmetry broken buys 1.26x, then 1.17x, while the floor stays pinned
near 230. That is the signature of a limit being approached, not of a parameter
left untuned.

**5. Where the fit wants to go.** The mass-sector optimum sits near `c ~ 0`, i.e.
`Y_nu ~ H0` with the neutrinos decoupled from F entirely. The fit is trying to
remove the second spurion from the neutrino sector rather than reposition it.

---

## Three strikes, and what is left

| structure relaxed | derived? | buys | still above charged floor |
|---|---|---:|---:|
| Majorana texture (general symmetric M_R) | yes, SC336 F3 | 1.85x | 160x |
| weld bound on the RH scale | yes, thm:weld | 7.6x | 39x |
| T15 Clebsch (best `c`) | yes, SU(4)_C | 2.45x | 121x |
| **all three together** | | **11.3x** | **26x** |

Three separate structures, two of them derived results, relaxed individually and
jointly. None rescues the neutrino sector.

What none of them touched is the thing they all share: **all four Yukawas are
drawn from a single real two-dimensional span {H0, F}.** Relaxing where the
species sit on that span (the Clebsch), or what the seesaw does with the result
(the Majorana texture), or how heavy the right-handed states are (the weld bound)
leaves the span itself untouched -- and the floor near 230 is what the span
imposes.

That is the two-spurion structure Gate 353 first suspected. It is now the only
candidate left standing, and it is the one thing that cannot be relaxed without
abandoning the metric-bundle derivation of the Yukawa sector: `H0` and `F` are
the two graded Hermitian blocks the construction supplies, not a modelling ansatz.

**Named, not run:** the decisive test is a third spurion -- a matrix outside
span{H0, F} -- and whether anything in the construction could supply one.
