# Does thm:weld constrain the Majorana scale? Yes -- and the fitted model was never the paper's (v94)

**Gate 366 - 2026-07-29**
**Certificate:** `scripts/366_weld_majorana_audit.py` (6/6)
**Follows:** `SEESAW_INVERSION_GATE_v94.md` (Gate 365)
**Status: SCOPING CORRECTION for Gates 353-365.**

---

## The question, answered

**Both, by the same relation.** Eq. `eq:MR-orb` gives

    M_R = y_M <nu_R^(0)> ~ 1/R ~ M_KK,     M_KK = sqrt(135) e^(-57/4) Lambda

(the Yukawa `y_M` cancels; script 124). The Majorana scale is slaved to `M_KK`,
which is slaved to `Lambda`. So `thm:weld` binds `M_R` and not merely the
compactification scale, and Gate 365's 5.601 dex excess is a real conflict rather
than a misapplied bound.

---

## But the conflict is with a model the paper does not claim

The paper **already documents this gap, by name**, and attributes it to exactly
the cause Gate 365 rediscovered:

> Type-I seesaw with Dirac Yukawa `y_D ~ 0.45` requires `M_R ~ 1e14` GeV for
> `m_nu ~ 0.05` eV --- four orders of magnitude above the orbifold prediction.
> This is the seesaw-scale gap.

and it **adopts Resolution 2**: the orbifold parities place `nu_R` and `u_R` on
opposite branes, structurally allowing the Pati-Salam relation `y_D = y_t` to
break at the brane Yukawa level, giving `y_D^(3) ~ 3e-3` --- described in the text
as explicitly *"not the PS-unified `y_D ~ 0.45`"*.

**Every flavour script from Gate 353 onward sets `Y_nu = H0 - 3.0*F` with no
suppression (10 files).** That is the PS-unified relation: precisely the thing
Resolution 2 says must break. Gates 353-365 therefore characterise a model the
paper explicitly disclaims.

---

## The numbers

| quantity | value |
|---|---:|
| `y_D` in the fitted model | 1.6916 |
| `y_D^(3)` in the paper | 3.0e-3 |
| ratio | 564 |
| forced `||M_R||` at `kappa = 1` | 8.83e15 GeV = 1.574e6 x M_KK |
| **`kappa` required to land inside thm:weld** | **[5.23e-4, 1.58e-3]** |
| **implied `y_D` window** | **[8.84e-4, 2.68e-3]** |
| the paper's `y_D^(3)` | 3.0e-3 |

The paper's value sits **just outside** that window -- a factor 1.12 above the top
edge, 0.29 dex from its centre.

**How much weight this concordance carries.** Not full independence: both sides
use the seesaw relation and the observed light spectrum. What differs is the
route. The paper's `y_D^(3)` is a *structural input* justified by one-loop
naturalness of the brane breaking, from which it then predicts `m_nu3 ~ 0.054` eV
at the 8% level. The window here is computed from the exact 3x3 inversion with the
actual charged-sector-fitted `Y_nu`, the weld band, and the observed masses. A
naturalness-motivated input landing 0.29 dex from an exactly-computed requirement
is a real check, but it is one number against a soft criterion, and the window's
edges depend on the charged fit and on the regularisation of the lightest
neutrino mass. Concordance, not confirmation.

**With `kappa` restored the sector simply works:**

    kappa = 9.098e-4  =>  ||M_R|| = 7.31e9 GeV = 1.303 x M_KK    (band: [0.43, 3.95])
    neutrino masses reproduced to 1.4e-14 relative
    charged-sector chi^2 unchanged at 8.6794   (kappa touches only Y_nu)

---

## Consequence for the record

**The flavour negatives of Gates 353-365 do not bear on the paper's committed
model.** They are valid statements about a PS-unified seesaw --- and that model is
comprehensively excluded, which is worth keeping --- but the paper does not claim
it. In particular:

- Gate 360's standing bound RMS 14.4890 is a bound on the PS-unified model;
- Gate 362's "the neutrino spectrum is the obstruction (x111)" is a property of
  the PS-unified model;
- Gate 365's 5.601 dex scale excess is the quantitative form of the paper's own
  seesaw-scale gap, computed exactly rather than by scalar estimate --- a
  sharpening of a known result, not a new obstruction.

**What is actually open** is unchanged by this gate and is stated in the paper
itself: `y_D^(3)` and the absolute light-neutrino scale "remain data-anchored /
note-dependent", and Resolution 2 is developed in the companion note
`seesaw_low_scale.tex`. So the neutrino sector is **not derived** --- but neither
is it obstructed. The honest status is "mechanism identified, magnitude imported".

**Named, not run:** a flavour re-test on the paper's actual model, i.e. with the
brane-breaking factor as a declared parameter and `Y_nu` decoupled in normalisation
from the charged pencil. Everything from Gate 353 on should be re-derived against
that model before any of it is quoted as a statement about the framework.

---

## Method notes

Two harness faults, both caught, both worth recording:

1. **Line-wrapped LaTeX defeats substring probes.** The clause "structurally
   allowing the / Pati--Salam relation ..." spans a wrap, so B3 was a false
   negative on the first run. All probes now run against a whitespace-normalised
   copy of the source.
2. **Heredoc backslash mangling struck again.** A diagnostic written as a shell
   heredoc had `\times` collapsed to `	` (a tab), producing a spurious "string
   not found". The gate script itself, written to disk directly, was unaffected.
   Diagnostics that contain LaTeX must be written to a file, not piped through a
   heredoc.
