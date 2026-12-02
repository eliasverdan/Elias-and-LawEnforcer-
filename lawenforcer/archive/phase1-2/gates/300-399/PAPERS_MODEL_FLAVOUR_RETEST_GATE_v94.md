# Flavour on the paper's model: the neutrino obstruction was a regularisation artefact (v94)

**Gate 367 - 2026-07-29**
**Certificate:** `scripts/367_papers_model_flavour_retest.py` (6/6)
**Follows:** `WELD_MAJORANA_AUDIT_GATE_v94.md` (Gate 366)
**Completed by:** Gate 368 (full fit, honest neutrino treatment)

---

## The model, declared before fitting

    Y_u  = H0 + F                     Y_d  = r_h H0 + r_f F
    Y_e  = r_h H0 - 3 r_f F           Y_nu = kappa (H0 - 3F)     <- brane-broken
    M_R  = 10^lM N,  ||N||_2 = 1,  N on the grading-0 2+1 support {(0,0), (1,2)}
    10^lM in [0.43, 3.95] x M_KK,  enforced on the PHYSICAL right-handed masses

14 raw real parameters, against 13 for the PS-unified model of Gates 353-365.
The extra one is `kappa`, which the paper itself records as data-anchored /
note-dependent. **This model is strictly more permissive, and every comparison
below is discounted accordingly.**

---

## The headline: the lightest neutrino mass was doing the damage

Gates 353-366 all used a neutrino target with `m_1 = 1e-3` eV. That value is a
**regularisation, not data** -- the lightest neutrino mass is unmeasured. Running
the mass sector both ways:

| target treatment | mass-sector chi^2 |
|---|---:|
| S1, regularised `m_1 = 1e-3` eV (as Gates 353-366) | 415.56 |
| **S2, honest: only `Delta m^2_21` and `Delta m^2_31`** | **8.6794** |

**8.6794 is exactly the charged-mass floor.** The neutrino residuals go to zero.

So Gate 362's "the neutrino spectrum is the obstruction, x111" was in large part
an artefact of pinning `m_1`. The 2+1 texture wants a strongly hierarchical
spectrum with a very light lightest state, which is entirely consistent with
observation (normal ordering, `m_1` unmeasured and possibly ~0). Nothing in the
data was ever violated; the fit was being held to a number the data does not
supply.

---

## The brane-breaking factor found

| fit | kappa | y_D | \|\|M_R\|\| / M_KK |
|---|---:|---:|---:|
| S1 mass sector | 4.65e-2 | 3.94e-2 | 0.835 |
| S2 mass sector | 2.29e-2 | 3.87e-2 | 0.462 |
| full 20 residuals | 2.16e-2 | 9.09e-3 | 0.770 |

Every fit sits **inside** thm:weld on the physical right-handed masses. The
full-fit `y_D = 9.1e-3` is about 3x the paper's structural `y_D^(3) ~ 3e-3`
(0.48 dex) -- the same order of concordance Gate 366 reached from the opposite
direction, and again concordance rather than confirmation.

---

## Full 20 residuals, and why that number is not the interesting one

C4 was made **byte-identical to Gate 360's residual** so the two would be
comparable. That choice means it still uses the regularised `m_1` target, and so
inherits precisely the artefact C3 exposed:

    chi^2 = 1672.49    RMS = 9.1446    max charged mass miss = 0.399 dex
    CKM  [0.19468 0.05199 0.00548 1.89023]
    PMNS [0.50243 0.42646 0.14809 5.60968]   target [0.55136 0.75697 0.14896 3.4383]

**Not a supersession of Gate 360's 14.4890**: different model, one extra declared
parameter, and a contaminated target. Gate 368 supplies the honest number.

**One finding does survive from C4 and deserves attention.** The residual misfit
has moved to **PMNS theta_23**: 0.4265 against a target of 0.757. The paper claims
*maximal* atmospheric mixing derived from this very texture
(`U_nu = R_23(pi/4)`, `sin^2 theta_23 = 0.475`, script 139). The fit is not
finding it. That may be the m_1 artefact distorting the neutrino sector -- Gate
368 removes it and will show -- but if it survives, it is a direct tension with a
claimed forward result, and a more consequential one than anything in the mass
sector.

---

## Status of the sequence

Gates 353-366 characterised the PS-unified model, which the paper disclaims. On
the paper's own model:

- the charged masses fit (8.68, unchanged -- `kappa` does not touch them);
- the neutrino **masses** fit exactly, once the lightest mass is not fabricated;
- thm:weld is respected on the physical right-handed masses throughout;
- the open question has moved to the **mixing sector**, specifically PMNS
  `theta_23`.

The flavour sector is therefore in a substantially better position than Gates
353-366 suggested -- but the improvement comes from correcting the *test*, not
from any new physics, and the model tested carries one more declared parameter
than the one it replaces.
