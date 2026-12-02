# The paper's model, honestly tested: the obstruction is now lepton mixing (v94)

**Gate 368 - 2026-07-29**
**Certificate:** `scripts/368_papers_model_honest_full.py` (3/3)
**Completes:** Gate 367

---

## Result

Full fit, 19 residuals (9 charged masses + 2 mass-squared splittings + 8 mixing),
full RGE, 353 seeds including Gate 367's solutions:

    chi^2 = 1627.62     RMS(19) = 9.2555     RMS(20-equivalent) = 9.0211

Stable: the 6-step and 16-step stages agree to 0.0025, which is RGE step-count
sensitivity, not movement.

| quantity | fitted | target |
|---|---|---|
| charged masses, worst | 0.358 dex | -- |
| `Delta m^2_21` | 5.693e-5 eV^2 | 7.420e-5 |
| `Delta m^2_31` | 3.256e-3 eV^2 | 2.517e-3 |
| neutrino masses | [0.00059, 0.00757, 0.05707] eV | lightest is a **prediction** |
| CKM | [0.1905, 0.0499, 0.0053, 1.935] | [0.2250, 0.0418, 0.0037, 1.196] |
| PMNS | [0.4660, 0.4523, 0.1526, 5.726] | [0.5514, 0.7570, 0.1490, 3.438] |
| `kappa` | 1.753e-2 | -- |
| `y_D` | **5.67e-3** | paper's structural 3e-3 |
| `\|\|M_R\|\|` | **0.443 x M_KK** | thm:weld [0.43, 3.95] |

---

## What the honest treatment fixed, and what it did not

**Fixed:** the neutrino mass sector. Gate 367 showed that with only the two
measured splittings constrained, the mass sector reaches 8.6794 -- *exactly* the
charged-mass floor. The lightest neutrino mass is unmeasured, and pinning it at
1e-3 eV in Gates 353-366 was manufacturing an obstruction. Here the fit
**predicts** `m_1 = 0.59` meV.

**Not fixed:** the joint fit. Stage 1 came in at 1627.61 against Gate 367 C4's
1672.49 -- essentially unchanged. So the regularisation artefact was the whole
story for the mass sector *alone*, and almost none of the story for the joint fit.

The Gate 362 structure therefore survives on the paper's model with honest data:
masses fit (8.68), mixing fits alone (0.37), the **intersection** costs ~1600.

---

## The obstruction is now specifically lepton mixing

Largest residuals:

| observable | residual |
|---|---:|
| **PMNS delta** | **+22.87 sigma** |
| **PMNS s23** | **-17.17 sigma** |
| m_s | -11.93 sigma |
| CKM s13 | +11.76 sigma |
| m_b | +9.58 sigma |
| m_c | +9.02 sigma |

The two dominant misfits are both in the lepton mixing matrix.

**A structural note that explains why Resolution 2 could not have helped here.**
`kappa` is an *overall scale* on `Y_nu`, and `m_nu = -(v/sqrt2) kappa^2 Y_nu
M_R^-1 Y_nu^T`, so an overall scale leaves the eigenvectors of `m_nu m_nu^dagger`
untouched. **`kappa` has no effect on PMNS whatsoever.** Resolution 2 fixes the
neutrino mass *scale* and nothing else. That is exactly what the paper claims for
it -- but it means the mixing sector was never going to move.

---

## A tension with a claimed forward result

The paper derives *maximal atmospheric mixing* from this very texture: the Z3
pseudo-Dirac 2+1 structure gives `U_nu = R_23(pi/4)` and `sin^2 theta_23 = 0.475`
(script 139, `PMNS=I` de-noting). That is `s23 = 0.689`.

The joint fit returns `s23 = 0.452`, i.e. `sin^2 theta_23 = 0.204` -- not merely
short of the data target (0.757) but short of *the paper's own predicted value*.

**This is a tension, not yet a refutation.** In the joint fit the optimiser is
trading PMNS against nine charged masses and two splittings, so it may simply be
far from the limit in which the paper's derivation holds. The targeted question --
does the 2+1 texture give maximal `theta_23` in its own right, and is that limit
compatible with the fitted mass sector? -- is a separate, cheap test and has not
been run. It is now the most consequential open item in the flavour sector,
because unlike everything else in Gates 353-368 it bears on a **claimed forward
prediction** rather than on a fit quality.

---

## Two smaller findings

**The weld bound is active.** `||M_R|| = 0.443 x M_KK` sits just above the band's
lower edge of 0.43. The constraint is binding at the solution, so it is doing real
work -- and Gate 363's discovery that it was never enforced on the physical masses
in Gates 353-362 matters correspondingly more.

**Third independent concordance on `y_D`.** The fitted `y_D = 5.67e-3` against the
paper's structural `3e-3` is 0.28 dex. With Gate 366's window (0.29 dex) and Gate
367's full-20 fit (0.48 dex), three routes now agree with the paper's
brane-breaking estimate to within about half a decade. Still concordance rather
than confirmation -- they share the seesaw relation and the neutrino data -- but it
is consistent across three different constructions.
