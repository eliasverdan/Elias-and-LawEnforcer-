# Joint fit seeded from both sector solutions: the neutrino spectrum is the obstruction (v94)

**Gate 362 - 2026-07-28**
**Certificate:** `scripts/362_joint_fit_union_seeded.py` (6/6)
**Follows:** `CERTIFIED_BOUND_ATTEMPT_GATE_v94.md` (Gate 361)

---

## Why

Gate 361 found that the mass sector and the mixing sector are each individually
reachable, and Gate 360 found that seeding quality dominates raw budget. That
combination suggested Gate 360's RMS 14.489 might simply be under-converged: seed
the joint fit from solutions of the two sub-problems and it might fall. This
gate runs that test, and adds the diagnostic Gate 361 was missing.

---

## Result

| what is fitted | residuals | chi^2 | RMS-equiv on 20 |
|---|---:|---:|---:|
| charged masses only | 9 | **8.80** | 0.663 |
| **+ the three light neutrino masses** | 12 | **979.93** | 7.000 |
| mixing only (CKM + PMNS, angles *and* both phases) | 8 | **0.37** | 0.136 |
| RGE-free joint | 20 | 5524.13 | 16.620 |
| **full RGE joint** | 20 | **4856.20** | **15.582** |

**Adjudication (Gate 356 rule).** 15.582 is *higher* than Gate 360's 14.489, and
a higher value says nothing. **Gate 360's 14.4890 stands** as the best known
upper bound. The under-convergence hypothesis is **not supported**: seeding from
both sector solutions, their interpolations and jitters (540 seeds) did not beat
seeding from the charged-sector analytic form alone.

---

## What this localises

**The obstruction is the light neutrino spectrum.**

Adding three residuals -- the neutrino masses -- moves the mass-sector floor from
8.80 to 979.93, a factor of **111.4**. Nothing else in the model behaves this
way: the nine charged masses fit at 8.80, and the mixing sector fits at 0.37,
which is RMS-equivalent 0.136 with both CP phases included.

**Gate 361 could not see this.** Its mass-sector number used a one-sided
Frobenius bound on the neutrino scale, which penalises the scale only when it
comes out too *large*. It never tested whether the three masses can be hit at
all. Gate 362's A0 stage confirms the correspondence: charged-only 8.80 against
Gate 361's 8.68 -- so Gate 361's "mass sector" figure was, in substance, the
charged-mass floor and the neutrino constraint cost it nothing.

Structurally this is where over-determination is worst:
`m_nu = -(v/sqrt2) Y_nu M_R^-1 Y_nu^T` with `Y_nu = H0 - 3F` fixed by the same
`p, q, r, s` that carry the charged masses, and `M_R` a 2+1 texture whose only
freedoms are `M_0` (bounded by thm:weld to [0.43, 3.95] x M_KK) and `b`.

**There is a second, separate tension.** The joint fit reaches 4856, which is
**5.0x** the sum of the sector infima (980.3). So the failure is not only the
neutrino spectrum: roughly 971 of it is the neutrino spectrum, which the mass
sector cannot avoid on its own, and the remaining ~3900 is genuine mass-mixing
incompatibility on top. The joint solution visibly sacrifices mixing to buy
masses -- PMNS comes out `[0.412, 0.365, 0.149, 0.016]` against
`[0.551, 0.757, 0.149, 3.438]`, with the Dirac phase abandoned entirely.

---

## Standing position

Unchanged in form, sharper in content. No certified lower bound exists for any
flavour model, and every number here is an upper bound. But the *localisation*
is now specific and cheap to re-test:

- charged masses: **reachable** (8.80)
- mixing including both CP phases: **reachable** (0.37)
- light neutrino spectrum: **not reachable alongside them** (x111 on its own,
  and the joint sits 5x above the sum of parts)

Any future attempt on this model should start from the neutrino sector -- either
by relaxing the 2+1 Majorana texture, or by testing whether the weld bound on
`M_0` is what binds. Both are named, neither is run.

## Independent replication

A second run with different budgets and seed draws (240/240 starts rather than
320/320) was stopped after stage C, but reproduced the result:

| quantity | main run | replication |
|---|---:|---:|
| charged masses only | 8.7961 | 8.9943 |
| + neutrino spectrum | 979.93 (x111.4) | 1057.71 (x117.6) |
| mixing only | **0.3716** | **0.3716** |
| RGE-free joint | 5524.13 | 5371.78 |

The mixing floor reproduces to four decimal places from independent seeds, which
is good evidence it is the genuine optimum of that sub-problem rather than a
fortunate basin -- and it is the one number in this programme's flavour work that
has now been hit twice from different directions without moving. The neutrino
penalty reproduces in magnitude. The replication's RGE-free joint is slightly
*lower* (5371.78), so that figure supersedes 5524.13 as the best known bound on
the RGE-free joint; it does not affect the full-RGE adjudication, which is
governed by the 15.582 vs 14.489 comparison above.

**Method note.** Long background runs in this environment are reaped unpredictably,
and piped output (`| tail`) hides all progress until completion. Stage
checkpointing to `_362_checkpoint.npz` was added so a reap costs at most one stage.
