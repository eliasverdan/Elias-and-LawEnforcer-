# Certified global bound: attempt, outcome, and what it uncovered (v94)

**Gate 361 - 2026-07-28**
**Certificate:** `scripts/361_certified_global_bound.py` (8/8)
**Follows:** `MATCHED_EFFORT_REAUDIT_GATE_v94.md` (Gates 356, 360)

---

## Why

Gate 356 established that a floor cannot be confirmed by failing to beat it, and
Gate 360 confirmed it a third time: every flavour failure magnitude in this
programme falls when more search is spent. The only way out is a LOWER bound --
a number that does not move with effort. This gate attempts one.

---

## Outcome on the stated goal: NOT ACHIEVED

The certification machinery is built and validated:

| component | status |
|---|---|
| interval arithmetic with outward rounding | 72,000 randomised containment tests, 0 failures |
| eigenvalue enclosure (Weyl + exact determinant) | 12,000 tests against exact eigenvalues, 0 failures |
| b-free seesaw Frobenius bound | proved and verified |
| branch-and-bound over the declared box | **returns LB = 0.0000 -- VACUOUS** |

Seven dimensions spanning 31 decades leave the interval relaxation loose
essentially everywhere, so the queue minimum never rises off zero. Naive
interval branch-and-bound does not certify this model. What would:

1. **constraint propagation on the exact trace identities.** These are already
   in hand and are rigorous: with `X = q+2p`, `U = s+2r`, `A = |r_h|^2`,
   `B = |r_f|^2`, and using `tr(H0 F) = 0`,
   `B U = (T_e - T_d)/8` and `A X = (9 T_d - T_e)/8` exactly.
   Propagating those first would collapse most of the box before any branching.
2. **a convex / SDP relaxation** of the mass-invariant system.

Bounded multistart cannot do it and neither can naive intervals. This is a
negative result about the *method*, recorded so it is not re-attempted blind.

---

## Two corrections made during the gate

**(a) The first C1 tested a submodel.** It checked phase-freedom with *real*
`r_h, r_f`, but the fitted model has them complex (`360_...py` line 114). With
complex scalars `det Y_d ~ p y + rho^3 r v`, so `arg rho` is physical -- a
measured relative mass change of 17, not a rounding effect. The corrected count
is **seven** real mass-sector variables `(p, q, r, s, |r_h|, |rho|, arg rho)`,
not six. A value *achieved* inside the real-rho restriction is still a valid
upper bound on the full model's infimum; a lower bound *proved* there is not.

**(b) A mixing probe with real rho gave a spurious failure.** Held real, the
mixing sector appeared to fail on its own at chi^2 = 562. With rho complex --
the actual model -- it fits at **chi^2 = 3.06**. The 562 is withdrawn.

---

## What the gate did establish, which is the useful part

Rigorous, optimiser-free structure:

- the phases of `x` and `u` are **pure gauge** (the diagonal rephasing preserving
  the grading masks removes both);
- `tr(H0 F) = 0` **exactly** (disjoint supports);
- **the pencil.** All four Yukawas lie on the one-parameter pencil
  `P(t) = H0 + t F`, at `t_u = 1`, `t_nu = -3`, `t_d = rho`, `t_e = -3 rho`,
  `rho = r_f/r_h`. A single complex `rho` controls **both** mixing matrices.
  This is the sharp form of "the obstruction is the two-spurion span".
- `(m_nu)_11` and `(m_nu)_22` are **independent of the Majorana ratio b**, giving
  a b-free, phase-free, cancellation-free lower bound
  `sum_i y_nu,i^2 >= (v/sqrt2)^2 (p^2 + 81 r^2) / M_0^2`.

And the sector decomposition, which reframes the whole flavour question:

| what is fitted | best chi^2 | RMS-equivalent on 20 |
|---|---:|---:|
| **mass sector alone** (9 charged masses + nu scale) | **8.68** | 0.66 |
| **mixing sector alone** (CKM + PMNS, angles and phases) | **3.06** | 0.39 |
| **both together** (Gate 360, 13 raw parameters) | **4198** | 14.49 |

**Each sector is individually reachable. The failure is their intersection.**

The two sub-problems share `p, q, r, s` and `rho`; the mixing sector wants
`rho = 0.669 + 0.040i`, and the same five numbers must simultaneously produce
nine charged masses spanning five decades.

---

## Consequences for the record

**Gate 353's claim that "the obstruction is the two-spurion PS span, and the
failure is in masses not mixing" is REFUTED in its second half.** The failure is
in neither sector alone. Its first half is *upgraded*: the two-spurion span is
exactly the pencil, and the free parameter in it is exactly one complex `rho`.

**The joint number 14.489 is now more suspect, not less.** Gate 360 already
reported `plateau = False`. Since each sector reaches RMS-equivalent below 0.7
alone, the natural next move is a joint fit seeded from the union of the two
sector solutions -- the same analytic-seeding trick that took the ungraded
control from 4.60 to 2.58. Until that is run, 14.489 should be read as an
upper bound that has not been pushed with the best available seeds.

---

## Ledger position

Still no certified lower bound for any flavour model. The honest statement of
the flavour sector is unchanged from Gate 356 and reinforced here: *no search
has found a predictive model near RMS 1, no failure magnitude has converged, and
the only defensible quantitative claim remains the ratio between predictive and
non-predictive variants.* What Gate 361 adds is structure, not a bound.
