# The M_KK threshold route does not close the reactor-angle gap (v94)

**Gate 375 - 2026-07-29**
**Certificate:** `scripts/375_mkk_threshold_computation.py` (5/5)
**Follows:** `NONABELIAN_TSTAR_FLAVOUR_GATE_v94.md` (Gate 374)

---

## What the route had to deliver

`prop:cabibbo-reactor` gives `sin^2 theta_13 = V_us^2/2 = 0.0253` against an
observed `0.0220 +- 0.0007`: a **15.1% overshoot, 4.7 sigma**. Closing it needs
`sin(theta_ell^12)` reduced by **6.8%** relative to `theta_d^12` between `M_KK`
and the electroweak scale.

## Running supplies essentially nothing

Evolving the full Yukawa **matrices** with the 1-loop SM RGEs from
`M_KK = 5.61e9` to `M_Z`, starting from `M_ell = M_d^T` at `M_KK`:

| | `theta_d^12` | `theta_ell^12` | ratio |
|---|---:|---:|---:|
| at `M_KK` | 13.0029 deg | 13.0029 deg | 1.000000 |
| at `M_Z` | 13.0029 deg | 13.0029 deg | 1.000001 |

**Fractional drift of `theta_ell/theta_d`: 0.0001%**, against the 6.8% required --
short by a factor of roughly **57,000**.

This is not a surprise once stated: the 1-2 mixing angles of the light generations
are very nearly RG-invariant in the SM, and the down and lepton sectors run almost
identically in that sector.

## And a finite threshold cannot plausibly supply it either

Two observations, both independent of the running:

**(a) A flavour-blind threshold cancels exactly.** `theta_ell/theta_d` is a ratio
of entries within one matrix, so any universal rescaling drops out. Only a
**flavour-dependent** correction can move it -- and those are one-loop suppressed,
of order `alpha/4pi ~ 0.02%`, roughly two orders below the 6.8% required. For
comparison, the thresholds the programme has actually computed are gauge-sector
shifts `(delta D_L, delta D_R) = (1,-3)/(12 pi)`, which are of exactly the
flavour-blind kind.

**(b) The relation carries an unstated symmetry assumption.** `M_ell = M_d^T`
identifies the charged-lepton **left** rotation with the down-quark **right**
rotation -- verified to 1e-9 over 300 random draws, while the left-left
identification fails by O(1). But `prop:cabibbo-reactor` uses
`theta_ell^12 = theta_d^12` with `theta_d^12` the **left** angle. The two coincide
only when `M_d` is symmetric.

So the proposition needs `M_d` symmetric, and relaxing that is a free O(1) choice
rather than a computed threshold.

---

## Verdict

| | value |
|---|---:|
| required reduction of `theta_ell/theta_d` | 6.8% |
| supplied by 1-loop running `M_KK -> M_Z` | 0.0001% |
| generic 1-loop flavour-dependent shift | ~0.02% |

**The M_KK threshold route does not close the gap.** Read charitably, the honest
statement is that the 15% overshoot is absorbed by whatever fixes the L/R
convention in `M_ell = M_d^T` -- an assumption about `M_d`'s symmetry -- and not by
a threshold that has been computed.

---

## Where this leaves the flavour sector

Both routes the paper named for making `theta_ell` forward are now closed:

| route | status |
|---|---|
| the full `T*` beyond the deck `Z3` | **closed** (Gate 374): families are 1-dim characters, blind to the non-abelian part |
| `M_KK` threshold corrections | **closed** (this gate): running gives 0.0001%, finite flavour-dependent thresholds ~0.02%, against 6.8% needed |

So `theta_ell` and `|V_us|` stay **anchored**, and on present structure they must.
The paper already records them that way, so nothing needs retracting -- but the
two escape hatches it names are no longer open, and that should be recorded.

**What survives as forward in the lepton mixing sector:** the *relation*
`sin^2 theta_13 = (1/2) sin^2 theta_d^12` (conditional on `theta_ell = theta_d`,
which needs `M_d` symmetric), and the maximal `U_nu = R_23(pi/4)` from the `Z3`
Majorana texture. Both are structural; neither fixes an angle by itself.

**Named, not run:** the remaining honest options are (i) accept `theta_ell` as a
permanent sector anchor and state it plainly, or (ii) reopen the family
identification -- an A4 triplet instead of three characters -- which reaches back
into generation counting and is a far larger change than the flavour sector.


---

## Follow-through: the assumption is now stated in the paper (2026-07-29)

The L/R gap found in E2 was not covered by the existing `rem:cabibbo-status`, which
addresses a different problem (the Z3 charges place `M_ell` and `M_d^T` at different
positions in the Z3 basis, so Step 2 fails in the strict Z3 limit). The transpose
issue is independent of that, and was unstated.

A paragraph has been added to `rem:cabibbo-status` recording it:

> From `M_ell = M_d^T` one has `M_ell M_ell^dag = M_d^T M_d^* = (M_d^dag M_d)^T`,
> whose eigenvectors are the complex conjugates of those of `M_d^dag M_d`; that is,
> `U_ell = V_dR^*`, the RIGHT-handed down rotation, not `V_dL`.
> `prop:cabibbo-reactor` identifies `theta_ell^12` with `theta_d^12`, the 12-angle
> of `V_dL`, so it additionally requires `V_dR = V_dL` up to phases -- equivalently
> `M_d` symmetric. That is an assumption, not a consequence of SU(4) ... It would
> hold automatically for a family-symmetric Pati-Salam Yukawa of `16.16.H` type, so
> the two statements -- `M_ell = M_d^T` with the Z3 generalised-permutation texture,
> and `theta_ell^12 = theta_d^12` -- are consistent only in the family-symmetric case.

**Nothing is retracted.** The proposition's arithmetic is unchanged and it was already
labelled conditional by the surrounding remark; what is added is the *second* condition
it depends on.

The last clause is the one worth noticing. `M_d` symmetric is exactly the
family-symmetric `16.16.H` structure -- i.e. the **unified** Pati-Salam picture, which
Gate 371 showed is the branch the paper's Resolution 2 does *not* take. So the
Cabibbo-reactor relation and the brane-separated neutrino fix pull toward opposite
family structures. That is not resolved here; it is recorded.

**Verification of the edit:** environments balanced (262/262 remarks, 179/179
propositions, 537/537 equations, 84/84 theorems); global brace balance unchanged at 0;
math-mode `$` parity unchanged; `ef{prop:cabibbo-reactor}` resolves to an existing
label. Backup at `sm_from_lorentzian_metrics_standalone_clean.bak_20260729_pre_LRfix.tex`.
The document was not recompiled -- a PDF rebuild is still owed.
