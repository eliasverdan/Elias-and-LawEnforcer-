# The m_H threshold ledger from the parameter-free PS leg (v94)

**Gate 400 - 2026-07-31**
**Certificate:** `scripts/400_z6_committed_potential.py` (9/9; numpy only)
**Addresses:** the |Z6| item from gate 398 (m_H's residual)

## The result

The committed matchings PIN the PS-leg inputs with no freedom:
g4 = g3(M_KK) = 0.664 (constant, b0 = 0), g_L = g_R = g2(M_KK) = 0.570,
y_t(M_KK) = 0.5639 (continuity with the committed M3 targets), y_t(mu)
from the displayed beta_yt^PS, lambda(Lambda) in {0, 0.0176}.  Running
the DISPLAYED quartic beta with these pinned inputs:

- **lambda_PS(M_KK) = -0.147 (zero boundary) / -0.131 (Morse boundary)**
  -- parameter-free.
- The g.388-398 input pairing (y_eff = 0.66, g4 = 0.58) is exposed as
  mutually tuned (it gives +0.027); the constant-y equivalent of the
  pinned leg is 0.492.  Those deficit analyses are superseded.
- The threshold requirement is now SIGNED: **Delta_req = +0.10 to +0.12
  POSITIVE** -- correcting both g.389's "negative quartic source" and
  g.398's "-|Z6|^2" shorthand (an unsuppressed tree threshold needs O(1)
  mixing and a model-determined sign; both retired).
- SM-leg cross-check: one-loop lambda_SM(M_KK; m_H = 125.2) = -0.025,
  consistent with the committed -0.030 checkpoint.
- Candidates: **scalar portal kappa ~ 0.82 (n = 2 channels,
  positive-definite -- the natural closure)**; the mixing tree term
  (needs an independent angle and the right sign; ranked behind);
  two-loop slop (partial).

## The re-posed residual

Compute the portal quartics (chi-Phi / chi-H15) from the committed
spectral action -- the gate-398 enumeration machinery with a SIGNED,
parameter-free target (+0.10).
