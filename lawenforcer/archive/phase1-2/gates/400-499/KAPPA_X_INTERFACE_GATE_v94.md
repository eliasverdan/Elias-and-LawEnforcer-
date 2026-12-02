# The kappa_x interface gate: the metric-spectral interface quartic derived -- and exact m_H closure refuted at the derived interface (v94)

**Gate 429 - 2026-08-04**
**Certificate:** `scripts/429_kappa_x_interface_derivation.py` (15/15;
numpy only; script 30 imported for the committed-closure regression).
**Addresses:** the ONE object gate 428 left missing -- the
metric-spectral interface quartic kappa_x(Lambda) of the two-sector
Higgs mixture (TWO_SECTOR_HIGGS_GATE_v94.md exit (c); exact-closure
target kappa_x* = 0.0977).

## Executive verdict

**Outcome (a): kappa_x(Lambda) IS DERIVED from committed structure --
kappa_x(Lambda) = Delta-lambda_tr = (31/36) log(189)/16pi^2 =
0.0285835 -- and the m_H closure question is thereby DECIDED at the
derived interface: a conditional in-band closure (chain miss +0.026,
inside the +-0.051 orphan band, at the edge of the +-0.020 two-loop
band), NOT exact closure.**  The exact-closure value kappa_x* = 0.0977
is unreachable by any committed channel (factor 3.42 above the derived
value; the fermionic channel is exactly zero, the gauge channel
depletes downward, the Delta-exchange channel is negative-definite).
Gate 428's "one missing object" is resolved; **the n-fork is now the
SOLE remaining m_H blocker.**  The gate-428 alignment benchmark
sqrt(lambda_S lambda_M) = 0.0719 (which nearly closed, miss +0.0096)
is exposed as numerology: no committed channel produces it.

## 1. The sterility zero (S)

Every renormalizable route for the nu-doublet into D_F is
N-ality-forbidden: the four dim-4 fermion-fermion-scalar trilinears
16f.16f.16s, 16f.16f.16s^dag, 16f.16bf.16s, 16f.16bf.16s^dag carry
alities 3, 1, 1, 3 (never 0 mod 4).  The FIRST allowed operators are
the dimension-5 one-Delta dressings (ality 0), so the effective
nu-Yukawa leak is w/Lambda = 7.5e-6 and the fermion-loop cross quartic
is <= y_t^2 (w/Lambda)^2 = 1.8e-11.  **kappa_x^fermionic(Lambda) = 0
exactly at renormalizable level** -- the same sterility that makes the
nu-Higgs Yukawa-inert (gate 428 A3) removes the largest naive channel.
The committed trilinear protection (script 136 T5, ~1e-19) stands.

## 2. The Morse rank-one theorem (T) -- the committed mechanism, not a new principle

The committed threshold mechanism (prop:higgs-morse-trace-threshold;
scripts 59/60/136) is a heavy bubble of the trace mode,

```
L_tr(H) = -partial^2 + Lambda^2 Delta_W + V4(H),   Delta_W = 189,
```

whose **mass^2 is shifted by the weight-2 Weyl response kappa|H|^2**
("the conformal/Weyl response of the Witten gap", script 136 T1/T4),
with kappa certified FIELD-AGNOSTIC -- "identical for the internal
vector 10 and spinor 16" (the monolith), i.e. identical for exactly
our two sectors.  Applied to the two-field background the same bubble
reads (M^2 + kappa(|h_a|^2 + |h_nu|^2))^2, so the threshold quartic
form is

```
V_thr = (Delta-lambda_tr / 2) (|h_a|^2 + |h_nu|^2)^2
```

-- **the rank-one uniform form: the cross coefficient EQUALS the
diagonal.**  Certified three ways:

- **numerically exact:** the two-field bubble's three quartic
  monomial coefficients are equal to 8.6e-5 relative;
- **uniqueness:** demanding the committed field-agnosticism (the SAME
  threshold on EVERY unit direction of the two-field space) has the
  unique solution (lam_a, lam_nu, kx) = Delta-lambda_tr x (1, 1, 1)
  (rank-3 linear solve, residual 2e-17).  The diagonal-only
  alternative (kx = 0) delivers only 50% of the committed threshold
  on the mixture direction -- it VIOLATES the certified rep-blindness
  and is rejected;
- **depletion uniformity:** C(w) = 1 - |rho|^2/(wd) is a property of
  the tau-loop's fibre transform and the operator weight w = 4, the
  same for all three monomials.

Hence **kappa_x^Morse(Lambda) = Delta-lambda_tr = C(4) log(189)/16pi^2
= 0.0285835** (regressions: C_tr = 31/36, Delta_W = 9(30-9) = 189; the
committed closure -0.0110 + 0.0286 = 0.0176 reproduced by importing
script 30).

## 3. The gauge channel (G) -- rank-one a third time

The only gauge factor shared by the two sectors ((1,2,2) and the
(4,2,1)-lepton slot) is SU(2)_L.  The shared vector multiplet's mass
matrix is M_V^2 proportional to (x_a^2 + x_nu^2) -- so its CW loop is
AGAIN rank-one: the derived cross beta equals the diagonal beta (ratio
1.0003), with the diagonal normalization regression-locked to the
committed +2.25 g^4 structure (ratio 1.0001; gate-342 bidoublet
convention M_V^2 = g^2 x^2/2).  Under the committed downward
integration the positive beta DEPLETES the cross (the sc.420
sign-theorem mechanism): kappa_x runs 0.0286 -> 0.0108 over the span.
W_R and SU(4) touch one field each -- no cross.  The full
mixture-coupled two-doublet run (replacing the committed single-lambda
gauge terms by mixture-weighted ones) is not resolved by the committed
chain and is carried as a +-0.02-class named scheme band on the miss.

## 4. The Delta-exchange channel (X)

The gate-428 mixing structure requires the trilinear A = m12^2/w =
1.00 w-class; tree exchange of the Delta radial mode (mass^2 =
4 lambda_D w^2, gate 342) contributes kappa_x ~ -A^2/M_rad^2 =
-1/(4 lambda_D) x O(1) -- **negative-definite**, entering at the M_KK
matching (not the Lambda boundary), tied to the declared gate-342
{lambda_D} exactly as the orphan masses tie to the declared portals
(sc.423).  It cannot supply positive closure.

## 5. Assembly and consequences (V)

| reading | lambda_phys(Lambda) | lambda_PS(M_KK) | miss vs -0.030 |
|---|---:|---:|---:|
| committed lam_M = 0.0176 | 0.1061 | -0.0562 | **+0.0262** |
| pure-threshold lam_M = 0.0286 | 0.1084 | -0.0545 | +0.0245 |

(lam_M-reading fork spread 0.0022 -- subdominant.)  Bands: +-0.020
two-loop class, +-0.02 mixture-gauge scheme (section 3), +-0.051
orphan (gates 423/424).

1. **kappa_x is no longer missing.**  Gate 428's exit (c) is resolved
   into exit (a): the interface is derived (0 fermionic + 0.0286
   Morse rank-one; gauge depletion below Lambda; Delta piece
   negative-band at M_KK).
2. **No exact m_H closure at the derived interface.**  The residual
   +0.034 in lambda_phys (kappa_x* - kappa_x-derived = 0.069 x mix)
   cannot be bridged: every committed channel is exhausted.  The
   near-closure of the alignment benchmark was numerology.
3. **The m_H status sharpens to:** conditional in-band closure at
   miss +0.026 on the committed-anchor mixture, with the n-fork the
   sole remaining blocker (the interface, the heavy-mass pattern
   (massed block), the activation fork, and the portal inventory are
   all now derived or resolved).
4. The rank-one structure appeared three independent times (Morse
   bubble, shared-gauge loop, and sc.423's massed portal block) --
   the interface is uniformly of "square of the total weight-2
   density" type wherever it is derivable.

---

## Postscript (2026-08-04, gate 444: the n-fork is RESOLVED by reclassification)

`MIXING_MASS_INTERFACE_GATE_v94.md` (script 444, 23/23) executed the m12^2 attack on the sole remaining blocker.  U(1)^2 SELECTION THEOREM: the mass mixing h_a^dag h_nu carries sector-phase charge (-1,+1), which every committed quantum channel preserves (the Morse response is a function of the total density; the SU(2)_L loop is sector-diagonal; the fermionic traces are h_nu-sterile) => m12^2 = 0 exactly, channel by channel.  The unique compensating spurion is Delta via the one Z4-allowed 10.16.16 invariant, dimension-5 by this gate's own sterility zero: dressed bound 4.2e-8 w^2 vs required 0.9952 w^2.  Pure-sector alternatives are top-mass-excluded, so the mixing mass is FORCED as a new irreducible interface boundary datum, anchor-fixed at 0.9952 w^2.  The m_H chain of this gate is now C(m12^2-datum) at the same miss +0.026; the interface ledger is {kappa_Delta, delta_EW, ell_cc, m12^2}.  Fifth appearance of the structure-blind-interface pattern.
