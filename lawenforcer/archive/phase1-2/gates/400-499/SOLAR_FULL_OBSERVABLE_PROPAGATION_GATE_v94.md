# The full solar-observable and ordering propagation gate (v94) — REGISTRATION WRITTEN BEFORE THE CERTIFIED RUN

**Gate 459 — 2026-08-04 (post-panel priority 2)**  
**Certificate:** `scripts/459_solar_full_observable_propagation.py`  
**Consumes:** gates 401/422/445, the cap fingerprints of gates 449/451, the
torsion adjudication of gate 452, and gate 458.

## 1. Audit question

Gate 445 called the point

\[
 (d_1,d_2,b_1,b_2)=(0.4,0.5,-0.4,-0.5)P
\]

“very SM-like” using its registered topology/flavour-assignment proxy:
solar-doublet electron content, \(s_{13}\), \(s_{23}\), and a broad splitting
ratio.  That proxy did **not** evaluate the standard solar angle

\[
 \sin^2\theta_{12}=\frac{|U_{e2}|^2}{1-|U_{e3}|^2}
\]

after standard mass ordering.  This gate restores the complete observable
test and propagates every currently defensible cap fingerprint.

## 2. Frozen engine and benchmark windows

The matrix engine is exactly gate 445's real symmetric q-basis engine, in
units of \(P\):

\[
 M_\nu=\begin{pmatrix}
 1/67 & b_1 & b_2\\
 b_1 & d_1+0.02 & 1\\
 b_2 & 1 & d_2-0.02
 \end{pmatrix},
\]

with the committed charged-lepton rotation \(\sin^2\theta_\ell=0.044\).
Eigenvectors are ordered by physical masses \(|\lambda_i|\); the adjacent
pair with the smaller mass-squared splitting is the solar pair.  A low solar
pair is labelled NO-like and a high solar pair IO-like.

The full benchmark window, fixed from the paper's quoted targets before this
run, is

\[
 \sin^2\theta_{12}\in[0.268,0.346],\quad
 \sin^2\theta_{13}\in[0.0199,0.0241],\quad
 \sin^2\theta_{23}\in[0.40,0.62],\quad
 \frac{\Delta m^2_{21}}{|\Delta m^2_{3\ell}|}\in[0.025,0.035].
\]

These are deliberately wider than the central experimental errors; a miss is
therefore structural rather than a precision-fit dispute.

## 3. Registered cap-pattern tests

The gate performs three separate tests.

1. **Legacy-point audit.**  Evaluate the gate-445 minimal point on the full
   standard observables and record its ordering.
2. **Measured-fingerprint exhaustion.**  For each of the gate-449 core,
   gate-451 flux/Gram, and gate-451 curvature fingerprints, use gate 458's
   strongest charge-compatible lift
   \((|d_1|,|d_2|,|b_1|,|b_2|)\propto(BC,BC,AB,CA)\).  Exhaust:
   all 16 real sign choices, both AB/CA bridge assignments, all six generation
   assignments, and 113 equally spaced normalizations over the audited
   \([0.485,0.541]\) envelope.  No fitted continuous shape parameter is
   allowed.
3. **Magnitude-class control.**  A fixed-seed, 400,000-point deterministic
   witness search scans otherwise unrestricted O(1) four-entry patterns with
   mean absolute magnitude in \([0.485,0.541]\).  This is an existence search,
   not an exhaustive no-go proof.  Its purpose is to distinguish “wrong
   measured fingerprint” from “the cap magnitude class can never work.”

Disclosure: a central-value exploratory calculation exposed the missing
\(\theta_{12}\) test and was used to validate the observable implementation.
The windows, full normalization scan, exhaustive discrete choices, fixed seed,
and exit rules above were frozen before the certified run.

## 4. Predeclared exits

1. **Full cap hit:** a measured fingerprint passes every full observable;
   report its ordering as the cap prediction, subject only to gate 458's
   operator-identifiability grade.
2. **Pattern miss / magnitude viable:** measured fingerprints fail, but an
   unrestricted cap-class witness succeeds.  Then the magnitude theorem is
   sufficient but the unresolved entry pattern/phases are phenomenologically
   decisive; ordering is not predicted.
3. **Magnitude-class miss:** neither measured fingerprints nor unrestricted
   cap-class witnesses pass.  The present cap construction does not repair the
   solar sector at this magnitude.

Everything above this line was fixed before the certified script run.

---

## 5. Results

**Certified run: 15/15 PASS.  Exit 2 — pattern miss / magnitude viable.**

### 5.1 The gate-445 proxy point is not a solar-angle solution

For the registered point \((0.4,0.5,-0.4,-0.5)P\) at assignment
\((0,1,2)\), the full standard observables are

\[
 \text{NO-like},\qquad
 \sin^2\theta_{12}=0.0003015,
 \quad \sin^2\theta_{13}=0.04512,
 \quad \sin^2\theta_{23}=0.5193,
 \quad R_\nu=0.09939.
\]

It exactly reproduces gate 445's registered broad electron-content proxy, but
fails the physical solar angle, reactor angle, and splitting-ratio windows.
The phrase “very SM-like” in gate 445 is therefore restricted to that proxy
and must not be read as a full oscillation fit.

### 5.2 Exhaustion of the measured cap fingerprints

All 16 signs, both bridge assignments, all six generation assignments, and
113 normalizations in \([0.485,0.541]\) were exhausted for each fingerprint:

| fingerprint | full hits | nearest full-observable point |
|---|---:|---|
| gate-449 core/Gram | 0 | NO; \((s_{12}^2,s_{13}^2,s_{23}^2,R_\nu)=(0.3224,0.01517,0.5332,0.03095)\) |
| gate-451 flux/Gram | 0 | NO; \((0.3240,0.00683,0.5242,0.02137)\) |
| gate-451 curvature | 0 | NO; \((0.2822,0.04971,0.5738,0.07659)\) |

Thus neither the torsion-favored Gram class nor the curvature control is a
full solar solution under the strongest current charge-compatible lift.

### 5.3 Magnitude-class control

The fixed-seed 400,000-point unrestricted O(1) pattern search found four
full assignment-level hits, all NO-like, and no IO witness.  One explicit
witness is

\[
 (d_1,d_2,b_1,b_2)
 =(0.55593,0.81328,-0.43604,-0.34521)P,
\]

with

\[
 (s_{12}^2,s_{13}^2,s_{23}^2,R_\nu)
 =(0.28477,0.02064,0.49268,0.03489).
\]

This witness is not a fit to be adopted and the absence of an IO witness is
not an exhaustive IO no-go.  Its logical role is narrower and decisive: the
derived \(0.51\pm0.03\) magnitude class is capable of supporting a full
oscillation solution, so the measured-fingerprint failure cannot be blamed on
the aggregate scale.  Relative entry magnitudes and phases are the missing
physics.

## 6. Status after propagation

- The solar angle \(\tfrac13e^{-1/12}=0.30668\) remains a conditional A4
  assignment; the cap calculation has not selected its lifting direction.
- The current cap fingerprints do not repair the full solar sector.
- The tree IO branch remains a texture shape only and has no viable full
  flavour realization in the committed record.
- Ordering is therefore **OPEN**, not a present cap prediction.  The only
  full witnesses in the registered search were NO-like, but that is evidence,
  not an IO exclusion theorem.
- The next legitimate calculation is exactly Gate 458's explicit normalized
  completed-wall operator/vertex construction.  More scans of arm-pair
  reweightings cannot close the item.
